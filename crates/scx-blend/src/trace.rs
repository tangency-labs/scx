// Written for solidcorex. Apache-2.0.
//! The trace (row BL6): a constant-size round's rails along a chain, marched by certified
//! spans and ended where each rail leaves its face (the crate docs).

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeSet;
use std::convert::Infallible;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, UvSide, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{DecisionSite, Mark, Owed, Proofs};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::math::EFF_ZERO;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Definition;
use scx_surface::blend::{
    Blend, BlendError, ChordError, EndTurn, ExactRound, ExtensionLimit, FeetNear, Folding,
    JointEnd, Law, Measure, Narrowing, NetJoint, RailError, RailJoint, RailKnot, RailSpan, Section,
    Side, Size as DefSize, Spine, Station, StationError, Support, TangentClose, ValleyLune,
    rail_curve_closed,
};
use scx_surface::{Cone, Surface};

use crate::TraceError;
use crate::ball_crease;
use crate::chain::{Chain, ROUNDING, accuracy, curve_of, decide_sides, read};
use crate::closed::{self, Closed};
use crate::cone_join::{Conic, conic_between};
use crate::end_sheet::SheetExit;
use crate::flat::{Flatness, Halt};
use crate::pieces::EdgePieces;
use crate::retried::Retried;
use crate::size::{Size, SizeError};
use crate::unroll;

mod ball_regular;
mod centre;
mod end_ball;
mod joined_run;
mod neighbour;
mod past_end;
mod radial;
mod rest;
pub(crate) mod rim;
mod roll_on;
pub(crate) mod room;
mod seam_ball;
mod seam_joint;
mod sections;
mod sheet_foot;
pub(crate) use ball_regular::section_at as ball_section_at;
use end_ball::{End, NoEnd, NoSpine};
pub(crate) use joined_run::{JoinedRun, joined_run};
pub(crate) use past_end::{EXTENSION, past_end};
pub(crate) use roll_on::{
    Crossing, Toward, chained as roll_on_chained, joins_at_crossing as roll_on_joins_at_crossing,
    joins_at_crossing_on as roll_on_joins_at_crossing_on, next_of as roll_on_next,
    next_on as roll_on_next_on, piece as roll_on_piece, pieces_meet as roll_on_pieces_meet,
    to_end as roll_on_to_end,
};
pub(crate) use seam_ball::SeamCross;
pub(crate) use sections::SETTLED;
pub(crate) use sections::{
    Chord, Piece, chords_and_seams, chords_at, pieces, reach as station_reach, span as station_span,
};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The depth of the halving that tells a span's cell against a face where the whole cell is
/// not proved inside: a search for the first point outside, not a retry (the span stands).
const CELL_DEPTH: u32 = 3;

/// How many feet the Sample arm of the exit search reads a span at ([`Tracer::sampled_exit`],
/// row PF4301): its quarters and its end.
const EXIT_SAMPLES: u32 = 4;

/// The closing piece toward a vanishing end ([`Tracer::closing`]).
enum Closing {
    /// Certified, with the end's spine parameter.
    Closed(f64, TangentClose),
    /// Certified, but a rail open toward the end is not proved on its face along it: the
    /// end's spine parameter and the piece.
    OffFace(f64, TangentClose),
    /// No piece: the end does not vanish, a support does not take the vertex's foot, or the
    /// piece is not certified ([`Blend::tangent_close`]).
    Unproved,
}

/// How many times a closing piece's run in a face's parameters is cut in half to prove it on
/// the face up to the end's tolerance ball ([`Tracer::closing_on_faces`]).
const CLOSE_DEPTH: u32 = 24;

/// How many times a piece off that end is cut in the proof of the closing piece that stands
/// for one shorter than the resolution ([`Tracer::close_from_back`]): deeper than
/// [`CELL_DEPTH`], for this proof is not followed by a march that decides the rest.
const BACK_DEPTH: u32 = 10;

/// How many stations, and steps that fail, [`Tracer::approach`] tries.
const APPROACH: u32 = 8;

/// The share of what is left to a vanishing end that one of [`Tracer::approach`]'s steps
/// takes at most.
const APPROACH_SHARE: f64 = 0.25;

/// How far below zero `1 - r k` may read before a face is taken as curving tighter than the
/// offset `r` ([`TraceError::TooTight`]): the pin's focal margin, so a face exactly as wide as
/// the offset (a chamfer across a whole top, to a cone's apex) is not refused.
pub(crate) const FOCAL: f64 = 1e-6;

/// The share of the tolerance the step rule aims the Hermite remainder at.
const AIM: f64 = 0.5;

/// How far past the length its rules ask a step may run to end at a knot of the spine: the
/// Hermite remainder, its fourth power, stays at three quarters of the tolerance.
const STRETCH: f64 = 1.1;

/// How many steps before a knot of the spine the march evens them out.
const EVEN_STEPS: f64 = 4.0;

/// The most the spine's tangent or a support's normal along a rail turns over one span, in
/// radians: the step rule's second limit (`Tracer::step`).
const TURN: f64 = 0.125;

/// How often a sampled trace halves a step whose span's measured deviation passes the
/// tolerance before it keeps the span ([`Tracer::knot_at`]).
const SAMPLED_HALVINGS: u32 = 24;

/// The power of the aim over the bound such a step is shortened by: the bound falls as the
/// step's eighth power or so while its series is wide (the net's `SPLIT_RATE`). A step just
/// over the tolerance is so cut by a tenth: halved, its bound would fall so far that the next
/// step asked twice its length, and would be over again.
const CUT_RATE: f64 = 0.125;

/// The contraction a step aims its span's box test at: [`RailKnot::rate`] times the step.
const CONTRACTION: f64 = 0.15;

/// How many times shorter than the rails' own step the box test's may be at the first knot
/// before the trace is the pin's sampled one ([`Tracer::contracted`], row `BB1b`).
///
/// The ratio measures how far the station system's interval evaluation over a span
/// overestimates the rails' own curving: past a few hundred, the span series' enclosures
/// are wrapping, not shape (on `14755-round-between-cone-and-plane-chamfers` the fourth
/// coefficient over a span reads about 1e9 times its value at a point), and the march and
/// the net take thousands of knots where the rails ask for tens. The fillets corpus's
/// first knots fall in two groups with an empty band between them: up to 325, and from 454
/// on (454 the cone-and-plane round above, 544 one on an edge 87 long; the far-centred
/// crown reads 505 to 829). The bound sits near the middle of that band, so no case lies
/// close to it on either side (row `PF100`).
const CONTRACTED: f64 = 390.0;

/// The share of its step at the first section whose chord is not clear that a march past it may
/// come down to: below it the sections are closing ([`Tracer::march`]).
const CLOSING: f64 = 1.0 / 1024.0;

/// The most spans one leg of the march takes: a leg that needs more stops with
/// [`TraceError::Stalled`]. Where the rails' system turns ill-conditioned the step rule's
/// contraction limit shrinks the step toward a point the march may never pass (the fillets
/// corpus has two such legs, still shrinking after 36,000 spans), and the budget only meters
/// that spin at about a millisecond a span. The longest leg the corpus completes takes about
/// 29,500 spans (research 80, the `BL18b` as built section), under half of this.
const MAX_SPANS: usize = 65_536;

/// How a rail ends at one end of its run.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TraceEnd {
    /// It leaves its face: the face holds the rail's point at the first parameter of
    /// `bracket` (along the march) and not at the second, which is where the rail ends, its
    /// foot within the tolerance of the first's.
    Boundary {
        /// The parameters inside and outside, in the order the march met them.
        bracket: [f64; 2],
    },
    /// The chain runs on into its next edge at this vertex.
    Join {
        /// The vertex.
        vertex: VertexId,
    },
    /// The trace cannot continue (the spine run out of its reach past an open end with the
    /// rail still on its face, or a station past the edge's end not certified): the rail
    /// ends at `t`, inside its face.
    RunsOut {
        /// The last parameter reached.
        t: f64,
    },
    /// The faces meet tangentially at the edge's end: the round runs to nothing there, its
    /// rails meeting at the vertex over a closing piece certified only backward
    /// ([`Run::closes`], research 80 `BL52d`).
    Vanishes {
        /// The vertex.
        vertex: VertexId,
    },
}

/// One edge's traced round: the blend with its traced rails, the certified spans, and each
/// rail's run and ends.
#[derive(Debug, Clone, PartialEq)]
pub struct Run {
    pieces: EdgePieces,
    faces: [FaceId; 2],
    blend: Blend,
    spans: Vec<RailSpan>,
    rails: [[f64; 2]; 2],
    ends: [[TraceEnd; 2]; 2],
    exact: Option<ExactRound>,
    closed: Option<Closed>,
    joints: Vec<NetJoint>,
    closes: [Option<TangentClose>; 2],
    past: [bool; 2],
    sampled: Option<Owed>,
    /// Where its march read the rails' exits by samples ([`Run::exits`]).
    exits: Option<Owed>,
    /// Where its march read a span past the edge's end as holding no exit without the span's
    /// end station proved ([`Run::exit_past_end`]).
    exit_past_end: Option<Owed>,
    /// Whether it is a held chamfer whose wedge is not proved kept ([`Run::wedge_owed`]).
    wedge_unkept: bool,
    /// Per end, the proof the joint's place owes where the section both links meet on is the
    /// one a rail crosses their seam at and that crossing rests on a held chamfer's sampled
    /// rate (row `PF6732`, [`Leave::owed_along`]); `None` where the end was not moved to one.
    ///
    /// [`Leave::owed_along`]: crate::leave::Leave::owed_along
    met_along: [Option<Owed>; 2],
    /// What the last piece before a tangent end owes, its balls not proved apart
    /// ([`Run::fold`]).
    fold: Option<Owed>,
    /// Whether its spine runs on a measured curve ([`Run::rim`]).
    rim: Option<Owed>,
    /// Whether the run is a chamfer held from the curve its edge's two faces meet in (row
    /// `PF5548`), where they have one, and not from its edge's own curve: decided once, in
    /// [`run`], and read by its neighbours at a joint, so that the two read one section there.
    on_meeting: bool,
    /// The proofs it was traced under ([`Run::proofs`]).
    proofs: Proofs,
    /// How far the march may run past each end: the WR-609 reach, an arc's closing
    /// extension or a law's held span ([`past_end`]).
    lims: [f64; 2],
    /// The room the run has past each open end for the net's run on there (row PF1992,
    /// [`room`]); `None` for a run with nothing to run on (a closed form, a roll-on piece).
    room: Option<room::Room>,
    /// The distances it was asked at where it is a chamfer held from the edge at every station
    /// ([`Run::held_at`]).
    held_at: Option<HeldAt>,
    /// The tolerance it was traced to.
    tol: f64,
    /// Per support, the certified distance of a closed chamfer's support net from its face's
    /// exact offset, where the pin's swapped one in ([`Run::swapped`]).
    swapped: [Option<f64>; 2],
    /// Per support, whether it is its face's own NURBS surface ruled past its domain (row
    /// `PF1955`, [`Run::ruled`]).
    ruled: [bool; 2],
    /// Per support, whether it is its face's sweep carried past its domain by its definition
    /// (row `PF5521`, [`Run::continued`]).
    continued: [bool; 2],
    /// Per end, where the march stalled after a rail had left its face toward it, at an end
    /// the plan settles by its roll-on to an End (the parameter and the last step,
    /// [`Run::stall`]).
    stalls: [Option<[f64; 2]>; 2],
    /// Per end, whether its march ended there at the boundary hit, handed over to the roll-on
    /// past a rail's exit ([`Run::handed`], row PF5642).
    handed: [bool; 2],
    /// Per end, whether it belongs to a roll-on to an End ([`Run::rolls_on`]).
    rolls_on: [bool; 2],
    /// Per end, whether the chain runs on there into its next link ([`Run::chain_on`]).
    chain_on: [bool; 2],
    /// The proof owed for a retry its trace took ([`Run::retried`]); `None` where none was.
    retried: Option<Owed>,
    /// Whether an end's ball was grown ([`Run::grown`]).
    grown: bool,
    /// Per end, the plane of the Join section the run ends on where that is another link's
    /// (row `PF1613`, [`Run::join_cut`]).
    join_cuts: [Option<Frame>; 2],
    /// Per end cut by another link's Join section ([`Run::join_cut`]), the feet that
    /// section ends at, per rail of this run (row PF4403, [`Run::joined_feet`]).
    feet: [Option<(VertexId, [Point3; 2], bool)>; 2],
    /// Per end, where that plane is the one the run's cone and the other link's meet on, the
    /// common conic both end on (row `PF1982`, [`Run::cones_meet`]).
    cones: [Option<Conic>; 2],
    /// Per end, whether it takes a radial section (row `PF2362`, [`Run::radial`]).
    radial: [bool; 2],
    /// The spine parameters its net takes an exact station at ([`Run::stations`]).
    stations: Vec<f64>,
    /// The stations' identified contacts with a support's knot line ([`Run::contact`]).
    contacts: Vec<(f64, scx_surface::blend::Contact)>,
    /// The route [`planes_may_fold`] chose for it, where its trace decided one: whether the
    /// planes may fold (the centre curve's route) and whether an edge march so chosen owes
    /// the proof. A trace of the same link again (moved ends, [`trace_links`]) keeps it
    /// (row `PF3165`).
    folds: Option<(bool, bool)>,
    /// Per end, where the run ends at a seam ball (row `PF2076`): its rail's crossing of the
    /// seam there, the plan's smooth leave without a crossing read ([`Run::seam_cross`]).
    seam_crosses: [Option<SeamCross>; 2],
    /// Row PF5338: the valleys' change-overs its march passed, up the spine
    /// ([`Run::valleys`]).
    valleys: Vec<Valley>,
    /// Row `PF5771`: a roll-on piece's spine parameter at its first station where the piece
    /// chose it off the run's crossing parameter ([`Run::seam_station`]).
    seam_station: Option<f64>,
    /// Per rail and end, where the rail is proved to pass out through its end face's net first
    /// (row `PF7438`, [`Run::sheet_exit`]).
    sheet_exits: [[Option<Arc<SheetExit>>; 2]; 2],
    /// Where its ball folds over itself and the round is cut along its crease ([`Run::creased`]).
    creased: Option<Creased>,
}

/// A run whose ball folds over itself inside its round (row `PF7108`): the round built is cut
/// along the line where it crosses itself ([`crate::ball_crease`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Creased {
    /// The ball's radius.
    pub(crate) radius: f64,
    /// The largest radius the scan finds not to fold, as [`TraceError::BallFolds`] names it.
    pub(crate) fits: Option<f64>,
    /// The decision to trace it on ([`Owed::BallsCover`]), for the body the cut makes.
    pub(crate) mark: Mark,
}

/// Row PF5338: a valley's change-over a march passed, its step over the tolerance on the far
/// piece: the round there is the ball's lune between the near piece's round, which ends at
/// the station, and the far piece's, which starts there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Valley {
    /// The change-over's spine parameter: where the two pieces' balls are one.
    pub(crate) t: f64,
    /// Each piece's own station, up the spine: where the piece below ends and where the
    /// piece above starts, each where its own sections pass through the ball's centre
    /// ([`ValleyLune::stations`]). Both `t` where the spine is smooth there; apart where it
    /// kinks at the fold.
    pub(crate) pieces: [f64; 2],
    /// The ball's lune there, its feet up the spine as `pieces` ([`ValleyLune::feet`]: the
    /// piece below's foot, then the piece above's), whichever way the march ran.
    pub(crate) lune: ValleyLune,
}

/// The distances a chamfer held from the edge at every station was asked at ([`Run::held_at`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HeldAt {
    /// Per rail, in the order of the run's supports (a support moved onto a neighbour keeps its
    /// place).
    pub(crate) distances: [f64; 2],
    /// The size's scale ([`Size::scale`]), which its fits are named in: the larger distance.
    pub(crate) scale: f64,
}

impl Run {
    /// Whether its ball folds over itself, its round to be cut along the crease (row `PF7108`).
    #[must_use]
    pub(crate) const fn creased(&self) -> Option<Creased> {
        self.creased
    }

    /// Row PF5338: the valleys' change-overs its march passed, up the spine. The face is
    /// split at each inside both its rails' spans, one per piece (`geom::build_face`, s4c),
    /// whose lunes are not built yet (insert refuses them, `refuse_lunes`); a net over one
    /// (inside an end's cap) is refused where it is built (`geom`'s `closing_net`), after
    /// chain assembly and cap cuts.
    #[must_use]
    pub(crate) fn valleys(&self) -> &[Valley] {
        &self.valleys
    }

    /// Row `PF5695`: whether the march toward end `end` ended where rail `j`, measured over the
    /// face its support rolled off ([`Tracer::led_off`], row `PF5212`: a chamfer held from the
    /// edge, run on a smooth neighbour), left its face: the leg ends at that exit, the other
    /// rail cut there with it. That rail's `RunsOut` is the cut, not where it runs out: its
    /// own end is read by the roll-on piece past the exit, which carries it on.
    #[must_use]
    pub(crate) fn led_cut(&self, j: usize, end: usize) -> bool {
        let at = |k: usize| self.ends.get(k).and_then(|e| e.get(end)).copied();
        matches!(self.blend.size(), DefSize::Chords(_))
            && self
                .blend
                .supports()
                .get(j)
                .and_then(Support::lead)
                .is_some_and(scx_surface::blend::RolledOff::throughout)
            && matches!(
                (at(j), at(1 - j)),
                (Some(TraceEnd::Boundary { bracket }), Some(TraceEnd::RunsOut { t }))
                    if t == bracket[1]
            )
    }

    /// Row `PF7438`: where rail `rail` was run out at end `end` through an end face's net
    /// ([`Trace::run_out`]), the crossing the plan proved to be its first: the one the cut
    /// there takes.
    #[must_use]
    pub(crate) fn sheet_exit(&self, rail: usize, end: usize) -> Option<&SheetExit> {
        self.sheet_exits.get(rail)?.get(end)?.as_deref()
    }

    /// Row `PF7438`: the end face's net the plan ran a rail out through at end `end`, as
    /// written, for what else is read on that face there: the other rail's crossing.
    #[must_use]
    pub(crate) fn end_sheet(&self, end: usize) -> Option<&Surface> {
        (0..2)
            .find_map(|rail| self.sheet_exit(rail, end))
            .map(SheetExit::sheet)
    }

    /// Where end `end` is a seam ball (row `PF2076`, [`seam_ball`]): the rail's proved
    /// crossing of its support's smooth seam there.
    #[must_use]
    pub(crate) fn seam_cross(&self, end: usize) -> Option<SeamCross> {
        self.seam_crosses.get(end).copied().flatten()
    }

    /// How far the march may run past end `end` ([`Run::lims`]'s): where a group's joined run
    /// may run on past the last member's end, read through its joint's map (row PF2544).
    #[must_use]
    pub(crate) fn lim(&self, end: usize) -> Option<f64> {
        self.lims.get(end).copied()
    }

    /// The distances it was asked at where it is a chamfer held from the edge at every station
    /// (row `PF1992`): a fit of it is read as a length along its faces' sections, never as a
    /// ball's radius. `None` for any other blend.
    #[must_use]
    pub(crate) const fn held_at(&self) -> Option<HeldAt> {
        self.held_at
    }

    /// The span of the spine it may run over, its reach past each end included.
    #[must_use]
    pub(crate) const fn reach(&self) -> [f64; 2] {
        self.lims
    }

    /// The room the run has past its open ends ([`room::Room`]).
    pub(crate) const fn room(&self) -> Option<&room::Room> {
        self.room.as_ref()
    }

    /// The proof owed for a retry this run's trace took: [`Owed::ScxRetry`] where the
    /// centre route past an open end of a fitted spline (row `PF1144`) did not build and the
    /// edge's own march ran instead (row `PF1616` removes it), or where the chain was traced
    /// again on its centre conics after its edges' trace failed (`traced_off`, RD74, PF1913). `None` where
    /// none was.
    #[must_use]
    pub(crate) const fn retried(&self) -> Option<Owed> {
        self.retried
    }

    /// Whether which ball the run ends on was told by growing its edge to the size
    /// ([`end_ball`]), read step by step: the spine it runs on, or a section a seam's joint is
    /// cut in ([`seam_joint`]), rests on it. The run's stations are each the ball in its plane
    /// whatever it is; that they are the round's own branch owes a proof,
    /// [`Owed::EndBallGrown`], in every mode (row PF7410, review 1248V).
    #[must_use]
    pub(crate) const fn grown(&self) -> bool {
        self.grown
    }

    /// Whether end `end` belongs to a roll-on to an End (the pin's #2406): the plan settles it
    /// by its roll-on ([`closed::Rims::to_ends`]), the march toward it running out where a
    /// rail leaves its face, or the run is a roll-on piece itself, its rails the march past
    /// the rollover.
    #[must_use]
    pub(crate) fn rolls_on(&self, end: usize) -> bool {
        self.rolls_on.get(end).copied().unwrap_or(false)
    }

    /// Row `PF5581`: whether the chain runs on at end `end` into its next link (the trace
    /// was asked to join it there), whatever the rails' own ends there: across both seams
    /// before a join both rails leave their faces ([`crate::TraceEnd::Boundary`]), and the
    /// chain still runs on.
    #[must_use]
    pub(crate) fn chain_on(&self, end: usize) -> bool {
        self.chain_on.get(end).copied().unwrap_or(false)
    }

    /// Row PF5642: whether the march toward end `end` ended at the boundary hit
    /// ([`Blend::clip_to_extension`]): a rail that left its face met its support's extended
    /// domain, and the leg was handed over to the roll-on past that rail's exit, as the pin's
    /// rollover retraces the part past the exit (`ProcessRollOver`). The other rail's end
    /// there ([`TraceEnd::Join`] or [`TraceEnd::Vanishes`] at the march's last knot) is short
    /// of the join: only a roll-on past the exit carries the run on to it, and the plan reads
    /// that parameter as the join's only where one does ([`crate::geom`]).
    /// Row `PF5771`: where a roll-on piece toward a join runs on the edge's own curve off a
    /// run on its supports' centre curve, the edge's parameter its first station is at (the
    /// edge's section through the run's ball at the crossing, not the run's crossing
    /// parameter): the plan's seam end is read there ([`crate::geom`]). `None` for any other
    /// run or piece.
    #[must_use]
    pub(crate) fn seam_station(&self) -> Option<f64> {
        self.seam_station
    }

    #[must_use]
    pub(crate) fn handed(&self, end: usize) -> bool {
        self.handed.get(end).copied().unwrap_or(false)
    }

    /// Where the march toward end `end` stalled after a rail had already left its face
    /// toward that end, an end the plan gave as one its roll-on to an End settles before the
    /// march ([`closed::Rims::to_ends`], the pin's #2406: past the rollover the ball on the
    /// support it left may turn back short of the edge's end, its trace going on without the
    /// end's section), or any end of a plan's trace ([`closed::Rims::settles_stalls`], row
    /// `PF1602`: the roll-on past the crossing to the join). The leg runs out there, and the
    /// plan refuses the run `TraceError::Stalled` where no such roll-on settles it.
    #[must_use]
    pub(crate) fn stall(&self, end: usize) -> Option<TraceError> {
        let [t, step] = self.stalls.get(end).copied().flatten()?;
        Some(TraceError::Stalled {
            edge: self.lead(),
            t,
            step,
        })
    }

    /// Per support, where the support is the pin's net of a closed chamfer on an offset
    /// (research 88 `PF960`), its certified distance from the face's exact offset, the copy's
    /// gap across the seam included: the rail's pcurve is checked against the face, with this
    /// added to its reach. `None` where the support is the face's surface.
    #[must_use]
    pub const fn swapped(&self) -> [Option<f64>; 2] {
        self.swapped
    }

    /// The run as if its supports stood off their faces by `swapped` ([`Run::swapped`]).
    #[cfg(test)]
    pub(crate) const fn with_swapped(mut self, swapped: [Option<f64>; 2]) -> Self {
        self.swapped = swapped;
        self
    }

    /// Per support, whether it is its face's own NURBS surface continued past the face's
    /// domain by the ruled tangent extension (row `PF1955`, the pin's G1R): the face's
    /// parameters are the support's, and the face's old boundary is a knot line of the
    /// support, so a rail crossing an edge whose pcurve is an iso line there is read by its
    /// foot's parameter, as the pin classifies its rail on the face in `uv`
    /// (`curve_on_classify`).
    #[must_use]
    pub const fn ruled(&self) -> [bool; 2] {
        self.ruled
    }

    /// Per support, whether it is its face's sweep carried past the face's domain by its
    /// definition (row `PF5521`, [`scx_surface::extend`]): the same parameters over a wider
    /// domain, so an edge's pcurve on the face is read on the support as it is (row `PF5771`).
    #[must_use]
    pub const fn continued(&self) -> [bool; 2] {
        self.continued
    }

    /// The first edge it runs over ([`EdgePieces::lead`]). Over a single edge the spine is its
    /// curve, by its own parameter.
    #[must_use]
    pub const fn lead(&self) -> EdgeId {
        self.pieces.lead()
    }

    /// Whether `edge` is one of the edges it runs over.
    #[must_use]
    pub fn covers(&self, edge: EdgeId) -> bool {
        self.pieces.covers(edge)
    }

    /// The edges it runs over, first to last.
    #[must_use]
    pub const fn pieces(&self) -> &EdgePieces {
        &self.pieces
    }

    /// The edge, for a reader that knows only links of one piece ([`EdgePieces::sole`]).
    pub(crate) fn sole(&self) -> EdgeId {
        self.pieces.sole()
    }

    /// The faces, in the order of the edge's fins: support `i` is face `i`'s surface.
    #[must_use]
    pub const fn faces(&self) -> [FaceId; 2] {
        self.faces
    }

    /// Which rails run on their supports continued past their faces ([`trace_past`]):
    /// such a rail is not judged against its face, so it ends only at a join or the
    /// march's limit, wherever its face ends.
    #[must_use]
    pub const fn past(&self) -> [bool; 2] {
        self.past
    }

    /// The tolerance it was traced to: its stored rails' distance from the exact feet is
    /// certified within it.
    pub(crate) const fn tolerance(&self) -> f64 {
        self.tol
    }

    /// The proof a run traced by the pin's sampled trace owes: [`Owed::TraceAtSeam`] where a
    /// rail runs across its face's own seam, its support unrolled there (research 80
    /// `SE1h`, `SE1j`) or a net with its period (research 88 `PF717`),
    /// [`Owed::TraceContraction`] where the certified march's steps are held far under the
    /// rails' own by its box test (row `BB1b`), [`Owed::SampledTrace`] where the caller
    /// samples (row PF3742, a decision site: its faces record `Basis::Decided`), also in place
    /// of [`Owed::TraceAtSeam`] where the run has an end where its faces meet tangentially (row
    /// PF6047). Such a run's
    /// net is built by the pin's sampled fit and recorded as owing this. A chamfer held along
    /// its faces' sections and sampled for none of these owes [`Owed::ChamferAlong`], its rails'
    /// spans measured and not proved (row `PF6732`). `None` for a certified trace.
    #[must_use]
    pub fn sampled(&self) -> Option<Owed> {
        let held = || self.blend.held_along().then_some(Owed::ChamferAlong);
        self.sampled.or_else(held)
    }

    /// Where its spine is, or runs on along, the curve an edge's two faces meet in, measured
    /// between the places it is written at and not bounded there ([`rim`], row `PF5548`,
    /// [`Owed::RimBetween`]), which the faces built from the run record; `None` elsewhere.
    #[must_use]
    pub const fn rim(&self) -> Option<Owed> {
        self.rim
    }

    /// The proofs the plan traced this run under ([`closed::Rims::proofs`]): the decision
    /// sites read off the run take their fork under them (the leave's `LeaveCross`).
    #[must_use]
    pub const fn proofs(&self) -> Proofs {
        self.proofs
    }

    /// Where its march read the rails' exits from their faces by samples: the decision site
    /// `ExitSamples`'s kind (row PF4301, [`Owed::ExitSamples`]), which the faces built from
    /// the run record; `None` where the certified search read them.
    #[must_use]
    pub const fn exits(&self) -> Option<Owed> {
        self.exits
    }

    /// Where its march read a span past the edge's end as holding no exit though the span's
    /// end station was not proved (the decision site `ExitPastEnd`'s Sample arm, row PF4311,
    /// [`Owed::ExitPastEnd`]), which the faces built from the run record; `None` where every
    /// such station was proved.
    #[must_use]
    pub const fn exit_past_end(&self) -> Option<Owed> {
        self.exit_past_end
    }

    /// Where it is a held chamfer whose wedge is not proved to keep its side, along the edge or
    /// past its ends ([`Owed::WedgeKept`], row `PF1992`), which the operation notes at the faces
    /// built from the run, beside what their own rails owe; `None` where it is proved.
    #[must_use]
    pub const fn wedge_owed(&self) -> Option<Owed> {
        if self.wedge_unkept {
            Some(Owed::WedgeKept)
        } else {
            None
        }
    }

    /// Per end, the proof the place of the joint there owes ([`Run`]'s `met_along`).
    pub(crate) const fn met_along(&self) -> [Option<Owed>; 2] {
        self.met_along
    }

    /// What the last piece before an end where the faces are tangent owes
    /// ([`Owed::BallsFold`], row PF7169): its radius changes, and that its balls
    /// do not fold there is proved only of a box the run is not proved to stay in. Beside [`Run::sampled`], which names the
    /// trace. `None` where every piece was proved, or the radius does not change.
    #[must_use]
    pub const fn fold(&self) -> Option<Owed> {
        self.fold
    }

    /// This run with the decision sites read off it ([`crate::leaves`]'s `LeaveCross`)
    /// taken under `proofs`; its traced rails are kept.
    #[must_use]
    pub const fn under(mut self, proofs: Proofs) -> Self {
        self.proofs = proofs;
        self
    }

    /// The blend, its rails the traced ones.
    #[must_use]
    pub const fn blend(&self) -> &Blend {
        &self.blend
    }

    /// The rail joints the trace crossed, in increasing spine parameter: the blend's net is
    /// built across them ([`Blend::to_nurbs_across`]).
    #[must_use]
    pub fn joints(&self) -> &[NetJoint] {
        &self.joints
    }

    /// The certified spans, in increasing spine parameter, covering both rails' runs; none
    /// where the run is closed-form ([`Run::closed_form`]).
    #[must_use]
    pub fn spans(&self) -> &[RailSpan] {
        &self.spans
    }

    /// Each rail's run of spine parameters, start and end.
    #[must_use]
    pub const fn rails(&self) -> [[f64; 2]; 2] {
        self.rails
    }

    /// How each rail ends, at its run's start and end.
    #[must_use]
    pub const fn ends(&self) -> [[TraceEnd; 2]; 2] {
        self.ends
    }

    /// The analytic surface the round is, where it is one ([`Blend::exact`]): a chord on a
    /// circle is a cone, a ball along a line a cylinder (a function of the definition).
    #[must_use]
    pub fn exact(&self) -> Option<ExactRound> {
        self.exact.clone()
    }

    /// Whether the run is closed-form (research 80, OF4f): a ball of one radius along a line
    /// or about a circle's axis, its rails the spine's rigid copies through the feet and
    /// nothing marched, so it has no spans.
    #[must_use]
    pub const fn closed_form(&self) -> bool {
        self.closed.is_some()
    }

    pub(crate) const fn closed(&self) -> Option<&Closed> {
        self.closed.as_ref()
    }

    /// The plane the run's end `end` is cut by where it ends on another link's Join section
    /// across a sharp side edge (row `PF1613`, the pin's `FilletBrep::calc_join_section`):
    /// the plane through the joint's vertex square to the other link's edge there. Each rail
    /// ends where it crosses it ([`Run::rails`]), and the round cut by it is the end's rib.
    #[must_use]
    pub const fn join_cut(&self, end: usize) -> Option<Frame> {
        match end {
            0 => self.join_cuts[0],
            _ => self.join_cuts[1],
        }
    }

    /// Where the run's end `end` is cut by the plane its cone and the other link's cone of
    /// one quadratic form meet on (row `PF1982`, [`crate::cone_join`]), their common conic:
    /// both links end there, and the end's rib is that conic, one curve for both.
    #[must_use]
    pub(crate) const fn cones_meet(&self, end: usize) -> Option<Conic> {
        match end {
            0 => self.cones[0],
            _ => self.cones[1],
        }
    }

    /// Where each rail crosses the plane `frame` of a Join section at its end `end` (row
    /// `PF1613`), nearest that end: the spine parameter, rail by rail. A rail whose end is on
    /// the plane within the tolerance it was traced to ends there (the second wall's rail,
    /// through the side edge, which lies in the plane, traced only to the vertex). Otherwise
    /// the rail's run is walked from that end by its spans' ends to the first that lies on the
    /// plane's other side, and the change of side bisected to rounding there (the rail leaves
    /// the joint across the plane at the edges' angle). The walk takes the crossing nearest
    /// the joint: a rail may come back to the plane far off (a window's rim, one arc of a
    /// closed loop whose other end is on the plane too).
    ///
    /// # Errors
    ///
    /// [`TraceError::JoinUncrossed`] where a rail does not change side over its run.
    fn crossings(
        &self,
        end: usize,
        frame: Frame,
        vertex: VertexId,
    ) -> Result<[f64; 2], TraceError> {
        let uncrossed = TraceError::JoinUncrossed {
            edge: self.lead(),
            vertex,
        };
        let o = frame.origin();
        let z = Vec3::from(frame.z());
        let mut at = [0.0; 2];
        for (j, slot) in at.iter_mut().enumerate() {
            let s = self.blend.supports().get(j).ok_or(uncrossed)?;
            let side = |t: f64| (s.surface().point(s.rail().point(t)) - o).dot(z);
            let [lo, hi] = self.rails.get(j).copied().ok_or(uncrossed)?;
            let near = if end == 0 { lo } else { hi };
            let g_near = side(near);
            if g_near.abs() <= self.tol {
                *slot = near;
                continue;
            }
            // the rail's span ends inside its run, walked from `near`
            let mut knots: Vec<f64> = self
                .spans
                .iter()
                .flat_map(RailSpan::t)
                .filter(|&t| lo < t && t < hi)
                .chain([lo, hi])
                .collect();
            knots.sort_by(f64::total_cmp);
            knots.dedup();
            if end != 0 {
                knots.reverse();
            }
            let mut from = near;
            let mut bracket = None;
            for &t in knots.iter().skip(1) {
                if !(g_near * side(t) > 0.0) {
                    bracket = Some((from, t));
                    break;
                }
                from = t;
            }
            let (mut near, mut far) = bracket.ok_or(uncrossed)?;
            loop {
                let mid = 0.5 * (near + far);
                if mid == near || mid == far {
                    break;
                }
                let g = side(mid);
                if g == 0.0 {
                    near = mid;
                    break;
                }
                if (g > 0.0) == (g_near > 0.0) {
                    near = mid;
                } else {
                    far = mid;
                }
            }
            *slot = near;
        }
        Ok(at)
    }

    /// Where the run's end `end` at a Join across a sharp side edge has one rail that left its
    /// face across the side edge (a [`TraceEnd::Boundary`] end) and stands off the plane
    /// `frame` through the vertex by more than the tolerance it was traced to, the other rail
    /// running on to the vertex ([`TraceEnd::Join`]): that rail's end parameter, the pin's
    /// rail crossing of the side edge (`SM_FV_RAIL_X_EDGEUSE`, row PF4403). `None` where the
    /// side edge lies in the plane (row `PF1613`'s walls), or the ends are otherwise.
    fn side_crossing(&self, end: usize, frame: Frame) -> Option<f64> {
        let o = frame.origin();
        let z = Vec3::from(frame.z());
        let kinds = self.ends.map(|e| e.get(end).copied());
        let j = match kinds {
            [Some(TraceEnd::Join { .. }), Some(TraceEnd::Boundary { .. })] => 1,
            [Some(TraceEnd::Boundary { .. }), Some(TraceEnd::Join { .. })] => 0,
            _ => return None,
        };
        let s = self.blend.supports().get(j)?;
        let t = self.rails.get(j).and_then(|r| r.get(end)).copied()?;
        let off = (s.surface().point(s.rail().point(t)) - o).dot(z);
        (off.abs() > self.tol).then_some(t)
    }

    /// Row PF4916: where the run's end `end` at the Join `vertex` across a sharp side edge has
    /// one rail that left its face across the side edge within the tolerance of the plane
    /// `frame` through the vertex ([`Run::side_crossing`] reads no crossing short of it), the
    /// other running on to the vertex: that rail crosses the side edge where the plane does,
    /// at the section's end (the pin's `SM_FV_RAIL_X_EDGEUSE` at the vertex), so it ends on
    /// the Join as the other does. A march that reached the side edge at the vertex reads
    /// the tie by its rounding either way: drawn one way it reads the rail on the face to
    /// the end, drawn the other way just off it, and the first link at the Join is the
    /// other link.
    ///
    /// Not at an end the march handed over ([`Run::handed`], row PF5642): there the rail that
    /// left its face met its support's extended domain short of the join, and the Join rail
    /// ended with it; both are short of the vertex, and the end keeps its labels.
    fn join_tie(&mut self, end: usize, frame: Frame, vertex: VertexId) {
        if self.handed(end) || self.side_crossing(end, frame).is_some() {
            return;
        }
        let kinds = self.ends.map(|e| e.get(end).copied());
        let j = match kinds {
            [Some(TraceEnd::Join { .. }), Some(TraceEnd::Boundary { .. })] => 1,
            [Some(TraceEnd::Boundary { .. }), Some(TraceEnd::Join { .. })] => 0,
            _ => return,
        };
        if let Some(e) = self.ends.get_mut(j).and_then(|e| e.get_mut(end)) {
            *e = TraceEnd::Join { vertex };
        }
    }

    /// The plane that holds the run's section at the spine parameter `t`, its normal on
    /// `frame.z()`'s side. A ball's section lies in the plane through its two feet and the
    /// centre of the section's own circle ([`Blend::section_circle`]: the ball's centre, or
    /// for a rolling ball of varying radius the centre of the circle it touches its envelope
    /// along), read at the station proved at `t`. A chord lies in every plane through its
    /// ends: the one squarest to `frame.z()` is taken.
    ///
    /// # Errors
    ///
    /// [`TraceError::Station`] where the station at `t` or its circle is not proved, and
    /// [`TraceError::JoinUncrossed`] where its feet stand off the rails by more than the
    /// tolerance the run was traced to, or the points give no plane.
    fn section_at(&self, t: f64, frame: Frame, vertex: VertexId) -> Result<Frame, TraceError> {
        let uncrossed = TraceError::JoinUncrossed {
            edge: self.lead(),
            vertex,
        };
        let unproved = |cause| TraceError::Station {
            edge: self.lead(),
            cause,
        };
        let [s0, s1] = self.blend.supports();
        let (uv0, uv1) = (s0.rail().point(t), s1.rail().point(t));
        let (p0, p1) = (s0.surface().point(uv0), s1.surface().point(uv1));
        let z0 = Vec3::from(frame.z());
        if self.blend.section() == Section::Chord {
            let chord = p1 - p0;
            let len = chord.length();
            if len.is_nan() || len <= 0.0 {
                return Err(uncrossed);
            }
            let c = chord * (1.0 / len);
            return Frame::new(p0, z0 - c * z0.dot(c), c).ok_or(uncrossed);
        }
        let station = self.blend.station_from(t, [uv0, uv1]).map_err(unproved)?;
        let [f0, f1] = station.feet();
        if !(f0.distance(p0) <= self.tol && f1.distance(p1) <= self.tol) {
            return Err(uncrossed);
        }
        // a varying ball's touch circle, read from the side this run lies on (row PF6407)
        let side = crate::geom::kept_side(t, self.rails);
        let (centre, _) = self
            .blend
            .section_circle(&station, side)
            .map_err(unproved)?;
        let n = (f0 - centre).cross(f1 - centre);
        let n = if n.dot(z0) < 0.0 { -n } else { n };
        Frame::new(f0, n, f1 - f0).ok_or(uncrossed)
    }

    /// Ends the rail of end `end` that runs on to the Join at the spine parameter `t`, where
    /// the other rail crossed the side edge ([`Run::side_crossing`]): the section there is the
    /// Join's, and both rails end on it.
    fn end_join_rail_at(&mut self, end: usize, t: f64) {
        for (run, ends) in self.rails.iter_mut().zip(self.ends.iter()) {
            if let (Some(x), Some(TraceEnd::Join { .. })) = (run.get_mut(end), ends.get(end)) {
                *x = t;
            }
        }
    }

    /// The points the rails of end `end` stand at, per support: each rail's traced point at
    /// its run's end there.
    fn feet_at(&self, end: usize) -> Option<[Point3; 2]> {
        let mut p = [Point3::ORIGIN; 2];
        for (j, slot) in p.iter_mut().enumerate() {
            let s = self.blend.supports().get(j)?;
            let t = self.rails.get(j).and_then(|r| r.get(end)).copied()?;
            *slot = s.surface().point(s.rail().point(t));
        }
        Some(p)
    }

    /// The two vertices the run's end at the Join `vertex` across a sharp side edge ends on,
    /// per rail of this run, and whether it owns the section both share there
    /// (row PF4403, the pin's `make_join_topology`: both blends' rails end on the one shared
    /// section's two vertices, `SM_FV_RAIL_X_EDGEUSE` on the side edge and `SM_FV_MATE` on
    /// the face both roll on, [`section_feet`]). The rails' own ends stand a foot gap from
    /// these; the vertices record that gap as their accuracy. `None` at a vertex not so
    /// joined.
    #[must_use]
    pub(crate) fn joined_feet(&self, vertex: VertexId) -> Option<([Point3; 2], bool)> {
        self.feet
            .iter()
            .flatten()
            .find(|(v, ..)| *v == vertex)
            .map(|&(_, p, first)| (p, first))
    }

    /// The run ended at `end` on the plane `frame` of the Join section at `vertex` (row
    /// `PF1613`): each rail ends where it crosses the plane ([`Run::crossings`]), joined there.
    /// The rail curves are the traced ones: the run was traced to its vertex, which every
    /// crossing lies inside of.
    ///
    /// # Errors
    ///
    /// As [`Run::crossings`].
    fn cut_at(&mut self, end: usize, frame: Frame, vertex: VertexId) -> Result<(), TraceError> {
        let at = self.crossings(end, frame, vertex)?;
        self.end_on(end, at, (frame, None), vertex);
        Ok(())
    }

    /// The run ended at `end` at the rail parameters `at` on the plane `frame` of the Join
    /// section at `vertex`, joined there; `cones` the conic both links end on where that
    /// plane is the one its cone and the other link's meet on ([`Run::cones_meet`]).
    fn end_on(
        &mut self,
        end: usize,
        at: [f64; 2],
        (frame, cones): (Frame, Option<Conic>),
        vertex: VertexId,
    ) {
        for ((run, ends), t) in self.rails.iter_mut().zip(self.ends.iter_mut()).zip(at) {
            if let (Some(x), Some(e)) = (run.get_mut(end), ends.get_mut(end)) {
                *x = t;
                *e = TraceEnd::Join { vertex };
            }
        }
        if let Some(slot) = self.join_cuts.get_mut(end) {
            *slot = Some(frame);
        }
        if let Some(slot) = self.cones.get_mut(end) {
            *slot = cones;
        }
    }

    /// Whether end `end` takes a radial section in place of its edge's plane (row `PF2362`,
    /// [`radial::joint_sections`]): the run is then on the centre curve, its spine not the
    /// edge's, so a group's joined spine (read on the members' edges) does not carry it.
    #[must_use]
    pub(crate) fn radial(&self, end: usize) -> bool {
        self.radial.get(end).copied().unwrap_or(false)
    }

    /// The spine parameters, inside the run, where its net takes the exact station (row
    /// PF2811): at a turn of two rounds on a support they share, where the two rails cross
    /// on it ([`rails_cross`]). The mitre of the two rounds ends there, on both nets.
    #[must_use]
    pub(crate) fn stations(&self) -> &[f64] {
        &self.stations
    }

    /// The run with its net's exact stations at `stations` ([`Run::stations`]), and the
    /// contacts identified at some of them ([`Run::contact`]).
    #[must_use]
    pub(crate) fn at_stations(
        self,
        stations: Vec<f64>,
        contacts: Vec<(f64, scx_surface::blend::Contact)>,
    ) -> Self {
        Self {
            stations,
            contacts,
            ..self
        }
    }

    /// The identified contact of the station at `t` with a support's knot line (row
    /// PF5616): at a tangent end, the iso line of its face's rim the rail leaves across
    /// ([`scx_surface::blend::Contact`]). `None` at a station with none.
    #[must_use]
    pub(crate) fn contact(&self, t: f64) -> Option<scx_surface::blend::Contact> {
        self.contacts.iter().find(|(s, _)| *s == t).map(|&(_, c)| c)
    }

    /// Whether the run is joined at `v` to its chain's next link.
    fn joined_at(&self, v: Option<VertexId>) -> bool {
        v.is_some_and(|v| {
            self.ends
                .iter()
                .flatten()
                .any(|e| *e == TraceEnd::Join { vertex: v })
        })
    }

    /// The closing pieces at the run's start and end where it vanishes there
    /// ([`TraceEnd::Vanishes`]): both rails run straight from the last certified station to
    /// the vertex's feet.
    #[must_use]
    pub const fn closes(&self) -> [Option<TangentClose>; 2] {
        self.closes
    }

    /// Over the closing pieces, the largest backward bound: how far their balls stand
    /// from tangent to both supports ([`TangentClose::gap`] halved). It does not bound the
    /// distance to the exact feet, which [`Run::bound`] does over the spans. `None` where
    /// the run has no closing piece.
    #[must_use]
    pub fn backward(&self) -> Option<f64> {
        self.closes
            .iter()
            .flatten()
            .map(|c| 0.5 * c.gap())
            .reduce(f64::max)
    }

    /// An upper bound on the distance from a stored rail's point to the exact foot, over
    /// both rails' runs, certified by the spans. A closed-form run ([`Run::closed_form`]) has
    /// its rounding-level figure instead, made of what its rails were read to miss: beside an
    /// axis that may be the residuals to the support and to its normal alone, which give no
    /// general distance to the exact foot there (`closed::off_contact`). A closing piece's
    /// fitting gap is in it too ([`Run::closes`]).
    #[must_use]
    pub fn bound(&self) -> f64 {
        if let Some(c) = &self.closed {
            return c.bound;
        }
        let mut b = 0.0_f64;
        for s in &self.spans {
            let [a, z] = s.t();
            for (j, run) in self.rails.iter().enumerate() {
                let [lo, hi] = *run;
                if lo <= a && z <= hi {
                    b = b.max(s.bound().get(j).copied().unwrap_or(f64::INFINITY));
                }
            }
        }
        b
    }

    /// What `bound`, this run's over some part of it, adds to the reach within which two points
    /// of its rails are one ([`crate::insert::vertex_reach`]). A closed-form run's adds no more
    /// than [`closed::REACH_SHARE`] of the tolerance `tol`, however much rounding its bound
    /// holds far from the origin (row PF7476); that much is still part of its bound.
    ///
    /// Why so little may do: two such runs' errors to one common point add, each (but for a
    /// closing piece's fit) is held under one tolerance ([`crate::closed::most_bound`]), and the
    /// reach is four without them. It is a rounding-level construction, not a proof: near an
    /// axis the bound is made of residuals to the support and its normal, which are no distance
    /// to the exact foot ([`Run::bound`]).
    ///
    /// A closing piece's fit ([`Closed::fit`]) is added whole beside that: it comes after
    /// `most_bound` is asked and is geometry, not rounding.
    pub(crate) fn reaching(&self, tol: f64, bound: f64) -> f64 {
        match &self.closed {
            Some(c) => ((bound - c.fit).min(closed::REACH_SHARE * tol) + c.fit).min(bound),
            None => bound,
        }
    }

    /// How near two points of this run's rails are one, at the tolerance `tol`
    /// ([`Run::reaching`]).
    pub(crate) fn one_point(&self, tol: f64) -> f64 {
        crate::insert::vertex_reach(tol, self.reaching(tol, self.bound()))
    }

    /// [`Run::bound`] at spine parameter `t` alone: over the spans that hold `t`, both
    /// rails (row `PF1599`). A closed-form run's bound everywhere.
    #[must_use]
    pub fn bound_at(&self, t: f64) -> f64 {
        if let Some(c) = &self.closed {
            return c.bound;
        }
        let mut b = 0.0_f64;
        for s in &self.spans {
            let [lo, hi] = s.t();
            if lo <= t && t <= hi {
                for j in 0..2 {
                    b = b.max(s.bound().get(j).copied().unwrap_or(f64::INFINITY));
                }
            }
        }
        b
    }

    /// [`Run::bound_at`] where a span holds `t` (or the run is a closed form), else `None`
    /// (row `PF2639`): a rail end's own bound, for the insert's reach there.
    #[must_use]
    pub fn bound_held(&self, t: f64) -> Option<f64> {
        if let Some(c) = &self.closed {
            return Some(c.bound);
        }
        let mut held = None;
        for s in &self.spans {
            let [lo, hi] = s.t();
            if lo <= t && t <= hi {
                for j in 0..2 {
                    let b = s.bound().get(j).copied().unwrap_or(f64::INFINITY);
                    held = Some(held.map_or(b, |h: f64| h.max(b)));
                }
            }
        }
        held
    }

    /// An upper bound on how far `p`, the point of rail `j` at spine parameter `t`, stands
    /// from the traced foot there (row `PF6410`): its distance from the foot of the station
    /// solved at `t`, and that station's own bound. [`Run::bound_held`] answers for every `t`
    /// of a span at once, and may stand far above the rail's error at any one of them. `None`
    /// where the station is not proved to be the traced branch's ([`Blend::station_on`]).
    pub(crate) fn bound_solved(&self, j: usize, t: f64, p: Point3) -> Option<f64> {
        let span = self.spans.iter().find(|s| {
            let [lo, hi] = s.t();
            lo <= t && t <= hi
        })?;
        let station = self.blend.station_on(t, span)?;
        let foot = station.feet().get(j).copied()?;
        // rounded up: the sum is widened by its own rounding
        let off = ((p - foot).length() + station.bound()) * (1.0 + 4.0 * f64::EPSILON);
        off.is_finite().then_some(off)
    }

    /// [`Run::bound`] over the rails as built, `over[j]` of rail `j` (row `TB16`): only
    /// the spans that meet a rail's built run count. A rail trimmed short of its traced
    /// run (a run-out's crossing, row `BL35`) leaves out the spans past its end, where the
    /// trace ran on beyond the face.
    #[must_use]
    pub fn bound_over(&self, over: [[f64; 2]; 2]) -> f64 {
        if let Some(c) = &self.closed {
            return c.bound;
        }
        let mut b = 0.0_f64;
        for s in &self.spans {
            let [a, z] = s.t();
            for (j, run) in over.iter().enumerate() {
                let [lo, hi] = *run;
                if a < hi && lo < z {
                    b = b.max(s.bound().get(j).copied().unwrap_or(f64::INFINITY));
                }
            }
        }
        b
    }
}

/// A chain's traced rounds, one run per edge, in chain order.
#[derive(Debug, Clone, PartialEq)]
pub struct Trace {
    runs: Vec<Run>,
    /// The links started off their middles (row `PT15e`), each with its first station: the
    /// middle did not trace, so a trace across seams ([`trace_across_seams`]) may start them
    /// otherwise.
    restarted: Vec<(EdgeId, f64)>,
    /// Row `PF2602`: a chain of one open edge started off its middle ([`lone_starts`]): the
    /// edge and the face its middle's foot is off.
    lone_off: Option<(EdgeId, FaceId)>,
    /// Whether the runs are traced on their centre conics ([`centre`]).
    centred: bool,
    /// The proof owed where a read on the way took a refusal as the pin takes it
    /// ([`crate::retried`]): a link of a closed chamfer chain kept its middle's wedge where its
    /// narrowest station's search refused (`crate::wedge`, RD16).
    retried: Option<Owed>,
    /// The warnings on links whose faces bend on an exact section, read on the straight
    /// section and so chamfered at other sizes than asked (row `PF4823`,
    /// [`crate::chamfer_section::on_chain`]).
    straight: Vec<scx_brep::op::Warning>,
}

impl Trace {
    /// The warnings on its links chamfered at other sizes than asked (the field's docs).
    pub(crate) fn straight(&self) -> &[scx_brep::op::Warning] {
        &self.straight
    }

    /// The proof owed for a refusal the trace's reads took as the pin takes it (the field's
    /// docs); `None` where none was.
    pub(crate) fn retried(&self) -> Option<Owed> {
        self.retried
    }

    /// The proofs owed for retries its runs' traces took ([`Run::retried`]) and for the balls
    /// they were grown to ([`Run::grown`]), each kind once.
    pub(crate) fn runs_retried(&self) -> impl Iterator<Item = Owed> + '_ {
        let mut seen: Vec<Owed> = self.runs.iter().filter_map(Run::retried).collect();
        if self.runs.iter().any(Run::grown) {
            seen.push(Owed::EndBallGrown);
        }
        seen.sort();
        seen.dedup();
        seen.into_iter()
    }

    /// Row `PF22-e`: whether this trace, traced without neighbours, is what a trace across
    /// seams ([`trace_across_seams`]) traces: a neighbour is tried only where a link's
    /// station does not trace, and every link of this one traced at its middle. A plan
    /// across seams takes it from the plan before, not tracing the chain again.
    pub(crate) const fn across_seams(&self) -> bool {
        self.restarted.is_empty()
    }

    /// Row `PF840`: the run of `edge` a trace across seams, on its centre conics or not as
    /// `centred` says, traces again as it is here when it starts at `first` (`None` for the
    /// link's middle): [`Self::across_seams`]'s reason, link by link.
    fn same_across_seams(&self, edge: EdgeId, centred: bool, first: Option<f64>) -> Option<&Run> {
        let started = self.restarted.iter().find(|(e, _)| *e == edge);
        // beside a still ball (row `PF896`) a link's end is set by the ball's run: traced again
        let still = self
            .runs
            .iter()
            .any(|r| r.closed().is_some_and(|c| c.still.is_some()));
        if still || self.centred != centred || started.map(|&(_, t)| t) != first {
            return None;
        }
        self.runs.iter().find(|r| r.covers(edge))
    }

    /// Row `PF2602`: the edge and the face its middle's foot is off, for a chain of one open
    /// edge started off its middle ([`lone_starts`]).
    pub(crate) const fn lone_off(&self) -> Option<(EdgeId, FaceId)> {
        self.lone_off
    }

    /// Row `PF2602`: the first station of a chain of one open edge started off its middle
    /// ([`lone_starts`]); `None` where the chain is longer or its middle traced.
    pub(crate) fn lone_start(&self) -> Option<f64> {
        match (self.runs.as_slice(), self.restarted.as_slice()) {
            ([run], [(e, t)]) if run.covers(*e) => Some(*t),
            _ => None,
        }
    }

    /// Whether a run lies off its edge's own faces (row `BL16u`).
    pub(crate) fn off(&self, body: &Brep) -> bool {
        self.runs.iter().any(|r| off_own(body, r))
    }

    /// The runs.
    #[must_use]
    pub fn runs(&self) -> &[Run] {
        &self.runs
    }

    /// Row `BL23`: rail `rail` of run `run`, which left its face at end `end` only past the
    /// end face's plane ([`crate::plan`]), runs out there instead, at `t`, the last
    /// parameter it was on its face; its leave there is dropped from a closed-form run's.
    /// Row `PF7438`: `exit` is its crossing of the end face where that is a net
    /// ([`Run::sheet_exit`]).
    pub(crate) fn run_out(
        &mut self,
        run: usize,
        rail: usize,
        end: usize,
        t: f64,
        exit: Option<Arc<SheetExit>>,
    ) {
        let Some(r) = self.runs.get_mut(run) else {
            return;
        };
        if let Some(slot) = r.ends.get_mut(rail).and_then(|e| e.get_mut(end)) {
            *slot = TraceEnd::RunsOut { t };
        }
        if let Some(slot) = r.sheet_exits.get_mut(rail).and_then(|e| e.get_mut(end)) {
            *slot = exit;
        }
        if let Some(slot) = r.rails.get_mut(rail).and_then(|e| e.get_mut(end)) {
            *slot = t;
        }
        if let Some(c) = &mut r.closed {
            c.leaves.retain(|l| !(l.rail() == rail && l.end() == end));
        }
    }
}

/// The round or chamfer of `size` and `section` along `chain` of `body`, its rails
/// within about `tolerance` of the exact feet (the crate docs). Each work unit is one
/// station, one rail knot, one span (two) or one cell.
///
/// # Errors
///
/// The [`TraceError`] causes: the knife-edge rule's ([`TraceError::Smooth`],
/// [`TraceError::Osculating`], [`TraceError::KnifeEdge`]), a first foot outside its face or
/// on another root, a station or span along an edge not certified (never retried with a
/// smaller step), the size's at the edge ([`TraceError::Size`]), a ball too big for a
/// face's curvature ([`TraceError::TooTight`]), a leg past its most spans
/// ([`TraceError::Stalled`]), the blend definition's, the budget's and the stop's.
pub fn trace(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        false,
        &closed::Rims::new(body),
        budget,
        stop,
    )
}

/// [`trace`] with the closed chains' rims `rims`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_on_rims(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        false,
        rims,
        budget,
        stop,
    )
}

/// Row `BL16u`: [`trace`], with a link whose foot is off its face from the start (where
/// [`trace`] refuses [`TraceError::StartsOutside`]) traced on a smooth neighbour of that face
/// instead, the first in the face's loop order whose run starts on its face and marches. The
/// insert does not splice such a run yet, so [`crate::blend`] plans with [`trace`].
///
/// # Errors
///
/// [`trace`]'s.
pub fn trace_across_seams(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        true,
        &closed::Rims::new(body),
        budget,
        stop,
    )
}

/// [`trace_across_seams`], and whether a run was traced off its edge's own faces before it
/// ended. `before` is [`trace_on_rims`]'s trace of
/// the same chain, whose links that start where they did there are not traced again.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_tried(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    before: Option<&Trace>,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> (Result<Trace, TraceError>, bool) {
    traced_off(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        None,
        true,
        before,
        [None; 2],
        rims,
        budget,
        stop,
    )
}

/// Row `BL16r`: [`trace`] with every rail on a face of `past` marched on its support
/// continued past the face, the plane or other surface extended, not trimmed. Such a rail
/// never leaves: its first foot may lie off its face (where [`trace`] refuses
/// [`TraceError::StartsOutside`], an [`crate::Overflow::Off`] link), and it runs on to the
/// join or the march's limit ([`Run::past`]). A rail on any other face ends where it
/// leaves, as in [`trace`], or, where its first foot lies off its face or the first station
/// is not decided there, runs on a smooth neighbour of its face as in
/// [`trace_across_seams`] (row `BL63`). Each span is certified as [`trace`]'s are, on the support's
/// surface, so [`Run::bound`] holds for the continued rails too; a run with a continued
/// rail is always marched, never the closed-form run (that one ends its rails on the
/// face's boundary), and its [`Run::exact`] is the blend's own closed form where the
/// supports allow one (a chamfer between planes is a plane).
///
/// The sheet runs past the face for a later cut: by the faces beyond it, which this does
/// not do.
///
/// # Errors
///
/// As [`trace`], less [`TraceError::StartsOutside`] on a face of `past`.
#[allow(clippy::too_many_arguments)]
pub fn trace_past(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced_past(
        body,
        chain,
        size,
        section,
        tolerance,
        past,
        &closed::Rims::new(body),
        budget,
        stop,
    )
}

/// [`trace_past`], the faces' edges listed in `rims` ([`closed::Rims`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn traced_past(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body, chain, size, section, tolerance, past, true, rims, budget, stop,
    )
}

/// Row `PT17`: [`traced_past`] with each run's march past its open ends stopped at `to`
/// where given (the station before which the ball's centres fold back, so the band ends
/// there rather than at the WR-609 reach).
#[allow(clippy::too_many_arguments)]
pub(crate) fn traced_past_to(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    to: [Option<f64>; 2],
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced_off(
        body, chain, size, section, tolerance, past, None, true, None, to, rims, budget, stop,
    )
    .0
}

/// Row `PF997`: [`trace_on_rims`] with the chain's end link `link`, whose first station is off
/// its face ([`TraceError::StartsOutside`]), traced with both rails on their supports
/// continued ([`Run::past`]), as [`trace_past`] continues a face of every link: the pin's rail
/// past the chain's end, which its End trims (`leaves_past_an_end`). Every other link is
/// traced as [`trace_on_rims`] traces it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_past_end(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    link: EdgeId,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced_off(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        Some(link),
        false,
        None,
        [None; 2],
        rims,
        budget,
        stop,
    )
    .0
}

#[allow(clippy::too_many_arguments)]
fn traced(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    neighbours: bool,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced_off(
        body, chain, size, section, tolerance, past, None, neighbours, None, [None; 2], rims,
        budget, stop,
    )
    .0
}

/// [`traced`], and whether a run was traced off its edge's own faces (row `BL16u`) before
/// it ended, with a trace or a refusal.
#[allow(clippy::too_many_arguments)]
fn traced_off(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    past_link: Option<EdgeId>,
    neighbours: bool,
    before: Option<&Trace>,
    to: [Option<f64>; 2],
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> (Result<Trace, TraceError>, bool) {
    let go = |centred: bool, budget: &mut Budget| {
        let mut off = false;
        let trace = trace_links(
            body, chain, size, section, tolerance, past, past_link, neighbours, centred, before,
            to, rims, &mut off, budget, stop,
        );
        (trace, off)
    };
    let (trace, off) = go(false, budget);
    let first = match trace {
        Err(
            first @ (TraceError::Station { edge, .. }
            | TraceError::EndBall { edge, .. }
            | TraceError::Folds { edge, .. }
            | TraceError::Stalled { edge, .. }
            | TraceError::StartsOutside { edge, .. }),
        ) if past.is_empty() && past_link.is_none() && centre::may_hold(body, edge) => first,
        trace => return (trace, off),
    };
    // where a plane square to an edge misses the ball's centre, or holds a ball whose foot is
    // beyond the arc (row `PF900`), the whole chain once more on its centre conics ([`centre`]),
    // kept where its balls meet at the joins; else the first error.
    // Retry, declared (RD74, PF1913; scx's own, [`Owed::ScxRetry`] on each run it traces): the pin builds
    // such rounds on the centre conic up front (`fillet_exact::rational::plane_section`), it
    // never traces the edge first; removal: decide the conic spine up front
    let (again, again_off) = go(true, budget);
    let joined = again.and_then(|t| {
        centre::joined(body, chain, t.runs(), tolerance.mm(), budget).map(|ok| ok.then_some(t))
    });
    match joined {
        Ok(Some(mut t)) => {
            for run in &mut t.runs {
                run.retried = run.retried.or(Some(Owed::ScxRetry));
            }
            (Ok(t), again_off)
        }
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => (Err(e), off),
        _ => (Err(first), off),
    }
}

/// How [`trace_links`] asked a link: its measures at the middle, the station it started from
/// (`None` at its middle), its joins and the links across them, how far its rails ran on past
/// its ends, and [`LinkAsk::on_beside`].
type LinkAsked = (
    crate::chain::Measured,
    Option<f64>,
    [Option<VertexId>; 2],
    [Option<EdgeId>; 2],
    [Option<f64>; 2],
    [bool; 2],
);

/// Row `PF101`: the refusal of the first link left waiting ([`Begun::Waits`]) where `e` ends
/// the trace after it, as where the trace had stopped at that link: a spent budget or a stop
/// stands.
fn first_waiting<A, B>(waiting: &[(usize, A, B, TraceError)], e: TraceError) -> TraceError {
    match (e, waiting.first()) {
        (TraceError::Exhausted(_) | TraceError::Stopped, _) | (_, None) => e,
        (_, Some((.., outside))) => *outside,
    }
}

/// Row `PF101`: per join of edge `e` (`joins`, the links across them `beside`), whether the
/// link across was traced (`traced`) on `e`'s own two faces, joined there, and runs on
/// smoothly into `e` ([`crate::chain::runs_on`]): the chain's run on those faces goes on past
/// the join, as at a split of its faces ([`split_on_its_faces`], row `PF1906`). Row `PF4890`:
/// or on one of `e`'s faces at a plain Join (`plain`, [`Chain::plain_at`]: the side edge
/// between the other two read smooth), the pin's smooth sequence of edges traced as one spine
/// from its end section (`c3_trace_start`): pin #30837's step round, whose foot on the step's
/// wall is on the wall only from the join with the round run up the bottom round.
///
/// # Errors
///
/// Those of reading the edges' run at the join.
fn on_beside<'r>(
    body: &Brep,
    e: EdgeId,
    joins: [Option<VertexId>; 2],
    beside: [Option<EdgeId>; 2],
    plain: [bool; 2],
    traced: impl Fn(EdgeId) -> Option<&'r Run>,
) -> Result<[bool; 2], TraceError> {
    let Some(edge) = body.edge(e) else {
        return Ok([false; 2]);
    };
    let mut own: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    own.sort_unstable();
    let mut out = [false; 2];
    for (((slot, join), x), plain) in out.iter_mut().zip(joins).zip(beside).zip(plain) {
        let (Some(v), Some(x)) = (join, x) else {
            continue;
        };
        let Some(r) = traced(x) else {
            continue;
        };
        let mut faces = r.faces();
        faces.sort_unstable();
        // row PF4890: or on one of `e`'s faces, the other two meeting smoothly at the join
        // (a plain Join, [`Chain::plain_at`]): the pin's smooth sequence, one spine traced
        // from its end section on (`c3_trace_start`)
        let shares = faces.iter().filter(|f| own.contains(f)).count();
        *slot = (own == faces || (plain && shares == 1))
            && r.joined_at(Some(v))
            && crate::chain::runs_on(body, e, x, v)?;
    }
    Ok(out)
}

/// The run `r` of the link of `ask`, started at `first`, with a rail that ran out at an open
/// end short of its support's edge there run on until it crosses it (row `PT10b`,
/// [`crate::runout::run_on`]), at most `most_on` times; and how far its ends ran on.
fn ran_on_out(
    ask: &LinkAsk<'_, '_>,
    mut r: Run,
    first: Option<f64>,
    tv: [f64; 2],
    most_on: usize,
    budget: &mut Budget,
) -> Result<(Run, [Option<f64>; 2]), TraceError> {
    let mut on = [None; 2];
    for _ in 0..most_on {
        let want = crate::runout::run_on(
            ask.body,
            &r,
            ask.joins,
            tv,
            on,
            |e| ask.rims.is_asked(e),
            |v| ask.rims.meets(r.sole(), v),
            budget,
            ask.stop,
        )
        .map_err(|m| match m {
            crate::runout::Missed::Exhausted(x) => TraceError::Exhausted(x),
            _ => TraceError::Stopped,
        })?;
        if want == [None; 2] {
            break;
        }
        for (slot, w) in on.iter_mut().zip(want) {
            if w.is_some() {
                *slot = w;
            }
        }
        r = ask.run_from::<Whole>(first, true, on, budget)?;
    }
    Ok((r, on))
}

#[allow(clippy::too_many_arguments)]
fn trace_links(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    past_link: Option<EdgeId>,
    neighbours: bool,
    centred: bool,
    before: Option<&Trace>,
    to: [Option<f64>; 2],
    rims: &closed::Rims<'_>,
    off: &mut bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    let links = chain.links();
    let n = links.len();
    let mut restarted = Vec::new();
    let mut lone_off = None;
    let unfolded = crate::wedge::measured(body, chain, size, section, budget, stop)?;
    let (mut measured, retried) = (unfolded.value, unfolded.retried);
    // each link's first face on the chain's side (#24995)
    let sizes = chain.link_sizes(body, size);
    let edges: Vec<EdgeId> = links.iter().map(super::chain::Link::sole).collect();
    let straight = crate::chamfer_section::on_chain(
        body,
        &edges,
        &sizes,
        section,
        rims,
        &mut measured,
        tolerance.mm(),
        budget,
        stop,
    )?;
    let size_of = |e: EdgeId| {
        links
            .iter()
            .position(|l| l.covers(e))
            .and_then(|k| sizes.get(k))
            .unwrap_or(size)
            .clone()
    };
    // row PF2362: the radial end sections, per pair at each joint, decided before tracing
    let mut sections = radial::joint_sections(
        body,
        chain,
        &measured,
        &size_of,
        section,
        rims,
        tolerance.mm(),
        budget,
        stop,
    )?;
    // row PF7410: where only a seam parts two links and the edge's planes do not cut the round
    // in order, the plane square to the centres' path, for both
    let cut = seam_joint::cut_seams(
        body,
        chain,
        &measured,
        &size_of,
        section,
        rims,
        tolerance.mm(),
        &mut sections,
        budget,
        stop,
    )?;
    // row PF997: the link past the chain's end has both its rails on their supports continued
    let own_past: Vec<FaceId> = past_link
        .and_then(|e| body.edge(e))
        .map_or_else(Vec::new, |edge| edge.fins().map(|f| f.face).collect());
    let sections_of = |e: EdgeId| {
        links
            .iter()
            .position(|l| l.covers(e))
            .and_then(|k| sections.get(k))
            .copied()
            .unwrap_or([None; 2])
    };
    let crossings = Crossings {
        across: cut.across,
        ..Crossings::default()
    };
    let whole = ChainSamples {
        body,
        chain,
        asked: rims.asked_edges(),
        section,
        tol: tolerance.mm(),
        scales: links
            .iter()
            .map(|l| size_of(l.sole()).scale().mm())
            .collect(),
        past: !(past.is_empty() || rims.is_whole_round()) || past_link.is_some(),
        stop,
        answer: std::cell::OnceCell::new(),
    };
    let ask_of = |e: EdgeId,
                  m: crate::chain::Measured,
                  joins: [Option<VertexId>; 2],
                  beside: [Option<EdgeId>; 2],
                  across: [bool; 2]| LinkAsk {
        cornered: chain.is_cornered(),
        sections: sections_of(e),
        spined: [false; 2],
        waits: [false; 2],
        on_beside: [false; 2],
        body,
        rims,
        e,
        m,
        joins,
        beside,
        rolled: rolls_onto(
            body,
            chain,
            e,
            (joins, beside),
            sections_of(e),
            size_of(e).scale().mm(),
        ),
        size: size_of(e),
        section,
        tol: tolerance.mm(),
        past: if past_link == Some(e) {
            &own_past
        } else {
            past
        },
        neighbours,
        centred,
        to,
        across,
        plain: joins.map(|j| j.is_some_and(|v| chain.plain_at(v))),
        route: None,
        crossed: [false; 2],
        whole: Some(&whole),
        crossings: Some(&crossings),
        stop,
    };
    // whether the side edge at joint `v` between links `from` and `to` leans toward `to`
    // ([`leans_toward`]): `to`'s rail meets it before the joint, and the ball there, the one
    // ball both links hold, is `to`'s
    let leans_to = |v: VertexId, from: EdgeId, to: EdgeId| {
        side_between(body, from, to, v)
            .is_some_and(|x| leans_toward(body, x, to, v, size_of(to).scale().mm()))
    };
    // per link, its ends that run on past the vertex to the other link's section across a
    // sharp side edge by the first-order bound (row `PF1613`, [`Chain::behind_at`]): the end
    // of the link the side edge does not lean toward. A side edge square to the chain or
    // leaning toward the link before leaves the section that link's (row PF4403)
    let across_of = |k: usize,
                     link: &crate::chain::Link,
                     joins: [Option<VertexId>; 2],
                     beside: [Option<EdgeId>; 2]| {
        let (before, after) = (
            usize::from(!link.is_forward()),
            usize::from(link.is_forward()),
        );
        let mut ends = [false; 2];
        if (k > 0 || chain.is_closed())
            && let (Some(slot), Some(Some(v)), Some(Some(prev))) =
                (ends.get_mut(before), joins.get(before), beside.get(before))
        {
            *slot = chain.behind_at(*v) && !leans_to(*v, *prev, link.sole());
        }
        if (k + 1 < n || chain.is_closed())
            && let (Some(slot), Some(Some(v)), Some(Some(next))) =
                (ends.get_mut(after), joins.get(after), beside.get(after))
        {
            *slot = chain.behind_at(*v) && leans_to(*v, link.sole(), *next);
        }
        ends
    };
    let across_of_edge =
        |e: EdgeId, joins: [Option<VertexId>; 2], beside: [Option<EdgeId>; 2]| match links
            .iter()
            .position(|l| l.covers(e))
        {
            Some(k) => links
                .get(k)
                .map_or([false; 2], |l| across_of(k, l, joins, beside)),
            None => [false; 2],
        };
    // per link, its run and how it was asked, in chain order once every link is traced
    let mut slots: Vec<Option<(Run, LinkAsked)>> = vec![None; n];
    // row PF101: links whose start at a join waits for the link across it ([`Begun::Waits`]),
    // with their refusal at the middle; the first such refusal is the trace's where none starts
    let mut waiting: Vec<(usize, LinkAsk<'_, '_>, [f64; 2], TraceError)> = Vec::new();
    // row PF7176: the links whose run is the trace before's, its joints with each other settled
    // there
    let mut kept = vec![false; n];
    for ((k, link), m) in links.iter().enumerate().zip(measured) {
        let same = |first| before.and_then(|b| b.same_across_seams(link.sole(), centred, first));
        let (joins, beside) = link_context(body, chain, k, link)?;
        if let Some(r) = same(None) {
            *off |= off_own(body, r);
            if let Some(k) = kept.get_mut(k) {
                *k = true;
            }
            if let Some(slot) = slots.get_mut(k) {
                *slot = Some((r.clone(), (m, None, joins, beside, [None; 2], [false; 2])));
            }
            continue;
        }
        let (_, tv) = curve_of(body, link.sole())?;
        let traced = |x: EdgeId| {
            slots
                .iter()
                .flatten()
                .find(|(r, _)| r.covers(x))
                .map(|s| &s.0)
        };
        // across seams, a join waits for a link of the chain not traced yet, unless the edge
        // is split there on its own faces, which starts it as before (row PF1906)
        // perf: a link left waiting lets the later links trace before a refusal (row PF101;
        // 24318's refused call +7%)
        let mut waits = [false; 2];
        for (w, (j, x)) in waits.iter_mut().zip(joins.iter().zip(beside)) {
            if let (true, Some(v), Some(x)) = (neighbours && n > 1, *j, x)
                && links.iter().any(|l| l.covers(x))
                && traced(x).is_none()
            {
                *w = !split_on_its_faces(body, link.sole(), v)?;
            }
        }
        let ask = LinkAsk {
            waits,
            on_beside: on_beside(
                body,
                link.sole(),
                joins,
                beside,
                joins.map(|j| j.is_some_and(|v| chain.plain_at(v))),
                traced,
            )?,
            ..ask_of(
                link.sole(),
                m,
                joins,
                beside,
                across_of(k, link, joins, beside),
            )
        };
        let begun = match started::<Whole, _>(&ask, n, tv, same, budget) {
            Ok(b) => b,
            // a link waiting before this one refuses first, as where it was traced alone
            Err(e) => return Err(first_waiting(&waiting, e)),
        };
        let Started {
            first,
            out: r,
            before: ran_on,
            off: middle_off,
        } = match begun {
            Begun::Started(s) => s,
            Begun::Waits(outside) => {
                waiting.push((k, ask, tv, outside));
                continue;
            }
        };
        if let Some(t) = first {
            restarted.push((link.sole(), t));
        }
        if n == 1 {
            lone_off = middle_off.map(|f| (link.sole(), f));
        }
        if let Some(k) = kept.get_mut(k) {
            *k = ran_on;
        }
        // the trace before ran a restarted link on already
        let most_on = if ran_on { 0 } else { crate::runout::RUN_ON };
        let (r, on) = ran_on_out(&ask, r, first, tv, most_on, budget)
            .map_err(|e| first_waiting(&waiting, e))?;
        *off |= off_own(body, &r);
        if let Some(slot) = slots.get_mut(k) {
            *slot = Some((r, (m, first, joins, beside, on, ask.on_beside)));
        }
    }
    // row PF101: each waiting link from the joins that waited, now that the links across are
    // traced: [`run`] marches from a join where that link's run is on this link's own two
    // faces and runs on past it ([`on_beside`]); else the first waiting link's refusal stands
    for (k, ask, tv, outside) in std::mem::take(&mut waiting) {
        let traced = |x: EdgeId| {
            slots
                .iter()
                .flatten()
                .find(|(r, _)| r.covers(x))
                .map(|s| &s.0)
        };
        let on_beside = on_beside(body, ask.e, ask.joins, ask.beside, ask.plain, traced)?;
        let ask = LinkAsk { on_beside, ..ask };
        let Some((t, r)) = started_at_join(&ask, tv, budget)? else {
            return Err(outside);
        };
        restarted.push((ask.e, t));
        let (r, on) = ran_on_out(&ask, r, Some(t), tv, crate::runout::RUN_ON, budget)?;
        *off |= off_own(body, &r);
        if let Some(slot) = slots.get_mut(k) {
            *slot = Some((
                r,
                (ask.m, Some(t), ask.joins, ask.beside, on, ask.on_beside),
            ));
        }
    }
    let (mut runs, asked): (Vec<Run>, Vec<LinkAsked>) = slots.into_iter().flatten().unzip();
    // a link beside a still ball ends on the section through its centre (row `PF896`), which
    // need not be at the vertex they join at
    let mut again: Vec<Option<[Option<f64>; 2]>> = vec![None; n];
    for (k, still) in runs.iter().enumerate() {
        let Some(c) = still.closed().and_then(|c| c.still) else {
            continue;
        };
        for (j, (r, (_, _, joins, beside, on, _))) in runs.iter().zip(&asked).enumerate() {
            if j == k || r.closed().is_some_and(|c| c.still.is_some()) {
                continue;
            }
            for (end, (join, e)) in joins.iter().zip(beside).enumerate() {
                if *e != Some(still.sole()) || !still.joined_at(*join) {
                    continue;
                }
                budget.charge(1)?;
                if let Some(t) = closed::still::section(body, r, end, c)?
                    && let Some(slot) = again.get_mut(j)
                    && let Some(to) = slot.get_or_insert(*on).get_mut(end)
                {
                    *to = Some(t);
                }
            }
        }
    }
    // a joint that turns within the pin's tangency tolerance (row `PF979`): the sections square
    // to each link's own edge at the vertex hold two balls `size` times the turn apart, so one
    // link runs on or back to the section of its spine that holds the other's ball there, one
    // section both reach (the pin's Join). The next link moves where its spine has that
    // section, else the one before
    let pairs = n - usize::from(!chain.is_closed());
    // row PF7176: a joint of two links the trace before ran is as that trace left it: moved
    // again from runs that end at it already, one link would be marched without the crossing
    // it was moved onto
    let settled =
        |k: usize, next: usize| kept.get(k) == Some(&true) && kept.get(next) == Some(&true);
    // row PF2362: whether link `k`'s end `end` takes a radial section
    let on_radial = |k: usize, end: usize| {
        sections
            .get(k)
            .and_then(|s| s.get(end))
            .is_some_and(Option::is_some)
    };
    // the joints joined across a sharp side edge: the first link, its end there, the second,
    // its end there, and the vertex
    let mut cuts: Vec<(usize, usize, usize, usize, VertexId)> = Vec::new();
    for k in 0..pairs {
        let next = (k + 1) % n;
        let (Some(a), Some(b), Some(la), Some(lb)) =
            (runs.get(k), runs.get(next), links.get(k), links.get(next))
        else {
            continue;
        };
        let still = |r: &Run| r.closed().is_some_and(|c| c.still.is_some());
        let edge = body
            .edge(la.sole())
            .ok_or_else(|| TraceError::NoEdge { edge: la.lead() })?;
        let v = if la.is_forward() {
            edge.end().id()
        } else {
            edge.start().id()
        };
        // row PF8003: a smooth joint of a link on its centre curve (a mitre of two rounds): the
        // ball there touches both rounds on their rails, and where the walls lean it is not in
        // the next link's section square to its edge
        let centred = |r: &Run| -> Result<bool, TraceError> {
            let spine = r.blend().spine().single();
            let rounds = r.blend().supports().each_ref().map(|s| match s.surface() {
                Surface::Cylinder(c) => Some(c.radius()),
                _ => None,
            });
            // a chamfer held from its edge has no ball: its spine may be the curve its faces meet
            // in, which is not the edge's own (row PF5548)
            Ok(!r.blend().held_along()
                && matches!(rounds, [Some(a), Some(b)] if (a - b).mm().abs() <= r.tolerance())
                && matches!(spine, Some(Curve::Ellipse(_) | Curve::Nurbs(_)))
                && spine != Some(curve_of(body, r.sole())?.0))
        };
        let on_centre = [centred(a)?, centred(b)?];
        let turns = chain.turns_at(v);
        if settled(k, next) || still(a) || still(b) || !(turns || on_centre[0] != on_centre[1]) {
            continue;
        }
        let (ea, eb) = (usize::from(la.is_forward()), usize::from(!lb.is_forward()));
        // row PF2362: a joint on a radial section pair is decided already
        if on_radial(k, ea) || on_radial(next, eb) {
            continue;
        }
        // across a sharp side edge (row `PF1613`) the two links' sections square to their own
        // edges differ by the side faces' angle on their other faces: the Join is one link's
        // section, and the other's rails end where they cross its plane. The pin always takes
        // the first link's. scx does too, but for a joint by the first-order bound
        // ([`Chain::behind_at`]) whose side edge leans toward the second link: there it takes
        // the second's, whose rail meets that edge before the joint (`second_owns` below)
        if chain.across_at(v) {
            cuts.push((k, ea, next, eb, v));
            continue;
        }
        let mut moved = None;
        for (from, fe, to, te, j, leads) in [
            (a, ea, b, eb, next, on_centre[0]),
            (b, eb, a, ea, k, on_centre[1]),
        ] {
            if !turns && !leads {
                continue;
            }
            let Some((c, _)) = centre::end_ball(body, from, fe, budget)? else {
                continue;
            };
            if let Some(t) = closed::still::section(body, to, te, c)? {
                moved = Some((j, te, t));
                break;
            }
        }
        if let Some((j, end, t)) = moved
            && let Some((_, _, _, _, on, _)) = asked.get(j)
            && let Some(slot) = again.get_mut(j)
            && let Some(to) = slot.get_or_insert(*on).get_mut(end)
        {
            *to = Some(t);
        }
    }
    // per link, the ends moved on the two spines joined (row `PF2333`, [`LinkAsk::spined`])
    let mut spined = vec![[false; 2]; runs.len()];
    // per link, the ends past a turned joint whose crossing is proved (row PF3165,
    // [`LinkAsk::crossed`])
    let mut crossed = vec![[false; 2]; runs.len()];
    // per link, what the place of a joint moved to a rail's crossing owes (row PF6732)
    let mut met_along = vec![[None; 2]; runs.len()];
    // a smooth joint where one link's rail crosses the seam onto the other's face before the
    // join (rows `PF1006`, `PF1017`): the link runs to its crossing and the other to the
    // section that holds its ball there, one section both reach (the pin's Join), and no
    // roll-on piece is built between them. Where the other's spine holds no section there,
    // neither moves and the plan reads the crossing as its roll-on piece (row `BL47b`).
    for k in 0..pairs {
        let next = (k + 1) % n;
        let (Some(a), Some(b), Some(la), Some(lb)) =
            (runs.get(k), runs.get(next), links.get(k), links.get(next))
        else {
            continue;
        };
        let still = |r: &Run| r.closed().is_some_and(|c| c.still.is_some());
        let edge = body
            .edge(la.sole())
            .ok_or_else(|| TraceError::NoEdge { edge: la.lead() })?;
        let v = if la.is_forward() {
            edge.end().id()
        } else {
            edge.start().id()
        };
        // a joint that turns past rounding is taken only where the two spines join into one
        // (below), as the pin's one spine of the smooth sequence; one joined across a sharp
        // side edge is not (row `PF2333`)
        let turned = chain.turns_at(v);
        if settled(k, next) || still(a) || still(b) || chain.across_at(v) {
            continue;
        }
        let (ea, eb) = (usize::from(la.is_forward()), usize::from(!lb.is_forward()));
        // row PF2362: a joint on a radial section pair is decided already
        if on_radial(k, ea) || on_radial(next, eb) {
            continue;
        }
        let mut moved = Vec::new();
        let mut owed = None;
        for (from, fe, jf, to, te, jt) in [(a, ea, k, b, eb, next), (b, eb, next, a, ea, k)] {
            let cb = centre::crossing_ball(body, from, fe, to, te, budget, stop)?;
            let Some((t, c)) = cb else {
                continue;
            };
            // the crossing of a chamfer held along its sections is read by its sampled rate
            // (row PF6732), and with it both rails' ends of both links at the joint
            owed = from.blend().held_along().then_some(Owed::ChamferAlong);
            // a NURBS spine holds no section past its own end: at a turned joint the section
            // is read on the spine run on along the crossing link, as [`run`] then traces it
            // (a run on its edge's own curve only: a centre conic's spine is not on the
            // edge's parameter); a joint smooth to rounding reads the link's own spine
            let (cv, over) = curve_of(body, to.sole())?;
            let own = match to.blend() {
                // row PF5548: a chamfer held from the edge runs on the faces' own meeting there
                b if matches!(b.size(), scx_surface::blend::Size::Chords(_))
                    && b.spine().is_single() =>
                {
                    b.spine().own().clone()
                }
                _ => edge_piece(body, to.sole(), cv, over).unwrap_or_else(|| cv.clone()),
            };
            // row PF4306: at a smooth joint the section holding the crossing's ball may lie just
            // past the link's end (hell.sc's rim on the body before the hole's other features:
            // 0.15 past the wall link's start at a 5 mm chamfer); it is read on the spine run on
            // along the crossing link, the pin's one spine of the smooth sequence
            // (`create_smooth_edge_sequence`) that holds its one Join section
            // (`join::rolled_sides`)
            // row PF5145: a chamfer held from the edge measures its feet from the spine's point,
            // so past its edge's end its own curve run on is not the edge there: the section that
            // holds the crossing is read on the spine run on along the crossing link, the edge
            // the chamfer is held from (one section both links reach: the joint's step bridged)
            let chords = [to, from]
                .iter()
                .any(|r| matches!(r.blend().size(), scx_surface::blend::Size::Chords(_)));
            let own_held = if turned || chords {
                None
            } else {
                Some(closed::still::held(body, to, te, c)?)
            };
            let on = if own_held.is_none_or(|h| h.is_none())
                && to.blend().spine().single() == Some(&own)
            {
                let depth = to.blend().size().length().mm();
                let theirs = if chords && to.on_meeting {
                    next_rim(body, from.sole(), depth, budget, stop)?
                } else {
                    None
                };
                spine_past(
                    body,
                    to.sole(),
                    to.blend().spine(),
                    over,
                    te,
                    from.sole(),
                    to.blend().size().length().mm(),
                    chords && !turned,
                    theirs.as_ref(),
                )?
            } else {
                None
            };
            // a turned joint: the two links share one section only where their spines join
            // into one ([`spine_past`]), else the joint stays the turned one above
            // a link on its centre curve (a radial end elsewhere, row PF2811) holds the
            // section on its own spine, marched on past this join ([`rolls_onto`])
            let centred_to = (on_radial(jt, 0) || on_radial(jt, 1)) && !on_radial(jt, te);
            // row PF3165: a link on its centre curve (not the edge's own spine) whose join the
            // crossing link's rail is proved to cross past (hell.sc F20: the c1 links' rails
            // onto F6, turned 0.33 and 3.4 degrees at V78/V79) is traced again with its centre
            // curve marched on past that join ([`LinkAsk::crossed`]), and holds the section
            // there on that spine, the pin's one Join section of the two blends
            // (`join::rolled_sides`); only where the crossing is proved, above
            let past_crossing =
                turned && on.is_none() && !centred_to && to.blend().spine().single() != Some(&own);
            if turned && on.is_none() && !centred_to && !past_crossing {
                break;
            }
            // perf: a third trace of the link across, only at a turned joint whose crossing is
            // proved and whose link runs on its centre curve (row PF3165)
            let run_on = match asked.get(jt) {
                Some((m, first, joins, beside, on, on_beside)) if past_crossing => {
                    let mut cr = crossed.get(jt).copied().unwrap_or([false; 2]);
                    if let Some(end) = cr.get_mut(te) {
                        *end = true;
                    }
                    let ask = LinkAsk {
                        on_beside: *on_beside,
                        route: to.folds,
                        crossed: cr,
                        ..ask_of(
                            to.sole(),
                            *m,
                            *joins,
                            *beside,
                            across_of_edge(to.sole(), *joins, *beside),
                        )
                    };
                    Some(ask.run_from::<Whole>(*first, true, *on, budget)?)
                }
                _ => None,
            };
            let held = match (&on, &run_on) {
                (Some(spine), _) => closed::still::held_along(body, to, te, c, spine)?,
                // the crossing's section on the centre curve run on past the join, however far
                // from the vertex (the pin's one Join section, `join::rolled_sides`, has no
                // distance rule): hell.sc F20 0.16 mm at a 4 mm chamfer, the peg's concave round
                // then its front round 2.02 mm at a 2 mm round (`t_fillets.rs`), where the run on
                // rides the front plane and the first round's net inside their faces (row PF3332)
                (None, Some(r)) => closed::still::held(body, r, te, c)?,
                (None, None) => match own_held {
                    Some(h) => h,
                    None => closed::still::held(body, to, te, c)?,
                },
            };
            match held {
                Some(closed::still::Held::At(s)) => {
                    moved.extend([(jf, fe, t), (jt, te, s)]);
                    if on.is_some()
                        && let Some(end) = spined.get_mut(jt).and_then(|x| x.get_mut(te))
                    {
                        *end = true;
                    }
                    if run_on.is_some()
                        && let Some(end) = crossed.get_mut(jt).and_then(|x| x.get_mut(te))
                    {
                        *end = true;
                    }
                }
                Some(closed::still::Held::Vertex) => moved.push((jf, fe, t)),
                None => {}
            }
            break;
        }
        for (j, end, t) in moved {
            if let Some(slot) = met_along.get_mut(j).and_then(|x| x.get_mut(end)) {
                *slot = owed;
            }
            if let Some((_, _, _, _, on, _)) = asked.get(j)
                && let Some(slot) = again.get_mut(j)
                && let Some(to) = slot.get_or_insert(*on).get_mut(end)
            {
                *to = Some(t);
            }
        }
    }
    for ((((r, on), (m, first, joins, beside, _, on_beside)), sp), cr) in runs
        .iter_mut()
        .zip(again)
        .zip(asked)
        .zip(spined)
        .zip(crossed)
    {
        if let Some(on) = on {
            let across = across_of_edge(r.sole(), joins, beside);
            // the route its first trace chose stands (row PF3165): the moved ends were read
            // on that run's spine
            let ask = LinkAsk {
                spined: sp,
                on_beside,
                route: r.folds,
                crossed: cr,
                ..ask_of(r.sole(), m, joins, beside, across)
            };
            *r = ask.run_from::<Whole>(first, true, on, budget)?;
            *off |= off_own(body, r);
        }
    }
    for (r, met) in runs.iter_mut().zip(met_along) {
        r.met_along = met;
    }
    for (first, fe, second, se, v) in cuts {
        // two cones of one quadratic form (equal chamfers on walls of one axis direction, row
        // PF1982) meet on a plane: both links end on it, their rib the common conic
        if let Some((frame, cone)) = cones_plane(body, runs.get(first), fe, runs.get(second), se, v)
        {
            let (Some(a), Some(b)) = (runs.get(first), runs.get(second)) else {
                continue;
            };
            let at = cones_ends([(a, fe), (b, se)], frame, v, budget)?;
            // the conic is made once, from the first link's ends, and both faces take it
            let ends = a
                .blend
                .supports()
                .iter()
                .zip(at[0])
                .map(|(s, t)| s.surface().point(s.rail().point(t)));
            let [p, q] = <[Point3; 2]>::try_from(ends.collect::<Vec<_>>()).map_err(|_| {
                TraceError::JoinUncrossed {
                    edge: a.lead(),
                    vertex: v,
                }
            })?;
            let fine = body.resolution().zone().mm() / 1024.0;
            let conic = conic_between(&cone, &frame, [p, q], fine).ok_or_else(|| {
                TraceError::JoinUncrossed {
                    edge: a.lead(),
                    vertex: v,
                }
            })?;
            for ((k, end), at) in [(first, fe), (second, se)].into_iter().zip(at) {
                if let Some(r) = runs.get_mut(k) {
                    r.end_on(end, at, (frame, Some(conic)), v);
                }
            }
            continue;
        }
        // the link the side edge leans toward owns the section (`across_of` ran the other on)
        let second_owns = chain.behind_at(v)
            && match (links.get(first), links.get(second)) {
                (Some(a), Some(b)) => leans_to(v, a.sole(), b.sole()),
                _ => false,
            };
        let (own, oe, other, xe) = if second_owns {
            (second, se, first, fe)
        } else {
            (first, fe, second, se)
        };
        let frame = join_plane(body, runs.get(own), oe, v)?;
        // the pin's `make_join_topology`: on the side with the side edge between the links,
        // the Join section ends where the rail of the link the side edge leans toward crosses
        // that edge (`SM_FV_RAIL_X_EDGEUSE`, `calc_rail_int_edgeuse`), its other end the same
        // ball's foot (`SM_FV_MATE`). Where the side edge stands off the plane through the
        // vertex (row PF4403), that rail left its face across the side edge short of the
        // plane, and the section is that link's at that crossing: its other rail ends there
        // too, and the other link's rails end where they cross that section's plane
        // row PF4916: a rail that crossed the side edge at the plane itself ends on the Join
        if let Some(a) = runs.get_mut(own) {
            a.join_tie(oe, frame, v);
        }
        let frame = match runs.get(own).and_then(|a| a.side_crossing(oe, frame)) {
            Some(t) => {
                let at = match runs.get(own) {
                    Some(a) => a.section_at(t, frame, v)?,
                    None => frame,
                };
                if let Some(a) = runs.get_mut(own) {
                    a.end_join_rail_at(oe, t);
                }
                at
            }
            None => frame,
        };
        // both links end on the one section's two vertices (row PF4403, the pin's
        // `make_join_topology`): the owning link's foot on the face they share
        // (`SM_FV_MATE`), and its other rail's crossing of the side edge
        // (`SM_FV_RAIL_X_EDGEUSE`)
        let feet = match (runs.get(own), runs.get(other)) {
            (Some(a), Some(b)) => section_feet(body, (a, oe), b, v, budget, stop)?,
            _ => None,
        };
        if let Some(r) = runs.get_mut(other) {
            r.cut_at(xe, frame, v)?;
        }
        if let Some((fa, fb)) = feet {
            for (k, end, at) in [(own, oe, fa), (other, xe, fb)] {
                if let Some(slot) = runs.get_mut(k).and_then(|r| r.feet.get_mut(end)) {
                    *slot = Some((v, at, k == own));
                }
            }
        }
    }
    // row PF2362: the ends that took a radial section, for the groups (a run on the centre
    // curve is not read through a joined spine, `geom::groups`)
    for (r, s) in runs.iter_mut().zip(&sections) {
        for (slot, plane) in r.radial.iter_mut().zip(s) {
            *slot = plane.is_some();
        }
    }
    // row PF7410: a link cut at a seam's joint ends on a ball grown to its size
    for k in cut.links {
        if let Some(r) = runs.get_mut(k) {
            r.grown = true;
        }
    }
    Ok(Trace {
        runs,
        restarted,
        lone_off,
        centred,
        retried,
        straight,
    })
}

/// Per join of link `e` of `chain` (`joins` and the links across them, `beside`), whether
/// the link across may roll onto `e`'s face there (rows `PF1017`, `PF1212`), read from the
/// topology alone: a joint the chain does not turn at, where the two links share one face,
/// and an edge at the joint parts the link across's other face from `e`'s other face (the
/// seam its rail would cross, the pin's `join::rolled_sides`), and that seam leans toward
/// the link across ([`leans_toward`]), so the link across's rail meets it before the joint.
/// Whether a rail does cross it is read after the trace ([`centre::crossing_ball`]).
///
/// A link with a radial end section (`sections`, row `PF2362`) runs on its centre curve, which
/// is marched on past a join only where it rolls: at its other end, a joint the chain turns
/// at is read as one that does not (row PF2811). The link across's rail may cross onto this
/// link's face there too (20176 r1.9's link 9 onto link 12's face), and the section that holds
/// its ball at the crossing lies past the join on this link's centre curve, where the edge's
/// spine continued along the link across (`spine_past`) is not this link's spine. An end that
/// is itself radial ends on its radial plane and never rolls.
fn rolls_onto(
    body: &Brep,
    chain: &Chain,
    e: EdgeId,
    (joins, beside): Context,
    sections: [Option<radial::EndPlane>; 2],
    size: f64,
) -> [bool; 2] {
    let centred = sections.iter().any(Option::is_some);
    let faces_of = |x: EdgeId| -> Vec<FaceId> {
        body.edge(x)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let mine = faces_of(e);
    [0, 1].map(|j| {
        let (Some(Some(v)), Some(Some(b))) = (joins.get(j), beside.get(j)) else {
            return false;
        };
        if (chain.turns_at(*v) && !centred)
            || *b == e
            || sections.get(j).is_some_and(Option::is_some)
        {
            return false;
        }
        let theirs = faces_of(*b);
        let off: Vec<FaceId> = theirs
            .iter()
            .copied()
            .filter(|f| !mine.contains(f))
            .collect();
        let onto: Vec<FaceId> = mine
            .iter()
            .copied()
            .filter(|f| !theirs.contains(f))
            .collect();
        let ([off], [onto]) = (off.as_slice(), onto.as_slice()) else {
            return false;
        };
        body.vertex(*v).is_some_and(|vertex| {
            vertex.edges().any(|x| {
                let fs: Vec<FaceId> = x.fins().map(|f| f.face).collect();
                fs.len() == 2
                    && fs.contains(off)
                    && fs.contains(onto)
                    && leans_toward(body, x.id(), *b, *v, size)
            })
        })
    })
}

/// The one edge at `v` between the other faces of edges `a` and `b`, which share one face:
/// the side edge of a Join across it. `None` where they share no one face or no one edge at
/// `v` parts their other faces.
fn side_between(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> Option<EdgeId> {
    let faces_of = |x: EdgeId| -> Vec<FaceId> {
        body.edge(x)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let (fa, fb) = (faces_of(a), faces_of(b));
    let other = |own: &[FaceId], theirs: &[FaceId]| {
        let mut off = own.iter().copied().filter(|f| !theirs.contains(f));
        match (off.next(), off.next()) {
            (Some(f), None) => Some(f),
            _ => None,
        }
    };
    let (oa, ob) = (other(&fa, &fb)?, other(&fb, &fa)?);
    let vertex = body.vertex(v)?;
    let mut side = vertex.edges().filter(|e| {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.len() == 2 && fs.contains(&oa) && fs.contains(&ob)
    });
    match (side.next(), side.next()) {
        (Some(e), None) => Some(e.id()),
        _ => None,
    }
}

/// Whether seam `x` leaves joint `v` leaning toward link `b` across it, by more than the
/// zone over the blend's `size` (rows `PF1212`, `PF1629`): the cosine of the angle between
/// the two tangents leaving `v`, times `size`, passes the zone. Then `b`'s rail, standing
/// off its edge on the face the seam bounds by about `size`, meets the seam before the
/// joint (at that standoff times the angle's cotangent along `b`, which the cosine times the
/// standoff bounds below), and the ball there touches the other link's face past that
/// link's end. A seam square to the chain at the joint (the corner of a wall standing
/// on a tangent chain, where the line of the wall's front runs on into its corner arc) is
/// met by both rails at the joint's own section, within the zone: there is no crossing past
/// the joint to reach, and the run keeps to its edge. A tangent that cannot be read leans
/// toward nothing.
fn leans_toward(body: &Brep, x: EdgeId, b: EdgeId, v: VertexId, size: f64) -> bool {
    let (Some(seam), Some(across)) = (
        crate::runout::leaving(body, x, v),
        crate::runout::leaving(body, b, v),
    ) else {
        return false;
    };
    seam.dot(across) * size > body.resolution().zone().mm()
}

/// The plane of the Join section at `v` (row `PF1613`, the pin's
/// `FilletBrep::calc_join_section`): through the vertex, square to the edge of `first` there,
/// its end `end`.
///
/// # Errors
///
/// [`TraceError::NoEdge`], [`TraceError::NoVertex`]-like refusals as [`curve_of`] reads, and
/// [`TraceError::JoinUncrossed`] where the edge's tangent there gives no plane.
/// The plane the cones of two links joined across a sharp side edge at `v` meet on, where
/// both runs are exact cones of one quadratic form there ([`crate::cone_join::common_plane`],
/// row `PF1982`): over the ball about `v` that holds both runs' feet at their ends there,
/// taken twice (the rails' crossing lies between them).
fn cones_plane(
    body: &Brep,
    a: Option<&Run>,
    ea: usize,
    b: Option<&Run>,
    eb: usize,
    v: VertexId,
) -> Option<(Frame, Cone)> {
    let (a, b) = (a?, b?);
    let (Some(ExactRound::Cone(ka)), Some(ExactRound::Cone(kb))) = (a.exact(), b.exact()) else {
        return None;
    };
    let c = body.vertex(v)?.point();
    let mut reach: f64 = 0.0;
    for (r, end) in [(a, ea), (b, eb)] {
        for (s, run) in r.blend.supports().iter().zip(r.rails) {
            let t = if end == 0 { run[0] } else { run[1] };
            reach = reach.max((s.surface().point(s.rail().point(t)) - c).length());
        }
    }
    crate::cone_join::common_plane(&ka, &kb, c, 2.0 * reach, body.resolution()).map(|f| (f, ka))
}

/// Where the rails of two links whose cones meet on the plane `frame` at `v` end (row
/// `PF1982`, [`cones_plane`]), per link its rails' parameters. The links share one support
/// (the plate's top): its two rails end where they cross, the crossing nearest their ends at
/// the joint, found by Newton's method on the two rails in that support's uv from those ends
/// (the rails meet at the link's angle `k` there, their other crossing as far off as their
/// curvatures part them over that angle, so the iteration from ends `d k` apart takes the
/// near one), stopped where the gap no longer shrinks. Each other rail already ends on the
/// side edge at the joint, where both cones meet the walls; it stays, checked on the plane
/// within the tolerance it was traced to. Bisecting each rail against the plane, as
/// [`Run::crossings`] does, does not serve: the plane stands nearly tangent to the cones
/// along the joint, so it grazes the shared support's rails and the plane's distance cannot
/// place their ends.
///
/// # Errors
///
/// [`TraceError::JoinUncrossed`] where the links share no one support, a rail at the joint
/// stands off the plane, or the crossing is not found inside both rails' runs; a spent
/// budget.
fn cones_ends(
    [(a, ea), (b, eb)]: [(&Run, usize); 2],
    frame: Frame,
    v: VertexId,
    budget: &mut Budget,
) -> Result<[[f64; 2]; 2], TraceError> {
    let uncrossed = |r: &Run| TraceError::JoinUncrossed {
        edge: r.lead(),
        vertex: v,
    };
    let near =
        |r: &Run, end: usize, j: usize| r.rails.get(j).map(|x| if end == 0 { x[0] } else { x[1] });
    let shared = (0..2)
        .flat_map(|j| (0..2).map(move |k| (j, k)))
        .filter(|&(j, k)| a.faces.get(j).is_some() && a.faces.get(j) == b.faces.get(k))
        .collect::<Vec<_>>();
    let &[(ja, jb)] = shared.as_slice() else {
        return Err(uncrossed(b));
    };
    let (sa, sb) = (
        a.blend.supports().get(ja).ok_or_else(|| uncrossed(a))?,
        b.blend.supports().get(jb).ok_or_else(|| uncrossed(b))?,
    );
    let (ra, rb) = (sa.rail(), sb.rail());
    let mut t = [
        near(a, ea, ja).ok_or_else(|| uncrossed(a))?,
        near(b, eb, jb).ok_or_else(|| uncrossed(b))?,
    ];
    let gap = |t: [f64; 2]| ra.point(t[0]) - rb.point(t[1]);
    let mut best = gap(t).length();
    while best > 0.0 {
        budget.charge(1)?;
        let (ja1, jb1) = (
            ra.jet::<1>(t[0], Approach::Above),
            rb.jet::<1>(t[1], Approach::Above),
        );
        let (da, db) = (ja1.d[0], jb1.d[0]);
        let f = ja1.point - jb1.point;
        // [da, -db] [x, y] = -f
        let det = -da.x * db.y + db.x * da.y;
        if !(det != 0.0 && det.is_finite()) {
            break;
        }
        let x = (f.x * db.y - db.x * f.y) / det;
        let y = (da.y * f.x - da.x * f.y) / det;
        let next = [t[0] + x, t[1] + y];
        let g = gap(next).length();
        if !(g < best) {
            break;
        }
        (t, best) = (next, g);
    }
    let within =
        |r: &Run, j: usize, x: f64| r.rails.get(j).is_some_and(|run| run[0] <= x && x <= run[1]);
    if !(within(a, ja, t[0]) && within(b, jb, t[1])) {
        return Err(uncrossed(b));
    }
    let (o, n) = (frame.origin(), Vec3::from(frame.z()));
    let mut out = [[0.0; 2]; 2];
    for ((r, end, j, x), slot) in [(a, ea, ja, t[0]), (b, eb, jb, t[1])]
        .into_iter()
        .zip(&mut out)
    {
        for (i, s) in r.blend.supports().iter().enumerate() {
            let at = if i == j {
                x
            } else {
                let at = near(r, end, i).ok_or_else(|| uncrossed(r))?;
                let off = (s.surface().point(s.rail().point(at)) - o).dot(n);
                if !(off.abs() <= r.tol) {
                    return Err(uncrossed(r));
                }
                at
            };
            if let Some(slot) = slot.get_mut(i) {
                *slot = at;
            }
        }
    }
    Ok(out)
}

/// Row PF4403: a Join section's two vertices, per rail of the owning link and of the other
/// ([`section_feet`]).
type SectionFeet = ([Point3; 2], [Point3; 2]);

/// Row PF4403: the two vertices links `a` (the owner, ending at its end `ea`) and `b` joined
/// at `v` across a sharp side edge both end on, per rail of each, the pin's
/// `make_join_topology`: one shared section, `a`'s. Its end on the face both links roll on is
/// `a`'s foot there (`SM_FV_MATE`); its other end is where `a`'s other rail crosses the side
/// edge between the links' other faces (`SM_FV_RAIL_X_EDGEUSE`, `calc_rail_int_edgeuse`),
/// read as that rail end's foot on the side edge's curve. `None` where the links share no one
/// face or no one edge at `v` parts their other faces.
///
/// # Errors
///
/// A spent budget or a stop in the foot search on a NURBS side edge.
fn section_feet(
    body: &Brep,
    (a, ea): (&Run, usize),
    b: &Run,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SectionFeet>, TraceError> {
    let Some(p) = a.feet_at(ea) else {
        return Ok(None);
    };
    let shared = |k: usize| {
        b.faces
            .get(k)
            .and_then(|f| a.faces.iter().position(|g| g == f))
    };
    let (ja, jb) = match (shared(0), shared(1)) {
        (Some(j), None) => (j, 0),
        (None, Some(j)) => (j, 1),
        _ => return Ok(None),
    };
    let (qa, qb) = (1 - ja, 1 - jb);
    let (Some(&mate), Some(&own), Some(&fa), Some(&fb)) =
        (p.get(ja), p.get(qa), a.faces.get(qa), b.faces.get(qb))
    else {
        return Ok(None);
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let mut side = vertex.edges().filter(|e| {
        let mut fins = e.fins().map(|f| f.face);
        matches!(
            (fins.next(), fins.next(), fins.next()),
            (Some(x), Some(y), None) if (x == fa && y == fb) || (x == fb && y == fa)
        )
    });
    let (Some(edge), None) = (side.next(), side.next()) else {
        return Ok(None);
    };
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let x = match curve.invert_within(own, Some(interval), budget, stop) {
        Ok(i) => curve.foot_within(interval, own, i).point,
        Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TraceError::Stopped),
        Err(_) => return Ok(None),
    };
    let order = |j: usize, m: Point3, x: Point3| if j == 0 { [m, x] } else { [x, m] };
    Ok(Some((order(ja, mate, x), order(jb, mate, x))))
}

fn join_plane(
    body: &Brep,
    first: Option<&Run>,
    end: usize,
    v: VertexId,
) -> Result<Frame, TraceError> {
    let first = first.ok_or(TraceError::Stopped)?;
    let e = first.sole();
    let (curve, ts) = curve_of(body, e)?;
    let (t, side) = if end == 0 {
        (ts[0], Approach::Above)
    } else {
        (ts[1], Approach::Below)
    };
    let jet = curve.jet::<1>(t, side);
    let o = body.vertex(v).map_or(jet.point, scx_brep::Vertex::point);
    let z = jet.d[0];
    let x = if z.x.abs() <= z.y.abs() && z.x.abs() <= z.z.abs() {
        Vec3::X
    } else if z.y.abs() <= z.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    Frame::new(o, z, z.cross(x)).ok_or(TraceError::JoinUncrossed { edge: e, vertex: v })
}

/// A link's joins (its edge's start vertex, then its end's, where the chain goes on there)
/// and the links across them, the run's start side first.
type Context = ([Option<VertexId>; 2], [Option<EdgeId>; 2]);

/// The [`Context`] of `link`, link `k` of `chain`.
fn link_context(
    body: &Brep,
    chain: &Chain,
    k: usize,
    link: &crate::chain::Link,
) -> Result<Context, TraceError> {
    let links = chain.links();
    let n = links.len();
    let has_prev = k > 0 || chain.is_closed();
    let has_next = k + 1 < n || chain.is_closed();
    let (start_join, end_join) = if link.is_forward() {
        (has_prev, has_next)
    } else {
        (has_next, has_prev)
    };
    let edge = body
        .edge(link.sole())
        .ok_or_else(|| TraceError::NoEdge { edge: link.lead() })?;
    let joins = [
        start_join.then(|| edge.start().id()),
        end_join.then(|| edge.end().id()),
    ];
    let prev = k
        .checked_sub(1)
        .or_else(|| chain.is_closed().then(|| n - 1));
    let next = (k + 1 < n)
        .then_some(k + 1)
        .or_else(|| chain.is_closed().then_some(0));
    let edge_of = |i: Option<usize>| i.and_then(|i| links.get(i)).map(crate::chain::Link::sole);
    let beside = if link.is_forward() {
        [edge_of(prev), edge_of(next)]
    } else {
        [edge_of(next), edge_of(prev)]
    };
    Ok((joins, beside))
}

/// How far [`run`] traces a link (row `PF987`): the whole run, or only as far as its first
/// station, to read whether that station starts on the link's faces.
trait Reach {
    /// What the trace gives.
    type Out;
    /// The answer for a traced run.
    fn ran(run: Run) -> Self::Out;
    /// The answer where the first station is on both faces, if the trace stops there.
    fn first_on() -> Option<Self::Out>;
    /// The answer `out` noted as owing `owed` for a retry taken on the way to it (a run's
    /// [`Run::retried`]); unchanged where the answer carries no run.
    fn owing(out: Self::Out, _owed: Owed) -> Self::Out {
        out
    }
    /// The answer `out` with the run's seam-ball crossings (row `PF2076`, [`SeamCross`]);
    /// unchanged where the answer carries no run.
    fn seamed(out: Self::Out, _crosses: [Option<SeamCross>; 2]) -> Self::Out {
        out
    }
    /// The answer `out` noted as run on a centre spine an end of which was `grown`
    /// ([`Run::grown`]); unchanged where the answer carries no run.
    fn on_grown(out: Self::Out, _grown: bool) -> Self::Out {
        out
    }
    /// The answer `out` noted with the route [`planes_may_fold`] chose for it (a run's
    /// `folds`); unchanged where the answer carries no run.
    fn routed(out: Self::Out, _folds: (bool, bool)) -> Self::Out {
        out
    }
    /// The answer `out` noted with the distances a chamfer held from the edge was asked at (a
    /// run's [`Run::held_at`]); unchanged where the answer carries no run.
    fn held(out: Self::Out, _at: Option<HeldAt>) -> Self::Out {
        out
    }
    /// Whether the ball is judged along the edge before the trace ([`ball_regular`], the
    /// pin's `refuse_irregular_balls`, row `PF1292`): only a whole run is.
    const JUDGES: bool = false;
    /// Whether the trace stops at its first station once solved ([`Self::solved`]), so the
    /// closed-form run, which tells its feet against the faces as it goes, is not tried.
    const SOLVED: bool = false;
    /// The answer at the first station once solved, before its feet are told against the
    /// faces, if the trace stops there.
    fn solved(_faces: [FaceId; 2], _station: Station, _blend: &Blend) -> Option<Self::Out> {
        None
    }
    /// The answer where the trace stops at its first station and the ball stands still
    /// ([`closed::still::stands`]): its section is not one of the edge's.
    fn still() -> Option<Self::Out> {
        None
    }
    /// Whether the first station is read without its proof ([`SectionAt`]): Newton's root,
    /// settled to the share [`sections::SETTLED`] of the tolerance, for a judgement that is
    /// sampled whatever the station's proof. Only with [`Self::SOLVED`].
    const UNPROVED: bool = false;
    /// The answer at the first station read without its proof ([`Self::UNPROVED`]), before
    /// its feet are told against the faces.
    fn solved_near(_faces: [FaceId; 2], _near: FeetNear, _blend: &Blend) -> Option<Self::Out> {
        None
    }
}

/// The whole run.
struct Whole;

impl Reach for Whole {
    type Out = Run;
    const JUDGES: bool = true;
    fn ran(run: Run) -> Run {
        run
    }
    fn first_on() -> Option<Run> {
        None
    }
    fn owing(mut out: Run, owed: Owed) -> Run {
        out.retried = Some(owed);
        out
    }
    fn seamed(mut out: Run, crosses: [Option<SeamCross>; 2]) -> Run {
        out.seam_crosses = crosses;
        out
    }
    fn on_grown(mut out: Run, grown: bool) -> Run {
        out.grown |= grown;
        out
    }
    fn routed(mut out: Run, folds: (bool, bool)) -> Run {
        out.folds = Some(folds);
        out
    }
    fn held(mut out: Run, at: Option<HeldAt>) -> Run {
        out.held_at = at;
        out
    }
}

/// Only the first station (row `PF987`): the link starts on its faces.
struct FirstStation;

impl Reach for FirstStation {
    type Out = ();
    fn ran(_: Run) {}
    fn first_on() -> Option<()> {
        Some(())
    }
}

/// The first station where it is solved, before it is told against the faces (row `PF996`,
/// [`contact`]). A closed-form run has its feet on both faces already, and answers `None`.
struct AtFirst;

impl Reach for AtFirst {
    type Out = Option<Contact>;
    const SOLVED: bool = true;
    fn ran(_: Run) -> Option<Contact> {
        None
    }
    fn first_on() -> Option<Option<Contact>> {
        None
    }
    fn still() -> Option<Option<Contact>> {
        Some(None)
    }
    fn solved(faces: [FaceId; 2], station: Station, blend: &Blend) -> Option<Option<Contact>> {
        Some(Some(Contact {
            faces,
            station,
            blend: blend.clone(),
        }))
    }
}

/// [`AtFirst`] read without the station's proof (row `PF3811`): the band-cut check's
/// sections ([`crate::band_cut`]), a judgement sampled at 32 stations whatever their proofs,
/// as the pin's `ball_section_at` solves each by Newton alone. Every decision [`AtFirst`]
/// takes before and after its station is taken the same; only the station is Newton's root
/// ([`Blend::feet_from`], the root [`Blend::station_from`] proves), kept where it settles to
/// the share [`sections::SETTLED`] of the tolerance.
struct SectionAt;

impl Reach for SectionAt {
    type Out = Option<SectionNear>;
    const SOLVED: bool = true;
    const UNPROVED: bool = true;
    fn ran(_: Run) -> Option<SectionNear> {
        None
    }
    fn first_on() -> Option<Option<SectionNear>> {
        None
    }
    fn still() -> Option<Option<SectionNear>> {
        Some(None)
    }
    fn solved_near(
        faces: [FaceId; 2],
        near: FeetNear,
        blend: &Blend,
    ) -> Option<Option<SectionNear>> {
        Some(Some(SectionNear::of(faces, near, blend)))
    }
}

/// [`SectionAt`] with the blend the section was solved on: the sampled arm of the band-cut
/// check's sections (row `PF3746`), which solves every station of the edge on that one blend
/// as the pin's solver does, and so finds it where [`SectionAt`] finds a section.
struct BlendAt;

impl Reach for BlendAt {
    type Out = Option<BlendNear>;
    const SOLVED: bool = true;
    const UNPROVED: bool = true;
    fn ran(_: Run) -> Option<BlendNear> {
        None
    }
    fn first_on() -> Option<Option<BlendNear>> {
        None
    }
    fn still() -> Option<Option<BlendNear>> {
        Some(None)
    }
    fn solved_near(faces: [FaceId; 2], near: FeetNear, blend: &Blend) -> Option<Option<BlendNear>> {
        Some(Some(BlendNear {
            section: SectionNear::of(faces, near, blend),
            blend: blend.clone(),
        }))
    }
}

/// A section read without its proof ([`BlendAt`]) with the blend it was solved on.
#[derive(Debug, Clone)]
pub(crate) struct BlendNear {
    /// The section.
    pub(crate) section: SectionNear,
    /// The blend it was solved on: its supports, spine and size.
    pub(crate) blend: Blend,
}

/// The ball's section at one station read without its proof ([`SectionAt`]): its feet on
/// the surfaces of an edge's two faces, in the order of the faces.
#[derive(Debug, Clone, Copy)]
pub(crate) struct SectionNear {
    /// The faces, in the order of the feet.
    pub(crate) faces: [FaceId; 2],
    /// Newton's root: the feet, their parameters and the centre.
    pub(crate) near: FeetNear,
    /// Whether it is a chamfer's held from its edge ([`scx_surface::blend::Size::Chords`]): it
    /// has no ball, and its centre is the spine's point.
    pub(crate) held: bool,
}

impl SectionNear {
    /// The section `near` solved on `blend`.
    fn of(faces: [FaceId; 2], near: FeetNear, blend: &Blend) -> Self {
        Self {
            faces,
            near,
            held: matches!(blend.size(), scx_surface::blend::Size::Chords(_)),
        }
    }
}

/// One link's run as [`trace_links`] asks it, all but where it starts and how far its rails
/// run on past an open end.
struct LinkAsk<'a, 'b> {
    body: &'a Brep,
    rims: &'a closed::Rims<'b>,
    e: EdgeId,
    m: crate::chain::Measured,
    joins: [Option<VertexId>; 2],
    beside: [Option<EdgeId>; 2],
    size: Size,
    section: Section,
    tol: f64,
    past: &'a [FaceId],
    neighbours: bool,
    centred: bool,
    /// Per join, whether the link across may roll onto this link's face there
    /// ([`rolls_onto`]).
    rolled: [bool; 2],
    /// Where the march past each open end stops when nothing else runs it on
    /// ([`traced_past_to`]).
    to: [Option<f64>; 2],
    /// Per end, whether the link ends there on the other link's section across a sharp side
    /// edge by the first-order bound (row `PF1613`, [`Chain::behind_at`]): its march runs on
    /// past the vertex as past an open end, to cross that section's plane.
    across: [bool; 2],
    /// Per end, whether it is a plain Join of the chain, not one across a sharp side edge
    /// ([`Chain::plain_at`]): the plan read the side edge there smooth (row `PF2876`).
    plain: [bool; 2],
    /// Per end, whether the link's spine runs on past it along the link across the join,
    /// the two spines joined into one ([`spine_past`]): where the crossing rule moved this
    /// end there on that joined spine (row `PF2333`).
    spined: [bool; 2],
    /// Per end, whether a start at the join there waits for the link across it to be traced
    /// first (row `PF101`, [`on_beside`]): only in a trace across seams, where that link's
    /// run may be on this link's own faces.
    waits: [bool; 2],
    /// Per end, whether the link across the join there was traced on this link's own two
    /// faces, joined there and running on smoothly ([`on_beside`]): a start at that join is
    /// marched as at a split of its faces (row `PF1906`).
    on_beside: [bool; 2],
    /// Row `PF2602`: whether the link, a chain of one open edge, ends at a corner of the
    /// blend ([`Chain::is_cornered`]), so that it starts a quarter in where its middle is off.
    cornered: bool,
    /// Row `PF2362`: per end, the radial section it takes in place of the edge's plane,
    /// decided for the pair at that joint before any link is traced
    /// ([`radial::joint_sections`]).
    sections: [Option<radial::EndPlane>; 2],
    /// Row `PF3165`: the route the link's first trace chose ([`Run::folds`]), kept where it is
    /// traced again to moved ends, so that a parameter read on its first run's spine is
    /// applied on the same spine. `None` on a first trace.
    route: Option<(bool, bool)>,
    /// Row `PF3165`: per end, a joint the chain turns at where the link across's rail is
    /// proved to cross onto this link's face ([`centre::crossing_ball`]): the centre curve is
    /// marched on past the join there as at a rolled join ([`rolls_onto`]), so that the
    /// section holding the crossing's ball past the join is on this link's spine.
    crossed: [bool; 2],
    /// Row PF3742: whether the link's chain may be traced sampled, asked once for the whole
    /// chain ([`ChainSamples`]); `None` (a first station's read) keeps the certified march.
    whole: Option<&'a ChainSamples<'a>>,
    /// Row PF4258: the crossings [`planes_may_fold`] found for the chain's links, kept for the
    /// links' later starts in the same trace ([`Crossings`]); `None` (a first station's read)
    /// keeps none.
    crossings: Option<&'a Crossings>,
    stop: &'a Stop,
}

/// Row PF3742: whether a chain's links may be traced sampled (the decision site
/// `SampledTrace`'s `when`), asked of the whole chain at its first link's fork and kept for
/// the rest, so that no chain joins a sampled run to a certified one. A chain whose links
/// scx finishes by a certified step the sampled march does not feed is traced certified
/// throughout: a chain run on past a net's open end (the lens of row PF997). A link with one
/// end where its faces meet tangentially is traced sampled from that end (row PF4468,
/// [`Tracer::start_at_tangent_end`]), as the pin's trace starts there; one with two such ends
/// from its end's (row PF5800), to its start, where its leg closes ([`Tracer::march`]).
/// A link into a corner (another asked edge's blend at an end that is no join of its chain)
/// is traced sampled as the pin traces it (row PF3825): the corner is solved on the runs as
/// traced, as the pin solves it on its sampled ones, and a plane chamfer's rails are its
/// planes' meeting whatever the trace's accuracy ([`crate::geom::analytic_rail`]).
/// Read only where the mode takes the site, so Prove and Defer do none of its work.
struct ChainSamples<'a> {
    body: &'a Brep,
    chain: &'a Chain,
    /// The plan's asked edges and the chain's section, for a link's start at its vanishing end
    /// ([`samples_from_end`]).
    asked: &'a [EdgeId],
    section: Section,
    /// The chain's tolerance, and per link its size's scale, in mm.
    tol: f64,
    scales: Vec<f64>,
    /// Whether the chain runs on past an open end ([`trace_past`]); not a closed edge's round
    /// traced whole past its faces ([`closed::Rims::whole_round`]), which has none.
    past: bool,
    stop: &'a Stop,
    answer: std::cell::OnceCell<bool>,
}

impl ChainSamples<'_> {
    /// Whether every link of the chain may be traced sampled; a link whose ends cannot be
    /// read is traced certified, and so is its chain.
    ///
    /// # Errors
    ///
    /// [`TraceError::Exhausted`] and [`TraceError::Stopped`]: an interrupted reading is no
    /// answer, and is not kept as one.
    fn allows(&self, budget: &mut Budget) -> Result<bool, TraceError> {
        if let Some(&known) = self.answer.get() {
            return Ok(known);
        }
        let read = self.read(budget)?;
        Ok(*self.answer.get_or_init(|| read))
    }

    fn read(&self, budget: &mut Budget) -> Result<bool, TraceError> {
        if self.past {
            return Ok(false);
        }
        for (k, link) in self.chain.links().iter().enumerate() {
            let allowed = match self.link_allows(k, link, budget) {
                Ok(allowed) => allowed,
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                // its ends cannot be read
                Err(_) => false,
            };
            if !allowed {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn link_allows(
        &self,
        k: usize,
        link: &crate::chain::Link,
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let e = link.sole();
        let (joins, _) = link_context(self.body, self.chain, k, link)?;
        let within = self.tol / self.scales.get(k).copied().unwrap_or(1.0);
        let (_, ts) = curve_of(self.body, e)?;
        let v = vanishing(self.body, e, ts, joins, within, budget, self.stop)?;
        samples_from_end(
            self.body,
            self.asked,
            self.section,
            e,
            v,
            within,
            budget,
            self.stop,
        )
    }
}

impl LinkAsk<'_, '_> {
    /// [`run`] from `first` (the edge's middle where `None`), its rails run on to `on`, else
    /// to the ask's own `to`.
    fn run<R: Reach>(
        &self,
        first: Option<f64>,
        on: [Option<f64>; 2],
        budget: &mut Budget,
    ) -> Result<R::Out, TraceError> {
        self.run_from::<R>(first, false, on, budget)
    }

    /// [`Self::run`], marched from a join `first` where `from_join` and the link runs on
    /// there into a link on the same two faces ([`split_on_its_faces`], row PF1906).
    fn run_from<R: Reach>(
        &self,
        first: Option<f64>,
        from_join: bool,
        on: [Option<f64>; 2],
        budget: &mut Budget,
    ) -> Result<R::Out, TraceError> {
        self.run_with::<R>(first, from_join, on, self.neighbours, budget)
    }

    /// [`Self::run_from`], with neighbour swaps (row `BL16u`) as `neighbours` says.
    fn run_with<R: Reach>(
        &self,
        first: Option<f64>,
        from_join: bool,
        on: [Option<f64>; 2],
        neighbours: bool,
        budget: &mut Budget,
    ) -> Result<R::Out, TraceError> {
        let asked = self.m.reading.as_ref().ok();
        let held = asked
            .filter(|_| self.size.held_law(self.section))
            .and_then(|r| self.size.held(self.e, r.faces).ok().flatten())
            .map(|d| HeldAt {
                distances: d.map(Length::mm),
                scale: self.size.scale().mm(),
            });
        run::<R>(
            self.body,
            self.rims,
            self.e,
            &self.m,
            first,
            from_join,
            self.joins,
            self.beside,
            &self.size,
            self.section,
            self.tol,
            self.past,
            neighbours,
            self.centred,
            [
                self.rolled[0] || self.crossed[0],
                self.rolled[1] || self.crossed[1],
            ],
            [on[0].or(self.to[0]), on[1].or(self.to[1])],
            self.across,
            self.plain,
            self.spined,
            self.on_beside,
            self.sections,
            self.route,
            self.crossed,
            self.whole,
            self.crossings,
            budget,
            self.stop,
        )
        .map(|out| R::held(out, held))
    }
}

/// Row `PF5771`: whether a link's trace answered `traced` from its first station `first` looks
/// for a start on its own faces before a neighbour swap ([`run`]): only from its middle, in
/// a trace on the body's faces (`past` empty) of a chain's link, and only where the foot
/// starts outside a face not split at a join (`split`): the one answer [`started`] reads by
/// trying its stations, its own-face pass first (t2 1218zzFY: a station error, or a start at
/// a quarter or a join, is left to the swap).
fn probes_own_start<O>(
    traced: &Result<O, TraceError>,
    first: Option<f64>,
    past: &[FaceId],
    joins: [Option<VertexId>; 2],
    split: impl Fn(FaceId) -> bool,
) -> bool {
    first.is_none()
        && past.is_empty()
        && joins.iter().any(Option::is_some)
        && matches!(traced, Err(TraceError::StartsOutside { face, .. }) if !split(*face))
}

/// What [`own_face_start`]'s probe read at a station.
enum OwnProbe<O> {
    /// The trace before started the link there and ran it on: its run.
    Before(O),
    /// The first station touches the link's own faces.
    Touches,
    /// It does not.
    Off,
}

/// Row `PF5771`: the own-face start of a link [`started`] reads before a neighbour swap: the
/// first of `stations` that `probe` finds the trace before started at, or whose first station
/// touches the link's own faces, traced once from there by `trace` (its station, run, and
/// whether it is the trace before's). `None` where no station touches; an error where the
/// chosen station's trace refuses (t2 1218zzGM: kept, not replayed at the stations after nor
/// read as a neighbour's start), or a probe errs.
fn own_face_start<O, C: ?Sized>(
    stations: &[f64],
    cx: &mut C,
    mut probe: impl FnMut(f64, &mut C) -> Result<OwnProbe<O>, TraceError>,
    mut trace: impl FnMut(f64, &mut C) -> Result<O, TraceError>,
) -> Option<Result<(f64, O, bool), TraceError>> {
    for &t in stations {
        match probe(t, cx) {
            Ok(OwnProbe::Before(out)) => return Some(Ok((t, out, true))),
            Ok(OwnProbe::Touches) => return Some(trace(t, cx).map(|out| (t, out, false))),
            Ok(OwnProbe::Off) => {}
            Err(e) => return Some(Err(e)),
        }
    }
    None
}

/// Where a link starts ([`started`]): the station it is first traced from (`None` at its
/// middle), the answer there, and whether that answer is the trace before's.
struct Started<O> {
    first: Option<f64>,
    out: O,
    before: bool,
    /// The face the middle's foot is off, where the link started off its middle.
    off: Option<FaceId>,
}

/// What [`started`] finds: the link started, or (row `PF101`) no station off its joins
/// started it and a start at a join waits for the link across that join ([`LinkAsk::waits`]),
/// with the refusal at its middle.
enum Begun<O> {
    Started(Started<O>),
    Waits(TraceError),
}

/// The link of `ask`, in a chain of `n` links, traced from where it starts. A link of a
/// longer chain whose feet are off its faces at its middle (a wall standing over the chain's
/// end, an end running out past the body's outline) starts where they are on (row `PT15e`):
/// its first station is tried toward each join in turn, the march then reaching the end as
/// from the middle, and at each join last, in closed form only. `same` gives the trace
/// before's run where that started the link at the station given; `tv` is the edge's
/// parameter range. A join whose start waits ([`LinkAsk::waits`]) is not tried here, but by
/// [`started_at_join`] once the link across it is traced.
fn started<'r, R: Reach, S: Fn(Option<f64>) -> Option<&'r Run>>(
    ask: &LinkAsk<'_, '_>,
    n: usize,
    tv: [f64; 2],
    same: S,
    budget: &mut Budget,
) -> Result<Begun<R::Out>, TraceError> {
    let middle = ask.run::<R>(None, [None; 2], budget);
    // row PF2664: a lone edge starts a quarter in only where its middle's foot is off its
    // face by more than the tolerance; row PF5487: at a corner of the blend, or where the
    // foot is behind a curved end face at one of its ends ([`off_past_an_end`])
    let lone_off = match &middle {
        Err(TraceError::StartsOutside { face, .. }) if lone(n, ask.joins) => {
            (ask.cornered || off_past_an_end(ask, *face, budget)?)
                && !middle_on_boundary(ask, *face, budget)?
        }
        _ => false,
    };
    match middle {
        Err(outside @ TraceError::StartsOutside { face, .. })
            if (n > 1 && !split_at_join(ask.body, face, ask.joins)) || lone_off =>
        {
            // row PF1906: a join is a start only where no station before it marched
            let mut marched = false;
            let mut waited = false;
            let stations = if n > 1 {
                starts(tv, ask.joins, ask.neighbours)
            } else {
                lone_starts(tv)
            };
            // row PF5771: the swap onto a neighbour (row BL16u) is for a ball that never
            // touches the face. A chain's link whose ball touches its own two faces at a station
            // off its joins starts there first, on its own faces: the twisted notch's cap round,
            // its ball on the notch-bottom round over the 60% of the wall's edge next to the
            // join and on the wall past it, where the pin's rail rolls over onto the round
            // partway (`ProcessRollOver`). A route chosen from the geometry at the stations, not
            // a retry. Only in a trace on the body's faces: a chain the plan found off its face
            // from the start and traces past it (row BL63c, `traced_past`, the crease sheet's
            // plan) keeps the swap, its own-face start's sheet split refused (row PF5828)
            if n > 1 && ask.neighbours && ask.past.is_empty() {
                let inner: Vec<f64> = stations
                    .iter()
                    .copied()
                    .filter(|&t| t != tv[0] && t != tv[1])
                    .collect();
                let picked = own_face_start(
                    &inner,
                    budget,
                    |t, b| {
                        b.charge(1)?;
                        if let Some(r) = same(Some(t)) {
                            return Ok(OwnProbe::Before(R::ran(r.clone())));
                        }
                        match ask.run_with::<FirstStation>(Some(t), false, [None; 2], false, b) {
                            Ok(()) => Ok(OwnProbe::Touches),
                            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
                            Err(_) => Ok(OwnProbe::Off),
                        }
                    },
                    // its first station touches its own faces: traced from there on them, no
                    // swap asked, once
                    |t, b| ask.run_with::<R>(Some(t), false, [None; 2], false, b),
                );
                match picked {
                    Some(Ok((t, out, before))) => {
                        return Ok(Begun::Started(Started {
                            first: Some(t),
                            out,
                            before,
                            off: Some(face),
                        }));
                    }
                    // the own-face start chosen does not trace: its refusal stands, not a
                    // neighbour's start at another station (t2 1218zzGM)
                    Some(Err(e)) => return Err(e),
                    None => {}
                }
            }
            for t in stations {
                let at_join = t == tv[0] || t == tv[1];
                if at_join && marched {
                    continue;
                }
                if at_join && ask.waits.get(usize::from(t != tv[0])) == Some(&true) {
                    waited = true;
                    continue;
                }
                budget.charge(1)?;
                // the trace before started the link here, and ran it on already
                if let Some(r) = same(Some(t)) {
                    return Ok(Begun::Started(Started {
                        first: Some(t),
                        out: R::ran(r.clone()),
                        before: true,
                        off: Some(face),
                    }));
                }
                match ask.run_from::<R>(Some(t), at_join, [None; 2], budget) {
                    Ok(out) => {
                        return Ok(Begun::Started(Started {
                            first: Some(t),
                            out,
                            before: false,
                            off: Some(face),
                        }));
                    }
                    Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                    // a station off its faces is no start
                    Err(TraceError::StartsOutside { .. }) => {}
                    // a station that does not trace from there is no start: the link
                    // stays off its faces, as from its middle
                    Err(_) => marched = true,
                }
            }
            if waited && !marched {
                return Ok(Begun::Waits(outside));
            }
            Err(outside)
        }
        r => r.map(|out| {
            Begun::Started(Started {
                first: None,
                out,
                before: false,
                off: None,
            })
        }),
    }
}

/// Row `PF101`: the link of `ask` that [`started`] left waiting ([`Begun::Waits`]), started
/// at each join whose start waited, in the order [`starts`] gives, now that the link across
/// it is traced: the run and the join's station, or `None` where neither starts it.
fn started_at_join(
    ask: &LinkAsk<'_, '_>,
    tv: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<(f64, Run)>, TraceError> {
    for t in starts(tv, ask.joins, ask.neighbours) {
        let end = if t == tv[0] {
            0
        } else if t == tv[1] {
            1
        } else {
            continue;
        };
        if ask.waits.get(end) != Some(&true) {
            continue;
        }
        budget.charge(1)?;
        match ask.run_from::<Whole>(Some(t), true, [None; 2], budget) {
            Ok(r) => return Ok(Some((t, r))),
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            // as in [`started`]: a join that does not trace from there is no start
            Err(_) => {}
        }
    }
    Ok(None)
}

/// Row `PF987`: the edge and face of the first link of `chain` where that link's first
/// station starts off the face, as [`trace`] (or, with `neighbours`, [`trace_across_seams`])
/// starts that link: at its middle, then toward its join (row `PT15e`). Only the first
/// stations are traced, never the run; `None` where one is on both faces, or the link is
/// refused another way. The pin judges each edge of a chain on its own (one fillet solver
/// per edge, `FilletExecutive::load_fillet_solver`), so it reads an end link's overflow from
/// either end; this reads the other end's link of a walk that stopped at its first.
///
/// # Errors
///
/// The budget's and the stop's, and those of reading the chain's links.
#[allow(clippy::too_many_arguments)]
pub(crate) fn first_link_off(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    neighbours: bool,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<(EdgeId, FaceId)>>, TraceError> {
    let first = FirstAsk {
        body,
        chain,
        size,
        section,
        tolerance,
        neighbours,
        rims,
        stop,
        link: 0,
    };
    let Some(Retried {
        value: ask,
        retried,
    }) = first.ask(budget)?
    else {
        return Ok(Retried::clean(None));
    };
    let (_, tv) = curve_of(body, ask.e)?;
    let none = |_: Option<f64>| -> Option<&Run> { None };
    let off = match started::<FirstStation, _>(&ask, chain.links().len(), tv, none, budget) {
        Err(TraceError::StartsOutside { edge, face })
        | Ok(Begun::Waits(TraceError::StartsOutside { edge, face })) => Some((edge, face)),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Ok(_) | Err(_) => None,
    };
    Ok(Retried {
        value: off,
        retried,
    })
}

/// The first link of a chain, asked as [`trace`] asks it from its first station.
struct FirstAsk<'a, 'b> {
    body: &'a Brep,
    chain: &'a Chain,
    size: &'a Size,
    section: Section,
    tolerance: Length,
    neighbours: bool,
    rims: &'a closed::Rims<'b>,
    stop: &'a Stop,
    /// The index in the chain of the link asked.
    link: usize,
}

impl<'a, 'b> FirstAsk<'a, 'b> {
    /// The ask of the chain's link at `link`, measured as its chain is (its wedge, offsets
    /// and size the whole chain's); `None` where the chain has no such link. It owes what
    /// its chain's wedge owes (`crate::wedge`, RD16).
    fn ask(&self, budget: &mut Budget) -> Result<Option<Retried<LinkAsk<'a, 'b>>>, TraceError> {
        let Self {
            body,
            chain,
            size,
            section,
            stop,
            link: at,
            ..
        } = *self;
        let Some(link) = chain.links().get(at) else {
            return Ok(None);
        };
        let unfolded = crate::wedge::measured(body, chain, size, section, budget, stop)?;
        let mut measured = unfolded.value;
        let sizes = chain.link_sizes(body, size);
        let edges: Vec<EdgeId> = chain.links().iter().map(super::chain::Link::sole).collect();
        // the chain's trace notes the links read on the straight section
        let _straight = crate::chamfer_section::on_chain(
            body,
            &edges,
            &sizes,
            section,
            self.rims,
            &mut measured,
            self.tolerance.mm(),
            budget,
            stop,
        )?;
        let Some(m) = measured.get(at).copied() else {
            return Ok(None);
        };
        let (joins, beside) = link_context(body, chain, at, link)?;
        let size = sizes.into_iter().nth(at).unwrap_or_else(|| size.clone());
        Ok(Some(Retried {
            value: LinkAsk {
                cornered: chain.is_cornered(),
                body,
                rims: self.rims,
                e: link.sole(),
                m,
                joins,
                beside,
                rolled: rolls_onto(
                    body,
                    chain,
                    link.sole(),
                    (joins, beside),
                    [None; 2],
                    size.scale().mm(),
                ),
                size,
                section,
                tol: self.tolerance.mm(),
                past: &[],
                neighbours: self.neighbours,
                centred: false,
                to: [None; 2],
                across: [false; 2],
                plain: [false; 2],
                spined: [false; 2],
                waits: [false; 2],
                on_beside: [false; 2],
                // a first-station read keeps the edge's planes (its run never takes the
                // centre route the radial sections ride)
                sections: [None; 2],
                route: None,
                crossed: [false; 2],
                whole: None,
                crossings: None,
                stop,
            },
            retried: unfolded.retried,
        }))
    }
}

/// Where the ball of `size` on edge `e` alone touches the surfaces of its two faces at the
/// edge's middle, wherever on those surfaces that is (row `PF996`): the first station the
/// trace solves there, before it is told against the faces. The pin reads the contact in
/// the edge's middle section the same way, before its trace (`cylinder_rollover_supports`,
/// #15767). `None` where the run there is on both faces (the closed form took it) or the
/// trace refuses before its first station; a station not solved owes
/// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) ([`At::Unsolved`]).
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn contact(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<Contact>>, TraceError> {
    let mut out = Retried::clean(None);
    let asked = contacts_at(
        body,
        e,
        size,
        section,
        tolerance,
        &[None],
        budget,
        stop,
        |at| {
            out = match at {
                At::Contact(c) => Retried::clean(Some(*c)),
                At::None => Retried::clean(None),
                At::Unsolved => Retried {
                    value: None,
                    retried: Some(Owed::PinRetry),
                },
            };
            false
        },
    )?;
    out.retried = out.retried.or(asked);
    Ok(out)
}

/// What [`contacts_at`] finds at one station.
#[derive(Debug, Clone)]
pub(crate) enum At<C = Box<Contact>> {
    /// The ball's station there.
    Contact(C),
    /// Decided: no station there (the closed form took the run, a foot outside its face, or
    /// a ball whose offset folds over one of the faces, [`TraceError::TooTight`]: no ball of
    /// the size touches that face from its side; row `PF1495`, a round over a corner round
    /// narrower than it).
    None,
    /// The ask or the run refused there other than by the budget or the stop: the pin's
    /// `ball_section_at` finding none (RD11). The pin's own swallow, so a caller whose answer
    /// rests on it owes [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry).
    Unsolved,
}

/// [`contact`] at each station of `at` in turn (the edge's middle where `None`, else the
/// edge parameter given), each handed to `each` until it answers `false`. The pin solves its
/// ball's section along the edge the same way before its trace (`sides_wholly_off`). The
/// answer is what the ask itself owes, `None` where nothing.
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)] // `contact`'s reads, and the stations
pub(crate) fn contacts_at(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    at: &[Option<f64>],
    budget: &mut Budget,
    stop: &Stop,
    each: impl FnMut(At) -> bool,
) -> Result<Option<Owed>, TraceError> {
    contacts_along(
        body,
        &[e],
        e,
        size,
        section,
        tolerance,
        at,
        budget,
        stop,
        &closed::Rims::new(body),
        each,
    )
}

/// [`contacts_at`] on edge `e` as a link of the chain of `edges` (in order, `e` among
/// them): the ball's wedge, offsets and size are the chain's, as the trace measures them,
/// so a chamfer's offsets on a link between curved faces are its planar anchor's (the pin's
/// one solver radius along a tangent chain, #21937). `e` alone where `edges` make no chain
/// holding it. The stations read the body's faces through the caller's `rims`, which keep
/// what one station reads for the next (a still ball read by its face's curvature, row
/// `PF2412`).
#[allow(clippy::too_many_arguments)] // `contacts_at`'s, the chain and the rims
pub(crate) fn contacts_along(
    body: &Brep,
    edges: &[EdgeId],
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    at: &[Option<f64>],
    budget: &mut Budget,
    stop: &Stop,
    rims: &closed::Rims<'_>,
    mut each: impl FnMut(At) -> bool,
) -> Result<Option<Owed>, TraceError> {
    let ask = Along {
        body,
        edges,
        e,
        size,
        section,
        tolerance,
        rims,
        stop,
    };
    ask.read::<AtFirst, _>(at, budget, |found| {
        each(match found {
            At::Contact(c) => At::Contact(Box::new(c)),
            At::None => At::None,
            At::Unsolved => At::Unsolved,
        })
    })
}

/// [`contacts_along`]'s sections read without their proofs ([`SectionAt`]): for a judgement
/// sampled at its stations whatever their proofs (the band-cut check, row `PF3811`).
#[allow(clippy::too_many_arguments)] // `contacts_along`'s
pub(crate) fn sections_along(
    body: &Brep,
    edges: &[EdgeId],
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    at: &[Option<f64>],
    budget: &mut Budget,
    stop: &Stop,
    rims: &closed::Rims<'_>,
    each: impl FnMut(At<SectionNear>) -> bool,
) -> Result<Option<Owed>, TraceError> {
    let ask = Along {
        body,
        edges,
        e,
        size,
        section,
        tolerance,
        rims,
        stop,
    };
    ask.read::<SectionAt, _>(at, budget, each)
}

/// [`sections_along`]'s sections with the blend each was solved on ([`BlendAt`]): for the
/// band-cut check's sampled arm, which builds its edge's blend from one of them (row
/// `PF3746`).
#[allow(clippy::too_many_arguments)] // `contacts_along`'s
pub(crate) fn blends_along(
    body: &Brep,
    edges: &[EdgeId],
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    at: &[Option<f64>],
    budget: &mut Budget,
    stop: &Stop,
    rims: &closed::Rims<'_>,
    each: impl FnMut(At<BlendNear>) -> bool,
) -> Result<Option<Owed>, TraceError> {
    let ask = Along {
        body,
        edges,
        e,
        size,
        section,
        tolerance,
        rims,
        stop,
    };
    ask.read::<BlendAt, _>(at, budget, each)
}

/// The reads of [`contacts_along`] and [`sections_along`]: edge `e` as a link of the chain
/// of `edges`.
struct Along<'a, 'b> {
    body: &'a Brep,
    edges: &'a [EdgeId],
    e: EdgeId,
    size: &'a Size,
    section: Section,
    tolerance: Length,
    rims: &'a closed::Rims<'b>,
    stop: &'a Stop,
}

impl Along<'_, '_> {
    /// The first station by `R` at each station of `at` in turn, each handed to `each` until
    /// it answers `false`; what the ask itself owes.
    fn read<R: Reach<Out = Option<C>>, C>(
        &self,
        at: &[Option<f64>],
        budget: &mut Budget,
        mut each: impl FnMut(At<C>) -> bool,
    ) -> Result<Option<Owed>, TraceError> {
        let Self {
            body,
            edges,
            e,
            size,
            section,
            tolerance,
            rims,
            stop,
        } = *self;
        let along = Chain::new(body, edges).ok().and_then(|c| {
            let k = c.links().iter().position(|l| l.covers(e))?;
            Some((c, k))
        });
        let Some((chain, link)) = along.or_else(|| Chain::new(body, &[e]).ok().map(|c| (c, 0)))
        else {
            for _ in at {
                if !each(At::None) {
                    break;
                }
            }
            return Ok(None);
        };
        let first = FirstAsk {
            body,
            chain: &chain,
            size,
            section,
            tolerance,
            neighbours: false,
            rims,
            stop,
            link,
        };
        // `None` where the ask is decided empty, `Err` where it refused (every station unsolved)
        let mut owed = None;
        let ask = match first.ask(budget) {
            Ok(Some(ask)) => {
                owed = ask.retried;
                Ok(Some(ask.value))
            }
            Ok(None) | Err(TraceError::StartsOutside { .. } | TraceError::TooTight { .. }) => {
                Ok(None)
            }
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => Err(()),
        };
        for &t in at {
            let found = match &ask {
                Err(()) => At::Unsolved,
                Ok(None) => At::None,
                Ok(Some(ask)) => match ask.run::<R>(t, [None; 2], budget) {
                    Ok(Some(c)) => At::Contact(c),
                    Ok(None)
                    | Err(TraceError::StartsOutside { .. } | TraceError::TooTight { .. }) => {
                        At::None
                    }
                    Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                    Err(_) => At::Unsolved,
                },
            };
            if !each(found) {
                break;
            }
        }
        Ok(owed)
    }
}

/// The ball's first station on the surfaces of an edge's two faces ([`contact`]).
#[derive(Debug, Clone)]
pub(crate) struct Contact {
    /// The faces, in the order of the feet.
    pub(crate) faces: [FaceId; 2],
    /// The station: its feet and their parameters on each face's surface, and its bound.
    pub(crate) station: Station,
    /// The blend it was solved on: its supports, spine and size, for the stations of a side
    /// rolled onto the face beyond solved from it (row `PF1495`, `tangent_roll::carried`).
    pub(crate) blend: Blend,
}

/// Where the uv point `uv` of `face`'s surface lies against the face's region, moved by
/// whole periods of the surface (or of the length `unrolled` names) toward the face's uv
/// box first; [`UvSide::Near`] where the region cannot tell.
pub(crate) fn side_on(
    face: scx_brep::Face<'_>,
    uv: Point2,
    unrolled: Option<(ParamAxis, f64)>,
) -> Result<UvSide, TraceError> {
    let cell =
        Extent2d::from_point(uv).ok_or_else(|| TraceError::RegionUnproved { face: face.id() })?;
    let p = wrapped(face, cell, unrolled).mid();
    Ok(face.contains_uv(p).unwrap_or(UvSide::Near))
}

/// Where the whole of the uv box `cell` of `face`'s surface lies against the face's region
/// ([`scx_brep::Face::side_of_cell`]), moved by whole periods of the surface toward the
/// face's uv box first; [`UvSide::Near`] where the region cannot tell.
pub(crate) fn cell_on(face: scx_brep::Face<'_>, cell: Extent2d) -> UvSide {
    face.side_of_cell(wrapped(face, cell, None))
        .unwrap_or(UvSide::Near)
}

/// `cell` moved by whole periods of `face`'s surface (or of the length `unrolled` names)
/// towards the face's uv box.
fn wrapped(
    face: scx_brep::Face<'_>,
    cell: Extent2d,
    unrolled: Option<(ParamAxis, f64)>,
) -> Extent2d {
    let Some(window) = face.uv_box() else {
        return cell;
    };
    let domain = face.surface().domain();
    let period = |d: ParamDomain, axis: ParamAxis| {
        d.period()
            .or_else(|| unrolled.filter(|u| u.0 == axis).map(|u| u.1))
    };
    let shift = |p: Option<f64>, mid: f64, lo: f64| -> f64 {
        p.map_or(0.0, |p| -((mid - lo) / p).floor() * p)
    };
    let m = cell.mid();
    let du = shift(period(domain.u, ParamAxis::U), m.x, window.x_min());
    let dv = shift(period(domain.v, ParamAxis::V), m.y, window.y_min());
    if du == 0.0 && dv == 0.0 {
        return cell;
    }
    Extent2d::from_bounds(
        cell.x_min() + du,
        cell.y_min() + dv,
        cell.x_max() + du,
        cell.y_max() + dv,
    )
    .unwrap_or(cell)
}

/// Whether run `r` lies off its edge's own faces (row `BL16u`).
fn off_own(body: &Brep, r: &Run) -> bool {
    body.edge(r.sole())
        .is_some_and(|edge| !r.faces().iter().all(|f| edge.fins().any(|x| x.face == *f)))
}

/// Whether face `f` meets a face of its own surface across an edge at one of the link's
/// joins: a foot off `f` there is on `f`'s split (the hand-off's case, `crate::handoff`),
/// not past a wall or the body's outline, so the link is not started elsewhere (row `PT15e`).
fn split_at_join(body: &Brep, f: FaceId, joins: [Option<VertexId>; 2]) -> bool {
    let Some(own) = body.face(f).map(scx_brep::Face::surface) else {
        return false;
    };
    joins.into_iter().flatten().any(|v| {
        body.vertex(v).is_some_and(|vx| {
            vx.edges().any(|x| {
                let fs: Vec<FaceId> = x.fins().map(|g| g.face).collect();
                fs.contains(&f)
                    && fs
                        .iter()
                        .any(|&g| g != f && body.face(g).is_some_and(|h| h.surface() == own))
            })
        })
    })
}

/// Whether edge `e` runs on smoothly at its vertex `v` into another edge on the same two
/// faces (row PF1906): one edge split at a seam of its faces, as a wall's edge on a revolved
/// body is at the body's seam.
///
/// # Errors
///
/// Those of reading the two edges' run at `v` ([`crate::chain::runs_on`]).
fn split_on_its_faces(body: &Brep, e: EdgeId, v: VertexId) -> Result<bool, TraceError> {
    let faces = |x: scx_brep::Edge<'_>| {
        let mut f: Vec<FaceId> = x.fins().map(|g| g.face).collect();
        f.sort_unstable();
        f
    };
    let (Some(edge), Some(vx)) = (body.edge(e), body.vertex(v)) else {
        return Ok(false);
    };
    let own = faces(edge);
    for x in vx.edges() {
        if x.id() != e && faces(x) == own && crate::chain::runs_on(body, e, x.id(), v)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Row PF5487: whether the foot on `face` of a lone link's first station (its middle), off
/// the face, is off it across a curved end face of the link and stands behind that face,
/// past its surface away from the material by more than the tolerance: an end face at one
/// of the edge's ends (a face there that is not one of the edge's own), across the edge of
/// `face` nearest the foot, leans over the middle and cuts the round short of it, while a
/// quarter in the round stands on both faces (a screw blade's bore rim round at r 2, its
/// bore foot behind the helicoid flank by under 4 degrees). The overflow
/// ([`crate::Overflow::Off`]) rolls a round over onto a plane only (row BL16), and takes the
/// rounds whose foot is off past a plane end face (#851's arc round at the wall's full
/// height, its top foot past the back face, where a quarter start refuses the round as
/// passing over the front face), or past another edge (a round wider than its strip).
///
/// Curved is read from the geometry, not the surface's form (t2 1218zd): an end face is
/// curved where [`crate::flat::flatness_reaching`] proves no plane within the document's
/// approximation holds it over the region read (its face and the foot's point on it); one
/// proved a plane there (a plane, or a NURBS net its certificate proves one: #851's back
/// face written as its own net builds by the overflow as the plane does) and one proved
/// neither are not. The certificate only picks the start: the face's surface is used as
/// it is. A first station that does not solve, or an end face whose surface does not invert
/// the foot, is not read as behind it.
///
/// # Errors
///
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`] from solving the station,
/// inverting the foot or reading the end face's flatness.
fn off_past_an_end(
    ask: &LinkAsk<'_, '_>,
    face: FaceId,
    budget: &mut Budget,
) -> Result<bool, TraceError> {
    let contact = match ask.run::<AtFirst>(None, [None; 2], budget) {
        Ok(Some(c)) => c,
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Ok(None) | Err(_) => return Ok(false),
    };
    let Some(foot) = contact
        .faces
        .iter()
        .position(|f| *f == face)
        .and_then(|k| contact.station.feet().get(k).copied())
    else {
        return Ok(false);
    };
    let Some(edge) = ask.body.edge(ask.e) else {
        return Ok(false);
    };
    let own: Vec<FaceId> = edge.fins().map(|x| x.face).collect();
    let mut ends: Vec<FaceId> = Vec::new();
    for v in [edge.start(), edge.end()] {
        for o in v.edges() {
            for g in o.fins().map(|x| x.face) {
                if !own.contains(&g) && !ends.contains(&g) {
                    ends.push(g);
                }
            }
        }
    }
    // the end faces across the edge of `face` the foot is off past
    let Some(near) = edge_within(ask.body, face, foot, f64::INFINITY, budget, ask.stop)? else {
        return Ok(false);
    };
    let Some(near) = ask.body.edge(near) else {
        return Ok(false);
    };
    ends.retain(|g| near.fins().any(|x| x.face == *g));
    let Some(acc) = Accuracy::new(ask.body.resolution().approx()) else {
        return Ok(false);
    };
    for g in ends {
        let Some(gf) = ask.body.face(g) else {
            continue;
        };
        let s = gf.surface();
        // perf: a plane end face is the overflow's (row BL16) with no inversion, the
        // verdict `flatness_reaching` gives it below
        if matches!(s, Surface::Plane(_)) {
            continue;
        }
        budget.charge(1)?;
        let at = match s.invert(foot, None, None, budget, ask.stop) {
            Ok(i) => i.foot().at,
            Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(TraceError::Stopped),
            // an inversion not read: not read as behind
            Err(_) => continue,
        };
        let j = s.jet::<1>(at, [Approach::Above; 2]);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            continue;
        };
        let Some(n) = su.cross(sv).normalized().map(|n| *n) else {
            continue;
        };
        let out = if gf.shell(FaceSide::Front).region().is_solid() {
            n * -1.0
        } else {
            n
        };
        if (foot - j.point().to_point()).dot(out) <= ask.tol {
            continue;
        }
        // behind it: a face proved a plane over the face and the foot's point on it is the
        // overflow's, rolled over onto (row BL16), whatever its form (a plane, or a NURBS
        // net proved one); one proved curved there turns the start a quarter in; one proved
        // neither is not read as curved (row PF5487, t2 1218zd)
        match crate::flat::flatness_reaching(ask.body, g, at, acc, budget, ask.stop) {
            Ok(Flatness::Curved) => return Ok(true),
            Ok(Flatness::Plane | Flatness::Unclassified) => {}
            Err(Halt::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(Halt::Stopped) => return Err(TraceError::Stopped),
        }
    }
    Ok(false)
}

/// Row `PF2664`: whether the foot on `face` of `ask`'s first station at its middle, told
/// outside the face ([`TraceError::StartsOutside`]), lies within the tolerance of the face's
/// boundary ([`foot_on_boundary`]): a round as wide as its face, its rail on the face's far
/// edge (a plate's top edges rounded at its thickness, the plate moved off the axes so that
/// the foot reads a rounding error outside). Such a lone edge is not started a quarter in
/// ([`lone_starts`]), where the same foot reads on or off by rounding, edge by edge; it is
/// the overflow's, as before row `PF2602` and as at a middle that reads on (the plate on
/// the axes). A first station that does not solve is not on the boundary.
///
/// # Errors
///
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`] from solving the station or
/// reading the face's edges.
fn middle_on_boundary(
    ask: &LinkAsk<'_, '_>,
    face: FaceId,
    budget: &mut Budget,
) -> Result<bool, TraceError> {
    let contact = match ask.run::<AtFirst>(None, [None; 2], budget) {
        Ok(Some(c)) => c,
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Ok(None) | Err(_) => return Ok(false),
    };
    let Some(foot) = contact
        .faces
        .iter()
        .position(|f| *f == face)
        .and_then(|k| contact.station.feet().get(k).copied())
    else {
        return Ok(false);
    };
    foot_on_boundary(ask.body, face, foot, ask.tol, budget, ask.stop)
}

/// Whether a link is a chain of one open edge (row `PF2602`): no join at either end.
fn lone(n: usize, joins: [Option<VertexId>; 2]) -> bool {
    n == 1 && joins.iter().all(Option::is_none)
}

/// The first stations of a chain of one open edge whose middle's feet are off its faces (row
/// `PF2602`): a quarter of the edge in from each end, the start first. The pin traces every
/// edge from its end sections (`c3_trace_start`), so a round whose rail runs off its face
/// partway along a lone edge (the #851 plate's arc round past r 8.70, its top foot past the
/// back edge at the arc's middle) is traced from where it is on and leaves there
/// ([`crate::Overflow::Leaves`]), not refused as off its face all across. A round off its face
/// at both quarters stays off ([`crate::Overflow::Off`]); the ends themselves are not tried,
/// as at an open end of a longer chain (`starts`). Only a lone edge ending at a corner of the
/// blend ([`Chain::is_cornered`]), or whose middle's foot is behind a curved end face at one
/// of its ends (row PF5487, [`off_past_an_end`]), starts so: a lone edge whose two ends run
/// out keeps the plan past the face, which builds the #851 arc round alone at the wall's full height (r
/// 10, `851-fillet-arc-top-edge-full-wall-height`) where the quarter's run-out end refuses
/// it, and refuses the rounds too large for the cone wall and the open seam's boss at main's
/// cost.
fn lone_starts([ta, tb]: [f64; 2]) -> Vec<f64> {
    let q = 0.25 * (tb - ta);
    vec![ta + q, tb - q]
}

/// The first stations a link's run is tried from where its middle's feet are off its faces
/// (row `PT15e`): a quarter of the edge in from each joined end, the start's join first.
/// Row `PF101` (ruled 12-09): in a trace across seams (`open`), then a quarter in from an
/// end that joins no link, a chain's end link whose feet are on their faces only toward its
/// open end (18823's slope link, its slope foot past the slope's seam with the round over
/// the half next to the join, and past the front face at the open end itself). The pin
/// traces each edge from its end sections (`c3_trace_start`); the march from there reaches
/// the open end as from the middle. The plain trace keeps the joined quarters only: the
/// insert builds no plan across seams yet (row `PF2489`), and a link started there would
/// only move the chain's refusal off the plan past its face.
/// Nearer an end a station stalls the march for little gain: an eighth in cost
/// `round-slot ... r0-9` 333G instructions against main's 0.31G, and built no case.
///
/// Then each joined end itself, where a run is closed form or nothing ([`run`]; row `PF901`
/// group 14): a wall may stand over all of the link but its first stretch. The pin's exact
/// classes (`c3_exact_by_class`) are read at the chain's end sections, wherever its middle is.
fn starts([ta, tb]: [f64; 2], joins: [Option<VertexId>; 2], open: bool) -> Vec<f64> {
    let q = 0.25 * (tb - ta);
    let [start, end] = joins.map(|j| j.is_some());
    [
        (start, ta + q),
        (end, tb - q),
        (open && !start, ta + q),
        (open && !end, tb - q),
        (start, ta),
        (end, tb),
    ]
    .into_iter()
    .filter_map(|(joined, t)| joined.then_some(t))
    .collect()
}

/// The size of a ball in a cusp whose faces part by `gap` (`1/mm`, [`decide_sides`]): a
/// circular round of radius `r` that fits there (the cusp has no wedge to measure a setback
/// along), its feet `sqrt(4 r / gap)` back from the edge, where the faces part by `2 r` to
/// second order (the seed; the station is solved from it). `None` for any other size or
/// section: a chamfer (measured along its faces from the edge, row PF5657:
/// `crate::chamfer_section::knife_at`), a chord width, a law, and a conic or smooth section
/// (whose apex the near-parallel tangents put far off) are not defined by a ball in a cusp.
pub(crate) fn in_cusp(asked: &Size, section: Section, gap: f64) -> Option<crate::size::AtWedge> {
    let r = match *asked {
        Size::Radius(r) if section == Section::Circle => r,
        _ => return None,
    };
    let x = r.mm();
    let s = (4.0 * x / gap).sqrt();
    (x.is_finite() && x > 0.0 && s.is_finite()).then_some(crate::size::AtWedge {
        size: DefSize::Constant(r),
        offsets: [x; 2],
        setbacks: [s; 2],
    })
}

/// A law's certified range over the spine parameters `run`, refused unless above zero there
/// ([`SizeError::LawNotPositive`]) or zero only at an end of the run that is the law's own
/// ([`Law::zero_at`]); its top as the largest offset and setback across a wedge of angle
/// `wedge` (`crate::size`'s ball: `d = r / tan(a/2)`).
fn law_top(law: &Law, e: EdgeId, run: [f64; 2], wedge: f64) -> Result<[f64; 2], TraceError> {
    let range = law.range(run[0], run[1]).ok_or(TraceError::Size {
        edge: e,
        cause: SizeError::LawNotPositive {
            edge: e,
            low: f64::NAN,
        },
    })?;
    let zero_end = run.iter().any(|&t| law.zero_at(t));
    if !(range.lo > 0.0 || zero_end) {
        return Err(TraceError::Size {
            edge: e,
            cause: SizeError::LawNotPositive {
                edge: e,
                low: range.lo,
            },
        });
    }
    let half_tan = fmath::tan(0.5 * wedge);
    let r = match law.measure() {
        Measure::Radius => range.hi,
        Measure::ChordWidth => range.hi / (2.0 * fmath::sin(0.5 * wedge)) * half_tan,
    };
    Ok([r, r / half_tan])
}

/// The low end of a law's certified range over the edge's parameters `run`, refused unless
/// above zero ([`SizeError::LawNotPositive`]).
fn law_low(law: &Law, e: EdgeId, run: [f64; 2]) -> Result<f64, TraceError> {
    let lo = law.range(run[0], run[1]).map_or(f64::NAN, |r| r.lo);
    if lo > 0.0 {
        Ok(lo)
    } else {
        Err(TraceError::Size {
            edge: e,
            cause: SizeError::LawNotPositive { edge: e, low: lo },
        })
    }
}

/// The furthest parameter from the edge's end `end` towards `limit` over which the law's
/// certified range stays above `floor`: `limit` itself where it does, else bisected (40
/// steps, each one [`Law::range`]) to the last certified parameter.
fn law_held(law: &Law, end: f64, limit: f64, floor: f64) -> f64 {
    let holds = |t: f64| law.range(end, t).is_some_and(|r| r.lo > floor);
    if holds(limit) {
        return limit;
    }
    let (mut good, mut bad) = (end, limit);
    for _ in 0..40 {
        let mid = 0.5 * (good + bad);
        if holds(mid) {
            good = mid;
        } else {
            bad = mid;
        }
    }
    good
}

/// The box of each support, `[u, v]`, over which one pair of offsets is proved to be the chamfer
/// asked by distances ([`crate::square_run::square_over`]), and the supports it is proved on.
struct Proved {
    on: [Support; 2],
    boxes: [[[f64; 2]; 2]; 2],
}

impl Proved {
    /// Whether `blend` is on the supports the boxes are proved on: a support swapped or unrolled
    /// is another surface, of which nothing is proved.
    fn stands_for(&self, blend: &Blend) -> bool {
        let same = |(a, b): (&Support, &Support)| {
            Arc::ptr_eq(a.shared(), b.shared()) || a.surface() == b.surface()
        };
        self.on.iter().zip(blend.whole_supports()).all(same)
    }
}

/// A leg as it stood at the bound of the shorter reach, and what is proved of the supports past it.
struct Short<'a> {
    leg: Leg,
    dir: f64,
    proved: &'a Proved,
}

impl Short<'_> {
    /// Whether the spans of `on` past this leg's end are all proved to stay in the boxes, between
    /// their stations too.
    fn holds(&self, on: &[RailSpan]) -> bool {
        let past = |s: &&RailSpan| {
            let [a, b] = s.t();
            (if self.dir > 0.0 { b } else { a } - self.leg.reached) * self.dir > 0.0
        };
        let cells = on.iter().filter(past).map(RailSpan::cells);
        crate::square_run::inside(cells, self.proved.boxes)
    }

    /// The march's answer where it went on from here and came to `on`: that leg where it is proved
    /// ([`Self::holds`]), else this one, which stands without what followed. A leg closed at a
    /// tangent end is not proved: its closing piece has no box.
    fn or_on(self, on: Result<Leg, TraceError>) -> Result<Leg, TraceError> {
        match on {
            Err(x @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(x),
            Ok(leg) if leg.close.is_none() && self.holds(&leg.spans) => Ok(leg),
            _ => Ok(self.leg),
        }
    }
}

/// One edge's leg in one direction: its spans in march order, each rail's exit, and the
/// last parameter reached.
#[derive(Clone)]
struct Leg {
    spans: Vec<RailSpan>,
    exits: [Option<[f64; 2]>; 2],
    reached: f64,
    out: bool,
    joints: Vec<NetJoint>,
    close: Option<TangentClose>,
    /// Where the march stalled after a rail had left its face ([`Run::stall`]).
    stall: Option<[f64; 2]>,
    /// Whether a span past the edge's end was read as holding no exit, its end station not
    /// proved ([`Tracer::exit_past_end`]).
    exit_past_end: bool,
    /// Row PF5338: the sampled joins at a valley's change-over whose step passes the
    /// tolerance, each its joint's index in `joints` and the change-over ([`Valley`]).
    valleys: Vec<(usize, Valley)>,
    /// Row PF5642: whether the march ended at the pin's boundary hit: a rail that left its
    /// face stands on its support's extended domain's boundary with the step leading out
    /// ([`Blend::clip_to_extension`]). The pin's trace of the face pair ends there and its
    /// rollover (`ProcessRollOver`) retraces the part past the rail's exit on the face
    /// beyond; here the roll-on past that exit does ([`roll_on`]). The leg is handed over to
    /// it, not run out: its other rail ends as one the march carried to its end.
    handed: bool,
    /// Row PF6216: the spine's stretch from the leg's first knot whose knots, the first one
    /// aside, [`Tracer::chords_clear`] read.
    clear: [f64; 2],
}

/// How one rail's exit search read its feet along a span (ruling 12-09 on grazing touches):
/// the last parameter where the foot was read on its face, and the first foot after it that
/// is read outside but only within the tolerance of the face's boundary
/// ([`Tracer::held_on_face`]). Such a held foot is undecided: where the rail returns onto
/// the face it was a touch and stays on the face; where it is later read past the tolerance,
/// the exit is bracketed from the last foot on the face to the first held one, where the
/// rail truly crossed.
#[derive(Clone, Copy)]
struct Track {
    inside: f64,
    held: Option<(f64, Station)>,
    /// Whether a foot was read on the face in this search (else `inside` is where it began).
    read: bool,
    /// Whether the search read no exit where the span's end station past the edge's end is
    /// not proved ([`Tracer::exit_past_end`]).
    past_end: bool,
}

impl Track {
    fn from(t: f64) -> Self {
        Self {
            inside: t,
            held: None,
            read: false,
            past_end: false,
        }
    }

    /// The foot at `t` (and every one before it in the search) read on the face.
    fn on_face(&mut self, t: f64) {
        self.inside = t;
        self.held = None;
        self.read = true;
    }

    /// The foot at `t` held on the face within the tolerance of its boundary.
    fn hold(&mut self, t: f64, at: Station) {
        if self.held.is_none() {
            self.held = Some((t, at));
        }
    }

    /// The outside end of the exit's bracket for a rail proved off its face at `to`: the
    /// first held foot since the last on the face, else `to`.
    fn out_to(&self, to: f64, end: Station) -> (f64, Station) {
        self.held.unwrap_or((to, end))
    }
}

/// A rail whose march went on past a held foot ([`Track`]): the span it was held in (its
/// knots as the march ordered them and the march's knot before it) and the number of the
/// leg's spans before it, so that an exit proved later is bracketed in that span and the
/// leg cut there.
#[derive(Clone, Copy)]
struct Held {
    start: RailKnot,
    a: RailKnot,
    b: RailKnot,
    inside: f64,
    out: (f64, Station),
    spans: usize,
}

/// A leg at a station its march went on from, and a closing piece certified from there
/// ([`Closing::OffFace`]).
struct Back {
    t_end: f64,
    close: TangentClose,
    spans: usize,
    joints: usize,
    exits: [Option<[f64; 2]>; 2],
}

/// The sampled arm of the decision site `SampledTrace` (row PF3742): the only way a plan's
/// tracer becomes the pin's sampled one because the caller samples.
mod sampled {
    use std::convert::Infallible;

    use scx_num::cert::{Licence, Unproved};

    use super::Tracer;

    /// `tracer` as the pin's sampled trace ([`scx_num::cert::Owed::SampledTrace`]): its knots
    /// solved and its spans measured in `f64` ([`Tracer::sampled`]). Never fails (the fork's
    /// arms share one error type).
    #[allow(clippy::unnecessary_wraps)] // the fork's arm type
    pub(super) fn tracer<'a>(
        lic: &Licence<'_>,
        tracer: Tracer<'a>,
    ) -> Result<Unproved<Tracer<'a>>, Infallible> {
        Ok(lic.unproved(Tracer {
            // the licence's own site's kind: only the fork's sampled arm writes it
            sampled: Some(lic.site().owed()),
            ..tracer
        }))
    }

    /// `tracer` with its march's exit search read by samples
    /// ([`scx_num::cert::Owed::ExitSamples`], row PF4301, [`Tracer::sampled_exit`]). Never
    /// fails (the fork's arms share one error type).
    #[allow(clippy::unnecessary_wraps)] // the fork's arm type
    pub(super) fn exits<'a>(
        lic: &Licence<'_>,
        tracer: Tracer<'a>,
    ) -> Result<Unproved<Tracer<'a>>, Infallible> {
        Ok(lic.unproved(Tracer {
            // the licence's own site's kind: only the fork's sampled arm writes it
            exits: Some(lic.site().owed()),
            ..tracer
        }))
    }

    /// `tracer` with a span past the edge's end whose end station is not proved read as
    /// holding no exit ([`scx_num::cert::Owed::ExitPastEnd`], row PF4311,
    /// [`Tracer::exit_tracked`]). Never fails (the fork's arms share one error type).
    #[allow(clippy::unnecessary_wraps)] // the fork's arm type
    pub(super) fn exit_past_end<'a>(
        lic: &Licence<'_>,
        tracer: Tracer<'a>,
    ) -> Result<Unproved<Tracer<'a>>, Infallible> {
        Ok(lic.unproved(Tracer {
            // the licence's own site's kind: only the fork's sampled arm writes it
            exit_past_end: Some(lic.site().owed()),
            ..tracer
        }))
    }
}

struct Tracer<'a> {
    body: &'a Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    blend: Blend,
    edge_t: [f64; 2],
    tol: f64,
    /// The asked size's scale, for the knife-edge rule on a boundary edge at a join.
    scale: f64,
    /// The joint a span with an end at its parameter owes (a [`RailJoint`]'s side of it),
    /// where this tracer's blend is one piece of a support crossed there.
    entry: Option<JointEnd>,
    /// At the run's start and end, where the round vanishes ([`vanishing`]): the edge's
    /// parameter and vertex there.
    vanish: [Option<(f64, VertexId)>; 2],
    /// The rails on their supports continued past their faces ([`trace_past`]).
    past: [bool; 2],
    /// The rails that lie on their faces' far edges along their whole length
    /// ([`along_far_edge`]): on their faces at every station.
    far_edge: [Option<FarEdge>; 2],
    /// Whether the march is a roll-on piece's to a free end (row `PF953`), whole once both
    /// rails have left their faces: no roll-on past the first exit carries the other rail on,
    /// so a rail measured over the face it rolled off does not end the leg at its exit
    /// ([`Tracer::led_off`]) but runs on over its support as any other does.
    free_end: bool,
    /// Per support, the axis and length of the seam its face's surface was unrolled
    /// across ([`unroll`]): the support's parameters past the face's seam name the face's
    /// points a length back.
    unrolled: [Option<(ParamAxis, f64)>; 2],
    /// Per support, a closed chamfer's support net's gap to its face ([`Run::swapped`]).
    swapped: [Option<f64>; 2],
    /// Per support, whether it is its face's own surface ruled past its domain
    /// ([`Run::ruled`]).
    ruled: [bool; 2],
    /// Per support, whether it is its face's sweep carried past its domain
    /// ([`Run::continued`]).
    continued: [bool; 2],
    /// At the run's start and end, where its law runs to zero at the edge's own end: the
    /// vertex there. The rails march to it and meet there.
    zeros: [Option<VertexId>; 2],
    /// At the run's start and end, whether the plan settles the end by its roll-on to an End
    /// ([`closed::Rims::to_ends`]): a march toward it that stalls after a rail left its face
    /// runs out there ([`Run::stall`]) instead of being refused.
    runs_out: [bool; 2],
    /// Per end, the share of a support's domain the trace may run past it on
    /// ([`Blend::clip_to_extension`]): half, and all of it toward an end the trace runs on to for
    /// a rail to reach its side edge ([`crate::runout::run_on`]), as the pin doubles its extension
    /// where a rail's end is not found (row PF6877). Clipped at half there too, the run traced on
    /// stopped where the first one had: the slot's half-circle net at 57 degrees past its end,
    /// short of the crossing 62 degrees past it. Half as well for a chamfer by distances
    /// that one pair of offsets stands for, unless [`crate::square_run::square_over`].
    extension: [f64; 2],
    /// Toward the edge's start and end, where a chamfer by distances is proved right further on: a
    /// march that has come to the bound of `extension` goes on from there to all of its supports'
    /// domains, inside the boxes proved ([`Self::march`]).
    proved: [Option<&'a Proved>; 2],
    /// Whether the plan settles a stall after a rail left its face toward either end
    /// ([`closed::Rims::settles_stalls`], row `PF1602`): the march runs out there as toward
    /// `runs_out`'s ends, and the plan rolls on past the crossing or refuses the stall.
    settles: bool,
    /// Why the trace is the pin's sampled one ([`Tracer::sampled`]); `None` for certified.
    sampled: Option<Owed>,
    /// Where the march's exit search reads the rails' feet by samples (the decision site
    /// `ExitSamples`'s Sample arm, row PF4301, [`Tracer::sampled_exit`]): its kind, carried
    /// to the run ([`Run::exits`]); `None` for the certified search.
    exits: Option<Owed>,
    /// Where a span past the edge's end whose end station is not proved is read as holding no
    /// exit (the decision site `ExitPastEnd`'s Sample arm, row PF4311, [`Tracer::exit_tracked`]):
    /// its kind, carried to the run where the arm was taken ([`Run::exit_past_end`]); `None`
    /// where such a station refuses the run.
    exit_past_end: Option<Owed>,
    /// Per end of the edge, how far (3D) past it a round's rail runs before it crosses the
    /// other blend's at the pin's concave corner there ([`concave_crossing`]), `0` where there
    /// is none, or for a chamfer ([`Tracer::before_crossing`]).
    to_crossing: [f64; 2],
    /// What the last piece before a tangent end owes, its balls not proved apart, carried to
    /// the run ([`Run::fold`]).
    fold: Option<Owed>,
    /// [`Run::rim`].
    rim: Option<Owed>,
    /// Whether the run is a chamfer held from the curve its edge's two faces meet in (row
    /// `PF5548`), where they have one, and not from its edge's own curve: decided once, in
    /// [`run`], and read by its neighbours at a joint, so that the two read one section there.
    on_meeting: bool,
    /// The proofs the plan traces under ([`closed::Rims::proofs`]), carried to the run
    /// ([`Run::proofs`]).
    proofs: Proofs,
    /// Where its ball folds over itself inside its round ([`Run::creased`]).
    creased: Option<Creased>,
    /// The march's questions of where a rail's foot or cell lies against its face
    /// ([`Tracer::point_side`], [`Tracer::cell_side`]), the pcurves' enclosures they work
    /// out kept for the next ([`Sides`]).
    sides: Sides<'a>,
    /// The supports' grown domains a run on past a net's open end keeps both feet in (row
    /// PF1992, [`room`]): each step is cut where a foot's prediction leaves its domain, and
    /// the march ends where a foot stands on that boundary. `None` elsewhere.
    grown: Option<room::Domains>,
    /// At the run's start and end, per support, the domain a flat B-spline support is carried
    /// on over to the crossing the trace is sized for there (row PF1992,
    /// [`room::flat_past`]), in place of the pin's half domain; `None` keeps the pin's.
    flat_past: [[Option<[[f64; 2]; 2]>; 2]; 2],
    /// The planned end of a run on past a net's open end (row PF1992, [`room::EndCut`]): the
    /// march ends at its first knot whose section lies wholly past the end faces' planes
    /// (scx's own design, [`room::EndCut`]: the pin plans such an end only with one transfer).
    /// `None` elsewhere.
    planned: Option<&'a room::EndCut>,
    /// Per support, how a foot is moved in its face's parameters before the face's region is
    /// asked for its side: nothing, but for a rail read to be on a face the round takes whole
    /// ([`rest::Rest::inward`], row PF6353), whose feet lie on the face's far edge or a
    /// rounding either side of it. Moved in by more than that rounding they are on the face, as
    /// that reading has it, at every station.
    inward: [Vec2; 2],
}

/// The boundary queries of a march and of the tracers made from it (`..tracer`), each
/// face's pcurve enclosures kept across them ([`scx_brep::CellSides`]): the same answers, bit
/// for bit, as queries that keep none. A march asks its two faces again and again along a
/// rail that runs near their boundary (toward a vanishing end, or along an earlier round's
/// rim), and each query halves the same pieces down the same ranges (row SD243: 3.3 of the
/// op's 8.8 G on `pt-e80367ff40f5f541` under Sample went to those halvings' control hulls).
/// Kept per face record, so a tracer made for other faces or another body reads its own.
#[derive(Default, Clone)]
struct Sides<'a> {
    cells: Arc<std::sync::Mutex<Vec<scx_brep::CellSides<'a>>>>,
    /// How far past the edge's start and end the wedge of a chamfer held from it is proved
    /// ([`Tracer::held_past_ends`]): each span goes on from the last one's end.
    past: Arc<std::sync::Mutex<[Option<crate::wedge::PastEnd>; 2]>>,
    /// Whether the wedge along the edge itself is not proved kept ([`crate::wedge::keeps_side`]).
    edge_unproved: bool,
    /// Whether the spine past the edge's start and end is the curve its walls were followed along
    /// ([`met_past`]), so that a section there has to start on both walls.
    followed: [bool; 2],
    /// The spans past the edge's ends taken with their wedge not proved kept
    /// ([`Tracer::held`]), by their parameters: a run owes the proof only where it keeps one.
    unproved: Arc<std::sync::Mutex<Vec<[f64; 2]>>>,
}

impl<'a> Sides<'a> {
    /// Whether a run of `spans` owes the proof that its wedge is kept ([`Owed::WedgeKept`]).
    fn unkept(&self, spans: &[RailSpan]) -> bool {
        let unproved = self
            .unproved
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        self.edge_unproved || spans.iter().any(|s| unproved.contains(&s.t()))
    }

    /// `ask` of `face`'s kept queries.
    fn of<T>(
        &self,
        face: scx_brep::Face<'a>,
        ask: impl FnOnce(&mut scx_brep::CellSides<'a>) -> T,
    ) -> T {
        let mut all = self
            .cells
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(s) = all.iter_mut().find(|s| s.is_of(face)) {
            return ask(s);
        }
        let mut s = face.cell_sides();
        let out = ask(&mut s);
        all.push(s);
        out
    }
}

/// The run's own edge, for a rail toward a vanishing end ([`Tracer::approach`]): there the
/// rails close in on the edge, and one crosses the edge's curve before the end where that
/// curve stands off the faces' true meeting. Within the edge's accuracy of the curve the face
/// is not known to end, so the rail has not left it.
struct Own<'a> {
    curve: &'a Curve,
    over: Extent1d,
    ends: [Point3; 2],
    accuracy: f64,
    stop: &'a Stop,
}

impl<'a> Own<'a> {
    fn new(body: &'a Brep, e: EdgeId, stop: &'a Stop) -> Result<Self, TraceError> {
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        let (curve, [a, b]) = curve_of(body, e)?;
        let over = Extent1d::new(a, b).ok_or(TraceError::NoEdge { edge: e })?;
        Ok(Self {
            curve,
            over,
            ends: [edge.start().point(), edge.end().point()],
            accuracy: accuracy(body, edge),
            stop,
        })
    }

    /// Whether every one of `points` lies within the edge's accuracy of it.
    fn holds(&self, points: &[Point3], budget: &mut Budget) -> Result<bool, TraceError> {
        for &p in points {
            budget.charge(1)?;
            if self.ends.iter().any(|q| q.distance(p) <= self.accuracy) {
                continue;
            }
            match self
                .curve
                .invert_within(p, Some(&self.over), budget, self.stop)
            {
                Ok(Inversion::Inside(f)) if f.distance <= self.accuracy => {}
                Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                Ok(_) | Err(_) => return Ok(false),
            }
        }
        Ok(true)
    }
}

/// Row `PF5145` (ruling D59): the faces a chamfer held from the edge on link `e` (on
/// `faces`, its edge over `[ta, tb]`) rolls off past each end its spine runs on along the next
/// link's edge (`ran_on`): there the section from the spine's point starts on the next link's
/// face beside `faces[k]` (the next edge's face that `e` does not share) and reaches
/// `faces[k]` across their seam, the seam through the joint's vertex (row `PF6113`). One lead
/// per end each face rolls off past (a rim over a round's tangent line rolls its round side
/// off the top past both joints), none for a side whose face the two links share, or whose
/// faces share no edge. Faces that share several edges, none or two of them through the
/// joint, are refused ([`TraceError::Undecided`]): the lead is not known.
fn held_past_end(
    body: &Brep,
    e: EdgeId,
    [ta, tb]: [f64; 2],
    ran_on: [Option<EdgeId>; 2],
    faces: [FaceId; 2],
) -> Result<[Vec<scx_surface::blend::RolledOff>; 2], TraceError> {
    let mut leads = [Vec::new(), Vec::new()];
    for (end, n) in ran_on.into_iter().enumerate() {
        let Some(n) = n else {
            continue;
        };
        let next = body.edge(n).ok_or(TraceError::NoEdge { edge: n })?;
        let fins: Vec<FaceId> = next.fins().map(|f| f.face).collect();
        let [na, nb] =
            <[FaceId; 2]>::try_from(fins).map_err(|_| TraceError::NotTwoFaces { edge: n })?;
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        let v = if end == 0 { edge.start() } else { edge.end() };
        for (k, &own) in faces.iter().enumerate() {
            if own == na || own == nb {
                continue;
            }
            // the next link's face on this side: the one this link does not hold
            let beside = if faces.contains(&na) { nb } else { na };
            // a seam not known (several shared, none or two through the joint) leaves the
            // lead unknown: refused, not left unled (t2 1221zzNF)
            let seam = match crate::corner::shared_edge_at(body, own, beside, v.id()) {
                Ok(Some(seam)) => seam,
                Ok(None) => continue,
                Err(boundary) => return Err(TraceError::Undecided { edge: e, boundary }),
            };
            let (curve, span) = curve_of(body, seam)?;
            let face = body.face(beside).ok_or(TraceError::NoFoot {
                edge: e,
                face: beside,
            })?;
            // the vertex's parameters on it are the next edge's own there: a face that comes
            // back near the vertex has a nearer point elsewhere (t2 1221zzWL)
            let (_, [na, nb]) = curve_of(body, n)?;
            let there = if next.start().id() == v.id() { na } else { nb };
            let seed = next
                .uses()
                .find(|u| u.face().id() == beside)
                .and_then(|u| match u.geom() {
                    scx_brep::record::UseGeom::Pcurve { curve, .. } => Some(curve.point(there)),
                    scx_brep::record::UseGeom::Point(_) => None,
                })
                .ok_or(TraceError::NoFoot {
                    edge: e,
                    face: beside,
                })?;
            if let Some(slot) = leads.get_mut(k) {
                slot.push(scx_surface::blend::RolledOff {
                    surface: Arc::new(face.surface().clone()),
                    seam: curve.clone(),
                    span,
                    fin: crate::chain::fin_sense(body, seam, beside)?,
                    seed,
                    on: if end == 0 {
                        [None, Some(ta)]
                    } else {
                        [Some(tb), None]
                    },
                    vertex: None,
                    before: None,
                });
            }
        }
    }
    Ok(leads)
}

/// Row `PF1992` (ruling D59): the face a chamfer held from the edge rolls off over the whole
/// length of its edge ([`crate::tangent_roll::RolledOver`]). At every station the section
/// from the spine's point starts on that face and reaches the face beyond across their smooth
/// seam. Measured on the face beyond alone, the length was that of its surface run on back past
/// the seam, under a point not on it: a foot asked 1.5 round a step's rim came out at 1.442.
/// `near` is a point of the edge, for the seed on the face rolled off.
fn held_rolled_over(
    body: &Brep,
    over: &crate::tangent_roll::RolledOver,
    near: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<scx_surface::blend::RolledOff, TraceError> {
    let no_foot = || TraceError::NoFoot {
        edge: over.edge,
        face: over.off,
    };
    let (curve, span) = curve_of(body, over.far)?;
    let face = body.face(over.off).ok_or_else(no_foot)?;
    budget.charge(1)?;
    let inv = face
        .surface()
        .invert(near, None, None, budget, stop)
        .map_err(|_| no_foot())?;
    Ok(scx_surface::blend::RolledOff {
        surface: Arc::new(face.surface().clone()),
        seam: curve.clone(),
        span,
        fin: crate::chain::fin_sense(body, over.far, over.off)?,
        seed: inv.foot().at,
        on: [None; 2],
        vertex: None,
        before: None,
    })
}

/// The curve a chamfer held from the edge at up to `depth` (mm) runs on along past a joint into
/// link `next` ([`rim::held`]): the one `next`'s own run is held from, so that the two read one
/// section at the joint. `None` where that is the edge's curve.
///
/// # Errors
///
/// As [`rim::held`].
pub(crate) fn next_rim(
    body: &Brep,
    next: EdgeId,
    depth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, TraceError> {
    if !crate::chamfer_section::held_from_edge(body, next) {
        return Ok(None);
    }
    let (curve, over) = curve_of(body, next)?;
    let own = edge_piece(body, next, curve, over);
    let curve = own.as_ref().unwrap_or(curve);
    if curve.as_line().is_some() {
        return Ok(None);
    }
    rim::held(body, next, curve, over, depth, budget, stop)
}

/// The spine of link `e`, `own` (its NURBS curve over the edge's interval `[ta, tb]`, or
/// that curve already run on past its other end), run on past its joined end `end` (0 its
/// start) along `next`, the link across that join (rows `PF2333`, `PF2406`): the pin's one
/// spine of a smooth edge sequence (`FilletExecutive::create_smooth_edge_sequence`,
/// solidcore-blend `fillet_executive/p1.rs`), whose solvers all run on one curve joined from
/// the sequence's edges. The next edge's curve, on its own parameter over its interval, is
/// read through the pin's C1 rescale, its speed at the joint the link's ([`Spine::joined`],
/// within the two edges' accuracies). The link's own parameters are kept, so its edge's
/// interval reads the spine as before; past the end the spine is the next edge's curve.
/// `None` where `own` is not a NURBS curve (a line or circle runs on as itself) and
/// `any_curve` is not set (row `PF5145`: a chamfer held from the edge, whose feet are measured
/// from the spine's point, runs on along the next edge whatever its own curve), or the two
/// do not join at the vertex within those accuracies, or turn there by #16627's first-order
/// angle for a blend of `size` (mm) or more (no smooth sequence there: the link keeps its
/// own spine, decided before anything is traced on it).
fn spine_past(
    body: &Brep,
    e: EdgeId,
    own: &Spine,
    [ta, tb]: [f64; 2],
    end: usize,
    next: EdgeId,
    size: f64,
    any_curve: bool,
    rim: Option<&Curve>,
) -> Result<Option<Spine>, TraceError> {
    if !any_curve && !matches!(own.own(), Curve::Nurbs(_)) {
        return Ok(None);
    }
    let joint = if end == 0 { ta } else { tb };
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let v = if end == 0 {
        edge.start().id()
    } else {
        edge.end().id()
    };
    Ok(join_link(body, e, own, joint, v, end == 1, next, rim, size)?.map(|(joined, _)| joined))
}

/// `own`, the spine of a smooth sequence that ends at link `e`'s vertex `v` at spine
/// parameter `joint` (past its top where `after`, else past its bottom), run on along
/// `next`, the link across `v`: the one
/// join of [`spine_past`] (the pin's `create_smooth_edge_sequence`, rows `PF2333`, `PF2406`),
/// for any curve of either link, a line's or a conic's too (row `PF2489`: the groove block's
/// wall edges are lines and conic arcs, joined into one spine per group of faces on the same
/// two supports, [`joined_run`]). With the spine joined, the spine parameter at `next`'s far
/// end. `None` where `next` does not end at the vertex, the two do not join there within the
/// edges' accuracies, or they turn there by #16627's first-order angle for a blend of `size`
/// (mm) or more.
///
/// `rim`: what `next` is read as in place of its own curve, on its parameter ([`next_rim`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn join_link(
    body: &Brep,
    e: EdgeId,
    own: &Spine,
    joint: f64,
    v: VertexId,
    after: bool,
    next: EdgeId,
    rim: Option<&Curve>,
    size: f64,
) -> Result<Option<(Spine, f64)>, TraceError> {
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let other = body.edge(next).ok_or(TraceError::NoEdge { edge: next })?;
    if !edge.ends().contains(&v) || !other.ends().contains(&v) {
        return Ok(None);
    }
    let (theirs, over) = curve_of(body, next)?;
    let theirs = rim.unwrap_or(theirs);
    let [na, nb] = over;
    let Some(over) = Extent1d::new(na, nb) else {
        return Ok(None);
    };
    // perf: PF7288: links whose joined march stopped beside such a knot now make one group, whose
    // one net can cost more to prove than theirs did (the slit torus at the origin under Prove, 9
    // faces -> 5; figures in docs/research/88, `PF7288 as built`)
    let own_part = edge_piece(body, next, theirs, [na, nb]);
    let Some(theirs) = own_part.or_else(|| theirs.restrict(over).ok()) else {
        return Ok(None);
    };
    // the next edge read from the joint `v`: its start there runs forward away from it
    let (at, far, forward) = if other.start().id() == v {
        (na, nb, true)
    } else {
        (nb, na, false)
    };
    let from = if after {
        Approach::Below
    } else {
        Approach::Above
    };
    let gap = accuracy(body, edge) + accuracy(body, other);
    let d_own = own.jet::<1>(joint, from).d[0];
    let Ok(joined) = own.clone().joined(after, joint, theirs, at, forward, gap) else {
        return Ok(None);
    };
    let beyond = if after {
        Approach::Above
    } else {
        Approach::Below
    };
    let d_next = joined.jet::<1>(joint, beyond).d[0];
    // one spine only where it turns at the joint within #16627's first-order angle for the
    // blend's size (the pin's `join_within_xsect_tolerance_deg`, [`crate::join_gap::behind`]):
    // the sections either side of its knot then hold the rails within the intersection
    // tolerance; a joint turned further keeps each link's own spine (the turned joint's
    // Join, row `PF979`)
    let turn = fmath::atan2(d_own.cross(d_next).length(), d_own.dot(d_next));
    let xsect_tol = 2.0 * body.resolution().zone().mm();
    let most = crate::join_gap::behind(size, xsect_tol, crate::chain::TANGENCY_TOL);
    if !(turn < most) {
        return Ok(None);
    }
    // a knot beside the vertex takes the joint, where the two turn within the same angle there
    let joined = joined.last_joint_on_break(after, most);
    // row PF2362 (ruling 12-10 (2)): a fitted edge's piece is made tangent to the spine at the
    // joint, moved by no more than the edges' accuracy ([`Spine::tangent_at_last_joint`]); a
    // turn inside the accuracy otherwise leaves a jump in each rail there of about the turn
    // times the ball's reach, over the trace's tolerance at a large ball (20176 r 1.9's edge 5
    // into edge 17: 3.0e-6 rad, rails 6.2e-6 apart against 5e-6)
    let (joined, _) = joined.tangent_at_last_joint(after);
    let piece = if after {
        joined.after().last()
    } else {
        joined.before().last()
    };
    let Some(far_t) = piece.map(|p| p.t(far)) else {
        return Ok(None);
    };
    Ok(Some((joined, far_t)))
}

/// The piece of NURBS curve `curve` over the edge's interval `[ta, tb]`, where an end of the
/// interval is an interior knot of multiplicity at least the degree: a joint where the curve
/// may turn, so the curve past it is another edge's, not this one's (row `PF1703`: a loft's
/// square section is one NURBS curve with a joint at each corner, and each wall's rim edge
/// runs on it over one span). A station at such an end reads the spine from above, the next
/// span's tangent there; on the piece the end is the domain's, read on this span. The piece
/// is on the same parameter and evaluates bit for bit as the curve does on the interval
/// ([`scx_nurbs::NurbsCurve::trimmed`] inserts nothing at a knot of that multiplicity).
/// `None` where no end is such a joint, nor beside a knot as below: the curve is the spine as it
/// is.
///
/// An end within two units in the last place of such a knot is at it (row `PF2841`, the
/// rounding of [`middle_on_knot`]): a Boolean that splits its intersection curve at a
/// knot puts the vertex's parameter there to rounding (a cone less a cylinder: an edge
/// ending at `78.30452802214069` on a curve whose knot is `78.30452802214067`). Read as it
/// is, the knot is a break of the spine one rounding short of the joint, and the round's net
/// and rails get a span that long, whose Bézier controls coincide: a crease across the
/// round's surface and its rails there (the Full check's `SurfaceFlaw` `Crease`, `TrimShape`
/// `Sharp` and `CurveShape` findings). The piece ends at the knot; the rounding past it is
/// its end span run on.
///
/// An end up to an inner pole past an interior knot keeps no span between the two (row `PF7288`):
/// the pin's edge trim lands on such a knot (`knot_within_pole`,
/// [`scx_nurbs::NurbsCurve::pole_free_cut`]). A slit torus's rim ends `1.3e-8` past a double
/// knot of its section: the net of the rim's three links joined had a span between the two, and
/// its rails failed the Full check (`InnerPoles`). The pin then stretches the trimmed curve onto
/// the edge's interval; here the span on the edge's side of the knot is lengthened to the end by
/// its own polynomial ([`scx_nurbs::NurbsCurve::lengthened`]), so the piece is on the curve's
/// own parameter and is the curve itself up to the knot. The sections and a held chamfer's feet
/// (row `PF5145`) are measured from the edge's own points, so past the knot it is taken only where
/// it is proved to be the curve, parameter by parameter: each coordinate to its own rounding, and
/// no further off than the edge has left to spend ([`same_to_rounding`]); and where the curve runs
/// in one direction either side of the knot, and the piece at the end as the curve does
/// ([`crate::chain::one_direction`], read from the stored points' differences: a point's place
/// proves nothing of a direction). A piece of one span is asked so at both its ends, as
/// lengthening its one span moves the points beside each. Any other knot is kept, a corner
/// however short its far side among them, and one where a direction is not proved.
fn own_piece(curve: &Curve, [ta, tb]: [f64; 2], room: Room) -> Option<Curve> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let kv = n.knot_vector();
    let (d, knots) = (kv.domain(), kv.knots());
    let joint = |t: f64| {
        let r = 2.0 * f64::EPSILON * t.abs();
        let from = knots.partition_point(|&k| k < t - r);
        knots
            .get(from..)
            .unwrap_or(&[])
            .iter()
            .copied()
            .take_while(|&k| k <= t + r)
            .filter(|&k| k > d.min() && k < d.max() && kv.multiplicity(k) >= kv.degree())
            .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
    };
    let (ja, jb) = (joint(ta), joint(tb));
    // a knot inside the interval an inner pole from its end `t`, which is at no joint
    let beside = |t: f64, at: Option<f64>| {
        let k = n.pole_free_cut(t, room.zone, false).ok()?;
        (at.is_none() && k > ta && k < tb).then_some(k)
    };
    let near = [beside(ta, ja), beside(tb, jb)];
    let at_joint = ja.is_some() || jb.is_some();
    if !at_joint && near == [None; 2] {
        return None;
    }
    let over = Extent1d::new(ja.unwrap_or(ta), jb.unwrap_or(tb))?;
    let whole = n.trimmed(over).ok()?;
    let mut piece: Option<scx_nurbs::NurbsCurve<3>> = None;
    // the ends whose knot has gone
    let mut gone = [false; 2];
    for (end, k) in near.into_iter().enumerate() {
        let Some(k) = k else { continue };
        let mut dropped = gone;
        let inside = if end == 0 {
            dropped[0] = true;
            Extent1d::new(k, over.max())
        } else {
            dropped[1] = true;
            Extent1d::new(over.min(), k)
        };
        let from = piece.as_ref().unwrap_or(&whole);
        let run_on = inside
            .and_then(|r| from.trimmed(r).ok())
            .and_then(|p| p.lengthened(over).ok())
            .filter(|p| same_to_rounding(&whole, p, room.spare))
            .filter(|p| {
                use crate::chain::one_direction;
                let one = p.knot_vector().span_count() == 1;
                let ends = [(ta, Approach::Above), (tb, Approach::Below)];
                one_direction((n, k, Approach::Below), (n, k, Approach::Above))
                    && ends.into_iter().zip(dropped).all(|((t, side), gone)| {
                        !(gone || one) || one_direction((n, t, side), (p, t, side))
                    })
            });
        if run_on.is_some() {
            piece = run_on;
            gone = dropped;
        }
    }
    piece
        .or_else(|| at_joint.then_some(whole))
        .map(|p| Curve::Nurbs(Arc::new(p)))
}

/// What [`own_piece`] measures by, both in mm.
#[derive(Debug, Clone, Copy)]
struct Room {
    /// The body's zone.
    zone: f64,
    /// How far the piece may stand from the edge's curve: what the edge leaves of the
    /// intersection tolerance (two zones, the pin's `xsect_tol`) that a joint of two links is
    /// held to. An edge with nothing recorded is within a zone, so it leaves one; one that has
    /// recorded both leaves nothing.
    spare: f64,
}

/// [`own_piece`] of edge `e` of `body`, whose curve and interval ([`curve_of`]) these are.
fn edge_piece(body: &Brep, e: EdgeId, curve: &Curve, over: [f64; 2]) -> Option<Curve> {
    let zone = body.resolution().zone().mm();
    let spare = 2.0 * zone - accuracy(body, body.edge(e)?);
    own_piece(curve, over, Room { zone, spare })
}

/// Whether two curves on one domain are proved one at every parameter: they differ by rounding
/// alone, each coordinate by its own, and are no more than `spare` apart, that rounding counted
/// ([`scx_nurbs::deviation::rounding_apart`]). The first alone would let a curve far out hide more
/// than a zone in its rounding; the second alone would take a real move for none.
fn same_to_rounding(
    a: &scx_nurbs::NurbsCurve<3>,
    b: &scx_nurbs::NurbsCurve<3>,
    spare: f64,
) -> bool {
    let apart = scx_nurbs::deviation::rounding_apart(a, b);
    matches!(apart, Ok(Some(d)) if d <= spare)
}

/// The middle `tm` of an edge's interval, or the knot of `spine` it is to the rounding of a
/// midpoint: within two units in the last place (row `PF2536`). A fit's first knot is its
/// domain's middle (`scx_nurbs::fit` reads `0.5 a + 0.5 b` where the trace reads
/// `0.5 (a + b)`), so an edge fitted over its own interval often has a knot one unit off its
/// middle. Started on the middle, the march's first span runs to that knot ([`Tracer::up_to_a_break`]):
/// a span one unit long, whose cubic's control points coincide: a rail trim with no speed
/// there (the twisted sweep's corner bodies, edge 75 on face 13: the Full check's `TrimShape`
/// Slow finding). The steps after a span cut short no longer grow from its bound ([`after_cut`],
/// row `PF2552`), so the creep that also followed it (about 45 spans doubling from it, the
/// `TrimShape` Sharp finding) is gone without this; the span itself is not, and with the
/// march started on the middle the Slow finding stays (measured on both bodies). Started on
/// the knot, the march reads the spine from each side there as at any knot it reaches
/// ([`Tracer::march`]); the edge's reading at the middle is the same point to rounding.
fn middle_on_knot(spine: &Spine, tm: f64) -> f64 {
    let r = 2.0 * f64::EPSILON * tm.abs();
    spine
        .breaks(tm - r, tm + r)
        .into_iter()
        .min_by(|a, b| (a - tm).abs().total_cmp(&(b - tm).abs()))
        .unwrap_or(tm)
}

/// What a ball's [`TraceError::TooTight`] refusal names its size from, kept by [`run`] once the
/// link's blend is decided (rows PF5595, PF5624): the edge's supports, spine and asked size,
/// and where the ball's zone is read ([`closed::Ask`]). Every `TooTight` refusal of the link names
/// its size and open bound through [`TightZone::named`], as the pin's `refuse_irregular_balls`
/// names every ball its enclosure check refuses (`p3.rs`), whichever site read the radius that
/// works: the scan along the edge ([`ball_regular`]), the first station's focal test
/// ([`first_reads`]) or a face wider than the ball where no station was found
/// ([`wider_than_a_face`]).
struct TightZone<'a, 'r> {
    body: &'a Brep,
    rims: &'a closed::Rims<'r>,
    edge: EdgeId,
    faces: [FaceId; 2],
    lims: [f64; 2],
    tm: f64,
    from: Option<VertexId>,
    joins: [Option<VertexId>; 2],
    beside: [Option<EdgeId>; 2],
    seeds: [Point2; 2],
    supports: [&'a Support; 2],
    spine: &'a Spine,
    size: DefSize,
    section: Section,
    /// A rolling ball of varying radius (a law): it names the radius that works as read.
    law: bool,
    /// Whether the trace is a whole run ([`Reach::JUDGES`]), whose refusal names a size. A
    /// reach that stops at its first station (a contact or section probe) reads a `TooTight`
    /// as no section there, and names nothing (`// perf:` no zone read on its path).
    names: bool,
    tol: f64,
}

/// The size a [`TraceError::TooTight`] refusal names ([`TightZone::named`]).
#[derive(Debug, Clone, Copy)]
struct TightNamed {
    /// The size named: the limit, less the fit margin where the zone is open there.
    fits: f64,
    /// The open geometric limit (the pin's `fit_open_limit`): no radius at or past it fits.
    limit: f64,
}

impl TightZone<'_, '_> {
    /// The blend of the edge's supports and spine at `size`.
    fn blend(&self, size: DefSize) -> Result<Blend, TraceError> {
        let [s0, s1] = self.supports;
        Blend::new(
            [s0.clone(), s1.clone()],
            self.spine.clone(),
            size,
            self.section,
        )
        .map_err(|cause| TraceError::Blend { cause })
    }

    /// The size named for a ball a face does not enclose, `works` the radius that works there
    /// (the pin's `refuse_irregular_balls`, `p3.rs`, #2652 and #2401), with `asked` the blend at
    /// the asked size: a face as wide as the ball along part of the edge only (a partial open
    /// zone, `closed::still::open_zone`) with a radius below `works` caps both, the size named
    /// being that radius less the fit margin (`Open::fits`). Otherwise the zone is read at
    /// `works`, where the ball may stand still in the face that did not enclose it (a notch's
    /// floor rounded wider than the notch, row PF5595): open at an end there, that radius is
    /// refused too, so the fit margin ([`crate::plan::FIT_MARGIN`] of the edge's accuracy)
    /// comes off the size named; closed, it builds at that radius. The limit is `works`
    /// unadjusted. A law, or no radius that works, names `works` as it is.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    fn named(
        &self,
        asked: &Blend,
        works: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<TightNamed, TraceError> {
        let mut named = TightNamed {
            fits: works,
            limit: works,
        };
        if self.law || !(works > 0.0) {
            return Ok(named);
        }
        let ask = closed::Ask {
            body: self.body,
            rims: self.rims,
            edge: self.edge,
            faces: self.faces,
            lims: self.lims,
            tm: self.tm,
            from: self.from,
            joins: self.joins,
            beside: self.beside,
            seeds: self.seeds,
            blend: asked,
            tol: self.tol,
        };
        match closed::still::open_zone(&ask, budget, stop)? {
            Some(open) if open.partial && open.radius < works => {
                named.limit = open.radius;
                named.fits = open.fits;
            }
            _ => {
                if let Ok(at) = self.blend(DefSize::Constant(Length::from_mm(works)))
                    && closed::still::open_zone(&closed::Ask { blend: &at, ..ask }, budget, stop)?
                        .is_some()
                {
                    let margin = self.body.edge(self.edge).map_or(0.0, |edge| {
                        crate::plan::FIT_MARGIN * accuracy(self.body, edge)
                    });
                    named.fits = (works - margin).max(0.0);
                }
            }
        }
        Ok(named)
    }

    /// `got` with a [`TraceError::TooTight`] refusal of this edge read at one station (the
    /// first station's focal test, [`first_reads`], or a face wider than the ball,
    /// [`wider_than_a_face`]: no open bound kept yet) named through [`Self::named`], its
    /// size read there (`1 / k`, or the face's radius) the radius that works; the open bound
    /// is that radius, capped as named (the pin's `fit_open_limit`). Any other answer is
    /// `got` as it is. Not a retry: the refusal stands, only the size it names is read.
    ///
    /// # Errors
    ///
    /// `got`'s refusal, the budget's and the stop's.
    fn name<T>(
        &self,
        got: Result<T, TraceError>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<T, TraceError> {
        match got {
            Err(TraceError::TooTight {
                edge,
                face,
                offset,
                fits,
                below: None,
                sampled,
            }) if self.names && edge == self.edge => {
                let asked = self.blend(self.size.clone())?;
                let named = self.named(&asked, fits, budget, stop)?;
                Err(TraceError::TooTight {
                    edge,
                    face,
                    offset,
                    fits: named.fits,
                    below: (named.limit > 0.0).then_some(named.limit),
                    sampled,
                })
            }
            other => other,
        }
    }
}

/// Only a stop or an exhausted budget passes through a reach estimate (row `PF5799`), or
/// through a run started off its link's measured middle ([`run`]): every other failure leaves
/// the estimate, or the middle, unread.
fn fatal(cause: TraceError) -> Result<(), TraceError> {
    match cause {
        TraceError::Exhausted(_) | TraceError::Stopped => Err(cause),
        _ => Ok(()),
    }
}

/// How much farther than the trace's run past an open end a held chamfer's spine is followed
/// there: the run is counted in the spine's parameter at the speed it has at the end.
const RUN_ROOM: f64 = 1.25;

/// How far past an open end the trace runs (3D, before the spine's speed and the caps), given
/// WR-609's reach `reach` (`2 d_hi + r_hi`) and the first-order estimate `crossing` of where
/// the rail meets the other blend's at the pin's concave corner there
/// ([`concave_crossing`], `0` where it does not apply).
///
/// One choice made before the trace, never after one fails: where the estimate lies within
/// the reach the reach stands; past it, the trace runs to the estimate and the reach again
/// beyond it. That second reach is search room, not geometry: the estimate is first order
/// (a curved rail can cross farther than its tangent does), and past the crossing the run
/// needs the room any open end has. The step at `crossing == reach`, from `reach` to about
/// twice it, is that room; below it WR-609 is unchanged, so a crossing the reach covers takes
/// no more trace than before.
fn search_reach(reach: f64, crossing: f64) -> f64 {
    if crossing > reach {
        reach + crossing
    } else {
        reach
    }
}

/// The first-order estimate of how far (3D) past its end `v` (`[0, 1]`: its start or end)
/// the rail of edge `e` on a support runs before it crosses the rail of the other blended edge
/// there (row `PF5799`), where `v` is the pin's concave corner of that support between the
/// two ([`crate::corner::concave_turn`]: three edges, the other asked). The pin meets the two
/// blends' whole surfaces there (`calc_nx2_vert_fillet_x_fillet`, `blend/fillet_geom/p4.rs`),
/// its trace run on past the vertex over its supports' domains continued
/// (`setup_offset_extension`); the estimate sizes scx's trace for that ([`search_reach`])
/// and decides nothing else: the corner's own crossing, feet and gaps do
/// (`crate::turn::net_side_turn`).
///
/// In the support's tangent plane at `v` each rail runs along its edge's tangent, set back by
/// its ball's foot in the wedge between the faces' directions into them at `v`, at its own
/// chain's offsets: `e`'s `offsets` (on `faces`), the other's its own chain's as the plan
/// built it and asked it ([`closed::Rims::asked_chain`]), measured as that chain's trace
/// measures it ([`crate::wedge::measured`], [`crate::chamfer_section::on_chain`]). Offsets
/// are matched to faces by id, so the links' fin orders do not matter.
///
/// `Ok(0.0)` where it does not apply or does not read: `v` is no such corner, the other's
/// chain or ask is not given (rims made outside a plan), its offsets vary along it (held
/// setbacks), a reading or a size fails, or the crossing is not past
/// `e`'s end. The other chain's measurement's retries are not carried: the estimate only
/// sizes a search.
///
/// # Errors
///
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`] from any reading; no other.
#[allow(clippy::too_many_arguments)]
fn concave_crossing(
    body: &Brep,
    rims: &closed::Rims<'_>,
    e: EdgeId,
    (v, end): (VertexId, usize),
    (faces, offsets): ([FaceId; 2], [f64; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let Some(vx) = body.vertex(v) else {
        return Ok(0.0);
    };
    let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
    let others: Vec<EdgeId> = edges
        .iter()
        .copied()
        .filter(|&x| x != e && rims.is_asked(x))
        .collect();
    let ([_, _, _], [other]) = (edges.as_slice(), others.as_slice()) else {
        return Ok(0.0);
    };
    let other = *other;
    let Some((neighbour, k)) = rims.asked_chain(other) else {
        return Ok(0.0);
    };
    // the neighbour's offsets, as its own trace measures them (a stop asked before then ends
    // the run here, as the measurement may not look)
    stop.check()?;
    let measured = match crate::wedge::measured(
        body,
        &neighbour.chain,
        &neighbour.size,
        neighbour.section,
        budget,
        stop,
    ) {
        Ok(m) => m.value,
        Err(cause) => return fatal(cause).map(|()| 0.0),
    };
    let mut measured = measured;
    let sizes = neighbour.chain.link_sizes(body, &neighbour.size);
    let links: Vec<EdgeId> = neighbour
        .chain
        .links()
        .iter()
        .map(super::chain::Link::sole)
        .collect();
    if let Err(cause) = crate::chamfer_section::on_chain(
        body,
        &links,
        &sizes,
        neighbour.section,
        rims,
        &mut measured,
        tol,
        budget,
        stop,
    ) {
        return fatal(cause).map(|()| 0.0);
    }
    // a stop or a spent budget on any link's or run's read ends the run, whichever link the
    // estimate reads (row PF5799, t2 1218zzGA); the budget's spend is rechecked as well, as a
    // read the measurement drops may have spent it
    for m in &measured {
        if let Err(cause) = m.reading {
            fatal(cause)?;
        }
    }
    if budget.used() > budget.limit() {
        return Err(TraceError::Exhausted(Exhausted {
            limit: budget.limit(),
        }));
    }
    stop.check()?;
    let (Some(m), Some(size)) = (measured.get(k), sizes.get(k)) else {
        return Ok(0.0);
    };
    let mid = match &m.reading {
        Ok(r) => *r,
        Err(cause) => return fatal(*cause).map(|()| 0.0),
    };
    // a chain that holds its setbacks at every station ([`run`]'s held chain, rows PF5512,
    // PF5145) has no fixed offsets to read
    let held_chain = match m.chain_bend {
        crate::chain::ChainBend::BendsConflicting => true,
        crate::chain::ChainBend::Bends => m.varies,
        crate::chain::ChainBend::Straight => false,
    };
    if m.curved.is_none()
        && m.holds
        && (m.conflicting || m.varies || held_chain)
        && !matches!(size.held(other, mid.faces), Ok(None))
    {
        return Ok(0.0);
    }
    let [m0, m1] = mid.into;
    let theta = fmath::acos(m0.dot(m1).clamp(-1.0, 1.0));
    // as the neighbour's run takes them: measured on its faces' curves where its chain
    // takes that, else turned into offsets once at its chain's wedge (row BL54a)
    let at = match m.curved {
        Some(c) => c.offsets,
        None => match size.at_wedge(
            other,
            mid.faces,
            m.wedge.unwrap_or(theta),
            neighbour.section,
        ) {
            Ok(at) => at.offsets,
            Err(_) => return Ok(0.0),
        },
    };
    let [p0, p1] = mid.faces;
    let [q0, q1] = at;
    let theirs = [(p0, q0), (p1, q1)];
    let [f0, f1] = faces;
    let [g0, g1] = offsets;
    let ours = [(f0, g0), (f1, g1)];
    let (Ok((oc, [o0, o1])), Ok((_, [ta, tb]))) = (curve_of(body, other), curve_of(body, e)) else {
        return Ok(0.0);
    };
    let tv = if end == 0 { ta } else { tb };
    let ov = if (oc.point(o0) - vx.point()).length() <= (oc.point(o1) - vx.point()).length() {
        o0
    } else {
        o1
    };
    // an edge's setback on support `face` at its point `t`: its ball's foot there, at the
    // offsets `offs` by face, in the wedge between the faces' directions into them
    let back = |edge: EdgeId,
                t: f64,
                offs: [(FaceId, f64); 2],
                face: FaceId,
                budget: &mut Budget|
     -> Result<Option<f64>, TraceError> {
        let r = match read(body, edge, t, budget, stop) {
            Ok(r) => r,
            Err(cause) => return fatal(cause).map(|()| None),
        };
        let off = |f: FaceId| offs.iter().find(|(g, _)| *g == f).map(|(_, o)| *o);
        let [r0, r1] = r.faces;
        let (far, own) = if r0 == face { (r1, r0) } else { (r0, r1) };
        let (Some(own), Some(far)) = (off(own), off(far)) else {
            return Ok(None);
        };
        let theta = fmath::acos(r.into[0].dot(r.into[1]).clamp(-1.0, 1.0));
        let (s, c) = (fmath::sin(theta), fmath::cos(theta));
        Ok((s > 0.0 && r.faces.contains(&face)).then(|| (far + own * c) / s))
    };
    for face in faces {
        if !mid.faces.contains(&face) {
            continue;
        }
        let Some(turn) = crate::corner::concave_turn(body, face, v, [e, other], budget, stop)?
        else {
            continue;
        };
        let Some(n) = turn
            .normal
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            continue;
        };
        let (Some(se), Some(so)) = (
            back(e, tv, ours, face, budget)?,
            back(other, ov, theirs, face, budget)?,
        ) else {
            continue;
        };
        let ((x, a), (_, b)) = (turn.arrive, turn.leave);
        let (na, nb) = (n.cross(a), n.cross(b));
        // the arriving rail `s a + d_a na` meets the leaving one (`nb . p = d_b`) at `s`, past
        // `v` where positive; the leaving rail `s b + d_b nb` meets the arriving one
        // (`na . p = d_a`) at `s`, past `v` (behind its edge's start) where negative
        let past = if x == e {
            (so - se * nb.dot(na)) / nb.dot(a)
        } else {
            -(so - se * na.dot(nb)) / na.dot(b)
        };
        if past.is_finite() && past > 0.0 {
            return Ok(past);
        }
    }
    Ok(0.0)
}

#[allow(clippy::too_many_arguments)]
fn run<R: Reach>(
    body: &Brep,
    rims: &closed::Rims<'_>,
    e: EdgeId,
    m: &crate::chain::Measured,
    first: Option<f64>,
    from_join: bool,
    joins: [Option<VertexId>; 2],
    beside: [Option<EdgeId>; 2],
    asked: &Size,
    section: Section,
    tol: f64,
    past: &[FaceId],
    neighbours: bool,
    centred: bool,
    rolls: [bool; 2],
    on: [Option<f64>; 2],
    across: [bool; 2],
    plain: [bool; 2],
    spined: [bool; 2],
    on_beside: [bool; 2],
    sections: [Option<radial::EndPlane>; 2],
    route: Option<(bool, bool)>,
    crossed: [bool; 2],
    whole: Option<&ChainSamples<'_>>,
    crossings: Option<&Crossings>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<R::Out, TraceError> {
    // a measurement cut short by a stop or a spent budget is the answer of every run, one
    // started off the middle (`first`) too, which reads its own station: the link's wedge and
    // its chain's law were not measured (row PF6215, t2 1221zzUI). A middle that only does not
    // read leaves a run started elsewhere its own reading (row PT15e)
    if let Err(cause) = m.reading {
        fatal(cause)?;
    }
    // the faces the trace runs past, read by the own-face probe before a neighbour swap
    let own_past = past;
    let (curve, [ta, tb]) = curve_of(body, e)?;
    // the edge's own piece where its interval ends at a joint of the curve (row PF1703)
    let own = edge_piece(body, e, curve, [ta, tb]);
    let curve = own.as_ref().unwrap_or(curve);
    // a straight edge stored as a NURBS curve is the line it is, by the same parameter: its
    // round can be the closed form ([`closed`])
    let spine = curve.as_line().map(Curve::Line);
    let curve = spine.as_ref().unwrap_or(curve);
    // a joined end run on past its vertex to the section the next link's crossing ball holds
    // on the two spines joined (rows `PF1006`, `PF2333`): the spine runs on along the next
    // link's edge there, the pin's one spine of the smooth sequence ([`spine_past`])
    let mut joined: Option<Spine> = None;
    // the next link's edge each end runs on along, where it does
    let mut ran_on: [Option<EdgeId>; 2] = [None; 2];
    for (end, (((o, j), n), s)) in on.iter().zip(joins).zip(beside).zip(spined).enumerate() {
        let past = s && o.is_some_and(|o| if end == 0 { o < ta } else { o > tb });
        if let (true, Some(_), Some(n)) = (past, j, n) {
            if let Some(slot) = ran_on.get_mut(end) {
                *slot = Some(n);
            }
            let from = joined.take().unwrap_or_else(|| Spine::from(curve.clone()));
            let size = asked.scale().mm();
            joined = Some(
                spine_past(body, e, &from, [ta, tb], end, n, size, true, None)?.unwrap_or(from),
            );
        }
    }
    // the blend's spine; `curve` stays the link's own, which the closed forms and the centre
    // curve read (on the edge's interval the two are one)
    let mut spine = joined.unwrap_or_else(|| Spine::from(curve.clone()));
    // whether it comes to run on a measured meeting ([`Run::rim`])
    let mut measured: Option<Owed> = None;
    // whether it is held from its two faces' meeting, not from its edge's curve ([`Run::on_meeting`])
    let mut on_meeting = false;
    // a join on a periodic face's seam (row PF1906: half of a wall's U-shaped edge, split at
    // a spindle's seam, whose ball there touches the spindle on the seam) reads its feet on
    // either side of it: they are taken on the link's own side, nearest its middle's
    let join_near = match (&m.reading, first) {
        (Ok(mid), Some(_)) if from_join => Some(mid.uv),
        _ => None,
    };
    // the first station: the edge's middle, read once per chain, or a station `first` off
    // it (row `PT15e`), read there. A middle on a knot of the spine to rounding is that knot
    // ([`middle_on_knot`])
    let (tm, reading) = match first {
        Some(t) => (t, read(body, e, t, budget, stop)?),
        None => (middle_on_knot(&spine, 0.5 * (ta + tb)), m.reading?),
    };
    let (sides, cusp) = decide_sides(body, e, &reading, asked.scale().mm())?;
    // at a cusp a round's ball sits back from the edge where the faces part by its diameter;
    // a chamfer's distances are measured along the faces from the edge, as on any other edge
    // (row PF5657, the pin's #33301: `chamfer_section::knife_at`)
    let cusp = match cusp {
        Some(_) if section == Section::Chord && matches!(asked, Size::Chamfer(_)) => Some(
            crate::chamfer_section::knife_at(body, e, &reading, asked, budget, stop)?,
        ),
        Some(gap) => Some(in_cusp(asked, section, gap).ok_or(TraceError::KnifeEdge { edge: e })?),
        None => None,
    };
    // the wedge the ball sits in, read at the edge's middle; the size there (crate::size):
    // the centre's offsets off each face and its feet's setbacks back from the edge
    let [b0, b1] = reading.into;
    let theta = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
    let size_err = |cause| match cause {
        SizeError::NoWedge { .. } => TraceError::KnifeEdge { edge: e },
        cause => TraceError::Size { edge: e, cause },
    };
    // a law is mapped onto the edge and read at its middle; its reach is judged by the top
    // of its certified range over the edge (the march's run is certified below)
    let law = match asked {
        Size::Law(l) => {
            let ends = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?.ends();
            Some(l.on(e, curve, [ta, tb], ends).map_err(size_err)?)
        }
        _ => None,
    };
    // a chamfer measured on its faces' curves, where its chain takes that (row PF2094,
    // crate::chamfer_section; a distance and angle beside a curved face ends on it, row BL30)
    let curved = if cusp.is_none() { m.curved } else { None };
    // a chamfer's setback below the smallest size a round builds puts its rail on the edge
    // within the zone: refused naming it, before its offsets are read (which may fold), the
    // given distances as they are (a knife edge's too) and an angle's or a chord's at the
    // chain's wedge (the pin's `setback_below_resolution` in `prepare_chamfers_along`,
    // #21004). Not a retry or a swallowed refusal: a size whose setbacks are not read here
    // (a cause from `held` or `setbacks`) is refused by the reading just below
    // (`at_wedge`), which reads the same setbacks first and returns that cause; a cusp's
    // sizes with no chamfer are refused by `knife_at` above. A chamfer's conic (the pin's
    // two-distance fillet, row `PF1391`) has its setbacks read alike (the pin's
    // `prepare_sized_offsets`)
    if section == Section::Chord
        || (matches!(section, Section::Conic(_)) && matches!(asked, Size::Chamfer(_)))
    {
        let setbacks = match asked.held(e, reading.faces) {
            Ok(Some(held)) => Some(held.map(Length::mm)),
            // a distance and angle beside a curved face: its true feet's setbacks
            Ok(_) if curved.is_some() => curved.map(|c| c.setbacks),
            Ok(None) if cusp.is_none() => asked
                .setbacks(e, reading.faces, m.wedge.unwrap_or(theta))
                .ok()
                .flatten(),
            _ => None,
        };
        let zone = body.resolution().zone();
        if let Some(s) =
            setbacks.and_then(|s| crate::too_small::setback_below_resolution(s, zone.mm()))
        {
            return Err(size_err(SizeError::BelowResolution {
                size: Length::from_mm(s),
                zone,
            }));
        }
    }
    // row PF1992 (D70 = B, t2 1218zz90): a chamfer of distances on the chord profile is held
    // at every station, each foot the asked distance from the edge along its face's section
    // ([`Size::held_law`]), chosen here, before any offsets of a wedge are read: `held` is
    // its setbacks in the reading's face order. perf: a link whose sections are proved
    // straight at one wedge over the whole edge and any run-on
    // ([`crate::chamfer_section::sections_straight`]) keeps constant offsets at its own wedge,
    // the same feet, and their closed forms
    // row PF5695: the setbacks held, shortcut or not: a run moved onto a smooth neighbour
    // ([`neighbour::on_neighbour`]) leaves the straight sections the shortcut reads, and is held
    let held_asked = match asked.held(e, reading.faces).map_err(size_err)? {
        Some(held) if cusp.is_none() && asked.held_law(section) => Some(held),
        _ => None,
    };
    let at_held = match held_asked {
        Some(held) => {
            // the faces the shortcut reads that are planes, a wall written as a NURBS plane too
            // where its stored points are exactly in one ([`room::plane_net`]), so past the face as
            // well. A net within any allowance of a plane may ripple inside it or leave it past its
            // end, and the distance is measured along the net: it keeps the held law and its debts
            let next = ran_on.iter().flatten().filter_map(|n| body.edge(*n));
            let next = next.flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>());
            let flats: BTreeSet<FaceId> = (reading.faces.into_iter().chain(next))
                .filter(|&f| body.face(f).is_some_and(|x| room::plane_net(x.surface())))
                .collect();
            let planes = |faces: [FaceId; 2]| faces.iter().all(|f| flats.contains(f));
            let reach = held[0].max(held[1]).mm();
            let straight = |n: EdgeId, faces: [FaceId; 2]| {
                planes(faces) || crate::chamfer_section::sections_straight(body, n, faces, reach)
            };
            let beside_planes = |n: EdgeId| {
                body.edge(n).is_some_and(|x| {
                    let faces: Vec<FaceId> = x.fins().map(|f| f.face).collect();
                    <[FaceId; 2]>::try_from(faces).is_ok_and(planes)
                })
            };
            let runs_on = ran_on.iter().flatten().count() > 0;
            let shortcut = straight(e, reading.faces)
                && reading.faces.iter().all(|f| rims.onto(e, *f).is_none())
                && (!runs_on
                    || (planes(reading.faces)
                        && ran_on.iter().flatten().all(|n| beside_planes(*n))));
            (!shortcut).then_some(held)
        }
        _ => None,
    };
    // perf: row PF1992: a held link whose faces' sections are exactly lines or circles, the
    // same all along the edge, has its feet at constant offsets, read once on those sections
    // ([`crate::chamfer_section::held_constant`]), and their closed form: the same feet as held
    // station by station, exact instead of a net fitted to them. Not on a side that rolls over
    // or a run past the link's end along another edge, whose sections are not this edge's
    let constant = match at_held {
        Some(_)
            if ran_on.iter().all(Option::is_none)
                && reading.faces.iter().all(|f| rims.onto(e, *f).is_none()) =>
        {
            let stand_in = |f: FaceId| rims.analytic(f).map(scx_surface::StandIn::surface);
            crate::chamfer_section::held_constant(body, e, &reading, asked, stand_in, budget, stop)?
        }
        _ => None,
    };
    let (curved, at_held) = match constant {
        Some(c) => (Some(c), None),
        None => (curved, at_held),
    };
    let at = match (cusp.clone(), &law, curved, at_held) {
        (Some(at), _, _, _) => at,
        // the offsets are only the trace's reach here: the chord's point at the link's own
        // wedge (crate::size::Size::at_wedge's), its section the feet held
        (None, None, _, Some(d)) => {
            let [d1, d2] = d.map(Length::mm);
            let (s, c) = (fmath::sin(theta), fmath::cos(theta));
            crate::size::AtWedge {
                size: DefSize::Chords(d),
                offsets: [(d2 - d1 * c) / s, (d1 - d2 * c) / s].map(|r| r.max(0.0)),
                setbacks: [d1, d2],
            }
        }
        (None, None, None, None) if asked.held_law(section) => asked
            .at_wedge(e, reading.faces, theta, section)
            .map_err(size_err)?,
        (None, Some(l), _, _) => crate::size::law_at_wedge(l, e, tm, theta).map_err(size_err)?,
        (None, None, Some(c), _) => crate::size::AtWedge {
            size: DefSize::Offsets(c.offsets.map(Length::from_mm)),
            offsets: c.offsets,
            setbacks: c.setbacks,
        },
        // a chamfer's sizes are turned into offsets once, at its chain's wedge (row BL54a)
        (None, None, None, None) => asked
            .at_wedge(e, reading.faces, m.wedge.unwrap_or(theta), section)
            .map_err(size_err)?,
    };
    // a round's setbacks only seed its first station; where the chain's wedge (a chamfer's
    // measure, row BL54a) is not the link's own, the seeds are the feet at whichever of the
    // two wedges' setbacks lie nearer the edge, chosen here, up front ([`first_solved`],
    // rows PF4848, PF4849)
    let own_nears = match (section, &law, curved, m.wedge) {
        (Section::Circle, None, None, Some(wedge)) if cusp.is_none() && wedge != theta => asked
            .at_wedge(e, reading.faces, theta, section)
            .ok()
            .filter(|own| {
                own.setbacks
                    .iter()
                    .zip(at.setbacks)
                    .all(|(own, chain)| *own < chain)
            })
            .map(|own| {
                [(b0, own.setbacks[0]), (b1, own.setbacks[1])].map(|(w, d)| reading.p + w * d)
            }),
        _ => None,
    };
    let [mut r_hi, mut d_hi] = [at.offsets, at.setbacks].map(|x| x[0].max(x[1]));
    if let Some(l) = &law {
        let top = law_top(l, e, [ta, tb], theta)?;
        r_hi = r_hi.max(top[0]);
        d_hi = d_hi.max(top[1]);
    }
    if !(d_hi.is_finite() && at.setbacks.iter().all(|d| *d >= 0.0)) {
        return Err(TraceError::KnifeEdge { edge: e });
    }
    // WR-609: the trace reaches twice the feet's distance plus the radius past an open end
    let reach = 2.0 * d_hi + r_hi;
    // the pin's along-edge reach at an oblique end (row PF1992, [`room::along_reach`])
    let along = room::along_reach(body, e, reading.faces, [d_hi, r_hi], tol);

    // a side that rolls over (row `PF80`, [`crate::tangent_roll`]): its support is the face
    // beyond the smooth far edge of the face it rolls off, whose surface the seed is read on;
    // the ball stays in the material, so its side flips where the two faces' surfaces face
    // the material oppositely
    let mut reading = reading;
    let mut sides = sides;
    let mut rolled = [false; 2];
    let mut rolled_off = [None; 2];
    let solid_front = |f: FaceId| {
        body.face(f)
            .map(|x| x.shell(FaceSide::Front).region().is_solid())
    };
    for (((face, slot), side), over) in reading
        .faces
        .iter_mut()
        .zip(&mut rolled)
        .zip(&mut sides)
        .zip(&mut rolled_off)
    {
        *over = rims.rolled_off(e, *face).copied();
        if let Some(onto) = over.map(|r| r.onto) {
            if solid_front(*face) != solid_front(onto) {
                *side = match side {
                    Side::Front => Side::Back,
                    Side::Back => Side::Front,
                };
            }
            *face = onto;
            *slot = true;
        }
    }
    let mut seeds = [Point2::ORIGIN; 2];
    let mut nears = [reading.p; 2];
    let mut supports = Vec::with_capacity(2);
    // a closed NURBS face whose own seam the rails must cross is unrolled across it
    // (crate::unroll, research 80 BL45f); one that does not close exactly is refused below
    let seam_face = seam_crossed(body, e, reading.faces)
        .or_else(|| seam_at_joint(body, e, reading.faces, joins, asked.scale().mm()))
        // or the ball at the seam's own joint stands off it (row PF8037), told before the trace
        .or_else(|| crossings.and_then(|c| c.across_of(e, reading.faces)))
        .or_else(|| seam_at_turn(body, e, reading.faces, joins, rims, asked.scale().mm()));
    // the edge's ends its run goes on past (row PF1602)
    let open_ends: Vec<Point3> = [(ta, Approach::Above), (tb, Approach::Below)]
        .into_iter()
        .zip(joins)
        .filter(|(_, j)| j.is_none())
        .map(|((t, side), _)| spine.jet::<0>(t, side).point)
        .collect();
    // the open ends a run-on may keep something past (row PF1955): not one cut square by its
    // end faces ([`square_end`])
    let run_on: Vec<(Point3, Vec3)> = [(ta, Approach::Above), (tb, Approach::Below)]
        .into_iter()
        .zip(joins)
        .filter(|(_, j)| j.is_none())
        .map(|((t, side), _)| spine.jet::<1>(t, side))
        .filter(|jet| !square_end(body, e, jet.point, jet.d[0], reach + d_hi, tol))
        // nor one where another asked edge meets it (a corner between two blended edges,
        // which a mitre, turn or bevel settles): the support there is carried on as before the
        // ruling. The pin rules there too, but ruled at such corners the loft rims' turn mitres
        // and the two-circle loft's concave-corner round lost sound builds (row PF4648)
        .filter(|jet| !end_vertex(body, e, jet.point).is_some_and(|v| rims.runs_on(v, e)))
        .map(|jet| (jet.point, jet.d[0]))
        .collect();
    let run_on_ends: Vec<Point3> = run_on.iter().map(|(p, _)| *p).collect();
    let mut unrolled = [None; 2];
    // unrolled for its period alone, not a seam the rails must cross (row PF1602)
    let mut by_period = [false; 2];
    let mut swapped = [None; 2];
    let mut ruled = [false; 2];
    let mut continued = [false; 2];
    let mut on_round = false;
    for (k, face_id) in reading.faces.iter().enumerate() {
        let face = body
            .face(*face_id)
            .ok_or(TraceError::NotTwoFaces { edge: e })?;
        if !face.is_region_proved() {
            return Err(TraceError::RegionUnproved { face: *face_id });
        }
        let s = face.surface();
        let uv = reading.uv.get(k).copied().unwrap_or(Point2::ORIGIN);
        let w = reading.into.get(k).copied().unwrap_or(b0);
        let d = at.setbacks.get(k).copied().unwrap_or(d_hi);
        let near = match curved {
            Some(c) => c.feet.get(k).copied().unwrap_or(reading.p),
            None => reading.p + w * d,
        };
        budget.charge(1)?;
        let hint = (!rolled.get(k).copied().unwrap_or(false)).then_some(uv);
        let seed = s
            .invert(near, hint, None, budget, stop)
            .map_err(|_| TraceError::NoFoot {
                edge: e,
                face: *face_id,
            })?
            .foot()
            .at;
        let seed = match join_near.and_then(|n| n.get(k).copied()) {
            Some(mid) => {
                let d = s.domain();
                let unwrap = |x: f64, near: f64, period: Option<f64>| match period {
                    Some(q) if q > 0.0 => x - ((x - near) / q).round() * q,
                    _ => x,
                };
                Point2::new(
                    unwrap(seed.x, mid.x, d.u.period()),
                    unwrap(seed.y, mid.y, d.v.period()),
                )
            }
            None => seed,
        };
        if let (Some(slot), Some(n)) = (seeds.get_mut(k), nears.get_mut(k)) {
            *slot = seed;
            *n = near;
        }
        let side = sides.get(k).copied().unwrap_or(Side::Front);
        let mut surface = s.clone();
        // whether the support is the face's own surface (not a net put in its place)
        let mut own = true;
        // a rolled side's face beyond is often an earlier round, whose points are exactly its
        // net at the same `uv`: the station's proof and the leaves read the net
        if let Some((net, _)) = crate::geom::exact_net(s) {
            surface = net;
            on_round |= rolled.get(k).copied().unwrap_or(false);
            own = false;
        }
        // the pin's closed chamfer on an offset whose fitted net meets itself at an angle:
        // the support is a net of the exact section closing smoothly, proved within the
        // offset's bound, unrolled (research 88 `PF960`); the face keeps its exact offset
        if let Some((net, gap)) = closed_chamfer_support(body, e, s, section, tol, budget, stop)?
            && let Some((axis, l)) = unroll::closed_axis(&net)
            && let Some(u) = unroll::unrolled(&net, axis, l)
            && let Some(copy) = unroll::copy_gap(&net, axis, l)
        {
            surface = Surface::Nurbs(Arc::new(u));
            own = false;
            if let (Some(slot), Some(g)) = (unrolled.get_mut(k), swapped.get_mut(k)) {
                *slot = Some((axis, l));
                // rounded up: the sum is widened by its own rounding
                *g = Some((gap + copy) * (1.0 + f64::EPSILON));
            }
        } else if let Surface::Nurbs(n) = s
            && let Some((axis, l)) = unroll::closed_axis(n)
            // the face's own seam, or a net with a period there whose rail, run on past an
            // open end, may reach the domain's end, where each piece's polynomial continued is
            // not the surface (row PF1602, pt-72731fcb); unrolled, the end is a knot line the
            // march crosses. A net the plan reads as a quadric keeps its stand-in.
            && (seam_face == Some(*face_id)
                || (n.period(axis).is_some()
                    && rims.analytic(*face_id).is_none()
                    && (on.iter().any(Option::is_some)
                        || runs_to_end(n, axis, &open_ends, reach + d_hi))))
            && let Some(u) = unroll::unrolled(n, axis, l)
        {
            surface = Surface::Nurbs(Arc::new(u));
            own = false;
            if let Some(slot) = unrolled.get_mut(k) {
                *slot = Some((axis, l));
            }
            if let Some(p) = by_period.get_mut(k) {
                *p = seam_face != Some(*face_id);
            }
        }
        // row PF1955: a NURBS face's own surface is continued past its domain by the ruled
        // tangent extension, as the pin's offset surfaces extend a B-spline base (G1R,
        // `surface::offset_surface::extend_toward`); its own polynomial carried on can curl
        // (a cubic wall's rail past its end vertex never reached the end face). Only the
        // pin's analytic kinds continue as themselves (`extends_as_itself`), which scx holds
        // as their own surfaces, not NURBS; a periodic direction is not extended. Only the
        // sides the run-on past an open end reaches ([`ruled_past`]), one domain each: past
        // it the ruled span's own polynomial is the same lines carried on. A reading that
        // stops at its first station ([`Reach::SOLVED`]) runs past nothing. A net the plan
        // reads as a quadric stands for that quadric (below), which the pin continues as
        // itself (`extend_as_itself`), as the net's own conic pieces carried on are.
        if own
            && !R::SOLVED
            && rims.analytic(*face_id).is_none()
            && let Surface::Nurbs(n) = &surface
            && let Some(x) = ruled_past(
                n,
                *face_id,
                edge_side(body, *face_id, e),
                &run_on_ends,
                reach + d_hi,
            )?
        {
            surface = Surface::Nurbs(Arc::new(x));
            if let Some(r) = ruled.get_mut(k) {
                *r = true;
            }
        }
        // row PF5521: a sweep's own surface (a twisted flank) is carried past its domain by its
        // definition ([`scx_surface::extend`]: a screw by stations past its turn's ends, a
        // path by its end legs run on; its profile by its own continuation), on the sides the run-on past an
        // open end reaches, one domain each, as a NURBS face is ruled past ([`ruled_past`]).
        // Its net ends at the domain, where a foot's Newton steps stop (`Procedural::polish`
        // keeps them in the net's box): the centres run on past the end stalled there, short of
        // the end face, and the rail found no crossing (sharp_spiral's helical edge A rounded
        // 1.5 and 2). The pin extends its base surfaces' domains for the trace
        // (`FilletSolver::setup_offset_extension`, `domain_extension`).
        if own
            && !R::SOLVED
            && rims.analytic(*face_id).is_none()
            && let Surface::Procedural(p) = &surface
            && matches!(p.definition(), Definition::Sweep(_))
            && let Some(x) = defined_past(
                p,
                &surface,
                (e, *face_id),
                edge_side(body, *face_id, e),
                &run_on,
                reach + d_hi,
                budget,
                stop,
            )?
        {
            surface = x;
            if let Some(c) = continued.get_mut(k) {
                *c = true;
            }
        }
        // a NURBS or offset face the plan read as a quadric stands for it (the pin's
        // `BlendQuadric::from_surface`): the exact class reads that quadric
        let support = match rims.analytic(*face_id) {
            Some(a) if own => {
                Support::standing_for(Arc::new(surface), side, placeholder(seed)?, a.clone())
            }
            // a wall revolved from an arc that passes its axis is a spindle torus, which no
            // [`Surface::Torus`] holds: the class reads it from the wall's definition (row
            // PF7124; the pin's `SurfOfRevolution` arm of `BlendQuadric::from_surface`)
            None if own && rims.promotes() => {
                Support::new(Arc::new(surface), side, placeholder(seed)?).on_spindle()
            }
            _ => Support::new(Arc::new(surface), side, placeholder(seed)?),
        };
        supports.push(support);
    }
    for ((uv, seed), r) in reading.uv.iter_mut().zip(seeds).zip(rolled) {
        if r {
            *uv = seed;
        }
    }
    // an open end at the pin's concave corner of a support it shares with another blended
    // edge (row `PF5799`): the first-order estimate of where the two blends' rails on it
    // cross sizes the trace past it ([`search_reach`])
    let vertices = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?.ends();
    let mut to_crossing = [0.0; 2];
    for (((c, v), join), end) in to_crossing.iter_mut().zip(vertices).zip(joins).zip([0, 1]) {
        if join.is_none() {
            *c = concave_crossing(
                body,
                rims,
                e,
                (v, end),
                (reading.faces, at.offsets),
                tol,
                budget,
                stop,
            )?;
        }
    }
    let to_side = |v| room::side_reach(body, e, reading.faces, v, [d_hi, r_hi]);
    // row PF1992: past an end where a wall of a held chamfer is ruled on, its spine is the
    // wall's own side there, the edge's tangent line; the edge's curve carried on leaves the
    // wall, and its sections would be held from a point off both faces
    let past_open = |spine: Spine,
                     supports: &[Support],
                     budget: &mut Budget|
     -> Result<(Spine, [bool; 2]), TraceError> {
        let ends = ruled_ends(
            body,
            e,
            supports,
            reading.faces,
            ruled,
            [ta, tb],
            &spine,
            tol,
        );
        let spine = straight_past(spine, [ta, tb], ends);
        // an edge that closes on itself has no end to run past
        let closed = body.edge(e).is_none_or(|x| x.start().id() == x.end().id());
        let open = joins.map(|j| j.is_none() && !closed);
        // as far as the trace may run there (`limit` below, or where it is asked on to, `on`), and
        // a foot's distance more: past the curve its last cubic goes on, off the walls (a slit's
        // two chamfers of 1.41, met half way round its host's tube, stood 2.8e-3 off their
        // distance). The trace's run is a parameter, the curve's a length: [`RUN_ROOM`] more for
        // what the spine's speed changes on the way
        let far: [f64; 2] = core::array::from_fn(|i| {
            let pick = |x: [f64; 2]| x.get(i).copied().unwrap_or(0.0);
            let (t, side) = if i == 0 {
                (ta, Approach::Above)
            } else {
                (tb, Approach::Below)
            };
            let own = search_reach(reach, pick(to_crossing));
            let own = vertices.get(i).map_or(own, |&v| own.max(to_side(v)));
            let asked = on.get(i).copied().flatten().map_or(0.0, |o| {
                (o - t).abs() * spine.jet::<1>(t, side).d[0].length()
            });
            RUN_ROOM * own.max(asked) + d_hi
        });
        let own = [spine.before().is_empty(), spine.after().is_empty()];
        let spine = met_past(
            body,
            e,
            spine,
            supports,
            reading.faces,
            [ta, tb],
            open,
            far,
            tol,
            budget,
            stop,
        )?;
        let followed = [
            own[0] && !spine.before().is_empty(),
            own[1] && !spine.after().is_empty(),
        ];
        Ok((spine, followed))
    };
    let mut followed = [false; 2];
    if held_asked.is_some() && matches!(at.size, DefSize::Chords(_)) {
        (spine, followed) = past_open(spine, &supports, budget)?;
    }
    let [mut s0, mut s1] =
        <[Support; 2]>::try_from(supports).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let mut edge_unproved = false;
    let mut size = at.size;
    let mut seed_blend = Blend::new(
        [s0.clone(), s1.clone()],
        spine.clone(),
        size.clone(),
        section,
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    // a rolling ball of varying radius's balls must not fold over the edge (row PF1092, the
    // pin's `BallsFold`), decided from the law and the supports before any trace
    let mut fold_owed = false;
    if let DefSize::Law(_) = size
        && let Some(over) = Extent1d::new(ta.min(tb), ta.max(tb))
    {
        // the ends the round closes on, its faces tangent there (row PF7169)
        let mut tangent = [false; 2];
        let within = tol / asked.scale().mm();
        for (slot, t) in tangent.iter_mut().zip([ta.min(tb), ta.max(tb)]) {
            *slot = tangent_end(body, e, t, within, budget, stop)?;
        }
        let cause = match seed_blend.balls_fold(over, tol, tangent, stop)? {
            Folding::Clear => None,
            // the last piece at a tangent end is not proved: refused as undecided under Prove,
            // the caller's `Proofs::Sample` takes the pin's reading and the run owes it
            Folding::ClearToClose { radius } if rims.proofs() == Proofs::Prove => {
                Some(BlendError::FoldUndecided { radius })
            }
            Folding::ClearToClose { .. } => {
                fold_owed = true;
                None
            }
            Folding::Folds { radius } => Some(BlendError::BallsFold { radius }),
            Folding::Undecided { radius } => Some(BlendError::FoldUndecided { radius }),
        };
        if let Some(cause) = cause {
            return Err(TraceError::Blend { cause });
        }
    }
    // a chamfer keeps its chain wedge's offsets (80 "BL54 as built"); its setbacks are held at
    // every station only in the pin's stationwise cases: the chain's planar wedges conflict, or
    // a closed chain with no planar link has links whose own wedges take different offsets
    // (pin #30528), and the chain may hold its setbacks (equal ones, or two that differ whose
    // offsets are positive at every link's own wedge, pin #34313, row PF5512; 80 "BL54c as
    // built", 88 "PF4066 as built").
    // In the varying case the pin holds every link not between planes, a link with a closed form
    // too (`stationwise = varying_chain && equal_chamfer && !planes(&index)`): its neighbours'
    // held rails meet it at the joints only where it is held as well (a creased island's line
    // wall beside its arcs: one closed form's offsets set it back 0.2978 against 0.3)
    // row PF5145: a held chain with a bending face is held from the edge on every link, its
    // links between planes too, so its links meet in one law at a smooth joint
    let held_chain = match m.chain_bend {
        crate::chain::ChainBend::BendsConflicting => true,
        crate::chain::ChainBend::Bends => m.varies,
        crate::chain::ChainBend::Straight => false,
    };
    // row PF1992: a chamfer of distances on the chord profile is held, or not, as chosen
    // above (`held`); the pin's station-wise cases below decide only a two-distance conic
    let held_law = asked.held_law(section);
    if cusp.is_none()
        && curved.is_none()
        && let Some(held) = asked.held(e, reading.faces).map_err(size_err)?
        && if held_law {
            at_held.is_some()
        } else {
            (m.varies || held_chain || (seed_blend.exact().is_none() && m.conflicting)) && m.holds
        }
    {
        // where a face of the chain bends in the section the setbacks are held from the edge,
        // not from where the feet's tangent planes meet (rows PF4992, PF5145, ruling D50 b; an
        // up-front choice by the kinds of the links' faces and edges), on every link of the
        // chain. perf: a link whose faces are proved straight in the section on its own edge
        // holds the same feet by its setbacks, and keeps their closed forms (the toilet's
        // cone); a link run on past its end along the next link's edge (PF1017) is held from
        // that edge. The law is the link's own ([`crate::chamfer_section::held_from_edge`]),
        // whatever station the run starts from: a run started at `first` (row PT15e) may start
        // where a bending face is straight in the section (the toilet's round at the rim's
        // joint with the top's arcs, its section there along the round's axis), and a law read
        // there would differ from the link's other runs' (row PF6215: a 9.8 rim chamfer's
        // round link held by setbacks, its foot on the round thrown to the round's far edge)
        let bending = m.chain_bend != crate::chain::ChainBend::Straight
            && (spined.iter().any(|s| *s) || crate::chamfer_section::held_from_edge(body, e));
        let from_edge = held_law || bending;
        if from_edge {
            // perf: this proof and the one past the edge's ends (`Tracer::held_past_ends`) are
            // new work, in place of `Tracer::in_wedge` on every span; its cost is in docs/research
            // 88, `PF6216 as built`
            // on a face that bends a chamfer as deep as its edge's own radius of curvature is held
            // from the curve its two faces meet in (row PF5548, [`rim::held`] decides, below); any
            // other from its edge's curve
            on_meeting = bending;
            match crate::wedge::keeps_side(body, e, budget, stop) {
                // row PF1992: a link held only for its asked distances is refused where the
                // wedge is proved to turn over, not where the proof does not settle: a face with no
                // enclosure of its normals (a wrapped pocket's wall) settles it at no width.
                // The stations read each section's side on the edge's own faces
                // ([`Blend::opening`]), and its faces owe the proof ([`Owed::WedgeKept`])
                Err(TraceError::LeavesWedge { turns: false, .. }) => {
                    edge_unproved = true;
                }
                r => {
                    r?;
                }
            }
            // row PF5548: its spine is the curve its two faces meet in, not the edge's fitted one,
            // whose curvature is off by as much as a foot's rate near the rim's own radius of
            // curvature; run on past a joint along the next link's own meeting
            if on_meeting {
                let depth = held[0].mm().max(held[1].mm());
                let rim = rim::held(body, e, curve, [ta, tb], depth, budget, stop)?;
                let mut on_rim = rim.is_some();
                let mut met = Spine::from(rim.unwrap_or_else(|| curve.clone()));
                for (end, n) in ran_on.iter().enumerate() {
                    let Some(n) = *n else { continue };
                    let theirs = next_rim(body, n, depth, budget, stop)?;
                    on_rim |= theirs.is_some();
                    let size = asked.scale().mm();
                    let theirs = theirs.as_ref();
                    met = spine_past(body, e, &met, [ta, tb], end, n, size, true, theirs)?
                        .unwrap_or(met);
                }
                if on_rim {
                    // and past an open end as any held chamfer's is
                    (spine, followed) = if held_asked.is_some() {
                        past_open(met, &[s0.clone(), s1.clone()], budget)?
                    } else {
                        (met, followed)
                    };
                }
                measured = on_rim.then_some(Owed::RimBetween);
            }
        }
        size = if from_edge {
            DefSize::Chords(held)
        } else {
            DefSize::Setbacks(held)
        };
        // row PF5145 (ruling D59): past its end, along the next link's edge, the section from
        // the spine's point starts on the next link's face on each side the two links do not
        // share, and reaches this link's own face across their seam: the foot's distance runs
        // over both ([`scx_surface::blend::RolledOff::on`]), so the two links' feet meet on
        // the seam at the one section they both reach
        let leads = if from_edge {
            held_past_end(body, e, [ta, tb], ran_on, reading.faces)?
        } else {
            [Vec::new(), Vec::new()]
        };
        let [mut l0, mut l1] = leads;
        // a side rolled over its whole length ([`crate::tangent_roll`]) has its section start
        // on the face rolled off as well, at every station; the leads past the ends come first
        // and stand where they hold
        if from_edge {
            for (slot, over) in [&mut l0, &mut l1].into_iter().zip(&rolled_off) {
                if let Some(over) = over {
                    slot.push(held_rolled_over(body, over, reading.p, budget, stop)?);
                }
            }
        }
        s0 = s0.led_by_all(l0);
        s1 = s1.led_by_all(l1);
        seed_blend = Blend::new(
            [s0.clone(), s1.clone()],
            spine.clone(),
            size.clone(),
            section,
        )
        .map_err(|cause| TraceError::Blend { cause })?;
    }
    // a spine end with no speed (row `PF1246`) is traced by its direction `D` only where its
    // curvature is proved finite there; where it is proved infinite the stations' planes fold
    // at the end, and where neither is proved the station there is undecided
    for t in [ta, tb] {
        if let Some(l) = seed_blend.lead_at(t).filter(|l| l.t0() == t) {
            match l.turn() {
                EndTurn::Finite => {}
                EndTurn::Infinite => return Err(TraceError::Folds { edge: e, t }),
                EndTurn::Undecided => {
                    return Err(TraceError::Station {
                        edge: e,
                        cause: StationError::Undecided { t, residual: None },
                    });
                }
            }
        }
    }
    // row PF7381: beside a swept wall, which can turn round a thin part's tip, the nearest
    // point to a setback off the edge can lie on the part's other side: the ball is grown from
    // the edge instead. Its feet start the first station only, which is solved as ever
    // perf: eight stations read without their proof, once an edge beside a swept wall
    let grown = if rolled == [false; 2] && join_near.is_none() {
        sheet_foot::first_feet(&seed_blend, tm, [reading.uv, seeds], tol)
    } else {
        None
    };
    if let Some(feet) = grown {
        seeds = feet;
    }
    let grown = grown.is_some();
    // row PF5703 (Brett's ruling D75): a chamfer held from the edge narrows only into an end of
    // its edge where the two faces turn tangent, read off the faces there before any trace
    let mut narrows = if matches!(size, DefSize::Chords(_)) {
        let within = tol / asked.scale().mm();
        [
            tangent_end(body, e, ta.min(tb), within, budget, stop)?,
            tangent_end(body, e, ta.max(tb), within, budget, stop)?,
        ]
    } else {
        [false; 2]
    };
    // only where its chord meets a face on the way there: a convex edge's lies inside the part, and
    // the chamfer comes to the end as wide as anywhere and is capped there (row PF1992)
    let mut turn_at = [None; 2];
    let mut kept = [false; 2];
    let probe =
        (seed_blend.clone().narrowing_to(narrows)).opening(tm, reading.into, reading.n, [ta, tb]);
    for (((into, start), kept), end) in (narrows.iter_mut().zip(&mut turn_at))
        .zip(&mut kept)
        .zip([ta.min(tb), ta.max(tb)])
    {
        if !*into {
            continue;
        }
        match probe.narrowing_into(tm, end, seeds, tol) {
            Some(Narrowing::From(t)) => *start = Some(t),
            Some(Narrowing::Never) => (*into, *kept) = (false, true),
            None => {}
        }
    }
    let opened = |b: Blend| {
        b.narrowing_to(narrows)
            .opening(tm, reading.into, reading.n, [ta, tb])
    };
    let mut seed_blend = opened(seed_blend);
    // row PF1992: the rails turn a corner where the chamfer starts to narrow, so the spans end
    // there as they do at a joint of the spine
    for (after, end) in [(false, ta.min(tb)), (true, ta.max(tb))] {
        let (own, other) = (usize::from(after), usize::from(!after));
        let turns = if narrows.get(own) == Some(&true) {
            turn_at.get(own).copied().flatten()
        } else if narrows.get(other) == Some(&true) {
            // an edge cut where its chamfer starts to narrow ([`crate::narrow_split`]): the corner
            // is at its other end, where the chord first touches a face
            let there = seed_blend.station_from(end, seeds).ok();
            there
                .and_then(|s| seed_blend.touched(end, s.uv(), tol))
                .map(|_| end)
        } else {
            None
        };
        if let Some(t) = turns {
            spine = spine.broken_at(t, after);
            seed_blend = opened(
                Blend::new(
                    [s0.clone(), s1.clone()],
                    spine.clone(),
                    size.clone(),
                    section,
                )
                .map_err(|cause| TraceError::Blend { cause })?,
            );
        }
    }
    // row PF6877: distances asked and stood for by one pair of offsets are the chamfer asked only
    // where the wedge is one all along. The longer run-on would build row PF6697's wrong body where
    // the shorter one refuses, so such a run keeps the shorter share unless the pair is proved
    // right over the box the longer one may use. Offsets asked as such, sizes held at every station and balls are right
    // wherever they run
    let mut proved = None;
    let short = match asked {
        _ if on.iter().all(Option::is_none)
            || matches!(size, DefSize::Setbacks(_) | DefSize::Chords(_)) =>
        {
            false
        }
        Size::Chamfer(crate::Chamfer::Offsets { .. }) => false,
        Size::Chamfer(_) => {
            let [r0, r1] = at.offsets;
            let measured = asked
                .held(e, reading.faces)
                .map_err(size_err)?
                .is_some_and(|held| {
                    let [d0, d1] = held.map(Length::mm);
                    (r1 - d0).abs() <= 0.5 * tol && (r0 - d1).abs() <= 0.5 * tol
                });
            // the box is the longer run's own, with room for the step whose predicted feet are
            // cut there and land past it: the march is held to it ([`Tracer::march`]). A
            // support run on past its face from the start is not cut at any box
            // ([`Tracer::past`]), so no box is proved for it
            let boxes = seed_blend.trace_domains(BOX_ROOM * crate::runout::REACH);
            let [a, b] = seed_blend.whole_supports().each_ref().map(Support::surface);
            proved = (measured
                && !reading.faces.iter().any(|f| past.contains(f))
                && crate::square_run::square_over([a, b], boxes, r0.max(r1), 0.5 * tol))
            .then(|| Proved {
                on: seed_blend.whole_supports().clone(),
                boxes,
            });
            true
        }
        _ => false,
    };
    let mut tracer = Tracer {
        sides: Sides {
            edge_unproved,
            followed,
            ..Sides::default()
        },
        inward: [Vec2::default(); 2],
        body,
        edge: e,
        faces: reading.faces,
        blend: seed_blend,
        edge_t: [ta, tb],
        tol,
        scale: asked.scale().mm(),
        entry: None,
        vanish: [None, None],
        past: reading.faces.map(|f| past.contains(&f)),
        far_edge: [None; 2],
        free_end: false,
        unrolled,
        swapped,
        ruled,
        continued,
        zeros: [None, None],
        runs_out: [false; 2],
        extension: on.map(|o| {
            if o.is_some() && !short {
                crate::runout::REACH
            } else {
                scx_surface::blend::SURFACE_EXTENSION
            }
        }),
        proved: on.map(|o| proved.as_ref().filter(|_| o.is_some())),
        settles: false,
        // a net with its period needs no unrolling, but its certified rails and net cost tens
        // of times the pin's (research 88, `PF717`), so the round is the pin's sampled one too
        // a rail on an earlier round's net crosses a knot line at each of its stations: the
        // round is the pin's sampled one (row `PF80`)
        sampled: if on_round {
            Some(Owed::TraceOnRound)
        } else {
            (unrolled
                .iter()
                .zip(&by_period)
                .any(|(u, p)| u.is_some() && !p)
                || reading.faces.iter().any(|&f| laps_cut(body, e, f)))
            .then_some(Owed::TraceAtSeam)
        },
        exits: None,
        exit_past_end: None,
        to_crossing: [0.0; 2],
        fold: None,
        rim: measured,
        on_meeting,
        proofs: rims.proofs(),
        grown: None,
        flat_past: [[None; 2]; 2],
        planned: None,
        creased: None,
    };

    // a closed form's spine: none on a joined spine (row `PF2406`)
    let single = spine.single();
    let speed = |t: f64| spine.jet::<1>(t, Approach::Above).d[0].length();
    // an open spine that turns back on itself (an arc past half a turn) is continued no
    // further than where its ends' tangent lines meet: past that it holds points twice. A
    // link joined at an end is not the whole spine: its joined end is no end of the chain's,
    // and the link's own ends' tangents say nothing of where the chain closes (row PF1906:
    // half of a wall's U-shaped edge, split at a seam, stopped a hair past its open end)
    let low = spine.jet::<1>(ta, Approach::Above);
    let high = spine.jet::<1>(tb, Approach::Below);
    let closing = if joins.iter().any(Option::is_some) {
        None
    } else {
        closing_extension((low.point, low.d[0]), (high.point, high.d[0]), 2.0 * d_hi)
    };
    // a spine with no speed at an end (row `PF1246`) is not run on past it: its pieces'
    // continuation turns back along itself there
    let still = |t: f64| tracer.blend.lead_at(t).is_some_and(|l| l.t0() == t);
    // a link that ends on the other link's section across a sharp side edge by the
    // first-order bound (row `PF1613`) runs on past its vertex as past an open end: that
    // section may stand past its end, and the pin solves that end's ball on the section's
    // plane on its supports, extended by the same reach (WR-609); the run is cut back where
    // its rails cross the plane (`Run::cut_at`)
    // row PF1992: a flat B-spline support of a chamfer held at its distances beside a curved wall is
    // carried on as far as the trace is sized for the crossing, as the plane it lies on is. A round
    // keeps the pin's half domain, on which its net and its corners are built, and so does a chamfer
    // between two flat walls: its feet are constant offsets, and carried on it runs past its corner
    // into an edge beyond
    let flat = |s: &Support| room::flat_net(s.surface());
    let carried = asked.held_law(section) && !tracer.blend.whole_supports().iter().all(flat);
    for (slot, crossing) in tracer.flat_past.iter_mut().zip(to_crossing) {
        if carried && crossing > 0.0 {
            let by = search_reach(reach, crossing);
            for (d, s) in slot.iter_mut().zip(tracer.blend.whole_supports()) {
                *d = room::flat_past(s.surface(), by, stop).map_err(|_| TraceError::Stopped)?;
            }
        }
    }
    // rounds alone: a chamfer's net is cut to another size than its analytic face's (row
    // `PF6008`), so past that bound it would build a body of the wrong size that is refused now
    if section == Section::Circle {
        tracer.to_crossing = to_crossing;
    }
    // row PF1992: feet held at their distances meet a side edge that leaves the end at a
    // shallow angle later than the reach ([`room::side_reach`])
    let held_feet = matches!(size, DefSize::Chords(_));
    let to_side = vertices.map(|v| if held_feet { to_side(v) } else { 0.0 });
    // that and the run on past a net's open end are extra search, farther than the trace's own
    // reach. The extra is capped at the turn an open arc leaves between its ends, half of it where
    // both ends are open: a turn on, the spine is itself again, and a rail that has not met its
    // side edge would meet it there on another turn (a side that leaves along the edge's tangent
    // asks for its whole length). It caps the extra alone: the trace's own reach stands, and is
    // not shown to stay within a turn
    let turn = crate::runout::open_turn(body, e, [None, None], [ta, tb]).map(|gap| {
        if joins.iter().any(Option::is_some) {
            gap
        } else {
            0.5 * gap
        }
    });
    let within_turn = |by: f64| turn.map_or(by, |turn| by.min(turn));
    let limit =
        |join: Option<VertexId>, across: bool, t: f64, dir: f64, [crossing, side]: [f64; 2]| {
            match join {
                Some(_) if !across => t,
                _ if still(t) => t,
                _ => {
                    let own = search_reach(reach, crossing) / speed(t);
                    let by = own.max(within_turn(side / speed(t)));
                    t + dir * closing.map_or(by, |c| c.min(by))
                }
            }
        };
    let [start_join, end_join] = joins;
    let mut lims = [
        limit(
            start_join,
            across[0],
            ta,
            -1.0,
            [to_crossing[0], to_side[0]],
        ),
        limit(end_join, across[1], tb, 1.0, [to_crossing[1], to_side[1]]),
    ];
    // row PF1992 (t2 1221zzQZ item 1): the same limits with no reach, for the run on past a
    // net's open end, where the supports' grown domains take the reach's place ([`room`])
    // with no closing extension, a bound the grown domains always meet first: a foot in its
    // grown domain lies within the body's box grown by half its diagonal or the reaches
    // ([`room::grown`]), and the spine within the reach of its feet
    let room_bound = body.bounding_box().map_or(f64::INFINITY, |b| {
        let diag = (b.max() - b.min()).length();
        1.5 * diag + 2.0 * reach.max(along)
    });
    let cap = |join: Option<VertexId>, across: bool, t: f64, dir: f64, lim: f64| match join {
        Some(_) if !across => t,
        _ if still(t) => t,
        _ => {
            let by =
                closing.unwrap_or_else(|| within_turn(room_bound / speed(t)).max((lim - t).abs()));
            t + dir * by
        }
    };
    let mut caps = [
        cap(start_join, across[0], ta, -1.0, lims[0]),
        cap(end_join, across[1], tb, 1.0, lims[1]),
    ];
    // run on past an open end (row `PT10b`), no further than an arc's closing extension,
    // or than the turn an open arc leaves where the runs at its two ends share it (row
    // `PF2593`, [`crate::runout::share_turn`])
    let shared = crate::runout::turn_shared(
        crate::runout::open_turn(body, e, joins, [ta, tb]),
        [ta, tb],
        on,
    );
    for (((l, c), o), (t, dir)) in lims
        .iter_mut()
        .zip(&mut caps)
        .zip(on)
        .zip([(ta, -1.0), (tb, 1.0)])
    {
        if let Some(o) = o {
            let most = t + dir * closing.filter(|_| !shared).unwrap_or(f64::INFINITY);
            *l = if (o - most) * dir > 0.0 { most } else { o };
            *c = *l;
        }
    }
    // a chamfer held up to a tangent end the crease runs on through is capped in the plane square to
    // the edge there; past it the wedge has turned over and holds no section. So is one whose crease
    // dies out in a smooth body, with no face to run on to. Where the crease ends
    // there instead (a loft's, on its end face) the chamfer runs on as at any other end
    for ((l, c), t) in lims.iter_mut().zip(&mut caps).zip([ta, tb]) {
        if kept.get(usize::from(t > tm)) == Some(&true) && turns_over(body, e, t, budget, stop)? {
            (*l, *c) = (t, t);
        }
    }
    // a law past an end is traced no farther than five extension factors of its interval
    // (the pin's `LoadInitialValues` reach for a variable round, `extend_trace_to_its_rails`)
    let law_past = 5.0 * room::SURFACE_EXTENSION * (tb - ta).abs();
    let law_cap = |t: f64, dir: f64, c: f64| {
        let most = t + dir * law_past;
        if (c - most) * dir > 0.0 { most } else { c }
    };
    let mut zeros = [None, None];
    if let Some(l) = &law {
        let ends = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?.ends();
        zeros = [(ta, ends[0]), (tb, ends[1])].map(|(t, v)| l.zero_at(t).then_some(v));
    }
    if let Some(l) = &law
        && zeros.iter().any(Option::is_some)
    {
        // the law runs to zero at an end: the march ends there, and the other end's limit is
        // held above half the law's least value from the first station to that end
        for ((((lim, c), (t, dir)), zero), join) in lims
            .iter_mut()
            .zip(&mut caps)
            .zip([(ta, -1.0), (tb, 1.0)])
            .zip(zeros)
            .zip(joins)
        {
            (*lim, *c) = match zero {
                Some(_) if join.is_some() => {
                    return Err(size_err(SizeError::LawNotPositive { edge: e, low: 0.0 }));
                }
                Some(_) => (t, t),
                None => {
                    let floor = 0.5 * law_low(l, e, [tm, t])?;
                    (
                        law_held(l, t, *lim, floor),
                        law_held(l, t, law_cap(t, dir, *c), floor),
                    )
                }
            };
        }
    } else if let Some(l) = &law {
        // past an open end the polynomial runs on and may fall to zero within the reach: each
        // limit is drawn in to where the law stays, certified, above half its least value
        // over the edge
        let low = law_low(l, e, [ta, tb])?;
        lims = [
            law_held(l, ta, lims[0], 0.5 * low),
            law_held(l, tb, lims[1], 0.5 * low),
        ];
        caps = [
            law_held(l, ta, law_cap(ta, -1.0, caps[0]), 0.5 * low),
            law_held(l, tb, law_cap(tb, 1.0, caps[1]), 0.5 * low),
        ];
    }
    // the trace's run past each end, as far as `lims` take it: how far the round, cut by an
    // end face, may take a face past the edge's vertex there (row `PF3272`, [`rest::rests`])
    let runs_to = lims.map(|t| spine.jet::<0>(t, Approach::Above).point);
    if law.is_none() {
        let rest = rest::rests(&tracer, asked, &reading, nears, rims, runs_to, budget, stop)?;
        if let Some(face) = rest.off.and_then(|k| reading.faces.get(k)) {
            return Err(TraceError::StartsOutside {
                edge: e,
                face: *face,
            });
        }
        tracer.inward = rest.inward;
    }
    // the joined end the run starts at, where it does ([`starts`])
    let from = [(ta, start_join), (tb, end_join)]
        .into_iter()
        .find_map(|(t, join)| join.filter(|_| first == Some(t)));
    // where a ball's TooTight refusal names its size, whichever site reads it (rows PF5595,
    // PF5624)
    let tight = TightZone {
        body,
        rims,
        edge: e,
        faces: reading.faces,
        lims,
        tm,
        from,
        joins,
        beside,
        seeds,
        supports: [&s0, &s1],
        spine: &spine,
        size: size.clone(),
        section,
        law: law.is_some(),
        names: R::JUDGES,
        tol,
    };
    // a continued rail is marched: the closed-form run ends its rails on the faces' edges
    // row PF1495: a still ball has no station of the edge's; decided, as the pin's closed form
    // decides its round before it probes a rail past a face
    if law.is_none()
        && tracer.past == [false; 2]
        && R::SOLVED
        && let Some(out) = R::still()
    {
        let ask = closed::Ask {
            body,
            rims,
            edge: e,
            faces: reading.faces,
            lims,
            tm,
            from,
            joins,
            beside,
            seeds,
            blend: &tracer.blend,
            tol,
        };
        if closed::still::stands(&ask, budget, stop)? {
            return Ok(out);
        }
        // so does any ask's centre on a face as wide as its offset there (a chamfer's as
        // wide as a corner round, its offset point on the round's axis at every station)
        if collapses_on_a_face(&tracer, seeds, at.offsets) {
            return Ok(out);
        }
    }
    // the ball judged along the edge before any run (row `PF1292`, the pin's
    // `ball_is_regular`, asked of every blend by `refuse_irregular_balls`); a chamfer held from
    // the edge has no ball (its offset point is the spine's, row PF5145), so none is judged
    if R::JUDGES && !matches!(tracer.blend.size(), DefSize::Chords(_)) {
        match ball_regular::irregular(&tracer, tm, seeds, budget, stop)? {
            None => {}
            Some(ball_regular::Irregular::NotEnclosed {
                face,
                offset,
                fits: works,
                bound,
            }) => {
                // (#2652, the pin's `refuse_irregular_balls`) the station judged may lie off
                // its plane, so its size bounds nothing alone: a face as wide as the ball along
                // part of the edge only names its least radius toward the ball there, which
                // caps it; the zone read at the radius that works takes the fit margin off
                // the size named where it is open there ([`TightZone::named`])
                let TightNamed { fits, limit } = tight.named(&tracer.blend, works, budget, stop)?;
                // the pin's open bound (`refuse_irregular_balls`' `fit_open_limit`): the
                // radius that works, unadjusted, else the face's least radius of curvature,
                // for one ball
                let below = bound.map(|b| if limit > 0.0 { limit } else { b });
                return Err(TraceError::TooTight {
                    edge: e,
                    face: {
                        let [f0, f1] = reading.faces;
                        if face == 1 { f1 } else { f0 }
                    },
                    offset,
                    fits,
                    below,
                    sampled: Some(Owed::BallNotEnclosed),
                });
            }
            // a ball that folds inside its round alone leaves a round that crosses itself along
            // one line, and is cut there (row `PF7108`, Sample's: the claim is
            // [`Owed::BallsCover`]'s); any other fold is no round. Prove refuses every fold
            Some(ball_regular::Irregular::Folds { radius, fits }) => {
                let over = [ta, tb];
                let cut = ball_crease::creases(tracer.proofs, &tracer.blend, over, budget, stop)?;
                let Some(mark) = cut else {
                    return Err(TraceError::BallFolds {
                        edge: e,
                        radius,
                        fits,
                    });
                };
                tracer.creased = Some(Creased { radius, fits, mark });
            }
        }
    }
    if law.is_none() && tracer.past == [false; 2] && !R::SOLVED {
        // a mitre seam of two cylinders of one radius (row `PF1862`): the closed-form run is
        // on the centre's ellipse, its rails exact ellipses ([`closed::mitre`]), decided up
        // front from the supports as the march's spine is below ([`centre::mitre`])
        let mitre_blend = if centred {
            None
        } else {
            single
                .and_then(|c| centre::mitre(c, tracer.blend.supports(), &size, at.offsets, tol))
                .map(|spine| Blend::new([s0.clone(), s1.clone()], spine, size.clone(), section))
                .transpose()
                .map_err(|cause| TraceError::Blend { cause })?
        };
        let ask = closed::Ask {
            body,
            rims,
            edge: e,
            faces: reading.faces,
            lims,
            tm,
            from,
            joins,
            beside,
            seeds,
            blend: mitre_blend.as_ref().unwrap_or(&tracer.blend),
            tol,
        };
        if let Some(m) = closed::run(&ask, |j, uv| tracer.point_side(j, uv), budget, stop)? {
            let mut closes = [None, None];
            if let Some((end, piece)) = m.close
                && let Some(slot) = closes.get_mut(end)
            {
                *slot = Some(piece);
            }
            return Ok(R::ran(Run {
                pieces: e.into(),
                faces: reading.faces,
                blend: m.blend,
                spans: Vec::new(),
                rails: m.rails,
                ends: m.ends,
                exact: m.exact,
                closed: Some(m.closed),
                joints: Vec::new(),
                closes,
                past: [false; 2],
                sampled: m.sampled,
                exits: None,
                exit_past_end: None,
                wedge_unkept: tracer.sides.unkept(&[]),
                met_along: [None; 2],
                fold: tracer.fold,
                rim: tracer.rim,
                on_meeting: tracer.on_meeting,
                proofs: tracer.proofs,
                lims: m.lims,
                room: None,
                held_at: None,
                tol,
                swapped: [None; 2],
                ruled: tracer.ruled,
                continued: tracer.continued,
                stalls: [None; 2],
                handed: [false; 2],
                rolls_on: [false; 2],
                chain_on: joins.map(|j| j.is_some()),
                retried: None,
                grown: false,
                join_cuts: [None; 2],
                feet: [None; 2],
                cones: [None; 2],
                radial: [false; 2],
                stations: Vec::new(),
                contacts: Vec::new(),
                folds: None,
                seam_crosses: [None; 2],
                valleys: Vec::new(),
                seam_station: None,
                sheet_exits: [[None, None], [None, None]],
                creased: tracer.creased,
            }));
        }
        // a ball as wide as a face by its definition that the closed form did not build
        // stands still on it: its contact there is a whole circle, so the march has no
        // station of the edge's; refused before the march, as the pin refuses it (row
        // `PF3263`; the pin's `ball_zone_state` is `Unclassified`, its trace `NoRoom`)
        if let Some(k) = collapsed_face(&tracer, seeds, at.offsets)
            && let Some(&face) = reading.faces.get(k)
        {
            return Err(TraceError::StandsStill { edge: e, face });
        }
    }
    // a march is not started at a join: chamfers that another way builds trace from there
    // as far as a station that is not proved (research 88, `PF901` group 14). Row PF1906:
    // but where [`started`] found no station off the join with both feet on their faces and
    // marched from none, a link split from the next at a seam of its faces (the two links on
    // the same two faces, running on smoothly) is marched from the join; there the edge
    // runs on unbroken, and the pin traces the chain as one from its end section. Row
    // PF101: so is one whose link across the join was traced on this link's own two faces,
    // joined there and running on smoothly ([`on_beside`]): the chain's run on those faces
    // goes on unbroken past the join, as at a split. Row PF4890: and one whose link across
    // shares one of its faces, the other two meeting smoothly there (a step's round run up
    // a bottom round, its foot on the step's wall only from the join)
    let beside_on = |v: VertexId| {
        joins
            .iter()
            .zip(on_beside)
            .any(|(j, on)| on && *j == Some(v))
    };
    if let Some(v) = from
        && !(from_join && (beside_on(v) || split_on_its_faces(body, e, v)?))
    {
        let [face, _] = reading.faces;
        return Err(TraceError::StartsOutside { edge: e, face });
    }
    if let Some(face) = seam_face
        && unrolled.iter().all(Option::is_none)
    {
        return Err(TraceError::AtSeam { edge: e, face });
    }
    // a march toward an end where the faces meet tangentially never reaches it: the rails'
    // system turns singular there, and the run closes on the vertex (Tracer::close)
    let mut vanish = vanishing(body, e, [ta, tb], joins, tol / tracer.scale, budget, stop)?;
    for slot in &mut vanish {
        // one the chamfer is held up to does not vanish
        *slot = slot.filter(|&(t, _)| kept.get(usize::from(t > tm)) != Some(&true));
    }
    let tracer = Tracer {
        vanish,
        zeros,
        runs_out: rims.to_ends(e),
        settles: rims.settles_stalls(),
        ..tracer
    };
    // The decision site SampledTrace's one fork (row PF3742): under the caller's
    // `Proofs::Sample` a run traced certified otherwise is the pin's sampled trace from its
    // first knot, its knots solved and its spans measured in `f64`; the mark rides on the
    // tracer (`Tracer::sampled`) to the run and the faces built from it (`Basis::Decided`).
    // A run already sampled for its own reason keeps that kind (asked before either arm runs),
    // but for one sampled at a seam with an end where its faces meet tangentially, which takes
    // this one (row PF6047, in `when` below). Every link of a
    // chain scx finishes by a certified step the sampled march does not feed keeps its kind
    // too ([`ChainSamples`], asked once per chain): on past a net's open end
    // ([`Tracer::past`]), whose net past
    // the chain's end is cut to decide that end (the lens of row PF997, proved, research 99
    // §3). A chain is decided whole: a sampled link's net joined to a certified one's fails
    // to close the chain's loop. The run's own ends are asked again (its piece of the edge,
    // row PF1703, may end short of the edge's). A link into a corner is traced sampled as
    // the pin's is (row PF3825): its corner is solved on the runs as traced. A link with an
    // end where its faces meet tangentially is sampled from it (row PF4468,
    // [`Tracer::start_at_tangent_end`]): the pin starts its trace at the tangent point and runs
    // away from it; with two such ends, from its end's (row PF5800). A run on a support ruled past
    // its face (row PF1955, [`Tracer::ruled`]) is sampled too, as the pin's trace on its
    // extended base is (row PF5130): the certified march meets a knot line of each support
    // at one station where a wall stands on a round's spring line, and crosses neither.
    // a stop or an exhausted budget met while the fork is asked is the run's own refusal
    let mut halted = None;
    let tracer = match rims.proofs().fork_decision_when(
        DecisionSite::SampledTrace,
        &mut (),
        tracer,
        |(), t| {
            // row PF6047: a run sampled only for its support's own seam (a NURBS image
            // unrolled there, `Owed::TraceAtSeam`) with an end where its faces meet
            // tangentially is the pin's sampled trace too: the pin starts every trace at its
            // tangent end (`c3_trace_start`), as only this one does
            // ([`Tracer::start_at_tangent_end`]); marched toward that end it ran out short of
            // it, and the corner there read as a turn
            // a closed edge's round traced whole past its faces has no open end to run past
            let at_home = t.past == [false; 2] || rims.is_whole_round();
            let eligible = t.sampled.is_none()
                || (t.sampled == Some(Owed::TraceAtSeam) && t.vanish != [None, None]);
            let Some(whole) = whole.filter(|_| eligible && at_home) else {
                return Ok(false);
            };
            let asked = whole.allows(budget).and_then(|all| {
                Ok(all
                    && samples_from_end(
                        body,
                        rims.asked_edges(),
                        section,
                        e,
                        t.vanish,
                        tol / t.scale,
                        budget,
                        stop,
                    )?)
            });
            Ok(asked.unwrap_or_else(|x| {
                halted = Some(x);
                false
            }))
        },
        |(), t| Ok::<_, Infallible>(t),
        |(), lic, t| sampled::tracer(lic, t),
    ) {
        Ok(d) => d.settle_with(|_| ()),
        Err(never) => match never {},
    };
    if let Some(x) = halted {
        return Err(x);
    }
    let tracer = Tracer {
        fold: fold_owed.then_some(Owed::BallsFold),
        ..tracer
    };
    // The decision site ExitSamples's one fork (row PF4301): under the caller's
    // `Proofs::Sample` the march reads where each rail leaves its face by samples of its feet
    // ([`Tracer::sampled_exit`]) in place of the certified search's proved sub-cells
    // ([`Tracer::first_exit`]), which on a small round halve every span to the floor; the
    // mark rides on the tracer to the run ([`Run::exits`]) and the faces built from it.
    let tracer = match rims.proofs().fork_decision(
        DecisionSite::ExitSamples,
        &mut (),
        tracer,
        |(), t| Ok::<_, Infallible>(t),
        |(), lic, t| sampled::exits(lic, t),
    ) {
        Ok(d) => d.settle_with(|_| ()),
        Err(never) => match never {},
    };
    // The decision site ExitPastEnd's one fork (row PF4311): under the caller's
    // `Proofs::Sample` a span past the edge's end whose end station is not proved is read as
    // holding no exit ([`Tracer::exit_tracked`]); under Prove and Defer it refuses the run as
    // before. The mark rides on the tracer to the run where the arm is taken
    // ([`Run::exit_past_end`]) and the faces built from it.
    let tracer = match rims.proofs().fork_decision(
        DecisionSite::ExitPastEnd,
        &mut (),
        tracer,
        |(), t| Ok::<_, Infallible>(t),
        |(), lic, t| sampled::exit_past_end(lic, t),
    ) {
        Ok(d) => d.settle_with(|_| ()),
        Err(never) => match never {},
    };
    // on the centre's conic (row `PF901` group 11, [`centre`]), each first foot is the centre's.
    // Between two cylinders of one radius meeting in an ellipse about where their axes meet
    // (a mitre seam, row `PF1862`), the run is on the centre's ellipse from the start, decided
    // from the supports: the pin traces a constant round on its supports' offsets, whose
    // meeting is that ellipse, and the edge's own planes need not hold any ball near the still
    // one ([`centre::mitre`])
    let mitred = if centred {
        None
    } else {
        single.and_then(|c| centre::mitre(c, tracer.blend.supports(), &size, at.offsets, tol))
    };
    // row PF7256: an edge that is a chain by itself (closed on itself or open at both ends) has no
    // neighbour to meet, so where its own planes fold over the centre's ellipse, or miss it, the
    // run is on that ellipse from the start, as the pin builds it
    // (`fillet_exact::rational::plane_section`)
    let conic = mitred.or_else(|| {
        let c = single?;
        let alone = law.is_none() && beside.iter().all(|b| b.is_none_or(|b| b == e));
        (centred || alone)
            .then(|| centre::conic(c, tracer.blend.supports(), &size, at.offsets))
            .flatten()
            .filter(|s| centred || centre::folds(c, s, [ta, tb]))
    });
    let centred = centred || conic.is_some();
    // row PF7615: the reach is read from the edge's own section at the middle, whose feet stand
    // about a setback off the edge. On the centre's ellipse they stand off by how far the centre
    // is carried along the wall as well (a flat 8 degrees off a shaft's axis, a ball of 4: 28.5),
    // so the first feet are looked for within the centre's distance and the ball's offset
    let reach = match &conic {
        Some(spine) => reach.max((spine.point(tm) - reading.p).length() + r_hi + tol),
        None => reach,
    };
    let (tracer, seeds) = match conic {
        Some(spine) => {
            let c = spine.point(tm);
            let mut feet = seeds;
            for (k, (s, slot)) in tracer.blend.supports().iter().zip(&mut feet).enumerate() {
                budget.charge(1)?;
                if let Ok(f) = s.surface().invert(c, Some(*slot), None, budget, stop) {
                    *slot = tracer.on_turn(k, f.foot().at, *slot);
                }
            }
            let blend = Blend::new([s0.clone(), s1.clone()], spine, size.clone(), section)
                .map_err(|cause| TraceError::Blend { cause })?
                .narrowing_to(narrows);
            (Tracer { blend, ..tracer }, feet)
        }
        None => (tracer, seeds),
    };
    // the march along the edge's own spine, or along a spine through the ball's centres
    // (round a ring, or from end to end of an open link: the pin traces along the centre
    // curve, PF1029) where the route is decided so up front below; row PF1724 took out
    // BL44's second march after a fold or stall (RD68): where the edge's planes may fold,
    // the centre curve's run is taken from the start ([`planes_may_fold`])
    let ring = beside.iter().all(|b| *b == Some(e));
    // `caps` the limits past each end with no reach ([`room::Room::caps`]): the edge's own on
    // its spine; a run along the centre curve keeps its limits there (its spine is not the
    // edge's)
    let marched_with = |tracer: &Tracer<'_>,
                        from: f64,
                        first: Station,
                        [lims, caps]: [[f64; 2]; 2],
                        budget: &mut Budget| {
        // row PF1992: a rail along its face's far edge is on the face, decided once
        let along_far;
        let held = matches!(tracer.blend.size(), DefSize::Chords(_));
        let tracer = if held && joins.iter().all(Option::is_some) {
            let asked = rims.asked_edges();
            along_far = Tracer {
                blend: tracer.blend.clone(),
                far_edge: along_far_edge(tracer, &first, [ta, tb], asked, budget, stop)?,
                sides: tracer.sides.clone(),
                ..*tracer
            };
            &along_far
        } else {
            tracer
        };
        let got = march_run::<R>(
            tracer,
            &reading,
            from,
            first,
            seeds,
            [lims, [reach, along], caps],
            (joins, plain),
            size.clone(),
            section,
            budget,
            stop,
        );
        tight.name(got, budget, stop)
    };
    let marched_from =
        |tracer: &Tracer<'_>, from: f64, first: Station, lims: [f64; 2], budget: &mut Budget| {
            marched_with(tracer, from, first, [lims, caps], budget)
        };
    let marched = |tracer: &Tracer<'_>, first: Station, lims: [f64; 2], budget: &mut Budget| {
        marched_from(tracer, tm, first, lims, budget)
    };
    let first_at = |tracer: &Tracer<'_>, budget: &mut Budget| {
        let got = first_station(tracer, &reading, tm, seeds, own_nears, &size, budget, stop);
        tight.name(got, budget, stop)
    };
    // the run on the centre curve's spine; `None` where no such spine is built. Started on it
    // (`lims` none, row `PF1087`), the spine is the centre curve marched on past each open end
    // by the reach, and the run goes as far as it does
    // by the reach, or as far as a run past an open end was asked to run on (row `PT10b`,
    // `lims`): a run-out rail on the centre curve may cross its support's edge farther out
    // than the fit's continuation did
    //
    // At a join where the link across may roll onto this link's face over the seam at the
    // joint ([`rolls_onto`], rows `PF1017`, `PF1212`), the centre curve is marched on past
    // the join by the reach too, the run still ending where it is asked to: the section of
    // this link's spine that holds the other's ball at its crossing may lie past the join
    // ([`closed::still::held`]), and the run is then traced again to it, one section both
    // links reach, as the pin's Join extends the next link's face back to the rolled rail's
    // ball. Without it a fitted spline's spine ends at the join, holds no such section, and
    // the plan builds the roll-on's piece as a face of its own on this link's supports.
    // perf: the extension marches the centre curve up to the reach further at such joins
    // only (one more fit's worth of centres; PF1212).
    let past = [
        (start_join, ta, lims[0], rolls[0]),
        (end_join, tb, lims[1], rolls[1]),
    ]
    .map(|(j, t, l, rolls)| {
        if j.is_none() || rolls {
            reach.max((l - t).abs() * speed(t))
        } else {
            0.0
        }
    });
    let asked_lims = lims;
    // row PF2362: a link with a radial end runs on the centre curve, and its other end, where
    // joined and not rolled onto, keeps the plane square to the edge there (the one the link
    // across ends on): given to the centre spine as that end's plane, which it then reaches
    // along that plane's normal ([`open_centre_spine`])
    let radial_end = sections.iter().any(Option::is_some);
    let planes = if radial_end {
        let own = |t: f64, side: Approach| {
            let jet = curve.jet::<1>(t, side);
            (jet.point, jet.d[0])
        };
        [
            (sections[0], start_join, rolls[0], ta, Approach::Above),
            (sections[1], end_join, rolls[1], tb, Approach::Below),
        ]
        .map(|(plane, j, rolls, t, side)| {
            plane.or_else(|| (j.is_some() && !rolls).then(|| own(t, side)))
        })
    } else {
        sections
    };
    let on_centre = |lims: Option<[f64; 2]>,
                     from: Option<(f64, [Point2; 2])>,
                     budget: &mut Budget|
     -> Option<Result<R::Out, TraceError>> {
        // row PF2076 (route (a), ruled 12-08): an open link's end whose normal plane is
        // proved to hold no centre starts or ends on the centre curve at its seam ball, as
        // the pin traces the offsets' meeting inside the support faces (decided up front:
        // an end not proved keeps the edge's plane, [`seam_ball`])
        let found = if ring {
            [None, None]
        } else {
            match seam_ball::ends(
                body,
                e,
                curve,
                [ta, tb],
                tracer.blend.supports(),
                reading.faces,
                at.offsets,
                tracer.scale,
                tracer.bounds_cylinder_pair(),
                budget,
                stop,
            ) {
                Ok(s) => s,
                Err(err) => return Some(Err(err)),
            }
        };
        let seams = found.map(|f| f.map(|(c, t, _)| (c, t)));
        let crosses = found.map(|f| f.map(|(_, _, x)| x));
        let seamed = seams.iter().any(Option::is_some);
        // the run ends at a seam ball: the centre curve past it is the face's beyond the seam,
        // where the run does not go (the pin's trace leaves its support's domain there)
        let mut past = past;
        for (p, seam) in past.iter_mut().zip(&seams) {
            if seam.is_some() {
                *p = 0.0;
            }
        }
        // a radial end section (row PF2362) wins over a seam ball at the same end
        let ([pa, pb], [sa, sb]) = (planes, seams);
        let seam_planes = [pa.or(sa), pb.or(sb)];
        let centres = centre_spine(
            curve,
            [ta, tb],
            ring,
            tracer.blend.supports(),
            reading.uv,
            at.offsets,
            // a link joined at both ends runs over its limits on a spine not run on, but past
            // a turned joint the link across's rail is proved to cross onto its face from, as
            // past a rolled join (row PF3165, [`LinkAsk::crossed`])
            (lims.is_none() || crossed.iter().any(|c| *c)).then_some(past),
            seam_planes,
            seamed,
            e,
            tol,
            budget,
            stop,
        );
        // an end whose ball is not decided refuses there; a centre not found is no spine. A
        // spent budget or a stop is neither
        let centres = match centres {
            Ok(centres) => centres,
            Err(err) => {
                if stop.is_set() {
                    return Some(Err(TraceError::Stopped));
                }
                if let Err(spent) = budget.charge(1) {
                    return Some(Err(spent.into()));
                }
                return matches!(err, TraceError::EndBall { .. }).then_some(Err(err));
            }
        };
        let grown_end = centres.grown;
        let mut lims = lims.unwrap_or(centres.lims);
        // the spine runs on past a rolled-onto join; the run ends where it was asked to. Row
        // PF5581: so at every join of a link with an open end too (its spine's own limits
        // taken otherwise): the section there that holds the next link's ball
        // ([`closed::still::held`], read on this spine) is where the run ends, as on the
        // edge's march; a join left where it was is the edge's end, the spine's limit there
        for ((l, asked), j) in lims.iter_mut().zip(asked_lims).zip(joins) {
            if j.is_some() {
                *l = asked;
            }
        }
        // row PF2362: an end of a radial run moved to hold the ball of the link across
        // (`trace_links`) ends there
        for (l, o) in lims.iter_mut().zip(on) {
            if let Some(o) = o.filter(|_| radial_end) {
                *l = o;
            }
        }
        // a run on the centre curve solves its middle station from the feet of the spine's
        // own middle centre (row PF2076 between seam balls; row PF2842 every such run): the
        // edge's feet there are a ball's width off a centre curve that can be far narrower
        // than the ball, and where the edge's middle lies near a knife tip the centres in its
        // plane are farther off still (the knife-tip loop with the sphere's seam at 90 or 270
        // degrees: its long link's middle plane holds a centre 23 mm off the edge at r 3,
        // past both the chain's seeds and the link's own), decided up front from the spine
        let mut spine_seeds = seeds;
        let c = centres.spine.point(tm);
        for (k, (s, slot)) in (tracer.blend.supports().iter())
            .zip(&mut spine_seeds)
            .enumerate()
        {
            // row PF7381: the feet of a ball grown from the edge stand; the nearest points can
            // lie on the other side of a thin part's tip
            if grown {
                break;
            }
            if let Err(err) = budget.charge(1) {
                return Some(Err(err.into()));
            }
            if let Ok(f) = s.surface().invert(c, Some(*slot), None, budget, stop) {
                *slot = tracer.on_turn(k, f.foot().at, *slot);
            }
        }
        let blend = Blend::new(
            [s0.clone(), s1.clone()],
            centres.spine,
            size.clone(),
            section,
        )
        .ok()?;
        let on = Tracer {
            blend,
            sides: tracer.sides.clone(),
            ..tracer
        };
        let first_at = |on: &Tracer<'_>, budget: &mut Budget| {
            let got = first_station(on, &reading, tm, spine_seeds, None, &size, budget, stop);
            tight.name(got, budget, stop)
        };
        // the middle station on the spine with a foot off its face: from an end's section
        // instead, where there is one (as below)
        let from = match from {
            None => match first_at(&on, budget) {
                Ok(first) => match rolls_across(&on, &reading, &first, reach, budget, stop) {
                    Ok(false) => {
                        return Some(
                            marched_with(&on, tm, first, [lims, lims], budget)
                                .map(|o| R::on_grown(R::seamed(o, crosses), grown_end)),
                        );
                    }
                    Ok(true) => {
                        match end_on_faces(&tracer, &reading, [ta, tb], joins, reach, budget, stop)
                        {
                            Ok(Some(from)) => Some(from),
                            Ok(None) => {
                                return Some(
                                    marched_with(&on, tm, first, [lims, lims], budget)
                                        .map(|o| R::on_grown(R::seamed(o, crosses), grown_end)),
                                );
                            }
                            Err(err) => return Some(Err(err)),
                        }
                    }
                    Err(err) => return Some(Err(err)),
                },
                Err(err) => return Some(Err(err)),
            },
            from => from,
        };
        // from an end's section ([`end_on_faces`]), which is the spine's there: the spine
        // starts at the centre in the edge's plane at that end
        let (t, first) = match from {
            Some((t, uv)) => {
                if let Err(err) = budget.charge(1) {
                    return Some(Err(err.into()));
                }
                match on.blend.station_from(t, uv) {
                    Ok(first) => (t, first),
                    Err(cause) => return Some(Err(TraceError::Station { edge: e, cause })),
                }
            }
            None => match first_at(&on, budget) {
                Ok(first) => (tm, first),
                Err(err) => return Some(Err(err)),
            },
        };
        // the run's seam-ball ends are its rails' crossings there (row PF2076)
        Some(
            marched_with(&on, t, first, [lims, lims], budget)
                .map(|o| R::on_grown(R::seamed(o, crosses), grown_end)),
        )
    };
    // row `PF1087` (c): the march starts at a station proved to have a section. Where the
    // edge's middle plane holds none (its planes fold over the link: the balls lie only in
    // planes nearer its ends, as on fuzz body b27's edge 28 below the past-an-end cutoff),
    // the whole run is the centre curve's from the start, whose middle station is proved on
    // it: the pin traces the centre curve from its end sections. A start off the middle
    // (row `PT15e`), a conic centre, and the first-station reads ([`FirstStation`],
    // [`AtFirst`], the edge's own middle section) keep the edge's planes. Such a run ends at
    // the link's ends: past them the spine is its fit's continuation, not the centre curve,
    // and its planes may fold before a knot shows it (b27's r 1.9 crept to [`MAX_SPANS`] past
    // both ends, 37 s), where the pin runs its extension on the centre curve itself.
    // Row PF5708: a chamfer held from the edge has no ball and so no centre curve. Its lengths
    // are measured from the spine's point, which must be the edge's own, so it never starts
    // there ([`centre::conic`] and [`centre::mitre`] take constant offsets only).
    let centre_start = first.is_none()
        && !centred
        && !R::SOLVED
        && R::first_on().is_none()
        && !matches!(size, DefSize::Chords(_));
    let fit_open_end = matches!(curve, Curve::Nurbs(_))
        // a length a turn left of a proof does not say the curve is a fit (row PF8011)
        && body.edge(e).is_some_and(|x| {
            x.accuracy()
                .is_some_and(|r| r.tells(body.resolution().zone()))
        })
        && law.is_none()
        && joins
            .iter()
            .zip(&tracer.vanish)
            .any(|(j, v)| j.is_none() && v.is_none());
    let mut fold_unproved = false;
    // the fold decision taken below, kept on the run ([`Run::folds`], row PF3165)
    let mut decided = None;
    // the section read without its proof ([`SectionAt`]): [`AtFirst`]'s route, whose first
    // station goes on to `march_run`'s reads before it is told against the faces
    let unproved = R::UNPROVED.then(|| {
        let near = first_near(&tracer, &reading, tm, seeds, own_nears, &size, budget, stop);
        let near = tight.name(near, budget, stop)?;
        let read = first_reads(&tracer, &reading, tm, &near, budget, stop);
        tight.name(read, budget, stop)?;
        R::solved_near(reading.faces, near, &tracer.blend).ok_or(TraceError::Station {
            edge: e,
            cause: StationError::Undecided {
                t: tm,
                residual: None,
            },
        })
    });
    let traced = match unproved {
        Some(read) => read,
        None => match first_at(&tracer, budget) {
            // row PF2362: an end on a radial section (decided for its joint's pair before
            // tracing, [`radial::joint_sections`]) is a centre spine's end, so the run is the
            // centre curve's, decided up front; where that spine is not built the link refuses,
            // with no edge-plane march after it (its pair's other link ends on the same plane)
            _ if centre_start && radial_end => {
                on_centre(None, None, budget).unwrap_or(Err(TraceError::Folds { edge: e, t: ta }))
            }
            // the middle's foot is off its face while an end's section has both feet on
            // theirs: the ball rolls across within the link, and the pin traces the centre
            // curve from that end (`c3_trace_start`) and swaps the support where a rail
            // crosses a smooth seam (the roll-on pieces); where no centre spine is built the
            // link is off its face from the start, as before
            Ok(at_first)
                if centre_start
                    && rolls_across(&tracer, &reading, &at_first, reach, budget, stop)?
                    && let Some(from) =
                        end_on_faces(&tracer, &reading, [ta, tb], joins, reach, budget, stop)? =>
            {
                // row PF1171: between two planes along a straight edge the centre curve is the
                // edge's line moved, so the edge's own spine has the same normal planes and
                // stations; on it the run is the exact cylinder, its face no net
                if centre_is_edge_line(curve, tracer.blend.supports()) {
                    let (t, uv) = from;
                    budget.charge(1)?;
                    let first = tracer
                        .blend
                        .station_from(t, uv)
                        .map_err(|cause| TraceError::Station { edge: e, cause })?;
                    marched_from(&tracer, t, first, lims, budget)
                } else {
                    match on_centre(None, Some(from), budget) {
                        Some(r) => r,
                        None => marched(&tracer, at_first, lims, budget),
                    }
                }
            }
            // row `PF1144` (coordinator ruling (a)): past an open end of a link whose curve is a
            // fitted spline (one with a recorded accuracy: an exact spline, as an extruded
            // profile's, runs on as the faces do), the spine is the centre curve marched on by the reach, decided up
            // front: the fit's own continuation past its end is geometry nobody asked for and
            // drifts off the faces (the box cut by a torus: the y|torus edge's last span bends
            // off its plane within the reach and the rail past it has no series), while the
            // centre curve on the faces themselves is their true meeting continued, as the pin
            // runs its extension on the centre curve itself. Where no such spine is built, or
            // its run fails, the edge's own march as below.
            Ok(at_first) if centre_start && fit_open_end => match on_centre(None, None, budget) {
                Some(Ok(r)) => Ok(r),
                Some(Err(TraceError::Exhausted(x))) => Err(TraceError::Exhausted(x)),
                Some(Err(TraceError::Stopped)) => Err(TraceError::Stopped),
                // which ball the link ends on is not decided (row PF7410): the edge's own march
                // would not decide it
                Some(Err(err @ TraceError::EndBall { .. })) => Err(err),
                // no centre spine built: the edge's own march, decided by what was built
                None => marched(&tracer, at_first, lims, budget),
                // Retry, declared (row PF1616; scx's own, [`Owed::ScxRetry`]): the centre
                // route's run refused, and the edge's own march runs instead; a run it builds
                // owes the retry
                Some(Err(_)) => {
                    marched(&tracer, at_first, lims, budget).map(|r| R::owing(r, Owed::ScxRetry))
                }
            },
            // row PF1724: where the edge's own planes may fold over the link (their family turns
            // back on the centre's path where the edge's curvature times the centre's height
            // toward it passes 1, [`planes_may_fold`]), the run is the centre curve's from the
            // start, decided
            // up front: the pin traces a constant-radius round on the supports' offsets, whose
            // meeting is the centre curve (fillet_solver `surfaces.rs`, the rails' offset
            // surfaces), so its route is this one; the spine is the one a run started on the
            // centre curve takes (`lims` none, row `PF1087`), marched on past each open end by the
            // reach. Where no centre spine is built, the edge's own march as below.
            Ok(at_first)
                if centre_start && {
                    // a link traced again to moved ends keeps its first trace's route (row
                    // PF3165): its moved ends are parameters of that run's spine. Retraced with
                    // an end moved in, the decision over the new run can differ (hell.sc F20's
                    // link 124: proved to hold over its first run, unsolved at the far end on
                    // the retrace), and a parameter of the edge's spine read on the centre's
                    // is another section
                    let (folds, owed) = match route {
                        Some(r) => r,
                        // row PF3857: an edge of one curvature never folds, decided as for a
                        // line or a circle ([`of_one_curvature`])
                        None if of_one_curvature(curve, budget, stop) => (false, false),
                        None => planes_may_fold(
                            curve,
                            moving(&tracer.blend, lims, tol),
                            centre_distances(
                                &tracer,
                                &reading,
                                curve,
                                &at_first,
                                [ta.max(lims[0]), tb.min(lims[1])],
                                budget,
                                stop,
                            )?,
                            ([ta, tb], at_first.t()),
                            |t, budget| centre_at(&tracer, &reading, [ta, tb], t, budget, stop),
                            centre_over_piece(&tracer.blend, &at_first),
                            // row PF4468: a sampled link with a vanishing end keeps the proved
                            // pieces, as before it was sampled (main traced it certified): the
                            // probes alone take the edge's own route on the peg's concave round
                            // (report-peg-concave-round-then-front-round-r2, edge 1), where the
                            // pieces find its branch ends and take the centre curve's, and the
                            // round's joint then differs from the pin's (11/26/16 for 10/23/14)
                            // perf: the pieces' tests, about 2.0G of the peg r2 case's 2.87G
                            // op-only instructions under Sample (0.86G with the probes alone);
                            // main's certified trace 9.71G, the pin 2.17G
                            !tracer.knots_by_newton() || tracer.vanish != [None, None],
                            crossings.map(|c| (c, e)),
                            tol,
                            budget,
                            stop,
                        )?,
                    };
                    fold_unproved = owed;
                    decided = Some((folds, owed));
                    folds
                } =>
            {
                // past an open end the centre curve itself runs on, by the reach; a link joined
                // at both ends runs over its own limits on it, as far as the edge's march would
                // (the knife-tip loop of `knife_tip_loop.rs`: run on its spine's own limits, a
                // face of the loop's round comes out with an internal pole)
                let open = joins.iter().any(Option::is_none);
                match on_centre((!open).then_some(lims), None, budget) {
                    Some(r) => r,
                    None => marched(&tracer, at_first, lims, budget),
                }
            }
            // row PF2590 (c): an edge march the fold decision chose without its proof owes it
            Ok(at_first) if fold_unproved => {
                marched(&tracer, at_first, lims, budget).map(|r| R::owing(r, Owed::FoldUnproved))
            }
            Ok(at_first) => marched(&tracer, at_first, lims, budget),
            Err(none @ TraceError::Station { .. }) if centre_start => {
                on_centre(None, None, budget).unwrap_or(Err(none))
            }
            Err(err) => Err(err),
        },
    };
    let traced = match decided {
        Some(d) => traced.map(|out| R::routed(out, d)),
        None => traced,
    };
    // a foot off its face at the first station may lie on a smooth neighbour of that face
    // the whole length of the link (row BL16u, [`neighbour`]); a rail on its support
    // continued ([`trace_past`]) is never swapped, the other may be (row BL63)
    let slots: &[usize] = match &traced {
        Err(TraceError::StartsOutside { face, .. }) if reading.faces.first() == Some(face) => &[0],
        Err(TraceError::StartsOutside { .. }) => &[1],
        Err(TraceError::Station { .. } | TraceError::EndBall { .. }) => &[0, 1],
        _ => &[],
    };
    let on_face = |k: usize| tracer.past.get(k) == Some(&false);
    // (a held chamfer at constant offsets is held on the neighbour as any other is, `held_asked`)
    let measured = curved.is_some() && held_asked.is_none();
    if !neighbours || !slots.iter().any(|&k| on_face(k)) || measured || law.is_some() {
        return traced;
    }
    // row PF5771: the swap is for a ball that never touches the face. A chain's link whose
    // ball touches its own two faces at a station [`started`] tries (off its joins, [`starts`])
    // is not swapped at its middle: the middle's answer goes back to `started`, which starts
    // the link at the first such station ([`started`]'s own-face pass), not swapped at an
    // earlier one. Gated as `started` reads that answer ([`probes_own_start`], t2 1218zzFY)
    // row PF1992 (rebase onto PF5771): the own-face start reads whether a ball touches the
    // link's own faces at an interior station; a held chamfer's run off its face is led from
    // the edge over its own face onto the neighbour ([`neighbour::on_neighbour`], row PF5695 A),
    // which reads the stations whose feet stay on the own face too. Probed under the held law,
    // chain_beside_a_window's round link started on its own faces mid-edge and the chain's
    // groove link ran out (Unrolled NotLine on its slope link)
    if held_asked.is_none()
        && probes_own_start(&traced, first, own_past, joins, |f| {
            split_at_join(body, f, joins)
        })
    {
        let (_, [ta, tb]) = curve_of(body, e)?;
        for t in starts([ta, tb], joins, neighbours) {
            if t == ta || t == tb {
                continue;
            }
            let on_own = run::<FirstStation>(
                body,
                rims,
                e,
                m,
                Some(t),
                false,
                joins,
                beside,
                asked,
                section,
                tol,
                own_past,
                false,
                centred,
                rolls,
                on,
                across,
                plain,
                spined,
                on_beside,
                sections,
                route,
                crossed,
                whole,
                crossings,
                budget,
                stop,
            );
            match on_own {
                Ok(()) => return traced,
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                Err(_) => {}
            }
        }
    }
    let start = neighbour::Start {
        reading: &reading,
        tm,
        seeds,
        near: nears,
        lims,
        caps,
        reach,
        along,
        joins,
        size,
        held: held_asked.map(DefSize::Chords),
        section,
    };
    for &k in slots.iter().filter(|&&k| on_face(k)) {
        if let Some(run) = neighbour::on_neighbour(&tracer, &start, k, budget, stop)? {
            return Ok(R::ran(run));
        }
    }
    traced
}

/// Row `PF1724`: the run `[a, b]` the fold decision reads, an end with no speed (row
/// `PF1246`, a [`Lead`](scx_surface::blend::Lead) whose curvature there is finite, else the
/// trace has refused `Folds` already) held in by `δ = sqrt(2 tol / |D(t0)|)`. There
/// `C' = |t - t0| D`, so the edge moves `|D| δ² / 2 = tol` from its end over `δ`: within the
/// kernel's tolerance of one point, where the stations' planes turn by no more than the
/// curvature times `tol`. The curvature `|C' x C''| / |C'|^3` is `0 / 0` at such an end: read
/// up to it, its enclosure is unbounded on every piece that touches the end and the zero
/// search halves toward it down to the subnormal floats (minutes, the zero-speed arc of
/// `zero_speed_spine.rs`); held in by `δ` it is bounded within a few halvings. An end that
/// runs on past the edge, or has speed, is read to `[a, b]` itself; an edge all within `tol`
/// of its ends reads no run.
fn moving(blend: &Blend, [a, b]: [f64; 2], tol: f64) -> ([f64; 2], bool) {
    let held = |t: f64, inward: f64| match blend.lead_at(t).filter(|l| l.t0() == t) {
        Some(l) => {
            let d = (l.jet::<0>(t).point - Point3::ORIGIN).length();
            if d > 0.0 {
                t + inward * (2.0 * tol / d).sqrt()
            } else {
                t
            }
        }
        None => t,
    };
    let (lo, hi) = (held(a, 1.0), held(b, -1.0));
    if lo < hi {
        ([lo, hi], hi < b)
    } else {
        ([a, a], false)
    }
}

/// Row `PF5581`: whether the edge's curve turns a corner within the run `over` that moves
/// the stations' feet by more than `tol`: an inner knot of a spline held at least its degree
/// times (a polyline's every vertex) where the tangents either side stand at an angle `θ`
/// with `far sin θ > tol`. There the stations' planes either side tilt by `θ` about the edge,
/// so the ball's centre `far` from it, and its feet, stand that far apart: the rails jump at
/// the knot. The certified march refuses such a knot (`RailError::SpineKink`, the rails'
/// jump over the tolerance); the sampled one joined both sides' spans across the jump, the
/// one-sided derivative below the knot reading it as a speed of hundreds, and its rails
/// and surface folded back there (`hex_nut`'s corner round: the seam between two r1 rounds a
/// polyline turning 1.2e-3 to 1.8e-3 at each vertex, the centre 0.8 off, teeth of 2e-3 at
/// four vertices). The centre curve meets no such knot: its own planes are the ball path's,
/// whatever the edge's vertices (the pin marches every constant-radius round on it,
/// `fillet_solver` `surfaces.rs`). A route choice, decided from the geometry up front.
fn turns_corners(curve: &Curve, over: Extent1d, far: f64, tol: f64) -> bool {
    let Curve::Nurbs(n) = curve else {
        return false;
    };
    let kv = n.knot_vector();
    let mut last = f64::NAN;
    kv.knots().iter().copied().any(|k| {
        let fresh = k != last;
        last = k;
        fresh && over.min() < k && k < over.max() && kv.multiplicity(k) >= kv.degree() && {
            let lo = curve.jet::<1>(k, Approach::Below).d[0];
            let hi = curve.jet::<1>(k, Approach::Above).d[0];
            far * lo.cross(hi).length() > tol * lo.length() * hi.length()
        }
    })
}

/// Row `PF3857`: whether the edge is of one curvature all along, so that its planes never fold
/// ([`planes_may_fold`]): a line, a circle, or a rational spline that is exactly a circle
/// ([`scx_surface::spline_circle`], the recognition the STEP reader and the swept surfaces
/// take: its whole spline proved on the circle from its control points and weights, not at
/// samples). A quarter circle stored as a rational quadratic (`pt-93fc`'s edge 3) is the
/// circle it is; read as a free-form spline, its fold search refines the curvature of a
/// curve whose curvature does not change. A spline it does not prove a circle (out of
/// budget included) is decided as before this row. A route choice, as the rest: the run is
/// certified by its own march.
fn of_one_curvature(curve: &Curve, budget: &mut Budget, stop: &Stop) -> bool {
    match curve {
        Curve::Line(_) | Curve::Circle(_) => true,
        Curve::Nurbs(n) => scx_surface::spline_circle(n, budget, stop).is_some(),
        _ => false,
    }
}

/// Row `PF1724`: the least and greatest distance from the edge to the ball's centre over the
/// link, read at the middle station `at_first` and at the link's ends `ends` (each solved
/// from the edge's own point there, [`centre_at`]; an end with no section there is not
/// read). Between two curved supports the distance changes along the edge (`r / sin(θ/2)`
/// for a dihedral angle `θ`): read at the middle alone it misses the planes' fold near an end
/// (the replay case `ladder_021_round_runs_on_into_the_earlier_round`, edge 19: 2.42 at the
/// middle, 3.12 at the start, folding at t = 0.584 where the curvature is 0.32). Only a route
/// choice reads it ([`planes_may_fold`]); a line's or a circle's planes never fold, so
/// neither is read.
#[allow(clippy::too_many_arguments)]
fn centre_distances(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    curve: &Curve,
    at_first: &Station,
    ends: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[f64; 2], TraceError> {
    let d = (at_first.centre() - curve.point(at_first.t())).length();
    let mut range = [d, d];
    if matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
        return Ok(range);
    }
    for t in ends {
        // an end with no section (a ball wider than a face there, or a solve that does not
        // settle) is not read: the middle's and the other end's distances decide, as the
        // middle's alone did before
        if let Some(x) = centre_at(tracer, reading, ends, t, budget, stop)? {
            let d = (x - curve.point(t)).length();
            range = [range[0].min(d), range[1].max(d)];
        }
    }
    Ok(range)
}

/// Row `PF1724`: the ball's centre in the edge's plane at `t` (on the run, past the link
/// `[ta, tb]` too), solved from the edge's own point at `t` held to the link, as
/// [`end_on_faces`] solves an end's section; `None` where that point lies between other
/// faces or the section does not settle. Not from the middle station's feet: far along the
/// edge (round the closed edge 1 of fillets case
/// `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1`) that seed settles on another section,
/// its centre 21 from the edge for a ball of radius about 1.
fn centre_at(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    [ta, tb]: [f64; 2],
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, TraceError> {
    let here = read(tracer.body, tracer.edge, t.clamp(ta, tb), budget, stop)?;
    if here.faces != reading.faces {
        return Ok(None);
    }
    budget.charge(1)?;
    Ok(tracer
        .blend
        .station_from(t, here.uv)
        .ok()
        .map(|st| st.centre()))
}

/// Row `PF2590` (c): [`planes_may_fold`]'s centre over a piece of `t`, enclosed by
/// [`Blend::centre_over`] on the branch of stations from `first` (the middle station): each
/// piece is seeded from the station already solved at its end nearer the middle, and its far
/// end's and middle's stations are solved from it (and kept, to seed the next piece). `None`
/// where a station is not found or the box is not proved.
fn centre_over_piece<'b>(
    blend: &'b Blend,
    first: &Station,
) -> impl FnMut([f64; 2], f64, &mut Budget) -> Result<Option<Vec3<Ivl>>, TraceError> + 'b {
    let mut solved = vec![*first];
    let mut previous: Option<(u64, usize)> = None;
    move |[lo, hi], from, budget| {
        let Some(near) = solved.iter().find(|s| s.t() == from).copied() else {
            return Ok(None);
        };
        let far = if from == lo { hi } else { lo };
        budget.charge(2)?;
        let Ok(mid) = blend.station_from(0.5 * (lo + hi), near.uv()) else {
            return Ok(None);
        };
        // Halving a piece makes its middle the new far end. With the same
        // near end the seed is identical (the first match in an append-only
        // list). Reuse only that solve, still charging both stations.
        let end = if let Some((seed, index)) = previous
            && seed == from.to_bits()
            && let Some(s) = solved.get(index)
            && s.t().to_bits() == far.to_bits()
        {
            *s
        } else if let Ok(s) = blend.station_from(far, near.uv()) {
            s
        } else {
            return Ok(None);
        };
        let ends = if from == lo {
            [&near, &end]
        } else {
            [&end, &near]
        };
        let centre = blend.centre_over([lo, hi], &mid, ends);
        previous = Some((from.to_bits(), solved.len()));
        solved.push(mid);
        solved.push(end);
        Ok(centre)
    }
}

/// Row `PF1955`: the NURBS support `n` (of `face`) continued by one domain past each side
/// the trace runs past, by the ruled tangent extension (the pin's G1R,
/// [`scx_nurbs_surface::SideContinuity::Ruled`]), shaped as the pin reads an extended
/// offset base (`surface::offset_surface::select_surface`): the face's own surface inside its
/// domain, the ruled extension only outside ([`NurbsSurface::ruled_around`]: the old side's
/// knot kept, so the face's net is unchanged; `C1` across the old side, as the pin's base
/// and extension meet). `None` where no side is run past: the face's own surface, as given.
///
/// The pin extends an offset's base lazily, when a station is first evaluated outside its
/// domain (`surface::offset_surface::extend_from_base`); scx decides the sides before the
/// march. A side is run past where it is neither periodic nor closed (its end iso curves one
/// curve, [`scx_nurbs_surface::closure::closed_exactly`]: a closed loft's seam has no side to
/// run past; the trace crosses it), of degree above 1 along its axis (of degree 1 the end
/// piece carried on is already its ruled tangent extension, the same lines: an extrusion's
/// or a two-section loft's straight direction) and the run-on past an open end of the edge (the pin's
/// WR-609 reach, `far`) may reach it ([`reaches_side`]), unless it is the edge's own side
/// (`edge`, [`edge_side`]): the rails lie on the face beside the edge, never past it. A rail that stays on its face meets
/// no ruled span, and its support keeps its own pieces (no knot line on the old side).
///
/// # Errors
///
/// [`TraceError::Extended`] where the extension is refused (a knot insertion or removal, or a
/// net with a weight that is not positive).
fn ruled_past(
    n: &NurbsSurface<3>,
    face: FaceId,
    edge: Option<(usize, f64)>,
    ends: &[Point3],
    far: f64,
) -> Result<Option<NurbsSurface<3>>, TraceError> {
    let d = n.domain();
    let size = d.size();
    let (lo, hi) = (d.min(), d.max());
    // whether the side of `axis` at `at` grows: not closed, and an open end's run-on reaches it
    let grows = |axis: ParamAxis, at: f64| {
        let i = usize::from(axis == ParamAxis::V);
        edge != Some((i, at))
            && n.degree(axis) > 1
            && scx_nurbs_surface::closure::closed_exactly(n, axis).is_none()
            && reaches_side(n, axis, at, ends, far)
    };
    let corner = |axis: ParamAxis, at: f64, by: f64| if grows(axis, at) { at + by } else { at };
    let (ulo, uhi, vlo, vhi) = (
        corner(ParamAxis::U, lo.x, -size.x),
        corner(ParamAxis::U, hi.x, size.x),
        corner(ParamAxis::V, lo.y, -size.y),
        corner(ParamAxis::V, hi.y, size.y),
    );
    if ulo == lo.x && uhi == hi.x && vlo == lo.y && vhi == hi.y {
        return Ok(None);
    }
    let to = Extent2d::from_corners(Point2::new(ulo, vlo), Point2::new(uhi, vhi)).unwrap_or(d);
    let mut x = n
        .ruled_around(to)
        .map_err(|cause| TraceError::Extended { face, cause })?;
    // a closed direction wraps, as the pin's unbounded evaluation wraps a G1-closed one
    // (`eval_pt_derivs_unbounded`): read with its period, the trace crosses the seam
    for axis in [ParamAxis::U, ParamAxis::V] {
        if scx_nurbs_surface::closure::closed_exactly(n, axis).is_some()
            && let Ok(p) = x.clone().with_period(axis)
        {
            x = p;
        }
    }
    Ok(Some(x))
}

/// Row `PF1992`: which ends of edge `e` (`[ta, tb]`, on `spine`) a support goes on past by its
/// face's ruled extension ([`ruled_past`], `ruled`) with the edge its own side: there the
/// support's side is the edge's tangent line. The edge runs along one side of the face's net
/// ([`edge_side`]); an end is at the nearer end of that side, within `tol`, and is run past
/// where the support's domain grew there.
#[allow(clippy::too_many_arguments)]
fn ruled_ends(
    body: &Brep,
    e: EdgeId,
    supports: &[Support],
    faces: [FaceId; 2],
    ruled: [bool; 2],
    [ta, tb]: [f64; 2],
    spine: &Spine,
    tol: f64,
) -> [bool; 2] {
    let mut out = [false; 2];
    for ((s, face), ruled) in supports.iter().zip(faces).zip(ruled) {
        if !ruled {
            continue;
        }
        let Some((axis, at)) = edge_side(body, face, e) else {
            continue;
        };
        let Some(net) = body.face(face).map(scx_brep::Face::surface) else {
            continue;
        };
        let (Surface::Nurbs(own), Surface::Nurbs(grown)) = (net, s.surface()) else {
            continue;
        };
        let (was, now) = (own.domain(), grown.domain());
        // the side's ends on the face's net, and whether the support goes on past each
        let sides = if axis == 0 {
            let [lo, hi] = [was.min().y, was.max().y];
            [
                (Point2::new(at, lo), now.min().y < lo),
                (Point2::new(at, hi), now.max().y > hi),
            ]
        } else {
            let [lo, hi] = [was.min().x, was.max().x];
            [
                (Point2::new(lo, at), now.min().x < lo),
                (Point2::new(hi, at), now.max().x > hi),
            ]
        };
        for (slot, t) in out.iter_mut().zip([ta, tb]) {
            let p = spine.point(t);
            *slot |= sides
                .iter()
                .any(|(uv, grown)| *grown && net.point(*uv).distance(p) <= tol);
        }
    }
    out
}

/// Row `PF1992`: `spine` carried on past each of its own ends `ends` marks by its tangent line
/// there, at its speed. An end already run on along the next link's edge keeps that, and one
/// with no speed its own curve: it has no such line to read.
fn straight_past(spine: Spine, [ta, tb]: [f64; 2], ends: [bool; 2]) -> Spine {
    let mut out = spine;
    for (i, (t, on)) in [ta, tb].into_iter().zip(ends).enumerate() {
        let after = i == 1;
        let taken = if after { out.after() } else { out.before() };
        if !on || !taken.is_empty() || (out.is_single() && matches!(out.own(), Curve::Line(_))) {
            continue;
        }
        let side = if after {
            Approach::Below
        } else {
            Approach::Above
        };
        let jet = out.jet::<1>(t, side);
        let Ok(line) = scx_curve::Line::new(jet.point, jet.d[0]) else {
            continue;
        };
        // the line is read forwards along the spine on both sides of it
        if let Ok(joined) = (out.clone()).joined(after, t, Curve::Line(line), 0.0, after, 0.0) {
            out = joined;
        }
    }
    out
}

/// Row `PF1992`: `spine`, the fitted edge `e`'s curve over `[ta, tb]`, carried on past each end `open`
/// by the curve its supports go on meeting in there. A held chamfer's sections are measured from
/// the spine's point, so past the end it must stay on both walls; the fit's last cubic carried on
/// leaves them as the fourth power of the length (a leaning joint's two chamfers met 2.0e-5 off
/// their corner 0.07 past the ends of their edges). A line's or a conic's own curve goes on as
/// the walls do, and an end already run on (the next link's edge, a ruled wall's tangent line)
/// keeps that. Which ends are run on is read from the geometry there: not one where the walls
/// touch, nor one a wall's domain ends at (no wall is there to measure from); those keep the
/// edge's own curve. It runs as far as the run may past each end (`far`), no less than the edge's
/// own length, or to where the walls stop crossing. The curve is sampled, not bounded: such a run is
/// [`Blend::held_along`], a wall being no plane, and owes [`Owed::ChamferAlong`] ([`Run::sampled`]).
///
/// # Errors
///
/// [`TraceError::NoFoot`] where the end has no foot on a wall, [`TraceError::Stalled`] where the
/// walls cross there and their curve is not followed; a spent budget or a stop.
// perf: PF1992, a march of some 10 to 40 steps an open end of each held chamfer on a fitted edge
#[allow(clippy::too_many_arguments)]
fn met_past(
    body: &Brep,
    e: EdgeId,
    spine: Spine,
    supports: &[Support],
    faces: [FaceId; 2],
    [ta, tb]: [f64; 2],
    open: [bool; 2],
    far: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Spine, TraceError> {
    use crate::rib_march::Onward;
    let [a, b] = supports else {
        return Ok(spine);
    };
    let (a, b) = (a.surface(), b.surface());
    if !matches!(spine.own(), Curve::Nurbs(_))
        || matches!((a, b), (Surface::Plane(_), Surface::Plane(_)))
    {
        return Ok(spine);
    }
    let gap = body.edge(e).map_or(tol, |x| accuracy(body, x)) + tol;
    let dom = [a, b].map(|s| match s {
        Surface::Nurbs(n) => Some(n.domain()),
        _ => None,
    });
    let chord = spine.point(ta).distance(spine.point(0.5 * (ta + tb)))
        + spine.point(tb).distance(spine.point(0.5 * (ta + tb)));
    let mut out = spine;
    for (((t, after), open), far) in ([(ta, false), (tb, true)].into_iter().zip(open)).zip(far) {
        let taken = if after { out.after() } else { out.before() };
        if !open || !taken.is_empty() {
            continue;
        }
        let side = if after {
            Approach::Below
        } else {
            Approach::Above
        };
        let jet = out.jet::<1>(t, side);
        let along = if after { jet.d[0] } else { -jet.d[0] };
        let mut at = [Point2::ORIGIN; 2];
        for ((slot, s), face) in at.iter_mut().zip([a, b]).zip(faces) {
            budget.charge(1)?;
            *slot = match s.invert(jet.point, None, None, budget, stop) {
                Ok(i) => i.foot().at,
                Err(scx_surface::SurfaceError::Exhausted(x)) => {
                    return Err(TraceError::Exhausted(x));
                }
                Err(scx_surface::SurfaceError::Stopped) => return Err(TraceError::Stopped),
                Err(_) => return Err(TraceError::NoFoot { edge: e, face }),
            };
        }
        let stalled = TraceError::Stalled {
            edge: e,
            t,
            step: tol,
        };
        let on = match crate::rib_march::onward(
            a,
            b,
            dom,
            (jet.point, at),
            along,
            far.max(chord),
            tol,
            budget,
            stop,
        ) {
            Ok(Onward::Runs(on)) => *on,
            Ok(Onward::Touch | Onward::Side) => continue,
            Ok(Onward::Stalled) | Err(crate::rib_march::Miss::Declined) => return Err(stalled),
            Err(crate::rib_march::Miss::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(crate::rib_march::Miss::Stopped) => return Err(TraceError::Stopped),
        };
        let Ok(joined) = out.joined(after, t, on.curve, on.over.min(), true, gap) else {
            return Err(stalled);
        };
        out = joined.tangent_at_last_joint(after).0;
    }
    Ok(out)
}

/// Row `PF1992`: whether the spine of a held chamfer stands on both walls its sections are
/// measured along at `t`, past an end of the edge `e`, within `tol`. There the spine is the curve
/// the walls go on meeting in ([`met_past`]), known only as far as it was followed: past that its
/// last cubic goes on and leaves them as the fourth power of the length, and every station found
/// from it holds its distance from a point off the walls, with a bound that says nothing of it.
/// `seeds` are feet near `t` on the two supports. Sampled (`Owed::ChamferAlong`).
///
/// # Errors
///
/// [`TraceError::SpineOffWall`] where it does not, or a wall has no foot of it; a spent budget or
/// a stop.
fn spine_on_walls(
    e: EdgeId,
    blend: &Blend,
    t: f64,
    seeds: [Point2; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TraceError> {
    let q = blend.spine().point(t);
    for (s, seed) in blend.whole_supports().iter().zip(seeds) {
        // the section of a side rolled onto its support starts on the first face it rolled off
        let (mut wall, mut near) = (s.surface(), seed);
        let mut lead = s.lead_at(t);
        while let Some(l) = lead {
            (wall, near) = (&*l.surface, l.seed);
            lead = l.before.as_deref();
        }
        budget.charge(1)?;
        let off = match wall.foot_near(q, near, budget, stop) {
            Ok(uv) => (wall.point(uv) - q).length(),
            Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => f64::INFINITY,
        };
        if off.is_nan() || off > tol {
            return Err(TraceError::SpineOffWall { edge: e, t, off });
        }
    }
    Ok(())
}

/// Row `PF5521`: the sweep `p` (`surface`, of `face`, beside edge `e`) carried past its domain by its
/// definition ([`scx_surface::extend`]) in the direction the run-on past an open end runs
/// along, on the sides it may reach. Each end of `ends` (its point and the spine's tangent
/// there) picks the parameter direction its tangent runs most along at its foot on the net
/// (the larger of `|d . S_u| / |S_u|` and `|d . S_v| / |S_v|`): the run past the end goes on
/// along the face, not across it, and a rail crossing a side of the face across the run is
/// judged on the face as before (the screw blade's flank rail at its major tip). A side of
/// that direction grows where it is not periodic, it is not the edge's own side (`edge`,
/// [`edge_side`]) and the run-on (`far`, the pin's WR-609 reach) may reach it
/// ([`reaches_side`] on the net, its pad added), by the reach in parameters: the domain's
/// size times `far` over its length in 3D through its middle (the pin's
/// `reaching_extension`), at most one domain. `None` where no side grows.
///
/// # Errors
///
/// [`TraceError::Continued`] where the continuation is refused (a net past the screw's most
/// spans, a path's scale law shrinking through a point); [`TraceError::NoFoot`] where an
/// end's foot on the net is not found; a spent budget or a stop.
#[allow(clippy::too_many_arguments)]
fn defined_past(
    p: &scx_surface::Procedural,
    surface: &Surface,
    (e, face): (EdgeId, FaceId),
    edge: Option<(usize, f64)>,
    ends: &[(Point3, Vec3)],
    far: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, TraceError> {
    let n = p.net();
    let d = n.domain();
    let size = d.size();
    let (lo, hi) = (d.min(), d.max());
    let dom = p.domain();
    let far = far + p.net_pad();
    // the directions the run-on runs along, `[u, v]`
    let mut along = [false; 2];
    for &(q, t) in ends {
        budget.charge(1)?;
        let foot = surface
            .invert(q, None, None, budget, stop)
            .map_err(|_| TraceError::NoFoot { edge: e, face })?
            .foot()
            .at;
        let jet = p.jet::<1>(foot, [Approach::Above, Approach::Above]);
        let share = |s: Vec3| {
            let l = s.length();
            if l > 0.0 { (t.dot(s) / l).abs() } else { 0.0 }
        };
        let (su, sv) = (
            share(jet.get(1, 0).unwrap_or(Vec3::ZERO)),
            share(jet.get(0, 1).unwrap_or(Vec3::ZERO)),
        );
        if let Some(a) = along.get_mut(usize::from(sv > su)) {
            *a = true;
        }
    }
    let ends: Vec<Point3> = ends.iter().map(|(q, _)| *q).collect();
    let grows = |axis: ParamAxis, at: f64| {
        let (i, periodic) = match axis {
            ParamAxis::U => (0, dom.u.period().is_some()),
            ParamAxis::V => (1, dom.v.period().is_some()),
        };
        along.get(i).copied().unwrap_or(false)
            && edge != Some((i, at))
            && !periodic
            && reaches_side(n, axis, at, &ends, far)
    };
    // how far each direction grows: the reach in parameters, scaled by the domain's length in
    // 3D through its middle (the pin's `reaching_extension`), at most one domain
    let mid = d.mid();
    let by = |axis: ParamAxis, size: f64| {
        let (a, b) = match axis {
            ParamAxis::U => (Point2::new(lo.x, mid.y), Point2::new(hi.x, mid.y)),
            ParamAxis::V => (Point2::new(mid.x, lo.y), Point2::new(mid.x, hi.y)),
        };
        let chord = (p.point(b) - p.point(a)).length();
        if chord > 0.0 {
            size.min(far * size / chord)
        } else {
            size
        }
    };
    let (bu, bv) = (by(ParamAxis::U, size.x), by(ParamAxis::V, size.y));
    let corner = |axis: ParamAxis, at: f64, by: f64| if grows(axis, at) { at + by } else { at };
    let (ulo, uhi, vlo, vhi) = (
        corner(ParamAxis::U, lo.x, -bu),
        corner(ParamAxis::U, hi.x, bu),
        corner(ParamAxis::V, lo.y, -bv),
        corner(ParamAxis::V, hi.y, bv),
    );
    if ulo == lo.x && uhi == hi.x && vlo == lo.y && vhi == hi.y {
        return Ok(None);
    }
    let to = Extent2d::from_corners(Point2::new(ulo, vlo), Point2::new(uhi, vhi)).unwrap_or(d);
    scx_surface::extend(surface, to)
        .map(|x| Some(x.surface))
        .map_err(|cause| TraceError::Continued { face, cause })
}

/// The end vertex of edge `e` nearest `p` (one of its ends' points); `None` where `e` is not
/// in `body`.
fn end_vertex(body: &Brep, e: EdgeId, p: Point3) -> Option<VertexId> {
    let gap = |v: VertexId| {
        body.vertex(v)
            .map_or(f64::INFINITY, |x| (x.point() - p).length())
    };
    body.edge(e)?
        .ends()
        .into_iter()
        .min_by(|a, b| gap(*a).total_cmp(&gap(*b)))
}

/// The side of `face`'s parameters that edge `e` runs along: the iso line `(axis, value)`
/// its pcurve on the face is exactly (0 for `u`, 1 for `v`); `None` where it is none or has
/// two uses there (a seam).
fn edge_side(body: &Brep, face: FaceId, e: EdgeId) -> Option<(usize, f64)> {
    let mut found = None;
    for lp in body.face(face)?.loops() {
        for u in lp.uses().filter(|u| u.edge().id() == e) {
            if found.is_some() {
                return None;
            }
            let scx_brep::UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            found = Some(crate::leave::iso::iso_of(curve)?);
        }
    }
    found
}

/// Whether an open end of `ends` lies within `far` of the hull of `n`'s iso curve at `at`
/// along `axis`: the run-on past that end may reach the side ([`runs_to_end`]'s reading).
fn reaches_side(n: &NurbsSurface<3>, axis: ParamAxis, at: f64, ends: &[Point3], far: f64) -> bool {
    if ends.is_empty() {
        return false;
    }
    let Some(hull) = n
        .iso(axis, at)
        .ok()
        .and_then(|c| Extent3d::hull(c.points().iter().map(|&[x, y, z]| Point3::new(x, y, z))))
    else {
        return true;
    };
    ends.iter()
        .any(|&p| Extent3d::spanning(p, p).is_none_or(|b| !(hull.min_distance(&b) > far)))
}

/// Whether edge `e`'s open end at `p` (the spine's tangent there `d`) is cut square: every face
/// at the end's vertex other than `e`'s own is a plane square to `d`, to `tol` across the
/// run-on's reach `far` (its normal's tilt from `d` times `far` within `tol`), and there is
/// one. The round then ends on the end's own section, and nothing past it is kept: the faces
/// beside the edge are not run past (row PF1955; a wave's crest between square end walls).
fn square_end(body: &Brep, e: EdgeId, p: Point3, d: Vec3, far: f64, tol: f64) -> bool {
    let (Some(z), Some(v)) = (d.normalized(), end_vertex(body, e, p)) else {
        return false;
    };
    let mut any = false;
    for f in body.faces() {
        let uses: Vec<EdgeId> = f
            .loops()
            .flat_map(|lp| lp.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .collect();
        if uses.contains(&e) {
            continue;
        }
        let meets = uses
            .iter()
            .any(|&x| body.edge(x).is_some_and(|x| x.ends().contains(&v)));
        if !meets {
            continue;
        }
        let Surface::Plane(pl) = f.surface() else {
            return false;
        };
        let n = Vec3::from(pl.normal(Point2::ORIGIN));
        if !(n.cross(z.as_vec()).length() * far <= tol) {
            return false;
        }
        any = true;
    }
    any
}

/// Row `PF1724`: whether the edge's own stations' planes may fold over the run `[a, b]` (the
/// link and the run-on past its open ends: a spline continued as its end pieces' own
/// polynomials, as the march's spine is) for the centre `near` to `far` from the edge
/// ([`centre_distances`]), decided up front from the geometry. The planes normal to the
/// edge `c` meet a centre path `x` as `g(x, t) = (x - c(t)) · T(t) = 0`, whose rate along the
/// edge is `|c'| (κ (x - c) · N - 1)`: the family turns back on the centre's path where
/// `κ (x - c) · N` passes 1. With the centre `d` from the edge that can happen only where
/// `κ d` reaches 1 somewhere (`κ far`) and stays under it somewhere else (`κ near`); an edge
/// of one curvature (a line, a circle) never folds. Where `κ far` reaches 1 (certified as the
/// zeros of `far κ - 1`, [`Curve::property_zeros`], to `tol / far`), the edge's own march is
/// taken only where it is proved over the whole run (row `PF2590` (c), [`pieces_hold`]):
/// `centre(piece, from)` encloses the centre over each piece of `t` on the stations' branch
/// from the middle `tm` (Krawczyk's test, [`Blend::centre_over`]; `None` where not proved), and
/// `κ (x - c) · N` enclosed from it stays under 1 on every piece.
/// Where pieces are not proved, there the decision is row `PF1724`'s, as before row `PF2590` (c): probes
/// at the crossings of `κ far` and between them, each `centre_at(t)` solved from the middle
/// station (a fold where `κ (x - c) · N` reaches 1; a stretch where it reaches -1 between
/// crossings of `κ far` closer than the least piece, row PF4073: the edge turns round its bend
/// there in less than the least piece while the centre runs at `1 - κ (x - c) · N` times its
/// speed, at least twice; or where no section is found within the `link`), undone where
/// `κ near` stays over 1 all along. Returns whether the planes may fold
/// (then the centre curve's route, the pin's) and whether the edge's march so chosen owes
/// the proof (`Owed::FoldUnproved`). With `pieces` false (a run traced sampled, row PF3872)
/// no piece is proved: the probes decide and nothing is owed.
/// A route choice, not a claim: the run on either route is certified by its own march.
#[allow(clippy::too_many_arguments)]
fn planes_may_fold(
    curve: &Curve,
    ([a, b], still_end): ([f64; 2], bool),
    [near, far]: [f64; 2],
    (link, tm): ([f64; 2], f64),
    mut centre_at: impl FnMut(f64, &mut Budget) -> Result<Option<Point3>, TraceError>,
    mut centre: impl FnMut([f64; 2], f64, &mut Budget) -> Result<Option<Vec3<Ivl>>, TraceError>,
    pieces: bool,
    known: Option<(&Crossings, EdgeId)>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(bool, bool), TraceError> {
    use scx_curve::{Property, PropertyError, Zero};
    // a line's planes are parallel, a circle's curvature is the same all round (kd passes
    // one nowhere): by their definition neither folds, no search asked
    if matches!(curve, Curve::Line(_) | Curve::Circle(_)) || !(near > tol) {
        return Ok((false, false));
    }
    let Some(over) = Extent1d::new(a, b).filter(|o| o.length() > 0.0) else {
        return Ok((false, false));
    };
    // row PF5581: an edge that turns a corner within the run, its stations' feet a jump
    // apart there, is no route either (the centre curve's is, decided as for a fold)
    if turns_corners(curve, over, far, tol) {
        return Ok((true, false));
    }
    // the run-on's spine: a spline's end pieces continued; a continuation refused (a weight
    // that turns non-positive) leaves the edge's own route, as before this row
    let continued = match curve {
        Curve::Nurbs(n) if over.min() < n.domain().min() || over.max() > n.domain().max() => {
            match n.extended(over) {
                Ok(x) => Some(Curve::Nurbs(Arc::new(x))),
                Err(_) => return Ok((false, false)),
            }
        }
        _ => None,
    };
    let curve = continued.as_ref().unwrap_or(curve);
    // row PF7462: a spline run on past its end may stop there and turn back (the quartic `q =
    // 0.4 s + 0.6 s^2` along a parabola, at s = -1/3, within the reach of a round of radius 1).
    // Its stations' planes have no normal at the stop and turn back past it, so the edge's own
    // march is no route over the run: the centre curve's is taken where a centre spine is
    // available, decided up front as for a corner (else the edge's own march, as there). A
    // candidate is enough to choose by: the route taken proves its own run.
    // Its curvature is no number there either, and the search for `κ far = 1` below would
    // halve toward it until its budget is out
    // perf: one enclosure of the speed a span on an edge that does not stop
    match curve.stop_within(over, tol, budget, stop) {
        Ok(None) => {}
        Ok(Some(_)) => return Ok((true, false)),
        Err(PropertyError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(PropertyError::Stopped) => return Err(TraceError::Stopped),
        // a range or a break count the search does not take, as for the crossings below
        Err(_) => return Ok((false, false)),
    }
    // the curvature vector `K = κ N` at `t`
    let bend = |t: f64| {
        let [d1, d2] = curve.jet::<2>(t, Approach::Above).d;
        let s2 = d1.dot(d1);
        (d2 - d1 * (d2.dot(d1) / s2)) * (1.0 / s2)
    };
    // `κ r` passes 1 exactly where `r κ - 1` (the curve's [`Property::Radius`] of `r`) has a
    // zero within the run, to `tol / r` (as `κ r` is read); with no zero it stays on the
    // side it starts on. A threshold, not an extreme: the curvature's greatest and least to
    // `tol / d²` took minutes on some splines (the search refines every near-flat extreme),
    // where the zeros are refined only where `κ r` is near 1. A search with no answer for
    // the range (a range or break count it does not take) leaves the edge's own route, as
    // before this row; out of budget or stopped is refused so
    let kappa = |t: f64| bend(t).length();
    // where `κ r` crosses 1 within the run; `None` where the search takes no answer, every
    // parameter where the curve stops (its curvature unbounded there: `κ r` passes every
    // value)
    // a held-in end with no speed at the run's high end ([`moving`]) is read on the reversed
    // curve, from that end: the enclosures the search refines (`enclose_derivs_over`) are
    // tight near a span's start where `C'` runs to zero and loose near its end (the
    // zero-speed arc of `zero_speed_spine.rs`, its end within 6e-4 of the run's: 7 s read
    // forward, under 1 ms reversed), so the run's half next to it is searched reversed
    let reversed = match (still_end, curve) {
        (true, Curve::Nurbs(n)) => Some(Curve::Nurbs(Arc::new(n.reversed()))),
        _ => None,
    };
    let halves: Vec<(Extent1d, Option<&Curve>)> = match &reversed {
        Some(rc) => {
            let m = 0.5 * a + 0.5 * b;
            [
                (Extent1d::new(a, m), None),
                (Extent1d::new(-b, -m), Some(rc)),
            ]
            .into_iter()
            .filter_map(|(o, c)| o.filter(|o| o.length() > 0.0).map(|o| (o, c)))
            .collect()
        }
        None => vec![(over, None)],
    };
    // row PF4258: the Sample arm of the run's `SampledTrace` site (a run traced sampled,
    // `pieces` false) finds the crossings the pin's way, by samples and Newton
    // ([`Curve::property_zeros_sampled`], the pin's `GlobalPropertyAnalysis` local solve),
    // in place of the certified search (hell.sc F21: an 806-knot spline edge whose `κ r`
    // lies near 1 along most of its run, 6.3-11 s a search). The run already carries the
    // site's mark (`Basis::Decided`), and this choice is that arm's (as PF3872's Newton knots
    // are): the kind's doc records the crossings of `κ r = 1` proved as owed, as the Prove
    // arm's search proves them
    let sampled = !pieces;
    let zeros = |r: f64, budget: &mut Budget| -> Result<Option<Vec<f64>>, TraceError> {
        // the same search asked again for the link (a later start of it in the same trace)
        // takes the first's answer (row PF4258: three of F21's four searches were one)
        let key = known.map(|(_, e)| CrossingsKey {
            edge: e,
            over: [a, b],
            still_end,
            r,
            tol,
            sampled,
        });
        if let (Some((seen, _)), Some(key)) = (known, &key)
            && let Some(found) = seen.get(key)
        {
            return Ok(found.0);
        }
        let mut out = Vec::new();
        for &(o, rc) in &halves {
            // the reversed curve's parameter `u` is `-t`
            let sign = if rc.is_some() { -1.0 } else { 1.0 };
            let c = rc.unwrap_or(curve);
            let found = if sampled {
                c.property_zeros_sampled(o, Property::Radius(r), tol / r, budget, stop)
                    .map(|ts| ts.into_iter().map(|t| sign * t).collect::<Vec<_>>())
            } else {
                c.property_zeros(o, Property::Radius(r), tol / r, budget, stop)
                    .map(|zeros| {
                        zeros
                            .iter()
                            .flat_map(|z| match z {
                                Zero::At(t) | Zero::Near(t) => vec![sign * t],
                                Zero::Along(x) => vec![sign * x.min(), sign * x.max()],
                            })
                            .collect()
                    })
            };
            match found {
                Ok(ts) => out.extend(ts),
                Err(PropertyError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(PropertyError::Stopped) => return Err(TraceError::Stopped),
                Err(PropertyError::Stationary { at, .. }) => out.push(sign * at),
                Err(_) => {
                    if let (Some((seen, _)), Some(key)) = (known, key) {
                        seen.keep(key, None);
                    }
                    return Ok(None);
                }
            }
        }
        if let (Some((seen, _)), Some(key)) = (known, key) {
            seen.keep(key, Some(out.clone()));
        }
        Ok(Some(out))
    };
    // `κ far` reaches 1 somewhere (crossing it, or over it from the start)
    let Some(mut at) = zeros(far, budget)? else {
        return Ok((false, false));
    };
    if at.is_empty() && kappa(a) * far < 1.0 {
        return Ok((false, false));
    }
    // row PF2590 (c): past that gate the edge's own march is taken only where it is proved
    // to hold over the whole run, piece by piece: Krawczyk's test over each piece of `t`
    // proves one station there on the branch from the middle (`centre`, which encloses its
    // centre over the piece), and `φ = κ (x - c) · N`, enclosed from that centre and the
    // curve's jet over the piece, stays under 1 on every piece (the planes never fold over
    // the centre's path). Where a piece is not proved (its box test fails, as where the edge's planes turn tangent to
    // the centres' path and the branch ends; or `φ` straddles 1 down to the least piece) the
    // decision is row PF1724's probes, below, as before this row, and an edge march so chosen
    // owes the proof (`Owed::FoldUnproved`); row PF2688 takes the first of these up front, below
    // a run traced sampled (row PF3872, the decision site SampledTrace's sampled arm under the
    // caller's `Proofs::Sample`) asks no proof of the pieces: its knots are solved by Newton
    // and its spans measured in `f64`, so the route is PF1724's probes from the start, as
    // before PF2590 (c). The run already carries that site's mark (`Basis::Decided`), whose
    // arm this choice is, so nothing more is owed for it (pt-2ed1184276428415,
    // pt-c968874193b59312: the pieces' Krawczyk tests were most of the cost of a case the pin
    // refuses)
    let mut sides = [false; 2];
    let proved = if pieces {
        pieces_hold(
            over,
            tm,
            budget,
            |piece, from, budget| {
                let Some(x) = centre(piece, from, budget)? else {
                    return Ok(None);
                };
                let jet = curve.enclose_derivs_over::<2>(Ivl::new(piece[0], piece[1]));
                let [d1, d2] = jet.d;
                let s2 = d1.dot(d1);
                let k = (d2 - d1 * (d2.dot(d1) / s2)) * (Ivl::from(1.0) / s2);
                let p = jet.point;
                let off = Vec3::new(x.x - p.x, x.y - p.y, x.z - p.z);
                Ok(Some(k.dot(off)))
            },
            &mut sides,
        )?
    } else {
        Pieces::Straddles
    };
    // proved under 1 on every piece: the planes never fold. Proved over 1 on every piece is
    // left to the probes as well: the knife-tip loop's edge 9 at r 6 (`knife_tip_loop.rs`,
    // the sphere's seam at +X) is proved over 1 all along, and its edge march is refused
    // (TooLarge) where the centre route the probes choose builds
    if proved == Pieces::Hold && sides == [true, false] {
        return Ok((false, false));
    }
    // row PF2688 (PF2644): no station is proved on the branch from the middle over a piece
    // as short as the least, next to one that is: the edge's own stations do not run on as
    // one branch there (the station's system turns singular where the edge's planes turn
    // tangent to the centres' path and the branch ends: the knife-tip loop's edge 9 at
    // t 53.06 with the sphere's seam at -X, where the edge's march stalls an ulp at a time).
    // Within the link, where the round is asked, the edge's planes then hold no section of
    // the round past it on that branch, so its own march is no route over the link; the
    // centre curve's is (the pin's, as where the planes fold), decided here before any march.
    // Past the link's open end (the run-on by the reach) the branch may end without that:
    // the run-on's rails leave their faces there and its march stops where they do (row
    // PF1087: `open_shaft_flat.rs`'s fits, the branch ending at t 5.3468 past the flat's
    // bottom end at 5.3559), so a piece not wholly within the link is left to the probes, as
    // before this row. A route choice, as the rest of this one: the run on it is certified by
    // its own march, and nothing is owed for it
    if let Pieces::Unsolved([lo, hi]) = proved
        && link[0] <= lo
        && hi <= link[1]
    {
        return Ok((true, false));
    }
    // the centre's side where `κ far` reaches 1: at each crossing, and between crossings (and
    // the run's ends) where `κ far` stays over 1
    at.sort_by(f64::total_cmp);
    let mut marks = vec![a];
    marks.extend(at.iter().copied());
    marks.push(b);
    // each probe with the length of the stretch of `κ far` over 1 it stands for: a probe
    // between two marks the stretch between them, a crossing none (unbounded: `φ` there is
    // at most `κ far = 1` in size)
    let inside = marks
        .iter()
        .zip(marks.iter().skip(1))
        .map(|(x, y)| (0.5 * (x + y), y - x))
        .filter(|&(t, _)| kappa(t) * far >= 1.0);
    // perf: the zero searches and one edge read and station solve per probe, only where
    // `κ far` reaches 1. Split on the traced case report-peg-front-and-concave-rounds-together-r5
    // (SD138; whole case 25.80G on main, 38.26G with this decision before the reorder below,
    // 25.80G with it skipped: the decision is all of the 12.46G): the zero searches are all
    // but a fraction of a percent of it (its spline edge's `κ r` lies near 1 over a long
    // stretch, so each search refines some 7,400-12,600 pieces), the four probes and two
    // end solves well under a millisecond. `κ near`'s search, which can only turn a fold
    // found into none, is asked only once a probe finds one. PF4258: a search asked again
    // for the same link takes its first answer (every mode), and a sampled run finds the
    // crossings by samples (hell.sc F21: 615G to 8.7G under Sample; Prove unchanged)
    let probes: Vec<(f64, f64)> = at
        .iter()
        .map(|&t| (t, f64::INFINITY))
        .chain(inside)
        .collect();
    // row PF4073: the least stretch of the run on which the edge's route is decided, as
    // [`pieces_hold`] proves it piece by piece
    let least = LEAST_PIECE * (b - a);
    let mut folds = false;
    for (t, stretch) in probes {
        match centre_at(t, budget)? {
            // `φ = κ (x - c) · N` reaches 1 here: the planes fold. Or (row PF4073) it reaches
            // -1 between two crossings of `κ far` closer than the least piece: the centre
            // moves along the edge's planes at `1 - φ` times the edge's speed, so it runs at
            // least twice as fast as the edge there, and the edge turns round the whole bend
            // within a stretch shorter than the least piece. There no piece of the edge's
            // route is proved under Prove (its centre moves too far over the piece: row PF2688
            // takes the centre route), and the run traced sampled (knots by Newton, row PF3872)
            // carries the centre's whole turn round the bend in that stretch of its parameter.
            // A sliver's rim (T-4812's Fillet3, round 2): the edge's radius of curvature falls
            // to 1e-3 over a stretch about 2e-5 long, a 30 mm run's least piece is 4.6e-4, and
            // `φ` at the centre is -1,160 there and -0.43 to 0.37 next to it; on the edge's
            // route the sampled net folded into a 5 µm hairpin. The centre curve's own
            // parameter has no such stretch. Off such a stretch the centre outrunning the edge
            // is no reason to leave its route (rounds of spline edges where `φ` reaches -1.2
            // over a stretch of the run build on it, as the pin's results)
            Some(x)
                if {
                    let phi = bend(t).dot(x - curve.point(t));
                    phi >= 1.0 || (phi <= -1.0 && stretch < least)
                } =>
            {
                folds = true;
                break;
            }
            // no section within the link where `κ far` reaches 1: the planes may fold there
            // (the knife-tip loop of `knife_tip_loop.rs`, edge 9 at its tip); past the link
            // the section is solved from the end's point, far off, and an unsolved one is
            // not read (`rails_cross.rs`'s peg rounded at r5, edge 21 at 1.44 past its end
            // at 1, where main's edge march builds)
            None if (link[0]..=link[1]).contains(&t) => {
                folds = true;
                break;
            }
            _ => {}
        }
    }
    // `κ near` over 1 all along (from the start, never crossing it): the planes turn back
    // on the centre's path all along and never fold (nor does the edge turn round its bend
    // within one short stretch: it bends that tightly all along); read only where a probe
    // found a fold, as it can only undo one (the same answer as reading it first, without
    // its search where none is found)
    if folds && kappa(a) * near >= 1.0 && zeros(near, budget)?.is_none_or(|z| z.is_empty()) {
        return Ok((false, pieces));
    }
    Ok((folds, pieces && !folds))
}

/// Row PF4258: the crossings of `κ r = 1` [`planes_may_fold`] found on the links of one
/// chain's trace, by what was asked, so that a link started again (a later start of the
/// same link, [`started`]) takes the first search's answer instead of searching again. A
/// search stopped or out of budget is not kept.
#[derive(Default)]
struct Crossings {
    kept: std::sync::Mutex<Vec<(CrossingsKey, Kept)>>,
    /// The links' edges whose rail on a closed net may cross its seam at their joint there
    /// ([`seam_joint::Cuts::across`]).
    across: Vec<(EdgeId, FaceId)>,
}

/// A [`Crossings`] answer: [`planes_may_fold`]'s search's, `None` where it found none it
/// could use.
#[derive(Clone)]
struct Kept(Option<Vec<f64>>);

/// What a [`Crossings`] answer was asked for: the link's edge (its curve, as [`run`] reads
/// it from the body), the run searched and whether its high end is held in, the size, the
/// tolerance and the arm.
#[derive(Debug, Clone, Copy, PartialEq)]
struct CrossingsKey {
    edge: EdgeId,
    over: [f64; 2],
    still_end: bool,
    r: f64,
    tol: f64,
    sampled: bool,
}

impl Crossings {
    /// The face of `faces` whose seam `e`'s rail may cross at its joint ([`Self::across`]).
    fn across_of(&self, e: EdgeId, faces: [FaceId; 2]) -> Option<FaceId> {
        faces.into_iter().find(|f| self.across.contains(&(e, *f)))
    }

    /// The answer kept for `key`, if one was.
    fn get(&self, key: &CrossingsKey) -> Option<Kept> {
        self.read()
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.clone())
    }

    /// Keeps `found` for `key`.
    fn keep(&self, key: CrossingsKey, found: Option<Vec<f64>>) {
        self.read().push((key, Kept(found)));
    }

    fn read(&self) -> std::sync::MutexGuard<'_, Vec<(CrossingsKey, Kept)>> {
        self.kept
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

/// The least share of the run a piece of [`pieces_hold`] is halved to.
const LEAST_PIECE: f64 = 1.0 / 65536.0;

/// The pieces [`pieces_hold`] starts the run with, each side of its middle.
const FIRST_PIECES: f64 = 8.0;

/// Row `PF2590` (c): whether `phi` (`κ (x - c) · N` enclosed over a piece of `t`, `None`
/// where its station is not proved there) is proved off 1 on every piece of `over`, read
/// outward from `tm` so that each piece is seeded from the station at its end `from` nearer
/// `tm`; a piece that does not decide is halved down to [`LEAST_PIECE`] of the run, and the
/// next piece tried at twice the width just proved (up to the first pieces'). `sides`
/// records which side of 1 the pieces lie on (`[under, over]`). Out of budget or stopped is
/// refused so.
fn pieces_hold(
    over: Extent1d,
    tm: f64,
    budget: &mut Budget,
    mut phi: impl FnMut([f64; 2], f64, &mut Budget) -> Result<Option<Ivl>, TraceError>,
    sides: &mut [bool; 2],
) -> Result<Pieces, TraceError> {
    let (a, b) = (over.min(), over.max());
    let tm = tm.clamp(a, b);
    let least = (b - a) * LEAST_PIECE;
    let step = (b - a) / FIRST_PIECES;
    // each side of the middle: (the far end of the run, the direction)
    for (end, dir) in [(b, 1.0), (a, -1.0)] {
        let (mut from, mut width) = (tm, step);
        while dir * (end - from) > 0.0 {
            let mut to = if dir * (end - (from + dir * width)) <= 0.0 {
                end
            } else {
                from + dir * width
            };
            loop {
                budget.charge(1)?;
                let piece = if dir > 0.0 { [from, to] } else { [to, from] };
                match phi(piece, from, budget)? {
                    Some(v) if v.hi < 1.0 => {
                        sides[0] = true;
                        break;
                    }
                    Some(v) if v.lo > 1.0 => {
                        sides[1] = true;
                        break;
                    }
                    _ if (to - from).abs() > least => to = 0.5 * (from + to),
                    None => return Ok(Pieces::Unsolved([from.min(to), from.max(to)])),
                    Some(_) => return Ok(Pieces::Straddles),
                }
            }
            // the next piece starts at twice the width just proved, up to the first pieces'
            width = (2.0 * (to - from).abs()).min(step);
            from = to;
        }
    }
    Ok(Pieces::Hold)
}

/// What [`pieces_hold`] found over the run.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Pieces {
    /// Every piece proved off 1.
    Hold,
    /// A least piece whose station is proved but whose `φ` straddles 1.
    Straddles,
    /// A least piece (`[lo, hi]` of `t`) with no station proved on the branch (row PF2688).
    /// A proxy for the branch ending: the end is not derived from the station system turning
    /// singular (row PF2781).
    Unsolved([f64; 2]),
}

/// The first station of `tracer`'s blend at `tm`, on the root seeded at `seeds`, or at the
/// feet of the points `own` where given ([`first_solved`]). Where no section is found, a
/// ball wider than a face by its definition is named (the pin's
/// `ball_wider_than_a_face_along_the_edge`), else [`TraceError::Station`].
#[allow(clippy::too_many_arguments)]
fn first_station(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    tm: f64,
    seeds: [Point2; 2],
    own: Option<[Point3; 2]>,
    size: &DefSize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Station, TraceError> {
    first_solved(
        tracer,
        reading,
        tm,
        seeds,
        own,
        size,
        budget,
        stop,
        Blend::station_from,
    )
}

/// [`first_station`] read without its proof ([`SectionAt`]): Newton's root where it settles
/// to the share [`sections::SETTLED`] of the tolerance, else not found
/// ([`StationError::Undecided`] with its residual), on the same seeds.
#[allow(clippy::too_many_arguments)]
fn first_near(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    tm: f64,
    seeds: [Point2; 2],
    own: Option<[Point3; 2]>,
    size: &DefSize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FeetNear, TraceError> {
    let settled = SETTLED * tracer.tol;
    first_solved(
        tracer,
        reading,
        tm,
        seeds,
        own,
        size,
        budget,
        stop,
        |b, t, s| {
            let near = b.feet_from(t, s)?;
            if near.residual <= settled {
                Ok(near)
            } else {
                Err(StationError::Undecided {
                    t,
                    residual: Some(near.residual),
                })
            }
        },
    )
}

/// [`first_station`]'s order of work with the station solved by `solve` (the blend, the
/// spine parameter and the seeds).
///
/// Where the link's own wedge differs from the chain's and its setbacks lie nearer the
/// edge than the chain's on both sides, `own` holds the points at its own setbacks and the
/// station is seeded at their feet; otherwise at `seeds`, the feet at the chain's setbacks.
/// The choice is made up front, from the two readings, and a station not found from the
/// chosen seeds is refused (row PF4849: the own feet were tried again where the chain's
/// found none, a retry the pin does not have). The pin seeds at the edge's own point
/// (`fillet_solver::edge_section`, `seed_guesses`), with no second seed; in scx's solver that
/// seed builds none of the knife-tip loop's eight cases (row PF4848), so the nearer of the
/// two setback readings stands in for it. The chain's setbacks are measured at the chain's
/// wedge (row `BL54a`): where that is far narrower than the link's they lie far off its
/// balls (the knife-tip loop's 4-degree wedge set them 164 mm off at r 6, and the short
/// link took the ball mirrored across the sphere), and where it is wider than the link's,
/// as the peg's front edge run on up the concave arc's round, the link's own setbacks are
/// the farther and its station is not found from them.
///
/// The own feet are found from the chain's seeds (Newton, then the nearest foot) and taken
/// into their period, so they continue the chain's chart: a foot read one period off sent
/// 31207's march across the seam's copy (`trace_stalled`).
#[allow(clippy::too_many_arguments)]
fn first_solved<S>(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    tm: f64,
    seeds: [Point2; 2],
    own: Option<[Point3; 2]>,
    size: &DefSize,
    budget: &mut Budget,
    stop: &Stop,
    solve: impl Fn(&Blend, f64, [Point2; 2]) -> Result<S, StationError>,
) -> Result<S, TraceError> {
    let e = tracer.edge;
    let mut first = seeds;
    if let Some(nears) = own {
        let each = tracer.blend.supports().iter().zip(nears).zip(reading.faces);
        for (k, (((s, near), face), slot)) in each.zip(&mut first).enumerate() {
            budget.charge(1)?;
            // Newton from the chain's seed, so the foot continues its chart: on a surface
            // extended past its period (a revolve's NURBS on `v` in [-1, 2]) the nearest foot
            // may lie one period off the chain's (31207, `trace_stalled`)
            let foot = s
                .surface()
                .foot_near(near, *slot, budget, stop)
                .map_err(|_| TraceError::NoFoot { edge: e, face })?;
            *slot = tracer.on_turn(k, foot, *slot);
        }
    }
    budget.charge(1)?;
    solve(&tracer.blend, tm, first).map_err(|cause| {
        // no section found at all: a ball wider than a face by its definition is named
        // (the pin's `ball_wider_than_a_face_along_the_edge`)
        match wider_than_a_face(tracer, reading.faces, seeds, reading.uv, size) {
            Some((face, offset, fits, sampled)) => TraceError::TooTight {
                edge: e,
                face,
                offset,
                fits,
                below: None,
                sampled,
            },
            None => TraceError::Station { edge: e, cause },
        }
    })
}

/// The first face of `reading` whose foot at `first` is off it: farther than `reach` from
/// the edge's point, or outside the face (at an end of the edge, `at_end`, outside by more
/// than the tolerance: [`on_boundary`]). `None` where both feet are on their faces.
/// A rail along its face's far edge is on it ([`along_far_edge`], decided before).
fn feet_off(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    first: &Station,
    reach: f64,
    at_end: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, TraceError> {
    for (k, (foot, face)) in first.feet().iter().zip(reading.faces).enumerate() {
        if !((*foot - reading.p).length() <= reach) {
            return Ok(Some(face));
        }
        let uv = first.uv().get(k).copied().unwrap_or(Point2::ORIGIN);
        if tracer.point_side(k, uv)? == UvSide::Outside
            && !(at_end && on_boundary(tracer, face, *foot, budget, stop)?)
            && !on_smooth_seam(tracer, reading, k, *foot, budget, stop)?
        {
            return Ok(Some(face));
        }
    }
    Ok(None)
}

/// Row `PF1992`: per support, how the rail of a held chamfer joined at both ends lies along its
/// face's far edge, `None` where it does not. A chamfer as deep as its wall has its rail there
/// (a round pocket in a cylinder chamfered as deep as it is, PF6410), the feet a rounding error
/// either side of the edge. So it is decided once here and the march reads the rail on its face
/// throughout: read foot by foot, the rail left the wall and came back by rounding, and its
/// ends had no vertex.
///
/// Known ([`parallel`]) where the rail and one far edge are lines, or circles on one axis, and
/// the rail's feet at the run's ends and its first station lie within the tracer's tolerance of
/// that edge. Elsewhere by samples ([`FarEdge::Sampled`], [`Owed::ChamferAlong`] on the run): a
/// foot at each break of the face's other edges and at three stations between each two, each
/// within the tolerance of such an edge, so that a wall that widens or narrows within one of its
/// edges' pieces is met by the feet in it. A station that does not solve leaves the rail to the
/// march, and so does a far edge that is asked itself (`asked`): its blend needs the wall this
/// one would use up ([`rest`] reads such a rail off a flat face, row `PF3185`).
// perf: two nearest-edge reads on a joined held chamfer's link; the other stations only where
// the first foot lies on the boundary
fn along_far_edge(
    tracer: &Tracer<'_>,
    first: &Station,
    [lo, hi]: [f64; 2],
    asked: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<FarEdge>; 2], TraceError> {
    let mut out = [None; 2];
    for (k, (slot, face)) in out.iter_mut().zip(tracer.faces).enumerate() {
        let foot = |s: &Station| s.feet().get(k).copied();
        let far = |foot: Option<Point3>, budget: &mut Budget| -> Result<_, TraceError> {
            Ok(match foot {
                Some(p) => edge_within(tracer.body, face, p, tracer.tol, budget, stop)?
                    .filter(|x| *x != tracer.edge && !asked.contains(x)),
                None => None,
            })
        };
        let Some(edge) = far(foot(first), budget)? else {
            continue;
        };
        let mut at_ends = true;
        for t in [lo, hi] {
            let p = station_like(tracer, first, t, budget, stop)?
                .as_ref()
                .and_then(foot);
            at_ends &= match p {
                Some(p) => {
                    let (curve, span) = curve_of(tracer.body, edge)?;
                    near_run(curve, span, p, tracer.tol, budget, stop)?
                }
                None => false,
            };
        }
        if at_ends && parallel(tracer, k, edge)? {
            *slot = Some(FarEdge::Known);
            continue;
        }
        let mut all = true;
        for t in far_edge_samples(tracer, face, [lo, hi], budget, stop)? {
            let p = station_like(tracer, first, t, budget, stop)?
                .as_ref()
                .and_then(foot);
            if far(p, budget)?.is_none() {
                all = false;
                break;
            }
        }
        *slot = all.then_some(FarEdge::Sampled);
    }
    Ok(out)
}

/// How a rail is known to lie along its face's far edge ([`along_far_edge`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FarEdge {
    /// By the rail's and the edge's kinds: their distance is known all along.
    Known,
    /// By feet at samples of the run.
    Sampled,
}

/// Whether the rail on support `k` and the far edge `edge` are at a distance known from their
/// feet at the run's two ends and one between: both lines (a held distance from a line on a
/// plane; the distance from a line's segment is convex along another), or both circles about
/// one axis (from a circle, on a plane square to its axis or a cylinder about it).
fn parallel(tracer: &Tracer<'_>, k: usize, edge: EdgeId) -> Result<bool, TraceError> {
    let (far, _) = curve_of(tracer.body, edge)?;
    let Some(wall) = tracer.blend.supports().get(k).map(Support::surface) else {
        return Ok(false);
    };
    let Some(own) = tracer.blend.spine().single() else {
        return Ok(false);
    };
    let one_axis = |a: &Frame, b: &Frame| {
        let (z, off) = (a.z().as_vec(), b.origin() - a.origin());
        z.cross(b.z().as_vec()).length() <= EFF_ZERO && z.cross(off).length() <= EFF_ZERO
    };
    Ok(match (own, far, wall) {
        (Curve::Line(_), Curve::Line(_), Surface::Plane(_)) => true,
        (Curve::Circle(a), Curve::Circle(b), Surface::Plane(w)) => {
            one_axis(a.frame(), b.frame())
                && a.frame()
                    .z()
                    .as_vec()
                    .cross(w.frame().z().as_vec())
                    .length()
                    <= EFF_ZERO
        }
        (Curve::Circle(a), Curve::Circle(b), Surface::Cylinder(w)) => {
            one_axis(a.frame(), b.frame()) && one_axis(a.frame(), w.frame())
        }
        _ => false,
    })
}

/// The blend's station at `t`, its feet sought where `first`'s would stand there: the same
/// chord from the spine's point, into the same side of each support (its natural normal across
/// the spine's tangent). Sought from the spine's own point, a held length has no direction to
/// grow in, and Newton settled on a foot beside the edge. `None` where it does not solve.
fn station_like(
    tracer: &Tracer<'_>,
    first: &Station,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Station>, TraceError> {
    let mut seeds = [Point2::ORIGIN; 2];
    let each = tracer.blend.supports().iter().zip(first.feet());
    for (slot, (support, foot)) in seeds.iter_mut().zip(each) {
        let s = support.surface();
        let mut invert = |p: Point3, near: Option<Point2>| {
            budget.charge(1)?;
            match s.invert(p, near, None, budget, stop) {
                Ok(inv) => Ok(Some(inv.foot().at)),
                Err(scx_surface::SurfaceError::Exhausted(x)) => Err(TraceError::Exhausted(x)),
                Err(scx_surface::SurfaceError::Stopped) => Err(TraceError::Stopped),
                Err(_) => Ok(None),
            }
        };
        let mut from_edge = |t: f64| -> Result<Option<(Point3, Point2, Vec3)>, TraceError> {
            let c = tracer.blend.spine().jet::<1>(t, Approach::Above);
            let Some(uv) = invert(c.point, None)? else {
                return Ok(None);
            };
            let across = s.normal(uv, ABOVE).map(|n| n.as_vec().cross(c.d[0]));
            Ok(across
                .filter(|a| a.length() > 0.0 && a.length().is_finite())
                .map(|a| (c.point, uv, a / a.length())))
        };
        let (Some((p0, _, w0)), Some((p, uv, w))) = (from_edge(first.t())?, from_edge(t)?) else {
            return Ok(None);
        };
        let chord = foot - p0;
        let side = if chord.dot(w0) < 0.0 { -1.0 } else { 1.0 };
        let Some(at) = invert(p + w * (side * chord.length()), Some(uv))? else {
            return Ok(None);
        };
        *slot = at;
    }
    budget.charge(1)?;
    Ok(tracer.blend.station_from(t, seeds).ok())
}

/// Whether `p` lies within `tol` of `curve` over `span`; not where its inversion is refused.
fn near_run(
    curve: &Curve,
    span: [f64; 2],
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let runs = [(curve, Extent1d::new(span[0], span[1]), ())];
    match crate::geom::nearest_run(runs, p, budget, stop) {
        Ok(n) => Ok(n.nearest.is_some_and(|(d, ())| d <= tol)),
        Err(Halt::Exhausted(x)) => Err(TraceError::Exhausted(x)),
        Err(Halt::Stopped) => Err(TraceError::Stopped),
    }
}

/// The spine parameters inside `(lo, hi)` [`along_far_edge`] reads a foot at: beside each end and
/// break (knot) of `face`'s edges other than the blended one, by the spine's nearest point, and
/// at three more between each two and between them and the run's ends.
fn far_edge_samples(
    tracer: &Tracer<'_>,
    face: FaceId,
    [lo, hi]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, TraceError> {
    let own = tracer.blend.spine().own();
    let over = Extent1d::new(lo, hi);
    let mut breaks = vec![lo, hi];
    let edges = (tracer.body.face(face).into_iter()).flat_map(|f| {
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| u.record().edge)
    });
    for x in edges.filter(|x| *x != tracer.edge) {
        let Ok((curve, [a, b])) = curve_of(tracer.body, x) else {
            continue;
        };
        let mut at = vec![a, b];
        if let Curve::Nurbs(n) = curve {
            at.extend(n.knots().iter().copied().filter(|k| a < *k && *k < b));
        }
        for s in at {
            budget.charge(1)?;
            match own.invert_within(curve.point(s), over.as_ref(), budget, stop) {
                Ok(inv) => breaks.push(inv.foot().at),
                Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                Err(_) => {}
            }
        }
    }
    breaks.retain(|t| lo <= *t && *t <= hi);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let ends = breaks.iter().zip(breaks.iter().skip(1));
    Ok(ends
        .flat_map(|(&a, &b)| [a, 0.75 * a + 0.25 * b, 0.5 * (a + b), 0.25 * a + 0.75 * b])
        .filter(|t| *t > lo)
        .collect())
}

/// Row `PF3798`: whether `foot`, the foot on `reading.faces[k]` that the face's region tells
/// outside, lies within the tracer's tolerance of an edge of that face that runs on smoothly
/// into the face beyond ([`neighbour::smooth_neighbours`]), so on the face. There the ball
/// touches the face beyond at the same point with the same normal, and the side is on its
/// face, not rolled over: the pin's `tangent_rollover_supports` rolls a side over a smooth
/// far edge only where its contact lies past that edge by more than the body's tolerance.
/// The crease round of the #3553 plate at 0.4 (the ball touching the strip of the r 1 round
/// exactly at the strip's smooth edge with the side wall) has every middle foot on that
/// edge, a few rounding errors outside on the corner tori: read off, its whole chain went
/// to the overflow and was refused (`Crowded`), where the pin traces it on the strip and
/// takes the strip whole. A foot so near a sharp edge stays off, the overflow's, as before
/// (pt-4c10d463, [`on_boundary`]).
/// perf: one nearest-edge read per foot read outside, and the face's smooth neighbours only
/// where that edge lies within the tolerance (row PF3798)
fn on_smooth_seam(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    k: usize,
    foot: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (Some(&face), Some(&other)) = (reading.faces.get(k), reading.faces.get(1 - k)) else {
        return Ok(false);
    };
    let Some(seam) = edge_within(tracer.body, face, foot, tracer.tol, budget, stop)? else {
        return Ok(false);
    };
    let smooth = neighbour::smooth_neighbours(tracer, face, other, budget, stop)?;
    Ok(smooth.iter().any(|(e, _)| *e == seam))
}

/// Row `PF1171`: whether the centre curve of a ball rolled on `supports` along `curve` is a
/// line along `curve`'s, decided from their kinds: the supports a prismatic pair (two planes,
/// a plane and a cylinder on an axis parallel to it, two cylinders on parallel axes:
/// [`crate::tangent_roll::prismatic_direction`]) and the edge, on both, a line (so along
/// their common direction: a line on a cylinder is a ruling). Every offset of such a pair is
/// a pair along the same direction, so the offsets meet in lines along it. The edge's own spine then has the centre curve's normal
/// planes, and a run on it is the closed-form cylinder.
fn centre_is_edge_line(curve: &Curve, supports: &[Support; 2]) -> bool {
    let [a, b] = supports;
    matches!(curve, Curve::Line(_))
        && crate::tangent_roll::prismatic_direction(a.surface(), b.surface()).is_some()
}

/// Row `PF1087`: whether a foot of `first` is off its face ([`feet_off`]) across a smooth
/// seam of that face, the face's edge nearest the foot meeting the face beyond tangentially:
/// the ball rolls over that seam onto the face beyond part way along the link, the pin's
/// tangent hit (`Recovery::segments`), which the roll-on pieces build where the run crosses
/// it. A foot off across a sharp edge is the overflow's, as before.
fn rolls_across(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    first: &Station,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(face) = feet_off(tracer, reading, first, reach, false, budget, stop)? else {
        return Ok(false);
    };
    let k = usize::from(reading.faces.first() != Some(&face));
    let (Some(&foot), Some(&other), Some(f)) = (
        first.feet().get(k),
        reading.faces.get(1 - k),
        tracer.body.face(face),
    ) else {
        return Ok(false);
    };
    // the face's edge nearest the foot, by its distance to the edge itself (PF1507)
    let runs = f.loops().flat_map(scx_brep::Loop::uses).filter_map(|u| {
        let x = u.record().edge;
        match tracer.body.edge(x).map(scx_brep::Edge::shape) {
            Some(scx_brep::EdgeShape::Curve { curve, interval }) => {
                Some((curve, Some(*interval), x))
            }
            _ => None,
        }
    });
    let nearest = match crate::geom::nearest_run(runs, foot, budget, stop) {
        Ok(n) => n,
        Err(Halt::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(Halt::Stopped) => return Err(TraceError::Stopped),
    };
    // an edge of the face with no foot is not passed over: the seam is not known (PF1507)
    if nearest.skipped {
        return Err(TraceError::NoFoot {
            edge: tracer.edge,
            face,
        });
    }
    let Some((_, seam)) = nearest.nearest else {
        return Ok(false);
    };
    let smooth = neighbour::smooth_neighbours(tracer, face, other, budget, stop)?;
    Ok(smooth.iter().any(|(e, _)| *e == seam))
}

/// Row `PF2222`: whether `foot`, a point on `face`'s surface that the face's region tells
/// outside, lies within the tracer's tolerance of the face's boundary, so on it. Asked only
/// of a station at an end of the edge ([`feet_off`]'s `at_end`), where a foot on the
/// boundary is the usual case: an end face's cut runs through the end's section there
/// (pt-11f84741: at the strip's open back end the section's foot on the slanted face lies on
/// that face's edge with the back face, and is read 5.2e-13 outside). The region read at a
/// point tells a point a few rounding errors past the boundary outside; its distance to the
/// face's edges, each by its distance to the edge itself ([`crate::geom::nearest_run`]),
/// tells it on. An edge whose inversion is refused is passed over, so such a foot stays
/// outside. A middle station's foot on the boundary stays off its face, the overflow's, as
/// before (pt-4c10d463: a plate's top rounded by its thickness, every foot on the bottom
/// edge, which the run started off the middle builds; row `PF2664` keeps a lone edge's
/// so, [`middle_on_boundary`]).
fn on_boundary(
    tracer: &Tracer<'_>,
    face: FaceId,
    foot: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    foot_on_boundary(tracer.body, face, foot, tracer.tol, budget, stop)
}

/// Whether `foot` lies within `tol` of an edge of `face`, each by its distance to the edge
/// itself ([`crate::geom::nearest_run`]); an edge whose inversion is refused is passed over.
fn foot_on_boundary(
    body: &Brep,
    face: FaceId,
    foot: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    edge_within(body, face, foot, tol, budget, stop).map(|x| x.is_some())
}

/// The edge of `face` nearest `foot`, where it lies within `tol` of `foot`, each edge by its
/// distance to the edge itself ([`crate::geom::nearest_run`]); an edge whose inversion is
/// refused is passed over.
pub(crate) fn edge_within(
    body: &Brep,
    face: FaceId,
    foot: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, TraceError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let runs = f.loops().flat_map(scx_brep::Loop::uses).filter_map(|u| {
        let x = u.record().edge;
        match body.edge(x).map(scx_brep::Edge::shape) {
            Some(scx_brep::EdgeShape::Curve { curve, interval }) => {
                Some((curve, Some(*interval), x))
            }
            _ => None,
        }
    });
    let nearest = match crate::geom::nearest_run(runs, foot, budget, stop) {
        Ok(n) => n,
        Err(Halt::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(Halt::Stopped) => return Err(TraceError::Stopped),
    };
    Ok(nearest.nearest.filter(|(d, _)| *d <= tol).map(|(_, x)| x))
}

/// Row `PF1087`: the first open end of `[ta, tb]`, or of a link joined at both ends either end
/// (row `PF1495`: an inner link of a chain whose rail leaves its face partway), whose section
/// in the edge's own plane there, solved from the edge's own point there, has both feet on
/// their faces, with those feet: where the trace starts on the centre curve, as the pin traces
/// each edge from its end sections, joined or not (`c3_trace_start`). `None` where neither
/// end has one. Decided from the ends in a fixed order, each section asked once (not a retry:
/// a start chosen from where the feet lie, as `started`'s candidate stations).
fn end_on_faces(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    ends: [f64; 2],
    joins: [Option<VertexId>; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, [Point2; 2])>, TraceError> {
    // the open ends; a link joined at both ends (an inner link of an open chain), its joined
    // ends (the pin traces each edge from its end sections, joined or not: `c3_trace_start`;
    // row PF1495, the partly rim round). A link with an open end keeps to it: its joined end
    // is the neighbouring link's to reach
    let inner = joins.iter().all(Option::is_some);
    let at = ends
        .into_iter()
        .zip(joins)
        .filter_map(|(t, join)| (inner || join.is_none()).then_some(t));
    for t in at {
        let here = read(tracer.body, tracer.edge, t, budget, stop)?;
        if here.faces != reading.faces {
            continue;
        }
        budget.charge(1)?;
        let Ok(station) = tracer.blend.station_from(t, here.uv) else {
            continue;
        };
        if feet_off(tracer, &here, &station, reach, true, budget, stop)?.is_none() {
            return Ok(Some((t, station.uv())));
        }
    }
    Ok(None)
}

/// What the first station `first` at `tm` refuses before it is told against the faces: a
/// face curving tighter toward the ball than its offset off it ([`TraceError::TooTight`],
/// one over its curvature there the radius that works, the size named from it by [`run`]:
/// [`TightZone::name`], row PF5624),
/// and past the ball's regularity a rail on the far side of its arc's axis, no blend of the
/// edge (the pin's `RailPastAxis`, #2546).
fn first_reads(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    tm: f64,
    first: &FeetNear,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TraceError> {
    let e = tracer.edge;
    // a chamfer held from the edge has no point standing off its faces (row PF4992): its feet
    // are solved alone, and no offset can be tighter than a face
    let held_from_edge = matches!(tracer.blend.size(), DefSize::Chords(_));
    for (k, face) in reading.faces.iter().enumerate() {
        if held_from_edge {
            break;
        }
        let surface = tracer.face(k)?.surface();
        let uv = first.uv.get(k).copied().unwrap_or(Point2::ORIGIN);
        let foot = first.feet.get(k).copied().unwrap_or(reading.p);
        let offset = first.offsets.get(k).copied().unwrap_or(0.0);
        let kk = curvature_toward(surface, uv, first.centre - foot);
        if 1.0 - offset * kk < -FOCAL {
            return Err(TraceError::TooTight {
                edge: e,
                face: *face,
                offset,
                fits: 1.0 / kk,
                below: None,
                sampled: Some(Owed::BallNotEnclosed),
            });
        }
    }
    if let Some(rail) = crate::meridian::rail_below_resolution(
        tracer.body,
        e,
        &tracer.blend,
        tm,
        tracer.tol,
        budget,
        stop,
    )? && rail.past_axis
    {
        return Err(TraceError::RailPastAxis {
            edge: e,
            fits: rail.fits,
        });
    }
    Ok(())
}

/// The march of `tracer`'s blend both ways from its first station at `tm` to `lims` (or the
/// joins), its first feet within `reach` of the edge, and the run it traces from the first
/// station `first` ([`first_station`]); `seeds` stand for a rail with no traced curve.
#[allow(clippy::too_many_arguments)]
fn march_run<R: Reach>(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    tm: f64,
    first: Station,
    seeds: [Point2; 2],
    [lims, [reach, along_reach], caps]: [[f64; 2]; 3],
    (joins, plain): ([Option<VertexId>; 2], [bool; 2]),
    size: DefSize,
    section: Section,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<R::Out, TraceError> {
    let e = tracer.edge;
    let [start_join, end_join] = joins;
    let [s0, s1] = tracer.blend.supports();
    first_reads(tracer, reading, tm, &first.near(), budget, stop)?;
    // the contact read before it is told against the faces (row `PF996`)
    if let Some(out) = R::solved(reading.faces, first, &tracer.blend) {
        return Ok(out);
    }
    // a station at an end of the edge (row PF2222): a foot on the boundary there is on
    let at_end = tracer.edge_t.contains(&tm);
    if let Some(face) = feet_off(tracer, reading, &first, reach, at_end, budget, stop)? {
        return Err(TraceError::StartsOutside { edge: e, face });
    }
    // the first station is on both faces: a trace that asks no more ends here (row `PF987`)
    if let Some(out) = R::first_on() {
        return Ok(out);
    }
    budget.charge(1)?;
    let mut start_joint = None;
    // the first station on a knot line, or within its rate probe of one: the march leaves
    // the joint there both ways, on the far piece forward and the near piece back
    // (research 80, `BL45c` decision 3)
    // a march its box test would hold far under the rails' own steps is the pin's sampled
    // trace from its first knot (row `BB1b`)
    let contracted;
    let (tracer, knot) = match tracer.rail_knot(&first, Approach::Above) {
        Ok(k0) if tracer.contracted(&k0) => {
            contracted = Tracer {
                blend: tracer.blend.clone(),
                sampled: Some(Owed::TraceContraction),
                sides: tracer.sides.clone(),
                ..*tracer
            };
            let knot = contracted.rail_knot(&first, Approach::Above);
            (&contracted, knot)
        }
        knot => (tracer, knot),
    };
    let (k0, start) = match knot {
        Ok(k0) => {
            let line = k0.rate_knot_line().and_then(|_| {
                let r = 0.5 * JOINT_REACH;
                tracer.blend.crossed_line(k0.ahead(-r), k0.ahead(r))
            });
            let tc = line.map_or(tm, |l| {
                let i = 2 * l.support + usize::from(l.axis == ParamAxis::V);
                let (x, v) = (
                    k0.x().get(i).copied().unwrap_or(f64::NAN),
                    k0.velocity().get(i).copied().unwrap_or(f64::NAN),
                );
                let lead = (l.knot - x) / v;
                if lead.abs() <= JOINT_REACH {
                    tm + lead
                } else {
                    tm
                }
            });
            (Some(k0), line.map(|l| (l, tc, k0.ahead(tc - tm), None)))
        }
        Err(cause @ RailError::KnotLine { .. }) => {
            let near = |x: Ivl, m: f64| {
                let r = (x.hi - x.lo).max(1e-9 * (1.0 + m.abs()));
                [m - r, m + r]
            };
            let [p, q] = first.uv();
            let [u1, v1, u2, v2] = first.proved();
            let ([a0, b0], [a1, b1], [a2, b2], [a3, b3]) =
                (near(u1, p.x), near(v1, p.y), near(u2, q.x), near(v2, q.y));
            let line = tracer
                .blend
                .crossed_line(
                    [Point2::new(a0, a1), Point2::new(a2, a3)],
                    [Point2::new(b0, b1), Point2::new(b2, b3)],
                )
                .ok_or(TraceError::Rail { edge: e, cause })?;
            (None, Some((line, tm, first.uv(), Some(cause))))
        }
        Err(cause) => return Err(TraceError::Rail { edge: e, cause }),
    };
    // a first station on a knot line the rails do not cross to first order (row PF5537,
    // [`Blend::runs_along`]): no joint is provable there, and the run is the pin's sampled
    // trace on the whole supports from its first knot, its stations read across the line
    // in `f64` as the pin's are; it owes the proof ([`Owed::TraceAlongKnot`])
    let along = match start {
        Some((line, tc, seed, _)) if !tracer.sampled() => {
            budget.charge(4)?;
            tracer.blend.runs_along(line, tc, seed)
        }
        _ => false,
    };
    let along_line;
    let (tracer, k0, start) = if along {
        along_line = Tracer {
            blend: tracer.blend.clone(),
            sampled: Some(Owed::TraceAlongKnot),
            sides: tracer.sides.clone(),
            ..*tracer
        };
        let k0 = along_line
            .rail_knot(&first, Approach::Above)
            .map_err(|cause| TraceError::Rail { edge: e, cause })?;
        (&along_line, Some(k0), None)
    } else {
        (tracer, k0, start)
    };
    let joint = match start {
        Some((line, tc, seed, cause)) => {
            budget.charge(6)?;
            match (tracer.blend.rail_joint(line, tc, seed, 1.0), cause) {
                (Ok(joint), _) => Some(joint),
                (Err(_), Some(cause)) => return Err(TraceError::Rail { edge: e, cause }),
                // the march from the first knot meets the line as any knot's would
                (Err(_), None) => None,
            }
        }
        None => None,
    };
    let (fwd, bwd) = match (joint, k0) {
        (Some(joint), _) => {
            if tracer.folds(&joint.near_knot) || tracer.folds(&joint.far_knot) {
                return Err(TraceError::Folds { edge: e, t: tm });
            }
            start_joint = Some(joint.net);
            let ahead = tracer.on(joint.far, joint.far_end);
            let back = tracer.on(joint.near, joint.near_end);
            (
                ahead.march(
                    &joint.far_knot,
                    1.0,
                    lims[1],
                    end_join,
                    plain[1],
                    budget,
                    stop,
                )?,
                back.march(
                    &joint.near_knot,
                    -1.0,
                    lims[0],
                    start_join,
                    plain[0],
                    budget,
                    stop,
                )?,
            )
        }
        (None, Some(k0)) => {
            if tracer.folds(&k0) {
                return Err(TraceError::Folds { edge: e, t: tm });
            }
            // row PF4468: the trace the caller samples starts at its one vanishing end and
            // runs away from it to the other, as the pin's ([`Tracer::start_at_tangent_end`]);
            // row PF5800: a link vanishing at both starts at its end's, as the pin's
            // (`c3_trace_start` reverses its through points where the last is a tangent point),
            // and its march closes on its start's ([`Tracer::march`])
            let toward = match tracer.vanish {
                [Some(_), None] if tracer.knots_by_newton() => Some(-1.0),
                [None | Some(_), Some(_)] if tracer.knots_by_newton() => Some(1.0),
                _ => None,
            };
            let start = match toward {
                Some(d) => {
                    // no first step from the end holds: the trace does not start there, and
                    // none runs toward it (the end's system is singular)
                    let Some(s) = tracer.start_at_tangent_end(&k0, d, budget, stop)? else {
                        let t = tracer.vanishes(d).unwrap_or(tm);
                        return Err(TraceError::TangentEnd { edge: e, t });
                    };
                    Some((d, s))
                }
                None => None,
            };
            if let Some((d, (k, close))) = start {
                let ended = Leg {
                    spans: Vec::new(),
                    exits: [None, None],
                    reached: close.t()[1],
                    out: false,
                    joints: Vec::new(),
                    close: Some(close),
                    stall: None,
                    exit_past_end: false,
                    valleys: Vec::new(),
                    handed: false,
                    clear: [close.t()[1]; 2],
                };
                let i = usize::from(d < 0.0);
                let (limit, join, plain) = (
                    lims.get(i).copied().unwrap_or(tm),
                    joins.get(i).copied().flatten(),
                    plain.get(i).copied().unwrap_or(false),
                );
                let away = tracer.march(&k, -d, limit, join, plain, budget, stop)?;
                if d > 0.0 {
                    (ended, away)
                } else {
                    (away, ended)
                }
            } else {
                let fwd = tracer.march(&k0, 1.0, lims[1], end_join, plain[1], budget, stop)?;
                let bwd = tracer.march(&k0, -1.0, lims[0], start_join, plain[0], budget, stop)?;
                (fwd, bwd)
            }
        }
        (None, None) => return Err(TraceError::Stopped),
    };

    let mut spans: Vec<RailSpan> = bwd.spans.iter().rev().copied().collect();
    spans.extend(fwd.spans.iter().copied());
    let joints: Vec<NetJoint> = bwd
        .joints
        .iter()
        .rev()
        .chain(start_joint.iter())
        .chain(fwd.joints.iter())
        .copied()
        .collect();
    let vanish = |leg: &Leg, i: usize| {
        leg.close
            .and_then(|_| tracer.vanish.get(i).copied().flatten())
    };
    let end_of = |leg: &Leg, j: usize, join: Option<VertexId>, i: usize| -> (f64, TraceEnd) {
        match leg.exits.get(j).copied().flatten() {
            Some(bracket) => (bracket[1], TraceEnd::Boundary { bracket }),
            None if let Some((t, vertex)) = vanish(leg, i) => (t, TraceEnd::Vanishes { vertex }),
            None if let (Some(vertex), false) =
                (tracer.zeros.get(i).copied().flatten(), leg.out) =>
            {
                (leg.reached, TraceEnd::Vanishes { vertex })
            }
            None => match (join, leg.out) {
                (Some(vertex), false) => (leg.reached, TraceEnd::Join { vertex }),
                _ => (leg.reached, TraceEnd::RunsOut { t: leg.reached }),
            },
        }
    };
    let mut rails = [[tm; 2]; 2];
    let mut ends = [[TraceEnd::RunsOut { t: tm }; 2]; 2];
    let mut curves = Vec::with_capacity(2);
    for (j, (run, end)) in rails.iter_mut().zip(ends.iter_mut()).enumerate() {
        let (lo, e0) = end_of(&bwd, j, start_join, 0);
        let (hi, e1) = end_of(&fwd, j, end_join, 1);
        *run = [lo, hi];
        *end = [e0, e1];
        let seed = seeds.get(j).copied().unwrap_or(Point2::ORIGIN);
        let c = match rail_curve_closed(&spans, &own_closes(&[bwd.close, fwd.close], [e0, e1]), j) {
            Some(c) => c,
            None => placeholder(seed)?,
        };
        curves.push(c);
    }
    let [c0, c1] =
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let blend = Blend::new(
        [s0.with_rail(c0), s1.with_rail(c1)],
        tracer.blend.spine().clone(),
        size,
        section,
    )
    .map_err(|cause| TraceError::Blend { cause })?
    .narrowing_as(&tracer.blend);
    // beside the edge itself no foot has rolled off a face ([`held_past_end`])
    let feet_on = (reading.faces, [None; 2]);
    let read = [bwd.clear, fwd.clear];
    chord_clear(&blend, feet_on, &spans, (rails, read), tracer, budget, stop)?;
    let exact = blend.exact();
    let grown = room::grown(tracer.body, e, reading.faces, &blend, [reach, along_reach]);
    let periods = room::periods(&blend);
    let wedge_unkept = tracer.sides.unkept(&spans);
    Ok(R::ran(Run {
        pieces: e.into(),
        faces: reading.faces,
        blend,
        spans,
        rails,
        ends,
        exact,
        closed: None,
        joints,
        closes: [bwd.close, fwd.close],
        past: tracer.past,
        // row PF1992: a held chamfer's rail read along its face's far edge by samples has no
        // certified twin, for want of the same enclosure
        sampled: tracer.sampled.or_else(|| {
            (tracer.far_edge.contains(&Some(FarEdge::Sampled))).then_some(Owed::ChamferAlong)
        }),
        exits: tracer.exits,
        exit_past_end: tracer
            .exit_past_end
            .filter(|_| bwd.exit_past_end || fwd.exit_past_end),
        wedge_unkept,
        met_along: [None; 2],
        fold: tracer.fold,
        rim: tracer.rim,
        on_meeting: tracer.on_meeting,
        proofs: tracer.proofs,
        lims,
        room: Some(room::Room {
            caps,
            grown,
            periods,
        }),
        held_at: None,
        tol: tracer.tol,
        swapped: tracer.swapped,
        ruled: tracer.ruled,
        continued: tracer.continued,
        stalls: [bwd.stall, fwd.stall],
        handed: [bwd.handed, fwd.handed],
        rolls_on: tracer.runs_out,
        chain_on: joins.map(|j| j.is_some()),
        retried: None,
        grown: false,
        join_cuts: [None; 2],
        feet: [None; 2],
        cones: [None; 2],
        radial: [false; 2],
        stations: Vec::new(),
        contacts: Vec::new(),
        folds: None,
        seam_crosses: [None; 2],
        sheet_exits: [[None, None], [None, None]],
        valleys: bwd
            .valleys
            .iter()
            .rev()
            .chain(&fwd.valleys)
            .map(|v| v.1)
            .collect(),
        seam_station: None,
        creased: tracer.creased,
    }))
}

/// Row `PF6641`: that the chord of a chamfer held from the edge ([`DefSize::Chords`]) is clear of
/// both faces' sections short of its feet ([`chord_clear_at`]), at every knot of `spans` where
/// both rails run (`rails`) beside the edge itself, and at the two ends of that stretch, but for
/// those its marches read as they went (`read`, [`Leg::clear`]). A run past the edge's end is not
/// asked: what the body keeps of it lies beside the next link, whose own run is asked there.
///
/// perf: two sections read once more at each knot (ten points each), beside the dozen or more
/// Newton reads there.
///
/// # Errors
///
/// [`chord_clear_at`]'s, at the first knot that has one.
fn chord_clear(
    blend: &Blend,
    feet_on: ([FaceId; 2], [Option<FaceId>; 2]),
    spans: &[RailSpan],
    (rails, read): ([[f64; 2]; 2], [[f64; 2]; 2]),
    tracer: &Tracer<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TraceError> {
    if !blend.held_along() {
        return Ok(());
    }
    let [[a0, z0], [a1, z1]] = rails;
    let [ta, tb] = tracer.edge_t;
    let lo = a0.max(a1).max(ta.min(tb));
    let hi = z0.min(z1).min(ta.max(tb));
    let starts = spans.iter().map(|s| {
        let [[p, ..], [q, ..]] = s.controls();
        (s.t()[0], [p, q])
    });
    let end = spans.last().map(|s| {
        let [[.., p], [.., q]] = s.controls();
        (s.t()[1], [p, q])
    });
    // the stretch's own ends, between two knots where a rail or the edge ends there
    let own = |t: f64| {
        let on = spans.iter().find(|s| {
            let [a, b] = s.t();
            a < t && t < b
        })?;
        Some((t, on.controls().map(|c| on_cubic(c, on.t(), t))))
    };
    let mut knots: Vec<_> = starts
        .chain(end)
        .filter(|(t, _)| (lo..=hi).contains(t))
        .collect();
    if lo < hi {
        knots.splice(0..0, own(lo));
        knots.extend(own(hi));
    }
    let tol = tracer.tol;
    // row PF5703 (ruling D75): a chamfer narrows only on the stretch that runs into an end its
    // faces turn tangent at, so between two stations at full width it may not
    let narrowed: Vec<bool> = (knots.iter())
        .map(|&(t, uv)| blend.narrowed(t, uv, tol))
        .collect();
    let [from_lo, from_hi] = blend.narrows();
    let below = narrowed.iter().take_while(|n| from_lo && **n).count();
    let above = (narrowed.iter().rev())
        .take_while(|n| from_hi && **n)
        .count();
    let done = |&[from, to]: &[f64; 2], t: f64| t != from && (t - from) * (to - t) >= 0.0;
    let into = |k: usize| k < below || k + above >= knots.len();
    for (k, (t, uv)) in knots.iter().copied().enumerate() {
        if narrowed.get(k) == Some(&true) && !into(k) {
            let on = blend.touched(t, uv, tol);
            return Err(TraceError::ChordCrosses {
                edge: tracer.edge,
                face: on.and_then(|k| feet_on.0.get(k).copied()),
                t,
                fits: None,
            });
        }
        if read.iter().any(|r| done(r, t)) {
            continue;
        }
        // at the edge's own end a chord that touches a face at its foot is clear: the sections
        // short of it are, and past it stands another edge's chamfer, one cut where it starts to
        // narrow by the wedge's limit starting from that touch (row PF1992)
        let ends;
        let blend = if tracer.edge_t.contains(&t) {
            ends = blend.clone().narrowing_to([true; 2]);
            &ends
        } else {
            blend
        };
        match chord_clear_at(blend, tracer.edge, feet_on, (t, uv), tol, budget, stop) {
            Err(TraceError::ChordCrosses { edge, face, t, .. }) => {
                let fits = widest_clear(blend, &knots, tol, budget, stop)?;
                return Err(TraceError::ChordCrosses {
                    edge,
                    face,
                    t,
                    fits,
                });
            }
            cleared => cleared?,
        }
    }
    Ok(())
}

/// The point at `t` of the cubic of controls `c` over `[a, b]`.
fn on_cubic(c: [Point2; 4], [a, b]: [f64; 2], t: f64) -> Point2 {
    let s = (t - a) / (b - a);
    let [p, q, r, z] = c;
    let (p, q, r) = (p + (q - p) * s, q + (r - q) * s, r + (z - r) * s);
    let (p, q) = (p + (q - p) * s, q + (r - q) * s);
    p + (q - p) * s
}

/// The first distance of the widest chamfer in `blend`'s proportion whose chord is clear at each
/// of `knots`: at each the chord brought to touch a face at its foot (the narrowing of
/// [`Blend::narrowing_to`], here only to name a size), the least of them less `tol`, as a chord
/// that touches is not clear. `None` where the chord meets a face elsewhere than at its foot, or
/// a station does not solve.
///
/// # Errors
///
/// The budget's and the stop's.
fn widest_clear(
    blend: &Blend,
    knots: &[(f64, [Point2; 2])],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let DefSize::Chords([ask, _]) = blend.size() else {
        return Ok(None);
    };
    let limited = blend.clone().narrowing_to([true; 2]);
    let mut widest = ask.mm();
    for &(t, uv) in knots {
        budget.charge(1)?;
        let Ok(s) = limited.station_from(t, uv) else {
            return Ok(None);
        };
        match limited.chord_crosses(t, s.uv(), tol, budget, stop) {
            Ok(None) => {}
            Ok(Some(_)) | Err(ChordError::Station(_)) => return Ok(None),
            Err(ChordError::Exhausted(e)) => return Err(TraceError::Exhausted(e)),
            Err(ChordError::Stopped) => return Err(TraceError::Stopped),
        }
        let Some([l, _]) = limited.held_lengths_at(t, s.uv()) else {
            return Ok(None);
        };
        widest = widest.min(l);
    }
    let fits = widest - tol;
    Ok((fits > 0.0 && widest < ask.mm()).then_some(fits))
}

/// [`chord_clear`] at the station at `t` with its feet at `uv`, on `faces`; `rolled` are the faces
/// they rolled off, where one did.
///
/// # Errors
///
/// [`TraceError::ChordCrosses`] on the face of the leg not cleared; [`TraceError::Station`] where
/// a section does not read; the budget's and the stop's.
fn chord_clear_at(
    blend: &Blend,
    edge: EdgeId,
    (faces, rolled): ([FaceId; 2], [Option<FaceId>; 2]),
    (t, uv): (f64, [Point2; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TraceError> {
    let crossed = blend
        .chord_crosses(t, uv, tol, budget, stop)
        .map_err(|cause| match cause {
            ChordError::Station(cause) => TraceError::Station { edge, cause },
            ChordError::Exhausted(e) => TraceError::Exhausted(e),
            ChordError::Stopped => TraceError::Stopped,
        })?;
    let Some(at) = crossed else {
        return Ok(());
    };
    let face = match at.rolled_off {
        0 => faces.get(at.support).copied(),
        1 => rolled.get(at.support).copied().flatten(),
        // of a chain of faces rolled off only the last is known here
        _ => None,
    };
    Err(TraceError::ChordCrosses {
        edge,
        face,
        t,
        fits: None,
    })
}

/// Another lead is read part way ([`one_lead`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Switches;

/// The face rolled off, of `leads`, that a section reads past `joint` out to `to`
/// ([`scx_surface::blend::Support::lead_at`]: the first that holds), `None` where it reads none.
/// [`Switches`] where it is not the same one throughout: which one holds changes only where a
/// lead begins or ends, so it is read at each such parameter inside the stretch, at `to`, and on
/// each open cell between two of them: the first lead that holds on the whole cell, read from
/// where the leads begin and end, since a cell of neighbouring numbers has no number inside it.
fn one_lead(
    leads: &[scx_surface::blend::RolledOff],
    joint: f64,
    to: f64,
) -> Result<Option<&scx_surface::blend::RolledOff>, Switches> {
    let at = |t: f64| leads.iter().position(|l| l.holds(t));
    let (lo, hi) = (joint.min(to), joint.max(to));
    let mut cuts: Vec<f64> = leads
        .iter()
        .flat_map(|l| l.on.into_iter().flatten())
        .filter(|j| lo < *j && *j < hi)
        .collect();
    let first = at(to);
    if cuts.iter().any(|&j| at(j) != first) {
        return Err(Switches);
    }
    cuts.extend([lo, hi]);
    cuts.sort_by(f64::total_cmp);
    let on_cell = |a: f64, b: f64| {
        leads.iter().position(|l| {
            let [lo, hi] = l.on;
            lo.is_none_or(|j| j <= a) && hi.is_none_or(|j| j >= b)
        })
    };
    let between = |w: &[f64]| match w {
        [a, b] if a < b => on_cell(*a, *b) == first,
        _ => true,
    };
    cuts.windows(2)
        .all(between)
        .then(|| first.and_then(|k| leads.get(k)))
        .ok_or(Switches)
}

/// Row PF5338: the valleys of `run` with those of `leg`, which runs on past its end `end`,
/// up the spine.
fn valleys_on(run: &Run, leg: &Leg, end: usize) -> Vec<Valley> {
    let own = run.valleys.iter().copied();
    let on = leg.valleys.iter().map(|v| v.1);
    if end == 0 {
        on.rev().chain(own).collect()
    } else {
        own.chain(on).collect()
    }
}

/// How far a span from `a` to `b` reaches: the farthest either foot moves along it.
fn reach(a: &RailKnot, b: &RailKnot) -> f64 {
    a.near()
        .feet
        .iter()
        .zip(b.near().feet)
        .map(|(p, q)| (q - *p).length())
        .fold(0.0, f64::max)
}

/// The closing pieces a rail runs on over: a leg's where the rail vanishes at its end.
fn own_closes(closes: &[Option<TangentClose>; 2], ends: [TraceEnd; 2]) -> Vec<TangentClose> {
    closes
        .iter()
        .copied()
        .zip(ends)
        .filter_map(|(close, end)| match end {
            TraceEnd::Vanishes { .. } => close,
            _ => None,
        })
        .collect()
}

/// Whether the crease of `e` runs on past its end at the parameter `t` into another edge, the faces
/// of both tangent there, or dies out there in a smooth body ([`crate::plan::runs_on_tangent`]).
fn turns_over(
    body: &Brep,
    e: EdgeId,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let scx_brep::EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(false);
    };
    let v = if t > interval.mid() {
        edge.end()
    } else {
        edge.start()
    };
    let mut others: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
    others.retain(|&o| o != e);
    Ok(crate::plan::runs_on_tangent(body, v.id(), e, &others, budget, stop)?.is_some())
}

/// At each of the run's ends `ts` where the faces of `e` meet tangentially, the edge's
/// parameter and vertex there: the round vanishes at it (research 80 `BL52d`). Where such
/// an end is also a join the chain runs on through a tangent vertex, which no run here
/// meets: refused ([`TraceError::TangentEnd`]).
fn vanishing(
    body: &Brep,
    e: EdgeId,
    ts: [f64; 2],
    joins: [Option<VertexId>; 2],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<(f64, VertexId)>; 2], TraceError> {
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let vertices = [edge.start().id(), edge.end().id()];
    let mut out = [None, None];
    for (i, slot) in out.iter_mut().enumerate() {
        let (Some(&t), Some(&v)) = (ts.get(i), vertices.get(i)) else {
            continue;
        };
        if tangent_end(body, e, t, within, budget, stop)? {
            if joins.get(i).copied().flatten().is_some() {
                return Err(TraceError::TangentEnd { edge: e, t });
            }
            *slot = Some((t, v));
        }
    }
    Ok(out)
}

/// Row PF4468: whether a link with the vanishing ends `vanish` may be traced sampled from
/// a vanishing end ([`Tracer::start_at_tangent_end`]), the pin's `c3_trace_start`: a link
/// with none may, and one with two may (row PF5800: from its end's, the pin's start where
/// its last through point is a tangent point; the march closes on the other,
/// [`Tracer::march`]). A chord section's link whose tip shares a far end with another asked edge's tangent end
/// (the pin's #20026, the tangent bore seam's two chamfered edges: there the offsets admit
/// more than one branch and the regular end's tangent selects it) starts at its regular end
/// in the pin and is traced certified here, toward its tip, as before this row.
#[allow(clippy::too_many_arguments)]
fn samples_from_end(
    body: &Brep,
    asked: &[EdgeId],
    section: Section,
    e: EdgeId,
    vanish: [Option<(f64, VertexId)>; 2],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let tip = match vanish {
        // the pin's #20026 start asks one tangent end against a regular one
        [None, None] | [Some(_), Some(_)] => return Ok(true),
        [Some((_, v)), None] | [None, Some((_, v))] => v,
    };
    if section != Section::Chord {
        return Ok(true);
    }
    for (other, w) in closed::tips_sharing_rail_ends(body, asked, tip, e) {
        let Some(edge) = body.edge(other) else {
            continue;
        };
        let Ok((_, ts)) = curve_of(body, other) else {
            continue;
        };
        let t = if edge.start().id() == w { ts[0] } else { ts[1] };
        if tangent_end(body, other, t, within, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The most Newton steps [`rails_cross`] takes.
const CROSS_STEPS: usize = 32;

/// Where the exact rails of runs `a` and `b` (each with its edge's end at their turn) cross
/// on the one support they share (row PF2811): the spine parameters `[ta, tb]` whose
/// stations' feet there are one point, to rounding. Newton on the two parameters from the
/// edges' ends, each foot the station's ([`Blend::station_from`], seeded from the traced
/// rail), its derivative along `t` by a central difference. `None` where the runs share no
/// one support, a station is not solved, the steps leave either run's spans (a closed-form
/// run's rail run on the shared support, row PF3422), or the feet do not meet within the
/// rounding of their point: the nets then take no station there.
///
/// # Errors
///
/// [`Exhausted`] where the budget runs out.
pub(crate) fn rails_cross(
    body: &Brep,
    [(a, ea), (b, eb)]: [(&Run, usize); 2],
    budget: &mut Budget,
) -> Result<Option<[f64; 2]>, Exhausted> {
    let shared: Vec<FaceId> = a
        .faces()
        .into_iter()
        .filter(|f| b.faces().contains(f))
        .collect();
    let &[f] = shared.as_slice() else {
        return Ok(None);
    };
    let (Some(ia), Some(ib)) = (
        a.faces().iter().position(|&x| x == f),
        b.faces().iter().position(|&x| x == f),
    ) else {
        return Ok(None);
    };
    // a marched run by its spans; a closed-form one (no spans, its rails the spine's rigid
    // copies) by its rail's run on the shared support (row PF3422)
    let span = |r: &Run, i: usize| match (r.spans().first(), r.spans().last()) {
        (Some(lo), Some(hi)) => Some([lo.t()[0], hi.t()[1]]),
        _ if r.closed_form() => r.rails().get(i).copied(),
        _ => None,
    };
    let (Some(sa), Some(sb)) = (span(a, ia), span(b, ib)) else {
        return Ok(None);
    };
    let foot = |r: &Run, i: usize, t: f64| -> Option<Point3> {
        let blend = r.blend();
        let seed = blend.supports().each_ref().map(|s| s.rail().point(t));
        blend.station_from(t, seed).ok()?.feet().get(i).copied()
    };
    let end_of = |r: &Run, end: usize| {
        curve_of(body, r.sole())
            .ok()
            .and_then(|(_, t)| t.get(end).copied())
    };
    let (Some(ta0), Some(tb0)) = (end_of(a, ea), end_of(b, eb)) else {
        return Ok(None);
    };
    let [mut ta, mut tb] = [ta0, tb0];
    for _ in 0..CROSS_STEPS {
        budget.charge(1)?;
        let (Some(pa), Some(pb)) = (foot(a, ia, ta), foot(b, ib, tb)) else {
            return Ok(None);
        };
        let r = pa - pb;
        if r.length() <= ROUNDING_FEET * (1.0 + pa.to_vec().length()) {
            return Ok(Some([ta, tb]));
        }
        let slope = |run: &Run, i: usize, t: f64| -> Option<Vec3> {
            let h = DIFF_STEP * (run.blend().spine().unit() + t.abs());
            let (lo, hi) = (foot(run, i, t - h)?, foot(run, i, t + h)?);
            Some((hi - lo) * (0.5 / h))
        };
        let (Some(da), Some(db)) = (slope(a, ia, ta), slope(b, ib, tb)) else {
            return Ok(None);
        };
        // least squares of `da x - db y = -r`
        let (aa, ab, bb) = (da.dot(da), -da.dot(db), db.dot(db));
        let (ga, gb) = (-da.dot(r), db.dot(r));
        let det = aa * bb - ab * ab;
        if !(det > 0.0) {
            return Ok(None);
        }
        ta += (ga * bb - gb * ab) / det;
        tb += (aa * gb - ab * ga) / det;
        let inside = |t: f64, [lo, hi]: [f64; 2]| t > lo && t < hi;
        if !(inside(ta, sa) && inside(tb, sb)) {
            return Ok(None);
        }
    }
    Ok(None)
}

/// The rounding of a point two stations' feet share, per unit of `1 + |p|` ([`rails_cross`]):
/// sixteen units in the last place of each coordinate, the solve's own residual.
const ROUNDING_FEET: f64 = 16.0 * f64::EPSILON;

/// The central difference step of [`rails_cross`]'s slopes, per unit of the spine's parameter and `|t|`: the cube
/// root of the unit roundoff, which balances its truncation and rounding errors.
const DIFF_STEP: f64 = 6.055_454_452_393_343e-6;

/// Whether the faces of `e` meet tangentially at its end `t` ([`crate::end_read::end`]): each
/// face's direction into it lies in the other's tangent plane, and the two run on into each other
/// (the first-order test of [`decide_sides`] reading [`TraceError::Smooth`], taken at the end).
/// `within` bounds the sine of the angle between them: the blend's tolerance over its size, so
/// the round's rails, the size times that angle apart, meet at the end within the tolerance
/// (the pin's point section where the rails end closer than `approx_tol_3d`,
/// `create_surface_from_curves`). An end on an earlier round's traced edge reads off tangent by
/// that edge's accuracy, 2e-8 on the winged plate's (row PF901). What is marked here is only
/// tried: the closing piece is certified to the tolerance itself ([`Tracer::close`]). A
/// reading that fails there (no foot) is not taken as tangent: the march decides as before.
///
/// perf: PF7170: at each end whose face is a net, its side there is asked whether it is one point,
/// and its partials to the fourth order are enclosed once.
pub(crate) fn tangent_end(
    body: &Brep,
    e: EdgeId,
    t: f64,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let tol = body.resolution().approx().mm();
    Ok(crate::end_read::end(body, e, t, (tol, within), budget, stop)?.tangent)
}

/// The solved stations a step's end is aimed at a formula's line by ([`Tracer::up_to_a_break`]).
const LINE_STEPS: usize = 6;

/// The share of a support's arc within which a step's end passes over a formula's line
/// ([`Tracer::up_to_a_break`]; the `near` of the blend's `formula_line_between`).
const LINE_CLEAR: f64 = 1e-9;

/// How far along `t` past a knot a march looks for the knot line its rate's probe met
/// where its step is empty ([`Tracer::cross`]): the probe's length.
const JOINT_REACH: f64 = 1.0 / 1024.0;

/// The share of the longer run's box ([`crate::runout::REACH`]) over which its chamfer is
/// proved ([`crate::square_run`]): a clip is made on the predicted feet, and the corrected ones
/// may land a little past it.
const BOX_ROOM: f64 = 1.25;

/// How many times a march halves a step whose span meets a knot line it cannot cross
/// there before the refusal stands: the span's box is wider than the rails' path, so a
/// line it touches may be met only closer in, or crossed only from closer to it.
const JOINT_HALVINGS: u32 = 12;

/// The centre march's step, as a share of the edge's length.
const CENTRE_STEPS: f64 = 256.0;

/// How many times the centre march halves its step where the next centre is not found or the
/// path turns by more than [`CENTRE_TURN`] over it (row `PF7410`): near the largest ball the
/// centre curve can be a loop far shorter than the edge, its radius less than one step.
const CENTRE_HALVINGS: u32 = 8;

/// The least cosine between the centre curve's tangents at a step's two ends: a choice of
/// method (the corrector starts from the last tangent), not a tolerance.
const CENTRE_TURN: f64 = 0.5;

/// A foot of [`centre_on`]: its parameters, its point and its normal toward the ball.
type Foot = (Point2, Point3, Vec3);

/// The ball's centre at offsets `o` off both supports, on the plane through `a` normal to
/// `n`, from the start `x`: the feet of `x` on the supports, the corner of their tangent
/// planes moved out by `o` and the plane, repeated until it stays (the corrector of a
/// surface-intersection march, Patrikalakis-Maekawa section 5.8.2). Its unit tangent
/// `m0 x m1` comes with it. None where a foot is not found or the planes have no corner.
///
/// It stays where a correction moves it by no more than `1e-13 * scale`: that corner is
/// returned with the feet and tangent of the point it was corrected from, where those feet
/// hold it to `aim` ([`offset_foot_holds`]); else it is corrected again (row PF5615: far
/// from the origin the corrector can settle on a float corner its world-coordinate planes
/// put outside `aim`; review 1218zzB9: those feet, of the point before the step, or a foot
/// a search stalled on, can be off the corner along their planes). Row PF5535: far from the
/// origin the floats are coarser than that, and the corner can cycle between neighbouring floats. Where a correction moves each
/// coordinate by no more than `4 * EPSILON * |xi|` of it (between four and nearly eight of
/// that coordinate's spacings), the corner is read again with its own feet and normals,
/// and returned with them and the tangent of those normals where they hold it to `aim`;
/// else it is corrected again. Both stops ask one question of the corner: within `aim` of
/// the station plane, and of each foot moved out by its offset (or of a foot's contact on an
/// end of its support's domain, read on that end, moved out and on across its edge: the
/// corner is then returned with that contact as its foot, [`edge_contact`]), with the
/// feet's own rounding counted against `aim` ([`offset_foot_holds`]): where the
/// coordinates are too coarse for the caller's accuracy the stop is not established
/// (review 1218zz59). After 32 corrections it is refused.
#[allow(clippy::too_many_arguments)]
fn centre_on(
    supports: &[Support; 2],
    uv: &mut [Point2; 2],
    o: [f64; 2],
    mut x: Point3,
    a: Point3,
    n: Vec3,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(Point3, Vec3)> {
    // row PF7381: beside a swept wall, which can turn round a thin part's tip, both feet and
    // the centre are solved together from the last feet, up front for one ball's offsets
    if let Some(radius) = sheet_foot::one_ball(supports, o) {
        budget.charge(1).ok()?;
        return sheet_foot::centre(supports, uv, radius, (a, n), aim);
    }
    // a support's foot near `x` from the last one (row `PF1162`: the global search on a
    // spline support, at every step of the march, took most of the cone and plane chamfer
    // round's cost), its point and its normal toward the ball
    let foot = |k: usize, x: Point3, near: Point2, budget: &mut Budget| {
        let s = supports.get(k)?;
        budget.charge(1).ok()?;
        let foot = s.surface().foot_near(x, near, budget, stop).ok()?;
        let m = s.surface().normal(foot, ABOVE)?.as_vec() * s.side().sign();
        Some((foot, s.surface().point(foot), m))
    };
    // the feet that hold the corner `x` to the caller's accuracy, from the feet `feet`
    // (parameters, points, normals), or None where they do not: `x` within `aim` of the
    // station plane and, by [`offset_foot_holds`], of each foot moved out by its offset; a
    // foot that does not may be replaced by its contact on an end of its support's domain
    // its parameter is within rounding of, read there ([`edge_contact`]), where `x` stands
    // off that contact moved out across the edge, and the support between the foot and the
    // contact lies within the check's slack of it, so the feet returned are the ones the
    // corner was checked against. The feet are world points known only to the
    // coordinates' rounding a stop allows, `4 * EPSILON * |x|` (the floor), or to their
    // support's evaluation where that is coarser (a frame or control points far from the
    // foot, whose coordinates cancel: review 1218zz84), bounded by the box the kind's
    // formula holds the exact foot in, in intervals ([`Surface::box_over`]); no box, not
    // established
    let holds = |x: Point3, feet: &[Foot; 2]| -> Option<Option<[Foot; 2]>> {
        if !(((x - a).dot(n) / n.length()).abs() <= aim) {
            return Some(None);
        }
        let floor = 4.0 * f64::EPSILON * (x - Point3::ORIGIN).length();
        let mut held = *feet;
        for (k, slot) in held.iter_mut().enumerate() {
            let (s, ok) = (supports.get(k)?, *o.get(k)?);
            let (at, f, mk) = *slot;
            let own = Extent2d::from_point(at)
                .and_then(|at| s.surface().box_over(at))
                .is_some_and(|b| offset_foot_holds(f, b, x, mk, ok, [None, None], floor, aim));
            if own {
                continue;
            }
            let edge = edge_contact(s.surface(), at, x, s.side().sign(), |e| {
                offset_foot_holds(e.f, e.held_in, x, e.m, ok, e.beyond, floor, aim)
            });
            let Some(e) = edge else {
                return Some(None);
            };
            *slot = (e.at, e.f, e.m);
        }
        Some(Some(held))
    };
    for _ in 0..32 {
        let mut feet = [(Point2::ORIGIN, Point3::ORIGIN, Vec3::ZERO); 2];
        let mut d = [0.0; 3];
        for k in 0..2 {
            let slot = uv.get_mut(k)?;
            let (at, f, mk) = foot(k, x, *slot, budget)?;
            *slot = at;
            *feet.get_mut(k)? = (at, f, mk);
            *d.get_mut(k)? = (f - Point3::ORIGIN).dot(mk) + o.get(k)?;
        }
        let [(_, _, m0), (_, _, m1)] = feet;
        let [d0, d1, _] = d;
        let d2 = (a - Point3::ORIGIN).dot(n);
        let t = m0.cross(m1);
        let det = n.dot(t);
        if !(det.abs() > 1e-9 * n.length() * t.length()) || !(t.length() > 1e-6) {
            return None;
        }
        let next = Point3::ORIGIN + (m1.cross(n) * d0 + n.cross(m0) * d1 + t * d2) * (1.0 / det);
        let step = next - x;
        x = next;
        if step.length() <= 1e-13 * scale {
            // a small step: the corner of these feet's planes, held by these feet moved out
            // (feet of the corner before the step: where the step leaves them off it along
            // their planes by more than `aim`, it is corrected again from its own, review
            // 1218zzB9)
            if let Some(held) = holds(x, &feet)? {
                *uv = held.map(|(at, _, _)| at);
                let [(_, _, m0), (_, _, m1)] = held;
                return Some((x, m0.cross(m1).normalized()?.as_vec()));
            }
            continue;
        }
        let rounding = step
            .to_array()
            .iter()
            .zip(x.to_array())
            .all(|(si, xi)| si.abs() <= 4.0 * f64::EPSILON * xi.abs());
        if rounding {
            // the corner read again, with its own feet and normals
            let mut fresh = feet;
            for (k, slot) in fresh.iter_mut().enumerate() {
                *slot = foot(k, x, slot.0, budget)?;
            }
            if let Some(held) = holds(x, &fresh)? {
                *uv = held.map(|(at, _, _)| at);
                let [(_, _, m0), (_, _, m1)] = held;
                return Some((x, m0.cross(m1).normalized()?.as_vec()));
            }
        }
    }
    None
}

/// A foot's contact on an end of its support's domain ([`edge_contact`]): its parameters on
/// that end, its point and one-sided normal there, the box the support's formula holds the
/// exact foot and the exact contact in (over the parameters between them), and the
/// directions across the end's edge, away from the domain.
struct EdgeFoot {
    at: Point2,
    f: Point3,
    m: Vec3,
    held_in: Extent3d,
    beyond: [Option<Vec3>; 2],
}

/// The contact on an end of `surface`'s domain that a foot `at` of `x` may stand for, the
/// first that `held` accepts. The foot search has two stops short of an end, and each says
/// which ends to read: its last step was within its parameters' rounding (four units in the
/// last place of the domain's larger end: Newton may stop 2.8e-17 inside on `[0, 1]`, as on
/// `swept_turn`'s D-boss spline wall), or the end read no nearer to `x` than the foot,
/// though it is ([`as_near`], row PF7562: a wall 141 long, `x` 0.062 past its end and 14.1
/// from it, where the 1.4e-13 left is 1.8e-14 of a squared distance of 200). There
/// the parameter is set on that end and the contact read, from inside the domain: its point, its normal (times `sign`, toward the ball), the box of its exact
/// point, and the direction in its tangent plane across the edge and away from the domain,
/// `m x S_v` at a `u` end and `m x S_u` at a `v` end, oriented by the one-sided partial
/// across it (a held foot is stationary along the edge, so the centre's gap is square to
/// the edge's direction). The parameter test only says which ends to read: everything the
/// check uses is the end's own (review 1218zzBK: translating a spline's knots by 2^49, or
/// appending a span to 1e15, widens that rounding past half the span, and the directions of
/// an interior foot let a centre cut its support by 9.4e-5). Where both ends of a
/// direction are that close, each is tried, and so is the parameter kept, beside the other
/// direction's ends (review 1218zzBW: knots moved to 2^49 put both v ends of a square
/// within rounding of its v = 1/2, and the corners miss a centre across the u edge's
/// midpoint); a kept parameter exactly on an end is read from inside. The contact's box
/// spans the parameters from the foot to it, so the check charges the move to the end
/// ([`read_edge`]; review 1218zzBW: an end 0.5 away along a span appended to 1e15 held a
/// centre whose ball cut the patch between by 9.4e-5). Nothing for an interior foot or a periodic or
/// endless direction: there the centre must stand on the foot's own normal (row PF5615,
/// review 1218zzB9: a ball's centre beside a face's end edge, a mitre's tangential contact,
/// rides the tangent plane's continuation; an interior foot a search stalled on does not).
fn edge_contact(
    surface: &Surface,
    at: Point2,
    x: Point3,
    sign: f64,
    held: impl Fn(&EdgeFoot) -> bool,
) -> Option<EdgeFoot> {
    // the ends `t` may stand on: the end, +1 at the upper and -1 at the lower, the side
    // the domain lies on
    let read = squared_distance(surface, at, x);
    let ends = |d: ParamDomain, t: f64, set: &dyn Fn(f64) -> Point2| {
        let on = |t: f64, end: f64, wide: f64| {
            (t - end).abs() <= 4.0 * f64::EPSILON * wide
                || as_near(read, squared_distance(surface, set(end), x))
        };
        match d {
            ParamDomain::Bounded(e) if e.min() < e.max() => {
                let wide = e.min().abs().max(e.max().abs());
                [
                    on(t, e.max(), wide).then_some((e.max(), 1.0, Approach::Below)),
                    on(t, e.min(), wide).then_some((e.min(), -1.0, Approach::Above)),
                ]
            }
            ParamDomain::AtLeast { from, .. } if on(t, from, from.abs()) => {
                [Some((from, -1.0, Approach::Above)), None]
            }
            ParamDomain::AtMost { to, .. } if on(t, to, to.abs()) => {
                [Some((to, 1.0, Approach::Below)), None]
            }
            _ => [None, None],
        }
    };
    // a coordinate kept as it is, read from inside where it lies exactly on an end
    let inside = |d: ParamDomain, t: f64| match d {
        ParamDomain::Bounded(e) if t == e.max() => Approach::Below,
        ParamDomain::AtMost { to, .. } if t == to => Approach::Below,
        _ => Approach::Above,
    };
    let UvDomain { u, v } = surface.domain();
    // each direction's choices: the ends its parameter is within rounding of, then the
    // parameter kept (None), so an edge's own contact is tried where the other direction's
    // parameter is within rounding of both its ends (review 1218zzBW: the midpoint of the
    // edge u = 0 of a square whose v knots are moved to 2^49)
    let choices =
        |e: [Option<(f64, f64, Approach)>; 2]| e.into_iter().flatten().map(Some).chain([None]);
    let side = [inside(u, at.x), inside(v, at.y)];
    let on_u = ends(u, at.x, &|end| Point2::new(end, at.y));
    let on_v = ends(v, at.y, &|end| Point2::new(at.x, end));
    for bu in choices(on_u) {
        for bv in choices(on_v) {
            if bu.is_none() && bv.is_none() {
                continue;
            }
            let end = Point2::new(bu.map_or(at.x, |b| b.0), bv.map_or(at.y, |b| b.0));
            let side = [(bu, side[0]), (bv, side[1])].map(|(b, kept)| b.map_or(kept, |b| b.2));
            let Some(contact) = read_edge(surface, at, end, side, sign, bu, bv) else {
                continue;
            };
            if held(&contact) {
                return Some(contact);
            }
        }
    }
    None
}

/// The squared distance of `x` from the surface's point at `uv`: an interval that holds both
/// the exact one (from the box the support's formula holds the exact point in) and the one
/// a foot search reads (from the point's floats, which need not lie in that box). None where
/// the surface has no such box.
fn squared_distance(surface: &Surface, uv: Point2, x: Point3) -> Option<Ivl> {
    let b = surface.box_over(Extent2d::from_point(uv)?)?;
    let read = (surface.point(uv) - x).length_squared();
    let exact = (b.min().to_array().into_iter().zip(b.max().to_array()))
        .zip(x.to_array())
        .fold(Ivl::from(0.0), |s, ((lo, hi), xi)| {
            s.add_ulp(Ivl::new(lo, hi).sub_ulp(Ivl::from(xi)).square())
        });
    let all = exact.hull(Ivl::from(read));
    all.is_finite().then_some(all)
}

/// Whether two squared distances ([`squared_distance`]) cannot be told apart. A foot search
/// moves only to a point it reads nearer. Where the two are apart and the end's is the
/// less, the end reads nearer and the search would not have stopped short of it; where the
/// end's is the more, the end is farther and the foot does not stand for it. So a foot stopped by
/// rounding alone has the two overlap, and no width is chosen: it is the points' own.
fn as_near(foot: Option<Ivl>, end: Option<Ivl>) -> bool {
    matches!((foot, end), (Some(a), Some(b)) if a.lo <= b.hi && b.lo <= a.hi)
}

/// The contact of [`edge_contact`] at `end`, for the foot `at`, read from the sides `side`,
/// on the `u` end `bu` and the `v` end `bv` (each its end, sign and side, or None for a
/// direction whose parameter is kept). Its box is the support's over the parameters from
/// `at` to `end`: it holds the exact foot and the exact contact, so the check at the
/// contact charges the move from the foot to it (review 1218zzBW: a far end whose own
/// offset holds the centre while the patch between bulges into the ball).
fn read_edge(
    surface: &Surface,
    at: Point2,
    end: Point2,
    side: [Approach; 2],
    sign: f64,
    bu: Option<(f64, f64, Approach)>,
    bv: Option<(f64, f64, Approach)>,
) -> Option<EdgeFoot> {
    let j = surface.jet::<1>(end, side);
    let (du, dv) = (j.get(1, 0)?, j.get(0, 1)?);
    let m = surface.normal(end, side)?.as_vec() * sign;
    let held_in = surface.box_over(Extent2d::spanning(at, end)?)?;
    // across the edge (square to `along_edge` in the tangent plane), away from the domain
    let out = |(_, s, _): (f64, f64, Approach), off: Vec3, along_edge: Vec3| {
        let w = m.cross(along_edge);
        let lean = w.dot(off) * s;
        (lean != 0.0 && lean.is_finite()).then(|| if lean > 0.0 { w } else { -w })
    };
    let beyond = [
        bu.and_then(|b| out(b, du, dv)),
        bv.and_then(|b| out(b, dv, du)),
    ];
    // an end whose edge has no direction across it gives the check nothing to use
    if beyond.iter().all(Option::is_none) {
        return None;
    }
    Some(EdgeFoot {
        at: end,
        f: surface.point(end),
        m,
        held_in,
        beyond,
    })
}

/// Whether a foot moved out by its offset `o` along its normal `m` lands within `aim` of
/// the corner `x` at a stop of [`centre_on`]: `|P + m o + l w - x| <= aim` for every point
/// `P` of `held_in`, the box the support's formula holds the foot's exact point in at its
/// uv (for an edge contact, over the parameters from the foot to the contact, so the move
/// to the end is charged), where `f` is the float the support evaluated there, and `l w` a move along the
/// foot's continuations `beyond` ([`edge_contact`]; none for an interior foot), each
/// `l >= 0` (row PF5615, review 1218zzB9). The full gap is read, not only its part along
/// the normal: a foot a search stalled on, or one of the corner before a step, can be off
/// the corner along its tangent plane (an interior spline foot at scale 1 put a ball 9.4e-5
/// into its support). Only an edge the foot is held on lets the centre stand off along the
/// plane, across that edge (a mitre's tangential contact, `swept_turn`'s D-boss base beside
/// a spline wall: 0.156 along the plane, 1e-15 across it), and the part of `l w` off the
/// tangent plane (the rounding of `w`) is counted against `aim`.
///
/// By the triangle inequality the gap is at most `|f + m o + l w - x|` plus the distance
/// from `f` to the farthest corner of `held_in` (row PF5535, review 1218zz99: `f` need not
/// lie in the box, so the box's own diagonal does not bound `|P - f|`: a net's hull clips
/// a constant coordinate to zero width while its tensor sums round off it), and at least
/// `floor`, the coordinates' own rounding (the larger of the two, not their sum: each bounds
/// the foot's own error): `floor` is a minimum allowance added to the upper bound, not a
/// lower bound on the gap, which can itself be zero. Any `l >= 0` bounds the distance above; each is the float
/// projection of the gap so far on its `w`. Sums, products, norms and the comparison are
/// carried in intervals rounded outward, so a stop accepted here is established, not
/// estimated.
#[allow(clippy::too_many_arguments)]
fn offset_foot_holds(
    f: Point3,
    held_in: Extent3d,
    x: Point3,
    m: Vec3,
    o: f64,
    beyond: [Option<Vec3>; 2],
    floor: f64,
    aim: f64,
) -> bool {
    // the largest Euclidean length of a box whose sides have the magnitudes `c`
    let norm_up = |c: [f64; 3]| {
        c.into_iter()
            .fold(Ivl::from(0.0), |s, ci| {
                let ci = Ivl::from(ci.abs());
                s.add_ulp(ci.mul_ulp(ci))
            })
            .sqrt()
            .hi
    };
    let dot = |a: [Ivl; 3], b: Vec3| {
        a.into_iter()
            .zip(b.to_array())
            .fold(Ivl::from(0.0), |s, (ai, bi)| {
                s.add_ulp(ai.mul_ulp(Ivl::from(bi)))
            })
    };
    let (lo, hi) = (held_in.min().to_array(), held_in.max().to_array());
    let mut far = [0.0; 3];
    let mut gap = [Ivl::from(0.0); 3];
    let axes = (f.to_array().into_iter().zip(x.to_array()))
        .zip(m.to_array().into_iter().zip(lo.into_iter().zip(hi)))
        .zip(far.iter_mut().zip(&mut gap));
    for (((fi, xi), (mi, (loi, hii))), (far, gap)) in axes {
        let fi = Ivl::from(fi);
        // the farthest the exact coordinate can be from `f`'s, either side
        *far = (fi.sub_ulp(Ivl::from(loi)).hi)
            .max(Ivl::from(hii).sub_ulp(fi).hi)
            .max(0.0);
        *gap = fi
            .sub_ulp(Ivl::from(xi))
            .add_ulp(Ivl::from(mi).mul_ulp(Ivl::from(o)));
    }
    let ma = m.to_array();
    // the moves along the continuations, and their parts off the tangent plane
    let mut tilt = Ivl::from(0.0);
    let m_len = ma
        .into_iter()
        .fold(Ivl::from(0.0), |s, mi| {
            s.add_ulp(Ivl::from(mi).mul_ulp(Ivl::from(mi)))
        })
        .sqrt();
    for w in beyond.into_iter().flatten() {
        let (along, ww) = (dot(gap, w).mid(), w.dot(w));
        let l = (-along / ww).max(0.0);
        if !(l > 0.0 && l.is_finite()) {
            continue;
        }
        let lw = w.to_array().map(|wi| Ivl::from(l).mul_ulp(Ivl::from(wi)));
        for (g, lwi) in gap.iter_mut().zip(lw) {
            *g = g.add_ulp(lwi);
        }
        tilt = tilt.add_ulp(Ivl::from(dot(lw, m).mag()).div_ulp(m_len));
    }
    let slack = Ivl::from(norm_up(far).max(floor)).add_ulp(tilt);
    Ivl::from(norm_up(gap.map(Ivl::mag))).add_ulp(slack).hi <= aim
}

/// The centre of the ball of offsets `o` touching both supports at `p`, given the feet of
/// `p` on them: each foot moved out by its offset along its normal, where both feet lie
/// within `aim` of `p` and the two centres within `aim` of each other, so both supports pass
/// through `p` and stand tangent there (row PF1800). `None` where they stand further apart.
fn touching_centre(
    supports: &[Support; 2],
    feet: [Point2; 2],
    o: [f64; 2],
    p: Point3,
    aim: f64,
) -> Option<Point3> {
    let mut c = [Point3::ORIGIN; 2];
    for (((s, foot), ok), slot) in supports.iter().zip(feet).zip(o).zip(&mut c) {
        let f = s.surface().point(foot);
        if !((f - p).length() <= aim) {
            return None;
        }
        let m = s.surface().normal(foot, ABOVE)?.as_vec() * s.side().sign();
        *slot = f + m * ok;
    }
    let [c0, c1] = c;
    ((c1 - c0).length() <= aim).then(|| c0 + (c1 - c0) * 0.5)
}

/// A spine through the ball's centres along edge `e` (row `BL44`), used where the edge's own
/// stations' planes may fold (decided up front, row `PF1724`) or the run starts on the centre
/// curve. An open link (`ring` false, row `PF1029`) is marched the same way
/// from the centre in the edge's normal plane at `ta` until it passes the one at `tb`, which
/// it ends on, and parametrized by arc length over `[ta, tb]`; the rest of this is the ring's. The centre curve, where the supports' offsets by the
/// centre's `offsets` meet, is marched once round from the centre at the edge's start
/// `ta` (predictor along its tangent, [`centre_on`] as corrector in the plane normal to it)
/// and parametrized by its arc length, scaled so one lap spans the edge's period
/// `[ta, tb]`, closed on its first point: the ring's vertex has one centre at both ends.
/// Its normal planes are the centre curve's own: they meet the centre curve once each, so
/// its stations run on. Each station is still the
/// exact ball in its plane, and the march checks the fold again along it. A foot not
/// found, a wedge with no corner or a march that does not close is named as the fold.
#[allow(clippy::too_many_arguments)]
fn centre_spine(
    curve: &Curve,
    [ta, tb]: [f64; 2],
    ring: bool,
    supports: &[Support; 2],
    uv_seed: [Point2; 2],
    offsets: [f64; 2],
    past: Option<[f64; 2]>,
    sections: [Option<radial::EndPlane>; 2],
    chord: bool,
    e: EdgeId,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Centres, TraceError> {
    let refuse = |t: f64| TraceError::Folds { edge: e, t };
    if !ring {
        return open_centre_spine(
            curve,
            [ta, tb],
            supports,
            uv_seed,
            offsets,
            past,
            sections,
            chord,
            aim,
            budget,
            stop,
        )
        .map_err(|no| no.undecided(e).unwrap_or_else(|| refuse(ta)));
    }
    let period = tb - ta;
    let mid = curve.jet::<1>(ta, Approach::Above);
    let n = (0..=8).fold(0.0, |l, i| {
        let t = ta + period * f64::from(i) / 8.0;
        l + curve.jet::<1>(t, Approach::Above).d[0].length() * period / 8.0
    });
    let h = n / CENTRE_STEPS;
    let scale = n.max(1.0);
    let mut uv = uv_seed;
    let (x0, mut tan) = centre_on(
        supports, &mut uv, offsets, mid.point, mid.point, mid.d[0], scale, aim, budget, stop,
    )
    .ok_or_else(|| refuse(ta))?;
    if tan.dot(mid.d[0]) < 0.0 {
        tan = -tan;
    }
    // one lap: (arc length, centre, unit tangent)
    let mut lap = vec![(0.0, x0, tan)];
    let mut x = x0;
    let mut s = 0.0;
    let most = 4 * CENTRE_STEPS as usize;
    loop {
        let pred = x + tan * h;
        let (y, t1) = centre_on(
            supports, &mut uv, offsets, pred, pred, tan, scale, aim, budget, stop,
        )
        .ok_or_else(|| refuse(ta))?;
        let t1 = if t1.dot(tan) < 0.0 { -t1 } else { t1 };
        s += (y - x).length();
        x = y;
        tan = t1;
        let back = x0 - x;
        if lap.len() > 8 && back.dot(tan) > 0.0 && back.length() <= 1.5 * h {
            s += back.length();
            break;
        }
        lap.push((s, x, tan));
        if lap.len() > most {
            return Err(refuse(ta));
        }
    }
    let rate = s / period;
    // the lap by the edge's parameter, closed on its first point and tangent
    let mut ts = Vec::with_capacity(lap.len() + 1);
    let mut pts = Vec::with_capacity(lap.len() + 1);
    let mut ends = Vec::with_capacity(lap.len() + 1);
    for (si, xi, ti) in lap
        .iter()
        .chain(lap.first().map(|(_, x, t)| (s, *x, *t)).iter())
    {
        ts.push(ta + si / rate);
        pts.push(xi.to_array());
        ends.push(*ti * rate);
    }
    let (Some(d_lo), Some(d_hi)) = (ends.first(), ends.last()) else {
        return Err(refuse(ta));
    };
    let fit = centre_fit(&pts, &ts, [*d_lo, *d_hi], aim, budget, stop).ok_or_else(|| refuse(ta))?;
    Ok(Centres {
        spine: Curve::Nurbs(Arc::new(fit)),
        lims: [ta, tb],
        grown: false,
    })
}

/// A spine through the ball's centres ([`centre_spine`]).
struct Centres {
    spine: Curve,
    /// How far, in its parameter, the spine is the centre curve: past the edge's ends where
    /// it was marched on past them ([`open_centre_spine`]), else the edge's ends.
    lims: [f64; 2],
    /// Whether an end's ball was told by growing the edge to it ([`end_ball::End::Grown`]),
    /// which is sampled ([`Run::grown`]).
    grown: bool,
}

/// [`centre_spine`] of an open link: the centres from the edge's normal plane at `ta` to
/// the one at `tb`, by arc length over `[ta, tb]`. The march stops at the step that would
/// pass the end plane, and the end's centre is found in that plane from the last centre. Where
/// the supports touch at the end (the round vanishes there) it is the ball touching both at
/// the end point ([`touching_centre`], row PF1800); where they stand in line there otherwise,
/// the end is undecided. Row PF5581, as the pin's `c3_trace_start`:
/// where the supports touch at an end, the march starts there, on the touching ball, and
/// steps first along the chord to the other end's centre (a vanishing last end reverses the
/// march, its path put back in the edge's direction after), so the centres next to the
/// vanishing end are corrected ones and the spine leaves the touching ball along that chord. Without `past` it leaves and reaches those
/// centres square to the edge's own planes there. With `past` (a run started on the centre curve, row `PF1087`) the centre curve is
/// marched on past each end by up to that end's arc length, at the same rate, and the spine
/// leaves and reaches its first and last centres along the centre curve's own tangents: the
/// pin runs the trace's extension past an end on the centre curve itself, where the rails
/// cross the End's plane. An extension stops at a centre not found, and short of meeting the
/// other end's (a centre curve that closes). [`NoSpine::Missed`] where a centre between the ends is not
/// found or the march does not reach the end. An end's `planes` entry, where given, is the
/// plane (a point on it and its normal, forward along the link) its centre is found in,
/// in place of the edge's normal plane there (a roll-on piece's first plane, the run's own
/// station plane at the crossing: [`roll_on`]). [`NoSpine::End`] where which ball
/// an end's plane holds is the round's is not decided, or the march does not arrive at it (row
/// `PF7410`, [`end_ball`]).
#[allow(clippy::too_many_arguments)]
fn open_centre_spine(
    curve: &Curve,
    [ta, tb]: [f64; 2],
    supports: &[Support; 2],
    uv_seed: [Point2; 2],
    offsets: [f64; 2],
    past: Option<[f64; 2]>,
    planes: [Option<(Point3, Vec3)>; 2],
    chord: bool,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Centres, NoSpine> {
    use NoSpine::Missed;
    let span = tb - ta;
    let n = (0..=8).fold(0.0, |l, i| {
        let t = ta + span * f64::from(i) / 8.0;
        l + curve.jet::<1>(t, Approach::Above).d[0].length() * span / 8.0
    });
    let mut h = n / CENTRE_STEPS;
    let scale = n.max(1.0);
    let (mut start, mut end) = (
        curve.jet::<1>(ta, Approach::Above),
        curve.jet::<1>(tb, Approach::Below),
    );
    // the edge itself at each end, which its ball is grown from ([`end_ball::end_ball`])
    let edge = [&start, &end].map(|jet| (jet.point, jet.d[0]));
    for (jet, plane) in [&mut start, &mut end].into_iter().zip(planes) {
        if let Some((point, normal)) = plane {
            jet.point = point;
            jet.d = [normal];
        }
    }
    let unit = |d: Vec3| d * (1.0 / d.length());
    let facing = |t: Vec3, d: Vec3| if t.dot(d) < 0.0 { -1.0 } else { 1.0 };
    // each end's feet and, where the supports touch at its point (the round vanishes there),
    // the ball touching both at it (row PF1800: decided up front from the feet)
    let ends_at = [start.point, end.point].map(|p| {
        let mut feet = uv_seed;
        let mut found = true;
        for (s, slot) in supports.iter().zip(&mut feet) {
            match s.surface().invert(p, None, None, budget, stop) {
                Ok(f) => *slot = f.foot().at,
                Err(_) => found = false,
            }
        }
        let touching = if found {
            touching_centre(supports, feet, offsets, p, aim)
        } else {
            None
        };
        (found.then_some(feet), touching)
    });
    let [(_, touch_lo), (_, touch_hi)] = ends_at;
    // row `PF7410` (reviews 1237X, 1248V): an end's plane can hold several balls touching both
    // supports; the round's is the one linked to the edge ([`end_ball::end_ball`]). `None` where
    // the supports touch at the end's point: the ball there is the one touching both
    let mut held = [None, None];
    for (k, slot) in held.iter_mut().enumerate() {
        let (Some((feet, None)), Some(&at)) = (ends_at.get(k), edge.get(k)) else {
            continue;
        };
        let jet = if k == 0 { &start } else { &end };
        *slot = Some(end_ball::end_ball(
            supports,
            [Some(uv_seed), *feet],
            offsets,
            at,
            (jet.point, jet.d[0]),
            scale,
            aim,
            budget,
            stop,
        ));
    }
    let [held_lo, held_hi] = held;
    let grown = (held.iter().flatten()).any(|h| matches!(h, Ok(End::Grown(_))));
    // row PF5581, the pin's `c3_trace_start` (`fillet_solver::p4`): a trace whose last through
    // point is a tangent point (the end where the supports touch) is reversed so that it
    // starts there; so is one whose first end does not tell its ball where its last does (row
    // PF7410). The march runs from the `from` end to the `to` end, and its path is put
    // back in the edge's direction after it
    let told =
        |h: Option<Result<End, NoEnd>>| h.is_some_and(|h| h.is_ok_and(|h| h.ball().is_some()));
    let reverse =
        touch_hi.is_some() || (matches!(held_lo, Some(Ok(End::Near(_)))) && told(held_hi));
    let ((_, from_dir), (to_pt, to_dir)) = if reverse {
        ((end.point, -end.d[0]), (start.point, -start.d[0]))
    } else {
        ((start.point, start.d[0]), (end.point, end.d[0]))
    };
    let [(from_feet, from_touch), (_, to_touch)] = if reverse {
        [ends_at[1], ends_at[0]]
    } else {
        ends_at
    };
    let [(from_held, from_t), (to_held, to_t)] = if reverse {
        [(held_hi, tb), (held_lo, ta)]
    } else {
        [(held_lo, ta), (held_hi, tb)]
    };
    // the ball the march starts on (none where the supports touch there): where its plane holds
    // none there is no spine, and one that is not told is not decided
    let first = match from_held {
        None => None,
        Some(Ok(end)) => match end.ball() {
            Some(ball) => Some(ball),
            None => return Err(NoSpine::End { t: from_t }),
        },
        Some(Err(NoEnd::Empty)) => return Err(Missed),
        Some(Err(NoEnd::Undecided)) => return Err(NoSpine::End { t: from_t }),
    };
    // row `PF1138`: the `to` end's centre, so the march ends where it crosses that end's plane
    // at that centre. A link that turns back on itself (a loop's long link) has its end plane
    // facing its start, so the start already lies past it; the plane alone would end the march
    // at its first step. Where the supports touch there, it is the touching ball (row
    // PF1800): the march's last centre is up to a step short of it, a share of the edge's
    // length, and a closing piece run from that far off the end stood off tangent by a gap
    // that grew with the part. A plane that does not tell which ball is the round's is an end no
    // march can be shown to reach. One that holds no ball at all ends no spine: the edge's own
    // march decides there (a ball that rolls over onto the next face before the edge's end has
    // no centre in the plane at it: `end_rail_rollover`, r 1.9 against an earlier round of 2)
    let to_centre = match (to_touch, to_held) {
        (Some(c), _) => c,
        (None, Some(Ok(end))) => end.centre(),
        (None, Some(Err(NoEnd::Undecided))) => return Err(NoSpine::End { t: to_t }),
        (None, Some(Err(NoEnd::Empty)) | None) => return Err(Missed),
    };
    let mut uv;
    // the pin's WR-603: a trace whose first through point is a tangent point starts toward
    // the next through point, along the chord between them (here the `to` end's centre): the
    // offsets touch there, so the centre curve has no corner to correct onto at it, and the
    // edge's end tangent can be the line along which they touch to second order. A chord no
    // longer than the tolerance, or none found, leaves the end's own tangent.
    //
    // The centres' tangent `m0 x m1` keeps one sense along the march (`sense`): it turns over
    // only where the supports' normals fall in line, past which stands another branch (row
    // PF7410). It is taken at the first ball that has one: a touching ball has none.
    let (x0, mut tan, mut sense) = if let Some(ball) = first {
        uv = ball.feet;
        let kept = facing(ball.tangent, from_dir);
        (ball.centre, ball.tangent * kept, Some(kept))
    } else {
        let (Some(feet), Some(c)) = (from_feet, from_touch) else {
            return Err(Missed);
        };
        uv = feet;
        let chord = Some(to_centre - c).filter(|d| d.length() > aim);
        (c, chord.map_or_else(|| unit(from_dir), unit), None)
    };
    let uv_from = uv;
    // row PF2076: a link between seam balls marches by its centre path's own length (the
    // chord between its end centres, which the path is no shorter than): the edge's length
    // is a ball's width round a centre curve that can be far shorter, and a step by it
    // leaves the centre curve at once
    if chord {
        let l = (to_centre - x0).length();
        if l > 0.0 {
            h = l / CENTRE_STEPS;
        }
    }
    let past_end = |x: Point3, pred: Point3, h: f64| {
        let (a, b) = ((x - to_pt).dot(to_dir), (pred - to_pt).dot(to_dir));
        // the step's crossing of the end plane, within a step of the end's centre
        a < 0.0 && b >= 0.0 && (x + (pred - x) * (a / (a - b)) - to_centre).length() <= h
    };
    let mut path = vec![(0.0, x0, tan)];
    let (mut x, mut s) = (x0, 0.0);
    let mut halved = 0;
    let most = 4 * CENTRE_STEPS as usize;
    loop {
        let pred = x + tan * h;
        if past_end(x, pred, h) {
            // the end's centre: where the supports touch at the end, the ball touching both
            // there; else the end's own ball, solved in its plane from the last one
            // ([`end_ball::arrived`])
            if let Some(c) = to_touch {
                s += (c - x).length();
                path.push((s, c, unit(to_dir)));
                break;
            }
            let last = end_ball::solved(
                supports,
                uv,
                offsets,
                x,
                (to_pt, to_dir),
                scale,
                aim,
                budget,
                stop,
            );
            let kept = sense.unwrap_or_else(|| last.map_or(1.0, |b| facing(b.tangent, tan)));
            if let Some((y, t1)) = end_ball::arrived(last, to_centre, kept, tan, aim) {
                uv = last.map_or(uv, |b| b.feet);
                s += (y - x).length();
                path.push((s, y, t1));
            } else {
                return Err(NoSpine::End { t: to_t });
            }
            break;
        }
        let from = uv;
        // each foot is carried over a closed net's seam (row PF8037): a march that starts on
        // the seam starts with its foot at either end of the domain, and may go on from the other
        let next = end_ball::solved(
            supports,
            uv,
            offsets,
            pred,
            (pred, tan),
            scale,
            aim,
            budget,
            stop,
        )
        .map(|ball| {
            uv = ball.feet;
            let kept = sense.unwrap_or_else(|| facing(ball.tangent, tan));
            (ball.centre, ball.tangent * kept, kept)
        });
        // row PF5581: where the supports touch at the end, their offsets meet tangentially at
        // the touching ball, so the centre curve has no corner to correct onto within a step
        // of it: the march ends on that ball there, as it does where the step crosses the
        // end plane within a step of it (above)
        if next.is_none()
            && let Some(c) = to_touch.filter(|c| (*c - x).length() <= h)
        {
            s += (c - x).length();
            path.push((s, c, unit(to_dir)));
            break;
        }
        // row PF7410: a step too long for the centre curve's own bend is halved
        let Some((y, t1, kept)) = next.filter(|(_, t1, _)| t1.dot(tan) >= CENTRE_TURN) else {
            if halved == CENTRE_HALVINGS {
                return Err(Missed);
            }
            halved += 1;
            h *= 0.5;
            uv = from;
            continue;
        };
        sense = Some(kept);
        s += (y - x).length();
        x = y;
        tan = t1;
        path.push((s, x, tan));
        if path.len() > most {
            return Err(Missed);
        }
    }
    // a last step shorter than a tenth of one is folded into the one before it
    if let [.., (sa, _, _), (sb, _, _)] = path.as_slice()
        && path.len() > 2
        && sb - sa < 0.1 * h
    {
        let last = path.pop().ok_or(Missed)?;
        let prev = path.last_mut().ok_or(Missed)?;
        *prev = last;
    }
    // the feet at the path's first and last centres, in the edge's direction
    let mut uv_ends = [uv_from, uv];
    if reverse {
        path.reverse();
        for p in &mut path {
            *p = (s - p.0, p.1, -p.2);
        }
        uv_ends.reverse();
    }
    if !(s > 0.0) {
        return Err(Missed);
    }
    let rate = s / span;
    // its end planes are the edge's own there, so the link's end sections are the ones its
    // neighbours and caps meet; run on past the ends, its tangents are the centre curve's. At
    // an end where the supports touch, the path's own tangent (the chord it started along,
    // row PF5581): the section there is the touching ball's point, met by no neighbour
    let (mut d_lo, mut d_hi) = (unit(start.d[0]) * rate, unit(end.d[0]) * rate);
    if touch_lo.is_some() {
        d_lo = path.first().ok_or(Missed)?.2 * rate;
    }
    if touch_hi.is_some() {
        d_hi = path.last().ok_or(Missed)?.2 * rate;
    }
    let mut lims = [ta, tb];
    // the indices of the link's end centres in `path` (they move once the run past is added)
    let mut ends = [0, path.len() - 1];
    // an end given its plane is not run on past, and is reached along the plane's normal
    // (row PF2362: a radial run's ends, [`run`])
    let past = past.map(|[back, on]| {
        [
            if planes[0].is_some() { 0.0 } else { back },
            if planes[1].is_some() { 0.0 } else { on },
        ]
    });
    if let Some([back, on]) = past {
        // on past `tb` and back past `ta` a step at a time each, by turns, each to its own
        // length, both stopping where they come within a step and a half of each other (a
        // centre curve that closes: the gap between the ends is shared)
        let mut fronts = [
            path.first()
                .map(|&(_, x, t)| (x, -t, uv_ends[0], 0.0, back, true))
                .ok_or(Missed)?,
            path.last()
                .map(|&(_, x, t)| (x, t, uv_ends[1], 0.0, on, true))
                .ok_or(Missed)?,
        ];
        let mut ahead = Vec::new();
        let mut behind = Vec::new();
        while fronts.iter().any(|f| f.5) {
            for k in 0..2 {
                let other = fronts.get(1 - k).ok_or(Missed)?.0;
                let f = fronts.get_mut(k).ok_or(Missed)?;
                let (x, tan, uv, gone, most, live) = f;
                if !*live {
                    continue;
                }
                if *gone + h > *most {
                    *live = false;
                    continue;
                }
                let pred = *x + *tan * h;
                let Some(ball) = end_ball::solved(
                    supports,
                    *uv,
                    offsets,
                    pred,
                    (pred, *tan),
                    scale,
                    aim,
                    budget,
                    stop,
                ) else {
                    *live = false;
                    continue;
                };
                *uv = ball.feet;
                let (y, t1) = (ball.centre, ball.tangent * facing(ball.tangent, *tan));
                if (y - other).length() <= 1.5 * h {
                    *live = false;
                    if let Some(o) = fronts.get_mut(1 - k) {
                        o.5 = false;
                    }
                    break;
                }
                *gone += (y - *x).length();
                (*x, *tan) = (y, t1);
                if k == 0 {
                    behind.push((-*gone, y, -t1));
                } else {
                    ahead.push((s + *gone, y, t1));
                }
            }
        }
        behind.reverse();
        ends = [behind.len(), behind.len() + path.len() - 1];
        behind.append(&mut path);
        behind.append(&mut ahead);
        path = behind;
        let (first, last) = (path.first().ok_or(Missed)?, path.last().ok_or(Missed)?);
        lims = [ta + first.0 / rate, ta + last.0 / rate];
        if planes[0].is_none() {
            d_lo = first.2 * rate;
        }
        if planes[1].is_none() {
            d_hi = last.2 * rate;
        }
    }
    let mut ts: Vec<f64> = path.iter().map(|(si, _, _)| ta + si / rate).collect();
    // the end centres' parameters are the link's ends exactly (row `PF1138`): `ta + s / rate`
    // rounds to an ulp short of `tb`, and a trace run on the spine to `tb` then closes with a
    // span an ulp long, on which no enclosure is finite
    let [lo, hi] = ends;
    *ts.get_mut(lo).ok_or(Missed)? = ta;
    *ts.get_mut(hi).ok_or(Missed)? = tb;
    let pts: Vec<[f64; 3]> = path.iter().map(|(_, xi, _)| xi.to_array()).collect();
    // one fit through every centre, run past included, as the pin's one centre curve: its
    // planes are the centre curve's normal planes throughout, and an End is cut where each
    // rail crosses the End's plane (the edge's normal plane at its end), not at the station
    // at the link's end (row `PF1568`)
    let fit = centre_fit(&pts, &ts, [d_lo, d_hi], aim, budget, stop).ok_or(Missed)?;
    Ok(Centres {
        spine: Curve::Nurbs(Arc::new(fit)),
        lims,
        grown,
    })
}

/// The spine through the marched centres `pts` at the edge's parameters `ts`, leaving and
/// reaching them along `ends`: their cubic interpolant, refitted within `aim` (the trace's
/// tolerance) of it with the fewest spans ([`scx_nurbs::fit::fit_within`], the pin's
/// `refit_within`), its end points and directions the interpolant's. The interpolant has a
/// knot at every centre ([`CENTRE_STEPS`] of them over the link, more past its ends), and a
/// rail span never crosses a knot of its spine ([`Tracer::towards_spine_knot`]), so a run on
/// it took a span per centre (row `PF1162`: the cone and plane chamfer round,
/// 14755-round-between-cone-and-plane-chamfers, 660 spans and 10.5 G against the edge's own
/// spine's 1.1 G); the refit's knots are only as many as the centre curve's shape asks.
/// The spine is a guide (each station is solved in its normal plane; the rails are certified
/// on the faces), so the refit within the trace's tolerance changes no rail's bound. Where the
/// search stops short of the aim the interpolant itself is the spine.
fn centre_fit(
    pts: &[[f64; 3]],
    ts: &[f64],
    [d_lo, d_hi]: [Vec3; 2],
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<scx_nurbs::NurbsCurve<3>> {
    use scx_nurbs::fit::{End, FitAim, fit_within, interpolate};
    let dense = interpolate(
        pts,
        ts,
        3,
        &End::Tangent {
            d1: d_lo.to_array(),
        },
        &End::Tangent {
            d1: d_hi.to_array(),
        },
    )
    .ok()?
    .into_curve()
    .ok()?;
    let fitted = fit_within(
        &dense,
        &FitAim {
            within: aim,
            degree: 3,
            start: Some(d_lo.to_array()),
            end: Some(d_hi.to_array()),
        },
        budget,
        stop,
    )
    .ok()?;
    Some(if matches!(fitted.ended, scx_nurbs::fit::Ended::Within) {
        fitted.curve
    } else {
        dense
    })
}

/// How far past its ends, in its parameter, a curve leaving `low` against its derivative
/// and `high` along it can be continued before the continuations meet (the pin's
/// `closing_extension`, WR-609's lesson): the tangent lines are nearest the lengths
/// `((B - A) x b) . n / n . n` and `((B - A) x a) . n / n . n` on, `n = a x b`, each taken
/// to the parameter by its end's speed, the lesser returned. `None` where they do not both
/// run on towards the meeting (a line, an arc of at most half a turn), are parallel, or the
/// curve is closed; and where the tangent lines pass farther apart at their nearest than
/// `apart`, twice the feet's distance `d` from the spine (row PF5464, review 1218zc and row
/// PF5521): each section of a round lies within its feet's distance of its spine point
/// (its arc runs inside the triangle of the edge point and the feet), so continuations whose
/// lines pass farther apart than `2 d` hold no point twice. (Slice 1 of PF5464 took twice
/// the trace's reach, `2 (2 d + r)`: the run's length past an end, not a section's extent,
/// which switched the limit back on from r 1.3791 on the blade below and stopped those
/// rounds short of the cap.) This only limits how far the march may run on: it is an
/// estimate on the tangent lines, not a proof that curved continuations stay apart, and the
/// parameter limit divides the reach by the end's speed, which may change past the end; the
/// rails' crossings of the end faces and the trims stay the checks that decide the cut.
/// That is a helix of more than half a turn, whose ends' tangents pass a share of the pitch
/// apart and never meet (a screw blade's inner edge, r 6 over 270 degrees and 10 mm: 12.7 mm
/// apart, where the pin's test stops the run 2.09 mm past each end, short of the crossing
/// of a rail at r 0.5).
fn closing_extension(low: (Point3, Vec3), high: (Point3, Vec3), apart: f64) -> Option<f64> {
    let ((pa, da), (pb, db)) = (low, high);
    let (sa, sb) = (da.length(), db.length());
    if !(sa > 0.0 && sb > 0.0) {
        return None;
    }
    let w = pb - pa;
    if !(w.length() > ROUNDING * (1.0 + pa.to_vec().length())) {
        return None;
    }
    let a = da * (-1.0 / sa);
    let b = db * (1.0 / sb);
    let n = a.cross(b);
    let nn = n.dot(n);
    if !(nn > 0.0) {
        return None;
    }
    let s = w.cross(b).dot(n) / nn;
    let t = w.cross(a).dot(n) / nn;
    // a NaN gap is no meeting shown
    let gap = ((pa + a * s) - (pb + b * t)).length();
    (s > 0.0 && t > 0.0 && gap <= apart).then(|| (s / sa).min(t / sb))
}

/// The factor the next step may be of the previous one, whose span's certified bound was
/// `bound`: `(aim / bound)^(1/4)`, at most 2. A span's bound grows at least as the step's
/// fourth power (the Hermite remainder), so this aims the next span at `aim` from the
/// evidence of the last: its fourth coefficient enclosed over its whole box, which can be
/// far above the knot's. The factor is continuous in the bound, so a span just under the
/// aim does not let the next double past it. Decided before the next span is solved; the
/// previous span stands with its bound (R16), it is not redone.
///
/// A step of `asked` that was cut short at a break says nothing of a longer one than was
/// asked, which was aimed at `aim` already: the next may be that long, and no longer.
fn grow(aim: f64, Last { took, asked, bound }: Last) -> f64 {
    let most = if took < asked { asked } else { 2.0 * took };
    if bound.is_finite() && bound > 0.0 {
        (took * fmath::powf(aim / bound, 0.25)).min(most)
    } else if bound == 0.0 {
        most
    } else {
        0.5 * took
    }
}

/// What sizes the step after a span `cut` short at a break, where `before` sized the step
/// that was cut (row `PF2552`). A span's bound is at least the proof's rounding, however short
/// the span, so a span the break cut to a sliver says only that the next may be its length
/// times a modest factor: grown from it, the steps after double up from the sliver
/// ([`grow`]'s cap), each a certified station, about 45 spans of creep from a span one unit
/// in the last place long (the twisted sweep's rail on its corner, row `PF2536`). Each bound
/// caps the fourth-order term from above, so the one that allows the longer step is the
/// better evidence: `before`, unless the cut span allows more. On a leg's first span nothing
/// came before: the next is sized as a first span is, by the step rule at its knot alone.
fn after_cut(aim: f64, before: Option<Last>, cut: Last) -> Option<Last> {
    let before = before?;
    Some(if grow(aim, cut) > grow(aim, before) {
        cut
    } else {
        before
    })
}

/// The last span a march made: its length, the length the step rules asked for where a break
/// cut it short, and its certified bound.
#[derive(Clone, Copy, Debug)]
struct Last {
    took: f64,
    asked: f64,
    bound: f64,
}

/// What a sampled march's step does at a knot line ([`Tracer::joint_sampled`]).
enum Sampled<'a> {
    /// It meets none its support turns across: the step as asked.
    Uncrossed,
    /// It crosses one, but the span to the crossing passes the tolerance: the step ends
    /// here, before the line.
    Before(f64),
    /// It crossed one: the tracer on the far piece.
    Crossed(Box<Tracer<'a>>),
}

impl Last {
    /// The span `s`, its step of `asked` where `cut_short`.
    fn of(s: &RailSpan, asked: f64, cut_short: bool) -> Self {
        let [a, b] = s.t();
        let took = (b - a).abs();
        Self {
            took,
            asked: if cut_short { asked } else { took },
            bound: worst(s),
        }
    }
}

/// The side a march along `dir` reads the spine from at a span's end; it reads the next
/// span's start from the other ([`RailKnot::side`]).
fn arriving(dir: f64) -> Approach {
    if dir > 0.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// One try of a march's step: the knot it ends at and the span to it.
type Tried = Result<(RailKnot, RailSpan), TraceError>;

/// A span's certified bound in space, over both rails.
fn worst(span: &RailSpan) -> f64 {
    let [a, b] = span.bound();
    a.max(b)
}

/// Where a constant ball (a round's, or an equal chamfer's) is wider than one of its faces by
/// the face's definition, that face, the ball's radius and the face's radius, the lesser where
/// both are (the pin's
/// `ball_wider_than_a_face_along_the_edge`, `narrower_than_the_ball_by_definition` and
/// `BlendQuadric::narrower_than_a_ball`): a sphere, a cylinder, or a torus by its tube, or a
/// revolution that is one by its definition ([`round_of`]), with the ball's centre (from the
/// foot at `seeds`, along the normal on the support's side) past its centre, its axis or its
/// tube's circle by more than the tolerance. Such a face curves toward the ball by one over
/// its radius at every point, so no ball of that radius touches it without cutting into it,
/// and one of a radius below the face's fits. Any other face is judged by its largest curvature
/// toward the ball at the edge's point `on_edge` (the pin's `BallIsRegular` focal test, which
/// its `refuse_irregular_balls` asks of every traced ball; here no ball was found, so the
/// face is read where the station was asked): curving tighter than the ball by more than the
/// focal margin there, it names one over that curvature. The size the refusal names is read
/// from the radius given here by [`run`] ([`TightZone::name`], row PF5624), as for the scan's.
/// That is the face's limit at the
/// station only: a face curving tighter elsewhere along the edge refuses the named size again
/// at its own stations ([`march_run`]'s focal test). `None` for any other size, for a ball on
/// the outer side, and for one no wider than the face (as wide collapses its offset, judged
/// elsewhere).
fn wider_than_a_face(
    tracer: &Tracer<'_>,
    faces: [FaceId; 2],
    seeds: [Point2; 2],
    on_edge: [Point2; 2],
    size: &DefSize,
) -> Option<(FaceId, f64, f64, Option<Owed>)> {
    // one ball of any section (the pin's `rolls_a_ball`, which reads the radii only): a round,
    // or a chamfer of equal offsets, whose ball the pin's constant-radius solver rolls with
    // its offsets fixed at the wedge (row `PF1682`, as [`ball_regular`] judges it)
    let DefSize::Constant(r) = size else {
        return None;
    };
    let r = r.mm();
    let mut least: Option<(FaceId, f64, f64, Option<Owed>)> = None;
    for (((s, uv), at), face) in tracer
        .blend
        .supports()
        .iter()
        .zip(seeds)
        .zip(on_edge)
        .zip(faces)
    {
        let surface = s.surface();
        let Some(n) = surface.normal(uv, ABOVE) else {
            continue;
        };
        let p = surface.point(uv);
        let off = n.as_vec() * (s.side().sign() * r);
        let Some((centre, radius)) = round_of(surface, p, tracer.tol) else {
            // any other face: its largest curvature toward the ball where the edge crosses
            // the station's plane (the pin's `BallIsRegular` focal test, `refuse_irregular_balls`,
            // read where no ball was found to judge): curving tighter than the offset, no ball
            // of that radius touches it there without cutting into it
            let k = curvature_toward(surface, at, off);
            if 1.0 - r * k < -FOCAL && least.is_none_or(|(_, _, w, _)| 1.0 / k < w) {
                least = Some((face, r, 1.0 / k, Some(Owed::BallNotEnclosed)));
            }
            continue;
        };
        let to = centre - p;
        let gap = to.length();
        if !(gap > 0.0) {
            continue;
        }
        // how far the ball's centre lies toward the face's centre: past it by more than the
        // tolerance where wider
        if off.dot(to) / gap - radius > tracer.tol && least.is_none_or(|(_, _, w, _)| radius < w) {
            least = Some((face, r, radius, None));
        }
    }
    least
}

/// Whether the centre of a ball with offsets `offsets` off its supports (each from its foot at
/// `seeds`, along the normal on the support's side) lies on the centre, the axis or the tube's
/// circle of a face that is a round by its definition ([`round_of`]) within the tolerance:
/// that face's offset collapses there, its contact is a whole circle (a sphere's: all of it),
/// and the centre stands still along the edge (row `PF1495`; the pin's
/// `classify_ball_on_collapsed_offset`, [`closed::still`] for a round of circular section,
/// here any section: a chamfer as wide as a corner round, solidcraft#2719). [`contact`]
/// reads no station there, decided.
fn collapses_on_a_face(tracer: &Tracer<'_>, seeds: [Point2; 2], offsets: [f64; 2]) -> bool {
    collapsed_face(tracer, seeds, offsets).is_some()
}

/// The support ([`collapses_on_a_face`]) on whose face the ball's centre stands still, the
/// first where both do.
fn collapsed_face(tracer: &Tracer<'_>, seeds: [Point2; 2], offsets: [f64; 2]) -> Option<usize> {
    tracer
        .blend
        .supports()
        .iter()
        .zip(seeds)
        .zip(offsets)
        .position(|((s, uv), r)| {
            let surface = s.surface();
            let Some(n) = surface.normal(uv, ABOVE) else {
                return false;
            };
            let p = surface.point(uv);
            let Some((centre, _)) = round_of(surface, p, tracer.tol) else {
                return false;
            };
            // the centre (the foot moved by the offset along the normal on the support's side)
            // at the face's own centre, within the tolerance
            let centre_at = p + n.as_vec() * (s.side().sign() * r);
            (centre_at - centre).length() <= tracer.tol
        })
}

/// The centre nearest `p` and the radius of a face that curves by one over its radius across
/// it at every point, read from its definition (the pin's `BlendQuadric` kinds `Sphere`,
/// `Cylinder` and `Torus`, which `narrower_than_a_ball` judges): a sphere's centre, a
/// cylinder's axis point nearest `p`, the point of a torus's tube circle nearest `p` with its
/// tube radius. A procedural revolution is read as the one it is by its definition (the pin
/// reads a surface of revolution through the recognisers of its net): a circle in a plane
/// through the axis revolved is the sphere of its radius about its centre where that centre
/// is on the axis, else the torus; a line along the axis revolved is the cylinder. Each test
/// is to `tol`: the generator within `tol` of that circle or line over its range, so the
/// revolution is within about `tol` of the quadric. `None` for any other surface, and for
/// `p` on a cylinder's axis or a torus's.
fn round_of(surface: &Surface, p: Point3, tol: f64) -> Option<(Point3, f64)> {
    // the point of the circle about the line through `o` along the unit `z`, of radius
    // `big`, nearest `p`
    let on_circle = |o: Point3, z: Vec3, big: f64| {
        let d = p - o;
        let flat = d - z * d.dot(z);
        let rho = flat.length();
        (rho > 0.0).then(|| o + flat * (big / rho))
    };
    let on_axis = |o: Point3, z: Vec3| o + z * (p - o).dot(z);
    match surface {
        Surface::Sphere(x) => Some((x.frame().origin(), x.radius().mm())),
        Surface::Cylinder(x) => {
            let f = x.frame();
            Some((on_axis(f.origin(), f.z().as_vec()), x.radius().mm()))
        }
        Surface::Torus(x) => {
            let f = x.frame();
            let at = on_circle(f.origin(), f.z().as_vec(), x.major().mm())?;
            Some((at, x.minor().mm()))
        }
        Surface::Procedural(s) => {
            let Definition::Revolution(rev) = s.definition() else {
                return None;
            };
            let (o, z) = (rev.origin(), rev.axis().as_vec());
            match rev.generator() {
                scx_surface::Generator::Line { origin, direction } => {
                    // along the axis over the range: a cylinder
                    let across = direction.cross(z).length() * rev.range().length();
                    let radial = origin - on_axis(o, z);
                    let off = radial - z * radial.dot(z);
                    let big = off.length();
                    (across <= tol && big > tol).then(|| (on_axis(o, z), big))
                }
                scx_surface::Generator::Conic { origin: c, a, b } => {
                    // a circle: square semi-diameters of one length
                    let small = a.length();
                    let normal = a.cross(b);
                    let nl = normal.length();
                    if !((a.length() - b.length()).abs() <= tol
                        && a.dot(b).abs() <= tol * small
                        && nl > 0.0)
                    {
                        return None;
                    }
                    // in a plane through the axis
                    let n = normal * (1.0 / nl);
                    if !(n.dot(z).abs() * small <= tol && (c - o).dot(n).abs() <= tol) {
                        return None;
                    }
                    let centre = o + z * (c - o).dot(z);
                    let big = (c - centre).length();
                    if big <= tol {
                        return Some((centre, small));
                    }
                    Some((on_circle(centre, z, big)?, small))
                }
                _ => None,
            }
        }
        _ => None,
    }
}

/// The largest principal curvature of `surface` at `uv` toward `to` (positive where the
/// surface bends towards that side): the largest root `k` of `det(II - k I) = 0` with the
/// normal turned to `to` (the pin's `sm_LargestCurvatureTowardBall`), in a frame square on the
/// surface: `E G - F^2`, which the pin divides by, is rounded away where the parameters shear
/// far along the surface (row `PF7319`: 0.8 read as 1.167). Zero where the surface
/// has no normal or degenerate partials there: nothing is refused on a reading that fails.
pub(crate) fn curvature_toward(surface: &Surface, uv: Point2, to: Vec3) -> f64 {
    let Some(n) = surface.normal(uv, ABOVE) else {
        return 0.0;
    };
    let n = n.as_vec();
    let n = if n.dot(to) < 0.0 { -n } else { n };
    let jet = surface.jet::<2>(uv, ABOVE);
    let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
        jet.get(1, 0),
        jet.get(0, 1),
        jet.get(2, 0),
        jet.get(1, 1),
        jet.get(0, 2),
    ) else {
        return 0.0;
    };
    let Some([[p, _], [q, r]]) = crate::end_tight::square_frame(su, sv) else {
        return 0.0;
    };
    // the second form in the frame, where the first is the identity
    let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
    let (h11, h12, h22) = (
        l * p * p,
        p * (l * q + m * r),
        l * q * q + 2.0 * m * q * r + nn * r * r,
    );
    let half = 0.5 * (h11 - h22);
    let k = 0.5 * (h11 + h22) + (half * half + h12 * h12).sqrt();
    if k.is_finite() { k } else { 0.0 }
}

/// How fast the spine's unit tangent turns at `t` on `side`, per unit of `t`:
/// `|C' x C''| / |C'|^2` (infinite where the spine has no direction); on a still end's
/// span (row `PF1246`) the same, `|D x D'| / |D|^2` with `C' = |t - t0| D`.
fn spine_turn(blend: &Blend, t: f64, side: Approach) -> f64 {
    let [d1, d2] = match blend.lead_at(t) {
        Some(l) => {
            let j = l.jet::<1>(t);
            let [d] = j.d;
            [j.point - Point3::ORIGIN, d]
        }
        None => blend.spine().jet::<2>(t, side).d,
    };
    let s2 = d1.length_squared();
    let w = d1.cross(d2).length() / s2;
    if w.is_nan() { f64::INFINITY } else { w }
}

/// How fast a support's unit normal turns along a rail moving at `duv` through the point of
/// `jet`, per unit of `t`: at most `|n'| / |n|` with `n = S_u x S_v` (infinite where the
/// surface has no normal there).
fn normal_turn(jet: &SurfaceJet<Vec3, 2>, duv: [f64; 2]) -> f64 {
    let g = |i, j| {
        jet.get(i, j)
            .unwrap_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN))
    };
    let (su, sv) = (g(1, 0), g(0, 1));
    let [du, dv] = duv;
    let dsu = g(2, 0) * du + g(1, 1) * dv;
    let dsv = g(1, 1) * du + g(0, 2) * dv;
    let n = su.cross(sv);
    let w = (dsu.cross(sv) + su.cross(dsv)).length() / n.length();
    if w.is_nan() { f64::INFINITY } else { w }
}

/// A rail standing in before the trace has built one: the line through the seed.
/// The support of closed edge `e` whose own seam its rails must cross ([`seam_crossed`]),
/// with that seam edge: `None` for an edge whose rails cross no support's seam.
pub(crate) fn seam_of_edge(body: &Brep, e: EdgeId) -> Option<(FaceId, EdgeId)> {
    let faces: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    let pair = <[FaceId; 2]>::try_from(faces).ok()?;
    let face = seam_crossed(body, e, pair)?;
    body.face(face)?.loops().find_map(|lp| {
        lp.uses().find_map(|u| {
            let x = u.record().edge;
            (x != e && lp.uses().filter(|w| w.record().edge == x).count() == 2).then_some((face, x))
        })
    })
}

/// The face of `faces` whose own seam a rail along closed edge `e` must cross
/// ([`TraceError::AtSeam`]): a NURBS face with no period, whose loop holding `e` holds another
/// edge twice. That edge cuts the face, so `e` runs in `uv` from one side of the cut to the
/// other, and so does each rail beside it (its strip to the edge lies in the face), yet
/// closes on itself in space: it meets the cut. Topology and the surface's kind only, so a
/// rail that would stop at the seam is refused before its march.
/// The pin's support for a chamfer on the closed edge `e` along the offset face surface `s`
/// (`prepare_closed_chamfer_supports`): [`Offset::closed_chamfer_support`]'s net and its
/// certified bound, the fit capped at the body's tolerance `tol` as the pin's. `None` for any
/// other section, edge or surface, and where the offset keeps itself as the support.
///
/// # Errors
///
/// [`TraceError::Support`] where no net is proved within the offset's bound, the budget's and
/// the stop's.
fn closed_chamfer_support(
    body: &Brep,
    e: EdgeId,
    s: &Surface,
    section: Section,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsSurface<3>, f64)>, TraceError> {
    let closed = body
        .edge(e)
        .is_some_and(|edge| edge.start().id() == edge.end().id());
    let Surface::Procedural(p) = s else {
        return Ok(None);
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(None);
    };
    if section != Section::Chord || !closed {
        return Ok(None);
    }
    o.closed_chamfer_support(tol, budget, stop)
        .map_err(|cause| TraceError::Support { edge: e, cause })
}

/// Whether a rail run on past one of its edge's open `ends` may reach the end of `n`'s domain
/// along its closed `axis` (row PF1602): a run on goes `far` past an end at most (the reach of
/// WR-609, read at the end's speed, plus the feet's setback), and the domain's end, the net's
/// end line (its domain is clamped there, [`unroll::closed_axis`]), lies in its control
/// points' box. An end line that cannot be read is taken as reached: the support is unrolled,
/// the route for a run that crosses it. A run that is not unrolled and still crosses the end is
/// refused off its support, as before.
fn runs_to_end(n: &NurbsSurface<3>, axis: ParamAxis, ends: &[Point3], far: f64) -> bool {
    if ends.is_empty() {
        return false;
    }
    let line = n.iso(axis, n.knot_vector(axis).domain().min());
    let Some(hull) = line
        .ok()
        .and_then(|c| Extent3d::hull(c.points().iter().map(|&[x, y, z]| Point3::new(x, y, z))))
    else {
        return true;
    };
    ends.iter()
        .any(|&p| Extent3d::spanning(p, p).is_none_or(|b| !(hull.min_distance(&b) > far)))
}

fn seam_crossed(body: &Brep, e: EdgeId, faces: [FaceId; 2]) -> Option<FaceId> {
    faces.into_iter().find(|&f| {
        laps_cut(body, e, f)
            && body.face(f).is_some_and(|face| {
                let d = face.surface().domain();
                d.u.period().is_none() && d.v.period().is_none()
            })
    })
}

/// The face of `faces` whose own seam meets `e` at a joined end and is crossed by `e`'s rail
/// before the joint (row PF2742): a NURBS face with no period that closes exactly along one
/// axis ([`unroll::closed_axis`]), whose loop holding `e` holds another edge twice (the face's
/// cut along its closing), and that edge ends at one of `e`'s joined vertices leaning back
/// along `e` there ([`leans_toward`] `e`, at the blend's `size`). Then the rail beside `e` on
/// that face, standing off its edge by about `size`, meets the cut before the joint and runs
/// on across it to the joint's section (20176's stem foot: links 14 and 22, each on the side
/// its end's cut leans to). The link across, which the cut leans away from, meets it past the
/// joint, which its run does not reach. A cut square to the chain at the joint (a drum's side
/// seam under its rim's joint, a roof's seam under its ridge) is met by both rails at the
/// joint's own section, within the zone: there is nothing to cross, and the face keeps its own
/// surface. Topology, the surface's kind, its exact closing and the tangents at the joint
/// only, decided before the march.
fn seam_at_joint(
    body: &Brep,
    e: EdgeId,
    faces: [FaceId; 2],
    joins: [Option<VertexId>; 2],
    size: f64,
) -> Option<FaceId> {
    faces.into_iter().find(|&f| {
        body.face(f).is_some_and(|face| {
            let d = face.surface().domain();
            let Surface::Nurbs(n) = face.surface() else {
                return false;
            };
            d.u.period().is_none()
                && d.v.period().is_none()
                && unroll::closed_axis(n).is_some()
                && face.loops().any(|lp| {
                    let twice = |x: EdgeId| lp.uses().filter(|u| u.record().edge == x).count() == 2;
                    lp.uses().any(|u| u.record().edge == e)
                        && lp.uses().any(|u| {
                            let x = u.record().edge;
                            x != e
                                && twice(x)
                                && body.edge(x).is_some_and(|xe| {
                                    joins.iter().flatten().any(|v| {
                                        (*v == xe.start().id() || *v == xe.end().id())
                                            && leans_toward(body, x, e, *v, size)
                                    })
                                })
                        })
                })
        })
    })
}

/// The face of `faces` whose own seam ends at an end of `e` where another asked edge on that
/// face turns from `e` (row `PF4882`: a cylinder's rim chamfered whole under a ridge roof, its
/// seam at the ridge's end), leaning back along `e` there ([`leans_toward`] `e`, at the blend's
/// `size`), or leaving it between the two rails' run-ons ([`between_run_ons`], row `PF6352`:
/// a box's corner on a sphere's NURBS twin, its seam down the sphere from the corner): a NURBS
/// face with no period that closes exactly along one axis, as
/// [`seam_at_joint`] reads it at a joined end. The rail beside `e` on that face meets the cut
/// before the turn's vertex and runs on across it to the turn's mitre, which cuts it back
/// where the two rails cross; the pin traces it so on the face's domain continued past its
/// seam. Topology, the surface's kind, its exact closing and the tangents at the vertex only,
/// decided before the march.
fn seam_at_turn(
    body: &Brep,
    e: EdgeId,
    faces: [FaceId; 2],
    joins: [Option<VertexId>; 2],
    rims: &closed::Rims<'_>,
    size: f64,
) -> Option<FaceId> {
    let edge = body.edge(e)?;
    let turns: Vec<VertexId> = edge
        .ends()
        .into_iter()
        .filter(|v| !joins.contains(&Some(*v)) && rims.runs_on(*v, e))
        .collect();
    if turns.is_empty() {
        return None;
    }
    faces.into_iter().find(|&f| {
        body.face(f).is_some_and(|face| {
            let d = face.surface().domain();
            let Surface::Nurbs(n) = face.surface() else {
                return false;
            };
            // the other asked edges on `f` at `v`: the turn's two blends share `f`
            let turning = |v: VertexId| -> Vec<EdgeId> {
                body.vertex(v).map_or_else(Vec::new, |vx| {
                    vx.edges()
                        .filter(|x| {
                            x.id() != e
                                && rims.is_asked(x.id())
                                && x.fins().any(|fin| fin.face == f)
                        })
                        .map(scx_brep::Edge::id)
                        .collect()
                })
            };
            // the seam leaning back along `e`, or leaving `v` between the run-ons of `e` and
            // the other blend's edge past `v` (row PF6352): either way one rail or the other
            // crosses it on the way to the mitre
            let crossed = |x: EdgeId, v: VertexId| {
                let others = turning(v);
                !others.is_empty()
                    && (leans_toward(body, x, e, v, size)
                        || others
                            .iter()
                            .any(|&o| between_run_ons(body, x, [e, o], v, size)))
            };
            d.u.period().is_none()
                && d.v.period().is_none()
                && unroll::closed_axis(n).is_some()
                && face.loops().any(|lp| {
                    let twice = |x: EdgeId| lp.uses().filter(|u| u.record().edge == x).count() == 2;
                    lp.uses().any(|u| u.record().edge == e)
                        && lp.uses().any(|u| {
                            let x = u.record().edge;
                            x != e
                                && twice(x)
                                && body.edge(x).is_some_and(|xe| {
                                    turns.iter().any(|&v| {
                                        (v == xe.start().id() || v == xe.end().id())
                                            && crossed(x, v)
                                    })
                                })
                        })
                })
        })
    })
}

/// Whether seam `x` leaves the turn's vertex `v` between the run-ons past `v` of its two edges
/// `pair` (row `PF6352`): inside the wedge of the two directions opposite the edges', off either
/// by more than the zone over the blend's `size` ([`leans_toward`]'s measure). Each rail runs on
/// past `v` to the turn's mitre where they cross, so the seam between the run-ons is crossed by
/// one of them. Two edges running on from one another (a rim a seam's vertex splits) have no
/// wedge, wherever the seam leaves, and a tangent that cannot be read lies between nothing.
fn between_run_ons(body: &Brep, x: EdgeId, pair: [EdgeId; 2], v: VertexId, size: f64) -> bool {
    let on = |e: EdgeId| crate::runout::leaving(body, e, v);
    let (Some(seam), [Some(a), Some(b)]) = (on(x), pair.map(on)) else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    // the run-ons -a and -b turn one to the other about `up`, by the sine that is its length
    let up = a.cross(b);
    let Some(axis) = up.normalized().map(Vec3::from) else {
        return false;
    };
    up.length() * size > zone
        && (-a).cross(seam).dot(axis) * size > zone
        && seam.cross(-b).dot(axis) * size > zone
}

/// Whether the closed edge `e` runs once round the NURBS face `f` across its own cut (an edge
/// its loop holds twice), as [`seam_crossed`] reads it, whether or not the net has its period.
fn laps_cut(body: &Brep, e: EdgeId, f: FaceId) -> bool {
    body.edge(e)
        .is_some_and(|edge| edge.start().id() == edge.end().id())
        && body.face(f).is_some_and(|face| {
            matches!(face.surface(), Surface::Nurbs(_))
                && face.loops().any(|lp| {
                    let twice = |x: EdgeId| lp.uses().filter(|u| u.record().edge == x).count() == 2;
                    lp.uses().any(|u| u.record().edge == e)
                        && lp
                            .uses()
                            .any(|u| u.record().edge != e && twice(u.record().edge))
                })
        })
}

/// `cell`, which crosses the end of `domain` along `axis` (length `l`), as its two halves
/// named inside the domain: the part before the end, and the part past it moved back by `l`.
/// `None` for a cell that does not cross an end.
fn seam_halves(cell: Extent2d, axis: ParamAxis, l: f64, domain: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi, d) = match axis {
        ParamAxis::U => (cell.x_min(), cell.x_max(), domain.x_interval()),
        ParamAxis::V => (cell.y_min(), cell.y_max(), domain.y_interval()),
    };
    let (cut, back) = if lo < d.max() && d.max() < hi {
        (d.max(), -l)
    } else if lo < d.min() && d.min() < hi {
        (d.min(), l)
    } else {
        return None;
    };
    let part = |a: f64, b: f64, by: f64| match axis {
        ParamAxis::U => Extent2d::from_bounds(a + by, cell.y_min(), b + by, cell.y_max()),
        ParamAxis::V => Extent2d::from_bounds(cell.x_min(), a + by, cell.x_max(), b + by),
    };
    let (near, past) = if back < 0.0 {
        (part(lo, cut, 0.0)?, part(cut, hi, back)?)
    } else {
        (part(cut, hi, 0.0)?, part(lo, cut, back)?)
    };
    Some([near, past])
}

/// A seed blend's rail before it is traced: the seed at every spine parameter, so the
/// blend's class ([`Blend::exact`], read at the spine's middle) reads the seed's point
/// (row `PF35`: a line through the seed read a point the spine's middle parameter off it,
/// and a ring's outer rim took its inner rim's round).
fn placeholder(seed: Point2) -> Result<Curve2, TraceError> {
    closed::constant2(seed).ok_or(TraceError::Stopped)
}

/// The spans a march takes up to a joint, each with the tracer it was proved on and the knot
/// it ends at, and the joint.
type Crossed<'a> = (Vec<(Tracer<'a>, RailKnot, RailSpan)>, RailJoint);

/// An exit search's answer: the exit's parameters and station, if it finds one.
type Exit = Option<([f64; 2], Station)>;

impl<'a> Tracer<'a> {
    fn face(&self, j: usize) -> Result<scx_brep::Face<'a>, TraceError> {
        let id = self
            .faces
            .get(j)
            .copied()
            .ok_or(TraceError::NotTwoFaces { edge: self.edge })?;
        self.body
            .face(id)
            .ok_or(TraceError::NotTwoFaces { edge: self.edge })
    }

    /// `cell` moved by whole periods of face `j`'s surface towards the face's uv box.
    fn wrap(&self, j: usize, cell: Extent2d) -> Result<Extent2d, TraceError> {
        let unrolled = self.unrolled.get(j).copied().flatten();
        Ok(wrapped(self.face(j)?, cell, unrolled))
    }

    /// Whether rail `j` is read on its face at every station: continued past it
    /// ([`trace_past`]) or along its far edge ([`along_far_edge`]).
    fn on_throughout(&self, j: usize) -> bool {
        self.past.get(j) == Some(&true) || self.far_edge.get(j).is_some_and(Option::is_some)
    }

    /// The foot `at` on support `k` taken to the turn of `near` ([`same_turn`]), the foot it
    /// continues. The copies of an unrolled support hold the same points, so an inversion on it
    /// answers on any of them: a run started on an outer copy, its rail going outward, ran off
    /// the copy's end onto its last span's polynomial, no part of the face (row `PF7289`).
    fn on_turn(&self, k: usize, at: Point2, near: Point2) -> Point2 {
        self.blend.supports().get(k).map_or(at, |s| {
            let unrolled = self.unrolled.get(k).copied().flatten();
            same_turn(at, near, s.surface().domain(), unrolled)
        })
    }

    fn point_side(&self, j: usize, uv: Point2) -> Result<UvSide, TraceError> {
        if self.on_throughout(j) {
            return Ok(UvSide::Inside);
        }
        self.region_side(j, uv)
    }

    /// Which side of face `j`'s own region `uv` lies, a rail continued past its face
    /// ([`trace_past`]) included: [`UvSide::Near`] where the region cannot tell.
    fn region_side(&self, j: usize, uv: Point2) -> Result<UvSide, TraceError> {
        // a face whose region cannot tell the point is near its boundary there
        let face = self.face(j)?;
        let cell = Extent2d::from_point(uv + self.inward.get(j).copied().unwrap_or_default())
            .ok_or_else(|| TraceError::RegionUnproved { face: face.id() })?;
        let p = wrapped(face, cell, self.unrolled.get(j).copied().flatten()).mid();
        Ok(self
            .sides
            .of(face, |s| s.side_of_point(p))
            .unwrap_or(UvSide::Near))
    }

    fn cell_side(&self, j: usize, cell: Extent2d) -> Result<UvSide, TraceError> {
        if self.on_throughout(j) {
            return Ok(UvSide::Inside);
        }
        let c = self.wrap(j, cell)?;
        let by = self.inward.get(j).copied().unwrap_or_default();
        let c = Extent2d::from_corners(c.min() + by, c.max() + by).unwrap_or(c);
        let face = self.face(j)?;
        // a cell across an unrolled support's seam is its two halves, each named on the
        // face: inside (or outside) where both are
        if let Some((axis, l)) = self.unrolled.get(j).copied().flatten()
            && let Surface::Nurbs(n) = face.surface()
            && let Some(halves) = seam_halves(c, axis, l, n.domain())
        {
            let sides = halves.map(|h| {
                self.sides
                    .of(face, |s| s.side_of(h))
                    .unwrap_or(UvSide::Near)
            });
            return Ok(match sides {
                [UvSide::Inside, UvSide::Inside] => UvSide::Inside,
                [UvSide::Outside, UvSide::Outside] => UvSide::Outside,
                _ => UvSide::Near,
            });
        }
        Ok(self
            .sides
            .of(face, |s| s.side_of(c))
            .unwrap_or(UvSide::Near))
    }

    /// The span between two knots, in increasing parameter.
    fn span(&self, a: &RailKnot, b: &RailKnot) -> Result<RailSpan, RailError> {
        let (a, b) = if a.t() < b.t() { (a, b) } else { (b, a) };
        // a sampled trace's joint (`Tracer::joint_sampled`) proves nothing: its spans stay
        // sampled
        match &self.entry {
            _ if self.sampled() => self.blend.rail_span_sampled(a, b),
            Some(j) if a.t() == j.t || b.t() == j.t => self.blend.rail_span_at(a, b, j),
            _ => self.blend.rail_span(a, b),
        }
    }

    /// Whether this trace is the pin's sampled one: a rail unrolled across its face's own
    /// seam (research 80 `SE1j`), or a march whose box test holds its steps far under the
    /// rails' own ([`Tracer::contracted`], row `BB1b`). Its knots and spans are solved and
    /// measured in `f64` ([`Blend::rail_knot_sampled`], [`Blend::rail_span_sampled`]), and
    /// its face is recorded as owing [`Run::sampled`].
    ///
    /// A chamfer held along its faces' sections ([`Blend::held_along`]) is sampled too, read
    /// from the blend: the station's series holds the sections' lengths still along the spine,
    /// so a certified rail had the wrong slope at each knot and a bound that did not hold it
    /// (row `PF6732`). Its run owes [`Owed::ChamferAlong`] ([`Run::sampled`]).
    fn sampled(&self) -> bool {
        self.sampled.is_some() || self.blend.held_along()
    }

    /// Whether a sampled march reads each piece of the spine by itself, ending a span at every
    /// knot the feet turn at (row PF4411): the trace the caller samples, and a chamfer held
    /// along its sections, as its certified march did. The pin's other sampled traces step
    /// across.
    fn stops_at_spine_knots(&self) -> bool {
        self.knots_by_newton() || self.blend.held_along()
    }

    /// Whether a seam ball may bound two cylinders' meeting ([`seam_ball::ends`], row
    /// PF5143): only on the trace the caller samples (row PF5355), the decision site
    /// `SampledTrace`'s sampled arm under `Proofs::Sample` (`Owed::SampledTrace`), whose
    /// sampled march from that ball the pin's is. A run sampled for its own reason (a seam
    /// unrolled, a round's net, the contraction), which Prove takes too, keeps the edge's
    /// plane there, as a certified one does; under `Proofs::Sample` one unrolled at a seam with
    /// an end where its faces meet tangentially is the caller's sampled trace (row PF6047).
    fn bounds_cylinder_pair(&self) -> bool {
        self.sampled == Some(Owed::SampledTrace)
    }

    /// Whether the march solves its knots by Newton alone ([`Blend::rail_knot_sampled_from`],
    /// row PF3872): only the trace the caller samples (`Owed::SampledTrace`, made by the
    /// decision site's sampled arm under `Proofs::Sample`). The pin's other sampled traces
    /// (across a seam, on a round, held by the contraction), which Prove mode takes too, keep
    /// their proved knot stations, but for a run across a seam with an end where its faces meet
    /// tangentially, which is the caller's under `Proofs::Sample` (row PF6047). A knot with a foot past its support's own domain is
    /// proved there too (row PF4119, [`Tracer::knot_at_once`]).
    fn knots_by_newton(&self) -> bool {
        self.sampled == Some(Owed::SampledTrace)
    }

    /// The rail knot at the station `s`, the spine read from `side`: certified, or sampled on
    /// a sampled trace.
    fn rail_knot(&self, s: &Station, side: Approach) -> Result<RailKnot, RailError> {
        if self.sampled() {
            self.blend.rail_knot_sampled(s, side)
        } else {
            let k = self.blend.rail_knot(s, side)?;
            self.joined(&k)?;
            Ok(k)
        }
    }

    /// The first knot of a piece that starts at the station `s` and runs along `dir`: a held
    /// chamfer's sampled rate is read on the piece's own side of it
    /// ([`Blend::rail_knot_sampled_at_end`], row `PF1992`); else [`Self::rail_knot`].
    fn first_knot(&self, s: &Station, dir: f64) -> Result<RailKnot, RailError> {
        if self.blend.held_along() {
            self.blend.rail_knot_sampled_at_end(s, arriving(-dir))
        } else {
            self.rail_knot(s, Approach::Above)
        }
    }

    /// [`Self::rail_knot`] at the end `s` of the piece on `side` of it: a held chamfer's sampled
    /// rate is read on that side alone ([`Blend::rail_knot_sampled_at_end`], row `PF1992`).
    fn end_knot(&self, s: &Station, side: Approach) -> Result<RailKnot, RailError> {
        if self.blend.held_along() {
            self.blend.rail_knot_sampled_at_end(s, side)
        } else {
            self.rail_knot(s, side)
        }
    }

    /// The proved station of the knot `k` ([`Blend::knot_station`]): its own, or, for a knot
    /// of the trace the caller samples (solved by Newton alone, row PF3872), the station
    /// proved from the same seed where an exit reads one.
    fn knot_station(&self, k: &RailKnot) -> Result<Station, TraceError> {
        self.blend
            .knot_station(k)
            .map_err(|cause| TraceError::Station {
                edge: self.edge,
                cause,
            })
    }

    /// The knot `k`, at a knot of the spine, for the span on its other side
    /// ([`Blend::rail_knot_across`]).
    fn rail_knot_across(&self, k: &RailKnot) -> Result<RailKnot, RailError> {
        let k = self.blend.rail_knot_across(k)?;
        self.joined(&k)?;
        Ok(k)
    }

    /// Refuses the knot `k` where its feet jump by more than the tolerance across a kink of
    /// the spine: a span with an end there has a bound over the tolerance at any length.
    fn joined(&self, k: &RailKnot) -> Result<(), RailError> {
        let jump = self.blend.rail_jump(k);
        if jump > self.tol {
            Err(RailError::SpineKink { t: k.t(), jump })
        } else {
            Ok(())
        }
    }

    /// This tracer on `blend`, a span with an end at `entry`'s parameter owing it.
    fn on(&self, blend: Blend, entry: JointEnd) -> Self {
        Tracer {
            blend,
            entry: Some(entry),
            sides: self.sides.clone(),
            ..*self
        }
    }

    /// The march's step from `cur` towards `t1` (along `dir`) across the one knot line the
    /// rails meet there, as the pin crosses a `C0` knot with a sided station (research 80,
    /// `BL45c` decision 3): the [`RailJoint`] past `cur`, the tracer on its near piece and
    /// its spans from `cur` to the joint (one, but for knots of the spine
    /// between). `None` where the line is not found or the joint
    /// is not proved (the caller's refusal stands).
    fn cross(
        &self,
        cur: &RailKnot,
        t1: f64,
        dir: f64,
        budget: &mut Budget,
    ) -> Result<Option<Crossed<'a>>, TraceError> {
        // a step that stops at the spine's knot may stop just short of a line there
        let past = if self.blend.at_spine_knot(t1) {
            JOINT_REACH
        } else {
            0.0
        };
        let reach = (t1 - cur.t()).abs().max(JOINT_REACH) + past;
        let from = cur.near().uv;
        let Some(line) = self.blend.crossed_line(from, cur.ahead(dir * reach)) else {
            return Ok(None);
        };
        // the crossing predicted along the crossed unknown's stored rate
        let i = 2 * line.support + usize::from(line.axis == ParamAxis::V);
        let (x, v) = (
            cur.x().get(i).copied().unwrap_or(f64::NAN),
            cur.velocity().get(i).copied().unwrap_or(f64::NAN),
        );
        let lead = (line.knot - x) / v;
        let tc = cur.t()
            + if lead * dir >= 0.0 && lead.abs() <= reach {
                lead
            } else {
                dir * reach
            };
        budget.charge(6)?;
        let Ok(joint) = self
            .blend
            .rail_joint(line, tc, cur.ahead(tc - cur.t()), dir)
        else {
            return Ok(None);
        };
        if !((joint.t - cur.t()) * dir > 0.0) {
            return Ok(None);
        }
        let mut spans = Vec::new();
        let mut from = *cur;
        // the spine's knots between, each the end of a span on the near piece: the crossed
        // unknown's rate keeps its sign over every one, so the line is met at the joint only
        while let Some(k) = self.blend.spine_knot_between(from.t(), joint.t) {
            let near = self.on(
                joint.near.clone(),
                JointEnd {
                    t: k,
                    by: [0.0; 4],
                    ..joint.near_end
                },
            );
            budget.charge(4)?;
            let Ok(st) = near.blend.station_from(k, from.ahead(k - from.t())) else {
                return Ok(None);
            };
            let Ok(knot) = near.rail_knot(&st, arriving(dir)) else {
                return Ok(None);
            };
            let Ok(span) = near.span(&from, &knot) else {
                return Ok(None);
            };
            let Ok(next) = near.rail_knot_across(&knot) else {
                return Ok(None);
            };
            spans.push((near, knot, span));
            from = next;
        }
        let near = self.on(joint.near.clone(), joint.near_end);
        budget.charge(2)?;
        let Ok(span) = near.span(&from, &joint.near_knot) else {
            return Ok(None);
        };
        spans.push((near, joint.near_knot, span));
        Ok(Some((spans, joint)))
    }

    /// The next step's length from `k`, the least of three rules decided at the knot:
    ///
    /// - the Hermite remainder `h^4 / 16 |x_4|` aimed at a share of the tolerance, per
    ///   unknown, through the support's partials there;
    /// - the turn: the spine's tangent and each support's normal along the rail turn by at
    ///   most [`TURN`] over the span, so the span's Krawczyk box sees the system's Jacobian
    ///   vary by a bounded share;
    /// - the contraction: [`RailKnot::rate`] times the step at most [`CONTRACTION`], so the
    ///   span's box test, run on the box its feet sweep, contracts.
    ///
    /// The march then caps it by the previous span ([`grow`]). A span the test still refuses
    /// is a typed error; it is not retried smaller.
    fn step(&self, k: &RailKnot) -> f64 {
        self.own_step(k).min(CONTRACTION / k.rate())
    }

    /// The step the rails' own shape asks at `k`: the Hermite remainder at [`AIM`] of the
    /// tolerance and the turn at [`TURN`], without the box test's contraction limit.
    fn own_step(&self, k: &RailKnot) -> f64 {
        let x = k.x();
        let dx = k.velocity();
        let fourth = k.fourth();
        let aim = AIM * self.tol;
        let mut h = f64::INFINITY;
        let mut rate = spine_turn(&self.blend, k.t(), k.side());
        for (j, support) in self.blend.supports().iter().enumerate() {
            let at = |v: [f64; 4], i: usize| v.get(2 * j + i).copied().unwrap_or(0.0);
            let uv = Point2::new(at(x, 0), at(x, 1));
            let jet = support.surface().jet::<2>(uv, ABOVE);
            let partials = [jet.get(1, 0), jet.get(0, 1)];
            for (i, p) in partials.iter().enumerate() {
                let scale = p.map_or(f64::INFINITY, Vec3::length);
                let f = fourth.get(2 * j + i).copied().unwrap_or(f64::INFINITY);
                let hi = fmath::powf(16.0 * aim / (f * scale), 0.25);
                if hi.is_finite() || hi.is_nan() {
                    h = h.min(if hi.is_nan() { 0.0 } else { hi });
                }
            }
            rate = rate.max(normal_turn(&jet, [at(dx, 0), at(dx, 1)]));
        }
        if rate > 0.0 {
            h = h.min(TURN / rate);
        }
        h
    }

    /// Whether the certified march from the first knot `k0` is held by its box test alone to
    /// steps over [`CONTRACTED`] times shorter than the rails' own shape asks ([`own_step`],
    /// at most the edge's own length, so a rail on a plane, which asks no limit, is not):
    /// the station system's interval evaluation then overestimates by far more than the
    /// rails curve (a support whose centre lies far off, a sphere of radius 800 under a
    /// round of 2), and the march would take tens of thousands of certified knots where the
    /// pin's sampled trace (`blend::fillet_solver`) takes tens. Such a trace is the pin's
    /// (row `BB1b`, [`Owed::TraceContraction`]).
    ///
    /// So is one whose first knot's contraction step, taken [`MAX_SPANS`] times, falls short
    /// of the longer leg from the knot to the edge's ends (row `PF1077`): the march could not
    /// reach the end under its own cap, and would stop with [`TraceError::Stalled`]. A
    /// cylinder's rim rounded just short of its radius is one (a spindle torus, traced): its
    /// rail on the cap circles the axis at `R - r`, and the step shrinks with that distance
    /// (3e-6 at 1e-3), where its own shape asks only about a hundred times more.
    ///
    /// [`own_step`]: Tracer::own_step
    fn contracted(&self, k0: &RailKnot) -> bool {
        let own = self
            .own_step(k0)
            .min((self.edge_t[1] - self.edge_t[0]).abs());
        let step = CONTRACTION / k0.row_rate();
        let [a, b] = self.edge_t;
        let leg = (k0.t() - a).abs().max((b - k0.t()).abs());
        !self.sampled() && (CONTRACTED * step < own || step * (MAX_SPANS as f64) < leg)
    }

    fn station_at(
        &self,
        a: &RailKnot,
        b: &RailKnot,
        t: f64,
        budget: &mut Budget,
    ) -> Result<Station, TraceError> {
        budget.charge(1)?;
        self.blend
            .station_from(t, RailKnot::between(a, b, t))
            .map_err(|cause| TraceError::Station {
                edge: self.edge,
                cause,
            })
    }

    /// Whether rail `j`'s foot at `end`, the station at a join `v`, lies on a boundary edge
    /// of its face that ends at `v` and across which the face runs on smoothly (BL31): the
    /// rail continues onto the face across, which holds the join, so it does not leave
    /// there. Its crossing is a tangent contact with the surface across (a double root), so
    /// [`crate::leaves`] could never certify it; this is the plan's join, not an exit.
    fn on_seam_at_join(
        &self,
        j: usize,
        v: VertexId,
        plain: bool,
        end: &FeetNear,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let (Some(&face), Some(&foot)) = (self.faces.get(j), end.feet.get(j)) else {
            return Ok(false);
        };
        let Ok(cands) = crate::leave::candidates(self.body, self.edge, face) else {
            return Ok(false);
        };
        for c in cands.iter().filter(|c| c.ends.iter().any(|(w, _)| *w == v)) {
            budget.charge(1)?;
            let domain = Extent1d::new(c.interval[0], c.interval[1]);
            let near = match c.curve.invert_within(foot, domain.as_ref(), budget, stop) {
                Ok(Inversion::Inside(f)) => f.distance <= self.tol + c.accuracy,
                Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                // off the edge's span, or no answer: not on the seam, the exit stands
                Ok(Inversion::Outside(_)) | Err(_) => false,
            };
            if !near {
                continue;
            }
            match crate::sides(self.body, c.edge, self.scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => return Ok(true),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => {}
            }
            // a plain Join (not across a sharp side edge) is where the plan read the one side
            // edge between the links' faces smooth, the rounds' reach and the creases near
            // taken into account (`plan::side_at`, row PF2725): the rail runs on across it as
            // across a seam, as the plan joined the links (row PF2876)
            if plain && self.body.vertex(v).is_some_and(|x| x.edges().count() == 3) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the spine at `t` lies within the zone of its point at the join's parameter
    /// `limit` (row `PF2971`).
    fn near_join_section(&self, t: f64, limit: f64) -> bool {
        let spine = self.blend.spine();
        let a = spine.jet::<0>(t, Approach::Above).point;
        let b = spine.jet::<0>(limit, Approach::Above).point;
        a.distance(b) <= self.body.resolution().zone().mm()
    }

    /// Whether `foot` lies within the tolerance and the edge's accuracy of a seam of `face`
    /// (an edge both of whose fins are on it) that ends at `v` (row `PF2971`).
    fn on_own_seam_at(
        &self,
        face: FaceId,
        v: VertexId,
        foot: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Some(f) = self.body.face(face) else {
            return Ok(false);
        };
        for lp in f.loops() {
            for u in lp.uses() {
                let edge = u.edge();
                if edge.fins().any(|fin| fin.face != face)
                    || (edge.start().id() != v && edge.end().id() != v)
                {
                    continue;
                }
                let Ok((curve, [a, b])) = curve_of(self.body, edge.id()) else {
                    continue;
                };
                budget.charge(1)?;
                let domain = Extent1d::new(a, b);
                match curve.invert_within(foot, domain.as_ref(), budget, stop) {
                    Ok(Inversion::Inside(n))
                        if n.distance <= self.tol + accuracy(self.body, edge) =>
                    {
                        return Ok(true);
                    }
                    Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                    Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                    Ok(_) | Err(_) => {}
                }
            }
        }
        Ok(false)
    }

    /// Whether the stations' planes fold at `k` (row `BL44`): `|C'|^2 - (P - C) . C''` not
    /// above zero, `C` the spine at `k`'s parameter and `P` the ball's centre. Differentiating
    /// the plane `(P - C(t)) . C'(t) = 0` along the centre's path, the centre's rate along
    /// it as the spine runs on has this sign: past zero the planes meet between the spine
    /// and the centre and the centre runs back. One spine jet per knot.
    ///
    /// On a still end's span (row `PF1246`, curvature proved finite at the end) the same test
    /// is `1 - (P - C) . K > 0`, `K` the spine's curvature vector read from `D = C' / s`,
    /// `s = |t - t0|`: `D'_perp / (s |D|^2)`, and at the end itself its limit
    /// `+-D''_perp / |D|^2` (`+` at the spine's start, `-` at its end). That
    /// is `g / |C'|^2` with the plane's own row `(P - C) . D = 0` taken as held, which a
    /// station holds to its solve: read through `C''` it is that row's residual over `s^2`.
    ///
    /// A chamfer held from the edge ([`DefSize::Chords`], row `PF1992`) is read at its feet as
    /// well: its section is the chord between them, on which the test is linear in `P`, so the
    /// chord is progressive where both feet are (the pin's `ball_is_regular` reads every point
    /// of its section so). Past zero a foot runs back along its face as the spine runs on and
    /// its rail folds over itself: on a flat cut into a shaft the flat's rail, offset `d` from
    /// the edge in the flat, folds where `d` passes the edge's radius of curvature in the flat
    /// (t2 1221zzOP). A foot its face's region reads outside is not (a rail continued past its
    /// face included): there the sheet runs on past the face, to be cut back by the face beyond it, and its fold past the foot's face
    /// is cut away with it (row PF5366's chamfer of 10.2 past the hole's wall, its wall foot
    /// under the bottom: the chord's zero 0.2 under it, the sheet trimmed at it). Where the
    /// region cannot tell, the foot counts.
    /// perf: one region read per foot, only where that foot reads folded
    fn folds(&self, k: &RailKnot) -> bool {
        let t = k.t();
        let near = k.near();
        let [f0, f1] = near.feet;
        let [uv0, uv1] = near.uv;
        let feet = matches!(self.blend.size(), DefSize::Chords(_))
            .then_some([(f0, Some((0, uv0))), (f1, Some((1, uv1)))]);
        // the centre, then a held chamfer's feet with their faces' indices and parameters
        let on_face = |foot: Option<(usize, Point2)>| {
            foot.is_none_or(|(j, uv)| !matches!(self.region_side(j, uv), Ok(UvSide::Outside)))
        };
        let mut points = core::iter::once((near.centre, None)).chain(feet.into_iter().flatten());
        let j = self.blend.spine().jet::<2>(t, k.side());
        if let Some(l) = self.blend.lead_at(t) {
            let dj = l.jet::<2>(t);
            let d = dj.point - Point3::ORIGIN;
            let [d1, d2] = dj.d;
            let n2 = d.length_squared();
            let perp = |v: Vec3| v - d * (v.dot(d) / n2);
            let s = l.factor(t);
            let curv = if s == 0.0 {
                perp(d2) * (l.sense() / n2)
            } else {
                perp(d1) * (1.0 / (s * n2))
            };
            return points.any(|(p, at)| !(1.0 - (p - j.point).dot(curv) > 0.0) && on_face(at));
        }
        let [d1, d2] = j.d;
        let speed = d1.length_squared();
        points.any(|(p, at)| {
            let runs_on = speed - (p - j.point).dot(d2) > 0.0;
            !(runs_on || at.is_some() && self.runs_back_within_tol(p, t)) && on_face(at)
        })
    }

    /// Whether the held foot `p` of the station at `t`, read as running back there, runs back by no
    /// more than the tolerance over the whole stretch of the edge on which it does. Its rate along
    /// the spine is `1 - (P - C) . K`. From `t` both ways, in eighths of the way it takes to cover
    /// the tolerance at the rate read at `t`, the ways back are added up until the foot runs on or
    /// the edge ends; a stretch not at its end by then runs back further. `p` is taken as at rest,
    /// which it is to within the tolerance on such a stretch.
    ///
    /// A foot nearly at rest is read as running back by the spine's own rounding: the rim of a hole
    /// through a round, a curve of the intersector's, is bent by 0.1 per mm at its two ends, where a
    /// foot 9.999 off moves on at the rate 1e-4, and the curve's second derivative there gives 2e-5
    /// and -9e-5 (row PF7147's body).
    fn runs_back_within_tol(&self, p: Point3, t: f64) -> bool {
        const STEPS: u32 = 8;
        let rate = |t: f64, side: Approach| {
            let j = self.blend.spine().jet::<2>(t, side);
            let [d1, d2] = j.d;
            let speed = d1.length_squared();
            (1.0 - (p - j.point).dot(d2) / speed, speed.sqrt())
        };
        let (at, speed) = rate(t, Approach::Above);
        let step = self.tol / (at.abs() * speed) / f64::from(STEPS);
        // at no rate at all nothing says how far the foot runs
        if !step.is_finite() {
            return false;
        }
        let mut back = 0.0;
        for (dir, side) in [(-1.0, Approach::Above), (1.0, Approach::Below)] {
            let mut ended = false;
            for i in 1..=STEPS {
                let to = t + dir * step * f64::from(i);
                if !self.inside_edge(to) {
                    ended = true;
                    break;
                }
                let (r, speed) = rate(to, side);
                if r > 0.0 {
                    ended = true;
                    break;
                }
                back -= r * speed * step;
            }
            if !ended {
                return false;
            }
            // the last part of a step, at the rate read at `t`
            back += at.abs() * speed * step;
        }
        back <= self.tol
    }

    fn inside_edge(&self, t: f64) -> bool {
        let [a, b] = self.edge_t;
        a <= t && t <= b
    }

    /// Where the march toward a vanishing end ([`TraceEnd::Vanishes`]) stops short of it with
    /// `err`, the leg closed: a piece from `cur` to the vertex's feet, certified
    /// backward ([`Blend::tangent_close`]). Where that one is not certified, one from
    /// nearer the end ([`Tracer::approach`]). `err` where that end does not vanish or neither
    /// piece is certified. A piece shorter than the resolution is not kept: the leg closes
    /// from a station further back ([`Tracer::close_from_back`]).
    #[allow(clippy::too_many_arguments)]
    fn close(
        &self,
        cur: &RailKnot,
        dir: f64,
        mut leg: Leg,
        back: Option<&Back>,
        err: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Leg, TraceError> {
        match self.closing(cur, dir, None, budget, stop)? {
            Closing::Closed(t_end, c) => self.closed(dir, leg, (back, t_end, c), err, budget, stop),
            Closing::OffFace(..) | Closing::Unproved => {
                // past a joint the next stations are the far piece's tracer's
                if leg.joints.is_empty() && self.approach(cur, dir, &mut leg, budget, stop)? {
                    Ok(leg)
                } else {
                    Err(err)
                }
            }
        }
    }

    /// Where a step from `cur` toward a vanishing end failed, with both rails open: the leg
    /// closed from `cur` or, where no piece is certified there, from a station nearer the end.
    /// The stations are a quarter of what is left apart, or less where the span is not
    /// certified, so the piece kept is one of the longest there are: the round's net is hard
    /// to certify where its last station is near the end. A rail that crosses the run's own
    /// edge and stays within its accuracy has not left its face ([`Own`]). `false`, and the leg
    /// as it was, where [`APPROACH`] tries find none.
    fn approach(
        &self,
        cur: &RailKnot,
        dir: f64,
        leg: &mut Leg,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Some(t_end) = self.vanishes(dir) else {
            return Ok(false);
        };
        if leg.exits != [None, None] {
            return Ok(false);
        }
        let own = Own::new(self.body, self.edge, stop)?;
        let open = [true, true];
        let held = leg.spans.len();
        let mut cur = *cur;
        let mut share = APPROACH_SHARE;
        let mut moved = true;
        for _ in 0..APPROACH {
            stop.check()?;
            if moved {
                match self.closing(&cur, dir, None, budget, stop)? {
                    Closing::Closed(_, c) if self.short(c.from(), c.to()) => break,
                    Closing::Closed(t_end, c)
                        if self.closing_on_faces(
                            &c,
                            open,
                            CELL_DEPTH,
                            Some(&own),
                            budget,
                            stop,
                        )? =>
                    {
                        leg.reached = t_end;
                        leg.close = Some(c);
                        return Ok(true);
                    }
                    _ => {}
                }
            }
            let t1 = cur.t() + share * (t_end - cur.t());
            let next = self
                .knot_free(&cur, t1)
                .and_then(|()| self.knot_at_once(&cur, t1, budget));
            let (knot, span) = match next {
                Ok((k, s)) if worst(&s) <= self.tol && !self.folds(&k) => (k, s),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                Ok(_) | Err(_) => {
                    share *= 0.5;
                    moved = false;
                    continue;
                }
            };
            let mut leaves = false;
            for j in 0..2 {
                leaves |= self.exits_past(&own, j, &cur, &knot, &span, dir, budget, stop)?;
            }
            if leaves {
                break;
            }
            leg.spans.push(span);
            cur = knot;
            moved = true;
        }
        leg.spans.truncate(held);
        Ok(false)
    }

    /// Whether rail `j` leaves its face in the span `cur..knot` (along `dir`,
    /// [`Tracer::exit`]) other than by crossing the run's own edge and staying within its
    /// accuracy up to `knot`: read where it crosses, at `knot` and halfway between.
    #[allow(clippy::too_many_arguments)]
    fn exits_past(
        &self,
        own: &Own<'_>,
        j: usize,
        cur: &RailKnot,
        knot: &RailKnot,
        span: &RailSpan,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Some((bracket, out)) = self.exit(j, cur, knot, span, dir, budget, stop)? else {
            return Ok(false);
        };
        let (a, b) = if dir > 0.0 { (cur, knot) } else { (knot, cur) };
        let mid = self.station_at(a, b, 0.5 * (bracket[1] + knot.t()), budget)?;
        let feet: Option<Vec<Point3>> = [out.feet(), mid.feet(), knot.near().feet]
            .iter()
            .map(|f| f.get(j).copied())
            .collect();
        Ok(match feet {
            Some(feet) => !own.holds(&feet, budget)?,
            None => true,
        })
    }

    /// Whether either rail of a closing piece from the feet `from` to the end's `to` is
    /// shorter in space than the resolution.
    fn short(&self, from: [Point2; 2], to: [Point2; 2]) -> bool {
        let least = self.body.resolution().zone().mm();
        self.blend
            .supports()
            .iter()
            .zip(from.into_iter().zip(to))
            .any(|(s, (a, b))| {
                let s = s.surface();
                !(s.point(a).distance(s.point(b)) >= least)
            })
    }

    /// Whether the span's rails both move less in space than the resolution: a traced station
    /// within the resolution of the one before, which the pin does not keep at a trace's end
    /// (`FilletSolver::c2_clean_ends`, `approx_tol_3d`). Toward a vanishing end the march's
    /// steps shrink with the distance to it, and such spans' Hermite tangents, read where the
    /// station's system is near singular, bend the rail far more tightly than it bends
    /// (row PF2141: radii of 5e-6 on the stored trim where the rail is straight to 5e-7).
    fn span_short(&self, span: &RailSpan) -> bool {
        let c = span.controls();
        let least = self.body.resolution().zone().mm();
        self.blend
            .supports()
            .iter()
            .zip(c)
            .all(|(s, [a, _, _, b])| {
                let s = s.surface();
                !(s.point(a).distance(s.point(b)) >= least)
            })
    }

    /// Whether the leg's last span is one [`Self::span_short`] drops: the leg then closes
    /// from a station further back ([`Self::close_from_back`]).
    fn tail_short(&self, leg: &Leg) -> bool {
        leg.spans.last().is_some_and(|s| self.span_short(s))
    }

    /// The leg closed by the certified piece `c` to the end at `t_end`, from its last station
    /// where that piece is as long as the resolution and the leg's last span is not one
    /// [`Self::span_short`] drops. Otherwise from a station further back
    /// ([`Self::close_from_back`]): first one past no such span; failing that, where the piece
    /// is long enough, the piece from the last station as before; else any station back as
    /// long as the resolution, `err` where there is none (row PF892).
    fn closed(
        &self,
        dir: f64,
        leg: Leg,
        (back, t_end, c): (Option<&Back>, f64, TangentClose),
        err: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Leg, TraceError> {
        let short = self.short(c.from(), c.to());
        let leg = if short || self.tail_short(&leg) {
            match self.close_from_back(dir, leg, (back, c.to()), true, budget, stop)? {
                Ok(leg) => return Ok(leg),
                // perf: a second walk back only where no clean station is found (PF2141)
                Err(leg) if short => {
                    return self
                        .close_from_back(dir, leg, (back, c.to()), false, budget, stop)?
                        .map_err(|_| err);
                }
                Err(leg) => leg,
            }
        } else {
            leg
        };
        let mut leg = leg;
        leg.reached = t_end;
        leg.close = Some(c);
        Ok(leg)
    }

    /// The leg whose march ran on to within the resolution of the vanishing end, closed from a
    /// station before that (row PF892), its spans past the station dropped, as the pin drops a
    /// traced point within the tolerance of the last (`FilletSolver::c2_clean_ends`). The
    /// station is `back`'s, where a closing piece was certified and only its rails' faces left
    /// to the march, else the last one whose piece is as long as the resolution. The piece is
    /// certified and every rail still open proved on its face along it, its cells cut to
    /// [`BACK_DEPTH`]. With `clean`, no station is taken that ends a span
    /// [`Self::span_short`] drops (row PF2141). The leg as it was (`Err`) where neither is,
    /// where a rail left its face past the station, or where no span of the leg is left.
    fn close_from_back(
        &self,
        dir: f64,
        mut leg: Leg,
        (back, to): (Option<&Back>, [Point2; 2]),
        clean: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Leg, Leg>, TraceError> {
        let open = leg.exits.map(|x| x.is_none());
        // with `clean`, no station that ends a span [`Self::span_short`] drops
        let after_short = |n: usize| {
            clean
                && n.checked_sub(1)
                    .and_then(|i| leg.spans.get(i))
                    .is_some_and(|s| self.span_short(s))
        };
        let held = match back {
            Some(b)
                if b.exits == leg.exits
                    && !self.short(b.close.from(), to)
                    && !after_short(b.spans)
                    && self.closing_on_faces(&b.close, open, BACK_DEPTH, None, budget, stop)? =>
            {
                Some((b.t_end, b.close, b.spans, b.joints))
            }
            _ => None,
        };
        let found = match held {
            Some(h) => Some(h),
            None => self.last_long(dir, &leg, to, open, clean, budget, stop)?,
        };
        let Some((t_end, close, spans, joints)) = found else {
            return Ok(Err(leg));
        };
        leg.spans.truncate(spans);
        leg.joints.truncate(joints);
        leg.valleys.retain(|&(j, _)| j < joints);
        leg.reached = t_end;
        leg.close = Some(close);
        Ok(Ok(leg))
    }

    /// The closing piece from the last station of `leg` whose piece is no shorter than the
    /// resolution, with the end's parameter and the leg's spans and joints before it. `None`
    /// where a joint or an exit lies past that station, or its piece is not certified on the
    /// faces.
    fn last_long(
        &self,
        dir: f64,
        leg: &Leg,
        to: [Point2; 2],
        open: [bool; 2],
        clean: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, TangentClose, usize, usize)>, TraceError> {
        for (n, span) in leg.spans.iter().enumerate().skip(1).rev() {
            stop.check()?;
            let [a, b] = span.t();
            let t = if dir > 0.0 { a } else { b };
            let past = |x: f64| (x - t) * dir >= 0.0;
            if leg.exits.iter().flatten().any(|x| past(x[1]))
                || leg.joints.iter().any(|j| past(j.t()))
            {
                return Ok(None);
            }
            let ends = span
                .controls()
                .map(|[c0, _, _, c3]| if dir > 0.0 { c0 } else { c3 });
            budget.charge(1)?;
            if self.short(ends, to)
                || (clean && leg.spans.get(n - 1).is_some_and(|s| self.span_short(s)))
            {
                continue;
            }
            budget.charge(2)?;
            let Ok(knot) = self
                .blend
                .station_from(t, ends)
                .map_err(drop)
                .and_then(|s| self.rail_knot(&s, arriving(-dir)).map_err(drop))
            else {
                return Ok(None);
            };
            return Ok(match self.closing(&knot, dir, None, budget, stop)? {
                Closing::Closed(t_end, c)
                    if self.closing_on_faces(&c, open, BACK_DEPTH, None, budget, stop)? =>
                {
                    Some((t_end, c, n, leg.joints.len()))
                }
                _ => None,
            });
        }
        Ok(None)
    }

    /// Whether rail `j`'s foot at `station` lies within the tolerance of the vanishing end's
    /// vertex along `dir` ([`TraceEnd::Vanishes`]): `false` where that end does not vanish.
    fn in_end_ball(&self, j: usize, station: &Station, dir: f64) -> bool {
        let Some((_, v)) = self.vanish_at(dir) else {
            return false;
        };
        let (Some(end), Some(foot)) = (
            self.body.vertex(v).map(scx_brep::Vertex::point),
            station.feet().get(j).copied(),
        ) else {
            return false;
        };
        foot.distance(end) <= self.tol
    }

    /// The parameter of the vanishing end along `dir` ([`TraceEnd::Vanishes`]), if that end
    /// vanishes.
    fn vanishes(&self, dir: f64) -> Option<f64> {
        self.vanish_at(dir).map(|(t, _)| t)
    }

    /// [`Self::vanishes`], with the end's vertex.
    fn vanish_at(&self, dir: f64) -> Option<(f64, VertexId)> {
        self.vanish.get(usize::from(dir > 0.0)).copied().flatten()
    }

    /// The closing piece from `cur` to the vanishing end along `dir`, with the end's
    /// parameter ([`Closing`]). The end's feet are those of the spine's end where it lies
    /// within the tolerance of the vertex, else those of the vertex itself, where the
    /// supports touch (row PF998): on a centre spine the spine's end is the last centre
    /// marched, a step short of the end where the supports turn tangent
    /// ([`open_centre_spine`]), 2 mm off the vertex on the peg's front round up the concave
    /// round's end. Each foot is taken on its knot's own turn ([`same_turn`]). Where
    /// `on_faces` names the open rails, each is also proved on its face along the certified
    /// piece ([`Tracer::closing_on_faces`]).
    fn closing(
        &self,
        cur: &RailKnot,
        dir: f64,
        on_faces: Option<[bool; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Closing, TraceError> {
        let Some((t_end, v)) = self.vanish_at(dir) else {
            return Ok(Closing::Unproved);
        };
        let ends = self.end_points(t_end, v);
        let Some(c) = self.closing_to(cur, t_end, ends, budget, stop)? else {
            return Ok(Closing::Unproved);
        };
        if let Some(open) = on_faces
            && !self.closing_on_faces(&c, open, CELL_DEPTH, None, budget, stop)?
        {
            return Ok(Closing::OffFace(t_end, c));
        }
        Ok(Closing::Closed(t_end, c))
    }

    /// The points the vanishing end at the spine parameter `t_end` and the vertex `v` is meant
    /// to be at: first the one its feet are read from ([`Self::closing`]), the spine's end
    /// where it lies within the tolerance of the vertex, else the vertex; then the vertex.
    fn end_points(&self, t_end: f64, v: VertexId) -> [Point3; 2] {
        let spine_end = self.blend.spine().point(t_end);
        match self.body.vertex(v).map(scx_brep::Vertex::point) {
            Some(q) if !((q - spine_end).length() <= self.tol) => [q, q],
            Some(q) => [spine_end, q],
            None => [spine_end, spine_end],
        }
    }

    /// The closing piece from `cur` to the feet of the end's points `ends`
    /// ([`Self::end_points`]) at the end's parameter `t_end`, each foot on its knot's own turn
    /// ([`Self::end_feet`]); `None` where a foot is not found or the piece is not certified
    /// ([`Blend::tangent_close`]) within what the feet left of the tolerance.
    fn closing_to(
        &self,
        cur: &RailKnot,
        t_end: f64,
        ends: [Point3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<TangentClose>, TraceError> {
        let Some((end, tol)) = self.end_feet(cur, ends, budget, stop)? else {
            return Ok(None);
        };
        Ok(self.blend.tangent_close(cur, t_end, end, tol).ok())
    }

    /// The feet on each support of the end's first point ([`Self::end_points`]), each found
    /// from `cur`'s and taken on its own turn ([`same_turn`]), with the tolerance left for the
    /// closing piece; `None` where a foot is not found. A foot read a rounding past the knot
    /// line the run arrives at is placed on it ([`Blend::end_on_line`], row PF6047), and how
    /// far the placed foot stands from the end's points is taken off the tolerance, so that it
    /// is spent once. With no foot placed the tolerance is whole.
    fn end_feet(
        &self,
        cur: &RailKnot,
        ends: [Point3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([Point2; 2], f64)>, TraceError> {
        let [p, _] = ends;
        let x = cur.x();
        let mut end = [Point2::ORIGIN; 2];
        let mut off = 0.0_f64;
        for (k, (s, slot)) in self.blend.supports().iter().zip(&mut end).enumerate() {
            budget.charge(1)?;
            let seed = Point2::new(
                x.get(2 * k).copied().unwrap_or(0.0),
                x.get(2 * k + 1).copied().unwrap_or(0.0),
            );
            match s.surface().invert(p, Some(seed), None, budget, stop) {
                Ok(f) => {
                    *slot = same_turn(
                        f.foot().at,
                        seed,
                        s.surface().domain(),
                        self.unrolled.get(k).copied().flatten(),
                    );
                    if let Some(on) = self.blend.end_on_line(k, seed, *slot, ends, self.tol) {
                        *slot = on.foot;
                        off = off.max(on.off);
                    }
                }
                Err(_) => return Ok(None),
            }
        }
        Ok(Some((end, self.tol - off)))
    }

    /// Whether each open rail of the closing piece `c`, from its knot's feet to the end's,
    /// stays on its face up to the end's tolerance ball (row PF22-e): its run in the face's
    /// parameters (row PF5223: a parabola) is cut in halves while a piece reads near the boundary, each
    /// piece proved inside, but for the last, at the end, once within the tolerance of the
    /// end's foot. With `own`, a piece whose ends and middle lie within that edge's accuracy of
    /// it is on the face too ([`Own`]). A piece outside, or one still near after its cuts ([`CLOSE_DEPTH`] at the
    /// end, `off` off it), is not proved: the march goes on and its exit tests decide.
    fn closing_on_faces(
        &self,
        c: &TangentClose,
        open: [bool; 2],
        off: u32,
        own: Option<&Own<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let to = c.to();
        for (j, s) in self.blend.supports().iter().enumerate() {
            if !open.get(j).copied().unwrap_or(false) {
                continue;
            }
            let Some(&b) = to.get(j) else {
                return Ok(false);
            };
            let lerp = |u: f64| c.at_s(u).get(j).copied().unwrap_or(b);
            let end = s.surface().point(b);
            let mut pieces = vec![(0.0_f64, 1.0_f64, CLOSE_DEPTH)];
            while let Some((s0, s1, depth)) = pieces.pop() {
                budget.charge(1)?;
                let p = lerp(s0);
                // the sub-piece lies in its controls' hull
                let Some(cell) = c.controls_over(s0, s1).get(j).and_then(|[x, y, z]| {
                    Extent2d::from_bounds(
                        x.x.min(y.x).min(z.x),
                        x.y.min(y.y).min(z.y),
                        x.x.max(y.x).max(z.x),
                        x.y.max(y.y).max(z.y),
                    )
                }) else {
                    return Ok(false);
                };
                let side = self.cell_side(j, cell)?;
                if side != UvSide::Inside {
                    let on = [s0, 0.5 * (s0 + s1), s1].map(|u| s.surface().point(lerp(u)));
                    if let Some(own) = own
                        && own.holds(&on, budget)?
                    {
                        continue;
                    }
                    if self.on_seam(j, &on, stop, budget)? {
                        continue;
                    }
                }
                match side {
                    UvSide::Inside => {}
                    UvSide::Outside => return Ok(false),
                    UvSide::Near if s1 == 1.0 && s.surface().point(p).distance(end) <= self.tol => {
                    }
                    UvSide::Near if depth == 0 => return Ok(false),
                    UvSide::Near => {
                        // only the piece at the end is cut deep; one off it is cut as an
                        // exit's span is (`off`)
                        let m = 0.5 * (s0 + s1);
                        pieces.push((m, s1, depth - 1));
                        pieces.push((s0, m, (depth - 1).min(off)));
                    }
                }
            }
        }
        Ok(true)
    }

    /// Whether every one of `points` lies on face `j`'s own parameter seam at a vanishing end,
    /// within the seam's accuracy ([`Own::holds`]). The seam is no boundary of the face, which
    /// lies on both its sides, so a rail that runs along it has not left the face; the region's
    /// test cannot tell, as it reads the seam as a piece of the boundary (row `PF1992`: a
    /// chamfer held into the point where two equal cylinders touch runs along both walls'
    /// rulings there, and one of them is the wall's seam).
    fn on_seam(
        &self,
        j: usize,
        points: &[Point3],
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let face = self.face(j)?.id();
        for (_, v) in self.vanish.iter().flatten() {
            // the seam goes on through a vertex inside the face's height: two edges there
            let seams = self
                .body
                .vertex(*v)
                .into_iter()
                .flat_map(scx_brep::Vertex::edges);
            for seam in seams.filter(|x| x.fins().count() == 2 && x.fins().all(|f| f.face == face))
            {
                if Own::new(self.body, seam.id(), stop)?.holds(points, budget)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Row PF4468: where the trace the caller samples ([`Tracer::knots_by_newton`]) runs
    /// toward a vanishing end along `dir`, its start at that end, as the pin's
    /// (`fillet_solver::p4::c3_trace_start`): the pin never traces toward a tangent point, it
    /// reverses its through points so that the trace starts there, and its first step runs
    /// along the chord to the next through point (WR-603). Here the next through point is
    /// `k0`, and the first step is the closing piece from the end's feet ([`Tracer::closing`]'s,
    /// research 80 `BL52d`): the knot a step from the end along the chord of each rail's
    /// parameters toward `k0`'s feet, Newton from there, and the closing piece back to the
    /// end, certified within the tolerance ([`Blend::tangent_close`]) and on both faces
    /// ([`Tracer::closing_on_faces`]). The step is the rails' own at `k0` ([`Tracer::step`]),
    /// at most the way to `k0`, halved while its piece does not hold: the pin's step control
    /// refining by a stated bound (the piece's gap), not a retry; at most
    /// [`SAMPLED_HALVINGS`] times, as a sampled step is. The knot reads the spine from the
    /// end's side, for the march away from it. `None` where that end does not vanish, its
    /// feet are not found, or no piece holds as long as the resolution.
    fn start_at_tangent_end(
        &self,
        k0: &RailKnot,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(RailKnot, TangentClose)>, TraceError> {
        let Some((t_end, v)) = self.vanish_at(dir) else {
            return Ok(None);
        };
        // the end's feet, as the closing piece from `k0` takes them
        let Some((end, tol)) = self.end_feet(k0, self.end_points(t_end, v), budget, stop)? else {
            return Ok(None);
        };
        let from = k0.near().uv;
        let own = Own::new(self.body, self.edge, stop)?;
        let open = [true, true];
        let whole = (t_end - k0.t()).abs();
        let mut s = self.step(k0).min(whole);
        for _ in 0..SAMPLED_HALVINGS {
            stop.check()?;
            let piece = if s >= whole {
                self.blend
                    .tangent_close(k0, t_end, end, tol)
                    .ok()
                    .map(|c| (*k0, c))
            } else {
                // a held chamfer narrowing into the end by its limit there (row PF1992); any
                // other, and one nothing narrows, on the chord from the end's feet toward
                // `k0`'s, a share `s / whole` along
                let narrowing = if self.blend.narrows() == [false; 2] {
                    None
                } else {
                    self.blend.narrowing_seed(t_end, end, t_end - dir * s)
                };
                let w = s / whole;
                let seed = narrowing.unwrap_or_else(|| {
                    [0, 1].map(|j| {
                        let (a, b) = (end.get(j).copied(), from.get(j).copied());
                        a.zip(b).map_or(Point2::ORIGIN, |(a, b)| a + (b - a) * w)
                    })
                });
                budget.charge(2)?;
                match self
                    .blend
                    .rail_knot_sampled_from(t_end - dir * s, seed, arriving(-dir))
                {
                    Ok(Ok(k)) if !self.folds(&k) => self
                        .blend
                        .tangent_close(&k, t_end, end, tol)
                        .ok()
                        .map(|c| (k, c)),
                    _ => None,
                }
            };
            if let Some((k, c)) = piece {
                if self.short(c.from(), c.to()) {
                    return Ok(None);
                }
                if self.closing_on_faces(&c, open, CELL_DEPTH, Some(&own), budget, stop)? {
                    return Ok(Some((k, c)));
                }
            }
            s *= 0.5;
        }
        Ok(None)
    }

    /// Whether rail `j` is measured over the face its piece rolled off (row `PF5212`): a
    /// chamfer held from the edge ([`DefSize::Chords`]) on a roll-on piece, its foot's section
    /// read across their seam at every station ([`scx_surface::blend::RolledOff::throughout`]).
    fn led_off(&self, j: usize) -> bool {
        matches!(self.blend.size(), DefSize::Chords(_))
            && self
                .blend
                .supports()
                .get(j)
                .and_then(Support::lead)
                .is_some_and(scx_surface::blend::RolledOff::throughout)
    }

    /// The blend a march reads its chords on ([`Tracer::chords_clear`]): the whole supports.
    /// `None` where it reads none: no chord can meet its faces ([`Blend::held_along`]), or this
    /// is a roll-on piece, whose chords its caller reads, which knows the face rolled off.
    fn chords_read(&self) -> Option<Blend> {
        (self.blend.held_along() && !(0..2).any(|j| self.led_off(j))).then(|| self.blend.whole())
    }

    /// Row `PF6216`: [`chord_clear_at`] at the start of each span of `leg` from the one at `read`
    /// on, beside the edge itself; `leg.clear` and `read` move on past them. Called while both
    /// rails are proved on their faces, so that no later exit cuts the leg back before a knot
    /// read here. A span's end is not read: a valley's change-over may still move it.
    ///
    /// The march asks as it goes, not once it has ended: past a section whose chord is not clear
    /// its sections may close on a point the march only creeps to. It goes on past the first such
    /// section, so that [`chord_clear`], which reads the knots left, names the size that fits
    /// every one (row `PF1992`), but no farther than they stay open ([`Tracer::march`]).
    fn chords_clear(
        &self,
        whole: &Blend,
        leg: &mut Leg,
        read: &mut usize,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), TraceError> {
        for span in leg.spans.get(*read..).unwrap_or_default() {
            let [t0, t1] = span.t();
            let [[p0, .., p1], [q0, .., q1]] = span.controls();
            let (t, uv) = if dir > 0.0 {
                (t0, [p0, q0])
            } else {
                (t1, [p1, q1])
            };
            if self.inside_edge(t) {
                // beside the edge itself no foot has rolled off a face
                let feet_on = (self.faces, [None; 2]);
                chord_clear_at(whole, self.edge, feet_on, (t, uv), self.tol, budget, stop)?;
                leg.clear = [leg.clear[0], t];
            }
            *read += 1;
        }
        Ok(())
    }

    /// Whether `t`, past the edge's end toward `dir`, stands before the place where
    /// this blend's rail crosses the other's at the concave corner there (row `PF7426`):
    /// within the first-order estimate ([`concave_crossing`]) and half as far again, the
    /// extension factor's room ([`scx_surface::blend::SURFACE_EXTENSION`]) for a rail that
    /// bends: how far to look, no proof that they cross. Chosen before the march, for its clip alone ([`Blend::clip_to_extension`]): the
    /// run's limit and what the corner makes of the rails are not changed.
    fn before_crossing(&self, t: f64, dir: f64) -> bool {
        let k = usize::from(dir > 0.0);
        let (Some(&c), Some(&end)) = (self.to_crossing.get(k), self.edge_t.get(k)) else {
            return false;
        };
        if !(c > 0.0) || (t - end) * dir < 0.0 {
            return false;
        }
        let at = |t: f64| self.blend.spine().jet::<0>(t, Approach::Above).point;
        (at(t) - at(end)).length() < c * (1.0 + scx_surface::blend::SURFACE_EXTENSION)
    }

    /// [`Tracer::march_on`], refused at the first section whose chord is not clear
    /// ([`Tracer::chords_clear`]) where the march past it fails, stalls or closes.
    #[allow(clippy::too_many_arguments)]
    fn march(
        &self,
        k0: &RailKnot,
        dir: f64,
        limit: f64,
        join: Option<VertexId>,
        plain: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Leg, TraceError> {
        let mut crossed = None;
        let mut short = None;
        let on = self.march_on(
            &mut short,
            k0,
            dir,
            limit,
            join,
            plain,
            &mut crossed,
            budget,
            stop,
        );
        let on = match (on, crossed) {
            (Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)), _) => Err(e),
            (Err(_), Some(crossed)) => Err(crossed),
            (Ok(leg), Some(crossed)) if leg.stall.is_some() => Err(crossed),
            (on, _) => on,
        };
        // a chord that crosses past the shorter reach leaves the leg that ends there
        match short {
            Some(short) => short.or_on(on),
            None => on,
        }
    }

    /// The march from `k0` along `dir` to `limit`, or until both rails have left their
    /// faces, or until a rail measured over the face it rolled off leaves its face
    /// ([`Tracer::led_off`]; not toward a free end). The valleys' change-overs it passes are its leg's
    /// (`Leg::valleys`, row PF5338).
    ///
    /// Row PF6877 (t2 1262W, 1268E): where the march comes to the bound of the
    /// shorter reach and what lies past it is proved ([`Tracer::proved`]), the leg so far is kept in
    /// `short` and the same march goes on from there by the longer reach. A clip stops the
    /// predicted feet, not the corrected ones, so each span past there is read against the boxes
    /// as it is found, and the march ends at the first not proved in them.
    #[allow(clippy::too_many_arguments)]
    fn march_on(
        &self,
        short: &mut Option<Short<'a>>,
        k0: &RailKnot,
        dir: f64,
        limit: f64,
        join: Option<VertexId>,
        plain: bool,
        crossed: &mut Option<TraceError>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Leg, TraceError> {
        let mut here = Tracer {
            blend: self.blend.clone(),
            sides: self.sides.clone(),
            ..*self
        };
        let mut cur = *k0;
        // the knot the leg's last span started at, while that span ends at `cur` on this
        // piece (a valley's change-over behind `cur` cuts it back, row PF5338)
        let mut last: Option<RailKnot> = None;
        let mut h_prev: Option<Last> = None;
        let mut open = [true, true];
        let mut leg = Leg {
            spans: Vec::new(),
            exits: [None, None],
            reached: k0.t(),
            out: false,
            joints: Vec::new(),
            close: None,
            stall: None,
            exit_past_end: false,
            valleys: Vec::new(),
            handed: false,
            clear: [k0.t(); 2],
        };
        // row `PF6216`: the blend the chords are read on and the spans whose starts are read
        let chords = self.chords_read();
        let mut read = 1;
        // the march's step past the first section whose chord is not clear
        let mut open_step: Option<f64> = None;
        // row `PF1087` (a): the leg creeps toward a limit point past the edge's end
        let mut creeps = false;
        // the step's cap while a knot line refuses it, and how often it has been halved
        let mut shorter: Option<(f64, u32)> = None;
        // row PF22-e: toward a vanishing end, how far off it the closing piece was last tried
        let ahead = |t: f64| self.vanishes(dir).map(|t_end| (t_end - t).abs());
        let mut tried = ahead(k0.t());
        let mut back: Option<Back> = None;
        // each rail's foot held on its face since its last foot read on it (ruling 12-09)
        let mut held: [Option<Held>; 2] = [None, None];
        // row PF5642: the bound (support, axis, side) whose cut step's knot `cur` is, which the
        // pin's clipped step lands on (`StepSolve`'s point on that support's iso boundary)
        let mut at_bound: Option<ExtensionLimit> = None;
        // how many of the leg's spans have been read against the boxes of `short`
        let mut inside = 0;
        while open.iter().any(|&o| o) && (limit - cur.t()) * dir > 0.0 {
            stop.check()?;
            if let Some(short) = short.as_ref() {
                if !short.holds(leg.spans.get(inside..).unwrap_or_default()) {
                    return Ok(leg);
                }
                inside = leg.spans.len();
            }
            // row PF1992: a run on past a net's open end goes no farther than its planned end,
            // the first knot whose section lies wholly past the end faces' planes (the pin's
            // sections past an end stop there, `support_plan.rs`): its search past it would
            // only meet what the net does not keep (the touching pipes' arc run on to the
            // pipes' touching point, where its sections vanish and the march stalls)
            if !leg.spans.is_empty()
                && here
                    .planned
                    .is_some_and(|cut| cut.past(cur.near().feet[0], cur.near().feet[1]))
            {
                break;
            }
            if crossed.is_none()
                && let Some(whole) = &chords
                && open == [true; 2]
                && held.iter().all(Option::is_none)
            {
                match self.chords_clear(whole, &mut leg, &mut read, dir, budget, stop) {
                    Err(e @ TraceError::ChordCrosses { .. }) => *crossed = Some(e),
                    clear => clear?,
                }
            }
            // past a knot of the spine the next piece's derivatives (the trace the caller
            // samples too, its difference read on that side: row PF4411; the pin's other
            // sampled traces step across as they did)
            if (!here.sampled() || here.stops_at_spine_knots())
                && cur.side() == arriving(dir)
                && here.blend.at_spine_knot(cur.t())
            {
                budget.charge(1)?;
                last = None;
                cur = match here.rail_knot_across(&cur) {
                    Ok(k) => k,
                    // as a step that fails there
                    Err(_) if !here.inside_edge(cur.t()) => {
                        leg.out = true;
                        break;
                    }
                    Err(cause) => {
                        return Err(TraceError::Rail {
                            edge: here.edge,
                            cause,
                        });
                    }
                };
                if here.folds(&cur) {
                    return Err(TraceError::Folds {
                        edge: here.edge,
                        t: cur.t(),
                    });
                }
            }
            let rem = (limit - cur.t()).abs();
            let mut h = here.step(&cur);
            if let Some(last) = h_prev {
                h = h.min(grow(AIM * here.tol, last));
            }
            // a knot line's refusal caps the step; where the rate's probe met the line and
            // gave none, the cap is the step (its span's proof still decides it)
            if let Some((cap, _)) = shorter {
                h = if h > 0.0 { h.min(cap) } else { cap };
            }
            // no step: where the rate's probe met a knot line, that is the cause, not the
            // empty span the march would ask for next (research 80, `BL45`)
            if !(h > 0.0)
                && let Some(cause) = cur.rate_knot_line()
            {
                let refused = TraceError::Rail {
                    edge: here.edge,
                    cause,
                };
                let t1 = cur.t();
                let cap = shorter.map_or(0.25 * JOINT_REACH, |(c, _)| 0.5 * c);
                held = [None, None];
                here = here.cross_or_shorten(
                    &mut cur,
                    &mut leg,
                    &mut h_prev,
                    &mut shorter,
                    (open, 2.0 * cap, t1, dir),
                    refused,
                    budget,
                    stop,
                )?;
                continue;
            }
            if let Some(e) = crossed.as_ref()
                && h < CLOSING * *open_step.get_or_insert(h)
            {
                return Err(*e);
            }
            if leg.spans.len() >= MAX_SPANS || creeps {
                // a rail has already left its face toward an end the plan settles by its
                // roll-on to an End: the trace runs out here, as the pin's goes on without
                // the end's section (#2406). Row PF1602: so does one toward any end where the
                // plan settles stalls (the raked wedge's r 0.854 round, its rail off the r 1.2
                // round onto the top plane across their smooth seam: past the crossing the
                // ball on the round continued meets a limit point of the sections, which the
                // pin's curve trace passes and its recovery drops); the plan rolls on past
                // the crossing to the join, or refuses the stall as before
                let toward = usize::from(dir > 0.0);
                if (here.settles || here.runs_out.get(toward) == Some(&true))
                    && leg.exits.iter().any(Option::is_some)
                {
                    leg.stall = Some([cur.t(), h]);
                    leg.out = true;
                    break;
                }
                // row PF1992: a run on past a net's open end (its grown domains set,
                // [`past_end`]) that stalls keeps the spans it traced, as the pin's trace past
                // an `extend_before`/`extend_after` end keeps the fillet traced up to where its
                // solver stopped (`c4_trace`, `fillet_solver/p4.rs`, the branch for a trace that
                // did not reach a surface boundary); the pin's cusp recovery past the stop is
                // not ported
                if here.grown.is_some() && !leg.spans.is_empty() {
                    leg.stall = Some([cur.t(), h]);
                    break;
                }
                return Err(TraceError::Stalled {
                    edge: here.edge,
                    t: cur.t(),
                    step: h,
                });
            }
            let t1 = if h >= rem { limit } else { cur.t() + dir * h };
            // row PF5642: the step is cut where the prediction of a rail that has left its
            // face leaves its support's extended domain, the domain the pin traces a fillet
            // over (`SetupOffsetExtension`, `StepSolve`'s clip): the whole support's, not a
            // piece cut at a knot line ([`Blend::clip_to_extension`]); such a rail standing on its
            // boundary with the step leading out is the pin's boundary hit, which ends that
            // face pair's trace, and the pin's rollover retraces the part past the rail's exit
            // on the face beyond (`ProcessRollOver`): the leg ends there handed over
            // ([`Leg::handed`]), the rail that left its face at its exit, and the roll-on past
            // that exit carries the rails on (pt-59fe's roll-on pieces: the rail rolled onto
            // a loft patch beside its face leaves that patch over the next slight crease and
            // meets the patch's box 6.55 further round). A rail still on its face meets its
            // face's boundary
            // first (its exit); a rail the tracer runs on a support continued past its face
            // from the start ([`Tracer::past`]) is on a domain the pin does not trace over.
            // Neither is clipped.
            //
            // The pin's clipped step lands on the boundary, from where any step leading out
            // clips to nothing; scx's knot at the cut step lies on it only to the first-order
            // prediction's error. So a step from such a knot cut again by the same bound (the
            // same support, axis and side: the pin's iso boundary) is the same hit: the march
            // does not creep the rest of the way to it. A corrected foot that turned or crossed
            // a corner, so that another bound cuts the step, has not met this one: the march
            // goes on to that bound. A cut step too short to move `t` off `cur.t()` is the
            // pin's zero clipped step (`StepSolve`: `is_zero(step_size)`), the hit too.
            //
            // Nor does a bound that stands before the other blend's rail at a concave corner (row
            // PF7426): beside an edge shorter than the radius, the side face's half domain ends
            // short of where the two blends meet, which the pin refuses there (`TooLarge`). Each
            // bound is judged by itself: one past the crossing cuts the step as anywhere, also
            // on the support whose other bound was passed over.
            let asked = t1 - cur.t();
            let clip = match here.grown {
                // row PF1992: the run on past a net's open end, both feet held in their
                // supports' grown domains (`StepSolve`'s clip on the pin's trace domains)
                Some(grown) => here.blend.clip_within(&cur, asked, grown),
                None => here.blend.clip_to_extension(
                    &cur,
                    asked,
                    [0, 1].map(|j| {
                        !here.past.get(j).copied().unwrap_or(true)
                            && !open.get(j).copied().unwrap_or(true)
                    }),
                    {
                        let [start, end] = here.flat_past;
                        if dir < 0.0 { start } else { end }
                    },
                    |h| here.before_crossing(cur.t() + h, dir),
                    here.extension
                        .get(usize::from(dir > 0.0))
                        .copied()
                        .unwrap_or(scx_surface::blend::SURFACE_EXTENSION),
                ),
            };
            let bound = clip.limit.map(|l| (cur.t() + clip.h, l));
            if asked * dir > 0.0
                && bound.is_some_and(|(b, l)| (b - cur.t()) * dir <= 0.0 || at_bound == Some(l))
            {
                let toward = usize::from(dir > 0.0);
                if short.is_none()
                    && let Some(&Some(proved)) = here.proved.get(toward)
                    && proved.stands_for(&here.blend)
                {
                    let kept = Leg {
                        handed: true,
                        ..leg.clone()
                    };
                    *short = Some(Short {
                        leg: kept,
                        dir,
                        proved,
                    });
                    inside = leg.spans.len();
                    if let Some(x) = here.extension.get_mut(toward) {
                        *x = crate::runout::REACH;
                    }
                    at_bound = None;
                    continue;
                }
                leg.handed = true;
                break;
            }
            at_bound = None;
            let t1 = bound.map_or(t1, |(b, _)| b);
            // on a piece cut at a knot line, a step whose feet turn back across the line goes
            // on on the whole supports, where it meets the line as a knot line again; not at
            // the joint itself, whose first span owes it ([`Blend::turned_back`], row PF2589)
            if here.entry.is_none_or(|j| j.t != cur.t())
                && let Some(whole) = here.blend.turned_back(cur.ahead(t1 - cur.t()))
            {
                here = Tracer {
                    blend: whole,
                    entry: None,
                    ..here
                };
            }
            // a span ends at a break of what its proof reads; a span of the trace the caller
            // samples at a knot of the spine where the feet's derivative takes two values,
            // which one Hermite span across it cannot follow (row PF4411: hell.sc F20's
            // roll-on piece past its edge's end crept to a stall about the knot), the
            // formula lines it reads across as anywhere (research 80 `SE1j`)
            let asked = (t1 - cur.t()).abs();
            let t1 = if here.stops_at_spine_knots() {
                here.towards_spine_knot(cur.t(), t1, limit, true)
            } else if here.sampled() {
                t1
            } else {
                here.up_to_a_break(&cur, t1, limit, budget)?
            };
            let cut_short = (t1 - cur.t()).abs() < asked;
            // a sampled trace reads its stations in `f64`, across a knot line as anywhere
            // (research 80 `SE1j`): the crossing is not refused, and no joint is proved
            if !here.sampled()
                && let Err(refused) = here.knot_free(&cur, t1)
            {
                held = [None, None];
                here = here.cross_or_shorten(
                    &mut cur,
                    &mut leg,
                    &mut h_prev,
                    &mut shorter,
                    (open, h, t1, dir),
                    refused,
                    budget,
                    stop,
                )?;
                continue;
            }
            // a sampled step across a line its support turns across meets it at the pin's
            // crossing station (#25322): the span before ends on the line on the near
            // piece, and the march goes on on the far piece
            let t1 = if here.sampled() {
                match here.joint_sampled(
                    &mut cur,
                    &mut leg,
                    &mut h_prev,
                    last.as_ref(),
                    open,
                    t1,
                    dir,
                    budget,
                    stop,
                )? {
                    Sampled::Crossed(far) => {
                        held = [None, None];
                        last = None;
                        here = *far;
                        continue;
                    }
                    Sampled::Before(t) => t,
                    Sampled::Uncrossed => t1,
                }
            } else {
                t1
            };
            // a hop leaves `h_prev` as the near span set it (or as it was, in a valley, where
            // no span is pushed): the far piece's first span is a first span of the leg only
            // while no span of the leg sized a step yet, as `knot_aimed` defines it (PF1613)
            // row PF5800: the trace the caller samples ends at a vanishing end, as the pin's
            // ends at its last through point, the tangent point: Newton's knots do not refuse
            // there as the certified ones do (the system turns singular), so a step reaching
            // the end is cut to half the way left, each halving trying the closing piece
            // (row PF22-e, below), and with its spine point within the tolerance of the
            // end's the leg closes there as at a refused step ([`Tracer::close`]). Step control toward a stated end, no
            // retry: at most log2 of the way left over the tolerance more knots.
            let t1 = match here.vanishes(dir) {
                Some(t_end) if here.knots_by_newton() && (t1 - t_end) * dir >= 0.0 => {
                    let spine = here.blend.spine();
                    if (spine.point(t_end) - spine.point(cur.t())).length() <= here.tol {
                        let err = TraceError::Stalled {
                            edge: here.edge,
                            t: cur.t(),
                            step: (t1 - cur.t()).abs(),
                        };
                        return self.close(&cur, dir, leg, back.as_ref(), err, budget, stop);
                    }
                    0.5 * (cur.t() + t_end)
                }
                _ => t1,
            };
            let next = here.knot_from(&cur, t1, h_prev.is_none(), budget);
            let (knot, span) = match next {
                Ok(x) => x,
                Err(
                    refused @ TraceError::Rail {
                        cause: RailError::KnotLine { .. },
                        ..
                    },
                ) => {
                    held = [None, None];
                    let vanishes = here.vanishes(dir).is_some();
                    match here.cross_or_shorten(
                        &mut cur,
                        &mut leg,
                        &mut h_prev,
                        &mut shorter,
                        (open, h, t1, dir),
                        refused,
                        budget,
                        stop,
                    ) {
                        Ok(next) => here = next,
                        // toward a vanishing end the supports turn tangent and the station's
                        // box test widens past every step, until its box meets a knot line
                        // the feet never reach: no shorter step and no joint gets on, so the
                        // leg closes there as at any other failure toward that end (PF2589,
                        // pt-e80367ff40f5f541)
                        Err(err @ TraceError::Rail { .. }) if vanishes => {
                            return self.close(&cur, dir, leg, back.as_ref(), err, budget, stop);
                        }
                        Err(err) => return Err(err),
                    }
                    continue;
                }
                // a spent budget or a stop says nothing of the trace
                Err(err @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(err),
                Err(_) if !here.inside_edge(t1) => {
                    // past the edge's end the trace runs out where it cannot continue
                    leg.out = !here.approach(&cur, dir, &mut leg, budget, stop)?;
                    break;
                }
                Err(err) => {
                    return self.close(&cur, dir, leg, back.as_ref(), err, budget, stop);
                }
            };
            // row PF7460: a span that leaves a knot line behind is as short as the line was
            // near, which says nothing of a limit point (below). A run past an end starts a
            // hair past the end wall's own last line (1.5e-7 of its parameter on a cubic
            // side's), its first span, halved until its box clears the line, is 2.4e-7 where
            // the step rule asks 0.042, and those after grow from it ([`grow`]); read as
            // creeping, the round was not run on past its end at all. Only a span that carries
            // a foot 1.5 times as far from the line is let off
            // ([`Blend::leaves_line_behind`]): a rail that nears a line, or runs along it, in
            // spans whose feet each move less than the tolerance ends the leg, and so does a
            // limit point past the line. The pin reads its points across a knot line as
            // anywhere, and none shortens its step.
            // perf: a run that ended here is now marched and its net built to the leg's limit,
            // also where the cut did not need it: the lobe rounds of `end_seam.rs` cost 6.9%
            // more, checks included, for the same bodies; the corpora's slowest, 0.1% at most.
            let left_a_line = here.blend.leaves_line_behind(cur.near().uv, knot.near().uv);
            shorter = None;
            // row `PF1087` (a): past the edge's end, a rail already off its face, the edge's
            // planes can turn tangent to the centre's path short of the leg's limit (a limit
            // point of the sections: the centre's rate along the spine, `g / (T . C')` with
            // `T` the centre curve's tangent, grows without bound while `g` stays positive, so
            // [`Tracer::folds`] never fires; b27's edge 28 at r 1.0 past both ends). Every
            // later span is shorter and the leg could only creep to [`MAX_SPANS`]: a span
            // whose feet each move less than the tolerance there ends the leg as that limit
            // would, at once. The test reads the march's own step: a span cut short at a
            // break (a support's formula line, a spine knot) has its feet's moves scaled up to
            // the step asked. A full step that lands just short of a line leaves a sliver to
            // it whose feet move less than the tolerance, which is the break's length, not a
            // limit point (b27's edge 28 at r 1.6 on the refitted centre spine, row `PF1162`:
            // a 5e-6 span to a line at t -11.1, past the end on x = 0, read as creeping where
            // the march goes on in full steps past it); steps that are themselves under the
            // tolerance's length still end the leg, cut or not. A rail traced on its support
            // continued past its face ([`Tracer::past`], as every rail of the march run on past
            // a net's open end, [`past_end`]) is off its face as one whose exit was found: the
            // open shaft flat's chamfer fit (#21938) crept 65,536 spans per end toward such a
            // point, 2 x 65,536 spans before its stall (SD46).
            //
            // On a leg run on past a net's open end, that reading rests on every later span
            // being shorter (SD46, slice 2): then the spans the cap still allows, each no
            // longer than the step rule gives at the new knot (before the growth and
            // knot-line caps, which only shorten it), cover at most that step times their
            // count. Where that falls short of the leg's limit the cap ends the leg with the
            // same stall, and `past_end` builds the net over the run as traced either way, so
            // the leg ends here. A knot whose rate probe met a knot line gives no step and is
            // not read. The chamfer fit's legs crept about 3,300 spans each before their feet
            // moved less than the tolerance; this ends them after about 400. A leg of the
            // trace itself is not read so: its stall is a refusal, not a run as traced.
            let reached = (knot.t() - cur.t()).abs();
            let scale = if cut_short && reached > 0.0 {
                asked / reached
            } else {
                1.0
            };
            let off_face = leg.exits.iter().any(Option::is_some) || here.past.contains(&true);
            // row PF2346: inside the edge too, where a rail has left its face toward an end
            // whose stall the plan settles (the stall's own condition, above): such a leg can
            // only run out there, whether it creeps to [`MAX_SPANS`] or ends at its first
            // span whose feet each move less than the tolerance. `end_rail_rollover`'s r 1.9
            // forward leg, its second rail off its face at t 2.6445, crept toward a limit
            // point of the sections at t 3.10925422 inside the edge in 65,536 spans (steps
            // down to 2.3e-13; its feet moved less than the tolerance from about span 9,000).
            let toward = usize::from(dir > 0.0);
            let settled = (here.settles || here.runs_out.get(toward) == Some(&true))
                && leg.exits.iter().any(Option::is_some);
            if (!here.inside_edge(knot.t()) || settled)
                && off_face
                && !left_a_line
                && cur
                    .near()
                    .feet
                    .iter()
                    .zip(knot.near().feet)
                    .all(|(a, b)| (b - *a).length() * scale < here.tol)
            {
                creeps = true;
            }
            if !here.inside_edge(knot.t())
                && here.past.contains(&true)
                && knot.rate_knot_line().is_none()
                && here.step(&knot) * (MAX_SPANS.saturating_sub(leg.spans.len() + 1) as f64)
                    < (limit - knot.t()).abs()
            {
                creeps = true;
            }
            // toward a vanishing end the system turns singular: a span whose certified
            // bound passes the tolerance is not kept where the closing piece from the last
            // knot is certified instead (research 80 `BL52d`)
            // row PF22-e: the steps shrink with the distance to such an end, so the closing
            // piece is also tried each time that distance halves; the march does not creep
            // the rest of the way in steps under the tolerance's own
            let halved = match (ahead(cur.t()), tried) {
                (Some(d), Some(last)) if d <= 0.5 * last => {
                    tried = Some(d);
                    true
                }
                _ => false,
            };
            let over = worst(&span) > here.tol;
            if halved || over {
                match self.closing(&cur, dir, (!over).then_some(open), budget, stop)? {
                    Closing::Closed(t_end, c) => {
                        let refused = TraceError::Stalled {
                            edge: here.edge,
                            t: cur.t(),
                            step: h,
                        };
                        let from = (back.as_ref(), t_end, c);
                        return self.closed(dir, leg, from, refused, budget, stop);
                    }
                    // a rail near its face's boundary toward the end stays there: the
                    // march's exit tests decide the rest of this leg, as before
                    Closing::OffFace(t_end, close) => {
                        tried = None;
                        back = Some(Back {
                            t_end,
                            close,
                            spans: leg.spans.len(),
                            joints: leg.joints.len(),
                            exits: leg.exits,
                        });
                    }
                    Closing::Unproved => {}
                }
            }
            if here.folds(&knot) {
                // past the edge's end the trace runs out where its sections fold on the
                // spine continued, as where a step there is refused (row PF1906: with the
                // continued spine's tight series the march past an end reaches such a fold,
                // #14846's middle edge at r 1.9 past its start); the folded span is not kept
                if !here.inside_edge(knot.t()) {
                    leg.out = !here.approach(&cur, dir, &mut leg, budget, stop)?;
                    break;
                }
                return Err(TraceError::Folds {
                    edge: here.edge,
                    t: knot.t(),
                });
            }
            // each open rail's exit in this span; the march is cut at the first along it,
            // and every rail whose exit is not past the cut ends there with its own bracket
            let mut found: [Option<([f64; 2], Station)>; 2] = [None, None];
            // a rail held on its face in an earlier span and proved off it in this one: the
            // knot the march cut there from and the leg's spans before it
            let mut rewound: [Option<(RailKnot, usize)>; 2] = [None, None];
            for (j, slot) in found.iter_mut().enumerate() {
                if open.get(j).copied().unwrap_or(false) {
                    *slot = match here.exit_tracked(j, &cur, &knot, &span, dir, budget, stop) {
                        Ok((x, track)) => {
                            leg.exit_past_end |= track.past_end;
                            let before = held.get_mut(j).and_then(Option::take);
                            let (ka, kb) = if dir > 0.0 { (cur, knot) } else { (knot, cur) };
                            // the foot first held since the rail was last read on its face,
                            // in an earlier span (`before`) or in this one
                            let first = match (before, track.held) {
                                (Some(h), _) if !track.read => Some(h),
                                (_, Some(out)) => Some(Held {
                                    start: cur,
                                    a: ka,
                                    b: kb,
                                    inside: track.inside,
                                    out,
                                    spans: leg.spans.len(),
                                }),
                                (_, None) => None,
                            };
                            match (x, first) {
                                // proved off past a held foot of an earlier span: the exit is
                                // where the rail crossed before it, in that span
                                (Some(_), Some(h)) if h.spans < leg.spans.len() => {
                                    if let Some(r) = rewound.get_mut(j) {
                                        *r = Some((h.start, h.spans));
                                    }
                                    let (to, at) = h.out;
                                    Some(
                                        here.bracket(
                                            j, &h.a, &h.b, h.inside, to, at, budget, stop,
                                        )?,
                                    )
                                }
                                (Some(x), _) => Some(x),
                                // held at the leg's limit, never read back on the face: no
                                // touch that returned, so the rail crossed (where the leg ends,
                                // at a join or a vertex, the march's own reading decides). On
                                // a closed edge the limit at its own vertex is no end: the rail
                                // runs on across it into the other leg, from the same foot, so
                                // a foot held there is a touch (row PF2463)
                                (None, Some(h))
                                    if t1 == limit
                                        && knot.t() == t1
                                        && !here.runs_on_round(join) =>
                                {
                                    if h.spans < leg.spans.len()
                                        && let Some(r) = rewound.get_mut(j)
                                    {
                                        *r = Some((h.start, h.spans));
                                    }
                                    let (to, at) = h.out;
                                    Some(
                                        here.bracket(
                                            j, &h.a, &h.b, h.inside, to, at, budget, stop,
                                        )?,
                                    )
                                }
                                (None, first) => {
                                    if let Some(h) = held.get_mut(j) {
                                        *h = first;
                                    }
                                    None
                                }
                            }
                        }
                        // toward a vanishing end the exit search's halving can come within
                        // the round's zero width, where the station's Jacobian is singular
                        // and its solve is not decided (#15767's link from W down, t 2e-7
                        // short of the end): the leg closes from the last knot as a refused
                        // step toward that end does, the pin closing its trace at the
                        // tangent point (`c3_trace_start` reverses away from such a point)
                        Err(err @ TraceError::Station { .. }) if here.vanishes(dir).is_some() => {
                            return self.close(&cur, dir, leg, back.as_ref(), err, budget, stop);
                        }
                        Err(err) => return Err(err),
                    };
                    // an exit within the tolerance of the vanishing end's vertex is not a
                    // leaving: the face's boundary runs through that vertex, where the rail
                    // ends anyway, and inside its tolerance ball the side is not decided
                    // (the closing piece's own rule, [`Tracer::closing_on_faces`]); the
                    // equal tee's half ellipse at r 0.25 (#2952) read one 1.4e-6 off it
                    if let Some((_, out)) = slot
                        && here.in_end_ball(j, out, dir)
                    {
                        *slot = None;
                    }
                    // row PF2971: an exit across the face's own seam ending at the join, met
                    // within the zone of the join's section (a seam square to the chain there,
                    // [`leans_toward`]'s case: both links' rails meet it at that section) is
                    // no leaving: past it the rail is on the same face, as on the next link
                    if let (Some(v), Some(([_, t_out], out))) = (join, slot.as_ref())
                        && let Some(&foot) = out.feet().get(j)
                        && let Some(&face) = here.faces.get(j)
                        && here.near_join_section(*t_out, limit)
                        && here.on_own_seam_at(face, v, foot, budget, stop)?
                    {
                        *slot = None;
                    }
                }
            }
            // a rail that reaches a join on the smooth edge its face continues across is
            // not leaving: it runs on onto the next link's face (BL31)
            if let Some(v) = join
                && t1 == limit
            {
                for (j, slot) in found.iter_mut().enumerate() {
                    if let Some((bracket, _)) = slot
                        && bracket[1] == limit
                        && here.on_seam_at_join(j, v, plain, &knot.near(), budget, stop)?
                    {
                        *slot = None;
                    }
                }
            }
            let mut first: Option<(usize, [f64; 2], Station)> = None;
            for (j, f) in found.iter().enumerate() {
                if let Some((bracket, st)) = f {
                    let earlier = first
                        .as_ref()
                        .is_none_or(|(_, b, _)| (bracket[1] - b[1]) * dir < 0.0);
                    if earlier {
                        first = Some((j, *bracket, *st));
                    }
                }
            }
            // where an exit cuts the span, what it says of the next step is still the whole
            // span's: the other rail goes on over the rest of it. A span cut short at a break
            // sizes the next step only where it allows a longer one than the span before
            // ([`after_cut`], row PF2552)
            h_prev = if cut_short && knot.t() == t1 {
                after_cut(AIM * here.tol, h_prev, Last::of(&span, asked, true))
            } else {
                Some(Last::of(&span, asked, false))
            };
            if let Some((j, bracket, st)) = first {
                budget.charge(1)?;
                // an exit bracketed in an earlier span cuts the leg there
                if let Some(Some((start, spans))) = rewound.get(j).copied() {
                    leg.spans.truncate(spans);
                    cur = start;
                    if back.as_ref().is_some_and(|b| b.spans > spans) {
                        back = None;
                    }
                    for h in &mut held {
                        if h.is_some_and(|h| h.spans >= spans) {
                            *h = None;
                        }
                    }
                }
                // the exit may be where the piece's stations end (row PF1992)
                let kout = here
                    .end_knot(&st, arriving(dir))
                    .map_err(|cause| TraceError::Rail {
                        edge: here.edge,
                        cause,
                    })?;
                if here.folds(&kout) {
                    return Err(TraceError::Folds {
                        edge: here.edge,
                        t: kout.t(),
                    });
                }
                budget.charge(2)?;
                let cut = here.span(&cur, &kout).map_err(|cause| TraceError::Rail {
                    edge: here.edge,
                    cause,
                })?;
                for (i, f) in found.iter().enumerate() {
                    let ends_here = match f {
                        Some((b, _)) if i != j => (b[1] - bracket[1]) * dir <= 0.0,
                        _ => i == j,
                    };
                    let bracket_i = f.as_ref().map_or(bracket, |(b, _)| *b);
                    if let (true, Some(x), Some(o)) =
                        (ends_here, leg.exits.get_mut(i), open.get_mut(i))
                    {
                        *x = Some(bracket_i);
                        *o = false;
                    }
                }
                // row PF5212: a rail measured over the face it rolled off (a roll-on piece of a
                // chamfer held from the edge) has no section past its exit: the leg ends there,
                // as the pin splits its trace at each tangent crossing and retraces the part
                // past it (`ProcessRollOver`), but at a free end, which has no such part
                if here.led_off(j) && !here.free_end {
                    open = [false, false];
                }
                leg.spans.push(cut);
                last = Some(cur);
                cur = kout;
            } else {
                at_bound = bound.and_then(|(b, l)| (b == knot.t()).then_some(l));
                leg.spans.push(span);
                last = Some(cur);
                cur = knot;
            }
            leg.reached = cur.t();
        }
        Ok(leg)
    }

    /// The march's answer to a step from `cur` refused at a knot line: the joint across it
    /// ([`Tracer::joint`], the tracer on the far piece), else the same tracer with the step
    /// capped at half of the one tried ([`JOINT_HALVINGS`] times at most, then `refused`).
    /// The step tried is `h` cut to `t1`: a rate's step past the leg's limit or a break is
    /// tried only to it, and halving the uncut step would try the same span again (row
    /// `PF2228`: a first step of rate far past an edge's end, tried to the end 12 times at a
    /// knot line its span's box met).
    #[allow(clippy::too_many_arguments)]
    fn cross_or_shorten(
        &self,
        cur: &mut RailKnot,
        leg: &mut Leg,
        h_prev: &mut Option<Last>,
        shorter: &mut Option<(f64, u32)>,
        (open, h, t1, dir): ([bool; 2], f64, f64, f64),
        refused: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, TraceError> {
        let halved = shorter.map_or(0, |(_, n)| n);
        let tried = (t1 - cur.t()).abs();
        let h = if tried > 0.0 { h.min(tried) } else { h };
        match self.joint(cur, leg, h_prev, open, t1, dir, refused, budget, stop)? {
            Some(far) => {
                *shorter = None;
                Ok(far)
            }
            None if halved < JOINT_HALVINGS && h > 0.0 => {
                *shorter = Some((0.5 * h, halved + 1));
                Ok(Tracer {
                    blend: self.blend.clone(),
                    sides: self.sides.clone(),
                    ..*self
                })
            }
            None => Err(refused),
        }
    }

    /// The march's step across a knot line from `cur` towards `t1` ([`Tracer::cross`]):
    /// the near span pushed onto `leg`, `cur` moved to the far piece's knot at the joint,
    /// and the tracer on the far piece returned. `None` where no joint is proved from `cur`,
    /// or the near span leaves an open rail's face (the march shortens its step,
    /// [`JOINT_HALVINGS`], and meets the exit short of the line); `refused` where the far
    /// knot folds.
    #[allow(clippy::too_many_arguments)]
    fn joint(
        &self,
        cur: &mut RailKnot,
        leg: &mut Leg,
        h_prev: &mut Option<Last>,
        open: [bool; 2],
        t1: f64,
        dir: f64,
        refused: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, TraceError> {
        let Some((spans, joint)) = self.cross(cur, t1, dir, budget)? else {
            return Ok(None);
        };
        let mut from = *cur;
        for (near, knot, span) in &spans {
            for (j, o) in open.iter().enumerate() {
                if *o
                    && near
                        .exit(j, &from, knot, span, dir, budget, stop)?
                        .is_some()
                {
                    // the rail leaves its face short of the line: the march shortens its
                    // step and meets the exit on this piece (SolidCraft #19691)
                    return Ok(None);
                }
            }
            from = *knot;
        }
        if self.folds(&joint.far_knot) {
            return Err(refused);
        }
        if let Some((_, _, span)) = spans.last() {
            let asked = (joint.t - cur.t()).abs();
            *h_prev = Some(Last::of(span, asked, spans.len() > 1));
        }
        leg.spans.extend(spans.iter().map(|(_, _, span)| *span));
        leg.joints.push(joint.net);
        leg.reached = joint.t;
        *cur = joint.far_knot;
        Ok(Some(self.on(joint.far, joint.far_end)))
    }

    /// A sampled march's step from `cur` towards `t1` across a knot line its support turns
    /// across ([`Blend::rail_joint_sampled`], the pin's crossing station at a support's
    /// kink, #25322): the near piece's span to the station pushed onto `leg`, `cur` moved to
    /// the far piece's knot there, and the tracer on the far piece returned. Where that span's
    /// sampled deviation passes the tolerance, the step instead ends halfway to the station,
    /// before the line, as a sampled span over it is halved. [`Sampled::Uncrossed`] where the
    /// step meets no such line, or the near span leaves an open rail's face (the march meets
    /// the exit on this piece).
    ///
    /// In a valley whose change-over the march passed (row PF5338): the leg's last span,
    /// from `back` to `cur`, is cut back to the change-over station, and the far piece starts
    /// there.
    #[allow(clippy::too_many_arguments)]
    fn joint_sampled(
        &self,
        cur: &mut RailKnot,
        leg: &mut Leg,
        h_prev: &mut Option<Last>,
        back: Option<&RailKnot>,
        open: [bool; 2],
        t1: f64,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Sampled<'a>, TraceError> {
        let Some(line) = self
            .blend
            .crossed_line(cur.near().uv, cur.ahead(t1 - cur.t()))
        else {
            return Ok(Sampled::Uncrossed);
        };
        let rail = |cause| TraceError::Rail {
            edge: self.edge,
            cause,
        };
        budget.charge(8)?;
        // the last span's start, where that span ends at `cur` (a span's `t` runs up)
        let back = back.filter(|b| {
            let ends = [b.t().min(cur.t()), b.t().max(cur.t())];
            leg.spans.last().is_some_and(|s| s.t() == ends)
        });
        let Some(joint) = self
            .blend
            .rail_joint_sampled(line, cur, back, t1)
            .map_err(rail)?
        else {
            return Ok(Sampled::Uncrossed);
        };
        // The near piece's station at the joint and the far piece's, where they are two
        // balls: in a valley (the far piece's foot past the line at `cur` already; one ball at
        // the change-over station, row PF5338, the feet on the kinked support apart) and at a
        // ridge (the near piece's foot on the line before the far piece's, row PF5308) the
        // contact passes from one piece to the other at one station. The pin raises a Defect
        // in a valley (its bracket misses); scx joins only where the join is within the
        // tolerance traced to ([`joins_within`]: the envelope by [`valley_gap`], PF1718, and
        // each rail's step across the join, PF5347), else the pin's Defect, typed.
        let (a, b) = (joint.near_knot.near(), joint.far_knot.near());
        let mut valley = None;
        if a != b {
            let (s, [fa, fb]) = (line.support, [a.feet, b.feet]);
            let (Some(pa), Some(pb), Some(qa), Some(qb)) =
                (fa.get(s), fb.get(s), fa.get(s ^ 1), fb.get(s ^ 1))
            else {
                return Err(rail(RailError::KnotLine {
                    t: [joint.t, joint.t],
                }));
            };
            // row PF5338: past the tolerance a valley's change-over is the ball's lune: the
            // near piece's round ends at the station and the far piece's starts there
            // (`Leg::valleys`); any other join past it is refused, a ridge's too (t2
            // 1218zzBI interim: its pieces overlap, the true round is the band of balls
            // pivoting on the fold's line, not built; the pin's Defect)
            if !joins_within(
                [a.centre, b.centre],
                [*pa, *pb],
                [*qa, *qb],
                a.offsets[0],
                self.tol,
            ) {
                let Some(lune) = ValleyLune::of(&joint, self.tol) else {
                    return Err(rail(RailError::KnotLine {
                        t: [joint.t, joint.t],
                    }));
                };
                valley = Some(lune);
            }
        }
        let behind = (joint.t - cur.t()) * dir < 0.0;
        if let (true, Some(back)) = (behind, back) {
            // a valley's change-over behind `cur`, inside the last span: that span is the
            // near piece's from `back` to the station. Its part was read with no exit and
            // within the tolerance, which holds on the part
            let near = self.on(joint.near.clone(), joint.near_end);
            budget.charge(2)?;
            let span = near.span(back, &joint.near_knot).map_err(rail)?;
            if worst(&span) > self.tol {
                return Err(rail(RailError::KnotLine {
                    t: [joint.t, joint.t],
                }));
            }
            *h_prev = Some(Last::of(&span, (joint.t - back.t()).abs(), false));
            if let Some(s) = leg.spans.last_mut() {
                *s = span;
            }
        } else if behind {
            return Err(rail(RailError::KnotLine {
                t: [joint.t, joint.t],
            }));
        } else if joint.t != cur.t() {
            // the near piece's span to the joint (none in a valley joined at `cur`)
            let near = self.on(joint.near.clone(), joint.near_end);
            budget.charge(2)?;
            let span = near.span(cur, &joint.near_knot).map_err(rail)?;
            if worst(&span) > self.tol {
                return Ok(Sampled::Before(0.5 * (cur.t() + joint.t)));
            }
            for (j, o) in open.iter().enumerate() {
                if *o
                    && near
                        .exit(j, cur, &joint.near_knot, &span, dir, budget, stop)?
                        .is_some()
                {
                    return Ok(Sampled::Uncrossed);
                }
            }
            *h_prev = Some(Last::of(&span, (joint.t - cur.t()).abs(), false));
            leg.spans.push(span);
        }
        if self.folds(&joint.far_knot) {
            return Err(TraceError::Folds {
                edge: self.edge,
                t: joint.t,
            });
        }
        leg.joints.push(joint.net);
        if let Some(lune) = valley {
            // row PF5338 s4d2: each piece's own station, a kink looked for over the step and
            // the last span, widened by their length each way (a march's knot may be at it)
            let ts = [cur.t(), t1, joint.t]
                .into_iter()
                .chain(back.map(RailKnot::t));
            let (lo, hi) = ts.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                (l.min(x), h.max(x))
            });
            let window = [lo - (hi - lo), hi + (hi - lo)];
            let [near, far] = lune
                .stations(self.blend.spine(), joint.t, dir, window)
                .ok_or_else(|| {
                    rail(RailError::KnotLine {
                        t: [joint.t, joint.t],
                    })
                })?;
            // up the spine: the stations, and (t2 1218zzAB) the lune's feet with them, each
            // piece's foot its own whichever way the march ran (a backward march's near
            // piece is the one above)
            let (pieces, lune) = if dir > 0.0 {
                ([near, far], lune)
            } else {
                ([far, near], lune.reversed())
            };
            let at = Valley {
                t: joint.t,
                pieces,
                lune,
            };
            leg.valleys.push((leg.joints.len() - 1, at));
        }
        leg.reached = joint.t;
        *cur = joint.far_knot;
        Ok(Sampled::Crossed(Box::new(
            self.on(joint.far, joint.far_end),
        )))
    }

    /// The end of a step from `t0` towards `t1` where a knot of the spine is near: the way to
    /// the knot in equal steps, as few as [`STRETCH`] allows, so that the last is not the
    /// sliver left over. Knots past `limit` are not met. With `turning`, only knots where the
    /// feet's derivative takes two values are met ([`Blend::turning_knot_between`]: a sampled
    /// span, row PF4411); else every knot (a certified span, which [`Blend::rail_span`] refuses
    /// across one).
    fn towards_spine_knot(&self, t0: f64, t1: f64, limit: f64, turning: bool) -> f64 {
        let most = STRETCH * (t1 - t0);
        let ahead = t0 + EVEN_STEPS * most;
        let ahead = if (limit - ahead) * most > 0.0 {
            ahead
        } else {
            limit
        };
        let knot = if turning {
            // a knot a rounding from the limit is met there
            self.blend.turning_knot_ahead(t0, ahead, self.tol).map(|k| {
                if self.blend.one_spine_break(k, limit, self.tol) {
                    limit
                } else {
                    k
                }
            })
        } else {
            self.blend.spine_knot_between(t0, ahead)
        };
        match knot {
            Some(k) => {
                let n = ((k - t0) / most).ceil();
                if n <= 1.0 { k } else { t0 + (k - t0) / n }
            }
            None => t1,
        }
    }

    /// Where a step from `cur` towards `t1` ends: at or evenly towards a knot of the spine, else
    /// where a foot meets a line its support's formulas change at, else `t1`. The knot is
    /// where the span has to end ([`Blend::rail_span`] refuses one across it). The line is an
    /// aim, met by a few solved stations: a span that runs on past one is proved with what
    /// that costs its bound, which an aim keeps at rounding.
    ///
    /// A line within [`LINE_CLEAR`] of the spine's knot the step ends at is passed over, as one
    /// within it of `cur` is: the step ends at the knot (row PF2345). Aimed at, it left a
    /// sliver from the line to the knot, and the next step, grown from the sliver's length,
    /// crept: with row PF1843's knot-line limit, on the middle edge of `end_rail_rollover` at
    /// r 1.9 the second support's seam (u = 2 pi) lies 7.9e-13 inside the edge's start, and
    /// the march crept past the start and stalled.
    fn up_to_a_break(
        &self,
        cur: &RailKnot,
        t1: f64,
        limit: f64,
        budget: &mut Budget,
    ) -> Result<f64, TraceError> {
        let t1 = self.towards_spine_knot(cur.t(), t1, limit, false);
        let uvs = |[p, q]: [Point2; 2]| [p.x, p.y, q.x, q.y];
        let (x0, t0) = (cur.x(), cur.t());
        let Some((i, line, arc)) =
            self.blend
                .formula_line_between(x0, uvs(cur.ahead(t1 - t0)), LINE_CLEAR)
        else {
            return Ok(t1);
        };
        let at = |x: [f64; 4]| x.get(i).copied().unwrap_or(f64::NAN) - line;
        let (mut ta, mut ga) = (t0, at(x0));
        let mut t = t0 - ga / cur.velocity().get(i).copied().unwrap_or(f64::NAN);
        for _ in 0..LINE_STEPS {
            if !((t - t0) * (t1 - t) > 0.0) {
                return Ok(t1);
            }
            budget.charge(1)?;
            let Ok(st) = self.blend.station_from(t, cur.ahead(t - t0)) else {
                return Ok(t1);
            };
            let g = at(uvs(st.uv()));
            if g.abs() <= 1e-10 * arc {
                // the foot's unknown at the knot, along its rate from the line
                let rate = cur.velocity().get(i).copied().unwrap_or(f64::NAN);
                let past = g + rate * (t1 - t);
                if self.blend.at_spine_knot(t1) && past.abs() <= LINE_CLEAR * arc {
                    return Ok(t1);
                }
                return Ok(t);
            }
            let next = t - g * (t - ta) / (g - ga);
            (ta, ga, t) = (t, g, next);
        }
        Ok(t1)
    }

    /// `Ok` unless the step from `cur` to `t1`, predicted along the rails' stored
    /// derivatives, crosses an interior knot line of a NURBS support: one span's series is
    /// read on one polynomial piece, so a crossing is refused by name before any proof, and
    /// never read as the trace running out (research 80, `BL8n` decision 3).
    fn knot_free(&self, cur: &RailKnot, t1: f64) -> Result<(), TraceError> {
        let ahead = cur.ahead(t1 - cur.t());
        let from = cur.near().uv;
        if self.blend.crosses_line(from, ahead) {
            let t = [cur.t().min(t1), cur.t().max(t1)];
            return Err(TraceError::Rail {
                edge: self.edge,
                cause: RailError::KnotLine { t },
            });
        }
        Ok(())
    }

    /// The certified knot at `t1` seeded from `cur`, and the span to it.
    #[cfg(test)]
    fn knot_at(
        &self,
        cur: &RailKnot,
        t1: f64,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        self.knot_from(cur, t1, false, budget)
    }

    /// [`Tracer::knot_at`] where `first` says whether no earlier span of the leg sizes the
    /// step ([`Tracer::knot_aimed`]).
    fn knot_from(
        &self,
        cur: &RailKnot,
        t1: f64,
        first: bool,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        if !self.sampled() {
            return self.knot_aimed(cur, t1, first, budget);
        }
        // a sampled trace halves a span whose measured deviation passes the tolerance, as
        // the pin's does (research 80 `SE1j`); a certified one aims its step. A knot past a
        // support's own domain whose station the proof does not read (row PF4119) is halved
        // the same way, within the same tries, as the certified march shortens a step its
        // proof does not read: the same test at each length, no looser terms.
        // The wedge past the edge's end is asked of the span kept (row `PF6216`): it reads the
        // feet as far round as the span's deviation, and says nothing of the sections over a
        // span too long (a chamfer of 0.01 whose first span past the end strays 0.014)
        let mut t1 = t1;
        for _ in 0..SAMPLED_HALVINGS {
            match self.knot_unheld(cur, t1, budget) {
                Ok((knot, span)) if worst(&span) <= self.tol => {
                    self.held_or_owed(&span, span.t(), budget)?;
                    return Ok((knot, span));
                }
                Ok(_) => {}
                Err(TraceError::Station { .. }) if self.past_domains(cur, t1) => {}
                // a chamfer narrowing to an end (row PF1992) grows from nothing there, so a step
                // as long as its rails' bend allows may seed Newton far from its feet, nearer
                // another root of the section's system, which the station refuses: that says
                // nothing of the chamfer's own root, which a nearer station is seeded at
                Err(TraceError::Station {
                    cause: StationError::Undecided { .. },
                    ..
                }) if self.blend.narrows() != [false; 2] => {}
                Err(err) => return Err(err),
            }
            t1 = 0.5 * (cur.t() + t1);
        }
        self.knot_at_once(cur, t1, budget)
    }

    /// Whether the trace the caller samples ([`Tracer::knots_by_newton`]) finds the knot at
    /// `t1`, Newton from `cur`'s seed, with a foot past its support's own domain, where
    /// [`Tracer::knot_at_once`] proves its station (row PF4119).
    fn past_domains(&self, cur: &RailKnot, t1: f64) -> bool {
        self.knots_by_newton()
            && self
                .blend
                .feet_from(t1, self.blend.seed_toward(cur, t1))
                .is_ok_and(|n| !self.blend.feet_in_domains(&n))
    }

    /// [`Tracer::knot_at`] of a certified trace. A step past the one the contraction's rows
    /// allow summed as they are ([`RailKnot::row_rate`]) is a try: where its span is not
    /// proved, or its bound passes the tolerance, it is shortened, down to that step, whose
    /// answer is the march's. So what the march reads from a refusal (past the edge's end,
    /// that the rails run out) is never read from a step that was only too long. Toward a
    /// vanishing end a bound past the tolerance is kept, the march then trying the closing
    /// piece, except on a leg's first span (below), which no earlier span sized, where the
    /// bound passes the span's own reach (the farthest a foot moves along it, [`reach`]): a
    /// bound wider than the span says nothing of where its rail lies, and the next step
    /// collapses at its start (row `PF1924`: `brepForFillet2`'s edge 5, a first span of bound
    /// 6.9e96 over a reach of 0.19, the march then stopped at its end as out of order; edge
    /// 7, 8.9e16 over 0.049). Such a span is cut by the aim as any first span is. A bound
    /// within the reach is kept as before (the chamfer of SolidCraft's square-to-circle loft,
    /// 1.9e-2 over 0.81, `chamfer_loft_seam`).
    ///
    /// The least step comes from the contraction a short probe about `cur` measured, which
    /// says nothing of the supports over a longer step's box. Where that box runs past a
    /// NURBS support's domain, the support there is its end piece's polynomial continued,
    /// whose normal can vanish though the patch's does not (row `PF1594`: a planar loop's
    /// B-spline wall, the box past the wall's end). So a try at or under the least step
    /// refused only so ([`RailError::NoSeries`] with `past`) is still only too long: it is
    /// halved, within the same [`SAMPLED_HALVINGS`] tries, the same certified test at each
    /// length, and the answer stays inside the asked step. This is adaptive step control,
    /// not a retry (the 12-05 RD17 ruling): one method, a stated bounded rule, no looser
    /// terms. On a leg's first span (`first`, below) a [`RailError::NoSeries`] at the least
    /// step is halved the same way whether or not it ran past a domain: the least step there
    /// comes from the probe alone (row `PF1924`, the 12-07 ruling: `brepForFillet2`'s edge 7,
    /// whose first span `0.5..0.5058` has no series where a shorter one has). Any other
    /// refusal at the least step is the march's answer, as before.
    ///
    /// The least step bounds where a refusal is believed, not where a proved span is kept: on
    /// the first span of a leg (`first`: no earlier span sized the step, which comes from the
    /// step rule's probe alone), a span at or under it that is proved but whose bound passes
    /// the tolerance is cut as a longer one is, by the same aim, within the same tries. Each
    /// shorter span is proved by the same certified test, so the cut changes no certified
    /// claim (row `PF1613`, 12-06 ruling: `pt-63b3a26ffac56e55`'s legs start at their edges'
    /// middles on a B-spline wall's knot line; the first step, halved off the line to under
    /// the least, proved a span of bound 0.45 where a fifth of it holds 1.5e-6, and the march
    /// then steps at that fifth within the tolerance). Where the tries run out the last,
    /// shortest span is the answer, its bound as found. Later spans are sized by the ones
    /// before ([`Last`]) and stop at the least step, their bound as found, unless that bound is
    /// wider than either foot moves along the span: such a span is cut the same way (row
    /// `PF6332`: a bound of 154 mm on a chamfer's rail set the reach within which insert takes
    /// two new vertices as one, and the rail's two ends became one), while each cut brings the
    /// bound nearer the length: where one does not, the span before it is the answer. A held
    /// chamfer's span whose wedge is not settled ([`TraceError::LeavesWedge`] with no turn
    /// proved) is halved as well: its normals are read over cells as wide as its bound.
    ///
    /// The span kept answers only where a shorter one does not improve on it, where the step
    /// rounds to nothing, or for a refusal that says no more than that a shorter one is not
    /// proved. A spent budget, a stop, a turn proved at the least step and any other refusal
    /// come out as themselves.
    fn knot_aimed(
        &self,
        cur: &RailKnot,
        t1: f64,
        first: bool,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        self.aimed(cur, t1, first, |t1| self.knot_at_once(cur, t1, budget))
    }

    /// [`Tracer::knot_aimed`]'s rule over the tries `once` makes.
    fn aimed(
        &self,
        cur: &RailKnot,
        t1: f64,
        first: bool,
        mut once: impl FnMut(f64) -> Tried,
    ) -> Tried {
        let dir = (t1 - cur.t()).signum();
        let least = CONTRACTION / cur.row_rate();
        // the least step's end: a try that ends there is the last one, whatever `h` rounds to
        let last = cur.t() + dir * least;
        let vanishes = self.vanishes(dir).is_some();
        let mut t1 = t1;
        // the last try at or under the least step, halved because it ran past a support's
        // domain
        let mut short = None;
        // a later span whose bound is wider than the span, and by how much: the answer where
        // cutting it brings the two no nearer
        let mut wide: Option<(Tried, f64)> = None;
        // a longer try's proof that the wedge turns over ahead: the answer in place of a
        // refusal that leaves the wedge unsettled ([`TraceError::LeavesWedge`] with no turn). A
        // later refusal of another kind (no foot, no box) is still the answer as it is
        let mut turned = None;
        let ends = |tried: Tried, turned: Option<TraceError>| match (&tried, turned) {
            (Err(TraceError::LeavesWedge { turns: false, .. }), Some(turn)) => Err(turn),
            _ => tried,
        };
        for _ in 0..SAMPLED_HALVINGS {
            let h = (t1 - cur.t()).abs();
            // the step rounds to nothing at `cur` (the least step under `cur`'s ulp): the
            // rails' system turns singular here faster than the march can follow, as at a
            // fold of the edge's planes, so the leg stalls typed, not as a span out of order
            if !(h > 0.0) {
                return match wide {
                    Some((kept, _)) => kept,
                    None => Err(TraceError::Stalled {
                        edge: self.edge,
                        t: cur.t(),
                        step: least,
                    }),
                };
            }
            let tried = once(t1);
            // the part of the step to try next
            let part = match &tried {
                // perf: SD177: a leg toward a vanishing end where the supports turn tangent
                // (pin #24894's brepForFillet2) is now marched, not refused at its first
                // span: 8535 / 4575 spans as the steps shrink toward the end, each certified
                // in the net (31-34x the pin's op)
                Ok((knot, span))
                    if (vanishes && !(first && worst(span) > reach(cur, knot)))
                        || worst(span) <= self.tol =>
                {
                    return tried;
                }
                Ok((_, span)) => fmath::powf(AIM * self.tol / worst(span), CUT_RATE).max(0.0625),
                // a knot line is crossed or shortened for by the march, and no shorter step
                // gets past a kink of the spine; a spent budget or a stop is the caller's
                Err(
                    TraceError::Exhausted(_)
                    | TraceError::Stopped
                    | TraceError::Rail {
                        cause: RailError::KnotLine { .. } | RailError::SpineKink { .. },
                        ..
                    },
                ) => return tried,
                // the rails may end short of the turn, or the edge does, so a step past the
                // least one is cut as any other
                Err(turn @ TraceError::LeavesWedge { turns: true, .. }) => {
                    turned = Some(*turn);
                    0.5
                }
                Err(_) => 0.5,
            };
            if !(h > least) || t1 == last {
                let cut = match &tried {
                    // a leg's first span past the tolerance is cut by the same aim (row
                    // PF1613)
                    Ok(_) if first => part,
                    // a later one too where its bound is wider than the span is long, which
                    // says nothing of where its rail lies, while each cut brings the bound
                    // nearer the length (row PF6332)
                    Ok((knot, span)) => {
                        let over = worst(span) / reach(cur, knot);
                        if !(over > 1.0) {
                            return tried;
                        }
                        if let Some((kept, was)) = wide.take()
                            && !(over < was)
                        {
                            return kept;
                        }
                        wide = Some((tried, over));
                        t1 = cur.t() + dir * part * h;
                        continue;
                    }
                    // the wedge is not settled over a span's cells, which are as wide as its
                    // bound: a shorter span's are narrower (row PF6332). One that turns over
                    // is the input's
                    Err(TraceError::LeavesWedge { turns: false, .. }) => 0.5,
                    Err(TraceError::Rail {
                        cause: RailError::NoSeries { past, .. },
                        ..
                    }) if *past || first => 0.5,
                    // no proof at this length: a wider span kept stands, being proved
                    Err(
                        TraceError::Station {
                            cause:
                                StationError::NoFoot { .. }
                                | StationError::NoSection { .. }
                                | StationError::NotEnclosed { .. }
                                | StationError::Undecided { .. }
                                | StationError::SideOffPiece { .. },
                            ..
                        }
                        | TraceError::Rail {
                            cause:
                                RailError::NoBox { .. }
                                | RailError::NoSeries { .. }
                                | RailError::Branch { .. },
                            ..
                        },
                    ) => return wide.map_or(tried, |(kept, _)| kept),
                    // any other refusal is the answer, a turn proved here too, whatever span
                    // is kept
                    Err(_) => return tried,
                };
                t1 = cur.t() + dir * cut * h;
                short = Some(tried);
                continue;
            }
            t1 = if part * h <= least {
                last
            } else {
                cur.t() + dir * part * h
            };
        }
        match wide.map(|(kept, _)| kept).or(short) {
            Some(tried) => ends(tried, turned),
            None => ends(once(last), turned),
        }
    }

    /// [`Tracer::knot_at`]'s one try at `t1`.
    fn knot_at_once(
        &self,
        cur: &RailKnot,
        t1: f64,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        let (knot, span) = self.knot_unheld(cur, t1, budget)?;
        self.held(&span, budget)?;
        Ok((knot, span))
    }

    /// The wedge of a chamfer held from the edge past the edge's ends, over `span`
    /// ([`Tracer::held_past_ends`]).
    fn held(&self, span: &RailSpan, budget: &mut Budget) -> Result<(), TraceError> {
        match self.blend.size() {
            DefSize::Chords(_) => self.held_past_ends(span, span.t(), budget),
            _ => Ok(()),
        }
    }

    /// [`Tracer::knot_at_once`] without [`Tracer::held`].
    fn knot_unheld(
        &self,
        cur: &RailKnot,
        t1: f64,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        budget.charge(1)?;
        let (seed, side) = (self.blend.seed_toward(cur, t1), arriving(t1 - cur.t()));
        let station = |cause| TraceError::Station {
            edge: self.edge,
            cause,
        };
        let rail = |cause| TraceError::Rail {
            edge: self.edge,
            cause,
        };
        // at the end of a held chamfer's edge its rails may turn, where it starts to narrow into
        // the next edge's tangent end, and past it this edge's faces may have no section of the
        // asked length: the span ends there by its own side's rate (row PF1992)
        // (not at a tangent end, where the chamfer closes and the leg with it: [`Tracer::close`])
        let ends = self.blend.held_along() && self.edge_t.contains(&t1) && {
            let [a, b] = self.edge_t;
            let [below, above] = self.blend.narrows();
            !(if t1 == a.min(b) { below } else { above })
        };
        let knot = if self.knots_by_newton() {
            // the knot as the pin's sampled trace solves it, Newton's feet with no proof
            // (row PF3872); a station is proved from the same seed only where an exit reads one
            let knot = if ends {
                self.blend.rail_knot_sampled_from_at_end(t1, seed, side)
            } else {
                self.blend.rail_knot_sampled_from(t1, seed, side)
            }
            .map_err(station)?;
            budget.charge(1)?;
            match knot {
                // a foot past its support's own domain (row PF4119): the station is proved
                // from the same seed (the same values where it answers), so the march goes
                // no further on a support's continuation than the proof reads it, as the
                // certified march's does; [`Tracer::knot_from`] halves a step the proof
                // does not read. With Newton alone F21's rounds of edges 130 and 132 ran on
                // to t -3.86 and 19.36 where the certified march stops at 0.67 and 18.80
                // (the feet's residual from 1e-13 to 5e-8, the proof's enclosure of the
                // system at the point past 1); the net of 132's round folded
                Ok(k) if !self.blend.feet_in_domains(&k.near()) => {
                    let st = self.blend.station_from(t1, seed).map_err(station)?;
                    budget.charge(1)?;
                    if ends {
                        self.end_knot(&st, side)
                    } else {
                        self.rail_knot(&st, side)
                    }
                }
                knot => knot,
            }
        } else if self.sampled() {
            let st = self.blend.station_from(t1, seed).map_err(station)?;
            budget.charge(1)?;
            if ends {
                self.end_knot(&st, side)
            } else {
                self.rail_knot(&st, side)
            }
        } else {
            // the knot's box test at the point is the station's own proof (row SD3)
            let (_, knot) = self
                .blend
                .station_knot_from(t1, seed, side)
                .map_err(station)?;
            budget.charge(1)?;
            knot.and_then(|k| self.joined(&k).map(|()| k))
        }
        .map_err(rail)?;
        budget.charge(2)?;
        let span = self.span(cur, &knot).map_err(rail)?;
        if matches!(self.blend.size(), DefSize::Setbacks(_)) {
            budget.charge(2)?;
            self.in_wedge(&span)?;
        }
        Ok((knot, span))
    }

    /// The wedge past the edge's end proved over the spans of `run` from there to `k0`, the knot
    /// this trace goes on from outward along `dir`, inside that run or at its end
    /// ([`Tracer::held_past_ends`]): a run marched on from its end, or a piece rolled on from one,
    /// has no proof of its own to go on from.
    ///
    /// The proof reads the feet of those spans on this trace's supports, so they must be this
    /// trace's own sections: the last one read ends at `k0`, with the same feet there
    /// ([`Tracer::ends_at`]).
    ///
    /// perf: those spans' proof read again, once per trace that goes on past an edge's end.
    ///
    /// # Errors
    ///
    /// As [`Tracer::held_past_ends`]; [`TraceError::LeavesWedge`], not `turns`, where the spans do
    /// not end at `k0`.
    fn held_before(
        &self,
        run: &[RailSpan],
        k0: &RailKnot,
        dir: f64,
        budget: &mut Budget,
    ) -> Result<(), TraceError> {
        if !matches!(self.blend.size(), DefSize::Chords(_)) {
            return Ok(());
        }
        let start = k0.t();
        let [ta, tb] = self.edge_t;
        let part = |span: &RailSpan| {
            let [a, b] = span.t();
            let (lo, hi) = if dir > 0.0 {
                (a.max(ta.max(tb)), b.min(start))
            } else {
                (a.max(start), b.min(ta.min(tb)))
            };
            (lo < hi).then_some([lo, hi])
        };
        let mut parts: Vec<_> = run.iter().filter_map(|s| Some((s, part(s)?))).collect();
        if dir < 0.0 {
            parts.reverse();
        }
        if let Some(&(span, t)) = parts.last()
            && !self.ends_at(span, t, k0, dir)
        {
            return Err(TraceError::LeavesWedge {
                edge: self.edge,
                t,
                turns: false,
            });
        }
        for (span, t) in parts {
            self.held_or_owed(span, t, budget)?;
        }
        Ok(())
    }

    /// [`Tracer::held_past_ends`] of a span the march takes: where the wedge is not proved kept
    /// over it, neither to turn over, the span is taken and noted, and a run that keeps it owes
    /// the proof ([`Sides::unkept`], [`Owed::WedgeKept`], row `PF1992`). A wedge proved to turn
    /// over is refused.
    fn held_or_owed(
        &self,
        span: &RailSpan,
        t: [f64; 2],
        budget: &mut Budget,
    ) -> Result<(), TraceError> {
        if !matches!(self.blend.size(), DefSize::Chords(_)) {
            return Ok(());
        }
        match self.held_past_ends(span, t, budget) {
            Err(TraceError::LeavesWedge { turns: false, .. }) => {
                self.sides
                    .unproved
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                    .push(span.t());
                Ok(())
            }
            r => r,
        }
    }

    /// Whether the part `t` of `span` ends at the knot `k0`, outward along `dir`, with each foot
    /// the wedge's proof reads there within the span's bound, or the tolerance, of the knot's. A
    /// foot rolled off another face is not read ([`crate::wedge::Start::holds`]).
    fn ends_at(&self, span: &RailSpan, t: [f64; 2], k0: &RailKnot, dir: f64) -> bool {
        let start = k0.t();
        let [a, b] = span.t();
        if (if dir > 0.0 { t[1] } else { t[0] }) != start {
            return false;
        }
        let share = (start - a) / (b - a);
        let [u0, v0, u1, v1] = k0.x();
        let feet = [Point2::new(u0, v0), Point2::new(u1, v1)];
        let near = worst(span).max(self.tol);
        let sides = self.blend.supports().iter().zip(span.controls()).zip(feet);
        sides.into_iter().all(|((s, controls), foot)| {
            if s.lead_at(start).is_some() {
                return true;
            }
            let mut row = controls.to_vec();
            while row.len() > 1 {
                let next = row.iter().zip(row.iter().skip(1));
                row = next
                    .map(|(&p, &q)| if share == 1.0 { q } else { p + (q - p) * share })
                    .collect();
            }
            let on = |uv: Point2| s.surface().jet::<0>(uv, ABOVE).get(0, 0);
            let read = row.first().and_then(|&uv| on(uv));
            read.zip(on(foot))
                .is_some_and(|(p, q)| (p - q).length() <= near)
        })
    }

    /// Proves the wedge of a chamfer held from the edge ([`DefSize::Chords`]) over the part of
    /// the stretch `t` of `span` that runs past an end of the edge ([`crate::wedge::PastEnd`]): on the edge
    /// itself it is proved once, before the trace ([`crate::wedge::keeps_side`]). Each end is
    /// followed outward from the edge, so a span is read from where the march has proved it.
    fn held_past_ends(
        &self,
        span: &RailSpan,
        t: [f64; 2],
        budget: &mut Budget,
    ) -> Result<(), TraceError> {
        // the march reads its stop before every span; within one the budget bounds the work
        let stop = &Stop::new();
        let (lo, hi) = (t[0].min(t[1]), t[0].max(t[1]));
        let [ta, tb] = self.edge_t;
        // the stations hold their distances from the spine, so no bound of theirs sees a spine
        // that has left the walls: that is measured here, at three stations of the span (a
        // sample). Only where the spine is the curve the walls were followed along
        // ([`met_past`]): not where none was (a wall's domain ends with the edge, a loft's
        // crease at its corner: the sections go on from the edge's own curve), nor where the
        // spine goes on along the next link's edge, which lies on the next link's walls and
        // leaves these as the curvatures differ (two rims meeting in a seam, 1e-4 in 0.04)
        let spine = self.blend.spine();
        let [before, after] = self.sides.followed;
        let followed = |u: f64| (u < ta.min(tb) && before) || (u > ta.max(tb) && after);
        let seeds = span.controls().map(|[p, ..]| p);
        for u in [lo, 0.5 * (lo + hi), hi] {
            if followed(u) {
                spine_on_walls(self.edge, &self.blend, u, seeds, self.tol, budget, stop)?;
            }
        }
        let mut kept = self
            .sides
            .past
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let [s0, s1] = self.blend.supports();
        let feet = |k: usize, part: [f64; 2]| {
            crate::wedge::feet_over(span, [s0.surface(), s1.surface()], k, part)
        };
        let (first, last) = (ta.min(tb), ta.max(tb));
        // per end: the span from its end nearer the edge outward
        let ends = [
            (first, [hi.min(first), lo], false),
            (last, [lo.max(last), hi], true),
        ];
        for (kept, (joint, [near, to], after)) in kept.iter_mut().zip(ends) {
            if if after { to <= joint } else { to >= joint } {
                continue;
            }
            let (starts, swapped) = self.starts_past(joint, to)?;
            let end = match kept {
                Some(end) if end.starts_on(&starts) => end,
                // followed from the edge's end, so only from a span that begins there
                _ if near == joint => kept.insert(crate::wedge::PastEnd::new(
                    self.body,
                    self.edge,
                    spine,
                    (joint, after),
                    (starts, swapped),
                    &feet,
                    budget,
                )?),
                _ => {
                    return Err(TraceError::LeavesWedge {
                        edge: self.edge,
                        t: [lo, hi],
                        turns: false,
                    });
                }
            };
            end.reach(spine, [near, to], &feet, budget, stop)?;
        }
        Ok(())
    }

    /// The faces the sections past the edge's end at `joint` start on out to `to`, in this
    /// trace's order, and whether that is the edge's uses' order swapped.
    ///
    /// # Errors
    ///
    /// [`TraceError::LeavesWedge`] where a side's start is not one face's from `joint` to `to`
    /// ([`one_lead`]), or not on a face known there: the edge's own, or the next link's rolled
    /// off at `joint`.
    fn starts_past(
        &self,
        joint: f64,
        to: f64,
    ) -> Result<([crate::wedge::Start; 2], bool), TraceError> {
        let missing = || TraceError::NoEdge { edge: self.edge };
        let edge = self.body.edge(self.edge).ok_or_else(missing)?;
        let mut own = edge.uses().map(scx_brep::Use::face);
        let (Some(f0), Some(f1)) = (own.next(), own.next()) else {
            return Err(missing());
        };
        // the trace's sides against the edge's uses: a side swapped for a neighbour's face
        // (its slot kept) is told by the other one
        let same = !(self.faces[0] == f1.id() || self.faces[1] == f0.id())
            || self.faces == [f0.id(), f1.id()];
        let faces = if same { [f0, f1] } else { [f1, f0] };
        let unread = || TraceError::LeavesWedge {
            edge: self.edge,
            t: [joint.min(to), joint.max(to)],
            turns: false,
        };
        let whole = self.blend.whole_supports();
        let start = |k: usize| {
            let (Some(s), Some(face)) = (whole.get(k), faces.get(k)) else {
                return Err(missing());
            };
            let lead = one_lead(s.leads(), joint, to).map_err(|Switches| unread())?;
            match lead {
                Some(l) if l.on.get(usize::from(to < joint)) == Some(&Some(joint)) => {
                    Ok(crate::wedge::Start {
                        surface: Arc::clone(&l.surface),
                        led: Some(l.seed),
                        holds: true,
                    })
                }
                // a roll-on piece: the section starts on the edge's own face, the first one
                // rolled off
                Some(l) if l.throughout() => {
                    let first = core::iter::successors(Some(l), |l| l.before.as_deref()).last();
                    Ok(crate::wedge::Start {
                        surface: Arc::clone(&first.unwrap_or(l).surface),
                        led: None,
                        holds: true,
                    })
                }
                // the section runs on the support itself from the spine's point
                None if self.faces.get(k) == Some(&face.id()) => Ok(crate::wedge::Start {
                    surface: Arc::clone(s.shared()),
                    led: None,
                    holds: false,
                }),
                _ => Err(unread()),
            }
        };
        Ok(([start(0)?, start(1)?], !same))
    }

    /// Proves that a chamfer of held setbacks stays in the wedge over `span` (research 80
    /// row BL54): `(n_1 x n_2) . T` keeps one sign over the span, with each `n_k` the
    /// support's `S_u x S_v` enclosed over the rail's cell (which holds the exact foot's
    /// parameters) and `T` the spine's derivative enclosed over the span by its control
    /// hull ([`Curve::enclose_jet_over`]; the interval evaluator's box over a traced spine is
    /// too wide to settle the sign on an elliptic hole rim). The side signs
    /// and the normals' lengths only scale it, so a zero-free enclosure is the proof; spans
    /// meet at knots, so the sign is the seed's along the whole march.
    ///
    /// In a section the held chamfer measures each setback back from where the supports'
    /// tangent lines at the feet meet; that point is the wedge's corner while the lines
    /// cross the way the edge's own do, and is past the chord once they have turned through
    /// parallel, which is where this product passes zero.
    ///
    /// Not asked of a chamfer held from the edge ([`DefSize::Chords`], row `PF6216`): each of
    /// its feet lies the distance asked along its own face from the edge, and no corner is
    /// read from the feet's tangents, so those may turn through parallel with the section
    /// whole (a hole's rim over a round of radius 10, chamfered past `10 pi / 3`: the round's
    /// tangent at the foot is parallel to the hole's wall where the foot reaches the round's
    /// lower end). What such a chamfer does need, that the wedge at the edge itself does not
    /// turn over, is proved of the edge once, before the trace ([`crate::wedge::keeps_side`]).
    fn in_wedge(&self, span: &RailSpan) -> Result<(), TraceError> {
        let t = span.t();
        let (lo, hi) = if t[0] <= t[1] {
            (t[0], t[1])
        } else {
            (t[1], t[0])
        };
        let [s0, s1] = self.blend.supports();
        let [c0, c1] = span.cells();
        // read only on the refusal path (row PF3727)
        let turned = || TraceError::LeavesWedge {
            edge: self.edge,
            t: [lo, hi],
            turns: self.wedge_turns(span),
        };
        let (Some(n0), Some(n1)) = (s0.surface().normal_over(c0), s1.surface().normal_over(c1))
        else {
            return Err(turned());
        };
        let tan = if lo < hi {
            self.blend.spine().enclose_jet_over(lo, hi).d[0]
        } else {
            self.blend
                .spine()
                .jet_over::<1>(Ivl::new(lo, hi), Approach::Above)
                .d[0]
        };
        if wedge_kept(n0, n1, tan) {
            Ok(())
        } else {
            Err(turned())
        }
    }

    /// Whether `(n_1 x n_2) . T` of [`Self::in_wedge`] is proved of one sign at one end of
    /// `span` and of the other at the other: the edge's wedge turns over between them (its
    /// convexity changes), so no chamfer of held setbacks follows it and
    /// [`TraceError::LeavesWedge`] refuses the input (row `PF3727`), not an enclosure too
    /// wide to settle the sign. Each end's normals are enclosed over the stored rail's end
    /// point padded by its certified deviation ([`RailSpan::deviation`]), a box that holds
    /// the exact foot there, and `T` is the spine's derivative at the end, read from the
    /// span's side.
    fn wedge_turns(&self, span: &RailSpan) -> bool {
        let [s0, s1] = self.blend.supports();
        let t = span.t();
        let controls = span.controls();
        let [du0, dv0, du1, dv1] = span.deviation();
        let pad = [Vec2::new(du0, dv0), Vec2::new(du1, dv1)];
        let sign_at = |end: usize, at: f64, from: f64| -> Option<bool> {
            let cell = |rail: usize| -> Option<Extent2d> {
                let p = *controls.get(rail)?.get(end)?;
                Extent2d::from_point(p)?.expanded_vec(*pad.get(rail)?)
            };
            let n0 = s0.surface().normal_over(cell(0)?)?;
            let n1 = s1.surface().normal_over(cell(1)?)?;
            let side = if at <= from {
                Approach::Above
            } else {
                Approach::Below
            };
            let tan = self.blend.spine().jet_over::<1>(Ivl::new(at, at), side).d[0];
            crate::wedge::wedge_sign(n0, n1, tan)
        };
        let [a, b] = t;
        matches!(
            (sign_at(0, a, b), sign_at(3, b, a)),
            (Some(x), Some(y)) if x != y
        )
    }

    /// Where rail `j` first leaves its face in the span `cur..knot` (along `dir`): the
    /// bracket and the station at its outside end, or `None` where it stays on the face.
    /// A foot held on the face at the span's end ([`Track`]) is taken as on it.
    fn exit(
        &self,
        j: usize,
        cur: &RailKnot,
        knot: &RailKnot,
        span: &RailSpan,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([f64; 2], Station)>, TraceError> {
        Ok(self.exit_tracked(j, cur, knot, span, dir, budget, stop)?.0)
    }

    /// [`Self::exit`] with how the search read the feet ([`Track`]): where it finds no exit,
    /// whether the span ends on a held foot.
    #[allow(clippy::too_many_arguments)]
    fn exit_tracked(
        &self,
        j: usize,
        cur: &RailKnot,
        knot: &RailKnot,
        span: &RailSpan,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Exit, Track), TraceError> {
        let mut track = Track::from(cur.t());
        let cell = span.cells().get(j).copied();
        if let Some(c) = cell
            && self.cell_side(j, c)? == UvSide::Inside
        {
            track.on_face(knot.t());
            return Ok((None, track));
        }
        let (a, b) = if dir > 0.0 { (cur, knot) } else { (knot, cur) };
        // toward the vertex where the law runs to zero, the rail and the face's corner narrow
        // together: the span is read by halves of what is left, until the foot is at the
        // vertex to the tolerance
        let end = self
            .edge_t
            .into_iter()
            .zip(self.zeros)
            .find_map(|(t, v)| v.filter(|_| t == knot.t()))
            .and_then(|v| self.body.vertex(v));
        if let Some(v) = end {
            let mut from = self.knot_station(cur)?;
            for _ in 0..64 {
                let near = from
                    .feet()
                    .get(j)
                    .is_none_or(|f| f.distance(v.point()) <= self.tol);
                let m = 0.5 * (from.t() + knot.t());
                if near || m == from.t() || m == knot.t() {
                    break;
                }
                let to = self.station_at(a, b, m, budget)?;
                let (t0, t1) = (from.t(), m);
                let x = self.exit_search(j, [a, b], [t0, t1], to, &mut track, budget, stop)?;
                if x.is_some() {
                    return Ok((x, track));
                }
                from = to;
            }
            return Ok((None, track));
        }
        // The decision site ExitPastEnd's Sample arm (row PF4311, Owed 237): past the edge's
        // end, a span whose end station is not proved (a limit point of the sections, where
        // the proof of a Newton knot's station is singular, F21's round of 132) is read as
        // holding no exit, and the leg runs out there; the plan's End cuts the round on its
        // plane before it. The pin traces the offsets' SSI on extended supports, with no
        // station to prove (`FilletIntersector::compute_next_point`). Prove refuses as before
        let end_station = match self.knot_station(knot) {
            Ok(s) => s,
            Err(TraceError::Station { .. })
                if self.exit_past_end.is_some() && !self.inside_edge(knot.t()) =>
            {
                track.past_end = true;
                return Ok((None, track));
            }
            Err(e) => return Err(e),
        };
        let x = self.exit_search(
            j,
            [a, b],
            [cur.t(), knot.t()],
            end_station,
            &mut track,
            budget,
            stop,
        )?;
        Ok((x, track))
    }

    /// [`Self::first_exit`] from the span's whole cell, or, where the decision site
    /// `ExitSamples` took its Sample arm ([`Tracer::exits`]), [`Self::sampled_exit`].
    #[allow(clippy::too_many_arguments)]
    fn exit_search(
        &self,
        j: usize,
        ends: [&RailKnot; 2],
        over: [f64; 2],
        end: Station,
        track: &mut Track,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([f64; 2], Station)>, TraceError> {
        if self.exits.is_some() {
            self.sampled_exit(j, ends, over, end, track, budget, stop)
        } else {
            self.first_exit(j, ends, over, end, CELL_DEPTH, track, budget, stop)
        }
    }

    /// The Sample arm of the decision site `ExitSamples` (row PF4301, Owed 225): where rail
    /// `j` first leaves its face in `from..to`, read from its feet at the span's quarters (on
    /// the rails' Hermite interpolant, [`RailKnot::between`]) and at `end`, the station at
    /// `to`, each by the point-in-face test. A quarter read off the face is solved as a
    /// station and read again; a foot off the face is held where it is within the tolerance
    /// of the face's boundary ([`Self::held_on_face`]), else the rail leaves in that quarter:
    /// the certified search reads that quarter alone ([`Self::first_exit`], its cells as fine
    /// as over the whole span; row PF4353), so the exit is the one Prove finds there. A foot
    /// near the boundary is on the face. A quarter whose two feet read on the face is read
    /// by the certified search too where its feet's box, grown by a quarter of its size for
    /// the rail's sag, meets the box of a boundary edge of the face other than the blended
    /// one ([`Self::quarter_meets_rim`], row PF4759): a rail that leaves and returns between
    /// two samples (the 5158 plate's round across a hole) is found there. Its gap: a notch
    /// whose edges' boxes do not reach the quarter's grown box is still read as staying on
    /// the face (Owed 225 as before).
    ///
    /// perf: on the r 0.1 torus-cone touch-start round (row PF4301) four point tests and
    /// a station only at a foot read off the face, in place of up to fifteen Krawczyk cells
    /// and their boundary walks a span: the op 10.6G to 2.35G instructions under Sample (the
    /// pin 4.57G). perf: the certified search over the exit's quarter (row PF4353) is paid
    /// only on the span a rail leaves its face in, about one a rail. perf: the box test of
    /// a quarter read on the face (row PF4759) is three surface points and a box against
    /// each boundary edge's cached box; the certified search runs only where they meet.
    #[allow(clippy::too_many_arguments)]
    fn sampled_exit(
        &self,
        j: usize,
        [a, b]: [&RailKnot; 2],
        [from, to]: [f64; 2],
        end: Station,
        track: &mut Track,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([f64; 2], Station)>, TraceError> {
        budget.charge(1)?;
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        let between = |t: f64| {
            let [p, q] = RailKnot::between(a, b, t);
            if j == 0 { p } else { q }
        };
        // the exit itself is found by the certified search over the quarter the samples saw
        // it in (row PF4353), down to the cells the search of the whole span reads at its
        // depth: a bracket halved from a foot read on the interpolant ended on a graze where
        // the rail runs along a boundary edge (a round's rail on an earlier round's rim),
        // 0.07 mm before the end face's corner it leaves by
        let depth = CELL_DEPTH.saturating_sub(EXIT_SAMPLES.ilog2());
        let mut rims = None;
        let mut end = Some(end);
        let mut prev = from;
        for k in 1..=EXIT_SAMPLES {
            let t = if k == EXIT_SAMPLES {
                to
            } else {
                from + (to - from) * f64::from(k) / f64::from(EXIT_SAMPLES)
            };
            let at = if k == EXIT_SAMPLES {
                end.take()
            } else if self.point_side(j, between(t))? == UvSide::Outside {
                Some(self.station_at(a, b, t, budget)?)
            } else {
                None
            };
            let on_face = match &at {
                None => true,
                Some(s) => self.point_side(j, uv(s))? != UvSide::Outside,
            };
            if on_face {
                if self.quarter_meets_rim(j, [between(prev), between(t)], &mut rims)? {
                    let at = match at {
                        Some(s) => s,
                        None => self.station_at(a, b, t, budget)?,
                    };
                    if let Some(x) =
                        self.first_exit(j, [a, b], [prev, t], at, depth, track, budget, stop)?
                    {
                        return Ok(Some(x));
                    }
                } else {
                    track.on_face(t);
                }
            } else if let Some(at) = at {
                if self.held_on_face(j, &at, budget, stop)? {
                    track.hold(t, at);
                } else if let Some(x) =
                    self.first_exit(j, [a, b], [prev, t], at, depth, track, budget, stop)?
                {
                    return Ok(Some(x));
                }
            }
            prev = t;
        }
        Ok(None)
    }

    /// Whether the quarter of rail `j` between the feet `uv` (read on the face) may cross a
    /// boundary edge of the face between them: the box of its feet and of its chord's middle
    /// on the support, grown by a quarter of its size for the rail's sag and by the
    /// tolerance, meets the box of a boundary edge other than the blended one. `rims` holds
    /// the face's edge boxes, read on the first ask. A gate of [`Self::sampled_exit`]
    /// (row PF4759), sampled: a notch whose edge boxes miss the grown box is not seen.
    fn quarter_meets_rim(
        &self,
        j: usize,
        uv: [Point2; 2],
        rims: &mut Option<Vec<Extent3d>>,
    ) -> Result<bool, TraceError> {
        if self.on_throughout(j) {
            return Ok(false);
        }
        let Some(s) = self.blend.supports().get(j) else {
            return Ok(true);
        };
        if rims.is_none() {
            let face = self.face(j)?;
            let mut v = Vec::new();
            for u in face.uses() {
                let e = u.edge();
                if e.id() == self.edge {
                    continue;
                }
                match e.bounding_box() {
                    Some(b) => v.push(b),
                    // an edge that cannot be boxed: every quarter is searched
                    None => return Ok(true),
                }
            }
            *rims = Some(v);
        }
        let [p, q] = uv;
        let m = Point2::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
        let pts = [p, m, q].map(|w| s.surface().point(w));
        let Some(quarter) =
            Extent3d::hull(pts).and_then(|h| h.expanded(0.25 * h.max_length() + self.tol))
        else {
            return Ok(true);
        };
        Ok(rims
            .as_deref()
            .is_some_and(|r| r.iter().any(|b| !b.are_disjoint(&quarter, 0.0))))
    }

    /// The first point of `from..to` (along the march) where rail `j` is proved outside its
    /// face, bracketed from the last foot `track` read on the face ([`Track`]); `end` is the
    /// station at `to` where known.
    #[allow(clippy::too_many_arguments)]
    fn first_exit(
        &self,
        j: usize,
        [a, b]: [&RailKnot; 2],
        [from, to]: [f64; 2],
        end: Station,
        depth: u32,
        track: &mut Track,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([f64; 2], Station)>, TraceError> {
        budget.charge(1)?;
        let sub = [from.min(to), from.max(to)];
        // row PF6732: a held chamfer's cells are sampled, as its spans are
        let cells = if self.blend.held_along() {
            self.blend.rail_cells_sampled(a, b, sub)
        } else {
            self.blend.rail_cells(a, b, sub)
        };
        let side = match cells {
            Some(cells) => match cells.get(j) {
                Some(c) => self.cell_side(j, *c)?,
                None => UvSide::Near,
            },
            None => UvSide::Near,
        };
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        match side {
            UvSide::Inside => {
                track.on_face(to);
                Ok(None)
            }
            // a cell proved off the face is an exit only where its foot at `to` is past the
            // tolerance of the face's boundary (row PF2434, the grazing rule): a foot within
            // it is held, and the cell is read as a near one is, down to the cell depth
            UvSide::Outside if end.t() != to || !self.held_on_face(j, &end, budget, stop)? => {
                let (out, at) = track.out_to(to, end);
                self.bracket(j, a, b, track.inside, out, at, budget, stop)
                    .map(Some)
            }
            UvSide::Outside if depth == 0 => {
                track.hold(to, end);
                Ok(None)
            }
            UvSide::Near if depth == 0 => {
                if end.t() == to && self.point_side(j, uv(&end))? == UvSide::Outside {
                    if self.held_on_face(j, &end, budget, stop)? {
                        track.hold(to, end);
                        return Ok(None);
                    }
                    let (out, at) = track.out_to(to, end);
                    self.bracket(j, a, b, track.inside, out, at, budget, stop)
                        .map(Some)
                } else {
                    track.on_face(to);
                    Ok(None)
                }
            }
            UvSide::Near | UvSide::Outside => {
                let m = 0.5 * (from + to);
                let sm = self.station_at(a, b, m, budget)?;
                let ends = [a, b];
                if let Some(x) =
                    self.first_exit(j, ends, [from, m], sm, depth - 1, track, budget, stop)?
                {
                    return Ok(Some(x));
                }
                self.first_exit(j, ends, [m, to], end, depth - 1, track, budget, stop)
            }
        }
    }

    /// Whether a leg's limit is no end of the rail: the edge is closed and the leg ends at
    /// its own vertex (joined there to nothing, or to itself), so both legs end at that one
    /// vertex and the rail runs on across it from one leg into the other (row PF2463).
    fn runs_on_round(&self, join: Option<VertexId>) -> bool {
        self.body.edge(self.edge).is_some_and(|e| {
            let v = e.start().id();
            v == e.end().id() && join.is_none_or(|j| j == v)
        })
    }

    /// Whether the foot of rail `j` at `end`, read outside its face, is still on it: within the
    /// tolerance (and the edge's accuracy) of one of the face's boundary edges, by that
    /// edge's own inversion in space (rows `MR1j`, `SD238`; ruling 12-08 on grazing touches).
    /// The point-in-face test reads a foot's rounded parameters against the loops exactly, so
    /// a foot on a boundary edge reads in or out by rounding alone: a rail that runs along the
    /// edge (a round as wide as the face beside it, whose rail is that face's other rim), or
    /// one that touches it tangentially (`pt-747b9a6030ae77ca`: the plane rail grazes the
    /// block's rim where the boss cylinder's arcs join, its foot at `y = -4.4e-16`). Within the
    /// tolerance it is on the face, as the edge's own points are; an exit counts only where a
    /// foot is past the tolerance. A rail that truly crosses the edge is proved off a span
    /// later, bracketed from this foot. The blended edge itself is one of those edges (row
    /// PF5169): toward an end where the faces turn tangent, a chamfer's width closes to
    /// second order and its rails run within the tolerance of the edge, so a foot reads off
    /// the face across the edge by rounding alone (14283's tangent bore: edge 17's rail on
    /// the torus 1.9e-9 from the edge, read as leaving 0.21 short of the tip). The pin
    /// classifies such a rail point ON the boundary and keeps it (`split_fillet_geom_in`
    /// over the rail's curve classification); a foot proved off across the blended edge past
    /// the tolerance is still an exit.
    fn held_on_face(
        &self,
        j: usize,
        end: &Station,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        self.held_by(j, end, &mut None, budget, stop)
    }

    /// [`Tracer::held_on_face`] with the face's boundary edges read once into `cands` (left
    /// `None` until the first foot is asked about) for a search that asks of many feet.
    fn held_by(
        &self,
        j: usize,
        end: &Station,
        cands: &mut Option<Vec<crate::leave::Candidate<'a>>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Some(&face) = self.faces.get(j) else {
            return Ok(false);
        };
        let Some(&foot) = end.feet().get(j) else {
            return Ok(false);
        };
        if cands.is_none() {
            *cands = Some(crate::leave::candidates_of(self.body, None, face).unwrap_or_default());
        }
        for c in cands.iter().flatten() {
            if self.near_edge(c, foot, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `foot` lies within the tolerance (and the edge's accuracy) of candidate `c`'s
    /// edge, over the edge's span.
    fn near_edge(
        &self,
        c: &crate::leave::Candidate<'_>,
        foot: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        budget.charge(1)?;
        let domain = Extent1d::new(c.interval[0], c.interval[1]);
        match c.curve.invert_within(foot, domain.as_ref(), budget, stop) {
            Ok(Inversion::Inside(f)) => Ok(f.distance <= self.tol + c.accuracy),
            Err(CurveError::Exhausted(x)) => Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => Err(TraceError::Stopped),
            Ok(Inversion::Outside(_)) | Err(_) => Ok(false),
        }
    }

    /// Halves `[from, to]` (rail `j` on its face at `from`, proved off it somewhere in the
    /// span) until the feet at its ends are within the tolerance: the bracket and the
    /// station at its outside end. The halves that [`Self::skip_halves`] can foretell are not
    /// solved.
    ///
    /// Where the rail leaves the face more than once in the span, halving finds one of the
    /// exits, not always the first, and never a way back onto the face: the inside end is
    /// never proved off the face, the outside end always is.
    #[allow(clippy::too_many_arguments)]
    fn bracket(
        &self,
        j: usize,
        a: &RailKnot,
        b: &RailKnot,
        from: f64,
        to: f64,
        end: Station,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<([f64; 2], Station), TraceError> {
        let foot = |s: &Station| s.feet().get(j).copied();
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        let mut lo = self.station_at(a, b, from, budget)?;
        let mut hi = if end.t() == to {
            end
        } else {
            self.station_at(a, b, to, budget)?
        };
        // the outside end must be proved off the face; where `to` is not, the first point
        // proved off lies between (the cell said so): halve towards it
        let mut skipped = false;
        // the face's boundary edges, for the grazing rule at the halves (row PF4088)
        let mut cands = None;
        for _ in 0..64 {
            let gap = match (foot(&lo), foot(&hi)) {
                (Some(p), Some(q)) => (q - p).length(),
                _ => 0.0,
            };
            let hi_out = self.point_side(j, uv(&hi))? == UvSide::Outside;
            if hi_out && gap <= self.tol {
                break;
            }
            if hi_out && !skipped {
                skipped = true;
                if let Some([first, second]) =
                    self.skip_halves(j, [a, b], [&lo, &hi], gap, budget)?
                {
                    // the span skipped to may end on a graze as a half may (row PF4088)
                    [lo, hi] =
                        match self.past_graze(j, a, b, &second, &hi, &mut cands, budget, stop)? {
                            Some(on) => [on, hi],
                            None => [first, second],
                        };
                    continue;
                }
            }
            let m = 0.5 * (lo.t() + hi.t());
            if m == lo.t() || m == hi.t() {
                break;
            }
            let sm = self.station_at(a, b, m, budget)?;
            if self.point_side(j, uv(&sm))? == UvSide::Outside {
                // a graze (row PF4088): a rail that runs along a boundary edge (a round's rail
                // on an earlier round's rim) reads off the face by rounding along the edge. Where
                // the half is held on the face by the grazing rule, a station proved on the face
                // between it and the outside end is the bracket's inside end instead
                match self.past_graze(j, a, b, &sm, &hi, &mut cands, budget, stop)? {
                    Some(on) => lo = on,
                    None => hi = sm,
                }
            } else if hi_out {
                lo = sm;
            } else {
                // neither end proved off: the cell's outside part lies beyond the middle
                lo = sm;
            }
        }
        Ok(([lo.t(), hi.t()], hi))
    }

    /// Under a sampled trace, where the half `sm` of an exit's bracket is read off rail `j`'s
    /// face but held on it by the grazing rule ([`Tracer::held_on_face`], row `PF2434`), the
    /// first of three stations between it and the outside end `hi` (from the outside end back)
    /// read on the face: the rail came back on, so `sm` was a graze and not the exit (row
    /// PF4088). `None` where none is on, or `sm` is not held, or the trace is certified: the
    /// half is off the face as read. Nothing is taken on the hold alone: the inside end found
    /// is read on the face, as halving's are.
    ///
    /// The sampled trace's longer spans put a half on such a graze where the certified
    /// trace's shorter ones happened not to, and its bracket ended 0.07 mm short of the end
    /// face the rail leaves by.
    #[allow(clippy::too_many_arguments)]
    fn past_graze(
        &self,
        j: usize,
        a: &RailKnot,
        b: &RailKnot,
        sm: &Station,
        hi: &Station,
        cands: &mut Option<Vec<crate::leave::Candidate<'a>>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Station>, TraceError> {
        if !self.sampled() || !self.held_by(j, sm, cands, budget, stop)? {
            return Ok(None);
        }
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        for f in [0.75, 0.5, 0.25] {
            let t = sm.t() + f * (hi.t() - sm.t());
            let s = self.station_at(a, b, t, budget)?;
            if self.point_side(j, uv(&s))? != UvSide::Outside {
                return Ok(Some(s));
            }
        }
        Ok(None)
    }

    /// The span halving `ends` (rail `j` proved off its face at the second, `gap` from the
    /// first) comes to just before its feet are within the tolerance, with only a few
    /// stations solved: a station costs some hundred times a point's test on the face.
    ///
    /// Each half is taken by the side of the rail interpolated at its middle, and the span
    /// they come to is proved: not proved off the face at its first end and off it at its
    /// second. An end on the other side than foretold is kept, with how far the interpolation
    /// was from it, and the halves are taken again. `None` where that fails four times, and
    /// halving goes on from `ends`.
    fn skip_halves(
        &self,
        j: usize,
        [a, b]: [&RailKnot; 2],
        ends: [&Station; 2],
        gap: f64,
        budget: &mut Budget,
    ) -> Result<Option<[Station; 2]>, TraceError> {
        let halves = fmath::log2(gap / self.tol).floor();
        if !(4.0..48.0).contains(&halves) {
            return Ok(None);
        }
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        let between = |t: f64| {
            let [p, q] = RailKnot::between(a, b, t);
            if j == 0 { p } else { q }
        };
        let mut known: Vec<(f64, bool)> = Vec::new();
        let mut aside = Vec2::ZERO;
        for _ in 0..4 {
            let [mut lo, mut hi] = ends.map(Station::t);
            for _ in 0..halves as u32 {
                let m = 0.5 * (lo + hi);
                let off = match known.iter().find(|k| k.0 == m) {
                    Some(k) => k.1,
                    None => self.point_side(j, between(m) + aside)? == UvSide::Outside,
                };
                if off {
                    hi = m;
                } else {
                    lo = m;
                }
            }
            let solve = |t: f64, budget: &mut Budget| match ends.iter().find(|e| e.t() == t) {
                Some(&&end) => Ok(end),
                None => self.station_at(a, b, t, budget),
            };
            let first = solve(lo, budget)?;
            if self.point_side(j, uv(&first))? == UvSide::Outside {
                known.push((lo, true));
                aside = uv(&first) - between(lo);
                continue;
            }
            let second = solve(hi, budget)?;
            if self.point_side(j, uv(&second))? == UvSide::Outside {
                // a rail much slower here than over the span was within the tolerance sooner
                let slow = match (first.feet().get(j), second.feet().get(j)) {
                    (Some(&p), Some(&q)) => (q - p).length() <= 0.6 * self.tol,
                    _ => true,
                };
                return Ok((!slow).then_some([first, second]));
            }
            known.push((hi, false));
            aside = uv(&second) - between(hi);
        }
        Ok(None)
    }
}

/// Whether `(n_0 x n_1) . tan` is certified clear of zero over the enclosures given: the
/// supports' normals at the feet and the spine's tangent keep the section's wedge turned
/// one way (`Tracer::in_wedge`).
fn wedge_kept(n0: Vec3<Ivl>, n1: Vec3<Ivl>, tan: Vec3<Ivl>) -> bool {
    crate::wedge::wedge_sign(n0, n1, tan).is_some()
}

/// `at` moved by whole periods of `domain` to the turn nearest `to`; a direction without a
/// period is left as it is. An inversion answers in the domain's own window, so the foot of
/// a vertex on the surface's seam can come back a whole period from the knot beside it.
fn same_turn(
    at: Point2,
    to: Point2,
    domain: UvDomain,
    unrolled: Option<(ParamAxis, f64)>,
) -> Point2 {
    let period = |d: ParamDomain, axis: ParamAxis| {
        d.period()
            .or_else(|| unrolled.filter(|u| u.0 == axis).map(|u| u.1))
    };
    let near = |x: f64, to: f64, p: Option<f64>| match p {
        Some(p) => x + p * ((to - x) / p).round(),
        None => x,
    };
    Point2::new(
        near(at.x, to.x, period(domain.u, ParamAxis::U)),
        near(at.y, to.y, period(domain.v, ParamAxis::V)),
    )
}

/// Rows PF1718 and PF5347: whether a sampled trace joins the near piece's ball to the far
/// piece's at a support's knot line, their centres `centres`, their feet `line_feet` on the
/// line's support and `other_feet` on the other: the envelope between them within `tol`
/// ([`valley_gap`]) and each rail's step across the join within `tol` too.
///
/// The envelope's bound alone admits a step of the line's foot up to `sqrt(8 r tol)` (0.0156
/// mm for F21's 6.1 ball at 5e-6): the true contact jumps across a valley there, and the
/// strip between the two arcs lies within the chord's sag. But the rail is the face's edge,
/// and one edge curve carries that step as a corner: forward, a radius of curvature of
/// nothing (the pin's edge curve test 14 and trim test 13); backward, a cusp, its net
/// doubling back (surface test 5). F21 on ruling D59's F20 (row PF5347) joins at 14 of its
/// 192 joints with steps of 5.1e-6 to 2.35e-5 against 5e-6, envelopes 5e-12 to 1.3e-10:
/// Full read 15 findings and 2 undecided on its Sample body, each at one of those joints.
/// Where a step passes the tolerance the join is refused, the pin's Defect: the valley
/// station whose contact splits the edge there (row PF5338) is not built.
fn joins_within(
    centres: [Point3; 2],
    line_feet: [Point3; 2],
    other_feet: [Point3; 2],
    radius: f64,
    tol: f64,
) -> bool {
    let step = |f: [Point3; 2]| f[0].distance(f[1]);
    valley_gap(centres, line_feet, other_feet, radius) <= tol
        && step(line_feet) <= tol
        && step(other_feet) <= tol
}

/// How far a sampled trace joined at one station in a valley ([`Tracer::joint_sampled`],
/// PF1718) may stand from the rolling ball's true envelope: the larger of the two stations'
/// centres' distance, their feet's on the other support, and the sag `jump^2 / (8 r)` of
/// the ball's strip between the two arcs over their chord, where `jump` is the feet's
/// distance on the line's support.
///
/// Why that bounds the join: at the station the true ball touches the kinked support on one
/// of its two pieces, so it is one of the two stations' balls (the near piece's or the far
/// piece's). Between the station and the true change-over, the trace keeps the other ball,
/// which stands into the piece it does not touch by at most its centre's distance from the
/// true ball's (the distance to a piece is 1-Lipschitz). In a valley the two centres draw
/// together towards the change-over, where one ball touches both pieces (for two planes at
/// a turn `theta` they stand `tan(theta) |t - t*|` apart, `t*` the change-over), so the
/// distance at the station is the largest over that stretch. There the contact on the kinked
/// support jumps across the valley, as the true contact does, and the true envelope is the
/// ball's strip between the two arcs, within the sag of their chord. The same holds on the
/// other support through its feet. The far foot past the line while the near foot is short
/// of it happens only in a valley: at a ridge the far piece's foot reaches the line only after
/// the near one has (for two planes, at `t > r |sin(theta)|` against `t < 0`). There (row
/// PF5308) the join is where the near foot meets the line, and the same bound holds with the
/// pieces' roles swapped: between the two crossings the true ball pivots on the line, and the
/// far piece's ball the trace keeps stands from it by at most their distance at the join,
/// the two drawing together towards the far foot's crossing.
fn valley_gap(
    centres: [Point3; 2],
    line_feet: [Point3; 2],
    other_feet: [Point3; 2],
    radius: f64,
) -> f64 {
    let jump = line_feet[0].distance(line_feet[1]);
    centres[0]
        .distance(centres[1])
        .max(other_feet[0].distance(other_feet[1]))
        .max(jump * jump / (8.0 * radius.abs()))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// The room of an edge with nothing recorded on a body of the default resolution.
    const ROOM: Room = Room {
        zone: 1e-5,
        spare: 1e-5,
    };

    /// A multi-span curve of very unequal speed (1 at its start, 16000 at 2), `(t, 0)` up to its
    /// knot at `t = 1`, where it bends on with no turn.
    fn far_flung(weights: Option<Vec<f64>>) -> scx_nurbs::NurbsCurve<3> {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [1.5, 0.0, 0.0],
            [8000.0, 0.0, 0.0],
            [8000.0, 8000.0, 0.0],
        ];
        let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
        scx_nurbs::NurbsCurve::new(knots, points, weights).unwrap()
    }

    /// [`far_flung`] polynomial and rational, each forward and reversed, with the parameter
    /// interval of an edge that starts (reversed, ends) `5e-8` before the knot at 1.
    fn flung_edges() -> Vec<(String, Curve, [f64; 2])> {
        let near = 1.0 - 5e-8;
        let mut out = Vec::new();
        for (what, weights) in [
            ("plain", None),
            ("rational", Some(vec![1.0, 1.5, 0.75, 1.25, 2.0])),
        ] {
            let n = far_flung(weights);
            let back = Curve::Nurbs(Arc::new(n.reversed()));
            out.push((what.into(), Curve::Nurbs(Arc::new(n)), [near, 3.0]));
            out.push((format!("{what} reversed"), back, [-3.0, -near]));
        }
        out
    }

    /// The farthest `a` and `b` stand apart at one parameter of `[ta, tb]`, read across the
    /// interval and closely at both its ends.
    fn apart(a: &Curve, b: &Curve, [ta, tb]: [f64; 2]) -> f64 {
        let close = (0..=40).map(|i| 5e-9 * f64::from(i));
        (0..=400)
            .map(|i| (ta + (tb - ta) * f64::from(i) / 400.0).min(tb))
            .chain(close.clone().map(|d| ta + d))
            .chain(close.map(|d| tb - d))
            .map(|t| (a.point(t) - b.point(t)).length())
            .fold(0.0, f64::max)
    }

    /// Row `PF7288`: a link's piece keeps no knot an inner pole inside its end, and is the
    /// edge's curve at every parameter, either way round, rational or not: no span away from the
    /// end changes, however fast the curve runs there (naming the knot by the end moved the point
    /// at 2.5 by 2.5e-5).
    #[test]
    fn a_links_piece_is_its_edges_curve_with_no_knot_an_inner_pole_from_its_end() {
        for (what, curve, over) in flung_edges() {
            let Some(Curve::Nurbs(p)) = own_piece(&curve, over, ROOM) else {
                panic!("{what}: the curve as it is");
            };
            assert_eq!([p.domain().min(), p.domain().max()], over, "{what}");
            let breaks: Vec<f64> = p
                .knot_vector()
                .breakpoints()
                .map(|(k, _)| k.abs())
                .collect();
            assert_eq!(breaks.len(), 3, "{what}: {breaks:?}");
            assert!(!breaks.contains(&1.0), "{what}: {breaks:?}");
            let off = apart(&curve, &Curve::Nurbs(p), over);
            assert!(off <= 5e-11, "{what}: {off}");
        }
        // a knot further in, and an edge that is its whole curve: read as they are
        let curve = Curve::Nurbs(Arc::new(far_flung(None)));
        assert!(own_piece(&curve, [1.0 - 1e-3, 3.0], ROOM).is_none());
        assert!(own_piece(&curve, [0.0, 3.0], ROOM).is_none());
    }

    /// Row `PF7288`: a corner an inner pole inside the end is not run past: the side before it
    /// run on is another curve, `7e-8` off at the end, so the edge's own is kept. An end at the
    /// corner to rounding still ends the piece there (row `PF2841`).
    #[test]
    fn a_corner_an_inner_pole_from_a_links_end_is_kept() {
        let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
        let n = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let curve = Curve::Nurbs(Arc::new(n));
        assert!(own_piece(&curve, [0.0, 1.0 + 5e-8], ROOM).is_none());
        let Some(Curve::Nurbs(p)) = own_piece(&curve, [0.0, 1.0 + f64::EPSILON], ROOM) else {
            panic!("the curve as it is");
        };
        assert_eq!([p.domain().min(), p.domain().max()], [0.0, 1.0]);
    }

    /// Row `PF7288` (t2 1227L): a corner `h` before a link's end, its far side run back past it
    /// `32 h` off in `z`. With `x` at `2^31` the rounding of `x` is more than that for either `h`,
    /// but `y` and `z` are no worse read for it: the two are not one curve. With all three
    /// coordinates that far out rounding does hide it, but it leaves the zone no room, and the turn
    /// at the knot is a quarter. The knot stays every way, forward and reversed.
    #[test]
    fn a_corner_is_kept_however_far_out_its_curve_lies() {
        use scx_nurbs::deviation::{distance, rounding_apart};
        let far = f64::from(1_u32 << 31);
        for (at, hidden) in [
            ([far, 0.0, 0.0], false),
            ([0.0; 3], false),
            ([far; 3], true),
        ] {
            for h in [21, 23].map(|k| 1.0 / f64::from(1_u32 << k)) {
                let what = format!("{at:?}, {h}");
                let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
                let points = [
                    (-1.0, 0.0),
                    (-0.5, 0.0),
                    (0.0, 0.0),
                    (0.0, 16.0),
                    (0.0, 32.0),
                ]
                .map(|(y, z)| [at[0], at[1] + y, at[2] + z])
                .to_vec();
                let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
                let n = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
                let near = 1.0 - h;
                assert_eq!(n.pole_free_cut(near, 1e-5, false), Ok(1.0), "{what}");
                let over = Extent1d::new(near, 2.0).unwrap();
                let whole = n.trimmed(over).unwrap();
                let run_on = n
                    .trimmed(Extent1d::new(1.0, 2.0).unwrap())
                    .and_then(|p| p.lengthened(over))
                    .unwrap();
                let turns = !crate::chain::one_direction(
                    (&n, 1.0, Approach::Above),
                    (&n, 1.0, Approach::Below),
                );
                assert!(turns, "{what}");
                let same = rounding_apart(&whole, &run_on).unwrap();
                assert_eq!(same.is_some(), hidden, "{what}");
                let off = distance(&whole, &run_on).unwrap();
                assert_eq!(off > ROOM.spare, h > 2e-7, "{what}: {off}");
                let back = Curve::Nurbs(Arc::new(n.reversed()));
                let curve = Curve::Nurbs(Arc::new(n));
                assert!(own_piece(&curve, [near, 2.0], ROOM).is_none(), "{what}");
                assert!(own_piece(&back, [-2.0, -near], ROOM).is_none(), "{what}");
            }
        }
    }

    /// Row `PF7288` (t2 1232S): a curve slow at the edge's end, where it runs 45 degrees off
    /// the polynomial past the knot: the two agree in place to the rounding of `y` and run in one
    /// direction at the knot, but no agreement in place says how the curve runs where it all but
    /// stops. The knot stays, forward and reversed.
    #[test]
    fn a_turn_at_a_slow_end_is_kept_however_well_the_places_agree() {
        let pow = |k: i32| fmath::powi(2.0, k);
        let (h, a, b, y, d) = (pow(-26), pow(-21), pow(-58), pow(-10), pow(-59));
        let knots = [-1.0, -1.0, -1.0, 1.0, 1.0, 9.0, 9.0, 9.0].map(|k| h * k);
        let points = vec![
            [a - b, y + 4.0 * d, 0.0],
            [-a, y, 0.0],
            [a + b, y, 0.0],
            [9.0 * a + 5.0 * b, y, 0.0],
            [81.0 * a + 9.0 * b, y, 0.0],
        ];
        let knots = scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap();
        let n = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let back = n.reversed();
        for (n, over, k, end) in [(n, [0.0, 9.0 * h], h, 0), (back, [-9.0 * h, 0.0], -h, 1)] {
            assert_eq!(n.pole_free_cut(0.0, ROOM.zone, false), Ok(k), "{k}");
            let whole = Extent1d::new(over[0], over[1]).unwrap();
            let past = if end == 0 {
                Extent1d::new(k, over[1])
            } else {
                Extent1d::new(over[0], k)
            };
            let run_on = n
                .trimmed(past.unwrap())
                .and_then(|p| p.lengthened(whole))
                .unwrap();
            // everything but the end's direction lets the knot go
            assert!(same_to_rounding(
                &n.trimmed(whole).unwrap(),
                &run_on,
                ROOM.spare
            ));
            let along = crate::chain::one_direction;
            assert!(along((&n, k, Approach::Below), (&n, k, Approach::Above)));
            let side = [Approach::Above, Approach::Below][end];
            assert!(!along((&n, 0.0, side), (&run_on, 0.0, side)));
            assert!(
                own_piece(&Curve::Nurbs(Arc::new(n)), over, ROOM).is_none(),
                "{k}"
            );
        }
    }

    /// Row `PF7288` (t2 1232S): dropping the knot by one end lengthens the piece's one span, which
    /// moves the points at its other end too. That end is slow: `(8, 1)` units of `2^-62` a half of
    /// the span, `y` at `2^-10`, where a unit is its last place. Lengthened by `2^-24` the `x` of that
    /// leg grows and its `y` cannot, a turn of 7e-9, so the knot stays though the end beside it and
    /// both places agree. With no slope in `y` nothing turns and it goes. On a curve of ordinary
    /// speed both knots go, one beside each end.
    #[test]
    fn a_piece_of_one_span_runs_as_its_curve_does_at_both_ends() {
        let pow = |k: i32| fmath::powi(2.0, k);
        let (a, b, h) = (pow(-3), pow(-58), pow(-24));
        for (slope, goes) in [(0.0, true), (pow(-62), false)] {
            // `(a t^2 + b t, 2^-10 + 2 slope t)` over `[0, 1]` and on over `[1, 2]`
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
            let points = [
                (0.0, 0.0),
                (0.5 * b, 1.0),
                (a + b, 2.0),
                (2.0 * a + 1.5 * b, 3.0),
                (4.0 * a + 2.0 * b, 4.0),
            ]
            .map(|(x, k)| [x, pow(-10) + k * slope, 0.0])
            .to_vec();
            let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
            let n = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            let whole = Extent1d::new(0.0, 1.0 + h).unwrap();
            let run_on = n
                .trimmed(Extent1d::new(0.0, 1.0).unwrap())
                .and_then(|p| p.lengthened(whole))
                .unwrap();
            assert!(same_to_rounding(
                &n.trimmed(whole).unwrap(),
                &run_on,
                ROOM.spare
            ));
            let along = |t, side| crate::chain::one_direction((&n, t, side), (&run_on, t, side));
            assert!(along(1.0 + h, Approach::Below), "{slope}");
            assert_eq!(along(0.0, Approach::Above), goes, "{slope}");
            let back = n.reversed();
            for (n, over) in [(n, [0.0, 1.0 + h]), (back, [-1.0 - h, 0.0])] {
                let piece = own_piece(&Curve::Nurbs(Arc::new(n)), over, ROOM);
                assert_eq!(piece.is_some(), goes, "{slope}, {over:?}");
            }
        }
        // a cubic with a knot beside each end, one polynomial throughout
        let one = scx_nurbs::KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let points = vec![
            [0.0, 5.0, 0.0],
            [1.0, 6.0, 0.0],
            [2.0, 6.0, 1.0],
            [3.0, 5.0, 2.0],
        ];
        let one = scx_nurbs::NurbsCurve::new(one, points, None).unwrap();
        let wide = Extent1d::new(-1.0, 2.0).unwrap();
        let n = one.extended(wide).unwrap();
        let curve = Curve::Nurbs(Arc::new(n));
        let over = [-1e-9, 1.0 + 1e-9];
        let Some(Curve::Nurbs(p)) = own_piece(&curve, over, ROOM) else {
            panic!("the curve as it is");
        };
        assert_eq!(p.knot_vector().span_count(), 1);
        assert!(apart(&curve, &Curve::Nurbs(p), over) <= 1e-14);
    }

    /// Row `PF7288`: an edge whose record leaves less than the piece is proved within keeps its
    /// knot, one that leaves nothing too.
    #[test]
    fn an_edge_with_no_room_left_keeps_its_knot() {
        for (what, curve, over) in flung_edges() {
            for spare in [1e-12, 0.0, -1e-5] {
                let room = Room { spare, ..ROOM };
                assert!(own_piece(&curve, over, room).is_none(), "{what}, {spare}");
            }
        }
    }

    /// A curve and the parameter interval an edge runs over on it.
    type Over = (Curve, [f64; 2]);

    /// A wire of two edges, `a` and `b`, which share the vertex where their ends meet (`a`'s end
    /// `end`): the body, `a`'s edge, the vertex and `b`'s edge.
    fn two_links(a: &Over, end: usize, b: &Over) -> (Brep, EdgeId, VertexId, EdgeId) {
        use scx_brep::{Draft, EdgeGeom, EdgeShape, RegionId, ShellRecord, VertexRecord};
        let mut draft = Draft::new();
        let mut vertex = |p| draft.add_vertex(VertexRecord::new(p)).unwrap();
        let joint = a.0.point(a.1[end]);
        let v = vertex(joint);
        let far = vertex(a.0.point(a.1[1 - end]));
        let [b0, b1] = b.1.map(|t| b.0.point(t));
        let first = (b0 - joint).length() < (b1 - joint).length();
        let past = vertex(if first { b1 } else { b0 });
        let mut edge = |(curve, [lo, hi]): &Over, ends| {
            let interval = Extent1d::new(*lo, *hi).unwrap();
            let curve = curve.clone();
            let shape = EdgeShape::Curve { curve, interval };
            draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let e = edge(a, if end == 1 { [far, v] } else { [v, far] });
        let next = edge(b, if first { [v, past] } else { [past, v] });
        let mut shell = ShellRecord::new(RegionId::OUTSIDE);
        shell.wires.extend([e, next]);
        draft.add_shell(shell).unwrap();
        let (body, _) = draft
            .finish(&scx_brep::Document::default())
            .map_err(|u| u.cause)
            .unwrap();
        (body, e, v, next)
    }

    /// The straight edge that comes in to `curve`'s end `end` (at `t`) along its direction there,
    /// 5 long, ending at the joint.
    fn straight_into(curve: &Curve, t: f64, end: usize) -> Over {
        let (side, along) = if end == 0 {
            (Approach::Above, 1.0)
        } else {
            (Approach::Below, -1.0)
        };
        let jet = curve.jet::<1>(t, side);
        let dir = jet.d[0].normalized().unwrap() * along;
        let line = scx_curve::Line::new(jet.point, dir).unwrap();
        (Curve::Line(line), [-5.0, 0.0])
    }

    /// Row `PF7288`: [`join_link`] runs a straight link on along each of [`flung_edges`], from
    /// the end beside the knot and from the far one: the next link's piece is its edge's curve at
    /// every parameter, and the joined spine keeps no break beside the knot.
    #[test]
    fn a_spine_run_on_along_a_link_reads_the_links_own_points() {
        for (what, curve, over) in flung_edges() {
            for end in [0, 1] {
                let what = format!("{what}, from its end {end}");
                let line = straight_into(&curve, over[end], end);
                let (body, e, v, next) = two_links(&line, 1, &(curve.clone(), over));
                let own = Spine::from(line.0);
                let (joined, far_t) = join_link(&body, e, &own, 0.0, v, true, next, None, 0.5)
                    .unwrap()
                    .unwrap_or_else(|| panic!("{what}: not joined"));
                let piece = joined.after().last().unwrap();
                let off = apart(&curve, &piece.curve, over);
                assert!(off <= 5e-11, "{what}: {off}");
                let breaks = joined.breaks(-1.0, far_t);
                assert_eq!(breaks.len(), 2, "{what}: {breaks:?}");
            }
        }
    }

    /// Row `PF7288` (t2 1225U): a spline of two spans `2^-20` long about the knot `2^30`, so the
    /// knot is four units in the last place from each end, and the same moved to the knot 0: by its
    /// parameters the last span is nothing, but it is 4 mm long and bows 0.375 in y, which the span
    /// before it run on does not. Its point and tangent at the end are the run-on's. The bend stays
    /// in the edge's own piece and in the joined spine, forward and reversed, the edge the link the
    /// spine starts on or the next.
    #[test]
    fn a_bend_a_few_roundings_of_the_parameter_long_stays_in_the_spine() {
        let h = 1.0 / f64::from(1_u32 << 20);
        for k in [f64::from(1_u32 << 30), 0.0] {
            let knots = [vec![k - h; 5], vec![k; 3], vec![k + h; 5]].concat();
            let points = [-4.0, -3.0, -2.0, -1.0, 1.0, 2.0, 3.0, 4.0]
                .map(|x| [x, if x == 2.0 { 1.0 } else { 0.0 }, 0.0])
                .to_vec();
            let knots = scx_nurbs::KnotVector::new(4, knots).unwrap();
            let n = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            // the last span lost, and the first run on in its place: 0.375 off, and no such piece
            let whole = Extent1d::new(k - h, k + h).unwrap();
            let run_on = n
                .trimmed(Extent1d::new(k - h, k).unwrap())
                .and_then(|p| p.lengthened(whole))
                .unwrap();
            assert!(!same_to_rounding(&n, &run_on, ROOM.spare), "{k}");
            let back = n.reversed();
            // the bend's middle, and the end beside it
            for (n, k, end) in [(n, k, 1), (back, -k, 0)] {
                let what = format!("knot {k}");
                let over = [k - h, k + h];
                let mid = if end == 1 { k + 0.5 * h } else { k - 0.5 * h };
                let curve = Curve::Nurbs(Arc::new(n));
                assert!((curve.point(mid).y - 0.375).abs() < 1e-12, "{what}");
                assert!(own_piece(&curve, over, ROOM).is_none(), "{what}");
                let line = straight_into(&curve, over[end], end);
                let bent = (curve.clone(), over);
                // the spine starts on the bent edge
                let (body, e, v, next) = two_links(&bent, end, &line);
                let own = Spine::from(curve.clone());
                let (joined, _) =
                    join_link(&body, e, &own, over[end], v, end == 1, next, None, 0.5)
                        .unwrap()
                        .unwrap_or_else(|| panic!("{what}: not joined"));
                assert!((joined.point(mid).y - 0.375).abs() < 1e-12, "{what}");
                assert!(joined.breaks(k - h, k + h).contains(&k), "{what}");
                // the spine runs on along it
                let (body, e, v, next) = two_links(&line, 1, &bent);
                let own = Spine::from(line.0);
                let (joined, _) = join_link(&body, e, &own, 0.0, v, true, next, None, 0.5)
                    .unwrap()
                    .unwrap_or_else(|| panic!("{what}: not joined"));
                let piece = joined.after().last().unwrap();
                assert!((piece.curve.point(mid).y - 0.375).abs() < 1e-9, "{what}");
            }
        }
    }

    /// Row `PF7258`: a double knot three units in the last place inside an edge's end (a leaning
    /// wall's round under a bowed cap) is dropped as one an inner pole off is, either way round.
    #[test]
    fn a_knot_a_few_roundings_inside_an_edges_end_is_no_break_of_its_piece() {
        let (k, t) = (0.592_862_003_667_676_2, 0.592_862_003_667_676_9);
        let knots = vec![0.0, 0.0, 0.0, 0.0, k, k, 1.0, 1.0, 1.0, 1.0];
        let points = (0..6)
            .map(|i| [f64::from(i), 5.0, 0.1 * f64::from(i * i)])
            .collect();
        let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
        let n = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let back = n.reversed();
        for (n, over) in [(n, [0.0, t]), (back, [-t, 0.0])] {
            let curve = Curve::Nurbs(Arc::new(n));
            let Some(Curve::Nurbs(p)) = own_piece(&curve, over, ROOM) else {
                panic!("{over:?}: the curve as it is");
            };
            let breaks: Vec<f64> = p.knot_vector().breakpoints().map(|(k, _)| k).collect();
            assert_eq!(breaks, over);
            assert!(apart(&curve, &Curve::Nurbs(p), over) <= 1e-13, "{over:?}");
        }
    }

    /// Row `PF6641`: a chamfer held from the `x` axis, between a wall below it and a level face its
    /// foot rolled onto at `y = 3` off a sheet that falls away and rises again: its chord, from 1
    /// below the edge to `y = 4` on the level face, stands at -0.75 over `y = 1`, where the sheet is
    /// at -1.78. The face named is the sheet's, not the one the foot is on, and none where the sheet's
    /// is not known; a stop, and a budget spent while the seam is inverted on the sheet, come out as
    /// themselves.
    #[test]
    fn a_chord_not_clear_before_the_seam_names_the_face_rolled_off() {
        use scx_curve::{Line, Line2};
        use scx_num::vector2d::Vec2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        use scx_surface::Plane;
        use scx_surface::blend::RolledOff;

        let x = Vec3::new(1.0, 0.0, 0.0);
        let plane = |n| {
            let f = Frame::new(Point3::ORIGIN, n, x).unwrap();
            Arc::new(Surface::Plane(Plane::new(f)))
        };
        let line = |y| Curve::Line(Line::new(Point3::new(0.0, y, 0.0), x).unwrap());
        let rail = || Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
        let mut net = Vec::new();
        for x in [-5.0, 5.0] {
            net.extend([[x, 0.0, 0.0], [x, 1.0, -4.0], [x, 2.0, 0.0], [x, 3.0, 0.0]]);
        }
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let sheet = NurbsSurface::new(u, v, Net::new(2, 4, net).unwrap(), None).unwrap();
        let lead = RolledOff {
            surface: Arc::new(Surface::Nurbs(Arc::new(sheet))),
            seam: line(3.0),
            span: [-5.0, 5.0],
            fin: scx_num::frame::Sense::Reversed,
            seed: Point2::new(0.5, 0.9),
            on: [None; 2],
            vertex: None,
            before: None,
        };
        let level = plane(Vec3::new(0.0, 0.0, 1.0));
        let wall = plane(Vec3::new(0.0, 1.0, 0.0));
        let blend = Blend::new(
            [
                Support::new(level, Side::Front, rail()).led_by(lead),
                Support::new(wall, Side::Front, rail()),
            ],
            line(0.0),
            DefSize::Chords([Length::from_mm(4.0), Length::from_mm(1.0)]),
            Section::Chord,
        )
        .unwrap();
        let edge = EdgeId::from_raw(7);
        let [on, down, off] = [1, 2, 3].map(FaceId::from_raw);
        let at = |rolled, budget: &mut Budget, stop: &Stop| {
            let uv = [Point2::new(0.3, 4.0), Point2::new(0.3, 1.0)];
            chord_clear_at(
                &blend,
                edge,
                ([on, down], rolled),
                (0.3, uv),
                1e-6,
                budget,
                stop,
            )
        };
        let named = |face| {
            Err(TraceError::ChordCrosses {
                edge,
                face,
                t: 0.3,
                fits: None,
            })
        };
        let free = Stop::new();
        let mut all = Budget::unlimited();
        assert_eq!(at([Some(off), None], &mut all, &free), named(Some(off)));
        assert_eq!(at([None; 2], &mut all, &free), named(None));
        let spent = at([Some(off), None], &mut Budget::new(1), &free);
        assert_eq!(spent, Err(TraceError::Exhausted(Exhausted { limit: 1 })));
        let set = Stop::new();
        set.set();
        let stopped = at([Some(off), None], &mut all, &set);
        assert_eq!(stopped, Err(TraceError::Stopped));
    }

    /// Row `PF1992`: a held chamfer's spine run on past its edge's end is on both walls as far as it
    /// was followed and refused past that. A torus (radii 35 and 10) cut by a flat 5 degrees off
    /// its tube's section, down to a height of 6.15: the rim ends there, and is followed on round
    /// the tube for the reach asked, no less than its own chords (17.7). A chamfer of 1.41 on it and
    /// on its mirror met 22.7 past that end, where the reach was 7: the last cubic has left the
    /// walls by then, and followed for 30 the curve stands on both.
    #[test]
    #[allow(clippy::indexing_slicing)]
    fn a_spine_past_its_edge_is_refused_where_it_was_not_followed() {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::PlainCx;
        use scx_num::frame::Frame;

        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let about = Frame::new(Point3::new(0.0, -35.0, 0.0), Vec3::Z, -Vec3::Y).unwrap();
        let host = scx_make::torus(&about, mm(35.0), mm(10.0), &mut PlainCx::new().cx(&doc));
        let (sn, cs) = fmath::sin_cos(5.0_f64.to_radians());
        let up = Vec3::new(-sn, 0.0, cs);
        let at = Frame::new(Point3::new(0.0, -15.0, 6.15), up, Vec3::new(cs, 0.0, sn)).unwrap();
        let size = [mm(40.0), mm(30.0), mm(40.0)];
        let cut = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc));
        let body = boolean(
            &host.unwrap().body,
            &cut.unwrap().body,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // the rim on the flat through (0, 0, 6.15) along its tilted `up`
        let flat = |s: &Surface| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().cross(Vec3::new(cs, 0.0, sn)).length() < 1e-9);
        let of = |e: &scx_brep::Edge| -> Vec<FaceId> { e.fins().map(|f| f.face).collect() };
        let surface = |f: FaceId| body.face(f).unwrap().surface().clone();
        let edge = body
            .edges()
            .find(|e| {
                let s: Vec<Surface> = of(e).into_iter().map(surface).collect();
                s.iter().any(flat) && s.iter().any(|s| matches!(s, Surface::Torus(_)))
            })
            .unwrap();
        let faces = of(&edge);
        let (curve, [ta, tb]) = curve_of(&body, edge.id()).unwrap();
        let rail =
            Curve2::Line(scx_curve::Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
        let supports = [faces[0], faces[1]]
            .map(|f| Support::new(Arc::new(surface(f)), Side::Front, rail.clone()));
        let stop = Stop::new();
        let run = |far: f64, past: f64| {
            let budget = &mut Budget::unlimited();
            let spine = met_past(
                &body,
                edge.id(),
                Spine::from(curve.clone()),
                &supports,
                [faces[0], faces[1]],
                [ta, tb],
                [false, true],
                [far; 2],
                1e-5,
                budget,
                &stop,
            )
            .unwrap();
            let size = scx_surface::blend::Size::Chords([mm(1.41), mm(1.41)]);
            let t = tb + past / spine.jet::<1>(tb, Approach::Below).d[0].length();
            let blend = Blend::new(supports.clone(), spine, size, Section::Chord).unwrap();
            let near = supports.each_ref().map(|s| {
                let q = blend.spine().point(t);
                s.surface()
                    .invert(q, None, None, budget, &stop)
                    .unwrap()
                    .foot()
                    .at
            });
            spine_on_walls(edge.id(), &blend, t, near, 1e-5, budget, &stop)
        };
        assert_eq!(run(30.0, 22.0), Ok(()));
        let short = run(7.0, 22.0);
        assert!(
            matches!(short, Err(TraceError::SpineOffWall { off, .. }) if off > 1e-4),
            "{short:?}"
        );
    }

    /// Row `PF6216`: a chamfer held from an edge between a round (r 10 about `x`) and a plane, its
    /// spine running on past the edge's end off both. Where the spine is off a face the section
    /// starts beside it, where the foot's distance says. A trace that goes on from such a run's end
    /// proves the stretch behind it from that run's spans, and has the starts the march proved. The
    /// spans of a run of twice the size would give other starts: they are refused, as they do not
    /// end at the feet the trace goes on from, and so are the run's own cut short of them.
    #[test]
    #[allow(clippy::indexing_slicing)]
    fn the_wedge_behind_a_trace_is_read_from_its_own_runs_feet() {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::PlainCx;
        use scx_num::frame::Frame;
        use scx_nurbs::{KnotVector, NurbsCurve};

        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let along = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let rod = scx_make::cylinder(&along, mm(10.0), mm(10.0), &mut PlainCx::new().cx(&doc));
        let low = Frame::new(Point3::new(-5.0, -30.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let size = [mm(30.0), mm(30.0), mm(40.0)];
        let half = scx_make::block(&low, size, &mut PlainCx::new().cx(&doc));
        let body = boolean(
            &rod.unwrap().body,
            &half.unwrap().body,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // the edge along x at the top of the flat `y = 0`
        let top = |p: Point3| p.y.abs() < 1e-6 && (p.z - 10.0).abs() < 1e-6;
        let edge = body
            .edges()
            .find(|e| top(e.start().point()) && top(e.end().point()))
            .unwrap();
        let (curve, [ta, tb]) = curve_of(&body, edge.id()).unwrap();
        // on as far again past its end, rising off the round and leaning off the flat
        let tc = tb + (tb - ta);
        let at =
            |t: f64| curve.point(ta) + (curve.point(tb) - curve.point(ta)) * ((t - ta) / (tb - ta));
        let knots = KnotVector::new(2, vec![ta, ta, ta, tb, tc, tc, tc]).unwrap();
        let points = [
            at(ta),
            at(0.5 * (ta + tb)),
            at(0.5 * (tb + tc)),
            at(tc) + Vec3::new(0.0, -2.0, 2.0),
        ];
        let points = points.map(|p| [p.x, p.y, p.z]).to_vec();
        let spine = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let faces: Vec<_> = edge.uses().map(scx_brep::Use::face).collect();
        let [f0, f1] = [&faces[0], &faces[1]];
        let (tm, limit) = (0.5 * (ta + tb), tb + 0.4 * (tb - ta));
        let stop = Stop::new();
        let tracer = |d: f64| {
            let support = |f: &scx_brep::Face<'_>| {
                let rail = placeholder(Point2::new(0.0, 0.0)).unwrap();
                Support::new(Arc::new(f.surface().clone()), Side::Front, rail)
            };
            Tracer {
                inward: [Vec2::default(); 2],
                sides: Sides::default(),
                body: &body,
                edge: edge.id(),
                faces: [f0.id(), f1.id()],
                blend: Blend::new(
                    [support(f0), support(f1)],
                    spine.clone(),
                    DefSize::Chords([mm(d); 2]),
                    Section::Chord,
                )
                .unwrap(),
                edge_t: [ta, tb],
                tol: 1e-6,
                scale: d,
                entry: None,
                vanish: [None, None],
                zeros: [None, None],
                runs_out: [false; 2],
                extension: [scx_surface::blend::SURFACE_EXTENSION; 2],
                proved: [None, None],
                settles: false,
                past: [true, true],
                unrolled: [None, None],
                swapped: [None, None],
                ruled: [false; 2],
                continued: [false; 2],
                sampled: None,
                exits: None,
                exit_past_end: None,
                to_crossing: [0.0; 2],
                fold: None,
                rim: None,
                on_meeting: false,
                proofs: Proofs::Sample,
                grown: None,
                flat_past: [[None; 2]; 2],
                planned: None,
                far_edge: [None; 2],
                free_end: false,
                creased: None,
            }
        };
        // each foot about its distance along its own face, square to the edge
        let run = |d: f64| {
            let t = tracer(d);
            let seeds = [f0, f1].map(|f| {
                let c = at(tm);
                let foot = match f.surface() {
                    Surface::Plane(_) => c - Vec3::Z * d,
                    _ => Point3::new(
                        c.x,
                        10.0 * fmath::sin(d / 10.0),
                        10.0 * fmath::cos(d / 10.0),
                    ),
                };
                let inv = f
                    .surface()
                    .invert(foot, None, None, &mut Budget::unlimited(), &stop);
                inv.unwrap().foot().at
            });
            let first = t.blend.station_from(tm, seeds).unwrap();
            let k0 = t.rail_knot(&first, Approach::Above).unwrap();
            let budget = &mut Budget::unlimited();
            let leg = t
                .march(&k0, 1.0, limit, None, false, budget, &stop)
                .unwrap();
            assert_eq!(leg.reached, limit);
            (t, leg.spans)
        };
        let proved = |t: &Tracer<'_>| {
            let past = t.sides.past.lock().unwrap();
            past[1]
                .as_ref()
                .and_then(crate::wedge::PastEnd::proved_out_to)
        };
        let (marched, own) = run(2.0);
        let (_, other) = run(4.0);
        let (to, starts) = proved(&marched).unwrap();
        assert_eq!(to, limit);
        // the trace that goes on from the end of the first run
        let on = || {
            let t = tracer(2.0);
            let seeds = own.last().unwrap().controls().map(|[.., z]| z);
            let k0 = t.rail_knot(
                &t.blend.station_from(limit, seeds).unwrap(),
                Approach::Above,
            );
            (t, k0.unwrap())
        };
        let budget = &mut Budget::unlimited();
        let meet = |a: [[Ivl; 2]; 2], b: [[Ivl; 2]; 2]| {
            let mut pairs = a.as_flattened().iter().zip(b.as_flattened());
            pairs.all(|(a, b)| a.lo <= b.hi && b.lo <= a.hi)
        };
        let (t, k0) = on();
        t.held_before(&own, &k0, 1.0, budget).unwrap();
        let (to, again) = proved(&t).unwrap();
        assert_eq!(to, limit);
        assert!(meet(again, starts), "{again:?} {starts:?}");
        // the other run's feet, read as this one's, start the sections elsewhere
        let (t, k0) = on();
        for span in &other {
            t.held_past_ends(span, span.t(), budget).unwrap();
        }
        let (to, wrong) = proved(&t).unwrap();
        assert_eq!(to, limit);
        assert!(!meet(wrong, starts), "{wrong:?} {starts:?}");
        // so they are refused, and nothing is proved from them
        let (t, k0_again) = on();
        assert_eq!(k0.t(), k0_again.t());
        let refused = |got| matches!(got, Err(TraceError::LeavesWedge { turns: false, .. }));
        assert!(refused(t.held_before(&other, &k0, 1.0, budget)));
        assert!(proved(&t).is_none());
        let short = &own[..own.len() - 1];
        assert!(short.last().unwrap().t()[1] > tb);
        assert!(refused(t.held_before(short, &k0, 1.0, budget)));
    }

    /// Row `PF6216` (t2 1222aU): past an end the sections start on one face as far as they are
    /// followed, the first lead that holds as the station reads it. A lead from the other end does
    /// not hold there; one that begins farther out is declined past its joint, not before; one
    /// listed after another is never read where the other holds, and one listed before it takes
    /// over where it begins; one that ends inside is declined past there. Either way along the
    /// spine.
    #[test]
    fn past_an_end_one_lead_holds_throughout_or_none_is_read() {
        use scx_curve::Line;
        use scx_num::frame::Frame;
        use scx_surface::Plane;
        use scx_surface::blend::RolledOff;

        let lead = |seed: f64, past: Option<(f64, bool)>| RolledOff {
            surface: Arc::new(Surface::Plane(Plane::new(
                Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            ))),
            seam: Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
            span: [-1.0, 1.0],
            fin: scx_num::frame::Sense::Forward,
            seed: Point2::new(seed, 0.0),
            on: match past {
                None => [None; 2],
                Some((t, true)) => [Some(t), None],
                Some((t, false)) => [None, Some(t)],
            },
            vertex: None,
            before: None,
        };
        // along the spine, and the mirror of it about 0
        for (dir, up) in [(1.0, true), (-1.0, false)] {
            let read = |leads: &[RolledOff], to: f64| {
                one_lead(leads, dir * 2.0, dir * to).map(|l| l.map(|l| l.seed.x))
            };
            let past = |seed: f64, t: f64| lead(seed, Some((dir * t, up)));
            let until = |seed: f64, t: f64| lead(seed, Some((dir * t, !up)));
            assert_eq!(read(&[], 9.0), Ok(None));
            assert_eq!(read(&[past(1.0, 2.0)], 9.0), Ok(Some(1.0)));
            // the other end's
            let both = [until(5.0, 0.0), past(1.0, 2.0)];
            assert_eq!(read(&both, 9.0), Ok(Some(1.0)));
            assert_eq!(read(&[until(5.0, 0.0)], 9.0), Ok(None));
            // begins inside
            assert_eq!(read(&[past(1.0, 4.0)], 3.0), Ok(None));
            assert_eq!(read(&[past(1.0, 4.0)], 4.0), Ok(None));
            assert_eq!(read(&[past(1.0, 4.0)], 9.0), Err(Switches));
            // the first in the list is the one read
            let later = [past(1.0, 2.0), past(3.0, 4.0)];
            assert_eq!(read(&later, 9.0), Ok(Some(1.0)));
            let before = [past(3.0, 4.0), past(1.0, 2.0)];
            assert_eq!(read(&before, 3.0), Ok(Some(1.0)));
            assert_eq!(read(&before, 9.0), Err(Switches));
            // ends inside
            assert_eq!(read(&[until(5.0, 4.0)], 3.0), Ok(Some(5.0)));
            assert_eq!(read(&[until(5.0, 4.0)], 9.0), Err(Switches));
            // one that holds everywhere, first or not
            let always = [lead(7.0, None), past(1.0, 2.0)];
            assert_eq!(read(&always, 9.0), Ok(Some(7.0)));
            let hidden = [past(1.0, 2.0), lead(7.0, None)];
            assert_eq!(read(&hidden, 9.0), Ok(Some(1.0)));
            // one that holds on the whole stretch but not at its end, where no number lies between
            let joint = 1.0_f64.next_up();
            let to = joint.next_up();
            assert_eq!(0.5 * (joint + to), to);
            let narrow = |leads: &[RolledOff]| {
                one_lead(leads, dir * joint, dir * to).map(|l| l.map(|l| l.seed.x))
            };
            assert_eq!(narrow(&[until(5.0, to), past(1.0, joint)]), Err(Switches));
            assert_eq!(narrow(&[past(1.0, joint), until(5.0, to)]), Ok(Some(1.0)));
        }
    }

    /// Row `PF101`: across seams, a link joined at one end only is tried a quarter in from its
    /// join, then a quarter in from its open end, then at its join; one joined at both ends at
    /// the two quarters and the two joins, as before. The plain trace keeps its joined
    /// stations only.
    #[test]
    fn an_end_link_is_started_a_quarter_in_from_its_open_end_too() {
        let v = Some(VertexId::from_raw(0));
        assert_eq!(starts([0.0, 4.0], [v, None], true), vec![1.0, 3.0, 0.0]);
        assert_eq!(starts([0.0, 4.0], [None, v], true), vec![3.0, 1.0, 4.0]);
        assert_eq!(starts([0.0, 4.0], [v, v], true), vec![1.0, 3.0, 0.0, 4.0]);
        assert_eq!(starts([0.0, 4.0], [v, None], false), vec![1.0, 0.0]);
        assert_eq!(starts([0.0, 4.0], [v, v], false), vec![1.0, 3.0, 0.0, 4.0]);
    }

    /// Row `PF6215` (t2 1221zzUI): a link's measurement cut short by a stop or a spent budget
    /// is the answer of a run started off its middle too, whatever its size's law, though the
    /// start itself reads; a middle that only does not read leaves such a run its own start.
    #[test]
    fn a_run_off_the_middle_passes_on_a_measurement_cut_short() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let ten = Length::from_mm(10.0);
        let body = scx_make::block(&Frame::WORLD, [ten; 3], &mut plain.cx(&doc))
            .unwrap()
            .body;
        let e = body.edges().next().unwrap().id();
        let (_, [ta, tb]) = curve_of(&body, e).unwrap();
        let stop = Stop::new();
        let chain = Chain::new(&body, &[e]).unwrap();
        let measured =
            |budget: &mut Budget| crate::chain::measure_chain(&body, &chain, 1.0, budget, &stop)[0];
        let whole = measured(&mut Budget::unlimited());
        let spent = measured(&mut Budget::new(0)).reading;
        assert!(matches!(spent, Err(TraceError::Exhausted(_))));
        let rims = closed::Rims::new(&body);
        let from = |reading| {
            run::<FirstStation>(
                &body,
                &rims,
                e,
                &crate::chain::Measured { reading, ..whole },
                Some(ta + 0.25 * (tb - ta)),
                false,
                [None; 2],
                [None; 2],
                &Size::Radius(Length::from_mm(1.0)),
                Section::Circle,
                5e-6,
                &[],
                false,
                false,
                [false; 2],
                [None; 2],
                [false; 2],
                [false; 2],
                [false; 2],
                [false; 2],
                [None; 2],
                None,
                [false; 2],
                None,
                None,
                &mut Budget::unlimited(),
                &stop,
            )
        };
        assert_eq!(from(whole.reading), Ok(()));
        assert_eq!(from(Err(TraceError::NotTwoFaces { edge: e })), Ok(()));
        assert_eq!(from(Err(TraceError::Stopped)), Err(TraceError::Stopped));
        assert_eq!(from(spent), spent.map(|_| ()));
    }

    /// The centre `d` from the curve `c` at `t` toward its frame's origin (inside an ellipse
    /// or circle about it: on its concave side), or away from it for `d` below 0.
    fn toward_origin(c: &Curve, t: f64, d: f64) -> Point3 {
        let p = c.point(t);
        let out = p - Point3::ORIGIN;
        p - out * (d / out.length())
    }

    /// [`toward_origin`] enclosed over the piece `[lo, hi]` (as a vector from the origin).
    fn toward_origin_over(c: &Curve, [lo, hi]: [f64; 2], d: f64) -> Vec3<Ivl> {
        let p = c.point_over(Ivl::new(lo, hi));
        let out = Vec3::new(p.x, p.y, p.z);
        out - out * (Ivl::from(d) / out.dot(out).sqrt())
    }

    /// Row `PF1718`: a sampled trace joined at one station in a valley stands from the true
    /// rolling ball by at most [`valley_gap`]. Truth: a ball of radius 2 under the plane
    /// `z = 0` against a wall kinked at `x = 0` into a valley by `theta` (`y = 0`, then the
    /// plane through the `z` axis with normal `(sin theta, cos theta, 0)`), stations on the
    /// planes `x = t`. The true ball at each `t` is the candidate that does not stand into
    /// the other piece. A station where the far foot is past the line and the near foot short
    /// of it lies in `(-r sin theta, 0)`; joined there, the trace's centres stand from the
    /// true ones by at most the gap, and by the gap's centre term at the station itself, so
    /// the bound is tight. A turn of 3.4e-6 (the drafted ellipse's knot line,
    /// pt-641ebe9be4ffa493) joins within the 5e-6 traced to; a turn of one degree refuses.
    #[test]
    fn a_valley_join_stands_from_the_true_ball_by_at_most_its_gap() {
        let r = 2.0;
        let tol = 5.0e-6;
        for (theta, joins) in [(3.4e-6_f64, true), (1.0_f64.to_radians(), false)] {
            let (sn, cs) = fmath::sin_cos(theta);
            let nf = Vec3::new(sn, cs, 0.0);
            let near = |t: f64| Point3::new(t, -r, -r);
            let far = |t: f64| Point3::new(t, (-r - t * sn) / cs, -r);
            let truth = |t: f64| {
                // the near ball is true while it stands clear of the far piece
                let c = near(t);
                if -(nf.dot(c - Point3::ORIGIN)) >= r {
                    c
                } else {
                    far(t)
                }
            };
            let change = -r * (1.0 - cs) / sn;
            // (not 0.5: there the station is the change-over itself, a turn's tan(theta / 2))
            for f in [0.1, 0.25, 0.75, 0.9] {
                let t0 = -f * r * sn;
                // the far foot is past the line, the near foot short of it
                let far_foot = far(t0) + nf * r;
                assert!(far_foot.x * cs - far_foot.y * sn > 0.0 && t0 < 0.0);
                let (cn, cf) = (near(t0), far(t0));
                let gap = valley_gap(
                    [cn, cf],
                    [Point3::new(t0, 0.0, -r), far_foot],
                    [Point3::new(t0, -r, 0.0), Point3::new(t0, cf.y, 0.0)],
                    r,
                );
                let (lo, hi) = (t0.min(change), t0.max(change));
                // the join station carries both arcs
                let mut worst = cn.distance(truth(t0)).max(cf.distance(truth(t0)));
                for i in 0..=1000 {
                    let t = lo - 0.5 * (hi - lo) + 2.0 * (hi - lo) * f64::from(i) / 1000.0;
                    let used = if t <= t0 { near(t) } else { far(t) };
                    worst = worst.max(used.distance(truth(t)));
                }
                assert!(
                    worst <= gap * (1.0 + 1.0e-9),
                    "{theta} {f}: {worst} > {gap}"
                );
                let centres = cn.distance(cf);
                assert!(
                    (worst - centres).abs() <= 1.0e-9 * centres + 1.0e-15,
                    "{theta} {f}: {worst} {centres}"
                );
                assert_eq!(gap <= tol, joins, "{theta} {f}: {gap}");
            }
        }
    }

    /// Row `PF5347`: in [`a_valley_join_stands_from_the_true_ball_by_at_most_its_gap`]'s
    /// valley (the ball under `z = 0`, the wall kinked into a valley by `theta` at `x = 0`), a
    /// station a quarter of the way into `(-r sin theta, 0)` joins the near ball to the far
    /// one with the line's foot stepping `r sin theta` along `x` (the far foot is the far
    /// centre plus `r` along the far piece's normal). For F21's 6.1 ball and a turn of 1e-5
    /// the envelope's bound is 7.6e-11, well within the 5e-6 traced to, but the rail steps
    /// 6.1e-5: one edge curve would carry that step as a corner, so the join is refused. A
    /// turn of 4e-7 steps 2.4e-6 and joins.
    #[test]
    fn a_valley_join_whose_rail_steps_past_the_tolerance_is_refused() {
        let r = 6.1;
        let tol = 5.0e-6;
        for (theta, joins) in [(4.0e-7_f64, true), (1.0e-5_f64, false)] {
            let (sn, cs) = fmath::sin_cos(theta);
            let nf = Vec3::new(sn, cs, 0.0);
            let t0 = -0.25 * r * sn;
            let (cn, cf) = (
                Point3::new(t0, -r, -r),
                Point3::new(t0, (-r - t0 * sn) / cs, -r),
            );
            let line = [Point3::new(t0, 0.0, -r), cf + nf * r];
            let other = [Point3::new(t0, -r, 0.0), Point3::new(t0, cf.y, 0.0)];
            let step = line[0].distance(line[1]);
            assert!((step - r * sn).abs() <= 1e-3 * r * sn, "{theta}: {step}");
            assert!(valley_gap([cn, cf], line, other, r) <= tol, "{theta}");
            assert_eq!(
                joins_within([cn, cf], line, other, r, tol),
                joins,
                "{theta}: {step}"
            );
        }
    }

    /// Row `PF1724`: the edge's planes may fold only where its curvature times the centre's
    /// distance passes 1 within the run: an ellipse 2 by 1 (curvature 2 at the ends of its
    /// long axis, 1/4 at its short) with the centre 1 off may; the same ellipse with the
    /// centre 1/4 off (2 x 1/4 = 1/2) may not, nor with it 5 off (1/4 x 5 > 1 everywhere: the
    /// planes turn back all along, never fold); a circle never does, whatever the distance;
    /// a run on a quarter of the ellipse about its short axis's end stays under 1 and does
    /// not.
    #[test]
    fn the_planes_may_fold_only_where_curvature_times_the_centres_distance_passes_one() {
        use scx_curve::{Circle, Ellipse};
        use scx_num::frame::{Frame, Sense};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let ellipse = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let circle =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
        let half = core::f64::consts::FRAC_PI_2;
        let tol = 1e-9;
        let mut folds = |c: &Curve, run: [f64; 2], d: f64| {
            let at =
                |piece: [f64; 2], _: f64, _: &mut Budget| Ok(Some(toward_origin_over(c, piece, d)));
            let pt = |t: f64, _: &mut Budget| Ok(Some(toward_origin(c, t, d)));
            let tm = 0.5 * (run[0] + run[1]);
            let link = (run, tm);
            planes_may_fold(
                c,
                (run, false),
                [d, d],
                link,
                pt,
                at,
                true,
                None,
                tol,
                &mut budget,
                &stop,
            )
            .unwrap()
            .0
        };
        assert!(folds(&ellipse, [0.0, half], 1.0));
        assert!(!folds(&ellipse, [0.0, half], 0.25));
        assert!(!folds(&ellipse, [0.0, half], 5.0));
        assert!(!folds(&circle, [0.0, half], 0.5));
        assert!(!folds(&circle, [0.0, half], 2.0));
        assert!(!folds(&ellipse, [half - 0.25, half + 0.25], 1.0));
    }

    /// Row `PF4073`: the planes stretch, and the centre route is taken, where the edge turns
    /// round its bend within a stretch shorter than the least piece while the centre lies
    /// outside the bend past the edge's radius of curvature (`κ (x - c) · N` reaches -1). A
    /// cubic spline about 20 long, straight along x and then along y, turning through its
    /// corner over two spans `e` long each (its control points `e` apart there), the centre 1
    /// outside the corner: with `e` 1e-4 the corner's stretch is under the run's least piece
    /// (3e-4) and the centre route is taken; with `e` 1e-2 (`κ (x - c) · N` well under -1, but
    /// over a stretch of some 0.02) the edge's own route stands. The probes are read with no
    /// pieces proved, as a run traced sampled.
    #[test]
    fn a_corner_shorter_than_the_least_piece_stretches_the_planes() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut stretches = |e: f64| {
            let end = 20.0 + 4.0 * e;
            let mut knots = vec![0.0; 4];
            knots.extend((0..5).map(|i| 10.0 + f64::from(i) * e));
            knots.extend([end; 4]);
            let points = vec![
                [-10.0, 0.0, 0.0],
                [-3.0 * e, 0.0, 0.0],
                [-2.0 * e, 0.0, 0.0],
                [-e, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, e, 0.0],
                [0.0, 2.0 * e, 0.0],
                [0.0, 3.0 * e, 0.0],
                [0.0, 10.0, 0.0],
            ];
            let knots = KnotVector::new(3, knots).unwrap();
            let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            let run = [0.0, end];
            // outside the corner: away from its inside, which lies toward -x, +y
            let out = Vec3::new(1.0, -1.0, 0.0) * (1.0 / 2.0_f64.sqrt());
            let pt = |t: f64, _: &mut Budget| Ok(Some(c.point(t) + out));
            let at = |_: [f64; 2], _: f64, _: &mut Budget| Ok(None);
            planes_may_fold(
                &c,
                (run, false),
                [1.0, 1.0],
                (run, 10.0 + 2.0 * e),
                pt,
                at,
                false,
                None,
                1e-9,
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        assert_eq!(stretches(1e-4), (true, false));
        assert_eq!(stretches(1e-2), (false, false));
    }

    /// Row `PF4333`: as `PF4073`'s corner, but turned within one span of a quadratic spline,
    /// straight on either side of it: the curvature jumps from 0 to about `1 / e` at the
    /// corner span's first knot and back at its last, so `κ far` changes sign only across
    /// those breaks, never inside a piece. The run traced sampled finds the crossings at the
    /// breaks, and with `e` 1e-4, under the least piece, the centre route is taken; with `e`
    /// 1e-2 the edge's own route stands. Before PF4333 the
    /// sampled crossings missed both knots, no probe stood in the corner, and the edge's route
    /// was kept at 1e-4 (T-4812's Fillet3 under Sample: a hairpin in the net, and the feature
    /// check ran for minutes).
    #[test]
    fn a_corner_within_one_span_shorter_than_the_least_piece_stretches_the_planes() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut stretches = |e: f64| {
            let end = 20.0 + e;
            let knots = vec![0.0, 0.0, 0.0, 10.0, 10.0 + e, end, end, end];
            let points = vec![
                [-10.0, 0.0, 0.0],
                [-e, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, e, 0.0],
                [0.0, 10.0, 0.0],
            ];
            let knots = KnotVector::new(2, knots).unwrap();
            let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            let run = [0.0, end];
            // outside the corner: away from its inside, which lies toward -x, +y
            let out = Vec3::new(1.0, -1.0, 0.0) * (1.0 / 2.0_f64.sqrt());
            let pt = |t: f64, _: &mut Budget| Ok(Some(c.point(t) + out));
            let at = |_: [f64; 2], _: f64, _: &mut Budget| Ok(None);
            planes_may_fold(
                &c,
                (run, false),
                [1.0, 1.0],
                (run, 10.0 + 0.5 * e),
                pt,
                at,
                false,
                None,
                1e-9,
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        assert_eq!(stretches(1e-4), (true, false));
        assert_eq!(stretches(1e-2), (false, false));
    }

    /// Row `PF2688`: a least piece with no station proved (`pieces_hold`'s `Unsolved`) takes
    /// the centre route only where it lies within the link. The ellipse 2 by 1 with the centre
    /// 5 off (its planes turn back all along and never fold) and no station past t 1.2: with
    /// the link the whole run the centre route is taken; with the link ending at 1 (the run
    /// on past its open end, where a run-on's branch may end as its rails leave their faces)
    /// the probes decide as where every piece is proved, and the edge's own route stands.
    #[test]
    fn an_unsolved_piece_takes_the_centre_route_only_within_the_link() {
        use scx_curve::Ellipse;
        use scx_num::frame::{Frame, Sense};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let c = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let run = [0.0, core::f64::consts::FRAC_PI_2];
        let d = 5.0;
        let mut folds = |link: [f64; 2]| {
            let at = |piece: [f64; 2], _: f64, _: &mut Budget| {
                Ok((piece[1] <= 1.2).then(|| toward_origin_over(&c, piece, d)))
            };
            let pt = |t: f64, _: &mut Budget| Ok(Some(toward_origin(&c, t, d)));
            planes_may_fold(
                &c,
                (run, false),
                [d, d],
                (link, 0.5 * (run[0] + run[1])),
                pt,
                at,
                true,
                None,
                1e-9,
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        assert_eq!(folds(run), (true, false));
        assert!(!folds([run[0], 1.0]).0);
    }

    /// Row `PF1724`: a run whose high end is held in from an end with no speed ([`moving`])
    /// has its half next to that end searched on the reversed curve, its zeros read back on
    /// the edge's own parameter: the ellipse 2 by 1 written as a NURBS quarter decides as it
    /// does read forward (a centre 1 off may fold, 1/4 off may not), and every probe it
    /// solves is within the run.
    #[test]
    fn a_run_read_from_its_high_end_decides_as_read_forward() {
        use scx_curve::Ellipse;
        use scx_num::frame::{Frame, Sense};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let ellipse = Ellipse::new(
            Frame::WORLD,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let half = core::f64::consts::FRAC_PI_2;
        let quarter = Extent1d::new(0.0, half).unwrap();
        let n = Curve::Ellipse(ellipse).nurbs_over(quarter).unwrap();
        let c = Curve::Nurbs(Arc::new(n));
        let dom = match &c {
            Curve::Nurbs(n) => n.domain(),
            _ => unreachable!(),
        };
        let run = [dom.min(), dom.max()];
        for d in [1.0, 0.25] {
            let asked = std::sync::Mutex::new(Vec::new());
            let mut folds = |still_end: bool| {
                let pt = |t: f64, _: &mut Budget| {
                    asked.lock().unwrap().push(t);
                    Ok(Some(toward_origin(&c, t, d)))
                };
                let at = |piece: [f64; 2], _: f64, _: &mut Budget| {
                    asked.lock().unwrap().extend(piece);
                    Ok(Some(toward_origin_over(&c, piece, d)))
                };
                planes_may_fold(
                    &c,
                    (run, still_end),
                    [d, d],
                    (run, 0.5 * (run[0] + run[1])),
                    pt,
                    at,
                    true,
                    None,
                    1e-9,
                    &mut budget,
                    &stop,
                )
                .unwrap()
                .0
            };
            let forward = folds(false);
            let reversed = folds(true);
            let asked = asked.into_inner().unwrap();
            assert_eq!(forward, reversed, "{d}");
            assert_eq!(forward, d == 1.0, "{d}");
            assert!(
                asked.iter().all(|t| (run[0]..=run[1]).contains(t)),
                "{asked:?}"
            );
        }
    }

    /// Row `PF3857`: a quarter circle stored as a rational quadratic spline (`pt-93fc`'s edge
    /// 3) is of one curvature, as the circle is, so its planes never fold and no search is
    /// asked; the same spline with its middle weight moved off the circle's (an ellipse's
    /// arc), the ellipse's own spline and a polynomial spline are not.
    #[test]
    fn a_spline_that_is_exactly_a_circle_is_of_one_curvature() {
        use scx_curve::{Circle, Ellipse};
        use scx_num::frame::{Frame, Sense};
        use scx_nurbs::{KnotVector, NurbsCurve};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let quarter = Extent1d::new(0.0, core::f64::consts::FRAC_PI_2).unwrap();
        let circle =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward).unwrap());
        let form = circle.nurbs_form(quarter).unwrap().curve;
        assert!(form.is_rational());
        let spline = Curve::Nurbs(Arc::clone(&form));
        assert!(of_one_curvature(&spline, &mut budget, &stop));
        // the middle weight off the circle's: an arc of an ellipse through the same ends
        let mut weights = form.weights().unwrap().to_vec();
        let mid = weights.len() / 2;
        weights[mid] *= 1.01;
        let knots = KnotVector::new(form.degree(), form.knots().to_vec()).unwrap();
        let off = NurbsCurve::new(knots.clone(), form.points().to_vec(), Some(weights)).unwrap();
        assert!(!of_one_curvature(
            &Curve::Nurbs(Arc::new(off)),
            &mut budget,
            &stop
        ));
        let ellipse = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        assert!(!of_one_curvature(&ellipse, &mut budget, &stop));
        let of_ellipse = Curve::Nurbs(ellipse.nurbs_form(quarter).unwrap().curve);
        assert!(!of_one_curvature(&of_ellipse, &mut budget, &stop));
        let polynomial = NurbsCurve::new(knots, form.points().to_vec(), None).unwrap();
        assert!(!of_one_curvature(
            &Curve::Nurbs(Arc::new(polynomial)),
            &mut budget,
            &stop
        ));
    }

    /// Row `PF1724`: the centre's distance changes along the edge, so the decision reads its
    /// range, not the middle's alone (replay `ladder_021_round_runs_on_into_the_earlier_round`,
    /// edge 19: 2.42 at the middle, 3.12 at the link's start, where its planes fold). On the
    /// ellipse 2 by 1 (curvature 1/4 to 2) a centre 0.4 off all along never reaches 1 (0.8);
    /// one 0.4 to 0.6 off may (2 x 0.6 = 1.2 at the far end, 1/4 x 0.4 under 1 at the near).
    #[test]
    fn the_planes_may_fold_where_the_centres_farthest_distance_passes_one() {
        use scx_curve::Ellipse;
        use scx_num::frame::{Frame, Sense};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let ellipse = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let run = [0.0, core::f64::consts::FRAC_PI_2];
        let mut folds = |d: [f64; 2]| {
            let at = |piece: [f64; 2], _: f64, _: &mut Budget| {
                Ok(Some(toward_origin_over(&ellipse, piece, d[1])))
            };
            let pt = |t: f64, _: &mut Budget| Ok(Some(toward_origin(&ellipse, t, d[1])));
            let link = (run, 0.5 * (run[0] + run[1]));
            planes_may_fold(
                &ellipse,
                (run, false),
                d,
                link,
                pt,
                at,
                true,
                None,
                1e-9,
                &mut budget,
                &stop,
            )
            .unwrap()
            .0
        };
        assert!(!folds([0.4, 0.4]));
        assert!(folds([0.4, 0.6]));
    }

    /// Row `PF3872`: a run traced sampled asks no proof of the pieces (`pieces` false): the
    /// route is the probes' from the start, the centre over a piece is never enclosed, and
    /// nothing is owed for the choice (the sampled trace's own mark covers it). On the ellipse
    /// 2 by 1 (curvature 1/4 to 2) a centre 1 off on the convex side never folds, proved so
    /// piece by piece when asked and read from the probes when not; one on the concave side
    /// folds either way.
    #[test]
    fn a_sampled_run_takes_the_fold_route_from_the_probes_alone() {
        use scx_curve::Ellipse;
        use scx_num::frame::{Frame, Sense};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let ellipse = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let run = [0.0, core::f64::consts::FRAC_PI_2];
        let mut decide = |side: f64, pieces: bool| {
            let mut enclosed = 0usize;
            let at = |piece: [f64; 2], _: f64, _: &mut Budget| {
                enclosed += 1;
                Ok(Some(toward_origin_over(&ellipse, piece, side)))
            };
            let pt = |t: f64, _: &mut Budget| Ok(Some(toward_origin(&ellipse, t, side)));
            let decided = planes_may_fold(
                &ellipse,
                (run, false),
                [1.0, 1.0],
                (run, 0.5 * (run[0] + run[1])),
                pt,
                at,
                pieces,
                None,
                1e-9,
                &mut budget,
                &stop,
            )
            .unwrap();
            (decided, enclosed)
        };
        let (proved, asked) = decide(-1.0, true);
        assert_eq!(proved, (false, false));
        assert!(asked > 0);
        assert_eq!(decide(-1.0, false), ((false, false), 0));
        assert_eq!(decide(1.0, false), ((true, false), 0));
        assert!(decide(1.0, true).0.0);
    }

    /// Row `PF1724`: a centre on the edge's convex side never folds its planes, however far
    /// it is: the traced SolidCraft cases `report-peg-concave-round-then-front-round-r2`
    /// (edge 1) and `report-peg-front-and-concave-rounds-together-r5` (edge 18) have such a
    /// ball, whose distance times the curvature passes 1. On the ellipse 2 by 1 (curvature 1/4
    /// to 2) a centre 1 off may fold on the concave side and not on the convex; one that is
    /// not solved where `κ d` reaches 1 counts as one that may.
    #[test]
    fn the_planes_never_fold_where_the_centre_is_on_the_edges_convex_side() {
        use scx_curve::Ellipse;
        use scx_num::frame::{Frame, Sense};
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let ellipse = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let run = [0.0, core::f64::consts::FRAC_PI_2];
        let mut folds = |side: Option<f64>| {
            let at = |piece: [f64; 2], _: f64, _: &mut Budget| {
                Ok(side.map(|d| toward_origin_over(&ellipse, piece, d)))
            };
            let pt = |t: f64, _: &mut Budget| Ok(side.map(|d| toward_origin(&ellipse, t, d)));
            planes_may_fold(
                &ellipse,
                (run, false),
                [1.0, 1.0],
                (run, 0.5 * (run[0] + run[1])),
                pt,
                at,
                true,
                None,
                1e-9,
                &mut budget,
                &stop,
            )
            .unwrap()
            .0
        };
        assert!(folds(Some(1.0)));
        assert!(!folds(Some(-1.0)));
        assert!(folds(None));
    }

    /// The plane z = 0 and the saddle z = x y (a bilinear patch over x in [-1, 2], y in
    /// [-1, 1]) meet along the x axis, the saddle's normal there (0, -x, 1) turning from the
    /// plane's by atan x: the two touch at the origin, where a round between them vanishes.
    /// Both supports are taken from below: the ball under the plane and the saddle, its centre
    /// on the y > 0 side.
    fn plane_and_saddle() -> [Support; 2] {
        use scx_curve::{Curve2, Line2};
        use scx_num::frame::Frame;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        use scx_surface::Plane;
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Back, Curve2::Line(rail))
        };
        let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let z = |x: f64, y: f64| [x, y, x * y];
        let net = Net::new(
            2,
            2,
            vec![z(-1.0, -1.0), z(-1.0, 1.0), z(2.0, -1.0), z(2.0, 1.0)],
        )
        .unwrap();
        let saddle = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        [
            on(Surface::Plane(plane)),
            on(Surface::Nurbs(Arc::new(saddle))),
        ]
    }

    /// Row `PF5581`, the pin's `c3_trace_start`: an open link's centre march starts at the end
    /// where its supports touch, on the ball touching both there, and steps first along the
    /// chord to the other end's centre (WR-603), whichever end of the edge that is (a
    /// vanishing last end reverses the march). The round of r 0.2 between the plane z = 0 and
    /// the saddle z = x y along the x axis from 0 to 1 ([`plane_and_saddle`]) vanishes at the
    /// origin: the spine starts on the touching ball's centre (0, 0, -0.2), leaves it along
    /// the chord to the far centre, and every point of it from the tip on lies within the
    /// trace's tolerance of 0.2 from both supports, as a ball's centre does. Before, a vanishing first end refused (no centre corrects onto
    /// the touching ball), and a vanishing last end was reached from the last centre a step
    /// short of it along the edge's own tangent there, unchecked over that step.
    #[test]
    fn a_centre_spine_starts_at_its_vanishing_end_along_the_chord() {
        let supports = plane_and_saddle();
        let r = 0.2;
        let aim = 1e-6;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let off = |p: Point3, budget: &mut Budget| {
            let mut gap = [0.0; 2];
            for (s, g) in supports.iter().zip(&mut gap) {
                let f = s.surface().invert(p, None, None, budget, &stop).unwrap();
                *g = (s.surface().point(f.foot().at) - p).length() - r;
            }
            gap
        };
        for forward in [true, false] {
            let (from, dir) = if forward {
                (Point3::ORIGIN, Vec3::X)
            } else {
                (Point3::new(1.0, 0.0, 0.0), -Vec3::X)
            };
            let edge = Curve::Line(scx_curve::Line::new(from, dir).unwrap());
            let seed = [Point2::new(0.5, 0.0), Point2::new(0.5, 0.5)];
            let c = open_centre_spine(
                &edge,
                [0.0, 1.0],
                &supports,
                seed,
                [r, r],
                None,
                [None, None],
                false,
                aim,
                &mut budget,
                &stop,
            )
            .unwrap_or_else(|no| panic!("forward {forward}: {no:?}"));
            let t_tip = if forward { 0.0 } else { 1.0 };
            let tip = c.spine.point(t_tip);
            let far = c.spine.point(1.0 - t_tip);
            assert!(
                (tip - Point3::new(0.0, 0.0, -r)).length() <= 1e-12,
                "forward {forward}: {tip:?}"
            );
            // leaving the tip along the chord to the far end's centre
            let d = c.spine.jet::<1>(t_tip, Approach::Above).d[0];
            let d = if forward { d } else { -d };
            let chord = far - tip;
            assert!(
                d.cross(chord).length() <= 1e-9 * d.length() * chord.length(),
                "forward {forward}: {d:?} against {chord:?}"
            );
            // from the tip to within a twentieth of the far end, where the spine turns to
            // reach the far centre square to the edge's own plane there (its neighbours'
            // section), 2.2e-5 off the centre curve at x = 0.9975
            for i in 0..=380 {
                let s = f64::from(i) / 400.0;
                let t = if forward { s } else { 1.0 - s };
                let gap = off(c.spine.point(t), &mut budget);
                assert!(
                    gap.iter().all(|g| g.abs() <= aim),
                    "forward {forward}, x {s}: {gap:?}"
                );
            }
        }
    }

    /// A revolution is read as the sphere, torus or cylinder it is by its definition, as the
    /// analytic kinds are ([`round_of`], the pin's `narrower_than_the_ball_by_definition`
    /// over a surface of revolution); a tilted circle or a slanted line is no such face.
    /// Row `PF1162`: the spine through marched centres has only the knots the centre curve's
    /// shape asks within the trace's tolerance, not one per centre (a rail span never crosses
    /// a knot of its spine), keeps the centres' end points and end directions, and stays
    /// within the tolerance of every centre. The centres: a helix's points, marched at the
    /// centre march's step over its length and on by the same again past each end.
    #[test]
    fn a_centre_spine_has_the_knots_its_shape_asks_not_one_per_centre() {
        let (r, pitch, turn) = (5.0, 3.0, 1.2);
        let at = |t: f64| Point3::new(r * fmath::cos(t), r * fmath::sin(t), pitch * t);
        let along = |t: f64| Vec3::new(-r * fmath::sin(t), r * fmath::cos(t), pitch);
        // the march's step over the length, and as many again past each end
        let n: u32 = 768;
        let ts: Vec<f64> = (0..=n)
            .map(|i| -turn + 3.0 * turn * f64::from(i) / f64::from(n))
            .collect();
        let pts: Vec<[f64; 3]> = ts.iter().map(|&t| at(t).to_array()).collect();
        let (t0, t1) = (*ts.first().unwrap(), *ts.last().unwrap());
        let tol = 1e-6;
        let fit = centre_fit(
            &pts,
            &ts,
            [along(t0), along(t1)],
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let spans = fit.knots().windows(2).filter(|k| k[1] > k[0]).count();
        assert!(spans * 8 < ts.len(), "{spans} spans for {n} centres");
        let point = |t: f64, side| Point3::from(fit.point(t, side).unwrap());
        for (t, p) in ts.iter().zip(&pts) {
            let d = (point(*t, Approach::Above) - Point3::from(*p)).length();
            assert!(d <= 2.0 * tol, "{t}: {d}");
        }
        assert!((point(t0, Approach::Above) - at(t0)).length() <= 1e-12);
        assert!((point(t1, Approach::Below) - at(t1)).length() <= 1e-12);
        let (_, [d]) = fit.jet::<1>(t1, Approach::Below).unwrap();
        let d = Vec3::from(d);
        assert!(d.cross(along(t1)).length() <= 1e-9 * d.length() * along(t1).length());
    }

    #[test]
    fn a_revolution_is_read_as_its_sphere_torus_or_cylinder() {
        use scx_curve::{Circle, Line};
        use scx_num::frame::{Frame, Sense};
        use scx_surface::{Procedural, Revolution};
        let tol = 1e-7;
        let rev = |g: Curve, range: Extent1d| {
            let r = Revolution::new(&g, range, Point3::ORIGIN, Vec3::Z).unwrap();
            Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
        };
        let circle = |o: Point3, r: f64, normal: Vec3| {
            let f = Frame::new(o, normal, Vec3::Z.cross(normal)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let half =
            Extent1d::new(-0.5 * core::f64::consts::PI, 0.5 * core::f64::consts::PI).unwrap();
        let p = Point3::new(1.0, 2.0, 0.5);
        let near = |a: Point3, b: Point3| (a - b).length() <= 1e-12;
        // a circle about a point on the axis: the sphere
        let s = rev(circle(Point3::new(0.0, 0.0, 1.0), 2.0, -Vec3::Y), half);
        let (c, r) = round_of(&s, p, tol).unwrap();
        assert!(
            near(c, Point3::new(0.0, 0.0, 1.0)) && (r - 2.0).abs() <= 1e-12,
            "{c:?} {r}"
        );
        // off the axis: the torus, its tube circle's point nearest p
        let t = rev(circle(Point3::new(5.0, 0.0, 0.0), 1.5, -Vec3::Y), half);
        let (c, r) = round_of(&t, p, tol).unwrap();
        let k = 5.0 / 5.0_f64.sqrt();
        let want = Point3::new(k, 2.0 * k, 0.0);
        assert!(near(c, want) && (r - 1.5).abs() <= 1e-12, "{c:?} {r}");
        // a circle tilted out of the axis's plane is not a torus
        let tilted = Vec3::new(0.1, -1.0, 0.0);
        let u = rev(circle(Point3::new(5.0, 0.0, 0.0), 1.5, tilted), half);
        assert!(round_of(&u, p, tol).is_none());
        // a line along the axis: the cylinder, its axis point nearest p
        let along = Curve::Line(Line::new(Point3::new(3.0, 0.0, 0.0), Vec3::Z).unwrap());
        let cy = rev(along, Extent1d::new(0.0, 4.0).unwrap());
        let (c, r) = round_of(&cy, p, tol).unwrap();
        assert!(
            near(c, Point3::new(0.0, 0.0, 0.5)) && (r - 3.0).abs() <= 1e-12,
            "{c:?} {r}"
        );
        // a slanted line is a cone, not judged
        let slant =
            Curve::Line(Line::new(Point3::new(3.0, 0.0, 0.0), Vec3::new(0.2, 0.0, 1.0)).unwrap());
        assert!(round_of(&rev(slant, Extent1d::new(0.0, 4.0).unwrap()), p, tol).is_none());
    }

    /// A cylinder of radius 5 and height 4 with its top rim, and the same with its side
    /// replaced by its NURBS image over one turn (no period): the rim there crosses the side's
    /// own seam.
    fn drums() -> [(Brep, EdgeId); 2] {
        use scx_brep::{Document, EdgeShape};
        use scx_num::frame::Frame;
        use std::sync::Arc;
        let (doc, h) = (Document::default(), 4.0);
        let body = scx_testkit::bodies::made::cylinder(
            &Frame::WORLD,
            Length::from_mm(5.0),
            Length::from_mm(h),
            &doc,
        )
        .unwrap()
        .body;
        let rim_of = |b: &Brep| {
            b.edges()
                .find(|e| {
                    e.start().id() == e.end().id()
                        && matches!(e.shape(), EdgeShape::Curve { curve, interval }
                            if (curve.point(interval.mid()).z - h).abs() < 1e-9)
                })
                .unwrap()
                .id()
        };
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let turn = face.surface().domain().u.period().unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, turn, h).unwrap();
        let image = face.surface().to_nurbs(&over).unwrap();
        let mut draft = body.clone().into_draft();
        draft.face_mut(face.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let nurbs = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        [body, nurbs].map(|b| {
            let rim = rim_of(&b);
            (b, rim)
        })
    }

    /// The rim of a cylinder whose side is its NURBS image over one turn crosses the side's
    /// seam edge, which [`seam_of_edge`] names with the side; the rim of the analytic
    /// (periodic) side crosses no support's seam (research 80, `SE1h`).
    #[test]
    fn a_rim_on_a_nurbs_side_names_the_seam_it_crosses() {
        let [(periodic, on_periodic), (body, rim)] = drums();
        assert_eq!(seam_of_edge(&periodic, on_periodic), None);
        let (face, seam) = seam_of_edge(&body, rim).unwrap();
        let face = body.face(face).unwrap();
        assert!(matches!(face.surface(), Surface::Nurbs(_)));
        assert!(
            face.loops()
                .any(|lp| lp.uses().filter(|u| u.record().edge == seam).count() == 2)
        );
    }

    /// Row PF6047's control: a run sampled for its support's own seam takes the caller's sampled
    /// trace only for an end where its faces meet tangentially. The rim of the drum with a NURBS
    /// side is closed and its faces are square to each other, so its run owes
    /// [`Owed::TraceAtSeam`] whatever the caller's proofs. Read on the run: a finished body's
    /// record names the plan's later sampled decisions over it ([`scx_num::cert::Basis::join`]).
    #[test]
    fn a_run_across_a_seam_with_no_tangent_end_keeps_its_kind_under_sample() {
        let [_, (body, rim)] = drums();
        let chain = Chain::new(&body, &[rim]).unwrap();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let rims = closed::Rims::new(&body).asked(&[rim]).under(proofs);
            let traced = trace_on_rims(
                &body,
                &chain,
                &Size::Radius(Length::from_mm(1.0)),
                Section::Circle,
                Length::from_mm(5e-6),
                &rims,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let kinds: Vec<_> = traced.runs().iter().map(Run::sampled).collect();
            assert_eq!(kinds, [Some(Owed::TraceAtSeam)], "{proofs:?}");
        }
    }

    /// A foot keeps its bits within half a period of its knot, takes the whole periods it is
    /// further off, and never moves along a direction without a period.
    #[test]
    fn a_foot_goes_to_its_knots_turn() {
        let flat = ParamDomain::Unbounded;
        let turn = ParamDomain::periodic(4.0, 0.0).unwrap();
        let uv = UvDomain::new(turn, flat);
        let at = |x: f64, to: f64| same_turn(Point2::new(x, 9.0), Point2::new(to, 0.0), uv, None);
        for (x, to, want) in [
            (0.1, 0.3, 0.1),
            (0.1, 2.0, 0.1),
            (0.1, 2.2, 4.1),
            (3.9, 0.0, -0.1),
            (0.0, 3.75, 4.0),
            (0.0, 11.75, 12.0),
            (0.0, -8.25, -8.0),
        ] {
            let got = at(x, to);
            assert!((got.x - want).abs() < 1e-15, "{x} by {to}: {got:?}");
            assert_eq!(got.y.to_bits(), 9.0_f64.to_bits());
        }
        assert_eq!(at(0.1, 2.0).x.to_bits(), 0.1_f64.to_bits());
        let swapped = same_turn(
            Point2::new(9.0, 0.0),
            Point2::new(0.0, 3.75),
            UvDomain::new(flat, turn),
            None,
        );
        assert_eq!(swapped, Point2::new(9.0, 4.0));
    }

    /// A support unrolled across its face's seam (its surface not periodic, its parameters
    /// past the seam naming the face's points a length back): a foot found a whole length off
    /// takes the knot's turn too (row `PF3894`, #31207: the vertex of a pinch on a revolved
    /// boss's seam, inverted onto the copy a length below the rail's).
    #[test]
    fn a_foot_on_an_unrolled_support_goes_to_its_knots_turn() {
        let bounded = ParamDomain::Bounded(Extent1d::new(-1.0, 2.0).unwrap());
        let uv = UvDomain::new(
            ParamDomain::Bounded(Extent1d::new(0.0, 1.0).unwrap()),
            bounded,
        );
        let foot = Point2::new(1.0, -1.0);
        let knot = Point2::new(0.999_997, 0.999_999_99);
        assert_eq!(same_turn(foot, knot, uv, None), foot);
        assert_eq!(
            same_turn(foot, knot, uv, Some((ParamAxis::V, 1.0))),
            Point2::new(1.0, 1.0)
        );
        // along the other axis nothing is unrolled
        assert_eq!(same_turn(foot, knot, uv, Some((ParamAxis::U, 1.0))), foot);
    }

    /// Row `PF7289`: a rail across the seam of a closed net is the rail of the exact wall, on
    /// whichever side of the seam it starts, or on it, whichever way it runs and past a full
    /// turn. The round of 1 on the rim of a drum of 5 by 4 touches the wall on the circle at
    /// height 3, square under the rim's point of the same station, and the top on the circle of
    /// 4. The wall's rail is read at every knot and three times between, each point moved by whole
    /// turns into the face's own domain ([`unroll::home`]), on the face's own net.
    /// A foot found on any copy of the unrolled wall is taken to the seed's turn. Started a copy
    /// out, as the feet were left before, the same run leaves the copies and its pcurve is off
    /// the circle by far more than the tolerance (the control), as [`unroll::past_copies`]
    /// tells and the start on its own copy is proved not to. On the exact
    /// cylinder nothing is unrolled and the rails are the same.
    #[test]
    fn a_rail_across_a_closed_net_s_seam_is_the_exact_wall_s_from_either_side_and_way() {
        let turn = core::f64::consts::TAU;
        let (mut crossed, mut controls) = ([0_usize; 2], 0);
        for (net, (body, rim)) in [false, true].into_iter().zip(drums()) {
            let (curve, _) = curve_of(&body, rim).unwrap();
            // the spine's parameter at the angle `a`: the rim turns at one speed
            let speed = curve.jet::<1>(0.0, Approach::Above).d[0].length() / 5.0;
            let from = curve.point(0.0);
            let from = fmath::atan2(from.y, from.x);
            let sense = curve.jet::<1>(0.0, Approach::Above);
            let sense = (sense.point.x * sense.d[0].y - sense.point.y * sense.d[0].x).signum();
            let at = |a: f64| (a - from) * sense / speed;
            let faces: Vec<_> = body
                .edge(rim)
                .unwrap()
                .uses()
                .map(scx_brep::Use::face)
                .collect();
            let wall = faces
                .iter()
                .position(|f| !matches!(f.surface(), Surface::Plane(_)))
                .unwrap();
            let own = faces[wall].surface().clone();
            // which way `u` turns about the axis
            let round = {
                let jet = own.jet::<1>(Point2::new(0.3, 0.5), [Approach::Above; 2]);
                let (p, du) = (jet.get(0, 0).unwrap(), jet.get(1, 0).unwrap());
                (p.x * du.y - p.y * du.x).signum()
            };
            let unrolled = match &own {
                Surface::Nurbs(n) => unroll::closed_axis(n),
                _ => None,
            };
            assert_eq!(unrolled.is_some(), net);
            let len = unrolled.map_or(1.0, |u| u.1);
            let feet = |a: f64| {
                let (s, c) = fmath::sin_cos(a);
                let mut p = [Point3::new(4.0 * c, 4.0 * s, 4.0); 2];
                p[wall] = Point3::new(5.0 * c, 5.0 * s, 3.0);
                p
            };
            let supports = [0, 1].map(|k| {
                let s = faces[k].surface();
                let foot = feet(0.0)[k];
                let ball = Point3::new(4.0, 0.0, 3.0);
                let uv = s
                    .invert(foot, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .foot()
                    .at;
                let jet = s.jet::<1>(uv, [Approach::Above; 2]);
                let n = jet.get(1, 0).unwrap().cross(jet.get(0, 1).unwrap());
                let side = if n.dot(ball - foot) > 0.0 {
                    Side::Front
                } else {
                    Side::Back
                };
                let s = match (s, unrolled) {
                    (Surface::Nurbs(n), Some((axis, l))) => {
                        Surface::Nurbs(Arc::new(unroll::unrolled(n, axis, l).unwrap()))
                    }
                    _ => s.clone(),
                };
                Support::new(Arc::new(s), side, placeholder(Point2::ORIGIN).unwrap())
            });
            let blend = Blend::new(
                supports,
                Spine::from(curve.clone()),
                DefSize::Constant(Length::from_mm(1.0)),
                Section::Circle,
            )
            .unwrap();
            let mut t = bare(&body, faces[wall].id(), blend);
            t.edge = rim;
            t.faces = [faces[0].id(), faces[1].id()];
            t.tol = 1e-6;
            t.past = [true; 2];
            t.unrolled[wall] = unrolled;
            t.sampled = Some(Owed::TraceAtSeam);
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            // the feet at angle `a` on the faces' own surfaces, the wall's `copies` lengths on
            let seeds = |a: f64, copies: f64| {
                let mut uv = [0, 1].map(|k| {
                    let s = faces[k].surface();
                    s.invert(
                        feet(a)[k],
                        None,
                        None,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap()
                    .foot()
                    .at
                });
                if let Some((axis, l)) = unrolled {
                    match axis {
                        ParamAxis::U => uv[wall].x += copies * l,
                        ParamAxis::V => uv[wall].y += copies * l,
                    }
                }
                uv
            };
            // the run from angle `a`, `by` on: how far the wall's rail lifted home is from its
            // circle at most, how many copies it was read on, and
            // what it is charged for leaving them
            let mut run = |a: f64, by: f64, copies: f64| {
                let (t0, t1) = (at(a), at(a + by));
                let first = t.blend.station_from(t0, seeds(a, copies)).unwrap();
                let k0 = t.rail_knot(&first, Approach::Above).unwrap();
                let dir = (t1 - t0).signum();
                let leg = t.march(&k0, dir, t1, None, false, budget, &stop).unwrap();
                assert_eq!(leg.reached, t1);
                let mut spans = leg.spans.clone();
                if dir < 0.0 {
                    spans.reverse();
                }
                let rails = [0, 1].map(|j| rail_curve_closed(&spans, &[], j).unwrap());
                let mut off = 0.0_f64;
                let mut homes = BTreeSet::new();
                for s in &spans {
                    let [lo, hi] = s.t();
                    // each point is named in its own copy: a span may straddle the seam by a
                    // rounding, where an edge's use is cut at the crossing
                    for i in 0..=4 {
                        let u = lo + (hi - lo) * f64::from(i) / 4.0;
                        let on = rails[wall].point(u);
                        let (home, _) = unroll::home(&own, on);
                        if i == 2 {
                            homes.insert(((home - on).x / len).to_bits());
                        }
                        let p = curve.point(u);
                        let want = Point3::new(p.x, p.y, 3.0);
                        off = off.max((own.point(home) - want).length());
                    }
                }
                let own_run = Extent1d::new(t0.min(t1), t0.max(t1)).unwrap();
                let past = unroll::past_copies(
                    &own,
                    t.blend.supports()[wall].surface(),
                    &rails[wall],
                    own_run,
                    &mut Budget::unlimited(),
                )
                .unwrap();
                (off, homes.len(), past)
            };
            for a in [-0.3, 0.0, 0.3] {
                // to the seam and no further, half a turn, and past a full one
                for by in [
                    0.3,
                    -0.3,
                    0.5 * turn,
                    -0.5 * turn,
                    1.02 * turn,
                    -1.02 * turn,
                ] {
                    // the start's own copy: what is left of the net each way is a turn and more
                    // but where the seam is that way
                    let u0 = seeds(a, 0.0)[wall].x / len;
                    let end = u0 + round * by / turn;
                    if net && !(-1.0..=2.0).contains(&end) {
                        continue;
                    }
                    let (off, homes, past) = run(a, by, 0.0);
                    assert_eq!(past, Some(0.0), "net {net} from {a} by {by}");
                    assert!(off <= 1e-6, "net {net} from {a} by {by}: off {off}");
                    crossed[usize::from(net)] += usize::from(homes > 1);
                }
                // before the fix: the same start left a copy out, the way it runs, and on past
                // that copy's end by 0.5 of a radian (the end span's own polynomial, a quarter
                // circle's, never comes 3/4 pi past it)
                if net {
                    for way in [1.0, -1.0] {
                        let out = round * way;
                        let u0 = seeds(a, out)[wall].x / len;
                        let room = turn * if out > 0.0 { 2.0 - u0 } else { u0 + 1.0 };
                        if room > 0.5 {
                            continue;
                        }
                        let (off, _, past) = run(a, way * (room + 0.5), out);
                        assert!(
                            past.is_none_or(|by| by > 1e-3),
                            "from {a} way {way}: {past:?}"
                        );
                        assert!(off > 1e-3, "from {a} way {way}: off {off}");
                        controls += 1;
                    }
                }
                // a foot answered on any copy is taken to its seed's turn
                if net {
                    let near = seeds(a, 0.0)[wall];
                    for copies in [-1.0, 0.0, 1.0] {
                        let got = t.on_turn(wall, seeds(a + 1e-3, copies)[wall], near);
                        // 1e-3 of a radian on the wall's radius of 5, its `u` in millimetres
                        assert!((got - near).length() < 6e-3, "{a} {copies}: {got:?}");
                    }
                }
            }
        }
        // the net's rails were read on more than one copy, the cylinder's never moved
        assert!(crossed[1] >= 6 && crossed[0] == 0, "{crossed:?}");
        // one either side of the seam and one on it
        assert!(controls >= 3, "{controls}");
    }

    /// A tracer of `blend` with nothing of the body read but `face`, for both rails.
    fn bare(body: &Brep, face: FaceId, blend: Blend) -> Tracer<'_> {
        Tracer {
            sides: Sides::default(),
            inward: [Vec2::default(); 2],
            body,
            edge: body.edges().next().unwrap().id(),
            faces: [face; 2],
            blend,
            edge_t: [0.0, 6.0],
            tol: 1e-5,
            scale: 0.1,
            entry: None,
            vanish: [None; 2],
            runs_out: [false; 2],
            extension: [scx_surface::blend::SURFACE_EXTENSION; 2],
            proved: [None, None],
            settles: false,
            past: [false; 2],
            unrolled: [None; 2],
            ruled: [false; 2],
            continued: [false; 2],
            swapped: [None; 2],
            zeros: [None; 2],
            sampled: None,
            exits: None,
            exit_past_end: None,
            to_crossing: [0.0; 2],
            fold: None,
            rim: None,
            on_meeting: false,
            proofs: Proofs::Prove,
            grown: None,
            flat_past: [[None; 2]; 2],
            planned: None,
            far_edge: [None; 2],
            free_end: false,
            creased: None,
        }
    }

    /// Row PF1992: a chamfer held 1 from the edge `y = 1` on a floor 1 wide has its rail along
    /// the floor's far edge, known where that is one line. With a bump in it the rail is read by
    /// feet at its breaks: on the edge where the bump is half the tolerance, not where it is
    /// three times it, either way, however narrow the bump and wherever the first foot stands.
    #[test]
    fn a_rail_on_its_walls_far_edge_is_told_from_one_a_little_off_it() {
        let (round, seeds) = cornered(false);
        let mm = Length::from_mm;
        let blend = Blend::new(
            round.supports().clone(),
            round.spine().clone(),
            DefSize::Chords([mm(1.0), mm(0.25)]),
            Section::Chord,
        )
        .unwrap();
        let told = |outline: &[[f64; 2]], far_asked: bool| {
            // the prism's top face, at the height the spine and the feet stand
            let (body, face) = floor_from(outline, -1.0);
            let edge = (body.face(face).unwrap().loops())
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.record().edge)
                .find(|x| {
                    let (c, [a, b]) = curve_of(&body, *x).unwrap();
                    [a, b].iter().all(|t| (c.point(*t).y - 1.0).abs() < 1e-12)
                })
                .unwrap();
            let wall = (body.edge(edge).unwrap().fins())
                .map(|f| f.face)
                .find(|f| *f != face)
                .unwrap();
            let mut t = bare(&body, face, blend.clone());
            t.edge = edge;
            t.faces = [face, wall];
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let first = blend.station_from(3.3, seeds(3.3)).unwrap();
            assert!((first.feet()[0].y).abs() < 1e-9, "{:?}", first.feet());
            let asked: Vec<EdgeId> = (body.edges().map(scx_brep::Edge::id))
                .filter(|_| far_asked)
                .collect();
            along_far_edge(&t, &first, [0.0, 10.0], &asked, &mut budget, &stop).unwrap()
        };
        let straight = [[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [0.0, 1.0]];
        assert_eq!(told(&straight, false), [Some(FarEdge::Known), None]);
        assert_eq!(
            told(&straight, true),
            [None, None],
            "the far edge asked too"
        );
        let bumped = |h: f64| {
            let [a, b, c, d] = straight;
            told(&[a, [5.10, 0.0], [5.11, h], [5.12, 0.0], b, c, d], false)
        };
        for (h, want) in [
            (5e-6, Some(FarEdge::Sampled)),
            (-5e-6, Some(FarEdge::Sampled)),
            (3e-5, None),
            (-3e-5, None),
        ] {
            assert_eq!(bumped(h), [want, None], "bump {h}");
        }
    }

    /// Row PF6877 (t2 1262W, 1268E): on a step whose floor ends at x 10 under a wall 30 long, both
    /// nets, the floor's rail runs out of its face at 10 and to the shorter reach's bound at 15.
    /// The same march goes on from there to 20 where the boxes proved hold it. Where they end at
    /// 17, or are proved of other supports, the leg is the one that ends at 15, bit for bit, and
    /// the march has not been made twice: it cost no more than the one that went on, and one on
    /// other supports no more than one with nothing proved.
    #[test]
    fn a_march_past_the_shorter_reach_goes_on_once_and_only_where_it_is_proved() {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::PlainCx;
        use scx_num::frame::Frame;

        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let slab = |o: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let step = boolean(
            &slab([0.0, 0.0, -1.0], [10.0, 10.0, 1.0]),
            &slab([0.0, -1.0, -1.0], [30.0, 1.0, 11.0]),
            BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let body = scx_bodyq::nurbs_twin(&step, &[]).unwrap().body;
        let on = |p: Point3| p.y.abs() < 1e-9 && p.z.abs() < 1e-9;
        let edge = body
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap();
        let stop = Stop::new();
        // the floor's foot at y 1, the wall's at z 0.5
        let feet = |x: f64| [Point3::new(x, 1.0, 0.0), Point3::new(x, 0.0, 0.5)];
        let uv = |f: &scx_brep::Face<'_>, p: Point3| {
            let inv = f
                .surface()
                .invert(p, None, None, &mut Budget::unlimited(), &stop);
            inv.unwrap().foot().at
        };
        let mut faces: Vec<_> = edge.uses().map(scx_brep::Use::face).collect();
        let up = |f: &scx_brep::Face<'_>| {
            let n = f
                .surface()
                .normal(uv(f, Point3::ORIGIN), [Approach::Above; 2]);
            Vec3::from(n.unwrap())
        };
        faces.sort_by(|a, b| up(b).z.abs().total_cmp(&up(a).z.abs()));
        let faces = [faces[0], faces[1]];
        let support = |k: usize| {
            let f = &faces[k];
            let out = [Vec3::Z, Vec3::Y][k];
            let side = if up(f).dot(out) > 0.0 {
                Side::Front
            } else {
                Side::Back
            };
            let rail = placeholder(uv(f, feet(5.0)[k])).unwrap();
            Support::new(Arc::new(f.surface().clone()), side, rail)
        };
        let spine = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let blend = Blend::new(
            [support(0), support(1)],
            spine,
            DefSize::Offsets([mm(0.5), mm(1.0)]),
            Section::Chord,
        )
        .unwrap();
        let proved = |on: [Support; 2], share: f64| Proved {
            on,
            boxes: blend.trace_domains(share),
        };
        let march = |proved: Option<&Proved>| {
            let mut t = bare(&body, faces[0].id(), blend.clone());
            t.edge = edge.id();
            t.faces = faces.map(scx_brep::Face::id);
            t.edge_t = [0.0, 10.0];
            t.proved = [None, proved];
            let seeds = [0, 1].map(|k| uv(&faces[k], feet(5.0)[k]));
            let first = t.blend.station_from(5.0, seeds).unwrap();
            let k0 = t.rail_knot(&first, Approach::Above).unwrap();
            let mut budget = Budget::unlimited();
            let leg = t
                .march(&k0, 1.0, 29.0, None, false, &mut budget, &stop)
                .unwrap();
            (leg, budget.used())
        };
        let own = blend.whole_supports().clone();
        let [floor, wall] = own.clone();
        let (short, least) = march(None);
        assert!(short.handed && (short.reached - 15.0).abs() < 1e-6);

        let wide = proved(own.clone(), 1.25);
        let (long, most) = march(Some(&wide));
        assert!(long.handed && (long.reached - 20.0).abs() < 1e-6);
        assert_eq!(long.spans[..short.spans.len()], short.spans[..]);

        let same = |leg: &Leg| {
            assert_eq!(leg.spans, short.spans);
            assert_eq!((leg.reached, leg.exits), (short.reached, short.exits));
            assert!(leg.handed && !leg.out && leg.close.is_none());
        };
        // the boxes end at 17, short of where the march goes: it is found out as it goes on
        let (leg, cost) = march(Some(&proved(own, 0.7)));
        same(&leg);
        assert!(least < cost && cost <= most, "{least} {cost} {most}");
        assert!(cost < 2 * least, "{least} {cost}");
        // proved of other supports: it does not go on at all
        let (leg, cost) = march(Some(&proved([wall, floor], 1.25)));
        same(&leg);
        assert_eq!(cost, least);
    }

    /// Row PF5355: a seam ball bounds two cylinders' meeting (row PF5143) only on the trace the
    /// caller samples (`Owed::SampledTrace`). A Prove run sampled for its own reason (its rail
    /// across a face's seam, on a round's net, held by the contraction) keeps the edge's plane
    /// as a certified one does (its march from a seam ball would stall on the round's still
    /// tail, PF5143's `InnerPoles`).
    #[test]
    fn only_a_trace_the_caller_samples_bounds_a_cylinder_pair() {
        let (blend, _) = cornered(true);
        let (body, face) = floor(&[[0.0, 0.0], [10.0, 0.0], [10.0, 2.0], [0.0, 2.0]]);
        let internal = [
            Owed::TraceAtSeam,
            Owed::TraceOnRound,
            Owed::TraceContraction,
        ];
        let mut t = bare(&body, face, blend);
        assert_eq!(t.proofs, Proofs::Prove);
        assert!(!t.bounds_cylinder_pair(), "certified");
        for owed in internal {
            t.sampled = Some(owed);
            assert!(!t.bounds_cylinder_pair(), "{owed:?}");
        }
        // the mark only the decision site's sampled arm under `Proofs::Sample` makes
        t.sampled = Some(Owed::SampledTrace);
        assert!(t.bounds_cylinder_pair());
    }

    /// A ball of offset `o` between a plane through `axis` normal to `normal` (in front) and
    /// the outside of the cylinder of radius `r` along x through `axis`, solved by
    /// [`centre_on`] from `start` in the plane through `start` normal to `station`, at scale 1
    /// and accuracy `aim`. Returns the centre, its unit tangent, and the largest gap between
    /// it and a returned foot moved out by `o` along its normal, in any coordinate past four
    /// spacings of the centre's; None where the corrector refuses.
    fn plane_and_cylinder_centre(
        axis: Point3,
        normal: Vec3,
        r: f64,
        o: f64,
        start: Point3,
        station: Vec3,
        aim: f64,
    ) -> Option<(Point3, Vec3, f64)> {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let across = if normal.dot(x).abs() > 0.5 { y } else { x };
        let plane = Frame::new(axis, normal, across).unwrap();
        centre_off_plane_and_cylinder(plane, axis, r, o, start, station, 1.0, aim)
    }

    /// [`plane_and_cylinder_centre`] with the plane's own frame `plane`, through any point.
    #[allow(clippy::too_many_arguments)]
    fn centre_off_plane_and_cylinder(
        plane: Frame,
        axis: Point3,
        r: f64,
        o: f64,
        start: Point3,
        station: Vec3,
        scale: f64,
        aim: f64,
    ) -> Option<(Point3, Vec3, f64)> {
        use scx_curve::{Curve2, Line2};
        use scx_num::frame::Sense;
        use scx_num::vector2d::Vec2;
        use scx_surface::{Cylinder, Plane};
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let plane = Plane::new(plane);
        let radius = Length::from_mm(r);
        let cylinder = Cylinder::new(Frame::new(axis, x, y).unwrap(), radius, Sense::Forward);
        let supports = [
            on(Surface::Plane(plane)),
            on(Surface::Cylinder(cylinder.unwrap())),
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut uv = [Point2::ORIGIN; 2];
        for (s, slot) in supports.iter().zip(&mut uv) {
            *slot = s
                .surface()
                .invert(start, None, None, &mut budget, &stop)
                .unwrap()
                .foot()
                .at;
        }
        let (c, tan) = centre_on(
            &supports,
            &mut uv,
            [o, o],
            start,
            start,
            station,
            scale,
            aim,
            &mut budget,
            &stop,
        )?;
        // past each coordinate's own rounding (four spacings of it)
        let gap = supports.iter().zip(uv).fold(0.0f64, |g, (s, foot)| {
            let m = s.surface().normal(foot, ABOVE).unwrap().as_vec() * s.side().sign();
            let off = (s.surface().point(foot) + m * o - c).to_array();
            off.iter().zip(c.to_array()).fold(g, |g, (d, ci)| {
                g.max(d.abs() - 4.0 * f64::EPSILON * ci.abs())
            })
        });
        Some((c, tan, gap))
    }

    /// [`plane_and_cylinder_centre`] with the plane y = 0 through the axis and the station
    /// normal to x: the centre (start.x, o, axis.z + sqrt((r + o)^2 - o^2)), its tangent x.
    /// Returns the centre's miss and the feet's gap.
    fn floor_and_cylinder_centre(
        axis: Point3,
        r: f64,
        o: f64,
        start: Point3,
        aim: f64,
    ) -> (f64, f64) {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let (c, tan, gap) = plane_and_cylinder_centre(axis, y, r, o, start, x, aim)
            .unwrap_or_else(|| panic!("{axis:?}: no centre"));
        assert!(tan.dot(x).abs() > 1.0 - 1e-12, "{axis:?}: {tan:?}");
        let truth = Point3::new(start.x, o, axis.z + ((r + o) * (r + o) - o * o).sqrt());
        ((c - truth).length(), gap)
    }

    /// Row PF5535: the centre corrector settles within its coordinates' rounding far from the
    /// origin. A ball of 1 between the plane y = 0 and a cylinder r 5 along x at height `z0`:
    /// centre (0, 1, z0 + sqrt 35). At z0 = 514 (an ulp 1.1e-13) the corrector used to cycle
    /// between neighbouring floats over the 1e-13 step it asked for and refuse; the pin's
    /// helix fillet (pt-859a93d35e74df8c) met that at z 284. The returned feet are the
    /// centre's own: each, moved out by 1, lands on it.
    #[test]
    fn a_centre_far_from_the_origin_settles_within_its_rounding() {
        for z0 in [0.0, 284.0, 514.0, 1e4] {
            let axis = Point3::new(0.0, 0.0, z0);
            let start = Point3::new(0.0, 1.1, z0 + 5.8);
            let (miss, gap) = floor_and_cylinder_centre(axis, 5.0, 1.0, start, 1e-9);
            assert!(miss < 1e-9, "z0 {z0}: centre off by {miss:e}");
            assert!(gap < 1e-9, "z0 {z0}: feet {gap:e} from the centre");
        }
    }

    /// Row PF5535: a coordinate the planes do not lean on gives the corrector no rounding to
    /// stop at. The same plane and cylinder, radius and both offsets 0.0002, moved 2^38 along
    /// the cylinder's axis: the centre (2^38, r, sqrt 3 r) varies only across the axis, where
    /// the floats are fine, so it is found exactly (a floor of four ulps of the centre's
    /// distance from the origin, 2.4e-4, accepted the first correction 1.9e-5 off). The
    /// accuracy asked, 1e-3, is one the coordinates there can hold: every stop is held to it
    /// with its feet's rounding counted (row PF5615), and the feet's x, 2^38, is known only to
    /// four of its spacings, 2.4e-4.
    #[test]
    fn a_centre_far_along_an_axis_it_does_not_lean_on_is_exact() {
        let (far, r) = (274_877_906_944.0, 0.0002); // 2^38
        let axis = Point3::new(far, 0.0, 0.0);
        let (miss, gap) = floor_and_cylinder_centre(axis, r, r, Point3::new(far, r, r), 1e-3);
        assert!(miss < 1e-18, "centre off by {miss:e}");
        assert!(gap < 1e-18, "feet {gap:e} from the centre");
        // the original fine request, 1e-9: held to it, or refused (review 1218zzB9)
        let y = Vec3::new(0.0, 1.0, 0.0);
        let start = Point3::new(far, r, r);
        let fine = plane_and_cylinder_centre(axis, y, r, r, start, Vec3::new(1.0, 0.0, 0.0), 1e-9);
        if let Some((c, _, _)) = fine {
            let truth = Point3::new(far, r, 3.0f64.sqrt() * r);
            let miss = (c - truth).length();
            assert!(miss <= 1e-9, "{c:?}: off by {miss:e} at 1e-9");
        }
    }

    /// Row PF5535 (review 1218zz44): a centre the corrector stops at by its coordinates'
    /// rounding comes with its own feet. The plane y = 0 and a cylinder r 2 along x at
    /// z = 2^38, both offsets 3, from four spacings of z (2^-14) above the centre
    /// (0, 3, 2^38 + 4): the correction lands on it, and the feet returned are its own, not
    /// those of the start (whose cylinder foot, moved out by 3, missed it by 1.2e-4). The
    /// caller's accuracy is one the coordinates there can hold, 1e-3 (four spacings of the
    /// centre's distance from the origin are 2.4e-4).
    #[test]
    fn a_centre_stopped_at_its_rounding_has_its_own_feet() {
        let z = 274_877_906_944.0; // 2^38
        let start = Point3::new(0.0, 3.0, z + 4.0 + 4.0 / 16_384.0);
        let axis = Point3::new(0.0, 0.0, z);
        let (miss, gap) = floor_and_cylinder_centre(axis, 2.0, 3.0, start, 1e-3);
        assert!(miss == 0.0, "centre off by {miss:e}");
        assert!(gap <= 0.0, "feet {gap:e} from the centre");
    }

    /// Row PF5535 (review 1218zz44): and its tangent from its own normals. The plane x = 0
    /// through a cylinder's axis along x at z = 2^36, the station plane normal to y; with
    /// u = 1/1024, radius 2u and both offsets 3u, from four spacings of z (2^-16) above the
    /// centre (3u, 3u, 2^36 + 4u). Its tangent is plane's normal x the cylinder's, (0, -0.8,
    /// 0.6); the start's normals, steps of the coarse z away, tilted it by 0.43 degrees. The
    /// accuracy, 1e-4, is one the coordinates there can hold (four spacings are 6.1e-5).
    #[test]
    fn a_centre_stopped_at_its_rounding_has_its_own_tangent() {
        let (z, u) = (68_719_476_736.0, 1.0 / 1024.0); // 2^36
        let start = Point3::new(3.0 * u, 3.0 * u, z + 4.0 * u + 4.0 / 65_536.0);
        let (c, tan, gap) = plane_and_cylinder_centre(
            Point3::new(0.0, 0.0, z),
            Vec3::new(1.0, 0.0, 0.0),
            2.0 * u,
            3.0 * u,
            start,
            Vec3::new(0.0, 1.0, 0.0),
            1e-4,
        )
        .expect("no centre");
        let miss = (c - Point3::new(3.0 * u, 3.0 * u, z + 4.0 * u)).length();
        assert!(miss == 0.0, "centre off by {miss:e}");
        assert!(gap <= 0.0, "feet {gap:e} from the centre");
        let off = (tan - Vec3::new(0.0, -0.8, 0.6)).length();
        assert!(off < 1e-15, "tangent {tan:?} off by {off:e}");
    }

    /// Row PF5535 (review 1218zz59): a centre stopped at its rounding is returned only where
    /// its coordinates can hold the caller's accuracy. The plane y = Z through a cylinder of
    /// radius `r` along x through (0, Z, Z), both offsets 3, the station normal to x, from
    /// `k` spacings `h` of z above (0, Z + 3, Z + 4). Checked independently of the corrector
    /// on the cylinder's own axis: the centre less the axis origin, across the axis, is
    /// `r + 3` long within `aim`. Refusal is allowed. The corrector used to return a centre
    /// 2.3e-5 (Z = 2^38) and 4.9e-9 (Z = 2^26) off at these accuracies, and at accuracy 0,
    /// where its cylinder foot moved out by 3 rounded back to the centre.
    #[test]
    fn a_centre_stopped_at_its_rounding_holds_the_callers_accuracy_or_is_refused() {
        // (Z, h, r, aim, k)
        let cases = [
            (274_877_906_944.0, 1.0 / 16_384.0, 2.001, 1e-5, 19.0), // 2^38
            (67_108_864.0, 1.0 / 67_108_864.0, 2.009, 1e-9, 754_593.0), // 2^26
        ];
        for (z, h, r, aim, k) in cases {
            for aim in [aim, 0.0] {
                let axis = Point3::new(0.0, z, z);
                let start = Point3::new(0.0, z + 3.0, z + 4.0 + k * h);
                let x = Vec3::new(1.0, 0.0, 0.0);
                let y = Vec3::new(0.0, 1.0, 0.0);
                let Some((c, _, _)) = plane_and_cylinder_centre(axis, y, r, 3.0, start, x, aim)
                else {
                    continue;
                };
                let (dy, dz) = (c.y - z, c.z - z);
                let miss = ((dy * dy + dz * dz).sqrt() - (r + 3.0)).abs();
                assert!(
                    miss <= aim,
                    "Z {z} aim {aim:e}: {c:?} off the cylinder by {miss:e}"
                );
            }
        }
    }

    /// Row PF5535 (review 1218zz84): a centre stopped at its rounding counts the rounding of
    /// its supports' own evaluation. A cylinder of radius 2^38 along x through
    /// (0, -164926743142.4, -219902323507.2) passes near (2048, 1024, 2048), where its
    /// point is the axis origin plus a radius-long vector: both 2^38 long, so the foot near
    /// the origin is known to about 6e-5, while the centre's own coordinates are fine. With a
    /// plane through 3 below the start, normal (1, 1/64, -1), both offsets 3, the station
    /// normal (0, 1, -0.875) and accuracy 1e-5, the corrector stopped at its rounding with a
    /// centre 1.22e-5 inside the cylinder's offset (exactly: its float gap read 2.9e-13). The
    /// accuracy cannot be established there, so the centre is refused; checked independently
    /// in exact arithmetic on the stored floats: the centre's distance from the axis, less
    /// `r + 3`, within the accuracy wherever one is returned.
    #[test]
    fn a_centre_stopped_at_its_rounding_counts_its_supports_evaluation() {
        use scx_num::expansion::Expansion;
        let (r, o, aim) = (274_877_906_944.0, 3.0, 1e-5); // 2^38
        let axis = Point3::new(0.0, -164_926_743_142.4, -219_902_323_507.2);
        let start = Point3::new(2048.0, 1_025.799_969_482_421_9, 2050.4);
        let m = Vec3::new(1.0, 1.0 / 64.0, -1.0)
            .normalized()
            .unwrap()
            .as_vec();
        let plane = Frame::new(start - m * o, m, Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let station = Vec3::new(0.0, 1.0, -0.875);
        let got = centre_off_plane_and_cylinder(plane, axis, r, o, start, station, 1.0, aim);
        if let Some((c, _, _)) = got {
            // (cy - ay)^2 + (cz - az)^2 - (r + 3)^2, exactly, over about 2 (r + 3)
            let (dy, dz) = (
                Expansion::difference(c.y, axis.y),
                Expansion::difference(c.z, axis.z),
            );
            let ro = Expansion::of(r).add(&Expansion::of(o));
            let e = dy.mul(&dy).add(&dz.mul(&dz)).sub(&ro.mul(&ro));
            let miss = e.enclosure().mag() / (2.0 * (r + o));
            assert!(miss <= aim, "{c:?} off the cylinder's offset by {miss:e}");
        }
        assert!(
            got.is_none(),
            "{got:?}: a centre the coordinates cannot hold to {aim:e}"
        );
    }

    /// The nonrational degree (5, 5) NURBS of [`offset_foot_holds`]'s tests: a 6x6 net,
    /// control `(1e5 i, 1e5 j, z)` at `(i, j)`, on single Bezier knots over `[0, 1]`: the
    /// plane at height `z`.
    fn flat_quintic_net(z: f64) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let knots = || KnotVector::new(5, [[0.0; 6], [1.0; 6]].concat()).unwrap();
        let points = (0..6)
            .flat_map(|i| (0..6).map(move |j| [1e5 * f64::from(i), 1e5 * f64::from(j), z]))
            .collect();
        let net = Net::new(6, 6, points).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// Row PF5535 (review 1218zz99): the rounding stop's test measures the support's box from
    /// the evaluated foot, which may lie outside it. The quintic net flat at z = 1e10
    /// (`flat_quintic_net`) at uv (2260/8001, 971/8001): its box is exact in z (the control
    /// hull clips it to [1e10, 1e10]; diagonal ~5e-9), but the tensor sums evaluate the foot
    /// about six spacings above it, 1.1e-5 off the plane. A corner set at that foot moved out
    /// by 1 along +z read within its coordinates' rounding (8.9e-6) against an accuracy of
    /// 1e-5 under the box's diagonal, but is off the true offset z = 1e10 + 1 by more than the
    /// accuracy: refused. A control: the same net at z = 0, where the foot is in its box and
    /// the coordinates are fine, holds.
    #[test]
    fn a_rounding_stop_measures_its_supports_box_from_the_evaluated_foot() {
        let aim = 1e-5;
        let at = Point2::new(2260.0 / 8001.0, 971.0 / 8001.0);
        let read = |z: f64| {
            let s = flat_quintic_net(z);
            let f = s.point(at);
            let m = s.normal(at, ABOVE).unwrap().as_vec() * Side::Front.sign();
            let held_in = s.box_over(Extent2d::from_point(at).unwrap()).unwrap();
            let x = f + m;
            let floor = 4.0 * f64::EPSILON * (x - Point3::ORIGIN).length();
            (f, m, held_in, x, floor)
        };
        let (f, m, held_in, x, floor) = read(1e10);
        assert_eq!((held_in.z_min(), held_in.z_max()), (1e10, 1e10));
        let diagonal = (held_in.max() - held_in.min()).length();
        // the hole the box's own diagonal left: the old test accepted this corner
        assert!(((f + m) - x).length() + floor.max(diagonal) <= aim, "{f:?}");
        // exactly (both near 1e10, the difference of the floats is exact): the corner's
        // miss of the true offset plane z = 1e10 + 1
        let miss = (x.z - (1e10 + 1.0)).abs();
        assert!(miss > aim, "{x:?}: the corner misses by {miss:e}");
        assert!(
            !offset_foot_holds(f, held_in, x, m, 1.0, [None, None], floor, aim),
            "{x:?}: accepted {miss:e} off at {aim:e}"
        );
        let (f, m, held_in, x, floor) = read(0.0);
        assert!(
            offset_foot_holds(f, held_in, x, m, 1.0, [None, None], floor, aim),
            "{f:?} in {held_in:?}: a fine corner refused"
        );
    }

    /// A ball of 0.1 in the corner of the floor and a wall, its foot on the floor the first
    /// rail: `(t, 0.9)` along a plane wall, or `0.9` at the angle `t` inside a round one.
    fn cornered(round: bool) -> (Blend, fn(f64) -> [Point2; 2]) {
        use scx_curve::{Circle, Line, Line2};
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector2d::Vec2;
        use scx_surface::{Cylinder, Plane};
        let mm = Length::from_mm;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let at = Point3::new(0.0, 1.0, 0.0);
        let (wall, side, spine, seed): (_, _, _, fn(f64) -> [Point2; 2]) = if round {
            (
                Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap()),
                Side::Back,
                Curve::Circle(Circle::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap()),
                |t| {
                    let (s, c) = fmath::sin_cos(t);
                    [Point2::new(0.9 * c, 0.9 * s), Point2::new(t, 0.1)]
                },
            )
        } else {
            let f = Frame::new(at, Vec3::new(0.0, -1.0, 0.0), x).unwrap();
            (
                Surface::Plane(Plane::new(f)),
                Side::Front,
                Curve::Line(Line::new(at, x).unwrap()),
                |t| [Point2::new(t, 0.9), Point2::new(t, 0.1)],
            )
        };
        let on = |s: Surface, side: Side| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), side, Curve2::Line(rail))
        };
        let blend = Blend::new(
            [
                on(Surface::Plane(Plane::new(Frame::WORLD)), Side::Front),
                on(wall, side),
            ],
            spine,
            DefSize::Constant(mm(0.1)),
            Section::Circle,
        )
        .unwrap();
        (blend, seed)
    }

    /// The middle of a piece solved from the near end becomes the far
    /// station on a retry in either direction. A fresh solve on the half
    /// gives the same enclosure and charges the same work.
    #[test]
    fn halving_a_fold_piece_keeps_the_centre_and_work() {
        let (blend, seed) = cornered(true);
        let t = 0.5;
        let first = blend.station_from(t, seed(t)).unwrap();
        for dir in [-1.0, 1.0] {
            let piece = |h: f64| {
                let far = t + dir * h;
                [t.min(far), t.max(far)]
            };
            let mut retry = centre_over_piece(&blend, &first);
            let mut budget = Budget::unlimited();
            let _ = retry(piece(0.03125), t, &mut budget).unwrap();
            let before = budget.used();
            let half = piece(0.015625);
            let got = retry(half, t, &mut budget).unwrap().unwrap();
            let mut fresh = Budget::unlimited();
            let want = centre_over_piece(&blend, &first)(half, t, &mut fresh)
                .unwrap()
                .unwrap();
            assert_eq!(got, want);
            assert_eq!(budget.used() - before, fresh.used());
        }
    }

    /// A prism on `outline`, and its face whose parameters are the outline's plane's.
    fn floor(outline: &[[f64; 2]]) -> (Brep, FaceId) {
        floor_from(outline, 0.0)
    }

    /// [`floor`], the prism from `z = lo` to `lo + 1`.
    fn floor_from(outline: &[[f64; 2]], lo: f64) -> (Brep, FaceId) {
        use scx_num::frame::Frame;
        use scx_planar::{Region, Segment};
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let p = |i: usize| {
            let [x, y] = outline[i % outline.len()];
            Point2::new(x, y)
        };
        let sides = (0..outline.len())
            .map(|i| Segment::line(p(i), p(i + 1)))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(lo), Length::from_mm(lo + 1.0));
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| {
                let q = f.surface().point(Point2::new(0.25, 0.5));
                matches!(f.surface(), Surface::Plane(_))
                    && (q.x - 0.25).abs() + (q.y - 0.5).abs() < 1e-12
            })
            .unwrap()
            .id();
        (body, face)
    }

    /// The bracket of the floor rail's exit in `[from, to]`, proved as the search promises:
    /// its ends' feet within the tolerance, the far one off the face; and the stations solved.
    fn bracketed(t: &Tracer<'_>, seed: fn(f64) -> [Point2; 2], span: [f64; 2]) -> ([f64; 2], u64) {
        let station = |at: f64| t.blend.station_from(at, seed(at)).unwrap();
        let [from, to] = span;
        let [a, b] = [(from, Approach::Above), (to, Approach::Below)]
            .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
        let mut budget = Budget::unlimited();
        let (got, end) = t
            .bracket(0, &a, &b, from, to, station(to), &mut budget, &Stop::new())
            .unwrap();
        assert_eq!(end.t(), got[1]);
        assert!(
            got[0] >= from && got[0] <= got[1] && got[1] <= to,
            "{got:?}"
        );
        assert!(station(got[0]).feet()[0].distance(end.feet()[0]) <= t.tol);
        assert_eq!(t.point_side(0, end.uv()[0]).unwrap(), UvSide::Outside);
        (got, budget.used())
    }

    /// The bracket halving alone finds, every half solved.
    fn halved(t: &Tracer<'_>, seed: fn(f64) -> [Point2; 2], span: [f64; 2]) -> [f64; 2] {
        let station = |at: f64| t.blend.station_from(at, seed(at)).unwrap();
        let [mut lo, mut hi] = span;
        while station(lo).feet()[0].distance(station(hi).feet()[0]) > t.tol {
            let m = 0.5 * (lo + hi);
            if t.point_side(0, station(m).uv()[0]).unwrap() == UvSide::Outside {
                hi = m;
            } else {
                lo = m;
            }
        }
        [lo, hi]
    }

    /// A rail that leaves its face into a slot, comes back and leaves again at the face's end,
    /// all in one bracket: the exit found is the one halving finds, to the last digit, and
    /// never the way back in.
    #[test]
    fn a_bracket_over_a_slot_ends_where_the_rail_leaves_the_face() {
        let (mut slot_found, mut end_found) = (0, 0);
        for round in [false, true] {
            let (blend, seed) = cornered(round);
            for wide in [0.3, 0.05, 0.002] {
                for k in 0..12 {
                    // along x: the slot from `s` to `s + wide`, then the face's end
                    let s = 0.31 + 0.03 * f64::from(k);
                    let (outline, span, exits): (Vec<[f64; 2]>, _, _) = if round {
                        // the angle runs against x: the slot is left at its far side first
                        let angle = |x: f64| fmath::acos(x / 0.9);
                        (
                            vec![
                                [0.2, 0.0],
                                [2.0, 0.0],
                                [2.0, 2.0],
                                [s + wide, 2.0],
                                [s + wide, 0.1],
                                [s, 0.1],
                                [s, 2.0],
                                [0.2, 2.0],
                            ],
                            [0.2, 1.55],
                            [angle(s + wide), angle(s), angle(0.2)],
                        )
                    } else {
                        (
                            vec![
                                [0.0, 0.0],
                                [1.5, 0.0],
                                [1.5, 2.0],
                                [s + wide, 2.0],
                                [s + wide, 0.1],
                                [s, 0.1],
                                [s, 2.0],
                                [0.0, 2.0],
                            ],
                            [0.1, 1.7],
                            [s, s + wide, 1.5],
                        )
                    };
                    let (body, face) = floor(&outline);
                    let t = bare(&body, face, blend.clone());
                    let (got, solved) = bracketed(&t, seed, span);
                    let [out, back, end] = exits;
                    let holds = |x: f64| got[0] - 1e-9 <= x && x <= got[1] + 1e-9;
                    assert!(holds(out) || holds(end), "{got:?} of {exits:?}");
                    assert!(!holds(back), "{got:?} of {exits:?}");
                    assert_eq!(got, halved(&t, seed, span));
                    slot_found += usize::from(holds(out));
                    end_found += usize::from(holds(end));
                    assert!(solved <= 10, "{solved} stations");
                }
            }
        }
        assert!(slot_found > 0 && end_found > 0);
    }

    /// A rail along its face's side within the tolerance: crossing it at a slope of 1e-6, off
    /// it by a hair the whole way, and on it to the last digit. The search ends, where halving
    /// ends.
    #[test]
    fn a_bracket_along_the_faces_side_ends() {
        let (blend, seed) = cornered(false);
        let span = [1.0, 9.0];
        for tilt in [5e-6, 5e-8, 5e-10] {
            for x in [2.0, 5.1, 8.7] {
                // the side falls past the rail at `x`
                let side = |at: f64| 0.9 + tilt * (x - at);
                let (body, face) = floor(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, side(10.0)],
                    [0.0, side(0.0)],
                ]);
                let t = bare(&body, face, blend.clone());
                let (got, _) = bracketed(&t, seed, span);
                assert_eq!(got, halved(&t, seed, span));
                // a side known to 1e-15 is met to that over the slope
                let off = 1e-14 / tilt;
                assert!(
                    got[0] - off <= x && x <= got[1] + off,
                    "{got:?}, {x} at {tilt}"
                );
            }
        }
        for (below, ends) in [(1e-6, true), (1e-9, true), (0.0, false)] {
            let y = 0.9 - below;
            let (body, face) = floor(&[[0.0, 0.0], [10.0, 0.0], [10.0, y], [0.0, y]]);
            let t = bare(&body, face, blend.clone());
            if ends {
                // off its face from the start
                let (got, _) = bracketed(&t, seed, span);
                assert!(got[0] == span[0], "{got:?}");
            } else {
                let station = |at: f64| blend.station_from(at, seed(at)).unwrap();
                let [a, b] = [(1.0, Approach::Above), (9.0, Approach::Below)]
                    .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
                let mut budget = Budget::unlimited();
                let got = t.bracket(0, &a, &b, 1.0, 9.0, station(9.0), &mut budget, &Stop::new());
                // never proved off its face: halved to the last digit of the span's end
                let (got, _) = got.unwrap();
                assert!(got[1] == 9.0 && got[0] > 9.0 - 1e-14, "{got:?}");
                assert!(budget.used() <= 65);
            }
        }
    }

    /// The grazing rule where the exit search's cells are proved off the face (row `PF2434`):
    /// a slot cut into the floor's far side `d` past the rail (at `y = 0.9`, the tracer's
    /// tolerance `1e-4`) over `x` in `[0.45, 0.85]`, wide enough that the search's cell over
    /// `[0.5, 0.7]` is proved outside. Within the tolerance the rail's feet are held and it comes back on: no exit.
    /// Past it the rail leaves at the slot's near side.
    #[test]
    fn a_cell_off_the_face_within_the_tolerance_is_held() {
        let (blend, seed) = cornered(false);
        let station = |at: f64| blend.station_from(at, seed(at)).unwrap();
        let stop = Stop::default();
        let exit = |d: f64| {
            let y = 0.9 - d;
            // the prism's top at `z = 0`, where the floor's rail runs: its edges are where the
            // feet are read against them
            let (body, face) = floor_from(
                &[
                    [0.0, 0.0],
                    [2.0, 0.0],
                    [2.0, 2.0],
                    [0.85, 2.0],
                    [0.85, y],
                    [0.45, y],
                    [0.45, 2.0],
                    [0.0, 2.0],
                ],
                -1.0,
            );
            let mut t = bare(&body, face, blend.clone());
            t.tol = 1e-4;
            // the run's edge: the floor's side along `y = 0`
            let y0 = |p: Point3| p.z == 0.0 && p.y == 0.0;
            t.edge = body
                .edges()
                .find(|e| y0(e.start().point()) && y0(e.end().point()))
                .unwrap()
                .id();
            let [a, b] = [(0.1, Approach::Above), (1.7, Approach::Below)]
                .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
            let span = t.span(&a, &b).unwrap();
            // the slot's cell, proved off the face
            let cell = t.blend.rail_cells(&a, &b, [0.5, 0.7]).unwrap()[0];
            assert_eq!(t.cell_side(0, cell).unwrap(), UvSide::Outside, "{d}");
            let mut budget = Budget::unlimited();
            t.exit(0, &a, &b, &span, 1.0, &mut budget, &stop).unwrap()
        };
        for d in [5e-6, 2e-5, 5e-5, 9e-5] {
            assert!(exit(d).is_none(), "a dip of {d} is a touch");
        }
        for d in [3e-4, 1e-3] {
            let (got, _) = exit(d).expect("left");
            assert!(
                got[0] <= 0.45 && 0.45 <= got[1] && got[1] - got[0] <= 1e-4,
                "{d}: {got:?}"
            );
        }
    }

    /// The decision site `ExitSamples` (row PF4301): the exit search's Sample arm, its feet
    /// read at the span's quarters and end ([`Tracer::sampled_exit`]), finds the exits the
    /// certified search's proved cells find, on the slot of
    /// [`a_cell_off_the_face_within_the_tolerance_is_held`]: a dip within the tolerance is held
    /// (no exit) at less cost, a deeper one the exit at the slot's near side, the certified
    /// search's own bracket (row PF4353).
    #[test]
    fn sampled_exits_meet_the_certified_ones() {
        let (blend, seed) = cornered(false);
        let station = |at: f64| blend.station_from(at, seed(at)).unwrap();
        let stop = Stop::default();
        let exit = |d: f64, exits: Option<Owed>| {
            let y = 0.9 - d;
            let (body, face) = floor_from(
                &[
                    [0.0, 0.0],
                    [2.0, 0.0],
                    [2.0, 2.0],
                    [0.85, 2.0],
                    [0.85, y],
                    [0.45, y],
                    [0.45, 2.0],
                    [0.0, 2.0],
                ],
                -1.0,
            );
            let mut t = bare(&body, face, blend.clone());
            t.tol = 1e-4;
            t.exits = exits;
            let y0 = |p: Point3| p.z == 0.0 && p.y == 0.0;
            t.edge = body
                .edges()
                .find(|e| y0(e.start().point()) && y0(e.end().point()))
                .unwrap()
                .id();
            let [a, b] = [(0.1, Approach::Above), (1.7, Approach::Below)]
                .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
            let span = t.span(&a, &b).unwrap();
            let mut budget = Budget::unlimited();
            let got = t.exit(0, &a, &b, &span, 1.0, &mut budget, &stop).unwrap();
            (got.map(|(bracket, _)| bracket), budget.used())
        };
        for d in [5e-6, 9e-5, 3e-4, 1e-3, 0.1] {
            let (proved, proved_cost) = exit(d, None);
            let (sampled, sampled_cost) = exit(d, Some(Owed::ExitSamples));
            assert_eq!(proved.is_some(), sampled.is_some(), "{d}");
            if let (Some(p), Some(s)) = (proved, sampled) {
                assert!(
                    s[0] <= 0.45 && 0.45 <= s[1] && s[1] - s[0] <= 1e-4,
                    "{d}: {s:?}"
                );
                assert!(p[0] <= 0.45 && 0.45 <= p[1], "{d}: {p:?}");
            }
            // the exit itself is the certified search's over the quarter it is in (row
            // PF4353), at the whole span's cell depth: the same bracket; the samples save
            // the cells on the spans a rail stays on its face over, nearly all of them
            if proved.is_some() {
                assert_eq!(sampled, proved, "{d}");
            } else {
                assert!(
                    sampled_cost <= proved_cost,
                    "{d}: {sampled_cost} > {proved_cost}"
                );
            }
        }
    }

    /// Toward a vanishing end a rail that crosses the run's own edge has not left its face
    /// while it stays within the edge's accuracy: here the zone, as the edge records none. One
    /// further out has, and so has one that crosses the edge at a slope, or another edge.
    #[test]
    fn a_rail_within_its_own_edges_accuracy_has_not_left_its_face() {
        let (blend, seed) = cornered(false);
        let station = |at: f64| blend.station_from(at, seed(at)).unwrap();
        let stop = Stop::default();
        // the face's side falls from 3e-5 past the rail at x = 1 to `past` short of it at 5
        let leaves = |past: f64, other: bool| {
            let side = |x: f64| 0.9 + 3e-5 - (3e-5 + past) * (x - 1.0) / 4.0;
            let (body, face) = floor(&[[0.0, 0.0], [6.0, 0.0], [6.0, side(6.0)], [0.0, side(0.0)]]);
            let zone = body.resolution().zone().mm();
            // the edge of the prism's end at z = 0, where the floor's rail runs
            let along = |y: [f64; 2]| {
                let on = |p: Point3| p.z == 0.0 && y[0] < p.y && p.y < y[1];
                let mut edges = body.edges();
                let e = edges.find(|e| on(e.start().point()) && on(e.end().point()));
                e.unwrap().id()
            };
            let mut t = bare(&body, face, blend.clone());
            t.edge = along(if other { [-0.5, 0.5] } else { [0.5, 1.5] });
            let own = Own::new(&body, t.edge, &stop).unwrap();
            assert_eq!(own.accuracy, zone);
            let [a, b] = [(1.0, Approach::Above), (5.0, Approach::Below)]
                .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
            let span = t.span(&a, &b).unwrap();
            let mut budget = Budget::unlimited();
            let exit = t.exit(0, &a, &b, &span, 1.0, &mut budget, &stop).unwrap();
            assert!(exit.is_some(), "crosses at {past}");
            t.exits_past(&own, 0, &a, &b, &span, 1.0, &mut budget, &stop)
                .unwrap()
        };
        let zone = scx_brep::Document::default().resolution().zone().mm();
        assert!(!leaves(0.86 * zone, false));
        assert!(!leaves(0.99 * zone, false));
        assert!(leaves(1.01 * zone, false));
        assert!(leaves(0.1, false));
        // the same crossing of an edge that is not the run's own
        assert!(leaves(1.01 * zone, true));
    }

    /// A ball of 0.1 rolling on a plane about a round wall. Inside a cylinder of 1 the rail
    /// goes all the way round: a step of most of a turn is not certified as asked, and its
    /// shorter one is. Outside a sphere of 1 whose centre is as high as the ball's, the
    /// ball's centre runs on the circle of 1.1, and the planes `x = t` past it hold no
    /// station: the steps shorten up to there and the last is refused.
    #[test]
    fn a_step_too_long_is_shortened_and_a_rail_that_runs_out_is_refused() {
        use scx_curve::{Circle, Line, Line2};
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector2d::Vec2;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_surface::{Cylinder, Plane, Sphere};
        let mm = Length::from_mm;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let body = scx_testkit::bodies::made::cylinder(
            &Frame::WORLD,
            mm(1.0),
            mm(1.0),
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let face = body.faces().next().unwrap().id();
        let tracer = |wall: Surface, side: Side, spine: Curve| {
            let on = |s: Surface, side: Side| {
                let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
                Support::new(Arc::new(s), side, Curve2::Line(rail))
            };
            let floor = Surface::Plane(Plane::new(Frame::WORLD));
            let blend = Blend::new(
                [on(floor, Side::Front), on(wall, side)],
                spine,
                DefSize::Constant(mm(0.1)),
                Section::Circle,
            )
            .unwrap();
            bare(&body, face, blend)
        };
        let knot = |t: &Tracer<'_>, at: f64, seed: [Point2; 2]| {
            t.rail_knot(&t.blend.station_from(at, seed).unwrap(), Approach::Above)
                .unwrap()
        };
        // within the tolerance, or no longer than the step the rows as they are allow
        let kept = |t: &Tracer<'_>, cur: &RailKnot, (next, span): &(RailKnot, RailSpan)| {
            let least = CONTRACTION / cur.row_rate();
            worst(span) <= t.tol || next.t() - cur.t() <= least * (1.0 + 1e-12) + f64::EPSILON
        };
        let mut budget = Budget::unlimited();

        let wall = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        let round = Circle::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        let t = tracer(Surface::Cylinder(wall), Side::Back, Curve::Circle(round));
        let (s, c) = fmath::sin_cos(1.0);
        let start = knot(
            &t,
            1.0,
            [Point2::new(0.9 * c, 0.9 * s), Point2::new(1.0, 0.1)],
        );
        assert!(t.knot_at_once(&start, 4.5, &mut budget).is_err());
        let next = t.knot_at(&start, 4.5, &mut budget).unwrap();
        assert!(next.0.t() > 1.0 && next.0.t() < 4.5, "{}", next.0.t());
        assert!(kept(&t, &start, &next));
        // a step over the wall's quarter turn is aimed to end on it, where the parameter
        // changes formula, and one that starts there or ends short of it is as asked
        let quarter = core::f64::consts::FRAC_PI_2;
        let aimed = t.up_to_a_break(&start, 2.0, 10.0, &mut budget).unwrap();
        assert!((aimed - quarter).abs() < 1e-8, "{aimed}");
        let mut on = start;
        while on.t() < aimed {
            on = t.knot_at(&on, aimed, &mut budget).unwrap().0;
        }
        assert_eq!(t.up_to_a_break(&on, 2.0, 10.0, &mut budget).unwrap(), 2.0);
        assert_eq!(
            t.up_to_a_break(&start, 1.5, 10.0, &mut budget).unwrap(),
            1.5
        );

        // a step whose bound is just over the tolerance is shortened by a little, not halved:
        // the half step's bound lets the next one double, which is over again, and so on,
        // two tries to each half step
        let mut t = t;
        let (s, c) = fmath::sin_cos(0.1);
        let mut cur = knot(
            &t,
            0.1,
            [Point2::new(0.9 * c, 0.9 * s), Point2::new(0.1, 0.1)],
        );
        let h = 2.0 * CONTRACTION / cur.row_rate();
        let one = budget.used();
        let (_, span) = t.knot_at_once(&cur, 0.1 + h, &mut budget).unwrap();
        let one = budget.used() - one;
        t.tol = worst(&span) / 1.1;
        let (mut next, mut steps, before) = (h, 0, budget.used());
        while cur.t() < 0.1 + 8.0 * h {
            let (k, span) = t.knot_at(&cur, cur.t() + next, &mut budget).unwrap();
            assert!(worst(&span) <= t.tol);
            next = grow(AIM * t.tol, Last::of(&span, next, false));
            cur = k;
            steps += 1;
        }
        let tries = (budget.used() - before) / one;
        assert!(
            steps <= 10 && tries <= 18,
            "{steps} steps, {tries} tries for 8 even steps"
        );

        // towards a knot of the spine the steps are even and none is a sliver, and a knot past
        // the march's limit is not met; where the spine turns there by more than the
        // tolerance no step gets past it
        let floor = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
        ));
        let kinked = |slope: f64| {
            let points = vec![[0.0, 0.11, 0.1], [1.0, 0.11, 0.1], [2.0, 0.11 + slope, 0.1]];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
            let spine = NurbsCurve::new(knots, points, None).unwrap();
            tracer(floor.clone(), Side::Front, Curve::Nurbs(Arc::new(spine)))
        };
        let t = kinked(1e-4);
        let to = |h: f64, limit: f64| t.towards_spine_knot(0.0, h, limit, false);
        for (h, step) in [(1.5, 1.0), (0.95, 1.0), (0.8, 0.5), (0.3, 0.25), (0.1, 0.1)] {
            assert!((to(h, 2.0) - step).abs() < 1e-15, "{h}: {}", to(h, 2.0));
        }
        assert_eq!(to(0.95, 0.97), 0.95);
        let start = |t: &Tracer<'_>| knot(t, 0.9, [Point2::new(0.9, 0.1), Point2::new(0.9, -0.1)]);
        assert!(t.knot_at(&start(&t), 1.0, &mut budget).is_ok());
        // the feet jump by a hundredth of the slope here
        for (part, over) in [(0.99, false), (1.01, true), (200.0, true)] {
            let want = part * t.tol;
            let k = kinked(100.0 * want);
            let got = k.knot_at(&start(&k), 1.0, &mut budget);
            assert_eq!(got.is_err(), over, "{part}");
            if let Err(e) = got {
                assert!(matches!(
                    e,
                    TraceError::Rail {
                        cause: RailError::SpineKink { t: 1.0, jump },
                        ..
                    } if (jump - want).abs() < 1e-3 * want
                ));
            }
        }

        // row PF2345: a step that ends at a knot of the spine passes over a formula's line
        // within the clearance of the knot, as it does one within it of its start, and does
        // not leave a sliver from the line to the knot; one further off is still aimed at.
        // The spine is the wall's foot circle as a rational quadratic, its knot at the
        // quarter turn turned on by `delta` past the wall's quarter line
        let quartered = |delta: f64| {
            let w = core::f64::consts::FRAC_1_SQRT_2;
            let (s, c) = fmath::sin_cos(delta);
            let on = |[x, y]: [f64; 2]| [c * x - s * y, s * x + c * y, 0.0];
            let points = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
            let spine = NurbsCurve::new(
                knots,
                points.map(on).to_vec(),
                Some(vec![1.0, w, 1.0, w, 1.0]),
            )
            .unwrap();
            let wall = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
            tracer(
                Surface::Cylinder(wall),
                Side::Back,
                Curve::Nurbs(Arc::new(spine)),
            )
        };
        for (delta, passed) in [(1e-11, true), (1e-12, true), (1e-6, false)] {
            let t = quartered(delta);
            assert!(t.blend.at_spine_knot(1.0));
            // the quadratic's middle is its quarter's: an eighth turn on
            let (s, c) = fmath::sin_cos(core::f64::consts::FRAC_PI_4 + delta);
            let seed = [
                Point2::new(0.9 * c, 0.9 * s),
                Point2::new(core::f64::consts::FRAC_PI_4 + delta, 0.1),
            ];
            let start = knot(&t, 0.5, seed);
            let aimed = t.up_to_a_break(&start, 1.5, 10.0, &mut budget).unwrap();
            if passed {
                assert_eq!(aimed, 1.0, "{delta}");
            } else {
                assert!(aimed < 1.0 && aimed > 1.0 - 2.0 * delta, "{delta}: {aimed}");
            }
        }

        let up = Frame::new(Point3::new(0.0, 0.0, 0.1), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let ball = Sphere::new(up, mm(1.0), Sense::Forward).unwrap();
        let line = Line::new(Point3::ORIGIN, x).unwrap();
        let t = tracer(Surface::Sphere(ball), Side::Front, Curve::Line(line));
        let y = (1.21_f64 - 0.25).sqrt();
        // a sphere's parameters run over [0, 1]: the turn, and half way between its poles
        let turn = fmath::atan2(y, 0.5) / core::f64::consts::TAU;
        let mut cur = knot(&t, 0.5, [Point2::new(0.5, y), Point2::new(turn, 0.5)]);
        let mut steps = 0;
        while let Ok(next) = t.knot_at(&cur, 1.5, &mut budget) {
            let at = next.0.t();
            assert!(at > cur.t() && at < 1.1, "{at}");
            assert!(kept(&t, &cur, &next), "{at} from {}", cur.t());
            cur = next.0;
            steps += 1;
            assert!(steps < 500, "no end by {}", cur.t());
        }
        assert!(cur.t() > 1.0, "{} after {steps}", cur.t());
    }

    /// A cylinder's body, whose ids [`straight`]'s tracer names.
    fn a_cylinder() -> Brep {
        let one = Length::from_mm(1.0);
        scx_testkit::bodies::made::cylinder(&Frame::WORLD, one, one, &scx_brep::Document::default())
            .unwrap()
            .body
    }

    /// A round of radius 0.1 between two planes along `x`, its straight spine in two pieces.
    fn straight(body: &Brep) -> Tracer<'_> {
        use scx_curve::Line2;
        use scx_num::frame::Frame;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_surface::Plane;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let face = body.faces().next().unwrap().id();
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let floor = Surface::Plane(Plane::new(Frame::WORLD));
        let wall = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
        ));
        // a straight spine in two pieces, its knot at 1
        let points = vec![[0.0, 0.1, 0.1], [1.0, 0.1, 0.1], [2.0, 0.1, 0.1]];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let spine = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let blend = Blend::new(
            [on(floor), on(wall)],
            spine,
            DefSize::Constant(Length::from_mm(0.1)),
            Section::Circle,
        )
        .unwrap();
        bare(body, face, blend)
    }

    fn straight_knot(t: &Tracer<'_>, t0: f64) -> RailKnot {
        let seed = [Point2::new(t0, 0.1), Point2::new(t0, -0.1)];
        let st = t.blend.station_from(t0, seed).unwrap();
        t.rail_knot(&st, Approach::Below).unwrap()
    }

    /// Row `PF6332` (t2 1222fQ): a later span kept because its bound is wider than it is long
    /// answers for no try but one that says nothing more: where the budget ends in the next
    /// try, a stop, a turned wedge, a knot line or a spine's kink comes out as itself. The span
    /// is so short that its bound is the proof's rounding, and a shorter one's is no less.
    #[test]
    fn a_kept_span_does_not_answer_for_a_hard_error() {
        let body = a_cylinder();
        let mut t = straight(&body);
        t.tol = 0.0;
        let cur = straight_knot(&t, 1e-6);
        let t1 = cur.t() + 1e-18;
        let mut all = Budget::unlimited();
        let kept = t.knot_at_once(&cur, t1, &mut all).unwrap();
        let one = all.used();
        assert!(worst(&kept.1) > reach(&cur, &kept.0));
        for limit in 0..2 * one {
            let got = t.knot_aimed(&cur, t1, false, &mut Budget::new(limit));
            assert_eq!(got, Err(TraceError::Exhausted(Exhausted { limit })));
        }
        let mut two = Budget::new(2 * one);
        assert_eq!(t.knot_aimed(&cur, t1, false, &mut two), Ok(kept));

        let (edge, at) = (t.edge, [cur.t(), t1]);
        let rail = |cause| TraceError::Rail { edge, cause };
        let wedge = |turns| TraceError::LeavesWedge { edge, t: at, turns };
        // the kept span, then `err` at every shorter try
        let then = |err: TraceError| {
            let mut tries = 0;
            let got = t.aimed(&cur, t1, false, |_| {
                tries += 1;
                if tries == 1 { Ok(kept) } else { Err(err) }
            });
            (got, tries)
        };
        for hard in [
            TraceError::Exhausted(Exhausted { limit: one }),
            TraceError::Stopped,
            wedge(true),
            rail(RailError::KnotLine { t: at }),
            rail(RailError::SpineKink { t: t1, jump: 1.0 }),
            rail(RailError::Order { t: at }),
            TraceError::Folds { edge, t: t1 },
        ] {
            assert_eq!(then(hard), (Err(hard), 2));
        }
        let station = |cause| TraceError::Station { edge, cause };
        for open in [
            rail(RailError::NoBox { t: at }),
            rail(RailError::Branch { t: at }),
            rail(RailError::NoSeries { t: at, past: false }),
            station(StationError::Undecided {
                t: t1,
                residual: None,
            }),
            station(StationError::NotEnclosed { t: t1, support: 0 }),
        ] {
            assert_eq!(then(open), (Ok(kept), 2));
        }
        assert_eq!(then(wedge(false)).0, Ok(kept));

        // a step past the least one that is proved to turn over is cut, as the rails may end
        // short of the turn; where no shorter one is proved the turn is the answer
        let far = cur.t() + 4.0 * CONTRACTION / cur.row_rate();
        let turn = |short: Tried| {
            let mut tries = 0;
            t.aimed(&cur, far, false, |_| {
                tries += 1;
                if tries == 1 { Err(wedge(true)) } else { short }
            })
        };
        assert_eq!(turn(Err(wedge(false))), Err(wedge(true)));
        assert_eq!(turn(Ok(kept)), Ok(kept));
    }

    /// Row `PF6332` (t2 1222fQ): a march on past the edge's end that spends its budget says so,
    /// wherever it does: it is not read as the rails running out there.
    #[test]
    fn a_march_past_the_edges_end_passes_on_a_spent_budget() {
        let body = a_cylinder();
        let mut t = straight(&body);
        t.edge_t = [0.0, 0.5];
        let (k0, stop) = (straight_knot(&t, 0.4), Stop::new());
        let march = |budget: &mut Budget| {
            t.march(&k0, 1.0, 2.0, None, false, budget, &stop)
                .map(|leg| (leg.spans.len(), leg.out))
        };
        let mut all = Budget::unlimited();
        assert!(march(&mut all).is_ok());
        for limit in 0..all.used() {
            let got = march(&mut Budget::new(limit));
            assert_eq!(got, Err(TraceError::Exhausted(Exhausted { limit })));
        }
    }

    /// A ball of 1 on the plane z = 0, outside the cylinder of 1 about (4, 0), its planes
    /// through the z axis: its centre goes round (4, 0) at 2, so the planes turn tangent to
    /// its path at 30 degrees either side of x (a limit point of the sections). The wall is
    /// held as a NURBS surface with a knot line more at each of `lines`, of its parameter.
    fn round_a_post<'a>(body: &'a Brep, lines: &[f64], sampled: Option<Owed>) -> Tracer<'a> {
        use scx_curve::{Circle, Line2};
        use scx_num::frame::Sense;
        use scx_surface::{Cylinder, Plane};
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let mm = Length::from_mm;
        let axis = Frame::new(Point3::new(4.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        // from 100 to 260 degrees, its own line at 180
        let over = Extent2d::from_corners(
            Point2::new(100_f64.to_radians(), -1.0),
            Point2::new(260_f64.to_radians(), 3.0),
        )
        .unwrap();
        let mut wall = Cylinder::new(axis, mm(1.0), Sense::Forward)
            .unwrap()
            .to_nurbs(&over)
            .unwrap();
        for &u in lines {
            wall = wall.insert_knot(ParamAxis::U, u, 1).unwrap();
        }
        let blend = Blend::new(
            [
                on(Surface::Plane(Plane::new(Frame::WORLD))),
                on(Surface::Nurbs(Arc::new(wall))),
            ],
            Curve::Circle(Circle::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap()),
            DefSize::Constant(mm(1.0)),
            Section::Circle,
        )
        .unwrap();
        let face = body.faces().next().unwrap().id();
        Tracer {
            edge_t: [-0.1, 0.1],
            past: [true; 2],
            sampled,
            ..bare(body, face, blend)
        }
    }

    /// Row `PF7460`: a run past an edge's end that creeps toward a limit point of the sections
    /// ends there, wherever a knot line of a support stands about it: well before it, a hair
    /// before it (the first spans past the line leave it behind, each half as far again from
    /// it, and are let off: few), at it, or a hair past it (a rail that nears a line for good).
    /// It ends where the planes turn tangent, at 30 degrees, toward either end, certified and
    /// sampled: stalled, as with no line, or refused at a line that stands at the limit
    /// itself. A sampled run reads across a line at no cost. A certified one's extra work is
    /// the line's own: 2 to 6 times the run's 524 units where the line is
    /// crossed before the end (as much with no span let off), and 9 times it at the limit,
    /// which the rail nears for good: its spans shorten with the way left to the line, until
    /// one halved [`JOINT_HALVINGS`] times still has a box that meets it. Creeping on to
    /// [`MAX_SPANS`] would be over a thousand times it.
    #[test]
    fn a_run_past_an_end_stops_at_a_limit_point_beside_a_knot_line() {
        let body = a_cylinder();
        let stop = Stop::new();
        for dir in [1.0, -1.0] {
            for sampled in [None, Some(Owed::SampledTrace)] {
                let run = |lines: &[f64]| {
                    let t = round_a_post(&body, lines, sampled);
                    let mut budget = Budget::unlimited();
                    // the ball's centre at 160 (200) degrees about the post
                    let a = (180.0 - dir * 20.0_f64).to_radians();
                    let (x, y) = (4.0 + 2.0 * fmath::cos(a), 2.0 * fmath::sin(a));
                    let t0 = fmath::atan2(y, x);
                    let seed = [Point2::new(x, y), Point2::new(a, 0.0)];
                    let st = t.blend.station_from(t0, seed).unwrap();
                    let k0 = t.rail_knot(&st, Approach::Above).unwrap();
                    match t.march(&k0, dir, dir * 0.7, None, false, &mut budget, &stop) {
                        Err(TraceError::Stalled { t, .. }) => (t, budget.used()),
                        // a line at the limit itself: no span's box clears it
                        Err(TraceError::Rail {
                            cause: RailError::KnotLine { t: [lo, hi] },
                            ..
                        }) => (if dir > 0.0 { lo } else { hi }, budget.used()),
                        other => panic!(
                            "{dir} {sampled:?} {lines:?}: {:?}",
                            other.map(|l| l.reached)
                        ),
                    }
                };
                let (end, work) = run(&[]);
                let limit = dir * core::f64::consts::FRAC_PI_6;
                // the centre's rate grows without bound toward the limit: the march ends a
                // little short of it
                let short = |t: f64| (limit - t) * dir;
                assert!((0.0..1e-4).contains(&short(end)), "{end} for {limit}");
                // the wall's parameter where its foot stands with the planes at `t`
                let foot = |t: f64| {
                    let (sn, cs) = (fmath::sin(t), fmath::cos(t));
                    let out = 4.0 * cs - (4.0 - 16.0 * sn * sn).max(0.0).sqrt();
                    let about = |x: f64, y: f64| fmath::atan2(-y, 4.0 - x);
                    let want = about(out * cs, out * sn);
                    let wall = round_a_post(&body, &[], None);
                    let (mut lo, mut hi) = (1.75, 4.53);
                    for _ in 0..80 {
                        let u = 0.5 * (lo + hi);
                        let q = wall.blend.supports()[1]
                            .surface()
                            .point(Point2::new(u, 0.0));
                        if about(q.x, q.y) > want {
                            hi = u;
                        } else {
                            lo = u;
                        }
                    }
                    lo
                };
                let (last, tangent) = (foot(end), foot(limit));
                let near = [1e-2, 1e-4, 1e-6, 1e-8, 0.0, -1e-8, -1e-6, -1e-4, -1e-2];
                let lines = near.map(|d| last + dir * d);
                for line in lines.into_iter().chain([tangent]) {
                    let (t, used) = run(&[line]);
                    let at = format!("{dir} {sampled:?}, {:e} past the line", (line - last) * dir);
                    assert!((0.0..1e-4).contains(&short(t)), "{at}: {t}");
                    assert!(used <= 12 * work, "{at}: {used} for {work}");
                }
            }
        }
    }

    /// Row `PF2552`: a leg whose first span is cut short at a knot of the spine, its start a
    /// few units in the last place short of the knot, sizes the steps after it as a leg's
    /// first span does, from the step rule at the knot, not from the sliver's bound (the
    /// proof's rounding, whatever its length), which let the steps grow from it only by
    /// doubling: about 40 creeping spans to the knot's step. The march on from the knot
    /// itself is the measure: the leg from just short of it takes at most the sliver more.
    #[test]
    fn a_first_span_cut_short_at_a_knot_does_not_seed_the_next_step() {
        let body = a_cylinder();
        let t = straight(&body);
        assert!(t.blend.at_spine_knot(1.0));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let leg = |t0: f64, budget: &mut Budget| {
            let k0 = straight_knot(&t, t0);
            t.march(&k0, 1.0, 2.0, None, false, budget, &stop).unwrap()
        };
        let whole = leg(1.0, &mut budget).spans.len();
        for ulps in [3.0, 10.0] {
            // a unit in the last place just under 1 is half the epsilon
            let t0 = 1.0 - ulps * 0.5 * f64::EPSILON;
            let got = leg(t0, &mut budget);
            assert_eq!(got.spans[0].t()[1], 1.0, "{ulps}");
            assert!(
                got.spans.len() <= whole + 1,
                "{ulps} ulps: {} spans, {whole} from the knot",
                got.spans.len()
            );
        }
    }

    /// Two equal pipes `R = 8` joined in a tee, the main about `z` and the branch about `x`,
    /// and one of the half ellipses they meet in: its ends are where the pipes touch.
    fn tee() -> (Brep, EdgeId) {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::frame::Frame;
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        // each pipe's seam is off the edge taken and its ends
        let pipe = |from: Point3, axis: Vec3, seam: Vec3, h: f64| {
            let f = Frame::new(from, axis, seam).unwrap();
            scx_testkit::bodies::made::cylinder(&f, mm(8.0), mm(h), &doc)
                .unwrap()
                .body
        };
        let main = pipe(Point3::new(0.0, 0.0, -20.0), z, -x, 40.0);
        let branch = pipe(Point3::ORIGIN, x, z, 20.0);
        let (stop, settings) = (Stop::new(), Settings::default());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&main, &branch, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let mut budget = Budget::unlimited();
        let edge = body
            .edges()
            .map(scx_brep::Edge::id)
            .find(|&e| {
                curve_of(&body, e).is_ok_and(|(_, [a, b])| {
                    [a, b]
                        .into_iter()
                        .all(|t| tangent_end(&body, e, t, 5e-6, &mut budget, &stop).unwrap())
                })
            })
            .unwrap();
        (body, edge)
    }

    /// An end is tangent where the sine of the faces' angle there is no more than the tolerance
    /// over the size: at it and a hair over, not a hair under (row PF901). The edge is a
    /// prism's, its sides turned from each other by 1e-7.
    #[test]
    fn an_end_is_tangent_where_the_rails_meet_within_the_tolerance() {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let turn = 1e-7;
        let at = [
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 10.0 * turn],
            [20.0, 10.0],
            [0.0, 10.0],
        ]
        .map(|[x, y]| Point2::new(x, y));
        let sides = (0..5)
            .map(|i| Segment::line(at[i], at[(i + 1) % 5]))
            .collect();
        let doc = scx_brep::Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let (e, t) = body
            .edges()
            .find_map(|e| {
                let (c, [a, b]) = curve_of(&body, e.id()).ok()?;
                let p = c.point(0.5 * (a + b));
                ((p - Point3::new(10.0, 0.0, 2.5)).length() < 1e-9).then_some((e.id(), b))
            })
            .unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let r = read(&body, e, t, &mut budget, &stop).unwrap();
        let ([n0, n1], [b0, b1]) = (r.n, r.into);
        let sine = b1.dot(n0).abs().max(b0.dot(n1).abs());
        assert!((sine - turn).abs() < 1e-14, "{sine}");
        for (within, tangent) in [
            (sine.next_down(), false),
            (sine, true),
            (sine.next_up(), true),
        ] {
            let got = tangent_end(&body, e, t, within, &mut budget, &stop).unwrap();
            assert_eq!(got, tangent, "{within}");
        }
    }

    /// Whether a chain may be traced sampled is not answered by an interrupted reading (row
    /// PF6047): it is the budget's refusal, not a chain traced certified, and the next reading
    /// is made anew.
    #[test]
    fn a_chains_interrupted_reading_is_no_answer() {
        let (body, e) = tee();
        let chain = Chain::new(&body, &[e]).unwrap();
        let stop = Stop::new();
        let asked = [e];
        let whole = ChainSamples {
            body: &body,
            chain: &chain,
            asked: &asked,
            section: Section::Chord,
            tol: 5e-6,
            scales: vec![1.0],
            past: false,
            stop: &stop,
            answer: std::cell::OnceCell::new(),
        };
        assert!(matches!(
            whole.allows(&mut Budget::new(0)),
            Err(TraceError::Exhausted(_))
        ));
        assert!(whole.allows(&mut Budget::unlimited()).unwrap());
    }

    /// The body with its resolution `r`.
    fn at_resolution(body: &Brep, r: f64) -> Brep {
        let doc = scx_brep::Document::with_resolution(
            scx_num::units::Resolution::new(Length::from_mm(r)).unwrap(),
        );
        body.clone()
            .into_draft()
            .finish(&doc)
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// The shorter rail of a closing piece, in space.
    fn length(blend: &Blend, c: &TangentClose) -> f64 {
        let at = |k: usize, p: Point2| blend.supports()[k].surface().point(p);
        (0..2)
            .map(|k| at(k, c.from()[k]).distance(at(k, c.to()[k])))
            .fold(f64::INFINITY, f64::min)
    }

    /// A round of two equal pipes closes where they touch (row PF892). From a leg of the
    /// march, a closing piece as long as the resolution is kept to the bit; one a hair
    /// shorter gives way to the piece from the station held, or where none is, from the last
    /// station far enough off, with the spans past it dropped and the rails of the new piece
    /// proved on their faces. A leg with no such station is refused.
    #[test]
    fn a_round_closes_with_no_piece_shorter_than_the_resolution() {
        let (body, e) = tee();
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let chain = Chain::new(&body, &[e]).unwrap();
        let traced = trace(
            &body,
            &chain,
            &Size::Radius(Length::from_mm(1.0)),
            Section::Circle,
            Length::from_mm(5e-6),
            &mut budget,
            &stop,
        )
        .unwrap();
        let run = &traced.runs()[0];
        let least = body.resolution().zone().mm();
        for c in run.closes().iter().flatten() {
            assert!(length(run.blend(), c) >= least);
        }
        let (_, edge_t) = curve_of(&body, e).unwrap();
        let t = Tracer {
            sides: Sides::default(),
            inward: [Vec2::default(); 2],
            body: &body,
            edge: e,
            faces: run.faces(),
            blend: run.blend().clone(),
            edge_t,
            tol: 5e-6,
            scale: 1.0,
            entry: None,
            vanish: vanishing(
                &body,
                e,
                edge_t,
                [None; 2],
                5e-6,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap(),
            past: [false; 2],
            unrolled: [None; 2],
            ruled: [false; 2],
            continued: [false; 2],
            swapped: [None; 2],
            zeros: [None; 2],
            runs_out: [false; 2],
            extension: [scx_surface::blend::SURFACE_EXTENSION; 2],
            proved: [None, None],
            settles: false,
            sampled: None,
            exits: None,
            exit_past_end: None,
            to_crossing: [0.0; 2],
            fold: None,
            rim: None,
            on_meeting: false,
            proofs: Proofs::Prove,
            grown: None,
            flat_past: [[None; 2]; 2],
            planned: None,
            far_edge: [None; 2],
            free_end: false,
            creased: None,
        };
        // the run's leg up the edge, and on past its closing piece until what is left is under
        // the resolution
        let natural = run.closes()[1].unwrap();
        let long = run.spans().len();
        let mut spans = run.spans().to_vec();
        let ends = spans[long - 1].controls().map(|[.., q]| q);
        let at = t.blend.station_from(spans[long - 1].t()[1], ends).unwrap();
        let mut cur = t.rail_knot(&at, Approach::Below).unwrap();
        let mut knots = vec![cur];
        let mut left = f64::INFINITY;
        while left >= least {
            let (next, span) = t
                .knot_at(&cur, 0.5 * (cur.t() + edge_t[1]), &mut budget)
                .unwrap();
            spans.push(span);
            knots.push(next);
            cur = next;
            let Closing::Closed(_, c) = t.closing(&cur, 1.0, None, &mut budget, &stop).unwrap()
            else {
                panic!("{}", cur.t());
            };
            left = length(&t.blend, &c);
        }
        let leg = |n: usize| Leg {
            spans: spans[..n].to_vec(),
            exits: [None; 2],
            reached: 0.0,
            out: false,
            joints: Vec::new(),
            close: None,
            stall: None,
            exit_past_end: false,
            valleys: Vec::new(),
            handed: false,
            clear: [0.0; 2],
        };
        let refused = || TraceError::Stalled {
            edge: e,
            t: 0.0,
            step: 0.0,
        };
        // the leg's closing from its last station, at the resolution `r`
        let mut close = |r: f64, leg: Leg, back: Option<&Back>| {
            let at = leg.spans.last().unwrap().t()[1];
            let body = at_resolution(&body, r);
            let from = knots.iter().find(|k| k.t() == at).unwrap();
            let t = Tracer {
                body: &body,
                blend: t.blend.clone(),
                sides: Sides::default(),
                inward: [Vec2::default(); 2],
                ..t
            };
            t.close(from, 1.0, leg, back, refused(), &mut budget, &stop)
        };
        let n = long + 2;
        let last = close(least, leg(n), None).unwrap().close.unwrap();
        let before = close(least, leg(n - 1), None).unwrap().close.unwrap();
        let size = length(&t.blend, &last);
        assert!(size > least && length(&t.blend, &before) > size);

        // row PF6877: a leg that closes past the shorter reach has a piece no box is proved for, and
        // one refused there is no leg: the leg kept at that reach is the answer. A stop is not
        let everywhere = Proved {
            on: t.blend.whole_supports().clone(),
            boxes: [[[f64::NEG_INFINITY, f64::INFINITY]; 2]; 2],
        };
        let went_on = |on: Result<Leg, TraceError>| {
            Short {
                leg: leg(long),
                dir: 1.0,
                proved: &everywhere,
            }
            .or_on(on)
        };
        assert_eq!(went_on(Ok(leg(n))).unwrap().spans.len(), n);
        let closed = Leg {
            close: Some(last),
            ..leg(n)
        };
        for on in [Ok(closed), Err(refused())] {
            let kept = went_on(on).unwrap();
            assert_eq!((kept.spans.len(), kept.close), (long, None));
        }
        assert!(matches!(
            went_on(Err(TraceError::Stopped)),
            Err(TraceError::Stopped)
        ));

        // under, at and over the resolution: the remainder stands where it is as long
        for r in [size.next_down(), size] {
            let kept = close(r, leg(n), None).unwrap();
            assert_eq!((kept.spans.len(), kept.close), (n, Some(last)));
        }
        let back = Back {
            t_end: edge_t[1],
            close: natural,
            spans: long,
            joints: 0,
            exits: [None; 2],
        };
        let over = size.next_up();
        let long_back = close(over, leg(n), None).unwrap();
        assert_eq!(long_back.spans, spans[..n - 1]);
        assert_eq!(long_back.reached, edge_t[1]);
        let c = long_back.close.unwrap();
        assert!(length(&t.blend, &c) >= over);
        assert!((c.t()[0] - before.t()[0]).abs() == 0.0 && c.gap() <= 5e-6);
        // the station held is taken before it, and not where a rail has left its face since
        let held = close(over, leg(n), Some(&back)).unwrap();
        assert_eq!((held.spans.len(), held.close), (long, Some(natural)));
        let gone = Back {
            exits: [Some([0.0; 2]), None],
            ..back
        };
        let passed = close(over, leg(n), Some(&gone)).unwrap();
        assert_eq!(passed.spans.len(), n - 1);

        // the whole march's remainder, under the body's own resolution
        let whole = close(least, leg(spans.len()), None).unwrap();
        assert!(length(&t.blend, &whole.close.unwrap()) >= least);
        assert!(whole.spans.len() < spans.len());

        // no station to go back to: one span, and one past which a rail left its face
        let mut short = leg(n);
        short.spans.drain(..n - 1);
        assert_eq!(close(over, short, None).err(), Some(refused()));
        let mut left = leg(n);
        left.exits[0] = Some([cur.t(); 2]);
        assert_eq!(close(over, left, None).err(), Some(refused()));
    }

    /// Two section normals at the feet, the second turned by `turn` (an enclosure) about the
    /// spine's tangent `z`: the wedge is kept where every turn in the enclosure is on one
    /// side of parallel, and not where the enclosure reaches parallel (row BL54), whichever
    /// way the spine runs.
    #[test]
    fn a_wedge_is_kept_only_where_the_normals_cannot_turn_parallel() {
        let iv = |lo: f64, hi: f64| Ivl::new(lo, hi);
        let pt = Ivl::from;
        let section = |turn: Ivl| {
            // sin is increasing over the small turns used here, and their cos above 0.9
            let (s, c) = (iv(fmath::sin(turn.lo), fmath::sin(turn.hi)), iv(0.9, 1.0));
            (
                Vec3::new(pt(0.0), pt(1.0), pt(0.0)),
                Vec3::new(s, c, pt(0.0)),
            )
        };
        for z in [1.0, -1.0] {
            let tan = Vec3::new(pt(0.0), pt(0.0), pt(z));
            let (a, b) = section(iv(0.1, 0.3));
            assert!(wedge_kept(a, b, tan));
            let (a, b) = section(iv(-0.3, -0.1));
            assert!(wedge_kept(a, b, tan));
            for turn in [iv(-0.1, 0.2), iv(0.0, 0.2), iv(-0.2, 0.0)] {
                let (a, b) = section(turn);
                assert!(!wedge_kept(a, b, tan));
            }
            // a spine tangent whose enclosure reaches square to the section is no proof either
            let tilt = Vec3::new(pt(0.0), pt(0.0), iv(-0.5, 1.0));
            let (a, b) = section(iv(0.1, 0.3));
            assert!(!wedge_kept(a, b, tilt));
        }
    }

    /// A cusp between a plane and a wall of radius `R` tangent to it: the ball of radius `r`
    /// touching both sits `sqrt((R + r)^2 - (R - r)^2) = sqrt(4 R r)` back from the edge,
    /// and the faces' curvature gap is `1 / R`; a chamfer is measured along the faces, not
    /// by a ball (row PF5657), and the sizes a cusp does not define by a ball are refused.
    #[test]
    fn a_cusp_seats_its_ball_where_the_faces_part_by_its_diameter() {
        let (big, r) = (21.0, 2.0);
        let mm = Length::from_mm;
        let round = in_cusp(&Size::Radius(mm(r)), Section::Circle, 1.0 / big).unwrap();
        let back = (4.0 * big * r).sqrt();
        assert!(
            round
                .setbacks
                .iter()
                .all(|s| (s - back).abs() <= 1e-12 * back)
        );
        assert_eq!(round.offsets, [r; 2]);
        let cut = Size::Chamfer(crate::size::Chamfer::Equal(mm(r)));
        assert_eq!(in_cusp(&cut, Section::Chord, 1.0 / big), None);
        assert_eq!(in_cusp(&cut, Section::Circle, 1.0 / big), None);
        assert_eq!(
            in_cusp(&Size::ChordWidth(mm(r)), Section::Chord, 1.0 / big),
            None
        );
        assert_eq!(
            in_cusp(&Size::Radius(mm(r)), Section::Chord, 1.0 / big),
            None
        );
        assert_eq!(in_cusp(&Size::Radius(mm(r)), Section::Circle, 0.0), None);
    }

    /// The unit circle's point and derivative at angle `a`.
    fn on_circle(a: f64) -> (Point3, Vec3) {
        let (s, c) = fmath::sin_cos(a);
        (Point3::new(c, s, 0.0), Vec3::new(-s, c, 0.0))
    }

    #[test]
    fn a_line_that_does_not_turn_back_has_no_meeting() {
        let d = Vec3::new(1.0, 0.0, 0.0);
        let low = (Point3::new(0.0, 0.0, 0.0), d);
        let high = (Point3::new(5.0, 0.0, 0.0), d);
        assert_eq!(closing_extension(low, high, f64::INFINITY), None);
    }

    #[test]
    fn an_arc_of_at_most_half_a_turn_keeps_its_extension() {
        assert_eq!(
            closing_extension(on_circle(0.0), on_circle(2.0), f64::INFINITY),
            None
        );
        assert_eq!(
            closing_extension(
                on_circle(0.0),
                on_circle(core::f64::consts::PI),
                f64::INFINITY
            ),
            None
        );
    }

    #[test]
    fn an_arc_past_half_a_turn_meets_where_its_tangents_cross() {
        // three quarters of a turn: the tangents at angles 0 and 3 pi / 2 meet at (1, -1),
        // a unit length (and parameter) past each end
        let c = closing_extension(
            on_circle(0.0),
            on_circle(1.5 * core::f64::consts::PI),
            1e-12,
        );
        assert!((c.unwrap() - 1.0).abs() < 1e-12);
    }

    /// Row PF5464: a helix of three quarters of a turn (unit radius, rising 0.2 per radian)
    /// has its ends' tangent lines pass apart; within that distance of each other the two
    /// continuations may hold a point twice and stop at the nearest points, farther apart
    /// they do not and run on.
    #[test]
    fn a_helix_past_half_a_turn_meets_only_within_the_distance_its_tangents_pass() {
        let on_helix = |a: f64| {
            let (s, c) = fmath::sin_cos(a);
            (Point3::new(c, s, 0.2 * a), Vec3::new(-s, c, 0.2))
        };
        let (low, high) = (on_helix(0.0), on_helix(1.5 * core::f64::consts::PI));
        // the tangents' nearest points, by the closed form, and their distance
        let ((pa, da), (pb, db)) = (low, high);
        let (a, b) = (da * (-1.0 / da.length()), db * (1.0 / db.length()));
        let n = a.cross(b);
        let w = pb - pa;
        let (s, t) = (w.cross(b).dot(n) / n.dot(n), w.cross(a).dot(n) / n.dot(n));
        let gap = ((pa + a * s) - (pb + b * t)).length();
        assert!(gap > 0.5, "{gap}");
        let met = closing_extension(low, high, gap * (1.0 + 1e-9)).unwrap();
        assert!((met - (s / da.length()).min(t / db.length())).abs() < 1e-12);
        assert_eq!(closing_extension(low, high, gap * (1.0 - 1e-9)), None);
    }

    #[test]
    fn a_closed_curve_is_not_extended_to_a_meeting() {
        let tau = core::f64::consts::TAU;
        assert_eq!(
            closing_extension(on_circle(0.0), on_circle(tau), f64::INFINITY),
            None
        );
    }

    /// Row PF5615 (review 1218zz84's sweep): a centre the corrector stops at by a small step
    /// holds the caller's accuracy, or is refused. The plane y = Z through a cylinder of
    /// radius `r` along x through (0, Z, Z), both offsets 3, the station normal to x, from
    /// `k` spacings `h` of z above (0, Z + 3, Z + 4): the corrector settles on a float corner
    /// (its step 0) whose world-coordinate planes cannot resolve the accuracy, and used to
    /// return it 2.5e-5 (Z = 2^38, aim 1e-5) and 1.7e-8 (Z = 2^26, aim 1e-9) off the
    /// cylinder's offset. Checked in exact arithmetic on the stored floats, independently of
    /// the corrector: the centre's distance from the axis less `r + 3`, its height over the
    /// plane less 3, and its station, each within `aim` wherever a centre is returned.
    #[test]
    fn a_centre_stopped_by_a_small_step_holds_the_callers_accuracy_or_is_refused() {
        use scx_num::expansion::Expansion;
        // (Z, h, r, aim, k)
        let cases = [
            (274_877_906_944.0, 1.0 / 16_384.0, 2.001, 1e-5, 4.0), // 2^38
            (67_108_864.0, 1.0 / 67_108_864.0, 2.009, 1e-9, 754_595.0), // 2^26
        ];
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        for (z, h, r, aim, k) in cases {
            let axis = Point3::new(0.0, z, z);
            let start = Point3::new(0.0, z + 3.0, z + 4.0 + k * h);
            let Some((c, _, _)) = plane_and_cylinder_centre(axis, y, r, 3.0, start, x, aim) else {
                continue;
            };
            let (dy, dz) = (
                Expansion::difference(c.y, axis.y),
                Expansion::difference(c.z, axis.z),
            );
            let ro = Expansion::of(r).add(&Expansion::of(3.0));
            let e = dy.mul(&dy).add(&dz.mul(&dz)).sub(&ro.mul(&ro));
            let miss = e.enclosure().mag() / (2.0 * (r + 3.0));
            assert!(
                miss <= aim,
                "Z {z}: {c:?} off the cylinder's offset by {miss:e}"
            );
            let above = dy.sub(&Expansion::of(3.0)).enclosure().mag();
            assert!(
                above <= aim,
                "Z {z}: {c:?} off the plane's offset by {above:e}"
            );
            assert!(c.x.abs() <= aim, "Z {z}: {c:?} off the station");
        }
    }

    /// Row PF5615 (review 1218zz99): a small step's centre counts its feet's own rounding
    /// past their support's box. A plane through 1 behind the start, normal x, and the flat
    /// quintic NURBS patch at z = 1e10 (`flat_quintic_net`), both in front,
    /// offsets 1, the station through the start normal to y, accuracy 1e-5. The patch's box
    /// at the foot is flat in z (its control hull), while the evaluated foot rounds six
    /// spacings above it: the corrector settled on z = 10000000001.000011, 1.14e-5 off the
    /// patch's offset. Checked exactly on the stored floats wherever a centre is returned:
    /// its height over the patch less 1, its distance from the plane less 1 and its station,
    /// each within the accuracy. Refusal is allowed.
    #[test]
    fn a_small_step_centre_counts_its_feet_rounding_past_their_box() {
        use scx_curve::{Curve2, Line2};
        use scx_num::expansion::Expansion;
        use scx_num::vector2d::Vec2;
        use scx_surface::Plane;
        let aim = 1e-5;
        let start = Point3::new(
            141_232.345_956_755_5,
            60_679.915_010_623_714,
            10_000_000_001.000_013,
        );
        let (ex, ey) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let plane = Plane::new(Frame::new(start - ex, ex, ey).unwrap());
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let supports = [on(Surface::Plane(plane)), on(flat_quintic_net(1e10))];
        let mut uv = [Point2::ORIGIN, Point2::new(2260.0 / 8001.0, 971.0 / 8001.0)];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (o, a) = ([1.0, 1.0], start);
        let got = centre_on(
            &supports,
            &mut uv,
            o,
            start,
            a,
            ey,
            1.0,
            aim,
            &mut budget,
            &stop,
        );
        if let Some((c, _)) = got {
            let one = Expansion::of(1.0);
            let high = Expansion::difference(c.z, 1e10).sub(&one).enclosure().mag();
            assert!(high <= aim, "{c:?} off the patch's offset by {high:e}");
            let wall = Expansion::difference(c.x, (start - ex).x).enclosure();
            let wide = Expansion::of(wall.mag()).sub(&one).enclosure().mag();
            assert!(wide <= aim, "{c:?} off the plane's offset by {wide:e}");
            assert!((c.y - start.y).abs() <= aim, "{c:?} off the station");
        }
    }

    /// Row PF5615 (review 1218zzB9): a small step's centre is held by its feet moved out by
    /// their offsets, not only along their normals: a foot of the corner before the step is
    /// off the new corner along its tangent plane. The plane y = 0 and the cylinder of
    /// radius 2 about the x axis, both offsets 3, the station x = 0, from (0, 3, 4.02), with
    /// a step threshold of `1e-13 * 3e11` (0.03): the corner of the start's feet's planes,
    /// 0.02 from the start, used to be returned with those feet at z = 4.0000178532916015,
    /// 1.43e-5 off the cylinder's offset at accuracy 1e-5. The centre is (0, 3, 4) (the
    /// offset radius 5 over the offset plane 3), now returned at (0, 3 + 4.4e-16, 4 - 8.9e-16)
    /// and checked exactly on the stored floats: its distance from the axis less 5, its
    /// height over the plane less 3 and its station, each within the accuracy, and its own
    /// feet moved out by 3 within it.
    #[test]
    fn a_small_step_centre_is_held_by_its_feet_moved_out_not_their_planes() {
        use scx_num::expansion::Expansion;
        let aim = 1e-5;
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let plane = Frame::new(Point3::ORIGIN, y, x).unwrap();
        let start = Point3::new(0.0, 3.0, 4.02);
        let got =
            centre_off_plane_and_cylinder(plane, Point3::ORIGIN, 2.0, 3.0, start, x, 3e11, aim);
        // the corrector reaches it once the feet are its own
        let (c, _, gap) = got.expect("the centre (0, 3, 4)");
        let (cy, cz) = (Expansion::of(c.y), Expansion::of(c.z));
        let e = cy.mul(&cy).add(&cz.mul(&cz)).sub(&Expansion::of(25.0));
        let miss = e.enclosure().mag() / 10.0;
        assert!(miss <= aim, "{c:?} off the cylinder's offset by {miss:e}");
        let above = cy.sub(&Expansion::of(3.0)).enclosure().mag();
        assert!(above <= aim, "{c:?} off the plane's offset by {above:e}");
        assert!(c.x.abs() <= aim, "{c:?} off the station");
        assert!(gap <= aim, "{c:?}: its feet {gap:e} from it");
    }

    /// `k = 1 - 2^-48`, the curvature of [`bowl`] at its vertex.
    const BOWL_K: f64 = 1.0 - 1.0 / 281_474_976_710_656.0;

    /// A degree (2, 1) patch over `v` in `[0, 1]`, `y = v - 0.5`, with the u knots `knots`
    /// and the control rows `rows`, each `(x, z)`.
    fn bowl_net(knots: Vec<f64>, rows: &[(f64, f64)]) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let points = rows
            .iter()
            .flat_map(|&(x, z)| [[x, -0.5, z], [x, 0.5, z]])
            .collect();
        let net = Net::new(rows.len(), 2, points).unwrap();
        let u = KnotVector::new(2, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// The degree (2, 1) Bezier patch of review 1218zzB9 over `[b, b + 1] x [0, 1]`:
    /// `(X, v - 0.5, k X^2 / 2)` with `X = u - b - 0.5` and `k` [`BOWL_K`], its control
    /// heights `k / 8, -k / 8, k / 8` along u. Its curvature at `X = 0` is `k`, so the ball of
    /// radius 1 centred above the vertex is within rounding of its centre of curvature.
    /// Review 1218zzBK translates its knots by `b = 2^49` (all exact).
    fn bowl_from(b: f64) -> Surface {
        let k = BOWL_K;
        bowl_net(
            vec![b, b, b, b + 1.0, b + 1.0, b + 1.0],
            &[(-0.5, k / 8.0), (0.0, -k / 8.0), (0.5, k / 8.0)],
        )
    }

    /// [`bowl_from`] over the unit square.
    fn bowl() -> Surface {
        bowl_from(0.0)
    }

    /// [`centre_on`] between the wall `x = wall` facing +x and `patch`, both offsets 1, on the
    /// station plane `y = start.y`, from `start` with the seeds `seeds`, accuracy 1e-9: the
    /// centre and the feet' parameters, or None where it is refused. A centre returned is
    /// checked to be 1 from the wall and on the station within the accuracy.
    fn centre_beside_a_wall(
        patch: Surface,
        seeds: [Point2; 2],
        start: Point3,
        wall: f64,
    ) -> Option<(Point3, [Point2; 2])> {
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::Vec2;
        use scx_surface::Plane;
        let aim = 1e-9;
        let (ex, ey) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let wall_plane = Plane::new(Frame::new(Point3::new(wall, 0.0, 0.0), ex, ey).unwrap());
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let supports = [on(Surface::Plane(wall_plane)), on(patch)];
        let mut uv = seeds;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (c, _) = centre_on(
            &supports,
            &mut uv,
            [1.0, 1.0],
            start,
            start,
            ey,
            1.0,
            aim,
            &mut budget,
            &stop,
        )?;
        assert!(
            ((c.x - wall) - 1.0).abs() <= aim,
            "{c:?} off the wall's offset"
        );
        assert!((c.y - start.y).abs() <= aim, "{c:?} off the station");
        Some((c, uv))
    }

    /// The case of review 1218zzB9 and its variants: [`centre_beside_a_wall`] with `patch`
    /// on the station y = 0, both seeds at `seed`. Refusal is allowed; a centre returned is
    /// checked independently to lie 1 from the patch within the accuracy, the patch's
    /// nearest point found from the stationary points of the squared
    /// distance to its parabola `z = k X^2 / 2` over `X` in `[-0.5, 0.5]` (a cubic, whose real
    /// roots are polished by Newton from a dense scan), its ends, and the straight piece
    /// `line` (two `(x, z)` ends) where the patch has one.
    fn centre_beside_a_bowl(
        patch: Surface,
        seed: Point2,
        start: Point3,
        wall: f64,
        line: Option<[(f64, f64); 2]>,
    ) {
        let (aim, k) = (1e-9, BOWL_K);
        let Some((c, _)) = centre_beside_a_wall(patch, [seed; 2], start, wall) else {
            return;
        };
        // the squared distance in X (y matched on the patch): (X - cx)^2 + (k X^2/2 - cz)^2
        let d2 = |t: f64| (t - c.x) * (t - c.x) + (k * t * t / 2.0 - c.z) * (k * t * t / 2.0 - c.z);
        let slope = |t: f64| (t - c.x) + (k * t * t / 2.0 - c.z) * k * t;
        let curve = |t: f64| 1.0 + k * k * 1.5 * t * t - k * c.z;
        let mut near = d2(-0.5).min(d2(0.5));
        let scan: Vec<f64> = (0..=4000).map(|i| -0.5 + f64::from(i) / 4000.0).collect();
        for w in scan.windows(2) {
            let (a, b) = (w[0], w[1]);
            if slope(a) * slope(b) > 0.0 {
                continue;
            }
            let mut t = 0.5 * (a + b);
            for _ in 0..60 {
                let step = slope(t) / curve(t);
                if !step.is_finite() {
                    break;
                }
                t = (t - step).clamp(a, b);
            }
            near = near.min(d2(t)).min(d2(a)).min(d2(b));
        }
        if let Some([(x0, z0), (x1, z1)]) = line {
            let (dx, dz) = (x1 - x0, z1 - z0);
            let t = (((c.x - x0) * dx + (c.z - z0) * dz) / (dx * dx + dz * dz)).clamp(0.0, 1.0);
            let (px, pz) = (x0 + t * dx - c.x, z0 + t * dz - c.z);
            near = near.min(px * px + pz * pz);
        }
        let near = near.sqrt();
        assert!((near - 1.0).abs() <= aim, "{c:?}: the patch {near} from it");
    }

    /// Row PF5615 (review 1218zzB9): a foot the search stalls on inside its support does
    /// not hold a centre off its normal. The wall x = -0.999 and the patch of [`bowl`], from
    /// (0.001, 0, 1) with both seeds at (0.5, 0.5) ([`centre_beside_a_bowl`]). The distance
    /// from the start to the patch is nearly constant near its vertex (the distance's
    /// Hessian is nearly singular there), and the foot search stayed at the vertex: the
    /// centre (0.001, 0, 1) was returned with it, 0.001 off that foot moved out by 1, and its
    /// ball cuts the patch (at X = 0.125 the patch is 0.9999060131613621 from it). The
    /// corrector now refuses it (its foot stays put, so every correction is a small step its
    /// foot does not hold).
    #[test]
    fn a_centre_is_not_held_by_a_foot_its_search_stalled_on() {
        let k = BOWL_K;
        let patch = bowl();
        // the patch is the one asked
        let at = patch.point(Point2::new(0.625, 0.5));
        assert!((at - Point3::new(0.125, 0.0, k * 0.125 * 0.125 / 2.0)).length() < 1e-15);
        let start = Point3::new(0.001, 0.0, 1.0);
        centre_beside_a_bowl(patch, Point2::new(0.5, 0.5), start, -0.999, None);
    }

    /// Row PF5615 (review 1218zzBK): the same stalled foot is not made an edge foot by
    /// translating its knots. [`bowl_from`] `2^49` (the u knots, the seed's and the witness's
    /// u all moved by `2^49`, exactly; the geometry unchanged): four units in the last place
    /// of `2^49 + 1` are 0.5, so the vertex's parameter `2^49 + 0.5` is within that of both
    /// ends, and the centre (0.0010000000000000009, 0, 1) was returned through a continuation
    /// built at the interior foot (the witness at `2^49 + 0.625` is 0.9999060131613621 from
    /// it). The ends are now read on the ends: neither contact holds the centre, so it is
    /// refused, or returned within the accuracy of the patch.
    #[test]
    fn a_centre_is_not_held_by_an_edge_its_knots_put_within_rounding() {
        let (k, b) = (BOWL_K, 562_949_953_421_312.0); // 2^49
        let patch = bowl_from(b);
        let at = patch.point(Point2::new(b + 0.625, 0.5));
        assert!((at - Point3::new(0.125, 0.0, k * 0.125 * 0.125 / 2.0)).length() < 1e-12);
        // both ends are within the parameter's rounding of the vertex; each is read there
        let m = patch
            .normal(Point2::new(b + 0.5, 0.5), ABOVE)
            .unwrap()
            .as_vec();
        let (seed, start) = (Point2::new(b + 0.5, 0.5), Point3::new(0.001, 0.0, 1.0));
        for end in [b, b + 1.0] {
            let contact = edge_contact(&patch, seed, start, 1.0, |e| e.at.x == end);
            let e = contact.unwrap_or_else(|| panic!("the end {end} read"));
            let x = if end == b { -0.5 } else { 0.5 };
            assert!(
                (e.f - Point3::new(x, 0.0, k / 8.0)).length() < 1e-12,
                "{:?}",
                e.f
            );
            assert!(e.m.dot(m) < 0.95, "{:?}: the end's own normal", e.m);
        }
        centre_beside_a_bowl(patch, seed, start, -0.999, None);
    }

    /// Row PF5615 (review 1218zzBK): nor by a far span appended to the patch. [`bowl`]'s
    /// span with a second one to `u = 1e15` (knots `[0, 0, 0, 1, 1, 1e15, 1e15, 1e15]`, control
    /// rows `(1, 3k/8)`, `(1.5, 5k/8)`: a straight piece on from `X = 0.5`, tangent to the
    /// parabola there), mirrored: the wall x = -1.001 and the start (-0.001, 0, 1). Four units
    /// in the last place of 1e15 are 0.888, so the vertex's `u = 0.5` is within that of the
    /// lower end only, and the centre (-0.0009999999999998899, 0, 1) was returned through it
    /// (the witness at `u = 0.375` is 0.9999060131613621 from it). Refused now, or returned
    /// within the accuracy of the patch and its straight piece.
    #[test]
    fn a_centre_is_not_held_by_an_edge_a_far_span_puts_within_rounding() {
        let k = BOWL_K;
        let patch = bowl_net(
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1e15, 1e15, 1e15],
            &[
                (-0.5, k / 8.0),
                (0.0, -k / 8.0),
                (0.5, k / 8.0),
                (1.0, 3.0 * k / 8.0),
                (1.5, 5.0 * k / 8.0),
            ],
        );
        let at = patch.point(Point2::new(0.375, 0.5));
        assert!((at - Point3::new(-0.125, 0.0, k * 0.125 * 0.125 / 2.0)).length() < 1e-15);
        let start = Point3::new(-0.001, 0.0, 1.0);
        let line = [(0.5, k / 8.0), (1.5, 5.0 * k / 8.0)];
        centre_beside_a_bowl(patch, Point2::new(0.5, 0.5), start, -1.001, Some(line));
    }

    /// Row PF5615 (review 1218zzBW): an end of the support's domain does not hold a centre
    /// its foot is far from. [`bowl`]'s span with a short span to its left, `u` in
    /// `[-0.006, 0]` (control rows `(-0.506, 0.12875)`, `(-0.503, k/8 + 0.0015 k)`, `(-0.5, k/8)`,
    /// knots doubled at 0 and 1), and a straight span from `u = 1` to `h`, the far-span case's
    /// mirror: the wall x = -1.001, the start (-0.001, 0, 1), both seeds at (0.5, 0.5). For
    /// `h = 1e15` the vertex's `u = 0.5` is within rounding of the lower end `u = -0.006`, at
    /// (-0.506, 0, 0.12875): that end's own offset, moved on 0.11875 across its edge, is the
    /// centre (-0.0009999999999998899, 0, 1), which was returned with the foot (-0.006, 0.5),
    /// but the patch at `u = 0.375` ((-0.125, 0, k/128), its parabola, a closed form) is
    /// 0.9999060131613621 from it. The contact's box now spans the parameters from the foot
    /// to the end, which the bulge between puts far outside the accuracy. Refused for
    /// `h = 2` and `1e15`, or returned with that witness at least 1 from it.
    #[test]
    fn a_centre_is_not_held_by_an_end_its_foot_is_far_from() {
        let k = BOWL_K;
        for h in [2.0, 1e15] {
            let patch = bowl_net(
                vec![-0.006, -0.006, -0.006, 0.0, 0.0, 1.0, 1.0, h, h, h],
                &[
                    (-0.506, 0.12875),
                    (-0.503, k / 8.0 + 0.0015 * k),
                    (-0.5, k / 8.0),
                    (0.0, -k / 8.0),
                    (0.5, k / 8.0),
                    (1.0, 3.0 * k / 8.0),
                    (1.5, 5.0 * k / 8.0),
                ],
            );
            let witness = Point3::new(-0.125, 0.0, k / 128.0);
            assert!((patch.point(Point2::new(0.375, 0.5)) - witness).length() < 1e-15);
            let end = patch.point(Point2::new(-0.006, 0.5));
            assert!((end - Point3::new(-0.506, 0.0, 0.12875)).length() < 1e-15);
            let seed = Point2::new(0.5, 0.5);
            let start = Point3::new(-0.001, 0.0, 1.0);
            if let Some((c, uv)) = centre_beside_a_wall(patch, [seed; 2], start, -1.001) {
                let near = (c - witness).length();
                assert!(
                    near >= 1.0 - 1e-9,
                    "{h}: {c:?} {uv:?}: the patch {near} from it"
                );
            }
        }
    }

    /// Row PF5615 (review 1218zzBW): a centre across the middle of an edge is held there
    /// where the other direction's parameter is within rounding of both its ends. The flat
    /// square `(u, v - b, 0)`, `u` in `[0, 1]`, `v` in `[b, b + 1]` (bilinear, exact), the
    /// wall x = -1.125, the station y = 0.5, from (-0.125, 0.5, 1) with the square's seed at
    /// its foot (0, b + 0.5): the centre is (-0.125, 0.5, 1), 1 over the edge u = 0 at its
    /// midpoint and 0.125 across it. For `b = 2^49` four units in the last place of
    /// `b + 1` are 0.5, so both v ends are within rounding of `b + 0.5`, and only the corners
    /// were read (each 0.5 off along y): refused. The edge's own contact at the foot's v is
    /// now read too: held, with the foot on the edge's midpoint, for `b = 0` and `2^49`.
    #[test]
    fn a_centre_across_an_edges_midpoint_is_held_where_its_ends_are_within_rounding() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        for b in [0.0, 562_949_953_421_312.0] {
            let points = vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ];
            let net = Net::new(2, 2, points).unwrap();
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![b, b, b + 1.0, b + 1.0]).unwrap();
            let square = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
            let foot = Point2::new(0.0, b + 0.5);
            assert_eq!(square.point(foot), Point3::new(0.0, 0.5, 0.0));
            let start = Point3::new(-0.125, 0.5, 1.0);
            let seeds = [Point2::ORIGIN, foot];
            let (c, uv) = centre_beside_a_wall(square, seeds, start, -1.125)
                .unwrap_or_else(|| panic!("{b}: refused"));
            assert!((c - start).length() <= 1e-9, "{b}: {c:?}");
            assert_eq!(uv[1], foot, "{b}: the foot on the edge's midpoint");
        }
    }

    /// Row PF5615 (reviews 1218zzB9, 1218zzBK): only a foot whose contact on an edge of its
    /// support's domain holds the centre lets it stand off along a tangent plane, and only
    /// across that edge, away from the domain. The flat quintic patch at z = 0
    /// ([`flat_quintic_net`]), its foot on its edge u = 1 at v = 1/2 ((5e5, 2.5e5, 0), normal
    /// +z): moved out by 1 and on 0.156 past the edge (+x), the corner holds; the same corner
    /// with the foot taken as interior (no continuation), 0.156 back over the patch (-x), or
    /// 0.156 along the edge (+y), is refused, at an accuracy the patch's box there holds
    /// (1e-6: the box's farthest corner is 3.4e-9 from the evaluated foot). A foot within
    /// rounding of the edge u = 0 (Newton's last step left the D-boss wall's 2.8e-17 inside)
    /// is read on that edge, at u = 0 exactly; an interior foot has no contact.
    #[test]
    fn a_centre_off_its_foots_normal_is_held_only_across_the_edge_the_foot_is_held_on() {
        let aim = 1e-6;
        let s = flat_quintic_net(0.0);
        let at = Point2::new(1.0, 0.5);
        let f = s.point(at);
        assert_eq!(f, Point3::new(5e5, 2.5e5, 0.0));
        let m = s.normal(at, ABOVE).unwrap().as_vec() * Side::Front.sign();
        let held_in = s.box_over(Extent2d::from_point(at).unwrap()).unwrap();
        let sign = Side::Front.sign();
        let past = f + m + Vec3::new(0.156, 0.0, 0.0);
        let e = edge_contact(&s, at, past, sign, |_| true).expect("the edge u = 1");
        assert_eq!((e.at, e.f), (at, f));
        let w = e.beyond[0].unwrap();
        assert!(e.beyond[1].is_none(), "{:?}", e.beyond);
        assert!(
            w.dot(Vec3::new(1.0, 0.0, 0.0)) > 0.0 && w.y == 0.0 && w.z == 0.0,
            "{w:?}"
        );
        let holds = |x: Point3, beyond| {
            let floor = 4.0 * f64::EPSILON * (x - Point3::ORIGIN).length();
            offset_foot_holds(f, held_in, x, m, 1.0, beyond, floor, aim)
        };
        let up = f + m;
        assert!(holds(up + Vec3::new(0.156, 0.0, 0.0), e.beyond));
        assert!(holds(up, e.beyond));
        assert!(!holds(up + Vec3::new(0.156, 0.0, 0.0), [None, None]));
        assert!(!holds(up - Vec3::new(0.156, 0.0, 0.0), e.beyond));
        assert!(!holds(up + Vec3::new(0.0, 0.156, 0.0), e.beyond));
        assert!(edge_contact(&s, Point2::new(0.5, 0.5), past, sign, |_| true).is_none());
        let near = Point2::new(2.784_871_806_353_477e-17, 0.5);
        let past = s.point(Point2::new(0.0, 0.5)) + m - Vec3::new(0.156, 0.0, 0.0);
        let e = edge_contact(&s, near, past, sign, |_| true).expect("the edge u = 0");
        assert_eq!(e.at, Point2::new(0.0, 0.5));
        assert!(e.beyond[0].is_some_and(|w| w.x < 0.0) && e.beyond[1].is_none());
        assert!(edge_contact(&s, Point2::new(1e-12, 0.5), past, sign, |_| true).is_none());
    }

    /// Row PF7562: a wall `100 sqrt 2` long, a net from (0, 0) to (100, 100), and a ball of
    /// radius 14.13 against it with its centre 0.062 past the wall's end. A foot 1.4e-13
    /// short of the end is as near as the end to the last digit the squared distance (200)
    /// has, so the search may stop on it: it is read on the end, whose contact holds the
    /// centre, while the foot itself does not (0.062 off its normal). A foot 1e-9 short
    /// is farther than the end by 1.2e-10, which the distances do show: no search
    /// stops there, and it stays short.
    #[test]
    fn a_foot_its_distance_cannot_tell_from_the_walls_end_stands_on_it() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let long = 100.0 * 2f64.sqrt();
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 100.0],
            [100.0, 100.0, 0.0],
            [100.0, 100.0, 100.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        let u = KnotVector::new(1, vec![0.0, 0.0, long, long]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 100.0, 100.0]).unwrap();
        let wall = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let (r, past, z) = (14.132_192_192_261_973, 0.062, 85.867_807_807_738);
        let m = wall.normal(Point2::new(50.0, z), ABOVE).unwrap().as_vec();
        let along = Vec3::new(1.0, 1.0, 0.0) * 0.5f64.sqrt();
        let x = Point3::new(100.0, 100.0, z) + m * r + along * past;
        let floor = 4.0 * f64::EPSILON * (x - Point3::ORIGIN).length();
        let holds =
            |e: &EdgeFoot| offset_foot_holds(e.f, e.held_in, x, e.m, r, e.beyond, floor, 5e-6);
        let short = Point2::new(long - 1.4e-13, z);
        assert!(long - short.x > 4.0 * f64::EPSILON * long);
        let e = edge_contact(&wall, short, x, 1.0, holds).expect("the wall's end");
        assert_eq!(e.at, Point2::new(long, z));
        let own = wall.box_over(Extent2d::from_point(short).unwrap()).unwrap();
        let f = wall.point(short);
        assert!(!offset_foot_holds(
            f,
            own,
            x,
            m,
            r,
            [None, None],
            floor,
            5e-6
        ));
        let far = Point2::new(long - 1e-9, z);
        assert!(edge_contact(&wall, far, x, 1.0, |_| true).is_none());
    }

    /// Row `PF5799`: the search past a concave corner's open end is WR-609's reach where the
    /// crossing estimate lies within it, and that estimate and the reach again (search room)
    /// past it: one choice up front, with its step at the reach. The values are the rb 0.75
    /// lean joint's (disc chamfer 0.05, its reach 0.186603), with the wall chamfered 0.02,
    /// 0.05 and 0.1 (estimates 0.141679, 0.387856, 0.798152).
    #[test]
    fn a_concave_corner_s_search_is_the_reach_until_the_crossing_passes_it() {
        let reach = 0.186_603;
        assert_eq!(search_reach(reach, 0.0), reach);
        assert_eq!(search_reach(reach, 0.141_679), reach);
        assert_eq!(search_reach(reach, reach), reach);
        let over = f64::from_bits(reach.to_bits() + 1);
        assert_eq!(search_reach(reach, over), reach + over);
        assert_eq!(search_reach(reach, 0.387_856), reach + 0.387_856);
        assert_eq!(search_reach(reach, 0.798_152), reach + 0.798_152);
    }

    /// The rb 0.75 lean joint (`tests/lean_cylinders_joint.rs`): cylinder `a` of radius 1
    /// along `x` from -3 to 3, united with `b` of radius 0.75 from the origin along
    /// (cos 30, 0, sin 30); its joint edges on `a`'s end disc and on `a`'s wall.
    fn lean_joint() -> (Brep, Vec<EdgeId>, Vec<EdgeId>) {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::frame::Frame;
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let fa = Frame::new(
            Point3::new(-3.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let a = scx_testkit::bodies::made::cylinder(&fa, mm(1.0), mm(6.0), &doc)
            .unwrap()
            .body;
        let lean = 30f64.to_radians();
        let axis = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
        let fb = Frame::new(Point3::ORIGIN, axis, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let b = scx_testkit::bodies::made::cylinder(&fb, mm(0.75), mm(4.0), &doc)
            .unwrap()
            .body;
        let (stop, settings) = (Stop::new(), Settings::default());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&a, &b, BooleanOp::Union, &mut cx).unwrap().body;
        let (mut disc, mut wall) = (Vec::new(), Vec::new());
        for e in body.edges() {
            let Ok((c, [lo, hi])) = curve_of(&body, e.id()) else {
                continue;
            };
            let q = c.point(0.5 * (lo + hi));
            let v = Vec3::new(q.x, q.y, q.z);
            let on_b = ((v - axis * v.dot(axis)).length() - 0.75).abs() <= 1e-7;
            let r = fmath::hypot(q.y, q.z);
            if on_b && (q.x - 3.0).abs() <= 1e-7 {
                disc.push(e.id());
            } else if on_b && (r - 1.0).abs() <= 1e-7 {
                wall.push(e.id());
            }
        }
        (body, disc, wall)
    }

    /// Row `PF5799` (t2 1218zzGA): a budget that runs out partway through measuring a split
    /// run (the disc's two links, read at the run's middle) ends the estimate as `Exhausted`,
    /// though the corner needs no extra reach, at either end of the run and in either order.
    #[test]
    fn a_concave_crossing_keeps_a_budget_spent_partway_through_a_split_run() {
        let (body, disc, wall) = lean_joint();
        let stop = Stop::new();
        let size = Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(0.05)));
        let mut checked = 0;
        for edges in [disc.clone(), disc.iter().rev().copied().collect()] {
            let Ok(chain) = Chain::new(&body, &edges) else {
                continue;
            };
            // each open end of the run, and the rim's edge there (not the wall's joint)
            let ends: Vec<_> = disc
                .iter()
                .flat_map(|d| body.edge(*d).unwrap().ends())
                .collect();
            for v in &ends {
                if ends.iter().filter(|w| *w == v).count() != 1 {
                    continue;
                }
                let x = body.vertex(*v).unwrap();
                let Some(e) = x
                    .edges()
                    .map(scx_brep::Edge::id)
                    .find(|d| !disc.contains(d) && !wall.contains(d))
                else {
                    continue;
                };
                let end = usize::from(body.edge(e).unwrap().ends()[0] != *v);
                let r = read(
                    &body,
                    e,
                    curve_of(&body, e).unwrap().1[end],
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
                let asked: Vec<EdgeId> = disc.iter().copied().chain([e]).collect();
                let rims =
                    closed::Rims::new(&body)
                        .asked(&asked)
                        .asked_chains(vec![closed::AskedChain {
                            chain: chain.clone(),
                            size: size.clone(),
                            section: Section::Chord,
                        }]);
                let mine = (r.faces, [0.05, 0.05]);
                let mut whole = Budget::unlimited();
                let got =
                    concave_crossing(&body, &rims, e, (*v, end), mine, 5e-6, &mut whole, &stop);
                assert!(got.is_ok(), "{got:?}");
                for limit in 2..whole.used().min(6) {
                    let got = concave_crossing(
                        &body,
                        &rims,
                        e,
                        (*v, end),
                        mine,
                        5e-6,
                        &mut Budget::new(limit),
                        &stop,
                    );
                    assert!(
                        matches!(got, Err(TraceError::Exhausted(_))),
                        "limit {limit} of {}: {got:?}",
                        whole.used()
                    );
                }
                checked += 1;
            }
        }
        assert!(checked >= 2, "{checked}");
    }

    /// Row `PF5799`: a stop or an exhausted budget while the estimate reads the neighbouring
    /// chain passes through it; an estimate the rims cannot give (no asked chains: rims made
    /// outside a plan) is 0, WR-609 unchanged.
    #[test]
    fn a_concave_crossing_keeps_an_exhausted_budget_and_reads_no_neighbour_it_is_not_given() {
        let (body, disc, wall) = lean_joint();
        assert_eq!((disc.len(), wall.len()), (2, 1));
        let stop = Stop::new();
        let chain = [disc.clone(), disc.iter().rev().copied().collect()]
            .into_iter()
            .find_map(|edges| Chain::new(&body, &edges).ok())
            .unwrap();
        let size = Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(0.05)));
        let asked: Vec<EdgeId> = disc.iter().chain(&wall).copied().collect();
        let e = wall[0];
        // the wall edge's corner on the rim, where a disc edge (its neighbour) ends
        let ends = body.edge(e).unwrap().ends();
        let (v, end) = ends
            .into_iter()
            .zip([0, 1])
            .find(|(v, _)| {
                body.vertex(*v)
                    .is_some_and(|x| x.edges().any(|d| disc.contains(&d.id())))
            })
            .unwrap();
        let r = read(
            &body,
            e,
            curve_of(&body, e).unwrap().1[end],
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
        let mine = (r.faces, [0.05, 0.05]);
        let bare = closed::Rims::new(&body).asked(&asked);
        let got = concave_crossing(
            &body,
            &bare,
            e,
            (v, end),
            mine,
            5e-6,
            &mut Budget::unlimited(),
            &stop,
        );
        assert_eq!(got, Ok(0.0));
        let rims = closed::Rims::new(&body)
            .asked(&asked)
            .asked_chains(vec![closed::AskedChain {
                chain,
                size,
                section: Section::Chord,
            }]);
        let got = concave_crossing(
            &body,
            &rims,
            e,
            (v, end),
            mine,
            5e-6,
            &mut Budget::new(0),
            &stop,
        );
        assert!(matches!(got, Err(TraceError::Exhausted(_))), "{got:?}");
        let halted = Stop::new();
        halted.set();
        let got = concave_crossing(
            &body,
            &rims,
            e,
            (v, end),
            mine,
            5e-6,
            &mut Budget::unlimited(),
            &halted,
        );
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");
        let got = concave_crossing(
            &body,
            &rims,
            e,
            (v, end),
            mine,
            5e-6,
            &mut Budget::unlimited(),
            &stop,
        );
        assert!(got.is_ok(), "{got:?}");
    }

    /// Row `PF5771` (t2 1218zzFY): the own-face probe before a neighbour swap runs only where
    /// [`started`] reads its answer: from the middle, on the body's faces, where the foot
    /// starts outside a face not split at a join. A station error (the swap's other case), a
    /// start at a quarter, a face split at a join, or a trace past a face is left to the swap.
    #[test]
    fn the_own_face_probe_runs_only_where_started_reads_its_answer() {
        let (edge, face) = (EdgeId::from_raw(0), FaceId::from_raw(1));
        let joins = [Some(VertexId::from_raw(0)), None];
        let outside: Result<(), TraceError> = Err(TraceError::StartsOutside { edge, face });
        let station: Result<(), TraceError> = Err(TraceError::Station {
            edge,
            cause: StationError::ParamNotFinite { t: f64::NAN },
        });
        let whole = |_: FaceId| false;
        assert!(probes_own_start(&outside, None, &[], joins, whole));
        assert!(!probes_own_start(&station, None, &[], joins, whole));
        assert!(!probes_own_start(&outside, Some(0.25), &[], joins, whole));
        assert!(!probes_own_start(&outside, None, &[face], joins, whole));
        assert!(!probes_own_start(&outside, None, &[], [None; 2], whole));
        assert!(!probes_own_start(&outside, None, &[], joins, |_| true));
    }

    /// Row `PF5771` (t2 1218zzGM): where the own-face probe touches at a station and the full
    /// march from there fails, that failure is the answer: traced once, at that station only,
    /// no later station probed. A station off its faces is passed; none touching reads `None`.
    #[test]
    fn an_own_face_start_whose_march_fails_keeps_its_refusal() {
        let edge = EdgeId::from_raw(0);
        let (mut probed, mut traced) = (Vec::new(), Vec::new());
        let got = own_face_start(
            &[0.25, 0.5, 0.75],
            &mut (),
            |t, ()| {
                probed.push(t);
                Ok(if t < 0.5 {
                    OwnProbe::Off
                } else {
                    OwnProbe::Touches
                })
            },
            |t, ()| -> Result<(), TraceError> {
                traced.push(t);
                Err(TraceError::Smooth { edge })
            },
        );
        assert!(matches!(got, Some(Err(TraceError::Smooth { .. }))));
        assert_eq!(probed, [0.25, 0.5]);
        assert_eq!(traced, [0.5]);
        let none = own_face_start(
            &[0.25, 0.75],
            &mut (),
            |_, ()| Ok(OwnProbe::<()>::Off),
            |_, ()| -> Result<(), TraceError> { panic!("no station touches") },
        );
        assert!(none.is_none());
        let ok = own_face_start(
            &[0.25],
            &mut (),
            |_, ()| Ok(OwnProbe::Touches),
            |_, ()| Ok(7),
        );
        assert!(matches!(ok, Some(Ok((t, 7, false))) if t == 0.25));
    }
}
