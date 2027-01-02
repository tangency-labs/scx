// Written for solidcorex. Apache-2.0.
//! The blend definition's record (research 80, BL20): [`Blend`] written as its data and read
//! back through [`Blend::new`], so a stored round is the round that was built, to the bit.
//!
//! The record is the two supports, the spine, the size and the section, in that order. The
//! spine is its own curve: a joined spine's pieces ([`Spine`], row `PF2406`) are written by
//! the face kind that holds it (`blend_spined`, format version 14, [`put_pieces`]), and a
//! joined blend alone has no record.
//! A support is its surface, its side and its rail, then, where a chamfer held from the edge
//! rolled on past a seam ([`Support::leads`], format version 21), the faces it rolled off
//! ([`RolledOff`]; every one since format version 24, row `PF6336`): inputs of its stations,
//! so a support read without one would be another definition (row `PF5550`); and, where its
//! surface stands for an analytic one ([`Support::standing_for`], format version 25, row
//! `PF6347`), that surface with the scope it was proved over, an input of the exact class, proved
//! again on read. Nothing derived is stored: the exact
//! class ([`Blend::exact`]), the offset and the stations are all computed from the
//! definition, so none can disagree with it.
//!
//! The surfaces and rails are the geometry records ([`Surface`], [`Curve2`], [`Curve`]); a
//! support whose surface has no record (a procedural one, until it has) refuses to write with
//! [`WriteCause::NoRecord`], and writes nothing it could not read.
//!
//! A blend's face ([`BlendSurface`]) is its blend with the net that stands for it (row PF729):
//! the net is no function of the definition, so it is stored, as in the pin's record. Which
//! spans are certified is stored too, but no bound: reading proves those spans against the
//! blend again, as the pin does before the face is an operand, and the bound is that proof's.
//! So a face read back has the net, joints and labels of the face written, to the bit, and
//! writes the same record. Beside a rail joint a bound may be larger than the one written,
//! once, on the first read: the joint's box is proved again from its own middle, and the
//! bound covers both boxes. Later reads give the bound the first gave.

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::Length;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{
    ArcLengthMap, Blend, BlendError, BlendNet, Fullness, HoldLine, HoldSection, KnotLine, Law,
    LawRound, LeadIn, Measure, NetError, NetFit, NetJoint, NetParts, PartsCause, Piece, Rho,
    RolledOff, SavedFullness, SeamVertex, Section, Side, Size, SmoothOrder, SpanClaim, Spine,
    Support, Undecided,
};
use scx_surface::{BlendSurface, Procedural, ProceduralError, StandIn, Surface};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::geom::{Record, face_range, face_refused, no_record, surface_at};
use crate::offset::{put_place, take_place};
use crate::tag::Tag;
use crate::tags;
use crate::wire::{FORMAT_VERSION, Sink, Source, WrittenBy};

tags! {
    /// A [`Side`] on the wire, and whether the support is led ([`Support::leads`]): a led
    /// support's faces rolled off follow its rail.
    pub(crate) enum SideTag: "blend_side" {
        Front = 0, "front";
        Back = 1, "back";
        /// Format versions 21 to 23: one face rolled off, the first only where the support
        /// had several (row `PF6336`), so read only where there was one ([`take_one_lead`]).
        FrontLed = 2, "front_led";
        /// [`SideTag::FrontLed`] on the back.
        BackLed = 3, "back_led";
        /// Format versions 24 to 33: a list of every face rolled off, with no side of its seam
        /// ([`RolledOff::fin`], row `PF5695`): read from the blend ([`sided`]).
        FrontLeads = 4, "front_leads";
        /// [`SideTag::FrontLeads`] on the back.
        BackLeads = 5, "back_leads";
        /// Since format version 25: [`SideTag::Front`] on a support standing for an
        /// analytic surface ([`Support::standing_for`], row `PF6347`), which follows the rail.
        FrontStanding = 6, "front_standing";
        /// [`SideTag::FrontStanding`] on the back.
        BackStanding = 7, "back_standing";
        /// Format versions 25 to 33: [`SideTag::FrontLeads`] on a support standing for an
        /// analytic surface, which follows the rail, before the list (row `PF6347`).
        FrontLeadsStanding = 8, "front_leads_standing";
        /// [`SideTag::FrontLeadsStanding`] on the back.
        BackLeadsStanding = 9, "back_leads_standing";
        /// Since format version 34: a list of the faces rolled off, at least one, in the
        /// order [`Support::led_by`] added them (row `PF6336`), each with the leads it was
        /// itself rolled off after ([`put_chain`], row `PF1992`).
        FrontLeadsSided = 10, "front_leads_sided";
        /// [`SideTag::FrontLeadsSided`] on the back.
        BackLeadsSided = 11, "back_leads_sided";
        /// Since format version 34: [`SideTag::FrontLeadsSided`] on a support standing for an
        /// analytic surface, which follows the rail, before the list (rows `PF6347`, `PF1992`).
        FrontLeadsSidedStanding = 12, "front_leads_sided_standing";
        /// [`SideTag::FrontLeadsSidedStanding`] on the back.
        BackLeadsSidedStanding = 13, "back_leads_sided_standing";
    }
}

tags! {
    /// A [`Size`]'s kind.
    pub(crate) enum SizeTag: "blend_size" {
        Constant = 0, "constant";
        ChordWidth = 1, "chord_width";
        Offsets = 2, "offsets";
        Law = 3, "law";
        Setbacks = 4, "setbacks";
        BallLaw = 5, "ball_law";
        /// Format version 20's [`Size::Chords`], written before supports recorded their
        /// leads: refused on read ([`ReadCause::UnledChords`]).
        UnledChords = 6, "chords";
        /// [`Size::Chords`] since format version 21, its supports' leads recorded.
        /// Of a link its faces turn tangent at no end of.
        Chords = 7, "chords_led";
        /// Since format version 34: [`Size::Chords`] of a link whose faces turn tangent at an
        /// end, which it narrows to: after its distances which ends ([`EndsTag`], row
        /// `PF5703`).
        ChordsNarrowing = 8, "chords_narrowing";
        /// A cross-section [`Size::Law`] read along its edge's arc length (format version
        /// 28, row PF5833): [`SizeTag::Law`]'s fields, then the map's table.
        LawAlong = 9, "law_along";
        /// A rolling-ball [`Size::Law`] read along its edge's arc length (format version 28).
        BallLawAlong = 10, "ball_law_along";
        /// [`Size::Angled`], since format version 37: its distance, its angle and the support
        /// they are held at (row `PF9077`).
        Angled = 11, "angled";
    }
}

tags! {
    /// The ends of its link a held chamfer narrows to ([`Blend::narrows`]).
    pub(crate) enum EndsTag: "narrows_to" {
        Lower = 0, "lower";
        Upper = 1, "upper";
        Both = 2, "both";
    }
}

tags! {
    /// A [`Measure`] on the wire.
    pub(crate) enum MeasureTag: "law_measure" {
        Radius = 0, "radius";
        ChordWidth = 1, "chord_width";
    }
}

tags! {
    /// A [`Section`]'s kind.
    pub(crate) enum SectionTag: "blend_section" {
        Chord = 0, "chord";
        Circle = 1, "circle";
        Smooth = 2, "smooth";
        Conic = 3, "conic";
    }
}

tags! {
    /// A [`SmoothOrder`] on the wire.
    pub(crate) enum OrderTag: "smooth_order" {
        G2 = 0, "g2";
        G3 = 1, "g3";
        G4 = 2, "g4";
    }
}

tags! {
    /// A [`Fullness`] on the wire. One tag means one section whatever the version, and in a record
    /// without a header.
    pub(crate) enum FullnessTag: "fullness" {
        // as scx up to 0.6.0 defined them ([`SavedFullness`]), in every version
        EqualArea = 0, "equal_area";
        Unimodal = 1, "unimodal";
        // the lead-in's length follows (format version 39)
        LeadIn = 2, "lead_in";
        // held in between their supports (format version 40)
        EqualAreaHeld = 3, "equal_area_held";
        UnimodalHeld = 4, "unimodal_held";
    }
}

/// The format versions, first and last, whose writers spelled a field one way: a tag's, or of a
/// blend read so far, those that wrote every tag met.
#[derive(Debug, Clone, Copy)]
struct Written([u16; 2]);

impl Written {
    /// Every version.
    const ANY: Self = Self([1, FORMAT_VERSION]);

    /// This version and every one after it.
    const fn since(first: u16) -> Self {
        Self([first, FORMAT_VERSION])
    }

    /// The versions that wrote both, or `None` where no version did.
    fn and(self, Self([lo, hi]): Self) -> Option<Self> {
        let both = [self.0[0].max(lo), self.0[1].min(hi)];
        (both[0] <= both[1]).then_some(Self(both))
    }

    /// Refuses `tag`, read at `at`, in a record whose header names a version that did not write
    /// it: it is no tag of that version ([`ReadCause::BadTag`]). A record read without a header
    /// names none, and there the tags of one blend are held to each other ([`one_writer`]).
    fn check<R: Source, T: Tag>(self, r: &R, tag: T, at: usize) -> Result<Self, ReadError> {
        let [lo, hi] = self.0;
        if r.version().is_none_or(|v| lo <= v && v <= hi) {
            return Ok(self);
        }
        Err(ReadError::new(
            at,
            ReadCause::BadTag {
                record: T::RECORD,
                found: tag.code().into(),
            },
        ))
    }
}

/// The versions that wrote both `so_far` and the field of `record` read at `at`: refused there
/// where no one version did ([`ReadCause::NonCanonical`]), as a support with its leads' sides
/// beside one without them. Read on, the side of one would be told from the blend for both.
fn one_writer(
    so_far: Written,
    next: Written,
    record: &'static str,
    at: usize,
) -> Result<Written, ReadError> {
    so_far
        .and(next)
        .ok_or_else(|| ReadError::new(at, ReadCause::NonCanonical { record }))
}

/// The versions that wrote a conic between feet held from the edge ([`Size::from_edge`]).
const HELD_CONIC: Written = Written::since(43);

impl SideTag {
    /// The versions that wrote this tag. The one-lead tags are refused by their own cause
    /// ([`take_one_lead`]).
    const fn written(self) -> Written {
        match self {
            Self::Front | Self::Back => Written::ANY,
            Self::FrontLed | Self::BackLed => Written([21, 23]),
            Self::FrontLeads | Self::BackLeads => Written([24, 33]),
            Self::FrontStanding | Self::BackStanding => Written::since(25),
            Self::FrontLeadsStanding | Self::BackLeadsStanding => Written([25, 33]),
            Self::FrontLeadsSided
            | Self::BackLeadsSided
            | Self::FrontLeadsSidedStanding
            | Self::BackLeadsSidedStanding => Written::since(34),
        }
    }
}

impl FullnessTag {
    /// The versions that wrote this tag.
    const fn written(self) -> Written {
        match self {
            Self::EqualArea | Self::Unimodal => Written::ANY,
            Self::LeadIn => Written::since(39),
            Self::EqualAreaHeld | Self::UnimodalHeld => Written::since(40),
        }
    }
}

impl SizeTag {
    /// The versions that wrote this tag. Version 20's [`SizeTag::UnledChords`] is refused by its
    /// own cause in every version.
    const fn written(self) -> Written {
        match self {
            Self::Constant
            | Self::ChordWidth
            | Self::Offsets
            | Self::Law
            | Self::Setbacks
            | Self::BallLaw
            | Self::UnledChords => Written::ANY,
            Self::Chords => Written::since(21),
            Self::LawAlong | Self::BallLawAlong => Written::since(28),
            Self::ChordsNarrowing => Written::since(34),
            Self::Angled => Written::since(37),
        }
    }
}

/// The surface, the side's tag, then the rail; on a support standing for an analytic surface
/// ([`Support::standing_for`], format version 25, row `PF6347`) that surface; on a led support
/// ([`SideTag::FrontLeadsSided`], [`SideTag::BackLeadsSided`] and their standing tags) the list of
/// every face rolled off after it ([`put_chain`]), in order (row `PF6336`: before, only the first
/// was written, and a link led past both its ends read back led past one). A lead whose surface or
/// seam has no record refuses with [`WriteCause::NoRecord`], so a cache replays the operation
/// rather than store a support without it (row `PF5550`). Format versions 21 to 23 wrote one lead
/// with no count ([`SideTag::FrontLed`], [`SideTag::BackLed`]), read by [`take_one_lead`], and
/// versions 24 to 33 a list ([`SideTag::FrontLeads`], [`SideTag::BackLeads`] and, since 25, their
/// standing tags), none with the side of the seam a lead's face lies on: [`take_support`] says so
/// and [`sided`] reads it from the blend; a support read alone with such a lead is refused
/// ([`ReadCause::UnsidedLead`]). An empty list is no writer's spelling and is refused
/// ([`ReadCause::NonCanonical`]).
///
/// The analytic surface is an input of [`Blend::exact`]'s class, so it is written with the
/// scope it was proved over ([`StandIn`]): the uv box of the support's surface, four numbers
/// (`u` low, `v` low, `u` high, `v` high), and the accuracy in millimetres. A read never takes
/// it as written: it is proved again of the surface read, over that box, within that accuracy
/// and within the approximation tolerance of the model read into ([`Source::resolution`]),
/// whichever is the smaller ([`StandIn::proved`]), and refused with the cause where it is not
/// ([`ReadCause::StandIn`]). A record of before format version 25 has none, and its supports
/// stand for nothing: one of these tags in it is no tag of that version
/// ([`ReadCause::BadTag`]), whoever wrote it.
impl Record for Support {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.surface().put(w)?;
        let leads = self.leads();
        let claim = self.stand_in();
        w.tag(match (self.side(), leads.is_empty(), claim.is_some()) {
            (Side::Front, true, false) => SideTag::Front,
            (Side::Back, true, false) => SideTag::Back,
            (Side::Front, false, false) => SideTag::FrontLeadsSided,
            (Side::Back, false, false) => SideTag::BackLeadsSided,
            (Side::Front, true, true) => SideTag::FrontStanding,
            (Side::Back, true, true) => SideTag::BackStanding,
            (Side::Front, false, true) => SideTag::FrontLeadsSidedStanding,
            (Side::Back, false, true) => SideTag::BackLeadsSidedStanding,
        });
        self.rail().put(w)?;
        if let Some(claim) = claim {
            put_stand_in(w, claim)?;
        }
        if leads.is_empty() {
            Ok(())
        } else {
            w.list(leads, |w, lead| put_chain(w, lead))
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let read = take_support(r)?;
        match read.unsided {
            None => Ok(read.support),
            Some(at) => Err(ReadError::new(at, ReadCause::UnsidedLead)),
        }
    }
}

/// A support [`take_support`] read.
struct ReadSupport {
    support: Support,
    /// Where its side's tag stands.
    at: usize,
    /// The versions that wrote that tag.
    written: Written,
    /// Where its leads are spelled with no side of their seams ([`RolledOff::fin`]; format
    /// versions 21 to 33), the place of the tag that says so: each then stands with a side not
    /// read from the record, which [`sided`] gives it.
    unsided: Option<usize>,
}

/// A [`Support`]; a side's tag the header's version did not write is refused
/// ([`ReadCause::BadTag`]).
fn take_support<R: Source>(r: &mut R) -> Result<ReadSupport, ReadError> {
    let surface = Surface::take(r)?;
    let at = r.at();
    let tag: SideTag = r.tag()?;
    // the side, whether a list of leads follows and with their sides, whether it stands for a
    // surface
    let (side, led, standing) = match tag {
        SideTag::Front => (Side::Front, None, false),
        SideTag::Back => (Side::Back, None, false),
        SideTag::FrontLed => return take_one_lead(r, surface, Side::Front, at),
        SideTag::BackLed => return take_one_lead(r, surface, Side::Back, at),
        SideTag::FrontLeads => (Side::Front, Some(false), false),
        SideTag::BackLeads => (Side::Back, Some(false), false),
        SideTag::FrontStanding => (Side::Front, None, true),
        SideTag::BackStanding => (Side::Back, None, true),
        SideTag::FrontLeadsStanding => (Side::Front, Some(false), true),
        SideTag::BackLeadsStanding => (Side::Back, Some(false), true),
        SideTag::FrontLeadsSided => (Side::Front, Some(true), false),
        SideTag::BackLeadsSided => (Side::Back, Some(true), false),
        SideTag::FrontLeadsSidedStanding => (Side::Front, Some(true), true),
        SideTag::BackLeadsSidedStanding => (Side::Back, Some(true), true),
    };
    let written = tag.written().check(r, tag, at)?;
    let rail = Curve2::take(r)?;
    let support = if standing {
        let claim = take_stand_in(r, &surface)?;
        Support::standing_for(Arc::new(surface), side, rail, claim)
    } else {
        Support::new(Arc::new(surface), side, rail)
    };
    let Some(has_sides) = led else {
        return Ok(ReadSupport {
            support,
            at,
            written,
            unsided: None,
        });
    };
    let at_list = r.at();
    let leads = if has_sides {
        r.list(take_chain)?
    } else {
        r.list(take_unsided)?
    };
    if leads.is_empty() {
        return Err(ReadError::new(
            at_list,
            ReadCause::NonCanonical {
                record: SideTag::RECORD,
            },
        ));
    }
    Ok(ReadSupport {
        support: support.led_by_all(leads),
        at,
        written,
        unsided: (!has_sides).then_some(at),
    })
}

/// The rest of a led support of format versions 21 to 23, its side's tag read at `at`: the
/// rail, then one lead with no count (row `PF6768`). Under versions 21 and 22 a support held
/// at most one (`Support::lead` was an option, its list came at version 23, row `PF6113`), so
/// the lead is all there was. A version 23 support may have held more and wrote its first
/// alone: read only where the caller states a writer that gave the lead past the spine's start
/// first ([`WrittenBy::ScxMain`]) and this lead is not that one, so no other followed it. A
/// record read without a header states no version ([`Source::version`]) and is taken as one of
/// 23. Else refused at the tag ([`ReadCause::FirstLeadOnly`]), as in any other version, none of
/// which wrote these tags. The lead has no side of its seam ([`take_support`]).
fn take_one_lead<R: Source>(
    r: &mut R,
    surface: Surface,
    side: Side,
    at: usize,
) -> Result<ReadSupport, ReadError> {
    let first_only = || ReadError::new(at, ReadCause::FirstLeadOnly);
    let start_first = match (r.version(), r.writer()) {
        (Some(21 | 22), _) => false,
        (Some(23) | None, WrittenBy::ScxMain) => true,
        _ => return Err(first_only()),
    };
    let rail = Curve2::take(r)?;
    let lead = take_unsided(r)?;
    if start_first && matches!(lead.on, [None, Some(_)]) {
        return Err(first_only());
    }
    let support = Support::new(Arc::new(surface), side, rail).led_by(lead);
    Ok(ReadSupport {
        support,
        at,
        written: SideTag::FrontLed.written(),
        unsided: Some(at),
    })
}

/// `blend` with the sides its leads were recorded without (`unsided`: where, [`take_support`]),
/// read from the blend over the spine parameters `range` ([`Blend::with_lead_sides`]). Those
/// versions defined the section's way on across a seam as away from the spine's point, so that is
/// the side they meant; every record they read is read.
fn sided(blend: Blend, unsided: Option<usize>, range: [f64; 2]) -> Blend {
    if unsided.is_some() {
        blend.with_lead_sides(range)
    } else {
        blend
    }
}

/// The spine parameters a blend read with no net is on: a NURBS rail's domain, else the
/// stretch from its leads' joints, or 0, on by one unit each way (a line's rail bounds nothing).
fn unbounded_run(blend: &Blend) -> [f64; 2] {
    let [first, second] = blend.supports().each_ref().map(|s| match s.rail() {
        Curve2::Nurbs(n) => Some([n.domain().min(), n.domain().max()]),
        _ => None,
    });
    first.or(second).unwrap_or_else(|| {
        let joints = blend
            .supports()
            .iter()
            .flat_map(Support::leads)
            .flat_map(|l| l.on.into_iter().flatten());
        let [lo, hi] = joints.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], t| {
            [lo.min(t), hi.max(t)]
        });
        if lo <= hi {
            [lo - 1.0, hi + 1.0]
        } else {
            [-1.0, 1.0]
        }
    })
}

/// What a support stands for: the analytic surface, the uv box it was proved over and the
/// accuracy it was proved within.
fn put_stand_in<S: Sink>(w: &mut S, claim: &StandIn) -> Result<(), WriteError> {
    claim.surface().put(w)?;
    let (lo, hi) = (claim.over().min(), claim.over().max());
    for v in [lo.x, lo.y, hi.x, hi.y] {
        w.f64(v)?;
    }
    w.f64(claim.within().length().mm())
}

/// The claim [`put_stand_in`] wrote, proved again of `surface` ([`StandIn::proved`]; no
/// budget: the proof is bounded by its own pieces).
fn take_stand_in<R: Source>(r: &mut R, surface: &Surface) -> Result<StandIn, ReadError> {
    let at_claim = r.at();
    let claimed = Surface::take(r)?;
    let at = r.at();
    let [u0, v0, u1, v1] = [r.f64()?, r.f64()?, r.f64()?, r.f64()?];
    let over = (u0 <= u1 && v0 <= v1)
        .then(|| Extent2d::from_bounds(u0, v0, u1, v1))
        .flatten()
        .ok_or_else(|| ReadError::new(at, ReadCause::BadInterval))?;
    let at = r.at();
    let accuracy =
        |l: Length| Accuracy::new(l).ok_or_else(|| ReadError::new(at, ReadCause::BadAccuracy));
    let within = accuracy(Length::from_mm(r.f64()?))?;
    let allowed = accuracy(r.resolution().approx())?;
    let (budget, stop) = r.work();
    StandIn::proved(surface, claimed, over, within, allowed, budget, stop)
        .map_err(|e| ReadError::new(at_claim, ReadCause::StandIn(Box::new(e))))
}

/// Refuses to write a support used where what it stands for was not proved
/// ([`Blend::stand_ins_hold`]): no reader would take it.
fn stands<S: Sink>(w: &S, blend: &Blend, range: Option<Extent1d>) -> Result<(), WriteError> {
    blend
        .stand_ins_hold(range)
        .map_err(|_| no_record(w, "stand_in"))
}

/// [`stands`]'s check of a blend read.
fn stood(blend: &Blend, range: Option<Extent1d>, at: usize) -> Result<(), ReadError> {
    blend
        .stand_ins_hold(range)
        .map_err(|e| ReadError::new(at, ReadCause::StandIn(Box::new(e))))
}

/// A support's face rolled off ([`RolledOff`], row `PF5145`): its surface, the seam's curve,
/// the seam's parameter interval, the side of the seam the face lies on ([`RolledOff::fin`],
/// a sense, row `PF5695`, format version 34), the seed's `uv`, then the stretch of the spine
/// it is rolled off on ([`RolledOff::on`], format version 29): whether it has a lower bound
/// and, if so, the bound, then the same for the upper.
fn put_lead<S: Sink>(w: &mut S, lead: &RolledOff) -> Result<(), WriteError> {
    lead.surface.put(w)?;
    lead.seam.put(w)?;
    w.f64(lead.span[0])?;
    w.f64(lead.span[1])?;
    crate::geom::put_sense(w, lead.fin);
    w.f64(lead.seed.x)?;
    w.f64(lead.seed.y)?;
    for bound in lead.on {
        w.bool(bound.is_some());
        if let Some(t) = bound {
            w.f64(t)?;
        }
    }
    Ok(())
}

/// The most leads in one chain ([`RolledOff::before`]) a record is read with: a roll-on
/// chains at most eight pieces (scx-blend's `MOST_PIECES`), each one lead more; a longer
/// chain is refused ([`ReadCause::TooMany`]) before anything is read of it.
const MOST_LEADS: u32 = 16;

/// One entry of a support's leads (row `PF1992`): the length of its chain
/// ([`RolledOff::before`]; 1 where the spine's point lies on its face), then each lead
/// outermost first ([`put_lead`]), each followed by whether a vertex follows
/// ([`RolledOff::vertex`]) and, if so, its spine parameter and end. A chain past
/// [`MOST_LEADS`] is refused ([`WriteCause::TooMany`], t2 1218zzBX): its reader refuses it,
/// so written it would be a record that does not read back. Collecting stops at the lead
/// past the cap.
fn put_chain<S: Sink>(w: &mut S, lead: &RolledOff) -> Result<(), WriteError> {
    let mut chain = vec![lead];
    while let Some(earlier) = chain.last().and_then(|l| l.before.as_deref()) {
        chain.push(earlier);
        if u32::try_from(chain.len()).map_or(true, |n| n > MOST_LEADS) {
            return Err(WriteError::new(
                w.at(),
                WriteCause::TooMany {
                    count: chain.len(),
                    limit: MOST_LEADS,
                },
            ));
        }
    }
    w.count(chain.len())?;
    for l in chain {
        put_lead(w, l)?;
        w.bool(l.vertex.is_some());
        if let Some(v) = l.vertex {
            w.f64(v.t)?;
            w.bool(v.at_end);
        }
    }
    Ok(())
}

/// The chain [`put_chain`] wrote, its leads linked innermost first; a chain longer than
/// [`MOST_LEADS`] or of no lead is refused ([`ReadCause::TooMany`], [`ReadCause::Truncated`]).
fn take_chain<R: Source>(r: &mut R) -> Result<RolledOff, ReadError> {
    let at = r.at();
    let count = r.u32()?;
    if count > MOST_LEADS {
        return Err(ReadError::new(
            at,
            ReadCause::TooMany {
                count,
                limit: MOST_LEADS,
            },
        ));
    }
    let mut leads = Vec::new();
    for _ in 0..count {
        let mut lead = take_lead(r)?;
        if r.bool()? {
            lead.vertex = Some(SeamVertex {
                t: r.f64()?,
                at_end: r.bool()?,
            });
        }
        leads.push(lead);
    }
    let mut inner: Option<RolledOff> = None;
    while let Some(mut lead) = leads.pop() {
        lead.before = inner.take().map(Arc::new);
        inner = Some(lead);
    }
    inner.ok_or_else(|| ReadError::new(at, ReadCause::Truncated))
}

/// A face rolled off as format versions 21 to 33 wrote it: as [`put_lead`] with no side of the
/// seam, then the seed, then whether it is rolled off past a joint only and, if so, the joint's
/// spine parameter and whether past means after it. The side it stands with here is not the
/// record's ([`sided`] sets it).
fn take_unsided<R: Source>(r: &mut R) -> Result<RolledOff, ReadError> {
    let (surface, seam, span) = take_seam(r)?;
    let seed = Point2::new(r.f64()?, r.f64()?);
    let mut on = [None; 2];
    if r.bool()? {
        let joint = r.f64()?;
        on = if r.bool()? {
            [Some(joint), None]
        } else {
            [None, Some(joint)]
        };
    }
    Ok(RolledOff {
        surface: Arc::new(surface),
        seam,
        span,
        fin: Sense::Forward,
        seed,
        on,
        vertex: None,
        before: None,
    })
}

/// The surface rolled off, the seam's curve and its interval, as every version wrote them.
fn take_seam<R: Source>(r: &mut R) -> Result<(Surface, Curve, [f64; 2]), ReadError> {
    let surface = Surface::take(r)?;
    let seam = Curve::take(r)?;
    let at = r.at();
    let span = [r.f64()?, r.f64()?];
    if span[0] > span[1] {
        return Err(ReadError::new(at, ReadCause::BadInterval));
    }
    Ok((surface, seam, span))
}

/// The face rolled off [`put_lead`] wrote; an inverted seam interval or stretch is refused
/// ([`ReadCause::BadInterval`]).
fn take_lead<R: Source>(r: &mut R) -> Result<RolledOff, ReadError> {
    let (surface, seam, span) = take_seam(r)?;
    let fin = crate::geom::take_sense(r)?;
    let seed = Point2::new(r.f64()?, r.f64()?);
    let at = r.at();
    let mut on = [None; 2];
    for bound in &mut on {
        if r.bool()? {
            *bound = Some(r.f64()?);
        }
    }
    if matches!(on, [Some(lo), Some(hi)] if lo > hi) {
        return Err(ReadError::new(at, ReadCause::BadInterval));
    }
    Ok(RolledOff {
        surface: Arc::new(surface),
        seam,
        span,
        fin,
        seed,
        on,
        vertex: None,
        before: None,
    })
}

/// The size's tag and its length in millimetres (two for [`Size::Offsets`],
/// [`Size::Setbacks`] and [`Size::Chords`], the last followed by the ends it narrows to where
/// there is one, [`Blend::narrows`]; for a
/// [`Size::Law`] its measure, origin, scale and values).
fn put_size<S: Sink>(w: &mut S, blend: &Blend) -> Result<(), WriteError> {
    match *blend.size() {
        Size::Constant(l) => {
            w.tag(SizeTag::Constant);
            w.f64(l.mm())
        }
        Size::ChordWidth(l) => {
            w.tag(SizeTag::ChordWidth);
            w.f64(l.mm())
        }
        Size::Offsets([a, b]) => {
            w.tag(SizeTag::Offsets);
            w.f64(a.mm())?;
            w.f64(b.mm())
        }
        Size::Setbacks([a, b]) => {
            w.tag(SizeTag::Setbacks);
            w.f64(a.mm())?;
            w.f64(b.mm())
        }
        Size::Chords([a, b]) => {
            let ends = match blend.narrows() {
                [false, false] => None,
                [true, false] => Some(EndsTag::Lower),
                [false, true] => Some(EndsTag::Upper),
                [true, true] => Some(EndsTag::Both),
            };
            w.tag(ends.map_or(SizeTag::Chords, |_| SizeTag::ChordsNarrowing));
            w.f64(a.mm())?;
            w.f64(b.mm())?;
            if let Some(ends) = ends {
                w.tag(ends);
            }
            Ok(())
        }
        Size::Angled {
            distance,
            angle,
            on,
        } => {
            w.tag(SizeTag::Angled);
            w.f64(distance.mm())?;
            w.f64(angle)?;
            w.count(on)
        }
        Size::Law(ref law) => {
            w.tag(match (law.round(), law.arc_length().is_some()) {
                (LawRound::CrossSection, false) => SizeTag::Law,
                (LawRound::RollingBall, false) => SizeTag::BallLaw,
                (LawRound::CrossSection, true) => SizeTag::LawAlong,
                (LawRound::RollingBall, true) => SizeTag::BallLawAlong,
            });
            w.tag(match law.measure() {
                Measure::Radius => MeasureTag::Radius,
                Measure::ChordWidth => MeasureTag::ChordWidth,
            });
            w.f64(law.origin())?;
            w.f64(law.scale())?;
            w.list(law.values(), |w, &v| w.f64(v))?;
            match law.arc_length() {
                Some(map) => put_map(w, map),
                None => Ok(()),
            }
        }
        #[allow(unreachable_patterns)]
        _ => Err(no_record(w, "blend_size")),
    }
}

/// The size [`put_size`] wrote and the ends it narrows to, of a blend whose supports the versions
/// `supports` wrote; a kind the header's version did not write is refused ([`ReadCause::BadTag`]),
/// and one none of `supports` did ([`one_writer`]).
fn take_size<R: Source>(r: &mut R, supports: Written) -> Result<(Size, [bool; 2]), ReadError> {
    let mut narrows = [false; 2];
    let at = r.at();
    let kind: SizeTag = r.tag()?;
    let written = kind.written().check(r, kind, at)?;
    one_writer(supports, written, SizeTag::RECORD, at)?;
    let mm = Length::from_mm;
    let size = match kind {
        SizeTag::Constant => Size::Constant(mm(r.f64()?)),
        SizeTag::ChordWidth => Size::ChordWidth(mm(r.f64()?)),
        SizeTag::Offsets => {
            let a = mm(r.f64()?);
            Size::Offsets([a, mm(r.f64()?)])
        }
        SizeTag::Setbacks => {
            let a = mm(r.f64()?);
            Size::Setbacks([a, mm(r.f64()?)])
        }
        SizeTag::Chords | SizeTag::ChordsNarrowing => {
            let a = mm(r.f64()?);
            let size = Size::Chords([a, mm(r.f64()?)]);
            if kind == SizeTag::ChordsNarrowing {
                narrows = match r.tag()? {
                    EndsTag::Lower => [true, false],
                    EndsTag::Upper => [false, true],
                    EndsTag::Both => [true; 2],
                };
            }
            size
        }
        SizeTag::Angled => Size::Angled {
            distance: mm(r.f64()?),
            angle: r.f64()?,
            on: r.count()?,
        },
        // format version 20 wrote no support's lead, so its supports may stand for
        // another definition than the one built (row PF5550): refused, not guessed
        SizeTag::UnledChords => return Err(ReadError::new(at, ReadCause::UnledChords)),
        SizeTag::Law => Size::Law(take_law(r, LawRound::CrossSection)?),
        SizeTag::BallLaw => Size::Law(take_law(r, LawRound::RollingBall)?),
        SizeTag::LawAlong => {
            let law = take_law(r, LawRound::CrossSection)?;
            Size::Law(law.along(Arc::new(take_map(r)?)))
        }
        SizeTag::BallLawAlong => {
            let law = take_law(r, LawRound::RollingBall)?;
            Size::Law(law.along(Arc::new(take_map(r)?)))
        }
    };
    Ok((size, narrows))
}

/// A law's arc-length map (row PF5833): its interval, `s0` and scale, and its table, a
/// count then six values a node (`t`, `s`, `s'` and `s''` from below and from above). The
/// table is written whole, so a body read back reads its law exactly as it was built.
fn put_map<S: Sink>(w: &mut S, map: &ArcLengthMap) -> Result<(), WriteError> {
    let [t0, t1] = map.interval();
    let [s0, scale] = map.normal();
    for v in [t0, t1, s0, scale] {
        w.f64(v)?;
    }
    w.count(map.table().count())?;
    for row in map.table() {
        for v in row {
            w.f64(v)?;
        }
    }
    Ok(())
}

/// [`put_map`]'s map read back through [`ArcLengthMap::from_table`].
fn take_map<R: Source>(r: &mut R) -> Result<ArcLengthMap, ReadError> {
    let at = r.at();
    let (t0, t1) = (r.f64()?, r.f64()?);
    let (s0, scale) = (r.f64()?, r.f64()?);
    let n = r.count()?;
    let mut rows = Vec::new();
    for _ in 0..n {
        let mut row = [0.0; 6];
        for slot in &mut row {
            *slot = r.f64()?;
        }
        rows.push(row);
    }
    ArcLengthMap::from_table([t0, t1], &rows, [s0, scale])
        .map_err(|e| ReadError::new(at, ReadCause::LawMap(e)))
}

/// A law's measure, origin, scale and values, read back through [`Law::new`] for `round`
/// (its size tag).
fn take_law<R: Source>(r: &mut R, round: LawRound) -> Result<Law, ReadError> {
    let measure = match r.tag()? {
        MeasureTag::Radius => Measure::Radius,
        MeasureTag::ChordWidth => Measure::ChordWidth,
    };
    let at = r.at();
    let (origin, scale) = (r.f64()?, r.f64()?);
    let values = r.list(Source::f64)?;
    Law::new(measure, round, &values, origin, scale)
        .map_err(|e| ReadError::new(at, ReadCause::Law(Box::new(e))))
}

/// The section's tag, then a Gⁿ section's order and fullness (a lead-in's with its length) or a
/// conic's `rho`.
impl Record for Section {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match *self {
            Self::Chord => {
                w.tag(SectionTag::Chord);
                Ok(())
            }
            Self::Circle => {
                w.tag(SectionTag::Circle);
                Ok(())
            }
            Self::Smooth { order, fullness } => {
                w.tag(SectionTag::Smooth);
                w.tag(match order {
                    SmoothOrder::G2 => OrderTag::G2,
                    SmoothOrder::G3 => OrderTag::G3,
                    SmoothOrder::G4 => OrderTag::G4,
                });
                match fullness {
                    Fullness::EqualArea => w.tag(FullnessTag::EqualAreaHeld),
                    Fullness::Unimodal => w.tag(FullnessTag::UnimodalHeld),
                    Fullness::Saved(SavedFullness::EqualArea) => w.tag(FullnessTag::EqualArea),
                    Fullness::Saved(SavedFullness::Unimodal) => w.tag(FullnessTag::Unimodal),
                    Fullness::LeadIn(l) => {
                        w.tag(FullnessTag::LeadIn);
                        w.f64(l.get())?;
                    }
                    #[allow(unreachable_patterns)]
                    _ => return Err(no_record(w, "fullness")),
                }
                Ok(())
            }
            Self::Conic(rho) => {
                w.tag(SectionTag::Conic);
                w.f64(rho.get())
            }
            #[allow(unreachable_patterns)]
            _ => Err(no_record(w, "blend_section")),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        take_section(r, Written::ANY)
    }
}

/// A [`Section`] of a blend whose supports the versions `supports` wrote. A fullness the header's
/// version did not write is refused ([`ReadCause::BadTag`]), and one no version wrote beside those
/// supports too ([`one_writer`]).
fn take_section<R: Source>(r: &mut R, supports: Written) -> Result<Section, ReadError> {
    let kind: SectionTag = r.tag()?;
    Ok(match kind {
        SectionTag::Chord => Section::Chord,
        SectionTag::Circle => Section::Circle,
        SectionTag::Smooth => {
            let order = match r.tag()? {
                OrderTag::G2 => SmoothOrder::G2,
                OrderTag::G3 => SmoothOrder::G3,
                OrderTag::G4 => SmoothOrder::G4,
            };
            let at = r.at();
            let tag: FullnessTag = r.tag()?;
            let written = tag.written().check(r, tag, at)?;
            one_writer(supports, written, FullnessTag::RECORD, at)?;
            let fullness = match tag {
                FullnessTag::EqualArea => Fullness::Saved(SavedFullness::EqualArea),
                FullnessTag::Unimodal => Fullness::Saved(SavedFullness::Unimodal),
                FullnessTag::EqualAreaHeld => Fullness::EqualArea,
                FullnessTag::UnimodalHeld => Fullness::Unimodal,
                FullnessTag::LeadIn => {
                    let at = r.at();
                    LeadIn::new(r.f64()?)
                        .map(Fullness::LeadIn)
                        .map_err(|e| ReadError::new(at, ReadCause::Section(Box::new(e))))?
                }
            };
            Section::Smooth { order, fullness }
        }
        SectionTag::Conic => {
            let at = r.at();
            let rho = r.f64()?;
            Rho::new(rho)
                .map(Section::Conic)
                .map_err(|e| ReadError::new(at, ReadCause::Section(Box::new(e))))?
        }
    })
}

/// The two supports, the spine, the size and the section; read back through
/// [`Blend::new`], whose refusal is the cause ([`ReadCause::Blend`]).
impl Record for Blend {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        if !self.spine().is_single() {
            return Err(no_record(w, "blend_spine"));
        }
        // it is written with its face alone
        if !self.two_sided() {
            return Err(no_record(w, "blend_hold_line"));
        }
        stands(w, self, None)?;
        put_fields(w, self)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = r.at();
        let (blend, unsided) = take_blend(r)?;
        stood(&blend, None, at)?;
        let run = unbounded_run(&blend);
        Ok(sided(blend, unsided, run))
    }
}

/// A [`Blend`], and where a support of it was recorded with no side of its leads' seams
/// ([`take_support`]). Where one was, no lead of the blend has its side recorded, whatever the
/// header or without one ([`one_writer`]), so [`sided`] sets none that was read.
fn take_blend<R: Source>(r: &mut R) -> Result<(Blend, Option<usize>), ReadError> {
    let (a, b) = (take_support(r)?, take_support(r)?);
    let supports = one_writer(a.written, b.written, SideTag::RECORD, b.at)?;
    let unsided = a.unsided.or(b.unsided);
    let spine = Curve::take(r)?;
    let at = r.at();
    let (size, narrows) = take_size(r, supports)?;
    let section_at = r.at();
    let section = take_section(r, supports)?;
    if size.from_edge() && matches!(section, Section::Conic(_)) {
        let written = HELD_CONIC.check(r, SectionTag::Conic, section_at)?;
        one_writer(supports, written, SectionTag::RECORD, section_at)?;
        // only a chord narrows ([`Blend::narrowing_to`]): the ends would be dropped without a word
        if narrows != [false; 2] {
            let record = SizeTag::RECORD;
            return Err(ReadError::new(at, ReadCause::NonCanonical { record }));
        }
    }
    Blend::new([a.support, b.support], spine, size, section)
        .map(|blend| (blend.narrowing_to(narrows), unsided))
        .map_err(|e| ReadError::new(at, ReadCause::Blend(Box::new(e))))
}

/// [`Blend`]'s fields, its spine's own curve for the spine.
fn put_fields<S: Sink>(w: &mut S, blend: &Blend) -> Result<(), WriteError> {
    let [a, b] = blend.supports();
    a.put(w)?;
    b.put(w)?;
    blend.spine().own().put(w)?;
    put_size(w, blend)?;
    blend.section().put(w)
}

/// A joined spine's pieces past its own curve, before then after, each nearest first.
pub(crate) type Pieces = (Vec<Piece>, Vec<Piece>);

/// A joined spine's pieces (the `blend_spined` kind, format version 14, row `PF2406`): those
/// before its own curve, then those after, each nearest first, each its curve, its joint,
/// its parameter there, its scale and its gap.
pub(crate) fn put_pieces<S: Sink>(w: &mut S, spine: &Spine) -> Result<(), WriteError> {
    let put = |w: &mut S, p: &Piece| -> Result<(), WriteError> {
        p.curve.put(w)?;
        w.f64(p.joint)?;
        w.f64(p.at)?;
        w.f64(p.scale)?;
        w.f64(p.gap)
    };
    w.list(spine.before(), put)?;
    w.list(spine.after(), put)
}

/// The pieces [`put_pieces`] wrote.
pub(crate) fn take_pieces<R: Source>(r: &mut R) -> Result<Pieces, ReadError> {
    let take = |r: &mut R| -> Result<Piece, ReadError> {
        Ok(Piece {
            curve: Curve::take(r)?,
            joint: r.f64()?,
            at: r.f64()?,
            scale: r.f64()?,
            gap: r.f64()?,
        })
    };
    Ok((r.list(take)?, r.list(take)?))
}

/// `blend` with its spine run on along `pieces` ([`Spine::from_pieces`]); a refusal is the
/// blend's ([`BlendError::Spine`]) at `at`.
fn respined(blend: Blend, pieces: Option<Pieces>, at: usize) -> Result<Blend, ReadError> {
    let Some((before, after)) = pieces else {
        return Ok(blend);
    };
    let refused = |e| ReadError::new(at, ReadCause::Blend(Box::new(e)));
    let spine = Spine::from_pieces(blend.spine().own().clone(), before, after)
        .map_err(|cause| refused(BlendError::Spine { cause }))?;
    Blend::new(
        blend.supports().clone(),
        spine,
        blend.size().clone(),
        blend.section(),
    )
    .map(|b| b.narrowing_to(blend.narrows()))
    .map_err(refused)
}

// ---- a blend's face ----------------------------------------------------------------------

tags! {
    /// A [`NetFit`] on the wire.
    pub(crate) enum FitTag: "blend_fit" {
        Exact = 0, "exact";
        Reduce = 1, "reduce";
        Taper = 2, "taper";
    }
}

tags! {
    /// A crossed knot line's parameter.
    pub(crate) enum LineTag: "joint_axis" {
        U = 0, "u";
        V = 1, "v";
    }
}

tags! {
    /// A [`SpanProof`] on the wire.
    pub(crate) enum ProofTag: "span_proof" {
        Certified = 0, "certified";
        NoSeries = 1, "no_series";
        Break = 2, "break";
        Floor = 3, "floor";
        Budget = 4, "budget";
        Sampled = 5, "sampled";
        Closing = 6, "closing";
        Deferred = 7, "deferred";
    }
}

/// A sampled distance: whether one was found, then it. An infinite one is the net's word
/// for none, and a record holds only finite numbers.
fn put_sampled<S: Sink>(w: &mut S, sampled: f64) -> Result<(), WriteError> {
    let found = sampled != f64::INFINITY;
    w.bool(found);
    if found { w.f64(sampled) } else { Ok(()) }
}

fn take_sampled<R: Source>(r: &mut R) -> Result<f64, ReadError> {
    if r.bool()? {
        r.f64()
    } else {
        Ok(f64::INFINITY)
    }
}

fn put_claim<S: Sink>(w: &mut S, claim: SpanClaim) -> Result<(), WriteError> {
    match claim {
        SpanClaim::Certified => {
            w.tag(ProofTag::Certified);
            Ok(())
        }
        SpanClaim::Unproven { sampled, why } => {
            w.tag(match why {
                Undecided::NoSeries => ProofTag::NoSeries,
                Undecided::Break => ProofTag::Break,
                Undecided::Floor => ProofTag::Floor,
                Undecided::Budget => ProofTag::Budget,
                Undecided::Sampled => ProofTag::Sampled,
                Undecided::Deferred => ProofTag::Deferred,
                _ => return Err(no_record(w, ProofTag::RECORD)),
            });
            put_sampled(w, sampled)
        }
        SpanClaim::Closing { gap, sampled } => {
            w.tag(ProofTag::Closing);
            w.f64(gap)?;
            put_sampled(w, sampled)
        }
    }
}

fn take_claim<R: Source>(r: &mut R) -> Result<SpanClaim, ReadError> {
    let why = match r.tag()? {
        ProofTag::Certified => return Ok(SpanClaim::Certified),
        ProofTag::Closing => {
            return Ok(SpanClaim::Closing {
                gap: r.f64()?,
                sampled: take_sampled(r)?,
            });
        }
        ProofTag::NoSeries => Undecided::NoSeries,
        ProofTag::Break => Undecided::Break,
        ProofTag::Floor => Undecided::Floor,
        ProofTag::Budget => Undecided::Budget,
        ProofTag::Sampled => Undecided::Sampled,
        ProofTag::Deferred => Undecided::Deferred,
    };
    let sampled = take_sampled(r)?;
    Ok(SpanClaim::Unproven { sampled, why })
}

/// A rail joint: its parameter, the line crossed (support, axis, knot), the side the
/// stations below it are on, then the box its proof holds over.
fn put_joint<S: Sink>(w: &mut S, j: &NetJoint) -> Result<(), WriteError> {
    let (line, (ts, x)) = (j.line(), j.over());
    w.f64(j.t())?;
    w.bool(line.support != 0);
    w.tag(match line.axis {
        ParamAxis::U => LineTag::U,
        ParamAxis::V => LineTag::V,
    });
    w.f64(line.knot)?;
    w.bool(j.low_below());
    for i in [ts].into_iter().chain(x) {
        w.f64(i.lo)?;
        w.f64(i.hi)?;
    }
    Ok(())
}

fn take_joint<R: Source>(r: &mut R, at: usize) -> Result<NetJoint, ReadError> {
    let t = r.f64()?;
    let line = KnotLine {
        support: usize::from(r.bool()?),
        axis: match r.tag()? {
            LineTag::U => ParamAxis::U,
            LineTag::V => ParamAxis::V,
        },
        knot: r.f64()?,
    };
    let low_below = r.bool()?;
    let mut over = [Ivl::from(0.0); 5];
    for i in &mut over {
        *i = Ivl {
            lo: r.f64()?,
            hi: r.f64()?,
        };
    }
    let [ts, x @ ..] = over;
    NetJoint::new(t, line, low_below, ts, x)
        .ok_or_else(|| net_refused(at)(NetError::Parts(PartsCause::Joint)))
}

fn net_refused(at: usize) -> impl Fn(NetError) -> ReadError {
    move |e| face_refused(at)(ProceduralError::BlendNet(e))
}

/// A blend's face ([`BlendSurface`]): the blend, the tolerance and the fit its net was built
/// to, the rail joints it meets, what each span claims, the net, then the placement (its
/// three axes and translation, 12 numbers) and the two flips. The net is the blend's own,
/// before the placement: the face's is that one mapped, the same for a face built and one
/// read. So the face read is the face written, to the bit but for the bounds beside a joint
/// (the module doc), however its net was made: built in one run, closed at a tangent end,
/// widened, or sampled.
pub(crate) fn put_face<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    let base = b.base();
    stands(w, base.blend(), Some(base.along()))?;
    put_fields(w, base.blend())?;
    w.line();
    w.f64(base.tolerance())?;
    let (tag, bound) = match base.fit() {
        NetFit::Exact => (FitTag::Exact, None),
        NetFit::Reduce { bound } => (FitTag::Reduce, Some(bound)),
        NetFit::Taper { bound } => (FitTag::Taper, Some(bound)),
        _ => return Err(no_record(w, FitTag::RECORD)),
    };
    w.tag(tag);
    if let Some(bound) = bound {
        w.f64(bound)?;
    }
    w.list(base.joints(), put_joint)?;
    w.list(base.spans(), |w, s| put_claim(w, s.proof().into()))?;
    w.line();
    base.hermite().put(w)?;
    w.line();
    put_placing(w, b)
}

/// The face [`put_face`] wrote. The net's form is checked against the blend's
/// and every span claimed certified is proved again ([`BlendNet::from_parts`]), so a
/// certificate is never the writer's word; a net that fails is refused
/// ([`NetError::NotProved`]), not rebuilt. With `across` (the `blend_across` kind, format
/// version 8), the section's `t` range past its feet follows ([`BlendSurface::across`]),
/// and the face is continued past them again from the net read.
pub(crate) fn take_face<R: Source>(
    r: &mut R,
    at: usize,
    across: bool,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    take_parts(r, at, Kind::Face(across), pieces)
}

/// A revolution net's face (the `blend_revolved` kind, format version 12): [`put_face`]'s
/// fields, then the net's run in spine parameters (its `u` knots are the arcs map's, ruled
/// 12-06 "exact rational rounds, amended"), then whether the section's `t` range past its
/// feet follows ([`BlendSurface::across`]) and, if so, that range.
pub(crate) fn put_revolved<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    put_face(w, b)?;
    let run = b.base().along();
    w.f64(run.min())?;
    w.f64(run.max())?;
    w.bool(b.across().is_some());
    if let Some(across) = b.across() {
        w.f64(across.min())?;
        w.f64(across.max())?;
    }
    Ok(())
}

/// The face [`put_revolved`] wrote: the net built again over its run, which must be the
/// net read to the bit ([`BlendNet::from_parts`]).
pub(crate) fn take_revolved<R: Source>(
    r: &mut R,
    at: usize,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    take_parts(r, at, Kind::Revolved, pieces)
}

/// A coarsened net's face (the `blend_coarse` kind, format version 13, row PF2287):
/// [`put_face`]'s fields, the certified net among them, then the reserve the net was
/// coarsened with ([`BlendNet::coarsened`]), then whether the section's `t` range past its
/// feet follows ([`BlendSurface::across`]) and, if so, that range.
pub(crate) fn put_coarse<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    put_face(w, b)?;
    w.f64(b.base().reserve().unwrap_or(f64::NAN))?;
    w.bool(b.across().is_some());
    if let Some(across) = b.across() {
        w.f64(across.min())?;
        w.f64(across.max())?;
    }
    Ok(())
}

/// The face [`put_coarse`] wrote: the certified net proved again, then coarsened again with
/// the reserve read, the same net to the bit ([`BlendNet::from_parts`]).
pub(crate) fn take_coarse<R: Source>(
    r: &mut R,
    at: usize,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    take_parts(r, at, Kind::Coarse, pieces)
}

/// Which blend face [`take_parts`] reads: what follows the fields [`put_face`] writes.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// Nothing, or with `true` the `t` range past the feet.
    Face(bool),
    /// The run and the range's flag ([`put_revolved`]).
    Revolved,
    /// The reserve and the range's flag ([`put_coarse`]).
    Coarse,
}

fn take_parts<R: Source>(
    r: &mut R,
    at: usize,
    kind: Kind,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    let at_blend = r.at();
    let (blend, unsided) = take_blend(r)?;
    let blend = respined(blend, pieces, at_blend)?;
    r.line();
    let tolerance = r.f64()?;
    let fit = match r.tag()? {
        FitTag::Exact => NetFit::Exact,
        FitTag::Reduce => NetFit::Reduce { bound: r.f64()? },
        FitTag::Taper => NetFit::Taper { bound: r.f64()? },
    };
    let joints = r.list(|r| take_joint(r, at))?;
    let claims = r.list(take_claim)?;
    r.line();
    let net = NurbsSurface::take(r)?;
    r.line();
    let mut parts = NetParts {
        blend,
        tolerance,
        fit,
        joints,
        claims,
        net,
        revolved: None,
        // the `blend_coarse` kind's, read below
        reserve: None,
    };
    let (place, flip) = take_placing(r)?;
    let across = match kind {
        Kind::Face(across) => across,
        Kind::Revolved => {
            let (lo, hi) = (r.f64()?, r.f64()?);
            parts.revolved = Some(face_range(lo, hi, at)?);
            r.bool()?
        }
        Kind::Coarse => {
            let reserve = r.f64()?;
            if !(reserve.is_finite() && reserve >= 0.0) {
                return Err(face_refused(at)(ProceduralError::NotFinite));
            }
            parts.reserve = Some(reserve);
            r.bool()?
        }
    };
    let run = parts
        .revolved
        .unwrap_or_else(|| parts.net.knot_vector(ParamAxis::U).domain());
    let run = [run.min(), run.max()];
    parts.blend = sided(parts.blend, unsided, run);
    let across = if across {
        let (lo, hi) = (r.f64()?, r.f64()?);
        Some(face_range(lo, hi, at)?)
    } else {
        None
    };
    let (budget, stop) = r.work();
    // the net is copied where it is placed or reversed
    let points = parts.net.points().points().len() as u64;
    let net = BlendNet::from_parts_within(parts, budget, stop).map_err(net_refused(at))?;
    budget
        .charge(points)
        .map_err(|e| net_refused(at)(NetError::Exhausted(e)))?;
    stood(net.blend(), Some(net.along()), at_blend)?;
    let face = BlendSurface::placed_across(net, &place, flip, across).map_err(surface_at(at))?;
    let p = Procedural::new(face).map_err(face_refused(at))?;
    stop.check()
        .map_err(|_| net_refused(at)(NetError::Stopped))?;
    Ok(Surface::Procedural(Arc::new(p)))
}

/// The face of a round held on an edge (the `blend_hold_line` kind, format version 41): its blend's
/// fields; the edge, its curve, its run, the kept support and the least radius; the net's run,
/// tolerance and net; the placing; and the part of the section it is over, where that is not all
/// of it. What the net was measured at is measured again on reading.
pub(crate) fn put_hold_line<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    let base = b.base();
    let Some(hl) = base.blend().hold_line() else {
        return Err(no_record(w, "blend_hold_line"));
    };
    stands(w, base.blend(), Some(base.along()))?;
    put_fields(w, base.blend())?;
    w.line();
    w.bool(hl.kept_support != 0);
    hl.cliff_curve.put(w)?;
    w.f64(hl.cliff_span[0])?;
    w.f64(hl.cliff_span[1])?;
    w.f64(hl.min_effective_r.mm())?;
    w.line();
    w.f64(base.along().min())?;
    w.f64(base.along().max())?;
    w.f64(base.tolerance())?;
    w.line();
    base.hermite().put(w)?;
    w.line();
    put_placing(w, b)?;
    w.bool(b.across().is_some());
    if let Some(across) = b.across() {
        w.f64(across.min())?;
        w.f64(across.max())?;
    }
    Ok(())
}

/// The face [`put_hold_line`] wrote, asked what one newly made is asked
/// ([`Blend::with_hold_line`], [`BlendNet::from_hold_line`]), within the reader's budget
/// ([`Source::work`]), using `section`.
pub(crate) fn take_hold_line<R: Source>(
    r: &mut R,
    at: usize,
    section: HoldSection,
) -> Result<Surface, ReadError> {
    let run = |r: &mut R| -> Result<Extent1d, ReadError> {
        let (lo, hi) = (r.f64()?, r.f64()?);
        face_range(lo, hi, at)
    };
    let at_blend = r.at();
    // (its supports have no leads, so none was read without its side)
    let (blend, _) = take_blend(r)?;
    r.line();
    let at_edge = r.at();
    let hold_line = HoldLine {
        kept_support: usize::from(r.bool()?),
        cliff_curve: Curve::take(r)?,
        cliff_span: [r.f64()?, r.f64()?],
        min_effective_r: Length::from_mm(r.f64()?),
        section,
    };
    let (budget, stop) = r.work();
    let blend = blend
        .with_hold_line(hold_line, budget, stop)
        .map_err(|e| ReadError::new(at_edge, ReadCause::Blend(Box::new(e))))?;
    r.line();
    let along = run(r)?;
    let tolerance = r.f64()?;
    r.line();
    let net = NurbsSurface::take(r)?;
    r.line();
    let (place, flip) = take_placing(r)?;
    let across = if r.bool()? { Some(run(r)?) } else { None };
    let (budget, stop) = r.work();
    let net = BlendNet::from_hold_line(blend, along, tolerance, net, budget, stop)
        .map_err(net_refused(at))?;
    stood(net.blend(), Some(net.along()), at_blend)?;
    let face = BlendSurface::placed_across(net, &place, flip, across).map_err(surface_at(at))?;
    let p = Procedural::new(face).map_err(face_refused(at))?;
    Ok(Surface::Procedural(Arc::new(p)))
}

/// The blend's face of format versions 1 and 2, which stored no net: the blend, the run, the
/// tolerance and the fit, then the placing. Its net is built again, within the reader's budget
/// ([`Source::work`]). That is the face written where its net was built in one
/// certified run; a net sampled, closed at a tangent end, joined or widened reads back as
/// another one or is refused, which is why version 3 stores it.
pub(crate) fn take_rebuilt<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let (blend, unsided) = take_blend(r)?;
    r.line();
    let (t0, t1, tolerance) = (r.f64()?, r.f64()?, r.f64()?);
    let blend = sided(blend, unsided, [t0, t1]);
    let at_fit = r.at();
    let (code, bound) = (r.u8()?, r.f64()?);
    r.line();
    let (place, flip) = take_placing(r)?;
    let along = face_range(t0, t1, at)?;
    let fit = match code {
        0 => NetFit::Exact,
        1 => NetFit::Reduce { bound },
        2 => NetFit::Taper { bound },
        found => {
            return Err(ReadError::new(
                at_fit,
                ReadCause::BadTag {
                    record: "blend fit",
                    found: found.into(),
                },
            ));
        }
    };
    let (budget, stop) = r.work();
    let net = match blend.to_nurbs(along, tolerance, fit, budget, stop) {
        Err(e) if e.kind() == ErrorKind::Cancelled => return Err(net_refused(at)(e)),
        net => net,
    };
    // A net the budget ran out in is built all the same, with the spans it left out unproved: not
    // the face written. One it could not build after that says the budget too, not a damaged record.
    budget
        .charge(0)
        .map_err(|e| net_refused(at)(NetError::Exhausted(e)))?;
    face(net.map_err(net_refused(at))?, &place, flip, at)
}

fn face(net: BlendNet, place: &Affine, flip: [bool; 2], at: usize) -> Result<Surface, ReadError> {
    let face = BlendSurface::placed(net, place, flip).map_err(surface_at(at))?;
    let p = Procedural::new(face).map_err(face_refused(at))?;
    Ok(Surface::Procedural(Arc::new(p)))
}

/// A face's placement and flips.
fn put_placing<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    put_place(w, b.place())?;
    let [fu, fv] = b.flip();
    w.bool(fu);
    w.bool(fv);
    Ok(())
}

fn take_placing<R: Source>(r: &mut R) -> Result<(Affine, [bool; 2]), ReadError> {
    Ok((take_place(r)?, [r.bool()?, r.bool()?]))
}
