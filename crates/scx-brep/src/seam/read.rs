// Written for solidcorex. Apache-2.0.
//! Where a curve on a closed face meets one piece of the face's seam, read in the face's own
//! coordinates (row `PF7087`): one reading for every closed face, for the face's edges and for
//! a blend's rail not yet written.
//!
//! A seam is a line of the chart: the closed coordinate `c` at one value `c0`, over a range of
//! the other, `w` (a torus has one of each kind). The curve's pcurve runs on the curve's own
//! parameter, so where it stands to the seam's line is one function of one variable,
//! `d(t) = c(t) - c0 - k period`, read once for each copy `k` the curve comes to.
//!
//! The curve is cut until each stretch is decided from enclosures of `d` and its derivatives:
//! `d` proved off 0, on one side; or proved to run one way, so its ends' values say whether it
//! holds one root (where it bends one way, that is so on each side of its one turn). A root at a
//! cut or a knot belongs to the place, not to a stretch: the signs on both its sides say what
//! it is. Every root is kept by itself.
//!
//! The curve is known only as near as it and its pcurve are known to agree. That makes a band
//! about the line, and the curve may meet the seam anywhere the pcurve is in it, and nowhere
//! else. A stretch in it longer than the reach is measured by itself first, for the gap given
//! is the whole curve's and may be loose there. Each stretch in the band is read against the finite piece and the curve's ends:
//!
//! - all of it past the piece's ends and out of their reach: no event;
//! - within the reach of one point: one place, a **crossing** or, both sides one, a
//!   **touch**;
//! - longer, both sides one: a touch too where the gaps keep all of it within the reach of the seam,
//!   it is beside the piece's inside and no longer than an arc keeps to its tangent ([`RUN`]). It may
//!   miss the seam or cross it twice in there, by less than the kernel tells apart (row PF9561);
//! - longer: a crossing only where it comes from one side and goes to the other, the pcurve's
//!   roots there are one and the stretch is all beside the piece's inside. The curve then crosses
//!   somewhere in it. Else, with no root, or two apart, or the piece's end beside it: the
//!   curve may cross once, twice or not at all, or cross the next piece. That is
//!   [`Met::Undecided`], never an answer. (A pcurve known to be the curve has its touch.);
//! - with the curve's end in it, or in the end's reach: the **end's own**, unless it has a root
//!   out of the end's reach. A root out of the reach of an end that is the seam's vertex, reached
//!   without going farther off the line than that end is recorded, is undecided too;
//! - on the line for longer than the reach: the curve runs **along** it, and what it shares with
//!   the piece is given, every stretch, each cut at the piece's ends. But a few zones ([`GRAZE`]) on it,
//!   with what is joined to them by a curve never farther from the seam than one zone, are one place
//!   beside the piece's inside where the curve goes off it on a known side both ways: a touch, or a
//!   crossing, by those sides. The zones are the document's resolution, not the reach, where the
//!   piece is read from an edge ([`SeamEdge`]); a piece made by itself has its reach for a zone.
//!
//! So a miss, a touch and two crossings are three answers down to the curve's own gap, and what
//! is not known of the curve makes no miss.
//!
//! An end that comes within the reach of the seam and is not its vertex is given with its
//! side and whether it is on the seam or only near ([`EndOn::on`]). It hides no root farther
//! along. The two edges at a vertex decide it: on opposite sides the loop crosses there; on one
//! side it touches where an end is on the seam, and else passes by.
//!
//! The roots are the pcurve's, and the seam is its own pcurve's line. The curve crosses beside
//! each, within the pcurve's gap: enough to split both edges there, no exact place in space.
//!
//! At a pole or an apex `c` has no value: an end there stands on the seam's end and has no side.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, OnceLock};

use scx_curve::{Curve, Curve2, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::patch::Jet1;
use scx_surface::{Aim, Definition, GapError, Short, Surface, pcurve_edge_gap};

use super::SeamError;
use crate::boundary::{knots_within, part_work, point_work, poles};
use crate::draft::Draft;
use crate::id::{EdgeId, FaceId, VertexId};
use crate::op::{Memo, Scratch, Weigh};
use crate::paying::{Free, Payer, READ_PER_UNIT, paid};
use crate::record::{EdgeShape, EdgeUse, LoopRecord, UseGeom};

mod walk;

use walk::{Gaps, Walk, copies};

/// Cuts of one stretch before it is given up: past them its two ends are one double.
const CUTS: u32 = 60;

/// Cuts of one stretch to have the wall's speed keep [`CLOSE`] of its most over it.
const ROUGH_CUTS: u32 = 8;
/// The share of a turn a curve may go round over one stretch in the band where the wall's speed is not
/// known that well: it is cut on past [`ROUGH_CUTS`]. A curve that passes close by a pole goes round by
/// up to half a turn there within a few times its distance from it, and over such a stretch the wall's
/// speed has no bound but 0, however far the curve is from the seam (row `PF12538`).
const SWEEP: f64 = 1.0 / 64.0;
/// The share of its most that the wall's speed keeps over a stretch in the band before the stretch is
/// cut, [`ROUGH_CUTS`] times at most. A band is as wide as that speed is low, so two stretches side by
/// side have bands within `1 / CLOSE` of each other: less than [`MORE`] leaves for.
const CLOSE: f64 = 0.9;
/// How far past a stretch in the band it is measured, as a share of its length: past an edge of the band
/// that is a sixteenth of its two sides, an eighth of one.
const MORE: f64 = 0.0625;
/// Cuts of a piece before it is taken for no line of the chart, and to tell how near it is to one.
const LINE_CUTS: u32 = 256;
/// How many zones along the seam a curve may run into the seam's vertex and count as at it, where it
/// bends away from the seam: an arc of radius `r` that touches the seam's line leaves the zone after
/// `sqrt(2 r / zone)` of them, 1000 for 5 mm.
const RUN: f64 = 1024.0;
/// How many zones a curve may lie on the seam's line ([`FLAT`]) and still meet it in one place. An arc of
/// radius `r` that touches the line lies on it for `2 sqrt(2 r FLAT / zone)` of them: 2 for 5 mm, 28 for
/// 1 m, 62 for 5 m. Measured by the diagonal of the box about that stretch, not along it; just as many
/// may be left untold. A choice, not a bound: what makes them one meeting is that all of it is
/// proved within a zone of the seam.
const GRAZE: f64 = 64.0;
/// The most spans of a curve read at once between two looks at the stop, where such places are looked for.
const PIECE: usize = 16;
/// Copies of a seam's line a curve is read against, and turns of the piece a run is: more than
/// any thread has.
const COPIES: f64 = 4096.0;
/// Steps to a root: past them the bracket is one double wide.
const STEPS: u32 = 120;
/// The share of the seam's reach within which `d` counts as 0 all along a stretch: far below
/// any distance the kernel tells apart, and above the rounding of a pcurve.
const FLAT: f64 = 1.0 / 1_048_576.0;
/// The share of the seam's reach a rail's gap is searched to ([`SeamPiece::gap_of`]).
const RAIL_SHARE: f64 = 1.0 / 16.0;

/// A bound and where it comes from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Bound {
    /// Proved.
    Proved(f64),
    /// Measured by sampling, or taken over unproved.
    Sampled(f64),
    /// None is known.
    Unknown,
}

impl Bound {
    /// The number, 0 where none is known.
    #[must_use]
    pub const fn value(self) -> f64 {
        match self {
            Self::Proved(x) | Self::Sampled(x) => x,
            Self::Unknown => 0.0,
        }
    }

    /// How far the pcurve of `u` stands from its edge: within the `zone` where no bound is recorded,
    /// which is what [`EdgeUse::bound`] says. The pcurve writer (`crate::pcurve`) keeps it: it
    /// leaves out only the bound of a pcurve that is the curve to a rounding, and measures one it is
    /// given with none. An operation that makes a use itself ([`EdgeUse::new`]) states it, and the
    /// check of a body asks it of every such use (scx-check, `gaps`).
    pub(super) fn of(u: &EdgeUse, zone: f64) -> Self {
        u.bound.as_ref().map_or(Self::Proved(zone), |b| {
            let gap = b.acc.length().mm();
            match b.basis {
                Basis::Certified(_) => Self::Proved(gap),
                Basis::Measured
                | Basis::Unproven(_)
                | Basis::Stated
                | Basis::Sampled { .. }
                | Basis::Deferred { .. }
                | Basis::Decided { .. }
                | Basis::Several(_) => Self::Sampled(gap),
            }
        })
    }
}

/// One of the two uses of a seam's edge on its face.
#[derive(Debug, Clone, Copy)]
pub struct SeamUse<'a> {
    /// Its pcurve, at the edge's own parameter, in any period.
    pub pcurve: &'a Curve2,
    /// How far the edge stands from it.
    pub gap: Bound,
}

/// A curve that lies on the seam's face, in a draft or not yet written.
#[derive(Debug, Clone, Copy)]
pub struct OnWall<'a> {
    /// The curve.
    pub curve: &'a Curve,
    /// Its pcurve on the face, at the curve's own parameter, in any period.
    pub pcurve: &'a Curve2,
    /// The curve's interval.
    pub over: Extent1d,
    /// How far the curve stands from its pcurve's point on the face at the same parameter.
    pub gap: Bound,
    /// Where its start and end stand on the piece, where that is known because the vertex there
    /// is the seam's own. `None` for any other, however near.
    pub held: [Option<Stand>; 2],
}

/// Where a point stands on a [`SeamPiece`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Stand {
    /// Strictly inside it, at this parameter.
    Inside(f64),
    /// Within the reach of its start (0) or end (1).
    End(usize),
}

/// What a curve does where it meets a [`SeamPiece`] between its own ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Turn {
    /// It goes from one side to the other.
    Cross {
        /// Whether a loop that runs with the curve, the face on its left, has the face ahead
        /// along the piece past the crossing (else behind it).
        ahead: bool,
    },
    /// It comes to the seam and leaves on the side it came from.
    Touch {
        /// That side, as [`EndOn::side`].
        side: f64,
    },
}

/// One place between a curve's ends where it meets a [`SeamPiece`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Event {
    /// The curve's parameter.
    pub t: f64,
    /// The stretch of the curve the place lies in, as far as the curve is known.
    pub within: Extent1d,
    /// Where on the piece.
    pub stand: Stand,
    /// What it does there.
    pub turn: Turn,
}

/// One end of a curve that stands on a [`SeamPiece`], or within its reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EndOn {
    /// Where on the piece.
    pub stand: Stand,
    /// The side the curve runs on beside the end: 1 for the side a loop that crosses with the
    /// face ahead along the piece goes to, -1 for the other, 0 where it has none (it runs on
    /// along the seam's line, the end is a pole or an apex, or the seam is no line of the chart).
    pub side: f64,
    /// Whether it is on the seam as far as the curve is known; else only within its reach.
    pub on: bool,
}

/// Every place a curve meets a [`SeamPiece`]. At least one of the three holds something.
///
/// A crossing's curve is on opposite sides of the seam at the ends of [`Event::within`], and crosses it
/// somewhere between. A touch's is on one side at both and within the reach of the seam all along
/// between them: it may miss it by that much, or cross it and come back. A shallow one follows the
/// seam, so the stretch may be far longer than the reach (up to 1024 times it), and
/// [`Event::t`] is one place in it. What the curve could do elsewhere on the piece within its gap is never left out:
/// that is [`Met::Undecided`].
#[derive(Debug, Clone, PartialEq)]
pub struct Contacts {
    /// The places between its ends, in order along the curve.
    pub events: Vec<Event>,
    /// Its start and end, where they stand on the piece.
    pub ends: [Option<EndOn>; 2],
    /// The stretches of the curve that run along the piece, in order, each cut at the piece's ends.
    pub along: Vec<Extent1d>,
}

/// What a curve does with a [`SeamPiece`] ([`SeamPiece::meets`]). Only the first says that it
/// misses it.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub enum Met {
    /// Proved to meet it nowhere: the curve does not cross this boundary of the face's chart on the
    /// sheet of the wall about it. It says nothing of how far apart the two curves are in space, where
    /// a wall comes back near itself at another place of its chart: who needs that checks it.
    Miss,
    /// It meets it at these places and no others: proved.
    Contacts(Contacts),
    /// Not proved either way.
    Undecided(Undecided),
}

/// A reading that proves nothing.
#[derive(Debug, Clone, PartialEq)]
pub struct Undecided {
    /// The point near which it is not decided.
    pub at: Point3,
    /// What the pcurve itself does, taken for the curve, and a sampled wall speed taken for the
    /// wall's: for a caller that takes sampled answers, and says so. `None` where that does not
    /// decide it either.
    pub unproved: Option<Unproved>,
}

/// A reading that rests on something not proved.
#[derive(Debug, Clone, PartialEq)]
pub struct Unproved {
    /// What it gives.
    pub found: Found,
    /// What it owes: [`Owed::SeamWallSpeed`] where the wall's speed was sampled, or what the search
    /// for a slanted seam's meetings owes. `None` where that is only the
    /// [`OnWall::gap`] it was given: too loose, sampled or not known. The caller names that.
    pub owed: Option<Owed>,
    /// Whether the pcurves were taken for the curves: within the gaps given it is not decided, or none
    /// is known. Else it holds for every curve within the [`OnWall::gap`].
    pub as_pcurve: bool,
}

/// What an [`Unproved`] reading gives.
#[derive(Debug, Clone, PartialEq)]
pub enum Found {
    /// The curve meets the piece nowhere.
    Miss,
    /// It meets it at these places.
    Contacts(Contacts),
}

/// Why a curve was not read against a [`SeamPiece`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Unread {
    /// The budget ran out.
    Exhausted,
    /// Asked to stop.
    Stopped,
}

/// Why a reading ended before its end.
#[derive(Debug, Clone, Copy)]
enum Halt {
    /// It is not decided near this point.
    Undecided(Point3),
    Exhausted,
    Stopped,
}

impl Halt {
    /// One step of work.
    fn charge(budget: &mut Budget, stop: &Stop) -> Result<(), Self> {
        Self::charge_by(budget, stop, 1)
    }

    /// `n` steps of work.
    fn charge_by(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), Self> {
        #[cfg(test)]
        looks::look(stop, n);
        if stop.is_set() {
            return Err(Self::Stopped);
        }
        let n = u64::try_from(n).unwrap_or(u64::MAX);
        budget.charge(n).map_err(|_| Self::Exhausted)
    }
}

impl Contacts {
    pub(super) const NONE: Self = Self {
        events: Vec::new(),
        ends: [None; 2],
        along: Vec::new(),
    };

    fn found(self) -> Found {
        if self.events.is_empty() && self.ends == [None; 2] && self.along.is_empty() {
            Found::Miss
        } else {
            Found::Contacts(self)
        }
    }
}

impl Found {
    /// The answer: `proved`, or only as good as what is not, which owes `owed`.
    fn answer(self, proved: bool, owed: Option<Owed>, at: Point3, as_pcurve: bool) -> Met {
        match self {
            Self::Miss if proved => Met::Miss,
            Self::Contacts(c) if proved => Met::Contacts(c),
            found => Met::Undecided(Undecided {
                at,
                unproved: Some(Unproved {
                    found,
                    owed,
                    as_pcurve,
                }),
            }),
        }
    }
}

/// How fast a wall runs as its closed coordinate moves.
#[derive(Debug, Clone, Copy)]
struct Speed {
    /// Away from the seam's line: the partial's part square to the line. What is `c` off the
    /// line is at least so much farther from it.
    off: Ivl,
    /// In all, at most: what is `c` off the line is no farther than so much from the line's
    /// point at the same `w`.
    whole: f64,
    /// Along the seam's line, at least: the other partial's part square to this one.
    along: f64,
    /// Its point enclosure has room to translate (see `WallKey`).
    portable: bool,
}

type Boxes = BTreeMap<[u64; 4], Speed>;

/// The input of an analytic wall's partials, except for its placement's origin.
/// `Axes::at_in` adds the lifted origin with both partials zero. The axes, sense,
/// sizes, arc domains and direction below therefore give the same partials to
/// the bit. Only a proved enclosure is shared, never a sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct WallKey {
    kind: u8,
    across: usize,
    data: [u64; 10],
}

impl WallKey {
    /// Leave room for the point check in `Patch::jet1`, including intermediate
    /// additions at another origin. In `Axes::at_in` each component of the
    /// point box contains every sum O + a X + b Y + c Z for the three local
    /// intervals, independently. If both O and that box are within M in each
    /// coordinate, every such (a,b,c) has norm at most 2 sqrt(3) M up to
    /// frame rounding (the axes are unit and square). Each product is then
    /// below 4 M. Three terms plus another origin within M cannot overflow.
    /// All arithmetic before those additions is independent of the origin.
    const ROOM: f64 = f64::MAX / 32.0;

    fn of(wall: &Surface, across: usize) -> Option<Self> {
        let (kind, frame, sense, a, b, d) = match wall {
            Surface::Cylinder(s) => (0, s.frame(), s.sense(), s.radius().mm(), 0.0, 0.0),
            Surface::Cone(s) => (
                1,
                s.frame(),
                s.sense(),
                s.radius().mm(),
                s.slope(),
                s.half_angle(),
            ),
            Surface::Sphere(s) => (2, s.frame(), s.sense(), s.radius().mm(), 0.0, 0.0),
            Surface::Torus(s) => (3, s.frame(), s.sense(), s.major().mm(), s.minor().mm(), 0.0),
            _ => return None,
        };
        let (o, x, z) = (frame.origin(), frame.x(), frame.z());
        if [o.x, o.y, o.z].iter().any(|a| a.abs() > Self::ROOM) {
            return None;
        }
        let data = [x.x, x.y, x.z, z.x, z.y, z.z, sense.sign(), a, b, d].map(f64::to_bits);
        Some(Self { kind, across, data })
    }
}

/// Scratch for a sequence of [`super::cut_across_holes_with`] calls. Only wall
/// speeds are kept. Decisions, debts, sampling and budget charges stay local to
/// each read. Space is bounded independently of the face count.
#[derive(Debug, Default)]
pub struct SeamSpeeds {
    walls: BTreeMap<WallKey, Boxes>,
}

impl SeamSpeeds {
    fn boxes(&mut self, wall: &Surface, across: usize) -> Option<&mut Boxes> {
        const WALLS: usize = 4;
        let key = WallKey::of(wall, across)?;
        if self.walls.len() >= WALLS {
            return self.walls.get_mut(&key);
        }
        Some(self.walls.entry(key).or_default())
    }
}

/// A cylinder's angular speed proof is valid at every axial height in
/// [-ROOM, ROOM]. Its V domain is unbounded, with no pieces or wrapping. In
/// `Cylinder::eval` V enters only as V * Z. Both partials of that product
/// contain V times a lifted zero, which has identical widened endpoints
/// for every finite V. U, the radius and the axes must still match exactly.
/// `WallKey::ROOM` leaves room for the new height term as well as a new
/// origin. The test only applies when the first enclosure succeeded.
#[derive(Clone, Copy, PartialEq, Eq)]
struct CylinderStrip {
    wall: WallKey,
    u: [u64; 2],
}

impl Weigh for CylinderStrip {
    fn heap_bytes(&self) -> usize {
        0
    }
}

impl Weigh for Speed {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// The same pcurve boxes are walked against several copies of a seam. Share their
/// speed enclosures within one reading, where the wall, direction and sampling flag
/// stay the same. Even on a hit the walk takes and pays for exactly the same steps.
struct Speeds<'a> {
    piece: &'a SeamPiece,
    across: usize,
    sampled: &'a OnceLock<()>,
    boxes: Mutex<ReadingBoxes<'a>>,
}

struct ReadingBoxes<'a> {
    /// A bounded table from earlier readings, for translated analytic walls only.
    shared: Option<&'a mut Boxes>,
    /// Optional storage for proved cylinder strips across passes.
    prior: Option<(WallKey, &'a mut Scratch)>,
    /// Stays available on every kind and after the shared table fills.
    local: Boxes,
}

impl Speeds<'_> {
    /// Keep a bounded prefix. A long or highly subdivided curve cannot grow the
    /// table without bound, and a miss simply reads the wall.
    const LOCAL: usize = 256;
    const SHARED: usize = 4096;

    fn over(&self, c: Ivl, w: Ivl) -> Speed {
        let local = [c.lo, c.hi, w.lo, w.hi].map(f64::to_bits);
        let mut boxes = self
            .boxes
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let strip = self.across == 0
            && matches!(self.piece.wall, Surface::Cylinder(_))
            && w.is_finite()
            && w.mag() <= WallKey::ROOM;
        let key = if strip {
            [c.lo.to_bits(), c.hi.to_bits(), 0, 0]
        } else {
            local
        };
        if let Some(&speed) = boxes
            .shared
            .as_ref()
            .and_then(|b| b.get(&key))
            .or_else(|| boxes.local.get(&local))
        {
            return speed;
        }
        let store = boxes
            .shared
            .as_ref()
            .is_some_and(|s| s.len() < Self::SHARED);
        let speed = if strip
            && store
            && let Some((wall, scratch)) = &mut boxes.prior
        {
            let input = CylinderStrip {
                wall: *wall,
                u: [c.lo.to_bits(), c.hi.to_bits()],
            };
            // Only the angular endpoints are needed to find a candidate. The
            // entire wall and strip are compared before reusing its proof.
            let slot = scx_base::hash::mix(&input.u);
            match scratch.memo::<_, Speed>(slot, input) {
                Memo::Hit(hit) => {
                    // The surrounding walk pays for each box, including hits.
                    let Ok(speed) = hit.charge(|_| Ok::<(), std::convert::Infallible>(()));
                    speed
                }
                Memo::Miss(miss) => {
                    let speed = self.piece.speed(self.across, c, w, self.sampled);
                    if speed.portable && self.sampled.get().is_none() {
                        miss.keep(scratch, speed, 0);
                    }
                    speed
                }
            }
        } else {
            self.piece.speed(self.across, c, w, self.sampled)
        };
        if speed.portable
            && self.sampled.get().is_none()
            && let Some(shared) = &mut boxes.shared
            && shared.len() < Self::SHARED
        {
            shared.insert(key, speed);
        } else if boxes.local.len() < Self::LOCAL {
            boxes.local.insert(local, speed);
        }
        speed
    }
}

/// How far apart a wall's two ends stand at its cuts.
#[derive(Debug, Clone, Copy)]
struct Steps {
    /// The most at the cut of each coordinate, 0 for one that does not close.
    most: [f64; 2],
    /// Whether one was read at places of the seam, and is no bound.
    sampled: bool,
}

/// The most of these lengths; infinite, whatever comes after it, from the first that is not finite.
fn most_of(lengths: impl IntoIterator<Item = f64>) -> f64 {
    let mut most = 0.0_f64;
    for d in lengths {
        if !d.is_finite() {
            return f64::INFINITY;
        }
        most = most.max(d);
    }
    most
}

/// The line of the chart a seam's piece runs on.
#[derive(Debug, Clone, Copy)]
struct Line {
    /// The coordinate that is constant along it: 0 for `u`, 1 for `v`.
    across: usize,
    /// Its value.
    at: f64,
    /// The other coordinate at the piece's start and end.
    span: [f64; 2],
    /// How far off `at` the piece's pcurves come, in `c`, both uses', a whole number of periods
    /// taken off the second, with all that taking them off leaves in doubt.
    loose: f64,
    /// How far apart along the line the two uses' ends stand, in `w`.
    ends_loose: f64,
    /// 1 where a curve whose `c` grows crosses with the face ahead along the piece, else -1.
    sign: f64,
}

impl Line {
    /// The other coordinate's least and greatest on the piece.
    const fn ends(&self) -> [f64; 2] {
        let [a, b] = self.span;
        if a <= b { [a, b] } else { [b, a] }
    }

    /// This line and `other`, the other use's, as one that holds both: `periods` are those of `c` and
    /// `w`. `None` where they run on unlike coordinates or ways, or their ends lie in different copies.
    fn with(self, other: &Self, periods: [Option<f64>; 2]) -> Option<Self> {
        if self.across != other.across || self.sign.to_bits() != other.sign.to_bits() {
            return None;
        }
        let turns = |d: f64, period: Option<f64>| period.map_or(0.0, |p| (d / p).round());
        let apart = |x: f64, y: f64| Ivl::from(y).sub_ulp(Ivl::from(x));
        let d = apart(self.at, other.at);
        let off = turned_back(d, turns(d.mid(), periods[0]), periods[0]).mag();
        let d = [0, 1].map(|i| {
            let of = |l: &Self| if i == 0 { l.span[0] } else { l.span[1] };
            let (x, y) = (of(&self), of(other));
            // The two are points of their pcurves, each known to its rounding.
            (apart(x, y), rounding(x) + rounding(y))
        });
        let lift = turns(0.5 * (d[0].0.mid() + d[1].0.mid()), periods[1]);
        let end = |(d, by): (Ivl, f64)| turned_back(d, lift, periods[1]).mag() + by;
        Some(Self {
            loose: self.loose.max((off + other.loose).next_up()),
            ends_loose: end(d[0]).max(end(d[1])).next_up(),
            ..self
        })
    }
}

/// One piece of a face's seam as curves are read against it. It needs no draft, so a rail not
/// yet written is read the same way.
#[derive(Debug, Clone)]
pub struct SeamPiece {
    wall: Surface,
    curve: Curve,
    /// The pcurve of the use fewer periods off, whichever is given first; the first given where both
    /// are as many off.
    pcurve: Curve2,
    interval: Extent1d,
    reach: f64,
    /// The document's resolution where the piece is an edge's ([`SeamEdge`]), the reach then being the edge's
    /// accuracy where that is more. A piece made by itself has its reach here.
    zone: f64,
    /// How far the curve stands from the nearer known of its two pcurves, as recorded.
    gap: Bound,
    /// The most either is recorded to stand off.
    most: f64,
    /// A proved bound for `pcurve`, measured once a curve comes near ([`SeamPiece::own_gap`]).
    own: OnceLock<Option<f64>>,
    /// The most the wall steps at the cut of each coordinate ([`SeamPiece::steps`]).
    steps: OnceLock<Steps>,
    /// `None` where the piece is no line of the chart (a face cut open along a slanted edge):
    /// only a curve clear of it, or that meets it at ends they share, is then read.
    line: Option<Line>,
    /// Whether the wall's speed was sampled to find `line`.
    line_sampled: bool,
}

/// The direction of coordinate `k`.
const fn axis(k: usize) -> ParamAxis {
    if k == 0 { ParamAxis::U } else { ParamAxis::V }
}

const fn part(p: Point2, k: usize) -> f64 {
    if k == 0 { p.x } else { p.y }
}

const fn part_over(p: Point2<Ivl>, k: usize) -> Ivl {
    if k == 0 { p.x } else { p.y }
}

/// The sign of `x`, 0 taken as above. No root is found by it: one at a cut is asked for by
/// itself, with the signs beyond both its sides.
const fn sign(x: f64) -> f64 {
    if x < 0.0 { -1.0 } else { 1.0 }
}

/// The rounding of a pcurve's coordinate of size `x`, and of a difference of two.
const fn rounding(x: f64) -> f64 {
    64.0 * f64::EPSILON * (1.0 + x.abs())
}

/// `x` less `turns` whole periods, outward: a period of `2 pi` is no double, so each is known to one
/// double on both sides.
fn turned_back(x: Ivl, turns: f64, period: Option<f64>) -> Ivl {
    match period {
        Some(p) if turns != 0.0 => {
            x.sub_ulp(Ivl::from(turns).mul_ulp(Ivl::new(p.next_down(), p.next_up())))
        }
        _ => x,
    }
}

/// The diagonal of the box `curve` keeps in over `[a, b]`.
fn spread(curve: &Curve, a: f64, b: f64) -> f64 {
    box_size(curve.enclose_over(a, b))
}

/// The diagonal of a box.
fn box_size(held: Point3<Ivl>) -> f64 {
    let wide = |x: Ivl| x.hi - x.lo;
    hypot(hypot(wide(held.x), wide(held.y)), wide(held.z))
}

impl OnWall<'_> {
    /// The range of the pcurve's coordinate `k`: the hull over stretches short enough to have
    /// an enclosure. `None` where a stretch has none however short, at no end a vertex holds.
    fn range(
        &self,
        k: usize,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Ivl>, Halt> {
        let mut out: Option<Ivl> = None;
        let mut left = vec![(self.over.min(), self.over.max(), 0_u32)];
        while let Some((a, b, depth)) = left.pop() {
            Halt::charge(budget, stop)?;
            let c = part_over(self.pcurve.enclose_over(a, b), k);
            if c.is_finite() {
                out = Some(out.map_or(c, |o| o.hull(c)));
                continue;
            }
            if self.closes(a, b, reach) {
                continue;
            }
            let m = 0.5 * (a + b);
            if depth >= CUTS || m <= a || m >= b {
                return Ok(None);
            }
            left.push((m, b, depth + 1));
            left.push((a, m, depth + 1));
        }
        Ok(out)
    }

    /// Whether `[a, b]` is the end of the curve at a vertex of the seam, within `reach` of one
    /// point: the vertex decides there, at a pole too, where the chart has no enclosure.
    fn closes(&self, a: f64, b: f64, reach: f64) -> bool {
        let [first, last] = self.held;
        (a <= self.over.min() && first.is_some() || b >= self.over.max() && last.is_some())
            && spread(self.curve, a, b) <= reach
    }
}

impl SeamPiece {
    /// The piece `curve` over `interval`, held within `reach`, of a face on `wall`, with its two
    /// `uses` there. A miss is one of both: their pcurves are read as one line that holds both, and
    /// the curve within their gap of it. Where they are no one line of the chart, a whole number of
    /// periods apart, only a curve clear of the piece in space, or met at a shared vertex, is read.
    #[must_use]
    pub fn new(
        wall: &Surface,
        curve: &Curve,
        uses: [SeamUse<'_>; 2],
        interval: Extent1d,
        reach: f64,
    ) -> Self {
        Self::paid(&closed_wall(wall), curve, uses, interval, reach, &mut Free)
    }

    /// [`SeamPiece::new`] on a wall read by [`closed_wall`], each box of it paid for first. Where `pay`
    /// ends it, it is no answer.
    fn paid(
        wall: &Surface,
        curve: &Curve,
        uses: [SeamUse<'_>; 2],
        interval: Extent1d,
        reach: f64,
        pay: &mut impl Payer,
    ) -> Self {
        let [one, two] = uses;
        let gap = match (one.gap, two.gap) {
            (Bound::Proved(a), Bound::Proved(b)) => Bound::Proved(a.min(b)),
            (proved @ Bound::Proved(_), _) | (_, proved) => proved,
        };
        let mut out = Self {
            wall: wall.clone(),
            curve: curve.clone(),
            pcurve: one.pcurve.clone(),
            interval,
            reach,
            zone: reach,
            gap,
            most: one.gap.value().max(two.gap.value()),
            own: OnceLock::new(),
            steps: OnceLock::new(),
            line: None,
            line_sampled: false,
        };
        let sampled = OnceLock::new();
        let mut line = out.read_line(one.pcurve, &sampled, pay);
        if pay.ended()
            || !pay.stores(|| 1 + poles(one.pcurve).min(poles(two.pcurve)) / READ_PER_UNIT)
        {
            return out;
        }
        if one.pcurve != two.pcurve {
            let other = out.read_line(two.pcurve, &sampled, pay);
            line = line.zip(other).and_then(|(mut line, mut other)| {
                if other.at.abs() < line.at.abs() {
                    (line, other) = (other, line);
                    out.pcurve = two.pcurve.clone();
                }
                let periods = [line.across, 1 - line.across].map(|k| out.domain(k).period());
                let both = line.with(&other, periods)?;
                // Farther apart than the reach they are two lines. So little apart as `FLAT`, no speed
                // need be read: the line is that much wider in either case. It says nothing of how close
                // the two are in space, where the chart runs fast.
                let [a, b] = both.ends();
                let c = Ivl::new(both.at - both.loose, both.at + both.loose);
                let w = Ivl::new(a, b);
                if !pay.takes(|| out.wall_work(line.across, c, w)) {
                    return None;
                }
                let near = |k: usize, by: f64, c: Ivl, w: Ivl| {
                    by <= reach * FLAT || by * out.speed(k, c, w, &sampled).whole <= reach
                };
                (near(line.across, both.loose, c, w)
                    && near(1 - line.across, both.ends_loose, w, c))
                .then_some(both)
            });
        }
        out.line = line;
        out.line_sampled = sampled.get().is_some();
        out
    }

    /// A proved bound on how far the curve stands from [`SeamPiece::pcurve`], all along; `None` where the
    /// search proves none. Measured once.
    // perf: one search of the seam's own gap, only where a curve comes within the recorded one of it,
    // or that is not proved.
    fn own_gap(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<f64>, Halt> {
        if let Some(own) = self.own.get() {
            return Ok(*own);
        }
        // No closer than a point's distance from the wall is known to: a search asked for more need
        // not end. On a wall whose points are themselves searched for, a share of the reach.
        let over = &self.interval;
        let held = self.curve.enclose_over(over.min(), over.max());
        let size = held.x.mag().max(held.y.mag()).max(held.z.mag());
        let share = match self.wall {
            Surface::Nurbs(_) | Surface::Procedural(_) => 1.0 / 1024.0,
            _ => FLAT,
        };
        let aim = match Aim::finest(size) {
            Aim::Width(w) => Aim::Width(w.max(self.reach * share)),
            aim => aim,
        };
        let own = self.gap_between(&self.pcurve, &self.curve, over, aim, budget, stop)?;
        Ok(*self.own.get_or_init(|| own))
    }

    /// How far `rail`'s curve stands from its pcurve on this seam's face, proved: for a rail whose
    /// own bound is loose or not known ([`Unproved::as_pcurve`]). `None` where the search proves
    /// none.
    ///
    /// # Errors
    ///
    /// [`Unread`] where the budget ran out, or it was asked to stop.
    // perf: one search of the rail's gap
    pub fn gap_of(
        &self,
        rail: &OnWall<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Unread> {
        // The gap is only weighed against the reach, so a share of it is near enough. A finer width
        // may never be met: a varying round's rail 300 up a cone, its gap 2.8e-9, ran without end.
        let aim = Aim::Width(self.reach * RAIL_SHARE);
        match self.gap_between(rail.pcurve, rail.curve, &rail.over, aim, budget, stop) {
            Ok(gap) => Ok(gap),
            Err(Halt::Undecided(_)) => Ok(None),
            Err(Halt::Exhausted) => Err(Unread::Exhausted),
            Err(Halt::Stopped) => Err(Unread::Stopped),
        }
    }

    /// The proved distance over `over` between `curve` and its `pcurve`'s points on the wall, to `aim`.
    fn gap_between(
        &self,
        pcurve: &Curve2,
        curve: &Curve,
        over: &Extent1d,
        aim: Aim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        Ok(
            match pcurve_edge_gap(&self.wall, pcurve, curve, over, aim, budget, stop) {
                Ok(b) => Some(b.upper()),
                Err(GapError::Undecided { reached, why }) => match why {
                    Short::Exhausted(_) => return Err(Halt::Exhausted),
                    Short::Stopped => return Err(Halt::Stopped),
                    _ => Some(reached.upper()),
                },
                Err(_) => None,
            }
            .filter(|g| g.is_finite()),
        )
    }

    /// The piece's curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// Its interval.
    #[must_use]
    pub const fn interval(&self) -> Extent1d {
        self.interval
    }

    /// How far off its edge may stand, and what stands on it may.
    #[must_use]
    pub const fn reach(&self) -> f64 {
        self.reach
    }

    fn domain(&self, k: usize) -> ParamDomain {
        let d = self.wall.domain();
        if k == 0 { d.u } else { d.v }
    }

    /// The coordinate the piece holds within the reach of one value, running one way along the
    /// other. An enclosure too wide to show it is cut: a stored curve's angle has none over a
    /// box that holds the wall's axis, and none at a pole, where a stretch within the reach of
    /// one point says nothing.
    fn read_line(
        &self,
        pcurve: &Curve2,
        sampled: &OnceLock<()>,
        pay: &mut impl Payer,
    ) -> Option<Line> {
        let iv = self.interval;
        [0, 1].into_iter().find_map(|across| {
            let ends = || [iv.min(), iv.mid(), iv.max()].map(|t| 1 + point_work(pcurve, t));
            if !pay.takes(|| ends().iter().sum()) {
                return None;
            }
            let at = part(pcurve.point(iv.mid()), across);
            let mut heads: Option<f64> = None;
            let mut loose = 0.0_f64;
            let (mut cuts, mut finer) = (0_u32, 0_u32);
            let mut left = vec![(iv.min(), iv.max())];
            while let Some((a, b)) = left.pop() {
                // the pcurve's box and slopes, and the curve's size
                let own = || match &self.curve {
                    Curve::Nurbs(n) => {
                        let more = knots_within(n.knots(), a, b);
                        1 + if n.is_rational() {
                            more
                        } else {
                            more / READ_PER_UNIT
                        }
                    }
                    _ => 1,
                };
                if !pay.takes(|| part_work(pcurve, a, b) + own()) {
                    return None;
                }
                let j = pcurve.enclose_jet_over(a, b);
                let (c, w) = (part_over(j.point, across), part_over(j.point, 1 - across));
                if c.is_finite() && w.is_finite() {
                    // read once more for a short stretch
                    if !pay.takes(|| self.wall_work(across, c, w)) {
                        return None;
                    }
                    let speed = self.speed(across, c, w, sampled);
                    let off = c - Ivl::from(at);
                    if off.mig() * speed.off.lo > self.reach {
                        return None;
                    }
                    let runs = if across == 0 { j.d[0].y } else { j.d[0].x };
                    if off.mag() * speed.whole <= self.reach && runs.mig() > 0.0 {
                        let m = 0.5 * (a + b);
                        if off.mag() * speed.whole > self.reach * FLAT + rounding(at) * speed.whole
                            && finer < LINE_CUTS
                            && a < m
                            && m < b
                        {
                            finer += 1;
                            left.push((m, b));
                            left.push((a, m));
                            continue;
                        }
                        let way = sign(runs.lo);
                        if heads.is_some_and(|h| h != way) {
                            return None;
                        }
                        heads = Some(way);
                        loose = loose.max(off.mag());
                        continue;
                    }
                }
                // Between its ends the chart has a value everywhere on the piece.
                let at_end = a <= iv.min() || b >= iv.max();
                if (at_end || c.is_finite() && w.is_finite())
                    && spread(&self.curve, a, b) <= self.reach
                {
                    let pole = !(c.is_finite()
                        && w.is_finite()
                        && self.speed(across, c, w, sampled).off.lo > 0.0);
                    if c.is_finite() && !(at_end && pole) {
                        loose = loose.max((c - Ivl::from(at)).mag());
                    }
                    continue;
                }
                cuts += 1;
                if cuts > LINE_CUTS {
                    return None;
                }
                let m = 0.5 * (a + b);
                left.push((m, b));
                left.push((a, m));
            }
            let up = heads?;
            // The face's normal is along `S_u x S_v`, its left of a loop's heading `T` along
            // `N x T`: along the piece where `T` is along `d x N`.
            Some(Line {
                across,
                at,
                span: [iv.min(), iv.max()].map(|t| part(pcurve.point(t), 1 - across)),
                loose,
                ends_loose: 0.0,
                sign: if across == 0 { up } else { -up },
            })
        })
    }

    /// What the wall's speed over the box `c` across a line and `w` along it takes
    /// ([`SeamPiece::speed`]), read twice, and its steps where they are not read yet. More than any
    /// payer gives where the wall's pieces there are too many, or cannot be told: a net's patches, and
    /// the spans of a turned or a drawn-out curve. Each place as [`place_work`] says.
    fn wall_work(&self, across: usize, c: Ivl, w: Ivl) -> usize {
        /// The most pieces of the wall counted for one box.
        const MOST: usize = 1 << 12;
        /// A box's middle and corners, read where it has no enclosure.
        const PLACES: usize = 5;
        let pieces = |uv: Extent2d| match &self.wall {
            Surface::Nurbs(_) => self.wall.jet_parts(uv, MOST),
            Surface::Procedural(p)
                if matches!(
                    p.definition(),
                    Definition::Revolution(_) | Definition::Extrusion(_)
                ) =>
            {
                self.wall.normal_pieces(uv, MOST)
            }
            // read at places alone, or by one formula
            _ => Some(1),
        };
        let mut all = match &self.wall {
            _ if self.steps.get().is_some() => 0,
            Surface::Nurbs(net) => net.points().points().len() / READ_PER_UNIT,
            _ => 4 * PLACES,
        };
        for (c0, c1) in self.boxes_read(across, c) {
            for &(w0, w1) in &self.boxes_read(1 - across, w) {
                let read = if across == 0 {
                    Extent2d::from_bounds(c0, w0, c1, w1)
                } else {
                    Extent2d::from_bounds(w0, c0, w1, c1)
                };
                let Some(more) = read.map_or(Some(0), pieces) else {
                    return usize::MAX;
                };
                all += 2 * (more + PLACES);
            }
        }
        all.saturating_mul(place_work(&self.wall))
    }

    /// The wall's point and partials over a box of its chart, in any period; `None` where it has
    /// no enclosure, or the box leaves the chart.
    fn jet(&self, p: Point2<Ivl>) -> Option<Jet1> {
        let parts = |k: usize| -> Option<Vec<(f64, f64)>> {
            let (d, x) = (self.domain(k), part_over(p, k));
            let inside = match d {
                ParamDomain::Bounded(e) => e.min() <= x.lo && x.hi <= e.max(),
                _ => x.is_finite(),
            };
            inside.then(|| self.wall.parts_read(axis(k), x.lo, x.hi))?
        };
        let (us, vs) = (parts(0)?, parts(1)?);
        let mut out: Option<Jet1> = None;
        for &(u0, u1) in &us {
            for &(v0, v1) in &vs {
                let j = self
                    .wall
                    .jet1_over(Extent2d::from_bounds(u0, v0, u1, v1)?)?;
                out = Some(match out {
                    Some(o) => o.hull(&j),
                    None => j,
                });
            }
        }
        out
    }

    /// The most the wall steps at the cut of each closed coordinate, whose two ends need not meet to the
    /// bit: its partials do not show that. A net's is proved ([`NurbsSurface::cut_gap`]), infinite
    /// where it has no bound. An offset, a drafted wall and an image in a volume have none to ask for:
    /// theirs is read at places of the piece, and `sampled` is set each time it is asked for, whatever
    /// the speed is read from: what is read with it is never given as proved ([`Owed::SeamWallSpeed`]).
    // perf: two rows of poles compared, or 10 points of the wall for each closed coordinate, once
    fn steps(&self, sampled: &OnceLock<()>) -> [f64; 2] {
        /// Places along the piece a wall with no bound is read at.
        const PLACES: u32 = 5;
        let steps = self.steps.get_or_init(|| {
            let mut read = false;
            let most = [0, 1].map(|k| {
                let ParamDomain::Periodic { period, base, .. } = self.domain(k) else {
                    return 0.0;
                };
                match &self.wall {
                    Surface::Nurbs(net) => {
                        let axis = if k == 0 { ParamAxis::U } else { ParamAxis::V };
                        net.cut_gap(axis).unwrap_or(f64::INFINITY)
                    }
                    Surface::Procedural(p)
                        if matches!(
                            p.definition(),
                            Definition::Offset(_)
                                | Definition::DraftWall(_)
                                | Definition::InVolume(_)
                        ) =>
                    {
                        read = true;
                        let iv = self.interval;
                        let at = |p: Point2, c: f64, side: Approach| {
                            let uv = if k == 0 {
                                Point2::new(c, p.y)
                            } else {
                                Point2::new(p.x, c)
                            };
                            self.wall.jet::<0>(uv, [side; 2]).point()
                        };
                        most_of((0..PLACES).map(|i| {
                            let share = (f64::from(i) + 0.5) / f64::from(PLACES);
                            let p = self.pcurve.point(iv.min() + share * (iv.max() - iv.min()));
                            let first = at(p, base, Approach::Above);
                            (first - at(p, base + period, Approach::Below)).length()
                        }))
                    }
                    // The arcs of a turn meet as the circle's.
                    _ => 0.0,
                }
            });
            Steps {
                most,
                sampled: read,
            }
        });
        if steps.sampled {
            sampled.get_or_init(|| ());
        }
        steps.most
    }

    /// The most the wall steps where its coordinate `k` runs over `x`: [`SeamPiece::steps`] for each cut
    /// in it, 0 where it holds none.
    fn step(&self, k: usize, x: Ivl, sampled: &OnceLock<()>) -> f64 {
        let (ParamDomain::Periodic { period, base, .. }, [u, v]) =
            (self.domain(k), self.steps(sampled))
        else {
            return 0.0;
        };
        let most = if k == 0 { u } else { v };
        if most == 0.0 {
            return 0.0;
        }
        if !x.is_finite() {
            return f64::INFINITY;
        }
        let by = rounding(x.mag().max(base.abs()));
        let turns = |x: f64| (x - base) / period;
        let cuts = turns(x.hi + by).floor() - turns(x.lo - by).ceil() + 1.0;
        if cuts > 0.0 {
            (most * cuts).next_up()
        } else {
            0.0
        }
    }

    /// The ranges the wall is read at where its coordinate `k` runs over `x`.
    fn boxes_read(&self, k: usize, x: Ivl) -> Vec<(f64, f64)> {
        let d = self.domain(k);
        // A range with no bound is every place of a closed coordinate.
        if let ParamDomain::Periodic { period, base, .. } = d
            && !(x.hi - x.lo).is_finite()
        {
            return vec![(base, base + period)];
        }
        if let ParamDomain::Bounded(e) = d {
            // Past a bounded end the wall is read at the end.
            return vec![(e.clamp_value(x.lo), e.clamp_value(x.hi))];
        }
        (self.wall.parts_read(axis(k), x.lo, x.hi)).unwrap_or_else(|| vec![(x.lo, x.hi)])
    }

    /// How fast the wall runs as `c` moves, where `c` and `w` are in these ranges. Read at the
    /// box's corners and middle, and `sampled` set, where the wall has no enclosure.
    fn speed(&self, across: usize, c: Ivl, w: Ivl, sampled: &OnceLock<()>) -> Speed {
        let parts = |k: usize, x: Ivl| self.boxes_read(k, x);
        // The partials' hull over the box: any mean of them over a segment in it is in it too.
        let mut held: Option<[Vec3<Ivl>; 2]> = None;
        let mut portable = true;
        let mut add = |su: Vec3<Ivl>, sv: Vec3<Ivl>| {
            let hull =
                |p: Vec3<Ivl>, q: Vec3<Ivl>| Vec3::new(p.x.hull(q.x), p.y.hull(q.y), p.z.hull(q.z));
            held = Some(held.map_or([su, sv], |[u, v]| [hull(u, su), hull(v, sv)]));
        };
        for (c0, c1) in parts(across, c) {
            for &(w0, w1) in &parts(1 - across, w) {
                let (u, v) = if across == 0 {
                    ((c0, c1), (w0, w1))
                } else {
                    ((w0, w1), (c0, c1))
                };
                let read = Extent2d::from_bounds(u.0, v.0, u.1, v.1).and_then(|uv| {
                    // Only the first enclosure travels: if it failed, the fallback
                    // might not be the route taken at a different origin.
                    let first = self.wall.jet1_over(uv);
                    portable &= first.is_some_and(|j| {
                        [j.p.x, j.p.y, j.p.z]
                            .iter()
                            .all(|x| x.mag() <= WallKey::ROOM)
                    });
                    first
                        .map(|j| [j.su, j.sv])
                        .or_else(|| self.wall.swept_jet_over(uv).map(|j| [j.su, j.sv]))
                });
                let finite = |d: &Vec3<Ivl>| d.x.is_finite() && d.y.is_finite() && d.z.is_finite();
                if let Some([su, sv]) = read.filter(|j| j.iter().all(finite)) {
                    add(su, sv);
                    continue;
                }
                sampled.get_or_init(|| ());
                for p in [
                    Point2::new(0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1)),
                    Point2::new(u.0, v.0),
                    Point2::new(u.1, v.0),
                    Point2::new(u.0, v.1),
                    Point2::new(u.1, v.1),
                ] {
                    let j = self.wall.jet::<1>(p, [Approach::Above; 2]);
                    let ivl = |d: Vec3| Vec3::new(Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z));
                    if let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) {
                        add(ivl(su), ivl(sv));
                    }
                }
            }
        }
        let Some([su, sv]) = held else {
            return Speed {
                off: Ivl::new(0.0, f64::INFINITY),
                whole: f64::INFINITY,
                along: 0.0,
                portable: false,
            };
        };
        let (c, w) = if across == 0 { (su, sv) } else { (sv, su) };
        let size = |d: Vec3<Ivl>| (d.x.square() + d.y.square() + d.z.square()).sqrt();
        let (n, size_w, whole) = (size(c.cross(w)), size(w), size(c));
        // The one's part square to the other, whichever each of them is in the box.
        let square = |to: Ivl| {
            if to.lo > 0.0 {
                (n / to).lo.max(0.0)
            } else {
                0.0
            }
        };
        let off = if size_w.lo > 0.0 {
            Ivl::new(square(size_w), (n / size_w).hi.min(whole.hi))
        } else {
            Ivl::new(0.0, whole.hi)
        };
        Speed {
            off,
            whole: whole.hi,
            along: square(whole),
            portable,
        }
    }

    /// What `rail` does with the piece: whether it misses it, or every crossing and touch between
    /// its ends, however far from them, every stretch along it, and the ends that stand on it,
    /// with the side the curve runs on beside each. Where that is not proved it says so
    /// ([`Met::Undecided`]), and gives what an unproved gap or wall speed leaves of it.
    ///
    /// # Errors
    ///
    /// [`Unread`] where the budget ran out, or it was asked to stop.
    pub fn meets(
        &self,
        rail: &OnWall<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Met, Unread> {
        self.meets_with(rail, budget, stop, &mut SeamSpeeds::default(), None)
    }

    pub(super) fn meets_with(
        &self,
        rail: &OnWall<'_>,
        budget: &mut Budget,
        stop: &Stop,
        memo: &mut SeamSpeeds,
        scratch: Option<&mut Scratch>,
    ) -> Result<Met, Unread> {
        let gap = rail.gap.value();
        if !(gap.is_finite() && gap >= 0.0) {
            let at = rail.curve.point(rail.over.mid());
            return Ok(Met::Undecided(Undecided { at, unproved: None }));
        }
        if rail.held == [None; 2] && self.apart(rail) {
            return Ok(Met::Miss);
        }
        let read = match &self.line {
            Some(line) => self.meets_line(*line, rail, gap, budget, stop, memo, scratch),
            None => self.meets_slanted(rail, budget, stop),
        };
        match read {
            Ok(met) => Ok(met),
            Err(Halt::Undecided(at)) => Ok(Met::Undecided(Undecided { at, unproved: None })),
            Err(Halt::Exhausted) => Err(Unread::Exhausted),
            Err(Halt::Stopped) => Err(Unread::Stopped),
        }
    }

    /// Whether the boxes of the two curves are out of reach of each other: proved apart in
    /// space, whatever is known of the pcurves.
    fn apart(&self, rail: &OnWall<'_>) -> bool {
        let of = |c: &Curve, over: Extent1d| c.enclose_over(over.min(), over.max());
        let (p, q) = (of(rail.curve, rail.over), of(&self.curve, self.interval));
        let ivl = |x: f64| Ivl::from(x);
        let far = (ivl(self.reach) + ivl(rail.gap.value()) + ivl(self.most)).hi;
        [p.x - q.x, p.y - q.y, p.z - q.z]
            .iter()
            .any(|d| d.is_finite() && d.mig() > far)
    }

    fn meets_line(
        &self,
        line: Line,
        rail: &OnWall<'_>,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
        memo: &mut SeamSpeeds,
        mut scratch: Option<&mut Scratch>,
    ) -> Result<Met, Halt> {
        let at = rail.curve.point(rail.over.mid());
        // The seam's own evidence: the recorded bound where it is one, else it is measured.
        let own = match self.gap {
            Bound::Proved(g) => g,
            Bound::Sampled(_) | Bound::Unknown => {
                self.own_gap(budget, stop)?.ok_or(Halt::Undecided(at))?
            }
        };
        let proved = matches!(rail.gap, Bound::Proved(_));
        let known = !matches!(rail.gap, Bound::Unknown);
        let answer = |(found, owed): (Found, Option<Owed>), whole: bool, at: Point3| {
            let proved = whole && proved && owed.is_none();
            found.answer(proved, owed, at, !(whole && known))
        };
        match self.read(
            line,
            rail,
            Some([gap, own]),
            budget,
            stop,
            memo,
            scratch.as_deref_mut(),
        ) {
            Ok(read) => Ok(answer(read, true, at)),
            // perf: a curve not decided within its gap is read once more, as its pcurve, for
            // `Undecided::unproved`. That is never given as proved.
            Err(Halt::Undecided(at)) if gap > 0.0 || own > 0.0 => {
                match self.read(line, rail, Some([0.0; 2]), budget, stop, memo, scratch) {
                    Ok(read) => Ok(answer(read, false, at)),
                    Err(Halt::Undecided(_)) => Err(Halt::Undecided(at)),
                    Err(other) => Err(other),
                }
            }
            Err(other) => Err(other),
        }
    }

    /// Whether `rail`'s pcurve meets the piece's line, every copy of it, nowhere but at its own ends:
    /// proved in the chart, whatever the wall's speed. It says nothing of the curve, which stands off
    /// its pcurve by the [`OnWall::gap`].
    ///
    /// # Errors
    ///
    /// [`Unread`] where the budget ran out, or it was asked to stop.
    pub(super) fn misses_in_chart(
        &self,
        rail: &OnWall<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Unread> {
        let Some(line) = self.line else {
            return Ok(false);
        };
        match self.read(
            line,
            rail,
            None,
            budget,
            stop,
            &mut SeamSpeeds::default(),
            None,
        ) {
            Ok((Found::Miss, _)) => Ok(true),
            Ok((Found::Contacts(c), _)) => Ok(c.events.is_empty() && c.along.is_empty()),
            Err(Halt::Undecided(_)) => Ok(false),
            Err(Halt::Exhausted) => Err(Unread::Exhausted),
            Err(Halt::Stopped) => Err(Unread::Stopped),
        }
    }

    /// What `rail` does with a piece on `line`, the curve within the first of `gaps` of its pcurve and
    /// the seam within the second of its, and what that owes. `None`: the pcurves in the chart alone,
    /// where no wall speed says what counts as on the line.
    fn read(
        &self,
        line: Line,
        rail: &OnWall<'_>,
        gaps: Option<[f64; 2]>,
        budget: &mut Budget,
        stop: &Stop,
        memo: &mut SeamSpeeds,
        scratch: Option<&mut Scratch>,
    ) -> Result<(Found, Option<Owed>), Halt> {
        let [gap, own] = gaps.unwrap_or([0.0; 2]);
        let over = rail.over;
        let at = rail.curve.point(over.mid());
        let undecided = Halt::Undecided(at);
        let c = rail
            .range(line.across, self.reach, budget, stop)?
            .ok_or(undecided)?;
        let sampled = OnceLock::new();
        let period = self.domain(line.across).period();
        // The next copy on each side too: an end may stand there by its vertex, and near a pole
        // the gap may reach it.
        let (first, last) = match period {
            None => (0, 0),
            Some(p) => {
                copies((c.lo - line.at) / p - 0.5, (c.hi - line.at) / p + 0.5).ok_or(undecided)?
            }
        };
        let mut met = Contacts::NONE;
        let speeds = Speeds {
            piece: self,
            across: line.across,
            sampled: &sampled,
            boxes: Mutex::new(ReadingBoxes {
                local: Boxes::new(),
                shared: memo.boxes(&self.wall, line.across),
                prior: scratch.and_then(|s| Some((WallKey::of(&self.wall, line.across)?, s))),
            }),
        };
        for turn in first..=last {
            Halt::charge(budget, stop)?;
            let turn = turn as f64;
            let at = line.at + turn * period.unwrap_or(0.0);
            // What the turns leave in doubt of the copy's place widens its line. Near 0 it can be far
            // more than the place's own rounding.
            let slack = turned_back(Ivl::from(line.at), -turn, period)
                .sub_ulp(Ivl::from(at))
                .mag();
            let walk = Walk {
                piece: self,
                line: Line {
                    loose: (line.loose + slack).next_up(),
                    ..line
                },
                at,
                rail,
                gap,
                own,
                chart: gaps.is_none(),
                tight: Gaps::default(),
                speeds: &speeds,
            };
            // So many turns off that the seam's line is not told from one its reach away.
            let told = if gaps.is_none() {
                period.is_none_or(|p| rounding(walk.at) + slack <= p * FLAT)
            } else {
                let ivl = |x: f64| Ivl::from(x);
                let w = part(rail.pcurve.point(over.mid()), 1 - line.across);
                let speed = speeds.over(ivl(walk.at), ivl(w));
                (rounding(walk.at) + slack) * speed.whole <= self.reach
            };
            if !told {
                return Err(undecided);
            }
            walk.read(&mut met, budget, stop)?;
        }
        // An end known by its vertex to stand on the piece, farther off its line than any copy
        // read (at a pole, or recorded there loosely), has no side.
        for (end, held) in met.ends.iter_mut().zip(rail.held) {
            if let (None, Some(stand)) = (&end, held) {
                *end = Some(EndOn {
                    stand,
                    side: 0.0,
                    on: true,
                });
            }
        }
        met.events.sort_by(|a, b| a.t.total_cmp(&b.t));
        met.along.sort_by(|a, b| a.min().total_cmp(&b.min()));
        let speed = self.line_sampled || sampled.get().is_some();
        Ok((met.found(), speed.then_some(Owed::SeamWallSpeed)))
    }

    /// [`SeamPiece::meets`] for a piece that is no line of the chart: clear, or met only where an
    /// end of the curve is the piece's end, one vertex ([`OnWall::held`]). A meeting is that
    /// vertex's where it is within the reach of both ends along both curves.
    fn meets_slanted(
        &self,
        rail: &OnWall<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Met, Halt> {
        let (reach, over) = (self.reach, rail.over);
        let mid = rail.curve.point(over.mid());
        let found = rail
            .curve
            .meetings(over, &self.curve, self.interval, reach, budget, stop)
            .map_err(|e| match e {
                scx_curve::CurveError::Stopped => Halt::Stopped,
                scx_curve::CurveError::Exhausted(_) => Halt::Exhausted,
                _ => Halt::Undecided(mid),
            })?;
        let mut met = Contacts::NONE;
        // The end of `iv` that all of `[a, b]` is within the reach of along `curve`.
        let end_of = |curve: &Curve, iv: Extent1d, [a, b]: [f64; 2]| -> [bool; 2] {
            [(iv.min(), b), (a, iv.max())].map(|(a, b)| a >= b || spread(curve, a, b) <= reach)
        };
        for m in &found.meets {
            let on = match m {
                Meeting::Point { t, .. } => t.map(|t| [t, t]),
                Meeting::Overlap { over, .. } => over.map(|o| [o.min(), o.max()]),
            };
            let ours = end_of(rail.curve, over, on[0]);
            let its = end_of(&self.curve, self.interval, on[1]);
            let vertex = (0..2).any(|k| {
                ours.get(k) == Some(&true)
                    && matches!(rail.held.get(k), Some(Some(Stand::End(e)))
                        if its.get(*e) == Some(&true))
            });
            if !vertex {
                return Err(Halt::Undecided(rail.curve.point(on[0][0])));
            }
        }
        for (end, held) in met.ends.iter_mut().zip(rail.held) {
            *end = held.map(|stand| EndOn {
                stand,
                side: 0.0,
                on: true,
            });
        }
        let proved = found.proved && found.owed.is_none();
        Ok(met.found().answer(proved, found.owed, mid, false))
    }

    /// The side of the seam's line `p` lies on, off its nearest copy, as [`EndOn::side`]: 0 on it, or
    /// where the seam is no line of the chart.
    pub(super) fn side_at(&self, p: Point2) -> f64 {
        let Some(line) = self.line else {
            return 0.0;
        };
        let mut d = part(p, line.across) - line.at;
        if let Some(w) = self.domain(line.across).period() {
            d -= (d / w).round() * w;
        }
        if d.abs() <= line.loose + rounding(line.at) {
            0.0
        } else {
            sign(d) * line.sign
        }
    }

    /// Where `rail`'s last stretch before its end `k` starts, for a curve that runs into the seam's own
    /// vertex there along the seam: all of it within `zone` of the seam's line, within [`RUN`] zones of
    /// that end, and going one way from the line at the chart's resolution, so that it is read as one
    /// crossing at most and lies along it nowhere. That is no exact count of roots: a shallow dip within
    /// the rounding band can hold two. `None` where that is not proved, where the curve leaves the line at once, within a few
    /// zones, or where the curve's own gap is more than the zone.
    pub(super) fn runs_in(&self, rail: &OnWall<'_>, k: usize, zone: f64) -> Option<f64> {
        let line = self.line?;
        if !matches!(rail.gap, Bound::Proved(g) if g <= zone) {
            return None;
        }
        let (from, to) = (rail.over.min(), rail.over.max());
        let end = if k == 0 { from } else { to };
        let place = |by: f64| if k == 0 { from + by } else { to - by };
        let period = self.domain(line.across).period();
        let sampled = OnceLock::new();
        let near = |by: f64| {
            let t = place(by);
            let (a, b) = (t.min(end), t.max(end));
            if !(spread(rail.curve, a, b) <= RUN * zone)
                || walk::knot_in(rail.pcurve, a, b).is_some()
            {
                return false;
            }
            // One way from the line: its slope there grows from the end on.
            let bend = rail.pcurve.enclose_derivs_over::<2>(Ivl::new(a, b)).d[1];
            let bend = if line.across == 0 { bend.x } else { bend.y };
            let slope = |t: f64, side: Approach| {
                let d = rail.pcurve.jet::<1>(t, side).d[0];
                if line.across == 0 { d.x } else { d.y }
            };
            let slopes = [slope(a, Approach::Above), slope(b, Approach::Below)];
            // At the end itself the slope may be 0, to a rounding of the place there.
            let [first, last] = slopes;
            let [at_end, away] = if k == 0 { [first, last] } else { [last, first] };
            let one_way = at_end * away >= 0.0 || at_end.abs() * (b - a) <= rounding(line.at);
            if !(bend.is_finite() && bend.mig() > 0.0 && one_way) {
                return false;
            }
            let on = rail.pcurve.enclose_over(a, b);
            let (c, w) = (part_over(on, line.across), part_over(on, 1 - line.across));
            let turns = period.map_or(0.0, |p| ((c.mid() - line.at) / p).round());
            let d = turned_back(c, turns, period) - Ivl::from(line.at);
            let fast = self.speed(line.across, c, w, &sampled).whole;
            (d.mag() + line.loose + rounding(line.at)) * fast <= zone && sampled.get().is_none()
        };
        let whole = to - from;
        let far = |by: f64| (rail.curve.point(place(by)) - rail.curve.point(end)).length();
        let mut by = whole;
        for _ in 0..STEPS {
            if far(by) <= 4.0 * zone {
                break;
            }
            by *= 0.5;
        }
        if by >= whole || !near(by) {
            return None;
        }
        while 2.0 * by < whole && near(2.0 * by) {
            by *= 2.0;
        }
        let (mut held, mut past) = (by, (2.0 * by).min(whole));
        for _ in 0..32 {
            let mid = 0.5 * (held + past);
            if near(mid) {
                held = mid;
            } else {
                past = mid;
            }
        }
        Some(place(held))
    }

    /// The piece's two ends in space.
    fn end_points(&self) -> [Point3; 2] {
        [self.interval.min(), self.interval.max()].map(|t| self.curve.point(t))
    }

    /// The piece's end within `reach` of `p`.
    fn near_end(&self, p: Point3, reach: f64) -> Option<usize> {
        let off = self.end_points().map(|e| (e - p).length());
        // The nearer, where it is within the reach of both.
        let k = usize::from(off[1] < off[0]);
        off.get(k).filter(|&&d| d <= reach).map(|_| k)
    }

    /// The parameter where the piece passes the coordinate `w` along it, `None` past its ends.
    fn along(&self, line: &Line, mut w: f64) -> Option<f64> {
        let k = 1 - line.across;
        let [a, b] = line.span;
        if let Some(p) = self.domain(k).period() {
            // The copy nearest the piece's middle.
            w -= ((w - 0.5 * (a + b)) / p).round() * p;
        }
        let iv = self.interval;
        (a.min(b) < w && w < a.max(b))
            .then(|| root(|s| part(self.pcurve.point(s), k) - w, iv.min(), iv.max()))
    }
}

/// One edge a face uses on both its sides, as [`seam_edges`] reads it.
#[derive(Debug, Clone)]
pub struct SeamEdge {
    /// The edge.
    pub edge: EdgeId,
    /// Its start and end vertices.
    pub ends: [VertexId; 2],
    /// Whether its two uses hold one line of the chart, not two a period apart: a slit in the
    /// face and no seam. (Its uses' pcurves say so; without them it is taken for a seam.)
    pub slit: bool,
    /// The piece, to find crossings on ([`SeamPiece::meets`]).
    pub piece: SeamPiece,
}

impl SeamEdge {
    /// `edge` of a face on `was` ([`closed_wall`]) with its `shape`, its two uses there and whether they are a
    /// `slit`'s. `None` for an edge
    /// the draft does not hold, or one collapsed to a point.
    pub(super) fn new(
        draft: &Draft,
        (was, slit): (&Surface, bool),
        (edge, shape, uses): (EdgeId, &EdgeShape, [SeamUse<'_>; 2]),
        zone: f64,
        pay: &mut impl Payer,
    ) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = shape else {
            return None;
        };
        let e = draft.edge(edge)?;
        let reach = e.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone));
        let mut piece = SeamPiece::paid(was, curve, uses, *interval, reach, pay);
        piece.zone = zone;
        Some(Self {
            edge,
            ends: e.ends(),
            slit,
            piece,
        })
    }
}

/// `wall` with the period of each direction its net is proved to close in, though none is recorded
/// (row `PF7311`): a sphere's NURBS image over its face's box closes and says nothing of it, and its
/// seam's two uses, a whole domain apart, are one line only modulo that period. A creased net closes
/// too: the reading is of points, and on each side of the cut they are the net's own.
// perf: two rows of poles compared for each axis with no period
pub(super) fn closed_wall(wall: &Surface) -> Cow<'_, Surface> {
    let Surface::Nurbs(net) = wall else {
        return Cow::Borrowed(wall);
    };
    let unsaid = |axis| net.period(axis).is_none() && net.closes(axis);
    if [ParamAxis::U, ParamAxis::V].into_iter().any(unsaid) {
        Cow::Owned(Surface::Nurbs(Arc::new(
            NurbsSurface::clone(net).with_periods(),
        )))
    } else {
        Cow::Borrowed(wall)
    }
}

/// Whether the two uses of `edge` in a face's `loops` on `wall` hold one line of the chart, not
/// two a period apart ([`SeamEdge::slit`]).
#[must_use]
pub fn is_slit(wall: &Surface, loops: &[LoopRecord], edge: EdgeId) -> bool {
    let uses = loops.iter().flat_map(|l| &l.uses);
    runs_one_line(&closed_wall(wall), uses.filter(|u| u.edge == edge))
}

/// Whether `uses`, all those of one edge in a face on `wall` ([`closed_wall`]), are two on one line of
/// the chart.
fn runs_one_line<'a>(wall: &Surface, uses: impl Iterator<Item = &'a EdgeUse>) -> bool {
    let mids: Vec<Point2> = uses
        .filter_map(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
            UseGeom::Point(_) => None,
        })
        .collect();
    let domain = wall.domain();
    let periods = [domain.u.period(), domain.v.period()];
    match mids.as_slice() {
        [p, q] => [p.x - q.x, p.y - q.y]
            .iter()
            .zip(periods)
            .all(|(d, period)| period.is_none_or(|w| d.abs() < 0.5 * w)),
        _ => false,
    }
}

/// The uses in `loops` of each edge they use more than once, in the order the edges are first passed.
fn twice_used(loops: &[LoopRecord]) -> Vec<Vec<&EdgeUse>> {
    let mut at: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut all: Vec<Vec<&EdgeUse>> = Vec::new();
    for u in loops.iter().flat_map(|l| &l.uses) {
        let k = *at.entry(u.edge).or_insert(all.len());
        match all.get_mut(k) {
            Some(uses) => uses.push(u),
            None => all.push(vec![u]),
        }
    }
    all.retain(|uses| uses.len() > 1);
    all
}

/// The edges `face` uses on both its sides, in the order its loops first pass them (one side
/// of a seam split by features passes its pieces in order along it): the seam's pieces, each
/// of a torus's two seams', and any slit ([`SeamEdge::slit`]). The one reading of a face's seam
/// that a cut across the face's holes and a blend that ends a seam on its rail both find
/// crossings on. Empty where the face has none.
///
/// # Errors
///
/// [`SeamError::Undecided`] for one without a pcurve on each side, [`SeamError::Pending`] for one with no
/// curve yet, [`SeamError::Absent`] for a face or edge the draft does not hold.
pub fn seam_edges(draft: &Draft, face: FaceId, zone: f64) -> Result<Vec<SeamEdge>, SeamError> {
    read_edges(draft, face, zone, &mut Free)
}

/// [`seam_edges`] for a caller with a budget: `pay` is asked before each step for what it takes, in
/// enclosures of one span of a curve or one piece of the wall, and one unit for each use of the face.
/// A place on a wall carried through a volume map takes a unit for each map it goes through and each
/// number under them ([`Procedural::reads`](scx_surface::Procedural::reads)). A wall of too many pieces to
/// count within a step, or of too many maps, is not read: its seams are undecided.
///
/// # Errors
///
/// The first error of `pay`; within it, those of [`seam_edges`].
pub fn seam_edges_paid<E>(
    draft: &Draft,
    face: FaceId,
    zone: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Result<Vec<SeamEdge>, SeamError>, E> {
    paid(pay, |pay| read_edges(draft, face, zone, pay))
}

/// What one place on `wall` takes: 1, or where it is carried through a volume map, or moved off a wall
/// that is, the count it keeps of its maps and what lies under them, as a point goes through them all.
fn place_work(wall: &Surface) -> usize {
    let mut base = wall;
    while let Surface::Procedural(p) = base {
        match (p.definition(), wall) {
            (Definition::InVolume(_), Surface::Procedural(whole)) => return whole.reads(),
            (Definition::Offset(o), _) => base = o.base(),
            _ => return 1,
        }
    }
    1
}

fn read_edges(
    draft: &Draft,
    face: FaceId,
    zone: f64,
    pay: &mut impl Payer,
) -> Result<Vec<SeamEdge>, SeamError> {
    let Some(f) = draft.face(face) else {
        return Err(SeamError::Absent {
            entity: crate::Entity::Face(face),
        });
    };
    let mut out: Vec<SeamEdge> = Vec::new();
    // a reading `pay` ends is no answer
    let short = |edge: EdgeId| SeamError::Undecided {
        face,
        seam: edge,
        edge,
    };
    for lp in &f.record().loops {
        if !pay.stores(|| 1 + lp.uses.len())
            && let Some(u) = lp.uses.first()
        {
            return Err(short(u.edge));
        }
    }
    let all = twice_used(&f.record().loops);
    let Some(first) = all.first().and_then(|uses| uses.first()).map(|u| u.edge) else {
        return Ok(out);
    };
    // its rows compared and its poles gone over for each direction, and all of them copied
    let closing = || match f.surface() {
        Surface::Nurbs(net) => 1 + 4 * net.points().points().len() / READ_PER_UNIT,
        _ => 1,
    };
    if !pay.stores(closing) {
        return Err(short(first));
    }
    let wall = closed_wall(f.surface());
    // perf: each edge's uses at once, for one pass and a sort, not a search of the face for each
    for uses in all {
        let Some(edge) = uses.first().map(|u| u.edge) else {
            continue;
        };
        let e = draft.edge(edge).ok_or(SeamError::Absent {
            entity: crate::Entity::Edge(edge),
        })?;
        let shape = match e.shape().ok_or(SeamError::Pending { edge })? {
            shape @ EdgeShape::Curve { .. } => shape,
            EdgeShape::Collapsed => continue,
        };
        let middles = || {
            let of = |u: &&EdgeUse| match &u.geom {
                UseGeom::Pcurve { curve, interval } => 1 + point_work(curve, interval.mid()),
                UseGeom::Point(_) => 1,
            };
            uses.iter().map(of).sum()
        };
        if !pay.takes(middles) {
            return Err(short(edge));
        }
        let slit = runs_one_line(&wall, uses.iter().copied());
        let mut uses = uses.iter().map(|u| match &u.geom {
            UseGeom::Pcurve { curve, .. } => Some(SeamUse {
                pcurve: curve,
                gap: Bound::of(u, zone),
            }),
            UseGeom::Point(_) => None,
        });
        let both = match (uses.next().flatten(), uses.next().flatten()) {
            (Some(one), Some(two)) => Some([one, two]),
            _ => None,
        };
        let read = both
            .and_then(|uses| SeamEdge::new(draft, (&wall, slit), (edge, shape, uses), zone, pay));
        out.push(read.filter(|_| !pay.ended()).ok_or_else(|| short(edge))?);
    }
    Ok(out)
}

/// The root of `f` on `[a, b]`, its signs at the two ends opposite, by bisection to the last
/// bit or [`STEPS`].
pub(super) fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let above = f(a) >= 0.0;
    for _ in 0..STEPS {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            break;
        }
        if (f(m) >= 0.0) == above {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// The looks a reading takes at the stop, counted, and a stop set at one of them.
#[cfg(test)]
mod looks {
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::sync::{Mutex, MutexGuard, PoisonError};

    use super::Stop;

    #[derive(Debug, Clone, Copy, Default)]
    pub(super) struct Looks {
        pub all: u64,
        /// The most charged between two.
        pub most: u64,
        /// The measured bounds looked at, and the most for one stretch.
        pub entries: [u64; 2],
        stop_at: Option<u64>,
    }

    /// The stops being watched, each by where it lies: a reading with any other stop isn't counted.
    static WATCHED: Mutex<Vec<(usize, Looks)>> = Mutex::new(Vec::new());

    fn watched() -> MutexGuard<'static, Vec<(usize, Looks)>> {
        WATCHED.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn place(stop: &Stop) -> usize {
        std::ptr::from_ref(stop).addr()
    }

    pub(super) fn look(stop: &Stop, n: usize) {
        let mut all = watched();
        let Some((_, looks)) = all.iter_mut().find(|(at, _)| *at == place(stop)) else {
            return;
        };
        if looks.stop_at == Some(looks.all) {
            stop.set();
        }
        looks.all += 1;
        looks.most = looks.most.max(n as u64);
    }

    /// Adds what one walk looked at of its measured bounds.
    pub(super) fn entries(stop: &Stop, seen: &[AtomicU64; 2]) {
        let mut all = watched();
        if let Some((_, looks)) = all.iter_mut().find(|(at, _)| *at == place(stop)) {
            let [n, most] = seen.each_ref().map(|n| n.load(Ordering::Relaxed));
            looks.entries = [looks.entries[0] + n, looks.entries[1].max(most)];
        }
    }

    /// What `read` gives with a stop set at its `stop_at`-th look, and the looks it took.
    pub(super) fn watch<T>(stop_at: Option<u64>, read: impl FnOnce(&Stop) -> T) -> (T, Looks) {
        let stop = Stop::new();
        let looks = Looks {
            stop_at,
            ..Looks::default()
        };
        watched().push((place(&stop), looks));
        let got = read(&stop);
        let mut all = watched();
        let i = all.iter().position(|(at, _)| *at == place(&stop));
        let looks = i.map_or_else(Looks::default, |i| all.swap_remove(i).1);
        (got, looks)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_curve::{Line, Line2};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cylinder, Sphere};

    use super::*;

    const REACH: f64 = 1e-5;

    fn over(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// The unit cylinder, `u` the arc from the seam at `(1, 0)`, `v` the height.
    fn wall() -> Surface {
        Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into()
    }

    /// The seam `u = 0` from height `a` up to `b`.
    fn seam(a: f64, b: f64) -> SeamPiece {
        SeamPiece::new(
            &wall(),
            &Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z)
                .unwrap()
                .into(),
            exact(&Curve2::Line(
                Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap(),
            )),
            over(a, b),
            REACH,
        )
    }

    /// One circuit reads the same stretches against several copies of the line.
    /// Both ends still have their own side and the walk still pays for each copy.
    #[test]
    fn one_turn_keeps_both_ends_and_charges_the_walk() {
        let piece = seam(0.0, std::f64::consts::PI);
        let rail = OnWall {
            curve: &scx_curve::Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
                .unwrap()
                .into(),
            pcurve: &Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0))
                .unwrap()
                .into(),
            over: over(0.0, std::f64::consts::TAU),
            held: [Some(Stand::End(0)); 2],
            gap: Bound::Proved(1e-9),
        };
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let contacts = proved(piece.meets(&rail, &mut budget, &stop));
        assert!(contacts.events.is_empty() && contacts.along.is_empty());
        assert_eq!(
            contacts.ends,
            [1.0, -1.0].map(|side| Some(EndOn {
                stand: Stand::End(0),
                side,
                on: true,
            }))
        );
        let mut short = Budget::new(budget.used() - 1);
        assert_eq!(
            piece.meets(&rail, &mut short, &stop),
            Err(Unread::Exhausted)
        );
        stop.set();
        assert_eq!(piece.meets(&rail, &mut budget, &stop), Err(Unread::Stopped));
    }

    #[test]
    fn only_a_translation_shares_analytic_wall_speeds() {
        let placed = |p| Frame::new(p, Vec3::new(1.0, 2.0, -3.0), Vec3::X).unwrap();
        let home = placed(Point3::ORIGIN);
        let away = placed(Point3::new(6e9, -4e9, 1e9));
        let huge = placed(Point3::new(f64::MAX, 0.0, 0.0));
        let walls = |f, s, r| -> [Surface; 4] {
            let r = Length::from_mm(r);
            [
                Cylinder::new(f, r, s).unwrap().into(),
                scx_surface::Cone::new(f, r, 0.35, s).unwrap().into(),
                Sphere::new(f, r, s).unwrap().into(),
                scx_surface::Torus::new(f, r, Length::from_mm(0.5), s)
                    .unwrap()
                    .into(),
            ]
        };
        let uv = Extent2d::from_bounds(0.2, 0.1, 0.4, 0.3).unwrap();
        let partials = |w: &Surface| {
            let j = w.jet1_over(uv).unwrap();
            [j.su, j.sv].map(|v| [v.x, v.y, v.z].map(|q| [q.lo.to_bits(), q.hi.to_bits()]))
        };
        let keys = |f, s, r, k| walls(f, s, r).map(|w| WallKey::of(&w, k));
        let a = keys(home, Sense::Forward, 2.0, 0);
        assert!(a.iter().all(Option::is_some));
        assert_eq!(a, keys(away, Sense::Forward, 2.0, 0));
        assert_eq!(
            walls(home, Sense::Forward, 2.0).each_ref().map(partials),
            walls(away, Sense::Forward, 2.0).each_ref().map(partials)
        );
        for other in [
            keys(home.half_turn_about_x(), Sense::Forward, 2.0, 0),
            keys(home, Sense::Reversed, 2.0, 0),
            keys(home, Sense::Forward, 2.0_f64.next_up(), 0),
            keys(home, Sense::Forward, 2.0, 1),
            keys(huge, Sense::Forward, 2.0, 0),
        ] {
            assert!(a.iter().zip(other).all(|(&x, y)| x != y));
        }
    }

    #[test]
    fn extreme_heights_never_supply_speeds_to_another_placement() {
        let piece = seam(0.0, 1.0);
        let mut memo = SeamSpeeds::default();
        let sampled = OnceLock::new();
        let c = Ivl::from(0.125);
        let w = Ivl::from(f64::MAX / 2.0);
        let speeds = Speeds {
            piece: &piece,
            across: 0,
            sampled: &sampled,
            boxes: Mutex::new(ReadingBoxes {
                local: Boxes::new(),
                shared: memo.boxes(&piece.wall, 0),
                prior: None,
            }),
        };
        let speed = speeds.over(c, w);
        assert!(speed.whole.is_finite() && !speed.portable);
        assert!(sampled.get().is_none());
        assert!(memo.walls.values().all(Boxes::is_empty));
    }

    #[test]
    fn one_cylinder_strip_covers_all_finite_heights_in_range() {
        let c = Ivl::new(-0.2, 0.1);
        let bits = |s: Speed| [s.off.lo, s.off.hi, s.whole, s.along].map(f64::to_bits);
        let mut scratch = Scratch::new();
        for axis in [Vec3::Z, Vec3::new(1.0, -2.0, 3.0)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let frame = Frame::new(Point3::new(-1e8, 2e8, 3e8), axis, Vec3::X).unwrap();
                let wall = Cylinder::new(frame, Length::from_mm(1.0), sense).unwrap();
                let piece = SeamPiece::new(
                    &wall.into(),
                    &Line::new(frame.origin() + *frame.x(), *frame.z() * sense.sign())
                        .unwrap()
                        .into(),
                    exact(
                        &Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0))
                            .unwrap()
                            .into(),
                    ),
                    over(0.0, 1.0),
                    REACH,
                );
                let first = piece.speed(0, c, Ivl::from(0.0), &OnceLock::new());
                for w in [
                    Ivl::new(1.0, 1.25),
                    Ivl::from(-0.0),
                    Ivl::new(-1e6, 1e6),
                    Ivl::new(-WallKey::ROOM, WallKey::ROOM),
                ] {
                    let direct = piece.speed(0, c, w, &OnceLock::new());
                    assert_eq!(bits(direct), bits(first));
                    let mut memo = SeamSpeeds::default();
                    let sampled = OnceLock::new();
                    let speeds = Speeds {
                        piece: &piece,
                        across: 0,
                        sampled: &sampled,
                        boxes: Mutex::new(ReadingBoxes {
                            local: Boxes::new(),
                            shared: memo.boxes(&piece.wall, 0),
                            prior: Some((WallKey::of(&piece.wall, 0).unwrap(), &mut scratch)),
                        }),
                    };
                    assert_eq!(bits(speeds.over(c, w)), bits(direct));
                    assert!(sampled.get().is_none());
                    let _ = scratch.end_pass();
                }
            }
        }
        assert!(!scratch.is_empty());
    }

    #[test]
    fn a_moving_circular_rail_keeps_the_walk_and_its_budget() {
        let piece = seam(0.0, 8.0);
        let read = |z: f64, scratch: Option<&mut Scratch>, budget: &mut Budget, stop: &Stop| {
            let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let rail = OnWall {
                curve: &scx_curve::Circle::new(frame, Length::from_mm(1.0), Sense::Forward)
                    .unwrap()
                    .into(),
                pcurve: &Line2::new(Point2::new(0.0, z), Vec2::new(1.0, 0.0))
                    .unwrap()
                    .into(),
                over: over(0.0, std::f64::consts::TAU),
                held: [Some(Stand::Inside(z)); 2],
                gap: Bound::Proved(1e-9),
            };
            piece.meets_with(&rail, budget, stop, &mut SeamSpeeds::default(), scratch)
        };
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        for z in [1.0, 3.0, 2.0, 0.5] {
            let mut cold = Budget::unlimited();
            let expected = read(z, None, &mut cold, &stop);
            assert!(matches!(expected, Ok(Met::Contacts(_))));
            let mut warm = Budget::new(cold.used());
            assert_eq!(read(z, Some(&mut scratch), &mut warm, &stop), expected);
            assert_eq!(warm.used(), cold.used());
            let mut short = Budget::new(cold.used() - 1);
            assert_eq!(
                read(z, Some(&mut scratch), &mut short, &stop),
                Err(Unread::Exhausted)
            );
            let _ = scratch.end_pass();
        }
        assert!(!scratch.is_empty());
        stop.set();
        assert_eq!(
            read(1.0, Some(&mut scratch), &mut Budget::unlimited(), &stop),
            Err(Unread::Stopped)
        );
    }

    #[test]
    fn translated_circuit_keeps_contacts_budget_and_stop() {
        let read = |z: f64, memo: &mut SeamSpeeds, budget: &mut Budget, stop: &Stop| {
            let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let wall = Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
            let piece = SeamPiece::new(
                &wall.into(),
                &Line::new(Point3::new(1.0, 0.0, z), Vec3::Z).unwrap().into(),
                exact(
                    &Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0))
                        .unwrap()
                        .into(),
                ),
                over(0.0, 1.5),
                REACH,
            );
            let rail = OnWall {
                curve: &scx_curve::Circle::new(frame, Length::from_mm(1.0), Sense::Forward)
                    .unwrap()
                    .into(),
                pcurve: &Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0))
                    .unwrap()
                    .into(),
                over: over(0.0, std::f64::consts::TAU),
                held: [Some(Stand::End(0)); 2],
                gap: Bound::Proved(1e-9),
            };
            piece.meets_with(&rail, budget, stop, memo, None)
        };
        let stop = Stop::new();
        let mut memo = SeamSpeeds::default();
        let mut budget = Budget::unlimited();
        let answer = read(0.0, &mut memo, &mut budget, &stop);
        assert!(matches!(answer, Ok(Met::Contacts(_))));
        let count = |memo: &SeamSpeeds| memo.walls.values().map(Boxes::len).sum::<usize>();
        let held = count(&memo);
        assert!(held > 0);
        let mut warm = Budget::new(budget.used());
        assert_eq!(read(32.0, &mut memo, &mut warm, &stop), answer);
        assert_eq!(count(&memo), held);
        assert_eq!(warm.used(), budget.used());
        let mut short = Budget::new(warm.used() - 1);
        assert_eq!(
            read(32.0, &mut memo, &mut short, &stop),
            Err(Unread::Exhausted)
        );
        stop.set();
        assert_eq!(
            read(32.0, &mut memo, &mut budget, &stop),
            Err(Unread::Stopped)
        );
    }

    /// A seam's two uses, one pcurve that is the curve and its lift.
    fn exact(pcurve: &Curve2) -> [SeamUse<'_>; 2] {
        [SeamUse {
            pcurve,
            gap: Bound::Proved(0.0),
        }; 2]
    }

    /// A wall drawn out of a line of `n` spans along `x`, as high as 9.
    fn drawn_out(n: usize) -> Surface {
        let knots = [
            vec![0.0],
            (0..=n).map(|k| k as f64).collect(),
            vec![n as f64],
        ]
        .concat();
        let points = (0..=n).map(|k| [k as f64, 0.0, 0.0]).collect();
        let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let along = Vec3::new(0.0, 0.0, 1.0);
        let of =
            scx_surface::Extrusion::new(&line.into(), over(0.0, n as f64), along, over(0.0, 9.0));
        Surface::Procedural(Arc::new(scx_surface::Procedural::new(of.unwrap()).unwrap()))
    }

    /// A seam's reading ends at the first payment refused, whichever it is, and asks for no more: not
    /// for its pcurves' comparison and not for the second one's reading.
    #[test]
    fn a_refused_payment_ends_the_reading_of_a_seam() {
        let up: Curve = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z)
            .unwrap()
            .into();
        let at = |u: f64| -> Curve2 {
            Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0))
                .unwrap()
                .into()
        };
        let pcurves = [at(0.0), at(core::f64::consts::TAU)];
        let uses = [0, 1].map(|k| SeamUse {
            pcurve: &pcurves[k],
            gap: Bound::Proved(0.0),
        });
        let read = |pay: &mut dyn FnMut(u64) -> Result<(), ()>| {
            paid(&mut |n| pay(n), |pay| {
                SeamPiece::paid(&wall(), &up, uses, over(0.0, 3.0), REACH, pay)
            })
        };
        let mut calls = 0;
        let whole = read(&mut |_| {
            calls += 1;
            Ok(())
        });
        let free = SeamPiece::new(&wall(), &up, uses, over(0.0, 3.0), REACH);
        assert!(free.line.is_some());
        assert_eq!(format!("{:?}", whole.unwrap()), format!("{free:?}"));
        assert!(calls > 4);
        for last in 0..calls {
            let mut asked = 0;
            let got = read(&mut |_| {
                asked += 1;
                if asked > last { Err(()) } else { Ok(()) }
            });
            assert!(got.is_err());
            assert_eq!(asked, last + 1);
        }
    }

    /// A drawn-out wall is as much work as the spans of its curve the box meets; with more of them than
    /// are counted for one step it is not read by a payer.
    #[test]
    fn a_dense_drawn_out_wall_is_counted_by_its_spans() {
        let up: Curve = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z)
            .unwrap()
            .into();
        let pcurve: Curve2 = Line2::new(Point2::new(1.0, 0.0), Vec2::new(0.0, 1.0))
            .unwrap()
            .into();
        let piece = |n| SeamPiece::new(&drawn_out(n), &up, exact(&pcurve), over(0.0, 3.0), REACH);
        let (w, all) = (Ivl::new(0.0, 3.0), |n: f64| Ivl::new(0.0, n));
        let few = piece(1000);
        assert!(few.wall_work(0, all(1000.0), w) >= 2000);
        assert!(few.wall_work(0, Ivl::new(0.5, 0.6), w) < 100);
        assert_eq!(piece(5000).wall_work(0, all(5000.0), w), usize::MAX);
    }

    /// The curve through heights `t` at `u` the cubic with these Bernstein values over
    /// `[a, b]`, and its pcurve `shift` periods on. `u` small: the curve stands on the plane
    /// `x = 1`, off the wall by `u^2 / 2`.
    fn rail(a: f64, b: f64, u: [f64; 4], shift: f64) -> (Curve, Curve2) {
        let knots = || KnotVector::new(3, [[a; 4], [b; 4]].concat()).unwrap();
        let t = |i: usize| a + (b - a) * [0.0, 1.0, 2.0, 3.0][i] / 3.0;
        let three = (0..4).map(|i| [1.0, u[i], t(i)]).collect();
        let two = (0..4)
            .map(|i| [u[i] + shift * std::f64::consts::TAU, t(i)])
            .collect();
        (
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), three, None).unwrap())),
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
        )
    }

    /// [`rail`] of a fit: the curve stands [`OFF`] beside its pcurve in `u`, all along.
    fn fit(a: f64, b: f64, u: [f64; 4]) -> (Curve, Curve2) {
        (rail(a, b, u.map(|u| u + OFF), 0.0).0, rail(a, b, u, 0.0).1)
    }

    /// How far a [`fit`] is off: just inside the gap of 1e-6 it is read with.
    const OFF: f64 = 9e-7;

    /// The Bernstein values over `[a, b]` of the cubic `f`.
    fn bernstein(f: impl Fn(f64) -> f64, a: f64, b: f64) -> [f64; 4] {
        let at = |x: f64| f(a + (b - a) * x);
        let (p, q, r, s) = (at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0));
        [
            p,
            (-5.0 * p + 18.0 * q - 9.0 * r + 2.0 * s) / 6.0,
            (2.0 * p - 9.0 * q + 18.0 * r - 5.0 * s) / 6.0,
            s,
        ]
    }

    fn read(
        piece: &SeamPiece,
        (curve, pcurve): &(Curve, Curve2),
        (a, b): (f64, f64),
        gap: f64,
        held: [Option<Stand>; 2],
    ) -> Result<Met, Unread> {
        let rail = OnWall {
            curve,
            pcurve,
            over: over(a, b),
            gap: Bound::Proved(gap),
            held,
        };
        piece.meets(&rail, &mut Budget::new(100_000), &Stop::new())
    }

    /// What a proved reading found, nothing for a miss.
    fn proved(met: Result<Met, Unread>) -> Contacts {
        match met.unwrap() {
            Met::Miss => Contacts::NONE,
            Met::Contacts(c) => c,
            Met::Undecided(u) => panic!("{u:?}"),
        }
    }

    fn is_undecided(met: &Result<Met, Unread>) -> bool {
        matches!(met, Ok(Met::Undecided(_)))
    }

    /// A curve across a seam that stands 5e-6 off its pcurves, `u` from 4e-6 to 6e-6: the pcurve
    /// never comes to `u = 0`, and the curve crosses the seam at height 0.
    fn beside_a_loose_seam(uses: [(f64, f64); 2]) -> Result<Met, Unread> {
        let v =
            |u: f64| Curve2::Line(Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        let pcurves = uses.map(|(u, _)| v(u));
        let [(_, one), (_, two)] = uses;
        let piece = SeamPiece::new(
            &wall(),
            &Line::new(Point3::new(1.0, 5e-6, 0.0), Vec3::Z)
                .unwrap()
                .into(),
            [
                SeamUse {
                    pcurve: &pcurves[0],
                    gap: Bound::Proved(one),
                },
                SeamUse {
                    pcurve: &pcurves[1],
                    gap: Bound::Proved(two),
                },
            ],
            over(-0.5, 0.5),
            REACH,
        );
        let u = |t: f64| 5e-6 + 1e-6 * t;
        let r = rail(-1.0, 1.0, bernstein(u, -1.0, 1.0), 0.0);
        read(&piece, &r, (-1.0, 1.0), 2e-11, [None; 2])
    }

    /// The seam's own gap counts, and both its uses do, in either order.
    #[test]
    fn a_seam_off_its_own_pcurve_is_never_missed() {
        use std::f64::consts::TAU;
        let (first, second) = ((0.0, 5.1e-6), (TAU + 5e-6, 2e-11));
        for uses in [
            [first, second],
            [second, first],
            [first, (TAU, 5.1e-6)],
            [first, first],
        ] {
            let met = beside_a_loose_seam(uses);
            assert!(is_undecided(&met), "{uses:?} {met:?}");
        }
        // A lift of many turns, either way: what is left of it is in doubt by more than the rounding
        // where the curve is, and keeps the offset.
        for turns in [1e8, 6e7, 1e6, 1.0] {
            for turns in [turns, -turns] {
                let far = (turns * TAU + 5e-6, 2e-7);
                for uses in [[first, far], [far, first]] {
                    let met = beside_a_loose_seam(uses);
                    assert!(is_undecided(&met), "{uses:?} {met:?}");
                }
            }
        }
        // Both so far off: whatever is said of it, no miss.
        for turns in [1e8, -1e8] {
            let far = (turns * TAU + 5e-6, 2e-7);
            let met = beside_a_loose_seam([far, far]);
            assert!(!matches!(met, Ok(Met::Miss)), "{far:?}");
        }
        // Both where the seam is: the crossing.
        let there = (5e-6, 2e-11);
        for uses in [[there, second], [second, there]] {
            let met = proved(beside_a_loose_seam(uses));
            let [e] = met.events.as_slice() else {
                panic!("{met:?}")
            };
            assert!(
                e.t.abs() < 1e-4 && matches!(e.turn, Turn::Cross { .. }),
                "{e:?}"
            );
        }
    }

    /// A use with no recorded bound may stand off its edge by the zone: one just within it hides no
    /// crossing.
    #[test]
    fn a_use_with_no_record_counts_the_zone() {
        const ZONE: f64 = 1e-5;
        let pcurve = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        let geom = UseGeom::Pcurve {
            curve: pcurve.clone(),
            interval: over(-0.5, 0.5),
        };
        let edge_use = EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, geom);
        let gap = Bound::of(&edge_use, ZONE);
        assert_eq!(gap, Bound::Proved(ZONE));
        let off = 0.99 * ZONE;
        let piece = SeamPiece::new(
            &wall(),
            &Line::new(Point3::new(1.0, off, 0.0), Vec3::Z)
                .unwrap()
                .into(),
            [SeamUse {
                pcurve: &pcurve,
                gap,
            }; 2],
            over(-0.5, 0.5),
            REACH,
        );
        // It crosses the seam at height 0, and its pcurve never comes nearer than 0.89 of the zone.
        let u = |t: f64| off + 1e-6 * t;
        let r = rail(-1.0, 1.0, bernstein(u, -1.0, 1.0), 0.0);
        let met = read(&piece, &r, (-1.0, 1.0), 1e-10, [None; 2]);
        assert!(is_undecided(&met), "{met:?}");
        // Clear of the zone, a miss.
        let r = rail(-1.0, 1.0, [3e-5; 4], 0.0);
        let met = read(&piece, &r, (-1.0, 1.0), 1e-9, [None; 2]).unwrap();
        assert_eq!(met, Met::Miss);
    }

    /// Past the piece's end, a curve about the end at just over the distance that clears it: the boxes
    /// run out before they tell the two apart, which is undecided. Farther off it is a miss.
    #[test]
    fn boxes_that_run_out_prove_no_miss() {
        let (gap, off) = (5e-5, 4e-5);
        let far = REACH + gap;
        let met = |radius: f64| {
            let u = bernstein(|t| radius * scx_num::fmath::sin(t), -0.5, 0.5);
            let w = bernstein(|t| 1.0 + radius * scx_num::fmath::cos(t), -0.5, 0.5);
            let knots = || KnotVector::new(3, [[-0.5; 4], [0.5; 4]].concat()).unwrap();
            let three = (0..4).map(|i| [1.0, u[i], w[i]]).collect();
            let two = (0..4).map(|i| [u[i] + off, w[i]]).collect();
            let r = (
                Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), three, None).unwrap())),
                Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
            );
            read(&seam(-1.0, 1.0), &r, (-0.5, 0.5), gap, [None; 2])
        };
        let near = met(1.0002 * far);
        assert!(is_undecided(&near), "{near:?}");
        assert_eq!(met(2.0 * far).unwrap(), Met::Miss);
    }

    /// Two uses that are no one line, or whose ends stand apart by more than the reach, prove nothing
    /// of a curve near them; one clear in space misses them.
    #[test]
    fn uses_that_disagree_prove_nothing() {
        use std::f64::consts::TAU;
        let line = |u: f64, v: f64| {
            Curve2::Line(Line2::new(Point2::new(u, v), Vec2::new(0.0, 1.0)).unwrap())
        };
        let one = line(0.0, 0.0);
        let flipped =
            Curve2::Line(Line2::new(Point2::new(TAU, 0.0), Vec2::new(0.0, -1.0)).unwrap());
        for two in [
            line(TAU + 1e-3, 0.0),
            line(TAU, 1e-3),
            line(TAU + 0.5, 0.0),
            flipped,
        ] {
            let gap = Bound::Proved(0.0);
            let piece = SeamPiece::new(
                &wall(),
                &Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z)
                    .unwrap()
                    .into(),
                [SeamUse { pcurve: &one, gap }, SeamUse { pcurve: &two, gap }],
                over(-1.0, 1.0),
                REACH,
            );
            let r = rail(-0.5, 0.5, bernstein(|t| 0.1 * t, -0.5, 0.5), 0.0);
            assert!(
                is_undecided(&read(&piece, &r, (-0.5, 0.5), 0.0, [None; 2])),
                "{two:?}"
            );
            let r = rail(-0.5, 0.5, [0.2; 4], 0.0);
            let met = read(&piece, &r, (-0.5, 0.5), 0.0, [None; 2]).unwrap();
            assert_eq!(met, Met::Miss, "{two:?}");
        }
    }

    /// The seam's gap is a bound that need not be proved: it is then measured, and one looser than the
    /// seam is does not hide a crossing or a touch.
    #[test]
    fn a_seam_s_loose_or_sampled_gap_is_measured() {
        let pc = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        for gap in [Bound::Proved(1e-5), Bound::Sampled(0.0), Bound::Unknown] {
            let piece = SeamPiece::new(
                &wall(),
                &Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z)
                    .unwrap()
                    .into(),
                [SeamUse { pcurve: &pc, gap }; 2],
                over(-1.0, 1.0),
                REACH,
            );
            for (f, cross) in [
                (Box::new(|t: f64| 0.1 * t) as Box<dyn Fn(f64) -> f64>, true),
                (Box::new(|t: f64| 0.1 * t * t), false),
            ] {
                let r = rail(-0.5, 0.5, bernstein(f, -0.5, 0.5), 0.0);
                let met = proved(read(&piece, &r, (-0.5, 0.5), 0.0, [None; 2]));
                let [e] = met.events.as_slice() else {
                    panic!("{gap:?} {met:?}")
                };
                assert_eq!(matches!(e.turn, Turn::Cross { .. }), cross, "{gap:?}");
            }
        }
    }

    /// A curve with these heights and `u`s for its poles, straight between them, whose pcurve is its
    /// `u` and height.
    fn bent(poles: &[(f64, f64)]) -> (Curve, Curve2) {
        let ts: Vec<f64> = poles.iter().map(|p| p.0).collect();
        let knots = [&ts[..1], &ts, &ts[ts.len() - 1..]].concat();
        let knots = || KnotVector::new(1, knots.clone()).unwrap();
        let three = poles.iter().map(|&(t, u)| [1.0, u, t]).collect();
        let two = poles.iter().map(|&(t, u)| [u, t]).collect();
        (
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), three, None).unwrap())),
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
        )
    }

    /// A stored curve once round the wall has no angle over a box that holds the axis: it is
    /// cut until it has, and crosses the seam once wherever it starts, or stands on it.
    #[test]
    fn a_stored_curve_round_the_axis_is_read() {
        use std::f64::consts::TAU;
        let radius = Length::from_mm(1.0);
        let kind = scx_curve::ChartKind::Cylinder { radius };
        let chart = scx_curve::Chart::new(Frame::WORLD, Sense::Forward, kind).unwrap();
        for from in [0.0, 0.3, 2.0, 4.0] {
            let frame = Frame::new(
                Point3::ORIGIN,
                Vec3::Z,
                Vec3::new(scx_num::fmath::cos(from), scx_num::fmath::sin(from), 0.0),
            )
            .unwrap();
            let c: Curve = scx_curve::Circle::new(frame, radius, Sense::Forward)
                .unwrap()
                .into();
            let ends = [Point2::new(from, 0.0), Point2::new(from + TAU, 0.0)];
            let pc = scx_curve::OnChart::new(c.clone(), chart, over(0.0, TAU), ends).unwrap();
            let rail = (c, Curve2::OnChart(Arc::new(pc)));
            let met = proved(read(&seam(-1.0, 1.0), &rail, (0.0, TAU), 0.0, [None; 2]));
            assert_eq!(met.events.len(), usize::from(from > 0.0), "{from}: {met:?}");
            assert_eq!(
                met.ends.map(|e| e.is_some()),
                [from == 0.0; 2],
                "{from}: {met:?}"
            );
        }
    }

    /// A miss, a touch and two crossings a unit apart, all within the reach of the seam all the
    /// way between, are told apart, wherever the curve is split, in any period.
    #[test]
    fn shallow_curves_are_told_apart_by_their_roots() {
        let turns = |events: &[Event]| -> Vec<(f64, Turn)> {
            events.iter().map(|e| (e.t, e.turn)).collect()
        };
        for shift in [0.0, 1.0, -3.0] {
            for (c, roots) in [(0.25, 0), (0.0, 1), (-0.25, 2)] {
                let f = |t: f64| REACH * (t * t + c);
                let (a, b) = (-2.0, 1.9);
                let r = rail(a, b, bernstein(f, a, b), shift);
                let met = proved(read(&seam(-9.0, 9.0), &r, (a, b), 0.0, [None; 2]));
                assert_eq!(met.events.len(), roots, "{c} {shift}: {met:?}");
                assert_eq!((met.ends, met.along.len()), ([None; 2], 0), "{met:?}");
                match turns(&met.events).as_slice() {
                    [] => assert_eq!(met, Contacts::NONE),
                    [(t, turn)] => {
                        assert!(t.abs() < 1e-3, "{t}");
                        // Up in `u` is ahead, up the seam.
                        assert_eq!(*turn, Turn::Touch { side: 1.0 });
                    }
                    [(t, x), (s, y)] => {
                        assert!((t + 0.5).abs() < 1e-7 && (s - 0.5).abs() < 1e-7, "{t} {s}");
                        assert_eq!(*x, Turn::Cross { ahead: false });
                        assert_eq!(*y, Turn::Cross { ahead: true });
                    }
                    more => panic!("{more:?}"),
                }
            }
            // Split at 0 the two crossings are one on each half.
            let f = |t: f64| REACH * (t * t - 0.25);
            for (a, b, at) in [(-2.0, 0.0, -0.5), (0.0, 1.9, 0.5)] {
                let r = rail(a, b, bernstein(f, a, b), shift);
                let met = proved(read(&seam(-9.0, 9.0), &r, (a, b), 0.0, [None; 2]));
                let [e] = met.events.as_slice() else {
                    panic!("{met:?}")
                };
                assert!((e.t - at).abs() < 1e-7, "{e:?}");
                assert_eq!(e.turn, Turn::Cross { ahead: at > 0.0 });
                // The end at 0 is a quarter of the reach off, on one side from either half: the
                // loop passes by there.
                let end = met.ends[usize::from(at < 0.0)];
                assert!(end.is_some_and(|e| !e.on && e.side < 0.0), "{met:?}");
            }
        }
    }

    /// A long curve half the reach off the seam does not run along it; one on it does, over the part
    /// it shares with the piece only.
    #[test]
    fn a_curve_beside_the_seam_is_not_along_it() {
        let r = rail(-2.0, 2.0, [0.5 * REACH; 4], 0.0);
        let met = proved(read(&seam(-9.0, 9.0), &r, (-2.0, 2.0), 0.0, [None; 2]));
        assert!(met.events.is_empty() && met.along.is_empty(), "{met:?}");
        let r = rail(-2.0, 2.0, [0.0; 4], 0.0);
        for (a, b, shared) in [
            (-9.0, 9.0, (-2.0, 2.0)),
            (1.0, 9.0, (1.0, 2.0)),
            (-9.0, 1.5, (-2.0, 1.5)),
            (0.4, 0.6, (0.4, 0.6)),
        ] {
            for gap in [0.0, 1e-6] {
                let met = proved(read(&seam(a, b), &r, (-2.0, 2.0), gap, [None; 2]));
                let [along] = met.along.as_slice() else {
                    panic!("{a} {b}: {met:?}")
                };
                let off = (along.min() - shared.0)
                    .abs()
                    .max((along.max() - shared.1).abs());
                assert!(off < 1e-12, "{a} {b}: {along:?}");
                assert!(met.events.is_empty(), "{met:?}");
            }
        }
        // On from the seam's end, along its line: no part shared, and no side.
        let met = proved(read(&seam(2.0, 9.0), &r, (-2.0, 2.0), 0.0, [None; 2]));
        assert!(met.events.is_empty() && met.along.is_empty(), "{met:?}");
        let on = EndOn {
            stand: Stand::End(0),
            side: 0.0,
            on: true,
        };
        assert_eq!(met.ends, [None, Some(on)]);
    }

    /// The heights the curve `u = f(t)` over `[-h, h]` meets the seam from `a` up to `b` at, and how, read
    /// up the seam and down it, off one side and off the other, with the pcurve the curve and within a
    /// gap: the same each time, turned about with the curve. `None` where it runs along the seam.
    fn grazed(f: impl Fn(f64) -> f64, h: f64, (a, b): (f64, f64)) -> Option<Vec<(f64, Turn)>> {
        let mut out: Option<Option<Vec<(f64, Turn)>>> = None;
        for (up, off) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
            let r = rail(-h, h, bernstein(|t| off * f(up * t), -h, h), 0.0);
            let ends = if up > 0.0 { (a, b) } else { (-b, -a) };
            for gap in [0.0, 1e-7] {
                let met = proved(read(&seam(ends.0, ends.1), &r, (-h, h), gap, [None; 2]));
                let mut events: Vec<(f64, Turn)> = met
                    .events
                    .iter()
                    .map(|e| {
                        let turn = match e.turn {
                            Turn::Cross { ahead } => Turn::Cross {
                                ahead: ahead == (up * off > 0.0),
                            },
                            Turn::Touch { side } => Turn::Touch { side: side * off },
                        };
                        (up * e.t, turn)
                    })
                    .collect();
                events.sort_by(|p, q| p.0.total_cmp(&q.0));
                let got = met.along.is_empty().then_some(events);
                let first = out.get_or_insert_with(|| got.clone());
                let same = match (&*first, &got) {
                    (None, None) => true,
                    (Some(p), Some(q)) => {
                        p.len() == q.len()
                            && p.iter()
                                .zip(q)
                                .all(|(p, q)| p.1 == q.1 && (p.0 - q.0).abs() <= REACH)
                    }
                    _ => false,
                };
                assert!(same, "{up} {off} {gap}: {met:?}, first {first:?}");
            }
        }
        out.unwrap()
    }

    /// A curve that lies on the seam's line for a few zones and goes off it both ways meets it once: a
    /// touch where both ways are one side, else a crossing. For far longer, or by the seam's end, it runs
    /// along it.
    #[test]
    fn a_few_zones_on_the_line_are_one_meeting() {
        let whole = (-9.0, 9.0);
        // An arc of radius `r` lies on it for `2 sqrt(2 r FLAT REACH)`: 2.5 zones for 8.
        for r in [8.0, 50.0, 1000.0, 3000.0] {
            let got = grazed(|t| 0.5 * t * t / r, 0.5, whole);
            let Some([(at, Turn::Touch { side: 1.0 })]) = got.as_deref() else {
                panic!("{r}: {got:?}")
            };
            assert!(at.abs() <= REACH, "{r}: {at}");
        }
        for (k, h) in [(100.0, 0.05), (1.0, 0.3)] {
            let got = grazed(|t| k * t * t * t, h, whole);
            let Some([(at, Turn::Cross { ahead: true })]) = got.as_deref() else {
                panic!("{k}: {got:?}")
            };
            assert!(at.abs() <= REACH, "{k}: {at}");
        }
        // 140 zones on it, and 6 with the seam's end in them.
        assert_eq!(grazed(|t| 0.03 * t * t * t, 1.0, whole), None);
        let r = rail(-0.5, 0.5, bernstein(|t| t * t / 100.0, -0.5, 0.5), 0.0);
        let met = proved(read(&seam(0.0, 9.0), &r, (-0.5, 0.5), 1e-7, [None; 2]));
        assert_eq!((met.events.len(), met.along.len()), (0, 1), "{met:?}");
    }

    /// A curve that comes to the seam's line, lies on it for more than a zone, leaves it by a hair and
    /// crosses it within a few zones: one crossing, wherever the hair splits the stretch, not a run and a
    /// crossing.
    #[test]
    fn a_stretch_on_the_line_and_a_crossing_beside_it_are_one_meeting() {
        let e = 6.0 * REACH;
        for i in 0..80 {
            // How far it leaves the line, in what counts as on it.
            let hair = 0.9 + 0.01 * f64::from(i);
            let k = hair * FLAT * REACH * 6.75 / (e * e * e);
            let f = |t: f64| k * t * t * (t - e);
            let got = grazed(f, 0.01, (-9.0, 9.0));
            let Some([(at, Turn::Cross { ahead: true })]) = got.as_deref() else {
                panic!("{hair}: {got:?}")
            };
            assert!((-REACH..=e + REACH).contains(at), "{hair}: {at}");
        }
    }

    /// Three crossings 100 zones apart, so flat that the curve lies on the line for a zone or two at each,
    /// are three meetings where the curve is known, and none is told where it is known to its gap only.
    #[test]
    fn meetings_far_apart_on_the_line_stay_apart() {
        let f = |t: f64| t * (t * t - 1e-6);
        let got = grazed(f, 0.3, (-9.0, 9.0));
        let Some([p, q, r]) = got.as_deref() else {
            panic!("{got:?}")
        };
        for ((at, turn), (want, ahead)) in
            [p, q, r]
                .into_iter()
                .zip([(-1e-3, true), (0.0, false), (1e-3, true)])
        {
            assert!((at - want).abs() <= REACH, "{got:?}");
            assert_eq!(*turn, Turn::Cross { ahead }, "{got:?}");
        }
        let r = fit(-0.3, 0.3, bernstein(f, -0.3, 0.3));
        let met = read(&seam(-9.0, 9.0), &r, (-0.3, 0.3), 1e-6, [None; 2]);
        assert!(is_undecided(&met), "{met:?}");
    }

    /// A stretch on the line is not read past its budget or a stop.
    #[test]
    fn a_stretch_on_the_line_is_paid_for() {
        let r = rail(-1.0, 1.0, bernstein(|t| t * t / 100.0, -1.0, 1.0), 0.0);
        let rail = OnWall {
            curve: &r.0,
            pcurve: &r.1,
            over: over(-1.0, 1.0),
            gap: Bound::Proved(0.0),
            held: [None; 2],
        };
        let piece = seam(-9.0, 9.0);
        let mut all = Budget::new(100_000);
        let want = piece.meets(&rail, &mut all, &Stop::new()).unwrap();
        let used = all.used();
        let got = piece.meets(&rail, &mut Budget::new(used), &Stop::new());
        assert_eq!(got, Ok(want));
        let short = piece.meets(&rail, &mut Budget::new(used - 1), &Stop::new());
        assert_eq!(short, Err(Unread::Exhausted));
        let stop = Stop::new();
        stop.set();
        let stopped = piece.meets(&rail, &mut Budget::new(used), &stop);
        assert_eq!(stopped, Err(Unread::Stopped));
    }

    /// The rail of degree one through `pts`, off the seam and up it in zones, a knot step for each: the pcurve
    /// unweighted, the curve with weights of 2 all along where `weighted`. The curve is on the wall to the
    /// second order in how far it is off the seam.
    fn poly(pts: &[(f64, f64)], weighted: bool) -> (Curve, Curve2) {
        let n = pts.len() - 1;
        let knots = [
            vec![0.0],
            (0..=n).map(|k| k as f64).collect(),
            vec![n as f64],
        ]
        .concat();
        let knots = || KnotVector::new(1, knots.clone()).unwrap();
        let three = pts.iter().map(|p| [1.0, p.0 * REACH, p.1 * REACH]);
        // How fast the unit cylinder's `u` runs at 0.
        let speed = 2.0 * std::f64::consts::SQRT_2 / std::f64::consts::PI;
        let two = pts
            .iter()
            .map(|p| [p.0 * REACH / speed, p.1 * REACH])
            .collect();
        let weights = weighted.then(|| vec![2.0; pts.len()]);
        (
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots(), three.collect(), weights).unwrap(),
            )),
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
        )
    }

    /// What `pts` ([`poly`]) meets the seam at, each with its height in zones, in the order of the points:
    /// `None` where it is not all told, as where it runs along the seam. The same read from the other end,
    /// with and without weights, off the other side: only the order and the sense change.
    fn told(piece: &SeamPiece, pts: &[(f64, f64)]) -> Option<Vec<(f64, Turn)>> {
        let mut out: Vec<Option<Vec<(f64, Turn)>>> = Vec::new();
        for (back, off, weighted) in [
            (false, 1.0, true),
            (true, 1.0, true),
            (false, -1.0, true),
            (true, -1.0, true),
            (false, 1.0, false),
            (true, 1.0, false),
        ] {
            let mut pts: Vec<_> = pts.iter().map(|p| (off * p.0, p.1)).collect();
            if back {
                pts.reverse();
            }
            let r = poly(&pts, weighted);
            let met = read(piece, &r, (0.0, pts.len() as f64 - 1.0), 1e-9, [None; 2]);
            let events = match met.unwrap() {
                Met::Contacts(c) if c.along.is_empty() => Some(c.events),
                _ => None,
            };
            out.push(events.map(|events| {
                let mut events: Vec<_> = events
                    .iter()
                    .map(|e| {
                        let turn = match e.turn {
                            Turn::Cross { ahead } => Turn::Cross {
                                ahead: ahead == (back == (off < 0.0)),
                            },
                            Turn::Touch { side } => Turn::Touch { side: side * off },
                        };
                        (r.0.point(e.t).z / REACH, turn)
                    })
                    .collect();
                if back {
                    events.reverse();
                }
                events
            }));
        }
        let first = out[0].clone();
        for got in &out {
            let same = match (&first, got) {
                (None, None) => true,
                (Some(p), Some(q)) => {
                    p.len() == q.len()
                        && p.iter()
                            .zip(q)
                            .all(|(p, q)| p.1 == q.1 && (p.0 - q.0).abs() < 0.1)
                }
                _ => false,
            };
            assert!(same, "{pts:?}: {out:?}");
        }
        first
    }

    /// Whether `got` is these events, to a tenth of a zone.
    fn are(got: Option<&[(f64, Turn)]>, want: &[(f64, Turn)]) -> bool {
        got.is_some_and(|got| {
            got.len() == want.len()
                && got
                    .iter()
                    .zip(want)
                    .all(|(p, q)| p.1 == q.1 && (p.0 - q.0).abs() < 0.1)
        })
    }

    /// A curve that lies on the line for 20 zones, comes off it by `d` and crosses 46 zones up. Off by less than
    /// a zone all of it is one crossing, where it changes sides; off by more it is a touch and a crossing;
    /// and by just a zone, that is not told. Read from either end, and with a point more on the line,
    /// it is the same.
    #[test]
    fn a_rail_is_read_the_same_from_either_end() {
        let piece = seam(-9.0, 9.0);
        let e = 0.2 * FLAT;
        let (touch, cross) = (
            (10.0, Turn::Touch { side: 1.0 }),
            (46.0, Turn::Cross { ahead: false }),
        );
        for on in [
            vec![(e, 0.0), (0.0, 10.0), (e, 20.0)],
            vec![(e, 0.0), (0.0, 3.0), (e, 20.0)],
            vec![(0.0, 0.0), (0.0, 20.0)],
            vec![(0.0, 0.0), (0.0, 18.0), (0.0, 20.0)],
            vec![(0.0, 0.0), (0.0, 0.5), (0.0, 20.0)],
        ] {
            for (d, want) in [
                (0.2, Some(vec![cross])),
                (0.99, Some(vec![cross])),
                (1.0, None),
                (1.01, Some(vec![touch, cross])),
                (1.5, Some(vec![touch, cross])),
                (30.0, Some(vec![touch, cross])),
            ] {
                let pts = [
                    vec![(2.0, -3.0)],
                    on.clone(),
                    vec![(d, 24.0), (0.0, 46.0), (-2.0, 50.0)],
                ]
                .concat();
                let got = told(&piece, &pts);
                match want {
                    Some(want) => assert!(are(got.as_deref(), &want), "{on:?} {d}: {got:?}"),
                    None => assert_eq!(got, None, "{on:?} {d}"),
                }
            }
        }
    }

    /// The zones are the document's, not the edge's accuracy: 63 of them on the line are one meeting and 65
    /// are not, and a dip of a zone and a half is none, on a seam as loose as four zones too.
    #[test]
    fn the_few_zones_are_the_documents() {
        for loose in [1.0, 4.0] {
            let mut piece = seam(-9.0, 9.0);
            piece.reach = loose * REACH;
            assert_eq!(piece.zone.to_bits(), REACH.to_bits());
            for after in [3.0, -3.0] {
                let run = |l: f64| [(3.0, -3.0), (0.0, 0.0), (0.0, l), (after, l + 3.0)];
                let turn = if after > 0.0 {
                    Turn::Touch { side: 1.0 }
                } else {
                    Turn::Cross { ahead: false }
                };
                let got = told(&piece, &run(63.0));
                assert!(are(got.as_deref(), &[(31.5, turn)]), "{loose}: {got:?}");
                assert_eq!(told(&piece, &run(65.0)), None, "{loose}");
            }
            let dip = |d: f64| [(3.0, -9.0), (0.0, 0.0), (0.0, 9.0), (d, 20.0), (3.0, 40.0)];
            let got = told(&piece, &dip(0.9));
            let touch = Turn::Touch { side: 1.0 };
            assert!(are(got.as_deref(), &[(4.5, touch)]), "{loose}: {got:?}");
        }
        // Two crossings with a dip of a zone and a half between them, on a seam of two zones: no touch.
        let mut piece = seam(-9.0, 9.0);
        piece.reach = 2.0 * REACH;
        let pts = [
            (3.0, -9.0),
            (0.0, 0.0),
            (0.0, 5.0),
            (-1.5, 8.0),
            (0.0, 11.0),
            (0.0, 16.0),
            (3.0, 25.0),
        ];
        let got = told(&piece, &pts);
        let cross = |at: f64, ahead: bool| (at, Turn::Cross { ahead });
        let want = [cross(2.5, false), cross(13.5, true)];
        assert!(are(got.as_deref(), &want), "{got:?}");
    }

    /// The rail with weights through `pts` ([`poly`]), known to `gap`, read against `piece`: what it meets, its
    /// work and its looks. The same comes of just that grant; less is spent, and a stop at any of the
    /// looks comes out as itself.
    fn read_and_paid(piece: &SeamPiece, pts: &[(f64, f64)], gap: f64) -> (Met, f64, looks::Looks) {
        let (curve, pcurve) = poly(pts, true);
        let r = OnWall {
            curve: &curve,
            pcurve: &pcurve,
            over: over(0.0, pts.len() as f64 - 1.0),
            gap: Bound::Proved(gap),
            held: [None; 2],
        };
        let mut all = Budget::new(10_000_000);
        let want = piece.meets(&r, &mut all, &Stop::new()).unwrap();
        let used = all.used();
        for less in [1, used / 7, used / 3, used / 2, 2 * used / 3, used] {
            let got = piece.meets(&r, &mut Budget::new(used - less), &Stop::new());
            assert_eq!(got, Err(Unread::Exhausted), "{} {less}", pts.len());
        }
        let read = |stop: &Stop| piece.meets(&r, &mut Budget::new(used), stop);
        let (got, looks) = looks::watch(None, read);
        assert_eq!(got.as_ref(), Ok(&want));
        assert!(looks.all > 0 && looks.most <= 1 + PIECE as u64, "{looks:?}");
        for at in (0..looks.all).step_by(1 + looks.all as usize / 40) {
            let (got, _) = looks::watch(Some(at), read);
            assert_eq!(got, Err(Unread::Stopped), "{} {at}", pts.len());
        }
        (want, used as f64, looks)
    }

    /// A run of `n` crossings beside a stretch on the line, on a rail with weights: what it is charged
    /// grows as its length, and no box is read past what is paid.
    #[test]
    fn many_meetings_beside_a_stretch_on_the_line_are_paid_by_their_spans() {
        let piece = seam(-9.0, 9.0);
        // `every`: whether each of them has a stretch on the line of its own.
        let rail = |n: usize, every: bool| {
            let mut pts = vec![(2.0, -3.0), (0.0, 0.0), (0.0, 2.0)];
            let side = |i: usize| if i.is_multiple_of(2) { 1.5 } else { -1.5 };
            for i in 0..=n {
                if every {
                    let v = 100.0 * i as f64;
                    pts.extend([(side(i), v + 50.0), (0.0, v + 98.0), (0.0, v + 100.0)]);
                } else {
                    pts.push((side(i), 3.0 + 24.0 * i as f64 / n as f64));
                }
            }
            let top = pts.last().unwrap().1;
            pts.push((2.0, top + 3.0));
            pts
        };
        for every in [false, true] {
            let work = |n: usize| read_and_paid(&piece, &rail(n, every), 1e-9).1;
            let (small, large) = (work(128), work(512));
            assert!(large < 4.5 * small, "{every}: {small} {large}");
        }
    }

    /// `n` touches, each five zones long, on a rail known only to half a zone: a closer bound is measured at
    /// each. To find the least one over a stretch looks at a few of them, not at all (review 1428Y).
    #[test]
    fn the_bounds_measured_at_many_touches_are_not_all_read_for_each() {
        let piece = seam(-9.0, 9.0);
        let read = |n: usize| {
            let mut pts = vec![(2.0, -3.0)];
            for i in 0..n {
                let y = 20.0 * i as f64;
                pts.extend([(0.0, y), (0.0, y + 5.0), (2.0, y + 8.0), (2.0, y + 17.0)]);
            }
            let (met, used, looks) = read_and_paid(&piece, &pts, 5e-6);
            let Met::Contacts(met) = met else {
                panic!("{n}: {met:?}")
            };
            assert_eq!(met.events.len(), n);
            assert!(met.along.is_empty());
            let touch = Turn::Touch { side: 1.0 };
            assert!(met.events.iter().all(|e| e.turn == touch), "{n}");
            (used, looks.entries)
        };
        let (small, large) = (read(128), read(512));
        let told = format!("{small:?} {large:?}");
        assert!(small.1[0] > 0, "{told}");
        assert!(large.0 < 4.5 * small.0, "{told}");
        // Four times as many, each found in the square of one more bit or two: all read would be 16.
        assert!((large.1[0] as f64) < 7.0 * small.1[0] as f64, "{told}");
        assert!(large.1[1] <= 100, "{told}");
    }

    /// A fit that swings about the seam inside its own gap: where it crosses is not known, along
    /// a stretch far longer than the reach. The same curve known exactly crosses three times.
    #[test]
    fn a_fit_that_swings_inside_its_gap_is_not_decided() {
        let (a, b) = (-1.0, 1.0);
        let f = |t: f64| 1e-6 * (t * t * t - 0.25 * t);
        let r = rail(a, b, bernstein(f, a, b), 0.0);
        let piece = seam(-9.0, 9.0);
        let met = proved(read(&piece, &r, (a, b), 0.0, [None; 2]));
        assert_eq!(met.events.len(), 3, "{met:?}");
        // The gap given is loose, and the curve is measured where it matters.
        let met = proved(read(&piece, &r, (a, b), 1e-6, [None; 2]));
        assert_eq!(met.events.len(), 3, "{met:?}");
        let r = fit(a, b, bernstein(f, a, b));
        let got = read(&piece, &r, (a, b), 1e-6, [None; 2]);
        assert!(is_undecided(&got), "{got:?}");
    }

    /// Arcs round the wall across the seam, recorded farther off their pcurves than the reach and
    /// standing on them. Each is measured closer at the seam, and what is left beside that is read
    /// over far longer stretches, in wider bands: one crossing and no touch, whatever the arc's ends.
    #[test]
    fn a_loose_arc_crosses_the_seam_and_touches_it_nowhere() {
        let circle =
            scx_curve::Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let curve = Curve::from(circle);
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let arc = (curve, Curve2::Line(line));
        for i in 1..30_i32 {
            for j in 1..30_i32 {
                let (a, b) = (-0.1 * f64::from(i), 0.1 * f64::from(j));
                let met = proved(read(&seam(-9.0, 9.0), &arc, (a, b), 2e-5, [None; 2]));
                let turns: Vec<Turn> = met.events.iter().map(|e| e.turn).collect();
                assert_eq!(turns, [Turn::Cross { ahead: true }], "{a}, {b}: {met:?}");
            }
        }
    }

    /// An end known to stand on the seam takes only what it reaches without going farther off than it
    /// is recorded; a hit past that is an event of its own.
    #[test]
    fn a_held_end_keeps_a_distant_crossing() {
        let (a, b) = (0.0, 2.0);
        let held = [Some(Stand::Inside(0.0)), None];
        // 2e-6 off at the end, across the reach on: the end's own.
        let f = |t: f64| 0.5 * t - 2e-6;
        let r = rail(a, b, bernstein(f, a, b), 0.0);
        let met = proved(read(&seam(-9.0, 9.0), &r, (a, b), 0.0, held));
        assert!(met.events.is_empty(), "{met:?}");
        assert!(met.ends[0].is_some_and(|e| e.side > 0.0), "{met:?}");
        // As far off, across at 0.002, 200 reaches on: the end's record, or a crossing. An end held
        // by nothing is off the seam, and the crossing is one.
        let f = |t: f64| 1e-3 * t - 2e-6;
        let r = rail(a, b, bernstein(f, a, b), 0.0);
        let got = read(&seam(-9.0, 9.0), &r, (a, b), 0.0, held);
        assert!(is_undecided(&got), "{got:?}");
        let met = proved(read(&seam(-9.0, 9.0), &r, (a, b), 0.0, [None; 2]));
        assert_eq!(met.events.len(), 1, "{met:?}");
        assert!(
            met.ends[0].is_some_and(|e| !e.on && e.side < 0.0),
            "{met:?}"
        );
        // From the end up to 1e-3 off, and back across at 1.
        let f = |t: f64| 4e-3 * t * (1.0 - t);
        let r = rail(a, b, bernstein(f, a, b), 0.0);
        let met = proved(read(&seam(-9.0, 9.0), &r, (a, b), 0.0, held));
        assert!(met.ends[0].is_some_and(|e| e.side > 0.0), "{met:?}");
        let [e] = met.events.as_slice() else {
            panic!("{met:?}")
        };
        assert!((e.t - 1.0).abs() < 1e-9, "{e:?}");
        assert_eq!(e.turn, Turn::Cross { ahead: false });
    }

    /// A curve across the seam cut in two there, each half's end recorded a little off it, on either
    /// side: the halves come and go on opposite sides, and neither crosses it again.
    #[test]
    fn a_vertex_on_the_seam_is_crossed_whatever_its_ends_say() {
        for (p, q) in [
            (1e-9, 1e-9),
            (1e-9, -1e-9),
            (-1e-9, 1e-9),
            (-1e-9, -1e-9),
            (0.0, 0.0),
        ] {
            let sides = [(-2.0, 0.0, p), (0.0, 2.0, q)].map(|(a, b, off)| {
                let r = rail(a, b, bernstein(|t| 0.1 * t + off, a, b), 0.0);
                let met = proved(read(&seam(-9.0, 9.0), &r, (a, b), 0.0, [None; 2]));
                assert!(met.events.is_empty(), "{p} {q}: {met:?}");
                met.ends[usize::from(b == 0.0)].unwrap().side
            });
            assert_eq!(sides, [-1.0, 1.0], "{p} {q}");
        }
    }

    /// Two pieces of one seam give a crossing at their joint the same turn, at the end each has
    /// there; one elsewhere is the piece's that holds it, and past the seam's end it is none.
    #[test]
    fn a_crossing_at_a_joint_is_both_pieces() {
        let below = seam(-9.0, 0.5);
        let above = seam(0.5, 3.0);
        for (at, stands) in [
            (0.5, [Some(Stand::End(1)), Some(Stand::End(0))]),
            (1.0, [None, Some(Stand::Inside(1.0))]),
            (0.0, [Some(Stand::Inside(0.0)), None]),
            (4.0, [None, None]),
        ] {
            let r = rail(-2.0, 5.0, bernstein(|t| 0.01 * (t - at), -2.0, 5.0), 0.0);
            for (piece, stand) in [&below, &above].into_iter().zip(stands) {
                let met = proved(read(piece, &r, (-2.0, 5.0), 0.0, [None; 2]));
                let got = met.events.first().map(|e| e.stand);
                match (got, stand) {
                    (Some(Stand::Inside(x)), Some(Stand::Inside(y))) => {
                        assert!((x - y).abs() < 1e-9, "{x} {y}");
                    }
                    (got, stand) => assert_eq!(got, stand, "{at}"),
                }
                assert!(met.events.len() <= 1, "{met:?}");
            }
        }
    }

    /// Near a sphere's pole every meridian is close: a circle round the pole, a few times the reach
    /// from it, still meets the seam once, and its half on the other side of the pole not at all.
    #[test]
    fn a_small_circle_about_the_pole_meets_the_seam_once() {
        let ball: Surface = Sphere::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
            .unwrap()
            .into();
        let res = scx_num::units::Resolution::DEFAULT;
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let meridian: Curve = scx_curve::Circle::new(frame, Length::from_mm(10.0), Sense::Forward)
            .unwrap()
            .into();
        let half = over(0.0, 0.5 * std::f64::consts::PI);
        let pc = scx_surface::pcurve_of(&meridian, &ball, half, res).unwrap();
        let piece = SeamPiece::new(&ball, &meridian, exact(&pc), half, REACH);
        for r in [5.0 * REACH, 0.1] {
            let z = (100.0 - r * r).sqrt();
            let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let c: Curve = scx_curve::Circle::new(f, Length::from_mm(r), Sense::Forward)
                .unwrap()
                .into();
            for (a, b, n) in [(-1.0, 1.0, 1), (2.0, 4.0, 0)] {
                let pc = scx_surface::pcurve_of(&c, &ball, over(a, b), res).unwrap();
                let on = (c.clone(), pc);
                for gap in [0.0, 1e-6] {
                    let met = proved(read(&piece, &on, (a, b), gap, [None; 2]));
                    assert_eq!(met.events.len(), n, "{r} {a}: {met:?}");
                    assert_eq!(met.ends, [None; 2], "{r} {a}");
                }
            }
        }
    }

    /// The two seams of a torus, each closed at their one corner, against circles of the wall:
    /// away from the corner a circle crosses the one seam it is square to, once, in any period,
    /// and through the corner that seam at its end.
    #[test]
    fn a_torus_s_two_seams_are_read_one_by_one() {
        use std::f64::consts::TAU;
        let (big, small) = (20.0, 6.0);
        let wall: Surface = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(big),
            Length::from_mm(small),
            Sense::Forward,
        )
        .unwrap()
        .into();
        let res = scx_num::units::Resolution::DEFAULT;
        let circle = |f: Frame, r: f64| -> Curve {
            scx_curve::Circle::new(f, Length::from_mm(r), Sense::Forward)
                .unwrap()
                .into()
        };
        // Round the tube at the turn `a`, and round the axis at the tube's turn `a`.
        let tube = |a: f64| {
            let out = Vec3::X * scx_num::fmath::cos(a) + Vec3::Y * scx_num::fmath::sin(a);
            let axis = Vec3::Y * scx_num::fmath::cos(a) - Vec3::X * scx_num::fmath::sin(a);
            circle(
                Frame::new(Point3::ORIGIN + out * big, -axis, out).unwrap(),
                small,
            )
        };
        let round = |a: f64| {
            let at = Point3::new(0.0, 0.0, small * scx_num::fmath::sin(a));
            circle(
                Frame::new(at, Vec3::Z, Vec3::X).unwrap(),
                big + small * scx_num::fmath::cos(a),
            )
        };
        let whole = over(0.0, TAU);
        let on = |c: Curve, o: Extent1d| {
            let pc = scx_surface::pcurve_of(&c, &wall, o, res).unwrap();
            (c, pc)
        };
        let piece = |c: Curve| {
            let (c, pc) = on(c, whole);
            SeamPiece::new(&wall, &c, exact(&pc), whole, REACH)
        };
        let (meridian, equator) = (piece(tube(0.0)), piece(round(0.0)));
        for (a, at_corner) in [(0.5, false), (-2.0, false), (0.0, true)] {
            for (seam, other, rail) in [
                (&equator, &meridian, tube(a)),
                (&meridian, &equator, round(a)),
            ] {
                let r = on(rail, over(-1.0, 1.0));
                let met = proved(read(seam, &r, (-1.0, 1.0), 0.0, [None; 2]));
                let [e] = met.events.as_slice() else {
                    panic!("{a}: {met:?}")
                };
                assert!(e.t.abs() < 1e-9, "{a}: {e:?}");
                assert!(matches!(e.turn, Turn::Cross { .. }), "{a}: {e:?}");
                assert_eq!(matches!(e.stand, Stand::End(_)), at_corner, "{a}: {e:?}");
                let met = proved(read(other, &r, (-1.0, 1.0), 0.0, [None; 2]));
                assert_eq!(met == Contacts::NONE, !at_corner, "{a}: {met:?}");
                assert_eq!(met.along.is_empty(), !at_corner, "{a}: {met:?}");
            }
        }
    }

    /// An offset wall that is not exactly its net has no enclosure of its partials: the crossing is
    /// read there as on any wall, and the reading owes the wall's speed.
    #[test]
    fn a_wall_with_no_enclosure_owes_its_speed() {
        use scx_surface::{Definition, Offset, Plane, Procedural};
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let net = Plane::new(at(0.5 + 0.3 * REACH))
            .to_nurbs(&Extent2d::from_bounds(-3.0, -3.0, 3.0, 3.0).unwrap())
            .unwrap();
        let offset = Offset::from_net(
            Plane::new(at(0.0)).into(),
            Length::from_mm(0.5),
            net,
            0.4 * REACH,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let wall = Surface::from(Procedural::new(Definition::Offset(offset)).unwrap());
        let line = |p: Point2, d: Vec2| -> (Curve, Curve2) {
            (
                Line::new(Point3::new(p.x, p.y, 0.5), Vec3::new(d.x, d.y, 0.0))
                    .unwrap()
                    .into(),
                Curve2::Line(Line2::new(p, d).unwrap()),
            )
        };
        let (c, pc) = line(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0));
        let piece = SeamPiece::new(&wall, &c, exact(&pc), over(-2.0, 2.0), REACH);
        let r = line(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0));
        let met = read(&piece, &r, (-1.0, 1.5), 0.0, [None; 2]).unwrap();
        let Met::Undecided(Undecided {
            unproved:
                Some(Unproved {
                    found: Found::Contacts(c),
                    owed: Some(Owed::SeamWallSpeed),
                    as_pcurve: false,
                }),
            ..
        }) = &met
        else {
            panic!("{met:?}")
        };
        let [e] = c.events.as_slice() else {
            panic!("{met:?}")
        };
        assert!(matches!(e.stand, Stand::Inside(s) if (s - 1.0).abs() < 1e-9));
    }

    /// A curve whose place along the seam is not bounded is read over the wall's whole turn there,
    /// which has an enclosure: nothing is sampled.
    #[test]
    fn a_range_with_no_bound_is_the_whole_turn() {
        let torus = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(16.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let wall = Surface::from(torus);
        let circle =
            scx_curve::Circle::new(Frame::WORLD, Length::from_mm(17.0), Sense::Forward).unwrap();
        let pc = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let piece = SeamPiece::new(&wall, &circle.into(), exact(&pc), over(0.0, 1.0), REACH);
        let sampled = OnceLock::new();
        let all = Ivl::new(f64::NEG_INFINITY, f64::INFINITY);
        for across in [0, 1] {
            let speed = piece.speed(across, Ivl::from(0.25), all, &sampled);
            assert!(speed.whole > 0.0 && speed.whole.is_finite());
        }
        assert!(sampled.get().is_none());
    }

    /// A gap that is only sampled, or not known, proves neither a crossing nor a miss: both come
    /// marked. A curve whose box is out of reach misses whatever is known of its pcurve.
    #[test]
    fn a_gap_not_proved_proves_nothing() {
        let piece = seam(-9.0, 9.0);
        for gap in [Bound::Sampled(1e-9), Bound::Unknown] {
            for (at, hits) in [(0.5, true), (-3.0, false)] {
                let (curve, pcurve) =
                    rail(-2.0, 2.0, bernstein(|t| 0.1 * (t - at), -2.0, 2.0), 0.0);
                let on = OnWall {
                    curve: &curve,
                    pcurve: &pcurve,
                    over: over(-2.0, 2.0),
                    gap,
                    held: [None; 2],
                };
                let mut budget = Budget::new(100_000);
                let met = piece.meets(&on, &mut budget, &Stop::new()).unwrap();
                if !hits {
                    // From 0.1 off the seam on: apart in space, whatever the pcurve says.
                    assert_eq!(met, Met::Miss);
                    continue;
                }
                let Met::Undecided(Undecided {
                    unproved:
                        Some(Unproved {
                            found, owed: None, ..
                        }),
                    ..
                }) = met
                else {
                    panic!("{gap:?}: {met:?}")
                };
                assert!(matches!(found, Found::Contacts(c) if c.events.len() == 1));
            }
        }
    }

    /// A face cut open along a slanted edge: a curve far from it is clear and one that goes on from
    /// its end meets it there; one across it is not decided.
    #[test]
    fn a_slanted_seam_is_clear_met_at_its_end_or_not_decided() {
        let (c, pc) = rail(-2.0, 2.0, bernstein(|t| 1e-3 * t, -2.0, 2.0), 0.0);
        let piece = SeamPiece::new(&wall(), &c, exact(&pc), over(-2.0, 2.0), REACH);
        let r = rail(-2.0, 2.0, [0.02; 4], 0.0);
        let met = proved(read(&piece, &r, (-2.0, 2.0), 0.0, [None; 2]));
        assert_eq!(met, Contacts::NONE);
        let r = rail(
            2.0,
            4.0,
            bernstein(|t| 2e-3 + 0.1 * (t - 2.0), 2.0, 4.0),
            0.0,
        );
        let got = read(&piece, &r, (2.0, 4.0), 0.0, [None; 2]);
        assert!(is_undecided(&got), "{got:?}");
        let got = read(&piece, &r, (2.0, 4.0), 0.0, [Some(Stand::End(0)), None]);
        assert!(is_undecided(&got), "{got:?}");
        let got = read(&piece, &r, (2.0, 4.0), 0.0, [None, Some(Stand::End(1))]);
        assert!(is_undecided(&got), "{got:?}");
        let held = [Some(Stand::End(1)), None];
        let met = proved(read(&piece, &r, (2.0, 4.0), 0.0, held));
        assert!(met.events.is_empty(), "{met:?}");
        assert_eq!(
            met.ends.map(|e| e.map(|e| e.stand)),
            [Some(Stand::End(1)), None]
        );
        let r = rail(-2.0, 2.0, bernstein(|t| 0.01 * (t - 1.0), -2.0, 2.0), 0.0);
        let got = read(&piece, &r, (-2.0, 2.0), 0.0, [None; 2]);
        assert!(is_undecided(&got), "{got:?}");
    }

    /// t2's crossing under a loose gap: the curve crosses the seam at 0.5 and at -0.5, a quarter of
    /// the gap off it between. Each is found by itself on the piece that holds it, however loose
    /// the gap given; no touch at 0 stands for the two.
    #[test]
    fn a_loose_gap_hides_no_crossing() {
        let (a, b) = (-2.0, 2.0);
        let u = bernstein(|t| 1e-6 * (t * t - 0.25), a, b);
        let r = rail(a, b, u, 0.0);
        for gap in [1e-6, 1e-10, 0.0] {
            for (p, q, at) in [
                (0.4, 0.6, vec![0.5]),
                (-1.0, 1.0, vec![-0.5, 0.5]),
                (-9.0, 9.0, vec![-0.5, 0.5]),
                (0.6, 0.9, vec![]),
                (-0.3, 0.3, vec![]),
            ] {
                let met = proved(read(&seam(p, q), &r, (a, b), gap, [None; 2]));
                let ts: Vec<f64> = met.events.iter().map(|e| e.t).collect();
                assert_eq!(ts.len(), at.len(), "{gap} {p} {q}: {met:?}");
                assert!(
                    ts.iter().zip(&at).all(|(t, x)| (t - x).abs() < 1e-4),
                    "{ts:?}"
                );
                for e in &met.events {
                    assert_eq!(e.turn, Turn::Cross { ahead: e.t > 0.0 }, "{met:?}");
                }
            }
        }
        // One truly so far off its pcurve: it may cross on the piece, or not.
        let r = fit(a, b, u);
        for (p, q) in [
            (0.4, 0.6),
            (-1.0, 1.0),
            (-9.0, 9.0),
            (0.5, 3.0),
            (-0.3, 0.3),
        ] {
            let got = read(&seam(p, q), &r, (a, b), 1e-6, [None; 2]);
            assert!(is_undecided(&got), "{p} {q}: {got:?}");
        }
        // Past where the band goes the piece is missed all the same.
        let got = read(&seam(1.5, 1.9), &r, (a, b), 1e-6, [None; 2]);
        assert_eq!(got, Ok(Met::Miss));
    }

    /// A curve that runs beside the seam within its gap for longer than the reach, or comes so
    /// near and not to it, may cross it: no miss.
    #[test]
    fn a_curve_within_its_gap_of_the_seam_is_no_miss() {
        let (a, b) = (-2.0, 2.0);
        for f in [
            |_: f64| 5e-7,
            |t: f64| 1e-6 * (t * t + 0.25),
            |t: f64| -1e-6 * (t * t + 0.25),
        ] {
            let r = rail(a, b, bernstein(f, a, b), 0.0);
            for gap in [1e-6, 1e-8] {
                let met = proved(read(&seam(-9.0, 9.0), &r, (a, b), gap, [None; 2]));
                assert!(met.events.is_empty() && met.along.is_empty(), "{met:?}");
            }
            let r = fit(a, b, bernstein(f, a, b));
            let got = read(&seam(-9.0, 9.0), &r, (a, b), 1e-6, [None; 2]);
            assert!(is_undecided(&got), "{got:?}");
            // At once: a thousand steps, not one for every reach of its length.
            let on = OnWall {
                curve: &r.0,
                pcurve: &r.1,
                over: over(a, b),
                gap: Bound::Proved(1e-6),
                held: [None; 2],
            };
            let mut budget = Budget::new(1000);
            let got = seam(-9.0, 9.0).meets(&on, &mut budget, &Stop::new());
            assert!(is_undecided(&got), "{got:?}");
        }
    }

    /// t2's joint: straight pieces that meet at a knot on the seam. A touch from either side, one
    /// crossing where they go on, whichever way; and a smooth curve split at its lowest place.
    #[test]
    fn a_knot_on_the_seam_is_one_place() {
        for gap in [0.0, 1e-6] {
            for (p, q) in [
                (1.0, 1.0),
                (-1.0, -1.0),
                (-1.0, 1.0),
                (1.0, -1.0),
                (1.0, -3.0),
            ] {
                let r = bent(&[(-1.0, 0.001 * p), (0.0, 0.0), (1.0, 0.001 * q)]);
                let met = proved(read(&seam(-2.0, 2.0), &r, (-1.0, 1.0), gap, [None; 2]));
                let [e] = met.events.as_slice() else {
                    panic!("{p} {q}: {met:?}")
                };
                assert!(e.t.abs() < 1e-9, "{p} {q}: {e:?}");
                let turn = if p == q {
                    Turn::Touch { side: p }
                } else {
                    Turn::Cross { ahead: q > 0.0 }
                };
                assert_eq!(e.turn, turn, "{p} {q}");
                assert_eq!(met.ends, [None; 2], "{p} {q}");
            }
            // `s t^2` in two pieces, a knot three times over at 0.
            for s in [1.0, -1.0] {
                let knots = [[-1.0; 4].as_slice(), &[0.0; 3], &[1.0; 4]].concat();
                let knots = || KnotVector::new(3, knots.clone()).unwrap();
                let u = [1.0, 1.0 / 3.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 1.0].map(|u| 0.1 * s * u);
                let t = |i: usize| -1.0 + i as f64 / 3.0;
                let three = (0..7).map(|i| [1.0, u[i], t(i)]).collect();
                let two = (0..7).map(|i| [u[i], t(i)]).collect();
                let r = (
                    Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), three, None).unwrap())),
                    Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
                );
                let met = proved(read(&seam(-2.0, 2.0), &r, (-1.0, 1.0), gap, [None; 2]));
                let [e] = met.events.as_slice() else {
                    panic!("{s}: {met:?}")
                };
                assert!(e.t.abs() < 1e-7, "{e:?}");
                assert_eq!(e.turn, Turn::Touch { side: s });
            }
        }
    }

    /// A pcurve so many turns off that the line's copies are one double, or a rounding wider than the
    /// reach, is not decided, and at once; one a thousand turns off is read.
    #[test]
    fn copies_not_told_apart_are_not_counted() {
        for (turns, read_it) in [
            (1000.0, true),
            (1e9, false),
            (9_007_199_254_740_992.0, false),
            (-9_007_199_254_740_992.0, false),
            (1e300, false),
        ] {
            let r = rail(-2.0, 2.0, bernstein(|t| 0.1 * t, -2.0, 2.0), turns);
            let on = OnWall {
                curve: &r.0,
                pcurve: &r.1,
                over: over(-2.0, 2.0),
                gap: Bound::Proved(1e-9),
                held: [None; 2],
            };
            let mut budget = Budget::new(1000);
            let got = seam(-9.0, 9.0).meets(&on, &mut budget, &Stop::new());
            if read_it {
                assert_eq!(proved(got).events.len(), 1);
            } else {
                assert!(is_undecided(&got), "{turns}: {got:?}");
            }
        }
        assert_eq!(copies(0.5, 0.7), Some((1, 0)));
        assert_eq!(copies(-1.5, 2.0), Some((-1, 2)));
        assert_eq!(copies(0.0, 5000.0), None);
        assert_eq!(copies(f64::NAN, 1.0), None);
        assert_eq!(copies(0.0, f64::INFINITY), None);
        assert_eq!(copies(9e15, 9e15), None);
    }

    /// A curve on a torus's equator, twice round and either way, shares with a piece of it each
    /// stretch it passes, cut at the piece's ends.
    #[test]
    fn a_run_along_a_closed_line_keeps_every_turn() {
        use std::f64::consts::TAU;
        let (big, small) = (20.0, 6.0);
        let wall: Surface = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(big),
            Length::from_mm(small),
            Sense::Forward,
        )
        .unwrap()
        .into();
        let equator: Curve =
            scx_curve::Circle::new(Frame::WORLD, Length::from_mm(big + small), Sense::Forward)
                .unwrap()
                .into();
        // A torus counts its turns: `u` goes up by 1 in each.
        let line = |from: f64, way: f64| {
            let end = 2.0 * TAU;
            let knots = KnotVector::new(1, vec![0.0, 0.0, end, end]).unwrap();
            let poles = vec![[from, 0.0], [from + 2.0 * way, 0.0]];
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
        };
        let piece = SeamPiece::new(
            &wall,
            &equator,
            exact(&line(0.0, 1.0)),
            over(1.0, 2.0),
            REACH,
        );
        let back: Curve = scx_curve::Circle::new(
            Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(big + small),
            Sense::Forward,
        )
        .unwrap()
        .into();
        for (r, first) in [
            ((equator.clone(), line(0.0, 1.0)), 1.0),
            ((back, line(1.0, -1.0)), TAU - 2.0),
        ] {
            for turns in [1, 2] {
                let end = TAU * f64::from(turns);
                let met = proved(read(&piece, &r, (0.0, end), 0.0, [None; 2]));
                assert_eq!(met.along.len(), turns as usize, "{met:?}");
                for (i, along) in met.along.iter().enumerate() {
                    let at = first + TAU * i as f64;
                    let off = (along.min() - at).abs().max((along.max() - at - 1.0).abs());
                    assert!(off < 1e-12, "{met:?}");
                }
            }
        }
    }

    /// A curve that runs along the seam's line and leaves it exactly at the piece's end meets it in one
    /// point whose sides are not known; along it as far as another piece's inside it is a run.
    #[test]
    fn a_run_to_the_piece_s_end_alone_is_not_decided() {
        let r = bent(&[(-1.0, 0.0), (0.0, 0.0), (1.0, 0.5)]);
        let got = read(&seam(0.0, 2.0), &r, (-1.0, 1.0), 0.0, [None; 2]);
        assert!(is_undecided(&got), "{got:?}");
        let met = proved(read(&seam(-0.5, 2.0), &r, (-1.0, 1.0), 0.0, [None; 2]));
        assert_eq!(met.along.len(), 1, "{met:?}");
        let got = read(&seam(0.5, 2.0), &r, (-1.0, 1.0), 0.0, [None; 2]);
        assert_eq!(got, Ok(Met::Miss));
    }

    /// A crossing so shallow that its gap takes it past the joint of two pieces is either's; one
    /// beside one piece's inside is that piece's, and the other is missed.
    #[test]
    fn a_shallow_crossing_beside_a_joint_is_not_given_to_one_piece() {
        let pieces = [seam(-9.0, 0.5), seam(0.5, 3.0)];
        let at = |at: f64, gap: f64| {
            let u = bernstein(|t| 0.01 * (t - at), -2.0, 5.0);
            let r = if gap < OFF {
                rail(-2.0, 5.0, u, 0.0)
            } else {
                fit(-2.0, 5.0, u)
            };
            pieces
                .each_ref()
                .map(|p| read(p, &r, (-2.0, 5.0), gap, [None; 2]))
        };
        for off in [0.0, 5e-5, -5e-5] {
            for got in at(0.5 + off, 1e-6) {
                assert!(is_undecided(&got), "{off}: {got:?}");
            }
        }
        for got in at(0.5, 1e-8) {
            assert!(matches!(proved(got).events[0].stand, Stand::End(_)));
        }
        let [below, above] = at(1.0, 1e-6);
        assert_eq!(below, Ok(Met::Miss));
        assert!(matches!(proved(above).events[0].stand, Stand::Inside(_)));
    }

    /// On a chart whose lines cross at 45 degrees a curve 1.2 gaps off the seam in `c` is 0.85 off it
    /// in space: it may cross.
    #[test]
    fn a_skew_chart_s_gap_reaches_farther_in_c() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let knots = || KnotVector::new(1, vec![-3.0, -3.0, 3.0, 3.0]).unwrap();
        let ends = [-3.0, 3.0];
        let net = ends
            .iter()
            .flat_map(|&u| ends.map(|v| [u + v, v, 0.0]))
            .collect();
        let net = Net::new(2, 2, net).unwrap();
        let wall = Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ));
        let flat = |u: f64, off: f64| {
            let k = || KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
            let three = [-1.0, 1.0].map(|t: f64| [u + off + t, t, 0.0]).to_vec();
            let two = [-1.0, 1.0].map(|t: f64| [u, t]).to_vec();
            (
                Curve::Nurbs(Arc::new(NurbsCurve::new(k(), three, None).unwrap())),
                Curve2::Nurbs(Arc::new(NurbsCurve::new(k(), two, None).unwrap())),
            )
        };
        let (c, pc) = flat(0.0, 0.0);
        let piece = SeamPiece::new(&wall, &c, exact(&pc), over(-1.0, 1.0), REACH);
        let got = read(&piece, &flat(1.2e-6, OFF), (-0.5, 0.5), 1e-6, [None; 2]);
        assert!(is_undecided(&got), "{got:?}");
        let met = proved(read(
            &piece,
            &flat(1.6e-6, OFF),
            (-0.5, 0.5),
            1e-6,
            [None; 2],
        ));
        assert!(met.events.is_empty() && met.along.is_empty(), "{met:?}");
    }

    /// A post 20 m across whose seam's gap is recorded loosely: measuring it asks no more than a point's
    /// distance is known to there, and ends well inside a small budget.
    #[test]
    fn a_large_wall_s_seam_is_measured_to_its_own_size() {
        const R: f64 = 2e4;
        let wall: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(R), Sense::Forward)
            .unwrap()
            .into();
        let pcurve = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        let gap = Bound::Proved(0.5 * REACH);
        let piece = SeamPiece::new(
            &wall,
            &Line::new(Point3::new(R, 0.0, 0.0), Vec3::Z).unwrap().into(),
            [SeamUse {
                pcurve: &pcurve,
                gap,
            }; 2],
            over(-2e4, 2e4),
            REACH,
        );
        let ring = scx_curve::Circle::new(
            Frame::new(Point3::new(0.0, 0.0, 100.0), Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(R),
            Sense::Forward,
        )
        .unwrap();
        let rail = (
            ring.into(),
            Curve2::Line(Line2::new(Point2::new(0.0, 100.0), Vec2::new(1.0, 0.0)).unwrap()),
        );
        let met = proved(read(&piece, &rail, (-0.5, 0.5), 1e-9, [None; 2]));
        assert_eq!(met.events.len(), 1, "{met:?}");
        let own = piece.own.get().copied().flatten().unwrap();
        assert!(own <= 1e-6, "{own}");
    }

    /// A closed wall that comes back near itself: its seam is on one side of a slab 5e-6 thick, and a
    /// curve on the other, half a turn off. They are nearer in space than their gaps, and the curve
    /// crosses over the seam, but it does not cross the chart's boundary: a miss. A curve across the
    /// seam's own side, a turn on, crosses it.
    #[test]
    fn a_curve_on_a_wall_s_other_lip_misses_the_seam() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        const THICK: f64 = 5e-6;
        let section = [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, THICK],
            [-1.0, THICK],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        let net = section
            .iter()
            .flat_map(|&[x, y]| [-3.0, 3.0].map(|z| [x, y, z]))
            .collect();
        let us = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]).unwrap();
        let vs = KnotVector::new(1, vec![-3.0, -3.0, 3.0, 3.0]).unwrap();
        let net = NurbsSurface::new(us, vs, Net::new(6, 2, net).unwrap(), None).unwrap();
        let said = net.clone().with_periods();
        assert_eq!(said.period(ParamAxis::U), Some(5.0));
        for net in [said, net] {
            misses_on_the_other_lip(&Surface::Nurbs(Arc::new(net)), THICK);
        }
    }

    /// The same whether the net's record says it closes or not (row `PF7311`).
    fn misses_on_the_other_lip(wall: &Surface, thick: f64) {
        let line = |p: [f64; 3], d: [f64; 3], q: Point2, e: Vec2| -> (Curve, Curve2) {
            let k = || KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
            let three = [-1.0, 1.0]
                .map(|t| [0, 1, 2].map(|i| p[i] + t * d[i]))
                .to_vec();
            let two = [-1.0, 1.0].map(|t| [q.x + t * e.x, q.y + t * e.y]).to_vec();
            (
                Curve::Nurbs(Arc::new(NurbsCurve::new(k(), three, None).unwrap())),
                Curve2::Nurbs(Arc::new(NurbsCurve::new(k(), two, None).unwrap())),
            )
        };
        let up = Vec2::new(0.0, 1.0);
        let (c, one) = line([0.0; 3], [0.0, 0.0, 1.0], Point2::new(0.0, 0.0), up);
        let (_, two) = line([0.0; 3], [0.0, 0.0, 1.0], Point2::new(5.0, 0.0), up);
        let uses = [&one, &two].map(|pcurve| SeamUse {
            pcurve,
            gap: Bound::Proved(thick),
        });
        let piece = SeamPiece::new(wall, &c, uses, over(-1.0, 1.0), REACH);
        let slant = Vec2::new(-0.05, 1.0);
        let r = line(
            [0.0, thick, 0.0],
            [0.1, 0.0, 1.0],
            Point2::new(2.5, 0.0),
            slant,
        );
        for gap in [1e-12, thick] {
            let met = read(&piece, &r, (-0.5, 0.5), gap, [None; 2]).unwrap();
            assert_eq!(met, Met::Miss, "{gap}");
        }
        let exact = uses.map(|u| SeamUse {
            gap: Bound::Proved(0.0),
            ..u
        });
        let piece = SeamPiece::new(wall, &c, exact, over(-1.0, 1.0), REACH);
        // `u` from 4.86 to 5.04.
        let r = line(
            [-0.05, 0.0, 0.0],
            [0.1, 0.0, 1.0],
            Point2::new(4.95, 0.0),
            Vec2::new(0.1, 1.0),
        );
        let met = proved(read(&piece, &r, (-0.9, 0.9), 1e-12, [None; 2]));
        assert_eq!(met.events.len(), 1, "{met:?}");
    }

    /// A seam whose own pcurve leaves its line by half the reach: a curve between the two may cross
    /// it, one across both does, and one past both does not.
    #[test]
    fn a_seam_off_its_line_is_read_as_wide_as_it_is() {
        let (c, pc) = rail(-2.0, 2.0, bernstein(|t| 2.5e-6 * t, -2.0, 2.0), 0.0);
        let piece = SeamPiece::new(&wall(), &c, exact(&pc), over(-2.0, 2.0), REACH);
        let at = |f: fn(f64) -> f64| {
            let r = rail(-1.0, 1.0, bernstein(f, -1.0, 1.0), 0.0);
            read(&piece, &r, (-1.0, 1.0), 0.0, [None; 2])
        };
        let got = at(|_| 1e-6);
        assert!(is_undecided(&got), "{got:?}");
        assert_eq!(proved(at(|t| 0.1 * t)).events.len(), 1);
        assert_eq!(at(|_| 2e-5), Ok(Met::Miss));
    }

    /// A seam bowed off the line through its ends, `u = 1.5e-5 t (1 - t)`, crossed twice, at 0.4974 and
    /// 0.5026, by a curve that stays on one side of that line: no miss, but a touch, the two being
    /// under the reach deep (row PF9561). With four times the bow it is not decided. A curve past the
    /// whole bow is a miss.
    #[test]
    fn a_bowed_seam_crossed_twice_is_no_miss() {
        let at = |bow: f64, least: f64| {
            let bow = bernstein(|t| bow * t * (1.0 - t), 0.0, 1.0);
            let (c, pc) = rail(0.0, 1.0, bow, 0.0);
            let piece = SeamPiece::new(&wall(), &c, exact(&pc), over(0.0, 1.0), REACH);
            let u = bernstein(
                |t| least + 0.1 * (2.0 * t - 1.0) * (2.0 * t - 1.0),
                0.0,
                1.0,
            );
            read(&piece, &rail(0.0, 1.0, u, 0.0), (0.0, 1.0), 0.0, [None; 2])
        };
        let met = proved(at(1.5e-5, 1e-6));
        let turns: Vec<Turn> = met.events.iter().map(|e| e.turn).collect();
        assert_eq!(turns, [Turn::Touch { side: 1.0 }], "{met:?}");
        let got = at(6e-5, 1e-6);
        assert!(is_undecided(&got), "{got:?}");
        assert_eq!(at(1.5e-5, 3e-5), Ok(Met::Miss));
    }

    /// What a pcurve does by itself comes with an answer its gap leaves open, marked, and never as
    /// proved: two crossings, a touch, a miss.
    #[test]
    fn an_undecided_reading_says_what_the_pcurve_does() {
        let (a, b) = (-2.0, 2.0);
        for (c, events) in [(-0.25, 2), (0.0, 1), (0.25, 0)] {
            let r = fit(a, b, bernstein(|t| 1e-6 * (t * t + c), a, b));
            let got = read(&seam(-9.0, 9.0), &r, (a, b), 1e-6, [None; 2]).unwrap();
            let Met::Undecided(Undecided {
                unproved:
                    Some(Unproved {
                        found, owed: None, ..
                    }),
                ..
            }) = got
            else {
                panic!("{c}: {got:?}")
            };
            let n = match found {
                Found::Miss => 0,
                Found::Contacts(c) => c.events.len(),
            };
            assert_eq!(n, events, "{c}");
        }
    }

    /// Row PF9561: a curve that comes down to the seam and turns back is a touch at every gap that
    /// leaves it within the reach of the seam, its pcurve a quarter of the gap short of the line, on it
    /// or past it; clear of the line by more, it is a miss or two crossings. In a gap past half
    /// the reach nothing is said.
    #[test]
    fn a_curve_that_turns_back_at_the_seam_touches_it_whatever_its_gap() {
        let (a, b) = (-0.01, 0.01);
        let at = |c: f64, gap: f64| {
            let of = |off: f64| rail(a, b, bernstein(|t| 0.5 * t * t + c + off, a, b), 0.0);
            // the curve stands just inside the gap off its pcurve
            let r = (of(0.9 * gap).0, of(0.0).1);
            read(&seam(-9.0, 9.0), &r, (a, b), gap, [None; 2])
        };
        for gap in [1e-12, 1e-11, 2e-11, 5e-11, 1e-10, 1e-8, 1e-6, 4e-6] {
            for c in [-0.25 * gap, 0.0, 0.25 * gap] {
                let met = proved(at(c, gap));
                let [e] = met.events.as_slice() else {
                    panic!("{gap} {c}: {met:?}")
                };
                assert_eq!(e.turn, Turn::Touch { side: 1.0 }, "{gap} {c}");
                assert!(e.t.abs() < 1e-8, "{gap} {c}: {}", e.t);
            }
            assert_eq!(at(4.0 * gap, gap), Ok(Met::Miss), "{gap}");
            // The lens between two crossings half a zone apart, no deeper than what counts as on the line:
            // the curve is on it all the way for more than the reach, and that is one meeting,
            // however its knots cut it.
            let one = 4.0 * gap <= FLAT * REACH;
            let met = proved(at(-4.0 * gap, gap));
            assert_eq!(met.events.len(), if one { 1 } else { 2 }, "{gap}");
        }
        assert!(is_undecided(&at(0.0, 6e-6)));
    }

    /// A cubic from `[H, H + n e]`, `e` the step of the parameter there, whose pcurve is
    /// `1e-4 ((x - n/2)^2 - 1/4) + up` at `x` of those steps, `n` odd: between the two doubles about its
    /// turn it goes 2.5e-5 below what it is at both.
    fn dips_between_doubles(n: i32, up: f64) -> Result<Met, Unread> {
        let h = f64::from(1 << 30);
        let n = f64::from(n);
        let (a, b) = (h, h + n * (h.next_up() - h));
        let d = (n * n - 1.0) * 1e-4 / 4.0;
        let l = d - n * n * 1e-4 / 3.0;
        let u = [d, l, l, d].map(|u| u + up);
        let z = |i: usize| [0.0, 0.001, 0.002, 0.003][i];
        let knots = || KnotVector::new(3, [[a; 4], [b; 4]].concat()).unwrap();
        let three = (0..4).map(|i| [1.0, u[i] + 9e-7, z(i)]).collect();
        let two = (0..4).map(|i| [u[i], z(i)]).collect();
        let r = (
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), three, None).unwrap())),
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
        );
        read(&seam(-1.0, 1.0), &r, (a, b), 1.28e-6, [None; 2])
    }

    /// Two crossings 0.6 microns apart along the seam, the lens between them twice as deep as the
    /// reach, are no touch where all of it is between two doubles of the parameter (review 1315W of row
    /// PF9561). Nor is it a miss where both doubles are off the line.
    #[test]
    fn a_lens_between_two_doubles_is_not_decided() {
        for n in [3, 5, 7, 9] {
            for up in [0.0, 5e-6] {
                let got = dips_between_doubles(n, up);
                assert!(is_undecided(&got), "{n} {up}: {got:?}");
            }
        }
    }

    /// The tube of flat sides about `x = 2000` whose last row stands `step` short of its first at the
    /// cut `u = 0`, `v` the height, its period stated by a record; and its seam, the first row's.
    fn stepped(step: f64) -> SeamPiece {
        on_axis(&stepped_wall(step))
    }

    /// The wall of [`stepped`].
    fn stepped_wall(step: f64) -> Surface {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let round = [
            (0.0, 0.0),
            (0.0, 1.0),
            (-1.0, 0.0),
            (0.0, -1.0),
            (0.0, -step),
        ];
        let net = round
            .iter()
            .flat_map(|&(x, y)| [-1.0, 1.0].map(|z| [2000.0 + x, y, z]))
            .collect();
        let us = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let vs = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let wall = NurbsSurface::new(us, vs, Net::new(5, 2, net).unwrap(), None)
            .and_then(|n| n.with_stated_period(ParamAxis::U))
            .unwrap();
        Surface::Nurbs(Arc::new(wall))
    }

    /// The seam `u = 0` of `wall`, the upright through `x = 2000`.
    fn on_axis(wall: &Surface) -> SeamPiece {
        SeamPiece::new(
            wall,
            &Line::new(Point3::new(2000.0, 0.0, 0.0), Vec3::Z)
                .unwrap()
                .into(),
            exact(&Curve2::Line(
                Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap(),
            )),
            over(-0.5, 0.5),
            REACH,
        )
    }

    /// The curve over `[-0.01, 0.01]` on the last side of [`stepped`], `u = -t^2 / 2 - least` and
    /// `z = slope t`, `off` beside its pcurve's points, read with `gap`.
    fn on_last_side(step: f64, least: f64, slope: f64, off: f64, gap: f64) -> Result<Met, Unread> {
        let r = last_side(step, least, slope, off);
        read(&stepped(step), &r, (-0.01, 0.01), gap, [None; 2])
    }

    /// The curve of [`on_last_side`] and its pcurve.
    fn last_side(step: f64, least: f64, slope: f64, off: f64) -> (Curve, Curve2) {
        let (a, b) = (-0.01, 0.01);
        let u = bernstein(|t| -0.5 * t * t - least, a, b);
        let knots = || KnotVector::new(3, [[a; 4], [b; 4]].concat()).unwrap();
        let z = |i: usize| slope * (a + (b - a) * [0.0, 1.0, 2.0, 3.0][i] / 3.0);
        let three = (0..4)
            .map(|i| [2000.0, (1.0 - step) * u[i] - step - off, z(i)])
            .collect();
        let two = (0..4).map(|i| [u[i], z(i)]).collect();
        (
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), three, None).unwrap())),
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
        )
    }

    /// A curve that turns back on the far side of the cut is a touch where the wall's ends meet, and not
    /// where they stand apart so far that it may leave the seam's reach (review 1315W of row PF9561).
    #[test]
    fn a_wall_s_step_at_its_cut_counts_in_a_touch() {
        let met = proved(on_last_side(0.0, 1e-9, 1.0, 3.9e-6, 4e-6));
        let turns: Vec<Turn> = met.events.iter().map(|e| e.turn).collect();
        assert_eq!(turns, [Turn::Touch { side: -1.0 }], "{met:?}");
        for step in [9e-6, -9e-6] {
            let got = on_last_side(step, 1e-9, 1.0, 3.9e-6, 4e-6);
            assert!(is_undecided(&got), "{step}: {got:?}");
        }
    }

    /// A wall whose last row stands 9e-6 past its first or short of it: a curve on its last side
    /// crosses the seam 4.24 microns either side of its turn, or passes by it, and its pcurve never
    /// comes to the line. Its band is as wide as the step, so neither a touch near the turn nor a
    /// miss is given, with a gap and with none (review 1318S of row PF9561). Where the rows meet, it
    /// passes by.
    #[test]
    fn a_wall_s_step_at_its_cut_widens_the_band() {
        for step in [9e-6, -9e-6] {
            for (least, slope, gap) in [
                (1e-8, 5.0, 1e-7),
                (6e-6, 1.0, 1e-10),
                (6e-6, 5.0, 1e-10),
                (6e-6, 5.0, 0.0),
            ] {
                let got = on_last_side(step, least, slope, 0.0, gap);
                assert!(is_undecided(&got), "{step} {least} {slope} {gap}: {got:?}");
            }
            // Farther off than the step, on either side of it, nothing is in doubt.
            let got = on_last_side(step, 3e-5, 1.0, 0.0, 1e-10);
            assert_eq!(got, Ok(Met::Miss), "{step}");
        }
        for (least, slope, gap) in [(1e-8, 5.0, 1e-7), (6e-6, 1.0, 1e-10), (6e-6, 1.0, 0.0)] {
            let got = on_last_side(0.0, least, slope, 0.0, gap);
            assert_eq!(got, Ok(Met::Miss), "{least} {slope} {gap}");
        }
    }

    /// A step of 7.3e-12, less than a millionth of the reach, hides two crossings half a millimetre apart
    /// from a pcurve that never comes to the line: `u = -h (4 + 9 t^2)`, `z = 3 t / 8`, the curve on the
    /// seam at `z = 0.25` and `-0.25`. With no gap that is not decided, as with the least one, nor at
    /// twice the size (review 1322Q of row PF9561). Where the rows meet, it passes by.
    #[test]
    fn a_step_however_small_hides_no_crossing() {
        let h = 1.0 / f64::from(1 << 20) / f64::from(1 << 20);
        let at = |h: f64, step: f64, gap: f64| {
            let knots = || KnotVector::new(3, [[-1.0; 4], [1.0; 4]].concat()).unwrap();
            let u = [-13.0, -1.0, -1.0, -13.0].map(|c| h * c);
            let z = [-0.375, -0.125, 0.125, 0.375];
            let three = (0..4)
                .map(|i| [2000.0, (1.0 - step) * u[i] - step, z[i]])
                .collect();
            let two = (0..4).map(|i| [u[i], z[i]]).collect();
            let r = (
                Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), three, None).unwrap())),
                Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), two, None).unwrap())),
            );
            read(&stepped(step), &r, (-1.0, 1.0), gap, [None; 2])
        };
        for h in [h, 2.0 * h] {
            for gap in [0.0, 1e-18] {
                let got = at(h, -8.0 * h, gap);
                assert!(is_undecided(&got), "{h} {gap}: {got:?}");
            }
            let met = proved(at(h, 0.0, 0.0));
            assert!(
                met.events.is_empty() && met.along.is_empty(),
                "{h}: {met:?}"
            );
        }
    }

    /// The wall of [`stepped`] twisted about its own seam, which stays where it is: nothing encloses that
    /// wall, so its step is read at places of the seam. It widens the band as a net's does: a curve
    /// that may cross at the cut gets no answer, not even one that is not proved. Farther off, or where
    /// the rows meet, it passes by, and that owes the wall's speed. The twist moves no point of the
    /// curves by 2e-8.
    #[test]
    fn a_wall_with_no_enclosure_has_its_step_read() {
        use scx_num::budget::Budget;
        use scx_surface::{InVolume, Procedural, Twist, VolumeMap};
        let twisted = |step: f64| {
            let axis = Frame::new(Point3::new(2000.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let wall = InVolume::new(
                stepped_wall(step),
                VolumeMap::Twist(Twist::new(axis, Length::from_mm(1000.0)).unwrap()),
                Extent2d::from_bounds(0.0, -0.5, 1.0, 0.5).unwrap(),
                1e-6,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            on_axis(&Surface::from(Procedural::new(wall).unwrap()))
        };
        let passes = |met: Met| {
            matches!(
                met,
                Met::Undecided(Undecided {
                    unproved: Some(Unproved {
                        found: Found::Miss,
                        owed: Some(Owed::SeamWallSpeed),
                        ..
                    }),
                    ..
                })
            )
        };
        let at = |step: f64, least: f64, slope: f64| {
            let r = last_side(step, least, slope, 0.0);
            read(&twisted(step), &r, (-0.01, 0.01), 1e-7, [None; 2]).unwrap()
        };
        for step in [9e-6, -9e-6] {
            for (least, slope) in [(1e-8, 5.0), (6e-6, 5.0)] {
                let got = at(step, least, slope);
                assert!(
                    matches!(got, Met::Undecided(Undecided { unproved: None, .. })),
                    "{step} {least}: {got:?}"
                );
            }
        }
        // The second is past the step, though in space it is 3e-6 from the seam.
        for (step, least) in [(0.0, 6e-6), (-9e-6, 1.2e-5)] {
            let got = at(step, least, 5.0);
            assert!(passes(got.clone()), "{step} {least}: {got:?}");
        }
        // The step itself says that it is sampled, whatever the speed is read from.
        let steps = |piece: &SeamPiece| {
            let sampled = OnceLock::new();
            // Asked twice: the second reading of a piece owes it as the first does.
            let _ = piece.steps(&OnceLock::new());
            let [u, v] = piece.steps(&sampled);
            assert_eq!(v, 0.0);
            (u, sampled.get().is_some())
        };
        let (u, sampled) = steps(&twisted(9e-6));
        assert!(sampled && (u - 9e-6).abs() < 1e-12, "{u} {sampled}");
        assert_eq!(steps(&twisted(0.0)), (0.0, true));
        assert!(!steps(&stepped(9e-6)).1);
    }

    /// A wall carried through a long chain of maps, and one moved off it, is read as nobody pays for it,
    /// each place paid for by the maps it goes through: twice the maps, twice the units. A grant that
    /// ends before the wall's first place reads none of it, and a chain too long for one step is not read.
    #[test]
    fn a_wall_through_a_chain_of_maps_is_paid_for_by_its_maps() {
        use scx_num::budget::Budget;
        use scx_surface::{InVolume, Offset, Plane, Procedural, Twist, VolumeMap, WholeBox};

        use crate::id::ShellId;
        use crate::record::{EdgeGeom, FaceRecord, VertexRecord};
        let twist = |pitch: f64| {
            VolumeMap::Twist(Twist::new(Frame::WORLD, Length::from_mm(pitch)).unwrap())
        };
        let wide = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let plane = Surface::from(Plane::new(Frame::WORLD));
        let mut through = |pairs: usize| {
            let chain = (0..pairs).flat_map(|_| [twist(1e6), twist(-1e6)]);
            let chain = scx_surface::MapChain::new(chain.collect::<Vec<_>>());
            let map = VolumeMap::Chain(chain);
            let of = InVolume::new(plane.clone(), map, wide, 1e-3, &mut budget, &stop);
            Surface::from(Procedural::new(of.unwrap()).unwrap())
        };
        let [short, twice, long] = [64, 128, 2048].map(&mut through);
        let off = Offset::regular_on(
            short.clone(),
            Length::from_mm(1.0),
            wide,
            (wide, &WholeBox),
            (1e-3, scx_num::Proofs::Sample),
            &mut budget,
            &stop,
        );
        let off = Surface::from(Procedural::new(off.unwrap()).unwrap());
        let mut spent_on = Vec::new();
        for (wall, z, maps) in [
            (plane, 0.0, 0),
            (short, 0.0, 128),
            (twice, 0.0, 256),
            (off, 1.0, 128),
            (long, 0.0, 4096),
        ] {
            assert!(place_work(&wall) > maps && place_work(&wall) <= maps + 2);
            let mut d = Draft::new();
            let at = |y: f64| Point3::new(0.5, y, z);
            let ends = [0.2, 0.8].map(|y| d.add_vertex(VertexRecord::new(at(y))).unwrap());
            let shape = EdgeShape::Curve {
                curve: Line::new(at(0.0), Vec3::Y).unwrap().into(),
                interval: over(0.2, 0.8),
            };
            let e = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
            let uses = [Sense::Forward, Sense::Reversed].map(|sense| {
                let curve = Line2::new(Point2::new(0.5, 0.0), Vec2::new(0.0, 1.0)).unwrap();
                let interval = over(0.2, 0.8);
                EdgeUse::new(
                    e,
                    sense,
                    UseGeom::Pcurve {
                        curve: curve.into(),
                        interval,
                    },
                )
            });
            let loops = vec![LoopRecord::new(uses.to_vec())];
            let sides = [ShellId::from_raw(0); 2];
            let face = d.add_face(FaceRecord::new(wall, sides, loops)).unwrap();
            let zone = 1e-5;
            let free = seam_edges(&d, face, zone).unwrap();
            assert_eq!(free.len(), 1);
            let paid = |grant: u64| {
                let (mut left, mut spent) = (grant, 0);
                let got = seam_edges_paid(&d, face, zone, &mut |n| {
                    left = left.checked_sub(n).ok_or(())?;
                    spent += n;
                    Ok::<_, ()>(())
                });
                (got, spent)
            };
            let (got, spent) = paid(u64::MAX);
            if maps == 4096 {
                let undecided = matches!(got, Ok(Err(SeamError::Undecided { .. })));
                assert!(undecided, "{got:?}");
                // its uses and its pcurves alone
                assert!(spent < 100, "{spent}");
                continue;
            }
            assert_eq!(format!("{:?}", got.unwrap().unwrap()), format!("{free:?}"));
            assert!(spent > maps as u64, "{maps}: {spent}");
            for grant in [0, 5, maps as u64, spent - 1] {
                let (got, before) = paid(grant.min(spent - 1));
                assert!(got.is_err(), "{maps}: {grant}");
                // no place of the wall is asked for with less than one takes
                assert!(maps == 0 || grant > maps as u64 || before < 100, "{before}");
            }
            spent_on.push(spent);
        }
        let [plain, short, twice, off] = <[u64; 4]>::try_from(spent_on.clone()).unwrap();
        assert!(plain < 200 && off >= short, "{spent_on:?}");
        assert!(
            10 * twice > 19 * short && twice <= 2 * short,
            "{spent_on:?}"
        );
    }

    /// A place where a wall has no finite point is not forgotten for the ones after it.
    #[test]
    fn a_step_that_is_no_length_is_the_most() {
        assert_eq!(most_of([1.0, 3.0, 2.0]), 3.0);
        for bad in [f64::NAN, f64::INFINITY] {
            for at in 0..3 {
                let mut d = [1.0, 3.0, 2.0];
                d[at] = bad;
                assert_eq!(most_of(d), f64::INFINITY, "{bad} {at}");
            }
        }
    }

    /// A curve that leaves the seam from its end so slowly that its gap lets it cross again a
    /// millimetre on is undecided, though its pcurve does not.
    #[test]
    fn a_slow_start_from_the_seam_may_cross_again() {
        let r = fit(0.0, 2.0, bernstein(|t| 1e-6 * t * t, 0.0, 2.0));
        let held = [Some(Stand::Inside(0.0)), None];
        for held in [held, [None; 2]] {
            let got = read(&seam(-9.0, 9.0), &r, (0.0, 2.0), 1e-6, held);
            assert!(is_undecided(&got), "{got:?}");
        }
        let r = rail(0.0, 2.0, bernstein(|t| 0.5 * t, 0.0, 2.0), 0.0);
        let met = proved(read(&seam(-9.0, 9.0), &r, (0.0, 2.0), 1e-6, held));
        assert!(met.ends[0].is_some_and(|e| e.on && e.side > 0.0));
        assert!(met.events.is_empty(), "{met:?}");
    }

    /// A gap that is no length proves nothing.
    #[test]
    fn a_gap_that_is_no_length_is_undecided() {
        let r = rail(-2.0, 2.0, bernstein(|t| 0.1 * t, -2.0, 2.0), 0.0);
        for gap in [f64::NAN, f64::INFINITY, -1.0] {
            let got = read(&seam(-9.0, 9.0), &r, (-2.0, 2.0), gap, [None; 2]);
            assert!(is_undecided(&got), "{gap}: {got:?}");
        }
    }

    /// A run along the line that stops short of the piece's end, but within its reach, meets it.
    #[test]
    fn a_run_that_stops_just_short_of_the_piece_is_no_miss() {
        let r = bent(&[(-1.0, 0.0), (0.0, 0.0), (1.0, 0.5)]);
        let got = read(&seam(0.5 * REACH, 2.0), &r, (-1.0, 1.0), 0.0, [None; 2]);
        assert!(is_undecided(&got), "{got:?}");
        let got = read(&seam(20.0 * REACH, 2.0), &r, (-1.0, 1.0), 0.0, [None; 2]);
        assert_eq!(got, Ok(Met::Miss));
    }

    /// The last spans of a closed net whose period, `4 h` more than `2^40`, rounds to `2^40`: a
    /// place there is on the net's own knots, and is read there (row PF9314).
    #[test]
    fn a_wall_past_a_rounded_period_is_read_where_it_is() {
        use scx_nurbs_surface::Net;

        let (far, h) = (1_099_511_627_776.0, 1.0 / 65_536.0); // 2^40, 2^-16
        let knots = [
            -far,
            -far,
            -far / 2.0,
            0.0,
            h,
            2.0 * h,
            3.0 * h,
            4.0 * h,
            4.0 * h,
        ];
        let rows = [
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [2.0, 1.0, 1.0],
            [2.0, 2.0, 1.0],
            [1.0, 3.0, 100.0],
            [0.0, 2.0, 1.0],
            [0.0, 0.0, 1.0],
        ];
        let pts = (rows.iter())
            .flat_map(|&[x, y, z]| [[x, y, 0.0], [x, y, z]])
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, knots.to_vec()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(7, 2, pts).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        let up = Line::new(Point3::new(1.0, 3.0, 0.0), Vec3::Z)
            .unwrap()
            .into();
        // Up the ruling at `2 h`, 100 high.
        let on = Line2::new(Point2::new(2.0 * h, 0.0), Vec2::new(0.0, 0.01)).unwrap();
        let piece = SeamPiece::new(&s, &up, exact(&Curve2::Line(on)), over(0.0, 100.0), REACH);
        let (u, top) = (Ivl::new(1.5 * h, 2.5 * h), Ivl::from(1.0));
        let z = piece.jet(Point2::new(u, top)).unwrap().p.z;
        assert!(z.lo <= 50.5 && z.hi >= 100.0, "{z:?}");
        let whole = piece.speed(0, u, top, &OnceLock::new()).whole;
        assert!(whole >= 99.0 / h, "{whole}");
    }
}
