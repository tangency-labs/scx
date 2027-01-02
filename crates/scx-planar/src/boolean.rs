// Written for solidcorex. Apache-2.0.
//! [`boolean`]: the Boolean of two sets of regions, by the arrangement of their boundaries
//! (lifted from scx-boolean's coplanar-sheet Boolean, research 75 §7 BO17, so that any
//! layer above `scx-planar` can overlay two profiles).
//!
//! 1. **Atoms.** Every loop segment becomes pieces of a quarter turn or less (a line is one,
//!    an arc, a circle or an ellipse arc several, a hyperbola arc one), each with its exact
//!    conic form for [`crossings`]. Cubics and Béziers are cut as chords first
//!    ([`boolean_chorded`]).
//! 2. **Cuts.** Every pair of atoms whose boxes meet is crossed; each meet, and the two ends
//!    of each shared stretch, cuts both atoms. Points less than a resolution apart
//!    are one vertex, and an operand's own ends are the vertices they sit at.
//! 3. **Sides.** The pieces between cuts are grouped where two lie on one curve. Each group
//!    knows, for each operand, the regions on its left and on its right: from the operand's
//!    own loops (a region's loops run with its inside on the left), or, where only the other
//!    operand has it, the regions that contain it.
//! 4. **Select.** The operation picks the groups with the result on one side only, directed
//!    so it is on the left; every other group is interior or outside and dropped.
//! 5. **Loops and regions.** The kept pieces are traced into loops (at a vertex where
//!    several leave, the first met turning clockwise from the way back, ties broken by
//!    curvature), consecutive pieces on one line or circle joined where nothing else meets,
//!    and each outer loop takes the holes inside it as a [`Region`].
//!
//! Nothing the operands do not already say is decided by a tolerance but the resolution
//! (vertex clustering); a tangent direction tie at a vertex falls to curvature.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};

use scx_algo::box_tree::BoxTree;
use scx_base::error::ErrorKind;
use scx_base::hash::{FixedState, mix};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::key::key_bits;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::contact::{Shape, joint_reach, point_clear};
use crate::profiles::{Made, Origin, Restored, at, chords, exact_loop_on};
use scx_num::vector2d::Vec2;

mod beside;
mod conic;
#[cfg(test)]
mod wall_work;
use crate::{
    CrossError, Curve2 as Conic, LoopId, Place, PlanarError, Region, Segment, Which, circle_point,
    crossings,
};
use beside::Beside;
use conic::Rq;

/// Both operands, in order.
const BOTH: [Which; 2] = [Which::A, Which::B];

/// A Boolean operation on two sets of regions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RegionOp {
    /// What either covers.
    Union,
    /// What the first covers and the second does not.
    Subtract,
    /// What both cover.
    Intersect,
    /// What exactly one covers (the pin's `Boolean2d::ExclusiveOr`): the two differences;
    /// where they meet along a stretch they are one region.
    ExclusiveOr,
    /// Everything either covers, cut into its cells (the pin's `Boolean2d::Merge`): a
    /// stretch stays wherever the faces on its two sides differ, so each cell is its own
    /// region, its [`RegionPiece::left`] naming the faces of each operand that cover it, and
    /// two cells meeting along a stretch share it (each runs it its own way).
    Merge,
}

/// Why [`boolean`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RegionBooleanError {
    /// The certified crossings or a point test cannot settle a meet within the resolution
    /// (two circles tangent within it, say), or the result's loops are no region (a hole
    /// touching its outer loop at a point).
    Undecided,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was raised.
    Stopped,
    /// The kept pieces do not close into loops: a defect of the arrangement.
    Defect,
    /// An operand has a cubic or a Bézier, which the arrangement takes only as chords
    /// ([`boolean_chorded`]).
    GeneralCurve,
    /// Two curves, a line and a circle or two circles, come as close as the resolution to
    /// within rounding: whether they touch (the gap is within the resolution) is not
    /// certified.
    TouchAtResolution,
    /// A traced loop touches itself, or a hole its outer loop, at a point (a disc tangent
    /// inside a square's side leaves the square less the disc pinched at the touch): the
    /// outline is decided, but a region holds no such loop. (The Boolean arranges an
    /// operand with a pinch, `Region::with_pinches`, and keeps a result's pinches, its
    /// operands' or its own.)
    Pinched,
}

impl RegionBooleanError {
    /// The cause's kind: [`ErrorKind::Exhausted`] and [`ErrorKind::Cancelled`] for the budget and
    /// the stop, [`ErrorKind::Defect`] for pieces that do not close, and [`ErrorKind::Unsupported`]
    /// for the others: valid operands that the arrangement does not settle or does not take.
    ///
    /// A caller that knows its operands cannot give a cause (it read them as lines and arcs, say)
    /// makes that cause a defect of its own, and does not pass it on as a limit.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Defect => ErrorKind::Defect,
            Self::Undecided | Self::GeneralCurve | Self::TouchAtResolution | Self::Pinched => {
                ErrorKind::Unsupported
            }
        }
    }
}

impl core::fmt::Display for RegionBooleanError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Undecided => f.write_str("a meet or a point test is undecided"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("stopped"),
            Self::Defect => f.write_str("the kept pieces do not close into loops"),
            Self::GeneralCurve => {
                f.write_str("an operand has a cubic or a Bézier, which is not taken here")
            }
            Self::TouchAtResolution => {
                f.write_str("two curves are the resolution apart: whether they touch is undecided")
            }
            Self::Pinched => {
                f.write_str("an outline that touches itself at a point is not taken here")
            }
        }
    }
}

impl core::error::Error for RegionBooleanError {}

/// One region of a [`boolean`]'s answer.
#[derive(Debug, Clone)]
pub struct RegionPiece {
    /// The region.
    pub region: Region,
    /// For each operand (`[a, b]`), the indices of its regions on the left of some piece of
    /// this region's boundary: those it lies in, or is bounded by.
    pub left: [Vec<usize>; 2],
    /// `None` where the region is exact; [`CHORDED`] where a cubic or a Bézier of an
    /// operand was cut as chords and put back exact.
    pub basis: Option<Basis>,
    /// Where each segment of the region came from: given by [`boolean_with_sources`],
    /// `None` from the other entries.
    pub sources: Option<Sources>,
}

/// An operand's segment that a segment of a [`boolean_with_sources`] answer lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SegmentSource {
    /// The operand.
    pub operand: Which,
    /// The index of the region in the operand.
    pub region: usize,
    /// The loop of the region.
    pub in_loop: LoopId,
    /// The index of the segment in the loop as it was given to [`Region::new`]: where that
    /// turned the loop ([`Region::outer_reversed`], [`Region::holes_reversed`]), the slot
    /// of the segment before it was turned.
    pub segment: usize,
    /// Whether the answer's segment is the whole of this one: every piece of this segment
    /// between the arrangement's cuts lies on the answer's segment, and nothing else does.
    pub whole: bool,
}

/// For each segment of a region's loops, the operand segments it lies on (more than one
/// where segments of the operands coincide or one curve's segments were joined), least
/// first, in the region's loop order: the outer loop's segments, then each hole's.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Sources {
    /// The outer loop's.
    pub outer: Vec<Vec<SegmentSource>>,
    /// Each hole's.
    pub holes: Vec<Vec<Vec<SegmentSource>>>,
}

/// The basis of a result whose operands had a cubic or a Bézier ([`boolean_chorded`]).
pub const CHORDED: Basis = Basis::Sampled {
    owed: Owed::ChordArrangement,
};

/// The Boolean `op` of the regions `a` and `b`, as regions.
///
/// Regions of one operand may share boundary stretches or overlap: an operand covers their
/// union. An empty answer is an empty list. The answer's order follows the boundaries'
/// order, so it is deterministic. Work is a budget unit per pair of atoms crossed, as
/// [`crossings`] counts it.
///
/// An operand may have pinches ([`Region::with_pinches`]: a hole touching the outer loop or
/// another hole at one point), as the pin's operands may be loops passing a point twice
/// (`p2::join_touching_loops`). Where loops of the answer meet at a point, one of the operands'
/// pinches or one the operation makes (a hole that touches a side), they are a pinched region, or
/// regions touching there.
///
/// A line and an arc, or two arcs, that come within `res` of each other part way along both touch
/// there at one point, and so does a cubic or a Bézier beside a line, an arc or a circle; the pin
/// splits both edges at such a point and glues the two (`test_and_split_two_edges`). A gap of
/// `res` to within rounding can be undecided.
///
/// # Errors
///
/// - [`RegionBooleanError::Undecided`] where the certified crossings or a point test cannot
///   settle a meet within `res`, or where the result's loops are no region.
/// - [`RegionBooleanError::Exhausted`] and [`RegionBooleanError::Stopped`] from the
///   budget and the stop.
/// - [`RegionBooleanError::Defect`] where the kept pieces do not close.
/// - [`RegionBooleanError::GeneralCurve`] where an operand has a cubic or a Bézier
///   ([`boolean_chorded`] takes them). Ellipse and hyperbola arcs are exact atoms here.
pub fn boolean(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    arrange_boolean(a, b, op, (res, None), budget, stop, Ask::Exact)
}

/// [`boolean`] for operands that may have cubics and Béziers.
///
/// Each such curve is cut as chords (24 to a cubic, as the pin's `find_profiles` draws
/// them), the arrangement runs on the chords, and
/// each stretch of a result's loop that lies on chords of one curve is put back as the exact
/// curve between where it meets its neighbours (Newton on the exact curves). The regions are
/// then exact curves checked by [`Region::new`], but the chords decided which crossings there
/// are: a crossing between two samples of a curve is not seen. Such a result's
/// [`RegionPiece::basis`] is [`CHORDED`], owing [`Owed::ChordArrangement`]; operands with
/// only lines, arcs, ellipse arcs and hyperbola arcs (exact atoms, PF1378) give the exact
/// answer of [`boolean`], basis `None`.
///
/// # Errors
///
/// As [`boolean`] but for `GeneralCurve`; [`RegionBooleanError::Undecided`] also where a
/// chorded operand is no region.
pub fn boolean_chorded(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    arrange_boolean(a, b, op, (res, None), budget, stop, Ask::Chorded)
}

/// [`boolean_chorded`] with the source of every answer segment ([`RegionPiece::sources`]):
/// the segments of the operands it lies on, each marked whole where the answer's segment is
/// all of it. The pin's `planar_regions_boolean_with_history`. The same arrangement runs;
/// the sources are carried from each operand segment's pieces through the groups of
/// coinciding pieces (both operands' united) to the traced loops, so the answer is the one
/// [`boolean_chorded`] gives.
///
/// # Errors
///
/// As [`boolean_chorded`].
pub fn boolean_with_sources(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    arrange_boolean(a, b, op, (res, None), budget, stop, Ask::Sources)
}

/// [`boolean_with_sources`] whose point tests the resolution leaves on a boundary are decided
/// at `points`, a finer band, where they can be: a piece of the arrangement whose middle is
/// within the resolution of an operand's boundary, and neither end proved clear of it, lies on
/// the side of that boundary its middle is proved on, more than `points` from it. Everything else (the crossings, vertices within the resolution of each
/// other made one, the tracing) is at `res`, so only a test [`boolean_with_sources`] answers
/// [`RegionBooleanError::Undecided`] is answered differently.
///
/// The pin cuts a profile along a bend's axis with its planar boolean at `1e-7`
/// (SolidCraft's `smlib_sweeps::halves_across`), deciding every piece at that band: a tip
/// past the axis wider than the zone has its stretch of the axis inside it by less than the
/// zone and is cut off there (PF4089).
///
/// # Errors
///
/// As [`boolean_with_sources`].
pub fn boolean_with_sources_points(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    (res, points): (Resolution, Resolution),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    arrange_boolean(a, b, op, (res, Some(points)), budget, stop, Ask::Sources)
}

/// What an entry asks of [`arrange_boolean`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ask {
    /// No cubic or Bézier.
    Exact,
    /// Cubics and Béziers as chords.
    Chorded,
    /// As `Chorded`, and the answer's sources.
    Sources,
}

/// [`arrange_in_order`] with the operands in an order of their own where the operation has none.
///
/// Where a vertex of each operand, or a curve of each, are within the resolution of each other
/// they are one in the answer, and it is the first operand's that stays. For a union, a common
/// part, an exclusive or and a merge the two operands are alike, so the one that goes first is
/// chosen by the shapes ([`goes_second`]) and not by the caller's order; the answer names the
/// operands as the caller gave them. The order of the regions in one operand still counts.
fn arrange_boolean(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    scales: (Resolution, Option<Resolution>),
    budget: &mut Budget,
    stop: &Stop,
    ask: Ask,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    let alike = op != RegionOp::Subtract && !a.is_empty() && !b.is_empty();
    if !alike || !goes_second(a, b, op, budget, stop)? {
        return arrange_in_order(a, b, op, scales, budget, stop, ask);
    }
    let mut out = arrange_in_order(b, a, op, scales, budget, stop, ask)?;
    for piece in &mut out {
        piece.left.reverse();
        let Some(sources) = &mut piece.sources else {
            continue;
        };
        for of in sources
            .outer
            .iter_mut()
            .chain(sources.holes.iter_mut().flatten())
        {
            for s in of.iter_mut() {
                s.operand = match s.operand {
                    Which::A => Which::B,
                    Which::B => Which::A,
                };
            }
            of.sort();
        }
    }
    Ok(out)
}

/// Whether `b` goes before `a` in an operation that treats them alike: the larger one goes
/// first, as the union of two discs on one centre is the larger, or in a common part the
/// smaller. Where their areas are the same number, the marks of their segments decide
/// ([`paid_measure`]); where those are the same too the caller's order stays.
fn goes_second(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, RegionBooleanError> {
    let (area_a, mark_a) = paid_measure(a, budget, stop)?;
    let (area_b, mark_b) = paid_measure(b, budget, stop)?;
    let by_area = match op {
        RegionOp::Intersect => area_a.total_cmp(&area_b),
        _ => area_b.total_cmp(&area_a),
    };
    Ok(by_area.then(mark_a.cmp(&mark_b)).is_gt())
}

/// The area of `rs`, and a mark of their segments: the sum of a hash of the numbers that define
/// each ([`segment_key`]), so it is the same in any order of the regions, loops and segments and
/// takes no sorting. Regions of the same segments have the same mark; those of others have
/// another but for a collision of 64 bits. Which mark is the lesser means nothing.
///
/// A unit for each segment and a look at the stop, loop by loop, before the loop's segments are
/// read.
fn paid_measure(
    rs: &[&Region],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, u64), RegionBooleanError> {
    let (mut area, mut mark) = (0.0, 0_u64);
    for r in rs {
        for l in core::iter::once(r.outer()).chain(r.holes()) {
            paid(l.segments().len(), budget, stop)?;
            area += l.signed_area();
            for seg in l.segments() {
                mark = mark.wrapping_add(mix(&segment_key(seg)));
            }
        }
    }
    Ok((area, mark))
}

/// A segment's kind and the numbers it is given by, as bits: equal for equal segments alone.
type SegmentKey = [u64; 1 + 2 * scx_profile::MAX_BEZIER_CTRL];

/// The key of one segment.
fn segment_key(seg: &Segment) -> SegmentKey {
    let mut key = [0; 1 + 2 * scx_profile::MAX_BEZIER_CTRL];
    let mut put = |kind: u64, of: &[f64]| {
        for (k, v) in key
            .iter_mut()
            .zip(core::iter::once(kind).chain(of.iter().map(|&x| key_bits(x))))
        {
            *k = v;
        }
    };
    match *seg {
        Segment::Line { start: p, end: q } => put(0, &[p.x, p.y, q.x, q.y]),
        Segment::Arc {
            centre: c,
            start: p,
            end: q,
            sense,
        } => put(1, &[c.x, c.y, p.x, p.y, q.x, q.y, sense.sign()]),
        Segment::Circle {
            centre: c,
            radius,
            seam,
            sense,
        } => put(2, &[c.x, c.y, radius, seam.x, seam.y, sense.sign()]),
        Segment::Ellipse {
            centre: c,
            major: m,
            ratio,
            start: p,
            end: q,
            sense,
        } => put(
            3,
            &[c.x, c.y, m.x, m.y, ratio, p.x, p.y, q.x, q.y, sense.sign()],
        ),
        Segment::Cubic {
            start: p,
            c1,
            c2,
            end: q,
        } => put(4, &[p.x, p.y, c1.x, c1.y, c2.x, c2.y, q.x, q.y]),
        Segment::Conic {
            start: p,
            apex: c,
            end: q,
            weight,
        } => put(5, &[p.x, p.y, c.x, c.y, q.x, q.y, weight]),
        Segment::Bezier(b) => {
            let mut of = [0.0; 2 * scx_profile::MAX_BEZIER_CTRL];
            let numbers = b.controls().iter().flat_map(|p| [p.x, p.y]);
            for (x, v) in of.iter_mut().zip(numbers) {
                *x = v;
            }
            put(6 + b.controls().len() as u64, &of);
        }
    }
    key
}

fn arrange_in_order(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    (res, points): (Resolution, Option<Resolution>),
    budget: &mut Budget,
    stop: &Stop,
    ask: Ask,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    // The operands' pinches (`Region::with_pinches`): the pin joins each into one loop
    // passing it twice (`p2::join_touching_loops`) and arranges that.
    let mut given: Vec<Point2> = a
        .iter()
        .chain(b)
        .flat_map(|r| r.pinches().iter().copied())
        .collect();
    given.sort_by(|p, q| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
    given.dedup();
    let chord = ask != Ask::Exact;
    let tracked = ask == Ask::Sources;
    let general = a.iter().chain(b).any(|r| {
        core::iter::once(r.outer())
            .chain(r.holes())
            .any(|l| l.segments().iter().any(chorded))
    });
    if general && !chord {
        return Err(RegionBooleanError::GeneralCurve);
    }
    let mut origins: Vec<Origin> = Vec::new();
    // For each segment of the chorded operands, the operand segment it was cut from, in
    // the order `atoms` reads them.
    let mut cut_from: Vec<u32> = Vec::new();
    let mut touches = Beside::default();
    let chorded: Option<[Vec<Region>; 2]> = if general {
        let mut piece = 0;
        let mut source = 0;
        // Each operand's even chord ends, which the other's curves are also cut at where
        // they pass within the zone of one (PF4070).
        let (ends_a, ends_b) = (ChordEnds::of(a, res), ChordEnds::of(b, res));
        // Each operand's lines read against the other, and its vertices read onto the
        // other's lines (PF4970).
        let (lines_a, moved_b) = read_lines(a, &ends_b, b, res);
        let (lines_b, moved_a) = read_lines(b, &ends_a, a, res);
        // Each operand's curves where they run beside a side of the other, in the order the
        // segments are numbered.
        touches = Beside::of(a, b, res, budget, stop)?;
        let mut one = |rs: &[&Region],
                       other: &ChordEnds,
                       read: Read<'_>|
         -> Result<Vec<Region>, RegionBooleanError> {
            rs.iter()
                .map(|r| {
                    let mut at = Chording {
                        piece: &mut piece,
                        origins: &mut origins,
                        source: &mut source,
                        cut_from: &mut cut_from,
                        beside: &touches.cuts,
                    };
                    chorded_region(r, res, (other, read), &mut at, budget, stop)
                })
                .collect()
        };
        let (ca, cb) = (
            one(a, &ends_b, (&lines_a, &moved_a))?,
            one(b, &ends_a, (&lines_b, &moved_b))?,
        );
        Some([ca, cb])
    } else {
        None
    };
    let sides = match &chorded {
        Some([ca, cb]) => Pair {
            a: ca.iter().collect(),
            b: cb.iter().collect(),
        },
        None => Pair {
            a: a.to_vec(),
            b: b.to_vec(),
        },
    };
    let atoms = atoms(&sides, chorded.is_some().then_some(cut_from.as_slice()));
    let pairs = across_regions(&atoms, &sides, res);
    // The operand segments drawn as chords, numbered as `cut_from` numbers them.
    let chord_srcs: BTreeSet<u32> = if chorded.is_some() {
        a.iter()
            .chain(b)
            .flat_map(|r| core::iter::once(r.outer()).chain(r.holes()))
            .flat_map(super::region::Loop::segments)
            .zip(0u32..)
            .filter_map(|(s, i)| self::chorded(s).then_some(i))
            .collect()
    } else {
        BTreeSet::new()
    };
    let mut cuts = cut_pairs(
        &atoms,
        &pairs,
        res,
        Touches::Crossings,
        &|_, _| None,
        &|p, q| !chord_srcs.contains(&p.src) && !chord_srcs.contains(&q.src),
        budget,
        stop,
    )?;
    touches.cut_sides(&atoms, res.zone().mm(), &mut cuts, budget, stop)?;
    // Each operand segment, in the order the atoms are numbered by.
    let table: Vec<SegmentSource> = if tracked {
        source_table(a, b)
    } else {
        Vec::new()
    };
    let arrangement = arrange(
        &atoms,
        &cuts,
        &sides,
        (res, points),
        (table.len(), chorded.is_some()),
    )?;
    let mut kept = select(&arrangement, op);
    if chorded.is_some() {
        for k in &mut kept {
            k.chord = k.curves.iter().any(|c| chord_srcs.contains(c));
        }
    }
    let loops = trace(&kept, Touches::Crossings, res.zone().mm(), &|_, _| None)?;
    // A loop passing a vertex of the arrangement twice is cut there, and the point is a pinch
    // of the answer: the pin's brep boolean keeps a face whose loops meet at one vertex
    // (an operand's pinch, or a tool touching the material at a point, PF4662).
    // Two loops traced apart that pass one vertex are the same answer read the other way (which
    // piece follows which at a tangent touch can hang on rounding), and pinch there as well.
    let (loops, repeats) = split_at_repeats(loops);
    given.extend(repeats);
    let mut pay = |units: usize| paid(units, budget, stop);
    given.extend(shared_vertices(&loops, &mut pay)?);
    given.sort_by(|p, q| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
    given.dedup();
    let built = regions(
        &loops,
        &single_exits(&kept),
        Unplaced::Refuse,
        Touches::Crossings,
        res,
        &|segs, _, breaks| {
            let segs = seamed(segs, a, b);
            if origins.is_empty() {
                Restored {
                    segs: segs.into_owned(),
                    from: None,
                }
            } else {
                exact_loop_on(
                    &segs,
                    &origins,
                    res.zone().mm(),
                    breaks,
                    Some(res.xsect().mm()),
                )
            }
        },
        &given,
        &mut pay,
    )
    .map_err(|e| match e {
        RegionBooleanError::Pinched => RegionBooleanError::Undecided,
        other => other,
    })?;
    let named = |loop_: &[Prov]| -> Vec<Vec<SegmentSource>> {
        loop_
            .iter()
            .map(|p| p.named(&table, &arrangement.pieces_of))
            .collect()
    };
    Ok(built
        .into_iter()
        .map(|b| RegionPiece {
            sources: tracked.then(|| {
                let mut loops = b.provs.iter();
                Sources {
                    outer: loops.next().map_or_else(Vec::new, |l| named(l)),
                    holes: loops.map(|l| named(l)).collect(),
                }
            }),
            region: b.region,
            left: [b.faces.a, b.faces.b],
            basis: general.then_some(CHORDED),
        })
        .collect())
}

/// The pairs of [`near_pairs`] whose two atoms are not of one region checked at a zone at
/// least `res`'s: the only pairs whose crossings can cut anything.
///
/// A [`Region`] is proved, at its resolution, to have no contact between two of its segments
/// other than the joints neighbours share (and its pinches), so two atoms of one region meet
/// only at their shared ends, which are already vertices of the arrangement, and no end of one
/// lies within the zone of the other. The pin's Boolean of two sheets (`boolean_2d`) likewise
/// intersects the edges of one face with those of the other, never a face's edges with each
/// other. Regions of one operand may overlap each other, so their pairs stay. A chorded
/// region is checked at `res` ([`chorded_region`]); a region checked at a finer zone than
/// `res` keeps its pairs, as a contact within `res` is not ruled out there.
fn across_regions(
    atoms: &[Atom],
    sides: &Pair<Vec<&Region>>,
    res: Resolution,
) -> Vec<(usize, usize)> {
    let zone = res.zone().mm();
    let checked: Pair<Vec<bool>> = Pair {
        a: sides
            .a
            .iter()
            .map(|r| r.resolution().zone().mm() >= zone)
            .collect(),
        b: sides
            .b
            .iter()
            .map(|r| r.resolution().zone().mm() >= zone)
            .collect(),
    };
    let one_region = |p: &Atom, q: &Atom| {
        p.side == q.side
            && p.face == q.face
            && checked.get(p.side).get(p.face).copied().unwrap_or(false)
    };
    near_pairs(atoms, zone)
        .into_iter()
        .filter(|&(i, j)| match (atoms.get(i), atoms.get(j)) {
            (Some(p), Some(q)) => !one_region(p, q),
            _ => true,
        })
        .collect()
}

/// `segs` with each whole circle seamed where the first operand circle on it (`a`'s, then
/// `b`'s; the same centre and radius, which the answer's circle copies from the operand's)
/// puts its seam: the trace that rebuilt it knows only its centre, radius and sense.
fn seamed<'s>(segs: &'s [Segment], a: &[&Region], b: &[&Region]) -> Cow<'s, [Segment]> {
    if !segs.iter().any(|s| matches!(s, Segment::Circle { .. })) {
        return Cow::Borrowed(segs);
    }
    let given = |c: Point2, r: f64| {
        a.iter()
            .chain(b)
            .flat_map(|g| core::iter::once(g.outer()).chain(g.holes()))
            .flat_map(super::region::Loop::segments)
            .find_map(|s| match *s {
                Segment::Circle {
                    centre,
                    radius,
                    seam,
                    ..
                } if centre == c && radius == r => Some(seam),
                _ => None,
            })
    };
    segs.iter()
        .map(|s| match *s {
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            } => given(centre, radius)
                .map_or(*s, |seam| Segment::circle_from(centre, radius, seam, sense)),
            other => other,
        })
        .collect::<Vec<_>>()
        .into()
}

/// Every segment of the operands as a [`SegmentSource`] (marked whole), in the order
/// [`atoms`] numbers them: `a`'s regions then `b`'s, each region's outer loop then its
/// holes, each loop's segments in order, each named by the segment given to [`Region::new`]
/// that it came from ([`crate::Loop::sources`]).
fn source_table(a: &[&Region], b: &[&Region]) -> Vec<SegmentSource> {
    let mut out = Vec::new();
    for (operand, rs) in [(Which::A, a), (Which::B, b)] {
        for (region, r) in rs.iter().enumerate() {
            let holes = r.holes().iter().enumerate();
            let loops = core::iter::once((LoopId::Outer, r.outer()))
                .chain(holes.map(|(h, l)| (LoopId::Hole(h), l)));
            for (in_loop, l) in loops {
                let given = l.sources();
                out.extend((0..l.segments().len()).map(|k| SegmentSource {
                    operand,
                    region,
                    in_loop,
                    segment: given.given_index(k).unwrap_or(k),
                    whole: true,
                }));
            }
        }
    }
    out
}

/// The pieces of a run of kept pieces that lie on each operand segment.
#[derive(Debug, Clone, Default)]
pub(crate) struct Prov {
    /// How many kept pieces the run has.
    len: usize,
    /// For each operand segment (by number) with a piece in the run, how many.
    counts: BTreeMap<u32, usize>,
    /// Whether the run's segment is one of several parts it was cut into.
    part: bool,
}

impl Prov {
    fn of(run: &[&Kept]) -> Self {
        let mut p = Self::default();
        for k in run {
            p.len += 1;
            for &s in &k.srcs {
                *p.counts.entry(s).or_default() += 1;
            }
        }
        p
    }

    /// The traced segments `m` names of `provs`, as one.
    fn made(provs: &[Self], m: Made) -> Self {
        let mut p = Self {
            part: m.part,
            ..Self::default()
        };
        let n = provs.len().max(1);
        for j in 0..m.count {
            if let Some(q) = provs.get((m.first + j) % n) {
                p.len += q.len;
                p.part |= q.part;
                for (&s, &c) in &q.counts {
                    *p.counts.entry(s).or_default() += c;
                }
            }
        }
        p
    }

    /// The operand segments, whole where every piece of the run lies on the segment and
    /// every piece of the segment is in the run. A segment its region holds as several
    /// ([`crate::SourceMap`]), neighbours in `table`, is one here, whole where all of them are.
    fn named(&self, table: &[SegmentSource], pieces_of: &[usize]) -> Vec<SegmentSource> {
        let mut out: Vec<SegmentSource> = Vec::with_capacity(self.counts.len());
        for &s in self.counts.keys() {
            let i = s as usize;
            let Some(&src) = table.get(i) else { continue };
            if out.last()
                == Some(&SegmentSource {
                    whole: false,
                    ..src
                })
                || out.last() == Some(&src)
            {
                continue;
            }
            let first = table
                .iter()
                .take(i)
                .rev()
                .take_while(|&&t| t == src)
                .count();
            let held = table.iter().enumerate().skip(i - first);
            let mut on = 0;
            let mut all = true;
            for (k, _) in held.take_while(|&(_, &t)| t == src) {
                let c = u32::try_from(k).ok().and_then(|k| self.counts.get(&k));
                on += c.copied().unwrap_or(0);
                all &= c.is_some() && c == pieces_of.get(k);
            }
            let whole = !self.part && all && on == self.len;
            out.push(SegmentSource { whole, ..src });
        }
        out
    }
}

/// Whether the arrangement cuts `seg` as chords: a cubic or a Bézier, or a hyperbola arc
/// whose control points are exactly collinear (no conic triangle to read it by; a region
/// keeps one only where it is not proved straight). Ellipse and other hyperbola arcs are
/// exact atoms. A route chosen up front by the segment's kind, not a fallback.
fn chorded(seg: &Segment) -> bool {
    match *seg {
        Segment::Cubic { .. } | Segment::Bezier(_) => true,
        Segment::Conic {
            start, apex, end, ..
        } => crate::cert::orient(start, apex, end) == 0,
        _ => false,
    }
}

/// One operand's lines as [`read_lines`] reads them, and its vertices moved onto the other's
/// lines.
type Read<'a> = (&'a LineCuts, &'a Moved);

/// The lines [`read_lines`] reads, by their ends' bits, with their cuts.
type LineCuts = BTreeMap<[u64; 4], Vec<Cut>>;

/// The vertices [`read_lines`] moves, by their bits, with where they move to.
type Moved = BTreeMap<[u64; 2], Point2>;

/// Where [`chorded_region`] records what it cuts: `piece` counts curves over both operands,
/// `source` operand segments; each chord's [`Origin`] and source segment are pushed.
struct Chording<'a> {
    piece: &'a mut usize,
    origins: &'a mut Vec<Origin>,
    source: &'a mut u32,
    cut_from: &'a mut Vec<u32>,
    /// The change of each operand segment's cuts beside the other operand's sides ([`Beside`]), by
    /// `source`.
    beside: &'a [beside::Change],
}

/// The even chord ends of one operand's chorded curves (`i / n` of each, ends included, as
/// [`spaced`] keeps them) and the ends of its other segments (its vertices), sorted by `x`, for
/// the other operand's curves to be cut at too. A vertex lying on the other operand's curve is
/// a vertex of that curve as well, as the pin's coplanar sheet Boolean puts a vertex lying
/// within its tolerance of an edge on that edge: a chord drawn past it would leave the vertex
/// off the chorded curve by the chord's sag (SolidCraft sc-911 G9 [43], a notch's straight
/// side 0.48 long between two points of a spline outline, its sag 1.8e-3, undecided).
///
/// Each end is marked with its curve (an index into [`ChordEnds::curves`]) where it is a chord
/// end of a chorded curve or a vertex of a line (PF4840; not of an arc): only those are read
/// onto the other operand's curve or line past the zone, up to [`Resolution::xsect`] ([`chord_cuts`]), and only
/// where the two curves are one curve all along ([`one_curve`]).
struct ChordEnds {
    ends: Vec<(Point2, Option<usize>)>,
    /// Each chorded curve and line with its [`samples`].
    curves: Vec<(Segment, Vec<Point2>)>,
    /// The middle of each line, with the line's index into [`ChordEnds::curves`], sorted by `x`
    /// ([`chord_cuts`] cuts a curve below a line deeper than the section tolerance, PF4874).
    mids: Vec<(Point2, usize)>,
}

/// The even cuts of the chorded curve `seg` ([`even_cuts`], [`chords`] of them) that
/// [`spaced`] keeps.
fn spaced_even(seg: &Segment, zone: f64) -> Vec<Cut> {
    spaced(seg, even_cuts(seg, chords(seg)), zone)
}

/// Where [`one_curve`] reads the chorded curve or line `seg` from its kept even cuts `kept`
/// ([`spaced_even`]; a line's two ends): their points, and the point halfway, by parameter,
/// between each two consecutive ones. The middles matter for a line (PF4840): its ends lie on
/// the curve it is a chord of, and only its middle can lie past the reach, a chord deeper than
/// the section tolerance bounding a sliver the pin keeps.
fn samples(seg: &Segment, kept: &[Cut]) -> Vec<Point2> {
    let mut out = Vec::with_capacity(2 * kept.len());
    for (k, &(s, p)) in kept.iter().enumerate() {
        if let Some(&(prev, _)) = k.checked_sub(1).and_then(|j| kept.get(j)) {
            out.push(at(seg, 0.5 * (prev + s)));
        }
        out.push(p);
    }
    out
}

impl ChordEnds {
    fn of(rs: &[&Region], res: Resolution) -> Self {
        let zone = res.zone().mm();
        let mut ends: Vec<(Point2, Option<usize>)> = Vec::new();
        let mut curves: Vec<(Segment, Vec<Point2>)> = Vec::new();
        let mut mids: Vec<(Point2, usize)> = Vec::new();
        for seg in rs
            .iter()
            .flat_map(|r| core::iter::once(r.outer()).chain(r.holes()))
            .flat_map(super::region::Loop::segments)
        {
            if chorded(seg) {
                let c = curves.len();
                let kept = spaced_even(seg, zone);
                ends.extend(kept.iter().map(|&(_, p)| (p, Some(c))));
                curves.push((*seg, samples(seg, &kept)));
            } else if let Segment::Line { start, end } = *seg {
                // A line's vertices are read past the zone too, as the ends of its one chord
                // (PF4840): the pin's whole-edge rule holds for any two edges.
                let c = curves.len();
                ends.extend([(start, Some(c)), (end, Some(c))]);
                let line = samples(seg, &[(0.0, start), (1.0, end)]);
                if let Some(&m) = line.get(1) {
                    mids.push((m, c));
                }
                curves.push((*seg, line));
            } else {
                ends.push((at(seg, 0.0), None));
            }
        }
        ends.sort_by(|(p, _), (q, _)| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
        mids.sort_by(|(p, _), (q, _)| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
        Self { ends, curves, mids }
    }

    /// Whether `p` is a vertex of the line [`ChordEnds::curves`] holds at `c`.
    fn line_vertex(&self, c: usize, p: Point2) -> bool {
        self.curves.get(c).is_some_and(
            |(s, _)| matches!(*s, Segment::Line { start, end } if start == p || end == p),
        )
    }

    /// The lines' middles within `b` (by `x`, then checked in `y`), each with its line.
    fn mids_within(&self, b: Extent2d) -> impl Iterator<Item = (Point2, &Segment)> + '_ {
        let from = self.mids.partition_point(|(p, _)| p.x < b.x_min());
        self.mids
            .get(from..)
            .unwrap_or(&[])
            .iter()
            .take_while(move |(p, _)| p.x <= b.x_max())
            .filter(move |(p, _)| p.y >= b.y_min() && p.y <= b.y_max())
            .filter_map(|&(p, c)| self.curves.get(c).map(|(line, _)| (p, line)))
    }

    /// Those within `b` (by `x`, then checked in `y`).
    fn within(&self, b: Extent2d) -> impl Iterator<Item = (Point2, Option<usize>)> + '_ {
        let from = self.ends.partition_point(|(p, _)| p.x < b.x_min());
        self.ends
            .get(from..)
            .unwrap_or(&[])
            .iter()
            .take_while(move |(p, _)| p.x <= b.x_max())
            .filter(move |(p, _)| p.y >= b.y_min() && p.y <= b.y_max())
            .copied()
    }
}

/// Whether the chorded curves or lines `p` and `q` (each with its [`samples`]) are one curve at
/// `overlap`: every sample of each whose foot on the other lies inside the other (not at one of
/// its ends) is within `overlap` of it. The pin's coplanar Boolean takes two edges as
/// one only as a whole: `boolean_2d` splits edges where a vertex or an isolated meet lies within
/// its tolerance of the other (`test_and_split_two_edges`, range solutions skipped), and edges
/// between the same two vertices are one (`common_edges`) only where they lie within the
/// tolerance all along; two curves that meet at their ends and part by more than that between
/// them bound a sliver (SolidCraft sc-911 G26 [45], PF4769: a refit 6e-6 farther out than the
/// cut-out at its ends, 2.07e-5 off it at the middle). Read at the chord ends and the chords'
/// middles, as the rest of the chord coincidence (sampled, [`Owed::ChordArrangement`]).
///
/// Either may be a line (PF4840, SolidCraft sc-911 G26 [45]: an elliptical cut-out drawn as
/// cubics and chord lines whose middles lie 1e-5 to 2e-5 inside the ellipse): its ends are its
/// one chord's. The middles matter there: a line's ends lie on the other's curve, and only its
/// middle can lie past the reach (a chord deeper than the section tolerance bounds a sliver the
/// pin keeps).
fn one_curve(p: (&Segment, &[Point2]), q: (&Segment, &[Point2]), overlap: f64) -> bool {
    let alongside = |samples: &[Point2], curve: &Segment| {
        samples.iter().all(|&e| match curve.closest_param(e) {
            Some(t) if t > 0.0 && t < 1.0 => dist(at(curve, t), e) <= overlap,
            Some(_) => true,
            None => false,
        })
    };
    alongside(p.1, q.0) && alongside(q.1, p.0)
}

/// A cut of a chorded curve: its parameter, and the point its chords meet at there: the
/// curve's own point, or the other operand's chord end, where the two curves are one curve
/// ([`chord_cuts`]). Each point is evaluated once, where the cut is made.
type Cut = (f64, Point2);

/// The `n + 1` even cuts of `seg`, `0` to `1`, each at the curve's own point.
fn even_cuts(seg: &Segment, n: usize) -> Vec<Cut> {
    (0..=n)
        .map(|i| {
            let s = i as f64 / n as f64;
            (s, at(seg, s))
        })
        .collect()
}

/// The chord ends of the chorded curve `seg` in `n` even chords, `0` to `1`, with the foot on
/// `seg` of each of the other operand's chord ends (`other`) that lies within the `zone` of it
/// and not within the zone of an even end (PF4070). Two operands that hold one curve, each
/// split and fitted its own way (a sheet's hole before and after a cut elsewhere, its pieces
/// within rounding of each other), are then cut at the same places: each chord of one has a
/// chord of the other between the same vertices, and the arrangement groups the two as one
/// piece as it does a shared line. Cut evenly only, the two chord chains cross each other
/// within the resolution all along the curve, and a piece's middle lies within the zone of
/// the other's chain, which no point test decides. The pin builds such operands as sheets and
/// finds the edges coincide (`boolean_2d`'s edge overlap); this is the same sampled reading, at
/// the chord ends, under [`Owed::ChordArrangement`]. A curve the other operand's chords only
/// cross gains a vertex where a chord end happens to lie within the zone of it.
///
/// Past the zone, up to [`Resolution::xsect`], the two curves are still one curve, as the pin's
/// `boolean_2d` takes two edges within its `xsect_tol_3d` as one (PF4746, SolidCraft sc-911
/// G26 [45]: a refit of an ellipse arc 3.9e-6 to 1.47e-5 outside the ellipse, which the pin
/// cuts away whole): a chord end of the other's curve (not a vertex of an arc) that
/// lies that near is a cut here too, and the chords meet at that end itself, off this curve
/// by at most the reach, so both operands' chords run through the same points and group as one
/// piece. One within the zone of an even end is left to that end; the other operand leaves
/// that end out of its own cuts by the same test, so the two keep one vertex within the zone.
/// Crossings and vertices stay decided at the resolution.
///
/// Lines take part as one chord (PF4840, SolidCraft sc-911 G26 [45]: an elliptical cut-out
/// drawn twice, each as cubics and chord lines whose middles lie 1e-5 to 2e-5 inside the
/// ellipse): a line's vertices are read onto the other's curve or line past the zone as chord
/// ends are, and `seg` may be a line (`n` 1), which [`chorded_region`] then draws as chords
/// through the other's ends wherever one lies along it. The pin's `test_and_split_two_edges`
/// splits any edge where a vertex of the other lies within its tolerance, and `common_edges`
/// takes any two edges between the same vertices within it all along as one.
///
/// `beside` is what changes beside a side of the other operand ([`Beside`]).
fn chord_cuts(
    seg: &Segment,
    n: usize,
    other: &ChordEnds,
    beside: Option<&beside::Change>,
    res: Resolution,
) -> Vec<Cut> {
    let zone = res.zone().mm();
    // The pin's edge overlap reach: its 2D Boolean (`boolean_2d` on sheets) takes two edges
    // within its kernel's `xsect_tol_3d` (`Tolerances::default`: twice the zone, whatever the
    // call's tolerance) of each other as one edge.
    let overlap = res.xsect().mm();
    let mut cuts: Vec<Cut> = even_cuts(seg, n);
    let even: Vec<Point2> = cuts.iter().map(|&(_, p)| p).collect();
    let Some(near) = seg.bounds().and_then(|b| b.expanded(overlap)) else {
        return cuts;
    };
    // Whether each of the other's curves met past the zone is one curve with `seg`, decided
    // once per curve. perf: a closest point per sample of each curve of the pair, once per
    // pair, where an end lies past the zone within the section tolerance: 2e6 instructions an op
    // on SolidCraft sc-911 G26 [45]'s operands (8.0e6 to 1.0e7, the answer unchanged); PF4840's
    // middles roughly double the samples, and lines take part (figures in docs/research/88).
    let mut one: Vec<(usize, bool)> = Vec::new();
    // `seg`'s own samples, from the even cuts' points, only once a curve is read.
    let mut own: Option<Vec<Point2>> = None;
    for (p, curve) in other.within(near) {
        let Some(t) = seg.closest_param(p) else {
            continue;
        };
        if t <= 0.0 || t >= 1.0 {
            continue;
        }
        let foot = at(seg, t);
        let d = dist(foot, p);
        if d <= zone {
            if even.iter().all(|&e| dist(e, foot) > zone) {
                cuts.push((t, foot));
            }
        } else if let Some(c) = curve
            && d <= overlap
            && even.iter().all(|&e| dist(e, p) > zone)
        {
            let is_one = if let Some(&(_, v)) = one.iter().find(|(k, _)| *k == c) {
                v
            } else {
                let own = own.get_or_insert_with(|| {
                    samples(
                        seg,
                        &spaced(seg, cuts.get(..=n).unwrap_or(&[]).to_vec(), zone),
                    )
                });
                let v = other
                    .curves
                    .get(c)
                    .is_some_and(|(q, ends)| one_curve((seg, own), (q, ends), overlap));
                one.push((c, v));
                v
            };
            if is_one {
                // A vertex of the other's line read onto this line is cut at its foot: the
                // line keeps its own geometry, and the vertex moves there ([`read_lines`],
                // PF4970).
                let onto_line = matches!(seg, Segment::Line { .. }) && other.line_vertex(c, p);
                cuts.push((t, if onto_line { foot } else { p }));
            }
        }
    }
    if n > 1 {
        below_lines(seg, n, other, near, res, &mut cuts);
    }
    if let Some(beside) = beside {
        let even = |i: usize| i as f64 / n as f64;
        cuts.retain(|&(s, _)| {
            beside
                .less
                .binary_search_by(|&i| even(i).total_cmp(&s))
                .is_err()
        });
        cuts.extend(&beside.more);
    }
    // At one parameter, the curve's own point wins (a vertex read onto the line, PF4970).
    cuts.sort_by(|x, y| {
        x.0.total_cmp(&y.0)
            .then_with(|| (x.1 != at(seg, x.0)).cmp(&(y.1 != at(seg, y.0))))
    });
    cuts.dedup_by(|x, y| x.0 == y.0);
    spaced(seg, cuts, zone)
}

/// Each line of `rs` read against the other operand's ends `other` ([`chord_cuts`], one
/// chord) where it is drawn through a point it reads past the zone, by the line's ends' bits;
/// and each vertex of the other's lines (`others`' segments) read onto one of those lines past
/// the zone, by its bits, with the foot on the line it moves to (PF4970). The pin's
/// `test_and_split_two_edges` splits an edge where a vertex of the other lies within its
/// tolerance and glues the two new vertices, each split edge keeping its own curve; two lines
/// that lie along each other (a chord line of one drawing straddling the other's joint of a
/// cubic and a chord line, SolidCraft-like sweep) are one edge between the two glued vertices,
/// and each keeps its own line beyond them. Drawn through the other's vertex instead, the line
/// would leave its geometry over the stretch before the vertex, and the chord there lies
/// within the section tolerance of the other's curve though the line does not, gluing a sliver
/// the pin keeps. The vertex moves to the foot (by less than [`Resolution::xsect`], as the
/// pin's glue moves it); a vertex an arc or a conic ends at stays. The first line that reads a
/// vertex moves it.
fn read_lines(
    rs: &[&Region],
    other: &ChordEnds,
    others: &[&Region],
    res: Resolution,
) -> (LineCuts, Moved) {
    let zone = res.zone().mm();
    let overlap = res.xsect().mm();
    let segs = |rs: &[&Region]| -> Vec<Segment> {
        rs.iter()
            .flat_map(|r| core::iter::once(r.outer()).chain(r.holes()))
            .flat_map(super::region::Loop::segments)
            .copied()
            .collect()
    };
    // The other's vertices an arc or a conic ends at: they stay.
    let fixed: BTreeSet<[u64; 2]> = segs(others)
        .iter()
        .filter(|s| !matches!(s, Segment::Line { .. }) && !chorded(s))
        .flat_map(|s| [point_key(s.start()), point_key(s.end())])
        .collect();
    let mut lines = BTreeMap::new();
    let mut moved = BTreeMap::new();
    for seg in segs(rs) {
        let Segment::Line { start, end } = seg else {
            continue;
        };
        let cuts = chord_cuts(&seg, 1, other, None, res);
        let mut read = false;
        for &(s, f) in cuts.iter().filter(|&&(s, _)| s > 0.0 && s < 1.0) {
            if f != at(&seg, s) {
                read = true;
                continue;
            }
            let Some(near) = Extent2d::from_point(f).and_then(|b| b.expanded(overlap)) else {
                continue;
            };
            for (p, c) in other.within(near) {
                if c.is_some_and(|c| other.line_vertex(c, p))
                    && dist(p, f) > zone
                    && !fixed.contains(&point_key(p))
                    && seg.closest_param(p).is_some_and(|t| at(&seg, t) == f)
                {
                    read = true;
                    moved.entry(point_key(p)).or_insert(f);
                }
            }
        }
        if read {
            lines.insert(line_key(start, end), cuts);
        }
    }
    (lines, moved)
}

/// The key of the point `p` in [`read_lines`]' moved vertices.
fn point_key(p: Point2) -> [u64; 2] {
    [p.x.to_bits(), p.y.to_bits()]
}

/// The key of the line from `a` to `b` in [`read_lines`]' lines.
fn line_key(a: Point2, b: Point2) -> [u64; 4] {
    [a.x.to_bits(), a.y.to_bits(), b.x.to_bits(), b.y.to_bits()]
}

/// Cuts of the chorded curve `seg` at its own point below the middle of each line of the
/// other operand (`other`) that leaves `seg` within the zone at an end and whose middle lies
/// past the section tolerance of it (PF4874). Such a line bounds a sliver with `seg` the pin
/// keeps: `boolean_2d` splits the curve where the line's end lies on it
/// (`test_and_split_two_edges`), and the two edges between the same vertices are not one
/// (`common_edges`), as they part by more than its `xsect_tol_3d`. Drawn by its even chords
/// only, `seg` is a chain whose sag (up to about `5e-5` on a cubic of an ellipse cell) is
/// larger than the sliver's depth: the chain runs between the line's ends within the zone of
/// its middle, which no point test decides. Cut below the middle too, the chain passes
/// through the curve's own point there, as deep as the sliver, and every piece of either has an
/// end or its middle clear of the other. A cut at the curve's own point moves no chord off the
/// curve: the answer's runs are the curve's (restored from the chords' [`Origin`]s). Sampled,
/// as the rest of the chord coincidence ([`Owed::ChordArrangement`]).
fn below_lines(
    seg: &Segment,
    n: usize,
    other: &ChordEnds,
    near: Extent2d,
    res: Resolution,
    cuts: &mut Vec<Cut>,
) {
    let zone = res.zone().mm();
    let overlap = res.xsect().mm();
    let on = |p: Point2| {
        seg.closest_param(p)
            .is_some_and(|t| dist(at(seg, t), p) <= zone)
    };
    let mut below: Vec<(&Segment, Cut)> = Vec::new();
    for (m, line) in other.mids_within(near) {
        let Some(t) = seg.closest_param(m) else {
            continue;
        };
        if t <= 0.0 || t >= 1.0 {
            continue;
        }
        let foot = at(seg, t);
        if dist(foot, m) > overlap && (on(line.start()) || on(line.end())) {
            below.push((line, (t, foot)));
        }
    }
    if below.is_empty() {
        return;
    }
    // An even cut of `seg` (the first `n + 1`) within the zone of such a line away from its
    // ends is left out: its vertex would glue the line to the curve there, cutting the sliver
    // short by a stretch the pin keeps (its curve has no vertex there).
    let near_line = |p: Point2| {
        below.iter().any(|(line, _)| {
            dist(p, line.start()) > zone
                && dist(p, line.end()) > zone
                && line
                    .closest_param(p)
                    .is_some_and(|u| dist(at(line, u), p) <= zone)
        })
    };
    let mut k = 0;
    cuts.retain(|&(s, p)| {
        k += 1;
        k > n + 1 || s <= 0.0 || s >= 1.0 || !near_line(p)
    });
    cuts.extend(below.iter().map(|&(_, c)| c));
}

/// The ascending cuts `cuts` of `seg` (from `0` to `1`) less each inner cut whose point lies
/// within the `zone` of the last cut kept or of the segment's end, so no chord is shorter
/// than the resolution (a chord that short is no segment of a region). A curve only a few
/// zones long (a sliver piece kept where a cut meets an outline a hair from its seam,
/// SolidCraft sc-911 G9 [43]) gets fewer chords than [`chords`] asks, down to one. Each cut
/// left out lies within the zone of a chord end kept, so the chords still pass within the zone
/// of every point the even cuts drew. Cuts no two of which lie within the zone are all kept.
fn spaced(seg: &Segment, cuts: Vec<Cut>, zone: f64) -> Vec<Cut> {
    let end = seg.end();
    let mut last = seg.start();
    let mut kept = Vec::with_capacity(cuts.len());
    for c in cuts {
        if c.0 <= 0.0 || c.0 >= 1.0 {
            kept.push(c);
            continue;
        }
        let p = c.1;
        if dist(p, last) > zone && dist(p, end) > zone {
            kept.push(c);
            last = p;
        }
    }
    kept
}

/// A segment of a loop as the chorded outline draws it: a curve by its chords, a line in the
/// pieces [`read_lines`] gives it, or as it is.
enum Drawn {
    /// The chords of a curve, between consecutive cuts, and how far at most dropped cuts
    /// ([`Drawn::drop_inner`]) have moved them from the chords first cut.
    Chords(VecDeque<Cut>, f64),
    /// A line through the other operand's points.
    Pieces(VecDeque<Cut>),
    /// The segment itself.
    Whole(Segment),
}

impl Drawn {
    /// The `k`th piece counted from the segment's start, or from its end when `back`.
    fn piece(&self, k: usize, back: bool) -> Option<Segment> {
        match self {
            Self::Chords(cuts, _) | Self::Pieces(cuts) => {
                let (near, far) = (nth(cuts, k, back)?, nth(cuts, k + 1, back)?);
                Some(Segment::line(near, far))
            }
            Self::Whole(seg) => (k == 0).then_some(*seg),
        }
    }

    /// The first vertex inside a curve from its start, or from its end when `back`.
    fn inner(&self, back: bool) -> Option<Point2> {
        match self {
            Self::Chords(cuts, _) if cuts.len() > 2 => nth(cuts, 1, back),
            _ => None,
        }
    }

    /// Drops the vertex [`Drawn::inner`] gives, if the chords stay within `zone` of the ones
    /// first cut; whether it did. First cut is as they are when [`clear_corners`] begins, after
    /// the cuts were spaced and the ends moved.
    ///
    /// The two chords at the vertex become one, which is as far from them as the vertex is from
    /// it, and no further: the sum of those distances bounds the whole move of the curve's
    /// chords, whichever end they were dropped at. Each distance and the sum are bounds from
    /// above ([`offset_bound`]), and a sum not proved within `zone` keeps the vertex.
    fn drop_inner(&mut self, back: bool, zone: f64) -> bool {
        let Self::Chords(cuts, moved) = self else {
            return false;
        };
        let ends = (nth(cuts, 0, back), nth(cuts, 1, back), nth(cuts, 2, back));
        let (Some(from), Some(p), Some(to)) = ends else {
            return false;
        };
        let after = Ivl::from(*moved).add_ulp(Ivl::from(offset_bound(p, from, to)));
        let within = after.hi <= zone;
        if !within {
            return false;
        }
        *moved = after.hi;
        // the end of the curve takes the vertex's place, and nothing else moves
        let n = cuts.len();
        if back {
            cuts.swap(n - 2, n - 1);
            cuts.pop_back();
        } else {
            cuts.swap(0, 1);
            cuts.pop_front();
        }
        true
    }
}

/// A bound from above on the distance from `p` to the segment from `a` to `b`: the distance to
/// one point of it, near the closest, in numbers taken from `a`, so that it is as good far from
/// the origin as near it. Infinite where nothing is proved.
fn offset_bound(p: Point2, a: Point2, b: Point2) -> f64 {
    let (along, to) = (b - a, p - a);
    let t = to.dot(along) / along.dot(along);
    // any point of the segment will do, so its place needs no proof
    let t = if t.is_nan() { 0.0 } else { t.clamp(0.0, 1.0) };
    let off = |p: f64, a: f64, b: f64| {
        let step = Ivl::from(t).mul_ulp(Ivl::difference(b, a));
        Ivl::difference(p, a).sub_ulp(step).square_ulp()
    };
    let d = off(p.x, a.x, b.x).add_ulp(off(p.y, a.y, b.y)).sqrt_ulp();
    if d.hi.is_nan() { f64::INFINITY } else { d.hi }
}

/// The `k`th of `cuts` from the front, or from the back.
fn nth(cuts: &VecDeque<Cut>, k: usize, back: bool) -> Option<Point2> {
    let k = if back {
        cuts.len().checked_sub(k + 1)?
    } else {
        k
    };
    cuts.get(k).map(|c| c.1)
}

/// Drops the chord ends next to each joint of the loop `drawn` that are within the resolution
/// of what is drawn on the joint's other side.
///
/// At a sharp corner a curve stays within the resolution of its neighbour for a while: for
/// about `zone / sin` of the angle between them. A chord end there makes the chord after it,
/// which is no neighbour of that segment, come within the resolution of it, and the chorded
/// outline is no region though the given one is. So the chord at a corner reaches past that
/// stretch. Both sides are measured as drawn, chord against chord, and lose a vertex in the
/// same round, so the loop run the other way is drawn alike.
///
/// Two units and a look at the stop for each vertex measured, before it is: it is measured
/// against two pieces at most. Each round but the last of a joint drops a vertex.
///
/// A curve's chords move by no more than the resolution in all ([`Drawn::drop_inner`]). Where
/// that is not enough the vertex stays, and the chorded outline is read as it is.
fn clear_corners(
    drawn: &mut [Drawn],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), RegionBooleanError> {
    let n = drawn.len();
    for after in 0..n {
        let before = (after + n - 1) % n;
        while let (Some(x), Some(y)) = (drawn.get(before), drawn.get(after)) {
            let mut near = |p: Option<Point2>, other: &Drawn, back: bool| {
                let Some(p) = p else {
                    return Ok(false);
                };
                paid(2, budget, stop)?;
                let close = (0..2)
                    .filter_map(|k| other.piece(k, back))
                    .any(|s| near_segment(p, &s, zone));
                Ok::<bool, RegionBooleanError>(close)
            };
            let drop_before = near(x.inner(true), y, false)?;
            let drop_after = near(y.inner(false), x, true)?;
            let mut dropped = false;
            if drop_before && let Some(x) = drawn.get_mut(before) {
                dropped |= x.drop_inner(true, zone);
            }
            if drop_after && let Some(y) = drawn.get_mut(after) {
                dropped |= y.drop_inner(false, zone);
            }
            if !dropped {
                break;
            }
        }
    }
    Ok(())
}

/// Whether `p` is not proved clear of `s` at `zone`, its box asked first.
fn near_segment(p: Point2, s: &Segment, zone: f64) -> bool {
    let far = s
        .bounds()
        .and_then(|b| b.expanded(2.0 * zone))
        .is_some_and(|b| p.x < b.x_min() || p.x > b.x_max() || p.y < b.y_min() || p.y > b.y_max());
    !far && !point_clear(p, &Shape::new(s), zone)
}

/// `r` with each cubic and Bézier drawn as chords ([`chord_cuts`]: evenly, and where the
/// other operand's chord ends `other` lie on it), each chord recorded in `rec.origins` under
/// the piece number of its curve.
fn chorded_region(
    r: &Region,
    res: Resolution,
    (other, (lines, moved)): (&ChordEnds, Read<'_>),
    rec: &mut Chording<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Region, RegionBooleanError> {
    // A vertex read onto a line of the other moves to its foot there ([`read_lines`]).
    let mv = |p: Point2| moved.get(&point_key(p)).copied().unwrap_or(p);
    let mut flat = |segs: &[Segment]| -> Result<Vec<Segment>, RegionBooleanError> {
        // Each segment as drawn, its ends moved.
        let mut drawn = Vec::with_capacity(segs.len());
        for (seg, source) in segs.iter().zip(*rec.source as usize..) {
            // A line the other operand's curve or line lies along past the zone (PF4840) is
            // drawn as chords through the other's chord ends and the feet of its vertices
            // ([`read_lines`]), as a chorded curve is, and kept so: no exact run is put back
            // over them (they are no curve's chords, and each lies within the section
            // tolerance of the line, as the pin's glued vertices move its edges). Elsewhere
            // it stays the one line, between its vertices as moved.
            let ends_moved = |mut cuts: Vec<Cut>| {
                if let Some(first) = cuts.first_mut() {
                    first.1 = mv(seg.start());
                }
                for c in cuts.iter_mut().skip(1).filter(|c| c.0 >= 1.0) {
                    c.1 = mv(c.1);
                }
                cuts
            };
            drawn.push(match *seg {
                Segment::Line { start, end } => match lines.get(&line_key(start, end)) {
                    Some(cuts) => Drawn::Pieces(ends_moved(cuts.clone()).into()),
                    None => Drawn::Whole(Segment::line(mv(start), mv(end))),
                },
                _ if chorded(seg) => {
                    let beside = rec.beside.get(source);
                    let cuts = chord_cuts(seg, chords(seg), other, beside, res);
                    Drawn::Chords(ends_moved(cuts).into(), 0.0)
                }
                _ => Drawn::Whole(*seg),
            });
        }
        clear_corners(&mut drawn, res.zone().mm(), budget, stop)?;
        let mut out = Vec::with_capacity(segs.len());
        for (seg, drawn) in segs.iter().zip(&drawn) {
            let before = out.len();
            match drawn {
                Drawn::Whole(s) => out.push(*s),
                Drawn::Pieces(cuts) => {
                    let to = cuts.iter().skip(1);
                    out.extend(cuts.iter().zip(to).map(|(a, b)| Segment::line(a.1, b.1)));
                }
                Drawn::Chords(cuts, _) => {
                    for (&(s0, from), &(s1, to)) in cuts.iter().zip(cuts.iter().skip(1)) {
                        out.push(Segment::line(from, to));
                        rec.origins.push(Origin::Chord {
                            piece: *rec.piece,
                            seg: *seg,
                            s0,
                            s1,
                            ends: [from, to],
                        });
                    }
                    *rec.piece += 1;
                }
            }
            rec.cut_from
                .extend((before..out.len()).map(|_| *rec.source));
            *rec.source += 1;
        }
        Ok(out)
    };
    let outer = flat(r.outer().segments())?;
    let holes = r
        .holes()
        .iter()
        .map(|h| flat(h.segments()))
        .collect::<Result<_, _>>()?;
    if r.pinches().is_empty() {
        Region::new(outer, holes, res)
    } else {
        Region::with_pinches(outer, holes, res)
    }
    .map_err(|_| RegionBooleanError::Undecided)
}

/// Whether `a` and `b` share area: their [`boolean_chorded`] intersection at `res` is not empty.
/// Regions that only touch, along a stretch of boundary or at a point, share none. The
/// pin's `regions_overlap` (LP3-C), which walked chords of the boundaries against a band
/// of `eps`, answered here by the certified arrangement: no band, and no undecided answer
/// for regions thinner than it.
///
/// # Errors
///
/// As [`boolean`]: [`RegionBooleanError::Undecided`] where a meet is not settled within
/// `res`, and the budget's and the stop's. With a cubic or a Bézier in either the
/// answer is read off chords of it ([`CHORDED`], owing [`Owed::ChordArrangement`]), which
/// this `bool` does not report: a caller that needs the basis calls [`boolean_chorded`].
pub fn regions_overlap(
    a: &Region,
    b: &Region,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, RegionBooleanError> {
    boolean_chorded(&[a], &[b], RegionOp::Intersect, res, budget, stop).map(|v| !v.is_empty())
}

impl Atom {
    /// `seg` as atoms of operand `which`, tagged with `index`; none for a cubic or a Bézier,
    /// which [`boolean`] refuses.
    #[must_use]
    pub fn split(seg: Segment, which: Which, index: usize) -> Vec<Self> {
        let mut out = Vec::new();
        split(seg, which, index, 0, &mut out);
        out
    }

    /// The operand the atom came from.
    #[must_use]
    pub const fn which(&self) -> Which {
        self.side
    }

    /// The index it was tagged with.
    #[must_use]
    pub const fn index(&self) -> usize {
        self.face
    }

    /// Its exact conic form.
    #[must_use]
    pub const fn conic(&self) -> &Conic {
        &self.conic
    }

    /// Its box.
    #[must_use]
    pub const fn bbox(&self) -> Bbox {
        self.bbox
    }

    /// Its two ends, in its direction.
    pub(crate) const fn ends(&self) -> (Point2, Point2) {
        (self.a, self.b)
    }

    /// The side of its carrier `q` is on, as a distance: from its line (positive on the
    /// left; the distance from its start where it has no length), or from its circle less
    /// the radius (positive outside). The pin's `side_of` (sketch `profiles.rs`).
    pub(crate) fn side_of(&self, q: Point2) -> f64 {
        match self.geo {
            Geo::Line => {
                let (dx, dy) = (self.b.x - self.a.x, self.b.y - self.a.y);
                let len = (dx * dx + dy * dy).sqrt();
                if len > 0.0 {
                    (dx * (q.y - self.a.y) - dy * (q.x - self.a.x)) / len
                } else {
                    dist(q, self.a)
                }
            }
            Geo::Arc { c, r, .. } => dist(q, c) - r,
            Geo::Ellipse {
                c, major, ratio, ..
            } => conic::ellipse_gap(c, major, ratio, q),
            Geo::Rational(h) => h.gap(q),
        }
    }

    /// The signed distance of `q` off its carrier, to first order, and the carrier's unit
    /// normal there (the gradient of that distance): from the closed forms of a line and a
    /// circle, and the first-order distance of an ellipse's or a hyperbola's implicit
    /// equation.
    pub(crate) fn gap(&self, q: Point2) -> (f64, (f64, f64)) {
        match self.geo {
            Geo::Line => {
                let (dx, dy) = (self.b.x - self.a.x, self.b.y - self.a.y);
                let len = fmath::hypot(dx, dy);
                (
                    (dx * (q.y - self.a.y) - dy * (q.x - self.a.x)) / len,
                    (-dy / len, dx / len),
                )
            }
            Geo::Arc { c, r, .. } => {
                let d = dist(q, c);
                (d - r, ((q.x - c.x) / d, (q.y - c.y) / d))
            }
            Geo::Ellipse {
                c, major, ratio, ..
            } => conic::ellipse_gap_normal(c, major, ratio, q),
            Geo::Rational(h) => h.gap_normal(q),
        }
    }

    /// The meet `at` of this atom and `q` moved onto both curves: the crossing nearest it,
    /// from the closed forms of two lines, a line and a circle, or two circles. A touch,
    /// which has no two roots, keeps `at`.
    #[must_use]
    pub fn polish(&self, q: &Self, at: Point2) -> Point2 {
        polish(self, q, at)
    }

    /// The meet `at` polished, then moved to an end of either atom where that end lies
    /// within `zone` of the other atom and so does the stretch between (its midpoint, to
    /// half of `zone`): at the resolution the two are one point, and the end is already a
    /// vertex. [`boolean`] places its meets so.
    #[must_use]
    pub fn settle(&self, q: &Self, at: Point2, zone: f64) -> Point2 {
        to_end(self, q, polish(self, q, at), zone)
    }

    /// The ends of either atom that lie within `zone` of the other, between its ends: where
    /// one curve ends on the other a rounding short of it, a place to cut both that the
    /// crossings need not find. [`boolean`] cuts at them too.
    #[must_use]
    pub fn ends_on(&self, q: &Self, zone: f64) -> Vec<Point2> {
        [(q, self.a), (q, self.b), (self, q.a), (self, q.b)]
            .into_iter()
            .filter(|&(atom, end)| lies_on(atom, end, zone))
            .map(|(_, end)| end)
            .collect()
    }
}

/// A value for each operand.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Pair<T> {
    pub(crate) a: T,
    pub(crate) b: T,
}

impl<T> Pair<T> {
    const fn get(&self, side: Which) -> &T {
        match side {
            Which::A => &self.a,
            Which::B => &self.b,
        }
    }

    const fn get_mut(&mut self, side: Which) -> &mut T {
        match side {
            Which::A => &mut self.a,
            Which::B => &mut self.b,
        }
    }
}

/// Adds the faces of `from` not yet in `into`.
pub(crate) fn merge_faces(into: &mut Pair<Vec<usize>>, from: &Pair<Vec<usize>>) {
    for side in BOTH {
        for &f in from.get(side) {
            let list = into.get_mut(side);
            if !list.contains(&f) {
                list.push(f);
            }
        }
    }
}

/// The curve an atom or a piece lies on, run its way.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Geo {
    Line,
    Arc {
        c: Point2,
        r: f64,
        ccw: bool,
    },
    /// The ellipse `c + major cos θ + ratio perp(major) sin θ` of a [`Segment::Ellipse`],
    /// run counter-clockwise (`θ` rising) where `ccw`.
    Ellipse {
        c: Point2,
        major: Vec2,
        ratio: f64,
        ccw: bool,
    },
    /// A [`Segment::Conic`]'s arc (one atom), run from its start (`t = 0`) to its end.
    Rational(Rq),
}

impl Geo {
    /// The same curve run the other way.
    pub(crate) const fn reversed(self) -> Self {
        match self {
            Self::Line => Self::Line,
            Self::Arc { c, r, ccw } => Self::Arc { c, r, ccw: !ccw },
            Self::Ellipse {
                c,
                major,
                ratio,
                ccw,
            } => Self::Ellipse {
                c,
                major,
                ratio,
                ccw: !ccw,
            },
            Self::Rational(q) => Self::Rational(q.reversed()),
        }
    }

    /// The same curve moved `dy` along `y`.
    pub(crate) fn moved_up(self, dy: f64) -> Self {
        let up = |p: Point2| Point2::new(p.x, p.y + dy);
        match self {
            Self::Line => Self::Line,
            Self::Arc { c, r, ccw } => Self::Arc { c: up(c), r, ccw },
            Self::Ellipse {
                c,
                major,
                ratio,
                ccw,
            } => Self::Ellipse {
                c: up(c),
                major,
                ratio,
                ccw,
            },
            Self::Rational(q) => Self::Rational(Rq {
                start: up(q.start),
                apex: up(q.apex),
                end: up(q.end),
                w: q.w,
            }),
        }
    }
}

/// A box by its corners.
#[derive(Debug, Clone, Copy)]
pub struct Bbox {
    /// The least corner.
    pub lo: Point2,
    /// The greatest corner.
    pub hi: Point2,
}

impl Bbox {
    fn of(points: &[Point2]) -> Self {
        let fold = |f: fn(f64, f64) -> f64, get: fn(&Point2) -> f64| {
            points.iter().map(get).reduce(f).unwrap_or(0.0)
        };
        Self {
            lo: Point2::new(fold(f64::min, |p| p.x), fold(f64::min, |p| p.y)),
            hi: Point2::new(fold(f64::max, |p| p.x), fold(f64::max, |p| p.y)),
        }
    }

    /// The least box holding both.
    pub(crate) fn join(&self, o: &Self) -> Self {
        Self {
            lo: Point2::new(self.lo.x.min(o.lo.x), self.lo.y.min(o.lo.y)),
            hi: Point2::new(self.hi.x.max(o.hi.x), self.hi.y.max(o.hi.y)),
        }
    }

    /// Whether `p` is more than `pad` outside the box along either axis.
    pub(crate) fn misses(&self, p: Point2, pad: f64) -> bool {
        p.x < self.lo.x - pad
            || p.x > self.hi.x + pad
            || p.y < self.lo.y - pad
            || p.y > self.hi.y + pad
    }

    /// Whether the boxes are more than `pad` apart along either axis.
    #[must_use]
    pub fn apart(&self, o: &Self, pad: f64) -> bool {
        self.lo.x > o.hi.x + pad
            || o.lo.x > self.hi.x + pad
            || self.lo.y > o.hi.y + pad
            || o.lo.y > self.hi.y + pad
    }
}

/// A piece of a quarter turn or less of one operand's loop segment, with its exact conic
/// form for [`crossings`] and its box: what the arrangement cuts and groups.
#[derive(Debug, Clone)]
pub struct Atom {
    side: Which,
    face: usize,
    /// The number of the operand segment it is a piece of ([`source_table`]'s order).
    src: u32,
    geo: Geo,
    a: Point2,
    b: Point2,
    conic: Conic,
    bbox: Bbox,
}

pub(crate) fn dist(p: Point2, q: Point2) -> f64 {
    let (dx, dy) = (p.x - q.x, p.y - q.y);
    (dx * dx + dy * dy).sqrt()
}

fn angle(c: Point2, p: Point2) -> f64 {
    fmath::atan2(p.y - c.y, p.x - c.x)
}

/// The counter-clockwise turn from `a` to `b` about `c`, in `(0, 2 pi]`.
pub(crate) fn turn(c: Point2, a: Point2, b: Point2) -> f64 {
    let t = (angle(c, b) - angle(c, a)).rem_euclid(TAU);
    if t <= 0.0 { TAU } else { t }
}

fn on(c: Point2, r: f64, ang: f64) -> Point2 {
    Point2::new(c.x + r * fmath::cos(ang), c.y + r * fmath::sin(ang))
}

/// The atoms of every segment of both sides, each numbered by its segment: in reading
/// order, or by `cut_from` (for each segment read, the operand segment it was cut from).
pub(crate) fn atoms(sides: &Pair<Vec<&Region>>, cut_from: Option<&[u32]>) -> Vec<Atom> {
    let mut out = Vec::new();
    let mut read: u32 = 0;
    for side in BOTH {
        for (face, p) in sides.get(side).iter().enumerate() {
            let loops = core::iter::once(p.outer()).chain(p.holes());
            for l in loops {
                for s in l.segments() {
                    let src =
                        cut_from.map_or(read, |c| c.get(read as usize).copied().unwrap_or(read));
                    split(*s, side, face, src, &mut out);
                    read += 1;
                }
            }
        }
    }
    out
}

fn split(seg: Segment, side: Which, face: usize, src: u32, out: &mut Vec<Atom>) {
    let piece = |geo: Geo, a: Point2, b: Point2, sweep: f64| {
        let (conic, bbox) = match geo {
            Geo::Line => (Conic::Line { start: a, end: b }, Bbox::of(&[a, b])),
            Geo::Ellipse {
                c, major, ratio, ..
            } => {
                // The circle's atom pushed through the ellipse's affine map, which is exact:
                // the half-sweep `h` about the middle `θ`, apex `c + (u cos m + v sin m) /
                // cos h`, weight `cos h`.
                let t0 = conic::ellipse_angle(c, major, ratio, a);
                let m = t0 + 0.5 * sweep;
                let h = 0.5 * sweep.abs();
                let w = fmath::cos(h);
                let mid = conic::ellipse_at(c, major, ratio, m);
                let apex = Point2::new(c.x + (mid.x - c.x) / w, c.y + (mid.y - c.y) / w);
                (
                    Conic::Conic {
                        start: a,
                        apex,
                        end: b,
                        weight: w,
                    },
                    Bbox::of(&[a, apex, b]),
                )
            }
            Geo::Rational(q) => (
                Conic::Conic {
                    start: q.start,
                    apex: q.apex,
                    end: q.end,
                    weight: q.w,
                },
                Bbox::of(&[q.start, q.apex, q.end]),
            ),
            Geo::Arc { c, r, ccw } => {
                let (lo, hi) = if ccw { (a, b) } else { (b, a) };
                let h = 0.5 * sweep;
                let m = angle(c, lo) + h;
                let w = fmath::cos(h);
                let apex = on(c, r / w, m);
                (
                    Conic::Conic {
                        start: lo,
                        apex,
                        end: hi,
                        weight: w,
                    },
                    Bbox::of(&[lo, apex, hi]),
                )
            }
        };
        Atom {
            side,
            face,
            src,
            geo,
            a,
            b,
            conic,
            bbox,
        }
    };
    match seg {
        Segment::Line { start, end } => out.push(piece(Geo::Line, start, end, 0.0)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let ccw = sense == Sense::Forward;
            let r = 0.5 * (dist(centre, start) + dist(centre, end));
            let total = if ccw {
                turn(centre, start, end)
            } else {
                turn(centre, end, start)
            };
            let n = ((total / FRAC_PI_2) - 1e-9).ceil().max(1.0) as usize;
            let a0 = angle(centre, start);
            let dir = if ccw { 1.0 } else { -1.0 };
            let at = |k: usize| {
                if k == 0 {
                    start
                } else if k == n {
                    end
                } else {
                    on(centre, r, a0 + dir * total * k as f64 / n as f64)
                }
            };
            for k in 0..n {
                let geo = Geo::Arc { c: centre, r, ccw };
                out.push(piece(geo, at(k), at(k + 1), total / n as f64));
            }
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            // its quarters from its seam, in its sense
            let d = if sense == Sense::Forward { 1.0 } else { -1.0 };
            let q = [
                circle_point(centre, seam, radius, 0.0),
                circle_point(centre, seam, 0.0, d * radius),
                circle_point(centre, seam, -radius, 0.0),
                circle_point(centre, seam, 0.0, -d * radius),
            ];
            let geo = Geo::Arc {
                c: centre,
                r: radius,
                ccw: sense == Sense::Forward,
            };
            for (from, to) in q.iter().zip(q.iter().cycle().skip(1)) {
                out.push(piece(geo, *from, *to, FRAC_PI_2));
            }
        }
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            ..
        } => {
            // Quarter turns or less of `θ`, as an arc's.
            let Some((t0, total)) = seg.ellipse_angles() else {
                return;
            };
            let ccw = total > 0.0;
            let n = ((total.abs() / FRAC_PI_2) - 1e-9).ceil().max(1.0) as usize;
            let at = |k: usize| {
                if k == 0 {
                    start
                } else if k == n {
                    end
                } else {
                    conic::ellipse_at(centre, major, ratio, t0 + total * k as f64 / n as f64)
                }
            };
            let geo = Geo::Ellipse {
                c: centre,
                major,
                ratio,
                ccw,
            };
            for k in 0..n {
                out.push(piece(geo, at(k), at(k + 1), total / n as f64));
            }
        }
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            // One atom: a hyperbola arc turns less than a half turn, inside its triangle.
            let q = Rq {
                start,
                apex,
                end,
                w: weight,
            };
            out.push(piece(Geo::Rational(q), start, end, 0.0));
        }
        // No atoms: [`boolean`] refuses an operand with one (`GeneralCurve`).
        Segment::Cubic { .. } | Segment::Bezier(_) => {}
    }
}

// ---------------------------------------------------------------------------------------
// Cuts.

/// Where each atom is cut, by atom: the points, from meets and shared stretches.
pub(crate) struct Cuts {
    pub(crate) at: BTreeMap<usize, Vec<Point2>>,
    /// The ends where a crossing was dropped or merged as sampling's (the `touch_at` test
    /// of [`cut`]): a chord there leaves along the curve it stands for, not along itself.
    pub(crate) touched: Vec<Point2>,
}

/// A conic's point at `t` (rational Bezier).
/// The point of a line or a rational quadratic at `t` in `[0, 1]`; the start for any other
/// curve.
#[must_use]
pub fn point_on(c: &Conic, t: f64) -> Point2 {
    match *c {
        Conic::Line { start, end } => Point2::new(
            start.x + (end.x - start.x) * t,
            start.y + (end.y - start.y) * t,
        ),
        Conic::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * weight, t * t);
            let w = b0 + b1 + b2;
            Point2::new(
                (b0 * start.x + b1 * apex.x + b2 * end.x) / w,
                (b0 * start.y + b1 * apex.y + b2 * end.y) / w,
            )
        }
        _ => start_of(c),
    }
}

fn start_of(c: &Conic) -> Point2 {
    match c {
        Conic::Line { start, .. } | Conic::Conic { start, .. } => *start,
        _ => Point2::new(0.0, 0.0),
    }
}

/// The meet `at` of two atoms moved onto both curves: the crossing nearest it, from the
/// closed forms of two lines, a line and a circle, or two circles. A touch, which has no
/// two roots, keeps the point the certified isolation gave.
fn polish(p: &Atom, q: &Atom, at: Point2) -> Point2 {
    let roots: Vec<Point2> = match (p.geo, q.geo) {
        (Geo::Line, Geo::Line) => {
            let (d, e) = (
                (p.b.x - p.a.x, p.b.y - p.a.y),
                (q.b.x - q.a.x, q.b.y - q.a.y),
            );
            let den = d.0 * e.1 - d.1 * e.0;
            if den == 0.0 {
                Vec::new()
            } else {
                let t = ((q.a.x - p.a.x) * e.1 - (q.a.y - p.a.y) * e.0) / den;
                vec![Point2::new(p.a.x + t * d.0, p.a.y + t * d.1)]
            }
        }
        (Geo::Line, Geo::Arc { c, r, .. }) => line_circle(p, c, r),
        (Geo::Arc { c, r, .. }, Geo::Line) => line_circle(q, c, r),
        (Geo::Line, Geo::Ellipse { .. } | Geo::Rational(_)) => line_conic(p, q),
        (Geo::Ellipse { .. } | Geo::Rational(_), Geo::Line) => line_conic(q, p),
        (Geo::Arc { c: c1, r: r1, .. }, Geo::Arc { c: c2, r: r2, .. }) => {
            let (dx, dy) = (c2.x - c1.x, c2.y - c1.y);
            let d = (dx * dx + dy * dy).sqrt();
            let along = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
            let h2 = r1 * r1 - along * along;
            if d == 0.0 || h2 < 0.0 {
                Vec::new()
            } else {
                let h = h2.sqrt();
                let (ux, uy) = (dx / d, dy / d);
                let m = (c1.x + along * ux, c1.y + along * uy);
                vec![
                    Point2::new(m.0 - h * uy, m.1 + h * ux),
                    Point2::new(m.0 + h * uy, m.1 - h * ux),
                ]
            }
        }
        // No closed form of two conics' meet: Newton on their implicit equations.
        (Geo::Arc { .. } | Geo::Ellipse { .. } | Geo::Rational(_), _) => {
            conic::newton_meet(|x| p.gap(x), |x| q.gap(x), at)
                .into_iter()
                .collect()
        }
    };
    roots
        .into_iter()
        .filter(|r| dist(*r, at) <= 1e-3)
        .min_by(|u, v| dist(*u, at).total_cmp(&dist(*v, at)))
        .unwrap_or(at)
}

/// Whether `e` lies within `zone` of atom `a`, between its ends. An atom's end there is a
/// vertex of the other: a curve that crosses a line a rounding before ending on it (an arc
/// tangent to it, `sqrt(2 r e)` away for an offset `e`) meets it at a point `2e-7` from its
/// end, and the stretch between is within the resolution of both. Cut at the end too, the
/// two atoms share that stretch as one piece, as a coincident one, rather than leave each
/// a sliver whose midpoint tests on the other.
pub(crate) fn lies_on(a: &Atom, e: Point2, zone: f64) -> bool {
    match a.geo {
        Geo::Line => {
            let t = param(a, e);
            let foot = Point2::new(a.a.x + t * (a.b.x - a.a.x), a.a.y + t * (a.b.y - a.a.y));
            (0.0..=1.0).contains(&t) && dist(foot, e) <= zone
        }
        Geo::Arc { c, r, .. } => (dist(c, e) - r).abs() <= zone && param(a, e) <= param(a, a.b),
        Geo::Ellipse {
            c, major, ratio, ..
        } => conic::ellipse_gap(c, major, ratio, e).abs() <= zone && param(a, e) <= param(a, a.b),
        Geo::Rational(q) => q.gap(e).abs() <= zone && q.within_ends(e),
    }
}

/// A meet moved to an end of either atom when the stretch between lies within the
/// resolution of the other atom: the end on it, and the stretch's midpoint within half of
/// `zone` (so a stretch of a line or an arc, its offset from the other near quadratic in
/// it, stays within `zone`). The two cuts are one point at the resolution, though further
/// apart than it; cut at both, they bound a hairline piece shared by the two atoms.
fn to_end(p: &Atom, q: &Atom, pt: Point2, zone: f64) -> Point2 {
    [(p, q, p.a), (p, q, p.b), (q, p, q.a), (q, p, q.b)]
        .into_iter()
        .filter(|&(own, other, e)| {
            lies_on(other, e, zone) && lies_on(other, mid(own.geo, pt, e), 0.5 * zone)
        })
        .map(|(_, _, e)| e)
        .min_by(|u, v| dist(*u, pt).total_cmp(&dist(*v, pt)))
        .unwrap_or(pt)
}

/// Where the line of atom `l` meets the conic of atom `k`: its control points' offsets
/// `d0, d1, d2` from the line give `(1-t)² d0 + 2 t (1-t) w d1 + t² d2 = 0`, a quadratic in
/// `t`.
fn line_conic(l: &Atom, k: &Atom) -> Vec<Point2> {
    let Conic::Conic {
        start,
        apex,
        end,
        weight,
    } = k.conic
    else {
        return Vec::new();
    };
    let (dx, dy) = (l.b.x - l.a.x, l.b.y - l.a.y);
    let off = |p: Point2| dx * (p.y - l.a.y) - dy * (p.x - l.a.x);
    let (d0, d1, d2) = (off(start), weight * off(apex), off(end));
    let (qa, qb, qc) = (d0 - 2.0 * d1 + d2, 2.0 * (d1 - d0), d0);
    let roots: Vec<f64> = if qa == 0.0 {
        if qb == 0.0 {
            Vec::new()
        } else {
            vec![-qc / qb]
        }
    } else {
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < 0.0 {
            Vec::new()
        } else {
            // the root without cancellation, and the other by the product
            let r = -0.5 * (qb + qb.signum() * disc.sqrt());
            let mut v = Vec::new();
            if r != 0.0 {
                v.push(qc / r);
            }
            v.push(r / qa);
            v
        }
    };
    roots
        .into_iter()
        .filter(|t| t.is_finite())
        .map(|t| point_on(&k.conic, t))
        .collect()
}

/// Where the line of atom `l` meets the circle about `c` of radius `r`.
fn line_circle(l: &Atom, c: Point2, r: f64) -> Vec<Point2> {
    let (dx, dy) = (l.b.x - l.a.x, l.b.y - l.a.y);
    let len2 = dx * dx + dy * dy;
    let t0 = ((c.x - l.a.x) * dx + (c.y - l.a.y) * dy) / len2;
    let foot = Point2::new(l.a.x + t0 * dx, l.a.y + t0 * dy);
    let off = dist(foot, c);
    let h2 = r * r - off * off;
    if h2 < 0.0 {
        return Vec::new();
    }
    let s = (h2 / len2).sqrt();
    vec![
        Point2::new(foot.x - s * dx, foot.y - s * dy),
        Point2::new(foot.x + s * dx, foot.y + s * dy),
    ]
}

/// How [`cut`] meets two curves tangent within the resolution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Touches {
    /// As the certified crossings give them: a touch whose two roots the arithmetic cannot
    /// separate is undecided, and one a rounding outside is no meet. The pairs [`cut_pairs`]
    /// is told are drawn, not chords, touch as with [`Touches::Decided`].
    Crossings,
    /// As one point of both curves where the gap between them is certified within the
    /// resolution ([`touch`]).
    Decided,
}

/// What a gap that is the zone to within rounding is.
#[derive(Clone, Copy, PartialEq, Eq)]
enum AtLimit {
    /// Refused by name, [`RegionBooleanError::TouchAtResolution`].
    Refuse,
    /// No touch: the certified crossings are asked. Exactly the zone is no touch either.
    Apart,
}

/// What a distance measured along `across` can be off by as the points `at` and the radius `r`
/// it is measured between are stored: a few units in the last places, each coordinate counted
/// by its part along `across` only. No `x` has a part in the distance to a level line, however
/// far from the origin it is.
fn stored(across: Vec2, at: &[Point2], r: f64) -> f64 {
    let most = |of: fn(&Point2) -> f64| at.iter().map(|p| of(p).abs()).fold(0.0, f64::max);
    let (x, y) = (across.x.abs(), across.y.abs());
    let len = fmath::hypot(x, y);
    scx_num::certified::gamma(16) * ((x * most(|p| p.x) + y * most(|p| p.y)) / len + r)
}

/// Whether two atoms, a line and an arc or two arcs, touch within `zone`: the sliver
/// between their carriers (a line and a circle, two circles) is certified no thicker than
/// `zone`, so their crossings, if any, are closer to that one point than the curves are
/// apart anywhere else nearby. Decided in closed form with outward-rounded intervals: the
/// distance from the circle's centre to the line less the radius, or the centres' distance
/// less the radii's sum or difference. `Ok(None)` where they do not touch (certified apart
/// by more than `zone`, a pair of lines, or circles about centres within `2 zone`, which the
/// crossings take as an overlap); `Ok(Some(point))` the touch, on the line (its foot from
/// the centre) or on the line of centres (between the two circles), so that the curves'
/// tangents there agree to rounding.
///
/// # Errors
///
/// [`RegionBooleanError::TouchAtResolution`] where the gap is `zone` to within rounding and
/// `at_limit` refuses it.
fn touch(
    p: &Atom,
    q: &Atom,
    zone: f64,
    at_limit: AtLimit,
) -> Result<Option<Point2>, RegionBooleanError> {
    let iv = Ivl::from;
    let abs = |x: Ivl| Ivl::new(x.mig(), x.mag());
    // Some(true) within the zone, Some(false) beyond it, None not certified. `rounded` is what
    // the stored coordinates leave open of the gap.
    let within = |g: Ivl, rounded: f64| {
        let g = abs(g);
        match at_limit {
            AtLimit::Apart => Some(g.hi + rounded < zone),
            AtLimit::Refuse if g.hi <= zone => Some(true),
            AtLimit::Refuse => (g.lo > zone).then_some(false),
        }
    };
    match (p.geo, q.geo) {
        (Geo::Line, Geo::Arc { c, r, .. }) | (Geo::Arc { c, r, .. }, Geo::Line) => {
            let l = if matches!(p.geo, Geo::Line) { p } else { q };
            let (dx, dy) = (iv(l.b.x) - iv(l.a.x), iv(l.b.y) - iv(l.a.y));
            let (wx, wy) = (iv(c.x) - iv(l.a.x), iv(c.y) - iv(l.a.y));
            let len = (dx * dx + dy * dy).sqrt();
            let off = abs(dx * wy - dy * wx) / len;
            match within(off - iv(r), stored((l.b - l.a).perp(), &[l.a, l.b, c], r)) {
                None => Err(RegionBooleanError::TouchAtResolution),
                Some(false) => Ok(None),
                Some(true) => {
                    let t = param(l, c);
                    Ok(Some(Point2::new(
                        l.a.x + t * (l.b.x - l.a.x),
                        l.a.y + t * (l.b.y - l.a.y),
                    )))
                }
            }
        }
        (Geo::Arc { c: c1, r: r1, .. }, Geo::Arc { c: c2, r: r2, .. }) => {
            let (ex, ey) = (iv(c2.x) - iv(c1.x), iv(c2.y) - iv(c1.y));
            let d = (ex * ex + ey * ey).sqrt();
            if d.lo <= 2.0 * zone {
                return Ok(None);
            }
            let rounded = stored(c2 - c1, &[c1, c2], r1 + r2);
            let outside = within(d - (iv(r1) + iv(r2)), rounded);
            let inside = within(d - abs(iv(r1) - iv(r2)), rounded);
            let along = match (outside, inside) {
                (None, _) | (_, None) => return Err(RegionBooleanError::TouchAtResolution),
                (Some(false), Some(false)) => return Ok(None),
                // The far side of the small circle from the large one's centre.
                (_, Some(true)) => {
                    if r1 >= r2 {
                        (r1, r2)
                    } else {
                        (-r1, -r2)
                    }
                }
                (Some(true), Some(false)) => (r1, -r2),
            };
            let n = dist(c1, c2);
            let (ux, uy) = ((c2.x - c1.x) / n, (c2.y - c1.y) / n);
            let (a, b) = (
                Point2::new(c1.x + along.0 * ux, c1.y + along.0 * uy),
                Point2::new(c2.x + along.1 * ux, c2.y + along.1 * uy),
            );
            Ok(Some(Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y))))
        }
        // Two lines; or an ellipse or a hyperbola arc, which only profiles' decided touches
        // could ask of, and they cut such arcs as chords first: it would fall to the
        // certified crossings.
        (Geo::Line, Geo::Line)
        | (Geo::Ellipse { .. } | Geo::Rational(_), _)
        | (_, Geo::Ellipse { .. } | Geo::Rational(_)) => Ok(None),
    }
}

/// A touch `t` of `p` and `q` moved onto an end of either that lies on the other within
/// `zone` and within the joint's reach of `t` ([`joint_reach`] at the larger radius), the
/// nearest such end; `t` where there is none (PF1464). From a tangency the two curves part
/// monotonically, so an end on the other curve bounds a stretch along which they stay within
/// `zone`: the touch and the joint are one meet, as the pin's sampling at its own tolerance
/// reads them, and no piece shorter than that reach is cut between them. (A circle touching
/// a cap's arc inside, 1.2e-4 from where the arc leaves its line: the sliver between is
/// about 1e-9 wide.)
fn at_end_near(p: &Atom, q: &Atom, t: Point2, zone: f64) -> Point2 {
    let r = |a: &Atom| match a.geo {
        Geo::Arc { r, .. } => r,
        _ => 0.0,
    };
    let reach = joint_reach(r(p).max(r(q)), zone);
    [(p.a, q), (p.b, q), (q.a, p), (q.b, p)]
        .into_iter()
        .filter(|&(e, other)| dist(e, t) <= reach && lies_on(other, e, zone))
        .map(|(e, _)| e)
        .min_by(|x, y| dist(*x, t).total_cmp(&dist(*y, t)))
        .unwrap_or(t)
}

/// How near, in resolutions, a crossing must be to the end a sampled chord touches at to be
/// kept (the pin's `tol * 100`, sketch `profiles.rs`).
pub(crate) const SAMPLED_NEAR: f64 = 100.0;

pub(crate) fn cut(
    atoms: &[Atom],
    res: Resolution,
    touches: Touches,
    touch_at: &dyn Fn(&Atom, &Atom) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cuts, RegionBooleanError> {
    let pairs = near_pairs(atoms, res.zone().mm());
    cut_pairs(
        atoms,
        &pairs,
        res,
        touches,
        touch_at,
        &|_, _| false,
        budget,
        stop,
    )
}

/// [`cut`] at the given pairs of atoms only. With [`Touches::Crossings`], a pair that `drawn`
/// names (both on the operands' own lines and arcs, neither a chord) touches as with
/// [`Touches::Decided`] all the same, but at the resolution to rounding, where the crossings are
/// asked: a circle that dips past a side by less than the resolution touches it, as a cubic does
/// ([`beside`]).
pub(crate) fn cut_pairs(
    atoms: &[Atom],
    pairs: &[(usize, usize)],
    res: Resolution,
    touches: Touches,
    touch_at: &dyn Fn(&Atom, &Atom) -> Option<Point2>,
    drawn: &dyn Fn(&Atom, &Atom) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cuts, RegionBooleanError> {
    let pad = res.zone().mm();
    let mut at: BTreeMap<usize, Vec<Point2>> = BTreeMap::new();
    let mut touched = Vec::new();
    for &(i, j) in pairs {
        let (Some(p), Some(q)) = (atoms.get(i), atoms.get(j)) else {
            continue;
        };
        let ends_on = |at: &mut BTreeMap<usize, Vec<Point2>>| {
            for (on, atom, end) in [(j, q, p.a), (j, q, p.b), (i, p, q.a), (i, p, q.b)] {
                // An end across a straight strip of width `pad` is a distinct vertex.
                // Do not add a cut on the far side at that end.
                if !lies_on(atom, end, pad) {
                    continue;
                }
                if touches == Touches::Crossings
                    && matches!((p.geo, q.geo), (Geo::Line, Geo::Line))
                    && end != atom.a
                    && end != atom.b
                    && point_clear(end, &Shape::new(&Segment::line(atom.a, atom.b)), pad)
                {
                    continue;
                }
                at.entry(on).or_default().push(end);
            }
        };
        let at_limit = match touches {
            Touches::Decided => Some(AtLimit::Refuse),
            Touches::Crossings => drawn(p, q).then_some(AtLimit::Apart),
        };
        if let Some(at_limit) = at_limit
            && let Some(pt) = touch(p, q, pad, at_limit)?
        {
            // The crossings, if any, are within the sliver: the touch stands for them.
            let pt = at_end_near(p, q, pt, pad);
            if lies_on(p, pt, pad) && lies_on(q, pt, pad) {
                at.entry(i).or_default().push(pt);
                at.entry(j).or_default().push(pt);
            }
            ends_on(&mut at);
            continue;
        }
        if one_circle(p.geo, q.geo, pad) {
            // Arcs of one circle at the resolution (PF2394): every point of either is within
            // `pad` of the other's circle, so they cross nowhere the arrangement can tell from
            // a touch, and their shared stretch is cut where an end of one lies on the other,
            // as `pieces` then groups the stretch as one curve (`same_curve`). The crossings
            // would halve such a stretch to the resolution: work in its length over the
            // resolution, which no answer needs.
            budget.charge(1).map_err(RegionBooleanError::Exhausted)?;
            stop.check().map_err(|_| RegionBooleanError::Stopped)?;
            ends_on(&mut at);
            continue;
        }
        let found = crossings(&p.conic, &q.conic, res, budget, stop).map_err(|e| match e {
            CrossError::Exhausted(x) => RegionBooleanError::Exhausted(x),
            CrossError::Stopped(_) => RegionBooleanError::Stopped,
            _ => RegionBooleanError::Undecided,
        })?;
        let mut meets: Vec<Point2> = found
            .meets
            .iter()
            .map(|m| to_end(p, q, polish(p, q, m.at), pad))
            .collect();
        if let Some(on) = touch_at(p, q) {
            // Crossings away from the end only sampling put there are none; two left next
            // to it are one touch.
            let near = SAMPLED_NEAR * pad;
            let found_n = meets.len();
            meets.retain(|m| dist(*m, on) <= near);
            if let [m, n] = meets[..]
                && dist(m, n) < near
            {
                meets = vec![Point2::new(0.5 * (m.x + n.x), 0.5 * (m.y + n.y))];
            }
            if meets.len() < found_n {
                touched.push(on);
            }
        }
        let ends = found
            .overlaps
            .iter()
            .flat_map(|o| o.a.map(|t| point_on(&p.conic, t)));
        for pt in meets.into_iter().chain(ends) {
            at.entry(i).or_default().push(pt);
            at.entry(j).or_default().push(pt);
        }
        ends_on(&mut at);
    }
    Ok(Cuts { at, touched })
}

/// The pairs `i < j` of atoms whose boxes are not `pad` apart (`Bbox::apart`), ascending:
/// the order the cuts are listed in, which numbers the vertices.
///
/// A box tree (`scx-algo`) finds them, as the pin's uniform grid did, instead of testing
/// every pair (a loop of n pieces was n^2 box tests). The tree's own test rounds otherwise,
/// so it is asked with `pad` grown by more than the rounding of any coordinate plus `pad`,
/// which can only add pairs, and each pair it gives is kept only if `apart` keeps it. Up to
/// `PAIR_SCAN_LIMIT` atoms, or with a box or pad that is not finite, every pair is tested,
/// as before.
pub(crate) fn near_pairs(atoms: &[Atom], pad: f64) -> Vec<(usize, usize)> {
    if atoms.len() <= PAIR_SCAN_LIMIT {
        return all_pairs(atoms.len())
            .filter(|&(i, j)| near(atoms, i, j, pad))
            .collect();
    }
    let reach = atoms
        .iter()
        .flat_map(|a| [a.bbox.lo.x, a.bbox.lo.y, a.bbox.hi.x, a.bbox.hi.y])
        .fold(pad.abs(), |m, v| m.max(v.abs()));
    let extents: Option<Vec<Extent2d>> = atoms
        .iter()
        .map(|a| Extent2d::from_bounds(a.bbox.lo.x, a.bbox.lo.y, a.bbox.hi.x, a.bbox.hi.y))
        .collect();
    let grown = pad + 8.0 * f64::EPSILON * (reach + f64::MIN_POSITIVE);
    let keep = |&(i, j): &(usize, usize)| near(atoms, i, j, pad);
    match extents {
        Some(e) if grown.is_finite() && reach.is_finite() => BoxTree::new(&e)
            .self_pairs(grown)
            .into_iter()
            .filter(keep)
            .collect(),
        _ => all_pairs(atoms.len()).filter(keep).collect(),
    }
}

/// Up to this many atoms testing every pair is cheaper than building the tree.
const PAIR_SCAN_LIMIT: usize = 64;

/// The pairs `i < j` below `n`, ascending.
fn all_pairs(n: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..n).flat_map(move |i| (i + 1..n).map(move |j| (i, j)))
}

/// Whether atoms `i` and `j` have boxes not `pad` apart.
fn near(atoms: &[Atom], i: usize, j: usize, pad: f64) -> bool {
    match (atoms.get(i), atoms.get(j)) {
        (Some(p), Some(q)) => !p.bbox.apart(&q.bbox, pad),
        _ => false,
    }
}

// ---------------------------------------------------------------------------------------
// The arrangement: vertices, pieces between cuts, and groups of pieces on one curve.

/// A vertex of the arrangement: its number and where it is.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Vtx {
    pub(crate) id: usize,
    pub(crate) at: Point2,
}

/// The vertices so far: a point within `tol` of one is that vertex (the earliest), else a
/// new one. An operand's own ends come first, so they name the vertices they sit at.
///
/// Past `SCAN_LIMIT` vertices they are also filed in a grid of square cells `2 tol` wide, so
/// a point looks only at the nine cells round its own instead of every vertex so far (a loop
/// of n pieces was n^2 distance tests). The answer is the vertex the scan in order would
/// give: a vertex within `tol` (as `dist` rounds it) is less than half a cell away on each
/// axis, so it lies in one of the nine cells, and of those found there the lowest number is
/// taken. A coordinate past `GRID_REACH` cells or not finite, or a zone that is not a
/// positive finite width, leaves the grid: such vertices are listed apart and always tested,
/// and such a point tests every vertex, as the scan does.
pub(crate) struct Vertices {
    reps: Vec<Point2>,
    tol: f64,
    /// In a region Boolean, two vertices a resolution apart can bound a side.
    keep_limit: bool,
    /// The vertices of each cell, filed once there are more than `SCAN_LIMIT` vertices.
    /// Only looked up, never walked, so a hash map (the fixed hash) holds them.
    grid: HashMap<(i64, i64), Vec<usize>, FixedState>,
    apart: Vec<usize>,
    /// The most vertices filed in one cell ([`Vertices::reads`]).
    crowd: usize,
}

/// Up to this many vertices the scan in order is cheaper than the grid.
const SCAN_LIMIT: usize = 64;

/// The largest cell number on either axis the grid files. Below it the quotient `x / 2 tol`
/// is rounded by under `2^-3`, which keeps a vertex within `tol` in a neighbouring cell.
const GRID_REACH: f64 = 1_125_899_906_842_624.0; // 2^50

impl Vertices {
    pub(crate) fn new(tol: f64) -> Self {
        Self {
            reps: Vec::new(),
            tol,
            keep_limit: false,
            grid: HashMap::with_hasher(FixedState),
            apart: Vec::new(),
            crowd: 0,
        }
    }

    /// At most how many vertices [`Vertices::find`] reads for `p`, and the cells it looks in:
    /// all of them up to `SCAN_LIMIT` or off the grid.
    pub(crate) fn reads(&self, p: Point2) -> u64 {
        let all = self.reps.len();
        let most = if all <= SCAN_LIMIT || self.cell(p).is_none() {
            all
        } else {
            9 + (9 * self.crowd + self.apart.len()).min(all)
        };
        most as u64
    }

    /// The cell holding `p`, or `None` when `p` or the zone is outside the grid.
    fn cell(&self, p: Point2) -> Option<(i64, i64)> {
        let width = 2.0 * self.tol;
        if !(width.is_finite() && width > 0.0) {
            return None;
        }
        let (u, v) = ((p.x / width).floor(), (p.y / width).floor());
        // `as` is exact here: both are whole and within 2^50.
        (u.abs() <= GRID_REACH && v.abs() <= GRID_REACH).then_some((u as i64, v as i64))
    }

    /// Files vertex `id` at `p` in the grid, or apart.
    fn file(&mut self, id: usize, p: Point2) {
        match self.cell(p) {
            Some(key) => {
                let ids = self.grid.entry(key).or_default();
                ids.push(id);
                self.crowd = self.crowd.max(ids.len());
            }
            None => self.apart.push(id),
        }
    }

    /// The earliest vertex within `tol` of `p` once the grid is filed.
    fn near_filed(&self, p: Point2) -> Option<usize> {
        let within = |id: &usize| self.reps.get(*id).is_some_and(|r| self.same(*r, p));
        let Some((u, v)) = self.cell(p) else {
            return (0..self.reps.len()).find(|id| within(id));
        };
        let mut best = self.apart.iter().copied().find(|id| within(id));
        for cu in u - 1..=u + 1 {
            for cv in v - 1..=v + 1 {
                let found = self
                    .grid
                    .get(&(cu, cv))
                    .and_then(|ids| ids.iter().copied().find(|id| within(id)));
                best = match (best, found) {
                    (Some(b), Some(f)) => Some(b.min(f)),
                    (b, f) => b.or(f),
                };
            }
        }
        best
    }

    fn same(&self, a: Point2, b: Point2) -> bool {
        if self.keep_limit {
            crate::cert::shorter(a, b, self.tol)
        } else {
            dist(a, b) <= self.tol
        }
    }

    /// The earliest vertex within `tol` of `p`.
    pub(crate) fn find(&self, p: Point2) -> Option<Vtx> {
        if self.reps.len() <= SCAN_LIMIT {
            self.reps
                .iter()
                .enumerate()
                .find(|(_, r)| self.same(**r, p))
                .map(|(id, at)| Vtx { id, at: *at })
        } else {
            self.near_filed(p)
                .and_then(|id| self.reps.get(id).map(|at| Vtx { id, at: *at }))
        }
    }

    /// The vertex at `p`: the earliest within `tol`, or a new one.
    pub(crate) fn of(&mut self, p: Point2) -> Vtx {
        self.find(p).unwrap_or_else(|| self.add(p))
    }

    /// A new vertex at `p`, however near another.
    pub(crate) fn add(&mut self, p: Point2) -> Vtx {
        let id = self.reps.len();
        self.reps.push(p);
        if id == SCAN_LIMIT {
            for k in 0..=id {
                if let Some(&q) = self.reps.get(k) {
                    self.file(k, q);
                }
            }
        } else if id > SCAN_LIMIT {
            self.file(id, p);
        }
        Vtx { id, at: p }
    }
}

/// A piece of an atom between two vertices.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Sub {
    pub(crate) geo: Geo,
    pub(crate) side: Which,
    pub(crate) face: usize,
    /// The operand segment its atom is a piece of.
    pub(crate) src: u32,
    pub(crate) from: Vtx,
    pub(crate) to: Vtx,
}

impl Sub {
    pub(crate) fn mid(&self) -> Point2 {
        mid(self.geo, self.from.at, self.to.at)
    }
}

/// Pieces on one curve between two vertices.
struct Group {
    from: Vtx,
    to: Vtx,
    geo: Geo,
    /// Per operand: the faces on the left and on the right of `from -> to`.
    left: Pair<Vec<usize>>,
    right: Pair<Vec<usize>>,
    /// The operand segments of its pieces, where sources are asked for.
    srcs: Vec<u32>,
    /// The operand segments of its pieces, least first, in a chorded boolean (empty
    /// otherwise): the curves it lies on, which [`ring`] reads for chords (PF4970).
    curves: Vec<u32>,
}

struct Arrangement {
    groups: Vec<Group>,
    /// For each operand segment, how many pieces it was cut into, where sources are asked
    /// for (empty otherwise).
    pieces_of: Vec<usize>,
}

/// The place along an atom of a point on it, increasing along the atom.
fn param(a: &Atom, p: Point2) -> f64 {
    place_along(a.geo, a.a, a.b, p)
}

/// The place of `p` along the piece of `geo` from `a` to `b`, increasing along it: the
/// fraction of a line, or the angle turned from `a` about an arc's centre.
pub(crate) fn place_along(geo: Geo, a: Point2, b: Point2, p: Point2) -> f64 {
    match geo {
        Geo::Line => {
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            ((p.x - a.x) * dx + (p.y - a.y) * dy) / (dx * dx + dy * dy)
        }
        Geo::Arc { c, ccw, .. } => {
            let d = angle(c, p) - angle(c, a);
            (if ccw { d } else { -d }).rem_euclid(TAU)
        }
        Geo::Ellipse {
            c,
            major,
            ratio,
            ccw,
        } => {
            let d =
                conic::ellipse_angle(c, major, ratio, p) - conic::ellipse_angle(c, major, ratio, a);
            (if ccw { d } else { -d }).rem_euclid(TAU)
        }
        Geo::Rational(q) => q.t_of(p) - q.t_of(a),
    }
}

/// The middle of the piece of `geo` from `p` to `q`, an arc under a half turn.
pub(crate) fn mid(geo: Geo, p: Point2, q: Point2) -> Point2 {
    match geo {
        Geo::Line => Point2::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y)),
        Geo::Arc { c, r, .. } => {
            let (ux, uy) = (p.x + q.x - 2.0 * c.x, p.y + q.y - 2.0 * c.y);
            let n = (ux * ux + uy * uy).sqrt();
            Point2::new(c.x + r * ux / n, c.y + r * uy / n)
        }
        Geo::Ellipse {
            c, major, ratio, ..
        } => conic::ellipse_mid(c, major, ratio, p, q),
        Geo::Rational(h) => h.at(0.5 * (h.t_of(p) + h.t_of(q))),
    }
}

/// The pieces of the atoms between cuts, grouped where several lie on one curve between the
/// same two vertices: each group is the pieces that coincide.
pub(crate) fn pieces(atoms: &[Atom], cuts: &Cuts, zone: f64) -> Vec<Vec<Sub>> {
    pieces_with(atoms, cuts, Vertices::new(zone))
}

fn pieces_with(atoms: &[Atom], cuts: &Cuts, mut verts: Vertices) -> Vec<Vec<Sub>> {
    let zone = verts.tol;
    let ends: Vec<(Vtx, Vtx)> = atoms
        .iter()
        .map(|a| (verts.of(a.a), verts.of(a.b)))
        .collect();
    let mut subs: Vec<Sub> = Vec::new();
    for (k, (a, &(start, end))) in atoms.iter().zip(&ends).enumerate() {
        let cuts_k = cuts.at.get(&k).map_or(&[][..], Vec::as_slice);
        let mut mids: Vec<(f64, Vtx)> = cuts_k
            .iter()
            .map(|&p| (param(a, p), verts.of(p)))
            .filter(|(_, v)| v.id != start.id && v.id != end.id)
            .collect();
        mids.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.id.cmp(&q.1.id)));
        let mut chain = vec![start];
        for (_, v) in mids {
            if chain.last().is_some_and(|l| l.id != v.id) {
                chain.push(v);
            }
        }
        if chain.last().is_some_and(|l| l.id != end.id) {
            chain.push(end);
        }
        for w in chain.windows(2) {
            if let [from, to] = *w {
                subs.push(Sub {
                    geo: a.geo,
                    side: a.side,
                    face: a.face,
                    src: a.src,
                    from,
                    to,
                });
            }
        }
    }
    // Group pieces on one curve: the same two vertices and the same midpoint.
    let mut by_ends: BTreeMap<(usize, usize), Vec<Vec<Sub>>> = BTreeMap::new();
    for sub in subs {
        let key = (sub.from.id.min(sub.to.id), sub.from.id.max(sub.to.id));
        let m = sub.mid();
        let list = by_ends.entry(key).or_default();
        match list
            .iter_mut()
            .find(|g| g.first().is_some_and(|r| dist(r.mid(), m) <= zone))
        {
            Some(g) => g.push(sub),
            None => list.push(vec![sub]),
        }
    }
    by_ends.into_values().flatten().collect()
}

/// The arrangement of the atoms' pieces; with `sources` operand segments (none: not asked),
/// each group's segments and each segment's piece count. A point test left on a boundary at
/// `res` is decided at `points` where given ([`boolean_with_sources_points`]).
fn arrange(
    atoms: &[Atom],
    cuts: &Cuts,
    sides: &Pair<Vec<&Region>>,
    (res, points): (Resolution, Option<Resolution>),
    (sources, curves): (usize, bool),
) -> Result<Arrangement, RegionBooleanError> {
    let zone = res.zone().mm();
    // Each region's box, from its atoms': a point outside it is outside the region.
    let mut boxes: Pair<Vec<Option<Bbox>>> = Pair {
        a: vec![None; sides.a.len()],
        b: vec![None; sides.b.len()],
    };
    for a in atoms {
        if let Some(slot) = boxes.get_mut(a.side).get_mut(a.face) {
            *slot = Some(slot.map_or(a.bbox, |b| b.join(&a.bbox)));
        }
    }
    let verts = Vertices {
        keep_limit: true,
        ..Vertices::new(zone)
    };
    let groups_of = pieces_with(atoms, cuts, verts);
    let mut groups = Vec::new();
    let mut pieces_of = vec![0; sources];
    for members in groups_of {
        let Some(rep) = members.first().copied() else {
            continue;
        };
        let mut g = Group {
            from: rep.from,
            to: rep.to,
            geo: rep.geo,
            left: Pair::default(),
            right: Pair::default(),
            srcs: Vec::new(),
            curves: Vec::new(),
        };
        if curves {
            for sub in &members {
                if let Err(at) = g.curves.binary_search(&sub.src) {
                    g.curves.insert(at, sub.src);
                }
            }
        }
        if sources > 0 {
            for sub in &members {
                if let Some(n) = pieces_of.get_mut(sub.src as usize) {
                    *n += 1;
                }
                if !g.srcs.contains(&sub.src) {
                    g.srcs.push(sub.src);
                }
            }
        }
        for sub in &members {
            let faces = if sub.from.id == g.from.id {
                g.left.get_mut(sub.side)
            } else {
                g.right.get_mut(sub.side)
            };
            if !faces.contains(&sub.face) {
                faces.push(sub.face);
            }
        }
        let m = rep.mid();
        // Every region whose boundary does not hold this piece is tested, those of a side
        // with members too: regions of one operand may overlap, and a piece of one region's
        // boundary inside another of the same operand is inside that operand.
        for side in BOTH {
            for (f, p) in sides.get(side).iter().enumerate() {
                if members.iter().any(|s| s.side == side && s.face == f) {
                    continue;
                }
                let far = boxes
                    .get(side)
                    .get(f)
                    .copied()
                    .flatten()
                    .is_some_and(|b| b.misses(m, zone));
                if far {
                    continue;
                }
                let read = |q| {
                    p.classify_band(q, p.resolution().zone().mm(), matches!(rep.geo, Geo::Line))
                };
                let at = match (read(m).map(|at| by_ends(&read, &rep, at)), points) {
                    (Ok(Place::Boundary), Some(fine)) => p.classify_within(m, fine.zone().mm()),
                    (at, _) => at,
                };
                match at {
                    Ok(Place::Inside) => {
                        g.left.get_mut(side).push(f);
                        g.right.get_mut(side).push(f);
                    }
                    Ok(Place::Outside) => {}
                    _ => {
                        return Err(RegionBooleanError::Undecided);
                    }
                }
            }
        }
        groups.push(g);
    }
    Ok(Arrangement { groups, pieces_of })
}

// ---------------------------------------------------------------------------------------
// Selection and tracing.

/// A kept piece: from `from` to `to` with the result on its left.
#[derive(Clone)]
pub(crate) struct Kept {
    pub(crate) from: Vtx,
    pub(crate) to: Vtx,
    pub(crate) geo: Geo,
    /// The faces of each operand on its left.
    pub(crate) faces: Pair<Vec<usize>>,
    /// The operand segments it lies on, where sources are asked for.
    pub(crate) srcs: Vec<u32>,
    /// The operand segments it lies on, least first, in a chorded boolean: its curves. A chord
    /// piece continues one curve only on the same ones (see [`ring`]); empty elsewhere.
    pub(crate) curves: Vec<u32>,
    /// Whether it lies on a chord of a chorded curve ([`chorded`]): it joins only pieces on
    /// the same curves (see [`ring`], PF4970).
    pub(crate) chord: bool,
}

/// Where piece `rep` lies against the other region. If its midpoint lies in the boundary
/// band, ask both ends by the same rule (PF2719). Every crossing of the piece's atom with
/// the boundary is a cut, so the piece crosses it nowhere between its ends. An end proved
/// clear is on the side the whole piece is. A piece as short as a little over the resolution
/// (an edge crossing another `1.4e-7` from its end, at `1e-7`) has its middle on the
/// boundary but an end clear inside. Ends proved on two sides, or neither proved clear,
/// leave it on the boundary (undecided).
fn by_ends(read: &impl Fn(Point2) -> Result<Place, PlanarError>, rep: &Sub, at: Place) -> Place {
    if at != Place::Boundary {
        return at;
    }
    let ends = [rep.from.at, rep.to.at].map(|e| read(e).ok());
    match ends {
        [Some(x), Some(y)] if x != Place::Boundary && y != Place::Boundary && x != y => {
            Place::Boundary
        }
        [Some(x), _] if x != Place::Boundary => x,
        [_, Some(y)] if y != Place::Boundary => y,
        _ => Place::Boundary,
    }
}

fn keeps(op: RegionOp, a: bool, b: bool) -> bool {
    match op {
        RegionOp::Union | RegionOp::Merge => a || b,
        RegionOp::Subtract => a && !b,
        RegionOp::Intersect => a && b,
        RegionOp::ExclusiveOr => a != b,
    }
}

/// The faces of each operand on one side, in order: the cell's label.
fn label(faces: &Pair<Vec<usize>>) -> Pair<Vec<usize>> {
    let mut l = faces.clone();
    l.a.sort_unstable();
    l.b.sort_unstable();
    l
}

fn select(arr: &Arrangement, op: RegionOp) -> Vec<Kept> {
    let mut out = Vec::new();
    for g in &arr.groups {
        let l = keeps(op, !g.left.a.is_empty(), !g.left.b.is_empty());
        let r = keeps(op, !g.right.a.is_empty(), !g.right.b.is_empty());
        let geo = |flip: bool| if flip { g.geo.reversed() } else { g.geo };
        let forward = || Kept {
            from: g.from,
            to: g.to,
            geo: geo(false),
            faces: g.left.clone(),
            srcs: g.srcs.clone(),
            curves: g.curves.clone(),
            chord: false,
        };
        let backward = || Kept {
            from: g.to,
            to: g.from,
            geo: geo(true),
            faces: g.right.clone(),
            srcs: g.srcs.clone(),
            curves: g.curves.clone(),
            chord: false,
        };
        if op == RegionOp::Merge {
            // A cell's boundary wherever the faces on the two sides differ: each covered
            // side keeps the stretch its own way.
            if label(&g.left) == label(&g.right) {
                continue;
            }
            if l {
                out.push(forward());
            }
            if r {
                out.push(backward());
            }
            continue;
        }
        if l == r {
            continue;
        }
        out.push(if l { forward() } else { backward() });
    }
    out
}

/// A kept piece's tangent angle and signed curvature at its start (`at_end` false) or end.
fn heading(k: &Kept, at_end: bool) -> (f64, f64) {
    let (p, q) = (k.from.at, k.to.at);
    match k.geo {
        Geo::Line => (fmath::atan2(q.y - p.y, q.x - p.x), 0.0),
        Geo::Arc { c, r, ccw } => {
            let u = if at_end { q } else { p };
            let (ux, uy) = (u.x - c.x, u.y - c.y);
            let t = if ccw { (-uy, ux) } else { (uy, -ux) };
            (fmath::atan2(t.1, t.0), if ccw { 1.0 / r } else { -1.0 / r })
        }
        Geo::Ellipse {
            c,
            major,
            ratio,
            ccw,
        } => conic::ellipse_heading(c, major, ratio, ccw, if at_end { q } else { p }),
        Geo::Rational(h) => h.heading(if at_end { q } else { p }),
    }
}

/// A piece's exact heading at its start or end, where it has one.
pub(crate) type HeadingAt<'a> = dyn Fn(&Kept, bool) -> Option<(f64, f64)> + 'a;

/// A loop's segments with their exact curves restored (given its segments, the faces of the
/// first operand on it, and the pinches a restored curve keeps a vertex at).
pub(crate) type ExactLoop<'a> = dyn Fn(&[Segment], &[usize], &[Point2]) -> Restored + 'a;

/// The traced loops: each a list of kept pieces, in order. `exact` gives a piece's heading
/// at its start or end (as [`heading`]) where its own geometry does not stand for the curve
/// (a chord at a sampled touch); `None` takes [`heading`].
///
/// At each vertex the loop takes the first clockwise turn from the way back. With decided
/// touches (`zone` the resolution's), pieces that [`leave_same_way`] count as one direction
/// and their curvature orders them, as the pin's `first_turn` (sketch `profiles.rs`): a
/// vertex merged within the zone tilts a tangent arc's heading by about the zone over its
/// radius, and the turn that tilt picked lost the regions where two arcs leave along one
/// line (PF1441).
pub(crate) fn trace<'k>(
    kept: &'k [Kept],
    touches: Touches,
    zone: f64,
    exact: &HeadingAt<'_>,
) -> Result<Vec<Vec<&'k Kept>>, RegionBooleanError> {
    let heading = |k: &Kept, at_end: bool| exact(k, at_end).unwrap_or_else(|| heading(k, at_end));
    let defect = || RegionBooleanError::Defect;
    let decided = touches == Touches::Decided;
    let mut out_of: BTreeMap<usize, Vec<(usize, &Kept)>> = BTreeMap::new();
    for (i, k) in kept.iter().enumerate() {
        out_of.entry(k.from.id).or_default().push((i, k));
    }
    let mut used: BTreeSet<usize> = BTreeSet::new();
    let mut loops = Vec::new();
    for (start, first) in kept.iter().enumerate() {
        if used.contains(&start) {
            continue;
        }
        let mut lp = vec![first];
        used.insert(start);
        let mut last = first;
        loop {
            let (tangent, bend) = heading(last, true);
            let back = tangent + PI;
            // The way back's own curvature: the incoming piece reversed.
            let bend_back = -bend;
            let cands = out_of.get(&last.to.id).ok_or_else(defect)?;
            // (index, piece, clockwise turn from the way back, curvature)
            let mut turns: Vec<(usize, &Kept, f64, f64)> = Vec::with_capacity(cands.len());
            for &(c, k) in cands {
                if used.contains(&c) && c != start {
                    continue;
                }
                let (theta, kappa) = heading(k, false);
                let mut cw = (back - theta).rem_euclid(TAU);
                let along_back = if decided {
                    leave_same_way(cw.min(TAU - cw), bend_back - kappa, along(last, k, zone))
                } else {
                    !(1e-9..=TAU - 1e-9).contains(&cw)
                };
                if along_back {
                    // Leaving along the way back: a piece bending right of the way back's
                    // own bend (a circle the incoming line touches, met from inside the
                    // turn) is the first met turning clockwise; one bending left, or the way
                    // back itself, the last.
                    let slack = 1e-12 * (1.0 + bend_back.abs());
                    cw = if decided && kappa < bend_back - slack {
                        0.0
                    } else {
                        TAU
                    };
                }
                turns.push((c, k, cw, kappa));
            }
            let best = if decided {
                // Of the first turns, the one bending most to the left; between equal bends
                // (two lines) the turns decide.
                let first = turns.iter().copied().min_by(|a, b| a.2.total_cmp(&b.2));
                turns
                    .iter()
                    .copied()
                    .filter(|t| {
                        first.is_some_and(|f| {
                            leave_same_way(t.2 - f.2, t.3 - f.3, along(t.1, f.1, zone))
                        })
                    })
                    .min_by(|a, b| b.3.total_cmp(&a.3).then(a.2.total_cmp(&b.2)))
            } else {
                let mut best: Option<(usize, &Kept, f64, f64)> = None;
                for t in turns {
                    let better = match best {
                        None => true,
                        Some((_, _, bcw, bk)) => {
                            t.2 < bcw - 1e-9 || ((t.2 - bcw).abs() <= 1e-9 && t.3 > bk)
                        }
                    };
                    if better {
                        best = Some(t);
                    }
                }
                best
            };
            let (next, k, _, _) = best.ok_or_else(defect)?;
            if next == start {
                break;
            }
            used.insert(next);
            lp.push(k);
            last = k;
        }
        loops.push(lp);
    }
    Ok(loops)
}

/// How far along two pieces meeting at a vertex their order is read: the shorter chord, and
/// no further than the joint's ambiguity at the larger radius of curvature ([`joint_reach`]), where the
/// pin reads it to its `TANGENT_JOIN_TOL`.
fn along(a: &Kept, b: &Kept, zone: f64) -> f64 {
    // The largest radius of curvature: an ellipse's `a^2 / b`; a hyperbola's arc is read to
    // its chord alone.
    let r = |k: &Kept| match k.geo {
        Geo::Arc { r, .. } => r,
        Geo::Line => 0.0,
        Geo::Ellipse { major, ratio, .. } => {
            let a = major.length();
            (a / ratio).max(a * ratio)
        }
        Geo::Rational(_) => f64::INFINITY,
    };
    let chord = |k: &Kept| dist(k.from.at, k.to.at);
    chord(a)
        .min(chord(b))
        .min(joint_reach(r(a).max(r(b)), zone))
}

/// Whether two pieces leaving one vertex `angle` radians apart, with curvatures `dk` apart,
/// leave it the same way, so that curvature orders them: the bend crosses them back within
/// `reach` ([`along`]), or their headings agree to the trace's own `1e-9`. The pin's
/// `leave_same_way` (sketch `profiles.rs`), its reach clamp read at the zone's joint reach
/// in place of its fixed `TANGENT_JOIN_TOL`, and its `TANGENT_ANGLE_TOL` floor at scx's
/// tie.
fn leave_same_way(angle: f64, dk: f64, reach: f64) -> bool {
    angle.abs() <= 1e-9_f64.max(dk.abs() * reach.max(0.0) * 0.5)
}

// ---------------------------------------------------------------------------------------
// Regions.

/// A result region with the faces of each operand on its boundary's left.
pub(crate) struct Built {
    pub(crate) region: Region,
    pub(crate) faces: Pair<Vec<usize>>,
    /// The faces on the left of the outer loop, and of each hole (in the region's order).
    pub(crate) outer_faces: Pair<Vec<usize>>,
    pub(crate) hole_faces: Vec<Pair<Vec<usize>>>,
    /// For each loop of `region` (the outer first) and each of its segments, the run of
    /// kept pieces it was made from, where the pieces carry sources (empty otherwise).
    pub(crate) provs: Vec<Vec<Prov>>,
}

/// Whether two arcs lie on one circle to within `zone` everywhere, in either sense: their
/// centres' distance and radii's difference together within it (a point of either circle
/// is then within `zone` of the other).
fn one_circle(a: Geo, b: Geo, zone: f64) -> bool {
    match (a, b) {
        (Geo::Arc { c: c1, r: r1, .. }, Geo::Arc { c: c2, r: r2, .. }) => {
            dist(c1, c2) + (r1 - r2).abs() <= zone
        }
        _ => false,
    }
}

/// Whether the line piece `pb`, from the end of the line piece `pa`, continues it as one line
/// at `zone`, as the pin's planar boolean joins two straight edges at a vertex nothing else
/// meets (`remove_topological`: `is_topological_vertex`, then `prepare_vertex_join`): the
/// two run the same way to within the parallel angle (`SM_ANG_TOL_DEG`,
/// [`PARALLEL_ANGLE_RAD`]), and the shorter's far end lies within `zone` of the longer's line
/// (the surviving edge's line extended over the deleted, shorter one, its far vertex within
/// the edges' tolerance of it). The pin's other join, the two lines' copies made one B-spline
/// whose knot at the vertex is removed at a thousandth of that tolerance, adds nothing for
/// lines: the vertex is at least half as far from the joined chord as the shorter's far end is
/// from the longer's line. Two lines it does not join keep their vertex, as the pin keeps the
/// B-spline's two spans. The region boolean then traces the two kept pieces, where nothing
/// else meets their shared vertex, as one segment from `pa`'s start to `pb`'s end, moving
/// that vertex by up to the zone (PF4409: a caller that records what it removes asks this
/// before the cut; PF4453).
pub fn line_continues(pa: (Point2, Point2), pb: (Point2, Point2), zone: f64) -> bool {
    let (dx, dy) = (pa.1.x - pa.0.x, pa.1.y - pa.0.y);
    let (ex, ey) = (pb.1.x - pb.0.x, pb.1.y - pb.0.y);
    let (la, lb) = (fmath::hypot(dx, dy), fmath::hypot(ex, ey));
    // the turn between their directions, within the pin's angle and running the same way
    let cross = dx * ey - dy * ex;
    let dot = dx * ex + dy * ey;
    let same_way = dot > 0.0 && cross.abs() <= fmath::tan(PARALLEL_ANGLE_RAD) * dot;
    // the shorter's far end from the longer's line (the pin deletes the shorter edge)
    let off = if lb < la {
        (cross / la).abs()
    } else {
        (cross / lb).abs()
    };
    same_way && off <= zone
}

fn same_curve(a: Geo, b: Geo, pa: (Point2, Point2), pb: (Point2, Point2), zone: f64) -> bool {
    match (a, b) {
        (Geo::Line, Geo::Line) => line_continues(pa, pb, zone),
        (
            Geo::Arc {
                c: c1,
                r: r1,
                ccw: w1,
            },
            Geo::Arc {
                c: c2,
                r: r2,
                ccw: w2,
            },
        ) => w1 == w2 && dist(c1, c2) <= zone && (r1 - r2).abs() <= zone,
        (
            Geo::Ellipse {
                c: c1,
                major: m1,
                ratio: r1,
                ccw: w1,
            },
            Geo::Ellipse {
                c: c2,
                major: m2,
                ratio: r2,
                ccw: w2,
            },
        ) => conic::same_ellipse((c1, m1, r1, w1), (c2, m2, r2, w2), zone),
        // Pieces of one hyperbola atom, run its way.
        (Geo::Rational(h1), Geo::Rational(h2)) => h1 == h2,
        _ => false,
    }
}

pub(crate) fn segment_of(geo: Geo, p: Point2, q: Point2) -> Segment {
    match geo {
        Geo::Line => Segment::line(p, q),
        Geo::Arc { c, ccw, .. } => {
            Segment::arc(c, p, q, if ccw { Sense::Forward } else { Sense::Reversed })
        }
        Geo::Ellipse {
            c,
            major,
            ratio,
            ccw,
        } => Segment::ellipse(
            c,
            major,
            ratio,
            [p, q],
            if ccw { Sense::Forward } else { Sense::Reversed },
        ),
        Geo::Rational(h) => h.piece(p, q),
    }
}

/// The signed area a traced loop encloses, the circular segments included.
fn loop_area(segs: &[Segment]) -> f64 {
    let mut a = 0.0;
    for s in segs {
        match *s {
            Segment::Line { start, end } => a += 0.5 * (start.x * end.y - end.x * start.y),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                a += 0.5 * (start.x * end.y - end.x * start.y);
                let r = 0.5 * (dist(centre, start) + dist(centre, end));
                let (phi, sign) = if sense == Sense::Forward {
                    (turn(centre, start, end), 1.0)
                } else {
                    (turn(centre, end, start), -1.0)
                };
                a += sign * 0.5 * r * r * (phi - fmath::sin(phi));
            }
            Segment::Circle { radius, sense, .. } => {
                a += sense.sign() * PI * radius * radius;
            }
            Segment::Ellipse { .. }
            | Segment::Cubic { .. }
            | Segment::Conic { .. }
            | Segment::Bezier(_) => {
                a += crate::general::area_term(s, Point2::new(0.0, 0.0)).0;
            }
        }
    }
    a
}

fn probe(s: &Segment) -> Point2 {
    match *s {
        Segment::Line { start, end } => {
            Point2::new(0.5 * (start.x + end.x), 0.5 * (start.y + end.y))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = 0.5 * (dist(centre, start) + dist(centre, end));
            let phi = if sense == Sense::Forward {
                turn(centre, start, end)
            } else {
                turn(centre, end, start)
            };
            let a0 = angle(centre, start);
            on(centre, r, a0 + sense.sign() * 0.5 * phi)
        }
        Segment::Circle { centre, radius, .. } => Point2::new(centre.x + radius, centre.y),
        Segment::Ellipse { .. }
        | Segment::Cubic { .. }
        | Segment::Conic { .. }
        | Segment::Bezier(_) => crate::general::Param::of(s).at(0.5),
    }
}

/// A traced loop as segments, with the faces on its left.
pub(crate) struct Ring {
    pub(crate) segs: Vec<Segment>,
    pub(crate) faces: Pair<Vec<usize>>,
    pub(crate) area: f64,
    /// For each segment, its run of kept pieces, where they carry sources (empty otherwise).
    pub(crate) provs: Vec<Prov>,
}

pub(crate) fn ring(
    lp: &[&Kept],
    through: &BTreeSet<usize>,
    touches: Touches,
    zone: f64,
    pinched: &[Point2],
) -> Result<Ring, RegionBooleanError> {
    let defect = || RegionBooleanError::Defect;
    let n = lp.len();
    // Whether each piece continues the one before it (cyclically) as one curve: by shape,
    // whatever operand segments the two were cut from, at a vertex `through` (nothing else
    // of the answer ends there). Where the answer runs from one operand's arc onto another
    // arc of the same circle, a user sees one arc, and gets one (Brett 12-16, PF4958). The
    // pin keeps a vertex between two segments' curves there (`vertex::is_topological_vertex`
    // joins edges other than lines only at one parameter of one curve):
    // docs/12 bug:planar-boolean-keeps-a-vertex-between-arcs-of-one-circle. A chord of a
    // chorded curve ([`Kept::chord`]) joins only a piece on the same curves: otherwise a cubic's
    // chord, a line and another cubic's chord whose vertices lie within the zone of one line
    // merge into one straight segment, and the exact restore cannot put the cubics back
    // (PF4970).
    let joined: Vec<bool> = lp
        .iter()
        .zip(lp.iter().cycle().skip(n.saturating_sub(1)))
        .map(|(cur, prev)| {
            through.contains(&cur.from.id)
                && ((!cur.chord && !prev.chord) || prev.curves == cur.curves)
                && same_curve(
                    prev.geo,
                    cur.geo,
                    (prev.from.at, prev.to.at),
                    (cur.from.at, cur.to.at),
                    zone,
                )
        })
        .collect();
    let mut faces: Pair<Vec<usize>> = Pair::default();
    for k in lp {
        merge_faces(&mut faces, &k.faces);
    }
    let tracked = lp.iter().any(|k| !k.srcs.is_empty());
    // One curve all the way round: a whole circle. With decided touches (profiles), also one
    // broken only where it meets another curve at one point; the region boolean keeps such a
    // loop to the runs below (one curve throughout: a degenerate arc, so undecided; several
    // curves: a segment per curve), but where that point is a pinch (`pinched`): the circle
    // meets another loop there.
    let one_break = |i: usize| {
        joined.iter().filter(|j| !**j).count() == 1
            && (touches == Touches::Decided
                || lp.get(i).is_some_and(|k| pinched.contains(&k.from.at)))
    };
    let Some(first) = joined.iter().position(|j| !j).filter(|&i| !one_break(i)) else {
        let (segs, provs) = match lp.first().map(|k| k.geo) {
            Some(Geo::Arc { c, r, ccw }) => {
                let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                let provs = if tracked {
                    vec![Prov::of(lp)]
                } else {
                    Vec::new()
                };
                (vec![Segment::circle(c, r, sense)], provs)
            }
            Some(geo @ Geo::Ellipse { .. }) => {
                // A whole ellipse is two arcs ([`Segment::Ellipse`]): split at the loop's
                // first vertex and at the vertex half its pieces on (an ellipse's loop has
                // four atoms or more, each a quarter turn or less).
                let half = n / 2;
                let (Some(head), Some(mid)) = (lp.first(), lp.get(half)) else {
                    return Err(defect());
                };
                if half == 0 {
                    return Err(defect());
                }
                let segs = vec![
                    segment_of(geo, head.from.at, mid.from.at),
                    segment_of(geo, mid.from.at, head.from.at),
                ];
                let provs = if tracked {
                    let (x, y) = lp.split_at(half);
                    vec![Prov::of(x), Prov::of(y)]
                } else {
                    Vec::new()
                };
                (segs, provs)
            }
            _ => return Err(defect()),
        };
        let area = loop_area(&segs);
        return Ok(Ring {
            segs,
            faces,
            area,
            provs,
        });
    };
    let mut runs: Vec<Vec<&Kept>> = Vec::new();
    for (k, &j) in lp.iter().zip(&joined).cycle().skip(first).take(n) {
        match runs.last_mut() {
            Some(run) if j && stays_straight(run, k, zone) => run.push(k),
            _ => runs.push(vec![k]),
        }
    }
    let mut segs = Vec::with_capacity(runs.len());
    let mut provs = Vec::new();
    for run in &runs {
        let (Some(head), Some(tail)) = (run.first(), run.last()) else {
            return Err(defect());
        };
        if touches == Touches::Decided && head.from.id == tail.to.id && run.len() > 1 {
            // A whole circle passed through once at a touch (a pinched loop): two arcs, so
            // that no segment closes on itself.
            let half = run.len() / 2;
            let mid = run.get(half).ok_or_else(defect)?;
            segs.push(segment_of(head.geo, head.from.at, mid.from.at));
            segs.push(segment_of(head.geo, mid.from.at, tail.to.at));
            if tracked {
                let (x, y) = run.split_at(half);
                provs.extend([Prov::of(x), Prov::of(y)]);
            }
        } else if head.from.id == tail.to.id && run.len() > 1 {
            // One run all the way round from the loop's only break (PF2719): the curves the
            // run joined within the resolution are not one curve, as the break between its
            // last piece and its first shows (arcs of several ellipses, each a rounding off
            // the others, joined one to the next but not the last to the first). One segment
            // would close on itself; each stretch of pieces on one curve exactly is one
            // segment instead. A run on one curve throughout is kept as before (a degenerate
            // arc, so undecided).
            for part in run.chunk_by(|x, y| x.geo == y.geo) {
                let (Some(first), Some(last)) = (part.first(), part.last()) else {
                    return Err(defect());
                };
                segs.push(segment_of(first.geo, first.from.at, last.to.at));
                if tracked {
                    provs.push(Prov::of(part));
                }
            }
        } else {
            segs.push(segment_of(head.geo, head.from.at, tail.to.at));
            if tracked {
                provs.push(Prov::of(run));
            }
        }
    }
    let pieces: Vec<Segment> = lp
        .iter()
        .map(|k| segment_of(k.geo, k.from.at, k.to.at))
        .collect();
    let area = loop_area(&pieces);
    Ok(Ring {
        segs,
        faces,
        area,
        provs,
    })
}

/// Whether the run of lines `run`, each continuing the one before ([`line_continues`]), and
/// `next` after it still lie within the `zone` of the one line from the run's start to `next`'s
/// end, which the ring traces them as: each vertex it passes. Pieces of other kinds are one
/// curve whatever their number.
fn stays_straight(run: &[&Kept], next: &Kept, zone: f64) -> bool {
    let Some(head) = run.first() else {
        return true;
    };
    if next.geo != Geo::Line || head.geo != Geo::Line {
        return true;
    }
    let (p, q) = (head.from.at, next.to.at);
    let d = q - p;
    let len = fmath::hypot(d.x, d.y);
    if len <= zone {
        return run.iter().all(|k| dist(k.to.at, p) <= zone);
    }
    run.iter().all(|k| {
        let v = k.to.at - p;
        (d.x * v.y - d.y * v.x).abs() / len <= zone
    })
}

/// The runs of `ring` that the restored segments were made from; empty where the ring
/// carries none.
fn restored_provs(ring: &Ring, restored: &Restored) -> Vec<Prov> {
    if ring.provs.is_empty() {
        return Vec::new();
    }
    match &restored.from {
        Some(from) => from.iter().map(|&m| Prov::made(&ring.provs, m)).collect(),
        None => ring.provs.clone(),
    }
}

/// An outer loop, alone as a region, with the holes placed in it.
struct Placed<'a> {
    ring: &'a Ring,
    /// The ring with its exact curves put back, and what they were made from.
    restored: Restored,
    alone: Region,
    /// Whether `alone` is of `segs`, so a ring with no hole placed in it is built already.
    alone_exact: bool,
    /// The holes placed, each with its exact curves.
    holes: Vec<(&'a Ring, Restored)>,
}

/// What becomes of a clockwise loop that lies in no counter-clockwise one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Unplaced {
    /// The loops do not make regions: undecided.
    Refuse,
    /// It bounds the outside of the drawing, and is left out.
    Drop,
}

/// The vertices where exactly one kept piece leaves: where two pieces of one curve are one
/// segment.
pub(crate) fn single_exits(kept: &[Kept]) -> BTreeSet<usize> {
    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
    for k in kept {
        *degree.entry(k.from.id).or_default() += 1;
    }
    degree
        .into_iter()
        .filter(|&(_, d)| d == 1)
        .map(|(v, _)| v)
        .collect()
}

/// A region refused for touching itself is a pinch; any other refusal, undecided.
pub(crate) fn pinched_or_undecided(e: PlanarError) -> RegionBooleanError {
    match e {
        PlanarError::Touching { .. } => RegionBooleanError::Pinched,
        _ => RegionBooleanError::Undecided,
    }
}

/// What asks a step's caller to pay for so many units of work before it is done.
pub(crate) type Pay<'a> = dyn FnMut(usize) -> Result<(), RegionBooleanError> + 'a;

/// Takes `units` from `budget`, unless `stop` is set.
///
/// # Errors
///
/// [`RegionBooleanError::Stopped`] and [`RegionBooleanError::Exhausted`].
pub(crate) fn paid(
    units: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), RegionBooleanError> {
    stop.check().map_err(|_| RegionBooleanError::Stopped)?;
    budget
        .charge(units as u64)
        .map_err(RegionBooleanError::Exhausted)
}

/// The regions of the traced loops. `exact` puts back the curves a loop's flat pieces stand
/// for (given its segments and the faces of the first operand on it), before any loop is
/// made a region: chords at a sampled touch cross what the curve only touches.
///
/// `pinched` are the vertices where the caller cut a traced loop passing a vertex twice into
/// the loops it is made of ([`split_at_repeats`]), or found two loops to pass one
/// ([`shared_vertices`]): a hole there touches the outer loop, or
/// another hole, at one point. Each such region is built by [`Region::with_pinches`], its
/// loops' ends at the point made one vertex first (a circle through it seamed there); a hole
/// is placed by the point of it farthest from its pinches ([`clear_probe`]). Empty for every caller whose regions may
/// not pinch: they are built by [`Region::new`] as before.
pub(crate) fn regions(
    loops: &[Vec<&Kept>],
    through: &BTreeSet<usize>,
    unplaced: Unplaced,
    touches: Touches,
    res: Resolution,
    exact: &ExactLoop<'_>,
    pinched: &[Point2],
    pay: &mut Pay<'_>,
) -> Result<Vec<Built>, RegionBooleanError> {
    let undecided = || RegionBooleanError::Undecided;
    let zone = res.zone().mm();
    let rings = loops
        .iter()
        .map(|lp| ring(lp, through, touches, zone, pinched))
        .collect::<Result<Vec<_>, _>>()?;
    let (outers, holes): (Vec<&Ring>, Vec<&Ring>) = rings.iter().partition(|r| r.area > 0.0);
    let has_holes = !holes.is_empty();
    // Each outer loop alone, to place the holes in. Only a loop that becomes part of a region
    // is restored to its exact curves: an outer always, a hole where it is placed.
    let mut placed = outers
        .into_iter()
        .map(|ring| {
            let restored = exact(&ring.segs, &ring.faces.a, &[]);
            let segs = &restored.segs;
            // With no hole to place, the exact ring is built once, here. With holes, the flat
            // ring places them as it always did (the exact one is built at the end), and the
            // exact one stands in where the flat one is undecided (a sampled touch).
            let exact_alone = |segs: &Vec<Segment>| {
                Region::new(segs.clone(), Vec::new(), res)
                    .map(|alone| (alone, true))
                    .map_err(pinched_or_undecided)
            };
            let built = if has_holes && *segs != ring.segs {
                Region::new(ring.segs.clone(), Vec::new(), res)
                    .map(|alone| (alone, false))
                    .or_else(|_| exact_alone(segs))
            } else {
                exact_alone(segs)
            };
            built.map(|(alone, alone_exact)| Placed {
                ring,
                restored,
                alone,
                alone_exact,
                holes: Vec::new(),
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    for h in holes {
        let p = if pinched.is_empty() {
            probe(h.segs.first().ok_or_else(undecided)?)
        } else {
            clear_probe(&h.segs, pinched, zone, pay)?.ok_or_else(undecided)?
        };
        let mut best: Option<(usize, f64)> = None;
        for (i, pl) in placed.iter().enumerate() {
            if pl.alone.classify(p).map_err(|_| undecided())? == Place::Inside
                && best.is_none_or(|(_, area)| pl.ring.area < area)
            {
                best = Some((i, pl.ring.area));
            }
        }
        match (best, unplaced) {
            (Some((i, _)), _) => placed
                .get_mut(i)
                .ok_or_else(undecided)?
                .holes
                .push((h, exact(&h.segs, &h.faces.a, pinched))),
            (None, Unplaced::Drop) => {}
            (None, Unplaced::Refuse) => return Err(undecided()),
        }
    }
    let mut out = Vec::new();
    for pl in placed {
        let mut faces = pl.ring.faces.clone();
        for (h, _) in &pl.holes {
            merge_faces(&mut faces, &h.faces);
        }
        let hole_faces = pl.holes.iter().map(|(h, _)| h.faces.clone()).collect();
        let alone = pl.holes.is_empty() && pl.alone_exact;
        // A curve of a pinched region's outer loop passing a pinch part way along keeps a
        // vertex there.
        let restored = if alone || pinched.is_empty() {
            pl.restored
        } else {
            exact(&pl.ring.segs, &pl.ring.faces.a, pinched)
        };
        // The runs each loop's segments were made from, in the loops' order as traced.
        let mut provs: Vec<Vec<Prov>> = if pl.ring.provs.is_empty() {
            Vec::new()
        } else {
            core::iter::once(restored_provs(pl.ring, &restored))
                .chain(pl.holes.iter().map(|(h, r)| restored_provs(h, r)))
                .collect()
        };
        // With no hole placed, the exact ring alone is the region, already checked.
        let region = if alone {
            pl.alone
        } else if pinched.is_empty() {
            Region::new(
                restored.segs,
                pl.holes.into_iter().map(|(_, r)| r.segs).collect(),
                res,
            )
            .map_err(pinched_or_undecided)?
        } else {
            let (outer, holes) = pinch_ends(
                restored.segs,
                pl.holes.into_iter().map(|(_, r)| r.segs).collect(),
                pinched,
                zone,
            );
            Region::with_pinches(outer, holes, res).map_err(pinched_or_undecided)?
        };
        // Turned with the loops [`Region::new`] turned, and a segment it split on every piece.
        for (p, l) in provs
            .iter_mut()
            .zip(core::iter::once(region.outer()).chain(region.holes()))
        {
            *p = l.sources().spread(p);
            for (k, prov) in p.iter_mut().enumerate() {
                prov.part |= l.sources().given(k).is_some_and(|g| g.pieces > 1);
            }
        }
        out.push(Built {
            region,
            faces,
            outer_faces: pl.ring.faces.clone(),
            hole_faces,
            provs,
        });
    }
    Ok(out)
}

/// A traced loop cut at each vertex it passes twice into the loops it is made of, each
/// passing the vertex once (PF983: a pinched loop is split by topology), with the points cut
/// at. From one pass of a vertex to the next is a loop of its own; the trace has already
/// chosen, at the vertex, which piece follows which, so the loops it leaves do not cross.
/// A loop passing no vertex twice is kept whole.
pub(crate) fn split_at_repeats(loops: Vec<Vec<&Kept>>) -> (Vec<Vec<&Kept>>, Vec<Point2>) {
    let mut out = Vec::with_capacity(loops.len());
    let mut at: Vec<Point2> = Vec::new();
    let mut work = loops;
    while let Some(mut lp) = work.pop() {
        let mut seen: BTreeMap<usize, usize> = BTreeMap::new();
        let mut repeat = None;
        for (j, k) in lp.iter().enumerate() {
            if let Some(&i) = seen.get(&k.from.id) {
                repeat = Some((i, j, k.from.at));
                break;
            }
            seen.insert(k.from.id, j);
        }
        match repeat {
            Some((i, j, p)) => {
                let inner: Vec<_> = lp.drain(i..j).collect();
                if !at.contains(&p) {
                    at.push(p);
                }
                work.push(inner);
                work.push(lp);
            }
            None => out.push(lp),
        }
    }
    // the loops in the order traced: the work list ran them last first
    out.reverse();
    at.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    (out, at)
}

/// The vertices two or more of `loops` pass, each once: `loops` as [`split_at_repeats`] leaves
/// them, none of which passes a vertex twice.
/// Each loop's pieces are paid for before they are read.
fn shared_vertices(
    loops: &[Vec<&Kept>],
    pay: &mut Pay<'_>,
) -> Result<Vec<Point2>, RegionBooleanError> {
    let mut seen = BTreeSet::new();
    let mut shared = BTreeMap::new();
    for lp in loops {
        pay(lp.len())?;
        for k in lp {
            if !seen.insert(k.from.id) {
                shared.insert(k.from.id, k.from.at);
            }
        }
    }
    Ok(shared.into_values().collect())
}

/// The point of a hole's flat loop `segs` (its segments' [`probe`]s, and a whole circle's
/// point opposite its usual one) farthest from every pinch of the hole, to place it by; none
/// where that is within `zone` of one. At a pinch the hole meets the loop it touches, and where
/// the two leave it side by side the hole stays within the zone of that loop for a while: a
/// point that is only clear of the pinch itself can still lie there, on neither side. The
/// segments, the pinches, and each segment against each pinch in the hole's box are paid for
/// before they are read.
fn clear_probe(
    segs: &[Segment],
    pinched: &[Point2],
    zone: f64,
    pay: &mut Pay<'_>,
) -> Result<Option<Point2>, RegionBooleanError> {
    pay(segs.len() + pinched.len())?;
    let all = segs
        .iter()
        .filter_map(Segment::bounds)
        .reduce(Extent2d::union)
        .and_then(|b| b.expanded(zone));
    let own: Vec<Point2> = pinched
        .iter()
        .copied()
        .filter(|&p| all.is_none_or(|b| b.contains_point(p, 0.0)))
        .collect();
    pay(segs.len().saturating_mul(own.len()))?;
    let clearance = |p: Point2| {
        own.iter()
            .map(|&q| dist(p, q))
            .fold(f64::INFINITY, f64::min)
    };
    Ok(segs
        .iter()
        .flat_map(|s| {
            let opposite = match *s {
                Segment::Circle { centre, radius, .. } => {
                    Some(Point2::new(centre.x - radius, centre.y))
                }
                _ => None,
            };
            core::iter::once(probe(s)).chain(opposite)
        })
        .map(|p| (clearance(p), p))
        .filter(|&(far, _)| far > zone)
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, p)| p))
}

/// A pinched region's loops with their ends at each pinch made one vertex: a whole circle
/// passing within `zone` of a pinch is seamed there, then the ends near one point are made
/// that point (`curve_regions::pinch_vertices`: a circle's seam where there is one, else the
/// least segment's end), so each loop through a pinch starts a segment exactly at it, as
/// [`Region::with_pinches`] reads a pinch.
fn pinch_ends(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    pinched: &[Point2],
    zone: f64,
) -> (Vec<Segment>, Vec<Vec<Segment>>) {
    let count = holes.len();
    let mut in_loop: Vec<usize> = core::iter::once(&outer)
        .chain(&holes)
        .enumerate()
        .flat_map(|(k, l)| core::iter::repeat_n(k, l.len()))
        .collect();
    let mut flat: Vec<Segment> = outer
        .into_iter()
        .chain(holes.into_iter().flatten())
        .collect();
    for s in &mut flat {
        if let Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } = *s
            && let Some(&p) = pinched
                .iter()
                .find(|&&p| (dist(centre, p) - radius).abs() <= zone)
            && let Some(c) = Segment::circle_seamed_at(centre, radius, p, sense)
        {
            *s = c;
        }
    }
    let Ok(_) = crate::curve_regions::pinch_vertices(&mut flat, &mut in_loop, zone, |_| {
        Ok::<(), std::convert::Infallible>(())
    });
    let mut outer = Vec::new();
    let mut holes = vec![Vec::new(); count];
    for (s, k) in flat.into_iter().zip(in_loop) {
        match k.checked_sub(1).and_then(|k| holes.get_mut(k)) {
            Some(hole) => hole.push(s),
            None => outer.push(s),
        }
    }
    (outer, holes)
}

// ---------------------------------------------------------------------------------------
// Directed loops.

/// For each loop of a region (the outer first, then the holes) and each of its segments,
/// the tags of the pieces it lies on.
pub(crate) type LoopTags = Vec<Vec<Vec<usize>>>;

/// The regions that directed pieces bound, each piece with its material on its left (an
/// offset's moved loops at an event, [`Offset::past`](crate::Offset::past)): the pieces are
/// cut where they meet, a stretch two pieces run along in opposite directions has material
/// on neither side and is dropped, and the rest is traced into regions as [`boolean`]
/// traces its answer, touches within the resolution decided ([`Touches::Decided`]). A loop that
/// passes a point twice (a hole that has just reached the side) is the loops it is made of,
/// pinched there ([`Region::with_pinches`]). With
/// each region, for each of its loops (the outer first, then the holes in the region's
/// order) and each loop's segment, the tags of the pieces it lies on, least first.
pub(crate) fn directed_regions(
    tagged: &[(Segment, usize)],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Region, LoopTags)>, RegionBooleanError> {
    let zone = res.zone().mm();
    let atoms: Vec<Atom> = tagged
        .iter()
        .flat_map(|&(s, tag)| Atom::split(s, Which::A, tag))
        .collect();
    let cuts = cut(&atoms, res, Touches::Decided, &|_, _| None, budget, stop)?;
    // No operand region to test a point against: every piece is a member of its own group.
    let arrangement = arrange(
        &atoms,
        &cuts,
        &Pair::<Vec<&Region>>::default(),
        (res, None),
        (0, false),
    )?;
    let kept = select(&arrangement, RegionOp::Union);
    let loops = trace(&kept, Touches::Decided, zone, &|_, _| None)?;
    let (loops, pinched) = split_at_repeats(loops);
    let built = regions(
        &loops,
        &one_wall(&loops, single_exits(&kept), zone, budget, &mut || {
            stop.check().map_err(|_| RegionBooleanError::Stopped)
        })?,
        Unplaced::Refuse,
        Touches::Decided,
        res,
        &|segs, _, _| Restored {
            segs: segs.to_vec(),
            from: None,
        },
        &pinched,
        &mut |units| paid(units, budget, stop),
    )?;
    let mids: Vec<(Point2, &[usize])> = kept
        .iter()
        .map(|k| (mid(k.geo, k.from.at, k.to.at), k.faces.a.as_slice()))
        .collect();
    Ok(built
        .into_iter()
        .map(|b| {
            let tags = core::iter::once(b.region.outer())
                .chain(b.region.holes())
                .map(|l| {
                    l.segments()
                        .iter()
                        .map(|s| {
                            let mut t: Vec<usize> = mids
                                .iter()
                                .filter(|(m, _)| holds(s, *m, zone))
                                .flat_map(|(_, f)| f.iter().copied())
                                .collect();
                            t.sort_unstable();
                            t.dedup();
                            t
                        })
                        .collect()
                })
                .collect();
            (b.region, tags)
        })
        .collect())
}

/// How far from a centre arcs reach: the least and the greatest distance of their points from it,
/// or beyond.
#[derive(Clone, Copy)]
struct Reach {
    about: Point2,
    least: f64,
    most: f64,
    /// The radius of the first arc's circle, how far its ends are off it, and how far any arc
    /// after it can be.
    head: (f64, f64),
    out: f64,
    /// Whether they are all of one circle, as written.
    same: bool,
}

impl Reach {
    /// The arc `k` alone, about its own centre; `None` for any other piece.
    fn of(k: &Kept) -> Option<Self> {
        let Geo::Arc { c, r, .. } = k.geo else {
            return None;
        };
        let off = Self::off(k, c, r);
        Some(Self {
            about: c,
            least: r - off,
            most: r + off,
            head: (r, off),
            out: 0.0,
            same: true,
        })
    }

    /// How far the ends of `k` are off its own circle.
    fn off(k: &Kept, c: Point2, r: f64) -> f64 {
        let ends = [k.from.at, k.to.at].map(|p| (dist(c, p) - r).abs());
        ends[0].max(ends[1])
    }

    /// With the arc `k` too: no point of it is further from its own circle than its ends, nor of
    /// that circle from one of its radius about `about` than their centres are apart.
    fn with(self, k: &Kept, head: Geo) -> Option<Self> {
        let Geo::Arc { c, r, .. } = k.geo else {
            return None;
        };
        let out = dist(self.about, c) + Self::off(k, c, r);
        Some(Self {
            least: self.least.min(r - out),
            most: self.most.max(r + out),
            out: self.out.max(out + (r - self.head.0).abs()),
            same: self.same && k.geo == head,
            ..self
        })
    }

    /// Whether they all are within `fit` of the circle of radius `r` about the centre, the one
    /// that is kept, and of the first arc's with what its own ends are off it counted too: the
    /// walls below end where the arcs do, and are as far off their circles as the ends are.
    ///
    /// Arcs of one circle are held to `r` as well: it comes from the run's two ends, which can
    /// both be off the circle one way and a vertex between them the other. The second part is
    /// then nothing more: it adds up what the ends are off two circles, and here there is one,
    /// which every end is within `fit` of, as `least` and `most` are as far to either side of it.
    fn on(self, r: f64, fit: f64) -> bool {
        let held = self.most - r <= fit && r - self.least <= fit;
        held && (self.same || self.head.1 + self.out <= fit)
    }
}

/// Those of the vertices `exits` where the arcs of a traced loop that meet can have one wall,
/// as [`ring`] then joins them. The wall has the edges of every arc of its run, which must be
/// within half the resolution of it, as an edge's exact form on its face is held to: so the
/// whole run is held to the circle that is kept, and not each arc to the one before, whose
/// small steps add up. That circle is about the first arc's centre, through the run's two ends (a
/// segment's radius is the mean of theirs), or the loop's first arc's own where the loop is one
/// circle, all of it or but for one vertex. Arcs that don't fit start a wall of their own.
///
/// A unit a piece, taken before any is read; `ask`, the stop, is asked before that and at each
/// piece of each of the two passes.
fn one_wall(
    loops: &[Vec<&Kept>],
    mut exits: BTreeSet<usize>,
    zone: f64,
    budget: &mut Budget,
    ask: &mut impl FnMut() -> Result<(), RegionBooleanError>,
) -> Result<BTreeSet<usize>, RegionBooleanError> {
    let fit = 0.5 * zone;
    ask()?;
    let pieces: usize = loops.iter().map(Vec::len).sum();
    budget
        .charge(pieces as u64)
        .map_err(RegionBooleanError::Exhausted)?;
    for lp in loops {
        // whether each piece goes on from the one before as one arc, the breaks, and the reach
        // of the whole loop about its first arc's centre
        let mut joined = Vec::with_capacity(lp.len());
        let (mut breaks, mut first) = (0_usize, 0);
        let mut whole = lp.first().and_then(|k| Reach::of(k));
        let before = lp.iter().cycle().skip(lp.len().saturating_sub(1));
        for (i, (k, prev)) in lp.iter().zip(before).enumerate() {
            ask()?;
            let on = matches!(k.geo, Geo::Arc { .. })
                && exits.contains(&k.from.id)
                && same_curve(
                    prev.geo,
                    k.geo,
                    (prev.from.at, prev.to.at),
                    (k.from.at, k.to.at),
                    zone,
                );
            if !on {
                if breaks == 0 {
                    first = i;
                }
                breaks += 1;
            }
            joined.push(on);
            whole = whole.and_then(|w| w.with(k, lp.first()?.geo));
        }
        let circle = breaks < 2;
        if circle
            && let (Some(w), Some(Geo::Arc { r, .. })) = (whole, lp.first().map(|k| k.geo))
            && w.on(r, fit)
        {
            continue;
        }
        let mut run: Option<(Reach, &Kept)> = None;
        let turns = lp.iter().zip(&joined).cycle().skip(first).take(lp.len());
        for (i, (k, &on)) in turns.enumerate() {
            ask()?;
            let longer = run.and_then(|(reach, head)| {
                let r = 0.5 * (dist(reach.about, head.from.at) + dist(reach.about, k.to.at));
                let longer = reach.with(k, head.geo).filter(|w| w.on(r, fit))?;
                Some((longer, head))
            });
            // a loop that is no one circle has two walls or more
            let closes = circle && breaks < 2 && i + 1 == lp.len();
            if on && longer.is_some() && !closes {
                run = longer;
                continue;
            }
            if on || (circle && i == 0) {
                exits.remove(&k.from.id);
                breaks += usize::from(on);
            }
            run = Reach::of(k).map(|reach| (reach, *k));
        }
    }
    Ok(exits)
}

/// Whether `p` lies on `seg` within `zone`, between its ends.
fn holds(seg: &Segment, p: Point2, zone: f64) -> bool {
    match *seg {
        Segment::Line { start, end } => {
            let t = place_along(Geo::Line, start, end, p);
            let foot = Point2::new(
                start.x + t * (end.x - start.x),
                start.y + t * (end.y - start.y),
            );
            (0.0..=1.0).contains(&t) && dist(foot, p) <= zone
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = 0.5 * (dist(centre, start) + dist(centre, end));
            let geo = Geo::Arc {
                c: centre,
                r,
                ccw: sense == Sense::Forward,
            };
            (dist(centre, p) - r).abs() <= zone
                && place_along(geo, start, end, p) <= place_along(geo, start, end, end)
        }
        Segment::Circle { centre, radius, .. } => (dist(centre, p) - radius).abs() <= zone,
        Segment::Ellipse { .. } | Segment::Conic { .. } => {
            let mut atoms = Vec::new();
            split(*seg, Which::A, 0, 0, &mut atoms);
            atoms.iter().any(|a| lies_on(a, p, zone))
        }
        Segment::Cubic { .. } | Segment::Bezier(_) => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PastError;
    use crate::cell_grid::CellGridError;

    /// Vertices are dropped from either end while the chords move by the zone at most in all, and
    /// the two ends of a curve always stay.
    #[test]
    fn dropped_chord_ends_move_the_chords_by_the_zone_at_most() {
        let of = |ys: &[f64]| {
            let n = ys.len() - 1;
            let cut = |(i, &y): (usize, &f64)| {
                let t = i as f64 / n as f64;
                (t, Point2::new(8.0 * t, y))
            };
            Drawn::Chords(ys.iter().enumerate().map(cut).collect(), 0.0)
        };
        let left = |d: &Drawn| match d {
            Drawn::Chords(cuts, _) => cuts.len(),
            _ => 0,
        };
        // 0.5 off the chord that replaces it
        let mut d = of(&[0.0, 0.5, 0.0]);
        assert!(d.drop_inner(false, 0.501));
        assert!(!d.drop_inner(false, 0.501), "its two ends stay");
        assert_eq!(left(&d), 2);
        let mut d = of(&[0.0, 0.5, 0.0]);
        assert!(!d.drop_inner(true, 0.499));
        assert_eq!(left(&d), 3);
        // one drop at each end would fit alone, both do not
        for back in [false, true] {
            let mut d = of(&[0.0, 0.3, 0.0, 0.3, 0.0]);
            assert!(d.drop_inner(back, 0.5));
            assert!(!d.drop_inner(!back, 0.5));
            assert_eq!(left(&d), 4);
        }
        // the ends and the cuts between keep their places and their order
        let mut d = of(&[0.0, 0.1, 0.2, 0.3, 0.4]);
        assert!(d.drop_inner(false, 1.0) && d.drop_inner(true, 1.0));
        let Drawn::Chords(cuts, _) = d else {
            unreachable!()
        };
        assert_eq!(
            cuts.iter().map(|c| c.0).collect::<Vec<_>>(),
            [0.0, 0.5, 1.0]
        );
    }

    /// A vertex `1.0000076e-5` from the chord that would replace it stays at a zone of `1e-5`,
    /// at the origin and five million away, where a foot in world coordinates rounds towards it.
    #[test]
    fn a_vertex_just_past_the_zone_stays_far_from_the_origin() {
        let h = 1.0 / f64::from(1 << 30);
        for away in [0.0, 5_000_000.0] {
            let at = |x: f64, y: f64| Point2::new(away + x, away + y * h);
            let (x1, x2) = (1.0 / 8192.0, 1.0 / 4096.0);
            let (a, p, c, q) = (at(0.0, 0.0), at(x1, 10739.0), at(x2, 3.0), at(x2, 21478.0));
            for turned in [false, true] {
                let ends = if turned { [c, a] } else { [a, c] };
                let cuts = [(0.0, ends[0]), (0.5, p), (1.0, ends[1])];
                let mut drawn = [
                    Drawn::Chords(cuts.into(), 0.0),
                    Drawn::Whole(Segment::line(ends[1], q)),
                    Drawn::Whole(Segment::line(q, ends[0])),
                ];
                clear_corners(&mut drawn, 1e-5, &mut Budget::unlimited(), &Stop::new()).unwrap();
                let Drawn::Chords(cuts, moved) = &drawn[0] else {
                    unreachable!()
                };
                assert_eq!((cuts.len(), *moved), (3, 0.0), "{away} away");
            }
            let slope = 3.0 * h * 4096.0;
            let exact = 10737.5 * h / (1.0 + slope * slope).sqrt();
            let bound = offset_bound(p, a, c);
            assert!(bound >= exact && bound <= exact * (1.0 + 1e-12), "{bound}");
        }
    }

    /// Every cause has the kind written here, and the errors of this crate that hold one keep it.
    /// The match names every cause, so a new one has to be placed.
    #[test]
    fn each_cause_of_a_region_boolean_has_its_kind_and_keeps_it_in_an_outer_error() {
        use RegionBooleanError as Cause;
        let expected = |e: Cause| match e {
            Cause::Undecided | Cause::GeneralCurve | Cause::TouchAtResolution | Cause::Pinched => {
                ErrorKind::Unsupported
            }
            Cause::Exhausted(_) => ErrorKind::Exhausted,
            Cause::Stopped => ErrorKind::Cancelled,
            Cause::Defect => ErrorKind::Defect,
        };
        for e in [
            Cause::Undecided,
            Cause::Exhausted(Exhausted { limit: 3 }),
            Cause::Stopped,
            Cause::Defect,
            Cause::GeneralCurve,
            Cause::TouchAtResolution,
            Cause::Pinched,
        ] {
            assert_eq!(e.kind(), expected(e), "{e:?}");
            assert_eq!(CellGridError::Boolean(e).kind(), expected(e), "{e:?}");
            assert_eq!(PastError::Arrangement(e).kind(), expected(e), "{e:?}");
        }
    }
}
