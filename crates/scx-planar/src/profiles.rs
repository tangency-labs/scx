// Written for solidcorex. Apache-2.0.
//! [`find_profiles`]: the closed regions a drawing's lines and arcs bound (research 79 `SK3d`).
//!
//! The pin's `AS/profiles.rs` finds a sketch's profiles by the "first clockwise turn" rule
//! over a planar graph. Here the graph is [`boolean`](crate::boolean)'s arrangement of the
//! drawing against itself, so the cutting, the vertices and the loops are one mechanism:
//!
//! 1. **Join.** [`join`] chains pieces whose ends lie within the resolution, each join
//!    reported with its gap (DX9), so a drawing whose ends miss closes exactly.
//! 2. **Cut.** Every piece is cut at every crossing, touch and end of another piece
//!    ([`Atom`](crate::Atom), the arrangement's cuts), and pieces on one curve between the
//!    same two vertices (a line drawn twice, an arc drawn both ways) are one edge.
//! 3. **Prune.** An edge whose two sides are the same face (a bridge, which a dangling
//!    end is the commonest case of) bounds no area and is dropped.
//! 4. **Faces.** Each remaining edge is walked both ways; at a vertex the walk takes the
//!    first edge met turning clockwise from the way back, so every bounded face is a
//!    counter-clockwise loop and the outside of each connected piece is a clockwise one.
//! 5. **Regions.** A clockwise loop inside a counter-clockwise one of another piece is a
//!    hole of the innermost such loop; one inside none is the outside and is left out. A
//!    circle inside a rectangle therefore gives the rectangle with a hole, and the disc.
//!
//! Nothing but the resolution is a tolerance: crossings are certified and a meet the
//! certificate cannot settle is [`ProfilesError::Undecided`].
//!
//! An ellipse arc or a cubic is cut as chords (the pin's sampling: 24 to a cubic, 96 to an
//! ellipse's turn) and each run of chords on a found loop is put back as the exact curve
//! between where it meets its neighbours, found by Newton (the pin's "sample, cut, restore
//! exact"); the exact loops are checked again as a [`Region`]. The loops found are the
//! chords' loops: a curve within its chords' sagitta of another piece is judged by its
//! chords.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::units::Resolution;

use std::collections::{BTreeMap, BTreeSet};

use core::f64::consts::TAU;

use scx_num::vector2d::{Point2, Vec2};

use crate::boolean::{
    Kept, Pair, SAMPLED_NEAR, Sub, Touches, Unplaced, cut, dist, pieces, regions, split_at_repeats,
    trace,
};
use crate::{Atom, Join, JoinError, Region, RegionBooleanError, Segment, Which, join};

/// One closed region of a drawing, with the pieces that bound it.
#[derive(Debug, Clone)]
pub struct Profile {
    /// The region: its outer loop and the holes inside it.
    pub region: Region,
    /// The input pieces on the outer loop (any part of a piece counts), least first.
    pub outer_pieces: Vec<usize>,
    /// For each hole of the region, the input pieces on it, least first.
    pub hole_pieces: Vec<Vec<usize>>,
}

/// What [`find_profiles`] found.
#[derive(Debug, Clone)]
pub struct Profiles {
    /// The regions, ordered by the least piece on the outer loop, then by area.
    pub profiles: Vec<Profile>,
    /// Every join made before cutting, with the gap it closed.
    pub joins: Vec<Join>,
    /// `Some(Basis::Sampled { owed: Owed::ChordTouch })` where a crossing of a chord of an
    /// ellipse arc or a cubic with a line or arc was dropped, or two merged, as the chord
    /// only touching it at its end, from samples of the curve; `None` where no cut rests on
    /// samples.
    pub basis: Option<Basis>,
}

/// Why [`find_profiles`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProfilesError {
    /// A piece has a coordinate that is not finite.
    Join(JoinError),
    /// The arrangement has no answer ([`RegionBooleanError`] says why: an undecided meet,
    /// the budget, the stop, or a restored ellipse arc or cubic that makes no region).
    Arrangement(RegionBooleanError),
}

impl core::fmt::Display for ProfilesError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Join(e) => write!(f, "{e}"),
            Self::Arrangement(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for ProfilesError {}

impl From<RegionBooleanError> for ProfilesError {
    fn from(e: RegionBooleanError) -> Self {
        Self::Arrangement(e)
    }
}

/// The closed regions bounded by `pieces`, drawn as lines, arcs, circles, ellipse arcs
/// and cubics.
///
/// Pieces may cross, touch, overlap, be drawn twice or in either direction, and have ends
/// that miss by up to the resolution. Open pieces and dangling ends bound nothing and are
/// left out. The answer does not depend on the order or direction of the pieces except in
/// the order of the list. Work is a budget unit per pair of pieces crossed.
///
/// A loop of the drawing that passes a point twice, a hole touching the outer loop or
/// another hole there (a circle cut out touching the frame's side from inside, #24571), is
/// the loops it is made of, kept apart and meeting at the point: the region is built by
/// [`Region::with_pinches`] and [`Region::pinches`] lists the point. A pinch builds only on a
/// touch proved to rounding (each curve through it within rounding of the point, in closed
/// form); two regions meeting at a point are two profiles.
///
/// # Errors
///
/// - [`ProfilesError::Join`] for a piece that is not finite.
/// - [`ProfilesError::Arrangement`] where a meet is undecided, the budget or the stop ends
///   the work, a clockwise loop does not make a hole (it touches itself), or a loop with
///   an ellipse arc or a cubic put back exact is no region ([`RegionBooleanError::Pinched`]
///   where it touches itself, else [`RegionBooleanError::Undecided`]);
///   [`RegionBooleanError::Pinched`] also where loops meet at a point the curves miss by
///   more than rounding, or where [`Region::with_pinches`] refuses a pinch (a ring of
///   pinches, an order round it not decided).
pub fn find_profiles(
    pieces_in: &[Segment],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Profiles, ProfilesError> {
    let joined = join(pieces_in, res).map_err(ProfilesError::Join)?;
    // Each atom's face is its flat piece: an input line, arc or circle as joined, or one
    // chord of an ellipse arc or a cubic, which `origins` names.
    let mut origins: Vec<Origin> = Vec::new();
    let mut all: Vec<Atom> = Vec::new();
    let zone = res.zone().mm();
    // The lines, arcs and circles a general piece may touch part way along: its chords are
    // cut at each such tangent point (`touch_split`), so the touch is a vertex.
    let plain: Vec<Segment> = joined
        .chains
        .iter()
        .flat_map(|c| c.segments.iter().copied())
        .filter(|s| !s.is_general())
        .collect();
    for chain in &joined.chains {
        for (seg, m) in chain.segments.iter().zip(&chain.members) {
            if wrapped_by_join(seg, pieces_in.get(m.piece), zone) {
                continue;
            }
            if seg.is_general() {
                let cuts = chord_params(
                    chords(seg),
                    &crate::touch_split::touch_params(seg, &plain, zone),
                );
                let mut a = seg.start();
                for (&s0, &s1) in cuts.iter().zip(cuts.iter().skip(1)) {
                    let b = at(seg, s1);
                    all.extend(Atom::split(Segment::line(a, b), Which::A, origins.len()));
                    origins.push(Origin::Chord {
                        piece: m.piece,
                        seg: *seg,
                        s0,
                        s1,
                        ends: [a, b],
                    });
                    a = b;
                }
            } else {
                all.extend(Atom::split(*seg, Which::A, origins.len()));
                origins.push(Origin::Plain(m.piece));
            }
        }
    }
    let tol = res.zone().mm();
    let touch_at = |p: &Atom, q: &Atom| {
        chord_crossing_from_sampling(p, q, &origins, tol)
            .or_else(|| chord_crossing_from_sampling(q, p, &origins, tol))
    };
    let cuts = cut(&all, res, Touches::Decided, &touch_at, budget, stop)?;
    let groups = pieces(&all, &cuts, res.zone().mm());
    let edges = edges_of(&groups);
    let bridges = bridges(&edges);
    let mut kept: Vec<Kept> = Vec::new();
    for (e, edge) in edges.iter().enumerate() {
        if bridges.get(e).copied().unwrap_or(false) || edge.from.id == edge.to.id {
            continue;
        }
        kept.push(edge.clone());
        kept.push(Kept {
            from: edge.to,
            to: edge.from,
            geo: edge.geo.reversed(),
            faces: edge.faces.clone(),
            srcs: Vec::new(),
            curves: Vec::new(),
            chord: false,
        });
    }
    let near = SAMPLED_NEAR * tol;
    let exact = |k: &Kept, at_end: bool| {
        let u = if at_end { k.to.at } else { k.from.at };
        if !cuts.touched.iter().any(|&t| dist(t, u) <= near) {
            return None;
        }
        k.faces
            .a
            .iter()
            .find_map(|&f| chord_heading(origins.get(f)?, u, at_end))
    };
    let loops = trace(&kept, Touches::Decided, zone, &exact)?;
    // A loop passing a vertex twice (a circle cut out touching the frame's side from inside,
    // #24571) is the loops it is made of, meeting there: a pinch.
    let (loops, pinched) = split_at_repeats(loops);
    // A pinch builds only on a touch proved to rounding (PF1155 ruling 4): curves the
    // arrangement met within the zone but apart by more than rounding stay refused, read at
    // each pinch the regions were built with.
    let drawn: Vec<Segment> = if pinched.is_empty() {
        Vec::new()
    } else {
        joined
            .chains
            .iter()
            .flat_map(|c| c.segments.iter().copied())
            .collect()
    };
    let apart = |at: &[Point2]| {
        at.iter()
            .any(|&p| !crate::pinch::touches_to_rounding(p, &drawn, zone))
    };
    let through = two_exits(&kept);
    // A loop cut where curves miss by more than rounding makes no region (its loops touch
    // without a shared vertex): its refusal is named for the gap. A cut on the outside of
    // the drawing, or between two regions, makes none to check.
    let built = regions(
        &loops,
        &through,
        Unplaced::Drop,
        Touches::Decided,
        res,
        &|segs, faces, breaks| exact_loop(segs, faces, &origins, zone, breaks),
        &pinched,
        &mut |units| crate::boolean::paid(units, budget, stop),
    )
    .map_err(|e| match e {
        RegionBooleanError::Undecided if apart(&pinched) => RegionBooleanError::Pinched,
        other => other,
    })?;
    if built.iter().any(|b| apart(b.region.pinches())) {
        return Err(RegionBooleanError::Pinched.into());
    }
    let mut profiles: Vec<Profile> = Vec::with_capacity(built.len());
    for b in built {
        let region = b.region;
        let of = |faces: &[usize]| {
            sorted(
                faces
                    .iter()
                    .filter_map(|&f| origins.get(f).map(Origin::piece))
                    .collect(),
            )
        };
        profiles.push(Profile {
            region,
            outer_pieces: of(&b.outer_faces.a),
            hole_pieces: b.hole_faces.iter().map(|h| of(&h.a)).collect(),
        });
    }
    profiles.sort_by(|p, q| {
        p.outer_pieces
            .first()
            .cmp(&q.outer_pieces.first())
            .then(p.region.area().total_cmp(&q.region.area()))
    });
    Ok(Profiles {
        profiles,
        joins: joined.joins,
        basis: (!cuts.touched.is_empty()).then_some(Basis::Sampled {
            owed: Owed::ChordTouch,
        }),
    })
}

/// Samples of the curve between a chord's ends that [`chord_crossing_from_sampling`] looks
/// at (the pin's `CHORD_SIDE_SAMPLES`, sketch `profiles.rs`).
const CHORD_SIDE_SAMPLES: usize = 16;

/// Whether `chord`, an atom of a chord of an ellipse arc or a cubic, crosses `other`, an
/// atom of an input line, arc or circle, only because it is straight: one end of the chord
/// lies on `other`'s carrier (within `tol`), the other end lies off it, and the curve between
/// the two ends never gets more than `tol` to the far side. The chord then cuts across a
/// bulge of `other` the curve only touches (a cubic tangent to an arc where both end). Gives
/// the chord's end on `other`: a crossing there is the touch, one further along the chord is
/// sampling. The pin's `chord_crossing_from_sampling` (sketch `profiles.rs`), on the exact
/// chord parameters where the pin finds them by the closest point; uncertified between the
/// samples ([`Owed::ChordTouch`]).
fn chord_crossing_from_sampling(
    chord: &Atom,
    other: &Atom,
    origins: &[Origin],
    tol: f64,
) -> Option<Point2> {
    let Some(&Origin::Chord { seg, s0, s1, .. }) = origins.get(chord.index()) else {
        return None;
    };
    if !matches!(origins.get(other.index()), Some(Origin::Plain(_))) {
        return None;
    }
    let (a, b) = chord.ends();
    let (sa, sb) = (other.side_of(a), other.side_of(b));
    let (on, s_off, t0, t1) = match (sa.abs() <= tol, sb.abs() <= tol) {
        (true, false) => (a, sb, s0, s1),
        (false, true) => (b, sa, s1, s0),
        _ => return None,
    };
    if !s_off.is_finite() {
        return None;
    }
    (1..CHORD_SIDE_SAMPLES)
        .all(|n| {
            let t = t0 + (t1 - t0) * n as f64 / CHORD_SIDE_SAMPLES as f64;
            let s = other.side_of(at(&seg, t));
            s.is_finite() && s * s_off.signum() >= -tol
        })
        .then_some(on)
}

/// The heading (tangent angle, signed curvature, as the arrangement's `heading`) of the
/// curve a chord stands for, leaving its end at `u` along the chord (`at_end` false) or
/// arriving there (`at_end` true): at a sampled touch the chord cuts across the curve it
/// touches, and the curve's own tangent and bend decide which side it lies on. The bend is
/// a central difference of the derivative (sampled, [`Owed::ChordTouch`]). `None` when `o`
/// is not a chord.
fn chord_heading(o: &Origin, u: Point2, at_end: bool) -> Option<(f64, f64)> {
    let &Origin::Chord {
        seg,
        s0,
        s1,
        ends: [u0, u1],
        ..
    } = o
    else {
        return None;
    };
    let (su, so) = if dist(u0, u) <= dist(u1, u) {
        (s0, s1)
    } else {
        (s1, s0)
    };
    // Travel runs with the parameter when it leaves `u` toward `so`, or arrives from it.
    let forward = (so > su) != at_end;
    let sign = if forward { 1.0 } else { -1.0 };
    let d = seg.derivative_at(su);
    let h = 1e-6;
    let (lo, hi) = ((su - h).max(0.0), (su + h).min(1.0));
    let (dl, dh) = (seg.derivative_at(lo), seg.derivative_at(hi));
    let dd = Vec2::new((dh.x - dl.x) / (hi - lo), (dh.y - dl.y) / (hi - lo));
    let len = d.length();
    if len.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) || !len.is_finite() {
        return None;
    }
    let bend = (d.x * dd.y - d.y * dd.x) / (len * len * len);
    Some((scx_num::fmath::atan2(sign * d.y, sign * d.x), sign * bend))
}

/// Chords a cubic is drawn with while the arrangement is cut, as the pin samples a span
/// (`curves.rs` `SPAN_SAMPLES`).
const CUBIC_CHORDS: usize = 24;

/// Chords a whole turn of an ellipse is drawn with (the pin's `ellipse_polyline`, four
/// spans of [`CUBIC_CHORDS`]); an arc takes its share, at least two.
const ELLIPSE_TURN_CHORDS: u32 = 96;

/// Where a flat piece of the arrangement came from.
#[derive(Debug, Clone, Copy)]
// perf: a chord carries its general segment by value (a `Copy` value; a Bézier's controls
// make `Segment` the largest variant); one per chord, a few dozen per general segment
#[allow(clippy::large_enum_variant)]
pub(crate) enum Origin {
    /// An input line, arc or circle, as joined.
    Plain(usize),
    /// The chord from `s0` to `s1` (the parameter of [`Segment::point_at`]) of `seg`, the
    /// input ellipse arc or cubic `piece` as joined.
    Chord {
        piece: usize,
        seg: Segment,
        s0: f64,
        s1: f64,
        /// The chord's ends as drawn, [`at`] `s0` and `s1`: kept so the chord is read without
        /// evaluating the curve again (PF2427: a loop's segments were each matched against
        /// every chord, evaluating a degree-7 Bézier at both ends of each, 14 s for one
        /// Boolean).
        ends: [Point2; 2],
    },
}

impl Origin {
    const fn piece(&self) -> usize {
        match *self {
            Self::Plain(p) | Self::Chord { piece: p, .. } => p,
        }
    }
}

/// How many chords stand for the general segment `seg`.
pub(crate) fn chords(seg: &Segment) -> usize {
    match seg.ellipse_angles() {
        Some((_, sweep)) => {
            let need = f64::from(ELLIPSE_TURN_CHORDS) * sweep.abs() / TAU;
            (2..ELLIPSE_TURN_CHORDS)
                .find(|&n| f64::from(n) >= need)
                .unwrap_or(ELLIPSE_TURN_CHORDS) as usize
        }
        None => CUBIC_CHORDS,
    }
}

/// The chord ends of a general piece in `n` chords, `0` to `1`, with each of `touches` (its
/// tangent points, ascending in `(0, 1)`) among them: a touch within a quarter chord of an
/// even cut takes that cut's place, else it is a cut of its own.
fn chord_params(n: usize, touches: &[f64]) -> Vec<f64> {
    let step = 1.0 / n as f64;
    let mut cuts: Vec<f64> = (0..=n).map(|i| i as f64 * step).collect();
    for &t in touches {
        let i = (t / step).round() as usize;
        match cuts.get_mut(i) {
            Some(c) if i > 0 && i < n && (t - *c).abs() <= 0.25 * step => *c = t,
            _ => cuts.push(t),
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts
}

/// The point of `seg` at `s`, its own ends exactly at 0 and 1.
pub(crate) fn at(seg: &Segment, s: f64) -> Point2 {
    if s <= 0.0 {
        seg.start()
    } else if s >= 1.0 {
        seg.end()
    } else {
        seg.point_at(s)
    }
}

/// A stretch of a general input piece in a traced loop: from parameter `a` to `b`.
#[derive(Debug, Clone, Copy)]
struct Run {
    piece: usize,
    seg: Segment,
    a: f64,
    b: f64,
}

/// A run's end carried to the vertex `to` where the run `other` (its piece `seg`) ends, at
/// parameter `at`.
#[derive(Debug, Clone, Copy)]
struct Lead {
    to: Point2,
    seg: Segment,
    at: f64,
}

impl Run {
    /// Whether `next` carries on along the same piece from where this one ends.
    fn continues(&self, next: &Self) -> bool {
        self.piece == next.piece
            && (self.b - next.a).abs() <= PARAM_EPS
            && (self.b - self.a).signum() == (next.b - next.a).signum()
    }
}

/// Parameters this close are one: well below a chord's share of `[0, 1]`.
const PARAM_EPS: f64 = 1e-9;

/// One item of a loop being restored: a segment as traced, or a run of a general piece.
#[derive(Debug, Clone, Copy)]
enum Item {
    Plain(Segment),
    Run(Run),
}

/// One traced loop with each run of its chords put back as the exact ellipse arc or cubic
/// between where it meets its neighbours (the pin's "sample, cut, restore exact":
/// `restore_exact`, `refine_crossing`, `exact_between`); `faces` are the flat pieces on it.
/// [`Region::new`] checks the result.
///
/// A run is not carried on through `breaks` (the pinches): a curve passing a pinch part way
/// along (a tangent point [`crate::touch_split`] found) keeps its vertex there.
fn exact_loop(
    segs: &[Segment],
    faces: &[usize],
    origins: &[Origin],
    zone: f64,
    breaks: &[Point2],
) -> Restored {
    let chords: Vec<Origin> = faces
        .iter()
        .filter_map(|&f| origins.get(f).copied())
        .filter(|o| matches!(o, Origin::Chord { .. }))
        .collect();
    exact_loop_on(segs, &chords, zone, breaks, None)
}

/// [`exact_loop`] against `chords` (all `Origin::Chord`) that the loop may lie on, however
/// they were gathered: a region Boolean gives every chord of both operands.
///
/// With the segments, for each, the traced segments it was made from ([`Restored::from`]).
/// No run is carried on through a vertex of `breaks`. With `glue` (a region Boolean's
/// [`Resolution::xsect`]), a vertex of one piece within it of another's run is glued to it
/// ([`glue_vertices`]).
pub(crate) fn exact_loop_on(
    segs: &[Segment],
    chords: &[Origin],
    zone: f64,
    breaks: &[Point2],
    glue: Option<f64>,
) -> Restored {
    let as_traced = || Restored {
        segs: segs.to_vec(),
        from: None,
    };
    if chords.is_empty() {
        return as_traced();
    }
    let mut tags: Vec<Option<Run>> = Vec::with_capacity(segs.len());
    for s in segs {
        let prev = tags.last().copied().flatten();
        tags.push(on_chords(s, chords, zone, prev.as_ref()));
    }
    let n = segs.len();
    let at_break = |i: usize| segs.get(i).is_some_and(|s| breaks.contains(&s.start()));
    let joins = |i: usize| -> bool {
        let prev = tags.get((i + n - 1) % n).copied().flatten();
        let cur = tags.get(i).copied().flatten();
        !at_break(i) && matches!((prev, cur), (Some(p), Some(c)) if p.continues(&c))
    };
    // A loop all of one piece has no place to start a run; it is left as chords, which a
    // general piece (a cubic within a half turn, an ellipse arc short of a turn) never is.
    let Some(first) = (0..n).find(|&i| !joins(i)) else {
        return as_traced();
    };
    let mut items: Vec<Item> = Vec::new();
    // For each item, the first traced segment it holds and how many.
    let mut spans: Vec<(usize, usize)> = Vec::new();
    for k in 0..n {
        let i = (first + k) % n;
        let (Some(seg), tag) = (segs.get(i), tags.get(i).copied().flatten()) else {
            continue;
        };
        match (tag, items.last_mut()) {
            (Some(t), Some(Item::Run(r))) if !at_break(i) && r.continues(&t) => {
                r.b = t.b;
                if let Some(span) = spans.last_mut() {
                    span.1 += 1;
                }
            }
            (Some(t), _) => {
                items.push(Item::Run(t));
                spans.push((i, 1));
            }
            (None, _) => {
                items.push(Item::Plain(*seg));
                spans.push((i, 1));
            }
        }
    }
    let m = items.len();
    if m > 1 {
        for i in 0..m {
            let j = (i + 1) % m;
            if let (Some(&x), Some(&y)) = (items.get(i), items.get(j)) {
                let (x, y) = meet(x, y);
                if let Some(slot) = items.get_mut(i) {
                    *slot = x;
                }
                if let Some(slot) = items.get_mut(j) {
                    *slot = y;
                }
            }
        }
    }
    let leads = match glue {
        Some(reach) => {
            let mut leads = glue_vertices(&mut items, zone, reach);
            moved_ends(&items, (zone, reach), &mut leads);
            leads
        }
        None => Vec::new(),
    };
    let mut out = Vec::with_capacity(items.len());
    let mut from = Vec::with_capacity(items.len());
    for (k, (it, &(first, count))) in items.iter().zip(&spans).enumerate() {
        let before = out.len();
        match *it {
            Item::Plain(s) => out.push(s),
            Item::Run(r) => led(&r, leads.get(k).unwrap_or(&[None, None]), zone, &mut out),
        }
        let made = out.len() - before;
        from.extend((0..made).map(|_| Made {
            first,
            count,
            part: made > 1,
        }));
    }
    Restored {
        segs: out,
        from: Some(from),
    }
}

/// The vertices of `items` where a run of one piece meets another piece's run within `reach`
/// of it (the pin's 2D Boolean tolerance: [`Resolution::xsect`]), glued: the pin splits an
/// edge where a vertex of the other lies within its tolerance of it and does not intersect
/// edges that share a vertex (`test_and_split_two_edges`), so the two curves meet at the
/// vertex, the edge read back at the tolerance. Here (SolidCraft sc-911 G26 [45], PF4769: a
/// cut-out's cubic a hair outside a refit's, their sliver 1e-5 to 2e-5 wide):
///
/// - a run ending at its piece's end (a vertex) where the next starts on the zone cut the
///   vertex made in it, short of the vertex: the next is carried to the vertex over a short
///   part ([`Lead`], [`led`]), and the other way round;
/// - two runs each ending at its own piece's end, the two vertices past the zone and within
///   `reach` of each other (two drawings of nearly one curve that part slowly, each with a joint
///   there: the rims of a rolled sheet's two sides unrolled, PF5100): the later run is carried
///   to the earlier one's vertex the same way. Within the zone the region closes the two;
/// - a line between two runs, from where one crossed it to the vertex the other ends at, the
///   vertex within `reach` (and more than `zone`) of the first's curve and the line's middle
///   too: the first run ends at the vertex's foot instead and the line runs from there to the
///   vertex. The line from the crossing lies along the curve and pinches against the other
///   run (the vertex 1.2e-5 off the curve, the line 4e-5 long); from the foot it is the
///   gap's own width, square to the curve.
///
/// Only cubic runs are glued. Returns, for each item, where its start and its end are carried.
fn glue_vertices(items: &mut [Item], zone: f64, reach: f64) -> Vec<[Option<Lead>; 2]> {
    let m = items.len();
    let mut leads: Vec<[Option<Lead>; 2]> = vec![[None, None]; m];
    let cubic = |r: &Run| matches!(r.seg, Segment::Cubic { .. });
    for i in 0..m {
        let j = (i + 1) % m;
        let (Some(&Item::Run(r)), Some(&Item::Run(t))) = (items.get(i), items.get(j)) else {
            continue;
        };
        let (v, w) = (at(&r.seg, r.b), at(&t.seg, t.a));
        if r.piece == t.piece || v == w || dist(v, w) > reach {
            continue;
        }
        // Each run at its own piece's end: two vertices, one of each drawing. Within the zone
        // the region closes them as one; past it the later run is carried.
        let both = at_end(r.b) && at_end(t.a);
        if both && dist(v, w) <= zone {
            continue;
        }
        if at_end(r.b) && cubic(&t) {
            if let Some([start, _]) = leads.get_mut(j) {
                *start = Some(Lead {
                    to: v,
                    seg: r.seg,
                    at: r.b,
                });
            }
        } else if at_end(t.a)
            && cubic(&r)
            && let Some([_, end]) = leads.get_mut(i)
        {
            *end = Some(Lead {
                to: w,
                seg: t.seg,
                at: t.a,
            });
        }
    }
    if m < 3 {
        return leads;
    }
    for i in 0..m {
        let (l, n) = ((i + 1) % m, (i + 2) % m);
        let (
            Some(&Item::Run(r)),
            Some(&Item::Plain(Segment::Line { start, end })),
            Some(&Item::Run(t)),
        ) = (items.get(i), items.get(l), items.get(n))
        else {
            continue;
        };
        if r.piece == t.piece {
            continue;
        }
        let mid = Point2::new(0.5 * (start.x + end.x), 0.5 * (start.y + end.y));
        // Where on `run`, past `from` towards `to`, the vertex `v` has its foot, the vertex
        // and the line's middle within `reach` of the run's curve.
        let onto = |run: &Run, v: Point2, from: f64, to: f64| -> Option<f64> {
            if !cubic(run) {
                return None;
            }
            let s = nearest(&run.seg, v, to);
            let off = |p: Point2, s: f64| dist(at(&run.seg, s), p);
            let d = off(v, s);
            let ahead = (s - from) * (to - from) > 0.0;
            (s > 0.0
                && s < 1.0
                && ahead
                && d > zone
                && d <= reach
                && off(mid, nearest(&run.seg, mid, to)) <= reach)
                .then_some(s)
        };
        let glued = if at_end(t.a)
            && let Some(s) = onto(&r, end, r.a, r.b)
        {
            let r = Run { b: s, ..r };
            Some((i, Item::Run(r), Segment::line(at(&r.seg, s), end)))
        } else if at_end(r.b)
            && let Some(s) = onto(&t, start, t.b, t.a)
        {
            let t = Run { a: s, ..t };
            Some((n, Item::Run(t), Segment::line(start, at(&t.seg, s))))
        } else {
            None
        };
        if let Some((k, run, line)) = glued {
            if let Some(slot) = items.get_mut(k) {
                *slot = run;
            }
            if let Some(slot) = items.get_mut(l) {
                *slot = Item::Plain(line);
            }
        }
    }
    leads
}

/// Each run of `items` ending at its curve's end where the plain segment next to it starts
/// (or ends) off that end, past the `zone` and within `reach`: carried there ([`Lead`]), where
/// no other lead carries that end. A chorded curve's vertex read onto a line of the other
/// operand moves to its foot there (PF4970, `boolean::read_lines`), as the pin's glued vertex
/// moves; the curve, put back exact, ends at its own vertex, and is carried over a short part
/// to the moved one. A vertex is only moved past the zone: an end within the zone of the
/// plain segment's is that vertex, as two operands' drawings of one corner a rounding apart
/// are (PF5277, SolidCraft's torn bend ends against their flanges, 4e-10 apart), and is not
/// carried, which would leave a piece of the curve about a zone long at the corner.
fn moved_ends(items: &[Item], (zone, reach): (f64, f64), leads: &mut [[Option<Lead>; 2]]) {
    let m = items.len();
    if m < 2 {
        return;
    }
    for i in 0..m {
        let j = (i + 1) % m;
        match (items.get(i), items.get(j)) {
            (Some(&Item::Run(r)), Some(&Item::Plain(p))) if at_end(r.b) => {
                let (v, to) = (at(&r.seg, r.b), p.start());
                if dist(v, to) > zone
                    && dist(v, to) <= reach
                    && let Some([_, end @ None]) = leads.get_mut(i)
                {
                    *end = Some(Lead {
                        to,
                        seg: p,
                        at: 0.0,
                    });
                }
            }
            (Some(&Item::Plain(p)), Some(&Item::Run(t))) if at_end(t.a) => {
                let (v, to) = (at(&t.seg, t.a), p.end());
                if dist(v, to) > zone
                    && dist(v, to) <= reach
                    && let Some([start @ None, _]) = leads.get_mut(j)
                {
                    *start = Some(Lead {
                        to,
                        seg: p,
                        at: 1.0,
                    });
                }
            }
            _ => {}
        }
    }
}

/// How far apart, in zones, a run and the curve it is carried to are where the part carried
/// ends: clear of the zone, so the rest of the run is proved apart from that curve.
const LEAD_CLEAR: f64 = 1.1;

/// The length of the control polygon of `r`'s curve from `s` to `k`: no less than the curve's
/// own there, and no more over a part of the range than over the whole.
fn polygon_length(seg: &Segment, s: f64, k: f64) -> f64 {
    match part(seg, s, k) {
        Segment::Cubic { start, c1, c2, end } => dist(start, c1) + dist(c1, c2) + dist(c2, end),
        // Only cubics are carried.
        _ => f64::INFINITY,
    }
}

/// `r` as its exact curve into `out` ([`halves`]), a short first or last part of it carried
/// to the vertex its end is glued to ([`Lead`]): the gap closed over that part alone, not
/// along the whole run, as [`Region::new`]'s closing does (the end moved with its handle,
/// which shifts a long curve's whole length and the area along it). The part runs from the
/// end to where the run first lies `LEAD_CLEAR` zones from the other curve, its length (its
/// control polygon's, whatever the curve's speed there) doubled from four gaps until it does,
/// at most half the run's parameters; the rest of the run, not a neighbour of the other curve,
/// is then proved apart from it. The part turns by about the gap over its length and moves
/// about half the gap times its length of area.
///
/// Where no such part is found, a gap within the zone is left for the region to close. Past
/// the zone, what is left of the run is carried whole where its control polygon is no longer
/// than the gap: it is the step from one curve to the other, as where two drawings' joints lie
/// a little apart along the curve too (PF5100). A longer run is left where it is, and the
/// region refuses it as open.
fn led(r: &Run, leads: &[Option<Lead>; 2], zone: f64, out: &mut Vec<Segment>) {
    let gap = |s: f64, lead: &Lead| dist(lead.to, at(&r.seg, s));
    // The parameter from `s` toward `toward` where the run is clear of the lead's curve.
    let clear = |s: f64, toward: f64, lead: &Lead| -> Option<f64> {
        let gap = gap(s, lead);
        let half = s + 0.5 * (toward - s);
        let most = polygon_length(&r.seg, s, half);
        if gap == 0.0 || !most.is_finite() {
            return None;
        }
        let mut len = 4.0 * gap;
        let mut near = lead.at;
        let mut from = s;
        while len <= most {
            // Where the polygon from `s` is `len` long: it only grows with the part.
            let (mut lo, mut hi) = (from, half);
            loop {
                let mid = lo + 0.5 * (hi - lo);
                if mid == lo || mid == hi {
                    break;
                }
                if polygon_length(&r.seg, s, mid) < len {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let p = at(&r.seg, hi);
            near = nearest(&lead.seg, p, near);
            if dist(at(&lead.seg, near), p) >= LEAD_CLEAR * zone {
                return Some(hi);
            }
            from = hi;
            len *= 2.0;
        }
        None
    };
    let (mut a, mut b) = (r.a, r.b);
    let mut head = None;
    let mut tail = None;
    if let Some(lead) = &leads[0]
        && let Some(k) = clear(r.a, r.b, lead)
    {
        head = Some(moved(part(&r.seg, r.a, k), Some(lead.to), None));
        a = k;
    }
    if let Some(lead) = &leads[1]
        && let Some(k) = clear(r.b, a, lead)
    {
        tail = Some(moved(part(&r.seg, k, r.b), None, Some(lead.to)));
        b = k;
    }
    // An end not carried over a part: carried with all that is left, where that is the step.
    let left = polygon_length(&r.seg, a, b);
    let whole = |cut: &Option<Segment>, lead: &Option<Lead>, s: f64| {
        let lead = lead.as_ref().filter(|_| cut.is_none())?;
        let gap = gap(s, lead);
        (gap > zone && left <= gap).then_some(lead.to)
    };
    let (start, end) = (whole(&head, &leads[0], r.a), whole(&tail, &leads[1], r.b));
    out.extend(head);
    halves(moved(part(&r.seg, a, b), start, end), HALVINGS, out);
    out.extend(tail);
}

/// The cubic `seg` with its start, and its end, moved where given, its handles kept: the
/// curve moves by the end's shift times `(1 - t)^3` (or `t^3`), a quarter of it on average.
/// Anything else as it is.
fn moved(seg: Segment, start: Option<Point2>, end: Option<Point2>) -> Segment {
    match seg {
        Segment::Cubic {
            start: p0,
            c1,
            c2,
            end: p3,
        } => Segment::cubic(start.unwrap_or(p0), c1, c2, end.unwrap_or(p3)),
        other => other,
    }
}

/// A traced loop with its exact curves put back ([`exact_loop_on`]).
pub(crate) struct Restored {
    /// The loop's segments.
    pub(crate) segs: Vec<Segment>,
    /// For each segment, the traced segments it was made from; `None` where they are the
    /// traced segments themselves, one each in order.
    pub(crate) from: Option<Vec<Made>>,
}

/// The traced segments one restored segment was made from: `count` of them from `first`,
/// round the loop.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Made {
    pub(crate) first: usize,
    pub(crate) count: usize,
    /// Whether it is one of several parts the run was cut into (a cubic halved).
    pub(crate) part: bool,
}

/// Times a restored cubic is halved at most to bring each part's tangent within an open
/// half turn.
pub(crate) const HALVINGS: u32 = 4;

/// `seg` into `out`, a cubic whose tangent turns a half turn or more (a span leaving
/// square to its chord at both ends, as a fitted spline's often does) halved until each
/// part turns less, as a [`Region`] takes it.
pub(crate) fn halves(seg: Segment, depth: u32, out: &mut Vec<Segment>) {
    match seg {
        Segment::Cubic { start, c1, c2, end }
            if depth > 0 && !crate::general::cubic_turns_less_than_half(&seg) =>
        {
            let (a, b) = split([start, c1, c2, end], 0.5);
            // a cusp cut at the middle leaves the parts meeting tail to tail: kept whole
            if cusp_between(&a, &b) {
                out.push(seg);
                return;
            }
            for [p0, p1, p2, p3] in [a, b] {
                halves(Segment::cubic(p0, p1, p2, p3), depth - 1, out);
            }
        }
        Segment::Bezier(b) if depth > 0 && !crate::general::cubic_turns_less_than_half(&seg) => {
            let (lo, hi) = (sub_bezier(&b, 0.0, 0.5), sub_bezier(&b, 0.5, 1.0));
            if let (Segment::Bezier(l), Segment::Bezier(h)) = (&lo, &hi)
                && cusp_between(l.controls(), h.controls())
            {
                out.push(seg);
                return;
            }
            halves(lo, depth - 1, out);
            halves(hi, depth - 1, out);
        }
        // Past HALVINGS a part still turning a half turn or more is kept unsplit: a looser
        // bound only (no other route is tried), and the Region reading it refuses it by
        // name (Degenerate::Turns), as it refuses any such general segment.
        _ => out.push(seg),
    }
}

/// Whether the two halves of one curve, `a` then `b` (their control points), meet at a cusp:
/// the tangent leaving `a`'s end, its last non-zero leg (a handle collapsed on the joint is
/// no direction, the limit being the next leg), runs against the tangent leaving `b`'s start.
/// The halves of a curve that is smooth there share that direction; the tangent of the whole
/// reverses only where its derivative vanishes, which a collapsed handle at the cut shows and
/// an unhalved cubic cannot hide (PF3223). A cusp is no region's corner and stays refused.
fn cusp_between(a: &[Point2], b: &[Point2]) -> bool {
    let leg = |w: &[Point2]| match w {
        [p, q] if p != q => Some((q.x - p.x, q.y - p.y)),
        _ => None,
    };
    let before = a.windows(2).rev().find_map(leg);
    let after = b.windows(2).find_map(leg);
    match (before, after) {
        (Some(t), Some(u)) => t.0 * u.0 + t.1 * u.1 <= 0.0,
        _ => true,
    }
}

/// The run of a general piece a traced line lies on: its midpoint on one of `chords`
/// within `zone`, its ends on chords of the same piece; their parameters by the chords.
///
/// Where the line lies on chords of several pieces (two operands' curves read as one curve,
/// [`crate::boolean`]'s chord cuts, their chords through the same points) it stays on `prev`'s
/// piece, the run of the line before it, where that run continues onto it, so a stretch of one
/// curve is put back as one curve, not as pieces of each that do not meet (PF4746). Where no
/// run continues, the nearest chord's piece.
fn on_chords(s: &Segment, chords: &[Origin], zone: f64, prev: Option<&Run>) -> Option<Run> {
    let Segment::Line { start, end } = *s else {
        return None;
    };
    let mid = Point2::new(0.5 * (start.x + end.x), 0.5 * (start.y + end.y));
    let of = |piece: Option<usize>| -> Option<Run> {
        let (piece, seg, _) = nearest_on(chords, mid, piece, zone)?;
        let (_, _, a) = nearest_on(chords, start, Some(piece), zone)?;
        let (_, _, b) = nearest_on(chords, end, Some(piece), zone)?;
        Some(Run {
            piece,
            seg,
            a: snap(a),
            b: snap(b),
        })
    };
    if let Some(p) = prev
        && let Some(r) = of(Some(p.piece))
        && p.continues(&r)
    {
        return Some(r);
    }
    of(None)
}

/// The chord (of `piece` if given) nearest `p` within `zone`: its piece, its curve and the
/// curve's parameter at `p` by the chord.
fn nearest_on(
    chords: &[Origin],
    p: Point2,
    piece: Option<usize>,
    zone: f64,
) -> Option<(usize, Segment, f64)> {
    let mut best: Option<(f64, usize, Segment, f64)> = None;
    for o in chords {
        let Origin::Chord {
            piece: pc,
            seg,
            s0,
            s1,
            ends: [u, v],
        } = *o
        else {
            continue;
        };
        if piece.is_some_and(|q| q != pc) {
            continue;
        }
        let (q, t) = scx_num::line::nearest_on_segment_2d(p, u, v);
        let gap = dist(p, q);
        if gap <= zone && best.is_none_or(|(g, ..)| gap < g) {
            best = Some((gap, pc, seg, s0 + t * (s1 - s0)));
        }
    }
    best.map(|(_, pc, seg, s)| (pc, seg, s))
}

/// A parameter within [`PARAM_EPS`] of an end is that end.
fn snap(s: f64) -> f64 {
    if s.abs() <= PARAM_EPS {
        0.0
    } else if (s - 1.0).abs() <= PARAM_EPS {
        1.0
    } else {
        s
    }
}

/// Whether a run meets its neighbour at its piece's own end, which the join made exact.
fn at_end(s: f64) -> bool {
    s == 0.0 || s == 1.0
}

/// `x` ending where `y` starts, moved to where their exact curves meet: a run's parameter
/// to the crossing, a line's or an arc's end onto it.
fn meet(x: Item, y: Item) -> (Item, Item) {
    match (x, y) {
        (Item::Run(mut r), Item::Run(mut t)) => {
            if !(at_end(r.b) && at_end(t.a))
                && let Some((sb, ta)) = crossing(&r.seg, r.b, &t.seg, t.a)
            {
                r.b = sb;
                t.a = ta;
            }
            (Item::Run(r), Item::Run(t))
        }
        (Item::Run(mut r), Item::Plain(p)) => {
            if at_end(r.b) {
                return (x, y);
            }
            let s = on_carrier(&r.seg, r.b, &p).unwrap_or_else(|| nearest(&r.seg, p.start(), r.b));
            r.b = s;
            (Item::Run(r), Item::Plain(with_start(p, at(&r.seg, s))))
        }
        (Item::Plain(p), Item::Run(mut t)) => {
            if at_end(t.a) {
                return (x, y);
            }
            let s = on_carrier(&t.seg, t.a, &p).unwrap_or_else(|| nearest(&t.seg, p.end(), t.a));
            t.a = s;
            (Item::Plain(with_end(p, at(&t.seg, s))), Item::Run(t))
        }
        (Item::Plain(_), Item::Plain(_)) => (x, y),
    }
}

/// `p` with its start moved to `q`: a line's or an arc's (on its circle); anything else as it is.
fn with_start(p: Segment, q: Point2) -> Segment {
    match p {
        Segment::Line { end, .. } => Segment::line(q, end),
        Segment::Arc {
            centre, end, sense, ..
        } => Segment::arc(centre, q, end, sense),
        other => other,
    }
}

/// `p` with its end moved to `q`, as [`with_start`].
fn with_end(p: Segment, q: Point2) -> Segment {
    match p {
        Segment::Line { start, .. } => Segment::line(start, q),
        Segment::Arc {
            centre,
            start,
            sense,
            ..
        } => Segment::arc(centre, start, q, sense),
        other => other,
    }
}

/// Newton steps a crossing takes at most.
const NEWTON_STEPS: usize = 50;

/// `least`, or how near a point about `p` can be told to lie on a curve where that is more: far
/// from the origin the doubles are too coarse for `least`, and a crossing at a low angle would
/// never settle to it, leaving the cut where the chord crossed.
fn as_near_as_stored(p: Point2, least: f64) -> f64 {
    least.max(scx_num::certified::gamma(4) * (p.x.abs() + p.y.abs()))
}

/// The parameter near `s` where `seg` meets the line or circle `p` lies on: Newton on the
/// signed distance.
/// `None` where it does not settle within `[0, 1]`.
fn on_carrier(seg: &Segment, mut s: f64, p: &Segment) -> Option<f64> {
    for _ in 0..NEWTON_STEPS {
        let (c, d) = (seg.point_at(s), seg.derivative_at(s));
        let (f, df) = match *p {
            Segment::Line { start, end } => {
                let u = end - start;
                let len = u.length();
                if len == 0.0 {
                    return None;
                }
                (u.cross(c - start) / len, u.cross(d) / len)
            }
            Segment::Arc {
                centre, start, end, ..
            } => {
                let r = 0.5 * (dist(centre, start) + dist(centre, end));
                let w = c - centre;
                let rw = w.length();
                if rw == 0.0 {
                    return None;
                }
                (rw - r, w.dot(d) / rw)
            }
            _ => return None,
        };
        if df == 0.0 || !df.is_finite() {
            return None;
        }
        let step = f / df;
        s -= step;
        if !s.is_finite() {
            return None;
        }
        if step.abs() <= 1e-15 || f.abs() <= as_near_as_stored(c, 1e-13) {
            return (-PARAM_EPS..=1.0 + PARAM_EPS)
                .contains(&s)
                .then(|| snap(s.clamp(0.0, 1.0)));
        }
    }
    None
}

/// Where the general curves `a` (near its parameter `ta`) and `b` (near `tb`) cross:
/// Newton on both parameters (the pin's `refine_crossing`). `None` where it does not
/// settle within both curves.
fn crossing(a: &Segment, mut ta: f64, b: &Segment, mut tb: f64) -> Option<(f64, f64)> {
    for _ in 0..NEWTON_STEPS {
        let f = a.point_at(ta) - b.point_at(tb);
        if f.length() < as_near_as_stored(a.point_at(ta), 1e-11) {
            let inside = |t: f64| (-PARAM_EPS..=1.0 + PARAM_EPS).contains(&t);
            return (inside(ta) && inside(tb))
                .then(|| (snap(ta.clamp(0.0, 1.0)), snap(tb.clamp(0.0, 1.0))));
        }
        let da = a.derivative_at(ta);
        let db = b.derivative_at(tb) * -1.0;
        let det = da.cross(db);
        if det.abs() < 1e-14 * da.length().max(1e-300) * db.length().max(1e-300) {
            return None;
        }
        // Solve [da db] (dta, dtb) = -f.
        ta -= f.cross(db) / det;
        tb -= da.cross(f) / det;
        if !(ta.is_finite() && tb.is_finite()) {
            return None;
        }
    }
    None
}

/// The parameter of the point of `seg` nearest `p`, by Newton from `s` (the pin's
/// `local_param`), kept within the curve.
fn nearest(seg: &Segment, p: Point2, mut s: f64) -> f64 {
    for _ in 0..NEWTON_STEPS {
        let (q, d) = (seg.point_at(s), seg.derivative_at(s));
        let dd = d.dot(d);
        if dd < 1e-300 {
            break;
        }
        let step = (p - q).dot(d) / dd;
        s = (s + step).clamp(0.0, 1.0);
        if step.abs() < 1e-15 {
            break;
        }
    }
    snap(s)
}

/// The part of the general `seg` from parameter `a` to `b`, running from `a`'s end.
pub(crate) fn part(seg: &Segment, a: f64, b: f64) -> Segment {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    let p = match *seg {
        Segment::Cubic { start, c1, c2, end } => {
            let [p0, p1, p2, p3] = cubic_part([start, c1, c2, end], lo, hi);
            Segment::cubic(p0, p1, p2, p3)
        }
        Segment::Ellipse {
            centre,
            major,
            ratio,
            sense,
            ..
        } => Segment::ellipse(centre, major, ratio, [at(seg, lo), at(seg, hi)], sense),
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => conic_part([start, apex, end], weight, lo, hi),
        Segment::Bezier(b) => sub_bezier(&b, lo, hi),
        other => other,
    };
    if a <= b { p } else { p.reversed() }
}

/// The part of the rational quadratic `p` of middle weight `w` (end weights 1) between
/// parameters `lo` and `hi` (within `[0, 1]`), by de Casteljau's algorithm on its
/// homogeneous points, its end weights brought back to 1 (the middle one becomes
/// `w1 / sqrt(w0 w2)`).
///
/// Every part of a conic's arc lies on the same conic, so its weight is on the same side of
/// 1 (above for a hyperbola's, below for an ellipse's); but it tends to 1 as the part shrinks
/// (any short enough piece of a conic is a parabola's to first order), so the computed weight
/// of a very short part (a point, at `lo == hi`) can round to 1 or across it. Such a part is
/// the parabola of the same control points to rounding, carried as its exact cubic
/// ([`Segment::parabola`]): a choice by the weight computed, not a fallback. Nothing else can
/// fail: the weights stay positive (convex mixes of positive weights), so every point is
/// finite for finite controls.
fn conic_part(p: [Point2; 3], w: f64, lo: f64, hi: f64) -> Segment {
    let [a, b, c] = p;
    let h = [(a.x, a.y, 1.0), (b.x * w, b.y * w, w), (c.x, c.y, 1.0)];
    let mix = |x: (f64, f64, f64), y: (f64, f64, f64), t: f64| {
        (
            x.0 + t * (y.0 - x.0),
            x.1 + t * (y.1 - x.1),
            x.2 + t * (y.2 - x.2),
        )
    };
    let split = |q: [(f64, f64, f64); 3], t: f64| {
        let (d, e) = (mix(q[0], q[1], t), mix(q[1], q[2], t));
        let f = mix(d, e, t);
        ([q[0], d, f], [f, e, q[2]])
    };
    let head = if hi < 1.0 { split(h, hi).0 } else { h };
    let q = if lo > 0.0 && hi > 0.0 {
        split(head, lo / hi).1
    } else {
        head
    };
    let pt = |x: (f64, f64, f64)| Point2::new(x.0 / x.2, x.1 / x.2);
    let weight = q[1].2 / (q[0].2 * q[2].2).sqrt();
    let (start, apex, end) = (pt(q[0]), pt(q[1]), pt(q[2]));
    if (weight > 1.0) == (w > 1.0) && weight != 1.0 {
        // what Segment::rational checks holds: the weight is positive, not 1, and every point
        // and the weight are finite (convex mixes of finite points over positive weights)
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        }
    } else {
        Segment::parabola(start, apex, end)
    }
}

/// The part of the Bézier `b` between parameters `lo` and `hi`: the same degree (4 to
/// [`crate::MAX_BEZIER_DEGREE`], as `b`'s is, so a [`Segment::Bezier`] still).
fn sub_bezier(b: &scx_profile::Bezier, lo: f64, hi: f64) -> Segment {
    Segment::Bezier(b.part(lo, hi))
}

fn lerp(p: Point2, q: Point2, t: f64) -> Point2 {
    p + (q - p) * t
}

/// The Bézier `p` cut at `t` (de Casteljau): the part before, the part after.
fn split(p: [Point2; 4], t: f64) -> ([Point2; 4], [Point2; 4]) {
    let [p0, p1, p2, p3] = p;
    let (a, b, c) = (lerp(p0, p1, t), lerp(p1, p2, t), lerp(p2, p3, t));
    let (d, e) = (lerp(a, b, t), lerp(b, c, t));
    let f = lerp(d, e, t);
    ([p0, a, d, f], [f, e, c, p3])
}

/// The Bézier `p` between parameters `lo` and `hi`. Not `scx_nurbs::bezier::part`: by [`lerp`] a
/// coordinate that two neighbours share stays as it is to the bit, so what is drawn square to an
/// axis is cut square to it.
fn cubic_part(p: [Point2; 4], lo: f64, hi: f64) -> [Point2; 4] {
    let head = if hi < 1.0 { split(p, hi).0 } else { p };
    if lo <= 0.0 || hi <= 0.0 {
        head
    } else {
        split(head, lo / hi).1
    }
}

/// Whether `joined`, the piece `given` with its ends moved by the join, is a point the join
/// turned the long way round: a piece no longer than the zone whose moved ends crossed, so
/// the arc now runs nearly the whole circle. Such a piece is a point between its
/// neighbours, as the pin's sketch `profiles.rs` makes a piece no longer than the end join
/// tolerance one node (#14512: a split beside a line touching an arc leaves such arcs).
fn wrapped_by_join(joined: &Segment, given: Option<&Segment>, zone: f64) -> bool {
    let Some(given) = given else {
        return false;
    };
    let before = given.length_bound();
    before <= zone && joined.length_bound() > before + 2.0 * zone
}

fn sorted(mut v: Vec<usize>) -> Vec<usize> {
    v.sort_unstable();
    v.dedup();
    v
}

/// The vertices where exactly two kept pieces leave: an edge passing through, where two
/// pieces of one curve are one segment.
fn two_exits(kept: &[Kept]) -> BTreeSet<usize> {
    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
    for k in kept {
        *degree.entry(k.from.id).or_default() += 1;
    }
    degree
        .into_iter()
        .filter(|&(_, d)| d == 2)
        .map(|(v, _)| v)
        .collect()
}

/// One edge for each group of coinciding pieces, from the first piece's start to its end,
/// carrying the input pieces of the group.
fn edges_of(groups: &[Vec<Sub>]) -> Vec<Kept> {
    groups
        .iter()
        .filter_map(|g| {
            let rep = g.first()?;
            let mut a: Vec<usize> = g.iter().map(|s| s.face).collect();
            a.sort_unstable();
            a.dedup();
            Some(Kept {
                from: rep.from,
                to: rep.to,
                geo: rep.geo,
                faces: Pair { a, b: Vec::new() },
                srcs: Vec::new(),
                curves: Vec::new(),
                chord: false,
            })
        })
        .collect()
}

/// Which edges are bridges: removing one disconnects its ends (an edge between two
/// vertices that no cycle passes through). Depth-first low-link search over edges, with
/// no recursion; parallel edges are cycles, not bridges.
fn bridges(edges: &[Kept]) -> Vec<bool> {
    let mut adj: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (e, k) in edges.iter().enumerate() {
        if k.from.id == k.to.id {
            continue;
        }
        adj.entry(k.from.id).or_default().push((k.to.id, e));
        adj.entry(k.to.id).or_default().push((k.from.id, e));
    }
    let mut is_bridge = vec![false; edges.len()];
    let mut order: BTreeMap<usize, usize> = BTreeMap::new();
    let mut low: BTreeMap<usize, usize> = BTreeMap::new();
    for &root in adj.keys() {
        if order.contains_key(&root) {
            continue;
        }
        // Stack of (vertex, edge it was entered by, next neighbour to try).
        let mut stack: Vec<(usize, Option<usize>, usize)> = vec![(root, None, 0)];
        order.insert(root, order.len());
        low.insert(root, order.len() - 1);
        while let Some(&(v, via, next)) = stack.last() {
            let nbrs = adj.get(&v).map_or(&[][..], Vec::as_slice);
            if let Some(&(w, e)) = nbrs.get(next) {
                if let Some(top) = stack.last_mut() {
                    top.2 += 1;
                }
                if Some(e) == via {
                    continue;
                }
                if let Some(&ow) = order.get(&w) {
                    let lv = low.entry(v).or_insert(ow);
                    *lv = (*lv).min(ow);
                } else {
                    let n = order.len();
                    order.insert(w, n);
                    low.insert(w, n);
                    stack.push((w, Some(e), 0));
                }
            } else {
                stack.pop();
                if let (Some(&(parent, _, _)), Some(e)) = (stack.last(), via) {
                    let lv = low.get(&v).copied().unwrap_or(0);
                    let lp = low.entry(parent).or_insert(lv);
                    *lp = (*lp).min(lv);
                    if lv > order.get(&parent).copied().unwrap_or(0)
                        && let Some(b) = is_bridge.get_mut(e)
                    {
                        *b = true;
                    }
                }
            }
        }
    }
    is_bridge
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

    use super::{
        Item, Lead, Point2, Run, Segment, at, dist, glue_vertices, led, moved_ends, part,
        polygon_length,
    };

    fn hyperbola() -> Segment {
        let p = |x, y| Point2::new(x, y);
        Segment::rational(p(0.0, 0.0), p(1.0, 2.0), p(3.0, 0.0), 2.0).expect("a hyperbola arc")
    }

    #[test]
    fn a_part_of_a_hyperbola_arc_is_its_hyperbola_between_the_parameters() {
        let h = hyperbola();
        let Segment::Conic { weight, .. } = part(&h, 0.25, 0.75) else {
            panic!("a hyperbola arc's part is a hyperbola arc");
        };
        assert!(weight > 1.0 && weight < 2.0, "weight {weight}");
        let q = part(&h, 0.25, 0.75);
        for (s, t) in [(0.0, 0.25), (1.0, 0.75)] {
            let (a, b) = (q.point_at(s), h.point_at(t));
            assert!((a - b).length() < 1e-14, "{a:?} {b:?}");
        }
    }

    #[test]
    fn a_point_part_of_a_hyperbola_arc_rounds_to_its_parabola_never_the_whole_arc() {
        // lo == hi: the three homogeneous points coincide and the weight is exactly 1
        let h = hyperbola();
        let q = part(&h, 0.5, 0.5);
        let Segment::Cubic { start, end, .. } = q else {
            panic!("the parabola's cubic, got {q:?}");
        };
        let at = h.point_at(0.5);
        assert!((start - at).length() < 1e-14 && (end - at).length() < 1e-14);
    }

    #[test]
    fn a_part_of_a_bezier_keeps_its_degree() {
        let c: Vec<Point2> = (0..6)
            .map(|i| Point2::new(f64::from(i), f64::from(i * (5 - i))))
            .collect();
        let b = Segment::bezier(&c).expect("a quintic");
        let q = part(&b, 0.75, 0.25);
        let Segment::Bezier(p) = q else {
            panic!("a Bezier's part is a Bezier");
        };
        assert_eq!(p.degree(), 5);
        assert!((q.point_at(0.0) - b.point_at(0.75)).length() < 1e-13);
        assert!((q.point_at(1.0) - b.point_at(0.25)).length() < 1e-13);
    }

    const ZONE: f64 = 1e-5;
    const REACH: f64 = 2e-5;
    /// A gap between the two.
    const GAP: f64 = 1.5e-5;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn run(piece: usize, seg: Segment, (a, b): (f64, f64)) -> Item {
        Item::Run(Run { piece, seg, a, b })
    }

    /// Each item's segments once the vertices are glued.
    fn restored(mut items: Vec<Item>) -> Vec<Vec<Segment>> {
        let mut leads = glue_vertices(&mut items, ZONE, REACH);
        moved_ends(&items, (ZONE, REACH), &mut leads);
        let of = |(it, leads): (&Item, &[Option<Lead>; 2])| {
            let mut out = Vec::new();
            match it {
                Item::Plain(s) => out.push(*s),
                Item::Run(r) => led(r, leads, ZONE, &mut out),
            }
            out
        };
        items.iter().zip(&leads).map(of).collect()
    }

    /// `got` runs from `ends[0]` to `ends[1]` without a gap, and leaves `seg` only within a
    /// tenth of a millimetre of its ends: a run a hundred long is not moved along.
    fn held(got: &[Segment], seg: &Segment, ends: [Point2; 2]) {
        let (first, last) = (got.first().unwrap(), got.last().unwrap());
        assert_eq!([first.start(), last.end()], ends);
        for w in got.windows(2) {
            assert!(dist(w[0].end(), w[1].start()) < 1e-12);
        }
        let curve: Vec<Point2> = (0..=20_000)
            .map(|i| at(seg, f64::from(i) / 20_000.0))
            .collect();
        for q in got
            .iter()
            .flat_map(|g| (0..=64).map(|i| at(g, f64::from(i) / 64.0)))
        {
            if ends.iter().all(|e| dist(q, *e) > 0.1) {
                let off = curve.windows(2).map(|w| {
                    let (d, e) = (w[1] - w[0], q - w[0]);
                    let t = (e.dot(d) / d.dot(d)).clamp(0.0, 1.0);
                    (e - d * t).length()
                });
                let off = off.fold(f64::INFINITY, f64::min);
                assert!(off < 1e-7, "{q:?} {off:e}");
            }
        }
    }

    /// A curve a hundred long whose parameter starts slowly (a handle of 2e-5) is carried over
    /// a short part all the same, never whole: next to another curve, next to a line, at
    /// either end, at both, and run either way.
    #[test]
    fn a_long_run_that_starts_slowly_is_carried_over_a_short_part_only() {
        let from = Segment::cubic(p(-3.0, GAP), p(-2.0, GAP + 0.1), p(-1.0, GAP), p(0.0, GAP));
        let slow = Segment::cubic(p(0.0, 0.0), p(2e-5, 0.0), p(50.0, 0.2), p(100.0, 0.0));
        let back = Segment::cubic(p(100.0, 0.0), p(50.0, 0.2), p(2e-5, 0.0), p(0.0, 0.0));
        for (seg, over) in [(slow, (0.0, 1.0)), (back, (1.0, 0.0))] {
            // After another drawing's curve.
            let got = restored(vec![run(0, from, (0.0, 1.0)), run(1, seg, over)]);
            held(&got[1], &slow, [p(0.0, GAP), p(100.0, 0.0)]);
            // After a line.
            let line = Item::Plain(Segment::line(p(-3.0, GAP), p(0.0, GAP)));
            let got = restored(vec![line, run(1, seg, over)]);
            held(&got[1], &slow, [p(0.0, GAP), p(100.0, 0.0)]);
            // Before one.
            let line = Item::Plain(Segment::line(p(0.0, GAP), p(-3.0, GAP)));
            let got = restored(vec![run(1, seg, (over.1, over.0)), line]);
            held(&got[0], &slow, [p(100.0, 0.0), p(0.0, GAP)]);
        }
        // Slow at both ends, a line off each.
        let both = Segment::cubic(
            p(0.0, 0.0),
            p(2e-5, 0.0),
            p(100.0 - 2e-5, 0.0),
            p(100.0, 0.0),
        );
        let got = restored(vec![
            Item::Plain(Segment::line(p(-3.0, GAP), p(0.0, GAP))),
            run(1, both, (0.0, 1.0)),
            Item::Plain(Segment::line(p(100.0, GAP), p(103.0, GAP))),
        ]);
        held(&got[1], &both, [p(0.0, GAP), p(100.0, GAP)]);
    }

    /// The step from one curve to the other, a run shorter than the gap, is carried whole; a
    /// long run beside the other curve all along, no part of it clear, is left where it is.
    #[test]
    fn only_a_run_no_longer_than_the_gap_is_carried_whole() {
        let lead = |to: f64, x: f64| {
            let seg = Segment::line(p(0.0, to), p(x, to));
            Some(Lead {
                to: p(0.0, to),
                seg,
                at: 0.0,
            })
        };
        let flat =
            |x: f64| Segment::cubic(p(0.0, 0.0), p(x / 3.0, 0.0), p(x / 1.5, 0.0), p(x, 0.0));
        let carried = |x: f64, lead: Option<Lead>| {
            let r = Run {
                piece: 1,
                seg: flat(x),
                a: 0.0,
                b: 1.0,
            };
            let mut out = Vec::new();
            led(&r, &[lead, None], ZONE, &mut out);
            out[0].start()
        };
        let step = 6.8e-6;
        assert!(polygon_length(&flat(step), 0.0, 1.0) < GAP);
        assert_eq!(p(0.0, GAP), carried(step, lead(GAP, step)));
        // 1.05 zones off all along: past the zone, and nowhere clear.
        let near = 1.05 * ZONE;
        assert_eq!(p(0.0, 0.0), carried(100.0, lead(near, 100.0)));
        // Just longer than the gap, and just shorter.
        assert_eq!(p(0.0, 0.0), carried(1.01 * near, lead(near, 1.0)));
        assert_eq!(p(0.0, near), carried(0.99 * near, lead(near, 1.0)));
    }
}
