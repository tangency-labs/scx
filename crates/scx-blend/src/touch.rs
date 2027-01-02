// Written for solidcorex. Apache-2.0.
//! Rails of two blends that meet at a point on a support they share (row `LP1-NG7`; the
//! pin's `split_touching_rails`, tangency-labs/solidcraft#23835).
//!
//! Two rounds whose bands only touch leave the support between their rails pinched to a
//! point: the support's boundary there is one loop that passes through the touch twice, so
//! the point is a vertex of both rails. Each rail is split where another blend's rail on the
//! same support meets it ([`meetings`]), and the support's two loops through the vertex
//! become one ([`crate::insert`]). A meeting within one vertex's reach of a rail's end is at
//! that end: that rail is not split, and the other is split at that end. A meeting at an end
//! of both rails (a corner's, a join's) splits neither.
//!
//! **Rails that run together** (row `PF833`; tangency-labs/solidcraft#19502): two straight
//! rails of one line, or two arcs of one circle, may lie on each other over a stretch, as a full
//! round's do. An end of one inside the other, further than the reach from both its ends, splits
//! the other there ([`runs_along`]): from there one edge can be both rails. Closed form. Rails
//! along one B-spline or another conic are not split (row `PF959`, the pin's
//! `fillet_brep_pieces_along`).
//!
//! | pin (`session/touching_rails.rs`) | here |
//! |---|---|
//! | `split_touching_rails`: each rail split at `curve_contacts` with another blend's rail on its face | [`meetings`], the splits written with the rails ([`crate::insert`]) |
//! | `foot`: an end of one rail dropped on the other | the meeting's own parameter on the other rail: one search answers both |
//! | `rail_side`, `insert_rail_pieces_after`: the pseudo-B-rep's rail lists | none: a rail's pieces are its slot's, in spine order |
//!
//! Two rails that **cross** are not a touch: between their crossings each blend's band covers
//! the support the other keeps, and a body split there has faces that run through each other
//! (row `PF711`). [`Cross`] refuses them, before anything is written.
//!
//! **Proof.** Two straight rails one of which stays clear of the other's line, or on it, are
//! dropped, and two arcs of one circle. So is each other pair of rails on one support, of
//! different faces, proved apart, or to meet only at ends they share
//! ([`Curve::proved_places`]). What is searched below is a pair not so proved. A meeting found
//! is certified the only one where the proof gives one place inside, or, for a touch, where the
//! rails come within the reach on one stretch about it only, and have no other point in common
//! past the reach of it ([`Curve::meets_only_at`]). Else the result owes
//! [`RailMeetings`](scx_num::cert::Owed::RailMeetings) (row `PF853`), as it does where none is
//! found.
//!
//! **Search.** For two whole circles on a plane, [`whole_crossing`] first looks for a
//! crossing independently of where either circle starts. Otherwise the search uses
//! [`SAMPLES`] points per rail. A pair whose nearest samples lie further apart than the two
//! sample spacings cannot meet, and one whose nearest samples are an end of both within the
//! reach (neighbours on a chain, a corner's rails) meets there and is not searched for a
//! touch. Otherwise the nearest pair is refined by golden-section
//! search, the distance to the other rail itself a golden-section minimum around its sample:
//! a meeting is a point where the two lie within the reach, placed at the middle of the short
//! run over which they do ([`run_middle`], row `PF575`): rails whose bands overlap by less than the
//! reach cross twice in it and meet between. Rails that overlap by more, up to the pin's
//! tolerance (the join), meet at both crossings and run together between ([`lens`], row
//! `PF4355`). One meeting per pair is taken otherwise, and a pair not proved to meet at that one
//! place only is searched for its other touches ([`further`], #4103). Where the
//! nearest samples are an end both share and the rails come near again past it, the search
//! refines each other local nearest sample too (row `PF785`), so a touch inside two rails that
//! share an end is found and splits them, as the pin's every `curve_contacts` point does.
//! The nearest samples may lie away from the touch, by where each rail starts: two whole circles
//! that touch are nearest at the samples that fall beside each other. Where this search finds no
//! meeting, the samples' distances to the other rail itself give the places to look at
//! ([`elsewhere`], #4103), so a touch is found wherever the seams lie. That search also takes a
//! touch of rails that part so slowly that they lie within the reach for a long run, as two
//! circles of nearly one radius do ([`parts`]).
//!
//! Two touches with a shallow stretch between them, a little past the reach, are two meetings. The
//! halves of a run start at points off it and may take both for one run, whose middle lies in the
//! stretch. So each run is cut where the rails are found to part past the reach between its nearest
//! point and its middle ([`run_middle`]), no meeting is put where they lie further apart than the
//! reach ([`met_about`]), and the places to look at are also read from the slopes of the distance at
//! the samples ([`dip`]) and from the samples within the reach on no run found ([`search`]).
//!
//! **Crossing.** A pair that comes within the reach is judged over its whole overlap, not at
//! the one meeting ([`crosses`]): the signed offset of one rail across the other, in the
//! support, at each sample near it, and at the least offset between samples. Rails that touch
//! keep one sign, to the reach that makes two points one vertex; rails that cross lie further
//! than it on both sides. A rail that ends on the other, or past it by less than the
//! resolution along itself, has the other on both its sides there and does not cross it ([`ends_at`], row
//! `PF14103`). Each is judged across the other: a rail that ends just past the
//! other shows it at its own end, where the other's nearest samples may lie either side of the
//! place and have no foot between. The sign is only compared with itself, so neither rail's kept side
//! is asked. Rails that never come within the reach share no vertex, and the room check
//! ([`crate::room`]) judges their blends. Rails that share an end do share a vertex: they are
//! judged too where they close up again past that end, or leave it nearly along each other.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use crate::flat::Halt;
use crate::unroll::Homing;
use crate::{BlendFace, FaceRail};
use scx_brep::FaceId;
use scx_curve::circle_gap::same_circle;
use scx_curve::proximity::{Overlap, Run};
use scx_curve::{Circle, Curve, CurveError, Foot, Inversion, Line};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// Points each rail is sampled at before the nearest pair is refined.
const SAMPLES: usize = 32;

/// The pin's band samples of a rail (`geometry_bands_clear_other_rails`): its sixteenths.
const BAND_SAMPLES: u32 = 16;

/// The pieces of a band rail, and the steps along its run, that bound the band's width
/// ([`band_width_bound`]; the pin's `RAIL_SUBDIV` and `EDGE_SAMPLES`).
const BAND_PIECES: u32 = 32;

/// The halvings of a rail's range [`straight_band_clear`] reads its boxes to: 1024 boxes at
/// the deepest, each a thousandth of the rail.
const CLEAR_DEPTH: u32 = 10;

/// The points of each rail [`reach_band_clear`] reads before the boxes: a rail nearer the
/// run at one of them than the band's rail stands off it at one of its own is refused there.
const PROBE_POINTS: u32 = 16;

/// The boxes of a band's rail its widest chord is read over ([`reach_band_clear`]): an arc
/// piece of a 1024th of a turn stands off its chord by under `2e-5` of its radius.
const REACH_PIECES: u32 = 1024;

/// Golden-section steps for each refinement: the bracket shrinks to 0.618^60 of a sample
/// spacing, below rounding.
const STEPS: usize = 60;

/// Bisection steps for the point crossed at, for the last point with a foot, and for each end
/// of a run within the reach: the bracket halves to 2^-40 of a sample, below rounding.
const HALVE: usize = 40;

/// How often a run within the reach is cut where the rails part past it ([`run_middle`]).
const SPLITS: usize = 3;

/// Golden-section steps for the place between two points of a run where the rails lie furthest apart:
/// the bracket closes to 1e-5 of itself, and the distance, level there, to 1e-10 of its change.
const HUMP: usize = 24;

/// One rail of a meeting: its chain, face and rail (0 or 1), the parameter on its curve,
/// and the end (0 or 1) the meeting is at, if it is at one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RailAt {
    pub(crate) chain: usize,
    pub(crate) face: usize,
    pub(crate) rail: usize,
    pub(crate) t: f64,
    pub(crate) end: Option<usize>,
}

/// Two rails of different faces on one support meeting at `point`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Meeting {
    pub(crate) a: RailAt,
    pub(crate) b: RailAt,
    pub(crate) point: Point3,
    /// How far each rail is from `point`.
    pub(crate) gap: f64,
    /// Whether it is proved the pair's only meeting.
    pub(crate) proved: bool,
    /// Whether the two run together from here ([`runs_along`]).
    pub(crate) along: bool,
}

/// What [`meetings`] found.
#[derive(Debug, Default)]
pub(crate) struct Met {
    pub(crate) at: Vec<Meeting>,
    /// The pairs of rails (chain, face, rail) found to meet nowhere inside, at samples only.
    pub(crate) open: Vec<[[usize; 3]; 2]>,
}

/// Two rails of different faces on one support that cross: their chains and faces, and where.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Cross {
    pub(crate) faces: [(usize, usize); 2],
    pub(crate) support: FaceId,
    pub(crate) point: Point3,
}

/// Why the rails' meetings are not answered.
#[derive(Debug)]
pub(crate) enum TouchError {
    Cross(Cross),
    /// Every pair that crosses does so past free ends of both blends' edges (the pin's
    /// `bands_crossing_past_ends`, #22798), in the order judged: none crosses elsewhere.
    PastEnds(Vec<Cross>),
    /// The band test's crossings of a rail and a band's rail ([`rail_in_band`]) are not read:
    /// the curves' meeting search refused for a cause other than the budget or a stop (only a
    /// range that is not finite or a NURBS weight that is not positive), as the pin propagates
    /// `curve_crossings`' error.
    Crossings {
        /// The support the two rails lie on.
        face: FaceId,
        /// The search's cause.
        cause: CurveError,
    },
    Exhausted(Exhausted),
    Stopped,
}

struct Sampled<'a> {
    chain: usize,
    face: usize,
    rail: usize,
    on: &'a FaceRail,
    curve: &'a Curve,
    over: Extent1d,
    points: Vec<Point3>,
    /// The largest distance between two consecutive samples.
    spacing: f64,
}

fn param(over: Extent1d, k: usize) -> f64 {
    over.min() + over.length() * (k as f64) / ((SAMPLES - 1) as f64)
}

/// The minimum of `g` over `[lo, hi]` by golden-section search of `steps` steps: its argument
/// and value.
fn golden(lo: f64, hi: f64, steps: usize, g: impl Fn(f64) -> f64) -> (f64, f64) {
    const R: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - R * (b - a);
    let mut d = a + R * (b - a);
    let (mut gc, mut gd) = (g(c), g(d));
    for _ in 0..steps {
        if gc <= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - R * (b - a);
            gc = g(c);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + R * (b - a);
            gd = g(d);
        }
    }
    if gc <= gd { (c, gc) } else { (d, gd) }
}

impl<'a> Sampled<'a> {
    fn of([chain, face, rail]: [usize; 3], on: &'a FaceRail) -> Self {
        let over = on.over();
        let points: Vec<Point3> = (0..SAMPLES)
            .map(|k| on.curve().point(param(over, k)))
            .collect();
        let spacing = points
            .windows(2)
            .map(|w| match w {
                [p, q] => (*q - *p).length(),
                _ => 0.0,
            })
            .fold(0.0, f64::max);
        Self {
            chain,
            face,
            rail,
            on,
            curve: on.curve(),
            over,
            points,
            spacing,
        }
    }

    /// Whether the rail's two ends are one point, to `reach`.
    fn closed(&self, reach: f64) -> bool {
        let [p, q] = [self.over.min(), self.over.max()].map(|t| self.curve.point(t));
        (p - q).length() <= reach
    }

    /// The rail's own parameter for `t`, a closed one's carried over its seam; `None` past an end.
    fn on(&self, closed: bool, t: f64) -> Option<f64> {
        let (lo, hi) = (self.over.min(), self.over.max());
        if !closed {
            Some(t).filter(|t| (lo..=hi).contains(t))
        } else if t < lo {
            Some(t + (hi - lo))
        } else if t > hi {
            Some(t - (hi - lo))
        } else {
            Some(t)
        }
    }
}

/// The meetings of every pair of rails of different faces on one support, `reach` the
/// distance within which two points are one vertex and `surface` a support's surface.
/// `join` (at least `reach`) is the distance within which two rails touch rather than cross
/// ([`judge`]): the pin's (`split_touching_rails` takes `curve_contacts` within the solvers'
/// largest tolerance, row `PF4327`), so rails whose bands overlap by less than it are no
/// crossing. `past` is how far a rail may end past another and still only stand on it, the
/// resolution ([`ends_at`], row `PF14103`). Where they overlap by less than `reach` they meet once, between their two
/// crossings; by more, they meet at both, and run together between ([`lens`], row `PF4355`).
/// `past_ends` says whether a crossing lies past free ends of both blends' edges (the pin's
/// band check, `FilletSession::bands_crossing_past_ends`, #22798): such a crossing is noted
/// and the other pairs are judged on, as the pin judges them; any other crossing refuses at
/// once.
///
/// # Errors
///
/// Two rails that cross ([`TouchError::Cross`]), or, where every crossing found lies past
/// free ends, those crossings ([`TouchError::PastEnds`]); a spent budget and a set `stop`.
pub(crate) fn meetings<'s>(
    all: &[Vec<BlendFace>],
    surface: impl Fn(FaceId) -> Option<&'s Surface>,
    past_ends: impl Fn(&Cross) -> bool,
    reach: f64,
    (join, past): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Met, TouchError> {
    let join = join.max(reach);
    // the rails, unsampled: a blend with no two faces' rails on one support, or only straight
    // ones that lie apart, pays nothing past this list
    let mut found = Vec::new();
    for (chain, got) in all.iter().enumerate() {
        for (face, f) in got.iter().enumerate() {
            for (rail, r) in f.rails().iter().enumerate() {
                if !r.is_pole() {
                    found.push((r.face(), chain, face, rail, r));
                }
            }
        }
    }
    let mut out = Met::default();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (i, a) in found.iter().enumerate() {
        for (j, b) in found.iter().enumerate().skip(i + 1) {
            if a.0 != b.0 || (a.1, a.2) == (b.1, b.2) {
                continue;
            }
            let [x, y] = [a, b].map(|r| ([r.1, r.2, r.3], r.4));
            if lines_miss((a.4.curve(), a.4.over()), (b.4.curve(), b.4.over()), reach)
                || one_circle(a.4.curve(), b.4.curve(), reach)
            {
                runs_along(x, y, reach, &mut out.at);
                runs_along(y, x, reach, &mut out.at);
            } else if let Some(run) = run_together(a.4, b.4, reach, budget, stop)? {
                run_ends(x, y, &run, reach, &mut out.at);
            } else {
                pairs.push((i, j));
            }
        }
    }
    if pairs.is_empty() {
        return Ok(out);
    }
    // the pairs not proved to meet nowhere but at ends they share, each with whether it is
    // proved to meet once inside
    let mut near = Vec::new();
    for (i, j) in pairs {
        budget.charge(1).map_err(TouchError::Exhausted)?;
        let (Some(a), Some(b)) = (found.get(i), found.get(j)) else {
            continue;
        };
        let places =
            a.4.curve()
                .proved_places(a.4.over(), b.4.curve(), b.4.over(), reach, stop)
                .map_err(|_| TouchError::Stopped)?;
        let inside = places.map(|p| p.iter().filter(|x| !x.ends).count());
        if inside != Some(0) {
            near.push((i, j, inside == Some(1)));
        }
    }
    let mut sampled: Vec<Option<Sampled<'_>>> = Vec::new();
    sampled.resize_with(found.len(), || None);
    for &(i, j, _) in &near {
        for k in [i, j] {
            let (Some(slot), Some(&(_, chain, face, rail, r))) = (sampled.get_mut(k), found.get(k))
            else {
                continue;
            };
            if slot.is_some() {
                continue;
            }
            *slot = Some(Sampled::of([chain, face, rail], r));
        }
    }
    let mut crossing: Vec<Cross> = Vec::new();
    // how each support closes on itself, read once for all its pairs
    let mut homings: BTreeMap<FaceId, Homing> = BTreeMap::new();
    for (i, j, once) in near {
        let (Some(Some(a)), Some(Some(b))) = (sampled.get(i), sampled.get(j)) else {
            continue;
        };
        let face = a.on.face();
        let on = surface(face);
        if let (Some(on), Entry::Vacant(x)) = (on, homings.entry(face)) {
            let homing = Homing::of(on, budget, stop).map_err(|e| match e {
                Halt::Exhausted(e) => TouchError::Exhausted(e),
                Halt::Stopped => TouchError::Stopped,
            })?;
            x.insert(homing);
        }
        let on = on.zip(homings.get(&face));
        let mut pay = Pay { budget, stop };
        match judge_all(a, b, on, ([reach, join], past), &mut pay)? {
            Ok(Some(met)) => {
                let proved = once || only_touch(a, b, met.point, join, stop)?;
                let more = if proved {
                    Vec::new()
                } else {
                    further(a, b, &met, [reach, join], &mut Pay { budget, stop })?
                };
                for met in core::iter::once(met).chain(more) {
                    let pair = match on {
                        Some(on) => lens(a, b, &met, on, reach, budget, stop)?,
                        None => None,
                    };
                    match pair {
                        Some(pair) => out.at.extend(pair),
                        None => out.at.push(Meeting { proved, ..met }),
                    }
                }
            }
            Ok(None) => out.open.push([a, b].map(|s| [s.chain, s.face, s.rail])),
            Err(point) => {
                let cross = Cross {
                    faces: [(a.chain, a.face), (b.chain, b.face)],
                    support: a.on.face(),
                    point,
                };
                if !past_ends(&cross) {
                    return Err(TouchError::Cross(cross));
                }
                crossing.push(cross);
            }
        }
    }
    if !crossing.is_empty() {
        return Err(TouchError::PastEnds(crossing));
    }
    Ok(out)
}

/// One edge of a band's run (the pin's band check, `geometry_bands_clear_other_rails`,
/// #18823): the blended edge and the edges of its tangent chain that meet it, each with which
/// of its ends are ends of the run (no other edge of the run shares them).
pub(crate) struct RunEdge<'a> {
    pub(crate) curve: &'a Curve,
    pub(crate) over: Extent1d,
    pub(crate) ends: [Point3; 2],
    pub(crate) free: [bool; 2],
}

/// A sample of a rail found inside another blend's band by [`rail_in_band`].
pub(crate) struct InBand {
    /// The sample.
    pub(crate) point: Point3,
    /// Its foot on the band's run.
    pub(crate) foot: Point3,
    /// The band's width at the sample (its chord from rail to run).
    pub(crate) width: f64,
    /// The free ends of the run edge the foot lies on, each with that edge's other end
    /// (the pin's `run_free_ends`), for the caller's #19967 test.
    pub(crate) free_ends: Vec<(Point3, Point3)>,
    /// Where the sample lies past an end of the band's own edge, in the band's run-on
    /// (#18563, [`past_end_inside`]): that end. The caller judges it further: on the face,
    /// at a corner (#21749, [`in_corner_wedge`]) or past a free end of the sample's own edge
    /// too (#22798).
    pub(crate) past_end: Option<Point3>,
    /// Where the piece of the rail the sample lies on crosses the band's rail, at each end of it
    /// that is such a place: the meetings this overlap runs from.
    pub(crate) meets: [Option<Point3>; 2],
}

impl InBand {
    /// Whether the overlap the sample is of runs from meetings of the two rails that are `past`
    /// alone: at least one end of its piece is a meeting, and every one that is is `past`.
    pub(crate) fn runs_from(&self, past: impl Fn(Point3) -> bool) -> bool {
        let mut met = self.meets.iter().flatten().peekable();
        met.peek().is_some() && met.all(|&q| past(q))
    }
}

/// The curve's certified boxes over `over` on [`BAND_PIECES`] pieces; `None` where one cannot be enclosed.
fn piece_boxes(curve: &Curve, over: Extent1d) -> Option<Vec<Extent3d>> {
    let mut out = Vec::with_capacity(BAND_PIECES as usize);
    for i in 0..BAND_PIECES {
        let at = |k: u32| over.min() + over.length() * (f64::from(k) / f64::from(BAND_PIECES));
        let (lo, hi) = (at(i), at(i + 1));
        if hi <= lo {
            continue;
        }
        let p = curve.enclose_over(lo, hi);
        out.push(Extent3d::from_corners(
            Point3::new(p.x.lo, p.y.lo, p.z.lo),
            Point3::new(p.x.hi, p.y.hi, p.z.hi),
        )?);
    }
    Some(out)
}

/// Certified enclosures of one kept curve.
struct Boxes {
    whole: Option<Extent3d>,
    pieces: Vec<Extent3d>,
}

impl Boxes {
    fn new(curve: &Curve, over: Extent1d) -> Option<Self> {
        let pieces = piece_boxes(curve, over)?;
        Some(Self {
            whole: pieces.iter().copied().reduce(Extent3d::union),
            pieces,
        })
    }

    fn apart(&self, other: &Self, gap: f64) -> bool {
        // Each piece is inside the union. Fall back to the same piece
        // comparisons when the two unions do not prove separation.
        self.whole
            .zip(other.whole)
            .is_some_and(|(x, y)| x.min_distance(&y) > gap)
            || self
                .pieces
                .iter()
                .all(|x| other.pieces.iter().all(|y| x.min_distance(y) > gap))
    }
}

/// One rail's bounds for a single call to the band check. Keep failed
/// enclosures as well, so every pair still falls through to the same tests.
#[derive(Default)]
pub(crate) struct BandBounds {
    rail: core::cell::OnceCell<Option<Boxes>>,
    width: core::cell::OnceCell<Option<f64>>,
    run: core::cell::OnceCell<Option<Vec<Boxes>>>,
}

impl BandBounds {
    fn boxes(&self, rail: &FaceRail) -> Option<&Boxes> {
        self.rail
            .get_or_init(|| Boxes::new(rail.curve(), rail.over()))
            .as_ref()
    }
}

/// Whether `rail` can hold no sample inside the band of `band` beside `run` (the pin's prune,
/// `band_reach_bound`, #16645), proved on certified piece boxes ([`BAND_PIECES`] a curve):
/// with `wide` a bound on the band's width ([`band_width_bound`]), a sample inside short of
/// the run by `apart` lies within `sqrt 2 wide` of the band's rail (its chord coordinate in
/// `(0, width)` and its distance to the run's point under `width`), and one within `apart` of
/// the run lies there. So a rail farther than `sqrt 2 wide + margin` from the band's rail and
/// farther than `apart + margin` from the run has none. False where a piece cannot be
/// enclosed.
pub(crate) fn band_clear(
    (a, rail): (&BandBounds, &FaceRail),
    (b, band): (&BandBounds, &FaceRail),
    run: &[RunEdge<'_>],
    apart: f64,
    margin: f64,
) -> bool {
    let Some(wide) = *b.width.get_or_init(|| band_width_bound(band, run)) else {
        return false;
    };
    let (Some(xs), Some(ys)) = (a.boxes(rail), b.boxes(band)) else {
        return false;
    };
    if !xs.apart(ys, core::f64::consts::SQRT_2 * wide + margin) {
        return false;
    }
    b.run
        .get_or_init(|| run.iter().map(|x| Boxes::new(x.curve, x.over)).collect())
        .as_ref()
        .is_some_and(|edges| edges.iter().all(|ys| xs.apart(ys, apart + margin)))
}

/// Whether no point of `rail` can lie inside the band of a straight `band` rail beside `run`
/// as [`rail_in_band`] judges a point (rows `PF2286`, the bands' strips): the closed form of
/// the band test where the band's rail is a line, proved on certified boxes, so a pass needs
/// no samples and owes no [`Owed::RailBand`](scx_num::cert::Owed::RailBand).
///
/// With `a + s u` the band's line over its kept part `s0 < s < s1`, `m` the unit normal of
/// `u` toward the run's first point and `n` the unit normal of both, a point `p` the test
/// finds inside has its nearest point `r` of the kept part strictly inside it, so
/// `p - r = d m + h n` square to `u`, `d = (p - a)·m`, `h = (p - a)·n`, and `p`'s own
/// parameter `(p - a)·u / u·u` lies in `(s0, s1)`: the band is the strip of its stations, as
/// the strip a blend of a straight edge takes off a plane is. The test also drops a point whose
/// `r` is within `tol` of an end, so the strip is read `tol` short at each: a rail along the
/// strip's very end is clear (row `PF14103`).
/// Beside the edge `|p - e| < |e - r|` for `e` the run's point
/// nearest `r`, so `|d| <= |p - r| < 2 |e - r| <= 2 W`, `W` the run's reach from the kept
/// part (each line of the run bounds it from the kept ends: the distance to a segment is
/// convex); past an end of the band's own edge (`own`, [`past_end_inside`]) `|p - r|` is
/// under the end's distance to the line. So no point is inside farther than `reach`, the
/// larger of those, toward the run. Every chord the test measures runs from `r` to a point
/// `q` of the run (its foot on the run, or past an end the end itself) and `p` is inside
/// only where `(p - r)·(q - r) > 0`. Where every point of the run has `(q - a)·m >= m0 > 0`
/// and `|(q - a)·n| <= n1`, that asks `d m0 > -|h| n1`: a point with `d <= -|h| n1 / m0` is
/// not inside. Where only `(q - a)·m >= 0` holds, the chord's reading is at most
/// `max(d, 0) + |h|`, and a point where that is at most `tol` is not inside.
///
/// Each of the four is linear in the point, so a certified box of the rail
/// ([`Curve::enclose_over`]) is judged by interval arithmetic: a box whose parameters miss
/// `(s0, s1)`, or that stands `reach` off toward the run, or behind the band's rail by either
/// bound, holds no point inside. The rail's range is halved, box by box, to [`CLEAR_DEPTH`]
/// halvings. False where the band's rail is not a line, a box cannot be enclosed or stays
/// undecided at that depth: the samples then judge the pair.
///
/// perf: 32 enclosures of each run edge; per box of the rail, one enclosure and a handful of
/// interval products; at most `2^(CLEAR_DEPTH + 1)` boxes.
pub(crate) fn straight_band_clear(
    rail: &FaceRail,
    band: &FaceRail,
    run: &[RunEdge<'_>],
    own: Option<[Point3; 2]>,
    tol: f64,
) -> bool {
    let Curve::Line(line) = band.curve() else {
        return false;
    };
    let Some(first) = run.first() else {
        return false;
    };
    let kept = band.over();
    let iv = |p: Point3| p.map(Ivl::from);
    let a = iv(line.origin());
    let d = line.direction();
    let u = Vec3::new(Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z));
    let uu = u.dot(u);
    // `m` along the part of `w` normal to `u`, `n` normal to both: exact up to the
    // intervals' rounding
    let w = iv(first.ends[0]) - a;
    let m = w * uu - u * u.dot(w);
    let n = u.cross(m);
    let (nm, nn) = (m.dot(m).sqrt(), n.dot(n).sqrt());
    if !(uu.lo > 0.0 && nm.lo > 0.0 && nn.lo > 0.0) {
        return false;
    }
    // a point's distances along `m` and `n` from the band's line
    let across = |q: Point3<Ivl>| {
        let from = q - a;
        (from.dot(m) / nm, from.dot(n) / nn)
    };
    let corners = |x: &Extent3d| {
        let (lo, hi) = (x.min(), x.max());
        Point3::new(
            Ivl::new(lo.x, hi.x),
            Ivl::new(lo.y, hi.y),
            Ivl::new(lo.z, hi.z),
        )
    };
    // the run's least distance toward `m` and largest off the plane
    let (mut toward, mut off_plane) = (f64::INFINITY, 0.0_f64);
    for x in run {
        let Some(ys) = piece_boxes(x.curve, x.over) else {
            return false;
        };
        for y in &ys {
            let (dm, dn) = across(corners(y));
            toward = toward.min(dm.lo);
            off_plane = off_plane.max(dn.mag());
        }
    }
    // the run's reach from the kept part: the least over the run's lines of the farther
    // kept end's distance to that line's segment
    let kept_ends = [kept.min(), kept.max()].map(|s| a + u * Ivl::from(s));
    let mut beside = f64::INFINITY;
    for x in run.iter().filter(|x| matches!(x.curve, Curve::Line(_))) {
        let [p0, p1] = x.ends.map(iv);
        let reach = kept_ends
            .iter()
            .map(|&r| segment_distance(r, p0, p1))
            .fold(0.0_f64, f64::max);
        beside = beside.min(reach);
    }
    let past = own.map_or(0.0_f64, |ends| {
        ends.iter()
            .map(|&q| {
                let (dm, dn) = across(iv(q));
                (dm * dm + dn * dn).sqrt().hi
            })
            .fold(0.0, f64::max)
    });
    let reach = (Ivl::from(2.0) * Ivl::from(beside)).hi.max(past);
    let behind = (toward > 0.0).then(|| Ivl::from(off_plane) / Ivl::from(toward));
    // the test drops a point whose nearest point of the kept part is within `tol` of its end
    let at_end = Ivl::from(tol) / uu.sqrt();
    let (from_end, to_end) = (
        Ivl::from(kept.min()) + at_end,
        Ivl::from(kept.max()) - at_end,
    );
    let clear = |x: Point3<Ivl>| {
        let from = x - a;
        let s = from.dot(u) / uu;
        if s.hi <= from_end.lo || s.lo >= to_end.hi {
            return true;
        }
        let (dm, dn) = across(x);
        if dm.lo >= reach {
            return true;
        }
        let h = Ivl::from(dn.mag());
        if behind.is_some_and(|k| (dm + h * k).hi <= 0.0) {
            return true;
        }
        toward >= 0.0 && (Ivl::from(dm.hi.max(0.0)) + h).hi <= tol
    };
    halves_clear(rail, clear)
}

/// Whether no point of `rail` can lie inside the band of `band` beside `run` as
/// [`rail_in_band`] judges a point, by the band's reach (the band's rail a line or a circle,
/// its run of lines and circles): the closed form of the band test that needs no strip, so a
/// round band's pair owes no [`Owed::RailBand`](scx_num::cert::Owed::RailBand) where it
/// holds.
///
/// Beside the run, a point `p` the test finds inside has `|p - e| < |e - r|`, `r` the band
/// rail's point nearest `p` and `e` the run's point nearest `r`: so `p` is nearer the run
/// than `W`, the band's widest chord (the largest distance from a point of the band's rail
/// to the run). Past an end of the band's own edge (`own`, [`past_end_inside`]) it is
/// nearer the band's rail than that end's distance to the rail's curve. So a rail all of
/// whose points stand at least `W` from the run, and, where the edge has ends, at least the
/// ends' distance from the band's rail, holds no point inside: two bands on a wall whose
/// widths do not fill it (a tube's two rims, a boss's foot and a floor's edge).
///
/// The distances are closed forms over certified boxes: to a circle `sqrt((rho - R)^2 +
/// z^2)` in its frame (an arc is no nearer than its circle), to a line across it, to a
/// segment ([`segment_distance`]). `W` is read over [`REACH_PIECES`] boxes of the band's
/// rail, each against the run's lines and closed circles; the rail's boxes are halved to
/// [`CLEAR_DEPTH`] halvings. False where a curve is of another kind, a box cannot be
/// enclosed or stays undecided.
///
/// perf: [`REACH_PIECES`] enclosures of the band's rail and a handful of interval products
/// each; at most `2^(CLEAR_DEPTH + 1)` boxes of the rail, each against every run edge.
pub(crate) fn reach_band_clear(
    rail: &FaceRail,
    band: &FaceRail,
    run: &[RunEdge<'_>],
    own: Option<[Point3; 2]>,
    tol: f64,
) -> bool {
    let closed = |x: &RunEdge<'_>| {
        (x.ends[0] - x.ends[1]).length() <= tol && x.over.length() > core::f64::consts::PI
    };
    // the run's least distance from a box, and an upper bound from one
    let from_run = |b: Point3<Ivl>| {
        run.iter().try_fold(f64::INFINITY, |least, x| {
            let d = match x.curve {
                Curve::Circle(c) => circle_distance(b, c).lo,
                Curve::Line(l) => line_distance(b, l).lo,
                _ => return None,
            };
            Some(least.min(d))
        })
    };
    let to_run = |b: Point3<Ivl>| {
        run.iter()
            .filter_map(|x| match x.curve {
                Curve::Circle(c) if closed(x) => Some(circle_distance(b, c).hi),
                Curve::Line(_) => {
                    let [p0, p1] = x.ends.map(|q| q.map(Ivl::from));
                    Some(segment_distance(b, p0, p1))
                }
                _ => None,
            })
            .reduce(f64::min)
    };
    let to_band = |b: Point3<Ivl>| match band.curve() {
        Curve::Circle(c) => Some(circle_distance(b, c)),
        Curve::Line(l) => Some(line_distance(b, l)),
        _ => None,
    };
    if !matches!(band.curve(), Curve::Circle(_) | Curve::Line(_)) {
        return false;
    }
    let kept = band.over();
    // a cheap refusal before the widest chord (perf): that chord is no shorter than any point
    // of the band's rail stands off the run, so a point of the rail nearer the run than one
    // of them leaves the reach unproved, as the boxes would find
    let point = |c: &Curve, over: Extent1d, k: u32| {
        let t = over.min() + over.length() * (f64::from(k) / f64::from(PROBE_POINTS));
        c.enclose_over(t, t)
    };
    let mut least_widest = 0.0_f64;
    for k in 0..=PROBE_POINTS {
        match from_run(point(band.curve(), kept, k)) {
            Some(d) if d.is_finite() => least_widest = least_widest.max(d),
            _ => return false,
        }
    }
    if (0..=PROBE_POINTS)
        .any(|k| from_run(point(rail.curve(), rail.over(), k)).is_none_or(|d| d < least_widest))
    {
        return false;
    }
    let mut widest = 0.0_f64;
    for i in 0..REACH_PIECES {
        let at = |k: u32| kept.min() + kept.length() * (f64::from(k) / f64::from(REACH_PIECES));
        let x = band.curve().enclose_over(at(i), at(i + 1));
        match to_run(x) {
            Some(w) if w.is_finite() => widest = widest.max(w),
            _ => return false,
        }
    }
    let past = match own {
        None => None,
        Some(ends) => {
            let mut most = 0.0_f64;
            for q in ends {
                match to_band(q.map(Ivl::from)) {
                    Some(d) if d.hi.is_finite() => most = most.max(d.hi),
                    _ => return false,
                }
            }
            Some(most)
        }
    };
    let clear = |x: Point3<Ivl>| {
        from_run(x).is_some_and(|d| d >= widest)
            && past.is_none_or(|w| to_band(x).is_some_and(|d| d.lo >= w))
    };
    halves_clear(rail, clear)
}

/// Whether `clear` holds on every box of `rail`, its range halved box by box to
/// [`CLEAR_DEPTH`] halvings ([`straight_band_clear`], [`reach_band_clear`]). A box that is not
/// clear is read first at its middle point: where `clear` fails there it fails on every box
/// that holds that point (each form is a bound on the box's enclosure, no looser on a smaller
/// box), so the rail is left to the samples at once rather than after halving down to the
/// depth. False where a box cannot be enclosed.
///
/// perf: per box one enclosure and one `clear`; a box that is not clear one more of each, at
/// its middle.
fn halves_clear(rail: &FaceRail, clear: impl Fn(Point3<Ivl>) -> bool) -> bool {
    let finite = |x: &Point3<Ivl>| x.x.is_finite() && x.y.is_finite() && x.z.is_finite();
    let over = rail.over();
    let mut boxes = vec![(over.min(), over.max(), 0_u32)];
    while let Some((lo, hi, depth)) = boxes.pop() {
        let x = rail.curve().enclose_over(lo, hi);
        if !finite(&x) {
            return false;
        }
        if clear(x) {
            continue;
        }
        let mid = 0.5 * (lo + hi);
        if depth >= CLEAR_DEPTH || !(lo < mid && mid < hi) {
            return false;
        }
        let at = rail.curve().enclose_over(mid, mid);
        if !finite(&at) || !clear(at) {
            return false;
        }
        boxes.push((mid, hi, depth + 1));
        boxes.push((lo, mid, depth + 1));
    }
    true
}

/// The distances from the points of `b` to the circle `c`: `sqrt((rho - R)^2 + z^2)` in its
/// frame, `rho` the distance from its axis and `z` along it.
fn circle_distance(b: Point3<Ivl>, c: &Circle) -> Ivl {
    let f = c.frame();
    let axis = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let d = b - f.origin().map(Ivl::from);
    let (x, y, z) = (
        d.dot(axis(*f.x())),
        d.dot(axis(*f.y())),
        d.dot(axis(*f.z())),
    );
    let rho = (x * x + y * y).sqrt();
    let off = rho - Ivl::from(c.radius().mm());
    (off * off + z * z).sqrt()
}

/// The distances from the points of `b` to the line `l`, across it.
fn line_distance(b: Point3<Ivl>, l: &Line) -> Ivl {
    let d = l.direction();
    let u = Vec3::new(Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z));
    let from = b - l.origin().map(Ivl::from);
    let across = from.cross(u);
    (across.dot(across) / u.dot(u)).sqrt()
}

/// An upper bound of the distance from `r` to the segment `[p0, p1]`: its distance across
/// the segment's line, and past the nearer end along it where its foot is beyond one.
fn segment_distance(r: Point3<Ivl>, p0: Point3<Ivl>, p1: Point3<Ivl>) -> f64 {
    let along = p1 - p0;
    let from = r - p0;
    let ll = along.dot(along);
    if !matches!(ll.lo.partial_cmp(&0.0), Some(core::cmp::Ordering::Greater)) {
        return from.dot(from).sqrt().hi;
    }
    let len = ll.sqrt();
    let s = from.dot(along) / len;
    let across = (from.dot(from) - s * s).hi.max(0.0);
    let beyond = 0.0_f64.max(-s.lo).max(s.hi - len.lo);
    (Ivl::from(across) + Ivl::from(beyond) * Ivl::from(beyond))
        .sqrt()
        .hi
}

/// A sound bound on the band's width over `band`: no point of the band rail lies farther
/// than it from the run (the pin's `band_reach_bound`, its first part, #16645). The rail is
/// enclosed on [`BAND_PIECES`] pieces and each piece is bounded by its farthest distance to
/// the nearest of the run's witnesses: a straight edge whole (a point's distance to a segment
/// is convex, so a box's farthest is at a corner; the pin's straight-edge case), else the
/// edge's points at [`BAND_PIECES`] steps, each enclosed; any point of the run is a witness
/// for the nearest. `None` where a piece or a point cannot be enclosed.
pub(crate) fn band_width_bound(band: &FaceRail, run: &[RunEdge<'_>]) -> Option<f64> {
    let boxed = |p: Point3<Ivl>| {
        Extent3d::from_corners(
            Point3::new(p.x.lo, p.y.lo, p.z.lo),
            Point3::new(p.x.hi, p.y.hi, p.z.hi),
        )
    };
    let steps = |over: Extent1d| {
        (0..=BAND_PIECES)
            .map(move |i| over.min() + over.length() * (f64::from(i) / f64::from(BAND_PIECES)))
    };
    let mut witnesses = Vec::new();
    let mut segments = Vec::new();
    for x in run {
        if matches!(x.curve, Curve::Line(_)) {
            segments.push(x.ends);
            continue;
        }
        for t in steps(x.over) {
            witnesses.push(boxed(x.curve.point_over(Ivl::new(t, t)))?);
        }
    }
    // a point's distance to a segment is convex, so over a box it is greatest at a corner
    let to_segment = |q: Point3, [a, b]: [Point3; 2]| scx_num::line::distance_to_segment(q, a, b);
    let over = band.over();
    let cuts: Vec<f64> = steps(over).collect();
    let mut wide = 0.0_f64;
    for w in cuts.windows(2) {
        let &[lo, hi] = w else { continue };
        if hi <= lo {
            continue;
        }
        let piece = boxed(band.curve().enclose_over(lo, hi))?;
        let (n, x) = (piece.min(), piece.max());
        let corners = (0..8).map(|i| {
            Point3::new(
                if i & 1 == 0 { n.x } else { x.x },
                if i & 2 == 0 { n.y } else { x.y },
                if i & 4 == 0 { n.z } else { x.z },
            )
        });
        let near_segment = segments
            .iter()
            .map(|&s| {
                corners
                    .clone()
                    .map(|c| to_segment(c, s))
                    .fold(0.0, f64::max)
            })
            .fold(f64::INFINITY, f64::min);
        let near = witnesses
            .iter()
            .map(|q| piece.max_distance(q))
            .fold(near_segment, f64::min);
        wide = wide.max(near);
    }
    wide.is_finite().then_some(wide)
}

/// The samples of `rail` the pin's band test (`geometry_bands_clear_other_rails`, #18823,
/// #20532, #16654, #24996) finds inside the band of the other blend on the same support,
/// between that blend's rail `band` and its run `run` (its edge and the edges of its tangent
/// chain that meet it).
///
/// The pin's samples: `rail` at fifteen points, its sixteenths, and (#18178, rows `PF1970`,
/// `PF2278`) the middle of each piece of the rail between consecutive places where it meets
/// `band`'s rail within `tol`, as the pin cuts at the rails' `curve_crossings`: every point
/// of [`Curve::meetings`] (the pin's `global_curve_intersect`), and the start of each stretch
/// they share. So a piece that dips into the band between two samples is read at its middle,
/// past the rail. The meetings are the curves' own, not [`meetings`]': that search keeps one
/// meeting per pair, and refuses rails it finds crossing before this test runs, so a dip it
/// steps over is found here or nowhere. For each sample `p`:
/// - `e` is `p`'s foot on the run. Where it is at an end of the run that is not an end of the
///   band's own edge (`own`: its two ends, `None` for a closed edge), `p` is beside the band,
///   not across it (#18563). Where it is at an end of the band's own edge and the band's
///   rail has ends, `p` is judged in the band's run-on past that end ([`past_end_inside`]),
///   after the run-on test below, and found inside with [`InBand::past_end`] set.
/// - `r` is the band rail's point nearest `p`. Where it is an end of the rail's kept part,
///   `p` lies past the section that ends the band, on its run-on (#24996): not inside.
/// - `p` is inside where it lies past the rail into the band by more than `tol` along the
///   chord from `r` to `r`'s own foot on the run, short of the run by more than `apart` or
///   within `apart` of it (#20532: a rail running along the band's edge covers it), and nearer
///   that foot than the band is wide. A chord longer than twice the band's width at the foot,
///   plus `apart`, is to the rail's far side, not across this band (#16654); one of `2 apart`
///   or less is no band. `tol` is the pin's solver tolerance and `apart` its ten of them.
///
/// Sampled: a rail can dip into the band between samples, so a pass owes
/// [`Owed::RailBand`](scx_num::cert::Owed::RailBand), which the caller records; a refusal
/// from a sample stands as the pin's. The cuts are found, not always proved
/// ([`Meetings::proved`](scx_curve::Meetings)): a meeting they miss leaves its piece read at
/// the samples only, which the same `RailBand` owes.
///
/// # Errors
///
/// A stop or a spent budget; [`TouchError::Crossings`] where the meeting search refuses
/// otherwise. A drop that fails otherwise (only a NURBS weight that is not positive, which no
/// rail has) leaves that sample unread, as the pin's failed drop does.
///
/// perf: one [`Curve::meetings`] of the two rails over their kept parts, within `tol` (the
/// pin's `curve_crossings`; it skips it where the rails' boxes lie further apart than
/// `tol + margin`, which the meeting search's own hull halving answers at its first step).
pub(crate) fn rail_in_band(
    rail: &FaceRail,
    band: &FaceRail,
    run: &[RunEdge<'_>],
    own: Option<[Point3; 2]>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<InBand>, TouchError> {
    let apart = 10.0 * tol;
    // the foot on the run: the nearest of its edges' feet, with the edge's index
    let on_run = |q: Point3, budget: &mut Budget| {
        let mut best: Option<(usize, Foot)> = None;
        for (j, x) in run.iter().enumerate() {
            let Some(f) = nearest_within(x.curve, x.over, q, budget, stop)? else {
                return Ok(None);
            };
            if best.as_ref().is_none_or(|(_, b)| f.distance < b.distance) {
                best = Some((j, f));
            }
        }
        Ok::<_, TouchError>(best)
    };
    let kept = band.over();
    let band_ends = [kept.min(), kept.max()].map(|t| band.curve().point(t));
    let band_has_ends = (band_ends[0] - band_ends[1]).length() > tol;
    // a rail whose kept part is one point takes no band off this face
    if !band_has_ends && (band.curve().point(kept.mid()) - band_ends[0]).length() <= tol {
        return Ok(Vec::new());
    }
    let over = rail.over();
    // the pin's samples, and (#18178) the middle of each piece of the rail between the
    // places where it meets the band's rail (the pin's `curve_crossings`: each point, and
    // each shared stretch by its start)
    let mut at: Vec<f64> = (1..BAND_SAMPLES)
        .map(|s| over.min() + over.length() * (f64::from(s) / f64::from(BAND_SAMPLES)))
        .collect();
    let cuts: Vec<f64> = match rail
        .curve()
        .meetings(over, band.curve(), kept, tol, budget, stop)
    {
        Ok(met) => met
            .meets
            .iter()
            .map(|m| match m {
                scx_curve::Meeting::Point { t, .. } => t[0],
                scx_curve::Meeting::Overlap { over, .. } => over[0].min(),
            })
            .collect(),
        Err(CurveError::Exhausted(x)) => return Err(TouchError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TouchError::Stopped),
        Err(cause) => {
            return Err(TouchError::Crossings {
                face: rail.face(),
                cause,
            });
        }
    };
    if !cuts.is_empty() {
        let mut ends = vec![over.min()];
        ends.extend(
            cuts.iter()
                .copied()
                .filter(|&t| t > over.min() && t < over.max()),
        );
        ends.push(over.max());
        ends.sort_by(f64::total_cmp);
        at.extend(ends.windows(2).filter_map(|w| match *w {
            [lo, hi] if lo < hi => Some(0.5 * (lo + hi)),
            _ => None,
        }));
    }
    // the piece's ends that are meetings; a closed rail's first and last pieces are one
    let closed = (rail.curve().point(over.min()) - rail.curve().point(over.max())).length() <= tol;
    let meets = |t: f64| {
        let before = cuts.iter().copied().filter(|&c| c <= t);
        let after = cuts.iter().copied().filter(|&c| c > t);
        let round = |all: Option<f64>| all.filter(|_| closed);
        let last = cuts.iter().copied().max_by(f64::total_cmp);
        let first = cuts.iter().copied().min_by(f64::total_cmp);
        [
            before.max_by(f64::total_cmp).or_else(|| round(last)),
            after.min_by(f64::total_cmp).or_else(|| round(first)),
        ]
        .map(|c| c.map(|c| rail.curve().point(c)))
    };
    let mut inside = Vec::new();
    for t in at {
        let p = rail.curve().point(t);
        let Some((j, foot_p)) = on_run(p, budget)? else {
            continue;
        };
        let Some(edge) = run.get(j) else { continue };
        let e = foot_p.point;
        let at_run_end = (edge.free[0]
            && (foot_p.at <= edge.over.min() || (e - edge.ends[0]).length() <= tol))
            || (edge.free[1]
                && (foot_p.at >= edge.over.max() || (e - edge.ends[1]).length() <= tol));
        // (#18563) past an end of the band's own edge the band runs on with its rail's kept
        // part; past another end of the run (a tangent chain's), beside the band
        let past_end = own
            .filter(|_| at_run_end && band_has_ends)
            .filter(|ends| ends.iter().any(|&q| (e - q).length() <= tol));
        if at_run_end && past_end.is_none() {
            continue;
        }
        let Some(on_rail) = nearest_within(band.curve(), kept, p, budget, stop)? else {
            continue;
        };
        let r = on_rail.point;
        if band_has_ends
            && (on_rail.at <= kept.min()
                || on_rail.at >= kept.max()
                || band_ends.iter().any(|&q| (r - q).length() <= tol))
        {
            continue; // past the section that ends the band (#24996)
        }
        if let Some([q0, q1]) = past_end {
            let other = if (e - q0).length() <= (e - q1).length() {
                q1
            } else {
                q0
            };
            let at = PastEnd {
                end: e,
                other,
                sample: p,
                on_rail: (on_rail.at, r),
            };
            if let Some(width) = past_end_inside(band, at, tol, apart, budget, stop)? {
                inside.push(InBand {
                    point: p,
                    foot: e,
                    width,
                    free_ends: Vec::new(),
                    past_end: Some(e),
                    meets: meets(t),
                });
            }
            continue;
        }
        // `|p - e| >= |e - r| + apart` leaves `p` farther than the band's width from its run
        if (p - e).length() >= (e - r).length() + apart {
            continue;
        }
        let Some((_, foot_r)) = on_run(r, budget)? else {
            continue;
        };
        let e = foot_r.point;
        let chord = e - r;
        let width = chord.length();
        // (#16654) the rail's point nearest `p` spans this band only near the rail's point
        // across from `e`
        if let Some(across) = nearest_within(band.curve(), kept, e, budget, stop)?
            && width > 2.0 * (across.point - e).length() + apart
        {
            continue;
        }
        if width <= 2.0 * apart {
            continue;
        }
        let from_rail = (p - r).dot(chord) / width;
        let at_edge = (p - foot_p.point).length() <= apart;
        if from_rail > tol && (at_edge || from_rail < width - apart) && (p - e).length() < width {
            let free_ends = [
                edge.free[0].then_some((edge.ends[0], edge.ends[1])),
                edge.free[1].then_some((edge.ends[1], edge.ends[0])),
            ]
            .into_iter()
            .flatten()
            .collect();
            inside.push(InBand {
                point: p,
                foot: foot_p.point,
                width,
                free_ends,
                past_end: None,
                meets: meets(t),
            });
        }
    }
    Ok(inside)
}

/// A sample of the band test whose foot on the band's run is an end of the band's own edge
/// ([`past_end_inside`]; the pin's `PastRunEnd`).
#[derive(Clone, Copy)]
struct PastEnd {
    /// The edge's end: the sample's foot on the run.
    end: Point3,
    /// The edge's other end.
    other: Point3,
    /// The sample.
    sample: Point3,
    /// The point of the band's rail nearest the sample, by its parameter, inside the rail's
    /// kept part.
    on_rail: (f64, Point3),
}

/// The foot of `q` on `curve` over its whole domain (the pin's drop over the rail's natural
/// interval), its parameter taken into the period from `from` on a periodic curve. `None`
/// where the drop fails other than by a stop or a spent budget (only a NURBS weight that is
/// not positive, which no rail has), as the band test's own drops.
fn foot_on_whole(
    curve: &Curve,
    q: Point3,
    from: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, TouchError> {
    budget.charge(1).map_err(TouchError::Exhausted)?;
    let domain = curve.domain();
    let whole = match domain {
        scx_num::domain::ParamDomain::Bounded(x) => Some(x),
        _ => None,
    };
    let found = match curve.invert_within(q, whole.as_ref(), budget, stop) {
        Ok(found) => found,
        Err(CurveError::Exhausted(x)) => return Err(TouchError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TouchError::Stopped),
        Err(_) => return Ok(None),
    };
    let mut foot = match &whole {
        Some(x) => curve.foot_within(x, q, found),
        None => found.into_foot(),
    };
    if let Some(period) = domain.period() {
        foot.at = from + (foot.at - from).rem_euclid(period);
    }
    Ok(Some(foot))
}

/// The pin's band test past an end of the band's own edge (#18563,
/// `inside_band_past_run_end`): whether the sample lies in the band's run-on, the part of the
/// band beside the rail's kept part past the edge's end, and the band's width there. The
/// band's section at that end goes from the rail's point across from the end to the end. The
/// run-on is the rail's part from that point to the end of its kept part on the side away from
/// the edge (the side the point across from the edge's other end does not lie on). The sample
/// is in the run-on's band where its nearest point of the rail lies strictly within the
/// run-on, and it lies on the end's side of the rail in the end section's direction, further
/// than `tol` from the rail and short of that section's width by more than `apart`, and nearer
/// the rail than that width, as the test beside the edge judges a sample. The section's
/// direction is the end's, not the rail's at the sample's nearest point: the two agree where
/// the run-on is straight and stays on a plane. A rail without a point across from either
/// end, or a section no wider than `2 apart`, takes no band there.
fn past_end_inside(
    band: &FaceRail,
    at: PastEnd,
    tol: f64,
    apart: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TouchError> {
    let PastEnd {
        end,
        other,
        sample,
        on_rail: (t, r),
    } = at;
    let kept = band.over();
    let curve = band.curve();
    let (Some(across), Some(across_other)) = (
        foot_on_whole(curve, end, kept.min(), budget, stop)?,
        foot_on_whole(curve, other, kept.min(), budget, stop)?,
    ) else {
        return Ok(None);
    };
    // the run-on: from the point across from the end to the kept end on the side away from
    // the point across from the edge's other end
    let (lo, hi) = if across_other.at <= across.at {
        (across.at, kept.max())
    } else {
        (kept.min(), across.at)
    };
    if !(t > lo && t < hi) {
        return Ok(None);
    }
    let section = end - across.point;
    let width = section.length();
    if !matches!(
        width.partial_cmp(&(2.0 * apart)),
        Some(core::cmp::Ordering::Greater)
    ) {
        return Ok(None);
    }
    let from_rail = (sample - r).dot(section) / width;
    Ok(
        (from_rail > tol && from_rail < width - apart && (sample - r).length() < width)
            .then_some(width),
    )
}

/// The pin's corner wedge (#21749, `inside_corner_wedge`): whether a sample past a band's
/// edge's end at a corner, already inside that band's run-on ([`past_end_inside`]), lies in
/// the material the corner takes off. Past a corner where two edges meet on the face, each of
/// the face's two sides keeps what lies beyond its blend's rail; the blends run on past the
/// corner to their mitre and take off what neither side keeps. So the sample is inside where
/// it also lies on the edge's side of one of `rails` (the rails on the sample's face of the
/// blends of the other open edges at the corner, run on past it): further than `tol` from it
/// in the direction of that band's section at `end` (from the rail's point across from `end`
/// to `end`), however far. A rail whose section there is no wider than `2 apart` (a rail on
/// the corner itself) takes no band; where no rail does, the end is judged as a free one:
/// inside. A drop that fails other than by a stop or a spent budget leaves that rail unread
/// (the pin calls it a defect; no rail has a weight that is not positive).
pub(crate) fn in_corner_wedge(
    rails: &[&FaceRail],
    end: Point3,
    sample: Point3,
    tol: f64,
    apart: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TouchError> {
    let mut on_face = false;
    for rail in rails {
        let from = rail.over().min();
        let (Some(across), Some(on_rail)) = (
            foot_on_whole(rail.curve(), end, from, budget, stop)?,
            foot_on_whole(rail.curve(), sample, from, budget, stop)?,
        ) else {
            continue;
        };
        let section = end - across.point;
        let width = section.length();
        // a rail on the corner itself takes no band there
        if width <= 2.0 * apart {
            continue;
        }
        on_face = true;
        if (sample - on_rail.point).dot(section) / width > tol {
            return Ok(true);
        }
    }
    Ok(!on_face)
}

/// Whether rails `a` and `b`, which touch at `point`, are proved to touch nowhere else: they
/// come within `reach` of each other only on one stretch about it, and have a point in common
/// only within `reach` of it, where it is the same vertex. Two rails of length `l` that part
/// as circles no flatter than `8 l` leave each other's reach within `4 sqrt(reach l)` of the
/// touch; the proof gives up on flatter ones, and on a rail with no bound.
fn only_touch(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    point: Point3,
    reach: f64,
    stop: &Stop,
) -> Result<bool, TouchError> {
    let (Some(x), Some(y)) = (a.on.bound(), b.on.bound()) else {
        return Ok(false);
    };
    let alone = |reach: f64, within: f64| {
        a.curve
            .meets_only_at(a.over, b.curve, b.over, reach, point, within, stop)
            .map_err(|_| TouchError::Stopped)
    };
    let long = a.spacing.max(b.spacing) * (SAMPLES - 1) as f64;
    Ok(alone(reach + x + y, 4.0 * (reach * long).sqrt())? && alone(x + y, reach)?)
}

/// Whether `a` and `b` are both round and lie on one circle, to `reach`: they run together or
/// on from each other, and either way meet at no one point. Closed form, as [`lines_miss`]:
/// the kernel's one test ([`same_circle`], a certified bound on the distance from any point of
/// either circle to the other).
fn one_circle(a: &Curve, b: &Curve, reach: f64) -> bool {
    matches!((a, b), (Curve::Circle(a), Curve::Circle(b)) if same_circle(a, b, reach))
}

/// Where `a` and `b`, neither pair of lines nor of arcs [`lines_miss`] and [`one_circle`]
/// decide, run together over a stretch, proved within `reach` over the whole of it
/// ([`Curve::proved_overlap`]; the pin's `proved_together` over the pieces, B-splines and
/// conics, row `PF959`): one ends inside the other or they run on from each other, and meet
/// at no one point. A pair whose ends lie off each other costs the four drops only. A run
/// not proved, or one the curves cannot try, is left to the search below.
fn run_together(
    a: &FaceRail,
    b: &FaceRail,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TouchError> {
    match a
        .curve()
        .proved_overlap(&a.over(), b.curve(), &b.over(), reach, budget, stop)
    {
        Ok(Overlap::Proved(run)) => Ok((run.intervals[0].length() > 0.0).then_some(run)),
        Err(CurveError::Exhausted(e)) => Err(TouchError::Exhausted(e)),
        Err(CurveError::Stopped) => Err(TouchError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// The ends of the run of `a` and `b` ([`run_together`]) where one rail ends inside the other,
/// by more than `reach` from either of its ends: each splits the other there, as
/// [`runs_along`] for one line or circle, the split's parameter the run's own.
fn run_ends(
    (on, a): ([usize; 3], &FaceRail),
    (of, b): ([usize; 3], &FaceRail),
    run: &Run,
    reach: f64,
    out: &mut Vec<Meeting>,
) {
    let [mine, theirs] = run.intervals;
    let (s0, s1) = if run.same_sense {
        (theirs.min(), theirs.max())
    } else {
        (theirs.max(), theirs.min())
    };
    let rail = |[chain, face, rail]: [usize; 3], t, end| RailAt {
        chain,
        face,
        rail,
        t,
        end,
    };
    // the end of `r` within `reach` of `p`, if any, and its parameter
    let end_at = |r: &FaceRail, p: Point3| {
        [r.over().min(), r.over().max()]
            .into_iter()
            .enumerate()
            .find(|&(_, t)| (r.curve().point(t) - p).length() <= reach)
    };
    for (t, s) in [(mine.min(), s0), (mine.max(), s1)] {
        let (p, q) = (a.curve().point(t), b.curve().point(s));
        let gap = (p - q).length();
        match (end_at(a, p), end_at(b, q)) {
            (None, Some((k, end))) => out.push(Meeting {
                a: rail(on, t, None),
                b: rail(of, end, Some(k)),
                point: q,
                gap,
                proved: true,
                along: true,
            }),
            (Some((k, end)), None) => out.push(Meeting {
                a: rail(of, s, None),
                b: rail(on, end, Some(k)),
                point: p,
                gap,
                proved: true,
                along: true,
            }),
            _ => {}
        }
    }
}

/// The ends of `b` inside `a`, two rails of one line or one circle: each splits `a`. An end
/// within `reach` of one of `a`'s is at that end and splits nothing. From an end inside by more,
/// `b` runs on along `a` whichever way it goes, so the two lie on each other there. Rails of
/// parallel lines or clear segments have no end within the reach, and two whole circles are a
/// ring's ([`crate::insert`]).
fn runs_along(
    (on, a): ([usize; 3], &FaceRail),
    (of, b): ([usize; 3], &FaceRail),
    reach: f64,
    out: &mut Vec<Meeting>,
) {
    let ends = |r: &FaceRail| [r.over().min(), r.over().max()].map(|t| r.curve().point(t));
    let (tips, caps) = (ends(a), ends(b));
    if [tips, caps]
        .iter()
        .all(|[p, q]| (*p - *q).length() <= reach)
    {
        return;
    }
    for (k, p) in caps.into_iter().enumerate() {
        if tips.iter().any(|q| (*q - p).length() <= reach) {
            continue;
        }
        let foot = match a.curve().invert(p, Some(&a.over())) {
            Ok(Inversion::Inside(foot)) if foot.distance <= reach => foot,
            _ => continue,
        };
        let rail = |[chain, face, rail]: [usize; 3], t, end| RailAt {
            chain,
            face,
            rail,
            t,
            end,
        };
        let t = if k == 0 {
            b.over().min()
        } else {
            b.over().max()
        };
        out.push(Meeting {
            a: rail(on, foot.at, None),
            b: rail(of, t, Some(k)),
            point: p,
            gap: foot.distance,
            proved: true,
            along: true,
        });
    }
}

/// Whether `a` and `b` are both straight and one lies wholly further than `reach` from the
/// other's line, or wholly within it: they are apart, or run together or on from each other,
/// and either way meet at no one point. Closed form, no sample (the pin's test that the
/// rails' control hulls are disjoint, for lines, however they are turned).
fn lines_miss(a: (&Curve, Extent1d), b: (&Curve, Extent1d), reach: f64) -> bool {
    let (Curve::Line(_), Curve::Line(_)) = (a.0, b.0) else {
        return false;
    };
    let ends = |(c, over): (&Curve, Extent1d)| [c.point(over.min()), c.point(over.max())];
    let (a, b) = (ends(a), ends(b));
    misses_line(a, b, reach) || misses_line(b, a, reach)
}

/// Whether the segment `s` lies wholly further than `reach` from the line through `l`'s
/// points, or wholly within `reach` of it.
fn misses_line(l: [Point3; 2], s: [Point3; 2], reach: f64) -> bool {
    let d = l[1] - l[0];
    let dd = d.dot(d);
    if dd <= reach * reach {
        return false;
    }
    // the segment seen along the line: the line is the origin
    let [p, q] = s.map(|p| {
        let w = p - l[0];
        w - d * (w.dot(d) / dd)
    });
    if p.length() <= reach && q.length() <= reach {
        return true;
    }
    scx_num::line::distance_to_segment(Point3::ORIGIN, p.to_point(), q.to_point()) > reach
}

/// How much less than `TAU` the interval of a whole turn may measure: the last digits of its two
/// ends, for ends within a few turns of zero. A turn that starts farther out and rounds down by
/// more goes to the ordinary search.
const TURN_ROUNDING: f64 = 16.0 * f64::EPSILON * core::f64::consts::TAU;

/// One crossing of two complete circular rails on a plane (#649). The neighbours of
/// the nearest pair of samples need not bracket either crossing. The seams decide
/// where the samples fall and the nearest pair can lie between the crossings.
///
/// The distances from one centre to the other circle range from `|d - r|` to
/// `d + r`. Both sides of the other rail must be reached by more than `reach`,
/// i.e. `|r - s| + reach < d < r + s - reach`. Either crossing then witnesses the
/// pair, even at a seam. The crease trim takes both complete regions. A partial
/// arc, a possible touch or an uncertain point still goes to the ordinary search.
fn whole_crossing(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    plane: &scx_surface::Plane,
    reach: f64,
) -> Option<Point3> {
    use scx_num::vector2d::Point2;
    use scx_planar::sketch_geom::Circle as Disc;

    let (Curve::Circle(c), Curve::Circle(e)) = (a.curve, b.curve) else {
        return None;
    };
    // a turn from a start past zero may round to a hair less than one, by its two ends' last
    // digits and no more: a rail trimmed on purpose, by however little, may leave out the very
    // crossing found. What is left out stays below the join along the circle too
    let whole = |rail: &Sampled<'_>, k: &Circle| {
        let turn = Ivl::from(rail.over.max()) - Ivl::from(rail.over.min());
        let left = Ivl::from(core::f64::consts::TAU) - turn;
        left.hi <= TURN_ROUNDING && (Ivl::from(k.radius().mm()) * left).hi <= reach
    };
    if !(whole(a, c) && whole(b, e)) {
        return None;
    }
    let f = plane.frame();
    // seen along the plane's normal, a circle whose own axis leans off it by an angle lies
    // within its radius times that angle's sine of the round circle taken below
    let lean = |k: &Circle| {
        let [u, n] = [k.frame().z(), f.z()].map(|z| z.as_vec().map(Ivl::from));
        let across = u.cross(n);
        Ivl::from(k.radius().mm()) * across.dot(across).sqrt()
    };
    let origin = c.frame().origin();
    let v = e.frame().origin().map(Ivl::from) - origin.map(Ivl::from);
    let (x, y) = (
        v.dot(f.x().as_vec().map(Ivl::from)),
        v.dot(f.y().as_vec().map(Ivl::from)),
    );
    let d = (x.square() + y.square()).sqrt();
    let (r, s) = (Ivl::from(c.radius().mm()), Ivl::from(e.radius().mm()));
    let margin = Ivl::from(reach) + lean(c) + lean(e);
    if !(d.lo > (Ivl::from((r - s).mag()) + margin).hi && d.hi < (r + s - margin).lo) {
        return None;
    }
    let first = Disc {
        centre: Point2::ORIGIN,
        radius: c.radius().mm(),
    };
    let second = Disc {
        centre: Point2::new(x.mid(), y.mid()),
        radius: e.radius().mm(),
    };
    let at = scx_planar::loop_corner::circles_cross(first, second, 0.0, first.centre)?;
    let point = origin + *f.x() * at.x + *f.y() * at.y;
    let p = point.map(Ivl::from);
    ((circle_distance(p, c) + circle_distance(p, e)).hi <= reach).then_some(point)
}

/// Where rails `a` and `b` touch, if they do, or the point they cross at. `on` is their
/// support, with how it closes on itself.
fn judge(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    on: Option<(&Surface, &Homing)>,
    (reach, past): (f64, f64),
) -> Result<Option<Meeting>, Point3> {
    if let Some((Surface::Plane(plane), _)) = on
        && let Some(p) = whole_crossing(a, b, plane, reach)
    {
        return Err(p);
    }
    let near = Near::of(a, b);
    let (met, judged) = meet(a, b, &near, reach);
    if judged
        && let Some(on) = on
        && let Some(p) = crosses(a, b, &near, on, (reach, past))
            .or_else(|| crosses(b, a, &Near::of(b, a), on, (reach, past)))
    {
        return Err(p);
    }
    Ok(met)
}

/// What the searches of [`judge_all`] and [`further`] charge: a unit for each point of one rail
/// whose nearest point on the other they look for ([`foot_on`]), before they look.
struct Pay<'p> {
    budget: &'p mut Budget,
    stop: &'p Stop,
}

impl Pay<'_> {
    /// The feet of a run read at most, no longer than half a sample ([`run_middle`]).
    /// With each split of it ([`run_middle`]): a point past the reach looked for, and the end beside
    /// it halved to; and the few points read where the meeting is put ([`met_about`]).
    const RUN: usize = 2 * (HALVE + 3) + (SPLITS + 1) * (HUMP + 3) + SPLITS * HALVE + 8;
    /// Those of a run of any length.
    const LONG_RUN: usize = Self::RUN + 4 * SAMPLES;

    /// Pays for `feet`, the stop asked first.
    fn take(&mut self, feet: usize) -> Result<(), TouchError> {
        self.stop.check().map_err(|_| TouchError::Stopped)?;
        self.budget
            .charge(feet as u64)
            .map_err(TouchError::Exhausted)
    }
}

/// [`judge`], and where that finds no meeting, what the places where the rails themselves come
/// nearest give ([`elsewhere`]). `vertex` is the distance within which two points are one vertex,
/// `reach` the one within which two rails touch, `past` as [`meetings`] has it. The inner result
/// is the point the rails cross at.
///
/// # Errors
///
/// A spent budget and a set stop.
fn judge_all(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    on: Option<(&Surface, &Homing)>,
    ([vertex, reach], past): ([f64; 2], f64),
    pay: &mut Pay<'_>,
) -> Result<Result<Option<Meeting>, Point3>, TouchError> {
    match judge(a, b, on, (reach, past)) {
        Ok(None) => elsewhere(a, b, on, ([vertex, reach], past), pay),
        Ok(Some(met)) => centred(a, b, met, [vertex, reach], pay).map(|m| Ok(Some(m))),
        Err(p) => Ok(Err(p)),
    }
}

/// `met` put in the middle of the run about it where it lies off it by more than one vertex. The
/// run [`refine`] reads ends early where the foot on `b` leaves the samples next to `b`'s nearest
/// one, and that depends on where the rails start (#4103).
// perf: one run read again per meeting inside both rails
fn centred(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    met: Meeting,
    [vertex, reach]: [f64; 2],
    pay: &mut Pay<'_>,
) -> Result<Meeting, TouchError> {
    if met.a.end.is_some() || met.b.end.is_some() {
        return Ok(met);
    }
    let again = met_on_run(a, b, met.a.t, [vertex, reach], pay)?;
    Ok(again
        .met
        .filter(|m| (m.point - met.point).length() > vertex)
        .unwrap_or(met))
}

/// Each sample of one rail's nearest sample of another.
struct Near {
    /// Its distance and index, by the first rail's samples.
    to: Vec<(f64, usize)>,
    /// The first rail's nearest sample.
    at: usize,
}

impl Near {
    fn of(a: &Sampled<'_>, b: &Sampled<'_>) -> Self {
        let mut at = (f64::INFINITY, 0);
        let mut to = Vec::with_capacity(a.points.len());
        for (k, p) in a.points.iter().enumerate() {
            let mut best = (f64::INFINITY, 0);
            for (l, q) in b.points.iter().enumerate() {
                let d = (*q - *p).length();
                if d < best.0 {
                    best = (d, l);
                }
            }
            if best.0 < at.0 {
                at = (best.0, k);
            }
            to.push(best);
        }
        Self { to, at: at.1 }
    }
}

/// Whether two rails that share the end at `a`'s sample `k` may meet again inside: `a`'s
/// samples come nearer `b` again past that end, or the two leave it nearly along each other,
/// where they may cross before the next sample.
fn returns(a: &Sampled<'_>, b: &Sampled<'_>, near: &Near, k: usize, reach: f64) -> bool {
    /// The cosine within which two rails leave an end nearly along each other.
    const ALONG: f64 = 0.9;
    let mut d: Vec<f64> = near.to.iter().map(|x| x.0).collect();
    if k != 0 {
        d.reverse();
    }
    let window = a.spacing + b.spacing + reach;
    if d.windows(2)
        .any(|w| matches!(w, [p, q] if q < p && *q <= window))
    {
        return true;
    }
    let leaves = |s: &Sampled<'_>, k: usize| {
        let on = if k == 0 { 1 } else { SAMPLES - 2 };
        match (s.points.get(k), s.points.get(on)) {
            (Some(p), Some(q)) => *q - *p,
            _ => Vec3::ZERO,
        }
    };
    let l = near.to.get(k).map_or(0, |x| x.1);
    let (u, v) = (leaves(a, k), leaves(b, l));
    u.dot(v) > ALONG * u.length() * v.length()
}

/// `b`'s foot under `p`, from `b`'s parameter `from`, as the signed offset of `p` across `b`
/// in the support `on`. `None` where the foot is past `b`'s end, or nothing points across.
fn offset(
    b: &Sampled<'_>,
    (on, homing): (&Surface, &Homing),
    closed: bool,
    from: f64,
    p: Point3,
) -> Option<f64> {
    /// Newton steps for a foot: it starts within a sample of it.
    const NEWTON: usize = 12;
    let (lo, hi) = (b.over.min(), b.over.max());
    let mut u = from;
    let mut last = f64::INFINITY;
    for _ in 0..NEWTON {
        let jet = b.curve.jet::<2>(u, Approach::Above);
        let w = jet.point - p;
        let speed = jet.d[0].dot(jet.d[0]);
        let bend = speed + w.dot(jet.d[1]);
        let step = -w.dot(jet.d[0]) / if bend > 0.25 * speed { bend } else { speed };
        let mut next = u + step;
        if closed {
            if next < lo {
                next += hi - lo;
            } else if next > hi {
                next -= hi - lo;
            }
        }
        let next = next.clamp(lo, hi);
        // held at an end the foot lies past
        if next == u && step.abs() > 1e-9 * (hi - lo) {
            return None;
        }
        u = next;
        // done at rounding, where the steps stop closing
        if step.abs() <= 1e-14 * (hi - lo) || step.abs() >= last {
            break;
        }
        last = step.abs();
    }
    let jet = b.curve.jet::<1>(u, Approach::Above);
    let uv = homing.place(b.on.on_support().point(u));
    let n = on.normal(uv, [Approach::Above; 2])?;
    let across = jet.d[0].cross(Vec3::from(n));
    let long = across.length();
    (long > 0.0).then(|| (p - jet.point).dot(across) / long)
}

/// Whether rail `rail`, near its parameter `from` at `p`, ends there: one of its ends lies less
/// than `past` from `p` and so does the rail between. It then stands on another rail through `p`
/// without crossing it (row `PF14103`: a slot's mouth rounded by the upright's own radius, where
/// one rail stops square on the other). An end `past` itself away is past the other rail: what
/// is as wide as the resolution is there, and the two edges would not be made one.
fn ends_at(rail: &Sampled<'_>, from: f64, p: Point3, past: f64) -> bool {
    /// Points of the rail read between its end and its point nearest `p`.
    const BETWEEN: u32 = 8;
    /// The part of `past` left for the rounding of the points: a double holds them to well under that up
    /// to coordinates of a kilometre.
    const ROUNDING: f64 = 1e-4;
    let past = past * (1.0 - ROUNDING);
    let near = |t: f64| (rail.curve.point(t) - p).length();
    [rail.over.min(), rail.over.max()].into_iter().any(|end| {
        // the stretch from the end to the rail's point nearest `p`, found in `from`'s bracket
        let step = rail.over.length() / ((SAMPLES - 1) as f64);
        let lo = (from - step).max(rail.over.min());
        let hi = (from + step).min(rail.over.max());
        if near(end) >= past || !(lo..=hi).contains(&end) {
            return false;
        }
        let (foot, _) = golden(lo, hi, STEPS, near);
        (0..=BETWEEN).all(|k| near(end + (foot - end) * (f64::from(k) / f64::from(BETWEEN))) < past)
    })
}

/// Where rails `a` and `b` cross on their support `on`: `a` lies further than `reach` from
/// `b` on both its sides, and passes over it between. Every stretch of `a` near `b` is
/// judged, at its samples and at its least offset between them.
fn crosses(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    near: &Near,
    on: (&Surface, &Homing),
    (reach, past): (f64, f64),
) -> Option<Point3> {
    /// Golden-section steps for a least offset: the bracket closes to 1e-5 of a sample, and
    /// the offset, level there, to 1e-10 of its change over one.
    const LEAST: usize = 24;
    let window = a.spacing + b.spacing + reach;
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    // the foot is looked for from the sample of `b` nearest this very point: where `a` is sampled
    // much wider than `b`, the one nearest `a`'s own sample is far round `b` from it, and the steps
    // to the foot end on `b`'s other side (#4103)
    let at = |t: f64| {
        let p = a.curve.point(t);
        offset(b, on, closed, param(b.over, nearest_sample(b, p)), p)
    };
    // each sample of `a` near `b`: its parameter and the offset
    let sample = |k: usize| {
        near.to.get(k).filter(|x| x.0 <= window)?;
        let t = param(a.over, k);
        Some(at(t).map(|s| (t, s)))
    };
    // between a sample with a foot on `b` and one past its end, the last point with one:
    // where both rails end just past each other, only it shows the near side
    let last = |from: (f64, f64), past: f64| {
        let (mut on, mut off) = (from, past);
        for _ in 0..HALVE {
            let t = 0.5 * (on.0 + off);
            match at(t) {
                Some(s) => on = (t, s),
                None => off = t,
            }
        }
        on
    };
    let mut samples: Vec<Option<(f64, f64)>> = Vec::with_capacity(near.to.len());
    let mut before = None;
    for k in 0..near.to.len() {
        let here = sample(k);
        match (before, here) {
            (Some(Some(x)), Some(None)) => {
                samples.push(Some(last(x, param(a.over, k))));
            }
            (Some(None), Some(Some(x))) => {
                samples.push(Some(last(x, param(a.over, k - 1))));
            }
            _ => {}
        }
        samples.push(here.flatten());
        before = here;
    }
    // `a` passes over `b` between `t0` and `t1`, on either side of it
    let passes = |t0: (f64, f64), t1: (f64, f64)| {
        let (mut lo, mut hi) = (t0, t1);
        for _ in 0..HALVE {
            let mid = 0.5 * (lo.0 + hi.0);
            let s = at(mid)?;
            if (s > 0.0) == (lo.1 > 0.0) {
                lo = (mid, s);
            } else {
                hi = (mid, s);
            }
        }
        // a foot that jumps from one stretch of `b` to another is no crossing, nor is a `b`
        // that ends there (row PF14103)
        (lo.1.abs().min(hi.1.abs()) <= reach)
            .then(|| a.curve.point(lo.0))
            .filter(|&p| closed || !ends_at(b, param(b.over, nearest_sample(b, p)), p, past))
    };
    for stretch in samples.split(Option::is_none) {
        let s: Vec<(f64, f64)> = stretch.iter().flatten().copied().collect();
        // further than the reach on both sides, at two samples
        let mut far: Option<(f64, f64)> = None;
        for &x in s.iter().filter(|x| x.1.abs() > reach) {
            if let Some(f) = far
                && (f.1 > 0.0) != (x.1 > 0.0)
                && let Some(p) = passes(f, x)
            {
                return Some(p);
            }
            far = Some(x);
        }
        let Some(side) = far.map(|f| f.1.signum()) else {
            continue;
        };
        // or at a sample and between two
        for (i, x) in s.iter().enumerate() {
            let before = i.checked_sub(1).and_then(|j| s.get(j));
            let after = s.get(i + 1);
            let here = side * x.1;
            let drop = |y: &&(f64, f64)| side * y.1 < here;
            if before.as_ref().is_some_and(drop) || after.as_ref().is_some_and(drop) {
                continue;
            }
            // the least a parabola through the three has, less its own drop again
            if let (Some(p), Some(q)) = (before, after) {
                let (p, q) = (side * p.1, side * q.1);
                let bend = p - 2.0 * here + q;
                if here - 0.5 * bend > reach {
                    continue;
                }
            }
            let (lo, hi) = (before.map_or(x.0, |p| p.0), after.map_or(x.0, |q| q.0));
            let (t, least) = golden(lo, hi, LEAST, |t| at(t).map_or(f64::INFINITY, |s| side * s));
            if least < -reach
                && let Some(f) = [before, after]
                    .into_iter()
                    .flatten()
                    .find(|y| side * y.1 > reach)
                && let Some(p) = passes(*f, (t, side * least))
            {
                return Some(p);
            }
        }
    }
    None
}

/// Where rails `a` and `b` meet, if they do at a point inside one of them, and whether they
/// come within the reach at all, to be judged for a crossing ([`crosses`]).
fn meet(a: &Sampled<'_>, b: &Sampled<'_>, near: &Near, reach: f64) -> (Option<Meeting>, bool) {
    let k = near.at;
    let Some(&(d0, l)) = near.to.get(k) else {
        return (None, false);
    };
    if d0 > a.spacing + b.spacing + reach {
        return (None, false);
    }
    // an end of both: a meeting there splits neither. Where they come near again past it
    // ([`returns`]), each other local nearest sample is refined too (row `PF785`; the pin's
    // `split_touching_rails` takes every `curve_contacts` point), so a touch inside two rails
    // that share an end splits them there
    let at_end = |k: usize| k == 0 || k == SAMPLES - 1;
    if d0 <= reach && at_end(k) && at_end(l) {
        if !returns(a, b, near, k, reach) {
            return (None, false);
        }
        // perf: one refinement per other nearest sample of a pair that shares an end and
        // comes near again past it (row PF785); such pairs are judged by `crosses` anyway
        let window = a.spacing + b.spacing + reach;
        let mut lows: Vec<(f64, usize, usize)> = near
            .to
            .iter()
            .enumerate()
            .filter(|&(i, &(d, _))| {
                let at = |j: Option<usize>| {
                    j.and_then(|j| near.to.get(j))
                        .map_or(f64::INFINITY, |x| x.0)
                };
                i != k && d <= window && d <= at(i.checked_sub(1)) && d <= at(i.checked_add(1))
            })
            .map(|(i, &(d, l))| (d, i, l))
            .collect();
        lows.sort_by(|x, y| x.0.total_cmp(&y.0));
        let found = lows
            .into_iter()
            .find_map(|(_, i, l)| refine(a, b, i, l, reach).0);
        return (found, true);
    }
    refine(a, b, k, l, reach)
}

/// Rails `a` and `b` where [`judge`] finds no meeting: their meeting at the places where the one
/// sampled closer comes nearest the other ([`Places`]), the nearest first, or the point they cross
/// at. The nearest samples [`meet`] refines may lie away from a touch: beside it the rails part by
/// less than the samples of the two are out of step, and that depends on where each rail starts
/// (#4103).
// perf: a search per sample near the other rail and one per place, for a pair that is not proved
// apart and whose nearest samples hold no meeting
fn elsewhere(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    on: Option<(&Surface, &Homing)>,
    ([vertex, reach], past): ([f64; 2], f64),
    pay: &mut Pay<'_>,
) -> Result<Result<Option<Meeting>, Point3>, TouchError> {
    let (close, wide, turned) = closer_first(a, b);
    let places = Places::of(close, wide, reach, pay)?;
    let mut met = None;
    search(close, wide, &places, [vertex, reach], pay, |m, _| {
        met = Some(m);
        Ok(true)
    })?;
    let Some(met) = met else {
        return Ok(Ok(None));
    };
    if let Some(on) = on
        && let Some(p) = crosses(a, b, &Near::of(a, b), on, (reach, past))
            .or_else(|| crosses(b, a, &Near::of(b, a), on, (reach, past)))
    {
        return Ok(Err(p));
    }
    Ok(Ok(Some(met.turned(turned))))
}

/// The two rails, the one with its samples closer together first, and whether that is `b`: two
/// touches between two samples of the other rail are apart on it, whichever rail is asked first.
fn closer_first<'s, 'c>(
    a: &'s Sampled<'c>,
    b: &'s Sampled<'c>,
) -> (&'s Sampled<'c>, &'s Sampled<'c>, bool) {
    if b.spacing < a.spacing {
        (b, a, true)
    } else {
        (a, b, false)
    }
}

/// The other meetings of `a` and `b`, which are not proved to meet at `first` only: the rim of an
/// ellipse and the foot of a boss touch at both ends of the short axis. Two are apart where a point
/// of the rail sampled closer between them lies further than `reach` from the other, on both ways
/// round a closed one: one of its samples, or the furthest point found between two of them, as a
/// stretch past the reach may lie between two samples.
// perf: a search per place near the other rail, for a pair that meets and is not proved to meet once
// (#4103), and one between two samples where a place found has no sample past the reach before it
fn further(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    first: &Meeting,
    [vertex, reach]: [f64; 2],
    pay: &mut Pay<'_>,
) -> Result<Vec<Meeting>, TouchError> {
    let (close, wide, turned) = closer_first(a, b);
    let first = first.turned(turned);
    let places = Places::of(close, wide, reach, pay)?;
    let closed = close.closed(reach);
    let (from, to) = (close.over.min(), close.over.max());
    let off = &places.off;
    // whether the rails part past the reach between two parameters
    let part = |lo: f64, hi: f64, pay: &mut Pay<'_>| -> Result<bool, TouchError> {
        let inside = |i: usize| (lo..=hi).contains(&param(close.over, i));
        if (off.iter().enumerate()).any(|(i, &d)| d > reach && inside(i)) {
            return Ok(true);
        }
        let mut stops = vec![lo];
        stops.extend(
            (0..SAMPLES)
                .filter(|&i| inside(i))
                .map(|i| param(close.over, i)),
        );
        stops.push(hi);
        for w in stops.windows(2) {
            if let &[s, t] = w
                && s < t
            {
                pay.take(HUMP + 3)?;
                let gap = |t: f64| foot_on(wide, close.curve.point(t), reach).1;
                if hump(s, t, reach, gap).is_some() {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    };
    let apart = |s: f64, t: f64, pay: &mut Pay<'_>| -> Result<bool, TouchError> {
        let (lo, hi) = (s.min(t), s.max(t));
        Ok(part(lo, hi, pay)? && (!closed || part(from, lo, pay)? || part(hi, to, pay)?))
    };
    let mut met: Vec<Meeting> = Vec::new();
    search(close, wide, &places, [vertex, reach], pay, |m, pay| {
        for x in core::iter::once(&first).chain(&met) {
            if !apart(x.a.t, m.a.t, pay)? {
                return Ok(false);
            }
        }
        met.push(m);
        Ok(false)
    })?;
    Ok(met.into_iter().map(|m| m.turned(turned)).collect())
}

/// Hands `take` each meeting of `a` and `b` in the brackets of `places`, and in the rest of a run
/// that was cut ([`Found`]), until it answers that it has enough. A sample of `a` within the reach
/// that lies on no run so found, nor on that of an end of both, lies on a run of its own, which is
/// read last: of two touches beside two neighbouring samples only the nearer is at a low.
fn search(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    places: &Places,
    [vertex, reach]: [f64; 2],
    pay: &mut Pay<'_>,
    mut take: impl FnMut(Meeting, &mut Pay<'_>) -> Result<bool, TouchError>,
) -> Result<(), TouchError> {
    // the samples on a run that is known, the ends of both first
    let mut known = [false; SAMPLES];
    for (end, shared) in [a.over.min(), a.over.max()].into_iter().zip(places.ends) {
        if shared {
            places.cover(a, b, end, reach, &mut known, pay)?;
        }
    }
    for &low in &places.lows {
        let mut next = Some(low);
        // a rest may hold a further one, as often as a run is cut
        for _ in 0..=SPLITS {
            let Some(low) = next else {
                break;
            };
            let found = met_beside(a, b, low, [vertex, reach], pay)?;
            if let Some(met) = found.met {
                if take(met, pay)? {
                    return Ok(());
                }
                places.cover(a, b, met.a.t, reach, &mut known, pay)?;
            }
            next = found.rest;
        }
    }
    for (i, &d) in places.off.iter().enumerate() {
        if d > reach || known.get(i) != Some(&false) {
            continue;
        }
        let t = param(a.over, i);
        places.cover(a, b, t, reach, &mut known, pay)?;
        if let Some(met) = met_on_run(a, b, t, [vertex, reach], pay)?.met
            && take(met, pay)?
        {
            return Ok(());
        }
    }
    Ok(())
}

/// Where the cubic over `[0, 1]` with these values and slopes at its two ends has a least value inside:
/// the stretch about it, from the greatest value inside or an end to the next.
fn dip([p, q]: [f64; 2], [m, n]: [f64; 2]) -> Option<(f64, f64)> {
    // its slope is `3 a u^2 + 2 b u + m`
    let a = 2.0 * (p - q) + m + n;
    let b = 3.0 * (q - p) - 2.0 * m - n;
    let root = (b * b - 3.0 * a * m).sqrt();
    let (least, most) = (-m / (b + root), -(b + root) / (3.0 * a));
    if !(least > 0.0 && least < 1.0) {
        return None;
    }
    Some(if most > 0.0 && most < least {
        (most, 1.0)
    } else if most > least && most < 1.0 {
        (0.0, most)
    } else {
        (0.0, 1.0)
    })
}

/// Where rail `a` comes near rail `b`, read off the distance from `a`'s samples to `b` itself and
/// not to `b`'s samples, whose steps along `b` would hide a touch (#4103).
struct Places {
    /// Each sample's distance to the other rail, infinite where the samples of the two are too far
    /// apart for a meeting.
    off: Vec<f64>,
    /// The brackets to look in, by the rail's parameter, the nearest first: the steps either side of
    /// a sample no further from the other rail than its neighbours are, and the part of each step where
    /// the distances and their slopes at its two samples have a low between them ([`dip`]). The second
    /// holds a touch whose two samples lie further off than the one beyond, at another touch.
    lows: Vec<(f64, f64)>,
    /// Whether each end of the rail is an end of the other too.
    ends: [bool; 2],
}

impl Places {
    fn of(
        a: &Sampled<'_>,
        b: &Sampled<'_>,
        reach: f64,
        pay: &mut Pay<'_>,
    ) -> Result<Self, TouchError> {
        /// The part of a step over which the distance's slope at a sample is read.
        const PART: f64 = 1.0 / 64.0;
        /// Less than this is the rounding of a distance, in mm.
        const LEVEL: f64 = 1e-12;
        let window = a.spacing + b.spacing + reach;
        let near = Near::of(a, b);
        pay.take(near.to.iter().filter(|x| x.0 <= window).count())?;
        let off: Vec<f64> = (a.points.iter().zip(&near.to))
            .map(|(&p, &(d, _))| {
                if d <= window {
                    foot_on(b, p, reach).1
                } else {
                    f64::INFINITY
                }
            })
            .collect();
        let at = |j: Option<usize>| j.and_then(|j| off.get(j)).map_or(f64::INFINITY, |&d| d);
        // an end of both is their one vertex already
        let shared = |i: usize| {
            let end =
                |p: &Point3, q: Option<&Point3>| q.is_some_and(|q| (*q - *p).length() <= reach);
            (i == 0 || i == SAMPLES - 1)
                && (a.points.get(i))
                    .is_some_and(|p| end(p, b.points.first()) || end(p, b.points.last()))
        };
        let mut lows: Vec<(f64, (f64, f64))> = (off.iter().enumerate())
            .filter(|&(i, &d)| {
                d <= window && d <= at(i.checked_sub(1)) && d <= at(i.checked_add(1)) && !shared(i)
            })
            .map(|(i, &d)| (d, bracket(a, i)))
            .collect();
        let steps: Vec<(usize, f64)> = (off.windows(2).enumerate())
            .filter_map(|(i, w)| match w {
                &[c, d] if c.max(d).is_finite() => Some((i, c.min(d))),
                _ => None,
            })
            .collect();
        pay.take(2 * steps.len())?;
        for (i, d) in steps {
            let (lo, hi) = (param(a.over, i), param(a.over, i + 1));
            let [from, to] = [at(Some(i)), at(Some(i + 1))];
            let gap = |t: f64| foot_on(b, a.curve.point(t), reach).1;
            let [up, down] = [lo + (hi - lo) * PART, hi - (hi - lo) * PART].map(gap);
            let slopes = [up - from, to - down];
            // level to a rounding
            if slopes.iter().all(|x| x.abs() <= LEVEL) {
                continue;
            }
            if let Some((u, v)) = dip([from, to], slopes.map(|x| x / PART)) {
                lows.push((d, (lo + (hi - lo) * u, lo + (hi - lo) * v)));
            }
        }
        lows.sort_by(|x, y| x.0.total_cmp(&y.0));
        let lows = lows.into_iter().map(|x| x.1).collect();
        let ends = [0, SAMPLES - 1].map(shared);
        Ok(Self { off, lows, ends })
    }

    /// Marks in `known` the samples of `a` on the run about `t`: those reached from it, each way, with
    /// no place found between where the rails part past `reach`.
    // perf: one search per sample of the run, each sample once
    fn cover(
        &self,
        a: &Sampled<'_>,
        b: &Sampled<'_>,
        t: f64,
        reach: f64,
        known: &mut [bool; SAMPLES],
        pay: &mut Pay<'_>,
    ) -> Result<(), TouchError> {
        let gap = |t: f64| foot_on(b, a.curve.point(t), reach).1;
        let closed = a.closed(reach);
        let past = (0..SAMPLES).take_while(|&i| param(a.over, i) < t).count();
        // the samples in turn, a closed rail's round to where it began
        let round = |i: usize| closed.then_some(i);
        let mut up = (past..SAMPLES).chain((0..past).filter_map(round));
        let mut down = (0..past)
            .rev()
            .chain((past..SAMPLES).rev().filter_map(round));
        let ways: [&mut dyn Iterator<Item = usize>; 2] = [&mut up, &mut down];
        for way in ways {
            let mut from = t;
            for i in way {
                let (to, d) = (param(a.over, i), self.off.get(i));
                if d.is_none_or(|&d| d > reach) {
                    break;
                }
                // from the last sample on to the first, and back, the two are one point
                let across = (to - from).abs() > 0.5 * a.over.length();
                if !across && to != from {
                    pay.take(HUMP + 3)?;
                    if hump(from, to, reach, gap).is_some() {
                        break;
                    }
                }
                let Some(known) = known.get_mut(i) else {
                    break;
                };
                if *known {
                    break;
                }
                *known = true;
                from = to;
            }
        }
        Ok(())
    }
}

impl Meeting {
    /// Whether the two rails can be split at one vertex here. At an end of either the other is
    /// split at that end's vertex, so there the two are to be within `vertex` of each other, the
    /// distance within which two points are one: rails that overlap by more are left to the band
    /// test, which refuses them by name. The finished body holds the other rail's new edge ends to
    /// `vertex` from that end's vertex, so a gap of `vertex` itself is left out: a rounding takes it
    /// past.
    fn one_vertex(&self, vertex: f64) -> bool {
        /// The part of `vertex` left for the rounding of the points.
        const ROUNDING: f64 = 1e-4;
        (self.a.end.is_none() && self.b.end.is_none())
            || 2.0 * self.gap <= vertex * (1.0 - ROUNDING)
    }

    /// The same meeting with the rails named the other way round, where `turned`.
    fn turned(mut self, turned: bool) -> Self {
        if turned {
            core::mem::swap(&mut self.a, &mut self.b);
        }
        self
    }
}

/// What a run about a nearest point gives ([`met_about`]).
struct Found {
    /// The meeting in it, if the rails touch there and not at an end of both.
    met: Option<Meeting>,
    /// Where the run first read was cut, as the rails part past the reach within it: the part of it
    /// beyond, which holds another run.
    rest: Option<(f64, f64)>,
    /// Whether both ends of the run were found and the rails lie the same way round at its middle as
    /// there: a touch, or two with a shallow stretch between, and no overlap. Read over a long run.
    beside: bool,
}

/// The meeting of `a` and `b` in the bracket `low` of `a`, if they come within `reach` there
/// ([`Meeting::one_vertex`]).
fn met_beside(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    (lo, hi): (f64, f64),
    [vertex, reach]: [f64; 2],
    pay: &mut Pay<'_>,
) -> Result<Found, TouchError> {
    pay.take(STEPS + 2)?;
    let closed = a.closed(reach);
    let (ta, d) = golden(lo, hi, STEPS, |t| {
        a.on(closed, t)
            .map_or(f64::INFINITY, |t| foot_on(b, a.curve.point(t), reach).1)
    });
    match a.on(closed, ta) {
        Some(ta) if d <= reach => met_on_run(a, b, ta, [vertex, reach], pay),
        _ => Ok(Found {
            met: None,
            rest: None,
            beside: false,
        }),
    }
}

/// The meeting of `a` and `b` about the nearest point of `a`, at `ta`, where the two can be split at
/// one vertex ([`Meeting::one_vertex`]), over a run of any length ([`met_about`]). Over a long run
/// that overlaps they are to be within `vertex` of each other at its middle: the two crossings of a
/// deeper overlap are looked for within half a sample ([`lens`]), and may lie further apart there.
/// How long a run is counts in samples of `a`, so one that does not overlap is held to `reach`, long
/// or short, and the answer does not depend on which rail is `a`.
fn met_on_run(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    ta: f64,
    [vertex, reach]: [f64; 2],
    pay: &mut Pay<'_>,
) -> Result<Found, TouchError> {
    let foot = |p: Point3| foot_on(b, p, reach);
    pay.take(Pay::RUN)?;
    let mut short = met_about(a, b, ta, foot, reach, false);
    short.met = short.met.filter(|m| m.one_vertex(vertex));
    if short.met.is_some() {
        return Ok(short);
    }
    pay.take(Pay::LONG_RUN)?;
    let mut long = met_about(a, b, ta, foot, reach, true);
    let beside = long.beside;
    long.met = (long.met).filter(|m| m.one_vertex(vertex) && (beside || 2.0 * m.gap <= vertex));
    long.rest = long.rest.or(short.rest);
    Ok(long)
}

/// The nearest point of `b` to `p`, about `b`'s sample nearest it: its parameter and its distance.
/// The sample is looked for at each point: where the other rail is sampled wider than `b`, the foot
/// leaves the samples next to the one nearest that rail's own sample.
fn foot_on(b: &Sampled<'_>, p: Point3, reach: f64) -> (f64, f64) {
    let l = nearest_sample(b, p);
    nearest_about(b, bracket(b, l), across_seam(b, l, reach), p)
}

/// `b`'s sample nearest `p`.
fn nearest_sample(b: &Sampled<'_>, p: Point3) -> usize {
    let mut l = (f64::INFINITY, 0);
    for (k, q) in b.points.iter().enumerate() {
        let d = (*q - p).length();
        if d < l.0 {
            l = (d, k);
        }
    }
    l.1
}

/// The parameters of the samples either side of `s`'s sample `k`.
fn bracket(s: &Sampled<'_>, k: usize) -> (f64, f64) {
    let lo = param(s.over, k.saturating_sub(1));
    let hi = param(s.over, (k + 1).min(SAMPLES - 1));
    (lo, hi)
}

/// The other side of the seam of a closed rail whose nearest sample `l` is at or next to it: it is
/// near too (next to it, for the run about the touch, [`run_middle`]).
fn across_seam(b: &Sampled<'_>, l: usize, reach: f64) -> Option<(f64, f64)> {
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    match l {
        0 | 1 if closed => Some(bracket(b, SAMPLES - 1)),
        _ if closed && l >= SAMPLES - 2 => Some(bracket(b, 0)),
        _ => None,
    }
}

/// The nearest point on `b` to `p`, searched over `near` and `across` ([`across_seam`]): its
/// parameter and its distance.
fn nearest_about(
    b: &Sampled<'_>,
    near: (f64, f64),
    across: Option<(f64, f64)>,
    p: Point3,
) -> (f64, f64) {
    let dist = |u: f64| (b.curve.point(u) - p).length();
    let one = golden(near.0, near.1, STEPS, dist);
    match across {
        Some((lo, hi)) => {
            let two = golden(lo, hi, STEPS, dist);
            if two.1 < one.1 { two } else { one }
        }
        None => one,
    }
}

/// The meeting of `a` and `b` refined from `a`'s sample `k` and `b`'s nearest sample `l`
/// ([`meet`]), and whether the pair is to be judged across.
fn refine(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    k: usize,
    l: usize,
    reach: f64,
) -> (Option<Meeting>, bool) {
    let across = across_seam(b, l, reach);
    let nearest = |near: (f64, f64), p: Point3| nearest_about(b, near, across, p);
    let (mut near, mut ta, mut d) = {
        let near = bracket(b, l);
        let (alo, ahi) = bracket(a, k);
        let (ta, d) = golden(alo, ahi, STEPS, |t| nearest(near, a.curve.point(t)).1);
        (near, ta, d)
    };
    // row PF2742: where the nearest samples' neighbours hold no meeting, each rail's samples
    // about its nearest one within half the other's sample step of the other's nearest
    // sample are read: a rail shorter than that step is read whole, as its nearest sample may
    // be its far end from the meeting (20176's corner link, 0.013 long beside a rail sampled
    // every 0.2). Where the two are sampled alike that is the neighbours again, and no second
    // read is made; a meeting the first read finds is kept as before.
    // perf: one more golden search per pair of nearest samples with no meeting next to them
    // whose windows widen (rails sampled unlike), row PF2742
    if d > reach {
        let window = |s: &Sampled<'_>, at: usize, to: Option<&Point3>, half: f64| {
            let to = to?;
            let within = |m: usize| s.points.get(m).is_some_and(|q| (*q - *to).length() <= half);
            let (mut lo, mut hi) = (at.saturating_sub(1), (at + 1).min(SAMPLES - 1));
            let wide = (lo > 0 && within(lo - 1)) || (hi + 1 < SAMPLES && within(hi + 1));
            while lo > 0 && within(lo - 1) {
                lo -= 1;
            }
            while hi + 1 < SAMPLES && within(hi + 1) {
                hi += 1;
            }
            wide.then(|| (param(s.over, lo), param(s.over, hi)))
        };
        let wa = window(a, k, b.points.get(l), 0.5 * b.spacing + reach);
        let wb = window(b, l, a.points.get(k), 0.5 * a.spacing + reach);
        if wa.is_none() && wb.is_none() {
            return (None, false);
        }
        near = wb.unwrap_or(near);
        let (alo, ahi) = wa.unwrap_or_else(|| bracket(a, k));
        (ta, d) = golden(alo, ahi, STEPS, |t| nearest(near, a.curve.point(t)).1);
        if d > reach {
            return (None, false);
        }
    }
    (
        met_about(a, b, ta, |p| nearest(near, p), reach, false).met,
        true,
    )
}

/// The meeting of `a` and `b` about the nearest point of `a`, at `ta`, `on_b` giving the parameter
/// and the distance of the nearest point of `b`. `None` where the two run together there, or meet
/// at an end of both. `flat` takes a touch over a longer run too ([`run_middle`]). The two lie within
/// `reach` of each other at the meeting: where they do not at the place the run gives, it stays at `ta`.
///
/// A run about a seam of `a` at which `b` ends too holds an end of both off its middle, where the
/// rails part unlike on its two sides. That end is their vertex already, unless the rails cross there
/// and again in the run: then they lie the other way round at its middle than at its ends.
fn met_about(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    ta: f64,
    on_b: impl Fn(Point3) -> (f64, f64),
    reach: f64,
    flat: bool,
) -> Found {
    /// The part of `reach` two rails are to lie past each other to have crossed.
    const PAST: f64 = 1e-3;
    let gap = |t: f64| on_b(a.curve.point(t)).1;
    // a stretch where the rails run together is not a point: they lie within the reach a
    // quarter sample on from the middle of the run about the nearest point
    let step = a.over.length() / ((SAMPLES - 1) as f64) / 4.0;
    let to_b = |t: f64| {
        let p = a.curve.point(t);
        b.curve.point(on_b(p).0) - p
    };
    let long: Option<&dyn Fn(f64) -> Vec3> = if flat { Some(&to_b) } else { None };
    let (middle, rest) = run_middle(a, ta, step, reach, gap, long);
    let none = Found {
        met: None,
        rest,
        beside: false,
    };
    let Some(Middle { at, run }) = middle else {
        return none;
    };
    let ta = if gap(at) <= reach { at } else { ta };
    let pa = a.curve.point(ta);
    let (tb, _) = on_b(pa);
    let pb = b.curve.point(tb);
    let end = |s: &Sampled<'_>, p: Point3| {
        [s.over.min(), s.over.max()]
            .iter()
            .position(|&t| (s.curve.point(t) - p).length() <= reach)
    };
    let (ea, eb) = (end(a, pa), end(b, pb));
    if ea.is_some() && eb.is_some() {
        return none;
    }
    let mut beside = false;
    if let Some((first, last)) = run {
        let (lo, hi) = (a.over.min(), a.over.max());
        let seam = (first < lo || last > hi) && end(b, a.curve.point(lo)).is_some();
        if flat || seam {
            let way = a.on(true, first).map_or(Vec3::ZERO, to_b);
            beside = to_b(ta).dot(way) >= -PAST * reach * way.length();
        }
        if seam && beside {
            return none;
        }
    }
    let at = |s: &Sampled<'_>, t: f64, end: Option<usize>| RailAt {
        chain: s.chain,
        face: s.face,
        rail: s.rail,
        t,
        end,
    };
    Found {
        met: Some(Meeting {
            a: at(a, ta, ea),
            b: at(b, tb, eb),
            point: pa + (pb - pa) * 0.5,
            gap: 0.5 * (pb - pa).length(),
            proved: false,
            along: false,
        }),
        rest,
        beside,
    }
}

/// The point of `c` over `over` nearest `q`, of every kind of curve ([`Curve::invert_within`]).
/// `None` where the curve has no certified search (a weight that is not positive).
fn nearest_within(
    c: &Curve,
    over: Extent1d,
    q: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, TouchError> {
    budget.charge(1).map_err(TouchError::Exhausted)?;
    match c.invert_within(q, Some(&over), budget, stop) {
        Ok(found) => Ok(Some(c.foot_within(&over, q, found))),
        Err(CurveError::Exhausted(x)) => Err(TouchError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(TouchError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Row `PF4355`: the two crossings of rails `a` and `b` that meet at `met` across a lens, each
/// a meeting inside both rails from which the two run together (the pin's `curve_contacts`
/// stretch, which its stitch and `fillet_brep_pieces_along` make one edge). Rails whose
/// bands overlap by less than the join ([`meetings`]) but by more than `reach` lie further
/// apart than one vertex between their crossings; one meeting between them (row `PF575`)
/// left each round's face running through the other's there. Split at both crossings, the
/// two pieces between are one edge ([`crate::insert`]'s parting, row `PF972`). `None` where
/// the rails lie within `reach` at the meeting (one meeting is one vertex there), where a
/// crossing is not found within two quarter samples of it on each side, or lies within
/// `reach` of an end of either rail. A net's rail is a NURBS curve, whose foot takes the
/// certified search (row `PF7677`): read as "no crossing", its refusal by [`Curve::invert`]
/// left one meeting where two are needed.
// perf: up to 2 x (16 + HALVE) offsets and two inversions per meeting whose rails lie
// further apart than the reach (row PF4355)
fn lens(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    met: &Meeting,
    on: (&Surface, &Homing),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Meeting; 2]>, TouchError> {
    /// Eighth steps out from the meeting, two quarter samples each way.
    const OUT: usize = 16;
    if met.a.end.is_some() || met.b.end.is_some() || 2.0 * met.gap <= reach {
        return Ok(None);
    }
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    let off = |t: f64| offset(b, on, closed, met.b.t, a.curve.point(t));
    let Some(mid) = off(met.a.t) else {
        return Ok(None);
    };
    let side = mid > 0.0;
    let step = a.over.length() / ((SAMPLES - 1) as f64) / 4.0;
    let crossing = |sign: f64| -> Option<f64> {
        let mut inner = met.a.t;
        for i in 1..=OUT {
            let t = met.a.t + sign * step * (i as f64) / 8.0;
            if !(a.over.min()..=a.over.max()).contains(&t) {
                return None;
            }
            if (off(t)? > 0.0) != side {
                let (mut lo, mut hi) = (inner, t);
                for _ in 0..HALVE {
                    let m = 0.5 * (lo + hi);
                    if (off(m)? > 0.0) == side {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                return Some(0.5 * (lo + hi));
            }
            inner = t;
        }
        None
    };
    let (Some(t0), Some(t1)) = (crossing(-1.0), crossing(1.0)) else {
        return Ok(None);
    };
    let inside = |s: &Sampled<'_>, p: Point3| {
        [s.over.min(), s.over.max()]
            .iter()
            .all(|&t| (s.curve.point(t) - p).length() > reach)
    };
    let mut at = |t: f64| -> Result<Option<Meeting>, TouchError> {
        let p = a.curve.point(t);
        let Some(foot) = nearest_within(b.curve, b.over, p, budget, stop)? else {
            return Ok(None);
        };
        let q = b.curve.point(foot.at);
        if foot.distance > reach || !inside(a, p) || !inside(b, q) {
            return Ok(None);
        }
        let rail = |s: &Sampled<'_>, t: f64| RailAt {
            chain: s.chain,
            face: s.face,
            rail: s.rail,
            t,
            end: None,
        };
        Ok(Some(Meeting {
            a: rail(a, t),
            b: rail(b, foot.at),
            point: p + (q - p) * 0.5,
            gap: 0.5 * foot.distance,
            proved: false,
            along: true,
        }))
    };
    let (Some(first), Some(second)) = (at(t0)?, at(t1)?) else {
        return Ok(None);
    };
    Ok(Some([first, second]))
}

/// One side of the run about a nearest point ([`run_middle`]).
enum Side {
    /// The run's end, by the rail's parameter (a closed rail's carried over its seam).
    End(f64),
    /// The run reaches the end of an open rail, at this parameter.
    Open(f64),
    /// Still within the reach two quarter samples on: the rails run together.
    Along,
}

/// The place a run about a nearest point gives ([`run_middle`]).
struct Middle {
    /// The rail's parameter.
    at: f64,
    /// The run's two ends where both were found, a closed rail's carried over its seam.
    run: Option<(f64, f64)>,
}

/// A point between `s` and `t` where `gap` is more than `reach`: `t` itself, or the furthest found.
fn hump(s: f64, t: f64, reach: f64, gap: impl Fn(f64) -> f64) -> Option<f64> {
    if gap(t) > reach {
        return Some(t);
    }
    let (at, least) = golden(s.min(t), s.max(t), HUMP, |u| -gap(u));
    (-least > reach).then_some(at)
}

/// The middle of the run about `ta` over which rail `a` lies within `reach` of the other rail
/// (`gap`): the pin's meeting where the two come within the reach on one short run (its
/// `curve_contacts` places one solution inside the run; row `PF575`). Rails that touch, or
/// miss by less than the reach, are nearest at its middle where the run is even about the
/// touch; rails whose bands overlap by less than the reach cross twice inside it, and its
/// middle is the touch between, not either crossing. A closed rail's run is followed over its
/// seam, and a middle within the reach of the seam is the seam's end on `ta`'s side, so a
/// touch at the seam stays at it. Where the run reaches an end of an open rail (a meeting at
/// that end), `ta` is kept and the other side alone is judged.
///
/// The ends are looked for from points half a sample off, so a run found may hold two, with a stretch
/// between them where the rails part past the reach. Where such a place is found between `ta` and the
/// middle, the run is cut there and the part about `ta` is taken; the part beyond the first cut is
/// returned too. After [`SPLITS`] cuts `ta` itself is the place. A stretch past the reach on the
/// far side of the middle is not looked for.
///
/// `None` where the rails run together: the run is longer than half a sample (`step` a
/// quarter of one), each end found by bisection within two quarter samples of `ta`. With `to_b`,
/// the way from the rail to the other one, a longer run is a touch too where the two part from its
/// middle as two arcs do ([`parts`], #4103): two circles of nearly one radius, one in the other,
/// or a straight rail and a flat arc's. Such a run may reach an end of an open rail, or both, and
/// `ta` is kept then. Two rails side by side over their whole length reach both as well: a strip
/// between them that is narrower than the reach is no touch.
// perf: up to 2 x HALVE + 2 more distances to the other rail per meeting found (PF575), HUMP + 3 more
// where the middle lies off `ta` by more than the reach, and HALVE + HUMP + 3 per cut; with
// `to_b` up to 2 more per half sample of the rail
fn run_middle(
    a: &Sampled<'_>,
    ta: f64,
    step: f64,
    reach: f64,
    gap: impl Fn(f64) -> f64,
    to_b: Option<&dyn Fn(f64) -> Vec3>,
) -> (Option<Middle>, Option<(f64, f64)>) {
    let (lo, hi) = (a.over.min(), a.over.max());
    let closed = a.closed(reach);
    let on = |t: f64| a.on(closed, t);
    let within = |t: f64| on(t).is_some_and(|u| gap(u) <= reach);
    // how many half samples a run may reach on each side
    let halves = if to_b.is_some() {
        2 * (SAMPLES as u32 - 1)
    } else {
        1
    };
    // the run's end between a point within the reach and one past it
    let edge = |mut inner: f64, mut outer: f64| {
        for _ in 0..HALVE {
            let mid = 0.5 * (inner + outer);
            if within(mid) {
                inner = mid;
            } else {
                outer = mid;
            }
        }
        0.5 * (inner + outer)
    };
    let side = |sign: f64| {
        // the last point found within the reach, and the first one past it
        let mut inner = ta;
        let mut outer = None;
        for k in 1..=halves {
            let far = ta + sign * 2.0 * step * f64::from(k);
            match on(far) {
                Some(_) if within(far) => inner = far,
                Some(_) => {
                    outer = Some(far);
                    break;
                }
                None => {
                    let end = if sign < 0.0 { lo } else { hi };
                    if gap(end) <= reach {
                        return Side::Open(end);
                    }
                    outer = Some(end);
                    break;
                }
            }
        }
        outer.map_or(Side::Along, |outer| Side::End(edge(inner, outer)))
    };
    let middle = |first: f64, last: f64| {
        let mid = on(0.5 * (first + last))?;
        let seam = a.curve.point(lo);
        if closed && (a.curve.point(mid) - seam).length() <= reach {
            return Some(if ta - lo <= hi - ta { lo } else { hi });
        }
        Some(mid)
    };
    let touch = |first: f64, last: f64| {
        to_b.is_some_and(|to_b| parts(|t| on(t).map(to_b), first, last, reach))
    };
    let kept = |at: f64| Middle { at, run: None };
    let found = match (side(-1.0), side(1.0)) {
        (Side::Along, _) | (_, Side::Along) => None,
        (Side::End(mut first), Side::End(mut last)) => {
            let far = |t: f64| on(t).map_or(f64::INFINITY, &gap);
            let point = |t: f64| on(t).map(|t| a.curve.point(t));
            let mut rest = None;
            let mut whole = false;
            for cut in 0..=SPLITS {
                let mid = 0.5 * (first + last);
                let beside = (point(mid).zip(point(ta)))
                    .is_some_and(|(p, q)| (p - q).length() <= reach && far(mid) <= reach);
                let past = if beside {
                    None
                } else {
                    hump(ta, mid, reach, far)
                };
                let Some(past) = past else {
                    whole = true;
                    break;
                };
                if cut == SPLITS {
                    break;
                }
                if past > ta {
                    rest = rest.or(Some((past, last)));
                    last = edge(ta, past);
                } else {
                    rest = rest.or(Some((first, past)));
                    first = edge(ta, past);
                }
            }
            let run = Some((first, last));
            let met = if !whole {
                Some(Middle { at: ta, run })
            } else if last - first < 2.0 * step || touch(first, last) {
                middle(first, last).map(|at| Middle { at, run })
            } else {
                None
            };
            return (met, rest);
        }
        (Side::End(end), Side::Open(open)) | (Side::Open(open), Side::End(end)) => {
            ((end - ta).abs() < step || touch(end.min(open), end.max(open))).then(|| kept(ta))
        }
        // without `to_b` the whole rail is within half a sample of `ta` on both sides
        (Side::Open(first), Side::Open(last)) => {
            (to_b.is_none() || touch(first, last)).then(|| kept(ta))
        }
    };
    (found, None)
}

/// Whether two rails part from the middle of the run `first..last`, over which they lie within
/// `reach` of each other, as two arcs that touch do. The way `to_b` from one to the other then grows
/// with the square of the distance from the touch: half way to both ends of the run it differs from
/// the way at the middle by a quarter of what it does at the ends, `reach` or more. Rails that run
/// together over a stretch, or side by side, keep the way they have.
fn parts(to_b: impl Fn(f64) -> Option<Vec3>, first: f64, last: f64, reach: f64) -> bool {
    let (mid, quarter) = (0.5 * (first + last), 0.25 * (last - first));
    let (Some(p), Some(m), Some(q)) = (to_b(mid - quarter), to_b(mid), to_b(mid + quarter)) else {
        return false;
    };
    // the two differences together, half of `reach` for two arcs
    (p - m * 2.0 + q).length() >= 0.25 * reach
}

#[cfg(test)]
mod tests {
    use super::{
        Extent1d, FaceId, FaceRail, Meeting, Pay, Point3, RunEdge, Sampled, Stop, Surface,
        TouchError, Vec3, band_width_bound, dip, further, in_corner_wedge, judge, judge_all, lens,
        misses_line, one_circle, only_touch, rail_in_band, reach_band_clear, runs_along,
        straight_band_clear, whole_crossing,
    };
    use crate::unroll::Homing;
    use scx_curve::{Circle, Curve, Curve2, Ellipse, Line, Line2};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::Plane;

    const REACH: f64 = 4e-5;

    fn p(x: f64, y: f64) -> Point3 {
        Point3::new(x, y, 0.0)
    }

    /// `curve` over `[lo, hi]`, a rail on the plane `z = 0`.
    fn rail(curve: Curve, lo: f64, hi: f64) -> FaceRail {
        // a plane's normal is the same at every parameter, so any pcurve answers it
        let flat = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        FaceRail {
            face: FaceId::from_raw(0),
            curve,
            over: Extent1d::new(lo, hi).unwrap(),
            on_blend: flat.clone(),
            on_support: flat,
            closed_form: true,
            bound: None,
            pole: false,
        }
    }

    fn line(a: Point3, b: Point3) -> FaceRail {
        let along = Line::new(a, b - a).unwrap();
        rail(Curve::Line(along), 0.0, 1.0)
    }

    /// The circle of radius 10 about `(x, 0)`, from angle `lo` to `hi`.
    fn arc(x: f64, lo: f64, hi: f64) -> FaceRail {
        let frame = Frame::new(
            p(x, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        rail(
            Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap()),
            lo,
            hi,
        )
    }

    /// The judgement of the two, the same in either order.
    fn both(a: &FaceRail, b: &FaceRail) -> Result<Option<Meeting>, Point3> {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (s, t) = (Sampled::of([0; 3], a), Sampled::of([1, 0, 0], b));
        let one = judge(
            &s,
            &t,
            Some((&plane, &Homing::read(&plane))),
            (REACH, REACH),
        );
        let two = judge(
            &t,
            &s,
            Some((&plane, &Homing::read(&plane))),
            (REACH, REACH),
        );
        assert_eq!(one.is_err(), two.is_err(), "{one:?} {two:?}");
        one
    }

    /// The two rails on the flat of #649, in either order. The last seam pair
    /// puts the start of each rail at the same crossing.
    #[test]
    fn a_rail_that_ends_on_another_does_not_cross_it() {
        let on = line(p(0.0, -20.0), p(0.0, 20.0));
        for past in [-0.9 * REACH, 0.0, 0.9 * REACH] {
            for (from, to) in [(-20.0, past), (past, -20.0)] {
                let met = both(&line(p(from, 3.0), p(to, 3.0)), &on).unwrap().unwrap();
                assert!((met.point - p(0.0, 3.0)).length() <= REACH, "{met:?}");
                assert_eq!([met.a.end, met.b.end].iter().flatten().count(), 1);
            }
            // leaning on it, where the way past it is measured along the rail, and round
            let lean = line(p(-20.0, -15.0), p(0.7 * past, 3.0));
            assert!(both(&lean, &on).is_ok(), "{past}");
            let round = arc(-10.0 + past, -1.0, 0.0);
            assert!(both(&round, &line(p(-8.0, 0.0), p(8.0, 0.0))).is_ok());
        }
        for past in [3.0 * REACH, 0.01, 1.0] {
            let over = line(p(-20.0, 3.0), p(past, 3.0));
            assert!(both(&over, &on).is_err(), "{past}");
        }
    }

    #[test]
    fn a_crossing_of_whole_circles_is_not_a_meeting_of_two_ends() {
        use core::f64::consts::{PI, TAU};

        let circle = |x, r| {
            let f = Frame::new(p(x, 0.0), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let (r, s) = (14.5, 5.5);
        for d in [9.4, 9.49] {
            let x = (d * d + r * r - s * s) / (2.0 * d);
            let u = scx_num::fmath::acos(x / r);
            let v = scx_num::fmath::acos((x - d) / s);
            for (lo, from) in [(PI, 0.0), (PI, PI), (u, v)] {
                let a = rail(circle(0.0, r), lo, lo + TAU);
                let b = rail(circle(d, s), from, from + TAU);
                let hit = both(&a, &b).unwrap_err();
                assert!((hit.distance(p(0.0, 0.0)) - r).abs() < 1e-12);
                assert!((hit.distance(p(d, 0.0)) - s).abs() < 1e-12);
            }
            // The same circles, but neither crossing lies on this half of the disc.
            let half = rail(circle(0.0, r), 0.5 * PI, 1.5 * PI);
            let hole = rail(circle(d, s), 0.0, TAU);
            assert!(both(&half, &hole).unwrap().is_none());
        }
        // A touch and an overlap within the join still go to the touch search.
        let disc = rail(circle(0.0, r), 0.0, TAU);
        for d in [r - s, r - s + 0.5 * REACH] {
            let hole = rail(circle(d, s), 0.0, TAU);
            assert!(both(&disc, &hole).is_ok());
        }
    }

    /// Every place `a` and `b` are split at ([`judge_all`], [`further`]), as [`meetings`] takes
    /// them, in both orders, each checked to be within the reach of both.
    fn places(a: &FaceRail, b: &FaceRail) -> [Vec<Point3>; 2] {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let homing = Homing::read(&plane);
        [[a, b], [b, a]].map(|[a, b]| {
            let (s, t) = (Sampled::of([0; 3], a), Sampled::of([1, 0, 0], b));
            let (budget, stop) = (&mut scx_num::budget::Budget::unlimited(), &Stop::new());
            let mut pay = Pay { budget, stop };
            let on = Some((&plane, &homing));
            let first = judge_all(&s, &t, on, ([REACH; 2], REACH), &mut pay);
            let first = first.unwrap().unwrap();
            let more = |m: &Meeting| further(&s, &t, m, [REACH; 2], &mut pay).unwrap();
            let more = first.as_ref().map_or_default(more);
            let all = first.into_iter().chain(more);
            all.inspect(|m| assert!(2.0 * m.gap <= REACH, "{m:?}"))
                .map(|m| m.point)
                .collect()
        })
    }

    /// #4103: two whole circles that touch have their one meeting at the touch, wherever either
    /// starts: from inside, from outside, where one is sampled three times as wide as the other or
    /// forty times, and where the radii are so near that the two lie within the reach of each other for
    /// longer than half a sample. Where both start there it is an end of both, and a hundredth apart they have
    /// none.
    #[test]
    fn whole_circles_touch_wherever_either_starts() {
        use core::f64::consts::TAU;

        let whole = |x: f64, r: f64, from: f64| {
            let f = Frame::new(p(x, 0.0), Vec3::Z, Vec3::X).unwrap();
            let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            rail(Curve::Circle(c), from, from + TAU)
        };
        // a step that hits the touch, and steps that miss it by a little
        let from = |k: i32| f64::from(k) * TAU / 24.0 + f64::from(k % 4) * 1e-3;
        // each pair, the way the second one's centre goes to part them, and the touch
        for (r, [x, s], part, at) in [
            (4.0, [-0.5, 3.5], 1.0, -4.0),
            (4.0, [10.0, 6.0], 1.0, 4.0),
            (12.0, [-8.0, 4.0], 1.0, -12.0),
            (40.0, [39.0, 1.0], -1.0, 40.0),
            (4.0, [-0.03, 3.97], 1.0, -4.0),
            (4.0, [-0.01, 3.99], 1.0, -4.0),
        ] {
            let at = p(at, 0.0);
            for i in 0..24 {
                for j in 0..24 {
                    let (a, b) = (whole(0.0, r, from(i)), whole(x, s, from(j)));
                    let ends = |c: &FaceRail| c.curve().point(c.over().min()).distance(at) < REACH;
                    let want = usize::from(!(ends(&a) && ends(&b)));
                    for got in places(&a, &b) {
                        assert_eq!(got.len(), want, "{r} {s}: {i} {j}: {got:?}");
                        for q in got {
                            assert!(q.distance(at) < 2.0 * REACH, "{r} {s}: {i} {j}: {q:?}");
                        }
                    }
                    let clear = whole(x + part * 0.01, s, from(j));
                    assert_eq!(places(&a, &clear), [[]; 2], "{r} {s}: {i} {j}");
                }
            }
        }
    }

    /// Rails that lie on each other for a stretch, or side by side within the reach, do not touch at
    /// a point, however far they part past it: no vertex in the middle of the stretch.
    #[test]
    fn rails_that_run_together_for_a_stretch_have_no_touch() {
        let straight = line(p(0.0, 0.0), p(40.0, 0.0));
        for off in [0.0, 1e-5] {
            let points = [[0.0, 0.5], [10.0, off], [30.0, off], [40.0, 0.5]];
            let points = points.map(|[x, y]| [x, y, 0.0]).to_vec();
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
            let bent = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            let beside = rail(Curve::Nurbs(std::sync::Arc::new(bent)), 0.0, 3.0);
            assert_eq!(places(&straight, &beside), [[]; 2], "{off}");
        }
    }

    /// Two rails within the reach of each other over their whole length: side by side, or leaning,
    /// they bound a strip and have no touch. Where one is bent, they touch at the top of its bend,
    /// also where the whole bend is within the reach.
    #[test]
    fn a_strip_along_the_whole_rails_is_no_touch_and_a_bend_is() {
        let straight = line(p(0.0, 0.0), p(40.0, 0.0));
        for [from, to] in [[0.0; 2], [1e-5; 2], [2e-5; 2], [3.9e-5; 2], [1e-5, 3e-5]] {
            let beside = line(p(0.0, from), p(40.0, to));
            assert_eq!(places(&straight, &beside), [[]; 2], "{from} {to}");
        }
        for high in [3e-5, 1e-3, 0.5] {
            // the parabola `high (1 - x / 20)^2`
            let points = [[0.0, high], [20.0, -high], [40.0, high]];
            let points = points.map(|[x, y]| [x, y, 0.0]).to_vec();
            let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let bent = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            let bent = rail(Curve::Nurbs(std::sync::Arc::new(bent)), 0.0, 1.0);
            for got in places(&straight, &bent) {
                assert_eq!(got.len(), 1, "{high}: {got:?}");
                assert!(got[0].distance(p(20.0, 0.0)) < 1e-2, "{high}: {got:?}");
            }
        }
    }

    /// #4103: the circle of radius 10 in the ellipse of half axes 20 and 10 touches it at `(0, 10)`
    /// and at `(0, -10)`. Both are found wherever either starts, but one that is an end of both.
    #[test]
    fn a_circle_in_an_ellipse_touches_it_twice() {
        use core::f64::consts::TAU;

        let round = |from: f64| {
            let [long, short] = [20.0, 10.0].map(Length::from_mm);
            let e = Ellipse::new(Frame::WORLD, long, short, Sense::Forward).unwrap();
            rail(Curve::Ellipse(e), from, from + TAU)
        };
        let from = |k: i32| f64::from(k) * TAU / 24.0 + f64::from(k % 3) * 1e-3;
        for i in 0..24 {
            for j in 0..24 {
                let (a, b) = (arc(0.0, from(i), from(i) + TAU), round(from(j)));
                let start = |c: &FaceRail| c.curve().point(c.over().min());
                let ends = |q: Point3| [&a, &b].iter().all(|c| start(c).distance(q) < REACH);
                let want: Vec<Point3> = [p(0.0, 10.0), p(0.0, -10.0)]
                    .into_iter()
                    .filter(|&q| !ends(q))
                    .collect();
                for got in places(&a, &b) {
                    assert_eq!(got.len(), want.len(), "{i} {j}: {got:?}");
                    for w in &want {
                        assert!(
                            got.iter().any(|q| q.distance(*w) < 2.0 * REACH),
                            "{i} {j}: {got:?}"
                        );
                    }
                }
            }
        }
    }

    /// Two touches that lie between two samples of the wider rail: a slender ellipse along the
    /// inside of a circle of radius 40, flatter than it there, touches it on both sides of its own
    /// middle, 5 mm apart. Both are found whichever rail is asked first, as the closer sampled one
    /// is read. The two rails part so slowly, and unlike on the two sides of a touch, that the
    /// middle of the run within the reach lies up to some thousandths along them from it.
    #[test]
    fn two_touches_between_two_samples_of_the_wider_rail_are_both_found() {
        use core::f64::consts::TAU;

        let (big, long, short) = (40.0_f64, 4.0_f64, 0.3_f64);
        // the ellipse `((x - c) / short)^2 + (y / long)^2 = 1` in the circle `x^2 + y^2 = big^2`:
        // the farthest point from the origin has `cos = c short / (long^2 - short^2)`, and
        // `c` is where that distance is `big`
        let d = long * long - short * short;
        let c = ((big * big - long * long) / (1.0 + short * short / d)).sqrt();
        let cos = c * short / d;
        let at = [1.0, -1.0].map(|k| p(c + short * cos, k * long * (1.0 - cos * cos).sqrt()));
        for from in [0.0, 1.0, 2.5, 4.0] {
            for start in [0.0, 0.1, 0.9, 3.0] {
                let f = Frame::new(p(c, 0.0), Vec3::Z, Vec3::Y).unwrap();
                let [a, b] = [long, short].map(Length::from_mm);
                let e = Ellipse::new(f, a, b, Sense::Forward).unwrap();
                let slim = rail(Curve::Ellipse(e), start, start + TAU);
                let f = Frame::new(p(0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
                let k = Circle::new(f, Length::from_mm(big), Sense::Forward).unwrap();
                let wide = rail(Curve::Circle(k), from, from + TAU);
                for got in places(&wide, &slim) {
                    assert_eq!(got.len(), 2, "{from} {start}: {got:?}");
                    for w in at {
                        let near = got.iter().any(|q| q.distance(w) < 1e-2);
                        assert!(near, "{from} {start}: {got:?}, not {w:?}");
                    }
                }
            }
        }
    }

    /// The circle of radius 40 and a slender ellipse inside it that touches it at two places,
    /// 1.39 mm apart, between which the rails part by 4.54e-5: more than the 4e-5 within which two
    /// rails touch, so that the halves of a run from either touch may bracket both. Each split lies
    /// where the two are within that, one at each touch, whichever rail is asked first, wherever
    /// either starts, and for the curves and their splines. Where both start at one touch, that end is
    /// their vertex there, and the other touch alone is split.
    #[test]
    fn two_touches_with_a_gap_just_past_the_reach_between_are_told_apart() {
        use core::f64::consts::TAU;

        const VERTEX: f64 = 2e-5;
        let (big, long, short) = (40.0_f64, 4.0_f64, 0.394_f64);
        let (l, s) = (long * long, short * short);
        let c = ((big * big - l) * (l - s) / l).sqrt();
        // both touches, by their height
        let high = 0.693_590_251_2;
        assert!((big - c - short - 4.544_768_552e-5).abs() < 1e-12);
        let round = |centre: f64, from: f64| {
            let f = Frame::new(p(centre, 0.0), Vec3::Z, Vec3::X).unwrap();
            let k = Circle::new(f, Length::from_mm(big), Sense::Forward).unwrap();
            (Curve::Circle(k), from)
        };
        let slim = |from: f64| {
            let f = Frame::new(p(c, 0.0), Vec3::Z, Vec3::Y).unwrap();
            let [a, b] = [long, short].map(Length::from_mm);
            let e = Ellipse::new(f, a, b, Sense::Forward).unwrap();
            (Curve::Ellipse(e), from)
        };
        // the rail itself, and its spline
        let rails = |(curve, from): (Curve, f64)| {
            let over = Extent1d::new(from, from + TAU).unwrap();
            let net = curve.nurbs_over(over).unwrap();
            let all = net.domain();
            [
                rail(curve, from, from + TAU),
                rail(Curve::Nurbs(std::sync::Arc::new(net)), all.min(), all.max()),
            ]
        };
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let homing = Homing::read(&plane);
        let split = |a: &FaceRail, b: &FaceRail| -> Vec<Point3> {
            let (s, t) = (Sampled::of([0; 3], a), Sampled::of([1, 0, 0], b));
            let (budget, stop) = (&mut scx_num::budget::Budget::unlimited(), &Stop::new());
            let mut pay = Pay { budget, stop };
            let on = Some((&plane, &homing));
            let first = judge_all(&s, &t, on, ([VERTEX, REACH], 1e-5), &mut pay);
            let first = first.unwrap().unwrap();
            let more = |m: &Meeting| further(&s, &t, m, [VERTEX, REACH], &mut pay).unwrap();
            let more = first.as_ref().map_or_default(more);
            let all = first.into_iter().chain(more);
            all.inspect(|m| {
                let [x, y] = [(a, m.a.t), (b, m.b.t)].map(|(r, t)| r.curve().point(t));
                assert!(x.distance(y) <= REACH, "{m:?}");
                assert!((x.distance(y) - 2.0 * m.gap).abs() < 1e-12, "{m:?}");
            })
            .map(|m| m.point)
            .collect()
        };
        // the seams the fault was found with, a round of others, and those at the upper touch
        let mut seams = vec![(1.0, 0.0)];
        for i in 0..5 {
            for j in 0..11 {
                let (i, j) = (f64::from(i), f64::from(j));
                seams.push((0.613 + i * 0.041, j * TAU / 31.0 / 11.0));
            }
        }
        let at = (0.017_340_625_313_005_252, -1.396_517_876_898_472);
        seams.push(at);
        for (i, j) in seams {
            for a in rails(round(0.0, i)) {
                for b in rails(slim(j)) {
                    for got in [split(&a, &b), split(&b, &a)] {
                        let want: &[f64] = if (i, j) == at {
                            &[-high]
                        } else {
                            &[high, -high]
                        };
                        assert_eq!(got.len(), want.len(), "{i} {j}: {got:?}");
                        for w in want {
                            // the run about a touch ends 0.52 from it on the side of the other touch
                            let near = got.iter().any(|q| (q.y - w).abs() < 0.51);
                            assert!(near, "{i} {j}: {got:?}, none at {w}");
                        }
                    }
                }
            }
        }
    }

    /// The low of a cubic by its ends: `(u - 0.3)^2`, whose other root is far away; one that falls or
    /// rises all along has none; and `u (u - 0.6)^2` up to 1, whose greatest inside is at 0.2.
    #[test]
    fn a_dip_between_two_samples_is_read_off_their_slopes() {
        assert_eq!(dip([0.09, 0.49], [-0.6, 1.4]), Some((0.0, 1.0)));
        assert_eq!(dip([1.0, 2.0], [1.0, 1.0]), None);
        assert_eq!(dip([2.0, 1.0], [-3.0, -0.5]), None);
        let (from, to) = dip([0.0, 0.16], [0.36, 0.96]).unwrap();
        assert!((from - 0.2).abs() < 1e-12 && to == 1.0, "{from} {to}");
        let (from, to) = dip([0.16, 0.0], [-0.96, -0.36]).unwrap();
        assert!(from == 0.0 && (to - 0.8).abs() < 1e-12, "{from} {to}");
    }

    /// The two rails of the test before, a little flatter, so that they part by 3.9e-5 between the two
    /// touches, less than the 4e-5 within which they touch: one run, and one split in it, whichever
    /// rail is asked first and wherever either starts. The run is half a sample of the circle long and
    /// several of a closer sampled ellipse.
    #[test]
    fn two_touches_within_the_reach_of_each_other_are_one_run() {
        use core::f64::consts::TAU;

        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let homing = Homing::read(&plane);
        for (big, long) in [(40.0_f64, 4.0_f64), (40.0, 20.0), (10.0, 9.0)] {
            let l = long * long;
            let c_of = |b: f64| ((big * big - l) * (l - b * b) / l).sqrt();
            // the short half axis that parts them by this much
            let (mut lo, mut hi) = (1e-3 * l / big, l / big);
            for _ in 0..80 {
                let b = 0.5 * (lo + hi);
                if big - c_of(b) - b > 3.9e-5 {
                    lo = b;
                } else {
                    hi = b;
                }
            }
            let f = Frame::new(p(c_of(lo), 0.0), Vec3::Z, Vec3::Y).unwrap();
            let [x, y] = [long, lo].map(Length::from_mm);
            let slim = Ellipse::new(f, x, y, Sense::Forward).unwrap();
            let f = Frame::new(p(0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let round = Circle::new(f, Length::from_mm(big), Sense::Forward).unwrap();
            for i in 0..7 {
                for j in 0..7 {
                    let (i, j) = (0.7 + f64::from(i) * 0.713, 0.3 + f64::from(j) * 0.391);
                    let a = rail(Curve::Circle(round), i, i + TAU);
                    let b = rail(Curve::Ellipse(slim), j, j + TAU);
                    for [a, b] in [[&a, &b], [&b, &a]] {
                        let (s, t) = (Sampled::of([0; 3], a), Sampled::of([1, 0, 0], b));
                        let (budget, stop) =
                            (&mut scx_num::budget::Budget::unlimited(), &Stop::new());
                        let mut pay = Pay { budget, stop };
                        let on = Some((&plane, &homing));
                        let reach = [2e-5, REACH];
                        let first = judge_all(&s, &t, on, (reach, 1e-5), &mut pay);
                        let first = first.unwrap().unwrap();
                        let first = first.unwrap_or_else(|| panic!("{big} {long}: {i} {j}"));
                        let more = further(&s, &t, &first, reach, &mut pay).unwrap();
                        assert!(more.is_empty(), "{big} {long}: {i} {j}: {first:?} {more:?}");
                        assert!(2.0 * first.gap <= REACH, "{big} {long}: {i} {j}: {first:?}");
                    }
                }
            }
        }
    }

    /// The searches past the first one pay for what they read before they read it: the grant they
    /// use is enough, one unit less is not, and a stop comes out as a stop.
    #[test]
    fn the_searches_for_a_touch_pay_first_and_stop() {
        use core::f64::consts::{PI, TAU};

        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let homing = Homing::read(&plane);
        // the seams of #4103 whose nearest samples lie away from the touch
        let f = Frame::new(p(-0.5, 0.0), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(f, Length::from_mm(3.5), Sense::Forward).unwrap();
        let foot = rail(Curve::Circle(c), 0.0, TAU);
        let f = Frame::new(p(0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(f, Length::from_mm(4.0), Sense::Forward).unwrap();
        let rim = rail(Curve::Circle(c), 0.5 * PI, 0.5 * PI + TAU);
        let (s, t) = (Sampled::of([0; 3], &rim), Sampled::of([1, 0, 0], &foot));
        let on = Some((&plane, &homing));
        assert!(matches!(judge(&s, &t, on, (REACH, REACH)), Ok(None)));
        let all =
            |budget: &mut scx_num::budget::Budget, stop: &Stop| -> Result<usize, TouchError> {
                let mut pay = Pay { budget, stop };
                let met = judge_all(&s, &t, on, ([REACH; 2], REACH), &mut pay)?;
                let met = met.unwrap().unwrap();
                Ok(1 + further(&s, &t, &met, [REACH; 2], &mut pay)?.len())
            };
        let mut free = scx_num::budget::Budget::unlimited();
        assert_eq!(all(&mut free, &Stop::new()).unwrap(), 1);
        let used = free.used();
        assert!(used > 0);
        assert_eq!(
            all(&mut scx_num::budget::Budget::new(used), &Stop::new()).unwrap(),
            1
        );
        for short in [0, 1, used / 2, used - 1] {
            let got = all(&mut scx_num::budget::Budget::new(short), &Stop::new());
            assert!(
                matches!(got, Err(TouchError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = all(&mut scx_num::budget::Budget::unlimited(), &stop);
        assert!(matches!(got, Err(TouchError::Stopped)), "{got:?}");
    }

    /// A turn from a start past zero may be a hair short of `TAU`, and a turned body's circle may
    /// lean off its flat by a rounding: still whole circles. A lean of more than the reach is not.
    #[test]
    fn whole_circles_cross_though_their_turns_and_axes_are_rounded() {
        use core::f64::consts::TAU;

        let circle = |x, r, lean| {
            let f = Frame::new(p(x, 0.0), Vec3::new(lean, 0.0, 1.0), Vec3::Y).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let from = (1..1000)
            .map(|k| f64::from(k) * 0.01)
            .find(|t| (t + TAU) - t < TAU)
            .expect("a start whose turn rounds down");
        let hole = rail(circle(9.4, 5.5, 0.0), 0.3, 0.3 + TAU);
        let plane = Plane::new(Frame::WORLD);
        let found = |lo: f64, hi: f64, lean: f64| {
            let disc = rail(circle(0.0, 14.5, lean), lo, hi);
            let (s, t) = (Sampled::of([0; 3], &disc), Sampled::of([1, 0, 0], &hole));
            whole_crossing(&s, &t, &plane, REACH).is_some()
        };
        assert!(found(from, from + TAU, 0.0));
        assert!(found(from, from + TAU, 1e-16));
        // a trim is no rounding, however far below the reach
        assert!(!found(from, from + TAU - 1e-6 * REACH, 0.0));
        assert!(!found(from, from + TAU - 0.5 * REACH / 14.5, 0.0));
        assert!(!found(from, from + TAU, 0.1));
    }

    /// An arc whose parameters start far out, where a unit in the last place is a quarter: 5.5 of a
    /// turn is no whole circle, and it holds neither crossing of the two circles.
    #[test]
    fn an_arc_far_out_in_its_parameter_is_no_whole_circle() {
        use core::f64::consts::TAU;

        let circle = |x: f64| {
            let f = Frame::new(p(x, 0.0), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
        };
        let far = f64::from(1 << 25) * f64::from(1 << 25);
        let arc = rail(circle(0.0), far, far + 5.5);
        let other = rail(circle(1.98), 0.0, TAU);
        let plane = Plane::new(Frame::WORLD);
        let (s, t) = (Sampled::of([0; 3], &arc), Sampled::of([1, 0, 0], &other));
        assert!(s.points.iter().all(|q| q.x < 0.98));
        assert!(whole_crossing(&s, &t, &plane, 1e-5).is_none());
        assert!(whole_crossing(&t, &s, &plane, 1e-5).is_none());
    }

    /// Two unit circles, each trimmed by `8e-6` round a crossing of its own: what is left has no
    /// crossing, though each leaves out less than the reach. Whole, they cross.
    #[test]
    fn rails_trimmed_at_their_crossings_are_no_whole_circles() {
        use core::f64::consts::{PI, TAU};

        let circle = |x: f64| {
            let f = Frame::new(p(x, 0.0), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
        };
        let from = scx_num::fmath::acos(0.99);
        let plane = Plane::new(Frame::WORLD);
        for (h, crosses) in [(4e-6, false), (0.0, true)] {
            let a = rail(circle(0.0), from + h, from + TAU - h);
            let b = rail(circle(1.98), PI + from + h, PI + from + TAU - h);
            let (s, t) = (Sampled::of([0; 3], &a), Sampled::of([1, 0, 0], &b));
            for (s, t) in [(&s, &t), (&t, &s)] {
                let found = whole_crossing(s, t, &plane, 1e-5);
                assert_eq!(found.is_some(), crosses, "{h}");
            }
        }
    }

    /// Row `PF7677`: a rail bulging `d` past a straight one crosses it at `y = +-sqrt(R^2 -
    /// (R - d)^2)`. The two crossings are found with either rail given as a net's, to the
    /// answer of the line and the circle, and a search stopped by its budget is no "no crossing".
    #[test]
    fn a_nets_rail_crosses_at_both_ends_of_a_lens() {
        const D: f64 = 3e-5;
        const VERTEX: f64 = 1e-6;
        let net = |r: &FaceRail| {
            let c = r.curve().nurbs_over(r.over()).unwrap();
            let d = c.domain();
            rail(Curve::Nurbs(c.into()), d.min(), d.max())
        };
        let round = arc(0.0, -0.9, 1.1);
        let wall = line(p(10.0 - D, -10.0), p(10.0 - D, 11.0));
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let y = (D * (20.0 - D)).sqrt();
        let stop = Stop::new();
        for (a, b) in [
            (wall.clone(), round.clone()),
            (wall.clone(), net(&round)),
            (net(&wall), net(&round)),
            (round.clone(), net(&wall)),
            (net(&round), net(&wall)),
        ] {
            let (s, t) = (Sampled::of([0; 3], &a), Sampled::of([1, 0, 0], &b));
            let met = judge(
                &s,
                &t,
                Some((&plane, &Homing::read(&plane))),
                (REACH, REACH),
            )
            .unwrap()
            .unwrap();
            let mut budget = scx_num::budget::Budget::unlimited();
            let pair = lens(
                &s,
                &t,
                &met,
                (&plane, &Homing::read(&plane)),
                VERTEX,
                &mut budget,
                &stop,
            )
            .unwrap()
            .expect("two crossings");
            let mut at = pair.map(|m| m.point);
            at.sort_by(|p, q| p.y.total_cmp(&q.y));
            for (got, want) in at.iter().zip([-y, y]) {
                // the offset across is known to its rounding, and the rails cross at y / R
                let near = 1e-14 / (y / 10.0);
                assert!(
                    (*got - p(10.0 - D, want)).length() < 4.0 * near,
                    "{got:?} {want}"
                );
            }
            if matches!(b.curve(), Curve::Nurbs(_)) {
                let out = lens(
                    &s,
                    &t,
                    &met,
                    (&plane, &Homing::read(&plane)),
                    VERTEX,
                    &mut scx_num::budget::Budget::new(1),
                    &stop,
                );
                assert!(matches!(out, Err(TouchError::Exhausted(_))), "{out:?}");
            }
        }
    }

    /// Two circles meet at `(0, 8)` and `(0, -8)`; their arcs leave the first together.
    #[test]
    fn rails_that_share_an_end_cross_where_they_meet_again_inside() {
        let up = scx_num::fmath::asin(0.8);
        let left = |past: f64| arc(-6.0, -up - past, up);
        let right = |past: f64| {
            let pi = core::f64::consts::PI;
            arc(6.0, pi - up, pi + up + past)
        };
        // on past the second by 0.5, by five reaches, and by less than the reach
        for past in [0.05, 5.0 * REACH / 10.0] {
            let at = both(&left(past), &right(past)).unwrap_err();
            assert!((at - p(0.0, -8.0)).length() < REACH, "{past}: {at:?}");
        }
        for past in [0.5 * REACH / 10.0, 0.0, -0.001, -0.05] {
            assert!(both(&left(past), &right(past)).is_ok(), "{past}");
        }
    }

    /// A rail at a slant that ends past another: the other's points beyond the place have no
    /// foot on it, so only its own end shows the crossing.
    #[test]
    fn a_rail_that_ends_past_another_crosses_it() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let to = |y: f64| line(p(0.1, 5.0), p(5.1 - y, y));
        for k in [1000.0, 20.0, 5.0, 1.5] {
            let at = both(&a, &to(-k * REACH)).unwrap_err();
            assert!((at - p(5.1, 0.0)).length() < 2.0 * REACH, "{k}: {at:?}");
        }
        // ending on it, or short of it by less than the reach, is a touch
        for k in [0.5, 0.0, -0.5] {
            assert!(both(&a, &to(k * REACH)).unwrap().is_some(), "{k}");
        }
        assert!(both(&a, &to(20.0 * REACH)).unwrap().is_none());
    }

    /// Row `PF2742`: a rail far shorter than the other's sample step, crossing it between two
    /// of its samples near its own far end. Its nearest sample to the long rail's is its near
    /// end, so the crossing is searched over all of it within half a step, not next to that
    /// end alone (20176's corner link beside a rail run on across its support's seam).
    #[test]
    fn a_short_rail_crossing_between_the_samples_of_a_long_one_is_found() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let x0 = 10.0 * 10.0 / 31.0;
        let b = line(p(x0 + 0.10, 0.002), p(x0 + 0.12, -0.001));
        let at = both(&a, &b).unwrap_err();
        let cross = p(x0 + 0.10 + 0.02 * 2.0 / 3.0, 0.0);
        assert!((at - cross).length() < 2.0 * REACH, "{at:?}");
    }

    /// The pin's third gap (row `PF575`): an arc of radius 10 and a straight rail `d` inside
    /// its crest overlap by less than the reach and cross twice, `2 sqrt(20 d)` apart. They
    /// meet at the middle of the run within the reach, between the crossings, where rails that
    /// touch or miss by as little meet too. A whole circle's seam at that place stays the
    /// meeting, at its end.
    #[test]
    fn rails_that_overlap_by_less_than_the_reach_meet_between_their_crossings() {
        let pi = core::f64::consts::PI;
        for d in [1e-5, 3e-5, 0.0, -1e-5, -3e-5] {
            // each with a sample at the touch, where the search brackets it
            let straight = |x: f64| line(p(x, -3.0), p(x, 3.2));
            for (case, a, b) in [
                ("crest", arc(0.0, -0.3, 0.32), straight(10.0 - d)),
                ("seam", arc(0.0, -pi, pi), straight(-10.0 + d)),
            ] {
                let met = both(&a, &b).unwrap().unwrap();
                let x: f64 = if case == "crest" { 10.0 } else { -10.0 };
                let want = p(x - x.signum() * 0.5 * d, 0.0);
                assert!((met.point - want).length() < 1e-9, "{case} {d}: {met:?}");
                let ends = [met.a.end, met.b.end];
                let seam = ends.iter().filter(|e| e.is_some()).count();
                assert_eq!(seam, usize::from(case == "seam"), "{case} {d}: {met:?}");
            }
        }
    }

    #[test]
    fn a_segment_misses_a_line_it_is_clear_of_or_runs_along() {
        let line = [p(0.0, 0.0), p(3.0, 4.0)];
        // parallel, 1 apart: clear of it, and running along it once the reach covers the gap
        let beside = [p(-0.8, 0.6), p(2.2, 4.6)];
        assert!(misses_line(line, beside, 0.999));
        assert!(misses_line(line, beside, 1.001));
        // at a slant, one end within the reach and the other not
        assert!(!misses_line(line, [p(-0.8, 0.6), p(0.0, 4.0)], 1.001));
        // crossing, and ending on the line
        assert!(!misses_line(line, [p(0.0, 4.0), p(3.0, 0.0)], 1e-6));
        assert!(!misses_line(line, [p(3.0, 4.0), p(9.0, 0.0)], 1e-6));
        // a line with no length says nothing
        assert!(!misses_line([p(0.0, 0.0); 2], beside, 1e-6));
    }

    /// Where `b`'s ends split `a`: each end's number and its parameter on `a`.
    fn splits(a: &FaceRail, b: &FaceRail) -> Vec<(usize, f64)> {
        let mut out = Vec::new();
        runs_along(([0; 3], a), ([1, 0, 0], b), REACH, &mut out);
        assert!(out.iter().all(|m| m.proved && m.along && m.a.end.is_none()));
        out.iter().map(|m| (m.b.end.unwrap(), m.a.t)).collect()
    }

    #[test]
    fn an_end_inside_a_rail_it_runs_along_splits_it() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let ends = |x: f64, y: f64| splits(&a, &line(p(x, 0.0), p(y, 0.0)));
        assert_eq!(ends(4.0, 10.0), vec![(0, 0.4)]);
        assert_eq!(ends(4.0, 8.0), vec![(0, 0.4), (1, 0.8)]);
        // running on past `a`'s end, where `a`'s own end splits `b`
        assert_eq!(ends(4.0, 12.0), vec![(0, 0.4)]);
        assert_eq!(
            splits(&line(p(4.0, 0.0), p(12.0, 0.0)), &a),
            vec![(1, 0.75)]
        );
        // an end within the reach of `a`'s is that end, past it or short of it
        for k in [-0.9, 0.0, 0.9] {
            assert!(ends(k * REACH, 10.0).is_empty(), "{k}");
        }
        assert_eq!(ends(1.1 * REACH, 10.0).len(), 1);
        assert!(ends(-1.1 * REACH, 10.0).is_empty());
        // running on from `a`, clear of it, or beside it
        assert!(ends(10.0, 15.0).is_empty() && ends(11.0, 15.0).is_empty());
        let beside = |d: f64| splits(&a, &line(p(4.0, d), p(10.0, d)));
        assert_eq!(
            (beside(0.9 * REACH).len(), beside(1.1 * REACH).len()),
            (1, 0)
        );
    }

    #[test]
    fn an_end_inside_an_arc_it_runs_along_splits_it() {
        let a = arc(0.0, 0.5, 2.0);
        let ends = |x: f64, y: f64| splits(&a, &arc(0.0, x, y));
        let near = |got: Vec<(usize, f64)>, want: &[(usize, f64)]| {
            assert_eq!(got.len(), want.len(), "{got:?}");
            for (g, w) in got.iter().zip(want) {
                assert!(g.0 == w.0 && (g.1 - w.1).abs() < 1e-12, "{got:?}");
            }
        };
        near(ends(1.0, 2.0), &[(0, 1.0)]);
        near(ends(1.0, 1.5), &[(0, 1.0), (1, 1.5)]);
        // named a turn away
        let tau = core::f64::consts::TAU;
        near(ends(1.0 + tau, 2.0 + tau), &[(0, 1.0)]);
        // the reach as an angle
        let reach = REACH / 10.0;
        for k in [-0.9, 0.0, 0.9] {
            near(ends(0.5 + k * reach, 2.0), &[]);
        }
        near(ends(0.5 + 1.1 * reach, 2.0), &[(0, 0.5 + 1.1 * reach)]);
        near(ends(0.5 - 1.1 * reach, 2.0), &[]);
        // a whole circle takes both ends of an arc, and two whole circles are a ring's
        near(splits(&arc(0.0, 0.0, tau), &a), &[(0, 0.5), (1, 2.0)]);
        near(splits(&arc(0.0, 0.0, tau), &arc(0.0, 1.0, 1.0 + tau)), &[]);
    }

    /// Whether `a` and `b` are proved to touch at `at` only, the same in either order.
    fn alone(a: &FaceRail, b: &FaceRail, at: Point3) -> bool {
        let proved = |mut r: FaceRail| {
            r.bound = Some(0.0);
            r
        };
        let (a, b) = (proved(a.clone()), proved(b.clone()));
        let (s, t) = (Sampled::of([0; 3], &a), Sampled::of([1, 0, 0], &b));
        let one = only_touch(&s, &t, at, REACH, &Stop::new()).unwrap();
        let two = only_touch(&t, &s, at, REACH, &Stop::new()).unwrap();
        assert_eq!(one, two);
        one
    }

    /// The whole of both rails outside the touch is looked at, not only the stretch by it.
    #[test]
    fn a_second_touch_elsewhere_is_not_proved_away() {
        let frame = Frame::WORLD;
        let tau = core::f64::consts::TAU;
        // an ellipse round the circle of radius 10, touching it at (0, 10) and (0, -10)
        let round = |lo: f64, hi: f64| {
            let e = Ellipse::new(
                frame,
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Sense::Forward,
            );
            rail(Curve::Ellipse(e.unwrap()), lo, hi)
        };
        let (up, down) = (p(0.0, 10.0), p(0.0, -10.0));
        let inner = arc(0.0, -0.1, tau - 0.2);
        let outer = round(-0.1, tau - 0.2);
        // the search finds one of the two
        let met = both(&inner, &outer).unwrap().unwrap().point;
        assert!((met - up).length().min((met - down).length()) < REACH);
        for at in [up, down] {
            assert!(!alone(&inner, &outer, at), "{at:?}");
        }
        // with either stretch gone from one rail, the other touch is the only one
        let pi = core::f64::consts::PI;
        assert!(alone(&inner, &round(-0.1, pi + 0.1), up));
        assert!(alone(&inner, &round(pi - 0.1, tau - 0.2), down));
        assert!(!alone(&inner, &round(-0.1, pi + 0.1), down));
    }

    /// Row `PF785`: an arc of the circle of radius 10 and an arc of the ellipse round it share
    /// their end at `(0, -10)`, where they touch, and touch again at `(0, 10)`. The touch
    /// inside is found and splits both; rails that only draw apart past a shared end meet
    /// nowhere inside.
    #[test]
    fn a_touch_inside_rails_that_share_an_end_is_found() {
        let half = core::f64::consts::FRAC_PI_2;
        let round = |lo: f64, hi: f64| {
            let e = Ellipse::new(
                Frame::WORLD,
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Sense::Forward,
            );
            rail(Curve::Ellipse(e.unwrap()), lo, hi)
        };
        for past in [0.5, 1.0, 2.0] {
            let inner = arc(0.0, -half, half + past);
            let outer = round(-half, half + past);
            let met = both(&inner, &outer).unwrap().unwrap();
            assert!(
                (met.point - p(0.0, 10.0)).length() < REACH,
                "{past}: {met:?}"
            );
            assert!(
                met.a.end.is_none() && met.b.end.is_none(),
                "{past}: {met:?}"
            );
            // past the shared end the samples come near again only at the touch
            let short = round(-half, half - 0.5);
            assert!(
                both(&arc(0.0, -half, half - 0.5), &short)
                    .unwrap()
                    .is_none()
            );
        }
        // a line from the circle's point (10, 0) out along its radius, and the arc from there:
        // they share the end and draw apart
        let spoke = line(p(10.0, 0.0), p(20.0, 0.0));
        assert!(both(&arc(0.0, 0.0, 2.0), &spoke).unwrap().is_none());
    }

    /// Two rails that dip through each other: one vertex while both crossings are in its reach.
    #[test]
    fn crossings_just_outside_the_vertex_are_not_proved_away() {
        let circle = arc(0.0, 0.3, 2.8);
        // the line that crosses the circle at x = -half and half
        let at = |half: f64| {
            let y = 10.0 - half * half / 20.0;
            line(p(-9.0, y), p(9.0, y))
        };
        let top = p(0.0, 10.0);
        assert!(alone(&circle, &at(0.0), top));
        assert!(alone(&circle, &at(0.9 * REACH), top));
        for k in [1.1, 2.0, 10.0, 1000.0] {
            assert!(!alone(&circle, &at(k * REACH), top), "{k}");
        }
    }

    /// The bound is a distance between the whole circles: just inside the reach passes, just
    /// outside does not, however they are apart (each `other` lies `k` reaches from `base` at
    /// its farthest).
    #[test]
    fn two_circles_are_one_only_within_the_reach() {
        let on = |o: Point3, z: Vec3, r: f64| {
            let f = Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let (o, z) = (p(30.0, -40.0), Vec3::new(0.0, 0.0, 1.0));
        let base = on(o, z, 10.0);
        // the reach as a tilt: a turn by `theta` about a diameter moves the rim `2 r sin(theta / 2)`
        let tilt = |k: f64| 2.0 * scx_num::fmath::asin(k * REACH / 20.0);
        for (k, one) in [(0.0, true), (0.999, true), (1.001, false), (2.0, false)] {
            let d = k * REACH;
            let others = [
                on(o + Vec3::new(d, 0.0, 0.0), z, 10.0),
                on(o + z * d, z, 10.0),
                on(o, z, 10.0 + d),
                on(o + z * (0.6 * d), z, 10.0 - 0.8 * d),
                on(o, Vec3::new(0.0, scx_num::fmath::tan(tilt(k)), 1.0), 10.0),
                // its axis the other way
                on(o + z * d, z * -1.0, 10.0),
            ];
            for (i, c) in others.iter().enumerate() {
                assert_eq!(one_circle(&base, c, REACH), one, "{k} {i}");
                assert_eq!(one_circle(c, &base, REACH), one, "{k} {i}");
            }
        }
        let l = Curve::Line(Line::new(o, z).unwrap());
        assert!(!one_circle(&base, &l, REACH));
    }

    /// The edge from (0, 0) to (100, 0), its run alone, both ends free.
    fn edge_run(edge: &Curve) -> [RunEdge<'_>; 1] {
        [RunEdge {
            curve: edge,
            over: Extent1d::new(0.0, 1.0).unwrap(),
            ends: [p(0.0, 0.0), p(100.0, 0.0)],
            free: [true, true],
        }]
    }

    /// The pin's `band_reach_bound_includes_outward_rounding_and_tightens_straight_rail`,
    /// a band 2 wide beside a 100 long straight edge is bounded by 2, outward: no less, and
    /// not by the edge's length.
    #[test]
    fn the_band_width_bound_holds_the_width() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let wide = band_width_bound(&band, &edge_run(&edge)).unwrap();
        assert!(wide >= 2.0, "{wide}");
        // a straight edge is read whole: the bound is the width itself, to rounding
        assert!(wide < 2.0 + 1e-12, "{wide}");
    }

    /// Reuse a band's proof against far and near rails, in both orders.
    /// Two sloping rails can have overlapping boxes but disjoint pieces.
    #[test]
    fn reusing_a_bands_bounds_keeps_each_rail_test_separate() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 100.0, 0.0)).unwrap());
        let mut run = edge_run(&edge);
        run[0].ends[1] = p(100.0, 100.0);
        let band = line(p(0.0, 2.0), p(100.0, 102.0));
        let rails = [150.0, 1.0, 30.0, 2.0].map(|y| line(p(0.0, y), p(100.0, 100.0 + y)));
        let wide = band_width_bound(&band, &run).unwrap();
        let apart = 1e-5;
        let margin = 1e-4;
        let clear = |rail: &FaceRail| {
            let pieces = super::piece_boxes(rail.curve(), rail.over()).unwrap();
            let far = |curve, over, gap| {
                let other = super::piece_boxes(curve, over).unwrap();
                pieces
                    .iter()
                    .all(|x| other.iter().all(|y| x.min_distance(y) > gap))
            };
            far(
                band.curve(),
                band.over(),
                core::f64::consts::SQRT_2 * wide + margin,
            ) && run.iter().all(|e| far(e.curve, e.over, apart + margin))
        };
        let expected = rails.each_ref().map(clear);
        assert_eq!(expected, [true, false, true, false]);
        let a: [super::BandBounds; 4] = Default::default();
        let b = super::BandBounds::default();
        for i in (0..rails.len()).chain((0..rails.len()).rev()) {
            assert_eq!(
                super::band_clear((&a[i], &rails[i]), (&b, &band), &run, apart, margin),
                expected[i]
            );
        }
    }

    /// The closed form of the band test on a straight band (row `PF2286`), the band between
    /// the rail at y = 2 and its edge at y = 0: a rail wholly at or past the band's rail (y = 3,
    /// a rail leaning out from y = 2, an arc above it) is proved clear and the samples agree;
    /// one that dips into the band by more than `tol` anywhere (y = 1, a slanted rail ending
    /// at y = 1.5, an arc about `(50, 11.98)` dipping 0.02 between samples) is not, nor a band
    /// whose rail is not a line. A rail on the band's rail within `tol` is clear.
    #[test]
    fn a_straight_band_is_read_in_closed_form() {
        use core::f64::consts::PI;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let tol = 1e-6;
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let samples = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, tol, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let arc_about = |cy: f64| {
            let frame = Frame::new(
                p(50.0, cy),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let c =
                Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
            rail(c, 1.5 * PI - 1.1, 1.5 * PI + 2.1)
        };
        for clear in [
            line(p(20.0, 3.0), p(80.0, 3.0)),
            line(p(20.0, 2.0), p(80.0, 9.0)),
            line(p(20.0, 2.0 - 0.5 * tol), p(80.0, 2.0)),
            arc_about(12.5),
        ] {
            assert!(straight_band_clear(&clear, &band, &run, own, tol));
            assert!(samples(&clear).is_empty());
        }
        for dips in [
            line(p(20.0, 1.0), p(80.0, 1.0)),
            line(p(20.0, 3.0), p(80.0, 1.5)),
            arc_about(11.98),
        ] {
            assert!(!straight_band_clear(&dips, &band, &run, own, tol));
        }
        let curved = arc(50.0, 0.25 * PI, 0.75 * PI);
        assert!(!straight_band_clear(
            &line(p(20.0, 30.0), p(80.0, 30.0)),
            &curved,
            &run,
            own,
            tol
        ));
    }

    /// The band's strip of stations (the band between the rail at y = 2 over x in
    /// `[0, 100]` and its edge at y = 0): a rail that crosses the band's line past the end of
    /// its stations, on the run's side (square to the edge at x = 101 from y = -5 to 9, a
    /// slant from (100.5, -3) to (130, 1.5), an arc about (112, 2) reaching x = 102) is clear,
    /// and the samples agree; one that enters the strip near its end (square at x = 99.5 from
    /// y = 1, a slant from (101, 1) to (98, 1.5)) is not. Only the strip clears the first
    /// three: each reads past the band's rail toward the run, where the run's side alone
    /// proves nothing.
    #[test]
    fn a_rail_past_a_straight_bands_stations_is_clear() {
        use core::f64::consts::PI;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let tol = 1e-6;
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let samples = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, tol, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let frame = Frame::new(
            p(112.0, 2.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let round =
            Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
        for clear in [
            line(p(101.0, -5.0), p(101.0, 9.0)),
            line(p(100.5, -3.0), p(130.0, 1.5)),
            rail(round, 0.5 * PI, 1.5 * PI),
        ] {
            assert!(straight_band_clear(&clear, &band, &run, own, tol));
            assert!(samples(&clear).is_empty());
        }
        for dips in [
            line(p(99.5, 1.0), p(99.5, 9.0)),
            line(p(101.0, 1.0), p(98.0, 1.5)),
        ] {
            assert!(!straight_band_clear(&dips, &band, &run, own, tol));
        }
    }

    /// The reach of a round band (a tube's top, rim edge the circle of radius 10, the band's
    /// rail of radius 8): a rail that stands the band's width off the rim (the inner rim's
    /// rail at 7.5, a chord at y = 7.5 from x = -1 to 1, in the tube's hole) is clear and the
    /// samples agree; one that enters the band (a circle of radius 8.5, a chord at y = 8.2)
    /// is not. Only the reach clears them: the band's rail is no line.
    #[test]
    fn a_rail_off_a_round_bands_reach_is_clear() {
        use core::f64::consts::TAU;
        let circle = |r: f64| {
            let frame = Frame::new(
                p(0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let rim = circle(10.0);
        let run = [RunEdge {
            curve: &rim,
            over: Extent1d::new(0.0, TAU).unwrap(),
            ends: [p(10.0, 0.0), p(10.0, 0.0)],
            free: [false, false],
        }];
        let band = rail(circle(8.0), 0.0, TAU);
        let tol = 1e-6;
        let samples = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, None, tol, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        for clear in [rail(circle(7.5), 0.0, TAU), line(p(-1.0, 7.5), p(1.0, 7.5))] {
            assert!(!straight_band_clear(&clear, &band, &run, None, tol));
            assert!(reach_band_clear(&clear, &band, &run, None, tol));
            assert!(samples(&clear).is_empty());
        }
        for dips in [rail(circle(8.5), 0.0, TAU), line(p(-3.0, 8.2), p(3.0, 8.2))] {
            assert!(!reach_band_clear(&dips, &band, &run, None, tol));
        }
    }

    /// A band, its run, its own edge's ends, and the box `[x0, x1] x [y0, y1]` the rails
    /// are drawn in.
    type Probe<'a> = (FaceRail, &'a [RunEdge<'a>], Option<[Point3; 2]>, [f64; 4]);

    /// The two closed forms against the band test read densely (landing PR #15): rails of
    /// lines and arcs drawn at random about three bands (the band beside a straight edge at
    /// y = 2, a slanted one from y = 2 to y = 6, and a tube's top, rim of radius 10 and band
    /// rail of radius 8), in the band's plane and off it. Wherever either form proves a rail
    /// clear, the rail cut in 64 pieces, each read at the band test's own samples, has no
    /// point inside. The forms must also prove some rails and leave others, so the check is
    /// not empty either way.
    #[test]
    fn the_band_closed_forms_clear_no_rail_the_dense_samples_find_inside() {
        use core::f64::consts::{PI, TAU};
        let tol = 1e-6;
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut rnd = move |lo: f64, hi: f64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let unit = f64::from(u32::try_from(seed >> 40).unwrap()) / f64::from(1_u32 << 24);
            lo + (hi - lo) * unit
        };
        let circle = |o: Point3, axis: Vec3, x: Vec3, r: f64| {
            let frame = Frame::new(o, axis, x).unwrap();
            Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x_axis = Vec3::new(1.0, 0.0, 0.0);
        // each piece of `r` (a curve over `[lo, hi]`) read at the samples
        let inside_anywhere =
            |c: &Curve, lo: f64, hi: f64, band: &FaceRail, run: &[RunEdge<'_>], own| {
                (0..64).any(|k| {
                    let at = |i: u32| lo + (hi - lo) * f64::from(i) / 64.0;
                    let piece = rail(c.clone(), at(k), at(k + 1));
                    let mut budget = scx_num::budget::Budget::unlimited();
                    !rail_in_band(&piece, band, run, own, tol, &mut budget, &Stop::new())
                        .ok()
                        .unwrap()
                        .is_empty()
                })
            };
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let straight = edge_run(&edge);
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let rim = circle(p(0.0, 0.0), z, x_axis, 10.0);
        let tube = [RunEdge {
            curve: &rim,
            over: Extent1d::new(0.0, TAU).unwrap(),
            ends: [p(10.0, 0.0), p(10.0, 0.0)],
            free: [false, false],
        }];
        let bands: [Probe<'_>; 3] = [
            (
                line(p(0.0, 2.0), p(100.0, 2.0)),
                &straight,
                own,
                [-20.0, 120.0, -8.0, 12.0],
            ),
            (
                line(p(0.0, 2.0), p(100.0, 6.0)),
                &straight,
                own,
                [-20.0, 120.0, -8.0, 14.0],
            ),
            (
                rail(circle(p(0.0, 0.0), z, x_axis, 8.0), 0.0, TAU),
                &tube,
                None,
                [-14.0, 14.0, -14.0, 14.0],
            ),
        ];
        let mut tally = [[0_u32; 2]; 2];
        for (band, run, own, [x0, x1, y0, y1]) in &bands {
            for k in 0..120 {
                let off = if k % 3 == 0 { rnd(-2.0, 2.0) } else { 0.0 };
                let (c, lo, hi) = if k % 2 == 0 {
                    let a = Point3::new(rnd(*x0, *x1), rnd(*y0, *y1), off);
                    let b = Point3::new(rnd(*x0, *x1), rnd(*y0, *y1), off + rnd(-1.0, 1.0));
                    (Curve::Line(Line::new(a, b - a).unwrap()), 0.0, 1.0)
                } else {
                    let o = Point3::new(rnd(*x0, *x1), rnd(*y0, *y1), off);
                    let (axis, x) = if k % 5 == 0 {
                        (Vec3::new(0.0, 1.0, 0.0), x_axis)
                    } else {
                        (z, x_axis)
                    };
                    let from = rnd(0.0, TAU);
                    (
                        circle(o, axis, x, rnd(0.5, 20.0)),
                        from,
                        from + rnd(0.1, PI),
                    )
                };
                let r = rail(c.clone(), lo, hi);
                for (form, cleared) in [
                    straight_band_clear(&r, band, run, *own, tol),
                    reach_band_clear(&r, band, run, *own, tol),
                ]
                .into_iter()
                .enumerate()
                {
                    tally[form][usize::from(cleared)] += 1;
                    if cleared {
                        assert!(
                            !inside_anywhere(&c, lo, hi, band, run, *own),
                            "form {form} cleared a rail found inside: {c:?} over [{lo}, {hi}]"
                        );
                    }
                }
            }
        }
        for (form, [left, cleared]) in tally.into_iter().enumerate() {
            assert!(
                left >= 20 && cleared >= 20,
                "form {form}: {left} left, {cleared} cleared"
            );
        }
    }

    /// The band between the rail at y = 2 and its edge at y = 0: a rail at y = 1 beside the
    /// edge is inside at every sample; one at y = 3, outside the band, and one past the
    /// edge's end, beside the band (the pin's #18563), at none.
    #[test]
    fn a_rail_inside_the_band_is_found_at_its_samples() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let read = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
            rail_in_band(a, &band, &run, own, 1e-6, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let inside = read(&line(p(20.0, 1.0), p(80.0, 1.0)));
        assert_eq!(inside.len(), 15);
        assert!(inside.iter().all(|x| (x.width - 2.0).abs() < 1e-12));
        assert!(inside.iter().all(|x| x.past_end.is_none()));
        assert!(read(&line(p(20.0, 3.0), p(80.0, 3.0))).is_empty());
        assert!(read(&line(p(110.0, 1.0), p(150.0, 1.0))).is_empty());
    }

    /// The pin's crossing pieces (#18178, rows PF1970, PF2278): an arc of radius 10 about
    /// `(50, 11.98)` dips 0.02 into the band between the rail at y = 2 and its edge at y = 0,
    /// over a stretch shorter than the samples' spacing, so the fifteen samples (which
    /// straddle the dip, 0.1 either side of its middle) miss it. The band test cuts the arc
    /// where it meets the band's rail (its crossings, `acos 0.998` either side of its lowest
    /// point, found by the curves' own meeting search), so the middle of the piece between
    /// them is inside, 0.02 past the rail. An arc about `(50, 12)` touching the rail at its
    /// lowest point, cut there, is inside nowhere: each piece's middle lies outside the band,
    /// so a tangent touch is on the band's edge, not across it. An arc about `(50, 12.02)`,
    /// clear of the rail, has no cuts and is inside nowhere.
    #[test]
    fn a_dip_between_the_samples_is_found_at_the_middle_of_its_piece() {
        use core::f64::consts::PI;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let arc_about = |cy: f64| {
            let frame = Frame::new(
                p(50.0, cy),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let c =
                Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
            // sixteenths 0.2 apart, the lowest point (3 pi / 2) halfway between two
            rail(c, 1.5 * PI - 1.1, 1.5 * PI + 2.1)
        };
        let read = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, 1e-6, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let inside = read(&arc_about(11.98));
        let [x] = &inside[..] else {
            panic!("{}", inside.len());
        };
        assert!((x.point - p(50.0, 1.98)).length() < 1e-9, "{:?}", x.point);
        assert!((x.width - 2.0).abs() < 1e-12, "{}", x.width);
        assert!(read(&arc_about(12.0)).is_empty());
        assert!(read(&arc_about(12.02)).is_empty());
    }

    /// Row PF7080: an overlap is told from another of the same two rails by the meetings it runs
    /// from. The arc of radius 451 through `(-10, 2)`, past the end of the band's edge at
    /// `x = 0`, and `(50, 2)`, beside it, dips 1 into the band between them. Over the whole arc
    /// the overlap runs from both, so it is not of meetings past the edge's end alone. Cut off
    /// at its lowest point, `x = 20`, it runs from the first alone, though samples of it lie
    /// beside the edge as well as past its end; cut off there on the other side, from the second.
    #[test]
    fn an_overlap_is_known_by_the_meetings_it_runs_from() {
        use core::f64::consts::PI;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(-20.0, 2.0), p(120.0, 2.0));
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        // half the chord 30, the rise 1: the radius (30^2 + 1) / 2
        let r = 450.5;
        let frame = Frame::new(
            p(20.0, 1.0 + r),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let circle = Circle::new(frame.unwrap(), Length::from_mm(r), Sense::Forward).unwrap();
        let (low, half) = (1.5 * PI, scx_num::fmath::asin(30.0 / r));
        let past = |q: Point3| q.x < 0.0;
        let read = |lo: f64, hi: f64| {
            let mut budget = scx_num::budget::Budget::unlimited();
            let a = rail(Curve::Circle(circle), lo, hi);
            rail_in_band(&a, &band, &run, own, 1e-6, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let whole = read(low - 1.2 * half, low + 1.2 * half);
        assert!(whole.len() > 8, "{}", whole.len());
        assert!(whole.iter().all(|x| !x.runs_from(past)));
        let first = read(low - 1.2 * half, low);
        assert!(first.iter().any(|x| x.past_end.is_none()));
        assert!(first.iter().any(|x| x.past_end.is_some()));
        assert!(first.iter().all(|x| x.runs_from(past)));
        let second = read(low, low + 1.2 * half);
        assert!(!second.is_empty());
        assert!(second.iter().all(|x| !x.runs_from(past)));
    }

    /// Row PF2278 (the pin cuts at every `curve_crossings` point, #18178): a rail that
    /// touches the band's rail once and, further on, dips into the band over a notch shorter
    /// than any sample spacing. The rail is a polyline from `(10, 4)` down to the touch at
    /// `(30, 2)`, then up the slope `y = 2 + 0.002 (x - 30)` with a notch to `(55, 1.98)`, 0.02
    /// past the band's rail at y = 2 over 0.2 either side. The meetings' search
    /// ([`judge`]) steps over both: its nearest samples lie on the slope, away from the
    /// touch, and no point there comes within the reach, so the pair is left open (it owes
    /// `RailMeetings`), neither met nor crossing, and row PF1970's cuts (at the meetings'
    /// one meeting) are none: the samples alone miss the notch and the blend built. Cut at
    /// every place the rails meet within `tol`, as the pin cuts, the piece between the
    /// notch's two crossings has its middle at the notch's tip, inside the band by 0.02, and
    /// the blend is refused there, as the pin refuses it.
    #[test]
    fn a_dip_the_meetings_step_over_is_found_between_its_crossings() {
        use std::sync::Arc;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let slope = |x: f64| [x, 2.0 + 0.002 * (x - 30.0), 0.0];
        let points = vec![
            [10.0, 4.0, 0.0],
            [30.0, 2.0, 0.0],
            slope(54.9),
            [55.0, 1.98, 0.0],
            slope(55.1),
            slope(90.0),
        ];
        // the notch over [0.53, 0.535]: clear of every sample of both searches (sixteenths,
        // and the meetings' 32 points, k / 31)
        let knots =
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.26, 0.53, 0.5325, 0.535, 1.0, 1.0])
                .unwrap();
        let notched = rail(
            Curve::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
            )),
            0.0,
            1.0,
        );
        // the meetings' search refines its nearest samples, on the slope, finds nothing
        // within the reach there and judges nothing across: the pair is left open
        assert!(matches!(both(&notched, &band), Ok(None)));
        let mut budget = scx_num::budget::Budget::unlimited();
        let inside = rail_in_band(&notched, &band, &run, own, 1e-6, &mut budget, &Stop::new())
            .ok()
            .unwrap();
        let [x] = &inside[..] else {
            panic!("{}", inside.len());
        };
        // the crossings lie a little unevenly about the tip (the slope), so the middle is
        // beside it, still 0.0199 past the rail
        assert!((x.point - p(55.0, 1.98)).length() < 1e-3, "{:?}", x.point);
        assert!(x.point.y < 2.0 - 0.0199, "{:?}", x.point);
        assert!((x.width - 2.0).abs() < 1e-12, "{}", x.width);
    }

    /// The pin's past-end band (#18563, `inside_band_past_run_end`): where the band's rail
    /// runs on past its edge's end (kept to x = 120 beside an edge ending at x = 100), a rail
    /// at y = 1 beside that run-on is inside it at every sample, past the edge's end, the
    /// band's section at the end 2 wide; one at y = 3, outside, at none, nor one past the
    /// rail's kept end. Past an end of the run that is not an end of the band's own edge (a
    /// chain's), the sample is beside the band.
    #[test]
    fn a_rail_inside_the_bands_run_on_past_its_edges_end_is_found() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(120.0, 2.0));
        let read = |a: &FaceRail, own: Option<[Point3; 2]>| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, 1e-6, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let inside = read(&line(p(105.0, 1.0), p(115.0, 1.0)), own);
        assert_eq!(inside.len(), 15);
        for x in &inside {
            assert!((x.width - 2.0).abs() < 1e-12, "{}", x.width);
            assert_eq!(x.past_end, Some(p(100.0, 0.0)));
        }
        assert!(read(&line(p(105.0, 3.0), p(115.0, 3.0)), own).is_empty());
        assert!(read(&line(p(125.0, 1.0), p(150.0, 1.0)), own).is_empty());
        // the run's end at x = 100 is not the band's own edge's
        assert!(read(&line(p(105.0, 1.0), p(115.0, 1.0)), None).is_empty());
    }

    /// The pin's corner wedge (#21749, `inside_corner_wedge`): past a corner at the origin,
    /// the other edge's rail at x = 2 (its edge on x = 0) keeps what lies beyond it, so a
    /// sample on the corner's side of that rail (x below 2) is in the wedge and one beyond it
    /// is not; no rail on the face, or one on the corner itself, judges the end as free.
    #[test]
    fn the_corner_wedge_holds_the_samples_on_the_edges_side_of_the_other_rail() {
        let other = line(p(2.0, -50.0), p(2.0, 50.0));
        let corner = line(p(0.0, -50.0), p(0.0, 50.0));
        let wedge = |rails: &[&FaceRail], q: Point3| {
            let mut budget = scx_num::budget::Budget::unlimited();
            in_corner_wedge(rails, p(0.0, 0.0), q, 1e-6, 1e-5, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        assert!(wedge(&[&other], p(1.0, 3.0)));
        assert!(wedge(&[&other], p(-1.0, 3.0)));
        assert!(!wedge(&[&other], p(3.0, 3.0)));
        assert!(wedge(&[], p(3.0, 3.0)));
        assert!(wedge(&[&corner], p(3.0, 3.0)));
    }
}
