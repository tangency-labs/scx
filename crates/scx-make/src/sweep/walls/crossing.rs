// Written for solidcorex. Apache-2.0.
//! A plain sweep that runs into itself where its path comes back (issue 638).
//!
//! The walls carry the profile piece by piece and hold two neighbouring pieces apart at their
//! joint. Nothing there looks at two pieces that are not neighbours: a path of lines that comes
//! back and crosses its own first leg gives one closed body whose legs run through each other,
//! its volume counting the crossing twice. This module finds such a pair and names its two
//! pieces and the place ([`Refusal::PiecesMeet`]). The sweep is then cut at every corner and its
//! runs united (`cornered::parted`), what two of them share one volume of the body; the refusal
//! stands where that cannot be done. The finding is a result of its own ([`Met`]), never an
//! error: an error of either way of building is given back as it is.
//!
//! - **Which pieces are asked** ([`Back::near`]). Each piece is held in a convex hull: the
//!   profile placed at its two ends (on the mitre planes, or square to the path), and for an
//!   arc, cut so that no part turns more than a quarter turn, also where the tangents at the
//!   part's two ends meet. Two pieces whose boxes are apart, or whose hulls are apart along one
//!   of a few directions ([`Stretch::apart`]), do not meet; an arc's parts are halved until they
//!   are shown apart or [`HALVINGS`] is reached. Two that touch, or are apart by no more than
//!   the resolution, are asked: flat walls that lie on each other are one block, united. Most
//!   paths end here, having paid for a box per piece.
//! - **What decides** ([`Back::crossed`]). The walls of the pieces left are asked by the body
//!   check's own test ([`scx_check::faces_cross_pairs`]) whether they cross. This picks the
//!   sweep's route, from its geometry: the walls in one piece, or the runs between corners
//!   united. A proved crossing takes the second. So does a pair of walls the test leaves
//!   undecided, or runs out of [`PAIR_WORK`] on: the union is right whether they cross, touch or
//!   keep clear, and where it cannot be made the two are refused as undecided
//!   ([`Refusal::PiecesUndecided`]), with no place. How thin an overlap is decides nothing here:
//!   two flat walls that lie on each other share no volume, and only the union takes them away.
//! - **What it may spend.** One budget of the caller's covers every question of one sweep, over
//!   all its runs and both ways of building it: a unit for each stretch looked up, pair of
//!   stretches, hull test and pair of walls, and the crossing test's own work. Spent, the sweep
//!   ends with [`Unsupported::CrossingWork`]; the caller's stop is polled as often. No list
//!   grows with the pairs: a stretch's neighbours are looked up one stretch at a time, and the
//!   walls are asked [`ASKED_AT_ONCE`] pairs at a time.
//!
//! **A leaning chain an arc carries back** ([`turned_back`], issue 3921). A sheet's pieces are not
//! asked, but for one case. An arc that carries a leaning chain back across its plane, in part or
//! whole, sweeps walls that keep clear of each other (`walls::unfolded`), and still can run into
//! the walls of the piece before or after it. Those pieces ([`super::carried_back_at`]) are asked
//! against the two beside them, with what stands at a corner between. A proved crossing is refused
//! ([`Refusal::TurnsBack`]). One not decided is built, as it was before anything was asked, and the
//! sheet owes it ([`Owed::CrossingUndecided`](scx_num::cert::Owed::CrossingUndecided)). Pieces farther
//! off stay unasked.
//!
//! It reads the finished walls, so it holds for each way a run's walls are made: a corner's
//! mitre, a vertex turned in place on an axis, a run cut back to its mitre planes (`cornered`).
//!
//! **Round legs that touch** ([`Back::touching`]). Where two corners stand closer than their
//! mitres, `cornered` unites the runs. Two bars round a whole circle that touch there along a
//! line make a solid (two unit bars 2 apart: 42 pi), its touch an edge of four fins, but the
//! Boolean's union of such runs fails (`Defect(Piece)`), wherever the circle's seam lies; the
//! same circle given as arcs that end on the touch builds. The whole circle is refused before
//! the union, by the pieces and the place, until the Boolean is mended; any other section is
//! left to it.

use core::ops::ControlFlow;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_algo::geom::line::{line_line_closest_point, segment_point_distance};
use scx_brep::op::Cx;
use scx_brep::{Brep, Face};
use scx_check::{CheckError, Finding};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent3d::Extent3d;
use scx_surface::Surface;

use super::super::SweepFaces;
use super::{
    Defect, FaceId, Frame, G1_TANGENTS, Made, MakeError, PI, Path, Piece, Place, Point2, Point3,
    Refusal, Region, Rotation, Segment, Station, UnitVec3, Unsupported, Vec2, Vec3, Wall, bisector,
    extent_along, farthest, fmath, joint_stations,
};

/// Two pieces of a path, not next to each other, that the walls in one piece do not hold apart:
/// their runs are to be united, or the two refused ([`Met::refusal`]).
#[derive(Debug, Clone, Copy)]
pub(in crate::sweep) struct Met {
    /// The two pieces.
    pieces: (usize, usize),
    /// A point where their walls, or a wall and the path's own end face, are proved to cross; none
    /// where that is not decided.
    at: Option<Point3>,
}

impl Met {
    /// Whether the two are proved to cross.
    pub(in crate::sweep) const fn proved(&self) -> bool {
        self.at.is_some()
    }

    /// The same with its pieces renumbered by `given`.
    pub(in crate::sweep) fn renamed(self, given: impl Fn(usize) -> usize) -> Self {
        Self {
            pieces: (given(self.pieces.0), given(self.pieces.1)),
            ..self
        }
    }

    /// The refusal that names the two, and the place where they cross.
    pub(in crate::sweep) fn refusal(self) -> MakeError {
        MakeError::Refused(match self.at {
            Some(at) => meet(self.pieces, at),
            None => undecided(self.pieces),
        })
    }
}

/// A sweep built, or two of its pieces that meet, found on the way.
#[allow(clippy::large_enum_variant)] // moved a few times a sweep, never kept
pub(in crate::sweep) enum Swept {
    /// The body.
    Made(Made<SweepFaces>),
    /// A sheet with faces at a corner that lie over each other, and the refusal that says so.
    Overlapping(Made<SweepFaces>, MakeError),
    /// Two pieces that meet.
    Meet(Met),
}

/// What [`Back::crossed`] finds.
pub(in crate::sweep) enum Asked {
    /// No two pieces' walls cross, nor the path's own end faces, where they were asked.
    Clear,
    /// Two whose walls do, or may.
    Meet(Met),
}

/// What the questions of one sweep, whether two pieces of its path meet, may spend.
pub(in crate::sweep) struct Asks<'b> {
    /// The caller's: one allowance over every run and both ways of building the sweep.
    budget: &'b mut Budget,
    /// The most a pair of walls may take: on average ([`PAIR_WORK`]), or each of them
    /// ([`SHEET_PAIR_WORK`]).
    pair: u64,
}

impl<'b> Asks<'b> {
    /// Questions paid from `budget`.
    pub(in crate::sweep) const fn new(budget: &'b mut Budget) -> Self {
        Self {
            budget,
            pair: PAIR_WORK,
        }
    }

    /// Questions of an open sweep's sheet ([`turned_back`]), paid from `budget`.
    pub(in crate::sweep) const fn of_sheet(budget: &'b mut Budget) -> Self {
        Self {
            budget,
            pair: SHEET_PAIR_WORK,
        }
    }

    /// The balance itself, for the steps of the same sweep that are paid from it too.
    pub(in crate::sweep) const fn balance(&mut self) -> &mut Budget {
        self.budget
    }
}

/// Charges `asks` for `work` and polls `stop`.
pub(in crate::sweep) fn charge(
    asks: &mut Asks<'_>,
    work: u64,
    stop: &Stop,
) -> Result<(), MakeError> {
    stop.check()?;
    asks.budget
        .charge(work)
        .map_err(|e| MakeError::Unsupported(Unsupported::CrossingWork(e)))
}

/// [`Refusal::PiecesUndecided`] for two pieces in either order.
pub(in crate::sweep) fn undecided((a, b): (usize, usize)) -> Refusal {
    Refusal::PiecesUndecided {
        first: a.min(b),
        second: a.max(b),
    }
}

/// [`Refusal::PiecesMeet`] for two pieces in either order.
pub(in crate::sweep) fn meet((a, b): (usize, usize), at: Point3) -> Refusal {
    Refusal::PiecesMeet {
        first: a.min(b),
        second: a.max(b),
        at,
    }
}

/// `made`, the walls' plain sweep of `profile` from `plane` along the whole of `path`, or the two
/// of its pieces that meet ([`Back::crossed`]).
///
/// # Errors
///
/// [`Unsupported::CrossingWork`] when `asks` is spent; [`MakeError::Stopped`]; a [`Defect`] when
/// a station does not place.
pub(in crate::sweep) fn clear(
    made: Made<SweepFaces>,
    profile: &Region,
    plane: &Frame,
    path: &Path,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Swept, MakeError> {
    let res = cx.doc.resolution();
    let back = Back::of(
        profile.outer().segments(),
        (plane.x().as_vec(), plane.y().as_vec()),
        (path, path.is_closed(res)),
        [None; 2],
        res.zone().mm(),
    )?;
    let faces = &made.faces;
    let of = |piece: usize| {
        let mut of = wall_faces(faces.walls.get(piece));
        if piece == 0 {
            of.extend(&faces.start);
        }
        if piece + 1 == faces.walls.len() {
            of.extend(&faces.end);
        }
        of
    };
    Ok(
        match back.crossed(&made.body, of, |_| true, asks, cx.stop)? {
            Asked::Clear => Swept::Made(made),
            Asked::Meet(met) => Swept::Meet(met),
        },
    )
}

/// Whether the walls of the arc pieces `back`, each carrying a leaning chain back, keep clear of the
/// walls of the pieces beside them in the finished sheet `made`, `closed` where the path's last
/// piece is beside its first. The leads and the filled gap at a corner between two pieces are asked
/// with the piece beside. `false` where none is found to cross and some are not decided.
///
/// # Errors
///
/// [`Refusal::TurnsBack`] for the first two proved to cross;
/// [`Unsupported::CrossingWork`] when `asks` is spent; [`MakeError::Stopped`].
pub(in crate::sweep) fn turned_back(
    made: &Made<SweepFaces>,
    back: &[usize],
    closed: bool,
    asks: &mut Asks<'_>,
    stop: &Stop,
) -> Result<bool, MakeError> {
    if back.is_empty() {
        return Ok(true);
    }
    let faces = &made.faces;
    let n = faces.walls.len();
    // what stands at the corners, by the piece that leaves each
    let mut corners: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for c in &faces.corners {
        let leads = c.leads.iter().flatten().map(|f| 1 + f.len()).sum::<usize>();
        let held = leads + c.mitre.len();
        charge(asks, 1 + held as u64, stop)?;
        let at = corners.entry(c.piece).or_default();
        at.extend(c.leads.iter().flatten().flatten());
        at.extend(&c.mitre);
    }
    let mut boxes = BTreeMap::new();
    let mut told = BTreeSet::new();
    let mut decided = true;
    for &piece in back {
        // the piece beside, and the corner between by the piece that leaves it
        let before = match piece.checked_sub(1) {
            Some(b) => Some((b, piece)),
            None => (closed && n > 1).then(|| (n - 1, piece)),
        };
        let after = match piece + 1 {
            a if a < n => Some((a, a)),
            _ => (closed && n > 1).then_some((0, 0)),
        };
        for (beside, corner) in [before, after].into_iter().flatten() {
            let between = corners.get(&corner).map_or(&[][..], Vec::as_slice);
            // two arcs side by side that both carry it back, with nothing between, are asked once
            if between.is_empty() && !told.insert((piece.min(beside), piece.max(beside))) {
                continue;
            }
            let walls = |i: usize| faces.walls.get(i);
            let listed = |i: usize| walls(i).map_or(0, |w| w.iter().map(Vec::len).sum::<usize>());
            let work = 1 + listed(piece) + listed(beside) + between.len();
            charge(asks, work as u64, stop)?;
            let own = wall_faces(walls(piece));
            let mut other = wall_faces(walls(beside));
            other.extend(between);
            boxed(&made.body, own.iter().chain(&other), &mut boxes, asks, stop)?;
            match sheet_crossing(&made.body, (&own, &other), &boxes, asks, stop)? {
                Ok(clear) => decided &= clear,
                Err(at) => {
                    return Err(MakeError::Refused(Refusal::TurnsBack { piece, beside, at }));
                }
            }
        }
    }
    Ok(decided)
}

/// Whether no face of `own` crosses one of `other`, each asked of its pairs with the share of `asks` and
/// no more, whatever the balance: so the answer is the same on every balance that pays for it, and
/// the work paid is the balance to do it again on. `false` where a pair is not decided, and a point
/// where two cross as the `Err` within.
///
/// perf: of two long chains nearly every pair is far apart, and two whose boxes are apart don't
/// cross. So the pairs are looked up in a tree of the boxes of `other` ([`Near::meeting`]), and a wall that
/// has no box is asked against every other. The tree is paid before it is made, a unit for each box at
/// each of its levels.
///
/// # Errors
///
/// [`Unsupported::CrossingWork`] when `asks` is spent; [`MakeError::Stopped`].
fn sheet_crossing(
    body: &Brep,
    (own, other): (&[FaceId], &[FaceId]),
    boxes: &BTreeMap<FaceId, Option<Extent3d>>,
    asks: &mut Asks<'_>,
    stop: &Stop,
) -> Result<Result<bool, Point3>, MakeError> {
    let levels = other.len().checked_ilog2().map_or(1, |k| 2 + u64::from(k));
    charge(asks, levels.saturating_mul(other.len() as u64), stop)?;
    let box_of = |f: &FaceId| boxes.get(f).copied().flatten();
    let near = Near::new(other.iter().map(box_of).collect());
    let mut batch = Batch {
        body,
        asks,
        stop,
        asked: BTreeSet::new(),
        clear: true,
    };
    for f in own {
        batch.pay(1)?;
        let at = near.meeting(box_of(f).as_ref(), &mut batch, |batch, k| {
            other.get(k).map_or(Ok(None), |g| batch.add(*f, *g))
        })?;
        if let Some(at) = at {
            return Ok(Err(at));
        }
    }
    Ok(match batch.ask()? {
        Some(at) => Err(at),
        None => Ok(batch.clear),
    })
}

/// The pairs of walls of a sheet found near each other and not asked yet, fewer than
/// [`ASKED_AT_ONCE`] between two calls.
struct Batch<'r, 'b> {
    body: &'r Brep,
    asks: &'r mut Asks<'b>,
    stop: &'r Stop,
    asked: BTreeSet<scx_check::FacePair>,
    /// No pair asked so far was left undecided.
    clear: bool,
}

impl Batch<'_, '_> {
    /// As [`charge`].
    fn pay(&mut self, work: u64) -> Result<(), MakeError> {
        charge(self.asks, work, self.stop)
    }

    /// Takes the pair up, but for one face with itself, and asks all that are held once they are
    /// [`ASKED_AT_ONCE`]: a point where two of them cross.
    ///
    /// # Errors
    ///
    /// As [`Self::ask`].
    fn add(&mut self, f: FaceId, g: FaceId) -> Result<Option<Point3>, MakeError> {
        if f != g {
            self.asked.insert((f.min(g), f.max(g)));
        }
        if self.asked.len() < ASKED_AT_ONCE {
            return Ok(None);
        }
        self.ask()
    }

    /// Asks the pairs held and lets them go: a point where two of them cross.
    ///
    /// # Errors
    ///
    /// [`Unsupported::CrossingWork`] when the balance is spent; [`MakeError::Stopped`].
    fn ask(&mut self) -> Result<Option<Point3>, MakeError> {
        let asked = core::mem::take(&mut self.asked);
        if asked.is_empty() {
            return Ok(None);
        }
        let (each, budget) = (self.asks.pair, &mut *self.asks.budget);
        let found = scx_check::faces_cross_each(self.body, &asked, each, budget, self.stop);
        let (list, open, owed) = match found {
            Ok(found) => found,
            Err(CheckError::Cancelled) => return Err(MakeError::Stopped(Stopped)),
            Err(_) => {
                let limit = self.asks.budget.limit();
                let spent = Unsupported::CrossingWork(Exhausted { limit });
                return Err(MakeError::Unsupported(spent));
            }
        };
        self.clear &= open.is_empty() && owed.is_empty();
        Ok(list.into_iter().find_map(|f| match f {
            Finding::FacesCross { witness, .. } => Some(witness),
            _ => None,
        }))
    }
}

/// The box of each of `faces` that `boxes` does not hold yet ([`wall_box`]), a unit for the look and one
/// for each edge read.
///
/// # Errors
///
/// As [`charge`].
fn boxed<'f>(
    body: &Brep,
    faces: impl Iterator<Item = &'f FaceId>,
    boxes: &mut BTreeMap<FaceId, Option<Extent3d>>,
    asks: &mut Asks<'_>,
    stop: &Stop,
) -> Result<(), MakeError> {
    for &f in faces {
        charge(asks, 1, stop)?;
        if boxes.contains_key(&f) {
            continue;
        }
        let wall = body.face(f);
        charge(asks, wall.map_or(0, |w| w.uses().count() as u64), stop)?;
        boxes.insert(f, wall.and_then(wall_box));
    }
    Ok(())
}

/// A box holding a wall and its rim: the face's own and, for a flat wall, no more than its edges' grown by
/// what the wall and its rim are off. A flat face lies in the hull of its rim, and its own box is read over
/// its uv box, which reaches far past a wall that runs askew to its plane's axes.
fn wall_box(wall: Face<'_>) -> Option<Extent3d> {
    let own = wall.bounding_box()?;
    if !matches!(wall.surface(), Surface::Plane(_)) {
        return Some(own);
    }
    let rim = wall
        .uses()
        .map(|u| u.edge().bounding_box())
        .reduce(|a, b| Some(a?.union(b?)))
        .flatten();
    let off = wall.rim_accuracy().map_or(0.0, |a| a.length().mm());
    rim.and_then(|rim| rim.expanded(off))
        .and_then(|rim| own.intersect(rim))
        .or(Some(own))
}

/// The faces of a piece's walls.
pub(in crate::sweep) fn wall_faces(walls: Option<&Vec<Vec<Wall>>>) -> Vec<FaceId> {
    walls
        .into_iter()
        .flatten()
        .flatten()
        .flat_map(Wall::faces)
        .collect()
}

/// The most a part of an arc turns: its hull reaches no farther than where the tangents at its
/// ends meet, a little over `0.41` radii past a quarter turn's chord middle.
const PART_TURN: f64 = 0.5 * PI;

/// The most pairs of parts two arcs' hulls are halved into before their walls are asked
/// ([`parted`]): a bound on work, not on the answer. It parts two half circles some 10 mm in
/// radius whose walls keep 2e-5 mm between them.
const HALVINGS: usize = 4096;

/// The most work the crossing test spends on one pair of walls on average, under a second or so:
/// the check's own bound is minutes, which two walls that all but touch along an arc could take.
/// A pair it runs out on is undecided. Two cylinders crossing at an angle, one through the other
/// by 2e-5 to 0.5 mm, take up to a tenth of it, the most of any crossing measured.
const PAIR_WORK: u64 = 1 << 18;

/// The most work the crossing test spends on each pair of walls of a sheet a leaning chain sweeps
/// ([`turned_back`]), whatever the other pairs took. A pair not decided is built and owed there, so a long
/// search buys only the mark. Of 2,598 random chains 213 are found to cross with [`PAIR_WORK`] on
/// average, and all of them with this; of the first 176, half of it loses one and a quarter five.
const SHEET_PAIR_WORK: u64 = 1 << 14;

/// The most pairs of walls listed at once for the crossing test.
const ASKED_AT_ONCE: usize = 4096;

/// A path piece, or a part of an arc piece, with the section at its two ends.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    piece: usize,
    start: Place,
    end: Place,
    /// An arc's: a point of its axis, the unit axis and the angle.
    turn: Option<(Point3, UnitVec3, f64)>,
    /// How many turns, one after another, `end` was carried through from the section given
    /// ([`Self::share`]).
    turns: u32,
    /// How far (mm) a point of the sections given may lie from where it is meant, for what was
    /// lost before the stretch was made ([`Given`]).
    off: f64,
}

/// A section, and how far (mm) its points may lie from where they are meant: past the rounding
/// of its own coordinates, what was lost on the way to it. A stretch is made from two of them
/// and keeps the larger, so that a section carried on is never taken for an exact one.
#[derive(Debug, Clone, Copy)]
struct Given {
    place: Place,
    off: f64,
}

impl Given {
    /// The section of the axes `x, y` at the `k`th of a path's stations, its turn put together
    /// from those of the `k` pieces before it and of the corners between them.
    fn station(k: usize, s: &Station, (x, y): (Vec3, Vec3), drawn: &Drawn<'_>) -> Self {
        let place = Place::station(s, x, y);
        #[allow(clippy::cast_precision_loss)] // a count of pieces
        let turns = 32.0 * k as f64;
        Self {
            place,
            off: turns * f64::EPSILON * drawn.reach(&place),
        }
    }

    /// The same section as `other`, come to another way: it may be off by as much as `other`,
    /// itself off by `off`, and what lies between the two.
    fn against(self, other: &Place, off: f64, drawn: &Drawn<'_>) -> Self {
        let (a, b) = (&self.place, other);
        let between = (a.at - b.at).length()
            + drawn.farthest * ((a.ex - b.ex).length() + (a.ey - b.ey).length());
        Self {
            off: self.off.max(off + between),
            ..self
        }
    }

    /// The section moved along the unit `t` onto the plane through `at` square to `n`
    /// ([`Place::onto`]). A plane that leans moves a point by up to `1 / |t . n|` of what it was
    /// off by, and so it does with the rounding of the way there; the plane itself is as given.
    fn onto(&self, t: Vec3, at: Point3, n: Vec3, drawn: &Drawn<'_>) -> Self {
        let grown = 1.0 + 1.0 / t.dot(n).abs();
        let reach = drawn.reach(&self.place);
        let near = (at - self.place.at).length() + reach;
        let lost = far(at) + far(self.place.at) + reach + near * grown;
        Self {
            place: Place::onto(&self.place, t, at, n),
            off: grown * (self.off + 16.0 * f64::EPSILON * lost),
        }
    }
}

/// The sum of a point's coordinates, whatever their signs.
fn far(p: Point3) -> f64 {
    p.x.abs() + p.y.abs() + p.z.abs()
}

/// What two stretches are read by: the profile's outer loop (or chain), its box and its reach.
struct Drawn<'s> {
    segments: &'s [Segment],
    lo: Point2,
    hi: Point2,
    farthest: f64,
}

impl<'s> Drawn<'s> {
    fn new(segments: &'s [Segment]) -> Self {
        let (x, y) = (
            extent_along(segments, Vec2::new(1.0, 0.0)),
            extent_along(segments, Vec2::new(0.0, 1.0)),
        );
        Self {
            segments,
            lo: Point2::new(x.0, y.0),
            hi: Point2::new(x.1, y.1),
            farthest: farthest(segments),
        }
    }

    /// A bound on how far the profile placed at `place` reaches from its centre.
    fn reach(&self, place: &Place) -> f64 {
        self.farthest * (place.ex.length() + place.ey.length())
    }

    /// A bound on the least and the most of the profile placed at `place` along `d`, from its
    /// box and its reach alone.
    fn bound(&self, place: &Place, d: Vec3) -> (f64, f64) {
        let (x, y) = (place.ex.dot(d), place.ey.dot(d));
        let across = |k: f64, lo: f64, hi: f64| (k * lo).min(k * hi);
        let lo = across(x, self.lo.x, self.hi.x) + across(y, self.lo.y, self.hi.y);
        let hi = -(across(-x, self.lo.x, self.hi.x) + across(-y, self.lo.y, self.hi.y));
        let round = self.farthest * fmath::hypot(x, y);
        let at = (place.at - Point3::ORIGIN).dot(d);
        (at + lo.max(-round), at + hi.min(round))
    }

    /// The least and the most of the profile placed at `place` along `d`.
    fn along(&self, place: &Place, d: Vec3) -> (f64, f64) {
        let (lo, hi) = extent_along(self.segments, Vec2::new(place.ex.dot(d), place.ey.dot(d)));
        let at = (place.at - Point3::ORIGIN).dot(d);
        (at + lo, at + hi)
    }
}

/// The nearest points of the segments `a` and `b`; of two that run side by side, those in the
/// middle of the stretch they share.
fn nearest(a: [Point3; 2], b: [Point3; 2]) -> [Point3; 2] {
    let (va, vb) = (a[1] - a[0], b[1] - b[0]);
    let foot = |p: Point3, on: [Point3; 2]| {
        let (d, t) = segment_point_distance(on[0], on[1], p);
        (d, on[0] + (on[1] - on[0]) * t)
    };
    match line_line_closest_point(a[0], va, b[0], vb) {
        Some((s, t)) if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) => {
            return [a[0] + va * s, b[0] + vb * t];
        }
        Some(_) => {}
        None => {
            let [s, t] = b.map(|p| segment_point_distance(a[0], a[1], p).1);
            let p = a[0] + va * (0.5 * (s + t));
            return [p, foot(p, b).1];
        }
    }
    let ends = [
        (foot(b[0], a), b[0], false),
        (foot(b[1], a), b[1], false),
        (foot(a[0], b), a[0], true),
        (foot(a[1], b), a[1], true),
    ];
    let mut best = (f64::INFINITY, [a[0], b[0]]);
    for ((d, q), p, of_a) in ends {
        if d < best.0 {
            best = (d, if of_a { [p, q] } else { [q, p] });
        }
    }
    best.1
}

impl Stretch {
    fn straight(piece: usize, start: Given, end: Given) -> Self {
        Self {
            piece,
            start: start.place,
            end: end.place,
            turn: None,
            turns: 0,
            off: start.off.max(end.off),
        }
    }

    /// The arc from the section `start`, itself carried through `turns` turns from one given,
    /// turning `angle` about `axis` through `centre`.
    fn arc(
        piece: usize,
        (Given { place: start, off }, turns): (Given, u32),
        (centre, axis, angle): (Point3, UnitVec3, f64),
    ) -> Self {
        let turn = Rotation::about(axis, angle);
        let end = Place {
            at: centre + turn.apply(start.at - centre),
            ex: turn.apply(start.ex),
            ey: turn.apply(start.ey),
            rigid: start.rigid,
        };
        Self {
            piece,
            start,
            end,
            turn: Some((centre, axis, angle)),
            turns: turns + 1,
            off,
        }
    }

    /// The section an arc ends in, and the turns it was carried through: where its next part
    /// starts.
    fn ended(&self) -> (Given, u32) {
        let end = Given {
            place: self.end,
            off: self.off,
        };
        (end, self.turns)
    }

    /// The two halves of an arc.
    fn halves(&self) -> Option<[Self; 2]> {
        let (centre, axis, angle) = self.turn?;
        let start = Given {
            place: self.start,
            off: self.off,
        };
        let first = Self::arc(
            self.piece,
            (start, self.turns.saturating_sub(1)),
            (centre, axis, 0.5 * angle),
        );
        let second = Self::arc(self.piece, first.ended(), (centre, axis, 0.5 * angle));
        Some([first, second])
    }

    /// The sections whose hull holds the stretch: its ends', and for an arc each profile point
    /// where the tangents of its circle at the two ends meet, `tan(angle / 2)` of its distance
    /// from the axis on along the first: an affine image of the profile, as a section is.
    fn sections(&self) -> impl Iterator<Item = Place> {
        let apex = self.turn.map(|(centre, axis, angle)| {
            let (sin, cos) = fmath::sin_cos(0.5 * angle);
            let on = |v: Vec3| v + axis.as_vec().cross(v) * (sin / cos);
            Place {
                at: centre + on(self.start.at - centre),
                ex: on(self.start.ex),
                ey: on(self.start.ey),
                rigid: false,
            }
        });
        [Some(self.start), apex, Some(self.end)]
            .into_iter()
            .flatten()
    }

    /// The stretch's least and most by `extent`, a section's; everything, where a section's is
    /// not finite, so that it shows nothing apart.
    fn span(&self, extent: impl Fn(&Place) -> (f64, f64)) -> (f64, f64) {
        const ALL: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);
        self.sections()
            .map(|p| extent(&p))
            .map(|(a, b)| {
                if a.is_finite() && b.is_finite() {
                    (a, b)
                } else {
                    ALL
                }
            })
            .fold((f64::INFINITY, f64::NEG_INFINITY), |a, b| {
                (a.0.min(b.0), a.1.max(b.1))
            })
    }

    /// The box of the hull, grown by its [`Self::share`] of the rounding, so that two boxes apart
    /// by more than a length hold hulls that are; none where it is not finite.
    fn bounds(&self, drawn: &Drawn<'_>) -> Option<Extent3d> {
        let share = self.share(drawn);
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(|d| {
            let (lo, hi) = self.span(|p| drawn.bound(p, d));
            ((lo - share).next_down(), (hi + share).next_up())
        });
        Extent3d::from_corners(Point3::new(x.0, y.0, z.0), Point3::new(x.1, y.1, z.1))
    }

    fn chord(&self) -> [Point3; 2] {
        [self.start.at, self.end.at]
    }

    /// How far the hulls of `self` and `other` are apart along the unit `d`, below nothing
    /// where they overlap there, each section read by `extent`.
    fn gap(&self, other: &Self, extent: impl Fn(&Place) -> (f64, f64)) -> f64 {
        let (a, b) = (self.span(&extent), other.span(&extent));
        (b.0 - a.1).max(a.0 - b.1)
    }

    /// The directions the hulls are read along: the planes of the four end sections (a piece
    /// lies on one side of its own, and most often so does all the path goes on to), the line
    /// between the two centre lines' nearest points, the line square to both, and the axes of
    /// the two first sections (a rectangle's own sides, most often).
    fn directions(&self, other: &Self) -> impl Iterator<Item = Vec3> {
        let ends = [&self.end, &other.start, &self.start, &other.end].map(|p| p.ex.cross(p.ey));
        // perf: read only for the pairs the ends' planes do not part
        let between = || {
            let [p, q] = nearest(self.chord(), other.chord());
            [
                q - p,
                (self.end.at - self.start.at).cross(other.end.at - other.start.at),
                self.start.ex,
                self.start.ey,
                other.start.ex,
                other.start.ey,
            ]
        };
        ends.into_iter()
            .chain(core::iter::once_with(between).flatten())
            .filter_map(|d| d.normalized().map(UnitVec3::as_vec))
    }

    /// The stretch's own share of the rounding in a reading of its hull along a unit direction,
    /// and more: the end read is a sum of six products and what they are made of, each within a
    /// few units in the last place of the sections' coordinates and the reach. An arc's end was
    /// carried round its centre, [`Self::turns`] times (each halving adds one, and their number
    /// has no small bound, [`HALVINGS`]), each time off by a few units in the last place of the
    /// coordinates and the centre's. What the sections given were off by comes on top.
    fn share(&self, drawn: &Drawn<'_>) -> f64 {
        let size = self
            .sections()
            .map(|p| far(p.at) + drawn.reach(&p))
            .fold(0.0, f64::max);
        let centre = self.turn.map_or(0.0, |(centre, ..)| far(centre));
        self.off + (64.0 + 16.0 * f64::from(self.turns)) * f64::EPSILON * (size + centre)
    }

    /// More than the rounding in a [`Self::gap`] of the two along a unit direction.
    fn rounding(&self, other: &Self, drawn: &Drawn<'_>) -> f64 {
        self.share(drawn) + other.share(drawn)
    }

    /// Whether the hulls of `self` and `other` are apart by at least `gap` along one of
    /// [`Self::directions`], whatever was lost to rounding.
    fn apart(&self, other: &Self, drawn: &Drawn<'_>, gap: f64) -> bool {
        let gap = gap + self.rounding(other, drawn);
        // perf: the profile's box settles most pairs without a look at its segments
        self.directions(other).any(|d| {
            self.gap(other, |p| drawn.bound(p, d)) >= gap
                || self.gap(other, |p| drawn.along(p, d)) >= gap
        })
    }
}

/// Whether `a` and `b` are apart by at least `gap`, by their hulls or, where one is an arc, by
/// the hulls of its halves in turn, up to [`HALVINGS`]. `tick` is asked before each reading.
fn parted(
    a: &Stretch,
    b: &Stretch,
    drawn: &Drawn<'_>,
    gap: f64,
    mut tick: impl FnMut() -> Result<(), MakeError>,
) -> Result<bool, MakeError> {
    let mut left = vec![(*a, *b)];
    let mut read = 0;
    while let Some((a, b)) = left.pop() {
        tick()?;
        read += 1;
        if a.apart(&b, drawn, gap) {
            continue;
        }
        if read + left.len() >= HALVINGS {
            return Ok(false);
        }
        // the arc that turns more, its hull the rounder
        let angle = |s: &Stretch| s.turn.map_or(0.0, |(_, _, angle)| angle);
        let halved = if angle(&a) >= angle(&b) {
            a.halves().map(|h| h.map(|half| (half, b)))
        } else {
            b.halves().map(|h| h.map(|half| (a, half)))
        };
        match halved {
            Some(h) => left.extend(h),
            None => return Ok(false),
        }
    }
    Ok(true)
}

/// The mitre planes a run is cut at past its two ends, each a point and the unit normal: the
/// run's first and last pieces go on straight to them.
pub(in crate::sweep) type CutAt = [Option<(Point3, Vec3)>; 2];

/// `path`'s pieces as stretches in path order, the section `drawn` in the axes `axes` at the
/// path's start carried by `stations` (one at each piece's start and one at the end), the run
/// going on to the planes `cut`. None for a path with a helix, which has no such walls.
fn stretches(
    path: &Path,
    drawn: &Drawn<'_>,
    axes: (Vec3, Vec3),
    stations: &[Station],
    closed: bool,
    cut: CutAt,
) -> Result<Vec<Stretch>, MakeError> {
    let missing = || MakeError::Defect(Defect::Interval);
    let joints: Vec<(Piece, bool)> = path.joints().map(|(p, _, c)| (*p, c.is_some())).collect();
    let n = joints.len();
    let mut ends = Vec::with_capacity(n);
    for (piece, _) in &joints {
        let Some((from, to)) = piece.tangents() else {
            return Ok(Vec::new());
        };
        ends.push((from.as_vec(), to.as_vec()));
    }
    // the mitre plane's normal at piece `k`'s start (`n`: the path's end)
    let mitre = |k: usize| -> Result<Option<Vec3>, MakeError> {
        let corner = joints.get(k).is_some_and(|j| j.1);
        let closing = closed && (k == 0 || k == n);
        let (Some(into), Some(out)) = (
            ends.get(if k == 0 { n - 1 } else { k - 1 }),
            ends.get(if k == n { 0 } else { k }),
        ) else {
            return Err(missing());
        };
        let turns = corner || (closing && (out.0 - into.1).length() > G1_TANGENTS);
        turns.then(|| bisector(into.1, out.0)).transpose()
    };
    let mut out = Vec::with_capacity(n + 2);
    for (k, &(piece, _)) in joints.iter().enumerate() {
        let (Some(s), Some(&(from, to))) = (stations.get(k), ends.get(k)) else {
            return Err(missing());
        };
        let start = Given::station(k, s, axes, drawn);
        if let (0, Some((at, normal))) = (k, cut[0]) {
            out.push(Stretch::straight(
                k,
                start.onto(from, at, normal, drawn),
                start,
            ));
        }
        match piece {
            Piece::Line { from: a, to: b } => {
                let end = Given {
                    place: Place {
                        at: start.place.at + (b - a),
                        ..start.place
                    },
                    ..start
                };
                let on = |given: Given, at: Point3, normal: Option<Vec3>| {
                    normal.map_or(given, |n| given.onto(from, at, n, drawn))
                };
                out.push(Stretch::straight(
                    k,
                    on(start, a, mitre(k)?),
                    on(end, b, mitre(k + 1)?),
                ));
            }
            Piece::Arc {
                centre,
                axis,
                angle,
                ..
            } => {
                let mut parts = 1_u32;
                while angle > PART_TURN * f64::from(parts) && parts < 4 {
                    parts += 1;
                }
                let mut at = (start, 0);
                for _ in 0..parts {
                    let part = Stretch::arc(k, at, (centre, axis, angle / f64::from(parts)));
                    at = part.ended();
                    out.push(part);
                }
            }
            Piece::Helix { .. } => return Ok(Vec::new()),
        }
        if let (true, Some((at, normal)), Some(last)) = (k + 1 == n, cut[1], out.last()) {
            let s = stations.get(n).ok_or_else(missing)?;
            let end = Given::station(n, s, axes, drawn);
            let exit = exit(last, end, (to, at, normal), drawn);
            out.push(exit);
        }
    }
    Ok(out)
}

/// The straight way on from the path's last stretch `last` along the unit `t` to the plane through
/// `at` square to `n`. It starts, as the wall built there does, from the section `end` of the
/// path's own last station; that and the end `last` was carried to are one section, so it is off by
/// all `last` is and by what lies between them.
fn exit(
    last: &Stretch,
    end: Given,
    (t, at, n): (Vec3, Point3, Vec3),
    drawn: &Drawn<'_>,
) -> Stretch {
    let end = end.against(&last.end, last.share(drawn), drawn);
    Stretch::straight(last.piece, end, end.onto(t, at, n, drawn))
}

/// Where a path comes back near itself: its pieces as stretches, looked up by their boxes.
pub(in crate::sweep) struct Back<'s> {
    drawn: Drawn<'s>,
    stretches: Vec<Stretch>,
    near: Near,
    closed: bool,
    zone: f64,
}

/// The stretches, or the walls of a piece, whose boxes meet a given one's.
struct Near {
    tree: BoxTree<Extent3d>,
    /// Each one's box.
    boxes: Vec<Option<Extent3d>>,
    /// Whose each box in the tree is.
    placed: Vec<usize>,
    /// Those with no box (a number not finite): near every other.
    unplaced: Vec<usize>,
}

impl Near {
    fn new(boxes: Vec<Option<Extent3d>>) -> Self {
        let mut placed = Vec::with_capacity(boxes.len());
        let mut unplaced = Vec::new();
        let mut held = Vec::with_capacity(boxes.len());
        for (i, b) in boxes.iter().enumerate() {
            match b {
                Some(b) => {
                    placed.push(i);
                    held.push(*b);
                }
                None => unplaced.push(i),
            }
        }
        Self {
            tree: BoxTree::new(&held),
            boxes,
            placed,
            unplaced,
        }
    }

    /// The stretches after `i` whose boxes are not apart from its by more than `zone`, in order.
    fn after(&self, i: usize, zone: f64) -> Vec<usize> {
        let Some(Some(b)) = self.boxes.get(i) else {
            return (i + 1..self.boxes.len()).collect();
        };
        let met = self.tree.overlapping(b, zone);
        let mut after: Vec<usize> = met
            .iter()
            .filter_map(|&k| self.placed.get(k).copied())
            .chain(self.unplaced.iter().copied())
            .filter(|&j| j > i)
            .collect();
        after.sort_unstable();
        after
    }

    /// Hands `found` each whose box is not apart from `b`, and each that has none; every one of them
    /// for no `b`. A unit is paid, and the stop polled, before each box of the tree is tested, a
    /// rejected one too, and before each is handed on: nothing is collected ahead of its pay. The order is the
    /// tree's, which the boxes alone settle, then that of the list. Ends at the first answer or error.
    fn meeting<T>(
        &self,
        b: Option<&Extent3d>,
        batch: &mut Batch<'_, '_>,
        mut found: impl FnMut(&mut Batch<'_, '_>, usize) -> Result<Option<T>, MakeError>,
    ) -> Result<Option<T>, MakeError> {
        let mut offer = |batch: &mut Batch<'_, '_>, i: usize| match batch
            .pay(1)
            .and_then(|()| found(batch, i))
            .transpose()
        {
            None => ControlFlow::Continue(()),
            Some(end) => ControlFlow::Break(end),
        };
        let walked = if let Some(b) = b {
            let met = self.tree.visit_pruned(
                batch,
                |_, _| false,
                |batch, bounds| match batch.pay(1) {
                    Ok(()) => ControlFlow::Continue(!bounds.are_disjoint(b, 0.0)),
                    Err(e) => ControlFlow::Break(Err(e)),
                },
                |batch, k| match self.placed.get(k) {
                    Some(&i) => offer(batch, i),
                    None => ControlFlow::Continue(()),
                },
            );
            match met {
                ControlFlow::Continue(()) => {
                    (self.unplaced.iter()).try_for_each(|&i| offer(batch, i))
                }
                end @ ControlFlow::Break(_) => end,
            }
        } else {
            (0..self.boxes.len()).try_for_each(|i| offer(batch, i))
        };
        match walked {
            ControlFlow::Continue(()) => Ok(None),
            ControlFlow::Break(end) => end.map(Some),
        }
    }
}

impl<'s> Back<'s> {
    /// Of `path`, the profile's outer loop `segments` drawn in the axes `axes` at its start. A
    /// run cut at its ends goes on to the planes `cut`.
    ///
    /// # Errors
    ///
    /// A [`Defect`] when a station does not place or a corner has no bisector.
    pub(in crate::sweep) fn of(
        segments: &'s [Segment],
        axes: (Vec3, Vec3),
        (path, closed): (&Path, bool),
        cut: CutAt,
        zone: f64,
    ) -> Result<Self, MakeError> {
        let drawn = Drawn::new(segments);
        // a path of one piece comes back to no other
        let stretches = if path.joints().nth(1).is_some() {
            stretches(path, &drawn, axes, &joint_stations(path)?, closed, cut)?
        } else {
            Vec::new()
        };
        let near = Near::new(stretches.iter().map(|s| s.bounds(&drawn)).collect());
        Ok(Self {
            drawn,
            stretches,
            near,
            closed,
            zone,
        })
    }

    /// `ask` of each two stretches, neither one piece's nor next to each other along the path,
    /// whose boxes meet, in path order, until it gives an answer.
    fn find<T>(
        &self,
        asks: &mut Asks<'_>,
        stop: &Stop,
        mut ask: impl FnMut(&Stretch, &Stretch, &mut Asks<'_>) -> Result<Option<T>, MakeError>,
    ) -> Result<Option<T>, MakeError> {
        let n = self.stretches.len();
        for (i, a) in self.stretches.iter().enumerate() {
            // the last two have none after them but each other
            if i + 2 >= n {
                break;
            }
            charge(asks, 1, stop)?;
            for j in self.near.after(i, self.zone) {
                let Some(b) = self.stretches.get(j) else {
                    continue;
                };
                let next = j == i + 1 || (self.closed && i == 0 && j + 1 == n);
                if next || a.piece == b.piece {
                    continue;
                }
                charge(asks, 1, stop)?;
                if let Some(found) = ask(a, b, asks)? {
                    return Ok(Some(found));
                }
            }
        }
        Ok(None)
    }

    /// Whether an arc piece comes near a piece that is not next to it.
    ///
    /// # Errors
    ///
    /// As [`Self::crossed`].
    pub(in crate::sweep) fn arc_near(
        &self,
        asks: &mut Asks<'_>,
        stop: &Stop,
    ) -> Result<bool, MakeError> {
        let found = self.find(asks, stop, |a, b, asks| {
            let arc = a.turn.is_some() || b.turn.is_some();
            Ok((arc && self.near(a, b, asks, stop)?).then_some(()))
        })?;
        Ok(found.is_some())
    }

    /// Whether the hulls of `a` and `b` are not shown apart by more than the resolution.
    fn near(
        &self,
        a: &Stretch,
        b: &Stretch,
        asks: &mut Asks<'_>,
        stop: &Stop,
    ) -> Result<bool, MakeError> {
        let apart = parted(a, b, &self.drawn, self.zone, || charge(asks, 1, stop))?;
        Ok(!apart)
    }

    /// The first two pieces along the path whose faces are proved to cross in `body` at a point
    /// `keeps` holds, with the point of their crossing deepest inside the faces; where there are
    /// none, the first two whose crossing is not decided or proved at a point `keeps` does not
    /// hold. `faces` gives a piece's
    /// walls, and at the path's end its end face too.
    ///
    /// # Errors
    ///
    /// [`Unsupported::CrossingWork`] when `asks` runs out before the answer;
    /// [`MakeError::Stopped`] when the caller stopped.
    pub(in crate::sweep) fn crossed(
        &self,
        body: &Brep,
        faces: impl Fn(usize) -> Vec<FaceId>,
        keeps: impl Fn(Point3) -> bool,
        asks: &mut Asks<'_>,
        stop: &Stop,
    ) -> Result<Asked, MakeError> {
        let mut last = None;
        let mut doubt = None;
        let met = self.find(asks, stop, |a, b, asks| {
            let pieces = (a.piece, b.piece);
            // two arcs come near with several of their parts
            if last == Some(pieces) || !self.near(a, b, asks, stop)? {
                return Ok(None);
            }
            last = Some(pieces);
            let (of_a, of_b) = (faces(a.piece), faces(b.piece));
            let mut left = Pairs::of(&of_a, &of_b);
            let mut deepest: Option<(f64, Point3)> = None;
            let mut unsure = false;
            while let Some(asked) = left.next(asks, stop)? {
                let (found, decided) = asked_of(body, &asked, asks, stop)?;
                unsure |= !decided;
                for f in found {
                    if let Finding::FacesCross { witness, depth, .. } = f
                        && deepest
                            .is_none_or(|(d, at)| (keeps(witness), depth.lower()) > (keeps(at), d))
                    {
                        deepest = Some((depth.lower(), witness));
                    }
                }
            }
            match deepest {
                Some((_, at)) if keeps(at) => {
                    return Ok(Some(Met {
                        pieces,
                        at: Some(at),
                    }));
                }
                None if !unsure => {}
                _ => {
                    doubt.get_or_insert(Met { pieces, at: None });
                }
            }
            Ok(None)
        })?;
        Ok(met.or(doubt).map_or(Asked::Clear, Asked::Meet))
    }

    /// Whether the faces of the pieces `a` and `b`, neighbours at a corner, cross in `body` past
    /// the joint they share: the path comes back near itself behind a sharp corner, which
    /// [`Self::crossed`] does not ask of neighbours. `of_a` and `of_b` are the faces of the two.
    ///
    /// # Errors
    ///
    /// As [`Self::crossed`].
    pub(in crate::sweep) fn neighbours(
        body: &Brep,
        (a, b): (usize, usize),
        (of_a, of_b): (&[FaceId], &[FaceId]),
        asks: &mut Asks<'_>,
        stop: &Stop,
    ) -> Result<Asked, MakeError> {
        let mut pairs = Pairs::of(of_a, of_b);
        let mut doubt = false;
        while let Some(asked) = pairs.next(asks, stop)? {
            let (found, decided) = asked_of(body, &asked, asks, stop)?;
            doubt |= !decided;
            if let Some(at) = found.into_iter().find_map(|f| match f {
                Finding::FacesCross { witness, .. } => Some(witness),
                _ => None,
            }) {
                let pieces = (a, b);
                return Ok(Asked::Meet(Met {
                    pieces,
                    at: Some(at),
                }));
            }
        }
        Ok(if doubt {
            Asked::Meet(Met {
                pieces: (a, b),
                at: None,
            })
        } else {
            Asked::Clear
        })
    }

    /// [`Refusal::PiecesMeet`] for the first two parallel lines `between` takes whose walls touch
    /// along a line, the section's outer loop one whole circle: their hulls apart by no more than
    /// the resolution along the direction that parts them most, and overlapping by no more. Its
    /// place is on the touch, beside the middle of the stretch the two share.
    ///
    /// # Errors
    ///
    /// [`Refusal::PiecesMeet`]; as [`Self::crossed`].
    pub(in crate::sweep) fn touching(
        &self,
        between: impl Fn(usize, usize) -> bool,
        asks: &mut Asks<'_>,
        stop: &Stop,
    ) -> Result<(), MakeError> {
        if !matches!(self.drawn.segments, [Segment::Circle { .. }]) {
            return Ok(());
        }
        let touch = self.find(asks, stop, |a, b, asks| {
            let [va, vb] = [a, b].map(|s| s.end.at - s.start.at);
            let parallel = va.cross(vb).length() <= G1_TANGENTS * va.length() * vb.length();
            let straight = a.turn.is_none() && b.turn.is_none();
            if !(straight
                && parallel
                && between(a.piece, b.piece)
                && self.near(a, b, asks, stop)?)
            {
                return Ok(None);
            }
            let Some((gap, d)) = a
                .directions(b)
                .map(|d| (a.gap(b, |p| self.drawn.along(p, d)), d))
                .max_by(|p, q| p.0.total_cmp(&q.0))
            else {
                return Ok(None);
            };
            // from `a` to `b`
            let along = |s: &Stretch, d: Vec3| s.span(|p| self.drawn.along(p, d));
            let d = if along(b, d).0 - along(a, d).1 >= along(a, d).0 - along(b, d).1 {
                d
            } else {
                -d
            };
            // surely within it: an overlap of just the resolution is left to the union
            if gap.abs() + a.rounding(b, &self.drawn) > self.zone {
                return Ok(None);
            }
            let [p, q] = nearest(a.chord(), b.chord());
            let middle = p + (q - p) * 0.5;
            let level = 0.5 * (along(a, d).1 + along(b, d).0);
            let at = middle + d * (level - (middle - Point3::ORIGIN).dot(d));
            Ok(Some(meet((a.piece, b.piece), at)))
        })?;
        touch.map_or(Ok(()), |r| Err(MakeError::Refused(r)))
    }
}

/// The pairs of a face of one piece and a face of another, in order, a block at a time.
struct Pairs<'f> {
    of_a: &'f [FaceId],
    of_b: &'f [FaceId],
    /// The next pair, by its places in the two.
    next: (usize, usize),
}

impl<'f> Pairs<'f> {
    const fn of(of_a: &'f [FaceId], of_b: &'f [FaceId]) -> Self {
        Self {
            of_a,
            of_b,
            next: (0, 0),
        }
    }

    /// The next [`ASKED_AT_ONCE`] pairs or what is left of them, paid for before they are listed,
    /// without those of one face with itself: collinear pieces swept as one line name the same
    /// walls. `None` past the last.
    fn next(
        &mut self,
        asks: &mut Asks<'_>,
        stop: &Stop,
    ) -> Result<Option<Vec<(FaceId, FaceId)>>, MakeError> {
        let (i, j) = self.next;
        let wide = self.of_b.len();
        let left = (self.of_a.len() - i).saturating_mul(wide) - j;
        if left == 0 {
            return Ok(None);
        }
        let block = left.min(ASKED_AT_ONCE);
        charge(asks, block as u64, stop)?;
        let rows = self.of_a.iter().enumerate().skip(i);
        let pairs = rows
            .flat_map(|(k, &f)| {
                let from = if k == i { j } else { 0 };
                self.of_b.iter().skip(from).map(move |&g| (f, g))
            })
            .take(block)
            .filter(|(f, g)| f != g)
            .map(|(f, g)| (f.min(g), f.max(g)))
            .collect();
        let at = j + block;
        self.next = (i + at / wide, at % wide);
        Ok(Some(pairs))
    }
}

/// What the crossing test finds of the pairs of walls `asked` in `body`, already paid for, and whether it decides
/// every one of them: each pair may take the share `asks` gives it on average, all of them
/// together what `asks` has left.
///
/// # Errors
///
/// [`Unsupported::CrossingWork`] where the balance of `asks`, not a pair's share, left one undecided;
/// [`MakeError::Stopped`].
fn asked_of(
    body: &Brep,
    asked: &[(FaceId, FaceId)],
    asks: &mut Asks<'_>,
    stop: &Stop,
) -> Result<(Vec<Finding>, bool), MakeError> {
    if asked.is_empty() {
        return Ok((Vec::new(), true));
    }
    let work = asks.pair.saturating_mul(asked.len() as u64);
    // the share is the same whatever is left, so its answer is too (row PF13345)
    let mut share = asks.budget.part(work);
    let found = scx_check::faces_cross_pairs(body, asked, &mut share, stop);
    let paid = asks.budget.charge(share.charged().min(work));
    match found {
        Err(CheckError::Cancelled) => Err(MakeError::Stopped(Stopped)),
        _ if paid.is_err() => {
            let limit = asks.budget.limit();
            let spent = Unsupported::CrossingWork(Exhausted { limit });
            Err(MakeError::Unsupported(spent))
        }
        Ok((found, undecided)) => Ok((found, undecided.is_empty())),
        // the work ran out
        Err(_) => Ok((Vec::new(), false)),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
    use scx_check::{Scope, check};
    use scx_mass::{RelAccuracy, volume};
    use scx_planar::Polycurve;

    use super::*;
    use crate::sweep::{cornered, ends};

    /// A stretch with no box is near every other: it is never dropped from what is asked.
    #[test]
    fn a_stretch_with_no_box_is_near_every_other() {
        let at = |x: f64| {
            Extent3d::from_corners(Point3::new(x, 0.0, 0.0), Point3::new(x + 1.0, 1.0, 1.0))
        };
        let near = Near::new(vec![at(0.0), at(10.0), None, at(0.5), at(20.0)]);
        let after: Vec<Vec<usize>> = (0..5).map(|i| near.after(i, 1e-5)).collect();
        assert_eq!(after, [vec![2, 3], vec![2], vec![3, 4], vec![], vec![]]);
    }

    /// The pairs of two pieces' faces are paid for a block at a time, before they are listed: with
    /// nothing to pay from none is, and a stop between two blocks ends them. A face with itself is
    /// paid for too, and left out.
    #[test]
    fn the_pairs_of_two_pieces_are_listed_as_they_are_paid_for() {
        let faces = |from: u32, n: u32| (from..from + n).map(FaceId::from_raw).collect::<Vec<_>>();
        let stop = Stop::new();
        let block = ASKED_AT_ONCE as u64;
        let (a, b) = (faces(0, 4096), faces(5000, 4096));
        for (limit, whole) in [(0, 0), (block - 1, 0), (3 * block + 1, 3)] {
            let mut budget = Budget::new(limit);
            let mut asks = Asks::new(&mut budget);
            let mut pairs = Pairs::of(&a, &b);
            for &first in a.iter().take(whole) {
                let got = pairs.next(&mut asks, &stop).unwrap().unwrap();
                assert_eq!(got.len(), ASKED_AT_ONCE);
                assert_eq!(got[0], (first, b[0]));
            }
            assert!(pairs.next(&mut asks, &stop).is_err(), "{limit}");
        }
        // every pair once, in order, whatever the lists' lengths, without a face with itself
        for (a, b) in [
            (faces(0, 90), faces(80, 100)),
            (faces(0, 1), faces(0, 1)),
            (faces(0, 0), faces(0, 3)),
            (faces(0, 5000), faces(2, 3)),
        ] {
            let mut budget = Budget::unlimited();
            let mut asks = Asks::new(&mut budget);
            let mut pairs = Pairs::of(&a, &b);
            let mut got = Vec::new();
            while let Some(some) = pairs.next(&mut asks, &stop).unwrap() {
                got.extend(some);
            }
            let want: Vec<_> = a
                .iter()
                .flat_map(|&f| b.iter().map(move |&g| (f.min(g), f.max(g))))
                .filter(|(f, g)| f != g)
                .collect();
            assert_eq!(got, want);
            assert_eq!(budget.used(), (a.len() * b.len()) as u64);
        }
        let mut budget = Budget::unlimited();
        let mut asks = Asks::new(&mut budget);
        let mut pairs = Pairs::of(&a, &b);
        assert!(pairs.next(&mut asks, &stop).unwrap().is_some());
        stop.set();
        let halted = pairs.next(&mut asks, &stop);
        assert!(matches!(halted, Err(MakeError::Stopped(_))));
        assert_eq!(budget.used(), block);
    }

    fn square(half: f64) -> Vec<Segment> {
        let at = [[-half, -half], [half, -half], [half, half], [-half, half]].map(Point2::from);
        (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect()
    }

    /// An exact section at `at`, its axes `ex` and z.
    fn section(at: Point3, ex: Vec3) -> Given {
        let place = Place {
            at,
            ex,
            ey: Vec3::Z,
            rigid: true,
        };
        Given { place, off: 0.0 }
    }

    /// A bar along x, its section's axes y and z, its centre line at `y`.
    fn bar(y: f64) -> Stretch {
        let place = |x: f64| section(Point3::new(x, y, 0.0), Vec3::Y);
        Stretch::straight(0, place(0.0), place(10.0))
    }

    /// Two bars side by side as far from the origin as rounding takes the gap between them: they
    /// are not said to be apart by more than they are.
    #[test]
    fn hulls_far_from_the_origin_are_not_shown_apart_by_rounding() {
        let far = f64::from(1_u32 << 31) * 8.0; // 2^34
        for (half, asked) in [(1.000_005_5, -1e-5), (0.999_998, 1e-5), (0.999_994, 1e-5)] {
            let segments = square(half);
            let drawn = Drawn::new(&segments);
            let gap = 2.0 - 2.0 * half;
            let near = bar(0.0).apart(&bar(2.0), &drawn, asked);
            assert_eq!(near, gap >= asked, "{half}");
            let said = bar(far).apart(&bar(far + 2.0), &drawn, asked);
            assert!(!said, "{half}");
        }
    }

    /// The same of the boxes, by which two stretches are looked up before their hulls are read:
    /// bars apart by a little less than the resolution are found wherever they lie, one with no
    /// box between them too, and bars farther apart than the rounding are not.
    #[test]
    fn boxes_far_from_the_origin_are_not_shown_apart_by_rounding() {
        let zone = 1e-5;
        let two_to_33 = f64::from(1_u32 << 31) * 4.0;
        for (at, half) in [
            (0.0, 0.999_995_1),
            (16384.0, 0.999_995_000_000_01),
            (two_to_33, 0.999_995_1),
        ] {
            let segments = square(half);
            let drawn = Drawn::new(&segments);
            let first = bar(at);
            let found = |y: f64| {
                let boxes = [first, bar(f64::INFINITY), bar(y)].map(|s| s.bounds(&drawn));
                assert!(boxes[1].is_none(), "{at}");
                Near::new(boxes.to_vec()).after(0, zone)
            };
            assert_eq!(found(at + 2.0), [1, 2], "{at}");
            assert!(!first.apart(&bar(at + 2.0), &drawn, zone), "{at}");
            let past = at + 2.0 + 2.0 * zone + 4.0 * first.rounding(&bar(at + 2.0), &drawn);
            assert_eq!(found(past), [1], "{at}");
            assert!(first.apart(&bar(past), &drawn, zone), "{at}");
        }
    }

    /// An arc's share of the rounding grows with the turns its sections were carried through and
    /// with its centre's distance, however often it is halved.
    #[test]
    fn a_halved_arc_carries_its_turns() {
        let segments = square(1.0);
        let drawn = Drawn::new(&segments);
        let start = section(Point3::ORIGIN, Vec3::Y);
        let axis = UnitVec3::Z;
        let arc = |r: f64| Stretch::arc(0, (start, 0), (Point3::new(0.0, r, 0.0), axis, 1.0));
        assert!(arc(1e6).share(&drawn) > 1e3 * arc(10.0).share(&drawn));
        let mut last = arc(10.0);
        for turns in 2..40 {
            last = last.halves().unwrap()[1];
            assert_eq!(last.turns, turns);
        }
    }

    /// The straight way on from an arc to a leaning mitre plane is as far off as the arc's end it
    /// goes on from: a bar beside it by a little less than the resolution is found by the boxes and
    /// not shown apart by the hulls, whether the end was carried in one turn or in two; one
    /// farther off than the rounding is not found.
    #[test]
    fn the_way_on_from_an_arc_is_as_far_off_as_its_end() {
        let (zone, angle) = (1e-5, 1.6);
        let segments = square(1.0);
        let drawn = Drawn::new(&segments);
        let beside = |y: f64| {
            let at = |x: f64| section(Point3::new(x, y, 0.0), Vec3::Y);
            Stretch::straight(0, at(0.5), at(10.0))
        };
        for (h, y) in [
            (16384.0, 2.000_010_000_000_455),
            (33_554_432.0, 2.000_010_000_931_322_6),
            (8_589_934_592.0, 2.000_010_238_418_579),
        ] {
            let centre = Point3::new(0.0, h, 0.0);
            let (sin, cos) = fmath::sin_cos(angle);
            let back = Rotation::about(UnitVec3::Z, -angle).apply(Vec3::Y);
            let start = section(Point3::new(-h * sin, h - h * cos, 0.0), back);
            let arc = |from: (Given, u32), angle: f64| {
                Stretch::arc(1, from, (centre, UnitVec3::Z, angle))
            };
            let whole = arc((start, 0), angle);
            let first = arc((start, 0), 0.5 * angle);
            let second = arc(first.ended(), 0.5 * angle);
            let at = whole.end.at;
            let t = Vec3::Z.cross(at - centre).normalized().unwrap().as_vec();
            let n = (Vec3::X - Vec3::Y).normalized().unwrap().as_vec();
            let station = Given {
                place: whole.end,
                off: 0.0,
            };
            // from the path's own end, and from the end carried in two parts
            for end in [station, second.ended().0] {
                let way = exit(&second, end, (t, at, n), &drawn);
                assert!(way.share(&drawn) > second.share(&drawn), "{h}");
                let found = |other: Stretch| {
                    let all = [other, first, second, way].map(|s| s.bounds(&drawn));
                    let near = Near::new(all.to_vec()).after(0, zone);
                    (near.contains(&3), way.apart(&other, &drawn, zone))
                };
                assert_eq!(found(beside(y)), (true, false), "{h}");
                let past = y + 2.0 * zone + 4.0 * way.rounding(&beside(y), &drawn);
                assert_eq!(found(beside(past)), (false, true), "{h}");
            }
        }
    }

    /// What a section is off by grows with the lean of the plane it is moved onto, and a stretch
    /// keeps the larger of its two ends'.
    #[test]
    fn a_leaning_plane_moves_a_section_by_more() {
        let segments = square(1.0);
        let drawn = Drawn::new(&segments);
        let from = Given {
            off: 1e-6,
            ..section(Point3::ORIGIN, Vec3::Y)
        };
        let mut before = from.off;
        for lean in [0.0, 1.0, 10.0, 1000.0] {
            let n = Vec3::new(1.0, lean, 0.0).normalized().unwrap().as_vec();
            let on = from.onto(Vec3::X, Point3::ORIGIN, n, &drawn);
            assert!(on.off > before && on.off >= lean * from.off, "{lean}");
            before = on.off;
            assert_eq!(
                Stretch::straight(0, from, on).off.to_bits(),
                on.off.to_bits()
            );
            assert_eq!(
                Stretch::straight(0, on, from).off.to_bits(),
                on.off.to_bits()
            );
        }
    }

    /// Square bars that touch themselves, wall on wall or end on wall, with whatever work the
    /// crossing test is given: a pair it does not decide is united too, so no wall is left
    /// inside the body.
    #[test]
    fn flat_legs_that_touch_are_one_block_undecided_too() {
        let doc = Document::default();
        let section = Region::new(square(1.0), Vec::new(), doc.resolution()).unwrap();
        let axis = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
        let (sin, cos) = fmath::sin_cos(0.7);
        let turned = |v: Vec3| v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos));
        let drawn = [Vec3::X, Vec3::Y, Vec3::Z];
        let placements = [
            (Point3::ORIGIN, drawn),
            (Point3::new(130.0, -70.0, 25.0), drawn.map(turned)),
        ];
        let back = [[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [10.0, 10.0]];
        let beside = ([&back[..], &[[10.0, 2.0], [0.0, 2.0]]].concat(), 232.0);
        // the last leg ends on the first one's wall, short of it or in it by less than the
        // resolution or just over
        let onto = [1.0, 1.0 - 9e-6, 1.0 + 9e-6, 1.0 - 11e-6, 1.0 + 11e-6].map(|d: f64| {
            let path = [&back[..], &[[10.0, d]]].concat();
            (path, 4.0 * (50.0 - d.max(1.0)))
        });
        for (drawing, want) in core::iter::once(beside).chain(onto) {
            for (at, [x, y, z]) in placements {
                let points: Vec<Point3> =
                    (drawing.iter().map(|p| at + x * p[0] + y * p[1])).collect();
                let pieces: Vec<Piece> = points
                    .windows(2)
                    .map(|w| Piece::Line {
                        from: w[0],
                        to: w[1],
                    })
                    .collect();
                let path = Path::new(&pieces, doc.resolution()).unwrap();
                let plane = Frame::new(at, x, z).unwrap();
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    for work in [0, 1, 4, 16, 64, 256, PAIR_WORK] {
                        let what = format!("{:?}, {at:?}, {proofs:?}, {work:?}", drawing.last());
                        let settings = Settings::new().with_proofs(proofs);
                        let (mut scratch, stop) = (Scratch::new(), Stop::new());
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let mut budget = Budget::unlimited();
                        let mut asks = Asks {
                            budget: &mut budget,
                            pair: work,
                        };
                        let res = doc.resolution();
                        let free = &mut |_| Ok(());
                        let cut =
                            cornered::takes_region(&section, &plane, &path, res, free).unwrap();
                        let made =
                            ends::legs(&section, &[], &plane, (&path, cut), &mut asks, &mut cx);
                        let body = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
                        let found = check(&body, &mut cx, Scope::Full).unwrap();
                        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                        let v = volume(
                            &body,
                            RelAccuracy::new(1e-9).unwrap(),
                            &mut Scratch::new(),
                            &mut Budget::unlimited(),
                            &stop,
                        );
                        let v = v.unwrap().value;
                        // ends taken for closed within the resolution move 4 mm² by that much
                        assert!((v - want).abs() <= 4.5e-5, "{what}: {v} for {want}");
                    }
                }
            }
        }
    }

    /// A sound sheet whose arc carries its leaning chain back is not refused where a pair of walls may
    /// take no work, and told as undecided; with its share it is decided.
    #[test]
    fn a_leaning_chain_carried_back_is_told_undecided() {
        let doc = Document::default();
        let slope = Segment::line(Point2::new(15.0, 0.0), Point2::new(18.0, 1.0));
        let chain = Polycurve::new(vec![slope], doc.resolution()).unwrap();
        let plane = Frame::new(
            Point3::ORIGIN,
            Vec3::new(1.0, -1.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
        )
        .unwrap();
        let joint = Point3::new(0.0, 10.0, 0.0);
        let pieces = [
            Piece::Line {
                from: Point3::ORIGIN,
                to: joint,
            },
            Piece::Arc {
                centre: Point3::new(10.0, 10.0, 0.0),
                axis: -UnitVec3::Z,
                start: joint,
                angle: core::f64::consts::FRAC_PI_4,
            },
        ];
        let path = Path::new(&pieces, doc.resolution()).unwrap();
        let frame = crate::PathFrame::Shaped(crate::Shape::PLAIN);
        let mut own = scx_brep::op::PlainCx::new();
        let made = crate::sweep_open(&chain, &plane, &path, &frame, &mut own.cx(&doc)).unwrap();
        let ask = |pair| {
            let mut budget = Budget::unlimited();
            let mut asks = Asks {
                budget: &mut budget,
                pair,
            };
            turned_back(&made, &[1], false, &mut asks, &Stop::new())
        };
        assert!(!ask(0).unwrap());
        assert!(ask(SHEET_PAIR_WORK).unwrap());
    }

    /// Every box looked at is paid for before it is read, whether it is near or not, and so is every wall
    /// handed on; the pairs held are never more than are asked at once. The lists stand for walls: the body has
    /// none of them, so each pair asked costs its two units alone.
    #[test]
    fn a_wall_is_looked_up_among_many_on_the_balance() {
        let doc = Document::default();
        let rise = Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 10.0, 0.0),
        };
        let side = Segment::line(Point2::new(1.0, 0.0), Point2::new(2.0, 1.0));
        let body = crate::sweep_open(
            &Polycurve::new(vec![side], doc.resolution()).unwrap(),
            &Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap(),
            &Path::new(&[rise], doc.resolution()).unwrap(),
            &crate::PathFrame::Shaped(crate::Shape::PLAIN),
            &mut scx_brep::op::PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let walls = |from: u32, n: u32| (from..from + n).map(FaceId::from_raw).collect::<Vec<_>>();
        let own = walls(1000, 1);
        let size = |x: (f64, f64), y: (f64, f64)| {
            Extent3d::from_corners(Point3::new(x.0, y.0, 0.0), Point3::new(x.1, y.1, 1.0))
        };
        let spent = |e: Result<_, MakeError>| {
            matches!(e, Err(MakeError::Unsupported(Unsupported::CrossingWork(_))))
        };
        for n in [64_u32, 1024, 4 * ASKED_AT_ONCE as u32] {
            let other = walls(1001, n);
            // a row of boxes above and below the one asked, none of them near, which no node tells
            let mut crowd: BTreeMap<_, _> = (other.iter().enumerate())
                .map(|(i, &f)| {
                    let (x, y) = (i as f64, if i % 2 == 0 { 0.1 } else { -0.2 });
                    (f, size((x, x + 1.0), (y, y + 0.1)))
                })
                .collect();
            crowd.insert(own[0], size((0.0, f64::from(n)), (-0.01, 0.01)));
            let mut bare = crowd.clone();
            bare.insert(own[0], None);
            for (boxes, met) in [(&crowd, 0), (&bare, u64::from(n))] {
                let ask = |limit: u64, stop: &Stop| {
                    let mut budget = Budget::new(limit);
                    let mut asks = Asks::of_sheet(&mut budget);
                    let told = sheet_crossing(&body, (&own, &other), boxes, &mut asks, stop);
                    (told, budget.used())
                };
                let (told, used) = ask(u64::MAX, &Stop::new());
                assert_eq!(told.unwrap(), Ok(true));
                let tree = u64::from(n) * (2 + u64::from(n.ilog2()));
                // every box and a node for some of them, or every wall and its pair's two units
                let least = if met == 0 { u64::from(n) } else { 3 * met };
                assert!(used > tree + least, "{n}: {used}");
                assert_eq!(ask(used, &Stop::new()).0.unwrap(), Ok(true));
                for short in [0, tree - 1, tree, tree + least / 2, used - 1] {
                    let (told, took) = ask(short, &Stop::new());
                    assert!(spent(told), "{n}: {short}");
                    assert!(took <= short + tree.max(1), "{n}: {short} {took}");
                }
                let stop = Stop::new();
                stop.set();
                let (told, took) = ask(u64::MAX, &stop);
                assert!(matches!(told, Err(MakeError::Stopped(_))));
                assert_eq!(took, 0);
            }
            // a wall with no box beside it: every other is handed on once, in order, and asked in parts
            let near = Near::new(other.iter().map(|f| crowd[f]).collect());
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut batch = Batch {
                body: &body,
                asks: &mut Asks::of_sheet(&mut budget),
                stop: &stop,
                asked: BTreeSet::new(),
                clear: true,
            };
            let mut seen = Vec::new();
            let end = near.meeting(None, &mut batch, |batch, k| {
                seen.push(k);
                let at = batch.add(own[0], other[k])?;
                assert!(batch.asked.len() < ASKED_AT_ONCE);
                Ok(at)
            });
            assert!(end.unwrap().is_none());
            assert_eq!(seen, (0..other.len()).collect::<Vec<_>>());
            assert_eq!(batch.asked.len(), other.len() % ASKED_AT_ONCE);
            // the stop set on the way ends the walk at the next wall
            let mut seen = 0;
            let end = near.meeting(None, &mut batch, |_, _| {
                seen += 1;
                stop.set();
                Ok(None::<Point3>)
            });
            assert!(matches!(end, Err(MakeError::Stopped(_))));
            assert_eq!(seen, 1);
        }
    }

    /// A sheet of `n` slopes in a row, all past the place where the arc after the line carries them
    /// back, and what its question takes: it grows with the chain, not with its square. The work told is
    /// the grant to ask it again on, and one unit less is too few; a stop set once the sheet is made
    /// ends it as a stop.
    #[test]
    fn a_long_leaning_chain_pays_for_what_is_read() {
        let doc = Document::default();
        let plane = Frame::new(
            Point3::ORIGIN,
            Vec3::new(1.0, -1.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
        )
        .unwrap();
        let joint = Point3::new(0.0, 10.0, 0.0);
        let pieces = [
            Piece::Line {
                from: Point3::ORIGIN,
                to: joint,
            },
            Piece::Arc {
                centre: Point3::new(10.0, 10.0, 0.0),
                axis: -UnitVec3::Z,
                start: joint,
                angle: core::f64::consts::FRAC_PI_4,
            },
        ];
        let path = Path::new(&pieces, doc.resolution()).unwrap();
        let frame = crate::PathFrame::Shaped(crate::Shape::PLAIN);
        let took = |n: usize| {
            // rising all the way, by turns more and less steeply: no two points at one height
            let at = |k: usize| {
                let bend = if k.is_multiple_of(2) { 0.0 } else { 0.2 };
                Point2::new(
                    15.0 + 3.0 * k as f64 / n as f64,
                    (k as f64 + bend) / n as f64,
                )
            };
            let lines = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
            let chain = Polycurve::new(lines, doc.resolution()).unwrap();
            let mut own = scx_brep::op::PlainCx::new();
            let made = crate::sweep_open(&chain, &plane, &path, &frame, &mut own.cx(&doc)).unwrap();
            let ask = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let told = turned_back(&made, &[1], false, &mut Asks::of_sheet(&mut budget), stop);
                (told, budget.used())
            };
            let (told, used) = ask(u64::MAX, &Stop::new());
            assert!(told.unwrap());
            let (told, again) = ask(used, &Stop::new());
            assert!(told.unwrap());
            assert_eq!(again, used);
            for short in [used - 1, used / 2, n as u64] {
                let e = ask(short, &Stop::new()).0;
                assert!(
                    matches!(e, Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))),
                    "{short}: {e:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            assert!(matches!(ask(u64::MAX, &stop).0, Err(MakeError::Stopped(_))));
            used
        };
        let (few, many) = (took(25), took(200));
        assert!(many < 10 * few, "{few} {many}");
    }
}
