// Written for solidcorex. Apache-2.0.
//! Which holes bound one flat face together (the pin's `cad_geom::flat_loop::holed_outlines`,
//! solidcore #37306): an outline and the loops straight inside it in its plane, a missing flat
//! face with holes. A loop inside a hole of that face is the outline of a face of its own (a pin
//! standing in a bore).
//!
//! The pin decides it on polygons sampled from the curves; here it is settled in the plane the face
//! is made on, the outline's, for all the loops that lie in it ([`Ask::settle`]):
//!
//! - **clear**: any two of them, an outline and a hole or two holes, are proved at least
//!   [`CLEAR`] zones apart in space ([`Curve::meetings`]). Each lies within a zone of the plane and
//!   its pcurve within a zone of it, so the bounds of the face neither cross nor touch. Each
//!   loop lying in some plane near the others is not enough: two loops a little above and a
//!   little below the outline's plane can miss each other in space and cross on it;
//! - **nested one way**: only then does a point say which way a whole loop lies. Points of the
//!   one are placed against the face the other bounds alone, by its pcurves' enclosures
//!   ([`FaceRecord::contains_uv`]), and every one that is placed must say the same.
//!
//! What is not settled so is not taken as outside: the loops it is about are one item, which
//! fails as [`PatchCause::Nesting`].

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeUse, FaceRecord, LoopRecord, ShellId, UseGeom, UvSide,
};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{Fail, PatchCause, Run, defect, off_plane, plane_of, sides_of};
use crate::error::RepairError;

/// The points tried along each side of a loop.
const TRIES: u32 = 4;

/// How far apart two loops of one face are proved, in zones: each loop's pcurve lies within one
/// of its edges, so two pcurves that meet belong to edges within two. Above it by enough for the
/// rounding of the distance.
const CLEAR: f64 = 2.01;

/// One hole to fill: a loop, and the loops inside it that bound the same flat face.
pub(super) struct Ring {
    pub outline: Vec<Run>,
    /// Each run as the face uses it: the other way round from the outline.
    pub holes: Vec<Vec<Run>>,
}

impl Ring {
    pub const fn alone(outline: Vec<Run>) -> Self {
        Self {
            outline,
            holes: Vec::new(),
        }
    }

    /// Every run, the outline's first.
    pub fn runs(&self) -> impl Iterator<Item = &Run> {
        self.outline.iter().chain(self.holes.iter().flatten())
    }
}

type Sides<'a> = Vec<(&'a Curve, Extent1d, Sense)>;

/// A loop on a plane of its own.
struct Flat<'a> {
    /// Its place in the loops given.
    item: usize,
    sides: Sides<'a>,
    /// Each side's box, `None` where it has none.
    boxes: Vec<Option<Extent3d>>,
    /// The box of them all.
    hull: Option<Extent3d>,
    /// Its plane, `z` such that the loop runs counter-clockwise.
    frame: Frame,
}

impl Flat<'_> {
    /// The points tried: [`TRIES`] along each side.
    fn tried(&self) -> impl Iterator<Item = Point3> {
        (0..TRIES).flat_map(move |k| {
            let f = f64::from(k) / f64::from(TRIES);
            self.sides
                .iter()
                .map(move |(c, over, _)| c.point(over.min() + (over.max() - over.min()) * f))
        })
    }
}

/// What a larger loop's plane says of a loop inside it that is not its own hole.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Expect {
    /// It bounds a face of its own.
    Outline,
    /// It is a hole of the loop at this item.
    HoleOf(usize),
}

/// What the plane of an outline says of the loops in it, by their place in the flat loops.
enum Settled {
    Nested {
        holes: Vec<usize>,
        deeper: Vec<(usize, Expect)>,
    },
    /// Not settled between the outline and these.
    Not(Vec<usize>),
    /// The outline itself lies inside this one, which is to be settled first.
    Within(usize),
}

/// How two loops proved clear of each other lie in a plane.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Way {
    /// The first inside the second.
    Inside,
    /// The second inside the first.
    Round,
    Apart,
}

/// The faces loops bound alone in one plane, by their place in the flat loops, each made when
/// first asked.
type Alone = BTreeMap<usize, FaceRecord>;

/// The body, and what the questions of one call are charged to.
struct Ask<'a, 'b> {
    body: &'a Brep,
    doc: Document,
    budget: &'b mut Budget,
    stop: &'b Stop,
    /// The body's draft the lone faces are made in, one at a time.
    draft: Option<Draft>,
}

/// `loops` with each flat loop's holes joined to it. The items come in the order of the lowest
/// place of any of their loops, which is that of the lowest edge as the loops are given.
pub(super) fn grouped(
    body: &Brep,
    loops: Vec<Result<Vec<Run>, PatchCause>>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Result<Ring, PatchCause>>, RepairError> {
    if loops.len() < 2 {
        return Ok(loops.into_iter().map(|l| l.map(Ring::alone)).collect());
    }
    let mut flats: Vec<Flat<'_>> = Vec::new();
    for (item, l) in loops.iter().enumerate() {
        // A loop that fails here fails again, and is told, when it is filled.
        if let Ok(runs) = l
            && let Some(f) = flat(body, item, runs, doc.resolution().zone().mm())?
        {
            flats.push(f);
        }
    }
    // Those with the larger boxes first, which is a guess: the boxes are not tight, so a loop
    // found inside one still to come has that one settled first.
    flats.sort_by(|a, b| {
        size(b)
            .total_cmp(&size(a))
            .then_with(|| a.item.cmp(&b.item))
    });
    let mut ask = Ask {
        body,
        doc,
        budget,
        stop,
        draft: None,
    };
    let mut plan = Plan::new(loops.len());
    let mut left: VecDeque<usize> = (0..flats.len()).collect();
    // Each outline settled, with every loop asked for in its plane; and each loop that waited,
    // with the one it waited for.
    let mut told: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut waited: BTreeSet<(usize, usize)> = BTreeSet::new();
    while let Some(k) = left.pop_front() {
        ask.poll()?;
        let Some(o) = flats.get(k).filter(|o| plan.is_free(o.item)) else {
            continue;
        };
        if let Some(Expect::HoleOf(outer)) = plan.expected(o.item) {
            plan.fail(&[o.item, outer], None);
            continue;
        }
        let mut mates = Vec::new();
        for (j, m) in flats.iter().enumerate() {
            ask.poll()?;
            if j == k || told.contains(&(j, k)) {
                continue;
            }
            if plan.is_free(m.item) && near(o.hull, m.hull, ask.reach()) && ask.lies_in(m, o.frame)
            {
                mates.push(j);
            }
        }
        if mates.is_empty() {
            continue;
        }
        let items = |of: &[usize]| -> Vec<usize> {
            let mates = of.iter().filter_map(|&j| flats.get(j));
            core::iter::once(o.item)
                .chain(mates.map(|m| m.item))
                .collect()
        };
        match ask.settle(&loops, &flats, k, &mates) {
            // That one comes next, then this one again. The two fail together where that one is
            // settled and did not have this one in its plane, or has waited for this one.
            Ok(Settled::Within(j)) => match left.iter().position(|&i| i == j) {
                Some(at) if waited.insert((k, j)) => {
                    left.remove(at);
                    left.push_front(k);
                    left.push_front(j);
                }
                _ => plan.fail(&items(&[j]), None),
            },
            // A loop settled as an outline before cannot be another's now.
            Ok(Settled::Nested { holes, .. }) if holes.iter().any(|j| !left.contains(j)) => {
                plan.fail(&items(&holes), None);
            }
            Ok(Settled::Nested { holes, deeper }) => {
                told.extend(mates.iter().map(|&j| (k, j)));
                for h in holes.iter().filter_map(|&j| flats.get(j)) {
                    let same = Vec3::from(h.frame.z()).dot(o.frame.z().into()) > 0.0;
                    plan.hole(h.item, same, o.item);
                }
                for (j, expect) in deeper {
                    if let Some(m) = flats.get(j) {
                        plan.expect(m.item, expect);
                    }
                }
            }
            Ok(Settled::Not(of)) => plan.fail(&items(&of), None),
            // Which of them would nest is not known.
            Err(Fail::Item(cause)) => plan.fail(&items(&mates), Some(cause)),
            Err(Fail::Error(e)) => return Err(e),
        }
    }
    Ok(plan.items(&loops))
}

/// What becomes of each loop, by its place in the loops given.
struct Plan {
    /// The outline each hole is in, and whether the two run the same way round.
    hole_of: Vec<Option<(usize, bool)>>,
    expect: Vec<Option<Expect>>,
    /// Loops that fail together, with a cause of their own where there is one.
    failed: Vec<(Vec<usize>, Option<PatchCause>)>,
}

impl Plan {
    fn new(n: usize) -> Self {
        Self {
            hole_of: vec![None; n],
            expect: vec![None; n],
            failed: Vec::new(),
        }
    }

    /// Whether loop `i` is no hole and has not failed.
    fn is_free(&self, i: usize) -> bool {
        self.hole_of.get(i).is_some_and(Option::is_none)
            && !self.failed.iter().any(|(of, _)| of.contains(&i))
    }

    fn expected(&self, i: usize) -> Option<Expect> {
        self.expect.get(i).copied().flatten()
    }

    fn fail(&mut self, of: &[usize], cause: Option<PatchCause>) {
        self.failed.push((of.to_vec(), cause));
    }

    /// Loop `i` is a hole of `outer`; it fails with it where another plane says otherwise.
    fn hole(&mut self, i: usize, same: bool, outer: usize) {
        if self.expected(i).is_some_and(|e| e != Expect::HoleOf(outer)) {
            self.fail(&[i, outer], None);
        }
        if let Some(h) = self.hole_of.get_mut(i) {
            *h = Some((outer, same));
        }
    }

    /// Loop `i` is to be as `e` says; it fails where another plane has said otherwise.
    fn expect(&mut self, i: usize, e: Expect) {
        if self.expected(i).is_some_and(|had| had != e) {
            self.fail(&[i], None);
        }
        if let Some(x) = self.expect.get_mut(i) {
            *x = Some(e);
        }
    }

    /// The items: each outline with its holes, and the loops that fail together as one.
    fn items(self, loops: &[Result<Vec<Run>, PatchCause>]) -> Vec<Result<Ring, PatchCause>> {
        // The lowest loop each is joined to.
        let mut set: Vec<usize> = (0..loops.len()).collect();
        let mut join = |a: usize, b: usize| {
            let (Some(&x), Some(&y)) = (set.get(a), set.get(b)) else {
                return;
            };
            for s in set.iter_mut().filter(|s| **s == x.max(y)) {
                *s = x.min(y);
            }
        };
        for (i, h) in self.hole_of.iter().enumerate() {
            if let Some((outer, _)) = *h {
                join(i, outer);
            }
        }
        for (of, _) in &self.failed {
            for pair in of.windows(2) {
                if let [a, b] = *pair {
                    join(a, b);
                }
            }
        }
        let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, &s) in set.iter().enumerate() {
            groups.entry(s).or_default().push(i);
        }
        groups
            .into_values()
            .map(|of| {
                let mut failed = self
                    .failed
                    .iter()
                    .filter(|(l, _)| l.iter().any(|i| of.contains(i)))
                    .peekable();
                if failed.peek().is_some() {
                    return Err(failed.find_map(|(_, c)| c.clone()).unwrap_or_else(|| {
                        let runs = of.iter().filter_map(|&i| loops.get(i)?.as_ref().ok());
                        PatchCause::Nesting {
                            edges: runs.flatten().map(|r| r.edge).collect(),
                        }
                    }));
                }
                self.ring(&of, loops)
            })
            .collect()
    }

    /// The outline among the loops `of`, with the others its holes.
    fn ring(
        &self,
        of: &[usize],
        loops: &[Result<Vec<Run>, PatchCause>],
    ) -> Result<Ring, PatchCause> {
        let mut ring = Ring::alone(Vec::new());
        for &i in of {
            let Some(l) = loops.get(i) else { continue };
            let runs = l.as_ref().map_err(Clone::clone)?;
            match self.hole_of.get(i).copied().flatten() {
                Some((_, true)) => ring.holes.push(reversed(runs)),
                Some((_, false)) => ring.holes.push(runs.clone()),
                None => ring.outline.clone_from(runs),
            }
        }
        Ok(ring)
    }
}

/// Loop `item` with its plane and boxes; `None` where it lies on no plane.
fn flat<'a>(
    body: &'a Brep,
    item: usize,
    runs: &[Run],
    zone: f64,
) -> Result<Option<Flat<'a>>, RepairError> {
    let sides = match sides_of(body, runs) {
        Ok(sides) => sides,
        Err(Fail::Item(_)) => return Ok(None),
        Err(Fail::Error(e)) => return Err(e),
    };
    let Some(frame) = plane_of(&sides, zone) else {
        return Ok(None);
    };
    let boxes: Vec<Option<Extent3d>> = runs
        .iter()
        .map(|r| body.edge(r.edge).and_then(scx_brep::Edge::curve_box))
        .collect();
    let hull = boxes
        .iter()
        .copied()
        .collect::<Option<Vec<_>>>()
        .and_then(|b| b.into_iter().reduce(Extent3d::union));
    Ok(Some(Flat {
        item,
        sides,
        boxes,
        hull,
        frame,
    }))
}

/// The diagonal of the loop's box; a loop with none comes first.
fn size(f: &Flat<'_>) -> f64 {
    f.hull
        .map_or(f64::INFINITY, |b| (b.max() - b.min()).length())
}

/// Whether a point of `a` may lie within `reach` of one of `b`.
fn near(a: Option<Extent3d>, b: Option<Extent3d>, reach: f64) -> bool {
    axes(a, b).is_none_or(|mut k| k.all(|([a, b], [c, d])| a - reach <= d && c - reach <= b))
}

/// Whether one of the points tried on `inner` is past the box of `outer`, so that it is not
/// inside. Not so of their boxes: `inner`'s may reach past its loop.
fn pokes_out(inner: &Flat<'_>, outer: &Flat<'_>, reach: f64) -> bool {
    inner
        .tried()
        .any(|p| !near(Extent3d::from_point(p), outer.hull, reach))
}

/// The two boxes' ranges, axis by axis.
fn axes(
    a: Option<Extent3d>,
    b: Option<Extent3d>,
) -> Option<impl Iterator<Item = ([f64; 2], [f64; 2])>> {
    let of = |b: Extent3d| {
        [
            [b.x_min(), b.x_max()],
            [b.y_min(), b.y_max()],
            [b.z_min(), b.z_max()],
        ]
    };
    Some(of(a?).into_iter().zip(of(b?)))
}

const fn exhausted() -> RepairError {
    // No item has been started.
    RepairError::Exhausted { item: 0, work: 0 }
}

impl Ask<'_, '_> {
    /// One step of a loop: the stop asked, and the step charged.
    fn poll(&mut self) -> Result<(), RepairError> {
        self.stop.check().map_err(|_| RepairError::Cancelled)?;
        self.budget.charge(1).map_err(|_| exhausted())
    }

    /// The distance (mm) two loops of one face are proved to keep.
    fn reach(&self) -> f64 {
        CLEAR * self.doc.resolution().zone().mm()
    }

    /// Whether the loop is certified within the zone of the plane of `frame`.
    fn lies_in(&self, l: &Flat<'_>, frame: Frame) -> bool {
        let zone = self.doc.resolution().zone().mm();
        let (at, z): (Point3, Vec3) = (frame.origin(), frame.z().into());
        l.sides
            .iter()
            .all(|(c, over, _)| off_plane(c, *over, at, z).is_some_and(|d| d <= zone))
    }

    /// Which of `mates`, loops in the plane of loop `k`, are its holes, each held to it and to
    /// every other inside it.
    fn settle(
        &mut self,
        loops: &[Result<Vec<Run>, PatchCause>],
        flats: &[Flat<'_>],
        k: usize,
        mates: &[usize],
    ) -> Result<Settled, Fail> {
        let frame = flats.get(k).ok_or_else(defect)?.frame;
        let mut alone = Alone::new();
        let mut unsettled: Vec<usize> = Vec::new();
        let mut inside: Vec<usize> = Vec::new();
        for &j in mates {
            match self.way(loops, flats, [j, k], frame, &mut alone)? {
                Some(Way::Inside) => inside.push(j),
                Some(Way::Round) => return Ok(Settled::Within(j)),
                Some(Way::Apart) => {}
                None => unsettled.push(j),
            }
        }
        // The loops round each loop inside.
        let mut round: BTreeMap<usize, Vec<usize>> =
            inside.iter().map(|&j| (j, Vec::new())).collect();
        for (x, &a) in inside.iter().enumerate() {
            for &b in inside.iter().skip(x + 1) {
                let (inner, outer) = match self.way(loops, flats, [a, b], frame, &mut alone)? {
                    Some(Way::Inside) => (a, b),
                    Some(Way::Round) => (b, a),
                    Some(Way::Apart) => continue,
                    None => {
                        unsettled.push(b);
                        continue;
                    }
                };
                round.entry(inner).or_default().push(outer);
            }
        }
        // Nested one way: from the outermost in, what is round a loop is what is round the
        // innermost of them, and it.
        let depth: BTreeMap<usize, usize> = round.iter().map(|(&j, r)| (j, r.len())).collect();
        for r in round.values_mut() {
            r.sort_by_key(|j| (depth.get(j).copied(), *j));
        }
        let chained = round.values().all(|r| match r.split_last() {
            Some((last, rest)) => round.get(last).is_some_and(|l| l == rest),
            None => true,
        });
        if !unsettled.is_empty() || !chained {
            unsettled.extend(inside);
            unsettled.sort_unstable();
            unsettled.dedup();
            return Ok(Settled::Not(unsettled));
        }
        let mut holes = Vec::new();
        let mut deeper = Vec::new();
        for (&j, round) in &round {
            match round.last() {
                None => holes.push(j),
                Some(_) if round.len() % 2 == 1 => deeper.push((j, Expect::Outline)),
                Some(&last) => {
                    let outer = flats.get(last).ok_or_else(defect)?;
                    deeper.push((j, Expect::HoleOf(outer.item)));
                }
            }
        }
        Ok(Settled::Nested { holes, deeper })
    }

    /// How the first of two loops lies to the second in the plane of `frame`, both within its
    /// zone; `None` where that is not settled.
    fn way(
        &mut self,
        loops: &[Result<Vec<Run>, PatchCause>],
        flats: &[Flat<'_>],
        [i, j]: [usize; 2],
        frame: Frame,
        alone: &mut Alone,
    ) -> Result<Option<Way>, Fail> {
        self.poll().map_err(Fail::Error)?;
        let (Some(a), Some(b)) = (flats.get(i), flats.get(j)) else {
            return Err(defect());
        };
        if !near(a.hull, b.hull, self.reach()) {
            return Ok(Some(Way::Apart));
        }
        if !self.clear(a, b)? {
            return Ok(None);
        }
        for (inner, outer, way) in [(i, j, Way::Inside), (j, i, Way::Round)] {
            match self.lies(loops, flats, [inner, outer], frame, alone)? {
                Some(true) => return Ok(Some(way)),
                Some(false) => {}
                None => return Ok(None),
            }
        }
        Ok(Some(Way::Apart))
    }

    /// Whether loop `inner` lies inside loop `outer` in the plane of `frame`, the two proved
    /// clear of each other; `None` where no point tried is placed, or two are placed otherwise.
    fn lies(
        &mut self,
        loops: &[Result<Vec<Run>, PatchCause>],
        flats: &[Flat<'_>],
        [inner, outer]: [usize; 2],
        frame: Frame,
        alone: &mut Alone,
    ) -> Result<Option<bool>, Fail> {
        let (Some(i), Some(o)) = (flats.get(inner), flats.get(outer)) else {
            return Err(defect());
        };
        if pokes_out(i, o, self.reach()) {
            return Ok(Some(false));
        }
        if let Entry::Vacant(slot) = alone.entry(outer) {
            let Some(Ok(runs)) = loops.get(o.item) else {
                return Err(defect());
            };
            let same = Vec3::from(o.frame.z()).dot(frame.z().into()) > 0.0;
            let runs = if same { runs.clone() } else { reversed(runs) };
            slot.insert(self.face_of(&runs, frame)?);
        }
        let face = alone.get(&outer).ok_or_else(defect)?;
        // The loops keep clear of each other, so every point that is placed says the same; one
        // that does not would leave it unsettled.
        let mut said = None;
        for p in i.tried() {
            let p = frame.to_local(p);
            let side = match face.contains_uv(Point2::new(p.x, p.y)) {
                Some(UvSide::Inside) => true,
                Some(UvSide::Outside) => false,
                _ => continue,
            };
            if said.is_some_and(|s| s != side) {
                return Ok(None);
            }
            said = Some(side);
        }
        Ok(said)
    }

    /// Whether the two loops are proved to keep [`Ask::reach`] apart.
    fn clear(&mut self, a: &Flat<'_>, b: &Flat<'_>) -> Result<bool, Fail> {
        let reach = self.reach();
        for ((c, over, _), at) in a.sides.iter().zip(&a.boxes) {
            for ((d, other, _), by) in b.sides.iter().zip(&b.boxes) {
                self.poll().map_err(Fail::Error)?;
                if !near(*at, *by, reach) {
                    continue;
                }
                match c.meetings(*over, d, *other, reach, self.budget, self.stop) {
                    Ok(m) if m.proved && m.meets.is_empty() => {}
                    Err(CurveError::Exhausted(_)) => return Err(Fail::Error(exhausted())),
                    Err(CurveError::Stopped) => return Err(Fail::Error(RepairError::Cancelled)),
                    // They meet, or it cannot be told.
                    Ok(_) | Err(_) => return Ok(false),
                }
            }
        }
        Ok(true)
    }

    /// The plane face `runs` bound alone.
    fn face_of(&mut self, runs: &[Run], frame: Frame) -> Result<FaceRecord, Fail> {
        let body = self.body;
        let t = self.draft.get_or_insert_with(|| body.edit());
        let first = runs.first().ok_or_else(defect)?;
        let around = body
            .edge(first.edge)
            .and_then(|e| e.fins().next())
            .ok_or_else(defect)?
            .face;
        let sides = body.face(around).ok_or_else(defect)?.record().sides;
        let face = t
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(frame)),
                sides,
                vec![uses(runs)],
            ))
            .map_err(|_| defect())?;
        let zone = self.doc.resolution().zone();
        let written = t.write_pcurves_projecting(face, &self.doc, zone, self.budget, self.stop);
        let record = t.remove_face(face).ok_or_else(defect)?;
        match written {
            Ok(_) => Ok(record),
            Err(cause) if cause.kind() == ErrorKind::Exhausted => Err(Fail::Error(exhausted())),
            Err(cause) => {
                let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
                Err(super::pcurve_fail(self.stop, &edges, cause))
            }
        }
    }
}

/// The loop run the other way.
fn reversed(runs: &[Run]) -> Vec<Run> {
    runs.iter()
        .rev()
        .map(|r| Run {
            edge: r.edge,
            sense: r.sense.reversed(),
            start: r.end,
            end: r.start,
        })
        .collect()
}

/// `runs` as a loop, each pcurve a placeholder the writer replaces.
pub(super) fn uses(runs: &[Run]) -> LoopRecord {
    LoopRecord::new(
        runs.iter()
            .map(|r| EdgeUse::new(r.edge, r.sense, UseGeom::Point(Point2::new(0.0, 0.0))))
            .collect(),
    )
}

/// The shells round each of `holes` made one with the outline's `into`: the face joins them.
pub(super) fn join_shells(t: &mut Draft, holes: &[Vec<Run>], into: ShellId) -> Result<(), Fail> {
    for run in holes.iter().filter_map(|h| h.first()) {
        // As the draft has it: a shell an earlier face joined is gone.
        let face = t
            .edge(run.edge)
            .and_then(|e| e.fins().next())
            .ok_or_else(defect)?
            .face;
        let [gone, other] = t.face(face).ok_or_else(defect)?.record().sides;
        // An open edge's face has one shell on both sides.
        if gone == into || gone != other {
            continue;
        }
        let faces: Vec<_> = t
            .faces()
            .filter(|f| f.record().sides.contains(&gone))
            .map(scx_brep::Face::id)
            .collect();
        for f in faces {
            let sides = &mut t.face_mut(f).ok_or_else(defect)?.sides;
            *sides = sides.map(|s| if s == gone { into } else { s });
        }
        let rec = t.remove_shell(gone).ok_or_else(defect)?;
        let keep = t.shell_mut(into).ok_or_else(defect)?;
        keep.wires.extend(rec.wires);
        keep.lone_vertices.extend(rec.lone_vertices);
    }
    Ok(())
}
