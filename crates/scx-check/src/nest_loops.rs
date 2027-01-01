// Written for solidcorex. Apache-2.0.
//! A face's inner loops nested inside its outer loop and outside each other: the pin's
//! `AssertValid` face test 37 (`sm_AssertTestFace37`, `topology/face/p4.rs`
//! `assert_test_face37`). [`run`] lists each inner loop that fails as
//! [`Finding::LoopNotNested`].
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `assert_test_face37`: the first loop is the outer one; each other loop's sample point must lie inside it and inside no other inner loop | [`run`], every scope (the pin runs it at every validity level with geometry) |
//! | `loop_sample_uv_point`: the uv point at the middle of the loop's first edge use that evaluates | [`sample`]: the middle of the first use with a pcurve |
//! | `SmLoop::ContainsUVPoint` to the face tolerance mapped to uv | [`FaceRecord::contains_uv`] of a record of that one loop: certified, [`UvSide::Near`] where the enclosures cannot part the point from the loop |
//! | the winding hull that skips a loop which cannot hold the point (not upstream) | the first few [`FaceRecord::winding_box_of_lifts`] enclosures directly, then a [`BoxTree`] over the rest; on a periodic surface asked of the sample's [`lifts`] |
//!
//! **The outer loop.** An scx face lists its outer loop first when it has one: the first loop
//! runs counter-clockwise in uv ([`LoopRecord::is_outer`]). A face whose loops are all holes
//! (a sphere or torus face with holes, the region holes in the whole domain) has no outer
//! loop to lie in; its loops are each asked only to lie outside every other.
//!
//! **Inside a loop.** A one-loop record's region is the loop's inside where the loop runs
//! counter-clockwise, and the rest of the domain where it runs clockwise (a hole). So a
//! point lies within a loop where that record answers [`UvSide::Inside`] for a
//! counter-clockwise loop and [`UvSide::Outside`] for a clockwise one.
//!
//! **What fails.** An inner loop whose sample is not inside the outer loop (outside it, or
//! [`UvSide::Near`] it: on its boundary, as the pin fails `OnBoundary`), or is within
//! another inner loop. As in the pin, a loop with no sample (all its uses points), a loop
//! whose turning does not show and a containment the enclosures leave open pass.
//!
//! **After an edit** ([`Edited`]) a loop is asked against another only where the edit made or changed one of the
//! two: the answer reads those two alone. What the base had is not listed again, so a loop within an older
//! one and a new one is listed for the new one. [`unnested_since`] reads no loop that no question is about.
//!
//! The work charged is one unit per containment asked, and one per [`LOOKS`] boxes looked at to
//! find whom to ask: those of the index as it is built, and each the search passes, hit or miss.
//! Each is paid before it is done, and the stop is asked with it. [`loops_unnested_paid`] pays for
//! reading the loops too: their uses, their splines' poles and every enclosure of a part of them.

use core::cell::OnceCell;
use core::ops::ControlFlow;

use scx_algo::box_tree::BoxTree;
use scx_brep::{Brep, Face, FaceRecord, LoopRecord, PaidRegion, UseGeom, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;

use crate::edited::{Changed, Edited};
use crate::error::CheckError;
use crate::findings::Finding;

#[cfg(test)]
mod tests;

/// The inner loops of the body's faces that are not nested, by face id and loop index: with `edit`, against
/// the loops it made or changed, and those loops against all.
pub(crate) fn run(
    body: &Brep,
    edit: Option<&Edited<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let mut out = Vec::new();
    // perf: a face the edit left alone is not looked at
    let faces: Vec<Face<'_>> = edit.map_or_else(
        || body.faces().collect(),
        |e| e.faces().iter().filter_map(|&f| body.face(f)).collect(),
    );
    for face in faces {
        if face.record().loops.len() < 2 {
            continue;
        }
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let pay = |work: Work| {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            budget
                .charge(work.units())
                .map_err(|e| CheckError::Exhausted { limit: e.limit })
        };
        let failed = match edit.map_or(Changed::Face, |e| e.of(face.id())) {
            Changed::No => continue,
            Changed::Loops(fresh) => unnested_since(face.record(), fresh, pay)?,
            Changed::Face => unnested_paid(face.record(), whole, pay, |_| {})?,
        };
        out.extend(failed.into_iter().map(|f| Finding::LoopNotNested {
            face: face.id(),
            inner: f.inner,
            within: f.within,
        }));
    }
    Ok(out)
}

/// Whether `face`'s loops are proved to bound no region of its surface: an inner loop lies
/// outside the outer one, or within another inner loop. [`check`](crate::check) also lists an
/// inner loop whose sample lies on the outer one ([`UvSide::Near`]); that is no proof, and is
/// not counted here.
#[must_use]
pub fn loops_unnested(face: Face<'_>) -> bool {
    let read = unnested(face.record(), |_| Ok::<(), core::convert::Infallible>(()));
    let Ok(failed) = read;
    failed.iter().any(|f| f.side != UvSide::Near)
}

/// [`loops_unnested`] on a budget: every step is paid for before it is done, the stop asked with it,
/// the reading of the loops too, each before it is copied. A loop of which one step alone would take some
/// milliseconds is not read ([`PaidRegion`]), and nothing is proved of it.
///
/// # Errors
///
/// [`CheckError::Exhausted`] and [`CheckError::Cancelled`].
pub fn loops_unnested_paid(
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    let pay = |work: Work| {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(work.units())
            .map_err(|e| CheckError::Exhausted { limit: e.limit })
    };
    let failed = unnested_paid(face.record(), PaidAlone::of, pay, |_| {})?;
    Ok(failed.iter().any(|f| f.side != UvSide::Near))
}

/// An inner loop that is not nested.
#[derive(Debug, PartialEq, Eq)]
struct Failed {
    inner: usize,
    /// The other inner loop it lies within; `None` where it fails against the outer loop.
    within: Option<usize>,
    /// Where its sample lies against the loop it fails.
    side: UvSide,
}

/// Work about to be done.
#[derive(Debug, Clone, Copy)]
enum Work {
    /// One containment.
    Ask,
    /// This many times [`LOOKS`] boxes looked at.
    Look(u64),
    /// This many units of reading a loop, or a point against it ([`PaidRegion::read`]).
    Read(u64),
}

impl Work {
    const fn units(self) -> u64 {
        match self {
            Self::Ask => 1,
            Self::Look(n) | Self::Read(n) => n,
        }
    }
}

/// The boxes looked at for one unit of work.
const LOOKS: u64 = 64;

/// The boxes looked at so far, paid for a unit at a time.
struct Looks(u64);

impl Looks {
    /// `more` boxes are about to be looked at: `pay` is asked before the first of each unit.
    fn pay<E>(&mut self, more: u64, pay: &mut impl FnMut(Work) -> Result<(), E>) -> Result<(), E> {
        let paid = self.0.div_ceil(LOOKS);
        self.0 += more;
        match self.0.div_ceil(LOOKS) - paid {
            0 => Ok(()),
            units => pay(Work::Look(units)),
        }
    }
}

/// The inner loops of the face record `rec` that are not nested (module docs), `charge` asked
/// for each containment alone.
fn unnested<E>(
    rec: &FaceRecord,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<Failed>, E> {
    let asked = |work| match work {
        Work::Ask => charge(1),
        Work::Look(_) | Work::Read(_) => Ok(()),
    };
    unnested_paid(rec, whole, asked, |_| {})
}

/// Read up to one leaf's worth of boxes in loop order before asking for all the other
/// overlaps. A large hole listed first can contain every later sample.
const PREFIX: usize = 4;

/// As [`unnested`], `pay` asked for all the work, and `queried` told how many hits each search of
/// the index collected. Each loop is read by `read`.
fn unnested_paid<E, L: Lone, P: FnMut(Work) -> Result<(), E>>(
    rec: &FaceRecord,
    read: impl Fn(&FaceRecord, &LoopRecord, &mut P) -> Result<L, E>,
    mut pay: P,
    mut queried: impl FnMut(usize),
) -> Result<Vec<Failed>, E> {
    let mut out = Vec::new();
    if rec.loops.len() < 2 {
        return Ok(out);
    }
    let alone: Vec<L> = (rec.loops.iter())
        .map(|lp| read(rec, lp, &mut pay))
        .collect::<Result<_, E>>()?;
    // the outer loop, when the face has one: the first, turning counter-clockwise
    let outer = alone.first().filter(|a| a.ccw() == Some(true));
    let first_inner = usize::from(outer.is_some());
    let mut looks = Looks(0);
    // Keep the full scan if even one loop lacks an enclosure.
    let index = if alone.len() - first_inner > 1 {
        let mut boxes = Some(Vec::with_capacity(alone.len() - first_inner));
        for a in alone.iter().skip(first_inner) {
            looks.pay(1, &mut pay)?;
            boxes = boxes.zip(a.hull()).map(|(mut all, b)| {
                all.push(b);
                all
            });
            if boxes.is_none() {
                break;
            }
        }
        match boxes {
            Some(boxes) => {
                let all = boxes.iter().copied().reduce(Extent2d::union);
                let (prefix, rest) = boxes.split_at(PREFIX.min(boxes.len()));
                // the tree sorts its boxes: a look at each for every level
                let levels = u64::from(rest.len().checked_ilog2().unwrap_or(0));
                looks.pay(rest.len() as u64 * levels, &mut pay)?;
                all.map(|all| (prefix.to_vec(), BoxTree::new(rest), all))
            }
            None => None,
        }
    } else {
        None
    };
    let domain = rec.surface.domain();
    let mut hits = Vec::new();
    for (inner, lp) in rec.loops.iter().enumerate().skip(first_inner) {
        let Some(p) = sample(lp) else {
            continue;
        };
        if let Some(o) = outer {
            pay(Work::Ask)?;
            if let Some(side @ (UvSide::Outside | UvSide::Near)) = o.holds(p, &mut pay)? {
                out.push(Failed {
                    inner,
                    within: None,
                    side,
                });
                continue;
            }
        }
        // Outside the domain a clockwise record answers Outside before testing winding,
        // which holds() reverses to Inside. There we must still ask every candidate.
        let within = if let Some((prefix, tree, all)) = &index
            && domain.u.holds(p.x)
            && domain.v.holds(p.y)
            && let Some(at) = lifts([domain.u, domain.v], p, all)
        {
            // Both searches include touching boxes. Only collect and sort the remaining
            // hits if the first boxes yield no container.
            looks.pay((prefix.len() * at.len()) as u64, &mut pay)?;
            let early = prefix
                .iter()
                .enumerate()
                .filter_map(|(i, b)| holds_any(b, &at).then_some(first_inner + i));
            let found = first_holding(&alone, early, inner, p, &mut pay)?;
            if found.is_some() || tree.is_empty() {
                found
            } else {
                collect(tree, &at, &mut hits, &mut looks, &mut pay)?;
                queried(hits.len());
                let indices = hits.iter().map(|&i| first_inner + prefix.len() + i);
                first_holding(&alone, indices, inner, p, &mut pay)?
            }
        } else {
            first_holding(&alone, first_inner..alone.len(), inner, p, &mut pay)?
        };
        if within.is_some() {
            out.push(Failed {
                inner,
                within,
                side: UvSide::Inside,
            });
        }
    }
    Ok(out)
}

/// The boxes up to which each is looked at for a sample; over more a [`BoxTree`] is built.
const FEW: usize = 32;

/// The inner loops of `rec` that are not nested, of the questions about a loop marked in `fresh`, by index: a
/// marked one against the outer loop and every other, any other against the marked ones alone. Each is listed
/// for the outer loop, or else for the first that holds it of those it is asked against.
///
/// perf: a loop is read ([`Alone::of`], the dear part) only where it is asked about: a box kept with the face
/// ([`FaceRecord::kept_loop_box`]) tells which can hold a sample, and which samples a changed loop can hold.
fn unnested_since<E>(
    rec: &FaceRecord,
    fresh: &[bool],
    mut pay: impl FnMut(Work) -> Result<(), E>,
) -> Result<Vec<Failed>, E> {
    let mut out = Vec::new();
    let is_fresh = |k: usize| fresh.get(k) != Some(&false);
    if !(0..rec.loops.len()).any(is_fresh) {
        return Ok(out);
    }
    let cells: Vec<OnceCell<Alone>> = rec.loops.iter().map(|_| OnceCell::new()).collect();
    let read = |k: usize| {
        let (cell, lp) = (cells.get(k)?, rec.loops.get(k)?);
        Some(cell.get_or_init(|| Alone::of(rec, lp)))
    };
    let outer = read(0).filter(|a| a.ccw() == Some(true));
    let first_inner = usize::from(outer.is_some());
    let mut looks = Looks(0);
    // Of each inner loop; one with none is asked about every sample.
    let mut boxes: Vec<Option<Extent2d>> = Vec::with_capacity(rec.loops.len());
    for k in first_inner..rec.loops.len() {
        looks.pay(1, &mut pay)?;
        boxes.push(rec.kept_loop_box(k).or_else(|| read(k)?.hull()));
    }
    let inner = || (first_inner..).zip(boxes.iter().copied());
    let changed = Boxes::new(inner().filter(|(k, _)| is_fresh(*k)), &mut looks, &mut pay)?;
    // looked at for a changed loop alone
    let every = if changed.is_empty() {
        None
    } else {
        Some(Boxes::new(inner(), &mut looks, &mut pay)?)
    };
    let domain = rec.surface.domain();
    let mut hits = Vec::new();
    for (inner, lp) in rec.loops.iter().enumerate().skip(first_inner) {
        let mine = is_fresh(inner);
        let against = if mine { every.as_ref() } else { Some(&changed) };
        let outer = outer.filter(|_| mine || is_fresh(0));
        if outer.is_none() && against.is_none_or(Boxes::is_empty) {
            continue;
        }
        let Some(p) = sample(lp) else {
            continue;
        };
        if let Some(o) = outer {
            pay(Work::Ask)?;
            if let Some(side @ (UvSide::Outside | UvSide::Near)) = o.holds(p, &mut pay)? {
                out.push(Failed {
                    inner,
                    within: None,
                    side,
                });
                continue;
            }
        }
        let Some(against) = against else {
            continue;
        };
        against.holding(p, [domain.u, domain.v], &mut hits, &mut looks, &mut pay)?;
        for &j in hits.iter().filter(|j| **j != inner) {
            let Some(other) = read(j) else {
                continue;
            };
            pay(Work::Ask)?;
            if other.holds(p, &mut pay)? == Some(UvSide::Inside) {
                out.push(Failed {
                    inner,
                    within: Some(j),
                    side: UvSide::Inside,
                });
                break;
            }
        }
    }
    Ok(out)
}

/// Some of a face's loops by their boxes.
struct Boxes {
    /// The loops with a box, in order, and it.
    at: Vec<usize>,
    placed: Vec<Extent2d>,
    /// The loops with none.
    unplaced: Vec<usize>,
    /// The hull of the boxes.
    all: Option<Extent2d>,
    /// Over more than [`FEW`] boxes.
    tree: Option<BoxTree<Extent2d>>,
}

impl Boxes {
    /// The index of `loops`, each box looked at and the tree built once it is paid for.
    fn new<E>(
        loops: impl Iterator<Item = (usize, Option<Extent2d>)>,
        looks: &mut Looks,
        pay: &mut impl FnMut(Work) -> Result<(), E>,
    ) -> Result<Self, E> {
        let (mut at, mut placed, mut unplaced) = (Vec::new(), Vec::new(), Vec::new());
        for (k, b) in loops {
            looks.pay(1, pay)?;
            if let Some(b) = b {
                at.push(k);
                placed.push(b);
            } else {
                unplaced.push(k);
            }
        }
        let tree = if placed.len() > FEW {
            // the tree sorts its boxes: a look at each for every level
            let levels = u64::from(placed.len().checked_ilog2().unwrap_or(0));
            looks.pay(placed.len() as u64 * levels, pay)?;
            Some(BoxTree::new(&placed))
        } else {
            None
        };
        Ok(Self {
            all: placed.iter().copied().reduce(Extent2d::union),
            tree,
            at,
            placed,
            unplaced,
        })
    }

    const fn is_empty(&self) -> bool {
        self.at.is_empty() && self.unplaced.is_empty()
    }

    /// `hits` becomes the loops that can hold `p`, in order: all of them where a box does not tell, as for a
    /// sample outside the domain ([`unnested_paid`]).
    fn holding<E>(
        &self,
        p: Point2,
        domain: [ParamDomain; 2],
        hits: &mut Vec<usize>,
        looks: &mut Looks,
        pay: &mut impl FnMut(Work) -> Result<(), E>,
    ) -> Result<(), E> {
        hits.clear();
        let [u, v] = domain;
        let told = u.holds(p.x) && v.holds(p.y);
        let lifts = (self.all.filter(|_| told)).and_then(|all| lifts(domain, p, &all));
        match (lifts, &self.tree) {
            (None, _) => hits.extend(&self.at),
            (Some(lifts), Some(tree)) => {
                collect(tree, &lifts, hits, looks, pay)?;
                for hit in hits.iter_mut() {
                    *hit = self.at.get(*hit).copied().unwrap_or(usize::MAX);
                }
            }
            (Some(lifts), None) => {
                looks.pay((self.placed.len() * lifts.len()) as u64, pay)?;
                let holds = self.at.iter().zip(&self.placed);
                hits.extend(holds.filter(|(_, b)| holds_any(b, &lifts)).map(|(k, _)| k));
            }
        }
        if !self.unplaced.is_empty() {
            hits.extend(&self.unplaced);
            hits.sort_unstable();
        }
        Ok(())
    }
}

/// The most lifts of a sample looked for: past them every loop is asked.
const MOST_LIFTS: f64 = 64.0;

/// The places of `p`, moved by whole periods along the directions `along` that have one, that can
/// lie in the box `all`, each a box as wide as the rounding of its move: `p` alone where neither
/// direction repeats, and `None` where they are too many to list.
fn lifts(along: [ParamDomain; 2], p: Point2, all: &Extent2d) -> Option<Vec<Extent2d>> {
    let places = |d: ParamDomain, x: f64, lo: f64, hi: f64| {
        let Some(period) = d.period() else {
            return Some(vec![[x, x]]);
        };
        // one more either way, for the rounding of the quotients
        let first = ((lo - x) / period).floor() - 1.0;
        let last = ((hi - x) / period).ceil() + 1.0;
        let many = last - first;
        // a NaN is not
        (many < MOST_LIFTS).then(|| {
            (0..=many as u32)
                .map(|k| {
                    let to = x + (first + f64::from(k)) * period;
                    let off = 16.0 * f64::EPSILON * (x.abs() + to.abs());
                    [to - off, to + off]
                })
                .collect()
        })
    };
    let u = places(along[0], p.x, all.x_min(), all.x_max())?;
    let v = places(along[1], p.y, all.y_min(), all.y_max())?;
    u.iter()
        .flat_map(|x| v.iter().map(move |y| (x, y)))
        .map(|([a, b], [c, d])| Extent2d::from_bounds(*a, *c, *b, *d))
        .collect()
}

/// Whether `b`, its edges included, holds a part of any of `at`.
fn holds_any(b: &Extent2d, at: &[Extent2d]) -> bool {
    at.iter().any(|p| !b.are_disjoint(p, 0.0))
}

/// `hits` becomes the boxes of `tree` that hold any of the places `at`, their edges included, in
/// order. Every box the walk looks at is paid for first, once for each place, those of its nodes
/// and those it leaves out too, and a hit once more, for the sorting.
fn collect<E>(
    tree: &BoxTree<Extent2d>,
    at: &[Extent2d],
    hits: &mut Vec<usize>,
    looks: &mut Looks,
    pay: &mut impl FnMut(Work) -> Result<(), E>,
) -> Result<(), E> {
    hits.clear();
    let mut state = (looks, pay);
    let walked = tree.visit_pruned(
        &mut state,
        |_, _| false,
        |(looks, pay), b: &Extent2d| match looks.pay(at.len() as u64, *pay) {
            Ok(()) => ControlFlow::Continue(holds_any(b, at)),
            Err(e) => ControlFlow::Break(e),
        },
        |(looks, pay), i| {
            hits.push(i);
            match looks.pay(1, *pay) {
                Ok(()) => ControlFlow::Continue(()),
                Err(e) => ControlFlow::Break(e),
            }
        },
    );
    if let ControlFlow::Break(e) = walked {
        return Err(e);
    }
    hits.sort_unstable();
    Ok(())
}

/// Ask in loop order, paying only for the containments up to and including the first hit.
fn first_holding<E>(
    alone: &[impl Lone],
    indices: impl Iterator<Item = usize>,
    inner: usize,
    p: Point2,
    pay: &mut impl FnMut(Work) -> Result<(), E>,
) -> Result<Option<usize>, E> {
    for j in indices {
        if j != inner
            && let Some(other) = alone.get(j)
        {
            pay(Work::Ask)?;
            if other.holds(p, pay)? == Some(UvSide::Inside) {
                return Ok(Some(j));
            }
        }
    }
    Ok(None)
}

/// One loop of a face as a face of its own.
trait Lone {
    /// Which way it turns: `Some(true)` counter-clockwise, `None` where that does not show.
    fn ccw(&self) -> Option<bool>;

    /// The box of the loop as it is drawn, on a periodic surface too.
    fn hull(&self) -> Option<Extent2d>;

    /// Where `p` lies against the region of a face of this one loop.
    fn side<E>(
        &self,
        p: Point2,
        pay: &mut impl FnMut(Work) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E>;

    /// Where `p` lies against the loop's inside: [`UvSide::Inside`] within it, `None` where
    /// the loop's turning or the point's side does not show.
    fn holds<E>(
        &self,
        p: Point2,
        pay: &mut impl FnMut(Work) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        let side = self.side(p, pay)?;
        Ok(side.zip(self.ccw()).map(|(side, ccw)| match (ccw, side) {
            (_, UvSide::Near) => UvSide::Near,
            (true, s) => s,
            (false, UvSide::Inside) => UvSide::Outside,
            (false, UvSide::Outside) => UvSide::Inside,
        }))
    }
}

/// The face of the one loop `lp` of `face`.
fn lone(face: &FaceRecord, lp: &LoopRecord) -> FaceRecord {
    FaceRecord::new(face.surface.clone(), face.sides, vec![lp.clone()])
}

/// A loop read whole, nobody asked.
struct Alone {
    rec: FaceRecord,
    ccw: Option<bool>,
}

impl Alone {
    fn of(face: &FaceRecord, lp: &LoopRecord) -> Self {
        let rec = lone(face, lp);
        let ccw = rec.is_bounded_region();
        Self { rec, ccw }
    }
}

impl Lone for Alone {
    fn ccw(&self) -> Option<bool> {
        self.ccw
    }

    fn hull(&self) -> Option<Extent2d> {
        self.rec.winding_box_of_lifts()
    }

    fn side<E>(
        &self,
        p: Point2,
        _: &mut impl FnMut(Work) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        Ok(self.rec.contains_uv(p))
    }
}

/// [`Alone::of`] as [`unnested_paid`] asks for it.
#[expect(
    clippy::unnecessary_wraps,
    reason = "a loop read as it is paid for can fail"
)]
fn whole<E, P>(face: &FaceRecord, lp: &LoopRecord, _: &mut P) -> Result<Alone, E> {
    Ok(Alone::of(face, lp))
}

/// A loop read as it is paid for.
struct PaidAlone(PaidRegion);

impl PaidAlone {
    fn of<E>(
        face: &FaceRecord,
        lp: &LoopRecord,
        pay: &mut impl FnMut(Work) -> Result<(), E>,
    ) -> Result<Self, E> {
        // the copy's uses; the poles are shared, and paid for as they are read
        pay(Work::Read(1 + lp.uses.len() as u64))?;
        PaidRegion::read(lone(face, lp), &mut |n| pay(Work::Read(n))).map(Self)
    }
}

impl Lone for PaidAlone {
    fn ccw(&self) -> Option<bool> {
        self.0.is_bounded()
    }

    fn hull(&self) -> Option<Extent2d> {
        // as a record's own: none where the loop's turning does not show
        self.0.is_bounded().and_then(|_| self.0.drawn_box())
    }

    fn side<E>(
        &self,
        p: Point2,
        pay: &mut impl FnMut(Work) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        self.0.side(p, &mut |n| pay(Work::Read(n)))
    }
}

/// The loop's sample point: the middle of its first use with a pcurve (the pin's
/// `loop_sample_uv_point`, the middle of the first edge use that evaluates); `None` for a
/// loop of points alone.
fn sample(lp: &LoopRecord) -> Option<Point2> {
    lp.uses.iter().find_map(|u| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let p = curve.point(0.5 * (interval.min() + interval.max()));
            (p.x.is_finite() && p.y.is_finite()).then_some(p)
        }
        UseGeom::Point(_) => None,
    })
}
