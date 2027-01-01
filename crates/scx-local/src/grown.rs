// Written for solidcorex. Apache-2.0.
//! What a Delete Face that refuses may take along: the queries the pin's grown pick reads
//! (SolidCraft `kernel-solidcore/src/delete_face.rs`, `delete_faces_grown`, PF4915). The
//! policy itself (which rule first, the retry with the larger pick) is the app's; these only
//! answer which faces each rule would add.
//!
//! - [`stranded_faces`] (the pin's `stranded_faces`, #23699): faces the pick leaves bordering
//!   it with at most one other face to meet, which nothing can close against.
//! - [`emptied_rounds`] (the pin's `emptied_rounds` over `Gap::emptied`): the neighbours the
//!   closure shrinks to fewer than three corners, round by round.
//! - [`fallen_lump`] (the pin's `fallen_lump`): the rest of a boss or pocket that no longer
//!   closes round once the pick goes, decided by [`stands`].
//! - [`stands`] and [`open_direction`] (the pin's `solidcore_ops::lump::stands` over
//!   `solidcore::open_direction`): whether a lump short of some faces still closes round.

use core::convert::Infallible;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_base::union_find;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, UseGeom, VertexId};
use scx_num::budget::Budget;
use scx_num::key_bits;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::LocalError;

/// How one face of a lump bounds it ([`stands`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LumpBound {
    /// A plane, with its outward normal (out of the material).
    Plane {
        /// The outward normal.
        n: Vec3,
    },
    /// The face a boss stands on (or a pocket opens into), with its own outward normal: it
    /// bounds the lump from the other side.
    Base {
        /// The base face's outward normal.
        n: Vec3,
    },
    /// A cylinder (or any face that lets only its axis through), with its axis's direction.
    Axis {
        /// The axis's direction.
        a: Vec3,
    },
    /// Any other face: it closes every direction.
    Closed,
}

/// A unit direction leaving a lump bounded by `bounds` without crossing any of them, or
/// `None` where it closes round (the pin's `solidcore::open_direction`). `tol` bounds the
/// sine of an angle: a direction within it of a plane runs along the plane, which does not
/// close it. No bounds at all are open.
///
/// Each bound rules directions out: a plane those that point out through it (a base those
/// that point into it), a cylinder all but its axis, any other face every direction. The
/// directions left are a polyhedral cone; when it holds one it holds one on an edge of it:
/// the negated normal of one plane, or the line where two planes (or one and a coordinate
/// plane) cross. Those are tried, the pin's order.
#[must_use]
pub fn open_direction(bounds: &[LumpBound], tol: f64) -> Option<Vec3> {
    match open_direction_paid(bounds, tol, &mut |_| Ok::<_, Infallible>(())) {
        Ok(found) => found,
        Err(never) => match never {},
    }
}

/// How many bounds, or pairs of them, are looked at for one unit: a few products each.
pub(crate) const BLOCK: usize = 64;

/// [`open_direction`], with `pay` asked for a unit before each [`BLOCK`] of bounds read, of pairs of
/// planes crossed (a pair that gives no line too) and of bounds a direction is tried against: `n`
/// planes make up to `n` squared directions. A plane that looks exactly as an earlier one does rules
/// out nothing more and is left out.
fn open_direction_paid<E>(
    bounds: &[LumpBound],
    tol: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<Option<Vec3>, E> {
    let mut normals: Vec<Vec3> = Vec::new();
    let mut axes: Vec<Vec3> = Vec::new();
    let mut seen = BTreeSet::new();
    for block in bounds.chunks(BLOCK) {
        pay(1)?;
        for b in block {
            let (v, axis, by) = match *b {
                LumpBound::Plane { n } => (n, false, 1.0),
                LumpBound::Base { n } => (n, false, -1.0),
                LumpBound::Axis { a } => (a, true, 1.0),
                LumpBound::Closed => return Ok(None),
            };
            let Some(v) = v.normalized() else {
                return Ok(None);
            };
            let v = v.as_vec() * by;
            // the two zeros are one
            let bits = [v.x, v.y, v.z].map(key_bits);
            if seen.insert((axis, bits)) {
                let to = if axis { &mut axes } else { &mut normals };
                to.push(v);
            }
        }
    }
    let fits = |d: Vec3, pay: &mut dyn FnMut(usize) -> Result<(), E>| {
        for block in normals.chunks(BLOCK) {
            pay(1)?;
            if block.iter().any(|n| n.dot(d) > tol) {
                return Ok(false);
            }
        }
        for block in axes.chunks(BLOCK) {
            pay(1)?;
            if block.iter().any(|a| a.cross(d).length() > tol) {
                return Ok(false);
            }
        }
        Ok(true)
    };
    if let Some(a) = axes.first() {
        for d in [*a, -*a] {
            if fits(d, pay)? {
                return Ok(Some(d));
            }
        }
        return Ok(None);
    }
    if normals.is_empty() {
        return Ok(Some(Vec3::Z));
    }
    let world = [Vec3::X, Vec3::Y, Vec3::Z];
    for (i, n) in normals.iter().enumerate() {
        if fits(-*n, pay)? {
            return Ok(Some(-*n));
        }
        let later = normals.get(i + 1..).unwrap_or_default();
        for block in later.chunks(BLOCK).chain([&world[..]]) {
            pay(1)?;
            for m in block {
                let Some(d) = n.cross(*m).normalized() else {
                    continue;
                };
                for d in [d.as_vec(), -d.as_vec()] {
                    if fits(d, pay)? {
                        return Ok(Some(d));
                    }
                }
            }
        }
    }
    Ok(None)
}

/// Whether a boss or pocket bounded by `bounds` (its faces left, each with its outward
/// normal, and its bases) still closes round: no direction leaves it without crossing one
/// ([`open_direction`]; `tol` bounds a sine). The pin's `solidcore_ops::lump::stands`.
#[must_use]
pub fn stands(bounds: &[LumpBound], tol: f64) -> bool {
    open_direction(bounds, tol).is_none()
}

/// [`stands`] at [`LUMP_SINE`], paid for ([`open_direction_paid`]).
pub(crate) fn stands_paid(bounds: &[LumpBound], pay: &mut Pay<'_>) -> Result<bool, LocalError> {
    Ok(open_direction_paid(bounds, LUMP_SINE, pay)?.is_none())
}

/// The edges each face's loops use, in loop order, by face (each face once per edge use).
fn face_loops(body: &Brep) -> BTreeMap<FaceId, Vec<Vec<EdgeId>>> {
    body.faces()
        .map(|f| {
            let loops = f
                .record()
                .loops
                .iter()
                .map(|l| l.uses.iter().map(|u| u.edge).collect())
                .collect();
            (f.id(), loops)
        })
        .collect()
}

/// The faces on each edge, by edge, from [`face_loops`].
fn edge_faces(loops: &BTreeMap<FaceId, Vec<Vec<EdgeId>>>) -> BTreeMap<EdgeId, Vec<FaceId>> {
    let mut out: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for (&f, ls) in loops {
        for &e in ls.iter().flatten() {
            let on = out.entry(e).or_default();
            if !on.contains(&f) {
                on.push(f);
            }
        }
    }
    out
}

/// The faces `picked` leaves bordering it with at most one other face to meet: every edge
/// of theirs off the pick is shared with one face at most, so nothing closes the gap against
/// them (the last side of a wall whose top, ends and other side are picked, #23699). The pin's
/// `stranded_faces`; faces of `picked` not in `body` are ignored. In id order.
#[must_use]
pub fn stranded_faces(body: &Brep, picked: &[FaceId]) -> Vec<FaceId> {
    let del: BTreeSet<FaceId> = picked.iter().copied().collect();
    let loops = face_loops(body);
    let owners = edge_faces(&loops);
    loops
        .iter()
        .filter(|(f, _)| !del.contains(f))
        .filter(|&(f, ls)| {
            let across = || {
                ls.iter()
                    .flatten()
                    .filter_map(|e| owners.get(e))
                    .flatten()
                    .copied()
                    .filter(|g| g != f)
            };
            let met: BTreeSet<FaceId> = across().filter(|g| !del.contains(g)).collect();
            across().any(|g| del.contains(&g)) && met.len() <= 1
        })
        .map(|(f, _)| *f)
        .collect()
}

/// The sine bound [`fallen_lump`] decides [`stands`] with: the pin's (`fallen_lump`,
/// `lump::stands(&bounds, 1e-6)`).
pub(crate) const LUMP_SINE: f64 = 1e-6;

/// The rest of the boss or pocket `picked` is on, where what is left of it cannot stand (the
/// pin's `fallen_lump`): its faces reached from the pick across edges, never across a
/// footprint (an edge of a hole loop of the face across), bounded by whole hole loops of
/// faces outside it (its bases), and no longer closing round with them ([`stands`]). It stays
/// well inside the body: at most half the body's span across ([`Brep::span`]), leaving it at
/// least 4 faces. The faces added to the pick, in id order; `None` where any of that fails.
///
/// A loop is a hole where it bounds its face from inside ([`scx_brep::LoopRecord::is_outer`]
/// proved false); the pin reads a record loop after the first as one.
#[must_use]
pub fn fallen_lump(body: &Brep, picked: &[FaceId]) -> Option<Vec<FaceId>> {
    // a query without a context: nothing ends it, so an error is none of its answers
    fallen_lump_paid(body, picked, &mut |_| Ok(()))
        .ok()
        .flatten()
}

fn fallen_lump_paid(
    body: &Brep,
    picked: &[FaceId],
    pay: &mut Pay<'_>,
) -> Result<Option<Vec<FaceId>>, LocalError> {
    let del: BTreeSet<FaceId> = picked.iter().copied().collect();
    let Some(Lump { faces, bases }) = Lump::of(body, &del, pay)? else {
        return Ok(None);
    };
    if faces.len() == del.len()
        || faces.len() + 4 > body.faces().len()
        || small(body, &faces, pay)? != Some(true)
    {
        return Ok(None);
    }
    let mut bounds = Vec::new();
    let left = faces.iter().filter(|f| !del.contains(f));
    for (&f, base) in left
        .map(|f| (f, false))
        .chain(bases.keys().map(|(g, _)| (g, true)))
    {
        let Some(b) = bound(body, f, base, pay)? else {
            return Ok(None);
        };
        bounds.push(b);
    }
    if stands_paid(&bounds, pay)? {
        return Ok(None);
    }
    Ok(Some(faces.difference(&del).copied().collect()))
}

/// What a walk asks before each step, with the units the step comes to: its caller's budget and
/// stop, which end it by the error.
pub(crate) type Pay<'a> = dyn FnMut(usize) -> Result<(), LocalError> + 'a;

/// How many edge uses the loops of `f` have.
pub(crate) fn uses_of(f: scx_brep::Face<'_>) -> usize {
    f.record().loops.iter().map(|l| l.uses.len()).sum()
}

/// A boss, pocket or hole held whole inside the faces it stands on or opens into.
pub(crate) struct Lump {
    /// Its faces, the picked ones among them.
    pub(crate) faces: BTreeSet<FaceId>,
    /// The holes it is bounded by, each with its edges, by the face and the place among its
    /// [`Outlines`].
    pub(crate) bases: BTreeMap<(FaceId, usize), Vec<EdgeId>>,
}

impl Lump {
    /// The lump the faces `del` are on: the faces reached from them across edges, never across a
    /// footprint (an edge of a hole loop of the face across). `None` where a face of `del` is not
    /// in `body`, where no hole loop bounds it, or where one is not whole: the faces run out into
    /// the rest of the body. The loops of the faces reached and of those beside them are read once
    /// each, and no other's; `pay` is asked for each edge use of them.
    pub(crate) fn of(
        body: &Brep,
        del: &BTreeSet<FaceId>,
        pay: &mut Pay<'_>,
    ) -> Result<Option<Self>, LocalError> {
        pay(del.len())?;
        if del.iter().any(|f| body.face(*f).is_none()) {
            return Ok(None);
        }
        let mut read: BTreeMap<FaceId, Rc<Outlines>> = BTreeMap::new();
        let mut outlines = |f: FaceId, pay: &mut Pay<'_>| -> Result<Rc<Outlines>, LocalError> {
            if let Some(o) = read.get(&f) {
                return Ok(Rc::clone(o));
            }
            let o = Rc::new(match body.face(f) {
                Some(face) => Outlines::of(face, pay)?,
                None => Outlines::default(),
            });
            read.insert(f, Rc::clone(&o));
            Ok(o)
        };
        let mut faces: BTreeSet<FaceId> = del.clone();
        let mut bases: BTreeMap<(FaceId, usize), Vec<EdgeId>> = BTreeMap::new();
        let mut todo: Vec<FaceId> = del.iter().copied().collect();
        while let Some(f) = todo.pop() {
            for &e in outlines(f, pay)?.on.keys() {
                for n in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                    pay(1)?;
                    let g = n.face;
                    if faces.contains(&g) {
                        continue;
                    }
                    let across = outlines(g, pay)?;
                    for &k in across.on.get(&e).into_iter().flatten() {
                        match across.list.get(k) {
                            Some((true, es)) => {
                                // one copy a hole, whichever of its edges is met first
                                bases.entry((g, k)).or_insert_with(|| es.clone());
                            }
                            _ => {
                                if faces.insert(g) {
                                    todo.push(g);
                                }
                            }
                        }
                    }
                }
            }
        }
        for (&(g, _), es) in &bases {
            if faces.contains(&g) {
                return Ok(None);
            }
            for &e in es {
                pay(1)?;
                let mut on = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
                if !on.any(|n| faces.contains(&n.face)) {
                    return Ok(None);
                }
            }
        }
        Ok((!bases.is_empty()).then_some(Self { faces, bases }))
    }
}

/// The outlines of a face: its loops, but where a round wall's loop runs along the wall's seam and
/// back, what is left of it without the seam, ring by ring. A boss that stands on the seam has its
/// foot in that one loop. A ring that does not go round the wall is a hole where another of the loop
/// does: the wall between is all that loop can bound.
#[derive(Default)]
struct Outlines {
    /// Each, with whether it is a hole of the face, proved, and its edges.
    list: Vec<(bool, Vec<EdgeId>)>,
    /// The places in `list` each edge is on.
    on: BTreeMap<EdgeId, Vec<usize>>,
}

impl Outlines {
    fn of(f: scx_brep::Face<'_>, pay: &mut Pay<'_>) -> Result<Self, LocalError> {
        let s = f.surface();
        let round = matches!(s, Surface::Cylinder(_) | Surface::Cone(_));
        let mut out = Self::default();
        for (l, uses) in f.record().loops.iter().zip(f.loops()) {
            let mut times: BTreeMap<EdgeId, usize> = BTreeMap::new();
            for u in &l.uses {
                pay(1)?;
                *times.entry(u.edge).or_default() += 1;
            }
            let twice = |e: EdgeId| times.get(&e).is_some_and(|&n| n > 1);
            if !round || times.values().all(|&n| n < 2) {
                let hole = l.is_outer_paid(s, &mut *pay)? == Some(false);
                out.push(hole, l.uses.iter().map(|u| u.edge));
                continue;
            }
            // the uses off the seam, joined where they share a corner
            let off: Vec<_> = uses.uses().filter(|u| !twice(u.record().edge)).collect();
            let mut set: Vec<usize> = (0..off.len()).collect();
            let mut at: BTreeMap<VertexId, usize> = BTreeMap::new();
            for (i, u) in off.iter().enumerate() {
                pay(1)?;
                for v in u.edge().geometry().ends {
                    union_find::join(&mut set, *at.entry(v).or_insert(i), i);
                }
            }
            // each ring's edges and how far it goes round, in uv
            let mut rings: BTreeMap<usize, (Vec<EdgeId>, [f64; 2])> = BTreeMap::new();
            for (i, u) in off.iter().enumerate() {
                pay(1)?;
                let ring = rings.entry(union_find::root(&mut set, i)).or_default();
                ring.0.push(u.record().edge);
                if let UseGeom::Pcurve { curve, interval } = u.geom() {
                    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                    let way = u.sense().sign();
                    ring.1 = [ring.1[0] + way * (b.x - a.x), ring.1[1] + way * (b.y - a.y)];
                }
            }
            // a whole turn or none: anything between them parts the two
            let goes_round = |r: &[f64; 2]| r[0].abs().max(r[1].abs()) > core::f64::consts::PI;
            let any = rings.values().any(|r| goes_round(&r.1));
            for (edges, by) in rings.into_values() {
                out.push(any && !goes_round(&by), edges.into_iter());
            }
        }
        Ok(out)
    }

    fn push(&mut self, hole: bool, edges: impl Iterator<Item = EdgeId>) {
        let k = self.list.len();
        let edges: Vec<EdgeId> = edges.collect();
        for &e in &edges {
            let on = self.on.entry(e).or_default();
            if on.last() != Some(&k) {
                on.push(k);
            }
        }
        self.list.push((hole, edges));
    }
}

/// Faces that go, and how many others each face beside them still has to meet: counted once for a
/// face, then one less for each of its neighbours that goes.
pub(crate) struct Going<'b> {
    body: &'b Brep,
    /// The faces gone.
    pub(crate) gone: BTreeSet<FaceId>,
    near: BTreeMap<FaceId, Rc<BTreeSet<FaceId>>>,
    left: BTreeMap<FaceId, usize>,
    /// Faces with at most one other left to meet, not yet asked for.
    alone: Vec<FaceId>,
}

impl<'b> Going<'b> {
    /// The faces `del` gone.
    pub(crate) fn of(
        body: &'b Brep,
        del: &BTreeSet<FaceId>,
        pay: &mut Pay<'_>,
    ) -> Result<Self, LocalError> {
        let mut going = Self {
            body,
            gone: BTreeSet::new(),
            near: BTreeMap::new(),
            left: BTreeMap::new(),
            alone: Vec::new(),
        };
        for &f in del {
            going.take(f, pay)?;
        }
        Ok(going)
    }

    /// The faces that share an edge with `f`.
    pub(crate) fn near(
        &mut self,
        f: FaceId,
        pay: &mut Pay<'_>,
    ) -> Result<Rc<BTreeSet<FaceId>>, LocalError> {
        if let Some(n) = self.near.get(&f) {
            return Ok(Rc::clone(n));
        }
        let mut near = BTreeSet::new();
        for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            pay(1)?;
            near.extend(u.edge().fins().map(|n| n.face).filter(|&g| g != f));
        }
        let near = Rc::new(near);
        self.near.insert(f, Rc::clone(&near));
        Ok(near)
    }

    /// Lets `f` go. Whether it was still there.
    pub(crate) fn take(&mut self, f: FaceId, pay: &mut Pay<'_>) -> Result<bool, LocalError> {
        if !self.gone.insert(f) {
            return Ok(false);
        }
        for &g in self.near(f, pay)?.iter() {
            pay(1)?;
            if self.gone.contains(&g) {
                continue;
            }
            let left = if let Some(n) = self.left.get(&g) {
                n.saturating_sub(1)
            } else {
                let near = self.near(g, pay)?;
                near.iter().filter(|h| !self.gone.contains(h)).count()
            };
            self.left.insert(g, left);
            if left <= 1 {
                self.alone.push(g);
            }
        }
        Ok(true)
    }

    /// Lets one of the faces of `among` go that has at most one other left to meet (none, for a
    /// blind hole's floor), against which nothing closes. `None` where there is none.
    pub(crate) fn take_alone(
        &mut self,
        among: impl Fn(FaceId) -> bool,
        pay: &mut Pay<'_>,
    ) -> Result<Option<FaceId>, LocalError> {
        while let Some(f) = self.alone.pop() {
            pay(1)?;
            if among(f) && self.take(f, pay)? {
                return Ok(Some(f));
            }
        }
        Ok(None)
    }
}

/// Whether `faces` reach across at most half of the body's span ([`Brep::span`]). `None` where an
/// edge has no box.
pub(crate) fn small(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    pay: &mut Pay<'_>,
) -> Result<Option<bool>, LocalError> {
    // By the edges' curves, not their ends: a circle edge has one vertex.
    let mut span: Option<scx_num::extent3d::Extent3d> = None;
    for u in faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
    {
        pay(1)?;
        let Some(b) = u.edge().curve_box() else {
            return Ok(None);
        };
        span = Some(span.map_or(b, |s| s.union(b)));
    }
    let Some(span) = span else { return Ok(None) };
    // three points of each edge
    pay(body.edges().len())?;
    Ok(Some(
        (span.max() - span.min()).length() <= 0.5 * body.span(),
    ))
}

/// How face `f` bounds a lump, as one of its own faces or as a `base`; `None` for a flat face with
/// no outward normal.
pub(crate) fn bound(
    body: &Brep,
    f: FaceId,
    base: bool,
    pay: &mut Pay<'_>,
) -> Result<Option<LumpBound>, LocalError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    Ok(match face.surface() {
        Surface::Plane(_) => {
            pay(1 + uses_of(face))?;
            crate::outward_normal(body, f).map(|(_, n)| {
                if base {
                    LumpBound::Base { n }
                } else {
                    LumpBound::Plane { n }
                }
            })
        }
        Surface::Cylinder(c) if !base => Some(LumpBound::Axis {
            a: c.frame().z().as_vec(),
        }),
        _ => Some(LumpBound::Closed),
    })
}

/// The faces the emptied rule adds to `picked`, round by round (at most 3, the pin's
/// `emptied_rounds`): each round the planar neighbours the closure of the selection so far
/// shrinks to fewer than three corners ([`emptied`]), added to it; each entry is every face
/// added so far, in id order. It stops at a round that adds nothing or would leave the body
/// no face. Empty where the pick has a face not in `body`. One budget ([`Cx::budget`]) is
/// drawn on by every round's plans, the last round's included: running out in any round is
/// the error below, never the rounds before it.
///
/// # Errors
///
/// [`LocalError::Stopped`] when the stop flag was set; a defect (the budget exhausted among
/// them) or a Boolean's or sew's failure in the closure's plan, as it is: a partial answer
/// could change which rule of the grown pick wins.
pub fn emptied_rounds(
    body: &Brep,
    picked: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<Vec<FaceId>>, LocalError> {
    // one budget for the whole query, every round's plans drawing on it (a round never
    // starts afresh: the last round, the one that finds nothing more, is paid for too)
    let mut budget = cx.budget();
    emptied_rounds_on(body, picked, &mut budget, cx)
}

/// [`emptied_rounds`] on the budget of a caller that does more.
pub(crate) fn emptied_rounds_on(
    body: &Brep,
    picked: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Vec<FaceId>>, LocalError> {
    let del: BTreeSet<FaceId> = picked.iter().copied().collect();
    let n = body.faces().len();
    let mut set = del.clone();
    let mut rounds = Vec::new();
    for _ in 0..3 {
        let more = emptied(body, &set, budget, cx)?;
        if more.is_empty() || set.len() + more.len() >= n {
            break;
        }
        set.extend(more);
        rounds.push(set.difference(&del).copied().collect());
    }
    Ok(rounds)
}

/// The planar neighbours of `set` that its gap's closure shrinks to nothing (the pin's
/// `Gap::emptied`): every loop had three or more distinct corners and has fewer once the
/// vertices move where the closure puts them ([`crate::delete::closure_moves`]: the plan's
/// own choice where a part of the gap closes, an unambiguous candidate collapse where it is
/// refused, every independent part read) and the corners on the gap alone go. A loop of
/// round edges (a counterbore's floor) has fewer to start with and never counts. Corners are
/// one within a millionth of the body's span ([`Brep::span`]; the pin's `key` at ten times
/// `size * 1e-7`), grouped by distance ([`distinct`]) where the pin rounds them to a grid.
fn emptied(
    body: &Brep,
    set: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let moved = crate::delete::closure_moves(body, set, budget, cx)?;
    let q = body.span() * 1e-6;
    let gone = |v: VertexId| {
        body.vertex(v)
            .is_none_or(|x| x.edges().all(|e| e.fins().any(|f| set.contains(&f.face))))
    };
    // the pin's `planes`: the gap's planar neighbours
    let neighbours: BTreeSet<FaceId> = set
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().collect::<Vec<_>>())
        .filter_map(|u| body.edge(u.record().edge))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !set.contains(f))
        .collect();
    let mut out = BTreeSet::new();
    for face in neighbours.iter().filter_map(|&f| body.face(f)) {
        if !matches!(face.surface(), Surface::Plane(_)) {
            continue;
        }
        let loops = &face.record().loops;
        let shrinks = !loops.is_empty()
            && loops.iter().all(|l| {
                let vertices: Vec<VertexId> = l
                    .uses
                    .iter()
                    .filter_map(|u| body.edge(u.edge))
                    .flat_map(|e| e.geometry().ends)
                    .collect();
                let before = vertices
                    .iter()
                    .filter_map(|&v| body.vertex(v))
                    .map(scx_brep::Vertex::point);
                let after = vertices.iter().filter_map(|&v| match moved.get(&v) {
                    Some(p) => Some(*p),
                    None if gone(v) => None,
                    None => body.vertex(v).map(scx_brep::Vertex::point),
                });
                distinct(before, q) >= 3 && distinct(after, q) < 3
            });
        if shrinks {
            out.insert(face.id());
        }
    }
    Ok(out)
}

/// How many representatives a greedy pass over `points` keeps: a point is kept when it is
/// farther than `q` from every point kept before it, so the kept ones are pairwise farther
/// apart than `q`. Which and how many are kept can depend on the order (points at 0, 0.75q
/// and 1.5q keep two starting from 0, one starting from the middle).
fn distinct(points: impl Iterator<Item = Point3>, q: f64) -> usize {
    let mut seen: Vec<Point3> = Vec::new();
    for p in points {
        if seen.iter().all(|s| s.distance(p) > q) {
            seen.push(p);
        }
    }
    seen.len()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use super::{LumpBound, open_direction, stands};
    use scx_num::vector3d::Vec3;

    fn plane(x: f64, y: f64, z: f64) -> LumpBound {
        LumpBound::Plane {
            n: Vec3::new(x, y, z),
        }
    }

    /// The pin's `a_box_boss_closes_and_opens_where_a_side_or_its_top_is_missing`
    /// (`open_direction.rs`): the boss's faces and its base, the base seen from the boss.
    #[test]
    fn a_box_boss_closes_and_opens_where_a_side_or_its_top_is_missing() {
        let all = [
            plane(1.0, 0.0, 0.0),
            plane(-1.0, 0.0, 0.0),
            plane(0.0, 1.0, 0.0),
            plane(0.0, -1.0, 0.0),
            plane(0.0, 0.0, 1.0),
            plane(0.0, 0.0, -1.0),
        ];
        assert_eq!(open_direction(&all, 1e-9), None);
        for k in 0..5 {
            let short: Vec<LumpBound> = all
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != k)
                .map(|(_, b)| *b)
                .collect();
            let d = open_direction(&short, 1e-9).unwrap_or_else(|| panic!("{k}"));
            let LumpBound::Plane { n } = all[k] else {
                panic!("{k}")
            };
            assert!(n.dot(d) > 0.5, "{k}: {d:?}");
        }
    }

    /// The pin's `a_tetra_short_of_a_face_is_open_and_whole_is_closed`.
    #[test]
    fn a_tetra_short_of_a_face_is_open_and_whole_is_closed() {
        let sides = [
            plane(0.0, -2.0, 1.0),
            plane(2.0, 1.0, 1.0),
            plane(-2.0, 1.0, 1.0),
            plane(0.0, 0.0, -1.0),
        ];
        assert_eq!(open_direction(&sides, 1e-9), None);
        assert!(open_direction(&sides[1..], 1e-9).is_some());
    }

    /// The pin's `a_pin_is_open_without_its_wall_or_its_top_and_a_dome_closes`, and
    /// `a_pin_short_of_its_top_falls_and_whole_stands` (`solidcore-ops` `lump.rs`), the base
    /// given as a base.
    #[test]
    fn a_pin_is_open_without_its_wall_or_its_top_and_a_dome_closes() {
        let (wall, top, base) = (
            LumpBound::Axis {
                a: Vec3::new(0.0, 0.0, 1.0),
            },
            plane(0.0, 0.0, 1.0),
            LumpBound::Base {
                n: Vec3::new(0.0, 0.0, 1.0),
            },
        );
        assert_eq!(open_direction(&[wall, top, base], 1e-9), None);
        assert_eq!(
            open_direction(&[wall, base], 1e-9),
            Some(Vec3::new(0.0, 0.0, 1.0))
        );
        assert!(open_direction(&[top, base], 1e-9).is_some_and(|d| d.z.abs() < 1e-9));
        assert_eq!(open_direction(&[LumpBound::Closed, base], 1e-9), None);
        assert!(stands(&[wall, top, base], 1e-9));
        assert!(!stands(&[wall, base], 1e-9));
        assert!(stands(&[LumpBound::Closed, base], 1e-9));
    }

    /// The pin's `a_hex_prism_short_of_a_side_still_closes_and_short_of_two_opens`: the two
    /// sides beside a missing one lean over the gap.
    #[test]
    fn a_hex_prism_short_of_a_side_still_closes_and_short_of_two_opens() {
        let h = 3f64.sqrt() / 2.0;
        let mut sides = vec![
            plane(1.0, 0.0, 0.0),
            plane(0.5, h, 0.0),
            plane(-0.5, h, 0.0),
            plane(-1.0, 0.0, 0.0),
            plane(-0.5, -h, 0.0),
            plane(0.5, -h, 0.0),
            plane(0.0, 0.0, 1.0),
            plane(0.0, 0.0, -1.0),
        ];
        assert_eq!(open_direction(&sides, 1e-9), None);
        sides.remove(0);
        assert_eq!(open_direction(&sides, 1e-9), None);
        sides.remove(0);
        assert!(open_direction(&sides, 1e-9).is_some());
    }

    /// The plate with four V notches through its front at x = 9, 23, 37, 51 (as
    /// `tests/delete_grown.rs` `four_notches`): the body, one wall of each notch and the other
    /// walls, each in id order.
    fn four_notches() -> (scx_brep::Brep, Vec<scx_brep::FaceId>, Vec<scx_brep::FaceId>) {
        use scx_brep::op::PlainCx;
        use scx_num::budget::{Budget, Stop};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Point3;
        let p3 = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
        let d = scx_brep::Document::default();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let size = [60.0, 40.0, 10.0].map(Length::from_mm);
        let mut body = scx_make::block(&frame, size, &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let at = [9.0, 23.0, 37.0, 51.0];
        let prism: [&[usize]; 5] = [
            &[0, 1, 2],
            &[3, 4, 5],
            &[0, 1, 4, 3],
            &[1, 2, 5, 4],
            &[2, 0, 3, 5],
        ];
        for x in at {
            let pts: Vec<Point3> = [
                [x - 6.0, -1.0, -1.0],
                [x + 6.0, -1.0, -1.0],
                [x, 5.0, -1.0],
                [x - 6.0, -1.0, 11.0],
                [x + 6.0, -1.0, 11.0],
                [x, 5.0, 11.0],
            ]
            .map(p3)
            .to_vec();
            let mid = Point3::new(x, 1.0, 5.0);
            // each ring faces away from the notch's middle
            let rings: Vec<Vec<usize>> = prism
                .iter()
                .map(|r| {
                    let (a, b, c) = (pts[r[0]], pts[r[1]], pts[r[2]]);
                    if (b - a).cross(c - a).dot(a - mid) < 0.0 {
                        r.iter().rev().copied().collect()
                    } else {
                        r.to_vec()
                    }
                })
                .collect();
            let notch = scx_make::polyhedron(&pts, &rings, &mut PlainCx::new().cx(&d))
                .unwrap()
                .body;
            body = scx_boolean::boolean(
                &body,
                &notch,
                scx_boolean::BooleanOp::Subtract,
                &mut PlainCx::new().cx(&d),
            )
            .unwrap()
            .body;
        }
        let picked = |p: [f64; 3]| match scx_bodyq::classify_point(
            &body,
            p3(p),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        {
            scx_bodyq::PointClass::On(scx_brep::Entity::Face(f)) => f,
            other => panic!("{p:?} is not on one face: {other:?}"),
        };
        let mut walls: Vec<_> = at.iter().map(|&x| picked([x - 2.5, 2.5, 5.0])).collect();
        let mut mates: Vec<_> = at.iter().map(|&x| picked([x + 2.5, 2.5, 5.0])).collect();
        walls.sort_unstable();
        mates.sort_unstable();
        (body, walls, mates)
    }

    /// One budget for the whole query (t2 1218zzBM, 1218zzBY): the cost of each round is
    /// measured on [`emptied`] itself ([`Budget::used`](scx_num::budget::Budget::used)), not
    /// inferred from the public call's limits. Round one (the walls) names the mates; round two
    /// (walls and mates) finds nothing more and is paid for too. The public call answers at
    /// the two rounds' sum and is exhausted, with no partial answer, at one unit less and at
    /// round one's cost alone, where a budget made afresh per round would have answered.
    #[test]
    fn a_budget_spent_in_a_later_round_is_exhausted_not_partial() {
        use super::{emptied, emptied_rounds};
        use scx_brep::op::PlainCx;
        use scx_num::budget::Budget;
        use std::collections::BTreeSet;
        let (body, walls, mates) = four_notches();
        let d = scx_brep::Document::default();
        let cost = |set: &BTreeSet<scx_brep::FaceId>| {
            let mut budget = Budget::unlimited();
            let more = emptied(&body, set, &mut budget, &mut PlainCx::new().cx(&d)).unwrap();
            (more, budget.used())
        };
        let round_one: BTreeSet<_> = walls.iter().copied().collect();
        let (more, first) = cost(&round_one);
        assert_eq!(more.into_iter().collect::<Vec<_>>(), mates);
        let round_two: BTreeSet<_> = walls.iter().chain(&mates).copied().collect();
        let (nothing, second) = cost(&round_two);
        assert!(nothing.is_empty(), "{nothing:?}");
        assert!(first > 0 && second > 0, "{first} {second}");
        let query = |limit: u64| {
            let mut plain = PlainCx::with_budget(limit);
            emptied_rounds(&body, &walls, &mut plain.cx(&d))
        };
        let whole = first + second;
        let answer = query(whole).unwrap();
        assert_eq!(answer, [mates], "{answer:?}");
        for limit in [first, whole - 1] {
            let spent = query(limit);
            assert!(
                matches!(&spent, Err(e) if format!("{e:?}").contains("Exhausted")),
                "limit {limit} of {whole} ({first} + {second}): {spent:?}"
            );
        }
    }

    /// The six sides of a box, then `more`, asked with a stop that comes at look `stop_at` and a
    /// budget of `limit`: the answer, the looks and the units.
    fn asked(
        more: impl Iterator<Item = LumpBound>,
        limit: u64,
        stop_at: u64,
    ) -> (Result<Option<Vec3>, crate::LocalError>, u64, u64) {
        use scx_num::budget::{Budget, Stop};
        let box_sides = [1.0, -1.0]
            .into_iter()
            .flat_map(|s| [plane(s, 0.0, 0.0), plane(0.0, s, 0.0), plane(0.0, 0.0, s)]);
        let bounds: Vec<LumpBound> = box_sides.chain(more).collect();
        let (mut budget, stop, mut looks) = (Budget::new(limit), Stop::new(), 0);
        let found = super::open_direction_paid(&bounds, 1e-9, &mut |units| {
            looks += 1;
            if looks == stop_at {
                stop.set();
            }
            crate::merge::pay(&mut budget, &stop, units)
        });
        (found, looks, budget.used())
    }

    /// Many flat pieces that look one way cost one look a block to read and nothing more.
    #[test]
    fn repeated_planes_are_read_once() {
        let same = |n| std::iter::repeat_n(plane(0.0, 0.0, 1.0), n);
        let (found, _, alone) = asked(same(0), u64::MAX, 0);
        assert_eq!(found, Ok(None));
        let (found, _, work) = asked(same(4096), u64::MAX, 0);
        assert_eq!(found, Ok(None));
        assert_eq!(work, alone + 64);
        let (found, looks, _) = asked(same(4096), u64::MAX, 30);
        assert!(matches!(found, Err(crate::LocalError::Stopped)));
        assert_eq!(looks, 30);
        let (found, _, spent) = asked(same(4096), 30, 0);
        assert!(found.is_err_and(|e| e.kind() == scx_num::error::ErrorKind::Exhausted));
        assert_eq!(spent, 31);
    }

    /// Planes a hair apart are each their own, and their pairs are paid for, a block at a time and
    /// before they are crossed, whether or not a line comes of them.
    #[test]
    fn pairs_of_nearly_parallel_planes_are_paid_for() {
        let n = 512_u32;
        // so near that no two of them cross in a line
        let near = || (0..n).map(|i| plane(f64::from(i) * 1e-200, 0.0, 1.0));
        let (found, _, work) = asked(near(), u64::MAX, 0);
        assert_eq!(found, Ok(None));
        let pairs = u64::from(n) * u64::from(n - 1) / 2;
        assert!(work >= pairs / 64, "{work}");
        let (found, looks, _) = asked(near(), u64::MAX, work / 2);
        assert!(matches!(found, Err(crate::LocalError::Stopped)));
        assert_eq!(looks, work / 2);
        let (found, _, spent) = asked(near(), work / 2, 0);
        assert!(found.is_err_and(|e| e.kind() == scx_num::error::ErrorKind::Exhausted));
        assert_eq!(spent, work / 2 + 1);
    }

    /// The walk that finds a lump reads each use of its outline a fixed number of times, however
    /// finely it is divided, and ends at the look at which the stop comes.
    #[test]
    fn a_lump_is_found_in_a_line_and_stops_on_the_way() {
        use super::Lump;
        use crate::LocalError;
        use scx_num::budget::{Budget, Stop};
        use scx_num::vector3d::Point3;
        use std::collections::BTreeSet;
        let d = scx_brep::Document::default();
        let walked = |n: u32, stop_at: u64| {
            let ring = |z: f64| {
                (0..n).map(move |i| {
                    let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
                    let (s, c) = scx_num::fmath::sin_cos(a);
                    Point3::new(5.0 * c, 5.0 * s, z)
                })
            };
            let corners: Vec<Point3> = ring(6.0).chain(ring(14.0)).collect();
            let m = n as usize;
            let mut faces: Vec<Vec<usize>> = vec![(0..m).rev().collect(), (m..2 * m).collect()];
            faces.extend((0..m).map(|i| vec![i, (i + 1) % m, m + (i + 1) % m, m + i]));
            let cx = &mut scx_brep::op::PlainCx::new();
            let tool = scx_make::polyhedron(&corners, &faces, &mut cx.cx(&d)).unwrap();
            let (z, x) = (Vec3::Z, Vec3::X);
            let at = scx_num::frame::Frame::new(Point3::new(-20.0, -20.0, 0.0), z, x).unwrap();
            let size = [40.0, 40.0, 10.0].map(scx_num::units::Length::from_mm);
            let plate = scx_make::block(&at, size, &mut cx.cx(&d)).unwrap();
            let less = scx_boolean::BooleanOp::Subtract;
            let b = scx_boolean::boolean(&plate.body, &tool.body, less, &mut cx.cx(&d));
            let b = b.unwrap().body;
            let floor = b.faces().find(|f| {
                let c = f.uv_box().unwrap().mid();
                (f.surface().point(c).z - 6.0).abs() < 1e-9 && f.uses().count() == m
            });
            let del = BTreeSet::from([floor.unwrap().id()]);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut looks = 0;
            let found = Lump::of(&b, &del, &mut |units| {
                looks += 1;
                if looks == stop_at {
                    stop.set();
                }
                crate::merge::pay(&mut budget, &stop, units)
            });
            (found.map(|l| l.unwrap().faces.len()), looks, budget.used())
        };
        let (few, _, work) = walked(60, 0);
        assert_eq!(few, Ok(61));
        let (many, _, more) = walked(480, 0);
        assert_eq!(many, Ok(481));
        assert!(more <= 8 * work, "{work} {more}");
        // in the floor's outline, and in the walls'
        for at in [30, 200] {
            let (found, looks, _) = walked(60, at);
            assert!(matches!(found, Err(LocalError::Stopped)), "{found:?}");
            assert_eq!(looks, at);
        }
    }
}
