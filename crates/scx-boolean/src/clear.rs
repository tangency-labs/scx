// Written for solidcorex. Apache-2.0.
//! The faces that stand clear of a plane face whatever their rims record (PF8400).
//!
//! A record says how far an edge or a vertex may stand from where it is stored, so stage 2 asks
//! for contacts within it. That is an allowance, not a contact. The edge also lies in its faces,
//! and they are no less exact for a loose rim: a post standing 8e-5 off a plate, its corners
//! recorded to 1e-4, stands 8e-5 off it. Taken for a contact, the post's bottom rim was imprinted
//! on the plate while stage 4 read the two planes apart ([`crate::planes::parted`]), and the two
//! sheets inside the rim, 8e-5 apart, were one place to neither: which of them the build kept went
//! by the order of the operands, and one order was refused.
//!
//! So it is decided once, before any contact is made, for each pair of faces of which one has such
//! a record. A face `f` is clear of a plane face `g` where
//! - all of `f`, and all of every face that meets `f` at its rim, is proved farther from `g`'s
//!   plane than the faces' own accuracies reach, on one side of it; and
//! - one of those faces lies wholly within the reach of the records: the sheet beside `g`.
//!
//! Then nothing of the body near `f` comes to `g`: no vertex or edge of `f` meets one of `g`, and
//! stage 4 reads the pair at the faces' own accuracies. The pin comes to the same by drawing in
//! the records of both operands before the Boolean
//! (`operand_tolerances::distinct_parallel_planes`).
//!
//! Why the faces round it: a post sunk 8e-5 into the plate has its bottom as far from the plate's
//! top, but its sides pass through that top, within the record of the rim, and the two do meet
//! there. That pair is read as before, and so is one where nothing is proved. Both faces
//! are held to it alike: each is enclosed along the plane's normal over what it covers in uv, every
//! rounding counted ([`Heights`]), never sampled and never taken to lie on the plane it was drawn
//! or read as. So a plane whose frame starts far off, where its own points round by more than the
//! gap, is told from nothing, and a net is read past its knots as it goes on there.
//!
//! Why a sheet within the records' reach: a block turned against `g` that only comes near it at a
//! loose corner has none, and whether that corner is `g`'s is for the merge to say (#24029): it
//! is read as before. The sheet may be a neighbour of `f`: the sides of the post are clear of the
//! plate too, or its top would be cut along their loose lower edges.
//!
//! The rule names neither operand: a pair is clear if either face is clear of the other.
//!
//! **A strip exactly the resolution wide** (PF13230, #3964). What is thinner than the resolution goes
//! and what is exactly that wide stays (docs/09), but the coincidence is the resolution and a rounding
//! ([`Operands::coincidence`]), so a boss that stands 1e-5 from a hole's wall had its wall taken for
//! the hole's, its foot for the hole's edge and its corners for places on that edge: the strip between
//! them was lost without a word. So two flat faces are two places too where each stands off the other's
//! plane by the resolution or more, less the rounding of the coordinates ([`least_apart_along`]), and
//! by no more than the coincidence where it is nearest. With them go the faces about each that keep to
//! its side of the other's plane as surely. The edges of the two are read, against anything, at that
//! least distance ([`Clear::level`]), and a corner of one body beside the end of the other's edge,
//! clear of that end, is a place on the edge and not its end ([`Clear::off_ends`]).
//!
//! The two walls face the same way and run along each other: the strip is material of one body beside
//! the other's wall. Two that face each other, over a gap between the bodies or an overlap, are read as
//! before.
//!
//! Two that the caller states to lie on one another ([`crate::Fact::FaceOnFace`]) are no such pair:
//! that is judged within the coincidence.
//!
//! Only where one of the two faces has all the faces about it on its own side: the strip then ends
//! where the bodies do. And only where the corners of each, seen across the strip, are on the other's
//! edges, the resolution off them as at a second strip, or well off them: with a second near place at a
//! corner the pair is read as before. So it is where a face about the one lies in the plane of a face
//! about the other and faces the same way ([`flush`]). Where both bodies go on past it, they overlap by
//! the resolution,
//! or an overhang passes over the strip, and the pair is read as before, and so it is where a bent face
//! about either crosses the other's plane: a round that runs off the wall smoothly is within the
//! resolution of it for a stretch. So is one with a wider record, one too far out for the rounding to
//! leave a sixteenth of the resolution, and one with a curved wall.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, UseGeom, Vertex, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::tol::least_apart_along;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::contact::{Contact, On, Parts, Scanned, Touched};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, pay};
use crate::given::Given;
use crate::points::own_end;
use crate::reading::Readings;

/// The pairs of faces proved clear of each other (module docs), `a`'s face first.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Clear {
    /// The pairs.
    pairs: BTreeSet<(FaceId, FaceId)>,
    /// The edges along a strip exactly the resolution wide ([`Clear::strips`]), of `a` and of `b`, with
    /// the least distance at which two places are two there.
    level: [BTreeMap<EdgeId, f64>; 2],
}

impl Clear {
    /// Reads the pairs of `pairs` of which a face has a vertex or an edge recorded past the face's
    /// own accuracy; at any other a contact is within that already.
    ///
    /// perf: a look at each pair's parts; for a pair with such a record and a plane face, one
    /// enclosure of each face round the other along its normal, kept for the operation.
    ///
    /// # Errors
    ///
    /// [`Readings::of`]'s, and [`BooleanError::Cancelled`].
    pub(crate) fn of(
        ops: Operands<'_>,
        touched: &Touched,
        pairs: &[(FaceId, FaceId)],
        given: &Given,
        readings: &mut Readings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut out = Self::default();
        let mut round: BTreeMap<(Side, FaceId), Vec<FaceId>> = BTreeMap::new();
        let mut normals: BTreeMap<(Side, FaceId), Option<Vec3>> = BTreeMap::new();
        let mut heights = Heights::new(ops);
        for &(fa, fb) in pairs {
            let (Some(pa), Some(pb)) = (touched.parts(Side::A, fa), touched.parts(Side::B, fb))
            else {
                continue;
            };
            if !pa.has_wide() && !pb.has_wide() {
                continue;
            }
            stop.check()?;
            // every record of the two, as stage 2 asks for their contacts
            let widest = |parts: &Parts| parts.accuracy_by(|_, _| Ok(true));
            let reach = ops.coincidence(widest(pa)?, widest(pb)?);
            for (side, f, parts, g) in [(Side::A, fa, pa, fb), (Side::B, fb, pb, fa)] {
                let on = (side.other(), g);
                let n = if let Some(&n) = normals.get(&on) {
                    n
                } else {
                    let n = normal(ops, on, readings, budget, stop)?;
                    *normals.entry(on).or_insert(n)
                };
                let Some(n) = n else {
                    continue;
                };
                let star = match round.entry((side, f)) {
                    Entry::Occupied(kept) => kept.into_mut(),
                    Entry::Vacant(new) => {
                        new.insert(star(ops, side, f, parts, &mut |n| pay(n, budget, stop))?)
                    }
                };
                if heights.clear(side, star, on, n, reach) {
                    out.pairs.insert((fa, fb));
                    break;
                }
            }
        }
        out.strips(
            ops,
            touched,
            pairs,
            given,
            &mut heights,
            readings,
            budget,
            stop,
        )?;
        Ok(out)
    }

    /// Adds the pairs about each strip exactly the resolution wide (module docs).
    ///
    /// perf: a look at the two normals of each pair ([`alike`]), and at a place on each plane where they face
    /// alike ([`near`]): a unit for every 64 pairs of the first and every 16 of the second. Only for two that
    /// stand the resolution apart by that look, one enclosure of each face at their corners along the two normals.
    ///
    /// # Errors
    ///
    /// [`Readings::of`]'s, [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
    #[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
    fn strips(
        &mut self,
        ops: Operands<'_>,
        touched: &Touched,
        pairs: &[(FaceId, FaceId)],
        given: &Given,
        heights: &mut Heights<'_>,
        readings: &mut Readings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let reach = ops.coincidence(None, None);
        let mut looks = Scanned::default();
        looks.pass(given.faces().len(), budget)?;
        let stated: BTreeSet<(FaceId, FaceId)> = given.faces().collect();
        let size = ops.size();
        for &(fa, fb) in pairs {
            stop.check()?;
            looks.pass(1, budget)?;
            let (Some(a), Some(b)) = (ops.a.face(fa), ops.b.face(fb)) else {
                continue;
            };
            if stated.contains(&(fa, fb)) || !alike(a, b) {
                continue;
            }
            // a place on the plane of each
            looks.pass(4, budget)?;
            if !(near(a, b, reach, size) && near(b, a, reach, size)) {
                continue;
            }
            let (Some(pa), Some(pb)) = (touched.parts(Side::A, fa), touched.parts(Side::B, fb))
            else {
                continue;
            };
            pay((pa.edges.len() + pb.edges.len()) as u64, budget, stop)?;
            let widest = |parts: &Parts| parts.accuracy_by(|_, _| Ok(true));
            if ops.coincidence(widest(pa)?, widest(pb)?) > reach {
                continue;
            }
            let (Some(na), Some(nb)) = (
                normal(ops, (Side::A, fa), readings, budget, stop)?,
                normal(ops, (Side::B, fb), readings, budget, stop)?,
            ) else {
                continue;
            };
            let ends = [(Side::A, fa, pa, nb, fb), (Side::B, fb, pb, na, fa)];
            // Both faces, each off the other's plane by the resolution where it is nearest.
            let mut least = f64::INFINITY;
            let mut strip = true;
            for &(side, f, _, n, g) in &ends {
                let Some(off) = heights.off((side, f), (side.other(), g), n, budget, stop)? else {
                    strip = false;
                    break;
                };
                least = least.min(off.least);
                strip &= off.is_two() && off.gap <= reach;
            }
            if !strip {
                continue;
            }
            // One edge of each at a time against the corners of the other, across the strip.
            let mut charge = |n| pay(n, budget, stop);
            if skewed((ops.a, pa), (ops.b, pb), na, reach, &mut charge)?
                || skewed((ops.b, pb), (ops.a, pa), nb, reach, &mut charge)?
            {
                continue;
            }
            // The faces about each that keep to its side of the other's plane.
            let (mut whole, mut bent) = (false, false);
            let mut found = Vec::new();
            for &(side, f, parts, n, g) in &ends {
                let mut all = true;
                for h in star(ops, side, f, parts, &mut |n| pay(n, budget, stop))? {
                    let off = heights.off((side, h), (side.other(), g), n, budget, stop)?;
                    // An enclosure of a curved wall may fall short of the plane its rim keeps to by more
                    // than the coordinates round, so half the strip tells the side.
                    all &= off.is_some_and(|off| off.gap > 0.5 * off.least);
                    if off.is_some_and(Off::is_two) {
                        found.push(match side {
                            Side::A => (h, g),
                            Side::B => (g, h),
                        });
                    } else if normal(ops, (side, h), readings, budget, stop)?.is_none() {
                        // a round may run off the wall smoothly, within the strip of the other yet
                        bent = true;
                    }
                }
                whole |= all;
            }
            // Where both bodies go on past the strip they overlap there, or may: read as before.
            if !whole || bent {
                continue;
            }
            if flush(ops, [(fa, pa), (fb, pb)], least, &mut |n| {
                pay(n, budget, stop)
            })? {
                continue;
            }
            self.pairs.extend(found);
            for ((_, _, parts, ..), level) in ends.iter().zip(&mut self.level) {
                for &e in &parts.edges {
                    let at = level.entry(e).or_insert(least);
                    *at = at.min(least);
                }
            }
        }
        Ok(())
    }

    /// How near a place of the other operand is to be to be on `side`'s edge `e`, where that is an edge
    /// of a strip exactly the resolution wide: under the least distance of two places.
    pub(crate) fn level(&self, side: Side, e: EdgeId) -> Option<f64> {
        let [a, b] = &self.level;
        let level = match side {
            Side::A => a,
            Side::B => b,
        };
        level.get(&e).copied()
    }

    /// Whether the faces `fa` of `a` and `fb` of `b` are clear of each other.
    pub(crate) fn faces(&self, fa: FaceId, fb: FaceId) -> bool {
        self.pairs.contains(&(fa, fb))
    }

    /// Whether two entities, `side`'s in the faces `mine` and the other's in `theirs`, are proved
    /// apart: each lies in all its own faces, and one of the one's is clear of one of the other's.
    /// A unit for each pair of faces compared, `charge` told before.
    ///
    /// # Errors
    ///
    /// `charge`'s.
    pub(crate) fn part<E>(
        &self,
        side: Side,
        mine: &[FaceId],
        theirs: &[FaceId],
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<bool, E> {
        any_pair(mine, theirs, charge, |&f, &g| match side {
            Side::A => self.faces(f, g),
            Side::B => self.faces(g, f),
        })
    }

    /// Marks each contact whose edge member stands beside an end of its edge while the other member is clear
    /// of that end: the place is on the edge, the resolution from the end, and not the end
    /// ([`Contact`]'s `off_end`). A tool's corner over a cube's corner, on the cube's upright edge, is one.
    ///
    /// Where both members stand beside ends, and those are two places, the contact is at the end it is
    /// nearer to and off the other. As near to both, within the rounding of the copies, it is off both, as
    /// [`crate::points::as_vertex`] reads two ends past coincidence.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
    pub(crate) fn off_ends(
        &self,
        ops: Operands<'_>,
        contacts: &mut [Contact],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        if self.is_empty() {
            return Ok(());
        }
        let round = ops.coincidence(None, None) - ops.a.resolution().zone().mm();
        let charge = &mut |n| pay(n, budget, stop);
        for c in contacts {
            charge(1)?;
            if c.off_end.contains(&true) {
                continue;
            }
            // Both ends are read before either mark is made, so that no side is asked first.
            let ends = Side::BOTH.map(|side| own_end(ops, side, c));
            let mut off = [false; 2];
            for ((side, [mine, theirs]), off) in Side::BOTH
                .into_iter()
                .zip([ends, [ends[1], ends[0]]])
                .zip(&mut off)
            {
                let on = |side| match side {
                    Side::A => c.members[0].on,
                    Side::B => c.members[1].on,
                };
                let (On::Edge { .. }, Some((end, far))) = (on(side), mine) else {
                    continue;
                };
                let other = side.other();
                let faces = match (on(other), theirs) {
                    // at its own end, or nearer to that than the other member is to its own
                    (_, Some((_, past))) if far <= round || far + round < past => continue,
                    (_, Some((w, _))) => walls_within(ops, other, w.id(), charge)?,
                    (On::Edge { edge, .. }, None) => faces_of(ops, other, edge, charge)?,
                    (On::Vertex(_) | On::Face { .. }, None) => continue,
                };
                let at_end = walls_within(ops, side, end.id(), charge)?;
                *off = self.part(side, &at_end, &faces, charge)?;
            }
            c.off_end = off;
        }
        Ok(())
    }

    /// Whether nothing is proved, so that a caller need not look up an entity's faces.
    pub(crate) fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }
}

/// The normal of the plane the face `on` lies in, or is read as; only a direction to measure
/// along: nothing is taken from the plane itself.
pub(crate) fn normal(
    ops: Operands<'_>,
    on: (Side, FaceId),
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BooleanError> {
    let Some(face) = ops.of(on.0).face(on.1) else {
        return Ok(None);
    };
    if let Surface::Plane(p) = face.surface() {
        return Ok(Some(p.frame().z().as_vec()));
    }
    let read = readings.of(ops, on.0, face, budget, stop)?;
    Ok(read.and_then(|r| match r.surface() {
        Surface::Plane(p) => Some(p.frame().z().as_vec()),
        _ => None,
    }))
}

/// The face `f` of `side` and every face at a vertex of its rim, paid as [`walls_within`].
fn star<E>(
    ops: Operands<'_>,
    side: Side,
    f: FaceId,
    parts: &Parts,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<FaceId>, E> {
    let mut faces = vec![f];
    for &v in &parts.vertices {
        faces.extend(walls_within(ops, side, v, charge)?);
    }
    faces.sort_unstable();
    faces.dedup();
    Ok(faces)
}

/// The faces at vertex `v` of `side`, each once, in id order: [`crate::contact::walls_at`], each edge there
/// paid for before it is read, two units or one for each of its fins.
///
/// # Errors
///
/// `charge`'s.
pub(crate) fn walls_within<E>(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<FaceId>, E> {
    let mut faces = Vec::new();
    for e in ops.of(side).vertex(v).into_iter().flat_map(Vertex::edges) {
        let fins = e.fins();
        charge(fins.len().max(2) as u64)?;
        faces.extend(fins.map(|fin| fin.face));
    }
    faces.sort_unstable();
    faces.dedup();
    Ok(faces)
}

/// The faces of edge `e` of `side`, a unit each ([`Brep::edge_faces`]).
///
/// # Errors
///
/// `charge`'s.
pub(crate) fn faces_of<E>(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<FaceId>, E> {
    let fins = ops.of(side).edge(e).map_or(0, |e| e.fins().len());
    charge(fins as u64)?;
    Ok(ops.of(side).edge_faces(e))
}

/// How many pairs, or entries, are looked at between two looks at the stop.
const BLOCK: usize = 256;

/// Whether `hit` holds for one of `xs` with one of `ys`, in order. `charge` is told of each [`BLOCK`] of
/// pairs, a unit each, before they are looked at: within a row too, however long it is.
fn any_pair<X, Y, E>(
    xs: &[X],
    ys: &[Y],
    charge: &mut impl FnMut(u64) -> Result<(), E>,
    mut hit: impl FnMut(&X, &Y) -> bool,
) -> Result<bool, E> {
    if ys.is_empty() {
        return Ok(false);
    }
    for x in xs {
        for block in ys.chunks(BLOCK) {
            charge(block.len() as u64)?;
            if block.iter().any(|y| hit(x, y)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// What `read` gives of each of `xs`, where it gives something, `charge` told of each [`BLOCK`] of them first.
fn each<X, Y, E>(
    xs: &[X],
    charge: &mut impl FnMut(u64) -> Result<(), E>,
    mut read: impl FnMut(&X) -> Option<Y>,
) -> Result<Vec<Y>, E> {
    let mut out = Vec::new();
    for block in xs.chunks(BLOCK) {
        charge(block.len() as u64)?;
        out.extend(block.iter().filter_map(&mut read));
    }
    Ok(out)
}

/// The faces' heights along the normals of the planes they are held against, each read once.
struct Heights<'a> {
    ops: Operands<'a>,
    /// A face's height ([`height`]) along the normal of the plane face named second.
    read: BTreeMap<[(Side, FaceId); 2], Option<Ivl>>,
    /// The operands' [`farthest`] coordinates, read once asked for.
    far: Option<[f64; 3]>,
}

impl<'a> Heights<'a> {
    const fn new(ops: Operands<'a>) -> Self {
        let read = BTreeMap::new();
        Self {
            ops,
            read,
            far: None,
        }
    }

    fn of(&mut self, face: (Side, FaceId), on: (Side, FaceId), n: Vec3) -> Option<Ivl> {
        let ops = self.ops;
        *self
            .read
            .entry([face, on])
            .or_insert_with(|| height(ops.of(face.0).face(face.1)?, n))
    }

    /// How far the face `f` is off the plane of the flat face `on`, whose normal is `n`, on one side of
    /// it. `None` where a face has no enclosure, or two places are not told apart so far out.
    fn off(
        &mut self,
        f: (Side, FaceId),
        on: (Side, FaceId),
        n: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Off>, BooleanError> {
        // as in [`Self::clear`]
        const UNIT: f64 = 1.0 - 8.0 * f64::EPSILON;
        for face in [f, on] {
            if !self.read.contains_key(&[face, on]) {
                pay_for(self.ops, face, budget, stop)?;
            }
        }
        let (Some(level), Some(h)) = (self.of(on, on, n), self.of(f, on, n)) else {
            return Ok(None);
        };
        let far = *self.far.get_or_insert_with(|| farthest(self.ops));
        let least = least_apart_along(self.ops.a.resolution(), n, far);
        let off = h - level;
        Ok(least.map(|least| Off {
            gap: off.lo.max(-off.hi) * UNIT,
            least: least.mm(),
        }))
    }

    /// Whether each of `side`'s faces `star` is proved farther from the face `on`, whose plane has
    /// the normal `n`, than their own accuracies reach, all on one side of it, one of them wholly
    /// within `reach` of it.
    fn clear(
        &mut self,
        side: Side,
        star: &[FaceId],
        on: (Side, FaceId),
        n: Vec3,
        reach: f64,
    ) -> bool {
        // the unit normal's own rounding: what is apart by `d` along it is `d` over its length
        const UNIT: f64 = 1.0 - 8.0 * f64::EPSILON;
        let (Some(theirs), Some(level)) = (self.ops.of(on.0).face(on.1), self.of(on, on, n)) else {
            return false;
        };
        let (mut above, mut below, mut sheet) = (true, true, false);
        for &f in star {
            let (Some(face), Some(h)) = (self.ops.of(side).face(f), self.of((side, f), on, n))
            else {
                return false;
            };
            let off = h - level;
            let band = self.ops.coincidence(face.accuracy(), theirs.accuracy());
            above &= off.lo * UNIT > band;
            below &= -off.hi * UNIT > band;
            if !above && !below {
                return false;
            }
            sheet |= off.mag() <= reach;
        }
        sheet && (above || below)
    }
}

/// How far a face is off a plane ([`Heights::off`]).
#[derive(Clone, Copy)]
struct Off {
    /// No place of it is nearer than this; negative where it may reach the plane.
    gap: f64,
    /// The least distance at which two places parted so are two ([`least_apart_along`]).
    least: f64,
}

impl Off {
    /// Whether every place of the face is another than any of the plane.
    fn is_two(self) -> bool {
        self.gap >= self.least
    }
}

/// The largest `|x|`, `|y|` and `|z|` of the operands.
fn farthest(ops: Operands<'_>) -> [f64; 3] {
    let boxes = [ops.a, ops.b].into_iter().filter_map(Brep::bounding_box);
    boxes
        .flat_map(|b| [b.min(), b.max()])
        .fold([0.0_f64; 3], |[x, y, z], p| {
            [x.max(p.x.abs()), y.max(p.y.abs()), z.max(p.z.abs())]
        })
}

/// Pays for enclosing the face: its uses, loop by loop from their stored numbers, and the points of its net.
fn pay_for(
    ops: Operands<'_>,
    (side, f): (Side, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(face) = ops.of(side).face(f) else {
        return Ok(());
    };
    for l in face.loops() {
        pay(l.uses().len() as u64, budget, stop)?;
    }
    if let Surface::Nurbs(n) = face.surface() {
        pay(n.points().points().len() as u64, budget, stop)?;
    }
    Ok(())
}

/// Pays for the first read of a flat face's uv box, which is kept: a net is read by its corners ([`place`]).
fn boxed_within<E>(face: Face<'_>, charge: &mut impl FnMut(u64) -> Result<(), E>) -> Result<(), E> {
    if matches!(face.surface(), Surface::Plane(_)) {
        for u in face.uses() {
            charge(1 + u.geom().stored_points())?;
        }
        face.uv_box_by(charge)?;
    }
    Ok(())
}

/// The unit normal of a flat face out of the solid, as its frame or its net's corners show it. Nothing is
/// proved by it. `None` for any other surface, and for a face with solid on both sides or on neither.
fn facing(f: Face<'_>) -> Option<Vec3> {
    let solid = |side| f.shell(side).region().is_solid();
    let out = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return None,
    };
    let n = match f.surface() {
        Surface::Plane(p) => p.frame().z().as_vec(),
        Surface::Nurbs(net) => {
            let [a, b, c, d] = corners(net)?;
            *(c - a).cross(b - d).normalized()?
        }
        _ => return None,
    };
    Some(n * out)
}

/// The corners of a net's points, in order round it.
fn corners(net: &scx_nurbs_surface::NurbsSurface<3>) -> Option<[Point3; 4]> {
    let points = net.points();
    let (rows, cols) = (points.rows().len(), points.rows().next()?.len());
    let at = |i: usize, j: usize| points.get(i, j).map(|p| Point3::new(p[0], p[1], p[2]));
    Some([
        at(0, 0)?,
        at(0, cols - 1)?,
        at(rows - 1, cols - 1)?,
        at(rows - 1, 0)?,
    ])
}

/// A place in a flat face, as [`facing`] reads its normal.
fn place(f: Face<'_>) -> Option<Point3> {
    match f.surface() {
        Surface::Plane(p) => Some(p.point(f.uv_box()?.mid())),
        Surface::Nurbs(net) => corners(net).map(|[a, ..]| a),
        _ => None,
    }
}

/// Whether a face about the one of two faces along a strip and a face about the other lie in one plane and face
/// the same way, nearer than two places are (`least`), as the sides of a cube and of the same cube moved by
/// the resolution. What is left between
/// them there is in the other body's plane, within coincidence of it all over and bounded by no cut, so
/// nothing tells its side.
///
/// It is an exclusion near flush, not a proof of it: a lean of up to [`ALONG`] passes, and the distance is taken
/// at one place, so two sides that part farther on are read as before too.
fn flush(
    ops: Operands<'_>,
    [(fa, pa), (fb, pb)]: [(FaceId, &Parts); 2],
    least: f64,
    charge: &mut impl FnMut(u64) -> Result<(), BooleanError>,
) -> Result<bool, BooleanError> {
    let mut about = star(ops, Side::A, fa, pa, charge)?;
    let mut theirs = star(ops, Side::B, fb, pb, charge)?;
    about.retain(|&f| f != fa);
    theirs.retain(|&f| f != fb);
    let about = each(&about, charge, |&f| ops.a.face(f))?;
    let theirs = each(&theirs, charge, |&g| ops.b.face(g))?;
    for &f in about.iter().chain(&theirs) {
        boxed_within(f, charge)?;
    }
    any_pair(&about, &theirs, charge, |&f, &g| {
        let level = || {
            let (p, q, n) = (place(f)?, place(g)?, facing(g)?);
            Some((p - q).dot(n).abs() < least)
        };
        alike(f, g) && level() == Some(true)
    })
}

/// Whether a corner of one flat face stands beside a straight edge of the other, seen along the normal `n`,
/// neither on it, nor the resolution off it as at a second strip, nor three times `reach` off: another near
/// place at the strip, which this rule doesn't read.
fn skewed(
    (one, edges): (&Brep, &Parts),
    (other, corners): (&Brep, &Parts),
    n: Vec3,
    reach: f64,
    charge: &mut impl FnMut(u64) -> Result<(), BooleanError>,
) -> Result<bool, BooleanError> {
    let place = |b: &Brep, v| b.vertex(v).map(Vertex::point);
    let zone = one.resolution().zone().mm();
    // `reach` is the resolution and the rounding of the copies
    let round = 4.0 * (reach - zone);
    let flat = |v: Vec3| v - n * v.dot(n);
    let sides = each(&edges.edges, charge, |&e| {
        let line = |e: &Edge<'_>| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        };
        let ends = one.edge(e).filter(line).map(Edge::ends);
        let [v, w] = ends?;
        let (p, q) = (place(one, v)?, place(one, w)?);
        let along = flat(q - p);
        Some((p, along, along.dot(along)))
    })?;
    let corners = each(&corners.vertices, charge, |&v| place(other, v))?;
    any_pair(&sides, &corners, charge, |&(p, along, long), &v| {
        let off = flat(v - p);
        let t = if long > 0.0 {
            (off.dot(along) / long).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let aside = (off - along * t).length();
        aside > round && (aside - zone).abs() > round && aside < 3.0 * reach
    })
}

/// How far two walls may lean and still run along each other with a strip between them. Of two that lean
/// more, only an edge is the resolution from the other's plane.
const ALONG: f64 = 1e-3;

/// Whether two flat faces face the same way and run along each other ([`ALONG`]), by [`facing`].
fn alike(f: Face<'_>, g: Face<'_>) -> bool {
    let (Some(m), Some(n)) = (facing(f), facing(g)) else {
        return false;
    };
    m.dot(n) > 0.0 && m.cross(n).length() <= ALONG
}

/// Whether the flat face `f`, [`alike`] with `g`, may stand the resolution from `g`'s plane where it is
/// nearest, neither farther nor in it: a look that keeps every other pair from being paid for. It is read at a
/// place on the plane of each, and allows for what the two lean from there to the farthest place of a face whose
/// coordinates are within `size`, so it turns no pair away that the enclosures after it would take.
fn near(f: Face<'_>, g: Face<'_>, reach: f64, size: f64) -> bool {
    let (Some(m), Some(n)) = (facing(f), facing(g)) else {
        return false;
    };
    let on = |f: Face<'_>| match f.surface() {
        Surface::Plane(p) => Some(p.frame().origin()),
        Surface::Nurbs(net) => corners(net).map(|[a, ..]| a),
        _ => None,
    };
    let (Some(p), Some(q)) = (on(f), on(g)) else {
        return false;
    };
    let off = (p - q).dot(n).abs();
    let slack = m.cross(n).length() * (2.0 * size + p.to_vec().length());
    off + slack > 0.5 * reach && off <= 2.0 * reach + slack
}

/// An enclosure of `n . p` over the points `p` of `face`, rounded outward:
/// - on a plane, where it is affine in uv, the hull of its loops' ([`rim_height`]);
/// - on a net over its knots, that of the control points of the pieces the face meets, with their
///   rounding ([`scx_nurbs_surface::NurbsSurface::visit_hulls_over`]);
/// - on a cylinder, its axis's with the radius by the share of `n` across it;
/// - on any other surface, and on a net the face passes the knots of, the surface's own range over
///   the face's uv box, what it goes on as past them included ([`Surface::range_along`]).
///
/// `None` where the face has no uv box or the surface no enclosure over it.
pub(crate) fn height(face: Face<'_>, n: Vec3) -> Option<Ivl> {
    let over = face.uv_cover()?;
    let read = match face.surface() {
        Surface::Plane(_) => rim_height(face, n)?,
        surface => height_over(surface, &over, n)?,
    };
    read.is_finite().then_some(read)
}

/// [`height`] of the part of `surface` over `over`.
fn height_over(surface: &Surface, over: &Extent2d, n: Vec3) -> Option<Ivl> {
    if let Surface::Nurbs(net) = surface {
        let d = net.domain();
        // a net repeats its pieces along a direction it has a period in
        let u = net.period(ParamAxis::U).is_some()
            || d.x_min() <= over.x_min() && over.x_max() <= d.x_max();
        let v = net.period(ParamAxis::V).is_some()
            || d.y_min() <= over.y_min() && over.y_max() <= d.y_max();
        let mut held: Option<Ivl> = None;
        let whole = (u && v).then(|| {
            net.visit_hulls_over(over, |hull| {
                let h = hull.range_along(n);
                held = Some(held.map_or(h, |x| x.hull(h)));
                Some(())
            })
        });
        if whole.flatten().is_some() && held.is_some() {
            return held;
        }
    }
    let range = surface.range_along(n, *over)?;
    let Surface::Cylinder(c) = surface else {
        return Some(range);
    };
    // The coordinates of a turned wall each swing by its radius, though `n . p` along its axis does not:
    // it is the axis's, and the radius by the share of `n` across it.
    let (f, [x, y, z]) = (c.frame(), [n.x, n.y, n.z].map(Ivl::from));
    let dot = |[a, b, c]: [f64; 3]| x * Ivl::from(a) + y * Ivl::from(b) + z * Ivl::from(c);
    let along = |a: Vec3| dot([a.x, a.y, a.z]);
    let o = f.origin();
    let r = Ivl::from(c.radius().mm());
    let across = along(f.x().as_vec()).mag() + along(f.y().as_vec()).mag();
    let axis = dot([o.x, o.y, o.z]) + Ivl::new(over.y_min(), over.y_max()) * along(f.z().as_vec());
    let swing = r * Ivl::from(across.next_up()) * Ivl::new(-1.0, 1.0);
    Some(range.narrowed(axis + swing))
}

/// [`height`] of a plane face from its loops: a straight pcurve's at its ends, any other's over
/// the box of its enclosure.
fn rim_height(face: Face<'_>, n: Vec3) -> Option<Ivl> {
    let at = |p: Point2<Ivl>| {
        let over = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
        face.surface().range_along(n, over)
    };
    let mut held: Option<Ivl> = None;
    for u in face.uses() {
        let h = match u.geom() {
            UseGeom::Point(p) => at(Point2::new(Ivl::from(p.x), Ivl::from(p.y)))?,
            UseGeom::Pcurve { curve, interval } => {
                let (s, e) = (interval.min(), interval.max());
                if matches!(curve, Curve2::Line(_)) {
                    let end = |t: f64| at(curve.point_over(Ivl::from(t)));
                    end(s)?.hull(end(e)?)
                } else {
                    at(curve.enclose_over(s, e))?
                }
            }
        };
        held = Some(held.map_or(h, |x| x.hull(h)));
    }
    held
}

#[cfg(test)]
mod tests;
