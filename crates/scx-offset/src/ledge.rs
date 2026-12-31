// Written for solidcorex. Apache-2.0.
//! A ledge narrower than the wall, beside a shell's opening (row `PF13047`; the reference's cure of
//! the same event is solidcore#41960).
//!
//! **The event.** A ledge L has an edge with an open face O, and an edge with a side F that turns down
//! from it. Inset by the wall, L goes down and F comes in. Where L is narrower than the wall, F's inset
//! passes O before it comes up to L's: the cavity then reaches up between the two through O, and
//! over the height from L's inset to L there is only the ledge's width left between it and F.
//!
//! **What is right.** The wall behind F stands up to F's own end, which is L. The cavity made with L
//! inset lacks that piece of the wall alone, for L's inset cuts F's below it. The cavity made with L left
//! where it is has it: F's inset runs up to L there. It lacks the wall under L, which the first one has.
//! So the cavity is what the two have in common, and the shell is the two shells united. Where no
//! wall passes an opening the second shell adds nothing to the first, so a ledge taken for narrow that is
//! none changes no shell. Ledges that meet are left where they are together: the walls behind their sides
//! run up to both.
//!
//! Outwards the same holds of the space outside: a boss lower than the wall, open at its top, has
//! the wall over the face it stands on end at the boss's sides.
//!
//! **Where.** Not at every narrow ledge: beside a rounded edge the wall is whole all the same. The shell made is
//! asked at a few points under each whether it has the wall there ([`short`]), and is left alone where it has.
//!
//! **Not built**, and refused by the narrowest ledge's name, where the second shell is refused, closes the
//! opening or lacks the wall as the first does: a ledge that runs from end to end under a leaning opening, a lip
//! under one between two blocks, some chamfered lips, two bars whose ends overlap, one of them open.
//!
//! Nothing in this reads the kind of a surface: a round or slanted opening and a net go the same way as
//! an upright plane.
//!
//! perf: a shell with such a ledge is two shells and their union. A shell without one pays a look at the edges of the
//! faces beside its openings: a few units each between flat faces that stand further apart than the wall needs, 18
//! feet and three normals at each beside others. A narrow ledge between flat faces pays for each flat face round it once
//! for every stretch that those before it part the ledge into, and for a point in each stretch.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, PointClass, classify_point_under, edge_closest_point, face_uv, outward_normal_near,
};
use scx_boolean::{BooleanOp, uncontacted};
use scx_brep::op::{Cx, Done, WarningKind};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, Origin, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::between::{outward_flat, read as pay};
use crate::error::{OffsetDefect, OffsetError};
use crate::join::counted;
use crate::planar::folds::composed;
use crate::shell::Shelled;

/// A ledge narrower than the wall.
#[derive(Clone, Debug)]
pub(crate) struct Ledge {
    face: FaceId,
    /// The side that turns down from it, and the open face.
    beside: [FaceId; 2],
    /// A wall that passes the opening nowhere the ledge was read: no wall over the largest that does not.
    largest: f64,
    /// Points that a whole wall holds, just under the ledge at the readings that are too narrow.
    under: Vec<Under>,
}

impl Ledge {
    /// The shell refused for the ledge.
    const fn refusal(&self) -> OffsetError {
        OffsetError::FaceCloses {
            face: self.face,
            beside: self.beside,
            largest: Length::from_mm(self.largest),
        }
    }
}

/// The shell refused for the narrowest of `ledges`.
pub(crate) fn refusal(ledges: &[Ledge]) -> Option<OffsetError> {
    let least = |a: &&Ledge, b: &&Ledge| a.largest.total_cmp(&b.largest);
    ledges.iter().min_by(least).map(Ledge::refusal)
}

/// Half a degree, by its sine: two faces that meet at less are smooth there, and neither turns down from the other.
const SMOOTH: f64 = 0.008_726_535;

/// The least sine between two flat faces that their planes alone are trusted at: a degree more than [`SMOOTH`]'s half.
const STEEP: f64 = 0.026_176_948;

/// How many points of an edge are read, its ends among them.
const POINTS: u32 = 9;

fn read(e: BodyqError) -> Option<OffsetError> {
    match e.kind() {
        ErrorKind::Exhausted => Some(OffsetError::Exhausted),
        ErrorKind::Cancelled => Some(OffsetError::Stopped),
        ErrorKind::Defect => Some(OffsetError::Defect(OffsetDefect::Query(e))),
        _ => None,
    }
}

/// The value read, `None` where the read is refused: a stop, a spent budget and a defect are the shell's.
fn or_none<T>(x: Result<T, BodyqError>) -> Result<Option<T>, OffsetError> {
    match x {
        Ok(x) => Ok(Some(x)),
        Err(e) => read(e).map_or(Ok(None), Err),
    }
}

fn points(body: &Brep, e: EdgeId) -> Vec<Point3> {
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    match &edge.geometry().shape {
        EdgeShape::Curve { curve, interval } => (0..POINTS)
            .map(|i| f64::from(i) / f64::from(POINTS - 1))
            .map(|i| curve.point(interval.min() + interval.length() * i))
            .collect(),
        EdgeShape::Collapsed => vec![edge.start().point()],
    }
}

/// How wide a ledge has to be for each unit of the wall, that the inset of its side does not pass the opening
/// anywhere from the ledge's inset up to the ledge. `level`, `side` and `open` are the outward normals.
///
/// In the section across the ledge the side's inset meets the ledge `1 / s` from the side's edge, and the
/// ledge's inset `(1 - c) / s` from it, for `c` and `s` the cosine and sine between the two normals. The
/// opening stands `cot` nearer to the side at that depth, for `cot` that of its own two.
fn rate(level: Vec3, side: Vec3, open: Vec3) -> f64 {
    let (c, s) = (level.dot(side), level.cross(side).length());
    let cot = level.dot(open) / level.cross(open).length();
    (1.0 / s).max((1.0 - c) / s + cot)
}

/// A point under a ledge that a whole wall holds, if the side stands before it.
#[derive(Clone, Copy, Debug)]
struct Under {
    at: Point3,
    /// The places where the side has to stand, or the point is past the side's end and no wall of it: the one that the
    /// point is behind, and for a point behind none of it squarely one as deep as the wall.
    behind: [Option<Point3>; 2],
    /// From a place on the side out to a point clear of the resolution.
    clear: Vec3,
}

/// How far from a side the points on either side of it are: a part of the wall `d`, and clear of the resolution `tol`,
/// within which a point is on the side itself.
fn off(d: f64, tol: f64) -> f64 {
    (d / 64.0).max(2.0 * tol)
}

/// How deep under a ledge the wall is looked at, in parts of the wall: another wall may hold the piece just under it.
const DEPTHS: [f64; 4] = [0.0625, 0.375, 0.625, 0.875];

/// The depths from 0 to `d` between which the side's inset passes the opening, for `short` how far it does at the
/// ledge and `closing` how much less for each unit down. `None` where there are none.
fn passed(d: f64, short: f64, closing: f64) -> Option<[f64; 2]> {
    let [mut top, mut foot] = [0.0, d];
    if closing > 0.0 {
        foot = d.min(short / closing);
    } else if closing < 0.0 {
        // an opening that leans away over the ledge comes nearer to the side on the way down
        top = 0.0_f64.max(short / closing);
    } else if short <= 0.0 {
        return None;
    }
    (top < foot).then_some([top, foot])
}

/// Points under the ledge that the whole wall `d` behind its side holds and one no thicker than the ledge
/// does not: half way between the opening, carried on down to that depth, and the wall's inset. All are at depths at
/// which the inset passes the opening ([`passed`]), and none where it does nowhere under the ledge.
fn below(
    [d, tol]: [f64; 2],
    [up, side, open]: [Vec3; 3],
    at_side: Point3,
    at_open: Point3,
) -> impl Iterator<Item = Under> {
    let cot = |n: Vec3| up.dot(n) / up.cross(n).length();
    let sine = up.cross(side).length();
    // out along the ledge, square to the side's edge
    let out = (side - up * up.dot(side)) / sine;
    // the opening and the wall's inset, in along the ledge from that edge, and how much less they are for each unit down
    let (width, of_open) = (out.dot(at_side - at_open), cot(open));
    let (inset, of_side) = (d / sine, cot(side));
    let span = passed(d, inset - width, of_side - of_open);
    let depths = span.map(|[top, foot]| DEPTHS.map(|part| top + part * (foot - top)));
    depths.into_iter().flatten().filter_map(move |depth| {
        let foot = -depth * of_side;
        let from = (width - depth * of_open).max(foot);
        let to = inset - depth * of_side;
        let at = at_side - up * depth - out * (0.5 * (from + to));
        let behind = [Some(at + side * side.dot(at_side - at)), None];
        let clear = side * off(d, tol);
        (depth > 0.0 && from < to).then_some(Under { at, behind, clear })
    })
}

/// A convex piece of space, by the corners of each of its flat sides.
#[derive(Clone, Debug)]
struct Cell(Vec<Vec<Point3>>);

impl Cell {
    /// The box round `at` along three axes square to each other, between two places on each.
    fn between(at: Point3, [x, y, z]: [Vec3; 3], [a, b, c]: [[f64; 2]; 3]) -> Self {
        // the two sides across `n`, each round the spans along the other two
        let pair = |(n, [n0, n1]): (Vec3, [f64; 2]),
                    (u, [u0, u1]): (Vec3, [f64; 2]),
                    (v, [v0, v1]): (Vec3, [f64; 2])| {
            [n0, n1].map(|d| {
                [[u0, v0], [u0, v1], [u1, v1], [u1, v0]]
                    .map(|[i, j]| at + n * d + u * i + v * j)
                    .to_vec()
            })
        };
        let (x, y, z) = ((x, a), (y, b), (z, c));
        Self([pair(x, y, z), pair(y, z, x), pair(z, x, y)].concat())
    }

    fn corners(&self) -> impl Iterator<Item = Point3> {
        self.0.iter().flatten().copied()
    }

    /// The least and the greatest of how far its corners are along `n` from `at`.
    fn reach(&self, at: Point3, n: Vec3) -> [f64; 2] {
        let far = self.corners().map(|p| n.dot(p - at));
        far.fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
            [a.min(x), b.max(x)]
        })
    }

    /// The mean of its corners, which is inside it.
    fn middle(&self) -> Option<Point3> {
        let first = self.corners().next()?;
        let (sum, n) = self.corners().fold((Vec3::ZERO, 0.0), |(sum, n), p| {
            (sum + (p - first), n + 1.0)
        });
        Some(first + sum / n)
    }

    /// What of it is behind the plane through `at` with the normal `n`, and what is before it. Corners within
    /// `tiny` of the plane are on it.
    fn parted(self, at: Point3, n: Vec3, tiny: f64) -> [Option<Self>; 2] {
        let [least, most] = self.reach(at, n);
        if most <= tiny {
            return [Some(self), None];
        }
        if least >= -tiny {
            return [None, Some(self)];
        }
        [-1.0, 1.0].map(|way| {
            let far = |p: Point3| {
                let x = way * n.dot(p - at);
                if x.abs() <= tiny { 0.0 } else { x }
            };
            let mut cut: Vec<Point3> = Vec::new();
            let mut sides: Vec<Vec<Point3>> = Vec::new();
            for side in &self.0 {
                let mut left = Vec::new();
                for (&p, &q) in side.iter().zip(side.iter().cycle().skip(1)) {
                    let (a, b) = (far(p), far(q));
                    if a >= 0.0 {
                        left.push(p);
                    }
                    if a == 0.0 {
                        cut.push(p);
                    } else if a * b < 0.0 {
                        let x = p + (q - p) * (a / (a - b));
                        left.push(x);
                        cut.push(x);
                    }
                }
                if left.len() > 2 && left.iter().any(|&p| far(p) > tiny) {
                    sides.push(left);
                }
            }
            sides.push(round(cut, n, tiny));
            Some(Self(sides))
        })
    }
}

/// Points of a plane with the normal `n`, the corners of a convex piece of it, in their order round it, each once.
fn round(mut points: Vec<Point3>, n: Vec3, tiny: f64) -> Vec<Point3> {
    let Some(&first) = points.first() else {
        return points;
    };
    let sum = points.iter().fold(Vec3::ZERO, |sum, &p| sum + (p - first));
    let mid = first + sum / points.iter().fold(0.0, |n, _| n + 1.0);
    let far = |p: &Point3| p.distance(mid);
    let Some(&to) = points.iter().max_by(|a, b| far(a).total_cmp(&far(b))) else {
        return points;
    };
    let (x, y) = (to - mid, n.cross(to - mid));
    let angle = |p: &Point3| scx_num::fmath::atan2(y.dot(*p - mid), x.dot(*p - mid));
    points.sort_by(|a, b| angle(a).total_cmp(&angle(b)));
    points.dedup_by(|a, b| a.distance(*b) <= 2.0 * tiny);
    points
}

/// A flat face: a point of it and its normal.
type Flat = (Point3, Vec3);

/// A point in every piece of the wall `d` that the opening's plane and the insets of the ledge and its side leave
/// lacking under a flat ledge, between a flat side and a flat opening: `level`, `side` and `open`, the first with a point
/// of the edge with the side, the last with one of the rail. `rail` and `rim` are the ends of the two edges.
///
/// The piece is convex, and it ends anywhere along the ledge: where the ledge's width comes up to the wall, and at the
/// wall behind a face at the ledge's end. So it is parted at the plane of each of the flat faces `ends`, at its
/// inset, at the ends of the two edges, and where it is no longer squarely behind the side. Within one part each of
/// those walls is everywhere or nowhere, however small the part is, and one point tells which. A part thinner than the
/// resolution `tol`, but for `rounding`, along the ledge, down from it or square to the side is no lack.
///
/// Not parted at: the wall of a face that is not flat or has no edge with the three, and the lower end of a side that
/// leans. A part that one of those ends in is told by one point of it, and by the readings of the edges.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], each part charged before it is parted again; [`OffsetError::Stopped`].
fn between_flats(
    [d, tol, rounding]: [f64; 3],
    [level, side, open]: [Flat; 3],
    [rail, rim]: [[Point3; 2]; 2],
    ends: &[Flat],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Under>, OffsetError> {
    let ((at, up), (_, side), (on_rail, way)) = (level, side, open);
    let sine = up.cross(side).length();
    let along = up.cross(side) / sine;
    let out = (side - up * up.dot(side)) / sine;
    if way.dot(out) < STEEP {
        return Ok(Vec::new());
    }
    let tiny = 0.25 * rounding;
    let place = |p: Point3| along.dot(p - at);
    let [a, b] = rail.map(place);
    // the side's inset at the ledge, and how much further in or out it is at the ledge's inset
    let far = 2.0 * d * (1.0 + up.dot(side).abs()) / sine;
    let whole = Cell::between(
        at,
        [along, -up, out],
        [[a.min(b) - d, a.max(b) + d], [0.0, d], [-far, far]],
    );
    pay(budget, 1, stop)?;
    let kept = whole.parted(at, side, tiny)[0].take();
    let kept = kept.and_then(|c| c.parted(at - side * d, side, tiny)[1].take());
    let kept = kept.and_then(|c| c.parted(on_rail, way, tiny)[0].take());
    let mut cells: Vec<Cell> = kept.into_iter().collect();
    let across = rail.into_iter().chain(rim).map(|p| (p, along));
    // above this one no point is squarely behind the side
    let across = across.chain([(at, side.cross(along))]);
    let insets = ends.iter().flat_map(|&(p, n)| [(p, n), (p - n * d, n)]);
    for (p, n) in across.chain(insets) {
        let mut parts = Vec::with_capacity(cells.len());
        for cell in cells {
            pay(budget, 1, stop)?;
            parts.extend(cell.parted(p, n, tiny).into_iter().flatten());
        }
        cells = parts;
    }
    let thin = |c: &Cell| {
        [along, up, side].iter().any(|&n| {
            let [least, most] = c.reach(at, n);
            most - least < tol - rounding
        })
    };
    let middles = cells.iter().filter(|c| !thin(c)).filter_map(Cell::middle);
    let clear = side * off(d, tol);
    Ok(middles
        .map(|p| {
            let square = p + side * side.dot(at - p);
            let behind = if up.dot(square - at) <= 0.0 {
                [Some(square), None]
            } else {
                // the side leans in and is no longer there: its inset still runs up to the ledge, if it has one. A
                // chamfer less deep than the wall is not moved in with it, and is behind no more than it is square to
                let level = p + out * (side.dot(at - p) / sine);
                let foot = level - up * (d + up.dot(level - at));
                let foot = foot + out * (side.dot(at - foot) / sine);
                [Some(level), Some(foot)]
            };
            Under {
                at: p,
                behind,
                clear,
            }
        })
        .collect())
}

/// Those of `ledges` under which `made`, the shell of `body`, lacks a piece of the wall, and those between the same
/// side and opening: the wall behind that side runs up to all of them.
///
/// A ledge narrower than the wall alone says nothing of that: beside a rounded edge the wall is whole all
/// the same. Where a read does not tell of a point, the wall is not taken for whole; one on the boundary of `made`, as
/// where the ledge is short of the wall by about the resolution, is one if `on` and it is not on the material's side of
/// the face there ([`within`]).
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
pub(crate) fn short(
    body: &Brep,
    made: &Brep,
    ledges: Vec<Ledge>,
    (outwards, on): (bool, bool),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Ledge>, OffsetError> {
    let mut lacking: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    for ledge in &ledges {
        for under in &ledge.under {
            pay(budget, 1, stop)?;
            let walled = walls(body, ledge.beside[0], under, outwards, proofs, budget, stop)?;
            let lacks = match walled {
                Some(true) => lacks(made, under.at, on, proofs, budget, stop)?,
                Some(false) => Some(false),
                None => None,
            };
            // what cannot be read is not taken for whole
            if lacks != Some(false) {
                lacking.insert(ledge.beside);
                break;
            }
        }
    }
    let mut ledges = ledges;
    ledges.retain(|l| lacking.contains(&l.beside));
    Ok(ledges)
}

/// Whether `p` is inside a region of `body`, a `solid` one or an empty one, and not on its boundary; `None` where no ray
/// tells.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn is_in(
    body: &Brep,
    p: Point3,
    solid: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    let at = or_none(classify_point_under(body, p, proofs, budget, stop))?;
    Ok(at.map(|at| {
        matches!(at, PointClass::In(r) if body.region(r).is_some_and(|r| r.is_solid() == solid))
    }))
}

/// Whether the whole wall behind the side `f` of `body` holds the point `under`: whether that is in what the wall is made
/// of, the body's material inwards and the space outside it `outwards`, and the side stands before it. `None` where a read
/// does not tell.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn walls(
    body: &Brep,
    f: FaceId,
    &Under { at, behind, clear }: &Under,
    outwards: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    // on the boundary, as at the end of a ledge that runs up to an end face, it is no point inside a wall
    let held = is_in(body, at, !outwards, proofs, budget, stop)?;
    if held != Some(true) {
        return Ok(held);
    }
    for place in behind.into_iter().flatten() {
        let there = stands(body, f, (place, clear), outwards, proofs, budget, stop)?;
        if there != Some(true) {
            return Ok(there);
        }
    }
    Ok(Some(true))
}

/// Whether the side `f` of `body`, or another face that carries it on, stands at `place`, with `clear` out of it. `None`
/// where a read does not tell.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn stands(
    body: &Brep,
    f: FaceId,
    (place, clear): (Point3, Vec3),
    outwards: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    pay(budget, 1, stop)?;
    // the side's own face tells it, however narrow the space before it is
    let foot = or_none(face_uv(body, f, place, budget, stop))?;
    if foot.is_some_and(|x| x.gap.mm() <= clear.length() && x.side == Some(UvSide::Inside)) {
        return Ok(Some(true));
    }
    // or it goes on there in another face; at the side's very end these two are on the face beside it, and it does not
    let inside = is_in(body, place - clear, !outwards, proofs, budget, stop)?;
    if inside != Some(true) {
        return Ok(inside);
    }
    is_in(body, place + clear, outwards, proofs, budget, stop)
}

/// Whether the shell `made` has no material at `p`, `None` where no ray tells; where `p` is on its boundary, whether it
/// is told to have it there, and `on` where it is not told.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn lacks(
    made: &Brep,
    p: Point3,
    on: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    let at = or_none(classify_point_under(made, p, proofs, budget, stop))?;
    match at {
        Some(PointClass::In(r)) => Ok(Some(made.region(r).is_some_and(|r| !r.is_solid()))),
        Some(PointClass::On(Entity::Face(f))) if on => Ok(Some(!within(made, f, p, budget, stop)?)),
        Some(PointClass::On(_)) => Ok(Some(on)),
        _ => Ok(None),
    }
}

/// Whether `p`, within the resolution of the face `f`, is on the material's side of it: not where that is not told.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn within(
    made: &Brep,
    f: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(foot) = or_none(face_uv(made, f, p, budget, stop))? else {
        return Ok(false);
    };
    let out = or_none(outward_normal_near(made, f, p, budget, stop))?.flatten();
    // a thousandth of the resolution is far more than the foot is off by, and far less than a wall may lack
    let least = 1e-3 * made.resolution().zone().mm();
    Ok(out.is_some_and(|n| n.dot(p - foot.point) < -least))
}

/// Whether one of `star`, the edges of a corner that a ledge's edge with the side `f` shares with its edge with the
/// opening `o`, is between those two: the side goes on beside the opening from there, and so does its inset.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], each edge charged before it is looked at; [`OffsetError::Stopped`].
fn at_corner<'a>(
    star: impl Iterator<Item = Edge<'a>>,
    [f, o]: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for e in star {
        pay(budget, 1, stop)?;
        let (mut on_f, mut on_o) = (false, false);
        for (i, fin) in e.fins().enumerate() {
            // an edge has two, but where faces only touch
            if i >= 2 {
                pay(budget, 1, stop)?;
            }
            on_f |= fin.face == f;
            on_o |= fin.face == o;
        }
        if on_f && on_o {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The planes of the faces that are flat, each read once.
#[derive(Default)]
struct Flats(BTreeMap<FaceId, Option<(Point3, Vec3)>>);

impl Flats {
    fn of(
        &mut self,
        body: &Brep,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, Vec3)>, OffsetError> {
        if let Some(&known) = self.0.get(&f) {
            return Ok(known);
        }
        let read = match body.face(f) {
            Some(face) => outward_flat(face, budget, stop)?,
            None => None,
        };
        self.0.insert(f, read);
        Ok(read)
    }

    /// Whether the ledge `l` between the side `f` and the opening `o` is told wider than any wall `d` needs, from the
    /// three planes and the ends of `rail`, its edge with the opening: every point of its edge with the side is on the
    /// side's plane, so no nearer to the rail than that plane is.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
    fn wide(
        &mut self,
        body: &Brep,
        rail: Edge<'_>,
        [l, f, o]: [FaceId; 3],
        (d, turn): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        pay(budget, 1, stop)?;
        if rail.start().id() == rail.end().id() {
            return Ok(false);
        }
        let mut of = |x| self.of(body, x, budget, stop);
        let (Some((_, up)), Some((at, side)), Some((_, way))) = (of(l)?, of(f)?, of(o)?) else {
            return Ok(false);
        };
        let of_rail = up.cross(way).length();
        if up.cross(side).length() < STEEP || of_rail < STEEP {
            return Ok(false);
        }
        let by = rate(up * turn, side * turn, way * turn);
        let [a, b] = [rail.start(), rail.end()].map(|v| side.dot(v.point() - at));
        if a * b <= 0.0 {
            return Ok(false);
        }
        // a flat face may leave its plane by the resolution, and an edge of two of them the line by that over their
        // sine; the part is for the normals of such a face
        let tol = body.resolution().zone().mm();
        let least = a.abs().min(b.abs()) - 2.0 * tol * (1.0 + 1.0 / of_rail);
        Ok(least > d * by * 1.01)
    }
}

/// The ledges of `body` beside the faces `opened` that a wall by `t`, inwards below zero, is too
/// wide for.
///
/// The edges of a ledge are read at [`POINTS`] points of each. That finds the least width between straight
/// edges, which is at an end of one of them, and between flat faces the places to look at are worked out from the planes
/// ([`between_flats`]); between curved ones a width that is under the wall only between two of the points is not seen,
/// and the shell is as it was.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
pub(crate) fn narrow(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Ledge>, OffsetError> {
    let tol = body.resolution().zone().mm();
    // outwards the space outside is what is inset: every normal the other way round
    let (d, turn) = (t.abs(), if t < 0.0 { 1.0 } else { -1.0 });
    // what a point, its foot and the width between them may be off by
    let rounding = |p: Point3, q: Point3| {
        let size = [p, q]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(d, |m, x| m.max(x.abs()));
        (64.0 * f64::EPSILON * size).min(0.5 * tol)
    };
    let mut flats = Flats::default();
    let across = |e: EdgeId, f: FaceId| {
        let edge = body.edge(e)?;
        let mut others = edge.fins().map(|x| x.face).filter(|&g| g != f);
        let other = others.next()?;
        others.next().is_none().then_some(other)
    };
    let mut out: Vec<Ledge> = Vec::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    for &o in opened {
        let Some(open) = body.face(o) else { continue };
        for rail in open.uses().map(|u| u.edge().id()) {
            pay(budget, 1, stop)?;
            let Some(l) = across(rail, o).filter(|l| !opened.contains(l)) else {
                continue;
            };
            let (Some(ledge), Some(rail_edge)) = (body.face(l), body.edge(rail)) else {
                continue;
            };
            if !seen.insert(rail) {
                continue;
            }
            let ends = [rail_edge.start().id(), rail_edge.end().id()];
            let mut on_rail: Option<Vec<Point3>> = None;
            for rim in ledge.uses() {
                pay(budget, 1, stop)?;
                let edge = rim.edge();
                let g = edge.id();
                let Some(f) = across(g, l).filter(|f| !opened.contains(f)) else {
                    continue;
                };
                if g == rail {
                    continue;
                }
                let shared = [edge.start(), edge.end()]
                    .into_iter()
                    .filter(|v| ends.contains(&v.id()))
                    .flat_map(scx_brep::Vertex::edges);
                if at_corner(shared, [f, o], budget, stop)? {
                    continue;
                }
                if flats.wide(body, rail_edge, [l, f, o], (d, turn), budget, stop)? {
                    continue;
                }
                let on_rail = on_rail.get_or_insert_with(|| points(body, rail));
                let mut least: Option<f64> = None;
                let mut under = Vec::new();
                for (from, to) in [(on_rail.clone(), g), (points(body, g), rail)] {
                    for p in from {
                        pay(budget, 1, stop)?;
                        let Some(q) = or_none(edge_closest_point(body, to, p, budget, stop))?
                        else {
                            continue;
                        };
                        let q = q.point;
                        let width = p.distance(q);
                        let (at_open, at_side) = if to == g { (p, q) } else { (q, p) };
                        let mut normal = |f: FaceId, at: Point3| {
                            or_none(outward_normal_near(body, f, at, budget, stop))
                                .map(Option::flatten)
                        };
                        let (Some(up), Some(side), Some(way)) = (
                            normal(l, at_side)?,
                            normal(f, at_side)?,
                            normal(o, at_open)?,
                        ) else {
                            continue;
                        };
                        // the side turns down from the ledge where the way from the opening comes out
                        // of the material through it
                        if turn * side.dot(at_side - at_open) <= 0.0 {
                            continue;
                        }
                        if up.cross(side).length() < SMOOTH || up.cross(way).length() < SMOOTH {
                            continue;
                        }
                        let by = rate(up, side, way);
                        // a wall short by the resolution is made whole, by less it is the wall asked for
                        let short = d * by - width;
                        if by.is_finite() && by > 0.0 && short >= tol - rounding(p, q) {
                            let holds = width / by;
                            least = Some(least.map_or(holds, |x: f64| x.min(holds)));
                            under.extend(below(
                                [d, tol],
                                [up, side, way].map(|n| n * turn),
                                at_side,
                                at_open,
                            ));
                        }
                    }
                }
                if let Some(largest) = least {
                    let mut of = |x| flats.of(body, x, budget, stop);
                    let planes = [of(l)?, of(f)?, of(o)?];
                    if let [Some(level), Some(side), Some(way)] = planes {
                        // the faces round the three: the walls behind them end the piece that is lacking
                        let mut round: BTreeSet<FaceId> = BTreeSet::new();
                        for u in [l, f, o]
                            .into_iter()
                            .filter_map(|x| body.face(x))
                            .flat_map(Face::uses)
                        {
                            pay(budget, 1, stop)?;
                            round.extend(u.edge().fins().map(|x| x.face));
                        }
                        let mut ends = Vec::new();
                        for x in round.into_iter().filter(|x| ![l, f, o].contains(x)) {
                            pay(budget, 1, stop)?;
                            ends.extend(flats.of(body, x, budget, stop)?);
                        }
                        let turned = |(p, n): (Point3, Vec3)| (p, n * turn);
                        let ends: Vec<_> = ends.into_iter().map(turned).collect();
                        let [rail, rim] =
                            [rail_edge, edge].map(|e| [e.start().point(), e.end().point()]);
                        let steep = |n: Vec3| level.1.cross(n).length() >= STEEP;
                        if steep(side.1) && steep(way.1) {
                            under.extend(between_flats(
                                [d, tol, rounding(rail[0], rim[0])],
                                [(rim[0], level.1), side, (rail[0], way.1)].map(turned),
                                [rail, rim],
                                &ends,
                                budget,
                                stop,
                            )?);
                        }
                    }
                    out.push(Ledge {
                        face: l,
                        beside: [f, o],
                        largest,
                        under,
                    });
                }
            }
        }
    }
    Ok(out)
}

/// `done`, the shell of a body open at `opened`, with the whole wall over its narrow `ledges`:
/// united with the shell that leaves the ledges where they are, which `again` makes for the faces given it.
///
/// # Errors
///
/// [`OffsetError::FaceCloses`] where that shell or the union is refused, naming the ledge;
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`] and a defect as they are.
pub(crate) fn walled(
    done: Done<Shelled>,
    opened: &BTreeSet<FaceId>,
    ledges: &[Ledge],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    again: impl FnOnce(&[FaceId], &mut Cx<'_>) -> Result<Done<Shelled>, OffsetError>,
) -> Result<Done<Shelled>, OffsetError> {
    let named = |e: OffsetError| match refusal(ledges) {
        // a search that the budget or the stop ended declines nothing
        Some(refused) if e.declines() && OffsetError::of_spent(e.kind()).is_none() => refused,
        _ => e,
    };
    let mut stay = opened.clone();
    stay.extend(ledges.iter().map(|l| l.face));
    let stay: Vec<FaceId> = stay.into_iter().collect();
    let other = counted(budget, cx, |cx| again(&stay, cx), |d| Some(&d.report))?.map_err(named)?;
    let mut both = counted(
        budget,
        cx,
        |cx| scx_boolean::boolean(&done.body, &other.body, BooleanOp::Union, cx),
        |d| Some(&d.report),
    )?
    .map_err(|e| named(OffsetError::Boolean(e)))?;
    uncontacted(&both).map_err(|e| named(OffsetError::Boolean(e)))?;
    let mut charge = |n| pay(budget, n, cx.stop);
    // a face the other shell brings is what that one made it from
    let of = &other.changes;
    both.changes = both.changes.map_operand_origins_by(
        |_, x, pay| {
            let from = match x {
                Entity::Face(f) => of.faces.origins(f),
                Entity::Edge(e) => of.edges.origins(e),
                Entity::Vertex(v) => of.vertices.origins(v),
                Entity::Region(_) | Entity::Shell(_) => None,
            };
            let Some(from) = from else {
                pay(1)?;
                return Ok(vec![Origin::of(x).unwrap_or(Origin::Free)]);
            };
            pay(from.as_slice().len())?;
            Ok(from.iter().copied().collect())
        },
        &mut charge,
    )?;
    charge(other.report.warnings.len())?;
    let said = other.report.warnings.into_iter().filter(|w| {
        !matches!(
            w.kind,
            WarningKind::PickNotHonoured { .. } | WarningKind::ThinBesideOpening { .. }
        )
    });
    let mut both = both.kind::<Shelled>();
    both.report.warnings.extend(said);
    // the report's warnings come out in their order, each once
    composed(done, both, budget, cx.stop)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EntityKind};
    use scx_num::math::Affine;

    use super::*;

    /// The prism of `n` sides, 8 high, and its top.
    fn prism(n: u32) -> (Brep, BTreeSet<FaceId>) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = scx_num::frame::Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let ring: Vec<_> = (0..n)
            .map(|i| f64::from(i) * core::f64::consts::TAU / f64::from(n))
            .map(|a| {
                let (x, y) = (scx_num::fmath::cos(a), scx_num::fmath::sin(a));
                scx_num::vector2d::Point2::new(20.0 * x, 20.0 * y)
            })
            .collect();
        let sides = ring
            .iter()
            .zip(ring.iter().cycle().skip(1))
            .map(|(&a, &b)| scx_planar::Segment::line(a, b))
            .collect();
        let region = scx_planar::Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(8.0));
        let body = scx_make::extrude(&region, &at, span, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let top = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > 7.0);
        let top = body.faces().find(top).unwrap().id();
        (body, BTreeSet::from([top]))
    }

    fn look(
        body: &Brep,
        open: &BTreeSet<FaceId>,
        grant: u64,
        stop: &Stop,
    ) -> (Result<usize, OffsetError>, u64) {
        let mut budget = Budget::new(grant);
        let found = narrow(body, open, -1.0, &mut budget, stop);
        (found.map(|l| l.len()), budget.used())
    }

    /// A box parted askew is two pieces, each with its middle inside it, and the whole one where the plane passes it by.
    #[test]
    fn a_cell_is_parted_at_a_plane() {
        let axes = [Vec3::X, Vec3::Y, Vec3::Z];
        let cell = || Cell::between(Point3::ORIGIN, axes, [[0.0, 2.0], [0.0, 1.0], [0.0, 1.0]]);
        assert_eq!(
            cell()
                .middle()
                .unwrap()
                .distance(Point3::new(1.0, 0.5, 0.5)),
            0.0
        );
        let n = Vec3::new(1.0, 1.0, 1.0);
        for (at, sides) in [(0.5, [4, 7]), (1.0, [4, 7]), (1.5, [6, 7]), (2.0, [6, 6])] {
            let at = Point3::new(at, 0.0, 0.0);
            let parts = cell().parted(at, n, 1e-12);
            for ((part, way), sides) in parts.into_iter().zip([-1.0, 1.0]).zip(sides) {
                let part = part.unwrap();
                assert!(way * n.dot(part.middle().unwrap() - at) > 0.05);
                assert_eq!(part.0.len(), sides, "{at:?} {way}");
            }
        }
        for (at, first) in [(0.0, false), (-1.0, false), (4.0, true), (5.0, true)] {
            let parts = cell().parted(Point3::new(at, 0.0, 0.0), n, 1e-12);
            assert_eq!(parts.map(|p| p.is_some()), [first, !first]);
        }
    }

    /// Every stretch between the walls behind the ends is looked at, whatever order they come in; every part is paid for
    /// before it is parted again; one unit too few is a spent budget, and a stop ends it.
    #[test]
    fn a_point_in_every_stretch_between_the_ends_and_each_is_paid_for() {
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let faces = [
            (Point3::ORIGIN, Vec3::Z),
            (Point3::ORIGIN, -Vec3::X),
            (at(0.4, 0.0), -Vec3::X),
        ];
        let edges = |long: f64| [0.4, 0.0].map(|x| [at(x, 0.0), at(x, long)]);
        let look = |n: u32, back: bool, grant: u64, stop: &Stop| {
            // n ends that face on along the ledge, 3 apart, each with its wall 1 thick behind it
            let mut ends: Vec<Flat> = (1..=n)
                .map(|i| (at(0.0, 3.0 * f64::from(i)), Vec3::Y))
                .collect();
            if back {
                ends.reverse();
            }
            let mut budget = Budget::new(grant);
            let long = 3.0 * f64::from(n) + 1.0;
            let of = [1.0, 1e-5, 1e-14];
            let found = between_flats(of, faces, edges(long), &ends, &mut budget, stop);
            (found, budget.used())
        };
        let go = Stop::new();
        for n in [2_u32, 8, 32] {
            let mut told = Vec::new();
            for back in [false, true] {
                let (found, whole) = look(n, back, u64::MAX, &go);
                let found = found.unwrap();
                for i in 0..=n {
                    let from = 3.0 * f64::from(i);
                    let within = |u: &Under| {
                        u.at.y > from && u.at.y < from + 2.0 && u.at.x > 0.4 && u.at.x < 1.0
                    };
                    assert!(found.iter().any(within), "{n} {i}");
                }
                // no more points than stretches, and no more work than each end against each stretch
                assert!(found.len() <= 2 * n as usize + 3, "{} for {n}", found.len());
                assert!(whole <= u64::from(2 * n + 5).pow(2), "{whole} for {n}");
                assert!(look(n, back, whole, &go).0.is_ok());
                let (short, used) = look(n, back, whole - 1, &go);
                assert!(matches!(short, Err(OffsetError::Exhausted)));
                assert_eq!(used, whole);
                told.push(found.len());
            }
            assert_eq!(told[0], told[1]);
        }
        let stop = Stop::new();
        stop.set();
        let (found, used) = look(2, false, u64::MAX, &stop);
        assert!(matches!(found, Err(OffsetError::Stopped)));
        assert_eq!(used, 0);
    }

    /// Where the wall's inset passes the opening under a ledge, for an opening that leans either way or not at all.
    #[test]
    fn the_depths_at_which_an_inset_passes_the_opening() {
        // upright: all the way, or nowhere
        assert_eq!(passed(1.0, 0.25, 0.0), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.0, 0.0), None);
        assert_eq!(passed(1.0, -0.25, 0.0), None);
        // nearer to the side on the way up: from the ledge down, or nowhere
        assert_eq!(passed(1.0, 0.25, 0.5), Some([0.0, 0.5]));
        assert_eq!(passed(1.0, 0.25, 0.25), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.25, 0.125), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.0, 0.5), None);
        assert_eq!(passed(1.0, -0.25, 0.5), None);
        // nearer to it on the way down: from there on to the ledge's inset, or nowhere
        assert_eq!(passed(1.0, 0.25, -0.5), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.0, -0.5), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, -0.25, -0.5), Some([0.5, 1.0]));
        assert_eq!(passed(1.0, -0.984_375, -1.0), Some([0.984_375, 1.0]));
        assert_eq!(passed(1.0, -0.5, -0.5), None);
        assert_eq!(passed(1.0, -0.75, -0.5), None);
    }

    /// A shell with no narrow ledge pays a few units for each side of its opening, however the part is turned and
    /// however many ids of its tables are unused, and a look cut short anywhere is not one that found nothing.
    #[test]
    fn a_look_that_finds_no_narrow_ledge_is_cheap_and_paid_for() {
        let doc = Document::default();
        let go = Stop::new();
        for n in [4, 16, 64] {
            let (body, open) = prism(n);
            let (found, whole) = look(&body, &open, u64::MAX, &go);
            assert_eq!(found.unwrap(), 0);
            assert!(whole <= 24 * u64::from(n), "{whole} for {n} sides");
            for grant in 0..whole {
                let (found, used) = look(&body, &open, grant, &go);
                assert!(matches!(found, Err(OffsetError::Exhausted)), "{grant}");
                assert!(used <= grant + 1, "{used} of {grant}");
            }
            let mut turned = body.edit();
            let turn = Affine::from_axes(
                Vec3::new(3.0, 6.0, 2.0) / 7.0,
                Vec3::new(-6.0, 2.0, 3.0) / 7.0,
                Vec3::new(2.0, -3.0, 6.0) / 7.0,
                Point3::new(70.0, -40.0, 25.0),
            );
            turned.transform(&turn, &doc).unwrap();
            let mut sparse = body.edit();
            sparse.skip(EntityKind::Vertex, 100_000).unwrap();
            for draft in [turned, sparse] {
                let other = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
                let (found, cost) = look(&other, &open, u64::MAX, &go);
                assert_eq!((found.unwrap(), cost), (0, whole));
            }
        }
    }

    /// A stop ends the look before its first read, and in the middle of a corner's edges.
    #[test]
    fn a_stop_ends_the_look_for_narrow_ledges() {
        let (body, open) = prism(16);
        let stop = Stop::new();
        stop.set();
        let (found, used) = look(&body, &open, u64::MAX, &stop);
        assert!(matches!(found, Err(OffsetError::Stopped)));
        assert_eq!(used, 0);

        let stop = Stop::new();
        let mut read = 0;
        let star = body.edges().inspect(|_| {
            read += 1;
            if read == 5 {
                stop.set();
            }
        });
        let none = FaceId::from_raw(u32::MAX - 1);
        let found = at_corner(star, [none; 2], &mut Budget::unlimited(), &stop);
        assert!(matches!(found, Err(OffsetError::Stopped)));
        assert_eq!(read, 5);
    }
}
