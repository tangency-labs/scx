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
//! **How.** Between a flat ledge, side and opening with no curved face at the place, the missing piece is worked out
//! from the planes and added to the shell by itself ([`Piece`]), as the reference closes its hollow there: the rest of the
//! part is not built again and its faces, curved or not, do not matter (row `PF14065`). Else the second shell is made and united
//! with the first (row `PF13047`): nothing in that reads the kind of a surface. Inwards, where the ledge is a cylinder and the
//! side its flat end with every face beside it square to it, as a round bar that leans out of the opening has, the wall
//! behind the side is the straight prism over it ([`whole_wall`], row `PF10439`): the side's inset may run past the opening where
//! the side did not, which the second shell has no faces for. Which one is told from the part, before any of them.
//!
//! **Not built**, and refused by the narrowest ledge's name, where the second shell or a union is refused, closes the
//! opening or lacks the wall as the first does.
//!
//! perf: a shell with such a ledge pays one more union, and where a curved face is at the place a second shell too. A shell
//! without one pays a look at the edges of the faces beside its openings: a few units each between flat faces that stand further
//! apart than the wall needs, 18 feet and three normals at each beside others. A narrow ledge between flat faces pays for a look at
//! each face of the part, and for each flat one near it once for every stretch that those before it part the ledge into,
//! and for a point in each stretch.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, PointClass, classify_point_under, edge_closest_point, face_uv, outward_normal_near,
};
use scx_boolean::{BooleanOp, uncontacted};
use scx_brep::op::{Cx, Done, PlainCx, WarningKind};
use scx_brep::{
    Brep, Changes, Document, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, Origin, UvSide,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::between::{outward_flat, read as pay};
use crate::error::{OffsetDefect, OffsetError};
use crate::features::prism_over;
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
    /// What can be lacking under it, where that is between planes alone.
    piece: Option<Piece>,
    /// Whether it is round and the side is its flat end, every face beside which stands square to it ([`Flats::straight`]).
    straight: bool,
}

impl Ledge {
    /// It and its side, where what can be lacking of the wall behind that is between planes alone, and so is told for all of it.
    pub(crate) fn told(&self) -> Option<[FaceId; 2]> {
        (self.piece.is_some() || self.straight).then(|| [self.face, self.beside[0]])
    }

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
    /// For a point over the corner between the side and the face that turns out from its end, a place on that face, and the
    /// way out from it to a point clear of the resolution.
    other: Option<(Point3, Vec3)>,
    /// Whether the faces at those places are flat, so that each is on the face that stands there and not only near it.
    flat: bool,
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
        (depth > 0.0 && from < to).then_some(Under {
            at,
            behind,
            clear,
            other: None,
            flat: false,
        })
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

    /// Whether `p` is outside the plane of `side`, one of its flat sides.
    fn past(&self, side: &[Point3], p: Point3) -> bool {
        let (Some(middle), Some(out)) = (self.middle(), self.out(side)) else {
            return false;
        };
        side.first()
            .is_some_and(|&q| out.dot(p - q) > 0.0 && out.dot(middle - q) < 0.0)
    }

    /// The normal of `side`, one of its flat sides, out of it, as long as twice the side's area.
    fn out(&self, side: &[Point3]) -> Option<Vec3> {
        let (middle, &first) = (self.middle()?, side.first()?);
        let twice = side.iter().zip(side.iter().skip(1));
        let n = twice.fold(Vec3::ZERO, |n, (&a, &b)| n + (a - first).cross(b - first));
        Some(if n.dot(middle - first) > 0.0 { -n } else { n })
    }

    /// It as a body, corners within `tol` of each other made one. `None` where it is no thicker than that somewhere, and no
    /// body is left.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each corner charged before it is held against the others;
    /// [`OffsetError::Stopped`]; a defect of the maker.
    fn body(
        &self,
        tol: f64,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Brep>, OffsetError> {
        let mut corners: Vec<Point3> = Vec::new();
        let mut rings: Vec<Vec<usize>> = Vec::new();
        for side in &self.0 {
            let mut ring: Vec<usize> = Vec::new();
            for &p in side {
                pay(budget, 1 + corners.len(), stop)?;
                let known = corners.iter().position(|q| q.distance(p) <= tol);
                let i = known.unwrap_or(corners.len());
                if known.is_none() {
                    corners.push(p);
                }
                if !ring.contains(&i) {
                    ring.push(i);
                }
            }
            if ring.len() < 3 {
                continue;
            }
            let at: Vec<Point3> = ring
                .iter()
                .filter_map(|&i| corners.get(i).copied())
                .collect();
            let round = at.iter().zip(at.iter().skip(1));
            let first = at.first().copied().unwrap_or(Point3::ORIGIN);
            let n = round.fold(Vec3::ZERO, |n, (&a, &b)| n + (a - first).cross(b - first));
            if self.out(side).is_some_and(|out| out.dot(n) < 0.0) {
                ring.reverse();
            }
            rings.push(ring);
        }
        let mut plain = PlainCx::new();
        match scx_make::polyhedron(&corners, &rings, &mut plain.cx_stopping(&doc, stop)) {
            Ok(made) => Ok(Some(made.body)),
            Err(e) => match e.kind() {
                ErrorKind::Cancelled => Err(OffsetError::Stopped),
                _ => Ok(None),
            },
        }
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

/// A part of the piece of a wall that can be lacking under a ledge: whole, or parted into `parts`.
#[derive(Clone, Debug)]
struct Part {
    cell: Cell,
    /// Its own parts, by their places in [`Piece::all`]: none where it is not parted.
    parts: Vec<usize>,
    /// For one that is not parted, points of it: the wall holds all of it where it holds the first, by one
    /// reading or another of what it stands behind. None for one thinner than the resolution.
    told: Vec<Vec<Under>>,
}

/// The piece of a wall that can be lacking under a flat ledge, parted so that the body and the wall behind the
/// ledge's side hold all of a part or nothing of it.
#[derive(Clone, Debug)]
struct Piece {
    /// The whole piece first, and each part after the one it is a part of.
    all: Vec<Part>,
    /// The planes its faces can lie on, by a point and the normal, and what a face of the shell there is made from.
    planes: Vec<(Flat, Origin)>,
    /// The least thickness that is lacked: the resolution, but for the rounding.
    least: f64,
}

impl Piece {
    /// Every point of it to look at, with the part it tells of.
    fn points(&self) -> impl Iterator<Item = (&Under, (&Cell, f64))> {
        let of = |p| (p, self.least);
        let all = self.all.iter();
        all.flat_map(move |p| p.told.iter().flatten().map(move |u| (u, of(&p.cell))))
    }

    /// The largest parts that the wall behind the side `f` of `body` holds whole, of those that `made` lacks something
    /// of. `None` where a read does not tell whether the wall holds one.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
    fn lacking(
        &self,
        [body, made]: [&Brep; 2],
        f: FaceId,
        outwards: bool,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<&Cell>>, OffsetError> {
        // of each part whether the wall holds it, and whether the shell lacks something of it
        let mut known = vec![(true, false); self.all.len()];
        for (i, part) in self.all.iter().enumerate().rev() {
            pay(budget, 1 + part.parts.len(), stop)?;
            let mut of = (true, false);
            for &(held, lacks) in part.parts.iter().filter_map(|&k| known.get(k)) {
                of = (of.0 && held, of.1 || lacks);
            }
            if let Some(first) = part.told.first() {
                let mut held = Some(false);
                for under in first {
                    match walls(body, f, under, outwards, proofs, budget, stop)? {
                        Some(true) => {
                            held = Some(true);
                            break;
                        }
                        Some(false) => {}
                        None => held = None,
                    }
                }
                let Some(held) = held else { return Ok(None) };
                of.0 = held;
                let at = part.told.iter().filter_map(|x| x.first()).map(|x| x.at);
                for p in at.take(if held { usize::MAX } else { 0 }) {
                    // what cannot be read is not taken for whole, nor is what is on the shell's boundary
                    let whose = Some((&part.cell, self.least));
                    if lacks(made, (p, whose), true, proofs, budget, stop)? != Some(false) {
                        of.1 = true;
                        break;
                    }
                }
            }
            if let Some(slot) = known.get_mut(i) {
                *slot = of;
            }
        }
        let mut out = Vec::new();
        let mut open = vec![0];
        while let Some(i) = open.pop() {
            pay(budget, 1, stop)?;
            let (Some(part), Some(&(held, lacks))) = (self.all.get(i), known.get(i)) else {
                continue;
            };
            if held && lacks {
                out.push(&part.cell);
            } else if lacks {
                open.extend(part.parts.iter().rev());
            }
        }
        Ok(Some(out))
    }
}

/// A flat face beside a ledge, its side or its opening, or near what can be lacking there.
struct End {
    face: FaceId,
    flat: Flat,
    /// The faces it has an edge with.
    beside: BTreeSet<FaceId>,
}

/// What a flat ledge, a flat side and a flat opening leave lacking of a wall, and where: see [`Room::parted`].
struct Room {
    /// The wall, the resolution and the rounding of the corners.
    of: [f64; 3],
    /// The ledge's plane by a point of its edge with the side, the side's, and the opening's by one of the rail.
    flats: [Flat; 3],
    /// The ends of the ledge's edges with the opening and with the side.
    edges: [[Point3; 2]; 2],
    /// The whole wall behind the side, from the ledge's inset up to the ledge.
    whole: Cell,
}

impl Room {
    /// The wall behind the side from the ledge's inset up to the ledge, as far as a wall past the ends of its two edges. What can be
    /// lacking of it is past the opening's plane; the rest is there, and goes with it so that a piece is never thinner
    /// than the wall because the ledge is nearly as wide as that. `None` where the opening is not across the ledge from the
    /// side.
    fn of([d, tol, rounding]: [f64; 3], flats: [Flat; 3], edges: [[Point3; 2]; 2]) -> Option<Self> {
        let ((at, up), (_, side), (_, way)) = (flats[0], flats[1], flats[2]);
        let sine = up.cross(side).length();
        let along = up.cross(side) / sine;
        let out = (side - up * up.dot(side)) / sine;
        if way.dot(out) < STEEP {
            return None;
        }
        let tiny = 0.25 * rounding;
        let ends = edges.iter().flatten().map(|&p| along.dot(p - at));
        let [a, b] = ends.fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
            [a.min(x), b.max(x)]
        });
        // the side's inset at the ledge, and how much further in or out it is at the ledge's inset
        let far = 2.0 * d * (1.0 + up.dot(side).abs()) / sine;
        let whole = Cell::between(
            at,
            [along, -up, out],
            [[a - d, b + d], [0.0, d], [-far, far]],
        );
        let kept = whole.parted(at, side, tiny)[0].take()?;
        let kept = kept.parted(at - side * d, side, tiny)[1].take()?;
        let whole = kept.parted(at - up * d, up, tiny)[1].take()?;
        Some(Self {
            of: [d, tol, rounding],
            flats,
            edges,
            whole,
        })
    }

    /// The piece parted at the opening's plane, at the plane of each of the flat faces `ends`, at its inset and where its edge with the side
    /// ends that, at the ends of the two edges, where its edge with the ledge `l` goes through the opening, and where it is no
    /// longer squarely behind the side. Over a corner of the side `f` with one of `ends` it is parted where the wall behind that one
    /// starts and where the corner's edge ends. One point then tells of each part whether the wall holds it ([`Self::held`]). A part thinner
    /// than the resolution, but for the rounding, along the ledge, down from it or square to the side is no lack. With `closely` a part is
    /// looked at near each of its corners too.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each part charged before it is parted again; [`OffsetError::Stopped`].
    fn parted(
        &self,
        [l, f]: [FaceId; 2],
        ends: &[End],
        closely: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Part>, OffsetError> {
        let [d, tol, rounding] = self.of;
        let ((at, up), (_, side), opening) = (self.flats[0], self.flats[1], self.flats[2]);
        let sine = up.cross(side).length();
        let along = up.cross(side) / sine;
        let tiny = 0.25 * rounding;
        let [rail, rim] = self.edges;
        pay(budget, 1 + ends.len(), stop)?;
        let of_ledge = ends.iter().filter(|x| x.beside.contains(&l));
        let mut across_corner = vec![opening, (at, up)];
        across_corner.extend(of_ledge.map(|x| x.flat));
        let mut all = vec![Part {
            cell: self.whole.clone(),
            parts: Vec::new(),
            told: Vec::new(),
        }];
        let mut leaves = vec![0];
        let across = rail.into_iter().chain(rim).map(|p| (p, along));
        // above this one no point is squarely behind the side
        let across = across.chain([(at, side.cross(along))]);
        // where the side's edge goes through the opening's plane
        let across = across.chain(through(opening, (at, along)));
        let cuts = across.map(|cut| (cut, None));
        let insets = ends.iter().flat_map(|end| {
            let (p, n) = end.flat;
            let edge = corner((at, side), (p, n));
            // over the corner between the two: where the wall behind the other starts, and where the corner's edge ends
            let planes = &across_corner;
            let over = edge.into_iter().flat_map(move |(c, m)| {
                let of = (c, side.cross(m));
                let ends = planes.iter().map(move |&plane| through(plane, of));
                let all = ends.chain([corner((p, n), (at, side))]).flatten();
                all.map(move |cut| (cut, Some([(p, n), (c, m)])))
            });
            let walls = [Some((p, n)), Some((p - n * d, n)), edge];
            walls
                .into_iter()
                .flatten()
                .map(|cut| (cut, None))
                .chain(over)
        });
        // the opening last: what is there and what is lacking beside it are then the two parts of one
        for ((p, n), over) in cuts.chain(insets).chain([(opening, None)]) {
            let mut next = Vec::with_capacity(leaves.len());
            for i in leaves {
                pay(budget, 1, stop)?;
                let Some(part) = all.get(i) else { continue };
                // the cuts over a corner are for the parts that are behind the other face and past the side's end
                if let Some([(q, m), (c, past)]) = over {
                    let ([least, most], [_, on]) =
                        (part.cell.reach(q, m), part.cell.reach(c, past));
                    if most > tiny || least < -d - tiny || on > tiny {
                        next.push(i);
                        continue;
                    }
                }
                let [Some(a), Some(b)] = part.cell.clone().parted(p, n, tiny) else {
                    next.push(i);
                    continue;
                };
                let first = all.len();
                all.extend([a, b].map(|cell| Part {
                    cell,
                    parts: Vec::new(),
                    told: Vec::new(),
                }));
                if let Some(part) = all.get_mut(i) {
                    part.parts = vec![first, first + 1];
                }
                next.extend([first, first + 1]);
            }
            leaves = next;
        }
        let thin = |c: &Cell| {
            [along, up, side].iter().any(|&n| {
                let [least, most] = c.reach(at, n);
                most - least < tol - rounding
            })
        };
        for i in leaves {
            pay(budget, 1, stop)?;
            let Some(part) = all.get_mut(i).filter(|p| !thin(&p.cell)) else {
                continue;
            };
            let Some(middle) = part.cell.middle() else {
                continue;
            };
            part.told
                .push(self.held([l, f], ends, middle, budget, stop)?);
            if closely {
                let near = |p: Point3| middle + (p - middle) * CLOSE;
                for p in part.cell.corners() {
                    part.told
                        .push(self.held([l, f], ends, near(p), budget, stop)?);
                }
            }
        }
        Ok(all)
    }

    /// The readings by which the whole wall behind the side `f` holds `p`, a point between its planes: where faces have to stand for
    /// each. None where it is over no part of that wall: what is there is then another face's wall, or the hollow.
    ///
    /// The wall is what the side moved in leaves, no more, so that nothing is added where the shell is as thick as asked:
    /// - squarely behind the side, where that stands;
    /// - over the ledge, where the side leans in and is no longer there but its inset still runs up to the ledge. That is so where the
    ///   opening is across the ledge from that place of the side's edge. Where the edge has gone through the opening's
    ///   plane, the ledge alone is over `p`, however near the plane of a side that meets it at a small angle is;
    /// - past the side's end, where a face of `ends` turns out from it, over the corner between them alone: past the side's end and short
    ///   of the other's start. Further on `p` is squarely behind the other face, and the corner may be many walls away.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each look at the faces charged before it; [`OffsetError::Stopped`].
    fn held(
        &self,
        [l, f]: [FaceId; 2],
        ends: &[End],
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Under>, OffsetError> {
        let [d, tol, _] = self.of;
        let ((at, up), (_, side), opening) = (self.flats[0], self.flats[1], self.flats[2]);
        let sine = up.cross(side).length();
        let along = up.cross(side) / sine;
        let out = (side - up * up.dot(side)) / sine;
        // the places are on planes, and out of the zone of one is far enough from it: a face may be narrow there
        let step = 4.0 * tol;
        let on_side = |behind: [Option<Point3>; 2]| Under {
            at: p,
            behind,
            clear: side * step,
            other: None,
            flat: true,
        };
        pay(budget, 1 + ends.len(), stop)?;
        // a corner's edge past its `end` goes on up to `place` through the empty space before the opening and the ledge: no
        // further than a face that ends that, nor than the wall behind one that ends the side or the `other` face. The
        // corner is on the plane of `other`, so no rounding may tell which side of that it is on
        let goes_on = |other: &End, [end, place]: [Point3; 2]| {
            !ends.iter().any(|x| {
                let (q, n) = x.flat;
                let ends_it = x.beside.contains(&f) || other.beside.contains(&x.face);
                let past = (ends_it && n.dot(p - q) < -d)
                    || (x.beside.contains(&l) && n.dot(place - q) < -tol);
                past && n.dot(end - q) > 0.0
            })
        };
        let mut told = Vec::new();
        let square = p + side * side.dot(at - p);
        if up.dot(square - at) <= 0.0 {
            told.push(on_side([Some(square), None]));
        } else if opening.1.dot(at + along * along.dot(p - at) - opening.0) > 0.0 {
            // a chamfer less deep than the wall is not moved in with it, and is behind no more than it is square to
            let level = p + out * (side.dot(at - p) / sine);
            let foot = level - up * (d + up.dot(level - at));
            let foot = foot + out * (side.dot(at - foot) / sine);
            told.push(on_side([Some(level), Some(foot)]));
        }
        for x in ends {
            let (q, n) = x.flat;
            let deep = n.dot(q - p);
            let Some((c, m)) = corner((at, side), (q, n)).filter(|_| deep > 0.0 && deep < d) else {
                continue;
            };
            let on = side - n * n.dot(side);
            let on = on / on.length();
            if m.dot(p - c) > 0.0 || on.dot(p - c) > 0.0 {
                continue;
            }
            // the place of the corner square before `p`, and from there a little way on along each of the two faces
            let line = side.cross(m);
            let c = c + line * line.dot(p - c);
            let places = [c + m * (2.0 * step), c + on * (2.0 * step)];
            let over = |[on_side, on_other]: [Point3; 2]| Under {
                at: p,
                behind: [Some(on_side), None],
                clear: side * step,
                other: Some((on_other, n * step)),
                flat: true,
            };
            told.push(over(places));
            // past the opening or the ledge there is no corner: its inset goes on through them from where it ends
            let before = |x: Point3, (q, n): Flat| {
                let (past, closing) = (n.dot(x - q) + step, n.dot(line));
                if past > 0.0 && closing.abs() >= SMOOTH {
                    x - line * (past / closing)
                } else {
                    x
                }
            };
            let ended = places.map(|place| before(before(place, opening), (at, up)));
            if ended != places {
                pay(budget, ends.len(), stop)?;
                if goes_on(x, [ended[0], c]) {
                    // through the ledge only with a side that is moved in with it where it leans in, as above: one as deep as
                    // the wall, or as far down as the opening lets it go. A chamfer less deep is not
                    let closing = up.dot(line);
                    let through = up.dot(places[0] - at) + step > 0.0 && closing.abs() >= SMOOTH;
                    let foot = (through && up.dot(square - at) > 0.0).then(|| {
                        let foot = ended[0] - line * ((up.dot(ended[0] - at) + d) / closing);
                        before(foot, opening)
                    });
                    told.push(Under {
                        behind: [Some(ended[0]), foot],
                        ..over(ended)
                    });
                }
            }
        }
        Ok(told)
    }
}

/// How far out from the middle of a part towards its corners it is looked at, where a curved face is near.
const CLOSE: f64 = 0.9375;

/// Where the line through a point goes through a plane, with its direction. `None` where the two are parallel but for the rounding.
fn through((q, n): Flat, (p, line): Flat) -> Option<(Point3, Vec3)> {
    let closing = n.dot(line);
    (closing.abs() >= SMOOTH).then(|| (p + line * (n.dot(q - p) / closing), line))
}

/// Where the planes of a side and of another flat face meet: a point of that line, and the direction along the side square
/// to it, towards the outside of the other. `None` where they are all but one plane.
fn corner((at, side): Flat, (q, n): Flat) -> Option<(Point3, Vec3)> {
    let m = n - side * side.dot(n);
    let size = m.length();
    if size < STEEP {
        return None;
    }
    let on = q + side * side.dot(at - q);
    Some((on - m * (n.dot(on - q) / (size * size)), m / size))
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
        let of_piece = ledge.piece.iter().flat_map(Piece::points);
        let under = ledge.under.iter().map(|u| (u, None));
        for (under, of) in under.chain(of_piece.map(|(u, of)| (u, Some(of)))) {
            pay(budget, 1, stop)?;
            let walled = walls(body, ledge.beside[0], under, outwards, proofs, budget, stop)?;
            let lacks = match walled {
                Some(true) => lacks(made, (under.at, of), on, proofs, budget, stop)?,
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
    &Under {
        at,
        behind,
        clear,
        other,
        flat,
    }: &Under,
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
    let places = behind.into_iter().flatten().map(|p| (Some(f), (p, clear)));
    for (f, place) in places.chain(other.map(|x| (None, x))) {
        let there = stands(body, (f, flat), place, outwards, proofs, budget, stop)?;
        if there != Some(true) {
            return Ok(there);
        }
    }
    Ok(Some(true))
}

/// Whether the side `f` of `body`, or another face that carries it on, stands at `place`, with `clear` out of it: any face
/// without an `f`. `None` where a read does not tell.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn stands(
    body: &Brep,
    (f, flat): (Option<FaceId>, bool),
    (place, clear): (Point3, Vec3),
    outwards: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    pay(budget, 1, stop)?;
    // the side's own face tells it, however narrow the space before it is
    let foot = match f {
        Some(f) => or_none(face_uv(body, f, place, budget, stop))?,
        None => None,
    };
    if foot.is_some_and(|x| x.gap.mm() <= clear.length() && x.side == Some(UvSide::Inside)) {
        return Ok(Some(true));
    }
    if flat {
        // past the end of a side that leans, a point a little way on through another face is no place on it
        match or_none(classify_point_under(body, place, proofs, budget, stop))? {
            Some(PointClass::On(_)) => {}
            Some(_) => return Ok(Some(false)),
            None => return Ok(None),
        }
    }
    // or it goes on there in another face; at the side's very end these two are on the face beside it, and it does not
    let inside = is_in(body, place - clear, !outwards, proofs, budget, stop)?;
    if inside != Some(true) {
        return Ok(inside);
    }
    is_in(body, place + clear, outwards, proofs, budget, stop)
}

/// Whether the shell `made` has no material at `p`, `None` where no ray tells; where `p` is on its boundary, whether it
/// is told to have it there, and `on` where it is not told. Of a part of a wall, `of`, that goes across that boundary no more than what
/// stands out of it is lacking, which is nothing where it is thinner than the least given.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn lacks(
    made: &Brep,
    (p, of): (Point3, Option<(&Cell, f64)>),
    on: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    let at = or_none(classify_point_under(made, p, proofs, budget, stop))?;
    match at {
        Some(PointClass::In(r)) => Ok(Some(made.region(r).is_some_and(|r| !r.is_solid()))),
        Some(PointClass::On(Entity::Face(f))) if on => {
            Ok(Some(!within(made, f, (p, of), budget, stop)?))
        }
        Some(PointClass::On(_)) => Ok(Some(on)),
        _ => Ok(None),
    }
}

/// Whether `p`, within the resolution of the face `f`, is on the material's side of it, or the part `of` that it is in stands out of that
/// by less than the least given: not where that is not told.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn within(
    made: &Brep,
    f: FaceId,
    (p, of): (Point3, Option<(&Cell, f64)>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(foot) = or_none(face_uv(made, f, p, budget, stop))? else {
        return Ok(false);
    };
    let out = or_none(outward_normal_near(made, f, p, budget, stop))?.flatten();
    // a thousandth of the resolution is far more than the foot is off by, and far less than a wall may lack
    let least = 1e-3 * made.resolution().zone().mm();
    Ok(out.is_some_and(|n| {
        let thin = |(cell, least): (&Cell, f64)| cell.reach(foot.point, n)[1] < least;
        n.dot(p - foot.point) < -least || of.is_some_and(thin)
    }))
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

/// How a curved face stands to a piece of a wall.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Curved {
    /// Further off than the wall is thick.
    Far,
    /// Clear of the piece, but its own wall may reach into it.
    Near,
    /// It touches the piece or goes into it, or that is not told.
    Touches,
}

/// How the curved face `x` of `body` stands to `tool`, the piece `cell` of a wall `d` as a body.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn curved(
    body: &Brep,
    x: Face<'_>,
    (cell, tool): (&Cell, &Brep),
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Curved, OffsetError> {
    let tol = body.resolution().zone().mm();
    pay(budget, tool.faces().len(), stop)?;
    let all: Vec<FaceId> = tool.faces().map(Face::id).collect();
    let aim = scx_surface::Aim::Width(d / 64.0);
    let near = scx_bodyq::faces_contact(body, &[x.id()], tool, &all, aim, budget, stop);
    pay(budget, 0, stop)?;
    let least = match near {
        Ok(gap) => gap.gap.lower(),
        Err(scx_bodyq::ContactError::Short { reached, .. }) => reached.gap.lower(),
        Err(scx_bodyq::ContactError::Query(e)) => match read(e) {
            Some(e) => return Err(e),
            None => 0.0,
        },
    };
    // clear of the sides of the piece it is all outside or all inside
    let outside = x.uses().next().is_some_and(|u| {
        let p = u.start().point();
        cell.0.iter().any(|side| cell.past(side, p))
    });
    Ok(if least <= tol || !outside {
        Curved::Touches
    } else if least <= d + tol {
        Curved::Near
    } else {
        Curved::Far
    })
}

impl Flats {
    /// The piece of the wall `d` that can be lacking under the flat ledge `l` between the flat side `f` and the flat
    /// opening `o`, `rail` and `rim` the ends of its edges with the opening and with the side; and whether no curved face
    /// touches it, so that each of its parts is in the wall or out of it as a whole. `None` where one of the three
    /// faces is not flat or they stand too near to one plane.
    ///
    /// A curved face that does not touch the piece changes nothing, wherever it is.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each face charged before it is looked at; [`OffsetError::Stopped`].
    fn piece(
        &mut self,
        body: &Brep,
        [l, f, o]: [FaceId; 3],
        ([d, tol, rounding], turn): ([f64; 3], f64),
        [rail, rim]: [[Point3; 2]; 2],
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Piece, bool)>, OffsetError> {
        let mut of = |x| self.of(body, x, budget, stop);
        let [Some(level), Some(side), Some(way)] = [of(l)?, of(f)?, of(o)?] else {
            return Ok(None);
        };
        let steep = |n: Vec3| level.1.cross(n).length() >= STEEP;
        if !steep(side.1) || !steep(way.1) {
            return Ok(None);
        }
        let turned = |(p, n): (Point3, Vec3)| (p, n * turn);
        let flats = [(rim[0], level.1), side, (rail[0], way.1)].map(turned);
        let Some(room) = Room::of([d, tol, rounding], flats, [rail, rim]) else {
            return Ok(None);
        };
        // the faces round the three, and all that come near the piece: the walls behind them end it
        let mut round: BTreeSet<FaceId> = BTreeSet::new();
        for u in [l, f, o]
            .into_iter()
            .filter_map(|x| body.face(x))
            .flat_map(Face::uses)
        {
            pay(budget, 1, stop)?;
            round.extend(u.edge().fins().map(|x| x.face));
        }
        let over = Extent3d::hull(room.whole.corners()).and_then(|b| b.grown(d + tol));
        let (mut ends, mut insets) = (Vec::new(), Vec::new());
        let mut stands = Curved::Far;
        let mut tool: Option<Option<Brep>> = None;
        for x in body.faces() {
            pay(budget, 1, stop)?;
            let id = x.id();
            if [l, f, o].contains(&id) {
                continue;
            }
            let near =
                over.is_none_or(|b| x.bounding_box().is_none_or(|c| b.min_distance(&c) <= 0.0));
            if !near && !round.contains(&id) {
                continue;
            }
            if let Some(flat) = self.of(body, id, budget, stop)? {
                let (q, n) = turned(flat);
                let mut beside = BTreeSet::new();
                for u in x.uses() {
                    pay(budget, 1, stop)?;
                    beside.extend(u.edge().fins().map(|x| x.face).filter(|&g| g != id));
                }
                ends.push(End {
                    face: id,
                    flat: (q, n),
                    beside,
                });
                insets.push(((q - n * d, n), Origin::Offset(Entity::Face(id))));
            } else if near && stands < Curved::Touches {
                let tool = match &mut tool {
                    Some(tool) => tool,
                    None => tool.insert(room.whole.body(tol, doc, budget, stop)?),
                };
                stands = stands.max(match tool {
                    Some(tool) => curved(body, x, (&room.whole, tool), d, budget, stop)?,
                    None => Curved::Touches,
                });
            }
        }
        let [level, side, way] = flats;
        let mut planes = vec![
            (level, Origin::Face(l)),
            (side, Origin::Face(f)),
            (
                (side.0 - side.1 * d, side.1),
                Origin::Offset(Entity::Face(f)),
            ),
            (way, Origin::Face(o)),
        ];
        planes.append(&mut insets);
        let all = room.parted([l, f], &ends, stands == Curved::Near, budget, stop)?;
        let piece = Piece {
            all,
            planes,
            least: tol - rounding,
        };
        Ok(Some((piece, stands < Curved::Touches)))
    }

    /// Whether the ledge `l` is a cylinder and the side `f` its flat end, every face beside that a plane or a cylinder that
    /// stands square to it, and runs off to the side by no more than the resolution over the wall `d`: the wall behind the
    /// side is then the straight prism over it, as far as the body goes.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each edge charged before it is looked at; [`OffsetError::Stopped`].
    fn straight(
        &mut self,
        body: &Brep,
        ([l, f], d): ([FaceId; 2], f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let tol = body.resolution().zone().mm();
        // Off square by an angle of the sine `s`, a face runs `d` tan to the side, which is at most `d` s / (1 - s²).
        let straight = |s: f64| s <= EFF_ZERO_RAD && d * s <= tol * (1.0 - s * s);
        if !matches!(body.face(l).map(Face::surface), Some(Surface::Cylinder(_))) {
            return Ok(false);
        }
        let (Some(side), Some((_, n))) = (body.face(f), self.of(body, f, budget, stop)?) else {
            return Ok(false);
        };
        for u in side.uses() {
            pay(budget, 1, stop)?;
            for fin in u.edge().fins() {
                pay(budget, 1, stop)?;
                if fin.face == f {
                    continue;
                }
                let square = match body.face(fin.face).map(Face::surface) {
                    Some(Surface::Plane(p)) => straight(n.dot(p.frame().z().as_vec()).abs()),
                    Some(Surface::Cylinder(c)) => {
                        straight(n.cross(c.frame().z().as_vec()).length())
                    }
                    _ => false,
                };
                if !square {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// The ledges of `body` beside the faces `opened` that a wall by `t`, inwards below zero, is too
/// wide for.
///
/// The edges of a ledge are read at [`POINTS`] points of each. That finds the least width between straight
/// edges, which is at an end of one of them, and between flat faces the places to look at are worked out from the planes
/// ([`Room`]); between curved ones a width that is under the wall only between two of the points is not seen,
/// and the shell is as it was.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
pub(crate) fn narrow(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    doc: Document,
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
                    let [rail, rim] =
                        [rail_edge, edge].map(|e| [e.start().point(), e.end().point()]);
                    let piece = flats.piece(
                        body,
                        [l, f, o],
                        ([d, tol, rounding(rail[0], rim[0])], turn),
                        [rail, rim],
                        doc,
                        budget,
                        stop,
                    )?;
                    let piece = match piece {
                        Some((piece, true)) => Some(piece),
                        Some((piece, false)) => {
                            under.extend(piece.points().map(|(u, _)| *u));
                            None
                        }
                        None => None,
                    };
                    let straight = piece.is_none()
                        && turn > 0.0
                        && flats.straight(body, ([l, f], d), budget, stop)?;
                    out.push(Ledge {
                        face: l,
                        beside: [f, o],
                        largest,
                        under,
                        piece,
                        straight,
                    });
                }
            }
        }
    }
    Ok(out)
}

/// `done`, the shell of `body` open at `opened`, with the whole wall over its narrow `ledges`.
///
/// Where every one of them is between planes ([`Piece`]), the shell is united with what it lacks of the wall there, and nothing
/// else of the part is read. Else it is united with the shell that leaves the ledges where they are, which `again` makes for the
/// faces given it. Which of the two is told from the part before either is made.
///
/// # Errors
///
/// [`OffsetError::FaceCloses`] where that shell or the union is refused, or what is lacking is not told, naming the ledge;
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`] and a defect as they are.
pub(crate) fn walled(
    body: &Brep,
    done: Done<Shelled>,
    (opened, ledges): (&BTreeSet<FaceId>, &[Ledge]),
    t: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    again: impl FnOnce(&[FaceId], &mut Cx<'_>) -> Result<Done<Shelled>, OffsetError>,
) -> Result<Done<Shelled>, OffsetError> {
    let (d, outwards) = (t.abs(), t > 0.0);
    let named = |e: OffsetError| match refusal(ledges) {
        // a search that the budget or the stop ended declines nothing
        Some(refused) if e.declines() && OffsetError::of_spent(e.kind()).is_none() => refused,
        _ => e,
    };
    let known = |l: &Ledge| l.piece.is_some() || l.straight;
    let (other, changes, said) = if ledges.iter().all(known) {
        let made = lacking([body, &done.body], ledges, (outwards, d), budget, cx)?;
        match made.map_err(named)? {
            Some((other, from)) => (other, Told::Planes(from), Vec::new()),
            None => return refusal(ledges).map_or(Ok(done), Err),
        }
    } else {
        let mut stay = opened.clone();
        stay.extend(ledges.iter().map(|l| l.face));
        let stay: Vec<FaceId> = stay.into_iter().collect();
        let other = counted(budget, cx, |cx| again(&stay, cx), |d| Some(&d.report))?;
        let other = other.map_err(named)?;
        pay(budget, other.report.warnings.len(), cx.stop)?;
        let said = other.report.warnings.into_iter().filter(|w| {
            !matches!(
                w.kind,
                WarningKind::PickNotHonoured { .. } | WarningKind::ThinBesideOpening { .. }
            )
        });
        (
            other.body,
            Told::Shell(Box::new(other.changes)),
            said.collect(),
        )
    };
    let mut both = counted(
        budget,
        cx,
        |cx| scx_boolean::boolean(&done.body, &other, BooleanOp::Union, cx),
        |d| Some(&d.report),
    )?
    .map_err(|e| named(OffsetError::Boolean(e)))?;
    uncontacted(&both).map_err(|e| named(OffsetError::Boolean(e)))?;
    let mut charge = |n| pay(budget, n, cx.stop);
    // a face the other body brings is what that one is made from
    both.changes = both.changes.map_operand_origins_by(
        |_, x, pay| {
            let from = match &changes {
                Told::Shell(of) => match x {
                    Entity::Face(f) => of.faces.origins(f),
                    Entity::Edge(e) => of.edges.origins(e),
                    Entity::Vertex(v) => of.vertices.origins(v),
                    Entity::Region(_) | Entity::Shell(_) => None,
                },
                Told::Planes(of) => {
                    pay(1)?;
                    let of = match x {
                        Entity::Face(f) => of.get(&f).copied(),
                        _ => None,
                    };
                    return Ok(vec![of.unwrap_or(Origin::Free)]);
                }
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
    let mut both = both.kind::<Shelled>();
    both.report.warnings.extend(said);
    // the report's warnings come out in their order, each once
    composed(done, both, budget, cx.stop)
}

/// What each face of a piece of the wall is made from.
type Sources = BTreeMap<FaceId, Origin>;

/// What the faces of a body that a shell is united with are made from.
enum Told {
    /// Those of another shell of the same part.
    Shell(Box<Changes>),
    /// Those of a piece of the wall, by the planes they lie on.
    Planes(Sources),
}

/// What `made`, the shell of `body`, lacks of the walls behind the sides of `by` in the piece beside each, as one body, with
/// what each of its faces is made from. `None` where that is nothing, or not told. The inner error is one of the
/// union of the parts.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the reads.
fn lacking(
    [body, made]: [&Brep; 2],
    ledges: &[Ledge],
    (outwards, d): (bool, f64),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Option<(Brep, Sources)>, OffsetError>, OffsetError> {
    let (tol, proofs) = (body.resolution().zone().mm(), cx.settings.proofs);
    let mut parts: Vec<Brep> = Vec::new();
    let mut behind: BTreeSet<FaceId> = BTreeSet::new();
    for ledge in ledges {
        let f = ledge.beside[0];
        let Some(piece) = &ledge.piece else {
            if behind.insert(f) {
                match whole_wall(body, f, d, budget, cx)? {
                    Ok(Some(part)) => parts.push(part),
                    none => return Ok(none.map(|_| None)),
                }
            }
            continue;
        };
        let Some(cells) = piece.lacking([body, made], f, outwards, proofs, budget, cx.stop)? else {
            return Ok(Ok(None));
        };
        for cell in cells {
            match cell.body(tol, *cx.doc, budget, cx.stop)? {
                Some(part) => parts.push(part),
                None => return Ok(Ok(None)),
            }
        }
    }
    let Some((first, rest)) = parts.split_first() else {
        return Ok(Ok(None));
    };
    let whole = if rest.is_empty() {
        first.clone()
    } else {
        let rest: Vec<&Brep> = rest.iter().collect();
        let all = |cx: &mut Cx<'_>| scx_boolean::boolean_all(first, &rest, BooleanOp::Union, cx);
        match counted(budget, cx, all, |d| Some(&d.report))? {
            Ok(done) => done.body,
            Err(e) => return Ok(Err(OffsetError::Boolean(e))),
        }
    };
    let mut planes: Vec<(Flat, Origin)> = Vec::new();
    for ledge in ledges {
        pay(
            budget,
            1 + ledge.piece.as_ref().map_or(0, |p| p.planes.len()),
            cx.stop,
        )?;
        planes.extend(ledge.piece.iter().flat_map(|p| p.planes.iter().copied()));
    }
    for &f in &behind {
        let Some(face) = body.face(f) else { continue };
        if let Some((p, n)) = outward_flat(face, budget, cx.stop)? {
            planes.push(((p, n), Origin::Face(f)));
            planes.push(((p - n * d, n), Origin::Offset(Entity::Face(f))));
        }
    }
    let mut from = BTreeMap::new();
    for face in whole.faces() {
        let Some((p, n)) = outward_flat(face, budget, cx.stop)? else {
            continue;
        };
        for ((q, m), origin) in &planes {
            pay(budget, 1, cx.stop)?;
            if n.cross(*m).length() < SMOOTH && m.dot(p - *q).abs() <= tol {
                from.insert(face.id(), *origin);
                break;
            }
        }
    }
    Ok(Ok(Some((whole, from))))
}

/// The whole wall `d` behind the flat side `f` of `body`, every face beside which stands square to it: the straight prism
/// over the side. `None` where its outline makes none, or some of it is not in the body: another face ends the
/// wall there. The inner error is one of the Boolean that tells that.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of a step.
fn whole_wall(
    body: &Brep,
    f: FaceId,
    d: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Option<Brep>, OffsetError>, OffsetError> {
    let Some(side) = body.face(f) else {
        return Ok(Ok(None));
    };
    let Some((_, n)) = outward_flat(side, budget, cx.stop)? else {
        return Ok(Ok(None));
    };
    let Some(wall) = prism_over(side, n, body.resolution(), d, budget, cx)? else {
        return Ok(Ok(None));
    };
    let past = |cx: &mut Cx<'_>| scx_boolean::boolean(&wall.body, body, BooleanOp::Subtract, cx);
    Ok(match counted(budget, cx, past, |d| Some(&d.report))? {
        Ok(past) => Ok(past.body.lumps().next().is_none().then_some(wall.body)),
        Err(e) => Err(OffsetError::Boolean(e)),
    })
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
        let found = narrow(body, open, -1.0, Document::default(), &mut budget, stop);
        (found.map(|l| l.len()), budget.used())
    }

    /// A bar's end a hair out of square is straight behind for a wall over which its side runs off by no more than the
    /// resolution, and not for a thicker one; further out of square than two directions may be and count as one, for none.
    #[test]
    fn a_bars_end_is_square_as_far_as_its_wall_runs() {
        let doc = Document::default();
        let mm = Length::from_mm;
        for (lean, walls) in [
            (0.0, [(5.0, true), (100.0, true)]),
            (1.6e-6, [(6.2, true), (6.3, false)]),
            (-1.6e-6, [(6.2, true), (6.3, false)]),
            (1.8e-6, [(0.5, false), (5.0, false)]),
        ] {
            let mut plain = PlainCx::new();
            let frame = |at, z| scx_num::frame::Frame::new(at, z, Vec3::X).unwrap();
            let bar = scx_make::cylinder(
                &frame(Point3::ORIGIN, Vec3::Z),
                mm(5.0),
                mm(40.0),
                &mut plain.cx(&doc),
            );
            // the part above a plane that leans by `lean` in y
            let z = Vec3::new(0.0, scx_num::fmath::sin(lean), scx_num::fmath::cos(lean));
            let tool = scx_make::cylinder(
                &frame(Point3::new(0.0, 0.0, 30.0), z),
                mm(20.0),
                mm(30.0),
                &mut plain.cx(&doc),
            );
            let body = scx_boolean::boolean(
                &bar.unwrap().body,
                &tool.unwrap().body,
                BooleanOp::Subtract,
                &mut plain.cx(&doc),
            );
            let body = body.unwrap().body;
            let side = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
            let l = body.faces().find(side).unwrap().id();
            let high = |f: &Face<'_>| !side(f) && f.uses().all(|u| u.start().point().z > 20.0);
            let f = body.faces().find(high).unwrap().id();
            for (d, want) in walls {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let got = Flats::default().straight(&body, ([l, f], d), &mut budget, &stop);
                assert_eq!(got.unwrap(), want, "{lean} {d}");
            }
        }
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
            let mut ends: Vec<End> = (1..=n)
                .map(|i| End {
                    face: FaceId::from_raw(i + 2),
                    flat: (at(0.0, 3.0 * f64::from(i)), Vec3::Y),
                    beside: [0, 1].map(FaceId::from_raw).into(),
                })
                .collect();
            if back {
                ends.reverse();
            }
            let mut budget = Budget::new(grant);
            let long = 3.0 * f64::from(n) + 1.0;
            let of = [1.0, 1e-5, 1e-14];
            let room = Room::of(of, faces, edges(long)).unwrap();
            let found = room.parted(
                [0, 1].map(FaceId::from_raw),
                &ends,
                false,
                &mut budget,
                stop,
            );
            let told = |all: Vec<Part>| -> Vec<Vec<Under>> {
                all.into_iter().flat_map(|p| p.told).collect()
            };
            (found.map(told), budget.used())
        };
        let go = Stop::new();
        for n in [2_u32, 8, 32] {
            let mut told = Vec::new();
            for back in [false, true] {
                let (found, whole) = look(n, back, u64::MAX, &go);
                let found = found.unwrap();
                for i in 0..=n {
                    let from = 3.0 * f64::from(i);
                    let within = |u: &Vec<Under>| {
                        u.first().is_some_and(|u| {
                            u.at.y > from && u.at.y < from + 2.0 && u.at.x > 0.4 && u.at.x < 1.0
                        })
                    };
                    assert!(found.iter().any(within), "{n} {i}");
                }
                // no more points than stretches, each parted by the opening, and no more work than each end against each stretch
                assert!(found.len() <= 4 * n as usize + 6, "{} for {n}", found.len());
                assert!(whole <= 2 * u64::from(3 * n + 6).pow(2), "{whole} for {n}");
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
