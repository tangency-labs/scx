// Written for solidcorex. Apache-2.0. New: the pin has no thin-place query.
//! Where a body is thin: pairs of its own faces that come closer than a given length
//! (research 74 §2.3 and Q4, as built in §56).
//!
//! **The definition** (74 Q4). A thin place is a pair of faces of one body that share no
//! boundary point (no edge and no vertex) and whose least distance is below `below`. Faces
//! that share an edge or a vertex meet there, so their gap is zero by their topology, not by
//! a thin wall; they are left out whole. A wedge thin near the edge its faces share is
//! therefore not found (74 asked for the pair to be left out near the edge only; see §56).
//!
//! **The method.** Every other pair of faces whose certified boxes come within `below` is
//! bracketed by [`faces_contact`], the contact search over the two faces, their edges and
//! their vertices, with the aim [`Aim::Decide`]: until the bracket is above `below`, at or
//! under it, or within the body's coincidence of it. A pair whose boxes are farther apart
//! than `below` cannot be thin and is passed over. The others are named face by
//! face, on a body of many faces by a tree of the boxes, so that not every pair is looked at and
//! only one face's are held; 16 tests of a pair or steps in the tree are a unit of work, and so is
//! each box in it. A small budget can so end before any pair is close enough to search. Pairs are
//! visited in face id order under one budget, so the same body gives the same places and the same
//! work.
//!
//! **Which side.** The witness joins a point of each face. The region its midpoint lies in
//! ([`classify_point`]) says whether the place is across material (a thin wall) or across
//! air (a narrow slot or gap). A midpoint on the boundary (a witness along a third face's
//! rim, as on a slot's end cap) is tried again with the witness moved its own length square
//! to itself, four ways, kept only where both moved ends still lie on their faces; a
//! midpoint still on the boundary, or no witness, leaves it [`Across::Undecided`].

use core::ops::ControlFlow;
use std::collections::BTreeSet;

use scx_algo::box_tree::BoxTree;
use scx_brep::{Brep, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_surface::{Aim, Short};

use crate::classify::{PointClass, classify_point};
use crate::contact::{BoundaryGap, ContactError, faces_contact};
use crate::error::{BodyqError, BodyqRefusal};
use crate::geom::coincidence;
use crate::reads::face_contains;

/// The relative rounding allowed on a box distance before a pair is passed over.
const ROUND: f64 = 8.0 * f64::EPSILON;

/// A length whose square still has all its digits (the root of the least normal number, 1.49e-154,
/// rounded up): of a shorter one [`Extent3d::min_distance`] may lose any part.
const LEAST: f64 = 1.5e-154;

/// Steps in the tree of the faces' boxes to a unit of work.
const STEPS_PER_UNIT: u32 = 16;

/// The most faces whose pairs are looked at one after the other, without a tree.
const SCANNED: usize = 20;

/// How a thin place's gap stands against `below`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Under {
    /// The gap is proved at most `below`.
    Proved,
    /// The gap is `below` to within the body's coincidence: the bracket straddles it and
    /// is no wider than the coincidence.
    Level,
}

/// What lies between a thin place's two faces, read at the witness's midpoint.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Across {
    /// The midpoint is in a solid region: a thin wall.
    Material,
    /// The midpoint is in a region with no material: a narrow gap.
    Air,
    /// The midpoint is on the boundary, or there is no witness.
    Undecided,
}

/// Two faces of a body closer than the length asked about.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThinPlace {
    /// The two faces, the lower id first.
    pub faces: [FaceId; 2],
    /// Their gap's bracket and witness: `witness.a` is on `faces[0]` or its boundary,
    /// `witness.b` on `faces[1]` or its boundary.
    pub closest: BoundaryGap,
    /// How the gap stands against `below`.
    pub under: Under,
    /// What lies between the faces.
    pub across: Across,
}

/// Where [`thin_places`] ended early: the pair it was on, what that pair's search reached,
/// and the places found among the pairs before it. Where it ended between two searches, while it
/// looked for the next pair, that is the last pair searched, and `found` holds it too if it is thin.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    /// The pair whose search ended, or the last one searched.
    pub faces: [FaceId; 2],
    /// The bracket and witness that pair's search reached.
    pub reached: BoundaryGap,
    /// Why it ended.
    pub why: Short,
    /// The places found before it ended, in order: with the last pair searched where it ended
    /// between two searches and that pair is thin.
    pub found: Vec<ThinPlace>,
}

/// Why [`thin_places`] gave no complete answer.
#[derive(Debug, Clone, PartialEq)]
pub enum ThinError {
    /// One pair's search, or the classification after it, ended before it decided (the
    /// budget ran out, the caller stopped it, or the bracket could not be cut finer), or it ended
    /// between two searches, on the way to the next pair.
    Short(Box<Cut>),
    /// The query itself failed: a refused request or a body it cannot read.
    Query(BodyqError),
}

impl From<BodyqError> for ThinError {
    fn from(e: BodyqError) -> Self {
        Self::Query(e)
    }
}

impl core::fmt::Display for ThinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Short(c) => write!(
                f,
                "thin place search ended at [{}, {}] mm: {}",
                c.reached.gap.lower(),
                c.reached.gap.upper(),
                c.why
            ),
            Self::Query(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for ThinError {}

/// Every pair of `body`'s faces that share no edge or vertex and come within `below` of
/// each other, in face id order (see the module note).
///
/// # Errors
///
/// [`ThinError::Short`] when a pair's search ends before it decides, or between two searches,
/// with the places found until then ([`Cut`]); [`ThinError::Query`] with [`BodyqError::Exhausted`] or [`BodyqError::Cancelled`]
/// when it ends among the boxes, before the first pair is searched, with [`BodyqRefusal::Tolerance`] for a
/// `below` that is not finite and above zero, [`BodyqRefusal::EmptyBody`] for a body with no
/// face, and the searches' and the classification's own errors.
pub fn thin_places(
    body: &Brep,
    below: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<ThinPlace>, ThinError> {
    let below = below.mm();
    if !(below.is_finite() && below > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance).into());
    }
    let mut faces: Vec<Face<'_>> = body.faces().collect();
    if faces.is_empty() {
        return Err(BodyqError::Refused(BodyqRefusal::EmptyBody).into());
    }
    faces.sort_by_key(|f| f.id());
    let corners: Vec<BTreeSet<VertexId>> = faces.iter().map(|f| corners_of(*f)).collect();
    let aim = Aim::Decide {
        allowance: below,
        width: coincidence(body, None),
    };
    let mut found = Vec::new();
    // The last pair searched and what its search met.
    let mut last: Option<([FaceId; 2], BoundaryGap)> = None;
    let mut steps = Steps::default();
    let near = Near::new(&faces, &corners, below, budget, stop)?;
    let mut row = Vec::new();
    for (i, a) in faces.iter().enumerate() {
        if let Err(e) = near.row(i, &mut row, &mut steps, budget, stop) {
            return Err(match last {
                Some((pair, reached)) => cut(e, pair, reached, found),
                None => e.into(),
            });
        }
        for b in row.iter().filter_map(|&j| faces.get(j)) {
            let pair = [a.id(), b.id()];
            let closest = match faces_contact(body, &[pair[0]], body, &[pair[1]], aim, budget, stop)
            {
                Ok(c) => c,
                Err(ContactError::Query(e)) => return Err(e.into()),
                Err(ContactError::Short { reached, why }) => {
                    return Err(ThinError::Short(Box::new(Cut {
                        faces: pair,
                        reached,
                        why,
                        found,
                    })));
                }
            };
            last = Some((pair, closest));
            let under = match closest.gap.exceeds(below) {
                Some(true) => continue,
                Some(false) => Under::Proved,
                None => Under::Level,
            };
            let across = match across(body, pair, &closest, budget, stop) {
                Ok(a) => a,
                Err(e) => return Err(cut(e, pair, closest, found)),
            };
            found.push(ThinPlace {
                faces: pair,
                closest,
                under,
                across,
            });
        }
    }
    Ok(found)
}

/// An error of the classification after `pair`'s search: the budget's and the stop's as
/// [`ThinError::Short`] with the bracket the search met, the rest as they are.
fn cut(e: BodyqError, pair: [FaceId; 2], reached: BoundaryGap, found: Vec<ThinPlace>) -> ThinError {
    let why = match e {
        BodyqError::Exhausted { limit } => Short::Exhausted(Exhausted { limit }),
        BodyqError::Cancelled => Short::Stopped,
        e => return ThinError::Query(e),
    };
    ThinError::Short(Box::new(Cut {
        faces: pair,
        reached,
        why,
        found,
    }))
}

/// The vertices on `face`'s boundary.
fn corners_of(face: Face<'_>) -> BTreeSet<VertexId> {
    face.uses()
        .map(scx_brep::Use::edge)
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect()
}

/// The box tests made so far. They cost a unit, and a look at the stop, every
/// [`STEPS_PER_UNIT`].
#[derive(Default)]
struct Steps(u32);

impl Steps {
    fn step(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), BodyqError> {
        if self.0.is_multiple_of(STEPS_PER_UNIT) {
            stop.check()?;
            budget.charge(1)?;
        }
        self.0 = self.0.wrapping_add(1);
        Ok(())
    }
}

/// Which later faces share no corner with a face and may come within `below` of it by their boxes.
struct Near<'a, 'b> {
    faces: &'a [Face<'b>],
    corners: &'a [BTreeSet<VertexId>],
    below: f64,
    /// `None` for a body of few faces.
    boxed: Option<Boxed>,
}

impl<'a, 'b> Near<'a, 'b> {
    /// A unit, and a look at the stop, for each box of a body of many faces.
    fn new(
        faces: &'a [Face<'b>],
        corners: &'a [BTreeSet<VertexId>],
        below: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BodyqError> {
        // perf: a tree of a few boxes costs more than it spares, and most pairs of so few faces
        // share a corner, so their boxes are not asked for. Both ways name the same pairs.
        let boxed = if faces.len() <= SCANNED {
            None
        } else {
            let mut boxes = Vec::with_capacity(faces.len());
            for f in faces {
                stop.check()?;
                budget.charge(1)?;
                boxes.push(f.bounding_box());
            }
            Some(Boxed::new(boxes, below))
        };
        Ok(Self {
            faces,
            corners,
            below,
            boxed,
        })
    }

    /// Fills `row` with the faces near face `i` that come after it, by their places, ascending.
    fn row(
        &self,
        i: usize,
        row: &mut Vec<usize>,
        steps: &mut Steps,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BodyqError> {
        row.clear();
        stop.check()?;
        let (Some(a), Some(own)) = (self.faces.get(i), self.corners.get(i)) else {
            return Ok(());
        };
        let joined = |j: usize| self.corners.get(j).is_none_or(|c| !own.is_disjoint(c));
        let mut step = || steps.step(budget, stop);
        if let Some(boxed) = &self.boxed {
            return boxed.row(i, self.below, joined, &mut step, row);
        }
        for (j, b) in self.faces.iter().enumerate().skip(i + 1) {
            step()?;
            let boxes = || a.bounding_box().zip(b.bounding_box());
            if !joined(j) && boxes().is_none_or(|(a, b)| !apart(&a, &b, self.below)) {
                row.push(j);
            }
        }
        Ok(())
    }
}

/// The boxes of many faces and a tree of those there are.
struct Boxed {
    boxes: Vec<Option<Extent3d>>,
    /// The places in `boxes` of the tree's items, and those of no box, ascending.
    at: Vec<usize>,
    missing: Vec<usize>,
    tree: BoxTree<Extent3d>,
    /// What the tree is asked with.
    tolerance: f64,
}

impl Boxed {
    fn new(boxes: Vec<Option<Extent3d>>, below: f64) -> Self {
        let (at, held): (Vec<usize>, Vec<Extent3d>) = boxes
            .iter()
            .enumerate()
            .filter_map(|(i, b)| b.map(|b| (i, b)))
            .unzip();
        let missing = (0..boxes.len())
            .filter(|&i| boxes.get(i).is_some_and(Option::is_none))
            .collect();
        let tree = BoxTree::new(&held);
        // The tree adds the tolerance to a coordinate, which rounds by the coordinate's size, where
        // [`apart`] takes the difference of the two, and squares it, which may lose a gap shorter
        // than [`LEAST`]: wide enough that it keeps every pair that one keeps.
        let size = tree.bounds().map_or(0.0, |b| {
            let (lo, hi) = (b.min(), b.max());
            [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
                .into_iter()
                .fold(0.0, |m: f64, x| m.max(x.abs()))
        });
        let tolerance = below * (1.0 + 2.0 * ROUND) + size * ROUND + LEAST;
        Self {
            boxes,
            at,
            missing,
            tree,
            tolerance,
        }
    }

    /// Adds to `row` the later places that are not `joined` to place `i` and whose boxes are not
    /// [`apart`] from its box by `below`, ascending; a box there is none of is near every other. A
    /// `step` for each node and box tested: only what is added is held.
    fn row(
        &self,
        i: usize,
        below: f64,
        joined: impl Fn(usize) -> bool,
        step: &mut impl FnMut() -> Result<(), BodyqError>,
        row: &mut Vec<usize>,
    ) -> Result<(), BodyqError> {
        let Some(own) = self.boxes.get(i).copied().flatten() else {
            for j in i + 1..self.boxes.len() {
                step()?;
                if !joined(j) {
                    row.push(j);
                }
            }
            return Ok(());
        };
        let walked = self.tree.visit_pruned(
            row,
            |_, _| false,
            |_, b| match step() {
                Ok(()) => ControlFlow::Continue(!b.are_disjoint(&own, self.tolerance)),
                Err(e) => ControlFlow::Break(e),
            },
            |row, p| {
                if let Some(&j) = self.at.get(p)
                    && j > i
                    && let Some(Some(b)) = self.boxes.get(j)
                    && !apart(&own, b, below)
                    && !joined(j)
                {
                    row.push(j);
                }
                ControlFlow::Continue(())
            },
        );
        if let ControlFlow::Break(e) = walked {
            return Err(e);
        }
        let later = self.missing.partition_point(|&j| j <= i);
        for &j in self.missing.iter().skip(later) {
            step()?;
            if !joined(j) {
                row.push(j);
            }
        }
        row.sort_unstable();
        Ok(())
    }
}

/// Whether two boxes are farther apart than `below`, so that no point of one comes within
/// `below` of the other.
fn apart(a: &Extent3d, b: &Extent3d, below: f64) -> bool {
    a.min_distance(b) * (1.0 - ROUND) > below
}

/// What lies between the pair's faces at `closest`'s witness: the region of the witness's
/// midpoint or, when that is on the boundary, of the midpoint of the first of the witness
/// moved by its own length square to it, in the fixed order of [`moves`], whose ends both
/// lie on their faces (a segment as long, joining the same two faces).
fn across(
    body: &Brep,
    pair: [FaceId; 2],
    closest: &BoundaryGap,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Across, BodyqError> {
    let Some(w) = closest.witness else {
        return Ok(Across::Undecided);
    };
    let (a, b) = (w.a.point, w.b.point);
    let d = b - a;
    let mut tries = vec![Vec3::new(0.0, 0.0, 0.0)];
    tries.extend(moves(d));
    for (k, o) in tries.into_iter().enumerate() {
        if k > 0
            && !(face_contains(body, pair[0], a + o, budget, stop)?
                && face_contains(body, pair[1], b + o, budget, stop)?)
        {
            continue;
        }
        let mid = a + o + d * 0.5;
        if let PointClass::In(r) = classify_point(body, mid, budget, stop)? {
            return Ok(match body.region(r) {
                Some(region) if region.is_solid() => Across::Material,
                Some(_) => Across::Air,
                None => Across::Undecided,
            });
        }
    }
    Ok(Across::Undecided)
}

/// The four moves of length `|d|` square to `d`: `±e1`, `±e2` for `e1` square to `d` and
/// the world axis least along it, `e2 = d x e1`. None for a `d` with no direction.
fn moves(d: Vec3) -> Vec<Vec3> {
    let len = d.length();
    let Some(u) = d.normalized().map(UnitVec3::as_vec) else {
        return Vec::new();
    };
    let axis = if u.x.abs() <= u.y.abs() && u.x.abs() <= u.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if u.y.abs() <= u.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let Some(e1) = u.cross(axis).normalized().map(UnitVec3::as_vec) else {
        return Vec::new();
    };
    let Some(e2) = u.cross(e1).normalized().map(UnitVec3::as_vec) else {
        return Vec::new();
    };
    vec![e1 * len, e1 * -len, e2 * len, e2 * -len]
}

impl scx_brep::Located for Cut {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        [self.faces.loci(), self.reached.loci(), self.found.loci()].concat()
    }
}

impl scx_brep::Located for ThinError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Short(c0) => c0.loci(),
            Self::Query(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for ThinPlace {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        [self.faces.loci(), self.closest.loci()].concat()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::{Hole, plate};

    /// A plate with `n` by `n` holes of radius 1, 4 apart, its corner at `at`.
    fn holed(n: u32, at: Point3) -> Brep {
        let holes: Vec<Hole> = (0..n * n)
            .map(|i| Hole {
                centre: [4.0 * f64::from(i % n) + 2.0, 4.0 * f64::from(i / n) + 2.0],
                radius: 1.0,
            })
            .collect();
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let size = [4.0 * f64::from(n); 2];
        plate(
            &frame,
            size,
            Length::from_mm(2.0),
            &holes,
            &Document::default(),
        )
        .unwrap()
        .body
    }

    /// Every pair of `boxes` that is not apart, by the scan of them all.
    fn scan(boxes: &[Option<Extent3d>], below: f64) -> Vec<(usize, usize)> {
        let near = |a: &Option<Extent3d>, b: &Option<Extent3d>| {
            a.zip(*b).is_none_or(|(a, b)| !apart(&a, &b, below))
        };
        let mut out = Vec::new();
        for (i, a) in boxes.iter().enumerate() {
            for (j, b) in boxes.iter().enumerate().skip(i + 1) {
                if near(a, b) {
                    out.push((i, j));
                }
            }
        }
        out
    }

    /// Every pair the tree names, joined to nothing.
    fn treed(boxes: &[Option<Extent3d>], below: f64) -> Vec<(usize, usize)> {
        let near = Boxed::new(boxes.to_vec(), below);
        let mut out = Vec::new();
        for i in 0..boxes.len() {
            let mut row = Vec::new();
            near.row(i, below, |_| false, &mut || Ok(()), &mut row)
                .unwrap();
            out.extend(row.into_iter().map(|j| (i, j)));
        }
        out
    }

    /// The tree names the pairs of faces whose boxes are not apart, all of them in order, at
    /// lengths equal to a gap between boxes (1 to the plate's side, 2 between holes) and far
    /// from the origin too, where a coordinate rounds.
    #[test]
    fn the_tree_keeps_every_pair_whose_boxes_are_near() {
        for at in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0e5 / 3.0, -7.0e4 / 3.0, 0.1),
        ] {
            let body = holed(5, at);
            let faces: Vec<Face<'_>> = body.faces().collect();
            let boxes: Vec<_> = faces.iter().map(|f| f.bounding_box()).collect();
            for below in [1e-3, 0.5, 1.0, 1.0 + 1e-12, 2.0, 2.5, 100.0] {
                assert_eq!(treed(&boxes, below), scan(&boxes, below), "{below}");
            }
        }
    }

    /// As much for boxes anywhere, some of them missing, at lengths equal to the distance of two
    /// of them and one step either side of it, out to where a coordinate rounds by more than a
    /// box is wide.
    #[test]
    fn a_length_equal_to_a_distance_keeps_the_pair_at_any_size() {
        let mut rng = scx_base::hash::Rng::new(822);
        for shift in [0.0, 1.0e3 / 3.0, 1.0e9 / 3.0, 1.0e17 / 3.0] {
            for missing in [0, 7] {
                let boxes: Vec<Option<Extent3d>> = (0..40)
                    .map(|i| {
                        let mut to = |s: f64| [0; 3].map(|_| s * rng.next_signed_unit());
                        let (c, d) = (to(10.0), to(1.0));
                        let p = Point3::new(shift + c[0], c[1] - shift, c[2]);
                        let q = p + Vec3::new(d[0], d[1], d[2]);
                        let [a, b] = [p, q].map(|p| Extent3d::from_point(p).unwrap());
                        let b = a.union(b);
                        (missing == 0 || i % missing != 3).then_some(b)
                    })
                    .collect();
                for k in 1..boxes.len() {
                    let Some((a, b)) = boxes[k - 1].zip(boxes[k]) else {
                        continue;
                    };
                    let gap = a.min_distance(&b);
                    for below in [gap.next_down(), gap, gap.next_up()] {
                        if below <= 0.0 {
                            continue;
                        }
                        let got = treed(&boxes, below);
                        assert_eq!(got, scan(&boxes, below), "{shift} {missing} {below}");
                    }
                }
            }
        }
    }

    /// Points so near that the square of a gap is lost, at spacings either side of where it is.
    #[test]
    fn a_gap_whose_square_is_lost_keeps_the_pair() {
        for spacing in [
            1e-200, 1e-170, 1e-162, 3e-162, 1e-160, 1e-155, 1e-153, 1e-20,
        ] {
            let boxes: Vec<Option<Extent3d>> = (0..=20)
                .map(|i| Extent3d::from_point(Point3::new(f64::from(i) * spacing, 0.0, 0.0)))
                .collect();
            for below in [0.1 * spacing, spacing, 3.5 * spacing] {
                assert_eq!(
                    treed(&boxes, below),
                    scan(&boxes, below),
                    "{spacing} {below}"
                );
            }
        }
    }

    /// The sides of a pyramid all meet at its apex: each box holds it and no pair is one to
    /// search, so none is ever held; a walk ends at whichever step it is told to.
    #[test]
    fn a_fan_of_faces_holds_no_pair() {
        let n = 1024;
        let boxes: Vec<Option<Extent3d>> = (0..n)
            .map(|i| {
                let a = f64::from(i) * core::f64::consts::TAU / f64::from(n);
                let foot = Point3::new(
                    9.0 * scx_num::fmath::cos(a),
                    9.0 * scx_num::fmath::sin(a),
                    0.0,
                );
                let apex = Extent3d::from_point(Point3::new(0.0, 0.0, 5.0)).unwrap();
                Some(apex.union(Extent3d::from_point(foot).unwrap()))
            })
            .collect();
        let near = Boxed::new(boxes, 0.5);
        let mut row = Vec::new();
        let mut taken = 0_usize;
        for i in 0..near.boxes.len() {
            let mut step = || {
                taken += 1;
                Ok(())
            };
            near.row(i, 0.5, |_| true, &mut step, &mut row).unwrap();
        }
        assert_eq!(row.capacity(), 0);
        // each side meets every box and at most as many nodes
        assert!(taken <= 2 * 1024 * 1024, "{taken}");
        for last in 0..1024 {
            let mut left = last;
            let mut step = || {
                left = usize::checked_sub(left, 1).ok_or(BodyqError::Cancelled)?;
                Ok(())
            };
            let ended = near.row(0, 0.5, |_| true, &mut step, &mut row);
            assert_eq!(ended, Err(BodyqError::Cancelled), "{last}");
        }
    }

    /// Every pair of `faces` that is named to be searched.
    fn named(
        faces: &[Face<'_>],
        below: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(usize, usize)>, BodyqError> {
        let corners: Vec<_> = faces.iter().map(|f| corners_of(*f)).collect();
        let near = Near::new(faces, &corners, below, budget, stop)?;
        let (mut out, mut row, mut steps) = (Vec::new(), Vec::new(), Steps::default());
        for i in 0..faces.len() {
            near.row(i, &mut row, &mut steps, budget, stop)?;
            out.extend(row.iter().map(|&j| (i, j)));
        }
        Ok(out)
    }

    /// A few faces and many, each named the way its number asks for: the pairs of a scan that share
    /// no corner; and with a unit too few, or stopped, no answer.
    #[test]
    fn both_ways_name_the_pairs_of_a_scan() {
        for n in [1, 2, 3, 5] {
            let body = holed(n, Point3::new(0.0, 0.0, 0.0));
            let faces: Vec<Face<'_>> = body.faces().collect();
            let corners: Vec<_> = faces.iter().map(|f| corners_of(*f)).collect();
            let boxes: Vec<_> = faces.iter().map(|f| f.bounding_box()).collect();
            for below in [0.5, 1.0, 2.0, 100.0] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut want = scan(&boxes, below);
                want.retain(|&(i, j)| corners[i].is_disjoint(&corners[j]));
                let got = named(&faces, below, &mut budget, &stop).unwrap();
                assert_eq!(got, want, "{n} {below}");
                assert!(matches!(
                    named(&faces, below, &mut Budget::new(budget.used() - 1), &stop),
                    Err(BodyqError::Exhausted { .. })
                ));
                // stopped once the tree is built and walked for a first face
                let near = Near::new(&faces, &corners, below, &mut budget, &stop).unwrap();
                let (mut row, mut steps) = (Vec::new(), Steps::default());
                near.row(0, &mut row, &mut steps, &mut budget, &stop)
                    .unwrap();
                stop.set();
                assert_eq!(
                    near.row(1, &mut row, &mut steps, &mut budget, &stop),
                    Err(BodyqError::Cancelled)
                );
            }
        }
    }

    /// Four times the holes take about four times the work to name the pairs, not sixteen times.
    #[test]
    fn the_work_of_the_boxes_grows_with_the_faces() {
        let work = |n: u32| {
            let body = holed(n, Point3::new(0.0, 0.0, 0.0));
            let faces: Vec<Face<'_>> = body.faces().collect();
            let mut budget = Budget::unlimited();
            named(&faces, 0.5, &mut budget, &Stop::new()).unwrap();
            budget.used()
        };
        let (few, many) = (work(6), work(12));
        assert!(many <= 5 * few, "{few} {many}");
    }
}
