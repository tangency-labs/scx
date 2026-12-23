// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/query/like_features.rs` and its
// record reader `solidcore/crates/solidcore-ops/src/like_features.rs` (#28583), which have no
// upstream. Changes: walls and rims are read from the body itself, so there is no input to
// refuse; a length is compared within the coincidence of the entities compared, where the pin
// takes one tolerance for the body; two axes are one by their distance over both walls' reach,
// where the pin asks for a sine of 1e-9, and every two walls of a feature are compared, not
// only neighbours; a rim is a ring of edges at one height that goes round the wall once, judged
// whole, whatever its curves' kinds; a face written as NURBS is a wall where it is proved a
// cylinder.
//! [`like_features`]: the whole round holes and bosses of a body, grouped by size, so that one
//! size can be written for every feature it applies to (a drawing's `4X Ø6`, an AP242 pattern
//! of features).
//!
//! **A wall** is a cylinder face, or a NURBS face proved to be one
//! ([`scx_surface::recognize_kinds`]), with material on one side only: away from the axis (a
//! hole) or towards it (a boss). Two walls are one cylinder when they face the same way, their
//! radii agree, and each one's axis stays on the other's as far as either wall reaches.
//!
//! **A round feature** is a set of walls joined along edges, every two of them one cylinder, and
//! bounded by two whole rims. Agreement does not chain: walls of radii `R`, `R + 0.9 Z` and
//! `R + 1.8 Z` agree in turn but their ends do not, so the three are no feature.
//!
//! **A rim** is judged whole, however many edges it is cut into. Every use of an edge is taken in
//! the direction it runs with the material on one side. An edge the set uses once is free; a seam,
//! or an edge between two of the walls, is used twice, once each way. A set that uses an edge in
//! any other way is no feature. The free edges, followed the way they run from vertex to vertex,
//! must make two closed rings that between them pass each vertex once. Each ring lies at one
//! height along the axis, the two at different heights, and each goes round the axis once, the
//! two opposite ways ([`turns_round`]). A slot's ends, a hole cut by a slanted face and a wall
//! with a window are not round features.
//!
//! Why two such rings are enough: take the walls to be regular, all facing one way, and joined
//! where the body says they are. Seen from the axis they then map onto the common cylinder the
//! same way up, and the two uses of an edge inside the set cancel, so the free edges are all the
//! boundary there is. Go up a line of the cylinder from below both rims and count the boundary
//! crossed, with its sign: between the two rims' bands of heights the count is how often the
//! lower rim goes round, once, and above both it is none. As every wall is the same way up, that
//! counts the walls there. Within a rim's own band of heights the walls end at the rim as it
//! runs, not at its middle height.
//!
//! That holds to the accuracy agreed on, not point by point. Each wall is its own approximation
//! of the one cylinder; an edge's two uses cancel because they are one edge, though their trims
//! may be fitted a little apart; and the turns are those of the edges' curves in space, the gaps
//! between them crossed straight. Nor do vertices passed once show that a ring's curves nowhere
//! cross: that is taken from the body, as valid joins are.
//!
//! Each diameter is its own feature: a counterbored hole is two, and a countersink's cone is
//! none and does not lengthen the hole under it. Only the length of the wall counts, so a blind
//! hole is like a through hole as deep as it.
//!
//! **Like features** face the same way, and their radii and their lengths agree. Where they sit
//! and how they point does not matter. In face order, a feature joins the first group whose
//! first feature it is like, or starts one. Being like does not chain either: of lengths `L`,
//! `L + 0.9 Z` and `L + 1.8 Z` the middle one is like both others, so which of them it is
//! grouped with, and whether there are two groups or one of three, goes by the face order.
//!
//! **Agree** means within the coincidence ([`coincident`]): the body's resolution, or the
//! recorded accuracy of the features' own faces, edges and vertices where that is larger. Below
//! it the body does not hold two sizes apart; above it they are two sizes. The accuracy of any
//! other face of the body has no part in it, so a loosely fitted face elsewhere cannot make two
//! sizes one.
//!
//! **What is decided on.** Radii are the walls' own numbers. A rim's lowest and highest points
//! are enclosed ([`Curve::heights_over`](scx_curve::Curve::heights_over)): its height is the
//! middle between them, and a length is the distance between two such middles. Every comparison
//! of them takes the whole enclosure and is read finer where that straddles the coincidence, so
//! a comparison that is decided is decided the same wherever the rim is cut. What still straddles
//! it at the finest reading, or where a spline's halvings run out, is not taken to agree: such a
//! rim is none and its feature is left out, and two such features are not like. The features can
//! only be fewer for it, but the groups can be more, a size not proved like being its own.
//! Only a rim or a length within rounding of the coincidence itself, or a rim written with
//! thousands of spans that each lean near it, comes to that.
//! The length given is good to about a 1024th of the coincidence.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, VertexId};
use scx_curve::{CurveError, HeightReach, turns_round};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::Verdict;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, coincident};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{RecognizeKinds, Surface};

use super::bores::material_outside;
use crate::error::{BodyqDefect, BodyqError};
use crate::face_surface::face_surface;

/// How finely a rim's heights are read, as a share of the distance they are judged by: the first
/// reading, and the finer ones taken in turn where a decision straddles the one before. The last
/// is about the rounding of a height of 10 mm against the resolution.
const HEIGHT_SHARES: [f64; 3] = [
    1.0 / 1024.0,
    1.0 / (1024.0 * 1024.0),
    1.0 / (1024.0 * 1024.0 * 1024.0),
];

/// A whole round hole or boss: a cylinder's band between two circles square to its axis.
#[derive(Debug, Clone, PartialEq)]
pub struct RoundFeature {
    /// Its faces, ascending.
    pub faces: Vec<FaceId>,
    /// The axis point at its lower end along `axis`.
    pub origin: Point3,
    /// The unit axis, either way round.
    pub axis: UnitVec3,
    /// The radius, in mm (its [`spokesman`]'s).
    pub radius: f64,
    /// The distance between its two ends, in mm.
    pub length: f64,
    /// A hole (its material lies away from the axis) rather than a boss.
    pub inward: bool,
}

/// One cylindrical wall of one face.
struct Wall<'a> {
    face: Face<'a>,
    /// The axis point beside the middle of the wall's box. Everything is measured from it, so
    /// the rounding is that of the wall's size and not of how far off its frame is.
    middle: Vec3,
    axis: UnitVec3,
    /// The wall lies within this of `middle` along the axis.
    reach: f64,
    radius: f64,
    inward: bool,
    /// Which way its loops run with the material behind them: as they are written where it is on
    /// the face's back.
    outward: Sense,
    accuracy: Accuracy,
}

/// A free edge and the way the set's boundary runs along it.
type Way<'a> = (Edge<'a>, Sense);

/// A round feature as it is read: its walls' one cylinder between two rims.
struct Round<'w, 'a> {
    faces: Vec<FaceId>,
    wall: &'w Wall<'a>,
    accuracy: Accuracy,
    /// The coincidence of its own entities.
    tol: f64,
    /// Its rims, and how far each reaches along the axis from the wall's middle.
    rims: [Vec<Way<'a>>; 2],
    reach: [HeightReach; 2],
    /// The [`HEIGHT_SHARES`] they are read to.
    share: usize,
}

/// The round features of `body`, grouped into like features (module documentation). Groups are
/// in the order of their first feature, features in the order of their first face; a group of
/// one is a feature no other is like.
///
/// One unit of `budget` per face, per reading of a free edge and per pair of walls or features
/// compared, besides the proofs' own work on NURBS faces and the pieces read of a free edge.
/// Each polls `stop`.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`]; a [`BodyqError::Defect`] for a wall
/// with no box, an edge that cannot be enclosed or a coincidence that is not a length.
pub fn like_features(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<RoundFeature>>, BodyqError> {
    let mut walls = Vec::new();
    for face in body.faces() {
        budget.charge(1)?;
        stop.check()?;
        walls.extend(wall(body, face, budget, stop)?);
    }
    let mut groups: Vec<(Round<'_, '_>, Vec<RoundFeature>)> = Vec::new();
    for set in joined(body, &walls, budget, stop)? {
        let Some(mut found) = round_feature(body, &set, budget, stop)? else {
            continue;
        };
        let feature = found.feature();
        let mut home = None;
        for (first, group) in &mut groups {
            if alike(body, first, &mut found, budget, stop)? {
                home = Some(group);
                break;
            }
        }
        match home {
            Some(group) => group.push(feature),
            None => groups.push((found, vec![feature])),
        }
    }
    Ok(groups.into_iter().map(|(_, g)| g).collect())
}

/// The wall `face` is, or `None` where it is no cylinder or its material is not on one side.
fn wall<'a>(
    body: &Brep,
    face: Face<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Wall<'a>>, BodyqError> {
    if !matches!(face.surface(), Surface::Cylinder(_) | Surface::Nurbs(_)) {
        return Ok(None);
    }
    let one_sided = face.shell(FaceSide::Front).region().is_solid()
        != face.shell(FaceSide::Back).region().is_solid();
    if !one_sided {
        return Ok(None);
    }
    let accuracy = face.rim_accuracy().unwrap_or(Accuracy::ZERO);
    let cylinder = if let Surface::Cylinder(c) = face.surface() {
        *c
    } else {
        let within = Accuracy::new(coincident(body.resolution(), accuracy, Accuracy::ZERO))
            .ok_or(BodyqError::Defect(BodyqDefect::Tolerance))?;
        let found = face_surface(body, face.id())?.recognized_kinds(
            within,
            RecognizeKinds::Cylinder,
            budget,
            stop,
        )?;
        // A side left owed is not proved: the face is not known to be this wall.
        match found {
            Some(r) if r.owed.is_empty() => match r.surface {
                Surface::Cylinder(c) => c,
                _ => return Ok(None),
            },
            _ => return Ok(None),
        }
    };
    let held = face
        .surface_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoFaceBox { face: face.id() }))?;
    let (lo, hi) = (held.min().to_vec(), held.max().to_vec());
    let (origin, axis) = (cylinder.frame().origin().to_vec(), cylinder.frame().z());
    Ok(Some(Wall {
        face,
        middle: origin + axis * ((lo + hi) * 0.5 - origin).dot(*axis),
        axis,
        reach: (hi - lo).length() * 0.5,
        radius: cylinder.radius().mm(),
        inward: material_outside(face, cylinder.sense()),
        outward: if face.shell(FaceSide::Back).region().is_solid() {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        accuracy,
    }))
}

/// The sets of `walls` that join along edges, each two neighbours one cylinder, in face order
/// and the sets in the order of their first walls.
fn joined<'w, 'a>(
    body: &Brep,
    walls: &'w [Wall<'a>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<&'w Wall<'a>>>, BodyqError> {
    let mut users: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
    for (i, w) in walls.iter().enumerate() {
        for u in w.face.uses() {
            let on = users.entry(u.edge().id()).or_default();
            if on.last() != Some(&i) {
                on.push(i);
            }
        }
    }
    // Union-find with the smallest index as the root.
    let mut root: Vec<usize> = (0..walls.len()).collect();
    for on in users.values() {
        for (k, &i) in on.iter().enumerate() {
            for &j in on.iter().skip(k + 1) {
                budget.charge(1)?;
                stop.check()?;
                let (Some(a), Some(b)) = (walls.get(i), walls.get(j)) else {
                    continue;
                };
                let (ri, rj) = (find(&root, i), find(&root, j));
                if ri != rj
                    && one_cylinder(body, a, b)?
                    && let Some(r) = root.get_mut(ri.max(rj))
                {
                    *r = ri.min(rj);
                }
            }
        }
    }
    let mut sets: BTreeMap<usize, Vec<&Wall<'a>>> = BTreeMap::new();
    for (i, w) in walls.iter().enumerate() {
        sets.entry(find(&root, i)).or_default().push(w);
    }
    Ok(sets.into_values().collect())
}

/// The root of `i`.
fn find(root: &[usize], mut i: usize) -> usize {
    while let Some(&up) = root.get(i)
        && up != i
    {
        i = up;
    }
    i
}

/// Whether walls `a` and `b` lie on one cylinder, whichever is asked first: they face the same
/// way, their radii agree, and at both ends of each wall the two axes are together. Between two
/// such ends the distance to a line is no larger than at one of them.
fn one_cylinder(body: &Brep, a: &Wall<'_>, b: &Wall<'_>) -> Result<bool, BodyqError> {
    let tol = agreed(body, a.accuracy, b.accuracy)?;
    let on = |w: &Wall<'_>, axis: &Wall<'_>| {
        [-w.reach, w.reach]
            .iter()
            .all(|t| off_axis(w.middle + w.axis * *t, axis) <= tol)
    };
    Ok(a.inward == b.inward && (a.radius - b.radius).abs() <= tol && on(a, b) && on(b, a))
}

/// How far `p` is from `w`'s axis.
fn off_axis(p: Vec3, w: &Wall<'_>) -> f64 {
    let d = p - w.middle;
    (d - w.axis * d.dot(*w.axis)).length()
}

/// Whether every two of `set` are one cylinder, so that any of them stands for all.
fn all_one_cylinder(
    body: &Brep,
    set: &[&Wall<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    for (k, a) in set.iter().enumerate() {
        for b in set.iter().skip(k + 1) {
            budget.charge(1)?;
            stop.check()?;
            if !one_cylinder(body, a, b)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The wall whose cylinder stands for `set`: the most accurate, then the one with the farthest
/// reach, whose axis is the best known. Ties go by the cylinder's own numbers, so the choice
/// does not depend on the order of the faces.
fn spokesman<'w, 'a>(set: &[&'w Wall<'a>]) -> Option<&'w Wall<'a>> {
    let key = |w: &Wall<'_>| {
        let (m, k) = (w.middle, *w.axis);
        [
            w.accuracy.length().mm(),
            -w.reach,
            w.radius,
            m.x,
            m.y,
            m.z,
            k.x,
            k.y,
            k.z,
        ]
    };
    set.iter().copied().min_by(|a, b| {
        key(a)
            .iter()
            .zip(&key(b))
            .map(|(x, y)| x.total_cmp(y))
            .find(|o| o.is_ne())
            .unwrap_or(Ordering::Equal)
    })
}

/// The walls `set` as a round feature, or `None` where they are not all one cylinder between two
/// whole rims.
fn round_feature<'w, 'a>(
    body: &Brep,
    set: &[&'w Wall<'a>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Round<'w, 'a>>, BodyqError> {
    let Some(wall) = spokesman(set) else {
        return Ok(None);
    };
    let Some(rims) = free_ways(set).and_then(|free| two_rings(&free)) else {
        return Ok(None);
    };
    if !all_one_cylinder(body, set, budget, stop)? {
        return Ok(None);
    }
    let accuracy = set.iter().fold(wall.accuracy, |a, w| larger(a, w.accuracy));
    let tol = agreed(body, accuracy, Accuracy::ZERO)?;
    let mut read = |ring: &[Way<'a>]| height_reach(ring, wall, tol, 0, budget, stop);
    let [one, two] = &rims;
    let Some(a) = read(one)? else {
        return Ok(None);
    };
    let Some(b) = read(two)? else {
        return Ok(None);
    };
    let mut faces: Vec<FaceId> = set.iter().map(|w| w.face.id()).collect();
    faces.sort_unstable();
    let mut round = Round {
        faces,
        wall,
        accuracy,
        tol,
        rims,
        reach: [a, b],
        share: 0,
    };
    loop {
        match round.is_level() {
            Verdict::Yes => break,
            Verdict::No => return Ok(None),
            Verdict::Undecided => {
                if !round.read_finer(budget, stop)? {
                    return Ok(None);
                }
            }
        }
    }
    let [one, two] = &round.rims;
    let ways = [
        turns(one, wall, budget, stop)?,
        turns(two, wall, budget, stop)?,
    ];
    if !matches!(ways, [Some(1), Some(-1)] | [Some(-1), Some(1)]) {
        return Ok(None);
    }
    Ok(Some(round))
}

impl Round<'_, '_> {
    /// Whether each rim is at one height and the two at different ones.
    fn is_level(&self) -> Verdict {
        let [a, b] = self.reach;
        let apart = match within(b.middle() - a.middle(), self.tol) {
            Verdict::Yes => Verdict::No,
            Verdict::No => Verdict::Yes,
            Verdict::Undecided => Verdict::Undecided,
        };
        within(a.span(), self.tol)
            .and(within(b.span(), self.tol))
            .and(apart)
    }

    /// Reads the rims to the next of [`HEIGHT_SHARES`]; `false` where there is none.
    fn read_finer(&mut self, budget: &mut Budget, stop: &Stop) -> Result<bool, BodyqError> {
        if self.share + 1 >= HEIGHT_SHARES.len() {
            return Ok(false);
        }
        self.share += 1;
        for (ring, reach) in self.rims.iter().zip(&mut self.reach) {
            // Both hold the heights, so what they share does.
            if let Some(r) = height_reach(ring, self.wall, self.tol, self.share, budget, stop)? {
                *reach = reach.also(r);
            }
        }
        Ok(true)
    }

    /// Its rims' heights, the lower first.
    fn heights(&self) -> [Ivl; 2] {
        let [a, b] = self.reach.map(HeightReach::middle);
        if a.mid() <= b.mid() { [a, b] } else { [b, a] }
    }

    /// Its length, enclosed.
    fn length(&self) -> Ivl {
        let [lo, hi] = self.heights();
        hi - lo
    }

    /// It by its numbers.
    fn feature(&self) -> RoundFeature {
        let [lo, hi] = self.heights().map(Ivl::mid);
        RoundFeature {
            faces: self.faces.clone(),
            origin: (self.wall.middle + self.wall.axis * lo).to_point(),
            axis: self.wall.axis,
            radius: self.wall.radius,
            length: hi - lo,
            inward: self.wall.inward,
        }
    }
}

/// Whether every number of `d` is within `tol` of zero.
fn within(d: Ivl, tol: f64) -> Verdict {
    if -tol <= d.lo && d.hi <= tol {
        Verdict::Yes
    } else if d.lo > tol || d.hi < -tol {
        Verdict::No
    } else {
        Verdict::Undecided
    }
}

/// The edges that `set` uses once, each the way it is used with the material on one side; `None`
/// where an edge is used twice the same way, or more than twice.
fn free_ways<'a>(set: &[&Wall<'a>]) -> Option<Vec<Way<'a>>> {
    let mut uses: BTreeMap<EdgeId, (Edge<'a>, [usize; 2])> = BTreeMap::new();
    for w in set {
        for u in w.face.uses() {
            let with = u.sense() == w.outward;
            let (_, [on, back]) = uses
                .entry(u.edge().id())
                .or_insert_with(|| (u.edge(), [0, 0]));
            *(if with { on } else { back }) += 1;
        }
    }
    let mut free = Vec::new();
    for (edge, counts) in uses.into_values() {
        match counts {
            [1, 0] => free.push((edge, Sense::Forward)),
            [0, 1] => free.push((edge, Sense::Reversed)),
            [1, 1] => {}
            _ => return None,
        }
    }
    Some(free)
}

/// `free` as the two closed rings it makes, each in the order it runs, or `None` where it makes
/// anything else: an open chain, a vertex that two edges leave or reach, or another number of
/// rings.
fn two_rings<'a>(free: &[Way<'a>]) -> Option<[Vec<Way<'a>>; 2]> {
    let ends = |(edge, sense): &Way<'a>| {
        let [a, b] = edge.ends();
        match sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        }
    };
    let mut leaving: BTreeMap<VertexId, Way<'a>> = BTreeMap::new();
    for way in free {
        if leaving.insert(ends(way)[0], *way).is_some() {
            return None;
        }
    }
    // As many vertices are left as there are edges, so rings that close and use up every edge
    // reach each vertex once too.
    let mut rings = Vec::new();
    while let Some((start, first)) = leaving.pop_first() {
        let mut ring = vec![first];
        let mut at = ends(&first)[1];
        while at != start {
            let next = leaving.remove(&at)?;
            at = ends(&next)[1];
            ring.push(next);
        }
        rings.push(ring);
    }
    rings.try_into().ok()
}

/// How far `ring` reaches along `w`'s axis from its middle, read to the share `share` of `tol`,
/// or `None` where it is proved to reach over more than `tol`, or has a collapsed edge: it is no
/// rim.
fn height_reach(
    ring: &[Way<'_>],
    w: &Wall<'_>,
    tol: f64,
    share: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<HeightReach>, BodyqError> {
    let fine = tol * HEIGHT_SHARES.get(share).copied().unwrap_or(1.0);
    let mut held: Option<HeightReach> = None;
    for (edge, _) in ring {
        budget.charge(1)?;
        stop.check()?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let reach = curve
            .heights_over(*interval, w.middle.to_point(), w.axis, fine, budget, stop)
            .map_err(|e| of_curve(e, edge.id()))?
            .ok_or_else(|| unread(edge.id()))?;
        let all = held.map_or(reach, |h| h.hull(reach));
        if within(all.span(), tol) == Verdict::No {
            return Ok(None);
        }
        held = Some(all);
    }
    Ok(held)
}

/// How many times `ring` goes round `w`'s axis, or `None` where that is not proved.
fn turns(
    ring: &[Way<'_>],
    w: &Wall<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<i32>, BodyqError> {
    let mut curves = Vec::with_capacity(ring.len());
    for (edge, sense) in ring {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        curves.push((curve, *interval, *sense));
    }
    let Some((first, _)) = ring.first() else {
        return Ok(None);
    };
    turns_round(&curves, w.middle.to_point(), w.axis, budget, stop)
        .map_err(|e| of_curve(e, first.id()))
}

fn unread(edge: EdgeId) -> BodyqError {
    BodyqError::Defect(BodyqDefect::NoEdgeBox { edge })
}

fn of_curve(e: CurveError, edge: EdgeId) -> BodyqError {
    match e {
        CurveError::Exhausted(x) => BodyqError::of_budget(x),
        CurveError::Stopped => BodyqError::Cancelled,
        _ => unread(edge),
    }
}

/// Whether two round features are proved like: one way, one radius, one length. Their rims are
/// read finer while their lengths' enclosures leave it open.
fn alike(
    body: &Brep,
    a: &mut Round<'_, '_>,
    b: &mut Round<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    budget.charge(1)?;
    stop.check()?;
    let tol = agreed(body, a.accuracy, b.accuracy)?;
    if a.wall.inward != b.wall.inward || (a.wall.radius - b.wall.radius).abs() > tol {
        return Ok(false);
    }
    loop {
        match within(a.length() - b.length(), tol) {
            Verdict::Yes => return Ok(true),
            Verdict::No => return Ok(false),
            Verdict::Undecided => {
                let finer = [a.read_finer(budget, stop)?, b.read_finer(budget, stop)?];
                if finer == [false, false] {
                    return Ok(false);
                }
            }
        }
    }
}

/// The distance within which lengths of entities known to `a` and `b` agree, in mm.
fn agreed(body: &Brep, a: Accuracy, b: Accuracy) -> Result<f64, BodyqError> {
    let c = coincident(body.resolution(), a, b).mm();
    if c.is_finite() && c > 0.0 {
        Ok(c)
    } else {
        Err(BodyqError::Defect(BodyqDefect::Tolerance))
    }
}

fn larger(a: Accuracy, b: Accuracy) -> Accuracy {
    if b > a { b } else { a }
}
