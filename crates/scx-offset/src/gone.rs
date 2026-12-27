// Written for solidcorex. Apache-2.0.
//! What an offset of a body of planes closes by its own walls is gone (row PF9262): a hole, a pit,
//! a boss, a throat or a void whose own faces have passed each other at the end of the move.
//!
//! **Only the end places count** (ruled 12-25, for one call). The faces of such a *feature* are all
//! in what closes, so they go with it, however far each was asked to go, and what is gone counts for
//! nothing where something else ends up at the same place. So it is taken out of the input
//! ([`closed`]), and the other faces make their whole move on what is left. Nothing is made in
//! stages, and what a face passes on its way is not asked.
//!
//! **A feature** is a set of faces joined to the rest of the body only through whole inner loops of
//! faces outside it (its *mouths*), or a whole void or solid. Here each is convex: every corner of
//! it lies on the inner side of each of its planes. It is gone where the moved half-spaces have
//! nothing in common near the body, or a part thinner than the resolution at every point
//! ([`crate::reach::common`], by exact bounds, about the feature's own centre). Its mouths do not
//! count: a pit's floor raised past the plate's top closes nothing. No walls are paired, so a
//! throat of three walls is read as a square hole is. A part left thinner than the resolution is
//! named and recorded, as a join of planes is.
//!
//! **What is not decided here** goes as it did ([`Closed::left`], [`left_over`]).
//! - A feature that is gone while another one opens from it or stands on it and is not: the stem of a
//!   counterbore whose recess closes, a boss on a pit's floor, a bore in a pit's wall. Without the
//!   first the second would have no mouth. The move is made whole; where the result holds a face
//!   made of the closed feature's walls turned inside out, it is refused by name.
//! - A void with a solid in it, or a solid with a void in it.
//! - A neck that what is left hangs together by: between a chamber and the open, or two blocks. Without it
//!   they would be two.
//! - One that is not convex, that has two faces on one plane that go differently far, one standing
//!   while the other moves among them, or whose mouth touches another outline of its face.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Removal, Removed, Report, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId, FaceSide, Origin, RegionId, ShellId, VertexId};
use scx_num::budget::Budget;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported};
use crate::join::Offset;
use crate::planar::outer;
use crate::reach::{Common, common};

/// Two unit normals within this of each other (componentwise) are one direction.
const SAME_DIR: f64 = 1e-12;

/// Some faces joined to the rest of the body through whole inner loops alone.
struct Feature {
    faces: BTreeSet<FaceId>,
    /// The features with a mouth in a face of this one, each with that face.
    holds: Vec<(usize, FaceId)>,
}

/// What a move closes.
pub(crate) struct Closed {
    /// The body without what is gone, and what became of it; `None` where nothing was taken out.
    pub(crate) without: Option<Done<Offset>>,
    /// The faces of a feature that is gone but was left in, for what opens from it, less the faces
    /// that something opens from.
    pub(crate) left: BTreeSet<FaceId>,
}

/// What closes by its own walls where the faces of the body of planes `body` move by `asks`
/// (module docs), or `None` where nothing does.
///
/// # Errors
///
/// Those of the deletion ([`crate::passes::deleted`]); [`OffsetError::Exhausted`];
/// [`OffsetError::Stopped`].
pub(crate) fn closed(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Closed>, OffsetError> {
    // A feature closes only where faces come toward each other, by the zone between them.
    let zone = body.resolution().zone().mm();
    if !asks.iter().any(|a| a.1.mm().abs() > 0.5 * zone) || !crate::planar::takes(body, asks) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let features = features(body);
    let mut inner: Vec<Option<f64>> = Vec::with_capacity(features.len());
    for (i, f) in features.iter().enumerate() {
        // One that opens from itself is no convex one.
        if f.holds.iter().any(|h| h.0 == i) {
            inner.push(None);
            continue;
        }
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        inner.push(nothing_left(body, f, asks, zone, &mut budget)?);
    }
    cx.scratch.note_unreported(budget.used());
    let shut: Vec<bool> = inner.iter().map(Option::is_some).collect();
    let (goes, whole) = go(body, &features, shut);
    let mut left = BTreeSet::new();
    let mut out: Vec<FaceId> = Vec::new();
    let mut thin: Vec<(FaceId, Removed)> = Vec::new();
    for ((f, inner), goes) in features.iter().zip(&inner).zip(&goes) {
        let Some(inner) = *inner else { continue };
        if !goes {
            let open = |g: &&FaceId| f.holds.iter().all(|h| h.1 != **g);
            left.extend(f.faces.iter().filter(open).copied());
            continue;
        }
        out.extend(f.faces.iter().copied());
        if let Some((&first, r)) = f.faces.first().zip(sliver(body, f, asks, inner, zone)) {
            thin.push((first, r));
        }
    }
    if out.is_empty() {
        return Ok((!left.is_empty()).then_some(Closed {
            without: None,
            left,
        }));
    }
    // Nothing stays: the route that offsets a whole convex body says how far it falls short.
    if out.len() == body.faces().len() {
        return Ok(None);
    }
    // One face pushed through the whole solid it is on: the one-face rule takes the solid, for this
    // operation and the face move alike, with one body to the bit.
    if let [(f, _)] = asks
        && body.face(*f).is_some_and(|f| {
            [FaceSide::Front, FaceSide::Back].iter().any(|&s| {
                let r = f.shell(s).region();
                r.is_solid() && whole.contains(&r.id())
            })
        })
    {
        return Ok(None);
    }
    out.sort_unstable();
    // Whole voids and solids first: no face beside them has an outline to give up.
    let of_whole = |f: &FaceId| {
        body.face(*f).is_some_and(|f| {
            [FaceSide::Front, FaceSide::Back].map(|s| whole.contains(&f.shell(s).region().id()))
                != [false; 2]
        })
    };
    let (shut, rest): (Vec<FaceId>, Vec<FaceId>) = out.iter().partition(|f| of_whole(f));
    let mut done = if shut.is_empty() {
        None
    } else {
        Some(without_regions(body, &whole, &shut, cx)?)
    };
    if !rest.is_empty() {
        let asked: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
        let from = done.as_ref().map_or(body, |d| &d.body);
        let cut = crate::passes::deleted(from, &rest, &asked, cx)?;
        done = Some(match done {
            Some(d) => d.then(cut),
            None => cut,
        });
    }
    let Some(mut done) = done else {
        return Ok(None);
    };
    if !thin.is_empty() {
        let mut draft = done.body.edit();
        for (face, r) in thin {
            draft.note_removed(r);
            done.report.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::FeatureRemoved { how: r.how },
            });
        }
        done.report.warnings.sort();
        // Only the records change, so the changes stand as they are.
        done.body = draft
            .finish(cx.doc)
            .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?
            .0;
    }
    Ok(Some(Closed {
        without: Some(done),
        left,
    }))
}

/// Which of `features` go, of those `shut`, and the voids and solids of `body` that go with all their
/// walls. One stays
/// - while something opens from it that stays;
/// - where what is left would hang together through it alone: a neck between a chamber and the open,
///   or between two blocks;
/// - where all that hangs together goes and no void or solid goes with it.
fn go(body: &Brep, features: &[Feature], shut: Vec<bool>) -> (Vec<bool>, BTreeSet<RegionId>) {
    let mut goes = shut;
    loop {
        let on = |i: usize| goes.get(i) == Some(&true);
        let holds_one = |(i, f): (usize, &Feature)| on(i) && f.holds.iter().any(|h| !on(h.0));
        if let Some(g) = features.iter().enumerate().position(holds_one) {
            clear(&mut goes, &[g]);
            continue;
        }
        let pairs = || {
            let of =
                |(i, f): (usize, &Feature)| f.holds.iter().map(|h| (i, h.0)).collect::<Vec<_>>();
            features.iter().enumerate().flat_map(of).collect::<Vec<_>>()
        };
        // What hangs together of what goes, and of what stays.
        let pieces = pieces(
            features.len(),
            pairs().into_iter().filter(|&(a, b)| on(a) == on(b)),
        );
        let piece = |i: usize| pieces.get(i).copied();
        let mut beside: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        for (a, b) in pairs().into_iter().filter(|&(a, b)| on(a) != on(b)) {
            let (gone, stays) = if on(a) { (a, b) } else { (b, a) };
            if let (Some(gone), Some(stays)) = (piece(gone), piece(stays)) {
                beside.entry(gone).or_default().insert(stays);
            }
        }
        let members = |p: usize| -> Vec<usize> {
            (0..features.len())
                .filter(|&i| on(i) && piece(i) == Some(p))
                .collect()
        };
        if let Some((&neck, _)) = beside.iter().find(|b| b.1.len() > 1) {
            let of = members(neck);
            clear(&mut goes, &of);
            continue;
        }
        // Pieces with nothing left beside them: all the walls of a void or of a solid.
        let alone: BTreeSet<usize> = (0..features.len())
            .filter(|&i| on(i))
            .filter_map(piece)
            .filter(|p| !beside.contains_key(p))
            .collect();
        let walls = |p: usize| -> BTreeSet<FaceId> {
            let of = members(p).into_iter().filter_map(|i| features.get(i));
            of.flat_map(|f| f.faces.iter().copied()).collect()
        };
        let all: BTreeSet<FaceId> = alone.iter().flat_map(|&p| walls(p)).collect();
        let whole: BTreeSet<RegionId> = body
            .regions()
            .filter(|r| r.id() != RegionId::OUTSIDE)
            .filter(|r| {
                r.shells()
                    .flat_map(scx_brep::Shell::faces)
                    .all(|f| all.contains(&f.0.id()))
            })
            .map(scx_brep::Region::id)
            .collect();
        let has = |p: &usize| {
            let mut of = walls(*p).into_iter().filter_map(|f| body.face(f));
            of.any(|f| {
                let sides = [FaceSide::Front, FaceSide::Back];
                sides
                    .iter()
                    .any(|&s| whole.contains(&f.shell(s).region().id()))
            })
        };
        let Some(&none) = alone.iter().find(|p| !has(p)) else {
            return (goes, whole);
        };
        let of = members(none);
        clear(&mut goes, &of);
    }
}

fn clear(goes: &mut [bool], of: &[usize]) {
    for &i in of {
        if let Some(g) = goes.get_mut(i) {
            *g = false;
        }
    }
}

/// The least member of what hangs together with each of `n` by `pairs`.
fn pieces(n: usize, pairs: impl Iterator<Item = (usize, usize)>) -> Vec<usize> {
    let mut root: Vec<usize> = (0..n).collect();
    for (a, b) in pairs {
        let (a, b) = (find(&root, a), find(&root, b));
        if let Some(r) = root.get_mut(a.max(b)) {
            *r = a.min(b);
        }
    }
    (0..n).map(|i| find(&root, i)).collect()
}

fn find(root: &[usize], mut x: usize) -> usize {
    while let Some(&up) = root.get(x).filter(|&&up| up != x) {
        x = up;
    }
    x
}

/// `body` without its regions `gone` and their walls `faces`: each takes the kind of what is round
/// it.
fn without_regions(
    body: &Brep,
    gone: &BTreeSet<RegionId>,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let mut draft = body.edit();
    let mut shells: BTreeSet<ShellId> = BTreeSet::new();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut corners: BTreeSet<VertexId> = BTreeSet::new();
    for face in faces.iter().filter_map(|&f| body.face(f)) {
        shells.extend([FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).id()));
        edges.extend(face.uses().map(|u| u.edge().id()));
        corners.extend(face.uses().map(|u| u.start().id()));
    }
    for &f in faces {
        draft.remove_face(f);
    }
    for e in edges {
        draft.remove_edge(e);
    }
    for v in corners {
        draft.remove_vertex(v);
    }
    for s in shells {
        draft.remove_shell(s);
    }
    for &r in gone {
        draft.remove_region(r);
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    Ok(Done::new(body, changes, Report::empty(0)))
}

/// `done`, the move of `asks` on `body` with the closed walls `left` still in it, or the refusal where
/// it holds a face made of those alone that looks the other way from each: the count left it of a wall
/// turned inside out, and nothing is there.
///
/// One that looks the way its wall does is where the wall went on through what opens from the feature:
/// a floor raised past the ceiling into the bore above it is the bore's floor there.
pub(crate) fn left_over(
    body: &Brep,
    done: &Done<Offset>,
    left: &BTreeSet<FaceId>,
    asks: &[(FaceId, Length)],
) -> Result<(), OffsetError> {
    let looks = |f: scx_brep::Face<'_>| crate::thin::outward_plane(f).map(|p| p.1);
    let turned = |f: scx_brep::Face<'_>| {
        let mut of = done
            .changes
            .faces
            .origins(f.id())
            .into_iter()
            .flat_map(|o| o.iter())
            .peekable();
        let now = looks(f);
        let against = |g: &FaceId| {
            let was = body.face(*g).and_then(looks);
            was.zip(now).is_some_and(|(w, n)| w.dot(n) < 0.0)
        };
        of.peek().is_some()
            && of.all(|o| matches!(o, Origin::Face(g) if left.contains(g) && against(g)))
    };
    if !left.is_empty() && done.body.faces().any(turned) {
        return Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: asks.iter().map(|a| a.0).collect(),
                cause: None,
            },
        ));
    }
    Ok(())
}

/// The features of `body`: its faces, joined where an edge between two lies on no mouth.
fn features(body: &Brep) -> Vec<Feature> {
    let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let at: BTreeMap<FaceId, usize> = ids.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    // Each edge on a mouth, by the face the mouth is in.
    let mut mouths: BTreeMap<EdgeId, FaceId> = BTreeMap::new();
    for face in body.faces() {
        for l in face.loops().filter(|l| !outer(*l)) {
            mouths.extend(l.uses().map(|u| (u.edge().id(), face.id())));
        }
    }
    let sides = |e: scx_brep::Edge<'_>| {
        let mut of = e.fins().filter_map(|f| at.get(&f.face).copied());
        of.next().zip(of.next())
    };
    let joined = body.edges().filter(|e| !mouths.contains_key(&e.id()));
    let root = pieces(ids.len(), joined.filter_map(sides));
    let mut index: BTreeMap<usize, usize> = BTreeMap::new();
    let mut out: Vec<Feature> = Vec::new();
    let mut of: Vec<usize> = Vec::with_capacity(ids.len());
    for (i, &id) in ids.iter().enumerate() {
        let k = *index
            .entry(root.get(i).copied().unwrap_or(i))
            .or_insert_with(|| {
                out.push(Feature {
                    faces: BTreeSet::new(),
                    holds: Vec::new(),
                });
                out.len() - 1
            });
        of.push(k);
        if let Some(f) = out.get_mut(k) {
            f.faces.insert(id);
        }
    }
    for (e, holder) in &mouths {
        let Some((a, b)) = body.edge(*e).and_then(sides) else {
            continue;
        };
        let holder_at = at.get(holder).copied();
        let other = if holder_at == Some(a) { b } else { a };
        let part = |i: Option<usize>| i.and_then(|i| of.get(i).copied());
        if let (Some(by), Some(holds)) = (part(Some(other)), part(holder_at))
            && let Some(f) = out.get_mut(holds)
            && !f.holds.contains(&(by, *holder))
        {
            f.holds.push((by, *holder));
        }
    }
    out
}

/// At least the radius of the largest ball left in what `f` bounds once its faces have moved, where
/// that is gone (module docs), else `None`.
fn nothing_left(
    body: &Brep,
    f: &Feature,
    asks: &[(FaceId, Length)],
    zone: f64,
    budget: &mut Budget,
) -> Result<Option<f64>, OffsetError> {
    let exhausted = |_| OffsetError::Exhausted;
    // A mouth of its own in one of its own faces: it holds itself.
    let Some((corners, planes)) = read(body, f, asks) else {
        return Ok(None);
    };
    budget
        .charge((corners.len() * planes.len()) as u64)
        .map_err(exhausted)?;
    let tol = body.resolution().xsect().mm();
    // Convex as a gap, its planes' normals into it, or as a piece of stock.
    let side = [-1.0, 1.0].into_iter().find(|&s| {
        planes
            .iter()
            .all(|w| corners.iter().all(|&p| s * w.n.dot(p - w.corner) <= tol))
    });
    let Some(side) = side else { return Ok(None) };
    let moved: Vec<(Vec3, Vec3, f64)> = planes
        .iter()
        .map(|w| (w.n * side, w.origin, w.d * side))
        .collect();
    if moved.iter().all(|m| m.2 >= 0.0) {
        return Ok(None);
    }
    let far = reaches(body, asks);
    let left = common(&corners, &moved, far, zone, budget).map_err(exhausted)?;
    Ok(match left {
        Some(Common::Nothing { inner }) => Some(inner),
        Some(Common::Part) | None => None,
    })
}

/// A face of a feature.
struct Wall {
    /// Its outward normal.
    n: Vec3,
    /// The point its own plane is recorded by: the plane that moves, as [`crate::planar`] reads it.
    /// A corner lies on it only to the resolution, and is no measure of what is left between two.
    origin: Vec3,
    /// A corner on it, for how far the feature reaches and whether it is convex.
    corner: Vec3,
    /// How far it goes.
    d: f64,
}

/// The corners of `f` and its faces; `None` where two lie on one plane and go differently far, or
/// something of the body outside `f` comes to a corner beside the mouth there.
fn read(body: &Brep, f: &Feature, asks: &[(FaceId, Length)]) -> Option<(Vec<Vec3>, Vec<Wall>)> {
    let zone = body.resolution().zone().mm();
    let mut planes: Vec<Wall> = Vec::with_capacity(f.faces.len());
    let mut corners: BTreeMap<VertexId, Vec3> = BTreeMap::new();
    for &id in &f.faces {
        let face = body.face(id)?;
        let Surface::Plane(pl) = face.surface() else {
            return None;
        };
        let z = pl.frame().z().as_vec();
        let n = if face.shell(FaceSide::Back).region().is_solid() {
            z
        } else {
            -z
        };
        let mut q = None;
        // A hole in the face belongs to what opens there.
        for u in face
            .loops()
            .filter(|l| outer(*l))
            .flat_map(scx_brep::Loop::uses)
        {
            let v = u.start();
            let p = v.point().to_vec();
            q = q.or(Some(p));
            corners.insert(v.id(), p);
            let mine = |e: &scx_brep::Edge<'_>| e.fins().any(|x| f.faces.contains(&x.face));
            if !v.edges().all(|e| mine(&e)) {
                return None;
            }
        }
        let origin = pl.frame().origin().to_vec();
        let d = asks.iter().find(|a| a.0 == id).map_or(0.0, |a| a.1.mm());
        // Pieces of one plane that go equally far, or all stand, are one wall (row PF10050).
        #[allow(clippy::float_cmp)]
        let apart = |o: &Wall| {
            (o.n - n).max_dimension() <= SAME_DIR
                && n.dot(o.origin - origin).abs() <= zone
                && o.d != d
        };
        if planes.iter().any(apart) {
            return None;
        }
        planes.push(Wall {
            n,
            origin,
            corner: q?,
            d,
        });
    }
    Some((corners.into_values().collect(), planes))
}

/// Farther than anything of `body` can end from any place in it.
fn reaches(body: &Brep, asks: &[(FaceId, Length)]) -> f64 {
    let mut pts = body.vertices().map(|v| v.point().to_vec());
    let first = pts.next().unwrap_or(Vec3::ZERO);
    let wide = pts.map(|p| (p - first).length()).fold(0.0, f64::max);
    // Every place of the body is within `wide` of the first corner, so within twice that of any other.
    4.0 * (wide + crate::used_up::farthest(asks)) + 1.0
}

/// The record of the part of `f` that is left out though something is left of it, thinner than the
/// resolution at every point: `None` where its walls meet or have passed each other.
fn sliver(
    body: &Brep,
    f: &Feature,
    asks: &[(FaceId, Length)],
    inner: f64,
    zone: f64,
) -> Option<Removed> {
    let (corners, planes) = read(body, f, asks)?;
    let moved: Vec<f64> = planes.iter().map(|w| w.d).filter(|&d| d != 0.0).collect();
    let inward = {
        // Of a gap the walls close in where they go out of the stock, of a piece where they go into it.
        let gap = planes
            .iter()
            .all(|w| corners.iter().all(|&p| w.n.dot(p - w.corner) >= -zone));
        moved.iter().all(|&d| (d > 0.0) == gap)
    };
    let far = |o: Vec3| {
        corners
            .iter()
            .map(|&p| (p - o).length())
            .fold(0.0, f64::max)
    };
    let most = far(Vec3::ZERO) + crate::used_up::farthest(asks);
    if 2.0 * inner <= rounding_of_copies(most).mm() {
        return None;
    }
    // Where the feature's mouths stand and its walls only close in, the part lies in the feature.
    // Else it lies near the body. No flat cut of a ball round it is larger than the one through the
    // ball's centre.
    #[allow(clippy::cast_precision_loss)]
    let middle = corners.iter().fold(Vec3::ZERO, |a, &p| a + p) * (1.0 / corners.len() as f64);
    let round: BTreeSet<FaceId> = f
        .faces
        .iter()
        .filter_map(|&id| body.face(id))
        .flat_map(|face| face.uses().flat_map(|u| u.edge().fins().map(|x| x.face)))
        .filter(|id| !f.faces.contains(id))
        .collect();
    let stand = asks
        .iter()
        .all(|a| a.1.mm() == 0.0 || !round.contains(&a.0));
    let r = if stand && inward {
        far(middle)
    } else {
        far(middle) + reaches(body, asks)
    };
    let area = core::f64::consts::PI * r * r * (1.0 + 1e-12);
    // A convex set whose largest ball has the radius `i` is at most `2 sqrt(3) i` thick one way
    // (Steinhagen 1921, in three dimensions), and `i` is under half the zone.
    let bound = area * 1.7321 * zone;
    Some(Removed {
        how: Removal::Collapsed,
        area,
        bound,
        owed: None,
    })
}
