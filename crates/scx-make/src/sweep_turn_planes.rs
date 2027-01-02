// Written for solidcorex. Apache-2.0.
//! The whole-body turn of a body bounded by planes at any angle to the axis: the body united
//! with the solid each front piece of its faces sweeps (the pin's `swept_volume`, its prism
//! route; `solidcore-ops` `swept_volume` and `solidcore::sweep::swept_volume`).
//!
//! Under a turn about the unit axis `k` through `o`, a point `x` moves with the velocity
//! `v(x) = k x (x - o)`. On a plane with outward unit normal `n`,
//! `n . v = (x - o) . (n x k)`: affine in `x`, zero on the plane through the axis square to
//! `m = n x k` (the pin's `plane_turned`, the face's characteristic). Each face is cut there:
//! the piece where `n . v > 0` is a **front** piece, leaving the body as it turns. A face
//! square to the axis (`m = 0`) moves along itself and has no front piece.
//!
//! A point of the swept solid outside the body was last in the body where its orbit left
//! it, across a front piece, so the swept solid is the body united with the solid each front
//! piece sweeps ([`turned_piece`]: the piece, its turned copy and its edges' surfaces of
//! revolution; one to one because the turn crosses the piece's plane one way over it and
//! stops short of a whole turn). The front (wholly front faces whole and cut faces' front
//! pieces, those that share edges joined into one sheet, [`joined`] and [`front_sheet`]) sweeps in
//! patches every orbit meets at most once ([`meets_once`], split up front by [`once_met`]): a patch's walls stand
//! only on its rim, so no two pieces stand on one wall inside it (beyond the pin, which
//! sweeps face by face; there the union met singular contacts between the twin walls, SD50;
//! where two sub-patches meet it still can, PF1560). The pin
//! unites the same pieces (`union_all`); where it first
//! certifies an envelope shell (a convex body turned about a parallel axis, `turn_meets_once`)
//! scx takes the revolved route (`sweep_revolved`) before reaching here, so that branch is
//! not needed on this route.
//!
//! **Decided up front.** Every face must be a plane with straight edges (a face on another
//! surface goes to the other routes and is refused there), no vertex may lie on the axis
//! (the pin's `Refusal::OnAxis`), and the turn must fall short of a whole one by more than the
//! resolution at the body's reach (the pin's `Refusal::WholeTurn`). The sign of `n . v` over a
//! straight-edged face is read exactly at its corners, so a face is wholly front, wholly not,
//! or cut, with no sampling.
//!
//! The pieces' walls are exact: a plane where an edge meets or parallels the axis, a cone or
//! cylinder, and where it is skew to the axis the procedural revolution of the line, a
//! one-sheet hyperboloid, which the Boolean reads by its closed form
//! (`scx_surface::reads_exactly`). Where two pieces' walls meet in a contact the face-face
//! stage does not trace yet, the union refuses by its own name.

use core::f64::consts::TAU;

use scx_base::union_find;
use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, Use, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionOp, Segment};
use scx_surface::{Plane, Surface};

use crate::assembly::Assembly;
use crate::error::MakeError;
use crate::face::{Bound, face as face_on};
use crate::sweep_selected::{settled, turned_patch, turned_piece};
use crate::sweep_solid::{
    Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, face_region,
};

/// Whether this route takes `body`: every face a plane bounded by straight edges.
pub(crate) fn takes(body: &Brep) -> bool {
    body.faces().all(|face| {
        matches!(face.surface(), Surface::Plane(_))
            && face.loops().all(|lp| {
                lp.uses().all(|u| {
                    matches!(
                        u.edge().shape(),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                })
            })
    })
}

/// The solid `body` (every face a plane with straight edges, [`takes`]) fills as it turns by
/// `angle` radians (positive) about the line through `origin` along the unit `k` (the module
/// docs). `misfit` is the face that sent the body here, named by the whole-turn refusal.
pub(crate) fn turn(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    angle: f64,
    misfit: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    settled(cx, |budget, cx| {
        turned(body, origin, k, angle, misfit, cx, budget)
    })
    .map(|(swept, _)| swept)
}

/// [`turn`], its walls' proofs on `budget`.
fn turned(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    angle: f64,
    misfit: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let off_axis = |p: Point3| (p - origin).cross(k).length();
    let mut reach: f64 = 0.0;
    for v in body.vertices() {
        let r = off_axis(v.point());
        if r <= zone {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                vertex: v.id(),
            }));
        }
        reach = reach.max(r);
    }
    if angle * reach <= zone {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::Turn {
            origin: [origin.x, origin.y, origin.z],
            axis: [k.x, k.y, k.z],
            angle,
        }));
    }
    // A whole turn (or one within the resolution of it) has no prism of a front piece that
    // stays one to one; the pin refuses it (`WholeTurn`).
    if (TAU - angle) * reach <= zone {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Turned { face: misfit },
        ));
    }
    let (fronts, loose) = front_parts(body, origin, k, zone)?;
    let mut pieces: Vec<Brep> = Vec::new();
    for (face, n, m) in loose {
        for region in front_pieces(face, n, origin, m, cx)? {
            pieces.push(sheet_piece(face, n, region, origin, k, angle, cx, budget)?);
        }
    }
    // The front, joined along the stretches of edges its faces and pieces share into
    // patches, each split up front into sub-patches every orbit meets at most once: such a
    // sub-patch sweeps one solid with walls only on its boundary, so no two pieces stand on
    // one wall inside it; a face or piece left alone sweeps by itself.
    // The front may fall into parts no edge joins: each is a sheet of its own.
    for fronts in joined(fronts, zone, budget, cx.stop)? {
        if let [alone] = &fronts[..]
            && slips_back(alone, k, zone, budget, cx.stop)?
        {
            continue;
        }
        let sheet = front_sheet(&fronts, zone, cx)?;
        let faces: Vec<(Face<'_>, f64)> = sheet
            .faces
            .iter()
            .map(|&id| {
                sheet
                    .body
                    .face(id)
                    .map(|f| (f, 1.0))
                    .ok_or(SweepSolidError::Defect {
                        why: "the front's sheet lost a face",
                    })
            })
            .collect::<Result<_, _>>()?;
        for patch in patches(&faces) {
            for sub in once_met(&patch, origin, k, zone) {
                if let [(one, s)] = sub[..] {
                    // alone: its walls on the sheet's edges, so a wall it shares with a
                    // neighbouring sub-patch is that one's record
                    pieces.push(turned_piece(one, origin, k, angle, s, cx, budget)?);
                } else {
                    pieces.push(turned_patch(&sub, origin, k, angle, cx, budget)?);
                }
            }
        }
    }
    let count = pieces.len();
    // perf: a body refused here was refused up front before (`Turned`, under a millisecond);
    // now the pieces are built and the union decides, so a pair of walls the face-face stage
    // does not trace yet refuses after the union's work (SD50): twin walls of two
    // sub-patches on one procedural record, and walls tangent along a crossing vertex's
    // orbit (PF1560). brep-bench's bar end still does (35.8G instructions:u for the whole
    // case, 73.5G before the front was joined); the creased bar now builds (231G, refused
    // at 13.2G before). The geometry that decides it is not read up front yet.
    let refs: Vec<&Brep> = pieces.iter().collect();
    let (body, warnings) = if refs.is_empty() {
        (body.clone(), Vec::new())
    } else {
        let done = boolean_all(body, &refs, BooleanOp::Union, cx)?;
        (done.body, done.report.warnings)
    };
    Ok(Swept {
        body,
        route: Route::TurnFaces,
        pieces: count,
        warnings,
    })
}

/// The body's front: its wholly front faces and the cut faces whose front piece is one run
/// of their corners ([`Front`]), and the other cut faces with their outward normal and
/// characteristic normal `m`, whose front pieces sweep alone. Faces square to the axis and
/// wholly back ones are left out.
#[allow(clippy::type_complexity)]
fn front_parts(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    zone: f64,
) -> Result<(Vec<Front<'_>>, Vec<(Face<'_>, Vec3, Vec3)>), SweepSolidError> {
    let mut loose = Vec::new();
    let mut fronts: Vec<Front<'_>> = Vec::new();
    for face in body.faces() {
        let Surface::Plane(plane) = face.surface() else {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Turned { face: face.id() },
            ));
        };
        let solid = |side| face.shell(side).region().is_solid();
        let ns = plane.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => ns,
            (true, false) => -ns,
            _ => {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                    face: face.id(),
                }));
            }
        };
        let m = n.cross(k);
        if m.length() <= crate::sweep_solid::PARALLEL {
            // square to the axis: the turn moves it along itself
            continue;
        }
        // `n . v` at the face's corners: exact over straight edges, `f` being affine.
        let (lo, hi) = corners(face)
            .map(|p| (p - origin).dot(m))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
                (lo.min(f), hi.max(f))
            });
        // `f` scaled to millimetres of a point's travel per radian of the turn's lean
        let margin = zone * m.length();
        if hi <= margin {
            continue;
        }
        // which side of the face's surface is its outward one
        let s = if n.dot(ns) > 0.0 { 1.0 } else { -1.0 };
        if lo >= -margin {
            // wholly front: the face itself, moving to its outward side, swept with the
            // front it is joined to (below)
            fronts.push(Front {
                face,
                s,
                n,
                cut: None,
            });
            continue;
        }
        if let Some(signs) = one_front_run(face, origin, m, margin) {
            // cut once, its front piece one run of its corners: joined to the front (below)
            fronts.push(Front {
                face,
                s,
                n,
                cut: Some(Cut { origin, m, signs }),
            });
            continue;
        }
        loose.push((face, n, m));
    }
    Ok((fronts, loose))
}

/// The face's corners, each vertex of its loops once per use.
fn corners(face: Face<'_>) -> impl Iterator<Item = Point3> + '_ {
    face.loops()
        .flat_map(|lp| lp.uses().map(|u| u.start().point()).collect::<Vec<_>>())
}

/// A face of the body's front: wholly front, or cut by its characteristic into one front
/// piece.
struct Front<'a> {
    face: Face<'a>,
    /// `1` where the face's surface normal is outward, else `-1`.
    s: f64,
    /// The outward unit normal.
    n: Vec3,
    /// How the characteristic cuts the face; `None` for a wholly front face.
    cut: Option<Cut>,
}

/// A face's cut by its characteristic `(x - origin) . m = 0`.
struct Cut {
    origin: Point3,
    m: Vec3,
    /// The side of each corner of its one loop, in the loop's order: `true` in front.
    signs: Vec<bool>,
}

impl Cut {
    /// Where the characteristic crosses the segment from `p` to `q`, which it separates.
    fn crossing(&self, p: Point3, q: Point3) -> Point3 {
        let (fp, fq) = ((p - self.origin).dot(self.m), (q - self.origin).dot(self.m));
        p + (q - p) * (fp / (fp - fq))
    }
}

/// The sides of a cut face's corners when its front piece is one run of them: the face has
/// one loop, no corner within the margin of the characteristic, and round the loop the
/// corners change side exactly twice. Otherwise `None` (the face's front pieces are taken
/// by the planar Boolean and swept alone).
fn one_front_run(face: Face<'_>, origin: Point3, m: Vec3, margin: f64) -> Option<Vec<bool>> {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let mut signs = Vec::with_capacity(lp.len());
    for u in lp.uses() {
        let f = (u.start().point() - origin).dot(m);
        if f.abs() <= margin {
            return None;
        }
        signs.push(f > 0.0);
    }
    let changes = signs
        .iter()
        .zip(signs.iter().cycle().skip(1))
        .filter(|(a, b)| a != b)
        .count();
    (changes == 2).then_some(signs)
}

/// The sheet a cut face's front `region` (in [`face_frame`]) bounds, swept alone.
fn sheet_piece(
    face: Face<'_>,
    n: Vec3,
    region: Region,
    origin: Point3,
    k: Vec3,
    angle: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, SweepSolidError> {
    let frame = face_frame(face, n)?;
    let sheet = face_on(
        &Surface::Plane(Plane::new(frame)),
        &Bound::Region(region),
        cx,
    )?;
    let piece = sheet.body.faces().next().ok_or(SweepSolidError::Defect {
        why: "a front piece's sheet has no face",
    })?;
    turned_piece(piece, origin, k, angle, 1.0, cx, budget)
}

/// The parameter of `x` on the straight edge `e`, from its start (0) to its end (1).
fn edge_at(e: Edge<'_>, x: Point3) -> f64 {
    let (p, q) = (e.start().point(), e.end().point());
    let d = q - p;
    (x - p).dot(d) / d.dot(d)
}

/// A front, by its place in the list, and the stretch of an edge it keeps ([`stretch`]).
type Kept = (usize, [f64; 2]);

/// The stretch of its `at`th use's edge that `front` keeps, as parameters on the edge
/// ([`edge_at`]), or `None` where it keeps nothing of it.
fn stretch(front: &Front<'_>, at: usize, u: Use<'_>) -> Option<[f64; 2]> {
    let Some(cut) = &front.cut else {
        return Some([0.0, 1.0]);
    };
    let side = |i: usize| cut.signs.get(i).copied().unwrap_or(false);
    let (a, b) = (side(at), side((at + 1) % cut.signs.len()));
    if a && b {
        return Some([0.0, 1.0]);
    }
    if !a && !b {
        return None;
    }
    let (p, q) = (u.start().point(), u.end().point());
    let x = edge_at(u.edge(), cut.crossing(p, q));
    let kept = edge_at(u.edge(), if a { p } else { q });
    Some([x.min(kept), x.max(kept)])
}

/// The work of a walk of many short steps: a unit for each [`Walk::BLOCK`] of them, taken before the
/// first of the block, where the stop is asked too.
struct Walk<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The steps still paid for.
    left: usize,
}

impl Walk<'_> {
    /// The steps to a unit: each reads an edge's ends or a few numbers from a map.
    const BLOCK: usize = 16;

    /// Pays for one step, before it is taken.
    fn step(&mut self) -> Result<(), SweepSolidError> {
        if self.left == 0 {
            self.stop.check().map_err(MakeError::from)?;
            self.charge(1)?;
            self.left = Self::BLOCK;
        }
        self.left -= 1;
        Ok(())
    }

    /// Pays for sorting `n` things, before it is done.
    fn sort(&mut self, n: usize) -> Result<(), SweepSolidError> {
        self.stop.check().map_err(MakeError::from)?;
        let compared = n * n.checked_ilog2().unwrap_or(0) as usize;
        self.charge(compared.div_ceil(Self::BLOCK) as u64)
    }

    fn charge(&mut self, units: u64) -> Result<(), SweepSolidError> {
        self.budget
            .charge(units)
            .map_err(|e| MakeError::from(CurveError::Exhausted(e)).into())
    }
}

/// Joins in `parent` the owners of the stretches in `list`, all of one edge `length` long, that share
/// more than the zone.
///
/// In the order they begin, a stretch that shares more than that with any before it shares as much with
/// the one of them that reaches furthest, and so does that other one: one comparison each finds the same
/// groups as all the pairs.
fn join_overlapping(
    mut list: Vec<Kept>,
    length: f64,
    zone: f64,
    parent: &mut [usize],
    walk: &mut Walk<'_>,
) -> Result<(), SweepSolidError> {
    if list.len() > 2 {
        walk.sort(list.len())?;
    }
    list.sort_by(|(_, [a, _]), (_, [b, _])| a.total_cmp(b));
    let mut furthest: Option<(usize, f64)> = None;
    for (i, [a, b]) in list {
        walk.step()?;
        if let Some((j, end)) = furthest
            && (b.min(end) - a) * length > zone
        {
            union_find::join(parent, i, j);
        }
        if furthest.is_none_or(|(_, end)| b > end) {
            furthest = Some((i, b));
        }
    }
    Ok(())
}

/// `fronts` in groups joined along the stretches of edges they share, by more than the zone, each in
/// the order they came: two parts of the front may meet nowhere, or in a corner alone.
// perf: each front's edges once, and each edge's stretches in the order they begin, however many fronts
// lie on it; paid from `budget`, 16 steps a unit.
fn joined<'a>(
    fronts: Vec<Front<'a>>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Front<'a>>>, SweepSolidError> {
    let mut walk = Walk {
        budget,
        stop,
        left: 0,
    };
    let mut on: BTreeMap<EdgeId, (f64, Vec<Kept>)> = BTreeMap::new();
    for (i, front) in fronts.iter().enumerate() {
        for (at, u) in front.face.uses().enumerate() {
            walk.step()?;
            if let Some(kept) = stretch(front, at, u) {
                let e = u.edge();
                let length = || e.start().point().distance(e.end().point());
                let (_, list) = on.entry(e.id()).or_insert_with(|| (length(), Vec::new()));
                list.push((i, kept));
            }
        }
    }
    let mut parent: Vec<usize> = Vec::with_capacity(fronts.len());
    for i in 0..fronts.len() {
        walk.step()?;
        parent.push(i);
    }
    for (length, list) in on.into_values() {
        join_overlapping(list, length, zone, &mut parent, &mut walk)?;
    }
    // a group's root is the first of its fronts
    let mut out: BTreeMap<usize, Vec<Front<'a>>> = BTreeMap::new();
    for (i, front) in fronts.into_iter().enumerate() {
        walk.step()?;
        out.entry(union_find::root(&mut parent, i))
            .or_default()
            .push(front);
    }
    Ok(out.into_values().collect())
}

/// Whether a cut face's front part sweeps nothing that is a zone or more from the solid, and comes back
/// into its face. It is left out then, as a face that leads by less than the zone is ([`front_parts`]):
/// what it sweeps is a lens thinner than the zone, which the union would refuse as a wall.
///
/// **The path.** Let `a = (x - o) . m`, `m = n x k`, and `b = (x - o) . (n - (n . k) k)`. After a turn by
/// `t` the point `x` stands `sin(t) a - (1 - cos(t)) b` outside the face's plane, at most
/// `h = |(a, b)| - b` over all `t`. It is in the plane again at its mirror image `x'` across the
/// characteristic. On the way it is off the chord from `x` to `x'` in one direction, square to the
/// chord and to the axis: a step of `1` out of the plane goes with a step `drift` in it, along the
/// characteristic, which is long where the face is nearly square to the axis. For `b >= 0` the path is
/// at most half a circle, so it is over the chord all the way. A part with `b < 0` anywhere is kept.
///
/// **The way back.** Every point of the part has to come back into the face. The part is taken where it
/// is convex and the foot of each of its corners on the characteristic is on it: then all its chords
/// are in the part and its mirror image. The mirror image has to be on the face: no stretch of the rest
/// of the loop runs into it, and its middle is inside the loop. A point that has come back is in the
/// solid; what it sweeps when it leaves again is swept by the front it leaves across.
///
/// **How far from the solid.** A point of the path is over a point of the chord, at most `h` out. Where
/// the chord is at the share `t` of its way from the foot to `x`, the path is out by no more than
/// `a a / (2 b) (1 - t t)`, and by `drift` times that along the characteristic. There it is over the face
/// still, or past its side by `past`, and no further from the solid than `|(h, past)|`. For each side and
/// each `t` this is convex in `x` (a square over a positive affine function is), so it is greatest at a
/// corner of the part. A part that gets a zone away is kept, and so is one short of that by no more than
/// rounding.
///
/// All of it is read to `slack`, so a corner in the middle of a straight side, or a side that lies on its
/// own mirror image, is not taken for a bend or for a way in. The points deeper than `slack` within all
/// sides are on the face for certain, and each point of the part is within `shrunk` of one whose path
/// stays as near to its own: that is added to the distance.
///
/// Paid as [`joined`] is: a step for each corner, and for each side of the part with each of its corners
/// and with each stretch of the rest of the loop.
// perf: the sides of the part times the corners of the face, for a part that stays within the zone of its
// plane alone; any other ends at its first corner outside.
fn slips_back(
    front: &Front<'_>,
    k: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SweepSolidError> {
    let Some(cut) = &front.cut else {
        return Ok(false);
    };
    let mut walk = Walk {
        budget,
        stop,
        left: 0,
    };
    let (n, m) = (front.n, cut.m);
    let (m2, off) = (m.dot(m), n - k * n.dot(k));
    let within = zone * (1.0 - 1e-9);
    let lead = |p: Point3| (p - cut.origin).dot(m);
    // the most a point gets out of the plane, or `None` where it is a zone or its path is no arc
    // over the chord
    let lift = |p: Point3| {
        let (a, b) = (lead(p), (p - cut.origin).dot(off));
        // `|(a, b)| - b`, without the loss of digits where `a` is small
        let out = a * a / (fmath::hypot(a, b) + b);
        (b >= 0.0 && out < within).then_some(out)
    };
    // the part's corners in the loop's order, each with its lift, and the rest of the loop
    let (mut part, mut rest) = (Vec::new(), Vec::new());
    let next = cut.signs.iter().cycle().skip(1);
    for (u, (&a, &b)) in front.face.uses().zip(cut.signs.iter().zip(next)) {
        walk.step()?;
        let (p, q) = (u.start().point(), u.end().point());
        let x = (a != b).then(|| cut.crossing(p, q));
        for c in a.then_some(p).into_iter().chain(x) {
            let Some(out) = lift(c) else {
                return Ok(false);
            };
            part.push((c, out));
        }
        if !a {
            rest.push((p, x.unwrap_or(q)));
        } else if let Some(x) = x {
            rest.push((x, q));
        }
    }
    let Some(&(first, _)) = part.first() else {
        return Ok(false);
    };
    let after = || part.iter().cycle().skip(1);
    let (mut area, mut middle) = (0.0, Vec3::ZERO);
    for (&(p, _), &(q, _)) in part.iter().zip(after()) {
        walk.step()?;
        area += (p - first).cross(q - first).dot(n);
        middle += p - first;
    }
    let middle = first + middle * (1.0 / part.len() as f64);
    // each side of the part: a point on it and its unit normal in the plane, inward
    let slack = 1e-5 * zone;
    let mut sides: Vec<(Point3, Vec3)> = Vec::with_capacity(part.len());
    let (mut room, mut reach) = (f64::INFINITY, 0.0_f64);
    for (&(p, _), &(q, _)) in part.iter().zip(after()) {
        walk.step()?;
        let Some(v) = n.cross(q - p).normalized() else {
            return Ok(false);
        };
        let v = v.as_vec() * area.signum();
        room = room.min((middle - p).dot(v));
        reach = reach.max((p - middle).length());
        sides.push((p, v));
    }
    if room <= slack {
        return Ok(false);
    }
    // a point of the part, moved to the middle by this share of its way, is `slack` within all sides
    let shrunk = 2.0 * slack / (room + slack) * reach;
    let drift = off * (1.0 / m2) - n;
    let step = drift.length();
    for &(p, out) in &part {
        let a = lead(p);
        let foot = p - m * (a / m2);
        // the path is no further off the chord than `bow (1 - t t)`, `t` from the foot to the corner
        let bow = if a == 0.0 {
            0.0
        } else {
            a * a / (2.0 * (p - cut.origin).dot(off))
        };
        let mut past = 0.0_f64;
        for &(at, v) in &sides {
            walk.step()?;
            let [here, below] = [p, foot].map(|x| (x - at).dot(v) + slack);
            if here < 0.0 || below < 0.0 {
                return Ok(false);
            }
            // how fast the path nears this side as it goes out
            let nears = -drift.dot(v);
            if nears <= 0.0 {
                continue;
            }
            // past the side by `over` square to it at the most, so by more along the characteristic
            let most = bow * nears;
            let t = if most > 0.0 {
                ((below - here) / (2.0 * most)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let over = most * (1.0 - t * t) - below + (below - here) * t;
            if over > 0.0 {
                past = past.max(over * step / nears);
            }
        }
        if fmath::hypot(out, past) + shrunk >= within {
            return Ok(false);
        }
    }
    // The rest of the loop, mirrored, against the part: no stretch of it `slack` within all sides, and the
    // middle inside it, by the stretches a ray from there away from the characteristic crosses.
    let mirrored = |p: Point3| p - m * (2.0 * lead(p) / m2);
    let across = n.cross(m);
    let beside = |p: Point3| (p - middle).dot(across);
    let mut inside = false;
    for (p, q) in rest {
        walk.step()?;
        let (p, q) = (mirrored(p), mirrored(q));
        let (a, b) = (beside(p), beside(q));
        if (a > 0.0) != (b > 0.0) && (p + (q - p) * (a / (a - b)) - middle).dot(m) > 0.0 {
            inside = !inside;
        }
        let (mut from, mut to) = (0.0_f64, 1.0_f64);
        for &(at, v) in &sides {
            walk.step()?;
            let (a, b) = ((p - at).dot(v) - slack, (q - at).dot(v) - slack);
            if a <= 0.0 && b <= 0.0 {
                to = from;
                break;
            }
            if a < 0.0 {
                from = from.max(a / (a - b));
            } else if b < 0.0 {
                to = to.min(a / (a - b));
            }
        }
        if to > from {
            return Ok(false);
        }
    }
    Ok(inside)
}

/// A part of the front ([`joined`]) as one sheet: each of `fronts` (in order) a face of it, a
/// wholly front face whole and a cut face's front piece (its front corners and the two points where the
/// characteristic crosses its edges), with every stretch of an edge two of them share one
/// edge of the sheet. An edge a piece leaves part way is split there in each face that uses
/// it, so the faces meet edge to edge. Every face's normal is outward.
fn front_sheet(
    fronts: &[Front<'_>],
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<crate::Made<Vec<FaceId>>, SweepSolidError> {
    let defect = |why| SweepSolidError::Defect { why };
    // Where the characteristics cross the body's edges, by edge. Two crossings within the
    // zone are one.
    let mut splits: BTreeMap<EdgeId, Vec<Point3>> = BTreeMap::new();
    for front in fronts {
        let Some(cut) = &front.cut else { continue };
        let next = cut.signs.iter().cycle().skip(1);
        for (u, (&a, &b)) in front.face.uses().zip(cut.signs.iter().zip(next)) {
            if a != b {
                let x = cut.crossing(u.start().point(), u.end().point());
                let list = splits.entry(u.edge().id()).or_default();
                if list.iter().all(|y| y.distance(x) > zone) {
                    list.push(x);
                }
            }
        }
    }
    let mut asm = Assembly::one_sheet(cx.doc).map_err(SweepSolidError::Make)?;
    let mut made: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut cuts: BTreeMap<(EdgeId, usize), VertexId> = BTreeMap::new();
    let mut faces = Vec::with_capacity(fronts.len());
    for front in fronts {
        cx.stop.check().map_err(MakeError::from)?;
        let uses: Vec<_> = front.face.uses().collect();
        let side = |i: usize| {
            front
                .cut
                .as_ref()
                .is_none_or(|c| c.signs.get(i % uses.len()).copied().unwrap_or(false))
        };
        // the ring of the sheet's vertices, in the loop's order
        let mut ring: Vec<VertexId> = Vec::new();
        for (i, u) in uses.iter().enumerate() {
            let e = u.edge();
            let list = splits.get(&e.id()).map_or(&[][..], Vec::as_slice);
            let (p, q) = (u.start().point(), u.end().point());
            let (keep_p, keep_q) = (side(i), side(i + 1));
            if !keep_p && !keep_q {
                continue;
            }
            // the use's stretch in front, its ends the corners kept and the crossing
            let x = match (keep_p, keep_q, &front.cut) {
                (true, true, _) => None,
                (_, _, Some(cut)) => Some(cut.crossing(p, q)),
                (_, _, None) => {
                    return Err(defect("a wholly front face crosses its characteristic"));
                }
            };
            let (a, b) = match x {
                Some(x) if keep_p => (p, x),
                Some(x) => (x, q),
                None => (p, q),
            };
            let split = |cuts: &mut BTreeMap<(EdgeId, usize), VertexId>,
                         asm: &mut Assembly<'_>,
                         j: usize| {
                if let Some(&w) = cuts.get(&(e.id(), j)) {
                    return Ok(w);
                }
                let y = *list
                    .get(j)
                    .ok_or_else(|| defect("a split of an edge is gone"))?;
                let w = asm.vertex(y).map_err(SweepSolidError::Make)?;
                cuts.insert((e.id(), j), w);
                Ok::<_, SweepSolidError>(w)
            };
            let crossing_at = |x: Point3| {
                list.iter()
                    .position(|y| y.distance(x) <= zone)
                    .ok_or_else(|| defect("a crossing is not among its edge's splits"))
            };
            if keep_p {
                let v = u.start().id();
                if let Some(&w) = made.get(&v) {
                    ring.push(w);
                } else {
                    let w = asm.vertex(p).map_err(SweepSolidError::Make)?;
                    made.insert(v, w);
                    ring.push(w);
                }
            } else {
                ring.push(split(&mut cuts, &mut asm, crossing_at(a)?)?);
            }
            // the splits strictly inside the stretch, from `a` towards `b`
            let (ta, tb) = (edge_at(e, a), edge_at(e, b));
            let length = a.distance(b);
            let mut inside: Vec<(usize, f64)> = list
                .iter()
                .enumerate()
                .filter(|&(_, &y)| y.distance(a) > zone && y.distance(b) > zone)
                .map(|(j, &y)| (j, (edge_at(e, y) - ta) / (tb - ta)))
                .filter(|&(_, s)| s > 0.0 && s < 1.0 && length > zone)
                .collect();
            inside.sort_by(|l, r| l.1.total_cmp(&r.1));
            for (j, _) in inside {
                ring.push(split(&mut cuts, &mut asm, j)?);
            }
            if !keep_q {
                ring.push(split(&mut cuts, &mut asm, crossing_at(b)?)?);
            }
        }
        if front.s < 0.0 {
            ring.reverse();
        }
        let mut loop_uses = Vec::with_capacity(ring.len());
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            if a == b {
                return Err(defect("a front sheet's face has an edge of no length"));
            }
            loop_uses.push(asm.line(a, b).map_err(SweepSolidError::Make)?);
        }
        let frame = face_frame(front.face, front.n)?;
        faces.push(
            asm.face(Surface::Plane(Plane::new(frame)), &[loop_uses])
                .map_err(SweepSolidError::Make)?,
        );
    }
    Ok(crate::Made {
        body: asm.finish().map_err(SweepSolidError::Make)?,
        faces,
    })
}

/// `patch` split into sub-patches every orbit meets at most once ([`meets_once`]), chosen
/// from the geometry before anything is built: each grows from the first face left, taking
/// in turn every face left that shares an edge with it while the certificate still holds,
/// until none can join. A face no other can join is a sub-patch of its own.
fn once_met<'a>(
    patch: &[(Face<'a>, f64)],
    origin: Point3,
    k: Vec3,
    zone: f64,
) -> Vec<Vec<(Face<'a>, f64)>> {
    if patch.len() > 1 && meets_once(patch, origin, k, zone) {
        return vec![patch.to_vec()];
    }
    let mut out = Vec::new();
    let mut left = patch.to_vec();
    while !left.is_empty() {
        let first = left.remove(0);
        // the edges of the faces in it: a face with one of them shares it
        let mut held: BTreeSet<EdgeId> = first.0.uses().map(|u| u.edge().id()).collect();
        let mut sub = vec![first];
        loop {
            let mut grew = false;
            left.retain(|&(f, s)| {
                if !f.uses().any(|u| held.contains(&u.edge().id())) {
                    return true;
                }
                sub.push((f, s));
                if meets_once(&sub, origin, k, zone) {
                    held.extend(f.uses().map(|u| u.edge().id()));
                    grew = true;
                    return false;
                }
                sub.pop();
                true
            });
            if !grew {
                break;
            }
        }
        out.push(sub);
    }
    out
}

/// A frame in the face's plane whose `z` is the outward normal `n`.
pub(crate) fn face_frame(face: Face<'_>, n: Vec3) -> Result<Frame, SweepSolidError> {
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Defect {
            why: "a front piece's face is not planar",
        });
    };
    let f = plane.frame();
    Frame::new(f.origin(), n, f.x().as_vec()).ok_or(SweepSolidError::Defect {
        why: "a face's frame has parallel axes",
    })
}

/// The pieces of `face` where `(x - origin) . m > 0` (its front, `m = n x k`), as regions in
/// [`face_frame`]: the face's region intersected with that half-plane, closed by a rectangle
/// past the face's extent.
pub(crate) fn front_pieces(
    face: Face<'_>,
    n: Vec3,
    origin: Point3,
    m: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Vec<Region>, SweepSolidError> {
    let res = cx.doc.resolution();
    let frame = face_frame(face, n)?;
    let region = face_region(face, &frame, res)?;
    let o = frame.origin();
    let (ex, ey) = (frame.x().as_vec(), frame.y().as_vec());
    // `f(X, Y) = c0 + a X + b Y` in the frame
    let (c0, a, b) = ((o - origin).dot(m), ex.dot(m), ey.dot(m));
    let g2 = a * a + b * b;
    if g2 <= 0.0 {
        return Err(SweepSolidError::Defect {
            why: "a cut face's plane holds its characteristic's normal",
        });
    }
    let g = g2.sqrt();
    let (gx, gy) = (a / g, b / g);
    // the foot of the frame's origin on the line `f = 0`, and the line's direction
    let p0 = Point2::new(-c0 * a / g2, -c0 * b / g2);
    let (tx, ty) = (-gy, gx);
    // past every corner of the face and the foot
    let mut big: f64 = fmath::hypot(p0.x, p0.y);
    for p in corners(face) {
        let d = p - o;
        big = big.max(fmath::hypot(d.dot(ex), d.dot(ey)));
    }
    let l = 4.0 * big + 1.0;
    let at = |s: f64, h: f64| Point2::new(p0.x + s * tx + h * gx, p0.y + s * ty + h * gy);
    let quad = [at(-l, 0.0), at(-l, 2.0 * l), at(l, 2.0 * l), at(l, 0.0)];
    let segs = quad
        .iter()
        .zip(quad.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let half = Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))?;
    let mut budget = cx.budget();
    let out = scx_planar::boolean(
        &[&region],
        &[&half],
        RegionOp::Intersect,
        res,
        &mut budget,
        cx.stop,
    )
    .map_err(crate::sweep_turn::of_read)?;
    crate::sweep_turn::unpinched(out)
}

/// The faces of `whole` joined into patches by the edges they share, each patch in the order
/// the faces came.
fn patches<'a>(whole: &[(Face<'a>, f64)]) -> Vec<Vec<(Face<'a>, f64)>> {
    let meet = |f: Face<'_>, g: Face<'_>| {
        f.uses().any(|u| {
            let e = u.edge().id();
            g.uses().any(|w| w.edge().id() == e)
        })
    };
    let mut out = Vec::new();
    let mut left = whole.to_vec();
    while let Some((&seed, tail)) = left.split_first() {
        let mut group = vec![seed];
        let mut rest = tail.to_vec();
        loop {
            let (join, keep): (Vec<_>, Vec<_>) = rest
                .into_iter()
                .partition(|&(f, _)| group.iter().any(|&(g, _)| meet(f, g)));
            rest = keep;
            if join.is_empty() {
                break;
            }
            group.extend(join);
        }
        out.push(group);
        left = rest;
    }
    out
}

/// Whether every orbit of the turn about the line through `origin` along the unit `k` meets
/// the patch at most once, the patch being wholly front planar faces with straight edges:
/// then the patch's prism `R(t) p` (`p` in the patch, `t` short of a whole turn) is one to one.
///
/// An orbit is a circle about the axis, named by its height `z` and its radius squared `w`,
/// so it meets the patch twice exactly where the map `p -> (w, z)` (the orbit space) takes
/// two points of the patch to one. On each wholly front face that map is one to one and
/// regular (the turn crosses the face's plane one way, as for a single piece), and across an
/// edge or a vertex the faces share it stays so (the patch is crossed outward at every
/// point, so near any point of it the patch is a graph over the orbits). A regular map of a
/// closed disc into the plane that is one to one on the disc's boundary is one to one on the
/// disc. So the certificate is: the patch is a disc (its faces single loops, its boundary
/// one cycle through each of its vertices once, and Euler's `V - E + F = 1`), and the images
/// of its boundary edges meet only where adjacent edges share their vertex.
///
/// The image of a segment `p + s d` is exact: `z = z0 + s dz`, `w = |r|^2 - z^2` with `r`
/// the segment's offset from `origin`, a quadratic in `s`. Two segments' images meet where
/// the heights agree (one parameter linear in the other) and the radii squared agree (a
/// quadratic). The test keeps a margin of the resolution's zone in space on every side, so
/// a near meeting is not certified and the patch sweeps face by face. The pin certifies its
/// envelope shell by a sufficient test of the same kind (`turn_meets_once`: each orbit meets
/// a convex solid of revolution in one arc); this one is for plane patches, which the pin
/// sweeps face by face.
fn meets_once(patch: &[(Face<'_>, f64)], origin: Point3, k: Vec3, zone: f64) -> bool {
    if patch.iter().any(|(f, _)| f.loops().count() != 1) {
        return false;
    }
    // every use of the patch, and how many uses each edge has in it
    let uses: Vec<_> = patch.iter().flat_map(|(f, _)| f.uses()).collect();
    let mut counts: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in &uses {
        *counts.entry(u.edge().id()).or_default() += 1;
    }
    if counts.values().any(|&n| n > 2) {
        return false;
    }
    let rim: Vec<_> = uses
        .iter()
        .filter(|u| counts.get(&u.edge().id()) == Some(&1))
        .copied()
        .collect();
    // the rim as one cycle through each of its vertices once: one rim use leaves each
    let Some(&first) = rim.first() else {
        return false;
    };
    let mut cycle = vec![first];
    while let Some(last) = cycle.last() {
        let at = last.end().id();
        if at == first.start().id() {
            break;
        }
        let mut next = rim.iter().filter(|u| u.start().id() == at);
        let (Some(&u), None) = (next.next(), next.next()) else {
            return false;
        };
        if cycle.len() >= rim.len() {
            return false;
        }
        cycle.push(u);
    }
    if cycle.len() != rim.len() {
        return false;
    }
    let mut vertices: Vec<_> = uses.iter().map(|u| u.start().id()).collect();
    vertices.sort_unstable();
    vertices.dedup();
    let mut edges: Vec<_> = uses.iter().map(|u| u.edge().id()).collect();
    edges.sort_unstable();
    edges.dedup();
    let euler = vertices.len() as i64 - edges.len() as i64 + patch.len() as i64;
    if euler != 1 {
        return false;
    }
    let n = cycle.len();
    for (i, ui) in cycle.iter().enumerate() {
        for (j, uj) in cycle.iter().enumerate().skip(i + 1) {
            let (p, q) = (ui.start().point(), ui.end().point());
            let (a, b) = (uj.start().point(), uj.end().point());
            let clear = if j == i + 1 {
                // `q` is `a`: the edges meet there
                adjacent_clear(q, p, b, origin, k, zone)
            } else if i == 0 && j == n - 1 {
                adjacent_clear(p, q, a, origin, k, zone)
            } else {
                apart(&Seg::new(p, q, origin, k), &Seg::new(a, b, origin, k), zone)
            };
            if !clear {
                return false;
            }
        }
    }
    true
}

/// A segment's image in the orbit space: `z(s) = z0 + dz s` and `w(s) = c + b s + a s^2`
/// for `s` in `[0, 1]`, and its length.
struct Seg {
    z0: f64,
    dz: f64,
    w: [f64; 3],
    len: f64,
}

impl Seg {
    fn new(p: Point3, q: Point3, origin: Point3, k: Vec3) -> Self {
        let r = p - origin;
        let d = q - p;
        let (z0, dz) = (r.dot(k), d.dot(k));
        // |r + s d|^2 - (z0 + s dz)^2
        let c = r.dot(r) - z0 * z0;
        let b = 2.0 * (r.dot(d) - z0 * dz);
        let a = d.dot(d) - dz * dz;
        Self {
            z0,
            dz,
            w: [c, b, a],
            len: d.length(),
        }
    }

    fn z(&self, s: f64) -> f64 {
        self.z0 + self.dz * s
    }

    fn w(&self, s: f64) -> f64 {
        let [c, b, a] = self.w;
        c + s * (b + s * a)
    }

    /// Its parameter widened by the zone at each end.
    fn widened(&self, zone: f64) -> (f64, f64) {
        let e = zone / self.len.max(zone);
        (-e, 1.0 + e)
    }

    /// The least and most of `w` over `[a, b]` (an end, or the quadratic's vertex).
    fn w_range(&self, a: f64, b: f64) -> (f64, f64) {
        let [_, bb, aa] = self.w;
        let (wa, wb) = (self.w(a), self.w(b));
        let (mut lo, mut hi) = (wa.min(wb), wa.max(wb));
        if aa != 0.0 {
            let x = -bb / (2.0 * aa);
            if x > a && x < b {
                lo = lo.min(self.w(x));
                hi = hi.max(self.w(x));
            }
        }
        (lo, hi)
    }
}

/// The margin on `w` (a radius squared) for a margin of `zone` on the radius, at radii up to
/// that of the segments' farthest end plus their lengths.
fn w_margin(e: &Seg, f: &Seg, zone: f64) -> f64 {
    let far = [e.w(0.0), e.w(1.0), f.w(0.0), f.w(1.0)]
        .into_iter()
        .fold(0.0_f64, f64::max)
        .sqrt()
        + e.len
        + f.len;
    2.0 * far * zone + zone * zone
}

/// The quadratic `q(t) = g.w(alpha + beta t) - h.w(t)` whose zeros are the points of `h` on
/// an orbit through `g`, where `g.z(alpha + beta t) = h.z(t)` (`g` the steeper, `g.dz` not
/// zero): `(alpha, beta, [q0, q1, q2])`.
fn on_orbits(g: &Seg, h: &Seg) -> (f64, f64, [f64; 3]) {
    let alpha = (h.z0 - g.z0) / g.dz;
    let beta = h.dz / g.dz;
    let [gc, gb, ga] = g.w;
    let [hc, hb, ha] = h.w;
    let q2 = ga * beta * beta - ha;
    let q1 = gb * beta + 2.0 * ga * alpha * beta - hb;
    let q0 = gc + gb * alpha + ga * alpha * alpha - hc;
    (alpha, beta, [q0, q1, q2])
}

/// The window of `h`'s parameter, within `(lo, hi)`, where `g`'s parameter `alpha + beta t`
/// stays in `(glo, ghi)`; `None` where it is empty.
fn window(
    alpha: f64,
    beta: f64,
    (glo, ghi): (f64, f64),
    (lo, hi): (f64, f64),
) -> Option<(f64, f64)> {
    let (mut a, mut b) = (lo, hi);
    if beta == 0.0 {
        if alpha < glo || alpha > ghi {
            return None;
        }
    } else {
        let (t1, t2) = ((glo - alpha) / beta, (ghi - alpha) / beta);
        a = a.max(t1.min(t2));
        b = b.min(t1.max(t2));
    }
    (a <= b).then_some((a, b))
}

/// Whether the images of `e` and `f` stay apart by the margin: no points of the two
/// segments (each widened by the zone) on orbits within the zone in height and radius. The
/// heights are matched exactly along the steeper segment (its window widened by the zone in
/// height), and the radii squared compared by the quadratic's least magnitude over the
/// window: its ends, its vertex and its roots, no sampling.
fn apart(e: &Seg, f: &Seg, zone: f64) -> bool {
    let tol = w_margin(e, f, zone);
    let (we, wf) = (e.widened(zone), f.widened(zone));
    if e.dz.abs() <= zone && f.dz.abs() <= zone {
        // both square to the axis within the zone: their height bands and ranges of `w`
        let band = |g: &Seg, (a, b): (f64, f64)| {
            let (z1, z2) = (g.z(a), g.z(b));
            (z1.min(z2) - zone, z1.max(z2) + zone)
        };
        let (ze, zf) = (band(e, we), band(f, wf));
        let (re, rf) = (e.w_range(we.0, we.1), f.w_range(wf.0, wf.1));
        let overlap = ze.0 <= zf.1 && zf.0 <= ze.1 && re.0 - tol <= rf.1 && rf.0 - tol <= re.1;
        return !overlap;
    }
    let (g, h, wg, wh) = if f.dz.abs() > e.dz.abs() {
        (f, e, wf, we)
    } else {
        (e, f, we, wf)
    };
    let (alpha, beta, q) = on_orbits(g, h);
    let slack = zone / g.dz.abs();
    let Some((a, b)) = window(alpha, beta, (wg.0 - slack, wg.1 + slack), wh) else {
        return true;
    };
    let qt = |t: f64| q[0] + t * (q[1] + t * q[2]);
    let mut at = vec![a, b];
    if q[2] != 0.0 {
        at.push(-q[1] / (2.0 * q[2]));
        let disc = q[1] * q[1] - 4.0 * q[2] * q[0];
        if disc >= 0.0 {
            let m = -0.5 * (q[1] + q[1].signum() * disc.sqrt());
            at.push(m / q[2]);
            if m != 0.0 {
                at.push(q[0] / m);
            }
        }
    } else if q[1] != 0.0 {
        at.push(-q[0] / q[1]);
    }
    let at: Vec<f64> = at.into_iter().filter(|&t| t >= a && t <= b).collect();
    let pos = at.iter().any(|&t| qt(t) > tol);
    let neg = at.iter().any(|&t| qt(t) < -tol);
    let near = at.iter().any(|&t| qt(t).abs() <= tol);
    !(near || (pos && neg))
}

/// Whether two rim edges `v -> p` and `v -> q` that share the vertex `v` have images that
/// meet only at `v`'s and leave it apart. Read from `v`, both images start at one point, so
/// the quadratic of [`on_orbits`] has the root `t = 0` exactly; its other root must fall
/// outside the window, the window's far end must stay apart by the margin, and the images
/// must leave `v`'s apart (the linear term past the margin over the edge).
fn adjacent_clear(v: Point3, p: Point3, q: Point3, origin: Point3, k: Vec3, zone: f64) -> bool {
    let (e, f) = (Seg::new(v, p, origin, k), Seg::new(v, q, origin, k));
    let tol = w_margin(&e, &f, zone);
    if e.dz.abs() <= zone && f.dz.abs() <= zone {
        // both square to the axis within the zone, at one height: `w` runs one way along
        // each from `v` (a wholly front face's edge does not pass the axis's foot), and the
        // two must run opposite ways, each past the margin
        let (de, df) = (e.w(1.0) - e.w(0.0), f.w(1.0) - f.w(0.0));
        return de.abs() > tol && df.abs() > tol && de.signum() != df.signum();
    }
    let (g, h) = if f.dz.abs() > e.dz.abs() {
        (&f, &e)
    } else {
        (&e, &f)
    };
    let (alpha, beta, q) = on_orbits(g, h);
    let slack = zone / g.dz.abs();
    let wg = g.widened(zone);
    // Both from `v` on: the edges' widening before `v` is `v`'s own zone, where they meet.
    let Some((_, b)) = window(alpha, beta, (0.0, wg.1 + slack), (0.0, h.widened(zone).1)) else {
        return true;
    };
    // `q(t) = t (q1 + q2 t)`, `q0` being zero from the shared start. Its other root must not
    // fall in the window past the zone of `v` along `h`. Where `v` is on a cut face's
    // characteristic the two images leave it tangent (`q1` zero but for rounding: the map
    // has rank one in the face's plane there, its fold) and part at second order, so the
    // other root lies at `v` itself.
    let near = zone / h.len.max(zone);
    if q[2] != 0.0 {
        let other = -q[1] / q[2];
        if other > near && other <= b {
            return false;
        }
    } else if q[1].abs() <= tol {
        return false;
    }
    let end = b * (q[1] + b * q[2]);
    b <= 0.0 || end.abs() > tol
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::error::ErrorKind;

    /// The brep-bench creased bar (a convex polyhedron: a drafted bar's sections at heights
    /// -4, 0 and 4 along `n` rectangles), leaning 20 degrees, 10 out from `z`.
    fn creased_bar(doc: Document) -> Brep {
        let t = fmath::tan(2f64.to_radians());
        let (c20, s20) = (
            fmath::cos(20f64.to_radians()),
            fmath::sin(20f64.to_radians()),
        );
        let (v, n) = (Vec3::new(0.0, c20, -s20), Vec3::new(0.0, s20, c20));
        let mut corners = Vec::new();
        for h in [-4.0_f64, 0.0, 4.0] {
            let d = h.abs() * t;
            let (a0, a1, b) = (10.0 + d, 13.0 - d, 2.0 - d);
            for (a, bb) in [(a0, -b), (a1, -b), (a1, b), (a0, b)] {
                corners.push(Point3::new(a, 0.0, 0.0) + v * bb + n * h);
            }
        }
        let mut rings = vec![vec![8, 9, 10, 11], vec![0, 3, 2, 1]];
        for k in 0..2 {
            for j in 0..4 {
                let j1 = (j + 1) % 4;
                rings.push(vec![
                    4 * k + j,
                    4 * k + j1,
                    4 * (k + 1) + j1,
                    4 * (k + 1) + j,
                ]);
            }
        }
        crate::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A small leading part is left out where its mirror image across the characteristic lies on the
    /// face ([`slips_back`]). The cube of #3500: the face x = 14 leads at its corner (14, 0.29, 2)
    /// alone, and that corner comes back at (14, 0.3096, 1.9971). A notch from y = 0.305 on, 0.1 deep,
    /// takes that place from the face, so the part stays in the front; the same notch from y = 0.5 on
    /// does not reach it.
    #[test]
    fn a_small_leading_part_whose_way_back_misses_the_face_is_kept() {
        let doc = Document::default();
        let zone = doc.resolution().zone().mm();
        let (o, k) = (
            Point3::ORIGIN,
            Vec3::new(-0.05, 0.15, 1.0).normalized().unwrap().as_vec(),
        );
        for (notch, left_out) in [(None, true), (Some(0.305), false), (Some(0.5), true)] {
            let mut outline = vec![[0.29, -1.0], [3.29, -1.0], [3.29, 2.0]];
            if let Some(y) = notch {
                outline.extend([[1.0, 2.0], [1.0, 1.9], [y, 1.9], [y, 2.0]]);
            }
            outline.push([0.29, 2.0]);
            let n = outline.len();
            let corners: Vec<Point3> = [11.0, 14.0]
                .iter()
                .flat_map(|&x| outline.iter().map(move |&[y, z]| Point3::new(x, y, z)))
                .collect();
            let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
            rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
            let body = crate::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let (fronts, _) = front_parts(&body, o, k, zone).unwrap();
            let on: Vec<_> = fronts.iter().filter(|f| f.n.x > 0.5).collect();
            assert_eq!(on.len(), 1, "{notch:?}");
            assert!(on[0].cut.is_some(), "{notch:?}");
            let asked = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let out = slips_back(on[0], k, zone, &mut budget, stop);
                (budget.used(), out)
            };
            let (work, out) = asked(u64::MAX, &Stop::new());
            assert_eq!(out.unwrap(), left_out, "{notch:?}");
            // a unit too few ends it as exhausted, and a stop as stopped
            let short = asked(work - 1, &Stop::new()).1.unwrap_err();
            assert_eq!(short.kind(), ErrorKind::Exhausted, "{notch:?}");
            let set = Stop::new();
            set.set();
            let stopped = asked(u64::MAX, &set).1.unwrap_err();
            assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{notch:?}");
        }
    }

    /// The prism of `outline` between the planes `down` below `at` and `at`, whose `z` is its outward
    /// normal there.
    fn prism(outline: &[[f64; 2]], at: &Frame, down: f64) -> Brep {
        let n = outline.len();
        let corners: Vec<Point3> = [-down, 0.0]
            .iter()
            .flat_map(|&h| {
                (outline.iter()).map(move |&[x, y]| {
                    at.origin() + at.x().as_vec() * x + at.y().as_vec() * y + at.z().as_vec() * h
                })
            })
            .collect();
        let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
        rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
        let doc = Document::default();
        crate::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// Whether the leading part of the top of [`prism`] is left out about `k` through the origin.
    fn top_slips(outline: &[[f64; 2]], at: &Frame, k: Vec3) -> bool {
        let zone = Document::default().resolution().zone().mm();
        let body = prism(outline, at, 1.0);
        let (fronts, _) = front_parts(&body, Point3::ORIGIN, k, zone).unwrap();
        let top: Vec<_> = (fronts.iter())
            .filter(|f| f.n.dot(at.z().as_vec()) > 0.999)
            .collect();
        assert_eq!(top.len(), 1);
        assert!(top[0].cut.is_some());
        slips_back(top[0], k, zone, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The side 4 from the axis and along it, `x` against the axis and `y` the way it turns: a point
    /// `h` before the foot of the axis gets `hypot(4, h) - 4` out.
    fn beside_the_axis() -> (Frame, Vec3) {
        let k = Vec3::new(0.48, 0.6, 0.64);
        let n = Vec3::new(0.8, 0.0, -0.6);
        (Frame::new(Point3::ORIGIN + n * 4.0, n, -k).unwrap(), k)
    }

    /// A part that gets out by exactly the resolution stays in the front, one a thousandth short of
    /// it is left out, wherever the loop begins.
    #[test]
    fn a_leading_part_exactly_the_resolution_out_is_kept() {
        let (at, k) = beside_the_axis();
        let zone = Document::default().resolution().zone().mm();
        for (part, left_out) in [(1.001, false), (1.0, false), (0.999, true), (0.5, true)] {
            let out = part * zone;
            let h = (out * (out + 8.0)).sqrt();
            let mut outline = vec![[0.0, -h], [1.0, 1.0], [-1.0, 1.0]];
            for _ in 0..3 {
                assert_eq!(top_slips(&outline, &at, k), left_out, "{part}");
                outline.rotate_left(1);
            }
        }
    }

    /// A corner in the middle of a straight side of the part, and sides square to the characteristic,
    /// which lie on their own mirror images, change nothing. A side that leans in over the mirrored
    /// part does.
    #[test]
    fn a_leading_part_is_judged_by_its_shape_and_not_by_its_corners() {
        let (at, k) = beside_the_axis();
        let h = 0.004;
        let strip = |lean: f64| vec![[-1.0, -h], [1.0, -h], [1.0 - lean, 1.0], [-1.0, 1.0]];
        assert!(top_slips(&strip(0.0), &at, k));
        assert!(top_slips(&strip(-0.1), &at, k));
        assert!(!top_slips(&strip(0.1), &at, k));
        let split = |n: usize| {
            let mut outline = Vec::new();
            for (p, q) in [
                ([0.0, -h], [1.0, 1.0]),
                ([1.0, 1.0], [-1.0, 1.0]),
                ([-1.0, 1.0], [0.0, -h]),
            ] {
                outline.extend((0..n).map(|i| {
                    // closer together towards the small part
                    let t = i as f64 / n as f64;
                    let back = 1.0 - t;
                    let t = if p[0] == 0.0 {
                        t * t * t
                    } else {
                        1.0 - back * back * back
                    };
                    [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]
                }));
            }
            outline
        };
        for n in [1, 2, 5, 12] {
            assert!(top_slips(&split(n), &at, k), "{n}");
        }
    }

    /// On a roof that rises 1 in 10 about the upright axis a point goes ten times as far along the
    /// characteristic as out of the plane. The corner 20 from the axis and `h` before it goes past the
    /// roof's side by about `h h / 40`: more than the resolution at `h = 0.04`, though it is less than that
    /// out of the plane, so the part is kept. The corner 10 from the axis goes twice as far, over the roof all the way.
    #[test]
    fn a_leading_part_that_goes_past_the_side_of_its_face_is_kept() {
        let up = Vec3::new(1.0, 0.0, 10.0).normalized().unwrap().as_vec();
        let x = Vec3::new(10.0, 0.0, -1.0).normalized().unwrap().as_vec();
        let run = 101f64.sqrt() / 10.0;
        let from = Point3::new(0.0, 0.0, 2.0);
        // the roof as it is, and its reflection across `y = 0` with the turn the other way
        for (side, k) in [(1.0, Vec3::Z), (-1.0, -Vec3::Z)] {
            let at = Frame::new(from, up, x).unwrap();
            let slips = |h: f64| {
                let mut outline = vec![
                    [10.0 * run, -h * side],
                    [20.0 * run, -h * side],
                    [20.0 * run, side],
                    [10.0 * run, side],
                ];
                if side < 0.0 {
                    outline.reverse();
                }
                top_slips(&outline, &at, k)
            };
            for (h, left_out) in [
                (0.015, true),
                (0.0195, true),
                (0.0201, false),
                (0.04, false),
            ] {
                assert_eq!(slips(h), left_out, "{side} {h}");
            }
            // out of the plane by more than the resolution
            assert!(!slips(0.05), "{side}");
        }
        // a pointed part goes 0.00003 sideways, but only where the roof is already wide enough under it
        let at = Frame::new(from, up, x).unwrap();
        let pointed = |h: f64, wide: f64| {
            let (tip, wide) = (15.0 * run, wide * run);
            let outline = [[tip, -h], [tip + wide, 1.0], [tip - wide, 1.0]];
            top_slips(&outline, &at, Vec3::Z)
        };
        assert!(pointed(0.03, 5.0));
        assert!(!pointed(0.03, 0.0005));
        // where the side leans in, the foot of the corner on the characteristic is past the part
        let at = Frame::new(from, up, x).unwrap();
        let lean = |by: f64| {
            let end = 20.0 * run;
            let (from, h) = (10.0 * run, 0.015);
            let outline = [[from, -h], [end, -h], [end + by, 1.0], [from, 1.0]];
            top_slips(&outline, &at, Vec3::Z)
        };
        assert!(lean(0.001));
        assert!(!lean(-0.001));
    }

    /// Where the axis goes through the face beside the part, a point of the characteristic past it
    /// goes out at once and stays out for most of the turn: the part is kept, though its one corner off
    /// the characteristic gets out by less than the resolution.
    #[test]
    fn a_leading_part_the_axis_goes_through_is_kept() {
        let k = Vec3::Z;
        let at = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.6, 0.0, 0.8),
            Vec3::new(0.8, 0.0, -0.6),
        )
        .unwrap();
        // the characteristic is y = 0, which the part meets at x = 5 and at `far`
        for (far, left_out) in [(-5.0, false), (-0.1, false), (0.1, true)] {
            let end = 4.0 + 2.0 * (far - 4.0);
            let outline = [
                [4.0, -0.001],
                [6.0, 0.001],
                [6.0, 5.0],
                [end, 5.0],
                [end, 0.001],
            ];
            assert_eq!(top_slips(&outline, &at, k), left_out, "{far}");
        }
    }

    /// The refusing branch of [`meets_once`]: the creased bar's whole front about `z` (its
    /// wholly front faces and its cut faces' front pieces, joined into one sheet) is met
    /// twice by orbits just past its outer face, so it is not certified whole; [`once_met`]
    /// splits it into sub-patches that each pass, and every face lands in exactly one.
    #[test]
    fn a_front_some_orbit_meets_twice_is_split_into_certified_patches() {
        let doc = Document::default();
        let bar = creased_bar(doc);
        let (o, k) = (Point3::ORIGIN, Vec3::Z);
        let zone = doc.resolution().zone().mm();
        let (fronts, loose) = front_parts(&bar, o, k, zone).unwrap();
        assert!(loose.is_empty());
        assert_eq!(fronts.iter().filter(|f| f.cut.is_some()).count(), 4);
        let mut pcx = PlainCx::new();
        let sheet = front_sheet(&fronts, zone, &mut pcx.cx(&doc)).unwrap();
        let faces: Vec<(Face<'_>, f64)> = sheet
            .faces
            .iter()
            .map(|&id| (sheet.body.face(id).unwrap(), 1.0))
            .collect();
        let patches = patches(&faces);
        assert_eq!(patches.len(), 1, "the front is one connected sheet");
        let whole = &patches[0];
        assert!(!meets_once(whole, o, k, zone));
        let subs = once_met(whole, o, k, zone);
        assert!(subs.len() > 1);
        for sub in subs.iter().filter(|s| s.len() > 1) {
            assert!(meets_once(sub, o, k, zone));
        }
        let mut ids: Vec<_> = subs.iter().flatten().map(|(f, _)| f.id()).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), faces.len());
    }

    /// `face` as a front of its own, all of it leading.
    fn whole(face: Face<'_>) -> Front<'_> {
        Front {
            face,
            s: 1.0,
            n: Vec3::Z,
            cut: None,
        }
    }

    /// The sides of a prism, its two ends left out.
    fn walls(body: &Brep) -> Vec<Front<'_>> {
        body.faces().skip(2).map(whole).collect()
    }

    /// The work [`joined`] takes from `limit` units for `fronts`, and the sizes of the groups.
    fn grouped(
        fronts: Vec<Front<'_>>,
        limit: u64,
        stop: &Stop,
    ) -> (u64, Result<Vec<usize>, SweepSolidError>) {
        let mut budget = Budget::new(limit);
        let out = joined(fronts, 1e-5, &mut budget, stop);
        let sizes = out.map(|groups| groups.iter().map(Vec::len).collect());
        (budget.used(), sizes)
    }

    /// The joining of a large front pays for its steps: all sides of a prism of many, and one side many
    /// times over, so that all lie on the same four edges. Ten times the sides take about ten times the
    /// work; a unit too few ends it as exhausted, and a stop as stopped.
    #[test]
    fn joining_a_large_front_is_paid_and_stops() {
        let doc = Document::default();
        let sides = |n: usize| {
            let at = |i: usize, z: f64| {
                let t = TAU * i as f64 / n as f64;
                Point3::new(500.0 * fmath::cos(t), 500.0 * fmath::sin(t), z)
            };
            let corners: Vec<_> = [0.0, 1.0]
                .iter()
                .flat_map(|&z| (0..n).map(move |i| at(i, z)))
                .collect();
            let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
            rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
            crate::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let (small, large) = (sides(200), sides(2000));
        let one = |n: usize| -> Vec<Front<'_>> {
            let face = small.faces().nth(2).unwrap();
            (0..n).map(|_| whole(face)).collect()
        };
        let free = Stop::new();
        let set = Stop::new();
        set.set();
        for (same, count) in [(false, 2000), (true, 20_000)] {
            let few = if same { one(2000) } else { walls(&small) };
            let many = || if same { one(count) } else { walls(&large) };
            let (base, _) = grouped(few, u64::MAX, &free);
            let (work, sizes) = grouped(many(), u64::MAX, &free);
            assert_eq!(sizes.unwrap(), [count]);
            assert!(
                work >= count as u64 / 4 && work <= 14 * base,
                "{base} {work}"
            );
            assert!(grouped(many(), work, &free).1.is_ok());
            for short in [0, 1, work / 2, work - 1] {
                let (used, out) = grouped(many(), short, &free);
                assert_eq!(out.unwrap_err().kind(), ErrorKind::Exhausted, "{short}");
                assert!(used > short && used <= work, "{short}: {used}");
            }
            let (used, out) = grouped(many(), u64::MAX, &set);
            assert_eq!(out.unwrap_err().kind(), ErrorKind::Cancelled);
            assert_eq!(used, 0);
        }
    }

    /// A box 2.2e-5 by 2.2e-5 by 4.3e-5 on a leaning axis. On its upright at x = y = 0 the sides +X and +Y
    /// keep stretches that share 1e-5, the zone and no more: [`front_sheet`] takes the two crossings for
    /// one, so the sides aren't joined there. As parts of the edge the overlap is rounded to more than
    /// the zone's.
    #[test]
    fn fronts_that_share_the_zone_and_no_more_are_two_sheets() {
        let doc = Document::default();
        let zone = doc.resolution().zone().mm();
        let (w, h) = (0.000_022, 0.000_043);
        let corners: Vec<Point3> = [0.0, h]
            .into_iter()
            .flat_map(|z| {
                [[-w, -w], [0.0, -w], [0.0, 0.0], [-w, 0.0]].map(|[x, y]| Point3::new(x, y, z))
            })
            .collect();
        let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
        rings.extend([(1, 2), (2, 3), (0, 1), (3, 0)].map(|(i, j)| vec![i, j, j + 4, i + 4]));
        let body = crate::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let origin = Point3::new(8.568_75e-5, 4.568_75e-5, 0.0);
        let k = Vec3::new(4.0, 4.0, -1.0).normalized().unwrap().as_vec();
        let (fronts, loose) = front_parts(&body, origin, k, zone).unwrap();
        assert!(loose.is_empty());
        let groups = joined(fronts, zone, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ways: Vec<Vec<[f64; 3]>> = groups
            .iter()
            .map(|g| g.iter().map(|f| f.n.to_array().map(f64::round)).collect())
            .collect();
        let [x, y, z] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let back = |v: [f64; 3]| v.map(|c| 0.0 - c);
        assert_eq!(ways, [vec![z, x, back(y)], vec![y, back(x)]]);
        for group in &groups {
            front_sheet(group, zone, &mut PlainCx::new().cx(&doc)).unwrap();
        }
    }

    /// Stretches of one edge, some apart, some touching in a point, some inside others, are joined as
    /// comparing each two of them joins them.
    #[test]
    fn stretches_of_one_edge_join_as_all_pairs_do() {
        let mut state = 7_u64;
        let mut next = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % n
        };
        let mut split = 0;
        for _ in 0..500 {
            // on a grid of sixteenths, so that many end where others begin
            let list: Vec<Kept> = (0..next(9) as usize)
                .map(|i| {
                    let a = next(16);
                    let b = a + 1 + next(16 - a).min(4);
                    (i, [a as f64 / 16.0, b as f64 / 16.0])
                })
                .collect();
            // the zone nothing, one part of the grid, and one or two of an edge of a few zones
            for (length, zone) in [
                (1.0, 0.0),
                (3.0, 3.0 / 16.0),
                (1.6e-4, 1.0e-5),
                (4.3e-5, 5.375e-6),
            ] {
                let mut want: Vec<usize> = (0..list.len()).collect();
                for (i, [a, b]) in &list {
                    for (j, [c, d]) in &list {
                        if (b.min(*d) - a.max(*c)) * length > zone {
                            union_find::join(&mut want, *i, *j);
                        }
                    }
                }
                let mut got: Vec<usize> = (0..list.len()).collect();
                let mut walk = Walk {
                    budget: &mut Budget::unlimited(),
                    stop: &Stop::new(),
                    left: 0,
                };
                join_overlapping(list.clone(), length, zone, &mut got, &mut walk).unwrap();
                let roots = |mut p: Vec<usize>| -> Vec<usize> {
                    (0..p.len()).map(|i| union_find::root(&mut p, i)).collect()
                };
                let (want, got) = (roots(want), roots(got));
                split += usize::from(want.iter().any(|&r| r > 0));
                assert_eq!(got, want, "{list:?} {length} {zone}");
            }
        }
        assert!(split > 100);
    }
}
