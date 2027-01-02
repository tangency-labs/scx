// Written for solidcorex. Apache-2.0.
//! A picked edge on a part a step cut first: every piece the cut left of it (issue 4101).
//!
//! A route that blends beside a wall takes the wall off, blends the picks on what is left and gives the
//! wall back. The solid that takes the wall off is a box, and a side of it may cross a pick: a bore's rim
//! beside the wall, wider across than the box reaches. The Boolean divides the floor along that side and
//! the rim where they meet, then makes the floor one face again. The rim's pieces it leaves apart where
//! one of their faces does not take the joined curve, as on a body held as nets. The pick was found again
//! by its middle alone, so only the piece there was blended, and the others stayed sharp with nothing
//! said.
//!
//! [`joined`] joins the pieces at the vertices the cut put on a pick, so the pick is the one edge it was,
//! and [`one_again`] carries the histories on through that, on the same budget. [`all_pieces`] takes every
//! piece that is left all the same, and says where one, the piece the pick was found by too, is no longer
//! between the pick's own faces, so that no blend of it there is the one asked for.
//!
//! Only for a step that takes a solid off beside the picks. Where an opening is filled
//! ([`crate::past_opening`]) the history of a pick names the edge's other pieces too, which nobody picked.

use std::collections::BTreeSet;

use scx_bodyq::closest_to_point;
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Edge, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_surface::{RecognizeKinds, Surface};

use crate::carry_on::{stopped, stops};
use crate::insert::{InsertError, MadeFace};
use crate::past_opening::edge_middle;
use crate::round_into_wall::followed_by;

/// `n` units paid, the stop looked at first.
fn pay(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), InsertError> {
    #[cfg(test)]
    tests::paid(stop);
    crate::opposite::pay(budget, stop, n)
}

/// `now`, made of `body` by `changes`, with the pieces of each of `picks` joined ([`joined`]), the whole
/// change from `body` to it, and the faces `made` as they are in it. All as given where nothing joins.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: [`joined`]; where it joins, both histories composed and a read of the faces' one
pub(crate) fn one_again(
    body: &Brep,
    (now, changes, made): (Brep, Changes, Vec<MadeFace>),
    picks: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes, Vec<MadeFace>), InsertError> {
    let Some((one, joins)) = joined(body, &now, &changes, picks, budget, cx)? else {
        return Ok((now, changes, made));
    };
    let made = followed_by(&made, &joins, &one, |n| pay(budget, cx.stop, n))?;
    let changes = changes.then_by(joins, &one, |o| o, |n| pay(budget, cx.stop, n))?;
    Ok((one, changes, made))
}

/// `now`, made of `body` by `changes`, with the pieces of each of `picks` joined at the vertices the
/// change put on it, and what that changed; `None` where no pick is in pieces, or none are joined. A
/// pick's own ends stay, a closed one's seam too.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a read of the edges' history; where a pick is in pieces, one of the vertices' too, and the joins
fn joined(
    body: &Brep,
    now: &Brep,
    changes: &Changes,
    picks: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let edges = changes.edges.kept_index(|n| pay(budget, cx.stop, n))?;
    let mut parted = Vec::new();
    for &e in picks {
        let mut ends = BTreeSet::new();
        let mut pieces = 0_usize;
        for x in edges.of(e) {
            pay(budget, cx.stop, 1)?;
            if let Some(x) = now.edge(x) {
                pieces += 1;
                ends.extend(x.ends());
            }
        }
        if pieces > 1 {
            parted.push((e, ends));
        }
    }
    if parted.is_empty() {
        return Ok(None);
    }
    let vertices = changes.vertices.kept_index(|n| pay(budget, cx.stop, n))?;
    let (mut at, mut own) = (BTreeSet::new(), BTreeSet::new());
    for (e, ends) in parted {
        for v in body.edge(e).into_iter().flat_map(Edge::ends) {
            for v in vertices.of(v) {
                pay(budget, cx.stop, 1)?;
                own.insert(v);
            }
        }
        at.extend(ends);
    }
    at.retain(|v| !own.contains(v));
    if at.is_empty() {
        return Ok(None);
    }
    // (the draft and its finish go over the whole part, the empty slots of its tables too)
    let whole = now.face_slots()
        + 2 * now.edge_slots()
        + now.vertex_slots()
        + now.shell_slots()
        + now.region_slots();
    pay(budget, cx.stop, whole)?;
    let mut draft = now.edit();
    let made = draft.join_edges_among_anew(&at, cx.doc, |n| pay(budget, cx.stop, n))?;
    if made.edges.is_empty() {
        return Ok(None);
    }
    pay(budget, cx.stop, whole)?;
    // (a part that does not finish so is blended in its pieces)
    Ok(draft.finish(cx.doc).ok())
}

/// Whether the piece `x` of `now` lies along the edge `e` of `body` for some way, both on one curve: its
/// middle is on `e`, or an end of `e` is on `x` between its ends. A cut can join a pick to an edge it runs
/// on into and part the two again elsewhere, and a piece past the pick's end is none of the pick's. `None`
/// where that is not read.
///
/// # Errors
///
/// A spent budget or a stop.
fn along(
    (body, e): (&Brep, EdgeId),
    (now, x): (&Brep, EdgeId),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let (Some(pick), Some(piece)) = (body.edge(e), now.edge(x)) else {
        return Ok(None);
    };
    let Some(middle) = edge_middle(now, x) else {
        return Ok(None);
    };
    let mut on = |b: &Brep, e: EdgeId, p: Point3| {
        pay(budget, cx.stop, 1)?;
        match closest_to_point(b, &[], &[e], p, budget, cx.stop) {
            Ok(near) => Ok(near.map(|n| n.distance.mm() <= tol)),
            Err(why) if stops(why.kind()) => Err(stopped(why.kind(), cx)),
            Err(_) => Ok(None),
        }
    };
    match on(body, e, middle)? {
        Some(false) => {}
        read => return Ok(read),
    }
    for p in [pick.start().point(), pick.end().point()] {
        let at_an_end = [piece.start(), piece.end()]
            .iter()
            .any(|q| q.point().distance(p) <= tol);
        if at_an_end {
            continue;
        }
        match on(now, x, p)? {
            Some(false) => {}
            read => return Ok(read),
        }
    }
    Ok(Some(false))
}

/// Whether the edge `x` of `now` still lies between the two faces of the pick: of each of `sides`, a face
/// of `body` with what the change kept of it, it has one kept beside it, or one in the same plane
/// ([`one_plane`]). A step that takes the floor beside a pick off down to its own plane leaves the floor of
/// its box there. A face on another surface is not the pick's, a curved one on the old face's own too.
///
/// `over`: the box of `body`, read where the first side asks for it.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a look at the faces beside `x`; where none is a side's, both read as planes, and once a call the
// boxes of `body`
fn between(
    body: &Brep,
    (now, x): (&Brep, EdgeId),
    sides: &[(FaceId, BTreeSet<FaceId>)],
    over: &mut Option<Extent3d>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut beside = BTreeSet::new();
    for f in now.edge(x).into_iter().flat_map(Edge::fins) {
        pay(budget, cx.stop, 1)?;
        beside.insert(f.face);
    }
    for (side, kept) in sides {
        pay(budget, cx.stop, 1 + beside.len())?;
        if beside.iter().any(|f| kept.contains(f)) {
            continue;
        }
        let Some(was) = flat(body, *side, budget, cx)? else {
            return Ok(false);
        };
        if over.is_none() {
            body.read_boxes_by(|n| pay(budget, cx.stop, n))?;
            *over = body.bounding_box();
        }
        let Some(reach) = *over else {
            return Ok(false);
        };
        let mut in_it = false;
        for &f in &beside {
            if let Some(is) = flat(now, f, budget, cx)? {
                in_it |= one_plane(&was, &is, &reach, body.resolution().zone());
            }
        }
        if !in_it {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A plane a face lies in, and a proved bound of the face's distance from it.
struct Flat {
    plane: Frame,
    off: Length,
}

/// The plane of the face `f` of `body`, a net read as the one it stands for whatever the setting, which
/// only compares them; `None` for a face not proved flat all over.
///
/// # Errors
///
/// A spent budget or a stop.
fn flat(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Flat>, InsertError> {
    pay(budget, cx.stop, 1)?;
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    if let Surface::Plane(p) = face.surface() {
        let (plane, off) = (*p.frame(), Length::ZERO);
        return Ok(Some(Flat { plane, off }));
    }
    let Some(acc) = Accuracy::new(body.resolution().approx()) else {
        return Ok(None);
    };
    let uv = face.uv_box_by(|n| pay(budget, cx.stop, usize::try_from(n).unwrap_or(usize::MAX)))?;
    if uv.is_none() || uv != face.uv_cover() {
        return Ok(None);
    }
    let Ok(read) = scx_bodyq::face_surface(body, f) else {
        return Ok(None);
    };
    match read.recognized_kinds(acc, RecognizeKinds::Plane, budget, cx.stop) {
        Ok(Some(r)) => Ok(match r.surface {
            Surface::Plane(p) => Some(Flat {
                plane: *p.frame(),
                off: r.deviation,
            }),
            _ => None,
        }),
        Err(why) if stops(why.kind()) => Err(stopped(why.kind(), cx)),
        Ok(None) | Err(_) => Ok(None),
    }
}

/// Whether a face in `a` and one in `b` lie within `tol` of each other wherever `over` reaches: the
/// planes' distance there and both faces' own from their planes, all in the one allowance. The difference
/// of a point's signed distances from two planes that look the same way is affine, so that it is largest
/// at a corner of the box, and where either plane's frame starts makes no difference.
fn one_plane(a: &Flat, b: &Flat, over: &Extent3d, tol: Length) -> bool {
    let from = |p: Point3, f: &Frame| {
        let (o, n) = (f.origin(), *f.z());
        let parts = [(p.x, o.x, n.x), (p.y, o.y, n.y), (p.z, o.z, n.z)];
        let (mut along, mut long) = (Ivl::from(0.0), Ivl::from(0.0));
        for (at, start, axis) in parts {
            along = along + Ivl::difference(at, start) * Ivl::from(axis);
            long = long + Ivl::from(axis).square();
        }
        along / long.sqrt()
    };
    let same_way = a.plane.z().dot(*b.plane.z()) > 0.0;
    let own = Ivl::from(a.off.mm()) + Ivl::from(b.off.mm());
    over.corners().iter().all(|&p| {
        let (d, e) = (from(p, &a.plane), from(p, &b.plane));
        let apart = if same_way { d - e } else { d + e };
        (Ivl::from(apart.mag()) + own).hi <= tol.mm()
    })
}

/// `found`, the edges of `now` found again for each of `picks`, with every other piece `changes` kept of
/// that pick, in the order of their ids; one that lies past the pick's ends ([`along`]) is not of it.
/// `false` where a piece, one already in `found` too, is no longer between the pick's two faces: the blend
/// of the pick is then not all to be had on `now`. Also where a piece is not read.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a read of the edges' history and of the faces', and where a pick is in pieces up to three
// inversions for each of the others
pub(crate) fn all_pieces(
    body: &Brep,
    now: &Brep,
    changes: &Changes,
    picks: &[EdgeId],
    found: &mut [Vec<EdgeId>],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let edges = changes.edges.kept_index(|n| pay(budget, cx.stop, n))?;
    let faces = changes.faces.kept_index(|n| pay(budget, cx.stop, n))?;
    let tol = cx.doc.resolution().approx().mm();
    let mut over = None;
    for (&e, found) in picks.iter().zip(found) {
        let mut others = BTreeSet::new();
        for x in edges.of(e) {
            pay(budget, cx.stop, 1 + found.len())?;
            if now.edge(x).is_some() && !found.contains(&x) {
                others.insert(x);
            }
        }
        let mut sides = Vec::new();
        for f in body.edge(e).into_iter().flat_map(Edge::fins) {
            let mut on = BTreeSet::new();
            for g in faces.of(f.face) {
                pay(budget, cx.stop, 1)?;
                on.insert(g);
            }
            sides.push((f.face, on));
        }
        for &x in &*found {
            if !between(body, (now, x), &sides, &mut over, budget, cx)? {
                return Ok(false);
            }
        }
        for x in others {
            match along((body, e), (now, x), tol, budget, cx)? {
                Some(true) => {}
                Some(false) => continue,
                None => return Ok(false),
            }
            if !between(body, (now, x), &sides, &mut over, budget, cx)? {
                return Ok(false);
            }
            found.push(x);
        }
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::{Mutex, PoisonError};

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Document, EdgeShape};
    use scx_num::error::ErrorKind;
    use scx_num::vector3d::Vec3;

    use super::*;

    /// The calls (by their stop's address) whose stop is to be set, and the payments left before that.
    static STOPS: Mutex<Vec<(usize, usize)>> = Mutex::new(Vec::new());

    /// A payment is about to be made.
    pub(super) fn paid(stop: &Stop) {
        let key = core::ptr::from_ref(stop).addr();
        let mut all = STOPS.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, left)) = all.iter_mut().find(|(k, _)| *k == key) {
            match left.checked_sub(1) {
                Some(n) => *left = n,
                None => stop.set(),
            }
        }
    }

    /// A bored block as nets, less a box that stands on its top and ends across the bore, and the bore's
    /// upper rim.
    /// The block's tables have `empty` slots of deleted entities of each kind before its own.
    fn cut_across_after(empty: u32) -> (Brep, Brep, Changes, EdgeId) {
        use scx_brep::EntityKind::{Edge, Face, Region, Shell, Vertex};

        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let sides = [mm(40.0), mm(40.0), mm(10.0)];
        let base = scx_make::block(&at(-20.0, -20.0, 0.0), sides, cx).unwrap();
        let bore = scx_make::cylinder(&at(0.0, 0.0, -1.0), mm(6.0), mm(12.0), cx).unwrap();
        let bored = boolean(&base.body, &bore.body, BooleanOp::Subtract, cx).unwrap();
        let nets = scx_bodyq::nurbs_twin(&bored.body, &[]).unwrap().body;
        let mut draft = scx_brep::Draft::new();
        for kind in [Region, Shell, Face, Edge, Vertex] {
            draft.skip(kind, empty).unwrap();
        }
        draft.append(&nets).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        let sides = [mm(34.0), mm(60.0), mm(5.0)];
        let tool = scx_make::block(&at(-30.0, -30.0, 10.0), sides, cx).unwrap();
        let less = boolean(&body, &tool.body, BooleanOp::Subtract, cx).unwrap();
        let rim = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3].iter().all(|&s| {
                let p = curve.point(interval.evaluate(s));
                ((p.x * p.x + p.y * p.y).sqrt() - 6.0).abs() < 1e-3 && (p.z - 10.0).abs() < 1e-3
            }),
            EdgeShape::Collapsed => false,
        };
        let rim = body.edges().find(rim).unwrap().id();
        (body, less.body, less.changes, rim)
    }

    fn cut_across() -> (Brep, Brep, Changes, EdgeId) {
        cut_across_after(0)
    }

    /// `f` on `grant` units, the stop set as it is about to make payment `at` (from 0): what it gives, the
    /// units it took and the payments it made.
    fn stopped_at<T>(
        grant: u64,
        at: usize,
        f: impl FnOnce(&mut Budget, &Cx<'_>) -> Result<T, InsertError>,
    ) -> (Result<T, ErrorKind>, u64, usize) {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let key = core::ptr::from_ref(&stop).addr();
        let all = || STOPS.lock().unwrap_or_else(PoisonError::into_inner);
        all().push((key, at));
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let got = f(&mut budget, &cx).map_err(|e| e.kind());
        let mut all = all();
        let i = all.iter().position(|(k, _)| *k == key).unwrap();
        let (_, left) = all.swap_remove(i);
        (got, budget.used(), at - left)
    }

    /// `f` on `grant` units, never stopped.
    fn on<T>(
        grant: u64,
        f: impl FnOnce(&mut Budget, &Cx<'_>) -> Result<T, InsertError>,
    ) -> (Result<T, ErrorKind>, u64) {
        let (got, used, _) = stopped_at(grant, usize::MAX, f);
        (got, used)
    }

    /// `f` ends as itself on less than it takes, and at a stop at each of its payments.
    fn is_paid<T>(f: impl Fn(&mut Budget, &Cx<'_>) -> Result<T, InsertError>) {
        let (free, used, payments) = stopped_at(u64::MAX, usize::MAX, &f);
        assert!(free.is_ok() && used > 0 && payments > 0);
        assert!(on(used, &f).0.is_ok());
        for short in [0, used / 2, used - 1] {
            assert_eq!(on(short, &f).0.err(), Some(ErrorKind::Exhausted));
        }
        for at in 0..payments {
            let got = stopped_at(u64::MAX, at, &f).0;
            assert_eq!(got.err(), Some(ErrorKind::Cancelled));
        }
    }

    /// The empty slots a copy and its finish step over are paid for.
    #[test]
    fn empty_slots_are_paid_for() {
        let work = [0, 1000, 2000].map(|n| {
            let (body, now, changes, rim) = cut_across_after(n);
            let (got, used) = on(u64::MAX, |b, cx| {
                joined(&body, &now, &changes, &[rim], b, cx)
            });
            assert!(got.unwrap().is_some());
            used
        });
        // (twice over regions, shells, faces, vertices and, twice each, edges)
        assert!(work[1] >= work[0] + 12_000, "{work:?}");
        assert!(work[2] >= work[1] + 12_000, "{work:?}");
    }

    /// A frame at `at`, its axes `z` and +X.
    fn frame(at: [f64; 3], z: Vec3) -> Frame {
        Frame::new(Point3::new(at[0], at[1], at[2]), z, Vec3::X).unwrap()
    }

    /// The edges of `body` on the line along X with this `y` and `z`.
    fn along_x(body: &Brep, y: f64, z: f64) -> Vec<EdgeId> {
        let on = |p: Point3| (p.y - y).abs() < 1e-9 && (p.z - z).abs() < 1e-9;
        (body
            .edges()
            .filter(|e| on(e.start().point()) && on(e.end().point())))
        .map(Edge::id)
        .collect()
    }

    /// A slope cut beside a stretch of a block's edge takes the place of its top there: the piece beside
    /// it is not the pick's, whether the pick was found by it or by another, or it is all there is.
    #[test]
    fn a_piece_beside_a_new_slope_is_not_taken_however_the_pick_was_found() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let sides = [mm(10.0), mm(5.0), mm(5.0)];
        let block = scx_make::block(&frame([0.0; 3], Vec3::Z), sides, cx).unwrap();
        for nets in [false, true] {
            let body = if nets {
                scx_bodyq::nurbs_twin(&block.body, &[]).unwrap().body
            } else {
                block.body.clone()
            };
            let pick = along_x(&body, 0.0, 5.0)[0];
            for (x, long, pieces) in [(4.0, 2.0, 3), (1.0, 2.0, 3), (-1.0, 12.0, 1)] {
                let at = frame([x, -1.0, 5.5], Vec3::new(0.0, 1.0, 2.0));
                let tool = scx_make::block(&at, [mm(long), mm(5.0), mm(4.0)], cx).unwrap();
                let less = boolean(&body, &tool.body, BooleanOp::Subtract, cx).unwrap();
                let now = along_x(&less.body, 0.0, 5.0);
                assert_eq!(now.len(), pieces, "nets {nets}, {x}");
                for &first in &now {
                    let mut found = [vec![first]];
                    let read = |b: &mut Budget, cx: &Cx<'_>| {
                        let less = (&less.body, &less.changes);
                        all_pieces(&body, less.0, less.1, &[pick], &mut found, b, cx)
                    };
                    assert_eq!(on(u64::MAX, read).0, Ok(false), "nets {nets}, {x}");
                }
            }
        }
    }

    /// A low step 0.2 behind a block's edge, taken off by a box that stands on the block's top and goes
    /// past the edge: of the top beside the edge nothing is kept, and the floor of the box is its plane.
    #[test]
    fn a_floor_taken_off_to_its_own_plane_is_still_the_picks() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let mut block = |at: [f64; 3], sides: [f64; 3]| {
            scx_make::block(&frame(at, Vec3::Z), sides.map(mm), cx)
                .unwrap()
                .body
        };
        let base = block([0.0, 0.0, -10.0], [10.0, 30.0, 10.0]);
        let low = block([0.0, 0.2, 0.0], [10.0, 29.8, 0.8]);
        let tool = block([-1.0, -1.0, 0.0], [12.0, 32.0, 5.0]);
        let exact = boolean(&base, &low, BooleanOp::Union, cx).unwrap().body;
        let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
        for body in [exact, nets] {
            let pick = along_x(&body, 0.0, 0.0)[0];
            let less = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap();
            let now = along_x(&less.body, 0.0, 0.0);
            assert_eq!(now.len(), 1);
            let read = |b: &mut Budget, cx: &Cx<'_>| {
                let less = (&less.body, &less.changes);
                all_pieces(&body, less.0, less.1, &[pick], &mut [now.clone()], b, cx)
            };
            assert_eq!(on(u64::MAX, read).0, Ok(true));
            is_paid(read);
        }
    }

    /// The same with a box whose floor leans by `s`, `z = -s y`, through the picked edge: 30 long, it leaves
    /// the old top's plane by `30 s`, and is in it or not wherever the top's frame starts.
    #[test]
    fn a_leaning_floor_is_not_the_picks_wherever_the_old_planes_frame_starts() {
        use scx_make::Span;
        use scx_num::vector2d::Point2;
        use scx_planar::{Region, Segment};

        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        for (starts, nets) in [(0.0, false), (15.0, false), (0.0, true), (15.0, true)] {
            let at = [[-5.0, 0.0], [5.0, 0.0], [5.0, 30.0], [-5.0, 30.0]];
            let at = at.map(|[x, y]| Point2::new(x, y - starts));
            let outline = (0..4).map(|i| Segment::line(at[i], at[(i + 1) % 4]));
            let region = Region::new(outline.collect(), vec![], doc.resolution()).unwrap();
            let top = frame([5.0, starts, 0.0], Vec3::Z);
            let base = scx_make::extrude(&region, &top, Span::new(mm(-4.0), mm(0.0)), cx).unwrap();
            let sides = [mm(10.0), mm(1.0), mm(0.8)];
            let step = scx_make::block(&frame([0.0, 29.0, 0.0], Vec3::Z), sides, cx).unwrap();
            let exact = boolean(&base.body, &step.body, BooleanOp::Union, cx).unwrap();
            let body = if nets {
                scx_bodyq::nurbs_twin(&exact.body, &[]).unwrap().body
            } else {
                exact.body
            };
            let pick = along_x(&body, 0.0, 0.0)[0];
            for (s, want) in [(0.0, true), (4e-7, false), (5.5e-7, false), (7e-7, false)] {
                let leans = frame([-1.0, -1.0, s], Vec3::new(0.0, s, 1.0));
                let sides = [mm(12.0), mm(32.0), mm(5.0)];
                let tool = scx_make::block(&leans, sides, cx).unwrap();
                let less = boolean(&body, &tool.body, BooleanOp::Subtract, cx).unwrap();
                let now = along_x(&less.body, 0.0, 0.0);
                assert_eq!(now.len(), 1);
                let read = on(u64::MAX, |b, cx| {
                    let less = (&less.body, &less.changes);
                    all_pieces(&body, less.0, less.1, &[pick], &mut [now.clone()], b, cx)
                });
                assert_eq!(read.0, Ok(want), "starts {starts}, nets {nets}, leans {s}");
            }
        }
    }

    /// Two planes 30 long: their offset, their lean and the faces' own distances share one allowance, and
    /// the one that looks the other way is the same plane.
    #[test]
    fn two_planes_have_one_allowance() {
        let over = Extent3d::spanning(Point3::ORIGIN, Point3::new(10.0, 30.0, 1.0)).unwrap();
        let flat = |z: f64, lean: f64, up: f64, off: f64| Flat {
            plane: frame([0.0, 0.0, z], Vec3::new(0.0, lean * up, up)),
            off: Length::from_mm(off),
        };
        let level = flat(0.0, 0.0, 1.0, 0.0);
        let cases = [
            ((0.0, 0.0, 0.0), true),
            ((9e-6, 0.0, 0.0), true),
            ((-9e-6, 0.0, 0.0), true),
            ((1.1e-5, 0.0, 0.0), false),
            ((0.0, 3e-7, 0.0), true),
            ((-6e-6, 2e-7, 0.0), false),
            ((6e-6, 2e-7, 0.0), true),
            ((6e-6, 0.0, 6e-6), false),
            ((0.0, 0.0, 9e-6), true),
        ];
        for ((z, lean, off), want) in cases {
            for up in [1.0, -1.0] {
                let other = flat(z, lean, up, off);
                let tol = Length::from_mm(1e-5);
                assert_eq!(one_plane(&level, &other, &over, tol), want, "{z} {lean}");
                assert_eq!(one_plane(&other, &level, &over, tol), want, "{z} {lean}");
            }
        }
    }

    #[test]
    fn the_pieces_of_a_closed_pick_join_at_the_cut_and_keep_its_seam() {
        let (body, now, changes, rim) = cut_across();
        // (the three arcs from the seam to the cut, past it and back)
        assert_eq!(changes.edges.kept(rim).len(), 3);
        let join = |b: &mut Budget, cx: &Cx<'_>| joined(&body, &now, &changes, &[rim], b, cx);
        let (one, joins) = on(u64::MAX, join).0.unwrap().unwrap();
        let (_, before) = on(u64::MAX, join);
        let composed = |b: &mut Budget, cx: &Cx<'_>| {
            let given = (now.clone(), changes.clone(), Vec::new());
            one_again(&body, given, &[rim], b, cx)
        };
        let (got, all) = on(u64::MAX, composed);
        let (_, whole, _) = got.unwrap();
        assert_eq!(whole, changes.clone().then(joins, &one, |o| o));
        // the composition is paid for after the joins, and ends on what is left there
        assert!(all > before);
        for grant in before..all {
            assert_eq!(on(grant, composed).0.err(), Some(ErrorKind::Exhausted));
        }
        is_paid(composed);
        // the one edge is all there is of the pick, and between its faces
        let mut found = [whole.edges.kept(rim)];
        let read = on(u64::MAX, |b, cx| {
            all_pieces(&body, &one, &whole, &[rim], &mut found, b, cx)
        });
        assert_eq!(read.0, Ok(true));
        assert_eq!(found[0].len(), 1);
        let kept = whole.edges.kept(rim);
        assert_eq!(kept.len(), 1);
        let place = |b: &Brep, e: EdgeId| {
            let e = b.edge(e).unwrap();
            (e.start().point(), e.end().point())
        };
        let ((a, b), (c, d)) = (place(&body, rim), place(&one, kept[0]));
        assert!(c.distance(a) < 1e-9 && d.distance(b) < 1e-9);
        is_paid(join);
        // a pick no cut has parted is left as it is
        let again = |b: &mut Budget, cx: &Cx<'_>| joined(&body, &one, &whole, &[rim], b, cx);
        assert!(on(u64::MAX, again).0.unwrap().is_none());
    }

    #[test]
    fn pieces_not_joined_are_all_taken() {
        let (body, now, changes, rim) = cut_across();
        let kept = changes.edges.kept(rim);
        // whichever of them the pick was found by
        for &first in &kept {
            let mut found = [vec![first]];
            let all = on(u64::MAX, |b, cx| {
                all_pieces(&body, &now, &changes, &[rim], &mut found, b, cx)
            });
            assert_eq!(all.0, Ok(true));
            let [mut got] = found;
            got.sort_unstable();
            let mut want = kept.clone();
            want.sort_unstable();
            assert_eq!(got, want);
        }
        is_paid(|b, cx| {
            let mut found = [vec![kept[0]]];
            all_pieces(&body, &now, &changes, &[rim], &mut found, b, cx)
        });
    }

    /// Two edges of a block's top in one line, parted by a vertex between them, one of them the pick.
    #[test]
    fn a_piece_past_the_picks_end_is_not_of_it() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at = |x: f64| Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let mut top = |x: f64, long: f64| {
            let made = scx_make::block(&at(x), [mm(long), mm(5.0), mm(5.0)], cx).unwrap();
            let on = |e: &Edge<'_>| {
                let ends = [e.start().point(), e.end().point()];
                ends.iter()
                    .all(|p| p.y.abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9)
            };
            let e = made.body.edges().find(on).unwrap().id();
            (made.body, e)
        };
        let pick = top(0.0, 10.0);
        let reads = [
            // within it, all of it, over its end, around it, past its end
            (top(2.0, 3.0), true),
            (top(0.0, 10.0), true),
            (top(8.0, 20.0), true),
            (top(-5.0, 40.0), true),
            (top(10.0, 4.0), false),
        ];
        for ((now, x), want) in reads {
            let read =
                |b: &mut Budget, cx: &Cx<'_>| along((&pick.0, pick.1), (&now, x), 1e-5, b, cx);
            assert_eq!(on(u64::MAX, read).0, Ok(Some(want)));
            is_paid(read);
        }
    }
}
