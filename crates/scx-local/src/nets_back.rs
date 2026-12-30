// Written for solidcorex. Apache-2.0.
//! A body's nets read as the surfaces they are for one edit, and put back after it (issue #1252).
//!
//! What a flat face passes or lands on is read off planes, and the space it sweeps is made of them. A
//! body may hold those planes as nets, and may have to keep them: geometry promotion is off
//! ([`Cx::promotes`]), or the net has more points than a Boolean writes as a plane. The edit is then
//! made on the body with its nets read ([`NetsRead::of`]), and each face that came from a net goes back
//! on that net where the edit left it, moved as its plane was ([`NetsRead::back`]).
//!
//! **Which nets.** What a Boolean reads ([`with_analytics`]), and every other net proved to be a plane
//! ([`with_flat_nets`]). With promotion on the first kind stays read, as a Boolean's result would have
//! it, and only the second goes back.
//!
//! **A new face** goes on the net whose surface it is on, where there is one: a wall of the body run on past
//! what it bounded. One on a surface of its own (a side of the space a face sweeps) was no net, and stays.
//!
//! **What does not go back.** A face whose curved surface the edit changed, and one whose net cannot be
//! continued as far as the face now goes, or is not proved to hold its edges. No body is given then:
//! the edit is refused by its caller.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{BooleanError, with_analytics, with_flat_nets, with_nets};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Face, FaceId};
use scx_num::budget::Budget;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::atan2;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Plane, Surface, same_surface};

use crate::error::LocalError;
use crate::runs_on::Meter;

/// A body with its nets read, and the nets to put back.
#[derive(Debug)]
pub struct NetsRead {
    /// The body read, every id kept.
    pub body: Brep,
    /// The net of each face that has to have it back.
    own: BTreeMap<FaceId, Surface>,
}

fn failed(e: BooleanError) -> LocalError {
    match e {
        BooleanError::Cancelled => LocalError::Stopped,
        e => LocalError::Boolean(e),
    }
}

const fn on_net(f: Face<'_>) -> bool {
    matches!(f.surface(), Surface::Nurbs(_))
}

/// The control points of `s`, a net: what reading, moving or copying it costs.
fn points(s: &Surface) -> usize {
    match s {
        Surface::Nurbs(net) => net.points().points().len(),
        _ => 0,
    }
}

impl NetsRead {
    /// `body` with its nets read as the surfaces they are proved to be over their whole domains;
    /// `None` where it has none.
    ///
    /// # Errors
    ///
    /// [`LocalError::Boolean`] where the reading fails, [`LocalError::Stopped`].
    // perf: a unit a face and one a point of each net a Boolean leaves, and a certificate for each flat one.
    pub fn of(body: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Option<Self>, LocalError> {
        let (doc, proofs, stop) = (cx.doc, cx.settings.proofs, cx.stop);
        let promoted = with_analytics(body, doc, proofs, budget, stop).map_err(failed)?;
        let at = promoted.as_ref().unwrap_or(body);
        let tol = doc.resolution().approx().mm();
        let mut meter = Meter::new(budget, stop);
        let mut flat = BTreeSet::new();
        for f in at.faces() {
            meter.spend(1 + points(f.surface()))?;
            if crate::loops::flat_net(f.surface(), tol).is_some() {
                flat.insert(f.id());
            }
        }
        let flats = if flat.is_empty() {
            None
        } else {
            with_flat_nets(at, &flat, doc, proofs, budget, stop).map_err(failed)?
        };
        // The nets that are to stay nets, by the body that still has them.
        let nets = if cx.promotes() { at } else { body };
        let read = match (&flats, &promoted) {
            (Some(b), _) | (None, Some(b)) => b.clone(),
            (None, None) => return Ok(None),
        };
        let own = nets
            .faces()
            .filter(|f| on_net(*f) && read.face(f.id()).is_some_and(|g| !on_net(g)))
            .map(|f| (f.id(), f.surface().clone()))
            .collect();
        Ok(Some(Self { body: read, own }))
    }

    /// `done`, the edit of [`NetsRead::body`], with every face that came from a net to be kept on that
    /// net again; `None` where one does not go back (module docs). Every id of `done` stands.
    ///
    /// # Errors
    ///
    /// As [`NetsRead::of`].
    // perf: each such face's loops written again.
    pub fn back<K>(
        &self,
        mut done: Done<K>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Done<K>>, LocalError> {
        let mut meter = Meter::new(budget, cx.stop);
        let goes = done.changes.faces.kept_index(|n| meter.spend(n))?;
        let mut boxes = Boxes::default();
        // The faces that each face of the result may have its net from.
        let mut from: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for &f in self.own.keys() {
            for g in goes.of(f) {
                meter.spend(1)?;
                if done.body.face(g).is_none_or(on_net) {
                    continue;
                }
                from.entry(g).or_default().push(f);
            }
        }
        let mut nets: BTreeMap<FaceId, Surface> = BTreeMap::new();
        for (g, near) in from {
            // Where faces became one, its own net counts first, then the one in the first place.
            let f = if near.contains(&g) {
                g
            } else if let Some(f) = self.first(&near, &mut boxes, &mut meter)? {
                f
            } else {
                return Ok(None);
            };
            let (Some(net), Some(was), Some(now)) =
                (self.own.get(&f), self.body.face(f), done.body.face(g))
            else {
                continue;
            };
            meter.spend(points(net))?;
            let over = boxed(now, &mut meter)?;
            let net = over.and_then(|over| carried(net, was.surface(), now.surface(), &over));
            let Some(net) = net else {
                return Ok(None);
            };
            nets.insert(g, net);
        }
        // A wall that runs on past what it bounded is a new face, on the plane of a net that may be gone.
        let flat = |f: Face<'_>| matches!(f.surface(), Surface::Plane(_));
        let mut kept: BTreeSet<FaceId> = BTreeSet::new();
        for f in self.body.faces() {
            meter.spend(1)?;
            if flat(f) && !self.own.contains_key(&f.id()) {
                kept.extend(goes.of(f.id()));
            }
        }
        for now in done.body.faces() {
            meter.spend(1)?;
            if !flat(now) || kept.contains(&now.id()) || nets.contains_key(&now.id()) {
                continue;
            }
            let Some(at) = boxed(now, &mut meter)? else {
                continue;
            };
            let near = self.under(now, &at, &mut boxes, &mut meter)?;
            if near.is_empty() {
                continue;
            }
            // Unlike nets that nothing tells apart: none is taken by its number.
            let Some(f) = self.first(&near, &mut boxes, &mut meter)? else {
                return Ok(None);
            };
            let (Some(net), Some(was)) = (self.own.get(&f), self.body.face(f)) else {
                continue;
            };
            meter.spend(points(net))?;
            if let Some(net) = carried(net, was.surface(), now.surface(), &at) {
                nets.insert(now.id(), net);
            }
        }
        if nets.is_empty() {
            return Ok(Some(done));
        }
        let (doc, proofs) = (cx.doc, cx.settings.proofs);
        let nets = nets.into_iter().collect();
        let made = with_nets(&done.body, nets, doc, proofs, budget, cx.stop).map_err(failed)?;
        Ok(made.map(|body| {
            done.body = body;
            done
        }))
    }

    /// The face of `near` in the first place: by the corners of its box, then by the middle of its outline's corners,
    /// which two halves of a square have unlike ([`foremost`]). `None` where unlike nets are left: no id tells them
    /// apart. One without a box has no place, and may be the first: then none is left out, and only like nets do.
    fn first(
        &self,
        near: &[FaceId],
        boxes: &mut Boxes,
        meter: &mut Meter<'_>,
    ) -> Result<Option<FaceId>, LocalError> {
        if let &[only] = near {
            return Ok(Some(only));
        }
        let zone = self.body.resolution().zone().mm();
        let mut at = Vec::new();
        for &f in near {
            meter.spend(1)?;
            if let Some(over) = boxes.of(&self.body, f, meter)? {
                let [[a, b, c], [d, e, g]] = [over.min(), over.max()].map(Point3::to_array);
                at.push((f, [a, b, c, d, e, g]));
            }
        }
        let placed = at.len() == near.len();
        let mut left = if placed {
            foremost(at, zone)
        } else {
            near.to_vec()
        };
        if placed && left.len() > 1 {
            let mut at = Vec::new();
            for f in left {
                at.push((f, middle(&self.body, f, meter)?.to_array()));
            }
            left = foremost(at, zone);
        }
        let Some((&first, rest)) = left.split_first() else {
            return Ok(None);
        };
        let net = self.own.get(&first);
        for f in rest {
            let other = self.own.get(f);
            meter.spend([net, other].into_iter().flatten().map(points).sum())?;
            if net != other {
                return Ok(None);
            }
        }
        Ok(Some(first))
    }

    /// The faces nearest the face `now`, whose box is `at`, of those read as the surface it is on.
    // perf: a comparison of boxes for each net, each box read once for all the new faces.
    fn under(
        &self,
        now: Face<'_>,
        at: &Extent3d,
        boxes: &mut Boxes,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<FaceId>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let (mut least, mut near) = (f64::INFINITY, Vec::new());
        for &f in self.own.keys() {
            meter.spend(1)?;
            let (Some(was), Some(over)) = (self.body.face(f), boxes.of(&self.body, f, meter)?)
            else {
                continue;
            };
            let far = over.min_distance(at);
            if far <= least + zone && one_surface(was.surface(), now.surface(), &at.union(over)) {
                least = least.min(far);
                near.push((far, f));
            }
        }
        near.retain(|n| n.0 <= least + zone);
        Ok(near.into_iter().map(|n| n.1).collect())
    }
}

/// The boxes of the faces of a body that were asked for, each read once.
#[derive(Debug, Default)]
struct Boxes(BTreeMap<FaceId, Option<Extent3d>>);

impl Boxes {
    fn of(
        &mut self,
        body: &Brep,
        f: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Extent3d>, LocalError> {
        if let Some(read) = self.0.get(&f) {
            return Ok(*read);
        }
        let read = match body.face(f) {
            Some(face) => boxed(face, meter)?,
            None => None,
        };
        self.0.insert(f, read);
        Ok(read)
    }
}

/// The box of `f`, paid for before it is read: 1 for each use and the stored points of its pcurve, and what
/// [`Face::uv_box_by`] tells. The same whether an earlier read has filled it.
fn boxed(f: Face<'_>, meter: &mut Meter<'_>) -> Result<Option<Extent3d>, LocalError> {
    let units = |n: u64| usize::try_from(n).unwrap_or(usize::MAX);
    for u in f.uses() {
        meter.spend(units(u.geom().stored_points().saturating_add(1)))?;
    }
    f.uv_box_by(|n| meter.spend(units(n)))?;
    Ok(f.bounding_box())
}

/// The middle of the corners of the outline of `f`.
fn middle(body: &Brep, f: FaceId, meter: &mut Meter<'_>) -> Result<Point3, LocalError> {
    let (mut sum, mut count) = (Vec3::ZERO, 0.0_f64);
    for u in body.face(f).into_iter().flat_map(Face::uses) {
        meter.spend(1)?;
        sum += u.start().point() - Point3::ORIGIN;
        count += 1.0;
    }
    Ok(Point3::ORIGIN + sum / count.max(1.0))
}

/// The faces of `left` in the first place: of those left, each coordinate in turn keeps all within `zone` of the
/// least. Weighed two at a time, places closer than the zone would be one, and which of three came first would hang
/// on their order: the first may be one with the second and the second with the third, but not the first with the third.
fn foremost<const N: usize>(mut left: Vec<(FaceId, [f64; N])>, zone: f64) -> Vec<FaceId> {
    for i in 0..N {
        let at = |f: &(FaceId, [f64; N])| f.1.get(i).copied().unwrap_or(0.0);
        let least = left.iter().map(at).fold(f64::INFINITY, f64::min);
        left.retain(|f| at(f) - least <= zone);
    }
    left.into_iter().map(|f| f.0).collect()
}

/// Whether `a` and `b` are one surface over the box `over`: two copies of it apart by their records' rounding
/// alone, as a Boolean merges a face onto a net (`scx-boolean`'s `net_over`).
fn one_surface(a: &Surface, b: &Surface, over: &Extent3d) -> bool {
    let far = [over.min(), over.max()].map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()));
    let rounding = Length::from_mm(192.0 * f64::EPSILON * far[0].max(far[1]));
    Resolution::new(rounding).is_some_and(|res| same_surface(a, b, over, res))
}

/// `net`, read as `was`, where the surface `now` is over the box `over`: itself on the same surface, and moved and
/// turned with its plane, its side `now`'s. `None` for a curved surface that changed.
fn carried(net: &Surface, was: &Surface, now: &Surface, over: &Extent3d) -> Option<Surface> {
    let (net, opposed) = if let (Surface::Plane(p), Surface::Plane(q)) = (was, now) {
        let to = onto(p, q, over)?;
        let out = to.apply_vec(p.frame().z().as_vec());
        let moved = net.transformed(&to).ok()?.0;
        (moved, out.dot(q.frame().z().as_vec()) < 0.0)
    } else {
        let opposed = match (was, now) {
            (Surface::Cylinder(a), Surface::Cylinder(b)) => a.sense() != b.sense(),
            (Surface::Cone(a), Surface::Cone(b)) => a.sense() != b.sense(),
            (Surface::Sphere(a), Surface::Sphere(b)) => a.sense() != b.sense(),
            (Surface::Torus(a), Surface::Torus(b)) => a.sense() != b.sense(),
            (a, b) if a == b => false,
            _ => return None,
        };
        if !one_surface(was, now, over) {
            return None;
        }
        (net.clone(), opposed)
    };
    match net {
        Surface::Nurbs(s) if opposed => Some(Surface::Nurbs(Arc::new(s.reversed(ParamAxis::U)))),
        s => Some(s),
    }
}

/// The motion that takes the plane `p` onto `q` over the box `over`: along the normal where the two are
/// parallel there, else the turn about the line they meet in.
fn onto(p: &Plane, q: &Plane, over: &Extent3d) -> Option<Affine> {
    let (o, m) = (p.frame().origin(), p.frame().z().as_vec());
    let (c, n) = (q.frame().origin(), q.frame().z().as_vec());
    let across = m.cross(n);
    let size = over.max_length();
    // Two planes a rounding off parallel are parallel.
    if across.length() * size <= 1e3 * f64::EPSILON * size.max(1.0) {
        return Some(Affine::translation(m * (c - o).dot(m)));
    }
    let axis = across.normalized()?.as_vec();
    let along = axis.cross(m);
    let line = o + along * ((c - o).dot(n) / along.dot(n));
    Affine::rotation(line, axis, atan2(across.length(), m.dot(n))).ok()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;

    use super::*;

    const ORDERS: [[usize; 3]; 6] = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];

    /// The faces of `at` that [`foremost`] keeps, by their number in `at`, given in each order.
    fn kept<const N: usize>(at: [[f64; N]; 3]) -> [Vec<u32>; 6] {
        ORDERS.map(|order| {
            let given = order.map(|i| (FaceId::from_raw(u32::try_from(i).unwrap()), at[i]));
            let left = foremost(given.to_vec(), 1.0);
            let mut left: Vec<u32> = left.into_iter().map(FaceId::raw).collect();
            left.sort_unstable();
            left
        })
    }

    /// Of three places each closer than the zone to the next, and the outer two not, one set is first in whichever
    /// order they are weighed: the least coordinate drops the third, the next one chooses.
    #[test]
    fn the_first_of_three_places_is_the_same_in_every_order() {
        let chain = [[0.0, 20.0, 0.0], [0.75, 10.0, 0.0], [1.5, 0.0, 0.0]];
        assert!(kept(chain).iter().all(|k| k == &[1]));
        // Nothing else tells them apart: the two that are left are both kept, and exactly the zone is one place.
        let level = [[0.0, 0.0], [0.75, 0.0], [1.5, 0.0]];
        assert!(kept(level).iter().all(|k| k == &[0, 1]));
        let edge = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]];
        assert!(kept(edge).iter().all(|k| k == &[0, 1]));
    }

    /// Two faces that one came from, one of them without a box: which is first is not known, so unlike nets are
    /// declined, whichever comes first, and like ones are one answer.
    #[test]
    fn a_face_without_a_box_is_not_left_out_of_the_choice() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let size = [1.0, 2.0, 3.0].map(Length::from_mm);
        let body = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let faces: Vec<FaceId> = body.faces().take(2).map(Face::id).collect();
        let [a, b] = faces[..] else {
            panic!("a block has six faces");
        };
        let on = |f| body.face(f).unwrap().surface().clone();
        let first = |nets: [Surface; 2], near: [FaceId; 2], unread: Option<FaceId>| {
            let read = NetsRead {
                body: body.clone(),
                own: [a, b].into_iter().zip(nets).collect(),
            };
            let mut boxes = Boxes(unread.into_iter().map(|f| (f, None)).collect());
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            read.first(&near, &mut boxes, &mut meter).unwrap()
        };
        let known = first([on(a), on(b)], [a, b], None);
        assert!(known.is_some());
        for near in [[a, b], [b, a]] {
            assert_eq!(first([on(a), on(b)], near, None), known);
            for unread in [a, b] {
                assert_eq!(first([on(a), on(b)], near, Some(unread)), None);
                assert!(first([on(a), on(a)], near, Some(unread)).is_some());
            }
        }
    }
}
