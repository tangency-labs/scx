// Written for solidcorex. Apache-2.0.
//! Restore the full rim of a round bar when two end planes part. At
//! contact the ends share a vertex, past contact they share a chord.
//! Neither belongs to two separated end loops after the edit.

use super::{Brep, Cx, Done, FaceId, FaceSide, Moved, OffsetError, Origin, Report, Surface};
use scx_brep::EdgeId;
use scx_num::{frame::Sense, interval::Ivl};
use scx_surface::{Cylinder, Plane};
use std::collections::{BTreeMap, BTreeSet};

struct Ends<'a> {
    wall: FaceId,
    cylinder: &'a Cylinder,
    bottom: (FaceId, &'a Plane),
    top: (FaceId, &'a Plane),
}

// On the disk the height of a plane along a ruling is h + a x + b y,
// with x² + y² <= 1. Bound the difference, not the heights separately:
// parallel oblique cuts can overlap in their axial ranges.
fn clear(c: &Cylinder, lo: &Plane, hi: &Plane, zone: f64) -> bool {
    let frame = c.frame();
    let axis = frame.z().as_vec().map(Ivl::from);
    let centre = frame.origin().map(Ivl::from);
    let height = |p: &Plane| {
        let n = p.frame().z().as_vec().map(Ivl::from);
        let k = n.dot(axis);
        let slope = |v: scx_num::vector3d::Vec3| n.dot(v.map(Ivl::from)) / k;
        let h = (p.frame().origin().map(Ivl::from) - centre).dot(n) / k;
        (h, slope(*frame.x()), slope(*frame.y()))
    };
    let (h, x, y) = height(hi);
    let (l, u, v) = height(lo);
    let (a, b) = (x - u, y - v);
    (h - l - Ivl::from(c.radius().mm()) * (a * a + b * b).sqrt()).lo > zone
}

fn ends<'a>(
    body: &'a Brep,
    id: FaceId,
    target: &'a Surface,
    other: Option<&'a (FaceId, Surface)>,
) -> Option<Ends<'a>> {
    if !(3..=4).contains(&body.faces().len())
        || body.shells().len() != 2
        || body.lumps().take(2).count() != 1
        || body.edges().len() > 6
        || body.vertices().len() > 4
    {
        return None;
    }
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))?;
    let Surface::Cylinder(cylinder) = wall.surface() else {
        return None;
    };
    if cylinder.sense() != Sense::Forward {
        return None;
    }
    let axis = *cylinder.frame().z();
    let mut bottom = None;
    let mut top = None;
    let mut contact = BTreeSet::new();
    let mut meets = false;
    for f in body.faces() {
        if f.record().sides != wall.record().sides
            || !f.shell(FaceSide::Back).region().is_solid()
            || f.shell(FaceSide::Front).region().is_solid()
            || f.loops().len() != 1
            || f.uses().take(5).count() > 4
        {
            return None;
        }
        if f.surface() == wall.surface() {
            continue;
        }
        let Surface::Plane(old) = f.surface() else {
            return None;
        };
        let replacement = if f.id() == id {
            target
        } else if let Some((opposite, s)) = other {
            if *opposite != f.id() {
                return None;
            }
            s
        } else {
            f.surface()
        };
        let Surface::Plane(p) = replacement else {
            return None;
        };
        let up = old.frame().z().as_vec().dot(axis);
        let next = p.frame().z().as_vec().dot(axis);
        let end = if up > 1e-8 && next > 1e-8 {
            &mut top
        } else if up < -1e-8 && next < -1e-8 {
            &mut bottom
        } else {
            return None;
        };
        if end.replace((f.id(), p)).is_some() {
            return None;
        }
        let vertices = f.uses().map(|u| u.start().id()).collect::<BTreeSet<_>>();
        meets |= !contact.is_disjoint(&vertices);
        contact.extend(vertices);
    }
    let (bottom, top) = (bottom?, top?);
    if !meets
        || (bottom.0 != id && top.0 != id)
        || !clear(cylinder, bottom.1, top.1, body.resolution().zone().mm())
    {
        return None;
    }
    Some(Ends {
        wall: wall.id(),
        cylinder,
        bottom,
        top,
    })
}

// Give the existing faces the topology of an uncut cylinder before
// replacing their supports. Each cap's arcs merge into its new rim.
// A seam on the restored chart need not be on the old trimmed wall.
fn restore(
    body: &Brep,
    ends: &Ends<'_>,
    bar: &scx_make::Made<scx_make::CylinderFaces>,
    cx: &Cx<'_>,
) -> Option<Done<Moved>> {
    let mut draft = body.edit();
    let mut vertices = BTreeMap::new();
    let mut edges = BTreeMap::new();
    for v in bar.body.vertices() {
        let vertex = draft.add_vertex(v.record().clone()).ok()?;
        draft.derive(vertex, Origin::Face(ends.wall)).ok()?;
        vertices.insert(v.id(), vertex);
    }
    let role = |id| {
        if id == bar.faces.bottom {
            ends.bottom.0
        } else if id == bar.faces.top {
            ends.top.0
        } else {
            ends.wall
        }
    };
    let mut rims = BTreeMap::<EdgeId, Vec<EdgeId>>::new();
    for e in bar.body.edges() {
        let mut geom = e.geometry().clone();
        for v in &mut geom.ends {
            *v = *vertices.get(v)?;
        }
        let edge = if let Some(fin) = e.fins().find(|f| f.face != bar.faces.wall) {
            let cap = role(fin.face);
            let mut arcs = body
                .face(cap)?
                .uses()
                .map(scx_brep::Use::edge)
                .filter(|e| {
                    e.fins().any(|f| {
                        body.face(f.face)
                            .is_some_and(|p| matches!(p.surface(), Surface::Cylinder(_)))
                    })
                })
                .map(scx_brep::Edge::id)
                .collect::<Vec<_>>();
            arcs.sort_unstable();
            let (&edge, rest) = arcs.split_first()?;
            *draft.edge_mut(edge)? = geom;
            rims.insert(edge, rest.to_vec());
            edge
        } else {
            let seam = draft.add_edge(geom).ok()?;
            draft.derive(seam, Origin::Face(ends.wall)).ok()?;
            seam
        };
        edges.insert(e.id(), edge);
    }
    for f in bar.body.faces() {
        let mut loops = f.record().loops.clone();
        for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.edge = *edges.get(&u.edge)?;
        }
        draft.edit_face(role(f.id()), |r| {
            r.loops = loops;
            r.surface = f.surface().clone();
        })?;
    }
    for f in body.faces() {
        if f.id() != ends.wall && matches!(f.surface(), Surface::Cylinder(_)) {
            draft.merge_face(f.id(), ends.wall)?;
        }
    }
    for e in body.edges().map(scx_brep::Edge::id) {
        if rims.contains_key(&e) {
            continue;
        }
        if let Some((&into, _)) = rims.iter().find(|(_, arcs)| arcs.contains(&e)) {
            draft.merge_edge(e, into)?;
        } else {
            draft.remove_edge(e)?;
        }
    }
    for v in body.vertices() {
        draft.remove_vertex(v.id())?;
    }
    let (full, changes) = draft.finish(cx.doc).ok()?;
    Some(Done::new(full, changes, Report::empty(0)))
}

pub(super) fn part(
    body: &Brep,
    id: FaceId,
    target: &Surface,
    other: Option<&(FaceId, Surface)>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(plan) = ends(body, id, target, other) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    let work = (body.faces().len() + body.edges().len() + body.vertices().len()) as u64;
    budget.charge(work).map_err(|_| OffsetError::Exhausted)?;
    cx.scratch.note_charged(work);
    let c = plan.cylinder;
    let bar = cx
        .metered(&mut budget, |cx| {
            scx_make::cylinder(c.frame(), c.radius(), c.radius(), cx)
        })
        .map_err(|e| super::super::feature::construction(&e))?;
    let mut full = restore(body, &plan, &bar, cx).ok_or_else(|| super::super::topology(&[id]))?;
    full.report.work = budget.used();
    let with = [plan.bottom, plan.top].map(|(f, p)| (f, Surface::Plane(*p)));
    let moved = super::super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::replace_faces(&full.body, &with, cx)
                .map(Done::kind)
                .map_err(OffsetError::Local)
        },
        |d| Some(&d.report),
    )?;
    cx.metered(&mut budget, |cx| crate::join::gate_moved(&moved.body, cx))?;
    let mut done = full.then(moved);
    done.report.work = budget.used();
    Ok(Some(done))
}
