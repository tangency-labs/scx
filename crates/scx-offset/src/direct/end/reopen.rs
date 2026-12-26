// Written for solidcorex. Apache-2.0.
//! Restore the full rim of a round bar when two end planes part. At
//! contact the ends share a vertex, past contact they share a chord.
//! Neither belongs to two separated end loops after the edit.

use super::{Brep, Cx, Done, FaceId, FaceSide, Moved, OffsetError, Origin, Report, Surface};
use scx_brep::{
    EdgeId, Entity,
    op::{NotHonoured, Warning, WarningKind, afresh, of_pcurve_gap},
};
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
// What the arcs and their uses still owe, the rim and its uses owe: a
// new form settles no decision taken on the old one (PF3475, PF8524).
fn restore(
    body: &Brep,
    ends: &Ends<'_>,
    bar: &scx_make::Made<scx_make::CylinderFaces>,
    work: u64,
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
    // The face an old one is, or is merged into.
    let seat = |f: scx_brep::Face<'_>| {
        if matches!(f.surface(), Surface::Cylinder(_)) {
            ends.wall
        } else {
            f.id()
        }
    };
    // Each old arc by the rim that takes its place.
    let mut rims = BTreeMap::<EdgeId, EdgeId>::new();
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
            let &edge = arcs.first()?;
            let kept = draft.edge_mut(edge)?;
            geom.accuracy = afresh(kept.accuracy.as_deref(), geom.accuracy, |_| false);
            *kept = geom;
            rims.extend(arcs.into_iter().map(|arc| (arc, edge)));
            edge
        } else {
            let seam = draft.add_edge(geom).ok()?;
            draft.derive(seam, Origin::Face(ends.wall)).ok()?;
            seam
        };
        edges.insert(e.id(), edge);
    }
    for f in bar.body.faces() {
        let face = role(f.id());
        let mut loops = f.record().loops.clone();
        for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.edge = *edges.get(&u.edge)?;
            // A rim has one use in a cap and one in the wall, so what any
            // use of its arcs there owes is owed by that one, whichever
            // way the arc ran.
            let old = body.faces().filter(|o| face == seat(*o));
            for w in old
                .flat_map(scx_brep::Face::uses)
                .map(scx_brep::Use::record)
            {
                if rims.get(&w.edge) == Some(&u.edge) {
                    u.bound = afresh(w.bound.as_deref(), u.bound.take(), of_pcurve_gap);
                }
            }
        }
        draft.edit_face(face, |r| {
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
        match rims.get(&e) {
            Some(&rim) if rim == e => {}
            Some(&rim) => {
                draft.merge_edge(e, rim)?;
            }
            None => {
                draft.remove_edge(e)?;
            }
        }
    }
    for v in body.vertices() {
        draft.remove_vertex(v.id())?;
    }
    let (full, changes) = draft.finish(cx.doc).ok()?;
    Some(Done::new(full, changes, Report::empty(work)))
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
    let full = restore(body, &plan, &bar, budget.used(), cx)
        .ok_or_else(|| super::super::topology(&[id]))?;
    let with = [plan.bottom, plan.top].map(|(f, p)| (f, Surface::Plane(*p)));
    let mut moved = super::super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::replace_faces(&full.body, &with, cx)
                .map(Done::kind)
                .map_err(OffsetError::Local)
        },
        |d| Some(&d.report),
    )?;
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut moved.body, cx)
    })?;
    let mut done = full.then(moved);
    // The replacement read both ends against the stand-in cylinder's. An end
    // asked onto the plane it has is read against the body given.
    let unchanged = WarningKind::PickNotHonoured {
        why: NotHonoured::SurfaceUnchanged,
    };
    let warnings = &mut done.report.warnings;
    warnings.retain(|w| w.kind != unchanged);
    let asked = [Some((id, target)), other.map(|(f, s)| (*f, s))];
    for (f, s) in asked.into_iter().flatten() {
        if body.face(f).is_some_and(|x| x.surface() == s) {
            warnings.push(Warning {
                entity: Entity::Face(f),
                kind: unchanged,
            });
        }
    }
    warnings.sort();
    done.report = Report {
        work: budget.used(),
        ..done.report
    };
    Ok(Some(done))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::{
        Changes, Document,
        op::{PlainCx, owing},
    };
    use scx_num::{
        cert::{Basis, Owed},
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };

    const RETRY: Basis = Basis::Sampled {
        owed: Owed::ScxRetry,
    };
    const TRACE: Basis = Basis::Decided {
        owed: Owed::SampledTrace,
    };

    /// A bar of radius 10 from -3 to 3 whose top, at `3 + 0.78 x`, went through its bottom.
    struct Cut {
        body: Brep,
        caps: [FaceId; 2],
        level: Surface,
    }

    impl Cut {
        fn new(cx: &mut Cx<'_>) -> Self {
            let mm = Length::from_mm;
            let foot = Frame::new(Point3::new(0., 0., -3.), Vec3::Z, Vec3::X).unwrap();
            let bar = scx_make::cylinder(&foot, mm(10.), mm(6.), cx).unwrap();
            let end = |n| {
                let at = Frame::new(Point3::new(0., 0., 3.), n, Vec3::Y).unwrap();
                Surface::Plane(Plane::new(at))
            };
            let caps = [bar.faces.bottom, bar.faces.top];
            let ask = [(caps[1], end(Vec3::new(-0.78, 0., 1.)))];
            let body = crate::direct::replace_faces(&bar.body, &ask, cx)
                .unwrap()
                .body;
            let level = end(Vec3::Z);
            Self { body, caps, level }
        }

        /// The edges of the cap `f` that are arcs of its rim, lowest id first, and the chord.
        fn arcs(&self, f: FaceId) -> (Vec<EdgeId>, EdgeId) {
            let [a, b] = self.caps.map(|c| {
                let uses = self.body.face(c).unwrap().uses();
                uses.map(|u| u.record().edge).collect::<BTreeSet<_>>()
            });
            let chord = *a.intersection(&b).next().unwrap();
            let own = if f == self.caps[0] { a } else { b };
            (own.into_iter().filter(|e| *e != chord).collect(), chord)
        }

        /// The full bar `restore` makes, and what the whole operation gives.
        fn opened(&self, cx: &mut Cx<'_>) -> [(Brep, Changes); 2] {
            let id = self.caps[1];
            let plan = ends(&self.body, id, &self.level, None).unwrap();
            let c = plan.cylinder;
            let bar = scx_make::cylinder(c.frame(), c.radius(), c.radius(), cx).unwrap();
            let full = restore(&self.body, &plan, &bar, 0, cx).unwrap();
            let made = part(&self.body, id, &self.level, None, cx);
            let made = made.unwrap().unwrap();
            [(full.body, full.changes), (made.body, made.changes)]
        }

        /// The rim of the cap `f` keeps the lowest arc's id and takes the others; the chord is gone.
        fn rim(&self, f: FaceId, (body, changes): &(Brep, Changes)) -> EdgeId {
            let (arcs, chord) = self.arcs(f);
            let rim = *arcs.first().unwrap();
            for arc in arcs {
                assert_eq!(changes.edges.kept(arc), [rim]);
            }
            assert!(body.edge(chord).is_none() && changes.edges.kept(chord).is_empty());
            assert_eq!((body.edges().len(), body.vertices().len()), (3, 2));
            rim
        }
    }

    fn debts(r: Option<&scx_num::cert::Recorded>) -> Vec<Owed> {
        r.map_or_else(Vec::new, |r| {
            let d = r.basis.debts();
            d.sampled().chain(d.decided()).collect()
        })
    }

    /// PF3475: a mark on any one arc of a cap, the one whose id the new rim keeps or one merged
    /// into it, is the rim's, on the rim's own length, and no other edge's.
    #[test]
    fn a_mark_on_an_arc_is_its_new_rim_s() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cut = Cut::new(&mut pc.cx(&doc));
        let bare = cut.opened(&mut pc.cx(&doc));
        let mut absorbed = 0;
        for cap in cut.caps {
            for (i, arc) in cut.arcs(cap).0.into_iter().enumerate() {
                absorbed += usize::from(i > 0);
                let mut draft = cut.body.edit();
                let edge = draft.edge_mut(arc).unwrap();
                edge.accuracy = Some(owing(RETRY, None));
                let (body, _) = draft.finish(&doc).map_err(|u| u.cause).unwrap();
                let marked = Cut {
                    body,
                    level: cut.level.clone(),
                    ..cut
                };
                let got = marked.opened(&mut pc.cx(&doc));
                for (got, bare) in got.iter().zip(&bare) {
                    let rim = marked.rim(cap, got);
                    for e in got.0.edges() {
                        let was = bare.0.edge(e.id()).unwrap();
                        let owed = debts(e.accuracy());
                        assert_eq!(owed.contains(&Owed::ScxRetry), e.id() == rim, "{owed:?}");
                        let length = |r: Option<&scx_num::cert::Recorded>| {
                            r.map_or(0., |r| r.acc.length().mm())
                        };
                        assert_eq!(length(e.accuracy()), length(was.accuracy()));
                    }
                }
            }
        }
        assert!(absorbed > 0, "no rim was in two arcs");
    }

    /// PF8524: what a use of any arc owes in a cap or in a piece of the wall, the new rim's use
    /// in that face owes and no other use, but for its old pcurve's own gap.
    #[test]
    fn a_mark_on_an_arc_s_use_is_its_new_rim_s_use_s() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cut = Cut::new(&mut pc.cx(&doc));
        let gap = Basis::Sampled {
            owed: Owed::PcurveEdgeGap,
        };
        let (mut in_caps, mut in_wall) = (0, 0);
        for cap in cut.caps {
            for arc in cut.arcs(cap).0 {
                let edge = cut.body.edge(arc).unwrap();
                for face in edge.fins().map(|f| f.face).collect::<Vec<_>>() {
                    let mut draft = cut.body.edit();
                    let rec = draft.face_mut(face).unwrap();
                    for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                        if u.edge == arc {
                            u.bound = Some(owing(TRACE.join(gap), u.bound.as_deref()));
                        }
                    }
                    let (body, _) = draft.finish(&doc).map_err(|u| u.cause).unwrap();
                    let marked = Cut {
                        body,
                        level: cut.level.clone(),
                        ..cut
                    };
                    for got in &marked.opened(&mut pc.cx(&doc)) {
                        let rim = marked.rim(cap, got);
                        let mut held = 0;
                        for f in got.0.faces() {
                            let own = (f.id() == cap) == (face == cap)
                                && (f.id() == cap || !cut.caps.contains(&f.id()));
                            for u in f.uses().map(scx_brep::Use::record) {
                                let owed = debts(u.bound.as_deref());
                                let here = own && u.edge == rim;
                                assert_eq!(owed.contains(&Owed::SampledTrace), here, "{owed:?}");
                                assert!(!owed.contains(&Owed::PcurveEdgeGap), "{owed:?}");
                                held += usize::from(here);
                            }
                        }
                        assert_eq!(held, 1);
                    }
                    if face == cap {
                        in_caps += 1;
                    } else {
                        in_wall += 1;
                    }
                }
            }
        }
        assert!(in_caps > 2 && in_wall > 2, "{in_caps} {in_wall}");
    }
}
