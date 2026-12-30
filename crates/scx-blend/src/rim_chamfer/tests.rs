// Written for solidcorex. Apache-2.0.
//! Synthetic, fully independent rational and polynomial end loops.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::{RimChamfer, RimChamferError};
use scx_algo::executor::Serial;
use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, Origin,
    RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::{budget::Stop, units::Length};
use scx_num::{
    extent1d::Extent1d,
    frame::{
        Frame,
        Sense::{Forward as F, Reversed as R},
    },
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{
    Net, NurbsSurface,
    ParamAxis::{U, V},
};
use scx_surface::{Plane, Surface};

use std::sync::Arc;
type Net3 = NurbsSurface<3>;
fn knots(deg: usize, n: usize) -> KnotVector {
    let mut v = vec![0.];
    for i in 0..=n {
        v.extend(std::iter::repeat_n(i as f64 / n as f64, deg));
    }
    v.push(1.);
    KnotVector::new(deg, v).unwrap()
}

// The two end curves are either clamped cubic spans of a smooth section,
// or rational quadratic quadrants of a circle. In both cases each panel
// owns an interval of a common surface. Neither needs analytic promotion.
fn specimen(cubic: bool, doc: Document) -> Brep {
    let mut xyz = Vec::new();
    let mut wt = Vec::new();
    let mut profile = Vec::new();
    let q = std::f64::consts::FRAC_1_SQRT_2;
    let r = 4.;
    for quarter in 0..4 {
        let local = if cubic {
            vec![(r, 0., 1.), (r, 2., 1.), (2., r, 1.)]
        } else {
            vec![(r, 0., 1.), (r, r, q)]
        };
        for (mut x, mut y, w) in local {
            for _ in 0..quarter {
                (x, y) = (-y, x);
            }
            profile.push((x, y, w));
        }
    }
    profile.push((r, 0., 1.));
    let offsets: &[f64] = if cubic { &[0., 2., -3., 0.] } else { &[0., 0.] };
    for &(x, y, w) in &profile {
        for (j, &d) in offsets.iter().enumerate() {
            xyz.push([x + d, y, 24. * j as f64 / (offsets.len() - 1) as f64]);
            wt.push(w);
        }
    }
    let net = NurbsSurface::new(
        knots(if cubic { 3 } else { 2 }, 4),
        knots(offsets.len() - 1, 1),
        Net::new(profile.len(), offsets.len(), xyz).unwrap(),
        (!cubic).then(|| Net::new(profile.len(), offsets.len(), wt).unwrap()),
    )
    .unwrap();
    solid(&net, if cubic { 4 } else { 2 }, doc).unwrap()
}
fn line(x: f64, y: f64, dx: f64, dy: f64, span: Extent1d) -> UseGeom {
    UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::through(Point2::new(x, y), Point2::new(x + dx, y + dy)).unwrap(),
        ),
        interval: span,
    }
}
fn solid(w: &Net3, count: usize, doc: Document) -> Result<Brep, String> {
    let mut d = Draft::new();
    let reg = d.add_region(true).unwrap();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let inner = d.add_shell(ShellRecord::new(reg)).unwrap();
    let sides = [outer, inner];
    let s = Surface::Nurbs(Arc::new(w.clone()));
    let mut vert = [vec![], vec![]];
    let mut rails = [vec![], vec![]];
    let mut cross = vec![];
    let t = |i: usize| i as f64 / count as f64;
    let span = |i| Extent1d::new(t(i), t(i + 1)).unwrap();
    for (j, vs) in vert.iter_mut().enumerate() {
        let c = w.iso(V, j as f64).unwrap();
        for i in 0..count {
            vs.push(
                d.add_vertex(VertexRecord::new(s.point(Point2::new(t(i), j as f64))))
                    .unwrap(),
            );
        }
        let plane = Plane::new(
            Frame::new(
                Point3::new(0., 0., 24. * j as f64),
                Vec3::new(0., 0., 1.),
                Vec3::new(1., 0., 0.),
            )
            .unwrap(),
        );
        let flat = NurbsCurve::new(
            c.knot_vector().clone(),
            c.points().iter().map(|q| [q[0], q[1]]).collect(),
            c.weights().map(<[_]>::to_vec),
        )
        .unwrap();
        let flat = Curve2::Nurbs(Arc::new(flat));
        let c = Curve::Nurbs(Arc::new(c));
        let mut uses = vec![];
        for i in 0..count {
            let edge = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: c.clone(),
                        interval: span(i),
                    },
                    [vs[i], vs[(i + 1) % count]],
                ))
                .unwrap();
            rails[j].push(edge);
            uses.push(EdgeUse::new(
                edge,
                F,
                UseGeom::Pcurve {
                    curve: flat.clone(),
                    interval: span(i),
                },
            ));
        }
        d.add_face(FaceRecord::new(
            Surface::Plane(plane),
            if j == 0 { [inner, outer] } else { sides },
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    let all = Extent1d::new(0., 1.).unwrap();
    for i in 0..count {
        let c = Curve::Nurbs(Arc::new(w.iso(U, t(i)).unwrap()));
        cross.push(
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: c,
                    interval: all,
                },
                [vert[0][i], vert[1][i]],
            ))
            .unwrap(),
        );
    }
    for i in 0..count {
        let uses = vec![
            EdgeUse::new(rails[0][i], F, line(0., 0., 1., 0., span(i))),
            EdgeUse::new(cross[(i + 1) % count], F, line(t(i + 1), 0., 0., 1., all)),
            EdgeUse::new(rails[1][i], R, line(0., 1., 1., 0., span(i))),
            EdgeUse::new(cross[i], R, line(t(i), 0., 0., 1., all)),
        ];
        d.add_face(FaceRecord::new(
            s.clone(),
            sides,
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    d.finish_checking_all(&doc)
        .map(|p| p.0)
        .map_err(|e| format!("{:?}", e.cause))
}
fn rings(b: &Brep) -> Vec<Vec<EdgeId>> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(|f| f.uses().map(|u| u.edge().id()).collect())
        .collect()
}
#[test]
fn paired_caps_keep_the_source_and_the_second_edit_keeps_the_ids() {
    let doc = Document::default();
    let b = specimen(false, doc);
    let select = rings(&b);
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let mut p = RimChamfer::new(&b, &select, &mut cx).unwrap();
    let d = p
        .apply(&[0.25, 1.].map(Length::from_mm), &Serial, &mut cx)
        .unwrap();
    assert_eq!(d.changes.faces.created.len(), 2);
    assert_eq!(d.changes.edges.removed.len(), 4);
    assert_eq!(d.changes.edges.created.len(), 10);
    assert_eq!(d.changes.vertices.created.len(), 8);
    assert_eq!(d.changes.vertices.removed.len(), 4);
    for ids in &select {
        assert!(
            d.changes
                .faces
                .created
                .iter()
                .any(|(_, orig)| ids.iter().all(|&id| orig.contains(Origin::Edge(id))))
        );
        assert!(ids.iter().all(|&id| d.body.edge(id).is_none()));
    }
    for f in b.faces() {
        assert_eq!(d.body.face(f.id()).unwrap().surface(), f.surface());
    }
    let wide = [5., 1.].map(Length::from_mm);
    assert!(p.apply(&wide, &Serial, &mut cx).is_err());
    let saved = scx_record::encode(&d.body).unwrap();
    assert_eq!(saved, scx_record::encode(p.current()).unwrap());
    // Grow one end after shrinking the other. The old trim intervals
    // are not the domains of the original shared rails.
    let next = [0.5, 0.2].map(Length::from_mm);
    let next_done = p.apply(&next, &Serial, &mut cx).unwrap();
    assert!(next_done.changes.faces.created.is_empty());
    assert!(next_done.changes.faces.removed.is_empty());
    for e in d.body.edges() {
        assert_eq!(next_done.changes.edges.kept(e.id()), vec![e.id()]);
    }
    for v in d.body.vertices() {
        assert_eq!(next_done.changes.vertices.kept(v.id()), vec![v.id()]);
    }
    assert!(matches!(
        p.apply(&next, &Serial, &mut cx),
        Err(RimChamferError::Unchanged)
    ));
}
#[test]
fn cubic_wall_and_interrupted_edits() {
    let doc = Document::default();
    let b = specimen(true, doc);
    let mut select = rings(&b);
    let mut plain = PlainCx::new();
    let first = select[0].clone();
    assert!(RimChamfer::new(&b, &[first.clone(), first], &mut plain.cx(&doc)).is_err());
    select.truncate(1);
    let mut p = RimChamfer::new(&b, &select, &mut plain.cx(&doc)).unwrap();
    let width = [Length::from_mm(0.5)];
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        p.apply(&width, &Serial, &mut plain.cx_stopping(&doc, &stop)),
        Err(RimChamferError::Cancelled)
    ));
    let mut short = PlainCx::with_budget(1);
    assert!(matches!(
        p.apply(&width, &Serial, &mut short.cx(&doc)),
        Err(RimChamferError::Exhausted(_))
    ));
    assert!(
        p.apply(&[Length::from_mm(0.)], &Serial, &mut plain.cx(&doc))
            .is_err()
    );
    assert_eq!(
        scx_record::encode(p.current()).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    let before = plain.charged();
    let d = p.apply(&width, &Serial, &mut plain.cx(&doc)).unwrap();
    assert_eq!(plain.charged() - before, d.report.work);
    assert_eq!(d.changes.faces.created.len(), 1);
    assert_eq!(d.body.faces().len(), b.faces().len() + 1);
    assert_eq!(d.body.edges().len(), b.edges().len() + 5);
    assert_eq!(d.body.vertices().len(), b.vertices().len() + 4);
}

#[test]
fn both_foot_distances_and_unselected_end_are_preserved() {
    let doc = Document::default();
    let b = specimen(false, doc);
    let select = rings(&b);
    let mut plain = PlainCx::new();
    for (width, count) in [(0.8, 1), (0.6, 2)] {
        let rims = &select[..count];
        let mut prepared = RimChamfer::new(&b, rims, &mut plain.cx(&doc)).unwrap();
        let before = plain.charged();
        let result = prepared
            .apply(
                &vec![Length::from_mm(width); count],
                &Serial,
                &mut plain.cx(&doc),
            )
            .unwrap();
        assert_eq!(plain.charged() - before, result.report.work);
        assert_eq!(result.changes.faces.created.len(), count);
        let after = &result.body;
        for f in b.faces() {
            assert_eq!(after.face(f.id()).unwrap().surface(), f.surface());
        }
        let zone = b.resolution().zone().mm();
        for (face, history) in &result.changes.faces.created {
            let from_bottom = history.contains(Origin::Edge(select[0][0]));
            let Surface::Nurbs(net) = after.face(*face).unwrap().surface() else {
                panic!("expected periodic ruled strip");
            };
            // The analytic cylinder gives independent checks of both feet,
            // including the requested width and the sense of each setback.
            for i in 0..127 {
                for v in [0., 0.5, 1.] {
                    let [x, y, z] = net
                        .point([f64::from(i) / 127., v], [scx_nurbs::Approach::Above; 2])
                        .unwrap();
                    let reach = if from_bottom { z } else { 24. - z };
                    assert!((reach - width * (1. - v)).abs() <= zone);
                    assert!(((x * x + y * y).sqrt() - (4. - width * v)).abs() <= zone);
                }
            }
        }
        for &id in select[count..].iter().flatten() {
            let untouched = b.edge(id).unwrap();
            assert_eq!(untouched.geometry(), after.edge(id).unwrap().geometry());
            for v in untouched.ends() {
                assert_eq!(
                    b.vertex(v).unwrap().point(),
                    after.vertex(v).unwrap().point()
                );
            }
        }

        for rim in rims {
            assert!(
                result.changes.faces.created.iter().any(|(_, origins)| {
                    rim.iter().all(|&id| origins.contains(Origin::Edge(id)))
                })
            );
        }
    }
}

#[test]
fn sub_resolution_setbacks_keep_the_last_edit() {
    let doc = Document::default();
    let b = specimen(false, doc);
    let select = rings(&b);
    let mut plain = PlainCx::new();
    let zone = b.resolution().zone();
    let small = Length::from_mm(7.99 * zone.mm());
    assert!(super::resolved(Length::from_mm(8. * zone.mm()), zone.mm()));
    let mut prepared = RimChamfer::new(&b, &select, &mut plain.cx(&doc)).unwrap();
    let valid = Length::from_mm(0.7);
    prepared
        .apply(&[valid; 2], &Serial, &mut plain.cx(&doc))
        .unwrap();
    let before = scx_record::encode(prepared.current()).unwrap();
    assert!(matches!(
        prepared.apply(&[valid, small], &Serial, &mut plain.cx(&doc)),
        Err(RimChamferError::InvalidSelection)
    ));
    assert_eq!(scx_record::encode(prepared.current()).unwrap(), before);
}

#[test]
fn circular_rims_have_the_full_quarter_torus_and_stable_history() {
    use super::{RimFillet, RimFilletError};
    let doc = Document::default();
    let b = specimen(false, doc);
    let mut selected = rings(&b);
    selected[0].reverse();
    let mut plain = PlainCx::new();
    let mut fillet = RimFillet::new(&b, &selected, &mut plain.cx(&doc)).unwrap();
    let mm = Length::from_mm;
    let ask = [0.25, 1.25].map(mm);
    let before = plain.charged();
    let d = fillet.apply(&ask, &Serial, &mut plain.cx(&doc)).unwrap();
    assert_eq!(plain.charged() - before, d.report.work);
    assert_eq!(d.changes.faces.created.len(), 2);
    assert_eq!(d.changes.edges.removed.len(), 4);
    assert_eq!(d.changes.edges.created.len(), 10);
    for f in b.faces() {
        assert_eq!(d.body.face(f.id()).unwrap().surface(), f.surface());
    }
    for (id, origin) in &d.changes.faces.created {
        let bottom = origin.contains(Origin::Edge(selected[0][0]));
        let i = usize::from(!bottom);
        assert!(
            selected[i]
                .iter()
                .all(|e| origin.contains(Origin::Edge(*e)))
        );
        let r = ask[i].mm();
        let Surface::Nurbs(net) = d.body.face(*id).unwrap().surface() else {
            panic!("expected periodic rolling strip");
        };
        assert_eq!(net.period(U), Some(1.));
        assert_eq!(net.degree(V), 2);
        // The circular test wall has radius four. The locus of the
        // centres is a concentric circle of radius 4-r at depth r.
        let limit = b.resolution().net_goal().mm();
        for j in 0..=73 {
            for k in 0..=12 {
                let [x, y, z] = net
                    .point(
                        [f64::from(j) / 73., f64::from(k) / 12.],
                        [scx_nurbs::Approach::Above; 2],
                    )
                    .unwrap();
                let radial = (x * x + y * y).sqrt() - (4. - r);
                let axial = r - if bottom { z } else { 24. - z };
                assert!(radial >= -limit && axial >= -limit);
                assert!(((radial * radial + axial * axial).sqrt() - r).abs() <= limit);
                if k == 0 {
                    assert!(axial.abs() <= limit);
                }
                if k == 12 {
                    assert!(radial.abs() <= limit);
                }
            }
        }
    }
    let saved = scx_record::encode(fillet.current()).unwrap();
    assert!(matches!(
        fillet.apply(&ask, &Serial, &mut plain.cx(&doc)),
        Err(RimFilletError::Unchanged)
    ));
    // A round extending through the axis cannot preserve this topology.
    assert!(
        fillet
            .apply(&[4.1, 1.].map(mm), &Serial, &mut plain.cx(&doc))
            .is_err()
    );
    assert_eq!(saved, scx_record::encode(fillet.current()).unwrap());
    let next = fillet
        .apply(&[1., 0.4].map(mm), &Serial, &mut plain.cx(&doc))
        .unwrap();
    assert!(next.changes.faces.created.is_empty() && next.changes.faces.removed.is_empty());
    for e in d.body.edges() {
        assert_eq!(next.changes.edges.kept(e.id()), vec![e.id()]);
    }
    for v in d.body.vertices() {
        assert_eq!(next.changes.vertices.kept(v.id()), vec![v.id()]);
    }
}

#[test]
fn curved_wall_rounds_require_both_proofs_and_are_schedule_independent() {
    use super::{RimFillet, RimFilletError};
    use scx_algo::executor::{Executor, Scoped};
    struct Partial;
    impl Executor for Partial {
        fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
            for i in 0..n.saturating_sub(1) {
                f(i);
            }
        }
    }
    let doc = Document::default();
    let b = specimen(true, doc);
    let select = rings(&b);
    let mut plain = PlainCx::new();
    for rim in &select {
        let mut parallel =
            RimFillet::new(&b, std::slice::from_ref(rim), &mut plain.cx(&doc)).unwrap();
        let mut serial =
            RimFillet::new(&b, std::slice::from_ref(rim), &mut plain.cx(&doc)).unwrap();
        let width = [Length::from_mm(0.75)];
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            parallel.apply(&width, &Serial, &mut plain.cx_stopping(&doc, &stop)),
            Err(RimFilletError::Cancelled)
        ));
        assert!(matches!(
            parallel.apply(&width, &Serial, &mut PlainCx::with_budget(1).cx(&doc)),
            Err(RimFilletError::Exhausted(_))
        ));
        assert!(
            parallel
                .apply(&width, &Partial, &mut plain.cx(&doc))
                .is_err()
        );
        assert_eq!(
            scx_record::encode(&b).unwrap(),
            scx_record::encode(parallel.current()).unwrap()
        );
        let pool = Scoped::new(core::num::NonZeroUsize::new(3).unwrap());
        let fast = parallel.apply(&width, &pool, &mut plain.cx(&doc)).unwrap();
        let mut finite = PlainCx::with_budget(100_000_000);
        let reference = serial.apply(&width, &Serial, &mut finite.cx(&doc)).unwrap();
        assert_eq!(
            scx_record::encode(&fast.body).unwrap(),
            scx_record::encode(&reference.body).unwrap()
        );
        assert!(
            scx_check::check(&fast.body, &mut plain.cx(&doc), scx_check::Scope::Full)
                .unwrap()
                .is_proved()
        );
    }
}

#[test]
fn previews_keep_stock_history_and_only_release_checked_output() {
    use crate::{RimPreview, RimProfile};
    use scx_algo::executor::{Executor, Scoped};
    struct Miss;
    impl Executor for Miss {
        fn scope(&self, _: usize, run: &(dyn Fn(usize) + Sync)) {
            run(1);
        }
    }
    let doc = Document::default();
    let stock = specimen(false, doc);
    let ends = rings(&stock);
    let pool = Scoped::new(2.try_into().unwrap());
    for kind in [RimProfile::Round, RimProfile::Chamfer] {
        let mut plain = PlainCx::new();
        let mut edit = RimPreview::new(&stock, &ends, kind, &mut plain.cx(&doc)).unwrap();
        let small = [0.25, 1.25].map(Length::from_mm);
        let other = [0.75, 0.4].map(Length::from_mm);
        let before = plain.charged();
        let (first, count) = edit
            .preview_with(&small, &pool, &pool, &mut plain.cx(&doc), |b| {
                b.faces().len()
            })
            .unwrap();
        assert_eq!(first.report.work, plain.charged() - before);
        assert_eq!(count, first.body.faces().len());
        assert_eq!(first.changes.faces.created.len(), 2);
        let changed = edit.preview(&other, &Serial, &mut plain.cx(&doc)).unwrap();
        assert_eq!(changed.changes.faces.created.len(), 2);
        assert!(!changed.body.same_content(&first.body));
        assert!(edit.preview(&[], &pool, &mut plain.cx(&doc)).is_err());
        assert!(
            edit.preview(&small, &pool, &mut PlainCx::with_budget(1).cx(&doc))
                .is_err()
        );
        assert!(
            edit.preview_with(&small, &Serial, &Miss, &mut plain.cx(&doc), |_| true)
                .is_err()
        );
        let stop = Stop::new();
        assert!(matches!(
            edit.preview_with(
                &small,
                &Serial,
                &Serial,
                &mut plain.cx_stopping(&doc, &stop),
                |_| stop.set()
            ),
            Err(RimChamferError::Cancelled)
        ));
        let before = plain.charged();
        let back = edit.preview(&small, &Serial, &mut plain.cx(&doc)).unwrap();
        assert_eq!(back.report.work, plain.charged() - before);
        assert_eq!(back.report.work, first.report.work);
        assert!(back.body.same_content(&first.body));
        assert_eq!(back.changes, first.changes);
        // Finite grants partition the proof budget before the cost of each question is known.
        let mut finite = PlainCx::with_budget(100_000_000);
        let paid = edit.preview(&small, &Serial, &mut finite.cx(&doc)).unwrap();
        assert_eq!(paid.report.work, finite.charged());
        assert!(paid.body.same_content(&first.body));
        let short = &mut PlainCx::with_budget(paid.report.work - 1);
        assert!(edit.preview(&small, &Serial, &mut short.cx(&doc)).is_err());
    }
}
