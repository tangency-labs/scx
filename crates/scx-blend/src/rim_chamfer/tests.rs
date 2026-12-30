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
fn whole_asks_use_the_opt_in_chord_entry_and_identify_every_spine() {
    use crate::{BlendAsk, BlendOptions, Chamfer, MadeBlend, Size, blend_with_rims};
    use scx_surface::blend::{Section, Size as SurfaceSize};
    let doc = Document::default();
    let b = specimen(false, doc);
    let select = rings(&b);
    let mut plain = PlainCx::new();
    for (width, mut edges) in [(0.8, select[0].clone()), (0.6, select.concat())] {
        edges.reverse();
        let distance = Length::from_mm(width);
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Chamfer(Chamfer::Equal(distance)),
            section: Section::Chord,
        };
        let before = plain.charged();
        let result =
            blend_with_rims(&b, &[ask], &BlendOptions::default(), &mut plain.cx(&doc)).unwrap();
        assert_eq!(plain.charged() - before, result.done.report.work);
        assert_eq!(result.made.len(), edges.len());
        assert_eq!(result.done.changes.faces.created.len(), edges.len() / 2);
        let after = &result.done.body;
        for f in b.faces() {
            assert_eq!(after.face(f.id()).unwrap().surface(), f.surface());
        }
        let zone = b.resolution().zone().mm();
        for (face, history) in &result.done.changes.faces.created {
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
        for &id in select.iter().flatten().filter(|id| !edges.contains(id)) {
            let untouched = b.edge(id).unwrap();
            assert_eq!(untouched.geometry(), after.edge(id).unwrap().geometry());
            for v in untouched.ends() {
                assert_eq!(
                    b.vertex(v).unwrap().point(),
                    after.vertex(v).unwrap().point()
                );
            }
        }
        for id in edges {
            let item = result.made.iter().find(|f| f.edge() == id).unwrap();
            assert!(matches!(item.blend(), MadeBlend::RimChamfer { .. }));
            assert_eq!(item.blend().section(), Section::Chord);
            assert_eq!(item.blend().size(), SurfaceSize::Chords([distance; 2]));
            assert!(
                result
                    .done
                    .changes
                    .faces
                    .created
                    .iter()
                    .any(|(face, orig)| *face == item.face() && orig.contains(Origin::Edge(id)))
            );
        }
    }
}

#[test]
fn no_commit_on_overflow_or_cancelled_selection() {
    use crate::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with_rims};
    use scx_surface::blend::Section;
    let doc = Document::default();
    let b = specimen(false, doc);
    let select = rings(&b);
    let mut plain = PlainCx::new();
    let ask = [BlendAsk {
        edges: select[0].clone(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.7))),
        section: Section::Chord,
    }];
    let mut cx = plain.cx(&doc);
    cx.scratch.note_charged(u64::MAX - 1);
    assert!(matches!(
        blend_with_rims(&b, &ask, &BlendOptions::default(), &mut cx),
        Err(InsertError::Exhausted(_))
    ));
    assert_eq!(cx.scratch.charged(), u64::MAX);
    let stop = Stop::new();
    stop.set();
    let mut fresh = PlainCx::new();
    let mut cx = fresh.cx_stopping(&doc, &stop);
    assert!(blend_with_rims(&b, &ask, &BlendOptions::default(), &mut cx).is_err());
    assert_eq!(rings(&b), select);
}

#[test]
fn sub_resolution_setbacks_keep_the_chord_diagnostic_and_the_last_edit() {
    use crate::{
        BlendAsk, BlendOptions, Chamfer, InsertError, PlanError, Size, SizeError, TraceError,
        blend_with_rims,
    };
    use scx_surface::blend::Section;
    let doc = Document::default();
    let b = specimen(false, doc);
    let select = rings(&b);
    let mut plain = PlainCx::new();
    let zone = b.resolution().zone();
    let small = Length::from_mm(7.99 * zone.mm());
    assert!(super::resolved(Length::from_mm(8. * zone.mm()), zone.mm()));
    let ask = BlendAsk {
        edges: select[0].clone(),
        size: Size::Chamfer(Chamfer::Equal(small)),
        section: Section::Chord,
    };
    let err =
        blend_with_rims(&b, &[ask], &BlendOptions::default(), &mut plain.cx(&doc)).unwrap_err();
    assert!(
        matches!(err, InsertError::Plan(PlanError::Trace {
        cause: TraceError::Size {cause: SizeError::BelowResolution{size, zone: z}, ..}, ..
    }) if size == small && z == zone),
        "{err:?}"
    );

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
fn seed_promotion_and_finite_budgets_keep_the_same_periodic_rim() {
    use crate::{BlendAsk, BlendOptions, Chamfer, InsertError, MadeBlend, Size, blend_with_rims};
    use scx_brep::op::Settings;
    use scx_surface::blend::Section;
    let doc = Document::default();
    let b = specimen(false, doc);
    let asks = [BlendAsk {
        edges: rings(&b)[0].clone(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.8))),
        section: Section::Chord,
    }];
    let opts = BlendOptions::default();
    let run = |settings| {
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        cx.settings = &settings;
        let result = blend_with_rims(&b, &asks, &opts, &mut cx).unwrap();
        assert_eq!(cx.scratch.charged(), result.done.report.work);
        assert!(
            result
                .made
                .iter()
                .all(|m| matches!(m.blend(), MadeBlend::RimChamfer { .. }))
        );
        (scx_record::encode(&result.done.body).unwrap(), result.made)
    };
    let default = run(Settings::new());
    assert_eq!(default, run(Settings::new().with_seed(938)));
    assert_eq!(
        default,
        run(Settings::new().with_geometry_promotion_disabled(true))
    );
    let mut finite = PlainCx::with_budget(u64::MAX - 1);
    let made = blend_with_rims(&b, &asks, &opts, &mut finite.cx(&doc)).unwrap();
    assert_eq!(made.done.report.work, finite.charged());
    assert_eq!(
        default,
        (scx_record::encode(&made.done.body).unwrap(), made.made)
    );
    let mut ordinary = PlainCx::new();
    let original = crate::blend_with(&b, &asks, &opts, &mut ordinary.cx(&doc)).unwrap();
    assert!(
        original
            .made
            .iter()
            .all(|m| !matches!(m.blend(), MadeBlend::RimChamfer { .. }))
    );
    let mut short = PlainCx::with_budget(1);
    assert!(matches!(
        blend_with_rims(&b, &asks, &opts, &mut short.cx(&doc)),
        Err(InsertError::Exhausted(_))
    ));
}
