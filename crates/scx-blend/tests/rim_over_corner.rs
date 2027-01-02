// Written for solidcorex. Apache-2.0.
//! Picking a corner with the arc of its old round gives the same
//! section as rounding the corner before the rim.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend, blend_with};
use scx_brep::{
    Brep, Document, EdgeId,
    op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind},
};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::{
    budget::{Budget, Stop},
    cert::Proofs,
    frame::Frame,
    units::Length,
    vector2d::Point2,
    vector3d::Point3,
};
use scx_planar::{Region, Segment};
use scx_surface::{Surface, blend::Section};
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}
fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    blend(
        b,
        &[ask(edges, r)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .done
    .body
}
fn edge(b: &Brep, a: Point3, c: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let p = e.start().point();
            let q = e.end().point();
            (p.distance(a) < 1e-7 && q.distance(c) < 1e-7)
                || (p.distance(c) < 1e-7 && q.distance(a) < 1e-7)
        })
        .unwrap()
        .id()
}
fn top(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            (e.start().point().z - 20.).abs() < 1e-6 && (e.end().point().z - 20.).abs() < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
fn check(b: &Brep, expected: &Brep) {
    assert_eq!(b.faces().len(), expected.faces().len());
    assert!((vol(b) - vol(expected)).abs() < 1e-7);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let proof = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(proof.is_clean() && proof.class == scx_check::Class::Solid);
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
}

#[test]
fn lower_edges_and_the_opposite_corner_survive_a_saved_round() {
    let p = Point3::new;
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
        .unwrap()
        .body;
    let r = 4.7;
    let rim = round(&b, top(&b), r);
    let start = p(0., 0., 0.);
    let picks = |b: &Brep, z, mask| {
        let mut edges = vec![edge(b, start, p(0., 0., z))];
        if mask & 1 != 0 {
            edges.push(edge(b, start, p(20., 0., 0.)));
        }
        if mask & 2 != 0 {
            edges.push(edge(b, start, p(0., 20., 0.)));
        }
        edges
    };
    let arc = edge(&rim, p(0., 0., 20. - r), p(r, r, 20.));
    for mask in 0..4 {
        let mut edges = picks(&rim, 20. - r, mask);
        edges.push(arc);
        let got = blend(&rim, &[ask(edges, 8.)], cx).unwrap();
        let raw = round(&b, picks(&b, 20., mask), 8.);
        let expected = round(&raw, top(&raw), r);
        check(&got.done.body, &expected);
        assert!(got.made.iter().any(|m| m.edge() == arc));
        assert!(
            got.made
                .iter()
                .all(|m| got.done.body.face(m.face()).is_some() && rim.edge(m.edge()).is_some())
        );
        if mask != 0 {
            continue;
        }
        let saved = scx_record::encode(&got.done.body).unwrap();
        let read = scx_record::decode(&saved, &d, scx_record::Limits::default()).unwrap();
        let bottom = p(20., 20., 0.);
        let end = p(20., 20., 20. - r);
        let next = round(
            &read,
            vec![
                edge(&read, bottom, end),
                edge(&read, end, p(20. - r, 20. - r, 20.)),
            ],
            12.,
        );
        let pair = round(&raw, vec![edge(&raw, bottom, p(20., 20., 20.))], 12.);
        check(&next, &round(&pair, top(&pair), r));
    }
}

fn channel() -> Brep {
    let outline = [
        (0., 0.),
        (72., 0.),
        (72., 48.),
        (48., 48.),
        (48., 24.),
        (24., 24.),
        (24., 48.),
        (0., 48.),
    ];
    let point = |&(x, y)| Point2::new(x, y);
    let edges = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(point(a), point(b)))
        .collect();
    let d = Document::default();
    let section = Region::new(edges, vec![], d.resolution()).unwrap();
    extrude(
        &section,
        &Frame::WORLD,
        Span::new(mm(0.), mm(20.)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

#[test]
fn two_reentrant_corners_have_no_flat_ledge() {
    let p = Point3::new;
    let b = channel();
    let rim = round(&b, top(&b), 2.);
    let mut picks = Vec::new();
    let mut verticals = Vec::new();
    for (x, sign) in [(24., -1.), (48., 1.)] {
        let foot = p(x, 24., 0.);
        let end = p(x, 24., 18.);
        verticals.push(edge(&b, foot, p(x, 24., 20.)));
        picks.extend([
            edge(&rim, foot, end),
            edge(&rim, end, p(x, 22., 20.)),
            edge(&rim, end, p(x + sign * 2., 24., 20.)),
        ]);
    }
    let raw = round(&b, verticals, 6.);
    let got = round(&rim, picks, 6.);
    check(&got, &round(&raw, top(&raw), 2.));
    assert_eq!(
        got.faces()
            .filter(|f| matches!(f.surface(),Surface::Torus(t) if (t.major().mm()-8.).abs()<1e-7))
            .count(),
        2
    );
}

/// Leave the opposite corner of the channel alone, including its
/// mitre. The inner rail remains regular on both sides of R = r.
#[test]
fn a_single_inside_corner_keeps_the_other_turn() {
    let b = channel();
    let p = Point3::new;
    let foot = p(24., 24., 0.);
    let end = p(24., 24., 18.);
    for turn in [TurnChoice::Mitre, TurnChoice::Auto] {
        let options = BlendOptions {
            turn,
            ..Default::default()
        };
        let roll = |body: &Brep, edges: Vec<EdgeId>, size| {
            blend_with(
                body,
                &[ask(edges, size)],
                &options,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .done
            .body
        };
        let rim = roll(&b, top(&b), 2.);
        let mut picks = vec![edge(&rim, foot, end)];
        picks.extend(
            rim.edges()
                .filter(|e| {
                    let at = e.start().point().distance(end) < 1e-7
                        || e.end().point().distance(end) < 1e-7;
                    at && e.start().point().z.max(e.end().point().z) > 19.
                })
                .map(scx_brep::Edge::id),
        );
        assert!(picks.len() >= 2);
        for size in [1., 2., 6.] {
            let raw = roll(&b, vec![edge(&b, foot, p(24., 24., 20.))], size);
            let expected = roll(&raw, top(&raw), 2.);
            for pick in [TurnChoice::Mitre, TurnChoice::Auto, TurnChoice::Swept] {
                let opts = BlendOptions {
                    turn: pick,
                    ..Default::default()
                };
                let made = blend_with(
                    &rim,
                    &[ask(picks.clone(), size)],
                    &opts,
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .done
                .body;
                check(&made, &expected);
                assert!(made.faces().any(
                    |f| matches!(f.surface(), Surface::Torus(t) if (t.major().mm()-size-2.).abs()<1e-7)
                ));
            }
        }
    }
}

/// The two cap arcs of a picked upright belong to different rims.
/// Rebuilding only one either blocks a larger radius or leaves a ledge.
#[test]
fn round_between_two_rims_keeps_each_cap_and_its_arc() {
    let b = channel();
    let p = Point3::new;
    let d = Document::default();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..Default::default()
    };
    let roll = |b: &Brep, asks: &[BlendAsk]| {
        blend_with(b, asks, &opts, &mut PlainCx::new().cx(&d)).unwrap()
    };
    for bottom in [2., 1.] {
        let rims = |b: &Brep| {
            let lower = b
                .edges()
                .filter(|e| e.start().point().z.abs() < 1e-6 && e.end().point().z.abs() < 1e-6)
                .map(scx_brep::Edge::id)
                .collect();
            roll(b, &[ask(top(b), 2.), ask(lower, bottom)]).done.body
        };
        let rim = rims(&b);
        for mask in [1, 2, 3] {
            let mut raw = Vec::new();
            let mut picks = Vec::new();
            for (bit, x, y, sign) in [(1, 0., 0., 1.), (2, 24., 24., -1.)] {
                if bit & mask == 0 {
                    continue;
                }
                let low = p(x, y, bottom);
                let high = p(x, y, 18.);
                raw.push(edge(&b, p(x, y, 0.), p(x, y, 20.)));
                picks.extend([
                    edge(&rim, high, p(x + sign * 2., y + sign * 2., 20.)),
                    edge(&rim, low, high),
                    edge(&rim, low, p(x + sign * bottom, y + sign * bottom, 0.)),
                ]);
            }
            let sharp = roll(&b, &[ask(raw, 6.)]).done.body;
            let made = roll(&rim, &[ask(picks.clone(), 6.)]);
            check(&made.done.body, &rims(&sharp));
            if mask != 3 {
                // Three added rounds and their eight immediate neighbours.
                let delta = made.done.body.changed_since(&rim).unwrap();
                assert_eq!(delta.faces.len(), 11);
                for f in rim.faces().filter(|f| !delta.faces.contains(&f.id())) {
                    assert!(std::ptr::eq(
                        f.record(),
                        made.done.body.face(f.id()).unwrap().record()
                    ));
                }
            }
            assert!(made.made.iter().all(|m| m.ask() == 0));
            for id in picks {
                assert!(
                    made.made
                        .iter()
                        .any(|m| m.edge() == id && made.done.body.face(m.face()).is_some()),
                    "missing {id:?}"
                );
            }
            for (bit, sign) in [(1, -1.), (2, 1.)] {
                for (z, r) in [(18., 2.), (bottom, bottom)] {
                    let count = made
                        .done
                        .body
                        .faces()
                        .filter(|f| {
                            matches!(f.surface(),
                        Surface::Torus(t) if (t.frame().origin().z-z).abs()<1e-7
                            && (t.major().mm()-6.-sign*r).abs()<1e-7
                            && (t.minor().mm()-r).abs()<1e-7)
                        })
                        .count();
                    assert_eq!(count, usize::from(mask & bit != 0));
                }
            }
        }
    }
}

#[test]
fn between_unequal_radii_the_larger_rim_stays_in_the_first_pass() {
    let b = scx_make::block(
        &Frame::WORLD,
        [mm(20.); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let low = |b: &Brep| {
        b.edges()
            .filter(|e| e.start().point().z.abs() < 1e-7 && e.end().point().z.abs() < 1e-7)
            .map(scx_brep::Edge::id)
            .collect()
    };
    let upper = round(&b, top(&b), 2.);
    let both = round(&upper, low(&upper), 1.);
    let p = Point3::new;
    let a = p(0., 0., 18.);
    let c = p(0., 0., 1.);
    let high = p(2., 2., 20.);
    for r in [1.5, 2.] {
        let first = round(
            &upper,
            vec![edge(&upper, p(0., 0., 0.), a), edge(&upper, a, high)],
            r,
        );
        let got = round(
            &both,
            vec![
                edge(&both, c, a),
                edge(&both, a, high),
                edge(&both, c, p(1., 1., 0.)),
            ],
            r,
        );
        check(&got, &round(&first, low(&first), 1.));
    }
}

/// The upper rim is complete, the lower one is interrupted. The
/// ordinary construction must share its allowance with recognition.
#[test]
fn an_interrupted_second_rim_keeps_the_first_proof_in_the_budget() {
    let b = channel();
    let d = Document::default();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..Default::default()
    };
    let roll = |b: &Brep, edges| {
        blend_with(b, &[ask(edges, 2.)], &opts, &mut PlainCx::new().cx(&d))
            .unwrap()
            .done
            .body
    };
    let upper = roll(&b, top(&b));
    let lower = upper
        .edges()
        .filter(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            a.z.abs() < 1e-7 && b.z.abs() < 1e-7 && (a.y.abs() > 1e-6 || b.y.abs() > 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let rim = roll(&upper, lower);
    let p = Point3::new;
    let (a, b) = (p(24., 24., 2.), p(24., 24., 18.));
    let request = [ask(
        vec![
            edge(&rim, a, b),
            edge(&rim, a, p(22., 22., 0.)),
            edge(&rim, b, p(22., 22., 20.)),
        ],
        2.,
    )];
    // the blend alone: the read after it for cut edges refuses nothing (row PF6853)
    let run = |pc: &mut PlainCx| scx_blend::blend_step(&rim, &request, &opts, &mut pc.cx(&d));
    let mut pc = PlainCx::new();
    let cost = run(&mut pc).unwrap().done.report.work;
    assert_eq!(cost, pc.charged());
    assert!(cost > 0);
    assert!(run(&mut PlainCx::with_budget(cost)).is_ok());
    // The unlimited run need not be the cheapest successful run.
    // Even when a smaller allowance suffices, it covers both stages.
    let mut limited = PlainCx::with_budget(cost - 1);
    match run(&mut limited) {
        Ok(made) => {
            assert_eq!(made.done.report.work, limited.charged());
            assert!(limited.charged() < cost);
        }
        Err(scx_blend::InsertError::Exhausted(_)) => {}
        Err(other) => panic!("unexpected failure on a smaller allowance: {other:?}"),
    }
    assert!(matches!(
        run(&mut PlainCx::with_budget(0)),
        Err(scx_blend::InsertError::Exhausted(_))
    ));
}

#[test]
fn round_the_upright_and_both_landing_rails_in_one_request() {
    use scx_num::vector3d::Vec3;
    let p = Point3::new;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let upper = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
        .unwrap()
        .body;
    for z in [5., 0.] {
        let frame = Frame::new(p(5., 6., z - 20.), Vec3::Z, Vec3::X).unwrap();
        let base = scx_make::block(&frame, [mm(20.); 3], cx).unwrap().body;
        let b = scx_boolean::boolean(&base, &upper, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        let rim = round(&b, top(&b), 2.);
        let foot = p(20., 20., z);
        let tip = p(20., 20., 18.);
        let left = p(5., 20., z);
        let right = p(20., 6., z);
        let mut picks = vec![edge(&rim, foot, tip), edge(&rim, tip, p(18., 18., 20.))];
        let upright = round(&b, vec![edge(&b, foot, p(20., 20., 20.))], 3.);
        let local = round(&rim, picks.clone(), 3.);
        check(&local, &round(&upright, top(&upright), 2.));
        assert!(local.changed_since(&rim).unwrap().faces.len() <= 8);
        picks.extend([edge(&rim, foot, left), edge(&rim, foot, right)]);
        let sharp = vec![
            edge(&b, foot, p(20., 20., 20.)),
            edge(&b, foot, left),
            edge(&b, foot, right),
        ];
        for r in [1.9, 2., 2.5, 3., 4.] {
            let lower = round(&b, sharp.clone(), r);
            let result = blend(&rim, &[ask(picks.clone(), r)], cx).unwrap();
            let body = &result.done.body;
            // The ball rolls round the upright's round at the foot: the
            // ring torus of tube r whose circle runs 2 r from the upright
            // round's axis, r over the floor. (The rail that runs on past
            // the foot once made it the pin's patch, a net with the same
            // four vertices whose sections are not the ball's; PF6656.)
            // and the closed form: the two blocks, the upright's round over
            // the base, the round along each rail and turned about its axis
            let quarter = std::f64::consts::FRAC_PI_4;
            let cut = r * r * (1. - quarter);
            let blocks = 16_000. - 15. * 14. * z;
            let turned = 2. * quarter * (cut * r + r * r * r * (5. / 6. - quarter));
            let truth = blocks - cut * (20. - z) + cut * (15. + 14. - 2. * r) + turned;
            let got = vol(&lower);
            assert!((got - truth).abs() < 1e-6, "z {z} r {r}: {got} vs {truth}");
            let axis = p(20. - r, 20. - r, z + r);
            for part in [body, &lower] {
                let at_foot = part
                    .faces()
                    .filter(|f| {
                        matches!(f.surface(), Surface::Torus(t)
                            if (t.minor().mm() - r).abs() < 1e-9
                                && (t.major().mm() - 2. * r).abs() < 1e-9
                                && t.frame().origin().distance(axis) < 1e-9)
                    })
                    .count();
                assert_eq!(at_foot, 1, "z {z} r {r}");
            }
            if r >= 2. {
                check(body, &round(&lower, top(&lower), 2.));
            } else {
                // Below the rim radius the original top stays in
                // the ask. Check this order directly.
                let proof = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
                assert!(proof.is_clean() && proof.class == scx_check::Class::Solid);
                scx_check::contract(body, cx, scx_check::Contacts::Manifold).unwrap();
            }
            assert!(
                result
                    .made
                    .iter()
                    .all(|m| rim.edge(m.edge()).is_some() && body.face(m.face()).is_some())
            );
        }
    }
}

#[test]
fn a_local_corner_preserves_the_other_loops_of_a_perforated_cap() {
    use scx_num::frame::Sense;
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let point = Point2::new;
    let outline = [
        point(0., 0.),
        point(72., 0.),
        point(72., 72.),
        point(0., 72.),
    ];
    let outer = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let holes = (0..100)
        .map(|i| {
            let p = point(9. + 6. * f64::from(i % 10), 9. + 6. * f64::from(i / 10));
            vec![Segment::circle(p, 1., Sense::Reversed)]
        })
        .collect();
    let region = Region::new(outer, holes, d.resolution()).unwrap();
    let b = extrude(&region, &Frame::WORLD, Span::new(mm(0.), mm(20.)), cx)
        .unwrap()
        .body;
    let outer = |b: &Brep| {
        top(b)
            .into_iter()
            .filter(|&id| {
                let e = b.edge(id).unwrap();
                e.start().point().distance(e.end().point()) > 1e-6
            })
            .collect()
    };
    let rim = round(&b, outer(&b), 2.);
    let p = Point3::new;
    let a = p(0., 0., 0.);
    let z = p(0., 0., 18.);
    let result = round(
        &rim,
        vec![edge(&rim, a, z), edge(&rim, z, p(2., 2., 20.))],
        4.,
    );
    let sharp = round(&b, vec![edge(&b, a, p(0., 0., 20.))], 4.);
    check(&result, &round(&sharp, outer(&sharp), 2.));
    assert_eq!(result.changed_since(&rim).unwrap().faces.len(), 8);
}

/// A corner by `r`, picked with its arcs, with the proofs taken by samples. The roll on the
/// corner cut out owes some then: they are told of the result, and it is the body the proved
/// call builds.
fn sampled_as_proved(case: &str, rim: &Brep, picks: &[EdgeId], r: f64) {
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..Default::default()
    };
    let d = Document::default();
    let run = |proofs| {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(rim, &[ask(picks.to_vec(), r)], &opts, &mut cx)
            .unwrap_or_else(|e| panic!("{case} by {r}, {proofs:?}: {e:?}"))
            .done
    };
    let proved = run(Proofs::Prove);
    assert!(
        proved.report.is_clean(),
        "{case} by {r}: {:?}",
        proved.report
    );
    let sampled = run(Proofs::Sample);
    check(&sampled.body, &proved.body);
    let said = &sampled.report;
    assert!(!said.warnings.is_empty(), "{case} by {r}");
    assert!(
        said.skipped.is_empty()
            && said.raised.is_empty()
            && said.warnings.iter().all(|w| matches!(
                w.kind,
                WarningKind::Decided { .. } | WarningKind::Sampled { .. }
            )),
        "{case} by {r}: {said:?}"
    );
}

#[test]
fn a_corner_builds_alike_with_proofs_taken_by_samples() {
    let p = Point3::new;
    let d = Document::default();
    let cube = scx_make::block(&Frame::WORLD, [mm(20.); 3], &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let mitred = |b: &Brep, edges, r| {
        let opts = BlendOptions {
            turn: TurnChoice::Mitre,
            ..Default::default()
        };
        blend_with(b, &[ask(edges, r)], &opts, &mut PlainCx::new().cx(&d))
            .unwrap()
            .done
            .body
    };
    // outside corners, larger than the rim's round
    let rim = mitred(&cube, top(&cube), 2.);
    let picks = [
        edge(&rim, p(0., 0., 0.), p(0., 0., 18.)),
        edge(&rim, p(0., 0., 18.), p(2., 2., 20.)),
    ];
    for r in [3., 8.] {
        sampled_as_proved("a cube's corner", &rim, &picks, r);
    }
    // an inside corner of a channel, and an outside one, on one rim and between two
    let b = channel();
    let upper = mitred(&b, top(&b), 2.);
    let low = |b: &Brep| {
        b.edges()
            .filter(|e| e.start().point().z.abs() < 1e-6 && e.end().point().z.abs() < 1e-6)
            .map(scx_brep::Edge::id)
            .collect::<Vec<_>>()
    };
    let both = mitred(&upper, low(&upper), 1.);
    for (case, at, s, least) in [("inside", 24., -1., 2.), ("outside", 0., 1., 3.)] {
        let q = |o: f64, z| p(at + s * o, at + s * o, z);
        let one = [
            edge(&upper, q(0., 0.), q(0., 18.)),
            edge(&upper, q(0., 18.), q(2., 20.)),
        ];
        let two = [
            edge(&both, q(0., 1.), q(0., 18.)),
            edge(&both, q(0., 18.), q(2., 20.)),
            edge(&both, q(0., 1.), q(1., 0.)),
        ];
        for r in [least, 6.] {
            sampled_as_proved(&format!("{case}, one rim"), &upper, &one, r);
            sampled_as_proved(&format!("{case}, two rims"), &both, &two, r);
        }
    }
}
