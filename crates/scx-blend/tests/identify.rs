// Written for solidcorex. Apache-2.0.
//! Round trips (research 78 LO6): rounds made by `blend`, found by
//! `scx_local::blend::identify` from each of their faces, and taken off by
//! `scx_local::blend::remove` back to the body before blending.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::LocalError;
use scx_local::blend::{
    FilletChain, Identified, Recognised, RoundKind, identify, remove, smooth_rim_run,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, Size as DefSize, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block() -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&f, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The chain through every face of `faces`: one chain, the same from each, exactly `faces`.
fn one_chain(body: &Brep, faces: &[FaceId]) -> FilletChain {
    let mut want = faces.to_vec();
    want.sort_unstable();
    let mut chain = None;
    for &f in faces {
        let got = match with_cx(|cx| identify(body, f, cx)).unwrap() {
            Recognised::Found(c) => c,
            Recognised::NotRecognised { why } => panic!("{f:?}: {why:?}"),
        };
        assert_eq!(got.faces(), &want[..]);
        if let Some(c) = &chain {
            assert_eq!(&got, c);
        }
        chain = Some(got);
    }
    chain.unwrap()
}

/// The faces `blend` made: its rounds, and its balls (the only spheres on these bodies).
fn faces_of(got: &Blended) -> Vec<FaceId> {
    let body = &got.done.body;
    let mut all: Vec<FaceId> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    all.extend(
        body.faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id),
    );
    all.sort_unstable();
    all.dedup();
    all
}

#[test]
fn a_block_edge_round_is_found_and_removed_back_to_the_block() {
    for r in [0.5, 2.0, 4.5] {
        let body = block();
        let got = rounded(&body, vec![edge_at(&body, p(5.0, 0.0, 10.0))], r);
        let out = &got.done.body;
        let chain = one_chain(out, &faces_of(&got));
        assert_eq!(chain.kinds(), &[RoundKind::Cylinder]);
        assert!(!chain.closed());
        let back = with_cx(|cx| remove(out, &[chain], cx)).unwrap().body;
        solid(&back);
        close(vol(&back), 1000.0);
        assert_eq!(back.faces().len(), 6);
    }
}

#[test]
fn a_cylinder_rim_torus_is_a_closed_ring_removed_back_to_the_cylinder() {
    for r in [0.5, 1.0, 2.0] {
        let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
            .unwrap()
            .body;
        let got = rounded(&body, vec![edge_at(&body, p(-5.0, 0.0, 4.0))], r);
        let out = &got.done.body;
        let chain = one_chain(out, &faces_of(&got));
        assert_eq!(chain.kinds(), &[RoundKind::Torus]);
        assert!(chain.closed());
        let back = with_cx(|cx| remove(out, &[chain], cx)).unwrap().body;
        solid(&back);
        close(vol(&back), PI * 25.0 * 4.0);
        assert_eq!(back.faces().len(), body.faces().len());
    }
}

/// Removal of a chain that closes on itself or runs on past one round (LO14 band closures): the
/// result is a solid with the volume (closed form) and the face count of the body before rounding.
fn removed_back(rounded_body: &Brep, chain: &FilletChain, unrounded: &Brep, volume: f64) {
    let back = with_cx(|cx| remove(rounded_body, core::slice::from_ref(chain), cx))
        .unwrap()
        .body;
    solid(&back);
    close(vol(&back), volume);
    assert_eq!(back.faces().len(), unrounded.faces().len());
}

fn assert_run(body: &Brep, want: &[FaceId]) {
    let mut sorted = want.to_vec();
    sorted.sort_unstable();
    for &face in want {
        let got = with_cx(|cx| smooth_rim_run(body, face, cx)).unwrap();
        assert_eq!(got, Recognised::Found(sorted.clone()));
    }
}

#[test]
fn a_smooth_rim_run_ends_at_a_mitre_and_never_turns_onto_a_support() {
    for n in [1, 4] {
        let cube = block();
        let uprights = [
            p(0., 0., 5.),
            p(0., 10., 5.),
            p(10., 0., 5.),
            p(10., 10., 5.),
        ];
        let edges = uprights[..n].iter().map(|&q| edge_at(&cube, q)).collect();
        let base = rounded(&cube, edges, 3.).done.body;
        let lid = base
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z == 10.))
            .unwrap();
        let rim = rounded(&base, lid.uses().map(|u| u.edge().id()).collect(), 1.);
        let b = &rim.done.body;
        let mut run = Vec::new();
        for id in faces_of(&rim) {
            let f = b.face(id).unwrap();
            // With just the upright at the origin rounded, the two
            // opposite strips each lie entirely in their far half.
            if n == 1
                && (f.uses().all(|u| u.start().point().x > 5.)
                    || f.uses().all(|u| u.start().point().y > 5.))
            {
                assert_run(b, &[id]);
            } else {
                run.push(id);
            }
        }
        assert_eq!(run.len(), if n == 1 { 3 } else { 8 });
        assert_run(b, &run);
        if n == 1 {
            use scx_local::blend::NotAFillet;
            let doc = Document::default();
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let settings = Settings::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let seed = run[0];
            let want = smooth_rim_run(b, seed, &mut cx).unwrap();
            let work = cx.scratch.charged();
            assert!(work > 0);
            for limit in [0, work - 1, work] {
                let settings = Settings::new().with_budget(limit);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = smooth_rim_run(b, seed, &mut cx).unwrap();
                if limit < work {
                    assert!(
                        matches!(
                            got,
                            Recognised::NotRecognised {
                                why: NotAFillet::TangencyUndecided { .. }
                            }
                        ),
                        "{limit} of {work}: {got:?}"
                    );
                } else {
                    assert_eq!(got, want);
                    assert_eq!(cx.scratch.charged(), work);
                }
            }
            stop.set();
            assert!(matches!(
                smooth_rim_run(b, seed, &mut cx),
                Err(LocalError::Stopped)
            ));
        }
        for f in b.faces() {
            if matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(3.)) {
                assert_run(b, &[f.id()]);
            }
        }
    }
}

#[test]
fn the_four_top_rounds_of_a_block_are_one_closed_chain_of_turns_removed_back_to_the_block() {
    let body = block();
    let top = [
        p(5.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
        p(5.0, 10.0, 10.0),
        p(0.0, 5.0, 10.0),
    ]
    .map(|q| edge_at(&body, q));
    let got = rounded(&body, top.to_vec(), 1.0);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    assert_eq!(chain.kinds(), &[RoundKind::Cylinder; 4]);
    for &f in chain.faces() {
        assert_run(out, &[f]);
    }
    assert!(chain.closed());
    removed_back(out, &chain, &body, 1000.0);
}

#[test]
fn a_ball_corner_is_one_chain_from_each_of_its_four_faces() {
    let body = block();
    let corner =
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(&body, q));
    let got = rounded(&body, corner.to_vec(), 1.0);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    let mut kinds = chain.kinds().to_vec();
    kinds.sort_unstable();
    assert_eq!(
        kinds,
        [
            RoundKind::Cylinder,
            RoundKind::Cylinder,
            RoundKind::Cylinder,
            RoundKind::Sphere
        ]
    );
    assert!(!chain.closed());
    // Removed (defeature3 slice 1, PF1239): no band closes the corner; its three planes run
    // on to meet at the block's corner again (the pin's extended-surface rebuild).
    removed_back(out, &chain, &body, 1000.0);
}

/// Row `PF1097`: a tangency left undecided (here by a budget that runs out part way) is
/// never read as "not tangent". At every budget the ball corner is either its whole chain
/// of four, or not recognised as undecided; never a shorter chain that stops at the ball, as
/// it did when the ball's undecided edge read as off its round. The scan holds budgets that
/// run out at the ball's edges (seen below).
#[test]
fn a_ball_corner_is_never_a_shorter_chain_when_a_tangency_is_undecided() {
    use scx_local::blend::NotAFillet;
    let body = block();
    let corner =
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(&body, q));
    let got = rounded(&body, corner.to_vec(), 1.0);
    let out = &got.done.body;
    let all = faces_of(&got);
    let ball = out
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .unwrap();
    let ball_edges: Vec<EdgeId> = out
        .face(ball)
        .unwrap()
        .uses()
        .map(|u| u.record().edge)
        .collect();
    let seed = *all.iter().find(|&&f| f != ball).unwrap();
    let (mut undecided_at_ball, mut whole) = (0, 0);
    let mut limit = 1u64;
    while limit < 1 << 24 {
        let d = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        match identify(out, seed, &mut cx) {
            Ok(Recognised::Found(c)) => {
                assert_eq!(c.faces(), &all[..], "budget {limit}: a shorter chain");
                whole += 1;
            }
            Ok(Recognised::NotRecognised {
                why: NotAFillet::TangencyUndecided { edge },
            }) => {
                undecided_at_ball += usize::from(ball_edges.contains(&edge));
            }
            Ok(Recognised::NotRecognised { why }) => panic!("budget {limit}: {why:?}"),
            Err(e) => panic!("budget {limit}: {e:?}"),
        }
        limit = limit + 1 + limit / 16;
    }
    assert!(
        undecided_at_ball > 0 && whole > 0,
        "{undecided_at_ball} {whole}"
    );
}

#[test]
fn every_edge_of_a_block_rounded_is_one_closed_chain_of_twenty() {
    let body = block();
    let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let got = rounded(&body, all, 1.5);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    assert_eq!(chain.faces().len(), 12 + 8);
    assert!(chain.closed());
}

#[test]
fn a_tangent_line_and_arc_round_is_one_chain_of_two_removed_back_to_the_extrusion() {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body;
    let k = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let edges = vec![
        edge_at(&body, p(5.0, 0.0, 4.0)),
        edge_at(&body, p(10.0 + k, 5.0 - k, 4.0)),
    ];
    let got = rounded(&body, edges, 1.0);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    let mut kinds = chain.kinds().to_vec();
    kinds.sort_unstable();
    assert_eq!(kinds, [RoundKind::Cylinder, RoundKind::Torus]);
    assert_run(out, chain.faces());
    assert!(!chain.closed());
    // Area: the 10 x 5 rectangle plus the quarter disc of radius 5; height 4.
    removed_back(out, &chain, &body, 4.0 * (50.0 + 25.0 * PI / 4.0));
}

/// A section `BL4` has no exact class for: the face carries its definition.
fn g2() -> Section {
    Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    }
}

#[test]
fn a_circular_block_round_is_certified_and_its_definition_is_the_face() {
    for r in [0.5, 2.0] {
        let body = block();
        let got = rounded(&body, vec![edge_at(&body, p(5.0, 0.0, 10.0))], r);
        let out = &got.done.body;
        let chain = one_chain(out, &faces_of(&got));
        assert_eq!(chain.how(), Identified::Certified);
        let def = chain.definitions()[0].as_ref().unwrap();
        assert_eq!(*def.size(), DefSize::Constant(mm(r)));
        assert_eq!(def.section(), Section::Circle);
        let (Surface::Cylinder(x), Surface::Cylinder(y)) = (
            def.exact().unwrap().surface(),
            out.face(chain.faces()[0]).unwrap().surface().clone(),
        ) else {
            panic!()
        };
        close(x.radius().mm(), r);
        assert!(
            x.frame()
                .z()
                .as_vec()
                .cross(y.frame().z().as_vec())
                .length()
                < 1e-12
        );
        let off = y.frame().origin() - x.frame().origin();
        let z = y.frame().z().as_vec();
        assert!((off - z * off.dot(z)).length() < 1e-12);
    }
}

#[test]
fn a_g2_block_round_is_read_from_its_stored_definition_and_round_trips() {
    // The G2 round of radius 2 on the top front edge: its face carries the definition. Taken
    // off, the block comes back (1000); blended again with the definition read, the rounded
    // volume comes back.
    let body = block();
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(5.0, 0.0, 10.0))],
        size: Size::Radius(mm(2.0)),
        section: g2(),
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx)).unwrap();
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    assert_eq!(chain.kinds(), &[RoundKind::Blend]);
    assert_eq!(chain.how(), Identified::Stored);
    assert!(!chain.closed());
    let def = chain.definitions()[0].clone().unwrap();
    assert_eq!(def.section(), g2());
    assert_eq!(*def.size(), DefSize::Constant(mm(2.0)));
    let back = with_cx(|cx| remove(out, core::slice::from_ref(&chain), cx))
        .unwrap()
        .body;
    solid(&back);
    close(vol(&back), 1000.0);
    assert_eq!(back.faces().len(), 6);
    let DefSize::Constant(radius) = *def.size() else {
        panic!()
    };
    let again = BlendAsk {
        edges: vec![edge_at(&back, p(5.0, 0.0, 10.0))],
        size: Size::Radius(radius),
        section: def.section(),
    };
    let re = with_cx(|cx| blend(&back, &[again], cx)).unwrap();
    let (a, b) = (vol(out), vol(&re.done.body));
    assert!((a - b).abs() <= 1e-9 * a, "{a} != {b}");
}

#[test]
fn a_moved_g2_round_is_still_read_from_its_stored_definition() {
    // The G2-rounded block moved: the net carries the move as its `place`, its supports
    // moved with it; the round is still read from its definition and taken off back to the
    // block's volume. (Turned about an oblique axis it is read the same, but `LO5`'s
    // axis-aligned box check refuses the removal: research 80 "BL19 as built", Open.)
    let body = block();
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(5.0, 0.0, 10.0))],
        size: Size::Radius(mm(2.0)),
        section: g2(),
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx)).unwrap();
    let round = faces_of(&got)[0];
    let doc = Document::default();
    let turn = scx_num::math::Affine::translation(Vec3::new(3.0, -2.0, 7.5));
    let mut d = got.done.body.edit();
    d.transform(&turn, &doc).unwrap();
    let moved = d.finish(&doc).unwrap().0;
    let Surface::Procedural(net) = moved.face(round).unwrap().surface() else {
        panic!()
    };
    let scx_surface::Definition::Blend(b) = net.definition() else {
        panic!()
    };
    assert_ne!(*b.place(), scx_num::math::Affine::IDENTITY);
    let chain = one_chain(&moved, &[round]);
    assert_eq!(chain.how(), Identified::Stored);
    let back = with_cx(|cx| remove(&moved, core::slice::from_ref(&chain), cx))
        .unwrap()
        .body;
    solid(&back);
    close(vol(&back), 1000.0);
}

/// The plane face of `body` at height `z` (a block's top or bottom).
fn flat_at(body: &Brep, z: f64) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(q) => {
                q.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12
                    && (q.frame().origin().z - z).abs() < 1e-12
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

#[test]
fn moving_a_support_of_a_stored_g2_round_is_refused_naming_the_round() {
    // LO11n: `touches_blend` reads a procedural round through BL19's stored path (no proof):
    // raising the top, one of its supports, would tear it. Lowering the bottom, which the
    // round does not touch, is the rounded block 1 taller: V + 100.
    let body = block();
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(5.0, 0.0, 10.0))],
        size: Size::Radius(mm(2.0)),
        section: g2(),
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx)).unwrap();
    let out = &got.done.body;
    let round = faces_of(&got);
    assert_eq!(round.len(), 1);
    assert!(matches!(
        out.face(round[0]).unwrap().surface(),
        Surface::Procedural(_)
    ));
    let top = flat_at(out, 10.0);
    let up = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, 1.0));
    let r = with_cx(|cx| scx_local::move_faces(out, &[top], up, cx));
    assert!(
        matches!(
            &r,
            Err(LocalError::Refused(scx_local::LocalRefusal::Move(
                scx_local::MoveRefusal::TouchesBlend { faces }
            ))) if faces == &round
        ),
        "{:?}",
        r.map(|d| d.report.work)
    );
    let bottom = flat_at(out, 0.0);
    let down = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, -1.0));
    let moved = with_cx(|cx| scx_local::move_faces(out, &[bottom], down, cx)).unwrap();
    solid(&moved.body);
    let (a, b) = (vol(out) + 100.0, vol(&moved.body));
    assert!((a - b).abs() <= 1e-9 * a, "{a} != {b}");
}
