// Written for solidcorex. Apache-2.0.
//! Round trips (research 78 LO6): rounds made by `blend`, found by
//! `scx_local::blend::identify` from each of their faces, and taken off by
//! `scx_local::blend::remove` back to the body before blending.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_local::LocalError;
use scx_local::blend::{
    FilletChain, Identified, NotAFillet, Recognised, RoundKind, RunEnds, SmoothRun, identify,
    remove, smooth_run,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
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

/// The angle SolidCraft's Tangent Chain joins edges by.
const JOIN: f64 = 2.0 * PI / 180.0;

fn run_from(body: &Brep, face: FaceId) -> SmoothRun {
    match with_cx(|cx| smooth_run(body, face, JOIN, cx)).unwrap() {
        Recognised::Found(run) => run,
        Recognised::NotRecognised { why } => panic!("{face:?}: {why:?}"),
    }
}

/// The run through every face of `want`: one run, the same from each, exactly `want`.
fn assert_run(body: &Brep, want: &[FaceId]) -> SmoothRun {
    let mut sorted = want.to_vec();
    sorted.sort_unstable();
    let runs: Vec<_> = want.iter().map(|&f| run_from(body, f)).collect();
    for run in &runs {
        assert_eq!(run.faces(), sorted);
        assert_eq!(run, &runs[0]);
    }
    runs[0].clone()
}

#[test]
fn a_smooth_run_ends_at_a_mitre_and_never_turns_onto_a_support() {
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
        let got = assert_run(b, &run);
        assert_eq!(got.closed(), n == 4);
        assert_eq!(got.ends().len(), if n == 1 { 2 } else { 0 });
        if n == 1 {
            let doc = Document::default();
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let settings = Settings::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let seed = run[0];
            let want = smooth_run(b, seed, JOIN, &mut cx).unwrap();
            let work = cx.scratch.charged();
            assert!(work > 0);
            for limit in [0, work - 1, work] {
                let settings = Settings::new().with_budget(limit);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = smooth_run(b, seed, JOIN, &mut cx).unwrap();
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
                smooth_run(b, seed, JOIN, &mut cx),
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

/// The prism of `segs` on `frame`, `height` tall.
fn prism(segs: Vec<Segment>, frame: &Frame, height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(0.0), mm(height)), &doc)
        .unwrap()
        .body
}

/// A side of 10, a second one turned from it by `turn` degrees, and a box corner after both.
fn bent(turn: f64, frame: &Frame) -> Brep {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let at = [
        Point2::new(0., 0.),
        Point2::new(10., 0.),
        Point2::new(10. + 10. * c, 10. * s),
        Point2::new(15., 20.),
        Point2::new(0., 20.),
    ];
    let segs = (0..5).map(|i| Segment::line(at[i], at[(i + 1) % 5]));
    prism(segs.collect(), frame, 4.0)
}

fn tilted() -> Frame {
    Frame::new(
        p(30., -20., 10.),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(0.9, 0.4, 0.1),
    )
    .unwrap()
}

fn twin(body: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(body, &[]).unwrap().body
}

/// `body` turned about a slanted axis and shifted.
fn turned(body: &Brep) -> Brep {
    let doc = Document::default();
    let about = Vec3::new(0.4, -0.7, 0.5);
    let turn = scx_num::math::Affine::rotation(p(3., -20., 7.), about, 1.1).unwrap();
    let mut d = body.edit();
    d.transform(&turn, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// The rounds of two sides that meet at an angle are one run where Tangent Chain picks both
/// their edges for one, and two where it does not: also slanted, on the NURBS copy of the
/// rounded body, that copy turned, and where the copy itself is rounded.
#[test]
fn a_smooth_run_goes_on_where_the_tangent_chain_of_the_edges_does() {
    use scx_bodyq::{ChainAngles, tangent_edge_chain};
    let angles = ChainAngles {
        join: JOIN,
        smooth: 0.5_f64.to_radians(),
        stop_where_creases_close: true,
    };
    for (turn, one) in [
        (0.01, true),
        (0.5, true),
        (1.99, true),
        (2.01, false),
        (5.0, false),
        (10.0, false),
    ] {
        let flat = bent(turn, &Frame::WORLD);
        let (s, c) = fmath::sin_cos(turn.to_radians());
        let edges = vec![
            edge_at(&flat, p(5., 0., 4.)),
            edge_at(&flat, p(10. + 5. * c, 5. * s, 4.)),
        ];
        for (slanted, body) in [(false, flat), (true, bent(turn, &tilted()))] {
            let chain = tangent_edge_chain(
                &body,
                &edges[..1],
                &[],
                angles,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(chain.edges.len(), if one { 2 } else { 1 }, "{turn}");
            let got = rounded(&body, edges.clone(), 1.0);
            let of_net = rounded(&twin(&body), edges.clone(), 1.0);
            let mut cases = vec![
                ("plain", got.done.body.clone(), faces_of(&got)),
                ("on the copy", of_net.done.body.clone(), faces_of(&of_net)),
            ];
            // The copy of the slanted body has nets that run 1e-3 past the
            // rounds' rails, and `identify` takes only a net that ends at
            // its rails for a round, as solidcore does.
            if !slanted {
                let copy = twin(&got.done.body);
                cases.push(("copy, turned", turned(&copy), faces_of(&got)));
                cases.push(("copy", copy, faces_of(&got)));
            }
            for (which, out, faces) in cases {
                assert_eq!(faces.len(), 2, "{turn} {which}");
                if one {
                    let run = assert_run(&out, &faces);
                    assert!(!run.closed());
                    continue;
                }
                for &f in &faces {
                    let run = assert_run(&out, &[f]);
                    let mitre: Vec<_> = run
                        .ends()
                        .iter()
                        .filter_map(|e| match e.why {
                            RunEnds::Turns { angle } => Some((e.to, angle)),
                            _ => None,
                        })
                        .collect();
                    let [(to, angle)] = mitre[..] else {
                        panic!("{turn} {which}: {:?}", run.ends())
                    };
                    assert!(to != f && faces.contains(&to));
                    assert!((angle - turn.to_radians()).abs() < 1e-9, "{turn}: {angle}");
                }
            }
        }
    }
}

/// The rim round of a pin is one closed run: as the one face it is made as, over its own
/// seam, and cut in two halves.
#[test]
fn a_rim_round_is_one_closed_smooth_run_whole_and_in_halves() {
    for frame in [Frame::WORLD, tilted()] {
        let body = made::cylinder(&frame, mm(5.0), mm(4.0), &Document::default())
            .unwrap()
            .body;
        let rim = body
            .edges()
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: scx_curve::Curve::Circle(c), .. }
                    if (c.frame().origin() - frame.origin()).length() > 3.0)
            })
            .unwrap()
            .id();
        let whole = rounded(&body, vec![rim], 1.0).done.body;
        let halves = cut_by(
            &whole,
            Frame::new(frame.origin(), frame.y().as_vec(), frame.z().as_vec()).unwrap(),
        );
        for (body, count) in [(whole, 1), (halves, 2)] {
            let rounds: Vec<FaceId> = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(rounds.len(), count);
            let run = assert_run(&body, &rounds);
            assert!(run.closed());
            assert_eq!(run.owed(), None);
            let copy = twin(&body);
            let run = assert_run(&copy, &rounds);
            assert!(run.closed());
            // a round on a net is read at samples
            let net = |f: &FaceId| matches!(copy.face(*f).unwrap().surface(), Surface::Nurbs(_));
            assert_eq!(run.owed().is_some(), rounds.iter().any(net));
        }
    }
}

/// `body` with every face cut along the plane of `frame`.
fn cut_by(body: &Brep, frame: Frame) -> Brep {
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let plane = Surface::Plane(scx_surface::Plane::new(frame));
    with_cx(|cx| scx_boolean::split_faces(body, &faces, &[scx_boolean::Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

/// A straight round cut in two pieces across its length is one run of both.
#[test]
fn a_round_stored_in_pieces_is_one_smooth_run() {
    let got = rounded(&block(), vec![edge_at(&block(), p(5.0, 0.0, 10.0))], 2.0);
    let across = Frame::new(p(5., 0., 0.), Vec3::new(1., 0., 0.), Vec3::new(0., 1., 0.));
    let cut = cut_by(&got.done.body, across.unwrap());
    let pieces: Vec<FaceId> = cut
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(pieces.len(), 2);
    for b in [cut.clone(), twin(&cut)] {
        assert_eq!(assert_run(&b, &pieces).ends().len(), 2);
    }
}

/// A bore that takes the rails away at one end of the joint leaves the other end to tell by.
/// With both ends gone the answer is that it can't be told, not a run that stops there.
#[test]
fn a_joint_cut_at_both_its_ends_is_undecided() {
    use scx_boolean::{BooleanOp, boolean};
    let bored = |b: &Brep, at: Point3, axis: Vec3, x: Vec3| {
        let frame = Frame::new(at, axis, x).unwrap();
        let bore = made::cylinder(&frame, mm(0.3), mm(40.0), &Document::default())
            .unwrap()
            .body;
        with_cx(|cx| boolean(b, &bore, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let (x, y, z) = (
        Vec3::new(1., 0., 0.),
        Vec3::new(0., 1., 0.),
        Vec3::new(0., 0., 1.),
    );
    for (turn, one) in [(1.0_f64, true), (5.0, false)] {
        let body = bent(turn, &Frame::WORLD);
        let (s, c) = fmath::sin_cos(turn.to_radians());
        let edges = vec![
            edge_at(&body, p(5., 0., 4.)),
            edge_at(&body, p(10. + 5. * c, 5. * s, 4.)),
        ];
        let out = rounded(&body, edges, 1.0).done.body;
        // the joint runs from the top, 1 in from the sides, to the walls 1 down
        let once = bored(&out, p(10., 1., -10.), z, x);
        let twice = bored(&once, p(10., -10., 3.), y, x);
        let rounds = |b: &Brep| -> Vec<FaceId> {
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(1.)))
                .map(scx_brep::Face::id)
                .collect()
        };
        let both = rounds(&once);
        assert_eq!(both.len(), 2);
        if one {
            assert_run(&once, &both);
        } else {
            for &f in &both {
                assert_run(&once, &[f]);
            }
        }
        assert_eq!(rounds(&twice).len(), 2);
        for f in rounds(&twice) {
            assert!(matches!(
                with_cx(|cx| smooth_run(&twice, f, JOIN, cx)).unwrap(),
                Recognised::NotRecognised {
                    why: NotAFillet::TangencyUndecided { .. }
                }
            ));
        }
    }
}

/// `body` with its straight edge `e` run by a quadratic of zero speed at the vertex `at`.
fn stalled(body: &Brep, e: EdgeId, at: scx_brep::VertexId) -> Brep {
    use scx_curve::{Curve, Curve2};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let doc = Document::default();
    let knots = || KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let edge = body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("{e:?} has no curve")
    };
    let first = edge.ends()[0] == at;
    let ends = [interval.min(), interval.max()];
    let over = scx_num::extent1d::Extent1d::new(0., 1.).unwrap();
    let [a, b] = ends.map(|t| {
        let q = curve.point(t);
        [q.x, q.y, q.z]
    });
    let line = NurbsCurve::<3>::new(knots(), vec![a, if first { a } else { b }, b], None);
    let mut d = body.edit();
    d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(line.unwrap())),
        interval: over,
    };
    for f in body.faces() {
        for (l, lp) in f.record().loops.iter().enumerate() {
            for (k, u) in lp.uses.iter().enumerate() {
                let UseGeom::Pcurve { curve, .. } = &u.geom else {
                    continue;
                };
                if u.edge != e {
                    continue;
                }
                let [a, b] = ends.map(|t| {
                    let q = curve.point(t);
                    [q.x, q.y]
                });
                let c = vec![a, if first { a } else { b }, b];
                let c = NurbsCurve::<2>::new(knots(), c, None).unwrap();
                d.face_mut(f.id()).unwrap().loops[l].uses[k].geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c)),
                    interval: over,
                };
            }
        }
    }
    d.finish(&doc).unwrap().0
}

/// A rail that is there but has no direction at the joint is not a rail cut away: where the
/// other end carries on the answer is undecided, and where it turns too far the run ends.
#[test]
fn a_rail_without_a_direction_at_the_joint_is_undecided() {
    for (turn, one) in [(1.0_f64, true), (5.0, false)] {
        let body = bent(turn, &Frame::WORLD);
        let (s, c) = fmath::sin_cos(turn.to_radians());
        let edges = vec![
            edge_at(&body, p(5., 0., 4.)),
            edge_at(&body, p(10. + 5. * c, 5. * s, 4.)),
        ];
        let got = rounded(&body, edges, 1.0);
        let rounds = faces_of(&got);
        // `identify` takes a line alone for an analytic round's rail
        let out = twin(&got.done.body);
        let seam = out
            .edges()
            .find(|e| rounds.iter().all(|&r| e.fins().any(|f| f.face == r)))
            .unwrap();
        let flat = flat_at(&got.done.body, 4.);
        let top = |v: &scx_brep::VertexId| {
            let mut at = out.vertex(*v).unwrap().edges();
            at.any(|e| e.fins().any(|f| f.face == flat))
        };
        let v = seam.ends().into_iter().find(top).unwrap();
        for &r in &rounds {
            let on = |e: &scx_brep::Edge<'_>, f: FaceId| e.fins().any(|x| x.face == f);
            let rail = out
                .vertex(v)
                .unwrap()
                .edges()
                .find(|e| on(e, r) && on(e, flat))
                .unwrap()
                .id();
            let still = stalled(&out, rail, v);
            for &f in &rounds {
                if !one {
                    let run = run_from(&still, f);
                    assert_eq!(run.faces(), [f]);
                    let turns =
                        |e: &scx_local::blend::RunEnd| matches!(e.why, RunEnds::Turns { .. });
                    assert!(run.ends().iter().any(turns));
                    continue;
                }
                let why = NotAFillet::TangencyUndecided { edge: seam.id() };
                assert_eq!(
                    with_cx(|cx| smooth_run(&still, f, JOIN, cx)).unwrap(),
                    Recognised::NotRecognised { why }
                );
            }
        }
    }
}

/// A drop: an arc and its two tangents, which meet in a point. Its rim is one run of three
/// whichever round is picked, and the point's edge is an end from each side.
#[test]
fn a_rim_with_one_corner_is_one_run_that_ends_there_twice() {
    let k = 1.5 * 3.0_f64.sqrt();
    let (tip, up, down) = (
        Point2::new(6., 0.),
        Point2::new(1.5, k),
        Point2::new(1.5, -k),
    );
    let segs = vec![
        Segment::line(tip, up),
        Segment::arc(Point2::new(0., 0.), up, down, Sense::Forward),
        Segment::line(down, tip),
    ];
    let body = prism(segs, &Frame::WORLD, 4.0);
    let flat = body.face(flat_at(&body, 4.)).unwrap();
    let rim = flat.uses().map(|u| u.edge().id()).collect();
    let got = rounded(&body, rim, 0.5);
    let rounds = faces_of(&got);
    assert_eq!(rounds.len(), 3);
    for b in [got.done.body.clone(), twin(&got.done.body)] {
        let run = assert_run(&b, &rounds);
        assert!(!run.closed());
        let [x, y] = run.ends() else {
            panic!("{:?}", run.ends())
        };
        assert_eq!((x.edge, x.from, x.to), (y.edge, y.to, y.from));
        assert!(rounds.contains(&x.to) && x.why == y.why);
        assert!(matches!(x.why, RunEnds::Turns { .. }));
    }
}

/// Two balls joined are two spherical faces side by side: no fillet from either.
#[test]
fn a_sphere_beside_a_sphere_has_no_smooth_run() {
    let ball = |x: f64| {
        let at = Frame::new(p(x, 0., 0.), Vec3::new(0., 0., 1.), Vec3::new(1., 0., 0.));
        made::sphere(&at.unwrap(), mm(5.0), &Document::default())
            .unwrap()
            .body
    };
    let both =
        with_cx(|cx| scx_boolean::boolean(&ball(0.), &ball(4.), scx_boolean::BooleanOp::Union, cx))
            .unwrap()
            .body;
    assert_eq!(both.faces().len(), 2);
    for f in both.faces() {
        assert!(matches!(
            with_cx(|cx| smooth_run(&both, f.id(), JOIN, cx)).unwrap(),
            Recognised::NotRecognised {
                why: NotAFillet::BallOffRound { .. }
            }
        ));
    }
}

/// Every end of a run is named with its reason, and an angle outside the range is refused.
#[test]
fn a_smooth_run_names_why_it_ends() {
    let body = block();
    let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let out = rounded(&body, all, 1.5).done.body;
    for f in out.faces() {
        let ends = match f.surface() {
            Surface::Cylinder(_) => 2,
            Surface::Sphere(_) => 3,
            _ => continue,
        };
        let run = assert_run(&out, &[f.id()]);
        assert_eq!(run.ends().len(), ends);
        assert!(run.ends().iter().all(|e| e.why == RunEnds::Ball));
    }
    let got = rounded(&body, vec![edge_at(&body, p(5.0, 0.0, 10.0))], 2.0);
    let run = assert_run(&got.done.body, &faces_of(&got));
    assert_eq!(run.ends().len(), 2);
    assert!(
        run.ends()
            .iter()
            .all(|e| e.why == RunEnds::NotAFillet(NotAFillet::Kind))
    );
    for join in [0., -1., PI / 2., f64::NAN] {
        assert!(matches!(
            with_cx(|cx| smooth_run(&got.done.body, faces_of(&got)[0], join, cx)),
            Err(LocalError::Refused(scx_local::LocalRefusal::JoinAngle))
        ));
    }
}

/// Rounds whose radii differ by rounding alone are one run; past the zone they are two.
#[test]
fn a_smooth_run_takes_radii_equal_within_the_zone() {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::line(Point2::new(10.0, 0.0), Point2::new(20.0, 0.1)),
        Segment::line(Point2::new(20.0, 0.1), Point2::new(0.0, 10.0)),
        Segment::line(Point2::new(0.0, 10.0), Point2::new(0.0, 0.0)),
    ];
    let body = prism(segs, &Frame::WORLD, 4.0);
    let edges = [
        edge_at(&body, p(5., 0., 4.)),
        edge_at(&body, p(15., 0.05, 4.)),
    ];
    for (more, one) in [(1e-12, true), (1e-3, false)] {
        let asks = [(edges[0], 1.0), (edges[1], 1.0 + more)].map(|(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        });
        let got = with_cx(|cx| blend(&body, &asks, cx)).unwrap();
        let out = &got.done.body;
        let rounds: Vec<FaceId> = faces_of(&got)
            .into_iter()
            .filter(|&f| matches!(out.face(f).unwrap().surface(), Surface::Cylinder(_)))
            .collect();
        assert_eq!(rounds.len(), 2);
        if one {
            assert_run(out, &rounds);
        } else {
            for &f in &rounds {
                let run = assert_run(out, &[f]);
                let other = |e: &&scx_local::blend::RunEnd| e.why == RunEnds::OtherRadius;
                assert_eq!(run.ends().iter().filter(other).count(), 1);
            }
        }
    }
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
