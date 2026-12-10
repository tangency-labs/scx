// Written for solidcorex. Apache-2.0.
//! Solidcore #18823 (PR #18833), row `PF106`: a chamfer whose section changes along its
//! tangent chain, asked together with a chamfer beside it on the same wall.
//!
//! A 20 mm block's front half slopes at 45 degrees, a groove runs down the slope, both its
//! edges rounded 1 mm, and a slot slanted 65 degrees in plan cuts the slope, the round and
//! the groove. The slot's inner wall meets the three along one tangent chain. A window
//! 0.2 wide, 0.5 tall and 1 deep is cut into that wall, and the chain and the window's top
//! edge are chamfered 0.4 in one call. Where the two bands on the wall are apart the body is
//! made; where they overlap, by 0.004 or by only 0.0008, the call is refused.
//!
//! The volumes are worked out by hand and by quadrature, with no kernel output: the part
//! without the window 4962.01269; the window 0.1; the chain's chamfer 0.44378, the material
//! beyond the chord between the feet, its offset `0.4 tan(36.306 deg)` off the wall and off
//! the slope, the round and the groove in turn, integrated on a 0.005 grid; the window's
//! chamfer `0.4^2 / 2 * 0.2 = 0.016`. The whole is within 0.003.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chain, Chamfer, InsertError, Size, TraceEnd, TurnChoice, blend_with,
    trace_across_seams,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The polygon `ps` in the plane at `o` spanned by `x` and `z * x`, extruded along `z`.
fn extruded(ps: &[[f64; 2]], o: Point3, z: Vec3, x: Vec3, by: f64) -> Brep {
    let at = |i: usize| Point2::new(ps[i % ps.len()][0], ps[i % ps.len()][1]);
    let segs = (0..ps.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(o, z, x).unwrap();
    let span = Span {
        start: mm(0.0),
        end: mm(by),
    };
    with_cx(|cx| scx_make::extrude(&region, &frame, span, cx))
        .unwrap()
        .body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge of `b` whose ends are within 1e-3 of `p` and `q`.
fn edge(b: &Brep, p: [f64; 3], q: [f64; 3]) -> EdgeId {
    let near = |v: Point3, w: [f64; 3]| (v - Point3::new(w[0], w[1], w[2])).length() < 1e-3;
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            (near(s, p) && near(t, q)) || (near(s, q) && near(t, p))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "{p:?} {q:?}");
    found[0]
}

/// The slot's inner wall: from its back corner along the wall, to the front.
const BACK: [f64; 2] = [1.3115, -7.2811];
const FRONT: [f64; 2] = [3.2133, -11.3595];

/// Along the wall and into it, in plan.
fn wall() -> ([f64; 2], [f64; 2]) {
    let d = [FRONT[0] - BACK[0], FRONT[1] - BACK[1]];
    let l = d[0].hypot(d[1]);
    ([d[0] / l, d[1] / l], [d[1] / l, -d[0] / l])
}

/// The part with its window, centred `s` along the wall, its top edge at `z = top`.
fn part(s: f64, top: f64) -> Brep {
    let block = extruded(
        &[
            [-10.0, 0.0],
            [10.0, 0.0],
            [10.0, 15.0],
            [0.0, 15.0],
            [-10.0, 5.0],
        ],
        Point3::new(-10.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        20.0,
    );
    let h = 0.5_f64.sqrt();
    let groove = with_cx(|cx| {
        // the axis 2.5 off the slope, from below it to past its top
        let o = Point3::new(0.0, -10.0 - 10.0 * h - 2.5 * h, 5.0 - 10.0 * h + 2.5 * h);
        let f = Frame::new(o, Vec3::new(0.0, h, h), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        scx_make::cylinder(&f, mm(3.0), mm(40.0), cx)
    })
    .unwrap()
    .body;
    let grooved = minus(&block, &groove);
    let x = (9.0_f64 - 6.25).sqrt();
    let rims: Vec<EdgeId> = grooved
        .edges()
        .filter(|e| {
            let ends = [e.start().point(), e.end().point()];
            (ends[0].x - ends[1].x).abs() < 1e-6
                && ends
                    .iter()
                    .all(|p| (p.x.abs() - x).abs() < 1e-6 && (p.z - p.y - 15.0).abs() < 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rims.len(), 2);
    let rounded = with_cx(|cx| {
        let ask = BlendAsk {
            edges: rims,
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        blend_with(&grooved, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let slot = extruded(
        &[FRONT, [5.0236, -11.3595], [3.1218, -7.2811], BACK],
        Point3::new(0.0, 0.0, 2.0),
        up,
        Vec3::new(1.0, 0.0, 0.0),
        20.0,
    );
    let (a, n) = wall();
    let at = |along: f64, into: f64| {
        [
            BACK[0] + a[0] * along + n[0] * into,
            BACK[1] + a[1] * along + n[1] * into,
        ]
    };
    let mut plan = [
        at(s - 0.1, -0.3),
        at(s + 0.1, -0.3),
        at(s + 0.1, 1.0),
        at(s - 0.1, 1.0),
    ];
    let turn = (plan[1][0] - plan[0][0]) * (plan[2][1] - plan[0][1])
        - (plan[1][1] - plan[0][1]) * (plan[2][0] - plan[0][0]);
    if turn < 0.0 {
        plan.reverse();
    }
    let window = extruded(
        &plan,
        Point3::new(0.0, 0.0, top - 0.5),
        up,
        Vec3::new(1.0, 0.0, 0.0),
        0.5,
    );
    minus(&minus(&rounded, &slot), &window)
}

/// The chain and the window's top edge chamfered `d` in one call, or the refusal's kind, the
/// four edges given in `order`: the slope's link, the window's top edge, the round's link and
/// the groove's.
fn chamfered_in(
    b: &Brep,
    s: f64,
    top: f64,
    d: f64,
    order: [usize; 4],
) -> Result<Brep, InsertError> {
    let (a, _) = wall();
    let on = |t: f64| [BACK[0] + a[0] * t, BACK[1] + a[1] * t, top];
    // the chain's links: with the slope, with the round and with the groove
    let (p, q) = (
        [1.936_475_578, -8.621_356_808, 6.378_643_192],
        [1.452_353_202, -7.583_158_943, 7.240_064_786],
    );
    let edges = [
        edge(b, p, [2.579_351_123, -10.0, 5.0]),
        edge(b, on(s - 0.1), on(s + 0.1)),
        edge(b, p, q),
        edge(b, [BACK[0], BACK[1], 7.438_696_885], q),
    ];
    let ask = BlendAsk {
        edges: order.map(|i| edges[i]).to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &opts, cx)).map(|x| x.done.body)
}

/// The four edges in every order. The planner walks a chain the way its first given link is
/// stored, so these walk it both ways. Either walk stops at the first link it traces: both end
/// links start off a face. From the slope's end that is the slope's link, its foot off the
/// slope alone; from the groove's end the groove's link, off the wall, a face of every link,
/// which is taken whichever way the chain is walked (rows `PF830`, `PF987`: the other end's
/// link is read at its first station only). The answer is the same.
#[test]
fn a_chain_and_a_window_whose_bands_are_apart_are_chamfered_together_in_any_order() {
    for (s, top) in [(1.65, 5.1), (1.85, 4.95)] {
        let b = part(s, top);
        let sharp = vol(&b);
        assert!((sharp - 4961.91269).abs() < 1e-4, "{sharp}");
        for order in orders() {
            let out = chamfered_in(&b, s, top, 0.4, order).unwrap();
            assert_eq!(class(&out), Class::Solid, "{s} {order:?}");
            let v = vol(&out);
            assert!((v - 4961.45291).abs() < 0.003, "{s} {top} {order:?}: {v}");
            // the blend's faces: the chain's in three, cut where its foot rolls over the
            // wall's seams (row PF2260), and one at the window; the pin's answer has as many
            // (27 faces, the 18823 s1p65-top5p1 and s1p85-top4p95 d0p4 cases)
            assert_eq!(out.faces().count(), b.faces().count() + 4, "{order:?}");
        }
    }
}

/// Where the bands overlap on the wall, the chain's solid is proved to take a corner of the
/// window's bevel before any loft (`cuts_into`), and that is the answer (row `PF831`): the
/// bands cross, naming the chain's slope link and the window's top edge, the bevel and a
/// corner of it, as the pin refuses them ("no room", `NoRoomReason::BandsOverlap`).
#[test]
fn a_chain_and_a_window_whose_bands_overlap_are_refused_as_crossing_bands() {
    for (s, top) in [(1.75, 5.1), (1.8, 5.05), (1.9, 4.98), (1.95, 4.95)] {
        let b = part(s, top);
        let (a, _) = wall();
        let on = |t: f64| [BACK[0] + a[0] * t, BACK[1] + a[1] * t, top];
        let window = edge(&b, on(s - 0.1), on(s + 0.1));
        for order in orders() {
            let e = chamfered_in(&b, s, top, 0.4, order).unwrap_err();
            let InsertError::BandsCross { edges, at, .. } = &e else {
                panic!("{s} {top} {order:?}: {e:?}");
            };
            assert_eq!(e.kind(), ErrorKind::Refused);
            assert!(edges.contains(&window), "{s} {order:?}: {edges:?}");
            assert!(edges.iter().any(|&x| x != window), "{edges:?}");
            // the corner is on the window's bevel, by the window's top edge
            let mid = on(s);
            assert!(
                (at.z - top).abs() < 0.5 && (at.x - mid[0]).hypot(at.y - mid[1]) < 0.5,
                "{s} {top}: {at:?}"
            );
        }
    }
}

/// The pin's engine test `a_chamfer_whose_band_overlaps_a_chain_chamfer_is_refused_naming_a_size_that_builds`
/// (row `TG60`): the four overlapping windows ask 0.4, which the pin refuses as too large,
/// "the largest distance that fits is" `named`, with 0.35 < `named` < 0.4, and `named` builds.
/// The windows' bands overlap by about 0.01, 3e-4, 0.016 and 0.029 on the wall at 0.4, so a
/// smaller distance clears them. The truth here is the geometry: 0.35 builds, with the
/// volume the two chamfers remove apart (the chain's 0.44378 at 0.4 grows with the square of
/// the distance, so it is not checked; the sharp part's volume less the window's bevel stays
/// below the part's), and where scx names a size it must build and a little more must not.
#[test]
fn a_chamfer_whose_band_overlaps_a_chain_chamfer_builds_a_little_smaller() {
    for (s, top) in [(1.75, 5.1), (1.8, 5.05), (1.9, 4.98), (1.95, 4.95)] {
        let b = part(s, top);
        let sharp = vol(&b);
        for order in orders() {
            let out = chamfered_in(&b, s, top, 0.35, order)
                .unwrap_or_else(|e| panic!("{s} {top} {order:?}: 0.35: {e:?}"));
            assert_eq!(class(&out), Class::Solid, "{s} {top} {order:?}");
            let removed = sharp - vol(&out);
            // between nothing and what 0.4 takes at both bands (0.44378 + 0.016)
            assert!(
                removed > 0.0 && removed < 0.44378 + 0.016,
                "{s} {top} {order:?}: {removed}"
            );
        }
        let e = chamfered_in(&b, s, top, 0.4, [0, 1, 2, 3]).unwrap_err();
        // the pin names the size; where scx does, it builds and a little more is refused
        if let InsertError::TooLarge { fits, .. } = e {
            assert!(fits < 0.4 && fits > 0.35, "{s} {top}: {fits}");
            chamfered_in(&b, s, top, fits, [0, 1, 2, 3])
                .unwrap_or_else(|e| panic!("{s} {top}: the named {fits}: {e:?}"));
            assert!(chamfered_in(&b, s, top, fits + 1e-3, [0, 1, 2, 3]).is_err());
        }
    }
}

/// The same chain asked as a round of 0.4 (row `PF1174`). Its section changes along the
/// chain, so it is off its face as the chamfer is, but the sampled crease trim lofts the
/// chord between the feet, a chamfer's section, not a round's arc: the round is refused,
/// never built as a flat band. With the gate it is decided before the trace past its face
/// (the tree before it also refused, after about 10 s of tracing).
#[test]
fn the_chain_asked_as_a_round_is_not_built_as_the_chamfer_s_chord_wall() {
    let (s, top) = (1.65, 5.1);
    let b = part(s, top);
    let (p, q) = (
        [1.936_475_578, -8.621_356_808, 6.378_643_192],
        [1.452_353_202, -7.583_158_943, 7.240_064_786],
    );
    let chain = vec![
        edge(&b, p, [2.579_351_123, -10.0, 5.0]),
        edge(&b, p, q),
        edge(&b, [BACK[0], BACK[1], 7.438_696_885], q),
    ];
    let ask = BlendAsk {
        edges: chain,
        size: Size::Radius(mm(0.4)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let got = with_cx(|cx| blend_with(&b, &[ask], &opts, cx));
    match got {
        Err(e) => assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}"),
        Ok(x) => panic!(
            "built {} faces, volume {}",
            x.done.body.faces().count(),
            vol(&x.done.body)
        ),
    }
}

/// Every order of the four edges.
fn orders() -> Vec<[usize; 4]> {
    let mut out = vec![];
    for a in 0..4 {
        for b in (0..4).filter(|&b| b != a) {
            for c in (0..4).filter(|&c| c != a && c != b) {
                out.push([a, b, c, 6 - a - b - c]);
            }
        }
    }
    out
}

/// Row `PF101`, the crease trim's sheet (the pin's `trim_sheet_into`, step 1): the chain alone,
/// traced past its face, as one lamina of certified blend faces, one per pair of supports its
/// feet roll on. The slope's link, run on past the slope, rolls over two smooth seams (row
/// `PF2260`), so its run is three pieces; the sheet is written in chain order, neighbours sharing their
/// section, and every rail lies on its piece's support.
#[test]
fn the_chain_s_sheet_is_one_lamina_of_a_piece_per_pair_of_supports() {
    let (s, top) = (1.65, 5.1);
    let b = part(s, top);
    let (p, q) = (
        [1.936_475_578, -8.621_356_808, 6.378_643_192],
        [1.452_353_202, -7.583_158_943, 7.240_064_786],
    );
    let edges = vec![
        edge(&b, p, [2.579_351_123, -10.0, 5.0]),
        edge(&b, p, q),
        edge(&b, [BACK[0], BACK[1], 7.438_696_885], q),
    ];
    let ask = BlendAsk {
        edges: edges.clone(),
        size: Size::Chamfer(Chamfer::Equal(mm(0.4))),
        section: Section::Chord,
    };
    let tol = Document::default().resolution().approx();
    let sheet =
        with_cx(|cx| scx_blend::crease_sheet(&b, &[ask], tol, &mut Budget::unlimited(), cx))
            .unwrap()
            .expect("the sheet");
    let faces = sheet.faces();
    // one piece on each of the round's and the groove's links, three on the slope's: run on
    // past the slope, its foot rolls onto the round and the groove across their seams, each
    // piece on its own support beside the wall, each net certified within the tolerance
    assert_eq!(faces.len(), 5);
    let slope: Vec<_> = faces.iter().filter(|f| f.edge() == edges[0]).collect();
    assert_eq!(slope.len(), 3);
    for w in slope.windows(2) {
        assert_eq!(w[0].over()[1], w[1].over()[0]);
        assert_eq!(w[0].supports()[1], w[1].supports()[1]);
        assert_ne!(w[0].supports()[0], w[1].supports()[0]);
    }
    for f in faces {
        assert!(f.bound() <= tol.mm(), "{}", f.bound());
    }
    let lamina = sheet.body();
    assert_eq!(lamina.faces().count(), faces.len());
    // each piece's corners (its rails' ends, the feet there) on its supports' surfaces,
    // within its net's bound and the tolerance
    for f in faces {
        let face = lamina.face(f.face()).unwrap();
        for lp in face.loops() {
            for u in lp.uses() {
                let e = lamina.edge(u.record().edge).unwrap();
                let mid = e.start().point();
                let near = f.supports().iter().any(|&s| {
                    let surf = b.face(s).unwrap().surface();
                    let inv = surf
                        .invert(mid, None, None, &mut Budget::unlimited(), &Stop::new())
                        .unwrap();
                    (surf.point(inv.foot().at) - mid).length() <= f.bound() + tol.mm()
                });
                assert!(near, "{:?} {mid:?}", f.supports());
            }
        }
    }
    // neighbours share their section: every edge but the rails and the two ends twice
    let shared = lamina.edges().filter(|e| e.fins().count() == 2).count();
    assert_eq!(shared, faces.len() - 1);
}

/// Row `PF101`, the crease trim's sheet split by the body (the pin's `trim_sheet_into`, step
/// 2): the sheet of the chain alone, run on past its ends out of the part, cut where the
/// part's faces cross it, only the pieces inside the part kept, as a lamina.
#[test]
fn the_chain_s_sheet_keeps_its_pieces_inside_the_part() {
    let (s, top) = (1.65, 5.1);
    let b = part(s, top);
    let (p, q) = (
        [1.936_475_578, -8.621_356_808, 6.378_643_192],
        [1.452_353_202, -7.583_158_943, 7.240_064_786],
    );
    let edges = vec![
        edge(&b, p, [2.579_351_123, -10.0, 5.0]),
        edge(&b, p, q),
        edge(&b, [BACK[0], BACK[1], 7.438_696_885], q),
    ];
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(0.4))),
        section: Section::Chord,
    };
    let tol = Document::default().resolution().approx();
    let (sheet, inside) = with_cx(|cx| {
        let sheet = scx_blend::crease_sheet(&b, &[ask], tol, &mut Budget::unlimited(), cx)
            .unwrap()
            .expect("the sheet");
        let inside = sheet.inside(&b, cx).unwrap().expect("pieces inside");
        (sheet, inside)
    });
    let class = |p: Point3| {
        scx_bodyq::classify_point(&b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let solid = |c: &scx_bodyq::PointClass| matches!(c, scx_bodyq::PointClass::In(r) if *r != scx_brep::RegionId::OUTSIDE);
    // the run past the chain's ends leaves the part: some piece of the sheet is outside it
    let lamina = sheet.body();
    assert!(lamina.faces().any(|f| {
        let c = class(f.inner_point().unwrap());
        matches!(c, scx_bodyq::PointClass::In(r) if r == scx_brep::RegionId::OUTSIDE)
    }));
    // what is kept is a lamina, every face of it inside the part: the piece run past the
    // chain's end out of the part is cut where it leaves and that end dropped, so as many
    // faces are kept as the sheet has
    let kept = inside.body();
    assert_eq!(kept.faces().count(), sheet.faces().len());
    assert!(kept.regions().all(|r| !r.is_solid()));
    // each kept piece is of one sheet face, every sheet face keeps one, and so every link of
    // the chain keeps a length (step 3)
    assert_eq!(inside.pieces().len(), kept.faces().count());
    for i in 0..sheet.faces().len() {
        assert_eq!(
            inside.pieces().iter().filter(|p| p.1 == i).count(),
            1,
            "{i}"
        );
    }
    assert!(inside.pieces().iter().all(|p| kept.face(p.0).is_some()));
    assert_eq!(inside.bare_edge(&sheet), None);
    for f in kept.faces() {
        let c = class(f.inner_point().unwrap());
        assert!(solid(&c), "{c:?}");
    }
}

/// Row `PF101`, where the kept sheet's boundary lies (the pin's `trim_sheet_into`, step 4's
/// "the target faces it lies on", and its bound of the chain's open ends): the sheet is cut
/// at the chain's end at the slot's back corner by the back wall's plane continued, so that
/// end lies past the wall in the material; every other free edge lies on the faces of the
/// part named, a crease on the face that cut it and a rail on its support.
#[test]
fn the_kept_sheet_s_free_edges_lie_on_the_faces_named() {
    let (s, top) = (1.65, 5.1);
    let b = part(s, top);
    let (p, q) = (
        [1.936_475_578, -8.621_356_808, 6.378_643_192],
        [1.452_353_202, -7.583_158_943, 7.240_064_786],
    );
    let edges = vec![
        edge(&b, p, [2.579_351_123, -10.0, 5.0]),
        edge(&b, p, q),
        edge(&b, [BACK[0], BACK[1], 7.438_696_885], q),
    ];
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(0.4))),
        section: Section::Chord,
    };
    let tol = Document::default().resolution().approx();
    let inside = with_cx(|cx| {
        let sheet = scx_blend::crease_sheet(&b, &[ask], tol, &mut Budget::unlimited(), cx)
            .unwrap()
            .expect("the sheet");
        sheet.inside(&b, cx).unwrap().expect("pieces inside")
    });
    let kept = inside.body();
    let free = kept.edges().filter(|e| e.fins().count() == 1).count();
    assert_eq!(inside.on().len(), free);
    let off = |f: scx_brep::FaceId, x: Point3| {
        let surf = b.face(f).unwrap().surface();
        let inv = surf
            .invert(x, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        (surf.point(inv.foot().at) - x).length()
    };
    let mut past = 0;
    for (e, lies) in inside.on() {
        let x = kept.edge(*e).unwrap();
        let scx_brep::EdgeShape::Curve { curve, interval } = x.shape() else {
            panic!("a collapsed edge");
        };
        // its ends and middle on each named face's surface
        let at = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        match lies {
            scx_blend::Lies::On(faces) => {
                assert!(!faces.is_empty());
                for &f in faces {
                    for x in at {
                        assert!(off(f, x) <= tol.mm(), "{e:?} {f:?} {x:?}: {}", off(f, x));
                    }
                }
            }
            scx_blend::Lies::Past(f) => {
                past += 1;
                // the back wall: the plane y = BACK's, through the slot's back corner
                let scx_surface::Surface::Plane(pl) = b.face(*f).unwrap().surface() else {
                    panic!("the back wall is a plane");
                };
                let z: Vec3 = *pl.frame().z();
                assert!(z.cross(Vec3::new(0.0, 1.0, 0.0)).length() < 1e-9, "{z:?}");
                assert!((pl.frame().origin().y - BACK[1]).abs() < 1e-9);
                for x in at {
                    assert!(off(*f, x) <= tol.mm(), "{x:?}");
                }
                // past the wall, in the material beside the slot
                let c =
                    scx_bodyq::classify_point(&b, at[1], &mut Budget::unlimited(), &Stop::new())
                        .unwrap();
                assert!(
                    matches!(c, scx_bodyq::PointClass::In(r) if r != scx_brep::RegionId::OUTSIDE),
                    "{c:?}"
                );
            }
            // both ends have an end face: no section end
            scx_blend::Lies::Section(v) => panic!("{e:?} on a section end at {v:?}"),
        }
    }
    assert_eq!(past, 1);
}

/// The chain's three links, the slope's, the round's and the groove's, and the vertex `q`
/// where the round's link meets the groove's.
fn links(b: &Brep) -> ([EdgeId; 3], scx_brep::VertexId) {
    let (p, q) = (
        [1.936_475_578, -8.621_356_808, 6.378_643_192],
        [1.452_353_202, -7.583_158_943, 7.240_064_786],
    );
    let edges = [
        edge(b, p, [2.579_351_123, -10.0, 5.0]),
        edge(b, p, q),
        edge(b, [BACK[0], BACK[1], 7.438_696_885], q),
    ];
    let at = Point3::new(q[0], q[1], q[2]);
    let v = b
        .vertices()
        .find(|v| (v.point() - at).length() < 1e-3)
        .unwrap()
        .id();
    (edges, v)
}

/// Row `PF101` (ruled 12-09, step (b)), the chain alone traced across smooth seams
/// (`trace_across_seams`) walked from either end. The groove's link is off the wall at its
/// middle and at both quarters; the round's link is traced on the groove and the wall, the
/// groove's own two faces, joined at both its ends. So the groove's link starts from its join
/// with the round, where the two runs go on as one on the same faces (as at a split of its
/// faces, row `PF1906`), traced once the round's link is: before this the trace was refused
/// at the groove's link, off the wall. Every run is certified within the tolerance. Building
/// the chain on this trace is row `PF2489`.
#[test]
fn across_seams_the_groove_s_link_starts_from_its_join_on_the_round_s_run() {
    let (s, top) = (1.65, 5.1);
    let b = part(s, top);
    let ([slope, round, groove], q) = links(&b);
    let tol = Document::default().resolution().approx();
    let faces_of = |e: EdgeId| {
        let mut f: Vec<_> = b.edge(e).unwrap().fins().map(|x| x.face).collect();
        f.sort_unstable();
        f
    };
    let sorted = |mut f: [scx_brep::FaceId; 2]| {
        f.sort_unstable();
        f.to_vec()
    };
    let size = Size::Chamfer(Chamfer::Equal(mm(0.4)));
    for edges in [[slope, round, groove], [groove, round, slope]] {
        let chain = Chain::new(&b, &edges).unwrap();
        let t = trace_across_seams(
            &b,
            &chain,
            &size,
            Section::Chord,
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{edges:?}: {e:?}"));
        let runs = t.runs();
        assert_eq!(runs.len(), 3, "{edges:?}");
        let run = |e: EdgeId| runs.iter().find(|r| r.edge() == e).unwrap();
        let joined_at_q = |e: EdgeId| {
            run(e)
                .ends()
                .iter()
                .all(|rail| rail.contains(&TraceEnd::Join { vertex: q }))
        };
        // the round's link on the groove's two faces, joined at q
        assert_eq!(sorted(run(round).faces()), faces_of(groove), "{edges:?}");
        assert!(joined_at_q(round), "{edges:?}");
        // the groove's link on its own faces, from q
        assert_eq!(sorted(run(groove).faces()), faces_of(groove), "{edges:?}");
        assert!(joined_at_q(groove), "{edges:?}");
        for r in runs {
            assert!(r.bound() <= tol.mm(), "{:?}: {}", r.edge(), r.bound());
        }
    }
}

/// Row `PF2489`: the chain alone planned across smooth seams, walked from either end, every
/// crossing settled. The slope's link is traced on the round beside the slope at its middle
/// (its foot off the slope there); its round rail crosses back onto the slope part way to the
/// chain's open end, and rolls on there to that end (row `PF1157`'s part-way roll-on, which
/// the plan across seams did not read, so it refused `RollOn` onto the slope); toward the
/// round's link it crosses onto the groove, where the round's link's run lies, and rolls on
/// to that run at their join (no overflow, as onto a face that holds the join).
#[test]
fn across_seams_the_chain_is_planned_whole() {
    let (s, top) = (1.65, 5.1);
    let b = part(s, top);
    let ([slope, round, groove], _) = links(&b);
    let tol = Document::default().resolution().approx();
    for edges in [vec![slope, round, groove], vec![groove, round, slope]] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Chamfer(Chamfer::Equal(mm(0.4))),
            section: Section::Chord,
        };
        let plan =
            scx_blend::plan_across_seams(&b, &[ask], tol, &mut Budget::unlimited(), &Stop::new())
                .unwrap_or_else(|e| panic!("{edges:?}: {e:?}"));
        assert!(
            plan.overflows().is_empty(),
            "{edges:?}: {:?}",
            plan.overflows()
        );
        assert!(plan.on_neighbours(), "{edges:?}");
    }
}
