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
//! without the window 4962.01269; the window 0.1; the window's chamfer `0.4^2 / 2 * 0.2 =
//! 0.016`; and what the chain's chamfer takes ([`REMOVED`]), each foot at its distance along its
//! face in the plane square to the edge (rulings D59, D70 = B, row `PF1992`), the ends cut by the
//! planes of the slot's back face and the block's front: each section's boundary in closed form,
//! swept along the edge, the quadrature's error 2e-11 or less. The pin's chamfer is of one offset
//! off both walls all along the chain, 0.44378 at 0.4, its feet off 0.4 where the walls' angle
//! changes.
//!
//! By the distances the bands of two of the pin's four overlapping windows are apart: the chain's
//! foot passes 0.0018 over the bevel at 1.75/5.1 and 0.0053 at 1.8/5.05; at 1.9/4.98 and
//! 1.95/4.95 it stands 0.013 and 0.029 inside it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chain, Chamfer, InsertError, Size, TraceEnd, TurnChoice,
    blend_with, trace_across_seams,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::small_turn::{Joint, named};

/// What the chain's chamfer `d` and the window's take together: `(d, removed)`.
const REMOVED: [(f64, f64); 6] = [
    (0.2274, 0.094_124_185),
    (0.2312, 0.097_283_180),
    (0.25, 0.113_672_240),
    (0.3, 0.163_400_680),
    (0.35, 0.222_017_538),
    (0.4, 0.289_476_905),
];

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
    chamfered_under(b, (s, top), d, order, Proofs::Prove).map(|x| x.done.body)
}

/// `out` is `b` less the two chamfers of `d`: one solid whose lost volume is [`REMOVED`]'s, to
/// the resolution over the chamfers' area (under 4 for the lengths here, 5 along the chain by a
/// width under 0.7).
fn takes_off(b: &Brep, out: &Brep, d: f64, what: &str) {
    assert_eq!(class(out), Class::Solid, "{what}");
    let (_, want) = REMOVED.iter().find(|r| r.0 == d).unwrap();
    let removed = vol(b) - vol(out);
    assert!((removed - want).abs() < 4e-5, "{what}: {removed}, {want}");
}

/// [`chamfered_in`] under `proofs`.
fn chamfered_under(
    b: &Brep,
    (s, top): (f64, f64),
    d: f64,
    order: [usize; 4],
    proofs: Proofs,
) -> Result<Blended, InsertError> {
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
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx)
}

/// The four edges in every order. The planner walks a chain the way its first given link is
/// stored, so these walk it both ways. Either walk stops at the first link it traces: both end
/// links start off a face. From the slope's end that is the slope's link, its foot off the
/// slope alone; from the groove's end the groove's link, off the wall, a face of every link,
/// which is taken whichever way the chain is walked (rows `PF830`, `PF987`: the other end's
/// link is read at its first station only). The answer is the same.
#[test]
fn a_chain_and_a_window_whose_bands_are_apart_are_chamfered_together_in_any_order() {
    for (s, top) in [(1.65, 5.1), (1.85, 4.95), (1.75, 5.1), (1.8, 5.05)] {
        let b = part(s, top);
        let sharp = vol(&b);
        assert!((sharp - 4961.91269).abs() < 1e-4, "{sharp}");
        for order in orders() {
            let out = chamfered_in(&b, s, top, 0.4, order).unwrap();
            takes_off(&b, &out, 0.4, &format!("{s} {top} {order:?}"));
            // the blend's faces: the chain's in three, cut where its foot rolls over the
            // wall's seams (row PF2260), and one at the window, as many as the pin's answer (27
            // faces, the 18823 s1p65-top5p1 and s1p85-top4p95 d0p4 cases); and one more at each
            // joint of the chain where the chamfer keeps an edge ([`turns`])
            let most = Document::default().resolution().approx().mm();
            let turned = turns(0.4).iter().filter(|j| j.stays(most)).count();
            let want = b.faces().count() + 4 + turned;
            assert_eq!(out.faces().count(), want, "{order:?}");
        }
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (body, on) in [(&b, "analytic"), (&nets, "nets")] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{s} {top} {on} {proofs:?}");
                let out =
                    chamfered_under(body, (s, top), 0.4, [0, 1, 2, 3], proofs).map(|x| x.done.body);
                // the two windows whose bands stand within 0.0072 of the chain's: the window's
                // chamfer, between flat walls written as nets, runs past its end face there and
                // is not cut by it (its rail's crossing is proved on a net for a round only)
                if on == "nets" && [(1.75, 5.1), (1.8, 5.05)].contains(&(s, top)) {
                    assert!(
                        matches!(out, Err(InsertError::Unrolled { .. })),
                        "{what}: {:?}",
                        out.map(|b| vol(&b))
                    );
                    continue;
                }
                let out = out.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                takes_off(body, &out, 0.4, &what);
            }
        }
    }
}

/// Where the bands overlap on the wall, the chain's solid is proved to take a corner of the
/// window's bevel before any loft (`cuts_into`), and that is the answer (row `PF831`): the
/// bands cross, naming the chain's slope link and the window's top edge, the bevel and a
/// corner of it, as the pin refuses them ("no room", `NoRoomReason::BandsOverlap`).
#[test]
fn a_chain_and_a_window_whose_bands_overlap_are_refused_as_crossing_bands() {
    for (s, top) in [(1.9, 4.98), (1.95, 4.95)] {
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
/// By the distances (row `PF1992`) the last two windows' bands overlap at 0.4, so a smaller
/// distance clears them: 0.35 builds beside each of the four, taking off [`REMOVED`]'s volume,
/// and where scx names a size it must build and a little more must not.
#[test]
fn a_chamfer_whose_band_overlaps_a_chain_chamfer_builds_a_little_smaller() {
    for (s, top) in [(1.75, 5.1), (1.8, 5.05), (1.9, 4.98), (1.95, 4.95)] {
        let b = part(s, top);
        for order in orders() {
            let out = chamfered_in(&b, s, top, 0.35, order)
                .unwrap_or_else(|e| panic!("{s} {top} {order:?}: 0.35: {e:?}"));
            assert_eq!(class(&out), Class::Solid, "{s} {top} {order:?}");
            takes_off(&b, &out, 0.35, &format!("{s} {top} {order:?}"));
        }
        if s < 1.85 {
            continue;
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
    let sheet = with_cx(|cx| {
        scx_blend::crease_sheet(
            &b,
            &[ask],
            scx_blend::Reads::from(Proofs::Prove),
            tol,
            &mut Budget::unlimited(),
            cx,
        )
    })
    .unwrap()
    .expect("the sheet");
    let faces = sheet.faces();
    // a piece per support its foot stands on beside the wall: the groove's link has one, the
    // round's two (from the groove across its seam) and the slope's two, each net within the
    // tolerance
    assert_eq!(faces.len(), 5);
    let of = |e| -> Vec<_> { faces.iter().filter(|f| f.edge() == e).collect() };
    let [slope, round, groove] = [of(edges[0]), of(edges[1]), of(edges[2])];
    assert_eq!([slope.len(), round.len(), groove.len()], [2, 2, 1]);
    for w in [&slope, &round] {
        assert_eq!(w[0].over()[1], w[1].over()[0]);
        assert_eq!(w[0].supports()[1], w[1].supports()[1]);
        assert_ne!(w[0].supports()[0], w[1].supports()[0]);
    }
    // the slope is a right triangle, the link its hypotenuse from the corner `p`: 0.4 square to it,
    // the foot is off the slope, on the round, until 0.4 by the ratio of its legs from `p`
    let legs = [
        std::f64::consts::SQRT_2 * (10.0 + p[1]),
        2.579_351_123 - p[0],
    ];
    let onto = slope[0].over()[1] - slope[0].over()[0];
    let want = 0.4 * legs[0] / legs[1];
    assert!((onto - want).abs() < 1e-5, "{onto} {want}");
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
        let sheet = scx_blend::crease_sheet(
            &b,
            &[ask],
            scx_blend::Reads::from(Proofs::Prove),
            tol,
            &mut Budget::unlimited(),
            cx,
        )
        .unwrap()
        .expect("the sheet");
        let inside = sheet.inside(&b, cx).unwrap().expect("pieces inside");
        (sheet, inside)
    });
    let class = |p: Point3| {
        scx_bodyq::classify_point(&b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let solid = |c: &scx_bodyq::PointClass| matches!(c, scx_bodyq::PointClass::In(r) if *r != scx_brep::RegionId::OUTSIDE);
    // the run past the chain's ends leaves the part: some corner of the sheet is outside it
    let lamina = sheet.body();
    assert!(lamina.vertices().any(|v| {
        let c = class(v.point());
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
        let sheet = scx_blend::crease_sheet(
            &b,
            &[ask],
            scx_blend::Reads::from(Proofs::Prove),
            tol,
            &mut Budget::unlimited(),
            cx,
        )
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
            scx_blend::Lies::Along(s) => panic!("{e:?} along the edge {s:?}, with no step"),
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
        let run = |e: EdgeId| runs.iter().find(|r| r.covers(e)).unwrap();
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
            assert!(r.bound() <= tol.mm(), "{:?}: {}", r.lead(), r.bound());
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

/// The groove's circle of radius 3, the round's of radius 1 and the slope in the section square to
/// all three, by arc length `along` from the joint of the first two: the point, as `[x, off]` with
/// `off` out of the slope, and the direction there. The slope starts at [`round_length`].
fn profile(along: f64) -> ([f64; 2], [f64; 2]) {
    let x = (16.0_f64 - 3.5 * 3.5).sqrt();
    if along <= 0.0 {
        let (sin, cos) = fmath::sin_cos(fmath::atan2(-3.5, x) + along / 3.0);
        ([3.0 * cos, 2.5 + 3.0 * sin], [-sin, cos])
    } else if along <= round_length() {
        let (sin, cos) = fmath::sin_cos(fmath::atan2(3.5, -x) - along);
        ([x + cos, -1.0 + sin], [sin, -cos])
    } else {
        ([x + along - round_length(), 0.0], [1.0, 0.0])
    }
}

/// The arc length of the round between the groove and the slope.
fn round_length() -> f64 {
    fmath::atan2(3.5, -(16.0_f64 - 3.5 * 3.5).sqrt()) - std::f64::consts::FRAC_PI_2
}

/// How the chain's chamfer `d` moves at its two joints, groove to round and round to slope. The edge's bend jumps at a joint, and with it how fast the section square to the
/// edge turns, so the foot on the curved faces sets off in another direction. Each foot stands its
/// distance along the faces in the section's plane, that length integrated face by face.
fn turns(d: f64) -> [Joint; 2] {
    let h = 0.5_f64.sqrt();
    // a direction of the profile's plane, and the direction the three faces run in
    let flat = |t: [f64; 2]| Vec3::new(t[0], -h * t[1], h * t[1]);
    let run = Vec3::new(0.0, h, h);
    let (a, _) = wall();
    let normal = Vec3::new(a[1], -a[0], 0.0);
    let start = Vec3::new(BACK[0], BACK[1], 0.0);
    // the edge's point and its direction
    let edge = |along: f64| {
        let (c, t) = profile(along);
        let q = flat(c) + Vec3::new(0.0, -10.0, 5.0);
        let p = q - run * (normal.dot(q - start) / normal.dot(run));
        let slope = flat(t);
        let edge = slope - run * (normal.dot(slope) / normal.dot(run));
        (p, edge * (1.0 / edge.length()))
    };
    let feet = |along: f64| -> [Vec3; 2] {
        let (p, edge) = edge(along);
        // the section square to the edge: its point on the faces at `at`, and its length's rate
        let on = |at: f64| {
            let q = flat(profile(at).0) + Vec3::new(0.0, -10.0, 5.0);
            q - run * ((q - p).dot(edge) / run.dot(edge))
        };
        let rate = |at: f64| {
            let q = flat(profile(at).1);
            (q * run.dot(edge) - run * q.dot(edge)).length() / run.dot(edge).abs()
        };
        // Simpson's rule on each of the three faces the section runs over
        let length = |to: f64| {
            let mut cuts = vec![along, to];
            let (lo, hi) = (along.min(to), along.max(to));
            cuts.extend(
                [0.0, round_length()]
                    .into_iter()
                    .filter(|&c| c > lo && c < hi),
            );
            cuts.sort_by(f64::total_cmp);
            let part = |a: f64, b: f64| {
                let h = (b - a) / 40.0;
                let sum = (0..=40).map(|k| {
                    let w = if k == 0 || k == 40 {
                        1.0
                    } else {
                        2.0 + 2.0 * f64::from(k % 2)
                    };
                    w * rate(a + h * f64::from(k))
                });
                sum.sum::<f64>() * h / 3.0
            };
            cuts.windows(2).map(|w| part(w[0], w[1])).sum::<f64>()
        };
        // toward the groove
        let way = run.dot(edge).signum();
        let mut at = along + way * d / rate(along);
        for _ in 0..20 {
            at += way * (d - length(at)) / rate(at);
        }
        let foot = on(at);
        [foot, p - normal.cross(edge) * d]
    };
    [0.0, round_length()].map(|joint| {
        let at = feet(joint);
        let speeds = |h: f64| {
            let (a, b) = (feet(joint + h), feet(joint + 2.0 * h));
            [0, 1].map(|k| ((a[k] - at[k]) * 4.0 - (b[k] - at[k])) * (0.5 / h))
        };
        let bend = |h: f64| {
            let ((p, t), (q, u)) = (edge(joint), edge(joint + h));
            (p - q).length() / t.cross(u).length()
        };
        Joint {
            across: at[1] - at[0],
            below: speeds(-3e-4),
            above: speeds(3e-4),
            own: bend(-1e-5).min(bend(1e-5)),
        }
    })
}

/// Row `PF7141`: where the chain's chamfer runs over both its joints with no edge there, each of
/// its faces is the chamfer of one link and names that edge alone, and so is the window's; in both
/// modes, the edges given either way.
#[test]
fn a_chain_s_chamfer_faces_name_a_link_each() {
    let (s, top) = (1.85, 5.1);
    let b = part(s, top);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for order in [[0, 1, 2, 3], [3, 2, 1, 0]] {
            let what = format!("{proofs:?} {order:?}");
            let out = chamfered_under(&b, (s, top), 0.2274, order, proofs).unwrap();
            let of = named(&out, &what);
            assert!(of.iter().all(|x| x.len() == 1), "{what}: {of:?}");
            let mut of: Vec<EdgeId> = of.into_iter().flatten().collect();
            of.sort_unstable();
            of.dedup();
            assert_eq!(of.len(), 4, "{what}: {of:?}");
            assert_eq!(out.done.body.faces().count(), 26, "{what}");
        }
    }
}

/// The chamfer turns at both joints by more than the 5e-6 mm it is built to at every size. The figures are the same calculation's in another program, by
/// another integrator.
#[test]
fn the_chain_s_chamfer_turns_at_both_its_joints() {
    for (d, want) in [
        (0.2274, [1.183e-5, 3.608e-5]),
        (0.25, [1.588e-5, 4.710e-5]),
        (0.3, [2.805e-5, 7.86e-5]),
        (0.4, [6.977e-5, 1.764e-4]),
    ] {
        let got = turns(d).map(|j| j.opens());
        let near = |k: usize| (got[k] - want[k]).abs() <= 2e-2 * want[k];
        assert!(near(0) && near(1), "{d}: {got:?}");
    }
}

/// Row `PF4438` (sc-calls body `715ef369`, the 1.85 part's slot wall at the top 5.1): the
/// chain and the window's top edge chamfered 0.2274 to 0.25 in one call, given either way. The
/// round's link's wall rail leaves the wall across the corner line to the back face before its
/// join with the slope's link, past which the chain ends: the pin's `make_nx1_corner_topology`
/// (one solver for the tangent chain, its rail ending where it meets the side edge at the end
/// corner) builds each, 26 faces, its check valid. scx refused them as rolling on off the
/// round (`RollOn`); the roll-on piece now runs to the join with its wall rail ending at that
/// edge. The pin's one geometry for the tangent chain splits only where a rail's face changes,
/// so the round's link's piece back on the groove is one face with the groove's link: scx's
/// two share one net and merge (row `PF4479`; the piece is read against its edge on the
/// joined spine). At 0.3 the round's and the slope's links both leave their faces before
/// their join, each rolling over onto the round, and their two pieces meet at the join's
/// section (row `PF4478`; scx refused it, the pin builds it as one geometry for the chain).
/// The held chamfer turns at the chain's two joints ([`turns`]), and each is an edge between two
/// of its faces (row `PF6113`) unless the chamfer can bend over it no tighter than its edge does
/// (row `PF7141`): over both at 0.2274, so the body has the pin's 26 faces there.
/// The removed volumes are the distances' ([`REMOVED`], row `PF1992`), not the pin's.
#[test]
fn the_chain_whose_wall_rail_ends_at_the_end_corner_s_side_edge_before_the_join_builds() {
    let (s, top) = (1.85, 5.1);
    let b = part(s, top);
    for d in [0.2274, 0.2312, 0.25, 0.3] {
        for order in [[0, 1, 2, 3], [3, 2, 1, 0]] {
            let out = chamfered_in(&b, s, top, d, order).unwrap_or_else(|e| panic!("{d}: {e:?}"));
            takes_off(&b, &out, d, &format!("{d} {order:?}"));
            // the pin's 26 faces, and one more at each joint of the chain that keeps its edge
            let most = Document::default().resolution().approx().mm();
            let kept = turns(d).map(|j| j.stays(most));
            if d == 0.2274 {
                assert_eq!(kept, [false; 2]);
            }
            let more = kept.iter().filter(|&&k| k).count();
            assert_eq!(out.faces().count(), 26 + more, "{d} {order:?}");
        }
    }
}
