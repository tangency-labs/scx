// Written for solidcorex. Apache-2.0.
//! Chamfers whose Ends meet across an edge not asked, built in passes (row `PF2219`, the
//! pin's #3184 retest of `crossing_ends::plan`, tests of
//! `solidcore-ops/tests/blend_chamfer_corner.rs`): a box's or an L prism's top edges after
//! one or more of its upright edges were chamfered. Where the run of the picks sharing
//! vertices links the two picks of a meeting, the later one goes alone; the runs are then
//! coloured over the meetings, two passes or three. Every body is the union of the chamfers,
//! in closed form by inclusion and exclusion, whichever order the edges are picked in.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The prism of height `h` over the polygon `corners` (anticlockwise) in z = 0, one side face
/// per side of the polygon.
fn prism(corners: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let n = corners.len();
    let segs = (0..n)
        .map(|i| {
            let (p, q) = (corners[i], corners[(i + 1) % n]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

fn bx(l: f64, w: f64, h: f64) -> Brep {
    prism(&[[0.0, 0.0], [l, 0.0], [l, w], [0.0, w]], h)
}

/// The straight edge of `body` through `p` (between its ends).
fn edge_at(body: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    body.edges()
        .find(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            (p - a).length() + (p - b).length() - (b - a).length() < 1e-9
        })
        .map_or_else(|| panic!("no edge at {p:?}"), scx_brep::Edge::id)
}

/// The middles of the four top edges of the `l` x `w` x `h` box at the origin.
fn top_edges(l: f64, w: f64, h: f64) -> [[f64; 3]; 4] {
    [
        [l / 2.0, 0.0, h],
        [l, w / 2.0, h],
        [l / 2.0, w, h],
        [0.0, w / 2.0, h],
    ]
}

/// One chamfer call: its edges, each named by a point on it, and one distance for all of them
/// or one each.
type Group<'a> = (&'a [[f64; 3]], &'a [f64]);

/// `b` chamfered one call per group (one ask for one distance, else one ask per edge), each
/// body checked sound and Full-check clean: the last body's volume and face count.
fn chamfered(b: &Brep, groups: &[Group], corner: ChamferCorner) -> (f64, usize) {
    let doc = Document::default();
    let opts = BlendOptions {
        chamfer_corner: corner,
        ..BlendOptions::default()
    };
    let mut at = b.clone();
    for &(points, sizes) in groups {
        let edges: Vec<EdgeId> = points.iter().map(|&p| edge_at(&at, p)).collect();
        let ask = |edges: Vec<EdgeId>, d: f64| BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let asks: Vec<BlendAsk> = if let [d] = sizes {
            vec![ask(edges, *d)]
        } else {
            edges
                .iter()
                .zip(sizes)
                .map(|(&e, &d)| ask(vec![e], d))
                .collect()
        };
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        at = blend_with(&at, &asks, &opts, &mut cx)
            .unwrap_or_else(|e| panic!("{groups:?}: {e:?}"))
            .done
            .body;
    }
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let full = scx_check::check(&at, &mut cx, Scope::Full).unwrap();
    assert_eq!(full.class, Class::Solid, "{groups:?}: {full:?}");
    scx_check::contract(&at, &mut cx, Contacts::Refused).unwrap();
    let v = volume(
        &at,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, at.faces().count())
}

/// `chamfered` of the `l` x `w` x `h` box, every group at distance `d`.
fn chamfered_box(l: f64, w: f64, h: f64, groups: &[&[[f64; 3]]], d: f64) -> (f64, usize) {
    let d = [d];
    let sized: Vec<Group> = groups.iter().map(|&g| (g, &d[..])).collect();
    chamfered(&bx(l, w, h), &sized, ChamferCorner::Mitre)
}

/// What chamfers of distance `d` on a box's edges remove, where the edges chamfered have total
/// length `length`, `pairs` pairs of them meet at a corner and `triples` corners have all three
/// edges chamfered, each corner mitred: prisms `d^2 / 2` per length, `d^3 / 3` back per pair,
/// `d^3 / 4` off per corner of three (the pin's `chamfers_take`).
fn chamfers_take(d: f64, length: f64, pairs: f64, triples: f64) -> f64 {
    d * d * length / 2.0 - pairs * d * d * d / 3.0 + triples * d * d * d / 4.0
}

fn close(v: f64, want: f64) -> bool {
    (v - want).abs() <= 1e-9 * want
}

/// The pin's `top_chamfers_after_one_upright_chamfer_build_as_all_at_once` (SolidCraft's
/// repro): a 20 mm cube's upright edge at (20, 0) chamfered, then its four top edges. The top
/// chamfers' chain has its two ends meeting across the upright chamfer's short top edge.
/// Each order, and all five at once, build `8000 - 50 d^2 + 2 d^3 - d^3 / 4`: 7814 at 2,
/// 7951.75 at 1 (the short edge's collapse), 7597.25 at 3, eleven faces. At 2 each meeting
/// chamfer's rail ends on the far corner of the short edge.
#[test]
fn top_chamfers_after_one_upright_chamfer_build_as_all_at_once() {
    let top = top_edges(20.0, 20.0, 20.0);
    let turned = [top[2], top[1], top[3], top[0]];
    let upright = [[20.0, 0.0, 10.0]];
    let all = [upright[0], top[0], top[1], top[2], top[3]];
    for (d, want) in [(2.0, 7814.0), (1.0, 7951.75), (3.0, 7597.25)] {
        assert!((want - (8000.0 - chamfers_take(d, 100.0, 6.0, 1.0))).abs() <= 1e-12 * want);
        for groups in [
            &[&upright[..], &top[..]][..],
            &[&upright, &turned],
            &[&top, &upright],
            &[&all],
        ] {
            let (v, faces) = chamfered_box(20.0, 20.0, 20.0, groups, d);
            assert!(close(v, want), "{groups:?} at {d}: {v} vs {want}");
            assert_eq!(faces, 11, "{groups:?} at {d}");
        }
    }
}

/// The pin's `a_long_box_s_top_chamfers_after_an_upright_chamfer_build_as_all_at_once`: the
/// same on a 30 x 20 x 10 box, `6000 - 220 + 16 - 2 = 5794`, eleven faces.
#[test]
fn a_long_box_s_top_chamfers_after_an_upright_chamfer_build_as_all_at_once() {
    let top = top_edges(30.0, 20.0, 10.0);
    let upright = [[30.0, 0.0, 5.0]];
    let all = [upright[0], top[0], top[1], top[2], top[3]];
    let want = 6000.0 - chamfers_take(2.0, 110.0, 6.0, 1.0);
    assert!((want - 5794.0).abs() <= 1e-12 * want);
    for groups in [&[&upright[..], &top[..]][..], &[&top, &upright], &[&all]] {
        let (v, faces) = chamfered_box(30.0, 20.0, 10.0, groups, 2.0);
        assert!(close(v, want), "{groups:?}: {v} vs {want}");
        assert_eq!(faces, 11, "{groups:?}");
    }
}

/// The pin's `top_chamfers_after_three_upright_chamfers_build_as_all_at_once`: the meetings
/// across three upright chamfers close a ring of three, built in three passes.
/// `8000 - 280 + 80 / 3 - 6 = 23222 / 3`, thirteen faces, in each order.
#[test]
fn top_chamfers_after_three_upright_chamfers_build_as_all_at_once() {
    let top = top_edges(20.0, 20.0, 20.0);
    let turned = [top[2], top[1], top[3], top[0]];
    let upright = [[20.0, 0.0, 10.0], [20.0, 20.0, 10.0], [0.0, 20.0, 10.0]];
    let all = [
        upright[0], upright[1], upright[2], top[0], top[1], top[2], top[3],
    ];
    let want = 8000.0 - chamfers_take(2.0, 140.0, 10.0, 3.0);
    assert!((want - 23222.0 / 3.0).abs() <= 1e-12 * want);
    for groups in [
        &[&upright[..], &top[..]][..],
        &[&upright, &turned],
        &[&top, &upright],
        &[&all],
    ] {
        let (v, faces) = chamfered_box(20.0, 20.0, 20.0, groups, 2.0);
        assert!(close(v, want), "{groups:?}: {v} vs {want}");
        assert_eq!(faces, 13, "{groups:?}");
    }
}

/// The pin's `a_top_edge_built_alone_ends_on_a_corner_of_three_chamfers`: after the upright
/// chamfer at (20, 0), one call of the four top edges and the upright edge at (20, 20) (and
/// mirrored). The top edge that goes alone ends where the pass before mitred a corner of
/// three: `23332 / 3`, twelve faces.
#[test]
fn a_top_edge_built_alone_ends_on_a_corner_of_three_chamfers() {
    let top = top_edges(20.0, 20.0, 20.0);
    let first = [[20.0, 0.0, 10.0]];
    let want = 8000.0 - chamfers_take(2.0, 120.0, 8.0, 2.0);
    let back_corner = [top[0], top[1], top[2], top[3], [20.0, 20.0, 10.0]];
    let front_corner = [top[1], top[2], top[3], [0.0, 0.0, 10.0], top[0]];
    for second in [&back_corner, &front_corner] {
        let (v, faces) = chamfered_box(20.0, 20.0, 20.0, &[&first, second], 2.0);
        assert!(close(v, want), "{second:?}: {v} vs {want}");
        assert_eq!(faces, 12, "{second:?}");
    }
}

/// The pin's `a_facet_corner_of_three_chamfers_is_not_split_across_passes`: the same calls
/// asked for the Facet corner keep the corner whose three edges are all in the call in one
/// pass, so it is the facet: the mitred solid less `d^3 / 12`, `23330 / 3`, thirteen faces.
#[test]
fn a_facet_corner_of_three_chamfers_is_not_split_across_passes() {
    let top = top_edges(20.0, 20.0, 20.0);
    let want = 8000.0 - chamfers_take(2.0, 120.0, 8.0, 2.0) - 8.0 / 12.0;
    assert!((want - 23330.0 / 3.0).abs() <= 1e-12 * want);
    let first = [[20.0, 0.0, 10.0]];
    let back_corner = [top[0], top[1], top[2], top[3], [20.0, 20.0, 10.0]];
    let front_corner = [top[1], top[2], top[3], [0.0, 0.0, 10.0], top[0]];
    for second in [&back_corner, &front_corner] {
        let (v, faces) = chamfered(
            &bx(20.0, 20.0, 20.0),
            &[(&first, &[2.0]), (second, &[2.0])],
            ChamferCorner::Facet,
        );
        assert!(close(v, want), "{second:?}: {v} vs {want}");
        assert_eq!(faces, 13, "{second:?}");
    }
}

/// The pin's `top_chamfers_after_an_upright_chamfer_of_an_l_prism_do_not_follow_the_pick_order`:
/// the L prism over (0, 0) (20, 0) (20, 10) (10, 10) (10, 20) (0, 20), 20 high, its upright edge
/// at (20, 10) chamfered, then its six top edges, in each order: `6000 - 200 + 56 / 3 - 2 -
/// 8 / 3 = 5814`, fifteen faces.
#[test]
fn top_chamfers_after_an_upright_chamfer_of_an_l_prism_do_not_follow_the_pick_order() {
    let section = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ];
    let upright = [[20.0, 10.0, 10.0]];
    let x_first = [
        [10.0, 0.0, 20.0],
        [20.0, 5.0, 20.0],
        [15.0, 10.0, 20.0],
        [10.0, 15.0, 20.0],
        [5.0, 20.0, 20.0],
        [0.0, 10.0, 20.0],
    ];
    let y_first = [
        x_first[0], x_first[2], x_first[1], x_first[3], x_first[4], x_first[5],
    ];
    let all = [
        upright[0], x_first[0], x_first[1], x_first[2], x_first[3], x_first[4], x_first[5],
    ];
    let want = 6000.0 - chamfers_take(2.0, 100.0, 7.0, 1.0) - 8.0 / 3.0;
    assert!((want - 5814.0).abs() <= 1e-12 * want);
    for groups in [
        &[&upright[..], &x_first[..]][..],
        &[&upright, &y_first],
        &[&x_first, &upright],
        &[&all],
    ] {
        let sized: Vec<Group> = groups.iter().map(|&g| (g, &[2.0][..])).collect();
        let (v, faces) = chamfered(&prism(&section, 20.0), &sized, ChamferCorner::Mitre);
        assert!(close(v, want), "{groups:?}: {v} vs {want}");
        assert_eq!(faces, 15, "{groups:?}");
    }
}

/// The pin's `a_meeting_top_edge_that_runs_straight_on_stays_in_its_chain`: the cube's side
/// x = 20 drawn as two faces, so its top edge is two edges in line. The half meeting the front
/// edge runs straight on, so it stays and the front edge goes alone: 7814. Twelve faces, the
/// pin's count: the cube's eleven with the side's extra face, the two in-line halves' chamfers
/// on one plane merged into one face after the pass, as the pin's finish merges them (row
/// PF2302, `tests/made_merge.rs`).
#[test]
fn a_meeting_top_edge_that_runs_straight_on_stays_in_its_chain() {
    let section = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let upright = [[20.0, 0.0, 10.0]];
    let tops = [
        [10.0, 0.0, 20.0],
        [20.0, 5.0, 20.0],
        [20.0, 15.0, 20.0],
        [10.0, 20.0, 20.0],
        [0.0, 10.0, 20.0],
    ];
    let half_first = [tops[1], tops[0], tops[2], tops[3], tops[4]];
    let all = [upright[0], tops[0], tops[1], tops[2], tops[3], tops[4]];
    assert_eq!(prism(&section, 20.0).faces().count(), 7);
    for groups in [
        &[&upright[..], &tops[..]][..],
        &[&upright, &half_first],
        &[&tops, &upright],
        &[&all],
    ] {
        let sized: Vec<Group> = groups.iter().map(|&g| (g, &[2.0][..])).collect();
        let (v, faces) = chamfered(&prism(&section, 20.0), &sized, ChamferCorner::Mitre);
        assert!(close(v, 7814.0), "{groups:?}: {v} vs 7814");
        assert_eq!(faces, 12, "{groups:?}");
    }
}

/// The step the passes take at 2 (the pin's #3184 at the upright chamfer's distance): the
/// cube's back top edge chamfered at 2 after the upright one, then the right top edge alone
/// at 2. Its rail on the right face runs past the edge's end and leaves that face exactly at
/// the back chamfer's corner (20, 20, 18): the end face's own corner, not an overflow. Three
/// prisms of length 20, the right one meeting each of the others in a pair:
/// `8000 - 120 + 16 / 3`, as all three at once.
#[test]
fn a_chamfer_whose_rail_ends_on_the_end_face_s_corner_builds() {
    let upright = [[20.0, 0.0, 10.0]];
    let back = [[10.0, 20.0, 20.0]];
    let right = [[20.0, 10.0, 20.0]];
    let all = [upright[0], back[0], right[0]];
    let want = 8000.0 - chamfers_take(2.0, 60.0, 2.0, 0.0);
    assert!((want - 23656.0 / 3.0).abs() <= 1e-12 * want);
    for groups in [&[&upright[..], &back[..], &right[..]][..], &[&all]] {
        let (v, faces) = chamfered_box(20.0, 20.0, 20.0, groups, 2.0);
        assert!(close(v, want), "{groups:?}: {v} vs {want}");
        assert_eq!(faces, 9, "{groups:?}");
    }
}

/// What two chamfers of distances `a` and `b` meeting square at a box corner both take:
/// `int_0^s (s - w)(l - w) dw = s^2 (3 l - s) / 6`, `s` the smaller distance and `l` the larger.
fn pair(a: f64, b: f64) -> f64 {
    let (s, l) = (a.min(b), a.max(b));
    s * s * (3.0 * l - s) / 6.0
}

/// The union's correction at a box corner whose three edges are chamfered at `a`, `b` and `c`,
/// mitred: `-P(s1, s3) - P(s2, s3) - (s1 + s2 - s3)^3 / 12`, the distances sorted, for
/// `s3 < s1 + s2` (the pin's `corner_of_three`).
fn corner_of_three(a: f64, b: f64, c: f64) -> f64 {
    let mut s = [a, b, c];
    s.sort_by(f64::total_cmp);
    let k = s[0] + s[1] - s[2];
    -pair(s[0], s[2]) - pair(s[1], s[2]) - k * k * k / 12.0
}

/// What the cube's upright chamfer at (20, 0) of distance `a` and its top chamfers of
/// distances `[front, right, back, left]` take off (the pin's `upright_and_tops_take`).
fn upright_and_tops_take(a: f64, [f, r, bk, l]: [f64; 4]) -> f64 {
    10.0 * (a * a + f * f + r * r + bk * bk + l * l) - pair(f, l) - pair(l, bk) - pair(bk, r)
        + corner_of_three(f, r, a)
}

/// The pin's `top_chamfers_of_other_distances_after_an_upright_chamfer_build_as_all_at_once`:
/// the top chamfers at distances other than the upright one's 2, so the meeting rails land
/// inside the short edge or past it: `47261 / 6` at 1.5, `22924 / 3` at 3, `94393 / 12` at
/// 2, 1, 2, 1, and the closed form at 1.001, eleven faces, in each order and all at once.
#[test]
fn top_chamfers_of_other_distances_after_an_upright_chamfer_build_as_all_at_once() {
    let top = top_edges(20.0, 20.0, 20.0);
    let upright = [[20.0, 0.0, 10.0]];
    let all = [upright[0], top[0], top[1], top[2], top[3]];
    let turned = [top[2], top[1], top[3], top[0]];
    for (sizes, want) in [
        ([1.5; 4], Some(47261.0 / 6.0)),
        ([3.0; 4], Some(22924.0 / 3.0)),
        ([2.0, 1.0, 2.0, 1.0], Some(94393.0 / 12.0)),
        ([1.001; 4], None),
    ] {
        let closed = 8000.0 - upright_and_tops_take(2.0, sizes);
        let want = want.unwrap_or(closed);
        assert!((closed - want).abs() <= 1e-12 * want, "{sizes:?}");
        let all_sizes = [2.0, sizes[0], sizes[1], sizes[2], sizes[3]];
        let turned_sizes = [sizes[2], sizes[1], sizes[3], sizes[0]];
        let orders: [&[Group]; 4] = [
            &[(&upright[..], &[2.0][..]), (&top[..], &sizes[..])],
            &[(&upright[..], &[2.0][..]), (&turned[..], &turned_sizes[..])],
            &[(&top[..], &sizes[..]), (&upright[..], &[2.0][..])],
            &[(&all[..], &all_sizes[..])],
        ];
        for groups in orders {
            let (v, faces) = chamfered(&bx(20.0, 20.0, 20.0), groups, ChamferCorner::Mitre);
            assert!(close(v, want), "{groups:?}: {v} vs {want}");
            assert_eq!(faces, 11, "{groups:?}");
        }
    }
}

/// When a band reaches beyond the whole connecting edge, the end
/// of the next chamfer on the shortened stock can acquire a false cap.
#[test]
fn crossing_shallow_turns_keep_the_original_ends() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = prism(
        &[
            [0., 0.],
            [0.3, 4.8],
            [-0.6, 9.7],
            [-2.6, 14.3],
            [-1.2, -4.5],
        ],
        10.,
    );
    let a = edge_at(&stock, [0.15, 2.4, 10.]);
    let b = edge_at(&stock, [-1.6, 12., 10.]);
    let measure = |s: &Brep| {
        volume(
            s,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let mut previous = measure(&stock);
    for width in [1., 1.3, 1.74, 1.75, 1.8, 2., 2.5] {
        let build = |edges: Vec<EdgeId>, cx: &mut Cx<'_>| {
            let ask = BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(width))),
                section: Section::Chord,
            };
            blend_with(&stock, &[ask], &BlendOptions::default(), cx).unwrap()
        };
        let x = build(vec![a], cx);
        let y = build(vec![b], cx);
        let want = boolean(&x.done.body, &y.done.body, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let expected = measure(&want);
        assert!(expected < previous);
        previous = expected;
        for picks in [[a, b], [b, a]] {
            let made = build(picks.to_vec(), cx);
            let body = &made.done.body;
            assert!(
                close(measure(body), expected),
                "{width} {picks:?}: {} vs {expected}",
                measure(body)
            );
            assert_eq!(body.vertices().count(), want.vertices().count());
            for v in want.vertices() {
                assert!(
                    body.vertices()
                        .any(|w| v.point().distance(w.point()) < 1e-7)
                );
            }
            assert_eq!(
                scx_check::check(body, cx, Scope::Full).unwrap().class,
                Class::Solid
            );
            scx_check::contract(body, cx, Contacts::Refused).unwrap();
            for e in picks {
                assert!(made.made.iter().any(|m| {
                    m.edge() == e
                        && m.ask() == 0
                        && body.face(m.face()).is_some()
                        && made
                            .done
                            .changes
                            .faces
                            .origins(m.face())
                            .is_some_and(|os| os.iter().any(|o| *o == scx_brep::Origin::Edge(e)))
                }));
            }
        }
    }
}

type P = [f64; 2];

/// How far `p` lies inside side `i` of the anticlockwise convex polygon `c`.
fn inside(c: &[P], i: usize, p: P) -> f64 {
    let (a, b) = (c[i], c[(i + 1) % c.len()]);
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    (dx * (p[1] - a[1]) - dy * (p[0] - a[0])) / scx_num::fmath::hypot(dx, dy)
}

/// The part of the convex polygon `poly` where the affine `f` is not negative.
fn clip(poly: &[P], f: impl Fn(P) -> f64) -> Vec<P> {
    let mut out = Vec::new();
    for (k, &a) in poly.iter().enumerate() {
        let b = poly[(k + 1) % poly.len()];
        let (fa, fb) = (f(a), f(b));
        if fa >= 0.0 {
            out.push(a);
        }
        if fa * fb < 0.0 {
            let t = fa / (fa - fb);
            out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
    }
    out
}

/// The integral of the affine `f` over the convex polygon `poly`.
fn integral(poly: &[P], f: impl Fn(P) -> f64) -> f64 {
    let Some((&a, rest)) = poly.split_first() else {
        return 0.0;
    };
    rest.windows(2)
        .map(|w| {
            let (b, c) = (w[0], w[1]);
            let area = 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
            area * f([(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0])
        })
        .sum()
}

/// The volume of the prism of height `h` over `c` less the half-spaces of the chamfers `picks`
/// (side, distance) of its top edges: over each point of the base the deepest of them.
fn less_half_spaces(c: &[P], h: f64, picks: &[(usize, f64)]) -> f64 {
    let taken: f64 = picks
        .iter()
        .map(|&(i, d)| {
            let deepest = picks
                .iter()
                .filter(|p| p.0 != i)
                .fold(clip(c, |q| d - inside(c, i, q)), |at, &(j, g)| {
                    clip(&at, |q| (d - inside(c, i, q)) - (g - inside(c, j, q)))
                });
            integral(&deepest, |q| d - inside(c, i, q))
        })
        .sum();
    h * integral(c, |_| 1.0) - taken
}

/// The top edges `picks` (side, distance) of the prism 10 high over `c`, chamfered in one call
/// in the order given and in reverse, proved and sampled: every body `want` in volume, sound,
/// each made face there and named by the edge asked.
fn tops_chamfered(c: &[P], picks: &[(usize, f64)], want: f64) {
    let stock = prism(c, 10.0);
    let doc = Document::default();
    let mut order = picks.to_vec();
    for _ in 0..2 {
        let asks: Vec<BlendAsk> = order
            .iter()
            .map(|&(i, d)| {
                let (a, b) = (c[i], c[(i + 1) % c.len()]);
                BlendAsk {
                    edges: vec![edge_at(
                        &stock,
                        [f64::midpoint(a[0], b[0]), f64::midpoint(a[1], b[1]), 10.0],
                    )],
                    size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
                    section: Section::Chord,
                }
            })
            .collect();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let mut settings = Settings::new();
            settings.proofs = proofs;
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(&stock, &asks, &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{order:?} {proofs:?}: {e:?}"));
            let body = &made.done.body;
            let accuracy = RelAccuracy::new(1e-12).unwrap();
            let v = volume(
                body,
                accuracy,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!(close(v, want), "{order:?} {proofs:?}: {v} for {want}");
            let class = scx_check::check(body, &mut cx, Scope::Full).unwrap().class;
            assert_eq!(class, Class::Solid);
            scx_check::contract(body, &mut cx, Contacts::Refused).unwrap();
            for (i, ask) in asks.iter().enumerate() {
                assert!(
                    made.made.iter().any(|m| m.ask() == i
                        && m.edge() == ask.edges[0]
                        && body.face(m.face()).is_some()),
                    "{order:?} {proofs:?}: no face made of ask {i}"
                );
            }
        }
        order.reverse();
    }
}

/// Row `PF7628`: a band past the short side between two picks. Each chamfer is cut on its end
/// face's plane there, not run on to a square cap past it, which would leave a stub.
#[test]
fn a_chamfer_past_a_short_side_leaves_no_stub_at_the_other_chamfer() {
    let c = [
        [1.7, 5.3],
        [-0.9, 5.4],
        [-6.1, 4.3],
        [-1.5, -5.4],
        [6.7, -4.0],
        [9.9, -0.8],
    ];
    let picks = [(5, 1.5), (1, 2.5)];
    tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
}

/// The side between the picks turns from a picked edge by less than 10 degrees: the chamfer
/// does not stop at the vertex as at a smooth one, since the other chamfer goes on there.
#[test]
fn a_chamfer_goes_on_past_a_nearly_straight_vertex_to_the_other_chamfer() {
    let five = [
        [1.2, 8.2],
        [-7.4, -5.5],
        [7.0, -5.8],
        [7.5, -5.5],
        [8.7, -4.1],
    ];
    let six = [
        [8.3, 5.1],
        [-5.7, 7.5],
        [-5.6, -7.6],
        [-4.8, -8.0],
        [-4.1, -8.3],
        [4.7, -8.1],
    ];
    let picks = [(3, 3.4), (1, 3.4)];
    tops_chamfered(&five, &picks, less_half_spaces(&five, 10.0, &picks));
    let picks = [(2, 2.5), (4, 2.5)];
    tops_chamfered(&six, &picks, less_half_spaces(&six, 10.0, &picks));
}

/// A band that covers the other picked edge whole: no edge is left for a second pass, but the
/// second chamfer still cuts the side below, so the two are built apart and intersected.
#[test]
fn a_chamfer_whose_edge_the_other_band_covers_is_still_built() {
    let c = [
        [-1.7, 7.6],
        [-8.2, 4.4],
        [6.5, -5.9],
        [6.8, -5.6],
        [9.4, -2.7],
        [9.7, -1.9],
    ];
    let picks = [(2, 3.0), (4, 3.0)];
    tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
}

/// The wide chamfer's other end is wider than its short side, and past that side's far corner the body turns
/// back: it is cut on the short side's plane too, and leaves no stub past the corner (#4681; a square cap
/// there left 1.21 mm3 standing).
#[test]
fn the_far_end_of_a_chamfer_that_meets_another_leaves_no_stub() {
    let c = [
        [5.2, 4.8],
        [2.0, 5.5],
        [-5.0, 4.8],
        [-7.5, 3.7],
        [-10.0, -0.2],
        [7.4, -3.7],
        [10.0, -0.1],
    ];
    let picks = [(3, 1.8), (1, 3.1)];
    tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
}

/// A box's four tops at 2 after an upright chamfer of 1: every top's face is named by the edge
/// asked, though the passes before cut that edge shorter.
#[test]
fn the_faces_made_in_passes_name_the_edges_asked() {
    let c = [
        [1.0, 0.0],
        [20.0, 0.0],
        [20.0, 16.0],
        [0.0, 16.0],
        [0.0, 1.0],
    ];
    let picks = [(0, 2.0), (1, 2.0), (2, 2.0), (3, 2.0)];
    tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
}

/// The corners of the regular polygon of `n` sides in the circle of radius 24.
fn regular(n: usize) -> Vec<P> {
    (0..n)
        .map(|k| {
            let (s, c) = scx_num::fmath::sin_cos(std::f64::consts::TAU * k as f64 / n as f64);
            [24.0 * c, 24.0 * s]
        })
        .collect()
}

/// Row `PF7768`: every top edge of a 50-sided prism but one. The chamfers beside the edge left
/// pass each other across it, so one of them goes in a later turn, and its neighbour in the run
/// goes on past their corner to it: a turn of 7.2 degrees there is no smooth end.
#[test]
fn all_but_one_top_edge_of_a_many_sided_prism_are_chamfered() {
    let c = regular(50);
    let picks: Vec<(usize, f64)> = (0..49).map(|i| (i, 0.25)).collect();
    let want = less_half_spaces(&c, 10.0, &picks);
    // slice by slice: the full ring's cut, and what the side left keeps of it, a trapezium to
    // the depth where its top edge is gone and a triangle below
    assert!((want - 18_043.345_642_795).abs() < 1e-6, "{want}");
    tops_chamfered(&c, &picks, want);
    // the kept side in the middle of the order
    let picks: Vec<(usize, f64)> = (20..69).map(|i| (i % 50, 0.25)).collect();
    tops_chamfered(&c, &picks, want);
}

/// The two edges beside one side alone: the side turns from each by 9 degrees or less, and the
/// rail along the top runs on past the vertex, further than the edge's own march, to that side.
#[test]
fn a_rail_runs_on_past_a_nearly_straight_vertex_to_the_other_chamfer() {
    for (n, d) in [(40, 0.441_853), (50, 0.25), (60, 0.25)] {
        let c = regular(n);
        let picks: Vec<(usize, f64)> = (0..n).filter(|i| i % 2 == 0).map(|i| (i, d)).collect();
        tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
    }
}

/// The edge that goes alone has the run's next chamfer at its other end, whose band covers it
/// whole: the turns are built apart and intersected, as where a band across a side covers it.
#[test]
fn an_edge_covered_by_the_next_chamfer_of_the_run_is_still_built() {
    for (n, d) in [(12, 6.8), (20, 2.5524), (30, 1.147_486)] {
        let c = regular(n);
        let picks: Vec<(usize, f64)> = (0..n - 1).map(|i| (i, d)).collect();
        tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
    }
}

/// A wavering rim of `n` sides, its corners at `24 (1 + ripple sin 2t)` from the axis, and its
/// top edges but every `keep`th, by `d`.
fn wavering(n: usize, keep: usize, d: f64, ripple: f64) -> (Vec<P>, Vec<(usize, f64)>) {
    let corner = |k: usize| {
        let t = std::f64::consts::TAU * k as f64 / n as f64;
        let ((s, c), wave) = (
            scx_num::fmath::sin_cos(t),
            scx_num::fmath::sin_cos(2.0 * t).0,
        );
        let r = 24.0 * (1.0 + ripple * wave);
        [r * c, r * s]
    };
    let picks = (0..n).filter(|i| (i + 1) % keep != 0).map(|i| (i, d));
    ((0..n).map(corner).collect(), picks.collect())
}

/// Row `PF7768`: every other top edge, or two of each three, of a prism whose sides turn by
/// different angles, some under 10 degrees: a band passes the side left over at some of them.
#[test]
fn the_chamfers_of_a_wavering_rim_meet_across_the_sides_left() {
    for (n, keep, d, ripple) in [
        (25, 2, 0.8, 0.12),
        (25, 3, 0.8, 0.12),
        (28, 2, 0.8, 0.08),
        (28, 2, 0.8, 0.12),
        (28, 2, 2.4, 0.12),
        (28, 3, 0.8, 0.08),
        (28, 3, 0.8, 0.12),
        (32, 2, 0.8, 0.12),
        (32, 2, 2.4, 0.04),
        (32, 2, 2.4, 0.08),
        (32, 3, 0.8, 0.08),
        (32, 3, 0.8, 0.12),
        (36, 2, 2.4, 0.04),
        (36, 3, 0.8, 0.08),
        (36, 3, 0.8, 0.12),
        (40, 2, 2.4, 0.04),
        (40, 2, 2.4, 0.08),
        (40, 2, 2.4, 0.12),
    ] {
        let (c, picks) = wavering(n, keep, d, ripple);
        tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
    }
}

/// Wavering rims whose rail runs past the whole side left and off its end face: the body turns back there, so
/// the chamfer ends on that side's plane (#4681). They were refused, and before row `PF7628` built 2 to 98 mm3
/// over.
#[test]
fn a_wavering_rim_whose_rail_leaves_its_end_face_is_cut_on_its_plane() {
    for (n, d, ripple) in [
        (25, 1.4, 0.08),
        (28, 1.4, 0.12),
        (32, 1.4, 0.04),
        (36, 0.8, 0.08),
    ] {
        let (c, picks) = wavering(n, 2, d, ripple);
        tops_chamfered(&c, &picks, less_half_spaces(&c, 10.0, &picks));
    }
}

/// A wavering rim not built yet: a rail runs past the whole side left and off its end face. It is refused by
/// name, never built with a stub.
#[test]
fn a_wavering_rim_whose_rail_leaves_its_end_face_is_refused() {
    let (n, d, ripple) = (40, 1.4, 0.12);
    let (c, picks) = wavering(n, 2, d, ripple);
    let stock = prism(&c, 10.0);
    let edges = picks.iter().map(|&(i, _)| {
        let (a, b) = (c[i], c[(i + 1) % n]);
        edge_at(
            &stock,
            [f64::midpoint(a[0], b[0]), f64::midpoint(a[1], b[1]), 10.0],
        )
    });
    let ask = BlendAsk {
        edges: edges.collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    };
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let refused = blend_with(&stock, &[ask], &BlendOptions::default(), &mut cx).unwrap_err();
    assert_eq!(refused.name(), "blend_unrolled", "{n} {d} {ripple}");
}
