// Written for solidcorex. Apache-2.0.
//! Chamfers whose size, seam or neighbour used to make the pin miss the size asked (row `PF8950`;
//! the pin's #35064, #36030, #37514, #37592, #37989, #38057, #38206, #38368, #38369, #39358,
//! #39488 and #31756), asked of scx on bodies of plain values.
//!
//! Cured here: a block's edges all chamfered at half its least side, a plate's corner chamfered by
//! the plate's thickness, and a step's foot chamfered beside an earlier chamfer. The rest scx built
//! right before, holding each foot at its distance along the face at every station (ruling D59),
//! where the pin fell back on one pair of offsets for the whole edge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, InsertError, MadeFace, Size, blend_with,
};
use scx_brep::{Brep, EdgeId, Origin};
use scx_num::fmath;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Point3;
use scx_planar::{Segment, Sense};
use scx_surface::blend::Section;

use crate::sc::b4::{Side, chamfer_sides};
use crate::sc::{
    block, chain, chamfer, cut, edge_at, extrude_in, extrude_xy, frame, mm, p2, polygon, round,
    sound, union, vol, with_cx,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The unit direction `d` degrees round from +X.
fn turned(d: f64) -> [f64; 3] {
    let (s, c) = fmath::sin_cos(d.to_radians());
    [c, s, 0.0]
}

/// An upright cylinder, its seam `seam` degrees round from +X.
fn post(base: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let f = frame(base, UP, turned(seam));
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

/// An upright cone from radius `r[0]` to `r[1]`, its seam `seam` degrees round from +X.
fn cone(base: [f64; 3], r: [f64; 2], h: f64, seam: f64) -> Brep {
    let f = frame(base, UP, turned(seam));
    with_cx(|cx| scx_make::cone(&f, r.map(mm), mm(h), cx))
        .unwrap()
        .body
}

/// `b` less what lies past the plane through `o` of normal `n`.
fn cut_off(b: &Brep, o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> Brep {
    let wide = polygon(&[
        [-200.0, -200.0],
        [200.0, -200.0],
        [200.0, 200.0],
        [-200.0, 200.0],
    ]);
    cut(b, &extrude_in(&frame(o, n, x), wide, vec![], 0.0, 200.0))
}

/// `after` is sound and `want` less than `before`, within `rel` of `want`.
#[track_caller]
fn takes(what: &str, before: &Brep, after: &Brep, want: f64, rel: f64) {
    sound(what, after);
    let got = vol(before) - vol(after);
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: took {got}, not {want}"
    );
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// Every edge of a block chamfered at `d` up to half its least side is the block cut by each
/// chamfer's plane: `2 d^2 (L + W + H) - 6 d^3` goes (an edge's prism `d^2 / 2` by the length; in
/// the `d` cube at each corner the three prisms take `3 d^3 / 4` where they count `3 d^3 / 2`). At
/// half the side the cube is the rhombic dodecahedron, 54, and the plate a ridge round, 5994: its
/// top and bottom, twelve flats, and by each upright two points where three flats meet, two ridge
/// ends and a corner of the top and of the bottom, 24 vertices.
#[test]
fn every_edge_of_a_block_chamfered_at_half_its_least_side() {
    for (size, at_half) in [
        ([6.0, 6.0, 6.0], [12, 24, 14]),
        ([40.0, 30.0, 6.0], [14, 36, 24]),
    ] {
        for d in [2.0, 2.999, 3.0 * (1.0 - 1e-9), 3.0, 3.0 * (1.0 + 1e-9)] {
            let b = block([0.0; 3], size);
            let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
            let o = chamfer(&b, &all, d).unwrap();
            let m = f64::min(d, 3.0);
            let want = 2.0 * m * m * (size[0] + size[1] + size[2]) - 6.0 * m * m * m;
            takes(&format!("{size:?} by {d}"), &b, &o, want, 1e-8);
            if d > 2.9999 {
                assert_eq!(counts(&o), at_half, "{size:?} by {d}");
            }
        }
        // past half the faces are gone: refused, never cut smaller unsaid
        let b = block([0.0; 3], size);
        let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        assert!(chamfer(&b, &all, 3.01).is_err(), "{size:?}");
    }
}

/// `at` extruded 2 up, its top edges `tops` (each by its first corner) and uprights `ups`
/// chamfered `d`: the plate and the chamfered plate.
fn plate(at: &[[f64; 2]], tops: &[usize], ups: &[usize], d: f64) -> (Brep, Option<Brep>) {
    let b = extrude_xy(polygon(at), vec![], 0.0, 2.0);
    let mut picked = Vec::new();
    for &i in tops {
        let (p, q) = (at[i], at[(i + 1) % at.len()]);
        picked.push(edge_at(&b, [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 2.0]));
    }
    for &i in ups {
        picked.push(edge_at(&b, [at[i][0], at[i][1], 1.0]));
    }
    let o = chamfer(&b, &picked, d).ok();
    (b, o)
}

/// A plate's top edges and uprights chamfered by exactly its thickness 2: each takes `d^2 / 2` a
/// unit of its edge, each two that meet `d^3 / 3` twice over and each three `d^3 / 4` three times:
/// `40 + 4 - 8 / 3`, a corner's three `84 - 8 + 2 = 78`, all eight `176 - 32 + 8 = 152`, and the
/// L's corner, its top edges 30 long, `124 - 6 = 118`. The skew plate's volume runs on from just
/// under the thickness, its chamfers' faces less than 200 in all.
#[test]
fn a_plate_s_corner_chamfered_by_its_thickness_is_mitred() {
    let square = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
    let ell = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 12.0],
        [12.0, 12.0],
        [12.0, 30.0],
        [0.0, 30.0],
    ];
    for (at, tops, ups, want, faces) in [
        (&square[..], &[0][..], &[0][..], 44.0 - 8.0 / 3.0, 7),
        (&square, &[0, 3], &[0], 78.0, 7),
        (&square, &[0, 1, 2, 3], &[0, 1, 2, 3], 152.0, 10),
        (&ell, &[0, 5], &[0], 118.0, 9),
    ] {
        let (b, o) = plate(at, tops, ups, 2.0);
        let o = o.unwrap();
        takes(&format!("{tops:?} {ups:?}"), &b, &o, want, 1e-12);
        assert_eq!(o.faces().count(), faces, "{tops:?} {ups:?}");
        // past the thickness the sides are gone: refused, as below
        if tops.len() > 1 {
            assert!(plate(at, tops, ups, 2.001).1.is_none(), "{tops:?} {ups:?}");
        }
    }
    let skew = [[0.0, 0.0], [20.0, 0.0], [27.0, 18.0], [7.0, 18.0]];
    let [under, at] = [1.9999, 2.0].map(|d| {
        let (b, o) = plate(&skew, &[0, 3], &[0], d);
        let o = o.unwrap();
        sound("skew", &o);
        vol(&b) - vol(&o)
    });
    assert!(
        at > under && at - under < 200.0 * 1e-4,
        "{at} after {under}"
    );
}

/// A plate chamfered by its thickness 2 whose top the four top chamfers close or pass. On 4 x 4 the
/// top is an apex: `h` under it the section is `2 h` square, `32 / 3` in all, and the upright's
/// chamfer takes `2 (h - 1)^2` of it past `h = 1`, `2 / 3`: 10 stays. On 3.9 x 3.9 the top is passed:
/// refused by the top's own bound, 1.95, whatever the thickness.
#[test]
fn a_plate_s_thickness_does_not_hide_its_top_s_own_limit() {
    let square = |a: f64| [[0.0, 0.0], [a, 0.0], [a, a], [0.0, a]];
    let (b, o) = plate(&square(4.0), &[0, 1, 2, 3], &[0], 2.0);
    takes("apex", &b, &o.unwrap(), 32.0 - 10.0, 1e-9);
    let (_, o) = plate(&square(3.9), &[0, 1, 2, 3], &[0], 2.0);
    assert!(o.is_none(), "a top passed is refused");
}

/// Three chamfers of 2 at a corner whose front face has an edge parallel to the front top one, 2 from
/// its line, that the rail never meets: on a ledge past the pick's end, or under an arm over the
/// pick, 2 to its other side. The corner takes what a block's does, `d^2 / 2` by 45 less
/// `3 d^3 / 4`, and the ledge and the arm stay.
#[test]
fn an_edge_at_the_setback_off_the_rail_is_no_thickness() {
    let base = [[0.0, -3.0], [40.0, -3.0]];
    let ledge = [
        [40.0, -1.0],
        [30.0, -1.0],
        [30.0, 0.0],
        [26.0, 0.0],
        [26.0, -1.0],
        [20.0, -1.0],
    ];
    let arm = [
        [40.0, 6.0],
        [5.0, 6.0],
        [5.0, 4.0],
        [30.0, 4.0],
        [30.0, -1.0],
        [20.0, -1.0],
    ];
    for (what, over) in [("ledge", ledge), ("arm", arm)] {
        let mut at = base.to_vec();
        at.extend(over);
        at.extend([[20.0, 2.0], [0.0, 2.0]]);
        // the outline's plane is the front: its x along, its y up, extruded back
        let f = frame([0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let b = extrude_in(&f, polygon(&at), vec![], -20.0, 0.0);
        let picks = [[10.0, 0.0, 2.0], [0.0, 10.0, 2.0], [0.0, 0.0, -0.5]].map(|p| edge_at(&b, p));
        let o = chamfer(&b, &picks, 2.0).unwrap();
        takes(what, &b, &o, 2.0 * 45.0 - 6.0, 1e-9);
        assert_eq!(o.faces().count(), b.faces().count() + 3, "{what}");
    }
}

/// Within the edges' accuracy (`1e-5`) of the thickness each chamfer keeps the size asked. Two top
/// edges and their upright of a 20 x 20 x 2 plate take `42 d^2 / 2` less the `3 d^3 / 4`
/// counted twice at their corner, as at a block's. Past the thickness the chamfers reach `10 (d - 2)^2` under the plate each,
/// less than is asked of the volume.
#[test]
fn a_size_within_the_accuracy_of_the_thickness_is_kept_as_asked() {
    let square = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
    for off in [-5e-6, -5e-7, 5e-7, 5e-6] {
        let d = 2.0 + off;
        let (b, o) = plate(&square, &[0, 3], &[0], d);
        let o = o.unwrap();
        takes(
            &format!("{d}"),
            &b,
            &o,
            21.0 * d * d - 0.75 * d * d * d,
            1e-9,
        );
    }
}

/// A block 40 x 30 x 10, its back half (`y > 15`) 15 higher: 21000.
fn stepped() -> Brep {
    union(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &block([0.0, 15.0, 10.0], [40.0, 15.0, 15.0]),
    )
}

const FOOT: [f64; 3] = [20.0, 15.0, 10.0];
const UPRIGHT: [f64; 3] = [40.0, 15.0, 17.5];
const FRONT: [f64; 3] = [40.0, 7.5, 10.0];

fn made(b: &Brep, at: &[[f64; 3]], size: Size) -> Blended {
    let ask = BlendAsk {
        edges: at.iter().map(|&p| edge_at(b, p)).collect(),
        size,
        section: Section::Chord,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx)).unwrap()
}

fn equal(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// At (40, 15, 10) the step's foot, its upright and the front's top edge meet. One outside edge is
/// chamfered `c` = 2, the other two edges `d` after it.
///
/// The first takes `15 c^2 / 2`. With the upright first its flat is `x - y = 25 - c`; the fill
/// (its centroid at `y = 15 - d / 3`) runs to it, `40 - c - d / 3`, and the front's (its centroid
/// at `x = 40 - d / 3`) `15 + c - d / 3`. Left at that a notch stays open in the floor beside the
/// fill's end: the three flats meet `c / 2` above the floor and `d - c / 2` before the wall, over
/// a triangle of legs `c`, so it holds `c^3 / 12`. Closed, the corner is the one the three make in
/// one call. With the front first the body is its own mirror image. At `c >= 2 d` the flats meet
/// behind the wall: no notch, and both end on the first flat.
#[test]
fn a_step_s_foot_chamfered_after_its_corner_closes_in_a_mitre() {
    let c = 2.0_f64;
    for d in [3.0_f64, 2.0, 1.5, 1.1, 1.0, 0.5] {
        let notch = if c < 2.0 * d { c * c * c / 12.0 } else { 0.0 };
        let want = 21000.0 - 7.5 * c * c + d * d * (25.0 - 2.0 * c) / 2.0 + notch;
        for (first, second) in [
            (UPRIGHT, [FOOT, FRONT]),
            (UPRIGHT, [FRONT, FOOT]),
            (FRONT, [FOOT, UPRIGHT]),
        ] {
            let what = format!("{first:?} first, then {d}");
            let one = chamfer(&stepped(), &[edge_at(&stepped(), first)], c).unwrap();
            let out = made(&one, &second, equal(d));
            let b = &out.done.body;
            sound(&what, b);
            assert!(
                (vol(b) - want).abs() < 1e-8,
                "{what}: {} not {want}",
                vol(b)
            );
            assert_eq!(counts(b), [11, 27, 18], "{what}");
            assert_eq!(out.made.len(), 2, "{what}: a face for each pick");
        }
    }
    let b = stepped();
    let all = made(&b, &[UPRIGHT, FOOT, FRONT], equal(c)).done.body;
    assert!(
        (vol(&all) - 21012.0 - 2.0 / 3.0).abs() < 1e-8,
        "{}",
        vol(&all)
    );
}

/// The earlier flat stays the face it was: one face of the result is it, on its own plane.
#[test]
fn the_earlier_chamfer_s_flat_keeps_its_name() {
    let one = chamfer(&stepped(), &[edge_at(&stepped(), UPRIGHT)], 2.0).unwrap();
    let on_it = |b: &Brep| -> Vec<scx_brep::FaceId> {
        let over = |f: &scx_brep::Face<'_>| {
            f.loops()
                .flat_map(|l| l.uses().map(|u| u.start().point()).collect::<Vec<_>>())
                .all(|p| (p.x - p.y - 23.0).abs() < 1e-9)
        };
        b.faces().filter(over).map(scx_brep::Face::id).collect()
    };
    let [flat] = *on_it(&one).as_slice() else {
        panic!("one flat")
    };
    let out = made(&one, &[FOOT, FRONT], equal(1.5));
    let [now] = *on_it(&out.done.body).as_slice() else {
        panic!("one flat after")
    };
    let changes = &out.done.changes.faces;
    assert!(!changes.removed.contains(&flat));
    assert!(
        changes
            .origins(now)
            .is_some_and(|o| o.contains(Origin::Face(flat)))
    );
    assert!(out.made.iter().all(|m| m.face() != now), "not made now");
}

/// [`stepped`] with its upright chamfered 2, its foot and front chamfered `d` and a third edge blended
/// by `third`, asked after them or `before`.
fn with_third(d: f64, at: [f64; 3], third: &Size, before: bool) -> Result<Blended, InsertError> {
    let one = chamfer(&stepped(), &[edge_at(&stepped(), UPRIGHT)], 2.0).unwrap();
    let ask = |at: &[[f64; 3]], size: Size| BlendAsk {
        edges: at.iter().map(|&p| edge_at(&one, p)).collect(),
        section: match size {
            Size::Radius(_) => Section::Circle,
            _ => Section::Chord,
        },
        size,
    };
    let mut asks = vec![ask(&[FOOT, FRONT], equal(d)), ask(&[at], third.clone())];
    if before {
        asks.reverse();
    }
    with_cx(|cx| blend_with(&one, &asks, &BlendOptions::default(), cx))
}

/// What [`with_third`] keeps before the third edge's blend.
fn beside_two(d: f64) -> f64 {
    let notch = if d > 1.0 { 2.0 / 3.0 } else { 0.0 };
    21000.0 - 30.0 + 21.0 * d * d / 2.0 + notch
}

/// A third pick on the earlier flat's own edge, at its top or on the side, would go with the flat:
/// the three are refused by name, whichever is asked first, never built with the pick dropped or the
/// notch left open. Where the chamfers meet on the flat (`d <= 1`) nothing goes, and all three build.
#[test]
fn a_third_pick_on_the_earlier_flat_is_refused_not_lost() {
    for at in [[39.0, 16.0, 25.0], [40.0, 17.0, 17.5]] {
        for before in [false, true] {
            for d in [1.1, 1.5, 2.0, 3.0] {
                let e = with_third(d, at, &equal(0.5), before).unwrap_err();
                assert!(
                    matches!(e, InsertError::FlatPicked { .. }),
                    "{at:?} {d} {before}: {e:?}"
                );
            }
            let out = with_third(1.0, at, &equal(0.5), before).unwrap();
            sound("on the flat", &out.done.body);
            assert_eq!(out.made.len(), 3, "{at:?} {before}");
            let took = beside_two(1.0) - vol(&out.done.body);
            assert!(
                took > 0.0 && took < 0.125 * 15.0,
                "{at:?} {before}: took {took}"
            );
        }
    }
}

/// A third pick beside the flat or far from it keeps its edge, and the notch closes: the top's edges
/// chamfered `s` = 0.5 up to the flat's plane, at half a right angle, take `s^2 / 2` by 38 or 13 and
/// `s^3 / 6` at that end, the far one `s^2 / 2` by 40; rounded, `(1 - pi / 4) s^2` by 40.
#[test]
fn a_third_pick_beside_the_earlier_flat_is_built_with_the_two() {
    let (s, end) = (0.125, 0.125 / 6.0);
    let far = [20.0, 30.0, 25.0];
    for (at, third, took) in [
        ([20.0, 15.0, 25.0], equal(0.5), 38.0 * s + end),
        ([40.0, 25.0, 25.0], equal(0.5), 13.0 * s + end),
        (far, equal(0.5), 40.0 * s),
        (far, Size::Radius(mm(0.5)), (1.0 - FRAC_PI_4) * 10.0),
    ] {
        for before in [false, true] {
            for d in [1.0, 1.1, 1.5, 2.0, 3.0] {
                let what = format!("{at:?} {d} {before}");
                let out = with_third(d, at, &third, before).unwrap();
                let (b, want) = (&out.done.body, beside_two(d) - took);
                sound(&what, b);
                assert!(
                    (vol(b) - want).abs() < 1e-7,
                    "{what}: {} not {want}",
                    vol(b)
                );
                assert_eq!(out.made.len(), 3, "{what}");
                let mut asks: Vec<usize> = out.made.iter().map(MadeFace::ask).collect();
                asks.sort_unstable();
                assert_eq!(asks, if before { [0, 1, 1] } else { [0, 0, 1] }, "{what}");
            }
        }
    }
}

/// The work of taking the flat out, 4 units, is in the result's. The same three chamfers in one call cost 36
/// more than the two after the third: 5 for what is read of the third there, and 31 for the look at the
/// corner of the three picks (`end_past_corner`), 1 for the third pick and 10 for each of the three: the
/// pick, the way to the corner, and the 8 fins at its open end. Left out, the result would say 4 less.
/// The search for touches is taken off first: a call pays it for the picks it is given, and the third
/// comes in later.
#[test]
fn the_deletion_s_work_is_counted() {
    let rest = |b: &Brep, at: &[[f64; 3]]| {
        // one for a pick, and one for each edge at its ends
        let search = |&p: &[f64; 3]| {
            let ends = b.edge(edge_at(b, p)).unwrap().ends();
            let at_ends = ends
                .into_iter()
                .flat_map(|v| b.vertex(v).unwrap().edges())
                .count();
            1 + at_ends as u64
        };
        made(b, at, equal(2.0)).done.report.work - at.iter().map(search).sum::<u64>()
    };
    let one = chamfer(&stepped(), &[edge_at(&stepped(), UPRIGHT)], 2.0).unwrap();
    let after = rest(&one, &[FOOT, FRONT]);
    let together = rest(&stepped(), &[FOOT, FRONT, UPRIGHT]);
    assert!(after + 36 >= together, "{after} after {together}");
}

/// Both ends of the foot, each with an upright chamfered 2 before: two mitres, `c^3 / 6` for the
/// two notches. An earlier chamfer of two distances, 2 along the wall and 1 along the side, stands
/// beside picks of 1.5 as all three asked together do.
#[test]
fn a_step_s_foot_is_closed_at_both_ends_and_beside_an_unequal_flat() {
    let (b, c, d) = (stepped(), 2.0_f64, 1.5_f64);
    let far = [[0.0, 15.0, 17.5], [0.0, 7.5, 10.0]];
    let one = made(&b, &[UPRIGHT, far[0]], equal(c)).done.body;
    let out = made(&one, &[FOOT, FRONT, far[1]], equal(d)).done.body;
    let want = d * d * (40.0 - 2.0 * c - 2.0 * d / 3.0) / 2.0 - d * d * (15.0 + c - d / 3.0)
        + c * c * c / 6.0;
    takes("both ends", &one, &out, -want, 1e-9);
    assert_eq!(counts(&out), [13, 33, 22]);

    let up = edge_at(&b, UPRIGHT);
    let wall = (b.edge(up).unwrap().fins().map(|f| f.face))
        .find(|&f| {
            let face = b.face(f).unwrap();
            let on = |p: Point3| (p.y - 15.0).abs() < 1e-9;
            face.loops()
                .all(|l| l.uses().map(|u| u.start().point()).all(on))
        })
        .unwrap();
    let uneven = Size::Chamfer(Chamfer::Distances {
        first: mm(2.0),
        second: mm(1.0),
        along: wall,
    });
    let one = made(&b, &[UPRIGHT], uneven.clone()).done.body;
    let apart = made(&one, &[FOOT, FRONT], equal(d)).done.body;
    sound("uneven", &apart);
    let asks = [
        (vec![up], uneven),
        ([FOOT, FRONT].map(|p| edge_at(&b, p)).to_vec(), equal(d)),
    ]
    .map(|(edges, size)| BlendAsk {
        edges,
        size,
        section: Section::Chord,
    });
    let together = with_cx(|cx| blend_with(&b, &asks, &BlendOptions::default(), cx)).unwrap();
    let (apart, together) = (vol(&apart), vol(&together.done.body));
    assert!((apart - together).abs() < 1e-8, "{apart} not {together}");
}

/// A cylinder under a cone falling from its radius to half over 0.8 of it, their seams apart, so
/// the rim is two arcs: chamfered 1 to 200, either way round. In radius and height it takes a
/// triangle turned about the axis (Pappus), the cone's side along `(-2.5, 4) / sqrt(22.25)`.
#[test]
fn a_rim_of_two_arcs_keeps_a_short_setback_at_any_radius() {
    let l = 22.25_f64.sqrt();
    for r in [0.5, 5.0, 50.0] {
        let z = 1.2 * r;
        let b = union(
            &post([0.0; 3], r, z, 35.1),
            &cone([0.0, 0.0, z], [r, 0.5 * r], 0.8 * r, 200.0),
        );
        let (s, c) = fmath::sin_cos(0.5);
        let (long, short) = (0.05 * r, 0.00025 * r);
        for (flip, up, down) in [(false, long, short), (true, short, long)] {
            let q = Point3::new(r * c, r * s, z);
            let o = chamfer_sides(&b, &[q], long, Side::Distance(short), flip).unwrap();
            let want = 2.0 * PI * (r - 2.5 * up / (3.0 * l)) * 1.25 * up * down / l;
            takes(&format!("{r} {flip}"), &b, &o, want, 1e-5);
        }
    }
}

/// A chamfer's size does not turn with the seam of the round wall it stands on.
/// - A cylinder of radius 20.64 cut off along a steep plane, 0.147 on the slanted edge: to first
///   order `d^2 / 2` times the sine between the faces along the edge, 0.3921, less about `d / r`.
/// - A hole's rim on a slanted face, picked up to the face's edge, 1.444 and 0.6: integrated on its
///   own in the planes square to the rim, each foot its distance along its face, below the top,
///   24.0139 and 3.91325. (The pin measures from the ball that touches both: 25.834, 4.038.)
#[test]
fn a_slanted_rim_s_chamfer_has_one_size_wherever_the_seam_is() {
    let slope = 10.508 / 35.36;
    let z = 0.37 * 35.36;
    let x = 2.618 - slope * z;
    let near = [x, (20.64_f64 * 20.64 - x * x).sqrt(), z];
    for seam in [-84.0, -40.0, 0.0, 12.0, 60.0, 180.0] {
        let whole = post([0.0; 3], 20.64, 35.36, seam);
        let b = cut_off(
            &whole,
            [2.618, 0.0, 0.0],
            [1.0, 0.0, slope],
            [0.0, 1.0, 0.0],
        );
        let o = chamfer(&b, &[edge_at(&b, near)], 0.147).unwrap();
        takes(&format!("steep, seam {seam}"), &b, &o, 0.3921, 0.01);
    }
    let (hx, hy, r) = (5.719_804_520_126_89, 11.088, 4.032);
    let part = block([0.0; 3], [45.0, 30.0, 15.0]);
    let part = chamfer(&part, &[edge_at(&part, [0.0, 15.0, 15.0])], 8.288).unwrap();
    for seam in [35.1, 10.1, -9.9, -44.9, -144.9, 115.1] {
        let b = cut(&part, &post([hx, hy, -1.0], r, 40.0, seam));
        let rim = chain(&b, &[edge_at(&b, [hx, hy + r, 6.712 + hx])]);
        for (d, want) in [(1.444, 24.013_9), (0.6, 3.913_25)] {
            let o = chamfer(&b, &rim, d).unwrap();
            takes(&format!("hole, seam {seam}, {d}"), &b, &o, want, 2e-5);
        }
    }
}

/// A post cut off along a slant, a notch across its rim beside the rim's highest point, on it and
/// off it, chamfered 0.2: `d^2 sin(w) / 2` along the rim left, its centroid `d / 3` inside the wall,
/// 1.0141, 1.0144 and 1.0118 by the pin's integral, within the two laws' `d / r` of one another.
#[test]
fn a_notched_slanted_rim_s_chamfer_has_its_size_wherever_the_notch_is() {
    for ([a, c], want) in [
        ([0.6, 0.8], 1.014_09),
        ([0.936, 0.352], 1.014_09),
        ([0.8, 0.6], 1.014_41),
        ([0.0, 1.0], 1.011_81),
    ] {
        for seam in [36.87, 200.0] {
            let b = post([0.0; 3], 8.5, 22.0, seam);
            let b = cut_off(
                &b,
                [0.0, 0.0, 12.0],
                [-0.3 * a, -0.3 * c, 1.0],
                [-c, a, 0.0],
            );
            let notch = polygon(&[[7.0, -1.2], [17.0, -1.2], [17.0, 1.2], [7.0, 1.2]]);
            let at = frame([0.0, 0.0, 6.0], UP, [0.8, 0.6, 0.0]);
            let b = cut(&b, &extrude_in(&at, notch, vec![], 0.0, 50.0));
            let pick = [-6.8, -5.1, 12.0 - 0.3 * (6.8 * a + 5.1 * c)];
            let o = chamfer(&b, &chain(&b, &[edge_at(&b, pick)]), 0.2).unwrap();
            takes(&format!("{a} {c}, seam {seam}"), &b, &o, want, 1e-3);
        }
    }
}

/// An equal chamfer between a cone and a flat is measured on the cone. On the half cone from 12 to
/// 11.9 over 30 the section is a circle of radius `r` = 11.95 to 1e-5: the foot is 1 of arc round,
/// a turn `a = 1 / r`, and the chamfer takes the triangle to the flat's foot, `r sin(a) / 2`, and
/// the circle's segment, `r^2 (a - sin a) / 2`. Cones narrowing more, a flat beside the axis and a
/// conical hole: the pin's integrals by straight distances, a few 1e-4 off the arc's.
#[test]
fn a_chamfer_between_a_cone_and_a_flat_takes_what_was_asked() {
    let r = 11.95_f64;
    let a = 1.0 / r;
    let one = 30.0 * 0.5 * (r * fmath::sin(a) + r * r * (a - fmath::sin(a)));
    for (top, flat, want, rel) in [
        (11.9, 0.0, one, 5e-5),
        (8.0, 0.0, 15.367, 1e-3),
        (10.0, 9.0, 9.374_779, 1e-3),
    ] {
        for seam in [0.0, 100.0] {
            let whole = cone([0.0; 3], [12.0, top], 30.0, seam);
            let b = cut(&whole, &block([-60.0, flat, -1.0], [120.0, 60.0, 32.0]));
            let m = 0.5 * (12.0 + top);
            for side in [1.0, -1.0] {
                let e = edge_at(&b, [side * (m * m - flat * flat).sqrt(), flat, 15.0]);
                let o = chamfer(&b, &[e], 1.0).unwrap();
                takes(&format!("{top} {flat} {seam} {side}"), &b, &o, want, rel);
            }
        }
    }
}

/// A pin of radius 0.5 on a step's floor, 1.1 from its wall, under a chamfer or round of 4, beside
/// a hole across the band's far side: nothing is left open over the pin. The chamfer adds `320`,
/// the round `(1 - pi / 4) 640`, each less the pin and what stands over the hole; a pin 3.5 high
/// stands out of the chamfer, and a hole in its place stays open.
#[test]
fn a_blend_beside_a_hole_fills_the_space_over_a_short_pin() {
    let step = |h: f64| {
        let b = union(
            &block([0.0, -30.0, 0.0], [40.0, 30.0, 10.0]),
            &block([0.0, -10.0, 10.0], [40.0, 10.0, 12.0]),
        );
        let b = union(&b, &post([10.0, -11.1, 9.0], 0.5, h + 1.0, 35.0));
        cut(&b, &block([25.0, -16.5, 6.0], [3.0, 2.7, 40.0]))
    };
    let foot = |b: &Brep| edge_at(b, [3.0, -10.0, 10.0]);
    let over: f64 = (0..1000)
        .map(|i| (f64::from(i) + 0.5) * 0.000_2)
        .map(|u| 3.0 * (4.0 - (16.0 - u * u).sqrt()) * 0.000_2)
        .sum();
    for (h, inside) in [(0.3, 0.3), (1.5, 1.5), (3.5, 2.9)] {
        let b = step(h);
        let o = chamfer(&b, &[foot(&b)], 4.0).unwrap();
        let want = 320.0 - 0.06 - FRAC_PI_4 * inside;
        takes(&format!("chamfer over {h}"), &b, &o, -want, 1e-9);
    }
    let b = step(0.5);
    let o = round(&b, &[foot(&b)], 4.0).unwrap();
    let want = (1.0 - FRAC_PI_4) * 640.0 - over - FRAC_PI_4 * 0.5;
    takes("round over 0.5", &b, &o, -want, 1e-9);
    let b = cut(&step(0.0), &post([10.0, -11.1, -1.0], 0.5, 12.0, 35.0));
    let o = chamfer(&b, &[foot(&b)], 4.0).unwrap();
    takes("hole", &b, &o, -(320.0 - 0.06 - FRAC_PI_4 * 2.9), 1e-9);
}

/// A round of 2 on half a block's top edge, ending where a rib's corner touches the edge at a
/// square crease, is the same however the block is turned.
#[test]
fn a_round_ending_at_a_square_crease_builds_at_any_turn() {
    let mut first = None;
    for turn in [0.0, 30.0, 61.0, 62.0, 133.0] {
        let f = frame([0.0; 3], UP, turned(turn));
        let base = polygon(&[[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], [0.0, 20.0]]);
        let rib = polygon(&[[20.0, 0.0], [32.0, 9.0], [20.0, 15.5]]);
        let b = union(
            &extrude_in(&f, base, vec![], 0.0, 10.0),
            &extrude_in(&f, rib, vec![], 10.0, 15.0),
        );
        let [c, s, _] = turned(turn);
        let o = round(&b, &[edge_at(&b, [10.0 * c, 10.0 * s, 10.0])], 2.0).unwrap();
        let took = vol(&b) - vol(&o);
        takes(
            &format!("turned {turn}"),
            &b,
            &o,
            *first.get_or_insert(took),
            1e-9,
        );
    }
}

/// The rim of an ellipse-cut plate: at `s` in from a rim of perimeter `P` the section has lost
/// `P s - pi s^2`, so a chamfer `c` takes `P c^2 / 2 - pi c^3 / 3`.
#[test]
fn the_rim_of_an_ellipse_cut_plate_is_chamfered() {
    let (a, b, c) = (17.0_f64, 11.201_f64, 0.4_f64);
    let step = 2.0 * PI / 20_000.0;
    let perimeter: f64 = (0..20_000)
        .map(|i| fmath::sin_cos((f64::from(i) + 0.5) * step))
        .map(|(s, c)| fmath::hypot(a * s, b * c) * step)
        .sum();
    let half = |s: f64| Segment::Ellipse {
        centre: p2(0.0, 0.0),
        major: Vec2::new(a, 0.0),
        ratio: b / a,
        start: p2(s * a, 0.0),
        end: p2(-s * a, 0.0),
        sense: Sense::Forward,
    };
    let e = extrude_xy(vec![half(1.0), half(-1.0)], vec![], 0.0, 2.152);
    let o = chamfer(&e, &chain(&e, &[edge_at(&e, [0.0, b, 2.152])]), c).unwrap();
    let want = perimeter * c * c / 2.0 - PI * c * c * c / 3.0;
    takes("ellipse", &e, &o, want, 1e-5);
}

/// A notch of half angle `t`, `tan t = 7 / 24`, in a block's side, its walls 5 long and in one or
/// two pieces, both walls' top edges chamfered `d`. The two run on behind the apex to where they
/// meet, `d / tan t`: `2 (5 d^2 / 2 + d^3 (24 / 7 + 7 / 24) / 6)` goes.
/// In either order of the picks. On nets the mitre at the apex may be refused by name; what is built
/// is the same.
#[test]
fn a_notch_s_two_walls_are_chamfered_to_where_they_meet() {
    let wall = |l: f64, s: f64| [12.0 + l * 0.96, s * l * 0.28];
    for first in [5.0, 0.3] {
        let mut at = vec![[0.0, -8.0], [16.8, -8.0], wall(5.0, -1.0)];
        if first < 5.0 {
            at.push(wall(first, -1.0));
        }
        at.push(wall(0.0, 1.0));
        if first < 5.0 {
            at.push(wall(first, 1.0));
        }
        at.extend([wall(5.0, 1.0), [16.8, 8.0], [0.0, 8.0]]);
        let b = extrude_xy(polygon(&at), vec![], 0.0, 10.0);
        let mut tops = Vec::new();
        for l in if first < 5.0 {
            vec![0.15, 3.0]
        } else {
            vec![3.0]
        } {
            for s in [-1.0, 1.0] {
                let [x, y] = wall(l, s);
                tops.push([x, y, 10.0]);
            }
        }
        let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
        let nets = scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body;
        for (kind, b) in [("planes", &b), ("nets", &nets)] {
            let mut picks: Vec<EdgeId> = tops.iter().map(|&p| edge_at(b, p)).collect();
            for order in ["as listed", "the other way"] {
                for d in [0.2, 1.5] {
                    let case = format!("{first} {d} {kind} {order}");
                    let o = match chamfer(b, &picks, d) {
                        Ok(o) => o,
                        Err(InsertError::Mitre { .. }) if kind == "nets" => continue,
                        Err(e) => panic!("{case}: {e:?}"),
                    };
                    let want = 5.0 * d * d + d * d * d / 3.0 * (24.0 / 7.0 + 7.0 / 24.0);
                    takes(&case, b, &o, want, 1e-9);
                }
                picks.reverse();
            }
        }
    }
}
