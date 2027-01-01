// Written for solidcorex. Apache-2.0.
//! A chamfer or a round whose contact line the walls at its edge's ends, carried on over the edge,
//! take whole is its section between the two ends' planes, at every size, and says that the line is gone
//! (row `PF9124`; row `PF8852` refused it). On an edge in pieces a plane that runs past the end's own piece is
//! refused, naming the size that stays in it (row `PF8942`).
//!
//! The top edge from (0, 0) to (0, 10) of a prism 20 high, the wall at an end turning outwards by
//! `e` over 5 (11.3 degrees at `e` 1): its plane, carried on into the part, meets the top at
//! `y = 10 - 5 x / e`. What a blend of size `d` takes is `int_0^d (10 - s x) h(x) dx`, `s` the
//! turned walls' slopes together and `h` the section's height at `x`: `d - x` for a chamfer,
//! `d - sqrt(d^2 - (d - x)^2)` for a round. Its contact line on the top has `10 - s d` left, so
//! nothing at `d = 10 / s`; past that the integral stops where the planes meet, at `x = 10 / s`: 43.33
//! for a chamfer of 5 at `e` 1, where the edge's own length would give 125.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, GeomError, InsertError, Size, blend_with};
use scx_bodyq::{faces_at, nurbs_twin};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FinishCause, GeometryCause};
use scx_local::split_edge;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_surface::blend::{Rho, Section};
use scx_surface::{Plane, Surface};

use crate::sc::{chain, edge_at, extrude_in, extrude_xy, mm, p3, polygon, sound, vol, with_cx};

const LENGTH: f64 = 10.0;

fn prism(outline: &[[f64; 2]]) -> Brep {
    extrude_xy(polygon(outline), Vec::new(), 0.0, 20.0)
}

/// The wall at the edge's far end turned out by `e` over 5.
fn one_end(e: f64) -> Brep {
    prism(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 15.0],
        [-e, 15.0],
        [0.0, 10.0],
    ])
}

/// The walls at both ends turned out so.
fn both_ends(e: f64) -> Brep {
    prism(&[
        [0.0, 0.0],
        [-e, -5.0],
        [10.0, -5.0],
        [10.0, 15.0],
        [-e, 15.0],
        [0.0, 10.0],
    ])
}

/// The far wall turned out by 1 over 5, the near one leaning out by 2 over 1.
fn leaning_out() -> Brep {
    prism(&[
        [0.0, 0.0],
        [10.0, -20.0],
        [10.0, 15.0],
        [-1.0, 15.0],
        [0.0, 10.0],
    ])
}

fn blended(
    b: &Brep,
    edges: &[EdgeId],
    round: bool,
    d: f64,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    both(b, edges, round, d, proofs).map(|x| x.0)
}

/// The round or chamfer of `d` along `edges`, and the size its contact is told to go at.
fn both(
    b: &Brep,
    edges: &[EdgeId],
    round: bool,
    d: f64,
    proofs: Proofs,
) -> Result<(Brep, Option<f64>), InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    asked(b, edges, (size, section), proofs)
}

/// `edges` blended by `size` on `section`, and the size up to which the blend keeps its contact, where told.
fn asked(
    b: &Brep,
    edges: &[EdgeId],
    (size, section): (Size, Section),
    proofs: Proofs,
) -> Result<(Brep, Option<f64>), InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop, trace) = (Scratch::new(), Stop::new(), NoTrace);
    let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
    let done = blend_with(b, &[ask], &BlendOptions::default(), &mut cx)?.done;
    let lost = done.report.warnings.iter().find_map(|w| match w.kind {
        WarningKind::BlendLostContact { up_to, .. } => Some(up_to.expect("read").mm()),
        _ => None,
    });
    Ok((done.body, lost))
}

/// `int (l - s x) h(x) dx` from 0 to `d`, or to where the ends meet on an edge `l` long; at `x = d (1 - cos t)` a
/// round is `d (1 - sin t)` high.
fn takes_on(l: f64, round: bool, s: f64, d: f64) -> f64 {
    let to = d.min(l / s);
    if !round {
        let (one, first) = (
            d * to - to * to / 2.0,
            d * to * to / 2.0 - to * to * to / 3.0,
        );
        return l * one - s * first;
    }
    let n = 100_000;
    let step = fmath::acos(1.0 - to / d) / f64::from(n);
    (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * step;
            let (up, x) = (fmath::sin(t), d * (1.0 - fmath::cos(t)));
            (l - s * x) * d * (1.0 - up) * d * up * step
        })
        .sum()
}

/// [`takes_on`] the edges here.
fn takes(round: bool, s: f64, d: f64) -> f64 {
    takes_on(LENGTH, round, s, d)
}

/// The closed form at every size, and told of from the one on at which the ends meet.
fn check(what: &str, b: &Brep, s: f64, proofs: Proofs) {
    let limit = LENGTH / s;
    let picked = edge_at(b, [0.0, 5.0, 20.0]);
    let along = chain(b, &[picked]);
    for round in [false, true] {
        for edges in [&[picked][..], &along[..]] {
            for d in [
                0.25 * limit,
                limit - 0.02,
                limit - 0.001,
                limit,
                limit + 0.01,
                1.5 * limit,
                9.9,
            ] {
                let case = format!("{what} {proofs:?} round {round} d {d}");
                let got = both(b, edges, round, d, proofs);
                let (done, lost) = got.unwrap_or_else(|x| panic!("{case}: {x:?}"));
                sound(&case, &done);
                let (took, want) = (vol(b) - vol(&done), takes(round, s, d));
                assert!(
                    (took - want).abs() < 1e-5,
                    "{case}: {took}, expected {want}"
                );
                // (at the limit itself either is right)
                if (d - limit).abs() > 1e-9 {
                    assert_eq!(lost.is_some(), d > limit, "{case}: told {lost:?}");
                }
                assert!(
                    lost.is_none_or(|at| (at - limit).abs() < 1e-4 * limit),
                    "{case}: told {lost:?}"
                );
            }
        }
    }
}

#[test]
fn a_blend_the_next_walls_plane_takes_whole_is_what_the_ends_leave() {
    // (the slope is 5 / e)
    for (e, d, want) in [
        (1.0, 5.0, 43.333_333),
        (1.0, 9.9, 92.333_333),
        (2.0, 5.0, 73.333_333),
    ] {
        assert!((takes(false, 5.0 / e, d) - want).abs() < 1e-5, "{e} {d}");
    }
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for e in [1.0, 2.0] {
            check(&format!("one end {e}"), &one_end(e), 5.0 / e, proofs);
            check(&format!("both ends {e}"), &both_ends(e), 10.0 / e, proofs);
        }
    }
}

/// A round on the first body and a chamfer on the second, a size either side of the limit each: a
/// net's blend under Prove takes seconds.
#[test]
fn the_same_part_as_nurbs_takes_the_same() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (b, s, round, past) in [
            (one_end(2.0), 2.5, true, 1.01),
            (both_ends(2.0), 5.0, false, 1.5),
        ] {
            let twin = nurbs_twin(&b, &[]).unwrap().body;
            let edges = [edge_at(&twin, [0.0, 5.0, 20.0])];
            let limit = LENGTH / s;
            for d in [limit - 0.02, past * limit] {
                let case = format!("{proofs:?} round {round} d {d}");
                let done = blended(&twin, &edges, round, d, proofs)
                    .unwrap_or_else(|x| panic!("{case}: {x:?}"));
                let (took, want) = (vol(&twin) - vol(&done), takes(round, s, d));
                assert!(
                    (took - want).abs() < 1e-5,
                    "{case}: {took}, expected {want}"
                );
            }
        }
    }
}

/// The first body a hundred times as large, its far wall 5 to 0.02 long and carried on 400, turned
/// and moved off the axes, as nets: right at every length and size, either side of the limit. A net's own rounding and the hair the plane read for it stands off it, carried that
/// far, are no turn of the wall.
#[test]
fn a_short_wall_of_a_turned_net_ends_the_blend_on_the_same_plane() {
    let f = Frame::new(
        p3([700.3, -411.7, 93.1]),
        Vec3::new(0.3, -0.5, 0.77),
        Vec3::new(0.77, 0.6, 0.1),
    )
    .unwrap();
    for short in [5.0, 0.5, 0.05, 0.02] {
        let outline = [
            [0.0, 0.0],
            [1000.0, 0.0],
            [1000.0, 1000.0 + short],
            [-0.4 * short, 1000.0 + short],
            [0.0, 1000.0],
        ];
        let b = extrude_in(&f, polygon(&outline), Vec::new(), 0.0, 1000.0);
        let on = f.to_world(p3([0.0, 500.0, 1000.0]));
        let twin = nurbs_twin(&b, &[]).unwrap().body;
        let edge = edge_at(&twin, [on.x, on.y, on.z]);
        for d in [390.0, 400.5, 600.0, 900.0] {
            let done = blended(&twin, &[edge], true, d, Proofs::Sample)
                .unwrap_or_else(|x| panic!("{short} {d}: {x:?}"));
            let (took, want) = (vol(&twin) - vol(&done), takes_on(1000.0, true, 2.5, d));
            assert!(
                (took - want).abs() < 1e-6 * want,
                "{short} {d}: {took}, expected {want}"
            );
        }
    }
}

/// The wall at the near end leans out, so the line is longer there than the edge: `10 + 2 x` less
/// `5 x`. The far wall's plane passes the whole edge from d 2 on, and the chamfer keeps a contact
/// line up to 10 / 3.
#[test]
fn a_line_longer_than_its_edge_counts_whole() {
    check("leaning out", &leaning_out(), 3.0, Proofs::Sample);
}

/// Walls that stand where the blend ends take nothing it had: a corner of 90 degrees cut across, its
/// two walls closing on a point 5 in.
#[test]
fn walls_that_close_on_a_point_do_not_refuse() {
    let b = prism(&[[0.0, 0.0], [5.0, 5.0], [0.0, 10.0]]);
    let edge = edge_at(&b, [0.0, 5.0, 20.0]);
    for d in [1.0, 4.0, 4.9] {
        let done = blended(&b, &[edge], false, d, Proofs::Sample).unwrap();
        sound(&format!("closing walls {d}"), &done);
        let (took, want) = (vol(&b) - vol(&done), takes(false, 2.0, d));
        assert!((took - want).abs() < 1e-6, "{d}: {took}, expected {want}");
    }
}

/// A bar that ends square: the chamfer is the edge's length long at every size.
#[test]
fn square_ends_do_not_refuse() {
    let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let edge = edge_at(&b, [0.0, 5.0, 20.0]);
    for d in [5.0, 9.9] {
        let done = blended(&b, &[edge], false, d, Proofs::Sample).unwrap();
        let took = vol(&b) - vol(&done);
        assert!((took - takes(false, 0.0, d)).abs() < 1e-6, "{d}: {took}");
    }
}

/// `b` with the faces through each point of `at` cut in two by the plane y = 4, across the edge.
fn divided(b: &Brep, at: &[[f64; 3]]) -> Brep {
    let mut b = b.clone();
    for &p in at {
        let on = faces_at(&b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap();
        let face = on.first().unwrap().1;
        let tool = Surface::Plane(Plane::new(
            Frame::new(p3([0.0, 4.0, 0.0]), Vec3::Y, Vec3::X).unwrap(),
        ));
        b = with_cx(|cx| split_faces(&b, &[face], &[Tool::Surface(&tool)], cx))
            .unwrap()
            .body;
    }
    b
}

/// Whether the two pieces of the edge hold the top and the wall in the same order.
fn same_order(b: &Brep, [first, second]: [EdgeId; 2]) -> bool {
    let top_first = |e: EdgeId| {
        let first = b.edge(e).unwrap().fins().next().unwrap().face;
        let Surface::Plane(p) = b.face(first).unwrap().surface() else {
            panic!("no plane");
        };
        p.frame().z().as_vec().z.abs() > 0.5
    };
    top_first(first) == top_first(second)
}

/// `edges` refused a round or chamfer of size `d`, naming a size within a micron of `fits`.
fn refused(case: &str, b: &Brep, edges: &[EdgeId], (round, d): (bool, f64), fits: f64) {
    match blended(b, edges, round, d, Proofs::Sample) {
        Err(InsertError::Geom {
            cause: GeomError::PassesOverEndFace { fits: named, .. },
            ..
        }) => assert!(
            (named - fits).abs() < 1e-3,
            "{case}: {named}, expected {fits}"
        ),
        Ok(x) => panic!("{case}: built, {} taken", vol(b) - vol(&x)),
        Err(x) => panic!("{case}: {x:?}"),
    }
}

/// `edges` given a round or chamfer of size `d`: sound, and `want` taken.
fn takes_all(case: &str, b: &Brep, edges: &[EdgeId], (round, d): (bool, f64), want: f64) {
    let done =
        blended(b, edges, round, d, Proofs::Sample).unwrap_or_else(|x| panic!("{case}: {x:?}"));
    sound(case, &done);
    let took = vol(b) - vol(&done);
    assert!(
        (took - want).abs() < 1e-5,
        "{case}: {took}, expected {want}"
    );
}

/// The top, the wall or both divided across the edge at 4 of its 10, both pieces picked, the faces of the
/// two in the same order and in the other. While the plane of a turned wall stays in the piece at its
/// end, what is taken is the whole edge's; past it (row `PF8942`) and where nothing is left of the whole
/// edge it is refused, naming the size that stays in the piece, which builds.
#[test]
fn a_plane_past_its_piece_of_a_divided_edge_is_refused() {
    let (top, wall) = ([5.0, 4.0, 20.0], [0.0, 4.0, 10.0]);
    let mut orders = [0; 2];
    // each with the slopes' sum, and the size at which a plane reaches the end of its piece
    for (name, whole, s, own) in [
        ("one end", one_end(1.0), 5.0, 1.2),
        ("both ends", both_ends(1.0), 10.0, 0.8),
        ("leaning out", leaning_out(), 3.0, 1.2),
    ] {
        for (which, at) in [
            ("top", &[top][..]),
            ("wall", &[wall][..]),
            ("both", &[top, wall][..]),
            ("both, wall first", &[wall, top][..]),
        ] {
            let b = divided(&whole, at);
            let picks = [edge_at(&b, [0.0, 2.0, 20.0]), edge_at(&b, [0.0, 7.0, 20.0])];
            assert_ne!(picks[0], picks[1]);
            orders[usize::from(same_order(&b, picks))] += 1;
            let limit = LENGTH / s;
            let case = |d: f64| format!("{name}, {which} divided, d {d}");
            for edges in [picks, [picks[1], picks[0]]] {
                for d in [0.5 * own, own - 0.01] {
                    takes_all(&case(d), &b, &edges, (false, d), takes(false, s, d));
                }
                for d in [own + 0.02, 0.75 * limit, 0.95 * limit, limit, 1.5 * limit] {
                    if d > own {
                        refused(&case(d), &b, &edges, (false, d), own - 0.01);
                    }
                }
            }
        }
    }
    assert!(orders.iter().all(|n| *n > 0), "orders {orders:?}");
}

/// The edge cut by a vertex alone, its faces whole: the same, for a round too.
#[test]
fn a_plane_past_a_vertex_on_the_edge_is_refused() {
    for (name, whole, s, own) in [
        ("one end", one_end(1.0), 5.0, 1.2),
        ("both ends", both_ends(1.0), 10.0, 0.8),
        ("leaning out", leaning_out(), 3.0, 1.2),
    ] {
        let e = edge_at(&whole, [0.0, 5.0, 20.0]);
        let edge = whole.edge(e).unwrap();
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            panic!("no curve");
        };
        let y = [edge.start().point().y, edge.end().point().y];
        let t = interval.min() + (4.0 - y[0]) / (y[1] - y[0]) * (interval.max() - interval.min());
        let b = with_cx(|cx| split_edge(&whole, e, t, cx))
            .unwrap()
            .done
            .body;
        let picks = [edge_at(&b, [0.0, 2.0, 20.0]), edge_at(&b, [0.0, 7.0, 20.0])];
        assert_ne!(picks[0], picks[1]);
        let limit = LENGTH / s;
        for round in [false, true] {
            let case = |d: f64| format!("{name}, a vertex, round {round}, d {d}");
            for d in [0.5 * own, own - 0.01] {
                takes_all(&case(d), &b, &picks, (round, d), takes(round, s, d));
            }
            for d in [own + 0.02, 0.95 * limit, limit, 1.5 * limit] {
                refused(&case(d), &b, &picks, (round, d), own - 0.01);
            }
        }
    }
}

/// The part of [`one_end`] (1 in 5) under a plane through the edge that falls 3 in 4 from it.
fn tilted() -> Brep {
    let tall = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 15.0],
            [-1.0, 15.0],
            [0.0, 10.0],
        ]),
        Vec::new(),
        0.0,
        40.0,
    );
    let ring = polygon(&[[-10.0, -27.5], [-10.0, -60.0], [40.0, -60.0], [40.0, 10.0]]);
    let over = Frame::new(p3([0.0, -50.0, 0.0]), Vec3::Y, Vec3::X).unwrap();
    let over = extrude_in(&over, ring, vec![], 0.0, 100.0);
    with_cx(|cx| boolean(&tall, &over, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The top falling 3 in 4 from the edge: the edge is not square. The chamfer's foot on the top goes in 0.8 per
/// unit of its distance, so the wall's plane takes 4 of the line per unit and meets the other end at 2.5.
#[test]
fn an_edge_that_is_not_square_keeps_what_the_ends_leave() {
    let b = tilted();
    let picks = [edge_at(&b, [0.0, 5.0, 20.0])];
    for d in [1.0, 2.0, 2.4] {
        let want = 0.4 * d * d * (LENGTH - 4.0 * d / 3.0);
        takes_all(&format!("tilted, {d}"), &b, &picks, (false, d), want);
    }
    for d in [2.5, 3.0] {
        let want = 10.0 * d - 25.0 / 3.0;
        takes_all(&format!("tilted, {d}"), &b, &picks, (false, d), want);
    }
}

/// A chamfer with a conic section between the same feet, a parabola: it leaves a sixth of the feet's
/// square, its first moment along the top a thirtieth. Under the limit it takes its closed form; at the
/// limit and past it is refused by name, by the routes themselves: the crease trim takes no conic.
#[test]
fn a_conic_chamfer_is_refused_from_the_same_size() {
    for (name, b, s) in [
        ("one end", one_end(1.0), 5.0),
        ("both ends", both_ends(1.0), 10.0),
        ("leaning out", leaning_out(), 3.0),
    ] {
        let picks = [edge_at(&b, [0.0, 5.0, 20.0])];
        let limit = LENGTH / s;
        let conic = |d: f64| {
            let size = Size::Chamfer(Chamfer::Equal(mm(d)));
            let section = Section::Conic(Rho::new(0.5).unwrap());
            asked(&b, &picks, (size, section), Proofs::Sample).map(|x| x.0)
        };
        for d in [0.5 * limit, 0.95 * limit] {
            let done = conic(d).unwrap_or_else(|x| panic!("{name}, conic, {d}: {x:?}"));
            sound(&format!("{name}, conic, {d}"), &done);
            let want = d * d * (LENGTH / 6.0 - s * d / 30.0);
            let took = vol(&b) - vol(&done);
            assert!(
                (took - want).abs() < 2e-5,
                "{name}, conic, {d}: {took}, expected {want}"
            );
        }
        for d in [limit, 1.02 * limit, 2.5 * limit] {
            match conic(d) {
                Err(InsertError::Geom {
                    cause: GeomError::Empty { .. } | GeomError::RunOut { .. },
                    ..
                }) => {}
                // the two ends meet in a point there: the foot between them has no length left
                Err(InsertError::Finish(cause, _)) if name == "both ends" && d <= limit => {
                    let FinishCause::Geometry(GeometryCause::EdgeTooShort { length, .. }) = *cause
                    else {
                        panic!("{name}, conic, {d}: {cause:?}")
                    };
                    assert_eq!(length.mm(), 0.0);
                }
                Ok(x) => panic!("{name}, conic, {d}: built, {} taken", vol(&b) - vol(&x)),
                Err(x) => panic!("{name}, conic, {d}: {x:?}"),
            }
        }
    }
}
