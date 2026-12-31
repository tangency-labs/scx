// Written for solidcorex. Apache-2.0.
//! One picked piece of an edge an opening splits (row `PF7443`, Brett D161): the blend ends on the
//! opening's wall, and the part of it that passes beside the opening in one flat face; the piece
//! past the opening stays sharp.
//!
//! What a blend takes is the integral over its section of the way along the edge to its end: to
//! the wall where a line along the edge meets it, else to the plane halfway through the wall's gap.
//! For a wall of radius `b` (`b - k h` at height `h`, `k` the tangent of a cone's half angle)
//! about the unit `a` through (30, 0, 20), a line at `p` across the edge meets it where
//! `|q|^2 - (q.a)^2 = (b - k q.a)^2`, `q = p + x e`: `x = m -+ sqrt(d)`, and `m` is the plane.
//! The numbers below are that integral by Gauss' rule on panels parted where `d` changes sign,
//! in a program apart from the blend; those of the cylinders square to the edge agree with a second one
//! to 5e-7.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BesideWhy, BlendAsk, BlendOptions, Blended, GeomError, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{Net, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, edge_at, frame, mm, sound, union, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LEFT: [f64; 3] = [14.7, 0.0, 20.0];
const RIGHT: [f64; 3] = [45.3, 0.0, 20.0];
/// The bore's radius on the edge.
const BORE: f64 = 0.602;

fn blended(
    b: &Brep,
    at: &[[f64; 3]],
    round: bool,
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges: Vec<EdgeId> = at.iter().map(|p| edge_at(b, *p)).collect();
    let ask: BlendAsk = if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    };
    scx_blend::blend_with(
        b,
        &[ask],
        &BlendOptions::default(),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// `asks` in one call.
fn asked(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = scx_blend::blend_with(b, asks, opts, &mut cx)
        .unwrap_or_else(|e| panic!("{asks:?} {proofs:?}: {e:?}"));
    sound("asked together", &done.done.body);
    done.done.body
}

/// The axis of the opening: `lean` degrees down from the top, `along` degrees along the edge; and
/// the direction its seam lies in, `seam` round from the edge's side.
fn axes(lean: f64, along: f64, seam: f64) -> ([f64; 3], [f64; 3]) {
    let [s, sa, sin] = [lean.to_radians(), along.to_radians(), seam].map(fmath::sin);
    let [c, ca, cos] = [lean.to_radians(), along.to_radians(), seam].map(fmath::cos);
    let (u, w) = ([ca, -sa * c, sa * s], [0.0, s, c]);
    (
        [sa, ca * c, -ca * s],
        [0, 1, 2].map(|i| cos * u[i] + sin * w[i]),
    )
}

/// A bore through (30, 0, 20), or its cone (radius `BORE` there, less by `k` a mm inward, down to
/// 0.202 and then a bore of that radius).
fn opening(lean: f64, along: f64, seam: f64, k: f64) -> Brep {
    let (d, x) = axes(lean, along, seam);
    let from = |l: f64| frame([30.0 - l * d[0], -l * d[1], 20.0 - l * d[2]], d, x);
    if k == 0.0 {
        return with_cx(|cx| {
            scx_make::cylinder(&from(11.0), mm(BORE), mm(100.0), cx)
                .unwrap()
                .body
        });
    }
    let (back, to) = if k > 0.0 { (8.0, 0.4 / k) } else { (2.0, 43.0) };
    let cone = with_cx(|cx| {
        scx_make::cone(
            &from(back),
            [mm(BORE + k * back), mm(BORE - k * to)],
            mm(back + to),
            cx,
        )
        .unwrap()
        .body
    });
    if k > 0.0 {
        let bore = with_cx(|cx| {
            scx_make::cylinder(&from(back), mm(0.202), mm(100.0), cx)
                .unwrap()
                .body
        });
        union(&cone, &bore)
    } else {
        cone
    }
}

fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// `body` blended is sound, has taken (or on a concave edge given) `truth`, owes no retry, and the
/// piece past the opening is the edge it was.
fn ends_right(case: &str, body: &Brep, pick: [f64; 3], round: bool, size: f64, truth: f64) {
    let other = edge_at(body, if pick == LEFT { RIGHT } else { LEFT });
    for proofs in MODES {
        let case = format!("{case}, {proofs:?} round {round} {size} at {}", pick[0]);
        let done =
            blended(body, &[pick], round, size, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(&case, &done.done.body);
        let took = (vol(body) - vol(&done.done.body)).abs();
        assert!((took - truth).abs() < 3e-6, "{case}: {took}, not {truth}");
        let [still] = done.done.changes.edges.kept(other)[..] else {
            panic!("{case}: the other piece is no longer one edge");
        };
        let ends = |b: &Brep, e: EdgeId| {
            let mut at = b
                .edge(e)
                .unwrap()
                .ends()
                .map(|v| b.vertex(v).unwrap().point());
            at.sort_by(|p, q| p.x.total_cmp(&q.x));
            at
        };
        let (was, is) = (ends(body, other), ends(&done.done.body, still));
        for (p, q) in was.iter().zip(is) {
            assert!(p.distance(q) < 1e-7, "{case}: the other piece moved");
        }
    }
}

/// A bore through the edge, leaning into the part and along the edge, wherever its seam lies. The
/// end grows from the size the blend first passes the bore at (0.64065 at 20 degrees).
#[test]
fn a_piece_beside_a_bore_ends_on_its_wall_and_in_a_flat() {
    for (round, by_size, along) in [
        (
            true,
            [2.586273, 10.703090, 57.331859],
            [10.753605, 10.597742],
        ),
        (
            false,
            [6.029722, 24.992516, 133.893845],
            [25.208175, 24.666251],
        ),
    ] {
        let body = cut(&plain(), &opening(20.0, 0.0, 1.0, 0.0));
        for (size, truth) in [0.64, 1.3, 3.0].into_iter().zip(by_size) {
            ends_right("lean 20", &body, LEFT, round, size, truth);
        }
        let body = cut(&plain(), &opening(20.0, 30.0, 0.0, 0.0));
        for (pick, truth) in [LEFT, RIGHT].into_iter().zip(along) {
            ends_right("along 30", &body, pick, round, 1.3, truth);
        }
    }
}

/// A cone narrowing or widening into the part, leaning both ways: the plane passes through its
/// apex and does not hold its axis.
#[test]
fn a_piece_beside_a_cone_ends_on_its_wall_and_in_a_flat() {
    let k = fmath::tan(10.0_f64.to_radians());
    for (round, narrow, wide) in [(true, 6.343952, 25.498628), (false, 14.851758, 59.682537)] {
        let body = cut(&plain(), &opening(20.0, 20.0, 0.0, k));
        ends_right("narrowing", &body, LEFT, round, 1.0, narrow);
        let body = cut(&plain(), &opening(20.0, 20.0, 0.0, -k));
        ends_right("widening", &body, LEFT, round, 2.0, wide);
    }
}

/// The same bore at the foot of a wall (the blend gives material), and through the edge between a
/// half rod's flat and its round side.
#[test]
fn a_piece_at_a_foot_and_beside_a_round_side_ends_so_too() {
    let foot = union(&plain(), &block([0.0, -10.0, 0.0], [60.0, 10.0, 40.0]));
    let body = cut(&foot, &opening(20.0, 0.0, 0.0, 0.0));
    for (round, truth) in [(true, 25.528486), (false, 59.773728)] {
        ends_right("foot", &body, RIGHT, round, 2.0, truth);
    }
    let f = frame([0.0, 30.0, 20.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let bar = with_cx(|cx| scx_make::cylinder(&f, mm(30.0), mm(60.0), cx).unwrap().body);
    let rod = common(&bar, &block([-1.0, -1.0, -20.0], [62.0, 62.0, 40.0]));
    let body = cut(&rod, &opening(20.0, 0.0, 1.0, 0.0));
    ends_right("rod", &body, RIGHT, true, 1.3, 11.476762);
}

/// The slot one deep at x 30, its walls leaning `lean` degrees toward each other downward.
fn leaning_slot(lean: f64) -> Brep {
    let t = fmath::tan(lean.to_radians());
    let corners = [
        [29.0 - 5.0 * t, -5.0],
        [31.0 + 5.0 * t, -5.0],
        [31.0 - t, 1.0],
        [29.0 + t, 1.0],
    ]
    .map(|[x, y]: [f64; 2]| Point2::new(x, y));
    with_cx(|cx| {
        let sides = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0, -1.0, 20.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(40.0)), cx)
            .unwrap()
            .body
    })
}

/// A slot one deep whose walls lean 20 degrees toward each other: under its floor the blend ends
/// on the wall's own plane carried on. The section is `r^2 / 2` or `(1 - pi/4) r^2`, its
/// middle `r / 3` or `(5/6 - pi/4) / (1 - pi/4) r` down; the end at `29 + tan 20` of that.
#[test]
fn a_piece_at_a_leaning_flat_wall_ends_on_its_plane_under_the_floor() {
    let t = fmath::tan(20.0_f64.to_radians());
    let body = cut(&plain(), &leaning_slot(20.0));
    let quarter = core::f64::consts::FRAC_PI_4;
    let (r, down) = (2.0, (5.0 / 6.0 - quarter) / (1.0 - quarter));
    let rounded = (1.0 - quarter) * r * r * (29.0 + t * r * down);
    for pick in [LEFT, RIGHT] {
        ends_right("slot", &body, pick, true, r, rounded);
        ends_right(
            "slot",
            &body,
            pick,
            false,
            r,
            0.5 * r * r * (29.0 + t * r / 3.0),
        );
    }
}

/// `body` with the net of `f`, a flat one, raised to degree 2 and its one inner point `by` off the
/// plane: its border stays.
fn bulged(b: &Brep, f: FaceId, by: f64) -> Brep {
    let Surface::Nurbs(n) = b.face(f).unwrap().surface() else {
        panic!("no net")
    };
    let n = n
        .elevate(ParamAxis::U, 1)
        .unwrap()
        .elevate(ParamAxis::V, 1)
        .unwrap();
    let mut p = n.points().clone().into_points();
    assert_eq!(p.len(), 9);
    let at = |i: usize| Vec3::new(p[i][0], p[i][1], p[i][2]);
    let normal = (at(2) - at(0)).cross(at(6) - at(0)).normalized().unwrap();
    let off = Vec3::from(normal) * by;
    p[4] = [p[4][0] + off.x, p[4][1] + off.y, p[4][2] + off.z];
    let n = n.with_points(Net::new(3, 3, p).unwrap()).unwrap();
    let mut draft = b.edit();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(n));
    draft.finish(&Document::default()).unwrap().0
}

/// Such a slot, 10 degrees, on spline copies with promotion off: a wall whose whole net is seen flat
/// is the ordinary blend's, which carries it on along itself, and no plane is read from it. One that
/// bulges inside its border is refused by name, and so is a flat one between two stored planes, on
/// which that blend ends square at the wall's foot (58 for 58.235).
#[test]
fn a_leaning_flat_wall_of_a_spline_copy_is_the_ordinary_blends_with_promotion_off() {
    let t = fmath::tan(10.0_f64.to_radians());
    let drawn = cut(&plain(), &leaning_slot(10.0));
    let all: Vec<FaceId> = drawn.faces().map(scx_brep::Face::id).collect();
    let twin = scx_bodyq::nurbs_twin_of(&drawn, &all).unwrap().body;
    // the walls: from the top at 29 and 31 to the floor at `t` farther in
    let wall = |x: f64, to: f64| {
        let of = |p: scx_num::vector3d::Point3| {
            (p.z - 20.0).abs() < 1e-9 && (p.x - x).abs() < 1e-9
                || (p.z - 19.0).abs() < 1e-9 && (p.x - to).abs() < 1e-9
        };
        let on = |f: &scx_brep::Face<'_>| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .flat_map(|u| u.edge().ends())
                .all(|v| of(drawn.vertex(v).unwrap().point()))
        };
        drawn.faces().find(on).unwrap().id()
    };
    let walls = [wall(29.0, 29.0 + t), wall(31.0, 31.0 - t)];
    let one_net = scx_bodyq::nurbs_twin_of(&drawn, &walls).unwrap().body;
    let truth = 0.5 * 4.0 * (29.0 + t * 2.0 / 3.0);
    for proofs in MODES {
        let off = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        for (pick, wall) in [(LEFT, walls[0]), (RIGHT, walls[1])] {
            let done = blended_under(&twin, &[pick], 2.0, &off)
                .unwrap_or_else(|e| panic!("{proofs:?} {pick:?}: {e:?}"));
            sound(&format!("{proofs:?} {pick:?}"), &done.done.body);
            let v = vol(&twin) - vol(&done.done.body);
            assert!((v - truth).abs() < 1e-4, "{proofs:?}: {v} vs {truth}");
            for (what, b) in [
                ("bulges", &bulged(&twin, wall, 4e-3)),
                ("hollow", &bulged(&twin, wall, -0.4)),
                ("between planes", &one_net),
            ] {
                match blended_under(b, &[pick], 2.0, &off) {
                    Err(InsertError::BesideOpening {
                        why: BesideWhy::FreeForm,
                        ..
                    }) => {}
                    Err(e) => panic!("{what} {proofs:?}: {e:?}"),
                    Ok(d) => panic!("{what} {proofs:?}: took {}", vol(b) - vol(&d.done.body)),
                }
            }
        }
    }
}

/// A block with an opening 20000 wide and `d` deep across its top edge, the walls leaning out by `t`:
/// with the wall at x = 30, the top's one face and the front's.
fn very_wide_opening(t: f64, d: f64) -> (Brep, FaceId, [Vec<FaceId>; 2]) {
    let w = 20000.0;
    let f = frame([30.0, 0.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let wide = [
        [d * t, -d],
        [w - d * t, -d],
        [w + 6.0 * t, 6.0],
        [-6.0 * t, 6.0],
    ];
    let wide = crate::sc::extrude_in(&f, crate::sc::polygon(&wide), vec![], -45.0, 12.0);
    let body = cut(&block([0.0; 3], [90.0 + w, 60.0, 20.0]), &wide);
    // the faces all of whose corners are as asked
    let face = |on: &dyn Fn(scx_num::vector3d::Point3) -> bool| {
        let all = |f: &scx_brep::Face<'_>| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .flat_map(|u| u.edge().ends())
                .all(|v| on(body.vertex(v).unwrap().point()))
        };
        body.faces()
            .filter(all)
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>()
    };
    let wall = face(&|p| (p.x - 30.0).abs() < 0.01 && p.z > 19.0)[0];
    // the opening stops short of the back, so the top is one face past it, spline or not
    let top = face(&|p| (p.z - 20.0).abs() < 1e-9);
    let front = face(&|p| p.y.abs() < 1e-9);
    assert_eq!((top.len(), front.len()), (1, 1));
    (body, wall, [top, front])
}

/// The wall of an opening 20000 wide, leaning 10 degrees, on a net beside one of the edge's faces on
/// its own, promotion off. A millionth of the width is 0.020: a net bulging 0.004 off its plane inside
/// a flat border, its tangent at the pick unmoved, is no flat wall by that much, and is refused by
/// name; the flat one is the ordinary blend's.
#[test]
fn a_wall_beside_a_very_wide_opening_is_flat_to_the_resolution() {
    let r = 0.014_f64;
    let t = fmath::tan(10.0_f64.to_radians());
    let (body, wall, sides) = very_wide_opening(t, 0.5 * r);
    let truth = 0.5 * r * r * (30.0 + t * r / 3.0);
    for side in sides {
        let nets = [vec![wall], side].concat();
        let flat = scx_bodyq::nurbs_twin_of(&body, &nets).unwrap().body;
        for proofs in MODES {
            let off = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let done = blended_under(&flat, &[LEFT], r, &off)
                .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            sound(&format!("{proofs:?}"), &done.done.body);
            let v = vol(&flat) - vol(&done.done.body);
            assert!((v - truth).abs() < 1e-7, "{proofs:?}: {v} vs {truth}");
            // the inner point of nine weighs a quarter at the middle
            match blended_under(&bulged(&flat, wall, 0.016), &[LEFT], r, &off) {
                Err(InsertError::BesideOpening {
                    why: BesideWhy::FreeForm,
                    ..
                }) => {}
                Err(e) => panic!("bulges {proofs:?}: {e:?}"),
                Ok(_) => panic!("bulges {proofs:?}: built"),
            }
        }
    }
}

/// A round of 0.0014 from a shallow square slot, `h` deep, to a wide one whose wall leans 10
/// degrees and is half as deep as the round (row PF10054): it runs out over the shallow slot's low
/// riser at the one end, and ends on the plane of the leaning wall at the other, its lower rail at
/// `30 +- r tan 10`. Without the opening's fill it stopped square at the wall's foot, half as far, 2.3e-11
/// less in volume: the corner tells the two apart.
#[test]
fn a_tiny_round_from_a_shallow_slot_ends_on_the_wide_openings_wall() {
    let r = 0.0014;
    for (w, h, lean) in [
        (20.0, 0.0012, 10.0_f64),
        (20.0, 0.0001, 10.0),
        (20.0, 0.0012, -10.0),
        (20000.0, 0.0012, 10.0),
        (20000.0, 0.0001, 10.0),
    ] {
        let (t, d) = (fmath::tan(lean.to_radians()), 0.5 * r);
        let f = frame([30.0, 0.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let wide = [
            [d * t, -d],
            [w - d * t, -d],
            [w + 6.0 * t, 6.0],
            [-6.0 * t, 6.0],
        ];
        let wide = crate::sc::extrude_in(&f, crate::sc::polygon(&wide), vec![], -45.0, 12.0);
        let body = cut(&block([0.0; 3], [90.0 + w, 30.0, 20.0]), &wide);
        let body = cut(&body, &block([14.0, -1.0, 20.0 - h], [2.0, 40.0, 5.0]));
        let truth = r * r * (1.0 - core::f64::consts::FRAC_PI_4) * 14.0;
        for proofs in MODES {
            let what = format!("{w} {h} {lean} {proofs:?}");
            let done = blended(&body, &[[22.0, 0.0, 20.0]], true, r, proofs)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let out = &done.done.body;
            sound(&what, out);
            let v = vol(&body) - vol(out);
            assert!((v - truth).abs() < 1e-7, "{what}: {v} vs {truth}");
            let at = scx_num::vector3d::Point3::new(30.0 + r * t, 0.0, 20.0 - r);
            assert!(
                out.vertices().any(|v| v.point().distance(at) < 1e-9),
                "{what}: no corner at {at:?}"
            );
        }
    }
}

/// The same wall square to the edge: the flat net's blend ends right on it. A net bulging 0.004, out or
/// in, is less than a millionth of the width off its plane, and the blend does not end square on it as
/// if it were flat: it is refused by name, past the opening's depth.
#[test]
fn a_square_wall_that_bulges_beside_a_very_wide_opening_ends_no_blend_square() {
    let r = 0.014_f64;
    let (body, wall, sides) = very_wide_opening(0.0, 0.5 * r);
    let truth = 0.5 * r * r * 30.0;
    for side in sides {
        let nets = [vec![wall], side].concat();
        let flat = scx_bodyq::nurbs_twin_of(&body, &nets).unwrap().body;
        for proofs in MODES {
            let off = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let done = blended_under(&flat, &[LEFT], r, &off)
                .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            sound(&format!("{proofs:?}"), &done.done.body);
            let v = vol(&flat) - vol(&done.done.body);
            assert!((v - truth).abs() < 1e-7, "{proofs:?}: {v} vs {truth}");
            for by in [0.016, -0.016] {
                match blended_under(&bulged(&flat, wall, by), &[LEFT], r, &off) {
                    Err(InsertError::Geom {
                        cause: GeomError::PastSideEdge { fits, .. },
                        ..
                    }) => assert!((fits - 0.5 * r).abs() < 1e-9, "{fits}"),
                    Err(e) => panic!("{by} {proofs:?}: {e:?}"),
                    Ok(_) => panic!("{by} {proofs:?}: built"),
                }
            }
        }
    }
}

/// The opening is the same wall after the blend: its face keeps its name and its surface, and the
/// rim where it comes out of the part away from the blend is the edges it was.
#[test]
fn the_opening_keeps_its_wall_and_its_far_rim() {
    for (what, lean, along, seam, k) in [
        ("bore", 20.0, 0.0, 1.0, 0.0),
        ("bore along", 20.0, 30.0, 0.0, 0.0),
        ("cone", 20.0, 20.0, 0.0, -0.17632698070846498),
    ] {
        let body = cut(&plain(), &opening(lean, along, seam, k));
        let wall: FaceId = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
            .unwrap()
            .id();
        let far = |b: &Brep| {
            let on = |f: FaceId| {
                b.face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
            };
            let mut rim: Vec<EdgeId> = b
                .edges()
                .filter(|e| e.fins().any(|f| on(f.face)))
                .filter(|e| {
                    e.ends()
                        .into_iter()
                        .all(|v| b.vertex(v).unwrap().point().y > 5.0)
                })
                .map(scx_brep::Edge::id)
                .collect();
            rim.sort_unstable();
            rim
        };
        let rim = far(&body);
        assert!(!rim.is_empty(), "{what}");
        for proofs in MODES {
            let done = blended(&body, &[LEFT], false, 1.3, proofs).unwrap();
            let out = &done.done.body;
            let [still] = done.done.changes.faces.kept(wall)[..] else {
                panic!("{what}: the wall is no longer one face");
            };
            assert_eq!(
                out.face(still).unwrap().surface(),
                body.face(wall).unwrap().surface(),
                "{what}"
            );
            assert_eq!(far(out), rim, "{what} {proofs:?}: the far rim");
            assert!(!done.made.iter().any(|m| m.face() == still), "{what}");
            let owes = |o: Owed| {
                done.done.report.warnings.iter().any(|w| {
                    format!("{w:?}").contains(o.name())
                        && matches!(w.entity, Entity::Face(_) | Entity::Edge(_))
                })
            };
            assert!(!owes(Owed::PinRetry), "{what}");
            // the cone's filling is cut on the Boolean's second walk (`PF1251`)
            assert!(what == "cone" || !owes(Owed::ScxRetry), "{what}");
        }
    }
}

/// What lies beside or behind the opening where the flat end would: another bore, a boss, a slot
/// close behind the edge. Refused by name; a blind bore's floor within the blend too, with the
/// size that stays clear of it. (Something standing in the opening is the ordinary blend's:
/// `pin_c28_run_out`.)
#[test]
fn a_flat_end_that_would_meet_something_else_is_refused_by_name() {
    let body = cut(&plain(), &opening(20.0, 0.0, 1.0, 0.0));
    let post = |at, z, r, h| {
        let x = if z == [1.0, 0.0, 0.0] {
            [0.0, 1.0, 0.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        with_cx(|cx| {
            scx_make::cylinder(&frame(at, z, x), mm(r), mm(h), cx)
                .unwrap()
                .body
        })
    };
    // along the edge, 0.7 behind and 2.1 under it
    let bored = cut(&body, &post([-1.0, 0.7, 17.9], [1.0, 0.0, 0.0], 0.15, 62.0));
    // on the top, clear of the bore's mouth, which reaches 1.76 from the edge
    let bossed = union(&body, &post([30.0, 2.6, 20.0], [0.0, 0.0, 1.0], 0.5, 4.0));
    let thin = cut(&body, &block([10.0, 1.5, 10.0], [40.0, 4.0, 11.0]));
    for (what, b, size) in [
        ("bore", &bored, 3.0),
        ("boss", &bossed, 3.0),
        ("thin wall", &thin, 2.0),
    ] {
        for proofs in MODES {
            match blended(b, &[LEFT], false, size, proofs) {
                Err(InsertError::BesideOpening {
                    why: BesideWhy::Crowded,
                    ..
                }) => {}
                Err(e) => panic!("{what} {proofs:?}: {e:?}"),
                Ok(d) => panic!("{what} {proofs:?}: took {}", vol(b) - vol(&d.done.body)),
            }
        }
    }
    let (d, x) = axes(20.0, 0.0, 1.0);
    let from = frame([30.0, -11.0 * d[1], 20.0 - 11.0 * d[2]], d, x);
    let short = with_cx(|cx| {
        scx_make::cylinder(&from, mm(BORE), mm(12.0), cx)
            .unwrap()
            .body
    });
    let blind = cut(&plain(), &short);
    let fits = match blended(&blind, &[LEFT], false, 2.0, Proofs::Prove) {
        Err(InsertError::BesideOpening {
            why: BesideWhy::WallEnds { fits },
            ..
        }) => fits,
        other => panic!(
            "a blind bore's floor within the blend: {:?}",
            other.map(|_| ())
        ),
    };
    // the floor is 1 down the axis, and a chamfer's rail on the top `s cos 20` down it
    let most = 1.0 / fmath::cos(20.0_f64.to_radians());
    assert!((fits.mm() - most).abs() < 1e-6, "{fits:?}, not {most}");
    blended(&blind, &[LEFT], false, 0.99 * most, Proofs::Prove).unwrap();
}

/// A wall's foot along the edge's line.
fn foot() -> Brep {
    union(
        &block([0.0, -15.0, 0.0], [60.0, 30.0, 20.0]),
        &block([0.0, 0.0, 20.0], [60.0, 15.0, 20.0]),
    )
}

/// What else a call asks, and at what size, does not change the piece's end: the call takes what
/// the asks take one after the other, whichever comes first.
#[test]
fn another_ask_of_another_size_does_not_change_the_end() {
    let far = [30.0, 30.0, 0.0];
    let (back, bore) = (
        [14.7, 30.0, 20.0],
        crate::sc::cylinder([30.0, 30.0, -1.0], [0.0, 0.0, 1.0], 0.5, 30.0),
    );
    for lean in [90.0, 45.0] {
        let one = cut(&plain(), &opening(lean, 0.0, 0.3, 0.0));
        let two = cut(&one, &bore);
        // far from the opening; and beside an opening of its own
        for (body, at, sizes) in [(&one, far, [1.0, 3.0]), (&two, back, [1.0, 1.5])] {
            for proofs in MODES {
                for (round, size) in [(true, sizes[0]), (false, sizes[1])] {
                    let ask = |b: &Brep, p, round, size| {
                        let edge = vec![edge_at(b, p)];
                        if round {
                            round_ask(edge, size)
                        } else {
                            chamfer_ask(edge, size)
                        }
                    };
                    let opts = BlendOptions::default();
                    for first in [true, false] {
                        let mine = asked(body, &[ask(body, LEFT, first, 2.0)], &opts, proofs);
                        let other = asked(body, &[ask(body, at, round, size)], &opts, proofs);
                        let truth = 2.0 * vol(body) - vol(&mine) - vol(&other);
                        let mut asks = [ask(body, LEFT, first, 2.0), ask(body, at, round, size)];
                        for _ in 0..2 {
                            let took = vol(body) - vol(&asked(body, &asks, &opts, proofs));
                            assert!(
                                (took - truth).abs() < 3e-6,
                                "{lean} {proofs:?} {first} {round} {size}: {took}, not {truth}"
                            );
                            asks.reverse();
                        }
                    }
                }
            }
        }
    }
}

/// The same against the numbers of one piece alone: a bore that leans, a cone that narrows and one
/// that widens, a foot, and a flat wall that leans, with a chamfer of 1 (30 mm3) far from them.
#[test]
fn an_end_beside_each_kind_of_opening_stands_with_another_size_asked() {
    let k = fmath::tan(10.0_f64.to_radians());
    let step = union(&plain(), &block([0.0, -10.0, 0.0], [60.0, 10.0, 40.0]));
    let t = fmath::tan(20.0_f64.to_radians());
    for (case, body, pick, size, truth) in [
        (
            "lean",
            cut(&plain(), &opening(20.0, 0.0, 1.0, 0.0)),
            LEFT,
            3.0,
            133.893_845,
        ),
        (
            "narrowing",
            cut(&plain(), &opening(20.0, 20.0, 0.0, k)),
            LEFT,
            1.0,
            14.851_758,
        ),
        (
            "widening",
            cut(&plain(), &opening(20.0, 20.0, 0.0, -k)),
            LEFT,
            2.0,
            59.682_537,
        ),
        (
            "foot",
            cut(&step, &opening(20.0, 0.0, 0.0, 0.0)),
            RIGHT,
            2.0,
            -59.773_728,
        ),
        (
            "wall",
            cut(&plain(), &leaning_slot(20.0)),
            LEFT,
            2.0,
            2.0 * (29.0 + t * 2.0 / 3.0),
        ),
    ] {
        // the narrowing cone's piece is asked 1 itself: the other is 2 there
        let other = if size == 1.0 { 2.0 } else { 1.0 };
        let truth = truth + 30.0 * other * other;
        for proofs in MODES {
            let ask = |p, size| chamfer_ask(vec![edge_at(&body, p)], size);
            let mut asks = [ask(pick, size), ask([30.0, 30.0, 0.0], other)];
            for _ in 0..2 {
                let out = asked(&body, &asks, &BlendOptions::default(), proofs);
                let took = vol(&body) - vol(&out);
                assert!(
                    (took - truth).abs() < 6e-6,
                    "{case} {proofs:?}: {took}, not {truth}"
                );
                asks.reverse();
            }
        }
    }
}

/// A setback asked at a corner far from the opening is that corner's still.
#[test]
fn a_setback_elsewhere_does_not_change_the_end() {
    let body = cut(&plain(), &opening(90.0, 0.0, 0.3, 0.0));
    let corner = [[60.0, 30.0, 10.0], [60.0, 15.0, 0.0], [30.0, 30.0, 0.0]];
    let v = |b: &Brep| {
        let mut at = b.vertices().filter(|v| {
            let p = v.point();
            (p.x, p.y, p.z) == (60.0, 30.0, 0.0)
        });
        at.next().unwrap().id()
    };
    let round =
        |b: &Brep, at: &[[f64; 3]]| round_ask(at.iter().map(|p| edge_at(b, *p)).collect(), 2.0);
    let opts = BlendOptions {
        setbacks: corner
            .iter()
            .map(|p| scx_blend::SetBack {
                edge: edge_at(&body, *p),
                vertex: Some(v(&body)),
                distance: mm(5.0),
            })
            .collect(),
        ..BlendOptions::default()
    };
    for proofs in MODES {
        let mine = asked(
            &body,
            &[round(&body, &[LEFT])],
            &BlendOptions::default(),
            proofs,
        );
        let other = asked(&body, &[round(&body, &corner)], &opts, proofs);
        let truth = 2.0 * vol(&body) - vol(&mine) - vol(&other);
        let mut asks = [round(&body, &corner), round(&body, &[LEFT])];
        for _ in 0..2 {
            let took = vol(&body) - vol(&asked(&body, &asks, &opts, proofs));
            assert!(
                (took - truth).abs() < 3e-6,
                "{proofs:?}: {took}, not {truth}"
            );
            asks.reverse();
        }
    }
}

/// Two pieces across one bore, between two inner corners, are one edge while the bore is filled. A
/// setback or a turn rule asked along one of them holds at that piece's corner only: it changes
/// the call by what it changes the piece alone.
#[test]
fn what_is_asked_along_one_piece_stays_off_the_other_pieces_corner() {
    let q = core::f64::consts::FRAC_1_SQRT_2;
    let back = crate::sc::cylinder([20.0, 38.0, 28.0], [0.0, -q, -q], BORE, 70.0);
    let arm = |x| block([x, -20.0, 0.0], [20.0, 50.0, 20.0]);
    let part = union(&union(&plain(), &arm(-20.0)), &arm(60.0));
    let body = cut(&cut(&part, &opening(45.0, 0.0, 0.3, 0.0)), &back);
    let e = |p| edge_at(&body, p);
    // each piece with the edge of the arm it meets
    let sides = [
        [e(LEFT), e([0.0, -10.0, 20.0])],
        [e(RIGHT), e([60.0, -10.0, 20.0])],
    ];
    let lone = e([-0.43, 30.0, 20.0]);
    let plain = BlendOptions::default();
    let back = |edge, d| scx_blend::SetBack {
        edge,
        vertex: None,
        distance: mm(d),
    };
    let turn = |edge, turn| scx_blend::EdgeTurn {
        edge,
        vertex: None,
        group: 1,
        turn,
    };
    let [l, r] = sides.map(|s| s[0]);
    let (mitre, swept) = (scx_blend::TurnChoice::Mitre, scx_blend::TurnChoice::Swept);
    for proofs in MODES {
        let took = |edges: Vec<EdgeId>, opts: &BlendOptions| {
            vol(&body) - vol(&asked(&body, &[round_ask(edges, 2.0)], opts, proofs))
        };
        let all: Vec<EdgeId> = sides.concat().into_iter().chain([lone]).collect();
        let whole = took(all.clone(), &plain);
        for (setbacks, edge_turns) in [
            (vec![back(l, 5.0)], vec![]),
            (vec![back(r, 4.0)], vec![]),
            (vec![back(l, 5.0), back(r, 6.0)], vec![]),
            (vec![], vec![turn(l, mitre)]),
            (vec![], vec![turn(l, mitre), turn(r, swept)]),
        ] {
            let case = format!("{proofs:?} {setbacks:?} {edge_turns:?}");
            let mut truth = whole;
            for side in &sides {
                let own = BlendOptions {
                    setbacks: setbacks
                        .iter()
                        .copied()
                        .filter(|s| s.edge == side[0])
                        .collect(),
                    edge_turns: edge_turns
                        .iter()
                        .copied()
                        .filter(|t| t.edge == side[0])
                        .collect(),
                    ..BlendOptions::default()
                };
                truth += took(side.to_vec(), &own) - took(side.to_vec(), &plain);
            }
            assert!((truth - whole).abs() > 0.1, "{case} changes nothing");
            let mut opts = BlendOptions {
                setbacks,
                edge_turns,
                ..BlendOptions::default()
            };
            for turned in 0..4 {
                let mut edges = all.clone();
                if turned & 1 == 1 {
                    edges.reverse();
                }
                if turned == 2 {
                    opts.setbacks.reverse();
                    opts.edge_turns.reverse();
                }
                let got = took(edges, &opts);
                assert!(
                    (got - truth).abs() < 3e-6,
                    "{case}: {got}, not {truth} ({whole} with nothing asked)"
                );
            }
        }
    }
}

/// A bar of radius 5 lying across the foot, its axis 2 under the edge: the edge runs into a hump
/// of material there, not into an opening, and the ordinary blend answers. Each line of it ends
/// on the bar, and over the bar's top runs to the middle: the integral over the section of
/// `30 - sqrt(25 - (2 + h)^2)`, `h` the height over the edge, and 30 from `h` = 3 on.
#[test]
fn a_hump_across_the_edge_is_no_opening() {
    let f = frame([30.0, -15.0, 18.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let bar = with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(30.0), cx).unwrap().body);
    let body = union(&foot(), &bar);
    ends_right("hump", &body, LEFT, true, 4.0, 89.508_804);
    ends_right("hump", &body, LEFT, false, 4.0, 212.627_523);
}

/// The foot parted by a bore of radius 5 that is open to the front, its foot edge rounded together
/// with the upright side's edge it meets at the bore: the two make a corner there, which is no free
/// end of the foot's round. The round of the foot rolls over the other one's and is cut off flush
/// with the side, `CORNER r^3` more than the plain rounds 25 and 15 long
/// (the polar integral about the side's round; pin case 10876 is this corner on a real part).
#[test]
fn a_corner_of_two_picked_edges_at_the_bore_is_no_free_end() {
    const CORNER: f64 = 0.047_071_660_8;
    let f = frame([30.0, 0.0, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(60.0), cx).unwrap().body);
    let body = cut(
        &cut(&foot(), &bore),
        &block([25.0, -20.0, -5.0], [10.0, 20.0, 60.0]),
    );
    for proofs in MODES {
        for r in [0.5, 4.0] {
            let case = format!("{proofs:?} {r}");
            let done = blended(&body, &[LEFT, [25.0, -7.0, 20.0]], true, r, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let gave = vol(&done.done.body) - vol(&body);
            let truth = 10.0 * (1.0 - core::f64::consts::FRAC_PI_4) * r * r + CORNER * r * r * r;
            assert!((gave - truth).abs() < 3e-6, "{case}: {gave}, not {truth}");
        }
    }
}

/// A floor in two slabs whose ends facing each other are bars of radius 5, axes 4 under the edge
/// and 16 apart, and a wall along both: the foot's edge is parted by the valley between the bars.
/// They bulge, so the valley is no opening. The bar carried on reaches 1 over the edge, and a
/// blend that goes higher is refused by the ordinary route with the size that fits, under 1.
#[test]
fn a_valley_between_two_bars_is_no_opening() {
    let slab = |x: f64, axis: f64| {
        let f = frame([axis, -15.0, 16.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let bar = with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(30.0), cx).unwrap().body);
        let whole = union(&block([x, -15.0, 0.0], [22.0, 30.0, 20.0]), &bar);
        common(&whole, &block([-1.0, -16.0, -1.0], [62.0, 32.0, 21.0]))
    };
    let body = union(
        &union(&slab(0.0, 22.0), &slab(38.0, 38.0)),
        &block([0.0, 0.0, 0.0], [60.0, 15.0, 40.0]),
    );
    for proofs in MODES {
        for round in [true, false] {
            let case = format!("{proofs:?} round {round}");
            match blended(&body, &[LEFT], round, 2.0, proofs) {
                Err(InsertError::Geom {
                    cause: GeomError::PassesOverEndFace { fits, .. },
                    ..
                }) => {
                    assert!(fits > 0.9 && fits <= 1.0, "{case}: {fits}");
                    let done = blended(&body, &[LEFT], round, fits, proofs)
                        .unwrap_or_else(|e| panic!("{case} at {fits}: {e:?}"));
                    sound(&case, &done.done.body);
                }
                Err(e) => panic!("{case}: {e:?}"),
                Ok(done) => panic!("{case}: built {}", vol(&done.done.body)),
            }
        }
    }
}

/// `body` blended under `settings`, `at` its picks.
fn blended_under(
    b: &Brep,
    at: &[[f64; 3]],
    size: f64,
    settings: &Settings,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges: Vec<EdgeId> = at.iter().map(|p| edge_at(b, *p)).collect();
    scx_blend::blend_with(
        b,
        &[chamfer_ask(edges, size)],
        &BlendOptions::default(),
        &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace),
    )
}

/// A solid far off, apart from the block, does not change the end: how near two places about the
/// opening are one is read off the opening. A share of the whole body's size passed the 1.277 the
/// chamfer goes beside the bore at 1.3 km, and the end came out square (58.796).
#[test]
fn a_solid_far_off_does_not_change_the_end() {
    let bored = cut(&plain(), &opening(20.0, 0.0, 0.0, 0.0));
    for far in [100.0, 1_277_300.0, 1_277_400.0, 1_500_000.0] {
        let body = union(&bored, &block([far, 0.0, 0.0], [1.0; 3]));
        ends_right(&format!("{far} off"), &body, LEFT, false, 2.0, 59.337_987);
    }
}

/// Nor does it change the blend of both pieces across the bore, 2 wide on the edge's faces: the
/// whole edge's chamfer less the bore.
#[test]
fn a_solid_far_off_does_not_change_the_blend_of_both_pieces() {
    let bore = opening(0.0, 0.0, 0.0, 0.0);
    let bored = cut(&plain(), &bore);
    let whole = blended(&plain(), &[[30.0, 0.0, 20.0]], false, 2.0, Proofs::Prove).unwrap();
    let truth = vol(&cut(&whole.done.body, &bore));
    for far in [100.0, 1_500_000.0] {
        let body = union(&bored, &block([far, 0.0, 0.0], [1.0; 3]));
        for proofs in MODES {
            let done = blended(&body, &[LEFT, RIGHT], false, 2.0, proofs)
                .unwrap_or_else(|e| panic!("{far} {proofs:?}: {e:?}"));
            let v = vol(&done.done.body) - 1.0;
            assert!((v - truth).abs() < 1e-4, "{far} {proofs:?}: {v} vs {truth}");
        }
    }
}

/// With geometry promotion off no spline face is read as the plane or cylinder it is: a blend that
/// passes beside the bore of an all-spline copy is refused by name, not ended square; one whose
/// every line meets the bore's wall is the ordinary blend's, and so is any at a square slot. A
/// spline face the filling never comes to takes nothing away.
#[test]
fn free_form_faces_are_not_read_as_simpler_ones_with_promotion_off() {
    let body = cut(&plain(), &opening(0.0, 0.0, 1.0, 0.0));
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let slotted = cut(&plain(), &block([29.0, -1.0, 19.0], [2.0, 40.0, 5.0]));
    let slotted = scx_bodyq::nurbs_twin(&slotted, &[]).unwrap().body;
    let leaning = cut(&plain(), &opening(20.0, 0.0, 1.0, 0.0));
    let back = leaning
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .flat_map(|u| u.edge().ends())
                .all(|v| (leaning.vertex(v).unwrap().point().y - 30.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let one_net = scx_bodyq::nurbs_twin_of(&leaning, &[back]).unwrap().body;
    // with promotion on, a copy of the bore square to the front ends as the body drawn does: the
    // section's lines meet the wall down to BORE under the top, and end half way below it
    let truth: f64 = {
        let n = 20000;
        let below = 0.5 * (2.0 - BORE) * (2.0 - BORE) * 30.0;
        let met: f64 = (0..n)
            .map(|i| {
                // t = BORE sin a, so the root is smooth
                let a = core::f64::consts::FRAC_PI_2 * (f64::from(i) + 0.5) / f64::from(n);
                let (t, half) = (BORE * fmath::sin(a), BORE * fmath::cos(a));
                (2.0 - t) * (30.0 - half) * half
            })
            .sum();
        below + met * core::f64::consts::FRAC_PI_2 / f64::from(n)
    };
    for b in [&body, &twin] {
        ends_right("square bore", b, LEFT, false, 2.0, truth);
    }
    for proofs in MODES {
        let off = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        match blended_under(&twin, &[LEFT], 2.0, &off) {
            Err(InsertError::BesideOpening {
                why: BesideWhy::FreeForm,
                ..
            }) => {}
            Err(e) => panic!("{proofs:?}: {e:?}"),
            Ok(d) => panic!("{proofs:?}: took {}", vol(&twin) - vol(&d.done.body)),
        }
        let took = |b: &Brep, size| {
            let done = blended_under(b, &[LEFT], size, &off)
                .unwrap_or_else(|e| panic!("{proofs:?} {size}: {e:?}"));
            sound(&format!("{proofs:?} {size}"), &done.done.body);
            vol(b) - vol(&done.done.body)
        };
        // the wall is met at 30 - sqrt(BORE^2 - t^2), `t` down from the top
        let s: f64 = 0.4;
        let n = 2000;
        let truth: f64 = (0..n)
            .map(|i| {
                let t = s * (f64::from(i) + 0.5) / f64::from(n);
                (s - t) * (30.0 - (BORE * BORE - t * t).sqrt()) * s / f64::from(n)
            })
            .sum();
        let v = took(&twin, s);
        assert!((v - truth).abs() < 1e-4, "{proofs:?}: {v}, not {truth}");
        let v = took(&slotted, 2.0);
        assert!((v - 58.0).abs() < 1e-4, "{proofs:?}: a slot took {v}");
        let v = took(&one_net, 2.0);
        assert!(
            (v - 59.337_987).abs() < 1e-4,
            "{proofs:?}: a net behind took {v}"
        );
    }
}

/// With promotion off, a bore's wall in two faces, the one the pick ends on stored as a cylinder
/// and the one past the opening a spline: the search for the next piece does not read the spline
/// as the cylinder either, and a blend that passes beside the bore is refused by name. One that
/// stays within it is the ordinary blend's, as on the body drawn.
#[test]
fn a_stored_wall_that_goes_on_in_a_spline_one_is_not_read_as_one_with_promotion_off() {
    let arc = |a: [f64; 2], b: [f64; 2]| {
        let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
        Segment::arc(p([30.0, 0.0]), p(a), p(b), scx_planar::Sense::Reversed)
    };
    let line =
        |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
    let drawn = with_cx(|cx| {
        let (a, b) = ([30.0 - BORE, 0.0], [30.0 + BORE, 0.0]);
        let sides = vec![
            line(b, [60.0, 0.0]),
            line([60.0, 0.0], [60.0, 30.0]),
            line([60.0, 30.0], [0.0, 30.0]),
            line([0.0, 30.0], [0.0, 0.0]),
            line([0.0, 0.0], a),
            arc(a, [30.0, BORE]),
            arc([30.0, BORE], b),
        ];
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(20.0)), cx)
            .unwrap()
            .body
    });
    let far = drawn
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(_))
                && f.bounding_box().unwrap().max().x > 30.0 + 0.5 * BORE
        })
        .unwrap()
        .id();
    let mixed = scx_bodyq::nurbs_twin_of(&drawn, &[far]).unwrap().body;
    for proofs in MODES {
        let off = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let took = |b: &Brep, size| {
            blended_under(b, &[LEFT], size, &off).map(|d| {
                sound(&format!("{proofs:?} {size}"), &d.done.body);
                vol(b) - vol(&d.done.body)
            })
        };
        let (truth, v) = (took(&drawn, 0.4).unwrap(), took(&mixed, 0.4).unwrap());
        assert!((v - truth).abs() < 1e-6, "{proofs:?}: {v} vs {truth}");
        match took(&mixed, 2.0) {
            Err(InsertError::BesideOpening {
                why: BesideWhy::FreeForm,
                ..
            }) => {}
            other => panic!("{proofs:?}: {other:?}"),
        }
    }
}

/// A foot parted by one bore and a top edge parted by another, chamfered 2 together: one piece of
/// the one with both of the other, and one piece of each. Each opening is filled by the bend of its
/// own edge, whatever the order of the picks.
#[test]
fn each_opening_is_filled_by_its_own_edges_bend() {
    let foot = union(&plain(), &block([0.0, -10.0, 0.0], [60.0, 10.0, 40.0]));
    let at_foot = opening(20.0, 0.0, 0.0, 0.0);
    let (s, c) = (
        fmath::sin(20.0_f64.to_radians()),
        fmath::cos(20.0_f64.to_radians()),
    );
    let at_top = with_cx(|cx| {
        let f = frame(
            [20.0, 30.0 + 11.0 * c, 20.0 + 11.0 * s],
            [0.0, -c, -s],
            [1.0, 0.0, 0.0],
        );
        scx_make::cylinder(&f, mm(BORE), mm(100.0), cx)
            .unwrap()
            .body
    });
    let bored = |b: &Brep| cut(&cut(b, &at_foot), &at_top);
    let body = bored(&foot);
    let top = [[8.0, 30.0, 20.0], [45.3, 30.0, 20.0]];
    // the foot's right piece gains this, the top's longer piece, 40 to its bore's axis, loses that
    let (gains, loses) = (59.773_728, 59.337_987 + 20.0);
    for proofs in MODES {
        let whole = |at: [f64; 3]| {
            vol(&bored(
                &blended(&foot, &[at], false, 2.0, proofs).unwrap().done.body,
            ))
        };
        let through_top = whole([30.0, 30.0, 20.0]);
        let through_foot = whole([30.0, 0.0, 20.0]);
        for (what, picks, truth) in [
            (
                "foot alone, top through",
                vec![RIGHT, top[0], top[1]],
                through_top + gains,
            ),
            (
                "top alone, foot through",
                vec![top[1], LEFT, RIGHT],
                through_foot - loses,
            ),
            (
                "each alone",
                vec![RIGHT, top[1]],
                vol(&body) + gains - loses,
            ),
        ] {
            let turned: Vec<[f64; 3]> = picks.iter().rev().copied().collect();
            for picks in [picks, turned] {
                let case = format!("{proofs:?} {what} {picks:?}");
                let done = blended(&body, &picks, false, 2.0, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 5e-6, "{case}: {v}, not {truth}");
            }
        }
    }
}

/// The route's readings, its preparation of spline faces with them, are on the operation's one
/// balance: it builds on the work it reports, and on less it is out of budget and nothing else.
#[test]
fn the_route_is_paid_from_one_balance() {
    let body = cut(&plain(), &opening(0.0, 0.0, 1.0, 0.0));
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    for (what, b) in [("analytic", &body), ("spline", &twin)] {
        for proofs in MODES {
            let under = |limit| {
                let s = Settings::new().with_proofs(proofs).with_budget(limit);
                blended_under(b, &[LEFT], 2.0, &s)
            };
            let work = under(u64::MAX)
                .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"))
                .done
                .report
                .work;
            under(work).unwrap_or_else(|e| panic!("{what} {proofs:?} at {work}: {e:?}"));
            for limit in [work - 1, work / 2, work / 10, 10] {
                match under(limit) {
                    Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted => {}
                    Err(e) => panic!("{what} {proofs:?} at {limit} of {work}: {e:?}"),
                    Ok(_) => panic!("{what} {proofs:?}: built on {limit} of {work}"),
                }
            }
        }
    }
}

/// A block `deep` by 15 by 10 on a wider slab, bored (radius 2.125) from the slab's top up through its
/// front face, so that the bore cuts the front's top edge in two (public issue 1917).
fn bored_block(deep: f64) -> Brep {
    let slab = block([-20.0, -15.0, 0.0], [40.0, 30.0, 10.0]);
    let post = block([-5.0, 6.0 - deep, 10.0], [15.0, deep, 10.0]);
    let bore = with_cx(|cx| {
        scx_make::cylinder(
            &frame([0.0, 5.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(2.125),
            mm(20.0),
            cx,
        )
        .unwrap()
        .body
    });
    cut(&union(&slab, &post), &bore)
}

/// A blend that uses the wall up to within the resolution, or just reaches its end, or lies nearer the
/// block's back than a circle about its section does, is built (row `PF11160`). The volumes are the
/// block's less the section's integral of the way along the edge to the bore's wall, or to the plane
/// through its axis, by a program apart from the kernel; the issue gives the same.
#[test]
fn a_piece_whose_blend_just_reaches_the_walls_end_is_built() {
    let body = bored_block(12.0);
    let (left, right) = ([-3.0, 6.0, 20.0], [5.0, 6.0, 20.0]);
    for (at, round, size, truth) in [
        (left, false, 9.94, 13_488.965_068),
        (left, false, 9.95, 13_488.523_721),
        (left, false, 10.0, 13_486.309_485),
        (right, false, 10.0, 13_236.309_485),
        (left, true, 10.0, 13_610.194_248),
        (right, true, 10.0, 13_502.893_330),
    ] {
        for proofs in MODES {
            let case = format!("{at:?} {round} {size} {proofs:?}");
            let done = blended(&body, &[at], round, size, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let is = vol(&done.done.body);
            assert!((is - truth).abs() < 2e-6, "{case}: {is}, not {truth}");
        }
    }
    // every face a net, read as the plane or cylinder it is
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    for proofs in MODES {
        let done = blended(&twin, &[left], false, 10.0, proofs).unwrap();
        let is = vol(&done.done.body);
        assert!((is - 13_486.309_485).abs() < 1e-4, "nets, {proofs:?}: {is}");
    }
    // past the wall's end the refusal names the wall's height, and that size builds
    let named = blended(&body, &[left], false, 10.5, Proofs::Prove);
    let Err(InsertError::BesideOpening {
        why: BesideWhy::WallEnds { fits },
        ..
    }) = named
    else {
        panic!("past the end: {:?}", named.map(|_| ()));
    };
    assert_eq!(fits.mm(), 10.0);
}

/// The back edge, whole, blended by exactly the wall's height beside the bore, or beside a closed hole
/// anywhere along it, is built as a hair's breadth less is (row `PF11161`): the rail on the top is told
/// to cross the opening wherever the march's stations fall. Volumes as above.
#[test]
fn a_back_edge_blended_by_the_walls_height_is_built_beside_an_opening() {
    let back = [5.0, -6.0, 20.0];
    let bored = bored_block(12.0);
    let holed = |x: f64| {
        let slab = block([-20.0, -15.0, 0.0], [40.0, 30.0, 10.0]);
        let post = block([-5.0, -6.0, 10.0], [15.0, 12.0, 10.0]);
        let hole = with_cx(|cx| {
            scx_make::cylinder(
                &frame([x, 3.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                mm(1.5),
                mm(20.0),
                cx,
            )
            .unwrap()
            .body
        });
        cut(&union(&slab, &post), &hole)
    };
    let built = |case: &str, body: &Brep, round: bool, size: f64, truth: f64| {
        for proofs in MODES {
            let case = format!("{case} {round} {size} {proofs:?}");
            let done = blended(body, &[back], round, size, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let is = vol(&done.done.body);
            assert!((is - truth).abs() < 2e-6, "{case}: {is}, not {truth}");
        }
    };
    built("bored", &bored, false, 9.99, 12_941.052_341);
    built("bored", &bored, false, 10.0, 12_939.582_960);
    built("bored", &bored, true, 10.0, 13_366.336_689);
    let twin = scx_bodyq::nurbs_twin(&bored, &[]).unwrap().body;
    built("nets", &twin, false, 10.0, 12_939.582_960);
    for x in [-2.0, 0.0, 2.5, 5.0, 7.0] {
        built(
            &format!("hole at {x}"),
            &holed(x),
            false,
            10.0,
            12_986.540_073,
        );
        built(
            &format!("hole at {x}"),
            &holed(x),
            true,
            10.0,
            13_407.965_891,
        );
    }
}

/// The same back edge past a closed hole whose rim passes through two of the march's feet (row
/// `PF11161`, review 1388M): both are on the face to rounding and all between them is in the hole. The
/// hole a ten-thousandth farther along the edge, where they are not, is the control. The volumes are the
/// block's less the section's integral over the hole's disc.
#[test]
fn a_hole_whose_rim_passes_through_two_feet_is_seen() {
    let slab = block([-20.0, -15.0, 0.0], [40.0, 30.0, 10.0]);
    let post = block([-5.0, -6.0, 10.0], [15.0, 12.0, 10.0]);
    let part = union(&slab, &post);
    for x in [4.84375, 4.84385] {
        let hole = with_cx(|cx| {
            scx_make::cylinder(
                &frame([x, 3.5, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                mm((2.34375_f64 * 2.34375 + 0.25).sqrt()),
                mm(20.0),
                cx,
            )
            .unwrap()
            .body
        });
        let body = cut(&part, &hole);
        for (round, truth) in [(false, 12_883.856_413), (true, 13_298.912_925)] {
            for proofs in MODES {
                let case = format!("{x} {round} {proofs:?}");
                let done = blended(&body, &[[5.0, -6.0, 20.0]], round, 10.0, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let is = vol(&done.done.body);
                assert!((is - truth).abs() < 2e-6, "{case}: {is}, not {truth}");
            }
        }
    }
}

/// A rail that crosses a slot 0.004 wide, less than the exit search's cells before it goes deeper: a
/// post of radius 10, its rim blended by 1 over a slot from 8.5 to 9.3 of the axis. On planes, and with
/// every face a net, where it was refused as too large. The volume is the post's less the slot's and
/// the integral of the section over the ring outside the slot.
#[test]
fn a_rim_blended_across_a_slot_a_few_microns_wide_is_built_on_nets_too() {
    let post = with_cx(|cx| {
        let axis = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::cylinder(&axis, mm(10.0), mm(10.0), cx)
            .unwrap()
            .body
    });
    let half = 0.002;
    let (s, c) = fmath::sin_cos(37.7_f64.to_radians());
    let slot = with_cx(|cx| {
        let at = [8.5 * c + half * s, 8.5 * s - half * c, 7.0];
        let axis = frame(at, [0.0, 0.0, 1.0], [c, s, 0.0]);
        scx_make::block(&axis, [mm(0.8), mm(2.0 * half), mm(9.0)], cx)
            .unwrap()
            .body
    });
    let drawn = cut(&post, &slot);
    let all: Vec<FaceId> = drawn.faces().map(scx_brep::Face::id).collect();
    let nets = scx_bodyq::nurbs_twin_of(&drawn, &all).unwrap().body;
    let rim = edge_at(&drawn, [-10.0, 0.0, 10.0]);
    for proofs in MODES {
        for (net, b) in [(false, &drawn), (true, &nets)] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(net);
            for (ask, truth) in [
                (round_ask(vec![rim], 1.0), 3_128.400_426),
                (chamfer_ask(vec![rim], 1.0), 3_111.214_505),
            ] {
                let doc = Document::default();
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let case = format!("{proofs:?} net {net} {:?}", ask.section);
                let done = scx_blend::blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let is = vol(&done.done.body);
                // the blend's own surface on nets is fitted to the resolution
                let near = if net { 1e-4 } else { 2e-6 };
                assert!((is - truth).abs() < near, "{case}: {is}, not {truth}");
            }
        }
    }
}

/// A round opening through the edge of [`plain`] or of [`foot`]: the outline of (along, radius)
/// turned about the unit `axis` through `from`.
struct Turned {
    foot: bool,
    from: [f64; 3],
    axis: [f64; 3],
    outline: Vec<[f64; 2]>,
}

/// One over the root of two.
const H: f64 = core::f64::consts::FRAC_1_SQRT_2;

impl Turned {
    /// The part with the opening cut, the opening's seam `seam` round from the side toward the edge.
    fn body(&self, seam: f64) -> Brep {
        self.cut_by(&self.tool(seam))
    }

    /// The part less `tool`.
    fn cut_by(&self, tool: &Brep) -> Brep {
        cut(&if self.foot { foot() } else { plain() }, tool)
    }

    /// The opening alone.
    fn tool(&self, seam: f64) -> Brep {
        let [axis, off] = [self.axis, [30.0, 0.0, 20.0]].map(Vec3::from);
        let off = off - Vec3::from(self.from);
        let u = Vec3::from((off - axis * off.dot(axis)).normalized().unwrap());
        let x = u * fmath::cos(seam) + axis.cross(u) * fmath::sin(seam);
        // the outline's x is the radius, its y the way along the axis
        let f = Frame::new(self.from.into(), x.cross(axis), x).unwrap();
        let outline: Vec<[f64; 2]> = self.outline.iter().map(|[t, r]| [*r, *t]).collect();
        crate::sc::revolve_in(&f, crate::sc::polygon(&outline))
    }

    /// Where the line along the edge through (`y`, `z`) ends, coming from the left (`way` 1) or the
    /// right (-1), on the wall from the outline's point `on` to the next: with the radius `b + k t` at
    /// `t` along the axis, at the nearer root of `|q|^2 - t^2 = (b + k t)^2`, or half way between the
    /// two where there is none. Of a cone it meets once the other root is on the cone's other half.
    fn end(&self, on: usize, (y, z): (f64, f64), way: f64) -> f64 {
        let ([t0, r0], [t1, r1]) = (self.outline[on], self.outline[on + 1]);
        let k = (r1 - r0) / (t1 - t0);
        let axis = Vec3::from(self.axis);
        let q = Vec3::from([0.0, y, z]) - Vec3::from(self.from);
        let t = q.dot(axis);
        let r = r0 + k * (t - t0);
        let square = 1.0 - axis.x * axis.x * (1.0 + k * k);
        let half = q.x - axis.x * (t + k * r);
        let d = half * half - square * (q.dot(q) - t * t - r * r);
        -(half + way * d.max(0.0).sqrt()) / square
    }

    /// What the blend of the piece at `pick`, which ends on the wall `on`, takes (at a foot gives).
    fn truth(&self, on: usize, pick: [f64; 3], round: bool, size: f64) -> f64 {
        let (way, far) = if pick == LEFT {
            (1.0, 0.0)
        } else {
            (-1.0, 60.0)
        };
        // `u` and `v` from the edge along its two faces
        let line = |u: f64, v: f64| {
            let at = if self.foot {
                (-u, 20.0 + v)
            } else {
                (u, 20.0 - v)
            };
            (self.end(on, at, way) - far).abs()
        };
        if !round {
            return gauss(size, &|v| gauss(size - v, &|u| line(u, v)));
        }
        // about the ball's middle, from the ball out to either face
        gauss(core::f64::consts::FRAC_PI_4, &|t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            gauss(size / c - size, &|p| {
                let (u, v) = (size - (size + p) * c, size - (size + p) * s);
                (size + p) * (line(u, v) + line(v, u))
            })
        })
    }

    /// The blend of the piece at `pick` is right ([`ends_right`]).
    fn is_right(&self, case: &str, seam: f64, (on, pick): (usize, [f64; 3]), ask: (bool, f64)) {
        let truth = self.truth(on, pick, ask.0, ask.1);
        let case = format!("{case}, seam {seam}, foot {}", self.foot);
        ends_right(&case, &self.body(seam), pick, ask.0, ask.1, truth);
    }
}

/// `f` from 0 to `to`, by 600 panels of Gauss' three points.
fn gauss(to: f64, f: &dyn Fn(f64) -> f64) -> f64 {
    let half = to / 1200.0;
    let at = 0.6_f64.sqrt() * half;
    let panel = |i: u32| {
        let mid = f64::from(2 * i + 1) * half;
        half * (5.0 * f(mid - at) + 8.0 * f(mid) + 5.0 * f(mid + at)) / 9.0
    };
    (0..600).map(panel).sum()
}

/// Why the blend of the piece at `pick` is refused, in both modes, for that piece and a face it ends at.
fn refused(case: &str, body: &Brep, pick: [f64; 3], round: bool, size: f64) -> BesideWhy {
    let at = edge_at(body, pick);
    let ends = body.edge(at).unwrap().ends();
    let [a, b] = MODES.map(|proofs| match blended(body, &[pick], round, size, proofs) {
        Err(InsertError::BesideOpening { edge, wall, why }) => {
            let mut rim = body.face(wall).unwrap().uses().map(scx_brep::Use::edge);
            assert!(
                rim.any(|e| e.ends().iter().any(|v| ends.contains(v))),
                "{case}"
            );
            assert_eq!(edge, at, "{case}");
            why
        }
        Err(e) => panic!("{case}, {proofs:?}: {e:?}"),
        Ok(d) => panic!("{case}, {proofs:?}: took {}", vol(body) - vol(&d.done.body)),
    });
    assert_eq!(a, b, "{case}");
    a
}

/// Two cones foot to foot about a line along the edge, `wide` in radius where they meet and `slope`
/// steep; the line lies `off` outside the block's corner, or inside the foot's where that is less than 0.
fn groove(foot: bool, off: f64, wide: f64, slope: f64) -> Turned {
    let long = wide / slope;
    Turned {
        foot,
        from: [30.0, -off, 20.0 + off],
        axis: [1.0, 0.0, 0.0],
        outline: vec![[-long, 0.0], [0.0, wide], [long, 0.0]],
    }
}

/// A line along the edge meets a cone about that direction once, so no line of the blend passes beside
/// it and each ends on it: at a block's edge and at a foot, from either side, wherever the seam lies.
#[test]
fn a_piece_at_a_cone_lying_along_its_edge_ends_on_the_cone() {
    for (foot, size) in [(false, 2.0), (true, 0.9)] {
        let groove = groove(foot, 1.0, 8.0, 1.0);
        for (seam, round, at) in [
            (0.0, false, (0, LEFT)),
            (0.2, true, (0, LEFT)),
            (2.0, false, (1, RIGHT)),
            (0.0, true, (1, RIGHT)),
        ] {
            groove.is_right("groove", seam, at, (round, size));
        }
    }
}

/// A cone of 45 degrees whose axis leans off the edge by less than that, by a hair less, and by a hair
/// more, where a line along the edge meets it twice: the chamfer ends on it alike. With a ruling along
/// the edge it is refused by name.
#[test]
fn a_piece_at_a_leaning_cone_is_built_on_both_sides_of_its_half_angle() {
    let cone = |lean: f64| Turned {
        foot: false,
        from: [30.0, -1.0, 21.0],
        axis: [fmath::cos(lean), H * fmath::sin(lean), H * fmath::sin(lean)],
        outline: vec![[-5.0, 0.0], [0.0, 5.0], [6.0, 5.0], [6.0, 0.0]],
    };
    let half = core::f64::consts::FRAC_PI_4;
    for (lean, round) in [
        (0.3, true),
        (half - 1e-4, false),
        (half - 1e-4, true),
        (half + 1e-4, false),
    ] {
        cone(lean).is_right(&format!("{lean} rad"), 0.2, (0, LEFT), (round, 1.0));
    }
    let why = refused(
        "a ruling along the edge",
        &cone(half).body(0.2),
        LEFT,
        false,
        1.0,
    );
    assert_eq!(why, BesideWhy::AlongTheEdge);
}

/// A keyway along a bore, across a ring groove with leaning walls: the groove's wall goes on round the
/// bore to the keyway's other flank, far from the blend, and is as good an end. What both pieces take is
/// what the whole edge does with the groove cut afterwards, and either takes half of it.
#[test]
fn a_piece_at_the_leaning_wall_of_a_ring_groove_ends_on_the_wall() {
    let bored = |groove: &[[f64; 2]]| {
        let mut outline = vec![[0.0, -31.0], [10.0, -31.0]];
        outline.extend_from_slice(groove);
        outline.extend([[10.0, 31.0], [0.0, 31.0]]);
        let low = 20.0 - (100.0_f64 - 1.5 * 1.5).sqrt();
        let f = frame([30.0, -1.5, low], [0.0, H, H], [0.0, -H, H]);
        crate::sc::revolve_in(&f, crate::sc::polygon(&outline))
    };
    let slab = block([0.0, -31.5, -20.0], [60.0, 60.0, 60.0]);
    let slab = cut(&slab, &block([-1.0, -3.0, 10.0], [62.0, 3.0, 14.0]));
    let groove = bored(&[[10.0, -5.0], [12.0, -4.5], [12.0, 4.5], [10.0, 5.0]]);
    let (body, whole) = (cut(&slab, &groove), cut(&slab, &bored(&[])));
    for (round, pick) in [(false, LEFT), (true, RIGHT)] {
        let done = blended(&whole, &[LEFT], round, 0.5, Proofs::Prove).unwrap();
        let truth = 0.5 * (vol(&body) - vol(&cut(&done.done.body, &groove)));
        ends_right("keyway", &body, pick, round, 0.5, truth);
    }
}

/// A cone that gives way to another within the blend is refused with the size that stays on it: on its
/// wide side, and at a foot, where the blend goes toward the axis, before its tip.
#[test]
fn a_cone_that_ends_within_the_blend_is_refused_with_the_size_that_fits() {
    // a rail `s` from the edge is `(1 + s)^2 + 1` off the axis, squared
    let wide = (2.2_f64 * 2.2 - 1.0).sqrt() - 1.0;
    for (what, groove, most) in [
        ("block", groove(false, 1.0, 2.2, 0.5), wide),
        ("foot", groove(true, -1.0, 2.2, 0.5), wide),
        // the tip is a root of two from the edge
        ("tip", groove(true, 1.0, 8.0, 1.0), 2.0),
    ] {
        let body = groove.body(1.0);
        for (round, pick) in [(false, LEFT), (true, RIGHT)] {
            let BesideWhy::WallEnds { fits } = refused(what, &body, pick, round, 2.5) else {
                panic!("{what}: not refused with a size");
            };
            // short of it by how near is near there, a millionth of the gap; a round's foot lies as
            // far from the edge as a chamfer's
            assert!(
                (fits.mm() - most).abs() < 5e-5,
                "{what}: {fits:?}, not {most}"
            );
            let on = usize::from(pick == RIGHT);
            groove.is_right(what, 1.0, (on, pick), (round, 0.99 * most));
        }
    }
}

/// The cone's narrow end is a bore it goes over into, or a flat face across its axis, 1.2 wide instead of
/// its tip. A foot's blend goes toward the axis, a root of two off: one that comes to that end is refused
/// with the size that stays on the cone.
#[test]
fn a_foot_blend_stays_on_a_cone_that_ends_in_a_bore_or_a_flat() {
    let most = 2.0 - 1.2 / H;
    let cone = [[-6.8, 1.2], [0.0, 8.0], [6.8, 1.2]];
    for (what, end) in [("bore", 12.0), ("flat", 6.8)] {
        let mut outline = vec![[-end, 0.0]];
        if end > 6.8 {
            outline.push([-end, 1.2]);
        }
        let on = outline.len();
        outline.extend(cone);
        if end > 6.8 {
            outline.push([end, 1.2]);
        }
        outline.push([end, 0.0]);
        let tool = Turned {
            outline,
            ..groove(true, 1.0, 8.0, 1.0)
        };
        let body = tool.body(1.0);
        for (on, round, pick) in [(on, false, LEFT), (on + 1, true, RIGHT)] {
            let BesideWhy::WallEnds { fits } = refused(what, &body, pick, round, 1.5) else {
                panic!("{what}: not refused with a size");
            };
            assert!(
                (fits.mm() - most).abs() < 5e-5,
                "{what}: {fits:?}, not {most}"
            );
            tool.is_right(what, 1.0, (on, pick), (round, 0.99 * most));
        }
    }
}

/// The groove's narrow end is cut off by a plane that leans to its axis, so its rim is no circle about it.
/// A blend that stays clear of all that rim is right, one that comes to it is refused with the size that
/// does. Where the rim lies both short of the edge's end and past it, a blend is right or refused by name.
#[test]
fn a_blend_stays_on_a_cone_whose_narrow_end_is_cut_off_aslant() {
    // the plane goes through 23.2 along the edge, short of its end at 23.41, and `slope` further on
    // for each mm down. Under the axis the foot's rim is at 1 + d = 1.2 + 0.2 d from it, or 1.25;
    // down the block's side it is at (1.2 + 1.5 d)^2 = 1 + (1 + d)^2
    let down = (5.36_f64.sqrt() - 1.6) / 2.5;
    for (foot, slope, most) in [
        (true, 0.2_f64, Some(2.0 - 1.25 / H)),
        (false, 1.5, Some(down)),
        (true, 0.9, None),
        (true, -0.2, None),
    ] {
        let whole = groove(foot, 1.0, 8.0, 1.0);
        let c = 1.0 / (1.0 + slope * slope).sqrt();
        let s = c * slope;
        let corner = [23.2 + 30.0 * s, -30.0, 20.0 - 30.0 * c];
        let past = with_cx(|cx| {
            let f = frame(corner, [c, 0.0, s], [0.0, 1.0, 0.0]);
            scx_make::block(&f, [mm(60.0); 3], cx).unwrap().body
        });
        let body = whole.cut_by(&common(&whole.tool(1.0), &past));
        for round in [false, true] {
            let case = format!("cut at a slope of {slope}, foot {foot}");
            let right = |size: f64| {
                let truth = whole.truth(0, LEFT, round, size);
                ends_right(&case, &body, LEFT, round, size, truth);
            };
            if let Some(most) = most {
                let BesideWhy::WallEnds { fits } = refused(&case, &body, LEFT, round, 0.9) else {
                    panic!("{case}: not refused with a size");
                };
                assert!(
                    (fits.mm() - most).abs() < 5e-5,
                    "{case}: {fits:?}, not {most}"
                );
                right(0.99 * most);
            } else {
                match blended(&body, &[LEFT], round, 0.2, Proofs::Prove) {
                    Ok(_) => right(0.2),
                    Err(e) => assert!(matches!(e, InsertError::BesideOpening { .. }), "{e:?}"),
                }
            }
        }
    }
}

/// Where the cone's rim leaves the edge within 10 degrees of its direction, the ordinary blend can take
/// the rim for the edge going on and stop square where the edge ends: refused by name, and built just
/// past that. The rim goes `slope sqrt(2)` to the side a mm there: 10 degrees at a slope of 0.12468.
#[test]
fn a_cone_whose_rim_goes_on_along_the_edge_is_refused_by_name() {
    let body = groove(false, 1.0, 1.8, 0.124).body(1.0);
    for (pick, round) in [(LEFT, false), (RIGHT, true)] {
        let why = refused("9.95 degrees", &body, pick, round, 0.3);
        assert_eq!(why, BesideWhy::AlongTheEdge);
    }
    let steeper = groove(false, 1.0, 1.8, 0.1255);
    steeper.is_right("10.06 degrees", 1.0, (0, LEFT), (false, 0.3));
    // at this foot the rims run back along the edge, and are not taken for it
    let foot = groove(true, 1.0, 1.8, 0.124);
    for (at, round) in [((0, LEFT), false), ((1, RIGHT), true)] {
        foot.is_right("a foot", 1.0, at, (round, 0.3));
    }
}

/// A bore of `radius`, its axis `turn` off the edge's direction and leaning (`y`, `z`) across it, `out`
/// off the edge's line at x = `at`, on the side the part is not.
fn leaning_bore(
    foot: bool,
    (radius, out): (f64, f64),
    (at, turn): (f64, f64),
    [y, z]: [f64; 2],
) -> Turned {
    let off = if foot { -out * H } else { out * H };
    Turned {
        foot,
        from: [at, -off, 20.0 + off],
        axis: [fmath::cos(turn), y * fmath::sin(turn), z * fmath::sin(turn)],
        outline: vec![
            [-150.0, 0.0],
            [-150.0, radius],
            [150.0, radius],
            [150.0, 0.0],
        ],
    }
}

/// A blend that passes beside a bore at a small angle to the edge ends in the flat through the bore's
/// axis, a long one. Its own border, twice as far off as the blend reaches, is nothing in its way; a
/// thin bore along the edge through the blend is.
#[test]
fn a_flat_end_beside_a_bore_that_leans_to_the_edge_is_not_crowded() {
    for (foot, turn, lean, round, pick) in [
        (false, 0.5, [H, H], false, LEFT),
        (false, 0.5, [H, H], true, RIGHT),
        (false, 0.2, [H, H], false, RIGHT),
        (true, 0.2, [H, H], true, LEFT),
        (true, 0.2, [H, H], false, RIGHT),
        (false, 0.2, [1.0, 0.0], false, LEFT),
    ] {
        let bore = leaning_bore(foot, (2.0, 1.5), (30.0, turn), lean);
        let size = if round { 1.5 } else { 1.0 };
        bore.is_right(&format!("{turn} rad"), 1.0, (1, pick), (round, size));
    }
    let thin = crate::sc::cylinder([-1.0, 0.5, 19.5], [1.0, 0.0, 0.0], 0.15, 62.0);
    let body = cut(
        &leaning_bore(false, (2.0, 1.5), (30.0, 0.5), [H, H]).body(1.0),
        &thin,
    );
    for pick in [LEFT, RIGHT] {
        assert_eq!(
            refused("thin bore", &body, pick, false, 1.0),
            BesideWhy::Crowded
        );
    }
}

/// A bore 0.0009 rad off the edge: the flat through its axis would be a thousand times as long as the
/// chamfer is wide. Refused by name, not ended square where the edge ends.
#[test]
fn a_bore_all_but_along_the_edge_is_refused_by_name() {
    let (s, c) = (fmath::sin(0.0009) * H, fmath::cos(0.0009));
    let (l, off) = (4000.0, 1.5 * H);
    let from = [0.5 * l - l * c, -off - l * s, 20.0 + off - l * s];
    let f = frame(from, [c, s, s], [0.0, H, -H]);
    let bore = with_cx(|cx| {
        scx_make::cylinder(&f, mm(2.0), mm(2.0 * l), cx)
            .unwrap()
            .body
    });
    let body = cut(&block([0.0; 3], [l, 30.0, 20.0]), &bore);
    let why = refused("bore", &body, [1.0, 0.0, 20.0], false, 1.0);
    assert_eq!(why, BesideWhy::AlongTheEdge);
}

/// Two upright bores of radii 1 and 1.5 run together. The middle of the gap is at 30.5 along the edge
/// and at 30.63 a line 0.9 behind it: no one plane halves it, and the end is refused by name from
/// either side.
#[test]
fn an_opening_of_two_unlike_walls_is_refused_by_name() {
    let upright = |x, r| crate::sc::cylinder([x, 0.0, -1.0], [0.0, 0.0, 1.0], r, 22.0);
    let body = cut(&cut(&plain(), &upright(29.5, 1.0)), &upright(31.0, 1.5));
    for pick in [LEFT, RIGHT] {
        assert_eq!(
            refused("bores", &body, pick, false, 2.0),
            BesideWhy::TwoWalls
        );
    }
}
