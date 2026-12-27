// Written for solidcorex. Apache-2.0.
//! A round or chamfer of the one picked edge of a flat top, wider than the top is deep (row
//! `PF8550`, Brett's case-lab report on `disc_rim_overflow`: two bites whose circles cross just
//! inside the rim leave a sliver of the disc between them). The top goes whole, its walls stay
//! and meet the blend and each other.
//!
//! The parts are 20 high, their picked edge at 50 from the axis (an arc) or on the plane `x = 50`
//! (a line). Their walls are two bites of radius 10 about `(45, +-9.5)`, which cross at
//! `x = 45 + sqrt(9.75) = 48.1225`, or two planes from `(48, 0)` out at one in two.
//!
//! Expected, by hand: the blend takes the integral over the depth of the top's width there times
//! the height the section loses there, `r - sqrt(r^2 - (r - d)^2)` at depth `d` under a round and
//! `r - d` under a chamfer; the width is an arc's, `2 rho theta(rho)`, or a chord's. By tanh-sinh
//! quadrature, to 1e-12.
//!
//! Row `PF8743`: the same with walls that lean, and with every face written as an exact net.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::{Plane, Surface};

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{
    block, common, cut, cylinder, edge_at, extrude_in, frame, polygon, rect, revolve_in, sound,
    union, vol,
};

/// `f` under a fresh operation context running `proofs`.
fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}
/// The upright through cylinder of radius `r` about `(x, y)`.
fn up(x: f64, y: f64, r: f64) -> Brep {
    cylinder([x, y, -1.0], [0.0, 0.0, 1.0], r, 22.0)
}
/// The walls cut by the two bites, and the piece between them alone.
fn bitten(of: &Brep) -> Brep {
    cut(&cut(of, &up(45.0, 9.5, 10.0)), &up(45.0, -9.5, 10.0))
}

fn alone(of: &Brep) -> Brep {
    common(&bitten(of), &block([45.0, -4.0, -1.0], [10.0, 8.0, 22.0]))
}

fn disc() -> Brep {
    common(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 50.0, 40.0),
        &block([-100.0, -100.0, -1.0], [200.0, 200.0, 21.0]),
    )
}

fn slab() -> Brep {
    block([0.0, -30.0, 0.0], [50.0, 60.0, 20.0])
}

/// How an ask is made of edges and a size.
type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

/// `body` with the edges at `at` blended by `ask` at `r`: sound in both modes, `lost` smaller,
/// with `faces` faces and `made` of them the blend's.
fn takes(
    name: &str,
    body: &Brep,
    at: &[[f64; 3]],
    (ask, r): (Ask, f64),
    lost: f64,
    faces: [usize; 2],
) {
    let picks: Vec<EdgeId> = at.iter().map(|p| edge_at(body, *p)).collect();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [ask(picks.clone(), r)];
            scx_blend::blend_with(body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{name} {r} {proofs:?}: {e:?}"));
        let out = &done.done.body;
        sound(&format!("{name} {r} {proofs:?}"), out);
        let gone = vol(body) - vol(out);
        assert!((gone - lost).abs() < 1e-6, "{name} {r} {proofs:?}: {gone}");
        assert_eq!(
            [out.faces().len(), done.made.len()],
            faces,
            "{name} {r} {proofs:?}"
        );
        assert!(
            done.made.iter().all(|m| picks.contains(&m.edge())),
            "{name} {r}"
        );
    }
}

const RIM: [[f64; 3]; 1] = [[50.0, 0.0, 20.0]];

/// Shallower than the top is deep, its corner stays; past it the top goes: six faces, then five.
#[test]
fn a_sliver_between_two_bites_loses_its_top_to_a_wide_blend() {
    let body = alone(&disc());
    for (ask, r, lost, faces) in [
        (round_ask as Ask, 0.5, 0.082_999_935, 6),
        (round_ask, 3.0, 1.965_868_771, 5),
        (round_ask, 10.0, 9.826_768_624, 5),
        (chamfer_ask, 3.0, 3.431_870_976, 5),
        (chamfer_ask, 10.0, 13.422_517_135, 5),
    ] {
        takes("bites in a disc", &body, &RIM, (ask, r), lost, [faces, 1]);
    }
}

/// The same on a straight edge between the bites, and on an arc between two flat walls.
#[test]
fn a_top_of_other_walls_goes_the_same_way() {
    let body = alone(&slab());
    takes(
        "bites in a slab",
        &body,
        &RIM,
        (round_ask, 10.0),
        9.856_035_813,
        [5, 1],
    );
    takes(
        "bites in a slab",
        &body,
        &RIM,
        (chamfer_ask, 3.0),
        3.442_059_183,
        [5, 1],
    );
    let body = common(&disc(), &wedge());
    takes(
        "flats in a disc",
        &body,
        &RIM,
        (round_ask, 10.0),
        13.353_175_258,
        [5, 1],
    );
    takes(
        "flats in a disc",
        &body,
        &RIM,
        (chamfer_ask, 10.0),
        18.603_831_546,
        [5, 1],
    );
}

/// Standing on a plate, the sliver's top goes and the plate under it is left alone.
#[test]
fn a_sliver_on_a_plate_loses_only_its_top() {
    let plate = cylinder([0.0; 3], [0.0, 0.0, 1.0], 50.0, 5.0);
    let body = union(&alone(&disc()), &plate);
    let faces = body.faces().len();
    takes(
        "on a plate",
        &body,
        &RIM,
        (round_ask, 10.0),
        9.826_768_624,
        [faces, 1],
    );
}

/// Brett's body: bites about rim points 23 degrees apart, whose circles cross 0.21 inside the
/// rim. Both pieces' rims are blended, each by itself: the sliver loses its top, and the rest is
/// blended up to the bites, its neck behind them kept sharp as at 22.9 degrees, where there is no
/// sliver. Volumes: the disc less the bites by the lens at each radius, less what the blend takes.
#[test]
fn the_sliver_beside_its_disc_is_blended_with_it() {
    let on_rim = |at: f64| {
        let a = at.to_radians();
        up(50.0 * fmath::cos(a), 50.0 * fmath::sin(a), 10.0)
    };
    let body = cut(&cut(&disc(), &on_rim(11.5)), &on_rim(-11.5));
    assert_eq!(body.lumps().count(), 2);
    let sharp = 151_064.720_953_42;
    assert!((vol(&body) - sharp).abs() < 1e-6);
    let both = [[50.0, 0.0, 20.0], [-50.0, 0.0, 20.0]];
    for (ask, r, whole) in [
        (round_ask as Ask, 10.0, 145_436.638_334_45),
        (round_ask, 0.5, 151_050.050_709_11),
        (chamfer_ask, 0.5, 151_030.580_350_12),
    ] {
        takes(
            "bites 23 apart",
            &body,
            &both,
            (ask, r),
            sharp - whole,
            [11, 2],
        );
    }
}

/// The upright prism between the two planes from `(48, 0)`.
fn wedge() -> Brep {
    use scx_num::{
        frame::Frame,
        units::Length,
        vector2d::Point2,
        vector3d::{Point3, Vec3},
    };
    let [a, b, c] = [[48.0, 0.0], [60.0, -6.0], [60.0, 6.0]].map(|[x, y]| Point2::new(x, y));
    let segs = [(a, b), (b, c), (c, a)]
        .map(|(p, q)| scx_planar::Segment::line(p, q))
        .to_vec();
    with_proofs(Proofs::Sample, |cx| {
        let reg = scx_planar::Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let f = Frame::new(
            Point3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        scx_make::extrude(
            &reg,
            &f,
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(22.0)),
            cx,
        )
        .unwrap()
        .body
    })
}

/// Rounded 12, wider than the bites' radius, the disc's round passes right over both bites and is
/// one with the sliver's (row PF8693): the rounded disc less both, 142997.729258 by the quadrature
/// of `round_over_opening`, never one piece alone.
#[test]
fn a_round_over_both_bites_does_not_take_the_sliver_alone() {
    let on_rim = |at: f64| {
        let a = at.to_radians();
        up(50.0 * fmath::cos(a), 50.0 * fmath::sin(a), 10.0)
    };
    let body = cut(&cut(&disc(), &on_rim(11.5)), &on_rim(-11.5));
    let picks = vec![
        edge_at(&body, [50.0, 0.0, 20.0]),
        edge_at(&body, [-50.0, 0.0, 20.0]),
    ];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [round_ask(picks.clone(), 12.0)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body;
        sound(&format!("both bites {proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 142_997.729_258).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(done.faces().len(), 11, "{proofs:?}");
    }
}

/// A tab on one of the flat walls within the round's depth joins the column to what is beside it:
/// the round is refused, or the tab is left whole and in one piece with the part. Below that
/// depth it is no concern of the round's, which takes what it takes without the tab.
#[test]
fn a_tab_on_a_wall_is_never_cut_off() {
    let plain = common(&disc(), &wedge());
    let tab = |z: f64| block([48.9, 0.35, z], [0.2, 1.65, 1.0]);
    let body = union(&plain, &tab(17.0));
    assert_eq!(body.lumps().count(), 1);
    let picks = vec![edge_at(&body, RIM[0])];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [round_ask(picks.clone(), 10.0)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        });
        match done {
            Err(e) => assert!(
                e.input_entities()
                    .contains(&scx_brep::Entity::Edge(picks[0])),
                "{proofs:?}: {e:?}"
            ),
            Ok(done) => {
                let out = &done.done.body;
                sound(&format!("tab {proofs:?}"), out);
                assert_eq!(out.lumps().count(), 1, "{proofs:?}");
                // the part of the tab clear of the wall
                let clear = block([48.8, 0.6, 16.9], [0.4, 1.5, 1.2]);
                let left = vol(&common(out, &clear));
                assert!((left - 0.2 * 1.4).abs() < 1e-9, "{proofs:?}: {left}");
            }
        }
    }
    let low = union(&plain, &tab(2.0));
    let faces = low.faces().len();
    takes(
        "a tab below the round",
        &low,
        &RIM,
        (round_ask, 10.0),
        13.353_175_258,
        [faces, 1],
    );
}

/// The other picks' warnings come with the body as they do without the sliver: a ball's eight
/// arcs whose rounds its chamfers take whole are each named, by the edges of the body given.
#[test]
fn the_other_picks_warnings_are_kept() {
    use crate::arcs_used_up::{arcs, capped, chamfer, round};
    let ball = capped(14.2, [0.0; 3]);
    let body = union(&common(&disc(), &wedge()), &ball);
    let (z, xy): (Vec<_>, Vec<_>) = arcs(&body)
        .into_iter()
        .filter(|a| a.2.x < 20.0)
        .partition(|a| a.1[2] != 0);
    let [z, xy] = [z, xy].map(|v| v.into_iter().map(|a| a.0).collect::<Vec<_>>());
    assert_eq!((z.len(), xy.len()), (8, 16));
    let others = [chamfer(xy, 4.0), round(z.clone(), 0.5)];
    let rim = edge_at(&body, RIM[0]);
    let run = |asks: &[BlendAsk]| {
        with_proofs(Proofs::Sample, |cx| {
            scx_blend::blend_with(&body, asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let not_honoured = |b: &scx_blend::Blended| -> Vec<scx_brep::op::Warning> {
        b.done
            .report
            .warnings
            .iter()
            .filter(|w| matches!(w.kind, scx_brep::op::WarningKind::PickNotHonoured { .. }))
            .copied()
            .collect()
    };
    let alone = run(&others);
    let both = run(&[others[0].clone(), round(vec![rim], 10.0), others[1].clone()]);
    let named = not_honoured(&alone);
    assert_eq!(named.len(), z.len(), "{named:?}");
    assert_eq!(not_honoured(&both), named);
    let lost = vol(&alone.done.body) - vol(&both.done.body);
    assert!((lost - 13.353_175_258).abs() < 1e-6, "{lost}");
}

// Leaning walls and nets (row PF8743). The same parts with a wall round the top leaning by `q`
// degrees, out below (the column widens) or in; expected by the same quadrature, the width and
// the picked wall's place taken at each depth.

/// The half space behind the plane through `p` whose outward normal is `n`.
fn behind(p: [f64; 3], n: [f64; 3]) -> Brep {
    let side = [-n[1], n[0], 0.0];
    extrude_in(
        &frame(p, n, side),
        rect([-150.0; 2], [150.0; 2]),
        vec![],
        -200.0,
        0.0,
    )
}

/// The wedge's two planes, leaning.
fn flared(of: &Brep, q: f64) -> Brep {
    let (s, c) = (fmath::sin(q.to_radians()), fmath::cos(q.to_radians()));
    let l = 5f64.sqrt();
    [1.0, -1.0].into_iter().fold(of.clone(), |b, k| {
        common(&b, &behind([48.0, 0.0, 20.0], [-c / l, k * 2.0 * c / l, s]))
    })
}

/// The solid of `profile`, in `(radius, z)`, turned about the upright axis through `(x, y)`.
fn turned(x: f64, y: f64, profile: &[[f64; 2]]) -> Brep {
    revolve_in(
        &frame([x, y, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(profile),
    )
}

/// Two bites whose radius falls by `tan q` a millimetre down from 10 at the top.
fn tapers(q: f64) -> [Brep; 2] {
    let r = |z: f64| 10.0 - fmath::tan(q.to_radians()) * (20.0 - z);
    let profile = [[0.0, -1.0], [r(-1.0), -1.0], [r(21.0), 21.0], [0.0, 21.0]];
    [9.5, -9.5].map(|y| turned(45.0, y, &profile))
}

/// The piece between the two [`tapers`].
fn tapered(of: &Brep, q: f64) -> Brep {
    between(of, &tapers(q))
}

/// The piece between two bites of radius 10 whose axes, `(45, +-9.5)` at the top, lean `q` apart
/// below.
fn drilled(of: &Brep, q: f64) -> Brep {
    let (s, c) = (fmath::sin(q.to_radians()), fmath::cos(q.to_radians()));
    between(
        of,
        &[1.0, -1.0].map(|k| {
            let from = [45.0, k * (9.5 + 40.0 * s), 20.0 - 40.0 * c];
            cylinder(from, [0.0, -k * s, c], 10.0, 60.0)
        }),
    )
}

fn between(of: &Brep, bites: &[Brep]) -> Brep {
    let left = bites.iter().fold(of.clone(), |b, t| cut(&b, t));
    common(&left, &block([44.0, -9.0, -1.0], [40.0, 18.0, 22.0]))
}

/// The disc, or the slab, whose picked wall leans.
fn cone(q: f64) -> Brep {
    let low = 50.0 + 20.0 * fmath::tan(q.to_radians());
    turned(
        0.0,
        0.0,
        &[[0.0, 0.0], [low, 0.0], [50.0, 20.0], [0.0, 20.0]],
    )
}

fn leaning_slab(q: f64) -> Brep {
    let n = [fmath::cos(q.to_radians()), 0.0, fmath::sin(q.to_radians())];
    common(
        &block([0.0, -30.0, 0.0], [90.0, 60.0, 20.0]),
        &behind([50.0, 0.0, 20.0], n),
    )
}

/// `body` with every face written as an exact net.
fn nets(body: &Brep) -> Brep {
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap();
    assert!(twin.kept.is_empty(), "{:?}", twin.kept);
    twin.body
}

/// Each blend takes the whole top and puts one face in its place, on the closed forms and on the
/// nets of the same part.
fn takes_the_top(name: &str, body: &Brep, blends: &[(Ask, f64, f64)]) {
    let faces = [body.faces().len(), 1];
    for of in [body, &nets(body)] {
        for &(ask, r, lost) in blends {
            takes(name, of, &RIM, (ask, r), lost, faces);
        }
    }
}

/// Side walls that lean, plane, taper and slanted bore, on an arc and on a straight edge.
#[test]
fn a_top_between_leaning_walls_goes_whole() {
    let (round, chamfer) = (round_ask as Ask, chamfer_ask as Ask);
    takes_the_top(
        "flats 5 out",
        &flared(&disc(), 5.0),
        &[
            (round, 3.0, 2.823_236_162),
            (round, 10.0, 20.842_266_740),
            (chamfer, 10.0, 37.111_223_368),
        ],
    );
    takes_the_top(
        "flats 20 out",
        &flared(&disc(), 20.0),
        &[(round, 10.0, 46.569_410_280), (chamfer, 3.0, 8.204_556_901)],
    );
    takes_the_top(
        "flats 5 in",
        &flared(&disc(), -5.0),
        &[(round, 10.0, 6.737_863_190), (chamfer, 10.0, 6.798_539_841)],
    );
    takes_the_top(
        "tapers 5 out",
        &tapered(&disc(), 5.0),
        &[(round, 3.0, 2.218_969_128), (chamfer, 3.0, 4.267_497_270)],
    );
    takes_the_top(
        "tapers 5 in, a straight edge",
        &tapered(&slab(), -5.0),
        &[(round, 3.0, 1.718_240_024), (chamfer, 3.0, 2.630_059_326)],
    );
    takes_the_top(
        "slanted bores 5 out",
        &drilled(&disc(), 5.0),
        &[(round, 3.0, 2.064_183_459), (chamfer, 3.0, 3.910_086_532)],
    );
    takes_the_top(
        "slanted bores 5 out, a straight edge",
        &drilled(&slab(), 5.0),
        &[(round, 3.0, 2.071_606_121), (chamfer, 3.0, 3.923_222_350)],
    );
}

/// Bites that taper fast open a neck under the top, 1.37 below it, well behind the round of 3; the
/// pin builds that one too. Tapering less, the neck lies under the round of 10.
#[test]
fn a_neck_behind_the_blend_leaves_the_top_to_it() {
    let (round, chamfer) = (round_ask as Ask, chamfer_ask as Ask);
    takes_the_top(
        "tapers 20 out",
        &tapered(&disc(), 20.0),
        &[(round, 3.0, 3.022_388_919), (chamfer, 3.0, 6.977_670_202)],
    );
    takes_the_top(
        "tapers 5 out, over the neck",
        &tapered(&disc(), 5.0),
        &[(round, 10.0, 17.262_417_871)],
    );
}

/// The neck opens within the blend, which runs on over it and out at the part's far end, `x = 44`: the two
/// bites part 1.37 (tapers) and 3.14 (slanted bores) below the top, and the chamfer of 10 is over
/// that end down to a depth of 4 (row PF9130). The round of 10 passes over the necks, 0.03 above the
/// tapers'. The volumes are integrals over `x` and `y` of the depth the blend takes of each
/// upright line, to 1e-9.
#[test]
fn a_blend_over_a_neck_runs_out_at_the_far_end() {
    let (round, chamfer) = (round_ask as Ask, chamfer_ask as Ask);
    takes_the_top(
        "tapers 20 out, over the end",
        &tapered(&disc(), 20.0),
        &[
            (chamfer, 10.0, 119.130_976_460),
            (round, 10.0, 44.006_765_442),
        ],
    );
    takes_the_top(
        "slanted bores 20 out, over the end",
        &drilled(&disc(), 20.0),
        &[
            (chamfer, 10.0, 69.921_559_656),
            (round, 10.0, 24.010_542_702),
        ],
    );
}

/// The far end written as two faces of its plane, parted at `z = 17` within the blend, is the end still.
#[test]
fn a_far_end_in_two_faces_of_one_plane_is_run_over() {
    let whole = tapered(&disc(), 20.0);
    let at_the_end =
        |f: &scx_brep::Face<'_>| f.uses().all(|u| (u.start().point().x - 44.0).abs() < 1e-6);
    let end = whole.faces().find(at_the_end).unwrap().id();
    let level = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 17.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let split = with_proofs(Proofs::Prove, |cx| {
        scx_boolean::split_faces(&whole, &[end], &[scx_boolean::Tool::Surface(&level)], cx)
    })
    .unwrap()
    .body;
    assert_eq!(split.faces().len(), whole.faces().len() + 1);
    // the top and the end's upper face go, and the blend comes
    let faces = [whole.faces().len(), 1];
    let ask = (chamfer_ask as Ask, 10.0);
    takes("split end", &split, &RIM, ask, 119.130_976_460, faces);
}

/// A tab on the far end `x = 44` that narrows to its tip at `x = 42`, about the height `z`: between the
/// upright planes over `plan` (y at the tip and at 44.5, on each side) and two that lean.
fn tab(plan: [[f64; 2]; 2], z: f64) -> Brep {
    let [[a, b], [c, d]] = plan;
    let upright = extrude_in(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        polygon(&[[42.0, a], [44.5, b], [44.5, d], [42.0, c]]),
        vec![],
        15.0,
        21.0,
    );
    let across = extrude_in(
        &frame([0.0, 0.0, z], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&[[41.0, -0.02], [45.0, -0.34], [45.0, 0.34], [41.0, 0.02]]),
        vec![],
        -4.0,
        4.0,
    );
    common(&upright, &across)
}

/// What stands on the far end within the blend's reach is no part of the column: with a tab there the
/// chamfer is not taken this way, and no tab is cut off. The chamfer is over `z = 60 - x`, so it takes a
/// tab's whole foot at `x = 44` and leaves its tip at `x = 42`. The four sides of a tab that narrows face
/// away from the picked edge as the far end does. One stands in the middle of the end, and one at its
/// outline, flush with a bite's wall.
#[test]
fn a_tab_on_the_far_end_is_never_cut_off() {
    let end = tapered(&disc(), 20.0);
    let middle = |z: f64| tab([[-0.1, -0.3], [0.1, 0.3]], z);
    let longer = common(
        &tapers(20.0).iter().fold(disc(), |b, t| cut(&b, t)),
        &block([41.0, -9.0, -1.0], [40.0, 18.0, 22.0]),
    );
    let beside = common(&longer, &tab([[0.3, 0.1], [3.0, 3.0]], 17.0));
    for (name, tab) in [
        ("straight", block([42.0, -0.3, 16.5], [2.5, 0.6, 1.0])),
        ("narrowing at 17", middle(17.0)),
        ("narrowing at 17.4", middle(17.4)),
        ("flush with a wall", beside),
    ] {
        let body = union(&end, &tab);
        assert_eq!(body.lumps().count(), 1, "{name}");
        if name == "narrowing at 17" {
            let v = vol(&body);
            assert!((v - 889.224_151_300).abs() < 1e-6, "{v}");
        }
        for of in [&body, &nets(&body)] {
            let pick = edge_at(of, RIM[0]);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let got = with_proofs(proofs, |cx| {
                    let asks = [chamfer_ask(vec![pick], 10.0)];
                    scx_blend::blend_with(of, &asks, &BlendOptions::default(), cx)
                });
                let e = got
                    .err()
                    .unwrap_or_else(|| panic!("{name} {proofs:?}: built"));
                assert_eq!(e.name(), "blend_unrolled", "{name} {proofs:?}: {e:?}");
                assert!(
                    e.input_entities().contains(&scx_brep::Entity::Edge(pick)),
                    "{name} {proofs:?}: {e:?}"
                );
            }
        }
    }
}

/// A tab right across the far end of the neck, parted from it by the bites 5 degrees in below: another
/// solid, clear of the blend. As nets it stays on them, and the chamfer of 12 takes what it takes of
/// the end alone (row `PF9998`). Volume: the gap between the bites over the chamfer's section, to the end.
#[test]
fn a_net_tab_apart_from_the_far_end_is_as_it_was() {
    let all = tapers(5.0).iter().fold(slab(), |b, t| cut(&b, t));
    let across = tab([[-9.0, -9.0], [9.0, 9.0]], 17.0);
    let own = common(&all, &block([41.0, -9.0, -1.0], [40.0, 18.0, 22.0]));
    let body = nets(&union(&tapered(&slab(), 5.0), &common(&across, &own)));
    assert_eq!(body.lumps().count(), 2);
    let tab = |f: &scx_brep::Face<'_>| f.surface_box().unwrap().max().x < 43.9;
    assert_eq!(body.faces().filter(tab).count(), 5);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let made = with_proofs(proofs, |cx| {
            let asks = [chamfer_ask(vec![edge_at(&body, RIM[0])], 12.0)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        let out = &made.done.body;
        sound("a tab apart from the end", out);
        assert_eq!(out.lumps().count(), 2);
        let gone = vol(&body) - vol(out);
        assert!((gone - 47.078_733_420).abs() < 1e-6, "{proofs:?}: {gone}");
        assert_eq!(changed(&body, &made, tab), [], "{proofs:?}");
    }
}

/// The picked edge's own wall leaning, alone and with the walls beside it.
#[test]
fn a_top_under_a_leaning_picked_wall_goes_whole() {
    let (round, chamfer) = (round_ask as Ask, chamfer_ask as Ask);
    takes_the_top(
        "a cone 10 out",
        &alone(&cone(10.0)),
        &[(round, 10.0, 11.524_073_575), (chamfer, 3.0, 4.110_087_425)],
    );
    takes_the_top(
        "a cone 10 in",
        &alone(&cone(-10.0)),
        &[(round, 3.0, 2.219_362_751), (chamfer, 10.0, 4.817_516_119)],
    );
    takes_the_top(
        "flats 5 out in a cone 10 out",
        &flared(&cone(10.0), 5.0),
        &[(round, 10.0, 18.459_344_618), (chamfer, 3.0, 6.146_814_730)],
    );
    takes_the_top(
        "slanted bores in a slab leaning 10",
        &drilled(&leaning_slab(10.0), 5.0),
        &[(round, 3.0, 1.589_097_969), (chamfer, 3.0, 4.594_175_318)],
    );
}

/// The faces of `body` that are not in `out` to the bit under their own ids, or are told of as
/// changed, of those `on` picks.
fn changed(
    body: &Brep,
    made: &scx_blend::Blended,
    on: impl Fn(&scx_brep::Face<'_>) -> bool,
) -> Vec<scx_brep::FaceId> {
    let faces = &made.done.changes.faces;
    (body.faces().filter(on))
        .filter(|f| {
            let now = made.done.body.face(f.id());
            !now.is_some_and(|g| f.same_content(g))
                || faces.kept(f.id()) != [f.id()]
                || faces.touch(f.id()).is_some()
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The sliver and the slab it was parted from, both on nets, the bites 5 degrees wider below: the
/// slab is another solid, in the plane of the sliver's top and touching nothing the blend cuts (row
/// `PF9998`; its nets were written as planes and cones, and the blend refused as in its way).
/// Volumes: the gap between the bites, `19 - 2 sqrt(r^2 - w^2)`, over the blend's section.
#[test]
fn the_slab_beside_a_net_sliver_keeps_its_nets() {
    let r = |z: f64| 10.0 + fmath::tan(5.0_f64.to_radians()) * (20.0 - z);
    let profile = [[0.0, -1.0], [r(-1.0), -1.0], [r(21.0), 21.0], [0.0, 21.0]];
    let whole = [9.5, -9.5].iter().fold(slab(), |b, &y| {
        let about = frame([45.0, y, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        cut(&b, &revolve_in(&about, polygon(&profile)))
    });
    let body = nets(&whole);
    let sides = (body.lumps().count(), body.faces().len());
    assert_eq!(sides, (2, 13));
    // the sliver lies past x = 48 and within a millimetre of y = 0
    let slab = |f: &scx_brep::Face<'_>| {
        let b = f.surface_box().unwrap();
        b.min().x < 46.0 || b.min().y < -3.0 || b.max().y > 3.0
    };
    assert_eq!(body.faces().filter(|f| !slab(f)).count(), 4);
    for (ask, r, lost) in [
        (chamfer_ask as Ask, 5.0, 3.597_354_756),
        (round_ask, 5.0, 2.981_501_888),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = with_proofs(proofs, |cx| {
                let asks = [ask(vec![edge_at(&body, RIM[0])], r)];
                scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
            })
            .unwrap_or_else(|e| panic!("{r} {proofs:?}: {e:?}"));
            let out = &made.done.body;
            sound("a sliver beside its slab", out);
            assert_eq!(out.lumps().count(), 2);
            let gone = vol(&body) - vol(out);
            assert!((gone - lost).abs() < 1e-6, "{r} {proofs:?}: {gone}");
            assert_eq!(changed(&body, &made, slab), [], "{r} {proofs:?}");
        }
    }
}

/// Upright walls written as exact nets give the closed forms' blend.
#[test]
fn a_top_between_net_walls_goes_whole() {
    for (name, body, lost) in [
        ("bites in a disc", alone(&disc()), 9.826_768_624),
        ("bites in a slab", alone(&slab()), 9.856_035_813),
        ("flats in a disc", common(&disc(), &wedge()), 13.353_175_258),
    ] {
        takes_the_top(name, &body, &[(round_ask as Ask, 10.0, lost)]);
    }
}

/// A tab on a leaning wall within the round's depth is never cut off.
#[test]
fn a_tab_on_a_leaning_wall_is_never_cut_off() {
    let body = union(
        &flared(&disc(), 5.0),
        &block([48.9, 0.35, 17.0], [0.2, 1.65, 1.0]),
    );
    assert_eq!(body.lumps().count(), 1);
    let pick = edge_at(&body, RIM[0]);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [round_ask(vec![pick], 10.0)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        });
        match done {
            Err(e) => assert!(
                e.input_entities().contains(&scx_brep::Entity::Edge(pick)),
                "{proofs:?}: {e:?}"
            ),
            Ok(done) => {
                let out = &done.done.body;
                sound(&format!("tab {proofs:?}"), out);
                assert_eq!(out.lumps().count(), 1, "{proofs:?}");
                // the part of the tab clear of the wall
                let clear = block([48.8, 1.0, 16.9], [0.4, 1.5, 1.2]);
                let left = vol(&common(out, &clear));
                assert!((left - 0.2).abs() < 1e-9, "{proofs:?}: {left}");
            }
        }
    }
}

/// A slab 30 x 10 with hollow bites at both ends of its side, the side's top edge rounded by 12:
/// asked to roll past the edge below it, the round takes the side whole. Volumes by quadrature.
#[test]
fn a_side_with_an_edge_facing_the_pick_is_rolled_past() {
    let slab = block([0.0, -20.0, 0.0], [30.0, 40.0, 10.0]);
    let body = [20.0, -20.0].iter().fold(slab, |b, y| {
        cut(&b, &cylinder([-1.0, *y, 5.0], [1.0, 0.0, 0.0], 10.0, 40.0))
    });
    let pick = edge_at(&body, [30.0, 0.0, 10.0]);
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..Default::default()
    };
    for of in [&body, &nets(&body)] {
        for (ask, gone) in [
            (round_ask as Ask, 649.212_337),
            (chamfer_ask, 1_460.743_932),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let got = with_proofs(proofs, |cx| {
                    scx_blend::blend_with(of, &[ask(vec![pick], 12.0)], &opts, cx)
                })
                .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
                let left = vol(of) - vol(&got.done.body);
                assert!((left - gone).abs() < 1e-4, "{proofs:?}: {left} not {gone}");
            }
        }
    }
}

/// The block `[0, 10] x [0, 10]`, 20 high, carried on past `(0, 10)` by a side that is an arc of 30,
/// hollow, and leaves the block's own side outward by `leave` degrees.
fn turned_out(leave: f64) -> Brep {
    let (a, turn) = (leave.to_radians(), 0.2);
    let c = [-30.0 * fmath::cos(a), 10.0 - 30.0 * fmath::sin(a)];
    let far = [
        c[0] + 30.0 * fmath::cos(a + turn),
        c[1] + 30.0 * fmath::sin(a + turn),
    ];
    crate::sc::extrude_xy(
        vec![
            crate::sc::line([0.0, 0.0], [10.0, 0.0]),
            crate::sc::line([10.0, 0.0], [10.0, far[1]]),
            crate::sc::line([10.0, far[1]], far),
            crate::sc::arc(c, 30.0, a + turn, -turn),
            crate::sc::line([0.0, 10.0], [0.0, 0.0]),
        ],
        Vec::new(),
        0.0,
        20.0,
    )
}

/// Where the end's hollow side turns out past the edge, some of the top lies beyond the edge's end
/// (row PF9226), and a blend wider than the top does not take it whole. A chamfer of 11 took
/// 953.12 and 891.75 there, for 600 on the edge's own length, with nothing said: beside the 5
/// degree side it takes that 600 (row PF9251), beside the 30 degree one it is refused. A round of
/// 11 beside the 5 degree side takes its section on the edge's length alone: kept on the top's
/// far edge, 10 in, as is the default (row PF9250), or rolled past it.
#[test]
fn a_top_that_runs_on_past_the_edges_end_is_not_taken_whole() {
    let blend = |body: &Brep, (ask, r): (Ask, f64), edge_overflow, proofs| {
        let e = edge_at(body, [0.0, 5.0, 20.0]);
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        with_proofs(proofs, |cx| {
            scx_blend::blend_with(body, &[ask(vec![e], r)], &opts, cx)
        })
    };
    let keep = EdgeOverflow::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for size in [10.1, 11.0] {
            let body = turned_out(5.0);
            let what = format!("a chamfer of {size} {proofs:?}");
            let out = blend(&body, (chamfer_ask, size), keep, proofs);
            let out = out.unwrap().done.body;
            sound(&what, &out);
            // the triangle over the 10 of the top, by the edge's 10
            let (took, want) = (vol(&body) - vol(&out), 100.0 * size - 500.0);
            assert!(
                (took - want).abs() < 1e-6 * want,
                "{what}: {took} for {want}"
            );
            let body = turned_out(30.0);
            let said = blend(&body, (chamfer_ask, size), keep, proofs);
            assert!(
                matches!(
                    said,
                    Err(scx_blend::InsertError::Corner { .. }
                        | scx_blend::InsertError::TooLarge { .. })
                ),
                "30 {size} {proofs:?}: {:?}",
                said.map(|m| vol(&body) - vol(&m.done.body))
            );
        }
        // 10 times the integral of 11 - sqrt(121 - (11 - x)^2) over x from 0 to 10
        let r = 11.0_f64;
        let under =
            0.5 * r * r * (fmath::asin(1.0) - fmath::asin(1.0 / r)) - 0.5 * 120.0_f64.sqrt();
        let past = 10.0 * (10.0 * r - under);
        // kept, the arc comes down to the top at the far edge: less its height there
        let kept = past - 100.0 * (r - 120.0_f64.sqrt());
        let body = turned_out(5.0);
        for (overflow, want) in [(keep, kept), (EdgeOverflow::RollPast, past)] {
            let what = format!("a round of 11 {overflow:?} {proofs:?}");
            let out = blend(&body, (round_ask, r), overflow, proofs);
            let out = out.unwrap().done.body;
            sound(&what, &out);
            let gone = vol(&body) - vol(&out);
            assert!((gone - want).abs() < 1e-6, "{what}: {gone} for {want}");
        }
    }
}
