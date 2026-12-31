// Written for solidcorex. Apache-2.0.
//! Issue 3805. A step whose wall carries a boss with a bore in its end, both long edges of the wall
//! blended in one request: the boss stands in the bands of the top edge's blend, which takes material
//! away, and of the foot's, which adds. The boss's sides go on down to the first, its bore up through
//! the fill of the second, whichever edge is named first.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, InsertError, KeepError};
use scx_boolean::BooleanOp;
use scx_brep::op::Settings;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::sc::b3::{
    block, chamfer_ask, close, cut, edge_near, frame, mm, op, p3, round_ask, shells, union, vol,
    with_cx,
};
use crate::sc::b5::with_settings;

/// The step's length, the wall's foot and its top, and where the wall stands.
const LONG: f64 = 80.0;
const FOOT: f64 = 20.0;
const TOP: f64 = 50.0;
const WALL: f64 = 30.0;

fn step() -> Brep {
    union(
        &block([0.0, 0.0, 0.0], [LONG, 2.0 * WALL, FOOT]),
        &block([0.0, WALL, 0.0], [LONG, 2.0 * WALL, TOP]),
    )
}

/// How an edge is blended.
#[derive(Clone, Copy, Debug)]
enum How {
    Round(f64),
    Chamfer(f64),
}

impl How {
    /// How far the blend's surface is from the wall, `t` from the edge along it.
    fn off(self, t: f64) -> f64 {
        match self {
            Self::Round(r) if t < r => r - (r * r - (r - t) * (r - t)).sqrt(),
            Self::Chamfer(d) if t < d => d - t,
            _ => 0.0,
        }
    }

    /// The area between the blend and the edge.
    fn area(self) -> f64 {
        match self {
            Self::Round(r) => r * r * (1.0 - PI / 4.0),
            Self::Chamfer(d) => d * d / 2.0,
        }
    }

    fn ask(self, b: &Brep, z: f64) -> BlendAsk {
        let e = vec![edge_near(b, p3(1.0, WALL, z), 1e-6)];
        match self {
            Self::Round(r) => round_ask(e, r),
            Self::Chamfer(d) => chamfer_ask(e, d),
        }
    }
}

/// A hole in a boss's end, `deep`, about `(x, z)` on the wall.
#[derive(Clone, Copy, Debug)]
struct Hole {
    at: [f64; 2],
    deep: f64,
    outline: Outline,
}

/// A circle of this radius, or a square of twice this side.
#[derive(Clone, Copy, Debug)]
enum Outline {
    Round(f64),
    Square(f64),
}

/// A round boss of radius `r` about `(40, z)` on the wall, `out` high, with holes in its end.
#[derive(Clone, Debug)]
struct Boss {
    r: f64,
    z: f64,
    out: f64,
    holes: Vec<Hole>,
}

/// One round bore of radius `bore` in the middle.
fn boss(r: f64, z: f64, out: f64, bore: f64, deep: f64) -> Boss {
    let hole = Hole {
        at: [40.0, z],
        deep,
        outline: Outline::Round(bore),
    };
    Boss {
        r,
        z,
        out,
        holes: vec![hole],
    }
}

/// A cylinder square to the wall about `(x, z)`, from `a` to `b` out of the wall, its seam at `turn`.
fn rod([x, z]: [f64; 2], r: f64, [a, b]: [f64; 2], turn: f64) -> Brep {
    let at = frame(
        p3(x, WALL - a, z),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(fmath::cos(turn), 0.0, fmath::sin(turn)),
    );
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(b - a), cx))
        .unwrap()
        .body
}

impl Boss {
    fn on(&self, b: &Brep, turn: f64) -> Brep {
        let mut b = union(b, &rod([40.0, self.z], self.r, [-8.0, self.out], turn));
        for h in &self.holes {
            let floor = self.out - h.deep;
            b = cut(
                &b,
                &match h.outline {
                    Outline::Round(r) => rod(h.at, r, [floor, WALL - 1.0], turn + 1.0),
                    Outline::Square(half) => block(
                        [h.at[0] - half, 1.0, h.at[1] - half],
                        [h.at[0] + half, WALL - floor, h.at[1] + half],
                    ),
                },
            );
        }
        b
    }

    /// The volume of the step with its edges blended, the boss and its holes, from how far each point of
    /// the wall is covered: nothing of it is read off a body. A hole deeper than the wall is thick ends at
    /// its back.
    fn want(&self, top: How, foot: How) -> f64 {
        let off = |z: f64| foot.off(z - FOOT) - top.off(TOP - z);
        let over = |outline: Outline, z: f64, height: &dyn Fn(f64) -> f64| {
            let n = 100_000;
            let step = 1.0 / f64::from(n);
            (0..n)
                .map(|i| (f64::from(i) + 0.5) * step)
                .map(|t| match outline {
                    Outline::Round(r) => {
                        let half = r * fmath::sin(t * PI);
                        2.0 * half * half * PI * step * height(z - r * fmath::cos(t * PI))
                    }
                    Outline::Square(h) => 4.0 * h * h * step * height(z - h + 2.0 * h * t),
                })
                .sum::<f64>()
        };
        let stands = over(Outline::Round(self.r), self.z, &|z| {
            (self.out - off(z)).max(0.0)
        });
        let bored: f64 = (self.holes.iter())
            .map(|h| {
                let floor = (self.out - h.deep).max(-WALL);
                over(h.outline, h.at[1], &|z| self.out.max(off(z)) - floor)
            })
            .sum();
        LONG * (2.0 * WALL * FOOT + WALL * (TOP - FOOT))
            + LONG * (foot.area() - top.area())
            + stands
            - bored
    }
}

fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    with_settings(&settings, |cx| {
        scx_blend::blend_with(b, asks, &BlendOptions::default(), cx)
    })
    .map(|m| m.done.body)
}

/// Whether the body checks clean at [`Scope::Full`] under `proofs`.
fn clean(b: &Brep, proofs: Proofs) -> bool {
    let settings = Settings::new().with_proofs(proofs);
    with_settings(&settings, |cx| scx_check::check(b, cx, Scope::Full))
        .unwrap()
        .is_clean()
}

/// Both edges blended, either named first, with either proofs: one clean body of `want`.
fn right(b: &Brep, (top, foot): (How, How), want: f64, what: &str) {
    let (t, f) = (top.ask(b, TOP), foot.ask(b, FOOT));
    for (order, asks) in [
        ("top first", [t.clone(), f.clone()]),
        ("foot first", [f, t]),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{what}, {order}, {proofs:?}");
            let made = blended(b, &asks, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            close(vol(&made), want, 1e-9, &what);
            assert!(clean(&made, proofs), "{what}");
            assert_eq!(shells(&made), 1, "{what}");
        }
    }
}

/// The issue's parts, with its volumes.
#[test]
fn a_bore_in_a_boss_under_both_rounds_stays_open_whichever_edge_is_first() {
    for (top, foot, on, want) in [
        (5.0, 25.0, boss(9.0, 37.0, 1.2, 5.0, 1.0), 178_276.754_626),
        (15.0, 15.0, boss(4.0, 33.0, 0.3, 1.5, 0.2), 168_006.392_669),
        (15.0, 15.0, boss(6.0, 31.0, 0.3, 3.0, 0.2), 167_994.315_205),
        (10.0, 20.0, boss(6.0, 36.0, 0.4, 3.0, 0.3), 173_154.274_804),
        (5.0, 25.0, boss(8.0, 39.0, 0.8, 5.0, 0.6), 178_289.588_600),
    ] {
        let how = (How::Round(top), How::Round(foot));
        let what = format!("{on:?} {how:?}");
        close(on.want(how.0, how.1), want, 1e-11, &what);
        right(&on.on(&step(), 0.0), how, want, &what);
    }
}

/// Chamfers as well as rounds, two bores, one off the middle, a square pocket, bores that end in the wall
/// and that go out at its back, and the seams turned.
#[test]
fn bores_of_other_kinds_under_other_blends_stay_open() {
    let round = |x: f64, z: f64, r: f64, deep: f64| Hole {
        at: [x, z],
        deep,
        outline: Outline::Round(r),
    };
    let on = |z: f64, holes: Vec<Hole>| Boss {
        r: 7.0,
        z,
        out: 1.6,
        holes,
    };
    let (r, c) = (How::Round, How::Chamfer);
    let square = Hole {
        at: [39.0, 37.5],
        deep: 1.3,
        outline: Outline::Square(2.5),
    };
    for (how, on, turn) in [
        (
            (c(7.0), r(23.0)),
            on(38.0, vec![round(40.0, 38.0, 4.0, 1.1)]),
            0.0,
        ),
        (
            (r(9.0), c(21.0)),
            on(37.0, vec![round(41.0, 35.5, 3.0, 1.4)]),
            0.6131,
        ),
        (
            (r(7.0), r(22.0)),
            on(
                38.0,
                vec![round(37.0, 37.0, 2.0, 0.9), round(43.0, 39.0, 1.5, 1.2)],
            ),
            PI,
        ),
        ((r(6.0), r(23.0)), on(38.0, vec![square]), 1.226),
        (
            (r(8.0), r(21.0)),
            on(37.5, vec![round(40.0, 37.5, 4.0, 5.0)]),
            1.9,
        ),
        (
            (c(6.0), c(22.0)),
            on(38.5, vec![round(40.0, 38.5, 3.5, 60.0)]),
            PI / 2.0,
        ),
    ] {
        let what = format!("{on:?} {how:?}");
        right(&on.on(&step(), turn), how, on.want(how.0, how.1), &what);
    }
}

/// A boss clear of the top edge's round, however near, is no matter of it: the box of a round is wider than
/// the round.
#[test]
fn a_bored_boss_just_short_of_the_top_round_is_kept_by_the_foot_s() {
    for (top, foot, on) in [
        (5.9, 24.0, boss(6.0, 38.0, 0.7, 3.0, 0.5)),
        (8.0, 20.0, boss(4.0, 37.0, 1.0, 2.0, 0.8)),
    ] {
        let how = (How::Round(top), How::Round(foot));
        right(
            &on.on(&step(), 0.4),
            how,
            on.want(how.0, how.1),
            &format!("{on:?} {how:?}"),
        );
    }
}

/// Each face of `b` stored as its spline copy, but for one that runs over its surface's seam, which has none
/// in one piece.
fn as_nets(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    for f in b.faces() {
        let Ok(net) = f.surface().to_nurbs(&f.uv_box().unwrap()) else {
            continue;
        };
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    let made = draft.finish(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// The same parts stored as splines build the same bodies, bores that end in the boss, in the wall and at its
/// back among them, and with the foot rounded alone, where the bore was filled without a message.
#[test]
fn a_bore_in_a_boss_stored_as_splines_stays_open() {
    for (top, foot, on) in [
        (5.0, 25.0, boss(9.0, 37.0, 1.2, 4.5, 0.84)),
        (6.0, 23.0, boss(8.0, 37.5, 1.5, 4.0, 4.5)),
        (7.0, 22.0, boss(8.0, 37.5, 1.5, 4.0, 60.0)),
    ] {
        let (top, foot) = (How::Round(top), How::Round(foot));
        let what = format!("{on:?} {top:?} {foot:?}");
        let b = as_nets(&on.on(&step(), 0.3));
        right(&b, (top, foot), on.want(top, foot), &what);
        let alone = blended(&b, &[foot.ask(&b, FOOT)], Proofs::Sample).unwrap();
        close(vol(&alone), on.want(How::Round(0.0), foot), 1e-9, &what);
        assert!(clean(&alone, Proofs::Sample), "{what}");
    }
}

/// A boss that leans, its bore along it, blind, into the wall and out at its back. Its sides go on under the
/// top round as they lean, not square to the wall, whatever the bore does. The volume is that of the edges
/// rounded first, then the boss joined and the bore cut.
#[test]
fn a_leaning_boss_s_bore_stays_open_and_its_sides_go_on_as_they_lean() {
    let how = (How::Round(5.0), How::Round(24.0));
    let plain = step();
    let first = [how.0.ask(&plain, TOP), how.1.ask(&plain, FOOT)];
    let rounded = blended(&plain, &first, Proofs::Prove).unwrap();
    for (lean, deep) in [([0.2, 0.0], 45.0), ([0.0, 0.15], 6.0), ([0.0, -0.15], 1.6)] {
        let way = Vec3::new(lean[0], -1.0, lean[1]);
        let way = way * (1.0 / way.length());
        let rod = |r: f64, from: f64, to: f64| {
            let across = Vec3::new(way.y, -way.x, 0.0);
            let across = across * (1.0 / across.length());
            let at = frame(p3(40.0, WALL, 37.0) + way * from, way, across);
            with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(to - from), cx))
                .unwrap()
                .body
        };
        let on = |b: &Brep| cut(&union(b, &rod(9.0, -9.0, 2.7)), &rod(4.5, 2.7 - deep, 29.0));
        right(
            &on(&plain),
            how,
            vol(&on(&rounded)),
            &format!("lean {lean:?}, bore {deep}"),
        );
    }
}

/// A hole drilled along the wall through the boss's side: nothing opens it through the foot's fill, so where
/// that stands in its mouth the round is refused by name, whichever edge is first and with the foot alone
/// (it was closed without a message). Where the fill keeps off it the boss stands with its hole.
#[test]
fn a_hole_through_a_boss_s_side_is_not_filled_without_a_message() {
    let plain = step();
    for out in [2.5, 5.0] {
        let on = |b: &Brep| {
            let along = frame(
                p3(5.0, WALL - out / 2.0, 37.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            );
            let hole = with_cx(|cx| scx_make::cylinder(&along, mm(0.3 * out), mm(70.0), cx));
            let bossed = union(b, &rod([40.0, 37.0], 8.5, [-8.0, out], 0.5));
            cut(&bossed, &hole.unwrap().body)
        };
        let b = on(&plain);
        let (top, foot) = (How::Round(8.0), How::Round(20.5));
        let rounded = blended(
            &plain,
            &[top.ask(&plain, TOP), foot.ask(&plain, FOOT)],
            Proofs::Prove,
        );
        right(
            &b,
            (top, foot),
            vol(&on(&rounded.unwrap())),
            &format!("{out} high"),
        );
        let (top, foot) = (top.ask(&b, TOP), How::Round(28.0).ask(&b, FOOT));
        let top = BlendAsk {
            size: How::Round(1.0).ask(&b, TOP).size,
            ..top
        };
        for asks in [
            vec![foot.clone()],
            vec![top.clone(), foot.clone()],
            vec![foot.clone(), top],
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let e = blended(&b, &asks, proofs).unwrap_err();
                let InsertError::Kept {
                    cause: KeepError::SealedCut { edge, cut },
                    ..
                } = &e
                else {
                    panic!("{out} high: {e}");
                };
                assert_eq!((edge, cut.len()), (&foot.edges[0], 1));
            }
        }
    }
}

/// Two small bosses the foot's fill covers in part and whole, both edges rounded 2: a pin with a cross
/// bore just off the wall, and a ball bored from the front to just off the wall. Both came out as if they
/// had no bore. The pin's was sealed in: 0.020042 short of what it adds is a hollow in the fill, and how
/// far the bore would run along the wall inside it no one said. The ball's, open through the fill, takes
/// 0.003248 (both by integration over the wall). Neither is opened yet, so both are refused by name.
#[test]
fn a_bore_the_fill_covers_in_a_small_pin_or_ball_is_not_lost_without_a_message() {
    let plain = step();
    let pin = |turn: f64| union(&plain, &rod([40.0, FOOT + 1.0], 0.5, [-1.0, 1.5], turn));
    let along = frame(
        p3(39.0, WALL - 0.1, FOOT + 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let cross = with_cx(|cx| scx_make::cylinder(&along, mm(0.08), mm(2.0), cx)).unwrap();
    let at = frame(
        p3(40.0, WALL + 0.4, FOOT + 1.2),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let ball = with_cx(|cx| scx_make::sphere(&at, mm(0.5), cx)).unwrap();
    let ball = union(&plain, &ball.body);
    let how = How::Round(2.0);
    let mut got = Vec::new();
    let ball = |turn: f64| cut(&ball, &rod([40.0, FOOT + 1.2], 0.09, [0.04, 1.0], turn));
    // the pin's seam beside the bore's mouths and through one of them
    let mut all = vec![
        ("pin", cut(&pin(0.5), &cross.body)),
        ("pin, its seam in a mouth", cut(&pin(0.0), &cross.body)),
        ("ball", ball(1.5)),
        ("ball, its bore turned", ball(0.0)),
    ];
    let nets = [
        "pin, nets",
        "pin, nets, seam in a mouth",
        "ball, nets",
        "ball, nets, turned",
    ];
    let copies: Vec<_> = nets
        .iter()
        .zip(&all)
        .map(|(n, (_, b))| (*n, as_nets(b)))
        .collect();
    all.extend(copies);
    for (what, b) in all {
        let (top, foot) = (how.ask(&b, TOP), how.ask(&b, FOOT));
        for asks in [
            vec![foot.clone()],
            vec![top.clone(), foot.clone()],
            vec![foot.clone(), top.clone()],
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                match blended(&b, &asks, proofs) {
                    Err(InsertError::Kept {
                        cause: KeepError::SealedCut { edge, cut },
                        ..
                    }) if edge == foot.edges[0] && cut.len() == 1 => {}
                    Err(e) => got.push(format!("{what} {} {proofs:?}: {e:?}", asks.len())),
                    Ok(done) => got.push(format!(
                        "{what} {} {proofs:?}: built {:.6} over the plain step",
                        asks.len(),
                        vol(&done) - vol(&plain)
                    )),
                }
            }
        }
    }
    assert!(got.is_empty(), "{got:#?}");
}

/// Whether the round is refused for a hole that is not opened, with the foot alone and with both edges in
/// either order.
fn sealed(b: &Brep, (top, foot): (How, How), what: &str) {
    let (t, f) = (top.ask(b, TOP), foot.ask(b, FOOT));
    let asks = [
        vec![f.clone()],
        vec![t.clone(), f.clone()],
        vec![f.clone(), t],
    ];
    for (asks, proofs) in
        (asks.iter()).flat_map(|a| [Proofs::Prove, Proofs::Sample].map(|p| (a, p)))
    {
        let e = blended(b, asks, proofs).map(|b| vol(&b));
        let Err(InsertError::Kept {
            cause: KeepError::SealedCut { edge, .. },
            ..
        }) = e
        else {
            panic!("{what}, {} edges, {proofs:?}: {e:?}", asks.len());
        };
        assert_eq!(Some(&edge), f.edges.first(), "{what}");
    }
}

fn ball(out: f64, r: f64) -> Brep {
    let at = frame(
        p3(40.0, WALL - out, 36.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    with_cx(|cx| scx_make::sphere(&at, mm(r), cx)).unwrap().body
}

/// A bore from the domed end of a boss whose floor the foot's fill reaches from below, far from its mouth: it
/// was filled that far without a message. With a flat floor the fill takes its rim, with a ball's it stands
/// up in the middle of it and leaves every edge there was. Where the fill stays under the floor the boss is
/// kept with its bore. Stored as splines too.
#[test]
fn a_bore_from_a_domed_end_is_not_filled_from_below_without_a_message() {
    let plain = step();
    let long = rod([40.0, 36.0], 6.0, [-8.0, 9.0], 0.5);
    let domed = op(&long, &ball(-14.0, 18.0), BooleanOp::Intersect);
    let flat = rod([40.0, 36.0], 2.0, [1.0, 12.0], 1.0);
    let end = rod([40.0, 36.0], 2.0, [3.0, 12.0], 1.0);
    for (what, bore) in [("flat", flat), ("ball", union(&ball(3.0, 2.0), &end))] {
        let on = |b: &Brep| cut(&union(b, &domed), &bore);
        let b = on(&plain);
        for (form, b) in [("exact", b.clone()), ("nets", as_nets(&b))] {
            sealed(
                &b,
                (How::Round(1.0), How::Round(24.0)),
                &format!("{what} {form}"),
            );
        }
        let how = (How::Round(1.0), How::Round(15.0));
        let asks = [how.0.ask(&plain, TOP), how.1.ask(&plain, FOOT)];
        let rounded = blended(&plain, &asks, Proofs::Prove).unwrap();
        right(&b, how, vol(&on(&rounded)), what);
    }
}

/// A bored boss with a rounded mouth: nothing opens it yet, so it is refused where the fill reaches its bore.
/// A smaller boss on it with a rounded foot is no hole, and is kept.
#[test]
fn a_bore_with_a_rounded_mouth_is_not_filled_without_a_message() {
    let plain = step();
    let how = (How::Round(1.0), How::Round(24.0));
    let asks = [how.0.ask(&plain, TOP), how.1.ask(&plain, FOOT)];
    let rounded = blended(&plain, &asks, Proofs::Prove).unwrap();
    let flat = rod([40.0, 36.0], 7.0, [-8.0, 1.6], 0.5);
    let soft = |b: &Brep| {
        let e = b.edges().find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let q = v.point();
                let d = (q - p3(40.0, q.y, 36.0)).length();
                (d - 3.0).abs() < 1e-6 && (q.y - (WALL - 1.6)).abs() < 1e-6
            })
        });
        let ask = round_ask(vec![e.unwrap().id()], 0.4);
        blended(b, &[ask], Proofs::Prove).unwrap()
    };
    let bored = soft(&cut(&flat, &rod([40.0, 36.0], 3.0, [0.8, 4.0], 0.7)));
    sealed(&union(&plain, &bored), how, "mouth");
    let stepped = soft(&union(&flat, &rod([40.0, 36.0], 3.0, [0.0, 4.0], 0.7)));
    let want = vol(&union(&rounded, &stepped));
    right(&union(&plain, &stepped), how, want, "step");
}

/// A bridge on two feet with a bore in each: no foot alone cuts it off, so it was read as no boss and the fill
/// rose in the bores without a message, or the round was refused where one goes on into the wall.
#[test]
fn the_bores_of_a_boss_on_two_feet_stay_open() {
    let plain = step();
    let how = (How::Round(2.0), How::Round(24.0));
    let bar = block([25.0, WALL - 3.0, 30.0], [55.0, WALL + 5.0, 44.0]);
    let slot = block([32.0, WALL - 1.5, 29.0], [48.0, WALL, 45.0]);
    let bridge = cut(&bar, &slot);
    let asks = [how.0.ask(&plain, TOP), how.1.ask(&plain, FOOT)];
    let rounded = blended(&plain, &asks, Proofs::Prove).unwrap();
    for floor in [1.0, -3.0] {
        let on = |b: &Brep| {
            let one = cut(
                &union(b, &bridge),
                &rod([28.5, 37.0], 2.0, [floor, 9.0], 1.0),
            );
            cut(&one, &rod([51.5, 36.0], 1.5, [0.7, 9.0], 1.0))
        };
        let (b, want) = (on(&plain), vol(&on(&rounded)));
        right(&b, how, want, &format!("to {floor}"));
        right(&as_nets(&b), how, want, &format!("to {floor}, nets"));
    }
}

/// The bar of [`the_bores_of_a_boss_on_two_feet_stay_open`] with `slot` taken out under it, on `b`.
fn bridge(b: &Brep, slot: &Brep) -> Brep {
    let bar = block([25.0, WALL - 3.0, 30.0], [55.0, WALL + 5.0, 44.0]);
    union(b, &cut(&bar, slot))
}

fn slot() -> Brep {
    block([32.0, WALL - 1.5, 29.0], [48.0, WALL, 45.0])
}

/// The mouth of a bore of radius `r` about `(x, z)` in the bar's end rounded by 0.4.
fn softened(b: &Brep, ([x, z], r): ([f64; 2], f64)) -> Brep {
    let e = b.edges().find(|e| {
        [e.start(), e.end()].iter().all(|v| {
            let q = v.point();
            let d = (q - p3(x, q.y, z)).length();
            (d - r).abs() < 1e-6 && (q.y - (WALL - 3.0)).abs() < 1e-6
        })
    });
    let ask = round_ask(vec![e.unwrap().id()], 0.4);
    blended(b, &[ask], Proofs::Prove).unwrap()
}

/// A bridge on two feet with two bores of which one has, or both have, a rounded mouth: nothing opens that
/// one, and the fill rose in it without a message, its neighbour read as a bore or not, whichever was bored
/// first. Refused where the fill reaches its floor, and kept where it ends under it.
#[test]
fn a_rounded_mouth_beside_a_bore_on_two_feet_is_not_filled_without_a_message() {
    let plain = step();
    let how = (How::Round(2.0), How::Round(24.0));
    let asks = [how.0.ask(&plain, TOP), how.1.ask(&plain, FOOT)];
    let rounded = blended(&plain, &asks, Proofs::Prove).unwrap();
    let holes = [([28.5, 37.0], 2.0), ([51.5, 36.0], 1.5)];
    for (soft, turned) in [(0b01, false), (0b01, true), (0b10, false), (0b11, true)] {
        let on = |b: &Brep, floor: f64| {
            let mut b = bridge(b, &slot());
            for k in if turned { [1, 0] } else { [0, 1] } {
                let (at, r) = holes[k];
                b = cut(&b, &rod(at, r, [floor, 9.0], 1.0));
                if soft >> k & 1 == 1 {
                    b = softened(&b, holes[k]);
                }
            }
            b
        };
        let what = format!("rounded {soft:02b}, turned {turned}");
        let b = on(&plain, 1.0);
        sealed(&b, how, &what);
        sealed(&as_nets(&b), how, &format!("{what}, nets"));
        // the fill is 1.75 high at the lowest point of the one, 2.01 at that of the other
        let want = vol(&on(&rounded, 2.1));
        right(
            &on(&plain, 2.1),
            how,
            want,
            &format!("{what}, over the fill"),
        );
    }
}

/// A hole along the wall through a foot of the bridge, with a bore beside it and without: refused where the
/// fill reaches its mouth, kept where it does not. The passage between the feet is no hole, its ceiling flat,
/// a vault that goes on smoothly to them or one between two flat strips: the fill stands in it.
#[test]
fn a_hole_through_a_foot_is_told_from_the_passage_between_the_feet() {
    let plain = step();
    let how = (How::Round(2.0), How::Round(24.0));
    let asks = [how.0.ask(&plain, TOP), how.1.ask(&plain, FOOT)];
    let rounded = blended(&plain, &asks, Proofs::Prove).unwrap();
    let bore = rod([51.5, 36.0], 1.5, [0.7, 9.0], 1.0);
    let along = |z: f64| {
        let at = frame(p3(24.0, WALL - 0.8, z), Vec3::X, Vec3::Y);
        with_cx(|cx| scx_make::cylinder(&at, mm(0.4), mm(10.0), cx))
            .unwrap()
            .body
    };
    let vault = |half: f64| {
        let at = frame(p3(40.0, WALL - 0.5, 29.0), Vec3::Z, Vec3::X);
        let round = with_cx(|cx| scx_make::cylinder(&at, mm(2.0), mm(16.0), cx));
        let legs = block([40.0 - half, WALL - 0.5, 29.0], [40.0 + half, WALL, 45.0]);
        union(&round.unwrap().body, &legs)
    };
    for bored in [false, true] {
        let on = |b: &Brep, under: &Brep, hole: Option<f64>| {
            let mut b = bridge(b, under);
            if let Some(z) = hole {
                b = cut(&b, &along(z));
            }
            if bored { cut(&b, &bore) } else { b }
        };
        sealed(&on(&plain, &slot(), Some(38.0)), how, &format!("{bored}"));
        for (what, under, hole) in [
            ("over the fill", slot(), Some(42.0)),
            ("slot", slot(), None),
            ("vault", vault(2.0), None),
            ("vault between ledges", vault(4.0), None),
        ] {
            let what = format!("{what}, bored {bored}");
            let b = on(&plain, &under, hole);
            let want = vol(&on(&rounded, &under, hole));
            right(&b, how, want, &what);
            right(&as_nets(&b), how, want, &format!("{what}, nets"));
        }
    }
}

/// A hole along the wall whose mouth the fill just reaches, or all but covers, with the boss's seam beside the
/// mouth, through it and a hair inside its end: refused, however short what is left of the rim, and kept
/// where the fill ends a hair under it.
#[test]
fn a_mouth_nicked_or_all_but_covered_across_a_seam_is_told() {
    let plain = step();
    // how far the mouth's rim stands out of the fill of a round of `r`, at each of its points
    let over = |r: f64| {
        (0..4000).map(move |k| {
            let a = f64::from(k) * PI / 2000.0;
            1.25 + 0.75 * fmath::cos(a) - How::Round(r).off(17.0 + 0.75 * fmath::sin(a))
        })
    };
    let least = |r: f64| over(r).fold(f64::MAX, f64::min);
    let most = |r: f64| over(r).fold(f64::MIN, f64::max);
    let size = |reach: &dyn Fn(f64) -> f64, left: f64| {
        let (mut lo, mut hi) = (17.8, 40.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if reach(mid) > left {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        How::Round(lo)
    };
    let along = frame(
        p3(5.0, WALL - 1.25, 37.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let hole = with_cx(|cx| scx_make::cylinder(&along, mm(0.75), mm(70.0), cx));
    let hole = hole.unwrap().body;
    for turn in [0.0, 0.0882] {
        let on = |b: &Brep| {
            let bossed = union(b, &rod([40.0, 37.0], 8.5, [-8.0, 2.5], turn));
            cut(&bossed, &hole)
        };
        let b = on(&plain);
        let top = How::Round(1.0);
        for foot in [size(&most, 1e-4), size(&least, -1e-4)] {
            sealed(&b, (top, foot), &format!("{foot:?}, seam at {turn}"));
        }
        let how = (top, size(&least, 1e-3));
        let asks = [how.0.ask(&plain, TOP), how.1.ask(&plain, FOOT)];
        let rounded = blended(&plain, &asks, Proofs::Prove).unwrap();
        right(
            &b,
            how,
            vol(&on(&rounded)),
            &format!("under, seam at {turn}"),
        );
    }
}
