// Written for solidcorex. Apache-2.0.
//! A hole that ends inside a boss keeps its end under a blend of the wall's foot (scx issues 4047 and
//! 3986). Only a cut open at the boss's top goes on up through the fill.
//!
//! Two parts. A plate 40 x 30 x 10 with a wall 12 high along y = 0 .. 10 and a boss before the wall's foot, all of
//! it under the blend, drilled from below. A step 80 x 60 with a wall 30 high and a boss on that wall, its foot
//! rounded by just the wall's height. Every volume is a closed form, or one integral round the hole.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, Blended, blend_with};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::blend_ends::with_settings;
use crate::sc::b3::{
    block, chamfer_ask, close, cut, edges_at, faces, frame, full_clean, mm, p3, round_ask, union,
    vol, with_cx,
};

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// A cylinder about `base + axis * [lo, hi]`, its seam turned by `seam`.
fn rod(base: [f64; 3], axis: Vec3, r: f64, [lo, hi]: [f64; 2], seam: f64) -> Brep {
    let x = if axis.x.abs() > 0.5 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let turned = x * fmath::cos(seam) + axis.cross(x) * fmath::sin(seam);
    let at = p3(base[0], base[1], base[2]) + axis * lo;
    with_cx(|cx| scx_make::cylinder(&frame(at, axis, turned), mm(r), mm(hi - lo), cx))
        .unwrap()
        .body
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
/// Where the boss of the plate stands: 3 before the wall's foot.
const AT: [f64; 3] = [10.0, -3.0, 0.0];
/// The picked point of the wall's foot.
const FOOT: Point3 = Point3::new(30.0, 0.0, 10.0);
/// The plate and its wall.
const PLATE: f64 = 40.0 * 40.0 * 10.0 + 40.0 * 10.0 * 12.0;

fn plate() -> Brep {
    union(
        &block([0.0, -30.0, 0.0], [40.0, 10.0, 10.0]),
        &block([0.0, 0.0, 10.0], [40.0, 10.0, 22.0]),
    )
}

/// The plate with its boss, 1 high and 1 in radius.
fn bossed(seam: f64) -> Brep {
    union(&plate(), &rod(AT, UP, 1.0, [9.0, 11.0], seam))
}

/// What a chamfer and a round of 8 along the foot add, each covering the boss.
fn fills() -> [(BlendAsk, f64); 2] {
    let foot = edges_at(&bossed(0.0), &[FOOT]);
    [
        (chamfer_ask(foot.clone(), 8.0), 32.0 * 40.0),
        (round_ask(foot, 8.0), (1.0 - FRAC_PI_4) * 64.0 * 40.0),
    ]
}

fn blended(b: &Brep, ask: &BlendAsk, at: Point3, proofs: Proofs) -> Blended {
    let ask = BlendAsk {
        edges: edges_at(b, &[at]),
        ..ask.clone()
    };
    with_settings(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
}

/// Where the vertices of the face `f` of `b` are.
fn corners(b: &Brep, f: FaceId) -> Vec<Point3> {
    let ends = b.face(f).unwrap().uses().flat_map(|u| u.edge().ends());
    ends.map(|v| b.vertex(v).unwrap().point()).collect()
}

/// The faces of `b` with every vertex within `r` of the axis through `at` along z.
fn about(b: &Brep, at: [f64; 3], r: f64) -> Vec<FaceId> {
    let near = |f: &scx_brep::Face<'_>| {
        let on = |p: &Point3| fmath::hypot(p.x - at[0], p.y - at[1]) < r + 1e-6;
        corners(b, f.id()).iter().all(on)
    };
    b.faces().filter(near).map(scx_brep::Face::id).collect()
}

/// The highest vertex of the faces `of`.
fn top(b: &Brep, of: &[FaceId]) -> f64 {
    let z = of.iter().flat_map(|&f| corners(b, f));
    z.map(|p| p.z).fold(f64::NEG_INFINITY, f64::max)
}

/// The issue's rows: the hole ends where it was drilled, below, at and above the plate's top, whichever is made
/// first. A boss drilled through has its hole open under the chamfer too.
#[test]
fn a_hole_from_below_keeps_its_end_under_the_blend() {
    for (ask, fill) in fills() {
        for end in [9.5, 10.0, 10.1, 10.5, 10.9] {
            for proofs in BOTH {
                let what = format!("{:?} to {end} {proofs:?}", ask.size);
                let hole = rod(AT, UP, 0.5, [-1.0, end], 0.3);
                let made = blended(&cut(&bossed(0.0), &hole), &ask, FOOT, proofs)
                    .done
                    .body;
                full_clean(&made, &what);
                close(vol(&made), PLATE + fill - FRAC_PI_4 * end, 1e-9, &what);
                let of = about(&made, AT, 0.5);
                assert_eq!(of.len(), 2, "{what}: a wall and an end");
                assert!((top(&made, &of) - end).abs() < 1e-9, "{what}");
                let after = cut(&blended(&bossed(0.0), &ask, FOOT, proofs).done.body, &hole);
                close(vol(&made), vol(&after), 1e-9, &what);
                assert_eq!(faces(&made), faces(&after), "{what}");
            }
        }
    }
    let (chamfer, fill) = fills()[0].clone();
    let open = cut(&bossed(0.0), &rod(AT, UP, 0.5, [-1.0, 20.0], 0.3));
    let made = blended(&open, &chamfer, FOOT, Proofs::Sample).done.body;
    full_clean(&made, "through");
    // the chamfer stands 5 over the plate's top on the hole's axis
    close(vol(&made), PLATE + fill - FRAC_PI_4 * 15.0, 1e-9, "through");
}

/// Nothing hangs on where the seams lie, nor on the planes being planes.
#[test]
fn neither_seams_nor_spline_copies_move_the_hole_s_end() {
    for (ask, fill) in fills() {
        for seam in [0.0, 0.6131, 1.226, FRAC_PI_2, 1.9] {
            let hole = rod(AT, UP, 0.5, [-1.0, 10.5], seam);
            let part = cut(&bossed(1.9 - seam), &hole);
            let flat = part
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)));
            let flat: Vec<FaceId> = flat.map(scx_brep::Face::id).collect();
            let twin = scx_bodyq::nurbs_twin(&part, &flat).unwrap().body;
            for (b, of) in [(&part, "planes"), (&twin, "splines")] {
                let what = format!("{:?} seam {seam} {of}", ask.size);
                let made = blended(b, &ask, FOOT, Proofs::Sample).done.body;
                full_clean(&made, &what);
                close(vol(&made), PLATE + fill - FRAC_PI_4 * 10.5, 1e-9, &what);
            }
        }
    }
}

/// Two bosses under one blend, one of them drilled; a space closed on all sides stays as it is; so does a stepped
/// hole.
#[test]
fn each_boss_keeps_what_is_in_it() {
    for (ask, fill) in fills() {
        let second = [25.0, AT[1], 0.0];
        let two = union(&bossed(0.0), &rod(second, UP, 1.0, [9.0, 11.0], 0.0));
        let hole = rod(AT, UP, 0.5, [-1.0, 10.5], 0.0);
        let stepped = union(
            &rod(AT, UP, 0.8, [-1.0, 10.2], 0.0),
            &rod(AT, UP, 0.5, [9.0, 10.6], 0.0),
        );
        let closed = rod(AT, UP, 0.5, [9.0, 10.5], 0.0);
        for (tool, gone, name) in [
            (&hole, FRAC_PI_4 * 10.5, "one of two"),
            (&stepped, PI * (0.64 * 10.2 + 0.25 * 0.4), "stepped"),
            (&closed, FRAC_PI_4 * 1.5, "closed"),
        ] {
            let what = format!("{:?} {name}", ask.size);
            let made = blended(&cut(&two, tool), &ask, FOOT, Proofs::Sample)
                .done
                .body;
            full_clean(&made, &what);
            close(vol(&made), PLATE + fill - gone, 1e-9, &what);
        }
    }
}

/// The wall's top edge chamfered in the same request, whichever is picked first.
#[test]
fn the_order_of_the_picks_does_not_matter() {
    let part = cut(&bossed(0.0), &rod(AT, UP, 0.5, [-1.0, 10.5], 0.3));
    let top_edge = edges_at(&part, &[p3(30.0, 0.0, 22.0)]);
    let foot = edges_at(&part, &[FOOT]);
    for (ask, fill) in fills() {
        let foot = BlendAsk {
            edges: foot.clone(),
            ..ask
        };
        let other = chamfer_ask(top_edge.clone(), 1.0);
        for asks in [[foot.clone(), other.clone()], [other, foot]] {
            let what = format!("{:?} first", asks[0].size);
            let made = with_settings(Proofs::Sample, |cx| {
                blend_with(&part, &asks, &BlendOptions::default(), cx)
            });
            let made = made.unwrap().done.body;
            full_clean(&made, &what);
            let want = PLATE + fill - FRAC_PI_4 * 10.5 - 0.5 * 40.0;
            close(vol(&made), want, 1e-9, &what);
        }
    }
}

/// The grooves of [`grooved`], half as wide as they are: one wider than the hole, whose mouth is a hole in its
/// ceiling, so that the hole is lifted, and one narrower, that the hole cuts the sides of, so that the air in the
/// boss is filled.
const WIDE: f64 = 0.32;
const NARROW: f64 = 0.12;

/// A blind hole to `end` beside a bore from the boss's top, both under the chamfer, the blind one open into a
/// groove below, `half` to each side of its axis; and the volume the groove, the hole and the bore take from the
/// part and its chamfer.
fn grooved(end: f64, half: f64) -> (Brep, f64) {
    let r = 0.23;
    let bore = rod([9.58, AT[1], 0.0], UP, 0.27, [8.25, 20.0], 0.0);
    let blind = union(
        &rod([10.42, AT[1], 0.0], UP, r, [7.0, end], 0.0),
        &block([10.42 - half, -31.0, -1.0], [10.42 + half, -2.5, 8.0]),
    );
    // what of the hole's section lies in the groove, for 1 of its height
    let d = half.min(r);
    let both = 2.0 * (d * (r * r - d * d).sqrt() + r * r * fmath::asin(d / r));
    // the chamfer stands 5 over the plate's top on the boss's axis
    let bored = PI * 0.27 * 0.27 * 6.75;
    let gone = bored + 2.0 * half * 27.5 * 8.0 + PI * r * r * (end - 7.0) - both;
    (cut(&cut(&bossed(0.0), &bore), &blind), gone)
}

/// The air of a bore open at the boss's top is told from that of a hole beside it in the same boss, which stays
/// joined to a groove: the one goes on up through the chamfer, the other ends where it was drilled.
#[test]
fn a_groove_beside_an_open_bore_keeps_its_end() {
    let (ask, fill) = fills()[0].clone();
    for (end, half) in [(10.4, WIDE), (10.85, WIDE), (10.4, NARROW), (10.85, NARROW)] {
        let (part, gone) = grooved(end, half);
        for proofs in BOTH {
            let what = format!("to {end} groove {half} {proofs:?}");
            let made = blended(&part, &ask, FOOT, proofs).done.body;
            full_clean(&made, &what);
            close(vol(&made), PLATE + fill - gone, 1e-9, &what);
            let of = about(&made, [10.42, AT[1], 0.0], 0.23);
            assert!((top(&made, &of) - end).abs() < 1e-9, "{what}");
        }
    }
}

/// A hole to 10.2 with most of a ball over its end, 0.4 in radius about 10.4, its poles beside it; and what the two
/// take. From the hole the ball's one edge is not told to be no hole in it, so the ball is lifted first and the
/// rest in a second round.
fn ball_ended() -> (Brep, f64) {
    let at = frame(p3(AT[0], AT[1], 10.4), Vec3::new(1.0, 0.0, 0.0), UP);
    let most = with_cx(|cx| scx_make::sphere(&at, mm(0.4), cx)).unwrap();
    let tool = union(&rod(AT, UP, 0.8, [-1.0, 10.2], 0.0), &most.body);
    // the ball less its cap below 10.2, 0.2 high
    let ball = 4.0 / 3.0 * 0.064 - 0.04 * (0.4 - 0.2 / 3.0);
    let gone = PI * (0.64 * 10.2 + ball);
    (cut(&bossed(0.0), &tool), gone)
}

/// A stepped hole comes back whole whichever step was drilled first, and where its inner step ends in a ball.
#[test]
fn a_stepped_hole_comes_back_whole() {
    let wide = rod(AT, UP, 0.8, [-1.0, 10.2], 0.0);
    let deep = rod(AT, UP, 0.5, [-1.0, 10.6], 0.0);
    let stepped = PI * (0.64 * 10.2 + 0.25 * 0.4);
    let (ball, of_ball) = ball_ended();
    for (part, gone, name) in [
        (cut(&cut(&bossed(0.0), &wide), &deep), stepped, "wide first"),
        (cut(&cut(&bossed(0.0), &deep), &wide), stepped, "deep first"),
        (ball, of_ball, "ball"),
    ] {
        for (ask, fill) in fills() {
            for proofs in BOTH {
                let what = format!("{:?} {name} {proofs:?}", ask.size);
                let made = blended(&part, &ask, FOOT, proofs).done.body;
                full_clean(&made, &what);
                close(vol(&made), PLATE + fill - gone, 1e-9, &what);
            }
        }
    }
}

/// Sets the stop where the phase `at` begins.
struct StopAt<'a> {
    stop: &'a Stop,
    at: &'static str,
}

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase(self.at) {
            self.stop.set();
        }
    }
}

/// A stop set as a second step's history is joined to the first's, as the air is picked, as the open part of it is
/// taken out and as its names are put together comes out as a stop. Each of the two parts gets there: with no
/// stop set there the blend would be made.
#[test]
fn a_stop_between_the_steps_is_heard() {
    let mut missed = Vec::new();
    for (part, phases) in [
        (ball_ended().0, &["hole.next_step"][..]),
        (
            grooved(10.4, NARROW).0,
            &["hole.pick_air", "hole.open_air", "hole.air_names"][..],
        ),
    ] {
        let ask = [BlendAsk {
            edges: edges_at(&part, &[FOOT]),
            ..fills()[0].0.clone()
        }];
        for &at in phases {
            let (doc, settings) = (scx_brep::Document::default(), Settings::new());
            let (stop, mut scratch) = (Stop::new(), Scratch::new());
            let trace = StopAt { stop: &stop, at };
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let made = blend_with(&part, &ask, &BlendOptions::default(), &mut cx);
            match made {
                Err(e) => assert_eq!(e.kind(), ErrorKind::Cancelled, "{at}: {e}"),
                Ok(_) => missed.push(at),
            }
        }
    }
    assert!(missed.is_empty(), "never begun: {missed:?}");
}

/// Lifting the hole and cutting it again are paid for with the rest: the work of the whole is enough, one unit less
/// or any part of it is said to be spent, and no hole is filled on the way. So for one hole, a stepped one,
/// for one lifted in two steps, and for grooves beside an open bore.
#[test]
fn a_spent_budget_is_said_and_fills_nothing() {
    let stepped = union(
        &rod(AT, UP, 0.8, [-1.0, 10.2], 0.0),
        &rod(AT, UP, 0.5, [9.0, 10.6], 0.0),
    );
    let one = cut(&bossed(0.0), &rod(AT, UP, 0.5, [-1.0, 10.5], 0.3));
    for (part, name) in [
        (one, "one"),
        (cut(&bossed(0.0), &stepped), "stepped"),
        (ball_ended().0, "ball"),
        (grooved(10.4, WIDE).0, "wide groove"),
        (grooved(10.4, NARROW).0, "narrow groove"),
    ] {
        let ask = [BlendAsk {
            edges: edges_at(&part, &[FOOT]),
            ..fills()[0].0.clone()
        }];
        let within = |settings: Settings, stop: &Stop| {
            let (doc, mut scratch) = (scx_brep::Document::default(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            blend_with(&part, &ask, &BlendOptions::default(), &mut cx).map(|b| b.done.report.work)
        };
        let granted = |limit: u64| within(Settings::new().with_budget(limit), &Stop::new());
        let free = Stop::new();
        let whole = within(Settings::new(), &free).unwrap();
        assert_eq!(granted(whole).unwrap(), whole, "{name}");
        let parts = (0..32).map(|i| whole * i / 32);
        for limit in parts.chain(whole - 16..whole) {
            let e = granted(limit).unwrap_err();
            assert_eq!(
                e.kind(),
                ErrorKind::Exhausted,
                "{name} {limit} of {whole}: {e}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let e = within(Settings::new(), &stop).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{name}: {e}");
    }
}

/// The hole's faces go by their old names: each is one face after the blend, and that one lies in the hole.
#[test]
fn the_hole_keeps_its_names() {
    let (ask, _) = fills()[0].clone();
    let part = cut(&bossed(0.0), &rod(AT, UP, 0.5, [-1.0, 10.5], 0.3));
    let made = blended(&part, &ask, FOOT, Proofs::Sample).done;
    let was = about(&part, AT, 0.5);
    assert_eq!(was.len(), 2);
    let now = about(&made.body, AT, 0.5);
    let mut to: Vec<FaceId> = Vec::new();
    for f in was {
        let kept = made.changes.faces.kept(f);
        assert_eq!(kept.len(), 1, "{f:?}");
        to.extend(kept);
    }
    to.sort_unstable();
    to.dedup();
    assert_eq!(to, now);
}

/// The volume a hole of radius 2 takes, `up` over the floor, from a round of 30 on a wall as high: the round
/// stands `30 - sqrt(900 - (30 - z)^2)` before the wall at `z` over the floor.
fn through_round(up: f64) -> f64 {
    let n = 64;
    let sum: f64 = (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * PI / f64::from(n);
            let off = 30.0 - up - 2.0 * fmath::cos(t);
            let half = 2.0 * fmath::sin(t);
            2.0 * half * half * (30.0 - (900.0 - off * off).sqrt())
        })
        .sum();
    sum * PI / f64::from(n)
}

/// A foot round exactly as high as the wall: a bore from the boss's top stays open through the fill, and a
/// blind one from the wall's back keeps its end.
#[test]
fn a_round_as_high_as_the_wall_leaves_the_bore_open() {
    let step = union(
        &block([0.0, 0.0, 0.0], [80.0, 60.0, 20.0]),
        &block([0.0, 30.0, 20.0], [80.0, 60.0, 50.0]),
    );
    let (at, out) = ([40.0, 30.0, 35.0], Vec3::new(0.0, -1.0, 0.0));
    let foot = p3(10.0, 30.0, 20.0);
    let solid = 80.0 * 60.0 * 20.0 + 80.0 * 30.0 * 30.0 + (1.0 - FRAC_PI_4) * 900.0 * 80.0;
    for seam in [0.0, 0.6131, FRAC_PI_2, 3.0] {
        let part = union(&step, &rod(at, out, 5.0, [-1.0, 1.0], seam));
        let bore = rod(at, out, 2.0, [0.5, 60.0], seam);
        let blind = rod(at, out, 2.0, [-40.0, 0.5], seam);
        for (tool, gone, name) in [
            (&bore, through_round(15.0) - 0.5 * 4.0 * PI, "bore"),
            (&blind, 30.5 * 4.0 * PI, "blind from the back"),
        ] {
            for proofs in BOTH {
                let what = format!("{name} seam {seam} {proofs:?}");
                let ask = round_ask(Vec::new(), 30.0);
                let made = blended(&cut(&part, tool), &ask, foot, proofs).done.body;
                full_clean(&made, &what);
                close(vol(&made), solid - gone, 1e-9, &what);
            }
        }
    }
}
