// Written for solidcorex. Apache-2.0.
//! Row `PF6656`: each corner of one round between two that bend the other way decides its own
//! passes. A square post, 6 mm, stands on a slab or out of a sphere of radius 10; its uprights
//! (convex) and the edges where it meets the floor (concave) are rounded in one blend, on the
//! analytic body and on its NURBS twin, under both proofs, with geometry promotion and without.
//!
//! **Truth.** On the slab, in closed form ([`on_slab`]): the post's section with its corners
//! rounded, and the junction round's section (`r^2 (1 - pi / 4)`) carried along the sides and
//! turned about the uprights' axes. On the sphere, the integral `sphere_box_every_edge.rs`
//! describes, with 24 and 40 points agreeing to 1e-11. Beside the volume, the ball itself:
//! at every point read on a corner's junction round the ball of the asked radius touches the
//! floor and the rounded post ([`rolls`]).
//!
//! Where the two junction edges at a corner have unequal radii no ball of one radius fits, so
//! the body has no true volume and none is asserted; the other corners are held to their ball.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, RollRefusedWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The sphere's radius.
const R: f64 = 10.0;
/// The post's side, and half of it.
const W: f64 = 6.0;
const H: f64 = W / 2.0;
/// The post's height over the slab.
const TALL: f64 = 8.0;
/// The post's top over the sphere's centre.
const TOP: f64 = 13.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// How a body is made and blended: its NURBS twin or itself, promotion, and the proofs.
#[derive(Debug, Clone, Copy)]
struct Way {
    net: bool,
    promotes: bool,
    proofs: Proofs,
}

/// Every way: the analytic body, the twin, and the twin without promotion, under both proofs.
fn ways() -> impl Iterator<Item = Way> {
    [(false, true), (true, true), (true, false)]
        .into_iter()
        .flat_map(|(net, promotes)| {
            [Proofs::Prove, Proofs::Sample].map(|proofs| Way {
                net,
                promotes,
                proofs,
            })
        })
}

fn with_cx<T>(way: Way, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(way.proofs)
            .with_geometry_promotion_disabled(!way.promotes),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// What is asked: the junction radii of the sides facing +x, +y, -x, -y, the upright radii of
/// the corners (+,+), (-,+), (-,-), (+,-), and the top edges' radius; nought is not asked.
#[derive(Debug, Clone, Copy)]
struct Asked {
    side: [f64; 4],
    up: [f64; 4],
    top: f64,
}

const ONE: [f64; 4] = [1.0; 4];

/// The corner a point stands at, by its quadrant.
fn quadrant(x: f64, y: f64) -> usize {
    match (x >= 0.0, y >= 0.0) {
        (true, true) => 0,
        (false, true) => 1,
        (false, false) => 2,
        (true, false) => 3,
    }
}

/// Where the bodies stand: moved by `by`, the post leaning `lean` radians about the x line
/// through the middle of its foot at z = 0, and `taller` than asked.
#[derive(Debug, Clone, Copy)]
struct Stand {
    by: Vec3,
    lean: f64,
    taller: f64,
}

const HOME: Stand = Stand {
    by: Vec3::new(0.0, 0.0, 0.0),
    lean: 0.0,
    taller: 0.0,
};

/// The post on the ball or on a slab (20 x 20 x 5, its top at z = 0).
fn joined(ball: bool, way: Way, at: Stand) -> Brep {
    let body = with_cx(way, |cx| {
        let origin = Point3::new(0.0, 0.0, 0.0) + at.by;
        let (base, lo, hi) = if ball {
            let lowest = (R * R - 2.0 * H * H).sqrt();
            let f = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
            let ball = sphere(&f, mm(R), cx).unwrap().body;
            (ball, lowest - 1.0, TOP)
        } else {
            let corner = origin + Vec3::new(-10.0, -10.0, -5.0);
            let f = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
            let slab = block(&f, [mm(20.0), mm(20.0), mm(5.0)], cx).unwrap().body;
            (slab, -1.0, TALL)
        };
        let (sn, cs) = fmath::sin_cos(at.lean);
        let (y, z) = (Vec3::new(0.0, cs, sn), Vec3::new(0.0, -sn, cs));
        let f = Frame::new(origin + Vec3::X * -H + y * -H + z * lo, z, Vec3::X).unwrap();
        let post = block(&f, [mm(W), mm(W), mm(hi - lo + at.taller)], cx)
            .unwrap()
            .body;
        boolean(&base, &post, BooleanOp::Union, cx).unwrap().body
    });
    if way.net {
        scx_bodyq::nurbs_twin(&body, &[]).unwrap().body
    } else {
        body
    }
}

/// The asks on `body`, one a radius.
fn asks(body: &Brep, ball: bool, a: &Asked, at: Stand) -> Vec<BlendAsk> {
    let top = if ball { TOP } else { TALL } + at.taller;
    let mut by: Vec<(f64, Vec<EdgeId>)> = Vec::new();
    for e in body.edges() {
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        let [p, q] = e.ends().map(|v| body.vertex(v).unwrap().point() - at.by);
        // the post's lean moves its top by `TALL` times it
        let to = 1e-6 + 2.0 * TALL * at.lean;
        let on_post = |p: Point3| p.x.abs() < H + to && p.y.abs() < H + to && p.z > -to;
        if faces.len() != 2 || faces[0] == faces[1] || !(on_post(p) && on_post(q)) {
            continue;
        }
        let (x, y) = (0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
        let r = if (p.z - q.z).abs() > 1.0 {
            a.up[quadrant(x, y)]
        } else if p.z > top - to && q.z > top - to {
            a.top
        } else if x.abs() > y.abs() {
            a.side[if x > 0.0 { 0 } else { 2 }]
        } else {
            a.side[if y > 0.0 { 1 } else { 3 }]
        };
        if r > 0.0 {
            match by.iter_mut().find(|(x, _)| x.to_bits() == r.to_bits()) {
                Some((_, es)) => es.push(e.id()),
                None => by.push((r, vec![e.id()])),
            }
        }
    }
    by.into_iter()
        .map(|(r, edges)| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect()
}

/// The blend of `a` one way.
fn blended(ball: bool, a: &Asked, way: Way) -> Result<Brep, InsertError> {
    blended_at(ball, a, way, HOME).1
}

/// The joined body and its blend.
fn blended_at(ball: bool, a: &Asked, way: Way, at: Stand) -> (Brep, Result<Brep, InsertError>) {
    let body = joined(ball, way, at);
    let asks = asks(&body, ball, a, at);
    let out = with_cx(way, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx).map(|o| o.done.body)
    });
    (body, out)
}

/// [`blended`], built and with nothing found wrong by the full check. Pairs of faces the check
/// leaves undecided (row `PF6275`: the intersector's refusals on net rounds) are allowed under
/// `Prove` only.
fn built(ball: bool, a: &Asked, way: Way) -> Brep {
    built_at(ball, a, way, HOME)
}

fn built_at(ball: bool, a: &Asked, way: Way, at: Stand) -> Brep {
    let what = format!("ball {ball} {a:?} {way:?} {at:?}");
    let out = blended_at(ball, a, way, at)
        .1
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    let found = with_cx(way, |cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(found.list.is_empty(), "{what}: {found:?}");
    assert!(
        found.undecided.is_empty() || matches!(way.proofs, Proofs::Prove),
        "{what}: {:?}",
        found.undecided
    );
    out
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

/// The slab with the post, in closed form: `up` the upright radii, the junction rounded `r`
/// along each side for which `sides` holds, and about each upright between two such sides. A
/// round's section is `r^2 (1 - pi / 4)`, its moment about the wall `r^3 (5 / 6 - pi / 4)`;
/// turned a quarter about an axis `q` inside the wall it holds `pi / 2` times `q` sections and
/// the moment. A round's end at a corner left sharp is the section through the corner.
fn on_slab(up: [f64; 4], r: f64, sides: [bool; 4]) -> f64 {
    let pi = std::f64::consts::PI;
    let (section, moment) = (r * r * (1.0 - pi / 4.0), r * r * r * (5.0 / 6.0 - pi / 4.0));
    let mut v = 2000.0 + W * W * TALL;
    for (j, q) in up.iter().enumerate() {
        // the corner between side `j` and the one after it ((+,+) between +x and +y)
        v -= (1.0 - pi / 4.0) * q * q * TALL;
        let beside = [sides[j], sides[(j + 1) % 4]];
        v -= section * q * f64::from(u8::from(beside[0]) + u8::from(beside[1]));
        if beside[0] && beside[1] {
            v += pi / 2.0 * (section * q + moment);
        }
    }
    v + section * W * sides.iter().map(|&s| f64::from(u8::from(s))).sum::<f64>()
}

/// Distance to the post with its uprights rounded `up`.
fn off_post(p: Point3, up: [f64; 4]) -> f64 {
    let q = up[quadrant(p.x, p.y)];
    let (x, y) = (p.x.abs() - H + q, p.y.abs() - H + q);
    fmath::hypot(x.max(0.0), y.max(0.0)) + x.max(y).min(0.0) - q
}

/// The junction's rounds at the corners `corners` roll the ball of radius `r`: at every point
/// read there, the ball touching the face at the point touches the floor and the rounded post.
fn rolls(out: &Brep, ball: bool, a: &Asked, corners: &[usize], r: f64, what: &str) {
    rolls_at(out, ball, a, corners, r, HOME, what);
}

/// [`rolls`] of a body standing `at`, read moved back (the lean, 5e-7 rad, moves the ball less
/// than the bound within a radius of the floor).
fn rolls_at(out: &Brep, ball: bool, a: &Asked, corners: &[usize], r: f64, at: Stand, what: &str) {
    let off_floor = |p: Point3| {
        if ball { p.to_vec().length() - R } else { p.z }
    };
    let mut read = [0; 4];
    for f in out.faces() {
        let s = f.surface();
        let pts: Vec<Point3> = f
            .uses()
            .flat_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => (0..=8)
                    .map(|i| curve.point(interval.evaluate(f64::from(i) / 8.0)) - at.by)
                    .collect::<Vec<_>>(),
                EdgeShape::Collapsed => Vec::new(),
            })
            .collect();
        let near = |g: &dyn Fn(Point3) -> f64| pts.iter().all(|&p| g(p).abs() < 1e-4);
        // the floor, the post's own faces and what lies away from the junction
        if near(&off_floor)
            || near(&|p| off_post(p, a.up))
            || pts.iter().any(|&p| !(-1e-3..2.5).contains(&off_floor(p)))
            || pts.iter().any(|p| fmath::hypot(p.x, p.y) > 8.0)
        {
            continue;
        }
        let uvs: Vec<Point2> = pts
            .iter()
            .map(|&p| {
                s.invert(
                    p + at.by,
                    None,
                    None,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .into_foot()
                .at
            })
            .collect();
        let n = uvs.len();
        let inner = (0..n).flat_map(|i| {
            let (p, q) = (uvs[i], uvs[(i + n / 2) % n]);
            [0.25, 0.5, 0.75].map(|t| Point2::new(p.x + t * (q.x - p.x), p.y + t * (q.y - p.y)))
        });
        for uv in uvs.iter().copied().chain(inner) {
            let p = s.point(uv) - at.by;
            let j = quadrant(p.x, p.y);
            let q = a.up[j];
            // a middle taken across a periodic face's seam lands elsewhere on it
            let far = pts.iter().all(|&o| (o - p).length() > 1.5 * r);
            // about the corner, past both sides' ends
            if far || !corners.contains(&j) || p.x.abs() < H - q + 1e-3 || p.y.abs() < H - q + 1e-3
            {
                continue;
            }
            let m = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
            let miss = [m, -m]
                .map(|m| {
                    let c = p + m * r;
                    (off_floor(c) - r).abs().max((off_post(c, a.up) - r).abs())
                })
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            assert!(
                miss < 1e-6,
                "{what}: corner {j}, {p:?}: the ball is {miss:e} off"
            );
            read[j] += 1;
        }
    }
    for &j in corners {
        assert!(read[j] >= 20, "{what}: corner {j}: {} read", read[j]);
    }
}

/// A build is the truth to 1e-9 of it analytic, 1e-8 on the net, whose rounds are traced.
fn near(v: f64, truth: f64, way: Way, what: &str) {
    let within = if way.net { 1e-8 } else { 1e-9 } * truth;
    assert!((v - truth).abs() <= within, "{what}: {v} vs {truth}");
}

/// `a` on the slab, every way, to the closed form and the ball.
fn slab(a: &Asked, sides: [bool; 4], corners: &[usize]) {
    let truth = on_slab(a.up, 1.0, sides);
    for way in ways() {
        let what = format!("{a:?} {way:?}");
        let out = built(false, a, way);
        near(vol(&out), truth, way, &what);
        rolls(&out, false, a, corners, 1.0, &what);
    }
}

/// The closed form is the analytic body's and the pin's shared answer.
#[test]
fn the_slab_s_closed_form() {
    let two = [true, true, false, false];
    for (got, want) in [
        (on_slab(ONE, 1.0, [true; 4]), 2_286.215_939_276),
        (on_slab([2.9; 4], 1.0, [true; 4]), 2_234.629_531_767),
        (on_slab([1.0, 0.0, 0.0, 0.0], 1.0, two), 2_288.841_595_839),
        (on_slab([5.9, 0.0, 0.0, 0.0], 1.0, two), 2_230.344_762_381),
    ] {
        assert!((got - want).abs() < 1e-8, "{got} vs {want}");
    }
}

/// Every upright and the whole junction rounded 1, and the uprights 2.9, which leaves 0.2 of
/// each side. The twin was 2286.256690 and 2237.508907, clean.
#[test]
fn a_post_on_a_flat_floor_rolls_in_either_form() {
    for q in [1.0, 2.9] {
        let a = Asked {
            side: ONE,
            up: [q; 4],
            top: 0.0,
        };
        slab(&a, [true; 4], &[0, 1, 2, 3]);
    }
}

/// One corner alone, its upright 1 and 5.9 (0.1 of each side left). The twin was 2288.851783
/// and 2232.646934.
#[test]
fn one_corner_on_a_flat_floor_rolls_in_either_form() {
    for q in [1.0, 5.9] {
        let a = Asked {
            side: [1.0, 1.0, 0.0, 0.0],
            up: [q, 0.0, 0.0, 0.0],
            top: 0.0,
        };
        slab(&a, [true, true, false, false], &[0]);
    }
}

/// Row `PF6099`: the post's twin on the sphere, uprights 1, under `Prove`: at home, 1 mm taller,
/// and moved 7 mm down whole. The post of its own height was refused (`Stalled`), its march along
/// one of the junction's sides run in planes that fold at the edge's tightest bend, unseen
/// (row `PF8471`).
#[test]
fn the_same_corner_under_a_taller_post_builds_under_prove() {
    let a = Asked {
        side: ONE,
        up: ONE,
        top: 0.0,
    };
    // the post's section over the junction, its corners rounded 1
    let more = W * W - (4.0 - std::f64::consts::PI);
    let way = Way {
        net: true,
        promotes: false,
        proofs: Proofs::Prove,
    };
    for (z, taller) in [(0.0, 1.0), (-7.0, 1.0), (-7.0, 0.0)] {
        let at = Stand {
            by: Vec3::new(0.0, 0.0, z),
            taller,
            ..HOME
        };
        let what = format!("{way:?} {at:?}");
        let out = built_at(true, &a, way, at);
        near(vol(&out), TRUTH_1 + more * taller, way, &what);
        rolls_at(&out, true, &a, &[0, 1, 2, 3], 1.0, at, &what);
    }
}

/// The post on the sphere, uprights 1 and 2.9. The twin under `Prove` was refused at the
/// uprights 1 (row `PF6099`).
#[test]
fn a_post_on_a_sphere_rolls_in_either_form() {
    for (q, truth) in [(1.0, TRUTH_1), (2.9, TRUTH_29)] {
        let a = Asked {
            side: ONE,
            up: [q; 4],
            top: 0.0,
        };
        for way in ways() {
            let what = format!("{a:?} {way:?}");
            let out = built(true, &a, way);
            near(vol(&out), truth, way, &what);
            rolls(&out, true, &a, &[0, 1, 2, 3], 1.0, &what);
        }
    }
}

const TRUTH_1: f64 = 4_306.534_891_833_401;
const TRUTH_29: f64 = 4_283.586_109_698_775;

/// The junction 0.8 along one side and 1 along the others: the two corners between 1 and 1 roll
/// their ball whatever the two beside them do. On the sphere the analytic body was refused at
/// an equal corner, and the twin's equal corners were no balls.
#[test]
fn equal_corners_beside_unequal_ones_roll_their_ball() {
    let a = Asked {
        side: [1.0, 0.8, 1.0, 1.0],
        up: ONE,
        top: 0.0,
    };
    for ball in [false, true] {
        for way in ways() {
            let what = format!("ball {ball} {way:?}");
            let out = built(ball, &a, way);
            rolls(&out, ball, &a, &[2, 3], 1.0, &what);
        }
    }
}

/// The uprights leave the sides nothing (3 and 3 on a side of 6): refused by name wherever the
/// one pass's patch would be no ball, never built by it.
#[test]
fn a_corner_with_no_room_is_refused_by_name() {
    let a = Asked {
        side: ONE,
        up: [3.0; 4],
        top: 0.0,
    };
    for ball in [false, true] {
        for way in ways() {
            let what = format!("ball {ball} {way:?}");
            match blended(ball, &a, way) {
                Err(InsertError::RollRefused {
                    why: RollRefusedWhy::NoRoom,
                    ..
                }) => {}
                other => panic!("{what}: {:?}", other.map(|b| vol(&b))),
            }
        }
    }
}

/// The top edges join the uprights' rounds into one, which ends on two unequal corners: it
/// can go neither before them nor after the equal ones, so the blend is refused by name. On
/// the slab's stored planes the one pass is each equal corner's own ball, and builds.
#[test]
fn rounds_that_close_on_an_unequal_corner_are_refused_by_name() {
    let a = Asked {
        side: [1.0, 0.8, 1.0, 1.0],
        up: ONE,
        top: 1.0,
    };
    for ball in [false, true] {
        for way in ways() {
            let what = format!("ball {ball} {way:?}");
            let got = blended(ball, &a, way);
            if !ball && !way.net {
                let out = got.unwrap_or_else(|e| panic!("{what}: {e}"));
                rolls(&out, ball, &a, &[2, 3], 1.0, &what);
                continue;
            }
            match got {
                Err(InsertError::RollRefused {
                    why: RollRefusedWhy::Shared,
                    ..
                }) => {}
                other => panic!("{what}: {:?}", other.map(|b| vol(&b))),
            }
        }
    }
}

/// Uprights that leave each side 3e-5 or 1.6e-4, either side of ten tolerances (5e-5, and the
/// two ends' accuracy, 2e-5): refused for want of room, or the rolled solid; on the stored
/// planes as on the twin.
#[test]
fn straight_sides_either_side_of_ten_tolerances_are_refused_or_right() {
    for (left, builds) in [(0.3e-4, false), (1.6e-4, true)] {
        let a = Asked {
            side: ONE,
            up: [H - 0.5 * left; 4],
            top: 0.0,
        };
        for way in ways() {
            let what = format!("left {left} {way:?}");
            match (blended(false, &a, way), builds) {
                (
                    Err(InsertError::RollRefused {
                        why: RollRefusedWhy::NoRoom,
                        ..
                    }),
                    false,
                ) => {}
                (Ok(out), true) => {
                    near(vol(&out), on_slab(a.up, 1.0, [true; 4]), way, &what);
                }
                (got, _) => panic!("{what}: {:?}", got.map(|b| vol(&b))),
            }
        }
    }
}

/// The faces of `out` that are ring tori of tube `r` about an upright's round of radius `up`.
fn rings(out: &Brep, up: f64, r: f64) -> usize {
    out.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Torus(t)
                if (t.minor().mm() - r).abs() < 1e-9 && (t.major().mm() - up - r).abs() < 1e-9)
        })
        .count()
}

/// The one pass is taken only where its ring torus is sure to be built. Its builder wants the
/// upright square to the floor within the tolerance over the body's coordinates: about 6e-7 rad
/// at the origin, 5e-9 at x = 1000. A post square to the floor, and one leaning 5e-7 rad, at
/// both places: each corner's ball, and the closed form (the lean turned the other way is the
/// mirror image, so the volume has no first order in it, and the second is 1e-10). The square one's
/// corners are the tori.
#[test]
fn a_post_square_or_a_hair_off_rolls_wherever_it_stands() {
    let a = Asked {
        side: ONE,
        up: ONE,
        top: 0.0,
    };
    for x in [0.0, 1000.0] {
        for lean in [0.0, 5e-7] {
            let at = Stand {
                by: Vec3::new(x, 0.0, 0.0),
                lean,
                ..HOME
            };
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let way = Way {
                    net: false,
                    promotes: true,
                    proofs,
                };
                let what = format!("{at:?} {way:?}");
                let out = built_at(false, &a, way, at);
                near(vol(&out), on_slab(ONE, 1.0, [true; 4]), way, &what);
                rolls_at(&out, false, &a, &[0, 1, 2, 3], 1.0, at, &what);
                if lean == 0.0 {
                    assert_eq!(rings(&out, 1.0, 1.0), 4, "{what}");
                }
            }
        }
    }
}

/// Below 1 mm two radii are one within 1e-12 mm, by every route alike: a side of the junction
/// 5e-13 over the others' 0.1 rolls every corner's ball; 2e-12 over, the two corners at that side
/// have two radii and keep their patch, and the other two roll theirs.
#[test]
fn radii_below_1_mm_are_one_or_two_by_every_route_alike() {
    let r = 0.1;
    // uprights 1 are past the fold (two passes), 0.1 below it (one)
    for (over, up, corners) in [
        (5e-13, 1.0, &[0, 1, 2, 3][..]),
        (5e-13, r, &[0, 1, 2, 3]),
        (2e-12, 1.0, &[2, 3]),
        (2e-12, r, &[2, 3]),
    ] {
        let a = Asked {
            side: [r, r + over, r, r],
            up: [up; 4],
            top: 0.0,
        };
        for way in ways() {
            let what = format!("over {over:e} uprights {up} {way:?}");
            let out = built(false, &a, way);
            rolls(&out, false, &a, corners, r, &what);
            if corners.len() == 4 {
                near(vol(&out), on_slab(a.up, r, [true; 4]), way, &what);
            }
            if !way.net {
                assert_eq!(rings(&out, up, r), corners.len(), "{what}");
            }
        }
    }
}

/// Row `PF7008`: an oblong post, 10 by 12 by 20 on a slab, its foot and four uprights rounded
/// in one blend, on the body and on its twin. The one pass's twin was 0.134 over at 1.5 and
/// 1.046 over at 3, clean. Truth: each upright round takes `(1 - pi/4) r^2` off the outline;
/// the foot's cove is the same section along the straight stretches and turned about the
/// uprights' axes at the corners, `2 pi (2 r (1 - pi/4) r^2 - r^3 / 6)` over the four.
#[test]
fn an_oblong_post_s_whole_blend_is_the_rolling_ball_s() {
    for way in ways() {
        let mut body = with_cx(way, |cx| {
            let at = |x: f64, y: f64, z: f64| {
                Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
            };
            let post = block(&at(0.0, 0.0, -2.0), [10.0, 12.0, 22.0].map(mm), cx).unwrap();
            let slab = block(&at(-15.0, -15.0, -5.0), [40.0, 42.0, 5.0].map(mm), cx).unwrap();
            boolean(&slab.body, &post.body, BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        if way.net {
            body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        }
        for r in [1.5_f64, 3.0] {
            let what = format!("radius {r} {way:?}");
            let on_post = |p: &Point3| {
                (p.x.abs() < 1e-9 || (p.x - 10.0).abs() < 1e-9)
                    && (p.y.abs() < 1e-9 || (p.y - 12.0).abs() < 1e-9)
            };
            // the foot and the uprights: every edge of the post but the top's
            let edges: Vec<EdgeId> = body
                .edges()
                .filter(|e| {
                    let p = e.ends().map(|v| body.vertex(v).unwrap().point());
                    p.iter().all(on_post) && !p.iter().all(|p| (p.z - 20.0).abs() < 1e-9)
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(edges.len(), 8, "{what}");
            let asks = [BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let (out, found) = with_cx(way, |cx| {
                let out = blend_with(&body, &asks, &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .done
                    .body;
                let found = scx_check::check(&out, cx, Scope::Full).unwrap();
                (out, found)
            });
            assert!(found.list.is_empty(), "{what}: {found:?}");
            let corner = (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
            let straight = 2.0 * (10.0 + 12.0) - 8.0 * r;
            let turned = std::f64::consts::TAU * (2.0 * r * corner - r * r * r / 6.0);
            let truth = 40.0 * 42.0 * 5.0
                + (10.0 * 12.0 - 4.0 * corner) * 20.0
                + corner * straight
                + turned;
            near(vol(&out), truth, way, &what);
        }
    }
}
