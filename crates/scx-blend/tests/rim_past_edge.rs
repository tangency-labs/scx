// Written for solidcorex. Apache-2.0.
//! Issue 2977. A hole through the upper edge of a bevel, its rim blended on the bevel alone, wider
//! than the hole reaches onto the flat top: what comes off is the blend of the whole rim on the
//! bevel carried on, where the part has material. So on the flat top's part, and on a post.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, blend_step};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, Origin};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, asin, atan2, cos, sin};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::sc::b3::{
    block, chamfer, close, cut, edges_at, extrude_on, fillet, frame, full_clean, mm, op, p3,
    polygon, shells, union, vol, with_cx,
};

const R: f64 = 2.5;

/// The height of the block's top at `x`: a bevel at 45 degrees up to `x = 8`, then flat.
fn top(x: f64) -> f64 {
    (10.0 + x).min(18.0)
}

/// The block 50 x 36 x 18 with its edge at `x = 0`, `z = 18` bevelled by 8.
fn bevelled() -> Brep {
    let at = |x, z| Point2::new(x, z);
    let outline = [
        at(0.0, 0.0),
        at(50.0, 0.0),
        at(50.0, 18.0),
        at(8.0, 18.0),
        at(0.0, 10.0),
    ];
    let next = outline.iter().cycle().skip(1);
    let segs = outline.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let on = frame(
        p3(0.0, 36.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    extrude_on(&on, segs.collect(), vec![], 0.0, 36.0)
}

/// An upright cylinder of radius [`R`] about `(x, 18)`, its seam at `turn` degrees.
fn rod(x: f64, turn: f64, [z0, z1]: [f64; 2]) -> Brep {
    let a = turn.to_radians();
    let on = frame(
        p3(x, 18.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(a), sin(a), 0.0),
    );
    with_cx(|cx| scx_make::cylinder(&on, mm(R), mm(z1 - z0), cx))
        .unwrap()
        .body
}

fn drilled(x: f64, turn: f64) -> Brep {
    cut(&bevelled(), &rod(x, turn, [-1.0, 20.0]))
}

/// The post alone, under the bevel and the flat top.
fn post(x: f64, turn: f64) -> Brep {
    let whole = rod(x, turn, [0.0, 20.0]);
    cut(
        &whole,
        &cut(&block([-1.0; 3], [51.0, 37.0, 21.0]), &bevelled()),
    )
}

#[derive(Debug, Clone, Copy)]
enum Kind {
    Round,
    Chamfer,
}

/// What a blend of `size` takes off at the rim about `(x, 18)`, of a hole (`side` 1) or a post (-1),
/// where the bevel (`slope` 1) or the flat top (0) carried on is blended all round: the height
/// between the blend and the top over each place, summed over the blend's own two directions.
///
/// A round's section is the arc between the feet of the ball that touches both faces. A chamfer's is
/// the line between the feet `size` back from the edge, along the plane and on the unrolled wall.
fn taken(kind: Kind, size: f64, x: f64, side: f64, slope: f64) -> f64 {
    let n = {
        let l = (1.0 + slope * slope).sqrt();
        Vec3::new(-slope / l, 0.0, 1.0 / l)
    };
    let lift = if slope == 0.0 { 18.0 } else { 10.0 };
    // on the plane over (x, y)
    let on = |x: f64, y: f64| p3(x, y, lift + slope * x);
    let at = |phi: f64, s: f64| -> Point3 {
        let out = Vec3::new(cos(phi), sin(phi), 0.0);
        match kind {
            Kind::Round => {
                let far = R + side * size;
                let c = on(x + far * out.x, 18.0 + far * out.y);
                let c = p3(c.x, c.y, c.z - size / n.z);
                let wall = out * -side;
                let whole = acos(n.dot(wall));
                c + (n * sin((1.0 - s) * whole) + wall * sin(s * whole)) * (size / sin(whole))
            }
            Kind::Chamfer => {
                let p = on(x + R * out.x, 18.0 + R * out.y);
                let run = Vec3::new(-out.y, out.x, -slope * out.y);
                let back = run.cross(n).normalized().unwrap().as_vec();
                let back = back * (side * back.dot(out)).signum();
                let l = run.length();
                // square to the edge on the unrolled wall, downwards
                let turned = phi + size * (run.z / l) / R;
                let b = p3(x + R * cos(turned), 18.0 + R * sin(turned), p.z - size / l);
                let a = p + back * size;
                a + (b - a) * s
            }
        }
    };
    let (rounds, across) = (2400, 240);
    let h = 1e-5;
    let mut sum = 0.0;
    for i in 0..rounds {
        let phi = (f64::from(i) + 0.5) / f64::from(rounds) * TAU;
        for k in 0..across {
            let s = (f64::from(k) + 0.5) / f64::from(across);
            let q = at(phi, s);
            let u = (at(phi + h, s) - at(phi - h, s)) / (2.0 * h);
            let v = (at(phi, s + h) - at(phi, s - h)) / (2.0 * h);
            sum += (top(q.x) - q.z).max(0.0) * (u.x * v.y - u.y * v.x).abs();
        }
    }
    sum * TAU / f64::from(rounds * across)
}

/// The point of the rim about `(x, 18)` farthest down the bevel, or farthest onto the flat top.
fn low(x: f64) -> Point3 {
    p3(x - R, 18.0, top(x - R))
}

fn high(x: f64) -> Point3 {
    p3(x + R, 18.0, 18.0)
}

/// `b` blended at `pick` is a clean solid less what the sum takes off.
fn right(b: &Brep, pick: Point3, kind: Kind, size: f64, want: f64, what: &str) {
    // the picked face's edge, the wall's seam or none in it
    let picks = [pick];
    let made = match kind {
        Kind::Round => fillet(b, &picks, size),
        Kind::Chamfer => chamfer(b, &picks, size),
    };
    let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
    full_clean(&made, what);
    assert_eq!(shells(&made), 1, "{what}");
    let off = vol(b) - vol(&made);
    // a chamfer's feet are paired a little otherwise than square to the edge where its wall bends: a
    // thousandth of what comes off, and more the wider it is
    let within = match kind {
        Kind::Round => 1e-4,
        Kind::Chamfer => 1e-3 * size * size,
    };
    assert!(
        (off - want).abs() <= within * want,
        "{what}: {off} off, want {want}"
    );
}

#[test]
fn a_rim_on_a_bevel_is_blended_wider_than_the_hole_reaches_past_it() {
    let b = drilled(6.0, 30.0);
    for (kind, sizes) in [
        (Kind::Chamfer, [0.3, 0.4, 0.6, 0.8, 1.2]),
        (Kind::Round, [0.3, 0.6, 0.8, 1.2, 1.8]),
    ] {
        for size in sizes {
            let want = taken(kind, size, 6.0, 1.0, 1.0);
            right(&b, low(6.0), kind, size, want, &format!("{kind:?} {size}"));
        }
    }
}

#[test]
fn a_rim_on_a_bevel_is_blended_wherever_the_hole_stands() {
    for x in [5.51, 5.8, 6.5, 7.0, 8.0, 9.0] {
        let b = drilled(x, 30.0);
        for kind in [Kind::Chamfer, Kind::Round] {
            let want = taken(kind, 0.8, x, 1.0, 1.0);
            right(&b, low(x), kind, 0.8, want, &format!("at {x}, {kind:?}"));
        }
    }
}

/// The seam on the flat top, near the bevel's edge and in the picked part, which is then two edges.
#[test]
fn a_rim_on_a_bevel_is_blended_wherever_the_walls_seam_lies() {
    // the rim leaves the bevel at x = 8, 2 past the axis
    let end = acos(2.0 / R).to_degrees();
    for turn in [0.0, end - 1.0, end, end + 1.0, 90.0, 180.0, 215.0] {
        let b = drilled(6.0, turn);
        let mut picks = Vec::new();
        for k in 0..72 {
            let a = f64::from(k) * 5.0 + 2.5;
            let x = 6.0 + R * cos(a.to_radians());
            if x < 7.99 {
                let q = p3(x, 18.0 + R * sin(a.to_radians()), top(x));
                for e in edges_at(&b, &[q]) {
                    if !picks.contains(&e) {
                        picks.push(e);
                    }
                }
            }
        }
        for kind in [Kind::Chamfer, Kind::Round] {
            let what = format!("seam {turn}, {kind:?}");
            let ask = match kind {
                Kind::Round => crate::sc::b3::round_ask(picks.clone(), 0.8),
                Kind::Chamfer => crate::sc::b3::chamfer_ask(picks.clone(), 0.8),
            };
            let made = crate::sc::b3::blend(&b, &[ask]).unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            let want = taken(kind, 0.8, 6.0, 1.0, 1.0);
            let off = vol(&b) - vol(&made);
            assert!((off - want).abs() <= 1e-3 * want, "{what}: {off}, {want}");
        }
    }
}

/// The other part of the same rim, on the flat top: a cone's or a torus's piece.
#[test]
fn a_rim_on_the_flat_top_is_blended_past_the_bevels_edge() {
    let b = drilled(6.0, 200.0);
    for kind in [Kind::Chamfer, Kind::Round] {
        for size in [0.3, 0.8, 1.5] {
            let want = taken(kind, size, 6.0, 1.0, 0.0);
            let what = format!("{kind:?} {size}");
            right(&b, high(6.0), kind, size, want, &what);
        }
    }
}

#[test]
fn a_posts_rim_on_a_bevel_is_blended_past_its_edge() {
    let b = post(6.0, 30.0);
    let whole: f64 = {
        let n = 100_000;
        let sum: f64 = (0..n)
            .map(|i| {
                let t = (f64::from(i) + 0.5) / f64::from(n) * PI - PI / 2.0;
                top(6.0 + R * sin(t)) * 2.0 * (R * cos(t)) * (R * cos(t))
            })
            .sum();
        sum * PI / f64::from(n)
    };
    close(vol(&b), whole, 1e-8, "the post");
    for kind in [Kind::Chamfer, Kind::Round] {
        for size in [0.3, 0.8] {
            let want = taken(kind, size, 6.0, -1.0, 1.0);
            right(&b, low(6.0), kind, size, want, &format!("{kind:?} {size}"));
        }
    }
}

/// The whole rim, on the bevel and on the top, builds as before.
#[test]
fn the_whole_rim_is_blended_on_both_faces() {
    let b = drilled(6.0, 30.0);
    for size in [0.3, 0.8] {
        let made = chamfer(&b, &[low(6.0), high(6.0)], size).unwrap();
        full_clean(&made, "both parts");
        let bevel = taken(Kind::Chamfer, size, 6.0, 1.0, 1.0);
        let flat = taken(Kind::Chamfer, size, 6.0, 1.0, 0.0);
        let off = vol(&b) - vol(&made);
        assert!(off > bevel && off < bevel + flat, "{size}: {off}");
    }
}

/// Where the blend carried on would run into something else, the refusal stays: a wall standing at the
/// bevel's edge, and a second hole beside the first.
#[test]
fn a_rim_beside_a_wall_or_a_pocket_is_refused_or_clean() {
    let walled = {
        let whole = union(&bevelled(), &block([8.0, 0.0, 17.0], [50.0, 36.0, 24.0]));
        cut(&whole, &rod(6.0, 30.0, [-1.0, 25.0]))
    };
    let pocket = cut(
        &drilled(6.0, 30.0),
        &block([2.0, 21.0, 5.0], [7.0, 24.0, 20.0]),
    );
    for (what, b) in [("a wall", walled), ("a pocket", pocket)] {
        for kind in [Kind::Chamfer, Kind::Round] {
            let made = match kind {
                Kind::Round => fillet(&b, &[low(6.0)], 0.8),
                Kind::Chamfer => chamfer(&b, &[low(6.0)], 0.8),
            };
            match made {
                Ok(made) => {
                    full_clean(&made, what);
                    let most = taken(kind, 0.8, 6.0, 1.0, 1.0);
                    let off = vol(&b) - vol(&made);
                    assert!(off > 0.0 && off < 1.01 * most, "{what}, {kind:?}: {off}");
                }
                Err(e) => assert!(
                    matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                    "{what}, {kind:?}: {e}"
                ),
            }
        }
    }
}

/// A hole with a floor. The blend needs as much of the wall as it reaches down it, 0.8 for a chamfer and
/// 1.93 for a round of 0.8 at the rim's lowest point, `z = 13.5`. Where the floor is higher it is refused by
/// name: the ring goes on under the floor there, and once left a groove round it.
#[test]
fn a_rim_on_a_bevel_over_a_near_floor_is_refused_by_name() {
    for floor in [13.1, 12.0, 10.0] {
        let b = cut(&bevelled(), &rod(6.0, 30.0, [floor, 20.0]));
        full_clean(&b, "the part");
        for (kind, size, deep) in [
            (Kind::Chamfer, 0.8, 0.8),
            (Kind::Chamfer, 1.2, 1.2),
            (Kind::Round, 0.8, 1.93),
            (Kind::Round, 1.2, 2.9),
        ] {
            let what = format!("floor {floor}, {kind:?} {size}");
            if floor + deep < 13.5 {
                let want = taken(kind, size, 6.0, 1.0, 1.0);
                right(&b, low(6.0), kind, size, want, &what);
                continue;
            }
            let made = match kind {
                Kind::Round => fillet(&b, &[low(6.0)], size),
                Kind::Chamfer => chamfer(&b, &[low(6.0)], size),
            };
            let e = made.err().unwrap_or_else(|| panic!("{what}: built"));
            assert!(
                matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                "{what}: {e}"
            );
        }
    }
}

/// A post on a plate, whose top is so near the rim's lowest point that the blend reaches it, or not.
#[test]
fn a_posts_rim_over_a_near_plate_is_right_or_refused() {
    for foot in [13.1, 12.0, 10.0] {
        let b = union(
            &block([0.0, 0.0, 0.0], [50.0, 36.0, foot]),
            &post(6.0, 30.0),
        );
        full_clean(&b, "the part");
        for (kind, size) in [
            (Kind::Chamfer, 0.8),
            (Kind::Chamfer, 1.2),
            (Kind::Round, 0.8),
            (Kind::Round, 1.2),
        ] {
            let what = format!("plate {foot}, {kind:?} {size}");
            let made = match kind {
                Kind::Round => fillet(&b, &[low(6.0)], size),
                Kind::Chamfer => chamfer(&b, &[low(6.0)], size),
            };
            match made {
                Ok(_) => {
                    let want = taken(kind, size, 6.0, -1.0, 1.0);
                    right(&b, low(6.0), kind, size, want, &what);
                }
                Err(e) => {
                    assert!(foot > 13.0, "{what}: {e}");
                    assert!(
                        matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                        "{what}: {e}"
                    );
                }
            }
        }
    }
}

/// A hole of radius 3.5 square to the bevel, 2.83 along it from its upper edge, in the block turned 24 ways:
/// the product of the plane's normal and the hole's axis rounds to either side of one. By hand, over each
/// place of the rim's own ring on the bevel: the blend's depth there, less what lies above the flat top.
#[test]
fn a_hole_square_to_the_bevel_is_blended_however_the_part_is_turned() {
    const HOLE: f64 = 3.5;
    let size = 0.8;
    let off = |kind: Kind| -> f64 {
        let (rounds, across) = (1440, 400);
        let mut sum = 0.0;
        for i in 0..across {
            // closer steps at the wall, where a round falls off steeply
            let u = (f64::from(i) + 0.5) / f64::from(across);
            let from = size * u * u;
            let deep = match kind {
                Kind::Chamfer => size - from,
                Kind::Round => size - (size * size - (size - from) * (size - from)).sqrt(),
            };
            for k in 0..rounds {
                let up = (HOLE + from) * cos((f64::from(k) + 0.5) / f64::from(rounds) * TAU);
                let above = (up - 8.0_f64.sqrt()).max(0.0);
                sum += (deep - above).max(0.0) * (HOLE + from) * 2.0 * size * u;
            }
        }
        sum * TAU / f64::from(rounds * across)
    };
    let want = [
        (Kind::Chamfer, off(Kind::Chamfer)),
        (Kind::Round, off(Kind::Round)),
    ];
    let q = 0.5_f64.sqrt();
    for turn in 0..24 {
        let (a, b) = (0.37 + 0.71 * f64::from(turn), 0.23 * f64::from(turn));
        let (z, x) = (
            Vec3::new(cos(a) * sin(b), sin(a) * sin(b), cos(b)),
            Vec3::new(cos(a) * cos(b), sin(a) * cos(b), -sin(b)),
        );
        let y = z.cross(x);
        let on = |p: [f64; 3]| p3(0.0, 0.0, 0.0) + x * p[0] + y * p[1] + z * p[2];
        let at = |x, z| Point2::new(x, z);
        let outline = [
            at(0.0, 0.0),
            at(50.0, 0.0),
            at(50.0, 18.0),
            at(8.0, 18.0),
            at(0.0, 10.0),
        ];
        let next = outline.iter().cycle().skip(1);
        let segs = outline.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
        let side = frame(on([0.0, 36.0, 0.0]), y * -1.0, x);
        let block = extrude_on(&side, segs.collect(), vec![], 0.0, 36.0);
        // the hole's axis and its seam's side, on the flat top
        let (out, up) = ((z - x) * q, (z + x) * q);
        let tool = frame(on([6.0, 18.0, 16.0]) - out * 30.0, out, up);
        let tool = with_cx(|cx| scx_make::cylinder(&tool, mm(HOLE), mm(40.0), cx));
        let part = cut(&block, &tool.unwrap().body);
        let c = HOLE * q * cos(0.4);
        let pick = on([6.0 - c, 18.0 + HOLE * sin(0.4), 16.0 - c]);
        for (kind, want) in want {
            let what = format!("turn {turn}, {kind:?}");
            right(&part, pick, kind, size, want, &what);
        }
    }
}

/// `ask` on `b` with `limit` for its budget: the blend or its refusal, and what was charged.
fn granted(b: &Brep, ask: BlendAsk, limit: u64) -> (Result<Blended, InsertError>, u64) {
    let doc = Document::default();
    let settings = Settings::new().with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_step(b, &[ask], &BlendOptions::default(), &mut cx);
    (done, scratch.charged())
}

/// How far `p` stands from the true chamfer of 0.4 of the bevelled rim, in the rim's section through it: from
/// the foot on the bevel and from the foot on the wall. The rim is
/// `(6 + R cos a, 18 + R sin a, 16 + R cos a)`; each foot stands 0.4 from it, along the bevel's straight
/// section and along the wall's.
fn off_true(p: Point3) -> [f64; 2] {
    let rim = |a: f64| p3(6.0 + R * cos(a), 18.0 + R * sin(a), 16.0 + R * cos(a));
    let along = |a: f64| Vec3::new(-sin(a), cos(a), -sin(a)).normalized().unwrap();
    let ahead = |a: f64| (p - rim(a)).dot(along(a).as_vec());
    let mut a = atan2(p.y - 18.0, p.x - 6.0);
    for _ in 0..20 {
        a -= ahead(a) * 2e-6 / (ahead(a + 1e-6) - ahead(a - 1e-6));
    }
    assert!(ahead(a).abs() < 1e-12, "{p:?}: {a}");
    let (e, t) = (rim(a), along(a).as_vec());
    let up = Vec3::new(-1.0, 0.0, 1.0).normalized().unwrap().as_vec();
    let out = t.cross(up);
    let out = if out.dot(Vec3::new(cos(a), sin(a), cos(a))) < 0.0 {
        out * -1.0
    } else {
        out
    };
    let on_bevel = e + out * 0.4;
    // the wall's section `h` under the rim is turned by `asin(h sin a / R)`
    let turn = |h: f64| h * sin(a) / R;
    let rate = |h: f64| (1.0 + sin(a) * sin(a) / (1.0 - turn(h) * turn(h))).sqrt();
    let length = |h: f64| {
        let step = h / 64.0;
        let simpson = |i: i32| {
            let x = f64::from(i) * step;
            rate(x) + 4.0 * rate(x + 0.5 * step) + rate(x + step)
        };
        (0..64).map(simpson).sum::<f64>() * step / 6.0
    };
    let mut h = 0.3;
    for _ in 0..20 {
        h -= (length(h) - 0.4) / rate(h);
    }
    let b = a - asin(turn(h));
    let on_wall = p3(6.0 + R * cos(b), 18.0 + R * sin(b), e.z - h);
    assert!((on_wall - e).dot(t).abs() < 1e-12);
    [(p - on_bevel).length(), (p - on_wall).length()]
}

/// The area of `b`'s one chamfer face and the length of its two rails, each rail measured within `off` of
/// the true one's foot at 1,001 points.
fn chamfer_face(b: &Brep, off: f64) -> (f64, f64) {
    let mut faces = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)));
    let (Some(face), None) = (faces.next(), faces.next()) else {
        panic!("one chamfer face");
    };
    let (mut rails, mut found) = (0.0, [0, 0]);
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            panic!("{:?}", u.edge().shape());
        };
        let at = |k: i32| curve.point(interval.min() + interval.length() * f64::from(k) / 1000.0);
        let middle = off_true(at(500));
        // an end of the face runs from rail to rail
        let Some(side) = (0..2).find(|&i| middle[i] < 1e-3) else {
            continue;
        };
        found[side] += 1;
        for k in 0..=1000 {
            let far = off_true(at(k))[side];
            assert!(far < off, "rail {side} at {k}: {far:e}");
        }
        rails += (0..1000).map(|k| (at(k + 1) - at(k)).length()).sum::<f64>();
    }
    assert_eq!(found, [1, 1], "a rail on the bevel and one on the wall");
    let area = scx_mass::face_area(
        face,
        scx_mass::RelAccuracy::new(1e-6).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (area.unwrap().value, rails)
}

/// A second, smaller hole over the rim's lowest point parts it in two on the one flat face. One part picked:
/// a chamfer of 0.4 takes half of what both lose; a wider one, which goes on past the bevel's edge, never
/// takes the other part with it.
///
/// Each chamfer's rails stand within the approximation tolerance of the true ones, and the two amounts
/// agree as far as that lets them: where a run starts past its end depends on the region its wall was made
/// over, so two equal parts may have other stations.
#[test]
fn the_other_part_of_a_rim_is_not_blended_unasked() {
    let small = frame(
        p3(3.2, 18.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(0.5), sin(0.5), 0.0),
    );
    let small = with_cx(|cx| scx_make::cylinder(&small, mm(1.0), mm(22.0), cx)).unwrap();
    let b = cut(&drilled(6.0, 30.0), &small.body);
    let side = |a: f64| p3(6.0 + R * cos(a), 18.0 + R * sin(a), 16.0 + R * cos(a));
    let (one, other) = (side(1.6), side(-1.6));
    let made = [one, other].map(|p| chamfer(&b, &[p], 0.4).unwrap());
    // what a fitted net may stand off the surface it approximates: half the resolution, 5e-6 mm
    let off = b.resolution().approx().mm();
    let [alone, _] = made.each_ref().map(|c| vol(&b) - vol(c));
    let both = vol(&b) - vol(&chamfer(&b, &[one, other], 0.4).unwrap());
    // A face moved by at most `off` sweeps at most its area times `off`, and its two rails, each moved by
    // as much along its wall, a strip of `off` by `off`. `both - 2 alone` holds two such chamfers.
    let spare = made
        .iter()
        .map(|c| {
            let (area, rails) = chamfer_face(c, off);
            off * (area + off * rails)
        })
        .fold(0.0, f64::max);
    assert!(
        (both - 2.0 * alone).abs() <= 2.0 * spare,
        "{both} against twice {alone}, {spare:e} to spare each"
    );
    for size in [0.6, 0.8, 1.2] {
        let e = chamfer(&b, &[one], size).err();
        let e = e.unwrap_or_else(|| panic!("{size}: built"));
        assert!(
            matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
            "{size}: {e}"
        );
    }
}

/// A leaning hole: what comes off is what the blend of the whole rim takes off the bevel carried on past the
/// flat top, where the part is.
#[test]
fn a_leaning_holes_rim_on_a_bevel_is_the_carried_on_bevels() {
    let lean = Vec3::new(0.0, 0.3, 1.0).normalized().unwrap().as_vec();
    let seam = Vec3::new(1.0, 0.0, 0.0);
    let tool = frame(p3(6.0, 18.0, 16.0) - lean * 40.0, lean, seam);
    let tool = with_cx(|cx| scx_make::cylinder(&tool, mm(R), mm(80.0), cx)).unwrap();
    let part = cut(&bevelled(), &tool.body);
    // the wedge under the bevel's plane
    let on = frame(p3(0.0, 70.0, 0.0), Vec3::new(0.0, -1.0, 0.0), seam);
    let outline = polygon(&[[-30.0, -40.0], [60.0, -40.0], [60.0, 70.0], [-30.0, -20.0]]);
    let wedge = cut(&extrude_on(&on, outline, vec![], 0.0, 104.0), &tool.body);
    // opposite the seam, down the axis onto the bevel
    let low = p3(6.0 - R, 18.0 - 0.3 * R, 16.0 - R);
    for size in [0.8, 1.2] {
        let whole = chamfer(&wedge, &[low], size).unwrap();
        let want = vol(&part) - vol(&op(&part, &whole, BooleanOp::Intersect));
        let made = chamfer(&part, &[low], size).unwrap();
        full_clean(&made, "leaning");
        close(vol(&part) - vol(&made), want, 1e-6, &format!("{size}"));
    }
}

/// Which face comes from which: the blend's from the picked edge, every other from the part's own, and none
/// of the tool's. The report's work is all that was charged; a grant short of it is spent.
#[test]
fn a_blend_past_the_bevels_edge_says_what_it_made_and_charged() {
    let b = drilled(6.0, 30.0);
    let edge = edges_at(&b, &[low(6.0)])[0];
    let ask = || crate::sc::b3::chamfer_ask(vec![edge], 0.8);
    let (made, charged) = granted(&b, ask(), u64::MAX);
    let made = made.unwrap();
    assert_eq!(made.done.report.work, charged);
    let body = &made.done.body;
    assert_eq!(made.made.len(), 1);
    assert_eq!(made.made[0].edge(), edge);
    for f in body.faces().map(scx_brep::Face::id) {
        let from = made.done.changes.faces.origins(f);
        if f == made.made[0].face() {
            let from: Vec<Origin> = from.unwrap().iter().copied().collect();
            assert_eq!(from, [Origin::Edge(edge)]);
        } else {
            let own = |g: scx_brep::FaceId| b.face(g).is_some();
            let told = from.map_or_else(
                || own(f),
                |from| from.iter().all(|o| matches!(*o, Origin::Face(g) if own(g))),
            );
            assert!(told, "{f:?}: {from:?}");
        }
    }
    // every face of the part is still there
    for f in b.faces().map(scx_brep::Face::id) {
        assert_eq!(made.done.changes.faces.kept(f).len(), 1, "{f:?}");
    }
    for limit in [0, charged / 4, charged / 2, charged * 3 / 4, charged - 1] {
        let refused = granted(&b, ask(), limit).0.err().unwrap();
        assert_eq!(refused.kind(), ErrorKind::Exhausted, "{limit} of {charged}");
    }
}

/// A hole whose wall is two half cylinders, which meet in the middle of the picked run: it is two edges. The
/// blend is one, and its face is said to come of the edge asked first, whichever that is; the volume is the
/// round wall's.
#[test]
fn a_run_of_two_edges_is_named_by_the_edge_asked_first() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let on = frame(p3(6.0, 18.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0));
    let (o, a, c) = (
        Point2::new(0.0, 0.0),
        Point2::new(R, 0.0),
        Point2::new(-R, 0.0),
    );
    let halves = [(a, c), (c, a)].map(|(p, q)| Segment::arc(o, p, q, Sense::Forward));
    let tool = extrude_on(&on, halves.to_vec(), vec![], -1.0, 20.0);
    let b = cut(&bevelled(), &tool);
    let side = |a: f64| p3(6.0 + R * cos(a), 18.0 + R * sin(a), 16.0 + R * cos(a));
    let two = edges_at(&b, &[side(PI - 0.6), side(PI + 0.6)]);
    assert_eq!(two.len(), 2);
    // the same part with a round wall, the run one edge
    let whole = drilled(6.0, 30.0);
    let want = vol(&whole) - vol(&chamfer(&whole, &[low(6.0)], 0.8).unwrap());
    for picks in [[two[0], two[1]], [two[1], two[0]]] {
        let ask = crate::sc::b3::chamfer_ask(picks.to_vec(), 0.8);
        let (made, charged) = granted(&b, ask, u64::MAX);
        let made = made.unwrap();
        assert_eq!(made.done.report.work, charged);
        assert!(!made.made.is_empty());
        for f in &made.made {
            assert_eq!(f.edge(), picks[0]);
            let from = made.done.changes.faces.origins(f.face()).unwrap();
            let from: Vec<Origin> = from.iter().copied().collect();
            assert_eq!(from, [Origin::Edge(picks[0])]);
        }
        full_clean(&made.done.body, "two edges");
        let off = vol(&b) - vol(&made.done.body);
        close(off, want, 1e-6, "two edges");
    }
}
