// Written for solidcorex. Apache-2.0.
//! A chamfer beside a wall that covers part of its edge (row `PF8917`, with row `PF6516`'s
//! walls): over the stations the wall's foot runs beside, the chamfer takes its triangle less the
//! wall's material carried on along the wall's own plane; past them, the whole triangle.
//!
//! Every volume here is an integral over the triangle, and the sections are read by points on
//! either side of the wall's plane and the chamfer's.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, Size, SurfaceExtension, blend_with,
};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Rho, Section, SmoothOrder};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

use crate::sc::{
    Where, blended, block, chamfer, classify, common, cut, edge_at, extrude_xy, mm, polygon, round,
    sound, union, vol, with_cx,
};

/// A block of 400 on the side of the plane through `at` that its normal `up` leaves, one of its
/// sides along `x`, which is square to `up`.
fn behind(at: Point3, up: Vec3, x: Vec3) -> Brep {
    let unit = |v: Vec3| v * (1.0 / v.length());
    let (z, x) = (unit(up), unit(x));
    let y = z.cross(x);
    let corner = at - x * 200.0 - y * 200.0 - z * 400.0;
    made::block(
        &Frame::new(corner, z, x).unwrap(),
        [mm(400.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// A shelf 5 deep on the side y = 0 (y -5..0) over x -30..`to`, above the plane
/// `z = lift + t x - s y`; `way` -1 is the same in x turned round.
fn shelf([lift, t]: [f64; 2], s: f64, to: f64, way: f64) -> Brep {
    let under = behind(
        Point3::new(0.0, 0.0, lift),
        Vec3::new(-way * t, s, 1.0),
        Vec3::new(1.0, 0.0, way * t),
    );
    let (from, to) = ((-30.0 * way).min(to * way), (-30.0 * way).max(to * way));
    cut(&block([from, -5.0, 0.0], [to - from, 5.0, 20.0]), &under)
}

/// A block x -30..60, y 0..30, z 0..20 with [`shelf`] on its side, above the plane `z = t x - s y`:
/// its foot on the side leaves the bottom edge at x = 0. `way` -1 is the same in x turned round.
fn shelved(t: f64, s: f64, to: f64, way: f64) -> Brep {
    let from = (-30.0 * way).min(60.0 * way);
    let main = block([from, 0.0, 0.0], [90.0, 30.0, 20.0]);
    union(&main, &shelf([0.0, t], s, to, way))
}

/// What a chamfer `a` in along the bottom and `b` up the side takes over the 60 of the edge: the
/// triangle `a b / 2`, less, over the shelf's stations, what lies above its plane. A point (y, z)
/// of the triangle is above it over `(z + s y) / t` of them, whose mean over the triangle is its
/// value at the centroid. Only for a plane that has left the triangle before the shelf ends.
fn takes(t: f64, s: f64, to: f64, [a, b]: [f64; 2]) -> f64 {
    assert!((s * a).max(b) <= t * to);
    a * b / 2.0 * (60.0 - (b + s * a) / (3.0 * t))
}

/// The part's own check, its volume, and its sections over `stations` against the wall's plane and
/// the chamfer's: a grid of points in the corner's `a` by `b`, those near a plane left out.
fn holds(
    what: &str,
    (body, out): (&Brep, &Brep),
    want: f64,
    (t, s, to, way): (f64, f64, f64, f64),
    [a, b]: [f64; 2],
) {
    sound(what, out);
    let got = vol(body) - vol(out);
    assert!((got - want).abs() < 1e-6, "{what}: takes {got}, not {want}");
    for x in [0.5, 2.0, 0.5 * to, to - 0.01, to + 0.01, 59.0] {
        for i in 0..6 {
            for j in 0..6 {
                let (y, z) = (
                    a * (f64::from(i) + 0.4) / 6.0,
                    b * (f64::from(j) + 0.4) / 6.0,
                );
                let past = y / a + z / b - 1.0;
                let above = if x < to { z + s * y - t * x } else { -1.0 };
                if past.abs() < 1e-3 || above.abs() < 1e-3 {
                    continue;
                }
                let kept = past > 0.0 || above > 0.0;
                let at = classify(out, [way * x, y, z]);
                assert_eq!(
                    at == Where::Inside,
                    kept,
                    "{what}: the point ({x}, {y}, {z})"
                );
            }
        }
    }
}

/// The bottom's edge beside the shelf, chamfered by `d`.
fn cut_by(body: &Brep, way: f64, d: f64) -> Result<Brep, InsertError> {
    chamfer(body, &[edge_at(body, [way * 50.0, 0.0, 0.0])], d)
}

/// The slope of 0.3 with the shelf's plane falling 4 and 10 in for each 1: its edge on the bottom
/// leaves the picked edge's line by 4.3 and 1.7 degrees, and the chamfer was cut off on a plane
/// square to the side (29.444444 for 27.222222 at `s` 4 and size 1). Either way round.
#[test]
fn a_chamfer_beside_a_steep_shelf_stops_on_the_shelf_s_own_plane() {
    for way in [1.0, -1.0] {
        for (t, s) in [
            (0.3, 1.0),
            (0.3, 4.0),
            (0.3, 10.0),
            (0.15, 4.0),
            (0.15, 10.0),
        ] {
            let body = shelved(t, s, 40.0, way);
            for d in [0.1, 0.5, 1.0] {
                if s * d > 40.0 * t {
                    continue;
                }
                let what = format!("t {t} s {s} way {way} by {d}");
                let out = cut_by(&body, way, d).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let want = takes(t, s, 40.0, [d; 2]);
                holds(&what, (&body, &out), want, (t, s, 40.0, way), [d; 2]);
            }
        }
    }
}

/// The shelf's plane still crosses the triangle where its foot is far above it on the side: size
/// 12 beside a foot that is 12 up at its end. The first 40 give the integral of `(0.3 x)^2 / 20`,
/// 96, the last 20 give 1440.
#[test]
fn a_shelf_s_plane_crosses_the_triangle_past_where_its_foot_does() {
    let body = shelved(0.3, 10.0, 40.0, 1.0);
    let out = cut_by(&body, 1.0, 12.0).unwrap();
    holds(
        "by 12",
        (&body, &out),
        1536.0,
        (0.3, 10.0, 40.0, 1.0),
        [12.0; 2],
    );
}

/// The same faces written as nets.
#[test]
fn a_chamfer_beside_a_steep_shelf_of_nets_stops_on_its_plane() {
    for s in [4.0, 10.0] {
        let planes = shelved(0.3, s, 40.0, 1.0);
        let body = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        let what = format!("nets, s {s}");
        let out = cut_by(&body, 1.0, 1.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let want = takes(0.3, s, 40.0, [1.0; 2]);
        holds(&what, (&body, &out), want, (0.3, s, 40.0, 1.0), [1.0; 2]);
    }
}

/// Two distances: 1 in along the bottom and 2 up the side, and the other way.
#[test]
fn unequal_legs_beside_a_steep_shelf() {
    let body = shelved(0.3, 4.0, 40.0, 1.0);
    let edge = edge_at(&body, [50.0, 0.0, 0.0]);
    // the bottom: the edge's face that holds a point inside the block's bottom
    let bottom = body
        .edge(edge)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| scx_bodyq::outward_plane(&body, f).unwrap().outward.z.abs() > 0.9)
        .unwrap();
    for [a, b] in [[1.0, 2.0], [2.0, 1.0]] {
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(a),
            second: mm(b),
            along: bottom,
        });
        let what = format!("{a} in, {b} up");
        let out = blended(&body, &[edge], size, Section::Chord)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let want = takes(0.3, 4.0, 40.0, [a, b]);
        holds(&what, (&body, &out), want, (0.3, 4.0, 40.0, 1.0), [a, b]);
    }
}

/// `whole` with its one flat face whose outward normal is `of` parted in two by the plane through `at`
/// square to it.
fn parted(whole: &Brep, at: Point3, of: impl Fn(Vec3) -> bool) -> Brep {
    let faces: Vec<_> = whole
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| scx_bodyq::outward_plane(whole, f).is_ok_and(|p| of(p.outward)))
        .collect();
    assert_eq!(faces.len(), 1);
    let normal = Vec3::from((at - Point3::ORIGIN).normalized().unwrap());
    let frame = Frame::new(at, normal, Vec3::new(0.0, 1.0, 0.0));
    let plane = Surface::Plane(Plane::new(frame.unwrap()));
    let body = with_cx(|cx| split_faces(whole, &faces, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body;
    assert_eq!(body.faces().len(), whole.faces().len() + 1);
    body
}

/// The shelf's underside parted in two at x = 2 and at x = 20: its foot is two edges of one line,
/// and the chamfer is the one beside the whole.
#[test]
fn a_shelf_s_underside_parted_in_two_is_one_wall() {
    let whole = shelved(0.3, 4.0, 40.0, 1.0);
    for at in [2.0, 20.0] {
        let body = parted(&whole, Point3::new(at, 0.0, 0.0), |out| {
            out.x > 1e-3 && out.z < -1e-3
        });
        for d in [0.5, 1.0] {
            let what = format!("parted at {at}, by {d}");
            let out = cut_by(&body, 1.0, d).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let want = takes(0.3, 4.0, 40.0, [d; 2]);
            holds(&what, (&body, &out), want, (0.3, 4.0, 40.0, 1.0), [d; 2]);
        }
    }
}

/// A foot that ends sooner along the edge, the shelf 14 and 5 long: past its end the whole
/// triangle goes.
#[test]
fn a_shelf_that_ends_partway_along_the_edge_keeps_nothing_past_its_end() {
    for to in [14.0, 5.0] {
        let body = shelved(0.3, 4.0, to, 1.0);
        for d in [0.1, 0.3] {
            let what = format!("to {to}, by {d}");
            let out = cut_by(&body, 1.0, d).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let want = takes(0.3, 4.0, to, [d; 2]);
            holds(&what, (&body, &out), want, (0.3, 4.0, to, 1.0), [d; 2]);
        }
    }
}

/// Every edge of the part but the picked one is left: the pick named by its id.
#[test]
fn the_pick_is_the_one_blended() {
    let body = shelved(0.3, 4.0, 40.0, 1.0);
    let edge: EdgeId = edge_at(&body, [50.0, 0.0, 0.0]);
    let out = chamfer(&body, &[edge], 1.0).unwrap();
    assert_eq!(classify(&out, [-1.0, 0.1, 0.1]), Where::Inside);
    assert_eq!(classify(&out, [-1.0, -0.1, 0.5]), Where::Inside);
}

/// The block with its side bent out by `turn` for each 1 along past a foot that leaves the bottom's
/// edge at x = 0 and is at x = `lean` at the top, 20 up.
fn bent(turn: f64, lean: f64) -> Brep {
    bent_up(turn, lean, 20.0)
}

/// [`bent`], the block and its foot `high` up.
fn bent_up(turn: f64, lean: f64, high: f64) -> Brep {
    let unit = |v: Vec3| v * (1.0 / v.length());
    // off the wall: x - lean z / high - y / turn > 0
    let z = unit(Vec3::new(turn, -1.0, -turn * lean / high));
    let x = unit(Vec3::new(lean, 0.0, high));
    let y = z.cross(x);
    let wide = 20.0 * high;
    let corner = Point3::ORIGIN - x * (0.5 * wide) - y * (0.5 * wide);
    let off = made::block(
        &Frame::new(corner, z, x).unwrap(),
        [mm(wide); 3],
        &Document::default(),
    )
    .unwrap()
    .body;
    let bulge = cut(&block([-30.0, -5.0, 0.0], [50.0, 5.0, high]), &off);
    union(&block([-30.0, 0.0, 0.0], [90.0, 30.0, high]), &bulge)
}

/// What a chamfer of `d` takes beside [`bent`]'s wall: over the stations the foot runs back over
/// the edge, what of the triangle is off the wall's plane; past them, all of it.
fn takes_beside_bend(turn: f64, lean: f64, d: f64) -> f64 {
    let back = lean.max(0.0);
    let n = 400;
    let mid = |i: i32, over: f64| over * (f64::from(i) + 0.5) / f64::from(n);
    let mut beside = 0.0;
    for i in 0..n {
        for j in 0..n {
            // off the wall at the height z: y < turn (x - lean z / 20)
            let (x, z) = (mid(i, back), mid(j, d));
            beside += (turn * (x - lean * z / 20.0)).clamp(0.0, d - z);
        }
    }
    beside * back * d / f64::from(n * n) + (60.0 - back) * d * d / 2.0
}

/// A foot turned from 4 past the edge's end through square to 4 back over the edge, 20 up: the
/// wall keeps its material over the stations its foot covers and no farther, though its plane
/// carried on lies along the side all the way. As the stations shrink to none the chamfer comes to
/// the whole triangle, which it is from square on.
#[test]
fn a_foot_turning_through_square_covers_no_more_than_its_stations() {
    let mut wrong = Vec::new();
    for lean in [4.0, 1.0, 0.1, 0.01, 0.0, -0.01, -0.1, -1.0, -4.0] {
        let body = bent(0.02, lean);
        sound(&format!("bent, {lean}"), &body);
        for d in [1.0, 2.0] {
            let what = format!("lean {lean}, by {d}");
            match cut_by(&body, 1.0, d) {
                Err(e) => wrong.push(format!("{what}: {e:?}")),
                Ok(out) => {
                    sound(&what, &out);
                    let (got, want) = (vol(&body) - vol(&out), takes_beside_bend(0.02, lean, d));
                    if (got - want).abs() >= 1e-4 {
                        wrong.push(format!("{what}: takes {got}, not {want}"));
                    }
                    // the section just past the last covered station is the whole triangle
                    let past = lean.max(0.0) + 0.05;
                    if classify(&out, [past, 0.45 * d, 0.45 * d]) != Where::Outside {
                        wrong.push(format!("{what}: something is kept at {past}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A chamfer whose rail comes to the shelf's lower corner, as high as the foot is where the shelf
/// ends, and a little under and over that: what it takes runs on through the size. The shelf's
/// plane has not left the triangle there, so what is over it is summed along the 40.
#[test]
fn a_chamfer_as_high_as_the_shelf_s_foot_ends_is_no_special_size() {
    let mut wrong = Vec::new();
    for t in [0.05, 0.1, 0.15, 0.3] {
        for s in [4.0, 10.0] {
            let body = shelved(t, s, 40.0, 1.0);
            for off in [-0.02, -1e-3, -1e-6, 0.0, 1e-6, 1e-3, 0.02] {
                let d = 40.0 * t + off;
                // under the plane, `a` up the side: `z < a - s y` and `y + z < d`
                let under = |a: f64| {
                    let meet = ((a - d) / (s - 1.0)).clamp(0.0, a / s);
                    // up to the meeting the chamfer's plane is the lower, then the shelf's
                    let left = a - s * meet;
                    d * meet - meet * meet / 2.0 + left * left / (2.0 * s)
                };
                let n = 20000;
                let beside: f64 = (0..n)
                    .map(|i| under(40.0 * t * (f64::from(i) + 0.5) / f64::from(n)))
                    .sum::<f64>()
                    * 40.0
                    / f64::from(n);
                let want = beside + 10.0 * d * d;
                let what = format!("t {t} s {s} by {d}");
                match cut_by(&body, 1.0, d) {
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                    Ok(out) => {
                        sound(&what, &out);
                        let got = vol(&body) - vol(&out);
                        if (got - want).abs() >= 1e-4 {
                            wrong.push(format!("{what}: takes {got}, not {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A wall that turns out of the side by 0.0008 and 0.0012 in 1 keeps up to 0.003 of the triangle
/// over its four stations. At 0.0012 the chamfer is cut to it; the flatter wall is not built into,
/// and the chamfer is refused there, never cut as if no wall stood beside it. Square to the edge
/// it covers no station, and either is the whole triangle.
#[test]
fn a_wall_almost_along_the_side_keeps_its_material_or_is_named() {
    assert!((takes_beside_bend(0.0008, 4.0, 1.0) - 28.006_079).abs() < 1e-5);
    let steeper = takes_beside_bend(0.0012, 4.0, 1.0);
    assert!((steeper - 28.009_115).abs() < 1e-5);
    let body = bent(0.0012, 4.0);
    let out = cut_by(&body, 1.0, 1.0).unwrap();
    sound("turned by 0.0012", &out);
    let got = vol(&body) - vol(&out);
    assert!((got - steeper).abs() < 1e-5, "takes {got}, not {steeper}");
    // off the wall is y < 0.0012 (x - z / 5)
    for at in [[2.0, 0.4, 0.4], [3.9, 0.1, 0.2]] {
        assert_eq!(classify(&out, at), Where::Inside, "{at:?}");
    }
    assert_eq!(classify(&out, [4.1, 0.4, 0.4]), Where::Outside);
    let flatter = bent(0.0008, 4.0);
    let e = cut_by(&flatter, 1.0, 1.0).unwrap_err();
    assert!(matches!(e, InsertError::Corner { .. }), "{e:?}");
    for turn in [0.0008, 0.0012] {
        let body = bent(turn, 0.0);
        let out = cut_by(&body, 1.0, 1.0).unwrap();
        sound("square", &out);
        let got = vol(&body) - vol(&out);
        assert!((got - 30.0).abs() < 1e-6, "square, {turn}: takes {got}");
    }
}

/// A foot that runs back over eight zones of the edge in all: what the wall holds there is deep in
/// the triangle, though its plane is within 1.6e-6 of the picked edge over those stations. Kept, or
/// the chamfer refused by name. The volume differs by 4e-5 only, so the point is asked.
#[test]
fn a_wall_that_covers_a_few_zones_keeps_what_is_deep_in_the_triangle() {
    let body = bent(0.02, 0.000_08);
    sound("eight zones", &body);
    match cut_by(&body, 1.0, 1.0) {
        Err(e) => assert!(matches!(e, InsertError::Corner { .. }), "{e:?}"),
        Ok(out) => {
            sound("eight zones, by 1", &out);
            // the wall holds y > 0.02 (x - 0.000004 z)
            assert_eq!(classify(&out, [0.000_04, 0.4, 0.4]), Where::Inside);
        }
    }
}

/// The full check names no fault. Faces 20000 long at a turn of 0.02 leave it one pair it does not decide
/// (`FacesCross`, at its ceiling) once the wall is parted, before any blend.
fn not_faulted(what: &str, body: &Brep) {
    let report = with_cx(|cx| scx_check::check(body, cx, scx_check::Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid,
        "{what}: {report:?}"
    );
}

/// The same slope on a wall 20000 up, whose foot covers 0.08 of the edge, and that wall parted at
/// x = 0.0002, and at a height of 2, where its foot has not yet left the zone: the parting changes
/// nothing, and none is the whole triangle's 30.
#[test]
fn a_tall_wall_parted_low_down_is_the_whole_one() {
    let whole = bent_up(0.02, 0.08, 20_000.0);
    // over the 0.08 covered, what is off the wall: `y < 0.02 (x - 0.000004 z)`, under `1 - z`
    let want = 0.5 * 59.92 + 0.02 * 0.08 * 0.08 / 2.0;
    let of_wall = |out: Vec3| out.x > 1e-3 && out.y < -0.9;
    let answers = [
        whole.clone(),
        parted(&whole, Point3::new(0.0002, 0.0, 0.0), of_wall),
        parted(&whole, Point3::new(0.0, 0.0, 2.0), of_wall),
    ]
    .map(|body| {
        not_faulted("tall", &body);
        match cut_by(&body, 1.0, 1.0) {
            Err(e) => {
                assert!(matches!(e, InsertError::Corner { .. }), "{e:?}");
                None
            }
            Ok(out) => {
                not_faulted("tall, by 1", &out);
                let got = vol(&body) - vol(&out);
                assert!((got - want).abs() < 1e-5, "takes {got}, not {want}");
                assert_eq!(classify(&out, [0.04, 0.4, 0.4]), Where::Inside);
                Some(())
            }
        }
    });
    assert!(answers.iter().all(|a| *a == answers[0]), "{answers:?}");
}

/// [`shelved`]'s shelf, on past x = 40 to 60 as a lower one down to z = `down`: the wall there faces
/// back along the edge.
fn stepped(down: f64) -> Brep {
    let lower = block([40.0, -5.0, down], [20.0, 5.0, 20.0 - down]);
    union(&shelved(0.3, 4.0, 40.0, 1.0), &lower)
}

/// The shelf comes down to the bottom at x = 40, by a wall that faces back along the edge: the edge
/// ends there, and past it nothing is taken.
#[test]
fn a_chamfer_stops_on_a_wall_that_faces_back_along_the_edge() {
    let body = stepped(0.0);
    let edge = edge_at(&body, [20.0, 0.0, 0.0]);
    let out = chamfer(&body, &[edge], 1.0).unwrap();
    sound("down to the bottom", &out);
    let (got, want) = (vol(&body) - vol(&out), 20.0 - 5.0 / 1.8);
    assert!((got - want).abs() < 1e-6, "takes {got}, not {want}");
    for y in [-0.2, 0.2] {
        assert_eq!(classify(&out, [40.1, y, 0.1]), Where::Inside, "{y}");
    }
    assert_eq!(classify(&out, [39.9, 0.2, 0.1]), Where::Outside);
}

/// The lower shelf stands 2 over the bottom, so the feet turn both ways: the chamfer is the one
/// beside the first shelf alone, or none.
#[test]
fn a_chamfer_beside_feet_that_turn_both_ways_is_right_or_refused() {
    let body = stepped(2.0);
    match cut_by(&body, 1.0, 1.0) {
        Err(e) => assert!(matches!(e, InsertError::Corner { .. }), "{e:?}"),
        Ok(out) => {
            let want = takes(0.3, 4.0, 40.0, [1.0; 2]);
            holds(
                "stepped",
                (&body, &out),
                want,
                (0.3, 4.0, 40.0, 1.0),
                [1.0; 2],
            );
        }
    }
}

/// What a chamfer of `d` takes where the walls keep each point (y, z) of the triangle over the
/// stations up to `until(y, z)`, of the 60 of the edge: summed over the triangle.
fn takes_past(d: f64, until: impl Fn(f64, f64) -> f64) -> f64 {
    let n = 1500;
    let h = d / f64::from(n);
    let at = |i: i32, third: f64| (f64::from(i) + third) * h;
    let mut sum = 0.0;
    // the triangle in small ones, each read at its centroid
    for i in 0..n {
        for j in 0..(n - i) {
            sum += 60.0 - until(at(i, 1.0 / 3.0), at(j, 1.0 / 3.0)).min(60.0);
            if i + j + 1 < n {
                sum += 60.0 - until(at(i, 2.0 / 3.0), at(j, 2.0 / 3.0)).min(60.0);
            }
        }
    }
    sum * h * h / 2.0
}

/// A shelf whose underside turns shallower at x = 10, from 0.6 up in 1 to 0.15: its material is what
/// either plane holds, and the chamfer of 3 is cut to the lower of them.
#[test]
fn a_shelf_turning_shallower_keeps_what_either_plane_holds() {
    let body = union(
        &shelved(0.6, 4.0, 60.0, 1.0),
        &shelf([4.5, 0.15], 4.0, 60.0, 1.0),
    );
    sound("turning shallower", &body);
    let out = cut_by(&body, 1.0, 3.0).unwrap();
    sound("turning shallower, by 3", &out);
    let want = takes_past(3.0, |y, z| {
        let up = z + 4.0 * y;
        (up / 0.6).max((up - 4.5) / 0.15)
    });
    let got = vol(&body) - vol(&out);
    assert!((got - want).abs() < 1e-3, "takes {got}, not {want}");
}

/// A shelf on the side and one like it under the bottom, both leaving the edge at x = 0: the
/// chamfer of 1 is cut to both, or refused, and never to one of them alone. Half the triangle is
/// the side's shelf's, half the other's: together the integral of the larger of `z + 4 y` and
/// `y + 4 z` over it, 13 / 12, by 0.3.
#[test]
fn a_chamfer_between_two_walls_is_cut_to_both_or_refused() {
    let under = cut(
        &block([-30.0, 0.0, -5.0], [70.0, 30.0, 5.0]),
        &behind(
            Point3::ORIGIN,
            Vec3::new(-0.3, 1.0, 4.0),
            Vec3::new(1.0, 0.3, 0.0),
        ),
    );
    let body = union(&shelved(0.3, 4.0, 40.0, 1.0), &under);
    sound("two walls", &body);
    match cut_by(&body, 1.0, 1.0) {
        Err(e) => assert!(matches!(e, InsertError::Corner { .. }), "{e:?}"),
        Ok(out) => {
            sound("two walls, by 1", &out);
            let (got, want) = (vol(&body) - vol(&out), 30.0 - 13.0 / 3.6);
            assert!((got - want).abs() < 1e-6, "takes {got}, not {want}");
        }
    }
}

/// What a round of `r` takes beside [`shelved`]'s shelf, `to` along: at each place of the section
/// between the arc and the corner, the stations its plane has left; past the shelf, all of it.
fn round_takes(t: f64, s: f64, to: f64, r: f64) -> f64 {
    let n = 30000;
    let mut sum = 0.0;
    for i in 0..n {
        // (y = r u^2, for the arc comes down to the bottom upright there)
        let u = (f64::from(i) + 0.5) / f64::from(n);
        let y = r * u * u;
        let top = r - (y * (2.0 * r - y)).sqrt();
        // over z in 0..top: the stations past (z + s y) / t, of `to`
        let clear = (to * t - s * y).clamp(0.0, top);
        let beside = clear * (to * t - s * y) - clear * clear / 2.0;
        sum += (beside / t + (60.0 - to) * top) * 2.0 * r * u / f64::from(n);
    }
    sum
}

/// The bottom's edge beside the shelf rounded by `r`, against its closed section.
fn rounded(t: f64, s: f64, r: f64, way: f64) -> Result<(), String> {
    let body = shelved(t, s, 40.0, way);
    let out = round(&body, &[edge_at(&body, [way * 50.0, 0.0, 0.0])], r)
        .map_err(|e| format!("t {t} s {s} way {way} round {r}: {e:?}"))?;
    round_holds((&body, &out), (t, s, 40.0, way), r)
}

/// Whether `out` is `body` with the round of `r` beside its shelf, by its volume and by points on
/// either side of the shelf's plane, of its end and of the arc.
fn round_holds(
    (body, out): (&Brep, &Brep),
    (t, s, to, way): (f64, f64, f64, f64),
    r: f64,
) -> Result<(), String> {
    let what = format!("t {t} s {s} to {to} way {way} round {r}");
    sound(&what, out);
    let (got, want) = (vol(body) - vol(out), round_takes(t, s, to, r));
    if (got - want).abs() >= 1e-4 {
        return Err(format!("{what}: takes {got}, not {want}"));
    }
    for (x, y) in [
        (1.0, 0.02),
        (0.5 * to, 0.1),
        (to - 0.1, 0.2),
        (to + 0.1, 0.2),
        (59.0, 0.1),
    ] {
        for z in [0.02, 0.1, 0.3] {
            let (y, z) = (y * r, z * r);
            let past = fmath::hypot(r - y, r - z) - r;
            let above = if x < to { z + s * y - t * x } else { -1.0 };
            if past.abs() < 1e-3 || above.abs() < 1e-3 {
                continue;
            }
            let inside = classify(out, [way * x, y, z]) == Where::Inside;
            if inside != (past < 0.0 || above > 0.0) {
                return Err(format!("{what}: the point ({x}, {y}, {z}) is wrong"));
            }
        }
    }
    Ok(())
}

/// A round beside the shelf at a slope of 0.3, its plane falling 1, 4 and 10 in for each 1, was cut
/// off on a plane square to the side (12.71633 for 12.0771 and 11.1184 at 1).
#[test]
fn a_round_beside_a_steep_shelf_stops_on_the_shelf_s_own_plane() {
    assert!((round_takes(0.3, 4.0, 40.0, 1.0) - 12.0771).abs() < 1e-4);
    assert!((round_takes(0.3, 10.0, 40.0, 1.0) - 11.1184).abs() < 1e-4);
    let mut wrong = Vec::new();
    for way in [1.0, -1.0] {
        for (t, s) in [
            (0.3, 1.0),
            (0.3, 4.0),
            (0.3, 10.0),
            (0.15, 4.0),
            (0.05, 10.0),
        ] {
            for r in [0.1, 0.5, 1.0, 1.5, 3.0] {
                wrong.extend(rounded(t, s, r, way).err());
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A round as high as the shelf's foot is where the shelf ends took the whole round over all 60
/// (57.9 and more for 23.7583 at t 0.05, s 4), and one 0.001 higher was refused: what it takes runs
/// on through the size.
#[test]
fn a_round_as_high_as_the_shelf_s_foot_ends_is_no_special_size() {
    assert!((round_takes(0.05, 4.0, 40.0, 2.0) - 23.7583).abs() < 1e-3);
    assert!((round_takes(0.15, 10.0, 40.0, 6.0) - 178.4935).abs() < 1e-3);
    let mut wrong = Vec::new();
    for t in [0.05, 0.1, 0.15] {
        for s in [4.0, 10.0] {
            for off in [
                -0.1, -0.02, -0.01, -5e-3, -1e-3, -1e-6, 0.0, 1e-6, 1e-5, 3e-5, 1e-4, 1e-3, 6e-3,
                0.01, 0.02, 0.5,
            ] {
                wrong.extend(rounded(t, s, 40.0 * t + off, 1.0).err());
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A round just past the height the shelf's foot ends at, where the shelf's edge on the bottom leaves the
/// picked edge's line at a little under and a little over 10 degrees, the angle at which an end is
/// no smooth one and a round too large is not sent to the wall for it: the same material is
/// kept on either side.
#[test]
fn a_round_past_the_foot_s_end_keeps_the_same_either_side_of_a_smooth_end() {
    let mut wrong = Vec::new();
    for degrees in [9.0_f64, 9.9, 9.99, 10.01, 10.1, 11.0] {
        for s in [1.0, 2.0] {
            let t = s * fmath::tan(degrees.to_radians());
            for to in [14.0, 40.0] {
                for way in [1.0, -1.0] {
                    let body = shelved(t, s, to, way);
                    let edge = [edge_at(&body, [way * 50.0, 0.0, 0.0])];
                    for over in [1e-3, 0.02, 0.3] {
                        let r = t * to + over;
                        match round(&body, &edge, r) {
                            Ok(out) => {
                                wrong.extend(round_holds((&body, &out), (t, s, to, way), r).err());
                            }
                            Err(e) => wrong.push(format!("{degrees} {s} {to} {way} {r}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A round of another section takes that section less the shelf's material: against the plain
/// block's own round, cut by the shelf's plane over the shelf's stations, at 1 and as high as the
/// foot ends.
#[test]
fn a_round_of_any_section_beside_the_shelf_stops_on_its_plane() {
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let plain = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let along = edge_at(&plain, [20.0, 0.0, 0.0]);
    let mut wrong = Vec::new();
    for section in [Section::Conic(Rho::new(0.6).unwrap()), g2] {
        for (t, s, r) in [
            (0.3, 4.0, 1.0),
            (0.3, 10.0, 1.0),
            (0.1, 4.0, 3.9),
            (0.1, 4.0, 4.0),
            (0.1, 4.0, 4.001),
        ] {
            let what = format!("{section} t {t} s {s} by {r}");
            let size = Size::Radius(mm(r));
            let own = blended(&plain, &[along], size.clone(), section).unwrap();
            let under = behind(
                Point3::ORIGIN,
                Vec3::new(-t, s, 1.0),
                Vec3::new(1.0, 0.0, t),
            );
            let beside = vol(&common(&plain, &under)) - vol(&common(&own, &under));
            let want = beside + 0.5 * (vol(&plain) - vol(&own));
            let body = shelved(t, s, 40.0, 1.0);
            let edge = edge_at(&body, [50.0, 0.0, 0.0]);
            match blended(&body, &[edge], size, section) {
                Err(e) => wrong.push(format!("{what}: {e:?}")),
                Ok(out) => {
                    sound(&what, &out);
                    let got = vol(&body) - vol(&out);
                    if (got - want).abs() >= 1e-4 {
                        wrong.push(format!("{what}: takes {got}, not {want}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A shelf 14 long whose plane is still in the section where it ends: past there the whole section
/// goes, not what the shelf's plane carried on would leave of it.
#[test]
fn a_blend_deeper_than_the_shelf_is_long_keeps_nothing_past_it() {
    let mut wrong = Vec::new();
    for (t, s, sizes) in [(0.3, 4.0, [1.5, 3.0]), (0.3, 2.0, [2.5, 4.0])] {
        let body = shelved(t, s, 14.0, 1.0);
        let edge = [edge_at(&body, [50.0, 0.0, 0.0])];
        for d in sizes {
            // the chamfer's removal by its section `y < d - z`, the round's under its arc
            let n = 20000;
            let h = d / f64::from(n);
            let chamfered: f64 = (0..n)
                .map(|i| {
                    let y = (f64::from(i) + 0.5) * h;
                    let (top, lift) = (d - y, 14.0 * t - s * y);
                    let clear = lift.clamp(0.0, top);
                    ((clear * lift - clear * clear / 2.0) / t + 46.0 * top) * h
                })
                .sum();
            for (what, got, want) in [
                ("chamfer", chamfer(&body, &edge, d), chamfered),
                ("round", round(&body, &edge, d), round_takes(t, s, 14.0, d)),
            ] {
                let what = format!("t {t} s {s}, {what} {d}");
                match got {
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                    Ok(out) => {
                        sound(&what, &out);
                        let got = vol(&body) - vol(&out);
                        if (got - want).abs() >= 1e-4 {
                            wrong.push(format!("{what}: takes {got}, not {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `edge` of `body` chamfered by `size` under `proofs`.
fn chamfer_under(
    body: &Brep,
    edge: EdgeId,
    size: Chamfer,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(size),
        section: Section::Chord,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &[ask], &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// A prism 20 high and 10 wide whose side at x 0 turns out by `lean` over 5 past y 10.
fn turned_side(lean: f64) -> Brep {
    let far = [lean, 15.0];
    extrude_xy(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 15.0], far, [0.0, 10.0]]),
        Vec::new(),
        0.0,
        20.0,
    )
}

/// Row `PF8833`: the top's edge at x 0 is 10 long and the top 10 wide beside it. The side past the
/// edge's end covers no station of it, however it leans, so a chamfer of 10 takes its whole triangle,
/// 500, and one wider what of its triangle is over the top: `10 (d^2 - (d - 10)^2) / 2`. Turned out by 0.1
/// it took 9.9333 at 10, and at a millionth either side. A strip of the top no wider than the
/// resolution may go with it: `10 d` times that.
#[test]
fn a_chamfer_as_wide_as_its_face_takes_its_whole_section() {
    let mut missed = Vec::new();
    for lean in [-0.5, -0.1, 0.0, 0.1] {
        let planes = turned_side(lean);
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for d in [
            9.9,
            10.0 - 1e-6,
            10.0 - 1e-9,
            10.0,
            10.0 + 1e-9,
            10.0 + 1e-6,
            11.0,
            15.0,
        ] {
            let over = (d - 10.0_f64).max(0.0);
            let want = 5.0 * (d * d - over * over);
            let strip = if d < 10.0 && 10.0 - d < 1.1e-6 {
                10.0 * d * 1.1e-6
            } else {
                0.0
            };
            for (on, body) in [("planes", &planes), ("nets", &nets)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("lean {lean}, {d} on {on}, {proofs:?}");
                    let edge = edge_at(body, [0.0, 5.0, 20.0]);
                    match chamfer_under(body, edge, Chamfer::Equal(mm(d)), proofs) {
                        Ok(out) => {
                            sound(&what, &out);
                            let took = vol(body) - vol(&out);
                            if (took - want).abs() > 1e-6 + strip {
                                missed.push(format!("{what}: {took} for {want}"));
                            }
                        }
                        Err(e) => missed.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// Row `PF8833` with a wall standing on the top along its far edge, a foot. A chamfer wider than the
/// top is kept on that foot, the triangle from there to its size down the side, `5 * 10 d`, and says
/// so (Brett, D134 to D136, row `PF7858`); rolled past, it is cut up to the wall,
/// `10 (d^2 - (d - 10)^2) / 2`. The side turned out past the edge's end holds nothing of either. It
/// took 10.9333 for 550 and 600.
#[test]
fn a_chamfer_wider_than_its_face_ends_at_the_wall_across_it() {
    let body = union(
        &turned_side(-0.1),
        &block([10.0, 0.0, 0.0], [5.0, 15.0, 30.0]),
    );
    let edge = edge_at(&body, [0.0, 5.0, 20.0]);
    for (d, kept, past) in [
        (9.0, 405.0, 405.0),
        (10.0, 500.0, 500.0),
        (11.0, 550.0, 600.0),
        (12.0, 600.0, 700.0),
    ] {
        for (overflow, want) in [
            (EdgeOverflow::KeepEdges, kept),
            (EdgeOverflow::RollPast, past),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{d}, {overflow:?}, {proofs:?}");
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                let opts = BlendOptions {
                    edge_overflow: overflow,
                    ..BlendOptions::default()
                };
                let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = blend_with(&body, &[ask], &opts, &mut cx).unwrap().done;
                sound(&what, &done.body);
                let took = vol(&body) - vol(&done.body);
                assert!((took - want).abs() < 1e-6, "{what}: {took} for {want}");
                let stops = done.report.warnings.iter().any(|w| {
                    w.entity == Entity::Edge(edge)
                        && matches!(
                            w.kind,
                            WarningKind::PickNotHonoured {
                                why: NotHonoured::DistanceStopsAtEdge { .. }
                            }
                        )
                });
                let on_foot = kept < past && overflow == EdgeOverflow::KeepEdges;
                assert_eq!(stops, on_foot, "{what}");
            }
        }
    }
}

/// Row `PF8833` with unequal legs, `top` along the top and `down` the side: the triangle's area less what
/// of it is over the top. At 10 along the top and 5 down it took 2.4917 for 250.
#[test]
fn unequal_legs_as_wide_as_the_face_take_their_whole_section() {
    let body = turned_side(-0.1);
    let edge = edge_at(&body, [0.0, 5.0, 20.0]);
    let level = |f: FaceId| {
        let mut uses = body.face(f).unwrap().uses();
        uses.all(|u| (u.start().point().z - 20.0).abs() < 1e-9)
    };
    let mut beside = body.edge(edge).unwrap().fins().map(|f| f.face);
    let along = beside.find(|&f| level(f)).unwrap();
    for [top, down] in [[10.0, 5.0], [5.0, 10.0], [12.0, 4.0], [10.0, 12.0]] {
        let over = (top - 10.0_f64).max(0.0);
        let want = 5.0 * down * (top - over * over / top);
        let legs = Chamfer::Distances {
            first: mm(top),
            second: mm(down),
            along,
        };
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{top} by {down}, {proofs:?}");
            let out = chamfer_under(&body, edge, legs, proofs).unwrap();
            sound(&what, &out);
            let took = vol(&body) - vol(&out);
            assert!((took - want).abs() < 1e-6, "{what}: {took} for {want}");
        }
    }
}

/// A block 40 deep and high, its side at x 0 `long` along y between two walls turned out by the angles
/// `turns` (degrees) past y `long` and y 0.
fn turned_ends(long: f64, turns: [f64; 2]) -> Brep {
    let [a, b] = turns.map(f64::to_radians);
    let (sa, ca, sb, cb) = (fmath::sin(a), fmath::cos(a), fmath::sin(b), fmath::cos(b));
    let far = long + 10.0 * ca;
    extrude_xy(
        polygon(&[
            [40.0, -10.0 * cb],
            [40.0, far],
            [-10.0 * sa, far],
            [0.0, long],
            [0.0, 0.0],
            [-10.0 * sb, -10.0 * cb],
        ]),
        Vec::new(),
        0.0,
        40.0,
    )
}

/// How far back, for each unit in from the side, a blend's end stands beside a wall turned by `turn` degrees:
/// on the wall's plane past 10 degrees, square to the edge up to it.
fn leans(turn: f64) -> f64 {
    if turn > 10.0 {
        1.0 / fmath::tan(turn.to_radians())
    } else {
        0.0
    }
}

/// What a blend of `d` takes of an edge `long` whose ends stand `k` back in all for each unit in: its section
/// between the two, as far in as they leave any of the edge.
fn takes_between(round: bool, d: f64, long: f64, k: f64) -> f64 {
    let m = if k > 0.0 { d.min(long / k) } else { d };
    if !round {
        // the integral of (d - x) (long - k x) up to m
        return long * (d * m - m * m / 2.0) - k * (d * m * m / 2.0 - m * m * m / 3.0);
    }
    // of (d - sqrt(d^2 - u^2)) (long - k d + k u) over u = d - x
    let u = d - m;
    let left = (d * d - u * u).max(0.0);
    let quarter = core::f64::consts::FRAC_PI_2;
    let arc = 0.5 * (d * d * (quarter - fmath::asin(u / d)) - u * left.sqrt());
    (long - k * d) * (d * m - arc) + k * (d * left / 2.0 - left * left.sqrt() / 3.0)
}

/// `edge` of `body` rounded or chamfered by `d` under `proofs`: the body, and where it is told that the blend lost
/// a contact line, up to what size it has it.
fn told(
    body: &Brep,
    edge: EdgeId,
    round: bool,
    d: f64,
    proofs: Proofs,
) -> Result<(Brep, Option<f64>), InsertError> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: if round {
            Size::Radius(mm(d))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(d)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?.done;
    let mut lost = done.report.warnings.iter().filter_map(|w| match w.kind {
        WarningKind::BlendLostContact { face, up_to } => {
            assert_eq!(w.entity, Entity::Edge(edge));
            assert!(body.edge(edge).unwrap().fins().any(|f| f.face == face));
            Some(up_to.expect("read").mm())
        }
        WarningKind::BlendContactsUnread => panic!("not read"),
        _ => None,
    });
    let first = lost.next();
    assert!(lost.next().is_none());
    Ok((done.body, first))
}

/// What of a blend of `d` along `edge` of `body` is not `want`, nor told that its contact goes at `limit` where it is
/// past that.
fn missed(
    what: &str,
    (body, edge): (&Brep, EdgeId),
    (round, d, proofs): (bool, f64, Proofs),
    (want, limit): (f64, f64),
) -> Option<String> {
    let what = format!("{what}, round {round}, {d}, {proofs:?}");
    let (out, lost) = match told(body, edge, round, d, proofs) {
        Ok(made) => made,
        Err(e) => return Some(format!("{what}: {e:?}")),
    };
    sound(&what, &out);
    let took = vol(body) - vol(&out);
    if (took - want).abs() > 1e-6 * want.max(1.0) {
        return Some(format!("{what}: {took} for {want}"));
    }
    let right = match lost {
        Some(at) => d > limit && (at - limit).abs() < 1e-5 * limit,
        None => d <= limit,
    };
    (!right).then(|| format!("{what}: told {lost:?}, not {limit}"))
}

/// What of the blends at `turns` is wrong: every size takes its section between the two ends' planes, and one
/// past where they meet is told so. With `all`, on nets and in both modes; else on planes in Sample.
fn between_turned_walls(long: f64, turns: [f64; 2], all: bool) -> Vec<String> {
    let k = leans(turns[0]) + leans(turns[1]);
    let limit = if k > 0.0 { long / k } else { f64::INFINITY };
    let planes = turned_ends(long, turns);
    let mut bodies = vec![("planes", planes.clone())];
    if all {
        bodies.push(("nets", scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body));
    }
    let modes: &[Proofs] = if all {
        &[Proofs::Sample, Proofs::Prove]
    } else {
        &[Proofs::Sample]
    };
    let top = limit.min(30.0);
    let parts = [
        0.05,
        0.3,
        0.6,
        0.9,
        0.99,
        0.9999,
        1.0 + 1e-5,
        1.05,
        1.8,
        3.0,
    ];
    let mut wrong = Vec::new();
    for (on, body) in &bodies {
        let edge = edge_at(body, [0.0, long / 2.0, 40.0]);
        for &proofs in modes {
            for round in [false, true] {
                for d in parts.map(|p| p * top).into_iter().filter(|d| *d <= 30.0) {
                    wrong.extend(missed(
                        &format!("long {long}, turns {turns:?}, {on}"),
                        (body, edge),
                        (round, d, proofs),
                        (takes_between(round, d, long, k), limit),
                    ));
                }
            }
        }
    }
    wrong
}

/// Row `PF9124` (t2 1299D): past 10 degrees a side turned out past the edge's end ends the blend on its own
/// plane. The blend is its section between its two ends' planes at every size, through the one at which they
/// meet before its contact line; from there on it is told that the line is gone.
#[test]
fn a_blend_is_its_section_between_its_ends_past_where_they_meet() {
    let mut wrong = Vec::new();
    // (on nets and in both modes the row's own part; the others on planes)
    for (long, turns, all) in [
        (10.0, [10.8, 0.5], true),
        (10.0, [10.8, 0.0], false),
        (10.0, [30.0, 45.0], false),
        (3.0, [0.0, 20.0], false),
    ] {
        wrong.extend(between_turned_walls(long, turns, all));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9160`: a flat NURBS side turned out by little more than 10 degrees is carried on into the part as far as
/// the blend is deep, over five sizes along the edge. On an edge of 60 a chamfer of 3.093 took 258.6438
/// for 258.2998.
#[test]
fn a_net_beside_a_long_edge_is_carried_on_to_the_contact_line() {
    let mut wrong = Vec::new();
    for turns in [[10.8, 60.0], [60.0, 10.1]] {
        let k = leans(turns[0]) + leans(turns[1]);
        let nets = scx_bodyq::nurbs_twin(&turned_ends(60.0, turns), &[])
            .unwrap()
            .body;
        let edge = edge_at(&nets, [0.0, 30.0, 40.0]);
        for (round, d) in [(false, 2.0), (false, 3.093), (true, 3.0)] {
            wrong.extend(missed(
                &format!("turns {turns:?}"),
                (&nets, edge),
                (round, d, Proofs::Sample),
                (takes_between(round, d, 60.0, k), 60.0 / k),
            ));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9251`: a side that turns out past the edge's end as an arc covers none of the edge either, so a
/// chamfer as wide as the top, 10, and wider is its whole section there, as one of 9.9 is.
#[test]
fn a_side_turned_out_as_an_arc_ends_a_wide_chamfer_whole() {
    for leave in [0.0_f64, 5.0] {
        let a = leave.to_radians();
        let c = [-30.0 * fmath::cos(a), 10.0 - 30.0 * fmath::sin(a)];
        let far = [
            c[0] + 30.0 * fmath::cos(a + 0.2),
            c[1] + 30.0 * fmath::sin(a + 0.2),
        ];
        let line = crate::sc::line;
        let planes = extrude_xy(
            vec![
                line([0.0, 0.0], [10.0, 0.0]),
                line([10.0, 0.0], [10.0, far[1]]),
                line([10.0, far[1]], far),
                crate::sc::arc(c, 30.0, a + 0.2, -0.2),
                line([0.0, 10.0], [0.0, 0.0]),
            ],
            Vec::new(),
            0.0,
            20.0,
        );
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for (on, body) in [("planes", &planes), ("nets", &nets)] {
            let edge = edge_at(body, [0.0, 5.0, 20.0]);
            for d in [9.9, 9.999_999, 10.0, 11.0, 12.0] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{on}, leaving by {leave}, {d}, {proofs:?}");
                    let out = chamfer_under(body, edge, Chamfer::Equal(mm(d)), proofs)
                        .unwrap_or_else(|x| panic!("{what}: {x:?}"));
                    sound(&what, &out);
                    let over = (d - 10.0_f64).max(0.0);
                    let want = 5.0 * (d * d - over * over);
                    let took = vol(body) - vol(&out);
                    assert!((took - want).abs() < 1e-6, "{what}: {took} for {want}");
                }
            }
        }
    }
}

/// What a round of `d` takes of a right-angled edge along x 0 from y 0 to the circle of `r` about `c` (`way` 1 for
/// its far arc in y, -1 for its near one), and how far in from the edge the circle meets y 0: over each x
/// the height between the round and the top, by the length from y 0 to the circle there, none past where
/// they meet. By Simpson's rule in the round's own angle, which leaves no root in it.
fn follows(d: f64, (c, r, way): ([f64; 2], f64, f64)) -> (f64, f64) {
    // (no number where the circle stays short of y 0: no size is past it)
    let meet = way * (r * r - c[1] * c[1]).sqrt() + c[0];
    let from = fmath::acos((1.0 - meet / d).max(0.0));
    let n = 2000;
    // the angle from the top's own contact, x being `d (1 - cos t)`
    let step = from / f64::from(n);
    let at = |k: i32| {
        let t = step * f64::from(k);
        let x = d * (1.0 - fmath::cos(t));
        let long = c[1] + way * (r * r - (x - c[0]) * (x - c[0])).sqrt();
        d * (1.0 - fmath::sin(t)) * long * d * fmath::sin(t)
    };
    let share = |k: i32| match k {
        k if k == 0 || k == n => 1.0,
        k if k % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let sum: f64 = (0..=n).map(|k| share(k) * at(k)).sum();
    (sum * step / 3.0, meet)
}

/// t2's 1302Y: asked to follow, a round ends on the arc's own cylinder carried on and not on its tangent plane, which
/// comes over the edge later or sooner. Past where the cylinder meets the edge's other end whether the top is
/// still reached is not read, and that is said; before it nothing is.
#[test]
fn a_round_that_follows_a_turned_arc_is_not_told_by_its_tangent_plane() {
    let line = crate::sc::line;
    let mut wrong = Vec::new();
    for (turn, r, way, d) in [
        (30.0_f64, 30.0, 1.0, 2.0),
        (30.0, 30.0, -1.0, 5.0),
        (12.0, 100.0, -1.0, 2.0),
        (12.0, 100.0, -1.0, 5.0),
        (12.0, 12.0, -1.0, 5.0),
    ] {
        let a = turn.to_radians();
        let c = [-way * r * fmath::cos(a), 10.0 - way * r * fmath::sin(a)];
        let sweep = way * 6.0 / r;
        let on = |t: f64| {
            [
                c[0] + way * r * fmath::cos(t),
                c[1] + way * r * fmath::sin(t),
            ]
        };
        let far = on(a + sweep);
        let top = far[1] + 3.0;
        let from = if way > 0.0 {
            a
        } else {
            a + core::f64::consts::PI
        };
        let body = extrude_xy(
            vec![
                line([0.0, 0.0], [20.0, 0.0]),
                line([20.0, 0.0], [20.0, top]),
                line([20.0, top], [far[0], top]),
                line([far[0], top], far),
                crate::sc::arc(c, r, from + sweep, -sweep),
                line([0.0, 10.0], [0.0, 0.0]),
            ],
            Vec::new(),
            0.0,
            20.0,
        );
        let ask = BlendAsk {
            edges: vec![edge_at(&body, [0.0, 5.0, 20.0])],
            size: Size::Radius(mm(d)),
            section: Section::Circle,
        };
        let opts = BlendOptions {
            surface_extension: SurfaceExtension::Follow,
            ..BlendOptions::default()
        };
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let what = format!("turn {turn}, arc {r} by {way}, round {d}");
        let made =
            blend_with(&body, &[ask], &opts, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &made.done.body);
        let took = vol(&body) - vol(&made.done.body);
        let (want, meet) = follows(d, (c, r, way));
        if (took - want).abs() > 1e-6 * want {
            wrong.push(format!("{what}: {took} for {want}"));
        }
        let said = &made.done.report.warnings;
        let lost = |w: &Warning| matches!(w.kind, WarningKind::BlendLostContact { .. });
        let unread = |w: &Warning| w.kind == WarningKind::BlendContactsUnread;
        if said.iter().any(lost) || said.iter().any(unread) != (d > meet) {
            wrong.push(format!("{what}: {meet}, told {said:?}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9251`, t2's 1301U: a side turned out by 30 degrees as an arc of 30 ends a round on its tangent plane at the edge's
/// end, as the straight side does: the arc itself lies past the edge's end and off the round. The line on the
/// top is gone from `10 tan 30`, 5.7735, and it is told so; the figures are the integral over the
/// part, the round of 11 kept on the top's far edge.
#[test]
fn a_round_beside_a_side_turned_out_as_an_arc_is_told_of_its_lost_contact() {
    let a = 30.0_f64.to_radians();
    let c = [-30.0 * fmath::cos(a), 10.0 - 30.0 * fmath::sin(a)];
    let far = [
        c[0] + 30.0 * fmath::cos(a + 0.2),
        c[1] + 30.0 * fmath::sin(a + 0.2),
    ];
    let line = crate::sc::line;
    let planes = extrude_xy(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, far[1]]),
            line([10.0, far[1]], far),
            crate::sc::arc(c, 30.0, a + 0.2, -0.2),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        Vec::new(),
        0.0,
        20.0,
    );
    let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
    let k = 1.0 / fmath::tan(a);
    let mut wrong = Vec::new();
    for (on, body) in [("planes", &planes), ("nets", &nets)] {
        let edge = edge_at(body, [0.0, 5.0, 20.0]);
        for d in [5.0, 5.7, 5.8, 9.9, 11.0] {
            let want = if d > 10.0 {
                152.858_925
            } else {
                takes_between(true, d, 10.0, k)
            };
            for proofs in [Proofs::Sample, Proofs::Prove] {
                wrong.extend(missed(
                    on,
                    (body, edge),
                    (true, d, proofs),
                    (want, 10.0 / k),
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9124`: on a part 10 wide whose side turns out by `x = -t (y - 10)`, the ends meet at `10 t`. The figures
/// of the row and of t2's 1299D: a round of 5, 9.9 and 10 at 30 degrees, a chamfer of 6 where the ends meet at 1.9
/// and at 10.8 degrees.
#[test]
fn a_blend_past_where_its_ends_meet_takes_the_figures_of_the_ruling() {
    let tan = |degrees: f64| fmath::tan(degrees.to_radians());
    let mut wrong = Vec::new();
    for (t, round, d, want) in [
        (tan(30.0), true, 5.0, 43.272_190_426),
        (tan(30.0), true, 9.9, 131.923_313_436),
        (tan(30.0), true, 10.0, 133.921_824_290),
        (0.19, false, 6.0, 50.983_333_333),
        (tan(10.8), false, 6.0, 51.163_151_540),
    ] {
        let planes = extrude_xy(
            polygon(&[
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 15.0],
                [-5.0 * t, 15.0],
                [0.0, 10.0],
            ]),
            Vec::new(),
            0.0,
            20.0,
        );
        assert!((takes_between(round, d, 10.0, 1.0 / t) - want).abs() < 1e-7);
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for (on, body) in [("planes", &planes), ("nets", &nets)] {
            let edge = edge_at(body, [0.0, 5.0, 20.0]);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let asked = (round, d, proofs);
                wrong.extend(missed(on, (body, edge), asked, (want, 10.0 * t)));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A part 20 high whose side at x 0, y 0..10, ends square at y 0 and runs on past y 10 along
/// `y = 10 - 5 x`, its outline from the origin to (-1, 15) through `mid`.
fn beside_a_slope(mid: &[[f64; 2]]) -> Brep {
    let mut ring = vec![[0.0, 0.0]];
    ring.extend_from_slice(mid);
    ring.extend_from_slice(&[[-1.0, 15.0], [0.0, 10.0]]);
    extrude_xy(polygon(&ring), Vec::new(), 0.0, 20.0)
}

/// What a chamfer of `d` takes of `body` along the 10 of its top edge at x 0, y 0..10, between y 0 and the
/// plane `y = 10 - 5 x`: the part's share of the section between the two.
fn band_share(body: &Brep, d: f64) -> f64 {
    let band = extrude_xy(
        polygon(&[[0.0, 0.0], [2.0, 0.0], [0.0, 10.0]]),
        Vec::new(),
        0.0,
        20.0,
    );
    let under = behind(
        Point3::new(0.0, 0.0, 20.0 - d),
        Vec3::new(-1.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    vol(body) - vol(&cut(body, &cut(&band, &under)))
}

/// Chamfers the edge at x 0 of `body` by each of `sizes`: its [`band_share`], told past `limit` that its line
/// on the top is gone.
fn band_holds(what: &str, body: &Brep, sizes: &[f64], limit: f64, proofs: Proofs) {
    let edge = edge_at(body, [0.0, 5.0, 20.0]);
    for &d in sizes {
        let want = band_share(body, d);
        let wrong = missed(what, (body, edge), (false, d, proofs), (want, limit));
        assert!(wrong.is_none(), "{wrong:?}");
    }
}

/// Row `PF9124`, t2's 1297L: the plane past the edge's end crosses the other end's 2 in from the side. On a
/// face narrower than that the chamfer ends on the face across it with its contact there, whatever
/// the part does far off: a flange, drilled too.
#[test]
fn a_flange_far_from_the_edge_is_nothing_to_a_chamfer_on_a_narrow_face() {
    let sizes = [2.1, 3.0, 6.0];
    for w in [1.0, 1.5, 1.9] {
        let plain = beside_a_slope(&[[w, 0.0], [w, 15.0]]);
        let flanged = beside_a_slope(&[[w, 0.0], [w, 12.0], [20.0, 12.0], [20.0, 15.0]]);
        for d in sizes {
            // the integral of (d - x) (10 - 5 x) over the face
            let want = 10.0 * d * w - (5.0 + 2.5 * d) * w * w + 5.0 * w * w * w / 3.0;
            let share = band_share(&flanged, d);
            assert!((share - want).abs() < 1e-9, "{w}, {d}: {share} for {want}");
        }
        band_holds("no flange", &plain, &sizes, f64::INFINITY, Proofs::Sample);
        band_holds("flange", &flanged, &sizes, f64::INFINITY, Proofs::Sample);
        if (w - 1.5).abs() < 0.1 {
            band_holds("flange", &flanged, &[3.0], f64::INFINITY, Proofs::Prove);
            let rod = crate::sc::cylinder([15.0, 13.5, -1.0], [0.0, 0.0, 1.0], 0.5, 30.0);
            let drilled = cut(&flanged, &rod);
            band_holds("drilled", &drilled, &[3.0], f64::INFINITY, Proofs::Prove);
        }
    }
}

/// Row `PF9124`: the chamfer is told that its line on the top is gone where the two ends' planes meet inside the
/// material, 2 in from the side. A hole beside that place changes nothing; over a notch there the
/// chamfer ends on the notch; a pocket 1 deep puts the place 1 down, first taken at 3. On nets alike.
#[test]
fn a_hole_or_a_notch_where_the_ends_meet_decides_what_is_told() {
    let wide = beside_a_slope(&[[20.0, 0.0], [20.0, 15.0]]);
    for (what, corner, size, limit) in [
        ("hole", [0.5, 3.0, -1.0], [0.5, 2.0, 30.0], 2.0),
        ("notch", [1.5, -1.0, -1.0], [1.5, 3.0, 30.0], f64::INFINITY),
        ("notch before", [0.8, -1.0, -1.0], [0.4, 2.0, 30.0], 2.0),
        ("pocket", [1.5, -1.0, 19.0], [1.5, 5.0, 30.0], 3.0),
        ("undercut", [1.5, -1.0, -1.0], [1.5, 5.0, 20.0], 2.0),
        // (t2's 1300K: a lip 0.00005 thick on the end's own face still reaches the place)
        ("lip, pocket", [1.5, 0.000_05, 19.0], [1.5, 5.0, 2.0], 2.0),
        ("lip, notch", [1.5, 0.000_05, -1.0], [1.5, 5.0, 30.0], 2.0),
    ] {
        let planes = cut(&wide, &block(corner, size));
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for (on, body) in [("planes", &planes), ("nets", &nets)] {
            let sizes = [1.9, 2.1, 2.9, 3.1, 6.0];
            band_holds(
                &format!("{what}, {on}"),
                body,
                &sizes,
                limit,
                Proofs::Sample,
            );
        }
    }
}

/// [`shelved`]'s shelf at t 0.6 and s 2, ended by the wall `x = to + q y`.
fn short_shelf(to: f64, q: f64) -> Brep {
    let beyond = behind(
        Point3::new(to, 0.0, 0.0),
        Vec3::new(-1.0, q, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let main = block([-30.0, 0.0, 0.0], [90.0, 30.0, 20.0]);
    union(&main, &cut(&shelf([0.0, 0.6], 2.0, to + 6.0, 1.0), &beyond))
}

/// What a chamfer of `d` takes beside [`short_shelf`]: each point (y, z) of the triangle is kept up to the
/// station the shelf's plane leaves it at, or to the wall that ends the shelf, or the foot's end where that wall leans on.
fn takes_short(to: f64, q: f64, d: f64) -> f64 {
    let n = 1500_u32;
    let h = d / f64::from(n);
    let half = h / 3.0;
    let kept = |y: f64, z: f64| ((z + 2.0 * y) / 0.6).min(to).min(to + q * y);
    let mut sum = 0.0;
    for i in 0..n {
        for j in 0..n - i {
            let (y, z) = (f64::from(i) * h, f64::from(j) * h);
            // the square's two triangles, each by its centroid
            sum += 0.5 * (60.0 - kept(y + half, z + half));
            if i + j + 1 < n {
                sum += 0.5 * (60.0 - kept(y + 2.0 * half, z + 2.0 * half));
            }
        }
    }
    sum * h * h
}

/// Row `PF9065`: the shelf's edge on the bottom leaves the picked edge's line by 16.7 degrees, so the end is cut on
/// the shelf's own face, and the plane of that face still crossed the section past the shelf's end: 900 for 906.48
/// at 6 beside a shelf to 14. Either side of the size where the plane first reaches past it, on planes and nets.
#[test]
fn an_end_on_a_short_shelf_s_own_face_stops_where_the_shelf_does() {
    let mut wrong = Vec::new();
    for (to, q, sizes) in [
        (5.0, 0.0, vec![1.5, 1.500_001, 1.6, 2.0, 2.9]),
        (14.0, 0.0, vec![4.2, 4.200_001, 4.5, 6.0, 8.0]),
        (14.0, 0.5, vec![4.0, 4.5, 6.0]),
        (14.0, -0.5, vec![3.0, 4.0, 6.0]),
    ] {
        let planes = short_shelf(to, q);
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for (on, body) in [("planes", &planes), ("nets", &nets)] {
            let edge = [edge_at(body, [50.0, 0.0, 0.0])];
            for &d in &sizes {
                let mut asks = vec![("chamfer", chamfer(body, &edge, d), takes_short(to, q, d))];
                if q == 0.0 {
                    let want = round_takes(0.6, 2.0, to, d);
                    asks.push(("round", round(body, &edge, d), want));
                }
                for (kind, got, want) in asks {
                    let what = format!("to {to} q {q} on {on}, {kind} {d}");
                    match got {
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                        Ok(out) => {
                            sound(&what, &out);
                            let got = vol(body) - vol(&out);
                            if (got - want).abs() >= 1e-3 {
                                wrong.push(format!("{what}: takes {got}, not {want}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The points either side of the shelf's end, chamfered by 6.
#[test]
fn nothing_is_kept_past_a_short_shelf_s_end() {
    let body = short_shelf(14.0, 0.0);
    let out = cut_by(&body, 1.0, 6.0).unwrap();
    assert_eq!(classify(&out, [13.5, 5.8, 0.1]), Where::Inside);
    assert_eq!(classify(&out, [14.5, 5.8, 0.1]), Where::Outside);
}

/// A window through a plate 10 thick, its sides leaning in by 0.02 for each 1 down and two of them skew: a chamfer
/// of one rim edge ends on the skew sides' planes, though they run out at the plate's bottom after 0.2
/// of the edge. The triangle times the length between the planes at its centroid.
#[test]
fn a_leaning_window_s_side_carries_its_plane_on_past_the_plate() {
    let (lean, l, h) = (0.02, 15.0, 12.0);
    let sides = |skew: f64| {
        [
            (Point3::new(0.0, -h, 10.0), Vec3::new(0.0, 1.0, lean)),
            (Point3::new(0.0, h, 10.0), Vec3::new(0.0, -1.0, lean)),
            (Point3::new(-l, 0.0, 10.0), Vec3::new(1.0, -skew, lean)),
            (Point3::new(l, 0.0, 10.0), Vec3::new(-1.0, skew, lean)),
        ]
    };
    for skew in [-0.8, 0.3] {
        let whole = block([-50.0, -50.0, -5.0], [100.0, 100.0, 20.0]);
        let hole = sides(skew).iter().fold(whole, |b, &(at, into)| {
            common(&b, &behind(at, -into, Vec3::new(into.y, -into.x, 0.0)))
        });
        let body = cut(&block([-60.0, -60.0, 0.0], [120.0, 120.0, 10.0]), &hole);
        let edge = [edge_at(&body, [-h * skew, -h, 10.0])];
        for d in [0.5, 2.0, 5.0] {
            let what = format!("skew {skew} by {d}");
            let out = chamfer(&body, &edge, d).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&what, &out);
            let down = d / (1.0 + lean * lean).sqrt();
            let want = 0.5 * d * down * (2.0 * l - 2.0 * lean * down / 3.0);
            let got = vol(&body) - vol(&out);
            assert!((got - want).abs() < 1e-6, "{what}: takes {got}, not {want}");
        }
    }
}

/// What a chamfer of 12 and one of 6 take beside a shelf on `z = 0.6 x - 2 y`, on its side of a block `high` up and
/// ended by the wall x = `to` where that leaves any of it.
fn beside_shelf_up_to(high: f64, to: f64) -> [f64; 2] {
    let under = behind(
        Point3::ORIGIN,
        Vec3::new(-0.6, 2.0, 1.0),
        Vec3::new(1.0, 0.0, 0.6),
    );
    let ledge = cut(&block([-30.0, -5.0, 0.0], [to + 30.0, 5.0, high]), &under);
    let body = union(&block([-30.0, 0.0, 0.0], [90.0, 30.0, high]), &ledge);
    let edge = [edge_at(&body, [58.0, 0.0, 0.0])];
    [12.0, 6.0].map(|d| {
        let what = format!("{high} high, shelf to {to}, by {d}");
        let out = chamfer(&body, &edge, d).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &out);
        vol(&body) - vol(&out)
    })
}

/// Row `PF9696`: the shelf's foot runs out at the block's top, 20 up at x = 33.3, with no wall facing along the
/// edge there. The shelf's plane closes the blend, up to x = 40 at the size 12: 2880 and 1440. A stop
/// at the foot's end would take 2888.8889 and 1440.1958.
#[test]
fn a_shelf_that_runs_out_at_the_part_s_top_carries_its_plane_on() {
    let planes = shelved(0.6, 2.0, 40.0, 1.0);
    let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
    for (on, body) in [("planes", &planes), ("nets", &nets)] {
        let edge = [edge_at(body, [58.0, 0.0, 0.0])];
        for (kind, got, want) in [
            ("chamfer", chamfer(body, &edge, 12.0), 2880.0),
            ("round", round(body, &edge, 12.0), 1440.0),
        ] {
            let out = got.unwrap_or_else(|e| panic!("{kind} on {on}: {e:?}"));
            sound(kind, &out);
            let got = vol(body) - vol(&out);
            assert!(
                (got - want).abs() < 1e-3,
                "{kind} on {on}: takes {got}, not {want}"
            );
        }
    }
}

/// Row `PF9696`: why no foot's end stops a blend by itself. A side turned from the edge by 0.18 whose foot runs
/// straight up ends a chamfer of 5 on its plane, a plain mitre; leaned by 0.01 over the 20 of the block it takes all but
/// the same, where a stop at the foot's end would take 749.875.
#[test]
fn a_slight_lean_leaves_a_mitre_a_mitre() {
    for lean in [0.0, 0.01] {
        let body = bent(0.18, lean);
        let out = chamfer(&body, &[edge_at(&body, [50.0, 0.0, 0.0])], 5.0).unwrap();
        sound("leaned", &out);
        // the triangle over the stations off the plane, whose mean is at its centroid
        let centroid = 5.0 / 3.0;
        let want = 12.5 * (60.0 - centroid / 0.18 - lean * centroid / 20.0);
        let got = vol(&body) - vol(&out);
        assert!(
            (got - want).abs() < 1e-6,
            "lean {lean}: takes {got}, not {want}"
        );
    }
}

/// Row `PF9696`: either side of where the wall that ends the shelf is gone. In a block 14 high the foot runs out at x =
/// 23.3333. A shelf to `to` short of that has a wall there, whose plane carried on cuts the section, though
/// the wall starts above it: a chamfer of 12 takes `(24 - 0.6 to)^3 / 7.2` more than the shelf's plane alone, 2880.
/// Past it no wall is left and nothing is taken more, a step of 138.88889. A chamfer of 6 leaves the plane at x = 20 and
/// meets neither.
#[test]
fn a_shelf_s_end_wall_counts_down_to_its_last_sliver() {
    for (to, ends) in [(23.1, true), (23.3, true), (23.4, false), (28.0, false)] {
        let past = 24.0 - 0.6 * to;
        let more = if ends { past * past * past / 7.2 } else { 0.0 };
        let [deep, shallow] = beside_shelf_up_to(14.0, to);
        assert!(
            (deep - 2880.0 - more).abs() < 1e-6,
            "to {to}: {deep}, {more} more"
        );
        assert!((shallow - 900.0).abs() < 1e-6, "to {to}, by 6: {shallow}");
    }
}
