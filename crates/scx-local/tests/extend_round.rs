// Written for solidcorex. Apache-2.0.
//! The room round the turn of a sheet cut into faces (row PF11396): the sheet that goes round by
//! `a` leaves `2 pi - a`, whatever its faces. One side moved out may take all of it, two sides
//! half each. Past it the extension lies on the sheet and is refused, `Wraps`, as the same sheet
//! of one face is. Areas are the turn's share of the whole.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, EdgeId};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    Measure, extend_sheet, remove_faces,
};
use scx_make::{Bound, face};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

use crate::common::{class, doc, edge_through, mm, rel, total_area, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The part of `s` over the angles `u` and the heights (or tube angles, or latitudes) `v`.
fn part(s: &Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let at = |a: f64, b: f64| match s {
        Surface::Cylinder(k) => Point2::new(a * k.radius().mm(), b),
        Surface::Cone(k) => k.from_step(Point2::new(a, b)),
        Surface::Sphere(k) => k.from_step(Point2::new(a, b)),
        Surface::Torus(k) => k.from_step(Point2::new(a, b)),
        _ => panic!("not a kind of these tests"),
    };
    let (lo, hi) = (at(u[0], v[0]), at(u[1], v[1]));
    let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    face(s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn sewn(parts: &[Brep]) -> Brep {
    let refs: Vec<&Brep> = parts.iter().collect();
    stitch(&refs, Want::Sheets, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .done
        .body
}

fn grown(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    measure: Measure,
    proofs: Proofs,
) -> Result<Done<Extended>, LocalError> {
    let (doc, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    extend_sheet(b, edges, mm(d), Continuation::Natural, measure, &mut cx)
}

/// `b` grown past `edges` by `d` is refused as wrapping, under both proofs.
#[track_caller]
fn wraps(b: &Brep, edges: &[EdgeId], d: f64, measure: Measure) {
    for proofs in BOTH {
        let got = grown(b, edges, d, measure, proofs);
        assert!(
            matches!(
                got,
                Err(LocalError::Refused(LocalRefusal::Extend(
                    ExtendRefusal::Wraps(_)
                )))
            ),
            "{d}: {:?}",
            got.map(|x| total_area(&x.body))
        );
    }
}

/// `b` grown past `edges` by `d` is not refused as wrapping, whatever becomes of it.
#[track_caller]
fn clears(b: &Brep, edges: &[EdgeId], d: f64, measure: Measure) {
    for proofs in BOTH {
        let got = grown(b, edges, d, measure, proofs);
        assert!(
            !matches!(
                got,
                Err(
                    LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::Wraps(_)))
                        | LocalError::Unsupported(LocalCause::Extend(
                            ExtendUnsupported::RunBackUndecided(_)
                        ))
                )
            ),
            "{d} {proofs:?}"
        );
    }
}

/// `b` grown past `edges` by `d` is a clean sheet of area `want` and as many faces.
#[track_caller]
fn grows(b: &Brep, edges: &[EdgeId], d: f64, measure: Measure, want: f64) {
    for proofs in BOTH {
        let out = grown(b, edges, d, measure, proofs).unwrap().body;
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-11, "{d}: {got}, not {want}");
        assert_eq!(class(&out), Class::Sheet);
        assert_eq!(out.faces().len(), b.faces().len());
    }
}

const R: f64 = 7.0;
const H: f64 = 12.0;

fn tube(leaning: bool) -> Surface {
    let frame = if leaning {
        Frame::new(
            Point3::new(30.0, -20.0, 5.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(0.7, 0.6, 0.1),
        )
        .unwrap()
    } else {
        Frame::WORLD
    };
    Surface::Cylinder(Cylinder::new(frame, mm(R), Sense::Forward).unwrap())
}

/// The point of `s` at angle `a` and height `h`.
fn on(s: &Surface, a: f64, h: f64) -> [f64; 3] {
    let Surface::Cylinder(k) = s else {
        panic!("a tube")
    };
    let f = k.frame();
    let p = f.origin()
        + f.x().as_vec() * (R * fmath::cos(a))
        + f.y().as_vec() * (R * fmath::sin(a))
        + f.z().as_vec() * h;
    [p.x, p.y, p.z]
}

/// A tube round by `n` quarters, whole and cut into its quarters: one side by a hair under and
/// over the room, both by half of it, exactly the room, and by far more.
#[test]
fn a_tube_of_quarters_grows_to_a_turn_and_no_further() {
    for s in [tube(false), tube(true)] {
        for n in 1..4_u32 {
            let end = f64::from(n) * 0.5 * PI;
            let quarters: Vec<Brep> = (0..n)
                .map(|i| {
                    let a = f64::from(i) * 0.5 * PI;
                    part(&s, [a, a + 0.5 * PI], [0.0, H])
                })
                .collect();
            let room = (2.0 * PI - end) * R;
            for b in [part(&s, [0.0, end], [0.0, H]), sewn(&quarters)] {
                let one = [edge_through(&b, on(&s, 0.0, 5.0))];
                let two = [one[0], edge_through(&b, on(&s, end, 5.0))];
                for m in [Measure::AllAlong, Measure::AtMiddle] {
                    for (edges, k) in [(&one[..], 1.0), (&two[..], 2.0)] {
                        for d in [0.3 * room / k, (room - 1e-3) / k] {
                            grows(&b, edges, d, m, (end * R + k * d) * H);
                        }
                        for d in [room / k, (room + 1e-3) / k, 1.3 * room / k] {
                            wraps(&b, edges, d, m);
                        }
                    }
                }
            }
        }
    }
}

/// Four faces, two round and two high; and three, the far side of one row only: that row leaves
/// the room, the other is open further round.
#[test]
fn a_tube_cut_in_height_too_grows_to_a_turn_and_no_further() {
    let s = tube(false);
    let quarter = |i: f64, v: [f64; 2]| part(&s, [i * 0.5 * PI, (i + 1.0) * 0.5 * PI], v);
    let (low, high) = ([0.0, 5.0], [5.0, H]);
    let four = sewn(&[
        quarter(0.0, low),
        quarter(1.0, low),
        quarter(0.0, high),
        quarter(1.0, high),
    ]);
    let three = sewn(&[quarter(0.0, low), quarter(1.0, low), quarter(0.0, high)]);
    for (b, area) in [(&four, PI * R * H), (&three, 0.5 * PI * R * (H + 5.0))] {
        let side = [2.0, 9.0].map(|h| edge_through(b, on(&s, 0.0, h)));
        grows(b, &side, 21.0, Measure::AllAlong, area + 21.0 * H);
        wraps(b, &side, 23.0, Measure::AllAlong);
    }
}

/// Two quarters with a flat flange sewn along the far side: the tube still ends there.
#[test]
fn a_tube_with_a_flange_grows_to_the_flange_and_no_further() {
    let s = tube(false);
    let flange = {
        let f = Frame::new(
            Point3::new(-R, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = [[0.0, 0.0], [3.0, 0.0], [3.0, H], [0.0, H]].map(Point2::from);
        let ring = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        let r = Region::new(ring, vec![], doc().resolution()).unwrap();
        scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let b = sewn(&[
        part(&s, [0.0, 0.5 * PI], [0.0, H]),
        part(&s, [0.5 * PI, PI], [0.0, H]),
        flange,
    ]);
    let e = [edge_through(&b, on(&s, 0.0, 5.0))];
    grows(&b, &e, 21.0, Measure::AllAlong, (PI * R + 21.0 + 3.0) * H);
    wraps(&b, &e, 23.0, Measure::AllAlong);
}

/// A far side that leans: an arc of an ellipse, on a plane tilted about x, from angle `pi` at the
/// bottom to `pi - 0.6` at the top. The near side meets it first at the bottom, `pi R` away.
#[test]
fn a_tube_with_a_leaning_far_side_grows_to_its_nearest_point() {
    let s = tube(false);
    let lean = fmath::sin(0.6);
    let far = with_cx(|cx| {
        let rod = scx_make::cylinder(&Frame::WORLD, mm(R), mm(H), cx)
            .unwrap()
            .body;
        // x below 0, y above the plane through the x axis that reaches R sin 0.6 at the top
        let up = Vec3::new(0.0, R * lean, H);
        let f = Frame::new(Point3::ORIGIN, up, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        // f's y is up x (-x): on the side of -y
        let f = Frame::new(
            f.origin() - f.y().as_vec() * 40.0 - f.z().as_vec() * 40.0,
            up,
            f.x().as_vec(),
        );
        let f = f.unwrap();
        let wedge = [
            f,
            Frame::new(f.origin() + f.y().as_vec() * 40.0, up, f.x().as_vec()).unwrap(),
        ]
        .map(|f| {
            scx_make::block(&f, [40.0, 40.0, 90.0].map(mm), cx)
                .unwrap()
                .body
        });
        let quarter = wedge
            .iter()
            .map(|w| boolean(&rod, w, BooleanOp::Intersect, cx).unwrap().body)
            .find(|q| q.bounding_box().unwrap().max().y > 0.9 * R)
            .unwrap();
        let others: Vec<_> = quarter
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        remove_faces(&quarter, &others, cx).unwrap().done.body
    });
    let b = sewn(&[part(&s, [0.0, 0.5 * PI], [0.0, H]), far]);
    assert_eq!(b.faces().len(), 2);
    let e = [edge_through(&b, on(&s, 0.0, 5.0))];
    let area = (PI - 0.6 + (1.0 - fmath::cos(0.6)) / lean) * R * H;
    for d in [10.0, 21.9] {
        grows(&b, &e, d, Measure::AllAlong, area + d * H);
    }
    // past pi R = 21.99 at the bottom, short of the top's 26.19
    for d in [22.1, 25.0, 30.0] {
        wraps(&b, &e, d, Measure::AllAlong);
    }
}

/// Half a cone, a ball's band and a ring's tube, of two faces round the axis each, at the middle:
/// the length across there is the room's angle times the radius there.
#[test]
fn a_cone_a_ball_and_a_ring_of_two_faces_grow_to_a_turn_and_no_further() {
    let f = Frame::WORLD;
    let cone = Surface::Cone(Cone::new(f, mm(R), 0.2, Sense::Forward).unwrap());
    let ball = Surface::Sphere(Sphere::new(f, mm(R), Sense::Forward).unwrap());
    let ring = Surface::Torus(Torus::new(f, mm(R), mm(2.0), Sense::Forward).unwrap());
    let (t, half) = (fmath::tan(0.2), 0.4);
    // each: its heights' range, the middle's radius and height, the area per radian
    let mid = R + 0.5 * H * t;
    let cases = [
        (&cone, [0.0, H], [mid, 0.5 * H], mid * H / fmath::cos(0.2)),
        (
            &ball,
            [-half, half],
            [R, 0.0],
            2.0 * R * R * fmath::sin(half),
        ),
        (
            &ring,
            [-half, half],
            [R + 2.0, 0.0],
            2.0 * (2.0 * half * R + 4.0 * fmath::sin(half)),
        ),
    ];
    for (s, v, [rho, h], per) in cases {
        let b = sewn(&[part(s, [0.0, 0.5 * PI], v), part(s, [0.5 * PI, PI], v)]);
        let one = [edge_through(&b, [rho, 0.0, h])];
        let two = [one[0], edge_through(&b, [-rho, 0.0, h])];
        for (edges, k) in [(&one[..], 1.0), (&two[..], 2.0)] {
            for turn in [1.0, PI - 1e-3] {
                let d = turn * rho / k;
                grows(&b, edges, d, Measure::AtMiddle, per * (PI + turn));
            }
            for turn in [PI, PI + 1e-3, 4.0] {
                wraps(&b, edges, turn * rho / k, Measure::AtMiddle);
            }
        }
    }
}

/// `s` over the angles `u` and `v`, its angles split into `n` faces a quarter turn or less wide.
fn cut_round(s: &Surface, u: [f64; 2], v: [f64; 2], n: u32) -> Brep {
    let step = (u[1] - u[0]) / f64::from(n);
    let parts: Vec<Brep> = (0..n)
        .map(|i| {
            let a = u[0] + f64::from(i) * step;
            part(s, [a, a + step], v)
        })
        .collect();
    if n == 1 {
        parts[0].clone()
    } else {
        sewn(&parts)
    }
}

/// A band by a ball's pole and one near the rim of a nearly flat cone: along the axis they have
/// next to no height, along the meridian 0.02. The far side in one edge and in two.
#[test]
fn a_band_by_a_pole_grows_to_a_turn_and_no_further() {
    let f = Frame::WORLD;
    let ball = Surface::Sphere(Sphere::new(f, mm(100.0), Sense::Forward).unwrap());
    let flat = 0.5 * PI - 1e-4;
    let cone = Surface::Cone(Cone::new(f, mm(0.03), flat, Sense::Forward).unwrap());
    let (lo, hi) = (0.5 * PI - 4e-4, 0.5 * PI - 2e-4);
    let mid = 0.5 * (lo + hi);
    let cases = [
        // its middle's radius and height, and the area per radian
        (
            &ball,
            [lo, hi],
            [100.0 * fmath::cos(mid), 100.0 * fmath::sin(mid)],
            1e4 * (fmath::sin(hi) - fmath::sin(lo)),
        ),
        (
            &cone,
            [0.0, 0.02],
            [0.03 + 0.01 * fmath::sin(flat), 0.01 * fmath::cos(flat)],
            0.02 * (0.03 + 0.01 * fmath::sin(flat)),
        ),
    ];
    for (k, (s, v, [rho, h], per)) in cases.into_iter().enumerate() {
        let v = if k == 1 {
            [v[0], v[1] * fmath::cos(flat)]
        } else {
            v
        };
        let half = 0.5 * (v[0] + v[1]);
        let whole = cut_round(s, [0.0, PI], v, 2);
        let split = sewn(&[
            part(s, [0.0, 0.5 * PI], v),
            part(s, [0.5 * PI, PI], [v[0], half]),
            part(s, [0.5 * PI, PI], [half, v[1]]),
        ]);
        for b in [&whole, &split] {
            let e = [edge_through(b, [rho, 0.0, h])];
            for turn in [1.0, 3.0] {
                for proofs in BOTH {
                    let out = grown(b, &e, turn * rho, Measure::AtMiddle, proofs).unwrap();
                    let got = total_area(&out.body);
                    assert!(rel(got, per * (PI + turn)) < 1e-6, "{k} {turn}: {got}");
                }
            }
            for turn in [PI, 3.25, 5.0] {
                wraps(b, &e, turn * rho, Measure::AtMiddle);
            }
        }
    }
}

/// Two meridians of a ring over the tube's outside, top and inside: nearest each other on the
/// inside, at radius 8, not at an end or the middle, whose radii are 12, 9 and 9.
#[test]
fn a_ring_is_asked_where_its_inside_is_narrowest() {
    let ring = Surface::Torus(Torus::new(Frame::WORLD, mm(10.0), mm(2.0), Sense::Forward).unwrap());
    let v = [0.0, 4.0 / 3.0 * PI];
    let b = cut_round(&ring, [0.0, PI], v, 2);
    let mid = 2.0 / 3.0 * PI;
    let rho = 10.0 + 2.0 * fmath::cos(mid);
    let e = [edge_through(&b, [rho, 0.0, 2.0 * fmath::sin(mid)])];
    // the default section tolerance is 2e-5: left at the inside is 8 / 8.5 of it, then 8 / 7
    wraps(&b, &e, (PI - 2e-5 / 8.5) * rho, Measure::AtMiddle);
    for proofs in BOTH {
        grown(&b, &e, (PI - 2e-5 / 7.0) * rho, Measure::AtMiddle, proofs).unwrap();
    }
}

/// What is left of the turn, up to one section tolerance (2e-5 by default), is no room, for one
/// face as for two.
#[test]
fn one_section_tolerance_is_no_room_for_one_face_or_two() {
    let s = tube(false);
    for n in [1, 2] {
        let b = cut_round(&s, [0.0, PI], [0.0, H], n);
        let one = [edge_through(&b, on(&s, 0.0, 5.0))];
        let two = [one[0], edge_through(&b, on(&s, PI, 5.0))];
        // The chord between the new ends is short even when both ends
        // grew outward. It is the remaining arc that limits the growth.
        for (edges, k) in [(&one[..], 1.0), (&two[..], 2.0)] {
            for left in [1e-6, 1.5e-5] {
                wraps(&b, edges, (PI * R - left) / k, Measure::AllAlong);
            }
            for left in [2.5e-5, 1e-3] {
                let d = PI * R - left;
                grows(&b, edges, d / k, Measure::AllAlong, (PI * R + d) * H);
            }
        }
    }
}

/// The read of the faces round a turned edge is paid for and can be stopped: the least grant that
/// lets a tube of narrow faces grow rises with the faces, and every shorter one is out of budget.
/// The far side, the last edge met, is met.
#[test]
fn the_faces_round_a_turned_edge_are_paid_for() {
    let s = tube(false);
    let doc = doc();
    let run = |b: &Brep, d: f64, limit: u64, stopped: bool| {
        let e = [edge_through(b, on(&s, 0.0, 5.0))];
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        extend_sheet(
            b,
            &e,
            mm(d),
            Continuation::Natural,
            Measure::AllAlong,
            &mut cx,
        )
        .map(|_| ())
    };
    let [few, many] = [8, 64].map(|n| cut_round(&s, [0.0, PI], [0.0, H], n));
    let least = |b: &Brep| {
        let (mut short, mut enough) = (0, 1 << 24);
        run(b, 1.0, enough, false).unwrap();
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            match run(b, 1.0, mid, false) {
                Ok(()) => enough = mid,
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{mid}: {e:?}");
                    short = mid;
                }
            }
        }
        enough
    };
    // a face more is four uses, their fins and three edges
    let [few, all] = [&few, &many].map(least);
    assert!(all >= few + 56 * 8, "{few} {all}");
    assert!(matches!(
        run(&many, PI * R + 0.1, u64::MAX, false),
        Err(LocalError::Refused(LocalRefusal::Extend(
            ExtendRefusal::Wraps(_)
        )))
    ));
    assert!(matches!(
        run(&many, 1.0, u64::MAX, true),
        Err(LocalError::Stopped)
    ));
}

/// A cone that runs the other way along its frame's axis, and one that narrows along it: two
/// quarters grow to a turn and no further, at the least radius of the ruling they share.
#[test]
fn a_mirrored_cone_grows_to_a_turn_and_no_further() {
    for sense in [Sense::Forward, Sense::Reversed] {
        for half in [0.25 * PI, -0.25 * PI] {
            let k = Cone::new(Frame::WORLD, mm(10.0), half, sense).unwrap();
            let s = Surface::Cone(k);
            let b = cut_round(&s, [0.0, PI], [0.0, 2.0], 2);
            let mid = s.point(k.from_step(Point2::new(0.0, 1.0)));
            let e = [edge_through(&b, [mid.x, mid.y, mid.z])];
            let rho = mid.x;
            let area = |turn: f64| (PI + turn) * rho * 2.0 * core::f64::consts::SQRT_2;
            grows(&b, &e, 3.0 * rho, Measure::AtMiddle, area(3.0));
            for turn in [PI, 3.25, 5.0] {
                wraps(&b, &e, turn * rho, Measure::AtMiddle);
            }
        }
    }
}

/// Half a tube 6e-5 high whose far side is one edge, or four of 1.5e-5, each no longer than a
/// section tolerance; and grown from the side cut into four. Each is the same side in the way.
#[test]
fn a_side_cut_into_short_edges_is_in_the_way_as_one() {
    let s = tube(false);
    let step = 1.5e-5;
    let high = [0.0, 4.0 * step];
    let rows: Vec<Brep> = (0..4_u32)
        .map(|i| {
            let v = f64::from(i) * step;
            part(&s, [0.5 * PI, PI], [v, v + step])
        })
        .collect();
    let near = part(&s, [0.0, 0.5 * PI], high);
    let whole = cut_round(&s, [0.0, PI], high, 2);
    let split = sewn(&[vec![near], rows].concat());
    let on_side = |b: &Brep, a: f64| -> Vec<EdgeId> {
        let p = on(&s, a, 0.0);
        let on_it = |q: Point3| fmath::hypot(q.x - p[0], q.y - p[1]) < 1e-6;
        b.edges()
            .filter(|e| on_it(e.start().point()) && on_it(e.end().point()))
            .map(scx_brep::Edge::id)
            .collect()
    };
    assert_eq!([0.0, PI].map(|a| on_side(&whole, a).len()), [1, 1]);
    assert_eq!([0.0, PI].map(|a| on_side(&split, a).len()), [1, 4]);
    for (b, a) in [(&whole, 0.0), (&split, 0.0), (&whole, PI), (&split, PI)] {
        for d in [3.25 * R, 5.0 * R] {
            wraps(b, &on_side(b, a), d, Measure::AllAlong);
        }
    }
}

/// A long face with as many neighbours as it has edges on one side, each on the same tube read
/// from another base, so that only the boxes tell: its own outline is read once, and the least
/// grant grows with the neighbours, not with their square.
#[test]
fn a_long_faces_box_is_paid_for_once() {
    let least = |n: u32| {
        let up = |z: f64| {
            let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            Surface::Cylinder(Cylinder::new(f, mm(R), Sense::Forward).unwrap())
        };
        let mut parts = vec![part(&up(0.0), [0.0, PI], [0.0, 1.0])];
        parts.extend((0..n).map(|i| {
            let step = PI / f64::from(n);
            let a = f64::from(i) * step;
            part(&up(-1.0), [a, a + step], [2.0, 3.0])
        }));
        let b = sewn(&parts);
        let e = [edge_through(&b, on(&up(0.0), 0.0, 0.5))];
        let doc = doc();
        let runs = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = extend_sheet(
                &b,
                &e,
                mm(1.0),
                Continuation::Natural,
                Measure::AllAlong,
                &mut cx,
            );
            !matches!(got, Err(e) if e.kind() == ErrorKind::Exhausted)
        };
        let (mut short, mut enough) = (0, 1_u64 << 26);
        assert!(runs(enough));
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            if runs(mid) {
                enough = mid;
            } else {
                short = mid;
            }
        }
        enough
    };
    let [one, two, four] = [16, 32, 64].map(least);
    assert!(two > one && four > two, "{one} {two} {four}");
    // twice the neighbours, twice what they cost more: four times it if each read the long face
    let (first, second) = (two - one, four - two);
    assert!(10 * second < 25 * first, "{one} {two} {four}");
}

/// Two quarters of a cone 0.001 wide at one end and 6e-5 long, the far ruling whole and in four
/// edges of 1.5e-5: with 0.0199 rad left, 1.99e-5 at the narrow end, neither has room, though
/// beside three of the four there is more than a section tolerance. With 0.021 both have.
#[test]
fn a_cones_far_ruling_in_short_edges_leaves_the_same_room() {
    let k = Cone::new(Frame::WORLD, mm(0.001), 0.25 * PI, Sense::Forward).unwrap();
    let s = Surface::Cone(k);
    let long = 6e-5 * core::f64::consts::FRAC_1_SQRT_2;
    let near = part(&s, [0.0, 0.5 * PI], [0.0, long]);
    let far = |v: [f64; 2]| part(&s, [0.5 * PI, PI], v);
    let rows: Vec<Brep> = (0..4_u32)
        .map(|i| far([f64::from(i), f64::from(i + 1)].map(|i| 0.25 * i * long)))
        .collect();
    let whole = sewn(&[near.clone(), far([0.0, long])]);
    let split = sewn(&[vec![near], rows].concat());
    let rho = 0.001 + 0.5 * long;
    for (b, sides) in [(&whole, 1), (&split, 4)] {
        let on_far = b.edges().filter(|e| {
            let far = |p: Point3| p.x < -9e-4 && p.y.abs() < 1e-9;
            far(e.start().point()) && far(e.end().point())
        });
        assert_eq!(on_far.count(), sides);
        let e = [edge_through(b, [rho, 0.0, 0.5 * long])];
        wraps(b, &e, rho * (PI - 0.0199), Measure::AtMiddle);
        clears(b, &e, rho * (PI - 0.021), Measure::AtMiddle);
    }
}

/// Two quarters of a cone 1.9e-5 wide at its narrow end, under a section tolerance but no apex: with
/// 0.8 rad left there are 1.52e-5 there, none, the far ruling whole or cut 3e-5 along. With 1.2 rad
/// both have room.
#[test]
fn a_cone_narrower_than_a_tolerance_is_asked_where_it_is_narrowest() {
    let (sin, long) = (0.1, 1e-3);
    let half = fmath::asin(sin);
    let k = Cone::new(Frame::WORLD, mm(1.9e-5), half, Sense::Forward).unwrap();
    let s = Surface::Cone(k);
    let up = |along: f64| along * fmath::cos(half);
    let near = part(&s, [0.0, 0.5 * PI], [0.0, up(long)]);
    let far = |a: f64, b: f64| part(&s, [0.5 * PI, PI], [up(a), up(b)]);
    let whole = sewn(&[near.clone(), far(0.0, long)]);
    let split = sewn(&[near, far(0.0, 3e-5), far(3e-5, long)]);
    let rho = 1.9e-5 + 0.5 * long * sin;
    for (b, faces) in [(&whole, 2), (&split, 3)] {
        assert_eq!(b.faces().len(), faces);
        let e = [edge_through(b, [rho, 0.0, up(0.5 * long)])];
        wraps(b, &e, rho * (PI - 0.8), Measure::AtMiddle);
        clears(b, &e, rho * (PI - 1.2), Measure::AtMiddle);
    }
}

/// Half a cone up to its apex and a quarter ball up to its pole, two faces each: their meridians end
/// in one vertex on the axis, which leaves them all the room there is where they are widest.
#[test]
fn sides_that_meet_on_the_axis_have_the_room_beside_it() {
    let cone = Cone::new(Frame::WORLD, mm(10.0), 0.25 * PI, Sense::Forward).unwrap();
    let ball = Sphere::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap();
    let mid = 10.0 * fmath::cos(0.25 * PI);
    let cases = [
        (Surface::Cone(cone), [-10.0, 0.0], [5.0, -5.0]),
        (Surface::Sphere(ball), [0.0, 0.5 * PI], [mid, mid]),
    ];
    for (s, v, [rho, h]) in cases {
        let b = sewn(&[part(&s, [0.0, 0.5 * PI], v), part(&s, [0.5 * PI, PI], v)]);
        let e = [edge_through(&b, [rho, 0.0, h])];
        for turn in [1.0, PI - 0.8, PI - 1e-3] {
            clears(&b, &e, rho * turn, Measure::AtMiddle);
        }
        for turn in [PI, PI + 0.1] {
            wraps(&b, &e, rho * turn, Measure::AtMiddle);
        }
    }
}

/// Two quarters of a ball from a pole over the equator to 0.01 off the axis: the pole they share
/// says nothing of the rim, where 0.0015 rad leaves 1.5e-5 and 0.0025 rad leaves room. From pole
/// to pole both have it.
#[test]
fn a_shared_pole_says_nothing_of_the_other_rim() {
    let ball = Sphere::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap();
    let (s, pole, rim) = (Surface::Sphere(ball), 0.5 * PI, fmath::acos(0.001));
    let cases = [
        ([-pole, rim], true),
        ([-rim, pole], true),
        ([-pole, pole], false),
    ];
    for (v, narrow) in cases {
        let b = sewn(&[part(&s, [0.0, 0.5 * PI], v), part(&s, [0.5 * PI, PI], v)]);
        let mid = 0.5 * (v[0] + v[1]);
        let rho = 10.0 * fmath::cos(mid);
        let e = [edge_through(&b, [rho, 0.0, 10.0 * fmath::sin(mid)])];
        let short = rho * (PI - 0.0015);
        if narrow {
            wraps(&b, &e, short, Measure::AtMiddle);
        } else {
            clears(&b, &e, short, Measure::AtMiddle);
        }
        clears(&b, &e, rho * (PI - 0.0025), Measure::AtMiddle);
        wraps(&b, &e, rho * PI, Measure::AtMiddle);
    }
}

/// The parts of a ring of radii 10 and 2 over each of `v` round the tube, all over the angles `u`
/// about the axis.
fn tube_parts(u: [f64; 2], v: &[f64]) -> Brep {
    let ring = Surface::Torus(Torus::new(Frame::WORLD, mm(10.0), mm(2.0), Sense::Forward).unwrap());
    let parts: Vec<Brep> = v.windows(2).map(|w| part(&ring, u, [w[0], w[1]])).collect();
    if let [one] = &parts[..] {
        one.clone()
    } else {
        sewn(&parts)
    }
}

/// The area of the ring of radii 10 and 2 over the angle `u` about the axis and from `a` to `b`
/// round the tube.
fn tube_area(u: f64, a: f64, b: f64) -> f64 {
    2.0 * u * (10.0 * (b - a) + 2.0 * (fmath::sin(b) - fmath::sin(a)))
}

/// A ring grown round its own tube (row PF11469), the edge a parallel: half the tube in one, two
/// and three faces, a quarter about the axis and all the way round it. One side by up to the tube's
/// other half, both by up to a quarter, and no further, the limit as elsewhere.
#[test]
fn a_ring_grown_round_its_tube_grows_to_its_turn_and_no_further() {
    for u in [0.5 * PI, 2.0 * PI] {
        for v in [&[0.0, PI][..], &[0.0, 0.5 * PI, PI], &[0.0, 0.3, 2.0, PI]] {
            let b = tube_parts([0.0, u], v);
            let at =
                |rho: f64| edge_through(&b, [rho * fmath::cos(0.7), rho * fmath::sin(0.7), 0.0]);
            // the parallels at the outside and at the inside
            let (one, two) = ([at(12.0)], [at(12.0), at(8.0)]);
            for m in [Measure::AllAlong, Measure::AtMiddle] {
                for d in [3.0, 6.2, 2.0 * PI - 1e-3, 2.0 * PI - 2.5e-5] {
                    grows(&b, &one, d, m, tube_area(u, -0.5 * d, PI));
                    grows(&b, &two, 0.5 * d, m, tube_area(u, -0.25 * d, PI + 0.25 * d));
                }
                for d in [2.0 * PI - 1.5e-5, 2.0 * PI, 6.4, 8.0, 12.0] {
                    wraps(&b, &one, d, m);
                    wraps(&b, &two, 0.5 * d, m);
                }
            }
        }
    }
}

/// The far side reaches further round the tube over one half of the edge than over the other: the
/// nearer part is met first. What stands beside the edge about the axis is not met at all.
#[test]
fn a_rings_tube_is_told_by_what_the_edge_shares_about_the_axis() {
    let ring = Surface::Torus(Torus::new(Frame::WORLD, mm(10.0), mm(2.0), Sense::Forward).unwrap());
    let near = part(&ring, [0.0, 0.4], [0.0, 0.5 * PI]);
    let far = part(&ring, [0.4, 0.8], [0.0, 0.5 * PI]);
    let on_near = part(&ring, [0.0, 0.4], [0.5 * PI, 1.2 * PI]);
    let on_far = part(&ring, [0.4, 0.8], [0.5 * PI, PI]);
    let at = |b: &Brep, a: f64| edge_through(b, [12.0 * fmath::cos(a), 12.0 * fmath::sin(a), 0.0]);
    let b = sewn(&[near, far, on_near, on_far]);
    let both = [at(&b, 0.2), at(&b, 0.6)];
    let was = tube_area(0.4, 0.0, 1.2 * PI) + tube_area(0.4, 0.0, PI);
    // left: 0.8 pi of the tube's turn over the first half, pi over the other
    let d = 1.5 * PI;
    grows(
        &b,
        &both,
        d,
        Measure::AllAlong,
        was + tube_area(0.8, -0.5 * d, 0.0),
    );
    for d in [1.6 * PI + 0.01, 1.9 * PI, 2.1 * PI] {
        wraps(&b, &both, d, Measure::AllAlong);
    }
    // one pick raises the whole side, so either half alone is the same
    let d = 1.5 * PI;
    for one in both {
        grows(
            &b,
            &[one],
            d,
            Measure::AllAlong,
            was + tube_area(0.8, -0.5 * d, 0.0),
        );
        wraps(&b, &[one], 1.6 * PI + 0.01, Measure::AllAlong);
    }
    // a part that reaches further round, but beside the edge, is not in its way
    let cells = [
        ([0.4, 0.8], [0.0, 0.5]),
        ([0.4, 0.8], [0.5, 0.9]),
        ([0.4, 0.8], [0.9, 1.0]),
        ([0.3, 0.4], [0.5, 0.9]),
        ([0.0, 0.3], [0.5, 0.9]),
        ([0.0, 0.3], [0.9, 1.2]),
    ];
    let b = sewn(&cells.map(|(u, v)| part(&ring, u, v.map(|v| v * PI))));
    let was: f64 = cells
        .iter()
        .map(|(u, v)| tube_area(u[1] - u[0], v[0] * PI, v[1] * PI))
        .sum();
    let e = [at(&b, 0.6)];
    let d = 1.9 * PI;
    grows(
        &b,
        &e,
        d,
        Measure::AllAlong,
        was + tube_area(0.4, -0.5 * d, 0.0),
    );
    wraps(&b, &e, 2.0 * PI, Measure::AllAlong);
}

/// Two quarters of the tube whose rings have opposed axes, one surface all the same: both edges
/// go down their own frame's angle, and meet. Grown by 3.2 each they would lie on each other; by
/// 3.0 each they have room. The same with one frame for both, and with the edges either way round.
#[test]
fn rings_with_opposed_axes_meet_round_the_tube() {
    let ring = |z: f64| {
        let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, z), Vec3::X).unwrap();
        Surface::Torus(Torus::new(f, mm(10.0), mm(2.0), Sense::Forward).unwrap())
    };
    let h = 0.5 * PI;
    let first = part(&ring(1.0), [0.0, h], [0.0, h]);
    let next = [
        part(&ring(-1.0), [-h, 0.0], [-PI, -h]),
        part(&ring(1.0), [0.0, h], [h, PI]),
    ];
    for (opposed, second) in [true, false].into_iter().zip(next) {
        for parts in [[&first, &second], [&second, &first]] {
            let b = sewn(&parts.map(Clone::clone));
            let axes: Vec<Vec3> = b
                .faces()
                .map(|f| match f.surface() {
                    Surface::Torus(t) => t.frame().z().as_vec(),
                    _ => panic!("a ring"),
                })
                .collect();
            assert_eq!(axes.len(), 2);
            assert_eq!(axes[0].dot(axes[1]) < 0.0, opposed);
            let at =
                |rho: f64| edge_through(&b, [rho * fmath::cos(0.7), rho * fmath::sin(0.7), 0.0]);
            for two in [[at(12.0), at(8.0)], [at(8.0), at(12.0)]] {
                for m in [Measure::AllAlong, Measure::AtMiddle] {
                    grows(&b, &two, 3.0, m, tube_area(h, -1.5, PI + 1.5));
                    for d in [3.2, 4.0] {
                        wraps(&b, &two, d, m);
                    }
                }
            }
            wraps(&b, &[at(12.0)], 6.4, Measure::AllAlong);
        }
    }
}
