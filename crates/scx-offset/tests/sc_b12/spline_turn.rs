// Written for solidcorex. Apache-2.0.
//! Sheets turned from a profile with a sharp pole, moved away from the axis (row PF7215, pin
//! #28777): the pole becomes a rim, open where the sheet is turned part of the way and closed by
//! the ball about the pole where it is turned all the way.

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_bodyq::face_uv;
use scx_boolean::Tool;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::Turn;
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{
    EdgeImage, Join, OffsetSheets, OffsetSheetsError, OffsetSurfaceError, Thicken, offset_faces,
    offset_sheet, offset_surface, offset_surfaces, shell,
};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::{OffsetError, RevolvedError, Surface};

use super::{
    all_faces, area, at, counts, face_at, mm, near, p2, plane, sound, thick, turned_ids, vol,
    with_cx,
};

/// The profile `(x, r)`, one Bezier: it meets the axis at `x = -10` along `(1, 2)`.
const SHARP: [(f64, f64); 6] = [
    (-10.0, 0.0),
    (-8.0, 4.0),
    (-5.0, 6.0),
    (5.0, 6.0),
    (10.0, 4.0),
    (10.0, 2.0),
];

/// A spindle's, sharp at both ends.
const SPINDLE: [(f64, f64); 4] = [(-10.0, 0.0), (-4.0, 6.0), (5.0, 5.0), (10.0, 0.0)];

/// A straight cone's.
const CONE: [(f64, f64); 2] = [(0.0, 0.0), (10.0, 5.0)];

/// How far each sheet is moved.
const D: f64 = 0.5;

const TURNS: [f64; 3] = [0.5 * PI, PI, TAU];

/// `profile` turned by `angle` about the axis, as `revolve_open` makes it.
fn sheet(profile: &[(f64, f64)], angle: f64) -> Brep {
    let controls: Vec<_> = profile.iter().map(|&(x, r)| p2(r, x)).collect();
    let turn = if angle < TAU {
        Turn::Partial {
            from: 0.0,
            to: angle,
        }
    } else {
        Turn::Full
    };
    with_cx(|cx| {
        let seg = match controls.as_slice() {
            &[a, b] => Segment::line(a, b),
            &[a, b, c, d] => Segment::cubic(a, b, c, d),
            c => Segment::bezier(c).unwrap(),
        };
        let c = Polycurve::new(vec![seg], cx.doc.resolution()).unwrap();
        scx_make::revolve_open(&c, &[], &at([0.0; 3]), turn, cx)
            .unwrap()
            .body
    })
}

/// The same on a net: arcs of a quarter turn along `u`, the profile's Bezier along `v`.
fn net(profile: &[(f64, f64)], angle: f64) -> Brep {
    let arcs = (angle / (0.5 * PI)).round() as u32;
    let half = angle / f64::from(2 * arcs);
    let c = fmath::cos(half);
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for i in 0..=2 * arcs {
        let a = half * f64::from(i % (if angle < TAU { u32::MAX } else { 2 * arcs }));
        let (out, w) = if i % 2 == 0 { (1.0, 1.0) } else { (1.0 / c, c) };
        for &(x, r) in profile {
            pts.push([r * fmath::cos(a) * out, r * fmath::sin(a) * out, x]);
            ws.push(w);
        }
    }
    let n = profile.len();
    let mut uk = vec![0.0; 3];
    for i in 1..arcs {
        uk.extend([f64::from(i) / f64::from(arcs); 2]);
    }
    uk.extend([1.0; 3]);
    let vk = (0..2 * n).map(|k| if k < n { 0.0 } else { 1.0 }).collect();
    let rows = 2 * arcs as usize + 1;
    let s = NurbsSurface::new(
        KnotVector::new(2, uk).unwrap(),
        KnotVector::new(n - 1, vk).unwrap(),
        Net::new(rows, n, pts).unwrap(),
        Some(Net::new(rows, n, ws).unwrap()),
    )
    .unwrap();
    let all = scx_make::Bound::Box(Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap());
    with_cx(|cx| scx_make::face(&Surface::Nurbs(Arc::new(s)), &all, cx))
        .unwrap()
        .body
}

fn moved(b: &Brep, d: f64) -> Result<OffsetSheets, OffsetSheetsError> {
    moved_within(b, d, 0.01)
}

fn moved_within(b: &Brep, d: f64, aim: f64) -> Result<OffsetSheets, OffsetSheetsError> {
    let asks: Vec<_> = all_faces(b).into_iter().map(|f| (f, mm(d))).collect();
    with_cx(|cx| scx_offset::offset_sheets(b, &asks, aim, cx))
}

/// The Bezier of `c` at `t`.
fn bezier(c: &[(f64, f64)], t: f64) -> (f64, f64) {
    let mut c = c.to_vec();
    while c.len() > 1 {
        c = c
            .windows(2)
            .map(|w| {
                (
                    w[0].0 + (w[1].0 - w[0].0) * t,
                    w[0].1 + (w[1].1 - w[0].1) * t,
                )
            })
            .collect();
    }
    c[0]
}

/// The control points of its derivative (one of a constant for a line's second).
fn slopes(c: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let n = (c.len() - 1) as f64;
    if c.len() == 1 {
        return vec![(0.0, 0.0)];
    }
    c.windows(2)
        .map(|w| (n * (w[1].0 - w[0].0), n * (w[1].1 - w[0].1)))
        .collect()
}

/// `f` over `[0, 1]` by Simpson's rule on 4000 intervals (8000 move no area here by 1e-12).
fn integral(f: impl Fn(f64) -> f64) -> f64 {
    let n = 4000;
    let sum: f64 = (0..=n)
        .map(|k| {
            let w = match k {
                0 => 1.0,
                k if k == n => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * f(f64::from(k) / f64::from(n))
        })
        .sum();
    sum / f64::from(3 * n)
}

/// The area a radian of the profile `c` sweeps when moved `d` along its normal `(-r', x') / s`,
/// away from the axis where `x` grows: its radius `r + d x' / s` times its speed
/// `s - d (x' r'' - r' x'') / s^2`.
fn swept(c: &[(f64, f64)], d: f64) -> f64 {
    let (c1, c2) = (slopes(c), slopes(&slopes(c)));
    integral(|t| {
        let ((_, r), (a, b), (e, f)) = (bezier(c, t), bezier(&c1, t), bezier(&c2, t));
        let s = fmath::hypot(a, b);
        (r + d * a / s) * (s - d * (a * f - b * e) / (s * s))
    })
}

/// The ball's cap past the rim an end along `(a, b)` leaves: its height is `d (1 - sin)` of the
/// angle to the axis.
fn cap_area(d: f64, (a, b): (f64, f64)) -> f64 {
    TAU * d * d * (1.0 - b.abs() / fmath::hypot(a, b))
}

fn full_clean(case: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(r.is_clean(), "{case}: {:?}", r.list);
}

/// Each sheet turned from `profile`, as a turn and as a net, by a quarter, a half and a whole
/// turn, moved `D` away from its axis, whichever way its face looks: the area is the integral,
/// the rim is `rim` round about the axis at `end`, and the ball closes the whole turn's alone.
fn leaves_a_rim(name: &str, profile: &[(f64, f64)], (end, rim): (f64, f64)) {
    for angle in TURNS {
        for (kind, b) in [
            ("turn", sheet(profile, angle)),
            ("net", net(profile, angle)),
        ] {
            let whole = angle >= TAU;
            for (b, d) in [(&b, D), (&turned_ids(&b, &all_faces(&b)), -D)] {
                let case = format!("{name} {kind} {angle:.2} by {d}");
                let o = moved(b, d).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert!(!o.closed, "{case}");
                assert_eq!(o.faces[0].caps.len(), usize::from(whole), "{case}");
                let made = &o.done.body;
                // the whole turn: rim, seam and top, the ball's seam and its pole's edge
                let want = if whole { [2, 5, 3] } else { [1, 4, 4] };
                assert_eq!(counts(made), want, "{case}");
                let cap = if whole {
                    cap_area(D, slopes(profile)[0])
                } else {
                    0.0
                };
                near(&case, area(made), swept(profile, D) * angle + cap, 1e-7);
                let rims = made.edges().filter(|e| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        interval,
                    } => {
                        let o = c.frame().origin().to_vec();
                        // the axis runs along y for a turn, along z for a net
                        let at = if kind == "turn" { o.y } else { o.z };
                        (c.radius().mm() - rim).abs() < 1e-9
                            && (at - end).abs() < 1e-9
                            && (o.length() - at.abs()).abs() < 1e-9
                            && (interval.max() - interval.min() - angle).abs() < 1e-9
                    }
                    _ => false,
                });
                assert_eq!(rims.count(), 1, "{case}: one rim of radius {rim} at {end}");
                full_clean(&case, made);
            }
        }
    }
}

/// The row's profile meets the axis along `(1, 2)`: the normal there is `(-2, 1) / sqrt 5`. The
/// pin's areas (c72e97cac7, `offset_faces`): 162.26145180, 324.52290360 and, with its cap,
/// 649.21164060.
#[test]
fn a_sharp_pole_moved_off_its_axis_leaves_a_rim() {
    let k = D / 5.0_f64.sqrt();
    leaves_a_rim("spline", &SHARP, (-10.0 - 2.0 * k, k));
}

/// A straight cone, on its own kind and on a net: the pin's 51.75907, 103.51815 and 207.90460967.
#[test]
fn a_cones_tip_moved_off_its_axis_leaves_a_rim() {
    let k = D / 5.0_f64.sqrt();
    leaves_a_rim("cone", &CONE, (-k, 2.0 * k));
}

/// The profile drawn the other way, its sharp pole at its last parameter: the same sheet, its
/// face looking the other way.
#[test]
fn a_sharp_pole_at_the_profiles_end_is_the_same() {
    for profile in [&SHARP[..], &CONE[..]] {
        let back: Vec<_> = profile.iter().rev().copied().collect();
        for angle in TURNS {
            let o = moved(&sheet(&back, angle), -D).unwrap();
            let whole = angle >= TAU;
            assert_eq!(o.faces[0].caps.len(), usize::from(whole));
            let cap = if whole {
                cap_area(D, slopes(profile)[0])
            } else {
                0.0
            };
            let want = swept(profile, D) * angle + cap;
            near("reversed", area(&o.done.body), want, 1e-7);
            full_clean("reversed", &o.done.body);
        }
    }
}

/// A spindle turned all the way round from tip to tip: a ball closes each end, and the offset is
/// a solid. Its volume is the source's and what its area sweeps, a quadratic of the distance.
#[test]
fn a_spindle_moved_out_closes_with_a_ball_at_each_tip() {
    let o = moved(&sheet(&SPINDLE, TAU), D).unwrap();
    assert!(o.closed);
    assert_eq!(o.faces[0].caps.len(), 2);
    let b = &o.done.body;
    assert_eq!(b.faces().len(), 3);
    let c1 = slopes(&SPINDLE);
    let whole =
        |d: f64| TAU * swept(&SPINDLE, d) + cap_area(d, c1[0]) + cap_area(d, c1[c1.len() - 1]);
    near("area", area(b), whole(D), 1e-7);
    let inside = PI
        * integral(|t| {
            let r = bezier(&SPINDLE, t).1;
            r * r * bezier(&c1, t).0
        });
    let shell = D / 6.0 * (whole(0.0) + 4.0 * whole(0.5 * D) + whole(D));
    near("volume", vol(b), inside + shell, 1e-7);
    sound("spindle", b);
}

/// `b` with the vertex at its tip, the origin, put `off` along the axis (`y` for a turn, `z` for
/// a net), its record reaching back to the surface's own tip; nothing else is touched.
fn tip_put(b: &Brep, kind: &str, off: f64) -> Brep {
    let tip = b
        .vertices()
        .find(|v| v.point().to_vec().length() < 1e-9)
        .unwrap()
        .id();
    let mut draft = b.edit();
    let v = draft.vertex_mut(tip).unwrap();
    v.point = if kind == "turn" {
        Point3::new(0.0, off, 0.0)
    } else {
        Point3::new(0.0, 0.0, off)
    };
    v.accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(off.abs() + 1e-4)).unwrap(),
        basis: Basis::Measured,
    }));
    draft.finish(&Document::default()).unwrap().0
}

/// The natural normal of face `f` of `b` at its point `p`.
fn normal_at(b: &Brep, f: FaceId, p: Point3) -> Vec3 {
    let at = face_uv(b, f, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let surface = b.face(f).unwrap().surface();
    Vec3::from(surface.normal(at.uv, [Approach::Above; 2]).unwrap())
}

/// A tip whose vertex stands off the surface within its reach: the cone (0, 0) to (4, 3) moved
/// out by 0.005, its vertex at -0.006. The rim, 0.004 round at -0.003, is 0.005 from the vertex
/// as it is from the surface's tip, and about the vertex the ball would run on past it to
/// -0.011, four times the area. The ball is about the surface's tip: its pole is at -0.005, its
/// area `2 pi d^2 (1 - 0.6)`, and along the rim it has the cone's normal.
#[test]
fn a_tips_ball_is_about_the_surfaces_tip_not_its_vertex() {
    let profile = [(0.0, 0.0), (4.0, 3.0)];
    let d = 0.005;
    let ball = TAU * d * d * 0.4;
    for (kind, b) in [("turn", sheet(&profile, TAU)), ("net", net(&profile, TAU))] {
        for off in [0.0, -0.006] {
            let b = tip_put(&b, kind, off);
            for (b, by) in [(&b, d), (&turned_ids(&b, &all_faces(&b)), -d)] {
                let case = format!("{kind}, vertex at {off}, by {by}");
                // sewn finer than the ball is small
                let o = moved_within(b, by, 1e-4).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                let made = &o.done.body;
                let (wall, cap) = (o.faces[0].face, o.faces[0].caps[0]);
                let low = made
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .map(|p| if kind == "turn" { p.y } else { p.z })
                    .fold(f64::MAX, f64::min);
                assert!((low + d).abs() < 1e-9, "{case}: pole at {low}");
                let alone = face_area(
                    made.face(cap).unwrap(),
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                near(&case, alone.unwrap().value, ball, 1e-6);
                near(&case, area(made), swept(&profile, d) * TAU + ball, 1e-7);
                let rims: Vec<_> = made
                    .edges()
                    .filter_map(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            ..
                        } if (c.radius().mm() - 0.004).abs() < 1e-9 => Some(*c),
                        _ => None,
                    })
                    .collect();
                assert_eq!(rims.len(), 1, "{case}");
                for k in 0..8 {
                    let p = rims[0].point(0.1 + 0.7 * f64::from(k));
                    let turn = (normal_at(made, wall, p) - normal_at(made, cap, p)).length();
                    assert!(turn < 1e-6, "{case}: the normals {turn} apart");
                }
                full_clean(&case, made);
            }
        }
    }
}

/// A sheet whose tip's edge runs a micron up the surface from its tip, within the vertex's
/// reach: no one point has the whole circle at the distance along the normals, and turned all
/// the way it is refused by name.
#[test]
fn a_tip_the_body_puts_off_the_surfaces_own_is_refused_by_name() {
    let b = tip_put(&sheet(&CONE, TAU), "turn", 0.002);
    let shape = |e: &scx_brep::Edge<'_>| matches!(e.shape(), EdgeShape::Collapsed);
    let tip = b.edges().find(shape).unwrap().id();
    let mut draft = b.edit();
    draft
        .edit_face(all_faces(&b)[0], |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    continue;
                };
                if u.edge != tip {
                    continue;
                }
                let up = |t: f64| curve.point(t) + Vec2::new(0.0, 1e-3);
                let (a, z) = (up(interval.min()), up(interval.max()));
                u.geom = UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(a, z - a).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
            }
        })
        .unwrap();
    let b = draft.finish(&Document::default()).unwrap().0;
    let got = moved(&b, D).map(|_| ());
    assert!(
        matches!(
            got,
            Err(OffsetSheetsError::Edge {
                edge,
                why: EdgeImage::OffTip,
                ..
            }) if edge == tip
        ),
        "{got:?}"
    );
}

/// A cone sheet cut in two through its axis: each half leaves half a rim, sewn to the other's
/// along their meridians, and no one face closes on itself there, so no ball is added.
#[test]
fn two_halves_of_a_cone_leave_their_rim_open() {
    let whole = sheet(&CONE, TAU);
    // the plane of the seam: off it, the seam would part one half again
    let cut = plane([0.0; 3], [0.0, 0.0, 1.0]);
    let halves = with_cx(|cx| {
        scx_boolean::split_faces(&whole, &all_faces(&whole), &[Tool::Surface(&cut)], cx)
            .unwrap()
            .body
    });
    assert_eq!(halves.faces().len(), 2);
    let o = moved(&halves, D).unwrap();
    assert!(!o.closed);
    assert!(o.faces.iter().all(|f| f.caps.is_empty()));
    let b = &o.done.body;
    assert_eq!(b.faces().len(), 2);
    near("halves", area(b), swept(&CONE, D) * TAU, 1e-7);
    full_clean("halves", b);
}

/// `b` with its one collapsed edge stored as edges on the same vertex, its pcurve cut at `cuts`, shares
/// of its interval: the face walks them in the edge's sense, each in that sense or, for those
/// `turned`, on the pcurve drawn backwards and against it.
fn tip_cut(b: &Brep, cuts: &[f64], turned: &[bool]) -> Brep {
    let shape = |e: &scx_brep::Edge<'_>| matches!(e.shape(), EdgeShape::Collapsed);
    let tip = b.edges().find(shape).unwrap();
    let (id, geom) = (tip.id(), tip.geometry().clone());
    let mut draft = b.edit();
    let mut edges = vec![id];
    for _ in cuts {
        edges.push(draft.add_edge(geom.clone()).unwrap());
    }
    draft
        .edit_face(all_faces(b)[0], |rec| {
            let uses = &mut rec.loops[0].uses;
            let k = uses.iter().position(|u| u.edge == id).unwrap();
            let old = uses.remove(k);
            let UseGeom::Pcurve { curve, interval } = &old.geom else {
                panic!("a pcurve")
            };
            let mut at = vec![0.0];
            at.extend(cuts);
            at.push(1.0);
            let share = |s: f64| interval.min() + (interval.max() - interval.min()) * s;
            let mut new: Vec<_> = (at.windows(2).zip(&edges).zip(turned))
                .map(|((w, &edge), &turned)| {
                    let mut u = old.clone();
                    u.edge = edge;
                    let (a, z) = (share(w[0]), share(w[1]));
                    if turned {
                        let (p, q) = (curve.point(a), curve.point(z));
                        u.sense = u.sense.reversed();
                        u.geom = UseGeom::Pcurve {
                            curve: Curve2::Line(Line2::new(q, p - q).unwrap()),
                            interval: Extent1d::new(0.0, 1.0).unwrap(),
                        };
                    } else {
                        u.geom = UseGeom::Pcurve {
                            curve: curve.clone(),
                            interval: Extent1d::new(a, z).unwrap(),
                        };
                    }
                    u
                })
                .collect();
            if old.sense == scx_num::frame::Sense::Reversed {
                new.reverse();
            }
            uses.splice(k..k, new);
        })
        .unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// A whole turn whose tip is stored as two or three edges, in either sense, is closed by one ball as
/// it is with one edge: the rim is the same circle in as many arcs (review 1300E). A quarter turn's
/// rim stays open in pieces too.
#[test]
fn a_tip_stored_as_several_edges_is_closed_by_one_ball() {
    for profile in [&CONE[..], &SHARP[..]] {
        for (kind, b, quarter) in [
            ("turn", sheet(profile, TAU), sheet(profile, 0.5 * PI)),
            ("net", net(profile, TAU), net(profile, 0.5 * PI)),
        ] {
            let ball = cap_area(D, slopes(profile)[0]);
            let all = [
                (&[0.5][..], &[false, false][..]),
                (&[0.2, 0.7], &[true, false, true]),
                (&[0.5], &[false, true]),
                (&[0.5], &[true, true]),
                (&[0.2, 0.7], &[false, false, false]),
            ];
            // every way of storing it on the cone alone: the spline's takes the same arcs
            let ways = if profile.len() == 2 {
                &all[..]
            } else {
                &all[..2]
            };
            for &(cuts, turned) in ways {
                let case = format!("{kind} of {}, {cuts:?} {turned:?}", profile.len());
                let split = tip_cut(&b, cuts, turned);
                full_clean(&case, &split);
                for (b, d) in [(&split, D), (&turned_ids(&split, &all_faces(&split)), -D)] {
                    let o = moved(b, d).unwrap_or_else(|e| panic!("{case} by {d}: {e:?}"));
                    assert_eq!(o.faces[0].caps.len(), 1, "{case} by {d}");
                    let made = &o.done.body;
                    let k = cuts.len();
                    assert_eq!(counts(made), [2, 5 + k, 3 + k], "{case} by {d}");
                    let want = swept(profile, D) * TAU + ball;
                    near(&case, area(made), want, 1e-7);
                    full_clean(&case, made);
                }
            }
            let o = moved(&tip_cut(&quarter, &[0.5], &[false, true]), D).unwrap();
            assert!(o.faces[0].caps.is_empty(), "{kind}, a quarter");
            let want = swept(profile, D) * 0.5 * PI;
            near("a quarter", area(&o.done.body), want, 1e-7);
        }
    }
}

/// Towards the axis the sheet would have to be cut where it crosses it: still refused.
#[test]
fn a_sharp_pole_moved_across_its_axis_is_refused() {
    for profile in [&SHARP[..], &CONE[..]] {
        for angle in TURNS {
            assert!(moved(&sheet(profile, angle), -D).is_err());
            assert!(moved(&net(profile, angle), -D).is_err());
        }
    }
}

/// Every other operation that offsets a turned face makes no rim: each refuses the sharp pole
/// moved off its axis, as before. (A mark over such a tip: `slab_under_pole`. A cone's tip on a
/// solid has its own ball: `offset_apex`.)
#[test]
fn no_other_offset_takes_a_sharp_poles_rim() {
    let c: Vec<_> = SHARP.iter().map(|&(x, r)| p2(r, x)).collect();
    let (end, foot) = (c[5], p2(0.0, c[5].y));
    let solid = with_cx(|cx| {
        let sides = vec![
            Segment::bezier(&c).unwrap(),
            Segment::line(end, foot),
            Segment::line(foot, c[0]),
        ];
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &at([0.0; 3]), Turn::Full, cx)
            .unwrap()
            .body
    });
    let flat = face_at(&solid, [0.3, 10.0, 0.0]);
    let side = all_faces(&solid).into_iter().find(|&f| f != flat).unwrap();
    let (d, ask) = (mm(D), [(side, mm(D))]);
    let wall = solid.face(side).unwrap().surface();
    let over = Some(Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap());
    let budget = &mut Budget::unlimited();
    let alone = offset_surface(wall, d, over, 1e-6, budget, &Stop::new());
    assert!(matches!(
        alone,
        Err(OffsetSurfaceError::Surface(OffsetError::Revolved(
            RevolvedError::Apex { .. }
        )))
    ));
    assert!(offset_surfaces(&solid, &ask, 1e-6, budget, &Stop::new()).is_err());
    with_cx(|cx| {
        for join in [Join::Extend, Join::Round] {
            assert!(
                shell(&solid, &[flat], d, join, cx).is_err(),
                "shell {join:?}"
            );
            assert!(
                offset_faces(&solid, &ask, join, cx).is_err(),
                "faces {join:?}"
            );
            assert!(offset_sheet(&solid, d, join, cx).is_err(), "body {join:?}");
        }
    });
    for angle in TURNS {
        for b in [sheet(&SHARP, angle), net(&SHARP, angle)] {
            for how in [Thicken::Out(d), Thicken::In(d)] {
                assert!(thick(&b, how).is_err(), "thicken {how:?}");
            }
        }
    }
}
