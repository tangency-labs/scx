// Written for solidcorex. Apache-2.0.
//! A lid lowered or raised past the end of a round's tangent line, on a bevel that stays: the
//! short ridge between the bevel and the wall gives way to an arc on the round, and back. The
//! lid and the bevel are cut, so that their planes' normals point into the material.
use super::{
    BlendAsk, Brep, Cx, Document, FaceId, Frame, Length, Motion, PlainCx, Point3, Section, Size,
    Vec3, direct, frame, mm,
};
use crate::in_plane::offset_faces;
use scx_boolean::{BooleanOp, boolean};
use scx_num::error::ErrorKind;
use scx_offset::Join;

const SIDE: f64 = 20.;
const R: f64 = 2.;

/// A block with one upright edge rounded and a bevel of 45 degrees along the rim beside it, the
/// bevel's setback `s` at the lid's height `h`.
fn stock(h: f64, s: f64, cx: &mut Cx<'_>) -> Brep {
    let block = scx_make::block(&frame(0., 0., 0.), [mm(SIDE), mm(SIDE), mm(30.)], cx)
        .unwrap()
        .body;
    let edge = block
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().x.abs() < 1e-9 && v.point().y.abs() < 1e-9)
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let options = scx_blend::BlendOptions::default();
    let mut body = scx_blend::blend_with(&block, &[ask], &options, cx)
        .unwrap()
        .done
        .body;
    let up = Vec3::new(-1., 0., 1.) * 0.5_f64.sqrt();
    for (at, n) in [
        (Point3::new(0., 0., h), Vec3::Z),
        (Point3::new(0., 0., h - s), up),
    ] {
        // The tool's second axis is n x Y.
        let base = at - Vec3::Y * 40. - n.cross(Vec3::Y) * 40.;
        let base = Frame::new(base, n, Vec3::Y).unwrap();
        let tool = scx_make::block(&base, [mm(80.); 3], cx).unwrap().body;
        body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    body
}

/// Its volume: the block, less what the round takes off the edge and what the bevel takes off
/// the rounded block, the integral of `(SIDE - y(x)) (s - x)` with `y` the round's outline.
fn volume(h: f64, s: f64) -> f64 {
    let corner = (1. - core::f64::consts::FRAC_PI_4) * R * R;
    let part = |u: f64| {
        let w = (R * R - u * u).max(0.).sqrt();
        let half = 0.5 * (u * w + R * R * scx_num::fmath::asin(u / R));
        R * (s - R) * u + 0.5 * R * u * u - (s - R) * half + w * w * w / 3.
    };
    let round = part(R) - part((R - s).max(0.));
    (SIDE * SIDE - corner) * h - 0.5 * SIDE * s * s + round
}

fn lid(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.999))
        .unwrap()
        .id()
}

fn moved(b: &Brep, by: Length, faces: bool, cx: &mut Cx<'_>) -> Brep {
    if faces {
        offset_faces(b, &[(lid(b), by)], Join::Extend, cx)
            .unwrap()
            .body
    } else {
        direct::move_faces(b, &[lid(b)], Motion::Offset(by), cx)
            .unwrap()
            .body
    }
}

/// `edges`: 18 with a ridge or an arc, 17 where the lid runs through the tangent line's end.
fn is(b: &Brep, [h, s]: [f64; 2], edges: usize, cx: &mut Cx<'_>) {
    let off = super::valid(b, cx) - volume(h, s);
    assert!(off.abs() < 1e-8, "lid {h}, setback {s}: off by {off:e}");
    assert_eq!(b.edges().count(), edges, "lid {h}, setback {s}");
}

fn there_and_back(s: f64, by: f64, faces: bool) {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    // The ridge's length is `s - R` along the lid, by 45 degrees as much up the bevel.
    let count = |s: f64| {
        let ridge = (s - R).abs() * 2_f64.sqrt();
        if ridge > 1e-5 { 18 } else { 17 }
    };
    let start = stock(20., s, cx);
    is(&start, [20., s], count(s), cx);
    let out = moved(&start, mm(by), faces, cx);
    is(&out, [20. + by, s + by], count(s + by), cx);
    let back = moved(&out, mm(-by), faces, cx);
    is(&back, [20., s], count(s), cx);
}

#[test]
fn a_lid_passes_the_end_of_a_tangent_line_and_comes_back() {
    for faces in [false, true] {
        for (s, by) in [(2.4, -0.8), (1.6, 0.8), (2.4, -0.401), (1.6, 0.401)] {
            there_and_back(s, by, faces);
        }
    }
}

#[test]
fn a_lid_stops_on_the_end_of_a_tangent_line_and_comes_back() {
    for faces in [false, true] {
        for (s, by) in [(2.4, -0.4), (1.6, 0.4), (2., 0.4), (2., -0.4)] {
            there_and_back(s, by, faces);
        }
    }
}

/// An arc a hair long is held as a line; it goes all the same.
#[test]
fn a_hair_past_the_end_of_a_tangent_line_and_back() {
    for faces in [false, true] {
        for (s, by) in [(2.4, -0.4001), (1.6, 0.4001), (2., 1e-4), (2., -1e-4)] {
            there_and_back(s, by, faces);
        }
    }
}

/// A ridge longer than the body's zone stays: nothing the lid did not reach goes.
#[test]
fn a_ridge_just_longer_than_the_zone_stays() {
    for faces in [false, true] {
        there_and_back(2.4, -0.4 + 1.1e-5, faces);
    }
}

/// Past the end by less than the zone along the lid, though by more along the ridge.
#[test]
fn an_arc_shorter_than_the_zone_is_no_edge() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    for faces in [false, true] {
        let by = -0.4 - 9e-6;
        let out = moved(&stock(20., 2.4, cx), mm(by), faces, cx);
        is(&out, [20. + by, 2.4 + by], 17, cx);
        is(&moved(&out, mm(-by), faces, cx), [20., 2.4], 18, cx);
    }
}

/// A pocket of the same shape: its floor passes the end of the tangent line in the air.
#[test]
fn a_pocket_floor_passes_the_end_of_a_tangent_line_and_comes_back() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    let floor = |b: &Brep, h: f64| {
        b.faces()
            .find(|f| {
                f.outward_flat()
                    .is_some_and(|(o, n)| n.z < -0.999 && (o.z - h).abs() < 1e-7)
            })
            .unwrap()
            .id()
    };
    for (s, by) in [(2.4, -0.8), (1.6, 0.8), (2.4, -0.4), (2., 0.4), (2., -0.4)] {
        let block = scx_make::block(&frame(-10., -10., 0.), [mm(40.); 3], cx)
            .unwrap()
            .body;
        let tool = stock(20., s, cx);
        let start = boolean(&block, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let mut b = start;
        for (from, by) in [(20., by), (20. + by, -by)] {
            // Out of the material is down here.
            let id = floor(&b, from);
            b = direct::move_faces(&b, &[id], Motion::Offset(mm(-by)), cx)
                .unwrap()
                .body;
            let h = from + by;
            let off = super::valid(&b, cx) - (64000. - volume(h, s + h - 20.));
            assert!(off.abs() < 1e-7, "{s} {h}: off by {off:e}");
        }
    }
}

/// The lid and the bevel in one move, in either order: the bevel comes to the wall beside the
/// round only after the lid has gone.
#[test]
fn a_lid_and_its_bevel_moved_together() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    for (s, by) in [(2.03, -0.33), (2.8, -1.1), (2.03, -0.03), (2.8, -0.8)] {
        let b = stock(20., s, cx);
        let bevel = b
            .faces()
            .find(|f| {
                f.outward_flat()
                    .is_some_and(|(_, n)| n.z > 0.1 && n.z < 0.9)
            })
            .unwrap()
            .id();
        for pick in [[lid(&b), bevel], [bevel, lid(&b)]] {
            let out = direct::move_faces(&b, &pick, Motion::Offset(mm(by)), cx)
                .unwrap()
                .body;
            // The bevel in by `-by` meets the lid `2^0.5` as much further on.
            let want = volume(20. + by, s + by - by * 2_f64.sqrt());
            let off = super::valid(&out, cx) - want;
            assert!(off.abs() < 1e-8, "{s} {by}: off by {off:e}");
        }
    }
}

/// What else moves on the body has no part in it.
#[test]
fn a_far_wall_moved_with_the_lid() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    for (s, by) in [(2.4, -0.8), (1.6, 0.8), (2.4, -0.4)] {
        let b = stock(20., s, cx);
        let far = b
            .faces()
            .find(|f| f.outward_flat().is_some_and(|(_, n)| n.x > 0.999))
            .unwrap()
            .id();
        let out = direct::move_faces(&b, &[lid(&b), far], Motion::Offset(mm(by)), cx)
            .unwrap()
            .body;
        let got = super::valid(&out, cx);
        let want = volume(20. + by, s + by) + by * SIDE * (20. + by);
        assert!((got - want).abs() < 1e-8, "{s} {by}: {got} for {want}");
    }
}

/// A bore through the two far walls lies under the lid: lid and bevel moved down past it, round the
/// corner too, do not come out as if it were not there.
#[test]
fn a_lid_and_its_bevel_do_not_pass_a_bore_unseen() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    let across = Frame::new(Point3::new(12., -5., 18.), Vec3::Y, Vec3::X).unwrap();
    let pin = scx_make::cylinder(&across, mm(0.5), mm(30.), cx)
        .unwrap()
        .body;
    let b = boolean(&stock(20., 2.4, cx), &pin, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let bevel = b
        .faces()
        .find(|f| {
            f.outward_flat()
                .is_some_and(|(_, n)| n.z > 0.1 && n.z < 0.9)
        })
        .unwrap()
        .id();
    // Down to 16, the bore gone with what it was in.
    if let Ok(out) = direct::move_faces(&b, &[lid(&b), bevel], Motion::Offset(mm(-4.)), cx) {
        let want = volume(16., 2.4 - 4. + 4. * 2_f64.sqrt());
        let off = super::valid(&out.body, cx) - want;
        assert!(off.abs() < 1e-8, "off by {off:e}");
    }
}

/// Two walls of a narrow channel in the lid pass one another, an end wall between them beside
/// both. Alone they fill it. With the lid and its bevel moved past the end of the round's tangent
/// line in the same edit, in either order, that is refused, as it was before the ridge could give
/// way. Short of one another they all build.
#[test]
fn walls_that_pass_one_another_with_a_lid_and_its_bevel() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    let (s, long, deep) = (2.1, 6., 6.);
    for (width, by) in [(0.5, 0.3), (0.5, 0.26), (1., 0.3)] {
        let slot = scx_make::block(&frame(8., 6., 14.), [mm(width), mm(long), mm(20.)], cx)
            .unwrap()
            .body;
        let b = boolean(&stock(20., s, cx), &slot, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let facing = |n: Vec3, x: f64| {
            b.faces()
                .find(|f| {
                    f.outward_flat()
                        .is_some_and(|(o, m)| m.dot(n) > 0.999 && (o.x - x).abs() < 1e-7)
                })
                .unwrap()
                .id()
        };
        let (p, q) = (facing(Vec3::X, 8.), facing(-Vec3::X, 8. + width));
        let bevel = b
            .faces()
            .find(|f| {
                f.outward_flat()
                    .is_some_and(|(_, n)| n.z > 0.1 && n.z < 0.9)
            })
            .unwrap()
            .id();
        let top = lid(&b);
        for pick in [
            vec![p, q],
            vec![q, p],
            vec![top, bevel, p, q],
            vec![q, p, bevel, top],
        ] {
            let out = direct::move_faces(&b, &pick, Motion::Offset(mm(by)), cx);
            let left: f64 = width - 2. * by;
            if left < 0. && pick.len() > 2 {
                assert!(
                    out.is_err_and(|e| matches!(e.kind(), ErrorKind::Refused)),
                    "{width} {by} {pick:?}"
                );
                continue;
            }
            // The bevel out by `by` meets the lid `2^0.5` as much further on.
            let (up, set) = if pick.len() > 2 {
                (by, s + by - by * 2_f64.sqrt())
            } else {
                (0., s)
            };
            let want = volume(20. + up, set) - left.max(0.) * long * (deep + up);
            let off = super::valid(&out.unwrap().body, cx) - want;
            assert!(off.abs() < 1e-8, "{width} {by} {pick:?}: off by {off:e}");
        }
    }
}
