// Written for solidcorex. Apache-2.0.
//! A shell open at a round held as a net, a cylinder or an elliptic one, whole and in two pieces
//! (rows PF7518, PF7670 and PF7671).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetFacesError, shell};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn p3([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p3(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), s.map(mm), cx))
        .unwrap()
        .body
}

/// The edges whose middles lie where `at` says rounded by `r`.
fn rounded(body: &Brep, r: f64, at: impl Fn(Point3) -> bool) -> Result<Brep, String> {
    let edges: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8]
                .iter()
                .all(|s| at(curve.point(interval.min() + s * interval.length()))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .map(|b| b.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn on(b: &Brep, f: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|x| f(x.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn rounds(b: &Brep) -> Vec<FaceId> {
    on(b, |s| matches!(s, Surface::Cylinder(_)))
}

/// `faces` of `b` split by the plane through `p` with the normal `n`.
fn split(b: &Brep, faces: &[FaceId], p: [f64; 3], n: [f64; 3]) -> Brep {
    let plane = Surface::Plane(Plane::new(frame(p, n, [0.3, 1.0, 0.1])));
    with_cx(|cx| split_faces(b, faces, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep, scope: Scope) -> Class {
    with_cx(|cx| scx_check::check(b, cx, scope)).unwrap().class
}

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx)).map(|d| d.body)
}

/// The rounded block's section less the wall `t` all round, and its length inside the walls.
fn rounded_block() -> Brep {
    rounded(&block([-15.0, -8.0, 0.0], [30.0, 16.0, 14.0]), 5.0, |p| {
        (p.y + 8.0).abs() < 1e-9 && (p.z - 14.0).abs() < 1e-9
    })
    .unwrap()
}

/// `b` stretched by `by` along the world's axes, then turned by `turn` about a slanted axis. Its
/// cylinders become nets where the stretch is not the same all ways.
fn stretched(b: &Brep, by: [f64; 3], turn: f64) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    let axis = frame([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let spun = |v: Vec3| {
        let k = *axis.z();
        v * cos(turn) + k.cross(v) * sin(turn) + k * (k.dot(v) * (1.0 - cos(turn)))
    };
    let map = scx_num::math::Affine::from_axes(
        spun(Vec3::X) * by[0],
        spun(Vec3::Y) * by[1],
        spun(Vec3::Z) * by[2],
        Point3::ORIGIN,
    );
    draft.transform(&map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The rounded block, whole and with its round split at two places.
fn whole_and_split() -> Vec<(&'static str, Brep)> {
    let whole = rounded_block();
    let at = |z: f64| split(&whole, &rounds(&whole), [0.0, 0.0, z], [0.0, 0.0, 1.0]);
    vec![
        ("whole", whole.clone()),
        ("split in halves", at(9.0 + 5.0 * 0.5_f64.sqrt())),
        ("split at 11", at(11.0)),
    ]
}

/// A block with a round, stretched by `by` across the round and by `long` along it, shelled open
/// at the round: never closed on the net past the round's tangent lines (at walls of 2.5 to 4 the
/// block twice as long gave 6092.42 to 8127.56 for 6936.92 to 9653.08, a sound solid).
///
/// Stretched along the round alone the net is a cylinder, across it an elliptic one. Either way
/// walls that do not reach each other run on to it (the pin builds 3400.346516 and 4662.127608
/// twice as long at walls of 1 and 1.4), those that pass each other end square where it begins,
/// and a split of it moves nothing, though each piece is on its own net. What is left of the round
/// keeps the split (row PF7489): one face more where it runs round the opening, one more over each
/// end wall where the walls end square.
#[test]
fn a_shell_open_at_a_net_round_is_never_closed_past_it() {
    let mut wrong = Vec::new();
    let mut whole = Vec::new();
    for (what, b) in whole_and_split() {
        let faces = rounds(&b);
        let mut case = 0;
        for (long, by) in [(2.0, 1.0), (1.0, 1.0001), (1.0, 2.0)] {
            let net = stretched(&b, [long, by, 1.0], 0.0);
            assert!(matches!(
                net.face(faces[0]).unwrap().surface(),
                Surface::Nurbs(_)
            ));
            let a = 5.0 * by;
            for t in [0.5, 1.0, 1.4, 1.5, 2.5, 3.5, 4.5] {
                // the planes' crossings with (y / a)^2 + (z / 5)^2 = 1, as its angles
                let (u, v) = (a - t, 5.0 - t);
                let (top, side) = (asin(v / 5.0), 0.5 * PI - asin(u / a));
                let sharp = (16.0 * by - 2.0 * t) * (14.0 - 2.0 * t) - u * v;
                let inside = sharp
                    + if top > side {
                        2.5 * u * sin(side) + 0.5 * v * a * cos(top) + 2.5 * a * (top - side)
                    } else {
                        1.25 * a * PI
                    };
                let solid = 30.0 * long * (16.0 * by * 14.0 - 5.0 * a + 1.25 * a * PI);
                let want = solid - (30.0 * long - 2.0 * t) * inside;
                let what = format!("{what}, by {long} and {by}, wall {t}");
                match shelled(&net, &faces, t) {
                    Ok(made) => {
                        let (v, sound) = (vol(&made), class(&made, Scope::Full));
                        if sound != Class::Solid || (v - want).abs() > 1e-9 * want {
                            wrong.push(format!("{what}: {sound:?}, {v} for {want}"));
                        }
                        let n = made.faces().count();
                        if faces.len() == 1 {
                            whole.push(n);
                        } else if n != whole[case] + if top > side { 1 } else { 2 } {
                            let one = whole[case];
                            wrong.push(format!("{what}: {n} faces, {one} with the round whole"));
                        }
                        case += 1;
                    }
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The block with its round split at 11, a wall of 1 leaving the lower piece whole: as a cylinder, a
/// cylinder's nets (twice as long) and an elliptic one's (twice as wide).
fn split_at_11() -> Vec<(&'static str, Brep, Vec<FaceId>)> {
    let whole = rounded_block();
    let b = split(&whole, &rounds(&whole), [0.0, 0.0, 11.0], [0.0, 0.0, 1.0]);
    let halves = rounds(&b);
    assert_eq!(halves.len(), 2);
    let by = |[x, y]: [f64; 2]| stretched(&b, [x, y, 1.0], 0.0);
    [
        ("cylinder", b.clone()),
        ("long", by([2.0, 1.0])),
        ("wide", by([1.0, 2.0])),
    ]
    .map(|(what, b)| (what, b, halves.clone()))
    .into()
}

/// A face that is not the body's, or one given twice, is refused though the round's pieces are joined:
/// either piece, the one the join takes away too.
#[test]
fn a_split_round_open_with_a_wrong_pick_is_refused() {
    for (what, b, halves) in split_at_11() {
        assert!(shelled(&b, &halves, 1.0).is_ok(), "{what}");
        // a face only a further split of the body has
        let gone = {
            let more = split(
                &b,
                &on(&b, |s| matches!(s, Surface::Plane(_))),
                [0.1; 3],
                [1.0, 0.0, 0.0],
            );
            let new = more.faces().map(scx_brep::Face::id);
            new.max().unwrap()
        };
        assert!(b.face(gone).is_none());
        let refused = |more: FaceId| {
            let open: Vec<FaceId> = halves.iter().copied().chain([more]).collect();
            match shelled(&b, &open, 1.0) {
                Err(OffsetError::Faces(e)) => e,
                other => panic!("{what}: {:?}", other.map(|b| vol(&b))),
            }
        };
        assert_eq!(
            refused(gone),
            OffsetFacesError::NoFace { face: gone },
            "{what}"
        );
        for &half in &halves {
            assert_eq!(
                refused(half),
                OffsetFacesError::Repeated { face: half },
                "{what}"
            );
        }
    }
}

/// The piece of a split round the cavity does not reach is named, whatever the round is held as: at a
/// wall of 1 the side's strip runs from 9 up to 12, or to 11.18 where the round is twice as wide, over
/// the lower piece, up to 11. On a net that is no cylinder no cause is claimed, only that it was not
/// opened.
#[test]
fn a_split_round_s_sealed_piece_is_named() {
    for (what, b, halves) in split_at_11() {
        let middle = |f: FaceId| {
            let face = b.face(f).unwrap();
            face.surface().point(face.uv_box().unwrap().mid()).z
        };
        let low = halves.iter().copied().find(|&f| middle(f) < 11.0).unwrap();
        let done = with_cx(|cx| shell(&b, &halves, mm(-1.0), Join::Extend, cx)).unwrap();
        let said: Vec<_> = (done.report.warnings.iter())
            .filter_map(|w| match w.kind {
                WarningKind::PickNotHonoured { why } => Some((w.entity, why)),
                _ => None,
            })
            .collect();
        let why = if what == "wide" {
            NotHonoured::ShellNotOpened
        } else {
            NotHonoured::ShellSealed
        };
        let want = [(Entity::Face(low), why)];
        assert_eq!(said, want, "{what}");
    }
}
