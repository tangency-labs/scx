// Written for solidcorex. Apache-2.0.
//! `offset_faces` on NURBS faces (research 80 `OF3n`): bodies whose faces are NURBS images of
//! planes and cylinders, offset face by face. Each face goes on the certified net of its
//! procedural offset, its edges are met by the general intersection, and the result is held
//! to the closed form of the analytic body it images: the volume within the area times the
//! approximation tolerance (every face lies within it of the true offset), the check, and equal
//! record bytes on a second run.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn off(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
}

/// Offsets, then holds the result to the closed-form volume `want` within `area` times the
/// approximation tolerance, the check and a second run's bytes.
fn offset(b: &Brep, asks: &[(FaceId, f64)], want: f64, area: f64) -> Brep {
    let done = off(b, asks).unwrap();
    let got = vol(&done.body);
    let bar = area * doc().resolution().approx().mm();
    assert!((got - want).abs() <= bar, "{got} != {want} (bar {bar})");
    assert_eq!(class(&done.body), Class::Solid);
    let again = off(b, asks).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn all(faces: &[FaceId], d: f64) -> Vec<(FaceId, f64)> {
    faces.iter().map(|&f| (f, d)).collect()
}

/// `b` with each of `faces` put on the NURBS image of its surface over its own box: the same
/// body, every edge refitted onto the images.
fn nurbs_image(b: &Brep, faces: &[FaceId]) -> Brep {
    let (mut budget, stop, d0) = (Budget::unlimited(), Stop::new(), doc());
    let mut d = b.edit();
    for &f in faces {
        let face = b.face(f).unwrap();
        let n = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(n));
    }
    for &f in faces {
        d.write_pcurves_fitting(f, &d0, scx_brep::op::Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    let out = d.finish(&d0).map_err(|u| u.cause).unwrap().0;
    for &f in faces {
        assert!(matches!(out.face(f).unwrap().surface(), Surface::Nurbs(_)));
    }
    assert_eq!(class(&out), Class::Solid);
    out
}

/// A cube of side `a` whose top, bottom and two opposite sides are NURBS images (every
/// vertex keeps one analytic side), and its six faces.
fn block_image(a: f64) -> (Brep, Vec<FaceId>) {
    let m = scx_make::block(
        &plain(),
        [mm(a), mm(a), mm(a)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let mut f = vec![m.faces.bottom, m.faces.top];
    f.extend(m.faces.sides);
    let b = nurbs_image(&m.body, &[f[0], f[1], f[2], f[4]]);
    (b, f)
}

#[test]
fn a_nurbs_block_offset_by_d_is_the_block_grown_by_2d() {
    let (b, faces) = block_image(10.0);
    for d in [1.0, -1.5] {
        let a = 10.0 + 2.0 * d;
        offset(&b, &all(&faces, d), a * a * a, 6.0 * a * a);
    }
}

#[test]
fn a_nurbs_top_moves_out_and_its_sides_are_met_past_their_domain() {
    // Only the top moves: its NURBS and analytic neighbours end at z = 10 and are continued
    // to meet it at z = 12, the top on its net.
    let (b, faces) = block_image(10.0);
    offset(
        &b,
        &[(faces[1], 2.0)],
        100.0 * 12.0,
        2.0 * 100.0 + 4.0 * 120.0,
    );
}

#[test]
fn an_all_nurbs_block_offset_by_d_is_the_block_grown_by_2d() {
    // Every face a NURBS image: each new vertex is where a traced (NURBS) edge meets a third
    // NURBS net, a NURBS curve against a NURBS surface (searched since 80 BO23g).
    let m = scx_make::block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let mut f = vec![m.faces.bottom, m.faces.top];
    f.extend(m.faces.sides);
    let b = nurbs_image(&m.body, &f);
    offset(&b, &all(&f, 1.0), 12.0 * 12.0 * 12.0, 6.0 * 12.0 * 12.0);
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The minor segment of the disc of radius `r` beyond a chord at `h` from its centre.
fn segment(r: f64, h: f64) -> f64 {
    r * r * scx_num::fmath::acos(h / r) - h * (r * r - h * h).sqrt()
}

/// The minor segment of the radius-20 disc beyond its chord of half-angle `half` (an arc of
/// `2 half`), extruded 8: its arc wall on a rational NURBS cylinder image and its caps on
/// NURBS plane images, the chord's wall a plane; every face offset by each of `ds`. The arc
/// goes to radius 20 + d and the chord out by d, so the section is the segment of radius
/// 20 + d beyond a chord at 20 cos(half) - d, and the height is 8 + 2 d.
fn segment_prism(half: f64, ds: &[f64]) {
    let r = 20.0;
    let h = r * scx_num::fmath::cos(half);
    let c = r * scx_num::fmath::sin(half);
    let segs = vec![
        Segment::arc(p(0.0, 0.0), p(c, h), p(-c, h), Sense::Forward),
        Segment::line(p(-c, h), p(c, h)),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let made = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let mut faces = vec![made.faces.start, made.faces.end];
    faces.extend(made.faces.walls[0].iter().copied());
    let wall = made.faces.walls[0][0];
    assert!(matches!(
        made.body.face(wall).unwrap().surface(),
        Surface::Cylinder(_)
    ));
    let b = nurbs_image(&made.body, &[faces[0], faces[1], wall]);
    for &d in ds {
        let (rr, hh, len) = (r + d, h - d, 8.0 + 2.0 * d);
        let sect = segment(rr, hh);
        let arc = 2.0 * scx_num::fmath::acos(hh / rr) * rr;
        let chord = 2.0 * (rr * rr - hh * hh).sqrt();
        offset(
            &b,
            &all(&faces, d),
            sect * len,
            2.0 * sect + (arc + chord) * len,
        );
    }
}

#[test]
fn a_segment_prism_with_a_nurbs_wall_offset_by_d() {
    // A 60 degree arc: its corners (30 degrees inside) run d cot(15 degrees) = 3.7 d past
    // the wall, within its margin (PT80).
    segment_prism(PI / 6.0, &[1.0, -0.5]);
}

#[test]
fn a_sharp_corner_is_met_within_the_walls_margin() {
    // A 40 degree arc: its corners (20 degrees inside) run d cot(10 degrees) = 5.7 d past
    // the wall; the margin reads that reach at the corners, so one net holds it (PT80).
    segment_prism(PI / 9.0, &[1.0]);
}
