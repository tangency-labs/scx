// Written for solidcorex. Apache-2.0.
//! Row `PF10570`: feet and mouths over the smooth seam of domes other than a half ball on a
//! cylinder (that one is `foot_over_a_dome_seam.rs`), rounded and chamfered in Sample mode: a
//! ball on a cone, whose seam is a small circle of the ball, and the wide ball of a dished end
//! on its knuckle, a torus. Each volume is the space between the rolling ball (or its chord)
//! and the two walls, integrated along the path of the ball's centre apart from the kernel.
//! Each was refused before the ball's circle had a fence.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Proofs, Scratch, Settings};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_make::{Turn, cylinder, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::relations;

use crate::sc::b5::{full_clean_sampled, with_settings};
use crate::sc::mm;

const fn sampled() -> Settings {
    Settings::new().with_proofs(Proofs::Sample)
}

fn turned(profile: Vec<Segment>) -> Brep {
    let up = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    with_settings(&sampled(), |cx| {
        let res = scx_brep::Document::default().resolution();
        let region = Region::new(profile, vec![], res).unwrap();
        revolve(&region, &up, Turn::Full, cx).unwrap().body
    })
}

/// A ball of radius 20 at height 30 on the cone that touches it 10 degrees above its middle.
fn on_a_cone() -> Brep {
    let p = Point2::new;
    let (sin, cos) = fmath::sincosd(10.0);
    let seam = p(20.0 * cos, 30.0 + 20.0 * sin);
    let foot = p(seam.x + seam.y * sin / cos, 0.0);
    let (low, top) = (p(0.0, 0.0), p(0.0, 50.0));
    turned(vec![
        Segment::line(low, foot),
        Segment::line(foot, seam),
        Segment::arc(p(0.0, 30.0), seam, top, Sense::Forward),
        Segment::line(top, low),
    ])
}

/// A dished end: a cylinder of radius 20 to height 30, a knuckle of radius 8, and a ball of
/// radius 30 the knuckle touches from within.
fn dished() -> Brep {
    let p = Point2::new;
    let rise = (22f64 * 22.0 - 12.0 * 12.0).sqrt();
    let centre = 30.0 - rise;
    let seam = p(12.0 + 8.0 * 12.0 / 22.0, 30.0 + 8.0 * rise / 22.0);
    let (low, side) = (p(0.0, 0.0), p(20.0, 0.0));
    let (rim, top) = (p(20.0, 30.0), p(0.0, centre + 30.0));
    turned(vec![
        Segment::line(low, side),
        Segment::line(side, rim),
        Segment::arc(p(12.0, 30.0), rim, seam, Sense::Forward),
        Segment::arc(p(0.0, centre), seam, top, Sense::Forward),
        Segment::line(top, low),
    ])
}

/// A pipe of radius 5 from `(0, 0, z)`, leaning `lean` degrees up from the x axis, joined to
/// `body` or cut from it, and the edges where its wall meets `body`'s: those on the pipe between
/// its ends.
fn piped(body: &Brep, z: f64, lean: f64, op: BooleanOp) -> (Brep, Vec<EdgeId>) {
    let (sin, cos) = fmath::sincosd(lean);
    let (o, d) = (Point3::new(0.0, 0.0, z), Vec3::new(cos, 0.0, sin));
    let made = with_settings(&sampled(), |cx| {
        let f = Frame::new(o, d, Vec3::Y).unwrap();
        let pipe = cylinder(&f, mm(5.0), mm(40.0), cx).unwrap().body;
        boolean(body, &pipe, op, cx).unwrap().body
    });
    let on = |p: Point3| {
        let v = p - o;
        let along = v.dot(d);
        along > 1.0 && along < 39.0 && ((v - d * along).length() - 5.0).abs() < 1e-5
    };
    let foot = made.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
            let t = f64::from(i) / 8.0;
            on(curve.point(interval.min() + (interval.max() - interval.min()) * t))
        }),
        EdgeShape::Collapsed => false,
    });
    let foot: Vec<_> = foot.map(scx_brep::Edge::id).collect();
    // the pipe's own seam runs out to its end; the foot is cut at the dome's seam and the pipe's
    assert!(foot.len() >= 4, "{}", foot.len());
    (made, foot)
}

fn volume_of(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The round (or chamfer over the ball's chord) of radius 2 changes the volume by `want` mm3.
fn changes_by(body: &Brep, edges: Vec<EdgeId>, section: Section, want: f64) {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section,
    };
    let made = with_settings(&sampled(), |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    });
    let made = made.unwrap_or_else(|e| panic!("{e:?}")).done.body;
    full_clean_sampled(&made, "over the seam");
    let got = volume_of(&made) - volume_of(body);
    assert!((got - want).abs() <= 1e-4, "{got} against {want}");
}

#[test]
fn a_pipe_s_foot_is_rounded_over_the_seam_of_a_ball_on_a_cone() {
    let (body, foot) = piped(&on_a_cone(), 33.5, 0.0, BooleanOp::Union);
    changes_by(&body, foot, Section::Circle, 19.354_225);
}

#[test]
fn a_bore_s_mouth_is_rounded_over_the_seam_of_a_ball_on_a_cone() {
    let (body, mouth) = piped(&on_a_cone(), 33.5, 0.0, BooleanOp::Subtract);
    changes_by(&body, mouth, Section::Circle, -63.920_456);
}

#[test]
fn a_pipe_s_foot_is_rounded_over_the_seam_of_a_dished_end() {
    let (body, foot) = piped(&dished(), 13.0, 57.0, BooleanOp::Union);
    changes_by(&body, foot, Section::Circle, 13.310_220);
}

#[test]
fn a_mirrored_pipe_s_foot_is_chamfered_over_the_seam_of_a_dished_end() {
    let (body, foot) = piped(&dished(), 13.0, 57.0, BooleanOp::Union);
    let body = relations::moved(&body, &relations::mirrored()).unwrap();
    changes_by(&body, foot, Section::Chord, 33.623_747);
}
