// Written for solidcorex. Apache-2.0.
//! Row `PF8806`: a round on the start edge of a coil joined to a cylinder, where the coil runs on
//! past its own start. The cylinder's face winds under the coil, two turns of it, and the check of
//! what the round crosses never came back.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const OUTER: f64 = 22.0;
const TALL: f64 = 4.0;
const R: f64 = 0.5;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The coil of a square of 4 about `z`, from 18 to 22 out and `turns` round at pitch 8, joined to a
/// cylinder of radius 19 whose seam stands `seam` round from the coil's start.
fn joined(turns: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let h = 0.5 * TALL;
    let c = [(18.0, -h), (OUTER, -h), (OUTER, h), (18.0, h)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let profile = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let helix = Helix {
        pitch: 8.0,
        turns,
        law: &[],
    };
    let coil = sweep_helix(&profile, &plane, Point3::ORIGIN, Vec3::Z, &helix, cx).unwrap();
    let foot = Frame::new(
        Point3::new(0.0, 0.0, -15.0),
        Vec3::Z,
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    );
    let (r, tall) = (Length::from_mm(19.0), Length::from_mm(60.0));
    let rod = scx_make::cylinder(&foot.unwrap(), r, tall, cx).unwrap();
    boolean(&rod.body, &coil.body, BooleanOp::Union, cx)
        .unwrap()
        .body
}

/// The round takes the same corner off at any number of turns. At every height it is the corner of a
/// disc of `OUTER` cut along a radius, and the coil is `TALL` high at every angle: with `t` the angle
/// to where the ball touches the wall and `x` how far out its centre is, the corner is the disc's
/// sector to `t` less the triangle to the ball's centre and the ball's own sector.
#[test]
fn a_round_on_a_coils_start_is_built_where_the_coil_passes_over_it() {
    let t = fmath::asin(R / (OUTER - R));
    let x = (OUTER - R) * fmath::cos(t);
    let corner = 0.5 * (OUTER * OUTER * t - x * R - R * R * (FRAC_PI_2 + t));
    for seam in [0.0, 0.6131] {
        for turns in [1.0, 1.25, 1.5] {
            let body = joined(turns, seam);
            let start = Point3::new(OUTER, 0.0, 0.0);
            let edges = body
                .edges()
                .filter(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - start).length() < 1e-3
                    }
                    EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .collect::<Vec<_>>();
            assert_eq!(edges.len(), 1, "{turns} {seam}");
            let ask = BlendAsk {
                edges,
                size: Size::Radius(Length::from_mm(R)),
                section: Section::Circle,
            };
            let doc = Document::default();
            let done = blend(&body, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
            let off = vol(&body) - vol(&done.done.body);
            assert!(
                (off - TALL * corner).abs() < 2e-5,
                "{turns} {seam}: {off} for {}",
                TALL * corner
            );
        }
    }
}
