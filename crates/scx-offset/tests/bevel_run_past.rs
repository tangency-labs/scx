// Written for solidcorex. Apache-2.0.
//! PF11324: a block's end wall moved in past a bevel's upper edge by a hair, with a ball or a bore
//! cut into the bevel. The space swept has the bevel's plane run on over the body's top, up to a
//! third of the hair above it, and its own end wall the hair away. The strip of the top beside
//! that wall is in the space: read at a point 2e-3 mm off the strip, beyond the wall, it was out
//! of it, and the move was refused. The body left is the plain block, whatever stood in the
//! bevel, its volume by hand.

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_local::Motion;
use scx_make::{Span, cylinder, extrude, sphere};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::direct::move_faces;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// How far the bevel runs along the top.
const RUN: f64 = 3.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// What is cut into the bevel.
#[derive(Debug, Clone, Copy)]
enum Cut {
    Ball,
    Bore,
}

/// The block, 20 each way about the origin, its upper edge at x = 10 bevelled [`RUN`] along the top
/// and `drop` down the end, less a ball or an upright bore of radius 0.2 at the bevel's middle.
fn part(drop: f64, cut: Cut) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let p = [
        [-10.0, -10.0],
        [10.0, -10.0],
        [10.0, 10.0 - drop],
        [10.0 - RUN, 10.0],
        [-10.0, 10.0],
    ];
    let q = |&[x, z]: &[f64; 2]| Point2::new(x, z);
    let next = p.iter().cycle().skip(1);
    let sides = (p.iter().zip(next))
        .map(|(a, b)| Segment::line(q(a), q(b)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let block = extrude(
        &region,
        &f,
        Span::new(mm(-10.0), mm(10.0)),
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let upright = |z: f64| {
        let at = Point3::new(10.0 - RUN / 2.0, 0.0, z);
        Frame::new(at, Vec3::Z, Vec3::X).unwrap()
    };
    let tool = match cut {
        Cut::Ball => {
            sphere(&upright(10.0 - drop / 2.0), mm(0.2), &mut plain.cx(&doc))
                .unwrap()
                .body
        }
        Cut::Bore => {
            cylinder(&upright(-11.0), mm(0.2), mm(22.0), &mut plain.cx(&doc))
                .unwrap()
                .body
        }
    };
    boolean(&block, &tool, BooleanOp::Subtract, &mut plain.cx(&doc))
        .unwrap()
        .body
}

/// The part's end at x = 10 moved in to `past` beyond the bevel's upper edge.
fn moved(part: &Brep, past: f64, proofs: Proofs, at: &str) -> Brep {
    let end = part
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().x.abs() > 0.999 && p.frame().origin().x > 9.0)
        })
        .unwrap()
        .id();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    move_faces(part, &[end], Motion::Offset(mm(-(RUN + past))), &mut cx)
        .unwrap_or_else(|e| panic!("{at}: {e:?}"))
        .body
}

/// The lost clearances `lost`, and a clearance on each side of them that was built before.
fn the_plain_block_is_left(drop: f64, lost: &[f64], built: [f64; 2]) {
    let doc = Document::default();
    for cut in [Cut::Ball, Cut::Bore] {
        let part = part(drop, cut);
        for &past in built.iter().chain(lost) {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let at = format!("{cut:?}, bevel {RUN} x {drop}, {past:e} past, {proofs:?}");
                let body = moved(&part, past, proofs, &at);
                let mut plain = PlainCx::new();
                let full = scx_check::Scope::Full;
                let found = scx_check::check(&body, &mut plain.cx(&doc), full).unwrap();
                assert!(
                    found.is_clean(),
                    "{at}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
                assert_eq!(body.faces().len(), 6, "{at}");
                let volume = scx_mass::volume(
                    &body,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let want = 400.0 * (20.0 - RUN - past);
                assert!(
                    (volume - want).abs() <= 1e-9 * want,
                    "{at}: {volume} for {want}"
                );
            }
        }
    }
}

#[test]
fn an_end_moved_a_hair_past_a_bevel_three_by_one_leaves_the_plain_block() {
    the_plain_block_is_left(1.0, &[1.5e-5, 2e-5, 2.5e-5, 3e-5], [1.1e-5, 5e-5]);
}

#[test]
fn an_end_moved_a_hair_past_a_bevel_three_by_a_quarter_leaves_the_plain_block() {
    the_plain_block_is_left(
        0.25,
        &[1.1e-5, 1.5e-5, 2e-5, 3e-5, 5e-5, 1e-4],
        [1e-5, 1e-3],
    );
}
