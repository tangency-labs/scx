// Written for solidcorex. Apache-2.0.

//! Row `PF9237`: a face's loop that starts on the seam of its wall's net starts there by rounding
//! alone, a few ulps before the net begins as often as after. The check that no loop of a blended
//! face was left outside it asked whether that point lies in the face, and a point before the net's
//! start lies in no part of it: a round whose rail keeps clear of the rim was refused `Consumed`.
//!
//! The part is a pipe of radius 20 along x, from -50 to 50, with a branch of radius 8 up z to 40,
//! rounded 3 where they meet. The branch's mouth is one loop of the pipe's wall and the pipe's two
//! rims, through its seam, are another. Its volume is SolidCraft's `cov-fillet-tee-pipe` case's: the
//! pipes' own `129767.064584659383` and the `62.888321009560` the round adds, each an integral
//! written out exactly and taken by Gauss' rule.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use crate::sc::{mm, sound, union, vol};

const SHARP: f64 = 129_767.064_584_659_383;
const ROUND: f64 = 62.888_321_009_560;

/// The tee, the pipe's seam at `seam` degrees about x from +y toward +z.
fn tee(seam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let along = Frame::new(Point3::new(-50.0, 0.0, 0.0), Vec3::X, Vec3::new(0.0, c, s)).unwrap();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let pipe = made::cylinder(&along, mm(20.0), mm(100.0), &doc).unwrap();
    let branch = made::cylinder(&up, mm(8.0), mm(40.0), &doc).unwrap();
    union(&pipe.body, &branch.body)
}

/// The edges on both walls: 8 from the branch's axis and 20 from the pipe's, at their middles.
fn mouth(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (fmath::hypot(p.x, p.y) - 8.0).abs() < 1e-6
                    && (fmath::hypot(p.y, p.z) - 20.0).abs() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `b` with the pipe's net begun `late` past where its rims start on the seam: its first knots along
/// the turn moved by that.
fn begun_late(b: &Brep, late: f64) -> Brep {
    let wall = b
        .faces()
        .filter(|f| f.loops().len() == 2)
        .map(scx_brep::Face::id)
        .collect::<Vec<_>>();
    let [wall] = wall[..] else {
        panic!("one wall with a mouth: {wall:?}")
    };
    let Some(Surface::Nurbs(n)) = b.face(wall).map(scx_brep::Face::surface) else {
        panic!("the wall is a net")
    };
    let (along, across) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let first = along.knots()[0];
    let knots = along.knots().iter();
    let knots = knots.map(|&k| if k == first { k + late } else { k });
    let u = KnotVector::new(along.degree(), knots.collect()).unwrap();
    let moved = NurbsSurface::new(u, across.clone(), n.points().clone(), n.weights().cloned());
    let mut draft = b.edit();
    draft.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(moved.unwrap()));
    draft.finish(&Document::default()).unwrap().0
}

/// `b`'s mouth rounded 3: one solid, clean under the full check, and the case's volume. The round is
/// within 1e-5, the resolution, of the ball's surface, and no larger than its longest rail by its
/// arc: `2 pi 11 3 pi / 2`, 326 mm2.
fn rounds(what: &str, b: &Brep) {
    let doc = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: mouth(b),
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }];
    let out = blend_with(b, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    sound(what, &out);
    let (got, want) = (vol(&out), SHARP + ROUND);
    assert!((got - want).abs() < 326.0 * 1e-5, "{what}: {got}, {want}");
}

/// Seams all round the pipe, clear of the round: 35.12821 degrees is the case's own.
const SEAMS: [f64; 3] = [0.0, 35.128_21, 200.0];

#[test]
fn a_mouth_rounds_wherever_the_pipes_seam_is() {
    for seam in SEAMS {
        rounds(&format!("seam at {seam}"), &tee(seam));
    }
}

#[test]
fn a_mouth_on_the_pipes_net_rounds_wherever_its_seam_is() {
    for seam in SEAMS {
        let twin = scx_bodyq::nurbs_twin(&tee(seam), &[]).unwrap().body;
        rounds(&format!("net, seam at {seam}"), &twin);
        // the case's rims start 1.95e-14 before its net does
        let late = begun_late(&twin, 2e-14);
        rounds(&format!("net begun late, seam at {seam}"), &late);
    }
}
