// Written for solidcorex. Apache-2.0.
//! Row `PF13604`: a round whose ball folds over itself past the end of its edge, on the part of the
//! round its face keeps.
//!
//! A pocket's upright corner leans, and is rounded together with the two edges of the mouth that meet
//! there. The mouth's round goes round the upright's. Both of radius `r`, its ball's centre runs on a
//! tube of radius `2 r` about the upright's axis, cut by a plane: an ellipse, whose tightest radius is
//! `2 r cos(lean)`. Leaning more than 60 degrees that is less than `r`, and the ball folds where it
//! comes to the ellipse's end. `roll` turns the pocket about its upright, and so says where along the
//! round that is: on the edge itself (refused before this row), past the edge's end (built with a face
//! that lay over itself), or not on the round at all.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Blended, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Finding, Scope};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A block 80 by 80 by 12 under `z = 0` with a pocket 9 by 9 and 6 deep, `size` times as large. The
/// pocket's upright through the origin leans by `lean` degrees towards x; it opens towards y, and is turned
/// from there by `roll` about the upright. `mirrored` in `y`. And the three edges that meet at the
/// origin.
fn pocket([lean, roll]: [f64; 2], size: f64, mirrored: bool) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let corner = Frame::new(
        Point3::new(-40. * size, -40. * size, -12. * size),
        Vec3::Z,
        Vec3::X,
    )
    .unwrap();
    let sides = [80., 80., 12.].map(|x| mm(x * size));
    let block = scx_make::block(&corner, sides, &mut cx).unwrap().body;
    let (sin, cos) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
    let along = Vec3::new(sin, 0., cos);
    // square to the upright, over it
    let over = Vec3::new(-cos, 0., sin);
    let q = roll.to_radians();
    let out = over * fmath::cos(q) + along.cross(over) * fmath::sin(q);
    let side = along.cross(out);
    let x = (out + side) * -fmath::cos(45_f64.to_radians());
    // the mirror image of the one side is the other side of the image
    let y = along.cross(x);
    let x = if mirrored {
        Vec3::new(y.x, -y.y, y.z)
    } else {
        x
    };
    let deep = 6. / cos * size;
    let at = Frame::new(Point3::ORIGIN - along * deep, along, x).unwrap();
    let wide = mm(9. * size);
    let tool = scx_make::block(&at, [wide, wide, mm(deep + 40. * size)], &mut cx)
        .unwrap()
        .body;
    let body = boolean(&block, &tool, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let meets = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()]
            .iter()
            .any(|&t| curve.point(t).distance(Point3::ORIGIN) < 1e-6),
        EdgeShape::Collapsed => false,
    };
    let edges: Vec<EdgeId> = body.edges().filter(meets).map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 3);
    (body, edges)
}

fn rounded(
    (body, edges): &(Brep, Vec<EdgeId>),
    r: f64,
    settings: &Settings,
    stop: &Stop,
) -> (Result<Blended, InsertError>, u64) {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let got = {
        let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        blend(body, &[ask], &mut cx)
    };
    (got, scratch.charged())
}

fn under(proofs: Proofs) -> Settings {
    let mut settings = Settings::new();
    settings.proofs = proofs;
    settings
}

/// Built, and no face of it lies over itself.
fn unfolded(part: &(Brep, Vec<EdgeId>), got: Result<Blended, InsertError>) {
    let body = got.unwrap().done.body;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let check =
        scx_check::check_edit(&body, &part.0, None, &mut plain.cx(&doc), Scope::Feature).unwrap();
    let folds = |f: &Finding| matches!(f, Finding::FaceFolds { .. });
    assert!(!check.list.iter().any(folds), "{:?}", check.list);
    assert!(check.list.is_empty(), "{:?}", check.list);
}

/// The size asked, of a refusal that the ball folds, and that it names no size that is not smaller.
fn folds(got: Result<Blended, InsertError>) -> f64 {
    match got {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::BallFolds { radius, fits, .. },
            ..
        })) => {
            assert!(fits.is_none_or(|f| f > 0. && f < radius), "{fits:?}");
            radius
        }
        Err(e) => panic!("{e:?}"),
        Ok(_) => panic!("built"),
    }
}

#[test]
fn a_mouth_s_round_that_folds_past_its_edge_s_end_is_refused() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for at in [[62., -40.], [70., -40.], [70., -35.], [80., -35.]] {
            let part = pocket(at, 1., false);
            let (got, _) = rounded(&part, 0.2, &under(proofs), &Stop::new());
            assert_eq!(folds(got), 0.2, "{at:?}");
        }
    }
}

#[test]
fn the_same_pocket_turned_away_or_less_slanted_is_still_rounded() {
    for at in [[50., -45.], [65., 0.], [70., -30.], [80., -30.]] {
        let part = pocket(at, 1., false);
        let (got, _) = rounded(&part, 0.2, &under(Proofs::Sample), &Stop::new());
        unfolded(&part, got);
    }
}

/// A fold is a matter of the shape alone: not of its size, its hand or the order of the picks.
#[test]
fn a_fold_past_the_end_is_found_at_any_size_and_either_hand() {
    for size in [0.5, 4.] {
        for mirrored in [false, true] {
            for (roll, refused) in [(-40., true), (-30., false)] {
                let mut part = pocket([70., roll], size, mirrored);
                part.1.reverse();
                let (got, _) = rounded(&part, 0.2 * size, &under(Proofs::Sample), &Stop::new());
                if refused {
                    assert_eq!(folds(got), 0.2 * size);
                } else {
                    unfolded(&part, got);
                }
            }
        }
    }
}

/// What the faces are asked is paid for: what it took is enough, much less runs out, and a
/// stop is a stop.
#[test]
fn a_short_grant_and_a_stop_come_out_as_themselves() {
    let part = pocket([70., -30.], 1., false);
    let mut settings = under(Proofs::Sample);
    let (got, charged) = rounded(&part, 0.2, &settings, &Stop::new());
    unfolded(&part, got);
    settings.budget = charged;
    assert!(rounded(&part, 0.2, &settings, &Stop::new()).0.is_ok());
    for limit in [0, charged / 4, charged / 2, charged * 3 / 4] {
        settings.budget = limit;
        let short = rounded(&part, 0.2, &settings, &Stop::new()).0;
        assert_eq!(short.map(|_| ()).unwrap_err().kind(), ErrorKind::Exhausted);
    }
    let stop = Stop::new();
    stop.set();
    let stopped = rounded(&part, 0.2, &under(Proofs::Sample), &stop).0;
    assert_eq!(
        stopped.map(|_| ()).unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}
