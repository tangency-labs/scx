// Written for solidcorex. Apache-2.0.
//! The work and the stops of [`closed_walls_face_out`] on walls that look out and on walls that
//! look in (row `PF11954`). The sides themselves are scx-offset's `closed_sheet_side` tests.
#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;

use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::{Stop, Stopped};
use scx_num::vector2d::Point2;

use super::*;
use crate::{Path, PathFrame, Piece, Shape};

/// The sides of [`ring`]'s section: as many faces, and twice as many edges.
const SIDES: u32 = 100;

/// A ring of radius 40 whose section is a regular polygon of 100 sides, so that its edges and
/// faces take more than one look each; its profile and plane, and the path's direction.
fn ring() -> (Brep, Polycurve, Frame, Vec3) {
    let doc = Document::default();
    let at: Vec<Point2> = (0..SIDES)
        .map(|k| {
            let (s, c) = scx_num::fmath::sin_cos(TAU * f64::from(k) / f64::from(SIDES));
            Point2::new(5.0 * c, 5.0 * s)
        })
        .collect();
    let sides = at.iter().zip(at.iter().cycle().skip(1));
    let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
    let profile = Polycurve::new(sides, doc.resolution()).unwrap();
    let start = Point3::new(40.0, 0.0, 0.0);
    let plane = Frame::new(start, Vec3::Y, Vec3::X).unwrap();
    let round = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start,
        angle: TAU,
    };
    let path = Path::new(&[round], doc.resolution()).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = crate::sweep_open(&profile, &plane, &path, &plain, &mut cx).unwrap();
    (made.body, profile, plane, Vec3::Y)
}

/// Asked with the path's direction turned round, walls that look out are read as looking in.
fn both(ask: impl Fn(&str, &Brep, &Polycurve, &Frame, Vec3)) {
    let (body, profile, plane, along) = ring();
    ask("out", &body, &profile, &plane, along);
    ask("in", &body, &profile, &plane, -along);
}

#[test]
fn a_stop_at_any_step_ends_it() {
    both(|name, body, profile, plane, along| {
        let doc = Document::default();
        let run = |stop_at: usize| {
            let mut asked = 0;
            let mut pay = |_| {
                asked += 1;
                if asked == stop_at {
                    Err(Stopped.into())
                } else {
                    Ok(())
                }
            };
            let made = face_out(body.clone(), profile, plane, (along, 0.0), doc, &mut pay);
            (made.map(|_| ()), asked)
        };
        let (made, steps) = run(usize::MAX);
        assert!(made.is_ok(), "{name}: {made:?}");
        // the profile, then the edges in parts; to turn, the list of faces, three for each and the end
        let looked = 1 + body.edges().len().div_ceil(AT_ONCE);
        let turned = 2 + 3 * body.faces().len();
        assert!(looked > 3 && body.faces().len() > AT_ONCE, "{name}");
        let all = if name == "out" {
            looked
        } else {
            looked + turned
        };
        assert_eq!(steps, all, "{name}");
        for k in 1..=steps {
            assert_eq!(run(k), (Err(MakeError::Stopped(Stopped)), k), "{name}");
        }
    });
}

#[test]
fn it_builds_on_the_work_it_reports_and_on_no_less() {
    both(|name, body, profile, plane, along| {
        let doc = Document::default();
        let run = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let stop = Stop::new();
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = closed_walls_face_out(body.clone(), profile, plane, (along, 0.0), &mut cx);
            (made.map(|_| ()), scratch.charged())
        };
        let (made, work) = run(u64::MAX);
        assert!(made.is_ok() && work > 0, "{name}: {made:?}");
        assert_eq!(run(work).0, Ok(()), "{name}");
        for short in [0, 1, work / 2, work - 1] {
            let (made, _) = run(short);
            assert!(
                matches!(made, Err(MakeError::Unsupported(Unsupported::SideWork(_)))),
                "{name} on {short} of {work}: {made:?}"
            );
        }
    });
}

/// A closed sheet that records its inside has the outside for its up side whichever way its faces
/// look, so neither maker's rule turns one that looks in (row `PF12274`).
#[test]
fn a_sheet_that_records_its_inside_is_left_as_it_is() {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ten = scx_num::units::Length::from_mm(10.0);
    let solid = crate::block(&plane, [ten; 3], &mut cx).unwrap().body;
    let faces: Vec<FaceId> = solid.faces().map(scx_brep::Face::id).collect();
    let mut draft = solid.edit();
    for r in solid.regions().filter(|r| r.is_solid()) {
        draft.region_mut(r.id()).unwrap().solid = false;
    }
    assert!(draft.turn_over(&doc, &faces).unwrap().is_some());
    let looks_in = draft.finish(&doc).unwrap().0;
    let at = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]].map(|[x, y]| Point2::new(x, y));
    let sides = at.iter().zip(at.iter().cycle().skip(1));
    let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
    let profile = Polycurve::new(sides, doc.resolution()).unwrap();
    let by_profile = face_by_profile(&looks_in, &plane, &profile, &mut cx).unwrap();
    let out = |along| (along, 0.0);
    let up = closed_walls_face_out(looks_in.clone(), &profile, &plane, out(Vec3::Z), &mut cx);
    let down = closed_walls_face_out(looks_in.clone(), &profile, &plane, out(-Vec3::Z), &mut cx);
    for (name, got) in [
        ("profile", by_profile),
        ("up", up.unwrap()),
        ("down", down.unwrap()),
    ] {
        let same = looks_in
            .faces()
            .map(scx_brep::Face::record)
            .eq(got.faces().map(scx_brep::Face::record));
        assert!(same, "{name}");
    }
}
