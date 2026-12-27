// Written for solidcorex. Apache-2.0.
//! Rounds on the uprights where a bore tapered both ways from its middle cuts a cube's side
//! (row `PF9582`).
//!
//! The cube is 20, centred on the origin; the bore's axis is `(0, -10, z)`, in the cube's front,
//! its radius `m + |z| tan a`. Each half of the bore leaves two straight uprights on the front,
//! `x = +-(m + |z| tan a)`, and the two on one side meet at the waist, `z = 0`. A round of radius
//! `r` there touches the front along `x(z) = sqrt((m + |z| tan a + r / cos a)^2 - r^2)`, which
//! passes the cube's side `x = 10` before the end from `r = 1.7745` on (`m` 7.5, `a` 5 degrees).
//! The round is then cut at that side, and the two rounds on one side, each other's mirror
//! image, meet on the plane `z = 0`.
//!
//! The volumes are an independent quadrature of the balls' envelope over slices `z`, cut at
//! `x = 10` and at the mitre plane; the same to 3e-7 with 12 and 18 points along `z`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The cube less the bore of waist radius `m`, tapering `up` and `down` degrees each way, where
/// `place` puts it.
fn bored(doc: Document, m: f64, tapers: [f64; 2], place: &Frame) -> Brep {
    bored_from(doc, m, tapers, 270.0, place)
}

/// [`bored`], the bore's start line (its cones' seam) at `start` degrees round from +x, 90 the
/// cube's middle: the uprights are at 0 and 180, and 270 is in front of the cube.
fn bored_from(doc: Document, m: f64, [up, down]: [f64; 2], start: f64, place: &Frame) -> Brep {
    let slope = |a: f64| fmath::tan(a.to_radians());
    let profile = [
        (0.0, -12.0),
        (m + 12.0 * slope(down), -12.0),
        (m, 0.0),
        (m + 12.0 * slope(up), 12.0),
        (0.0, 12.0),
    ];
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&(ax, ay), &(bx, by))| Segment::line(Point2::new(ax, ay), Point2::new(bx, by)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = |x, y, z| place.to_world(Point3::new(x, y, z));
    let dir = |x, y, z| place.dir_to_world(Vec3::new(x, y, z));
    // the profile's height is the axis
    let (c, s) = match start {
        270.0 => (0.0, -1.0),
        a => (fmath::cos(a.to_radians()), fmath::sin(a.to_radians())),
    };
    let turned = Frame::new(at(0.0, -10.0, 0.0), dir(s, -c, 0.0), dir(c, s, 0.0)).unwrap();
    let bore = revolve(&region, &turned, Turn::Full, cx).unwrap().body;
    let corner = Frame::new(
        at(-10.0, -10.0, -10.0),
        dir(0.0, 0.0, 1.0),
        dir(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cube = scx_make::block(&corner, [Length::from_mm(20.0); 3], cx)
        .unwrap()
        .body;
    boolean(&cube, &bore, BooleanOp::Subtract, cx).unwrap().body
}

/// The edge whose middle is `q` in `place`.
fn edge(body: &Brep, place: &Frame, q: [f64; 3]) -> EdgeId {
    let q = place.to_world(Point3::new(q[0], q[1], q[2]));
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The four uprights: two at `x > 0`, then two at `x < 0`.
fn uprights(body: &Brep, m: f64, [up, down]: [f64; 2], place: &Frame) -> Vec<EdgeId> {
    let x = |a: f64| m + 5.0 * fmath::tan(a.to_radians());
    [
        [x(up), -10.0, 5.0],
        [x(down), -10.0, -5.0],
        [-x(up), -10.0, 5.0],
        [-x(down), -10.0, -5.0],
    ]
    .map(|q| edge(body, place, q))
    .to_vec()
}

fn round(
    doc: Document,
    body: &Brep,
    edges: &[EdgeId],
    r: f64,
    settings: &Settings,
) -> Result<Brep, InsertError> {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let done = blend(body, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
    assert!(report.list.is_empty(), "r {r}: {report:?}");
    Ok(done)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Every size on either side of the one whose rail reaches the cube's side, those whose rail is
/// off the front at the uprights' middles (2.4, 2.6; at 10 degrees 2) included. The pin builds
/// each at the same volume.
#[test]
fn rounds_past_the_cube_s_side_that_meet_at_the_waist_take_the_quadrature_s_volume() {
    let doc = Document::default();
    for (a, r, truth) in [
        (5.0, 1.77, 5_998.699_116_8),
        (5.0, 1.78, 5_998.502_487_5),
        (5.0, 2.0, 5_994.009_816_2),
        (5.0, 2.2, 5_989.675_094_8),
        (5.0, 2.4, 5_985.142_819_2),
        (5.0, 2.6, 5_980.454_579_9),
        (10.0, 1.0, 5_777.476_229_0),
        (10.0, 2.0, 5_760.114_263_7),
    ] {
        let body = bored(doc, 7.5, [a; 2], &Frame::WORLD);
        let edges = uprights(&body, 7.5, [a; 2], &Frame::WORLD);
        let done = round(doc, &body, &edges, r, &Settings::new())
            .unwrap_or_else(|e| panic!("{a} degrees r {r}: {e}"));
        let v = volume(&done);
        assert!((v - truth).abs() < 1e-6, "{a} degrees r {r}: {v}, {truth}");
        assert_eq!(done.faces().count(), 13, "{a} degrees r {r}");
    }
}

/// The two uprights of one side alone, on the cube turned in space and with promotion off: half
/// of what the four take away.
#[test]
fn one_side_s_two_rounds_take_half_on_a_turned_cube() {
    let doc = Document::default();
    let place = Frame::new(
        Point3::new(3.0, -4.0, 5.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap();
    let body = bored(doc, 7.5, [5.0; 2], &place);
    let edges = uprights(&body, 7.5, [5.0; 2], &place);
    let mut settings = Settings::new();
    settings.disable_geometry_promotion = true;
    let done = round(doc, &body, &edges[..2], 2.0, &settings).unwrap();
    let truth = 6_018.698_296_5 - 0.5 * (6_018.698_296_5 - 5_994.009_816_2);
    let v = volume(&done);
    assert!((v - truth).abs() < 1e-6, "{v}, {truth}");
}

/// Row `PF9920`: the bore's start line (its cones' seam) on an upright (0, 180 degrees), in the
/// strip its round covers on the wall (5, 175), just off it (-5) and clear of it (90). It is no
/// end of the wall, so each round is the one it is elsewhere: two on one side take half the
/// quadrature's, one alone what it takes with the start line in front of the cube
/// ([`a_lone_upright_past_the_side_ends_square_at_the_waist`]).
#[test]
fn a_bore_s_start_line_under_a_round_changes_nothing() {
    let doc = Document::default();
    let whole = 6_018.698_296_5;
    let pair = whole - 0.5 * (whole - 5_994.009_816_2);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for start in [0.0, 5.0, -5.0, 90.0, 175.0, 180.0] {
            let body = bored_from(doc, 7.5, [5.0; 2], start, &Frame::WORLD);
            let e = uprights(&body, 7.5, [5.0; 2], &Frame::WORLD);
            for (what, picks, truth) in [
                ("right", vec![e[0], e[1]], pair),
                ("left", vec![e[2], e[3]], pair),
                ("upper right", vec![e[0]], 6_012.505_727),
                ("upper left", vec![e[2]], 6_012.505_727),
            ] {
                let done = round(doc, &body, &picks, 2.0, &settings)
                    .unwrap_or_else(|x| panic!("{proofs:?}, start {start}, {what}: {x}"));
                let v = volume(&done);
                assert!(
                    (v - truth).abs() < 1e-5,
                    "{proofs:?}, start {start}, {what}: {v}, {truth}"
                );
            }
        }
    }
}

/// The waist rounded after the uprights, all at radius 2, its arc picked: the creases the
/// uprights' rounds meet along run on from it smoothly and are rounded with it. The volume is
/// the pin's.
#[test]
fn the_waist_is_rounded_after_the_uprights() {
    let doc = Document::default();
    let body = bored(doc, 7.5, [5.0; 2], &Frame::WORLD);
    let edges = uprights(&body, 7.5, [5.0; 2], &Frame::WORLD);
    let first = round(doc, &body, &edges, 2.0, &Settings::new()).unwrap();
    let arc = edge(&first, &Frame::WORLD, [0.0, -2.5, 0.0]);
    let done = round(doc, &first, &[arc], 2.0, &Settings::new()).unwrap();
    let v = volume(&done);
    assert!((v - 5_993.991_550_7).abs() < 1e-6, "{v}");
    assert_eq!(done.faces().count(), 14);
}

/// Tapers of 5 and 3 degrees are no mirror images: refused, never cut on a plane the two rounds
/// do not meet on. The pin refuses it too (`trim_leaks`).
#[test]
fn two_unlike_tapers_past_the_side_are_refused() {
    let doc = Document::default();
    let body = bored(doc, 7.5, [5.0, 3.0], &Frame::WORLD);
    let edges = uprights(&body, 7.5, [5.0, 3.0], &Frame::WORLD);
    let done = round(doc, &body, &edges, 2.0, &Settings::new());
    assert!(
        matches!(done, Err(InsertError::Unrolled { .. })),
        "{:?}",
        done.map(|b| volume(&b))
    );
}

/// Row `PF9673`: the waist rounded where the uprights' rounds are sampled, 1 after 1 as in the
/// design's lab case, and sizes on either side of it. The crease those two rounds meet along is
/// then a trace up to 5e-6 off both, and the waist's round crosses it at a graze, so its end's
/// two cuts must meet at the three surfaces' common point, not where the trace is crossed.
///
/// The volumes are the pin's (1 after 1: 6011.4916264), and scx's proved ones, equal to 1e-7. A
/// sampled body's crease, 1.4 long and 5e-6 off, moves each upright's rounds by less than 1e-5.
#[test]
fn the_waist_is_rounded_after_sampled_uprights() {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let body = bored(doc, 7.5, [5.0; 2], &Frame::WORLD);
    let edges = uprights(&body, 7.5, [5.0; 2], &Frame::WORLD);
    for (r, waists) in [
        (0.8, &[(0.8, 6_013.928_514_1)][..]),
        (0.9, &[(0.9, 6_012.762_814_4)]),
        (
            1.0,
            &[
                (0.3, 6_011.496_052_2),
                (1.0, 6_011.491_626_4),
                (1.5, 6_011.485_536_6),
            ],
        ),
        (1.1, &[(1.1, 6_010.120_192_0)]),
        (1.5, &[(1.5, 6_003.726_152_6)]),
    ] {
        let first = round(doc, &body, &edges, r, &settings).unwrap();
        let arc = edge(&first, &Frame::WORLD, [0.0, -2.5, 0.0]);
        for &(waist, truth) in waists {
            let done = round(doc, &first, &[arc], waist, &settings)
                .unwrap_or_else(|e| panic!("{waist} after {r}: {e}"));
            let v = volume(&done);
            assert!((v - truth).abs() < 1e-5, "{waist} after {r}: {v}, {truth}");
            assert_eq!(done.faces().count(), 14, "{waist} after {r}");
        }
    }
}

/// Row `PF9703`: one upright alone, or the two upper ones, on either side of the size whose rail
/// reaches the cube's side (1.7745). The edge below runs on from it within 10 degrees, so the
/// round ends on the plane square to it through its end at the waist, as its curve gives that
/// end, at every size alike.
///
/// The volumes are half a mitred pair's quadrature and that of what lies between `z = 0` and the
/// square plane (0.0204499 at 2); the pin's are the same. Tapers of 5 and 3 degrees take the
/// same away: the lower half has no part in it. At 3 the rail runs past the cube's side at
/// `x = 10` below the waist, so the quadrature is clipped there (review 1320E); the pin refuses it.
#[test]
fn a_lone_upright_past_the_side_ends_square_at_the_waist() {
    let doc = Document::default();
    for (down, r, truth) in [
        (5.0, 1.77, 6_013.683_617_4),
        (5.0, 1.78, 6_013.634_239_0),
        (5.0, 2.0, 6_012.505_726_5),
        (5.0, 2.4, 6_010.276_843_0),
        (5.0, 3.0, 6_006.659_678_4),
        (3.0, 2.0, 6_056.404_080_6),
    ] {
        let body = bored(doc, 7.5, [5.0, down], &Frame::WORLD);
        let edges = uprights(&body, 7.5, [5.0, down], &Frame::WORLD);
        let sharp = volume(&body);
        for (picks, sides) in [(vec![edges[0]], 1.0), (vec![edges[0], edges[2]], 2.0)] {
            let done = round(doc, &body, &picks, r, &Settings::new())
                .unwrap_or_else(|e| panic!("{down} degrees r {r}, {sides}: {e}"));
            let v = volume(&done);
            let truth = sharp - sides * (sharp - truth);
            assert!(
                (v - truth).abs() < 1e-6,
                "{down} degrees r {r}: {v}, {truth}"
            );
            // the round and its cap, for each
            assert_eq!(done.faces().count(), if sides < 2.0 { 11 } else { 13 });
        }
    }
}

/// A bore widest in the middle: the lower half cuts back under a square end, which would leave a
/// step in its wall. Refused on either side of the size whose rail reaches the side (1.6 at 5
/// degrees), never built with the step. The pin refuses it below 5 degrees; at just 5 it reads the
/// 10 degrees of turn as sharp and runs the round out on the lower half.
#[test]
fn a_lone_upright_of_a_bore_widest_in_the_middle_is_refused() {
    let doc = Document::default();
    for a in [-5.0, -4.0] {
        let body = bored(doc, 8.5, [a; 2], &Frame::WORLD);
        let edges = uprights(&body, 8.5, [a; 2], &Frame::WORLD);
        for r in [1.0, 2.0] {
            let done = round(doc, &body, &edges[..1], r, &Settings::new());
            assert!(
                done.is_err(),
                "{a} degrees r {r}: {:?}",
                done.map(|b| volume(&b))
            );
        }
    }
}
