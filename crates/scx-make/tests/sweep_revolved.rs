// Written for solidcorex. Apache-2.0.
//! `CO25`: `sweep_solid` of a body of revolution turned about a parallel axis or slid
//! square to its own (research 74, "CO25 as built"). Each swept volume is checked against a
//! closed form, the result checked as a solid, and the typed refusals.
//!
//! When every circle about the turn's axis (line along the slide) meets the body's filled
//! section `M` in one arc, each arc is lengthened by the motion, so the swept volume is the
//! filled body's plus Pappus's band: `V(T') + theta d A(M)` for a turn by `theta` about an
//! axis at distance `d` from the body's (`M` is symmetric about the body's axis, so its
//! centroid is there), `V(T') + L A(M)` for a slide by `L`. A torus (major `R`, minor `m`)
//! fills `T'` of volume `pi (2 m R^2 + pi R m^2 + 4/3 m^3)` with `A(M) = 4 R m + pi m^2`. A
//! whole turn fills the revolve of `M` about the axis, `2 pi d A(M)`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{
    Motion, Route, SweepSolidError, SweepSolidUnsupported, Swept, Turn, block, cone, revolve,
    sphere, sweep_solid, torus,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn sweep(body: &Brep, motion: Motion) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(body, &motion, &mut cx)
}

fn turn_z(body: &Brep, angle: f64) -> Result<Swept, SweepSolidError> {
    sweep(
        body,
        Motion::Turn {
            origin: p(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            angle,
        },
    )
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn is_solid(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

#[track_caller]
fn swept_to(s: &Swept, want: f64, pieces: usize) {
    assert_eq!(s.route, Route::Revolved);
    assert_eq!(s.pieces, pieces);
    is_solid(&s.body);
    let got = volume(&s.body);
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "volume {got}, truth {want}, off by {:e}",
        (got - want) / want
    );
}

/// The filled torus's volume and its section's area.
fn filled_torus(big: f64, small: f64) -> (f64, f64) {
    (
        PI * (2.0 * small * big * big
            + PI * big * small * small
            + 4.0 / 3.0 * small * small * small),
        4.0 * big * small + PI * small * small,
    )
}

fn ring_at(x: f64, axis: Vec3) -> Brep {
    let at = Frame::new(p(x, 0.0, 0.0), axis, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    torus(&at, mm(3.0), mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

#[test]
fn a_ball_turned_about_an_axis_off_it_fills_a_ball_and_a_band() {
    let at = Frame::new(p(5.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let s = turn_z(&ball, 1.0).unwrap();
    swept_to(&s, 4.0 / 3.0 * PI + 1.0 * 5.0 * PI, 3);
    // A negative turn is the positive one about the reversed axis.
    let s = turn_z(&ball, -2.5).unwrap();
    swept_to(&s, 4.0 / 3.0 * PI + 2.5 * 5.0 * PI, 3);
    // A whole turn is one revolve: the solid torus about the axis.
    let s = turn_z(&ball, TAU).unwrap();
    swept_to(&s, TAU * 5.0 * PI, 1);
}

#[test]
fn a_frustum_turned_about_a_parallel_axis_fills_pappus_band() {
    let at = Frame::new(p(0.0, 6.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let (r1, r2, h) = (1.0, 0.5, 2.0);
    let body = cone(&at, [mm(r1), mm(r2)], mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let theta = 1.2;
    let s = turn_z(&body, theta).unwrap();
    let v = PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
    swept_to(&s, v + theta * 6.0 * (r1 + r2) * h, 3);
}

#[test]
fn a_ring_turned_about_a_parallel_axis_fills_its_filled_body_and_a_band() {
    let ring = ring_at(8.0, Vec3::Z);
    let (v, a) = filled_torus(3.0, 1.0);
    // The hole reaches 3 from the ring's axis: it spans 2 asin(3 / 8) < 1 about z.
    let s = turn_z(&ring, 1.0).unwrap();
    swept_to(&s, v + 1.0 * 8.0 * a, 3);
    let s = turn_z(&ring, TAU).unwrap();
    swept_to(&s, TAU * 8.0 * a, 1);
}

#[test]
fn a_ring_slid_flat_past_its_hole_fills_its_filled_body_and_a_slab() {
    let ring = ring_at(0.0, Vec3::Z);
    let (v, a) = filled_torus(3.0, 1.0);
    let s = sweep(&ring, Motion::Translate(Vec3::new(7.0, 0.0, 0.0))).unwrap();
    swept_to(&s, v + 7.0 * a, 3);
    let s = sweep(&ring, Motion::Translate(Vec3::new(-5.0, 5.0, 0.0))).unwrap();
    swept_to(&s, v + 50f64.sqrt() * a, 3);
}

/// The pin's swept volume of a torus slid along its axis: the torus cut on its equators (its
/// characteristic), the body united with its upper half's prism (`Route::SlideFaces`). Every
/// line along the axis meets the ring in one segment, so it fills itself and the prism of
/// its shadow, the annulus `pi ((R + r)^2 - (R - r)^2) = 4 pi R r`: `2 pi^2 R r^2 + L 4 pi R r`.
/// So does a bull-nose mill (a cylinder whose bottom edge is a quarter torus) slid along its
/// axis, with the disc of its radius for a shadow; there no torus piece leads, and the prism
/// is the top disc's.
#[test]
fn a_ring_slid_along_its_axis_fills_itself_and_its_shadow() {
    let ring = ring_at(0.0, Vec3::Z);
    let (big, small) = (3.0, 1.0);
    for l in [2.0, -0.5] {
        let s = sweep(&ring, Motion::Translate(Vec3::new(0.0, 0.0, l))).unwrap();
        assert_eq!(s.route, Route::SlideFaces);
        is_solid(&s.body);
        let want = 2.0 * PI * PI * big * small * small + l.abs() * 4.0 * PI * big * small;
        let got = volume(&s.body);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{l}: volume {got}, truth {want}"
        );
    }
    // the bull nose: radius 2, corner radius 0.5, flat end at z = -1.5, top at z = 5
    let q = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(q(0.0, -1.5), q(1.5, -1.5)),
        Segment::arc(q(1.5, -1.0), q(1.5, -1.5), q(2.0, -1.0), Sense::Forward),
        Segment::line(q(2.0, -1.0), q(2.0, 5.0)),
        Segment::line(q(2.0, 5.0), q(0.0, 5.0)),
        Segment::line(q(0.0, 5.0), q(0.0, -1.5)),
    ];
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let f = Frame::new(p(0.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let mill = revolve(&region, &f, Turn::Full, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let quarter = PI * 0.25 / 4.0;
    let corner = TAU * (1.5 + 2.0 / (3.0 * PI)) * quarter;
    let tool = PI * 4.0 * 6.0 + PI * 2.25 * 0.5 + corner;
    let s = sweep(&mill, Motion::Translate(Vec3::new(0.0, 0.0, 3.0))).unwrap();
    assert_eq!(s.route, Route::SlideFaces);
    is_solid(&s.body);
    let want = tool + 3.0 * PI * 4.0;
    let got = volume(&s.body);
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "volume {got}, truth {want}"
    );
}

/// A ring with a block beside it, slid square to the ring's axis past its hole: no body of
/// revolution, so the pin's swept volume takes it, the ring cut on the plane of its two
/// meridians square to the slide and on the cylinder of its major radius (the top and bottom
/// circles). The two lumps sweep apart: the ring its filled body and the slab of its
/// section (as the revolved route builds it), the block itself and its shadow's prism.
#[test]
fn a_ring_beside_a_block_slid_square_to_its_axis_is_cut_on_its_meridians_and_rims() {
    let ring = ring_at(0.0, Vec3::Z);
    let at = Frame::new(p(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = block(
        &at,
        [mm(2.0), mm(2.0), mm(2.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let both = scx_boolean::boolean_all(&ring, &[&block], scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let (v, a) = filled_torus(3.0, 1.0);
    let s = sweep(&both, Motion::Translate(Vec3::new(0.0, 7.0, 0.0))).unwrap();
    assert_eq!(s.route, Route::SlideFaces);
    is_solid(&s.body);
    let want = v + 7.0 * a + 8.0 + 7.0 * 4.0;
    let got = volume(&s.body);
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "volume {got}, truth {want}"
    );
}

#[test]
fn what_the_revolved_route_does_not_build_is_refused_by_name() {
    let ring = ring_at(0.0, Vec3::Z);
    // At a lean: a tube envelope no face kind holds (the pin's `TorusSlidAslant`; along its
    // axis it is built, `a_ring_slid_along_its_axis_fills_itself_and_its_shadow`).
    let e = sweep(&ring, Motion::Translate(Vec3::new(5.0, 0.0, 2.0))).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::TorusSlide { .. })
        ),
        "{e:?}"
    );
    assert_eq!(e.name(), "sweep_solid_torus_slide");
    // Turned less than its hole spans about the axis.
    let e = turn_z(&ring_at(8.0, Vec3::Z), 0.3).unwrap_err();
    assert_eq!(e.name(), "sweep_solid_gap");
    // About an axis it reaches.
    let e = turn_z(&ring_at(3.5, Vec3::Z), 1.0).unwrap_err();
    assert_eq!(
        e,
        SweepSolidError::Unsupported(SweepSolidUnsupported::AcrossAxis)
    );
    assert_eq!(e.name(), "sweep_solid_across_axis");
    let ball = sphere(&Frame::WORLD, mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert_eq!(
        turn_z(&ball, 1.0).unwrap_err().name(),
        "sweep_solid_across_axis"
    );
    // A block tilted to the axis turned a whole turn: the slab route's refusal (a part turn
    // is built by the plane-bounded route, `tests/sweep_turn_planes.rs`). (A ring about an
    // axis that meets the turn's is built by BB2's meeting route, `tests/sweep_meeting.rs`.)
    {
        let body = block(
            &Frame::new(p(3.0, 0.0, 0.0), Vec3::new(0.2, 0.0, 1.0), Vec3::X).unwrap(),
            [mm(1.0); 3],
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let e = turn_z(&body, TAU).unwrap_err();
        assert!(
            matches!(
                e,
                SweepSolidError::Unsupported(SweepSolidUnsupported::Turned { .. })
            ),
            "{e:?}"
        );
    }
}

/// The brep-bench v-wheel (`v-wheel-slid-across-block`): two cones from radius 6 at the
/// middle to radius 3 at `+-t` (`t = 3 tan 30`), about a bore of radius 3, on the world `y`
/// axis. Its faces lie on three quadrics, so the quadric route refuses it; slid square to its
/// axis by at least the bore's width, every line along the slide meets it in one segment
/// less a gap the slide covers, so it sweeps what its filled body (the bicone, volume
/// `42 pi t`) does, whose shadow across any such slide is the hexagon of area `18 t`.
#[test]
fn a_v_wheel_slid_across_its_axis_fills_its_bicone_and_a_slab() {
    let t = 3.0 * scx_num::fmath::tan(30f64.to_radians());
    let ring = vec![
        Segment::line(Point2::new(3.0, -t), Point2::new(6.0, 0.0)),
        Segment::line(Point2::new(6.0, 0.0), Point2::new(3.0, t)),
        Segment::line(Point2::new(3.0, t), Point2::new(3.0, -t)),
    ];
    let region = Region::new(ring, Vec::new(), doc().resolution()).unwrap();
    // the profile in the frame's xy, turned about its y: the world y axis through (-8, 0, 14)
    let frame = Frame::new(p(-8.0, 0.0, 14.0), Vec3::Z, Vec3::X).unwrap();
    let wheel = revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    for v in [
        Vec3::new(36.0, 0.0, 0.0),
        Vec3::new(-4.0, 0.0, 5.0),
        Vec3::new(0.0, 0.0, -6.5),
    ] {
        let s = sweep(&wheel, Motion::Translate(v)).unwrap_or_else(|e| panic!("{v:?}: {e:?}"));
        swept_to(&s, 42.0 * PI * t + 18.0 * t * v.length(), 3);
    }
    // a slide shorter than the bore is wide leaves the lens the bore shares with itself moved
    let s = sweep(&wheel, Motion::Translate(Vec3::new(5.0, 0.0, 0.0))).unwrap();
    let lens = 18.0 * scx_num::fmath::acos(5.0 / 6.0) - 2.5 * 11f64.sqrt();
    swept_to(&s, 42.0 * PI * t + 90.0 * t - 2.0 * t * lens, 3);
}

/// The pin's envelope route for a turn (`swept_volume`'s `envelope_embeds`, turn arm): a
/// convex body whose faces all turn about one line parallel to the turn's axis, farther
/// from it than the body's widest radius, turned short of wrapping round
/// (`turn_meets_once`), is built as its envelope shell. scx builds every such body on the
/// revolved route (a revolve and a band): the same solid. Here the bull-nose mill (radius
/// 2, a quarter-torus corner of radius 0.5, planes at z = -1.5 and 5) about the line
/// through (6, 0) along z, turned 1.2 about z (`1.2 + 2 asin(2 / 6) < 2 pi`): `V(T') +
/// theta d A(M)`, `A(M)` twice the half profile `2 x 6.5 - (0.25 - pi / 16)`.
#[test]
fn a_convex_mill_turned_about_a_parallel_axis_is_its_envelope_solid() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(q(0.0, -1.5), q(1.5, -1.5)),
        Segment::arc(q(1.5, -1.0), q(1.5, -1.5), q(2.0, -1.0), Sense::Forward),
        Segment::line(q(2.0, -1.0), q(2.0, 5.0)),
        Segment::line(q(2.0, 5.0), q(0.0, 5.0)),
        Segment::line(q(0.0, 5.0), q(0.0, -1.5)),
    ];
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let f = Frame::new(p(6.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let mill = revolve(&region, &f, Turn::Full, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let quarter = PI * 0.25 / 4.0;
    let corner = TAU * (1.5 + 2.0 / (3.0 * PI)) * quarter;
    let v = PI * 4.0 * 6.0 + PI * 2.25 * 0.5 + corner;
    let section = 2.0 * (2.0 * 6.5 - (0.25 - quarter));
    let theta = 1.2;
    let s = turn_z(&mill, theta).unwrap();
    swept_to(&s, v + theta * 6.0 * section, 3);
}

/// A stem of radius 3 and height 1 under a cap of radius 5 and height 1. The cap's underside goes
/// out from the stem in `n` arcs 0.006 wide, each falling 0.000008, less than the zone; with
/// `back`, each rises again as far. Also the height it ends at.
fn cap_on_a_stem(n: i32, back: bool) -> (Brep, f64) {
    let (wide, down) = (0.006, 0.000_008);
    let r = (wide * wide + down * down) / (2.0 * down);
    let at = Point2::new;
    let mut p = at(3.0, 1.0);
    let mut segs = vec![
        Segment::line(at(0.0, 0.0), at(3.0, 0.0)),
        Segment::line(at(3.0, 0.0), p),
    ];
    for _ in 0..n {
        let low = at(p.x + wide, p.y - down);
        segs.push(Segment::arc(at(p.x, p.y - r), p, low, Sense::Reversed));
        p = low;
        if back {
            let up = at(p.x + wide, p.y + down);
            segs.push(Segment::line(p, up));
            p = up;
        }
    }
    let rest = [p, at(5.0, p.y), at(5.0, 2.0), at(0.0, 2.0), at(0.0, 0.0)];
    segs.extend(
        rest.iter()
            .zip(rest.iter().skip(1))
            .map(|(a, b)| Segment::line(*a, *b)),
    );
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let upright = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let body = revolve(
        &region,
        &upright,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    );
    (body.unwrap().body, p.y)
}

/// The cap slid 8 or turned about a line 20 off (PF8290). Its underside is one lip `n` falls deep,
/// and the move fills what is under it: the true body is the stem's sweep to the lip's lowest
/// point and the cap's from there. The band and the halves would leave the lip open, 3.1e-3 and
/// 5.2e-3 short at 60 arcs with nothing for the full check to find, so many falls are refused as
/// one deep one is. A lip less than a zone deep is still built, left open; so are small ones side
/// by side, which no fall adds up over.
#[test]
fn a_lip_that_falls_in_small_arcs_is_refused_as_a_deep_one_is() {
    let slide = Motion::Translate(Vec3::new(8.0, 0.0, 0.0));
    let turn = Motion::Turn {
        origin: p(20.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 1.0,
    };
    let zone = doc().resolution().zone().mm();
    for (n, back) in [(1, false), (6, true)] {
        let (body, h) = cap_on_a_stem(n, back);
        let truths = [
            (slide, 9.0 * PI + 48.0, 25.0 * PI + 80.0),
            (turn, 9.0 * PI + 120.0, 25.0 * PI + 200.0),
        ];
        for (motion, stem, cap) in truths {
            let made = sweep(&body, motion).unwrap();
            assert_eq!(made.route, Route::Revolved);
            is_solid(&made.body);
            let want = stem * h + cap * (2.0 - h);
            let off = (volume(&made.body) - want).abs();
            assert!(off <= zone * (cap - stem), "{n} falls: {off:e} off");
        }
    }
    for n in [2, 20] {
        let (body, _) = cap_on_a_stem(n, false);
        for motion in [slide, turn] {
            let made = sweep(&body, motion).map(|m| volume(&m.body));
            assert!(
                matches!(
                    made,
                    Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Profile))
                ),
                "{n} falls: {made:?}"
            );
        }
    }
}
