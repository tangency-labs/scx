// Written for solidcorex. Apache-2.0.
//! `sweep_helix`, `loft_to_point`, `PointPath` and `face_section_along` (`PT41`) judged against
//! closed forms: Pappus for a screw sweep, a pyramid's and a cone's volume, a polyline's length
//! and a plane section's length.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    Caused, Helix, HelixCause, PathCause, PathPiece, PathSeg, PointPath, SectionCause, SpaceBezier,
    along_path, along_segs, catmull_rom, curve_path, curve_segs, edge_path, edge_segs,
    face_section_along, loft_to_point, loft_to_point_with_rails, sweep_helix,
};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::frames::Piece;
use scx_testkit::bodies::check::{Tolerance, violations};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn doc() -> Document {
    Document::default()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    m.volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn xy() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The plane through the Z axis whose x is world X and y is world Z.
fn meridian() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn disc(r: f64, c: (f64, f64)) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(c.0, c.1), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn helix(pitch: f64, turns: f64, law: &[(f64, f64)]) -> Helix<'_> {
    Helix { pitch, turns, law }
}

fn z() -> Vec3 {
    Vec3::new(0.0, 0.0, 1.0)
}

#[test]
fn a_coil_is_the_section_times_the_helix_length() {
    // Pappus: an axial section of area A at radius R swept 3 turns holds A * 2 pi R * 3.
    let r = disc(2.0, (20.0, 0.0));
    let b = sweep_helix(
        &r,
        &meridian(),
        Point3::ORIGIN,
        z(),
        &helix(8.0, 3.0, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    near(volume(&b.body), PI * 4.0 * TAU * 20.0 * 3.0, 1e-3, "coil");
    assert_eq!(b.body.faces().len(), 3, "one smooth wall and two caps");
    // The axis may be anywhere on the plane: the same coil about the line x = 5 with the profile 15 out.
    let r15 = disc(2.0, (20.0, 0.0));
    let shifted = sweep_helix(
        &r15,
        &meridian(),
        Point3::new(5.0, 0.0, 0.0),
        z(),
        &helix(8.0, 3.0, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    near(
        volume(&shifted.body),
        PI * 4.0 * TAU * 15.0 * 3.0,
        1e-3,
        "shifted axis",
    );
}

/// The tight box of a coil and of a square-section screw is its closed form, to the box's own
/// pad: the wall's slopes come from its definition, so the search proves boxes monotone and
/// stops (PF1689; before, the coil took seconds and the screw minutes, every box near an
/// extreme halved to the depth cap because the net's range never fell below its bound).
#[test]
fn a_coil_and_a_screw_are_boxed_to_their_closed_forms() {
    let square = Region::new(
        vec![
            Segment::line(Point2::new(10.0, 0.0), Point2::new(12.0, 0.0)),
            Segment::line(Point2::new(12.0, 0.0), Point2::new(12.0, 2.0)),
            Segment::line(Point2::new(12.0, 2.0), Point2::new(10.0, 2.0)),
            Segment::line(Point2::new(10.0, 2.0), Point2::new(10.0, 0.0)),
        ],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    // a coil of radius 20 and section 2 rises 3 pitches of 8; the screw 5 pitches of 4 from a
    // section 2 high
    for (r, h, truth) in [
        (
            disc(2.0, (20.0, 0.0)),
            helix(8.0, 3.0, &[]),
            [-22.0, -22.0, -2.0, 22.0, 22.0, 26.0],
        ),
        (
            square,
            helix(4.0, 5.0, &[]),
            [-12.0, -12.0, 0.0, 12.0, 12.0, 22.0],
        ),
    ] {
        let b = sweep_helix(
            &r,
            &meridian(),
            Point3::ORIGIN,
            z(),
            &h,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let e = run(|cx| scx_bodyq::tight_body_box(&b.body, cx)).unwrap();
        let got = [
            e.min().x,
            e.min().y,
            e.min().z,
            e.max().x,
            e.max().y,
            e.max().z,
        ];
        for (k, (g, t)) in got.iter().zip(truth).enumerate() {
            // outside the truth, by no more than the box's pad and the fit's bound
            let out = if k < 3 { t - g } else { g - t };
            assert!(
                (0.0..=2e-5).contains(&out),
                "{k}: {g} against {t} ({got:?})"
            );
        }
    }
}

/// #739, the long-screw table. The chart at a flat root used to run out of strip
/// subdivisions at 16 turns, even though the body passed the full check.
mod long_thread {
    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_check::{Class, Contacts, Scope, check, contract};
    use scx_num::cert::Proofs;

    fn row(profile: &Region, pitch: f64, turns: f64, groove: Option<f64>) {
        let doc = doc();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{turns} turns, pitch {pitch}, groove {groove:?}, {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let coil = sweep_helix(
                profile,
                &meridian(),
                Point3::ORIGIN,
                z(),
                &helix(pitch, turns, &[]),
                cx,
            )
            .unwrap_or_else(|e| panic!("{case}: {e:?}"))
            .body;
            let angle = TAU * turns;
            let (body, want) = if let Some(moment) = groove {
                let h = pitch * turns + 4.0;
                let bar = scx_make::cylinder(&xy(), Length::from_mm(6.0), Length::from_mm(h), cx)
                    .unwrap();
                let cut = boolean(&bar.body, &coil, BooleanOp::Subtract, cx)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                (cut.body, 36.0 * PI * h - angle * moment)
            } else {
                (coil, angle * 5.5)
            };
            let full = check(&body, cx, Scope::Full).unwrap();
            assert_eq!(full.class, Class::Solid, "{case}");
            assert!(
                full.is_clean(),
                "{case}: {:?} {:?}",
                full.list,
                full.undecided
            );
            let certified = contract(&body, cx, Contacts::Manifold)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .volume();
            assert!(
                certified.lo > 0.0 && certified.lo <= want && want <= certified.hi,
                "{case}: {certified:?} must contain {want}"
            );
            let v = scx_mass::volume(
                &body,
                RelAccuracy::new(1e-9).unwrap(),
                cx.scratch,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            near(v.value, want, 1e-8, &case);
        }
    }

    fn coils(pitch: f64) {
        let square = square_at((5.5, 0.5), 0.5);
        for turns in [3.0, 15.0, 15.9, 16.0, 16.1, 20.0, 40.0] {
            row(&square, pitch, turns, None);
        }
    }

    #[test]
    fn close_turns() {
        coils(1.5);
    }

    #[test]
    fn two_mm_pitch() {
        coils(2.0);
    }

    #[test]
    fn wide_turns() {
        coils(5.0);
    }

    #[test]
    fn two_hundred_turns() {
        row(&square_at((5.5, 0.5), 0.5), 1.5, 200.0, None);
    }

    fn grooves(profile: &Region, moment: f64) {
        for turns in [15.0, 20.0, 40.0] {
            row(profile, 2.0, turns, Some(moment));
        }
    }

    #[test]
    fn square_groove() {
        grooves(&square_at((5.5, 1.5), 0.5), 5.5);
    }

    fn v_groove(points: &[[f64; 2]], root: f64) {
        let p = |[r, h]: [f64; 2]| Point2::new(r, h);
        let sides = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(p(a), p(b)))
            .collect();
        let profile = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
        // Only 5 <= r <= 6 is in the bar. Integrate (5+x) times the linear width
        // root + x (1.6-root)/1.5 for x = r-5 from 0 to 1.
        grooves(&profile, 5.5 * root + (17.0 / 6.0) * (1.6 - root) / 1.5);
    }

    #[test]
    fn flat_root() {
        v_groove(&[[5.0, 0.9], [6.5, 0.2], [6.5, 1.8], [5.0, 1.1]], 0.2);
    }

    #[test]
    fn sharp_root() {
        v_groove(&[[5.0, 1.0], [6.5, 0.2], [6.5, 1.8]], 0.0);
    }
}

/// The square `[10, 12] x [0, 2]` screwed five turns at pitch 4 (its walls are lines carried
/// by a screw with no law, affine along `v`: SD221) holds its closed forms at a loose and a
/// tight accuracy, each miss within the accuracy and within the reported error. Per unit of
/// section, a screw sweeps `r dr dz dθ` (Pappus): the volume is `5 * 2π * ∫ r = 440π`, the
/// height moment `4840π` (the section's mean height 1 plus the mean lift 10, times the
/// volume), `xx` and `yy` each `5π * ∫ r³ = 26840π`, and over whole turns the `x` and `y`
/// moments and `xy` are 0. A volume alone takes one 3-point Gauss piece across each wall's
/// inner integral (exact on a surface affine along `v`) and holds the same.
#[test]
fn a_screwed_square_holds_its_closed_forms_at_each_accuracy() {
    let square = Region::new(
        vec![
            Segment::line(Point2::new(10.0, 0.0), Point2::new(12.0, 0.0)),
            Segment::line(Point2::new(12.0, 0.0), Point2::new(12.0, 2.0)),
            Segment::line(Point2::new(12.0, 2.0), Point2::new(10.0, 2.0)),
            Segment::line(Point2::new(10.0, 2.0), Point2::new(10.0, 0.0)),
        ],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let b = sweep_helix(
        &square,
        &meridian(),
        Point3::ORIGIN,
        z(),
        &helix(4.0, 5.0, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let want = 440.0 * PI;
    for acc in [1e-6, 1e-9] {
        let v = scx_mass::volume(
            &b,
            RelAccuracy::new(acc).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let miss = (v.value - want).abs();
        assert!(
            miss <= acc * want,
            "{acc:e} volume alone: {} against {want}",
            v.value
        );
        assert!(
            miss <= v.error.max(1e-13 * want),
            "{acc:e} volume alone: miss {miss:e} not covered by the error {:e}",
            v.error
        );
        let spec = MassSpec::new(RelAccuracy::new(acc).unwrap()).with_about(Point3::ORIGIN);
        let m = mass(
            &b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let e = &m.error;
        for (what, got, want, err, scale) in [
            ("volume", m.volume, want, e.volume, want),
            ("first x", m.first.x, 0.0, e.first.x, want * 22.0),
            ("first y", m.first.y, 0.0, e.first.y, want * 22.0),
            ("first z", m.first.z, 4840.0 * PI, e.first.z, want * 22.0),
            ("xx", m.second.xx, 26840.0 * PI, e.second.xx, want * 484.0),
            ("yy", m.second.yy, 26840.0 * PI, e.second.yy, want * 484.0),
            ("xy", m.second.xy, 0.0, e.second.xy, want * 484.0),
        ] {
            let miss = (got - want).abs();
            assert!(miss <= acc * scale, "{acc:e} {what}: {got} against {want}");
            assert!(
                miss <= err.max(1e-13 * scale),
                "{acc:e} {what}: miss {miss:e} not covered by the error {err:e}"
            );
        }
    }
}

/// Pappus on a helical sweep: a profile in the meridian plane screwed `n` turns sweeps
/// `n * A * 2 pi * x_c` whatever the pitch. A triangle, a rectangle on the axis and a disc,
/// each wall's net-row edges recording the net's bound (PF2389): at each accuracy the
/// volume is within it of the closed form, and the stated error, the closure's tube at
/// that bound included, covers the miss (SD252).
#[test]
fn screwed_profiles_hold_pappus_at_each_accuracy() {
    let poly = |c: &[(f64, f64)]| {
        let segs = (0..c.len())
            .map(|i| {
                let (a, b) = (c[i], c[(i + 1) % c.len()]);
                Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
            })
            .collect();
        Region::new(segs, Vec::new(), doc().resolution()).unwrap()
    };
    let cases = [
        (
            "triangle",
            poly(&[(4.0, 0.0), (5.0, 0.6), (4.0, 1.2)]),
            1.5,
            8.0,
            41.6 * PI,
        ),
        (
            "on the axis",
            poly(&[(0.0, 0.0), (3.0, 0.0), (3.0, 2.0), (0.0, 2.0)]),
            4.0,
            3.0,
            54.0 * PI,
        ),
        ("disc", disc(2.0, (20.0, 0.0)), 8.0, 3.0, 480.0 * PI * PI),
    ];
    for (what, region, pitch, turns, want) in cases {
        let b = sweep_helix(
            &region,
            &meridian(),
            Point3::ORIGIN,
            z(),
            &helix(pitch, turns, &[]),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        for acc in [1e-6, 1e-9] {
            let v = scx_mass::volume(
                &b,
                RelAccuracy::new(acc).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let miss = (v.value - want).abs();
            assert!(
                miss <= acc * want,
                "{what} {acc:e}: {} against {want}",
                v.value
            );
            assert!(
                miss <= v.error.max(1e-13 * want),
                "{what} {acc:e}: miss {miss:e} not covered by the error {:e}",
                v.error
            );
        }
    }
}

#[test]
fn a_radial_law_integrates_into_the_volume() {
    // The offset grows 0 to 3 over 3 turns: R(t) = 20 + t, so the volume is A * 2 pi * (60 + 4.5).
    let r = disc(2.0, (20.0, 0.0));
    let b = sweep_helix(
        &r,
        &meridian(),
        Point3::ORIGIN,
        z(),
        &helix(8.0, 3.0, &[(0.0, 0.0), (3.0, 3.0)]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    near(
        volume(&b.body),
        PI * 4.0 * TAU * (60.0 + 4.5),
        2e-3,
        "fading coil",
    );
}

#[test]
fn helical_sweeps_are_refused_by_cause() {
    let r = disc(2.0, (20.0, 0.0));
    let go = |axis: Vec3, h: Helix<'_>| {
        sweep_helix(
            &r,
            &meridian(),
            Point3::ORIGIN,
            axis,
            &h,
            &mut PlainCx::new().cx(&doc()),
        )
        .map(|m| m.body)
    };
    assert_eq!(
        go(Vec3::new(0.0, 0.0, 0.0), helix(8.0, 3.0, &[])).unwrap_err(),
        HelixCause::Axis
    );
    assert_eq!(
        go(z(), helix(8.0, scx_paths::MAX_TURNS + 1.0, &[])).unwrap_err(),
        HelixCause::Motion
    );
    assert_eq!(
        go(z(), helix(f64::NAN, 3.0, &[])).unwrap_err(),
        HelixCause::Motion
    );
    assert_eq!(
        go(z(), helix(8.0, 3.0, &[(1.0, 0.0), (1.0, 1.0)])).unwrap_err(),
        HelixCause::Law
    );
    assert_eq!(
        go(z(), helix(8.0, 3.0, &[(0.0, 0.0), (4.0, 1.0)])).unwrap_err(),
        HelixCause::Law
    );
    // PF1755: the axis square to the profile's plane and through it (the disc of radius 2 at
    // 20 round an axis through (19, 0, 0)) builds, as the pin's screw_sweep does: every copy
    // crosses the plane one way, so the sweep is a twisted extrusion of the disc's area times
    // the rise, 4 pi * 8 * 3.
    let b = sweep_helix(
        &r,
        &meridian(),
        Point3::new(19.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        &helix(8.0, 3.0, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    checked(&b.body);
    near(volume(&b.body).abs(), 4.0 * PI * 24.0, 1e-9, "twisted disc");
    // An axis leaning along a long strip through its middle, rising too slowly for every copy
    // to cross the plane one way, could carry the strip back over itself and is refused.
    let e = sweep_helix(
        &strip(),
        &xy(),
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 1.0),
        &helix(6.0 * PI, 0.1, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(fault(&e), "around", "{e:?}");
    // Coils that touch along a line: the section is 4 mm tall along the axis, as the pitch.
    let e = go(z(), helix(4.0, 3.0, &[])).unwrap_err();
    assert!(matches!(e, HelixCause::Make(_)), "{e:?}");
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
}

/// solidcore #24205 (`a_coil_with_an_edge_on_the_axis_builds`): a coil whose section has an
/// edge on the axis (a 4 x 2 rectangle from the axis out, pitch 8, 3 turns) builds, its walls
/// meeting along the axis, one sound shell with Pappus' volume `2 pi * 3 * 8 * 2 = 96 pi`.
#[test]
fn a_coil_with_an_edge_on_the_axis_builds() {
    let c = [(0.0, -1.0), (4.0, -1.0), (4.0, 1.0), (0.0, 1.0)];
    let segs = (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect();
    let r = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let b = sweep_helix(
        &r,
        &meridian(),
        Point3::ORIGIN,
        z(),
        &helix(8.0, 3.0, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    // The walls' paths are the net's rows, within the screw's certified gap (the resolution's
    // `approx`) of the definition, so the check reads at that (a path on the axis: PF3338
    // leaves the on-axis reads at `approx`).
    let tol = Tolerance {
        space: doc().resolution().approx().mm(),
        ..Tolerance::default()
    };
    let bad = violations(&b.edit(), tol);
    assert!(bad.is_empty(), "{bad:?}");
    // One solid: the outside and the coil.
    assert_eq!(b.regions().len(), 2);
    near(volume(&b), 96.0 * PI, 1e-9, "edge on the axis");
}

fn square(h: f64) -> Vec<Segment> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect()
}

fn lofted(segs: &[Segment], apex: (f64, f64, f64)) -> Result<Brep, HelixCause> {
    lofted_with(segs, apex).map(|m| m.body)
}

fn lofted_with(
    segs: &[Segment],
    apex: (f64, f64, f64),
) -> Result<scx_make::Made<scx_paths::ApexLoft>, HelixCause> {
    run(|cx| {
        loft_to_point(
            segs,
            &xy(),
            Point3::new(apex.0, apex.1, apex.2),
            cx,
            &mut Budget::unlimited(),
        )
    })
}

#[test]
fn a_pyramid_and_a_cone_have_their_volumes_from_either_side() {
    for apex in [30.0, -30.0] {
        let p = lofted(&square(20.0), (0.0, 0.0, apex)).unwrap();
        near(volume(&p).abs(), 1600.0 * 30.0 / 3.0, 1e-9, "pyramid");
        assert_eq!(p.faces().len(), 5);
        let c = lofted(
            &[Segment::circle(Point2::new(0.0, 0.0), 20.0, Sense::Forward)],
            (0.0, 0.0, apex),
        )
        .unwrap();
        near(volume(&c).abs(), PI * 400.0 * 10.0, 1e-6, "cone");
    }
    // The volume is positive: the base faces away from the apex.
    assert!(volume(&lofted(&square(20.0), (0.0, 0.0, -30.0)).unwrap()) > 0.0);
}

#[test]
fn a_rounded_square_lofts_to_a_point() {
    // Half side 10, corners of radius 5: four triangles and four oblique cones over the base;
    // the volume is the area times a third of the height, from either side.
    let (a, c) = (10.0, 5.0);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(-c, -a), p(c, -a)),
        Segment::arc(p(c, -c), p(c, -a), p(a, -c), Sense::Forward),
        Segment::line(p(a, -c), p(a, c)),
        Segment::arc(p(c, c), p(a, c), p(c, a), Sense::Forward),
        Segment::line(p(c, a), p(-c, a)),
        Segment::arc(p(-c, c), p(-c, a), p(-a, c), Sense::Forward),
        Segment::line(p(-a, c), p(-a, -c)),
        Segment::arc(p(-c, -c), p(-a, -c), p(-c, -a), Sense::Forward),
    ];
    let area = 400.0 - (4.0 - PI) * c * c;
    for apex in [30.0, -30.0] {
        let b = lofted(&segs, (0.0, 0.0, apex)).unwrap();
        near(volume(&b).abs(), area * 30.0 / 3.0, 1e-9, "rounded pyramid");
        assert_eq!(b.faces().len(), 9, "base, four triangles, four cones");
    }
}

#[test]
fn a_loop_that_is_not_convex_goes_to_the_loft() {
    // An L has a reflex corner: not a hull. The loft to a point builds it, as the pin does
    // (PF1047): six triangles over the base, the area 300 times a third of the height.
    let c = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0, 20.0),
        (0.0, 20.0),
    ];
    let l: Vec<Segment> = (0..c.len())
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % c.len()].0, c[(i + 1) % c.len()].1),
            )
        })
        .collect();
    let b = lofted(&l, (5.0, 5.0, 12.0)).unwrap();
    near(volume(&b).abs(), 300.0 * 12.0 / 3.0, 1e-9, "L pyramid");
    assert_eq!(b.faces().len(), 7, "base and six triangles");
}

#[test]
fn a_loft_to_a_point_is_refused_by_cause() {
    assert_eq!(
        lofted(&square(20.0), (0.0, 0.0, 0.0)).unwrap_err(),
        HelixCause::Apex
    );
    assert_eq!(
        lofted(&square(20.0), (0.0, 0.0, f64::NAN)).unwrap_err(),
        HelixCause::Apex
    );
    assert_eq!(lofted(&[], (0.0, 0.0, 3.0)).unwrap_err(), HelixCause::Apex);
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn a_polyline_path_is_its_lines_and_stations_are_by_arc_length() {
    // Two legs of 10, a repeated point between them (dropped), and a leg to a point that lies where
    // the path already is.
    let path = PointPath::polyline(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 10.0, 0.0),
    ]);
    let pieces = path.pieces().unwrap();
    assert_eq!(pieces.len(), 2);
    let p = path.path(doc().resolution()).unwrap();
    near(p.length(), 20.0, 1e-12, "length");
    let (at, t) = along_path(&p, 0.25).unwrap();
    assert!((at.x - 5.0).abs() < 1e-12 && at.y.abs() < 1e-12 && (t.x - 1.0).abs() < 1e-12);
    let (at, t) = along_path(&p, 0.75).unwrap();
    assert!((at.x - 10.0).abs() < 1e-12 && (at.y - 5.0).abs() < 1e-12 && (t.y - 1.0).abs() < 1e-12);
    assert!(matches!(
        along_path(&p, 1.5).unwrap_err(),
        PathCause::Frames(_)
    ));
    // A second piece starts where the first ended, whatever its first point says.
    let two = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 0.0)]),
            PathPiece::Polyline(vec![p3(10.5, 0.0, 0.0), p3(10.0, 10.0, 0.0)]),
        ],
    };
    assert_eq!(two.path(doc().resolution()).unwrap().length(), 20.0);
}

#[test]
fn bad_paths_are_named() {
    assert_eq!(
        PointPath::polyline(vec![p3(0.0, 0.0, 0.0), p3(f64::NAN, 0.0, 0.0)])
            .pieces()
            .unwrap_err(),
        PathCause::BadPoint
    );
    let spline = PointPath {
        pieces: vec![PathPiece::Spline {
            reversed: false,
            fit: vec![p3(0.0, 0.0, 0.0), p3(1.0, 1.0, 0.0), p3(2.0, 0.0, 0.0)],
        }],
    };
    assert_eq!(spline.pieces().unwrap_err(), PathCause::Spline);
    assert!(matches!(
        PointPath::default().path(doc().resolution()).unwrap_err(),
        PathCause::Frames(_)
    ));
}

#[test]
fn a_body_s_edges_are_paths_of_their_curves() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let mut circles = 0;
    let mut lines = 0;
    for e in m.body.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        let pieces = edge_path(&m.body, e.id()).unwrap();
        let p = scx_surface::frames::Path::new(&pieces, doc().resolution()).unwrap();
        match curve {
            scx_curve::Curve::Circle(_) => {
                circles += 1;
                near(p.length(), TAU * 3.0, 1e-12, "circle edge");
                assert!(matches!(pieces[0], Piece::Arc { .. }));
            }
            scx_curve::Curve::Line(_) => {
                lines += 1;
                near(p.length(), 7.0, 1e-12, "seam edge");
            }
            _ => panic!("a can has lines and circles"),
        }
    }
    assert_eq!((circles, lines), (2, 1));
    let ell = scx_curve::Curve::Line(
        scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    );
    assert_eq!(
        curve_path(&ell, [1.0, 0.0]).unwrap_err(),
        PathCause::Interval
    );
    assert_eq!(
        curve_path(&ell, [0.0, f64::NAN]).unwrap_err(),
        PathCause::Interval
    );
    assert!(matches!(
        edge_path(&m.body, scx_brep::EdgeId::from_raw(999)).unwrap_err(),
        PathCause::NoEdge(_)
    ));
}

fn top_of(b: &Brep, z: f64) -> scx_brep::FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().as_vec().dot(Vec3::new(0.0, 0.0, 1.0)).abs() > 0.999
                    && (p.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn wire_length(b: &Brep) -> f64 {
    b.edges()
        .map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Line(l),
                interval,
            } => l.point(interval.max()).distance(l.point(interval.min())),
            other => panic!("a straight section: {other:?}"),
        })
        .sum()
}

#[test]
fn a_face_is_cut_by_the_plane_through_a_point_and_a_direction() {
    let b = block(&xy(), [10.0, 8.0, 6.0].map(Length::from_mm), &doc())
        .unwrap()
        .body;
    let top = top_of(&b, 6.0);
    // The plane holds the top's normal (Z) and X: y = 3 across the top, 10 long.
    let s = run(|cx| face_section_along(&b, top, p3(5.0, 3.0, 6.0), Vec3::new(1.0, 0.0, 0.0), cx))
        .unwrap();
    near(wire_length(&s.body), 10.0, 1e-9, "section along X");
    // Along Y it is 8 long.
    let s = run(|cx| face_section_along(&b, top, p3(5.0, 3.0, 6.0), Vec3::new(0.0, 1.0, 0.0), cx))
        .unwrap();
    near(wire_length(&s.body), 8.0, 1e-9, "section along Y");
    // Along the normal no plane holds both; a point off the face is refused.
    let c = |at: Point3, d: Vec3| run(|cx| face_section_along(&b, top, at, d, cx)).unwrap_err();
    assert_eq!(
        c(p3(5.0, 3.0, 6.0), Vec3::new(0.0, 0.0, 1.0)),
        SectionCause::AlongNormal
    );
    assert_eq!(
        c(p3(5.0, 3.0, 2.0), Vec3::new(1.0, 0.0, 0.0)),
        SectionCause::NotOnFace
    );
    assert_eq!(
        c(p3(50.0, 3.0, 6.0), Vec3::new(1.0, 0.0, 0.0)),
        SectionCause::NotOnFace
    );
    assert_eq!(
        c(p3(5.0, 3.0, 6.0), Vec3::new(0.0, 0.0, 0.0)),
        SectionCause::Input
    );
}

/// PF2723: a point on the face's boundary is on the face. A point on the top's rim cuts the top
/// as one inside it does, and a sphere's pole (its uv on the collapsed edge's pcurve) cuts the
/// sphere's face along a whole great circle, its sections' total length `2 pi r`.
#[test]
fn a_face_is_cut_through_a_point_on_its_boundary() {
    let b = block(&xy(), [10.0, 8.0, 6.0].map(Length::from_mm), &doc())
        .unwrap()
        .body;
    let top = top_of(&b, 6.0);
    let s = run(|cx| face_section_along(&b, top, p3(0.0, 3.0, 6.0), Vec3::new(1.0, 0.0, 0.0), cx))
        .unwrap();
    near(wire_length(&s.body), 10.0, 1e-9, "section from the rim");
    let ball = sphere(&xy(), Length::from_mm(20.0), &doc()).unwrap();
    let s = run(|cx| {
        face_section_along(
            &ball.body,
            ball.faces.face,
            p3(0.0, 0.0, 20.0),
            Vec3::new(0.0, 1.0, 0.0),
            cx,
        )
    })
    .unwrap();
    let total: f64 = s
        .body
        .edges()
        .map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                interval,
            } => c.radius().mm() * (interval.max() - interval.min()),
            other => panic!("an arc of the great circle: {other:?}"),
        })
        .sum();
    near(total, TAU * 20.0, 1e-9, "the great circle through the pole");
}

#[test]
fn a_flat_wall_that_cuts_a_cone_at_the_apex_is_built_and_owes_its_crossing() {
    // A half disc: the diameter's triangle and the arc's cone meet at the apex where the crossing
    // check cannot decide them. The volume is still the area times a third of the height.
    let half = vec![
        Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(-10.0, 0.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(-10.0, 0.0), Point2::new(10.0, 0.0)),
    ];
    let m = lofted_with(&half, (2.0, 3.0, 12.0)).unwrap();
    near(
        volume(&m.body).abs(),
        PI * 100.0 / 2.0 * 12.0 / 3.0,
        1e-9,
        "half cone",
    );
    assert_eq!(
        m.faces.basis.and_then(|b| b.owed()),
        Some(scx_num::cert::Owed::ApexCrossing)
    );
    // A pyramid's walls are decided: nothing owed.
    assert_eq!(
        lofted_with(&square(20.0), (0.0, 0.0, 30.0))
            .unwrap()
            .faces
            .basis,
        None
    );
}

fn near_pt(a: Point3, b: Point3, tol: f64, what: &str) {
    assert!(a.distance(b) <= tol, "{what}: {a:?} vs {b:?}");
}

#[test]
fn a_rational_quadratic_span_is_a_quarter_circle() {
    // The quarter circle of radius 5: ends on the axes, the middle point at the tangents' meeting,
    // weight cos 45 degrees. Its length is pi r / 2 and its point at half the length is at 45 degrees.
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let b = SpaceBezier::weighted(&[
        (p3(5.0, 0.0, 0.0), 1.0),
        (p3(5.0, 5.0, 0.0), w),
        (p3(0.0, 5.0, 0.0), 1.0),
    ])
    .unwrap();
    near(b.length().unwrap(), PI * 5.0 / 2.0, 1e-12, "quarter length");
    let (at, t) = b.along(0.5).unwrap();
    let h = 5.0 * w;
    near_pt(at, p3(h, h, 0.0), 1e-9, "midpoint");
    assert!((t.x + w).abs() < 1e-9 && (t.y - w).abs() < 1e-9, "{t:?}");
    near_pt(
        b.point(0.5).unwrap(),
        p3(h, h, 0.0),
        1e-12,
        "parameter midpoint is the arc midpoint",
    );
    // The other way round: the same length, starting at the end.
    let r = b.reversed();
    near_pt(r.start(), p3(0.0, 5.0, 0.0), 1e-12, "reversed start");
    near(
        r.length().unwrap(),
        b.length().unwrap(),
        1e-12,
        "reversed length",
    );
    // A chord within the tolerance of the circle: every polyline point is on it.
    for q in b.polyline(1e-3) {
        near(
            (q.to_vec().length() - 5.0).abs(),
            0.0,
            1e-9,
            "on the circle",
        );
    }
    // A cubic Bezier of collinear equal steps is the line: length the distance.
    let line = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(1.0, 0.0, 0.0),
        p3(2.0, 0.0, 0.0),
        p3(3.0, 0.0, 0.0),
    ])
    .unwrap();
    near(line.length().unwrap(), 3.0, 1e-12, "line length");
    assert!(SpaceBezier::new(&[[0.0, 0.0, 0.0, 1.0]]).is_none());
    assert!(SpaceBezier::weighted(&[(p3(0.0, 0.0, 0.0), 1.0), (p3(1.0, 0.0, 0.0), 0.0)]).is_none());
}

#[test]
fn a_catmull_rom_spline_passes_its_fit_points_with_one_derivative() {
    let fit = [
        p3(0.0, 0.0, 0.0),
        p3(2.0, 1.0, 0.0),
        p3(4.0, 0.0, 1.0),
        p3(6.0, 2.0, 0.0),
        p3(8.0, 0.0, 0.0),
    ];
    let spans = catmull_rom::beziers(&fit).unwrap();
    assert_eq!(spans.len(), 4);
    for (k, s) in spans.iter().enumerate() {
        near_pt(s[0], fit[k], 1e-12, "span start");
        near_pt(s[3], fit[k + 1], 1e-12, "span end");
    }
    // C1 in the running parameter: the end tangent of a span, scaled by its knot interval, is the
    // start tangent of the next one scaled by its own: so their directions agree.
    for w in spans.windows(2) {
        let end = (w[0][3] - w[0][2]).normalized().unwrap();
        let start = (w[1][1] - w[1][0]).normalized().unwrap();
        assert!(
            (end.as_vec() - start.as_vec()).length() < 1e-12,
            "tangent direction at a fit point"
        );
    }
    // Ends leave straight towards the next point (mirrored end points).
    let lead = (spans[0][1] - spans[0][0]).normalized().unwrap().as_vec();
    let chord = (fit[1] - fit[0]).normalized().unwrap().as_vec();
    assert!(
        (lead - chord).length() < 1e-12,
        "the open end leaves along its chord"
    );
    // The samples pass the fit points and match the Bezier spans.
    let pts = catmull_rom::samples(&fit);
    assert_eq!(pts.len(), 1 + 4 * catmull_rom::SPAN_SAMPLES);
    near_pt(
        pts[catmull_rom::SPAN_SAMPLES],
        fit[1],
        1e-12,
        "sample at a fit point",
    );
    let b = SpaceBezier::cubic(spans[1]).unwrap();
    near_pt(
        pts[catmull_rom::SPAN_SAMPLES + catmull_rom::SPAN_SAMPLES / 2],
        b.point(0.5).unwrap(),
        1e-9,
        "span midpoint",
    );
    // A closed spline wraps its neighbours: the tangent is continuous where it closes.
    let ring = [
        p3(1.0, 0.0, 0.0),
        p3(0.0, 1.0, 0.0),
        p3(-1.0, 0.0, 0.0),
        p3(0.0, -1.0, 0.0),
        p3(1.0, 0.0, 0.0),
    ];
    assert!(catmull_rom::is_closed(&ring));
    let c = catmull_rom::beziers(&ring).unwrap();
    let end = (c[3][3] - c[3][2]).normalized().unwrap();
    let start = (c[0][1] - c[0][0]).normalized().unwrap();
    assert!((end.as_vec() - start.as_vec()).length() < 1e-12, "closed");
    // Two points are a line, one a point: no spans.
    assert!(catmull_rom::beziers(&fit[..2]).unwrap().is_empty());
}

#[test]
fn a_spline_piece_is_its_spans_and_points_and_reverses() {
    let fit = vec![
        p3(0.0, 0.0, 0.0),
        p3(2.0, 1.0, 0.0),
        p3(4.0, 0.0, 0.0),
        p3(6.0, 1.0, 0.0),
    ];
    let fwd = PointPath {
        pieces: vec![PathPiece::Spline {
            fit: fit.clone(),
            reversed: false,
        }],
    };
    let back = PointPath {
        pieces: vec![PathPiece::Spline {
            fit: fit.clone(),
            reversed: true,
        }],
    };
    let (sf, sb) = (fwd.segs().unwrap(), back.segs().unwrap());
    assert_eq!((sf.len(), sb.len()), (3, 3));
    near_pt(sf[0].start(), fit[0], 1e-12, "forward start");
    near_pt(sb[0].start(), fit[3], 1e-12, "reversed start");
    near_pt(sb[2].end(), fit[0], 1e-12, "reversed end");
    let lf: f64 = sf.iter().map(|s| s.length().unwrap()).sum();
    let lb: f64 = sb.iter().map(|s| s.length().unwrap()).sum();
    near(lf, lb, 1e-12, "same curve, same length");
    // The path's points run the same way.
    near_pt(*fwd.points().last().unwrap(), fit[3], 1e-12, "points end");
    near_pt(
        *back.points().first().unwrap(),
        fit[3],
        1e-12,
        "reversed points start",
    );
    // Stations by arc length: halfway is halfway.
    let (at, _) = along_segs(&sf, 0.5).unwrap();
    let half_way = sf
        .iter()
        .scan(0.0, |acc, s| {
            let l = s.length().unwrap();
            let r = (*acc, l);
            *acc += l;
            Some(r)
        })
        .count();
    assert_eq!(half_way, 3);
    let (a0, _) = along_segs(&sf, 0.0).unwrap();
    near_pt(a0, fit[0], 1e-12, "start");
    let (a1, _) = along_segs(&sf, 1.0).unwrap();
    near_pt(a1, fit[3], 1e-9, "end");
    // The midpoint by length splits the total length: the length of the path to it is half.
    let total = lf;
    let mut seen = 0.0;
    for s in &sf {
        let l = s.length().unwrap();
        if seen + l >= 0.5 * total {
            let (p, _) = s.along((0.5 * total - seen) / l).unwrap();
            near_pt(p, at, 1e-9, "midpoint by length");
            break;
        }
        seen += l;
    }
    // A spline is not a sweep path of lines and arcs.
    assert_eq!(fwd.pieces().unwrap_err(), PathCause::Spline);
    assert_eq!(along_segs(&sf, 1.5).unwrap_err(), PathCause::Interval);
    // A reversed piece reverses its segments.
    let r = PathPiece::Spline {
        fit: fit.clone(),
        reversed: false,
    }
    .reversed();
    assert_eq!(
        r,
        PathPiece::Spline {
            fit,
            reversed: true
        }
    );
}

#[test]
fn an_ellipse_edge_is_rational_quadratic_spans() {
    // Semi-axes 3 and 2: the perimeter is 15.865439589290598 (the elliptic integral).
    let e = scx_curve::Ellipse::new(
        xy(),
        Length::from_mm(3.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let segs = curve_segs(
        &scx_curve::Curve::Ellipse(e),
        [0.0, TAU],
        doc().resolution(),
    )
    .unwrap();
    assert_eq!(segs.len(), 4);
    let total: f64 = segs.iter().map(|s| s.length().unwrap()).sum();
    near(total, 15.865_439_589_290_598, 1e-10, "perimeter");
    for w in segs.windows(2) {
        near_pt(w[0].end(), w[1].start(), 1e-12, "joined");
    }
    // Every span's middle is on the ellipse: (x / 3)^2 + (y / 2)^2 = 1.
    for s in &segs {
        let q = match s {
            PathSeg::Bezier(b) => b.point(0.5).unwrap(),
            _ => panic!("a span"),
        };
        near(
            (q.x / 3.0) * (q.x / 3.0) + (q.y / 2.0) * (q.y / 2.0),
            1.0,
            1e-12,
            "on the ellipse",
        );
    }
}

#[test]
fn a_b_spline_edge_is_its_bezier_spans() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    // Quadratic, two spans on [0, 2]: the spans' ends are the curve's at the knots, their
    // middles the curve's at 1/2 and 3/2.
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let c = NurbsCurve::<3>::new(
        knots,
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 4.0, 0.0],
            [5.0, 4.0, 1.0],
            [7.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let want = |t: f64| {
        let p = c.point(t, scx_nurbs::Approach::Above).unwrap();
        p3(p[0], p[1], p[2])
    };
    let segs = curve_segs(
        &scx_curve::Curve::Nurbs(std::sync::Arc::new(c.clone())),
        [0.0, 2.0],
        doc().resolution(),
    )
    .unwrap();
    assert_eq!(segs.len(), 2);
    near_pt(segs[0].start(), want(0.0), 1e-12, "start");
    near_pt(segs[0].end(), want(1.0), 1e-12, "knot");
    near_pt(segs[1].end(), want(2.0), 1e-12, "end");
    for (k, s) in segs.iter().enumerate() {
        let PathSeg::Bezier(b) = s else {
            panic!("a span")
        };
        near_pt(
            b.point(0.5).unwrap(),
            want(k as f64 + 0.5),
            1e-12,
            "span middle",
        );
    }
    // Part of the interval: [0.5, 1.5] is cut at the knot 1.
    let part = curve_segs(
        &scx_curve::Curve::Nurbs(std::sync::Arc::new(c.clone())),
        [0.5, 1.5],
        doc().resolution(),
    )
    .unwrap();
    assert_eq!(part.len(), 2);
    near_pt(part[0].start(), want(0.5), 1e-12, "cut start");
    near_pt(part[1].end(), want(1.5), 1e-12, "cut end");
}

#[test]
fn edges_of_a_can_are_segments_too() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    for e in m.body.edges() {
        let segs = edge_segs(&m.body, e.id(), doc().resolution()).unwrap();
        let total: f64 = segs.iter().map(|s| s.length().unwrap()).sum();
        assert!(
            ((total - 7.0).abs() < 1e-12) || ((total - TAU * 3.0).abs() < 1e-12),
            "{total}"
        );
    }
}

fn railed(
    segs: &[Segment],
    apex: (f64, f64, f64),
    rails: &[Vec<Point3>],
) -> Result<scx_make::Made<scx_paths::ApexLoft>, HelixCause> {
    let tol = scx_num::units::Accuracy::new(Length::from_mm(1e-3)).unwrap();
    run(|cx| {
        loft_to_point_with_rails(
            segs,
            &xy(),
            Point3::new(apex.0, apex.1, apex.2),
            rails,
            scx_make::RailFit::Scale,
            tol,
            cx,
            &mut Budget::unlimited(),
        )
    })
}

#[test]
fn a_rail_along_a_generator_keeps_the_cone() {
    // A circle of radius 10 to (0, 0, 30) with the generator through (10, 0, 0) as the rail: the
    // stations shrink along it, so the body is the cone, volume pi r^2 h / 3.
    let circle = [Segment::circle(Point2::new(0.0, 0.0), 10.0, Sense::Forward)];
    let rail = vec![vec![
        p3(10.0, 0.0, 0.0),
        p3(5.0, 0.0, 15.0),
        p3(0.0, 0.0, 30.0),
    ]];
    let m = railed(&circle, (0.0, 0.0, 30.0), &rail).unwrap();
    near(
        volume(&m.body).abs(),
        PI * 100.0 * 10.0,
        1e-3,
        "railed cone",
    );
}

#[test]
fn rails_are_checked_by_cause() {
    let circle = [Segment::circle(Point2::new(0.0, 0.0), 10.0, Sense::Forward)];
    // More than the loft's sixteen rails (SolidCraft's `MAX_LOFT_RAILS`) is the cause; three
    // from one point of the loop are the loft's own refusal (they cannot be told apart there).
    let around = |k: usize| {
        let (s, c) = scx_num::fmath::sin_cos(TAU * k as f64 / 17.0);
        vec![p3(10.0 * c, 10.0 * s, 0.0), p3(0.0, 0.0, 30.0)]
    };
    let seventeen: Vec<Vec<Point3>> = (0..17).map(around).collect();
    assert_eq!(
        railed(&circle, (0.0, 0.0, 30.0), &seventeen).unwrap_err(),
        HelixCause::Rails
    );
    let three = vec![vec![p3(10.0, 0.0, 0.0), p3(0.0, 0.0, 30.0)]; 3];
    let e = railed(&circle, (0.0, 0.0, 30.0), &three).unwrap_err();
    assert!(matches!(e, HelixCause::Make(_)), "{e:?}");
    assert_eq!(Caused::kind(&e), scx_num::error::ErrorKind::Refused);
    let dup = vec![vec![p3(10.0, 0.0, 0.0), p3(10.0, 0.0, 0.0)]];
    assert_eq!(
        railed(&circle, (0.0, 0.0, 30.0), &dup).unwrap_err(),
        HelixCause::Rails
    );
    assert_eq!(
        railed(
            &circle,
            (0.0, 0.0, 0.0),
            &[vec![p3(10.0, 0.0, 0.0), p3(0.0, 0.0, 30.0)]]
        )
        .unwrap_err(),
        HelixCause::Apex
    );
    // No rails is the plain loft.
    let plain = railed(&circle, (0.0, 0.0, 30.0), &[]).unwrap();
    near(volume(&plain.body).abs(), PI * 100.0 * 10.0, 1e-9, "plain");
}

#[test]
fn a_pyramid_on_a_rail_through_a_side_s_middle() {
    // A square of side 20 to (0, 0, 30), the rail the line from the middle of its right side to
    // the apex: the stations are the square scaled about the rail's point, the pyramid of volume
    // 400 * 30 / 3.
    let rail = vec![vec![p3(10.0, 0.0, 0.0), p3(0.0, 0.0, 30.0)]];
    let m = railed(&square(10.0), (0.0, 0.0, 30.0), &rail).unwrap();
    near(
        volume(&m.body).abs(),
        400.0 * 30.0 / 3.0,
        1e-3,
        "railed pyramid",
    );
}

fn mesh_volume(m: &scx_mesh::TriMesh) -> f64 {
    let p = m.positions();
    m.triangles()
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| p[v.index()].to_vec());
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

#[test]
fn a_helical_mesh_is_a_closed_outward_screw() {
    // A 2 x 2 square section at radius 20 in the X-Z plane, 3 turns, pitch 8 (more than the
    // section's height): Pappus gives 4 * 2 pi * 20 * 3; the faceted sweep is within its chord error.
    let corners =
        [(19.0, -1.0), (21.0, -1.0), (21.0, 1.0), (19.0, 1.0)].map(|(x, y)| Point2::new(x, y));
    let m = scx_paths::sweep_helix_mesh(
        &meridian(),
        &corners,
        Point3::ORIGIN,
        z(),
        8.0,
        3.0,
        360,
        &doc(),
    )
    .unwrap();
    m.check_closed().unwrap();
    near(
        mesh_volume(&m),
        4.0 * TAU * 20.0 * 3.0,
        2e-3,
        "faceted coil",
    );
    // The same section wound the other way gives the same outward mesh.
    let rev: Vec<Point2> = corners.iter().rev().copied().collect();
    let r = scx_paths::sweep_helix_mesh(
        &meridian(),
        &rev,
        Point3::ORIGIN,
        z(),
        8.0,
        3.0,
        360,
        &doc(),
    )
    .unwrap();
    assert!(mesh_volume(&r) > 0.0);
    near(
        mesh_volume(&r),
        mesh_volume(&m),
        1e-3,
        "winding (the quads split the other way)",
    );
    // An axis out of the section's plane is just as good (the mesh is a rigid motion of points).
    let tilted = scx_paths::sweep_helix_mesh(
        &xy(),
        &corners,
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        8.0,
        1.0,
        64,
        &doc(),
    )
    .unwrap();
    tilted.check_closed().unwrap();
    assert!(mesh_volume(&tilted) > 0.0);
    // Ranges.
    let e = |c: &[Point2], turns: f64, st: usize| {
        scx_paths::sweep_helix_mesh(&meridian(), c, Point3::ORIGIN, z(), 8.0, turns, st, &doc())
            .unwrap_err()
    };
    assert_eq!(e(&corners, 3.0, 4), HelixCause::MeshRange);
    assert_eq!(e(&corners[..2], 3.0, 64), HelixCause::MeshRange);
    assert_eq!(e(&corners, 201.0, 64), HelixCause::Motion);
}

// PT41b: the axis out of the profile's plane, a profile across the helix.
//
// The truth is Pappus for a screw in its general form: a point `p` moves with the velocity
// (per radian) `t(p) = k x (p - o) + lambda k`, and a plane region sweeps the volume
// `Theta * int t . n dA` where the coils stay apart. On a plane `t . n` is affine, so the
// integral is `A * t(c) . n` at the centroid `c`: `V = Theta A |t(c) . n|`. A profile in a
// meridian plane has `t . n = r` (Pappus); one across the axis has `t . n = lambda`.

/// The plane through the origin holding world X, turned `alpha` from world Y towards Z.
fn leaning(alpha: f64) -> Frame {
    let (s, c) = scx_num::fmath::sin_cos(alpha);
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -s, c),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn square_at(c: (f64, f64), h: f64) -> Region {
    let p = |x: f64, y: f64| Point2::new(c.0 + x, c.1 + y);
    let corners = [p(-h, -h), p(h, -h), p(h, h), p(-h, h)];
    Region::new(
        (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// The rectangle from (-20, -1) to (20, 1).
fn strip() -> Region {
    let corners =
        [(-20.0, -1.0), (20.0, -1.0), (20.0, 1.0), (-20.0, 1.0)].map(|(x, y)| Point2::new(x, y));
    Region::new(
        (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// The screw's refusal's name.
fn fault(e: &HelixCause) -> &'static str {
    match e {
        HelixCause::Make(scx_make::MakeError::Refused(scx_make::Refusal::Screw(f))) => f.name(),
        e => panic!("{e:?}"),
    }
}

/// `scx_check` on the body: a clean solid at import scope, and its contract.
fn checked(b: &Brep) {
    run(|cx| {
        let report = scx_check::check(b, cx, scx_check::Scope::Import).unwrap();
        assert!(report.list.is_empty(), "{:?}", report.list);
        assert_eq!(report.class, scx_check::Class::Solid);
        scx_check::contract(b, cx, scx_check::Contacts::Refused).unwrap();
    });
}

fn tilted_owed(m: &scx_make::Made<scx_make::ScrewFaces>) {
    assert_eq!(
        m.faces.basis,
        Some(scx_num::cert::Basis::Sampled {
            owed: scx_num::cert::Owed::HelixTilt
        })
    );
}

#[test]
fn a_disc_across_the_axis_sweeps_its_area_times_the_rise() {
    // The disc of radius 2 at (20, 0) in the plane z = 0, about Z, pitch 8, 1.5 turns:
    // `t . n = lambda` everywhere, so `V = Theta A lambda = turns * pitch * A = 48 pi`.
    let m = sweep_helix(
        &disc(2.0, (20.0, 0.0)),
        &xy(),
        Point3::ORIGIN,
        z(),
        &helix(8.0, 1.5, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    // PF1756: square to the axis, every copy crosses the plane one way and the disc keeps
    // off the axis, read in closed form: nothing is sampled.
    assert_eq!(m.faces.basis, None);
    near(volume(&m.body), 1.5 * 8.0 * PI * 4.0, 1e-9, "flat disc");
    checked(&m.body);
}

#[test]
fn a_leaning_profile_sweeps_pappus_at_its_centroid() {
    // The plane leans 45 degrees between the meridian and the cross-section: its normal
    // `(0, -s, c)`, so `t(p) . n = -s x + lambda c`, at the centroid `x = 20`.
    let alpha = PI / 4.0;
    let (s, c) = scx_num::fmath::sin_cos(alpha);
    let (pitch, turns) = (8.0, 2.0);
    let lambda = pitch / TAU;
    let flux = 20.0 * s - lambda * c;
    for (region, area, what) in [
        (disc(2.0, (20.0, 0.0)), PI * 4.0, "disc"),
        (square_at((20.0, 0.0), 1.5), 9.0, "square"),
    ] {
        let m = sweep_helix(
            &region,
            &leaning(alpha),
            Point3::ORIGIN,
            z(),
            &helix(pitch, turns, &[]),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        tilted_owed(&m);
        near(volume(&m.body), TAU * turns * area * flux, 1e-3, what);
        checked(&m.body);
    }
}

#[test]
fn a_profile_beside_the_axis_sweeps_cylinders_along_it() {
    // The plane x = 5, parallel to Z and off it: its x is world Y, its y world Z. A square
    // 2 x 2 at y in [10, 12]: `t . n = (p - o) . (n x k) = -y`, so `V = Theta A 11`; its two
    // sides along Z sweep cylinders of radius `sqrt(25 + y^2)`.
    let plane = Frame::new(
        Point3::new(5.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let m = sweep_helix(
        &square_at((11.0, 0.0), 1.0),
        &plane,
        Point3::ORIGIN,
        z(),
        &helix(6.0, 1.25, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    tilted_owed(&m);
    near(volume(&m.body), TAU * 1.25 * 4.0 * 11.0, 1e-3, "beside");
    let mut radii: Vec<f64> = m
        .body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        })
        .collect();
    radii.sort_by(f64::total_cmp);
    radii.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let want = [125.0_f64.sqrt(), 169.0_f64.sqrt()];
    assert_eq!(radii.len(), 2, "{radii:?}");
    for (g, w) in radii.iter().zip(want) {
        assert!((g - w).abs() < 1e-9, "{g} vs {w}");
    }
    checked(&m.body);
}

#[test]
fn a_tilted_screw_rises_its_pitch_a_turn() {
    // Two whole turns: each corner of the leaning square ends where it began, risen twice the
    // pitch along the axis (the closed form of the motion), within the resolution's approx.
    let alpha = PI / 3.0;
    let (pitch, turns) = (7.0, 2.0);
    let plane = leaning(alpha);
    let m = sweep_helix(
        &square_at((20.0, 0.0), 1.5),
        &plane,
        Point3::ORIGIN,
        z(),
        &helix(pitch, turns, &[]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let approx = doc().resolution().approx().mm();
    let pts: Vec<Point3> = m.body.vertices().map(scx_brep::Vertex::point).collect();
    for (x, y) in [(18.5, -1.5), (21.5, -1.5), (21.5, 1.5), (18.5, 1.5)] {
        let start = plane.origin() + *plane.x() * x + *plane.y() * y;
        let end = start + z() * (pitch * turns);
        for want in [start, end] {
            let d = pts
                .iter()
                .map(|p| p.distance(want))
                .fold(f64::MAX, f64::min);
            assert!(d <= approx, "corner {want:?}: nearest vertex {d}");
        }
    }
    checked(&m.body);
}

#[test]
fn a_tilted_screw_is_refused_by_cause() {
    let name = |plane: &Frame, r: &Region, o: Point3, h: Helix<'_>| {
        fault(&sweep_helix(r, plane, o, z(), &h, &mut PlainCx::new().cx(&doc())).unwrap_err())
    };
    // The plane leans so that the motion runs along it: `t . n = -s x + lambda c` is zero at
    // `x = lambda c / s`, inside the disc (lambda = 20 / tan(alpha) puts it at the centre).
    let alpha = PI / 4.0;
    let pitch = TAU * 20.0;
    assert_eq!(
        name(
            &leaning(alpha),
            &disc(2.0, (20.0, 0.0)),
            Point3::ORIGIN,
            helix(pitch, 0.5, &[])
        ),
        "along"
    );
    // Coils: the leaning square reaches along the axis, carried back to one half-plane, more
    // than a pitch of 2.
    assert_eq!(
        name(
            &leaning(alpha),
            &square_at((20.0, 0.0), 1.5),
            Point3::ORIGIN,
            helix(2.0, 2.0, &[])
        ),
        "coils"
    );
    // A radial law moves a profile within its half-plane, which one across the helix has not.
    let law = [(0.0, 0.0), (1.0, 2.0)];
    assert_eq!(
        name(
            &xy(),
            &disc(2.0, (20.0, 0.0)),
            Point3::ORIGIN,
            helix(8.0, 1.0, &law)
        ),
        "law_across"
    );
    // The axis through the profile, leaning along a long strip and rising too slowly for every
    // copy to cross the plane one way. (PF1755: the disc in z = 0 about Z through its centre
    // builds, a twisted extrusion; see helical_sweeps_are_refused_by_cause.)
    assert_eq!(
        fault(
            &sweep_helix(
                &strip(),
                &xy(),
                Point3::ORIGIN,
                Vec3::new(1.0, 0.0, 1.0),
                &helix(6.0 * PI, 0.1, &[]),
                &mut PlainCx::new().cx(&doc())
            )
            .unwrap_err()
        ),
        "around"
    );
}

/// PF1489: the foot that places the section's point on the face spends the context's budget.
#[test]
fn a_face_section_ends_by_the_contexts_budget() {
    let b = block(&xy(), [10.0, 8.0, 6.0].map(Length::from_mm), &doc())
        .unwrap()
        .body;
    let top = top_of(&b, 6.0);
    let doc = doc();
    let mut plain = PlainCx::with_budget(0);
    let spent = face_section_along(
        &b,
        top,
        p3(5.0, 3.0, 6.0),
        Vec3::new(1.0, 0.0, 0.0),
        &mut plain.cx(&doc),
    )
    .unwrap_err();
    assert!(
        matches!(
            &spent,
            SectionCause::Section(scx_boolean::BooleanError::Exhausted { .. })
        ),
        "{spent:?}"
    );
}

/// PF6707: a cusp between arcs of radius 1000, its far end drawn 1e-6 off so that the sides may
/// cross as the numbers have it, lofts to a point with the warning; the exact one says nothing.
#[test]
fn a_loop_that_may_cross_lofts_to_a_point_with_a_warning() {
    use scx_brep::op::{Outcome, WarningKind};
    let y = 1000.0 - f64::sqrt(1000.0 * 1000.0 - 100.0);
    let named = |d: f64| -> Vec<[usize; 2]> {
        let at = Point2::new;
        let (o, up, down) = (at(0.0, 0.0), at(10.0, y + d), at(10.0, -y));
        let cusp = [
            Segment::arc(at(0.0, 1000.0), up, o, Sense::Reversed),
            Segment::arc(at(0.0, -1000.0), o, down, Sense::Reversed),
            Segment::line(down, up),
        ];
        let made = lofted_with(&cusp, (5.0, 0.0, 10.0)).unwrap();
        let of = |w: &scx_brep::op::Warning| match w.kind {
            WarningKind::SectionMayCross { segments, .. } => Some(segments),
            _ => None,
        };
        made.warnings().iter().filter_map(of).collect()
    };
    let none: Vec<[usize; 2]> = Vec::new();
    assert_eq!(named(-1e-6), [[0, 1]]);
    assert_eq!(named(0.0), none);
}
