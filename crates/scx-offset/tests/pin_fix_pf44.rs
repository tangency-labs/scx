// Written for solidcorex. Apache-2.0.
//! The shell scenarios of pin-fix row PF44 (research 80 PM1-5-c and PM1-5-e1), each against
//! its closed form:
//!
//! - #23785 (solidcraft#19692): a ball cut flat with a blind hole whose side runs 1e-4
//!   inside the rim, shelled closed, its hole's offset 1e-4 inside the ball's on the
//!   sphere's seam meridian; and the cylinder just inside a ball at its seam cut from it.
//! - #23953 (#22790): a thin lofted neck on a cylinder stays solid, as it does on a block;
//!   the neck flaring out again past twice the wall is refused.
//! - #23976 (#18285): a cylinder with a notch on its top rim hollows open at its top alike at
//!   every angle round its axis.
//! - #23690 (solidcraft#22787): a boss overhanging the block's edge by 1e-6 and 1e-5 shells
//!   closed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, powi, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::Segment;
use scx_surface::Surface;

/// Where SolidCraft puts a cylinder's seam, radians off +X.
const SEAM: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

/// The frame at `o` about +Z with its x axis `turn` radians off +X.
fn turned(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(turn), sin(turn), 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &turned(o, 0.0),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The cylinder of radius `r` and height `h` on `o` about +Z, its seam at [`SEAM`] or `seam`.
fn cylinder(o: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    scx_make::cylinder(
        &turned(o, seam),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn ball(r: f64) -> Brep {
    scx_make::sphere(
        &turned([0.0; 3], 0.0),
        mm(r),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| boolean(a, b, o, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// `body` shelled by `t` (inward when negative) open at `open`, checked solid; its volume.
fn shelled(body: &Brep, open: &[FaceId], t: f64) -> Result<f64, String> {
    let done =
        with_cx(|cx| shell(body, open, mm(t), Join::Extend, cx)).map_err(|e| format!("{e:?}"))?;
    match class(&done.body) {
        Class::Solid => Ok(vol(&done.body)),
        c => Err(format!("{c:?}")),
    }
}

/// The area of the overlap of two discs of radii `r1`, `r2` whose centres are `d` apart.
fn discs_overlap(r1: f64, r2: f64, d: f64) -> f64 {
    let a1 = acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1));
    let a2 = acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2));
    let k = ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    r1 * r1 * a1 + r2 * r2 * a2 - 0.5 * k
}

// ------------------------------------------------------------------- #23785

/// #23785 (solidcraft#19692): a ball r 1080 less a cylinder r 235, 960 high from z = -360,
/// its axis at x = `c`, so its far side is 1e-4 or 2e-4 inside the sphere where the
/// sphere's seam meridian (+X) runs; the surfaces cross there at about 4.3e-4 or 6.1e-4
/// rad. The pin's volumes (the lens of each section integrated at 30 digits).
#[test]
fn a_cylinder_just_inside_a_ball_at_its_seam_is_cut_from_it() {
    let whole = 4.0 / 3.0 * PI * powi(1080.0, 3);
    let mut fails = Vec::new();
    for (c, cut) in [
        (844.9999, 154_977_876.043_378_75),
        (844.9998, 154_977_899.225_839_3),
    ] {
        let hole = cylinder([c, 0.0, -360.0], 235.0, 960.0, SEAM);
        match op(&ball(1080.0), &hole, BooleanOp::Subtract) {
            Err(e) => fails.push(format!("{c}: {e}")),
            Ok(d) => {
                let (got, want) = (vol(&d), whole - cut);
                if class(&d) != Class::Solid || rel(got, want) > 1e-9 {
                    fails.push(format!("{c}: {got} vs {want}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #23785 (solidcraft#19692): a ball r 1200 cut flat at z = 720, less a blind hole r 115,
/// 960 deep from z = -240, its axis at x = 844.9999 (its side 1e-4 inside the rim), shelled
/// closed with walls of 120. The hole's offset, r 235, stands 1e-4 inside the ball's, r
/// 1080, on that sphere's seam meridian. The pin's closed form: 1989793649.4459616.
#[test]
fn a_cut_ball_with_a_hole_just_inside_its_rim_shells_closed_to_its_closed_form() {
    let cut = op(
        &ball(1200.0),
        &block([-1201.0, -1201.0, 720.0], [2402.0, 2402.0, 1200.0]),
        BooleanOp::Subtract,
    )
    .unwrap();
    let hole = cylinder([844.9999, 0.0, -240.0], 115.0, 960.0, SEAM);
    let b = op(&cut, &hole, BooleanOp::Subtract).unwrap();
    let got = shelled(&b, &[], -120.0).unwrap();
    let want = 1_989_793_649.445_961_6;
    assert!(rel(got, want) < 1e-9, "{got} vs {want}");
}

// ------------------------------------------------------------------- #23953

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

/// The square of half side `h` centred on the axis, its corners at 45 degrees.
fn square(h: f64) -> Vec<Segment> {
    let p = [[h, -h], [h, h], [-h, h], [-h, -h]];
    (0..4).map(|i| line(p[i], p[(i + 1) % 4])).collect()
}

/// The circle r 2 on the axis as four quarter arcs, each spanning a side of [`square`].
fn quarters() -> Vec<Segment> {
    let at = |a: f64| Point2::new(2.0 * cos(a), 2.0 * sin(a));
    (0..4u8)
        .map(|i| Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: at(f64::from(i) * PI / 2.0 - PI / 4.0),
            end: at(f64::from(i + 1) * PI / 2.0 - PI / 4.0),
            sense: Sense::Forward,
        })
        .collect()
}

/// The ruled loft from `a` at height `za` to `b` at `zb`.
fn ruled_loft(a: Vec<Segment>, za: f64, b: Vec<Segment>, zb: f64) -> Brep {
    loft_through(vec![(a, za), (b, zb)])
}

/// The loft through the sections `(profile, height)`, bottom up.
fn loft_through(at: Vec<(Vec<Segment>, f64)>) -> Brep {
    use scx_make::loft::{Loft, LoftRules, Section, loft};
    let sections: Vec<Section> = at
        .into_iter()
        .map(|(p, z)| Section::new(turned([0.0, 0.0, z], 0.0), p))
        .collect();
    loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// #23953 (#22790): a neck ruled from a 4 x 4 square to a circle r 2, 16 above it, on the
/// top of a cylinder r 20, 60 high (seam at [`SEAM`]), and of a 60 x 40 x 25 block, shelled
/// closed with a 2.4 wall. The neck lies between the planes x = -2 and x = 2, so it holds no
/// cavity and stays solid. The neck is 64 pi (2 + sqrt2) / 3; the voids pi 17.6^2 55.2 and
/// 55.2 x 35.2 x 20.2.
#[test]
fn a_thin_lofted_neck_stays_solid_on_a_cylinder_as_on_a_block() {
    let neck_volume = 64.0 * PI * (2.0 + 2f64.sqrt()) / 3.0;
    let neck = |z: f64| ruled_loft(square(2.0), z, quarters(), z + 16.0);
    let n = vol(&neck(60.0));
    assert!(rel(n, neck_volume) < 1e-9, "{n} vs {neck_volume}");
    let mut fails = Vec::new();
    for (base, z, whole, void) in [
        (
            cylinder([0.0; 3], 20.0, 60.0, SEAM),
            60.0,
            PI * 400.0 * 60.0,
            PI * powi(17.6, 2) * 55.2,
        ),
        (
            block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            25.0,
            60_000.0,
            55.2 * 35.2 * 20.2,
        ),
    ] {
        let b = op(&base, &neck(z), BooleanOp::Union).unwrap();
        assert!(rel(vol(&b), whole + neck_volume) < 1e-9, "{z}");
        let want = whole + neck_volume - void;
        match shelled(&b, &[], -2.4) {
            Ok(got) if rel(got, want) < 1e-9 => {}
            other => fails.push(format!("on top at {z}: {other:?} vs {want}")),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #23953 (#22790): the neck flaring out again past its circle r 2 at 10 high to a 12 x 12
/// square 16 high (one loft through the three sections), on the same cylinder: no two planes square to the top and 4.8 apart hold
/// it, so it is no feature the wall fills, and the shell is refused.
#[test]
fn a_lofted_neck_flaring_wider_than_twice_the_wall_on_a_cylinder_is_refused() {
    let neck = loft_through(vec![
        (square(2.0), 60.0),
        (quarters(), 70.0),
        (square(6.0), 76.0),
    ]);
    let b = op(
        &cylinder([0.0; 3], 20.0, 60.0, SEAM),
        &neck,
        BooleanOp::Union,
    )
    .unwrap();
    let got = with_cx(|cx| shell(&b, &[], mm(-2.4), Join::Extend, cx));
    assert!(got.is_err(), "built {:?}", got.map(|d| vol(&d.body)));
}

// ------------------------------------------------------------------- #23976

/// A Ø20 x 50 cylinder about +Z with a Ø2.4 x 10 notch cut into its top rim, the notch's
/// axis on the rim `at` degrees round from +X (#18285), each cylinder's seam at `seam`.
fn notched_cylinder(at: f64, seam: f64) -> Result<Brep, String> {
    let a = at.to_radians();
    let notch = cylinder([10.0 * cos(a), 10.0 * sin(a), 40.0], 1.2, 10.0, seam);
    op(
        &cylinder([0.0; 3], 10.0, 50.0, seam),
        &notch,
        BooleanOp::Subtract,
    )
}

/// The plane face at height `z`.
fn top(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The notched cylinder shelled 1 in, open at its top, at each `(seam, notch angle)`: the
/// body less the r 9 cylinder from z = 1 less the notch grown by 1,
/// `pi 100 50 - 10 L(10, 1.2) - [pi 81 49 - 11 L(9, 2.2)]`, L the lens.
fn notched_shells(cases: &[(f64, f64)]) {
    let want = PI * 100.0 * 50.0
        - 10.0 * discs_overlap(10.0, 1.2, 10.0)
        - (PI * 81.0 * 49.0 - 11.0 * discs_overlap(9.0, 2.2, 10.0));
    assert!(
        rel(want, 3_251.055_775_250_6) < 1e-12,
        "the closed form {want}"
    );
    let mut fails = Vec::new();
    for &(seam, at) in cases {
        let case = format!("seam {seam}, notch at {at}");
        let body = match notched_cylinder(at, seam) {
            Ok(b) => b,
            Err(e) => {
                fails.push(format!("{case}: input {e}"));
                continue;
            }
        };
        match shelled(&body, &[top(&body, 50.0)], -1.0) {
            Ok(got) if rel(got, want) < 1e-9 => {}
            other => fails.push(format!("{case}: {other:?}")),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #23976 (#18285): the notched cylinder is the same part wherever the notch is round the
/// axis, the notch wall's seam beside the wall's end among them (the pin's second class:
/// 135, 150 and 280 round from [`SEAM`]).
#[test]
fn a_cylinder_notched_on_its_rim_shells_alike_at_every_angle_round_its_axis() {
    notched_shells(&[
        (SEAM, 0.0),
        (SEAM, 90.0),
        (SEAM, 135.0),
        (SEAM, 150.0),
        (SEAM, 280.0),
        (0.0, 120.0),
        (0.0, 240.0),
    ]);
}

/// #23976 (#18285), the pin's first class: the outer seam 6.9 to 11.9 degrees from the
/// notch's middle, so its end moves off the rim onto the notch's offset floor, the seam where
/// it was (PF610, PF9303).
#[test]
fn a_cylinder_notched_beside_its_seam_shells_as_at_every_other_angle() {
    notched_shells(&[(SEAM, 25.0), (SEAM, 45.0), (0.0, 10.0), (0.0, 350.0)]);
}

/// PF610: every whole degree of the first class, and one past it, both sides of the seam.
#[test]
fn a_notch_at_each_degree_beside_the_seam_shells_alike() {
    let cases: Vec<(f64, f64)> = (6..=12)
        .flat_map(|d| [(0.0, f64::from(d)), (0.0, f64::from(-d))])
        .collect();
    notched_shells(&cases);
}

/// PF610: notches on both sides of the seam (it keeps the arc between them), and one notch
/// above another, where both the seam's ends leave their rims. The body less its cavity;
/// the bottom notch's cavity is 10 high, from z = 1 to 11.
#[test]
fn notches_round_the_seam_and_at_both_its_ends_shell_to_their_closed_forms() {
    let (small, grown) = (
        discs_overlap(10.0, 1.2, 10.0),
        discs_overlap(9.0, 2.2, 10.0),
    );
    let plain = PI * 100.0 * 50.0 - PI * 81.0 * 49.0;
    for (notches, cavity) in [
        (vec![(11.0, 40.0), (-16.0, 40.0)], 22.0),
        (vec![(9.0, 40.0), (180.0, 40.0)], 22.0),
        (vec![(9.0, 40.0), (9.0, 0.0)], 21.0),
    ] {
        let mut body = cylinder([0.0; 3], 10.0, 50.0, 0.0);
        for &(at, z) in &notches {
            let a = f64::to_radians(at);
            let notch = cylinder([10.0 * cos(a), 10.0 * sin(a), z], 1.2, 10.0, 0.0);
            body = op(&body, &notch, BooleanOp::Subtract).unwrap();
        }
        let want = plain - 20.0 * small + cavity * grown;
        let got = shelled(&body, &[top(&body, 50.0)], -1.0);
        assert!(
            got.as_ref().is_ok_and(|&g| rel(g, want) < 1e-9),
            "{notches:?}: {got:?} vs {want}"
        );
    }
}

/// Two notches whose offsets grow into each other (each takes 12.3 degrees of the r 9 rim
/// either way, and they stand less than 24.6 apart) consume the rim between them: no seam
/// helps, so the first refusal stands wherever the seam is, and none is a passed seam's.
#[test]
fn notches_grown_into_each_other_are_refused_wherever_the_seam_is() {
    for at in [[8.0, -8.0], [8.0, -15.0], [5.0, 20.0], [100.0, 115.0]] {
        let body = at
            .iter()
            .fold(cylinder([0.0; 3], 10.0, 50.0, 0.0), |b, d: &f64| {
                let a = d.to_radians();
                let notch = cylinder([10.0 * cos(a), 10.0 * sin(a), 40.0], 1.2, 10.0, 0.0);
                op(&b, &notch, BooleanOp::Subtract).unwrap()
            });
        let got = shelled(&body, &[top(&body, 50.0)], -1.0).unwrap_err();
        assert!(!got.contains("SeamPassed"), "notches at {at:?}: {got}");
    }
}

/// PF610: the seam turned for the shell is turned back after it: the outer wall keeps its
/// id, its surface and its seam.
#[test]
fn a_shell_that_turned_its_seam_keeps_the_input_seam() {
    let body = notched_cylinder(10.0, 0.0).unwrap();
    let wall = |b: &Brep| {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Cylinder(c)
                    if (c.radius().mm() - 10.0).abs() < 1e-9)
            })
            .map(|f| (f.id(), f.surface().clone()))
            .unwrap()
    };
    let open = [top(&body, 50.0)];
    let made = with_cx(|cx| shell(&body, &open, mm(-1.0), Join::Extend, cx))
        .unwrap()
        .body;
    assert_eq!(wall(&made), wall(&body));
}

// ------------------------------------------------------------------- #23690

/// #23690 (solidcraft#22787): a boss r 2.4, 4.8 high (seam at [`SEAM`]) on a 60 x 40 x 25
/// block, its axis at x = 27.6 + `over`, overhanging the +X side by `over`, shelled closed
/// with walls of 0.5 and 1: the block and boss less the block's inset and the boss's cavity
/// of radius 2.4 - t, 4.8 high. The side's inset plane, run on (`Join::Extend`) up to the
/// inset of the boss's overhanging bottom at 25 + t, trims the cavity by the lens of the
/// cavity's circle past it over the 2t between 25 - t and 25 + t: `2 t lens(2.4 - t, over)`,
/// under 1e-8 mm^3 below the resolution. Fails are collected per overhang and wall.
fn boss_overhang_fails(overs: &[f64]) -> Vec<String> {
    let body = 60.0 * 40.0 * 25.0 + PI * 2.4 * 2.4 * 4.8;
    let mut fails = Vec::new();
    for &over in overs {
        let b = op(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &cylinder([27.6 + over, 0.0, 25.0], 2.4, 4.8, SEAM),
            BooleanOp::Union,
        );
        let b = match b {
            Ok(b) => b,
            Err(e) => {
                fails.push(format!("over {over}: input {e}"));
                continue;
            }
        };
        for t in [0.5, 1.0] {
            let r = 2.4 - t;
            let lens =
                r * r * acos((r - over) / r) - (r - over) * (2.0 * r * over - over * over).sqrt();
            let want =
                body - (60.0 - 2.0 * t) * (40.0 - 2.0 * t) * (25.0 - 2.0 * t) - PI * r * r * 4.8
                    + 2.0 * t * lens;
            match shelled(&b, &[], -t) {
                Ok(got) if (got - want).abs() <= 1e-6 => {}
                other => fails.push(format!("over {over}, wall {t}: {other:?} vs {want}")),
            }
        }
    }
    fails
}

/// #23690 below the resolution: the boss over the edge by 1e-8 and 1e-6 unions to the
/// block's side untouched (the lens is within coincidence of the side) and shells.
#[test]
fn a_boss_overhanging_the_outer_edge_below_the_resolution_shells() {
    let fails = boss_overhang_fails(&[1e-8, 1e-6]);
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #23690 at the resolution: over by 1e-5 the union keeps the lens on the side (9 faces, a
/// valid solid), and the shell's cavity loops cross on the side face.
#[test]
fn a_boss_overhanging_the_outer_edge_by_the_contact_tolerance_shells() {
    let fails = boss_overhang_fails(&[1e-5]);
    assert!(fails.is_empty(), "{fails:#?}");
}

/// PF612: #23690's "any amount from 1e-8 up", between the steps above. Just past the
/// resolution (1.00001e-5 up to about 1.4e-5) the lens face of the union is narrower than the
/// coincidence reach of its edges, so every inside point of it lies on an edge of the shell's
/// cover (`terms`, the union read again of its faces' sides); the Boolean places it on the
/// cover's coincident lens (`classify`, PF612), where it was a classify defect.
#[test]
fn a_boss_overhanging_the_outer_edge_between_the_steps_shells() {
    let fails = boss_overhang_fails(&[
        1e-7, 5e-6, 9.99e-6, 1.00001e-5, 1.0001e-5, 1.001e-5, 1.01e-5, 1.1e-5, 1.2e-5, 1.4e-5,
        2e-5, 5e-5,
    ]);
    assert!(fails.is_empty(), "{fails:#?}");
}

/// PF2667, re-expected by PF2788: just past the resolution (1.00001e-5 to 1.4e-5) the
/// union keeps the boss's underside past the side, a sliver up to the overhang wide (the
/// 12-10 sub-resolution ruling, clause (e): nothing at or above the resolution is removed),
/// so the shell keeps it too: the sliver moved in with the top and the side, 18 faces, 40
/// edges and 26 vertices, a solid clean under the full check (the union too), its volume
/// the closed form (`a_boss_overhanging_the_outer_edge_between_the_steps_shells`). At
/// 1.00001e-5 the sliver's two long edges stand 1e-10 past the reach: the check reads that
/// by a point's closed-form gap from a line. Before PF2788 the union
/// collapsed the sliver as a lens, leaving the chord on the side plane off the boss's
/// cylinder by up to the overhang, and this test proved the shell linked each moved
/// vertex to that chord by the side's and the cylinder's section (the pin's 16 faces, 38
/// edges and 26 vertices; the pin drops the sliver, `boss-over-edge-sliver-dropped`).
///
/// The counts are the union's 9, 19 and 12 twice, and at each of the two corners where the top, the
/// side, the boss and its underside met one edge and one vertex more, the corner parted (row
/// PF12993). The cavity's cylinder keeps the seam where the boss has it, with a corner of its
/// own at the foot; it was turned onto one of the two corners before, an edge and a vertex less.
#[test]
fn a_boss_overhanging_the_outer_edge_just_past_the_resolution_shells_its_sliver() {
    for over in [1.00001e-5, 1.001e-5, 1.4e-5] {
        let b = op(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &cylinder([27.6 + over, 0.0, 25.0], 2.4, 4.8, SEAM),
            BooleanOp::Union,
        )
        .unwrap();
        assert_eq!(b.faces().count(), 9, "{over}");
        let made = with_cx(|cx| shell(&b, &[], mm(-0.5), Join::Extend, cx))
            .unwrap()
            .body;
        assert_eq!(
            (
                made.faces().count(),
                made.edges().count(),
                made.vertices().count()
            ),
            (18, 40, 26),
            "{over}"
        );
        let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert_eq!(found.class, Class::Solid, "{over}");
        assert!(found.list.is_empty(), "{over}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{over}: {:?}", found.undecided);
        let union = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(union.list.is_empty(), "{over}: {:?}", union.list);
        assert!(union.undecided.is_empty(), "{over}: {:?}", union.undecided);
    }
}

/// PF1187: past the resolution (1e-4, 1e-3, 1e-2) the boss's overhanging bottom stays a face
/// of the union, and the shell keeps the lens of wall beside it. Over by 1e-4 and 1e-3 at a
/// wall of 0.5, the cavity's lens face under the boss is 1e-3 wide and its plane's frame
/// (from the shell's half-space block) lies 400 away; the volume refused `StepControl` until
/// a plane face's rounding was read over its narrower width (`scx_mass`).
#[test]
fn a_boss_overhanging_the_outer_edge_past_the_resolution_shells() {
    let fails = boss_overhang_fails(&[1e-4, 1e-3, 1e-2]);
    assert!(fails.is_empty(), "{fails:#?}");
}

/// PF9303: the shell of a notch beside the seam builds on the first try, the seam where it was:
/// it no longer owes `Owed::PinRetry`, the pin's own retry with the seam turned clear of the
/// notch (RD51, PF1259).
#[test]
fn a_notch_beside_the_seam_shells_without_the_seam_retry() {
    let owes = |at: f64| {
        let body = notched_cylinder(at, 0.0).unwrap();
        let made = with_cx(|cx| shell(&body, &[top(&body, 50.0)], mm(-1.0), Join::Extend, cx))
            .unwrap()
            .body;
        made.edges().any(|e| {
            e.accuracy().and_then(|r| r.basis.owed()) == Some(scx_num::cert::Owed::PinRetry)
        })
    };
    assert!(!owes(10.0), "the notch beside the seam");
    assert!(!owes(120.0), "the notch clear of the seam");
}
