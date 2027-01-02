// Written for solidcorex. Apache-2.0.
//! The pin's crossing-loop scenarios (its `offset_executive::crossing_loops`), each against its
//! closed form: an offset or drafted face whose loops cross once its walls move.
//!
//! - #18301 (solidcraft, stress corpus S0561): a cone's top moved up past a hole's reach, the
//!   hole touching the rim (`pin_move_pm1_4c` holds the hole clear of it).
//! - #18374: a cylinder with a boss near its rim, its side drafted under the boss.
//! - S8075: a cylinder with three blind holes, its side drafted through the hole walls.
//! - fork 1b016ca: a ribbed block shelled open at the rib's outer side (the cavity's floor
//!   under the opening).
//! - solidcore#3329: a drafted boss shelled open at its top (a region under no opening).
//! - solidcore#1442: walls that touch without crossing are refused; apart or crossing build.
//! - solidcraft#16983: a rib thinner than two walls, its top turned inside out, stays solid.
//! - A side moved past a triangular hole's corner crosses its loop there (the pin's
//!   `AtLoopVertex`), and past a diamond's touches it.
//! - A face coming apart: a slot moved through its block's side (the pin's `NoRoom`), and a
//!   block shelled past the bridge between its halves (the pin's `NotManifoldSolid`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, cos, powi, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, OffsetError, WallContact, offset_faces, shell};
use scx_surface::{Plane, Surface};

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
        RelAccuracy::new(1e-11).unwrap(),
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

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &up(o),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The plane face square to z at height `z` (its whole extent there).
fn flat_at(b: &Brep, z: f64, tol: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame()
                    .z()
                    .as_vec()
                    .cross(Vec3::new(0.0, 0.0, 1.0))
                    .length()
                    < 1e-12
                    && (s.frame().origin().z - z).abs() < tol
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The plane face square to `n` through `p`.
fn plane_face(b: &Brep, p: [f64; 3], n: [f64; 3]) -> FaceId {
    let (p, n) = (Point3::new(p[0], p[1], p[2]), Vec3::new(n[0], n[1], n[2]));
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let z = s.frame().z().as_vec();
                z.dot(n).abs() > 1.0 - 1e-12 && (p - s.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn near(case: &str, got: f64, want: f64, rel: f64) -> Result<(), String> {
    if (got - want).abs() <= rel * want.abs() {
        Ok(())
    } else {
        Err(format!("{case}: {got} vs {want}"))
    }
}

/// The 32-point Gauss-Legendre rule on `[a, b]` of `f`, by Newton on the Legendre roots.
fn gauss(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: usize = 32;
    let (mut sum, half, mid) = (0.0, 0.5 * (b - a), 0.5 * (a + b));
    for i in 1..=N / 2 {
        #[allow(clippy::cast_precision_loss)]
        let mut x = cos(PI * (i as f64 - 0.25) / (N as f64 + 0.5));
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=N {
                #[allow(clippy::cast_precision_loss)]
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            #[allow(clippy::cast_precision_loss)]
            let n = N as f64;
            dp = n * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        sum += w * (f(mid + half * x) + f(mid - half * x));
    }
    sum * half
}

/// The area common to the discs of radii `r` and `s` whose centres are `d` apart.
fn discs_overlap(r: f64, s: f64, d: f64) -> f64 {
    if d >= r + s {
        return 0.0;
    }
    if d <= (r - s).abs() {
        let m = r.min(s);
        return PI * m * m;
    }
    let a = acos((d * d + r * r - s * s) / (2.0 * d * r));
    let b = acos((d * d + s * s - r * r) / (2.0 * d * s));
    r * r * a + s * s * b - 0.5 * ((-d + r + s) * (d + r - s) * (d - r + s) * (d + r + s)).sqrt()
}

/// #18301: the frustum r 25 at z 0 to r 10 at z 50 less a blind hole r 1.2 from z 40 up,
/// its axis `x` out turned `turn` about the cone's axis.
fn holed_cone(x: f64, turn: f64) -> Brep {
    let cone = scx_make::cone(
        &Frame::WORLD,
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    op(
        &cone,
        &cylinder([x * cos(turn), x * sin(turn), 40.0], 1.2, 10.0),
        BooleanOp::Subtract,
    )
}

/// #18301 with the hole's rim touching the cone's top rim (x = 8.79999): the top moved up 8
/// opens the hole through the side from `z0 = (25 - 9.99999) / 0.3`, the issue's
/// 52946.19784613412 within the 1e-5 notch's 5.33e-6; down 8, a blind hole 2 deep in the
/// frustum to z 42. Both with the hole on the seam's side and turned 30 degrees.
#[test]
fn a_cones_top_moved_past_a_hole_touching_its_rim_opens_or_stays_blind() {
    let x = 8.79999;
    let side = |z: f64| 25.0 - 0.3 * z;
    let frustum = |h: f64| PI * h / 3.0 * (25.0 * 25.0 + 25.0 * side(h) + side(h) * side(h));
    let z0 = (25.0 - (x + 1.2)) / 0.3;
    let hole = PI * 1.2 * 1.2 * (z0 - 40.0) + gauss(z0, 58.0, |z| discs_overlap(side(z), 1.2, x));
    let opened = frustum(58.0) - hole;
    assert!(
        (opened - 52_946.197_846_134_12).abs() < 1e-6 * opened,
        "{opened}"
    );
    let blind = frustum(42.0) - PI * 1.2 * 1.2 * 2.0;
    let mut fails = Vec::new();
    for turn in [0.0, PI / 6.0] {
        let b = holed_cone(x, turn);
        let top = flat_at(&b, 50.0, 1e-4);
        for (d, want, tol) in [(8.0, opened, 5.33e-6), (-8.0, blind, 1e-9 * blind)] {
            let case = format!("turn {turn} moved {d}");
            match with_cx(|cx| offset_faces(&b, &[(top, mm(d))], Join::Extend, cx)) {
                Err(e) => fails.push(format!("{case}: {e:?}")),
                Ok(done) => {
                    if class(&done.body) != Class::Solid {
                        fails.push(format!("{case}: not solid"));
                    }
                    let got = vol(&done.body);
                    if (got - want).abs() > tol + 1e-9 * want {
                        fails.push(format!("{case}: {got} vs {want}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #18374: a cylinder r 1.5, z 0 to 4, with a 0.36 cube on its top 0.12 in from the rim; the
/// side drafted 3 degrees about its base leans in under the cube, which stays as it was: the
/// frustum plus the cube.
#[test]
fn a_cylinder_with_a_boss_near_its_rim_drafts_under_the_boss() {
    let b = op(
        &cylinder([0.0; 3], 1.5, 4.0),
        &block([1.02, -0.18, 4.0], [0.36, 0.36, 0.36]),
        BooleanOp::Union,
    );
    let side = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let three = 3f64.to_radians();
    let neutral = Plane::new(Frame::WORLD);
    let d = with_cx(|cx| {
        scx_offset::draft_faces(
            &b,
            &[side],
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(three),
            cx,
        )
    })
    .unwrap();
    let small = 1.5 - 4.0 * tan(three);
    let want = PI * 4.0 * (1.5 * 1.5 + 1.5 * small + small * small) / 3.0 + 0.36 * 0.36 * 0.36;
    assert_eq!(class(&d.body), Class::Solid);
    near("drafted", vol(&d.body), want, 1e-9).unwrap();
    // As the pin's: the cone, its base and top, the cube's underside past the cone (the top's
    // lens, turned) and the cube's five other faces.
    assert_eq!(d.body.faces().count(), 9);
}

/// S8075: a cylinder r 600, z 0 to 2400, less three blind holes r 60 from z 1920 up at
/// x = -480; drafting the side 3 degrees opens them through it. The volume: the frustum less
/// each hole's disc where it lies inside the side's circle.
#[test]
fn a_cylinder_with_three_blind_holes_drafts_through_the_hole_walls() {
    let mut b = cylinder([0.0; 3], 600.0, 2400.0);
    for y in [-180.0, 0.0, 180.0] {
        b = op(
            &b,
            &cylinder([-480.0, y, 1920.0], 60.0, 480.0),
            BooleanOp::Subtract,
        );
    }
    let side = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Cylinder(c) => (c.radius().mm() - 600.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let three = 3f64.to_radians();
    let neutral = Plane::new(Frame::WORLD);
    let d = with_cx(|cx| {
        scx_offset::draft_faces(
            &b,
            &[side],
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(three),
            cx,
        )
    })
    .unwrap();
    let r = |z: f64| 600.0 - z * tan(three);
    let frustum = PI * 2400.0 * (600.0 * 600.0 + 600.0 * r(2400.0) + r(2400.0) * r(2400.0)) / 3.0;
    let hole = |y: f64| {
        let c = (480.0f64 * 480.0 + y * y).sqrt();
        gauss(1920.0, 2400.0, |z| discs_overlap(r(z), 60.0, c))
    };
    let want = frustum - hole(-180.0) - hole(0.0) - hole(180.0);
    assert_eq!(class(&d.body), Class::Solid);
    near("drafted", vol(&d.body), want, 1e-9).unwrap();
}

/// Fork 1b016ca: a 20 x 20 x 5 block with a rib x `inset`..`inset + 3`, y 2..18, z 5..8, shelled
/// 0.5 in open at the rib's outer side: 587.5 with the rib 0.6 in (loops apart). With it 0.15 in the block's
/// wall stands up to its top under the opening, 0.35 x 15 x 0.5 more (row `PF13047`).
#[test]
fn a_ribbed_block_shelled_open_at_the_ribs_side_keeps_the_floor_under_the_opening() {
    let mut fails = Vec::new();
    for (inset, want) in [(0.15, 590.125), (0.6, 587.5)] {
        let b = op(
            &block([0.0; 3], [20.0, 20.0, 5.0]),
            &block([inset, 2.0, 5.0], [3.0, 16.0, 3.0]),
            BooleanOp::Union,
        );
        let open = plane_face(&b, [inset, 10.0, 6.0], [1.0, 0.0, 0.0]);
        let case = format!("inset {inset}");
        match with_cx(|cx| shell(&b, &[open], mm(-0.5), Join::Extend, cx)) {
            Err(e) => fails.push(format!("{case}: {e:?}")),
            Ok(s) => {
                if class(&s.body) != Class::Solid {
                    fails.push(format!("{case}: not solid"));
                }
                if let Err(e) = near(&case, vol(&s.body), want, 1e-9) {
                    fails.push(e);
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// solidcore#3329: the base 16 x 6.4 x 4 (z -4..0) with a 45 degree drafted square boss,
/// foot 6 x 6, top 2 x 2 at z 2, shelled 0.5 in open at the boss's top: the region the base
/// top's loops wind the other way lies under no opening and is dropped, the walls across it
/// meeting above it.
#[test]
fn a_drafted_boss_shelled_open_at_its_top_drops_the_region_under_no_opening() {
    let base = block([-8.0, -3.2, -4.0], [16.0, 6.4, 4.0]);
    let corners: Vec<Point3> = [
        [-3.0, -3.0, 0.0],
        [3.0, -3.0, 0.0],
        [3.0, 3.0, 0.0],
        [-3.0, 3.0, 0.0],
        [-1.0, -1.0, 2.0],
        [1.0, -1.0, 2.0],
        [1.0, 1.0, 2.0],
        [-1.0, 1.0, 2.0],
    ]
    .iter()
    .map(|p| Point3::new(p[0], p[1], p[2]))
    .collect();
    let rings = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let boss = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = op(&base, &boss, BooleanOp::Union);
    let open = flat_at(&b, 2.0, 1e-9);
    let s = with_cx(|cx| shell(&b, &[open], mm(-0.5), Join::Extend, cx)).unwrap();
    let a = 3.0 - 0.5 * 2f64.sqrt();
    let body = 16.0 * 6.4 * 4.0 + 104.0 / 3.0;
    let cavity = 243.0
        + 5.4 * ((a + 0.5) * (a + 0.5) - 2.7 * 2.7)
        + 4.0 / 3.0 * (powi(2.7, 3) - powi(a - 2.0, 3));
    assert_eq!(class(&s.body), Class::Solid);
    near("shelled", vol(&s.body), body - cavity, 1e-9).unwrap();
}

/// solidcore#1442: a 60 x 40 x 10 block less an r 3 through hole at (22.5, 7) and a 10 x 10
/// notch through the front, shelled in open at the bottom. At 2 the hole wall's offset is
/// tangent to the front wall's: refused. At 1.5 and 2.5 (apart, crossing) it builds.
#[test]
fn a_shell_whose_walls_would_touch_is_refused_and_builds_either_side() {
    let b = op(
        &op(
            &block([0.0; 3], [60.0, 40.0, 10.0]),
            &cylinder([22.5, 7.0, -5.0], 3.0, 20.0),
            BooleanOp::Subtract,
        ),
        &block([25.0, -5.0, -5.0], [10.0, 10.0, 20.0]),
        BooleanOp::Subtract,
    );
    let bottom = flat_at(&b, 0.0, 1e-9);
    for t in [1.5, 2.0, 2.5] {
        let r = with_cx(|cx| shell(&b, &[bottom], mm(-t), Join::Extend, cx));
        match r {
            // The pin's `WallsTouch`: the floor's loops touch without crossing.
            Err(e) if t == 2.0 => {
                assert!(
                    matches!(
                        e,
                        OffsetError::WallsTouch {
                            contact: WallContact::Touch,
                            ..
                        }
                    ),
                    "{t}: {e:?}"
                );
                assert_eq!(e.name(), "offset_walls_touch");
                assert!(e.to_string().contains("touch without crossing"), "{e}");
            }
            Err(e) => panic!("{t}: {e:?}"),
            Ok(s) if t == 2.0 => panic!("{t}: built {}", vol(&s.body)),
            Ok(s) => assert_eq!(class(&s.body), Class::Solid, "{t}"),
        }
    }
}

/// solidcore#1442 on #854's plate (40 x 40 x 10, an r 2 through hole) shelled 1.5 in, open at
/// the top: with the hole at x = 4.5 its offset (r 3.5) crosses the side's (x = 1.5) and the
/// floor is resolved; at x = 5 they are tangent at (1.5, 20) and the walls touch.
#[test]
fn a_plates_hole_tangent_to_its_side_once_shelled_is_refused_as_walls_that_touch() {
    let plate = |x: f64| {
        op(
            &block([0.0; 3], [40.0, 40.0, 10.0]),
            &cylinder([x, 20.0, -1.0], 2.0, 12.0),
            BooleanOp::Subtract,
        )
    };
    let b = plate(4.5);
    let top = flat_at(&b, 10.0, 1e-9);
    let s = with_cx(|cx| shell(&b, &[top], mm(-1.5), Join::Extend, cx)).unwrap();
    assert_eq!(class(&s.body), Class::Solid);
    // The part less its cavity: the plate's inside 37 x 37 from z = 1.5 to 10, less the
    // hole's offset disc (r 3.5) where it lies inside x = 1.5 (3 from its centre).
    let (r, d) = (3.5_f64, 3.0_f64);
    let segment = r * r * acos(d / r) - d * (r * r - d * d).sqrt();
    let cavity = (37.0 * 37.0 - (PI * r * r - segment)) * 8.5;
    let want = 40.0 * 40.0 * 10.0 - PI * 2.0 * 2.0 * 10.0 - cavity;
    near("plate 4.5", vol(&s.body), want, 1e-9).unwrap();
    let b = plate(5.0);
    let top = flat_at(&b, 10.0, 1e-9);
    let e = with_cx(|cx| shell(&b, &[top], mm(-1.5), Join::Extend, cx)).unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::WallsTouch {
                contact: WallContact::Touch,
                ..
            }
        ),
        "{e:?}"
    );
}

/// An open face with a hole (#854's plate, its top holed by the r 2 hole at x = 4.5) shelled
/// either way: its rim is never written straight into the body, whose writer takes only
/// one-loop rims, so the holed rim is the Boolean's (the pin's `shell_brep_full` sets no rule
/// on the open face's loops; PF1278). Inward, the floor is the 1442 case above; outward, the
/// grown plate is the box 43 x 43 from z = -1.5 to 10 less the hole moved in to r 0.5, and the
/// shell is that less the plate.
#[test]
fn a_plate_open_at_its_holed_top_shells_either_way() {
    let b = op(
        &block([0.0; 3], [40.0, 40.0, 10.0]),
        &cylinder([4.5, 20.0, -1.0], 2.0, 12.0),
        BooleanOp::Subtract,
    );
    let top = flat_at(&b, 10.0, 1e-9);
    let s = with_cx(|cx| shell(&b, &[top], mm(1.5), Join::Extend, cx)).unwrap();
    assert_eq!(class(&s.body), Class::Solid);
    let plate = 40.0 * 40.0 * 10.0 - PI * 2.0 * 2.0 * 10.0;
    let grown = 43.0 * 43.0 * 11.5 - PI * 0.5 * 0.5 * 11.5;
    near("plate out", vol(&s.body), grown - plate, 1e-9).unwrap();
}

/// solidcore#1442's local form: the same plate with its hole at x = 5 and its side x = 0
/// moved in to x = 3. The hole's wall (x 3..7) is then tangent to the moved side at (3, 20),
/// so the top and bottom faces have loops that touch without crossing.
#[test]
fn a_side_moved_onto_a_holes_wall_is_refused_as_walls_that_touch() {
    let b = op(
        &block([0.0; 3], [40.0, 40.0, 10.0]),
        &cylinder([5.0, 20.0, -1.0], 2.0, 12.0),
        BooleanOp::Subtract,
    );
    let side = plane_face(&b, [0.0, 20.0, 5.0], [-1.0, 0.0, 0.0]);
    let e = with_cx(|cx| offset_faces(&b, &[(side, mm(-3.0))], Join::Extend, cx)).unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::WallsTouch {
                contact: WallContact::Touch,
                ..
            }
        ),
        "{e:?}"
    );
    // Short of the hole, the side builds.
    let near_ = with_cx(|cx| offset_faces(&b, &[(side, mm(-2.5))], Join::Extend, cx)).unwrap();
    assert_eq!(class(&near_.body), Class::Solid);
}

/// solidcraft#16983: a 40 x 20 x 10 box with a 3 x 10 rib along its back face (y 0..3,
/// z 10..20), the rib's two top edges rounded r 0.75, shelled in open at the bottom. Walls of
/// 1.6 and 2, thicker than half the rib, leave it solid: the rib's sides' offsets cross, so
/// the offset of its top turns inside out (the pin's `classify_one_loop`), and its rounds'
/// offsets collapse. The cavity is `(40 - 2t) x (20 - 2t) x (10 - t)`; the body is the box and
/// the rib less the rounds' `(1 - pi/4) r^2` over the length.
#[test]
fn a_rib_thinner_than_two_walls_stays_solid() {
    let b = op(
        &block([0.0; 3], [40.0, 20.0, 10.0]),
        &block([0.0, 0.0, 10.0], [40.0, 3.0, 10.0]),
        BooleanOp::Union,
    );
    let edges: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve {
                curve, interval, ..
            } => {
                let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
                (p.z - 20.0).abs() < 1e-9 && (q.z - 20.0).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 2, "the rib's top edges");
    let ask = scx_blend::BlendAsk {
        edges,
        size: scx_blend::Size::Radius(mm(0.75)),
        section: scx_surface::blend::Section::Circle,
    };
    let b =
        with_cx(|cx| scx_blend::blend_with(&b, &[ask], &scx_blend::BlendOptions::default(), cx))
            .unwrap()
            .done
            .body;
    let bottom = flat_at(&b, 0.0, 1e-9);
    let body = 40.0 * 20.0 * 10.0 + 40.0 * 3.0 * 10.0 - 2.0 * (1.0 - PI / 4.0) * 0.75 * 0.75 * 40.0;
    for t in [1.6, 2.0] {
        let want = body - (40.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - t);
        let s = with_cx(|cx| shell(&b, &[bottom], mm(-t), Join::Extend, cx)).unwrap();
        assert_eq!(class(&s.body), Class::Solid, "wall {t}");
        near(&format!("wall {t}"), vol(&s.body), want, 1e-9).unwrap();
    }
}

/// A block 40 x 30 x 10 less a stadium pocket 5 deep from its top: its flat sides at
/// `x = 36 - wall` and `x = 40 - wall`, its round ends of radius 2 about `(38 - wall, 12)` and
/// `(38 - wall, 18)`. Returns the body and its top.
fn stadium_pocketed(wall: f64) -> (Brep, FaceId) {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    let c = 38.0 - wall;
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(c + 2.0, 12.0), p(c + 2.0, 18.0)),
        Segment::arc(
            p(c, 18.0),
            p(c + 2.0, 18.0),
            p(c - 2.0, 18.0),
            Sense::Forward,
        ),
        Segment::line(p(c - 2.0, 18.0), p(c - 2.0, 12.0)),
        Segment::arc(
            p(c, 12.0),
            p(c - 2.0, 12.0),
            p(c + 2.0, 12.0),
            Sense::Forward,
        ),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let tool = scx_make::extrude(
        &region,
        &up([0.0, 0.0, 5.0]),
        scx_make::Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = op(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &tool,
        BooleanOp::Subtract,
    );
    let top = flat_at(&b, 10.0, 1e-9);
    (b, top)
}

/// The stadium-pocketed block's faces but its top moved in by 1.5, as an offset ask.
fn stadium_asks(b: &Brep, top: FaceId) -> Vec<(FaceId, Length)> {
    b.faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != top)
        .map(|f| (f, mm(-1.5)))
        .collect()
}

/// The stadium pocket moved in 1.5 as the pin moves it. With a wall of 4 the grown pocket
/// (r 3.5, flat sides 6 long) stays inside the side moved to 38.5: the moved block less the
/// grown stadium over the depth 6.5, the pin's 7968.350684957913. With a wall of 3 the grown
/// flat side lies on the moved side: the walls touch, as the pin refuses (`WallsTouch`).
#[test]
fn a_stadium_pocket_grown_short_of_or_onto_the_moved_side() {
    let (b, top) = stadium_pocketed(4.0);
    let done = with_cx(|cx| offset_faces(&b, &stadium_asks(&b, top), Join::Extend, cx)).unwrap();
    let want = 37.0 * 27.0 * 8.5 - (2.0 * 3.5 * 6.0 + PI * 3.5 * 3.5) * 6.5;
    assert_eq!(class(&done.body), Class::Solid);
    near("stadium wall 4", vol(&done.body), want, 1e-9).unwrap();
    let (b, top) = stadium_pocketed(3.0);
    let e = with_cx(|cx| offset_faces(&b, &stadium_asks(&b, top), Join::Extend, cx)).unwrap_err();
    assert!(matches!(e, OffsetError::WallsTouch { .. }), "{e:?}");
}

/// PF1083 (beyond the pin, post-parity): with a wall of 2 the grown pocket (its flat side at
/// 39.5, its ends of radius 3.5) passes the side moved to 38.5 and opens through it: the side
/// gets a notch between the ends' meets with it, the floor is cut along the side, and the
/// pocket's flat side goes. The pin refuses it (`LoopsCross { Unmerged }`: its cut takes one
/// wall a run, and here the meet runs through the floor). The volume is the moved block's less
/// the grown stadium clipped at 38.5, over the depth 6.5.
#[test]
#[ignore = "PF1083: beyond the pin (the pin refuses LoopsCross Unmerged); a lens run over three walls, its meet through the floor"]
fn a_stadium_pocket_grown_past_the_moved_side_opens_through_it() {
    let (b, top) = stadium_pocketed(2.0);
    let (r, len, d): (f64, f64, f64) = (3.5, 6.0, 2.5);
    let segment = r * r * acos(d / r) - d * (r * r - d * d).sqrt();
    let clipped = 2.0 * r * len + PI * r * r - ((r - d) * len + segment);
    let want = 37.0 * 27.0 * 8.5 - clipped * 6.5;
    let done = with_cx(|cx| offset_faces(&b, &stadium_asks(&b, top), Join::Extend, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    near("stadium wall 2", vol(&done.body), want, 1e-9).unwrap();
}

/// The area of the polygon `pts` on the side `x >= d`, by the shoelace formula over the
/// polygon clipped there.
fn area_past(pts: &[(f64, f64)], d: f64) -> f64 {
    let mut kept = Vec::new();
    for (i, &a) in pts.iter().enumerate() {
        let b = pts[(i + 1) % pts.len()];
        if a.0 >= d {
            kept.push(a);
        }
        if (a.0 - d) * (b.0 - d) < 0.0 {
            let t = (d - a.0) / (b.0 - a.0);
            kept.push((d, a.1 + t * (b.1 - a.1)));
        }
    }
    let n = kept.len();
    (0..n)
        .map(|i| {
            let (a, b) = (kept[i], kept[(i + 1) % n]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        .abs()
        / 2.0
}

/// A 20 x 20 x 10 block with a hole through it, or a pocket 5 deep, of the polygon `pts`
/// (z up), and with `far` a hole r 1 through it about (15, 15) as well.
fn holed(pts: &[(f64, f64)], depth: f64, far: bool) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(10.0 - depth), mm(11.0));
    let tool = scx_make::prism(&[region], &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = op(
        &block([0.0; 3], [20.0, 20.0, 10.0]),
        &tool,
        BooleanOp::Subtract,
    );
    if far {
        op(
            &b,
            &cylinder([15.0, 15.0, -1.0], 1.0, 12.0),
            BooleanOp::Subtract,
        )
    } else {
        b
    }
}

/// The block's side x = 0 moved in by 2.9, 3 and 3.1 past a triangular hole or pocket,
/// (3, 10), (6, 7), (1, 14), whose corner (3, 10) the side reaches at 3: on the top (and
/// the floor) the side's loop crosses the triangle's through two of its walls, at 3 through
/// its corner, and the triangle opens through the side. The pin refuses each (`LoopsCross`:
/// `Unmerged`, at 3 `AtLoopVertex`). scx builds them on an all-plane body by the
/// winding-number offset, the block less the triangle's part past the side,
/// `(20 - d) 200 - depth area_past(d)` (3382 and 3391 at 3). With a curved face as well (a
/// round hole far off) it takes the space the side sweeps out of the block (PF7149), less the
/// hole's 10 pi. A diamond, (3, 10), (6, 7), (9, 10), (6, 13), whose corner
/// the side reaches at 3 and leaves on one side, touches it there: refused so with the curved
/// face (`WallsTouch`, as the pin refuses it with or without), and built by the winding-number
/// offset on the all-plane body, the block less the diamond's 18 over its depth.
#[test]
fn a_side_moved_past_a_triangular_holes_corner_crosses_it_there() {
    let tri = [(3.0, 10.0), (6.0, 7.0), (1.0, 14.0)];
    let diamond = [(3.0, 10.0), (6.0, 7.0), (9.0, 10.0), (6.0, 13.0)];
    let mut fails = Vec::new();
    for depth in [10.0, 5.0] {
        for far in [false, true] {
            let b = holed(&tri, depth, far);
            let side = plane_face(&b, [0.0, 10.0, 5.0], [1.0, 0.0, 0.0]);
            for d in [2.9, 3.0, 3.1] {
                let case = format!("triangle depth {depth} far {far} d {d}");
                let got = with_cx(|cx| offset_faces(&b, &[(side, mm(-d))], Join::Extend, cx));
                match (far, got) {
                    (far, Ok(o)) => {
                        let hole = if far { 10.0 * PI } else { 0.0 };
                        let want = (20.0 - d) * 200.0 - depth * area_past(&tri, d) - hole;
                        if class(&o.body) != Class::Solid {
                            fails.push(format!("{case}: not solid"));
                        }
                        if let Err(e) = near(&case, vol(&o.body), want, 1e-9) {
                            fails.push(e);
                        }
                    }
                    (_, got) => fails.push(format!("{case}: {got:?}")),
                }
            }
            let b = holed(&diamond, depth, far);
            let side = plane_face(&b, [0.0, 10.0, 5.0], [1.0, 0.0, 0.0]);
            let got = with_cx(|cx| offset_faces(&b, &[(side, mm(-3.0))], Join::Extend, cx));
            let case = format!("diamond depth {depth} far {far}");
            match (far, got) {
                (false, Ok(o)) => {
                    // the diamond's area is 18
                    if let Err(e) = near(&case, vol(&o.body), 3400.0 - 18.0 * depth, 1e-9) {
                        fails.push(e);
                    }
                }
                (
                    true,
                    Err(OffsetError::WallsTouch {
                        contact: WallContact::Touch,
                        ..
                    }),
                ) => {}
                (_, got) => fails.push(format!("{case}: {got:?}")),
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// A face coming apart: a slot (4 x 18 x 5) in a 20 x 20 x 10 block with its ends moved 2 out
/// runs through the block's side, splitting the top in two. The pin refuses it (`NoRoom`, its
/// local op); on an all-plane body the winding offset builds the slot run through one side
/// (4000 - 4 x 19 x 5) or both (4000 - 4 x 20 x 5), beyond the pin. With a round hole
/// elsewhere, off that route, the slot takes the space its end sweeps (PF7149), less the
/// hole's 10 pi.
#[test]
fn a_slot_moved_through_the_blocks_side_splits_the_top() {
    let mut fails = Vec::new();
    for far in [false, true] {
        let b = op(
            &block([0.0; 3], [20.0, 20.0, 10.0]),
            &block([8.0, 1.0, 5.0], [4.0, 18.0, 6.0]),
            BooleanOp::Subtract,
        );
        let b = if far {
            op(
                &b,
                &cylinder([3.0, 3.0, -1.0], 1.0, 12.0),
                BooleanOp::Subtract,
            )
        } else {
            b
        };
        let e1 = plane_face(&b, [10.0, 1.0, 7.0], [0.0, 1.0, 0.0]);
        let e2 = plane_face(&b, [10.0, 19.0, 7.0], [0.0, 1.0, 0.0]);
        for (name, asks, want) in [
            ("one", vec![(e2, mm(-2.0))], 4000.0 - 380.0),
            ("both", vec![(e1, mm(-2.0)), (e2, mm(-2.0))], 4000.0 - 400.0),
        ] {
            let case = format!("{name} far {far}");
            match (far, with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))) {
                (far, Ok(o)) => {
                    let want = want - if far { 10.0 * PI } else { 0.0 };
                    if class(&o.body) != Class::Solid {
                        fails.push(format!("{case}: not solid"));
                    }
                    if let Err(e) = near(&case, vol(&o.body), want, 1e-9) {
                        fails.push(e);
                    }
                }
                (_, got) => fails.push(format!("{case}: {got:?}")),
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// Two halves of a 20 x 10 x 10 block joined by a bridge 1 wide (notches from either side at
/// x 9.5..10.5), shelled `t` inward. Below `t` = 1/2 the cavity runs through the bridge; from
/// it the bridge closes and the cavity comes apart in two, so the shell is the body less two
/// boxes (9.5 - 2t) x (10 - 2t)^2. The pin builds 0.4 alike and refuses 1/2 and past
/// (`Status(1001)`, then `NotManifoldSolid`); with a round through hole (r 1 at (3, 5)) scx
/// builds through 1/2 and refuses the split past it as walls that touch.
#[test]
fn a_block_shelled_past_its_bridge_comes_apart_in_two_cavities() {
    let mut fails = Vec::new();
    for far in [false, true] {
        let mut b = block([0.0; 3], [20.0, 10.0, 10.0]);
        b = op(
            &b,
            &block([9.5, -1.0, -1.0], [1.0, 5.5, 12.0]),
            BooleanOp::Subtract,
        );
        b = op(
            &b,
            &block([9.5, 5.5, -1.0], [1.0, 5.5, 12.0]),
            BooleanOp::Subtract,
        );
        if far {
            b = op(
                &b,
                &cylinder([3.0, 5.0, -1.0], 1.0, 12.0),
                BooleanOp::Subtract,
            );
        }
        for t in [0.4, 0.5, 1.0, 2.0] {
            let case = format!("far {far} t {t}");
            let h = 10.0 - 2.0 * t;
            let bridge = (1.0 + 2.0 * t) * f64::max(1.0 - 2.0 * t, 0.0) * h;
            let hole = if far {
                PI * (10.0 - (1.0 + t) * (1.0 + t) * h)
            } else {
                0.0
            };
            let want = 1910.0 - 2.0 * (9.5 - 2.0 * t) * h * h - bridge - hole;
            match (
                far && t > 0.5,
                with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx)),
            ) {
                (false, Ok(o)) => {
                    if class(&o.body) != Class::Solid {
                        fails.push(format!("{case}: not solid"));
                    }
                    if let Err(e) = near(&case, vol(&o.body), want, 1e-9) {
                        fails.push(e);
                    }
                }
                (
                    true,
                    Err(OffsetError::WallsTouch {
                        contact: WallContact::Touch,
                        ..
                    }),
                ) => {}
                (_, got) => fails.push(format!("{case}: {got:?}")),
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The square frustum `|x|, |y| <= 25`, `0 <= z <= 50`, with `x` and `y` also at most
/// `25 - 0.3 z` (the block less two big blocks turned onto those planes), less a blind hole of
/// radius 1.2 about `(7.5, 7.5)` from `z = 40` up.
fn holed_square_frustum() -> Brep {
    let a = scx_num::fmath::atan(0.3);
    let (c, s) = (cos(a), sin(a));
    let big = |o: Point3, z: Vec3, x: Vec3| {
        scx_make::block(
            &Frame::new(o, z, x).unwrap(),
            [200.0, 200.0, 300.0].map(mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let xcut = big(
        Point3::new(25.0 + 100.0 * s, -100.0, -100.0 * c),
        Vec3::new(-s, 0.0, c),
        Vec3::new(c, 0.0, s),
    );
    let ycut = big(
        Point3::new(-100.0, 25.0 + 100.0 * s, -100.0 * c),
        Vec3::new(0.0, -s, c),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let f = op(
        &op(
            &block([-25.0, -25.0, 0.0], [50.0; 3]),
            &xcut,
            BooleanOp::Subtract,
        ),
        &ycut,
        BooleanOp::Subtract,
    );
    op(
        &f,
        &cylinder([7.5, 7.5, 40.0], 1.2, 11.0),
        BooleanOp::Subtract,
    )
}

/// [`holed_square_frustum`]'s top moved: down 4 or up 4 the hole stays inside the top
/// (`(50³ - (50 - 0.3 h)³) / 0.9` less the hole, to `z = 46` or `54`); up 6 its rim crosses
/// both moved sides at the corner. The pin at 303f928276 builds all three: up 6 by its #24675
/// retry (the hole filled, the top moved, the hole drilled again from its floor; scx
/// `holes`, RD70), the part as modelled: the frustum to `z = 56` less the hole's column from
/// `z = 40` up, clipped by the sides. Its volume 98157.019623245 is the pin's
/// (98157.01962324561) and the quadrature of that column's section (the disc less what lies
/// past `x, y <= 25 - 0.3 z`, by angle, Gauss-Legendre, 98157.0196232447); up to 12-06 the pin
/// refused it (`LoopsCross { crossing: Unmerged }`), and so did scx.
#[test]
fn a_hole_carried_out_across_a_frustums_corner_is_drilled_again() {
    let b = holed_square_frustum();
    let top = flat_at(&b, 50.0, 1e-6);
    let frustum = |h: f64| (powi(50.0, 3) - powi(50.0 - 0.3 * h, 3)) / 0.9;
    let hole = PI * 1.2 * 1.2;
    for (d, pin) in [(-4.0, 86_152.936_639_473), (4.0, 95_920.585_492_104)] {
        let done = with_cx(|cx| offset_faces(&b, &[(top, mm(d))], Join::Extend, cx)).unwrap();
        let want = frustum(50.0 + d) - hole * (10.0 + d);
        let got = vol(&done.body);
        assert!((got - want).abs() <= 1e-9 * want, "{d}: {got} vs {want}");
        assert!((got - pin).abs() <= 1e-9 * pin, "{d}: the pin's");
        assert_eq!(class(&done.body), Class::Solid);
    }
    let done = with_cx(|cx| offset_faces(&b, &[(top, mm(6.0))], Join::Extend, cx)).unwrap();
    let (got, want) = (vol(&done.body), 98_157.019_623_244_7);
    assert!((got - want).abs() <= 1e-9 * want, "6: {got} vs {want}");
    assert_eq!(class(&done.body), Class::Solid);
}

/// Row PF4473 (the pin's one-loop arm of `resolve_crossing_loops_of_face`, solidcraft#16983):
/// a wall 1.5 x 20 x 5.4 carrying a tab 1.6 x 6 x 3.6 on its top (x 0.15..1.75, y 7..13), set
/// in 0.15 from the wall's outer side and overhanging its inner side, shelled in open at the
/// tab's outer face. The wall's top is one loop round the tab's foot; inset, its outer side
/// moves past the open face, so the top's loop crosses itself twice: the two ends of the top
/// stay, and the strip between the open face and the moved outer side, turned inside out, is
/// the cavity's floor (fork 1b016ca's `floor_is_cavity`, under the opening), at the top's own level
/// (row `PF13047`): `(t - 0.15) t` of the section under the tab stays solid. The cavity, slab
/// by slab in y: off the tab `(1.5 - 2t) x (5.4 - 2t)` over `(20 - 2t) - (6 - 2t) = 14`; under
/// the tab, over `6 - 2t`, that and the section from the floor at `5.4 - t` up through the
/// open face at x 0.15 to the tab's moved top, `(1.75 - t - 0.15) x 3.6`, less the corner
/// under the overhang, whose underside moves up to `5.4 + t`: `0.25 x 2t`.
#[test]
fn a_tab_set_in_from_its_walls_side_opens_with_the_floor_turned_over() {
    let b = op(
        &block([0.0; 3], [1.5, 20.0, 5.4]),
        &block([0.15, 7.0, 5.4], [1.6, 6.0, 3.6]),
        BooleanOp::Union,
    );
    let open = plane_face(&b, [0.15, 10.0, 7.0], [1.0, 0.0, 0.0]);
    let body = 1.5 * 20.0 * 5.4 + 1.6 * 6.0 * 3.6;
    for t in [0.25, 0.5] {
        let low = (1.5 - 2.0 * t) * (5.4 - 2.0 * t);
        let section = low + (1.75 - t - 0.15) * 3.6 - 0.25 * (2.0 * t);
        // the wall behind the outer side stands up to its top
        let past = (t - 0.15) * t;
        let cavity = low * 14.0 + (section - past) * (6.0 - 2.0 * t);
        let s = with_cx(|cx| shell(&b, &[open], mm(-t), Join::Extend, cx)).unwrap();
        assert_eq!(class(&s.body), Class::Solid, "wall {t}");
        near(&format!("wall {t}"), vol(&s.body), body - cavity, 1e-9).unwrap();
    }
}

/// Row PF4473 slice 2 (the pin's inverted edge, solidcraft#16983: `trim_points_inverted`,
/// `replace_edge_curves_oriented` with `inverted`, and the inverted faces of
/// `resolve_crossing_loops_of_face`): a block 2.75 x 28 x 5 (x 0.25..3, y -4..24) with a lip
/// 0.25 x 20 x 2.4 on its -x side (x 0..0.25, y 0..20) between two fins 3 x 4 x 8 (y -4..0 and
/// 20..24), shelled in open at the riser above the lip (x 0.25, z 2.4..5). Inset, the lip's
/// outer side moves past the riser, so the edges of the lip's top with the fins' sides run
/// the other way: the lip's top is turned over whole (its one loop winds round the other
/// way, crossing nowhere) and each fin's side crosses itself once; the region turned over
/// is the cavity's floor under the opening. The cavity: the block inset,
/// `(3 - 2t)(28 - 2t)(5 - 2t)`, the fins' rises `2 (3 - 2t)(4 - 2t) 3`, and the slab behind
/// the riser from the lip's own level at 2.4, up to which the wall behind the lip's side stands (row
/// `PF13047`), to the block's moved top at `5 - t`, between the fins'
/// sides, up to which the walls behind their fronts stand, `(t - 0.25) 20 (2.6 - t)`. The body is `385 + 12 + 192 - 110 = 479`.
#[test]
fn a_lip_thinner_than_the_wall_turns_its_edges_and_its_top_over() {
    let (b, open) = lipped();
    for t in [0.5, 0.4, 0.3] {
        let cavity = (3.0 - 2.0 * t) * (28.0 - 2.0 * t) * (5.0 - 2.0 * t)
            + 2.0 * (3.0 - 2.0 * t) * (4.0 - 2.0 * t) * 3.0
            + (t - 0.25) * 20.0 * (2.6 - t);
        let want = 479.0 - cavity;
        let s = with_cx(|cx| shell(&b, &[open], mm(-t), Join::Extend, cx)).unwrap();
        let r = with_cx(|cx| scx_check::check(&s.body, cx, Scope::Full).unwrap());
        assert!(r.is_clean(), "lip {t}: {r:?}");
        assert_eq!(r.class, Class::Solid, "lip {t}");
        assert_eq!(
            (
                s.body.faces().count(),
                s.body.edges().count(),
                s.body.vertices().count()
            ),
            (22, 60, 40),
            "lip {t}"
        );
        near(&format!("lip {t}"), vol(&s.body), want, 1e-9).unwrap();
    }
}

/// The block of [`a_lip_thinner_than_the_wall_turns_its_edges_and_its_top_over`], and its face that
/// is open.
fn lipped() -> (Brep, FaceId) {
    let main = block([0.25, -4.0, 0.0], [2.75, 28.0, 5.0]);
    let lip = block([0.0, 0.0, 0.0], [0.25, 20.0, 2.4]);
    let fin1 = block([0.0, -4.0, 0.0], [3.0, 4.0, 8.0]);
    let fin2 = block([0.0, 20.0, 0.0], [3.0, 4.0, 8.0]);
    let b = op(
        &op(&op(&main, &lip, BooleanOp::Union), &fin1, BooleanOp::Union),
        &fin2,
        BooleanOp::Union,
    );
    let open = plane_face(&b, [0.25, 10.0, 4.0], [-1.0, 0.0, 0.0]);
    (b, open)
}

/// The lip's top turned over, asked of the offset as the shell makes it, before its loops are
/// checked. Whether the region the loop winds round is the cavity's floor is asked of the body, and a
/// budget too small for that was read as "no cavity": the answer was that no face has to be rebuilt.
/// Every budget now gives what an ample one does, or says that it ran out.
#[test]
fn a_budget_too_small_to_find_the_cavitys_floor_says_so() {
    let (b, open) = lipped();
    let t = 0.4;
    let (mut with, mut alongs) = (Vec::new(), BTreeMap::new());
    for f in b.faces().filter(|f| f.id() != open) {
        let Surface::Plane(s) = f.surface() else {
            panic!("{:?}", f.surface());
        };
        let fr = s.frame();
        let (z, (_, out)) = (
            fr.z().as_vec(),
            scx_local::outward_normal(&b, f.id()).unwrap(),
        );
        let moved = Frame::new(fr.origin() - out * t, z, fr.x().as_vec()).unwrap();
        with.push((f.id(), Surface::Plane(Plane::new(moved))));
        alongs.insert(f.id(), -t * out.dot(z));
    }
    let open = BTreeSet::from([open]);
    let offset = with_cx(|cx| {
        scx_local::replace_faces_opened(
            &b,
            &with,
            (BTreeMap::new(), BTreeMap::new()),
            (BTreeMap::new(), Vec::new(), BTreeMap::new(), alongs),
            BTreeMap::new(),
            scx_local::Offsetting::Body {
                open: &open,
                inset: true,
            },
            cx,
        )
    })
    .unwrap()
    .body;
    let top = plane_face(&b, [0.1, 10.0, 2.4], [0.0, 0.0, 1.0]);
    for asked in [
        BTreeSet::from([top]),
        with.iter().map(|&(f, _)| f).collect::<BTreeSet<_>>(),
    ] {
        let resolved = |cx: &mut Cx<'_>| {
            let cavity = scx_local::Cavity {
                original: &b,
                open: &open,
                wall: t,
            };
            scx_local::resolve_plane_loops_crossing_themselves(&offset, &asked, cavity, cx)
                .map(|made| made.map(|d| (scx_record::write_text(&d.body).unwrap(), d.report.work)))
        };
        let full = with_cx(resolved).unwrap();
        // what it tells is the first limit that is enough
        let work = full.as_ref().unwrap().1;
        let on = |limit| resolved(&mut PlainCx::with_budget(limit).cx(&Document::default()));
        assert!(on(work).unwrap() == full, "{} faces asked", asked.len());
        assert_eq!(on(work - 1).unwrap_err().kind(), ErrorKind::Exhausted);
        let mut limit = 0_u64;
        loop {
            match resolved(&mut PlainCx::with_budget(limit).cx(&Document::default())) {
                Ok(made) => {
                    assert!(made == full, "{} faces, budget {limit}", asked.len());
                    break;
                }
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}"),
            }
            limit += limit / 16 + 1;
        }
    }
}
