// Written for solidcorex. Apache-2.0.
//! The pin's #18252 drafts (stress corpus S0034): a frustum, a cylinder and a block, each with
//! a notch r 1.2 about (0, 10) from z = 40 up through its rim, their sides drafted 3 degrees
//! about z = 0 leaning in or out.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

fn less(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn notch(y: f64) -> Brep {
    scx_make::cylinder(
        &up([0.0, y, 40.0]),
        mm(1.2),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn part(kind: &str) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    match kind {
        "cylinder" => {
            scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(50.0), &mut plain.cx(&doc))
                .unwrap()
                .body
        }
        "block" => {
            scx_make::block(
                &up([-10.0, -10.0, 0.0]),
                [20.0, 20.0, 50.0].map(mm),
                &mut plain.cx(&doc),
            )
            .unwrap()
            .body
        }
        _ => {
            scx_make::cone(
                &Frame::WORLD,
                [mm(25.0), mm(10.0)],
                mm(50.0),
                &mut plain.cx(&doc),
            )
            .unwrap()
            .body
        }
    }
}

/// The faces drafted: every face but the two caps.
fn sides(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().z.abs() < 0.5,
            Surface::Cone(_) => true,
            Surface::Cylinder(c) => c.radius().mm() > 5.0,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The drafted part's closed-form volume, leaning in at `angle > 0`: the frustum r 25 to 10
/// over 50 with its slope `tan(atan(0.3) +- angle)`; the cylinder r 10 and the block 20 x 20,
/// each 50 high, by `s = tan(angle)`: `pi (100 h - 10 s h^2 + s^2 h^3 / 3)` and
/// `a^2 h - 2 a s h^2 + (4/3) s^2 h^3`.
fn drafted(kind: &str, angle: f64) -> f64 {
    let h = 50.0;
    match kind {
        "cylinder" => {
            let s = tan(angle);
            PI * (100.0 * h - 10.0 * s * h * h + s * s * h * h * h / 3.0)
        }
        "block" => {
            let (a, s) = (20.0, tan(angle));
            a * a * h - 2.0 * a * s * h * h + 4.0 / 3.0 * s * s * h * h * h
        }
        _ => {
            let k = tan(atan(0.3) + angle);
            let top = 25.0 - h * k;
            PI * h / 3.0 * (625.0 + 25.0 * top + top * top)
        }
    }
}

/// #18252: the frustum, the cylinder and the block drafted 3 degrees either way, plain and
/// with the notch about (0, 5), inside the top: each is the drafted part, less the notch's
/// whole disc over its 10 of height where it has one. The pin's 58045.321477400 (the frustum
/// leaning out, notched), 20138.347563289 (the cylinder) and 25653.301548989 (the block) are
/// these closed forms; with the notch about (0, 10) see the next test.
#[test]
fn parts_drafted_beside_a_notch_inside_their_tops_are_their_closed_forms() {
    let three = 3f64.to_radians();
    let neutral = Plane::new(Frame::WORLD);
    let mut fails = Vec::new();
    for kind in ["frustum", "cylinder", "block"] {
        for y in [None, Some(5.0)] {
            for angle in [three, -three] {
                let mut b = part(kind);
                if let Some(y) = y {
                    b = less(&b, &notch(y));
                }
                let want = drafted(kind, angle) - y.map_or(0.0, |_| PI * 1.44 * 10.0);
                let case = format!("{kind} notch {y:?} angle {angle:.4}");
                let faces = sides(&b);
                match with_cx(|cx| {
                    scx_offset::draft_faces(
                        &b,
                        &faces,
                        &neutral,
                        UnitVec3::Z,
                        scx_local::DraftAngle::FromFace(angle),
                        cx,
                    )
                }) {
                    Err(e) => fails.push(format!("{case}: {e:?}")),
                    Ok(d) => {
                        let (got, c) = (vol(&d.body), class(&d.body));
                        if c != Class::Solid || (got - want).abs() > 1e-9 * want {
                            fails.push(format!("{case}: {c:?} {got} vs {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #18252: with the notch about (0, 10), through the rim. Leaning in, the side passes inside
/// the notch's 8.8 from the axis: a round side builds (row `PF1446`, the pin's 44645.6729051
/// for the frustum: the notch lies inside the old wall, so the body less the radial sweep;
/// scx-local's `a_round_side_drafted_in_past_a_notch_in_its_rim_builds_to_its_closed_form`),
/// and the cylinder's and the block's notch lies wholly past the new side and comes off first
/// (row `PF1748`, the pin's #18252 `move_onto_past`; the pin refuses the block,
/// `SideMissesFace`): the drafted part's closed form. Leaning out (row `PF1764`, the pin's
/// `covered_recess`), the side passes outside the notch's 11.2 from the axis over its whole
/// height (the cylinder and the block 12.096 at z = 40, the frustum's top 12.812), so the notch
/// closes into a pocket: the drafted part less the notch's whole disc over its 10 of height,
/// the pin's 20138.347563289 (cylinder), 25653.301548989 (block) and 58045.321477400
/// (frustum), with the pin's counts: the band with its seam, the floor's disc and a circle in
/// the top, [5, 6, 4] faces, edges and vertices for the round parts, [8, 15, 10] for the block.
#[test]
fn parts_drafted_past_a_notch_in_their_rims_build_to_their_closed_forms() {
    let three = 3f64.to_radians();
    let neutral = Plane::new(Frame::WORLD);
    for kind in ["frustum", "cylinder", "block"] {
        let b = less(&part(kind), &notch(10.0));
        let faces = sides(&b);
        for angle in [three, -three] {
            let d = with_cx(|cx| {
                scx_offset::draft_faces(
                    &b,
                    &faces,
                    &neutral,
                    UnitVec3::Z,
                    scx_local::DraftAngle::FromFace(angle),
                    cx,
                )
            })
            .unwrap_or_else(|e| panic!("{kind} {angle}: {e:?}"));
            assert_eq!(class(&d.body), Class::Solid, "{kind} {angle}");
            let got = vol(&d.body);
            if angle > 0.0 {
                // the frustum's bite is scx-local's test
                if kind != "frustum" {
                    let want = drafted(kind, angle);
                    assert!((got - want).abs() < 1e-9 * want, "{kind}: {got} vs {want}");
                }
                continue;
            }
            let want = drafted(kind, angle) - PI * 1.44 * 10.0;
            assert!(
                (got - want).abs() < 1e-9 * want,
                "{kind} out: {got} vs {want}"
            );
            let counts = [
                d.body.faces().count(),
                d.body.edges().count(),
                d.body.vertices().count(),
            ];
            let pin = if kind == "block" {
                [8, 15, 10]
            } else {
                [5, 6, 4]
            };
            assert_eq!(counts, pin, "{kind} out");
            // the pocket's wall and floor stand for the notch's (new faces, each from one face
            // the draft took away); every other face is the part's own
            let made: Vec<_> = d
                .body
                .faces()
                .filter_map(|f| d.changes.faces.origins(f.id()))
                .map(|os| match os.as_slice() {
                    [Origin::Face(g)] if d.body.face(*g).is_none() && b.face(*g).is_some() => *g,
                    other => panic!("{kind} out: {other:?}"),
                })
                .collect();
            assert_eq!(made.len(), 2, "{kind} out: {made:?}");
            assert_ne!(made[0], made[1], "{kind} out");
        }
    }
}
