// Written for solidcorex. Apache-2.0.
//! Joints across openings of the part under them (#4887): a web, a rod or a rib standing on a
//! part with slots, holes, pockets and notches under its foot. The joint is found over what is
//! left, whatever the opening's place along it and however narrow it is, and its beads end
//! there. Every length and volume is by hand: a straight bead's is its section times its
//! length, a bead round a rod the section times the way of its centre.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    BeadError, BeadJoint, BeadRefusal, BeadRun, BeadsError, Crown, FoundJoint, JointError, Legs,
    Weld, beads, joints_between, joints_found_between,
};

const LEG: f64 = 6.0;
/// The flat bead's section.
const AREA: f64 = 0.5 * LEG * LEG;
const ZONE: f64 = 1e-5;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The prism of the polygon `r` in the plane z = `z`, `height` up.
fn prism(r: &[[f64; 2]], z: f64, height: f64) -> Brep {
    let d = Document::default();
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let outer = (0..r.len())
        .map(|i| Segment::Line {
            start: p(r[i]),
            end: p(r[(i + 1) % r.len()]),
        })
        .collect();
    solid_of(outer, z, height, d)
}

fn solid_of(outer: Vec<Segment>, z: f64, height: f64, d: Document) -> Brep {
    let region = Region::new(outer, Vec::new(), d.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, mm(height)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The box from `o`, sized `s`.
fn slab(o: [f64; 3], s: [f64; 3]) -> Brep {
    let [x, y, z] = o;
    let r = [[x, y], [x + s[0], y], [x + s[0], y + s[1]], [x, y + s[1]]];
    prism(&r, z, s[2])
}

fn rod(centre: [f64; 3], axis: Vec3, seam: Vec3, radius: f64, height: f64) -> Brep {
    let frame = Frame::new(Point3::new(centre[0], centre[1], centre[2]), axis, seam).unwrap();
    scx_make::cylinder(
        &frame,
        mm(radius),
        mm(height),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let d = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// The plane face of `body` through `q` with its normal along `n`, either way.
fn flat(body: &Brep, q: [f64; 3], n: Vec3) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (q - p.frame().origin()).dot(z).abs() < 1e-9 && z.cross(n).length() < 1e-12
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The cylinder face of `body` of `radius`.
fn round(body: &Brep, radius: f64) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Cylinder(c) => (c.radius().mm() - radius).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

fn found(parts: [&Brep; 2], faces: [FaceId; 2]) -> Vec<FoundJoint> {
    let d = Document::default();
    joints_found_between(parts, faces, &PlainCx::new().cx(&d)).unwrap()
}

/// The bead of each of `joints`, with legs of 6.
fn welded(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    joints: &[FoundJoint],
    crown: Crown,
    run: &BeadRun,
) -> Result<Vec<Brep>, BeadsError> {
    let d = Document::default();
    let joints: Vec<BeadJoint> = joints
        .iter()
        .map(|j| BeadJoint::Faces {
            parts: [0, 1],
            faces,
            legs: Legs::Distances([mm(LEG); 2]),
            curve: j.joint.curve.clone(),
            interval: j.joint.interval,
        })
        .collect();
    Ok(
        beads(&parts, &joints, crown, run, &mut PlainCx::new().cx(&d))?
            .into_iter()
            .map(|w| match w {
                Weld::Alone { bead, .. } => bead.done.body,
                // two ends within the weld's fit of each other (0.01) are joined
                Weld::Corners { done, .. } => done.body,
            })
            .collect(),
    )
}

/// Whether a toe of the bead along `j` is told to lie over a hole of its face.
fn hangs_over(parts: [&Brep; 2], faces: [FaceId; 2], j: &FoundJoint) -> bool {
    let d = Document::default();
    let joint = BeadJoint::Faces {
        parts: [0, 1],
        faces,
        legs: Legs::Distances([mm(LEG); 2]),
        curve: j.joint.curve.clone(),
        interval: j.joint.interval,
    };
    !scx_weld::holes_under(&parts, &[joint], &BeadRun::whole(), &PlainCx::new().cx(&d))
        .unwrap()
        .is_empty()
}

/// The volume of a body the full check takes as a solid.
fn volume(b: &Brep) -> f64 {
    let d = Document::default();
    let report = scx_check::check(b, &mut PlainCx::new().cx(&d), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// Each joint's ends along y, in order.
fn along_y(joints: &[FoundJoint]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = joints
        .iter()
        .map(|j| {
            let i = j.joint.interval;
            let [a, b] = [i.min(), i.max()].map(|t| j.joint.curve.point(t).y);
            [a.min(b), a.max(b)]
        })
        .collect();
    out.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

fn same_spans(got: &[[f64; 2]], want: &[[f64; 2]], name: &str) {
    assert_eq!(got.len(), want.len(), "{name}: {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            (g[0] - w[0]).abs() <= 1e-9 && (g[1] - w[1]).abs() <= 1e-9,
            "{name}: {got:?}, want {want:?}"
        );
    }
}

/// What the slots `[from, to]` leave of 0 to 100.
fn left(slots: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    let mut at = 0.0;
    for &[from, to] in slots {
        if from > at {
            out.push([at, from]);
        }
        at = to;
    }
    if at < 100.0 {
        out.push([at, 100.0]);
    }
    out
}

/// A plate 100 by 100, 10 thick, with the slots `[from, to]` in y cut through it over `x`.
fn plate(slots: &[[f64; 2]], x: [f64; 2], depth: f64) -> Brep {
    let whole = slab([0.0; 3], [100.0, 100.0, 10.0]);
    slots.iter().fold(whole, |p, &[from, to]| {
        let tool = slab(
            [x[0], from, 10.0 - depth],
            [x[1] - x[0], to - from, depth + 1.0],
        );
        cut(&p, &tool)
    })
}

/// The web 10 by 100 by 50 on the plate, over x from 45 to 55.
fn web() -> Brep {
    slab([45.0, 0.0, 10.0], [10.0, 100.0, 50.0])
}

/// The table of the issue and its neighbours: slots across the web's foot, at the middle and
/// away from it, narrow ones, several, and at the joint's ends. On both sides of the web, with
/// either part first, the joints are what the slots leave, and the beads, flat and arched, as
/// long.
#[test]
fn a_bead_stops_at_every_slot_under_the_web() {
    let web = web();
    let arch = {
        let c = LEG * core::f64::consts::SQRT_2;
        let r = (c * c / 4.0 + 1.0) / 2.0;
        r * r * fmath::asin(c / (2.0 * r)) - (c / 2.0) * (r - 1.0)
    };
    for slots in [
        &[][..],
        &[[10.0, 30.0]],
        &[[65.0, 85.0]],
        &[[31.4, 32.4]],
        &[[31.4, 31.41]],
        &[[31.4, 31.4001]],
        &[[40.0, 60.0]],
        &[[2.0, 3.0], [31.4, 32.4], [33.0, 50.0], [71.0, 72.0]],
        &[[0.0, 20.0]],
        &[[93.0, 100.0]],
        &[[0.0, 1.0], [99.0, 100.0]],
    ] {
        let base = plate(slots, [20.0, 80.0], 10.5);
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let want = left(slots);
        let length: f64 = want.iter().map(|[a, b]| b - a).sum();
        for x in [45.0, 55.0] {
            let side = flat(&web, [x, 0.0, 10.0], Vec3::X);
            let name = format!("{slots:?} at {x}");
            let joints = found([&web, &base], [side, top]);
            same_spans(&along_y(&joints), &want, &name);
            let turned = found([&base, &web], [top, side]);
            same_spans(&along_y(&turned), &want, &name);
            for j in &joints {
                assert_eq!(j.cut_short.is_some(), !slots.is_empty(), "{name}");
                assert_eq!(j.cut_short.and_then(|c| c.owed), None, "{name}");
            }
            for (crown, area) in [(Crown::Flat, AREA), (Crown::Convex(mm(1.0)), AREA + arch)] {
                let built = welded(
                    [&web, &base],
                    [side, top],
                    &joints,
                    crown,
                    &BeadRun::whole(),
                )
                .unwrap();
                let got: f64 = built.iter().map(volume).sum();
                assert!(
                    (got - area * length).abs() <= 1e-6 * area * length,
                    "{name} {crown:?}: {got}, want {}",
                    area * length
                );
            }
        }
    }
}

/// The issue's case through [`joints_between`], each joint's curve and interval handed on
/// unchanged: the slot's tool as high as the plate, closed inside the plate (its top stays one
/// face with a hole), open at one side (one face with a notch), or from side to side (two
/// faces, each asked). On both sides of the web, either part first, a flat bead of throat 6
/// has 36 times the length left.
#[test]
fn joints_handed_on_to_the_beads_stop_at_the_slot() {
    let d = Document::default();
    let web = web();
    let leg = 6.0 * core::f64::consts::SQRT_2;
    for slot in [[10.0, 30.0], [65.0, 85.0], [31.4, 32.4], [40.0, 60.0]] {
        for x in [[20.0, 80.0], [20.0, 100.0], [0.0, 100.0]] {
            let base = cut(
                &slab([0.0; 3], [100.0, 100.0, 10.0]),
                &slab([x[0], slot[0], 0.0], [x[1] - x[0], slot[1] - slot[0], 10.0]),
            );
            let tops: Vec<FaceId> = base
                .faces()
                .filter(|f| {
                    f.uses()
                        .all(|u| (u.edge().start().point().z - 10.0).abs() < 1e-9)
                })
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(tops.len(), if x == [0.0, 100.0] { 2 } else { 1 });
            for at in [45.0, 55.0] {
                let side = flat(&web, [at, 0.0, 10.0], Vec3::X);
                for web_first in [true, false] {
                    let mut got = 0.0;
                    for &top in &tops {
                        let (parts, faces) = if web_first {
                            ([&web, &base], [side, top])
                        } else {
                            ([&base, &web], [top, side])
                        };
                        let joints: Vec<BeadJoint> =
                            joints_between(parts, faces, &PlainCx::new().cx(&d))
                                .unwrap()
                                .into_iter()
                                .map(|j| BeadJoint::Faces {
                                    parts: [0, 1],
                                    faces,
                                    legs: Legs::Distances([mm(leg); 2]),
                                    curve: j.curve,
                                    interval: j.interval,
                                })
                                .collect();
                        for w in beads(
                            &parts,
                            &joints,
                            Crown::Flat,
                            &BeadRun::whole(),
                            &mut PlainCx::new().cx(&d),
                        )
                        .unwrap()
                        {
                            let Weld::Alone { bead, .. } = w else {
                                panic!("no corner here")
                            };
                            got += volume(&bead.done.body);
                        }
                    }
                    let hand = 36.0 * (100.0 - (slot[1] - slot[0]));
                    assert!(
                        (got - hand).abs() <= 1e-6 * hand,
                        "{slot:?} x {x:?} at {at}, web first {web_first}: {got}, want {hand}"
                    );
                }
            }
        }
    }
}

/// A slot exactly as wide as the resolution is an opening: two joints.
#[test]
fn a_slot_as_narrow_as_the_resolution_is_not_missed() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let slot = [[31.4, 31.4 + 1.5 * ZONE]];
    let base = plate(&slot, [20.0, 80.0], 10.5);
    let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let joints = found([&web, &base], [side, top]);
    same_spans(&along_y(&joints), &left(&slot), "1.5e-5");
    let (from, to) = (32.0, 32.0 + ZONE);
    // the plate as its outline, with the slot open at x = 100
    let base = prism(
        &[
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, from],
            [20.0, from],
            [20.0, to],
            [100.0, to],
            [100.0, 100.0],
            [0.0, 100.0],
        ],
        0.0,
        10.0,
    );
    let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let joints = found([&web, &base], [side, top]);
    same_spans(&along_y(&joints), &left(&[[from, to]]), "1e-5");
}

/// A joint given over its whole length across a slot, or over a span that reaches it, is
/// refused with the plate's face, whether or not a station falls in the slot; spans that
/// leave the slot out are built.
#[test]
fn a_bead_asked_across_a_slot_is_refused() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let solid = plate(&[], [20.0, 80.0], 10.5);
    let whole = found(
        [&web, &solid],
        [side, flat(&solid, [0.0, 0.0, 10.0], Vec3::Z)],
    );
    let base = plate(&[[31.4, 32.4]], [20.0, 80.0], 10.5);
    let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let ask = |run: &BeadRun| welded([&web, &base], [side, top], &whole, Crown::Flat, run);
    let over = BeadRun::new(&[(0.1, 0.9)], [scx_weld::BeadEnd::Square; 2]).unwrap();
    for run in [BeadRun::whole(), over] {
        match ask(&run) {
            Err(BeadsError::Joints(f)) => assert_eq!(
                f[0].error,
                BeadError::Refused(BeadRefusal::JointOffFace { face: top })
            ),
            other => panic!("{other:?}"),
        }
    }
    // the same two lengths whichever way the joint runs
    let beside = BeadRun::new(&[(0.0, 0.3), (0.7, 1.0)], [scx_weld::BeadEnd::Square; 2]).unwrap();
    let got: f64 = ask(&beside).unwrap().iter().map(volume).sum();
    assert!((got - AREA * 60.0).abs() <= 1e-6 * got, "{got}");
}

/// A pocket cut by depth only, a slot under one side of the web only, one level with the
/// web's side under the web and one level with it beside the web.
#[test]
fn a_joint_is_cut_on_the_side_its_opening_is_on() {
    let web = web();
    let slot = [[12.0, 28.0]];
    for (name, x, depth, cut_at) in [
        ("pocket", [20.0, 80.0], 3.0, [true, true]),
        ("one side", [30.0, 50.0], 10.5, [true, false]),
        (
            "under the web, level with it",
            [45.0, 50.0],
            10.5,
            [false, false],
        ),
        (
            "beside the web, level with it",
            [30.0, 45.0],
            10.5,
            [true, false],
        ),
    ] {
        let base = plate(&slot, x, depth);
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        for (x, is_cut) in [45.0, 55.0].into_iter().zip(cut_at) {
            let side = flat(&web, [x, 0.0, 10.0], Vec3::X);
            let want = left(if is_cut { &slot } else { &[] });
            for (parts, faces) in [([&web, &base], [side, top]), ([&base, &web], [top, side])] {
                let joints = found(parts, faces);
                same_spans(&along_y(&joints), &want, &format!("{name} at {x}"));
                let built = welded(parts, faces, &joints, Crown::Flat, &BeadRun::whole()).unwrap();
                let got: f64 = built.iter().map(volume).sum();
                let hand: f64 = want.iter().map(|[a, b]| AREA * (b - a)).sum();
                assert!((got - hand).abs() <= 1e-6 * hand, "{name} at {x}: {got}");
            }
        }
    }
}

/// An opening in the web's own foot, and one in both parts, overlapping.
#[test]
fn an_opening_in_the_web_cuts_the_joint_too() {
    let web = cut(&web(), &slab([40.0, 20.0, 5.0], [20.0, 10.0, 15.0]));
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    for (slots, want) in [
        (&[][..], left(&[[20.0, 30.0]])),
        (&[[25.0, 40.0]], left(&[[20.0, 40.0]])),
        (&[[71.0, 72.0]], left(&[[20.0, 30.0], [71.0, 72.0]])),
    ] {
        let base = plate(slots, [20.0, 80.0], 10.5);
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let joints = found([&web, &base], [side, top]);
        same_spans(&along_y(&joints), &want, &format!("{slots:?}"));
    }
}

/// A slot across the web at 45 degrees: along x = 45 it runs over y from 25 to 35. The joints
/// end where the joint's line meets the slot, and the beads end square there. Slots at the
/// same slant down to 2e-5 wide, and one at 80 degrees to the joint's line, are found too.
#[test]
fn a_slanted_slot_cuts_the_joint_where_its_line_meets_it() {
    let web = web();
    for (rise, width) in [(40.0, 2e-5), (40.0, 1e-3), (-7.0, 2e-5), (70.0, 0.02)] {
        let tool = prism(
            &[
                [35.0, 15.0],
                [75.0, 15.0 + rise],
                [75.0, 15.0 + rise + width],
                [35.0, 15.0 + width],
            ],
            -1.0,
            12.0,
        );
        let base = cut(&slab([0.0; 3], [100.0, 100.0, 10.0]), &tool);
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        for x in [45.0, 55.0] {
            let at = 15.0 + rise * (x - 35.0) / 40.0;
            let side = flat(&web, [x, 0.0, 10.0], Vec3::X);
            same_spans(
                &along_y(&found([&web, &base], [side, top])),
                &left(&[[at, at + width]]),
                &format!("rise {rise}, width {width}"),
            );
        }
    }
    let tool = prism(
        &[[35.0, 15.0], [75.0, 55.0], [75.0, 65.0], [35.0, 25.0]],
        -1.0,
        12.0,
    );
    let base = cut(&slab([0.0; 3], [100.0, 100.0, 10.0]), &tool);
    let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
    for (x, want) in [
        (45.0, [[0.0, 25.0], [35.0, 100.0]]),
        (55.0, [[0.0, 35.0], [45.0, 100.0]]),
    ] {
        let side = flat(&web, [x, 0.0, 10.0], Vec3::X);
        let joints = found([&web, &base], [side, top]);
        same_spans(&along_y(&joints), &want, "slanted");
        let mut hanging = 0;
        for j in &joints {
            let built = welded(
                [&web, &base],
                [side, top],
                core::slice::from_ref(j),
                Crown::Flat,
                &BeadRun::whole(),
            )
            .unwrap();
            let length = along_y(core::slice::from_ref(j))[0];
            let hand = AREA * (length[1] - length[0]);
            assert!(
                (volume(&built[0]) - hand).abs() <= 1e-6 * hand,
                "{x}: {j:?}"
            );
            hanging += usize::from(hangs_over([&web, &base], [side, top], j));
        }
        // the square end of one of the two reaches over the slot, and is told
        assert_eq!(hanging, 1, "{x}");
    }
}

/// A rod of radius 10 on a plate, its seam at several places, and a slot out from under it
/// across its foot. With the slot over y from -2 to 2 the foot loses the arc of half angle
/// `asin(2 / 10)`: one joint, closed by its own two ends, whatever the seam's place, at the
/// seam too. Two slots make two joints. Its bead is the section round the way of its centre,
/// at radius 12.
#[test]
fn a_rod_s_foot_is_cut_wherever_its_seam_is() {
    let half = fmath::asin(0.2);
    for turn in [0.0, 0.6131, 1.3, PI, 5.0] {
        let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let post = rod([50.0, 50.0, 10.0], Vec3::Z, seam, 10.0, 50.0);
        let side = round(&post, 10.0);
        for (slots, want) in [
            (vec![[55.0, 65.0]], vec![TAU - 2.0 * half]),
            (
                vec![[55.0, 65.0], [35.0, 45.0]],
                vec![PI - 2.0 * half, PI - 2.0 * half],
            ),
        ] {
            let base = slots
                .iter()
                .fold(slab([0.0; 3], [100.0, 100.0, 10.0]), |p, &[a, b]| {
                    cut(&p, &slab([a, 48.0, -1.0], [b - a, 4.0, 12.0]))
                });
            let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
            let joints = found([&post, &base], [side, top]);
            let name = format!("seam at {turn}, {slots:?}");
            assert_eq!(joints.len(), want.len(), "{name}: {joints:?}");
            for (j, angle) in joints.iter().zip(&want) {
                let c = j.cut_short.unwrap();
                assert!((c.length - 10.0 * angle).abs() <= 1e-8, "{name}: {c:?}");
                assert!((c.edge_length - 10.0 * TAU).abs() <= ZONE, "{name}: {c:?}");
                assert_eq!((c.ends, c.gaps), ([true; 2], [true; 2]), "{name}");
                assert_eq!(c.owed, None, "{name}");
            }
            let built = welded(
                [&post, &base],
                [side, top],
                &joints,
                Crown::Flat,
                &BeadRun::whole(),
            );
            let hand: f64 = want.iter().map(|a| AREA * 12.0 * a).sum();
            let got: f64 = built.unwrap().iter().map(volume).sum();
            // the bead's net is fitted to 0.01
            assert!((got - hand).abs() <= 1e-4 * hand, "{name}: {got}, {hand}");
        }
    }
}

/// A rib across a tube (radius 20 along x), its foot cut to the tube: the joint on its side is
/// an arc of the tube. A slot along the tube through its wall, 2 wide, takes its own arc out of
/// it, at the top, beside it, and where no eleventh of the arc falls.
#[test]
fn a_rib_s_arc_on_a_tube_is_cut_at_a_slot() {
    let tube = rod([0.0, 0.0, 0.0], Vec3::X, Vec3::Y, 20.0, 100.0);
    let bored = cut(&tube, &rod([-1.0, 0.0, 0.0], Vec3::X, Vec3::Y, 15.0, 102.0));
    let rib = cut(&slab([45.0, -12.0, 0.0], [10.0, 24.0, 40.0]), &tube);
    let side = flat(&rib, [45.0, 0.0, 30.0], Vec3::X);
    let whole = 20.0 * 2.0 * fmath::asin(12.0 / 20.0);
    for at in [None, Some(0.0), Some(5.3), Some(-9.7)] {
        let base = at.map_or_else(
            || bored.clone(),
            |y| cut(&bored, &slab([30.0, y - 1.0, 5.0], [40.0, 2.0, 30.0])),
        );
        let joints = found([&rib, &base], [side, round(&base, 20.0)]);
        let arc = |y: f64| 20.0 * fmath::asin(y / 20.0);
        let (count, want) = at.map_or((1, whole), |y| (2, whole - (arc(y + 1.0) - arc(y - 1.0))));
        assert_eq!(joints.len(), count, "{at:?}: {joints:?}");
        let got: f64 = joints
            .iter()
            .map(|j| {
                let b = j
                    .joint
                    .curve
                    .length_bracket(j.joint.interval, 1e-9)
                    .unwrap();
                0.5 * (b.lower + b.upper)
            })
            .sum();
        assert!((got - want).abs() <= 1e-4, "{at:?}: {got}, want {want}");
        for j in &joints {
            assert_eq!(
                j.cut_short.and_then(|c| c.owed),
                at.map(|_| Owed::JointStretchSampled),
                "{at:?}"
            );
        }
    }
}

/// A collar round a tube (radius 20 along x), its bore the tube: the joint is a full circle on
/// the tube. A slot along the tube through its wall, 2 wide, leaves one joint that runs on
/// across the circle's seam, wherever the slot lies; its bead has its section's centre at
/// radius 22.
#[test]
fn a_collar_s_ring_on_a_tube_is_cut_at_a_slot() {
    let tube = rod([0.0, 0.0, 0.0], Vec3::X, Vec3::Y, 20.0, 100.0);
    let bored = cut(&tube, &rod([-1.0, 0.0, 0.0], Vec3::X, Vec3::Y, 15.0, 102.0));
    let collar = cut(&rod([45.0, 0.0, 0.0], Vec3::X, Vec3::Y, 40.0, 10.0), &tube);
    let side = flat(&collar, [45.0, 0.0, 30.0], Vec3::X);
    for (name, tool) in [
        ("top", slab([30.0, -1.0, 10.0], [40.0, 2.0, 30.0])),
        ("off the top", slab([30.0, 6.0, 10.0], [40.0, 2.0, 30.0])),
        ("at the seam", slab([30.0, 10.0, -1.0], [40.0, 30.0, 2.0])),
    ] {
        let base = cut(&bored, &tool);
        let faces = [side, round(&base, 20.0)];
        let joints = found([&collar, &base], faces);
        assert_eq!(joints.len(), 1, "{name}: {joints:?}");
        let arc = |y: f64| fmath::asin(y / 20.0);
        let gone = if name == "off the top" {
            arc(8.0) - arc(6.0)
        } else {
            2.0 * arc(1.0)
        };
        let c = joints[0].cut_short.unwrap();
        assert!((c.length - 20.0 * (TAU - gone)).abs() <= 1e-4, "{name}");
        let built = welded(
            [&collar, &base],
            faces,
            &joints,
            Crown::Flat,
            &BeadRun::whole(),
        )
        .unwrap();
        let (got, hand) = (volume(&built[0]), AREA * 22.0 * (TAU - gone));
        assert!((got - hand).abs() <= 1e-4 * hand, "{name}: {got}, {hand}");
    }
}

/// A plate whose top is split across the web at y = 42, with a slot on either side of the
/// split: asked on one half, the joint runs on onto the other as its toes do, and is cut at
/// both slots; not at the split.
#[test]
fn a_joint_across_a_split_face_is_cut_at_the_slots_of_both_halves() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let slots = [[31.4, 32.4], [71.0, 71.5]];
    let d = Document::default();
    let whole = plate(&slots, [20.0, 80.0], 10.5);
    let base = scx_boolean::imprint(
        &whole,
        &slab([-5.0, -5.0, 5.0], [110.0, 47.0, 10.0]),
        scx_boolean::Imprint::Edges,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let tops: Vec<FaceId> = base
        .faces()
        .filter(|f| {
            f.uses()
                .all(|u| (u.edge().start().point().z - 10.0).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 2);
    for top in tops {
        let joints = found([&web, &base], [side, top]);
        same_spans(&along_y(&joints), &left(&slots), "split");
        let built = welded(
            [&web, &base],
            [side, top],
            &joints,
            Crown::Flat,
            &BeadRun::whole(),
        )
        .unwrap();
        let got: f64 = built.iter().map(volume).sum();
        assert!((got - AREA * 98.5).abs() <= 1e-6 * got, "{got}");
    }
}

/// A stop set before the search, and a budget too short for it, come out as themselves.
#[test]
fn a_stop_and_a_short_budget_are_told() {
    let d = Document::default();
    let (web, base) = (web(), plate(&[[31.4, 32.4]], [20.0, 80.0], 10.5));
    let faces = [
        flat(&web, [45.0, 0.0, 10.0], Vec3::X),
        flat(&base, [0.0, 0.0, 10.0], Vec3::Z),
    ];
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        joints_found_between([&web, &base], faces, &cx),
        Err(JointError::Stopped)
    );
    // the least grant that answers, by halving: every smaller one tried is told as short
    let ask = |limit: u64| {
        joints_found_between([&web, &base], faces, &PlainCx::with_budget(limit).cx(&d))
    };
    let (mut short, mut enough) = (0, 1 << 20);
    assert_eq!(ask(enough).unwrap().len(), 2);
    while enough - short > 1 {
        let limit = short + (enough - short) / 2;
        match ask(limit) {
            Ok(joints) => {
                assert_eq!(joints.len(), 2);
                enough = limit;
            }
            Err(JointError::Exhausted(_)) => short = limit,
            Err(e) => panic!("{limit}: {e:?}"),
        }
    }
}

/// A web whose sides are spline curves: straight ones (the cubic with its controls on the
/// line) give the joints of the plain web; a side bowed out by 3 at its middle, cut by a
/// slot at 31.4 to 32.4, gives two joints that end at the slot's sides.
#[test]
fn a_web_with_spline_sides_is_cut_at_a_slot() {
    let d = Document::default();
    let p = Point2::new;
    let line = |a: Point2, b: Point2| Segment::Line { start: a, end: b };
    for bow in [0.0, 4.0] {
        let side = Segment::Cubic {
            start: p(45.0, 100.0),
            c1: p(45.0 - bow, 200.0 / 3.0),
            c2: p(45.0 - bow, 100.0 / 3.0),
            end: p(45.0, 0.0),
        };
        let outline = vec![
            line(p(45.0, 0.0), p(55.0, 0.0)),
            line(p(55.0, 0.0), p(55.0, 100.0)),
            line(p(55.0, 100.0), p(45.0, 100.0)),
            side,
        ];
        let web = solid_of(outline, 10.0, 50.0, d);
        let sides: Vec<FaceId> = web
            .faces()
            .filter(|f| {
                f.uses().any(|u| {
                    let e = u.edge();
                    let [a, b] = [e.start().point(), e.end().point()];
                    a.x == 45.0 && b.x == 45.0 && a.z == 10.0 && b.z == 10.0
                }) && f.uses().all(|u| u.edge().start().point().x == 45.0)
            })
            .map(scx_brep::Face::id)
            .collect();
        let [side] = sides[..] else {
            panic!("{sides:?}")
        };
        for slots in [&[[31.4, 32.4]][..], &[[31.4, 31.4001], [80.0, 90.0]]] {
            let base = plate(slots, [20.0, 80.0], 10.5);
            let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
            let joints = found([&web, &base], [side, top]);
            let got = along_y(&joints);
            let want = left(slots);
            assert_eq!(got.len(), want.len(), "{bow} {slots:?}: {got:?}");
            for (g, w) in got.iter().zip(&want) {
                // the meetings of two curves are placed to the zone
                assert!(
                    (g[0] - w[0]).abs() <= ZONE && (g[1] - w[1]).abs() <= ZONE,
                    "{bow} {slots:?}: {got:?}"
                );
            }
            if bow != 0.0 {
                continue;
            }
            let built = welded(
                [&web, &base],
                [side, top],
                &joints,
                Crown::Flat,
                &BeadRun::whole(),
            )
            .unwrap();
            let got: f64 = built.iter().map(volume).sum();
            let hand: f64 = want.iter().map(|[a, b]| AREA * (b - a)).sum();
            assert!((got - hand).abs() <= 1e-6 * hand, "{slots:?}: {got}");
        }
    }
}

/// Every way to ask for the joints of `web` (its side through `x`) on `base`'s `top`: each
/// part first. Both give `want`; the beads over them, flat with legs of 6, hold `volume`
/// by hand, and the one over the whole joint of the plain plate is refused where the joint is
/// cut, and holds the same where it is not.
fn holds_up([web, base]: [&Brep; 2], [side, top]: [FaceId; 2], want: &[[f64; 2]], name: &str) {
    let hand: f64 = want.iter().map(|[a, b]| AREA * (b - a)).sum();
    let plain = plate(&[], [20.0, 80.0], 10.5);
    let all = found(
        [web, &plain],
        [side, flat(&plain, [0.0, 0.0, 10.0], Vec3::Z)],
    );
    same_spans(&along_y(&all), &[[0.0, 100.0]], name);
    for (parts, faces) in [([web, base], [side, top]), ([base, web], [top, side])] {
        let joints = found(parts, faces);
        same_spans(&along_y(&joints), want, name);
        let run = BeadRun::whole();
        let built = welded(parts, faces, &joints, Crown::Flat, &run).unwrap();
        let got: f64 = built.iter().map(volume).sum();
        assert!(
            (got - hand).abs() <= 1e-6 * hand,
            "{name}: {got}, want {hand}"
        );
        match welded(parts, faces, &all, Crown::Flat, &run) {
            Ok(built) => {
                assert_eq!(want, [[0.0, 100.0]], "{name}");
                let got: f64 = built.iter().map(volume).sum();
                assert!(
                    (got - hand).abs() <= 1e-6 * hand,
                    "{name}: {got}, want {hand}"
                );
            }
            Err(BeadsError::Joints(f)) => {
                assert_ne!(want, [[0.0, 100.0]], "{name}");
                assert_eq!(
                    f[0].error,
                    BeadError::Refused(BeadRefusal::JointOffFace { face: top }),
                    "{name}"
                );
                assert_eq!(f[0].error.name(), "joint_off_face");
            }
            Err(e) => panic!("{name}: {e:?}"),
        }
    }
}

/// A slot whose wall stands a hair past the line on the bead's side leaves no plate under the
/// line, however near the wall: the joint is cut there and the bead over the whole is refused.
/// From nearer than the resolution the line lies on the wall, with the plate beside it.
#[test]
fn a_wall_just_past_the_line_cuts_the_joint() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let slot = [[31.4, 39.4]];
    for (wall, is_cut) in [
        (44.989, true),
        (44.998, true),
        (44.9999, true),
        (45.0 - 1.5 * ZONE, true),
        // exactly the resolution is a gap still
        (44.99999, true),
        (45.0 - 0.5 * ZONE, false),
        (45.0, false),
        (45.002, false),
    ] {
        let base = plate(&slot, [wall, 47.0], 10.5);
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let want = left(if is_cut { &slot } else { &[] });
        holds_up(
            [&web, &base],
            [side, top],
            &want,
            &format!("wall at {wall}"),
        );
    }
}

/// A round hole that reaches past the line by 1e-4 or 2e-4 cuts the joint over its chord
/// there; one that touches the line does not.
#[test]
fn a_hole_that_just_reaches_past_the_line_cuts_the_joint() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    for (radius, x) in [
        (20.0, 64.9999),
        (20.0, 64.9998),
        (3.0, 48.0),
        (3.0, 47.9998),
        // the plate's side an arc: its run-out past the line is 0.02 long
        (1000.0, 1044.9999),
    ] {
        let base = cut(
            &slab([0.0; 3], [100.0, 100.0, 10.0]),
            &rod([x, 31.4, -1.0], Vec3::Z, Vec3::X, radius, 12.0),
        );
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let off: f64 = x - 45.0;
        let want = if off < radius {
            let half = ((radius - off) * (radius + off)).sqrt();
            left(&[[31.4 - half, 31.4 + half]])
        } else {
            left(&[])
        };
        holds_up(
            [&web, &base],
            [side, top],
            &want,
            &format!("{radius} at {x}"),
        );
    }
}

/// An opening beside the line on the bead's side: a strip of plate left under the line, from
/// exactly the resolution on, is a joint, and the bead runs over the opening as over any hole
/// under its toe. With no strip left the joint is cut.
#[test]
fn an_opening_just_beside_the_line_leaves_the_joint() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let hole = [[45.0, 55.0]];
    for (wall, is_cut) in [
        (44.0, false),
        (44.998, false),
        (44.99999, false),
        (45.0 - 0.5 * ZONE, true),
        (45.0, true),
    ] {
        let base = plate(&hole, [42.0, wall], 10.5);
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let want = left(if is_cut { &hole } else { &[] });
        holds_up(
            [&web, &base],
            [side, top],
            &want,
            &format!("strip to {wall}"),
        );
    }
    // the same in the web: a window that leaves a strip 0.002 high over its foot
    let web = cut(&web, &slab([40.0, 45.0, 10.002], [20.0, 10.0, 3.0]));
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let base = plate(&[], [20.0, 80.0], 10.5);
    let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
    for (parts, faces) in [([&web, &base], [side, top]), ([&base, &web], [top, side])] {
        same_spans(&along_y(&found(parts, faces)), &[[0.0, 100.0]], "window");
    }
}

/// The plate's face seen from behind (the web hangs under the plate): the same cuts.
#[test]
fn a_web_under_the_plate_is_cut_the_same() {
    let web = slab([45.0, 0.0, -50.0], [10.0, 100.0, 50.0]);
    for (x, is_cut) in [([44.998, 47.0], true), ([42.0, 44.998], false)] {
        let base = plate(&[[31.4, 39.4]], x, 10.5);
        let under = flat(&base, [0.0, 0.0, 0.0], Vec3::Z);
        let side = flat(&web, [45.0, 0.0, 0.0], Vec3::X);
        let want = left(if is_cut { &[[31.4, 39.4]] } else { &[] });
        for (parts, faces) in [
            ([&web, &base], [side, under]),
            ([&base, &web], [under, side]),
        ] {
            let joints = found(parts, faces);
            same_spans(&along_y(&joints), &want, &format!("{x:?}"));
        }
    }
}

/// A slot 1.5e-5 wide that starts at the split of the plate's top: both halves see it.
#[test]
fn a_narrow_slot_at_a_split_is_seen_from_both_halves() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let slots = [[31.4, 32.4], [71.0, 71.000_015]];
    for split in [42.0, 71.0] {
        let base = scx_boolean::imprint(
            &plate(&slots, [20.0, 80.0], 10.5),
            &slab([-5.0, -5.0, 5.0], [110.0, split + 5.0, 10.0]),
            scx_boolean::Imprint::Edges,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let tops: Vec<FaceId> = base
            .faces()
            .filter(|f| {
                f.uses()
                    .all(|u| (u.edge().start().point().z - 10.0).abs() < 1e-9)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(tops.len(), 2);
        for top in tops {
            for (parts, faces) in [([&web, &base], [side, top]), ([&base, &web], [top, side])] {
                let joints = found(parts, faces);
                same_spans(
                    &along_y(&joints),
                    &left(&slots),
                    &format!("split at {split}"),
                );
            }
        }
    }
}

/// A rod of radius 15 over a round hole about its axis: a hole a hair wider leaves no joint,
/// one as wide or narrower leaves the whole foot.
#[test]
fn a_rod_over_a_hole_about_its_axis() {
    let foot = rod([50.0, 50.0, 10.0], Vec3::Z, Vec3::Y, 15.0, 40.0);
    let wall = round(&foot, 15.0);
    for (radius, joints) in [(15.002, 0), (15.0, 1), (14.998, 1), (10.0, 1)] {
        let base = cut(
            &slab([0.0; 3], [100.0, 100.0, 10.0]),
            &rod([50.0, 50.0, -1.0], Vec3::Z, Vec3::X, radius, 12.0),
        );
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        for (parts, faces) in [([&foot, &base], [wall, top]), ([&base, &foot], [top, wall])] {
            let got = found(parts, faces);
            assert_eq!(got.len(), joints, "{radius}: {got:?}");
            assert!(
                got.iter().all(|j| j.cut_short.is_none()),
                "{radius}: {got:?}"
            );
        }
    }
}

/// A rod of radius 15 beside a round hole whose rim just reaches under its foot: the foot is
/// cut over the chord, `2 acos((D^2 + 15^2 - r^2) / (30 D))` of it, however short that is,
/// wherever the seams lie, and the bead asked over the whole circle is refused. Where the two
/// only touch, or a hole under the rod comes out by less than the resolution, so that the plate
/// stands right beside its rim, the foot is whole. The bead's legs are 6: section 18, its centroid 2 off the
/// foot.
#[test]
fn a_rod_just_over_a_hole_s_rim_is_cut_there() {
    let plain = slab([0.0; 3], [100.0, 100.0, 10.0]);
    for (radius, touch, e, seam, other) in [
        (3.0, 18.0, 0.0, 0.5 * PI, 0.0),
        (3.0, 18.0, 5e-6, 0.5 * PI, 0.0),
        (3.0, 18.0, 1.5e-5, 0.5 * PI, 0.0),
        (3.0, 18.0, 2.01e-5, 0.5 * PI, 0.0),
        (3.0, 18.0, 2.1e-5, 0.5 * PI, 0.0),
        (3.0, 18.0, 1e-4, 0.5 * PI, 0.0),
        (3.0, 18.0, 0.01, 0.5 * PI, 0.0),
        // a seam between the two crossings, beside one of them, and at cylinders' own place
        (3.0, 18.0, 1.5e-5, 0.0, PI),
        (3.0, 18.0, 1.5e-5, 5.7e-4, PI),
        (3.0, 18.0, 1.5e-5, 0.6131, 0.6131),
        // both seams at one of the two crossings themselves
        (
            3.0,
            18.0,
            1.5e-5,
            -0.0005773497965078385,
            -3.138705900760134,
        ),
        (3.0, 18.0, 1.5e-5, 0.0005773497965078385, 3.138705900760134),
        // a hole under the rod that just comes out
        (12.0, 3.0, 0.0, 0.5 * PI, 0.0),
        (12.0, 3.0, 5e-6, 0.5 * PI, 0.0),
        (12.0, 3.0, 5e-6, 0.0, 0.0),
        (12.0, 3.0, 1.5e-5, 0.5 * PI, 0.0),
        (12.0, 3.0, 1.5e-5, 0.0, 0.0),
    ] {
        let name = format!("radius {radius}, {e} over, seams at {seam} and {other}");
        let ray = |a: f64| Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        let foot = rod([50.0, 50.0, 10.0], Vec3::Z, ray(seam), 15.0, 40.0);
        let wall = round(&foot, 15.0);
        // a hole beside the rod reaches in, one under it out
        let d = if radius < touch { touch - e } else { touch + e };
        let base = cut(
            &plain,
            &rod([50.0 + d, 50.0, -1.0], Vec3::Z, ray(other), radius, 12.0),
        );
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let all = found(
            [&foot, &plain],
            [wall, flat(&plain, [0.0, 0.0, 10.0], Vec3::Z)],
        );
        let is_whole = e == 0.0 || (radius > touch && e < ZONE);
        let gap = if is_whole {
            0.0
        } else {
            2.0 * fmath::acos(((d * d + 225.0 - radius * radius) / (30.0 * d)).min(1.0))
        };
        let hand = 18.0 * 17.0 * (TAU - gap);
        for (parts, faces) in [([&foot, &base], [wall, top]), ([&base, &foot], [top, wall])] {
            let joints = found(parts, faces);
            assert_eq!(joints.len(), 1, "{name}: {joints:?}");
            match &joints[0].cut_short {
                None => assert!(is_whole, "{name}"),
                Some(c) => {
                    let want = 15.0 * (TAU - gap);
                    assert!((c.length - want).abs() <= 1e-7, "{name}: {c:?}, {want}");
                    // where the search for the crossings is not proved complete it says so
                    assert!(
                        matches!(c.owed, None | Some(Owed::JointStretchSampled)),
                        "{name}"
                    );
                }
            }
            let run = BeadRun::whole();
            let built = welded(parts, faces, &joints, Crown::Flat, &run).unwrap();
            let got: f64 = built.iter().map(volume).sum();
            // the round bead's net is fitted to 0.01
            assert!((got - hand).abs() <= 2e-4 * hand, "{name}: {got}, {hand}");
            match welded(parts, faces, &all, Crown::Flat, &run) {
                Ok(_) => assert!(is_whole, "{name}"),
                Err(BeadsError::Joints(f)) => {
                    assert_eq!(f[0].error.name(), "joint_off_face", "{name}");
                    assert!(!is_whole, "{name}");
                }
                Err(err) => panic!("{name}: {err:?}"),
            }
        }
    }
}

/// The same foot found with the seams of the rod and of the hole at either crossing or a hair
/// beside it, each on its own: one joint as long as the foot less the chord, either part first.
#[test]
fn a_seam_at_a_crossing_does_not_hide_the_cut() {
    let plain = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let ray = |a: f64| Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    let mut wrong: Vec<String> = Vec::new();
    for (radius, touch) in [(3.0, 18.0), (12.0, 3.0)] {
        for e in [1.01e-5, 1.5e-5, 2.01e-5, 1e-4] {
            let d = if radius < touch { touch - e } else { touch + e };
            let half = fmath::acos((d * d + 225.0 - radius * radius) / (30.0 * d));
            let at = [15.0 * fmath::cos(half) - d, 15.0 * fmath::sin(half)];
            let want = 15.0 * (TAU - 2.0 * half);
            let posts: Vec<(Brep, String)> = [-1.0, 1.0]
                .into_iter()
                .flat_map(|hand| [0.0, 1e-7, -1e-7, 1.1e-5, -1.1e-5].map(|off| (hand, off)))
                .map(|(hand, off)| {
                    let seam = ray(hand * half + off / 15.0);
                    let post = rod([50.0, 50.0, 10.0], Vec3::Z, seam, 15.0, 40.0);
                    (post, format!("{hand} {off}"))
                })
                .collect();
            for (hand, off) in [-1.0, 1.0]
                .into_iter()
                .flat_map(|hand| [0.0, 1.1e-5, -1.1e-5].map(|off| (hand, off)))
            {
                let seam = ray(fmath::atan2(hand * at[1], at[0]) + off / radius);
                let hole = rod([50.0 + d, 50.0, -1.0], Vec3::Z, seam, radius, 12.0);
                let base = cut(&plain, &hole);
                let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
                for (post, name) in &posts {
                    let wall = round(post, 15.0);
                    for (parts, faces) in
                        [([post, &base], [wall, top]), ([&base, post], [top, wall])]
                    {
                        let d = Document::default();
                        let got = joints_found_between(parts, faces, &PlainCx::new().cx(&d));
                        let right = matches!(&got, Ok(all) if matches!(&all[..], [one]
                        if one.cut_short.is_some_and(|c| {
                            (c.length - want).abs() <= 1e-7
                                && (c.ends, c.gaps) == ([true; 2], [true; 2])
                        })));
                        if !right {
                            wrong.push(format!(
                                "radius {radius}, {e} over, rod {name}, hole {hand} {off}: {got:?}"
                            ));
                        }
                    }
                }
            }
        }
    }
    let some: Vec<String> = wrong
        .iter()
        .step_by(1 + wrong.len() / 8)
        .map(|w| w.chars().take(700).collect())
        .collect();
    assert!(wrong.is_empty(), "{} wrong: {some:#?}", wrong.len());
}

/// `body` with each of its edges the spline copy of its curve.
fn with_spline_rims(body: &Brep) -> Brep {
    let mut draft = body.edit();
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(curve.nurbs_over(*interval).unwrap())),
                interval: *interval,
            };
        }
    }
    let d = Document::default();
    draft.finish(&d).map_err(|u| u.cause).unwrap().0
}

/// A slot of 1.6 resolutions across one side of a rod's foot, the rod's seam over its middle,
/// beside it, at one of its sides and a hair past them: each side is nearer the seam than the
/// resolution, and the slot is cut out all the same. The bead asked round the whole foot is
/// refused, as it is wherever else the slot lies. The same for a rod whose rims are splines.
/// Such a rim's parameter does not run on past the seam, so a joint over it is two that meet,
/// one of them left out where it is no longer than 8 resolutions.
#[test]
fn a_slot_narrower_than_two_resolutions_over_the_seam_is_found() {
    let width = 1.6 * ZONE;
    let plain = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let base = cut(
        &plain,
        &slab([55.0, 50.0 - 0.5 * width, -1.0], [15.0, width, 12.0]),
    );
    let tops = [&base, &plain].map(|b| flat(b, [0.0, 0.0, 10.0], Vec3::Z));
    for off in [0.0, 0.3, 0.8, -0.8, 0.9, 1.5, 3.0, 1e5] {
        let turn = off * ZONE / 10.0;
        let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let post = rod([50.0, 50.0, 10.0], Vec3::Z, seam, 10.0, 50.0);
        let wall = round(&post, 10.0);
        let twin = with_spline_rims(&post);
        for (post, wall, is_twin) in [(&post, wall, false), (&twin, wall, true)] {
            for first in [true, false] {
                let name = format!("seam {off} resolutions off, spline {is_twin}, {first}");
                let ask = |base: &Brep, top: FaceId| {
                    let d = Document::default();
                    let (parts, faces) = if first {
                        ([post, base], [wall, top])
                    } else {
                        ([base, post], [top, wall])
                    };
                    joints_found_between(parts, faces, &PlainCx::new().cx(&d))
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                };
                let joints = ask(&base, tops[0]);
                let cuts: Vec<_> = joints
                    .iter()
                    .map(|j| j.cut_short.unwrap_or_else(|| panic!("{name}: whole")))
                    .collect();
                let long: f64 = cuts.iter().map(|c| c.length).sum();
                let want = 10.0 * TAU - width;
                // of the two that meet at a spline's seam one of up to 8 resolutions is none
                let short = if is_twin { 8.0 * ZONE } else { 0.0 };
                assert!(
                    (-1e-6 - short..=1e-6).contains(&(long - want)),
                    "{name}: {long}, {want}, {cuts:?}"
                );
                if !is_twin {
                    assert_eq!(cuts.len(), 1, "{name}: {cuts:?}");
                    assert_eq!(
                        (cuts[0].ends, cuts[0].gaps),
                        ([true; 2], [true; 2]),
                        "{name}"
                    );
                }
                let whole = ask(&plain, tops[1]);
                assert_eq!(whole.len(), 1, "{name}: {whole:?}");
                assert!(whole[0].cut_short.is_none(), "{name}");
                let (parts, faces) = if first {
                    ([post, &base], [wall, tops[0]])
                } else {
                    ([&base, post], [tops[0], wall])
                };
                match welded(parts, faces, &whole, Crown::Flat, &BeadRun::whole()) {
                    Err(BeadsError::Joints(f)) => {
                        assert_eq!(f[0].error.name(), "joint_off_face", "{name}");
                    }
                    other => panic!("{name}: {:?}", other.map(|b| b.len())),
                }
            }
        }
    }
}

/// A strip of plate under the line, and an opening past it, that widen along the line from
/// `from` to `to` resolutions over y 30 to 40: each counts by its greatest width. One that
/// stays thinner than the resolution is none; one that reaches it is there over all of its
/// length, its thin end too, as a wedge's tip is part of the wedge. Either way round. The edge
/// of an opening that widens is the plate's own, and where it is still nearer than the
/// resolution to the web's side it is a joint there by itself.
#[test]
fn a_strip_that_widens_counts_by_its_greatest_width() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    for (from, to, is_there) in [
        (0.5, 0.5, false),
        (0.5, 0.9, false),
        (0.5, 1.5, true),
        (0.5, 300.0, true),
        (1.5, 1.5, true),
    ] {
        for [a, b] in [[from, to], [to, from]] {
            let [a, b] = [45.0 - a * ZONE, 45.0 - b * ZONE];
            for (far, is_cut) in [(42.0, !is_there), (47.0, is_there)] {
                let mut r = [[a, 30.0], [b, 40.0], [far, 40.0], [far, 30.0]];
                if far > 45.0 {
                    r.reverse();
                }
                let base = cut(
                    &slab([0.0; 3], [100.0, 100.0, 10.0]),
                    &prism(&r, -1.0, 12.0),
                );
                let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
                let want = left(if is_cut { &[[30.0, 40.0]] } else { &[] });
                if is_cut && from < 1.0 && to > 1.0 {
                    // as far from the wide end as the wall is one resolution off, less the
                    // margin of 2 resolutions
                    let near = 10.0 * (1.0 - from) / (to - from) - 2.0 * ZONE;
                    let own = if a > b {
                        [30.0, 30.0 + near]
                    } else {
                        [40.0 - near, 40.0]
                    };
                    for (parts, faces) in
                        [([&web, &base], [side, top]), ([&base, &web], [top, side])]
                    {
                        let got = along_y(&found(parts, faces));
                        let name = format!("{a} to {b}, from {far}: {got:?}, {own:?}");
                        assert_eq!(got.len(), 3, "{name}");
                        same_spans(&[got[0], got[2]], &want, &name);
                        let off = (got[1][0] - own[0]).abs().max((got[1][1] - own[1]).abs());
                        assert!(off <= 1e-6, "{name}");
                    }
                    continue;
                }
                holds_up(
                    [&web, &base],
                    [side, top],
                    &want,
                    &format!("{a} to {b}, from {far}"),
                );
            }
        }
    }
}

/// Spans that leave a slot out are built wherever it lies, over the joint's middle too.
#[test]
fn spans_that_leave_a_slot_at_the_middle_out_are_built() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let plain = plate(&[], [20.0, 80.0], 10.5);
    let whole = found(
        [&web, &plain],
        [side, flat(&plain, [0.0, 0.0, 10.0], Vec3::Z)],
    );
    let base = plate(&[[45.0, 55.0]], [20.0, 80.0], 10.5);
    let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let run = BeadRun::new(&[(0.0, 0.4), (0.6, 1.0)], [scx_weld::BeadEnd::Square; 2]).unwrap();
    let built = welded([&web, &base], [side, top], &whole, Crown::Flat, &run).unwrap();
    let got: f64 = built.iter().map(volume).sum();
    assert!((got - AREA * 80.0).abs() <= 1e-6 * got, "{got}");
}

/// The least grant under which `ask` answers, every smaller one tried told as short.
fn least_grant<T>(mut ask: impl FnMut(u64) -> Option<T>) -> u64 {
    let (mut short, mut enough) = (0, 1 << 24);
    assert!(ask(enough).is_some());
    while enough - short > 1 {
        let limit = short + (enough - short) / 2;
        if ask(limit).is_some() {
            enough = limit;
        } else {
            short = limit;
        }
    }
    enough
}

/// The search's charge grows with the slots, not with their square, and the refusal of a bead
/// over a slot comes only from a grant that pays for it: each smaller one is told as short.
#[test]
fn the_charge_grows_with_the_slots() {
    let d = Document::default();
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let grants = [4_u8, 8, 16].map(|n| {
        let slots: Vec<[f64; 2]> = (0..n)
            .map(|i| [5.0 * f64::from(i) + 2.0, 5.0 * f64::from(i) + 4.0])
            .collect();
        let base = plate(&slots, [20.0, 80.0], 10.5);
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        least_grant(|limit| {
            let mut cx = PlainCx::with_budget(limit);
            match joints_found_between([&web, &base], [side, top], &cx.cx(&d)) {
                Ok(joints) => {
                    assert_eq!(joints.len(), usize::from(n) + 1);
                    Some(())
                }
                Err(JointError::Exhausted(_)) => None,
                Err(e) => panic!("{limit}: {e:?}"),
            }
        })
    });
    let [a, b, c] = grants;
    assert!(a < b && b < c && c - b <= 3 * (b - a), "{grants:?}");

    let solid = plate(&[], [20.0, 80.0], 10.5);
    let whole = found(
        [&web, &solid],
        [side, flat(&solid, [0.0, 0.0, 10.0], Vec3::Z)],
    );
    let base = plate(&[[31.4, 39.4]], [44.998, 47.0], 10.5);
    let faces = [side, flat(&base, [0.0, 0.0, 10.0], Vec3::Z)];
    let ask = |limit: u64| {
        let joint = BeadJoint::Faces {
            parts: [0, 1],
            faces,
            legs: Legs::Distances([mm(LEG); 2]),
            curve: whole[0].joint.curve.clone(),
            interval: whole[0].joint.interval,
        };
        let cx = &mut PlainCx::with_budget(limit);
        match beads(
            &[&web, &base],
            &[joint],
            Crown::Flat,
            &BeadRun::whole(),
            &mut cx.cx(&d),
        ) {
            Err(BeadsError::Joints(f)) => match &f[0].error {
                BeadError::Exhausted(_) => None,
                BeadError::Refused(BeadRefusal::JointOffFace { .. }) => Some(()),
                e => panic!("{limit}: {e:?}"),
            },
            Err(BeadsError::Exhausted(_)) => None,
            other => panic!("{limit}: {other:?}"),
        }
    };
    let least = least_grant(ask);
    for limit in 0..least {
        assert!(ask(limit).is_none(), "{limit} of {least}");
    }
}

/// A notch whose wall is a spline curve. A straight one (the cubic with its controls on the
/// line) cuts the joint where the straight wall does. One bowed past the line by 1e-4 at its
/// middle cuts it too, its ends placed to where the wall is the resolution off the line.
#[test]
fn a_notch_with_a_spline_wall_cuts_the_joint() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let p = Point2::new;
    let line = |a: Point2, b: Point2| Segment::Line { start: a, end: b };
    let (from, to) = (31.4, 39.4);
    // the wall's ends and its two controls in x, and how far beside 35.4 it crosses the line
    let bow: f64 = 0.5001 / 0.75;
    let half = 8.0 * (0.25 - 0.5 / (3.0 * bow)).sqrt();
    for (x, control, half) in [
        (44.998, 44.998, Some(4.0)),
        (45.0 - 0.5 * ZONE, 45.0 - 0.5 * ZONE, None),
        (45.5, 45.5 - bow, Some(half)),
    ] {
        let wall = Segment::Cubic {
            start: p(x, from),
            c1: p(control, from + 8.0 / 3.0),
            c2: p(control, to - 8.0 / 3.0),
            end: p(x, to),
        };
        let outline = vec![
            line(p(0.0, 0.0), p(100.0, 0.0)),
            line(p(100.0, 0.0), p(100.0, from)),
            line(p(100.0, from), p(x, from)),
            wall,
            line(p(x, to), p(100.0, to)),
            line(p(100.0, to), p(100.0, 100.0)),
            line(p(100.0, 100.0), p(0.0, 100.0)),
            line(p(0.0, 100.0), p(0.0, 0.0)),
        ];
        let base = solid_of(outline, 0.0, 10.0, Document::default());
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let want = left(&half.map_or(vec![], |h| vec![[35.4 - h, 35.4 + h]]));
        for (parts, faces) in [([&web, &base], [side, top]), ([&base, &web], [top, side])] {
            let got = along_y(&found(parts, faces));
            assert_eq!(got.len(), want.len(), "{x}: {got:?}, want {want:?}");
            // the wall crosses at 0.0035 to the line: 1e-5 off it is 0.003 along it
            let slack = if x == control { 1e-9 } else { 6e-3 };
            for (g, w) in got.iter().zip(&want) {
                assert!(
                    (g[0] - w[0]).abs() <= slack && (g[1] - w[1]).abs() <= slack,
                    "{x}: {got:?}, want {want:?}"
                );
            }
        }
    }
}

/// An opening over y 30 to 40 with one wall slanted across the plate just outside the web's
/// side, from x = 44.9 to 44.8, either way round: two joints and a weld of 18 times 90. One
/// whose wall lies exactly on the web's side: under the web it leaves the plate beside the
/// line, and the joint is whole; beside the web it takes that plate, and the joint is cut. Either
/// part first, with the proofs made and with them sampled.
#[test]
fn a_slanted_wall_and_a_wall_on_the_line_are_read_in_both_modes() {
    let web = web();
    let side = flat(&web, [45.0, 0.0, 10.0], Vec3::X);
    let gap = &[[30.0, 40.0]][..];
    for ([a, b], far, slots) in [
        ([44.9, 44.8], 47.0, gap),
        ([44.8, 44.9], 47.0, gap),
        ([45.0, 45.0], 47.0, &[][..]),
        ([45.0, 45.0], 42.0, gap),
    ] {
        let mut r = [[a, 30.0], [far, 30.0], [far, 40.0], [b, 40.0]];
        if far < a {
            r.reverse();
        }
        let base = cut(
            &slab([0.0; 3], [100.0, 100.0, 10.0]),
            &prism(&r, -1.0, 12.0),
        );
        let top = flat(&base, [0.0, 0.0, 10.0], Vec3::Z);
        let want = left(slots);
        let hand: f64 = want.iter().map(|[a, b]| AREA * (b - a)).sum();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (parts, faces) in [([&web, &base], [side, top]), ([&base, &web], [top, side])] {
                let name = format!("{a} to {b}, from {far}, {proofs:?}, {faces:?}");
                let d = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                let joints = joints_found_between(parts, faces, &cx)
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                same_spans(&along_y(&joints), &want, &name);
                let asked: Vec<BeadJoint> = joints
                    .iter()
                    .map(|j| BeadJoint::Faces {
                        parts: [0, 1],
                        faces,
                        legs: Legs::Distances([mm(LEG); 2]),
                        curve: j.joint.curve.clone(),
                        interval: j.joint.interval,
                    })
                    .collect();
                let run = BeadRun::whole();
                let got: f64 = beads(&parts, &asked, Crown::Flat, &run, &mut cx)
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    .iter()
                    .map(|w| match w {
                        Weld::Alone { bead, .. } => volume(&bead.done.body),
                        Weld::Corners { done, .. } => volume(&done.body),
                    })
                    .sum();
                assert!(
                    (got - hand).abs() <= 1e-6 * hand,
                    "{name}: {got}, want {hand}"
                );
            }
        }
        holds_up(
            [&web, &base],
            [side, top],
            &want,
            &format!("{a} to {b}, from {far}"),
        );
    }
}
