// Written for solidcorex. Apache-2.0.
//! A feature a draft passes whole (the pin's #18252 `passed_features` and `move_onto_past`,
//! row `PF1748`): the cylinder r 10 on z = 0 cut at the plane through (0, 0, 50) tilted 10
//! degrees about x, notched about (0, 10) from z = 40 up through the top, its side drafted 3
//! degrees about the floor.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DraftRefusal, LocalError, LocalRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::OffsetError;
use scx_surface::{Plane, Surface};

const DEG: f64 = PI / 180.0;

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

/// The cylinder r 10 on z = 0, cut at the plane through (0, 0, 50) tilted `tilt` about x (its
/// top `z = 50 + y tan(tilt)`), notched about (0, 10) from z = 40 up through the top by a
/// cylinder r 1.2, or a countersunk cone from r 1.2 at z 40 to r 3.2 at z 60.
fn notched_under_a_top(tilt: f64, cone: bool) -> Brep {
    let d = Document::default();
    let body = scx_make::cylinder(
        &Frame::WORLD,
        mm(10.0),
        mm(60.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let (s, c) = (fmath::sin(tilt), fmath::cos(tilt));
    let f = Frame::new(
        Point3::new(-30.0, -30.0 * c, 50.0 - 30.0 * s),
        Vec3::new(0.0, -s, c),
        Vec3::X,
    )
    .unwrap();
    let cap = scx_make::block(&f, [60.0, 60.0, 30.0].map(mm), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&body, &cap, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let nf = Frame::new(Point3::new(0.0, 10.0, 40.0), Vec3::Z, Vec3::X).unwrap();
    let mut plain = PlainCx::new();
    let notch = if cone {
        scx_make::cone(&nf, [mm(1.2), mm(3.2)], mm(20.0), &mut plain.cx(&d))
            .unwrap()
            .body
    } else {
        scx_make::cylinder(&nf, mm(1.2), mm(20.0), &mut plain.cx(&d))
            .unwrap()
            .body
    };
    with_cx(|cx| boolean(&body, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The side: the face of radius 10.
fn side(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .collect()
}

fn draft(b: &Brep, angle: f64) -> Result<Brep, OffsetError> {
    let neutral = Plane::new(Frame::WORLD);
    let faces = side(b);
    assert_eq!(faces.len(), 1);
    with_cx(|cx| {
        scx_offset::draft_faces(
            b,
            &faces,
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
    .map(|d| d.body)
}

/// The frustum the side leans in to, `rho <= 10 - z k` (`k = tan 3 deg`), under the top
/// `z = 50 + rho sin(theta) t` (`t = tan 10 deg`): over each `theta`, the height is the top
/// out to `rho* = (10 - 50 k) / (1 + k t sin(theta))` and the frustum's beyond, so
/// `int rho h drho` is `50 rho*^2 / 2 + t sin(theta) rho*^3 / 3 + [5 rho^2 - rho^3 / 3] / k`
/// from `rho*` to 10, exactly; the turn is summed by the trapezoid rule, exact to rounding
/// for a smooth periodic integrand at 4096 points.
fn tilted_frustum(k: f64, t: f64) -> f64 {
    let n = 4096;
    let mut sum = 0.0;
    for i in 0..n {
        let s = fmath::sin(2.0 * PI * f64::from(i) / f64::from(n));
        let r = (10.0 - 50.0 * k) / (1.0 + k * t * s);
        let under = 50.0 * r * r / 2.0 + t * s * r * r * r / 3.0;
        let cone = |x: f64| 5.0 * x * x - x * x * x / 3.0;
        sum += under + (cone(10.0) - cone(r)) / k;
    }
    sum * 2.0 * PI / f64::from(n)
}

/// `PF1748`: under the tilted top the side leaning in passes the cylinder notch whole (its
/// wall and floor lie beyond the new cone, proved over their boxes): the notch comes off and
/// the draft is the frustum under the top, its closed form above; the pin's 11950.363051616.
/// Leaning out the notch is not passed (it stays in the material) and the draft is refused
/// naming its wall, as the pin refuses it. A countersunk cone notch is refused either way:
/// leaning in its rim at the top reaches past the new side, so it is not passed whole, as
/// the pin refuses all four.
#[test]
fn a_notch_passed_whole_under_a_tilted_top_comes_off_and_the_rest_drafts() {
    let (k, t) = (fmath::tan(3.0 * DEG), fmath::tan(10.0 * DEG));
    let body = notched_under_a_top(10.0 * DEG, false);
    let got = draft(&body, 3.0 * DEG).unwrap();
    assert_eq!(class(&got), Class::Solid);
    let (v, want) = (vol(&got), tilted_frustum(k, t));
    assert!((v - want).abs() < 1e-9 * want, "{v} vs {want}");
    assert!(
        (v - 11_950.363_051_616).abs() < 1e-6 * want,
        "{v} vs the pin's"
    );
    let refused = |b: &Brep, angle: f64, case: &str| match draft(b, angle) {
        Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Draft(
            DraftRefusal::MissesWall { .. },
        )))) => {}
        other => panic!("{case}: {:?}", other.map(|b| vol(&b))),
    };
    refused(&body, -3.0 * DEG, "cylinder notch, leaning out");
    let cone = notched_under_a_top(10.0 * DEG, true);
    for angle in [3.0 * DEG, -3.0 * DEG] {
        refused(&cone, angle, &format!("cone notch {angle}"));
    }
    let cone = notched_under_a_top(0.0, true);
    for angle in [3.0 * DEG, -3.0 * DEG] {
        refused(&cone, angle, &format!("cone notch, level top {angle}"));
    }
}

/// The public draft spends one balance (t2 1221zzOK): the notch's side drafted 3 degrees in
/// under the tilted top, through [`scx_offset::draft_faces`] with a budget of `limit` units.
/// With room it is made, 3 faces, charging 56 (the scan's proofs 3, the round wall's 4 edges
/// read for a tip at its cap 4, the rest 2, 8 to tell that the round notch beside the side rests
/// on no edge, row PF11200, 4 for the notch's edges, 1 for a vertex merged, 12 for the edges looked at to tell whether two
/// faces are smooth, row PF10106, 18 for the flats beside the notch, which are noted as it comes off and
/// read on the drafted body, row PF13934, and 4 the redraft's
/// checks read, which it left out of its work before, row PF10953). A grant of just that is enough. With any less it
/// stops [`OffsetError::Exhausted`] at the first stage past the limit, never reported as a
/// refusal nor carried on into another route: before, the redraft ran on a spent budget, its
/// exhaustion wrapped in a defect, and the fallback refused `MissesWall` having charged 9.
#[test]
fn a_draft_stops_exhausted_at_its_budget() {
    let body = notched_under_a_top(10.0 * DEG, false);
    let (neutral, faces, doc) = (Plane::new(Frame::WORLD), side(&body), Document::default());
    let run = |limit: u64| {
        let mut own = PlainCx::with_budget(limit);
        let made = scx_offset::draft_faces(
            &body,
            &faces,
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(3.0 * DEG),
            &mut own.cx(&doc),
        )
        .map(|d| d.body.faces().len());
        (made, own.charged())
    };
    // Four of the units are the notch's edges, walked by the deletion to see that the round wall, the
    // notch's floor and the tilted top are no cut round a rim. One is the vertex the deletion merges
    // into another (#652).
    for limit in [56, 134_217_728] {
        let (made, charged) = run(limit);
        assert!(
            matches!(made, Ok(3)) && charged == 56,
            "{limit}: {made:?}, {charged}"
        );
    }
    // (a stage asks for its units before the work, up to 5 at once: the refused ones are told too)
    for limit in 3..56 {
        let (made, charged) = run(limit);
        assert!(
            matches!(made, Err(OffsetError::Exhausted)) && charged <= limit + 5,
            "{limit}: {made:?}, {charged}"
        );
    }
}

/// The face of `b` on the plane `x = 20`.
fn plus_x(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().as_vec().x.abs() > 1.0 - 1e-12
                    && (p.frame().origin().x - 20.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// `b`'s face on `x = 20` drafted `angle` inward about the top (`z = 20`), pulled down.
fn drafted_in_from_the_top(b: &Brep, angle: f64) -> Result<Brep, OffsetError> {
    let neutral = Plane::new(Frame::new(Point3::new(0.0, 0.0, 20.0), Vec3::Z, Vec3::X).unwrap());
    let pull = UnitVec3::checked(Vec3::new(0.0, 0.0, -1.0)).unwrap();
    with_cx(|cx| {
        scx_offset::draft_faces(
            b,
            &[plus_x(b)],
            &neutral,
            pull,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
    .map(|d| d.body)
}

/// solidcraft#33411 (pin #33473): a 20 mm cube with a 1.5 chamfer on its bottom +X edge, the
/// +X face drafted inward about the top. Past `atan(1.5 / 20)` (4.289 degrees) the drafted
/// plane passes the whole chamfer, which goes: a wedge of 6 faces, 12 edges and 8 vertices,
/// `8000 - 20 (20 tan a) 20 / 2`. At 4.5 degrees every vertex of the chamfer is beyond the
/// plane but its box's corner (18.5, y, 1.5) is not, so the pass is proved vertex by vertex.
/// The cube is made two ways: a chamfered profile extruded (the pin's case of a face with a
/// tight domain) and a block chamfered. At 4 degrees the chamfer stays (7 faces).
#[test]
fn a_draft_past_a_bottom_chamfer_swallows_it() {
    use scx_blend::{BlendAsk, Chamfer, Size, blend};
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;

    let doc = Document::default();
    let pts = [
        (0.0, 0.0),
        (18.5, 0.0),
        (20.0, 1.5),
        (20.0, 20.0),
        (0.0, 20.0),
    ];
    let segs = (0..5)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 5]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the profile's plane is xz (its y along z), extruded from y = 0 to 20
    let xz = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let extruded = scx_make::extrude(
        &region,
        &xz,
        scx_make::Span::new(mm(-20.0), mm(0.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let block = with_cx(|cx| {
        scx_make::block(&Frame::WORLD, [mm(20.0), mm(20.0), mm(20.0)], cx)
            .unwrap()
            .body
    });
    let bottom = block
        .edges()
        .find(|e| {
            let [a, b] = [e.start().point(), e.end().point()];
            [a, b]
                .iter()
                .all(|p| (p.x - 20.0).abs() < 1e-9 && p.z.abs() < 1e-9)
        })
        .unwrap()
        .id();
    let chamfered = with_cx(|cx| {
        blend(
            &block,
            &[BlendAsk {
                edges: vec![bottom],
                size: Size::Chamfer(Chamfer::Equal(mm(1.5))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    });
    let mut failures = Vec::new();
    for (what, body, deg) in [
        ("extruded", &extruded, 25.0),
        ("chamfered", &chamfered, 4.5),
        ("chamfered", &chamfered, 25.0),
        ("chamfered", &chamfered, 4.0),
    ] {
        assert_eq!(body.faces().count(), 7, "{what}");
        let got = match drafted_in_from_the_top(body, deg * DEG) {
            Ok(b) => b,
            Err(e) => {
                failures.push(format!("{what} {deg}: {e:?}"));
                continue;
            }
        };
        let counts = [
            got.faces().count(),
            got.edges().count(),
            got.vertices().count(),
        ];
        let class = class(&got);
        if deg == 4.0 {
            if counts[0] != 7 || class != Class::Solid {
                failures.push(format!("{what} {deg}: {counts:?} {class:?}, not 7 faces"));
            }
            continue;
        }
        let want = 8000.0 - 0.5 * 20.0 * (20.0 * fmath::tan(deg * DEG)) * 20.0;
        let v = vol(&got);
        if counts != [6, 12, 8] || class != Class::Solid || (v - want).abs() > 1e-9 * want {
            failures.push(format!(
                "{what} {deg}: {counts:?} {class:?}, volume {v}, not {want}"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// solidcraft#33729 (pin #33990): the block 20 x 20 x 10 with a boss r 4 standing on its side
/// x = 20, along x out to x = 23 about (y, z) = (10, 5), the side drafted by `a` about z = 0
/// (pulled up). Drafted, the side is the plane x = 20 - z tan a (positive `a` leans it in), so
/// the block is 4000 - 1000 tan a, and the boss runs from its end to the side's new plane:
/// over its disc, 23 - (20 - z tan a), 16 pi (3 + 5 tan a) (the disc's centroid at z = 5).
/// The removed wedge is 20 x 10^2 tan a / 2. The boss's length over the disc (z from 1 to 9)
/// is 3 + z tan a, positive at every angle here, -10 degrees too (3 - 9 tan 10 > 0), where
/// the side leans out past x = 20 and adds the wedge instead. Leaning in, the boss lies
/// wholly beyond the side's new plane, as a notch the draft passes would, but it stands out
/// of the side (their edge is concave), so it stays: 8 faces, one clean solid.
#[test]
fn a_boss_on_a_drafted_side_stays_and_runs_on_to_the_side() {
    let d = Document::default();
    let block = scx_make::block(
        &Frame::WORLD,
        [20.0, 20.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let axis = Frame::new(Point3::new(20.0, 10.0, 5.0), Vec3::X, Vec3::Y).unwrap();
    let boss = scx_make::cylinder(&axis, mm(4.0), mm(3.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let side = plus_x(&body);
    for degrees in [10.0_f64, 20.0, 30.0, -10.0] {
        let angle = degrees * DEG;
        let got = with_cx(|cx| {
            scx_offset::draft_faces(
                &body,
                &[side],
                &Plane::new(Frame::WORLD),
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(angle),
                cx,
            )
        })
        .unwrap_or_else(|e| panic!("{degrees}: {e:?}"))
        .body;
        let t = fmath::tan(angle);
        let want = 4000.0 - 1000.0 * t + 16.0 * PI * (3.0 + 5.0 * t);
        let v = vol(&got);
        assert!((v - want).abs() < 1e-9 * want, "{degrees}: {v} vs {want}");
        assert_eq!(got.faces().len(), 8, "{degrees}: the boss is kept");
        let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{degrees}: {report:?}"
        );
    }
}
