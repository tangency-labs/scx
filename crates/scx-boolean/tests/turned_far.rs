// Written for solidcorex. Apache-2.0.
//! Two solids whose walls touch at a point where their section crosses itself, turned in space
//! and up to 1e5 mm out. Stored there the walls stand a rounding of their coordinates off the
//! touch, and the body is the one built beside the origin (rows PF9843, PF9839).
//!
//! - A ball of radius `R` and a post of `R / 2` through its centre (Viviani): the common part is
//!   `R^3 (2 pi / 3 - 8 / 9)`. A cut of them builds where they stand off the touch by no more than
//!   the ball's radius rounds; past that it is refused by name (rows PF10301, PF10309).
//! - Two bars of radius `r` whose axes cross square: `16 r^3 / 3` (Steinmetz).
//!
//! And a post and a cone whose axes stand less than the resolution apart (row PF10961).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, Tool, boolean, split_faces,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_check::{Finding, Findings};
use scx_curve::Curve;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

/// A place turned by a 3-4-5 and a 5-12-13 angle, or upright.
fn place(turned: bool, far: f64) -> Frame {
    let o = Point3::new(far, -0.7 * far, 0.3 * far);
    let (x, z) = if turned {
        (
            Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0),
            Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0),
        )
    } else {
        (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0))
    };
    Frame::from_axes(o, x, z).unwrap()
}

fn frame(at: &Frame, [ox, oy, oz]: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    let o = at.to_world(Point3::new(ox, oy, oz));
    Frame::new(o, at.dir_to_world(z), at.dir_to_world(x)).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `a op b` at the volume `want`: the body, what the operation says of it and the Full check's
/// answer.
fn result(
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    want: f64,
    what: &str,
) -> (Brep, Vec<Warning>, Findings) {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let body = done.body;
    let volume = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "{what}: {volume} for {want}"
    );
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    (body, done.report.warnings, found)
}

/// `a op b` at the volume `want`, which the operation does not say touches itself, and what the
/// Full check leaves of it.
fn built(pair: [&Brep; 2], op: BooleanOp, proofs: Proofs, want: f64, what: &str) -> String {
    let (_, said, found) = result(pair, op, proofs, want, what);
    let touch = |w: &Warning| matches!(w.kind, WarningKind::Pinched { .. });
    assert!(!said.iter().any(touch), "{what}: {said:?}");
    let mut left: Vec<String> = found.list.iter().map(|f| format!("{f:?}")).collect();
    left.extend(found.undecided.iter().map(|f| format!("undecided {f:?}")));
    left.join("; ")
}

/// The cut of `a` by `b` at the volume `want` touches itself at `touch`: the operation warns of
/// that and of nothing else, and the Full check finds it at the same vertex and nothing else.
fn pinched(pair: [&Brep; 2], proofs: Proofs, want: f64, touch: Point3, what: &str) {
    let (body, said, found) = result(pair, BooleanOp::Subtract, proofs, want, what);
    let [
        Warning {
            entity: Entity::Vertex(v),
            kind: WarningKind::Pinched { .. },
        },
    ] = said[..]
    else {
        panic!("{what}: {said:?}");
    };
    let off = (body.vertex(v).unwrap().point() - touch).length();
    assert!(off <= 1e-5, "{what}: {off} off the touch");
    let list = &found.list;
    assert!(
        matches!(list[..], [Finding::VertexNotManifold { vertex, .. }] if vertex == v),
        "{what}: {list:?}"
    );
    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
}

/// Whether `a op b` is refused as a pair of walls whose section is not resolved.
fn unresolved([a, b]: [&Brep; 2], op: BooleanOp, proofs: Proofs) -> bool {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    matches!(
        boolean(a, b, op, &mut cx),
        Err(BooleanError::Unsupported(
            BooleanUnsupported::SsiPair { .. }
        ))
    )
}

/// What the Full check leaves open of a body it has nothing against: each item's kind and faces,
/// after `what`.
fn left_open(left: &str, what: &str) -> Vec<String> {
    left.split("; ")
        .filter(|f| !f.is_empty())
        .map(|f| {
            let item = f.strip_prefix("undecided ");
            let item = item.unwrap_or_else(|| panic!("{what}: {left}"));
            let faces: Vec<&str> = item.split(", ").take(2).collect();
            format!("{what}: {}", faces.join(", "))
        })
        .collect()
}

/// Common parts and joins everywhere, and the cut where the pair as stored stands no farther off
/// the touch than the ball's radius rounds, 3.6e-14: it stands 3e-16 off beside the origin, 8e-15 at
/// `1e3` and 3.5e-12 at `1e5`, where the cut is refused.
#[test]
fn a_ball_and_a_post_through_its_centre_build_turned_and_far_out() {
    let doc = Document::default();
    let common = 1000.0 * (2.0 * PI / 3.0 - 8.0 / 9.0);
    let (ball_v, post_v) = (4000.0 * PI / 3.0, 750.0 * PI);
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let mut open = Vec::new();
    for far in [0.0, 1e3, 1e5] {
        let at = place(true, far);
        let ball = made::sphere(&frame(&at, [0.0; 3], z, x), mm(10.0), &doc);
        let post = made::cylinder(
            &frame(&at, [5.0, 0.0, -15.0], z, x),
            mm(5.0),
            mm(30.0),
            &doc,
        );
        let pair = [&ball.unwrap().body, &post.unwrap().body];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (op, want) in [
                (BooleanOp::Intersect, common),
                (BooleanOp::Subtract, ball_v - common),
                (BooleanOp::Union, ball_v + post_v - common),
            ] {
                let what = format!("{op:?} {proofs:?} at {far}");
                if op == BooleanOp::Subtract && far > 1e3 {
                    assert!(unresolved(pair, op, proofs), "{what}");
                    continue;
                }
                // What is left of the ball touches itself where the post touched it.
                if op == BooleanOp::Subtract {
                    let touch = at.to_world(Point3::new(10.0, 0.0, 0.0));
                    pinched(pair, proofs, want, touch, &what);
                } else {
                    open.extend(left_open(&built(pair, op, proofs, want, &what), &what));
                }
            }
        }
    }
    // Owed to the check (row PF10309): whether these faces cross beside the touch.
    let owed = [
        "Union Prove at 100000: SsiRefused { a: FaceId(4), b: FaceId(5)",
        "Union Prove at 100000: SsiRefused { a: FaceId(4), b: FaceId(6)",
    ];
    assert_eq!(open, owed);
}

/// A ball of 10 m and one of 10 mm, each with a post of half its radius, made at the origin and
/// then moved: three turns that round the post's axis off the touch (row PF10216). The ball of 10 m
/// and its post have their seams on the far side from the touch. With the ball's through it the walls
/// cross it farther from there than the tolerance, and nothing is built (row PF10462).
#[test]
fn a_ball_and_a_post_moved_after_they_are_made_build() {
    let doc = Document::default();
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let o = Point3::new(0.0, 0.0, 0.0);
    let moves = [
        (
            "askew",
            Affine::from_axes(
                Vec3::new(0.6, 0.8, 0.0),
                Vec3::new(-0.224, 0.168, 0.96),
                Vec3::new(0.768, -0.576, 0.28),
                o,
            ),
        ),
        (
            "30 degrees",
            Affine::rotation(o, z, 30f64.to_radians()).unwrap(),
        ),
        ("1.7e-9", Affine::rotation(o, z, 1.7e-9).unwrap()),
    ];
    let mut open = Vec::new();
    for big in [1e4, 10.0] {
        let r = big / 2.0;
        let seam = if big > 10.0 { -x } else { x };
        let ball = |seam: Vec3| {
            let at = Frame::new(o, z, seam).unwrap();
            made::sphere(&at, mm(big), &doc).unwrap().body
        };
        let foot = Frame::new(Point3::new(r, 0.0, -1.5 * big), z, seam).unwrap();
        let post = made::cylinder(&foot, mm(r), mm(3.0 * big), &doc);
        let bodies = [ball(seam), post.unwrap().body, ball(x)];
        let cube = big * big * big;
        let common = cube * (2.0 * PI / 3.0 - 8.0 / 9.0);
        let (ball_v, post_v) = (4.0 * PI / 3.0 * cube, 0.75 * PI * cube);
        for (name, by) in &moves {
            let [a, b, through] = bodies.each_ref().map(|body| {
                let mut draft = body.edit();
                draft.transform(by, &doc).unwrap();
                draft.finish(&doc).unwrap().0
            });
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (op, want) in [
                    (BooleanOp::Intersect, common),
                    (BooleanOp::Subtract, ball_v - common),
                    (BooleanOp::Union, ball_v + post_v - common),
                ] {
                    let what = format!("{big}, {name}: {op:?} {proofs:?}");
                    if big > 10.0 {
                        assert!(unresolved([&through, &b], op, proofs), "{what}");
                    }
                    if op == BooleanOp::Subtract && big > 10.0 {
                        assert!(unresolved([&a, &b], op, proofs), "{what}");
                        continue;
                    }
                    if op == BooleanOp::Subtract {
                        let touch = by.apply(Point3::new(big, 0.0, 0.0));
                        pinched([&a, &b], proofs, want, touch, &what);
                        continue;
                    }
                    let left = built([&a, &b], op, proofs, want, &what);
                    open.extend(left_open(&left, &what));
                }
            }
        }
    }
    assert_eq!(open, [""; 0]);
}

/// The second bar's seam at every side of it, on the nodes (0 and 180) among them.
#[test]
fn two_crossing_bars_build_turned_and_far_out_wherever_the_seam_is() {
    let doc = Document::default();
    let common = 2000.0 / 3.0;
    let bar = 500.0 * PI;
    for (turned, far) in [(true, 0.0), (true, 1e5), (false, 1e5)] {
        let at = place(turned, far);
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let one = made::cylinder(
            &frame(&at, [0.0, 0.0, -10.0], z, x),
            mm(5.0),
            mm(20.0),
            &doc,
        );
        let one = one.unwrap().body;
        for seam in [y, -y, z, y * 0.8 + z * 0.6] {
            let two = made::cylinder(
                &frame(&at, [-10.0, 0.0, 0.0], x, seam),
                mm(5.0),
                mm(20.0),
                &doc,
            );
            let two = two.unwrap().body;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (op, want) in [
                    (BooleanOp::Intersect, common),
                    (BooleanOp::Union, 2.0 * bar - common),
                ] {
                    let what =
                        format!("{op:?} {proofs:?}, seam {seam:?}, turned {turned}, at {far}");
                    assert_eq!(built([&one, &two], op, proofs, want, &what), "", "{what}");
                }
            }
        }
    }
}

/// Bars of 50, turned and `1e5` out, less one another: at one node the real section of the walls as
/// stored runs inside both faces of the cut, 2e-5 from the ellipses. Cut along those, the check
/// found the faces cross. A cut takes the walls' own branches, and is not told so.
#[test]
fn a_cut_of_large_bars_far_out_is_not_told_its_faces_cross() {
    let doc = Document::default();
    let at = place(true, 1e5);
    let (r, long) = (50.0, 200.0);
    let dir = |deg: f64| {
        let (sin, cos) = fmath::sin_cos(deg.to_radians());
        (cos, sin)
    };
    for lean in [90.0, 60.0_f64] {
        let (c, s) = dir(lean);
        let (x, y) = dir(37.0);
        let one = made::cylinder(
            &frame(
                &at,
                [0.0, 0.0, -0.5 * long],
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(x, y, 0.0),
            ),
            mm(r),
            mm(long),
            &doc,
        );
        let one = one.unwrap().body;
        for seam in [53.0, 90.5] {
            let (x, y) = dir(seam);
            let two = made::cylinder(
                &frame(
                    &at,
                    [-0.5 * long * s, 0.0, -0.5 * long * c],
                    Vec3::new(s, 0.0, c),
                    Vec3::new(-y * c, x, y * s),
                ),
                mm(r),
                mm(long),
                &doc,
            );
            let two = two.unwrap().body;
            let want = PI * r * r * long - 16.0 * r * r * r / (3.0 * s);
            let what = format!("lean {lean}, seam {seam}");
            let left = built(
                [&one, &two],
                BooleanOp::Subtract,
                Proofs::Prove,
                want,
                &what,
            );
            assert!(
                !left.split("; ").any(|f| f.starts_with("FacesCross")),
                "{what}: {left}"
            );
        }
    }
}

/// A ball and a post `2e-10` off their touch along x, and two bars `1.5e-11` off, `1e5` up z: within the
/// coordinates' rounding, so read as touching. The edges of the section say what is proved of
/// them, that they lie so near both walls, and never that the true section is there.
#[test]
fn an_edge_read_as_touching_far_out_claims_the_two_walls_alone() {
    let (doc, stop) = (Document::default(), Stop::new());
    let at = place(false, 0.0);
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let (gap, slight, high) = (2e-10, 1.5e-11, 1e5);
    let cylinder = |o: [f64; 3], axis: Vec3, long: f64| {
        let f = frame(&at, o, axis, x);
        made::cylinder(&f, mm(5.0), mm(long), &doc).unwrap().body
    };
    // The ball's and the post's seams are on the far side from the touch.
    let ball = made::sphere(&frame(&at, [0.0, 0.0, high], z, -x), mm(10.0), &doc);
    let foot = frame(&at, [5.0 + gap, 0.0, high - 15.0], z, -x);
    let post = made::cylinder(&foot, mm(5.0), mm(30.0), &doc);
    let post = post.unwrap().body;
    let pairs = [
        ("ball and post", ball.unwrap().body, post),
        (
            "bars",
            cylinder([0.0, 0.0, high - 10.0], z, 20.0),
            cylinder([slight, -10.0, high], y, 20.0),
        ),
    ];
    for (what, a, b) in &pairs {
        let gap = if *what == "bars" { slight } else { gap };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(a, b, BooleanOp::Intersect, &mut cx).unwrap().body;
            let mut stated = 0;
            for e in body.edges() {
                let Some(record) = e.accuracy() else {
                    continue;
                };
                if let Basis::Certified(c) = &record.basis {
                    let said = format!("{what} {proofs:?}: {:?} {c:?}", e.id());
                    assert_ne!(c.claim, Claim::CurveToIntersection, "{said}");
                    if c.claim == Claim::CurveOnSurfaces {
                        assert!(c.bound.mm() >= 0.99 * gap, "{said}");
                        stated += 1;
                    }
                }
            }
            assert!(stated >= 2, "{what} {proofs:?}: {stated} edges state it");
        }
    }
}

/// A post that comes out through the ball's wall by `1.5e-9`, and one that stays `1.5e-9` inside it,
/// and so by `4e-12`, whose section opens by 0.9 of the tolerance, beside the origin and `1e5` up
/// z. The stored numbers hold that gap; the walls are proved to touch within the tolerance, and the
/// common part is built as touching. By hand, moving the post by `g` changes it by `g` times the
/// integral of `2 sqrt(R^2 - rho^2) cos psi` round its circle, `-(16 / 3) r sqrt(r (R - r)) g`:
/// 2.0e-7 of 1205.5. The body is within what its edges state of that: their distance from the
/// walls times the walls' area.
#[test]
fn a_real_gap_read_as_a_touch_is_within_what_the_edges_state() {
    let (doc, stop) = (Document::default(), Stop::new());
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let gaps = [1.5e-9, -1.5e-9, 4e-12, -4e-12];
    let mut open = Vec::new();
    for (up, gap) in [0.0, 1e5].into_iter().flat_map(|up| gaps.map(|g| (up, g))) {
        let at = Frame::from_axes(Point3::new(0.0, 0.0, up), x, z).unwrap();
        // The ball's and the post's seams are on the far side from the touch.
        let ball = made::sphere(&frame(&at, [0.0; 3], z, -x), mm(10.0), &doc);
        let ball = ball.unwrap().body;
        let foot = frame(&at, [5.0 + gap, 0.0, -15.0], z, -x);
        let post = made::cylinder(&foot, mm(5.0), mm(30.0), &doc);
        let post = post.unwrap().body;
        let want = 1000.0 * (2.0 * PI / 3.0 - 8.0 / 9.0) - 400.0 / 3.0 * gap;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{gap} at {up} {proofs:?}");
            let left = built([&ball, &post], BooleanOp::Intersect, proofs, want, &what);
            open.extend(left_open(&left, &what));
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(&ball, &post, BooleanOp::Intersect, &mut cx);
            let body = body.unwrap().body;
            let mut stated = 0.0_f64;
            for e in body.edges() {
                if let Some(Basis::Certified(c)) = e.accuracy().map(|r| &r.basis)
                    && c.claim == Claim::CurveOnSurfaces
                {
                    assert!(c.bound.mm() >= 0.99 * gap.abs(), "{what}: {c:?}");
                    stated = stated.max(c.bound.mm());
                }
            }
            assert!(stated > 0.0, "{what}: no edge states it");
            let volume = scx_mass::volume(
                &body,
                RelAccuracy::new(1e-11).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let volume = volume.unwrap().value;
            // The ball's caps and the post's wall together are under 700; the volume is told to 1e-11.
            assert!(
                (volume - want).abs() <= 700.0 * stated + 1e-11 * want,
                "{what}: {volume} for {want}, {stated} stated"
            );
        }
    }
    assert_eq!(open, [""; 0]);
}

/// The same ball and post `5e-10` off their touch beside the origin, far more than the radii round,
/// each cut down to a block about the touch. Through the ball's wall the post leaves two pieces of
/// it, a clean body; read as touching, it would be reported pinched at a point its faces do not
/// share. Short of the wall it leaves one piece, joined by a wall `5e-10` thick: thinner than the
/// resolution, so refused by name. That reverses what was held here before PF10296, a clean body of
/// one piece; the gap is still not read as a touch, which would be built and reported pinched. The
/// volume is integrated from the two walls' formulas.
#[test]
fn a_cut_does_not_read_a_gap_the_stored_numbers_hold_as_a_touch() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let at = place(false, 0.0);
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let ball = made::sphere(&frame(&at, [0.0; 3], z, x), mm(10.0), &doc);
    let block = made::block(
        &frame(&at, [8.0, -1.0, -1.0], z, x),
        [4.0, 2.0, 2.0].map(mm),
        &doc,
    );
    let (ball, block) = (ball.unwrap().body, block.unwrap().body);
    for gap in [5e-10, -5e-10] {
        let foot = frame(&at, [5.0 + gap, 0.0, -15.0], z, x);
        let post = made::cylinder(&foot, mm(5.0), mm(30.0), &doc).unwrap().body;
        let part = |whole: &Brep| {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            boolean(whole, &block, BooleanOp::Intersect, &mut cx)
                .unwrap()
                .body
        };
        let (one, two) = (part(&ball), part(&post));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{gap} {proofs:?}");
            if gap > 0.0 {
                let want = 0.033_854_425_645_6;
                let left = built([&one, &two], BooleanOp::Subtract, proofs, want, &what);
                assert_eq!(left, "", "{what}");
                continue;
            }
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&one, &two, BooleanOp::Subtract, &mut cx).map(|_| ());
            let thin = BooleanRefusal::ThinnerThanResolution {
                faces: [FaceId::from_raw(1), FaceId::from_raw(3)],
            };
            assert_eq!(got, Err(BooleanError::Refused(thin)), "{what}");
        }
    }
}

/// A ball and a post off their touch, cut to blocks one of whose sides runs through the touch, or
/// that end above it. Read as touching there the side's edges were cut away from where the walls
/// cross them, or a touch was told that neither face has: these are asked for as stored, and are
/// the clean bodies they were (`read_touch`). The volumes are integrated from the walls' formulas.
#[test]
fn a_block_with_a_side_through_the_touch_or_clear_of_it_is_cut_as_stored() {
    let (doc, stop) = (Document::default(), Stop::new());
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let through = [[0.0, 1.0], [-1.0, 1.0]];
    for (far, gap, [[y0, y1], [z0, z1]], common, join) in [
        (
            1e4,
            -3e-11,
            through,
            3.916_249_700_631_4,
            3.949_854_718_618_7,
        ),
        (
            0.0,
            1e-11,
            [[-1.0, 1.0], [2e-4, 8e-4]],
            0.002_359_756_503_199_9,
            0.002_379_969_875_512,
        ),
    ] {
        let at = place(true, far);
        let ball = made::sphere(&frame(&at, [0.0; 3], z, x), mm(10.0), &doc);
        let ball = ball.unwrap().body;
        let foot = frame(&at, [5.0 + gap, 0.0, -15.0], z, x);
        let post = made::cylinder(&foot, mm(5.0), mm(30.0), &doc).unwrap().body;
        let block = made::block(
            &frame(&at, [8.0, y0, z0], z, x),
            [4.0, y1 - y0, z1 - z0].map(mm),
            &doc,
        );
        let block = block.unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let part = |whole: &Brep| {
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(whole, &block, BooleanOp::Intersect, &mut cx);
                done.unwrap().body
            };
            let pair = [&part(&ball), &part(&post)];
            for (op, want) in [(BooleanOp::Intersect, common), (BooleanOp::Union, join)] {
                let what = format!("{gap} {op:?} {proofs:?}");
                assert_eq!(built(pair, op, proofs, want, &what), "", "{what}");
            }
        }
    }
}

/// PF10961 (PR #1071): what a post of radius 10 whose axis stands `d` off a cone's shares with it,
/// and what the cone leaves of it: near and 1e5 out, upright and turned, and 2^28 and 2^31 up
/// their axes, where the places' own spacing, up to 4.8e-7, says nothing of how far the axes stand
/// apart. Their walls cross in a ring that rises and falls by `d` times the cone's slope; up to
/// the resolution it is built as a circle, and its edge states how far that stands off the walls.
/// The common volume is `V0 - pi r s d^2 / 2` for the slope `s` in height per radius, the rest of
/// order `d^4`.
#[test]
fn a_post_beside_a_cones_axis_states_how_far_its_rim_stands_off() {
    let doc = Document::default();
    let v0 = PI * (100.0 * 16.25 + 0.25 * (100.0 + 92.5 + 9.25 * 9.25));
    let high = |e: u32| {
        let o = Point3::new(0.0, 0.0, f64::from(1_u32 << e));
        Frame::from_axes(o, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap()
    };
    // each place, whether the post is moved along the seams or square to them, how far apart the
    // numbers square to the axis are, and 32 of those along it
    for (name, at, seam, slack, up) in [
        ("near", place(false, 0.0), false, 1e-13, 0.0),
        ("near turned", place(true, 0.0), true, 1e-13, 0.0),
        ("far", place(false, 1e5), false, 1e-10, 0.0),
        ("far turned", place(true, 1e5), true, 1e-10, 0.0),
        ("high", high(28), true, 1e-13, 2e-6),
        ("higher", high(31), false, 1e-13, 1.6e-5),
    ] {
        let axes = |o: [f64; 3]| {
            let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            frame(&at, o, z, x)
        };
        // The cone reaches below the post's bottom: their flats are not in one plane.
        let cone = made::cone(
            &axes([0.0, 0.0, -1.0]),
            [mm(27.25), mm(9.25)],
            mm(18.0),
            &doc,
        );
        let cone = cone.unwrap().body;
        for d in [0.0, 1e-7, 4e-6, 7e-6, 9e-6] {
            let (dx, dy) = if seam { (d, 0.0) } else { (0.0, d) };
            let post = made::cylinder(&axes([dx, dy, 0.0]), mm(10.0), mm(17.0), &doc);
            let post = post.unwrap().body;
            let common = v0 - 5.0 * PI * d * d;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (op, want) in [
                    (BooleanOp::Intersect, common),
                    (BooleanOp::Subtract, 1700.0 * PI - common),
                ] {
                    let what = format!("{name} {d:e} {op:?} {proofs:?}");
                    let (body, _, found) = result([&post, &cone], op, proofs, want, &what);
                    assert!(found.is_clean(), "{what}: {found:?}");
                    let rims: Vec<_> = (body.edges())
                        .filter(|e| {
                            let on = |cone: bool| {
                                e.fins()
                                    .any(|f| match body.face(f.face).unwrap().surface() {
                                        Surface::Cone(_) => cone,
                                        Surface::Cylinder(_) => !cone,
                                        _ => false,
                                    })
                            };
                            on(true) && on(false)
                        })
                        .collect();
                    assert!(!rims.is_empty(), "{what}");
                    for e in rims {
                        let EdgeShape::Curve {
                            curve: Curve::Circle(k),
                            ..
                        } = e.shape()
                        else {
                            panic!("{what}: a rim that is no circle")
                        };
                        // read from its centre: a point's own place is rounded far out
                        let (c, r) = (at.to_local(k.frame().origin()), k.radius().mm());
                        let mut off = 0.0_f64;
                        for i in 0..64 {
                            let t = 2.0 * PI * f64::from(i) / 64.0;
                            let (x, y) = (c.x + r * fmath::cos(t), c.y + r * fmath::sin(t));
                            let wall = fmath::hypot(x - dx, y - dy) - 10.0;
                            let slope = fmath::hypot(x, y) + c.z - 26.25;
                            off = off.max(wall.abs()).max(slope.abs() * 0.5_f64.sqrt());
                        }
                        let said = e.accuracy().map_or(0.0, |a| a.acc.length().mm());
                        assert!(off <= said + slack, "{what}: {off:e} off, {said:e} stated");
                        assert!(off >= 0.7 * d - slack, "{what}: {off:e} off");
                        // the build adds the spacing of its places, 32 of them
                        assert!(said <= 1e-5 + up, "{what}: {said:e} stated");
                    }
                }
            }
        }
    }
}

/// A slab with a rounded end, a round of radius `r` cut along its front's top edge up to where the end's corner of
/// radius `big` begins (PF12295): the round and the corner's wall touch the front at one place, the corner of both,
/// and meet nowhere else. Turned and far out, or large, the two stand a rounding off that touch, and the cut was
/// refused there. It takes `r^2 (1 - pi / 4)` for each mm of the slab, wherever the seams are.
#[test]
fn a_round_that_ends_on_a_rounded_corner_is_cut_turned_far_out_and_large() {
    let doc = Document::default();
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    for (scale, far) in [(1.0, 0.0), (1.0, 1e5), (1000.0, 0.0), (0.01, 1e3)] {
        let at = place(true, far);
        let mm = |v: f64| mm(v * scale);
        let f = |o: [f64; 3], z, x| frame(&at, o.map(|v| v * scale), z, x);
        for (big, r) in [(8.0, 5.0), (8.0, 2.0), (8.0, 7.99), (3.0, 2.0)] {
            for seam in [0.0, 0.6131, 1.9, -1.4, -0.25 * PI] {
                let toward = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
                let slab = made::block(&f([0.0; 3], z, x), [mm(50.0), mm(50.0), mm(30.0)], &doc);
                let post = made::cylinder(&f([50.0, big, 0.0], z, toward), mm(big), mm(30.0), &doc);
                let (slab, post) = (slab.unwrap().body, post.unwrap().body);
                let low = [-1.0, -1.0, 30.0 - r];
                let edge = made::block(&f(low, z, x), [mm(51.0), mm(1.0 + r), mm(r + 1.0)], &doc);
                let bar = made::cylinder(&f([-2.0, r, 30.0 - r], x, y), mm(r), mm(60.0), &doc);
                let (edge, bar) = (edge.unwrap().body, bar.unwrap().body);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{big} {r} at {scale}, {far}, seam {seam}, {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let body = boolean(&slab, &post, BooleanOp::Union, &mut cx)
                        .unwrap()
                        .body;
                    let tool = boolean(&edge, &bar, BooleanOp::Subtract, &mut cx)
                        .unwrap()
                        .body;
                    let whole = 50.0 * 50.0 * 30.0 + PI * big * big / 2.0 * 30.0;
                    let want = (whole - r * r * (1.0 - PI / 4.0) * 50.0) * (scale * scale * scale);
                    let left = built([&body, &tool], BooleanOp::Subtract, proofs, want, &what);
                    assert!(left.is_empty(), "{what}: {left}");
                }
            }
        }
    }
}

/// A post of 9 and a bar of 4 that touches its wall from inside, 1e5 out, the numbers a few last places off the
/// touch: each wall whole or divided into two faces through the touch (PF12295). The post less the bar is cut along
/// the walls as stored, touches itself in that one point and is told so. Read as touching, its faces crossed there.
/// The post less all but the bar is their common part. Its walls are read as touching, and it is pinched nowhere.
#[test]
fn a_post_and_a_bar_whose_walls_are_divided_through_their_touch_are_cut() {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = (Settings::new())
        .with_proofs(Proofs::Sample)
        .with_budget(1_000_000);
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let (big, r) = (9.0, 4.0);
    // The common part: over each height of the bar a strip of the post, `y = far - 5 + 4 sin t`.
    let n = 4000;
    let step = PI / f64::from(n);
    let strip = |i: i32, gap: f64| {
        let (s, c) = fmath::sin_cos((f64::from(i) + 0.5) * step - 0.5 * PI);
        let across = r * s - (big - r) - gap;
        4.0 * ((big - across) * (big + across)).max(0.0).sqrt() * (r * c) * (r * c)
    };
    let mut wrong = Vec::new();
    let measured = |body: &Brep, want: f64, what: &str| {
        let volume = scx_mass::volume(
            body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        );
        let volume = volume.unwrap().value;
        assert!(
            (volume - want).abs() <= 1e-9 * want,
            "{what}: {volume} for {want}"
        );
    };
    let last = 1.0 / 68_719_476_736.0;
    // Farther off, the bar a little inside the wall, and a gap the numbers do hold: stored walls each time.
    let cases = [
        (8.0 * last, true),
        (24.0 * last, false),
        (-8.0 * last, false),
        (1e-6, false),
    ];
    for (gap, every) in cases {
        let common = (0..n).map(|i| strip(i, gap)).sum::<f64>() * step;
        let want = PI * big * big * 34.0 - common;
        let place = |o: [f64; 3], z, x| Frame::new(Point3::from_array(o), z, x).unwrap();
        let post = made::cylinder(&place([0.0, 1e5, -17.0], z, x), mm(big), mm(34.0), &doc);
        let bar = place([-14.0, 1e5 - 5.0 - gap, 0.0], x, y);
        let bar = made::cylinder(&bar, mm(r), mm(28.0), &doc);
        let through = |normal: Vec3, along: Vec3| {
            Surface::Plane(Plane::new(place([0.0, 1e5, 0.0], normal, along)))
        };
        let split = |body: &Brep, by: &Surface| {
            let round = body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
            let round = round.unwrap().id();
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            split_faces(body, &[round], &[Tool::Surface(by)], &mut cx)
                .unwrap()
                .body
        };
        let (post, bar) = (post.unwrap().body, bar.unwrap().body);
        let (posts, bars) = (
            [split(&post, &through(z, x)), post],
            [split(&bar, &through(x, y)), bar],
        );
        for (i, a) in posts.iter().enumerate() {
            for (j, b) in bars.iter().enumerate() {
                let what = format!("{gap:e}, whole {i} {j}");
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let about = place([-12.0, 1e5 - 20.0, -18.0], z, x);
                let about = made::block(&about, [mm(24.0), mm(40.0), mm(36.0)], &doc).unwrap();
                let tool = boolean(&about.body, b, BooleanOp::Subtract, &mut cx).unwrap();
                let kept = boolean(a, &tool.body, BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}, the common part: {e:?}"));
                measured(&kept.body, common, &what);
                let found = scx_check::check(&kept.body, &mut cx, scx_check::Scope::Full).unwrap();
                if !(found.list.is_empty() && found.undecided.is_empty()) {
                    wrong.push(format!("{what}, the common part: {found:?}"));
                }
                if !every && [i, j] != [0, 0] {
                    continue;
                }
                let done = boolean(a, b, BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let touch = Point3::new(0.0, 1e5 - big, 0.0);
                let told = |w: &Warning| matches!(w.kind, WarningKind::Pinched { .. });
                assert!(done.report.warnings.iter().any(told), "{what}");
                measured(&done.body, want, &what);
                let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                let [Finding::VertexNotManifold { vertex, .. }] = found.list[..] else {
                    wrong.push(format!("{what}: {:?}", found.list));
                    continue;
                };
                let at = done.body.vertex(vertex).unwrap().point();
                assert!((at - touch).length() < 1e-5, "{what}: {at:?}");
                assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
