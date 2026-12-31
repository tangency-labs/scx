// Written for solidcorex. Apache-2.0.
//! An edge of one operand touching the inside of a face of the other at one point (PF3336,
//! tilt-review-1 F1).
//!
//! A block 20 x 20 x 10 and a cylinder of radius 2 and length 10, its axis along (1, 0, a)
//! from x 5, its end circle's lowest point on the block's top z = 10 (to within rounding, or
//! a hair under or over it): the cylinder rests on the top at that one point of its end rim
//! and leans up away from it. No pair of faces has a section there: the cap's plane meets the
//! top along a line that leaves the disc at the point, and the side wall's section with the
//! top ends at the rim. The point is held by stage 3 alone, the rim on one side, the top's
//! inside on the other.
//!
//! Before PF3336 the union came back as the two operands untouched, two shells meeting at a
//! point neither holds, which the Full check finds touching (`ShellsTouch`). The pin builds
//! the union as two solids sharing one vertex: the rim cut there and an isolated vertex inside
//! the top (9 faces, 16 edges, 11 vertices, check clean), as for a touch inside two faces
//! (BO25). scx now builds the same: the rim cut at the point and a lone vertex (a point loop on
//! a collapsed edge) in the top, Full clean. An exact contact removes nothing: the one warning
//! says where the two touch (`Pinched`, PF8581). The other operations keep one side (the block, the cylinder, nothing), as the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, Done, Mm, NoTrace, PlainCx, Proofs, Scratch, Settings, Warning, WarningKind,
};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

const R: f64 = 2.0;

fn top_block() -> Brep {
    wide_block(20.0)
}

/// A block `w` x `w` x 10, its top at z = 10.
fn wide_block(w: f64) -> Brep {
    block(
        &Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [w, w, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The cylinder leaning up at slope `a` from its end circle's lowest point, which stands at
/// `10 + lift` (`lift` 0 is the exact touch).
fn leaning(a: f64, lift: f64) -> Brep {
    leaning_long(a, lift, 10.0, 10.0)
}

/// [`leaning`] with the cylinder `l` long (along x) and its axis over y = `y`.
fn leaning_long(a: f64, lift: f64, l: f64, y: f64) -> Brep {
    let n = fmath::hypot(a, 1.0);
    cylinder(
        &Frame::new(
            Point3::new(5.0, y, 10.0 + R / n + lift),
            Vec3::new(1.0, 0.0, a),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(R),
        Length::from_mm(l * n),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// PF3435 (the 12-12 point-touch ruling): a rim dipping under the top past what the operands
/// cannot tell apart (`dipped`: every dip these tests make, from `1.6e-11` under, is past the
/// made bodies' own accuracies, rounding at the block's size, about `1e-14`) is a lens thinner
/// than the resolution, gone: the result names it (`FeatureRemoved`) and records one removal.
/// A rim exactly on or over the top removes nothing. Either way two solids left meeting at the
/// touch alone say so once (`Pinched`, PF8581); two that meet along an edge, or one, do not.
fn lens_named<I>(done: &Done<I>, dipped: bool, tag: &str) {
    let list = &done.report.warnings;
    let touch = |w: &&Warning| matches!(w.kind, WarningKind::Pinched { .. });
    let solids = done.body.regions().filter(|g| g.is_solid()).count();
    assert_eq!(
        list.iter().filter(touch).count(),
        usize::from(solids == 2 && done.body.edges().all(|e| e.fins().len() <= 2)),
        "{tag}: {list:?}"
    );
    if dipped {
        assert!(crate::x::removed_named(done) > 0, "{tag}: {list:?}");
        assert_eq!(
            done.body.removed().len(),
            1,
            "{tag}: {:?}",
            done.body.removed()
        );
    } else {
        assert!(
            list.iter().all(|w| touch(&w) || not_joined(w).is_some()),
            "{tag}: {list:?}"
        );
        assert!(done.body.removed().is_empty(), "{tag}");
    }
}

/// The place `w` names, where it says a touch the result does not join.
fn not_joined(w: &Warning) -> Option<[f64; 3]> {
    match w.kind {
        WarningKind::TouchNotJoined { at, .. } => Some(at.map(Mm::mm)),
        _ => None,
    }
}

/// PF7300: the wall resting at `x = 5` stands `a (x - 5)` over the top along its lowest ruling, so
/// it is within the resolution `1e-5` of it for `1e-5 / a` past the vertex, all 10 of its length at
/// most, and the vertex is all the body joins of that. Said once, within that stretch, where it
/// is longer than the wall is wide there, `2 sqrt(2 R 1e-5)` = 0.013: at the leans of 1e-5 and
/// under here (1 mm and more), not at 1e-3 and over (0.01 and less).
fn touch_said<I>(done: &Done<I>, a: f64, tag: &str) {
    let said: Vec<_> = done.report.warnings.iter().filter_map(not_joined).collect();
    assert_eq!(said.len(), usize::from(a <= 1e-5), "{tag}: {said:?}");
    for [x, ..] in said {
        assert!(x > 5.0 && x <= 5.0 + (1e-5 / a).min(10.0), "{tag}: {x}");
    }
}

fn full_clean(b: &Brep, tag: &str) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(r.is_clean(), "{tag}: {r:?}");
}

/// The lean and the lift of each case: the exact touch, the cases tilt-review-1 probed (the
/// rim's lowest point `a^2 r / 2` up at dip 0, and the dips under it it read as the touch), and
/// a steep lean.
const CASES: [(f64, f64); 7] = [
    (2e-6, 0.0),
    (2e-6, 4e-12),
    (2e-6, 4e-12 - 2e-11),
    (1e-5, 0.0),
    (1e-5, 1e-10),
    (1e-5, 1e-10 - 2e-11),
    (1e-1, 0.0),
];

#[test]
fn a_cylinder_resting_on_a_blocks_top_at_one_rim_point_unites_at_one_vertex() {
    let bx = top_block();
    for (a, lift) in CASES {
        let c = leaning(a, lift);
        let want = 4000.0 + PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
            let tag = format!("a {a:e} lift {lift:e} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            // (2e-6, -1.6e-11) dips past the inputs' accuracy: the lens is named and recorded.
            lens_named(&done, lift < 0.0, &tag);
            touch_said(&done, a, &tag);
            // The pin's 9 faces, 16 edges and 11 vertices, and the lone vertex's collapsed
            // edge: one vertex at the touch, on the cut rim and alone in the top.
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [9, 17, 11],
                "{tag}"
            );
            let lone: Vec<_> = b
                .edges()
                .filter(|e| e.start().id() == e.end().id() && e.fins().len() == 1)
                .collect();
            assert_eq!(lone.len(), 1, "{tag}");
            let at = lone[0].start().point();
            assert!(
                at.distance(Point3::new(5.0 + R * a / fmath::hypot(a, 1.0), 10.0, 10.0)) < 1e-5,
                "{tag}: {at:?}"
            );
            full_clean(b, &tag);
        }
    }
}

#[test]
fn a_cylinder_resting_on_a_blocks_top_at_one_rim_point_keeps_one_side_otherwise() {
    let bx = top_block();
    for (a, lift) in CASES {
        let c = leaning(a, lift);
        let vc = PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        for (x, y, op, want, order) in [
            (&bx, &c, BooleanOp::Subtract, 4000.0, "block less cylinder"),
            (&c, &bx, BooleanOp::Subtract, vc, "cylinder less block"),
            (&bx, &c, BooleanOp::Intersect, 0.0, "block first"),
            (&c, &bx, BooleanOp::Intersect, 0.0, "cylinder first"),
        ] {
            let tag = format!("a {a:e} lift {lift:e} {op:?} {order}");
            let done = boolean(x, y, op, &mut PlainCx::new().cx(&Document::default()))
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            lens_named(&done, lift < 0.0, &tag);
            if want == 0.0 {
                assert_eq!(b.faces().len(), 0, "{tag}: empty");
                assert!(!done.report.warnings.iter().any(|w| not_joined(w).is_some()));
                continue;
            }
            touch_said(&done, a, &tag);
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
            // the operand kept as it is: no vertex at the touch
            let faces = if op == BooleanOp::Subtract && want == 4000.0 {
                6
            } else {
                3
            };
            assert_eq!(b.faces().len(), faces, "{tag}");
            assert!(
                b.edges()
                    .all(|e| e.start().id() != e.end().id() || e.fins().len() != 1),
                "{tag}"
            );
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            full_clean(b, &tag);
        }
    }
}

/// PF3366 / PF3382 (touch-review-1): steeper leans, and lifts a hair over the top or within
/// the coincidence under it. The top's section of the wall is an ellipse tangent to the rim at
/// the vertex, passing outside the rim by about `s^2 / (2 a R)` along the top, so within the
/// allowance for up to `1.4e-3` from the vertex (a = 0.1): the Full check found the shells
/// touching there (`ShellsTouch`), though the ellipse on the wall lies past the rim's plane,
/// off the wall's face, the whole way. The pin's check passes these. Now Full clean.
#[test]
fn a_leaning_cylinder_resting_a_hair_over_or_on_the_top_unites_clean() {
    let bx = top_block();
    for (a, lift) in [
        (1e-1, 1e-12),
        (1e-1, 1e-9),
        (1e-1, -1e-12),
        (1e-3, 0.0),
        (1e-3, 1e-12),
        (1e-3, 1e-9),
        (1e-5, 1e-12),
        (0.5, 1e-9),
        (0.5, 1e-6),
    ] {
        let c = leaning(a, lift);
        let want = 4000.0 + PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
            let tag = format!("a {a:e} lift {lift:e} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            lens_named(&done, false, &tag);
            touch_said(&done, a, &tag);
            assert!(b.removed().is_empty(), "{tag}");
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [9, 17, 11],
                "{tag}"
            );
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            full_clean(b, &tag);
        }
    }
}

/// PF3411 (12-12 point-touch ruling): the rim dipping under the top by less than the
/// coincidence (`1e-9`, `1e-6`) is an exact touch, built as the touch at one vertex, but it
/// touches over a lens: the rim crosses the top `sqrt(2 r d)` either side of the point
/// (`6.3e-5` at `1e-9`, `2e-3` at `1e-6`) and the wall runs past it `d / a` along. The lone
/// vertex held only its own zone, and the Full check found the shells touching (or the faces
/// crossing) at the dip's crossings, outside it. The vertex now records the lens's extent:
/// two solids, the pin's counts, Full clean. Each dip is past the inputs' own accuracy, so
/// the lens is thinner than the resolution and gone (PF3435): named and recorded.
#[test]
fn a_rim_dipping_under_the_top_inside_the_coincidence_holds_the_lens_at_its_vertex() {
    let bx = top_block();
    for (a, lift) in [
        (1e-1, -1e-9),
        (1e-3, -1e-9),
        (0.5, -1e-9),
        (1e-1, -1e-6),
        (0.5, -1e-6),
    ] {
        let c = leaning(a, lift);
        let want = 4000.0 + PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        let d = -lift;
        let half_chord = (2.0 * R * d).sqrt();
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
            let tag = format!("a {a:e} lift {lift:e} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            // every dip here is past the inputs' accuracy: named and recorded (PF3435)
            lens_named(&done, true, &tag);
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [9, 17, 11],
                "{tag}"
            );
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            let lone: Vec<_> = b
                .edges()
                .filter(|e| e.start().id() == e.end().id() && e.fins().len() == 1)
                .collect();
            assert_eq!(lone.len(), 1, "{tag}");
            // the vertex holds the lens: at least the half-chord, within the capture distance
            let held = lone[0]
                .start()
                .accuracy()
                .map_or(0.0, |r| r.acc.length().mm());
            assert!(
                held >= half_chord && held <= 0.01,
                "{tag}: {held} against the half-chord {half_chord}"
            );
            full_clean(b, &tag);
        }
    }
}

/// A cone frustum's end rim, radius `R`, its lowest point `10 + lift` at x 6, the generator
/// there rising at slope `lean` from the top; `half` the half-angle in degrees, `widens` whether
/// the rim is the narrow end (the cone widens into the solid) or the wide one. With the
/// frustum's length and far radius.
fn frustum(half: f64, widens: bool, lean: f64, lift: f64) -> (Brep, f64, f64) {
    let (al, sg) = (half.to_radians(), if widens { 1.0 } else { -1.0 });
    let beta = fmath::atan(lean) + sg * al;
    let (cb, sb) = (fmath::cos(beta), fmath::sin(beta));
    let into = Vec3::new(cb, 0.0, sb);
    // from the rim's lowest point to its centre, in the rim's plane
    let up = Vec3::new(-sb, 0.0, cb);
    let g = sg * fmath::tan(al);
    let h = if widens {
        6.0
    } else {
        6.0_f64.min(0.8 * R / -g)
    };
    let far = R + g * h;
    let low = Point3::new(6.0, 10.0, 10.0 + lift);
    let body = cone(
        &Frame::new(low + up * R, into, Vec3::new(0.0, 1.0, 0.0)).unwrap(),
        [R, far].map(Length::from_mm),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body;
    (body, h, far)
}

/// PF3441: PF3411's lens record for a cone's rim. The wall's slope along the axis moves each
/// section's lowest point (`g m` per unit in, against the axis's rise `s`), so the lens runs
/// `d / (s - g m)` in along the axis; the record bounds it with the wall's slope
/// (the closed form of scx-boolean's `touch_lens`). Narrow and wide ends down, half-angles 15 to 60 degrees:
/// two solids, the frustum's volume, Full clean (`ShellsTouch` at the dip's crossings before:
/// no record for a cone's rim). The build is main's, to the counts; each dip is past the
/// inputs' own accuracy, so the lens is named and recorded (PF3435).
#[test]
fn a_cone_rim_dipping_under_the_top_inside_the_coincidence_holds_the_lens_at_its_vertex() {
    let bx = top_block();
    for (half, widens, lean, lift) in [
        (15.0, true, 0.1, -1e-9),
        (15.0, false, 0.1, -1e-9),
        (45.0, true, 0.5, -1e-6),
        (45.0, false, 0.5, -1e-6),
        (60.0, false, 0.1, -1e-7),
        (30.0, true, 1.0, -1e-9),
    ] {
        let (c, h, far) = frustum(half, widens, lean, lift);
        let want = 2000.0 * 2.0 + PI * h / 3.0 * (R * R + R * far + far * far);
        let half_chord = (2.0 * R * -lift).sqrt();
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cone first")] {
            let tag = format!("half {half} widens {widens} lean {lean} lift {lift:e} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            // every dip here is past the inputs' accuracy: named and recorded (PF3435)
            lens_named(&done, true, &tag);
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [9, 17, 11],
                "{tag}"
            );
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            let lone: Vec<_> = b
                .edges()
                .filter(|e| e.start().id() == e.end().id() && e.fins().len() == 1)
                .collect();
            assert_eq!(lone.len(), 1, "{tag}");
            let held = lone[0]
                .start()
                .accuracy()
                .map_or(0.0, |r| r.acc.length().mm());
            assert!(
                held >= half_chord && held <= 0.01,
                "{tag}: {held} against the half-chord {half_chord}"
            );
            full_clean(b, &tag);
        }
    }
}

/// PF3457: a frustum's end rim resting exactly on the top at one point (lift 0). The top's
/// section of the cone's wall is a conic (an ellipse where the axis stands steeper than the
/// generators, a hyperbola's branch where not) tangent to the rim at the vertex, leaving the
/// rim's plane away from the wall's face either side but within the allowance of the top
/// for a while: the Full check found the shells touching there (`ShellsTouch` about `1.5e-4`
/// from the vertex), as it did for a cylinder's section before PF3366. The check now holds a
/// conic beside a cone's wall too: two solids, 9 / 17 / 11, the frustum's volume, Full clean.
#[test]
fn a_cone_rim_resting_exactly_on_the_top_unites_clean() {
    let bx = top_block();
    for (half, widens, lean) in [
        (5.0, true, 1e-3),
        (5.0, false, 1e-3),
        (15.0, true, 0.1),
        (15.0, false, 1e-3),
        (5.0, false, 1.0),
        (30.0, false, 0.1),
        (45.0, false, 0.5),
        (60.0, false, 0.1),
    ] {
        let (c, h, far) = frustum(half, widens, lean, 0.0);
        let want = 2000.0 * 2.0 + PI * h / 3.0 * (R * R + R * far + far * far);
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cone first")] {
            let tag = format!("half {half} widens {widens} lean {lean} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            crate::x::touch_named_alone(&done, &tag);
            assert!(b.removed().is_empty(), "{tag}");
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [9, 17, 11],
                "{tag}"
            );
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            full_clean(b, &tag);
        }
    }
}

/// PF3511, PF3458, PF3381 (Brett's 12-12 sub-resolution ruling, the coordinator's PF3511 "one
/// path" ruling): a frustum's rim leaning `1e-3`, `1e-6` or `1e-7` under the top (and the wide
/// 60 degree one `9.9e-6` under at leans `3e-4` to `1e-2`, cone-review-1 N2). The cone and the
/// block share only the lens between the top and the rim's dip, no thicker than the dip, under
/// the resolution everywhere, and past the inputs' own accuracy: stage 4 classes the dip
/// (`dip_depth`, `Under`) and the tangent point stands for it, the lens gone. The union is the
/// two solids touching at the point (PF3458 built it through the dip's crossings as one
/// solid, 9 / 19 / 13, at `1e-7`; PF3381 the same at `1e-6`), the subtraction each operand
/// whole (a dent of `7 / 15 / 11` before) and the intersection empty (a `2 / 3 / 3` lens of
/// about `4e-15` before), each with a removal warning and a record whose bound covers the
/// lens (within the dip of the top, over the smaller of the top and the frustum's widest
/// disc). The pin gives the block whole and no intersection. At the resolution (`1e-5`
/// under) the lens is not proved under it and is built (ruling (e)). The union at `9.9e-6`
/// is asked in [`a_rim_dipping_a_hair_inside_the_resolution_unites_through_its_crossings`].
///
/// PF4056 (the coordinator's 12-14 ruling, lens past the capture distance by operation): at
/// `9.9e-6` under and leans `3e-4` and `1e-3` the lens runs `1.9e-2` along the wall, past the
/// capture distance; the subtraction and the intersection remove it all the same (a dent of
/// `8 / 15 / 10` block first and `4 / 6 / 4` cone first before), as the pin does.
#[test]
fn a_cone_rim_leaning_a_little_dipping_under_the_top_leaves_out_the_lens() {
    for case in lens_cases() {
        for cone_first in [false, true] {
            for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
                lens_left_out(case, cone_first, op);
            }
        }
    }
}

/// A frustum case: lean, half-angle, widens, lift.
type ConeCase = (f64, f64, bool, f64);

/// The cases of [`a_cone_rim_leaning_a_little_dipping_under_the_top_leaves_out_the_lens`].
fn lens_cases() -> Vec<ConeCase> {
    let halves = [
        (5.0, true),
        (15.0, false),
        (45.0, true),
        (60.0, false),
        (60.0, true),
    ];
    let mut cases: Vec<ConeCase> = [-1e-6, -1e-7]
        .into_iter()
        .flat_map(|lift| halves.map(|(half, widens)| (1e-3, half, widens, lift)))
        .collect();
    // cone-review-1 N2: the wide half-angle a hair inside the resolution, at three leans.
    cases.extend([3e-4, 1e-3, 1e-2].map(|lean| (lean, 60.0, true, -9.9e-6)));
    cases
}

/// PF3536 (the coordinator's 12-15 ruling, for review): a frustum's rim `9.9e-6` under the
/// top at leans `3e-4` and `1e-3` (the lens past the capture distance, PF4056) unites as one
/// solid through the dip's two crossings, as the pin does, at the pin's volume. The narrow
/// half 15 and the widening half 45 refused `Defect(Trace)` both orders: the cap's section
/// chord, cut at the rim's tangent point, leaves that vertex `1e-5` inside the rim, along
/// the rim's direction, and the curvatures put it outside; the walk now reads the lens by
/// its middles where a line and a circle are proved to meet only at its ends
/// (`line_circle_apart`). The pin's counts vary by order (9 / 19 / 13 or 11 / 20 / 13) with
/// the tangent vertex kept or not; scx builds 9 / 18 / 12 both orders, as it does the half
/// 60 frustums. The halves 5 and 60 at those leans, and lean `1e-2` (the lens gone, two
/// solids), are unchanged.
#[test]
fn a_rim_dipping_a_hair_inside_the_resolution_unites_through_its_crossings() {
    // Lean, half, widens, the pin's volume (block first).
    let cases = [
        (3e-4, 15.0, false, 4_031.015_431_286_041),
        (1e-3, 15.0, false, 4_031.015_431_286_820),
        (3e-4, 45.0, true, 4_527.787_565_801_778),
        (1e-3, 45.0, true, 4_527.787_565_802_693),
    ];
    let bx = top_block();
    for (lean, half, widens, want) in cases {
        let (c, _, _) = frustum(half, widens, lean, -9.9e-6);
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cone first")] {
            let tag = format!("lean {lean} half {half} widens {widens} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [9, 18, 12],
                "{tag}"
            );
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            full_clean(b, &tag);
        }
    }
}

/// `d` names a removal and records a bound no more than `coarse`, the dip over the smaller of
/// the top and the frustum's widest disc. That box holds the lens, so the bound is no looser
/// than it. It is not a lower bound on the lens, which is far thinner: at a `1e-3` lean and
/// `1e-7` under, it runs about `1e-4` along the wall and `1.3e-3` across the rim, so it is under
/// `1.3e-14` against a box of `1.3e-6`. The record's own bound covers the lens by its contract.
fn recorded_within<I>(d: &Done<I>, coarse: f64, tag: &str) {
    crate::x::removal_recorded(d, 0.0, tag);
    let bound = crate::x::removed_bound(d);
    assert!(
        bound > 0.0 && bound <= coarse,
        "{tag}: bound {bound} against {coarse}"
    );
}

/// One case of [`a_cone_rim_leaning_a_little_dipping_under_the_top_leaves_out_the_lens`], one
/// order, one operation. The union at `9.9e-6` under is asked elsewhere (PF3536).
fn lens_left_out((lean, half, widens, lift): ConeCase, cone_first: bool, op: BooleanOp) {
    let bx = top_block();
    let (c, h, far) = frustum(half, widens, lean, lift);
    let vc = PI * h / 3.0 * (R * R + R * far + far * far);
    let coarse = -lift * (PI * R.max(far) * R.max(far)).min(400.0);
    let (x, y, vx, order) = if cone_first {
        (&c, &bx, vc, "cone first")
    } else {
        (&bx, &c, 4000.0, "block first")
    };
    let tag = format!("lean {lean} lift {lift} half {half} widens {widens} {order} {op:?}");
    let done = || {
        boolean(x, y, op, &mut PlainCx::new().cx(&Document::default()))
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
    };
    match op {
        BooleanOp::Union => {
            if lift <= -9e-6 {
                return;
            }
            let union = done();
            let b = &union.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            let v = volume(b);
            let want = 4000.0 + vc;
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            recorded_within(&union, coarse, &tag);
            full_clean(b, &tag);
        }
        BooleanOp::Subtract => {
            let less = done();
            let b = &less.body;
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().count()],
                [x.faces().len(), x.edges().len(), x.vertices().count()],
                "{tag}"
            );
            let v = volume(b);
            assert!((v - vx).abs() <= 1e-12 * vx, "{tag}: {v} against {vx}");
            recorded_within(&less, coarse, &tag);
            full_clean(b, &tag);
        }
        BooleanOp::Intersect => {
            let both = done();
            crate::x::gone(&both, 0.0, &tag);
            recorded_within(&both, coarse, &tag);
        }
    }
}

/// PF3435 (the 12-12 point-touch ruling): a rim dip past what the operands cannot tell apart
/// and under the resolution is a lens thinner than the resolution, gone: the tangent point
/// stands for it, and the result names the pieces beside it (`FeatureRemoved`) and records
/// it. Leaning 0.1 or 0.5, 5e-6 and 9e-6 under the top, stage 4's section of the wall runs
/// from the rim's lowest point to the rim and was refused (`TouchSpread`); leaning 2e-6 or
/// 1e-5, 1e-9 under, the same (PF3522, PF3367 below). Each operation keeps one side as at
/// the exact touch: the union two solids, the subtraction one, the intersection nothing.
fn removed_lens(a: f64, lift: f64) {
    removed_lens_in(
        a,
        lift,
        &[
            (BooleanOp::Union, 2),
            (BooleanOp::Subtract, 1),
            (BooleanOp::Intersect, 0),
        ],
    );
}

/// [`removed_lens`] for the operations `ops`, each with the solids it keeps.
fn removed_lens_in(a: f64, lift: f64, ops: &[(BooleanOp, usize)]) {
    let bx = top_block();
    let c = leaning(a, lift);
    for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
        for &(op, solids) in ops {
            let tag = format!("a {a:e} lift {lift:e} {op:?} {order}");
            let done = boolean(x, y, op, &mut PlainCx::new().cx(&Document::default()))
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(
                b.regions().filter(|g| g.is_solid()).count(),
                solids,
                "{tag}"
            );
            assert!(
                done.report
                    .warnings
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. })),
                "{tag}: {:?}",
                done.report.warnings
            );
            assert_eq!(b.removed().len(), 1, "{tag}");
            let r = b.removed()[0];
            assert!(r.area.is_finite() && r.area > 0.0, "{tag}: {r:?}");
            full_clean(b, &tag);
        }
    }
}

#[test]
fn a_rim_dipping_under_the_top_past_the_inputs_accuracy_removes_the_lens() {
    for (a, lift) in [(1e-1, -5e-6), (1e-1, -9e-6), (0.5, -5e-6), (0.5, -9e-6)] {
        removed_lens(a, lift);
    }
}

/// PF3522, PF3367 (point-touch-1): as above at a low lean (2e-6 or 1e-5, 1e-10 or 1e-9
/// under), the cylinder lying on its side, its wall rising from the lens at the lean: it
/// stands within the zone of the top for up to `zone / a` along (5 mm at 2e-6), as it does
/// at the exact touch, which builds clean with no warning. Each operation keeps one side as
/// there (the union two solids at the closed-form volume, as the pin's 9 / 16 / 11), the lens
/// named and recorded, Full clean. Main refused the union (`TouchSpread`): the lens's vertex
/// holds its extent as its accuracy (`7e-5` at 2e-6, 1e-10 under), and the Full check read
/// that record as the allowance over the whole pair of faces, so it found the wall standing
/// `1e-5` over the top 5 mm away touching it (`ShellsTouch`); the union was held refused for
/// it. The check now holds a shared vertex's record in the vertex's own ball.
#[test]
fn a_rim_dipping_at_a_low_lean_unites_full_clean() {
    for (a, lift) in [(2e-6, -1e-10), (2e-6, -1e-9), (1e-5, -1e-9)] {
        removed_lens(a, lift);
        united_at_volume(
            &top_block(),
            &leaning(a, lift),
            a,
            10.0,
            &format!("a {a:e} lift {lift:e}"),
        );
    }
}

/// The first of those cases on small budgets: each says that it ran out, or gives as many faces and
/// names as many lenses as the full budget. A dip that the budget leaves unmeasured is no touch that
/// spreads too far.
#[test]
fn a_rim_dipping_at_a_low_lean_short_of_budget_says_so() {
    let (bx, c) = (top_block(), leaning(2e-6, -1e-10));
    let doc = Document::default();
    for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
            let read = |plain: &mut PlainCx| {
                boolean(x, y, op, &mut plain.cx(&doc))
                    .map(|done| [done.body.faces().len(), done.body.removed().len()])
            };
            let full = read(&mut PlainCx::new()).unwrap();
            let mut wrong = Vec::new();
            let mut built = 0;
            for limit in 0..200 {
                match read(&mut PlainCx::with_budget(limit)) {
                    Ok(n) if n == full => built += 1,
                    Err(e) if e.kind() == ErrorKind::Exhausted => {}
                    other => wrong.push(format!("{limit}: {other:?}")),
                }
            }
            assert!(
                wrong.is_empty() && (1..200).contains(&built),
                "{op:?} {order}, {built} built: {wrong:?}"
            );
        }
    }
}

/// PF3522, thin-review-11 R1 cases: the cylinder 30 to 400 long, running past the block's
/// far edge (its wall leaves the top `1.5e-5` to `3e-5` over it). Main refused these unions
/// (`TouchSpread`) by the same held record; they build as the short ones do. The row's own
/// cases (thin-res-10): the wall leaving the far edge `1e-5` (the resolution) and `5e-5` over
/// it, as the pin builds them (two solids, valid; one at `5e-5`, `1e-10` under).
#[test]
fn a_low_lean_wall_leaving_the_top_low_unites_full_clean() {
    let bx = top_block();
    for (a, lift, l) in [
        (1e-5 / 15.0, -1e-10, 30.0),
        (5e-5 / 15.0, -1e-9, 30.0),
        (2e-6, -1e-10, 100.0),
        (2e-6, -1e-10, 400.0),
        (2e-6, -1e-9, 400.0),
        (1e-5, -1e-9, 30.0),
        (1e-5, -1e-9, 100.0),
        (1e-5, -1e-9, 400.0),
    ] {
        united_at_volume(
            &bx,
            &leaning_long(a, lift, l, 10.0),
            a,
            l,
            &format!("a {a:e} lift {lift:e} L{l}"),
        );
    }
}

/// PF3436 (touch-band-2): the rim's lowest point exactly the resolution (`1e-5`) under the
/// top. The lens is not under the resolution, so it is kept (the 12-12 rulings: nothing at the
/// resolution is removed) and every operation builds, both orders: main refused leaning 0.1
/// and 0.5 (`TouchSpread`) before PF3435/PF3511 classed the dip at the zone and took its
/// crossings. Under `Proofs::Sample` the Full check is clean, as the pin's check is at
/// leans 0.1, 0.5 and 1e-3 (at 1e-5 and 2e-6 the pin's union is invalid). Under
/// `Proofs::Prove` the check finds no defect, but the rim's stretch held on the top stands
/// exactly the allowance off it, its bracket straddling `1e-5` by rounding, so it is left
/// undecided there (`AtAllowance`). Lean, then the solids of the union, the subtraction and the
/// intersection.
#[test]
fn a_rim_dipping_exactly_the_resolution_builds_every_operation() {
    let bx = top_block();
    for (a, solids) in [
        (1e-1, [1, 1, 1]),
        (0.5, [1, 1, 1]),
        (1e-3, [1, 1, 1]),
        (1e-5, [1, 1, 1]),
        (2e-6, [2, 1, 0]),
    ] {
        let c = leaning(a, -1e-5);
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
            for (op, n) in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
                .into_iter()
                .zip(solids)
            {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let tag = format!("a {a:e} {op:?} {order} {proofs:?}");
                    let (doc, settings) =
                        (Document::default(), Settings::new().with_proofs(proofs));
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let done =
                        boolean(x, y, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                    let b = &done.body;
                    assert_eq!(b.regions().filter(|g| g.is_solid()).count(), n, "{tag}");
                    let r = scx_check::check(b, &mut cx, Scope::Full).unwrap();
                    assert!(r.list.is_empty(), "{tag}: {r:?}");
                    if proofs == Proofs::Sample {
                        assert!(r.undecided.is_empty(), "{tag}: {r:?}");
                    }
                }
            }
        }
    }
}

/// PF3436: leaning 2e-6, the rim twice the resolution under the top (a true crossing) was
/// refused `Defect(Trace)`; it builds as one solid each way, Full clean. The pin builds the
/// same counts but its check finds them invalid.
#[test]
fn a_low_lean_rim_dipping_twice_the_resolution_crosses_clean() {
    let bx = top_block();
    let c = leaning(2e-6, -2e-5);
    for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
        for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
            let tag = format!("{op:?} {order}");
            let done = boolean(x, y, op, &mut PlainCx::new().cx(&Document::default()))
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
            full_clean(b, &tag);
        }
    }
}

/// The union of `bx` and the leaning cylinder `c` (`l` long, slope `a`), in both orders: two
/// solids at the closed-form volume, the lens named and recorded, Full clean.
fn united_at_volume(bx: &Brep, c: &Brep, a: f64, l: f64, tag: &str) {
    let want = 4000.0 + PI * R * R * l * fmath::hypot(a, 1.0);
    for (x, y, order) in [(bx, c, "block first"), (c, bx, "cylinder first")] {
        let tag = format!("{tag} {order}");
        let done = boolean(
            x,
            y,
            BooleanOp::Union,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        let b = &done.body;
        assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
        let v = volume(b);
        assert!(
            (v - want).abs() <= 1e-12 * want,
            "{tag}: {v} against {want}"
        );
        lens_named(&done, true, &tag);
        full_clean(b, &tag);
    }
}

/// PF3435 slice 2: leaning 2e-6, 1e-8 to 5e-6 under the top, the intersection is the lens
/// alone, and the guard's sheet of its dropped pieces (a piece of the wall, and of the cap
/// bounded by the rim's arc) was not proved under the zone (`ThinnerThanResolution`): their
/// heights over the top are now read on cylinder pieces and arcs too. The result is empty,
/// with the lens named and recorded.
#[test]
fn a_low_lean_rim_lens_intersected_is_gone() {
    let bx = top_block();
    for lift in [-1e-8, -1e-6, -5e-6] {
        let c = leaning(2e-6, lift);
        for (x, y, order) in [(&bx, &c, "block first"), (&c, &bx, "cylinder first")] {
            let tag = format!("lift {lift:e} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Intersect,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!(done.body.faces().len(), 0, "{tag}");
            assert!(!done.report.warnings.is_empty(), "{tag}");
            assert!(!done.body.removed().is_empty(), "{tag}");
        }
    }
}

/// #22582's pair (the pin's `a_box_and_a_cylinder_touching_at_a_rim_point_intersect_to_nothing`):
/// a box x 7.5..12.5, y 25..30, z 10..30 and a cylinder r 2.5 from z 30 to 35 on the axis
/// through (10, 22.5), its bottom cap in the box's top plane, its rim tangent to the box's top
/// edge y = 25 at (10, 25, 30). The cylinder's seam turned `seam` degrees from x.
fn rim_on_edge(seam: f64) -> (Brep, Brep) {
    let bx = block(
        &Frame::new(
            Point3::new(7.5, 25.0, 10.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [5.0, 5.0, 20.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let cyl = cylinder(
        &Frame::new(
            Point3::new(10.0, 22.5, 30.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, s, 0.0),
        )
        .unwrap(),
        Length::from_mm(2.5),
        Length::from_mm(5.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    (bx, cyl)
}

/// PF3368 (point-touch-1): the union of #22582's pair is two solids meeting at the touch, the
/// pin's answer (9 / 16 / 10), and the Full check's only finding is the shared vertex
/// (`VertexNotManifold`, the recorded difference of PF3050), whatever the seam and the
/// order. With the seam through the touch (90 degrees), box first, the face-face stage read
/// the clip of the cap's and the top's overlap, `(0, 0) (5, 0) (5, -2e-300)`, no width, as
/// having width (`Overlap::has_width` at its sides' middles, one side a rounding long), so the
/// cap and the top were taken as one surface; the body built so, the same topology, also
/// failed Full with the shells touching `4.9e-3` along the box's edge (`ShellsTouch`), where
/// cylinder first passed. Read at the sides' chords the clip has no width: a touch, in both
/// orders.
#[test]
fn a_cylinder_whose_cap_rim_touches_a_boxs_top_edge_unites_at_one_vertex() {
    let want = 500.0 + PI * 2.5 * 2.5 * 5.0;
    for seam in [0.0, 35.13, 90.0, 215.13] {
        let (bx, cyl) = rim_on_edge(seam);
        for (x, y, order) in [(&bx, &cyl, "box first"), (&cyl, &bx, "cylinder first")] {
            let tag = format!("seam {seam} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            crate::x::touch_named_alone(&done, &tag);
            let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full)
                .unwrap();
            assert!(r.undecided.is_empty(), "{tag}: {r:?}");
            assert!(
                matches!(
                    r.list[..],
                    [scx_check::Finding::VertexNotManifold { pieces: 2, .. }]
                ),
                "{tag}: {r:?}"
            );
        }
    }
}

/// The coordinator's PF3367 condition (1): the Full check holds a shared vertex's record in the
/// vertex's own ball, not over the pair, so a real touch of the pair away from the vertex is
/// still found. The union of the block and the cylinder dipping `1e-10` at lean 2e-6 (two
/// solids sharing the lens's vertex, recorded `7e-5`), with the cylinder turned about the
/// line through that vertex along y until its axis is level: its lowest generator then lies
/// on the top from the vertex to the far rim, 10 mm, a line contact no topology holds.
/// `ShellsTouch` between the wall and the top, away from the vertex's ball.
#[test]
fn a_shared_vertexs_record_does_not_hide_a_touch_away_from_it() {
    use std::collections::BTreeSet;

    use scx_brep::EdgeShape;
    use scx_curve::ParamShift;
    use scx_num::math::Affine;
    use scx_surface::{Surface, UvMap};

    let (a, lift) = (2e-6, -1e-10);
    let done = boolean(
        &top_block(),
        &leaning(a, lift),
        BooleanOp::Union,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let body = &done.body;
    full_clean(body, "as built");
    // the cylinder's faces: the wall and its two ends, all within x 4..16 (the block's
    // faces reach x 0 or 20)
    let faces: BTreeSet<_> = body
        .faces()
        .filter(|f| {
            f.bounding_box()
                .is_some_and(|bx| bx.min().x > 4.0 && bx.max().x < 16.0)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert!(
        body.faces()
            .filter(|f| faces.contains(&f.id()))
            .any(|f| matches!(f.surface(), Surface::Cylinder(_)))
    );
    assert_eq!(faces.len(), 3);
    let edges: BTreeSet<_> = body
        .edges()
        .filter(|e| e.fins().all(|fin| faces.contains(&fin.face)))
        .map(scx_brep::Edge::id)
        .collect();
    let shared = body
        .vertices()
        .find(|v| v.accuracy().is_some_and(|r| r.acc.length().mm() > 1e-5))
        .unwrap();
    let at = shared.point();
    let held = shared.accuracy().unwrap().acc.length().mm();
    let vertices: BTreeSet<_> = edges
        .iter()
        .flat_map(|&e| body.edge(e).unwrap().ends())
        .filter(|&v| v != shared.id())
        .collect();
    let turn = Affine::rotation(at, Vec3::new(0.0, 1.0, 0.0), fmath::atan(a)).unwrap();
    // the axis (1, 0, a) turned level
    assert!(turn.apply_vec(Vec3::new(1.0, 0.0, a)).z.abs() < 1e-15);
    let mut d = body.edit();
    for v in &vertices {
        let g = d.vertex_mut(*v).unwrap();
        g.point = turn.apply(g.point);
    }
    for e in &edges {
        let g = d.edge_mut(*e).unwrap();
        if let EdgeShape::Curve { curve, .. } = &mut g.shape {
            let (moved, shift) = curve.transformed(&turn).unwrap();
            assert_eq!(shift, ParamShift::NONE);
            *curve = moved;
        }
    }
    for f in &faces {
        let rec = d.face_mut(*f).unwrap();
        let (moved, uv) = rec.surface.transformed(&turn).unwrap();
        assert_eq!(uv, UvMap::IDENTITY);
        rec.surface = moved;
    }
    let turned = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let r = scx_check::check(
        &turned,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    let away = r.list.iter().any(|x| {
        matches!(x, scx_check::Finding::ShellsTouch { witness, .. }
            if witness.distance(at) > 10.0 * held)
    });
    assert!(away, "{r:?}");
}

/// PF4056 (the coordinator's 12-14 ruling, lens past the capture distance by operation): a
/// frustum's rim of each half-angle leaning `3e-4` or `1e-3`, `5e-6` or `9.9e-6` under the
/// top, and the cylinder's leaning `2e-6` to `1e-3`, `1e-6` to `9e-6` under. The lens runs
/// along the wall past the capture distance (`d / lean`, `1.7e-2` to `4.5` mm), so no one
/// vertex holds it in the union, which keeps the crossing as main builds it (12-12 PF3411
/// item 4). The subtraction and the intersection have no such vertex to keep: they remove
/// the lens under the resolution all the same, each operand whole (a dent of `7 / 15 / 11`
/// block first and `4 / 7 / 5` the other first before; `Defect(Trace)` at 15 and 45 degrees and
/// `Defect(Build)` at 60 narrowing, `9.9e-6` under) and the intersection empty (a lens
/// `2 / 3 / 3` before), with a removal warning and a record, as the pin keeps each whole
/// (6 / 12 / 8 block first) and gives no intersection.
#[test]
fn a_lens_past_the_capture_distance_is_removed_from_a_subtraction_and_an_intersection() {
    let halves = [
        (5.0, true),
        (15.0, false),
        (45.0, true),
        (60.0, false),
        (60.0, true),
    ];
    for lean in [3e-4, 1e-3] {
        for lift in [-5e-6, -9.9e-6] {
            for (half, widens) in halves {
                for cone_first in [false, true] {
                    for op in [BooleanOp::Subtract, BooleanOp::Intersect] {
                        lens_left_out((lean, half, widens, lift), cone_first, op);
                    }
                }
            }
        }
    }
    for (a, lift) in [
        (2e-6, -9e-6),
        (1e-5, -1e-6),
        (1e-5, -5e-6),
        (1e-5, -9e-6),
        (1e-3, -9e-6),
    ] {
        let bx = top_block();
        let c = leaning(a, lift);
        let vc = PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        for (x, y, vx, order) in [
            (&bx, &c, 4000.0, "block first"),
            (&c, &bx, vc, "cylinder first"),
        ] {
            for op in [BooleanOp::Subtract, BooleanOp::Intersect] {
                let tag = format!("a {a:e} lift {lift:e} {op:?} {order}");
                let done = boolean(x, y, op, &mut PlainCx::new().cx(&Document::default()))
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                lens_named(&done, true, &tag);
                let b = &done.body;
                if op == BooleanOp::Intersect {
                    assert_eq!(b.faces().len(), 0, "{tag}");
                    continue;
                }
                assert_eq!(
                    [b.faces().len(), b.edges().len(), b.vertices().count()],
                    [x.faces().len(), x.edges().len(), x.vertices().count()],
                    "{tag}"
                );
                let v = volume(b);
                assert!((v - vx).abs() <= 1e-12 * vx, "{tag}: {v} against {vx}");
                full_clean(b, &tag);
            }
        }
    }
}

/// [`rim_on_edge`]'s pair with the cylinder moved `d` towards the box (`d` < 0 away from it)
/// and `lift` up, its seam turned `seam` degrees from +x (90: at the rim's apex, nearest the
/// box): its cap rim crosses the box's top edge line twice where `d` > 0, the cap lying on
/// the top over the lens between them, `d` wide, where `lift` is 0.
fn rim_near_edge(d: f64, lift: f64, seam: f64) -> (Brep, Brep) {
    let (bx, _) = rim_on_edge(0.0);
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let cyl = cylinder(
        &Frame::new(
            Point3::new(10.0, 22.5 + d, 30.0 + lift),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, s, 0.0),
        )
        .unwrap(),
        Length::from_mm(2.5),
        Length::from_mm(5.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    (bx, cyl)
}

/// PF6068 (pr-land-voki-43's block and the cylinder r 1 standing on its top, tangent to the
/// edge line): the cylinder of [`rim_on_edge`] moved `d` along y, the union's truth from the
/// construction. The solids meet in the top's plane only, so every union holds both volumes
/// whole, `500 + pi 2.5^2 5`. Moved towards the box by `d` under the resolution the cap lies on
/// the top over a lens `d` deep, its chord `2 (2 r d)^(1/2)` long (`4.5e-3` at 1e-6): a strip of
/// shared face thinner than the resolution, gone by the 12-12 point-touch rulings, so the
/// union is the exact touch's, two solids sharing the vertex at the rim's nearest point (the
/// pin's 9 / 17 / 11 at every `d` here), the lens named and recorded with an area at least
/// its closed form. Main built that body without naming the lens, its vertex holding half the
/// lens's depth, and the Full check found the cap on the top beside the vertex
/// (`ShellsTouch`). Exactly tangent, or moved away, nothing is removed (a gap's record is
/// PF4010's). Moved past the resolution (`1e-4`) the lens is a face contact and the union one
/// solid, Full clean. The same with the rim's seam vertex at the apex (t2's zzLC §1: the
/// point read only the vertex there, and the lens was missed). Each removal is one collapse
/// (`Removal::Collapsed`), named as such. The other operations lose nothing of zero volume:
/// the box, the cylinder, and nothing, in either order.
#[test]
fn a_cylinder_whose_cap_rim_crosses_a_boxs_top_edge_under_the_resolution_unites_at_one_vertex() {
    let want = 500.0 + PI * 2.5 * 2.5 * 5.0;
    let cases = [0.0, -1e-9, -1e-6, 1e-12, 1e-9, 1e-7, 1e-6, 5e-6, 1e-4]
        .into_iter()
        .flat_map(|d| [(d, 0.0), (d, 90.0)]);
    for (d, seam) in cases {
        let (bx, cyl) = rim_near_edge(d, 0.0, seam);
        for (x, y, order) in [(&bx, &cyl, "box first"), (&cyl, &bx, "cylinder first")] {
            let tag = format!("d {d:e} seam {seam} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let b = &done.body;
            let v = volume(b);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full)
                .unwrap();
            assert!(r.undecided.is_empty(), "{tag}: {r:?}");
            if d >= 1e-4 {
                assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
                assert!(r.list.is_empty(), "{tag}: {r:?}");
                assert!(done.report.warnings.is_empty(), "{tag}");
                continue;
            }
            assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
            assert_eq!(b.faces().len(), 9, "{tag}");
            assert!(
                matches!(
                    r.list[..],
                    [scx_check::Finding::VertexNotManifold { pieces: 2, .. }]
                ),
                "{tag}: {r:?}"
            );
            // Every lens here is past the made bodies' own accuracies (about 1e-14 at this
            // size), so gone.
            if d > 0.0 {
                assert!(crate::x::removed_named(&done) > 0, "{tag}");
                assert!(
                    done.report.warnings.iter().all(|w| matches!(
                        w.kind,
                        WarningKind::FeatureRemoved {
                            how: scx_brep::op::Removal::Collapsed
                        } | WarningKind::Pinched { .. }
                    )),
                    "{tag}: {:?}",
                    done.report.warnings
                );
                assert_eq!(b.removed().len(), 1, "{tag}");
                assert_eq!(
                    b.removed()[0].how,
                    scx_brep::op::Removal::Collapsed,
                    "{tag}"
                );
                let h = 2.5 - d;
                let lens = 2.5 * 2.5 * fmath::acos(h / 2.5) - h * (2.5 * 2.5 - h * h).sqrt();
                assert!(b.removed()[0].area >= lens, "{tag}: {:?}", b.removed());
            } else {
                crate::x::touch_named_alone(&done, &tag);
                assert!(b.removed().is_empty(), "{tag}");
            }
        }
        let tube = PI * 2.5 * 2.5 * 5.0;
        for (x, y, op, faces, vol) in [
            (&bx, &cyl, BooleanOp::Subtract, 6, 500.0),
            (&cyl, &bx, BooleanOp::Subtract, 3, tube),
            (&bx, &cyl, BooleanOp::Intersect, 0, 0.0),
            (&cyl, &bx, BooleanOp::Intersect, 0, 0.0),
        ] {
            let tag = format!("d {d:e} seam {seam} {op:?} {}", x.faces().len());
            let done = boolean(x, y, op, &mut PlainCx::new().cx(&Document::default()))
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!(done.body.faces().len(), faces, "{tag}");
            assert!((volume(&done.body) - vol).abs() <= 1e-12 * want, "{tag}");
            assert_eq!(crate::x::removed_named(&done), 0, "{tag}");
            assert!(done.body.removed().is_empty(), "{tag}");
            full_clean(&done.body, &tag);
        }
    }
}

/// PF6068's raised control (t2's zzLC §1): the cylinder of [`rim_near_edge`] over the box's
/// top edge by `1e-6`, its rim's shadow crossing the edge line, but its cap raised `lift`
/// over the top, every point of the cylinder above the box. The cap and the top share no
/// patch (the gap between them is PF4010's), so the union removes nothing and names nothing,
/// in either order.
#[test]
fn a_cylinder_raised_over_a_boxs_top_edge_under_the_resolution_removes_nothing() {
    let want = 500.0 + PI * 2.5 * 2.5 * 5.0;
    for lift in [1e-9, 5e-6] {
        let (bx, cyl) = rim_near_edge(1e-6, lift, 0.0);
        for (x, y, order) in [(&bx, &cyl, "box first"), (&cyl, &bx, "cylinder first")] {
            let tag = format!("lift {lift:e} {order}");
            let done = boolean(
                x,
                y,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let v = volume(&done.body);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            assert_eq!(crate::x::removed_named(&done), 0, "{tag}");
            assert!(
                done.body.removed().is_empty(),
                "{tag}: {:?}",
                done.body.removed()
            );
        }
    }
}

/// PF6068's capture limit (t2's zzLC §1): the block `[0, 10] x [0, 0.001] x [0, 2]` with a
/// cylinder r 1 on its top, its rim crossing the top's edge line `1e-6` deep, the chord
/// `2.8e-3` long. The block's vertices `0.001` apart cap the distance a merged point holds a
/// place at `5e-4`, under the lens's reach from its point, so no vertex of the union can
/// stand for the lens: the union is the typed refusal `TouchSpread`, in either order, not a
/// body whose vertex holds less than the lens (main's, `ShellsTouch` beside it). The other
/// operations keep no such vertex and build: the block, the cylinder, and nothing.
#[test]
fn a_lens_wider_than_the_capture_distance_is_refused_in_a_union_only() {
    let doc = Document::default();
    let at = |p: Point3| Frame::new(p, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let bx = block(
        &at(Point3::new(0.0, 0.0, 0.0)),
        [10.0, 0.001, 2.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let cyl = cylinder(
        &at(Point3::new(5.0, -1.0 + 1e-6, 2.0)),
        Length::from_mm(1.0),
        Length::from_mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    for (x, y, order) in [(&bx, &cyl, "block first"), (&cyl, &bx, "cylinder first")] {
        let e = boolean(x, y, BooleanOp::Union, &mut PlainCx::new().cx(&doc));
        assert!(
            matches!(
                e,
                Err(scx_boolean::BooleanError::Unsupported(
                    scx_boolean::BooleanUnsupported::TouchSpread { .. }
                ))
            ),
            "{order}: {:?}",
            e.map(|d| d.body.faces().len())
        );
    }
    let tube = PI * 2.0;
    for (x, y, op, vol) in [
        (&bx, &cyl, BooleanOp::Subtract, 0.02),
        (&cyl, &bx, BooleanOp::Subtract, tube),
        (&bx, &cyl, BooleanOp::Intersect, 0.0),
        (&cyl, &bx, BooleanOp::Intersect, 0.0),
    ] {
        let tag = format!("{op:?} {}", x.faces().len());
        let done = boolean(x, y, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        assert!((volume(&done.body) - vol).abs() <= 1e-12 * tube, "{tag}");
        assert_eq!(crate::x::removed_named(&done), 0, "{tag}");
        full_clean(&done.body, &tag);
    }
}

/// A cube of side 4 standing on its corner upside down, the corner on the underside of a slab, cut
/// across 1 under it. The tip's three walls run on in the rest's, so each pair is one face of the
/// result, named after the first operand's. Whichever comes first, the result is the cube and the
/// slab sharing one vertex, which the slab's underside holds alone (`PF7500`: with the tip second
/// its walls were read as gone, and the underside did not hold it).
#[test]
fn a_tip_set_on_its_foot_touches_the_slab_over_it_in_every_order() {
    let doc = Document::default();
    let boxed = |lo: [f64; 3], size: [f64; 3]| {
        let at = Point3::new(lo[0], lo[1], lo[2]);
        let f = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        block(&f, size.map(Length::from_mm), &doc).unwrap().body
    };
    let op = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut PlainCx::new().cx(&doc)).unwrap();
    let apex = Point3::new(0.0, 0.0, 10.0);
    // the cube's edges from the corner, down at a third of a turn from each other
    let (out, down) = ((2.0_f64 / 3.0).sqrt(), -(1.0_f64 / 3.0).sqrt());
    let along = |turn: f64| {
        let (s, c) = fmath::sin_cos(turn * 2.0 * PI / 3.0);
        Vec3::new(out * c, out * s, down)
    };
    let cube = block(
        &Frame::new(apex, along(2.0), along(1.0)).unwrap(),
        [4.0; 3].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let slab = boxed([-5.0, -5.0, 10.0], [10.0, 10.0, 4.0]);
    let over = boxed([-10.0, -10.0, 9.0], [20.0, 20.0, 1.0]);
    let tip = op(&cube, &over, BooleanOp::Intersect).body;
    let foot = op(&cube, &over, BooleanOp::Subtract).body;
    let unite = |a: &Brep, b: &Brep| op(a, b, BooleanOp::Union).body;
    for (tag, a, b) in [
        ("tip second", unite(&foot, &slab), tip.clone()),
        ("tip first", tip.clone(), unite(&foot, &slab)),
        ("foot last", unite(&slab, &tip), foot.clone()),
        ("slab last", unite(&foot, &tip), slab.clone()),
    ] {
        let done = op(&a, &b, BooleanOp::Union);
        // the touch is said where this union makes it (row PF8581): the slab and the tip, joined
        // before the foot, touch already
        let said: Vec<_> = done.report.warnings.iter().map(|w| w.kind).collect();
        match said[..] {
            [] => assert_eq!(tag, "foot last"),
            [WarningKind::Pinched { at }] => {
                assert_ne!(tag, "foot last");
                let at = Point3::new(at[0].mm(), at[1].mm(), at[2].mm());
                assert!((at - apex).length() < 1e-9, "{tag}: {at:?}");
            }
            _ => panic!("{tag}: {said:?}"),
        }
        let body = &done.body;
        assert!((volume(body) - 464.0).abs() < 1e-9, "{tag}");
        assert_eq!(body.faces().count(), 12, "{tag}");
        let there: Vec<_> = body
            .vertices()
            .filter(|v| v.point().distance(apex) < 1e-6)
            .map(scx_brep::Vertex::id)
            .collect();
        assert_eq!(there.len(), 1, "{tag}");
        let round = body
            .faces()
            .filter(|f| f.uses().any(|u| there.contains(&u.start().id())))
            .count();
        assert_eq!(round, 4, "{tag}: the cube's walls and the slab's underside");
        full_clean(body, tag);
    }
}
