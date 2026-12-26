// Written for solidcorex. Apache-2.0.
//! Point touches dipping under the other operand by less than the resolution (PF3383,
//! PF3384, Brett's 12-12 sub-resolution ruling): the piece thinner than the resolution is
//! removed, named (`FeatureRemoved`) and recorded, never refused; within what the operands
//! cannot tell apart the touch is exact and nothing is warned.
//!
//! PF3383: the block 20 x 20 x 10 of [`crate::point_touch`] and the cylinder of radius 2 leaning
//! up from its end rim's lowest point, the rim's seam vertex at that point. The seam line dips
//! with the wall and crosses the top `lift / a` along it, inside the lens the point stands for;
//! the wall's sections ran from the vertex to that crossing either side of the seam. Main
//! refused them (`LoopSense` at a lean of 2e-6, `Nesting` for the intersection at 0.1), or
//! built the union as one solid with no record, or left two shells touching at the point
//! (`ShellsTouch`). They now build as the rim with its seam elsewhere does: the lens's pieces on
//! the top are the lens, which the point holds.
//!
//! PF3384: a cube of side 5 with one corner pointing straight down, standing on the block's
//! top inside it, on its edge or at its corner, and a block whose lowest edge crosses the
//! block's top edge skew at one point. A corner a hair over the top inside it was left two
//! shells touching (`ShellsTouch`, no lone vertex); a corner under it was cut with no record.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

const R: f64 = 2.0;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn made_block(f: &Frame, size: [f64; 3]) -> Brep {
    block(f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The block 20 x 20 x 10, its top at z = 10.
fn top_block() -> Brep {
    top_block_at([0.0; 3])
}

/// [`top_block`] moved by `o`.
fn top_block_at(o: [f64; 3]) -> Brep {
    made_block(
        &frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [20.0, 20.0, 10.0],
    )
}

/// The cylinder 10 long leaning up at slope `a` from its end rim's lowest point at
/// `(5, 10, 10 + lift)`, the rim's seam vertex at that point.
fn seam_leaning(a: f64, lift: f64) -> Brep {
    seam_at(a, lift, 0.0)
}

/// The cylinder of [`seam_leaning`], its rim's seam vertex turned `phi` about its axis from
/// the lowest point.
fn seam_at(a: f64, lift: f64, phi: f64) -> Brep {
    seam_from([0.0; 3], a, lift, phi)
}

/// [`seam_at`] moved by `o`.
fn seam_from(o: [f64; 3], a: f64, lift: f64, phi: f64) -> Brep {
    let n = fmath::hypot(a, 1.0);
    let z = Vec3::new(1.0 / n, 0.0, a / n);
    let low = Vec3::new(a / n, 0.0, -1.0 / n);
    let x = low * fmath::cos(phi) + z.cross(low) * fmath::sin(phi);
    cylinder(
        &Frame::new(
            Point3::new(o[0] + 5.0, o[1] + 10.0, o[2] + 10.0 + R / n + lift),
            z,
            x,
        )
        .unwrap(),
        Length::from_mm(R),
        Length::from_mm(10.0 * n),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// A frustum of half-angle `half` degrees, widening or narrowing away from its end rim of
/// radius 2, leaning at slope `lean` from that rim's lowest point at `(6, 10, 10 + lift)`.
fn frustum(half: f64, widens: bool, lean: f64, lift: f64) -> Brep {
    let (al, sg) = (half.to_radians(), if widens { 1.0 } else { -1.0 });
    let beta = fmath::atan(lean) + sg * al;
    let (cb, sb) = (fmath::cos(beta), fmath::sin(beta));
    let into = Vec3::new(cb, 0.0, sb);
    let up = Vec3::new(-sb, 0.0, cb);
    let g = sg * fmath::tan(al);
    let h = if widens {
        6.0
    } else {
        6.0_f64.min(0.8 * R / -g)
    };
    let low = Point3::new(6.0, 10.0, 10.0 + lift);
    cone(
        &Frame::new(low + up * R, into, Vec3::new(0.0, 1.0, 0.0)).unwrap(),
        [R, R + g * h].map(Length::from_mm),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The rim cylinder of [`seam_at`] (seam at 0.05) and a pin of radius `rp`, `dist` behind
/// the touch (along -x), from 1 under the top to `5e-4` over it: the pin's pieces on the top
/// lie inside or beside the lens.
fn rim_and_pin(a: f64, lift: f64, rp: f64, dist: f64) -> Brep {
    let pin = cylinder(
        &frame([5.0 - dist, 10.0, 9.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(rp),
        Length::from_mm(1.0 + 5e-4),
        &Document::default(),
    )
    .unwrap()
    .body;
    let c = seam_at(a, lift, 0.05);
    boolean(
        &c,
        &pin,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A cube of side 5, one corner at `at`, its x and y edges rising at slope about `flat` from
/// the top, its z edge near vertical.
fn flat_corner(at: [f64; 3], flat: f64) -> Brep {
    let th = fmath::asin(flat * 2f64.sqrt());
    let (c, s) = (fmath::cos(th), fmath::sin(th));
    let u = Vec3::new(1.0, -1.0, 0.0) * 0.5f64.sqrt();
    let rot = |v: Vec3| v * c + u.cross(v) * s + u * (u.dot(v) * (1.0 - c));
    made_block(
        &Frame::new(
            Point3::new(at[0], at[1], at[2]),
            rot(Vec3::new(0.0, 0.0, 1.0)),
            rot(Vec3::new(1.0, 0.0, 0.0)),
        )
        .unwrap(),
        [5.0; 3],
    )
}

/// An L prism (blocks 5 x 2 x 5 and 2 x 5 x 5 united) turned as [`corner_down`], its reflex
/// corner's lower vertex at `at`.
fn l_prism(at: [f64; 3]) -> Brep {
    let (s2, s3, s6) = (2f64.sqrt(), 3f64.sqrt(), 6f64.sqrt());
    let z = Vec3::new(-1.0 / s6, -1.0 / s2, 1.0 / s3);
    let x = Vec3::new(s2 / s3, 0.0, 1.0 / s3);
    let off = x * 2.0 + z.cross(x) * 2.0;
    let f = frame(
        [at[0] - off.x, at[1] - off.y, at[2] - off.z],
        [z.x, z.y, z.z],
        [x.x, x.y, x.z],
    );
    let a = made_block(&f, [5.0, 2.0, 5.0]);
    let b = made_block(&f, [2.0, 5.0, 5.0]);
    boolean(
        &a,
        &b,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A cube of side 5 with one corner pointing straight down (its diagonal vertical), that
/// corner at `at`.
fn corner_down(at: [f64; 3]) -> Brep {
    let (s2, s3, s6) = (2f64.sqrt(), 3f64.sqrt(), 6f64.sqrt());
    made_block(
        &frame(
            at,
            [-1.0 / s6, -1.0 / s2, 1.0 / s3],
            [s2 / s3, 0.0, 1.0 / s3],
        ),
        [5.0; 3],
    )
}

/// A block 10 x 4 x 4 whose lowest edge runs along (0, 1, -1) through `at`, over the top
/// block's edge at y = 20, z = 10 when `at` is on it: the two edges meet at one point.
fn edge_across(at: [f64; 3]) -> Brep {
    let r2 = 0.5f64.sqrt();
    let r3 = 3f64.sqrt();
    let x = [0.0, -r2, r2];
    made_block(
        &frame(
            [at[0] - 5.0 * x[0], at[1] - 5.0 * x[1], at[2] - 5.0 * x[2]],
            [-1.0 / r3, 1.0 / r3, 1.0 / r3],
            x,
        ),
        [10.0, 4.0, 4.0],
    )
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

/// The Full check's findings on `b`: none, or exactly the one shared vertex two solids meet
/// at (`shared`, the recorded difference of PF3050).
fn full(b: &Brep, shared: bool, tag: &str) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    if shared {
        assert!(r.undecided.is_empty(), "{tag}: {r:?}");
        assert!(
            matches!(r.list[..], [Finding::VertexNotManifold { pieces: 2, .. }]),
            "{tag}: {r:?}"
        );
    } else {
        assert!(r.is_clean(), "{tag}: {r:?}");
    }
}

/// `x op y` in both orders, each giving `solids` solids of the volume `want` (`want_ba` with
/// the operands swapped), a removal named and recorded with a bound no less than `exact`
/// where `removed`, nothing warned where not, and the Full check as [`full`] reads it.
#[allow(clippy::too_many_arguments)]
fn each_order(
    x: &Brep,
    y: &Brep,
    op: BooleanOp,
    solids: usize,
    [want, want_ba]: [f64; 2],
    removed: Option<f64>,
    shared: bool,
    tag: &str,
) {
    for (p, q, want, order) in [(x, y, want, "ab"), (y, x, want_ba, "ba")] {
        let tag = format!("{tag} {op:?} {order}");
        let done: Done<_> = boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()))
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        let b = &done.body;
        assert_eq!(
            b.regions().filter(|g| g.is_solid()).count(),
            solids,
            "{tag}"
        );
        let v = if solids == 0 { 0.0 } else { volume(b) };
        assert!(
            (v - want).abs() <= 1e-12 * want.max(1.0),
            "{tag}: {v} against {want}"
        );
        if let Some(exact) = removed {
            crate::x::removal_recorded(&done, exact, &tag);
        } else {
            if solids == 2 && op == BooleanOp::Union {
                crate::x::touch_named_alone(&done, &tag);
            } else {
                assert!(
                    done.report.warnings.is_empty(),
                    "{tag}: {:?}",
                    done.report.warnings
                );
            }
            assert!(b.removed().is_empty(), "{tag}");
        }
        if solids > 0 {
            full(b, shared && op == BooleanOp::Union, &tag);
        }
    }
}

/// PF3383: the rim's seam vertex at the touch, the rim dipping under the top past what the
/// operands cannot tell apart and under the resolution, at a low lean (2e-6, main's
/// `LoopSense`), a middling one (1e-3, main's one-solid union with no record) and a steep
/// one (0.1, main's `ShellsTouch` at 1e-9 under and `Nesting` deeper). Every operation keeps
/// one side, the lens named and recorded, as with the seam elsewhere.
#[test]
fn a_rim_dipping_under_the_top_with_its_seam_at_the_touch_removes_the_lens() {
    let bx = top_block();
    for (a, lift) in [
        (2e-6, -1e-9),
        (1e-3, -1e-6),
        (1e-3, -5e-6),
        (0.1, -1e-9),
        (0.1, -1e-6),
        (0.1, -5e-6),
    ] {
        let c = seam_leaning(a, lift);
        let vc = PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        let tag = format!("a {a:e} lift {lift:e}");
        let on = |op, solids, want| each_order(&bx, &c, op, solids, want, Some(0.0), false, &tag);
        on(BooleanOp::Union, 2, [4000.0 + vc; 2]);
        on(BooleanOp::Subtract, 1, [4000.0, vc]);
        on(BooleanOp::Intersect, 0, [0.0; 2]);
    }
}

/// The tip of the cube's corner past the top by `d`: slices `3 sqrt(3) / 2 h^2` at `h`.
fn tip(d: f64) -> f64 {
    3f64.sqrt() / 2.0 * d * d * d
}

/// PF3384: the cube's corner inside the top. Over it (1e-9, 1e-6) or on it within what the
/// operands cannot tell apart, an exact touch: the union two solids sharing a lone vertex in
/// the top, Full clean, nothing warned (main: `ShellsTouch`). Under it past that (1e-12 to
/// 5e-6), the tip past the top is gone, named and recorded (main: no record, and
/// `ShellsTouch` at 5e-6).
#[test]
fn a_cube_corner_on_a_blocks_top_builds_the_touch_and_records_a_dip() {
    let bx = top_block();
    for lift in [0.0, 1e-9, 1e-6, -1e-12, -1e-9, -1e-6, -5e-6] {
        let k = corner_down([10.0, 10.0, 10.0 + lift]);
        let removed = (lift < 0.0).then(|| tip(-lift));
        let tag = format!("corner on the top, lift {lift:e}");
        let on = |op, solids, want| each_order(&bx, &k, op, solids, want, removed, false, &tag);
        on(BooleanOp::Union, 2, [4125.0; 2]);
        on(BooleanOp::Subtract, 1, [4000.0, 125.0]);
        on(BooleanOp::Intersect, 0, [0.0; 2]);
    }
}

/// A post crosses the top and bottom, while a second solid dips its corner
/// into the top. The post's section ends lie outside the tip in either order.
#[test]
fn a_corner_dip_survives_sections_elsewhere_on_the_face() {
    let slab = top_block();
    let post = made_block(
        &frame([2.0, 2.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [2.0, 2.0, 12.0],
    );
    let depth = 1e-6;
    let corner = corner_down([13.0, 13.0, 10.0 - depth]);
    let pair = boolean(
        &post,
        &corner,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    // The overlap is just 2 x 2 x 10 once the sub-resolution tip is removed.
    for (op, solids, volume) in [
        (BooleanOp::Union, 2, 4000.0 + 8.0 + 125.0),
        (BooleanOp::Intersect, 1, 40.0),
    ] {
        each_order(
            &slab,
            &pair,
            op,
            solids,
            [volume; 2],
            Some(tip(depth)),
            false,
            "corner and post",
        );
    }
}

/// PF3384: the cube's corner on the block's corner, under it by 1e-12 to 5e-6: the tip past
/// the top is named and recorded (main: none). The union keeps the two solids sharing the one
/// vertex (PF3050's recorded form).
#[test]
fn a_cube_corner_dipping_at_a_blocks_corner_records_the_tip() {
    let bx = top_block();
    for lift in [-1e-12, -1e-9, -1e-6, -5e-6] {
        let k = corner_down([20.0, 20.0, 10.0 + lift]);
        let tag = format!("corner on the corner, lift {lift:e}");
        let removed = Some(0.0);
        let on = |op, solids, want| each_order(&bx, &k, op, solids, want, removed, true, &tag);
        on(BooleanOp::Union, 2, [4125.0; 2]);
        on(BooleanOp::Subtract, 1, [4000.0, 125.0]);
        on(BooleanOp::Intersect, 0, [0.0; 2]);
    }
}

/// PF3384: a block's edge crossing the top block's edge skew at one point, exactly: the union
/// two solids sharing the one vertex (PF3050's recorded form), nothing warned; the other
/// operations keep one side whole.
#[test]
fn an_edge_crossing_a_blocks_edge_at_one_point_unites_at_one_vertex() {
    let bx = top_block();
    let k = edge_across([10.0, 20.0, 10.0]);
    let tag = "edge across the edge";
    let on = |op, solids, want| each_order(&bx, &k, op, solids, want, None, true, tag);
    on(BooleanOp::Union, 2, [4160.0; 2]);
    on(BooleanOp::Subtract, 1, [4000.0, 160.0]);
    on(BooleanOp::Intersect, 0, [0.0; 2]);
}

/// 12-10 (e): a lens whose dip is at the resolution (`1e-5`) is no lens under it, so nothing
/// is removed there: the rim leaning 0.1 and 0.5 with its seam at every angle about the touch,
/// and a frustum leaning `1e-2` at half-angles 5 (widening), 15 (narrowing), 45 (widening) and
/// 60 (narrowing). Each builds as main does (some refused, `Trace`; some built with the dip
/// cut) and none records a removal.
#[test]
fn a_lens_at_the_resolution_is_kept() {
    let bx = top_block();
    let lift = -1e-5;
    let mut cases: Vec<(String, Brep)> = Vec::new();
    for a in [0.1, 0.5] {
        for phi in [PI / 2.0, 0.0, 0.05, 1e-3] {
            cases.push((format!("rim {a:e} seam {phi:e}"), seam_at(a, lift, phi)));
        }
    }
    for (half, widens) in [(5.0, true), (15.0, false), (45.0, true), (60.0, false)] {
        cases.push((
            format!("frustum {half} widens {widens}"),
            frustum(half, widens, 1e-2, lift),
        ));
    }
    for (tag, c) in &cases {
        for op in [BooleanOp::Union, BooleanOp::Subtract] {
            for (p, q, order) in [(&bx, c, "ab"), (c, &bx, "ba")] {
                if let Ok(done) = boolean(p, q, op, &mut PlainCx::new().cx(&Document::default())) {
                    assert!(
                        done.body.removed().is_empty(),
                        "{tag} {op:?} {order}: {:?}",
                        done.report.warnings
                    );
                }
            }
        }
    }
}

/// PF3383: a pin beside the lens is no piece of it. The rim (seam at 0.05) and a pin of
/// radius `2e-4`, `8e-4` or `3e-3` behind the touch, through the top with its stub `5e-4`
/// over it: the pin's sections with the top stay, so the stub is kept in every operation,
/// each Full clean (the tip before had dropped the pin's pieces with the lens: `FacesCross`).
#[test]
fn a_pin_beside_the_lens_keeps_its_stub() {
    let bx = top_block();
    let rp: f64 = 2e-4;
    let (inside, stub) = (PI * rp * rp, PI * rp * rp * 5e-4);
    for a in [1e-3, 0.1] {
        let vc = PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        for lift in [-1e-6, -9e-6] {
            for dist in [8e-4, 3e-3] {
                let c = rim_and_pin(a, lift, rp, dist);
                let tag = format!("pin a {a:e} lift {lift:e} at {dist:e}");
                for (op, want) in [
                    (BooleanOp::Union, [4000.0 + vc + stub; 2]),
                    (BooleanOp::Subtract, [4000.0 - inside, vc + stub]),
                    (BooleanOp::Intersect, [inside; 2]),
                ] {
                    for (p, q, want, order) in [(&bx, &c, want[0], "ab"), (&c, &bx, want[1], "ba")]
                    {
                        let tag = format!("{tag} {op:?} {order}");
                        let done = boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()))
                            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                        // Within the dip's sliver (under `1e-9`), cut where the lens stays.
                        let v = volume(&done.body);
                        assert!((v - want).abs() <= 1e-9, "{tag}: {v} against {want}");
                        full(&done.body, false, &tag);
                    }
                }
            }
        }
    }
}

/// PF3383: the rim's seam vertex `1e-3` round from the lowest point, inside the lens (it
/// rests on the top a hair over the dip): the lens is held at the vertex, its gap reaching
/// over the dip, so the union is Full clean with the lens removed and recorded (the tip
/// before left a second vertex within the first's gap: `VerticesWithinCoincidence`, and main
/// refused the deeper ones, `Trace`).
#[test]
fn a_seam_beside_the_touch_unites_clean() {
    let bx = top_block();
    for (a, lift) in [
        (0.5, -1e-6),
        (0.5, -5e-6),
        (0.5, -9.9e-6),
        (0.1, -1e-6),
        (1e-3, -1e-6),
        (2e-6, -1e-8),
    ] {
        let c = seam_at(a, lift, 1e-3);
        let vc = PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        let tag = format!("seam 1e-3, a {a:e} lift {lift:e}");
        for (p, q, order) in [(&bx, &c, "ab"), (&c, &bx, "ba")] {
            let tag = format!("{tag} {order}");
            let done = boolean(
                p,
                q,
                BooleanOp::Union,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let v = volume(&done.body);
            let want = 4000.0 + vc;
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
            crate::x::removal_recorded(&done, 0.0, &tag);
            full(&done.body, false, &tag);
        }
    }
}

/// PF3384: a corner records a dip only where it removes one. An L prism's reflex corner on
/// the top (its edges' cone not convex toward its material) records nothing, and a cube's
/// corner `1e-3` inside the top's edge, its x and y edges rising from the top at slope `1e-6`
/// (along it within the zone for 5), only the sliver along those edges main records: the tip
/// before recorded a ball as wide as the corner's edges reached as well (bounds to `1e17` in
/// other cases).
#[test]
fn a_corner_that_removes_nothing_records_nothing() {
    let bx = top_block();
    let mut cases = vec![(
        "flat corner by the edge".to_owned(),
        1,
        flat_corner([10.0, 20.0 - 1e-3, 10.0 - 1e-9], 1e-6),
    )];
    for lift in [-1e-9, -1e-6, -5e-6] {
        cases.push((
            format!("L prism lift {lift:e}"),
            0,
            l_prism([10.0, 10.0, 10.0 + lift]),
        ));
    }
    for (tag, records, c) in &cases {
        for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
            for (p, q, order) in [(&bx, c, "ab"), (c, &bx, "ba")] {
                let tag = format!("{tag} {op:?} {order}");
                let done = boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()))
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                assert_eq!(
                    done.body.removed().len(),
                    *records,
                    "{tag}: {:?}",
                    done.report.warnings
                );
                if done.body.regions().any(scx_brep::Region::is_solid) {
                    full(&done.body, false, &tag);
                }
            }
        }
    }
}

/// 12-10 (e) away from the origin: the depth's bracket is read at the operands' largest
/// coordinate, not at the touch's local size. The block and the rim (leaning 0.5, its seam
/// `1e-3` round from the low point) and the cube's corner on the top, at the origin and moved
/// to `(1e3, -1e3, 1e3)` and `(1e5, -1e5, 1e5)`. At the zone (`1e-5` under) nothing is
/// removed or recorded in any operation (the tip before read the rim's bracket at the local
/// size, about `5e-14` wide against a cancellation of about `1e-11` at `1e5`, and removed and
/// recorded the lens in every row there). Under it the lens (`9.9e-6`) and the corner's tip
/// (`5e-6`; deeper, its edges' crossings stand apart and the corner is no tip the point holds)
/// are removed and recorded in every operation.
#[test]
fn a_dip_at_the_zone_is_kept_away_from_the_origin() {
    for o in [[0.0; 3], [1e3, -1e3, 1e3], [1e5, -1e5, 1e5]] {
        let bx = top_block_at(o);
        let corner = |lift: f64| corner_down([o[0] + 10.0, o[1] + 10.0, o[2] + 10.0 + lift]);
        for (rim, sunk) in [(-1e-5, -1e-5), (-9.9e-6, -5e-6)] {
            let under = rim > -1e-5;
            let cases = [
                ("rim", rim, seam_from(o, 0.5, rim, 1e-3)),
                ("corner", sunk, corner(sunk)),
            ];
            for (what, lift, c) in &cases {
                for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
                    for (p, q, order) in [(&bx, c, "ab"), (c, &bx, "ba")] {
                        let tag = format!("{what} at {:e} lift {lift:e} {op:?} {order}", o[0]);
                        let r = boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()));
                        if under {
                            let done = r.unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                            crate::x::removal_recorded(&done, 0.0, &tag);
                        } else if let Ok(done) = r {
                            assert!(
                                done.body.removed().is_empty(),
                                "{tag}: {:?}",
                                done.report.warnings
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The lens a rim dipping by `d` at slope `a` leaves under the top: at `s` along the axis the
/// wall's lowest ruling is `h = d n - a s` under it along the radius (`n` the slope's
/// hypotenuse), a segment of area about `4/3 sqrt(2 R) h^(3/2)`. That is the leading order in
/// `h / R` (at most 2e-5 here); integrated, `8/15 sqrt(2 R) (d n)^(5/2) / a`.
fn rim_lens(a: f64, d: f64) -> f64 {
    let dn = d * fmath::hypot(a, 1.0);
    8.0 / 15.0 * (2.0 * R).sqrt() * dn * dn * dn.sqrt() / a
}

/// The rim dipping by the resolution and just past it, its seam vertex at the touch, beside
/// it and far round. Every operation builds in both orders, Full clean, at the closed form:
/// the block less the lens, the cylinder less it, their union one solid and their common part
/// the lens. (solidcore gives the whole block for the common part with the seam at the touch,
/// and nothing, a refusal or a body failing its own check elsewhere: docs/12
/// `rim-dip-at-resolution-wrong-solid`.)
#[test]
fn a_rim_dipping_past_the_resolution_builds_wherever_its_seam_stands() {
    let bx = top_block();
    let mut bad = Vec::new();
    for a in [0.1, 0.5] {
        for d in [1.01e-5, 2e-5] {
            for phi in [0.0, 1e-3, 0.05, PI / 2.0, PI] {
                let c = seam_at(a, -d, phi);
                let (vc, lens) = (PI * R * R * 10.0 * fmath::hypot(a, 1.0), rim_lens(a, d));
                for (op, ba, want) in [
                    (BooleanOp::Union, false, 4000.0 + vc - lens),
                    (BooleanOp::Union, true, 4000.0 + vc - lens),
                    (BooleanOp::Subtract, false, 4000.0 - lens),
                    (BooleanOp::Subtract, true, vc - lens),
                    (BooleanOp::Intersect, false, lens),
                    (BooleanOp::Intersect, true, lens),
                ] {
                    let (p, q) = if ba { (&c, &bx) } else { (&bx, &c) };
                    let tag = format!("a {a} dip {d:e} seam {phi} {op:?} ba {ba}");
                    let done = match boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()))
                    {
                        Ok(done) => done,
                        Err(e) => {
                            bad.push(format!("{tag}: {e:?}"));
                            continue;
                        }
                    };
                    let solids = done.body.regions().filter(|g| g.is_solid()).count();
                    let v = if solids == 0 { 0.0 } else { volume(&done.body) };
                    // Just past the resolution, with the seam 1e-3 round, the seam's crossing
                    // of the lens is one with a corner of it within the resolution, and the
                    // lens is 0.2% (leaning 0.1) and 4.7% (0.5) small. The 10% is a regression
                    // envelope over that, not a derived bound.
                    let tol = match op {
                        BooleanOp::Intersect if d < 2e-5 => 0.1 * lens,
                        BooleanOp::Intersect => 1e-3 * lens,
                        _ => 1e-12 * want,
                    };
                    // Positive comparisons: a volume that is no number fails them.
                    let right = v.is_finite() && v > 0.0 && (v - want).abs() <= tol;
                    let check = scx_check::check(
                        &done.body,
                        &mut PlainCx::new().cx(&Document::default()),
                        Scope::Full,
                    )
                    .unwrap();
                    if solids != 1 || !right || !check.is_clean() || !done.body.removed().is_empty()
                    {
                        bad.push(format!(
                            "{tag}: {solids} solids, {v:e} against {want:e}, removed {}, {check:?}",
                            done.body.removed().len()
                        ));
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} bad:\n{}", bad.len(), bad.join("\n"));
}

/// A cube wholly inside a block or a cylinder, its one corner on the other's skin from within
/// (PF7363, review 1241P): the difference keeps the skin and the cavity's walls both, meeting
/// at that point, one vertex they share, on a flat face and on a curved one. The other operations
/// keep one of the two boundaries and hold no touch.
#[test]
fn a_cavitys_corner_on_the_skin_from_within_is_one_vertex_of_both() {
    let at = [10.0, 10.0, 10.0];
    let cube = corner_down(at);
    let wide = made_block(
        &frame([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [20.0, 20.0, 20.0],
    );
    let round = cylinder(
        &frame([-10.0, 10.0, 20.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(10.0),
        Length::from_mm(40.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    for (name, outer, whole) in [("block", &wide, 8000.0), ("cylinder", &round, 4000.0 * PI)] {
        for (op, a, b, want, faces) in [
            (BooleanOp::Subtract, outer, &cube, whole - 125.0, 4),
            (BooleanOp::Intersect, outer, &cube, 125.0, 3),
            (BooleanOp::Union, outer, &cube, whole, 0),
        ] {
            let what = format!("{name} {op:?}");
            let done = boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let v = volume(&done.body);
            assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} {want}");
            assert!(done.body.removed().is_empty(), "{what}");
            let check = scx_check::check(
                &done.body,
                &mut PlainCx::new().cx(&Document::default()),
                Scope::Full,
            )
            .unwrap();
            assert!(check.is_clean(), "{what}: {check:?}");
            // Emptied and filled again it is the same solid: the cavity's one vertex on the skin
            // does not make the two one boundary.
            let mut d = done.body.edit();
            for r in done.body.regions().filter(|r| r.is_solid()) {
                d.region_mut(r.id()).unwrap().solid = false;
            }
            let empty = d.finish(&Document::default()).unwrap().0;
            let filled = empty.fill_closed_shells(&Document::default()).unwrap();
            let v = volume(&filled);
            assert!((v - want).abs() <= 1e-9 * want, "{what} filled: {v} {want}");
            let there: Vec<_> = done
                .body
                .vertices()
                .filter(|v| v.point().distance(Point3::new(at[0], at[1], at[2])) < 1e-9)
                .collect();
            assert_eq!(there.len(), usize::from(faces > 0), "{what}");
            for v in there {
                let round: std::collections::BTreeSet<_> = v
                    .edges()
                    .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                    .collect();
                assert_eq!(round.len(), faces, "{what}");
            }
        }
    }
}
