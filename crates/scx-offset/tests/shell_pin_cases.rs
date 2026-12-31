// Written for solidcorex. Apache-2.0.
//! The pin's #25013 shell: a block rounded by a ball, shelled closed (area ledger-offset-8).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

fn up(at: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The volume of the box `[-a, a] x [-b, b] x [-c, c]` intersected with the ball of radius `r`,
/// both about the origin: each slice at height `z` is the rectangle cut by the disc of radius
/// `rho = sqrt(r^2 - z^2)`, of area `4 int_0^min(a, rho) min(b, sqrt(rho^2 - x^2)) dx`, closed
/// by `int sqrt(rho^2 - x^2) dx = x sqrt(rho^2 - x^2) / 2 + rho^2 asin(x / rho) / 2`, and the
/// slices are summed by Simpson's rule over `n` steps (the pin's `box_ball_volume`).
fn box_ball_volume(a: f64, b: f64, c: f64, r: f64, n: usize) -> f64 {
    let slice = |z: f64| {
        let rho2 = r * r - z * z;
        if rho2 <= 0.0 {
            return 0.0;
        }
        let rho = rho2.sqrt();
        let f = |x: f64| {
            x * (rho2 - x * x).max(0.0).sqrt() / 2.0 + rho2 * asin((x / rho).min(1.0)) / 2.0
        };
        let top = a.min(rho);
        if rho <= b {
            return 4.0 * f(top);
        }
        let xb = (rho2 - b * b).sqrt();
        if top <= xb {
            4.0 * b * top
        } else {
            4.0 * (b * xb + f(top) - f(xb))
        }
    };
    let lo = -c.min(r);
    let hi = c.min(r);
    let h = (hi - lo) / n as f64;
    let mut sum = slice(lo) + slice(hi);
    for i in 1..n {
        sum += slice(lo + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

fn block_in_ball(r: f64) -> Brep {
    let doc = Document::default();
    let block = scx_make::block(
        &up([-30.0, -20.0, 0.0]),
        [60.0, 40.0, 25.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&up([0.0, 0.0, 12.5]), mm(r), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&block, &ball, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The shell of [`block_in_ball`] at `t`, against the pin's closed form: built, solid and
/// within 1e-6 of the difference of the two boxes-in-balls (the pin's bar).
fn shells_to_its_inset(t: f64) {
    let r = 35.75;
    let outer = box_ball_volume(30.0, 20.0, 12.5, r, 200_000);
    let want = outer - box_ball_volume(30.0 - t, 20.0 - t, 12.5 - t, r - t, 200_000);
    let b = block_in_ball(r);
    assert!(rel(vol(&b), outer) <= 1e-9, "{} {outer}", vol(&b));
    let s = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx).map(|d| d.body))
        .unwrap_or_else(|e| panic!("wall {t}: {e:?}"));
    solid(&s);
    assert!(rel(vol(&s), want) <= 1e-6, "wall {t}: {} {want}", vol(&s));
}

/// The pin's #25013 (`a_block_rounded_by_a_ball_shells_to_its_inset`): the 60 x 40 x 25 block
/// intersected with a ball of radius 35.75 about its centre (a convex body: the block with its
/// vertical edges and corners shaved), shelled closed at `t`. The points at least `t` inside a
/// convex body are the block inset by `t` intersected with the ball of radius 35.75 - `t`, so
/// the shell is the difference of the two boxes-in-balls ([`box_ball_volume`]). At 0.5 the
/// pin's 4714.624022 checks the quadrature. Below 0.7917 the inset sides do not meet across
/// the ball's band.
#[test]
fn a_block_rounded_by_a_ball_shells_to_its_inset() {
    let r = 35.75;
    let at = |t: f64| {
        box_ball_volume(30.0, 20.0, 12.5, r, 200_000)
            - box_ball_volume(30.0 - t, 20.0 - t, 12.5 - t, r - t, 200_000)
    };
    assert!((at(0.5) - 4714.624022).abs() < 1e-5, "{}", at(0.5));
    for t in [0.5, 0.8] {
        shells_to_its_inset(t);
    }
}

/// #25013 past 0.7917: the inset sides meet again across the ball's band at mid-height, so
/// each corner's band of the inset comes apart in two and the sides meet along a new edge
/// between them. The pin builds both (its `crossing_loops` split of a loop that crosses
/// itself and `p1::inverted_cell_faces`). The shell builds them from the offset's refusal;
/// the solid offset itself in `a_block_rounded_by_a_ball_offsets_inward_past_its_band`.
#[test]
fn a_block_rounded_by_a_ball_shells_past_its_band() {
    for t in [2.4, 3.0] {
        shells_to_its_inset(t);
    }
}

/// The pin's #25013 inset as SolidCraft's solid offset asks it (`offset_solid`, every face
/// moved in by `t` with the faces extended), against the pin's recorded volumes
/// (`offset_solid`, which equal the closed form `box_ball(30 - t, 20 - t, 12.5 - t,
/// 35.75 - t)` to 4e-16): the body is proved the intersection of its faces' sides, so the
/// inset is the intersection of the moved sides (PF1947), at 0.8 just past where the inset
/// sides meet again across the ball's band (0.7917) and at 2.4 and 3.0 well past it, and at
/// 0.5 short of it. Every inset face comes from the faces whose moved side it lies on.
#[test]
fn a_block_rounded_by_a_ball_offsets_inward_past_its_band() {
    let r = 35.75;
    let b = block_in_ball(r);
    for (t, pin) in [
        (0.5, 55_112.352_130_649_175),
        (0.8, 52_392.619_046_131_74),
        (2.4, 39_240.537_998_641_055),
        (3.0, 34_882.124_100_135_115),
    ] {
        let want = box_ball_volume(30.0 - t, 20.0 - t, 12.5 - t, r - t, 200_000);
        assert!(rel(want, pin) <= 1e-9, "wall {t}: {want} {pin}");
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(-t))).collect();
        let done = with_cx(|cx| scx_offset::offset_faces(&b, &asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("wall {t}: {e:?}"));
        solid(&done.body);
        assert!(
            rel(vol(&done.body), pin) <= 1e-6,
            "wall {t}: {} {pin}",
            vol(&done.body)
        );
        for f in done.body.faces() {
            assert!(
                done.changes
                    .faces
                    .origins(f.id())
                    .is_some_and(|o| !o.as_slice().is_empty()),
                "wall {t}: face {:?} has no origin",
                f.id()
            );
        }
    }
}

/// #25013's body moved in deeper, where the pin's `offset_solid` refuses (status 1001 from 4
/// on, 3.5 builds; probe at 303f928276; `ball-trimmed-block-deep-inset-refused`): the points at least
/// `t` inside a convex body are its moved sides' intersection, so the inset is
/// `box_ball(30 - t, 20 - t, 12.5 - t, 35.75 - t)` until the slab's height 25 - 2t is gone.
/// Past the inradius 12.5 the moved sides hold nothing: the proved reading (PF1947) refuses it,
/// and the room test names it [`OffsetError::NoRoom`], as the pin's `offset_faces` refuses it
/// (probe 12-15 at 12.6 and 20; `NoSolid` until PF4533).
#[test]
fn a_block_rounded_by_a_ball_offsets_inward_to_nothing_past_its_inradius() {
    let r = 35.75;
    let b = block_in_ball(r);
    let asks = |t: f64| -> Vec<_> { b.faces().map(|f| (f.id(), mm(-t))).collect() };
    for t in [4.0, 6.0, 12.0] {
        let want = box_ball_volume(30.0 - t, 20.0 - t, 12.5 - t, r - t, 200_000);
        let done = with_cx(|cx| scx_offset::offset_faces(&b, &asks(t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("wall {t}: {e:?}"));
        solid(&done.body);
        assert!(
            rel(vol(&done.body), want) <= 1e-6,
            "wall {t}: {} {want}",
            vol(&done.body)
        );
    }
    for t in [12.6, 20.0] {
        let made = with_cx(|cx| scx_offset::offset_faces(&b, &asks(t), Join::Extend, cx));
        assert!(
            matches!(made, Err(OffsetError::NoRoom { .. })),
            "wall {t}: {:?}",
            made.map(|d| vol(&d.body))
        );
    }
}

/// The pin's `box_with_a_lofted_tunnel`: a block with a tunnel lofted through three circles
/// cut out of it, from its floor (z = 0) to its side x = 69.
fn box_with_a_lofted_tunnel() -> Brep {
    use scx_make::loft::{Loft, LoftRules, Section, loft};
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, UnitVec2};
    use scx_planar::Segment;

    let circle = |c: [f64; 3], axis: [f64; 3], reference: [f64; 3], radius: f64, start: f64| {
        let frame = Frame::new(
            Point3::new(c[0], c[1], c[2]),
            Vec3::new(axis[0], axis[1], axis[2]),
            Vec3::new(reference[0], reference[1], reference[2]),
        )
        .unwrap();
        let seam = UnitVec2::from_angle(start).unwrap();
        Section::new(
            frame,
            vec![Segment::circle_from(
                Point2::new(0.0, 0.0),
                radius,
                seam,
                Sense::Forward,
            )],
        )
    };
    let sections = [
        circle(
            [4.0, -5.0, 0.0],
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
            16.0,
            -PI / 2.0,
        ),
        circle(
            [27.538758280222268, -5.747400290549194, 22.90676338109267],
            [-0.48358862132842667, 0.0, -0.8752954046044522],
            [0.0, 1.0, 0.0],
            13.503737308981044,
            -2.0 * PI,
        ),
        circle(
            [69.0, -4.5, 34.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            11.067971810589327,
            -2.0 * PI,
        ),
    ];
    let doc = Document::default();
    let tunnel = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let block = scx_make::block(
        &up([-21.5, -30.5, 0.0]),
        [90.5, 52.0, 50.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&block, &tunnel, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The plane face of `b` through `p`.
fn plane_through(b: &Brep, p: [f64; 3]) -> scx_brep::FaceId {
    use scx_surface::Surface;
    let p = Point3::new(p[0], p[1], p[2]);
    let found: Vec<_> = b
        .faces()
        .filter(|f| {
            let Surface::Plane(s) = f.surface() else {
                return false;
            };
            let z = s.frame().z().as_vec();
            (p - s.frame().origin()).dot(z).abs() < 1e-9
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{p:?}");
    found[0]
}

/// [`box_with_a_lofted_tunnel`] shelled `t` inward, open at the plane face through `open`:
/// one solid, with the pin's `counts`.
fn tunnel_shells(open: [f64; 3], t: f64, counts: [usize; 3]) {
    let b = box_with_a_lofted_tunnel();
    let o = plane_through(&b, open);
    let s = with_cx(|cx| shell(&b, &[o], mm(-t), Join::Extend, cx).map(|d| d.body))
        .unwrap_or_else(|e| panic!("{open:?} t {t}: {e:?}"));
    assert_eq!(
        [s.faces().count(), s.edges().count(), s.vertices().count()],
        counts,
        "{open:?} t {t}"
    );
    solid(&s);
}

const FLOOR: [f64; 3] = [60.0, -25.0, 0.0];
const TOP: [f64; 3] = [60.0, -25.0, 50.0];
const SIDE: [f64; 3] = [69.0, -25.0, 10.0];

/// The pin's #14062 and #17608 (`a_box_with_a_lofted_tunnel_shells_open_at_its_floor_or_top`,
/// `a_box_with_a_lofted_tunnel_shelled_passes_the_full_check`): the box with a lofted tunnel
/// shelled with its floor, top or side open. The pin's #17608 moved the rim's vertex onto the
/// offset loft's net seam (its `closed_rims_on_seam`), where the net replaced the implicit
/// offset and left the vertex up to 8.5e-7 beside the seam. scx puts the loft's offset on its
/// net from the start, on the loft's own uv, with the seam the net's own iso curve
/// (`spline_rim`), so the rim's vertex is the seam's end. Floor or side open: 14 faces (the
/// side's ring round the tunnel); top open: 13; 30 edges, 20 vertices (the pin's counts).
/// One case of each opening; the rest are [`a_box_with_a_lofted_tunnel_shells_at_every_wall`].
#[test]
fn a_box_with_a_lofted_tunnel_shells() {
    tunnel_shells(FLOOR, 1.0, [14, 30, 20]);
    tunnel_shells(TOP, 2.0, [13, 30, 20]);
    tunnel_shells(SIDE, 0.5, [14, 30, 20]);
}

/// The pin's other four walls of the same tests. Each shell takes about 30 s on the test
/// profile (the pin's about 5 s, release), so they are not in the default run (slow-down
/// reported with this slice).
#[test]
#[ignore = "slow: about 30 s a shell"]
fn a_box_with_a_lofted_tunnel_shells_at_every_wall() {
    for (open, t, faces) in [
        (FLOOR, 2.0, 14),
        (TOP, 1.0, 13),
        (SIDE, 1.0, 14),
        (SIDE, 2.0, 14),
    ] {
        tunnel_shells(open, t, [faces, 30, 20]);
    }
}
/// The pin's #15480 (`revolved_spline_adapter_outside_shell_and_wall_offset`): a full-turn
/// revolved diameter adapter, two cylinders joined by a G1-tangent cubic Bezier, its three
/// walls offset together by +3 and -3, against the exact parallel curve's frustum integral.
#[test]
fn a_revolved_spline_adapter_offsets_its_walls() {
    use core::f64::consts::PI;
    use scx_make::Turn;
    use scx_num::vector2d::Point2;
    use scx_offset::offset_faces;
    use scx_planar::{Region, Segment};
    use scx_surface::Surface;
    let p0 = [25.0_f64, 20.0];
    let p1 = [25.000_000_000_008_5_f64, 31.040_685_563_571_63];
    let p2 = [15.0_f64, 44.959_314_436_428_37];
    let p3 = [15.0_f64, 60.0];
    let pt = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let doc = Document::default();
    let segs = vec![
        Segment::line(pt([0.0, 0.0]), pt([25.0, 0.0])),
        Segment::line(pt([25.0, 0.0]), pt(p0)),
        Segment::Cubic {
            start: pt(p0),
            c1: pt(p1),
            c2: pt(p2),
            end: pt(p3),
        },
        Segment::line(pt(p3), pt([15.0, 80.0])),
        Segment::line(pt([15.0, 80.0]), pt([0.0, 80.0])),
        Segment::line(pt([0.0, 80.0]), pt([0.0, 0.0])),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = scx_make::revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let want = |d: f64| -> f64 {
        let v_cyl = PI * ((25.0 + d) * (25.0 + d) * 20.0 + (15.0 + d) * (15.0 + d) * 20.0);
        let steps = 4000_usize;
        let eval_off = |i: usize| -> (f64, f64) {
            let t = i as f64 / steps as f64;
            let u = 1.0 - t;
            let (u2, t2) = (u * u, t * t);
            let r = u2 * u * p0[0] + 3.0 * u2 * t * p1[0] + 3.0 * u * t2 * p2[0] + t2 * t * p3[0];
            let z = u2 * u * p0[1] + 3.0 * u2 * t * p1[1] + 3.0 * u * t2 * p2[1] + t2 * t * p3[1];
            let dr =
                3.0 * (u2 * (p1[0] - p0[0]) + 2.0 * u * t * (p2[0] - p1[0]) + t2 * (p3[0] - p2[0]));
            let dz =
                3.0 * (u2 * (p1[1] - p0[1]) + 2.0 * u * t * (p2[1] - p1[1]) + t2 * (p3[1] - p2[1]));
            let ds = (dr * dr + dz * dz).sqrt();
            (r + d * (dz / ds), z - d * (dr / ds))
        };
        let mut v = 0.0;
        let mut prev = eval_off(0);
        for i in 1..=steps {
            let cur = eval_off(i);
            v += (PI / 3.0) * (cur.1 - prev.1) * (prev.0 * prev.0 + prev.0 * cur.0 + cur.0 * cur.0);
            prev = cur;
        }
        v_cyl + v
    };
    let base = want(0.0);
    assert!((vol(&body) - base).abs() < 1e-2, "{} {base}", vol(&body));
    let (walls, caps): (Vec<_>, Vec<_>) = body
        .faces()
        .partition(|f| !matches!(f.surface(), Surface::Plane(_)));
    let ids = |v: &[scx_brep::Face<'_>]| v.iter().map(|f| f.id()).collect::<Vec<_>>();
    let (walls, caps) = (ids(&walls), ids(&caps));
    assert_eq!((walls.len(), caps.len()), (3, 2));
    let moved = |b: &Brep, faces: &[scx_brep::FaceId], d: f64| {
        let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
        with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{d}: {e:?}"))
            .body
    };
    let minus = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    // The walls +3 and -3: the spline's offset on its net, the cylinders' on theirs, met at
    // their tangent circles (`crate::smooth::moved_edges`, PF81).
    let outer = moved(&body, &walls, 3.0);
    solid(&outer);
    assert!(
        (vol(&outer) - want(3.0)).abs() < 1e-2,
        "{} {}",
        vol(&outer),
        want(3.0)
    );
    let inner = moved(&body, &walls, -3.0);
    solid(&inner);
    assert!(
        (vol(&inner) - want(-3.0)).abs() < 1e-2,
        "{} {}",
        vol(&inner),
        want(-3.0)
    );
    // The outside shell: the walls +3 less the body with its caps pushed out 7.
    let shelled = minus(&outer, &moved(&body, &caps, 7.0));
    solid(&shelled);
    let v = vol(&shelled);
    assert!((v - (want(3.0) - base)).abs() < 1e-2, "{v}");
    // The inward shell: the body less the walls -3 with their caps pushed out 7.
    let inner_caps: Vec<_> = inner
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(inner_caps.len(), 2);
    let shelled = minus(&body, &moved(&inner, &inner_caps, 7.0));
    solid(&shelled);
    let v = vol(&shelled);
    assert!((v - (base - want(-3.0))).abs() < 1e-2, "{v}");
}

/// The pin's #22792 / #26643 cut sphere: a ball r 20 cut flat at z = 12 (the flat r 16), a
/// notch r 2 from z = 0 up through the flat's rim, centred 16 from the axis at `deg` round it.
fn notched_cut_sphere(deg: f64) -> (Brep, scx_brep::FaceId) {
    let doc = Document::default();
    let ball = scx_make::sphere(&up([0.0; 3]), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let lid = scx_make::block(
        &up([-30.0, -30.0, 12.0]),
        [60.0, 60.0, 20.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = with_cx(|cx| boolean(&ball, &lid, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (s, c) = sin_cos(deg * PI / 180.0);
    let notch = scx_make::cylinder(
        &up([16.0 * c, 16.0 * s, 0.0]),
        mm(2.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&cut, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let flat = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(p)
                if (p.frame().origin().z - 12.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    (b, flat)
}

/// The pin's `a_cut_sphere_notched_beside_its_seam_names_how_the_seam_meets_its_boundary`
/// (#22792, #26643): the cut sphere shelled 1.6 inward with the flat open. The pin refuses it
/// at every angle it was probed at (303f928276: -10.742 and 10.742 degrees, the notch 3 along
/// the rim from the sphere's seam, the seam lost; 45, 90 and 180, a gap in its loops). The part
/// is the same at every angle round the axis, so the shells built here must be one solid of one
/// volume. The pin's #26643 change, its retry's refusal reported after the first one, has no
/// case where the shell builds.
#[test]
fn a_cut_sphere_notched_beside_its_seam_shells_alike_round_its_axis() {
    let built: Vec<f64> = [-10.742, 45.0, 90.0]
        .into_iter()
        .map(|deg| {
            let (b, flat) = notched_cut_sphere(deg);
            let s = with_cx(|cx| shell(&b, &[flat], mm(-1.6), Join::Extend, cx).map(|d| d.body))
                .unwrap_or_else(|e| panic!("{deg}: {e:?}"));
            solid(&s);
            vol(&s)
        })
        .collect();
    for v in &built {
        assert!(rel(*v, built[0]) <= 1e-9, "{built:?}");
    }
}

/// The cut sphere shelled -1.6 with the flat open, at `deg`: the shell's volume, checked
/// one solid.
fn shelled_cut_sphere(deg: f64) -> f64 {
    let (b, flat) = notched_cut_sphere(deg);
    let s = with_cx(|cx| shell(&b, &[flat], mm(-1.6), Join::Extend, cx).map(|d| d.body))
        .unwrap_or_else(|e| panic!("{deg}: {e:?}"));
    solid(&s);
    vol(&s)
}

/// PF1907: the cut sphere notched at 180 degrees, the notch wall's seam facing the ball's
/// axis, shells as at 90 ([`a_cut_sphere_notched_beside_its_seam_shells_alike_round_its_axis`]).
/// The notch wall's offset (r 3.6) passes the inner sphere (r 18.4) at its moved floor, so the
/// wall's rim on the ball, one edge here, is traced the long way round the wall, below the
/// floor, and the wall's one loop crosses itself: a change of topology, refused before the
/// wall's pcurves are written (which wound a whole turn: `Local(Defect(Pcurves(Winds)))`
/// before) and built by the shell's terms, as at 90, where the seam splits the rim and the
/// trace through its ends is the gap refusal. The pin refuses both (a gap in its loops).
#[test]
fn a_cut_sphere_notched_opposite_its_seam_shells_as_round_its_axis() {
    let want = shelled_cut_sphere(90.0);
    let got = shelled_cut_sphere(180.0);
    assert!(rel(got, want) <= 1e-9, "{got} {want}");
}

/// PF1915 (tier X, split from PF1907): at +10.742 degrees the offset's change of topology is the same as at
/// -10.742, but the shell's terms do not build: the Boolean union of the cavity's two terms
/// refuses `Unsupported(Nurbs { site: AfterFoot })` at a traced edge. The pin refuses both
/// angles (the sphere's seam lost).
#[test]
#[ignore = "PF1915: the terms' union refuses at +10.742"]
fn a_cut_sphere_notched_past_its_seam_shells_as_before_it() {
    let want = shelled_cut_sphere(-10.742);
    let got = shelled_cut_sphere(10.742);
    assert!(rel(got, want) <= 1e-9, "{got} {want}");
}
