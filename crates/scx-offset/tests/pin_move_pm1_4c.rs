// Written for solidcorex. Apache-2.0.
//! The offset, shell and draft scenarios of the pin moves of research 80 `PM1-4-c` (row
//! PF18), each against its closed form:
//!
//! - #17650 (part of solidcraft#14370): an 82 x 47 x 20 box with a post r 10, 10 high, about
//!   each corner, the posts' outer top edges rounded 6, shelled open at the top.
//! - #23122: a turned pad whose corner touches a face's edge or a peg's rim, and a hole by a
//!   face's edge, shelled (Open: scx-boolean cannot build the inputs).
//! - #23384: a sphere patch across its seam thickened (the Boolean-cut patch is Open; a
//!   uv-box patch holds the same claim).
//! - #23577: a half torus's flat face moved across its tube's seam.
//! - #23446: a cone's top moved up past a hole's reach (Open: curved topology change).
//! - #23246: a cylinder under a turned pad touching its rim, drafted (Open).
//! - #23104: a spline extrusion's side drafted (Open: a NURBS face's draft).
//!
//! #22794 (Extend to face in Extrude) has no scx counterpart yet: a feature row.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, edge_length, face_area, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cos, powi, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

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

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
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

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The edge passing nearest `p`, by samples along each edge.
fn edge_near(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let d = (0..=256)
                    .map(|i| {
                        let s = interval.min() + interval.length() * f64::from(i) / 256.0;
                        (curve.point(s) - p).length()
                    })
                    .fold(f64::INFINITY, f64::min);
                Some((e.id(), d))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap()
        .0
}

/// The plane face through `p` square to `n`.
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

// ------------------------------------------------------------------- #17650

const POST_A: f64 = 41.0;
const POST_C: f64 = 23.5;

/// #17650: the 82 x 47 x 20 box with a post r 10, 10 high, about the first `posts` of its
/// corners (the pin's case has all four), each post's seam turned into the box, the posts'
/// outer top edges rounded 6: each round is the quarter tube r 6 about the circle r 4 at z 4,
/// three quarters of a turn.
fn posts_with_rounded_tops(posts: usize) -> Brep {
    let (a, c) = (POST_A, POST_C);
    let mut b = block([-a, -c, 0.0], [2.0 * a, 2.0 * c, 20.0]);
    let corners = &[(-1.0_f64, -1.0_f64), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)][..posts];
    for &(sx, sy) in corners {
        let f = frame(
            [sx * a, sy * c, 0.0],
            [0.0, 0.0, 1.0],
            [-sx * FRAC_1_SQRT_2, -sy * FRAC_1_SQRT_2, 0.0],
        );
        let post = scx_make::cylinder(
            &f,
            mm(10.0),
            mm(10.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        b = op(&b, &post, BooleanOp::Union);
    }
    let h = 10.0 * FRAC_1_SQRT_2;
    let rims: Vec<EdgeId> = corners
        .iter()
        .map(|&(sx, sy)| edge_near(&b, Point3::new(sx * (a + h), sy * (c + h), 10.0)))
        .collect();
    let ask = BlendAsk {
        edges: rims,
        size: AskSize::Radius(mm(6.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

/// The area of the disc of radius `r` about the origin within `u < -t, v < -t` (`t >= 0`).
fn disc_in_quadrant(r: f64, t: f64) -> f64 {
    if r * r <= 2.0 * t * t {
        return 0.0;
    }
    let w = (r * r - t * t).sqrt();
    let prim = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * asin(u / r));
    prim(w) - prim(t) - t * (w - t)
}

/// The post's solid eroded by `t` (`t = 0`: the post), a solid of revolution about its axis:
/// radius `10 - t` from `z = t` to 4, then the tube's `4 + sqrt((6 - t)^2 - (z - 4)^2)` up to
/// `10 - t`. Its whole volume and its part within `u < -t, v < -t` of the axis.
fn eroded_post(t: f64) -> (f64, f64) {
    let r0 = 10.0 - t;
    let s = 6.0 - t;
    let low = (4.0 - t) * PI * r0 * r0;
    let low_q = (4.0 - t) * disc_in_quadrant(r0, t);
    // z = 4 + s sin(th), rho = 4 + s cos(th), dz = s cos(th) dth
    let whole = gauss(0.0, PI / 2.0, |th| {
        let rho = 4.0 + s * cos(th);
        PI * rho * rho * s * cos(th)
    });
    let quad = gauss(0.0, PI / 2.0, |th| {
        disc_in_quadrant(4.0 + s * cos(th), t) * s * cos(th)
    });
    (low + whole, low_q + quad)
}

/// The volume of the box with `posts` posts: the box and each post's part outside it.
fn posts_volume(posts: usize) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let k = posts as f64;
    let (post, post_in) = eroded_post(0.0);
    2.0 * POST_A * 2.0 * POST_C * 20.0 + k * (post - post_in)
}

/// The volume of the box with `posts` posts less its shell's cavity `t` in, open at the top:
/// the box less its walls and bottom, and each eroded post's part outside the eroded box.
fn posts_shelled_volume(posts: usize, t: f64) -> f64 {
    let (a, c) = (POST_A, POST_C);
    #[allow(clippy::cast_precision_loss)]
    let k = posts as f64;
    let body = posts_volume(posts);
    let (cav, cav_in) = eroded_post(t);
    let cavity = (2.0 * a - 2.0 * t) * (2.0 * c - 2.0 * t) * (20.0 - t) + k * (cav - cav_in);
    body - cavity
}

/// The volume of `out`, measured about `about`, and the most it may stand from the true
/// solid's by what the kernel claims of the faces and edges the shell made (those not in
/// `body`), as scx-blend's `stepped_chamfers` reads it (ruling C13 R1). Each such face is
/// within its recorded accuracy of its true surface, or the resolution's zone where it records
/// none, which moves the volume by at most that times its area. Each such edge is within the
/// same of both its faces, so the boundary may be open along it by that much; the integrator
/// closes the gap about its reference point, which moves the volume by at most that times the
/// edge's length times its farthest distance from that point. The cavity's cuts of a wall by
/// the post round's offset are fitted curves (8.7 mm, 9.4e-8 off the true torus at t 0.5): their
/// share of the volume is what stands between the closed form and the measure.
fn vol_within_claim(out: &Brep, body: &Brep, about: Point3) -> (f64, f64) {
    let zone = out.resolution().zone().mm();
    let made = |f: FaceId| body.face(f).is_none();
    let mut off = 0.0;
    for f in out.faces().filter(|f| made(f.id())) {
        let within = f.accuracy().map_or(zone, |a| a.length().mm().max(zone));
        let area = face_area(
            f,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        off += within * area;
    }
    for e in out
        .edges()
        .filter(|e| e.uses().any(|u| made(u.face().id())))
    {
        let within = e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
        let length = edge_length(
            e,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        off += within * length * e.bounding_box().unwrap().max_distance_to_point(about);
    }
    let mut spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    spec.about = Some(about);
    let v = mass(
        out,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    (v, off)
}

/// Shells the box with `posts` posts `t` in for each `t`, open at the top, to its closed form
/// within what the kernel claims of the cavity ([`vol_within_claim`]): a solid of `faces` faces.
fn posts_shell(posts: usize, ts: &[f64], faces: usize) {
    let b = posts_with_rounded_tops(posts);
    near("body", vol(&b), posts_volume(posts), 1e-9).unwrap();
    let mut fails = Vec::new();
    for &t in ts {
        let case = format!("t {t}");
        let lid = plane_face(&b, [0.0, 0.0, 20.0], [0.0, 0.0, 1.0]);
        match with_cx(|cx| shell(&b, &[lid], mm(-t), Join::Extend, cx)) {
            Err(e) => fails.push(format!("{case}: {e:?}")),
            Ok(d) => {
                let got = d.body;
                if class(&got) != Class::Solid {
                    fails.push(format!("{case}: not solid"));
                }
                let n = got.faces().count();
                if n != faces {
                    fails.push(format!("{case}: {n} faces, not {faces}"));
                }
                let (v, claim) = vol_within_claim(&got, &b, Point3::new(0.0, 0.0, 10.0));
                let want = posts_shelled_volume(posts, t);
                if (v - want).abs() > claim {
                    fails.push(format!("{case}: {v} vs {want}, past the claim {claim:e}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// One post carries the claim: its round turns three quarters of the way round, the offset
/// carries it, and the direct writer takes it.
#[test]
fn a_box_whose_post_has_a_rounded_top_shells() {
    posts_shell(1, &[0.5], 17);
}

/// The pin's case: all four posts, two thicknesses.
#[test]
#[ignore = "slow tier: about 18 s; cargo test -p scx-offset -- --ignored"]
fn a_box_whose_posts_have_rounded_tops_shells() {
    posts_shell(4, &[0.5, 1.0], 35);
}

// ------------------------------------------------------------------- #23122

/// A `side` square pad on `z`, `side` tall, turned 45 degrees about the vertical through
/// `(cx, cy)`, so its corners point along the axes; sunk `sink` below `z` so that its union
/// with the body under it shares no face (the pad above `z` is the same).
fn turned_pad(cx: f64, cy: f64, z: f64, side: f64, sink: f64) -> Brep {
    let h = side / 2.0 * 2f64.sqrt();
    let f = frame(
        [cx, cy - h, z - sink],
        [0.0, 0.0, 1.0],
        [FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0],
    );
    scx_make::block(
        &f,
        [mm(side), mm(side), mm(side + sink)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// `body` shelled `t` in, closed or open at `open`, held to `want`, solid.
fn shells_to(body: &Brep, open: &[FaceId], t: f64, want: f64, case: &str) -> Result<(), String> {
    let got = with_cx(|cx| shell(body, open, mm(-t), Join::Extend, cx))
        .map_err(|e| format!("{case}, wall {t}: {e:?}"))?
        .body;
    if class(&got) != Class::Solid {
        return Err(format!("{case}, wall {t}: not solid"));
    }
    near(&format!("{case}, wall {t}"), vol(&got), want, 1e-9)
}

/// The area of the disc of radius `r` past the chord `d` from its centre.
fn disc_segment(r: f64, d: f64) -> f64 {
    r * r * acos(d / r) - d * (r * r - d * d).sqrt()
}

/// #23122 (solidcraft#22791): a 4.8 pad on the top of a 60 x 40 x 25 block, turned 45 degrees
/// with its +X corner on the top's +X edge, or 0.00001 or 0.00002 inside it, or 0.00001 past
/// it: the top's loop passes through that vertex twice. Shelled by t, closed or open at the
/// bottom: the block and pad less the block's void and the pad's (4.8 - 2t) square column.
#[test]
#[ignore = "Open: scx-boolean cannot build the input, a turned pad whose corner touches the face's edge (Defect Trace), research 80 PM1-4-c"]
fn a_pads_corner_on_its_faces_edge_shells_to_its_closed_form() {
    let h = 2.4 * 2f64.sqrt();
    let cases: [(f64, &[(f64, bool)]); 4] = [
        (
            0.0,
            &[(1.0, false), (1.92, false), (3.0, false), (1.0, true)],
        ),
        (1e-5, &[(1.0, false), (1.92, false), (1.0, true)]),
        (2e-5, &[(1.0, false), (3.0, false), (1.0, true)]),
        (-1e-5, &[(1.0, false), (1.92, false), (1.0, true)]),
    ];
    let mut fails = Vec::new();
    for (gap, walls) in cases {
        let base = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
        let pad = turned_pad(30.0 - h - gap, 0.0, 25.0, 4.8, 1.0);
        let b = op(&base, &pad, BooleanOp::Union);
        for &(t, open_bottom) in walls {
            let open = if open_bottom {
                vec![plane_face(&b, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0])]
            } else {
                Vec::new()
            };
            let high = if open_bottom {
                25.0 - t
            } else {
                25.0 - 2.0 * t
            };
            let inner = (4.8_f64 - 2.0 * t).max(0.0);
            let want = 60000.0 + powi(4.8, 3)
                - (60.0 - 2.0 * t) * (40.0 - 2.0 * t) * high
                - inner * inner * 4.8;
            let case = format!("pad {gap} from the edge, open {open_bottom}");
            if let Err(e) = shells_to(&b, &open, t, want, &case) {
                fails.push(e);
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #23122: a 3 x 4 peg with a 0.36 pad turned 45 degrees on its top, its +X corner on the rim
/// or 0.00001 inside it, shelled closed by 0.05: the peg and pad less the void and the pad's
/// 0.26 square column.
#[test]
fn a_pads_corner_on_a_cylinders_rim_shells_to_its_closed_form() {
    let mut fails = Vec::new();
    for gap in [0.0, 1e-5] {
        let base = scx_make::cylinder(
            &up([0.0; 3]),
            mm(1.5),
            mm(4.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let pad = turned_pad(1.5 - 0.18 * 2f64.sqrt() - gap, 0.0, 4.0, 0.36, 0.1);
        let b = op(&base, &pad, BooleanOp::Union);
        let want =
            PI * 2.25 * 4.0 + powi(0.36, 3) - PI * powi(1.45, 2) * 3.9 - powi(0.26, 2) * 0.36;
        if let Err(e) = shells_to(&b, &[], 0.05, want, &format!("peg pad {gap} from the rim")) {
            fails.push(e);
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #23122: a 4.8 hole 10 deep in the 60 x 40 x 25 block's top, 0.00001 from its +X side,
/// shelled closed by 1: the block less the hole, less the void less the hole grown by 1 where
/// it lies inside the void.
#[test]
#[ignore = "Open: scx-boolean cannot build the input, a hole 1e-5 from the face's edge (Unsupported NonManifold), research 80 PM1-4-c"]
fn a_hole_by_its_faces_edge_shells_to_its_closed_form() {
    let gap = 1e-5;
    let base = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let hole = scx_make::cylinder(
        &up([27.6 - gap, 0.0, 15.0]),
        mm(2.4),
        mm(11.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = op(&base, &hole, BooleanOp::Subtract);
    let cavity = 58.0 * 38.0 * 23.0 - (PI * 3.4 * 3.4 - disc_segment(3.4, 1.4 + gap)) * 10.0;
    let want = 60000.0 - PI * 2.4 * 2.4 * 10.0 - cavity;
    shells_to(&b, &[], 1.0, want, "hole 0.00001 from the edge").unwrap();
}

// ------------------------------------------------------------------- #23384

/// #23384 (solidcraft#23077): the cap of a sphere R (polar angles 0 to 0.5, a whole turn, its
/// seam in the XZ plane at x > 0) cut to the patch within 2.655 of the radial line at polar
/// angle 0.25, in the seam's plane (across the seam) or turned 1 rad about Z (off it), and
/// thickened by 0.03 out, or half each way: the slab is the cone of half angle alpha
/// (`sin alpha = a / R`) between the radii, `2 pi (1 - cos alpha) (R1^3 - R0^3) / 3`.
#[test]
#[ignore = "Open: scx-boolean gives an empty body for a sphere sheet cut by a solid cylinder (Intersect); the claim holds on a uv-box patch, research 80 PM1-4-c"]
fn a_sphere_patch_across_its_seam_thickens() {
    use scx_make::{Bound, face};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_offset::Thicken;
    use scx_surface::Sphere;
    let (a, t, top) = (2.655, 0.03, 0.5_f64);
    let mut fails = Vec::new();
    for outer in [52.5, 50.0] {
        let sphere = Sphere::new(Frame::WORLD, mm(outer), Sense::Forward).unwrap();
        let v0 = sphere
            .from_step(Point2::new(0.0, core::f64::consts::FRAC_PI_2 - top))
            .y;
        let cap = face(
            &Surface::Sphere(sphere),
            &Bound::Box(Extent2d::from_bounds(0.0, v0, 1.0, 1.0).unwrap()),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        for (turn, what) in [(0.0_f64, "across the seam"), (1.0, "off the seam")] {
            let what = format!("R {outer}, {what}");
            let dir = Vec3::new(sin(0.25) * cos(turn), sin(0.25) * sin(turn), cos(0.25));
            let o = dir * (outer - 20.0);
            let f = Frame::new(Point3::new(o.x, o.y, o.z), dir, Vec3::new(0.0, 0.0, 1.0)).unwrap();
            let tube = scx_make::cylinder(
                &f,
                mm(a),
                mm(40.0),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body;
            let patch = match with_cx(|cx| boolean(&cap, &tube, BooleanOp::Intersect, cx)) {
                Ok(d) => d.body,
                Err(e) => {
                    fails.push(format!("{what}: the patch: {e:?}"));
                    continue;
                }
            };
            let s = a / outer;
            let cone = |r0: f64, r1: f64| {
                2.0 * PI * s * s / (1.0 + (1.0 - s * s).sqrt()) * (powi(r1, 3) - powi(r0, 3)) / 3.0
            };
            for (how, r0, r1, name) in [
                (Thicken::Out(mm(t)), outer, outer + t, "out"),
                (
                    Thicken::Both {
                        out: mm(t / 2.0),
                        inside: mm(t / 2.0),
                    },
                    outer - t / 2.0,
                    outer + t / 2.0,
                    "both",
                ),
            ] {
                let case = format!("{what}, {name}");
                match with_cx(|cx| scx_offset::thicken(&patch, how, Join::Extend, cx)) {
                    Err(e) => fails.push(format!("{case}: {e:?}")),
                    Ok(d) => {
                        if class(&d.body) != Class::Solid {
                            fails.push(format!("{case}: not solid"));
                        }
                        if let Err(e) = near(&case, vol(&d.body), cone(r0, r1), 1e-8) {
                            fails.push(e);
                        }
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #23384's claim on a patch scx can make without a Boolean: the patch of the sphere R
/// between latitudes `pi/2 - 0.28` and `pi/2 - 0.22` and longitudes `phi0 - 0.05` to
/// `phi0 + 0.05`, across the seam (`phi0` 0) or off it (`phi0` 1), thickened by 0.03 out
/// or half each way: the slab is `(R1^3 - R0^3) / 3` times the patch's solid angle,
/// `0.1 (sin lat1 - sin lat0)`.
#[test]
fn a_sphere_box_patch_across_its_seam_thickens() {
    use scx_make::{Bound, face};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_offset::Thicken;
    use scx_surface::Sphere;
    let (t, half, lat0, lat1) = (0.03, 0.05, PI / 2.0 - 0.28, PI / 2.0 - 0.22);
    let mut fails = Vec::new();
    for outer in [52.5, 50.0] {
        let sphere = Sphere::new(Frame::WORLD, mm(outer), Sense::Forward).unwrap();
        for (phi0, what) in [(0.0_f64, "across the seam"), (1.0, "off the seam")] {
            let lo = sphere.from_step(Point2::new(phi0 - half, lat0));
            let hi = sphere.from_step(Point2::new(phi0 + half, lat1));
            let what = format!("R {outer}, {what}");
            let patch = match face(
                &Surface::Sphere(sphere),
                &Bound::Box(Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap()),
                &mut PlainCx::new().cx(&Document::default()),
            ) {
                Ok(m) => m.body,
                Err(e) => {
                    fails.push(format!("{what}: the patch: {e:?}"));
                    continue;
                }
            };
            let omega = 2.0 * half * (sin(lat1) - sin(lat0));
            let slab = |r0: f64, r1: f64| omega * (powi(r1, 3) - powi(r0, 3)) / 3.0;
            for (how, r0, r1, name) in [
                (Thicken::Out(mm(t)), outer, outer + t, "out"),
                (
                    Thicken::Both {
                        out: mm(t / 2.0),
                        inside: mm(t / 2.0),
                    },
                    outer - t / 2.0,
                    outer + t / 2.0,
                    "both",
                ),
            ] {
                let case = format!("{what}, {name}");
                match with_cx(|cx| scx_offset::thicken(&patch, how, Join::Extend, cx)) {
                    Err(e) => fails.push(format!("{case}: {e:?}")),
                    Ok(d) => {
                        if class(&d.body) != Class::Solid {
                            fails.push(format!("{case}: not solid"));
                        }
                        if let Err(e) = near(&case, vol(&d.body), slab(r0, r1), 1e-8) {
                            fails.push(e);
                        }
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

// ------------------------------------------------------------------- #23577

/// #23577 (solidcraft#22804): a torus R 15, r 4 about Z, its lower half cut off: its flat
/// annulus moved down 2 (across the tube's seam) and up 2. The section at height z is the
/// annulus `4 pi R sqrt(r^2 - z^2)`, so the body from `z0` to 4 is `4 pi R` times
/// `int sqrt(16 - z^2)`. Past the minor radius it is refused.
#[test]
fn a_half_toruss_flat_face_moves_across_its_tube_seam() {
    use scx_offset::offset_faces;
    let torus = scx_make::torus(
        &Frame::WORLD,
        mm(15.0),
        mm(4.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let cut = block([-20.0, -20.0, -5.0], [40.0, 40.0, 5.0]);
    let b = op(&torus, &cut, BooleanOp::Subtract);
    let prim = |z: f64| 0.5 * (z * (16.0 - z * z).max(0.0).sqrt() + 16.0 * asin(z / 4.0));
    let slab = |z0: f64| 4.0 * PI * 15.0 * (prim(4.0) - prim(z0));
    near("half", vol(&b), slab(0.0), 1e-9).unwrap();
    let flat = plane_face(&b, [15.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let mut fails = Vec::new();
    for (d, z0) in [(2.0, -2.0), (-2.0, 2.0)] {
        let case = format!("moved {d}");
        match with_cx(|cx| offset_faces(&b, &[(flat, mm(d))], Join::Extend, cx)) {
            Err(e) => fails.push(format!("{case}: {e:?}")),
            Ok(done) => {
                if class(&done.body) != Class::Solid {
                    fails.push(format!("{case}: not solid"));
                }
                let n = done.body.faces().count();
                if n != 2 {
                    fails.push(format!("{case}: {n} faces"));
                }
                if let Err(e) = near(&case, vol(&done.body), slab(z0), 1e-9) {
                    fails.push(e);
                }
            }
        }
    }
    if with_cx(|cx| offset_faces(&b, &[(flat, mm(5.0))], Join::Extend, cx)).is_ok() {
        fails.push("moved 5, past the tube: built".into());
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

// ------------------------------------------------------------------- #23446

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

/// #23446 (solidcraft#18301): a frustum r 25 at z 0 to r 10 at z 50 with a blind hole r 1.2
/// from z 40 up through the top, its axis 6.5 out on +X; the top moved up 8 meets the
/// extended side at r 7.6, inside the hole's reach (7.7), so the hole opens through the side
/// from `z0 = (25 - 7.7) / 0.3`. The frustum to z 58 less the hole: its disc to z0, and above
/// the part of it inside the side's circle.
#[test]
fn a_cones_top_moved_up_past_a_holes_reach_opens_the_hole_through_the_side() {
    use scx_offset::offset_faces;
    let cone = scx_make::cone(
        &Frame::WORLD,
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let hole = scx_make::cylinder(
        &up([6.5, 0.0, 40.0]),
        mm(1.2),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = op(&cone, &hole, BooleanOp::Subtract);
    let top = plane_face(&b, [0.0, 0.0, 50.0], [0.0, 0.0, 1.0]);
    let done = with_cx(|cx| offset_faces(&b, &[(top, mm(8.0))], Join::Extend, cx)).unwrap();
    let side = |z: f64| 25.0 - 0.3 * z;
    let z0 = (25.0 - 7.7) / 0.3;
    let frustum = PI * 58.0 / 3.0 * (25.0 * 25.0 + 25.0 * 7.6 + 7.6 * 7.6);
    let hole = PI * 1.2 * 1.2 * (z0 - 40.0) + gauss(z0, 58.0, |z| discs_overlap(side(z), 1.2, 6.5));
    assert_eq!(class(&done.body), Class::Solid);
    near("cone", vol(&done.body), frustum - hole, 1e-9).unwrap();
    // As the pin's test: the hole's outermost line near the top opens to the outside, its axis
    // is void, the material beside it solid.
    for (p, solid) in [
        ([7.65, 0.0, 57.9], false),
        ([6.5, 0.0, 55.0], false),
        ([6.5, 0.0, 39.0], true),
        ([4.0, 0.0, 57.9], true),
    ] {
        let q = Point3::new(p[0], p[1], p[2]);
        let at = scx_bodyq::classify_point(&done.body, q, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let got = match at {
            scx_bodyq::PointClass::In(r) => {
                done.body.region(r).is_some_and(scx_brep::Region::is_solid)
            }
            other => panic!("{p:?}: {other:?}"),
        };
        assert_eq!(got, solid, "{p:?}");
    }
}

// ------------------------------------------------------------------- #23246

/// #23246 (solidcraft#19699): a cylinder r 20 from z 0 to 60, its seam at 0.6131 rad, joined
/// with a 4.8 square pad 4.8 tall on its top, turned 45 degrees with its +X corner on the rim
/// or 0.00001 past it; the side drafted 3 degrees about its base, pulled up, leaning in. The
/// pad stays above z 60, so the body is the frustum r 20 to `20 - 60 tan 3` plus the pad.
#[test]
#[ignore = "Open: scx-boolean cannot build the sunk input (Defect Trace); unsunk, the draft refuses GapDoesNotClose, research 80 PM1-4-c"]
fn a_cylinder_under_a_turned_pad_touching_its_rim_drafts() {
    use scx_num::vector3d::UnitVec3;
    use scx_surface::Plane;
    let three = 3f64.to_radians();
    let mut fails = Vec::new();
    for past in [0.0, 1e-5] {
        let case = format!("pad {past} past the rim");
        let s = 0.6131_f64;
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [cos(s), sin(s), 0.0]);
        let cyl = scx_make::cylinder(
            &f,
            mm(20.0),
            mm(60.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let pad = turned_pad(20.0 + past - 2.4 * 2f64.sqrt(), 0.0, 60.0, 4.8, 1.0);
        let b = op(&cyl, &pad, BooleanOp::Union);
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let neutral = Plane::new(Frame::WORLD);
        let pull = UnitVec3::Z;
        match with_cx(|cx| scx_offset::draft_faces(&b, &[wall], &neutral, pull, three, cx)) {
            Err(e) => fails.push(format!("{case}: {e:?}")),
            Ok(d) => {
                let r = 20.0 - 60.0 * tan(three);
                let want = PI * 60.0 * (400.0 + 20.0 * r + r * r) / 3.0 + powi(4.8, 3);
                if class(&d.body) != Class::Solid {
                    fails.push(format!("{case}: not solid"));
                }
                if let Err(e) = near(&case, vol(&d.body), want, 1e-9) {
                    fails.push(e);
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

// ------------------------------------------------------------------- #23104

/// The uniform periodic cubic B-spline on the pin's eight control points, as its eight
/// Bezier spans (each span's points the 1-4-1 and 2-1 averages).
fn spline_spans() -> Vec<[[f64; 2]; 4]> {
    periodic_spans(&[
        [30.0, 0.0],
        [20.0, 15.0],
        [0.0, 20.0],
        [-20.0, 15.0],
        [-30.0, 0.0],
        [-20.0, -15.0],
        [0.0, -20.0],
        [20.0, -15.0],
    ])
}

/// The uniform periodic cubic B-spline on control points `p`, as its Bezier spans.
fn periodic_spans(p: &[[f64; 2]]) -> Vec<[[f64; 2]; 4]> {
    let n = p.len();
    (0..n)
        .map(|i| {
            let (a, b, c, d) = (p[(i + n - 1) % n], p[i], p[(i + 1) % n], p[(i + 2) % n]);
            let mix = |w: [f64; 4]| {
                [
                    (w[0] * a[0] + w[1] * b[0] + w[2] * c[0] + w[3] * d[0]) / 6.0,
                    (w[0] * a[1] + w[1] * b[1] + w[2] * c[1] + w[3] * d[1]) / 6.0,
                ]
            };
            [
                mix([1.0, 4.0, 1.0, 0.0]),
                mix([0.0, 4.0, 2.0, 0.0]),
                mix([0.0, 2.0, 4.0, 0.0]),
                mix([0.0, 1.0, 4.0, 1.0]),
            ]
        })
        .collect()
}

/// The point and derivative of the cubic `s` at `t`.
fn cubic_at(s: &[[f64; 2]; 4], t: f64) -> ([f64; 2], [f64; 2]) {
    let u = 1.0 - t;
    let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
    let db = [
        -3.0 * u * u,
        3.0 * u * u - 6.0 * u * t,
        6.0 * u * t - 3.0 * t * t,
        3.0 * t * t,
    ];
    let (mut p, mut dp) = ([0.0; 2], [0.0; 2]);
    for k in 0..4 {
        for c in 0..2 {
            p[c] += b[k] * s[k][c];
            dp[c] += db[k] * s[k][c];
        }
    }
    (p, dp)
}

/// #23104 (solidcraft#22809): the closed spline above extruded 20 up, its side drafted 3
/// degrees about its bottom, leaning in (or out, at -3): the section at height z is the
/// outline moved in by `d = z tan 3`, so with A0 and L the outline's area and length the solid
/// is `A0 h -+ L t h^2 / 2 + pi t^2 h^3 / 3`.
#[test]
fn a_spline_extrusions_side_drafts() {
    use scx_make::Span;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::UnitVec3;
    use scx_planar::{Region, Segment};
    use scx_surface::Plane;
    let spans = spline_spans();
    let a0: f64 = spans
        .iter()
        .map(|s| {
            gauss(0.0, 1.0, |t| {
                let (p, dp) = cubic_at(s, t);
                0.5 * (p[0] * dp[1] - p[1] * dp[0])
            })
        })
        .sum();
    let l: f64 = spans
        .iter()
        .map(|s| {
            gauss(0.0, 1.0, |t| {
                cubic_at(s, t).1.iter().map(|x| x * x).sum::<f64>().sqrt()
            })
        })
        .sum();
    let pt = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let outline: Vec<Segment> = spans
        .iter()
        .map(|s| Segment::cubic(pt(s[0]), pt(s[1]), pt(s[2]), pt(s[3])))
        .collect();
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    let h = 20.0;
    let prism = scx_make::extrude(
        &region,
        &up([0.0; 3]),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    near("prism", vol(&prism), a0 * h, 1e-9).unwrap();
    let sides: Vec<FaceId> = prism
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let neutral = Plane::new(Frame::WORLD);
    let pull = UnitVec3::Z;
    let mut fails = Vec::new();
    for sense in [1.0, -1.0] {
        let three = sense * 3f64.to_radians();
        let case = format!("draft {sense} x 3");
        match with_cx(|cx| scx_offset::draft_faces(&prism, &sides, &neutral, pull, three, cx)) {
            Err(e) => fails.push(format!("{case}: {e:?}")),
            Ok(d) => {
                let t = tan(three);
                let want = a0 * h - l * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
                if class(&d.body) != Class::Solid {
                    fails.push(format!("{case}: not solid"));
                }
                if let Err(e) = near(&case, vol(&d.body), want, 1e-7) {
                    fails.push(e);
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The area and length of the closed outline of Bezier `spans`, by quadrature.
fn outline_area_and_length(spans: &[[[f64; 2]; 4]]) -> (f64, f64) {
    let a0 = spans
        .iter()
        .map(|s| {
            gauss(0.0, 1.0, |t| {
                let (p, dp) = cubic_at(s, t);
                0.5 * (p[0] * dp[1] - p[1] * dp[0])
            })
        })
        .sum();
    let l = spans
        .iter()
        .map(|s| {
            gauss(0.0, 1.0, |t| {
                cubic_at(s, t).1.iter().map(|x| x * x).sum::<f64>().sqrt()
            })
        })
        .sum();
    (a0, l)
}

/// The outline of Bezier `spans` extruded `h` up from the origin, its side one face (the
/// spans joined) or one face per span.
fn spline_prism(spans: &[[[f64; 2]; 4]], h: f64, joined: bool) -> Brep {
    use scx_make::Span;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let pt = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let outline: Vec<Segment> = spans
        .iter()
        .map(|s| Segment::cubic(pt(s[0]), pt(s[1]), pt(s[2]), pt(s[3])))
        .collect();
    let joins = if joined {
        vec![vec![true; outline.len()]]
    } else {
        Vec::new()
    };
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    scx_make::extrude_joined(
        &region,
        &joins,
        &up([0.0; 3]),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The faces of `b` on neither a plane nor a cylinder (the spline side) drafted `angle`
/// about the plane z = 0, leaning in.
fn draft_spline_sides(b: &Brep, angle: f64) -> Brep {
    use scx_num::vector3d::UnitVec3;
    let sides: Vec<FaceId> = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert!(!sides.is_empty());
    with_cx(|cx| {
        scx_offset::draft_faces(
            b,
            &sides,
            &scx_surface::Plane::new(Frame::WORLD),
            UnitVec3::Z,
            angle,
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("the side drafts: {e:?}"))
    .body
}

/// A Full check of `b` finds nothing and calls it a solid.
fn full_clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
}

/// solidcraft#22809 (rig booleans/22809): the outline above as one clamped cubic, so the prism
/// has one side face with a seam, drafted 3 degrees leaning in: the closed form above, and 3
/// faces, 3 edges (the seam and two rims), 2 vertices.
#[test]
fn a_closed_spline_sides_one_face_drafts_across_its_seam() {
    let spans = spline_spans();
    let (_, l) = outline_area_and_length(&spans);
    // Green's theorem on the eight Bezier pieces, in rational arithmetic (the case's method).
    let a0 = 1535.0;
    let h = 20.0;
    let prism = spline_prism(&spans, h, true);
    near("prism", vol(&prism), a0 * h, 1e-9).unwrap();
    assert_eq!(
        prism
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .count(),
        1
    );
    let three = 3f64.to_radians();
    let d = draft_spline_sides(&prism, three);
    let t = tan(three);
    let want = a0 * h - l * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
    assert_eq!(class(&d), Class::Solid);
    near("22809", vol(&d), want, 1e-7).unwrap();
    assert_eq!((d.faces().len(), d.edges().len()), (3, 3));
}

/// Row PF2635 (built on PR #4 by @jyviko): #22809's outline with its first leg 0.98 or 1.02
/// times the last, so the side is one face across a seam that is tangent-continuous but not of
/// one speed, and the curvature jumps at the first span's end. At `draft_faces`' own aim the
/// wall's rows refused (`DraftRow`, the Hermite offset not proved: its pieces were joined
/// with one derivative across the jump in the offset's speed). Now each builds, Full clean,
/// to the closed form `A0 h - L t h^2 / 2 + pi t^2 h^3 / 3` of the outline's own A0 and L (by
/// quadrature: A0 exactly, the integrand a polynomial).
#[test]
fn a_spline_side_tangent_but_not_of_one_speed_at_its_seam_drafts() {
    let h = 20.0;
    let three = 3f64.to_radians();
    let t = tan(three);
    for k in [0.98, 1.02] {
        let mut spans = spline_spans();
        let (p0, last) = (spans[0][0], spans[7][3]);
        let leg = [last[0] - spans[7][2][0], last[1] - spans[7][2][1]];
        spans[0][1] = [p0[0] + k * leg[0], p0[1] + k * leg[1]];
        let (a0, l) = outline_area_and_length(&spans);
        let prism = spline_prism(&spans, h, true);
        near("prism", vol(&prism), a0 * h, 1e-9).unwrap();
        let d = draft_spline_sides(&prism, three);
        full_clean(&d);
        let want = a0 * h - l * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
        // to 1e-7 as the exactly C1 outline above: the wall's net is within about 8.6e-7 of
        // it over a side of about 6000 mm^2 (measured: 1.0e-9 rel)
        near(&format!("k {k}"), vol(&d), want, 1e-7).unwrap();
        assert_eq!((d.faces().len(), d.edges().len()), (3, 3));
    }
}

/// Row PF2645: #22809's outline drafted leaning in so far that the wall's top row, at
/// `22.5 tan(theta)` in from the tips' least radius of curvature 11.25 (the wall stands an
/// eighth of the 20 mm height past each end), is within a tenth of it: the wall does not fold,
/// but the row's offset speed `1 - d / R` is under the Hermite fit's `MIN_SPEED_RATIO` 0.1, so
/// the row has no proved fit. That is the wall's refusal, of its own kind (`Refused`, the
/// cause [`ProceduralError::DraftRow`]): before, it was wrapped as a defect.
#[test]
fn a_wall_row_with_no_proved_fit_is_refused_not_a_defect() {
    use scx_local::{DraftRefusal, LocalError, LocalRefusal};
    use scx_num::error::ErrorKind;
    use scx_num::vector3d::UnitVec3;
    use scx_surface::ProceduralError;
    let prism = spline_prism(&spline_spans(), 20.0, true);
    let sides: Vec<FaceId> = prism
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    // 22.5 t = 10.575: past 0.9 R = 10.125, short of R = 11.25
    let angle = scx_num::fmath::atan(0.47);
    let err = with_cx(|cx| {
        scx_offset::draft_faces(
            &prism,
            &sides,
            &scx_surface::Plane::new(Frame::WORLD),
            UnitVec3::Z,
            angle,
            cx,
        )
    })
    .map(|_| ())
    .unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Refused, "{err:?}");
    assert!(
        matches!(
            err,
            scx_offset::OffsetError::Local(LocalError::Refused(LocalRefusal::Draft(
                DraftRefusal::WallNet {
                    face,
                    cause: ProceduralError::DraftRow(_),
                }
            ))) if sides.contains(&face)
        ),
        "{err:?}"
    );
}

/// #26774's plate (below) with two R0.24 x 0.48 bosses joined on its top 1e-5 apart, its side
/// one face (SPANS joined, `joined`) or one face per span, drafted 3 degrees about its bottom
/// leaning in: the drafted body and its closed-form volume, `A0 h - L t h^2 / 2 + pi t^2 h^3 /
/// 3` for the plate and `2 pi r^2 hb` for the bosses.
fn plate_under_two_bosses_drafted(joined: bool) -> (Brep, f64) {
    let spans = periodic_spans(&[
        [500.0, 0.0],
        [379.0, 75.7],
        [0.0, 90.0],
        [-379.0, 75.7],
        [-500.0, 0.0],
        [-329.0, -65.7],
        [0.0, -110.0],
        [329.0, -65.7],
    ]);
    let (a0, l) = outline_area_and_length(&spans);
    let h = 1.0;
    let mut b = spline_prism(&spans, h, joined);
    near("plate", vol(&b), a0 * h, 1e-9).unwrap();
    let (r, hb) = (0.24, 0.48);
    for y in [-0.240_005, 0.240_005] {
        let boss = scx_make::cylinder(
            &up([300.0, y, h]),
            mm(r),
            mm(hb),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        b = op(&b, &boss, BooleanOp::Union);
    }
    let bosses = 2.0 * PI * r * r * hb;
    near("plate and bosses", vol(&b), a0 * h + bosses, 1e-9).unwrap();
    let three = 3f64.to_radians();
    let d = draft_spline_sides(&b, three);
    let t = tan(three);
    (
        d,
        a0 * h - l * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0 + bosses,
    )
}

/// #26774 (pin ba1011fe0d, `complete_uv_trims`): a closed spline plate extruded 1, with two
/// R0.24 x 0.48 bosses joined on its top whose sides come within 1e-5 of each other, so the
/// top's inner loop runs round both and passes twice by the point between them; the plate's
/// side drafted 3 degrees about its bottom, leaning in. The section of the plate at height z is
/// the outline moved in by `d = z tan 3`, so the plate is `A0 h - L t h^2 / 2 + pi t^2 h^3 / 3`
/// (as #23104 above), and the bosses stand as they were (`2 pi r^2 hb`). The pin refused it
/// (its loop's trim curves, dropped one use at a time, ended apart at the double point); every
/// scx use carries its exact pcurve, so no completing step is needed. The outline is the
/// periodic B-spline on the issue's eight points (the app fits through them; A0 and L are
/// this outline's own, by quadrature).
#[test]
fn a_spline_plates_side_drafts_under_two_bosses_that_nearly_touch() {
    let (d, want) = plate_under_two_bosses_drafted(false);
    assert_eq!(class(&d), Class::Solid);
    near("drafted", vol(&d), want, 1e-9).unwrap();
}

/// SolidCraft 699's case of #26774 (row PF2613): the plate's side one face across a seam, as
/// the app makes it, which replace refused (`Seam`, no iso-line rule for the old seam) until
/// the drafted wall closed there. The same closed form, and a Full check clean.
#[test]
fn a_spline_plates_one_side_face_drafts_under_two_bosses_that_nearly_touch() {
    let (d, want) = plate_under_two_bosses_drafted(true);
    full_clean(&d);
    near("drafted", vol(&d), want, 1e-9).unwrap();
}

/// #17650's first step: the rounds taken off the posts. Each turns three quarters of the way
/// round its post, so its gap closes on the long arc of the post's rim: the post goes back to
/// its flat top, `750 pi` outside the box, one round or all four.
#[test]
fn deleting_rounds_of_three_quarters_of_a_turn_leaves_flat_topped_posts() {
    deleting_rounds(1, &[1]);
}

/// The pin's case: one and all four of the four posts' rounds deleted.
#[test]
#[ignore = "slow tier: about 18 s; cargo test -p scx-offset -- --ignored"]
fn deleting_the_rounds_of_four_posts_leaves_flat_topped_posts() {
    deleting_rounds(4, &[1, 4]);
}

/// Deletes the first `k` of the rounds of the box with `posts` posts, for each `k`, to the
/// box with `k` flat-topped posts and `posts - k` rounded ones.
fn deleting_rounds(posts: usize, ks: &[usize]) {
    let b = posts_with_rounded_tops(posts);
    let rounds: Vec<FaceId> = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(rounds.len(), posts);
    let (post, post_in) = eroded_post(0.0);
    let rounded = post - post_in;
    let flat = 750.0 * PI;
    let whole = 2.0 * POST_A * 2.0 * POST_C * 20.0;
    #[allow(clippy::cast_precision_loss)]
    let p = posts as f64;
    for &k in ks {
        let d = with_cx(|cx| scx_local::delete_faces(&b, &rounds[..k], cx)).unwrap();
        assert_eq!(class(&d.body), Class::Solid, "{k} deleted");
        #[allow(clippy::cast_precision_loss)]
        let n = k as f64;
        let want = whole + (p - n) * rounded + n * flat;
        near(&format!("{k} deleted"), vol(&d.body), want, 1e-9).unwrap();
    }
}
