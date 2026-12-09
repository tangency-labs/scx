// Written for solidcorex. Apache-2.0.
//! Truths for the pin-test fillet cases row PF1377 left undecided: what each blend should
//! take off or add, worked out here from the part's geometry, with no piece of the blend's
//! code. Each test runs scx on the case's recorded body and checks its volume against that.
//!
//! **Rounds on a hollow** (`blend_hollow.rs`, #1668's box: 104 x 64 x 42 hollowed 100 x 60 x 40,
//! so 2 mm walls, 39552 of material). The outer top edge rounded R7 takes the corner square
//! less the quarter disc, `A = (1 - pi/4) 49`, along 104; the inside corner edge rounded R7
//! adds `A` along its length. The outer round's arc (centre (25, 35) in (y, z)) runs through
//! the hollow's corner (30, 40) (7.07 from it), but everything of the hollow it would open lies
//! in what the inside round adds: the inside round's arc (centre `(y_in - 7, 33)`) stays below
//! the outer one's over the whole corner square for every wall from 1 to 3, so the wall left
//! is the crescent between them, 2 thick where it meets the flat walls. The pin refuses all
//! three as breaking through (it counts the inside round as fill only where it ends square on
//! both sides and meets no other round), naming the outer round's own fit 4 + 2 sqrt2.
//! - the hollow turned 0.02 rad about z (`tapered_hollow`, the wall 1 to 3): the hollow is
//!   the same volume and the inside edge 100 long, so `39552 - 4 A`, the pin's own closed form
//!   for the square hollow;
//! - the hollow's +x end cut on `x - 0.1 y = 46` (`oblique_end`, 49152 of material): the
//!   inside round runs from x = -50 to that plane, `x = 46 + 0.1 y` at each point of its
//!   section, so it adds `96 A + 0.1 integral(y dA) = 99 A - 0.1 K`, `K = 7^3 (5/6 - pi/4)`
//!   (the section's first moment about the wall y = 30, the spandrel's `r^3 (5/6 - pi/4)`);
//! - the inside round with the hollow's inside roof edge at x = 50 rounded R7 too, mitred
//!   (`Turn::Mitre`: the rounds run on to where they cross): each fill a prism to the corner
//!   (100 and 60 long), their union the fill, so less their common part in the corner cube,
//!   `integral_0^7 (7 - sqrt(49 - w^2))^2 dw = 7^3 (5/3 - pi/2)`.
//!
//! **Unequal rounds at a box's corners** (`blend.rs`, the 50 x 50 x 15 box, its uprights R2 and
//! bottom edges R0.5): the pin test's own Pappus closed form. Both sides meet it (the pin's
//! answer recorded at the first parity table, 1.07 under it, was an older pin's).
//!
//! **Bands crossing** (`blend_crossing.rs`): #871's part rounded R1 along both end faces, its
//! 1.26 wall under the two rounds' 2 mm, and the ring whose 0.8 chamfers cross by 0.024 at the
//! triangle's corners. The pin refuses both (`BandsOverlap`, `NoRoom`); scx builds each blend
//! as its rounds or chamfers alone would, the part two of them would take taken once, so they
//! meet at a ridge. The volume of that is worked out here: each blend alone, by Pappus along
//! its mitred band, less the overlap counted twice (a quadrature split at every kink).
//!
//! **The sloped boss's chamfer** (`blend.rs`, the open boss): both kernels chamfer it at fixed
//! offsets set by the wedge at the edge's parameter middle, and differ only by where that
//! middle falls on their curves (scx's ellipse by angle, the pin's rational spline): the
//! volume is worked out here for given offsets by the divergence theorem.

use std::f64::consts::PI;

use scx_num::fmath::{self, hypot, powi};

use super::{BUDGET, Cx, Document, NoTrace, Scratch, Settings, Stop};
use scx_brep::EdgeShape;
use scx_brep::op::PlainCx;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

/// The spandrel of a unit round: the corner square less the quarter disc.
const SPANDREL: f64 = 1.0 - PI / 4.0;

/// The case's first call through scx: the body's volume before and after the blend.
fn blended(key: &str) -> (f64, f64) {
    let cs = super::pt_calls();
    let c = cs
        .iter()
        .find(|c| c.case == key && c.index == 0)
        .ok_or_else(|| format!("{key}: no call"))
        .unwrap();
    let o = super::open(&c.record).unwrap();
    let (asks, opts) = super::asks(c, &o).map_err(|l| l.why()).unwrap();
    let doc = Document::default();
    let settings = Settings::new().with_budget(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let d = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .map_err(|e| format!("{key}: {e:?}"))
        .unwrap();
    (
        super::scx_volume(&o.body).unwrap(),
        super::scx_volume(&d.done.body).unwrap(),
    )
}

/// `got` within `1e-11` of `want`, relative: scx meets every truth here within 1e-15 (12-09),
/// and the smallest term a truth carries (the ring's crossing, 3 x 9.3e-7 of 18733) is 1.5e-10.
fn near(key: &str, what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-11 * want,
        "{key}: {what} {got:.9} against {want:.9}"
    );
}

/// Row PF1377: the R7 outer round with the inside round on #1668's hollow, its three
/// variants. scx builds each with the volume worked out above; the pin refuses all three.
#[test]
fn outer_and_inside_rounds_on_a_hollow_meet_their_closed_forms() {
    let a = SPANDREL * 49.0;
    let k = 343.0 * (5.0 / 6.0 - PI / 4.0);
    for (key, part, want) in [
        // the inside round meeting the end's roof round, mitred
        (
            "pt-2ab8b09bf6165aeb",
            39552.0,
            39552.0 + a * (100.0 + 60.0 - 104.0) - 343.0 * (5.0 / 3.0 - PI / 2.0),
        ),
        // the inside round ending on the oblique end face
        (
            "pt-6ed697ea8d9a9db5",
            49152.0,
            49152.0 - 104.0 * a + 99.0 * a - 0.1 * k,
        ),
        // the hollow turned, the inside round skew to the outer one
        ("pt-a23cd84fff75a4fc", 39552.0, 39552.0 - 4.0 * a),
    ] {
        let (before, after) = blended(key);
        near(key, "part", before, part);
        near(key, "rounded", after, want);
    }
}

/// Row PF1377: the 50 x 50 x 15 box with its four uprights R2 and its bottom edges R0.5, the
/// edges picked in either order: the pin test's closed form
/// `V = 37500 - 60 R^2 s - 4 (50 - 2R) r^2 s - 2 pi (R r^2 s - r^3 (5/6 - pi/4))`, `s` the
/// spandrel (each corner's torus sweeps the bottom round's section a quarter turn about the
/// upright's axis: Pappus with the section's first moment).
#[test]
fn unequal_upright_and_bottom_rounds_meet_the_pappus_volume() {
    let (big, small) = (2.0_f64, 0.5_f64);
    let want = 37500.0
        - 4.0 * 15.0 * big * big * SPANDREL
        - 4.0 * (50.0 - 2.0 * big) * small * small * SPANDREL
        - 2.0 * PI * (big * small * small * SPANDREL - powi(small, 3) * (5.0 / 6.0 - PI / 4.0));
    for key in ["pt-4eaf4f6509d0f016", "pt-d35549516be9439c"] {
        let (before, after) = blended(key);
        near(key, "box", before, 37500.0);
        near(key, "rounded", after, want);
    }
}

/// The integral of `f` over `[a, b]` by Gauss-Legendre on `pieces` equal pieces: `f` smooth
/// on each piece (the callers split at every kink).
fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64, pieces: u32) -> f64 {
    let gl = super::rollover::gauss_legendre(20);
    let h = (b - a) / f64::from(pieces);
    (0..pieces)
        .map(|k| {
            let (lo, hi) = (a + h * f64::from(k), a + h * f64::from(k + 1));
            let (m, w) = (0.5 * (lo + hi), 0.5 * (hi - lo));
            gl.iter().map(|&(t, g)| g * f(m + w * t)).sum::<f64>() * w
        })
        .sum()
}

/// #871's part (`blend_crossing.rs`): a plate 14 x 21.5 x 10 under a block 10 high between
/// y = `WALL_A` and `WALL_B`, a window y 14 to 19.2, z 7 to 14.1 through both, along x from
/// 9.5 to 23.5.
const WALL_A: f64 = 12.744_373_655_385_26;
const WALL_B: f64 = 22.692_759_633_669_36;

/// What an R1 round of an end face's edge takes off at in-face distance `d` from the edge:
/// the depth into the part under the round's arc, `1 - sqrt(1 - (1 - d)^2)`.
fn round_depth(d: f64) -> f64 {
    1.0 - (1.0 - (1.0 - d) * (1.0 - d)).max(0.0).sqrt()
}

/// The part of one end face that two R1 rounds take off together across the 1.26 wall between
/// the block's side y = `WALL_A` and the window's side y = 14: the integral over the face of
/// the smaller of the two depths, where both bands reach.
///
/// Each band's in-face distance is mitred at the face's corners: the face turns concave at
/// (A, 10) (the block's side and the plate's top) and at the window's corner (14, 14.1), and a
/// mitred band there is the distance to the farther of the two edges' lines (the rounds run
/// on to where they cross, the bisector). So from the block's side `max(y - A, 10 - z)`, from
/// the window's `max(14 - y, z - 14.1)`; both are under 1 for y in [13, A + 1], z in [9, 15.1].
fn wall_overlap() -> f64 {
    let a = WALL_A;
    let (y_mid, y_hi) = (0.5 * (a + 14.0), a + 1.0);
    let at_y = |y: f64| {
        let depth = |z: f64| {
            let left = (y - a).max(10.0 - z);
            let right = (14.0 - y).max(z - 14.1);
            round_depth(left).min(round_depth(right))
        };
        // kinks in z: where each distance turns at its corner's bisector, and where the two
        // distances' larger one changes (z = y - 4 below, z = 14.1 + y - A above)
        let (z_lo, z_hi) = (10.0 - (y - a), 14.1 + (14.0 - y));
        let mut cuts = vec![9.0, z_lo, z_hi, 15.1, y - 4.0, 14.1 + y - a];
        cuts.retain(|z| (9.0..=15.1).contains(z));
        cuts.sort_by(f64::total_cmp);
        cuts.windows(2)
            .map(|w| integral(&depth, w[0], w[1], 2))
            .sum::<f64>()
    };
    integral(&at_y, 13.0, y_mid, 8) + integral(&at_y, y_mid, y_hi, 8)
}

/// Row PF1377 (ruled 12-06, kept boss in a band: a valid body meeting the solid's closed form
/// is SCX-BETTER where the pin refuses): #871's part rounded R1 along every edge of both end
/// faces. The 1.26 wall between the block's side and the window is under the two rounds' 2
/// mm, so their bands overlap there; the pin refuses (`BandsOverlap`), scx builds the two
/// rounds meeting at a ridge (their arcs cross 0.072 into the part). Each round alone takes
/// its spandrel along its edge, mitred at the face's corners: along the face's two loops
/// (83 and 24.6 long) the concave corners give back what the convex ones take, so the pin's
/// own `2 L (1 - pi/4)` for the radii that fit (its test, R0.5 and R0.62); where the bands
/// overlap, the part both would take is taken once ([`wall_overlap`] on each end face).
#[test]
fn rounds_both_sides_of_the_thin_wall_meet_at_the_ridge_s_volume() {
    let key = "pt-9ef9bb24a6efd491";
    let part = 14.0 * (21.5 * 10.0 + (WALL_B - WALL_A) * 10.0 - 5.2 * 7.1);
    let length = 2.0 * (21.5 + 20.0) + 2.0 * (5.2 + 7.1);
    let overlap = wall_overlap();
    let want = part - 2.0 * (length * SPANDREL - overlap);
    let (before, after) = blended(key);
    near(key, "part", before, part);
    near(key, "rounded", after, want);
}

/// The ring of `blend_crossing.rs` (#871's file, the ring-corner chamfers): a disc r 14.5,
/// 40 high, less an equilateral triangle of side 21 about its axis (corners 7 sqrt3 out).
const RING_R: f64 = 14.5;
const TRIANGLE_CORNER: f64 = 12.124_355_652_982_143;

/// What the outer and inner 0.8 chamfers of the ring's top would both take near one of the
/// triangle's corners: the integral of the smaller depth where both reach. The outer
/// chamfer's depth at radius `rho` is `rho - 13.7`; the inner ones' is `0.8 - max(d1, d2)`,
/// `d` the distance from each side's line (mitred: the face turns 300 degrees at the corner,
/// so the bands run on to the bisector). Along the bisector the inner bands reach 1.6 past
/// the corner, to 13.724: 0.024 past where the outer band starts.
fn ring_overlap() -> f64 {
    let inner = |x: f64, y: f64| 0.8 - (0.5 * (x - TRIANGLE_CORNER) + 0.75_f64.sqrt() * y.abs());
    let outer = |x: f64, y: f64| hypot(x, y) - (RING_R - 0.8);
    // the region is symmetric in y; for y >= 0, x from the outer band's start to the inner
    // band's end
    let x_end = |y: f64| TRIANGLE_CORNER + 2.0 * (0.8 - 0.75_f64.sqrt() * y);
    let x_start = |y: f64| (powi(RING_R - 0.8, 2) - y * y).sqrt();
    // where the two meet: the region's top in y, by bisection
    let (mut lo, mut hi) = (0.0, 0.1);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if x_end(m) > x_start(m) {
            lo = m;
        } else {
            hi = m;
        }
    }
    let y_top = 0.5 * (lo + hi);
    let at_y = |y: f64| {
        let (a, b) = (x_start(y), x_end(y));
        if b <= a {
            return 0.0;
        }
        let depth = |x: f64| outer(x, y).min(inner(x, y)).max(0.0);
        // the kink where the depths are equal, by bisection
        let (mut l, mut h) = (a, b);
        for _ in 0..80 {
            let m = 0.5 * (l + h);
            if outer(m, y) < inner(m, y) {
                l = m;
            } else {
                h = m;
            }
        }
        integral(&depth, a, l, 1) + integral(&depth, l, b, 1)
    };
    2.0 * integral(&at_y, 0.0, y_top, 8)
}

/// Row PF1377: the ring's three triangle top edges and its outer top edge chamfered 0.8. The
/// bands cross near the triangle's corners (by 0.024); the pin refuses (`NoRoom`), scx builds
/// the chamfers meeting at a ridge there. Each chamfer alone: the outer one a 0.8 x 0.8
/// triangle revolved at radius 14.5 - 0.8/3 (Pappus); each inner one its triangle along its
/// side, mitred at the corners, the band at offset t from the side `21 + 2 sqrt3 t` long; and
/// the part both would take is taken once ([`ring_overlap`] at each corner).
#[test]
fn ring_chamfers_crossing_at_the_corners_meet_the_ridge_s_volume() {
    let key = "pt-e98485a8ee468f6a";
    let ring = (PI * RING_R * RING_R - 3.0_f64.sqrt() / 4.0 * 21.0 * 21.0) * 40.0;
    let outer = 2.0 * PI * (RING_R - 0.8 / 3.0) * 0.32;
    // per side: integral_0^0.8 (0.8 - t) (21 + 2 sqrt3 t) dt
    let inner = 3.0 * (21.0 * 0.32 + 2.0 * 3.0_f64.sqrt() * (0.8 * 0.32 - 0.512 / 3.0));
    let want = ring - outer - inner + 3.0 * ring_overlap();
    let (before, after) = blended(key);
    near(key, "ring", before, ring);
    near(key, "chamfered", after, want);
}

/// Edge `at` of `b`, found by walking each edge's curve (a body built here has no case key).
fn edge_through(b: &scx_brep::Brep, at: Point3) -> scx_brep::EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=400).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                (curve.point(t) - at).length() < 1e-2
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// `b` with the edge through `at` chamfered `d` by `d`, and its volume taken off.
fn chamfered_off(b: &scx_brep::Brep, at: Point3, d: f64) -> f64 {
    use scx_blend::{BlendAsk, Chamfer, Size};
    let ask = BlendAsk {
        edges: vec![edge_through(b, at)],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: scx_surface::blend::Section::Chord,
    };
    let doc = Document::default();
    let done = scx_blend::blend(b, &[ask], &mut PlainCx::new().cx(&doc))
        .map_err(|e| format!("{e:?}"))
        .unwrap();
    super::scx_volume(b).unwrap() - super::scx_volume(&done.done.body).unwrap()
}

/// Row PF1377, the open-chamfer end rule (ruling 12-09): the truth for a chamfer that ends on a
/// face oblique to its edge is the chamfer's surface continued along its spine past the edge's
/// end and cut by that face. Checked here where the closed form is simple: a box 10 wide
/// (y) and 6 high (z), its top edge at y = 0 chamfered d x d along x, ending on the plane
/// `x = C - A y` (the box runs from x = 0). The chamfer is a plane, so continuing it is
/// moot, and the removed part is the triangle `y + (6 - z) <= d` along x up to the plane:
/// `integral (C - A y) dA = C d^2/2 - A (d^2/2)(d/3)` (the triangle's first moment about
/// y = 0 is its area times d/3). scx meets it for a plane tilted either way, and square
/// (A = 0): 59.333333333333 for C 30, A 0.5, d 2. The pin (probe on ba1011fe0d, 12-09) removes
/// 59.33333333333349, 59.99999999999977 and 60.66666666666652 for A = 0.5, 0, -0.5, the same
/// closed forms to 3e-15: neither kernel sits under the rule here, so the sloped boss's gap
/// is not in the end rule (see the D test below and 88 blend-oracles-2).
#[test]
fn chamfer_ending_on_an_oblique_plane_meets_the_box_closed_form() {
    let (c, d) = (30.0, 2.0);
    for a in [0.5, 0.0, -0.5] {
        let pts = [[0.0, 0.0], [c, 0.0], [c - 10.0 * a, 10.0], [0.0, 10.0]];
        let doc = Document::default();
        let segs = (0..4)
            .map(|i| {
                let (p, q) = (pts[i], pts[(i + 1) % 4]);
                scx_planar::Segment::line(
                    scx_num::vector2d::Point2::new(p[0], p[1]),
                    scx_num::vector2d::Point2::new(q[0], q[1]),
                )
            })
            .collect();
        let region = scx_planar::Region::new(segs, vec![], doc.resolution()).unwrap();
        let b = scx_make::extrude(
            &region,
            &scx_num::frame::Frame::WORLD,
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(6.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let want = d * d / 2.0 * c - a * (d * d / 2.0) * d / 3.0;
        let got = chamfered_off(&b, Point3::new(c / 2.0, 0.0, 6.0), d);
        near("oblique-box", &format!("removed, A {a}"), got, want);
    }
}

/// Row PF1377, the same rule on a curved chamfer: a cylinder of radius R = 3, 6 high, cut by
/// the wall `x = S0` (it keeps `x < S0`), its top rim's arc (from the wall round through
/// x = -3 to the wall) chamfered 1 by 1. The chamfer is a cone about the axis; continued past
/// the arc's ends and cut by the wall, what it takes off is
/// `integral_{R-d}^{R} r (d - R + r) (2 pi - 2 acos(S0 / r)) dr`: at radius `r` (the cone's
/// section is the triangle `R - r + (6 - z) <= d`) the sector of angles with `r cos t < S0`.
/// For S0 = 1.5: 5.785717566268. scx: within 1e-14 of it. The pin (probe, 12-09): 5.785717566268.
#[test]
fn rim_chamfer_ending_on_a_wall_meets_the_cone_cut_by_it() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let (r, h, d, s0) = (3.0, 6.0, 1.0, 1.5);
    let doc = Document::default();
    let cyl = scx_make::cylinder(
        &Frame::WORLD,
        Length::from_mm(r),
        Length::from_mm(h),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cutter = scx_make::block(
        &Frame::new(Point3::new(s0, -5.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        [
            Length::from_mm(5.0),
            Length::from_mm(10.0),
            Length::from_mm(h + 2.0),
        ],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_boolean::boolean(&cyl, &cutter, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let want = integral(
        &|q: f64| q * (d - r + q) * (2.0 * PI - 2.0 * fmath::acos(s0 / q)),
        r - d,
        r,
        8,
    );
    let got = chamfered_off(&b, Point3::new(-r, 0.0, h), d);
    near("d-rim", "removed", got, want);
}

/// Gauss-Legendre (20 points) on `[a, b]`, split in halves until a piece's rule and its halves'
/// agree within that piece's share of `tol`: the integral and the sum of those disagreements,
/// a bound on the error for `f` analytic on `[a, b]` (the rule's error on a half is far
/// below its disagreement with the whole). A piece still split at depth 40 gives an infinite
/// bound.
fn adaptive_bounded(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> (f64, f64) {
    fn rule(f: &dyn Fn(f64) -> f64, a: f64, b: f64, gl: &[(f64, f64)]) -> f64 {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        gl.iter().map(|&(t, w)| w * f(m + h * t)).sum::<f64>() * h
    }
    fn go(
        f: &dyn Fn(f64) -> f64,
        (a, b): (f64, f64),
        whole: f64,
        tol: f64,
        gl: &[(f64, f64)],
        depth: u32,
    ) -> (f64, f64) {
        let m = 0.5 * (a + b);
        let (l, r) = (rule(f, a, m, gl), rule(f, m, b, gl));
        let gap = (whole - (l + r)).abs();
        if gap <= tol {
            return (l + r, gap);
        }
        if depth >= 40 {
            return (l + r, f64::INFINITY);
        }
        let (vl, el) = go(f, (a, m), l, 0.5 * tol, gl, depth + 1);
        let (vr, er) = go(f, (m, b), r, 0.5 * tol, gl, depth + 1);
        (vl + vr, el + er)
    }
    let gl = super::rollover::gauss_legendre(20);
    go(f, (a, b), rule(f, a, b, &gl), tol, &gl, 0)
}

/// The sloped boss of the pin's `open_sloped_boss_end_refusals_name_the_interior_peak_that_fits`
/// (`blend.rs`): the cylinder `R = 3` about z, its top cut on the plane `z = 8 + K y`,
/// `K = 1/sqrt3` (30 degrees), and a slot `x` in `[s0, s1]` down to `z = 4`. The rim is an
/// ellipse over the circle; the edge chamfered (picked at `(-3, 0, 8)`) is its piece from the
/// vertex at the top's high point, angle `pi/2` round the axis, to the slot's wall `x = s0`
/// at `2 pi - acos(s0 / R)` (the rim's piece from that wall to the high point is another
/// edge, left as it is).
const BOSS_R: f64 = 3.0;

/// The top's slope `K` and the length `N = sqrt(1 + K^2)` of its normal `(0, -K, 1)`.
fn boss_top() -> (f64, f64) {
    let k = 1.0 / 3.0_f64.sqrt();
    (k, hypot(1.0, k))
}

/// The chamfer's two feet at angle `phi` round the axis, and their derivatives in `phi`, for
/// offsets `r` off both faces (the definition both kernels document: a chamfer of distances
/// becomes fixed offsets, the straight chord between the feet of the point that stands `r`
/// off each face). That point runs on the cylinder `R - r` and the plane `r` under the top,
/// `S = ((R - r) c, (R - r) s, 8 + K (R - r) s - r N)`; its foot on the cylinder is `S`
/// pushed `r` out along the radius, on the top `S + r n`, `n = (0, -K, 1) / N`.
fn boss_feet(phi: f64, r: f64) -> [[f64; 3]; 4] {
    let (k, n) = boss_top();
    let (s, c) = (fmath::sin(phi), fmath::cos(phi));
    let rho = BOSS_R - r;
    let z = 8.0 + k * rho * s - r * n;
    [
        [BOSS_R * c, BOSS_R * s, z],
        [rho * c, rho * s - r * k / n, z + r / n],
        [-BOSS_R * s, BOSS_R * c, k * rho * c],
        [-rho * s, rho * c, k * rho * c],
    ]
}

/// The flux of the field `(x - s0, 0, 0)` through the chamfer's ruling at `phi`, per unit
/// `phi`: `integral (x - s0) (S_phi x S_u)_x du` over `S = F1 + u (F2 - F1)`, `u` in `[0, 1]`
/// cut to the part with `x <= s0` (the slot's wall cuts the chamfer). Both factors are linear
/// in `u`, so the integral over `u` is exact.
fn boss_ruling_flux(phi: f64, r: f64, s0: f64) -> f64 {
    let [f1, f2, g1, g2] = boss_feet(phi, r);
    let w = [f2[0] - f1[0], f2[1] - f1[1], f2[2] - f1[2]];
    let c0 = g1[1] * w[2] - g1[2] * w[1];
    let c1 = (g2[1] - g1[1]) * w[2] - (g2[2] - g1[2]) * w[1];
    let (x0, x1) = (f1[0] - s0, w[0]);
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    if x1 > 0.0 {
        hi = hi.min(-x0 / x1);
    } else if x1 < 0.0 {
        lo = lo.max(-x0 / x1);
    } else if x0 > 0.0 {
        return 0.0;
    }
    if hi <= lo {
        return 0.0;
    }
    let f = |u: f64| x0 * c0 * u + 0.5 * (x0 * c1 + x1 * c0) * u * u + x1 * c1 * powi(u, 3) / 3.0;
    f(hi) - f(lo)
}

/// Where `g` changes sign in `[a, b]`, by bisection to the last bit.
fn sign_change(g: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let below = g(a) <= 0.0;
    loop {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            return m;
        }
        if (g(m) <= 0.0) == below {
            a = m;
        } else {
            b = m;
        }
    }
}

/// What the chamfer of offsets `r` takes off the boss whose slot wall is `x = s0`, the edge
/// from the vertex at angle `start` to the wall, and a bound on the quadrature's error. By the
/// divergence theorem with the field `(x - s0, 0, 0)` (divergence 1), which vanishes on the
/// slot's wall and has no flux through the top (its normal has no x part): the flux through
/// the cylinder's strip between the edge and the chamfer's rail on it, less that through the
/// chamfer (whose outward side faces the part kept), plus that through the end cap at `start`.
/// The chamfer ends square to the edge at the vertex, as both kernels end it where the rim
/// runs on unchamfered: its ruling there lies in the plane `x = R cos(start)` with the vertex,
/// so the cap is the triangle of the vertex and the ruling's feet. At the wall the chamfer is
/// continued along its spine and cut by the wall (ruled 12-09, checked on the box and the
/// cone above): its rulings past the edge's end still reach `x < s0` by their top foot until
/// that foot crosses the wall. Each integrand is analytic between those crossings.
fn boss_chamfer_removed(s0: f64, r: f64, start: f64) -> (f64, f64) {
    let (k, n) = boss_top();
    let end = 2.0 * PI - fmath::acos(s0 / BOSS_R);
    let tol = 1e-13;
    // the cylinder's strip: the edge at height 8 + K R s, the rail K r s + r N under it
    let strip = |th: f64| {
        let (s, c) = (fmath::sin(th), fmath::cos(th));
        (BOSS_R * c - s0) * c * BOSS_R * r * (k * s + n)
    };
    let (cylinder, e0) = adaptive_bounded(&strip, start, end, tol);
    let past = sign_change(&|p| boss_feet(p, r)[1][0] - s0, end, 2.0 * PI);
    let flux = |p: f64| boss_ruling_flux(p, r, s0);
    let (on_edge, e1) = adaptive_bounded(&flux, start, end, tol);
    let (beyond, e2) = adaptive_bounded(&flux, end, past, tol);
    let [f1, f2, ..] = boss_feet(start, r);
    let (s, c) = (fmath::sin(start), fmath::cos(start));
    let v = [BOSS_R * c, BOSS_R * s, 8.0 + k * BOSS_R * s];
    let (a, b) = (
        [f1[0] - v[0], f1[1] - v[1], f1[2] - v[2]],
        [f2[0] - v[0], f2[1] - v[1], f2[2] - v[2]],
    );
    let area = 0.5
        * hypot(
            hypot(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2]),
            a[0] * b[1] - a[1] * b[0],
        );
    // the cap's outward normal is +x: the edge runs from it into x < R cos(start)
    let cap = (v[0] - s0) * area;
    (cylinder - on_edge - beyond + cap, e0 + e1 + e2)
}

/// The angle round the axis of `p`, in `[0, 2 pi)`.
fn round_axis(p: Point3) -> f64 {
    fmath::atan2(p.y, p.x).rem_euclid(2.0 * PI)
}

/// The chamfer's offsets for setbacks `d` on the boss's edge `e` of `b` (the one picked at
/// `(-3, 0, 8)`), and the angle of the edge's vertex on the top's high point. Both kernels turn
/// a chamfer's distances into offsets once, at the wedge where the edge's interval has its
/// middle (an open chain's rule, the pin's `prepare_sized_offsets`, scx's `measure_chain`), and
/// keep those offsets all along: `r = d / tan(b/2)`, `b` the angle between the faces' outward
/// normals there, `cos b = (cos t, sin t, 0) . (0, -K, 1) / N = -K sin t / N` at angle `t`.
/// The middle is read off the edge's own curve: where it falls depends on how that curve is
/// parameterised (module docs).
fn boss_offsets(b: &scx_brep::Brep, e: scx_brep::EdgeId, d: f64) -> Option<(f64, f64)> {
    let (k, n) = boss_top();
    let EdgeShape::Curve { curve, interval } = b.edge(e)?.shape() else {
        return None;
    };
    let mid = round_axis(curve.point(interval.evaluate(0.5)));
    let normals = fmath::acos(-k * fmath::sin(mid) / n);
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    let high = if ends[0].y > ends[1].y {
        ends[0]
    } else {
        ends[1]
    };
    Some((d / fmath::tan(0.5 * normals), round_axis(high)))
}

/// Row PF1377: the sloped boss's edge chamfered 1 (`pt-93c8cb20ea20bcd1`, the slot at
/// `s0 = 1.5`). The truth is [`boss_chamfer_removed`] at the offsets [`boss_offsets`] reads
/// off the recorded edge, the quadrature's bound under `1e-12`.
///
/// scx parameterises the edge by its angle round the axis, so its middle is at 195 degrees
/// (the arc runs from 90 to 300): offsets 1.138986997618, 7.277431081769 taken off. The pin's
/// edge is a rational spline whose parameter's middle lies at 194.468 degrees (the faces'
/// normals 82.823974564848 degrees apart there, read by a probe on ba1011fe0d, 12-09):
/// offsets 1.133799069024 and the definition gives 7.215678070074, the pin's 7.215678070072
/// (to 3e-13). So both kernels build the same chamfer of fixed offsets, ended the same way,
/// and differ only by where the edge's middle is: the wedge, read 0.53 degrees apart, gives
/// offsets 0.46% apart and 0.86% of the volume. The 12-09 oracle (7.693592) chamfered the
/// rim's whole arc from the wall round to the wall at offsets equal to the size; the edge
/// stops at the top's high point, and its wedge at either middle is not square.
#[test]
fn sloped_boss_chamfer_takes_off_its_fixed_offsets_volume() {
    let (key, s0, d) = ("pt-93c8cb20ea20bcd1", 1.5, 1.0);
    let cs = super::pt_calls();
    let c = cs.iter().find(|c| c.case == key && c.index == 0).unwrap();
    let o = super::open(&c.record).unwrap();
    let (asks, _) = super::asks(c, &o).map_err(|l| l.why()).unwrap();
    let (r, start) = boss_offsets(&o.body, asks[0].edges[0], d).unwrap();
    assert!(
        (start - 0.5 * PI).abs() < 1e-12,
        "{key}: the edge starts at {start}"
    );
    let (want, bound) = boss_chamfer_removed(s0, r, start);
    assert!(bound < 1e-12, "{key}: quadrature bound {bound}");
    // the pin's middle: its faces' normals 82.823974564848 degrees apart (probe)
    let pin_r = d / fmath::tan(0.5 * 82.823_974_564_848_f64.to_radians());
    let (pin_want, _) = boss_chamfer_removed(s0, pin_r, start);
    near(
        key,
        "the pin's removed (probe)",
        7.215_678_070_072,
        pin_want,
    );
    // scx's chamfer is a fitted net: its rail on the cylinder lies within 4e-11 of the
    // offset and 2.3e-10 of the cylinder (sampled, 12-09), and the volume within 1.6e-10
    // relative; held to 1e-9 (the pin's exact chamfer meets its middle's to 3e-13 above)
    let (before, after) = blended(key);
    let got = before - after;
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{key}: removed {got:.12} against {want:.12}"
    );
}
