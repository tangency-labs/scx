// Written for solidcorex. Apache-2.0.
//! The deferred shell, offset and thicken regression scenarios of the pin move to solidcore
//! 3f041184c1 (research 80 `PM1-3a` table c, `PM1-3ac as built`), each against its closed
//! form:
//!
//! - #23005 (solidcraft#22783): a pad on a 60 x 40 x 25 block exactly twice the wall wide,
//!   shelled closed. The pad's opposite insets meet in one sheet, no cavity: it stays solid.
//! - #23036: a dome (half ball) on a flat face, shelled closed with a wall reaching its
//!   radius or more. The dome's inset collapses, so it stays solid.
//! - #23084 (solidcraft#23056): a ruled loft of two closed splines thickened 3, cut across
//!   the seams by a box and by two planes: each part sound, the parts adding up to the whole.
//! - #22788 (the pin's `dome_void`): the dome shelled from half its radius up to it keeps its
//!   inset ball as a void of its own; at half its radius the two voids would touch, refused
//!   by name.
//! - #23017 (solidcraft#21299): a box drafted 1 degree, its slanted edges rounded 4 and its
//!   top loop 2, shelled 1.5 open at the bottom, against the pin's analytic volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::PatchSide;
use scx_make::loft::loft_sheet;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, shell, thicken};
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

fn close(what: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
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

fn ball(o: [f64; 3], r: f64) -> Brep {
    scx_make::sphere(&up(o), mm(r), &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// `body` shelled closed (no face open) or open at `open`, by `t` (negative: inwards).
fn shelled(case: &str, body: &Brep, open: &[FaceId], t: f64) -> Brep {
    with_cx(|cx| shell(body, open, mm(t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .body
}

// ------------------------------------------------------------------- #23005

/// #23005: the block `[-30, 30] x [-20, 20] x [0, 25]` with a pad `w x d x h` centred on its
/// top, shelled closed with a wall of half the pad's width: the pad's insets from its two
/// long sides meet in one sheet, which bounds no cavity, so the pad stays solid and the
/// cavity is the block's alone.
#[test]
fn a_pad_exactly_twice_the_wall_wide_stays_solid() {
    for [w, d, h, wall] in [
        [4.8, 4.8, 4.8, 2.4],
        [5.0, 5.0, 5.0, 2.5],
        [4.0, 8.0, 4.0, 2.0],
    ] {
        let case = format!("pad {w} x {d} x {h}, wall {wall}");
        let base = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
        let pad = block([-w / 2.0, -d / 2.0, 25.0], [w, d, h]);
        let got = shelled(&case, &op(&base, &pad, BooleanOp::Union), &[], -wall);
        assert_eq!(class(&got), Class::Solid, "{case}");
        let void = (60.0 - 2.0 * wall) * (40.0 - 2.0 * wall) * (25.0 - 2.0 * wall);
        close(&case, vol(&got), 60_000.0 + w * d * h - void, 1e-9);
    }
}

/// #23005: a 2 mm cube boss on the block `[-10, 10]² x [0, 10]` at wall 1 stays solid; at
/// 0.9 its cavity is a 0.2 x 0.2 column 2 high on the block's `18.2 x 18.2 x 8.2`.
#[test]
fn a_boss_twice_the_wall_wide_stays_solid_and_hollows_below_it() {
    let base = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    let boss = block([-1.0, -1.0, 10.0], [2.0; 3]);
    let body = op(&base, &boss, BooleanOp::Union);
    for (wall, void) in [
        (1.0, 18.0 * 18.0 * 8.0),
        (0.9, 18.2 * 18.2 * 8.2 + 0.2 * 0.2 * 2.0),
    ] {
        let case = format!("wall {wall}");
        let got = shelled(&case, &body, &[], -wall);
        assert_eq!(class(&got), Class::Solid, "{case}");
        close(&case, vol(&got), 4008.0 - void, 1e-9);
    }
}

// ------------------------------------------------------------------- #23036

/// The dome: half a ball of radius 4.
fn dome() -> f64 {
    2.0 / 3.0 * PI * 64.0
}

/// #23036: a ball of radius 4 about (0, 0, 25) on the block's top, shelled closed. At a wall
/// of 4 or 5 the dome's inset collapses and it stays solid; at 1.9 the cavity is the block's
/// and the ball of radius 2.1, overlapping in a cap 0.2 high.
#[test]
fn a_dome_on_a_flat_face_shelled_by_its_radius_stays_solid() {
    let base = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let body = op(&base, &ball([0.0, 0.0, 25.0], 4.0), BooleanOp::Union);
    let void = |w: f64| (60.0 - 2.0 * w) * (40.0 - 2.0 * w) * (25.0 - 2.0 * w);
    for w in [1.9, 4.0, 5.0] {
        let case = format!("wall {w}");
        let mut want = 60_000.0 + dome() - void(w);
        if w < 4.0 {
            let (r, h) = (4.0 - w, 4.0 - w - w);
            want -= 4.0 / 3.0 * PI * r * r * r - PI * h * h * (3.0 * r - h) / 3.0;
        }
        let got = shelled(&case, &body, &[], -w);
        assert_eq!(class(&got), Class::Solid, "{case}");
        close(&case, vol(&got), want, 1e-9);
    }
}

/// The hollow under the dome of [`a_dome_on_a_flat_face_shelled_by_its_radius_stays_solid`] over the
/// block's own, for a wall `w` from half its radius up to it: the ball of radius `4 - w` over the
/// top, and under it, `d` deep, the disc of radius `4 - sqrt(w^2 - d^2)`, rounded about the rim.
fn under_the_dome(w: f64) -> f64 {
    let r = 4.0;
    PI * (r * r * w - PI * r * w * w / 2.0 + 2.0 * w * w * w / 3.0)
        + 2.0 / 3.0 * PI * (r - w) * (r - w) * (r - w)
}

fn domed_block() -> Brep {
    op(
        &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
        &ball([0.0, 0.0, 25.0], 4.0),
        BooleanOp::Union,
    )
}

/// The dome of [`a_dome_on_a_flat_face_shelled_by_its_radius_stays_solid`] shelled closed from half
/// its radius up to it: one hollow, rounded about the rim (D218). solidcore keeps the dome's ball as
/// a hollow of its own (its test
/// `a_dome_inset_by_half_its_radius_or_more_keeps_its_ball_as_a_void_of_its_own`, solidcraft#22788)
/// and refuses the wall 2, where the two touch.
#[test]
fn a_dome_inset_by_half_its_radius_or_more_has_one_hollow_with_its_block() {
    for w in [2.0, 2.4, 3.0, 3.9] {
        let case = format!("wall {w}");
        let void = (60.0 - 2.0 * w) * (40.0 - 2.0 * w) * (25.0 - 2.0 * w);
        let want = 60_000.0 + dome() - void - under_the_dome(w);
        let got = shelled(&case, &domed_block(), &[], -w);
        assert_eq!(class(&got), Class::Solid, "{case}");
        close(&case, vol(&got), want, 1e-9);
    }
}

/// The same block drilled through by a hole of radius 2 whose axis stands 6.5 from the dome's
/// centre on the diagonal, shelled closed by 2: the wall about the hole, of radius 4, takes
/// 0.637655006 from the hollow's rounded foot (the common part of two discs, summed over the depth).
#[test]
fn a_dome_beside_a_hole_has_its_hollow_up_to_the_holes_wall() {
    let at = 6.5 / 2.0_f64.sqrt();
    let hole = scx_make::cylinder(
        &up([at, at, -1.0]),
        mm(2.0),
        mm(27.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let part = op(&domed_block(), &hole, BooleanOp::Subtract);
    let all = 60_000.0 + dome() - PI * 4.0 * 25.0;
    close("part", vol(&part), all, 1e-9);
    let got = shelled("beside a hole", &part, &[], -2.0);
    assert_eq!(class(&got), Class::Solid);
    let void = (56.0 * 36.0 - 16.0 * PI) * 21.0 + under_the_dome(2.0) - 0.637_655_006;
    close("beside a hole", vol(&got), all - void, 1e-9);
}

/// The dome with a pin of radius 1 and height 5 standing at (15, 0) on the top, shelled closed by
/// 2.4: the pin is narrower than twice the wall and stays solid, and changes nothing under the dome.
#[test]
fn a_dome_beside_a_thin_pin_has_one_hollow_with_its_block() {
    let pin = scx_make::cylinder(
        &up([15.0, 0.0, 25.0]),
        mm(1.0),
        mm(5.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let part = op(&domed_block(), &pin, BooleanOp::Union);
    let w = 2.4;
    let got = shelled("pin and dome", &part, &[], -w);
    assert_eq!(class(&got), Class::Solid);
    let void = (60.0 - 2.0 * w) * (40.0 - 2.0 * w) * (25.0 - 2.0 * w);
    let want = 60_000.0 + dome() + PI * 5.0 - void - under_the_dome(w);
    close("pin and dome", vol(&got), want, 1e-9);
}

/// #23036: a ball of radius 2 on a cylinder of radius 10 and height 20, shelled closed by
/// 2.5: the dome stays solid, the cavity is the cylinder's, radius 7.5 and height 15.
#[test]
fn a_small_dome_on_a_cylinder_stays_solid() {
    let cyl = scx_make::cylinder(
        &up([0.0; 3]),
        mm(10.0),
        mm(20.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = op(&cyl, &ball([0.0, 0.0, 20.0], 2.0), BooleanOp::Union);
    let got = shelled("the cylinder", &body, &[], -2.5);
    assert_eq!(class(&got), Class::Solid);
    let want = PI * 100.0 * 20.0 + 2.0 / 3.0 * PI * 8.0 - PI * 56.25 * 15.0;
    close("the cylinder", vol(&got), want, 1e-9);
}

// ------------------------------------------------------------------- #23084

/// #23056's sections: the 16 control points of a closed uniform cubic spline round an
/// ellipse 60 x 40 and one 50 x 32 (x across, z up).
const WIDE: [[f64; 2]; 16] = [
    [0.0, 40.0],
    [22.961, 36.9552],
    [42.4264, 28.2843],
    [55.4328, 15.3073],
    [60.0, 0.0],
    [55.4328, -15.3073],
    [42.4264, -28.2843],
    [22.961, -36.9552],
    [0.0, -40.0],
    [-22.961, -36.9552],
    [-42.4264, -28.2843],
    [-55.4328, -15.3073],
    [-60.0, 0.0],
    [-55.4328, 15.3073],
    [-42.4264, 28.2843],
    [-22.961, 36.9552],
];
const NARROW: [[f64; 2]; 16] = [
    [0.0, 32.0],
    [19.1342, 29.5641],
    [35.3553, 22.6274],
    [46.194, 12.2459],
    [50.0, 0.0],
    [46.194, -12.2459],
    [35.3553, -22.6274],
    [19.1342, -29.5641],
    [0.0, -32.0],
    [-19.1342, -29.5641],
    [-35.3553, -22.6274],
    [-46.194, -12.2459],
    [-50.0, 0.0],
    [-46.194, 12.2459],
    [-35.3553, 22.6274],
    [-19.1342, 29.5641],
];

/// The 49 Bézier points of the closed uniform cubic spline of `cvs` (16 pieces, each inner
/// knot triple), starting at its point at control point 2 and running towards control point
/// 1, as the pin's `closed_spline_section` traces it.
fn bezier_ring(cvs: &[[f64; 2]; 16]) -> Vec<[f64; 2]> {
    let q = |j: usize| cvs[(18 - j % 16) % 16];
    let mix = |w: [f64; 3], p: [[f64; 2]; 3]| {
        let s = w[0] + w[1] + w[2];
        let c = |i: usize| (w[0] * p[0][i] + w[1] * p[1][i] + w[2] * p[2][i]) / s;
        [c(0), c(1)]
    };
    let mut out = Vec::new();
    for j in 0..16 {
        let p = [q(j + 15), q(j), q(j + 1)];
        out.push(mix([1.0, 4.0, 1.0], p));
        out.push(mix([0.0, 2.0, 1.0], p));
        out.push(mix([0.0, 1.0, 2.0], p));
    }
    out.push(out[0]);
    out
}

/// #23056: the ruled loft of [`WIDE`] at y = 0 and [`NARROW`] at y = 60, one closed face
/// with a seam, thickened 3 to its outside.
fn thickened_closed_loft() -> Brep {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let mut knots = vec![0.0; 4];
    for i in 1..16 {
        knots.extend([f64::from(i); 3]);
    }
    knots.extend([16.0; 4]);
    let knots = KnotVector::new(3, knots).unwrap();
    let section = |cvs, y| {
        let points = bezier_ring(cvs).iter().map(|p| [p[0], y, p[1]]).collect();
        let curve = NurbsCurve::new(knots.clone(), points, None).unwrap();
        let on = Extent1d::new(0.0, 16.0).unwrap();
        vec![PatchSide::new(Curve::Nurbs(curve.into()), on)]
    };
    let sections = [section(&WIDE, 0.0), section(&NARROW, 60.0)];
    let sheet = loft_sheet(
        &sections,
        1,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    // outside: a point above the loft's top, beyond its wall
    let how = Thicken::Toward {
        point: Point3::new(0.0, 30.0, 100.0),
        thickness: mm(3.0),
    };
    with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap()
        .body
}

/// The volume [`thickened_closed_loft`] has if it is exact: the loft `S` swept 3 along its
/// outward normal `N`. The prism over `du dv` is the integral over its height `s` of
/// `(S_u + s N_u) x (S_v + s N_v) . N`, integrated by five Gauss points each way on every
/// piece of the spline cut in `cuts`.
fn closed_loft_truth(cuts: i32) -> f64 {
    let (a, b) = (bezier_ring(&WIDE), bezier_ring(&NARROW));
    let (near, far) = (
        (5.0 - 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0,
        (5.0 + 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0,
    );
    let r = 13.0 * 70.0_f64.sqrt();
    let rule = [
        (0.0, 128.0 / 225.0),
        (near, (322.0 + r) / 900.0),
        (-near, (322.0 + r) / 900.0),
        (far, (322.0 - r) / 900.0),
        (-far, (322.0 - r) / 900.0),
    ];
    // a section's point and first two derivatives on a piece, in (x, z)
    let bezier = |p: &[[f64; 2]], u: f64| {
        let w = 1.0 - u;
        let at = |k: usize| {
            let d = |i: usize| p[i + 1][k] - p[i][k];
            [
                w * w * w * p[0][k]
                    + 3.0 * w * w * u * p[1][k]
                    + 3.0 * w * u * u * p[2][k]
                    + u * u * u * p[3][k],
                3.0 * (w * w * d(0) + 2.0 * w * u * d(1) + u * u * d(2)),
                6.0 * (w * (d(1) - d(0)) + u * (d(2) - d(1))),
            ]
        };
        (at(0), at(1))
    };
    let mut total = 0.0;
    for piece in 0..16 {
        for cut in 0..cuts {
            for (x, wx) in rule {
                let u = (f64::from(cut) + f64::midpoint(x, 1.0)) / f64::from(cuts);
                let ((ax, az), (bx, bz)) = (bezier(&a[3 * piece..], u), bezier(&b[3 * piece..], u));
                for (y, wy) in rule {
                    let v = f64::midpoint(y, 1.0);
                    let mix = |i: usize| {
                        Vec3::new(
                            ax[i] + v * (bx[i] - ax[i]),
                            0.0,
                            az[i] + v * (bz[i] - az[i]),
                        )
                    };
                    let (su, suu) = (mix(1), mix(2));
                    let sv = Vec3::new(bx[0] - ax[0], 60.0, bz[0] - az[0]);
                    let suv = Vec3::new(bx[1] - ax[1], 0.0, bz[1] - az[1]);
                    let m = su.cross(sv);
                    let len = m.length();
                    // outwards: away from the y axis
                    let out = if m.dot(mix(0)) > 0.0 { 1.0 } else { -1.0 };
                    let n = m * (out / len);
                    // the normal's derivatives but for their part along it, which drops out
                    let nu = (suu.cross(sv) + su.cross(suv)) * (out / len);
                    let nv = suv.cross(sv) * (out / len);
                    let first = (su.cross(nv) + nu.cross(sv)).dot(n) * out;
                    let second = nu.cross(nv).dot(n) * out;
                    let prism = 3.0 * len + 4.5 * first + 9.0 * second;
                    total += prism * wx * wy / (4.0 * f64::from(cuts));
                }
            }
        }
    }
    total
}

/// #23084: a box across the seams at y = 30, and the half-spaces x >= 38 and z >= 25 (each
/// a box beyond the wall), cut from and kept of the thickened loft: every part a sound
/// solid, each pair adding up to the wall's volume.
#[test]
fn cuts_across_the_seams_of_a_thickened_closed_loft_are_sound() {
    let wall = thickened_closed_loft();
    assert_eq!(class(&wall), Class::Solid);
    // the sheet, its offset and the two ruled walls; the pin's count
    assert_eq!(wall.faces().len(), 4);
    let whole = vol(&wall);
    let truth = closed_loft_truth(2);
    close("the quadrature", closed_loft_truth(1), truth, 1e-9);
    // the net is within half the zone of the offset: 5e-7 over 3 thick
    close("the wall", whole, truth, 2e-7);
    for (name, tool, faces) in [
        (
            "the notch",
            block([15.0, 30.0, 0.0], [30.0, 40.0, 60.0]),
            Some(7),
        ),
        (
            "x >= 38",
            block([38.0, -10.0, -60.0], [40.0, 80.0, 120.0]),
            None,
        ),
        (
            "z >= 25",
            block([-80.0, -10.0, 25.0], [160.0, 80.0, 40.0]),
            None,
        ),
    ] {
        let cut = op(&wall, &tool, BooleanOp::Subtract);
        let kept = op(&wall, &tool, BooleanOp::Intersect);
        assert_eq!(class(&cut), Class::Solid, "{name}: the cut");
        assert_eq!(class(&kept), Class::Solid, "{name}: the part kept");
        // the notch's three planes, the pin's count
        if let Some(faces) = faces {
            assert_eq!(cut.faces().len(), faces, "{name}");
        }
        close(name, vol(&cut) + vol(&kept), whole, 2e-8);
    }
}

// ------------------------------------------------------------------- #23017

/// The edges whose curve's points at a few parameters all satisfy `on`.
fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                on(curve.point(t))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(case: &str, b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body
}

/// #23017: the 80 x 50 rectangle extruded 10 with a 1 degree inward draft (a frustum), its
/// four slanted edges rounded 4, its top loop 2, shelled 1.5 inwards open at the bottom.
/// The pin's analytic volume (its case's method, converged to 3e-10): 8884.295533.
#[test]
fn a_drafted_box_with_rounded_edges_shells_open_at_its_bottom() {
    let t = 10.0 * scx_num::fmath::tan(1.0_f64.to_radians());
    let corners: Vec<Point3> = [(0.0, 0.0), (10.0, t)]
        .iter()
        .flat_map(|&(z, d)| {
            [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
                .map(|(sx, sy)| Point3::new(sx * (40.0 - d), sy * (25.0 - d), z))
        })
        .collect();
    let rings = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let frustum = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let slanted: Vec<EdgeId> = frustum
        .edges()
        .filter(|e| (e.start().point().z - e.end().point().z).abs() > 1.0)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(slanted.len(), 4);
    let b = rounded("the slanted edges", &frustum, slanted, 4.0);
    let top = edges(&b, |p| (p.z - 10.0).abs() < 1e-9);
    assert_eq!(top.len(), 8);
    let b = rounded("the top loop", &b, top, 2.0);
    let bottom = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12 && s.frame().origin().z.abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let got = shelled("the shell", &b, &[bottom], -1.5);
    assert_eq!(class(&got), Class::Solid);
    assert_eq!(got.faces().len(), 35);
    close("the shell", vol(&got), 8884.295533, 1e-6);
}
