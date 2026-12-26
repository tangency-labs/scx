// Written for solidcorex. Apache-2.0.
//! Whole-body cases of the pin's Boolean changes of repin c31 (row PF8063), from plain values:
//!
//! - #37511 (SolidCraft `bore_rim_box_side.rs`): a box side a hair inside a chamfered bore. Its
//!   plane crosses each rim of the bore twice, 0.005 to 0.019 mm apart.
//! - #34720 (solidcore-ops `boolean.rs`): cross holes that overlap by 0.00002 mm, at 0.6 mm to
//!   60 m.
//! - #38526 (SolidCraft `rounded_boxes_join.rs`): two boxes of one size with all edges rounded,
//!   by two radii, joined.
//! - #37335 (SolidCraft `flush_side_that_dips.rs`): a plate whose spline side runs flush with a
//!   box's top and dips through it.
//!
//! Truth: the volumes are integrals or closed forms. Where the pin's own test takes a refusal
//! too, the case here says so and asks for the right volume or a refusal, never a wrong body.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_joined};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment, nurbs_segments};

use crate::sc::b3::{block, chamfer, cylinder, faces, fillet, mm, p2, p3, shells, vol, with_cx};

/// `a op b`, or the refusal in words.
fn combined(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| boolean(a, b, op, cx))
        .map(|m| m.body)
        .map_err(|e| format!("refused: {e:?}"))
}

/// What is wrong with `got`, if anything: a refusal, a volume further than `tol` from `want`,
/// a finding of the full check, or a body that is not a solid. What the check leaves undecided
/// (faces that meet all but tangent along a flush side) is no fault here.
fn fault(what: &str, got: Result<Brep, String>, want: f64, tol: f64) -> Option<String> {
    let body = match got {
        Ok(body) => body,
        Err(why) => return Some(format!("{what}: {why}")),
    };
    let v = vol(&body);
    if (v - want).abs() > tol {
        return Some(format!("{what}: volume {v} against {want}"));
    }
    let found = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
    (!found.list.is_empty() || found.class != Class::Solid).then(|| format!("{what}: {found:?}"))
}

/// Fails with every fault at once.
fn none_of(faults: Vec<Option<String>>) {
    let faults: Vec<String> = faults.into_iter().flatten().collect();
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// The area under a circle of radius `r` about the origin from its height at 0 to `y`, on one
/// side.
fn half_disc(y: f64, r: f64) -> f64 {
    let u = (y / r).clamp(-1.0, 1.0);
    0.5 * (y * (r * r - y * y).max(0.0).sqrt() + r * r * fmath::asin(u))
}

/// The material of a tube (bore, height down from z = 0, both rims chamfered) in a box `width`
/// wide across the bore's axis, from `near` to `far` off it and from `z[0]` to `z[1]`: the box's
/// section less the bore's, by Gauss-Legendre's three points on 4000 slices of each span.
fn material(
    [bore, height, chamfer]: [f64; 3],
    width: f64,
    [near, far]: [f64; 2],
    z: [f64; 2],
) -> f64 {
    let section = |z: f64| {
        let depth = (-z).min(z + height);
        let r = bore + (chamfer - depth).max(0.0);
        width * (far - near) - 2.0 * (half_disc(far.min(r), r) - half_disc(near, r))
    };
    let (lo, hi) = (z[0].max(-height), z[1].min(0.0));
    let mut stops = vec![lo];
    stops.extend(
        [-height + chamfer, -chamfer]
            .into_iter()
            .filter(|s| *s > lo && *s < hi),
    );
    stops.push(hi);
    let mut sum = 0.0;
    for span in stops.windows(2) {
        let h = (span[1] - span[0]) / 4000.0;
        for k in 0..4000 {
            let mid = span[0] + (f64::from(k) + 0.5) * h;
            let off = h / 2.0 * 0.6_f64.sqrt();
            sum += h / 18.0
                * (5.0 * section(mid - off) + 8.0 * section(mid) + 5.0 * section(mid + off));
        }
    }
    sum
}

/// #37511: `[outside, bore, height, chamfer]`, the box's corner and size, the axis its side
/// faces along, whether it is cut away. What the box keeps lies on both sides of the bore.
#[test]
fn a_box_side_a_hair_inside_a_chamfered_bore_combines() {
    type Case = ([f64; 4], [f64; 3], [f64; 3], usize, bool);
    let cases: [Case; 7] = [
        (
            [14.597_706_276_681_706, 5.839_082_510_672_682, 40.0, 0.5],
            [2.110_913_406_307_023_6, -11.692_162_804_137_539, -39.8],
            [3.728_167_473_552_727_7, 23.989_660_284_890_384, 38.3],
            0,
            true,
        ),
        (
            [7.5, 3.0, 20.0, 0.6],
            [-6.452_014_344_875_027, 1.470_922_274_426_946_8, -21.2],
            [12.901_598_091_326_509, 1.529_073_699_076_997, 19.6],
            1,
            true,
        ),
        (
            [6.0, 3.0, 20.0, 0.6],
            [1.933_629_653_997_007, -4.638_628_738_913_502, -14.0],
            [1.066_368_759_221_047_1, 9.182_670_184_766_767, 15.5],
            0,
            true,
        ),
        (
            [5.1, 3.0, 20.0, 0.6],
            [-3.818_019_417_549_073, 1.866_113_208_746_016_8, -19.76],
            [7.636_038_835_098_146, 1.133_884_073_157_096_5, 21.26],
            1,
            true,
        ),
        (
            [15.0, 7.5, 40.0, 1.5],
            [-7.499_999_547_821_655_5, -12.083_162_698_234_007, -41.2],
            [3.373_215_104_322_971_7, 24.166_325_396_468_014, 38.7],
            0,
            false,
        ),
        (
            [12.75, 7.5, 27.5, 0.5],
            [3.682_168_377_252_433, -9.599_200_888_631_925, -28.7],
            [3.817_825_618_607_19, 19.198_401_777_263_85, 28.45],
            0,
            false,
        ),
        (
            [12.75, 7.5, 27.5, 1.0],
            [-9.545_117_728_157_049, -7.499_996_938_653_323, -19.25],
            [19.090_235_456_314_097, 5.635_605_032_746_781, 20.75],
            1,
            false,
        ),
    ];
    let mut faults = Vec::new();
    for (n, ([outside, bore, height, size], corner, side, axis, away)) in
        cases.into_iter().enumerate()
    {
        let whole = cylinder([0.0, 0.0, -height], [0.0, 0.0, 1.0], outside, height);
        let hole = cylinder(
            [0.0, 0.0, -height - 5.0],
            [0.0, 0.0, 1.0],
            bore,
            height + 10.0,
        );
        let tube = combined(&whole, &hole, BooleanOp::Subtract).unwrap();
        let rims = [p3(-bore, 0.0, -height), p3(-bore, 0.0, 0.0)];
        let tube = chamfer(&tube, &rims, size).unwrap();
        let far = [
            corner[0] + side[0],
            corner[1] + side[1],
            corner[2] + side[2],
        ];
        let tool = block(corner, far);

        let (a, b) = (corner[axis].abs(), far[axis].abs());
        let inside = material(
            [bore, height, size],
            side[1 - axis],
            [a.min(b), a.max(b)],
            [corner[2], far[2]],
        );
        // Each chamfered rim is a frustum: the bore's circle grown by the chamfer over it.
        let rim = PI * size * (bore * bore + bore * size + size * size / 3.0);
        let all =
            PI * outside * outside * height - PI * bore * bore * (height - 2.0 * size) - 2.0 * rim;
        let (op, want, pieces) = if away {
            (BooleanOp::Subtract, all - inside, 1)
        } else {
            (BooleanOp::Intersect, inside, 2)
        };
        let got = combined(&tube, &tool, op);
        if let Ok(body) = &got {
            let n_pieces = shells(body);
            faults.push(
                (n_pieces != pieces).then(|| format!("case {n}: {n_pieces} pieces, not {pieces}")),
            );
        }
        faults.push(fault(&format!("case {n}"), got, want, 1e-7 * want));
    }
    none_of(faults);
}

/// #34720: a block with a hole of radius r down z and one along y, their walls overlapping by
/// `overlap` where they cross. The holes open into each other through a lens far smaller than
/// the volume's tolerance here, so the volume is the block less the two holes. Eight faces.
#[test]
fn two_cross_holes_overlapping_by_twenty_nanometres_cut_at_every_scale() {
    let far = [100_000.0, -200_000.0, 50_000.0];
    let cases = [
        ("0.6 mm", 0.01, 2.0e-5, [0.0; 3]),
        ("60 mm", 1.0, 2.0e-5, [0.0; 3]),
        ("60 mm, 1.5e-5", 1.0, 1.5e-5, [0.0; 3]),
        ("60 m", 1000.0, 2.0e-5, [0.0; 3]),
        ("60 m, 1.5e-5", 1000.0, 1.5e-5, [0.0; 3]),
        ("60 m, 2.1e-5", 1000.0, 2.1e-5, [0.0; 3]),
        ("60 m, far", 1000.0, 2.0e-5, far),
    ];
    let mut faults = Vec::new();
    for (what, s, overlap, o) in cases {
        let (lx, ly, lz, r) = (60.0 * s, 40.0 * s, 25.0 * s, 5.0 * s);
        let base = block(o, [o[0] + lx, o[1] + ly, o[2] + lz]);
        let down = cylinder(
            [o[0] + 20.0 * s, o[1] + 20.0 * s, o[2]],
            [0.0, 0.0, 1.0],
            r,
            lz,
        );
        let along = cylinder(
            [o[0] + 20.0 * s + 2.0 * r - overlap, o[1], o[2] + 12.5 * s],
            [0.0, 1.0, 0.0],
            r,
            ly,
        );
        let got = combined(&base, &down, BooleanOp::Subtract)
            .and_then(|b| combined(&b, &along, BooleanOp::Subtract));
        if let Ok(body) = &got {
            let n = faces(body);
            faults.push((n != 8).then(|| format!("{what}: {n} faces, not 8")));
        }
        let want = lx * ly * lz - PI * r * r * (lz + ly);
        faults.push(fault(what, got, want, 1e-6 * want));
    }
    none_of(faults);
}

/// #34720's two turned cases: the 60 m block of the case above on a frame turned about all three axes, at the
/// origin and far from it.
#[test]
fn two_cross_holes_overlapping_by_twenty_nanometres_cut_turned() {
    // p' = p Rz(3,4,5) Rx(5,12,13) Ry(8,15,17), row vectors: the images of x and z.
    let (ca, sa, cb, sb, cc, sc) = (0.6, 0.8, 5.0 / 13.0, 12.0 / 13.0, 8.0 / 17.0, 15.0 / 17.0);
    let turn = |v: [f64; 3]| {
        let [x, y, z] = [v[0] * ca - v[1] * sa, v[0] * sa + v[1] * ca, v[2]];
        let [y, z] = [y * cb - z * sb, y * sb + z * cb];
        Vec3::new(x * cc + z * sc, y, z * cc - x * sc)
    };
    let (x, y, z) = (
        turn([1.0, 0.0, 0.0]),
        turn([0.0, 1.0, 0.0]),
        turn([0.0, 0.0, 1.0]),
    );
    let (lx, ly, lz, r) = (60_000.0, 40_000.0, 25_000.0, 5000.0);
    let mut faults = Vec::new();
    for (what, o) in [
        ("turned", p3(0.0, 0.0, 0.0)),
        ("turned, far", p3(100_000.0, -200_000.0, 50_000.0)),
    ] {
        let f = Frame::new(o, z, x).unwrap();
        let base = with_cx(|cx| scx_make::block(&f, [lx, ly, lz].map(mm), cx))
            .unwrap()
            .body;
        let rod = |at: Point3, axis: Vec3, h: f64| {
            let f = Frame::new(at, axis, x).unwrap();
            with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
                .unwrap()
                .body
        };
        let down = rod(o + x * 20_000.0 + y * 20_000.0, z, lz);
        let along = rod(o + x * (20_000.0 + 2.0 * r - 2.0e-5) + z * 12_500.0, y, ly);
        let got = combined(&base, &down, BooleanOp::Subtract)
            .and_then(|b| combined(&b, &along, BooleanOp::Subtract));
        if let Ok(body) = &got {
            let n = faces(body);
            faults.push((n != 8).then(|| format!("{what}: {n} faces, not 8")));
        }
        let want = lx * ly * lz - PI * r * r * (lz + ly);
        faults.push(fault(what, got, want, 1e-6 * want));
    }
    none_of(faults);
}

/// #34720: two rods of radius 5 m and 25 m long, one up z and one along y, overlapping by 2e-5 and 1.5e-5 where
/// they cross. Joined 6 faces, cut 4, and the lens they share 2. The lens is a paraboloid's cap over the ellipse
/// `x^2/2r + y^2/2r <= d`: `pi r d^2`, to a part in d/r.
#[test]
fn two_crossed_rods_overlapping_by_twenty_nanometres_combine() {
    let (r, h) = (5000.0, 25_000.0);
    let turned = |at: Point3, axis: Vec3, x: Vec3| {
        // the seam 0.6131 round from the place where they cross
        let y = axis.cross(x);
        let seam = x * fmath::cos(0.6131) + y * fmath::sin(0.6131);
        let f = Frame::new(at, axis, seam).unwrap();
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
            .unwrap()
            .body
    };
    let one = PI * r * r * h;
    let mut faults = Vec::new();
    for d in [2.0e-5, 1.5e-5] {
        let a = turned(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
        let b = turned(p3(2.0 * r - d, -0.5 * h, 0.5 * h), Vec3::Y, Vec3::X);
        let lens = PI * r * d * d;
        for (op, want, tol, count) in [
            (BooleanOp::Union, 2.0 * one - lens, 1e-9 * one, 6),
            (BooleanOp::Subtract, one - lens, 1e-9 * one, 4),
            (BooleanOp::Intersect, lens, 0.01 * lens, 2),
        ] {
            let what = format!("{op:?} at {d}");
            let got = combined(&a, &b, op);
            if let Ok(body) = &got {
                let n = faces(body);
                faults.push((n != count).then(|| format!("{what}: {n} faces, not {count}")));
            }
            faults.push(fault(&what, got, want, tol));
        }
    }
    none_of(faults);
}

/// A box from the origin with all its edges rounded by `r`.
fn rounded_box([x, y, z]: [f64; 3], r: f64) -> Brep {
    let (hx, hy, hz) = (x / 2.0, y / 2.0, z / 2.0);
    let mut picks = Vec::new();
    for (a, b) in [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)] {
        picks.push(p3(hx, a * y, b * z));
        picks.push(p3(a * x, hy, b * z));
        picks.push(p3(a * x, b * y, hz));
    }
    fillet(&block([0.0; 3], [x, y, z]), &picks, r).unwrap()
}

/// #38526: the box with the smaller radius holds the other, so their union is that box: the
/// inner box grown by r.
#[test]
fn large_boxes_of_one_size_rounded_by_two_radii_join() {
    let size = [202.352, 180.708, 200.696];
    let r = 36.5834;
    let [a, b, c] = size.map(|d| d - 2.0 * r);
    let want = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r;
    let got = combined(
        &rounded_box(size, 45.877_42),
        &rounded_box(size, r),
        BooleanOp::Union,
    );
    none_of(vec![fault("union", got, want, 1e-6 * want)]);
}

/// Knots of `degree` for `n` points: whole numbers, clamped.
fn simple_knots(n: usize, degree: usize) -> Vec<f64> {
    let last = n - degree;
    std::iter::repeat_n(0.0, degree)
        .chain((0..=last).map(|k| k as f64))
        .chain(std::iter::repeat_n(last as f64, degree))
        .collect()
}

/// A plate on `f` from its plane to `thick`: under it the spline of `points`, its other corners
/// at height `top` above the spline's ends' own x. The spline is one wall.
fn plate(f: &Frame, points: &[[f64; 2]], knots: Vec<f64>, top: f64, thick: f64) -> Brep {
    let degree = knots.len() - points.len() - 1;
    let c = NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points.to_vec(),
        None,
    )
    .unwrap();
    let (first, last) = (points[0], points[points.len() - 1]);
    let mut outer = nurbs_segments(&c).unwrap();
    let pieces = outer.len();
    let corners = [last, [last[0], top], [first[0], top], first];
    outer.extend(
        corners
            .windows(2)
            .map(|w| Segment::line(p2(w[0][0], w[0][1]), p2(w[1][0], w[1][1]))),
    );
    let joins: Vec<bool> = (0..outer.len()).map(|i| i > 0 && i < pieces).collect();
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    extrude_joined(
        &region,
        &[joins],
        f,
        Span::new(mm(0.0), mm(thick)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The box under y = 0 that the plates' sides run along: x from -1 to `x`, z from -1 to `z`.
fn under(x: f64, z: f64) -> Brep {
    block([-1.0, -5.0, -1.0], [x, 0.0, z])
}

/// The pin's test takes a refusal here too: the right volume, or none.
fn right_or_refused(what: &str, got: Result<Brep, String>, want: f64, tol: f64) -> Option<String> {
    got.is_ok().then(|| fault(what, got, want, tol)).flatten()
}

/// #37335 (#36862): a side within 6e-5 of the box's top from x = 1.354 on that starts 7.6e-6
/// below it. The plate has 27.288242 mm3; what hangs below the top is 0.00014 mm3, which may
/// stay.
#[test]
fn a_side_that_starts_a_hair_below_a_box_is_still_cut() {
    let points = [
        [0.0, -7.575_845_968_739_974e-6],
        [0.287_036_343_811_620_8, 0.002_113_802_345_040_238_3],
        [0.824_072_687_623_241_6, -0.000_278_011_635_715_695_1],
        [1.461_141_667_401_792_3, 0.0],
        [2.348_210_647_180_343, 0.0],
        [3.198_243_283_147_273, 0.0],
        [3.798_275_919_114_203, -0.000_120_276_984_042_381_65],
        [4.298_275_919_114_203, 0.0],
        [4.548_275_919_114_203, 0.0],
    ];
    let mut knots = vec![0.0; 5];
    knots.extend([
        1.148_145_375_246_483_2,
        2.148_145_375_246_483,
        2.548_275_919_114_203,
        3.548_275_919_114_203,
    ]);
    knots.extend([4.548_275_919_114_203; 5]);
    let p = plate(&Frame::WORLD, &points, knots, 3.0, 2.0);
    let got = combined(&p, &under(5.548_275_919_114_203, 3.0), BooleanOp::Subtract);
    none_of(vec![fault("cut", got, 27.288_101_308_324, 2e-4)]);
}

/// #37335 (#36862): a side that rises 1e-5 off the box's top and dips through it by 0.13. The
/// overlap is the dip's integral, 0.014910050 mm3, upright and in the tilted frame of the case.
#[test]
fn a_side_that_rises_a_hair_before_it_dips_still_meets_the_box() {
    let mut points: Vec<[f64; 2]> = (0..12).map(|i| [0.2 * f64::from(i), 0.0]).collect();
    points[3][1] = 0.007_432_072_195_712_461_5;
    points[4][1] = -0.261_707_758_106_173_86;
    let (x, y) = (
        Vec3::new(0.0, 0.885_555_617_277_934_9, 0.464_533_366_624_504_2),
        Vec3::new(
            -0.840_803_754_411_6,
            0.251_470_514_556_500_77,
            -0.479_386_719_544_927_06,
        ),
    );
    let tilted = Frame::new(
        Point3::new(
            -14.739_209_906_460_555,
            13.310_551_970_676_826,
            -16.787_552_928_783_71,
        ),
        x.cross(y),
        x,
    )
    .unwrap();
    let mut faults = Vec::new();
    for (what, f) in [("upright", Frame::WORLD), ("tilted", tilted)] {
        let p = plate(&f, &points, simple_knots(12, 5), 0.6, 0.4);
        // the box on the same frame, from 0.2 below the plate to 0.3 into it
        let doc = Document::default();
        let corners = [[-0.2, -0.6], [2.4, -0.6], [2.4, 0.0], [-0.2, 0.0]];
        let region = Region::new(
            crate::sc::b3::polygon(&corners),
            Vec::new(),
            doc.resolution(),
        );
        let tool = scx_make::extrude(
            &region.unwrap(),
            &f,
            Span::new(mm(-0.2), mm(0.3)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let got = combined(&p, &tool, BooleanOp::Intersect);
        faults.push(fault(what, got, 0.014_910_050, 1e-6));
    }
    none_of(faults);
}

/// #37335 (#36862): a side 0.13 below the box's top that touches it at x = 13.514, dips 5e-5
/// under it again and comes through it at x = 15.511. The overlap is whole or refused; the cut
/// is made.
#[test]
fn an_overlap_beside_a_touch_and_a_shallow_crossing_is_whole_or_refused() {
    let points = [
        [0.0, -0.128_378_354_078_383_16],
        [5.330_346_264_904_229, 0.016_994_856_542_032_66],
        [10.660_692_529_808_458, -0.001_919_454_833_504_967_2],
        [15.991_038_794_712_686, 0.000_133_123_299_399_201_03],
    ];
    let end = points[3][0];
    let knots = [[0.0; 4], [end; 4]].concat();
    let p = plate(&Frame::WORLD, &points, knots, 3.0, 0.5);
    let tool = under(end + 1.0, 1.5);
    none_of(vec![
        right_or_refused(
            "overlap",
            combined(&p, &tool, BooleanOp::Intersect),
            0.226_227,
            1e-4,
        ),
        fault(
            "cut",
            combined(&p, &tool, BooleanOp::Subtract),
            23.986_544,
            1e-4,
        ),
    ]);
}

/// #37335 (#36862): a side that starts below the box's top, runs flush with it, rises above it
/// by 0.0003 or 0.0033 and dips again. The first overlap is built, the second right or refused.
#[test]
fn an_overlap_beside_a_low_rise_is_the_dips_integral() {
    let overlap = |low: f64, rise: f64, degree: usize| {
        let mut points: Vec<[f64; 2]> = (0..14).map(|x| [f64::from(x), 0.0]).collect();
        points[0][1] = low;
        points[1][1] = low;
        points[9][1] = rise;
        points[10][1] = -0.3;
        let p = plate(&Frame::WORLD, &points, simple_knots(14, degree), 3.0, 0.5);
        combined(&p, &under(14.0, 1.5), BooleanOp::Intersect)
    };
    none_of(vec![
        fault(
            "rise 0.0003",
            overlap(-0.035_721_324_735_526_33, 0.006_879_887_058_081_202_5, 5),
            0.168_395,
            2e-4,
        ),
        right_or_refused("rise 0.0033", overlap(-0.01, 0.02, 4), 0.143_195, 1e-4),
    ]);
}

/// #37335 (#36862): a side that starts 0.006 below the box's top, rises 0.0002 above it, dips
/// 0.044 through it and then runs flush. The dip is never lost.
#[test]
fn a_second_dip_before_a_flush_run_is_not_lost() {
    let mut points: Vec<[f64; 2]> = (0..16).map(|x| [f64::from(x), 0.0]).collect();
    points[0][1] = -0.006_041_811_619_078_899;
    points[1][1] = -0.006_041_811_619_078_899;
    points[5][1] = 0.002_859_669_353_450_010_6;
    points[6][1] = -0.081_390_317_665_073_35;
    let p = plate(&Frame::WORLD, &points, simple_knots(16, 5), 3.0, 8.0);
    let tool = under(16.0, 9.0);
    none_of(vec![
        right_or_refused(
            "overlap",
            combined(&p, &tool, BooleanOp::Intersect),
            0.706_145,
            2e-4,
        ),
        right_or_refused(
            "cut",
            combined(&p, &tool, BooleanOp::Subtract),
            359.999_072,
            2e-4,
        ),
    ]);
}

/// #37335 (#36862): a side that starts flush, rises off the plane, dips through it by 0.23 and
/// runs flush again. The two sides of the plane add up to the plate, 84.785045 mm3.
#[test]
fn the_two_sides_of_a_flush_side_that_dips_add_up() {
    let mut points: Vec<[f64; 2]> = (0..15).map(|x| [f64::from(x), 0.0]).collect();
    points[3][1] = 0.1;
    points[4][1] = -0.5;
    let p = plate(&Frame::WORLD, &points, simple_knots(15, 5), 3.0, 2.0);
    let tool = under(15.0, 3.0);
    none_of(vec![
        fault(
            "below",
            combined(&p, &tool, BooleanOp::Intersect),
            0.798_992,
            1e-4,
        ),
        fault(
            "above",
            combined(&p, &tool, BooleanOp::Subtract),
            84.785_045 - 0.798_992,
            1e-4,
        ),
    ]);
}

/// #37335, the plate SolidCraft 0.69.0 left whole (`flush_side_that_dips_saved.rs`): a side flush with a box's
/// top, 0.05 up at one control point and 1 down at the next. The cut plate has its two flat ends, three straight
/// sides, the spline side up to where it dips through, the box's top from there to where the side comes back flush, and
/// the flush run, which stays the side's own: 8 faces. Solidcore takes the box's top along the flush run too, and has 7.
#[test]
fn a_side_that_dips_through_a_box_is_cut_level_with_its_top() {
    let mut points: Vec<[f64; 2]> = (0..16).map(|x| [f64::from(x), 0.0]).collect();
    points[3][1] = 0.05;
    points[4][1] = -1.0;
    let p = plate(&Frame::WORLD, &points, simple_knots(16, 5), 3.0, 2.0);
    let got = combined(&p, &under(16.0, 3.0), BooleanOp::Subtract);
    let n = got.as_ref().map(faces).ok();
    none_of(vec![
        fault("cut", got, 89.999_717_181_382, 1e-6),
        (n != Some(8)).then(|| format!("{n:?} faces, not 8")),
    ]);
}

/// #37335 (`a_box_cut_by_a_side_that_changes_sides_along_its_top_is_right_or_refused`, from plain values in place of
/// its 160 points): a side that twice goes from under the box's top to above it along a stretch that lies on it,
/// and once clean through it between the two. What hangs below the top is the integral of the side, 0.933935 mm2.
#[test]
fn a_side_that_changes_sides_along_a_box_s_top_is_cut_whole() {
    let mut points: Vec<[f64; 2]> = (0..24).map(|x| [f64::from(x), 0.0]).collect();
    for (at, y) in [(0, -0.2), (10, 0.3), (12, -0.4), (22, 0.2)] {
        points[at][1] = y;
        points[at + 1][1] = y;
    }
    let p = plate(&Frame::WORLD, &points, simple_knots(24, 5), 3.0, 2.0);
    let tool = under(24.0, 3.0);
    let hangs = 2.0 * 0.933_935_467_134;
    // the plate is 23 by 3 by 2 less the side's own integral, -0.2
    let all = 2.0 * (69.0 + 0.2);
    none_of(vec![
        fault(
            "overlap",
            combined(&p, &tool, BooleanOp::Intersect),
            hangs,
            1e-4,
        ),
        fault(
            "plate cut",
            combined(&p, &tool, BooleanOp::Subtract),
            all - hangs,
            1e-4,
        ),
        fault(
            "box cut",
            combined(&tool, &p, BooleanOp::Subtract),
            25.0 * 5.0 * 4.0 - hangs,
            1e-4,
        ),
    ]);
}
