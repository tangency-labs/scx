// Written for solidcorex. Apache-2.0.
//! Cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united with cylinder
//! `b` (radius `rb`) that starts on `a`'s axis at the origin and leans 30 degrees from `x`
//! towards `z` (the case lab's `two_cylinders` at lean 30, row `PF5738`). `b`'s low side leaves
//! `a` through `a`'s end disc at `x = 3`, so the joint (the edges between `a`'s faces and
//! `b`'s wall) runs over `a`'s wall and its end disc and meets `a`'s rim at two corners. At
//! each the two rounds share `b`'s wall, a cylinder, and their side rails (one on `a`'s wall,
//! one on its disc) reach the rim apart: the corner of `b`'s wall there is concave, so the pin
//! cuts the deeper round by the disc's plane and fills the gap past the rim on the disc's
//! plane grown (its `adjust_topology_nx2` concave corner, the fork's WR-644), as on a plane
//! shared support (row `PF4342`).
//!
//! No closed form is known for these rounds; the volumes and areas are the pin's (bbb1e5b47b,
//! `blend_ordered`, `Corners::Filled`, every upstream fix on, `Body::check(All)` 0 failures),
//! held within the bound the rounds' approximation gives: the resolution's approximation
//! tolerance (5e-6 mm) times the rounds' area, under 1 mm^2 (a joint under 8 mm long, each
//! round's section under 0.16 mm across), so 5e-6 mm^3 and 5e-6 mm^2. The chamfers at `rb` 1
//! meet along the walls' rulings (rows `PF7293`, `PF8082`) and are held to an integral of their own.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const RA: f64 = 1.0;
const LA: f64 = 6.0;
const LEAN: f64 = 30.0;

/// The rounds' approximation bound on volume (mm^3) and area (mm^2): module docs.
const BOUND: f64 = 5e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn measures(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = volume(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    (v, a)
}

/// `b`'s axis direction.
fn dir() -> Vec3 {
    let t = LEAN.to_radians();
    Vec3::new(fmath::cos(t), 0.0, fmath::sin(t))
}

/// The union of `a` and `b`, their frames' x directions as the case lab gives them.
fn joined(rb: f64) -> Brep {
    joined_with(rb, Vec3::new(1.0, 0.0, 0.0))
}

/// The union with `b`'s frame x direction from `hint`, which places `b`'s seam.
fn joined_with(rb: f64, hint: Vec3) -> Brep {
    let doc = Document::default();
    let fa = Frame::new(
        Point3::new(-LA / 2.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let a = made::cylinder(&fa, mm(RA), mm(LA), &doc).unwrap().body;
    let fb = Frame::new(Point3::new(0.0, 0.0, 0.0), dir(), hint).unwrap();
    let lb = RA / fmath::sin(LEAN.to_radians()) + 2.0;
    let b = made::cylinder(&fb, mm(rb), mm(lb), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// Whether `q` lies on `a`'s boundary (its wall or end discs).
fn on_a(q: Point3) -> bool {
    let r = fmath::hypot(q.y, q.z);
    ((r - RA).abs() <= 1e-7 && q.x.abs() <= LA / 2.0 + 1e-7)
        || ((q.x.abs() - LA / 2.0).abs() <= 1e-7 && r <= RA + 1e-7)
}

/// Whether `q` lies on `b`'s wall.
fn on_b(q: Point3, rb: f64) -> bool {
    let v = Vec3::new(q.x, q.y, q.z);
    let off = v - dir() * v.dot(dir());
    (off.length() - rb).abs() <= 1e-7
}

/// The joint: the edges whose middle lies on `a` and on `b`'s wall.
fn joint(body: &Brep, rb: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                on_a(q) && on_b(q, rb)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The union's joint rounded `r`, Full checked.
fn rounded(rb: f64, r: f64, proofs: Proofs) -> Result<Brep, String> {
    built(
        &joined(rb),
        rb,
        Size::Radius(mm(r)),
        Section::Circle,
        proofs,
    )
}

/// Union `b`'s joint blended at `size` and `section`, Full checked.
fn built(b: &Brep, rb: f64, size: Size, section: Section, proofs: Proofs) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: joint(b, rb),
        size,
        section,
    };
    let got = within(proofs, |cx| blend(b, &[ask], cx))
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let class = within(proofs, |cx| {
        scx_check::check(&got, cx, Scope::Full).unwrap().class
    });
    if class != Class::Solid {
        return Err(format!("{class:?}"));
    }
    Ok(got)
}

/// The unions themselves are the pin's to 1e-12: the joint the rounds take is the same.
#[test]
fn the_lean_unions_are_the_pins() {
    for (rb, pin, joints) in [(0.75, 22.659_334_278_006, 3), (1.0, 26.183_745_714_900, 5)] {
        let b = joined(rb);
        let (v, _) = measures(&b);
        assert!((v - pin).abs() <= 1e-9, "rb {rb}: {v} vs the pin's {pin}");
        assert_eq!(joint(&b, rb).len(), joints, "rb {rb}");
    }
}

/// Row `PF5738`: the joint rounded 0.05 and 0.1 builds at both rim corners, in Prove and
/// Sample alike, with the pin's volume and area.
#[test]
fn a_leaning_joint_rounded_past_the_end_disc_s_rim_is_the_pins() {
    let mut failed = Vec::new();
    for (rb, r, pin_v, pin_a) in [
        (0.75, 0.05, 22.661_240_342_444, 52.911_950_024_935),
        (0.75, 0.1, 22.665_902_096_314, 52.855_956_798_515),
        (1.0, 0.05, 26.184_869_726_535, 57.200_269_680_549),
        (1.0, 0.1, 26.187_880_619_610, 57.163_656_335_031),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match rounded(rb, r, proofs) {
                Ok(got) => {
                    let (v, a) = measures(&got);
                    if !((v - pin_v).abs() <= BOUND && (a - pin_a).abs() <= BOUND) {
                        failed.push(format!(
                            "rb {rb} r {r} {proofs:?}: v {v} a {a} vs the pin's {pin_v} {pin_a}"
                        ));
                    }
                }
                Err(e) => failed.push(format!("rb {rb} r {r} {proofs:?}: {e}")),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF7293`: at `rb` 1 the walls touch at `(0, +-1, 0)`, where the joint's two equal chamfers
/// run into each other along the walls' rulings and meet in an edge, wherever `b`'s seam lies.
/// Truth: the held distance's sections integrated along the joint, the wall run ended at the end
/// disc's plane and the disc run on it, 26.191306 and 26.213040 (to 2e-6; each rim corner's part,
/// which rests on how the corner is closed, is 0.000047 and 0.00038). Row `PF5738` held them to the
/// pin's bodies, 26.194349677 and 26.219907078: the pin adds 0.0030 of 0.0076 and 0.0069 of 0.0293
/// too much.
#[test]
fn a_leaning_joint_is_chamfered_round_its_tangent_points() {
    let mut failed = Vec::new();
    for (d, want) in [(0.05, 26.191_306), (0.1, 26.213_040)] {
        for hint in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                match built(&joined_with(1.0, hint), 1.0, size, Section::Chord, proofs) {
                    Ok(b) if (measures(&b).0 - want).abs() <= BOUND => {}
                    got => failed.push(format!(
                        "d {d} seam {hint:?} {proofs:?}: {:?}, not {want}",
                        got.map(|b| measures(&b))
                    )),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF5800`: under `Proofs::Sample` the joint at `rb` 1 is traced as the pin's sampled
/// trace on every link, the link between the two points where `a`'s and `b`'s walls touch
/// too (its round vanishes at both ends): its trace starts at its end's tangent point and
/// closes on its start's, as the pin's does (`c3_trace_start`), where scx marched it
/// certified (the round 0.05's op 13.6G instructions, the pin's 2.2G; 1.6G sampled). The
/// edges and vertices the trace makes carry `Owed::SampledTrace`, and the bodies are the
/// pin's within the bound (above).
#[test]
fn a_leaning_joint_s_link_between_its_tangent_points_is_traced_sampled() {
    let mut failed = Vec::new();
    for (r, size, section, pin_v) in [
        (
            0.05,
            Size::Radius(mm(0.05)),
            Section::Circle,
            26.184_869_726_535,
        ),
        (
            0.1,
            Size::Radius(mm(0.1)),
            Section::Circle,
            26.187_880_619_610,
        ),
    ] {
        let b = joined(1.0);
        match built(&b, 1.0, size, section, Proofs::Sample) {
            Ok(got) => {
                let (v, _) = measures(&got);
                let traced = scx_brep::op::decided(&got)
                    .iter()
                    .filter(|(_, o)| *o == Owed::SampledTrace)
                    .count();
                // ten entities marked, eight while the link between the tangent points was
                // marched certified
                if !((v - pin_v).abs() <= BOUND && traced == 10) {
                    failed.push(format!(
                        "{section:?} {r}: v {v} vs {pin_v}, {traced} traced"
                    ));
                }
            }
            Err(e) => failed.push(format!("{section:?} {r}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Adaptive Gauss-Kronrod (7, 15) quadrature of `f` over `[a, b]` to `tol`.
fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    const XK: [f64; 7] = [
        0.991_455_371_120_812_6,
        0.949_107_912_342_758_5,
        0.864_864_423_359_769_1,
        0.741_531_185_599_394_4,
        0.586_087_235_467_691_1,
        0.405_845_151_377_397_2,
        0.207_784_955_007_898_5,
    ];
    const WK: [f64; 8] = [
        0.022_935_322_010_529_225,
        0.063_092_092_629_978_55,
        0.104_790_010_322_250_18,
        0.140_653_259_715_525_92,
        0.169_004_726_639_267_9,
        0.190_350_578_064_785_4,
        0.204_432_940_075_298_9,
        0.209_482_141_084_727_83,
    ];
    const WG: [f64; 4] = [
        0.129_484_966_168_869_7,
        0.279_705_391_489_276_7,
        0.381_830_050_505_118_9,
        0.417_959_183_673_469_4,
    ];
    let (c, h) = ((a + b) / 2.0, (b - a) / 2.0);
    let fc = f(c);
    let (mut k, mut g) = (WK[7] * fc, WG[3] * fc);
    for (j, x) in XK.iter().enumerate() {
        let v = f(c - h * x) + f(c + h * x);
        k += WK[j] * v;
        if j % 2 == 1 {
            g += WG[j / 2] * v;
        }
    }
    if ((k - g) * h).abs() <= tol || h < 1e-12 {
        return k * h;
    }
    integral(f, a, c, tol / 2.0) + integral(f, c, b, tol / 2.0)
}

/// The volume of `a` and `b` united at `rb` = `RA` = 1: `a`'s and `b`'s volumes less their
/// common part, taken along `b`'s rulings. A point of `b` is `t b + s n + w y` (`n` square to
/// `b`'s axis in the plane y = 0, towards +z; `s^2 + w^2 <= 1`); on each ruling the part in
/// `a` is an interval of `t`, as `a` is convex: `t` in `[0, lb]` (`b`'s ends), `z = t/2 +
/// s sqrt(3)/2` within `+-sqrt(1 - w^2)` (`a`'s wall) and `x = t sqrt(3)/2 - s/2` within
/// `+-3` (its end discs). The interval's length is piecewise linear in `s`, so it is
/// integrated exactly between its kinks, then over `w`.
fn lean_union_truth() -> f64 {
    let lb = RA / fmath::sin(LEAN.to_radians()) + 2.0;
    let s3 = 3.0_f64.sqrt();
    let half = LA / 2.0;
    let length = |s: f64, w: f64| {
        let q = (1.0 - w * w).max(0.0).sqrt();
        let hi = lb.min(2.0 * q - s3 * s).min((s / 2.0 + half) * 2.0 / s3);
        let lo = 0.0_f64
            .max(-2.0 * q - s3 * s)
            .max((s / 2.0 - half) * 2.0 / s3);
        (hi - lo).max(0.0)
    };
    let across = |w: f64| {
        let q = (1.0 - w * w).max(0.0).sqrt();
        // each bound `m s + c`; the kinks are where two of them cross
        let bounds = [
            (0.0, lb),
            (-s3, 2.0 * q),
            (1.0 / s3, 2.0 * half / s3),
            (0.0, 0.0),
            (-s3, -2.0 * q),
            (1.0 / s3, -2.0 * half / s3),
        ];
        let mut cuts = vec![-q, q];
        for (i, (m0, c0)) in bounds.iter().enumerate() {
            for (m1, c1) in bounds.iter().skip(i + 1) {
                if m0 != m1 {
                    let s = (c1 - c0) / (m0 - m1);
                    if s > -q && s < q {
                        cuts.push(s);
                    }
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.windows(2)
            .map(|c| integral(&|s| length(s, w), c[0], c[1], 1e-14))
            .sum::<f64>()
    };
    // w = sin(p), for the square root's end at |w| = 1
    let common = 2.0
        * integral(
            &|p| across(fmath::sin(p)) * fmath::cos(p),
            0.0,
            PI / 2.0,
            1e-13,
        );
    PI * RA * RA * LA + PI * RA * RA * lb - common
}

/// Row `PF5740` (a): at `rb` 1 the union keeps `a`'s wall one face. `b`'s footprint on it
/// (between the two half ellipses its wall meets `a`'s in, cut off by the end disc's rim)
/// has a corner at (0, 1, 0) on `a`'s seam, and the wall on both sides of the seam beyond it
/// is one piece of one cylinder: 5 faces (each cylinder's wall, `a`'s end discs, `b`'s end
/// disc), 10 edges and 7 vertices. Its volume is the closed form. The pin splits `a`'s wall
/// in two along its seam from that corner to the end disc (6/12/8, the same volume): docs/12
/// `union-splits-wall-on-seam-past-footprint-corner`.
#[test]
fn the_lean_union_at_equal_radii_keeps_a_s_wall_one_face() {
    let b = joined(1.0);
    let counts = [b.faces().len(), b.edges().len(), b.vertices().len()];
    assert_eq!(counts, [5, 10, 7]);
    let walls = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .count();
    assert_eq!(walls, 2);
    let (v, _) = measures(&b);
    let truth = lean_union_truth();
    assert!((v - truth).abs() <= 1e-9, "{v} vs {truth}");
}

/// Rows `PF5799` and `PF1992`: at `rb` 0.75 the joint chamfered 0.05 and 0.1 builds at both rim
/// corners, in Prove and Sample, and is the same solid wherever `b`'s seam lies. Each run's
/// feet stand `d` along both faces at every station (rulings D59, D70 = B), so the corners are
/// solved from the plain cylinders alone, each foot walked `d` of arc over its cylinder in the
/// plane square to the edge: `x`, where the disc chamfer's rail on the disc's plane meets `a`'s
/// rim, and `c`, where the two runs' rails on `b`'s wall cross past the corner. On the disc's
/// plane the disc rail passes the wall chamfer inside `a`'s rim, so the wall chamfer's side does
/// not meet it. The fixed offsets it had before (row `BL54a`), read at each run's middle, stood
/// 0.19 further out, where the wedge at the corner is far from the middle's; the pin builds
/// those and its volume moves with `b`'s seam (docs/12 `chamfer-wedge-at-link-middle`).
#[test]
fn a_leaning_joint_chamfered_into_the_end_disc_s_rim_corner_holds_its_distances() {
    let mut failed = Vec::new();
    for (d, x, c) in [
        (
            0.05,
            [3.0, 0.379_154_84, 0.925_333_24],
            [3.044_774_96, 0.336_070_80, 0.983_686_84],
        ),
        (
            0.1,
            [3.0, 0.433_740_98, 0.901_037_60],
            [3.089_942_83, 0.352_238_10, 1.019_406_83],
        ),
    ] {
        let mut first: Option<(f64, f64)> = None;
        for hint in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                let got = match built(&joined_with(0.75, hint), 0.75, size, Section::Chord, proofs)
                {
                    Ok(got) => got,
                    Err(e) => {
                        failed.push(format!("d {d} seam {hint:?} {proofs:?}: {e}"));
                        continue;
                    }
                };
                let (v, a) = measures(&got);
                let (v0, a0) = *first.get_or_insert((v, a));
                if !((v - v0).abs() <= BOUND && (a - a0).abs() <= BOUND) {
                    failed.push(format!(
                        "d {d} seam {hint:?} {proofs:?}: v {v} a {a} vs the first {v0} {a0}"
                    ));
                }
                // both rim corners, mirrored in `y = 0`
                for side in [1.0, -1.0] {
                    for (name, q) in [("x", x), ("c", c)] {
                        let q = Point3::new(q[0], side * q[1], q[2]);
                        let near = got
                            .vertices()
                            .map(|w| (w.point() - q).length())
                            .fold(f64::INFINITY, f64::min);
                        // Sample's corners within its own tolerance
                        let tol = if proofs == Proofs::Prove { 1e-6 } else { 1e-5 };
                        if near.is_nan() || near > tol {
                            failed.push(format!(
                                "d {d} seam {hint:?} {proofs:?}: no vertex at {name} {q:?} ({near})"
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF1992` (t2 1245E): between two walls that bend away from each other a held chamfer's system
/// has a second root behind both faces, its chord clear of them, told apart only by the way each
/// section leaves the edge, which no record holds. The joint's chamfers, saved and opened again,
/// have the feet they were built with: every station of a blend read back starts at its stored
/// rails ([`feet_hold_reopened`]). The control that the other root is found from a start beside
/// it is `scx_surface`'s `a_held_chamfer_s_mirror_root_behind_both_faces_is_refused`.
#[test]
fn a_leaning_joint_s_chamfers_keep_their_feet_when_reopened() {
    use crate::toilet_rim_chamfer::{feet_hold_reopened, held_nets};
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let size = Size::Chamfer(Chamfer::Equal(mm(0.05)));
        let out = built(&joined(0.75), 0.75, size, Section::Chord, proofs).unwrap();
        let bytes = scx_record::encode(&out).unwrap();
        let limits = scx_record::Limits::default();
        let back = scx_record::decode(&bytes, &Document::default(), limits).unwrap();
        let (nets, read) = (held_nets(&out), held_nets(&back));
        assert!(!nets.is_empty() && nets.len() == read.len(), "{proofs:?}");
        for (net, read) in nets.iter().zip(&read) {
            assert!(feet_hold_reopened(net, read, &format!("{proofs:?}")) > 0);
        }
    }
}

/// Row `PF5799`: the joint at `rb` 0.75 with its disc run chamfered 0.05 and its wall run
/// chamfered 0.02, 0.05 or 0.1, asked as two asks in either order and, independently, with
/// the asks' edges in either order (so the chains' links, and their fin orders against each
/// other, are read the other way round): each builds Full-clean in Prove and Sample at seams by `x` and
/// by `y`, and is the same solid whatever the order. The search past each rim corner reads
/// the other chain's own offsets: the wall at 0.02 crosses within WR-609's reach (estimate
/// 0.1417 against 0.1866), 0.05 and 0.1 past it (0.3879, 0.7982), so both sides of the
/// search's step are built. At 0.05 both asks are the equal chamfer's, the solid
/// [`a_leaning_joint_chamfered_into_the_end_disc_s_rim_corner_holds_its_distances`]
/// builds.
#[test]
fn a_leaning_joint_chamfered_unequally_into_the_rim_corner_is_one_solid_in_any_order() {
    let mut failed = Vec::new();
    // both runs asked together, one equal chamfer
    let size = Size::Chamfer(Chamfer::Equal(mm(0.05)));
    let hint = Vec3::new(1.0, 0.0, 0.0);
    let one = built(
        &joined_with(0.75, hint),
        0.75,
        size,
        Section::Chord,
        Proofs::Prove,
    )
    .unwrap();
    let (equal, _) = measures(&one);
    for wall in [0.02, 0.05, 0.1] {
        for hint in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)] {
            let b = joined_with(0.75, hint);
            let edges = joint(&b, 0.75);
            let on_disc = |e: &EdgeId| match b.edge(*e).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { curve, interval }) => {
                    (curve.point(interval.mid()).x - LA / 2.0).abs() <= 1e-7
                }
                _ => false,
            };
            let disc: Vec<EdgeId> = edges.iter().copied().filter(on_disc).collect();
            let rest: Vec<EdgeId> = edges.iter().copied().filter(|e| !on_disc(e)).collect();
            let ask = |edges: &[EdgeId], d: f64| BlendAsk {
                edges: edges.to_vec(),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let rev = |v: &[EdgeId]| -> Vec<EdgeId> { v.iter().rev().copied().collect() };
            // the asks' order and the edges' order, each either way, independently
            let mut orders = Vec::new();
            for (d, r) in [(disc.clone(), rest.clone()), (rev(&disc), rev(&rest))] {
                orders.push(vec![ask(&d, 0.05), ask(&r, wall)]);
                orders.push(vec![ask(&r, wall), ask(&d, 0.05)]);
            }
            let mut first: Option<(f64, f64)> = None;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (k, asks) in orders.iter().enumerate() {
                    let got = match within(proofs, |cx| blend(&b, asks, cx)) {
                        Ok(got) => got.done.body,
                        Err(e) => {
                            failed.push(format!(
                                "wall {wall} seam {hint:?} {proofs:?} order {k}: {e:?}"
                            ));
                            continue;
                        }
                    };
                    let report = within(proofs, |cx| {
                        scx_check::check(&got, cx, Scope::Full).unwrap()
                    });
                    if report.class != Class::Solid || !report.is_clean() {
                        failed.push(format!(
                            "wall {wall} seam {hint:?} {proofs:?} order {k}: {report:?}"
                        ));
                        continue;
                    }
                    let (v, a) = measures(&got);
                    let (v0, a0) = *first.get_or_insert((v, a));
                    if !((v - v0).abs() <= BOUND && (a - a0).abs() <= BOUND) {
                        failed.push(format!(
                            "wall {wall} seam {hint:?} {proofs:?} order {k}: v {v} a {a} vs {v0} {a0}"
                        ));
                    }
                    if wall == 0.05 && ((v - equal).abs() > BOUND || v.is_nan()) {
                        failed.push(format!(
                            "wall 0.05 seam {hint:?} {proofs:?} order {k}: v {v} vs {equal}"
                        ));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
