// Written for solidcorex. Apache-2.0.
//! A turn of two rounds of unequal radii across a sharp edge is mitred, as the pin mitres it
//! (row `PF933`): the pin sets back only a corner whose every edge is blended
//! (`classify_setback`), so a turn, whose third edge stays sharp, is its two rounds meeting
//! in their surfaces' intersection (`calc_nx2_vert_fillet_x_fillet`). The deeper round runs
//! on to the shallower one's side face and is cut by it.
//!
//! **The closed form.** The rounded solid is the body less what each round takes off its
//! edge, the region between the edge's square corner and the round's quarter circle,
//! `r² (1 − π/4)` across. Square to the sharp edge at a depth `s` from the shared face, a
//! round of radius `r` takes a strip `L_r(s) = r − √(2 r s − s²)` wide off the side face, for
//! `s < r`. Where the two strips cross, the two regions overlap in `I = ∫ L_a L_b ds` over
//! `[0, min(a, b)]`:
//!
//! - the block `[0, 10]³`, rounds along x and y at `(10, 10, 10)`, the z edge sharp: each
//!   round runs the whole 10 and the regions overlap, `V = 1000 − 10 (a² + b²)(1 − π/4) + I`;
//! - the step (`mixed_setback.rs`), rounds `a` on its 15 long convex edge along x and `b` on
//!   its 10 long upright one, the concave edge sharp: each runs only its own edge, and the
//!   corner's reflex quadrant loses the overlap too, `V = 9000 − (15 a² + 10 b²)(1 − π/4) − I`.
//!
//! `I` is taken by Gauss' rule after `s = t²`, which leaves a smooth integrand. The pin's
//! volumes are on these to 1e-12 relative: block (1, 2) 989.523406342, (2, 0.5)
//! 990.955006944; step (2, 1) 8984.724373265, (1, 2) 8987.943400814.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const CUT: f64 = 1.0 - FRAC_PI_4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`, `n` of them, by Newton's method on the
/// Legendre polynomial.
fn legendre(n: u32) -> Vec<[f64; 2]> {
    (1..=n)
        .map(|i| {
            let nf = f64::from(n);
            let mut z = fmath::cos(PI * (f64::from(i) - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, z);
                for k in 2..=n {
                    let kf = f64::from(k);
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * z * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (z * p1 - p0) / (z * z - 1.0);
                z -= p1 / dp;
            }
            [z, 2.0 / ((1.0 - z * z) * dp * dp)]
        })
        .collect()
}

/// `I = ∫ L_a L_b ds` over `[0, min(a, b)]` (module docs), with `s = t²`.
fn overlap(a: f64, b: f64) -> f64 {
    let top = a.min(b).sqrt();
    let strip = |r: f64, t: f64| r - t * (2.0 * r - t * t).sqrt();
    legendre(40)
        .into_iter()
        .map(|[x, w]| {
            let t = 0.5 * (x + 1.0) * top;
            0.5 * top * w * 2.0 * t * strip(a, t) * strip(b, t)
        })
        .sum()
}

fn block_truth([a, b]: [f64; 2]) -> f64 {
    1000.0 - 10.0 * (a * a + b * b) * CUT + overlap(a, b)
}

fn step_truth([a, b]: [f64; 2]) -> f64 {
    9000.0 - (15.0 * a * a + 10.0 * b * b) * CUT - overlap(a, b)
}

#[test]
fn the_closed_form_is_the_pins() {
    let near = |x: f64, y: f64| (x - y).abs() < 5e-9;
    assert!(near(block_truth([1.0, 2.0]), 989.523_406_342));
    assert!(near(block_truth([2.0, 0.5]), 990.955_006_944));
    assert!(near(block_truth([1.0, 1.0]), 995.803_833_608));
    assert!(near(step_truth([2.0, 1.0]), 8_984.724_373_265));
    assert!(near(step_truth([1.0, 2.0]), 8_987.943_400_814));
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edge: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, &BlendOptions::default(), &mut cx)
}

/// The body passes the check (`scope`) as a solid, and its contract.
fn sound(b: &Brep, scope: Scope) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, scope).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A placement of the block: a frame, the world point of a local one.
struct Placed(Frame);

impl Placed {
    fn at(&self, q: Point3) -> Point3 {
        let f = &self.0;
        f.origin() + f.x().as_vec() * q.x + f.y().as_vec() * q.y + f.z().as_vec() * q.z
    }
}

fn placements() -> Vec<Placed> {
    let frame = |o: Point3, z: Vec3, x: Vec3| Placed(Frame::new(o, z, x).unwrap());
    vec![
        frame(
            p(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ),
        // a quarter turn and a shift
        frame(
            p(-3.0, 7.0, 2.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        ),
        // upside down
        frame(
            p(5.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ),
        // turned off every axis
        frame(
            p(1.5, -2.0, 4.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(1.0, -1.0, 0.0),
        ),
    ]
}

/// A corner of the block, in its own coordinates: its point, the two rounded edges' middles
/// (the first round, then the second) and the sharp edge's middle. `(10, 10, 10)` and its
/// mirror image `(0, 10, 10)`.
const CORNERS: [[Point3; 3]; 2] = [
    [
        Point3::new(5.0, 10.0, 10.0),
        Point3::new(10.0, 5.0, 10.0),
        Point3::new(10.0, 10.0, 5.0),
    ],
    [
        Point3::new(5.0, 10.0, 10.0),
        Point3::new(0.0, 5.0, 10.0),
        Point3::new(0.0, 10.0, 5.0),
    ],
];

/// Rounds the block placed by `at` at corner `c` with radii `r` (asked in that order, or
/// the other), and checks the mitre: the block's six faces and the two rounds, no fill, the
/// closed form; twice, bit equal.
fn mitred(at: &Placed, c: usize, r: [f64; 2], swap: bool, tol: f64) -> Brep {
    let body = made::block(&at.0, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body;
    let [x, y, _] = CORNERS[c].map(|q| edge_at(&body, at.at(q)));
    let mut asks = vec![ask(x, r[0]), ask(y, r[1])];
    if swap {
        asks.reverse();
    }
    let got = run(&body, &asks).unwrap_or_else(|e| panic!("{c} {r:?} {swap}: {e:?}"));
    let out = got.done.body.clone();
    assert_eq!(
        (out.faces().len(), got.fills().len()),
        (8, 0),
        "{c} {r:?} {swap}"
    );
    let (v, want) = (vol(&out), block_truth(r));
    assert!(
        (v - want).abs() <= tol * want,
        "{c} {r:?} {swap}: {v} {want}"
    );
    let again = run(&body, &asks).unwrap();
    assert_eq!(
        scx_record::encode(&out).unwrap(),
        scx_record::encode(&again.done.body).unwrap()
    );
    out
}

#[test]
fn unequal_rounds_turning_at_a_sharp_edge_are_mitred() {
    let at = &placements()[0];
    for r in [[1.0, 2.0], [2.0, 0.5]] {
        let out = mitred(at, 0, r, false, 1e-11);
        sound(&out, Scope::Full);
    }
}

#[test]
fn the_mitre_is_the_same_asked_either_way_mirrored_and_placed_anyhow() {
    for (i, at) in placements().iter().enumerate() {
        for c in 0..2 {
            for r in [[1.0, 2.0], [2.0, 1.0]] {
                for swap in [false, true] {
                    // off the axes the radii's axes are apart by rounding: their section
                    // is then the march's
                    let tol = if i == 3 { 1e-7 } else { 1e-11 };
                    let out = mitred(at, c, r, swap, tol);
                    if !swap {
                        sound(&out, Scope::Import);
                    }
                }
            }
        }
    }
}

// The axis separation is below the corner reach but too large
// for the equal-radius ellipse to stand on both cylinders.
#[test]
fn close_radii_on_one_plane_still_need_the_cylinder_intersection() {
    let at = &placements()[0];
    for d in [-1.25e-5, 1.25e-5] {
        for swap in [false, true] {
            let out = mitred(at, 0, [4.0, 4.0 + d], swap, 1e-9);
            sound(&out, Scope::Full);
        }
    }
}

/// The ellipse stands for the section while half the axes' gap and the radii's difference
/// together, 1.5 of the difference here, are within half the zone: to 3.333e-6. Just under it, just
/// over it and well over it the body is the same solid, laid on the axes or off them.
#[test]
fn the_mitre_is_right_on_both_sides_of_the_ellipses_reach() {
    let all = placements();
    for at in [&all[0], &all[3]] {
        for d in [3.3e-6, 3.4e-6, 6e-6] {
            for r in [[4.0, 4.0 + d], [4.0 - d, 4.0]] {
                // the ellipse is off the larger round by up to 5e-6
                let out = mitred(at, 0, r, false, 1e-7);
                sound(&out, Scope::Full);
            }
        }
    }
}

#[test]
fn the_volume_is_continuous_through_equal_radii() {
    let at = &placements()[0];
    for d in [-1e-3, -1e-7, 0.0, 1e-7, 1e-3] {
        let out = mitred(at, 0, [1.0, 1.0 + d], false, 1e-9);
        sound(&out, Scope::Import);
    }
}

/// The step of `mixed_setback.rs`: its outline in x and z, extruded along y.
fn step() -> Brep {
    let q = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 10.0],
        [15.0, 20.0],
        [0.0, 20.0],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let doc = Document::default();
    let sides = (0..6).map(|i| Segment::line(q[i], q[(i + 1) % 6]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let span = Span::new(mm(-20.0), mm(0.0));
    made::extrude(&region, &frame.unwrap(), span, &doc)
        .unwrap()
        .body
}

#[test]
fn unequal_rounds_beside_a_reflex_angle_are_mitred() {
    let body = step();
    let x = edge_at(&body, p(22.5, 0.0, 10.0));
    let z = edge_at(&body, p(15.0, 0.0, 15.0));
    for r in [[2.0, 1.0], [1.0, 2.0]] {
        for swap in [false, true] {
            let mut asks = vec![ask(x, r[0]), ask(z, r[1])];
            if swap {
                asks.reverse();
            }
            let got = run(&body, &asks).unwrap_or_else(|e| panic!("{r:?}: {e:?}"));
            let out = &got.done.body;
            assert_eq!((out.faces().len(), got.fills().len()), (10, 0), "{r:?}");
            let (v, want) = (vol(out), step_truth(r));
            assert!((v - want).abs() <= 1e-11 * want, "{r:?}: {v} {want}");
            if !swap {
                sound(out, Scope::Full);
            }
        }
    }
}

/// The pin's volumes for rounds near the faces' size (its recorded runs): the block's, then
/// the step's.
const LARGE: [([f64; 2], f64); 4] = [
    ([5.0, 9.0], 800.070_930_921),
    ([9.0, 9.9], 696.361_601_154),
    ([3.0, 9.99], 779.582_885_209),
    ([0.1, 9.0], 826.169_139_717),
];
const LARGE_STEP: [([f64; 2], f64); 4] = [
    ([2.0, 9.0], 8_807.728_543_819),
    ([9.0, 2.0], 8_725.106_836_728),
    ([9.5, 9.9], 8_411.731_501_344),
    ([1.0, 12.0], 8_685.624_478_784),
];

#[test]
fn rounds_near_the_faces_size_are_the_pins() {
    let at = &placements()[0];
    for (r, pin) in LARGE {
        // 0.1 is no double: the axes miss the tee by rounding and the march takes the
        // section, as on a turned body
        let tol = if r[0] == 0.1 { 1e-9 } else { 1e-11 };
        let out = mitred(at, 0, r, false, tol);
        assert!((vol(&out) - pin).abs() <= tol * pin, "{r:?}");
    }
    let body = step();
    let x = edge_at(&body, p(22.5, 0.0, 10.0));
    let z = edge_at(&body, p(15.0, 0.0, 15.0));
    for (r, pin) in LARGE_STEP {
        let got = run(&body, &[ask(x, r[0]), ask(z, r[1])]).unwrap();
        let out = &got.done.body;
        assert_eq!((out.faces().len(), got.fills().len()), (10, 0), "{r:?}");
        assert!((vol(out) - pin).abs() <= 1e-11 * pin, "{r:?}: {}", vol(out));
    }
}

/// Where the pin refuses the mitre on the block (`Fillet Face Creation Error`), the larger
/// round as wide as the cube's face: its rail rests on the face's far edge, beside the other
/// round's edge at the corner, and is read off the face (row `PF2782`, the owner's
/// pick-warnings ruling, 12-12: both picks honoured). scx refused it as the pin does
/// (`CornerSolve`, `Trim`) until then; it builds the two single rounds' `A ∩ B`, 763.434976 in
/// either order, Full-clean (`A` 785.398163, `B` 946.349541, so the smaller round takes 21.96
/// more than the larger alone). The step's round past its face, which the pin refuses too,
/// is built ([`a_round_past_its_face_beside_a_reflex_angle_is_creased_to_the_closed_form`]).
#[test]
fn a_mitre_at_the_faces_size_is_the_two_rounds_intersection() {
    let body = made::block(&placements()[0].0, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body;
    let [x, y, _] = CORNERS[0].map(|q| edge_at(&body, q));
    for r in [[10.0, 5.0], [5.0, 10.0]] {
        let got =
            run(&body, &[ask(x, r[0]), ask(y, r[1])]).unwrap_or_else(|e| panic!("{r:?}: {e:?}"));
        let out = &got.done.body;
        sound(out, Scope::Full);
        let alone = |e: EdgeId, r: f64| run(&body, &[ask(e, r)]).unwrap().done.body;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let both = scx_boolean::boolean(
            &alone(x, r[0]),
            &alone(y, r[1]),
            scx_boolean::BooleanOp::Intersect,
            &mut cx,
        )
        .unwrap()
        .body;
        let (v, truth) = (vol(out), vol(&both));
        assert!(
            (v - truth).abs() <= 1e-9 * truth,
            "{r:?}: {v} != A ∩ B {truth}"
        );
        assert!((v - 763.434_976).abs() <= 1e-6, "{r:?}: {v}");
    }
}

/// `∫ f(s) ds` over `[lo, hi]` (`0 <= lo`), with `s = t²`: the strips' square roots at `s = 0`
/// become smooth.
fn gauss(f: impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    let (a, b) = (lo.sqrt(), hi.sqrt());
    legendre(40)
        .into_iter()
        .map(|[x, w]| {
            let t = a + 0.5 * (x + 1.0) * (b - a);
            0.5 * (b - a) * w * 2.0 * t * f(t * t)
        })
        .sum()
}

/// The step's closed form (module docs) where the round `a` on the long edge runs past the
/// 10 high face below it: its strip is cut at the slab's floor, `min(L_a, 10)`, in its own
/// region and in the overlap alike, `V = 9000 − 15 ∫ min(L_a, 10) ds − 10 b²(1 − π/4) −
/// ∫ min(L_a, 10) L_b ds`.
fn step_past_truth([a, b]: [f64; 2]) -> f64 {
    let strip = |r: f64, s: f64| r - (2.0 * r * s - s * s).max(0.0).sqrt();
    // where the strip reaches the floor: 2 a s − s² = (a − 10)²
    let s0 = a - (a * a - (a - 10.0) * (a - 10.0)).sqrt();
    let cut = |s: f64| strip(a, s).min(10.0);
    let own = 10.0 * s0 + gauss(|s| strip(a, s), s0, a);
    let both = gauss(|s| 10.0 * strip(b, s), 0.0, s0.min(b))
        + gauss(|s| cut(s) * strip(b, s), s0.min(b), b);
    9000.0 - 15.0 * own - 10.0 * b * b * CUT - both
}

/// Row `PF1438`'s rest, on the step: the round 12 on the long edge runs past the 10 high face
/// below it (an overflow, creased on the slab's floor) and meets the upright edge's round 1 at
/// the reflex corner, where no plane mirrors the two. The crease trim crosses them as at the
/// sloped basin's uneven corner (`basin_walls.rs`,
/// `unequal_rounds_at_an_uneven_corner_cross_as_the_pin_builds`): the corner's reflex quadrant
/// loses the two regions' common part, the overlap of the closed form above. The pin refuses
/// this one (`Vertex Computation Failure`, read for row `PF933`); scx builds the closed form, as it does where the
/// round fits ([`unequal_rounds_beside_a_reflex_angle_are_mitred`]). docs/12
/// `step-round-past-its-face-at-a-reflex-corner-refused`.
#[test]
fn a_round_past_its_face_beside_a_reflex_angle_is_creased_to_the_closed_form() {
    let body = step();
    let x = edge_at(&body, p(22.5, 0.0, 10.0));
    let z = edge_at(&body, p(15.0, 0.0, 15.0));
    let want = step_past_truth([12.0, 1.0]);
    assert!((want - 8_533.937_672_787).abs() < 1e-8, "{want}");
    for asks in [[ask(x, 12.0), ask(z, 1.0)], [ask(z, 1.0), ask(x, 12.0)]] {
        let got = run(&body, &asks).unwrap();
        let out = &got.done.body;
        assert_eq!(out.faces().len(), 10);
        let v = vol(out);
        assert!((v - want).abs() <= 1e-11 * want, "{v} {want}");
        sound(out, Scope::Full);
    }
}

/// The step with its lower left cut away up to `x = w`, below `z = 5`: the wall `x = w` leaves
/// an upright convex edge on the front face, beside the reflex corner at `(15, 0, 10)`.
fn step_cut_away(w: f64) -> Brep {
    let q = [
        [w, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 10.0],
        [15.0, 20.0],
        [0.0, 20.0],
        [0.0, 5.0],
        [w, 5.0],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let doc = Document::default();
    let sides = (0..8).map(|i| Segment::line(q[i], q[(i + 1) % 8]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let span = Span::new(mm(-20.0), mm(0.0));
    made::extrude(&region, &frame.unwrap(), span, &doc)
        .unwrap()
        .body
}

/// Row PF6244 (t2): a third round, 1 on the edge `x = w` under the reflex corner where the
/// rounds 12 and 1 cross ([`a_round_past_its_face_beside_a_reflex_angle_is_creased_to_the_closed_form`]).
/// The corner's piece fills `14 < x < 15` under `z = 10`; the third region `w < x < w + 1`
/// under `z = 5` meets neither round's own region (`x > 15`, and `z > 10`). Past the piece
/// (`w + 1 < 14`) the three are apart and the volume is the closed form less the block cut away
/// and the third round's own; entering the piece alone it is refused. Before the row each
/// round was compared as run on by the corner's whole reach (37 here), and both were refused.
#[test]
fn a_third_round_is_compared_with_the_corners_piece_itself() {
    let asked = |w: f64| {
        let body = step_cut_away(w);
        let [x, z, third] =
            [p(22.5, 0.0, 10.0), p(15.0, 0.0, 15.0), p(w, 0.0, 2.5)].map(|q| edge_at(&body, q));
        let small = BlendAsk {
            edges: vec![z, third],
            ..ask(z, 1.0)
        };
        run(&body, &[ask(x, 12.0), small])
    };
    for w in [11.0, 12.9] {
        let got = asked(w).unwrap_or_else(|e| panic!("{w}: {e:?}"));
        let out = &got.done.body;
        let want = step_past_truth([12.0, 1.0]) - 100.0 * w - 5.0 * CUT;
        let v = vol(out);
        assert!((v - want).abs() <= 1e-11 * want, "{w}: {v} {want}");
        sound(out, Scope::Full);
    }
    let got = asked(13.8);
    assert!(
        matches!(
            got,
            Err(InsertError::Unrolled {
                why: scx_blend::RollWhy::Interacts { .. },
                ..
            })
        ),
        "{got:?}"
    );
}
