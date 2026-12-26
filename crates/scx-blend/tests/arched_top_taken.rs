// Written for solidcorex. Apache-2.0.
//! Issue #636: a plane top bounded by arcs, its whole outline rounded or chamfered up to the size
//! that uses the top up.
//!
//! The top is what discs and half planes have in common, so what a blend standing `w` in leaves of
//! it is the same with every radius and distance `w` less: an area in closed form. The walls are
//! square to it, so the body's volume is the foot's area over the height below the blends and the
//! integral of that area above them, `w = r - sqrt(r^2 - z^2)` for a round of `r` and `w = z` for a
//! chamfer, `z` up from where they start. The top is used up at the radius of its largest circle.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::FRAC_PI_2;

use scx_blend::{InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{common, cut, mm, rel, sound, vol, with_cx};

const HIGH: f64 = 5.0;

/// One post or half plane a top lies within.
#[derive(Clone, Copy, Debug)]
enum Side {
    /// A post of this radius about `(x, y)`.
    Post([f64; 2], f64),
    /// Where `x cos a + y sin a <= d`, `a` in degrees.
    Half(f64, f64),
}

/// A blend all round: its size, and whether it is a round.
#[derive(Clone, Copy, Debug)]
struct Blend {
    size: f64,
    round: bool,
}

/// What the sides have in common, `high` tall in `place`, its posts' seams at `seam` degrees.
fn part(place: &Frame, sides: &[Side], high: f64, seam: f64) -> Brep {
    let (x, y, z) = (*place.x(), *place.y(), Vec3::from(place.z()));
    let at = |p: [f64; 2]| place.origin() + x * p[0] + y * p[1];
    let way = |deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        x * c + y * s
    };
    sides
        .iter()
        .map(|side| match *side {
            Side::Post(c, r) => {
                let f = Frame::new(at(c), z, way(seam)).unwrap();
                with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(high), cx).unwrap().body)
            }
            Side::Half(a, d) => {
                let (out, along) = (way(a), way(a + 90.0));
                let f = Frame::new(at([0.0; 2]) + out * d + along * 50.0, z, -out).unwrap();
                let size = [mm(100.0), mm(100.0), mm(high)];
                with_cx(|cx| scx_make::block(&f, size, cx).unwrap().body)
            }
        })
        .reduce(|a, b| common(&a, &b))
        .unwrap()
}

/// The edges in the plane through `at` square to `z`.
fn rim(b: &Brep, at: Point3, z: Vec3) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|&t| (curve.point(t) - at).dot(z).abs() < 1e-7)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `edges` blended under `proofs`.
fn made_by(proofs: Proofs, b: &Brep, edges: &[EdgeId], ask: Blend) -> Result<Brep, InsertError> {
    let (size, section) = if ask.round {
        (Size::Radius(mm(ask.size)), Section::Circle)
    } else {
        let size = scx_blend::Chamfer::Equal(mm(ask.size));
        (Size::Chamfer(size), Section::Chord)
    };
    let ask = scx_blend::BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend(b, &[ask], &mut cx).map(|b| b.done.body)
}

fn made(b: &Brep, edges: &[EdgeId], ask: Blend) -> Result<Brep, InsertError> {
    made_by(Proofs::Prove, b, edges, ask)
}

/// The top's outline of the part of `sides` blended.
fn topped_by(
    proofs: Proofs,
    sides: &[Side],
    high: f64,
    seam: f64,
    ask: Blend,
) -> Result<Brep, InsertError> {
    let b = part(&Frame::WORLD, sides, high, seam);
    let edges = rim(&b, Point3::new(0.0, 0.0, high), Vec3::Z);
    assert!(edges.len() >= sides.len(), "{sides:?}");
    made_by(proofs, &b, &edges, ask)
}

fn topped(sides: &[Side], high: f64, seam: f64, ask: Blend) -> Result<Brep, InsertError> {
    topped_by(Proofs::Prove, sides, high, seam, ask)
}

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The volume (file docs), `left(w)` the area a blend `w` in leaves: by Simpson's rule, a round's
/// in the angle up its section.
fn volume_of(left: impl Fn(f64) -> f64, high: f64, ask: Blend) -> f64 {
    let (n, r) = (2000_u32, ask.size);
    let over: f64 = (0..=n)
        .map(|i| {
            let t = f64::from(i) / f64::from(n);
            let (w, dz) = if ask.round {
                let c = fmath::cos(t * FRAC_PI_2);
                (r * (1.0 - c), r * c * FRAC_PI_2)
            } else {
                (r * t, r)
            };
            let k = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            k / (3.0 * f64::from(n)) * dz * left(w)
        })
        .sum();
    (high - r) * left(0.0) + over
}

/// Of a disc of radius `r`, the part past a line `d` from its centre.
fn past(r: f64, d: f64) -> f64 {
    if d >= r {
        return 0.0;
    }
    r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
}

/// The lens of two posts of radius `r`, their axes `d` apart, and what is left of it `w` in.
fn lens(r: f64, d: f64) -> ([Side; 2], impl Fn(f64) -> f64) {
    let sides = [Side::Post([0.0; 2], r), Side::Post([d, 0.0], r)];
    (sides, move |w| 2.0 * past(r - w, 0.5 * d))
}

/// The refusal's size, on one edge of the top.
fn fits(tag: &str, r: Result<Brep, InsertError>) -> f64 {
    let e = crate::sc::refused(r);
    assert_eq!(e.kind(), ErrorKind::Refused, "{tag}: {e}");
    match e {
        InsertError::TooLarge { fits, .. } => fits,
        other => panic!("{tag}: {other}"),
    }
}

const THICK: f64 = 18.0;
const THIN: f64 = 19.9;

/// The issue's table: the lens 2 thick and the one 0.1 thick, up to half that, at both seams and
/// under both kinds of proof. At half the thickness the top is gone: a foot, two walls and two blends
/// that meet in the ridge.
#[test]
fn a_lens_blended_up_to_half_its_thickness() {
    for (d, size, round, volume, faces) in [
        (THICK, 0.5, true, 57.820_638_133, 6),
        (THICK, 0.99, true, 55.444_447_706, 6),
        (THICK, 0.9999, true, 55.384_485_035, 6),
        (THICK, 1.0, true, 55.383_877_369, 5),
        (THICK, 1.0, false, 51.630_013_213, 5),
        (THIN, 0.04, true, 0.664_927_767, 6),
        (THIN, 0.049, true, 0.664_360_663, 6),
        (THIN, 0.0499, true, 0.664_299_483, 6),
        (THIN, 0.05, true, 0.664_292_639, 5),
        (THIN, 0.05, false, 0.662_168_110, 5),
    ] {
        let (sides, left) = lens(10.0, d);
        let ask = Blend { size, round };
        let want = volume_of(&left, HIGH, ask);
        assert!(rel(want, volume) < 2e-9, "{want} vs {volume}");
        for (seam, proofs) in [0.0, 37.0].into_iter().flat_map(|s| BOTH.map(|p| (s, p))) {
            let tag = format!("{d} apart, seam {seam}, {ask:?}, {proofs:?}");
            let b =
                topped_by(proofs, &sides, HIGH, seam, ask).unwrap_or_else(|e| panic!("{tag}: {e}"));
            sound(&tag, &b);
            assert_eq!(b.faces().len(), faces, "{tag}");
            let got = vol(&b);
            assert!(rel(got, want) < 1e-7, "{tag}: {got} vs {want}");
        }
    }
}

/// From a millionth under half the thickness to a millionth over it, by steps down to a rounding:
/// the body at half the thickness, a strip narrower than the section tolerance or an overlap within
/// it being none.
fn about_half(proofs: Proofs, seam: f64) {
    let steps: [(f64, &[f64]); 2] = [
        (THICK, &[-1e-6, -1e-9, -1e-12, 0.0, 1e-12, 1e-9, 1e-6]),
        (THIN, &[-1e-6, 1e-6]),
    ];
    for (d, steps) in steps {
        let (sides, left) = lens(10.0, d);
        let half = 10.0 - 0.5 * d;
        for round in [true, false] {
            let want = volume_of(&left, HIGH, Blend { size: half, round });
            for by in steps {
                let size = half * (1.0 + by);
                let tag = format!("{d} apart, seam {seam}, round {round}, {by} off");
                let b = topped_by(proofs, &sides, HIGH, seam, Blend { size, round })
                    .unwrap_or_else(|e| panic!("{tag}: {e}"));
                sound(&tag, &b);
                assert_eq!(b.faces().len(), 5, "{tag}");
                let got = vol(&b);
                assert!(rel(got, want) < 1e-7, "{tag}: {got} vs {want}");
            }
        }
    }
}

#[test]
fn a_lens_blended_about_half_its_thickness() {
    about_half(Proofs::Prove, 0.0);
}

#[test]
fn a_lens_with_turned_seams_blended_about_half_its_thickness() {
    about_half(Proofs::Prove, 37.0);
}

#[test]
fn a_lens_blended_about_half_its_thickness_by_samples() {
    about_half(Proofs::Sample, 0.0);
}

#[test]
fn a_lens_with_turned_seams_blended_about_half_its_thickness_by_samples() {
    about_half(Proofs::Sample, 37.0);
}

/// Past half the thickness the refusal names that, which builds.
#[test]
fn a_lens_blended_past_half_its_thickness() {
    for (d, sizes) in [(THICK, [1.0001, 1.5]), (THIN, [0.0501, 0.06])] {
        let (sides, _) = lens(10.0, d);
        for (size, round) in sizes.into_iter().flat_map(|s| [(s, true), (s, false)]) {
            for (seam, proofs) in [(0.0, Proofs::Prove), (37.0, Proofs::Sample)] {
                let ask = Blend { size, round };
                let tag = format!("{d} apart, seam {seam}, {ask:?}, {proofs:?}");
                let fit = fits(&tag, topped_by(proofs, &sides, HIGH, seam, ask));
                assert!((fit - (10.0 - 0.5 * d)).abs() < 1e-12, "{tag}: {fit}");
                let again = Blend { size: fit, round };
                sound(&tag, &topped_by(proofs, &sides, HIGH, seam, again).unwrap());
            }
        }
    }
}

/// The lens turned out of its axes, beside the origin and 370 mm off. So far off the rounds'
/// intersection finds no section at the bound today: then the size named is short of it by the
/// margin, and builds.
#[test]
fn a_lens_turned_and_far_off() {
    let z = Vec3::new(1.0, 2.0, 2.0) / 3.0;
    let (sides, left) = lens(10.0, THICK);
    for (at, far) in [
        (Point3::new(30.0, -20.0, 10.0), false),
        (Point3::new(300.0, -200.0, 100.0), true),
    ] {
        let place = Frame::new(at, z, Vec3::X).unwrap();
        for round in [true, false] {
            let b = part(&place, &sides, HIGH, 37.0);
            let edges = rim(&b, place.origin() + z * HIGH, z);
            let build = |size| {
                let ask = Blend { size, round };
                made(&b, &edges, ask).map(|b| (b, ask))
            };
            let (b, ask) = match build(1.0) {
                Err(e) if far => {
                    let fit = fits("far off", Err(e));
                    assert!((fit - 0.99).abs() < 1e-9, "{fit}");
                    build(fit).unwrap()
                }
                b => b.unwrap(),
            };
            sound("turned", &b);
            let (got, want) = (vol(&b), volume_of(&left, HIGH, ask));
            assert!(rel(got, want) < 1e-7, "{ask:?}: {got} vs {want}");
        }
    }
}

/// A top 1.2e-5 wide between the blends goes with them, and the body says so.
#[test]
fn a_strip_left_out_is_recorded() {
    let (sides, left) = lens(10.0, THICK);
    let size = 1.0 - 6e-6;
    for round in [true, false] {
        let b = topped(&sides, HIGH, 0.0, Blend { size, round }).unwrap();
        sound("strip", &b);
        let gone = b.removed()[0];
        assert_eq!(gone.how, Removal::Collapsed);
        let asked = volume_of(&left, HIGH, Blend { size, round });
        assert!(gone.area >= left(size), "{} {}", gone.area, left(size));
        assert!((vol(&b) - asked).abs() <= gone.bound, "{}", gone.bound);
    }
}

/// What a blend so far in leaves of a top.
type Area = Box<dyn Fn(f64) -> f64>;

/// Other tops, each at the radius of its largest circle and past it: two unlike posts, a post cut
/// off by a plane, one between two planes, and three posts about a triangle's corners.
#[test]
fn other_tops_used_up() {
    let bow = |r: f64, h: f64| 2.0 * (h * (r * r - h * h).sqrt() + r * r * fmath::asin(h / r));
    // the posts of 10 and 6, 14 apart: their crossing chord is so far from each centre
    let unlike = move |w: f64| {
        let (r, q) = (10.0 - w, 6.0 - w);
        let x = 0.5 * (14.0 + (r * r - q * q) / 14.0);
        past(r, x) + past(q, 14.0 - x)
    };
    // the triangle of the corners and three bows of the angle each corner sees
    let three = |w: f64| {
        let r = 10.0 - w;
        // from the triangle's middle to where two arcs cross, on the line from a corner through it
        let (h, m) = (5.0, 10.0 / 3_f64.sqrt() * 0.5);
        let out = (r * r - h * h).sqrt() - m;
        let side = out * 3_f64.sqrt();
        let half = fmath::asin((0.5 * side / r).min(1.0));
        3_f64.sqrt() / 4.0 * side * side + 1.5 * r * r * (2.0 * half - fmath::sin(2.0 * half))
    };
    let tops: Vec<(&str, Vec<Side>, f64, Area)> = vec![
        (
            "unlike posts",
            vec![Side::Post([0.0; 2], 10.0), Side::Post([14.0, 0.0], 6.0)],
            1.0,
            Box::new(unlike),
        ),
        (
            "a D",
            vec![Side::Post([0.0; 2], 10.0), Side::Half(180.0, -8.0)],
            1.0,
            Box::new(|w| past(10.0 - w, 8.0 + w)),
        ),
        (
            "bowed ends",
            vec![
                Side::Post([0.0; 2], 10.0),
                Side::Half(90.0, 2.0),
                Side::Half(270.0, 2.0),
            ],
            2.0,
            Box::new(move |w| bow(10.0 - w, 2.0 - w)),
        ),
        (
            "three posts",
            vec![
                Side::Post([0.0; 2], 10.0),
                Side::Post([10.0, 0.0], 10.0),
                Side::Post([5.0, 75_f64.sqrt()], 10.0),
            ],
            10.0 - 10.0 / 3_f64.sqrt(),
            Box::new(three),
        ),
    ];
    for (name, sides, best, left) in &tops {
        for round in [true, false] {
            let tag = format!("{name}, round {round}");
            let ask = Blend { size: *best, round };
            let b = topped(sides, HIGH, 37.0, ask).unwrap_or_else(|e| panic!("{tag}: {e}"));
            sound(&tag, &b);
            let (got, want) = (vol(&b), volume_of(left, HIGH, ask));
            assert!(rel(got, want) < 1e-6, "{tag}: {got} vs {want}");
            let over = Blend {
                size: best * 1.01,
                round,
            };
            let fit = fits(&tag, topped(sides, HIGH, 37.0, over));
            assert!((fit - best).abs() < 1e-9, "{tag}: {fit}");
        }
    }
}

/// A round of half its arc's radius and more has no ring of a tube, and is not built at the bound:
/// the size named is the margin of a thousand resolutions short of it, and builds. Half a disc.
#[test]
fn a_wide_round_names_the_size_short_of_the_bound() {
    let sides = [Side::Post([0.0; 2], 10.0), Side::Half(180.0, 0.0)];
    for size in [5.0, 5.5] {
        let ask = |size| Blend { size, round: true };
        let fit = fits("wide", topped(&sides, 9.0, 37.0, ask(size)));
        assert!((fit - 4.99).abs() < 1e-9, "{fit}");
        let b = topped(&sides, 9.0, 37.0, ask(fit)).unwrap();
        sound("wide", &b);
        let want = volume_of(|w| past(10.0 - w, w), 9.0, ask(fit));
        assert!(rel(vol(&b), want) < 1e-6, "{} vs {want}", vol(&b));
    }
}

/// The lens as a pocket's floor: the fillets round it fill it, and none is built that uses it up.
#[test]
fn a_pocket_floor_names_the_size_short_of_the_bound() {
    let (sides, left) = lens(10.0, THICK);
    let tool = part(&Frame::WORLD, &sides, HIGH, 37.0);
    let slab = with_cx(|cx| {
        let f = Frame::new(Point3::new(-5.0, -10.0, -2.0), Vec3::Z, Vec3::X).unwrap();
        let size = [mm(28.0), mm(20.0), mm(2.0 + HIGH)];
        scx_make::block(&f, size, cx).unwrap().body
    });
    let b = cut(&slab, &tool);
    let edges = rim(&b, Point3::ORIGIN, Vec3::Z);
    assert_eq!(edges.len(), 2);
    for size in [1.0, 1.5] {
        let fit = fits("pocket", made(&b, &edges, Blend { size, round: true }));
        assert!((fit - 0.99).abs() < 1e-9, "{fit}");
        let ask = Blend {
            size: fit,
            round: true,
        };
        let got = made(&b, &edges, ask).unwrap();
        sound("pocket", &got);
        let want = 28.0 * 20.0 * (2.0 + HIGH) - volume_of(&left, HIGH, ask);
        assert!(rel(vol(&got), want) < 1e-9, "{} vs {want}", vol(&got));
    }
}

/// A budget spent on the way, in one of the blends or where they are intersected, is said to be, not
/// taken for a top too small.
#[test]
fn a_spent_budget_is_no_refusal_of_the_size() {
    let (sides, _) = lens(10.0, THICK);
    let b = part(&Frame::WORLD, &sides, HIGH, 0.0);
    let edges = rim(&b, Point3::new(0.0, 0.0, HIGH), Vec3::Z);
    let ask = [scx_blend::BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let within = |settings: Settings| {
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_blend::blend(&b, &ask, &mut cx).map(|b| b.done.report.work)
    };
    let whole = within(Settings::new()).unwrap();
    let mut short = 0;
    for sixteenth in 0..16 {
        if let Err(e) = within(Settings::new().with_budget(whole * sixteenth / 16)) {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{sixteenth}: {e}");
            short += 1;
        }
    }
    assert!(short > 1, "{short}");
}
