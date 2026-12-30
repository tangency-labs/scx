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

use std::f64::consts::{FRAC_PI_2, TAU};

use scx_blend::{InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, Origin};
use scx_make::Turn;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::sc::{block, common, cut, mm, rel, sound, union, vol, with_cx};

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
    asked(proofs, b, &[ask])
}

fn asked(proofs: Proofs, b: &Brep, asks: &[scx_blend::BlendAsk]) -> Result<Brep, InsertError> {
    blended(proofs, b, asks).map(|b| b.done.body)
}

/// [`asked`] with what it says of the faces it made.
fn blended(
    proofs: Proofs,
    b: &Brep,
    asks: &[scx_blend::BlendAsk],
) -> Result<scx_blend::Blended, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend(b, asks, &mut cx)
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

/// What discs of radius `a` and `b <= a`, their centres `d` apart, have in common.
fn lens_of([a, b]: [f64; 2], d: f64) -> f64 {
    if d <= a - b {
        return 0.5 * TAU * b * b;
    }
    let x = (d * d + a * a - b * b) / (2.0 * d);
    past(a, x) + past(b, d - x)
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

/// The lens turned out of its axes, at the origin, beside it and 370 mm off. The chamfer builds at
/// the bound everywhere. The rounds' intersection finds no place for an end of the ridge at some
/// places, a rounding deciding which: then the size named is short of the bound by the margin, and
/// builds.
#[test]
fn a_lens_turned_and_far_off() {
    let z = Vec3::new(1.0, 2.0, 2.0) / 3.0;
    let (sides, left) = lens(10.0, THICK);
    for at in [
        Point3::ORIGIN,
        Point3::new(30.0, -20.0, 10.0),
        Point3::new(300.0, -200.0, 100.0),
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
                Err(e) if round => {
                    let fit = fits("turned", Err(e));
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
            if round && *name == "bowed ends" {
                // its long rounds roll past the top (`a_bowed_plate_rounded_past_half_its_width`)
                continue;
            }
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

/// Two rounded lenses in one body, the second moved: where their rounds' level tubes go through each
/// other the full check names two of them, under either kind of proof, whether the tubes cross all
/// along or only at the lenses' tips; and a lens beside the other is clean.
#[test]
fn rounds_that_cross_another_lens_are_found() {
    let (sides, _) = lens(10.0, THICK);
    let lone = |size: f64, by: [f64; 2]| {
        let place = Frame::new(Point3::new(by[0], by[1], 0.0), Vec3::Z, Vec3::X).unwrap();
        let b = part(&place, &sides, HIGH, 37.0);
        let edges = rim(&b, Point3::new(0.0, 0.0, HIGH), Vec3::Z);
        made(&b, &edges, Blend { size, round: true }).unwrap()
    };
    for (size, moves) in [
        (0.9, [([0.0, 0.5], true), ([0.0, 9.0], false)]),
        (1.0, [([0.0, 8.0], true), ([0.5, 0.0], true)]),
    ] {
        let still = lone(size, [0.0; 2]);
        for (by, cross) in moves {
            let (both, _) =
                scx_brep::compound(&[&still, &lone(size, by)], &Document::default()).unwrap();
            for proofs in BOTH {
                let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
                let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let found = scx_check::check(&both, &mut cx, scx_check::Scope::Full).unwrap();
                let tag = format!("{size}, {by:?}, {proofs:?}");
                let torus = |f| {
                    let f = both.face(f).unwrap();
                    matches!(f.surface(), scx_surface::Surface::Torus(_))
                };
                let named = found.list.iter().any(|x| match *x {
                    scx_check::Finding::FacesCross { a, b, .. } => torus(a) && torus(b),
                    _ => false,
                });
                assert_eq!(named, cross, "{tag}: {found:?}");
                assert!(cross || found.is_clean(), "{tag}: {found:?}");
            }
        }
    }
}

/// The volume past the bound `best`: the blends each alone, in common.
fn volume_past(left: impl Fn(f64) -> f64, high: f64, best: f64, r: f64) -> f64 {
    let (n, end) = (2000_u32, fmath::acos(1.0 - best / r));
    let over: f64 = (0..=n)
        .map(|i| {
            let c = fmath::cos(end * f64::from(i) / f64::from(n));
            let k = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            k * end / (3.0 * f64::from(n)) * r * c * left((r * (1.0 - c)).min(best))
        })
        .sum();
    (high - r) * left(0.0) + over
}

/// A plate with bowed ends rounded by more than half its width: the long rounds meet in a ridge
/// under the top, and the bows' roll past it with them.
#[test]
fn a_bowed_plate_rounded_past_half_its_width() {
    for (half, sizes) in [(2.0, [2.03, 2.1, 3.5]), (1.0, [1.05, 1.2, 1.8])] {
        let sides = [
            Side::Post([0.0; 2], 10.0),
            Side::Half(90.0, half),
            Side::Half(270.0, half),
        ];
        let left = |w: f64| {
            let (r, h): (f64, f64) = (10.0 - w, (half - w).max(0.0));
            2.0 * (h * (r * r - h * h).sqrt() + r * r * fmath::asin(h / r))
        };
        for (size, proofs) in sizes.into_iter().flat_map(|s| BOTH.map(|p| (s, p))) {
            let tag = format!("{half} half, r {size}, {proofs:?}");
            let ask = Blend { size, round: true };
            let b =
                topped_by(proofs, &sides, 8.0, 37.0, ask).unwrap_or_else(|e| panic!("{tag}: {e}"));
            sound(&tag, &b);
            let (got, want) = (vol(&b), volume_past(left, 8.0, half, size));
            assert!(rel(got, want) < 1e-6, "{tag}: {got} vs {want}");
        }
    }
}

/// The lens with a post in its top, 3 over it. One on the ridge its blends meet in, off the middle,
/// is refused at the bound, naming no size, and a hair short of it. One in the middle holds all that is
/// left of the top there, one beside the ridge stands in a single edge's blend: both build a hair short
/// of the bound, and are never told as a broken body at it. With a hole in place of the post nothing
/// builds there.
#[test]
fn a_lens_with_a_post_or_a_hole_in_it() {
    let (sides, left) = lens(10.0, THICK);
    let base = part(&Frame::WORLD, &sides, HIGH, 0.0);
    let pin = |[x, y]: [f64; 2], r: f64, z: f64, high: f64| {
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(high), cx).unwrap().body)
    };
    let join = |tool: &Brep| {
        with_cx(|cx| {
            let done = scx_boolean::boolean(&base, tool, scx_boolean::BooleanOp::Union, cx);
            done.unwrap().body
        })
    };
    // what the post adds: over its foot, from the blends' height there up
    let over = |[x, y]: [f64; 2], r: f64, round: bool| {
        let n = 600_u32;
        let mut sum = 0.0;
        for i in 0..n {
            for k in 0..n {
                let rho = r * (f64::from(i) + 0.5) / f64::from(n);
                let (s, c) = fmath::sin_cos(TAU * (f64::from(k) + 0.5) / f64::from(n));
                let (px, py) = (x + rho * c, y + rho * s);
                let deep = 10.0 - fmath::hypot(px, py).max(fmath::hypot(px - THICK, py));
                let out = 1.0 - deep;
                let fall = if round {
                    1.0 - (1.0 - out * out).sqrt()
                } else {
                    out
                };
                sum += rho * (3.0 + fall);
            }
        }
        sum * r * TAU / (f64::from(n) * f64::from(n))
    };
    let hair = 1.0 - 1e-11;
    for (at, r, ridge) in [
        ([9.0, 2.5], 0.2, true),
        ([9.0, 0.0], 0.3, false),
        ([9.3, 2.0], 0.1, false),
    ] {
        for (post, b) in [
            (true, join(&pin(at, r, 4.0, 4.0))),
            (false, cut(&base, &pin(at, r, -1.0, 7.0))),
        ] {
            let edges: Vec<EdgeId> = rim(&b, Point3::new(0.0, 0.0, HIGH), Vec3::Z)
                .into_iter()
                .filter(|&e| {
                    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                        return false;
                    };
                    let p = curve.point(interval.mid());
                    p.distance(Point3::new(at[0], at[1], HIGH)) > 0.5
                })
                .collect();
            assert_eq!(edges.len(), 2);
            for (round, proofs) in [true, false].into_iter().flat_map(|x| BOTH.map(|p| (x, p))) {
                let tag = format!("post {post} at {at:?}, round {round}, {proofs:?}");
                let made = |size| made_by(proofs, &b, &edges, Blend { size, round });
                sound(&tag, &made(0.3).unwrap());
                let e = crate::sc::refused(made(1.0));
                if post && ridge {
                    let none = matches!(e, InsertError::TooLarge { fits: 0.0, .. });
                    assert!(none, "{tag}: {e}");
                }
                if !post || ridge {
                    crate::sc::refused(made(hair));
                    continue;
                }
                for size in [1.0 - 1e-6, hair] {
                    let got = made(size).unwrap_or_else(|e| panic!("{tag}, {size}: {e}"));
                    sound(&tag, &got);
                    let want = volume_of(&left, HIGH, Blend { size, round }) + over(at, r, round);
                    // the integral over the foot, to its steps
                    assert!(
                        rel(vol(&got), want) < 2e-6,
                        "{tag}, {size}: {} vs {want}",
                        vol(&got)
                    );
                }
            }
        }
    }
}

/// #649. On a wall between one and two radii wide the rails cross each
/// other without either leaving the flat. Below one radius each also
/// crosses the opposite rim. At inset w the section is a disc of radius 15-w less
/// its intersection with the hole of radius 5+w. Past first contact
/// the intersection consists of the two circular segments.
#[test]
fn the_two_rounds_on_an_eccentric_bore_do_not_depend_on_the_seams() {
    let ask = Blend {
        size: 0.5,
        round: true,
    };
    for (d, expected) in [
        (9.40, 3_134.863_600),
        (9.49, 3_134.877_016),
        (9.90, 3_135.087_086),
        (9.99, 3_135.193_930),
    ] {
        let area = |w: f64| {
            let (a, b) = (15. - w, 5. + w);
            let disc = |r: f64| 0.5 * TAU * r * r;
            if d <= a - b {
                return disc(a) - disc(b);
            }
            let x = (d * d + a * a - b * b) / (2. * d);
            disc(a) - past(a, x) - past(b, d - x)
        };
        let want = volume_of(area, 5., ask);
        assert!((want - expected).abs() < 1e-6, "{want}");
        for (outer, inner) in RIM_SEAMS {
            let b = bored_disc(d, outer, inner);
            let edges = rim(&b, Point3::new(0., 0., 5.), Vec3::Z);
            assert_eq!(edges.len(), 2);
            for proofs in BOTH {
                let case = format!("offset {d}, seams {outer}/{inner}, {proofs:?}");
                let out =
                    made_by(proofs, &b, &edges, ask).unwrap_or_else(|e| panic!("{case}: {e}"));
                sound(&case, &out);
                let got = vol(&out);
                assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
            }
        }
    }
}

/// The same on a disc that leans and stands far off, its seams beside the places the rails cross
/// and well away from them: there a rail's turn and its circle's axis carry the last digits of the
/// frame. And a wall as thick as the round, or up to the resolution thicker, where each rail comes up
/// to the other rim and touches it.
#[test]
fn the_two_rounds_on_an_eccentric_bore_on_a_leaning_disc() {
    let at = Point3::new(120.0, -45.0, 33.0);
    let place = Frame::new(at, Vec3::new(0.3, -0.5, 0.8), Vec3::new(1.0, 0.2, 0.1)).unwrap();
    let (z, size) = (Vec3::from(place.z()), 0.5);
    let ask = Blend { size, round: true };
    let far = [(180.0, 90.0), (270.0, 180.0), (123.4, 200.0), (12.0, 100.0)];
    for d in [9.4, 9.49, 9.5 - 1e-5, 9.5 - 1e-6, 9.5] {
        let left = |w: f64| {
            let a = 15.0 - w;
            0.5 * TAU * a * a - lens_of([a, 5.0 + w], d)
        };
        let want = volume_of(left, HIGH, ask);
        // where the rails cross, as angles about the two axes
        let (a, b) = (15.0 - size, 5.0 + size);
        let x = (d * d + a * a - b * b) / (2.0 * d);
        let (u, v) = (
            fmath::acos(x / a).to_degrees(),
            fmath::acos((x - d) / b).to_degrees(),
        );
        let hair = 1e-6_f64.to_degrees();
        let beside = [(u, v), (u + hair, -v), (-u, v - hair)];
        let seams = far.map(|s| (s, false)).into_iter();
        for ((outer, inner), near) in seams.chain(beside.map(|s| (s, true))) {
            let post = |x: f64, r: f64, low: f64, high: f64, seam: f64| {
                let foot = place.origin() + z * low;
                let f = Frame::new(foot, z, Vec3::from(place.x())).unwrap();
                part(&f, &[Side::Post([x, 0.0], r)], high - low, seam)
            };
            let b = cut(
                &post(0.0, 15.0, 0.0, HIGH, outer),
                &post(d, 5.0, -1.0, 7.0, inner),
            );
            let edges = rim(&b, at + z * HIGH, z);
            assert_eq!(edges.len(), 2);
            for proofs in BOTH {
                let case = format!("offset {d}, seams {outer}/{inner}, {proofs:?}");
                let out =
                    made_by(proofs, &b, &edges, ask).unwrap_or_else(|e| panic!("{case}: {e}"));
                if near {
                    // with a seam this near the crossing the check may leave one pair undecided,
                    // the two rounds' own, as it did before where the body was built
                    let got = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full));
                    let got = got.unwrap();
                    let tube = |f| match out.face(f).map(scx_brep::Face::surface) {
                        Some(scx_surface::Surface::Torus(t)) => Some(t.frame().origin()),
                        _ => None,
                    };
                    let own = |u: &scx_check::Undecided| match u {
                        scx_check::Undecided::SsiRefused { a, b, .. } => {
                            match (tube(*a), tube(*b)) {
                                (Some(p), Some(q)) => ((p - q).length() - d).abs() < 1e-9,
                                _ => false,
                            }
                        }
                        _ => false,
                    };
                    assert!(got.list.is_empty(), "{case}: {got:?}");
                    assert!(got.undecided.len() <= 1, "{case}: {got:?}");
                    assert!(got.undecided.iter().all(own), "{case}: {got:?}");
                    assert_eq!(got.class, scx_check::Class::Solid, "{case}");
                } else {
                    sound(&case, &out);
                }
                let got = vol(&out);
                assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
            }
        }
    }
}

const RIM_SEAMS: [(f64, f64); 7] = [
    (180., 180.),
    (180., 0.),
    (0., 180.),
    (0., 0.),
    (37., 37.),
    (90., 90.),
    (0., 90.),
];

fn bored_disc(d: f64, outer: f64, inner: f64) -> Brep {
    let cylinder = |x, z, r, h, degrees: f64| {
        let direction = match degrees {
            0. => Vec3::X,
            90. => Vec3::Y,
            180. => -Vec3::X,
            _ => {
                let (s, c) = fmath::sin_cos(degrees.to_radians());
                Vec3::new(c, s, 0.)
            }
        };
        let frame = Frame::new(Point3::new(x, 0., z), Vec3::Z, direction).unwrap();
        with_cx(|cx| scx_make::cylinder(&frame, mm(r), mm(h), cx).unwrap().body)
    };
    cut(
        &cylinder(0., 0., 15., 5., outer),
        &cylinder(d, -1., 5., 7., inner),
    )
}

/// #649. Integrate in the angle of the larger round. At its inset w the
/// depth below the top is h. The other rim is straight below its own foot.
fn unequal_volume(d: f64, [outer, inner]: [f64; 2]) -> f64 {
    let (r, s) = (outer.max(inner), outer.min(inner));
    let area = |w: f64| {
        let h = (r - w) * (r - w) / (r + (w * (2.0 * r - w)).sqrt());
        let other = if h >= s {
            0.0
        } else {
            s - (h * (2.0 * s - h)).sqrt()
        };
        let (u, v) = if outer > inner {
            (w, other)
        } else {
            (other, w)
        };
        let a = 15.0 - u;
        0.5 * TAU * a * a - lens_of([a, 5.0 + v], d)
    };
    volume_of(
        area,
        HIGH,
        Blend {
            size: r,
            round: true,
        },
    )
}

/// Take the two top rims in disc, bore order or the reverse. The radius
/// belongs to the rim even when the order changes.
fn check_rim_rounds(
    b: &Brep,
    pair: [EdgeId; 2],
    (outer, inner): (f64, f64),
    radii: [f64; 2],
    want: f64,
    reverse: bool,
) {
    let mut asks = [0, 1].map(|i| scx_blend::BlendAsk {
        edges: vec![pair[i]],
        size: Size::Radius(mm(radii[i])),
        section: Section::Circle,
    });
    if reverse {
        asks.reverse();
    }
    for proofs in BOTH {
        let case =
            format!("radii {radii:?}, seams {outer}/{inner}, reversed {reverse}, {proofs:?}");
        let blended = blended(proofs, b, &asks).unwrap_or_else(|e| panic!("{case}: {e}"));
        let out = &blended.done.body;
        sound(&case, out);
        let got = vol(out);
        assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
        // each round is made along its own rim, by the ask that named it, whichever was cut first
        for (rim, big, r) in [
            (pair[0], 15.0 - radii[0], radii[0]),
            (pair[1], 5.0 + radii[1], radii[1]),
        ] {
            let mut along = blended.made.iter().filter(|m| m.edge() == rim).peekable();
            assert!(along.peek().is_some(), "{case}: no round along {rim}");
            for m in along {
                assert_eq!(asks[m.ask()].edges, [rim], "{case}");
                let face = out.face(m.face()).unwrap();
                let scx_surface::Surface::Torus(t) = face.surface() else {
                    panic!("{case}: {:?}", face.surface());
                };
                let off = (t.major().mm() - big).abs().max((t.minor().mm() - r).abs());
                assert!(off < 1e-9, "{case}: {t:?}");
                let faces = &blended.done.changes.faces;
                let (_, from) = faces.created.iter().find(|(f, _)| *f == m.face()).unwrap();
                let of = |e| from.contains(Origin::Edge(e));
                assert_eq!(pair.map(of), pair.map(|e| e == rim), "{case}: {from:?}");
            }
        }
        // the disc's and the bore's walls are kept or made from the walls they were
        let walls = |b: &Brep| -> Vec<(FaceId, f64)> {
            let of = |f: scx_brep::Face<'_>| match f.surface() {
                scx_surface::Surface::Cylinder(c) => Some((f.id(), c.radius().mm())),
                _ => None,
            };
            b.faces().filter_map(of).collect()
        };
        let before = walls(b);
        for (f, r) in walls(out) {
            let &(was, _) = before.iter().find(|w| (w.1 - r).abs() < 1e-9).unwrap();
            let made = &blended.done.changes.faces.created;
            let kept = f == was;
            let from = made.iter().find(|(x, _)| *x == f);
            let named = from.is_some_and(|(_, o)| o.contains(Origin::Face(was)));
            assert!(kept || named, "{case}: the wall of {r}: {from:?}");
        }
    }
}

/// Two asks in one call. In the first pair both rounds run past the
/// opposite rim, in the second only the larger does. Swap which is larger.
#[test]
fn unequal_rounds_on_an_eccentric_bore_at_fixed_seams() {
    let d = 9.9;
    let cases = [
        ([0.50, 0.30], 3_136.081_930_560),
        ([0.30, 0.50], 3_138.182_824_482),
        ([0.15, 0.05], 3_141.122_221_185),
        ([0.05, 0.15], 3_141.389_946_189),
    ]
    .map(|(radii, expected)| {
        let want = unequal_volume(d, radii);
        assert!((want - expected).abs() < 1e-6, "{radii:?}: {want}");
        (radii, want)
    });
    for (outer, inner) in RIM_SEAMS {
        let b = bored_disc(d, outer, inner);
        let edges = rim(&b, Point3::new(0., 0., HIGH), Vec3::Z);
        assert_eq!(edges.len(), 2);
        let edge = |radius| {
            let at = |&&e: &&EdgeId| match b.edge(e).unwrap().shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    ..
                } => c.radius() == mm(radius),
                _ => false,
            };
            *edges.iter().find(at).unwrap()
        };
        let pair = [edge(15.0), edge(5.0)];
        let check = |radii, want, reverse| {
            check_rim_rounds(&b, pair, (outer, inner), radii, want, reverse);
        };
        for (radii, want) in cases {
            check(radii, want, false);
        }
        if (outer, inner) == (180.0, 0.0) {
            // Only the disc's first foot is off. Ask for the hole first too,
            // then check a pair whose bands stay clear all the way round.
            check(cases[0].0, cases[0].1, true);
            let clear = [0.05, 0.03];
            check(clear, unequal_volume(d, clear), false);
        }
    }
}

/// #649. With the larger cut first, the second cut could lose a span at the
/// bore seam. Change each seam separately, then turn both by half a turn.
#[test]
fn crossing_rim_rounds_in_either_pick_order() {
    let d = 9.9;
    for seams @ (outer, inner) in [(200., 27.6), (199.9, 27.6), (200., 27.7), (20., 207.6)] {
        let b = bored_disc(d, outer, inner);
        let mut edges = rim(&b, Point3::new(0., 0., HIGH), Vec3::Z);
        let radius = |e| match b.edge(e).unwrap().shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => c.radius().mm(),
            _ => panic!("expected a circular rim"),
        };
        edges.sort_by(|&a, &b| radius(b).total_cmp(&radius(a)));
        let pair = edges.try_into().unwrap();
        let check = |radii, expected: f64| {
            let want = unequal_volume(d, radii);
            assert!((want - expected).abs() < 1e-6, "{radii:?}: {want}");
            for reverse in [false, true] {
                check_rim_rounds(&b, pair, seams, radii, want, reverse);
            }
        };
        check([0.8, 0.2], 3_128.812_612_939);
        check([0.2, 0.8], 3_136.615_446_198);
        if seams == (200., 27.6) {
            check([0.5, 0.5], 3_135.087_086_227);
        }
    }
}

/// #649. Two rounds of one size asked for one by one are the two of one ask, in either order.
#[test]
fn equal_rim_rounds_asked_one_by_one_at_any_seam() {
    let (d, radii) = (9.9, [0.5, 0.5]);
    let want = unequal_volume(d, radii);
    assert!((want - 3_135.087_086_227).abs() < 1e-6, "{want}");
    for seams @ (outer, inner) in RIM_SEAMS {
        let b = bored_disc(d, outer, inner);
        let mut edges = rim(&b, Point3::new(0., 0., HIGH), Vec3::Z);
        let long = |e: &EdgeId| match b.edge(*e).unwrap().shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => c.radius().mm() > 10.,
            _ => panic!("expected a circular rim"),
        };
        edges.sort_by_key(|e| !long(e));
        let pair = edges.try_into().unwrap();
        for reverse in [false, true] {
            check_rim_rounds(&b, pair, seams, radii, want, reverse);
        }
    }
}

/// #649. The same body by hand: the disc's rim is rounded by 0.8 first, then a turned ring takes the
/// bore's rim off by 0.2. The first round runs down the bore's wall, along an edge stored as a
/// spline about 5e-6 off it, and that edge crosses the ring's foot at a shallow angle. At some places
/// of the seams the Boolean lost the piece between the two (`LooseSpan`).
#[test]
fn a_ring_cut_across_the_edge_of_a_round_builds_at_any_seam() {
    let (d, radii) = (9.9, [0.8, 0.2]);
    let ring = |x: f64, rim: f64, r: f64, seam: f64| {
        // the region between the rim, its two feet and the round, turned about the rim's axis
        let (s, c) = fmath::sin_cos(seam.to_radians());
        let out = Vec3::new(c, s, 0.);
        let frame = Frame::new(Point3::new(x, 0., HIGH), out.cross(Vec3::Z), out).unwrap();
        let (corner, top) = (Point2::new(rim, 0.), Point2::new(rim - r, 0.));
        let (side, centre) = (Point2::new(rim, -r.abs()), Point2::new(rim - r, -r.abs()));
        let sense = if r > 0. {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let section = vec![
            Segment::line(corner, top),
            Segment::arc(centre, top, side, sense),
            Segment::line(side, corner),
        ];
        let section = Region::new(section, vec![], Document::default().resolution()).unwrap();
        with_cx(|cx| {
            scx_make::revolve(&section, &frame, Turn::Full, cx)
                .unwrap()
                .body
        })
    };
    let want = unequal_volume(d, radii);
    for (outer, inner) in [(200., 27.6), (199.7, 27.6), (200., 27.9), (0., 0.)] {
        for proofs in BOTH {
            let case = format!("seams {outer}/{inner}, {proofs:?}");
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let less = |a: &Brep, b: &Brep| {
                let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{case}: {e}"))
                    .body
            };
            // a disc's round is taken from inside its rim, a bore's from outside it
            let first = less(
                &bored_disc(d, outer, inner),
                &ring(0., 15., radii[0], outer),
            );
            let out = less(&first, &ring(d, 5., -radii[1], inner));
            sound(&case, &out);
            let got = vol(&out);
            assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
        }
    }
}

/// The narrow place is 0.1 wide, and the disc's round of 0.5 takes all of the bore's round of 0.05
/// there and runs out on the bore's wall below it: no ridge between the two at that place. Then a wall
/// as thick as the wider round, which touches the bore's rim, on a disc that leans too.
#[test]
fn a_round_that_takes_the_other_rims_round_at_the_narrow_place() {
    let lean = Frame::new(
        Point3::new(120.0, -45.0, 33.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap();
    for (place, d, radii) in [
        (Frame::WORLD, 9.9, [0.5, 0.05]),
        (Frame::WORLD, 9.5, [0.5, 0.3]),
        (lean, 9.5, [0.5, 0.3]),
    ] {
        let want = unequal_volume(d, radii);
        let z = Vec3::from(place.z());
        // the disc's round starts at the narrow place, at the wide end and beside neither
        for (outer, inner) in [(0.0, 0.0), (180.0, 0.0), (180.0, 90.0), (37.0, 37.0)] {
            let post = |x: f64, r: f64, low: f64, high: f64, seam: f64| {
                let f = Frame::new(place.origin() + z * low, z, Vec3::from(place.x())).unwrap();
                part(&f, &[Side::Post([x, 0.0], r)], high - low, seam)
            };
            let b = cut(
                &post(0.0, 15.0, 0.0, HIGH, outer),
                &post(d, 5.0, -1.0, 7.0, inner),
            );
            let edges = rim(&b, place.origin() + z * HIGH, z);
            assert_eq!(edges.len(), 2);
            let of = |radius: f64| {
                let is = |&&e: &&EdgeId| {
                    matches!(b.edge(e).unwrap().shape(), EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(c),
                        ..
                    } if (c.radius().mm() - radius).abs() < 1e-9)
                };
                *edges.iter().find(is).unwrap()
            };
            let asks = [(15.0, radii[0]), (5.0, radii[1])].map(|(r, size)| scx_blend::BlendAsk {
                edges: vec![of(r)],
                size: Size::Radius(mm(size)),
                section: Section::Circle,
            });
            for proofs in BOTH {
                let case = format!("offset {d}, {radii:?}, seams {outer}/{inner}, {proofs:?}");
                let out = asked(proofs, &b, &asks).unwrap_or_else(|e| panic!("{case}: {e}"));
                sound(&case, &out);
                let got = vol(&out);
                assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
            }
        }
    }
}

fn leaning_place() -> Frame {
    let at = Point3::new(120.0, -45.0, 33.0);
    Frame::new(at, Vec3::new(0.3, -0.5, 0.8), Vec3::new(1.0, 0.2, 0.1)).unwrap()
}

fn leaning_post(c: [f64; 2], r: f64, [low, high]: [f64; 2], seam: f64) -> Brep {
    let place = leaning_place();
    let foot = place.origin() + Vec3::from(place.z()) * low;
    let f = Frame::new(foot, Vec3::from(place.z()), Vec3::from(place.x())).unwrap();
    part(&f, &[Side::Post(c, r)], high - low, seam)
}

/// Such a pair of rounds beside what they don't reach: a floor or a step under the rounds, another
/// hole in the top, a cavity, on a disc that leans and stands far off. They take off what they do
/// of the plain disc, wherever the seams are. With a floor above the round's foot they don't.
#[test]
fn the_two_rounds_on_an_eccentric_bore_beside_other_features() {
    let (place, post) = (leaning_place(), leaning_post);
    let (d, size) = (9.9, 0.5);
    let left = |w: f64| {
        let a = 15.0 - w;
        0.5 * TAU * a * a - lens_of([a, 5.0 + w], d)
    };
    let ask = Blend { size, round: true };
    let taken = HIGH * left(0.0) - volume_of(left, HIGH, ask);
    let top = place.origin() + Vec3::from(place.z()) * HIGH;
    for (outer, inner) in [(0.0, 0.0), (180.0, 0.0), (0.0, 180.0), (180.0, 180.0)] {
        let disc = post([0.0; 2], 15.0, [0.0, HIGH], outer);
        let bore = |low: f64| cut(&disc, &post([d, 0.0], 5.0, [low, 7.0], inner));
        let through = bore(-1.0);
        for (name, b, builds) in [
            ("blind", bore(2.0), true),
            (
                "counterbore",
                cut(&bore(3.0), &post([d, 0.0], 2.0, [-1.0, 7.0], 20.0)),
                true,
            ),
            (
                "another hole",
                cut(&through, &post([-8.0, 0.0], 2.0, [-1.0, 7.0], 20.0)),
                true,
            ),
            (
                "cavity",
                cut(&through, &post([-8.0, 0.0], 2.0, [1.0, 4.0], 0.0)),
                true,
            ),
            (
                "a hole in the disc's round",
                cut(&through, &post([-13.2, 0.0], 1.5, [-1.0, 7.0], 20.0)),
                true,
            ),
            ("shallow", bore(HIGH - 0.3), false),
        ] {
            let case = format!("{name}, seams {outer}/{inner}");
            let edges: Vec<EdgeId> = rim(&b, top, Vec3::from(place.z()))
                .into_iter()
                .filter(|&e| {
                    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                        return false;
                    };
                    let far = (curve.point(interval.mid()) - curve.point(interval.min())).length();
                    far > 5.0
                })
                .collect();
            assert_eq!(edges.len(), 2, "{case}");
            let made = made_by(Proofs::Sample, &b, &edges, ask);
            if !builds {
                crate::sc::refused(made);
                continue;
            }
            let out = made.unwrap_or_else(|e| panic!("{case}: {e}"));
            sound(&case, &out);
            // the round's part over the small hole was open before
            let open = |w: f64| left(w) - lens_of([15.0 - w, 1.5], 13.2);
            let taken = if name == "a hole in the disc's round" {
                HIGH * open(0.0) - volume_of(open, HIGH, ask)
            } else {
                taken
            };
            let (got, want) = (vol(&out), vol(&b) - taken);
            assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
        }
    }
}

/// #649. Ask for the small hole's rim too. Its section is the same quarter circle
/// as when asked alone, and it takes a full disc out of each horizontal section.
#[test]
fn three_rounds_on_a_disc_with_an_eccentric_bore() {
    use crate::sc::{Where, classify};

    let (place, post) = (leaning_place(), leaning_post);
    let (x, z) = (Vec3::from(place.x()), Vec3::from(place.z()));
    let top = place.origin() + z * HIGH;
    let small = post([-8.0, 0.0], 2.0, [-1.0, 7.0], 20.0);
    let ask = Blend {
        size: 0.5,
        round: true,
    };
    let left = |w: f64| {
        let (a, b) = (15.0 - w, 2.0 + w);
        0.5 * TAU * (a * a - b * b) - lens_of([a, 5.0 + w], 9.9)
    };
    let want = volume_of(left, HIGH, ask);
    assert!((want - 3_071.543_393_408).abs() < 1e-6, "{want}");
    // The two insets meet halfway across the 0.1 mm wall.
    let ridge = top + x * 14.95 - z * (0.5 - (0.5_f64 * 0.5 - 0.45 * 0.45).sqrt());
    // At three heights across the fillet, check the boundary and both sides of it.
    let section = |body: &Brep| {
        [30.0_f64, 45.0, 60.0].map(|angle| {
            let (s, c) = fmath::sin_cos(angle.to_radians());
            let p = top + x * (-8.0 + 2.5 - 0.5 * c) - z * (0.5 - 0.5 * s);
            [-0.001, 0.0, 0.001].map(|step| classify(body, (p + x * step).to_array()))
        })
    };
    for (outer, inner) in RIM_SEAMS {
        let disc = post([0.0; 2], 15.0, [0.0, HIGH], outer);
        let bore = post([9.9, 0.0], 5.0, [-1.0, 7.0], inner);
        let b = cut(&cut(&disc, &bore), &small);
        let edges = rim(&b, top, z);
        assert_eq!(edges.len(), 3);
        let edge = |radius: f64| {
            let at_radius = |&&e: &&EdgeId| match b.edge(e).unwrap().shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    ..
                } => (c.radius().mm() - radius).abs() < 1e-9,
                _ => false,
            };
            *edges.iter().find(at_radius).unwrap()
        };
        let [a, h, k] = [15.0, 5.0, 2.0].map(edge);
        for proofs in BOTH {
            let case = format!("seams {outer}/{inner}, {proofs:?}");
            let alone = made_by(proofs, &b, &[k], ask).unwrap();
            sound(&case, &alone);
            let reference = section(&alone);
            assert_eq!(
                reference,
                [[Where::Outside, Where::On, Where::Inside]; 3],
                "{case}"
            );
            let check = |out: Result<Brep, InsertError>, what: &str| {
                let name = format!("{case}, {what}");
                let out = out.unwrap_or_else(|e| panic!("{name}: {e}"));
                sound(&name, &out);
                assert_eq!(section(&out), reference, "{name}");
                let sides = [-0.001, 0.001].map(|dz| classify(&out, (ridge + z * dz).to_array()));
                assert_eq!(sides, [Where::Inside, Where::Outside], "{name}");
                let got = vol(&out);
                assert!((got - want).abs() < 1e-5, "{name}: {got} {want}");
            };
            for order in [
                [a, h, k],
                [a, k, h],
                [k, a, h],
                [k, h, a],
                [h, k, a],
                [h, a, k],
            ] {
                check(made_by(proofs, &b, &order, ask), &format!("{order:?}"));
            }
            if (outer, inner) == (180.0, 0.0) {
                // Only one foot starts off the flat. Putting each pick in its own ask
                // must still keep the two crossing rounds together.
                let asks = [h, k, a].map(|e| scx_blend::BlendAsk {
                    edges: vec![e],
                    size: Size::Radius(mm(ask.size)),
                    section: Section::Circle,
                });
                check(asked(proofs, &b, &asks), "three asks");
            }
        }
    }
}

/// A crescent, a post less another moved by two: what its blends leave is no more than a line at
/// its middle, and a blend of just that size is refused, naming none, not built round a face of no width.
#[test]
fn a_crescent_used_up_at_its_middle_is_refused() {
    let post = |x: f64, z: f64, high: f64| {
        let f = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        with_cx(|cx| scx_make::cylinder(&f, mm(10.0), mm(high), cx).unwrap().body)
    };
    let b = cut(&post(0.0, 0.0, HIGH), &post(2.0, -1.0, HIGH + 2.0));
    let edges = rim(&b, Point3::new(0.0, 0.0, HIGH), Vec3::Z);
    assert_eq!(edges.len(), 2);
    for (round, proofs) in [true, false].into_iter().flat_map(|x| BOTH.map(|p| (x, p))) {
        let made = |size| made_by(proofs, &b, &edges, Blend { size, round });
        sound("crescent", &made(0.5).unwrap());
        let e = crate::sc::refused(made(1.0));
        let none = matches!(e, InsertError::TooLarge { fits: 0.0, .. });
        assert!(none, "round {round}, {proofs:?}: {e}");
    }
}

/// The lens with both its outlines blended, top and foot, in one ask: up to half the thickness, at
/// it and past it as with the top alone. The first of the two faces is judged with the arcs of the
/// other in hand.
#[test]
fn both_rims_of_a_lens_used_up() {
    let (sides, left) = lens(10.0, THICK);
    for (seam, proofs) in [(0.0, Proofs::Prove), (37.0, Proofs::Sample)] {
        let b = part(&Frame::WORLD, &sides, HIGH, seam);
        let mut edges = rim(&b, Point3::ORIGIN, Vec3::Z);
        edges.extend(rim(&b, Point3::new(0.0, 0.0, HIGH), Vec3::Z));
        assert_eq!(edges.len(), 4);
        for round in [true, false] {
            for (size, faces) in [(0.5, 8), (1.0, 6)] {
                let ask = Blend { size, round };
                let tag = format!("seam {seam}, {ask:?}");
                let got = made_by(proofs, &b, &edges, ask).unwrap_or_else(|e| panic!("{tag}: {e}"));
                sound(&tag, &got);
                assert_eq!(got.faces().len(), faces, "{tag}");
                let want = 2.0 * volume_of(&left, HIGH, ask) - HIGH * left(0.0);
                assert!(
                    rel(vol(&got), want) < 1e-7,
                    "{tag}: {} vs {want}",
                    vol(&got)
                );
            }
            let ask = Blend { size: 1.5, round };
            let fit = fits("both rims", made_by(proofs, &b, &edges, ask));
            assert!((fit - 1.0).abs() < 1e-12, "{ask:?}: {fit}");
        }
    }
}

/// A lens lower than twice its bound with both outlines blended: the sides are used up first, at
/// half the height, so no size past that builds, the top's own bound neither. At twice the bound
/// the two ridges stand on the last of the sides.
#[test]
fn both_rims_of_a_low_lens() {
    let (sides, left) = lens(10.0, THICK);
    for (high, proofs) in [(1.5, Proofs::Prove), (2.0, Proofs::Sample)] {
        let b = part(&Frame::WORLD, &sides, high, 0.0);
        let mut edges = rim(&b, Point3::ORIGIN, Vec3::Z);
        edges.extend(rim(&b, Point3::new(0.0, 0.0, high), Vec3::Z));
        assert_eq!(edges.len(), 4);
        for round in [true, false] {
            for size in [0.9, 1.0, 1.1] {
                if size <= 0.5 * high {
                    continue;
                }
                let ask = Blend { size, round };
                let fit = fits("both rims", made_by(proofs, &b, &edges, ask));
                assert!(fit <= 0.5 * high, "{high}: {ask:?}: {fit}");
            }
            let size = 0.5 * high - 0.05;
            let ask = Blend { size, round };
            let got = made_by(proofs, &b, &edges, ask).unwrap();
            let want = 2.0 * volume_of(&left, high, ask) - high * left(0.0);
            assert!(rel(vol(&got), want) < 1e-7, "{high}: {ask:?}");
        }
        if high < 2.0 {
            continue;
        }
        let ask = Blend {
            size: 1.0,
            round: false,
        };
        let got = made_by(proofs, &b, &edges, ask).unwrap();
        sound("two ridges", &got);
        let want = 2.0 * volume_of(&left, high, ask) - high * left(0.0);
        assert!(rel(vol(&got), want) < 1e-7);
    }
}

/// Two half posts of radius 1 on one flat wall, one ending up at 1 and the other, 6 beside it, down
/// at 0.2, held together by a frame behind the same wall: both ends used up by chamfers of half
/// their depth. On the wall they look away from one another 0.8 apart, less than two chamfers, but
/// neither stands over the other: both build.
#[test]
fn ends_beside_one_another_on_one_wall() {
    let half = |x: f64, low: f64, high: f64| {
        let f = Frame::new(Point3::new(x, 0.0, low), Vec3::Z, Vec3::X).unwrap();
        let sides = [Side::Post([0.0; 2], 1.0), Side::Half(-90.0, 0.0)];
        part(&f, &sides, high - low, 30.0)
    };
    let b = [
        half(6.0, 0.2, 8.0),
        block([0.0, 0.0, -7.0], [3.5, 0.5, 3.0]),
        block([2.5, 0.0, -7.0], [1.0, 0.5, 14.0]),
        block([2.5, 0.0, 4.0], [3.5, 0.5, 3.0]),
    ]
    .iter()
    .fold(half(0.0, -8.0, 1.0), |a, b| union(&a, b));
    let mut edges = rim(&b, Point3::new(0.0, 0.0, 1.0), Vec3::Z);
    assert_eq!(edges.len(), 2);
    edges.extend(rim(&b, Point3::new(0.0, 0.0, 0.2), Vec3::Z));
    assert_eq!(edges.len(), 4);
    let wall = |e: EdgeId| {
        b.edge(e)
            .unwrap()
            .fins()
            .map(|x| x.face)
            .collect::<Vec<_>>()
    };
    let shared = |i: usize, j: usize| wall(edges[i]).iter().any(|f| wall(edges[j]).contains(f));
    assert!((0..2).any(|i| (2..4).any(|j| shared(i, j))), "no one wall");
    // the half disc `w` in: a segment of the smaller circle
    let left = |w: f64| {
        let r = 1.0 - w;
        if w >= r {
            0.0
        } else {
            r * r * fmath::acos(w / r) - w * (r * r - w * w).sqrt()
        }
    };
    for proofs in BOTH {
        let ask = Blend {
            size: 0.5,
            round: false,
        };
        let got = made_by(proofs, &b, &edges, ask).unwrap();
        sound("both ends", &got);
        let gone = 2.0 * (left(0.0) - volume_of(left, 1.0, ask));
        assert!((vol(&b) - vol(&got) - gone).abs() < 1e-6, "{proofs:?}");
    }
}

/// Both cones meet first on the line of centres. Above it the two points in each
/// horizontal section must lie on the shared edge, even where a seam divides it.
fn check_chamfer_ridge(body: &Brep, d: f64, case: &str) {
    use scx_num::budget::{Budget, Stop};
    use scx_surface::Surface;

    let ridge: Vec<_> = body
        .edges()
        .filter_map(|edge| {
            let [a, b] = body.edge_face_pair(edge.id())?;
            if a == b
                || ![a, b]
                    .iter()
                    .all(|&id| matches!(body.face(id).unwrap().surface(), Surface::Cone(_)))
            {
                return None;
            }
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            Some((curve, interval))
        })
        .collect();
    let on_ridge = |p: Point3| {
        let gap = ridge
            .iter()
            .map(|(curve, interval)| {
                let inv = curve
                    .invert_within(p, Some(interval), &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                curve.foot_within(interval, p, inv).distance
            })
            .fold(f64::INFINITY, f64::min);
        assert!(gap < 1e-5, "{case}: ridge misses {p:?} by {gap}");
    };
    on_ridge(Point3::new(14.95, 0., 4.55));
    for w in [0.25, 0.5] {
        let (a, b) = (15. - w, 5. + w);
        let x = (a * a - b * b + d * d) / (2. * d);
        let y = (a * a - x * x).sqrt();
        for v in [-y, y] {
            on_ridge(Point3::new(x, v, 4.5 + w));
        }
    }
}

/// A sampled decision stays on the body even after a full check (research 105,
/// §5.2). Rebuild under Prove and require exactly the same geometry and topology,
/// down to each oriented use and its pcurve. The proof records differ by design.
fn same_chamfer_cut(sample: &Brep, proved: &Brep, case: &str) {
    let [a, b] = [sample, proved].map(|body| {
        let regions = body
            .regions()
            .map(|r| (r.id(), r.record()))
            .collect::<Vec<_>>();
        let shells = body
            .shells()
            .map(|s| (s.id(), s.record()))
            .collect::<Vec<_>>();
        let points = body
            .vertices()
            .map(|v| (v.id(), v.point()))
            .collect::<Vec<_>>();
        let edges = body
            .edges()
            .map(|e| (e.id(), e.ends(), e.shape()))
            .collect::<Vec<_>>();
        let faces = body
            .faces()
            .map(|f| {
                let loops = f
                    .loops()
                    .map(|l| {
                        l.uses()
                            .map(|u| (u.edge().id(), u.sense(), &u.record().geom))
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                (f.id(), f.record().sides, f.surface(), loops)
            })
            .collect::<Vec<_>>();
        (regions, shells, points, edges, faces)
    });
    assert_eq!(a, b, "{case}");
}

/// #649. With two 0.5 mm chamfers the section at height 4.5 + w is the disc of
/// radius 15-w less its overlap with the bore of radius 5+w. Subtracting the whole
/// bore past w = 0.05 would count the crossing twice.
#[test]
fn the_two_chamfers_on_an_eccentric_bore_meet_on_the_same_ridge_at_every_seam() {
    let d = 9.9;
    let ask = Blend {
        size: 0.5,
        round: false,
    };
    let area = |w: f64| {
        let a = 15. - w;
        0.5 * TAU * a * a - lens_of([a, 5. + w], d)
    };
    let want = volume_of(area, HIGH, ask);
    assert!((want - 3_126.694_245_189).abs() < 1e-6, "{want}");
    let cylinder = |x, z, r, h, direction| {
        let frame = Frame::new(Point3::new(x, 0., z), Vec3::Z, direction).unwrap();
        with_cx(|cx| scx_make::cylinder(&frame, mm(r), mm(h), cx).unwrap().body)
    };
    let (s, c) = fmath::sin_cos(37_f64.to_radians());
    let (x, y, skew) = (Vec3::X, Vec3::Y, Vec3::new(c, s, 0.));
    // The seven original seam pairs, outer first, with exact axial directions.
    for (outer, inner) in [
        (-x, -x),
        (-x, x),
        (x, -x),
        (x, x),
        (skew, skew),
        (y, y),
        (x, y),
    ] {
        let b = cut(
            &cylinder(0., 0., 15., 5., outer),
            &cylinder(d, -1., 5., 7., inner),
        );
        let edges = rim(&b, Point3::new(0., 0., HIGH), Vec3::Z);
        assert_eq!(edges.len(), 2);
        let [sample, proved] = BOTH.map(|proofs| {
            let case = format!("chamfers, seams {outer:?}/{inner:?}, {proofs:?}");
            let out = made_by(proofs, &b, &edges, ask).unwrap_or_else(|e| panic!("{case}: {e}"));
            // Check even the Sample result under Prove.
            let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full).unwrap());
            assert_eq!(report.class, scx_check::Class::Solid, "{case}");
            assert!(
                report.is_clean() && !report.ran_short(),
                "{case}: {report:?}"
            );
            if proofs == Proofs::Sample {
                // Every unchecked entry must be an actual sampled decision.
                assert_eq!(report.unchecked, scx_brep::op::decided(&out), "{case}");
            } else {
                assert!(report.is_proved(), "{case}: {report:?}");
            }
            let solids = out.regions().filter(|r| r.is_solid()).count();
            assert_eq!(solids, 1, "{case}");
            let got = vol(&out);
            assert!((got - want).abs() < 1e-5, "{case}: {got} vs {want}");
            check_chamfer_ridge(&out, d, &case);
            out
        });
        same_chamfer_cut(&sample, &proved, &format!("seams {outer:?}/{inner:?}"));
    }
}

/// The same on a wall between one chamfer and two, where both rails cross on the flat, and on one as
/// thick as a chamfer. It was refused there while a thinner wall and one past two chamfers built.
#[test]
fn two_chamfers_that_cross_on_the_flat_meet_in_a_ridge() {
    let ask = Blend {
        size: 0.5,
        round: false,
    };
    for d in [9.05, 9.4, 9.49, 9.5] {
        let area = |w: f64| {
            let a = 15. - w;
            0.5 * TAU * a * a - lens_of([a, 5. + w], d)
        };
        let want = volume_of(area, HIGH, ask);
        for (outer, inner) in RIM_SEAMS {
            let b = bored_disc(d, outer, inner);
            let edges = rim(&b, Point3::new(0., 0., HIGH), Vec3::Z);
            assert_eq!(edges.len(), 2);
            for proofs in BOTH {
                let case = format!("offset {d}, seams {outer}/{inner}, {proofs:?}");
                let out =
                    made_by(proofs, &b, &edges, ask).unwrap_or_else(|e| panic!("{case}: {e}"));
                sound(&case, &out);
                let got = vol(&out);
                assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
            }
        }
    }
}

/// Two rims' chamfers the trim cannot cut are refused with the size at which their bands meet, half
/// the narrow place: over a bore 0.3 deep, whose floor lies above the chamfer's foot, and beside a third
/// hole 0.1 from the disc's rim at the wide end that the disc's chamfer runs over. The second is built
/// where the seams let the trim do it, and then it takes what it should (the volume by quadrature
/// over slices, outside the kernel).
#[test]
fn two_rim_chamfers_the_trim_does_not_cut_name_where_their_bands_meet() {
    let ask = Blend {
        size: 0.5,
        round: false,
    };
    let post = |[x, r]: [f64; 2], [low, high]: [f64; 2], seam: f64| {
        let f = Frame::new(Point3::new(0., 0., low), Vec3::Z, Vec3::X).unwrap();
        part(&f, &[Side::Post([x, 0.], r)], high - low, seam)
    };
    let shallow = cut(
        &post([0., 15.], [0., HIGH], 180.),
        &post([9.9, 5.], [HIGH - 0.3, 6.], 0.),
    );
    let holed = |outer: f64, inner: f64| {
        cut(
            &bored_disc(9.9, outer, inner),
            &post([-12.9, 2.], [-1., 6.], 20.),
        )
    };
    let mut named = 0;
    for (tag, b, want) in [
        ("shallow", shallow, None),
        ("holed, 0/0", holed(0., 0.), Some(3_063.975_240)),
        ("holed, 180/0", holed(180., 0.), Some(3_063.975_240)),
    ] {
        let rims: Vec<EdgeId> = rim(&b, Point3::new(0., 0., HIGH), Vec3::Z)
            .into_iter()
            .filter(|&e| match b.edge(e).unwrap().shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    ..
                } => c.radius().mm() > 3.,
                _ => false,
            })
            .collect();
        assert_eq!(rims.len(), 2, "{tag}");
        for proofs in BOTH {
            match (made_by(proofs, &b, &rims, ask), want) {
                (Ok(out), Some(want)) => {
                    sound(tag, &out);
                    let got = vol(&out);
                    assert!((got - want).abs() < 1e-5, "{tag}, {proofs:?}: {got} {want}");
                }
                (r, _) => {
                    let size = fits(tag, r);
                    assert!((size - 0.05).abs() < 1e-6, "{tag}, {proofs:?}: {size}");
                    named += 1;
                }
            }
        }
    }
    assert!(named >= 2, "{named}");
}
