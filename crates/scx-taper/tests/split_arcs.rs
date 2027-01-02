// Written for solidcorex. Apache-2.0.
//! Tapers of outlines whose arcs are drawn in pieces, the joints between them out by less than the
//! resolution: a drawing's coordinates rounded to a few decimals. The walls of the pieces are then
//! almost one cone. Each body is held to the integral of its exact section, worked here from the
//! outline as it was meant.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_taper::{Corner, Span, Taper, TaperError, extrude};

type P = [f64; 2];
/// An outline by the number of its round's pieces.
type Outline = fn(u32, Off) -> Vec<Segment>;

/// What is out in the drawing, and by how much.
#[derive(Debug, Clone, Copy)]
enum Off {
    /// The centre of every piece of the arc, along x or y.
    Centre(P),
    /// The centre of its first piece alone.
    First(P),
    /// The first joint between two pieces.
    Joint(P),
    /// The arc's start, which a side shares.
    Start(P),
    /// The arc's end, which a side shares.
    End(P),
}

fn moved(p: P, by: P) -> P {
    [p[0] + by[0], p[1] + by[1]]
}

/// The arc about `c` of radius `r` from the angle `from` to `to`, in `n` pieces, with `off`;
/// and its ends as drawn.
fn arc(c: P, r: f64, [from, to]: [f64; 2], n: u32, off: Off) -> (Vec<Segment>, [P; 2]) {
    let mut at: Vec<P> = (0..=n)
        .map(|i| {
            let t = from + (to - from) * f64::from(i) / f64::from(n);
            [c[0] + r * fmath::cos(t), c[1] + r * fmath::sin(t)]
        })
        .collect();
    let last = at.len() - 1;
    let mut centres = vec![c; last];
    match off {
        Off::Centre(by) => centres.iter_mut().for_each(|c| *c = moved(*c, by)),
        Off::First(by) => centres[0] = moved(centres[0], by),
        Off::Joint(by) => at[1] = moved(at[1], by),
        Off::Start(by) => at[0] = moved(at[0], by),
        Off::End(by) => at[last] = moved(at[last], by),
    }
    let sense = if to > from {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let segs = centres
        .iter()
        .zip(at.windows(2))
        .map(|(c, w)| Segment::arc(point(*c), point(w[0]), point(w[1]), sense));
    (segs.collect(), [at[0], at[last]])
}

fn point([x, y]: P) -> Point2 {
    Point2::new(x, y)
}

fn chain(out: &mut Vec<Segment>, through: &[P]) {
    out.extend(
        through
            .windows(2)
            .map(|w| Segment::line(point(w[0]), point(w[1]))),
    );
}

/// A plate 20 x 20 with a slot from x = 5.5 to 8.5, open at the top, that ends in a round of
/// radius 2.5 about (7, 10).
fn keyhole(n: u32, off: Off) -> Vec<Segment> {
    let a = fmath::atan2(2.0, 1.5);
    let (round, [s, e]) = arc([7.0, 10.0], 2.5, [a, -PI - a], n, off);
    let mut out = Vec::new();
    chain(
        &mut out,
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [8.5, 20.0], s],
    );
    out.extend(round);
    chain(&mut out, &[e, [5.5, 20.0], [0.0, 20.0], [0.0, 0.0]]);
    out
}

/// A bar 20 x 10 with two posts on it, 8 wide with round tops about (5, 15) and (15, 15); the
/// right one's round in `n` pieces, with `off`.
fn posts(n: u32, off: Off) -> Vec<Segment> {
    let (right, [rs, re]) = arc([15.0, 15.0], 4.0, [0.0, PI], n, off);
    let (left, [ls, le]) = arc([5.0, 15.0], 4.0, [0.0, PI], 2, Off::Centre([0.0; 2]));
    let mut out = Vec::new();
    chain(
        &mut out,
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [19.0, 10.0], rs],
    );
    out.extend(right);
    chain(&mut out, &[re, [11.0, 10.0], [9.0, 10.0], ls]);
    out.extend(left);
    chain(&mut out, &[le, [1.0, 10.0], [0.0, 10.0], [0.0, 0.0]]);
    out
}

/// `segs` turned by `degrees` about the origin and moved by `by`.
fn placed(segs: &[Segment], degrees: f64, by: P) -> Vec<Segment> {
    let (s, c) = (
        fmath::sin(degrees.to_radians()),
        fmath::cos(degrees.to_radians()),
    );
    let q = |p: Point2| Point2::new(c * p.x - s * p.y + by[0], s * p.x + c * p.y + by[1]);
    segs.iter()
        .map(|g| match *g {
            Segment::Line { start, end } => Segment::line(q(start), q(end)),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Segment::arc(q(centre), q(start), q(end), sense),
            ref other => panic!("{other:?}"),
        })
        .collect()
}

fn raised(
    outer: Vec<Segment>,
    height: f64,
    degrees: f64,
    proofs: Proofs,
) -> Result<Brep, TaperError> {
    raised_with(outer, Vec::new(), height, degrees, proofs)
}

fn raised_with(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    height: f64,
    degrees: f64,
    proofs: Proofs,
) -> Result<Brep, TaperError> {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let span = Span::new(Length::ZERO, Length::from_mm(height));
    let taper = Taper::new(degrees.to_radians(), Corner::Extend);
    extrude(&region, &frame, span, taper, &mut cx).map(|made| made.body)
}

/// `body` has nothing found and nothing open in the full check, and `want` for its volume within
/// what a joint `off` out can move its walls (none has 2000 mm² of them) and `1e-7` of it.
fn right(body: &Brep, want: f64, off: f64, what: &str) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let full = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(
        full.is_clean() && full.class == Class::Solid,
        "{what}: {full:?}"
    );
    let got = volume_of(body);
    assert!(
        (got - want).abs() <= 2000.0 * off + 1e-7 * want,
        "{what}: {got} for {want}"
    );
}

fn volume_of(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    mass(body, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume
}

/// `∫ f` over `[lo, hi]` by the midpoint rule on `x = lo + (hi - lo) (3 t^2 - 2 t^3)`, whose steps
/// close up at both ends, where the sections have their kinks.
fn integral(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 4000;
    (0..N)
        .map(|i| {
            let t = (f64::from(i) + 0.5) / f64::from(N);
            f(lo + (hi - lo) * t * t * (3.0 - 2.0 * t)) * 6.0 * t * (1.0 - t)
        })
        .sum::<f64>()
        * (hi - lo)
        / f64::from(N)
}

/// `∫ sqrt(r^2 - x^2)` from 0 to `x`, held to the circle.
fn cap(r: f64, x: f64) -> f64 {
    let x = x.clamp(-r, r);
    0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * fmath::asin(x / r))
}

/// The keyhole plate's section with its walls moved in by `d`: the square less the slot and the
/// round, each cut at the square's left side.
fn keyhole_section(d: f64) -> f64 {
    let (r, w) = (2.5 + d, 1.5 + d);
    let side = 20.0 - 2.0 * d;
    let left = (d - 7.0).max(-r);
    let slot_left = (d - 7.0).max(-w);
    // below the round's middle all of it; above, beside the slot; the slot itself
    let below = cap(r, r) - cap(r, left);
    let beside = (cap(r, r) - cap(r, w)) + (cap(r, slot_left) - cap(r, left));
    side * side - below - beside - (w - slot_left) * (10.0 - d)
}

/// The bar and posts' section with its walls moved out by `d`, each post up to the middle.
fn posts_section(d: f64) -> f64 {
    let r = 4.0 + d;
    let inner = r.min(5.0);
    let post = (r + inner) * (5.0 - d) + cap(r, r) + cap(r, inner);
    (20.0 + 2.0 * d) * (10.0 + 2.0 * d) + 2.0 * post
}

/// The volume over `height` at 30 degrees, the section's kink where the walls have moved `kink`.
fn volume(height: f64, kink: f64, section: impl Fn(f64) -> f64) -> f64 {
    let t = fmath::tan(PI / 6.0);
    let at = (kink / t).min(height);
    integral(0.0, at, |h| section(h * t)) + integral(at, height, |h| section(h * t))
}

const OUT: [f64; 7] = [1e-12, 1e-10, 5e-10, 1e-8, 1e-7, 1e-6, 4e-6];

/// Every way the drawing is out by `e` on either side.
fn ways(e: f64) -> Vec<Off> {
    let mut out = Vec::new();
    for e in [e, -e] {
        out.extend([
            Off::Centre([e, 0.0]),
            Off::Centre([0.0, e]),
            Off::First([e, 0.0]),
            Off::First([0.0, e]),
            Off::Joint([e, 0.0]),
            Off::Joint([0.0, e]),
            Off::Start([e, 0.0]),
            Off::End([0.0, e]),
        ]);
    }
    out
}

/// The section's areas have the volumes they were compared with apart from this file.
#[test]
fn the_integrals_have_the_volumes_worked_apart() {
    let v = volume(4.0, 2.25, keyhole_section);
    assert!((v - 974.1917).abs() < 1e-4, "{v}");
    // as drawn: the plate less the slot down to y = 12 and the disc below there
    let above = 6.25 * fmath::asin(0.6) - 3.0;
    let drawn = 400.0 - 3.0 * 8.0 - (6.25 * PI - above);
    assert!((keyhole_section(0.0) - drawn).abs() < 1e-9);
}

/// The round's wall reaches the plate's side at 3.8971: one height below it and one above. The
/// body has the faces of the one drawn exactly, whatever the joints are out by.
#[test]
fn a_keyhole_in_pieces_narrows_past_its_side() {
    for height in [3.0, 4.0] {
        let want = volume(height, 2.25, keyhole_section);
        for pieces in [2, 3] {
            let whole = raised(
                keyhole(pieces, Off::Centre([0.0; 2])),
                height,
                30.0,
                Proofs::Prove,
            )
            .unwrap();
            right(&whole, want, 0.0, "drawn exactly");
            for e in OUT {
                for off in ways(e) {
                    let what = format!("{height} high, {pieces} pieces, {off:?}");
                    let body = raised(keyhole(pieces, off), height, 30.0, Proofs::Prove)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    // arcs further apart than half the resolution keep a wall each past the side
                    if e < 2e-6 {
                        assert_eq!(body.faces().len(), whole.faces().len(), "{what}");
                    }
                    right(&body, want, e, &what);
                }
            }
        }
    }
}

/// Two round-topped posts widen into each other at 1.7321: rounds that bulge, in pieces, each
/// running into a straight side.
#[test]
fn posts_in_pieces_widen_into_each_other() {
    for height in [1.0, 3.0] {
        let want = volume(height, 1.0, posts_section);
        for pieces in [2, 3] {
            for e in OUT {
                for off in ways(e) {
                    let what = format!("{height} high, {pieces} pieces, {off:?}");
                    let body = raised(posts(pieces, off), height, -30.0, Proofs::Prove)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    right(&body, want, e, &what);
                }
            }
        }
    }
}

/// The same turned, far from the origin, upside down and sampled.
#[test]
fn a_keyhole_in_pieces_is_one_anywhere() {
    let want = volume(4.0, 2.25, keyhole_section);
    for e in [5e-10, 1e-7, 1e-6] {
        for off in ways(e) {
            let far = placed(&keyhole(2, off), 37.0, [10_000.0, -10_000.0]);
            for (height, proofs) in [(4.0, Proofs::Prove), (-4.0, Proofs::Sample)] {
                let what = format!("{height}, {off:?}");
                let body = raised(far.clone(), height, 30.0, proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                // the coordinates' own rounding at 14 000 from the origin
                right(&body, want, e + 1e-8, &what);
            }
        }
    }
}

/// Up to the resolution itself the pieces are drafted as arcs of one circle, which the sides
/// touch where they did: the body has the faces of the one drawn exactly.
#[test]
fn pieces_out_by_up_to_the_resolution_are_one_round() {
    let exact = Off::Centre([0.0; 2]);
    let shapes: [(Outline, f64, f64, f64); 2] = [
        (keyhole, 4.0, 30.0, volume(4.0, 2.25, keyhole_section)),
        (posts, 3.0, -30.0, volume(3.0, 1.0, posts_section)),
    ];
    for (drawn, height, degrees, want) in shapes {
        for pieces in [2, 3] {
            let whole = raised(drawn(pieces, exact), height, degrees, Proofs::Prove).unwrap();
            for e in [5.1e-6, 7e-6, 8.4e-6, 9.9e-6] {
                for off in ways(e) {
                    let what = format!("{degrees} degrees, {pieces} pieces, {off:?}");
                    let outline = drawn(pieces, off);
                    // an arc whose own ends are that far from one circle is no arc
                    if Region::new(
                        outline.clone(),
                        Vec::new(),
                        Document::default().resolution(),
                    )
                    .is_err()
                    {
                        assert!(matches!(off, Off::Centre(_) | Off::First(_)), "{what}");
                        continue;
                    }
                    let body = raised(outline, height, degrees, Proofs::Prove)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_eq!(body.faces().len(), whole.faces().len(), "{what}");
                    right(&body, want, e, &what);
                }
            }
        }
    }
}

/// A plate 20 x 15 with a slot 0.8 wide from x = 1.6 to 2.4, open at the top, that ends in a half
/// circle about (2, 6).
fn slotted(n: u32, off: Off) -> Vec<Segment> {
    let (round, [s, e]) = arc([2.0, 6.0], 0.4, [0.0, -PI], n, off);
    let mut out = Vec::new();
    chain(
        &mut out,
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 15.0], [2.4, 15.0], s],
    );
    out.extend(round);
    chain(&mut out, &[e, [1.6, 15.0], [0.0, 15.0], [0.0, 0.0]]);
    out
}

/// The slotted plate's section with its walls moved in by `d`, the slot and its round cut at the
/// plate's left side.
fn slotted_section(d: f64) -> f64 {
    let r = 0.4 + d;
    let left = (d - 2.0).max(-r);
    (20.0 - 2.0 * d) * (15.0 - 2.0 * d) - (r - left) * (9.0 - d) - (cap(r, r) - cap(r, left))
}

/// Three arcs of a half disc of 10 whose joints are within the resolution of one circle, while one
/// of them runs further out just inside its end: they are not read as one circle.
#[test]
fn arcs_further_out_than_their_ends_draft_as_drawn() {
    let s = 10.0 * core::f64::consts::FRAC_1_SQRT_2;
    let at = [[10.0, 0.0], [s, s], [0.0, 10.0], [-10.0, 0.0]].map(|[x, y]| Point2::new(x, y));
    let about = [[4e-6, -7e-6], [10e-6, -9e-6], [2e-6, -10e-6]];
    let mut drawn: Vec<Segment> = about
        .iter()
        .zip(at.windows(2))
        .map(|(c, w)| Segment::arc(Point2::new(c[0], c[1]), w[0], w[1], Sense::Forward))
        .collect();
    drawn.push(Segment::line(at[3], at[0]));
    for (degrees, height) in [(30.0, 2.0), (-30.0, 2.0), (1.0, 2.0)] {
        let t = fmath::tan(f64::to_radians(degrees));
        // the disc's radius and its flat side both move in
        let want = integral(0.0, height, |h| {
            let (d, r) = (h * t, 10.0 - h * t);
            2.0 * (cap(r, r) - cap(r, d))
        });
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{degrees} degrees, {proofs:?}");
            let body = raised(drawn.clone(), height, degrees, proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            right(&body, want, 1e-5, &what);
        }
    }
}

/// A plate 20 x 15 with a slot 6 wide from its top that ends in a half circle about (5, 6).
fn wide_slot(n: u32, off: Off) -> Vec<Segment> {
    let (round, [s, e]) = arc([5.0, 6.0], 3.0, [0.0, -PI], n, off);
    let mut out = Vec::new();
    chain(
        &mut out,
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 15.0], [8.0, 15.0], s],
    );
    out.extend(round);
    chain(&mut out, &[e, [2.0, 15.0], [0.0, 15.0], [0.0, 0.0]]);
    out
}

/// The wide slot's section with its walls moved in by `d`, the slot cut at the plate's left side
/// and its round at the lower side too.
fn wide_slot_section(d: f64) -> f64 {
    let (r, deep) = (3.0 + d, 6.0 - d);
    let left = (d - 5.0).max(-r);
    let under = if deep < r {
        r * r * fmath::acos(deep / r) - deep * (r * r - deep * deep).sqrt()
    } else {
        0.0
    };
    let slot = (r - left) * (9.0 - d) + cap(r, r) - cap(r, left) - under;
    (20.0 - 2.0 * d) * (15.0 - 2.0 * d) - slot
}

/// The slot's left side ends a little more than the resolution past where the round touches it.
/// Nothing is read as another circle there, and the slot builds through both its meetings.
#[test]
fn a_side_just_past_the_touch_keeps_its_slot() {
    let t = fmath::tan(f64::to_radians(30.0));
    // the slot reaches the left side where the walls have moved 1, the lower one at 1.5
    let want = integral(0.0, 1.0 / t, |h| wide_slot_section(h * t))
        + integral(1.0 / t, 1.5 / t, |h| wide_slot_section(h * t))
        + integral(1.5 / t, 3.0, |h| wide_slot_section(h * t));
    for pieces in [1, 2, 3] {
        for e in [1.000_01e-5, 1.1e-5, 1.2e-5] {
            let mut drawn = wide_slot(pieces, Off::Centre([0.0; 2]));
            let last = 3 + pieces as usize;
            let b = Point2::new(2.0, 6.0 + e);
            let Segment::Arc {
                centre,
                start,
                sense,
                ..
            } = drawn[last]
            else {
                panic!("an arc");
            };
            drawn[last] = Segment::arc(centre, start, b, sense);
            drawn[last + 1] = Segment::line(b, Point2::new(2.0, 15.0));
            let what = format!("{pieces} pieces, {e}");
            let body =
                raised(drawn, 3.0, 30.0, Proofs::Prove).unwrap_or_else(|e| panic!("{what}: {e}"));
            right(&body, want, e, &what);
        }
    }
}

/// At a small draft the walls of arcs a few millionths off one circle cross far along them
/// (#4693): the volume was right and the full check found faces that cross.
#[test]
fn a_thin_slot_in_halves_is_sound_at_any_draft() {
    for (degrees, height, off) in [
        (1.0, 132.305499, Off::Start([3e-6, 0.0])),
        (1.0, 132.305499, Off::Start([4.9e-6, 0.0])),
        (1.0, 132.305499, Off::Centre([0.0, 6e-6])),
        (5.0, 26.396575, Off::Centre([0.0, 8e-6])),
        // the side goes on along the round and comes to where its two halves meet (#4462)
        (30.0, 4.0, Off::Joint([0.0, -8.3886e-6])),
        (30.0, 4.0, Off::Joint([0.0, 8.3886e-6])),
    ] {
        // the round's wall reaches the side where the walls have moved 0.8
        let t = fmath::tan(f64::to_radians(degrees));
        let at = 0.8 / t;
        let want = integral(0.0, at, |h| slotted_section(h * t))
            + integral(at, height, |h| slotted_section(h * t));
        let what = format!("{degrees} degrees, {off:?}");
        let here = slotted(2, off);
        let far = placed(&here, 37.0, [10_000.0, -10_000.0]);
        for (outline, proofs) in [
            (here.clone(), Proofs::Prove),
            (here, Proofs::Sample),
            (far, Proofs::Prove),
        ] {
            let body =
                raised(outline, height, degrees, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            right(&body, want, 1e-5, &what);
        }
    }
}

/// A round hole in two halves reaches the plate's side at the joint between them. With one half's
/// centre out by nearly half the resolution its walls cross the side anew just above each meeting,
/// without end: the taper must stop there, with the right body or a refusal.
#[test]
fn a_hole_whose_joint_meets_the_side_comes_to_an_end() {
    // the disc grows past the left side, and then past the top
    let section = |d: f64| {
        let r = 2.0 + d;
        let past = |x: f64| 2.0 * (cap(r, r) - cap(r, x));
        (20.0 - 2.0 * d) * (12.0 - 2.0 * d) - PI * r * r + past(5.0 - d) + past(5.5 - d)
    };
    let t = fmath::tan(PI / 6.0);
    let part = |lo: f64, hi: f64| integral(lo, hi, |h| section(h * t));
    let want = part(0.0, 1.5 / t) + part(1.5 / t, 1.75 / t) + part(1.75 / t, 3.5);
    let (left, right_end) = (point([3.0, 6.5]), point([7.0, 6.5]));
    for e in [2e-6, 4.194304e-6, 5e-6, -2e-6, -4.194304e-6, -5e-6] {
        let mut plate = Vec::new();
        let corners = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 12.0],
            [0.0, 12.0],
            [0.0, 0.0],
        ];
        chain(&mut plate, &corners);
        let hole = vec![
            Segment::arc(point([5.0 + e, 6.5]), right_end, left, Sense::Reversed),
            Segment::arc(point([5.0, 6.5]), left, right_end, Sense::Reversed),
        ];
        if let Ok(body) = raised_with(plate, vec![hole], 3.5, 30.0, Proofs::Prove) {
            right(&body, want, e.abs(), &format!("{e}"));
        }
    }
}

/// A taper with too small a grant ends as exhausted, whatever the grant, and one that is stopped
/// as cancelled; the grant it reports is enough.
#[test]
fn a_short_grant_or_a_stop_ends_the_taper() {
    let doc = Document::default();
    let region = Region::new(
        keyhole(2, Off::Joint([5e-10, 0.0])),
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let run = |grant: u64, stop: &Stop| {
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let span = Span::new(Length::ZERO, Length::from_mm(4.0));
        let taper = Taper::new(PI / 6.0, Corner::Extend);
        let made = extrude(&region, &frame, span, taper, &mut cx);
        (made.map(|_| ()).map_err(|e| e.kind()), scratch.charged())
    };
    let go = Stop::new();
    let (made, used) = run(u64::MAX, &go);
    assert_eq!(made, Ok(()));
    assert_eq!(run(used, &go), (Ok(()), used));
    for grant in (0..used).step_by(7).chain([used - 1]) {
        assert_eq!(
            run(grant, &go).0,
            Err(ErrorKind::Exhausted),
            "{grant} of {used}"
        );
    }
    go.set();
    assert_eq!(run(used, &go).0, Err(ErrorKind::Cancelled));
}

/// A joint far out of the resolution is a corner still. The second piece's centre stands a
/// hundredth further along its chord's bisector, so the pieces turn by some 0.004 at their joint:
/// the edge between their cones follows the two, no straight line.
#[test]
fn a_joint_well_out_is_still_a_corner() {
    let seams = |out: f64| {
        let [s, m, e] = [[9.5, 10.0], [7.0, 7.5], [4.5, 10.0]];
        let mut plate = Vec::new();
        chain(
            &mut plate,
            &[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [9.5, 20.0], s],
        );
        for (c, a, b) in [([7.0, 10.0], s, m), ([7.0 + out, 10.0 + out], m, e)] {
            plate.push(Segment::arc(point(c), point(a), point(b), Sense::Reversed));
        }
        chain(&mut plate, &[e, [4.5, 20.0], [0.0, 20.0], [0.0, 0.0]]);
        let body = raised(plate, 2.0, 30.0, Proofs::Prove).unwrap();
        right(&body, volume_of(&body), 0.0, "a corner");
        let cone = |f| matches!(body.face(f).unwrap().surface(), Surface::Cone(_));
        let between = body
            .edges()
            .filter(|edge| edge.fins().all(|f| cone(f.face)))
            .map(|edge| {
                let EdgeShape::Curve { curve, .. } = edge.shape() else {
                    panic!("{:?}", edge.id());
                };
                matches!(curve, Curve::Line(_))
            });
        between.collect::<Vec<_>>()
    };
    assert_eq!(seams(0.0), [true]);
    assert_eq!(seams(1e-6), [true]);
    assert_eq!(seams(0.01), [false]);
}

/// Half a round of 10 on a box, in two arcs of one stored circle, their outer ends `e` outside it
/// and the joint between them `e` inside, with a hole of 1 near its foot: past the height where
/// the hole opens into the foot it builds, whether the two are one wall there or two, from every
/// start of the outline and with the ends out either way.
#[test]
fn a_half_round_with_an_uneven_joint_goes_on_past_its_hole() {
    // the walls in by `d`: half a disc and a box, less the hole's part above the foot
    let section = |d: f64| {
        let (r, hole) = (10.0 - d, 1.0 + d);
        2.0 * r * r + 0.5 * PI * r * r - 0.5 * PI * hole * hole - 2.0 * cap(hole, 3.0 - d)
    };
    let (height, want) = (2.5, volume(2.5, 1.0, section));
    for e in [0.0, 2.4e-6, 2.6e-6, 4e-6, 4.9e-6] {
        for e in [e, -e] {
            let x = 10.0 + e;
            let (c, top) = (point([0.0, 0.0]), point([0.0, 10.0 - e]));
            let mut outer = vec![
                Segment::arc(c, point([x, 0.0]), top, Sense::Forward),
                Segment::arc(c, top, point([-x, 0.0]), Sense::Forward),
            ];
            chain(&mut outer, &[[-x, 0.0], [-x, -10.0], [x, -10.0], [x, 0.0]]);
            for start in 0..outer.len() {
                let mut outer = outer.clone();
                outer.rotate_left(start);
                let hole = vec![Segment::circle(point([0.0, -7.0]), 1.0, Sense::Reversed)];
                let what = format!("{e} from {start}");
                let made = raised_with(outer, vec![hole], height, 30.0, Proofs::Prove)
                    .unwrap_or_else(|why| panic!("{what}: {why}"));
                right(&made, want, e.abs(), &what);
            }
        }
    }
}
