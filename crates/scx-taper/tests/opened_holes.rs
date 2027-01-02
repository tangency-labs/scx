// Written for solidcorex. Apache-2.0.
//! Tapered extrusions whose hole or slot reaches the side, a corner or another hole on the way
//! up and opens there (PF11987, #2718), and outlines drawn touching in a point, tapered either
//! way. Every volume is the integral of the section's area, written out here for each shape;
//! none is read off a body.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Class, Finding, Scope, Undecided};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_taper::{Corner, Span, Taper, TaperError, TaperFaces, TaperUnsupported, extrude};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

/// The rectangle from the origin to `(w, h)`.
fn rect(w: f64, h: f64) -> Vec<Segment> {
    polygon(&[p(0.0, 0.0), p(w, 0.0), p(w, h), p(0.0, h)])
}

/// A round hole seamed at `deg` degrees.
fn round(x: f64, y: f64, r: f64, deg: f64) -> Vec<Segment> {
    let seam = UnitVec2::from_angle(deg.to_radians()).unwrap();
    vec![Segment::circle_from(p(x, y), r, seam, Sense::Reversed)]
}

/// A slot along x between the centres `x0` and `x1`.
fn slot(x0: f64, x1: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![
        Segment::line(p(x1, y - r), p(x0, y - r)),
        Segment::arc(p(x0, y), p(x0, y - r), p(x0, y + r), Sense::Reversed),
        Segment::line(p(x0, y + r), p(x1, y + r)),
        Segment::arc(p(x1, y), p(x1, y + r), p(x1, y - r), Sense::Reversed),
    ]
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

fn plain() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// `region` extruded to `h`, each wall moving by `t` a millimetre.
fn taper(r: &Region, frame: &Frame, h: f64, t: f64) -> Result<(Brep, TaperFaces), TaperError> {
    extrude(
        r,
        frame,
        Span::new(Length::ZERO, Length::from_mm(h)),
        Taper::new(fmath::atan(t), Corner::Extend),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map(|m| (m.body, m.faces))
}

/// The body's `(faces, edges, vertices)`, once the full check finds nothing in either mode and
/// its volume is `want`.
fn sound(b: &Brep, about: Point3, want: f64, tag: &str) -> (usize, usize, usize) {
    sound_within(b, about, want, 1e-9 * want, 0, tag)
}

/// [`sound`] with the volume within `off`, and `touches` vertices at which the body touches
/// itself alone, all the check finds.
fn sound_within(
    b: &Brep,
    about: Point3,
    want: f64,
    off: f64,
    touches: usize,
    tag: &str,
) -> (usize, usize, usize) {
    sound_beside(b, about, want, off, [touches, 0], tag)
}

/// [`sound_within`] of a body with `near` pairs of edges of two loops of a flat nearer than the resolution, each
/// named by the check as a doubt.
fn sound_beside(
    b: &Brep,
    about: Point3,
    want: f64,
    off: f64,
    [touches, near]: [usize; 2],
    tag: &str,
) -> (usize, usize, usize) {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let r = scx_check::check(b, &mut cx, Scope::Full).unwrap();
        let touch = |f: &Finding| matches!(f, Finding::VertexNotManifold { pieces: 2, .. });
        assert!(
            r.class == Class::Solid
                && r.undecided.len() == near
                && r.undecided
                    .iter()
                    .all(|u| matches!(u, Undecided::LoopContact { .. })),
            "{tag}: {r:?}"
        );
        assert!(
            r.list.len() == touches && r.list.iter().all(touch),
            "{tag}: {r:?}"
        );
        assert!(touches + near > 0 || r.is_clean(), "{tag}: {r:?}");
    }
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(about);
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = mass(b, &spec, &mut scratch, &mut budget, &Stop::new());
    let got = got.unwrap().volume;
    assert!((got - want).abs() <= off, "{tag}: {got}, not {want}");
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

/// `f` integrated from 0 to `h`, over the pieces between the heights `at` where it stops being
/// smooth: 64 panels of the 5-point Gauss rule each, with `z = a + u^2` for what starts there
/// as a power of `sqrt(z - a)`.
fn integral(h: f64, at: &[f64], f: impl Fn(f64) -> f64) -> f64 {
    let x = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664_0];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let mut ends: Vec<f64> = at.iter().copied().filter(|&z| z > 0.0 && z < h).collect();
    ends.extend([0.0, h]);
    ends.sort_by(f64::total_cmp);
    let mut sum = 0.0;
    for e in ends.windows(2) {
        let du = (e[1] - e[0]).sqrt() / 64.0;
        for i in 0..64 {
            let m = (f64::from(i) + 0.5) * du;
            for k in 0..3 {
                for s in [-1.0, 1.0] {
                    let u = m + s * 0.5 * du * x[k];
                    let half = if k == 0 { 0.5 } else { 1.0 };
                    sum += half * w[k] * 0.5 * du * f(e[0] + u * u) * 2.0 * u;
                }
            }
        }
    }
    sum
}

fn square(x: f64) -> f64 {
    x * x
}

/// The part of a disc of radius `r` farther than `x` from its centre along one direction.
fn cap(r: f64, x: f64) -> f64 {
    if x < r {
        r * r * fmath::acos(x / r) - x * (r * r - x * x).sqrt()
    } else {
        0.0
    }
}

/// What two discs `apart` share.
fn lens(r: f64, s: f64, apart: f64) -> f64 {
    if r + s <= apart {
        return 0.0;
    }
    let x = (apart * apart + r * r - s * s) / (2.0 * apart);
    cap(r, x) + cap(s, apart - x)
}

/// The span is 10 throughout, and the walls move so far a millimetre that two of them `gap`
/// apart touch at `10 / (1 + k)`: a hair above the span's end, exactly at it, a hair below it,
/// and well below it.
const PAST: [f64; 8] = [-1e-2, -1e-5, 0.0, 1e-6, 1e-4, 1e-2, 0.3, 1.0];

/// How far a volume may be off at `k` of [`PAST`]: a touch within the resolution of the span's
/// end is taken as at the end, and the end face, `end` large, stands at the touch.
fn off(k: f64, want: f64, end: f64) -> f64 {
    if k.abs() <= 1e-6 {
        1.001e-5 * end
    } else {
        1e-9 * want
    }
}

/// Nothing to say at any of [`PAST`].
const fn nothing(_: f64) -> (usize, usize) {
    (0, 0)
}

fn slope(gap: f64, k: f64) -> f64 {
    0.05 * gap * (1.0 + k)
}

/// Each of `PAST` built upright and in a turned frame, with every whole circle seamed at each of
/// `seams`; `want(d)` the section's area where the walls have moved `d`, `kinks` the moves where
/// it stops being smooth; `said(k)` how many vertices the body touches itself at alone, and how
/// many places end short of the span's end. `counts` are the faces, edges and vertices before
/// the touch, at it and past it, the same for every seam.
fn swept(
    gap: f64,
    seams: &[f64],
    kinks: &[f64],
    profile: impl Fn(f64) -> Region,
    area: impl Fn(f64) -> f64,
    said: impl Fn(f64) -> (usize, usize),
    counts: [(usize, usize, usize); 3],
) {
    let turned = Frame::new(
        Point3::new(125.0, -212.0, 60.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    );
    for k in PAST {
        let t = slope(gap, k);
        let at: Vec<f64> = kinks.iter().map(|d| d / t).collect();
        let want = integral(10.0, &at, |z| area(z * t));
        let [before, at_touch, past] = counts;
        let count = match k {
            _ if k < -1e-6 => before,
            _ if k <= 1e-6 => at_touch,
            _ => past,
        };
        for frame in [plain(), turned.unwrap()] {
            for &deg in seams {
                let tag = format!("gap {gap}, {k} past, seam {deg}");
                let (b, faces) =
                    taper(&profile(deg), &frame, 10.0, t).unwrap_or_else(|e| panic!("{tag}: {e}"));
                let (touches, short) = said(k);
                let pinched = |w: &&Warning| matches!(w.kind, WarningKind::Pinched { .. });
                let ended = |w: &&Warning| matches!(w.kind, WarningKind::EndedShort { .. });
                let w = &faces.warnings;
                assert_eq!(w.iter().filter(pinched).count(), touches, "{tag}: {w:?}");
                assert_eq!(w.iter().filter(ended).count(), short, "{tag}: {w:?}");
                assert_eq!(w.len(), touches + short, "{tag}: {w:?}");
                assert_eq!(
                    sound_within(
                        &b,
                        frame.origin(),
                        want,
                        off(k, want, area(10.0 * t)),
                        touches,
                        &tag
                    ),
                    count,
                    "{tag}"
                );
            }
        }
    }
}

/// Seams: at the touch, across from it, square to it, and where SolidCraft's holes have it.
const SEAMS: [f64; 6] = [0.0, 180.0, 90.0, 35.128, 70.245, 108.862];

/// The report: a square of 40 with a hole of radius 3 at (8, 20), 10 high at 30 degrees. Four
/// sides, one hole wall and two ends, whichever way it is drawn.
#[test]
fn a_hole_opens_through_the_side() {
    let area = |d: f64| {
        let r = 3.0 + d;
        square(40.0 - 2.0 * d) - PI * r * r + cap(r, 8.0 - d)
    };
    let drawn = |deg: f64| region(rect(40.0, 40.0), vec![round(8.0, 20.0, 3.0, deg)]);
    let t = fmath::tan(30f64.to_radians());
    let want = integral(10.0, &[2.5 / t], |z| area(z * t));
    assert!((want - 10831.168392).abs() < 1e-6, "{want}");
    let (b, f) = taper(&drawn(0.0), &plain(), 10.0, t).unwrap();
    assert_eq!(sound(&b, Point3::ORIGIN, want, "the report").0, 7);
    assert_eq!(f.walls[1].len(), 1);
    assert_eq!(f.ends.len(), 1);
    swept(
        5.0,
        &SEAMS,
        &[2.5],
        drawn,
        area,
        nothing,
        [(7, 15, 10), (7, 16, 10), (7, 22, 16)],
    );
}

/// Near a corner the hole opens through one side and then the other; as near to both it opens
/// through both at once, and the corner stands on its own above.
#[test]
fn a_hole_opens_beside_a_corner() {
    for (y, gap) in [(8.0, 5.0), (8.5, 5.0)] {
        let area = |d: f64| {
            let r = 3.0 + d;
            square(40.0 - 2.0 * d) - PI * r * r + cap(r, 8.0 - d) + cap(r, y - d)
        };
        let drawn = |deg: f64| region(rect(40.0, 40.0), vec![round(8.0, y, 3.0, deg)]);
        for k in PAST.into_iter().filter(|&k| k <= 0.3) {
            let t = slope(gap, k);
            let want = integral(10.0, &[2.5 / t, 0.5 * (y - 3.0) / t], |z| area(z * t));
            for deg in SEAMS {
                let tag = format!("y {y}, {k} past, seam {deg}");
                let (b, f) = taper(&drawn(deg), &plain(), 10.0, t).unwrap();
                let n = sound_within(
                    &b,
                    Point3::ORIGIN,
                    want,
                    off(k, want, area(10.0 * t)),
                    0,
                    &tag,
                );
                // the corner is on its own once the hole is through both sides
                let through = [2.5 / t, 0.5 * (y - 3.0) / t].map(|h| h <= 10.0 + 1e-5);
                let count = match (through, k <= 1e-6) {
                    ([false, _], _) => (7, 15, 10),
                    ([true, false], true) => (7, 16, 10),
                    ([true, false], false) => (7, 22, 16),
                    ([true, true], true) => (8, 18, 11),
                    _ if y > 8.0 => (8, 32, 25),
                    _ => (8, 26, 19),
                };
                assert_eq!(n, count, "{tag}");
                assert_eq!(f.ends.len(), 1 + usize::from(through[1]), "{tag}");
            }
        }
    }
}

/// Two round holes, unequal and equal, grow into one.
#[test]
fn two_holes_grow_into_each_other() {
    for r in [4.0, 3.0] {
        let apart = 7.0 + r;
        let area = |d: f64| {
            let (a, b) = (3.0 + d, r + d);
            square(40.0 - 2.0 * d) - PI * (a * a + b * b) + lens(a, b, apart)
        };
        let drawn = |deg: f64| {
            let holes = vec![
                round(15.0, 20.0, 3.0, deg),
                round(15.0 + apart, 20.0, r, deg),
            ];
            region(rect(40.0, 40.0), holes)
        };
        swept(
            4.0,
            &SEAMS,
            &[2.0],
            drawn,
            area,
            nothing,
            [(8, 18, 12), (8, 18, 11), (8, 24, 17)],
        );
    }
}

/// A slot opens at its round end, along its straight side, and into a hole beside it.
#[test]
fn a_slot_opens() {
    let slotted = |d: f64, l: f64| PI * square(3.0 + d) + 2.0 * l * (3.0 + d);
    let end = |d: f64| {
        let r = 3.0 + d;
        square(40.0 - 2.0 * d) - slotted(d, 13.0) + cap(r, 7.0 - d)
    };
    let drawn = |_: f64| region(rect(40.0, 40.0), vec![slot(7.0, 20.0, 20.0, 3.0)]);
    swept(
        4.0,
        &[0.0],
        &[2.0],
        drawn,
        end,
        nothing,
        [(10, 24, 16), (10, 26, 17), (10, 36, 27)],
    );

    let side = |d: f64| {
        let (r, x) = (3.0 + d, 7.0 - d);
        square(40.0 - 2.0 * d) - slotted(d, 15.0) + cap(r, x) + 15.0 * (r - x).max(0.0)
    };
    let drawn = |_: f64| region(rect(40.0, 40.0), vec![slot(12.0, 27.0, 7.0, 3.0)]);
    swept(
        4.0,
        &[0.0],
        &[2.0],
        drawn,
        side,
        |k| (0, usize::from(k > 1e-6)),
        [(10, 24, 16), (10, 25, 16), (10, 33, 24)],
    );

    let hole = |d: f64| {
        let r = 3.0 + d;
        (60.0 - 2.0 * d) * (40.0 - 2.0 * d) - slotted(d, 20.0) - PI * r * r + cap(r, 10.0 - r)
    };
    let drawn = |deg: f64| {
        let holes = vec![slot(20.0, 40.0, 15.0, 3.0), round(30.0, 25.0, 3.0, deg)];
        region(rect(60.0, 40.0), holes)
    };
    swept(
        4.0,
        &SEAMS,
        &[2.0],
        drawn,
        hole,
        nothing,
        [(11, 27, 18), (11, 28, 18), (11, 38, 28)],
    );
}

/// The inner corner of an L runs into a hole, not square to it but point first.
#[test]
fn an_inner_corner_reaches_a_hole() {
    let area = |d: f64| {
        let (r, a) = (3.0 + d, 5.0 - d);
        // the part of the disc past both of the corner's sides
        let past = if 2.0 * a * a < r * r {
            let q = r * r * (fmath::acos(a / r) - fmath::asin(a / r));
            0.5 * q - a * (r * r - a * a).sqrt() + a * a
        } else {
            0.0
        };
        square(40.0 - 2.0 * d) - 625.0 - PI * r * r + past
    };
    let outer = [
        p(0.0, 0.0),
        p(40.0, 0.0),
        p(40.0, 15.0),
        p(15.0, 15.0),
        p(15.0, 40.0),
        p(0.0, 40.0),
    ];
    let drawn = |deg: f64| region(polygon(&outer), vec![round(10.0, 10.0, 3.0, deg)]);
    let d = (5.0 * 2f64.sqrt() - 3.0) / (1.0 + 2f64.sqrt());
    swept(
        2.0 * d,
        &SEAMS,
        &[d],
        drawn,
        area,
        nothing,
        [(9, 21, 14), (9, 21, 13), (9, 28, 20)],
    );
}

/// Widening, a hole with a round lip on either long side closes in the middle and goes on as two.
#[test]
fn round_lips_close_a_hole_in_two() {
    let lips = vec![
        Segment::line(p(5.0, 14.0), p(5.0, 26.0)),
        Segment::line(p(5.0, 26.0), p(15.0, 26.0)),
        Segment::arc(p(20.0, 26.0), p(15.0, 26.0), p(25.0, 26.0), Sense::Forward),
        Segment::line(p(25.0, 26.0), p(35.0, 26.0)),
        Segment::line(p(35.0, 26.0), p(35.0, 14.0)),
        Segment::line(p(35.0, 14.0), p(25.0, 14.0)),
        Segment::arc(p(20.0, 14.0), p(25.0, 14.0), p(15.0, 14.0), Sense::Forward),
        Segment::line(p(15.0, 14.0), p(5.0, 14.0)),
    ];
    // walls move -d: the outer ones out, the hole's in
    let area = |d: f64| {
        let (g, r) = (-d, 5.0 - d);
        let hole = (30.0 - 2.0 * g) * (12.0 - 2.0 * g) - 2.0 * cap(r, g) + lens(r, r, 12.0);
        square(40.0 + 2.0 * g) - hole
    };
    let drawn = |_: f64| region(rect(40.0, 40.0), vec![lips.clone()]);
    swept(
        -2.0,
        &[0.0],
        &[-1.0],
        drawn,
        area,
        |k| (usize::from(k.abs() <= 1e-6), 0),
        [(14, 36, 24), (14, 38, 25), (14, 52, 39)],
    );
}

/// A hole drawn touching the side, and two drawn touching each other, tapered either way: where
/// the part narrows they are open from the start, where it widens they part.
#[test]
fn outlines_drawn_touching_taper_either_way() {
    let res = Document::default().resolution();
    let at = |x: f64, y: f64, r: f64, q: Point2| {
        vec![Segment::circle_seamed_at(p(x, y), r, q, Sense::Reversed).unwrap()]
    };
    let side = [
        p(0.0, 0.0),
        p(40.0, 0.0),
        p(40.0, 40.0),
        p(0.0, 40.0),
        p(0.0, 20.0),
    ];
    let one = Region::with_pinches(polygon(&side), vec![at(3.0, 20.0, 3.0, side[4])], res).unwrap();
    let q = p(18.0, 20.0);
    let holes = vec![at(15.0, 20.0, 3.0, q), at(22.0, 20.0, 4.0, q)];
    let two = Region::with_pinches(rect(40.0, 40.0), holes, res).unwrap();
    for t in [-0.2, -1e-3, 1e-3, 0.2, 0.4] {
        let disc = |d: f64, r: f64| PI * square(r + d);
        let outer = |d: f64| square(40.0 - 2.0 * d);
        let one_area = |d: f64| outer(d) - disc(d, 3.0) + cap(3.0 + d, 3.0 - d);
        let two_area =
            |d: f64| outer(d) - disc(d, 3.0) - disc(d, 4.0) + lens(3.0 + d, 4.0 + d, 7.0);
        for (r, want, tag) in [
            (&one, integral(5.0, &[], |z| one_area(z * t)), "side"),
            (&two, integral(5.0, &[], |z| two_area(z * t)), "two"),
        ] {
            let tag = format!("{tag} at {t}");
            let (b, f) = taper(r, &plain(), 5.0, t).unwrap_or_else(|e| panic!("{tag}: {e}"));
            // open from the start, the part ends in a point on either side of the touch
            let touches = usize::from(t > 0.0);
            let said = |w: &Warning| {
                matches!(
                    (w.entity, w.kind),
                    (Entity::Vertex(_), WarningKind::Pinched { .. })
                )
            };
            assert!(
                f.warnings.len() == touches && f.warnings.iter().all(said),
                "{tag}"
            );
            let n = sound_within(&b, Point3::ORIGIN, want, 1e-9 * want, touches, &tag);
            assert_eq!(n, (8, 18, 11), "{tag}");
        }
    }
}

/// Two pointed holes that touch point to point, one lying and one standing: on the side where
/// more than a half turn of the part is between them, their points would run on past each other,
/// and the part is refused at the touch.
#[test]
fn two_points_at_an_angle_are_refused_by_name() {
    let lying = polygon(&[p(20.0, 20.0), p(10.0, 18.0), p(10.0, 22.0)]);
    let standing = polygon(&[p(20.0, 20.0), p(18.0, 30.0), p(22.0, 30.0)]);
    let res = Document::default().resolution();
    let r = Region::with_pinches(rect(40.0, 40.0), vec![lying, standing], res).unwrap();
    let e = taper(&r, &plain(), 5.0, 0.2).unwrap_err();
    assert!(
        matches!(&e, TaperError::Unsupported(TaperUnsupported::CornerParts { at, .. }) if at.mm() < 1e-9),
        "{e}"
    );
}

/// The same with the tips on the y axis, where a zero can have either sign: refused at the
/// touch for each sign and each order of the holes.
#[test]
fn two_points_at_an_angle_are_refused_for_either_zero() {
    let res = Document::default().resolution();
    for (a, b) in [(0.0, 0.0), (0.0, -0.0), (-0.0, 0.0), (-0.0, -0.0)] {
        let lying = polygon(&[p(a, 20.0), p(-10.0, 18.0), p(-10.0, 22.0)]);
        let standing = polygon(&[p(b, 20.0), p(-2.0, 30.0), p(2.0, 30.0)]);
        for holes in [[&lying, &standing], [&standing, &lying]] {
            let outer = polygon(&[p(-20.0, 0.0), p(20.0, 0.0), p(20.0, 40.0), p(-20.0, 40.0)]);
            let r = Region::with_pinches(outer, holes.map(Clone::clone).to_vec(), res).unwrap();
            let e = taper(&r, &plain(), 5.0, 0.2).unwrap_err();
            assert!(
                matches!(&e, TaperError::Unsupported(TaperUnsupported::CornerParts { at, .. }) if at.mm() < 1e-9),
                "{a:?} {b:?}: {e}"
            );
        }
    }
}

/// A hole drawn with its point in a corner of the plate. As the part widens the corner goes on out and the hole
/// shrinks away from it. As it narrows the hole opens over the corner: its point, `d / sin` of half its angle down the
/// diagonal, is past the plate's own corner, and what of the hole lies outside the plate is no material lost.
#[test]
fn a_hole_drawn_in_a_corner_tapers_either_way() {
    let hole = polygon(&[p(0.0, 0.0), p(4.0, 10.0), p(10.0, 4.0)]);
    let res = Document::default().resolution();
    let r = Region::with_pinches(rect(40.0, 40.0), vec![hole], res).unwrap();
    let round = 2.0 * 116.0_f64.sqrt() + 72.0_f64.sqrt();
    // the hole's area with its sides `d` out: `P^2 / (4 A)` is the sum of its corners' cotangents
    let grown = |d: f64| 42.0 + round * d + round * round / 168.0 * d * d;
    let half = 0.5 * (fmath::atan(2.5) - fmath::atan(0.4));
    let down = 1.0 + 1.0 / (fmath::sin(half) * 2.0_f64.sqrt());
    let outside = down * (2.5 * down - down);
    let t = fmath::tan(10f64.to_radians());
    let wide = integral(5.0, &[], |z| square(40.0 + 2.0 * z * t) - grown(-z * t));
    let narrow = |z: f64| square(40.0 - 2.0 * z * t) - grown(z * t) + outside * square(z * t);
    for (t, want) in [(-t, wide), (t, integral(5.0, &[], narrow))] {
        let made = taper(&r, &plain(), 5.0, t).unwrap();
        let touches = usize::from(t > 0.0);
        sound_within(
            &made.0,
            Point3::ORIGIN,
            want,
            1e-9 * want,
            touches,
            &format!("{t}"),
        );
    }
}

/// A region with a touch, its volume, the two rates and the three counts of [`touching_plates`].
type Touching = (Region, f64, [f64; 2], (usize, usize, usize));

/// The plate with a hole's point in its corner, and the one with two holes tip to tip; for each
/// the region, its volume 5 high at a draft of nothing, how fast the corners out of the touch
/// part as the walls move, widening and narrowing, and its faces, edges and vertices with those
/// corners two.
fn touching_plates() -> [Touching; 2] {
    let res = Document::default().resolution();
    let hole = polygon(&[p(0.0, 0.0), p(4.0, 10.0), p(10.0, 4.0)]);
    let corner = Region::with_pinches(rect(40.0, 40.0), vec![hole], res).unwrap();
    let tips = [5.0, 15.0].map(|x| {
        let (y, half) = (20.0, 5.0);
        let right = p(x + 2.0 * half, y);
        polygon(&[p(x, y), p(x + half, y + 2.0), right, p(x + half, y - 2.0)])
    });
    let two = Region::with_pinches(rect(40.0, 40.0), tips.to_vec(), res).unwrap();
    // The plate's corner goes `sqrt(2)` out and the hole's point `sqrt(2) q` in, `q = sqrt(116) / 6`;
    // opened, the two points stand at `(d, y d)` and `(y d, d)`, `y = (sqrt(116) + 10) / 4`.
    let long = 116.0_f64.sqrt();
    let at_corner = [1.0 + long / 6.0, 0.25 * (long + 10.0) - 1.0].map(|c| c * 2.0_f64.sqrt());
    // A tip of half angle `a`, `tan a = 0.4`, goes `d / sin a` back; the points between two of them
    // `d / cos a` up and down.
    let at_tips = [2.5, 1.0].map(|c| 2.0 * c * 1.16_f64.sqrt());
    [
        (corner, 5.0 * (1600.0 - 42.0), at_corner, (9, 21, 13)),
        (two, 5.0 * (1600.0 - 40.0), at_tips, (14, 36, 23)),
    ]
}

/// [`taper`] under `corner`, to `h` either way, in either mode of proofs.
fn taper_as(
    r: &Region,
    frame: &Frame,
    h: f64,
    t: f64,
    corner: Corner,
    proofs: Proofs,
) -> Result<(Brep, TaperFaces), TaperError> {
    let (doc, mut settings) = (Document::default(), Settings::new());
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let span = Span::new(Length::ZERO, Length::from_mm(h));
    let made = extrude(r, frame, span, Taper::new(fmath::atan(t), corner), &mut cx)?;
    Ok((made.body, made.faces))
}

/// Corners out of one touch that a small draft leaves nearer to each other at the far end than
/// the resolution are one there, and the loops touch all the way up as in a straight extrusion;
/// exactly the resolution apart they are two. No draft and no distance of the walls tells which:
/// the two plates part at different rates.
#[test]
fn corners_out_of_a_touch_are_two_from_the_resolution_on() {
    let tilted = Frame::new(
        Point3::new(12.0, -21.0, 6.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap();
    for (r, volume, rates, (f, e, v)) in touching_plates() {
        for (rate, way) in rates.into_iter().zip([-1.0, 1.0]) {
            for apart in [1e-9, 0.5, 1.0 - 1e-6, 1.0, 1.0 + 1e-6, 2.0] {
                let t = way * apart * 1e-5 / (5.0 * rate);
                for (frame, h) in [(plain(), 5.0), (plain(), -5.0), (tilted, 5.0)] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let tag = format!("{f} faces, {way}, {apart} apart, {h} high, {proofs:?}");
                        let made = taper_as(&r, &frame, h, t, Corner::Extend, proofs);
                        let (b, faces) = made.unwrap_or_else(|e| panic!("{tag}: {e}"));
                        let two = apart >= 1.0;
                        // narrowing, two corners leave the start face's touch alone at its vertex
                        let touches = usize::from(two && way > 0.0);
                        assert_eq!(faces.warnings.len(), touches, "{tag}");
                        // Widening, the plate's corner and the hole's stand `apart` along the diagonal, so the
                        // hole's corner only `apart / sqrt(2)` off each of the two sides: 7.07e-6 at the resolution.
                        // Each of those with each of the two sides of the hole is a pair nearer than it.
                        let thin = two && way < 0.0 && f == 9 && apart < 2.0_f64.sqrt();
                        let near = if thin { 4 } else { 0 };
                        // walls 200 long moved a resolution at most, over half the height
                        let n = sound_beside(
                            &b,
                            frame.origin(),
                            volume,
                            200.0 * 1e-5 * 2.5,
                            [touches, near],
                            &tag,
                        );
                        let one = usize::from(!two);
                        assert_eq!(n, (f, e - one, v - one), "{tag}");
                    }
                }
            }
        }
    }
}

/// The same with the hole given from another of its corners, and the two holes the other way
/// about: the answer is no matter of what comes first.
#[test]
fn corners_out_of_a_touch_are_one_in_any_order() {
    let res = Document::default().resolution();
    let tips = [5.0, 15.0].map(|x| {
        [
            p(x, 20.0),
            p(x + 5.0, 22.0),
            p(x + 10.0, 20.0),
            p(x + 5.0, 18.0),
        ]
    });
    for t in [-1e-7, 1e-7] {
        for turn in 0..4 {
            for back in [false, true] {
                let mut holes = tips.map(|mut q| {
                    q.rotate_left(turn);
                    polygon(&q)
                });
                if back {
                    holes.reverse();
                }
                let r = Region::with_pinches(rect(40.0, 40.0), holes.to_vec(), res).unwrap();
                let (b, f) = taper(&r, &plain(), 5.0, t).unwrap();
                assert!(f.warnings.is_empty());
                let tag = format!("{t} from {turn}, {back}");
                let n = sound_within(&b, Point3::ORIGIN, 7800.0, 5e-3, 0, &tag);
                assert_eq!(n, (14, 35, 22), "{tag}");
            }
        }
    }
}

/// Six pointed holes round one touch: with nearly no draft the corners between them, or theirs, are
/// one, and with some they are six.
#[test]
fn six_corners_out_of_a_touch_are_one() {
    let at = |r: f64, deg: f64| {
        let (s, c) = (fmath::sin(deg.to_radians()), fmath::cos(deg.to_radians()));
        p(20.0 + r * c, 20.0 + r * s)
    };
    let hole = |k: i32| {
        let a = 60.0 * f64::from(k) + 7.0;
        polygon(&[p(20.0, 20.0), at(12.0, a + 10.0), at(12.0, a - 10.0)])
    };
    let res = Document::default().resolution();
    let r = Region::with_pinches(rect(40.0, 40.0), (0..6).map(hole).collect(), res).unwrap();
    let area = 1600.0 - 6.0 * 72.0 * fmath::sin(20f64.to_radians());
    for (t, more, touches) in [(-1e-8, 0, 0), (1e-8, 0, 0), (-1e-4, 5, 0), (1e-4, 5, 1)] {
        let (b, f) = taper(&r, &plain(), 5.0, t).unwrap();
        assert_eq!(f.warnings.len(), touches, "{t}");
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
        let got = mass(
            &b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        // the walls, 350 long, move out by `t` a millimetre
        let off = 350.0 * 12.5 * t.abs() + 1e-6;
        assert!((got.unwrap().volume - 5.0 * area).abs() <= off, "{t}");
        let mut cx = PlainCx::new();
        let found = scx_check::check(&b, &mut cx.cx(&Document::default()), Scope::Full).unwrap();
        assert!(
            found.undecided.is_empty() && found.list.len() == touches,
            "{t}: {found:?}"
        );
        // 22 walls and 2 ends; 17 corners at the foot, and as many at the end or 5 more
        let n = (b.faces().count(), b.edges().count(), b.vertices().count());
        assert_eq!(n, (24, 61 + more, 34 + more), "{t}");
    }
}

/// A square corner with a round put in by the corner rule: under the resolution its two ends are
/// one corner and it has no wall, from it on it is a cone.
#[test]
fn a_round_smaller_than_the_resolution_is_a_corner() {
    let r = region(rect(40.0, 30.0), Vec::new());
    for apart in [1e-6, 1.0 - 1e-6, 1.0, 1.5] {
        // the ends `(d, 0)` and `(0, d)` from the corner
        let t = -apart * 1e-5 / (5.0 * 2.0_f64.sqrt());
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (b, _) = taper_as(&r, &plain(), 5.0, t, Corner::Round, proofs).unwrap();
            let tag = format!("{apart} apart");
            let n = sound_within(&b, Point3::ORIGIN, 6000.0, 5e-3, 0, &tag);
            let want = if apart < 1.0 {
                (6, 12, 8)
            } else {
                (10, 24, 12)
            };
            assert_eq!(n, want, "{tag}");
        }
    }
}

/// A hole's point that reaches a side just below the end: what is left of the height is too little
/// to take the corners there a resolution apart, so they are one, and the side's wall goes round
/// the edge up to it. The same at both sides at once.
#[test]
fn a_hole_that_reaches_a_side_just_below_the_end_touches_it() {
    let k = fmath::tan(1f64.to_radians());
    // the point goes `sqrt(5)` for each unit the walls go
    let meet = 1.0 / (1.0 + 5.0_f64.sqrt()) / k;
    let hole = |x: f64, s: f64| {
        let q = [(0.0, 0.0), (8.0, 4.0), (16.0, 0.0), (8.0, -4.0)];
        let mut q = q.map(|(u, v)| p(x + s * u, 20.0 + v));
        if s < 0.0 {
            q.reverse();
        }
        polygon(&q)
    };
    // a rhombus of semi-axes 8 and 4 with its sides `d` out
    let grown = |d: f64| 64.0 * square(1.0 + d * 80.0_f64.sqrt() / 32.0);
    for (holes, one, two) in [
        (vec![hole(1.0, 1.0)], (10, 33, 24), (10, 34, 25)),
        (
            vec![hole(1.0, 1.0), hole(39.0, -1.0)],
            (14, 50, 36),
            (14, 52, 38),
        ),
    ] {
        let count = holes.len() as f64;
        let r = region(rect(40.0, 40.0), holes);
        for (past, n) in [(2e-5, one), (5e-5, one), (1e-3, two)] {
            let h = meet + past;
            let want = integral(h, &[], |z| {
                square(40.0 - 2.0 * z * k) - count * grown(z * k)
            });
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (b, f) = taper_as(&r, &plain(), h, k, Corner::Extend, proofs).unwrap();
                let tag = format!("{count} holes, {past} past");
                assert!(f.warnings.is_empty(), "{tag}");
                assert_eq!(
                    sound_within(&b, Point3::ORIGIN, want, 1e-3, 0, &tag),
                    n,
                    "{tag}"
                );
            }
        }
    }
}
