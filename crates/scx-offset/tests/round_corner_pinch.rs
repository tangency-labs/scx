// Written for solidcorex. Apache-2.0.
//! Round corners grown past their radius (row PF4749, the pin's #33343,
//! `offset_executive::tube_pinch::corners`): the rounded outset by `d >= rho` of a pocket's,
//! a window's or an inside corner's round corner of radius `rho`. Over each rim the opening's
//! corner is square above the apex `sqrt(d^2 - rho^2)` and rounded below it by the torus over
//! the corner's arc. A corner the event does not build (a teardrop's major arc, or something
//! else within the distance of the corner's region) is refused as its tube's fold.
//!
//! The closed forms integrate the sections (the pin's test, derived independently of the
//! construction).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::too_many_lines
)]

use core::f64::consts::PI;
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, cos, sin};
use scx_offset::{Join, OffsetError, offset_sheet};
use scx_planar::{Segment, Sense};
use scx_surface::{Definition, Generator, Revolution, Surface};

use crate::sc_b11::{block, cut, extrude_xy, mm, p2, rel, sound, union, vol, with_cx};

/// A piece of a closed profile: a line to a point, or an arc about a centre to a point.
enum Piece {
    To(f64, f64),
    Arc(f64, f64, f64, f64, f64),
}

/// The prism over the profile from `start` through `pieces`, `z0 <= z <= z0 + h`: an arc
/// `(cx, cy, r, a0, a1)` runs from angle `a0` to `a1` (radians), counter-clockwise where
/// `a1 > a0`.
fn prism(z0: f64, h: f64, start: (f64, f64), pieces: &[Piece]) -> Brep {
    let mut at = start;
    let mut segs = Vec::new();
    for p in pieces {
        match *p {
            Piece::To(x, y) => {
                segs.push(Segment::line(p2(at.0, at.1), p2(x, y)));
                at = (x, y);
            }
            Piece::Arc(cx, cy, r, a0, a1) => {
                let end = (cx + r * cos(a1), cy + r * sin(a1));
                let sense = if a1 > a0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                segs.push(Segment::arc(
                    p2(cx, cy),
                    p2(at.0, at.1),
                    p2(end.0, end.1),
                    sense,
                ));
                at = end;
            }
        }
    }
    extrude_xy(segs, z0, z0 + h)
}

/// The rectangle `[x0, x1] x [y0, y1]` with its corners rounded to `r`, as a prism.
fn rounded_rect(x0: f64, x1: f64, y0: f64, y1: f64, r: f64, z: f64, h: f64) -> Brep {
    let q = PI / 2.0;
    prism(
        z,
        h,
        (x0 + r, y0),
        &[
            Piece::To(x1 - r, y0),
            Piece::Arc(x1 - r, y0 + r, r, -q, 0.0),
            Piece::To(x1, y1 - r),
            Piece::Arc(x1 - r, y1 - r, r, 0.0, q),
            Piece::To(x0 + r, y1),
            Piece::Arc(x0 + r, y1 - r, r, q, 2.0 * q),
            Piece::To(x0, y0 + r),
            Piece::Arc(x0 + r, y0 + r, r, 2.0 * q, 3.0 * q),
        ],
    )
}

/// `[I0, I1, I2, I3]`, the integrals of `cos^n` over `[a, b]`.
fn cos_powers(a: f64, b: f64) -> [f64; 4] {
    let (sa, sb) = (sin(a), sin(b));
    [
        b - a,
        sb - sa,
        (b - a) / 2.0 + (sin(2.0 * b) - sin(2.0 * a)) / 4.0,
        (sb - sb * sb * sb / 3.0) - (sa - sa * sa * sa / 3.0),
    ]
}

/// `integral over [a, b] of (c0 + c1 cos + c2 cos^2 + c3 cos^3)`.
fn cos_poly(a: f64, b: f64, c: [f64; 4]) -> f64 {
    let i = cos_powers(a, b);
    c[0] * i[0] + c[1] * i[1] + c[2] * i[2] + c[3] * i[3]
}

/// The `(volume, area)` of the `a x b x c` block grown by a ball of radius `d`.
fn grown_box(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
    (
        a * b * c
            + 2.0 * (a * b + b * c + c * a) * d
            + PI * (a + b + c) * d * d
            + 4.0 * PI * d * d * d / 3.0,
        2.0 * (a * b + b * c + c * a) + 2.0 * PI * (a + b + c) * d + 4.0 * PI * d * d,
    )
}

/// Over one rim of a `w x h` opening whose corners are rounded to `rho`, grown by `d >= rho`:
/// the `(volume, area)` the rounded outset leaves open above the rim's plane. At the height
/// `u = d sin(phi)` the section is the opening moved in by `s = d cos(phi)`, a `w - 2s` by
/// `h - 2s` rectangle with corners of radius `rho - s` where `s < rho` (`phi > phi_c`,
/// `cos(phi_c) = rho / d`), square where not; the area is its perimeter times `d dphi`.
fn opening_above(w: f64, h: f64, rho: f64, d: f64) -> (f64, f64) {
    let (half, pc) = (PI / 2.0, acos(rho / d));
    let v = cos_poly(
        0.0,
        half,
        [0.0, w * h * d, -2.0 * (w + h) * d * d, 4.0 * d * d * d],
    ) - (4.0 - PI)
        * cos_poly(
            pc,
            half,
            [0.0, rho * rho * d, -2.0 * rho * d * d, d * d * d],
        );
    let a = cos_poly(0.0, half, [2.0 * (w + h) * d, -8.0 * d * d, 0.0, 0.0])
        - (8.0 - 2.0 * PI) * cos_poly(pc, half, [rho * d, -d * d, 0.0, 0.0]);
    (v, a)
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The solid `b` grown by `d`, rounded (SolidCraft's `offset_solid`).
fn grown(b: &Brep, d: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| offset_sheet(b, mm(d), Join::Round, cx)).map(|done| done.body)
}

/// Holds `b` to `(v, a)`, the full check, and `tori` spindle-torus faces of radii `(rho, d)`.
fn assert_cornered(case: &str, b: &Brep, (v, a): (f64, f64), rho: f64, d: f64, tori: usize) {
    sound(case, b);
    let (got_v, got_a) = (vol(b), area(b));
    assert!(rel(got_v, v) < 1e-9, "{case}: V {got_v} vs {v}");
    assert!(rel(got_a, a) < 1e-9, "{case}: A {got_a} vs {a}");
    let n = b
        .faces()
        .filter(|f| match f.surface() {
            // The pin's torus of major radius `rho` and minor `d` is a spindle torus (`rho <
            // d`): scx holds its apple as a revolution of its tube's arc (PF4749).
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(r) => {
                    tube(r).is_some_and(|(m, n)| (m - rho).abs() < 1e-9 && (n - d).abs() < 1e-9)
                }
                _ => false,
            },
            _ => false,
        })
        .count();
    assert_eq!(n, tori, "{case}: torus faces");
}

/// The major and minor radii of a revolved circle that meets its axis: a spindle torus's
/// ([`Revolution::spindle`]), or a horn torus's (`d == rho`, which `spindle` leaves out: its
/// tube's centre is its radius from the axis).
fn tube(r: &Revolution) -> Option<(f64, f64)> {
    if let Some(t) = r.spindle() {
        return Some((t.major().mm(), t.minor().mm()));
    }
    let Generator::Conic { origin, a, .. } = r.generator() else {
        return None;
    };
    let z = r.axis().as_vec();
    let w = origin - r.origin();
    Some(((w - z * w.dot(z)).length(), a.length()))
}

/// A block 40 x 30 x 10 with a pocket 20 x 14, corners of radius 2, 6 deep, grown by 3.
#[test]
fn a_pockets_round_corners_grown_past_their_radius() {
    let x = cut(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &rounded_rect(10.0, 30.0, 8.0, 22.0, 2.0, 4.0, 7.0),
    );
    let (w, h, rho, d, depth) = (20.0, 14.0, 2.0, 3.0, 6.0);
    let (v0, a0) = grown_box(40.0, 30.0, 10.0, d);
    let (ov, oa) = opening_above(w, h, rho, d);
    let (iw, ih) = (w - 2.0 * d, h - 2.0 * d);
    let want = (
        v0 - iw * ih * (depth - d) - ov,
        a0 - (w * h - (4.0 - PI) * rho * rho) + iw * ih + 2.0 * (iw + ih) * (depth - d) + oa,
    );
    assert!(
        rel(want.0, 25_008.108_658_735_356) < 1e-12 && rel(want.1, 5_633.355_635_493_959) < 1e-12,
        "{want:?}"
    );
    let o = grown(&x, d).unwrap_or_else(|e| panic!("pocket: {e:?}"));
    assert_cornered("pocket", &o, want, rho, d, 4);
}

/// The pocket grown by 3 on budgets from a unit up, each a twentieth more, until one builds it: every one before
/// says that it is spent, and none that a corner collapses, the join's answer without the corners' own build.
#[test]
fn a_pockets_round_corners_short_of_budget_say_so() {
    let x = cut(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &rounded_rect(10.0, 30.0, 8.0, 22.0, 2.0, 4.0, 7.0),
    );
    let whole = vol(&grown(&x, 3.0).unwrap());
    let doc = Document::default();
    let (mut limit, mut spent) = (1, 0);
    let body = loop {
        let mut short = PlainCx::with_budget(limit);
        match offset_sheet(&x, mm(3.0), Join::Round, &mut short.cx(&doc)) {
            Ok(done) => break done.body,
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}"),
        }
        spent += 1;
        limit += 1 + limit / 20;
    };
    assert!(spent > 40, "{spent}");
    assert_eq!(vol(&body).to_bits(), whole.to_bits());
}

/// The work the grown pocket says is the least limit that builds it: the feet read on its corners'
/// patches are in it.
#[test]
fn a_pockets_round_corners_build_on_the_work_they_say() {
    let x = cut(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &rounded_rect(10.0, 30.0, 8.0, 22.0, 2.0, 4.0, 7.0),
    );
    let doc = Document::default();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_sheet(&x, mm(3.0), Join::Round, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

/// The pocket grown by exactly its corners' radius, 2 (row PF4824): the apex `sqrt(d^2 -
/// rho^2)` is on the rim's plane, where the moved sides meet on the corner's axis, so the
/// cylinders' common edge goes whole and each corner's torus is a horn's, one face closed at
/// its pole there. The pin builds it (19631.773304330200, 4 horn faces); the closed form is the
/// pocket's at `d = rho`.
#[test]
fn a_pockets_round_corners_grown_by_their_radius() {
    let x = cut(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &rounded_rect(10.0, 30.0, 8.0, 22.0, 2.0, 4.0, 7.0),
    );
    let (w, h, rho, d, depth) = (20.0, 14.0, 2.0, 2.0, 6.0);
    let (v0, a0) = grown_box(40.0, 30.0, 10.0, d);
    let (ov, oa) = opening_above(w, h, rho, d);
    let (iw, ih) = (w - 2.0 * d, h - 2.0 * d);
    let want = (
        v0 - iw * ih * (depth - d) - ov,
        a0 - (w * h - (4.0 - PI) * rho * rho) + iw * ih + 2.0 * (iw + ih) * (depth - d) + oa,
    );
    assert!(
        rel(want.0, 19_631.773_304_330_19) < 1e-12 && rel(want.1, 5_124.717_255_354_12) < 1e-12,
        "{want:?}"
    );
    let o = grown(&x, d).unwrap_or_else(|e| panic!("pocket d = rho: {e:?}"));
    assert_cornered("pocket d = rho", &o, want, rho, d, 4);
}

/// A plate 40 x 30 x 4 with the pocket's opening through it, grown by 3.
#[test]
fn a_windows_round_corners_grown_past_their_radius() {
    let x = cut(
        &block([0.0; 3], [40.0, 30.0, 4.0]),
        &rounded_rect(10.0, 30.0, 8.0, 22.0, 2.0, -1.0, 6.0),
    );
    let (w, h, rho, d, t) = (20.0, 14.0, 2.0, 3.0, 4.0);
    let (v0, a0) = grown_box(40.0, 30.0, t, d);
    let (ov, oa) = opening_above(w, h, rho, d);
    let (iw, ih) = (w - 2.0 * d, h - 2.0 * d);
    let want = (
        v0 - iw * ih * t - 2.0 * ov,
        a0 - 2.0 * (w * h - (4.0 - PI) * rho * rho) + 2.0 * (iw + ih) * t + 2.0 * oa,
    );
    assert!(
        rel(want.0, 14_575.527_268_062_979) < 1e-12 && rel(want.1, 4_580.552_126_206_352) < 1e-12,
        "{want:?}"
    );
    let o = grown(&x, d).unwrap_or_else(|e| panic!("window: {e:?}"));
    assert_cornered("window", &o, want, rho, d, 8);
}

/// The window plate grown by exactly its corners' radius, 2 (row PF4832): each corner is a horn
/// patch on both rims, as the pocket's (PF4824). The pin refuses it (Status 1001,
/// `bug:window-round-corners-grown-by-radius-refused`); scx builds the closed form.
#[test]
fn a_windows_round_corners_grown_by_their_radius() {
    let x = cut(
        &block([0.0; 3], [40.0, 30.0, 4.0]),
        &rounded_rect(10.0, 30.0, 8.0, 22.0, 2.0, -1.0, 6.0),
    );
    let (w, h, rho, d, t) = (20.0, 14.0, 2.0, 2.0, 4.0);
    let (v0, a0) = grown_box(40.0, 30.0, t, d);
    let (ov, oa) = opening_above(w, h, rho, d);
    let (iw, ih) = (w - 2.0 * d, h - 2.0 * d);
    let want = (
        v0 - iw * ih * t - 2.0 * ov,
        a0 - 2.0 * (w * h - (4.0 - PI) * rho * rho) + 2.0 * (iw + ih) * t + 2.0 * oa,
    );
    assert!(
        rel(want.0, 10_309.328_414_187_195) < 1e-12 && rel(want.1, 3_950.461_155_415_913_7) < 1e-12,
        "{want:?}"
    );
    let o = grown(&x, d).unwrap_or_else(|e| panic!("window d = rho: {e:?}"));
    assert_cornered("window d = rho", &o, want, rho, d, 8);
}

/// The L profile with its inside corner rounded to 4 about `(9, 9)`, turned by `turn` about Z.
fn ell(turn: f64) -> (Brep, (f64, f64)) {
    let q = PI / 2.0;
    let (s, c) = (sin(turn), cos(turn));
    let t = |x: f64, y: f64| (c * x - s * y, s * x + c * y);
    let p = |x: f64, y: f64| {
        let (u, v) = t(x, y);
        Piece::To(u, v)
    };
    let (cx, cy) = t(9.0, 9.0);
    let b = prism(
        0.0,
        8.0,
        t(0.0, 0.0),
        &[
            p(20.0, 0.0),
            p(20.0, 5.0),
            p(9.0, 5.0),
            Piece::Arc(cx, cy, 4.0, 3.0 * q + turn, 2.0 * q + turn),
            p(5.0, 15.0),
            p(0.0, 15.0),
            p(0.0, 0.0),
        ],
    );
    (b, (cx, cy))
}

/// An L plate 8 thick, its inside corner rounded to 4, grown by 5.
#[test]
fn an_inside_round_corner_grown_past_its_radius() {
    let (x, _) = ell(0.0);
    // a prism: its outset's section at a height is the profile's planar outset by the reach r
    // there (d beside it, sqrt(d^2 - u^2) at u past an end); the sharp L (area 150, perimeter
    // 70, five convex right corners and one reflex) grows to 150 + 70 r + (5 pi / 4 - 1) r^2,
    // its perimeter to 70 + (5 pi / 2 - 2) r, and the round inside corner adds
    // (1 - pi / 4)(rho - r)^2 and (pi / 2 - 2)(rho - r) where r < rho
    let (rho, d, t) = (4.0, 5.0, 8.0);
    let k2 = 5.0 * PI / 4.0 - 1.0;
    let area_at = |r: f64| {
        let c = (rho - r).max(0.0);
        150.0 + 70.0 * r + k2 * r * r + (1.0 - PI / 4.0) * c * c
    };
    let perimeter_at =
        |r: f64| 70.0 + (5.0 * PI / 2.0 - 2.0) * r + (PI / 2.0 - 2.0) * (rho - r).max(0.0);
    let (half, pc) = (PI / 2.0, acos(rho / d));
    let end_v = cos_poly(0.0, half, [0.0, 150.0 * d, 70.0 * d * d, k2 * d * d * d])
        + (1.0 - PI / 4.0)
            * cos_poly(
                pc,
                half,
                [0.0, rho * rho * d, -2.0 * rho * d * d, d * d * d],
            );
    let end_a = cos_poly(
        0.0,
        half,
        [70.0 * d, (5.0 * PI / 2.0 - 2.0) * d * d, 0.0, 0.0],
    ) + (PI / 2.0 - 2.0) * cos_poly(pc, half, [rho * d, -d * d, 0.0, 0.0]);
    let want = (
        area_at(d) * t + 2.0 * end_v,
        perimeter_at(d) * t + 2.0 * area_at(0.0) + 2.0 * end_a,
    );
    assert!(
        rel(want.0, 9_324.099_510_940_506) < 1e-12 && rel(want.1, 2_485.947_167_501_042) < 1e-12,
        "{want:?}"
    );
    let o = grown(&x, d).unwrap_or_else(|e| panic!("L: {e:?}"));
    assert_cornered("L", &o, want, rho, d, 2);
}

/// The L plate turned 45 degrees about Z (the corner's diagonal along -X), with a 0.5 cube boss
/// on its top 10 from the corner's axis along that diagonal, grown by 5. The corner changes
/// the outset out to |K - C| = 4 sqrt 2 from its axis, and the boss comes within 5 of that: the
/// corner is not this event's, and the outset is refused as the corner's tube fold, naming the
/// largest distance short of its radius.
#[test]
fn a_boss_within_reach_of_a_round_corners_diagonal_is_refused() {
    let (x, (cx, cy)) = ell(PI / 4.0);
    let at = (cx - 10.0, cy);
    let x = union(&x, &block([at.0 - 0.25, at.1 - 0.25, 8.0], [0.5, 0.5, 0.5]));
    let e = grown(&x, 5.0).unwrap_err();
    let OffsetError::TubeFolds {
        largest: Some(largest),
        ..
    } = e
    else {
        panic!("{e:?}");
    };
    let largest = largest.mm();
    assert!(largest < 4.0 && largest > 4.0 - 1e-3, "largest {largest}");
}

/// A teardrop window: a circle of radius 3 whose two tangents meet at a right angle, the wall
/// its major arc (270 degrees) between them, through a 20 x 20 x 4 plate, grown by 4. Its wall
/// is a cylinder between two tangent planes as a round corner's is, but the arc is not the
/// minor one between its ends, so it is not this event's: refused as its tube's fold, naming
/// the largest distance short of its radius.
#[test]
fn a_teardrop_windows_major_arc_is_not_a_round_corner() {
    let r = 3.0;
    let e = r * cos(PI / 4.0);
    let tip = -r * 2f64.sqrt();
    let drop = prism(
        -1.0,
        6.0,
        (e, -e),
        &[
            Piece::Arc(0.0, 0.0, r, -PI / 4.0, 5.0 * PI / 4.0),
            Piece::To(0.0, tip),
            Piece::To(e, -e),
        ],
    );
    let x = cut(&block([-10.0, -10.0, 0.0], [20.0, 20.0, 4.0]), &drop);
    let err = grown(&x, 4.0).unwrap_err();
    let OffsetError::TubeFolds {
        largest: Some(largest),
        ..
    } = err
    else {
        panic!("{err:?}");
    };
    let largest = largest.mm();
    assert!(largest < 3.0 && largest > 3.0 - 1e-3, "largest {largest}");
}
