// Written for solidcorex. Apache-2.0.
//! A shell beside a short wall between a pocket's corner and a hole the pocket runs into (the
//! pin's #37233, solidcraft#37004; row `PF7861`): moved in, the short wall is empty, its ends
//! having changed places. Kept turned round, it cut the wall beside the hole too thin, with
//! nothing found by the full check.
//!
//! Every volume is worked out by hand: an upright plate less through cuts, shelled `t` with its
//! top open, holds itself less the inset square less the cuts grown by `t`, `12 - t` high.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_offset::{Join, OffsetError, OffsetUnsupported, shell};
use scx_surface::Surface;

use crate::sc_b12::{block, cut, cylinder, face_at, mm, rel, shelled, vol, with_cx};

/// The area a disc of radius `r` about `at` and the rectangle from `lo` to `hi` share: the
/// length of the chord along y common to both, by Simpson's rule in the angle that takes the
/// circle's ends smoothly, between the x where the pieces change.
fn shared(at: [f64; 2], r: f64, lo: [f64; 2], hi: [f64; 2]) -> f64 {
    let (from, to) = (lo[0].max(at[0] - r), hi[0].min(at[0] + r));
    let mut breaks = vec![from, to];
    for y in [lo[1], hi[1]] {
        let h = r * r - (y - at[1]) * (y - at[1]);
        if h > 0.0 {
            breaks.extend([at[0] - h.sqrt(), at[0] + h.sqrt()]);
        }
    }
    breaks.retain(|x| (from..=to).contains(x));
    breaks.sort_by(f64::total_cmp);
    let chord = |a: f64| {
        let half = r * a.cos();
        let common = (at[1] + half).min(hi[1]) - (at[1] - half).max(lo[1]);
        common.max(0.0) * half
    };
    breaks
        .windows(2)
        .map(|w| {
            let angle = |x: f64| ((x - at[0]) / r).clamp(-1.0, 1.0).asin();
            let (a, b) = (angle(w[0]), angle(w[1]));
            let n = 2000_u32;
            let h = (b - a) / f64::from(2 * n);
            let sum: f64 = (0..=2 * n)
                .map(|i| {
                    let weight = match i {
                        0 => 1.0,
                        i if i == 2 * n => 1.0,
                        i if i % 2 == 1 => 4.0,
                        _ => 2.0,
                    };
                    weight * chord(a + h * f64::from(i))
                })
                .sum();
            sum * h / 3.0
        })
        .sum()
}

/// A 60 x 60 x 12 plate about the origin with a hole of radius `r` about `at` and a slot from
/// `lo` to `hi`, both through it; and what is left of it shelled `t` with its top open.
fn plate(at: [f64; 2], r: f64, lo: [f64; 2], hi: [f64; 2], t: f64) -> (Brep, f64) {
    let up = [0.0, 0.0, 1.0];
    let b = cut(
        &block([-30.0, -30.0, 0.0], [60.0, 60.0, 12.0]),
        &cylinder([at[0], at[1], -1.0], up, r, 14.0),
    );
    let slot = block([lo[0], lo[1], -1.0], [hi[0] - lo[0], hi[1] - lo[1], 14.0]);
    let b = cut(&b, &slot);
    let cuts = |g: f64| {
        let (lo, hi) = (lo.map(|v| v - g), hi.map(|v| v + g));
        PI * (r + g) * (r + g) + (hi[0] - lo[0]) * (hi[1] - lo[1]) - shared(at, r + g, lo, hi)
    };
    let whole = 12.0 * (3600.0 - cuts(0.0));
    assert!(rel(vol(&b), whole) < 1e-9, "{} for {whole}", vol(&b));
    let side = 60.0 - 2.0 * t;
    (b, whole - (12.0 - t) * (side * side - cuts(t)))
}

/// What is wrong with `b` as a sound solid of the volume `want`.
fn wrong(b: &Brep, want: f64) -> Option<String> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}"));
    }
    let got = vol(b);
    (rel(got, want) > 1e-9).then(|| format!("{got} for {want}"))
}

/// The slot's corner at each of its lower ends, with the hole to its left or to its right.
#[test]
fn a_short_side_between_a_corner_and_a_hole_leaves_the_whole_wall() {
    let mut bad = Vec::new();
    for from in [-1.0, -0.5, 0.0, 0.3, 0.6] {
        for side in [1.0_f64, -1.0] {
            let (a, b) = (7.1 * side, 14.1 * side);
            let (lo, hi) = ([a.min(b), from], [a.max(b), 13.1]);
            let (body, want) = plate([-0.3 * side, 3.7], 8.0, lo, hi, 3.6);
            let found = match shelled(&body, &[[-28.0, -28.0, 12.0]], 3.6) {
                Ok(made) => wrong(&made, want),
                Err(e) => Some(format!("{e:?}")),
            };
            bad.extend(found.map(|w| format!("from {from}, side {side}: {w}")));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The short side is 0.66 long and closes at an inset of 0.19: a wall of 0.1 leaves 0.29 of it,
/// one of 0.18 a little, and it stays.
#[test]
fn a_short_side_stays_under_a_thinner_wall() {
    for t in [0.1, 0.18, 0.2] {
        for side in [1.0_f64, -1.0] {
            let (a, b) = (7.1 * side, 14.1 * side);
            let (lo, hi) = ([a.min(b), 0.0], [a.max(b), 13.1]);
            let (body, want) = plate([-0.3 * side, 3.7], 8.0, lo, hi, t);
            let made = shelled(&body, &[[-28.0, -28.0, 12.0]], t).unwrap();
            assert_eq!(wrong(&made, want), None, "wall {t}, side {side}");
        }
    }
}

/// Where the hole's wall, moved in, comes back out past the slot's next side, leaving the short
/// side out does not make the outline right. The shell is refused or right, whichever side the
/// hole's seam is on; it was built with 3.42 too little wall beside the hole.
#[test]
fn a_hole_that_comes_back_out_never_leaves_the_wall_thin() {
    for (x, slot) in [(-5.674, -13.117_919), (5.674, 7.8)] {
        let lo = [slot, 3.130_504];
        let hi = [slot + 5.317_919, 7.2];
        let (body, want) = plate([x, -0.307], 7.673, lo, hi, 4.2);
        match shelled(&body, &[[-28.0, -28.0, 12.0]], 4.2) {
            Ok(made) => assert_eq!(wrong(&made, want), None, "hole at {x}"),
            Err(e) => println!("hole at {x}: refused, {e:?}"),
        }
    }
}

/// A quarter disc of radius 5 about the origin, x and y positive, cut through the plate, and a
/// hole of radius 3 that meets its round wall 0.1 rad above the side y = 0: the piece of round wall
/// between them is short, and empty inset by 2. The cut grown by 2 is then bounded by y = -2 as far
/// as the hole's circle, 5 round, by that to the disc's, 7 round, by the disc's to x = -2 and by
/// x = -2: its area by each piece's integral of (x dy - y dx) / 2. Both ways round.
#[test]
fn a_short_round_wall_leaves_the_whole_wall() {
    let up = [0.0, 0.0, 1.0];
    let on = |a: f64| {
        [
            5.0 * a.cos() + 3.0 * (a + 0.4).cos(),
            5.0 * a.sin() + 3.0 * (a + 0.4).sin(),
        ]
    };
    // in the frame where the short wall starts at the angle 0 and runs up: the cut grown by `g`
    let c = on(0.1);
    let grown = |g: f64, closed: bool| {
        let (big, small) = (5.0 + g, 3.0 + g);
        let arc = |at: [f64; 2], r: f64, a: f64, b: f64| {
            0.5 * (r * r * (b - a) + at[0] * r * (b.sin() - a.sin())
                - at[1] * r * (b.cos() - a.cos()))
        };
        let line = |a: [f64; 2], b: [f64; 2]| 0.5 * (a[0] * b[1] - a[1] * b[0]);
        let apart = c[0].hypot(c[1]);
        let turn = c[1].atan2(c[0]);
        // the circles' crossings, seen from each centre
        let half = ((apart * apart + big * big - small * small) / (2.0 * apart * big)).acos();
        let at = |a: f64| [big * a.cos(), big * a.sin()];
        let seen = |p: [f64; 2]| (p[1] - c[1]).atan2(p[0] - c[0]);
        let (upper, lower) = (at(turn + half), at(turn - half));
        let foot = [c[0] - (small * small - (c[1] + g) * (c[1] + g)).sqrt(), -g];
        let from = if closed { foot } else { lower };
        let mut a0 = seen(from);
        let a1 = seen(upper);
        if a0 > a1 {
            a0 -= 2.0 * PI;
        }
        let last = [-g, (big * big - g * g).sqrt()];
        let corner = [-g, -g];
        let mut area = arc(c, small, a0, a1)
            + arc([0.0; 2], big, turn + half, last[1].atan2(last[0]))
            + line(last, corner)
            + line(corner, if closed { foot } else { [5.0, 0.0] });
        if !closed {
            area += arc([0.0; 2], big, 0.0, turn - half);
        }
        area
    };
    let t = 2.0;
    for side in [1.0_f64, -1.0] {
        // turned by a quarter, so that the disc's seam is not at the short wall's corner
        let put = |p: [f64; 2]| [-p[1] * side, p[0]];
        let disc = cylinder([0.0, 0.0, -1.0], up, 5.0, 14.0);
        let quarter = cut(&disc, &block([-9.0, -18.0, -2.0], [18.0, 18.0, 16.0]));
        let x = if side > 0.0 { 0.0 } else { -18.0 };
        let quarter = cut(&quarter, &block([x, -9.0, -2.0], [18.0, 18.0, 16.0]));
        let b = cut(&block([-30.0, -30.0, 0.0], [60.0, 60.0, 12.0]), &quarter);
        let [cx, cy] = put(c);
        let b = cut(&b, &cylinder([cx, cy, -1.0], up, 3.0, 14.0));
        let whole = 12.0 * (3600.0 - grown(0.0, false));
        assert!(rel(vol(&b), whole) < 1e-9, "{} for {whole}", vol(&b));
        let want = whole - (12.0 - t) * ((60.0 - 2.0 * t) * (60.0 - 2.0 * t) - grown(t, true));
        let made = shelled(&b, &[[-28.0, -28.0, 12.0]], t).unwrap();
        assert_eq!(wrong(&made, want), None, "side {side}");
    }
}

/// The short side, the slot's side beside it and the hole's wall, each kept as it is or put on
/// its net, in both modes: right where the nets are read as what they are, and right or refused by
/// name with promotion off, where no net is read as a section.
fn among_nets(promotion_off: bool) {
    let (lo, hi) = ([7.1, 0.0], [14.1, 13.1]);
    let (body, want) = plate([-0.3, 3.7], 8.0, lo, hi, 3.6);
    let short = face_at(&body, [7.1, 0.3, 6.0]);
    let beside = face_at(&body, [10.0, 0.0, 6.0]);
    let round: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let mut bad = Vec::new();
    for mix in 0..8 {
        let mut nets = Vec::new();
        if mix & 1 != 0 {
            nets.push(short);
        }
        if mix & 2 != 0 {
            nets.push(beside);
        }
        if mix & 4 != 0 {
            nets.extend(&round);
        }
        let b = scx_bodyq::nurbs_twin_of(&body, &nets).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("mix {mix}, {proofs:?}");
            match opened(&b, 3.6, proofs, promotion_off) {
                Ok(made) => bad.extend(wrong(&made, want).map(|w| format!("{what}: {w}"))),
                Err(
                    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                    | OffsetError::FacesUndecided { .. },
                ) if promotion_off && mix != 0 => {}
                Err(e) => bad.push(format!("{what}: {e:?}")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The plate `b` shelled `t` with its top open.
fn opened(b: &Brep, t: f64, proofs: Proofs, promotion_off: bool) -> Result<Brep, OffsetError> {
    let open = face_at(b, [-28.0, -28.0, 12.0]);
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(promotion_off);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(b, &[open], mm(-t), Join::Extend, &mut cx).map(|made| made.body)
}

#[test]
fn a_short_side_among_nets_leaves_the_whole_wall() {
    among_nets(false);
}

#[test]
fn a_short_side_among_nets_is_right_or_refused_with_promotion_off() {
    among_nets(true);
}

/// The plate 12 high on a slab 10 high that is 10 longer to one side, so that the part is no prism, the
/// hole and the slot through both, and every face on its net. Shelled 3.6 with the top open, the inside
/// of the plate goes down to 3.6 under the slab's top and the slab's inside from there to 3.6 above its
/// bottom, both less the cuts grown by 3.6.
#[test]
fn a_short_side_all_on_nets_leaves_the_whole_wall() {
    let up = [0.0, 0.0, 1.0];
    let (at, r, t) = ([-0.3, 3.7], 8.0, 3.6);
    let (lo, hi) = ([7.1, 0.0], [14.1, 13.1]);
    let whole = block([-40.0, -30.0, -10.0], [70.0, 60.0, 22.0]);
    let b = cut(&whole, &block([-41.0, -31.0, 0.0], [11.0, 62.0, 13.0]));
    let b = cut(&b, &cylinder([at[0], at[1], -11.0], up, r, 24.0));
    let slot = block([lo[0], lo[1], -11.0], [hi[0] - lo[0], hi[1] - lo[1], 24.0]);
    let b = cut(&b, &slot);
    let cuts = |g: f64| {
        let (lo, hi) = (lo.map(|v| v - g), hi.map(|v| v + g));
        PI * (r + g) * (r + g) + (hi[0] - lo[0]) * (hi[1] - lo[1]) - shared(at, r + g, lo, hi)
    };
    let solid = 12.0 * (3600.0 - cuts(0.0)) + 10.0 * (4200.0 - cuts(0.0));
    assert!(rel(vol(&b), solid) < 1e-9, "{} for {solid}", vol(&b));
    let side = 60.0 - 2.0 * t;
    let want = solid
        - (12.0 + t) * (side * side - cuts(t))
        - (10.0 - 2.0 * t) * ((side + 10.0) * side - cuts(t));
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for (what, b) in [("as made", &b), ("on nets", &twin)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = opened(b, t, proofs, false).unwrap();
            assert_eq!(wrong(&made, want), None, "{what}, {proofs:?}");
        }
    }
    // nothing is read with promotion off: right, or refused by name
    for proofs in [Proofs::Prove, Proofs::Sample] {
        match opened(&twin, t, proofs, true) {
            Ok(made) => assert_eq!(wrong(&made, want), None, "promotion off, {proofs:?}"),
            Err(
                e @ (OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                | OffsetError::FacesUndecided { .. }),
            ) => println!("on nets, promotion off, {proofs:?}: refused, {e:?}"),
            Err(e) => panic!("promotion off, {proofs:?}: {e:?}"),
        }
    }
}
