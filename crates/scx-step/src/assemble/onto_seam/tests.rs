// Written for solidcorex. Apache-2.0.
//! The pin's `a_pcurve_its_fit_leaves_past_a_closed_surfaces_seam_is_put_on_it`
//! (`solidcore_step::topology_tests`), on a closed `u` of period `2 pi` from 0: a rectangle in
//! uv whose seam side lies at or past the seam, the sides beside it ending at `to`.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::TAU;

use scx_brep::UseGeom;
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use std::sync::Arc;

use super::{Closed, SEAM_ROUND, Seated, seated};

const CLOSED: [Closed; 1] = [Closed {
    k: 0,
    lo: 0.0,
    period: TAU,
}];
const HI: f64 = TAU;

/// Every use [`seated`] moved, NURBS and tilted, in order.
fn flat(s: Seated) -> Vec<usize> {
    let mut all = s.moved;
    all.extend(s.tilts.into_iter().flatten());
    all.sort_unstable();
    all
}

/// The pin's cases: no edge twice in the loop, so the base period is the seam.
fn seat(uses: &mut [(Sense, UseGeom)]) -> Vec<usize> {
    let twin = vec![None; uses.len()];
    flat(seated(uses, &twin, &CLOSED, &cylinder_chord, 0.0))
}

fn side(a: [f64; 2], b: [f64; 2]) -> (Sense, UseGeom) {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, vec![a, b], None).unwrap();
    (
        Sense::Forward,
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(c)),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        },
    )
}

/// The seam side at `seam`, the sides beside it ending at `to`.
fn rectangle(seam: f64, to: f64) -> Vec<(Sense, UseGeom)> {
    vec![
        side([HI - 1.0, 0.2], [to, 0.2]),
        side([seam, 0.2], [seam, 0.8]),
        side([to, 0.8], [HI - 1.0, 0.8]),
        side([HI - 1.0, 0.8], [HI - 1.0, 0.2]),
    ]
}

#[test]
fn a_pcurve_past_a_closed_seam_by_its_rounding_is_put_on_it() {
    // 2.5e-9 of a turn past: on the seam.
    let past = 2.5e-9 * TAU;
    let mut uses = rectangle(HI + past, HI);
    assert_eq!(seat(&mut uses), vec![1]);
    assert_eq!(uses, rectangle(HI, HI));
    // Half a billionth of a turn past: the base period holds it.
    let near = rectangle(HI + 0.5e-9 * TAU, HI);
    let mut uses = near.clone();
    assert!(seat(&mut uses).is_empty());
    assert_eq!(uses, near);
    // The loop runs on 0.5 past the seam, its sides meeting there: it crosses the seam.
    let across = rectangle(HI + 0.5, HI + 0.5);
    let mut uses = across.clone();
    assert!(seat(&mut uses).is_empty());
    assert_eq!(uses, across);
    // A loop of one use has no neighbour to be put beside.
    let alone = vec![side([HI - 1.0, 0.2], [HI + past, 0.2])];
    let mut uses = alone.clone();
    assert!(seat(&mut uses).is_empty());
    assert_eq!(uses, alone);
}

/// A loop lifted a quarter turn past the seam: its side there misses the next side by a whole
/// turn, which starts a turn back, and neither side beside it ends on the seam. And one whose
/// side before it ends on the seam while the next starts a turn back: the side runs from the
/// seam a quarter turn past it, which no rounding is, so it stays.
#[test]
fn a_loop_lifted_past_the_seam_is_no_rounding() {
    let q = HI + 0.25 * TAU;
    let lifted = vec![
        side([HI - 1.0, 0.2], [q, 0.2]),
        side([q, 0.2], [q, 0.8]),
        side([0.25 * TAU, 0.8], [HI - 1.0, 0.8]),
        side([HI - 1.0, 0.8], [HI - 1.0, 0.2]),
    ];
    let mut uses = lifted.clone();
    assert!(seat(&mut uses).is_empty());
    assert_eq!(uses, lifted);
    let mixed = vec![
        side([HI - 1.0, 0.2], [HI, 0.2]),
        side([HI, 0.2], [q, 0.8]),
        side([0.25 * TAU, 0.8], [HI - 1.0, 0.8]),
        side([HI - 1.0, 0.8], [HI - 1.0, 0.2]),
    ];
    let mut uses = mixed.clone();
    assert!(seat(&mut uses).is_empty());
    assert_eq!(uses, mixed);
}

/// A use from the seam's far side beside one ending on its near side misses it by nothing
/// round the period: a use running past `hi` by more than that stays.
#[test]
fn a_use_beside_the_other_side_of_the_seam_misses_it_by_nothing() {
    let past = 1e-6;
    let mut uses = vec![
        side([1.0, 0.2], [HI + past, 0.2]),
        side([0.0, 0.2], [0.0, 0.8]),
        side([HI, 0.8], [1.0, 0.8]),
        side([1.0, 0.8], [1.0, 0.2]),
    ];
    // Its end misses the next use's start (0.0, the seam's other side) by `past`: moved.
    assert_eq!(seat(&mut uses), vec![0]);
    let UseGeom::Pcurve { curve, .. } = &uses[0].1 else {
        panic!()
    };
    assert_eq!(curve.point(1.0).x, HI);
}

/// A unit cylinder's places in its NURBS-compatible uv (`u` the quarter arcs' parameter of a
/// turn of `2 pi`, `v` the height).
fn on_cylinder(p: Point2) -> [f64; 3] {
    let a = Arcs::turn(TAU).angle(p.x);
    [a.cos(), a.sin(), p.y]
}

fn cylinder_chord(a: Point2, b: Point2) -> f64 {
    let (p, q) = (on_cylinder(a), on_cylinder(b));
    ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
}

/// A straight use from `a` to `b` over `[0, 1]`.
fn line(a: [f64; 2], b: [f64; 2]) -> (Sense, UseGeom) {
    let (a, b) = (Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
    (
        Sense::Forward,
        UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        },
    )
}

/// A rim at height `v`, its angle `t` from `from` round to `to`, run `sense` in the loop.
fn rim(v: f64, sense: Sense, from: f64, to: f64) -> (Sense, UseGeom) {
    let l = AngleLine2::new(Arcs::turn(TAU), AngleAxis::U, 0.0, Sense::Forward, v, 0.0).unwrap();
    (
        sense,
        UseGeom::Pcurve {
            curve: Curve2::AngleLine(l),
            interval: Extent1d::new(from, to).unwrap(),
        },
    )
}

fn ends(u: &(Sense, UseGeom)) -> (Point2, Point2) {
    let (sense, UseGeom::Pcurve { curve, interval }) = u else {
        panic!()
    };
    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
    if *sense == Sense::Forward {
        (a, b)
    } else {
        (b, a)
    }
}

/// A rod's side (PF4226): the bottom rim from the seam, the seam edge up at `HI`, the top
/// rim's uses `top` back round, and the seam edge down at 0. The seam edge's uses are twins.
fn rod(top: Vec<(Sense, UseGeom)>) -> (Vec<(Sense, UseGeom)>, Vec<Option<usize>>) {
    let mut uses = vec![
        rim(0.2, Sense::Forward, 0.0, TAU),
        line([HI, 0.2], [HI, 0.8]),
    ];
    uses.extend(top);
    uses.push(line([0.0, 0.8], [0.0, 0.2]));
    let n = uses.len();
    let mut twin = vec![None; n];
    twin[1] = Some(n - 1);
    twin[n - 1] = Some(1);
    (uses, twin)
}

/// A whole top rim whose vertex stands `d` round from the seam runs `d` past it. The rim stays
/// exact; the seam edge's two uses are tilted at the top onto its ends, so the loop covers one
/// period at every height.
#[test]
fn the_seam_edge_is_tilted_onto_a_whole_rim_a_hair_round_from_it() {
    let d = 1e-3;
    let (written, twin) = rod(vec![rim(0.8, Sense::Reversed, d, TAU + d)]);
    let mut uses = written.clone();
    assert_eq!(
        flat(seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 0.0)),
        vec![1, 3]
    );
    assert_eq!(uses[2], written[2]);
    // The seam's uses now meet the rim's ends (its uv place of the angle `d`), and keep their
    // other ends on the seam.
    let (up, down, top) = (ends(&uses[1]), ends(&uses[3]), ends(&uses[2]));
    assert_eq!((up.0.x, down.1.x), (HI, 0.0));
    assert!((up.1 - top.0).length() < 1e-12 && (down.0 - top.1).length() < 1e-12);
    assert!(top.0.x > HI && top.1.x > 0.0);
    // A standoff far past any file's accuracy (0.3 of the unit radius) is tilted too; the
    // caller records its gap and reports the raise (PF4265, the pin raises its edge).
    let (mut far, far_twin) = rod(vec![rim(0.8, Sense::Reversed, 0.3, TAU + 0.3)]);
    assert_eq!(
        flat(seated(&mut far, &far_twin, &CLOSED, &cylinder_chord, 0.0)),
        vec![1, 3]
    );
    let chord = 2.0 * (0.5 * d).sin();
    // Within the zone, nothing needs moving.
    let mut uses = written.clone();
    assert!(
        flat(seated(
            &mut uses,
            &twin,
            &CLOSED,
            &cylinder_chord,
            2.0 * chord
        ))
        .is_empty()
    );
    assert_eq!(uses, written);
}

/// A top rim in two pieces (a split rim, as a cylinder cut by an inclined plane has): the piece
/// beside the seam runs past it; the seam edge is tilted onto both pieces' far ends the same.
#[test]
fn the_seam_edge_is_tilted_onto_a_rim_in_pieces() {
    let d = 1e-3;
    let (written, twin) = rod(vec![
        rim(0.8, Sense::Reversed, 3.0, TAU + d),
        rim(0.8, Sense::Reversed, d, 3.0),
    ]);
    let mut uses = written.clone();
    assert_eq!(
        flat(seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 0.0)),
        vec![1, 4]
    );
    assert!((ends(&uses[1]).1 - ends(&uses[2]).0).length() < 1e-12);
    assert!((ends(&uses[4]).0 - ends(&uses[3]).1).length() < 1e-12);
    // The seam's other side ends past the period, but no rim beside it does: one past
    // on the top's far side is no vertex off the seam (both sides do not agree).
    let (mut odd, twin) = rod(vec![
        rim(0.8, Sense::Reversed, 3.0, TAU + d),
        rim(0.8, Sense::Reversed, 2.0 * d, 3.0),
    ]);
    let before = odd.clone();
    assert!(flat(seated(&mut odd, &twin, &CLOSED, &cylinder_chord, 0.0)).is_empty());
    assert_eq!(odd, before);
}

/// A loop written a turn below the base period (as the second half of a spring's tube is): its
/// seam edge gives its period, and its spline rim a hair past it is put on it, as in the base.
#[test]
fn a_loop_a_turn_below_the_base_period_is_seated_in_its_own() {
    let d = 1e-3;
    let mut uses = vec![
        side([-TAU, 0.2], [0.0, 0.2]),
        line([0.0, 0.2], [0.0, 0.8]),
        side([d, 0.8], [-TAU + d, 0.8]),
        line([-TAU, 0.8], [-TAU, 0.2]),
    ];
    let twin = vec![None, Some(3), None, Some(1)];
    assert_eq!(
        flat(seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 0.0)),
        vec![2]
    );
    let (s, e) = ends(&uses[2]);
    assert_eq!((s.x, e.x), (0.0, -TAU + d));
    // Seen against the base period alone, it ran a turn past it and stayed (as on main).
    let mut uses = vec![
        side([-TAU, 0.2], [0.0, 0.2]),
        line([0.0, 0.2], [0.0, 0.8]),
        side([d, 0.8], [-TAU + d, 0.8]),
        line([-TAU, 0.8], [-TAU, 0.2]),
    ];
    assert!(seat(&mut uses).is_empty());
}

/// The top rim's vertex `d` round the other way: the rim starts inside the period and only
/// ends past it, where the seam's next use starts on the seam. The check reads each use from
/// its start, so the loop covers one period as written (main imports it): nothing moves.
#[test]
fn a_rim_that_only_ends_past_the_seam_is_left_as_written() {
    let d = 1e-3;
    let (written, twin) = rod(vec![rim(0.8, Sense::Reversed, -d, TAU - d)]);
    let mut uses = written.clone();
    assert_eq!(
        seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 0.0),
        Seated::default()
    );
    assert_eq!(uses, written);
}

/// A tilt's uses come back as one group, for the caller to keep or drop whole on their
/// certified gaps.
#[test]
fn a_tilt_comes_back_as_one_group() {
    let d = 1e-3;
    let (mut uses, twin) = rod(vec![rim(0.8, Sense::Reversed, d, TAU + d)]);
    assert_eq!(
        seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 0.0),
        Seated {
            moved: Vec::new(),
            tilts: vec![vec![1, 3]],
            late: Vec::new(),
        }
    );
}

/// A rod's loop, its top rim past the seam at its start, its bottom rim past it only at its end,
/// where the two sides of the seam lie `d / 2` and `d` off it; `bottom` makes that rim. `back`
/// walks it the other way round.
fn uneven(
    bottom: fn([f64; 2], [f64; 2]) -> (Sense, UseGeom),
    d: f64,
    back: bool,
) -> (Vec<(Sense, UseGeom)>, Vec<Option<usize>>) {
    let (low, high) = ([TAU - d, 0.0], [-0.5 * d, 0.0]);
    if back {
        let uses = vec![
            bottom(high, low),
            line([TAU, 0.0], [TAU, 1.0]),
            line([TAU - d, 1.0], [-d, 1.0]),
            line([0.0, 1.0], [0.0, 0.0]),
        ];
        return (uses, vec![None, Some(3), None, Some(1)]);
    }
    let uses = vec![
        line([0.0, 0.0], [0.0, 1.0]),
        line([-d, 1.0], [TAU - d, 1.0]),
        line([TAU, 1.0], [TAU, 0.0]),
        bottom(low, high),
    ];
    (uses, vec![Some(2), None, Some(0), None])
}

/// Two exact rims that end at different places beside one end of the seam are no vertex: the seam
/// is tilted at neither end, whichever way the loop runs.
#[test]
fn two_exact_rims_that_differ_where_the_seam_stays_tilt_nothing() {
    for back in [false, true] {
        let (written, twin) = uneven(line, 1e-3, back);
        let mut uses = written.clone();
        assert_eq!(
            seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 1e-5),
            Seated::default(),
            "back {back}"
        );
        assert_eq!(uses, written, "back {back}");
    }
}

/// With a spline for the bottom rim they may differ. The seam follows the top rim alone, and the
/// tilt is told as one 0.8.0 did not make, though it is the other end that differs. Walked the
/// other way the spline starts at the vertex; its points are put on the seam, and nothing is tilted.
#[test]
fn a_tilt_is_late_where_the_end_that_stays_differs() {
    let d = 1e-3;
    let (mut uses, twin) = uneven(side, d, false);
    assert_eq!(
        seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 1e-5),
        Seated {
            moved: vec![3],
            tilts: vec![vec![0, 2]],
            late: vec![0],
        }
    );
    let (a, b) = (ends(&uses[0]), ends(&uses[2]));
    assert!((a.0.x).abs() < 1e-12 && (a.1.x + d).abs() < 1e-12, "{a:?}");
    assert!(
        (b.0.x - TAU + d).abs() < 1e-12 && (b.1.x - TAU).abs() < 1e-12,
        "{b:?}"
    );
    let (mut uses, twin) = uneven(side, d, true);
    assert_eq!(
        seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 1e-5),
        Seated {
            moved: vec![0],
            tilts: Vec::new(),
            late: Vec::new(),
        }
    );
}

/// Four lines, the seam edge's twins written within a rounding of a period apart, so that at the
/// bottom both neighbours run past the seam by a rounding and agree. That end stays, as in 0.8.0:
/// nothing is tilted where the top is on the seam, and the top alone where it is off it.
#[test]
fn two_exact_rims_a_rounding_past_both_sides_leave_the_seam_where_it_is() {
    let r = SEAM_ROUND * TAU;
    let loop_of = |top: [f64; 2]| {
        vec![
            line([0.0, 0.0], [0.0, 1.0]),
            line([top[0], 1.0], [top[1], 1.0]),
            line([TAU + 0.9 * r, 1.0], [TAU + 1.8 * r, 0.0]),
            line([TAU + 1.15 * r, 0.0], [-1.05 * r, 0.0]),
        ]
    };
    let twin = vec![Some(2), None, Some(0), None];
    // On a cylinder so wide that a rounding of its period is past the zone.
    let wide = |a: Point2, b: Point2| 10_000.0 * cylinder_chord(a, b);
    let written = loop_of([0.0, TAU]);
    let mut uses = written.clone();
    assert_eq!(
        seated(&mut uses, &twin, &CLOSED, &wide, 1e-5),
        Seated::default()
    );
    assert_eq!(uses, written);
    let d = 1e-3;
    let mut uses = loop_of([-d, TAU - d]);
    assert_eq!(
        seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 1e-5),
        Seated {
            moved: Vec::new(),
            tilts: vec![vec![0, 2]],
            late: Vec::new(),
        }
    );
    let (a, b) = (ends(&uses[0]), ends(&uses[2]));
    assert!((a.0.x).abs() < 1e-12 && (a.1.x + d).abs() < 1e-12, "{a:?}");
    assert!((b.0.x - TAU + d).abs() < 1e-12, "{b:?}");
    assert!((b.1.x - TAU - 1.8 * r).abs() < 1e-12, "{b:?}");
}

/// A fitted rim whose two ends lie past the seam on both sides of it: the seam follows the end the
/// rim starts at, whichever side of the loop that is.
#[test]
fn a_rim_past_the_seam_at_both_ends_is_followed_where_it_starts() {
    let d = 1e-3;
    // Too far past the seam for its points to be put on it.
    let bowed = |a: [f64; 2], b: [f64; 2]| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(knots, vec![a, [TAU + 0.1, a[1]], b], None).unwrap();
        (
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c)),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
        )
    };
    // From the low side up, and from the high side down.
    for (from, to, shift) in [(-d, TAU + 0.5 * d, -d), (TAU + d, -0.5 * d, d)] {
        let low_first = from < 0.0;
        let (x, y) = if low_first { (0.0, TAU) } else { (TAU, 0.0) };
        let mut uses = vec![
            line([x, 0.0], [x, 1.0]),
            bowed([from, 1.0], [to, 1.0]),
            line([y, 1.0], [y, 0.0]),
            line([y, 0.0], [x, 0.0]),
        ];
        let twin = vec![Some(2), None, Some(0), None];
        assert_eq!(
            seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 1e-5),
            Seated {
                moved: Vec::new(),
                tilts: vec![vec![0, 2]],
                late: vec![0],
            },
            "from {from}"
        );
        let (s, e) = (ends(&uses[0]), ends(&uses[2]));
        assert!((s.1.x - x - shift).abs() < 1e-12, "{s:?}");
        assert!((e.0.x - y - shift).abs() < 1e-12, "{e:?}");
        assert!((s.0.x - x).abs() < 1e-12 && (e.1.x - y).abs() < 1e-12);
    }
}

/// A rim written a turn past the seam besides its hair: the same place on the surface, but
/// not a hair off in uv. The seam is not tilted a turn round (its chord at the ends would
/// read only the hair).
#[test]
fn a_rim_written_a_turn_off_does_not_tilt_the_seam_a_turn() {
    let d = 1e-3;
    let (written, twin) = rod(vec![rim(0.8, Sense::Reversed, TAU + d, 2.0 * TAU + d)]);
    let mut uses = written.clone();
    assert!(flat(seated(&mut uses, &twin, &CLOSED, &cylinder_chord, 0.0)).is_empty());
    assert_eq!(uses, written);
}

/// A seam edge that is a spline cannot be tilted: the whole rim is turned back onto it, its ends
/// on the seam's, and the seam and the other rim stay. A rim at its place, or within the zone of
/// it, is left as written.
#[test]
fn a_whole_rim_is_turned_onto_a_seam_edge_that_cannot_be_tilted() {
    let splined = |d: f64| {
        let (mut uses, twin) = rod(vec![rim(0.8, Sense::Reversed, d, TAU + d)]);
        uses[1] = side([HI, 0.2], [HI, 0.8]);
        uses[3] = side([0.0, 0.8], [0.0, 0.2]);
        (uses, twin)
    };
    let d = 1e-3;
    let (written, twin) = splined(d);
    let mut uses = written.clone();
    let seat = |uses: &mut [(Sense, UseGeom)], zone: f64| {
        flat(seated(uses, &twin, &CLOSED, &cylinder_chord, zone))
    };
    assert_eq!(seat(&mut uses, 0.0), vec![2]);
    let top = ends(&uses[2]);
    assert!((top.0 - Point2::new(HI, 0.8)).length() < 1e-12, "{top:?}");
    assert!((top.1 - Point2::new(0.0, 0.8)).length() < 1e-12, "{top:?}");
    for i in [0, 1, 3] {
        assert_eq!(uses[i], written[i]);
    }
    let mut near = written.clone();
    assert!(seat(&mut near, 2.0 * d).is_empty());
    assert_eq!(near, written);
    let (on, _) = splined(0.0);
    let mut uses = on.clone();
    assert!(seat(&mut uses, 0.0).is_empty());
    assert_eq!(uses, on);
}
