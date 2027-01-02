// Written for solidcorex. Apache-2.0.
//! The pin's shell and offset changes of repin c31 (row PF8061) on plain values: SolidCraft
//! #37343 (a face moves with the rounds that end on it, however they were made), #37196 (shells of
//! leaning lofts), #38105 (two short walls beside each other) and #38250 (a plate's underside
//! below a round past its corner). Each expected value is a closed form or an integral worked out
//! here.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_brep::{Brep, Document, Edge, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::fmath::{acos, asin, cos, sin, tan};
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::Surface;

use crate::sc_b12::{
    at, block, circle, counts, cut, cylinder, extrude_in, extrude_xy, fillet, frame, offset_at, p2,
    polygon, rel, shelled, union, vol, with_cx,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// What is wrong with `b`: a finding of the full check, or a volume that is not `want`.
fn wrong(b: &Brep, want: f64, tol: f64) -> Option<String> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}"));
    }
    (rel(vol(b), want) > tol).then(|| format!("{} against {want}", vol(b)))
}

/// `b` with its face at `on` moved `d`: what is wrong with it against `want` and `faces`.
fn moved(b: &Brep, on: [f64; 3], d: f64, want: f64, faces: Option<usize>) -> Option<String> {
    match offset_at(b, &[(on, d)]) {
        Err(e) => Some(format!("{e:?}")),
        Ok(b) => wrong(&b, want, 1e-9).or_else(|| {
            let now = counts(&b)[0];
            faces
                .filter(|&f| f != now)
                .map(|f| format!("{now} faces, not {f}"))
        }),
    }
}

fn sqrt(x: f64) -> f64 {
    x.sqrt()
}

#[track_caller]
fn none(wrong: &[String]) {
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
}

fn arc(c: [f64; 2], a: [f64; 2], b: [f64; 2], sense: Sense) -> Segment {
    Segment::arc(p2(c[0], c[1]), p2(a[0], a[1]), p2(b[0], b[1]), sense)
}

/// The outline in the XZ plane, extruded over `0 <= y <= wide`.
fn sheet(outline: Vec<Segment>, wide: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    extrude_in(&f, outline, Vec::new(), -wide, 0.0)
}

/// #37278: a plate 80 long and `t` thick with a flange on its short edge, bent with `r` inside,
/// its top moved by `-d`: the inside round goes with it over the `80 - t` to the flange's inside.
#[test]
fn a_flange_s_bend_follows_the_top_at_every_radius() {
    let mut bad = Vec::new();
    for (wide, t, r) in [
        (50.0, 1.0, 1.0),
        (50.0, 2.0, 1.2),
        (50.0, 2.0, 4.0),
        (50.0, 5.0, 5.0),
        (2000.0, 1.0, 1.0),
        (5000.0, 5.0, 5.0),
    ] {
        let (big, high): (f64, f64) = (r + t, 15.0 + r + t);
        let c = [80.0 - big, big];
        let b = sheet(
            vec![
                line([0.0, 0.0], [c[0], 0.0]),
                arc(c, [c[0], 0.0], [80.0, big], Sense::Forward),
                line([80.0, big], [80.0, high]),
                line([80.0, high], [80.0 - t, high]),
                line([80.0 - t, high], [80.0 - t, big]),
                arc(c, [80.0 - t, big], [c[0], t], Sense::Reversed),
                line([c[0], t], [0.0, t]),
                line([0.0, t], [0.0, 0.0]),
            ],
            wide,
        );
        let section = t * (80.0 - big) + FRAC_PI_4 * (big * big - r * r) + t * (high - big);
        for share in [0.9, 0.5, -0.4] {
            let d = share * t;
            let want = wide * (section - (80.0 - t) * d);
            if let Some(e) = moved(&b, [30.0, 20.0, t], -d, want, Some(10)) {
                bad.push(format!("{wide} {t} {r} by {}: {e}", -d));
            }
        }
    }
    none(&bad);
}

/// #37278: a 40 x 30 box with one long edge's corner cut away and a whole cylinder joined there.
/// The face beside the round moves and the round with it: the end section is the box's, `d`
/// higher, less the corner's `(1 - pi / 4) R^2`.
#[test]
fn a_round_made_by_joining_a_cylinder_follows_the_face_at_every_edge() {
    let (high, r) = (19.47, 8.33);
    let mut bad = Vec::new();
    for (right, top) in [(false, false), (true, false), (false, true), (true, true)] {
        let side = |yes: bool, far: f64| if yes { far } else { 0.0 };
        let corner = [side(right, 40.0 - r), 0.0, side(top, high - r)];
        let base = [
            if right { 40.0 - r } else { r },
            0.0,
            if top { high - r } else { r },
        ];
        let b = union(
            &cut(
                &block([0.0; 3], [40.0, 30.0, high]),
                &block(corner, [r, 30.0, r]),
            ),
            &cylinder(base, [0.0, 1.0, 0.0], r, 30.0),
        );
        for d in [-0.684, 1.2] {
            let want = 30.0 * (40.0 * (high + d) - (1.0 - FRAC_PI_4) * r * r);
            let on = [20.0, 15.0, side(top, high)];
            if let Some(e) = moved(&b, on, d, want, Some(7)) {
                bad.push(format!("right {right} top {top} by {d}: {e}"));
            }
        }
    }
    none(&bad);
}

/// The side of a link from the round `a` about the origin to the round `b` about `(l, 0)`: the
/// upper tangent points of both.
fn link_side(a: f64, b: f64, l: f64) -> [[f64; 2]; 2] {
    let s = (a - b) / l;
    let c = sqrt(1.0 - s * s);
    [[a * s, a * c], [l + b * s, b * c]]
}

/// Half the segment `d` deep of a circle `r`.
fn half_segment(r: f64, d: f64) -> f64 {
    (r * r * acos((r - d) / r) - (r - d) * sqrt(r * r - (r - d) * (r - d))) / 2.0
}

/// A prism 8 high on `outline` with a cylinder of the same height joined about each centre.
fn joined(outline: &[[f64; 2]], rounds: &[(f64, f64)]) -> Brep {
    rounds
        .iter()
        .fold(extrude_xy(polygon(outline), 0.0, 8.0), |b, &(x, r)| {
            union(&b, &cylinder([x, 0.0, 0.0], UP, r, 8.0))
        })
}

fn link(a: f64, b: f64, l: f64) -> Brep {
    let [p, q] = link_side(a, b, l);
    joined(&[p, [p[0], -p[1]], [q[0], -q[1]], q], &[(0.0, a), (l, b)])
}

/// #37278: one side of a link moved in, its rounds joined or drawn. Its large end turns more than
/// half a circle and rounds no corner between the sides, so both ends stay: the strip `d` deep is
/// gone along the side, and beyond each tangent point half the round's segment `d` deep.
#[test]
fn a_link_s_side_moves_between_its_round_ends() {
    let mut bad = Vec::new();
    for (a, b, l, d) in [
        (10.01, 2.83, 49.5, 0.766),
        (12.0, 5.0, 30.0, 1.5),
        (6.0, 6.0, 40.0, 1.0),
    ] {
        let [p, q] = link_side(a, b, l);
        let (under_p, under_q) = ([p[0], -p[1]], [q[0], -q[1]]);
        let drawn = extrude_xy(
            vec![
                line(q, p),
                arc([0.0, 0.0], p, under_p, Sense::Forward),
                line(under_p, under_q),
                arc([l, 0.0], under_q, q, Sense::Forward),
            ],
            0.0,
            8.0,
        );
        for (how, part) in [("joined", link(a, b, l)), ("drawn", drawn)] {
            let side = sqrt(l * l - (a - b) * (a - b));
            let want = vol(&part) - 8.0 * (side * d + half_segment(a, d) + half_segment(b, d));
            let on = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, 4.0];
            if let Some(e) = moved(&part, on, -d, want, Some(6)) {
                bad.push(format!("{a} {b} {how}: {e}"));
            }
        }
    }
    none(&bad);
}

/// A lug 8 thick, its sides at `h` to its axis, its round tip `r` about a point `l` from the flat
/// base, with one side moved in by `d`: its volume where the tip stays (less the strip along the
/// side, cut slanting at the base, and half the round's segment), and where it follows (the
/// triangle of the sides less what the round takes off its corner).
fn lug_volumes(r: f64, l: f64, h: f64, d: f64) -> (f64, f64) {
    let (n, c) = ([sin(h), cos(h)], sin(h) * l + r);
    let round = r * r * (1.0 / tan(h) - (FRAC_PI_2 - h));
    let lug = |d: f64| 8.0 * ((2.0 * c - d) / n[1] * (2.0 * c - d) / (2.0 * n[0]) / 2.0 - round);
    let strip = d * (l + r * n[0]) / n[1] - d * d * tan(h) / 2.0;
    (lug(0.0) - 8.0 * (strip + half_segment(r, d)), lug(d))
}

/// #37278: the round tip of a lug follows a side that moves, drawn with an arc or made by joining
/// a cylinder, wherever the cylinder's seam lies on it.
#[test]
fn a_lug_s_tip_follows_its_side_however_it_was_made() {
    let (r, l, d) = (4.0, 30.0, 0.7);
    let mut bad = Vec::new();
    for degrees in [45.0_f64, 30.0, 10.0] {
        let h = degrees.to_radians();
        let base = (sin(h) * l + r) / cos(h);
        let t = [l + r * sin(h), r * cos(h)];
        let (_, want) = lug_volumes(r, l, h, d);
        for turn in 0..4 {
            let at = |x: f64, y: f64| match turn {
                0 => [x, y],
                1 => [-y, x],
                2 => [-x, -y],
                _ => [y, -x],
            };
            let (foot, head) = (at(0.0, -base), at(0.0, base));
            let (above, below, middle) = (at(t[0], t[1]), at(t[0], -t[1]), at(l, 0.0));
            let drawn = extrude_xy(
                vec![
                    line(foot, below),
                    arc(middle, below, above, Sense::Forward),
                    line(above, head),
                    line(head, foot),
                ],
                0.0,
                8.0,
            );
            let made = union(
                &extrude_xy(polygon(&[foot, below, above, head]), 0.0, 8.0),
                &cylinder([middle[0], middle[1], 0.0], UP, r, 8.0),
            );
            let on = at(t[0] / 2.0, f64::midpoint(base, t[1]));
            for (how, part) in [("drawn", drawn), ("joined", made)] {
                if let Some(e) = moved(&part, [on[0], on[1], 4.0], -d, want, None) {
                    bad.push(format!("{degrees} degrees, turn {turn}, {how}: {e}"));
                }
            }
        }
    }
    none(&bad);
}

/// A lug whose sides are nearly parallel. The tip follows a side moved in by 1.5 at every lean: 8.6 mm
/// at 5 degrees, 21 at 2 and 43 at 1, still on the lug. With a bore in the tip it would leave the bore
/// behind, which would be gone, so the side cuts the tip there; a move of 0.3 at 5 degrees keeps the
/// bore and takes the tip along. The pin cuts the tip at 1 and 2 degrees, bore or none: it does not
/// close so long a corner (`docs/88`, PF8061 and PF9592).
#[test]
fn a_side_whose_round_tip_would_lose_its_bore_cuts_the_tip() {
    let mut bad = Vec::new();
    for (degrees, d) in [(1.0_f64, 1.5), (2.0, 1.5), (5.0, 1.5), (5.0, 0.3)] {
        let (r, l, h) = (5.0, 56.0, degrees.to_radians());
        let base = (sin(h) * l + r) / cos(h);
        let (x, y) = (l + r * sin(h), r * cos(h));
        let (stays, follows) = lug_volumes(r, l, h, d);
        let part = joined(&[[0.0, -base], [x, -y], [x, y], [0.0, base]], &[(l, r)]);
        for bore in [0.0, 2.0] {
            let part = if bore > 0.0 {
                cut(&part, &cylinder([l, 0.0, 0.0], UP, bore, 8.0))
            } else {
                part.clone()
            };
            let follow = bore == 0.0 || d < 1.0;
            let want = if follow { follows } else { stays } - PI * bore * bore * 8.0;
            let on = [x / 2.0, f64::midpoint(base, y), 4.0];
            if let Some(e) = moved(&part, on, -d, want, Some(counts(&part)[0])) {
                bad.push(format!("{degrees} degrees by {}, bore {bore}: {e}", -d));
            }
        }
    }
    none(&bad);
}

/// At every depth up to most of the tip, drawn or joined: the tip follows as far as it has room on the
/// lug, `d / sin(2 h)` back along the other side. Past the lug's base it has none, and what is left is
/// the lug short of the side's new plane, whatever made the tip.
#[test]
fn a_side_cuts_a_tip_that_has_no_room_to_follow_at_every_depth() {
    let (r, l) = (5.0, 56.0);
    let mut bad = Vec::new();
    for degrees in [0.5_f64, 1.0] {
        let h = degrees.to_radians();
        let base = (sin(h) * l + r) / cos(h);
        let (x, y) = (l + r * sin(h), r * cos(h));
        let drawn = extrude_xy(
            vec![
                line([0.0, -base], [x, -y]),
                arc([l, 0.0], [x, -y], [x, y], Sense::Forward),
                line([x, y], [0.0, base]),
                line([0.0, base], [0.0, -base]),
            ],
            0.0,
            8.0,
        );
        let made = joined(&[[0.0, -base], [x, -y], [x, y], [0.0, base]], &[(l, r)]);
        for d in [0.01, 0.3, 1.5, 4.0, 7.0] {
            let (stays, follows) = lug_volumes(r, l, h, d);
            let room = l + r * sin(h) - d / sin(2.0 * h) * cos(h) > 0.0;
            let want = if room { follows } else { stays };
            let on = [x / 2.0, f64::midpoint(base, y), 4.0];
            for (how, part) in [("drawn", &drawn), ("joined", &made)] {
                if let Some(e) = moved(part, on, -d, want, None) {
                    bad.push(format!("{degrees} degrees by {}, {how}: {e}", -d));
                }
            }
        }
    }
    none(&bad);
}

/// A side moved in until a hole beside it breaks out: the hole's outline is gone from the top
/// however the corner's round is taken, so the round follows the side as any fillet does.
#[test]
fn a_round_still_follows_a_side_that_opens_a_hole() {
    let plate = fillet(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &[[40.0, 30.0, 5.0]],
        5.0,
    );
    let part = cut(&plate, &cylinder([38.0, 12.0, -1.0], UP, 1.0, 12.0));
    // the part of the hole short of x = 37.5
    let notch = acos(0.5) - 0.5 * sqrt(0.75);
    let want = 10.0 * (37.5 * 30.0 - (1.0 - FRAC_PI_4) * 25.0 - notch);
    assert_eq!(moved(&part, [40.0, 5.0, 5.0], -2.5, want, None), None);
}

/// A bar over the rail of a link's small end, part of its height: the end stays as it does without
/// the bar (row PF9819). Moving the other side, the bar adds what it adds to the link at rest.
#[test]
fn a_bar_over_a_link_s_small_end_does_not_stop_its_side() {
    let mut bad = Vec::new();
    for (a, b, l) in [(10.01, 2.83, 49.5), (12.0, 5.0, 30.0)] {
        let [p, q] = link_side(a, b, l);
        let whole = link(a, b, l);
        let bar = block([q[0] - 0.3, q[1] - 0.5, 3.0], [0.6, 1.5, 2.0]);
        let part = union(&whole, &bar);
        let on = [(p[0] + q[0]) / 2.0, -(p[1] + q[1]) / 2.0, 4.0];
        for d in [-0.3, 0.3] {
            let want = vol(&offset_at(&whole, &[(on, d)]).unwrap()) + vol(&part) - vol(&whole);
            if let Some(e) = moved(&part, on, d, want, None) {
                bad.push(format!("{a} {b} by {d}: {e}"));
            }
        }
    }
    none(&bad);
}

/// A link's small round end stays when a side moves, and stays too when a hole through the edge
/// between that side and the large end parts the two: drilled and moved, or moved and drilled,
/// it is one body.
#[test]
fn a_hole_at_a_link_s_large_end_does_not_move_its_small_end() {
    let (a, b, l, d) = (8.584, 2.458, 43.118, 0.272);
    let [p, q] = link_side(a, b, l);
    let on = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, 4.0];
    let hole = cylinder([0.0, a, -1.0], UP, 0.15 * a, 10.0);
    let part = link(a, b, l);
    let last = cut(&offset_at(&part, &[(on, -d)]).unwrap(), &hole);
    let first = offset_at(&cut(&part, &hole), &[(on, -d)]).unwrap();
    // SolidCraft 0.70.0's own answer, to the digits its test gives
    assert!((vol(&last) - 4734.703).abs() < 2e-3, "{}", vol(&last));
    assert_eq!(wrong(&last, vol(&last), 1e-9), None);
    assert_eq!(wrong(&first, vol(&last), 1e-9), None);
    assert_eq!(counts(&first), counts(&last));
}

/// The same drilled link with its upright edges cut in two half way up: the side's with the hole, the
/// hole's with the large round and the other side's with it, each loop begun with the lower piece or
/// the upper. The body is the same, so the side moves to the same body.
#[test]
fn a_drilled_link_s_side_moves_alike_with_its_edges_cut_in_two() {
    let (a, b, l, d) = (8.584, 2.458, 43.118, 0.272);
    let bore = 0.15 * a;
    let [p, q] = link_side(a, b, l);
    let on = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, 4.0];
    let hole = cylinder([0.0, a, -1.0], UP, bore, 10.0);
    let part = cut(&link(a, b, l), &hole);
    let want = vol(&cut(
        &offset_at(&link(a, b, l), &[(on, -d)]).unwrap(),
        &hole,
    ));
    // a cylinder's radius, a plane's none, smaller first
    let between = |e: Edge<'_>| {
        let mut of: Vec<f64> = e
            .fins()
            .map(|n| match part.face(n.face).unwrap().surface() {
                Surface::Cylinder(c) => c.radius().mm(),
                _ => 0.0,
            })
            .collect();
        of.sort_by(f64::total_cmp);
        of
    };
    let rise = |e: Edge<'_>| e.end().point().z - e.start().point().z;
    let mut bad = Vec::new();
    for order in 0..8 {
        let mut draft = part.edit();
        for (bit, pair) in [(1, [0.0, bore]), (2, [bore, a]), (4, [0.0, a])] {
            let found: Vec<Edge<'_>> = part
                .edges()
                .filter(|&e| {
                    let of = between(e);
                    rise(e).abs() > 7.9 && (0..2).all(|i| (of[i] - pair[i]).abs() < 1e-9)
                })
                .collect();
            let [e] = found[..] else {
                panic!("{} edges between {pair:?}", found.len());
            };
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!("a curve");
            };
            let (_, rest) = draft.split_edge(e.id(), interval.mid()).unwrap();
            let upper = order & bit != 0;
            let first = if (rise(e) > 0.0) == upper {
                rest
            } else {
                e.id()
            };
            for n in e.fins() {
                draft.edit_face(n.face, |r| {
                    for lp in &mut r.loops {
                        if let Some(i) = lp.uses.iter().position(|u| u.edge == first) {
                            lp.uses.rotate_left(i);
                        }
                    }
                });
            }
        }
        let split = draft.finish(&Document::default()).unwrap().0;
        if let Some(e) = moved(&split, on, -d, want, Some(counts(&part)[0])) {
            bad.push(format!("order {order}: {e}"));
        }
    }
    none(&bad);
}

/// What a round of 2 lays over a pin 0.4 in radius whose middle is `off` from the wall, up to
/// `cap` high.
fn under_round(off: f64, cap: f64) -> f64 {
    let n = 20_000;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let a = (f64::from(i) + 0.5) * step;
            let t = off - 0.4 * cos(a);
            let height: f64 = if t < 2.0 {
                2.0 - sqrt(4.0 - (2.0 - t) * (2.0 - t))
            } else {
                0.0
            };
            2.0 * 0.16 * sin(a) * sin(a) * height.min(cap) * step
        })
        .sum()
}

/// A sheet 3 thick and 20 wide bent with 2 inside and 5 outside, a pin or a hole on its flat
/// 2.45 from the upright leg: the leg's inner face moves and the inner round rolls over them. The
/// leg gains `17 x 20 d`.
#[test]
fn a_bend_that_follows_its_leg_over_a_pin_or_a_hole_keeps_it() {
    let disc = PI * 0.16;
    let c = [5.0, 5.0];
    let bent = sheet(
        vec![
            line([5.0, 0.0], [30.0, 0.0]),
            line([30.0, 0.0], [30.0, 3.0]),
            line([30.0, 3.0], [5.0, 3.0]),
            arc(c, [5.0, 3.0], [3.0, 5.0], Sense::Reversed),
            line([3.0, 5.0], [3.0, 20.0]),
            line([3.0, 20.0], [0.0, 20.0]),
            line([0.0, 20.0], [0.0, 5.0]),
            arc(c, [0.0, 5.0], [5.0, 0.0], Sense::Forward),
        ],
        20.0,
    );
    let whole = 20.0 * (15.0 * 3.0 + 25.0 * 3.0 + PI * 21.0 / 4.0);
    assert!(rel(vol(&bent), whole) < 1e-9);
    let mut bad = Vec::new();
    // a pin's height, or none; a hole's depth
    for (name, pin, deep) in [
        ("tall pin", Some(6.0), 0.0),
        ("low pin", Some(0.3), 0.0),
        ("blind hole", None, 2.0),
        ("through hole", None, 3.0),
    ] {
        let at = |z: f64, h: f64| cylinder([5.45, 10.0, z], UP, 0.4, h);
        let part = match pin {
            Some(h) => union(&bent, &at(2.0, h + 1.0)),
            None if deep < 3.0 => cut(&bent, &at(3.0 - deep, deep + 1.0)),
            None => cut(&bent, &at(-1.0, 5.0)),
        };
        for d in [-0.6, 0.6, 1.0, 1.4, 1.8] {
            let adds = match pin {
                Some(h) => disc * h - under_round(2.45 - d, h),
                None => -disc * deep - under_round(2.45 - d, f64::MAX),
            };
            let want = whole + 340.0 * d + adds;
            let got = match offset_at(&part, &[([3.0, 5.0, 15.0], d)]) {
                Err(e) => Some(format!("{e:?}")),
                Ok(b) => wrong(&b, want, 5e-8),
            };
            if let Some(e) = got {
                bad.push(format!("{name} by {d}: {e}"));
            }
        }
    }
    none(&bad);
}

/// A loft from a circle `a` at the origin to a circle `b` centred at `(lean, 0, height)`, its
/// wall `t` thick inside.
#[derive(Debug, Clone, Copy)]
struct Leaning {
    a: f64,
    b: f64,
    height: f64,
    lean: f64,
    t: f64,
}

/// The wall's volume. The plane touching the loft along the ruling at the angle `q` meets the
/// height `z` in the line `h = c cos q + r` from the axis, with the circle's centre `c` and radius
/// `r` there, and leans by `g = dh/dz`, the same at every height. Moved in by `t` it moves by
/// `t sqrt(1 + g^2)`. What the lines bound at `z` has half the integral of `h^2 - h'^2` for its
/// area while `h + h'' > 0`, a quadratic in `z`: Simpson's rule sums it exactly.
fn wall_volume(s: Leaning) -> f64 {
    let (lean, taper) = (s.lean / s.height, (s.b - s.a) / s.height);
    let steps = 4000_u32;
    let ring = |z: f64| {
        let (c, r) = (lean * z, s.a + taper * z);
        let mut inside = 0.0;
        for i in 0..steps {
            let q = 2.0 * PI * f64::from(i) / f64::from(steps);
            let (sin, cos) = (sin(q), cos(q));
            let g = lean * cos + taper;
            let slant = sqrt(1.0 + g * g);
            // `slant`'s first two derivatives in `q`
            let d1 = -g * lean * sin / slant;
            let d2 = ((lean * sin) * (lean * sin) - g * lean * cos) / slant - d1 * d1 / slant;
            let h = c * cos + r - s.t * slant;
            let h1 = -c * sin - s.t * d1;
            let h2 = -c * cos - s.t * d2;
            assert!(h + h2 > 0.0, "{s:?}: the inside folds");
            inside += 0.5 * (h * h - h1 * h1) * 2.0 * PI / f64::from(steps);
        }
        PI * r * r - inside
    };
    (ring(0.0) + 4.0 * ring(0.5 * s.height) + ring(s.height)) * s.height / 6.0
}

/// The loft shelled open at both ends: what is wrong with it.
fn leaning_shell(s: Leaning) -> Option<String> {
    let ends = [([0.0; 3], s.a), ([s.lean, 0.0, s.height], s.b)];
    let sections = ends.map(|(o, r)| Section::new(at(o), circle([0.0, 0.0], r)));
    let body = match with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx)) {
        Ok(d) => d.body,
        Err(e) => return Some(format!("{s:?}: loft {e:?}")),
    };
    let out = match shelled(&body, &ends.map(|(o, _)| o), s.t) {
        Ok(b) => b,
        Err(e) => return Some(format!("{s:?}: {e:?}")),
    };
    wrong(&out, wall_volume(s), 1e-6).map(|e| format!("{s:?}: {e}"))
}

/// #36906: ruled lofts from a circle to a circle moved sideways, shelled open at both ends. The
/// wall's offset touches the side of its patch at the wall's joint and half way round.
#[test]
fn leaning_lofts_are_shelled() {
    let bad: Vec<String> = [
        (10.0, 5.0, 8.0, 3.0, 0.5),
        (10.0, 8.0, 8.0, 3.0, 0.5),
        (20.0, 16.0, 16.0, 6.0, 4.0),
        (30.0, 33.0, 24.0, 9.0, 3.0),
        (49.24, 16.73, 88.66, 0.93, 1.44),
        (5.0, 10.0, 3.0, 5.0, 0.1),
        (34.25, 12.04, 54.94, 14.47, 3.245),
        (34.25, 12.04, 54.94, 14.47, 3.525),
        (34.25, 12.04, 54.94, 14.47, 3.605),
        (34.25, 12.04, 54.94, 14.47, 4.005),
    ]
    .into_iter()
    .filter_map(|(a, b, height, lean, t)| {
        leaning_shell(Leaning {
            a,
            b,
            height,
            lean,
            t,
        })
    })
    .collect();
    none(&bad);
}

/// #38250: the underside of a plate with rounded uprights moved out. A boss stands near a corner
/// and the round at its foot runs past the corner's edge. The move adds the plate's outline times
/// the distance, whatever the round above looks like.
#[test]
fn a_plate_s_underside_moves_out_below_a_round_that_runs_past_its_corner() {
    let (length, width, corner, out) = (51.22, 41.36, 10.46, 1.017);
    let (x, y) = (length / 2.0, width / 2.0);
    let plate = fillet(
        &block([-x, -y, 0.0], [length, width, 11.93]),
        &[
            [x, y, 5.965],
            [x, -y, 5.965],
            [-x, y, 5.965],
            [-x, -y, 5.965],
        ],
        corner,
    );
    let boss = cylinder([19.928, -14.998, 11.93], UP, 2.56, 13.31);
    let part = fillet(&union(&plate, &boss), &[[17.368, -14.998, 11.93]], 2.421);
    let want = vol(&part) + (length * width - (4.0 - PI) * corner * corner) * out;
    assert_eq!(moved(&part, [0.0; 3], out, want, None), None);
}

/// The convex outline `corners`, counterclockwise, with every side moved in by `d`.
fn moved_in(corners: &[[f64; 2]], d: f64) -> Vec<[f64; 2]> {
    let n = corners.len();
    // each side as its unit direction, and its height along the normal to the left of it
    let side = |i: usize| {
        let (a, b) = (corners[i % n], corners[(i + 1) % n]);
        let (x, y) = (b[0] - a[0], b[1] - a[1]);
        let l = sqrt(x * x + y * y);
        ([x / l, y / l], (x * a[1] - y * a[0]) / l + d)
    };
    (0..n)
        .map(|i| {
            let ((u, h), (v, g)) = (side(i + n - 1), side(i));
            let cross = u[0] * v[1] - u[1] * v[0];
            [(h * v[0] - g * u[0]) / cross, (h * v[1] - g * u[1]) / cross]
        })
        .collect()
}

/// #38105: blocks 20 high with two turned slots whose walls leave two pieces beside each other
/// that both close up in the hollow. Shelled 2 with the top open, the block less its hollow is
/// left: the outline moved in by the wall less each slot moved out by it.
#[test]
fn two_short_walls_beside_each_other_are_hollowed() {
    let wall = 2.0;
    let mut bad = Vec::new();
    for ((l, w), slots, by_hand) in [
        (
            (30.0, 24.0),
            [
                (
                    [
                        [36.485_281_374_238_57, 8.585_786_437_626_904],
                        [26.585_786_437_626_908, 18.485_281_374_238_57],
                        [19.514_718_625_761_432, 11.414_213_562_373_096],
                        [29.414_213_562_373_092, 1.514_718_625_761_43],
                    ],
                    8.0,
                    2.0,
                ),
                (
                    [
                        [37.178_971_916_400_32, 3.971_154_365_443_589_5],
                        [30.338_569_049_886_95, 22.765_006_781_161_76],
                        [22.821_028_083_599_68, 20.028_845_634_556_41],
                        [29.661_430_950_113_05, 1.234_993_218_838_24],
                    ],
                    8.0,
                    2.0,
                ),
            ],
            5651.458,
        ),
        (
            (28.0, 28.0),
            [
                (
                    [[-10.0, 2.0], [10.0, 2.0], [10.0, 12.0], [-10.0, 12.0]],
                    6.0,
                    2.0,
                ),
                (
                    [
                        [25.1311, -1.048152],
                        [8.159862, 9.533771],
                        [2.8689, 1.048152],
                        [19.840138, -9.533771],
                    ],
                    6.0,
                    2.0,
                ),
            ],
            5963.378,
        ),
    ] {
        let outline = [[0.0, 0.0], [l, 0.0], [l, w], [0.0, w]];
        let mut body = extrude_xy(polygon(&outline), 0.0, 20.0);
        let mut hollow = extrude_xy(polygon(&moved_in(&outline, wall)), wall, 20.0);
        for (slot, z, h) in slots {
            body = cut(&body, &extrude_xy(polygon(&slot), z, z + h));
            let out = polygon(&moved_in(&slot, -wall));
            hollow = cut(&hollow, &extrude_xy(out, z - wall, z + h + wall));
        }
        let want = vol(&body) - vol(&hollow);
        assert!((want - by_hand).abs() < 1e-3, "{want}, not {by_hand}");
        match shelled(&body, &[[l / 2.0, w / 2.0, 20.0]], wall) {
            Err(e) => bad.push(format!("{l} x {w}: {e:?}")),
            Ok(b) => bad.extend(wrong(&b, want, 1e-9).map(|e| format!("{l} x {w}: {e}"))),
        }
    }
    none(&bad);
}

/// #37380: a block with a round of 0.3 along a tunnel's rim, up the tunnel's side and over its
/// arch, on a wall turned 3 degrees from square: over the arch the ball rolls along an ellipse.
/// The top, the far side and the floor each move in 0.01 past the round, and a shell of 0.1 is
/// made beside it. (The part from the app has a tunnel that climbs as well, whose round is not
/// made here yet.)
#[test]
fn faces_beside_a_round_on_a_slanting_tunnel_rim_move_in() {
    let t = tan(3.0_f64.to_radians());
    let wall = |y: f64| -(y + 1.0) * t;
    let whole = extrude_xy(
        polygon(&[
            [wall(-2.2), -2.2],
            [1.5, -2.2],
            [1.5, 2.0],
            [wall(2.0), 2.0],
        ]),
        0.0,
        5.0,
    );
    let (big, spring) = (3.0, 1.2);
    let tunnel = extrude_in(
        &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        vec![
            line([0.0, -1.0], [0.0, spring]),
            arc(
                [-big, spring],
                [0.0, spring],
                [-big, spring + big],
                Sense::Forward,
            ),
            line([-big, spring + big], [-6.0, spring + big]),
            line([-6.0, spring + big], [-6.0, -1.0]),
            line([-6.0, -1.0], [0.0, -1.0]),
        ],
        Vec::new(),
        -3.0,
        3.0,
    );
    let sharp = cut(&whole, &tunnel);
    let arch = |y: f64| spring + sqrt(big * big - (y + big) * (y + big));
    let r = 0.3;
    let part = fillet(
        &sharp,
        &[[wall(0.0), 0.0, 0.6], [wall(-1.0), -1.0, arch(-1.0)]],
        r,
    );
    assert!(vol(&part) < vol(&sharp));
    // the floor's corner between the tunnel's side and the wall, 93 degrees
    let a = 93.0_f64.to_radians();
    let off = r * r * (1.0 / tan(a / 2.0) - (PI - a) / 2.0);
    let d = 0.01;
    let mut bad = Vec::new();
    for (name, on, taken) in [
        ("top", [1.0, 1.0, 5.0], d * (6.3 + 3.78 * t)),
        (
            "side",
            [1.0, 2.0, 1.0],
            5.0 * (d * (1.5 + 3.0 * t) - d * d * t / 2.0),
        ),
        ("floor", [1.0, 1.0, 0.0], d * (3.0 + 4.0 * t - off)),
    ] {
        if let Some(e) = moved(&part, on, -d, vol(&part) - taken, None) {
            bad.push(format!("{name}: {e}"));
        }
    }
    match shelled(&part, &[[1.5, 1.0, 1.0]], 0.1) {
        Err(e) => bad.push(format!("shell: {e:?}")),
        Ok(b) => {
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
            if !(report.is_clean() && report.class == Class::Solid) {
                bad.push(format!("shell: {report:?}"));
            }
            println!("the shell has {}", vol(&b));
        }
    }
    none(&bad);
}

/// A plate with one upright round and a boss on it that nearly reaches both sides of that corner,
/// `gap` clear of them, apart from the round and joined to no side: the round is a corner's, and
/// follows the side.
#[test]
fn a_boss_near_a_corner_does_not_hold_its_round_back() {
    let mut bad = Vec::new();
    for gap in [0.004, 0.006] {
        let plate = fillet(
            &block([0.0; 3], [40.0, 30.0, 10.0]),
            &[[40.0, 30.0, 5.0]],
            5.0,
        );
        let at = [40.0 - 8.0 - gap, 30.0 - 8.0 - gap, 10.0];
        let part = union(&plate, &cylinder(at, UP, 8.0, 5.0));
        let want = 10.0 * (39.998 * 30.0 - 25.0 * (1.0 - FRAC_PI_4)) + 320.0 * PI;
        if let Some(e) = moved(&part, [40.0, 5.0, 5.0], -0.002, want, None) {
            bad.push(format!("{gap}: {e}"));
        }
    }
    none(&bad);
}

/// A link's small round end asked itself is a new radius, as any round's, smaller by what it moves
/// out: it stays tangent to both sides, and only what it takes off their corner changes.
#[test]
fn a_link_s_small_end_asked_itself_is_a_new_radius() {
    let (a, b, l) = (12.0, 5.0, 30.0);
    let part = link(a, b, l);
    let h = asin((a - b) / l);
    let takes = |r: f64| 8.0 * r * r * (1.0 / tan(h) - (FRAC_PI_2 - h));
    let mut bad = Vec::new();
    for d in [0.5, -0.5] {
        let want = vol(&part) + takes(b) - takes(b - d);
        if let Some(e) = moved(&part, [l + b, 0.0, 4.0], d, want, None) {
            bad.push(format!("by {d}: {e}"));
        }
    }
    none(&bad);
}

/// Two rounded corners beside the side that moves in, a bore at one of them that its round would
/// pass: that round stays and is cut, the other follows.
#[test]
fn only_the_round_that_would_pass_the_bore_is_cut() {
    let plate = fillet(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &[[40.0, 30.0, 5.0], [40.0, 0.0, 5.0]],
        5.0,
    );
    let mut bad = Vec::new();
    for y in [28.0, 2.0] {
        let part = cut(&plate, &cylinder([38.0, y, -1.0], UP, 0.2, 12.0));
        // what a round that stays takes off the corner up to the side's new plane, 3.5 past its axis
        let cut_off = 17.5 - (3.5 * sqrt(25.0 - 3.5 * 3.5) + 25.0 * asin(3.5 / 5.0)) / 2.0;
        let want = 10.0 * (38.5 * 30.0 - 25.0 * (1.0 - FRAC_PI_4) - cut_off - PI * 0.04);
        if let Some(e) = moved(&part, [40.0, 15.0, 5.0], -1.5, want, None) {
            bad.push(format!("bore at {y}: {e}"));
        }
    }
    none(&bad);
}

/// A pin on a lug's tip in place of a bore: it is never dropped without a word.
#[test]
fn a_pin_on_a_tip_is_not_lost() {
    let (r, l, h, d) = (5.0, 56.0, 5.0_f64.to_radians(), 1.5);
    let base = (sin(h) * l + r) / cos(h);
    let (x, y) = (l + r * sin(h), r * cos(h));
    let lug = joined(&[[0.0, -base], [x, -y], [x, y], [0.0, base]], &[(l, r)]);
    let part = union(&lug, &cylinder([l, 0.0, 8.0], UP, 2.0, 4.0));
    let got = offset_at(&part, &[([x / 2.0, f64::midpoint(base, y), 4.0], -d)]);
    println!("the pin: {:?}", got.as_ref().map(vol));
    if let Ok(b) = got {
        assert_eq!(wrong(&b, lug_volumes(r, l, h, d).0 + 16.0 * PI, 1e-9), None);
    }
}

/// The block of 28 x 28 with its two slots cut in either order, and seen in a mirror: which wall
/// stays does not hang on how the faces are numbered.
#[test]
fn short_walls_do_not_hang_on_the_faces_numbers() {
    let slots = [
        [[-10.0, 2.0], [10.0, 2.0], [10.0, 12.0], [-10.0, 12.0]],
        [
            [25.1311, -1.048152],
            [8.159862, 9.533771],
            [2.8689, 1.048152],
            [19.840138, -9.533771],
        ],
    ];
    let outline = [[0.0, 0.0], [28.0, 0.0], [28.0, 28.0], [0.0, 28.0]];
    let mut bad = Vec::new();
    for mirrored in [false, true] {
        let seen = |p: &[[f64; 2]; 4]| {
            let mut q = *p;
            if mirrored {
                q = q.map(|[x, y]| [28.0 - x, y]);
                q.reverse();
            }
            q
        };
        for order in [[0, 1], [1, 0]] {
            let mut body = extrude_xy(polygon(&outline), 0.0, 20.0);
            for i in order {
                body = cut(&body, &extrude_xy(polygon(&seen(&slots[i])), 6.0, 8.0));
            }
            let mut hollow = extrude_xy(polygon(&moved_in(&outline, 2.0)), 2.0, 20.0);
            for slot in &slots {
                let out = polygon(&moved_in(&seen(slot), -2.0));
                hollow = cut(&hollow, &extrude_xy(out, 4.0, 10.0));
            }
            let want = vol(&body) - vol(&hollow);
            let what = format!("mirrored {mirrored}, order {order:?}");
            match shelled(&body, &[[14.0, 14.0, 20.0]], 2.0) {
                Err(e) => bad.push(format!("{what}: {e:?}")),
                Ok(b) => bad.extend(wrong(&b, want, 1e-9).map(|e| format!("{what}: {e}"))),
            }
        }
    }
    none(&bad);
}

/// A tie: the two flanks of a ridge 1 high on a flat side close at one distance, 2.414, and leave
/// that side alone between them. Past it the hollow is the plain block's.
#[test]
fn two_flanks_that_close_together_both_go() {
    let outline = [
        [0.0, 0.0],
        [14.0, 0.0],
        [15.0, -1.0],
        [16.0, 0.0],
        [30.0, 0.0],
        [30.0, 24.0],
        [0.0, 24.0],
    ];
    let body = extrude_xy(polygon(&outline), 0.0, 20.0);
    let want = 20.0 * 721.0 - 24.0 * 18.0 * 17.0;
    let got = shelled(&body, &[[15.0, 12.0, 20.0]], 3.0);
    assert_eq!(wrong(&got.unwrap(), want, 1e-9), None);
}

/// A tie between planes that face apart: a slot's symmetric corner halfway between the block's side
/// and another slot. Its two short walls close at one distance, 1, where those two planes meet, and
/// past it there is no hollow between them.
#[test]
fn two_short_walls_that_close_together_between_walls_that_cross_are_hollowed() {
    let outline = [[0.0, 0.0], [30.0, 0.0], [30.0, 24.0], [0.0, 24.0]];
    let slots: [&[[f64; 2]]; 2] = [
        &[[-10.0, 2.0], [10.0, 2.0], [10.0, 12.0], [-10.0, 12.0]],
        &[
            [4.0, 1.0],
            [9.0, -4.0],
            [40.0, -4.0],
            [40.0, 6.0],
            [9.0, 6.0],
        ],
    ];
    let mut body = extrude_xy(polygon(&outline), 0.0, 20.0);
    let mut hollow = extrude_xy(polygon(&moved_in(&outline, 2.0)), 2.0, 20.0);
    for slot in slots {
        body = cut(&body, &extrude_xy(polygon(slot), 6.0, 8.0));
        hollow = cut(
            &hollow,
            &extrude_xy(polygon(&moved_in(slot, -2.0)), 4.0, 10.0),
        );
    }
    let want = vol(&body) - vol(&hollow);
    let got = shelled(&body, &[[15.0, 12.0, 20.0]], 2.0);
    assert_eq!(wrong(&got.unwrap(), want, 1e-9), None);
    // The hollow alone: every face but the top moved in by one Offset Face (row PF9262).
    let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 19.0);
    let asks: Vec<_> = body
        .faces()
        .filter(|f| !top(f))
        .map(|f| (f.id(), scx_num::units::Length::from_mm(-2.0)))
        .collect();
    let got =
        with_cx(|cx| scx_offset::offset_faces(&body, &asks, scx_offset::Join::Extend, cx)).unwrap();
    assert_eq!(wrong(&got.body, vol(&hollow), 1e-9), None);
}

/// A round of a convex edge made by a cut: its surface keeps the tool's sense, with the part on the
/// other side of it. It follows, and is cut where it has no room to, as one made by joining is.
#[test]
fn a_lug_s_tip_made_by_a_cut_follows_or_is_cut_as_any_other() {
    let (r, l, h) = (5.0, 56.0, 1.0_f64.to_radians());
    let base = (sin(h) * l + r) / cos(h);
    let (x, y) = (l + r * sin(h), r * cos(h));
    let long = extrude_xy(
        polygon(&[
            [0.0, -base],
            [l + r + 3.0, -base],
            [l + r + 3.0, base],
            [0.0, base],
        ]),
        0.0,
        8.0,
    );
    let around = cut(
        &extrude_xy(
            polygon(&[[-1.0, -20.0], [80.0, -20.0], [80.0, 20.0], [-1.0, 20.0]]),
            -1.0,
            9.0,
        ),
        &extrude_xy(
            vec![
                line([-2.0, -base - 2.0 * tan(h)], [x, -y]),
                arc([l, 0.0], [x, -y], [x, y], Sense::Forward),
                line([x, y], [-2.0, base + 2.0 * tan(h)]),
                line([-2.0, base + 2.0 * tan(h)], [-2.0, -base - 2.0 * tan(h)]),
            ],
            -2.0,
            10.0,
        ),
    );
    let part = cut(&long, &around);
    let on = [x / 2.0, f64::midpoint(base, y), 4.0];
    assert_eq!(
        moved(&part, on, -1.5, lug_volumes(r, l, h, 1.5).1, None),
        None
    );
    assert_eq!(
        moved(&part, on, -2.5, lug_volumes(r, l, h, 2.5).0, None),
        None
    );
}
