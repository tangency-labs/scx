// Written for solidcorex. Apache-2.0.
//! Shells open at a face whose edge is rounded, between curved sides (row `PF9303`, the pin's
//! #35927, `a_quarter_ring_with_a_rounded_open_end_shells`). The round is tangent to the open
//! face, so its inset ends a wall short of it, and the cavity goes on to the opening under a flat
//! step. The step ends on each side in the arc its plane cuts the side in. Every volume is
//! integrated here from the walls' own equations.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::math::{Affine, Point3, Vec3};
use scx_num::vector2d::Point2;
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};

use crate::sc_b11::{
    at, block, common, cut, cylinder, edge_at, extrude_in, face_at, fillet, frame, mm, p3, polygon,
    rel, sound, sphere, vol, with_cx,
};

/// Simpson's rule on `n` steps.
fn sum(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + f64::from(i) * h))
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// How far a round of radius `r` stands under the top at the depth `s` behind the open face.
fn under(r: f64, s: f64) -> f64 {
    let c = (r - s).max(0.0);
    r - (r * r - c * c).sqrt()
}

/// `f` summed over the depths `0` to `to`, taken along the arc of a round of radius `r` that begins
/// at `from` (its slope is upright there), then straight.
fn over_depths(from: f64, r: f64, to: f64, f: impl Fn(f64) -> f64) -> f64 {
    sum(0.0, PI / 2.0, |a| {
        f(from + r * (1.0 - fmath::cos(a))) * r * fmath::sin(a)
    }) + sum(from + r, to, &f)
        + if from > 0.0 { sum(0.0, from, &f) } else { 0.0 }
}

/// Shells `b`, open at the face at `open`, as it lies and turned; each must be clean and have the
/// volume `want`.
fn holds(case: &str, b: &Brep, open: [f64; 3], t: f64, want: f64, misses: &mut Vec<String>) {
    let open = face_at(b, open);
    let axis = Vec3::new(1.0, 2.0, 0.5) * (1.0 / 5.25_f64.sqrt());
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), axis, 0.7).unwrap();
    let turned = with_cx(|cx| {
        let mut d = b.edit();
        d.transform(&turn, cx.doc).unwrap();
        d.finish(cx.doc).unwrap().0
    });
    for (how, b) in [("upright", b), ("turned", &turned)] {
        let made = match with_cx(|cx| shell(b, &[open], mm(-t), Join::Extend, cx)) {
            Ok(d) => d.body,
            Err(e) => {
                misses.push(format!("{case} wall {t} {how}: {e:?}"));
                continue;
            }
        };
        let got = vol(&made);
        let r = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
        if (got - want).abs() > 1e-8 * want || !r.is_clean() || r.class != Class::Solid {
            misses.push(format!(
                "{case} wall {t} {how}: {got} for {want}, {:?} {:?} {:?}",
                r.class, r.list, r.undecided
            ));
        }
    }
}

/// The slice `y0 <= y <= y0 + 4` of a tube about z, its bore 8, its outside `outer`, between z 0
/// and 12.5, rounded by `r` along the top of its end at `y0`.
fn slice(outer: &Brep, y0: f64, r: f64) -> Brep {
    let b = common(&block([0.0, y0, 0.0], [40.0, 4.0, 12.5]), outer);
    let b = cut(&b, &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 8.0, 20.0));
    fillet(&b, &[[15.0, y0, 12.5]], r)
}

/// The volume of the shell of [`slice`]: `outer(z)` the outside's radius at the height `z`, and
/// `inset(z)` its inset's.
fn slice_wall([y0, r, t]: [f64; 3], outer: impl Fn(f64) -> f64, inset: impl Fn(f64) -> f64) -> f64 {
    let across = |s: f64, bore: f64, out: f64| {
        let y = y0 + s;
        (out * out - y * y).sqrt() - (bore * bore - y * y).sqrt()
    };
    let solid = over_depths(0.0, r, 4.0, |s| {
        sum(0.0, 12.5 - under(r, s), |z| across(s, 8.0, outer(z)))
    });
    let hollow = over_depths(t, r - t, 4.0 - t, |s| {
        let top = 12.5 - t - under(r - t, (s - t).max(0.0));
        sum(t, top, |z| across(s, 8.0 + t, inset(z)))
    });
    solid - hollow
}

const ENDS: [f64; 3] = [-2.0, 0.0, 3.0];
const WALLS: [f64; 2] = [0.2, 1.4];

/// The end of a tube between two round walls, about one axis: arcs of circles.
#[test]
fn a_rounded_open_end_between_two_cylinders_shells() {
    let mut misses = Vec::new();
    let tube = cylinder([0.0; 3], [0.0, 0.0, 1.0], 25.0, 12.5);
    for y0 in ENDS {
        let b = slice(&tube, y0, 1.5);
        for t in WALLS {
            let want = slice_wall([y0, 1.5, t], |_| 25.0, |_| 25.0 - t);
            let case = format!("tube at {y0}");
            holds(&case, &b, [15.0, y0, 6.0], t, want, &mut misses);
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

/// A cone and a ball for the outside: the step's plane cuts each in a circle too.
#[test]
fn a_rounded_open_end_beside_a_cone_or_a_ball_shells() {
    let mut misses = Vec::new();
    let cone = with_cx(|cx| {
        scx_make::cone(&at([0.0; 3]), [mm(25.0), mm(22.0)], mm(12.5), cx)
            .unwrap()
            .body
    });
    let lean = (1.0 + (3.0_f64 / 12.5) * (3.0 / 12.5)).sqrt();
    let ball = sphere([0.0, 0.0, 3.0], 25.0);
    for y0 in ENDS {
        let coned = slice(&cone, y0, 1.5);
        let balled = slice(&ball, y0, 1.5);
        for t in WALLS {
            let r = |z: f64| 25.0 - 3.0 / 12.5 * z;
            let want = slice_wall([y0, 1.5, t], r, |z| r(z) - t * lean);
            let case = format!("cone at {y0}");
            holds(&case, &coned, [15.0, y0, 6.0], t, want, &mut misses);
            let r = |big: f64| move |z: f64| (big * big - (z - 3.0) * (z - 3.0)).sqrt();
            let want = slice_wall([y0, 1.5, t], r(25.0), r(25.0 - t));
            let case = format!("ball at {y0}");
            holds(&case, &balled, [15.0, y0, 6.0], t, want, &mut misses);
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

/// A top that slopes along the open end: the step slopes with it and cuts the round walls in
/// ellipses.
#[test]
fn a_rounded_open_end_under_a_sloping_top_shells() {
    let mut misses = Vec::new();
    let (slope, lean) = (0.2, 1.04_f64.sqrt());
    for y0 in ENDS {
        let up = frame([0.0, y0 + 4.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let outline = [[0.0, 0.0], [40.0, 0.0], [40.0, 20.5], [0.0, 12.5]];
        let wedge = extrude_in(&up, polygon(&outline), vec![], 0.0, 4.0);
        let b = common(
            &wedge,
            &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 25.0, 30.0),
        );
        let b = cut(&b, &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 8.0, 30.0));
        let b = fillet(&b, &[[15.0, y0, 15.5]], 1.5);
        for t in WALLS {
            // the height summed across, `low` its floor and `down` how far under the top
            let layer = |s: f64, [bore, out]: [f64; 2], low: f64, down: f64| {
                let y = y0 + s;
                let ends = [bore, out].map(|r| (r * r - y * y).sqrt());
                let mid = 0.5 * (ends[0] + ends[1]);
                (ends[1] - ends[0]) * (12.5 + slope * mid - down * lean - low)
            };
            let solid = over_depths(0.0, 1.5, 4.0, |s| layer(s, [8.0, 25.0], 0.0, under(1.5, s)));
            let hollow = over_depths(t, 1.5 - t, 4.0 - t, |s| {
                let down = t + under(1.5 - t, (s - t).max(0.0));
                layer(s, [8.0 + t, 25.0 - t], t, down)
            });
            let case = format!("sloping at {y0}");
            holds(&case, &b, [15.0, y0, 6.0], t, solid - hollow, &mut misses);
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

/// A quarter or half of a ring, 5 to 25 about z and 12.5 high, rounded along one edge of its end
/// at `y = 0`.
fn ring(angle: f64, edge_z: f64, r: f64) -> Brep {
    let corners = [[5.0, 0.0], [25.0, 0.0], [25.0, 12.5], [5.0, 12.5]];
    let pt = |i: usize| Point2::new(corners[i % 4][0], corners[i % 4][1]);
    let outline = (0..4).map(|i| Segment::line(pt(i), pt(i + 1))).collect();
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let turn = scx_make::Turn::Partial {
            from: 0.0,
            to: angle,
        };
        scx_make::revolve(&region, &up, turn, cx).unwrap().body
    });
    fillet(&b, &[[15.0, 0.0, edge_z]], r)
}

/// The pin's own rings (solidcraft#35746, #35926). The volumes are its closed forms, summed here.
/// The pin refuses the walls 1.9 under a round of 2 (its upper edge) and 2.5 under one of 3.
#[test]
fn a_ring_rounded_at_its_open_end_shells() {
    let mut misses = Vec::new();
    let across =
        |y: f64, bore: f64, out: f64| (out * out - y * y).sqrt() - (bore * bore - y * y).sqrt();
    // what a round of radius `r` whose arc begins `from` behind the end leaves off
    let corner = |from: f64, r: f64, bore: f64, out: f64| {
        sum(0.0, PI / 2.0, |a| {
            (r - r * fmath::sin(a))
                * across(from + r * (1.0 - fmath::cos(a)), bore, out)
                * r
                * fmath::sin(a)
        })
    };
    for (name, angle, edge_z) in [
        ("quarter", PI / 2.0, 12.5),
        ("quarter, lower edge", PI / 2.0, 0.0),
        ("half", PI, 12.5),
    ] {
        for r in [2.0, 3.0] {
            let b = ring(angle, edge_z, r);
            for t in [0.5, 1.9, 2.5] {
                if t >= r {
                    continue;
                }
                let (bore, out) = (5.0 + t, 25.0 - t);
                let strip = sum(0.0, t, |y| across(y, bore, out));
                let quarter = |q: f64| {
                    PI * q * q / 4.0
                        - (t / 2.0 * (q * q - t * t).sqrt() + q * q / 2.0 * fmath::asin(t / q))
                };
                let section = if angle < 3.0 {
                    quarter(out) - quarter(bore)
                } else {
                    PI / 2.0 * (out * out - bore * bore) - strip
                };
                let solid = angle * 3750.0 - corner(0.0, r, 5.0, 25.0);
                let hollow =
                    (12.5 - 2.0 * t) * section - (r - t) * strip - corner(t, r - t, bore, out);
                let case = format!("{name} round {r}");
                holds(&case, &b, [15.0, 0.0, 6.0], t, solid - hollow, &mut misses);
            }
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

/// Offset Face takes the same step: a bar with round ends of radius 12, 5 high, its top split
/// across, one piece moved. The step's plane cuts both ends in arcs. Past the ends' crown, at 12,
/// the moved top meets neither end and nothing is built.
#[test]
fn a_piece_of_a_split_top_moves_between_round_ends() {
    let bar = common(
        &block([-20.0, 0.0, 0.0], [40.0, 20.0, 5.0]),
        &cylinder([0.0, -1.0, 0.0], [0.0, 1.0, 0.0], 12.0, 22.0),
    );
    let end = 119.0_f64.sqrt();
    let mut b = bar;
    let mut ends = Vec::new();
    for x in [-end, end] {
        let e = edge_at(&b, [x, 10.0, 5.0]);
        let interval = match b.edge(e).unwrap().shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                let low = curve.point(interval.min()).y < 1.0;
                let part = if low { 0.4 } else { 0.6 };
                interval.min() + part * (interval.max() - interval.min())
            }
            scx_brep::EdgeShape::Collapsed => panic!("no curve"),
        };
        let made = with_cx(|cx| scx_local::split_edge(&b, e, interval, cx)).unwrap();
        let scx_local::SplitAt::Made { vertex, .. } = made.at else {
            panic!("not split")
        };
        b = made.done.body;
        ends.push(vertex);
    }
    let top = face_at(&b, [0.0, 10.0, 5.0]);
    let from = p3([-end, 8.0, 5.0]);
    let line = Curve::Line(Line::new(from, p3([end, 8.0, 5.0]) - from).unwrap());
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let b =
        with_cx(|cx| scx_local::make_edge_in_face(&b, top, [ends[0], ends[1]], line, whole, cx))
            .unwrap()
            .done
            .body;
    let layer = |to: f64| sum(0.0, to, |z| 2.0 * (144.0 - z * z).sqrt());
    let piece = face_at(&b, [0.0, 4.0, 5.0]);
    let moved = |d: f64| {
        with_cx(|cx| offset_faces(&b, &[(piece, mm(d))], Join::Extend, cx)).map(|d| d.body)
    };
    for d in [-3.0, -0.5, 0.5, 3.0, 5.0] {
        let made = moved(d).unwrap();
        let want = 12.0 * layer(5.0) + 8.0 * layer(5.0 + d);
        assert!(
            rel(vol(&made), want) < 1e-9,
            "by {d}: {} {want}",
            vol(&made)
        );
        assert_eq!(made.faces().len(), 8, "by {d}");
        sound(&format!("by {d}"), &made);
    }
    let past = moved(8.0);
    assert!(past.is_err(), "past the crown");
}
