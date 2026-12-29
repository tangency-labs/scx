// Written for solidcorex. Apache-2.0.
//! Which piece of a surface a use is read on (row PF7701): past the end of a conic wall's
//! range, at a line the pcurve only ends at, and on a piece one unit in the last place wide.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_curve::{Curve, Curve2, Ellipse, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{CopySpan, Net, NurbsSurface, ParamAxis};
use scx_surface::{Definition, DraftWall, Procedural, Surface};

use super::{BLOCK, NetUse, reach, stretches};
use crate::along::{Ask, Tm};
use crate::form::Form;

/// `2^-32`.
const HAIR: f64 = 1.0 / 4_294_967_296.0;

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn line(from: [f64; 2], along: [f64; 2]) -> Curve2 {
    let [x, y] = from;
    let [dx, dy] = along;
    Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(dx, dy)).unwrap())
}

/// The wall of slope 0.1 on the ellipse of semi-axes 4 and 2.5, from its `x` axis to the
/// angle `to`.
fn oval(to: f64) -> Surface {
    let g = Ellipse::new(
        Frame::WORLD,
        Length::from_mm(4.0),
        Length::from_mm(2.5),
        Sense::Forward,
    )
    .unwrap();
    let w = DraftWall::new(
        &Curve::Ellipse(g),
        ext(0.0, to),
        Vec3::new(0.0, 0.0, 1.0),
        0.1,
        ext(0.0, 1.0),
        Length::from_mm(1e-6),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(w).unwrap()))
}

/// The end of the wall's range.
fn end(s: &Surface) -> f64 {
    let Surface::Procedural(p) = s else {
        panic!("not a procedural surface");
    };
    let Definition::DraftWall(w) = p.definition() else {
        panic!("not a drafted wall");
    };
    w.range().max()
}

/// The `x` of the wall's own `S_uu` at `(u, v)`, on `side` of a line.
fn bend_x(s: &Surface, u: f64, v: f64, side: Approach) -> f64 {
    let Surface::Procedural(p) = s else {
        panic!("not a procedural surface");
    };
    let jet = p.jet::<2>(Point2::new(u, v), [side, Approach::Above]);
    jet.get(2, 0).unwrap().x
}

fn holds(r: Ivl, x: f64) -> bool {
    let slack = 1e-9 * x.abs().max(1.0);
    r.lo - slack <= x && x <= r.hi + slack
}

/// An ellipse's wall that ends at a quarter turn, or a hair short of one, is the next
/// quarter's a hair past it: the angle's second rate changes sign there, and the use reads the
/// `S_uu` the wall has at the pcurve's point, at a parameter and along a piece.
#[test]
fn a_use_past_the_last_quarter_reads_the_next_ones_formula() {
    let u = 0.25 + HAIR;
    for (to, short) in [
        (FRAC_PI_2, 0.0..=0.0),
        (FRAC_PI_2 * (1.0 - 4.0 * HAIR), 0.5 * HAIR..=2.0 * HAIR),
    ] {
        let s = oval(to);
        assert!(short.contains(&(0.25 - end(&s))), "{}", end(&s));
        let (here, before) = (
            bend_x(&s, u, 0.0, Approach::Above),
            bend_x(&s, 0.25, 0.0, Approach::Below),
        );
        assert!(here * before < 0.0 && (here - before).abs() > 1.0);
        let p = line([u, 0.0], [0.0, 1.0]);
        for sense in [Sense::Forward, Sense::Reversed] {
            let net = Form::of(&s).unwrap();
            let using = NetUse::new(net, &p, ext(0.0, 1.0), sense, 1.0);
            let [suu, _, _] = using.read_at(0.0, Ask::Bend).unwrap().second.unwrap();
            assert!(holds(suu.x, here) && !holds(suu.x, before), "{suu:?}");
            let along = using.read_over(0.0, HAIR, Ask::Bend).unwrap();
            let r = along.second.unwrap()[0].x.range();
            assert!(holds(r, here) && !holds(r, before), "{r:?}");
        }
    }
}

/// A pcurve along the rim that ends at the quarter turn is read on its own quarter up to the
/// end, whatever its models' boxes spill; one that runs on past it keeps both formulas over a
/// piece across the line.
#[test]
fn a_rim_that_ends_at_a_quarter_keeps_its_formula_and_one_past_it_reads_both() {
    let s = oval(FRAC_PI_2);
    let (below, above) = (
        bend_x(&s, 0.25, 0.0, Approach::Below),
        bend_x(&s, 0.25, 0.0, Approach::Above),
    );
    let p = line([0.0, 0.0], [1.0, 0.0]);
    let within = NetUse::new(
        Form::of(&s).unwrap(),
        &p,
        ext(0.0, 0.25),
        Sense::Forward,
        1.0,
    );
    let [suu, _, _] = within.read_at(0.25, Ask::Bend).unwrap().second.unwrap();
    assert!(holds(suu.x, below) && !holds(suu.x, above), "{suu:?}");
    let last = within.read_over(0.25 - HAIR, 0.25, Ask::Bend).unwrap();
    let r = last.second.unwrap()[0].x.range();
    assert!(holds(r, below) && r.hi - r.lo < 1e-4, "{r:?} for {below}");

    let past = NetUse::new(
        Form::of(&s).unwrap(),
        &p,
        ext(0.0, 0.25 + HAIR),
        Sense::Forward,
        1.0,
    );
    let last = past.read_over(0.25 - HAIR, 0.25 + HAIR, Ask::Bend).unwrap();
    let r = last.second.unwrap()[0].x.range();
    assert!(holds(r, below) && holds(r, above), "{r:?}");
}

/// A range between two knots one unit in the last place apart lies in the piece between them,
/// though its middle rounds onto the upper knot: on either side the face lies, and for a part
/// past a line of the other axis. A single coordinate on a knot takes the face's side.
#[test]
fn a_range_on_a_piece_one_unit_wide_is_in_that_piece() {
    let (k1, k2) = (1.0 + f64::EPSILON, 1.0 + 2.0 * f64::EPSILON);
    assert_eq!(0.5 * (k1 + k2), k2);
    let ku = KnotVector::new(1, vec![0.0, 0.0, k1, k2, 3.0, 3.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = [0.0, 1.0, 1.0, 2.0];
    let pts: Vec<[f64; 3]> = (rows.iter().zip([0.0, 0.0, 1.0, 1.0]))
        .flat_map(|(&x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap(),
    ));
    let p = line([k1, 0.0], [0.0, 1.0]);
    let thin = Ivl::new(k1, k2);
    let v = Ivl::new(0.25, 0.5);
    for (sense, on) in [(Sense::Forward, 1), (Sense::Reversed, 2)] {
        let using = NetUse::new(Form::of(&s).unwrap(), &p, ext(0.0, 1.0), sense, 1.0);
        let run = using.stretch(0.0, 1.0).unwrap();
        let spans = |c: Option<[CopySpan; 2]>| c.map(|c| c.map(|s| s.span));
        assert_eq!(spans(using.cell(&run, [thin, v])), Some([2, 1]));
        let part = using.part_cell(&run, [thin, v], [None, None]);
        assert_eq!(spans(part), Some([2, 1]));
        assert_eq!(spans(using.cell(&run, [Ivl::from(k1), v])), Some([on, 1]));
    }
}

/// What a pcurve is proved to reach: a line's exact ends, a NURBS curve's control points (a
/// rational one's as stored), and nothing over a stretch past its own domain.
#[test]
fn the_reach_of_a_pcurve_is_its_own() {
    let exact = reach(&line([0.0, 0.5], [0.25, 0.0]), 0.0, 1.0);
    assert_eq!(exact, [Ivl::new(0.0, 0.25), Ivl::from(0.5)]);

    let bow = |w: Option<Vec<f64>>| {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0], [0.125, 0.3], [0.25, 0.1]];
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, w).unwrap()))
    };
    for w in [None, Some(vec![1.0, 0.7, 1.0])] {
        let [u, v] = reach(&bow(w), 0.0, 1.0);
        assert_eq!(u, Ivl::new(0.0, 0.25));
        assert!(
            v.lo == 0.0 && v.hi >= 0.3 && v.hi <= 0.3_f64.next_up(),
            "{v:?}"
        );
    }
    assert_eq!(reach(&bow(None), 0.0, 1.5), [Ivl::whole(); 2]);
}

/// A net creased along `u = 1`: `(u, v, 0)` below the line and `(u, v, u - 1)` above it, for
/// `v` in `[0, 2]`.
fn creased() -> Surface {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let pts: Vec<[f64; 3]> = [(0.0, 0.0), (1.0, 0.0), (2.0, 1.0)]
        .iter()
        .flat_map(|&(x, z)| [[x, 0.0, z], [x, 2.0, z]])
        .collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(3, 2, pts).unwrap(), None).unwrap(),
    ))
}

/// A pcurve of degree one with a knot at every whole number.
fn bent(points: Vec<[f64; 2]>, weights: Option<Vec<f64>>) -> Curve2 {
    let last = points.len() - 1;
    let mut knots: Vec<f64> = vec![0.0];
    knots.extend((0..=last).map(|k| f64::from(u32::try_from(k).unwrap())));
    knots.push(*knots.last().unwrap());
    let k = KnotVector::new(1, knots).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(k, points, weights).unwrap()))
}

/// The `x` of the unit normal a use reads at `t`, and over `[lo, hi]`.
fn normal_x_at(using: &NetUse<'_>, t: f64) -> Option<Ivl> {
    Some(using.normal(&using.read_at(t, Ask::Normal)?)?.x)
}

fn normal_x_over(using: &NetUse<'_>, lo: f64, hi: f64) -> Option<Ivl> {
    let r = using.read_over(lo, hi, Ask::Normal)?;
    Some(using.normal(&r)?.x.range())
}

/// The use of a face on `s` along `p` over `over`, run in `sense`.
fn use_of<'a>(s: &'a Surface, p: &'a Curve2, over: Extent1d, sense: Sense) -> NetUse<'a> {
    NetUse::new(Form::of(s).unwrap(), p, over, sense, 1.0)
}

/// The `x` of the creased net's unit normal above its line; below it is 0.
const RISEN: f64 = -core::f64::consts::FRAC_1_SQRT_2;

/// A pcurve that runs along a crease is read on the face's side of it, as the straight pcurve
/// along it is, whatever its other pieces do: one that only comes up to the crease, or leaves
/// it, on a piece outside the edge or inside it. Those pieces keep the side they lie on.
#[test]
fn a_run_along_a_crease_is_read_on_the_faces_side_of_it() {
    let s = creased();
    let reads = |u: &NetUse<'_>, lo: f64, hi: f64, x: f64| {
        for t in [lo, 0.5 * (lo + hi), hi] {
            let r = normal_x_at(u, t).unwrap();
            assert!(holds(r, x) && r.hi - r.lo < 1e-9, "{r:?} at {t} for {x}");
        }
        for (a, b) in [(lo, hi), (lo, 0.5 * (lo + hi)), (0.5 * (lo + hi), hi)] {
            let r = normal_x_over(u, a, b).unwrap();
            assert!(
                holds(r, x) && r.hi - r.lo < 1e-9,
                "{r:?} over {a}..{b} for {x}"
            );
        }
    };
    let straight = line([1.0, 2.0], [0.0, -1.0]);
    // from below, and from above, onto the line and down it
    let below = bent(vec![[0.0, 2.0], [1.0, 1.0], [1.0, 0.0]], None);
    let above = bent(vec![[2.0, 2.0], [1.0, 1.0], [1.0, 0.0]], None);
    for (sense, x) in [(Sense::Forward, RISEN), (Sense::Reversed, 0.0)] {
        reads(
            &use_of(&s, &straight, ext(1.25, 1.75), sense),
            1.25,
            1.75,
            x,
        );
        for (p, side) in [(&below, 0.0), (&above, RISEN)] {
            for over in [ext(1.25, 1.75), ext(1.0, 2.0)] {
                reads(&use_of(&s, p, over, sense), over.min(), over.max(), x);
            }
            let whole = use_of(&s, p, ext(0.25, 2.0), sense);
            reads(&whole, 1.0, 2.0, x);
            reads(&whole, 0.25, 0.75, side);
            let r = normal_x_over(&whole, 0.75, 1.0).unwrap();
            assert!(holds(r, side) && r.hi - r.lo < 1e-9, "{r:?}");
            // over both pieces nothing is said: one of them runs along the line
            assert!(whole.read_over(0.5, 1.5, Ask::Normal).is_none());
        }
        // down the line, then off it: the last piece is above the line at its first parameter
        let off = bent(vec![[1.0, 2.0], [1.0, 1.0], [2.0, 0.0]], None);
        let whole = use_of(&s, &off, ext(0.0, 1.5), sense);
        let r = normal_x_over(&whole, 0.0, 1.0).unwrap();
        assert!(holds(r, x) && r.hi - r.lo < 1e-9, "{r:?}");
        reads(&whole, 1.0, 1.5, RISEN);
    }
}

/// A rational pcurve along the crease is on the face's side where its stored points hold the
/// line exactly. Where one of them is a rounding off it, the pcurve lies beside the line and not
/// on it: what is read holds both sides, so no claim rests on the one the rounding picked.
#[test]
fn a_run_rounded_off_a_crease_reads_both_sides() {
    let s = creased();
    let points = |u: f64| vec![[0.0, 2.0], [1.0, 1.0], [u, 0.0]];
    let over = ext(1.25, 1.75);
    for sense in [Sense::Forward, Sense::Reversed] {
        let x = if sense == Sense::Forward { RISEN } else { 0.0 };
        let on = bent(points(1.0), Some(vec![1.0, 0.7, 0.9]));
        let using = NetUse::new(Form::of(&s).unwrap(), &on, over, sense, 1.0);
        let r = normal_x_over(&using, 1.25, 1.75).unwrap();
        assert!(holds(r, x) && r.hi - r.lo < 1e-9, "{r:?}");
        for u in [1.0_f64.next_down(), 1.0_f64.next_up()] {
            let off = bent(points(u), None);
            let using = NetUse::new(Form::of(&s).unwrap(), &off, over, sense, 1.0);
            for r in [normal_x_at(&using, 1.5), normal_x_over(&using, 1.25, 1.75)] {
                assert!(r.is_none_or(|r| holds(r, RISEN) && holds(r, 0.0)), "{r:?}");
            }
        }
    }
}

/// The side of an exact run is read from that run alone: a rounded piece beside it, a unit or a
/// few off the line, meets it at their joint and may go the other way along the line. The
/// rounded piece itself is read on both sides.
#[test]
fn a_rounded_piece_beside_a_run_does_not_say_its_side() {
    let s = creased();
    let both = |r: Option<Ivl>| r.is_none_or(|r| holds(r, RISEN) && holds(r, 0.0));
    let up = 1.0_f64.next_up();
    let down = 1.0_f64.next_down();
    for (sense, x) in [(Sense::Forward, RISEN), (Sense::Reversed, 0.0)] {
        for off in [up, down, up.next_up()] {
            // the run goes down the line to 1 on `lo..lo + 1`, the rounded pieces up it
            for (points, lo) in [
                (vec![[off, 0.0], [1.0, 2.0], [1.0, 1.0]], 1.0),
                (vec![[1.0, 1.5], [1.0, 1.0], [off, 2.0]], 0.0),
                (vec![[off, 0.0], [1.0, 1.5], [1.0, 1.0], [off, 2.0]], 1.0),
            ] {
                let end = f64::from(u32::try_from(points.len() - 1).unwrap());
                let p = bent(points, None);
                let using = use_of(&s, &p, ext(0.0, end), sense);
                let (a, m, b) = (lo + 0.25, lo + 0.5, lo + 0.75);
                for r in [normal_x_at(&using, m), normal_x_over(&using, a, b)] {
                    let r = r.unwrap();
                    assert!(
                        holds(r, x) && r.hi - r.lo < 1e-9,
                        "{r:?} for {x}, off {off}"
                    );
                }
                for k in 0..=2 {
                    let at = f64::from(k);
                    if at == lo || at >= end {
                        continue;
                    }
                    let read = normal_x_at(&using, at + 0.5);
                    assert!(both(read), "{read:?} at {}, off {off}", at + 0.5);
                    let read = normal_x_over(&using, at + 0.25, at + 0.75);
                    assert!(both(read), "{read:?} over the piece from {at}, off {off}");
                }
            }
        }
        // a run whose own ends do not say which way it goes: a rounded piece does not say it
        let p = bent(vec![[up, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 1.0]], None);
        let using = use_of(&s, &p, ext(0.0, 3.0), sense);
        assert!(using.read_at(1.5, Ask::Bend).is_none());
        assert!(using.read_over(1.25, 1.75, Ask::Normal).is_none());
    }
}

/// A box across a line of one coordinate, on a pcurve that runs along a line of the other,
/// is read on the pieces on the face's side of the second line alone.
#[test]
fn a_run_along_one_crease_across_another_line_keeps_its_side() {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let pts: Vec<[f64; 3]> = [(0.0, 0.0), (1.0, 0.0), (2.0, 1.0)]
        .iter()
        .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z], [x, 2.0, z]])
        .collect();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku.clone(), ku, Net::new(3, 3, pts).unwrap(), None).unwrap(),
    ));
    let p = bent(vec![[0.0, 2.0], [1.0, 1.5], [1.0, 0.5]], None);
    for (sense, x) in [(Sense::Forward, RISEN), (Sense::Reversed, 0.0)] {
        let using = NetUse::new(Form::of(&s).unwrap(), &p, ext(1.0, 2.0), sense, 1.0);
        let on = using.stretch(1.0, 2.0).unwrap();
        let jet = using
            .over_box::<2>(&on, [Ivl::from(1.0), Ivl::new(0.75, 1.25)])
            .unwrap();
        let [_, _, rise] = jet.get(1, 0).unwrap();
        let slope = if x == 0.0 { 0.0 } else { 1.0 };
        assert!(holds(rise, slope) && rise.hi - rise.lo < 1e-9, "{rise:?}");
        let r = normal_x_over(&using, 1.0, 2.0).unwrap();
        assert!(holds(r, x), "{r:?}");
    }
}

/// The square tube of side 1, period 4 and height 2 about the `z` axis, cut at the corner
/// `(-1/2, -1/2)` or half a side on; its height along `u` where `swapped`.
fn tube(mid: bool, swapped: bool) -> Surface {
    let h = 0.5;
    let ring: Vec<[f64; 2]> = if mid {
        vec![[0.0, -h], [h, -h], [h, h], [-h, h], [-h, -h], [0.0, -h]]
    } else {
        vec![[-h, -h], [h, -h], [h, h], [-h, h], [-h, -h]]
    };
    let knots = if mid {
        vec![0.5, 0.5, 1.0, 2.0, 3.0, 4.0, 4.5, 4.5]
    } else {
        vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]
    };
    let pts: Vec<[f64; 3]> = (ring.iter())
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 2.0]])
        .collect();
    let up = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let round = KnotVector::new(1, knots).unwrap();
    let net = NurbsSurface::new(round, up, Net::new(ring.len(), 2, pts).unwrap(), None)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    Surface::Nurbs(Arc::new(if swapped { net.swapped() } else { net }))
}

/// Row `PF9189`: a pcurve on another copy of a closed net's period, or over its cut, reads the
/// point and the partials the surface has there, at a parameter and along a piece, whichever
/// way the net is laid.
#[test]
fn a_use_on_another_copy_reads_the_surface_there() {
    for (mid, swapped) in [(false, false), (false, true), (true, false), (true, true)] {
        let s = tube(mid, swapped);
        for from in [-0.75, 0.25, 3.25, 4.25, 5.25, -4.75, 402.25, 0.0, 4.0, -1.0] {
            // half a side along the tube at the height 1, on one side of it
            let p = if swapped {
                line([1.0, from], [0.0, 1.0])
            } else {
                line([from, 1.0], [1.0, 0.0])
            };
            let using = use_of(&s, &p, ext(0.0, 0.5), Sense::Forward);
            let truth = |t: f64, side: Approach| {
                let uv = if swapped {
                    Point2::new(1.0, from + t)
                } else {
                    Point2::new(from + t, 1.0)
                };
                let j = s.jet::<1>(uv, [side; 2]);
                (
                    j.get(0, 0).unwrap(),
                    j.get(1, 0).unwrap(),
                    j.get(0, 1).unwrap(),
                )
            };
            let same =
                |r: Vec3<Ivl>, w: Vec3| holds(r.x, w.x) && holds(r.y, w.y) && holds(r.z, w.z);
            for t in [0.0, 0.125, 0.5] {
                let r = using.read_at(t, Ask::Bend).unwrap();
                let (q, su, sv) = truth(t, using.approach(t));
                let [ru, rv] = r.first.unwrap();
                assert!(
                    same(r.point, q) && same(ru, su) && same(rv, sv),
                    "{mid} {swapped} {from} {t}: {ru:?} {rv:?} for {q:?} {su:?} {sv:?}"
                );
            }
            let r = using.read_over(0.0, 0.5, Ask::Normal).unwrap();
            let over = |v: Vec3<Tm>| Vec3::new(v.x.range(), v.y.range(), v.z.range());
            let [ru, rv] = r.first.unwrap();
            for t in [0.0, 0.0625, 0.25, 0.4375, 0.5] {
                let side = if t == 0.5 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let (q, su, sv) = truth(t, side);
                assert!(
                    same(over(r.point), q) && same(over(ru), su) && same(over(rv), sv),
                    "{mid} {swapped} {from} over {t}"
                );
            }
        }
    }
}

/// Knots from `-2^40` to `2^-14`: the period rounds, and the last spans are past the end it gives.
/// A pcurve that stays within the knots reads the net there; one that leaves them reads nothing.
#[test]
fn a_use_past_knots_the_period_does_not_reach_reads_nothing() {
    let (far, h) = (1_099_511_627_776.0, 1.0 / 65_536.0);
    let knots = vec![
        -far,
        -far,
        -far / 2.0,
        0.0,
        h,
        2.0 * h,
        3.0 * h,
        4.0 * h,
        4.0 * h,
    ];
    let rows = [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [2.0, 1.0, 1.0],
        [2.0, 2.0, 1.0],
        [1.0, 3.0, 100.0],
        [0.0, 2.0, 1.0],
        [0.0, 0.0, 1.0],
    ];
    let pts: Vec<[f64; 3]> = (rows.iter())
        .flat_map(|&[x, y, z]| [[x, y, 0.0], [x, y, z]])
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(1, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, pts).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    for swapped in [false, true] {
        let s = Surface::Nurbs(Arc::new(if swapped { net.swapped() } else { net.clone() }));
        let at = |u: f64, du: f64| {
            if swapped {
                line([1.0, u], [0.0, du])
            } else {
                line([u, 1.0], [du, 0.0])
            }
        };
        let p = at(h, h);
        let using = use_of(&s, &p, ext(0.0, 1.0), Sense::Forward);
        assert!(holds(using.read_at(1.0, Ask::Bend).unwrap().point.z, 100.0));
        for p in [at(5.0 * h, h), at(-far - 2.0 * h, h), at(4.0 * h, h)] {
            let using = use_of(&s, &p, ext(0.0, 1.0), Sense::Forward);
            assert!(using.read_at(0.5, Ask::Bend).is_none());
            assert!(using.read_over(0.25, 0.75, Ask::Normal).is_none());
        }
    }
}

/// The pieces of a dense pcurve are asked for a block at a time all the way through: whichever ask is
/// turned down, nothing is worked after it.
#[test]
fn a_dense_pcurve_is_paid_for_in_blocks() {
    const N: usize = 3000;
    // along `u` at one `v`: a run in `v`, and none in `u`
    let knots = [0.0]
        .into_iter()
        .chain((0..=N).map(|i| i as f64))
        .chain([N as f64]);
    let points = (0..=N).map(|i| [i as f64, 0.5]).collect();
    let knots = KnotVector::new(1, knots.collect()).unwrap();
    let p = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let read = |most: usize| {
        let (mut asks, mut units) = (0, 0);
        let got = stretches(&p, ext(0.0, N as f64), 1.0, &mut |n| {
            assert!(n <= BLOCK, "{n}");
            asks += 1;
            units += n;
            if asks > most { Err(asks) } else { Ok(()) }
        });
        (got.map(|s| s.len()), asks, units)
    };
    let (all, asks, units) = read(usize::MAX);
    assert_eq!(all, Ok(N));
    // the knots, two control points a piece, and the pieces once an axis
    assert!(units >= 5 * N && asks > 3 * N, "{units} {asks}");
    for most in [0, 1, N / 2, N + 20, 2 * N, 3 * N, asks - 1] {
        let (got, asked, _) = read(most);
        assert_eq!((got, asked), (Err(most + 1), most + 1));
    }
}
