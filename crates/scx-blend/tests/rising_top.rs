// Written for solidcorex. Apache-2.0.
//! An upright edge whose top is level at the corner and starts to rise within the blend's width (row
//! `PF12983`, Brett D209): a blend that stops ends on the level top at inside and outside corners and says
//! what stays, one that runs on goes up to the slope, and one that keeps the rule before is as it was.
//!
//! The section is square to the edge, so over the place `x` along the sloping wall and `y` out of it a
//! blend of depth `g(x)` fills, or takes, `y < g(x)` up to the top's height `h(x)`: the volume is the
//! integral of `g h`, here by Simpson's rule over each piece between the top's bends.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EndAt, EndChoice, EndStyle, InsertError, NoChoice,
    RunOnWhy, Size, blend_ends, blend_with,
};
use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, LeftUnderRise, Mm, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, Origin};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, Section, SmoothOrder};

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const SIZE: f64 = 6.0;

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The outline `ring` in `x, z`, pulled along `y` over `span`.
fn pulled(ring: &[[f64; 2]], span: [f64; 2]) -> Brep {
    // the frame's y is down
    let at = |k: usize| Point2::new(ring[k % ring.len()][0], -ring[k % ring.len()][1]);
    let sides = (0..ring.len()).map(|k| Segment::line(at(k), at(k + 1)));
    let region = Region::new(sides.collect(), vec![], Document::default().resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(mm(span[0]), mm(span[1]));
    let made = under(Proofs::Prove, |cx| {
        scx_make::extrude(&region, &frame, span, cx)
    });
    made.unwrap().body
}

/// The top's outline from the corner at `x = 0` to the wall's end at 32.
type Outline = Vec<[f64; 2]>;

fn height(top: &Outline, x: f64) -> f64 {
    let k = top
        .windows(2)
        .find(|k| k[0][0] < k[1][0] && x <= k[1][0])
        .unwrap();
    k[0][1] + (k[1][1] - k[0][1]) * (x - k[0][0]) / (k[1][0] - k[0][0])
}

/// The area under the top, or with `depth` its moment with the section.
fn under_top(top: &Outline, depth: impl Fn(f64) -> f64, to: f64) -> f64 {
    let mut sum = 0.0;
    for k in top.windows(2) {
        let (a, b) = (k[0][0], k[1][0].min(to));
        if b <= a {
            continue;
        }
        // the round's depth has a square root at the foot: places dense at both ends
        let n = 2000;
        let f = |i: usize| {
            let t = i as f64 / f64::from(n);
            let x = a + (b - a) * t * t * (3.0 - 2.0 * t);
            depth(x) * height(top, x.min(b)) * (b - a) * 6.0 * t * (1.0 - t)
        };
        let inner: f64 = (1..n as usize)
            .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(i))
            .sum();
        sum += (f(0) + f(n as usize) + inner) / (3.0 * f64::from(n));
    }
    sum
}

/// The two arms of an L: one along `x` under `top`, 11 wide, and one along `y`, 12 high; and its volume.
/// With `split` the level top is two faces that meet at the corner.
fn inside(top: &Outline, split: bool) -> (Brep, f64) {
    let mut ring = vec![[-18.0, 0.0], [32.0, 0.0]];
    // a slope from the corner on starts there and not at the arm's end
    let at_corner = split || top[1][0] == 0.0;
    ring.extend(top.iter().rev().filter(|p| p[0] > 0.0 || at_corner));
    ring.dedup();
    ring.push([-18.0, 12.0]);
    let arm = pulled(&ring, [-11.0, 0.0]);
    let other = pulled(
        &[[-18.0, 0.0], [0.0, 0.0], [0.0, 12.0], [-18.0, 12.0]],
        [0.0, 21.0],
    );
    let made = under(Proofs::Prove, |cx| {
        boolean(&arm, &other, BooleanOp::Union, cx)
    });
    let area = under_top(top, |_| 1.0, 32.0);
    (
        made.unwrap().body,
        11.0 * (18.0 * 12.0 + area) + 18.0 * 21.0 * 12.0,
    )
}

/// A block under `top`, 19 wide, its corner upright at the origin; and its volume.
fn outside(top: &Outline) -> (Brep, f64) {
    let mut ring = vec![[0.0, 0.0], [32.0, 0.0]];
    ring.extend(top.iter().rev());
    (
        pulled(&ring, [0.0, 19.0]),
        19.0 * under_top(top, |_| 1.0, 32.0),
    )
}

fn upright(b: &Brep) -> EdgeId {
    let on = |p: Point3| p.x * p.x + p.y * p.y < 1e-18;
    let mut all = b.edges();
    all.find(|e| on(e.start().point()) && on(e.end().point()))
        .unwrap()
        .id()
}

fn ask(b: &Brep, round: bool) -> BlendAsk {
    let (size, section) = if round {
        (Size::Radius(mm(SIZE)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(SIZE))), Section::Chord)
    };
    BlendAsk {
        edges: vec![upright(b)],
        size,
        section,
    }
}

fn depth(round: bool) -> impl Fn(f64) -> f64 {
    move |x| {
        let left = (SIZE - x).max(0.0);
        if round {
            SIZE - (SIZE * SIZE - left * left).max(0.0).sqrt()
        } else {
            left
        }
    }
}

fn measured(b: &Brep) -> f64 {
    let (rel, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
    let v = volume(b, rel, &mut Scratch::new(), &mut Budget::unlimited(), &stop);
    v.unwrap().value
}

fn under_top_to(top: &Outline, round: bool, most: f64) -> f64 {
    let cut: Outline = top.iter().map(|p| [p[0], p[1].min(most)]).collect();
    under_top(&cut, depth(round), SIZE)
}

fn clean(b: &Brep, proofs: Proofs, what: &str) {
    let report = under(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.is_clean(), "{what}: {report:?}");
}

fn styled(b: &Brep, round: bool, ends: EndStyle, proofs: Proofs) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    under(proofs, |cx| blend_with(b, &[ask(b, round)], &opts, cx))
}

/// What the blend says of its ends: by how much it ran on, or by how much the top rises past it and what
/// stays.
#[derive(Debug, PartialEq)]
enum Said {
    Ran(Option<f64>),
    Stopped(Option<f64>, LeftUnderRise),
}

fn said(b: &Brep, warnings: &[Warning]) -> Vec<Said> {
    let top = |v| b.vertex(v).unwrap().point().z == 12.0;
    let one = |w: &Warning| match w.kind {
        WarningKind::BlendRanPastEnd { end, by } => {
            assert!(top(end) && w.entity == Entity::Edge(upright(b)));
            Some(Said::Ran(by.map(Mm::mm)))
        }
        WarningKind::BlendStoppedUnderRise {
            end,
            by,
            left,
            face,
        } => {
            assert!(top(end) && w.entity == Entity::Edge(upright(b)));
            assert!(b.face(face).is_some());
            Some(Said::Stopped(by.map(Mm::mm), left))
        }
        _ => None,
    };
    warnings.iter().filter_map(one).collect()
}

/// `body` under `ends`, clean, of the volume `want`, its blend one face, and what it says.
fn holds(body: &Brep, (round, ends): (bool, EndStyle), want: f64, what: &str) -> [Vec<Said>; 2] {
    PROOFS.map(|proofs| {
        let what = format!("{what} {ends:?} {proofs:?} round {round}");
        let made = styled(body, round, ends, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
        let out = &made.done.body;
        clean(out, proofs, &what);
        let v = measured(out);
        assert!((v - want).abs() < 1e-5, "{what}: {v}, not {want}");
        assert_eq!(made.made.len(), 1, "{what}");
        said(body, &made.done.report.warnings)
    })
}

fn near(a: Option<f64>, b: f64) -> bool {
    a.is_some_and(|a| (a - b).abs() < 1e-9)
}

/// Both answers of a corner whose top is `top`: stopped at 12 and followed.
fn both_ways(body: &Brep, v: f64, top: &Outline, fill: bool, what: &str) {
    let sign = if fill { 1.0 } else { -1.0 };
    let high = top
        .iter()
        .map(|p| p[0])
        .filter(|x| *x < SIZE)
        .chain([SIZE])
        .map(|x| height(top, x) - 12.0)
        .fold(0.0, f64::max);
    let stays = if fill {
        LeftUnderRise::Ledge
    } else {
        LeftUnderRise::Lip
    };
    for round in [true, false] {
        let stop = v + sign * under_top_to(top, round, 12.0);
        for x in holds(body, (round, EndStyle::Square), stop, what) {
            assert!(
                matches!(x[..], [Said::Stopped(by, left)] if near(by, high) && left == stays),
                "{what}: {x:?}"
            );
        }
        let on = v + sign * under_top(top, depth(round), SIZE);
        for x in holds(body, (round, EndStyle::RunOn), on, what) {
            assert!(
                matches!(x[..], [Said::Ran(by)] if near(by, high)),
                "{what}: {x:?}"
            );
        }
    }
}

/// Level at 12 to `a`, then up at slope `s`.
fn rise(a: f64, s: f64) -> Outline {
    vec![[0.0, 12.0], [a, 12.0], [32.0, 12.0 + (32.0 - a) * s]]
}

/// `b` with every face and edge on its spline copy.
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

#[test]
fn a_blend_stops_on_the_level_top_or_runs_on_up_the_slope() {
    for (a, s) in [(0.2, 1.0), (2.7, 0.6), (5.8, 0.3)] {
        let top = rise(a, s);
        for split in [false, true] {
            let (body, v) = inside(&top, split);
            both_ways(
                &body,
                v,
                &top,
                true,
                &format!("inside, {a} {s}, split {split}"),
            );
        }
        let (body, v) = outside(&top);
        both_ways(&body, v, &top, false, &format!("outside, {a} {s}"));
    }
}

#[test]
fn a_spline_copy_ends_as_the_part_does() {
    let top = rise(2.7, 0.6);
    for split in [false, true] {
        let (body, v) = inside(&top, split);
        both_ways(
            &nets(&body),
            v,
            &top,
            true,
            &format!("inside, split {split}"),
        );
    }
    let (body, v) = outside(&top);
    both_ways(&nets(&body), v, &top, false, "outside");
}

/// The slope grows steeper within the blend, it levels out again, and it is a step.
#[test]
fn a_blend_follows_a_top_that_bends_again() {
    let tops = [
        (
            "steeper",
            vec![[0.0, 12.0], [1.5, 12.0], [3.5, 12.6], [32.0, 30.0]],
        ),
        (
            "levels out",
            vec![[0.0, 12.0], [1.5, 12.0], [3.5, 13.4], [32.0, 13.4]],
        ),
    ];
    for (what, top) in tops {
        let (body, v) = inside(&top, false);
        both_ways(&body, v, &top, true, what);
        let (body, v) = outside(&top);
        both_ways(&body, v, &top, false, what);
    }
}

/// The slope begins at the corner itself, beside the other arm's level top.
#[test]
fn a_slope_from_the_corner_on_is_stopped_under_or_followed() {
    for s in [0.3, 1.0] {
        let top = rise(0.0, s);
        let (body, v) = inside(&top, false);
        both_ways(&body, v, &top, true, &format!("from the corner {s}"));
        // the rule before ends it on both faces
        let want = v + under_top(&top, depth(false), SIZE);
        for x in holds(&body, (false, EndStyle::AsBefore), want, "as before") {
            assert!(x.is_empty(), "{x:?}");
        }
    }
}

/// `body` with a line drawn on its level top from the corner on along `way`, `long`.
fn drawn(body: &Brep, way: [f64; 2], long: f64) -> Brep {
    let level = |f: &scx_brep::Face<'_>| {
        let mut at = f.uses().map(|u| u.start().point());
        at.clone().all(|p| p.z == 12.0) && at.any(|p| p.x.abs().max(p.y.abs()) < 1e-9)
    };
    let top = body.faces().find(level).unwrap().id();
    let line = Line::new(Point3::new(0.0, 0.0, 12.0), Vec3::new(way[0], way[1], 0.0)).unwrap();
    let cut = Cut::over(Curve::Line(line), Extent1d::new(0.0, long).unwrap());
    let made = under(Proofs::Prove, |cx| imprint_curves(body, top, &[cut], cx));
    made.unwrap().done.body
}

/// A line drawn across the level top from the corner is no feature of the part: the blend is the one without it,
/// and what is left of the line is still there.
#[test]
fn a_line_drawn_on_the_level_top_changes_no_blend() {
    let top = rise(2.7, 0.6);
    // straight on through the fill, along a wall's foot, and one that leads on into the level top
    let ways = [
        ([-0.6, -0.8], 13.75),
        ([-1.0, 0.0], 18.0),
        ([0.0, -1.0], 11.0),
    ];
    let (one, v) = inside(&top, false);
    let mut all = vec![];
    for (way, long) in ways {
        all.push((one.clone(), v, true, drawn(&one, way, long), way));
    }
    let (one, v) = outside(&top);
    for (way, long) in [([0.6, 0.8], 4.5), ([0.0986, 0.9951], 19.0 / 0.9951)] {
        all.push((one.clone(), v, false, drawn(&one, way, long), way));
    }
    for (one, v, fill, parted, way) in all {
        let what = format!("fill {fill}, {way:?}");
        assert_eq!(parted.faces().count(), one.faces().count() + 1, "{what}");
        for (kind, b) in [("part", parted.clone()), ("nets", nets(&parted))] {
            both_ways(&b, v, &top, fill, &format!("{what} {kind}"));
            for ends in [EndStyle::Square, EndStyle::RunOn] {
                for round in [true, false] {
                    let [a, b] = [&one, &b].map(|b| {
                        let made = styled(b, round, ends, Proofs::Sample).unwrap();
                        made.done.body.faces().count()
                    });
                    assert_eq!(b, a + 1, "{what} {kind} {ends:?} round {round}");
                }
            }
        }
    }
}

/// What is left of a line drawn on the level top comes from it, and its end from its end; what the fill draws on
/// to the blend does not. A line the blend takes whole goes nowhere.
#[test]
fn what_is_left_of_a_drawn_line_comes_from_it() {
    let top = rise(2.7, 0.6);
    let (hollow, block) = (inside(&top, false).0, outside(&top).0);
    let at = |x: f64, y: f64| Point3::new(x, y, 12.0);
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
    // where the chamfer's edge, through (6, 0) and (0, 6), cuts the line
    let cut = at(18.0 / 7.0, 24.0 / 7.0);
    let cases = [
        (&hollow, [-0.6, -0.8], 13.75, Some(at(0.0, 0.0))),
        (&block, [0.6, 0.8], 4.5, Some(cut)),
        (&block, [0.9, 0.3], 3.0, None),
    ];
    for (body, way, long, from) in cases {
        let b = drawn(body, way, long);
        let end = at(way[0] * long, way[1] * long);
        let corner = |p: Point3| p.to_vec() == at(0.0, 0.0).to_vec();
        let is_line = |e: &scx_brep::Edge<'_>| {
            let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
            ends.iter().any(|p| near(*p, end)) && ends.iter().any(|p| corner(*p))
        };
        let line = b.edges().find(is_line).unwrap();
        let far = (line.ends().into_iter())
            .find(|v| near(b.vertex(*v).unwrap().point(), end))
            .unwrap();
        for ends in [EndStyle::Square, EndStyle::RunOn] {
            for proofs in PROOFS {
                let what = format!("{way:?} {ends:?} {proofs:?}");
                let made = styled(&b, false, ends, proofs).unwrap();
                let (out, changes) = (&made.done.body, &made.done.changes);
                assert!(out.edge(line.id()).is_none(), "{what}");
                let left: Vec<EdgeId> = changes.edges.kept(line.id());
                let Some(from) = from else {
                    assert_eq!(left, [], "{what}");
                    continue;
                };
                let &[left] = left.as_slice() else {
                    panic!("{what}: {left:?}")
                };
                let origins = changes.edges.origins(left).unwrap();
                assert!(origins.contains(Origin::Edge(line.id())), "{what}");
                let mut ends = out.edge(left).unwrap().ends().to_vec();
                ends.sort_by_key(|v| near(out.vertex(*v).unwrap().point(), end));
                assert!(near(out.vertex(ends[0]).unwrap().point(), from), "{what}");
                assert!(near(out.vertex(ends[1]).unwrap().point(), end), "{what}");
                assert_eq!(changes.vertices.kept(far), [ends[1]], "{what}");
                // the stroke through the fill is an edge of its own
                if corner(from) {
                    let there = out.vertex(ends[0]).unwrap();
                    assert_eq!(
                        there.edges().filter(|e| e.id() != left).count(),
                        1,
                        "{what}"
                    );
                }
                // what the blend made is in the body after the line is drawn again
                assert!(made.made.iter().all(|m| out.face(m.face()).is_some()));
                for r in &made.ends {
                    assert!(r.made.iter().all(|f| out.face(*f).is_some()), "{what}");
                    assert!(b.vertex(r.vertex).is_some() && b.edge(r.edge).is_some());
                }
            }
        }
    }
}

/// A low rise, over a step of `h` from 2 on or over a slope, is run on up at an inside and an outside corner, or
/// refused by name where what is to be taken is too thin for the Boolean (#3873): never an internal fault. Stop
/// is right at each.
#[test]
fn a_low_rise_is_run_on_up_or_refused_by_name() {
    for h in [1.01e-5, 1.1e-5, 1.5e-5, 2e-5, 3e-5, 5e-5, 1e-3] {
        let step = vec![[0.0, 12.0], [2.0, 12.0], [2.0, 12.0 + h], [32.0, 12.0 + h]];
        let slope = vec![[0.0, 12.0], [SIZE - h, 12.0], [32.0, 38.0 + h]];
        for (top, slopes) in [(step, false), (slope, true)] {
            for (fill, round) in [(true, false), (true, true), (false, false), (false, true)] {
                // (nearer the foot of a round the ordinary blend is refused at some sizes under any style)
                if slopes && round && !fill && h < 2.5e-5 {
                    continue;
                }
                let ((body, v), sign) = if fill {
                    (inside(&top, false), 1.0)
                } else {
                    (outside(&top), -1.0)
                };
                let what = format!("{h:e} slope {slopes} fill {fill}");
                let stop = v + sign * under_top_to(&top, round, 12.0);
                holds(&body, (round, EndStyle::Square), stop, &what);
                let thin = match (slopes, round) {
                    // (a round is thinner than the resolution there, a chamfer below 1.9e-5)
                    (true, true) => false,
                    (true, false) => h > 1.9e-5 && h < if fill { 2.005e-5 } else { 3.5e-5 },
                    (false, _) => !fill && h < if round { 2.05e-5 } else { 1.9e-5 },
                };
                if !thin {
                    let on = v + sign * under_top(&top, depth(round), SIZE);
                    holds(&body, (round, EndStyle::RunOn), on, &what);
                    continue;
                }
                for proofs in PROOFS {
                    let e = styled(&body, round, EndStyle::RunOn, proofs).expect_err(&what);
                    let why = RunOnWhy::RiseNotCut;
                    assert!(
                        matches!(e, InsertError::RunOn { why: w, .. } if w == why),
                        "{what} round {round} {proofs:?}: {e}"
                    );
                }
            }
        }
    }
}

/// A slope that comes higher than the resolution only nearer a round's foot than that is no part of its end: Stop
/// and Run on build what the rule before the styles does.
#[test]
fn a_rise_at_the_very_foot_is_none() {
    let h = 1.05e-5;
    for slope in [25.0_f64, 35.0] {
        let t = scx_num::fmath::tan(slope.to_radians());
        let top = vec![
            [0.0, 12.0],
            [SIZE - h / t, 12.0],
            [32.0, 12.0 + h + (32.0 - SIZE) * t],
        ];
        let (body, v) = inside(&top, false);
        let want = v + under_top_to(&top, true, 12.0);
        for ends in [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn] {
            let said = holds(&body, (true, ends), want, &format!("{slope}"));
            assert_eq!(said, [vec![], vec![]], "{slope} {ends:?}");
        }
    }
}

/// A curvature round of an outside corner, run on up the slope, is that of a taller block with all above the top
/// cut off.
#[test]
fn a_curvature_round_runs_on_as_a_taller_corner_cut_off() {
    let top = rise(1.0, 0.6);
    let (body, _) = outside(&top);
    let (tall, _) = outside(&vec![[0.0, 40.0], [32.0, 40.0]]);
    let smooth = |b: &Brep, ends: EndStyle| {
        let ask = BlendAsk {
            section: Section::Smooth {
                order: SmoothOrder::G2,
                fullness: Fullness::EqualArea,
            },
            ..ask(b, true)
        };
        let opts = BlendOptions {
            ends,
            ..BlendOptions::default()
        };
        let made = under(Proofs::Prove, |cx| blend_with(b, &[ask], &opts, cx)).unwrap();
        made.done.body
    };
    let cut = under(Proofs::Prove, |cx| {
        let tall = smooth(&tall, EndStyle::Square);
        boolean(&tall, &body, BooleanOp::Intersect, cx)
    });
    let want = measured(&cut.unwrap().body);
    for b in [&body, &nets(&body)] {
        let made = smooth(b, EndStyle::RunOn);
        clean(&made, Proofs::Prove, "curvature round");
        assert!((measured(&made) - want).abs() < 1e-5, "{want}");
        let stopped = measured(&smooth(b, EndStyle::Square));
        assert!(stopped > want + 0.1, "{stopped}, {want}");
    }
}

/// The part turned in space ends as it does upright.
#[test]
fn a_turned_part_ends_as_the_upright_one() {
    let top = rise(2.7, 0.6);
    let at = Point3::new(3.0, -7.0, 2.0);
    let turn = Affine::rotation(at, Vec3::new(1.0, 2.0, -0.5), 0.7).unwrap();
    let one = inside(&top, false).0;
    for body in [drawn(&one, [-0.6, -0.8], 13.75), one, outside(&top).0] {
        let mut turned = body.edit();
        turned.transform(&turn, &Document::default()).unwrap();
        let turned = turned.finish(&Document::default()).unwrap().0;
        let asks = [ask(&body, true)];
        for ends in [EndStyle::Square, EndStyle::RunOn] {
            let opts = BlendOptions {
                ends,
                ..BlendOptions::default()
            };
            let [a, b] = [&body, &turned].map(|b| {
                let made = under(Proofs::Prove, |cx| blend_with(b, &asks, &opts, cx)).unwrap();
                clean(&made.done.body, Proofs::Prove, "turned");
                let faces = made.done.body.faces().count();
                (
                    measured(&made.done.body),
                    faces,
                    made.done.report.warnings.len(),
                )
            });
            assert!((a.0 - b.0).abs() < 1e-5, "{ends:?}: {a:?}, {b:?}");
            assert_eq!((a.1, a.2), (b.1, b.2), "{ends:?}");
        }
    }
}

/// Slopes beside both faces, where the level top is a small corner between them: over each point of the section the
/// higher of the two.
#[test]
fn a_blend_between_two_slopes_stops_or_follows_the_higher_one() {
    let (a, s) = (1.5, 0.6);
    let top = rise(a, s);
    let up = |x: f64| (x - a).max(0.0) * s;
    let (one, _) = inside(&top, false);
    // the other arm's slope
    let ring = [[-21.0, 12.0 + up(21.0)], [-21.0, 12.0], [-a, 12.0]];
    let block = pulled(&ring, [-18.0, 0.0]);
    let [x, y, z] =
        [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]].map(|[x, y, z]| Vec3::new(x, y, z));
    let quarter = Affine::from_axes(x, y, z, Point3::new(0.0, 0.0, 0.0));
    let mut turned = block.edit();
    turned.transform(&quarter, &Document::default()).unwrap();
    let wedge = turned.finish(&Document::default()).unwrap().0;
    let body = under(Proofs::Prove, |cx| {
        boolean(&one, &wedge, BooleanOp::Union, cx)
    });
    let body = body.unwrap().body;
    let v = measured(&body);
    // of the triangle x + y < 5 by the higher slope: twice the half where x leads
    let n = 4000;
    let more: f64 = (0..n)
        .map(|k| {
            let x = SIZE * (f64::from(k) + 0.5) / f64::from(n);
            up(x) * x.min(SIZE - x) * 2.0 * SIZE / f64::from(n)
        })
        .sum();
    let level = v + SIZE * SIZE / 2.0 * 12.0;
    for b in [&body, &nets(&body)] {
        for proofs in PROOFS {
            for (ends, want) in [(EndStyle::Square, level), (EndStyle::RunOn, level + more)] {
                let made = styled(b, false, ends, proofs).unwrap();
                clean(&made.done.body, proofs, "two slopes");
                let got = measured(&made.done.body);
                assert!((got - want).abs() < 1e-4, "{ends:?}: {got}, not {want}");
            }
        }
    }
}

/// Every step is on one allowance, of a level top in one piece and in two: the work reported is enough, less ends as
/// a spent budget, and a stop ends the call.
#[test]
fn a_rise_is_read_and_built_on_one_allowance() {
    let top = rise(2.7, 0.6);
    let one = inside(&top, false).0;
    for body in [&one, &drawn(&one, [-0.6, -0.8], 13.75)] {
        for ends in [EndStyle::Square, EndStyle::RunOn] {
            let asks = [ask(body, false)];
            let opts = BlendOptions {
                ends,
                ..BlendOptions::default()
            };
            let run = |grant: u64, halted: bool| {
                let doc = Document::default();
                let settings = Settings::new()
                    .with_proofs(Proofs::Sample)
                    .with_budget(grant);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                if halted {
                    stop.set();
                }
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = blend_with(body, &asks, &opts, &mut cx);
                (made.map(|m| m.done.report.work), scratch.charged())
            };
            let (made, all) = run(u64::MAX, false);
            let work = made.unwrap();
            assert!(work <= all && all - work < 10, "{ends:?}: {work} of {all}");
            assert!(run(all, false).0.is_ok(), "{ends:?}");
            for k in 0..=64 {
                let grant = if k == 64 { work - 1 } else { work * k / 64 };
                match run(grant, false).0 {
                    // (a reading that tells no more on less, as before: a unit or two under the whole)
                    Ok(less) => assert!(less <= grant && grant + 8 > work, "{ends:?}: {grant}"),
                    Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{ends:?}: {grant}"),
                }
            }
            let got = run(u64::MAX, true).0.unwrap_err().kind();
            assert_eq!(got, ErrorKind::Cancelled);
        }
    }
}

/// The rule before stops on a top in one piece, and says nothing.
#[test]
fn the_rule_before_is_as_it_was() {
    let top = rise(2.7, 0.6);
    for round in [true, false] {
        let (body, v) = inside(&top, false);
        let want = v + under_top_to(&top, round, 12.0);
        for x in holds(&body, (round, EndStyle::AsBefore), want, "inside") {
            assert!(x.is_empty(), "{x:?}");
        }
        // two faces at the corner: it followed the slope
        let (body, v) = inside(&top, true);
        let want = v + under_top(&top, depth(round), SIZE);
        for x in holds(&body, (round, EndStyle::AsBefore), want, "split") {
            assert!(x.is_empty(), "{x:?}");
        }
        let (body, v) = outside(&top);
        let want = v - under_top_to(&top, round, 12.0);
        for x in holds(&body, (round, EndStyle::AsBefore), want, "outside") {
            assert!(x.is_empty(), "{x:?}");
        }
    }
}

/// A fill whose level top is split at the corner followed the slope by the rule before, and does so too where its
/// other end is asked to stop.
#[test]
fn the_rule_before_follows_a_split_top_beside_an_end_asked_to_stop() {
    let top = rise(2.7, 0.6);
    let (body, v) = inside(&top, true);
    let edge = upright(&body);
    let foot = |v: &scx_brep::VertexId| body.vertex(*v).unwrap().point().z == 0.0;
    let ends = body.edge(edge).unwrap().ends();
    let opts = BlendOptions {
        end_at: vec![EndAt {
            edge,
            vertex: ends.into_iter().find(foot).unwrap(),
            style: EndStyle::Square,
        }],
        ..BlendOptions::default()
    };
    for round in [true, false] {
        for proofs in PROOFS {
            let asks = [ask(&body, round)];
            let made = under(proofs, |cx| blend_with(&body, &asks, &opts, cx)).unwrap();
            clean(&made.done.body, proofs, "split, one end asked");
            let (got, want) = (
                measured(&made.done.body),
                v + under_top(&top, depth(round), SIZE),
            );
            assert!(
                (got - want).abs() < 1e-5,
                "{round} {proofs:?}: {got}, not {want}"
            );
        }
    }
}

/// An L whose arm rises and falls away from the corner alike, its level faces in two at the corner: the end above keeps
/// the rule before, which followed the slope there, also beside an end below that is asked to stop (#3610).
#[test]
fn a_split_top_is_followed_beside_an_end_asked_to_stop() {
    let top = rise(2.7, 0.6);
    let last = top[2];
    let ring = [
        [-18.0, -12.0],
        [0.0, -12.0],
        [2.7, -12.0],
        [last[0], -last[1]],
        last,
        [2.7, 12.0],
        [0.0, 12.0],
        [-18.0, 12.0],
    ];
    let arm = pulled(&ring, [-11.0, 0.0]);
    let square = [[-18.0, -12.0], [0.0, -12.0], [0.0, 12.0], [-18.0, 12.0]];
    let other = pulled(&square, [0.0, 21.0]);
    let body = under(Proofs::Prove, |cx| {
        boolean(&arm, &other, BooleanOp::Union, cx)
    });
    let body = body.unwrap().body;
    let whole = measured(&body);
    let edge = upright(&body);
    let ends = body.edge(edge).unwrap().ends();
    for (k, vertex) in ends.into_iter().enumerate() {
        for round in [true, false] {
            let opts = BlendOptions {
                end_at: vec![EndAt {
                    edge,
                    vertex,
                    style: EndStyle::Square,
                }],
                ..BlendOptions::default()
            };
            let on = under_top(&top, depth(round), SIZE);
            let want = whole + on + under_top_to(&top, round, 12.0);
            for proofs in PROOFS {
                let what = format!("end {k} stops, round {round}, {proofs:?}");
                let made = under(proofs, |cx| {
                    blend_with(&body, &[ask(&body, round)], &opts, cx)
                });
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).done.body;
                clean(&made, proofs, &what);
                let v = measured(&made);
                assert!((v - want).abs() < 1e-5, "{what}: {v}, not {want}");
            }
        }
    }
}

/// A top that falls ends the blend sooner whatever is asked: nothing stands above it, and nothing is said.
#[test]
fn a_top_that_falls_ends_the_blend_sooner() {
    let top = rise(2.7, -0.2);
    for ends in [EndStyle::Square, EndStyle::RunOn] {
        for round in [true, false] {
            for (body, v, sign) in [
                (inside(&top, false).0, inside(&top, false).1, 1.0),
                (outside(&top).0, outside(&top).1, -1.0),
            ] {
                let want = v + sign * under_top(&top, depth(round), SIZE);
                for x in holds(&body, (round, ends), want, "falls") {
                    assert!(x.is_empty(), "{x:?}");
                }
            }
        }
    }
}

/// The end offers the choice, and one end can be asked by itself.
#[test]
fn the_end_offers_the_choice() {
    let top = rise(2.7, 0.6);
    for (body, _) in [inside(&top, false), inside(&top, true), outside(&top)] {
        let asks = [ask(&body, false)];
        let opts = BlendOptions::default();
        let ends = under(Proofs::Sample, |cx| blend_ends(&body, &asks, &opts, cx)).unwrap();
        assert_eq!(ends.len(), 2);
        for end in &ends {
            let want = if end.point.z == 12.0 {
                EndChoice::Offered
            } else {
                EndChoice::None(NoChoice::EndsOnFace)
            };
            assert_eq!(end.choice, want);
        }
        let end = ends.iter().find(|x| x.point.z == 12.0).unwrap();
        let opts = BlendOptions {
            ends: EndStyle::Square,
            end_at: vec![EndAt {
                edge: end.edge,
                vertex: end.vertex,
                style: EndStyle::RunOn,
            }],
            ..BlendOptions::default()
        };
        let one = under(Proofs::Sample, |cx| blend_with(&body, &asks, &opts, cx)).unwrap();
        let all = styled(&body, false, EndStyle::RunOn, Proofs::Sample).unwrap();
        assert!((measured(&one.done.body) - measured(&all.done.body)).abs() < 1e-9);
        let at = one.ends.iter().find(|x| x.vertex == end.vertex).unwrap();
        assert_eq!(at.style, EndStyle::RunOn);
    }
}

/// A slot in the wall under the slope, where the piece past the level top would stand before it: a run-on is
/// refused by name, and a blend that stops is built.
#[test]
fn a_run_on_that_would_close_a_slot_under_the_slope_is_refused() {
    let top = rise(2.0, 1.0);
    let (body, v) = inside(&top, false);
    let slot = pulled(
        &[[4.0, 12.5], [4.6, 12.5], [4.6, 12.9], [4.0, 12.9]],
        [-12.0, 1.0],
    );
    let body = under(Proofs::Prove, |cx| {
        boolean(&body, &slot, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    for proofs in PROOFS {
        let made = styled(&body, false, EndStyle::RunOn, proofs);
        assert!(
            matches!(
                made,
                Err(InsertError::RunOn {
                    why: RunOnWhy::RiseNotCut,
                    ..
                })
            ),
            "{proofs:?}: {:?}",
            made.map(|m| measured(&m.done.body))
        );
        let made = styled(&body, false, EndStyle::Square, proofs).unwrap();
        clean(&made.done.body, proofs, "slot");
        let want = v - 0.6 * 0.4 * 11.0 + SIZE * SIZE / 2.0 * 12.0;
        assert!((measured(&made.done.body) - want).abs() < 1e-5);
    }
}
