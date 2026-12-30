// Written for solidcorex. Apache-2.0.
//! The screen of a foot past a seam's line on sections of any shape, and what the read of a finished
//! chamfer is paid for.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_curve::{Circle, Ellipse, Parabola};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Vec2;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

use super::*;
use crate::{BlendAsk, BlendOptions, Chamfer};

const ZONE: f64 = 1e-5;

/// A seam along y through the origin, its wall on the side of `into`, one long up to y = 0.
fn seam(into: Vec3) -> Seam {
    // any edge and face: the line alone is read
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let any = made::block(&at, [Length::from_mm(1.0); 3], &Document::default());
    let any = any.unwrap().body;
    Seam {
        edge: any.edges().next().unwrap().id(),
        onto: any.faces().next().unwrap().id(),
        line: Line::new(Point3::new(0.0, -1.0, 0.0), Vec3::Y).unwrap(),
        into,
        length: 1.0,
        fin: Sense::Forward,
        seed: Point2::ORIGIN,
    }
}

/// A section in x and z at y = 1, just past the seam's end, and its length from `a` to `b`.
fn on(section: &dyn Fn(f64) -> [f64; 2], t: f64) -> Point3 {
    let [x, z] = section(t);
    Point3::new(x, 1.0, z)
}

fn length(section: &dyn Fn(f64) -> [f64; 2], [a, b]: [f64; 2]) -> f64 {
    const N: u32 = 20_000;
    let at = |i: u32| on(section, a + (b - a) * f64::from(i) / f64::from(N));
    (0..N).map(|i| at(i).distance(at(i + 1))).sum()
}

/// The wall (0.01 t, 0.2 t^2), smooth onto z = 0 at t = 0, turns by less than a quarter: its foot at
/// t = 1 is 0.01 past the seam's line and 0.2 from the foot on the flat. A share of 2e-4 of the chord is
/// 5.6e-5 off, which no multiple of the 0.01 says.
#[test]
fn a_foot_just_past_the_line_may_be_far_from_the_next_faces_foot() {
    let wall = |t: f64| [0.01 * t, 0.2 * t * t];
    let [from, foot] = [-1e-4, 1.0].map(|t| on(&wall, t));
    let along = length(&wall, [-1e-4, 1.0]);
    let left = seam(-Vec3::X)
        .left(from, foot, Vec3::Y, along, ZONE)
        .unwrap();
    let run = length(&wall, [0.0, 1.0]);
    let other = Point3::new(run, 1.0, 0.0);
    let share = 2e-4;
    assert!(share * foot.distance(other) > 5e-5);
    assert!(share * 2.0 * left > share * foot.distance(other), "{left}");
}

/// On an ellipse of 10 by 1 and on a cubic, wherever the edge stands before the seam and the foot past
/// it: the seam is between them, and what is left is no less than the wall's own length from it on.
#[test]
fn the_length_left_past_a_seam_is_bounded_on_any_section() {
    let long = |t: f64| [10.0 * fmath::sin(t), 1.0 - fmath::cos(t)];
    let tall = |t: f64| [fmath::sin(t), 10.0 * (1.0 - fmath::cos(t))];
    let cubic = |t: f64| [t, 3.0 * t * t * t - t * t];
    let walls: [&dyn Fn(f64) -> [f64; 2]; 3] = [&long, &tall, &cubic];
    for (n, wall) in walls.into_iter().enumerate() {
        for a in [-1.5, -0.7, -0.1, -1e-3] {
            for b in [1e-3, 0.1, 0.7, 1.5] {
                let [from, foot] = [a, b].map(|t| on(wall, t));
                let left = seam(-Vec3::X).left(from, foot, Vec3::Y, length(wall, [a, b]), ZONE);
                let run = length(wall, [0.0, b]);
                assert!(
                    left.is_some_and(|l| l >= run),
                    "{n} {a} {b}: {left:?} {run}"
                );
            }
        }
    }
}

/// A foot that goes the other way round a hole's wall is behind the seam's line too, and has not come
/// over it.
#[test]
fn a_foot_that_goes_round_the_other_way_has_not_passed() {
    let hole = |t: f64| [-5.0 * fmath::sin(t), 5.0 * (1.0 - fmath::cos(t))];
    for [a, b] in [[2.4, 3.6], [2.8, 4.6], [1.6, 3.3]] {
        let [from, foot] = [a, b].map(|t| on(&hole, t));
        let seam = seam(-Vec3::X);
        assert!(seam.behind(from) > 0.0 && seam.behind(foot) < 0.0);
        let left = seam.left(from, foot, Vec3::Y, length(&hole, [a, b]), ZONE);
        assert_eq!(left, None, "{a} {b}");
    }
}

/// What the top of [`part`] falls away as from x = 45 on: a round of 15, the parabola of the same drop,
/// or a quarter of an ellipse 15 wide and 8 high.
#[derive(Debug, Clone, Copy)]
enum Fall {
    Round,
    Parabola,
    Ellipse,
}

/// A block of 60 by 60 by 20 whose top falls away smoothly from x = 45 on, as nets, cut by an upright
/// wall 45 degrees to that side. The wall's rim on the fall stops at x = 45 + `eps`, at an end wall 150
/// degrees round from it. `hand` is the side of the wall the part is on.
fn part(fall: Fall, hand: f64, eps: f64) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let low = if matches!(fall, Fall::Ellipse) {
        12.0
    } else {
        5.0
    };
    let (foot, top) = (p(60.0, low), p(45.0, 20.0));
    let wall = match fall {
        Fall::Round => Segment::arc(p(45.0, 5.0), foot, top, Sense::Forward),
        Fall::Parabola => Segment::Cubic {
            start: foot,
            c1: p(55.0, 15.0),
            c2: p(50.0, 20.0),
            end: top,
        },
        Fall::Ellipse => Segment::Ellipse {
            centre: p(45.0, low),
            major: Vec2::new(15.0, 0.0),
            ratio: 8.0 / 15.0,
            start: foot,
            end: top,
            sense: Sense::Forward,
        },
    };
    let sides = vec![
        Segment::line(p(0.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), foot),
        wall,
        Segment::line(top, p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    // the profile's x and y are the part's x and z
    let at = Frame::new(Point3::new(0.0, 60.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let block = pulled(sides, &at, 60.0);
    let h = 0.5_f64.sqrt();
    let at = |run: f64, across: f64| {
        p(
            45.0 + eps - h * run - hand * h * across,
            30.0 + h * run - hand * h * across,
        )
    };
    let mut ring = [
        at(-10.0, 0.0),
        at(0.0, 0.0),
        at(28.0 * fmath::sin(core::f64::consts::FRAC_PI_3), 14.0),
        at(-10.0, 28.0),
    ];
    if hand > 0.0 {
        ring.reverse();
    }
    let ring = (0..4).map(|i| Segment::line(ring[i], ring[(i + 1) % 4]));
    let up = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let kept = pulled(ring.collect(), &up, 22.0);
    let drawn = boolean(
        &block,
        &kept,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    );
    let drawn = drawn.unwrap().body;
    scx_bodyq::nurbs_twin(&drawn, &[]).unwrap().body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn pulled(sides: Vec<Segment>, at: &Frame, by: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let mm = Length::from_mm;
    let span = scx_make::Span::new(mm(0.0), mm(by));
    scx_make::extrude(&region, at, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge of `body` through the middle of which `near` holds.
fn edge(body: &Brep, near: impl Fn(Point3) -> bool) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => near(curve.point(interval.mid())),
        EdgeShape::Collapsed => false,
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

/// The rim of the skew wall on the falling one.
fn rim(body: &Brep, eps: f64) -> EdgeId {
    let along = 0.1..6.9;
    edge(body, |q| {
        (q.x + q.y - 75.0 - eps).abs() < 1e-3 && along.contains(&(q.x - 45.0 - eps)) && q.z > 5.1
    })
}

fn chamfered(body: &Brep, eps: f64, size: f64, cx: &mut Cx<'_>) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![rim(body, eps)],
        size: crate::Size::Chamfer(Chamfer::Equal(Length::from_mm(size))),
        section: Section::Chord,
    };
    crate::blend_with(body, &[ask], &BlendOptions::default(), cx)
}

/// `body` with `e` cut in `n` pieces.
fn cut_up(body: &Brep, e: EdgeId, n: u32) -> Brep {
    let mut draft = body.edit();
    let EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape() else {
        panic!("a collapsed edge");
    };
    let at: Vec<f64> = (1..n)
        .map(|i| interval.evaluate(f64::from(i) / f64::from(n)))
        .collect();
    draft.split_edge_at(e, &at).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// A wall whose smooth edge is in 40 or 160 pieces: each is a seam of it, and four times
/// the pieces cost some four times the work, not sixteen.
#[test]
fn a_walls_split_seams_are_each_read_once() {
    let whole = part(Fall::Round, 1.0, 0.5);
    let e = edge(&whole, |q| {
        (q.x - 45.0).abs() < 1e-6 && (q.z - 20.0).abs() < 1e-6
    });
    let read = |n: u32| {
        let body = cut_up(&whole, e, n);
        let wall = body.edge(e).unwrap().fins().next().unwrap().face;
        let mut budget = Budget::new(u64::MAX);
        let found = seams(&body, wall, &mut budget, &Stop::new()).unwrap();
        let straight = found
            .iter()
            .filter(|s| s.line.direction().dot(Vec3::Y).abs() > 0.999);
        assert_eq!(straight.count(), n as usize);
        let used = budget.used();
        let short = seams(&body, wall, &mut Budget::new(used - 1), &Stop::new());
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        used
    };
    let [few, many] = [40, 160].map(read);
    assert!(many <= 5 * few && many >= 3 * few, "{few} {many}");
}

/// The read of a finished chamfer, at every grant short of its work and with the stop set: it ends by
/// name, whichever read the grant or the stop falls in.
#[test]
fn a_chamfers_read_ends_with_its_grant_and_its_stop() {
    let doc = Document::default();
    let body = part(Fall::Round, 1.0, 0.5);
    let made = chamfered(&body, 0.5, 1.0, &mut PlainCx::new().cx(&doc)).unwrap();
    let mut full = Budget::new(u64::MAX);
    each_face(&body, &made, &mut full, &Stop::new()).unwrap();
    let used = full.used();
    assert!(used > 100, "{used}");
    for grant in (0..used).step_by(7).chain([used - 1]) {
        let mut budget = Budget::new(grant);
        let got = each_face(&body, &made, &mut budget, &Stop::new());
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
    }
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(u64::MAX);
    let got = each_face(&body, &made, &mut budget, &stop);
    assert!(matches!(got, Err(InsertError::Stopped)));
    assert_eq!(budget.used(), 0);
}

/// A chamfer's face whose end is in 400 pieces: none runs along a foot, and each is paid for on the
/// way past it.
#[test]
fn the_edges_along_no_foot_are_paid_for() {
    let doc = Document::default();
    let body = part(Fall::Round, 1.0, 0.5);
    let mut made = chamfered(&body, 0.5, 1.0, &mut PlainCx::new().cx(&doc)).unwrap();
    let (face, edge) = (made.made[0].face, made.made[0].edge);
    let read = |made: &Blended, grant: u64| {
        let face = made.done.body.face(face).unwrap();
        let MadeBlend::Rolled(of) = &made.made[0].blend else {
            panic!("no blend");
        };
        let sheet = Sheet::of(face, of, &mut Budget::unlimited(), &Stop::new());
        let sheet = sheet.unwrap().unwrap();
        let mut budget = Budget::new(grant);
        let got = sheet.runs_on(&body, edge, &mut budget, &Stop::new());
        let end = sheet.face.loops().flat_map(scx_brep::Loop::uses).find(|u| {
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                return false;
            };
            (0..2).all(|k| sheet.read((*u, interval.mid()), k).1 < 0.9)
        });
        (got, budget.used(), end.unwrap().edge().id())
    };
    let (got, whole, end) = read(&made, u64::MAX);
    got.unwrap();
    made.done.body = cut_up(&made.done.body, end, 400);
    let (got, cut, _) = read(&made, u64::MAX);
    got.unwrap();
    assert_eq!(cut, whole + 399);
    let (got, ..) = read(&made, cut - 1);
    assert!(matches!(got, Err(InsertError::Exhausted(_))));
}

/// The chamfer runs on past the fall's side, its sections started on the flat there and its feet over
/// the seam. The parabola at 2.0 is not among them: it takes 1.4e-2 mm3 too
/// much, as before the row (88, PF11737). The truths are integrated apart from the kernel, the foot
/// walked along the walls as they are.
#[test]
fn a_chamfer_runs_on_past_the_side_of_round_and_parabola_and_ellipse() {
    let doc = Document::default();
    let truths = [
        (Fall::Round, 0.5, &[5.330_617, 22.584_715][..]),
        (Fall::Parabola, 0.3, &[5.404_648]),
        (Fall::Ellipse, 0.5, &[5.307_498, 22.446_325]),
    ];
    let mut off = Vec::new();
    for (fall, eps, truths) in truths {
        let body = part(fall, 1.0, eps);
        for (size, &truth) in [1.0, 2.0].into_iter().zip(truths) {
            let made = chamfered(&body, eps, size, &mut PlainCx::new().cx(&doc));
            let removed = made.map(|m| volume(&body) - volume(&m.done.body));
            if !removed.as_ref().is_ok_and(|r| (r - truth).abs() < 5e-5) {
                off.push(format!("{fall:?} {size}: {removed:?}, not {truth}"));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A block of 60 by 60 by 20 whose top falls away as a round of 15 from x = 45 on, and of it the part
/// inside a ring whose rim on the flat comes to a corner. In the rim's own axes, along it to the corner
/// and across it into the part, the ring runs from the corner round an arc of radius 4, the part inside,
/// that reaches farthest along the rim at 1.0625 across, and back to the rim 20 before the corner. The
/// foot of a chamfer of 2 comes to the line x = 45 at `at` along the rim, past the part: the line meets
/// the arc farther across. With no `at` the top is flat all over.
fn cornered(at: Option<f64>) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let falls = at.is_some();
    let at = at.unwrap_or(0.0);
    let mut sides = vec![
        Segment::line(p(0.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), p(60.0, 5.0)),
        Segment::arc(p(45.0, 5.0), p(60.0, 5.0), p(45.0, 20.0), Sense::Forward),
        Segment::line(p(45.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    if !falls {
        sides.splice(
            1..4,
            [
                Segment::line(p(60.0, 0.0), p(60.0, 20.0)),
                Segment::line(p(60.0, 20.0), p(0.0, 20.0)),
            ],
        );
    }
    let up = Frame::new(Point3::new(0.0, 60.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let block = pulled(sides, &up, 60.0);
    let to = |along: f64, across: f64| {
        let [run, into] = [Vec2::new(0.391, 0.920_386), Vec2::new(0.920_386, -0.391)];
        p(45.0, 30.0) + run * (along - at) + into * (across - 2.0)
    };
    let middle = 1.0625_f64;
    let back = (16.0 - middle * middle).sqrt();
    let (corner, far, rim) = (to(0.0, 0.0), to(-back, middle + 4.0), to(-20.0, 0.0));
    // the axes above are left-handed
    let ring = vec![
        Segment::arc(to(-back, middle), corner, far, Sense::Reversed),
        Segment::line(far, rim),
        Segment::line(rim, corner),
    ];
    let at = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let kept = pulled(ring, &at, 22.0);
    boolean(
        &block,
        &kept,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The chamfer of 2 of [`cornered`]'s rim on the flat, through one of the two public entries.
fn on_flat(at: Option<f64>, step: bool) -> Result<Blended, InsertError> {
    let body = cornered(at);
    let blend = if step {
        crate::blend_step
    } else {
        crate::blend_with
    };
    let ask = [rim_ask(&body, at, Chamfer::Equal(Length::from_mm(2.0)))];
    let doc = Document::default();
    let mut cx = PlainCx::new();
    blend(&body, &ask, &BlendOptions::default(), &mut cx.cx(&doc))
}

/// [`cornered`]'s rim on the flat, asked as `size`.
fn rim_ask(body: &Brep, at: Option<f64>, size: Chamfer) -> BlendAsk {
    // the corner is 2 across from the place the line is crossed at
    let across = Vec3::new(0.920_386, -0.391, 0.0);
    let run = Vec3::new(0.391, 0.920_386, 0.0);
    let corner = Point3::new(45.0, 30.0, 20.0) - run * at.unwrap_or(0.0) - across * 2.0;
    let e = edge(body, |q| {
        (q - corner).dot(across).abs() < 1e-3 && (q.z - 20.0).abs() < 1e-6
    });
    BlendAsk {
        edges: vec![e],
        size: crate::Size::Chamfer(size),
        section: Section::Chord,
    }
}

/// The chamfer of 2 of `body`, [`cornered`] at `at`, before it is checked.
fn unchecked(body: &Brep, at: f64) -> Blended {
    let ask = [rim_ask(
        body,
        Some(at),
        Chamfer::Equal(Length::from_mm(2.0)),
    )];
    let doc = Document::default();
    let mut cx = PlainCx::new();
    crate::insert::step_within(body, &ask, &BlendOptions::default(), &mut cx.cx(&doc)).unwrap()
}

/// `made` with each line of its one face written as a net of degree one that goes on by `h` past both its
/// ends. The edges, their intervals and the body are the same.
fn lines_as_nets(made: &mut Blended, h: f64) {
    let face = made.made[0].face;
    let body = &made.done.body;
    let lines: Vec<_> = (body.face(face).unwrap().uses())
        .filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve {
                curve: curve @ Curve::Line(_),
                interval,
            } => Some((u.edge().id(), curve.clone(), *interval)),
            _ => None,
        })
        .collect();
    assert!(lines.len() > 2);
    let mut draft = body.edit();
    for (e, line, interval) in lines {
        let (a, b) = (interval.min() - h, interval.max() + h);
        let knots = scx_nurbs::KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = [a, b].map(|t| {
            let p = line.point(t);
            [p.x, p.y, p.z]
        });
        let net = scx_nurbs::NurbsCurve::new(knots, points.to_vec(), None).unwrap();
        draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(net.into()),
            interval,
        };
    }
    made.done.body = draft.finish(&Document::default()).unwrap().0;
}

/// t2's 1394Q: what a net's points reach is no station the foot stands at. With the foot's line written
/// as a net that goes on 0.25 past the part, over the place it comes to the seam's line, the read is as it
/// is of the line itself: refused, marked, clear.
#[test]
fn a_foots_net_that_goes_on_past_the_part_covers_nothing_there() {
    for at in [0.05, 0.1, 0.2] {
        let body = cornered(Some(at));
        for h in [None, Some(0.0), Some(0.25)] {
            let mut made = unchecked(&body, at);
            if let Some(h) = h {
                lines_as_nets(&mut made, h);
            }
            let read = each_face(&body, &made, &mut Budget::unlimited(), &Stop::new());
            if at == 0.05 {
                assert!(
                    matches!(read, Err(InsertError::PastSeamEnd { off, .. }) if (off - 2.55282e-5).abs() < 1e-9),
                    "{h:?}: {read:?}"
                );
            } else {
                let owes = if at == 0.1 {
                    vec![made.made[0].face]
                } else {
                    vec![]
                };
                assert_eq!(read.unwrap(), owes, "{at} {h:?}");
            }
        }
    }
}

/// A use taken for one along a foot by its ends and its middle alone is a sample: a bow between them is
/// not seen. One whose whole reach is along the foot is none.
#[test]
fn a_use_told_to_run_along_a_foot_by_three_places_is_a_sample() {
    let body = cornered(Some(0.2));
    let made = unchecked(&body, 0.2);
    let sheet = flat_sheet(&made);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let whole = sheet.reaches(&mut budget, &stop).unwrap().unwrap();
    let seam = seam(Vec3::X);
    for k in 0..2 {
        let mut read = |reach: &[Option<Reach>]| {
            let covered = covered_by(reach, k, &stop).unwrap();
            let flat = Some((reach, &covered[..]));
            sheet
                .on_wall(&seam, k, ZONE, flat, &mut budget, &stop)
                .unwrap()
        };
        let (clear, covered, guessed) = read(&whole);
        assert!(!guessed && covered.len() == 1);
        for foot in 0..2 {
            let mut bowed = whole.clone();
            let r = (bowed.iter_mut().flatten())
                .find(|r| r.along(foot))
                .unwrap();
            r.v = [r.v[0].min(0.9), r.v[1].max(0.1)];
            let (as_before, on, guessed) = read(&bowed);
            assert!(guessed, "{k} {foot}");
            assert_eq!(as_before, clear);
            // the same stations, read off the face
            assert!((on[0][0] - covered[0][0]).abs() + (on[0][1] - covered[0][1]).abs() < 1e-9);
        }
    }
}

/// A stretch of a flat face whose feet are root two apart, read without rounding.
fn stretch(station: [f64; 2], v: [f64; 2], ends: [f64; 2]) -> Reach {
    Reach {
        station,
        v,
        ends,
        at: [None; 2],
        slack: 0.0,
        chord: 2.0_f64.sqrt(),
        off: 0.0,
    }
}

/// t2's 1395P: two straight pieces of a foot four zones apart, the seam crossed between them. Far off in
/// z their ends' rounding is over the gap, and it stays a gap: the stretch beside them is asked.
#[test]
fn a_gap_in_a_foot_is_not_closed_by_rounding() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    sheet.chart = along_x();
    let Chart::Flat(f) = &sheet.chart else {
        panic!("not flat");
    };
    let seam = diagonal(3.0 * 2.0_f64.sqrt() + 5e-5);
    for z in [0.0, 8_589_934_592.0] {
        let piece = |ends: [f64; 2]| {
            Some(Reach {
                slack: f.slack(z + 2.0, 1.0),
                ..stretch(ends, [1.0, 1.0], ends)
            })
        };
        let reach = [piece([-1.0, -2e-5]), piece([2e-5, 1.0]), None];
        let covered = covered_by(&reach, 1, &Stop::new()).unwrap();
        assert_eq!(covered.len(), 2, "{z}: {covered:?}");
        assert!(covered[0][1] <= -2e-5 && covered[1][0] >= 2e-5);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let of = (&seam, 1, ZONE);
        let shown = sheet.shown((&reach, &covered), of, &mut budget, &stop);
        assert_eq!(shown.unwrap(), [true, true, false], "{z}");
    }
}

/// t2's 1395P: a boundary that leans off a foot by `q`, on a chord of 100000 mm, stands within a share of
/// 1e-9 of it five zones off. The crossing one along the foot is on the part at no lean alone.
#[test]
fn a_boundary_that_leaves_a_foot_is_told_by_its_distance() {
    let made = on_flat(Some(0.2), false).unwrap();
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let size = [4.0, 1e5, 1.0].map(Length::from_mm);
    let block = made::block(&at, size, &Document::default()).unwrap().body;
    let low = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z.abs() < 1e-9);
    let face = block.faces().find(low).unwrap();
    // the corner at the top's start, wherever the block is drawn from
    let corner = (face.uses())
        .map(|u| u.start().point())
        .min_by(|a, b| (a.x - a.y).total_cmp(&(b.x - b.y)))
        .unwrap();
    for (q, off, inside) in [
        (0.0, 0.0, true),
        (5e-5, 5.0000002e-5, false),
        (1.5e-4, 1.49999993e-4, false),
    ] {
        let h = 1.0 / f64::sqrt(1.0 + q * q);
        let run = Vec3::new(h, q * h, 0.0);
        let left = Vec3::new(-q * h, h, 0.0);
        let feet = [Vec3::Z - left, Vec3::Z + left].map(|f| f * 5e4);
        let sheet = Sheet {
            face,
            blend: flat_sheet(&made).blend,
            chart: Chart::Flat(Flat {
                t: 0.0,
                on: corner - feet[1],
                run,
                feet,
            }),
        };
        let crossing = corner + run;
        // the boundary is straight up from the foot's place there, near enough
        assert!((crossing.y - corner.y - off).abs() < 1e-9, "{q}");
        let down = run - left - Vec3::Z;
        let dir = down * (1.0 / down.length());
        let up = (left + Vec3::Z) * 0.5_f64.sqrt();
        let into = (run * 2.0_f64.sqrt() + up) * (-1.0 / 3.0_f64.sqrt());
        let seam = Seam {
            line: Line::new(crossing - dir, dir).unwrap(),
            into,
            length: 1.0 + 5e-5,
            ..seam(Vec3::X)
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let reach = sheet.reaches(&mut budget, &stop).unwrap().unwrap();
        let covered = covered_by(&reach, 1, &stop).unwrap();
        assert_eq!(covered.len(), usize::from(inside), "{q}: {covered:?}");
        let got = sheet.passes_inside((&seam, 1), &covered, &mut budget, &stop);
        assert_eq!(got.unwrap(), inside, "{q}");
        // and by the boundary alone, at stations far from zero as well
        for t in [0.0, 1_099_511_627_776.0] {
            let far = sheet_at(&sheet, t);
            let got = far.passes_inside((&seam, 1), &[], &mut budget, &stop);
            assert_eq!(got.unwrap(), inside, "{q} {t}");
        }
    }
}

/// `sheet`, flat, with its own point counted as station `t`.
fn sheet_at<'a>(sheet: &Sheet<'a>, t: f64) -> Sheet<'a> {
    let Chart::Flat(f) = &sheet.chart else {
        panic!("not flat");
    };
    Sheet {
        face: sheet.face,
        blend: sheet.blend.clone(),
        chart: Chart::Flat(Flat { t, ..*f }),
    }
}

/// t2's 1397V: a foot comes to a seam's line a step `d` on from a station that may be far from zero. A
/// quarter of `d` past the seam's end it is on no seam, and the stretch is asked; as much before the end
/// it is. A known stretch whose stations do not tell the places apart is asked as well.
#[test]
fn a_crossing_is_told_at_stations_far_from_zero() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    sheet.chart = along_x();
    for t in [0.0, 536_870_912.0, 1_099_511_627_776.0] {
        let sheet = sheet_at(&sheet, t);
        for d in [5e-5, 4e-8] {
            for (by, reaches) in [(0.75, false), (1.25, true)] {
                let a = Point3::new(by * d, 1.0 + (by - 1.0) * d, 0.0);
                let ends = [a, a - Vec3::new(1.0, 1.0, 0.0)];
                for [a, b] in [ends, [ends[1], ends[0]]] {
                    let dir = (b - a).normalized().unwrap().as_vec();
                    let seam = Seam {
                        line: Line::new(a, dir).unwrap(),
                        into: Vec3::new(dir.y, -dir.x, 0.0),
                        length: a.distance(b),
                        ..seam(Vec3::X)
                    };
                    let covered = [[t - 0.1, t + 1.1]];
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let what = format!("{t} {d} {by}");
                    let inside = sheet.passes_inside((&seam, 1), &covered, &mut budget, &stop);
                    assert_eq!(inside.unwrap(), reaches, "{what}");
                    let of = (&seam, 1, ZONE);
                    let shown = sheet.shown((&[None], &covered), of, &mut budget, &stop);
                    assert_eq!(shown.unwrap(), [reaches], "{what}");
                }
            }
        }
        // short of the line all along
        let seam = diagonal(1.0);
        let at = [t - 3.0, t - 2.0];
        let clear = sheet.cleared(Some(&stretch(at, [0.4, 0.6], at)), (&seam, 1, ZONE), &[]);
        assert_eq!(clear, t == 0.0, "{t}");
    }
}

/// t2's 1400U: a chord off square to the run by so little that the doubles' product of the two is zero,
/// and a long way along adds it up. The arc's start is halfway between the feet, and its shares hold that,
/// whichever foot is the first and whichever way the arc leaves. With a chord that is square they do too.
#[test]
fn a_chord_nearly_square_to_the_run_drifts_by_what_it_leans() {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let span = Extent1d::new(0.0, 0.3).unwrap();
    for e in [0.0, 1.0 / (1_u64 << 27) as f64] {
        let run = Vec3::new(1.0 + e, 1.0, 0.0);
        let half = Vec3::new(1.0 - e, -1.0, 0.0) * 0.5;
        assert_eq!(run.dot(half * 2.0), 0.0);
        for n in [16, 22, 30, 40] {
            let start = Point3::ORIGIN + run * (1_u64 << n) as f64 + Vec3::Z;
            for (first, way) in [(-1.0, 1.0), (-1.0, -1.0), (1.0, 1.0), (1.0, -1.0)] {
                let f = Flat {
                    t: 0.0,
                    on: Point3::ORIGIN,
                    run,
                    feet: [Vec3::Z + half * first, Vec3::Z - half * first],
                };
                let to = Vec3::X * way;
                let at = Frame::new(start - to * 0.25, Vec3::Z, to).unwrap();
                let arc = Circle::new(at, Length::from_mm(0.25), Sense::Forward).unwrap();
                let got = f.reach((&Curve::Circle(arc), span), [None; 2], &mut budget, &stop);
                let got = got.unwrap().unwrap();
                for k in 0..2 {
                    let (least, most) = (got.least(k), got.most(k));
                    let what = format!("{e} {n} {first} {way} {k}: {least} {most}");
                    assert!(least <= 0.5 && 0.5 <= most, "{what}");
                    // and the start is an end of them
                    let past = (0.5 - least).min(most - 0.5);
                    assert!(past < 1e-9, "{what}");
                }
            }
        }
    }
}

/// A run or a chord whose square is near the end of the doubles tells no range: it is measured.
#[test]
fn a_run_or_a_chord_too_small_for_its_products_tells_nothing() {
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let span = Extent1d::new(0.0, 1.0).unwrap();
    for (run, foot, told) in [(1.0, 1.0, true), (1e-160, 1.0, false), (1.0, 1e-160, false)] {
        let f = Flat {
            t: 0.0,
            on: Point3::ORIGIN,
            run: Vec3::X * run,
            feet: [Vec3::Z * foot, Vec3::Y * foot],
        };
        let got = f.reach(
            (&line, span),
            [None; 2],
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(got.unwrap().is_some(), told, "{run} {foot}");
    }
}

/// Three chamfers of 2 that meet at the end of a step, and the body before them.
fn mitred() -> (Brep, Blended) {
    let p = Point2::new;
    let corners = [
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 25.0),
        (15.0, 25.0),
        (15.0, 10.0),
        (0.0, 10.0),
    ];
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next);
    let sides = sides
        .map(|(&(a, b), &(c, d))| Segment::line(p(a, b), p(c, d)))
        .collect();
    let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let body = pulled(sides, &at, 40.0);
    let mids = [(20.0, 15.0, 10.0), (40.0, 7.5, 10.0), (40.0, 15.0, 17.5)];
    let edges = mids.map(|(x, y, z)| edge(&body, |q| q.distance(Point3::new(x, y, z)) < 1e-6));
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: crate::Size::Chamfer(Chamfer::Equal(Length::from_mm(2.0))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let made = crate::blend_with(
        &body,
        &[ask],
        &BlendOptions::default(),
        &mut PlainCx::new().cx(&doc),
    );
    let made = made.unwrap();
    assert_eq!(made.made.len(), 3);
    (body, made)
}

/// Past the other foot a share is below zero, and a foot past a seam moves the points there as far as
/// between the feet, the other way: such a stretch is not clear by it. Either foot first.
#[test]
fn a_stretch_past_the_other_foot_shifts_too() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    // the crossing is past the seam's end, and up to 0.8 of the foot's length left from it
    let (seam, at) = (diagonal(1.0), [0.2, 0.8]);
    for (k, feet) in [(1, [Vec3::Z, Vec3::Y]), (0, [Vec3::Y, Vec3::Z])] {
        let Chart::Flat(f) = along_x() else {
            panic!("not flat");
        };
        sheet.chart = Chart::Flat(Flat { feet, ..f });
        for (share, clear) in [(-0.5, false), (-1e-6, true), (1e-6, true), (0.5, false)] {
            let v = [f64::min(share, 0.0), f64::max(share, 0.0)];
            let v = if k == 0 { [1.0 - v[1], 1.0 - v[0]] } else { v };
            let got = sheet.cleared(Some(&stretch(at, v, at)), (&seam, k, ZONE), &[]);
            assert_eq!(got, clear, "{k} {share}");
        }
    }
}

/// The same read at a place, on the flats of [`mitred`], whose mitres go half a chord past a foot: a
/// seam's line crosses the section halfway to the kept foot, beyond the seam's end.
#[test]
fn a_place_past_the_other_foot_shifts_too() {
    let (_, made) = mitred();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut seen = [0; 2];
    // each flat's blend, and the same with its two walls in the other order
    let blends = made.made.iter().flat_map(|m| {
        let MadeBlend::Rolled(of) = &m.blend else {
            panic!("no blend");
        };
        let [first, second] = of.supports().clone();
        let turned = Blend::new(
            [second, first],
            of.spine().clone(),
            of.size().clone(),
            of.section(),
        );
        [(m, Blend::clone(of)), (m, turned.unwrap())]
    });
    for (m, of) in blends {
        let face = made.done.body.face(m.face).unwrap();
        let sheet = Sheet::of(face, &of, &mut budget, &stop).unwrap().unwrap();
        let Chart::Flat(f) = &sheet.chart else {
            panic!("not flat");
        };
        for u in face.uses() {
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            for (t, k) in [interval.min(), interval.max()]
                .into_iter()
                .flat_map(|t| [(t, 0), (t, 1)])
            {
                let (station, share) = sheet.read((u, t), k);
                if share > -0.4 {
                    continue;
                }
                let held = f.feet[k];
                let [along, over] = [f.run, held].map(|v| v.normalized().unwrap().as_vec());
                let dir = (along - over) * 0.5_f64.sqrt();
                let crossing = f.from(station) + held * 0.5;
                let seam = Seam {
                    line: Line::new(crossing - dir * 3.0, dir).unwrap(),
                    into: (along + over) * -(0.5_f64.sqrt()),
                    length: 1.0,
                    ..seam(Vec3::X)
                };
                let past = sheet.past((u, t), (&seam, k, ZONE), &mut budget, &stop);
                let past = past.unwrap().unwrap();
                // half the foot's length is left, and each foot may be as far from the line
                let most = share.abs() * held.length();
                assert!((past.most - most).abs() < 1e-4, "{k}: {} {most}", past.most);
                seen[k] += 1;
            }
        }
    }
    assert!(seen[0] > 0 && seen[1] > 0, "{seen:?}");
}

/// Three chamfers that meet at the end of a step: the flats run on past each other's feet, and one's
/// boundary has a stretch past a foot before the one along it. The wall is the face the foot is on, not
/// the flat across that stretch, whose edges are no seams of the wall.
#[test]
fn a_foots_wall_is_not_the_face_across_a_stretch_past_it() {
    let (body, made) = mitred();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for m in &made.made {
        let MadeBlend::Rolled(of) = &m.blend else {
            panic!("no blend");
        };
        let face = made.done.body.face(m.face).unwrap();
        let sheet = Sheet::of(face, of, &mut budget, &stop).unwrap().unwrap();
        let Chart::Flat(f) = &sheet.chart else {
            panic!("not flat");
        };
        for k in 0..2 {
            let wall = sheet.wall(k, &mut budget, &stop).unwrap().unwrap();
            assert!(body.face(wall).is_some(), "{k}");
            let wall = made.done.body.face(wall).unwrap();
            let on = wall.uses().next().unwrap().start().point();
            let n = wall.surface().normal(Point2::ORIGIN, [Approach::Above; 2]);
            let off = (f.on + f.feet[k] - on).dot(n.unwrap().as_vec());
            assert!(off.abs() < 1e-9, "{k}: {off}");
        }
    }
}

/// t2's 1399F: an arc of a circle so large that its centre's distance rounds, reaching out of a foot by a
/// step the rounding hides. Its stations are not all covered, whatever station is counted from; an arc
/// that keeps within the foot is covered. The same for an ellipse.
#[test]
fn an_arc_that_reaches_out_of_a_foot_is_not_covered_by_rounding() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let diagonal = 0.5_f64.sqrt();
    let seam = Seam {
        line: Line::new(Point3::ORIGIN, Vec3::new(diagonal, diagonal, 0.0)).unwrap(),
        into: Vec3::new(diagonal, -diagonal, 0.0),
        ..seam(Vec3::X)
    };
    for r in [30, 40].map(|n| (1_u64 << n) as f64) {
        let h = r / (1_u64 << 56) as f64;
        let on = Point3::new(3.0 * h, 0.0, 0.0);
        let feet = [Vec3::Z * 100.0, Vec3::Y * 100.0];
        let at = Frame::new(
            Point3::new(r, 50.0, 50.0),
            Vec3::new(0.0, 1.0, 1.0),
            -Vec3::X,
        )
        .unwrap();
        let mm = Length::from_mm;
        let arcs = [
            Curve::Circle(Circle::new(at, mm(r), Sense::Forward).unwrap()),
            Curve::Ellipse(Ellipse::new(at, mm(r), mm(0.5 * r), Sense::Forward).unwrap()),
        ];
        let within = Extent1d::new(-16.0 / r, 16.0 / r).unwrap();
        for t in [0.0, 4_194_304.0, -4_194_304.0] {
            let run = Vec3::X;
            sheet.chart = Chart::Flat(Flat { t, on, run, feet });
            let Chart::Flat(f) = &sheet.chart else {
                panic!("not flat");
            };
            for (from, inside) in [(2.0, false), (11.0, true)] {
                let ends = [on - run * (from * h), on + run];
                let [a, b] = ends.map(|p| p + feet[1]);
                let foot = Curve::Line(Line::new(a, run).unwrap());
                let long = Extent1d::new(0.0, a.distance(b)).unwrap();
                let mut reach = |curve: &Curve, t| {
                    let got = f.reach((curve, t), [None; 2], &mut budget, &stop);
                    got.unwrap().unwrap()
                };
                let foot = reach(&foot, long);
                assert!(foot.along(1));
                let covered = covered_by(&[Some(foot)], 1, &stop).unwrap();
                for arc in &arcs {
                    let what = format!("{r} {t} {from} {arc:?}");
                    let arc = reach(arc, within);
                    assert!(arc.station[0] <= t - 3.0 * h, "{what}");
                    assert_eq!(sheet.is_covered(&arc, 1, &covered), inside, "{what}");
                    let clear = sheet.cleared(Some(&arc), (&seam, 1, ZONE), &covered);
                    assert_eq!(clear, inside, "{what}");
                }
            }
        }
    }
}

/// What a line, a net and a parabola reach is rounded outward too, though what their points are made of
/// cancels: each touches the station -3h, 3h back from the edge's own point.
#[test]
fn a_lines_a_nets_and_a_parabolas_reach_holds_what_cancels() {
    let r = (1_u64 << 40) as f64;
    let h = r / (1_u64 << 56) as f64;
    let feet = [Vec3::Z * 100.0, Vec3::Y * 100.0];
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let line = Curve::Line(Line::new(Point3::new(-r, 50.0, 50.0), Vec3::X).unwrap());
    let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0, 50.0, 50.0], [1.0, 50.0, 50.0]];
    let net = Curve::Nurbs(
        scx_nurbs::NurbsCurve::new(knots, points, None)
            .unwrap()
            .into(),
    );
    let at = Frame::new(
        Point3::new(0.0, 50.0, 50.0),
        Vec3::new(0.0, 1.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let bowl = Curve::Parabola(Parabola::new(at, Length::from_mm(r), Sense::Forward).unwrap());
    let f = Flat {
        t: 0.0,
        on: Point3::new(3.0 * h, 0.0, 0.0),
        run: Vec3::X,
        feet,
    };
    let span = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    for (curve, t) in [
        (&line, span(r, r + 1.0)),
        (&net, span(0.0, 1.0)),
        (&bowl, span(-1.0 / r, 1.0 / r)),
    ] {
        let got = f.reach((curve, t), [None; 2], &mut budget, &stop);
        let got = got.unwrap().unwrap();
        assert!(got.station[0] < -3.0 * h, "{curve:?}: {:?}", got.station);
        // by no more than the rounding of what is added up
        assert!(
            got.station[0] > -3.0 * h - 0.1,
            "{curve:?}: {:?}",
            got.station
        );
    }
}

/// t2's 1396S: a seam nearly square to the edge, from 3 off a foot to two zones short of it or past it.
/// Where the crossing is on the seam is read along the seam, so it is told at any lean; the section there
/// runs nearly along the line, and says nothing. Either way round, and moved. A seam that is square is
/// told alike, and with it nothing is to be read either way: no section comes to its line.
#[test]
fn a_seam_nearly_square_to_the_edge_is_told_by_its_own_ends() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    let lean = |n: u64| 1.0 / (1_u64 << n) as f64;
    for (k, d) in [
        (1.0, 0.0),
        (1.0, lean(18)),
        (1.0, lean(37)),
        (1.0, lean(39)),
        (1.0, -lean(37)),
        (65_536.0, 0.0),
        (65_536.0, lean(18)),
        (1_048_576.0, lean(12)),
        (1_048_576.0, lean(18)),
    ] {
        for moved in [Vec3::ZERO, Vec3::new(16.0, -32.0, 64.0)] {
            sheet.chart = Chart::Flat(Flat {
                t: 0.0,
                on: Point3::ORIGIN + moved,
                run: Vec3::X,
                feet: [Vec3::Z, Vec3::Y],
            });
            for (e, reaches) in [(2e-5, false), (-2e-5, true)] {
                let ends =
                    [[k, 4.0], [k + d, 1.0 + e]].map(|[x, y]| Point3::new(x, y, 0.0) + moved);
                for [a, b] in [ends, [ends[1], ends[0]]] {
                    let dir = (b - a).normalized().unwrap().as_vec();
                    let seam = Seam {
                        line: Line::new(a, dir).unwrap(),
                        into: Vec3::new(dir.y, -dir.x, 0.0),
                        length: a.distance(b),
                        ..seam(Vec3::X)
                    };
                    let covered = [[k - 0.1, k + 1.1]];
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let what = format!("{k} {d:e} {e} {moved:?}");
                    let inside = sheet.passes_inside((&seam, 1), &covered, &mut budget, &stop);
                    assert_eq!(inside.unwrap(), reaches, "{what}");
                    let of = (&seam, 1, ZONE);
                    let shown = sheet.shown((&[None], &covered), of, &mut budget, &stop);
                    assert_eq!(shown.unwrap(), [reaches || d == 0.0], "{what}");
                }
            }
        }
    }
}

/// A trim that turns back comes to every station between its ends and to no other that is sure: the
/// stretches are joined where their ends touch within their rounding, and rounded inward.
#[test]
fn only_the_stations_between_a_trims_ends_are_covered() {
    let foot = |station, ends| {
        Some(Reach {
            slack: 1e-12,
            ..stretch(station, [1.0, 1.0], ends)
        })
    };
    let mut reach = [
        foot([-1.0, 3.0], [0.0, 1.0]),
        foot([1.0, 2.0], [1.0 + 1e-13, 2.0]),
        None,
        foot([2.0, 4.0], [2.0 + 1e-9, 3.0]),
        // of no length but its rounding
        foot([5.0, 6.0], [5.0, 5.0]),
    ];
    let covered = covered_by(&reach, 1, &Stop::new()).unwrap();
    // that the rounding may bridge a gap does not close it
    let last = [2.0 + 1e-9 + 1e-12, 3.0 - 1e-12];
    let want = [
        [1e-12, 1.0 - 1e-12],
        [1.0 + 1e-13 + 1e-12, 2.0 - 1e-12],
        last,
    ];
    assert_eq!(covered, want);
    // one vertex does, and no farther than the rounding
    let any = cornered(None);
    let v: Vec<_> = any.vertices().map(|v| Some(v.id())).take(4).collect();
    for (r, at) in [(0, [v[0], v[1]]), (1, [v[1], v[2]]), (3, [v[2], v[3]])] {
        reach[r].as_mut().unwrap().at = at;
    }
    let covered = covered_by(&reach, 1, &Stop::new()).unwrap();
    assert_eq!(covered, [[1e-12, 2.0 - 1e-12], last]);
    assert!(covered_by(&reach, 0, &Stop::new()).unwrap().is_empty());
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        covered_by(&reach, 1, &stop),
        Err(InsertError::Stopped)
    ));
}

/// A foot in `n` pieces and as many stretches beside them, one of them past the line where the foot is
/// not: each stretch is one unit, the crossing is told once, and every shorter grant ends the read.
#[test]
fn a_foot_in_many_pieces_is_read_in_line_with_their_number() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    sheet.chart = along_x();
    let seam = diagonal(1.0);
    let read = |n: u32, grant: u64| {
        let at = |i: u32| -1.0 - f64::from(n - i);
        let mut reach: Vec<Option<Reach>> = Vec::new();
        let piece = |a: f64, v: [f64; 2]| Some(stretch([a, a + 0.5], v, [a, a + 0.5]));
        for i in 0..n {
            reach.push(piece(at(i), [1.0, 1.0]));
            reach.push(piece(at(i) + 0.5, [0.4, 0.6]));
        }
        reach.push(piece(1e-3, [0.4, 0.6]));
        let stop = Stop::new();
        let covered = covered_by(&reach, 1, &stop).unwrap();
        assert_eq!(covered.len(), n as usize);
        let mut budget = Budget::new(grant);
        let shown = sheet.shown((&reach, &covered), (&seam, 1, ZONE), &mut budget, &stop);
        (shown, budget.used())
    };
    let mut work = Vec::new();
    for n in [40, 80] {
        let (shown, used) = read(n, u64::MAX);
        let shown = shown.unwrap();
        assert!(shown[..shown.len() - 1].iter().all(|&x| x) && !shown[shown.len() - 1]);
        assert_eq!(used, 2 * u64::from(n) + 1);
        for grant in [0, used / 2, used - 1] {
            assert!(matches!(read(n, grant).0, Err(InsertError::Exhausted(_))));
        }
        work.push(used);
    }
    assert_eq!(work[1] - work[0], 80);
}

/// The chamfer of 2 at 45 degrees, from either face, is the equal one's body and is told as it is, though
/// the foot the angle leads to is held at no distance.
#[test]
fn an_angled_flat_chamfer_is_told_as_the_equal_one() {
    for at in [0.05, 0.1, 0.2] {
        let body = cornered(Some(at));
        let rim = rim_ask(&body, Some(at), Chamfer::Equal(Length::from_mm(2.0))).edges[0];
        let sides: Vec<FaceId> = body.edge(rim).unwrap().fins().map(|f| f.face).collect();
        for along in sides {
            let ask = [rim_ask(
                &body,
                Some(at),
                Chamfer::DistanceAngle {
                    distance: Length::from_mm(2.0),
                    angle: core::f64::consts::FRAC_PI_4,
                    along,
                },
            )];
            let doc = Document::default();
            let mut cx = PlainCx::new();
            let opts = BlendOptions::default();
            let made = crate::blend_with(&body, &ask, &opts, &mut cx.cx(&doc));
            if at == 0.05 {
                assert!(
                    matches!(made, Err(InsertError::PastSeamEnd { off, .. }) if (off - 2.55282e-5).abs() < 1e-9),
                    "{:?}",
                    made.err()
                );
            } else {
                assert_eq!(marked(&made.unwrap()), at == 0.1, "{at}");
            }
        }
    }
}

/// The edge along x through the origin, its feet one off along z and along y.
fn along_x() -> Chart<'static> {
    Chart::Flat(Flat {
        t: 0.0,
        on: Point3::ORIGIN,
        run: Vec3::X,
        feet: [Vec3::Z, Vec3::Y],
    })
}

/// The seam on the line y = 1 - x, from (-3, 4) on, `length` long.
fn diagonal(length: f64) -> Seam {
    let h = 0.5_f64.sqrt();
    Seam {
        line: Line::new(Point3::new(-3.0, 4.0, 0.0), Vec3::new(h, -h, 0.0)).unwrap(),
        into: Vec3::new(-h, -h, 0.0),
        length,
        ..seam(Vec3::X)
    }
}

/// The sheet of the one face of `made`, which is a plane.
fn flat_sheet(made: &Blended) -> Sheet<'_> {
    let [m] = &made.made[..] else {
        panic!("not one face");
    };
    let MadeBlend::Rolled(of) = &m.blend else {
        panic!("no blend");
    };
    let face = made.done.body.face(m.face).unwrap();
    assert!(matches!(face.surface(), Surface::Plane(_)));
    let sheet = Sheet::of(face, of, &mut Budget::unlimited(), &Stop::new());
    sheet.unwrap().unwrap()
}

/// Whether the finished body owes [`Owed::ChamferAlong`], and its report says so.
fn marked(made: &Blended) -> bool {
    let owed = Owed::ChamferAlong;
    let kind = scx_brep::op::WarningKind::Sampled { owed };
    let said = made.done.report.warnings.iter().any(|w| w.kind == kind);
    let kept = scx_brep::op::sampled_warnings(&made.done.body);
    assert_eq!(said, kept.iter().any(|w| w.kind == kind));
    said
}

/// A chamfer between two planes, a plane itself, whose foot comes to a seam's line past the part. The arc
/// it ends on reaches 0.14370 along the rim, the farthest of the 17 places read on it 0.14322. Through
/// both entries: refused where the next face is far off, marked where a place read is past the line, and
/// where none is but the arc between two of them is; not marked where the whole arc keeps short of the
/// line, nor where there is no seam.
#[test]
fn a_flat_chamfer_owes_what_samples_decide() {
    for step in [false, true] {
        let far = on_flat(Some(0.05), step);
        assert!(
            matches!(far, Err(InsertError::PastSeamEnd { off, .. }) if off > 1e-5 && off < 4e-5),
            "{step}: {:?}",
            far.err()
        );
        for (at, owes) in [
            (Some(0.1), true),
            (Some(0.1435), true),
            (Some(0.2), false),
            (None, false),
        ] {
            let made = on_flat(at, step).unwrap();
            assert_eq!(marked(&made), owes, "{at:?} {step}");
        }
    }
    // at 0.1435 it is a miss that is marked
    let made = on_flat(Some(0.1435), false).unwrap();
    let sheet = flat_sheet(&made);
    let end = (sheet.face.loops().flat_map(scx_brep::Loop::uses))
        .find(|u| matches!(u.edge().shape(), EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_))))
        .unwrap();
    let EdgeShape::Curve { interval, .. } = end.edge().shape() else {
        panic!("a collapsed edge");
    };
    let farthest = |n: u32| {
        (0..=n)
            .map(|i| {
                let t = interval.evaluate(f64::from(i) / f64::from(n));
                let q = sheet.face.surface().point(end.uv_at(t));
                // along the rim from its corner
                (q - Point3::new(45.0, 30.0, 20.0)).dot(Vec3::new(0.391, 0.920_386, 0.0)) + 0.1435
            })
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let (read, whole) = (farthest(PARTS), farthest(4096));
    assert!(read < 0.1434 && whole > 0.1436, "{read} {whole}");
}

/// A trim whose station is 0.0001 - 0.5 (t - 1/32)^2 is past the line by that much between its first two
/// places read, all of which are short of it: only what the whole stretch reaches tells it from one that
/// keeps 0.0001 short.
#[test]
fn a_trim_past_the_line_between_two_places_is_not_clear() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    sheet.chart = along_x();
    // its edge ended before this stretch
    let seam = diagonal(1.0);
    for (most, clear) in [(1e-4, false), (-1e-4, true)] {
        let x = |t: f64| most - 0.5 * (t - 1.0 / 32.0) * (t - 1.0 / 32.0);
        assert!((0..=PARTS).all(|i| x(f64::from(i) / f64::from(PARTS)) < 0.0));
        let reach = stretch([x(1.0), most], [0.4, 0.6], [x(1.0), x(0.0)]);
        assert_eq!(sheet.cleared(Some(&reach), (&seam, 1, ZONE), &[]), clear);
        // where the foot is on the part as far as past the line there is nothing to read
        let covered = [[x(1.0) - 1.0, most + 1.0]];
        assert!(sheet.cleared(Some(&reach), (&seam, 1, ZONE), &covered));
    }
    // a stretch whose reach is not known is not clear
    assert!(!sheet.cleared(None, (&seam, 1, ZONE), &[]));
    // the edge now ends just past the foot's crossing at station 0, and a later stretch is well past it:
    // clear where the foot stands on the part there, not where only the foot carried on comes to it,
    // however near the part ends
    let seam = diagonal(3.0 * 2.0_f64.sqrt() + 5e-5);
    let reach = stretch([0.02, 0.12], [0.4, 0.6], [0.02, 0.12]);
    for (covered, clear) in [
        (vec![[-1.0, 1e-12]], true),
        (vec![[-1.0, -1e-12]], false),
        (vec![[-1.0, -0.9 * ZONE]], false),
        (vec![[-1.0, -1.1 * ZONE]], false),
        (vec![], false),
    ] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let of = (&seam, 1, ZONE);
        let shown = sheet.shown((&[Some(reach), None], &covered), of, &mut budget, &stop);
        assert_eq!(shown.unwrap(), [clear; 2], "{covered:?}");
    }
}

/// A wall cut back at one end of a foot and gone on with at the other: each opening is told by its own
/// corners.
#[test]
fn a_cut_back_opening_is_not_cleared_by_the_one_beside_it() {
    let foot = (true, None);
    let open = |corner| (false, corner);
    // the loop starts inside the second opening
    let uses = [
        open(Some(true)),
        foot,
        open(Some(false)),
        open(None),
        foot,
        open(None),
    ];
    assert_eq!(openings(&uses), [true, false, false, false, false, true]);
    // two corners of one opening that do not agree leave it to be read
    let uses = [foot, open(Some(true)), open(Some(false))];
    assert_eq!(openings(&uses), [false; 3]);
}

/// The debt is recorded at the cost of the face's own edges, whatever else the body owes, and ends at
/// every grant short of that and at a stop in the middle of it.
#[test]
fn a_debt_is_recorded_for_the_faces_own_edges() {
    let made = || on_flat(Some(0.2), false).unwrap();
    let face = made().made[0].face;
    let uses = made().done.body.face(face).unwrap().uses().count() as u64;
    let mut scratch = Scratch::new();
    let run = |made: &mut Blended, scratch: &mut Scratch, grant: u64, stop_at: Option<u32>| {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let mut asked = 0;
        let got = owed_on(made, &[face], scratch, |w| {
            asked += 1;
            if Some(asked) == stop_at {
                stop.set();
            }
            pay(w, &mut budget, &stop)
        });
        (got, budget.used(), asked)
    };
    let mut whole = made();
    let (got, work, asked) = run(&mut whole, &mut scratch, u64::MAX, None);
    got.unwrap();
    assert!(marked(&whole));
    assert_eq!(work, 3 * uses + whole.done.report.warnings.len() as u64);
    // every other face owes a debt of its own
    let mut more = made();
    let others: Vec<FaceId> = more.done.body.faces().map(scx_brep::Face::id).collect();
    for f in others.into_iter().filter(|&f| f != face) {
        let all = |_| Ok::<_, InsertError>(());
        owe_on_face(&mut more.done.body, &mut scratch, f, Owed::PinRetry, all).unwrap();
    }
    let (got, again, _) = run(&mut more, &mut scratch, u64::MAX, None);
    got.unwrap();
    assert_eq!(again, work);
    for grant in 0..work {
        let (got, ..) = run(&mut made(), &mut scratch, grant, None);
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
    }
    for at in 1..=asked {
        let (got, ..) = run(&mut made(), &mut scratch, u64::MAX, Some(at));
        assert!(matches!(got, Err(InsertError::Stopped)), "{at}");
    }
}
