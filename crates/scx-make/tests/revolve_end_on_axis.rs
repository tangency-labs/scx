// Written for solidcorex. Apache-2.0.
//! Row `PF7684`: a revolved arc's, ellipse arc's or spline's end within the resolution of the axis
//! is put on it, and the body records what that moves, as it does for a straight side (`PF7446`).
//!
//! **Truth.** The volume turned by an angle `t` is `t` times the profile's first moment about the
//! axis, `1/2` the integral of `x^2 dy` round its boundary: Gauss's rule on each drawn segment,
//! none of it the body's own numbers.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_brep::op::{Outcome, PlainCx, Scratch, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, Turn, revolve_joined, sweep};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The first moment about `x = 0` of the region inside `loop_`.
fn moment(loop_: &[Segment]) -> f64 {
    // Gauss-Legendre, 5 points, over 40 spans of each curve; a line exactly
    let at = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    let n = 40;
    let mut sum = 0.0;
    for s in loop_ {
        if let Segment::Line { start: a, end: b } = *s {
            sum += (a.x * a.x + a.x * b.x + b.x * b.x) * (b.y - a.y) / 6.0;
            continue;
        }
        for i in 0..n {
            for (x, w) in at {
                let t = (f64::from(i) + 0.5 + 0.5 * x) / f64::from(n);
                let p = s.point_at(t);
                sum += 0.5 * w / f64::from(n) * 0.5 * p.x * p.x * s.derivative_at(t).y;
            }
        }
    }
    sum.abs()
}

/// The profiles with a curved side whose end stands `e` from the axis, closed by lines square to
/// it or far from it, which move nothing. Those named `4e-6` have a circle that misses touching the
/// axis by that, away from the arc; `sphere+3e-6` and `sphere-3e-6` a centre that misses standing on
/// it, and is put there too: a sphere through the arc's ends, which crosses none of the sides
/// (`PF7798`).
fn profiles(e: f64) -> Vec<(&'static str, Vec<Segment>, Vec<bool>)> {
    let fwd = Sense::Forward;
    // the arc about `(cr, 4)` of radius `r` from its end below the centre to `b`, over the base
    let arc = |cr: f64, r: f64, b: Point2, sense: Sense, up: f64| {
        let a = pt(e, 4.0 + up * (r * r - (cr - e) * (cr - e)).sqrt());
        let d = pt(b.x, a.y);
        vec![
            Segment::arc(pt(cr, 4.0), a, b, sense),
            Segment::line(b, d),
            Segment::line(d, a),
        ]
    };
    let close = |mut v: Vec<Segment>| {
        let (a, b) = (v[0].start(), v[v.len() - 1].end());
        v.push(Segment::line(b, a));
        v
    };
    let mut out = vec![
        ("sphere", arc(0.0, 4.0, pt(4.0, 4.0), fwd, -1.0), vec![]),
        (
            "sphere+3e-6",
            arc(3e-6, 4.0, pt(4.0 + 3e-6, 4.0), fwd, -1.0),
            vec![],
        ),
        (
            "sphere-3e-6",
            arc(-3e-6, 4.0, pt(4.0 - 3e-6, 4.0), fwd, -1.0),
            vec![],
        ),
        (
            "horn",
            arc(5.0, 5.0, pt(5.0, 9.0), Sense::Reversed, 1.0),
            vec![],
        ),
        (
            "ring4e-6",
            arc(5.0, 5.0 - 4e-6, pt(5.0, 9.0 - 4e-6), Sense::Reversed, 1.0),
            vec![],
        ),
        (
            "cross4e-6",
            arc(5.0, 5.0 + 4e-6, pt(5.0, 9.0 + 4e-6), Sense::Reversed, 1.0),
            vec![],
        ),
        (
            "spindle",
            arc(3.0, 5.0, pt(3.0, 9.0), Sense::Reversed, 1.0),
            vec![],
        ),
    ];
    let (a, top) = (
        pt(e, 4.0 + 4.0 * (1.0 - ((e - 3.0) / 5.0).powi(2)).sqrt()),
        pt(3.0, 8.0),
    );
    let (centre, major) = (pt(3.0, 4.0), Vec2::new(5.0, 0.0));
    out.push((
        "ellipse",
        vec![
            Segment::ellipse(centre, major, 0.8, [a, top], Sense::Reversed),
            Segment::line(top, pt(3.0, a.y)),
            Segment::line(pt(3.0, a.y), a),
        ],
        vec![],
    ));
    let cubic = [pt(e, 0.0), pt(2.0, 3.0), pt(4.0, 5.0), pt(6.0, 0.0)];
    let of = |c: [Point2; 4]| Segment::cubic(c[0], c[1], c[2], c[3]);
    out.push(("cubic", close(vec![of(cubic)]), vec![]));
    out.push((
        "mirrored",
        close(vec![of(cubic.map(|p| pt(-p.x, p.y)))]),
        vec![],
    ));
    out.push((
        "conic",
        close(vec![
            Segment::conic(pt(e, 0.0), pt(3.0, 4.0), pt(6.0, 0.0), 0.7).unwrap(),
        ]),
        vec![],
    ));
    out.push((
        "quintic",
        close(vec![
            Segment::bezier(&[
                pt(e, 0.0),
                pt(1.0, 2.0),
                pt(2.0, 3.0),
                pt(4.0, 3.0),
                pt(5.0, 1.0),
                pt(6.0, 0.0),
            ])
            .unwrap(),
        ]),
        vec![],
    ));
    // the cubic in its two halves, joined as one spline
    let mid = |p: Point2, q: Point2| pt(0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
    let [p, q, r, s] = cubic;
    let (pq, qr, rs) = (mid(p, q), mid(q, r), mid(r, s));
    let (u, v) = (mid(pq, qr), mid(qr, rs));
    let m = mid(u, v);
    out.push((
        "spline",
        close(vec![of([p, pq, u, m]), of([m, v, rs, s])]),
        vec![false, true, false],
    ));
    out
}

fn measured(b: &Brep) -> Mass {
    measured_to(1e-13, b).unwrap()
}

fn measured_to(accuracy: f64, b: &Brep) -> Result<Mass, scx_mass::MassError> {
    let spec = MassSpec::new(RelAccuracy::new(accuracy).unwrap()).with_about(Point3::ORIGIN);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    mass(b, &spec, &mut Scratch::new(), budget, stop)
}

/// The warnings of features left out that `made` gives.
fn removal_warnings(warnings: &[Warning]) -> usize {
    warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count()
}

/// What is wrong with a body made of the profile `name` with its end `e` from the axis, if
/// anything: Full clean, `truth` within its mass's own error and what it records leaving out, one
/// record with one warning where something moved and none where nothing did. The record is no
/// estimate, but no wild one either: a curve leaves the axis at once, so the most it can move is
/// far more than it does.
fn fault(name: &str, e: f64, body: &Brep, warned: usize, truth: f64) -> Option<String> {
    let m = measured(body);
    let off = (m.volume - truth).abs();
    let slack = m.error.volume + 64.0 * f64::EPSILON * truth;
    let full =
        scx_check::check(body, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    let clean = full.list.is_empty() && full.undecided.is_empty();
    // the arcs of the circles that miss touching the axis do not come by the touch: turned as
    // drawn (PF7796)
    let moved = (e > 0.0 && e <= 1e-5) || name.starts_with("sphere") && name.ends_with("3e-6");
    let n = body.removed().len();
    // the horn's end past the resolution is a rounded square root, so its radius is not proved to be
    // the centre's distance: its circle may be recorded as moved, by no more than rounding
    let unproved = name == "horn" && e > 1e-5 && n == 1 && m.removed < 1e-10;
    let said = (n == usize::from(moved) || unproved) && warned == n;
    let held = off <= m.removed + slack && (off < 1e-7 || m.removed <= 300.0 * off);
    (!clean || !said || !held).then(|| {
        format!(
            "{name} {e:e}: off {off:e}, records {n} {:e}, slack {slack:e}, warned {warned}, {:?}\n",
            m.removed, full.list
        )
    })
}

/// The ends asked: on the axis, short of it by up to the resolution, and past the resolution, by a
/// little (`PF7797`) and by more.
const ENDS: [f64; 6] = [0.0, 1.0 / 134_217_728.0, 3e-6, 9e-6, 1.1e-5, 3e-5];

/// Turned by 1, and all round where that builds.
#[test]
fn a_curved_end_put_on_the_axis_records_what_a_revolve_moves() {
    let mut faults = Vec::new();
    for e in ENDS {
        for (name, segs, join) in profiles(e) {
            // a circle short of the axis has no end nearer to it than that
            if name == "ring4e-6" && e < 4e-6 {
                continue;
            }
            let truth = moment(&segs);
            let region = Region::new(segs, vec![], doc().resolution()).unwrap();
            for (turn, angle) in [
                (Turn::Partial { from: 0.0, to: 1.0 }, 1.0),
                (Turn::Full, core::f64::consts::TAU),
            ] {
                let m = revolve_joined(
                    &region,
                    core::slice::from_ref(&join),
                    &plain(),
                    turn,
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|x| panic!("{name} {e:e} by {angle}: {x:?}"));
                let warned = removal_warnings(&m.warnings());
                faults.extend(fault(name, e, &m.body, warned, angle * truth));
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.concat());
}

/// The same swept round a lone bend about that axis: the section on one side of it (one
/// revolution), and with a slab reaching past it by 1 (two, their records and warnings handed on).
#[test]
fn a_curved_end_put_on_a_bends_axis_records_what_the_sweep_moves() {
    let arc = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: plain().y(),
        start: Point3::new(-20.0, 0.0, 0.0),
        angle: 1.0,
    };
    let path = Path::new(&[arc], doc().resolution()).unwrap();
    let mut faults = Vec::new();
    for e in ENDS {
        for (name, segs, _) in profiles(e) {
            if name == "mirrored" || (name == "ring4e-6" && e < 4e-6) {
                continue;
            }
            for past in [false, true] {
                let mut section = segs.clone();
                if past {
                    // the base cut at `x = b`, joined round the right to a slab below
                    let a = section.pop().unwrap().end();
                    let right = section[section.len() - 1].end();
                    let b = right.x - 1.0;
                    let ring = [
                        right,
                        pt(12.0, a.y),
                        pt(12.0, -5.0),
                        pt(-1.0, -5.0),
                        pt(-1.0, -4.0),
                        pt(b, -4.0),
                        pt(b, a.y),
                        a,
                    ];
                    section.extend(ring.windows(2).map(|w| Segment::line(w[0], w[1])));
                }
                // the slab past the axis, 1 x 1, turns as much as it takes from the moment
                let truth = moment(&section) + if past { 1.0 } else { 0.0 };
                let region = Region::new(section, vec![], doc().resolution()).unwrap();
                let m = sweep(
                    &region,
                    &plain(),
                    &path,
                    &PathFrame::Shaped(Shape::PLAIN),
                    &mut PlainCx::new().cx(&doc()),
                )
                .unwrap_or_else(|x| panic!("{name} {e:e} past {past}: {x:?}"));
                let warned = removal_warnings(&m.faces.warnings);
                faults
                    .extend(fault(name, e, &m.body, warned, truth).map(|f| format!("{past} {f}")));
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.concat());
}

/// Half discs about `(10, 0)`, right of `x = 10`, whose arc ends at `10 - low` below the centre and
/// `10 + high` above: far from the axis both, and whether a record is due. The arc drawn is that of
/// the mean radius. Where that is 10 and the two are not, nothing moves, and a record is allowed for
/// want of a proof. Where it is more, the circle crosses the axis away from the arc: the wall is the
/// arc's own, which goes through ends that miss its circle, and that is recorded. Where it is less,
/// the wall is the circle's ring torus.
const HALVES: [(&str, f64, f64, Option<bool>); 7] = [
    ("touching", 0.0, 0.0, Some(false)),
    // the reviewer's: 10 lies between the radii, and their mean is 10.000002
    ("between", 1e-6, 5e-6, Some(true)),
    ("between, short", 5e-6, 1e-6, Some(false)),
    ("one end's", 0.0, 4e-6, Some(true)),
    ("the other's", -4e-6, 0.0, Some(true)),
    ("the mean's", 4e-6, 4e-6, None),
    ("clear", 3e-5, -2.5e-5, Some(false)),
];

/// An arc whose circle nearly touches the axis away from it says what moves however its two ends' radii stand
/// about the distance to it: revolved, and in a bend, by itself and with a slab past the axis.
#[test]
fn an_arc_away_from_a_near_touch_records_what_moves() {
    let arc = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: plain().y(),
        start: Point3::new(-20.0, 0.0, 0.0),
        angle: 1.0,
    };
    let path = Path::new(&[arc], doc().resolution()).unwrap();
    let mut faults = Vec::new();
    for (name, low, high, moves) in HALVES {
        let (r0, r1) = (10.0 - low, 10.0 + high);
        let (a, b) = (pt(10.0, -r0), pt(10.0, r1));
        let round = Segment::arc(pt(10.0, 0.0), a, b, Sense::Forward);
        // a half disc of the mean radius: its area's moment about its own centre line is 2 r^3 / 3
        let r = 0.5 * (r0 + r1);
        let half = 5.0 * core::f64::consts::PI * r * r + 2.0 / 3.0 * r * r * r;
        for past in [false, true] {
            let mut segs = vec![round];
            let mut truth = half;
            if past {
                // a slab from the chord to 1 past the axis, as wide as the chord is long
                let ring = [b, pt(-1.0, b.y), pt(-1.0, a.y), a];
                segs.extend(ring.windows(2).map(|w| Segment::line(w[0], w[1])));
                truth += 0.5 * (100.0 + 1.0) * (r0 + r1);
            } else {
                segs.push(Segment::line(b, a));
            }
            let region = Region::new(segs, vec![], doc().resolution()).unwrap();
            let mut ask = |how: &str, body: &Brep, warnings: &[Warning]| {
                let m = measured(body);
                let off = (m.volume - truth).abs();
                let slack = m.error.volume + 64.0 * f64::EPSILON * truth;
                let full =
                    scx_check::check(body, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full)
                        .unwrap();
                let n = body.removed().len();
                let ok = full.list.is_empty()
                    && full.undecided.is_empty()
                    && off <= m.removed + slack
                    && removal_warnings(warnings) == n
                    && moves.is_none_or(|moves| n == usize::from(moves) && m.removed < 0.02);
                if !ok {
                    faults.push(format!(
                        "{how} {name}: off {off:e}, records {n} {:e}, slack {slack:e}, {:?}\n",
                        m.removed, full.list
                    ));
                }
            };
            if !past {
                let turn = Turn::Partial { from: 0.0, to: 1.0 };
                let cx = &mut PlainCx::new();
                let m = revolve_joined(&region, &[], &plain(), turn, &mut cx.cx(&doc()))
                    .unwrap_or_else(|x| panic!("{name}: {x:?}"));
                ask("revolved", &m.body, &m.warnings());
            }
            let m = sweep(
                &region,
                &plain(),
                &path,
                &PathFrame::Shaped(Shape::PLAIN),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|x| panic!("{name} past {past}: {x:?}"));
            let how = if past { "swept past" } else { "swept" };
            ask(how, &m.body, &m.faces.warnings);
        }
    }
    assert!(faults.is_empty(), "{}", faults.concat());
}

/// Arcs of circles that miss touching the axis by up to a little more than the resolution, either
/// way, turned by 1 and all round (`PF7796`). One that does not come by the place its circle is
/// nearest the axis at turns as drawn: exact, but for an end put on the axis, which is recorded. One
/// that does come by it, and a whole circle, is made to touch the axis there and says what that
/// moves. Past the touch, what is left of the arc up to an end on the axis lies on the axis.
///
/// **Pinches.** Turned all round, a wall that leaves the touch both ways is two sheets that meet in
/// that one point, which the check says. So is one whose end is at the touch, by the flat side that
/// ends there too. One whose end is put on the axis beside the touch is not: the hollow between the
/// two was thinner than the resolution and is filled, so the wall ends at the touch, a point of one
/// sheet, and the flat side crosses the axis a height of its own above it, inside its face.
///
/// Not asked: an arc that ends 3e-5 off the axis just past the touch, whose circle is 9e-6 short of
/// it (refused, `NeedsFit`), and the measure of that end's sliver (`StepControl`).
#[test]
fn an_arc_by_a_near_touch_of_the_axis_turns_as_drawn_away_from_it() {
    let mut faults = Vec::new();
    for big in [5.0, 0.05] {
        for gap in [0.0, 4e-6, 9e-6, -4e-6, -9e-6] {
            let r = big - gap;
            let c = pt(big, 4.0);
            let (top, foot) = (pt(big, 4.0 + r), pt(big, 4.0 - r));
            let mut asked = vec![
                (
                    "round it".to_owned(),
                    vec![
                        Segment::arc(c, top, foot, Sense::Forward),
                        Segment::line(foot, top),
                    ],
                    gap != 0.0,
                ),
                // the quarter far from the axis
                (
                    "far".to_owned(),
                    vec![
                        Segment::arc(c, pt(big + r, 4.0), top, Sense::Forward),
                        Segment::line(top, c),
                        Segment::line(c, pt(big + r, 4.0)),
                    ],
                    false,
                ),
            ];
            if gap >= 0.0 {
                let circle = Segment::circle(c, r, Sense::Forward);
                asked.push(("whole".to_owned(), vec![circle], gap != 0.0));
            }
            for e in [0.0, 3e-6, 9e-6, 3e-5] {
                let h2 = r * r - (big - e) * (big - e);
                if h2 <= 0.0 {
                    continue;
                }
                let h = h2.sqrt();
                // up from the end to the top, and round by the nearest place to the foot
                let (up, down) = (pt(e, 4.0 + h), pt(big, 4.0 + h));
                asked.push((
                    format!("from {e:e}"),
                    vec![
                        Segment::arc(c, up, top, Sense::Reversed),
                        Segment::line(top, down),
                        Segment::line(down, up),
                    ],
                    e > 0.0 && e < 1e-5,
                ));
                // a circle past the axis: the arc itself is past it between, as the pin refuses
                if gap >= 0.0 && e < 1e-5 {
                    asked.push((
                        format!("past {e:e}"),
                        vec![
                            Segment::arc(c, up, foot, Sense::Forward),
                            Segment::line(foot, down),
                            Segment::line(down, up),
                        ],
                        gap != 0.0 || e > 0.0,
                    ));
                }
            }
            for (name, segs, moved) in asked {
                let truth = moment(&segs);
                let end = (segs.iter()).find_map(|s| match s {
                    Segment::Arc { start, .. } => Some(start.y),
                    _ => None,
                });
                let region = Region::new(segs, vec![], doc().resolution()).unwrap();
                for (turn, angle) in [
                    (Turn::Partial { from: 0.0, to: 1.0 }, 1.0),
                    (Turn::Full, core::f64::consts::TAU),
                ] {
                    let what = format!("{name} R {big} short {gap:e} by {angle:.1}");
                    let cx = &mut PlainCx::new();
                    let made = revolve_joined(&region, &[], &plain(), turn, &mut cx.cx(&doc()));
                    let m = match made {
                        Ok(m) => m,
                        Err(x) => {
                            faults.push(format!("{what}: {x:?}\n"));
                            continue;
                        }
                    };
                    let n = m.body.removed().len();
                    let warned = removal_warnings(&m.warnings());
                    let mass = match measured_to(1e-11, &m.body) {
                        Ok(mass) => mass,
                        Err(x) => {
                            faults.push(format!("{what}: measured {x:?}\n"));
                            continue;
                        }
                    };
                    let off = (mass.volume - angle * truth).abs();
                    // the moment's own rounding besides
                    let slack = mass.error.volume + 1e-13 * angle * big * big * big;
                    let full = scx_check::check(
                        &m.body,
                        &mut PlainCx::new().cx(&doc()),
                        scx_check::Scope::Full,
                    )
                    .unwrap();
                    let at_touch =
                        end.is_some_and(|y| (y - 4.0).abs() <= doc().resolution().zone().mm());
                    let by_touch = ["round", "whole"].iter().any(|k| name.starts_with(k))
                        || name.starts_with("past") && at_touch;
                    let pinched = usize::from(by_touch && turn == Turn::Full);
                    // the places the body has on the axis past the touch: the touch alone, turned
                    // all round, and by 1 the end too, where the two caps meet
                    let mut places: Vec<f64> = (m.body.vertices())
                        .map(scx_brep::Vertex::point)
                        .filter(|p| p.x.hypot(p.z) <= 1e-12)
                        .map(|p| p.y)
                        .collect();
                    places.sort_by(f64::total_cmp);
                    let past = name.starts_with("past");
                    let placed = !past
                        || places.first().is_some_and(|z| (z - 4.0).abs() <= 1e-12)
                            && (at_touch
                                || (places.get(1).copied()) == end.filter(|_| turn != Turn::Full));
                    let clean = full.undecided.is_empty()
                        && full.list.len() == pinched
                        && (full.list.iter())
                            .all(|x| format!("{x:?}").starts_with("VertexNotManifold"));
                    // a circle that touches but for the rounding of its arc's ends may be recorded
                    let rounded = gap == 0.0 && !moved && n == 1 && mass.removed < 1e-10;
                    if !clean
                        || !placed
                        || !(n == usize::from(moved) || rounded)
                        || warned != n
                        || off > mass.removed + slack
                    {
                        faults.push(format!(
                            "{what}: off {off:e}, records {n} {:e}, slack {slack:e}, on the axis at {places:?}, {:?}\n",
                            mass.removed, full.list
                        ));
                    }
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.concat());
}
