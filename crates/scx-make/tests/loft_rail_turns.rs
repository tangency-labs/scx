// Written for solidcorex. Apache-2.0.
//! Lofts along one rail that turns between two of its sections (issue 2607): with no section across the
//! turn the loft is the one it is with sections there. The volumes are worked out by hand: a section that
//! only goes along has its area times its middle's way, whatever corner, chords or arc the rail turns by.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch, WarningKind};
use scx_brep::{Document, FaceId};
use scx_make::loft::{
    CurveSection, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section, SpaceEnds,
    SpaceSkin, loft_rails, loft_rails_space, loft_rails_space_by, loft_rails_to_point,
};
use scx_make::{Made, MakeError, RailFit};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::Segment;
use scx_surface::Surface;

/// The tolerance of the lofts here.
const TOL: f64 = 4e-3;

/// A way of the loft's middle in the plane z = 0: 30 on from `(0, -30)` along y, round a turn at the origin
/// to the left (radians) and 30 on. A rail goes along it `side` to the right of it and `up` above it.
#[derive(Clone, Copy, Debug)]
struct Bend {
    turn: f64,
    side: f64,
    up: f64,
}

/// How a rail goes round the turn: by one corner; by a flat this long across it; or by an arc of this radius,
/// in so many chords, or whole for none.
#[derive(Clone, Copy, Debug)]
enum By {
    Corner,
    Flat(f64),
    Chords(f64, u32),
    Arc(f64),
}

impl Bend {
    fn new(degrees: f64, side: f64, up: f64) -> Self {
        Self {
            turn: degrees * PI / 180.0,
            side,
            up,
        }
    }

    /// The point `far` on past the turn along the middle, or back before it, and `out` to the right of it.
    fn at(&self, far: f64, out: f64) -> [f64; 2] {
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        if far < 0.0 {
            [out, far]
        } else {
            [out * c - far * s, out * s + far * c]
        }
    }

    /// The rail's points up to the turn and on from it, those of the turn between them.
    fn points(&self, by: By) -> Vec<[f64; 3]> {
        let d = self.side;
        let half = 0.5 * self.turn;
        let corner = d * fmath::tan(half);
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        let back = match by {
            By::Corner => 0.0,
            By::Flat(long) => 0.5 * long / fmath::cos(half),
            By::Chords(r, _) | By::Arc(r) => r * fmath::tan(half),
        };
        let (before, after) = ([d, corner - back], [d - back * s, corner + back * c]);
        let mut points = vec![self.at(-30.0, d)];
        match by {
            By::Corner => points.push(before),
            By::Flat(_) => points.extend([before, after]),
            By::Chords(r, n) => points.extend((0..=n).map(|i| {
                let a = self.turn * f64::from(i) / f64::from(n);
                [
                    before[0] - r + r * fmath::cos(a),
                    before[1] + r * fmath::sin(a),
                ]
            })),
            By::Arc(_) => points.extend([before, [d, corner], after]),
        }
        points.push(self.at(30.0, d));
        points.into_iter().map(|[x, y]| [x, y, self.up]).collect()
    }

    fn rail(&self, by: By) -> NurbsCurve<3> {
        let points = self.points(by);
        if !matches!(by, By::Arc(_)) {
            return chords(&points);
        }
        // A line, the arc and a line, of degree 2.
        let mid = |p: [f64; 3], q: [f64; 3]| [0, 1, 2].map(|i| 0.5 * (p[i] + q[i]));
        let [p, a, corner, b, q] = [0, 1, 2, 3, 4].map(|i| points[i]);
        let knots = vec![0.0, 0.0, 0.0, 0.4, 0.4, 0.6, 0.6, 1.0, 1.0, 1.0];
        let w = fmath::cos(0.5 * self.turn);
        NurbsCurve::new(
            KnotVector::new(2, knots).unwrap(),
            vec![p, mid(p, a), a, corner, b, mid(b, q), q],
            Some(vec![1.0, 1.0, 1.0, w, 1.0, 1.0, 1.0]),
        )
        .unwrap()
    }

    /// How long the way of the middle is that keeps to the left of the rail: the rail's, less `2 side
    /// tan(a / 2)` for each corner of `a` it turns, and `side a` for an arc.
    fn way(&self, by: By) -> f64 {
        self.way_at(by, 0.0)
    }

    /// The same `out` to the right of the middle.
    fn way_at(&self, by: By, out: f64) -> f64 {
        let (p, side) = (self.points(by), self.side - out);
        let leg = |i: usize| (p[i + 1][0] - p[i][0], p[i + 1][1] - p[i][1]);
        let long = |i: usize| (leg(i).0 * leg(i).0 + leg(i).1 * leg(i).1).sqrt();
        if let By::Arc(r) = by {
            return long(0) + long(3) + (r - side) * self.turn;
        }
        let whole: f64 = (0..p.len() - 1).map(long).sum();
        let corners: f64 = (1..p.len() - 1)
            .map(|i| {
                let ((ax, ay), (bx, by)) = (leg(i - 1), leg(i));
                fmath::tan(0.5 * fmath::atan2(ax * by - ay * bx, ax * bx + ay * by))
            })
            .sum();
        whole - 2.0 * side * corners
    }

    /// `loop_` square to the middle's way, `far` past the turn or before it.
    fn section(&self, far: f64, loop_: Vec<Segment>) -> Section {
        let [x, y] = self.at(far, 0.0);
        standing(x, y, if far < 0.0 { 0.0 } else { self.turn }, loop_)
    }

    /// How far `body` stands out of the pipe of radius 5 about the middle at most.
    fn stands_out(&self, body: &scx_brep::Brep) -> f64 {
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        let mut most = f64::NEG_INFINITY;
        for face in body.faces() {
            let Surface::Nurbs(skin) = face.surface() else {
                continue;
            };
            let [us, vs] = [ParamAxis::U, ParamAxis::V].map(|axis| {
                let knots = skin.knots(axis);
                let (lo, hi) = (knots[0], knots[knots.len() - 1]);
                (0..=60).map(move |i| lo + (hi - lo) * f64::from(i) / 60.0)
            });
            for (u, v) in us.flat_map(|u| vs.clone().map(move |v| (u, v))) {
                let [x, y, z] = skin.point([u, v], [Approach::Below; 2]).unwrap();
                // (past the mitre, which is halfway between the two legs, the other leg)
                let past = x * -s + y * (1.0 + c) > 0.0;
                let out = if past { x * c + y * s } else { x };
                most = most.max(fmath::hypot(out, z) - 5.0);
            }
        }
        most
    }

    /// `loop_` at both ends.
    fn ends(&self, loop_: &[Segment]) -> [Section; 2] {
        [-30.0, 30.0].map(|far| self.section(far, loop_.to_vec()))
    }
}

/// The line through `points`.
fn chords(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let n = points.len() - 1;
    let mut knots = vec![0.0; 2];
    knots.extend((1..n).map(|i| i as f64 / n as f64));
    knots.extend([1.0; 2]);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// `loop_` about `(x, y, 0)`, its x axis at the angle `a` in the plane z = 0 and its y axis along z.
fn standing(x: f64, y: f64, a: f64, loop_: Vec<Segment>) -> Section {
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let (normal, across) = (Vec3::new(s, -c, 0.0), Vec3::new(c, s, 0.0));
    Section::new(
        Frame::new(Point3::new(x, y, 0.0), normal, across).unwrap(),
        loop_,
    )
}

/// The rectangle from `lo` to `hi` across and 10 high, drawn from its corner `from` on.
fn block(lo: f64, hi: f64, from: usize) -> Vec<Segment> {
    let p = [[lo, -5.0], [hi, -5.0], [hi, 5.0], [lo, 5.0]].map(|[x, y]| Point2::new(x, y));
    (from..from + 4)
        .map(|i| Segment::line(p[i % 4], p[(i + 1) % 4]))
        .collect()
}

/// The circle of radius 5, its seam at the angle `seam`.
fn ring(seam: f64) -> Vec<Segment> {
    let o = Point2::new(0.0, 0.0);
    let at = Point2::new(5.0 * fmath::cos(seam), 5.0 * fmath::sin(seam));
    vec![Segment::circle_seamed_at(o, 5.0, at, Sense::Forward).unwrap()]
}

/// The bar's outline as a curve with its plane, `far` past the turn of `bend` or before it.
fn square(bend: &Bend, far: f64) -> CurveSection {
    let p = [
        [-5.0, -5.0],
        [5.0, -5.0],
        [5.0, 5.0],
        [-5.0, 5.0],
        [-5.0, -5.0],
    ];
    let [x, y] = bend.at(far, 0.0);
    let turn = if far < 0.0 { 0.0 } else { bend.turn };
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    CurveSection {
        curve: chords(&p.map(|[a, z]| [x + a * c, y + a * s, z])),
        plane: Vec3::new(-s, c, 0.0)
            .normalized()
            .map(|n| (Point3::new(x, y, 0.0), n)),
    }
}

fn fine() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap())
}

fn accuracy(tol: f64) -> Accuracy {
    Accuracy::new(Length::from_mm(tol)).unwrap()
}

fn tried(
    sections: &[Section],
    rail: &NurbsCurve<3>,
    fit: RailFit,
) -> Result<Made<LoftFaces>, LoftError> {
    any(sections, rail, fit).map_err(|e| match e {
        MakeError::Loft(e) => e,
        other => panic!("not a loft error: {other:?}"),
    })
}

fn any(
    sections: &[Section],
    rail: &NurbsCurve<3>,
    fit: RailFit,
) -> Result<Made<LoftFaces>, MakeError> {
    loft_rails(
        sections,
        &Loft::new(LoftRules::as_saved()),
        core::slice::from_ref(rail),
        fit,
        accuracy(TOL),
        &mut PlainCx::new().cx(&fine()),
    )
}

/// The loft, and that nothing of it is said to be in doubt.
fn lofted(sections: &[Section], rail: &NurbsCurve<3>, what: &str) -> Made<LoftFaces> {
    let made = tried(sections, rail, RailFit::Scale).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(straddled(&made), Vec::<usize>::new(), "{what}");
    made
}

/// The sections the loft says it may run through a corner at.
fn straddled(made: &Made<LoftFaces>) -> Vec<usize> {
    let warnings = made.faces.warnings.iter();
    warnings
        .filter_map(|w| match w.kind {
            WarningKind::SectionMayStraddleCorner { section } => Some(section),
            _ => None,
        })
        .collect()
}

fn volume(body: &scx_brep::Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let mass = mass(body, &spec, &mut Scratch::new(), budget, stop);
    mass.unwrap().volume
}

/// That no wall comes back on its way from one section to the next: along a straight run that changes no
/// volume.
fn onward(body: &scx_brep::Brep, what: &str) {
    let ways = |knots: &[f64]| {
        let mut all = knots.to_vec();
        all.dedup();
        all
    };
    for face in body.faces() {
        let Surface::Nurbs(skin) = face.surface() else {
            continue;
        };
        let along = ways(skin.knots(ParamAxis::V));
        for u in ways(skin.knots(ParamAxis::U)) {
            let at = |v: f64, side: Approach| {
                Point3::from_array(skin.point([u, v], [Approach::Above, side]).unwrap())
            };
            for w in along.windows(2) {
                let way = at(w[1], Approach::Below) - at(w[0], Approach::Above);
                let mut before = at(w[0], Approach::Above);
                for i in 1..=50 {
                    let share = f64::from(i) / 50.0;
                    let next = at(w[0] + (w[1] - w[0]) * share, Approach::Below);
                    let on = (next - before).dot(way) / way.length();
                    assert!(on > -1e-6, "{what}: {:?} at {u}, {w:?}: {on}", face.id());
                    before = next;
                }
            }
        }
    }
}

#[track_caller]
fn near(got: f64, right: f64, within: f64, what: &str) {
    assert!(
        (got / right - 1.0).abs() <= within,
        "{what}: {got} for {right}, {:+.4} %",
        100.0 * (got / right - 1.0)
    );
}

/// The rail up the outer side of a bar 10 by 10, up its inner side and along the middle of its top.
const SIDES: [(f64, f64); 3] = [(5.0, 0.0), (-5.0, 0.0), (0.0, 5.0)];

/// The bar with nothing between its two square ends: 60 of its middle's way whatever it turns by, so 6000,
/// mitred across the corner, with four walls either side of it. Round 60 degrees it was 14680 with the rail
/// outside, and refused with it inside; by 1 degree it was off by 1.8 % already.
#[test]
fn a_bar_is_mitred_where_its_rail_turns_a_corner_with_no_section_on_it() {
    for degrees in [1.0, 2.0, 5.0, 10.0, 30.0, 60.0, 90.0, 120.0] {
        for (side, up) in SIDES {
            let bend = Bend::new(degrees, side, up);
            for back in [false, true] {
                for fit in [RailFit::Scale, RailFit::Stretch] {
                    let what = format!("{bend:?}, back {back}, {fit:?}");
                    let mut points = bend.points(By::Corner);
                    let mut sections = bend.ends(&block(-5.0, 5.0, 0));
                    if back {
                        points.reverse();
                        sections.reverse();
                    }
                    let made = tried(&sections, &chords(&points), fit);
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                    near(volume(&made.body), 6000.0, 1e-9, &what);
                    assert_eq!(made.faces.walls.len(), 8, "{what}");
                    assert!(straddled(&made).is_empty(), "{what}");
                }
            }
        }
    }
}

/// The same with the turn cut by a flat of 1 or 8, or rounded in coarse chords: a corner at each of its
/// joints, so the bar is mitred at each, and its volume is 100 times its middle's way. With a flat of 8
/// inside a turn of 90 degrees: `50 + 20 tan(22.5) - 8 (2 - sqrt(2)) / 2 * sqrt(2) ...`, 54.97056 in all.
#[test]
fn a_bar_is_mitred_at_each_joint_of_a_coarse_turn() {
    let right = Bend::new(90.0, -5.0, 0.0).way(By::Flat(8.0));
    near(right, 54.970_562_748, 1e-10, "by hand");
    for degrees in [5.0, 10.0, 30.0, 60.0, 90.0] {
        for (side, up) in SIDES {
            let bend = Bend::new(degrees, side, up);
            for (by, joints) in [
                (By::Flat(1.0), 2_u8),
                (By::Flat(8.0), 2),
                (By::Chords(10.0, 2), 3),
                (By::Chords(10.0, 3), 4),
            ] {
                // A flat, and the most the rail turns at one end of it.
                let (flat, part) = match by {
                    By::Chords(r, n) => {
                        let part = bend.turn / f64::from(n);
                        (2.0 * r * fmath::sin(0.5 * part), part)
                    }
                    By::Flat(long) => (long, 0.5 * bend.turn),
                    _ => unreachable!(),
                };
                let what = format!("{bend:?}, {by:?}");
                // (one too short for the bar's side inside the bend is refused, and chords the tolerance
                // hides, or nearly, are a bend: both below)
                let inside = 2.0 * (side + 5.0) * fmath::tan(0.5 * part);
                if flat < 1.01 * inside || part * flat < 60.0 * TOL {
                    continue;
                }
                let made = lofted(&bend.ends(&block(-5.0, 5.0, 0)), &bend.rail(by), &what);
                near(volume(&made.body), 100.0 * bend.way(by), 1e-8, &what);
                assert_eq!(
                    made.faces.walls.len(),
                    4 * (usize::from(joints) + 1),
                    "{what}"
                );
            }
        }
    }
}

/// And round a bend, an arc or one in chords so fine that the tolerance hides them: the middle goes round
/// it, so by Pappus the volume is 100 times its way too. A bend as tight as the tolerance hides whole is
/// the corner it rounds.
#[test]
fn a_bar_runs_round_a_bend_between_two_straight_runs() {
    for degrees in [1.0, 2.0, 5.0, 30.0, 60.0, 90.0] {
        for (side, up) in SIDES {
            let bend = Bend::new(degrees, side, up);
            for r in [2.0, 8.0, 20.0] {
                // (round a bend no wider than the bar is on that side it would fold: below)
                let hidden = r / fmath::cos(0.5 * bend.turn) - r < 0.5 * TOL;
                if r <= side + 5.0 && !hidden {
                    continue;
                }
                for by in [By::Arc(r), By::Chords(r, 60)] {
                    let what = format!("{bend:?}, {by:?}");
                    let made = lofted(&bend.ends(&block(-5.0, 5.0, 0)), &bend.rail(by), &what);
                    // A few tolerances of the 5 the rail sizes the bar by, round the bend.
                    near(volume(&made.body), 100.0 * bend.way(by), 1e-3, &what);
                    let walls = made.faces.walls.len();
                    assert_eq!(walls, if hidden { 8 } else { 4 }, "{what}");
                }
            }
        }
    }
}

/// A bend whose axis is close to the bar's side, on the rail's side of it or on the other: the points there
/// hardly go on round it, and with the speed they have on the straight runs they shot past its end and came
/// back, so the loft was refused for passing through itself. With the sections at the ends alone, with one
/// where the bend begins and one where it ends, and with one a little past it; of outlines and of curves. No
/// edge is laid across the walls.
#[test]
fn a_bend_whose_axis_is_close_to_the_bar_is_built() {
    for degrees in [2.0, 9.0, 30.0, 60.0, 90.0] {
        for (side, up) in [(5.0, 0.0), (-5.0, 0.0), (0.0, 5.0)] {
            let bend = Bend::new(degrees, side, up);
            for inside in [0.3, 1.0, 3.0] {
                // (the rail's own radius, on the right of a bend to the left)
                let r = inside + 5.0 + side;
                if r / fmath::cos(0.5 * bend.turn) - r < 0.5 * TOL {
                    continue; // (the tolerance hides it)
                }
                let back = (r - side) * fmath::tan(0.5 * bend.turn);
                for by in [By::Arc(r), By::Chords(r, 40)] {
                    let given = [
                        vec![-30.0, 30.0],
                        vec![-30.0, -back, back, 30.0],
                        vec![-30.0, back + 1.25, 30.0],
                    ];
                    for given in given {
                        let what = format!("{bend:?}, {by:?}, sections at {given:?}");
                        let right = 100.0 * bend.way(by);
                        let sections: Vec<Section> = given
                            .iter()
                            .map(|&far| bend.section(far, block(-5.0, 5.0, 0)))
                            .collect();
                        let made = lofted(&sections, &bend.rail(by), &what);
                        near(volume(&made.body), right, 1e-3, &what);
                        onward(&made.body, &what);
                        assert_eq!(made.faces.walls.len(), 4, "{what}");
                        let sections: Vec<CurveSection> =
                            given.iter().map(|&far| square(&bend, far)).collect();
                        let made = loft_rails_space(
                            &sections,
                            &[bend.rail(by)],
                            RailFit::Scale,
                            accuracy(TOL),
                            SpaceEnds::Capped,
                            &mut PlainCx::new().cx(&fine()),
                        );
                        let made = made.unwrap_or_else(|e| panic!("{what}, of curves: {e}"));
                        near(volume(&made.body), right, 1e-3, &what);
                        onward(&made.body, &what);
                        for face in made.body.faces() {
                            let Surface::Nurbs(skin) = face.surface() else {
                                continue;
                            };
                            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
                            let through = skin.crosses_itself(1e-5, budget, &stop).unwrap();
                            assert!(through.is_none(), "{what}, of curves: {through:?}");
                        }
                    }
                }
            }
        }
    }
}

/// A tight bend, a short straight run and a wide bend, the rail up the bar's outer side, with a section where
/// the tight one ends or halfway to the other: the points on its inside go on up to twenty times as fast past
/// that section as before it, and came back there.
#[test]
fn a_section_between_a_tight_bend_and_a_wide_one_is_run_through() {
    for (tight, r) in [(30.0, 10.5), (60.0, 11.0), (86.0, 12.0)] {
        for run in [2.5, 5.0] {
            for wide in [-3.0, 3.0] {
                for at in [0.0, 0.5] {
                    let what = format!("{tight} by {r}, {run} on, {wide} by 60, section at {at}");
                    let ([mut x, mut y], mut way, mut a) = ([0.0, 0.0], 0.0, 0.0);
                    let mut points = vec![[0.0; 3]];
                    let bar = |[x, y, _]: [f64; 3], a: f64| standing(x, y, a, block(-10.0, 0.0, 0));
                    let mut sections = vec![bar(points[0], a)];
                    for (degrees, r, on) in [(0.0, 0.0, 30.0), (tight, r, run), (wide, 60.0, 20.0)]
                    {
                        let step = degrees * PI / 180.0 / 40.0;
                        for i in 0..40 {
                            let chord = 2.0 * r * fmath::sin(0.5 * step.abs());
                            let b = a + (f64::from(i) + 0.5) * step;
                            x -= chord * fmath::sin(b);
                            y += chord * fmath::cos(b);
                            if chord > 0.0 {
                                points.push([x, y, 0.0]);
                            }
                            way += chord - 10.0 * fmath::sin(0.5 * step);
                        }
                        a += 40.0 * step;
                        let [u, v] = [-fmath::sin(a), fmath::cos(a)];
                        if degrees == tight {
                            sections.push(bar([x + at * on * u, y + at * on * v, 0.0], a));
                        }
                        [x, y] = [x + on * u, y + on * v];
                        points.push([x, y, 0.0]);
                        way += on;
                    }
                    sections.push(bar([x, y, 0.0], a));
                    let made = lofted(&sections, &chords(&points), &what);
                    near(volume(&made.body), 100.0 * way, 1e-3, &what);
                    onward(&made.body, &what);
                    assert_eq!(made.faces.walls.len(), 4, "{what}");
                }
            }
        }
    }
}

/// Along a rail that climbs as it turns, evenly or only from the turn on, the sections given stay upright and so
/// do those laid in: over each place in the plan the bar is 10 high, so it has the volume of the level one,
/// wherever its sections begin. Turned as the climbing rail turns they leaned over in the bend, and nothing
/// said so: by 60 degrees, the rail up the middle of its top and 20 up in all, the bar had 41 % too much
/// round the corner and 29 % round the arc.
#[test]
fn a_bar_that_climbs_round_a_turn_stays_upright() {
    for degrees in [10.0, 60.0, 90.0] {
        for (side, up) in SIDES {
            let bend = Bend::new(degrees, side, up);
            for by in [By::Corner, By::Arc(20.0), By::Chords(20.0, 60)] {
                for (climb, late) in [(2.0, false), (20.0, false), (-20.0, false), (20.0, true)] {
                    let rail = bend.rail(by);
                    let mut points = rail.points().to_vec();
                    let legs: Vec<f64> = points
                        .windows(2)
                        .map(|w| fmath::hypot(w[1][0] - w[0][0], w[1][1] - w[0][1]))
                        .collect();
                    // (the run up to an arc is two legs of its control points)
                    let runs = if matches!(by, By::Arc(_)) { 2 } else { 1 };
                    let from: f64 = legs.iter().take(if late { runs } else { 0 }).sum();
                    let whole = legs.iter().sum::<f64>() - from;
                    let mut far = 0.0;
                    for (p, leg) in points.iter_mut().skip(1).zip(&legs) {
                        far += leg;
                        p[2] += climb * f64::max(far - from, 0.0) / whole;
                    }
                    let knots = rail.knot_vector().clone();
                    let weights = rail.weights().map(<[f64]>::to_vec);
                    let rail = NurbsCurve::new(knots, points, weights).unwrap();
                    for from in [0, 1] {
                        let what = format!("{bend:?}, {by:?}, climbs {climb}, {late}, from {from}");
                        let [first, last] = bend.ends(&block(-5.0, 5.0, from));
                        let frame = last.frame;
                        let raised = frame.origin() + Vec3::new(0.0, 0.0, climb);
                        let (z, x) = (frame.z().as_vec(), frame.x().as_vec());
                        let last = Section::new(Frame::new(raised, z, x).unwrap(), last.segments);
                        let made = lofted(&[first, last], &rail, &what);
                        near(volume(&made.body), 100.0 * bend.way(by), 3e-3, &what);
                    }
                }
            }
        }
    }
}

/// A round pipe, its circle's seam in several places, and the bar drawn from each of its corners: the same
/// volume, and as many walls, wherever the section begins.
#[test]
fn a_pipe_and_a_bar_are_mitred_wherever_their_sections_begin() {
    for (side, up) in SIDES {
        let bend = Bend::new(60.0, side, up);
        for (by, walls) in [(By::Corner, 2), (By::Flat(8.0), 3), (By::Arc(20.0), 1)] {
            let rail = bend.rail(by);
            for from in 0..4 {
                let what = format!("{bend:?}, {by:?}, from corner {from}");
                let made = lofted(&bend.ends(&block(-5.0, 5.0, from)), &rail, &what);
                near(volume(&made.body), 100.0 * bend.way(by), 1e-4, &what);
                assert_eq!(made.faces.walls.len(), 4 * walls, "{what}");
            }
            for seam in [0.0, 0.3, 1.0, 2.5] {
                let what = format!("{bend:?}, {by:?}, seam at {seam}");
                let made = lofted(&bend.ends(&ring(seam)), &rail, &what);
                near(volume(&made.body), 25.0 * PI * bend.way(by), 1e-4, &what);
                assert_eq!(made.faces.walls.len(), walls, "{what}");
            }
        }
    }
}

/// The circle of radius 5 about `(x, y, 0)`, square to the way `turn` to the left of the y axis, as a curve
/// with its plane.
fn round([x, y]: [f64; 2], turn: f64, seam: f64) -> CurveSection {
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let w = 0.5_f64.sqrt();
    let weight = |i: u32| if i % 2 == 1 { w } else { 1.0 };
    let at = |i: u32| {
        let a = seam + f64::from(i) * PI / 4.0;
        let (out, up) = (
            5.0 * fmath::cos(a) / weight(i),
            5.0 * fmath::sin(a) / weight(i),
        );
        [x + out * c, y + out * s, up]
    };
    let knots = [
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let curve = NurbsCurve::new(
        KnotVector::new(2, knots.to_vec()).unwrap(),
        (0..9).map(at).collect(),
        Some((0..9).map(weight).collect()),
    );
    let normal = Vec3::new(-s, c, 0.0).normalized();
    CurveSection {
        curve: curve.unwrap(),
        plane: normal.map(|n| (Point3::new(x, y, 0.0), n)),
    }
}

/// A pipe of radius 5 round a corner, and a rail on it that goes round the pipe on its way: at the first
/// section it is on one side of it, at the last on another, and at the mitre as far between them as along the
/// way. The two circles brought there run through the rail at different places of theirs. What was halfway
/// between them was beside the rail by 0.019 for 10 degrees, and the loft of curves was refused for it, naming
/// the last section; that of outlines was built with a mitre too small by `cos(a / 2)`, 4 % too little for 30
/// degrees; and with the rail on top of the pipe or under it the corner was not seen, for up to 60 % too much.
/// Mitred halfway between the rail's ways, and not between its own, it stood out by 0.07 beside the mitre for 10
/// degrees. At a slight corner a rail that goes far round turns more by that than the pipe does, and the corner was
/// not seen: 90 degrees round at one of 3 gave 3.9 % too much.
///
/// It is the pipe but for the straight stretches. Those are sized by a rail that is a chord of the circle seen
/// along them: a fraction `f` on, the square of its distance from the middle is less by `2 f (1 - f) (1 - cos
/// a)`, a third of `1 - cos a` over the whole. Where the circles begin makes no difference.
#[test]
fn a_rail_that_goes_round_its_pipe_is_followed() {
    for degrees in [1.0, 3.0, 5.0, 10.0, 30.0, 60.0, 90.0, -3.0, -60.0] {
        let bend = Bend::new(degrees, 0.0, 0.0);
        for (from, to) in [
            (0.0, 2.0),
            (0.0, 10.0),
            (0.0, 30.0),
            (95.0, 85.0),
            (90.0, 100.0),
            (90.0, 92.0),
            (265.0, 275.0),
            (60.0, 120.0),
            (170.0, 200.0),
            (0.0, 90.0),
            (90.0, 180.0),
            (0.0, 120.0),
        ] {
            for before in [30.0, 15.0] {
                let place = |share: f64| (from + (to - from) * share) * PI / 180.0;
                // The mitre's share of the rail's way: that is longer outside the corner than the middle's.
                let mut share = before / (before + 30.0);
                for _ in 0..50 {
                    let more = 5.0 * fmath::cos(place(share)) * fmath::tan(0.5 * bend.turn);
                    share = (before + more) / (before + 30.0 + 2.0 * more);
                }
                let out = |share: f64| {
                    let a = place(share);
                    [5.0 * fmath::cos(a), 5.0 * fmath::sin(a)]
                };
                let ([a, p], [b, q], [c, r]) = (out(0.0), out(share), out(1.0));
                let [x, y] = bend.at(30.0, c);
                let mitre = [b, b * fmath::tan(0.5 * bend.turn), q];
                let rail = chords(&[[a, -before, p], mitre, [x, y, r]]);
                let bow = |share: f64| 1.0 - fmath::cos((to - from) * share * PI / 180.0);
                let less = |share: f64| 1.0 - bow(share) / 3.0;
                let right = 25.0 * PI * (before * less(share) + 30.0 * less(1.0 - share));
                let within = 2.0 * TOL / 5.0 + 0.02 * bow(share.max(1.0 - share));
                for seam in [0.0, place(1.0), 2.5] {
                    let what =
                        format!("{bend:?}, {from} to {to}, {before} before it, seam at {seam}");
                    let first = standing(0.0, -before, 0.0, ring(seam));
                    let made = lofted(&[first, bend.section(30.0, ring(seam))], &rail, &what);
                    near(volume(&made.body), right, within, &what);
                    assert_eq!(made.faces.walls.len(), 2, "{what}");
                    let out = bend.stands_out(&made.body);
                    assert!(out < 3.0 * TOL, "{what}: {out}");
                    let ends = [
                        round([0.0, -before], 0.0, seam),
                        round(bend.at(30.0, 0.0), bend.turn, seam),
                    ];
                    let made = loft_rails_space(
                        &ends,
                        core::slice::from_ref(&rail),
                        RailFit::Scale,
                        accuracy(TOL),
                        SpaceEnds::Capped,
                        &mut PlainCx::new().cx(&fine()),
                    );
                    let made = made.unwrap_or_else(|e| panic!("{what}, of curves: {e}"));
                    near(volume(&made.body), right, within, &what);
                    let out = bend.stands_out(&made.body);
                    assert!(out < 3.0 * TOL, "{what}, of curves: {out}");
                }
            }
        }
    }
}

/// Where the rail goes to the other side of the pipe past a corner, it does not say which way round it goes:
/// refused by name for outlines and for curves alike.
#[test]
fn a_rail_half_round_its_pipe_does_not_say_which_way() {
    let bend = Bend::new(60.0, 0.0, 0.0);
    for to in [180.0, 175.0, 150.0] {
        let out = |degrees: f64| {
            let a = degrees * PI / 180.0;
            [5.0 * fmath::cos(a), 5.0 * fmath::sin(a)]
        };
        let ([a, p], [b, q], [c, r]) = (out(0.0), out(0.5 * to), out(to));
        let [x, y] = bend.at(30.0, c);
        let mitre = [b, b * fmath::tan(0.5 * bend.turn), q];
        let rail = chords(&[[a, -30.0, p], mitre, [x, y, r]]);
        let sections = [
            standing(0.0, -30.0, 0.0, ring(0.0)),
            bend.section(30.0, ring(0.0)),
        ];
        let undecided = LoftError::Refused(LoftRefusal::TurnUndecided { span: 0 });
        let e = tried(&sections, &rail, RailFit::Scale).unwrap_err();
        assert_eq!(e, undecided, "{to}");
        let ends = [
            round([0.0, -30.0], 0.0, 0.0),
            round(bend.at(30.0, 0.0), bend.turn, 0.0),
        ];
        let e = loft_rails_space(
            &ends,
            core::slice::from_ref(&rail),
            RailFit::Scale,
            accuracy(TOL),
            SpaceEnds::Capped,
            &mut PlainCx::new().cx(&fine()),
        )
        .unwrap_err();
        assert!(
            matches!(&e, MakeError::Loft(e) if *e == undecided),
            "{to}, of curves: {e:?}"
        );
    }
}

/// A bar whose rail goes along its outer side from one place of it to another is the bar: what is halfway
/// between the two brought to the mitre has the rail at the place halfway between.
#[test]
fn a_rail_that_goes_along_the_side_of_a_bar_leaves_it_as_it_is() {
    for degrees in [30.0, 90.0] {
        let bend = Bend::new(degrees, 5.0, 0.0);
        for (from, to) in [(0.0, 3.0), (-4.0, 4.0)] {
            let what = format!("{bend:?}, {from} to {to}");
            let [[ax, ay, _], [bx, by, _], [cx, cy, _]] =
                <[[f64; 3]; 3]>::try_from(bend.points(By::Corner)).unwrap();
            let rail = chords(&[[ax, ay, from], [bx, by, 0.5 * (from + to)], [cx, cy, to]]);
            let made = lofted(&bend.ends(&block(-5.0, 5.0, 0)), &rail, &what);
            near(volume(&made.body), 6000.0, 1e-3, &what);
        }
    }
}

/// With a section on the turn as well, square to the rail there, the loft is the same: where it stands on a
/// flat, on a joint of coarse chords, on an arc, or on the arc's chords. The middle section alone let the
/// loft bend from end to end, up to 182 % too large, and it was named for that (PF11526).
#[test]
fn a_section_on_the_turn_as_well_changes_nothing() {
    for degrees in [30.0, 60.0, 90.0] {
        for (side, up) in [(-5.0, 0.0), (0.0, 5.0), (5.0, 0.0)] {
            let bend = Bend::new(degrees, side, up);
            for by in [
                By::Flat(8.0),
                By::Chords(20.0, 2),
                By::Chords(20.0, 60),
                By::Arc(20.0),
            ] {
                let what = format!("{bend:?}, {by:?}");
                if side > 0.0 && degrees == 90.0 && matches!(by, By::Flat(_)) {
                    continue; // (too short a flat for the bar's other side)
                }
                // How far out the rail is halfway round, and how much wider a mitre is there.
                let points = bend.points(by);
                let half = 0.5 * bend.turn;
                let (s, c) = (fmath::sin(half), fmath::cos(half));
                let far = |p: [f64; 3]| p[0] * c + p[1] * s;
                let (out, wide) = match by {
                    By::Flat(_) => (0.5 * (far(points[1]) + far(points[2])), 1.0),
                    By::Chords(_, 2) => (far(points[2]), 1.0 / fmath::cos(0.5 * half)),
                    By::Chords(..) => (far(points[31]), 1.0),
                    _ => (far(points[2]) - (20.0 / c - 20.0), 1.0),
                };
                let middle = out - side * wide;
                let block = block(middle - 5.0 * wide, middle + 5.0 * wide, 0);
                let [first, last] = bend.ends(&self::block(-5.0, 5.0, 0));
                let on = standing(0.0, 0.0, 0.5 * bend.turn, block);
                let made = lofted(&[first, on, last], &bend.rail(by), &what);
                near(volume(&made.body), 100.0 * bend.way(by), 1e-3, &what);
            }
        }
    }
}

/// A bar that narrows from 10 to 4 on its way round a corner, the rail up its outer side. It is flat, so its
/// area is that of the outline: the far side runs straight from the first section to the mitre and on to the
/// last. Halfway along the rail, at the corner, it is 7 wide.
#[test]
fn a_bar_that_narrows_round_a_corner_narrows_evenly() {
    for degrees in [2.0, 30.0, 60.0, 90.0] {
        let bend = Bend::new(degrees, 5.0, 0.0);
        let rail = bend.rail(By::Corner);
        let sections = [
            bend.section(-30.0, block(-5.0, 5.0, 0)),
            bend.section(30.0, block(1.0, 5.0, 0)),
        ];
        let made = lofted(&sections, &rail, "narrowing");
        // Outline: the rail there and the far side back.
        let mitre = 5.0 / fmath::cos(0.5 * bend.turn) - 7.0 / fmath::cos(0.5 * bend.turn);
        let (hs, hc) = (fmath::sin(0.5 * bend.turn), fmath::cos(0.5 * bend.turn));
        let outline = [
            bend.at(-30.0, 5.0),
            [5.0, 5.0 * hs / hc],
            bend.at(30.0, 5.0),
            bend.at(30.0, 1.0),
            [mitre * hc, mitre * hs],
            bend.at(-30.0, -5.0),
        ];
        let next = outline.iter().cycle().skip(1);
        let twice: f64 = outline
            .iter()
            .zip(next)
            .map(|(p, q)| p[0] * q[1] - p[1] * q[0])
            .sum();
        near(
            volume(&made.body),
            5.0 * twice.abs(),
            1e-9,
            &format!("{degrees}"),
        );
        assert_eq!(made.faces.walls.len(), 8);
    }
}

/// The same narrowing round a bend of 20 and of 8, against a sum over the way: at each place the width is
/// that of the rail's share, and the middle is half of it from the rail. The straight runs either side stay
/// straight: one curve through the four sections, two of them close together, would bow them.
#[test]
fn a_bar_that_narrows_round_a_bend_stays_straight_beside_it() {
    for (r, side) in [(20.0, 5.0), (20.0, -5.0), (8.0, -5.0), (3.0, -5.0)] {
        for degrees in [10.0, 60.0, 90.0] {
            let bend = Bend::new(degrees, side, 0.0);
            let last = if side > 0.0 {
                block(1.0, 5.0, 0)
            } else {
                block(-5.0, -1.0, 0)
            };
            let sections = [
                bend.section(-30.0, block(-5.0, 5.0, 0)),
                bend.section(30.0, last),
            ];
            let what = format!("{r}, {bend:?}");
            let made = lofted(&sections, &bend.rail(By::Arc(r)), &what);
            // The area between the rail and the far side: on the legs the width's integral, round the arc
            // the width's too, by how much shorter or longer the way is halfway across it.
            let leg = 30.0 - (r - side) * fmath::tan(0.5 * bend.turn);
            let long = 2.0 * leg + r * bend.turn;
            let width = |s: f64| 10.0 - 6.0 * s / long;
            let n = 2000;
            let area: f64 = (0..n)
                .map(|i| {
                    let s = long * (f64::from(i) + 0.5) / f64::from(n);
                    let w = width(s);
                    let round = s > leg && s < long - leg;
                    let part = if round {
                        1.0 - 0.5 * w * side.signum() / r
                    } else {
                        1.0
                    };
                    w * part * long / f64::from(n)
                })
                .sum();
            near(volume(&made.body), 10.0 * area, 5e-3, &what);
        }
    }
}

/// Round a turn tighter than the bar is wide a section put there would cut the next, and the bar would fold
/// over itself: refused by that name, with the section before the turn. So it is with the sections where the
/// turn begins and ends given, which cut each other: the bar was built folded.
#[test]
fn a_turn_tighter_than_the_bar_is_wide_is_refused() {
    for degrees in [30.0, 60.0, 90.0] {
        let bend = Bend::new(degrees, 5.0, 0.0);
        for by in [
            By::Flat(1.0),
            By::Chords(2.0, 2),
            By::Chords(8.0, 60),
            By::Arc(2.0),
            By::Arc(8.0),
        ] {
            let what = format!("{bend:?}, {by:?}");
            // One more straight on before, the turn being after the second then.
            let [first, last] = bend.ends(&block(-5.0, 5.0, 0));
            let before = standing(0.0, -20.0, 0.0, block(-5.0, 5.0, 0));
            for (sections, span) in [
                (vec![first.clone(), last.clone()], 0),
                (vec![first, before, last], 1),
            ] {
                let got = tried(&sections, &bend.rail(by), RailFit::Scale).map(|_| ());
                let named = LoftError::Refused(LoftRefusal::TurnsWithin { span });
                assert_eq!(got, Err(named), "{what}");
            }
            if let By::Chords(r, _) | By::Arc(r) = by {
                let [first, last] = bend.ends(&block(-5.0, 5.0, 0));
                // (the middle's bend begins past where it ends)
                let far = (r - 5.0) * fmath::tan(0.5 * bend.turn);
                let on = |a: f64, back: f64| {
                    let (s, c) = (fmath::sin(a), fmath::cos(a));
                    standing(back * s, -back * c, a, block(-5.0, 5.0, 0))
                };
                let sections = [first, on(0.0, far), on(bend.turn, -far), last];
                let got = tried(&sections, &bend.rail(by), RailFit::Scale).map(|_| ());
                let named = LoftError::Refused(LoftRefusal::TurnsWithin { span: 1 });
                assert_eq!(got, Err(named), "{what}, given");
            }
        }
    }
}

/// Two corners between the two sections, the second the other way, square to the first or a turn back: each
/// is mitred.
#[test]
fn two_corners_between_two_sections_are_both_mitred() {
    let straight = |points: &[[f64; 3]]| -> f64 {
        points
            .windows(2)
            .map(|w| {
                let d = [0, 1, 2].map(|i| w[1][i] - w[0][i]);
                (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
            })
            .sum()
    };
    // The middle's corners, and the rail 5 up from it, square to the plane they turn in.
    let turned = [
        [0.0, -30.0, 0.0],
        [0.0, 0.0, 0.0],
        [-20.0, 20.0, 0.0],
        [-60.0, 20.0, 0.0],
    ];
    let rail = chords(&turned.map(|[x, y, _]| [x, y, 5.0]));
    let first = standing(0.0, -30.0, 0.0, block(-5.0, 5.0, 0));
    let last = standing(-60.0, 20.0, 0.5 * PI, block(-5.0, 5.0, 0));
    let made = lofted(&[first, last], &rail, "two one way");
    near(
        volume(&made.body),
        100.0 * straight(&turned),
        1e-9,
        "two one way",
    );
    assert_eq!(made.faces.walls.len(), 12);
}

/// A loft on to a point past its last section: up to there it is the bar, mitred across the corner, the same
/// as with a section drawn across it.
#[test]
fn a_loft_on_to_a_point_is_mitred_too() {
    let bend = Bend::new(60.0, 5.0, 0.0);
    let mut points = bend.points(By::Corner);
    let apex = bend.at(50.0, 0.0);
    points.push([apex[0], apex[1], 0.0]);
    let rail = chords(&points);
    let [first, last] = bend.ends(&block(-5.0, 5.0, 0));
    let wide = 5.0 / fmath::cos(0.5 * bend.turn);
    let across = standing(0.0, 0.0, 0.5 * bend.turn, block(-wide, wide, 0));
    let mut sizes = Vec::new();
    for sections in [vec![first.clone(), across, last.clone()], vec![first, last]] {
        let made = loft_rails_to_point(
            &sections,
            Point3::new(apex[0], apex[1], 0.0),
            core::slice::from_ref(&rail),
            RailFit::Scale,
            accuracy(TOL),
            &mut PlainCx::new().cx(&fine()),
        );
        sizes.push(volume(&made.unwrap().body));
    }
    near(sizes[1], sizes[0], 1e-9, "to a point");
    assert!(sizes[0] > 6000.0, "{sizes:?}");
}

/// The same bar from its outlines in space, and the pipe: a tube with its ends capped.
#[test]
fn a_tube_in_space_is_mitred_too() {
    for degrees in [2.0, 30.0, 60.0, 90.0] {
        for (side, up) in SIDES {
            let bend = Bend::new(degrees, side, up);
            for (by, within) in [
                (By::Corner, 1e-9),
                (By::Flat(8.0), 1e-3),
                (By::Arc(20.0), 1e-3),
            ] {
                let what = format!("{bend:?}, {by:?}");
                if side > 0.0 && degrees == 90.0 && matches!(by, By::Flat(_)) {
                    continue; // (too short a flat for the bar's other side)
                }
                let made = loft_rails_space(
                    &[square(&bend, -30.0), square(&bend, 30.0)],
                    &[bend.rail(by)],
                    RailFit::Scale,
                    accuracy(TOL),
                    SpaceEnds::Capped,
                    &mut PlainCx::new().cx(&fine()),
                );
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                near(volume(&made.body), 100.0 * bend.way(by), within, &what);
            }
        }
    }
}

/// Open sections: a strip 10 wide that lies flat, along a rail on either edge or up its middle, and a gutter
/// 10 wide and 8 deep, along a rail on its rim, its side or its bottom. Alone, with a section across the
/// middle of the turn, and with one where it begins and one where it ends. By Pappus each side of the outline
/// has its length times the way of its own middle for its area. The sheet is one face, and it has the corner
/// though it runs smooth through it.
///
/// Round 60 degrees without a section on the turn the strip had 848 for its 600, and 336 for 573 on an arc, and
/// was refused for a corner with the rail on the far edge. With a section across the corner it had 959, 631 or
/// 297.
#[test]
fn a_sheet_turns_with_its_rail_too() {
    let strip: &[[f64; 2]] = &[[-5.0, 0.0], [5.0, 0.0]];
    let gutter: &[[f64; 2]] = &[[-5.0, 4.0], [-5.0, -4.0], [5.0, -4.0], [5.0, 4.0]];
    for (outline, side, up) in [
        (strip, -5.0, 0.0),
        (strip, 0.0, 0.0),
        (strip, 5.0, 0.0),
        (gutter, 5.0, 4.0),
        (gutter, -5.0, 0.0),
        (gutter, 0.0, -4.0),
    ] {
        for degrees in [10.0, 60.0, 90.0] {
            let bend = Bend::new(degrees, side, up);
            for by in [
                By::Corner,
                By::Flat(8.0),
                By::Chords(20.0, 5),
                By::Chords(20.0, 60),
                By::Arc(20.0),
            ] {
                if side > 0.0 && degrees == 90.0 && matches!(by, By::Flat(_)) {
                    continue; // (too short a flat for the other side)
                }
                // At `[x, y]`, square to the way `a` to the left of the y axis and as much wider.
                let place = |[x, y]: [f64; 2], a: f64, wider: f64| {
                    let (s, c) = (fmath::sin(a), fmath::cos(a));
                    let on = |&[u, z]: &[f64; 2]| [x + wider * u * c, y + wider * u * s, z];
                    CurveSection {
                        curve: chords(&outline.iter().map(on).collect::<Vec<_>>()),
                        plane: Vec3::new(-s, c, 0.0)
                            .normalized()
                            .map(|n| (Point3::new(x, y, 0.0), n)),
                    }
                };
                let [first, last] = [(-30.0, 0.0), (30.0, bend.turn)]
                    .map(|(far, a)| place(bend.at(far, 0.0), a, 1.0));
                for given in ["none", "across", "both"] {
                    let what = format!("{bend:?}, {by:?}, {} points, {given}", outline.len());
                    let mut sections = vec![first.clone()];
                    match (given, by) {
                        ("across", By::Corner) => {
                            let half = 0.5 * bend.turn;
                            sections.push(place([0.0; 2], half, 1.0 / fmath::cos(half)));
                        }
                        ("both", By::Chords(r, _) | By::Arc(r)) => {
                            let back = (r - side) * fmath::tan(0.5 * bend.turn);
                            sections.push(place(bend.at(-back, 0.0), 0.0, 1.0));
                            sections.push(place(bend.at(back, 0.0), bend.turn, 1.0));
                        }
                        ("none", _) => {}
                        _ => continue,
                    }
                    sections.push(last.clone());
                    let made = loft_rails_space(
                        &sections,
                        &[bend.rail(by)],
                        RailFit::Scale,
                        accuracy(TOL),
                        SpaceEnds::Open,
                        &mut PlainCx::new().cx(&fine()),
                    );
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_eq!(made.body.faces().count(), 1, "{what}");
                    let right: f64 = outline
                        .windows(2)
                        .map(|w| {
                            let [across, high] = [0, 1].map(|i| w[1][i] - w[0][i]);
                            let out = 0.5 * (w[0][0] + w[1][0]);
                            (across * across + high * high).sqrt() * bend.way_at(by, out)
                        })
                        .sum();
                    let spec = MassSpec::new(RelAccuracy::new(1e-6).unwrap());
                    let area = mass(
                        &made.body,
                        &spec.with_about(Point3::ORIGIN),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    let area = area.unwrap().area;
                    // (one square to the first chord of five is no mitre, and turns the sheet a little sooner)
                    let own = given == "both" && matches!(by, By::Chords(_, 5));
                    near(area, right, if own { 2.5e-3 } else { 2e-4 }, &what);
                    assert_eq!(made.faces.warnings, Vec::new(), "{what}");
                }
            }
        }
    }
}

/// A rail a hair off a section, within the tolerance, is held through it, and the certificate says at
/// which of the sections given: also behind a corner, where a section is laid in before it. A strip on the
/// rail by one end, and the bar.
#[test]
fn a_section_held_behind_a_corner_is_named_as_given() {
    let bend = Bend::new(60.0, 0.0, 0.0);
    let off = 1e-3;
    for (k, far) in [(0, -30.0), (1, 30.0)] {
        let ends = [-30.0, 30.0].map(|at: f64| {
            let turn = if at < 0.0 { 0.0 } else { bend.turn };
            let (s, c) = (fmath::sin(turn), fmath::cos(turn));
            // the rail ends this much short of the strip
            let short = if at == far { off } else { 0.0 };
            let [x, y] = bend.at(at, 0.0);
            CurveSection {
                curve: chords(&[short, 5.0, 10.0].map(|u| [x + u * c, y + u * s, 0.0])),
                plane: Vec3::new(-s, c, 0.0)
                    .normalized()
                    .map(|n| (Point3::new(x, y, 0.0), n)),
            }
        });
        let made = loft_rails_space(
            &ends,
            &[bend.rail(By::Corner)],
            RailFit::Scale,
            accuracy(TOL),
            SpaceEnds::Open,
            &mut PlainCx::new().cx(&fine()),
        );
        let made = made.unwrap_or_else(|e| panic!("held at {k}: {e}"));
        let held = &made.faces.certificate.held;
        let [one] = held[..] else {
            panic!("held at {k}: {held:?}");
        };
        assert_eq!((one.rail, one.section), (0, k));
        assert!((one.moved - off).abs() < 1e-9, "{held:?}");
    }
}

/// Where the sections do not go round with the rail it only sizes them, and nothing is laid in: level
/// squares that grow from 10 to 20 and back along a rail with a kink are what they were, a frustum either
/// side of the one across the kink. With none across it, a bulge of the rail leaves the squares level.
#[test]
fn level_sections_are_only_sized_by_a_kinked_rail() {
    let level = |z: f64, half: f64| {
        let p = [[-half, -half], [half, -half], [half, half], [-half, half]];
        let p = p.map(|[x, y]| Point2::new(x, y));
        let frame = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        Section::new(
            frame.unwrap(),
            (0..4)
                .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
                .collect(),
        )
    };
    let rail = chords(&[[5.0, 0.0, 0.0], [10.0, 0.0, 30.0], [5.0, 0.0, 60.0]]);
    // 30 / 3 (100 + 200 + 400) twice.
    let made = lofted(&[level(0.0, 5.0), level(60.0, 5.0)], &rail, "level");
    near(volume(&made.body), 14_000.0, 2e-3, "level");
}

/// An end asked to leave square, at any weight and to any order, leaves so by itself where the rail runs
/// straight on from it: the bar is the one with free ends, 6000, with a section across the corner or none.
/// The skin with a square end is one smooth curve from end to end, that lost the corner: up to 22366 round 60
/// degrees.
#[test]
fn a_bar_with_a_square_end_is_mitred_too() {
    for degrees in [10.0, 60.0] {
        for (side, up) in SIDES {
            let bend = Bend::new(degrees, side, up);
            let [first, last] = bend.ends(&block(-5.0, 5.0, 0));
            let across = across(bend, 0.5);
            for sections in [vec![first.clone(), across, last.clone()], vec![first, last]] {
                for (weight, order) in [(0.5, 1), (1.0, 1), (1.0, 2), (2.0, 3)] {
                    let square = LoftEnd::Square { weight, order };
                    for ends in [
                        [square, LoftEnd::Free],
                        [LoftEnd::Free, square],
                        [square; 2],
                    ] {
                        let what = format!("{bend:?}, {} sections, {ends:?}", sections.len());
                        let made = ended(&sections, ends, &bend.rail(By::Corner));
                        let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                        near(volume(&made.body), 6000.0, 1e-9, &what);
                    }
                }
            }
        }
    }
}

/// An end that the loft does not leave as asked by itself, drafted or at a leg the bar narrows along beside
/// a bend, is refused by name where the rail turns, not run smooth past the turn. A straight rail keeps the
/// ends it had, and so does one that bends all the way (`loft_one_rail`).
#[test]
fn an_end_that_would_run_past_a_turn_is_refused() {
    let bend = Bend::new(60.0, 5.0, 0.0);
    let (weight, order) = (1.0, 1);
    let square = LoftEnd::Square { weight, order };
    let drafted = LoftEnd::Drafted {
        angle: 0.1,
        weight,
        order,
    };
    let equal = bend.ends(&block(-5.0, 5.0, 0));
    let narrow = [equal[0].clone(), bend.section(30.0, block(1.0, 5.0, 0))];
    for (sections, end, by) in [
        (&equal, drafted, By::Corner),
        (&equal, drafted, By::Arc(20.0)),
        (&narrow, square, By::Arc(20.0)),
    ] {
        for (section, ends) in [(0, [end, LoftEnd::Free]), (1, [LoftEnd::Free, end])] {
            let got = ended(sections, ends, &bend.rail(by)).map(|_| ());
            let named = LoftError::Refused(LoftRefusal::EndAtTurn { section });
            assert_eq!(got, Err(named), "{end:?}, {by:?}");
        }
    }
    let straight = Bend::new(0.0, 5.0, 0.0);
    let ends = straight.ends(&block(-5.0, 5.0, 0));
    let made = ended(
        &ends,
        [square, drafted],
        &chords(&[[5.0, -30.0, 0.0], [5.0, 30.0, 0.0]]),
    );
    assert!(made.is_ok(), "{:?}", made.map(|_| ()));
}

/// A section given square to the rail just before the mitre, up to a hundredth from its near end: the bar all
/// the same, for the points on that side go their own short way to the mitre. With the rail on that side it
/// was refused for want of a station, up to 0.3 from there. Past the mitre's near end the two sections cut
/// each other, and the loft would go back through itself: refused with the first of them, or, where the rail
/// is on that side and meets the two the other way round, for that.
#[test]
fn a_section_may_come_up_to_the_mitre_and_not_cross_it() {
    use LoftRefusal::{RailCrossing, RailTurnsBack};
    for degrees in [30.0, 60.0, 90.0] {
        for (side, up) in SIDES {
            let bend = Bend::new(degrees, side, up);
            let [first, last] = bend.ends(&block(-5.0, 5.0, 0));
            let reach = 5.0 * fmath::tan(0.5 * bend.turn);
            for gap in [-0.01, 0.01, 0.1, 0.3, 1.0, 3.0] {
                let what = format!("{bend:?}, {gap} from it");
                let square = standing(0.0, -reach - gap, 0.0, block(-5.0, 5.0, 0));
                let sections = [first.clone(), square, across(bend, 0.5), last.clone()];
                match tried(&sections, &bend.rail(By::Corner), RailFit::Scale) {
                    Ok(made) if gap > 0.0 => near(volume(&made.body), 6000.0, 1e-9, &what),
                    Err(LoftError::Refused(e)) if gap < 0.0 => {
                        let named = if side < 0.0 {
                            matches!(e, RailTurnsBack { rail: 0 } | RailCrossing { rail: 0, .. })
                        } else {
                            e == LoftRefusal::TurnsWithin { span: 1 }
                        };
                        assert!(named, "{what}: {e:?}");
                    }
                    other => panic!("{what}: {:?}", other.map(|_| ())),
                }
            }
        }
    }
}

/// A section square to a short leg between a corner and a turn so slight that the tolerance hides it: it stands
/// on the leg and is no section across the corner. The bar is mitred at the corner before it; where the
/// mitre reaches past the section the two cut each other, and the loft is refused.
#[test]
fn a_section_close_behind_a_corner_is_not_on_it() {
    for (degrees, slight) in [
        (5.0, 0.1),
        (10.0, 0.15),
        (10.0, -0.15),
        (30.0, 0.2),
        (60.0, 0.2),
    ] {
        let what = format!("{degrees} degrees, then {slight}");
        // The middle, the rail 5 up from it, square to the plane they turn in.
        let [a, b] = [degrees, degrees + slight].map(|d: f64| d * PI / 180.0);
        let on =
            |[x, y]: [f64; 2], a: f64, far: f64| [x - far * fmath::sin(a), y + far * fmath::cos(a)];
        let (half, next) = (on([0.0, 0.0], a, 0.55), on([0.0, 0.0], a, 1.1));
        let end = on(next, b, 30.0);
        let rail = chords(&[[0.0, -30.0], [0.0, 0.0], next, end].map(|[x, y]| [x, y, 5.0]));
        let sections = [([0.0, -30.0], 0.0), (half, a), (end, b)]
            .map(|([x, y], a)| standing(x, y, a, block(-5.0, 5.0, 0)));
        let got = tried(&sections, &rail, RailFit::Scale);
        if 5.0 * fmath::tan(0.5 * a) < 0.55 {
            near(volume(&got.expect(&what).body), 6110.0, 1e-4, &what);
        } else {
            let named = LoftError::Refused(LoftRefusal::TurnsWithin { span: 0 });
            assert_eq!(got.map(|_| ()), Err(named), "{what}");
        }
    }
}

/// A section on the turn that does not stand square to the rail there, by some of the turn: a bend drawn in
/// chords the tolerance hides is the loft the arc gives, and has no sections crowded up to the one askew.
#[test]
fn a_section_askew_on_a_bend_is_taken_on_its_chords_as_on_the_arc() {
    for degrees in [30.0, 60.0, 90.0] {
        for (side, up) in [(-5.0, 0.0), (0.0, 5.0)] {
            let bend = Bend::new(degrees, side, up);
            let [first, last] = bend.ends(&block(-5.0, 5.0, 0));
            for part in [0.4, 0.6] {
                // (about the rail's point halfway round the bend)
                let half = 0.5 * bend.turn;
                let (s, c) = (fmath::sin(half), fmath::cos(half));
                let out = side / c - 20.0 / c + 20.0;
                let a = part * bend.turn;
                let (x, y) = (
                    out * c - side * fmath::cos(a),
                    out * s - side * fmath::sin(a),
                );
                let askew = standing(x, y, a, block(-5.0, 5.0, 0));
                let sections = [first.clone(), askew, last.clone()];
                let [arc, fine] = [By::Arc(20.0), By::Chords(20.0, 60)].map(|by| {
                    let what = format!("{bend:?}, {by:?}, {part}");
                    volume(&lofted(&sections, &bend.rail(by), &what).body)
                });
                near(fine, arc, 4e-3, &format!("{bend:?}, {part}"));
                near(
                    arc,
                    100.0 * bend.way(By::Arc(20.0)),
                    1e-2,
                    &format!("{bend:?}, {part}"),
                );
            }
        }
    }
}

/// Bars along rails drawn at random, 2 to 4 straight runs with corners and rounds in chords between them, as
/// [`Drawn::random`] says, each with no section between its ends, with one on every other joint of the
/// turns, and with one on each: every wall's edges are the rail's own way beside it, mitred at its joints,
/// to within 0.05, and the volume is that of the outline. (Rounds are no tighter than 16: with the bar's inner
/// side at a third of the rail's radius or less the loft may be refused, for it runs back there.)
#[test]
fn a_bar_along_any_rail_is_mitred_at_its_corners() {
    for seed in 1..=40 {
        let drawn = Drawn::random(seed);
        for every in [0, 2, 1] {
            let what = format!("seed {seed}, every {every}: {drawn:?}");
            let made = any(
                &drawn.sections(every),
                &chords(&drawn.rail()),
                RailFit::Scale,
            );
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            near(volume(&made.body), drawn.volume(), 2e-3, &what);
            let off = drawn.off(&made.body, &made.faces.walls, 5.0);
            assert!(off < 0.05, "{what}: {off}");
            assert_eq!(straddled(&made), Vec::<usize>::new(), "{what}");
        }
    }
}

/// The flat strips along the same rails, one smooth face each: their edges are the bar's, to within 0.03. One
/// rail wants more stations beside its corners than a loft may have, and says so.
#[test]
fn a_strip_along_any_rail_is_mitred_at_its_corners() {
    for seed in 1..=40 {
        let drawn = Drawn::random(seed);
        for every in [0, 2, 1] {
            let what = format!("seed {seed}, every {every}: {drawn:?}");
            let made = loft_rails_space(
                &drawn.strip(every),
                &[chords(&drawn.rail())],
                RailFit::Scale,
                accuracy(TOL),
                SpaceEnds::Open,
                &mut PlainCx::new().cx(&fine()),
            );
            let made = match made {
                Err(MakeError::Loft(LoftError::Refused(LoftRefusal::RailPastStationCap {
                    ..
                }))) if seed == 14 => continue,
                made => made.unwrap_or_else(|e| panic!("{what}: {e:?}")),
            };
            let SpaceSkin::Sheet(face) = made.faces.skin else {
                panic!("{what}: {:?}", made.faces.skin);
            };
            let off = drawn.off(&made.body, &[face], drawn.up);
            assert!(off < 0.03, "{what}: {off}");
            assert_eq!(made.faces.warnings, Vec::new(), "{what}");
        }
    }
}

/// A bar's middle drawn at random.
#[derive(Debug)]
struct Drawn {
    side: f64,
    up: f64,
    /// The points of the rail in the plane it turns in.
    points: Vec<[f64; 2]>,
    /// Its points a section may be given at: the corners, and the first and the last joint of a round.
    joints: Vec<usize>,
}

impl Drawn {
    /// Runs of 25 to 40 with turns of 2 to 70 degrees either way between them, each a corner or a round of
    /// 16 to 40 in 2 to 60 chords, the uneven ones up to a third longer or shorter than the others.
    fn random(seed: u64) -> Self {
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut next = |lo: f64, hi: f64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            lo + (hi - lo) * ((state >> 11) as f64 / (1_u64 << 53) as f64)
        };
        for _ in 0..5 {
            next(0.0, 1.0);
        }
        let (side, up) = SIDES[next(0.0, 3.0) as usize];
        let (mut points, mut joints) = (vec![[0.0, 0.0]], Vec::new());
        let mut way: f64 = 0.0;
        let run = |points: &mut Vec<[f64; 2]>, way: f64, long: f64| {
            let [x, y] = points[points.len() - 1];
            points.push([x - long * fmath::sin(way), y + long * fmath::cos(way)]);
        };
        run(&mut points, way, next(25.0, 40.0));
        for _ in 0..next(1.0, 4.0) as usize {
            let mut turn = [2.0, 10.0, 30.0, 45.0, 60.0][next(0.0, 5.0) as usize];
            turn *= next(1.0, 1.17) * PI / 180.0;
            if way + turn > 2.0 || (way - turn > -2.0 && next(0.0, 1.0) < 0.4) {
                turn = -turn;
            }
            joints.push(points.len() - 1);
            let chords = [1, 1, 2, 5, 60][next(0.0, 5.0) as usize];
            if chords > 1 {
                let r = next(16.0, 40.0);
                let uneven = if next(0.0, 1.0) < 0.5 { 0.0 } else { 0.33 };
                let mut cuts = vec![0.0; 1];
                cuts.extend(
                    (1..chords)
                        .map(|i| (f64::from(i) + next(-0.5, 0.5) * uneven) / f64::from(chords)),
                );
                cuts.push(1.0);
                for w in cuts.windows(2) {
                    let long = 2.0 * r * fmath::sin(0.5 * (w[1] - w[0]) * turn.abs());
                    run(&mut points, way + 0.5 * (w[0] + w[1]) * turn, long);
                }
                joints.push(points.len() - 1);
            }
            way += turn;
            run(&mut points, way, next(25.0, 40.0));
        }
        Self {
            side,
            up,
            points,
            joints,
        }
    }

    fn rail(&self) -> Vec<[f64; 3]> {
        self.points.iter().map(|&[x, y]| [x, y, self.up]).collect()
    }

    /// The angle of the plane the bar is mitred in at point `i` of the rail, or square to its end, to the
    /// first one's; and half the turn there.
    fn mitre(&self, i: usize) -> [f64; 2] {
        let leg = |i: usize| {
            let ([x, y], [u, v]) = (self.points[i], self.points[i + 1]);
            fmath::atan2(x - u, v - y)
        };
        let last = self.points.len() - 2;
        let (a, b) = (leg(i.saturating_sub(1).min(last)), leg(i.min(last)));
        [0.5 * (a + b), 0.5 * (b - a)]
    }

    /// The rail's two ends and every `every`th of its joints, none for 0.
    fn given(&self, every: usize) -> Vec<usize> {
        let given = |k: usize| every > 0 && k % every == every - 1;
        let joints = self.joints.iter().enumerate().filter(|(k, _)| given(*k));
        let mut at = vec![0];
        at.extend(joints.map(|(_, &i)| i));
        at.push(self.points.len() - 1);
        at
    }

    /// The bar's sections there.
    fn sections(&self, every: usize) -> Vec<Section> {
        let section = |i: usize| {
            let ([x, y], [a, half]) = (self.points[i], self.mitre(i));
            let wide = 1.0 / fmath::cos(half);
            let (lo, hi) = (wide * (-self.side - 5.0), wide * (-self.side + 5.0));
            standing(x, y, a, block(lo, hi, 0))
        };
        self.given(every).into_iter().map(section).collect()
    }

    /// The bar's edge `out` to the right of the rail, mitred at its joints.
    fn edge(&self, out: f64) -> Vec<[f64; 2]> {
        let point = |i: usize| {
            let ([x, y], [a, half]) = (self.points[i], self.mitre(i));
            let far = out / fmath::cos(half);
            [x + far * fmath::cos(a), y + far * fmath::sin(a)]
        };
        (0..self.points.len()).map(point).collect()
    }

    fn edges(&self) -> [Vec<[f64; 2]>; 2] {
        [-self.side - 5.0, -self.side + 5.0].map(|out| self.edge(out))
    }

    /// 10 times the area between the two edges.
    fn volume(&self) -> f64 {
        let [left, right] = self.edges();
        let outline: Vec<[f64; 2]> = right.into_iter().chain(left.into_iter().rev()).collect();
        let next = outline.iter().cycle().skip(1);
        let twice = outline
            .iter()
            .zip(next)
            .map(|(p, q)| p[0] * q[1] - p[1] * q[0]);
        5.0 * twice.sum::<f64>().abs()
    }

    /// The flat strip between the two edges, by its lines across at the same places as [`Drawn::sections`].
    fn strip(&self, every: usize) -> Vec<CurveSection> {
        let [left, right] = self.edges();
        let section = |i: usize| {
            let ([x, y], [u, v], a) = (left[i], right[i], self.mitre(i)[0]);
            CurveSection {
                curve: chords(&[[x, y, self.up], [u, v, self.up]]),
                plane: Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0)
                    .normalized()
                    .map(|n| (Point3::new(x, y, self.up), n)),
            }
        };
        self.given(every).into_iter().map(section).collect()
    }

    /// How far `[x, y]` is from the nearer of the two edges.
    fn aside(&self, [x, y]: [f64; 2]) -> f64 {
        let near = |edge: &Vec<[f64; 2]>| {
            let legs = edge.windows(2).map(|w| {
                let (u, v) = (w[1][0] - w[0][0], w[1][1] - w[0][1]);
                let along = (x - w[0][0]) * u + (y - w[0][1]) * v;
                let t = (along / (u * u + v * v)).clamp(0.0, 1.0);
                let (dx, dy) = (x - w[0][0] - t * u, y - w[0][1] - t * v);
                (dx * dx + dy * dy).sqrt()
            });
            legs.fold(f64::INFINITY, f64::min)
        };
        self.edges().iter().map(near).fold(f64::INFINITY, f64::min)
    }

    /// How far the ends of the walls `walls` of `body` are from the bar's edges at most, and from the levels
    /// `high` above and below.
    fn off(&self, body: &scx_brep::Brep, walls: &[FaceId], high: f64) -> f64 {
        let mut most: f64 = 0.0;
        for &wall in walls {
            let Surface::Nurbs(net) = body.face(wall).unwrap().surface() else {
                continue; // (a plane, through the edges)
            };
            let d = net.domain();
            for i in 0..=30 {
                let v = d.y_min() + (d.y_max() - d.y_min()) * f64::from(i) / 30.0;
                for u in [d.x_min(), d.x_max()] {
                    let [x, y, z] = net.point([u, v], [Approach::Above; 2]).unwrap();
                    most = most.max(self.aside([x, y])).max((z.abs() - high).abs());
                }
            }
        }
        most
    }
}

/// The bar's section across the corner of `bend`, leaning by `part` of the turn: a mitre at half of it.
fn across(bend: Bend, part: f64) -> Section {
    let wide = 5.0 / fmath::cos(0.5 * bend.turn);
    standing(0.0, 0.0, part * bend.turn, block(-wide, wide, 0))
}

/// The loft with its two ends left so.
fn ended(
    sections: &[Section],
    ends: [LoftEnd; 2],
    rail: &NurbsCurve<3>,
) -> Result<Made<LoftFaces>, LoftError> {
    let made = loft_rails(
        sections,
        &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
        core::slice::from_ref(rail),
        RailFit::Scale,
        accuracy(TOL),
        &mut PlainCx::new().cx(&fine()),
    );
    made.map_err(|e| match e {
        MakeError::Loft(e) => e,
        other => panic!("not a loft error: {other:?}"),
    })
}

/// The bar far out, near nothing, or not of its rail's size: from a thousandth to a million times as large it
/// is itself, and otherwise refused by name, never a panic. At a thousandth the tolerance would hide a flat
/// longer than the bar is wide: taken so, the bar had 2.28 times its volume.
#[test]
fn a_turn_of_any_size_is_built_or_refused() {
    let bend = Bend::new(60.0, 5.0, 0.0);
    for by in [
        By::Corner,
        By::Flat(8.0),
        By::Chords(20.0, 5),
        By::Arc(20.0),
    ] {
        for scale in [1e-300, 1e-12, 1e-6, 1e-3, 1.0, 1e3, 1e6, 1e150, 1e300] {
            let what = format!("{by:?}, {scale:e}");
            let large = |x: f64| x * scale;
            let rail = match by {
                By::Arc(_) => {
                    let rail = bend.rail(by);
                    let points = rail.points().iter().map(|p| p.map(large)).collect();
                    let weights = rail.weights().map(<[f64]>::to_vec);
                    NurbsCurve::new(rail.knot_vector().clone(), points, weights).unwrap()
                }
                _ => chords(
                    &bend
                        .points(by)
                        .iter()
                        .map(|p| p.map(large))
                        .collect::<Vec<_>>(),
                ),
            };
            // Not of its size: the rail is nowhere near the sections, or hardly longer than they are apart.
            if scale != 1.0 {
                let got = any(&bend.ends(&block(-5.0, 5.0, 0)), &rail, RailFit::Scale);
                let named = matches!(got, Err(MakeError::Loft(LoftError::Refused(_))));
                assert!(named, "{what}, the bar as it was: {:?}", got.map(|_| ()));
            }
            let ends = [(-30.0, 0.0), (30.0, bend.turn)].map(|(far, a)| {
                let [x, y] = bend.at(far, 0.0).map(large);
                let h = large(5.0);
                let p = [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point2::new(x, y));
                standing(
                    x,
                    y,
                    a,
                    (0..4)
                        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
                        .collect(),
                )
            });
            let made = any(&ends, &rail, RailFit::Scale);
            if (1e-3..=1e6).contains(&scale) {
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                // (the tolerance is almost the size of the smallest)
                let within = if scale < 1.0 { 0.025 } else { 1e-4 };
                let size = volume(&made.body) / scale / scale / scale;
                near(size, 100.0 * bend.way(by), within, &what);
            } else {
                let named = matches!(made, Err(MakeError::Loft(LoftError::Refused(_))));
                assert!(named, "{what}: {:?}", made.map(|_| ()));
            }
        }
    }
}

/// A loft asked for with the spacing of an earlier kernel is made again as it was, though its rail turns: the
/// bar round 60 degrees has 2.4 times its volume then, as in 0.6.0, before sections were laid in, and no more
/// walls than its two sections give it. Without that rule it is the bar.
#[test]
fn a_loft_made_again_by_the_earlier_spacing_has_nothing_laid_in() {
    let bend = Bend::new(60.0, 5.0, 0.0);
    let sections = bend.ends(&block(-5.0, 5.0, 0));
    let rail = chords(&bend.points(By::Corner));
    let by = |rules: LoftRules| {
        let made = loft_rails(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_rules(rules),
            core::slice::from_ref(&rail),
            RailFit::Scale,
            accuracy(TOL),
            &mut PlainCx::new().cx(&fine()),
        );
        let made = made.expect("a loft");
        (volume(&made.body), made.faces.walls.len())
    };
    let (new, walls) = by(LoftRules::as_saved());
    near(new, 6000.0, 1e-9, "new");
    assert_eq!(walls, 8);
    let (again, walls) = by(LoftRules::as_saved().with_weighted_spacing(true));
    near(again, 14_680.0, 1e-3, "again");
    assert_eq!(walls, 4);
}

/// Pipes of radius 5 round a corner of `turn` degrees, `long` on both sides of it, along a rail that goes round
/// them from `from` to `to` degrees (issue 3572). The rail's own turn at the corner holds the change of its way
/// round the pipe too, and is up to half as much again or as little as the pipe's: the corner was not seen, and
/// they had from 30 % too little to 7 % too much. By hand they are `25 pi 2 long (1 - (1 - cos w) / 3)`, `w` what
/// the rail goes round on each leg. The points are written down, not worked out by the code beside. The fourth goes
/// 134 degrees round, about as far as still tells which way round it goes: it is right, or refused by name.
#[test]
fn a_corner_is_seen_though_its_rail_goes_far_round_the_pipe() {
    for (turn, long, rail, (right, near_half)) in [
        (
            5.0,
            30.0,
            [
                [5.0, -30.0, 0.0],
                [3.535534, 0.154365, 3.535534],
                [-2.614672, 29.885841, 5.0],
            ],
            (4252.313, false),
        ),
        (
            7.0,
            30.0,
            [
                [0.0, -30.0, 5.0],
                [-3.535534, -0.216243, 3.535534],
                [-8.618811, 29.167038, 0.0],
            ],
            (4252.313, false),
        ),
        (
            10.0,
            30.0,
            [
                [-3.535534, -30.0, 3.535534],
                [-5.0, -0.437443, 0.0],
                [-8.691267, 28.930294, -3.535534],
            ],
            (4252.313, false),
        ),
        (
            20.0,
            30.0,
            [
                [-1.953656, -30.0, 4.602524],
                [-5.0, -0.881635, 0.0],
                [-12.09644, 27.522589, -4.602524],
            ],
            (3755.352, true),
        ),
        (
            30.0,
            10.0,
            [
                [-3.535534, -10.0, 3.535534],
                [-5.0, -1.339746, 0.0],
                [-8.061862, 6.892487, -3.535534],
            ],
            (1417.438, false),
        ),
    ] {
        let a = turn * PI / 180.0;
        let end = [-long * fmath::sin(a), long * fmath::cos(a)];
        let rail = chords(&rail);
        for seam in [0.0, 0.6131, 1.226, 2.5, 0.5 * PI, PI] {
            let what = format!("{turn} degrees, {long} long, seam at {seam}");
            let ends = [
                standing(0.0, -long, 0.0, ring(seam)),
                standing(end[0], end[1], a, ring(seam)),
            ];
            let undecided = |e: &LoftError| {
                matches!(
                    e,
                    LoftError::Refused(LoftRefusal::TurnUndecided { span: 0 })
                )
            };
            let made = tried(&ends, &rail, RailFit::Scale);
            match made {
                Ok(made) => {
                    near(volume(&made.body), right, 2e-3, &what);
                    assert_eq!(made.faces.walls.len(), 2, "{what}");
                    assert!(straddled(&made).is_empty(), "{what}");
                }
                Err(e) => assert!(near_half && undecided(&e), "{what}: {e}"),
            }
            let made = loft_rails_space(
                &[round([0.0, -long], 0.0, seam), round(end, a, seam)],
                core::slice::from_ref(&rail),
                RailFit::Scale,
                accuracy(TOL),
                SpaceEnds::Capped,
                &mut PlainCx::new().cx(&fine()),
            );
            match made {
                Ok(made) => near(volume(&made.body), right, 2e-3, &what),
                Err(MakeError::Loft(e)) => {
                    assert!(near_half && undecided(&e), "{what}, of curves: {e}");
                }
                Err(e) => panic!("{what}, of curves: {e}"),
            }
        }
    }
}

/// The two rails of #3975, rows 4 and 5, in the order of the sections.
fn winding_rail(below: bool) -> NurbsCurve<3> {
    if below {
        chords(&[
            [-1.873033, 0.0, -4.635919],
            [3.535534, 12.041241, -3.535534],
            [-6.342294, 19.014824, 1.873033],
        ])
    } else {
        chords(&[
            [4.635919, 0.0, -1.873033],
            [3.535534, 12.041241, 3.535534],
            [-9.596771, 13.377906, 4.635919],
        ])
    }
}

fn on_winding_rail(rail: &NurbsCurve<3>, seam: f64, rules: LoftRules) -> scx_brep::Brep {
    loft_rails_space_by(
        &[
            round([0.0, 0.0], 0.0, seam),
            round([-8.660254, 15.0], PI / 3.0, seam),
        ],
        core::slice::from_ref(rail),
        RailFit::Scale,
        accuracy(TOL),
        SpaceEnds::Capped,
        rules,
        &mut PlainCx::new().cx(&fine()),
    )
    .unwrap()
    .body
}

fn winding_outline(rail: &NurbsCurve<3>, seam: f64, rules: LoftRules) -> scx_brep::Brep {
    loft_rails(
        &[
            standing(0.0, 0.0, 0.0, ring(seam)),
            standing(-8.660254, 15.0, PI / 3.0, ring(seam)),
        ],
        &Loft::new(rules),
        core::slice::from_ref(rail),
        RailFit::Scale,
        accuracy(TOL),
        &mut PlainCx::new().cx(&fine()),
    )
    .unwrap()
    .body
}

/// The 0.10.0 construction, recorded on the parent before the new rule.
/// The much earlier spacing skips the mitre altogether.
#[test]
fn a_saved_pipe_keeps_its_stations_at_the_mitre() {
    use scx_record::{Limits, encode, read_text};
    let rail = winding_rail(false);
    let seam = 35.13 * PI / 180.0;
    let made = |rules| on_winding_rail(&rail, seam, rules);
    let saved = LoftRules::as_saved();
    let new = LoftRules::for_new_loft();
    assert!(new.mitre_chords && !saved.mitre_chords);
    let text = include_str!("data/lofts/mitre.txt");
    let before = read_text(text, &fine(), Limits::default()).unwrap();
    let outline = include_str!("data/lofts/mitre_outline.txt");
    let outline = read_text(outline, &fine(), Limits::default()).unwrap();
    for rules in [saved, new.with_mitre_chords(false)] {
        let body = winding_outline(&rail, seam, rules);
        assert!(encode(&body).unwrap() == encode(&outline).unwrap());
        assert!(encode(&made(rules)).unwrap() == encode(&before).unwrap());
    }
    let old = saved.with_weighted_spacing(true);
    let earlier = made(old);
    near(volume(&earlier), 1_568.691, 1e-6, "earlier spacing");
    assert!(encode(&earlier).unwrap() == encode(&made(old.with_mitre_chords(true))).unwrap());
}

/// The rail winds 67 degrees around the pipe on each leg. Seen along
/// the leg, each point runs along a chord. Its squared radius at share t
/// is 25 (1 - 2 t (1-t) (1-cos 67°)). Integrate for the mean area. The
/// mitre's slope adds as much on one side as it takes away on the other.
#[test]
fn both_sides_of_a_pipe_follow_the_chords_to_its_mitre() {
    let rules = LoftRules::for_new_loft();
    let right = 500.0 * PI * (2.0 + fmath::cos(67.0 * PI / 180.0)) / 3.0;
    for below in [false, true] {
        let rail = winding_rail(below);
        for degrees in [0.0, 35.13, 45.0, 200.0] {
            let seam = degrees * PI / 180.0;
            let curves = on_winding_rail(&rail, seam, rules);
            let outlines = winding_outline(&rail, seam, rules);
            for (kind, body) in [("curves", curves), ("outlines", outlines)] {
                let what = format!("{kind}, below {below}, seam {degrees}");
                near(volume(&body), right, 5e-4, &what);
                check_chords(&body, &what);
            }
        }
    }
}

/// Read the radius from the wall itself. In the plane across a leg,
/// identify (x,z) with a complex number. At share t from the square end
/// it is (1-t + t exp(i d)) times the point on that end. So divide out
/// that factor and turn by d to get its x at the joint. There its height
/// above the end is 10 + x tan(30°). Find t by that height, then check
/// the radius on both sides, including the side away from the rail.
fn check_chords(body: &scx_brep::Brep, what: &str) {
    let (s, c) = fmath::sin_cos(PI / 3.0);
    let (sin, cos) = fmath::sin_cos(67.0 * PI / 180.0);
    let slope = fmath::tan(PI / 6.0);
    let mut count = 0;
    for face in body.faces() {
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        let samples = |axis| {
            let knots = net.knots(axis);
            let (a, b) = (knots[0], knots[knots.len() - 1]);
            (0..=24).map(move |i| a + (b - a) * f64::from(i) / 24.0)
        };
        for u in samples(ParamAxis::U) {
            for v in samples(ParamAxis::V) {
                let [x, y, z] = net.point([u, v], [Approach::Below; 2]).unwrap();
                let y = y - 10.0;
                let (x, height, sin) = if y > x * slope {
                    (c * x + s * y, 10.0 + s * x - c * y, -sin)
                } else {
                    (x, y + 10.0, sin)
                };
                let (mut lo, mut hi) = (0.0, 1.0);
                for _ in 0..32 {
                    let t = 0.5 * (lo + hi);
                    let re = t + (1.0 - t) * cos;
                    let im = (1.0 - t) * sin;
                    let at_joint = (re * x - im * z) / (re * re + im * im);
                    if t * (10.0 + slope * at_joint) < height {
                        lo = t;
                    } else {
                        hi = t;
                    }
                }
                let radius = 5.0 * fmath::hypot(1.0 - lo + lo * cos, lo * sin);
                let error = (fmath::hypot(x, z) - radius).abs();
                assert!(error < TOL, "{what} at {u} {v}: {error}");
                count += 1;
            }
        }
    }
    assert!(count > 0, "{what}");
}

/// Two circles of radius 5 about a pipe that turns by `bend` between legs `long`, and a rail from
/// `start` degrees round the first that winds by `winds` degrees along each, in two chords over the
/// mitre: the sections, the rail, and what the wall along the chords holds.
fn wound(
    long: [f64; 2],
    bend: f64,
    start: f64,
    winds: [f64; 2],
    seam: f64,
) -> ([CurveSection; 2], NurbsCurve<3>, f64) {
    let rad = |degrees: f64| degrees * PI / 180.0;
    let (s, c) = fmath::sin_cos(rad(bend));
    // The second section's middle and its own way across, in the plane of the bend.
    let (x, y) = (-long[1] * s, long[0] + long[1] * c);
    let on = |a: f64| (5.0 * fmath::cos(rad(a)), 5.0 * fmath::sin(rad(a)));
    let (joint, end) = (start + winds[0], start + winds[0] + winds[1]);
    let ((a, a_up), (j, j_up), (e, e_up)) = (on(start), on(joint), on(end));
    let rail = chords(&[
        [a, 0.0, a_up],
        [j, long[0] + j * fmath::tan(rad(0.5 * bend)), j_up],
        [x + e * c, y + e * s, e_up],
    ]);
    let holds = |k: usize| long[k] * (2.0 + fmath::cos(rad(winds[k]))) / 3.0;
    (
        [round([0.0, 0.0], 0.0, seam), round([x, y], rad(bend), seam)],
        rail,
        25.0 * PI * (holds(0) + holds(1)),
    )
}

/// How far a rail from `start` degrees winds along each leg if it winds by `whole` in all, evenly by its
/// way on.
fn evenly(long: [f64; 2], bend: f64, start: f64, whole: f64) -> [f64; 2] {
    let slope = fmath::tan(0.5 * bend * PI / 180.0);
    let mut first = 0.5 * whole;
    for _ in 0..200 {
        let up = 5.0 * fmath::cos((start + first) * PI / 180.0) * slope;
        let share = (long[0] + up) / (long[0] + long[1] + 2.0 * up);
        first = 0.5 * (first + whole * share);
    }
    [first, whole - first]
}

fn wound_loft(
    sections: &[CurveSection],
    rail: &NurbsCurve<3>,
    rules: LoftRules,
) -> Result<scx_brep::Brep, MakeError> {
    let rails = core::slice::from_ref(rail);
    let (ends, cx) = (SpaceEnds::Capped, &mut PlainCx::new());
    let doc = fine();
    loft_rails_space_by(
        sections,
        rails,
        RailFit::Scale,
        accuracy(TOL),
        ends,
        rules,
        &mut cx.cx(&doc),
    )
    .map(|m| m.body)
}

/// Round a wide bend the way from one end of the pipe to the other goes back along the shorter leg. Its
/// section still faces along the leg, whichever leg it is and whichever section comes first.
#[test]
fn a_short_leg_before_or_after_a_wide_bend_follows_its_chords() {
    let new = LoftRules::for_new_loft();
    for (long, bend, start, whole) in [
        ([15.0, 30.0], 120.0, -20.0, -20.0),
        ([30.0, 15.0], 120.0, -20.0, 60.0),
        ([12.0, 60.0], 105.0, 135.0, -120.0),
    ] {
        let winds = evenly(long, bend, start, whole);
        for seam in [0.0, 0.6131, 35.13 * PI / 180.0] {
            let (mut sections, mut rail, right) = wound(long, bend, start, winds, seam);
            for turned in [false, true] {
                let what = format!("legs {long:?}, bend {bend}, {whole} round, {seam}, {turned}");
                let body = wound_loft(&sections, &rail, new).expect(&what);
                near(volume(&body), right, 1e-3, &what);
                sections.reverse();
                rail = rail.reversed();
            }
        }
    }
}

/// `section` gone along at another pace: each of its quarters is the same arc, with its weights times 1, `k`
/// and `k` squared, and those the other way.
fn repaced(section: &CurveSection, k: f64) -> CurveSection {
    let by = [1.0, k, k * k, k, 1.0, k, k * k, k, 1.0];
    let c = &section.curve;
    let weights = c.weights().unwrap().iter().zip(by).map(|(w, by)| w * by);
    let knots = c.knot_vector().clone();
    CurveSection {
        curve: NurbsCurve::new(knots, c.points().to_vec(), Some(weights.collect())).unwrap(),
        plane: section.plane,
    }
}

/// How far the wall of the pipe [`wound`] goes round `long` and `bend` is from round at its mitre, and the
/// least it is from a leg's axis anywhere. In the plane halfway between the legs, where a row of the wall is,
/// it is a whole 5 from both axes.
fn at_mitre(body: &scx_brep::Brep, long: f64, bend: f64) -> (f64, f64) {
    let (s, c) = fmath::sin_cos(bend * PI / 180.0);
    let slope = fmath::tan(bend * PI / 360.0);
    let (mut off, mut least, mut count) = (0.0_f64, f64::INFINITY, 0);
    for face in body.faces() {
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        let mut rows = net.knots(ParamAxis::V).to_vec();
        rows.dedup();
        let between: Vec<f64> = rows.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        rows.extend(between);
        let knots = net.knots(ParamAxis::U);
        let (from, to) = (knots[0], knots[knots.len() - 1]);
        for v in rows {
            for i in 0..=64 {
                let u = from + (to - from) * f64::from(i) / 64.0;
                let [x, y, z] = net.point([u, v], [Approach::Below; 2]).unwrap();
                let past = y - long - x * slope;
                let second = fmath::hypot(x * c + (y - long) * s, z);
                let out = if past <= 0.0 {
                    fmath::hypot(x, z)
                } else {
                    second
                };
                least = least.min(out);
                if past.abs() < 1e-7 {
                    count += 1;
                    off = off.max((out - 5.0).abs());
                }
            }
        }
    }
    assert!(count > 64, "no row at the mitre");
    (off, least)
}

/// A circle is the same one wherever it starts, whichever way it is drawn and however fast its parameter
/// runs, so the pipe is too: with the second one's start turned alone the wall was 3.68 from the axis at the
/// mitre, and 1,115.848 in all, where 5 and 1,251.784 are right. Each leg is narrowest halfway, `5 cos(w / 2)`.
#[test]
fn a_winding_pipe_does_not_depend_on_how_its_circles_are_written() {
    let new = LoftRules::for_new_loft();
    let by_hand = 500.0 * PI * (2.0 + fmath::cos(67.0 * PI / 180.0)) / 3.0;
    for (long, bend, start, winds) in [(10.0, 60.0, -67.0, 67.0), (10.24, 120.0, -60.0, 60.0)] {
        let (first, rail, right) = wound([long; 2], bend, start, [winds; 2], 0.0);
        if bend < 90.0 {
            near(right, by_hand, 1e-12, "by hand");
        }
        let narrow = 5.0 * fmath::cos(winds * PI / 360.0);
        for (seam, k) in [
            (0.0, [1.0, 1.0]),
            (0.6131, [1.0, 1.0]),
            (1.3, [1.0, 1.0]),
            (PI, [1.0, 1.0]),
            (0.0, [1.0, 1.5]),
            (1.3, [1.5, 1.0]),
        ] {
            let (second, ..) = wound([long; 2], bend, start, [winds; 2], seam);
            let mut sections = [repaced(&first[0], k[0]), repaced(&second[1], k[1])];
            let mut rail = rail.clone();
            for turned in [false, true] {
                let what = format!("bend {bend}, seam {seam}, weights {k:?}, turned {turned}");
                let body = wound_loft(&sections, &rail, new).expect(&what);
                near(volume(&body), right, 2e-4, &what);
                let (off, least) = at_mitre(&body, long, bend);
                assert!(off < 1e-6, "{what}: {off} from round at the mitre");
                assert!(least > narrow - TOL, "{what}: {least} from the axis");
                sections.reverse();
                rail = rail.reversed();
            }
        }
    }
    // Winding by 160 degrees in all, it isn't said which way: with the start turned such a
    // pipe came out far too small.
    for seam in [0.0, 1.3, 0.5 * PI, 5.0] {
        let (first, rail, _) = wound([30.0; 2], 105.0, -10.0, [80.0; 2], 0.0);
        let (second, ..) = wound([30.0; 2], 105.0, -10.0, [80.0; 2], seam);
        let [first, second] = [first[0].clone(), second[1].clone()];
        let undecided = LoftError::Refused(LoftRefusal::TurnUndecided { span: 0 });
        let made = wound_loft(&[first, second], &rail, new).map(|_| ());
        assert_eq!(made, Err(MakeError::from(undecided)), "seam {seam}");
    }
    let rail = winding_rail(false);
    for seam in [0.0, 0.6131, 1.3] {
        let sections = [
            standing(0.0, 0.0, 0.0, ring(0.0)),
            standing(-8.660254, 15.0, PI / 3.0, ring(seam)),
        ];
        let (how, rails) = (Loft::new(new), core::slice::from_ref(&rail));
        let cx = &mut PlainCx::new();
        let doc = fine();
        let cx = &mut cx.cx(&doc);
        let body = loft_rails(&sections, &how, rails, RailFit::Scale, accuracy(TOL), cx);
        let what = format!("outlines, seam {seam}");
        near(volume(&body.unwrap().body), by_hand, 1e-5, &what);
    }
}

/// At 135 degrees round in all a pipe is built and just past it refused, however its circles are written. The
/// second one's start alone decided that, by the last digit of the angle.
#[test]
fn a_pipe_wound_to_its_limit_does_not_depend_on_how_its_circles_are_written() {
    let new = LoftRules::for_new_loft();
    let undecided = MakeError::from(LoftError::Refused(LoftRefusal::TurnUndecided { span: 0 }));
    for (way, grown) in [(1.0, 0.0), (-1.0, 0.0), (1.0, 5e-6)] {
        for (winds, builds) in [
            (67.0, true),
            (67.4995, true),
            (67.5, true),
            (67.5005, false),
            (68.0, false),
        ] {
            let winds = way * winds;
            let (first, rail, right) = wound([30.0; 2], 60.0, -winds, [winds; 2], 0.0);
            let centre = first[1].plane.unwrap().0;
            // the second circle larger by less than the resolution, the rail's end on it
            let larger = |p: &[f64; 3]| {
                let p = Point3::from_array(*p);
                (centre + (p - centre) * (1.0 + grown / 5.0)).to_array()
            };
            let mut points = rail.points().to_vec();
            points[2] = larger(&points[2]);
            let rail = chords(&points);
            for (seam, k) in [
                (0.0, [1.0, 1.0]),
                (0.6131, [1.0, 1.0]),
                (1.3, [1.0, 1.0]),
                (PI, [1.0, 1.0]),
                (0.0, [1.0, 1.5]),
                (1.3, [1.5, 4.0]),
            ] {
                let (second, ..) = wound([30.0; 2], 60.0, -winds, [winds; 2], seam);
                let mut second = repaced(&second[1], k[1]);
                let c = &second.curve;
                second.curve = NurbsCurve::new(
                    c.knot_vector().clone(),
                    c.points().iter().map(larger).collect(),
                    c.weights().map(<[f64]>::to_vec),
                )
                .unwrap();
                let mut sections = [repaced(&first[0], k[0]), second];
                let mut rail = rail.clone();
                for turned in [false, true] {
                    let what = format!("{winds}, {grown}, seam {seam}, {k:?}, turned {turned}");
                    match wound_loft(&sections, &rail, new) {
                        Ok(body) => {
                            assert!(builds, "{what}");
                            near(volume(&body), right, 2e-4, &what);
                        }
                        Err(e) => assert_eq!((builds, &e), (false, &undecided), "{what}"),
                    }
                    sections.reverse();
                    rail = rail.reversed();
                }
            }
            for seam in [0.0, 1.3] {
                let (x, y) = (
                    -30.0 * fmath::sin(PI / 3.0),
                    30.0 + 30.0 * fmath::cos(PI / 3.0),
                );
                let sections = [
                    standing(0.0, 0.0, 0.0, ring(0.0)),
                    standing(x, y, PI / 3.0, ring(seam)),
                ];
                let rails = core::slice::from_ref(&rail);
                let (doc, mut cx) = (fine(), PlainCx::new());
                let (how, fit) = (Loft::new(new), RailFit::Scale);
                let made = loft_rails(&sections, &how, rails, fit, accuracy(TOL), &mut cx.cx(&doc));
                let what = format!("outlines, {winds}, {grown}, seam {seam}");
                match made {
                    Ok(made) => {
                        assert!(builds, "{what}");
                        near(volume(&made.body), right, 2e-4, &what);
                    }
                    Err(e) => assert_eq!((builds, &e), (false, &undecided), "{what}"),
                }
            }
        }
    }
}

/// Halfway along a leg `L` long the tube that winds by `w` is `r cos(w / 2)` wide, and its wall crosses
/// itself there where `L cos(w / 2)` is not more than `r tan(bend / 2)`. At 120 degrees with 60 round on
/// each leg that is a leg of 10.
#[test]
fn a_leg_too_short_for_its_winding_is_refused_by_name() {
    let new = LoftRules::for_new_loft();
    for (leg, winds, builds) in [
        (10.0, 60.0, false),
        (10.0, 67.0, false),
        (9.9, 60.0, false),
        (10.5, 60.0, true),
        (10.0, 30.0, true),
    ] {
        let (sections, rail, right) = wound([leg; 2], 120.0, 45.0, [winds; 2], 0.6131);
        let what = format!("leg {leg}, {winds} round");
        match wound_loft(&sections, &rail, new) {
            Ok(body) => {
                assert!(builds, "{what}");
                near(volume(&body), right, 1e-3, &what);
            }
            Err(e) => {
                let named =
                    MakeError::from(LoftError::Refused(LoftRefusal::TurnsWithin { span: 0 }));
                assert_eq!((builds, e), (false, named), "{what}");
            }
        }
    }
}
