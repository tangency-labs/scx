// Written for solidcorex. Apache-2.0.
//! A strip that stands on its edge, lofted between straight sections along one rail that turns
//! (tangency-labs/scx#3217): each section faces along the rail where it meets it, so the strip goes round
//! with the rail and does not tip over. A strip `h` high along a rail `l` long has the area `h l`, whatever
//! the rail turns by, and its lower edge is right below its upper one.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    CurveSection, LoftError, LoftRefusal, SpaceEnds, SpaceLoft, SpaceSkin, loft_rails_space,
};
use scx_make::{Made, MakeError, RailFit};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

const TOL: f64 = 4e-3;

/// How the rail goes round its turn.
#[derive(Clone, Copy, Debug)]
enum By {
    Corner,
    Arc(f64),
    /// An arc of this radius in so many chords.
    Chords(f64, u32),
}

/// A way in the plane z = 0: 30 on from `(0, -30)` along y to a turn at the origin by `turn` (radians) to the
/// left, and 30 on.
#[derive(Clone, Copy, Debug)]
struct Way {
    turn: f64,
    by: By,
}

impl Way {
    fn new(degrees: f64, by: By) -> Self {
        Self {
            turn: degrees * PI / 180.0,
            by,
        }
    }

    /// The point `far` on past the turn along the straight runs, or back before it.
    fn at(&self, far: f64) -> [f64; 2] {
        if far < 0.0 {
            [0.0, far]
        } else {
            [-far * fmath::sin(self.turn), far * fmath::cos(self.turn)]
        }
    }

    /// How far before and after the turn the arc begins and ends.
    fn back(&self) -> f64 {
        match self.by {
            By::Corner => 0.0,
            By::Arc(r) | By::Chords(r, _) => r * fmath::tan(0.5 * self.turn),
        }
    }

    /// The way `up` above the plane, as a rail.
    fn rail(&self, up: f64) -> NurbsCurve<3> {
        let raised = |[x, y]: [f64; 2]| [x, y, up];
        let (back, ends) = (self.back(), [-30.0, 30.0].map(|far| raised(self.at(far))));
        match self.by {
            By::Corner => chords(&[ends[0], [0.0, 0.0, up], ends[1]]),
            By::Chords(r, n) => {
                let mut points = vec![ends[0]];
                points.extend((0..=n).map(|i| {
                    let a = self.turn * f64::from(i) / f64::from(n);
                    [r * fmath::cos(a) - r, r * fmath::sin(a) - back, up]
                }));
                points.push(ends[1]);
                chords(&points)
            }
            By::Arc(_) => {
                let [a, b] = [-back, back].map(|far| raised(self.at(far)));
                let mid = |p: [f64; 3], q: [f64; 3]| [0, 1, 2].map(|i| 0.5 * (p[i] + q[i]));
                let points = [
                    ends[0],
                    mid(ends[0], a),
                    a,
                    [0.0, 0.0, up],
                    b,
                    mid(b, ends[1]),
                    ends[1],
                ];
                let knots = vec![0.0, 0.0, 0.0, 0.4, 0.4, 0.6, 0.6, 1.0, 1.0, 1.0];
                let w = fmath::cos(0.5 * self.turn);
                NurbsCurve::new(
                    KnotVector::new(2, knots).unwrap(),
                    points.to_vec(),
                    Some(vec![1.0, 1.0, 1.0, w, 1.0, 1.0, 1.0]),
                )
                .unwrap()
            }
        }
    }

    fn long(&self) -> f64 {
        let runs = 2.0 * (30.0 - self.back());
        match self.by {
            By::Corner => runs,
            By::Arc(r) => runs + r * self.turn,
            By::Chords(r, n) => {
                let n = f64::from(n);
                runs + 2.0 * r * n * fmath::sin(0.5 * self.turn / n)
            }
        }
    }

    /// The upright line from 5 below to 5 above the way's point `far` on, drawn in the plane square to the
    /// way there.
    fn section(&self, far: f64) -> CurveSection {
        upright(self.at(far), if far < 0.0 { 0.0 } else { self.turn }, 0.0)
    }

    fn ends(&self) -> [CurveSection; 2] {
        [-30.0, 30.0].map(|far| self.section(far))
    }
}

/// The upright line 10 high through `[x, y]`, bowed out by `bow` in its middle, in the plane square to the way
/// `a` (radians) to the left of the y axis.
fn upright([x, y]: [f64; 2], a: f64, bow: f64) -> CurveSection {
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let curve = if bow == 0.0 {
        chords(&[[x, y, -5.0], [x, y, 5.0]])
    } else {
        let out = [x + 2.0 * bow * c, y + 2.0 * bow * s, 0.0];
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[x, y, -5.0], out, [x, y, 5.0]],
            None,
        )
        .unwrap()
    };
    CurveSection {
        curve,
        plane: Some((Point3::new(x, y, 0.0), unit([-s, c, 0.0]))),
    }
}

fn unit(v: [f64; 3]) -> UnitVec3 {
    Vec3::from_array(v).normalized().unwrap()
}

/// The line through `points`.
fn chords(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let n = points.len() - 1;
    let mut knots = vec![0.0; 2];
    knots.extend((1..n).map(|i| i as f64 / n as f64));
    knots.extend([1.0; 2]);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
}

fn tried(sections: &[CurveSection], rails: &[NurbsCurve<3>]) -> Result<Made<SpaceLoft>, LoftError> {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let made = loft_rails_space(
        sections,
        rails,
        RailFit::Scale,
        Accuracy::new(Length::from_mm(TOL)).unwrap(),
        SpaceEnds::Open,
        &mut PlainCx::new().cx(&doc),
    );
    made.map_err(|e| match e {
        MakeError::Loft(e) => e,
        other => panic!("not a loft error: {other:?}"),
    })
}

/// The one face of the loft, with nothing of it said to be in doubt.
fn lofted(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    what: &str,
) -> (Brep, Arc<NurbsSurface<3>>) {
    let made = tried(sections, rails).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(made.faces.warnings, Vec::new(), "{what}");
    assert_eq!(made.body.faces().count(), 1, "{what}");
    let SpaceSkin::Sheet(face) = made.faces.skin else {
        panic!("{what}: not a sheet");
    };
    let Surface::Nurbs(net) = made.body.face(face).unwrap().surface() else {
        panic!("{what}: not a net");
    };
    let net = net.clone();
    (made.body, net)
}

#[track_caller]
fn has_area(body: &Brep, right: f64, within: f64, what: &str) {
    let spec = MassSpec::new(RelAccuracy::new(1e-6).unwrap()).with_about(Point3::ORIGIN);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let got = mass(body, &spec, &mut Scratch::new(), budget, stop);
    let got = got.unwrap().area;
    let off = got / right - 1.0;
    assert!(
        off.abs() <= within,
        "{what}: {got} for {right}, {:+.4} %",
        100.0 * off
    );
}

/// That the strip's one edge is right below the other all along, 10 lower, within `near`.
#[track_caller]
fn stands(net: &NurbsSurface<3>, near: f64, what: &str) {
    let d = net.domain();
    for i in 0..=200 {
        let v = d.y_min() + (d.y_max() - d.y_min()) * f64::from(i) / 200.0;
        let [p, q] =
            [d.x_min(), d.x_max()].map(|u| net.point([u, v], [Approach::Above; 2]).unwrap());
        let aside = fmath::hypot(p[0] - q[0], p[1] - q[1]);
        let tall = (p[2] - q[2]).abs();
        assert!(
            aside <= near && (tall - 10.0).abs() <= near,
            "{what}: {aside} aside and {tall} high at {p:?}"
        );
    }
}

const TURNS: [By; 4] = [
    By::Corner,
    By::Arc(20.0),
    By::Chords(20.0, 5),
    By::Chords(20.0, 60),
];

/// The strip of the issue. It had 953 for its 578.499 round the arc by 60 degrees and 996 for its 600 round the
/// corner, whether the rail was on its upper edge or its lower one, and its edge was 23.8 aside.
#[test]
fn a_standing_strip_goes_round_with_its_rail() {
    for degrees in [10.0, 60.0, 90.0, 120.0, 150.0] {
        for by in TURNS {
            // (30 is too short for the arc of 20 by 120)
            let by = match by {
                By::Arc(_) if degrees > 90.0 => By::Arc(5.0),
                By::Chords(_, n) if degrees > 90.0 => By::Chords(5.0, n),
                by => by,
            };
            let way = Way::new(degrees, by);
            for up in [5.0, -5.0, 2.0] {
                let what = format!("{way:?}, {up} up");
                let (body, net) = lofted(&way.ends(), &[way.rail(up)], &what);
                has_area(&body, 10.0 * way.long(), 3e-4, &what);
                // The loft is held within the tolerance where the rail is, `up` from the strip's middle, and
                // is off by as much more at its far edge as that is farther from the middle.
                stands(&net, TOL * (5.0 + up.abs()) / up.abs(), &what);
            }
        }
    }
}

/// Neither the order of the sections, nor the way the rail runs, nor the plane a section was drawn in says
/// anything: a line lies in every plane through it.
#[test]
fn a_standing_strip_is_the_same_however_it_is_drawn() {
    for by in [By::Corner, By::Arc(20.0)] {
        let way = Way::new(60.0, by);
        for (turned, back) in [(false, true), (true, false), (true, true)] {
            for drawn in [0.0, 0.5 * PI, 2.0] {
                let what = format!("{way:?}, {turned}, {back}, drawn at {drawn}");
                let mut sections = way.ends();
                for s in &mut sections {
                    s.plane = s
                        .plane
                        .map(|(o, _)| (o, unit([fmath::cos(drawn), fmath::sin(drawn), 0.0])));
                }
                if turned {
                    sections.reverse();
                }
                let mut rail = way.rail(5.0);
                if back {
                    rail = rail.reversed();
                }
                let (body, net) = lofted(&sections, &[rail], &what);
                has_area(&body, 10.0 * way.long(), 3e-4, &what);
                stands(&net, TOL, &what);
            }
        }
    }
}

/// A rail at half the height only moves the sections along, and two rails hold both edges: these strips were
/// right, and are the same.
#[test]
fn a_rail_up_the_middle_and_two_rails_give_the_strip_they_gave() {
    for degrees in [10.0, 60.0, 90.0] {
        for by in TURNS {
            let way = Way::new(degrees, by);
            for ups in [&[0.0][..], &[5.0, -5.0]] {
                let what = format!("{way:?}, rails {ups:?}");
                let rails: Vec<_> = ups.iter().map(|&up| way.rail(up)).collect();
                let (body, net) = lofted(&way.ends(), &rails, &what);
                has_area(&body, 10.0 * way.long(), 3e-4, &what);
                stands(&net, TOL, &what);
            }
        }
    }
}

/// With a section on the turn as well: across the corner it stands in the plane that halves it, as the bar's
/// does, and on the arc it faces as the arc runs there.
#[test]
fn a_section_on_the_turn_faces_along_it_too() {
    for degrees in [10.0, 60.0, 90.0] {
        for by in [By::Corner, By::Arc(20.0)] {
            let way = Way::new(degrees, by);
            let half = 0.5 * way.turn;
            let r = way.back() / fmath::tan(half);
            // the arc's middle, on the line that halves the corner
            let off = r / fmath::cos(half) - r;
            let on = [-off * fmath::cos(half), -off * fmath::sin(half)];
            let [first, last] = way.ends();
            let sections = [first, upright(on, half, 0.0), last];
            for up in [5.0, -5.0] {
                let what = format!("{way:?}, {up} up, a section on the turn");
                let (body, net) = lofted(&sections, &[way.rail(up)], &what);
                has_area(&body, 10.0 * way.long(), 3e-4, &what);
                stands(&net, TOL, &what);
            }
        }
    }
}

/// A strip that leans out at 45 degrees goes round as a cone does: its width times the way of its middle, as
/// Pappus has it. With the rail up its middle it was too small by as much as the straight way between two
/// sections cuts off the turn.
#[test]
fn a_strip_that_leans_out_goes_round_as_a_cone() {
    let wide = 10.0 * core::f64::consts::SQRT_2;
    for (degrees, by) in [
        (60.0, By::Corner),
        (60.0, By::Arc(20.0)),
        (90.0, By::Arc(20.0)),
    ] {
        let way = Way::new(degrees, by);
        let sections = [-30.0, 30.0].map(|far| {
            let ([x, y], a) = (way.at(far), if far < 0.0 { 0.0 } else { way.turn });
            let (s, c) = (fmath::sin(a), fmath::cos(a));
            CurveSection {
                curve: chords(&[
                    [x - 5.0 * c, y - 5.0 * s, -5.0],
                    [x + 5.0 * c, y + 5.0 * s, 5.0],
                ]),
                plane: Some((Point3::new(x, y, 0.0), unit([-s, c, 0.0]))),
            }
        });
        let what = format!("{way:?}, leaning");
        let (body, _) = lofted(&sections, &[way.rail(0.0)], &what);
        has_area(&body, wide * way.long(), 3e-4, &what);
    }
}

/// A straight section and one bowed by 2, either way round: the bowed one's plane does not say how the straight
/// one stands at the other end of the turn. The strip's edges are still one below the other.
#[test]
fn a_strip_with_one_bowed_end_stands_too() {
    for by in [By::Corner, By::Arc(20.0)] {
        let way = Way::new(60.0, by);
        let [first, last] = way.ends();
        let bowed = [
            upright(way.at(-30.0), 0.0, 2.0),
            upright(way.at(30.0), way.turn, 2.0),
        ];
        let [a, b] = bowed;
        for (which, sections) in [[first, b], [a, last]].into_iter().enumerate() {
            let what = format!("{way:?}, straight at end {which}");
            let (_, net) = lofted(&sections, &[way.rail(5.0)], &what);
            stands(&net, TOL, &what);
        }
    }
}

/// A drawn rail may begin and end with a piece a rounding long, any way: it runs round a quarter from end to
/// end, and the strip with it. Where that piece goes back over the section's plane, the rail crosses it twice
/// and may be refused.
#[test]
fn a_hair_at_either_end_of_the_rail_changes_nothing() {
    let r = 30.0;
    let sections = [
        upright([0.0, 0.0], 0.0, 0.0),
        upright([-r, r], 0.5 * PI, 0.0),
    ];
    for i in 0..8 {
        let a = 0.25 * PI * f64::from(i);
        let [x, y] = [fmath::cos(a), fmath::sin(a)].map(|v| 1.5e-14 * v);
        let points = [
            [x, y, 5.0],
            [0.5 * x, 0.5 * y, 5.0],
            [0.0, 0.0, 5.0],
            [0.0, r, 5.0],
            [-r, r, 5.0],
            [0.5 * x - r, 0.5 * y + r, 5.0],
            [x - r, y + r, 5.0],
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.4, 0.4, 0.6, 0.6, 1.0, 1.0, 1.0];
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let rail = NurbsCurve::new(
            KnotVector::new(2, knots).unwrap(),
            points.to_vec(),
            Some(vec![1.0, 1.0, 1.0, w, 1.0, 1.0, 1.0]),
        )
        .unwrap();
        let what = format!("a hair at {a}");
        if let Err(e) = tried(&sections, core::slice::from_ref(&rail)) {
            let twice = matches!(e, LoftError::Refused(LoftRefusal::RailCrossing { .. }));
            // (square to the plane of the one end and back, or of the other)
            assert!(twice && i >= 3, "{what}: {e}");
            continue;
        }
        let (body, net) = lofted(&sections, &[rail], &what);
        has_area(&body, 10.0 * r * 0.5 * PI, 3e-4, &what);
        stands(&net, TOL, &what);
    }
}

/// A rail that climbs along the turn, up the middle, up the upper edge or up the lower one, moves the strip up
/// and does not turn it over: over the way in the plan it is 10 high all along.
#[test]
fn a_strip_that_climbs_along_its_turn_stands_too() {
    for degrees in [10.0, 60.0, 90.0] {
        for by in TURNS {
            let way = Way::new(degrees, by);
            for up in [5.0, 0.0, -5.0] {
                for climb in [2.0, 20.0, -20.0] {
                    let level = way.rail(up);
                    let mut points = level.points().to_vec();
                    let whole = legs(&points).sum::<f64>();
                    let far: Vec<f64> = legs(&points)
                        .scan(0.0, |far, leg| {
                            *far += leg;
                            Some(*far / whole)
                        })
                        .collect();
                    for (p, far) in points.iter_mut().skip(1).zip(far) {
                        p[2] += climb * far;
                    }
                    let rail = NurbsCurve::new(
                        level.knot_vector().clone(),
                        points,
                        level.weights().map(<[f64]>::to_vec),
                    )
                    .unwrap();
                    let [first, mut last] = way.ends();
                    let raised = last
                        .curve
                        .points()
                        .iter()
                        .map(|&[x, y, z]| [x, y, z + climb]);
                    last.curve = chords(&raised.collect::<Vec<_>>());
                    let what = format!("{way:?}, {up} up, climbs {climb}");
                    let (body, net) = lofted(&[first, last], &[rail], &what);
                    has_area(&body, 10.0 * way.long(), 1e-3, &what);
                    keeps_to_the_way(&net, &way, &what);
                }
            }
        }
    }
}

/// How long the legs between `points` are, in the plan.
fn legs(points: &[[f64; 3]]) -> impl Iterator<Item = f64> + '_ {
    points
        .windows(2)
        .map(|w| fmath::hypot(w[1][0] - w[0][0], w[1][1] - w[0][1]))
}

/// That all of the strip is over the way, in the plan.
#[track_caller]
fn keeps_to_the_way(net: &NurbsSurface<3>, way: &Way, what: &str) {
    let plan = way.rail(0.0);
    let on: Vec<[f64; 3]> = (0..=4000)
        .map(|i| plan.point(f64::from(i) / 4000.0, Approach::Above).unwrap())
        .collect();
    let d = net.domain();
    for i in 0..=100 {
        let v = d.y_min() + (d.y_max() - d.y_min()) * f64::from(i) / 100.0;
        for u in [d.x_min(), 0.5 * (d.x_min() + d.x_max()), d.x_max()] {
            let p = net.point([u, v], [Approach::Above; 2]).unwrap();
            let off = on.windows(2).map(|w| {
                let (a, b) = (w[0], w[1]);
                let (e, f) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
                let long = e[0] * e[0] + e[1] * e[1];
                let t = ((e[0] * f[0] + e[1] * f[1]) / long).clamp(0.0, 1.0);
                fmath::hypot(f[0] - t * e[0], f[1] - t * e[1])
            });
            let off = off.fold(f64::INFINITY, f64::min);
            assert!(off <= 2.0 * TOL, "{what}: {off} off the way at {p:?}");
        }
    }
}

/// Lines across the plane a rail bows in, the rail through their middles: it carries them along as it did, however
/// far it bows, though they face more than two thirds of a turn apart then. The strip is as long as the rail.
#[test]
fn a_rail_up_the_middle_carries_the_lines_however_far_it_bows() {
    let sections = [0.0, 10.0].map(|z| CurveSection {
        curve: chords(&[[-10.0, 0.0, z], [10.0, 0.0, z]]),
        plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
    });
    for bow in [2.0_f64, 7.0, 8.0, 9.0, 10.0, 20.0] {
        let rail = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0; 3], [0.0, -bow, 5.0], [0.0, 0.0, 10.0]],
            None,
        )
        .unwrap();
        // A parabola over a chord of 10, this steep at its ends.
        let steep = 0.2 * bow;
        let root = (1.0 + steep * steep).sqrt();
        let long = 5.0 * (root + fmath::ln(steep + root) / steep);
        let what = format!("bows {bow}");
        let (body, _) = lofted(&sections, &[rail], &what);
        has_area(&body, 20.0 * long, 3e-4, &what);
    }
}
