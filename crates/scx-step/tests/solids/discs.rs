// Written for solidcorex. Apache-2.0.
//! Discs and rings swept along a curve (`SWEPT_DISK_SOLID`), each against the formulas of Pappus: an
//! area times the way of its centre. And the curves no disc is swept along.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, atan2, cos, sin};
use scx_num::units::{Length, Resolution};
use scx_step::{BuildError, DirectrixFault, Note};

use super::faults::{beside, fault};
use super::operations::{self, unbuilt};
use super::swept::in_degrees;
use super::*;

/// The curves a disc is swept along, drawn in the frame of a [`Place`], from #400 on.
struct Drawing {
    place: Place,
    next: u64,
    text: String,
}

impl Drawing {
    fn new(place: Place) -> Self {
        Self {
            place,
            next: 400,
            text: String::new(),
        }
    }

    fn add(&mut self, record: &str) -> u64 {
        let id = self.next;
        self.next += 1;
        self.text += &format!("#{id}={record};\n");
        id
    }

    fn point(&mut self, p: [f64; 3]) -> u64 {
        let p = list(self.place.point(p));
        self.add(&format!("CARTESIAN_POINT('',{p})"))
    }

    fn direction(&mut self, d: [f64; 3]) -> u64 {
        let d = list(self.place.direction(d));
        self.add(&format!("DIRECTION('',{d})"))
    }

    fn list(&mut self, points: &[[f64; 3]]) -> String {
        let ids: Vec<_> = points.iter().map(|p| self.point(*p)).collect();
        let ids: Vec<_> = ids.into_iter().map(|id| format!("#{id}")).collect();
        ids.join(",")
    }

    fn polyline(&mut self, points: &[[f64; 3]]) -> u64 {
        let points = self.list(points);
        self.add(&format!("POLYLINE('',({points}))"))
    }

    /// The line from `at` that runs `pace` along `d` for one of its parameter.
    fn line(&mut self, at: [f64; 3], d: [f64; 3], pace: f64) -> u64 {
        let (at, d) = (self.point(at), self.direction(d));
        let along = self.add(&format!("VECTOR('',#{d},{pace:?})"));
        self.add(&format!("LINE('',#{at},#{along})"))
    }

    /// The placement at `at` with the axes `x` and `y`.
    fn frame(&mut self, at: [f64; 3], x: [f64; 3], y: [f64; 3]) -> u64 {
        let z = [
            x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0],
        ];
        let (at, z, x) = (self.point(at), self.direction(z), self.direction(x));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{at},#{z},#{x})"))
    }

    /// The circle about `at` that starts at `x` from there and turns to `y`.
    fn circle(&mut self, at: [f64; 3], x: [f64; 3], y: [f64; 3], radius: f64) -> u64 {
        let frame = self.frame(at, x, y);
        self.add(&format!("CIRCLE('',#{frame},{radius:?})"))
    }

    /// The part of the curve `basis` from its parameter `from` to `to`, run that way.
    fn trimmed(&mut self, basis: u64, from: f64, to: f64) -> u64 {
        let up = if from < to { "T" } else { "F" };
        self.add(&format!(
            "TRIMMED_CURVE('',#{basis},(PARAMETER_VALUE({from:?})),(PARAMETER_VALUE({to:?})),.{up}.,\
             .PARAMETER.)"
        ))
    }

    /// The curves `of` one after another, each run as it is or the other way; the last meets the
    /// first where `closed`.
    fn composite(&mut self, of: &[(u64, bool)], closed: bool) -> u64 {
        let mut ids = Vec::new();
        for (k, (curve, up)) in of.iter().enumerate() {
            let ends = k + 1 == of.len() && !closed;
            let to = if ends {
                "DISCONTINUOUS"
            } else {
                "CONT_SAME_GRADIENT"
            };
            let up = if *up { "T" } else { "F" };
            let id = self.add(&format!("COMPOSITE_CURVE_SEGMENT(.{to}.,.{up}.,#{curve})"));
            ids.push(format!("#{id}"));
        }
        self.add(&format!("COMPOSITE_CURVE('',({}),.F.)", ids.join(",")))
    }

    /// The solid #`id`, the disc of `radii` along `directrix` between its parameters `span`, and all
    /// records.
    fn disc(&self, id: u64, directrix: u64, radii: Radii, [from, to]: [f64; 2]) -> String {
        let (radius, inner) = radii;
        let inner = inner.map_or_else(|| "$".to_owned(), |r| format!("{r:?}"));
        format!(
            "#{id}=SWEPT_DISK_SOLID('{NAME}',#{directrix},{radius:?},{inner},{from:?},{to:?});\n{}",
            self.text
        )
    }
}

/// The radius of a disc, and that of the hole in a ring.
type Radii = (f64, Option<f64>);

/// The tube of the issue.
const TUBE: Radii = (2.0, Some(1.0));

/// What is known of a solid: its faces, how long the way of the disc's centre is, whether it has two
/// ends, and its centroid.
struct Known {
    faces: usize,
    along: f64,
    ends: bool,
    centroid: [f64; 3],
}

/// The solid that `records` draws in a place, a disc of `radii`, against what is `known` of it.
fn swept(
    what: &str,
    records: impl Fn(&mut Drawing) -> (u64, [f64; 2]) + 'static,
    radii: Radii,
    known: &Known,
) {
    let (outer, inner) = (radii.0, radii.1.unwrap_or(0.0));
    let section = PI * (outer * outer - inner * inner);
    let round = TAU * (outer + inner);
    let ends = if known.ends { 2.0 * section } else { 0.0 };
    holds(&Row {
        what: what.to_owned(),
        records: Box::new(move |place| {
            let mut d = Drawing::new(place);
            let (directrix, span) = records(&mut d);
            d.disc(40, directrix, radii, span)
        }),
        faces: known.faces,
        volume: section * known.along,
        area: round * known.along + ends,
        centroid: known.centroid,
    });
}

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// The tube of the issue, radius 2 with a hole of 1 and 50 long: 150π mm³ within four faces. Along a
/// line, whose parameter counts its vector's length; a part of it, run either way; a polyline, which
/// counts its points and may have some of them on its way; and a replica of a line.
#[test]
fn a_tube_along_a_line() {
    let up = |centre| Known {
        faces: 4,
        along: 50.0,
        ends: true,
        centroid: [0.0, 0.0, centre],
    };
    let line = |d: &mut Drawing| (d.line([0.0; 3], Z, 1.0), [0.0, 50.0]);
    swept("a line", line, TUBE, &up(25.0));
    let ahead = |d: &mut Drawing| (d.line([0.0; 3], Z, 25.0), [-0.5, 1.5]);
    swept("a line from before its point", ahead, TUBE, &up(12.5));
    let back = |d: &mut Drawing| {
        let line = d.line([0.0; 3], Z, 100.0);
        (d.trimmed(line, 0.75, 0.0), [0.25, 0.75])
    };
    swept("a line trimmed back", back, TUBE, &up(25.0));
    let points = |d: &mut Drawing| {
        let at = |z| [0.0, 0.0, z];
        let line = d.polyline(&[at(0.0), at(20.0), at(20.0), at(60.0), at(80.0)]);
        (line, [0.5, 3.0])
    };
    swept("a polyline", points, TUBE, &up(35.0));
    let replica = |d: &mut Drawing| {
        let line = d.line([0.0; 3], Z, 1.0);
        // Twice as large about the origin of the file, moved on by 5: for one of its parameter it
        // runs 2.
        let at = list([0, 1, 2].map(|k| 5.0 * d.place.direction(Z)[k] - d.place.at[k]));
        let at = d.add(&format!("CARTESIAN_POINT('',{at})"));
        let to = d.add(&format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#{at},2.,$)"
        ));
        (
            d.add(&format!("CURVE_REPLICA('',#{line},#{to})")),
            [0.0, 25.0],
        )
    };
    swept("a replica twice as large", replica, TUBE, &up(30.0));
    let full = Known {
        faces: 3,
        ..up(25.0)
    };
    swept("a disc with no hole", line, (2.0, None), &full);
}

/// How far the centroid of what turns about a centre is from that, for one of the way: the middle of
/// the section is `at` from it, and what is farther out goes a longer way.
fn out(at: f64, (outer, inner): Radii) -> f64 {
    let inner = inner.unwrap_or(0.0);
    at + (outer * outer + inner * inner) / 4.0 / at
}

/// A quarter of a circle, and one that the start of the circle is in the middle of; a bend trimmed
/// back; and the arc that a rational spline is.
#[test]
fn a_tube_round_a_bend() {
    let quarter = |centroid| Known {
        faces: 4,
        along: 5.0 * PI,
        ends: true,
        centroid,
    };
    let mean = out(10.0, TUBE) / FRAC_PI_2;
    let square = quarter([mean, mean, 0.0]);
    let arc = |d: &mut Drawing| (d.circle([0.0; 3], X, Y, 10.0), [0.0, FRAC_PI_2]);
    swept("a quarter", arc, TUBE, &square);
    let back = |d: &mut Drawing| {
        let circle = d.circle([0.0; 3], X, Y, 10.0);
        (d.trimmed(circle, FRAC_PI_2, 0.0), [0.0, FRAC_PI_2])
    };
    swept("a quarter trimmed back", back, TUBE, &square);
    let over = |d: &mut Drawing| {
        let span = [-FRAC_PI_2 / 2.0, FRAC_PI_2 / 2.0];
        (d.circle([0.0; 3], X, Y, 10.0), span)
    };
    let middle = quarter([mean * 2.0_f64.sqrt(), 0.0, 0.0]);
    swept("a quarter over the start", over, TUBE, &middle);
    let spline = |d: &mut Drawing| (quarter_spline(d, 0.0), [0.0, 1.0]);
    swept("a rational spline", spline, TUBE, &square);
}

/// The rational spline that is a quarter of the circle of radius 10, its parameter from `first` on for
/// one.
fn quarter_spline(d: &mut Drawing, first: f64) -> u64 {
    let points = d.list(&[[10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]]);
    d.add(&format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({points}),.CIRCULAR_ARC.,.F.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((3,3),({first:?},{:?}),.UNSPECIFIED.)CURVE()\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,{:?},1.))\
         REPRESENTATION_ITEM(''))",
        first + 1.0,
        0.5_f64.sqrt()
    ))
}

/// The parameter of a spline is that of its knots, which need not start at zero; that of a trimmed
/// curve and of a segment of a composite one made of it does. The spline is a line from 0 to 20 along
/// z, its knots 0.5, 1 and 1.5: at 1 it is at 10.
#[test]
fn a_spline_counts_by_its_knots() {
    let spline = |d: &mut Drawing| {
        let points = d.list(&[[0.0; 3], [0.0, 0.0, 10.0], [0.0, 0.0, 20.0]]);
        d.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,({points}),.UNSPECIFIED.,.F.,.F.,(2,1,2),\
             (0.5,1.,1.5),.UNSPECIFIED.)"
        ))
    };
    let along = |from: f64, to: f64| Known {
        faces: 4,
        along: to - from,
        ends: true,
        centroid: [0.0, 0.0, 0.5 * (from + to)],
    };
    let first = move |d: &mut Drawing| (spline(d), [0.5, 1.0]);
    swept("its first half", first, TUBE, &along(0.0, 10.0));
    let middle = move |d: &mut Drawing| (spline(d), [0.75, 1.25]);
    swept("its middle", middle, TUBE, &along(5.0, 15.0));
    let trimmed = move |d: &mut Drawing| {
        let of = spline(d);
        (d.trimmed(of, 0.75, 1.5), [0.25, 0.75])
    };
    swept("trimmed", trimmed, TUBE, &along(10.0, 20.0));
    let segment = move |d: &mut Drawing| {
        let of = spline(d);
        (d.composite(&[(of, true)], false), [0.5, 1.0])
    };
    swept("a segment", segment, TUBE, &along(10.0, 20.0));
    let mean = out(10.0, TUBE) / FRAC_PI_2;
    let quarter = Known {
        faces: 4,
        along: 5.0 * PI,
        ends: true,
        centroid: [mean, mean, 0.0],
    };
    let arc = |d: &mut Drawing| (quarter_spline(d, 0.5), [0.5, 1.5]);
    swept("a rational one", arc, TUBE, &quarter);
}

/// An end that the file gives on the curve is where it says, however near the end of the curve that
/// is: here 5e-4 mm from it on either side, in a file whose points are within 1e-6 mm.
#[test]
fn an_end_beside_that_of_the_curve() {
    let mut d = Drawing::new(PLAIN);
    let line = d.polyline(&[[0.0; 3], [50.0, 0.0, 0.0]]);
    let records = PLAIN.records() + &d.disc(40, line, TUBE, [1e-5, 1.0 - 1e-5]);
    let got = read(&part(Unit::Mm, "#40", &records));
    let [b] = &got.built[..] else {
        panic!("{:?} {:?}", got.unbuilt, got.read.skipped);
    };
    assert_eq!(b.notes, []);
    let volume = 3.0 * PI * (50.0 - 1e-3);
    near(measure(&b.body).volume, volume, volume, "50 less 1e-3");
}

/// 20 along x, a quarter to y at a radius of 10, and 30 along y, drawn from its far end.
fn bent(d: &mut Drawing) -> [u64; 3] {
    let first = d.polyline(&[[-20.0, 0.0, 0.0], [0.0; 3]]);
    let circle = d.circle([0.0, 10.0, 0.0], [0.0, -1.0, 0.0], X, 10.0);
    let arc = d.trimmed(circle, 0.0, FRAC_PI_2);
    let last = d.line([10.0, 40.0, 0.0], [0.0, -1.0, 0.0], 1.0);
    [first, arc, d.trimmed(last, 0.0, 30.0)]
}

/// The bend from `x` on the first line to `y` on the last.
fn bent_from(x: f64, y: f64) -> Known {
    let arc = 5.0 * PI;
    let along = arc + (y - 10.0) - x;
    let mean = out(10.0, TUBE) / FRAC_PI_2;
    let (first, last) = (-x, y - 10.0);
    let centre = [
        first * x / 2.0 + arc * mean + last * 10.0,
        arc * (10.0 - mean) + last * (10.0 + y) / 2.0,
    ];
    Known {
        faces: 8,
        along,
        ends: true,
        centroid: [centre[0] / along, centre[1] / along, 0.0],
    }
}

/// Lines and an arc one after another in a composite curve, whose parameter counts those of its
/// segments: 1 of the polyline, a quarter turn of the circle and 30 of the line. Between parameters
/// on the lines, and where a segment is said to be as long as something else.
#[test]
fn a_tube_along_lines_and_an_arc() {
    let whole = |d: &mut Drawing| {
        let [first, arc, last] = bent(d);
        let of = d.composite(&[(first, true), (arc, true), (last, false)], false);
        (of, [0.0, 1.0 + FRAC_PI_2 + 30.0])
    };
    swept("a composite curve", whole, TUBE, &bent_from(-20.0, 40.0));
    let part = |d: &mut Drawing| {
        let [first, arc, last] = bent(d);
        let of = d.composite(&[(first, true), (arc, true), (last, false)], false);
        (of, [0.25, 1.0 + FRAC_PI_2 + 12.0])
    };
    swept("a part of it", part, TUBE, &bent_from(-15.0, 22.0));
    let again = |d: &mut Drawing| {
        let [first, arc, last] = bent(d);
        let segment = "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.";
        let of = [("T", first, 2.0), ("T", arc, 3.0), ("F", last, 5.0)];
        let ids = of.map(|(up, id, long)| {
            let id = d.add(&format!("{segment},.{up}.,#{id},{long:?})"));
            format!("#{id}")
        });
        let of = d.add(&format!("COMPOSITE_CURVE('',({}),.F.)", ids.join(",")));
        (of, [0.5, 7.0])
    };
    swept("said to be 10 long", again, TUBE, &bent_from(-15.0, 22.0));
}

/// Two lines 20 long, 10 apart, and the half circles that join them.
fn racetrack(d: &mut Drawing) -> u64 {
    let there = d.polyline(&[[0.0, -5.0, 0.0], [20.0, -5.0, 0.0]]);
    let circle = d.circle([20.0, 0.0, 0.0], [0.0, -1.0, 0.0], X, 5.0);
    let round = d.trimmed(circle, 0.0, PI);
    let back = d.polyline(&[[20.0, 5.0, 0.0], [0.0, 5.0, 0.0]]);
    let circle = d.circle([0.0; 3], Y, [-1.0, 0.0, 0.0], 5.0);
    let last = d.trimmed(circle, 0.0, PI);
    d.composite(
        &[(there, true), (round, true), (back, true), (last, true)],
        true,
    )
}

/// All round a curve that ends where it starts there are no ends, and the hole is a hollow of its
/// own. From another place on it there are, back to back.
#[test]
fn a_ring_has_no_ends() {
    let ring = |faces, along, centroid| Known {
        faces,
        along,
        ends: false,
        centroid,
    };
    let circle = |d: &mut Drawing| (d.circle([0.0; 3], X, Y, 10.0), [0.0, TAU]);
    swept("a circle", circle, TUBE, &ring(2, 20.0 * PI, [0.0; 3]));
    let full = ring(1, 20.0 * PI, [0.0; 3]);
    swept("a torus", circle, (2.0, None), &full);
    let later = |d: &mut Drawing| (d.circle([0.0; 3], X, Y, 10.0), [1.0, 1.0 + TAU]);
    let same = ring(2, 20.0 * PI, [0.0; 3]);
    swept("a circle from 1", later, TUBE, &same);
    let track = |d: &mut Drawing| (racetrack(d), [0.0, 2.0 + TAU]);
    let along = 40.0 + 10.0 * PI;
    swept(
        "lines and arcs",
        track,
        TUBE,
        &ring(8, along, [10.0, 0.0, 0.0]),
    );
}

/// A circle counts the file's angles: a quarter from 90 to 180 degrees, all round however the degree
/// is rounded, and both in a composite curve.
#[test]
fn parameters_in_degrees() {
    let section = 3.0 * PI;
    for degree in ["0.017453292519943295", "0.01745329252", "0.0174533"] {
        let mut d = Drawing::new(PLAIN);
        let circle = d.circle([0.0; 3], X, Y, 10.0);
        let whole = in_degrees(&d.disc(40, circle, TUBE, [-90.0, 270.0]), degree);
        assert_eq!(whole.faces().count(), 2, "{degree}");
        let want = section * 20.0 * PI;
        near(measure(&whole).volume, want, want, degree);
    }
    let mut d = Drawing::new(PLAIN);
    let circle = d.circle([0.0; 3], X, Y, 10.0);
    let arc = d.trimmed(circle, 90.0, 180.0);
    let line = d.polyline(&[[-10.0, 0.0, 0.0], [-10.0, -20.0, 0.0]]);
    let both = d.composite(&[(arc, true), (line, true)], false);
    for (of, span, along) in [
        (circle, [90.0, 180.0], 5.0 * PI),
        (arc, [0.0, 45.0], 2.5 * PI),
        (both, [45.0, 90.5], 2.5 * PI + 10.0),
    ] {
        let part = in_degrees(&d.disc(40, of, TUBE, span), "0.017453292519943295");
        let want = section * along;
        near(measure(&part).volume, want, want, "in degrees");
    }
}

/// An open path that crosses itself leaves what the disc was in, once: two rods across each other
/// share the solid of 16 r³ / 3.
#[test]
fn a_rod_across_itself_is_one_solid() {
    let mut d = Drawing::new(PLAIN);
    let up = d.polyline(&[[10.0, -40.0, 0.0], [10.0, 0.0, 0.0]]);
    let circle = d.circle([0.0; 3], X, Y, 10.0);
    let round = d.trimmed(circle, 0.0, 1.5 * PI);
    let across = d.polyline(&[[0.0, -10.0, 0.0], [40.0, -10.0, 0.0]]);
    let of = d.composite(&[(up, true), (round, true), (across, true)], false);
    let records = d.disc(40, of, (2.0, None), [0.0, 2.0 + 1.5 * PI]);
    let got = read(&part(Unit::Mm, "#40", &(PLAIN.records() + &records)));
    let [rod] = &got.built[..] else {
        panic!("{:?} {:?}", got.unbuilt, got.read.skipped);
    };
    assert!(rod.findings.list.is_empty(), "{:?}", rod.findings.list);
    let full = run(|cx| check(&rod.body, cx, Scope::Full)).unwrap();
    assert!(full.list.is_empty(), "{full:?}");
    let want = 4.0 * PI * (80.0 + 15.0 * PI) - 128.0 / 3.0;
    let volume = measure(&rod.body).volume;
    assert!((volume - want).abs() <= 1e-6 * want, "{volume} for {want}");
}

/// A disc is an operand of a tree as any solid is, and one is copied: a hole through a block.
#[test]
fn a_disc_in_a_tree() {
    let records = |place| {
        let mut d = Drawing::new(place);
        let line = d.line([15.0, 10.0, -5.0], Z, 1.0);
        let rod = d.disc(43, line, (3.0, None), [0.0, 20.0]);
        format!("#42=BLOCK('',#30,30.,20.,10.);\n{rod}")
    };
    let (volume, area) = (6000.0 - 90.0 * PI, 2200.0 + 42.0 * PI);
    let centre = [15.0, 10.0, 5.0];
    operations::holds(("DIFFERENCE", records), 7, volume, area, centre);
    let copied = |place: Place| {
        let mut d = Drawing::new(place);
        let line = d.line([0.0; 3], Z, 1.0);
        let by = list(place.direction([0.0, 0.0, 5.0]));
        format!(
            "#40=SOLID_REPLICA('{NAME}',#41,#42);
#42=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#43,1.,$);
#43=CARTESIAN_POINT('',{by});\n{}",
            d.disc(41, line, TUBE, [0.0, 50.0])
        )
    };
    holds(&Row {
        what: "a copy".to_owned(),
        records: Box::new(copied),
        faces: 4,
        volume: 150.0 * PI,
        area: 306.0 * PI,
        centroid: [0.0, 0.0, 30.0],
    });
}

/// What rounded numbers leave between the pieces of a path, and at its ends, is taken out of it and
/// said, with how far that moves the solid at most, where the document tells that apart.
#[test]
fn what_is_moved_is_said() {
    type Draw = fn(&mut Drawing) -> (u64, [f64; 2]);
    // A line on to an arc of radius 10 that starts `T` off its way.
    const T: f64 = 1e-5;
    let turned: Draw = |d| {
        let line = d.polyline(&[[-20.0, 0.0, 0.0], [0.0; 3]]);
        let x = [sin(T), -cos(T), 0.0];
        let circle = d.circle(x.map(|c| -10.0 * c), x, [cos(T), sin(T), 0.0], 10.0);
        let arc = d.trimmed(circle, 0.0, FRAC_PI_2);
        let of = d.composite(&[(line, true), (arc, true)], false);
        (of, [0.0, 1.0 + FRAC_PI_2])
    };
    // Two lines that are 1e-4 apart.
    let apart: Draw = |d| {
        let first = d.polyline(&[[0.0; 3], [10.0, 0.0, 0.0]]);
        let second = d.polyline(&[[10.0, 1e-4, 0.0], [20.0, 1e-4, 0.0]]);
        let of = d.composite(&[(first, true), (second, true)], false);
        (of, [0.0, 2.0])
    };
    // A circle that is not all round by 2e-5, or more than that.
    let short: Draw = |d| (d.circle([0.0; 3], X, Y, 10.0), [0.0, TAU - 2e-5]);
    let long: Draw = |d| (d.circle([0.0; 3], X, Y, 10.0), [0.0, TAU + 2e-5]);
    // The same of a trimmed curve, which has ends of its own.
    let trim: Draw = |d| {
        let circle = d.circle([0.0; 3], X, Y, 10.0);
        (d.trimmed(circle, 0.0, TAU - 2e-5), [0.0, TAU - 2e-5])
    };
    // A line that ends 1e-4 before.
    let past: Draw = |d| (d.polyline(&[[0.0; 3], [10.0, 0.0, 0.0]]), [0.0, 1.0 + 1e-5]);
    // Both: the lines are apart, and the last ends before, each by 1e-4.
    let twice: Draw = |d| {
        let first = d.polyline(&[[0.0; 3], [10.0, 0.0, 0.0]]);
        let second = d.polyline(&[[10.0, 1e-4, 0.0], [20.0, 1e-4, 0.0]]);
        let of = d.composite(&[(first, true), (second, true)], false);
        (of, [0.0, 2.0 + 1e-5])
    };
    // A rational spline that is not cut: it starts at 10·√2 for one of its parameter.
    let spline: Draw = |d| (quarter_spline(d, 0.0), [1e-5, 1.0]);
    // Less than the zone.
    let exact: Draw = |d| (d.circle([0.0; 3], X, Y, 10.0), [0.0, TAU - 1e-7]);
    for (what, draw, faces, along, by) in [
        // The far side of the arc is 20 from its start, and the disc 2 about it.
        ("turned", turned, 6, 20.0 + 5.0 * PI, Some(22.0 * T)),
        ("apart", apart, 4, 20.0, Some(1e-4)),
        // The rim goes round the centre at 12.
        ("short", short, 2, 20.0 * PI, Some(2.4e-4)),
        ("long", long, 2, 20.0 * PI, Some(2.4e-4)),
        ("trimmed short", trim, 2, 20.0 * PI, Some(2.4e-4)),
        ("past its end", past, 4, 10.0, Some(1e-4)),
        ("apart and past", twice, 4, 20.0, Some(2e-4)),
        (
            "a spline",
            spline,
            4,
            5.0 * PI,
            Some(1.2e-4 * 2.0_f64.sqrt()),
        ),
        ("exact", exact, 2, 20.0 * PI, None),
    ] {
        let mut d = Drawing::new(PLAIN);
        let (of, span) = draw(&mut d);
        let records = PLAIN.records() + &d.disc(40, of, TUBE, span);
        let got = read(&part(Unit::Mm, "#40", &records));
        let [b] = &got.built[..] else {
            panic!("{what}: {:?} {:?}", got.unbuilt, got.read.skipped);
        };
        assert_eq!(b.body.faces().count(), faces, "{what}");
        let full = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
        assert!(full.list.is_empty(), "{what}: {full:?}");
        let volume = 3.0 * PI * along;
        near(measure(&b.body).volume, volume, volume, what);
        match (by, &b.notes[..]) {
            (None, []) => {}
            (Some(want), [Note::DirectrixMoved { solid: 40, by }]) => {
                assert!((by - want).abs() <= 1e-3 * want, "{what}: {by} for {want}");
            }
            (_, notes) => panic!("{what}: {notes:?}"),
        }
    }
}

/// An end on the curve stays where it is in a document that tells apart less than the file does too:
/// 5e-3 mm from either end of a line, where that is 1e-2 mm and the points of the file are within 1e-3.
#[test]
fn an_end_in_a_coarse_document() {
    let mut d = Drawing::new(PLAIN);
    let line = d.polyline(&[[0.0; 3], [50.0, 0.0, 0.0]]);
    let records = PLAIN.records() + &d.disc(40, line, TUBE, [1e-4, 1.0 - 1e-4]);
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-2)).unwrap());
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ex = exchange(&part(Unit::Mm, "#40", &records));
    let got = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    let [b] = &got.built[..] else {
        panic!("{:?} {:?}", got.unbuilt, got.read.skipped);
    };
    let volume = 3.0 * PI * (50.0 - 1e-2);
    near(measure(&b.body).volume, volume, volume, "50 less 1e-2");
}

/// How far an end may be moved is asked of the rim of the disc, which goes round the centre of an arc
/// farther out than the curve does: at 19 from it here, for a disc of 9 and an arc of 10. So the curve
/// may be moved by no more than 10/19 of 1e-3, and one that is not cut is refused past that. A thinner
/// disc on the same curve may be moved so far.
#[test]
fn the_rim_moves_farther_than_the_curve() {
    type Draw = fn(&mut Drawing) -> (u64, [f64; 2]);
    // At its start the spline goes 10·√2 for one of its parameter.
    let spline: Draw = |d| (quarter_spline(d, 0.0), [5e-5, 1.0]);
    let circle: Draw = |d| (d.circle([0.0; 3], X, Y, 10.0), [0.0, TAU - 7e-5]);
    let trimmed: Draw = |d| {
        let circle = d.circle([0.0; 3], X, Y, 10.0);
        (d.trimmed(circle, 0.0, TAU - 7e-5), [0.0, TAU - 7e-5])
    };
    let past: Draw = |d| {
        let circle = d.circle([0.0; 3], X, Y, 10.0);
        (d.trimmed(circle, 0.0, 1.0), [0.0, 1.0 + 7e-5])
    };
    for (what, draw, off, name) in [
        (
            "spline",
            spline,
            5e-5 * 2.0_f64.sqrt(),
            "step_directrix_kind",
        ),
        ("circle", circle, 7e-5, "path"),
        ("trimmed", trimmed, 7e-5, "path"),
        ("past", past, 7e-5, "step_directrix_outside"),
    ] {
        let mut d = Drawing::new(PLAIN);
        let (of, span) = draw(&mut d);
        let why = unbuilt(&spoilt(&d, of, (9.0, None), span));
        assert_eq!(why.name(), name, "{what}: {why:?}");
        let got = read(&spoilt(&d, of, (2.0, None), span));
        let b = got.built.iter().find(|b| b.entity == 40);
        let b = b.unwrap_or_else(|| panic!("{what}: {:?}", got.unbuilt));
        let [Note::DirectrixMoved { solid: 40, by }] = b.notes[..] else {
            panic!("{what}: {:?}", b.notes);
        };
        let want = 12.0 * off;
        assert!((by - want).abs() <= 1e-3 * want, "{what}: {by} for {want}");
    }
}

/// A spline that a circle goes along within the zone, 1 long and of a radius of 100, may still end
/// another way than that does. Its middle point is `off` from the middle: so the legs to it lean by
/// 0.005·(1 ∓ 2·off) from its chord, and the far one from the circle, which goes through it at none,
/// one and two thirds, by about 2.4e-2·off. At the rim of a disc of 90 that is 1.8e-3 for an `off` of
/// 8e-4, more than anything may be moved.
#[test]
fn a_spline_that_ends_another_way() {
    let draw = |off: f64| {
        let mut d = Drawing::new(PLAIN);
        let points = [[-0.5, 0.0, 0.0], [off, 2.5e-3, 0.0], [0.5, 0.0, 0.0]];
        let points = d.list(&points);
        let of = d.add(&format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({points}),.CIRCULAR_ARC.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,{:?},1.))\
             REPRESENTATION_ITEM(''))",
            cos(5e-3)
        ));
        (d, of)
    };
    let (d, of) = draw(0.0);
    let got = read(&spoilt(&d, of, (90.0, None), [0.0, 1.0]));
    let b = got.built.iter().find(|b| b.entity == 40).unwrap();
    assert_eq!(b.notes, []);
    let (d, of) = draw(8e-4);
    let why = unbuilt(&spoilt(&d, of, (90.0, None), [0.0, 1.0]));
    assert_eq!(why.name(), "step_directrix_kind", "{why:?}");
    // On a thinner one it is little.
    let got = read(&spoilt(&d, of, (2.0, None), [0.0, 1.0]));
    let b = got.built.iter().find(|b| b.entity == 40).unwrap();
    let [Note::DirectrixMoved { solid: 40, by }] = b.notes[..] else {
        panic!("{:?}", b.notes);
    };
    assert!((3.6e-5..4.2e-5).contains(&by), "{by}");
}

/// What is left out of a path for how short it is takes no point of the solid farther than the zone:
/// not a quarter about a centre 5e-6 from the curve, which the rim goes 3 for, nor 200 lines of 9e-6
/// each one after another. They are too short to be swept along, and it is that which is said.
#[test]
fn short_pieces_that_are_no_less() {
    let mut d = Drawing::new(PLAIN);
    let line = d.polyline(&[[-10.0, 0.0, 0.0], [0.0; 3]]);
    let circle = d.circle([0.0, 5e-6, 0.0], [0.0, -1.0, 0.0], X, 5e-6);
    let arc = d.trimmed(circle, 0.0, FRAC_PI_2);
    let of = d.composite(&[(line, true), (arc, true)], false);
    let why = unbuilt(&spoilt(&d, of, TUBE, [0.0, 1.0 + FRAC_PI_2]));
    assert_eq!(why.name(), "step_directrix_tight", "{why:?}");

    let mut d = Drawing::new(PLAIN);
    let mut points = vec![[0.0; 3]];
    points.extend((0..=200).map(|k| [10.0 + 9e-6 * f64::from(k), 0.0, 0.0]));
    let of = d.polyline(&points);
    let why = unbuilt(&spoilt(&d, of, TUBE, [0.0, 201.0]));
    assert_eq!(why.name(), "path", "{why:?}");
    // One of them is left out.
    let got = read(&spoilt(&d, of, TUBE, [0.0, 2.0]));
    let b = got.built.iter().find(|b| b.entity == 40).unwrap();
    near(measure(&b.body).volume, 30.0 * PI, 30.0 * PI, "10 long");
}

/// The records of a drawing with the disc `radii` along the curve `of` it, as the solid #40 beside a
/// good one.
fn spoilt(d: &Drawing, of: u64, radii: Radii, span: [f64; 2]) -> String {
    let records = d.disc(40, of, radii, span);
    let record = records.strip_prefix("#40=").unwrap().trim_end();
    beside(record.strip_suffix(';').unwrap())
}

/// The curves that no disc is swept along, each fault at the one of them that has it.
#[test]
fn curves_no_disc_is_swept_along() {
    type Draw = fn(&mut Drawing) -> (u64, u64);
    let all = [0.0, 1.0 + FRAC_PI_2 + 30.0];
    let bend: Draw = |d| {
        let [first, arc, last] = bent(d);
        let of = d.composite(&[(first, true), (arc, true), (last, false)], false);
        (of, arc)
    };
    let circle: Draw = |d| {
        let circle = d.circle([0.0; 3], X, Y, 10.0);
        (circle, circle)
    };
    let corner: Draw = |d| {
        let first = d.polyline(&[[0.0; 3], [10.0, 0.0, 0.0]]);
        let second = d.polyline(&[[10.0, 0.0, 0.0], [10.0, 10.0, 0.0]]);
        (d.composite(&[(first, true), (second, true)], false), second)
    };
    let back: Draw = |d| {
        let of = d.polyline(&[[0.0; 3], [10.0, 0.0, 0.0], [5.0, 0.0, 0.0]]);
        (of, of)
    };
    // Its two lines are square to each other where it closes.
    let drop: Draw = |d| {
        let half = 0.5_f64.sqrt();
        let first = d.polyline(&[[0.0; 3], [10.0, 10.0, 0.0]]);
        let (x, y) = ([half, -half, 0.0], [half, half, 0.0]);
        let circle = d.circle([0.0, 20.0, 0.0], x, y, 200.0_f64.sqrt());
        let arc = d.trimmed(circle, 0.0, 1.5 * PI);
        let last = d.polyline(&[[-10.0, 10.0, 0.0], [0.0; 3]]);
        let of = d.composite(&[(first, true), (arc, true), (last, true)], true);
        (of, first)
    };
    let ellipse: Draw = |d| {
        let frame = d.frame([0.0; 3], X, Y);
        let of = d.add(&format!("ELLIPSE('',#{frame},10.,5.)"));
        (of, of)
    };
    let spline: Draw = |d| {
        let points = [
            [0.0; 3],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [20.0, 10.0, 0.0],
        ];
        let points = d.list(&points);
        let of = d.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({points}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),\
             .UNSPECIFIED.)"
        ));
        (of, of)
    };
    // A quarter of a circle that takes 1 of a parameter of eight hundred million.
    let steep: Draw = |d| {
        let arc = quarter_spline(d, 0.0);
        let line = d.polyline(&[[0.0, 10.0, 0.0], [-30.0, 10.0, 0.0]]);
        let ids = [(arc, 1.0), (line, 8e8)].map(|(id, long)| {
            let segment = "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.";
            let id = d.add(&format!("{segment},#{id},{long:?})"));
            format!("#{id}")
        });
        let of = d.add(&format!("COMPOSITE_CURVE('',({}),.F.)", ids.join(",")));
        (of, arc)
    };
    let tight = DirectrixFault::Tight(10.0);
    let square = DirectrixFault::Corner(FRAC_PI_2);
    for (what, draw, radius, span, want) in [
        ("past the centre", bend, 10.1, all, tight),
        ("all round to the centre", circle, 10.0, [0.0, TAU], tight),
        ("a corner", corner, 2.0, [0.0, 2.0], square),
        ("back", back, 2.0, [0.0, 2.0], DirectrixFault::Corner(PI)),
        ("a closed corner", drop, 2.0, [0.0, 2.0 + 1.5 * PI], square),
        ("an ellipse", ellipse, 2.0, [0.0, 1.0], DirectrixFault::Kind),
        ("a spline", spline, 2.0, [0.0, 1.0], DirectrixFault::Kind),
        (
            "half of a short parameter",
            steep,
            2.0,
            [0.5, 1.0 + 8e8],
            DirectrixFault::Kind,
        ),
        ("before it", bend, 2.0, [-0.1, 5.0], DirectrixFault::Outside),
        ("past it", bend, 2.0, [0.0, 33.0], DirectrixFault::Outside),
        (
            "round again",
            circle,
            2.0,
            [0.0, 7.0],
            DirectrixFault::Outside,
        ),
    ] {
        let mut d = Drawing::new(PLAIN);
        let (of, at) = draw(&mut d);
        let why = unbuilt(&spoilt(&d, of, (radius, None), span));
        let BuildError::Directrix { entity, cause } = &why else {
            panic!("{what}: {why:?}");
        };
        let outside = matches!(want, DirectrixFault::Outside);
        assert_eq!(*entity, if outside { of } else { at }, "{what}");
        assert_eq!(cause.name(), want.name(), "{what}");
        let kind = if matches!(want, DirectrixFault::Kind) {
            ErrorKind::Unsupported
        } else {
            ErrorKind::Refused
        };
        assert_eq!(why.kind(), kind, "{what}");
        if let (
            DirectrixFault::Corner(got) | DirectrixFault::Tight(got),
            DirectrixFault::Corner(want) | DirectrixFault::Tight(want),
        ) = (*cause, want)
        {
            near(got, want, want, what);
        }
    }
    // A corner that the disc does not come to is none.
    let mut d = Drawing::new(PLAIN);
    let (of, _) = corner(&mut d);
    let got = read(&spoilt(&d, of, TUBE, [0.0, 1.0]));
    assert_eq!(got.built.len(), 2, "{:?}", got.unbuilt);
}

/// A quarter turn about the disc's own rim is no fault: nothing of it goes back. One more about the
/// same place is: the solid would touch itself there. One more about the other side of the rim is no
/// fault of the curve, but `scx-make` does not sweep a disc round two such bends in a row, and it is
/// that which is said.
#[test]
fn a_disc_that_turns_about_its_rim() {
    let mut d = Drawing::new(PLAIN);
    let of = d.circle([0.0; 3], X, Y, 2.0);
    let records = PLAIN.records() + &d.disc(40, of, (2.0, None), [0.0, FRAC_PI_2]);
    let got = read(&part(Unit::Mm, "#40", &records));
    let [b] = &got.built[..] else {
        panic!("{:?} {:?}", got.unbuilt, got.read.skipped);
    };
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    let volume = 4.0 * PI * PI;
    near(measure(&b.body).volume, volume, volume, "about its rim");

    // On from (0, 2), against x.
    let back = [-1.0, 0.0, 0.0];
    let refused = |centre: [f64; 3], from: [f64; 3]| {
        let mut d = Drawing::new(PLAIN);
        let both = [
            d.circle([0.0; 3], X, Y, 2.0),
            d.circle(centre, from, back, 2.0),
        ];
        let both = both.map(|c| (d.trimmed(c, 0.0, FRAC_PI_2), true));
        let of = d.composite(&both, false);
        unbuilt(&spoilt(&d, of, (2.0, None), [0.0, PI]))
    };
    let same = refused([0.0; 3], Y);
    let tight = DirectrixFault::Tight(2.0);
    assert!(matches!(same, BuildError::Directrix { .. }), "{same:?}");
    assert_eq!(same.name(), tight.name());
    let other = refused([0.0, 4.0, 0.0], [0.0, -1.0, 0.0]);
    assert!(
        matches!(other, BuildError::Solid { entity: 40, .. }),
        "{other:?}"
    );
    assert_eq!(other.name(), "tight_arc");
}

/// Curves that do not follow one another, and a closed one that the disc meets itself on: a figure
/// of eight, and a waist narrower than the disc is wide. One that is wider is no fault.
#[test]
fn a_path_that_is_none() {
    let refused = |d: &Drawing, of, span| {
        let why = unbuilt(&spoilt(d, of, TUBE, span));
        assert!(matches!(why, BuildError::Solid { entity: 40, .. }));
        assert_eq!(why.kind(), ErrorKind::Refused);
        why.name()
    };
    let mut d = Drawing::new(PLAIN);
    let first = d.polyline(&[[0.0; 3], [10.0, 0.0, 0.0]]);
    let second = d.polyline(&[[10.0, 0.1, 0.0], [20.0, 0.1, 0.0]]);
    let of = d.composite(&[(first, true), (second, true)], false);
    assert_eq!(refused(&d, of, [0.0, 2.0]), "path");

    // Nor do those whose ends are moved by no more than 1e-3 each, but by more in all.
    let mut d = Drawing::new(PLAIN);
    let first = d.polyline(&[[0.0; 3], [10.0, 0.0, 0.0]]);
    let second = d.polyline(&[[10.0, 6e-4, 0.0], [20.0, 6e-4, 0.0]]);
    let of = d.composite(&[(first, true), (second, true)], false);
    assert_eq!(refused(&d, of, [0.0, 2.0 + 6e-5]), "path");

    // Two circles of radius 10 about (±20, 0) and the lines that touch both from either side.
    let mut d = Drawing::new(PLAIN);
    let turn = PI - acos(0.5);
    let touch = |x: f64, y: f64| [x * 15.0, y * 75.0_f64.sqrt(), 0.0];
    let circle = d.circle([20.0, 0.0, 0.0], X, Y, 10.0);
    let right = d.trimmed(circle, -turn, turn);
    let there = d.polyline(&[touch(1.0, 1.0), touch(-1.0, -1.0)]);
    let circle = d.circle([-20.0, 0.0, 0.0], [-1.0, 0.0, 0.0], Y, 10.0);
    let left = d.trimmed(circle, -turn, turn);
    let back = d.polyline(&[touch(-1.0, 1.0), touch(1.0, -1.0)]);
    let of = [(right, true), (there, true), (left, true), (back, true)];
    let of = d.composite(&of, true);
    assert_eq!(refused(&d, of, [0.0, 2.0 + 4.0 * turn]), "meets_itself");

    // Two circles of radius 10 and two that bend in between them, `half` from the middle.
    let waist = |half: f64| {
        let mut d = Drawing::new(PLAIN);
        let up = 10.0 + half;
        let side = (400.0 - up * up).sqrt();
        let to = atan2(up, side);
        let circle = d.circle([side, 0.0, 0.0], X, Y, 10.0);
        let right = d.trimmed(circle, to - PI, PI - to);
        let circle = d.circle([0.0, up, 0.0], X, [0.0, -1.0, 0.0], 10.0);
        let above = d.trimmed(circle, to, PI - to);
        let circle = d.circle([-side, 0.0, 0.0], X, Y, 10.0);
        let left = d.trimmed(circle, to, TAU - to);
        let circle = d.circle([0.0, -up, 0.0], [-1.0, 0.0, 0.0], Y, 10.0);
        let below = d.trimmed(circle, to, PI - to);
        let of = [(right, true), (above, true), (left, true), (below, true)];
        let of = d.composite(&of, true);
        (d, of, [0.0, 6.0 * PI - 8.0 * to])
    };
    let (d, of, span) = waist(1.9);
    assert_eq!(refused(&d, of, span), "meets_itself");
    let (d, of, span) = waist(2.1);
    let got = read(&spoilt(&d, of, TUBE, span));
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    let b = got.built.iter().find(|b| b.entity == 40).unwrap();
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    let volume = 3.0 * PI * 10.0 * span[1];
    near(measure(&b.body).volume, volume, volume, "a waist");
}

/// What the record has wrong is told of the solid by the read, and so is a curve made of itself.
#[test]
fn a_disc_that_is_none() {
    let line = "#41=POLYLINE('',(#32,#42));\n#42=CARTESIAN_POINT('',(0.,0.,9.))";
    for (sizes, name) in [
        ("0.,$,0.,1.", "solid_size"),
        ("2.,0.,0.,1.", "solid_size"),
        ("2.,2.,0.,1.", "solid_ring"),
        ("2.,$,1.,1.", "solid_span"),
        ("2.,$,1.,0.", "solid_span"),
        ("2.,$,$,1.", "bad_param"),
    ] {
        let record = format!("SWEPT_DISK_SOLID('',#41,{sizes});\n{line}");
        assert_eq!(fault(&beside(&record)).name(), name, "{sizes}");
    }
    let own = "SWEPT_DISK_SOLID('',#41,2.,$,0.,1.);
#41=COMPOSITE_CURVE('',(#42),.F.);
#42=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#41)";
    assert_eq!(fault(&beside(own)).name(), "cycle");
}
