// Written for solidcorex. Apache-2.0.
//! The solids of ISO 10303-42 that are swept from a plane area or a face, along a line or round an
//! axis, each against its formulas.

#[path = "swept_export.rs"]
pub(super) mod writing;

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_check::Finding;
use scx_num::error::ErrorKind;
use scx_num::fmath::{asinh, cos, hypot, powi, sin};
use scx_step::{BuildError, Note};

use super::*;

/// The records of an area or a face drawn in the x, y plane of a [`Place`], from #100 on.
struct Draft {
    place: Place,
    next: u64,
    text: String,
}

impl Draft {
    /// One with the plane #100 of `place`.
    fn new(place: Place) -> Self {
        Self {
            place,
            next: 101,
            text: "#100=PLANE('',#30);\n".to_owned(),
        }
    }

    fn add(&mut self, record: &str) -> u64 {
        let id = self.next;
        self.next += 1;
        self.text += &format!("#{id}={record};\n");
        id
    }

    fn point(&mut self, [x, y]: [f64; 2]) -> u64 {
        let p = list(self.place.point([x, y, 0.0]));
        self.add(&format!("CARTESIAN_POINT('',{p})"))
    }

    fn direction(&mut self, d: [f64; 3]) -> u64 {
        let d = list(self.place.direction(d));
        self.add(&format!("DIRECTION('',{d})"))
    }

    /// A placement at `at` as the plane's.
    fn placement(&mut self, at: [f64; 2]) -> u64 {
        let p = self.point(at);
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{p},#33,#34)"))
    }

    fn refs(ids: &[u64]) -> String {
        let ids: Vec<_> = ids.iter().map(|i| format!("#{i}")).collect();
        ids.join(",")
    }

    fn polyline(&mut self, points: &[[f64; 2]]) -> u64 {
        let ids: Vec<u64> = points.iter().map(|p| self.point(*p)).collect();
        self.add(&format!("POLYLINE('',({}))", Self::refs(&ids)))
    }

    fn line(&mut self, from: [f64; 2], to: [f64; 2]) -> u64 {
        let along = [to[0] - from[0], to[1] - from[1], 0.0];
        let (p, d) = (self.point(from), self.direction(along));
        let v = self.add(&format!("VECTOR('',#{d},1.)"));
        self.add(&format!("LINE('',#{p},#{v})"))
    }

    /// The side from `from` to `to`, a line trimmed by its ends.
    fn side(&mut self, from: [f64; 2], to: [f64; 2]) -> u64 {
        let line = self.line(from, to);
        let ends = [self.point(from), self.point(to)];
        self.add(&format!(
            "TRIMMED_CURVE('',#{line},(#{}),(#{}),.T.,.CARTESIAN.)",
            ends[0], ends[1]
        ))
    }

    fn circle(&mut self, at: [f64; 2], radius: f64) -> u64 {
        let at = self.placement(at);
        self.add(&format!("CIRCLE('',#{at},{radius:?})"))
    }

    /// The arc of `circle` between two angles.
    fn arc(&mut self, circle: u64, from: f64, to: f64) -> u64 {
        self.add(&format!(
            "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE({from:?})),(PARAMETER_VALUE({to:?})),.T.,\
             .PARAMETER.)"
        ))
    }

    /// A `kind` of the curves `parts`, each with whether it is run as it is drawn.
    fn boundary(&mut self, kind: &str, parts: &[(u64, bool)]) -> u64 {
        let mut segments = Vec::new();
        for (curve, up) in parts {
            let up = if *up { ".T." } else { ".F." };
            segments.push(self.add(&format!(
                "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,{up},#{curve})"
            )));
        }
        self.add(&format!("{kind}('',({}),.F.)", Self::refs(&segments)))
    }

    /// The area in `boundaries`.
    fn area(&mut self, boundaries: &[u64]) -> u64 {
        let of = Self::refs(boundaries);
        self.add(&format!("CURVE_BOUNDED_SURFACE('',#100,({of}),.F.)"))
    }

    /// The area in one closed curve.
    fn in_curve(&mut self, curve: u64) -> u64 {
        let outer = self.boundary("OUTER_BOUNDARY_CURVE", &[(curve, true)]);
        self.area(&[outer])
    }

    /// The area `w` wide in x from `x` on and `h` high in y from 0 on, in one polyline.
    fn rectangle(&mut self, x: f64, [w, h]: [f64; 2]) -> u64 {
        let corners = [[x, 0.0], [x + w, 0.0], [x + w, h], [x, h], [x, 0.0]];
        let round = self.polyline(&corners);
        self.in_curve(round)
    }

    /// The edge of `curve` between two vertices.
    fn edge(&mut self, curve: u64, [from, to]: [u64; 2], up: bool) -> u64 {
        let up = if up { ".T." } else { ".F." };
        self.add(&format!("EDGE_CURVE('',#{from},#{to},#{curve},{up})"))
    }

    fn vertex(&mut self, at: [f64; 2]) -> u64 {
        let p = self.point(at);
        self.add(&format!("VERTEX_POINT('',#{p})"))
    }

    /// The loop of `edges`, each with whether it is run from its first vertex.
    fn edge_loop(&mut self, edges: &[(u64, bool)]) -> u64 {
        let mut oriented = Vec::new();
        for (edge, up) in edges {
            let up = if *up { ".T." } else { ".F." };
            oriented.push(self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{up})")));
        }
        self.add(&format!("EDGE_LOOP('',({}))", Self::refs(&oriented)))
    }

    /// The `kind` of face in `loops`, the first its outer bound.
    fn face(&mut self, kind: &str, loops: &[u64]) -> u64 {
        let mut bounds = Vec::new();
        for (k, of) in loops.iter().enumerate() {
            let bound = if k == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(self.add(&format!("{bound}('',#{of},.T.)")));
        }
        self.add(&format!("{kind}('',({}),#100,.T.)", Self::refs(&bounds)))
    }

    /// Its records with the solid #40 of the `kind` that moves `of` by `depth` along `d`.
    fn extruded(mut self, kind: &str, of: u64, d: [f64; 3], depth: f64) -> String {
        let d = self.direction(d);
        self.text + &format!("#40={kind}('{NAME}',#{of},#{d},{depth:?});")
    }

    /// Its records with the solid #40 of the `kind` that turns `of` by `angle` about the axis along
    /// `d` through `at`.
    fn revolved(
        mut self,
        kind: &str,
        of: u64,
        (at, d): ([f64; 2], [f64; 2]),
        angle: f64,
    ) -> String {
        let (at, d) = (self.point(at), self.direction([d[0], d[1], 0.0]));
        let axis = self.add(&format!("AXIS1_PLACEMENT('',#{at},#{d})"));
        self.text + &format!("#40={kind}('{NAME}',#{of},#{axis},{angle:?});")
    }
}

const EXTRUDED: &str = "EXTRUDED_AREA_SOLID";
const REVOLVED: &str = "REVOLVED_AREA_SOLID";
const UP: [f64; 3] = [0.0, 0.0, 1.0];
/// The y axis of the plane.
const Y: ([f64; 2], [f64; 2]) = ([0.0, 0.0], [0.0, 1.0]);

/// The direction at 60 degrees to the plane, leaning to x.
fn leaning() -> [f64; 3] {
    let a = 60.0f64.to_radians();
    [cos(a), 0.0, sin(a)]
}

fn row(
    what: &str,
    records: impl Fn(Draft) -> String + 'static,
    faces: usize,
    [volume, area]: [f64; 2],
    centroid: [f64; 3],
) -> Row {
    Row {
        what: what.to_owned(),
        records: Box::new(move |place| records(Draft::new(place))),
        faces,
        volume,
        area,
        centroid,
    }
}

/// The mean of `f` round a turn: exact to the last digits for a smooth `f`.
fn round(f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 4096;
    let at = |k: u32| f(TAU * f64::from(k) / f64::from(N));
    (0..N).map(at).sum::<f64>() / f64::from(N)
}

/// 10 x 20, 30 deep: the block of those sizes, in one polyline, in four lines drawn round and in
/// four drawn as they come.
#[test]
fn a_rectangle_straight_up() {
    let want = [6000.0, 2200.0];
    let at = [5.0, 10.0, 15.0];
    let polyline = |mut d: Draft| {
        let of = d.rectangle(0.0, [10.0, 20.0]);
        d.extruded(EXTRUDED, of, UP, 30.0)
    };
    holds(&row("a polyline", polyline, 6, want, at));
    let corners = [[0.0, 0.0], [10.0, 0.0], [10.0, 20.0], [0.0, 20.0]];
    let lines = move |mut d: Draft| {
        let mut sides = Vec::new();
        for k in 0..4 {
            let (from, to) = (corners[k], corners[(k + 1) % 4]);
            sides.push((d.side(from, to), true));
        }
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
        let of = d.area(&[outer]);
        d.extruded(EXTRUDED, of, UP, 30.0)
    };
    holds(&row("lines", lines, 6, want, at));
    let mixed = move |mut d: Draft| {
        let mut sides = Vec::new();
        for k in [2, 0, 3, 1] {
            let up = k % 2 == 0;
            let (from, to) = (corners[k], corners[(k + 1) % 4]);
            let side = if up {
                d.side(from, to)
            } else {
                d.side(to, from)
            };
            sides.push((side, up));
        }
        // Not said to be the outer one.
        let outer = d.boundary("BOUNDARY_CURVE", &sides);
        let of = d.area(&[outer]);
        d.extruded(EXTRUDED, of, UP, 30.0)
    };
    holds(&row("lines in any order", mixed, 6, want, at));
}

/// The same down, against the plane's normal; how long the direction is written says nothing.
#[test]
fn a_rectangle_straight_down() {
    let records = |mut d: Draft| {
        let of = d.rectangle(0.0, [10.0, 20.0]);
        d.extruded(EXTRUDED, of, [0.0, 0.0, -7.0], 30.0)
    };
    let at = [5.0, 10.0, -15.0];
    holds(&row("down", records, 6, [6000.0, 2200.0], at));
}

/// The same at 60 degrees to the plane, either way: the depth is along the direction, so the solid
/// is 30 sin 60 high.
#[test]
fn a_rectangle_at_an_angle() {
    let sin60 = sin(60.0f64.to_radians());
    let volume = 6000.0 * sin60;
    assert!((volume - 5196.152).abs() < 1e-3);
    // The sides along x lean with the direction; those along y are square to it.
    let area = 400.0 + 2.0 * 300.0 * sin60 + 2.0 * 600.0;
    for way in [1.0, -1.0] {
        let along = leaning().map(|c| c * way);
        let records = move |mut d: Draft| {
            let of = d.rectangle(0.0, [10.0, 20.0]);
            d.extruded(EXTRUDED, of, along, 30.0)
        };
        let at = [5.0 + 7.5 * way, 10.0, 15.0 * sin60 * way];
        holds(&row("at an angle", records, 6, [volume, area], at));
    }
}

/// The rectangle with a round hole of radius 3 in its middle, the hole one circle or two arcs,
/// drawn either way round: one more face.
#[test]
fn a_hole() {
    let plate = 200.0 - 9.0 * PI;
    let want = [plate * 30.0, 2.0 * plate + 60.0 * 30.0 + 6.0 * PI * 30.0];
    for halves in [false, true] {
        for up in [true, false] {
            let records = move |mut d: Draft| {
                let round = d.polyline(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 20.0],
                    [0.0, 20.0],
                    [0.0, 0.0],
                ]);
                let outer = d.boundary("OUTER_BOUNDARY_CURVE", &[(round, true)]);
                let circle = d.circle([5.0, 10.0], 3.0);
                let parts = if halves {
                    let first = d.arc(circle, 0.0, PI);
                    let last = d.arc(circle, PI, TAU);
                    if up {
                        vec![(first, true), (last, true)]
                    } else {
                        vec![(last, false), (first, false)]
                    }
                } else {
                    vec![(circle, up)]
                };
                let hole = d.boundary("BOUNDARY_CURVE", &parts);
                // The hole first: the order says nothing.
                let of = d.area(&[hole, outer]);
                d.extruded(EXTRUDED, of, UP, 30.0)
            };
            holds(&row("a hole", records, 7, want, [5.0, 10.0, 15.0]));
        }
    }
}

/// A disc of radius 5 straight up is the cylinder, and at an angle one with leaning walls, whose
/// area is the length of the ellipse they show along the direction times the depth.
#[test]
fn a_disc() {
    let sin60 = sin(60.0f64.to_radians());
    let shown = TAU * 5.0 * round(|t| hypot(sin60 * sin(t), cos(t)));
    for (along, area, volume, at) in [
        (UP, 300.0 * PI, 750.0 * PI, [0.0, 0.0, 15.0]),
        (
            leaning(),
            shown * 30.0,
            750.0 * PI * sin60,
            [7.5, 0.0, 15.0 * sin60],
        ),
    ] {
        let records = move |mut d: Draft| {
            let circle = d.circle([0.0, 0.0], 5.0);
            let of = d.in_curve(circle);
            d.extruded(EXTRUDED, of, along, 30.0)
        };
        let want = [volume, 50.0 * PI + area];
        holds(&row("a disc", records, 3, want, at));
    }
}

/// Half a disc: an arc and the line that closes it.
#[test]
fn half_a_disc() {
    let records = |mut d: Draft| {
        let circle = d.circle([0.0, 0.0], 5.0);
        let (arc, line) = (d.arc(circle, 0.0, PI), d.side([-5.0, 0.0], [5.0, 0.0]));
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &[(arc, true), (line, true)]);
        let of = d.area(&[outer]);
        d.extruded(EXTRUDED, of, UP, 30.0)
    };
    let disc = 12.5 * PI;
    let want = [disc * 30.0, 2.0 * disc + (5.0 * PI + 10.0) * 30.0];
    let at = [0.0, 20.0 / (3.0 * PI), 15.0];
    holds(&row("half a disc", records, 4, want, at));
}

/// An ellipse of semi-axes 6 and 3.
#[test]
fn an_ellipse() {
    let records = |mut d: Draft| {
        let at = d.placement([0.0, 0.0]);
        let ellipse = d.add(&format!("ELLIPSE('',#{at},6.,3.)"));
        let of = d.in_curve(ellipse);
        d.extruded(EXTRUDED, of, UP, 30.0)
    };
    let length = TAU * round(|t| hypot(6.0 * sin(t), 3.0 * cos(t)));
    let want = [540.0 * PI, 36.0 * PI + length * 30.0];
    holds(&row("an ellipse", records, 3, want, [0.0, 0.0, 15.0]));
}

/// The parabola over the points (0, 0), (5, 10) and (10, 0), a B-spline, and its chord: two thirds
/// of the box 10 x 5.
#[test]
fn a_spline() {
    let records = |mut d: Draft| {
        let points = [[0.0, 0.0], [5.0, 10.0], [10.0, 0.0]].map(|p| d.point(p));
        let points = Draft::refs(&points);
        let spline = d.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({points}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),\
             .UNSPECIFIED.)"
        ));
        let line = d.side([10.0, 0.0], [0.0, 0.0]);
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &[(spline, true), (line, true)]);
        let of = d.area(&[outer]);
        d.extruded(EXTRUDED, of, UP, 3.0)
    };
    // y = 2x - x²/5, whose slope falls from 2 to -2: an arc is (s √(1+s²) + asinh s) / 2 in the
    // slope s, and 5/2 long in x for each of it.
    let length = 2.5 * (2.0 * 5.0f64.sqrt() + asinh(2.0));
    let flat = 100.0 / 3.0;
    let want = [flat * 3.0, 2.0 * flat + (10.0 + length) * 3.0];
    holds(&row("a spline", records, 4, want, [5.0, 2.0, 1.5]));
}

/// A face: the rectangle with the hole, by its edges, which run and are oriented either way; and
/// one by a polygon.
#[test]
fn a_face() {
    let plate = 200.0 - 9.0 * PI;
    let want = [plate * 30.0, 2.0 * plate + 60.0 * 30.0 + 6.0 * PI * 30.0];
    let at = [5.0, 10.0, 15.0];
    for kind in ["FACE_SURFACE", "ADVANCED_FACE"] {
        let records = move |mut d: Draft| {
            let corners = [[0.0, 0.0], [10.0, 0.0], [10.0, 20.0], [0.0, 20.0]];
            let vertices = corners.map(|c| d.vertex(c));
            let mut edges = Vec::new();
            for k in 0..4 {
                let (from, to) = (k, (k + 1) % 4);
                let up = k % 2 == 0;
                let ends = if up { [from, to] } else { [to, from] };
                // Its line runs round, so against the edge that does not.
                let line = d.line(corners[from], corners[to]);
                edges.push((d.edge(line, ends.map(|v| vertices[v]), up), up));
            }
            let outer = d.edge_loop(&edges);
            let circle = d.circle([5.0, 10.0], 3.0);
            let start = d.vertex([8.0, 10.0]);
            let rim = d.edge(circle, [start, start], true);
            let hole = d.edge_loop(&[(rim, false)]);
            let of = d.face(kind, &[outer, hole]);
            d.extruded("EXTRUDED_FACE_SOLID", of, UP, 30.0)
        };
        holds(&row(kind, records, 7, want, at));
    }
    let records = |mut d: Draft| {
        let corners = [[0.0, 0.0], [10.0, 0.0], [10.0, 20.0], [0.0, 20.0]].map(|c| d.point(c));
        let round = d.add(&format!("POLY_LOOP('',({}))", Draft::refs(&corners)));
        let of = d.face("FACE_SURFACE", &[round]);
        d.extruded("EXTRUDED_FACE_SOLID", of, UP, 30.0)
    };
    holds(&row("a polygon", records, 6, [6000.0, 2200.0], at));
}

/// The rectangle from 5 to 10 off the axis and 20 along it: a whole turn is a tube.
#[test]
fn a_whole_turn() {
    for kind in [REVOLVED, "REVOLVED_FACE_SOLID"] {
        let records = move |mut d: Draft| {
            let of = if kind == REVOLVED {
                d.rectangle(5.0, [5.0, 20.0])
            } else {
                let corners = [[5.0, 0.0], [10.0, 0.0], [10.0, 20.0], [5.0, 20.0]];
                let corners = corners.map(|c| d.point(c));
                let round = d.add(&format!("POLY_LOOP('',({}))", Draft::refs(&corners)));
                d.face("ADVANCED_FACE", &[round])
            };
            d.revolved(kind, of, Y, TAU)
        };
        let want = [1500.0 * PI, 750.0 * PI];
        holds(&row(kind, records, 4, want, [0.0, 10.0, 0.0]));
    }
}

/// A part of a turn, right-handed about the axis: from x towards -z about y, and the other way
/// about -y; from the other side of the axis likewise.
#[test]
fn a_part_of_a_turn() {
    for (angle, x, way) in [
        (FRAC_PI_2, 5.0, 1.0),
        (FRAC_PI_2, 5.0, -1.0),
        (FRAC_PI_2, -10.0, 1.0),
        (3.0 * FRAC_PI_2, 5.0, 1.0),
        (0.1, 5.0, 1.0),
    ] {
        let records = move |mut d: Draft| {
            let of = d.rectangle(x, [5.0, 20.0]);
            d.revolved(REVOLVED, of, ([0.0, 0.0], [0.0, way]), angle)
        };
        let part = angle / TAU;
        let want = [1500.0 * PI * part, 750.0 * PI * part + 200.0];
        // The first moment of the ring's sector, over its area.
        let moment = (1000.0 - 125.0) / 3.0 / (75.0 / 2.0 * angle) * x.signum();
        let at = [
            moment * sin(angle),
            10.0,
            -way * moment * (1.0 - cos(angle)),
        ];
        holds(&row("a part of a turn", records, 6, want, at));
    }
}

/// Areas that touch the axis or stay off it: a half disc is a ball, a triangle a cone, a disc a
/// ring.
#[test]
fn round_bodies() {
    let ball = |mut d: Draft| {
        let circle = d.circle([0.0, 0.0], 6.0);
        let arc = d.arc(circle, -FRAC_PI_2, FRAC_PI_2);
        let line = d.side([0.0, 6.0], [0.0, -6.0]);
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &[(arc, true), (line, true)]);
        let of = d.area(&[outer]);
        d.revolved(REVOLVED, of, Y, TAU)
    };
    let want = [288.0 * PI, 144.0 * PI];
    holds(&row("a ball", ball, 1, want, [0.0; 3]));
    let cone = |mut d: Draft| {
        let round = d.polyline(&[[0.0, 0.0], [5.0, 0.0], [0.0, 12.0], [0.0, 0.0]]);
        let of = d.in_curve(round);
        d.revolved(REVOLVED, of, Y, TAU)
    };
    let want = [100.0 * PI, 90.0 * PI];
    holds(&row("a cone", cone, 2, want, [0.0, 3.0, 0.0]));
    let ring = |mut d: Draft| {
        let circle = d.circle([10.0, 0.0], 2.0);
        let of = d.in_curve(circle);
        d.revolved(REVOLVED, of, Y, TAU)
    };
    let both = 80.0 * PI * PI;
    holds(&row("a ring", ring, 1, [both, both], [0.0; 3]));
}

/// An axis across the plane's own: the square 2 x 2 about (10, 0) round the line x = y, by the
/// theorems of Pappus.
#[test]
fn an_axis_across_the_plane() {
    let records = |mut d: Draft| {
        let round = d.polyline(&[
            [9.0, -1.0],
            [11.0, -1.0],
            [11.0, 1.0],
            [9.0, 1.0],
            [9.0, -1.0],
        ]);
        let of = d.in_curve(round);
        d.revolved(REVOLVED, of, ([3.0, 3.0], [2.0, 2.0]), TAU)
    };
    let way = TAU * 10.0 / 2.0f64.sqrt();
    let want = [way * 4.0, way * 8.0];
    holds(&row("across", records, 4, want, [5.0, 5.0, 0.0]));
}

/// The one body of `records` in a file whose angles are degrees of `degree` radians.
pub(super) fn in_degrees(records: &str, degree: &str) -> Brep {
    let text = part(Unit::Mm, "#40", &(PLAIN.records() + records));
    let mut got = read(&degrees(&text, degree));
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    assert!(got.read.skipped.is_empty(), "{:?}", got.read.skipped);
    got.built.remove(0).body
}

/// The file `text` with its angles in degrees, one of which is written as `degree`.
pub(super) fn degrees(text: &str, degree: &str) -> String {
    let units = format!(
        "#11=(CONVERSION_BASED_UNIT('DEGREE',#93)NAMED_UNIT(#94)PLANE_ANGLE_UNIT());
#93=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({degree}),#95);
#94=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
#95=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));"
    );
    let radians = "#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));";
    text.replace(radians, &units)
}

/// The angle is in the file's unit, and 360 of its degrees are a whole turn however the degree is
/// rounded: no slit and no caps.
#[test]
fn a_turn_in_degrees() {
    let turned = |angle: f64| {
        let mut d = Draft::new(PLAIN);
        let of = d.rectangle(5.0, [5.0, 20.0]);
        d.revolved(REVOLVED, of, Y, angle)
    };
    for degree in ["0.017453292519943295", "0.01745329252", "0.0174533"] {
        let whole = in_degrees(&turned(360.0), degree);
        assert_eq!(whole.faces().count(), 4, "{degree}");
        near(measure(&whole).volume, 1500.0 * PI, 1500.0 * PI, degree);
    }
    let quarter = in_degrees(&turned(90.0), "0.017453292519943295");
    assert_eq!(quarter.faces().count(), 6);
    near(
        measure(&quarter).volume,
        375.0 * PI,
        375.0 * PI,
        "a quarter",
    );
}

/// The ring 5 to 10 about y, `angle` round it, its axis' location `off` above the plane and its
/// direction leaning out of that by the sine `lean`.
fn beside_the_axis(off: f64, lean: f64, angle: f64) -> scx_step::Built {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(5.0, [5.0, 20.0]);
    let text = format!(
        "{}{}#900=CARTESIAN_POINT('',(0.,0.,{off:?}));
#901=DIRECTION('',(0.,1.,{lean:?}));
#902=AXIS1_PLACEMENT('',#900,#901);
#40={REVOLVED}('{NAME}',#{of},#902,{angle:?});",
        PLAIN.records(),
        d.text
    );
    let mut got = read(&part(Unit::Mm, "#40", &text));
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    assert!(got.read.skipped.is_empty(), "{:?}", got.read.skipped);
    got.built.remove(0)
}

/// An axis moved into the plane, and an angle made a whole turn, are said where they move the
/// solid by more than the document tells apart, with how far; a smaller one is not.
#[test]
fn what_is_corrected_is_said() {
    // The corner farthest from the axis' location is at (10, 20).
    let reach = 500.0f64.sqrt();
    for (off, lean, by) in [
        (0.0, 0.0, None),
        (1e-6, 0.0, None),
        (5e-4, 0.0, Some(1e-3)),
        (-5e-4, 0.0, Some(1e-3)),
        (0.0, 5e-7, Some(2.0 * 5e-7 * reach)),
        (5e-4, 5e-7, Some(1e-3 + 2.0 * 5e-7 * reach)),
    ] {
        let b = beside_the_axis(off, lean, FRAC_PI_2);
        // The axis kept is the file's, not the one in the plane.
        let Some(Solid::Revolved { axis, .. }) = b.source_solid.as_deref().map(|s| s.solid) else {
            panic!("{:?}", b.source_solid);
        };
        assert_eq!(axis.origin, [0.0, 0.0, off]);
        assert_eq!(axis.direction, Some([0.0, 1.0, lean]));
        near(measure(&b.body).volume, 375.0 * PI, 375.0 * PI, "a quarter");
        match (by, &b.notes[..]) {
            (None, []) => {}
            (Some(want), [Note::AxisIntoPlane { solid: 40, by }]) => {
                near(*by, want, 1e-3, "moved by");
            }
            (_, notes) => panic!("{off}, {lean}: {notes:?}"),
        }
    }
    for (short, said) in [(0.0, false), (1e-7, false), (5e-6, true), (-5e-6, true)] {
        let b = beside_the_axis(0.0, 0.0, TAU - short);
        near(measure(&b.body).volume, 1500.0 * PI, 1500.0 * PI, "whole");
        assert_eq!(b.body.faces().count(), 4);
        // The turn kept is the one built, beside the file's.
        let Some(Solid::Revolved { angle, written, .. }) =
            b.source_solid.as_deref().map(|s| s.solid)
        else {
            panic!("{:?}", b.source_solid);
        };
        assert_eq!((angle, written), (TAU, TAU - short));
        match &b.notes[..] {
            [] => assert!(!said, "{short}"),
            [
                Note::TurnClosed {
                    solid: 40,
                    written,
                    by,
                },
            ] => {
                assert!(said, "{short}");
                assert_eq!(*written, TAU - short);
                near(*by, 10.0 * short.abs(), 1e-4, "slit");
            }
            notes => panic!("{short}: {notes:?}"),
        }
    }
}

/// The body of the polygon `corners` of `place` turned about y by `angle`.
fn turned_polygon(place: Place, unit: Unit, corners: &[[f64; 2]], angle: f64) -> Import {
    let mut d = Draft::new(place);
    let mut round = corners.to_vec();
    round.push(corners[0]);
    let curve = d.polyline(&round);
    let of = d.in_curve(curve);
    let text = place.records() + &d.revolved(REVOLVED, of, Y, angle);
    read(&part(unit, "#40", &text))
}

/// An area that meets its axis at a corner alone is two cones that meet at one point: built as the
/// file has it, and said, with where. Neither where a side lies on the axis, nor for a part of a
/// turn, nor of an area a corner of which is a little off the axis: that is a ring.
#[test]
fn an_area_turned_about_its_corner() {
    let pinched = [[0.0, 0.0], [5.0, -3.0], [5.0, 3.0]];
    for (place, unit) in [(PLAIN, Unit::Mm), (TURNED, Unit::Mm), (TURNED, Unit::Inch)] {
        let got = turned_polygon(place, unit, &pinched, TAU);
        let [b] = &got.built[..] else {
            panic!("{:?}", got.unbuilt);
        };
        // Pappus: an area of 15, its centroid 10 / 3 from the axis.
        let volume = 100.0 * PI * powi(unit.mm(), 3);
        near(measure(&b.body).volume, volume, volume, "two cones");
        let [Note::PinchedOnAxis { solid: 40, at }] = b.notes[..] else {
            panic!("{:?}", b.notes);
        };
        let [x, y, z] = place.at.map(|c| c * unit.mm());
        assert!((at - Point3::new(x, y, z)).length() < 1e-9, "{at:?}");
        let [Finding::VertexNotManifold { pieces: 2, .. }] = b.findings.list[..] else {
            panic!("{:?}", b.findings.list);
        };
    }
    let beside = [[0.0, 0.0], [5.0, 0.0], [0.0, 3.0]];
    for (corners, angle, volume) in [(beside, TAU, 25.0 * PI), (pinched, FRAC_PI_2, 25.0 * PI)] {
        let got = turned_polygon(PLAIN, Unit::Mm, &corners, angle);
        let [b] = &got.built[..] else {
            panic!("{:?}", got.unbuilt);
        };
        near(measure(&b.body).volume, volume, volume, "no pinch");
        assert!(b.notes.is_empty(), "{:?}", b.notes);
        assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    }
    // At two corners: said of each.
    let twice = [
        [0.0, 0.0],
        [5.0, -1.0],
        [5.0, 11.0],
        [0.0, 10.0],
        [3.0, 5.0],
    ];
    let got = turned_polygon(PLAIN, Unit::Mm, &twice, TAU);
    let [b] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    let volume = 760.0 / 3.0 * PI;
    near(measure(&b.body).volume, volume, volume, "round a hollow");
    let mut heights = b.notes.iter().map(|n| match n {
        Note::PinchedOnAxis { solid: 40, at } => at.y,
        n => panic!("{n:?}"),
    });
    let mut heights = [heights.next(), heights.next(), heights.next()];
    heights.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(heights, [None, Some(0.0), Some(10.0)]);
    assert_eq!(b.findings.list.len(), 2, "{:?}", b.findings.list);
    let off = [[1e-7, 0.0], [5.0, -3.0], [5.0, 3.0]];
    let got = turned_polygon(PLAIN, Unit::Mm, &off, TAU);
    assert!(got.built.is_empty());
    assert_eq!(got.unbuilt[0].why.name(), "step_ring_closes");
}

/// A disc that touches its axis is a ring with no hole, drawn whole or in two arcs: said as well.
#[test]
fn a_disc_that_touches_its_axis() {
    for whole in [true, false] {
        let mut d = Draft::new(TURNED);
        let circle = d.circle([5.0, 2.0], 5.0);
        let parts = if whole {
            vec![(circle, true)]
        } else {
            let half = [(0.5 * PI, 1.5 * PI), (1.5 * PI, 2.5 * PI)];
            half.map(|(a, b)| (d.arc(circle, a, b), true)).to_vec()
        };
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &parts);
        let of = d.area(&[outer]);
        let text = TURNED.records() + &d.revolved(REVOLVED, of, Y, TAU);
        let got = read(&part(Unit::Mm, "#40", &text));
        let [b] = &got.built[..] else {
            panic!("{:?}", got.unbuilt);
        };
        let volume = 250.0 * PI * PI;
        near(measure(&b.body).volume, volume, volume, "a horn torus");
        let [Note::PinchedOnAxis { solid: 40, at }] = b.notes[..] else {
            panic!("{whole}: {:?}", b.notes);
        };
        let [x, y, z] = TURNED.point([0.0, 2.0, 0.0]);
        assert!((at - Point3::new(x, y, z)).length() < 1e-9, "{at:?}");
    }
}

/// Whether an area meets its axis is the same wherever the part stands: far off its plane, along the
/// axis, across it and turned, a corner on the axis is a point where two cones meet, and one 1e-7 or
/// 5e-6 beside it, to either side, is not.
#[test]
fn a_corner_beside_its_axis_anywhere() {
    let corners = |x: f64| [[x, 0.0], [5.0, -3.0], [5.0, 3.0]];
    let mut places = vec![PLAIN, TURNED];
    for far in [1e3, 131_072.0, 16_777_216.0] {
        places.push(Place {
            at: [0.0, 0.0, far],
            ..PLAIN
        });
        places.push(Place {
            at: [0.0, far, 0.0],
            ..PLAIN
        });
        places.push(Place {
            at: [far, 0.0, 0.0],
            ..PLAIN
        });
    }
    places.push(Place {
        at: [131_072.0, 1e3, 7.0],
        ..TURNED
    });
    for place in places {
        let got = turned_polygon(place, Unit::Mm, &corners(0.0), TAU);
        let [b] = &got.built[..] else {
            panic!("{place:?}: {:?}", got.unbuilt);
        };
        assert!(
            matches!(b.notes[..], [Note::PinchedOnAxis { solid: 40, .. }]),
            "{place:?}: {:?}",
            b.notes
        );
        for beside in [1e-7, 5e-6, -1e-7] {
            let got = turned_polygon(place, Unit::Mm, &corners(beside), TAU);
            assert!(got.built.is_empty(), "{place:?}, {beside}");
            let BuildError::RingCloses { hole, .. } = got.unbuilt[0].why else {
                panic!("{place:?}, {beside}: {:?}", got.unbuilt[0].why);
            };
            match hole {
                // At 16777216 the file's number is kept to 4e-9.
                Some(hole) => assert!((hole - beside).abs() < 5e-9, "{place:?}: {hole}"),
                None => assert!(beside < 0.0, "{place:?}, {beside}"),
            }
        }
    }
}

/// What the solid #40 of `text` is: built and said to touch itself, or refused with its hole (mm).
fn touch(text: &str) -> Result<(), Option<f64>> {
    let got = read(text);
    if let [b] = &got.built[..] {
        let notes = &b.notes[..];
        assert!(
            matches!(notes, [Note::PinchedOnAxis { solid: 40, .. }]),
            "{notes:?}"
        );
        return Ok(());
    }
    match got.unbuilt[0].why {
        BuildError::RingCloses { hole, .. } => Err(hole),
        ref why => panic!("{why}"),
    }
}

/// The area `of` of `d` turned whole about y, alone in a file.
fn turned_whole(place: Place, unit: Unit, d: Draft, of: u64) -> String {
    part(
        unit,
        "#40",
        &(place.records() + &d.revolved(REVOLVED, of, Y, TAU)),
    )
}

/// The same outline by sides trimmed at points, by a polyline and, a disc, by its circle, each `gap`
/// beside its axis.
fn outlines(place: Place, unit: Unit, gap: f64) -> [String; 3] {
    let corners = [[gap, 0.0], [4.0 + gap, -3.0], [4.0 + gap, 3.0]];
    let mut d = Draft::new(place);
    let sides = [0, 1, 2].map(|k| (d.side(corners[k], corners[(k + 1) % 3]), true));
    let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
    let of = d.area(&[outer]);
    let trimmed = turned_whole(place, unit, d, of);
    let mut d = Draft::new(place);
    let curve = d.polyline(&[corners[0], corners[1], corners[2], corners[0]]);
    let of = d.in_curve(curve);
    let polyline = turned_whole(place, unit, d, of);
    let mut d = Draft::new(place);
    let curve = d.circle([10.0, 7.0], 10.0 - gap);
    let of = d.in_curve(curve);
    [trimmed, polyline, turned_whole(place, unit, d, of)]
}

/// A hole is one wherever the part stands and however its outline is written, down to a few of the
/// last digits of its numbers; and none is a touch while those digits are fine enough to say so.
#[test]
fn one_answer_for_one_outline() {
    const FAR: f64 = 16_777_216.0;
    let all = [true; 3];
    let none = [false; 3];
    let straight = |at| Place { at, ..PLAIN };
    let turned = |at| Place { at, ..TURNED };
    // With what of the three is known to touch its axis where it does.
    for (place, unit, known) in [
        (PLAIN, Unit::Mm, all),
        (straight([0.0, 0.0, FAR]), Unit::Mm, all),
        (straight([0.0, FAR, 0.0]), Unit::Mm, all),
        (straight([FAR, 0.0, 0.0]), Unit::Mm, all),
        (TURNED, Unit::Mm, all),
        (turned([1e3, 700.0, 400.0]), Unit::Mm, all),
        // The corner is the axis's own point there; farther out the sides trimmed at it are not known
        // to be through it, their other numbers being rounded by more.
        (turned([1e5, 7e4, 4e4]), Unit::Mm, [true, true, false]),
        (turned([FAR, 0.0, 0.0]), Unit::Mm, [false, true, false]),
        (PLAIN, Unit::Inch, all),
        (straight([0.0, 0.0, FAR]), Unit::Inch, all),
        (straight([0.0, FAR, 0.0]), Unit::Inch, [false, true, true]),
        (straight([FAR, 0.0, 0.0]), Unit::Inch, none),
        (TURNED, Unit::Inch, all),
        (turned([4e3, 2.8e3, 1.6e3]), Unit::Inch, none),
    ] {
        for (text, known) in outlines(place, unit, 0.0).iter().zip(known) {
            let want = if known { Ok(()) } else { Err(None) };
            assert_eq!(touch(text), want, "{place:?}, {unit:?}");
        }
        for gap in [powi(2.0, -27), powi(2.0, -26), 1e-7] {
            let size = gap * unit.mm();
            for (k, text) in outlines(place, unit, gap).iter().enumerate() {
                let Err(Some(hole)) = touch(text) else {
                    panic!("{place:?}, {unit:?}, {gap:e}: {k}");
                };
                assert!((hole - size).abs() < 0.2 * size, "{k}: {hole:e}");
            }
        }
    }
}

/// Two sides whose ends are written apart by less than the zone are joined, as ever. Their corner is a
/// touch where both ends are on the axis; with one beside it, to either side and however near, the file
/// says both, and it is refused.
#[test]
fn ends_written_apart() {
    let corner = |first: [f64; 2], last: [f64; 2]| {
        let mut d = Draft::new(PLAIN);
        let (low, high) = ([5.0, -3.0], [5.0, 3.0]);
        let sides = [(first, low), (low, high), (high, last)];
        let sides = sides.map(|(a, b)| (d.side(a, b), true));
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
        let of = d.area(&[outer]);
        turned_whole(PLAIN, Unit::Mm, d, of)
    };
    let on = [0.0, 0.0];
    assert_eq!(touch(&corner(on, on)), Ok(()));
    assert_eq!(touch(&corner(on, [0.0, 1e-7])), Ok(()));
    assert_eq!(touch(&corner(on, [1e-7, 0.0])), Err(Some(1e-7)));
    assert_eq!(touch(&corner([1e-7, 0.0], on)), Err(Some(1e-7)));
    assert_eq!(touch(&corner(on, [-1e-7, 0.0])), Err(None));
    assert_eq!(touch(&corner([-1e-7, 0.0], on)), Err(None));
    let least = powi(2.0, -60);
    assert_eq!(touch(&corner(on, [least, 0.0])), Err(Some(least)));
    assert_eq!(touch(&corner(on, [-least, 0.0])), Err(None));
    assert_eq!(touch(&corner([1e-7, 0.0], [1e-7, 1e-7])), Err(Some(1e-7)));
    let open = read(&corner(on, [0.0, 1e-4]));
    assert_eq!(open.unbuilt[0].why.name(), "curve_regions_open");
}

/// Sides that are written to end on their axis, and whose lines pass beside it, are no witness of a
/// touch wherever the part stands, by the points alone or with the parameters beside them. Those whose
/// lines are where the points are touch it everywhere.
#[test]
fn an_end_beside_its_line() {
    const FAR: f64 = 16_777_216.0;
    let beside = |place: Place, gap: f64, numbered: bool| {
        let mut d = Draft::new(place);
        let (on, wide) = ([0.0, 0.0], if numbered { 4.0 } else { 5.0 });
        let (low, high) = ([wide, -3.0], [wide, 3.0]);
        let mut side = |a: [f64; 2], b: [f64; 2], long: f64| {
            let line = d.line([a[0] + gap, a[1]], [b[0] + gap, b[1]]);
            let [a, b] = [d.point(a), d.point(b)];
            let trims = if numbered {
                format!(
                    "(PARAMETER_VALUE(0.),#{a}),(PARAMETER_VALUE({long:?}),#{b}),.T.,.PARAMETER."
                )
            } else {
                format!("(#{a}),(#{b}),.T.,.CARTESIAN.")
            };
            d.add(&format!("TRIMMED_CURVE('',#{line},{trims})"))
        };
        let sides = [(on, low, 5.0), (low, high, 6.0), (high, on, 5.0)];
        let sides = sides.map(|(a, b, long)| (side(a, b, long), true));
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
        let of = d.area(&[outer]);
        touch(&turned_whole(place, Unit::Mm, d, of))
    };
    let (small, step) = (powi(2.0, -28), powi(2.0, -27));
    for (at, gaps) in [
        ([0.0; 3], &[small, step, 1e-7][..]),
        ([0.0, 0.0, FAR], &[small, step, 1e-7]),
        ([0.0, FAR, 0.0], &[small, step, 1e-7]),
        ([0.0, 16.0 * FAR, 0.0], &[small, step, 1e-7]),
        // The least that the numbers there are apart by, and twice that.
        ([FAR, 0.0, 0.0], &[small, step, 1e-7]),
        ([16.0 * FAR, 0.0, 0.0], &[powi(2.0, -24), 1e-7]),
    ] {
        let place = Place { at, ..PLAIN };
        for numbered in [false, true] {
            let what = format!("{at:?}, {numbered}");
            assert_eq!(beside(place, 0.0, numbered), Ok(()), "{what}");
            for gap in gaps {
                assert_eq!(beside(place, *gap, numbered), Err(None), "{what}, {gap:e}");
            }
        }
    }
}

/// An arc that ends where it is nearest its axis is not known to have that point: the side it is joined to
/// says whether they touch, and does not where the arc's own numbers have a hole.
#[test]
fn an_arc_that_ends_at_its_axis() {
    let area = |radius: f64, written: bool| {
        let mut d = Draft::new(PLAIN);
        let circle = d.circle([10.0, 7.0], radius);
        let arc = d.arc(circle, 0.5 * PI, PI);
        let (on, low, high) = ([0.0, 7.0], [10.0, -3.0], [10.0, 7.0 + radius]);
        let down = if written {
            d.side(on, low)
        } else {
            let line = d.line(on, low);
            let long = 10.0 * 2.0f64.sqrt();
            let trims = format!("(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({long:?}))");
            d.add(&format!(
                "TRIMMED_CURVE('',#{line},{trims},.T.,.PARAMETER.)"
            ))
        };
        let up = d.side(low, high);
        let sides = [(arc, true), (down, true), (up, true)];
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
        let of = d.area(&[outer]);
        touch(&turned_whole(PLAIN, Unit::Mm, d, of))
    };
    assert_eq!(area(10.0, true), Ok(()));
    assert_eq!(area(10.0, false), Err(None));
    let Err(Some(hole)) = area(10.0 - 1e-7, true) else {
        panic!("a touch");
    };
    assert!((hole - 1e-7).abs() < 1e-13, "{hole:e}");
}

/// What is computed proves nothing: the corner of sides trimmed by their parameters alone, and that of a
/// polyline that a replica moves to the axis.
#[test]
fn a_computed_corner_is_no_witness() {
    let mut d = Draft::new(PLAIN);
    let corners = [[0.0, 0.0], [5.0, -3.0], [5.0, 3.0]];
    let sides = [0, 1, 2].map(|k| {
        let (a, b): ([f64; 2], [f64; 2]) = (corners[k], corners[(k + 1) % 3]);
        let line = d.line(a, b);
        let long = hypot(b[0] - a[0], b[1] - a[1]);
        let trims = format!("(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({long:?}))");
        let side = format!("TRIMMED_CURVE('',#{line},{trims},.T.,.PARAMETER.)");
        (d.add(&side), true)
    });
    let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
    let of = d.area(&[outer]);
    assert_eq!(touch(&turned_whole(PLAIN, Unit::Mm, d, of)), Err(None));

    let mut d = Draft::new(PLAIN);
    let away = [[-7.0, 0.0], [-2.0, -3.0], [-2.0, 3.0], [-7.0, 0.0]];
    let (parent, to) = (d.polyline(&away), d.point([7.0, 0.0]));
    let by = format!("CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#{to},1.,$)");
    let by = d.add(&by);
    let moved = d.add(&format!("CURVE_REPLICA('',#{parent},#{by})"));
    let of = d.in_curve(moved);
    assert_eq!(touch(&turned_whole(PLAIN, Unit::Mm, d, of)), Err(None));
}

/// A circle drawn as a rational spline that touches the axis: at a point the file gives it is said
/// to, and where it does so between two of them, and nothing the file has is known to be on the
/// axis, it is refused.
#[test]
fn a_spline_that_touches_its_axis() {
    for (turned, known) in [(0.0, true), (0.25 * PI, false)] {
        let mut d = Draft::new(PLAIN);
        let points: Vec<u64> = (0..9)
            .map(|k| {
                let (a, r) = (
                    turned + 0.25 * PI * f64::from(k % 8),
                    if k % 2 == 0 { 5.0 } else { 5.0 * 2.0f64.sqrt() },
                );
                // The third quarter point is on the axis as it is written, not as it is rounded.
                let x = if known && k == 4 {
                    0.0
                } else {
                    5.0 + r * cos(a)
                };
                d.point([x, 2.0 + r * sin(a)])
            })
            .collect();
        let refs = Draft::refs(&points);
        let w = 0.5f64.sqrt();
        let curve = d.add(&format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({refs}),.UNSPECIFIED.,.T.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()\
             RATIONAL_B_SPLINE_CURVE((1.,{w:?},1.,{w:?},1.,{w:?},1.,{w:?},1.))\
             REPRESENTATION_ITEM(''))"
        ));
        let of = d.in_curve(curve);
        let text = PLAIN.records() + &d.revolved(REVOLVED, of, Y, TAU);
        let got = read(&part(Unit::Mm, "#40", &text));
        if known {
            assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
            let notes = &got.built[0].notes[..];
            assert!(
                matches!(notes, [Note::PinchedOnAxis { solid: 40, .. }]),
                "{notes:?}"
            );
        } else {
            let why = &got.unbuilt[0].why;
            assert!(
                matches!(why, BuildError::RingCloses { hole: None, .. }),
                "{why:?}"
            );
        }
    }
}

/// How far an area reaches is asked of its curves, not of the box they are in. An axis that leans
/// out of the plane by 5e-7 is 0.00075 mm off it at the arc of a quarter disc of radius 1500 about
/// its point, which is near enough; the corner of the disc's box is 2121 mm away and no part of
/// it. A disc of radius 2100 is too large.
#[test]
fn an_area_reaches_as_far_as_its_curves() {
    let quarter = |radius: f64| {
        let mut d = Draft::new(PLAIN);
        let circle = d.circle([0.0, 0.0], radius);
        let arc = d.arc(circle, 0.0, FRAC_PI_2);
        let sides = d.polyline(&[[0.0, radius], [0.0, 0.0], [radius, 0.0]]);
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &[(arc, true), (sides, true)]);
        let of = d.area(&[outer]);
        let text = format!(
            "{}{}#901=DIRECTION('',(0.,1.,5.E-7));
#902=AXIS1_PLACEMENT('',#32,#901);
#40={REVOLVED}('{NAME}',#{of},#902,{TAU:?});",
            PLAIN.records(),
            d.text
        );
        read(&part(Unit::Mm, "#40", &text))
    };
    let got = quarter(1500.0);
    let [half] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert!(half.findings.list.is_empty(), "{:?}", half.findings.list);
    let volume = 2.0 / 3.0 * PI * 1500.0 * 1500.0 * 1500.0;
    near(measure(&half.body).volume, volume, volume, "half a ball");
    let [Note::AxisIntoPlane { solid: 40, by }] = half.notes[..] else {
        panic!("{:?}", half.notes);
    };
    // Twice what the axis is off by, and no more than a thousandth above that.
    assert!((1.499_999e-3..=1.502e-3).contains(&by), "{by}");
    let got = quarter(2100.0);
    let [none] = &got.unbuilt[..] else {
        panic!("{} built", got.built.len());
    };
    assert_eq!(none.why.name(), "solid_axis");
}

/// The sides of an area may stand in any order and run either way, however many there are: they
/// are one loop. Loops are no fewer for that, nor for one point that all of them are through.
#[test]
fn sides_in_no_order() {
    let at = |r: f64, turn: f64| [r * cos(TAU * turn), r * sin(TAU * turn)];
    // Side `k` of `count`, 701 after the one before it, which is prime to both counts.
    let area = |count: usize, side: &dyn Fn(usize) -> [[f64; 2]; 2]| {
        let mut d = Draft::new(PLAIN);
        let sides = (0..count).map(|k| k * 701 % count);
        let sides: Vec<_> = sides.map(|k| (d.polyline(&side(k)), k % 3 != 0)).collect();
        let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
        let of = d.area(&[outer]);
        let text = PLAIN.records() + &d.extruded(EXTRUDED, of, UP, 3.0);
        read(&part(Unit::Mm, "#40", &text))
    };
    // A star, its corners 100 and 99 from the middle in turn.
    const SIDES: usize = 2_004;
    let corner = |k: usize| {
        let r = if k.is_multiple_of(2) { 100.0 } else { 99.0 };
        at(r, (k % SIDES) as f64 / SIDES as f64)
    };
    let got = area(SIDES, &|k| [corner(k), corner(k + 1)]);
    let [star] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert!(star.findings.list.is_empty(), "{:?}", star.findings.list);
    assert_eq!(star.body.faces().count(), SIDES + 2);
    let volume = 3.0 * SIDES as f64 / 2.0 * 100.0 * 99.0 * sin(TAU / SIDES as f64);
    near(measure(&star.body).volume, volume, volume, "a star");
    // Triangles that all have a corner in the middle.
    const LEAVES: usize = 2_001;
    let got = area(3 * LEAVES, &|k| {
        let corner = |of: usize| match of % 3 {
            0 => [0.0, 0.0],
            of => at(100.0, ((k / 3) as f64 + 0.25 * of as f64) / LEAVES as f64),
        };
        [corner(k), corner(k + 1)]
    });
    let [none] = &got.unbuilt[..] else {
        panic!("{} built", got.built.len());
    };
    assert_eq!(none.why.name(), "too_many_items");
}

/// The curves round an area are made on one budget with all the rest of the solid: where it ends at
/// one of them depends on how far it reaches.
#[test]
fn curves_on_one_budget() {
    let mut d = Draft::new(PLAIN);
    let mut arches = Vec::new();
    for k in 0..4 {
        let x = 10.0 * f64::from(k);
        let points = [[x, 0.0], [x + 5.0, 10.0], [x + 10.0, 0.0]].map(|p| d.point(p));
        let [from, _, to] = points;
        let spline = d.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            Draft::refs(&points)
        ));
        let arch = d.add(&format!(
            "TRIMMED_CURVE('',#{spline},(#{from}),(#{to}),.T.,.CARTESIAN.)"
        ));
        arches.push(arch);
    }
    let base = d.polyline(&[[40.0, 0.0], [40.0, -5.0], [0.0, -5.0], [0.0, 0.0]]);
    let mut round: Vec<_> = arches.iter().map(|a| (*a, true)).collect();
    round.push((base, true));
    let outer = d.boundary("OUTER_BOUNDARY_CURVE", &round);
    let of = d.area(&[outer]);
    let text = PLAIN.records() + &d.extruded(EXTRUDED, of, UP, 3.0);
    let ex = exchange(&part(Unit::Mm, "#40", &text));
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let build = |budget: u64| {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(budget);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_step::build(&ex, &read.bodies[0], &mut cx)
    };
    let (mut budget, mut ended) = (1, BTreeSet::new());
    let built = loop {
        match build(budget) {
            Ok(built) => break built,
            Err(why) => {
                assert_eq!(why.kind(), ErrorKind::Exhausted, "{budget}: {why}");
                if let BuildError::Geometry { entity, .. } = why {
                    assert!(arches.contains(&entity), "{budget}: #{entity}");
                    ended.insert(entity);
                }
                budget *= 2;
            }
        }
    };
    let volume = 3.0 * (4.0 * 100.0 / 3.0 + 200.0);
    near(measure(&built.body).volume, volume, volume, "arches");
    // On a budget for each curve, none but the first would end it.
    assert!(ended.len() > 1, "{ended:?}");
}
