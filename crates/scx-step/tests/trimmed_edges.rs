// Written for solidcorex. Apache-2.0.
//! Row PF9324: an `EDGE_CURVE` on a `TRIMMED_CURVE`. ISO 10303-42: `sense_agreement` says
//! whether the trimmed curve runs as its basis or against it, and `same_sense` whether the edge
//! runs as its curve, so on a closed basis the two together say which arc between the vertices
//! the edge is. Every file here is made from plain values: a prism over the piece an arc of a
//! closed curve and its chord cut off, whose volume and whose arc's middle tell the two arcs
//! apart, and a whole cylinder.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use core::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::{Built, Note, ReadOptions, build_body, read};

const HEIGHT: f64 = 3.0;

/// The closed curve under the trims, in the plane at a height.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Basis {
    /// Radius 2 about the origin.
    Circle,
    /// Half axes 3 and 1.5.
    Ellipse,
    /// Four quadratic arcs, each from the middle of a side of the square of side 4 to the
    /// next's round the corner between them, from (2, 0) on, one unit of parameter each.
    Spline,
}

impl Basis {
    /// The point at the file's parameter (radians on the conics).
    fn at(self, t: f64) -> [f64; 2] {
        match self {
            Self::Circle => [2.0 * cos(t), 2.0 * sin(t)],
            Self::Ellipse => [3.0 * cos(t), 1.5 * sin(t)],
            Self::Spline => {
                let t = t.rem_euclid(4.0);
                let k = t.floor();
                let u = t - k;
                let [x, y] = [2.0 * (1.0 - u * u), 2.0 * (1.0 - (1.0 - u) * (1.0 - u))];
                match k as u8 {
                    0 => [x, y],
                    1 => [-y, x],
                    2 => [-x, -y],
                    _ => [y, -x],
                }
            }
        }
    }

    /// The area between the arc up the parameter from `from` to `to` and its chord.
    fn cut_off(self, from: f64, to: f64) -> f64 {
        match self {
            Self::Circle => 2.0 * (to - from - sin(to - from)),
            Self::Ellipse => 2.25 * (to - from - sin(to - from)),
            // A quadratic arc cuts two thirds of its control triangle (area 2) off; the rest is
            // the polygon of the whole arcs' ends.
            Self::Spline => {
                let ends: Vec<[f64; 2]> = (0..=(to - from) as u8)
                    .map(|k| self.at(from + f64::from(k)))
                    .collect();
                let polygon: f64 = (0..ends.len())
                    .map(|i| {
                        let ([a, b], [c, d]) = (ends[i], ends[(i + 1) % ends.len()]);
                        0.5 * (a * d - b * c)
                    })
                    .sum();
                (to - from) * 4.0 / 3.0 + polygon
            }
        }
    }
}

/// How the arcs' `EDGE_CURVE`s are written.
#[derive(Clone, Copy, Debug)]
struct Written {
    basis: Basis,
    /// The arc, up the basis's parameter.
    arc: [f64; 2],
    /// `sense_agreement` of the trimmed curve the edge names.
    sense: bool,
    /// The edge's `same_sense`.
    same: bool,
    ends: Ends,
    around: Around,
    degrees: bool,
}

/// How a trim is given.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Ends {
    Parameters,
    Points,
    Both,
}

/// What stands between the edge and its trimmed curve, or between that and the basis.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Around {
    Nothing,
    /// The trimmed curve is the 3-D curve of a `SURFACE_CURVE`.
    SurfaceCurve,
    /// Its basis is a `SURFACE_CURVE` on the closed curve.
    OnSurfaceCurve,
    /// It is the parent of a `CURVE_REPLICA` in the same place.
    Replica,
    /// It is the parent of a `CURVE_REPLICA`, drawn [`away`], and the round face is on the
    /// extrusion of such a replica.
    ReplicaFromAway,
    /// Its basis is a `CURVE_REPLICA` of the closed curve drawn [`away`].
    OnReplica,
    /// Its basis is another `TRIMMED_CURVE` of this sense, a little longer at both ends.
    Trimmed(bool),
}

/// Where a point is on the parent of a replica that turns a quarter about z, doubles and moves
/// by (7, -4, 5).
fn away([x, y, z]: [f64; 3]) -> [f64; 3] {
    [0.5 * (y + 4.0), -0.5 * (x - 7.0), 0.5 * (z - 5.0)]
}

/// A STEP file as it is written.
struct File {
    text: String,
    next: u32,
    /// Whether points, directions and radii are now written [`away`].
    away: bool,
}

fn flag(b: bool) -> &'static str {
    if b { ".T." } else { ".F." }
}

impl File {
    fn new(degrees: bool) -> Self {
        let mut f = Self {
            text: String::new(),
            next: 1,
            away: false,
        };
        let mm = f.put("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let radian = "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))";
        let mut angle = f.put(radian);
        if degrees {
            let one = f.put(&format!(
                "PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({:?}),#{angle})",
                PI / 180.0
            ));
            let none = f.put("DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.)");
            angle = f.put(&format!(
                "(CONVERSION_BASED_UNIT('DEGREE',#{one})NAMED_UNIT(#{none})PLANE_ANGLE_UNIT())"
            ));
        }
        let solid = f.put("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
        let near = f.put(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{mm},'distance_accuracy_value','')"
        ));
        let context = f.put(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
             GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{near}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{angle},#{solid}))REPRESENTATION_CONTEXT('',''))"
        ));
        assert_eq!(f.next, context + 1);
        f
    }

    fn put(&mut self, record: &str) -> u32 {
        let id = self.next;
        self.next += 1;
        writeln!(self.text, "#{id}={record};").unwrap();
        id
    }

    fn point(&mut self, [x, y]: [f64; 2], z: f64) -> u32 {
        let [x, y, z] = if self.away {
            away([x, y, z])
        } else {
            [x, y, z]
        };
        self.put(&format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    fn direction(&mut self, x: f64, y: f64, z: f64) -> u32 {
        let (x, y) = if self.away { (y, -x) } else { (x, y) };
        self.put(&format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    fn placement(&mut self, at: [f64; 2], z: f64, axis: [f64; 3], x: [f64; 3]) -> u32 {
        let p = self.point(at, z);
        let a = self.direction(axis[0], axis[1], axis[2]);
        let x = self.direction(x[0], x[1], x[2]);
        self.put(&format!("AXIS2_PLACEMENT_3D('',#{p},#{a},#{x})"))
    }

    fn level(&mut self, z: f64) -> u32 {
        self.placement([0.0, 0.0], z, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
    }

    fn line(&mut self, from: Point3, way: Vec3) -> u32 {
        let p = self.point([from.x, from.y], from.z);
        let d = self.direction(way.x, way.y, way.z);
        let v = self.put(&format!("VECTOR('',#{d},1.)"));
        self.put(&format!("LINE('',#{p},#{v})"))
    }

    /// The `CURVE_REPLICA` of `curve`, which was written [`away`] or, without, in its place.
    fn replica(&mut self, curve: u32, from_away: bool) -> u32 {
        self.away = false;
        let (at, x, scale) = if from_away {
            let x = self.direction(0.0, 1.0, 0.0);
            (self.point([7.0, -4.0], 5.0), format!("#{x}"), 2.0)
        } else {
            (self.point([0.0, 0.0], 0.0), "$".to_owned(), 1.0)
        };
        let map = self.put(&format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',{x},$,#{at},{scale:?},$)"
        ));
        self.put(&format!("CURVE_REPLICA('',#{curve},#{map})"))
    }

    fn basis(&mut self, basis: Basis, z: f64) -> u32 {
        let size = if self.away { 0.5 } else { 1.0 };
        match basis {
            Basis::Circle => {
                let a = self.level(z);
                self.put(&format!("CIRCLE('',#{a},{:?})", 2.0 * size))
            }
            Basis::Ellipse => {
                let a = self.level(z);
                self.put(&format!(
                    "ELLIPSE('',#{a},{:?},{:?})",
                    3.0 * size,
                    1.5 * size
                ))
            }
            Basis::Spline => {
                let round = [
                    [2.0, 0.0],
                    [2.0, 2.0],
                    [0.0, 2.0],
                    [-2.0, 2.0],
                    [-2.0, 0.0],
                    [-2.0, -2.0],
                    [0.0, -2.0],
                    [2.0, -2.0],
                    [2.0, 0.0],
                ];
                let ps: Vec<String> = round
                    .iter()
                    .map(|&p| format!("#{}", self.point(p, z)))
                    .collect();
                self.put(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.T.,.F.,(3,2,2,2,3),\
                     (0.,1.,2.,3.,4.),.UNSPECIFIED.)",
                    ps.join(",")
                ))
            }
        }
    }

    fn vertex(&mut self, p: [f64; 2], z: f64) -> u32 {
        let p = self.point(p, z);
        self.put(&format!("VERTEX_POINT('',#{p})"))
    }

    /// One trim: the parameter `t` of `w`'s basis, the point there, or both.
    fn trim(&mut self, w: &Written, t: f64, z: f64) -> String {
        let angle = w.degrees && w.basis != Basis::Spline;
        let t_written = if angle { t.to_degrees() } else { t };
        let number = format!("PARAMETER_VALUE({t_written:?})");
        if w.ends == Ends::Parameters {
            return format!("({number})");
        }
        let p = self.point(w.basis.at(t), z);
        if w.ends == Ends::Points {
            format!("(#{p})")
        } else {
            format!("(#{p},{number})")
        }
    }

    /// The curve of the arc `w.arc` at height `z`, and whether the curve runs up the basis's
    /// parameter.
    fn arc(&mut self, w: &Written, z: f64) -> (u32, bool) {
        self.away = matches!(w.around, Around::ReplicaFromAway | Around::OnReplica);
        let mut on = self.basis(w.basis, z);
        if w.around == Around::OnReplica {
            on = self.replica(on, true);
        }
        let mut up = true;
        let on_surface = |f: &mut Self, c: u32| {
            let a = f.level(z);
            let s = f.put(&format!("PLANE('',#{a})"));
            f.put(&format!("SURFACE_CURVE('',#{c},(#{s}),.CURVE_3D.)"))
        };
        match w.around {
            Around::OnSurfaceCurve => on = on_surface(self, on),
            Around::Trimmed(inner) => {
                let [lo, hi] = [w.arc[0] - 0.1, w.arc[1] + 0.1];
                let (first, last) = if inner { (lo, hi) } else { (hi, lo) };
                let points = Written {
                    ends: Ends::Points,
                    ..*w
                };
                let (a, b) = (self.trim(&points, first, z), self.trim(&points, last, z));
                on = self.put(&format!(
                    "TRIMMED_CURVE('',#{on},{a},{b},{},.CARTESIAN.)",
                    flag(inner)
                ));
                up = inner;
            }
            _ => {}
        }
        up = up == w.sense;
        let (first, last) = if up {
            (w.arc[0], w.arc[1])
        } else {
            (w.arc[1], w.arc[0])
        };
        // On another trimmed curve the parameter counts from its first trim on, the way it runs.
        let count = |t: f64| match w.around {
            Around::Trimmed(true) => t - (w.arc[0] - 0.1),
            Around::Trimmed(false) => w.arc[1] + 0.1 - t,
            _ => t,
        };
        let [a, b] = [first, last].map(|t| {
            if w.ends == Ends::Parameters {
                self.trim(w, count(t), z)
            } else {
                self.trim(w, t, z)
            }
        });
        let by = if w.ends == Ends::Points {
            "CARTESIAN"
        } else {
            "PARAMETER"
        };
        on = self.put(&format!(
            "TRIMMED_CURVE('',#{on},{a},{b},{},.{by}.)",
            flag(w.sense)
        ));
        if w.around == Around::SurfaceCurve {
            on = on_surface(self, on);
        }
        if matches!(w.around, Around::Replica | Around::ReplicaFromAway) {
            on = self.replica(on, w.around == Around::ReplicaFromAway);
        }
        (on, up)
    }

    /// The `EDGE_CURVE` on `curve` between `ends`, and what an `ORIENTED_EDGE` along the arc up
    /// the parameter, from `ends[0]` to `ends[1]`, says of it.
    fn edge(&mut self, ends: [u32; 2], (curve, up): (u32, bool), same: bool) -> (u32, bool) {
        let along = up == same;
        let [a, b] = if along { ends } else { [ends[1], ends[0]] };
        let e = self.put(&format!("EDGE_CURVE('',#{a},#{b},#{curve},{})", flag(same)));
        (e, along)
    }

    fn face(&mut self, (surface, out): (u32, bool), uses: &[((u32, bool), bool)]) -> u32 {
        let uses: Vec<String> = uses
            .iter()
            .map(|&((e, along), way)| {
                let o = self.put(&format!(
                    "ORIENTED_EDGE('',*,*,#{e},{})",
                    flag(along == way)
                ));
                format!("#{o}")
            })
            .collect();
        let l = self.put(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        let b = self.put(&format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        self.put(&format!(
            "ADVANCED_FACE('',(#{b}),#{surface},{})",
            flag(out)
        ))
    }

    fn plane(&mut self, at: [f64; 2], z: f64, normal: [f64; 3], x: [f64; 3]) -> u32 {
        let a = self.placement(at, z, normal, x);
        self.put(&format!("PLANE('',#{a})"))
    }

    /// The solid of `faces`, as the text of the file.
    fn solid(mut self, faces: &[u32]) -> String {
        let faces: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.put(&format!("CLOSED_SHELL('',({}))", faces.join(",")));
        let solid = self.put(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let context = self
            .text
            .lines()
            .find(|l| l.contains("GEOMETRIC_REPRESENTATION_CONTEXT"))
            .and_then(|l| l.split('=').next())
            .unwrap()
            .to_owned();
        self.put(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.text
        )
    }
}

/// The prism over the piece the arc and its chord cut off: its text and its arcs' edges.
/// `swap` writes the two vertices of each arc's edge the other way round.
fn prism_of(w: &Written, swap: bool) -> (String, [u64; 2]) {
    let mut f = File::new(w.degrees);
    let p = w.arc.map(|t| w.basis.at(t));
    let mut corners = Vec::new();
    let mut arcs = Vec::new();
    let mut chords = Vec::new();
    let way = Vec3::new(p[0][0] - p[1][0], p[0][1] - p[1][1], 0.0);
    for z in [0.0, HEIGHT] {
        let v = p.map(|q| f.vertex(q, z));
        let c = f.arc(w, z);
        let mut arc = f.edge(if swap { [v[1], v[0]] } else { v }, c, w.same);
        if swap {
            // The loop goes by the vertices.
            arc.1 = !arc.1;
        }
        arcs.push(arc);
        let l = f.line(Point3::new(p[1][0], p[1][1], z), way);
        chords.push(f.edge([v[1], v[0]], (l, true), true));
        corners.push(v);
    }
    let ups = [0, 1].map(|k| {
        let l = f.line(Point3::new(p[k][0], p[k][1], 0.0), Vec3::Z);
        f.edge([corners[0][k], corners[1][k]], (l, true), true)
    });
    let top = f.plane([0.0, 0.0], HEIGHT, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = f.plane([0.0, 0.0], 0.0, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let flat = f.plane(p[1], 0.0, [way.y, -way.x, 0.0], [0.0, 0.0, 1.0]);
    let round = if w.basis == Basis::Circle && w.around != Around::ReplicaFromAway {
        let a = f.level(0.0);
        (f.put(&format!("CYLINDRICAL_SURFACE('',#{a},2.)")), true)
    } else {
        // The extrusion's normal turns with the way its curve runs.
        let (c, up) = if w.around == Around::ReplicaFromAway {
            f.arc(w, 0.0)
        } else {
            (f.basis(w.basis, 0.0), true)
        };
        let d = f.direction(0.0, 0.0, 1.0);
        let v = f.put(&format!("VECTOR('',#{d},1.)"));
        (
            f.put(&format!("SURFACE_OF_LINEAR_EXTRUSION('',#{c},#{v})")),
            up,
        )
    };
    let faces = [
        f.face((top, true), &[(arcs[1], true), (chords[1], true)]),
        f.face((bottom, true), &[(chords[0], false), (arcs[0], false)]),
        f.face(
            round,
            &[
                (arcs[0], true),
                (ups[1], true),
                (arcs[1], false),
                (ups[0], false),
            ],
        ),
        f.face(
            (flat, true),
            &[
                (chords[0], true),
                (ups[0], true),
                (chords[1], false),
                (ups[1], false),
            ],
        ),
    ];
    (f.solid(&faces), [arcs[0].0, arcs[1].0].map(u64::from))
}

/// [`prism_of`] with the vertices where the senses put them.
fn prism(w: &Written) -> (String, [u64; 2]) {
    prism_of(w, false)
}

/// The one body of the file, built.
fn built(text: &str) -> Result<Built, String> {
    let ex = parse(text).unwrap().exchange;
    let opts = ReadOptions::default();
    let r = read(&ex, &opts).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = build_body(&ex, &r.bodies[0], &opts, &mut cx).map_err(|e| e.to_string())?;
    let full = scx_check::check(&b.body, &mut cx, Scope::Full).unwrap();
    if full.is_clean() && full.class == Class::Solid {
        Ok(b)
    } else {
        Err(format!("{full:?}"))
    }
}

fn vol(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The middle, by its parameter, of the edge made of `EDGE_CURVE` `id`.
fn middle(b: &Built, id: u64) -> Point3 {
    let &(_, e) = b.edges.iter().find(|(x, _)| *x == id).unwrap();
    let edge = b.body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("no curve");
    };
    curve.point(0.5 * (interval.min() + interval.max()))
}

/// Why `b` is not the prism of `w`, if it is not.
fn off(w: &Written, arcs: [u64; 2], b: &Built) -> Option<String> {
    let want = HEIGHT * w.basis.cut_off(w.arc[0], w.arc[1]);
    let got = vol(b);
    if (got - want).abs() > 1e-8 * want {
        return Some(format!("volume {got} for {want}"));
    }
    let [x, y] = w.basis.at(0.5 * (w.arc[0] + w.arc[1]));
    for (id, z) in arcs.into_iter().zip([0.0, HEIGHT]) {
        let gap = (middle(b, id) - Point3::new(x, y, z)).length();
        if gap > 1e-9 {
            return Some(format!("the arc's middle is {gap} off"));
        }
    }
    repaired(b)
}

/// What the build says it changed, if anything, but for a use's curve fitted on its surface,
/// a curve the file leaves out and an extruded circle told exactly for its cylinder.
fn repaired(b: &Built) -> Option<String> {
    let notes = b.notes.iter();
    let changed: Vec<&Note> = notes
        .filter(|n| {
            !matches!(
                n,
                Note::Fitted { .. }
                    | Note::CurveFromFaces { .. }
                    | Note::Recognized { deviation: 0.0, .. }
            )
        })
        .collect();
    (!changed.is_empty()).then(|| format!("notes {changed:?}"))
}

const ARCS: [(Basis, [f64; 2]); 9] = [
    // A quarter, the half disc, three quarters, and an arc past the seam.
    (Basis::Circle, [0.4, 0.4 + PI / 2.0]),
    (Basis::Circle, [0.0, PI]),
    (Basis::Circle, [1.0, 1.0 + 1.5 * PI]),
    (Basis::Circle, [5.5, 7.0]),
    (Basis::Ellipse, [0.4, 2.0]),
    (Basis::Ellipse, [5.5, 7.0]),
    // Between its joints, from its closing point, and through it.
    (Basis::Spline, [1.0, 2.0]),
    (Basis::Spline, [0.0, 1.0]),
    (Basis::Spline, [3.0, 5.0]),
];

/// Every arc by both senses, both ways an edge may run, every way to give the trims, the
/// wrappers, and both units of angle.
fn table() -> Vec<Written> {
    let mut out = Vec::new();
    for (basis, arc) in ARCS {
        for sense in [true, false] {
            for same in [true, false] {
                let plain = Written {
                    basis,
                    arc,
                    sense,
                    same,
                    ends: Ends::Parameters,
                    around: Around::Nothing,
                    degrees: false,
                };
                out.push(plain);
                for ends in [Ends::Points, Ends::Both] {
                    out.push(Written { ends, ..plain });
                }
                out.push(Written {
                    degrees: true,
                    ..plain
                });
                for around in [
                    Around::SurfaceCurve,
                    Around::OnSurfaceCurve,
                    Around::Trimmed(true),
                    Around::Trimmed(false),
                    Around::Replica,
                    Around::ReplicaFromAway,
                    Around::OnReplica,
                ] {
                    for ends in [Ends::Points, Ends::Parameters] {
                        out.push(Written {
                            ends,
                            around,
                            ..plain
                        });
                    }
                }
            }
        }
    }
    out
}

/// Each arc with each way to write it: the closed form's volume and the arc's own middle, the
/// full check clean and nothing noted.
#[test]
fn an_edge_is_the_arc_its_two_senses_say() {
    let mut wrong = Vec::new();
    let all = table();
    for w in &all {
        let (text, arcs) = prism(w);
        let why = match built(&text) {
            Ok(b) => off(w, arcs, &b),
            Err(e) => Some(e),
        };
        if let Some(why) = why {
            wrong.push(format!(
                "{w:?}: {}",
                why.chars().take(160).collect::<String>()
            ));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {} wrong:\n{}",
        wrong.len(),
        all.len(),
        wrong.join("\n")
    );
}

/// The edges the notes say disagree with their trims, and whether each is the other arc.
fn disagreeing(b: &Built) -> Vec<(u64, bool)> {
    let said = |n: &Note| match n {
        Note::TrimsDisagree { edge, other } => Some((*edge, *other)),
        _ => None,
    };
    b.notes.iter().filter_map(said).collect()
}

/// The vertices of an edge written the wrong way round for its two senses, as by a writer that
/// says `same_sense` of the basis. Against the basis the trims' arc is built, along it the arc
/// the senses name, as before the trims were read; both are noted.
#[test]
fn senses_against_the_trims_are_noted() {
    let mut wrong = Vec::new();
    for w in table() {
        let turned = match w.around {
            Around::Trimmed(inner) => inner != w.sense,
            _ => !w.sense,
        };
        let (text, arcs) = prism_of(&w, true);
        let b = match built(&text) {
            Ok(b) => b,
            Err(_) if !turned => continue,
            Err(e) => {
                wrong.push(format!("{w:?}: {e}"));
                continue;
            }
        };
        if disagreeing(&b) != [(arcs[1], turned), (arcs[0], turned)] {
            wrong.push(format!("{w:?}: {:?}", b.notes));
        }
        let want = HEIGHT * w.basis.cut_off(w.arc[0], w.arc[1]);
        if turned && (vol(&b) - want).abs() > 1e-8 * want {
            wrong.push(format!("{w:?}: volume {} for {want}", vol(&b)));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A whole cylinder, each rim one edge on one vertex, its circle trimmed to one turn. No trim
/// tells which way such an edge runs: with `same_sense` said of the basis its loops do.
#[test]
fn a_whole_turn_runs_the_way_its_two_senses_say() {
    let mut wrong = Vec::new();
    for sense in [true, false] {
        for same in [true, false] {
            for (ends, of_basis) in [
                (Ends::Parameters, false),
                (Ends::Points, false),
                (Ends::Points, true),
            ] {
                let w = Written {
                    basis: Basis::Circle,
                    arc: [0.0, TAU],
                    sense,
                    same,
                    ends,
                    around: Around::Nothing,
                    degrees: false,
                };
                let mut f = File::new(false);
                let v = [0.0, HEIGHT].map(|z| f.vertex([2.0, 0.0], z));
                let rims = [0, 1].map(|k| {
                    let mut c = f.arc(&w, [0.0, HEIGHT][k]);
                    c.1 |= of_basis;
                    f.edge([v[k]; 2], c, same)
                });
                let l = f.line(Point3::new(2.0, 0.0, 0.0), Vec3::Z);
                let up = f.edge(v, (l, true), true);
                let a = f.level(0.0);
                let wall = f.put(&format!("CYLINDRICAL_SURFACE('',#{a},2.)"));
                let top = f.plane([0.0, 0.0], HEIGHT, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let bottom = f.plane([0.0, 0.0], 0.0, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
                let faces = [
                    f.face((top, true), &[(rims[1], true)]),
                    f.face((bottom, true), &[(rims[0], false)]),
                    f.face(
                        (wall, true),
                        &[(rims[0], true), (up, true), (rims[1], false), (up, false)],
                    ),
                ];
                let want = PI * 4.0 * HEIGHT;
                let why = match built(&f.solid(&faces)) {
                    Ok(b) if (vol(&b) - want).abs() > 1e-8 * want => {
                        Some(format!("volume {}", vol(&b)))
                    }
                    // The loops put such a rim right, and say so.
                    Ok(_) if of_basis && !sense => None,
                    Ok(b) => repaired(&b),
                    Err(e) => Some(e),
                };
                wrong.extend(why.map(|why| format!("{sense} {same} {ends:?} {of_basis}: {why}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A cylinder whose wall and rims are in two pieces, a third and two thirds of the way round:
/// every rim edge is its own arc, though each pair has the same vertices. With `bare` one of
/// them has no curve, and which arc it is hangs on the arc its pair is.
#[test]
fn rims_in_two_arcs_are_each_their_own() {
    let cut = TAU / 3.0;
    let mut wrong = Vec::new();
    for sense in [true, false] {
        for same in [true, false] {
            for bare in [false, true] {
                let [short, long] = [[0.0, cut], [cut, TAU]].map(|arc| Written {
                    basis: Basis::Circle,
                    arc,
                    sense,
                    same,
                    ends: Ends::Points,
                    around: Around::Nothing,
                    degrees: false,
                });
                let mut f = File::new(false);
                let p = [0.0, cut].map(|t| Basis::Circle.at(t));
                let mut corners = Vec::new();
                let mut rims = Vec::new();
                for z in [0.0, HEIGHT] {
                    let v = p.map(|q| f.vertex(q, z));
                    let c = f.arc(&short, z);
                    let a = f.edge(v, c, same);
                    let b = if bare && z > 0.0 {
                        let e = f.put(&format!("EDGE_CURVE('',#{},#{},$,.T.)", v[1], v[0]));
                        (e, true)
                    } else {
                        let c = f.arc(&long, z);
                        f.edge([v[1], v[0]], c, same)
                    };
                    rims.push([a, b]);
                    corners.push(v);
                }
                let ups = [0, 1].map(|k| {
                    let l = f.line(Point3::new(p[k][0], p[k][1], 0.0), Vec3::Z);
                    f.edge([corners[0][k], corners[1][k]], (l, true), true)
                });
                let a = f.level(0.0);
                let wall = (f.put(&format!("CYLINDRICAL_SURFACE('',#{a},2.)")), true);
                let top = f.plane([0.0, 0.0], HEIGHT, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let bottom = f.plane([0.0, 0.0], 0.0, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
                let mut faces = vec![
                    f.face((top, true), &[(rims[1][0], true), (rims[1][1], true)]),
                    f.face((bottom, true), &[(rims[0][1], false), (rims[0][0], false)]),
                ];
                for k in [0, 1] {
                    faces.push(f.face(
                        wall,
                        &[
                            (rims[0][k], true),
                            (ups[1 - k], true),
                            (rims[1][k], false),
                            (ups[k], false),
                        ],
                    ));
                }
                let want = PI * 4.0 * HEIGHT;
                let why = match built(&f.solid(&faces)) {
                    Ok(b) if (vol(&b) - want).abs() > 1e-8 * want => {
                        Some(format!("volume {}", vol(&b)))
                    }
                    Ok(b) => repaired(&b).or_else(|| {
                        [short, long].iter().enumerate().find_map(|(k, w)| {
                            let [x, y] = w.basis.at(0.5 * (w.arc[0] + w.arc[1]));
                            [0.0, HEIGHT].iter().enumerate().find_map(|(i, &z)| {
                                let at = middle(&b, u64::from(rims[i][k].0));
                                let gap = (at - Point3::new(x, y, z)).length();
                                (gap > 1e-6).then(|| format!("arc {k} at {z} is {gap} off"))
                            })
                        })
                    }),
                    Err(e) => Some(e),
                };
                wrong.extend(why.map(|why| format!("{sense} {same} {bare}: {why}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
