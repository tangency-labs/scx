// Written for solidcorex. Apache-2.0.
//! Plates whose curved wall is a cubic swept along a straight line, low against its radius, in a
//! file that states 0.01 mm (row PF11638). Such a wall lies within the file's accuracy of a ball,
//! and it is none: the ball has a pole beside the end of one of the wall's edges.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{BuildError, Built, Import, Note, ReadOptions, SolidOrSheet, import};
use scx_surface::Surface;

type V = [f64; 3];

/// A plate `high` thick with one wall about a circle of radius `r`, from `from` to `to` radians
/// off the world's z, over a floor at the circle's centre.
#[derive(Clone, Copy, Debug)]
struct Plate {
    r: f64,
    from: f64,
    to: f64,
    high: f64,
    /// How far the wall's first inner control point is lifted off the circle's.
    lift: f64,
    /// Whether the file says the wall is on a ball, which its two ends stand 0.006 mm off.
    ball: bool,
}

const PLATE: Plate = Plate {
    r: 1.6,
    from: 0.005,
    to: 0.5,
    high: 0.2,
    lift: 0.0,
    ball: false,
};

struct Text {
    lines: String,
    next: u64,
}

impl Text {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.next += 1;
        self.lines += &format!("#{}={};\n", self.next, body.as_ref());
        self.next
    }

    fn triple(&mut self, kind: &str, p: V) -> u64 {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let o = self.triple("CARTESIAN_POINT", o);
        let (z, x) = (self.triple("DIRECTION", z), self.triple("DIRECTION", x));
        let at = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format!("PLANE('',#{at})"))
    }

    fn line(&mut self, (va, a): (u64, V), (vb, b): (u64, V)) -> u64 {
        let o = self.triple("CARTESIAN_POINT", a);
        let d = self.triple("DIRECTION", [b[0] - a[0], b[1] - a[1], b[2] - a[2]]);
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{o},#{v})"));
        self.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},.T.)"))
    }

    fn vertex(&mut self, p: V) -> (u64, V) {
        let at = self.triple("CARTESIAN_POINT", p);
        (self.add(format!("VERTEX_POINT('',#{at})")), p)
    }

    fn face(&mut self, uses: &[(u64, bool)], surface: u64) -> u64 {
        let uses: Vec<String> = uses
            .iter()
            .map(|&(e, along)| {
                let along = if along { ".T." } else { ".F." };
                format!(
                    "#{}",
                    self.add(format!("ORIENTED_EDGE('',*,*,#{e},{along})"))
                )
            })
            .collect();
        let lp = self.add(format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = self.add(format!("FACE_OUTER_BOUND('',#{lp},.T.)"));
        self.add(format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"))
    }
}

impl Plate {
    /// The wall's control points in the plate's plan: the usual cubic for an arc.
    fn wall(self) -> [[f64; 2]; 4] {
        let at = |a: f64| [self.r * fmath::sin(a), self.r * fmath::cos(a)];
        let k = 4.0 / 3.0 * fmath::tan(0.25 * (self.to - self.from));
        let ([ax, ay], [bx, by]) = (at(self.from), at(self.to));
        [
            [ax, ay],
            [ax + k * ay, ay - k * ax + self.lift],
            [bx - k * by, by + k * bx],
            [bx, by],
        ]
    }

    /// The plate's volume, in closed form: the outline's area times its height.
    fn volume(self) -> f64 {
        let [a, p, q, b] = self.wall();
        let cross = |s: [f64; 2], t: [f64; 2]| s[0] * t[1] - s[1] * t[0];
        // the area a cubic sweeps about the origin, by its control points
        let swept = (6.0 * cross(a, p)
            + 3.0 * cross(a, q)
            + cross(a, b)
            + 3.0 * cross(p, q)
            + 3.0 * cross(p, b)
            + 6.0 * cross(q, b))
            / 20.0;
        let (c, d) = ([b[0], 0.0], [a[0], 0.0]);
        (0.5 * (cross(d, c) + cross(c, b) + cross(a, d)) - swept) * self.high
    }

    /// The plate's file. Its plan lies in world x and z, its height runs along -y; the wall's
    /// surface runs on past the plate to twice its height.
    fn step(self) -> String {
        let o = [40.0, -12.0, 7.0];
        let at = |p: [f64; 2], h: f64| [o[0] + p[0], o[1] - h, o[2] + p[1]];
        let wall = self.wall();
        let (a, b) = (wall[0], wall[3]);
        let plan = [[a[0], 0.0], [b[0], 0.0], b, a];
        let mut w = Text {
            lines: String::new(),
            next: 0,
        };
        let low = plan.map(|p| w.vertex(at(p, 0.0)));
        let top = plan.map(|p| w.vertex(at(p, self.high)));
        let up: Vec<u64> = (0..4).map(|k| w.line(low[k], top[k])).collect();
        // floor, far side, wall (from its last point to its first), near side
        let mut ring = |v: [(u64, V); 4], h: f64| {
            let poles: Vec<String> = wall
                .iter()
                .map(|&p| format!("#{}", w.triple("CARTESIAN_POINT", at(p, h))))
                .collect();
            let c = w.add(format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)",
                poles.join(",")
            ));
            let (from, to) = (v[3].0, v[2].0);
            [
                w.line(v[0], v[1]),
                w.line(v[1], v[2]),
                w.add(format!("EDGE_CURVE('',#{from},#{to},#{c},.T.)")),
                w.line(v[3], v[0]),
            ]
        };
        let (under, over) = (ring(low, 0.0), ring(top, self.high));
        let mut faces = Vec::new();
        let s = w.plane(at([0.0; 2], 0.0), [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(w.face(
            &[
                (under[3], false),
                (under[2], true),
                (under[1], false),
                (under[0], false),
            ],
            s,
        ));
        let s = w.plane(at([0.0; 2], self.high), [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(w.face(
            &[
                (over[0], true),
                (over[1], true),
                (over[2], false),
                (over[3], true),
            ],
            s,
        ));
        for (k, z) in [
            (0, [0.0, 0.0, -1.0]),
            (1, [1.0, 0.0, 0.0]),
            (3, [-1.0, 0.0, 0.0]),
        ] {
            let n = (k + 1) % 4;
            let s = w.plane(low[k].1, z, [0.0, -1.0, 0.0]);
            faces.push(w.face(
                &[
                    (under[k], true),
                    (up[n], true),
                    (over[k], false),
                    (up[k], false),
                ],
                s,
            ));
        }
        let rows: Vec<String> = wall
            .iter()
            .map(|&p| {
                let (a, b) = (at(p, 2.0 * self.high), at(p, 0.0));
                let (a, b) = (
                    w.triple("CARTESIAN_POINT", a),
                    w.triple("CARTESIAN_POINT", b),
                );
                format!("(#{a},#{b})")
            })
            .collect();
        let s = if self.ball {
            let o = w.triple("CARTESIAN_POINT", at([0.0; 2], self.high));
            let z = w.triple("DIRECTION", [0.0, 0.0, 1.0]);
            let x = w.triple("DIRECTION", [1.0, 0.0, 0.0]);
            let a = w.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
            let r = self.r + self.high * self.high / (4.0 * self.r);
            w.add(format!("SPHERICAL_SURFACE('',#{a},{r:?})"))
        } else {
            w.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,4),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            rows.join(",")
        ))
        };
        faces.push(w.face(
            &[
                (under[2], false),
                (up[3], true),
                (over[2], true),
                (up[2], false),
            ],
            s,
        ));
        let faces: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = w.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
        let mm = w.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = w.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let u = w.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.01),#{mm},'distance_accuracy_value','')"
        ));
        let c = w.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
        ));
        w.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{c})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            w.lines
        )
    }
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn read(text: &str, opts: &ReadOptions, proofs: Proofs) -> Import {
    let ex = match parse(text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}", e.one_line()),
    };
    under(proofs, |cx| import(&ex, opts, cx)).unwrap()
}

/// The file's one body, sound, with its volume.
#[track_caller]
fn sound(text: &str, opts: &ReadOptions, proofs: Proofs) -> (Built, f64) {
    let mut r = read(text, opts, proofs);
    assert!(r.unbuilt.is_empty(), "{:?}", r.unbuilt);
    let b = r.built.remove(0);
    let found = &b.findings;
    assert_eq!(found.class, scx_check::Class::Solid);
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    let v = volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (b, v.unwrap().value)
}

/// How far the file's recognised surfaces are off its own, at most.
fn off(b: &Built) -> f64 {
    let each = b.notes.iter().filter_map(|n| match *n {
        Note::Recognized { deviation, .. } => Some(deviation),
        _ => None,
    });
    each.fold(0.0, f64::max)
}

/// On main before the row, those whose first upright edge ends within 0.015 mm of the ball's pole
/// were refused ("runs along a pole"), and the others came in with a ball for a wall.
#[test]
fn a_low_straight_wall_is_no_ball() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for from in [-0.3, -0.004, 0.0, 0.002, 0.005, 0.008, 0.1] {
            for (high, lift) in [(0.05, 0.0), (0.2, 0.0), (0.2, 0.015), (0.4, 0.0)] {
                let plate = Plate {
                    from,
                    high,
                    lift,
                    ..PLATE
                };
                for opts in [
                    ReadOptions::default(),
                    ReadOptions::default().closing_gaps(),
                ] {
                    let (b, v) = sound(&plate.step(), &opts, proofs);
                    let body = &b.body;
                    let counts = [
                        body.faces().len(),
                        body.edges().len(),
                        body.vertices().len(),
                    ];
                    assert_eq!(counts, [6, 12, 8], "{plate:?}");
                    assert!(
                        !body
                            .faces()
                            .any(|f| matches!(f.surface(), Surface::Sphere(_))),
                        "{plate:?}"
                    );
                    // the wall is at most 1.4 mm long
                    let (want, wall) = (plate.volume(), 1.4 * high);
                    assert!(
                        (v - want).abs() <= wall * off(&b) + 1e-6 * want,
                        "{plate:?}: {v} for {want}, off {}",
                        off(&b)
                    );
                }
            }
        }
    }
}

#[test]
fn a_low_straight_wall_is_written_and_read_back() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (b, v) = sound(&PLATE.step(), &ReadOptions::default(), proofs);
        let written = under(proofs, |cx| {
            write_bodies(
                "t",
                &[Body::new("plate", &b.body)],
                &WriteOptions::default(),
                cx,
            )
        });
        let text = written.unwrap().into_parts().0.text;
        let (again, w) = sound(&text, &ReadOptions::default(), proofs);
        assert_eq!(again.body.faces().len(), 6);
        assert!((v - w).abs() <= 1e-6 * v, "{v} and {w}");
    }
}

/// The same plate in a file that does say its wall is on a ball: the wall's upright edge ends beside
/// the ball's pole, 0.008 mm from it and 0.006 mm off the ball. The corner does not reach the pole, so
/// the edge turns as it goes by it and the plate comes in whole, on the ball the file states. It is
/// larger than the plate with the straight wall by what the ball stands over that wall on average.
#[test]
fn a_wall_on_a_ball_with_a_corner_beside_its_pole_comes_in_whole() {
    let plate = Plate {
        ball: true,
        ..PLATE
    };
    let (r, h) = (plate.r, plate.high);
    let over = h * h / (4.0 * r) - h * h / (6.0 * r);
    let want = plate.volume() + over * r * (plate.to - plate.from) * h;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in [
            ReadOptions::default(),
            ReadOptions::default().closing_gaps(),
        ] {
            let (b, v) = sound(&plate.step(), &opts, proofs);
            assert_eq!(b.body.faces().len(), 6);
            assert!((v - want).abs() <= 1e-5, "{v} for {want}");
        }
    }
}

/// The same with the wall begun 0.005 mm past the ball's pole: its rim runs across the pole, where a
/// face's edge must end. The solid is refused at that face, by its name in the file, and comes in as a
/// surface of its other faces.
#[test]
fn a_solid_refused_at_a_face_comes_in_as_its_other_faces() {
    let text = Plate {
        ball: true,
        from: -0.003,
        ..PLATE
    }
    .step();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in [
            ReadOptions::default(),
            ReadOptions::default().closing_gaps(),
        ] {
            let r = read(&text, &opts, proofs);
            let [refused] = &r.unbuilt[..] else {
                panic!("{:?}", r.unbuilt)
            };
            let BuildError::Unfinished {
                face: Some(face), ..
            } = refused.why
            else {
                panic!("{:?}", refused.why)
            };
            let said = refused.why.to_string();
            assert!(said.contains(&format!("face #{face}: ")), "{said}");
            let r = read(&text, &opts.keeping_refused_as_surfaces(), proofs);
            assert!(r.unbuilt.is_empty(), "{:?}", r.unbuilt);
            let [b] = &r.built[..] else { panic!() };
            assert_eq!(b.kind, SolidOrSheet::Sheet);
            assert_eq!(b.body.faces().len(), 5);
            let kept = b.surfaces.as_ref().unwrap();
            assert_eq!(kept.left_out.len(), 1, "{:?}", kept.left_out);
            assert_eq!(kept.left_out[0].entity, face);
            assert_eq!(kept.retries, 0);
        }
    }
}
