// Written for solidcorex. Apache-2.0.
//! What the numbers of touching shells cost, counted in shells read.

use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::Exchange;

use crate::build::{build_bodies, build_body, old};
use crate::import::BuildError;
use crate::{ImportedBody, Numbering, ReadOptions};

type P3 = [f64; 3];

/// A vertex: its place, its `CARTESIAN_POINT` and its `VERTEX_POINT`.
type Vertex = (P3, usize, usize);

fn less(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// The entities of a file, from #100 on.
#[derive(Default)]
struct Data(Vec<String>);

impl Data {
    fn add(&mut self, entity: String) -> usize {
        self.0.push(entity);
        self.0.len() + 99
    }

    fn vertex(&mut self, p: P3) -> Vertex {
        let [x, y, z] = p;
        let at = self.add(format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"));
        (p, at, self.add(format!("VERTEX_POINT('',#{at})")))
    }

    fn unit(&mut self, d: P3) -> usize {
        let long = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let [x, y, z] = d.map(|x| x / long);
        self.add(format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    fn edge(&mut self, a: Vertex, b: Vertex) -> usize {
        let d = self.unit(less(b.0, a.0));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{},#{v})", a.1));
        self.add(format!("EDGE_CURVE('',#{},#{},#{l},.T.)", a.2, b.2))
    }
}

/// One surface model of `n` tetrahedra round the edge from the origin to (0, 0, 10), which all of
/// them share: a corner of each is at `k / n` of a turn, the other half a step on.
fn fan(n: usize) -> Exchange {
    let mut data = Data::default();
    let ends = [data.vertex([0.0; 3]), data.vertex([0.0, 0.0, 10.0])];
    let tips: Vec<Vertex> = (0..2 * n)
        .map(|k| {
            let turn = std::f64::consts::PI * k as f64 / n as f64;
            data.vertex([100.0 * fmath::cos(turn), 100.0 * fmath::sin(turn), 0.0])
        })
        .collect();
    let shared = data.edge(ends[0], ends[1]);
    let mut shells = Vec::new();
    for tip in tips.chunks(2) {
        // the origin, the end above it, and the two tips; outward faces, their uses of the edges
        let p = [ends[0], ends[1], tip[0], tip[1]];
        let e = [
            shared,
            data.edge(p[0], p[2]),
            data.edge(p[0], p[3]),
            data.edge(p[1], p[2]),
            data.edge(p[1], p[3]),
            data.edge(p[2], p[3]),
        ];
        let faces = [
            ([0, 3, 2], [(2, true), (5, false), (1, false)]),
            ([0, 2, 1], [(1, true), (3, false), (0, false)]),
            ([0, 1, 3], [(0, true), (4, true), (2, false)]),
            ([2, 3, 1], [(5, true), (4, false), (3, true)]),
        ];
        let faces = faces.map(|(at, uses)| {
            let [a, b, c] = at.map(|k: usize| p[k]);
            let (u, v) = (less(b.0, a.0), less(c.0, a.0));
            let out = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            let (out, along) = (data.unit(out), data.unit(u));
            let axes = data.add(format!("AXIS2_PLACEMENT_3D('',#{},#{out},#{along})", a.1));
            let plane = data.add(format!("PLANE('',#{axes})"));
            let [x, y, z] = uses.map(|(k, forward): (usize, bool)| {
                let sense = if forward { "T" } else { "F" };
                data.add(format!("ORIENTED_EDGE('',*,*,#{},.{sense}.)", e[k]))
            });
            let round = data.add(format!("EDGE_LOOP('',(#{x},#{y},#{z}))"));
            let bound = data.add(format!("FACE_OUTER_BOUND('',#{round},.T.)"));
            data.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
        });
        let [a, b, c, d] = faces;
        let shell = data.add(format!("CLOSED_SHELL('',(#{a},#{b},#{c},#{d}))"));
        shells.push(format!("#{shell}"));
    }
    let mut text = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
         #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
         #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
         #3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n\
         #4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#1,'','');\n\
         #5=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#4))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))REPRESENTATION_CONTEXT('',''));\n",
    );
    writeln!(
        text,
        "#6=SHELL_BASED_SURFACE_MODEL('',({}));",
        shells.join(",")
    )
    .unwrap();
    writeln!(
        text,
        "#7=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#6),#5);"
    )
    .unwrap();
    for (k, entity) in data.0.iter().enumerate() {
        writeln!(text, "#{}={entity};", k + 100).unwrap();
    }
    text += "ENDSEC;\nEND-ISO-10303-21;\n";
    scx_p21::parse(&text).unwrap().exchange
}

/// The one model of `ex`.
fn model(ex: &Exchange, opts: &ReadOptions) -> ImportedBody {
    let mut bodies = crate::read(ex, opts).unwrap().bodies;
    assert_eq!(bodies.len(), 1);
    bodies.pop().unwrap()
}

/// Of `n` shells that touch, each a solid, the least place is looked for once and not for each body:
/// apart from the builds of the bodies the whole costs a unit a shell. By the numbers 0.8.0 counted,
/// which go by no place, the model is built once more as one body, and not for each solid: each one after
/// the first costs three units a face, for the face, its share and its place. The shells are in another order than the file's, and each
/// solid has the number of its shell.
#[test]
fn numbering_touching_shells_reads_their_places_once() {
    let (doc, stop, settings) = (Document::default(), Stop::new(), Settings::new());
    for n in [32, 128] {
        let ex = fan(n);
        for rule in [Numbering::File, Numbering::V0_8] {
            let opts = ReadOptions::default().numbering_by(rule);
            let mut body = model(&ex, &opts);
            body.shells.reverse();
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = build_bodies(&ex, &body, &opts, &mut cx).bodies;
            assert_eq!(made.len(), n);
            let solid = |b: &crate::Built| b.surfaces.is_none();
            assert!(made.iter().all(|(_, b)| b.as_ref().is_ok_and(solid)));
            let numbers: Vec<usize> = made.iter().map(|(plan, _)| plan.number).collect();
            if rule == Numbering::File {
                assert_eq!(numbers, (0..n).rev().collect::<Vec<_>>());
            } else {
                assert_eq!(numbers[0], body.number);
                assert!(numbers[1..].iter().all(|&k| k == ImportedBody::UNNUMBERED));
            }
            let alone = made.iter().map(|(plan, _)| {
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                assert!(build_body(&ex, plan, &opts, &mut cx).is_ok());
                scratch.charged()
            });
            let alone: u64 = alone.sum();
            let extra = scratch.charged() - alone;
            if rule == Numbering::File {
                assert_eq!(extra, n as u64);
            } else {
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let mut first = made[0].1.clone().unwrap();
                old::number(&ex, &body, &opts, &mut [&mut first], &mut cx).unwrap();
                let others = made[1..].iter().flat_map(|(_, b)| b);
                let faces: usize = others.map(|b| b.body.faces().len()).sum();
                assert_eq!(extra, scratch.charged() + 3 * faces as u64);
            }
        }
    }
}

/// The least place is the same in any order, reads each shell once and costs a unit for it: that
/// much is enough, one less ends it as spent, and a stop ends it where it is set.
#[test]
fn the_least_place_is_paid_for() {
    for n in [32, 128] {
        let ex = fan(n);
        let mut body = model(&ex, &ReadOptions::default());
        for _ in 0..2 {
            // the answer, the places read and the work, with a stop set as the place `at` is read
            let least = |limit: usize, at: Option<usize>| {
                let (mut budget, stop) = (Budget::new(limit as u64), Stop::new());
                let mut read = 0;
                let places = body.shells.iter().map(|s| {
                    if at == Some(read) {
                        stop.set();
                    }
                    read += 1;
                    s.place
                });
                let least = (body.source).least_place(places, &mut budget, &stop);
                (least, read, budget.used())
            };
            let all = n as u64;
            assert!(matches!(least(n, None), (Ok(Some(0)), r, used) if r == n && used == all));
            let short = least(n - 1, None).0;
            assert!(matches!(short, Err(BuildError::Exhausted(_))));
            for at in [0, n / 2] {
                let (stopped, read, used) = least(n, Some(at));
                assert!(matches!(stopped, Err(BuildError::Cancelled)));
                assert_eq!((read, used), (at + 1, at as u64));
            }
            body.shells.rotate_left(n / 3);
        }
    }
}
