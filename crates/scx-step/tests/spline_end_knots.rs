// Written for solidcorex.
//! A block one of whose straight edges is written as a cubic B-spline with an end knot of
//! multiplicity degree + 2 and a last control point nothing uses, as some programs write it:
//! it builds as the block it is. With the multiplicity degree + 3 the edge has no curve and the
//! body is refused. The file is written here entity by entity, and the truth is the block's
//! closed form.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_p21::{Exchange, parse};
use scx_step::{BuildError, Built, Note, ReadOptions, build, read};

type V = [f64; 3];

const SIZE: V = [20.0, 30.0, 10.0];

/// Writes a STEP data section one entity at a time.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
}

impl W {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn xyz(&mut self, kind: &str, p: V) -> u64 {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }
    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let (o, z, x) = (
            self.xyz("CARTESIAN_POINT", o),
            self.xyz("DIRECTION", z),
            self.xyz("DIRECTION", x),
        );
        let a = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format!("PLANE('',#{a})"))
    }
    fn line(&mut self, a: V, b: V) -> u64 {
        let (o, d) = (
            self.xyz("CARTESIAN_POINT", a),
            self.xyz("DIRECTION", [b[0] - a[0], b[1] - a[1], b[2] - a[2]]),
        );
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        self.add(format!("LINE('',#{o},#{v})"))
    }
    /// The straight line from `a` to `b` as a cubic, its last knot written `extra` times more
    /// than degree + 1 with a control point far off the block for each.
    fn cubic(&mut self, a: V, b: V, extra: usize) -> u64 {
        let mut points: Vec<u64> = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0]
            .map(|t| {
                let at = |k: usize| a[k] + (b[k] - a[k]) * t;
                self.xyz("CARTESIAN_POINT", [at(0), at(1), at(2)])
            })
            .to_vec();
        for _ in 0..extra {
            points.push(self.xyz("CARTESIAN_POINT", [500.0, -400.0, 300.0]));
        }
        self.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,{}),(0.,1.),.UNSPECIFIED.)",
            list(&points),
            4 + extra
        ))
    }
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

/// The block from the origin to [`SIZE`], its first edge [`W::cubic`] with `extra`.
fn block(extra: usize) -> Exchange {
    let mut w = W::default();
    let corner = |i: usize| -> V { std::array::from_fn(|k| SIZE[k] * f64::from(i >> k & 1 == 1)) };
    let vertices: Vec<u64> = (0..8)
        .map(|i| {
            let p = w.xyz("CARTESIAN_POINT", corner(i));
            w.add(format!("VERTEX_POINT('',#{p})"))
        })
        .collect();
    let mut edges = std::collections::BTreeMap::new();
    let mut faces = Vec::new();
    for a in 0..3 {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        for side in [0, 1 << a] {
            let mut ring = [side, side | 1 << b, side | 1 << b | 1 << c, side | 1 << c];
            if side == 0 {
                ring.reverse();
            }
            let uses: Vec<u64> = (0..4)
                .map(|k| {
                    let (p, q) = (ring[k], ring[(k + 1) % 4]);
                    let (lo, hi) = (p.min(q), p.max(q));
                    let first = edges.is_empty();
                    let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                        let curve = if first {
                            w.cubic(corner(lo), corner(hi), extra)
                        } else {
                            w.line(corner(lo), corner(hi))
                        };
                        w.add(format!(
                            "EDGE_CURVE('',#{},#{},#{curve},.T.)",
                            vertices[lo], vertices[hi]
                        ))
                    });
                    let along = if p == lo { ".T." } else { ".F." };
                    w.add(format!("ORIENTED_EDGE('',*,*,#{edge},{along})"))
                })
                .collect();
            let unit =
                |k: usize, x: f64| -> V { std::array::from_fn(|i| if i == k { x } else { 0.0 }) };
            let normal = unit(a, if side == 0 { -1.0 } else { 1.0 });
            let plane = w.plane(corner(side), normal, unit(b, 1.0));
            let l = w.add(format!("EDGE_LOOP('',({}))", list(&uses)));
            let bound = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
            faces.push(w.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")));
        }
    }
    let shell = w.add(format!("CLOSED_SHELL('',({}))", list(&faces)));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    let mm = w.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let rad = w.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let within = w.add(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#{mm},'distance_accuracy_value','')"
    ));
    let context = w.add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{within}))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
    ));
    w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
    ));
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        w.s
    );
    parse(&t)
        .unwrap_or_else(|e| panic!("{}\n{t}", e.one_line()))
        .exchange
}

/// The file's one body, built in a document at the default resolution.
fn built(ex: &Exchange) -> Result<Built, BuildError> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

#[test]
fn an_edge_with_an_unused_last_control_point_builds() {
    for extra in [0, 1] {
        let b = built(&block(extra)).unwrap_or_else(|e| panic!("{extra} more: {e}"));
        assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
        // The import says what it left out, once, though two faces use the edge.
        let left: Vec<usize> = b
            .notes
            .iter()
            .filter_map(|n| match n {
                Note::UnusedControlPoints { count, .. } => Some(*count),
                _ => None,
            })
            .collect();
        assert_eq!(left, vec![1; extra], "{:?}", b.notes);
        assert_eq!(b.body.regions().filter(|r| r.is_solid()).count(), 1);
        assert_eq!(
            (
                b.body.faces().len(),
                b.body.edges().len(),
                b.body.vertices().len()
            ),
            (6, 12, 8)
        );
        let v = volume(
            &b.body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let truth = SIZE[0] * SIZE[1] * SIZE[2];
        assert!((v - truth).abs() <= 1e-9 * truth, "{extra} more: {v}");
    }
}

#[test]
fn an_edge_with_two_unused_control_points_is_refused() {
    let e = built(&block(2)).expect_err("degree + 3");
    let BuildError::Malformed(e) = e else {
        panic!("{e}")
    };
    let e = e.one_line().to_string();
    assert!(
        e.contains("knot multiplicities from 1 to the degree + 1"),
        "{e}"
    );
}
