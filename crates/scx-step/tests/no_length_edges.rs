// Written for solidcorex.
//! A block with an `EDGE_CURVE` too many at one corner: on a `LINE`, from the corner to itself,
//! to a second `VERTEX_POINT` at the same point, or to one 5e-8 mm away. The edge is left out
//! and noted, and the block is the block it is. An edge on a closed curve with one vertex is a
//! full turn and stays. The files are written here entity by entity, and the truth is the closed
//! form of each body.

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
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_p21::part42::read::MAX_GEOM_DEPTH;
use scx_p21::{Exchange, Limit, P21Error, parse};
use scx_step::{BuildError, Built, Note, ReadOptions, build, read};

type V = [f64; 3];

const SIZE: V = [20.0, 30.0, 10.0];
const X: V = [1.0, 0.0, 0.0];
const Z: V = [0.0, 0.0, 1.0];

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
    fn vertex(&mut self, p: V) -> u64 {
        let p = self.xyz("CARTESIAN_POINT", p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    fn placed(&mut self, kind: &str, o: V, z: V, x: V, rest: &str) -> u64 {
        let (o, z, x) = (
            self.xyz("CARTESIAN_POINT", o),
            self.xyz("DIRECTION", z),
            self.xyz("DIRECTION", x),
        );
        let a = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format!("{kind}('',#{a}{rest})"))
    }
    fn line(&mut self, o: V, along: V) -> u64 {
        let (o, d) = (self.xyz("CARTESIAN_POINT", o), self.xyz("DIRECTION", along));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        self.add(format!("LINE('',#{o},#{v})"))
    }
    /// `curve` under a `TRIMMED_CURVE` (`k` even) or a `SURFACE_CURVE`.
    fn wrap(&mut self, curve: u64, k: usize) -> u64 {
        self.add(if k.is_multiple_of(2) {
            format!(
                "TRIMMED_CURVE('',#{curve},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(0.)),.T.,\
                 .PARAMETER.)"
            )
        } else {
            format!("SURFACE_CURVE('',#{curve},(),.CURVE_3D.)")
        })
    }
    fn edge(&mut self, from: u64, to: u64, curve: u64) -> u64 {
        self.add(format!("EDGE_CURVE('',#{from},#{to},#{curve},.T.)"))
    }
    fn face(&mut self, uses: &[(u64, bool)], surface: u64) -> u64 {
        let bound = self.bound(uses);
        self.add(format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"))
    }
    /// The outer bound of an `EDGE_LOOP` of `uses`.
    fn bound(&mut self, uses: &[(u64, bool)]) -> u64 {
        let uses: Vec<(u64, &str)> = uses
            .iter()
            .map(|&(e, along)| (e, if along { ".T." } else { ".F." }))
            .collect();
        self.bound_as_written(&uses)
    }
    /// [`Self::bound`], each use's orientation as the file has it.
    fn bound_as_written(&mut self, uses: &[(u64, &str)]) -> u64 {
        let uses: Vec<u64> = uses
            .iter()
            .map(|(e, along)| self.add(format!("ORIENTED_EDGE('',*,*,#{e},{along})")))
            .collect();
        let l = self.add(format!("EDGE_LOOP('',({}))", list(&uses)));
        self.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"))
    }
    /// The bound `kind` of a `POLY_LOOP` through `points` (`CARTESIAN_POINT`s).
    fn poly(&mut self, points: &[u64], kind: &str) -> u64 {
        let l = self.add(format!("POLY_LOOP('',({}))", list(points)));
        self.add(format!("{kind}('',#{l},.T.)"))
    }
    /// The file whose one body is `item`, its accuracy stated as 1e-7 mm.
    fn file(mut self, item: u64) -> Exchange {
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let within = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#{mm},'distance_accuracy_value','')"
        ));
        let context = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{within}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!("SHAPE_REPRESENTATION('',(#{item}),#{context})"));
        let t = format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
             FILE_NAME('t','',(''),(''),'','','');\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.s
        );
        parse(&t)
            .unwrap_or_else(|e| panic!("{}\n{t}", e.one_line()))
            .exchange
    }
}

fn neg(a: V) -> V {
    a.map(|c| -c)
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

/// How the curve of the edge too many is written.
#[derive(Clone, Copy, Debug, PartialEq)]
enum On {
    Line,
    /// A `LINE` whose direction is `(0, 0, 0)`, as computed from its two ends.
    NoDirection,
    /// The `LINE` as the 3D curve of a `SURFACE_CURVE`.
    SurfaceCurve,
    /// The `LINE` as the basis of a `TRIMMED_CURVE`.
    Trimmed,
    /// The `LINE` under so many curves, a `TRIMMED_CURVE` and a `SURFACE_CURVE` in turn.
    Wrapped(usize),
    /// Two curves that wrap each other, and no `LINE`.
    Ring,
}

/// The edges too many at the block's first corner.
#[derive(Clone, Copy, Debug)]
struct Extra {
    /// The corner's second `VERTEX_POINT`, where the block's first edge starts, and how far
    /// along that edge it lies; else the corner has its one vertex.
    twin: Option<f64>,
    on: On,
    /// How many, one after the other.
    count: usize,
    /// In the loops of both faces that meet along the block's first edge, or in one only.
    both: bool,
}

/// The block from the origin to [`SIZE`] with `extra`, and the edges too many with their
/// vertices.
fn block(extra: Extra) -> (Exchange, Vec<(u64, [u64; 2])>) {
    let mut w = W::default();
    let corner = |i: usize| -> V { std::array::from_fn(|k| SIZE[k] * f64::from(i >> k & 1 == 1)) };
    let vertices: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
    let twin = extra.twin.map_or(vertices[0], |d| w.vertex([d, 0.0, 0.0]));
    let more: Vec<(u64, [u64; 2])> = (0..extra.count)
        .map(|k| {
            let ends = if k == 0 {
                [vertices[0], twin]
            } else {
                [twin, twin]
            };
            let along = if extra.on == On::NoDirection {
                [0.0; 3]
            } else {
                X
            };
            let line = w.line([0.0; 3], along);
            let curve = match extra.on {
                On::Line | On::NoDirection => line,
                On::SurfaceCurve => w.add(format!("SURFACE_CURVE('',#{line},(),.CURVE_3D.)")),
                On::Trimmed => w.wrap(line, 0),
                On::Wrapped(depth) => (0..depth).fold(line, |c, k| w.wrap(c, k)),
                On::Ring => {
                    let inner = w.wrap(w.n + 2, 0);
                    w.wrap(inner, 1)
                }
            };
            (w.edge(ends[0], ends[1], curve), ends)
        })
        .collect();
    let mut edges = std::collections::BTreeMap::new();
    let mut faces = Vec::new();
    let mut loops = 0;
    for a in 0..3 {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        for side in [0, 1 << a] {
            let mut ring = [side, side | 1 << b, side | 1 << b | 1 << c, side | 1 << c];
            if side == 0 {
                ring.reverse();
            }
            let mut uses = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let (lo, hi) = (p.min(q), p.max(q));
                let first = (lo, hi) == (0, 1);
                let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                    let (from, to) = (corner(lo), corner(hi));
                    let line = w.line(from, std::array::from_fn(|i| to[i] - from[i]));
                    w.edge(if first { twin } else { vertices[lo] }, vertices[hi], line)
                });
                let along = p == lo;
                loops += usize::from(first);
                let here = first && (extra.both || loops == 1);
                if here && along {
                    uses.extend(more.iter().map(|e| (e.0, true)));
                }
                uses.push((edge, along));
                if here && !along {
                    uses.extend(more.iter().rev().map(|e| (e.0, false)));
                }
            }
            let unit =
                |k: usize, x: f64| -> V { std::array::from_fn(|i| if i == k { x } else { 0.0 }) };
            let normal = unit(a, if side == 0 { -1.0 } else { 1.0 });
            let plane = w.placed("PLANE", corner(side), normal, unit(b, 1.0), "");
            faces.push(w.face(&uses, plane));
        }
    }
    let shell = w.add(format!("CLOSED_SHELL('',({}))", list(&faces)));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    (w.file(solid), more)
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

/// `extra`'s block is the block, and each edge too many is noted once, with nothing else.
fn is_the_block(extra: Extra) {
    let (ex, more) = block(extra);
    let b = built(&ex).unwrap_or_else(|e| panic!("{extra:?}: {e}"));
    assert!(
        b.findings.list.is_empty(),
        "{extra:?}: {:?}",
        b.findings.list
    );
    assert_eq!(b.body.regions().filter(|r| r.is_solid()).count(), 1);
    assert_eq!(
        (
            b.body.faces().len(),
            b.body.edges().len(),
            b.body.vertices().len()
        ),
        (6, 12, 8),
        "{extra:?}"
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
    assert!((v - truth).abs() <= 1e-9 * truth, "{extra:?}: {v}");
    let noted: Vec<(u64, [u64; 2])> = b
        .notes
        .iter()
        .map(|n| match *n {
            Note::EdgeCollapsed { edge, vertices } => (edge, vertices),
            n => panic!("{extra:?}: {n:?}"),
        })
        .collect();
    assert_eq!(noted, more, "{extra:?}");
}

const ONE: Extra = Extra {
    twin: None,
    on: On::Line,
    count: 1,
    both: true,
};

#[test]
fn a_line_from_a_vertex_to_itself_is_left_out() {
    for both in [true, false] {
        for count in [1, 2] {
            is_the_block(Extra { both, count, ..ONE });
        }
    }
}

#[test]
fn a_line_between_two_vertices_at_one_point_is_left_out() {
    for count in [1, 2] {
        is_the_block(Extra {
            twin: Some(0.0),
            count,
            ..ONE
        });
    }
}

/// The edge is 5e-8 mm long, the file states 1e-7 mm, and the document's zone is above both.
#[test]
fn a_line_shorter_than_the_files_accuracy_is_left_out() {
    is_the_block(Extra {
        twin: Some(5e-8),
        ..ONE
    });
}

/// The line may be wrapped, and nothing is asked of its direction.
#[test]
fn the_line_is_known_however_it_is_written() {
    for on in [On::NoDirection, On::SurfaceCurve, On::Trimmed] {
        for twin in [None, Some(0.0)] {
            is_the_block(Extra { twin, on, ..ONE });
        }
    }
}

/// Whether the reader refused `e`'s curve as nested past its depth.
fn is_too_deep(e: &BuildError) -> bool {
    let BuildError::Malformed(e) = e else {
        return false;
    };
    let mut e: &P21Error = e;
    while let P21Error::Within { source, .. } = e {
        e = source;
    }
    matches!(e, P21Error::Exhausted(Limit::TooDeep { limit, .. }) if *limit == MAX_GEOM_DEPTH)
}

/// The line is found under as many curves as the reader follows and no further. One deeper, or
/// under curves that wrap each other, the edge stays and the reader refuses its curve.
#[test]
fn the_line_is_known_as_deep_as_the_reader_reads() {
    for twin in [None, Some(0.0)] {
        for depth in [2, 8, 9, MAX_GEOM_DEPTH] {
            let on = On::Wrapped(depth);
            is_the_block(Extra { twin, on, ..ONE });
        }
        for on in [On::Wrapped(MAX_GEOM_DEPTH + 1), On::Ring] {
            let (ex, _) = block(Extra { twin, on, ..ONE });
            let e = built(&ex).expect_err("no line within the reader's depth");
            assert!(is_too_deep(&e), "{on:?}: {e:?}");
        }
    }
}

/// The block with a square hole through it, 10 by 10 about its middle, whose rims are
/// `POLY_LOOP`s: its bottom and its top are bounded by a loop of each kind. The bottom's
/// `EDGE_LOOP`, and no other, has an edge on a `LINE` from a vertex to itself at the block's
/// first corner, that vertex the corner's own or, where not `met`, the one opposite. The edge
/// too many with it.
fn block_with_a_hole(met: bool) -> (Exchange, u64) {
    let mut w = W::default();
    let corner = |i: usize| -> V { std::array::from_fn(|k| SIZE[k] * f64::from(i >> k & 1 == 1)) };
    let vertices: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
    let line = w.line([0.0; 3], X);
    let at = vertices[if met { 0 } else { 3 }];
    let still = w.edge(at, at, line);
    let mut edges = std::collections::BTreeMap::new();
    let mut faces = Vec::new();
    // The hole's corners, the lower four and the upper.
    let rim: Vec<u64> = [0.0, SIZE[2]]
        .iter()
        .flat_map(|&z| [[5.0, 10.0], [15.0, 10.0], [15.0, 20.0], [5.0, 20.0]].map(|p| (p, z)))
        .map(|([x, y], z)| w.xyz("CARTESIAN_POINT", [x, y, z]))
        .collect();
    for a in 0..3 {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        for side in [0, 1 << a] {
            let mut ring = [side, side | 1 << b, side | 1 << b | 1 << c, side | 1 << c];
            if side == 0 {
                ring.reverse();
            }
            let bottom = a == 2 && side == 0;
            let mut uses = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let (lo, hi) = (p.min(q), p.max(q));
                let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                    let (from, to) = (corner(lo), corner(hi));
                    let line = w.line(from, std::array::from_fn(|i| to[i] - from[i]));
                    w.edge(vertices[lo], vertices[hi], line)
                });
                if bottom && p == 0 {
                    uses.push((still, true));
                }
                uses.push((edge, p == lo));
            }
            let unit =
                |k: usize, x: f64| -> V { std::array::from_fn(|i| if i == k { x } else { 0.0 }) };
            let normal = unit(a, if side == 0 { -1.0 } else { 1.0 });
            let plane = w.placed("PLANE", corner(side), normal, unit(b, 1.0), "");
            let outer = w.bound(&uses);
            let mut bounds = vec![outer];
            if a == 2 {
                // Clockwise about the face's normal.
                let mut hole: Vec<u64> = rim[if bottom { 0..4 } else { 4..8 }].to_vec();
                if !bottom {
                    hole.reverse();
                }
                bounds.push(w.poly(&hole, "FACE_BOUND"));
            }
            faces.push(w.add(format!(
                "ADVANCED_FACE('',({}),#{plane},.T.)",
                list(&bounds)
            )));
        }
    }
    for (k, normal) in [
        (0, [0.0, 1.0, 0.0]),
        (1, neg(X)),
        (2, [0.0, -1.0, 0.0]),
        (3, X),
    ] {
        let next = (k + 1) % 4;
        let at = [
            [5.0, 10.0, 0.0],
            [15.0, 10.0, 0.0],
            [15.0, 20.0, 0.0],
            [5.0, 20.0, 0.0],
        ][k];
        let plane = w.placed("PLANE", at, normal, Z, "");
        let bound = w.poly(
            &[rim[next], rim[k], rim[k + 4], rim[next + 4]],
            "FACE_OUTER_BOUND",
        );
        faces.push(w.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")));
    }
    let shell = w.add(format!("CLOSED_SHELL('',({}))", list(&faces)));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    (w.file(solid), still)
}

/// A face bounded by a `POLY_LOOP` beside its `EDGE_LOOP` is looked at like any other: the edge
/// is left out where the loop runs on without it, and refused where its vertex is another.
#[test]
fn a_loop_beside_a_poly_loop_is_looked_at_too() {
    let (ex, still) = block_with_a_hole(true);
    let b = built(&ex).unwrap_or_else(|e| panic!("{e}"));
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert_eq!(
        (
            b.body.faces().len(),
            b.body.edges().len(),
            b.body.vertices().len()
        ),
        (10, 24, 16)
    );
    assert!(
        matches!(*b.notes, [Note::EdgeCollapsed { edge, .. }] if edge == still),
        "{:?}",
        b.notes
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
    let truth = (SIZE[0] * SIZE[1] - 100.0) * SIZE[2];
    assert!((v - truth).abs() <= 1e-9 * truth, "{v}");

    let (ex, still) = block_with_a_hole(false);
    let e = built(&ex).expect_err("a vertex that is not the loop's");
    assert!(
        matches!(e, BuildError::Degenerate { edge } if edge == still),
        "{e:?}"
    );
}

/// A disc of radius 5 bounded by one circle on one vertex: the full turn stays, noted as
/// nothing.
#[test]
fn a_full_circle_on_one_vertex_stays_an_edge() {
    let mut w = W::default();
    let v = w.vertex([5.0, 0.0, 0.0]);
    let circle = w.placed("CIRCLE", [0.0; 3], Z, X, ",5.");
    let rim = w.edge(v, v, circle);
    let plane = w.placed("PLANE", [0.0; 3], Z, X, "");
    let face = w.face(&[(rim, true)], plane);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let b = built(&w.file(model)).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(
        (b.body.edges().len(), b.body.vertices().len()),
        (1, 1),
        "{:?}",
        b.notes
    );
    assert!(b.notes.is_empty(), "{:?}", b.notes);
    let a = area(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let truth = 25.0 * std::f64::consts::PI;
    assert!((a - truth).abs() <= 1e-9 * truth, "{a}");
}

/// The faces of the block on its eight `vertices`, each an `EDGE_LOOP`: along x, y and z in turn,
/// the lower one first. `more` gives the uses, as written, before the block's own edge that
/// leaves a corner in the loop of a face.
fn block_faces<'a>(
    w: &mut W,
    vertices: &[u64],
    more: impl Fn(usize, usize) -> Vec<(u64, &'a str)>,
) -> Vec<u64> {
    let mut edges = std::collections::BTreeMap::new();
    let mut faces = Vec::new();
    for a in 0..3 {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        for side in [0, 1 << a] {
            let mut ring = [side, side | 1 << b, side | 1 << b | 1 << c, side | 1 << c];
            if side == 0 {
                ring.reverse();
            }
            let mut uses = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let (lo, hi) = (p.min(q), p.max(q));
                let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                    let (from, to) = (corner(lo), corner(hi));
                    let line = w.line(from, std::array::from_fn(|i| to[i] - from[i]));
                    w.edge(vertices[lo], vertices[hi], line)
                });
                uses.extend(more(faces.len(), p));
                uses.push((edge, if p == lo { ".T." } else { ".F." }));
            }
            let unit =
                |k: usize, x: f64| -> V { std::array::from_fn(|i| if i == k { x } else { 0.0 }) };
            let normal = unit(a, if side == 0 { -1.0 } else { 1.0 });
            let plane = w.placed("PLANE", corner(side), normal, unit(b, 1.0), "");
            let bound = w.bound_as_written(&uses);
            faces.push(w.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")));
        }
    }
    faces
}

/// The block's corner `i`, its bits x, y and z.
fn corner(i: usize) -> V {
    std::array::from_fn(|k| SIZE[k] * f64::from(i >> k & 1 == 1))
}

/// Where [`block_faces`] puts the block's bottom and its top.
const BOTTOM: usize = 4;
const TOP: usize = 5;

/// The file of one solid of `faces`.
fn solid(mut w: W, faces: &[u64]) -> Exchange {
    let shell = w.add(format!("CLOSED_SHELL('',({}))", list(faces)));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    w.file(solid)
}

/// The block with a face of no size at its first corner: two edges on `LINE`s from a vertex to
/// itself, written as `on` says, in the loop of the block's bottom at that corner and in a loop
/// of their own, the face listed first or last. Their vertex is the corner's own or, where not
/// `met`, the one opposite. The two edges and the face with it.
fn block_with_a_dot(met: bool, on: On, first: bool) -> (Exchange, [u64; 2], u64) {
    let mut w = W::default();
    let vertices: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
    let at = if met { 0 } else { 3 };
    let (still, dot) = dot(&mut w, at, vertices[at], on);
    let mut faces = block_faces(&mut w, &vertices, |face, p| {
        if (face, p) == (BOTTOM, 0) {
            still.map(|e| (e, ".T.")).to_vec()
        } else {
            Vec::new()
        }
    });
    faces.insert(if first { 0 } else { faces.len() }, dot);
    (solid(w, &faces), still, dot)
}

/// Two edges on `LINE`s from the `vertex` at corner `at` to itself, written as `on` says, and a
/// face bounded by them alone.
fn dot(w: &mut W, at: usize, vertex: u64, on: On) -> ([u64; 2], u64) {
    let still = [X, Z].map(|along| {
        let still = on == On::NoDirection;
        let line = w.line(corner(at), if still { [0.0; 3] } else { along });
        let curve = match on {
            On::SurfaceCurve => w.wrap(line, 1),
            On::Trimmed => w.wrap(line, 0),
            _ => line,
        };
        w.edge(vertex, vertex, curve)
    });
    let plane = w.placed("PLANE", corner(at), Z, X, "");
    let dot = w.face(&[(still[1], false), (still[0], false)], plane);
    (still, dot)
}

/// A face of nothing but such edges goes with them, and the block is the block. Where their
/// vertex is another corner's, the face does not hide that: each of them is noted beside it.
#[test]
fn a_face_of_no_size_does_not_hide_an_edge_at_another_corner() {
    for on in [On::Line, On::NoDirection, On::SurfaceCurve, On::Trimmed] {
        for first in [true, false] {
            let (ex, _, dot) = block_with_a_dot(true, on, first);
            let b = built(&ex).unwrap_or_else(|e| panic!("{on:?}, first {first}: {e}"));
            assert!(b.findings.list.is_empty(), "{on:?}: {:?}", b.findings.list);
            assert_eq!(
                (
                    b.body.faces().len(),
                    b.body.edges().len(),
                    b.body.vertices().len()
                ),
                (6, 12, 8),
                "{on:?}, first {first}"
            );
            assert!(
                matches!(*b.notes, [Note::SliverDropped { face, pairs: 0 }] if face == dot),
                "{on:?}, first {first}: {:?}",
                b.notes
            );

            let (ex, still, dot) = block_with_a_dot(false, on, first);
            let b = built(&ex).unwrap_or_else(|e| panic!("{on:?}, first {first}: {e}"));
            assert_eq!(counts(&b), (6, 12, 8), "{on:?}, first {first}");
            assert!(b.findings.list.is_empty(), "{on:?}: {:?}", b.findings.list);
            assert_eq!(edges_noted(&b, dot), still, "{on:?}: {:?}", b.notes);
        }
    }
}

/// The edges of no length `b` notes, in order. Its only other note is that the face `dropped`
/// is left out.
fn edges_noted(b: &Built, dropped: u64) -> Vec<u64> {
    let mut faces = Vec::new();
    let mut edges = Vec::new();
    for note in &b.notes {
        match note {
            Note::EdgeCollapsed { edge, .. } => edges.push(*edge),
            Note::SliverDropped { face, pairs: 0 } => faces.push(*face),
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(faces, [dropped], "{:?}", b.notes);
    edges.sort_unstable();
    edges
}

/// The edge's vertex may be a second `VERTEX_POINT` at the corner's coordinates, which nothing
/// else uses: the loop runs on without it there too, and the block is the block, with a face of
/// no size on the edge and without one.
#[test]
fn an_edge_on_a_second_vertex_at_the_corner_is_left_out() {
    for with_dot in [false, true] {
        let mut w = W::default();
        let vertices: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
        let second = w.vertex(corner(0));
        let (still, dot) = dot(&mut w, 0, second, On::Line);
        let mut faces = block_faces(&mut w, &vertices, |face, p| {
            if (face, p) == (BOTTOM, 0) {
                still.map(|e| (e, ".T.")).to_vec()
            } else {
                Vec::new()
            }
        });
        if with_dot {
            faces.push(dot);
        }
        let b = built(&solid(w, &faces)).unwrap_or_else(|e| panic!("dot {with_dot}: {e}"));
        assert_eq!(counts(&b), (6, 12, 8), "dot {with_dot}: {:?}", b.notes);
        assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
        let v = volume(
            &b.body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - 6000.0).abs() <= 1e-6, "dot {with_dot}: {v}");
    }
}

/// Two faces of no size may share one loop, and one may be listed twice: the loop's edges are used
/// twice in all, by nothing else, so both go and the block is the block. A third use of the loop
/// is one too many for a solid, and the body is refused by an edge of it.
#[test]
fn faces_of_no_size_on_one_loop_go_together() {
    for (faces_of_loop, times) in [(2, 1), (1, 2), (3, 1), (1, 3)] {
        let what = format!("{faces_of_loop} faces, each listed {times} times");
        let mut w = W::default();
        let vertices: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
        let still = [X, Z].map(|along| {
            let line = w.line(corner(0), along);
            w.edge(vertices[0], vertices[0], line)
        });
        let plane = w.placed("PLANE", corner(0), Z, X, "");
        let bound = w.bound(&still.map(|e| (e, true)));
        let dots: Vec<u64> = (0..faces_of_loop)
            .map(|_| w.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")))
            .collect();
        let mut faces = block_faces(&mut w, &vertices, |_, _| Vec::new());
        let listed = dots.repeat(times);
        faces.extend(&listed);
        let b = built(&solid(w, &faces));
        if listed.len() > 2 {
            let e = b.expect_err(&what);
            assert!(
                matches!(e, BuildError::Degenerate { edge } if still.contains(&edge)),
                "{what}: {e:?}"
            );
            continue;
        }
        let b = b.unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(counts(&b), (6, 12, 8), "{what}: {:?}", b.notes);
        assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
        let noted: Vec<Note> = (listed.iter())
            .map(|&face| Note::SliverDropped { face, pairs: 0 })
            .collect();
        assert_eq!(b.notes, noted, "{what}");
        let v = volume(
            &b.body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - 6000.0).abs() <= 1e-6, "{what}: {v}");
    }
}

/// The counts of the faces, the edges and the vertices of `b`.
fn counts(b: &Built) -> (usize, usize, usize) {
    let b = &b.body;
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

/// A use the reader cannot follow, its orientation `$`, is a use all the same. An edge of no
/// length with one stays, wherever the loop has it, and the body is refused, though another loop
/// uses the edge as it should. A face of no size takes the edge with it all the same, as long as
/// no more than two of its uses can be read: the block is the block, and the edge is noted.
#[test]
fn an_edge_with_a_use_that_cannot_be_read_is_not_left_out() {
    // The edge's own corner has no part in the top's loop: every use there is misplaced.
    for (corner_of_top, way) in [(4, ".T."), (4, "$"), (7, "$")] {
        for with_dot in [false, true] {
            let what = format!("corner {corner_of_top}, {way}, with a dot {with_dot}");
            let mut w = W::default();
            let vertices: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
            let (still, dot) = dot(&mut w, 0, vertices[0], On::Line);
            let mut faces = block_faces(&mut w, &vertices, |face, p| match (face, p) {
                (BOTTOM, 0) => still.map(|e| (e, ".T.")).to_vec(),
                (TOP, p) if p == corner_of_top => vec![(still[0], way)],
                _ => Vec::new(),
            });
            if with_dot {
                faces.push(dot);
            }
            match built(&solid(w, &faces)) {
                Ok(b) if with_dot && way == "$" => {
                    assert_eq!(counts(&b), (6, 12, 8), "{what}");
                    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
                    assert_eq!(edges_noted(&b, dot), [still[0]], "{what}");
                }
                b => assert!(
                    b.is_err() && !(with_dot && way == "$"),
                    "{what}: {:?}",
                    b.map(|b| b.notes)
                ),
            }
        }
    }
    // In the right place in both loops, with an orientation and without one.
    for (way, read) in [(".F.", true), ("$", false)] {
        let mut w = W::default();
        let vertices: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
        let (still, _) = dot(&mut w, 0, vertices[0], On::Line);
        let faces = block_faces(&mut w, &vertices, |face, p| match (face, p) {
            (BOTTOM, 0) => vec![(still[0], ".T.")],
            (0, 0) => vec![(still[0], way)],
            _ => Vec::new(),
        });
        match built(&solid(w, &faces)) {
            Ok(b) if read => assert_eq!(counts(&b), (6, 12, 8), "{way}"),
            b => assert_eq!(b.is_ok(), read, "{way}: {:?}", b.map(|b| b.notes)),
        }
    }
}

/// Two such lines and nothing else are no loop.
#[test]
fn a_loop_of_edges_without_length_is_refused_by_an_edge() {
    let mut w = W::default();
    let v = w.vertex([0.0; 3]);
    let lines = [X, Z].map(|d| w.line([0.0; 3], d));
    let edges = lines.map(|l| w.edge(v, v, l));
    let plane = w.placed("PLANE", [0.0; 3], Z, X, "");
    let face = w.face(&edges.map(|e| (e, true)), plane);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let e = built(&w.file(model)).expect_err("no loop");
    assert!(
        matches!(e, BuildError::Degenerate { edge } if edges.contains(&edge)),
        "{e:?}"
    );
}
