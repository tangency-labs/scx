// Written for solidcorex. Apache-2.0.
//! What a file states as its accuracy takes no side out of a `POLY_LOOP` (#4849): a cube of 10
//! whose top steps up along its middle reads as the closed solid it is, however coarse the file
//! says its points are, from a step of exactly the resolution (1e-5) up. A thinner step is no face:
//! its corners are made one in every face, and the cube closes without it. With `EDGE_CURVE`s it is
//! the same (#4951). Volumes by hand. Each
//! file is written here entity by entity, in millimetres or inches.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stdout
)]

use std::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_p21::{Exchange, parse};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{BuildError, Built, Import, Note, ReadOptions, SolidOrSheet, import};

type V = [f64; 3];

/// The accuracies a file may state.
const STATED: [f64; 5] = [1e-7, 1e-4, 1e-3, 1e-2, 0.1];

/// How the faces are written.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// `FACE_SURFACE`s on planes, each with a `POLY_LOOP`.
    OnPlanes,
    /// `FACE`s, which name no surface.
    Bare,
    /// `ADVANCED_FACE`s with `EDGE_CURVE`s on `LINE`s.
    Edges,
}

const KINDS: [Kind; 3] = [Kind::OnPlanes, Kind::Bare, Kind::Edges];

#[derive(Default)]
struct W {
    s: String,
    n: u64,
    /// One unit of the file in mm.
    unit: f64,
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

fn sub(a: V, b: V) -> V {
    core::array::from_fn(|i| a[i] - b[i])
}

fn cross(a: V, b: V) -> V {
    core::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

impl W {
    fn new(unit: f64) -> Self {
        Self {
            unit,
            ..Self::default()
        }
    }

    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }

    /// The point `p`, in mm.
    fn point(&mut self, p: V) -> u64 {
        let [x, y, z] = p.map(|c| c / self.unit);
        self.add(format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    fn direction(&mut self, d: V) -> u64 {
        let long = d.iter().map(|c| c * c).sum::<f64>().sqrt();
        let d = d.map(|c| c / long);
        self.add(format!("DIRECTION('',({:?},{:?},{:?}))", d[0], d[1], d[2]))
    }

    /// The plane of the polygon `of`, its normal the way the polygon turns.
    fn plane(&mut self, of: &[V]) -> u64 {
        let normal = of.windows(2).fold([0.0; 3], |n, w| {
            let c = cross(sub(w[0], of[0]), sub(w[1], of[0]));
            core::array::from_fn(|i| n[i] + c[i])
        });
        let o = self.point(of[0]);
        let (z, x) = (self.direction(normal), self.direction(sub(of[1], of[0])));
        let at = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format!("PLANE('',#{at})"))
    }

    /// The file whose body is `item`, its accuracy stated as `stated` mm.
    fn file(mut self, item: u64, stated: f64) -> Exchange {
        let mut long = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        if self.unit != 1.0 {
            let size = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
            let of = self.add(format!(
                "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({:?}),#{long})",
                self.unit
            ));
            long = self.add(format!(
                "(CONVERSION_BASED_UNIT('INCH',#{of})LENGTH_UNIT()NAMED_UNIT(#{size}))"
            ));
        }
        let turn = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let within = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({:?}),#{long},'distance_accuracy_value','')",
            stated / self.unit
        ));
        let context = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{within}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{long},#{turn}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!("SHAPE_REPRESENTATION('',(#{item}),#{context})"));
        parse(&format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
             FILE_NAME('t','',(''),(''),'','','');\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.s
        ))
        .unwrap()
        .exchange
    }

    /// The closed solid of the polygons `faces` of `points`, wound anticlockwise from outside.
    fn solid(&mut self, points: &[V], faces: &[Vec<usize>], kind: Kind) -> u64 {
        let p: Vec<u64> = points.iter().map(|&q| self.point(q)).collect();
        let edged = kind == Kind::Edges;
        let vertices: Vec<u64> = (p.iter().filter(|_| edged))
            .map(|p| self.add(format!("VERTEX_POINT('',#{p})")))
            .collect();
        let mut edges: Vec<([usize; 2], u64)> = Vec::new();
        let mut made = Vec::new();
        for f in faces {
            let at: Vec<V> = f.iter().map(|&i| points[i]).collect();
            let l = if edged {
                let uses: Vec<u64> = (0..f.len())
                    .map(|k| {
                        let (a, b) = (f[k], f[(k + 1) % f.len()]);
                        let known = edges.iter().find(|(e, _)| *e == [b, a]).map(|e| e.1);
                        let edge = known.unwrap_or_else(|| {
                            let (o, d) = (p[a], self.direction(sub(points[b], points[a])));
                            let v = self.add(format!("VECTOR('',#{d},1.)"));
                            let line = self.add(format!("LINE('',#{o},#{v})"));
                            let (s, e) = (vertices[a], vertices[b]);
                            let e = self.add(format!("EDGE_CURVE('',#{s},#{e},#{line},.T.)"));
                            edges.push(([a, b], e));
                            e
                        });
                        let way = if known.is_some() { ".F." } else { ".T." };
                        self.add(format!("ORIENTED_EDGE('',*,*,#{edge},{way})"))
                    })
                    .collect();
                self.add(format!("EDGE_LOOP('',({}))", list(&uses)))
            } else {
                let ids: Vec<u64> = f.iter().map(|&i| p[i]).collect();
                self.add(format!("POLY_LOOP('',({}))", list(&ids)))
            };
            let bound = self.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
            made.push(if kind == Kind::Bare {
                self.add(format!("FACE('',(#{bound}))"))
            } else {
                let plane = self.plane(&at);
                let name = if edged {
                    "ADVANCED_FACE"
                } else {
                    "FACE_SURFACE"
                };
                self.add(format!("{name}('',(#{bound}),#{plane},.T.)"))
            });
        }
        let shell = self.add(format!("CLOSED_SHELL('',({}))", list(&made)));
        let name = if edged {
            "MANIFOLD_SOLID_BREP"
        } else {
            "FACETED_BREP"
        };
        self.add(format!("{name}('',#{shell})"))
    }
}

/// A cube of 10 whose top is `step` higher from y = 5 on: its corners and its faces, the face of
/// the step the fourth.
fn stepped(step: f64) -> (Vec<V>, Vec<Vec<usize>>) {
    let (low, high) = (10.0, 10.0 + step);
    let mut points = Vec::new();
    for [y0, y1, z] in [[0.0, 10.0, 0.0], [0.0, 5.0, low], [5.0, 10.0, high]] {
        points.extend([[0.0, y0, z], [10.0, y0, z], [10.0, y1, z], [0.0, y1, z]]);
    }
    let faces = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 5, 4],
        vec![4, 5, 6, 7],
        vec![7, 6, 9, 8],
        vec![8, 9, 10, 11],
        vec![2, 3, 11, 10],
        vec![1, 2, 10, 9, 6, 5],
        vec![0, 4, 7, 8, 11, 3],
    ];
    (points, faces)
}

/// `points` turned about two axes and moved, so that no face is square to an axis.
fn askew(points: &mut [V]) {
    let ((s, c), (t, d)) = (fmath::sin_cos(0.7), fmath::sin_cos(-1.1));
    for p in points {
        let [x, y, z] = *p;
        let (x, y) = (c * x - s * y, s * x + c * y);
        let (y, z) = (d * y - t * z, t * y + d * z);
        *p = [x + 31.5, y - 17.25, z + 6.75];
    }
}

fn run<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn read(ex: &Exchange, proofs: Proofs) -> Import {
    run(proofs, |cx| {
        import(ex, &ReadOptions::default(), cx).unwrap()
    })
}

/// The one body of `ex`, a solid that the full check finds nothing in.
fn solid(ex: &Exchange, proofs: Proofs, what: &str) -> Built {
    let mut made = read(ex, proofs);
    assert!(made.unbuilt.is_empty(), "{what}: {:?}", made.unbuilt);
    assert_eq!(made.built.len(), 1, "{what}");
    let b = made.built.remove(0);
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    let full = run(proofs, |cx| {
        scx_check::check(&b.body, cx, scx_check::Scope::Full).unwrap()
    });
    assert!(full.is_clean(), "{what}: {full:?}");
    b
}

fn size(b: &Brep) -> f64 {
    let (mut work, stop) = (Budget::new(1 << 40), Stop::new());
    let all = RelAccuracy::new(1e-12).unwrap();
    volume(b, all, &mut Scratch::default(), &mut work, &stop)
        .unwrap()
        .value
}

/// Faces, edges and corners.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn holds(b: &Built, want: [usize; 3], volume: f64, within: f64, what: &str) {
    assert_eq!(counts(&b.body), want, "{what}: {:?}", b.notes);
    let v = size(&b.body);
    println!("{what}: {v:.9}, by hand {volume:.9}");
    assert!((v - volume).abs() <= within, "{what}: {v} not {volume}");
}

/// The issue's cube and its step at half, once and twice each stated accuracy, and a little over the
/// resolution: 8 faces, 18 edges, 12 corners and 1000 + 50 times the step, in each way of writing it.
#[test]
fn a_step_under_the_stated_accuracy_stays() {
    for stated in STATED {
        let steps = [0.5, 1.0, 2.0].map(|k| k * stated);
        for step in steps.into_iter().chain([0.002, 2e-5, 1.1e-5]) {
            if step < 1.1e-5 {
                continue;
            }
            for (kind, unit) in KINDS.into_iter().flat_map(|k| [(k, 1.0), (k, 25.4)]) {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let (points, faces) = stepped(step);
                    let mut w = W::new(unit);
                    let item = w.solid(&points, &faces, kind);
                    let what = format!("{kind:?} unit {unit} stated {stated} step {step}");
                    let b = solid(&w.file(item, stated), proofs, &what);
                    holds(&b, [8, 18, 12], 1000.0 + 50.0 * step, 1e-8, &what);
                }
            }
        }
    }
}

/// The same askew, with the faces listed the other way round and each polygon from another corner.
#[test]
fn a_step_stays_wherever_the_cube_stands() {
    for step in [0.002, 2e-5] {
        for first in 0..4 {
            let (mut points, mut faces) = stepped(step);
            askew(&mut points);
            faces.reverse();
            for f in &mut faces {
                f.rotate_left(first);
            }
            for kind in KINDS {
                let mut w = W::new(1.0);
                let item = w.solid(&points, &faces, kind);
                let what = format!("{kind:?} askew step {step} from {first}");
                let b = solid(&w.file(item, 0.1), Proofs::Sample, &what);
                holds(&b, [8, 18, 12], 1000.0 + 50.0 * step, 1e-7, &what);
            }
        }
    }
}

/// A step of exactly the resolution is a step.
#[test]
fn a_step_of_exactly_the_resolution_stays() {
    for kind in [Kind::OnPlanes, Kind::Bare] {
        for (stated, unit) in [(1e-7, 1.0), (1e-5, 1.0), (0.1, 1.0), (0.1, 25.4)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (points, faces) = stepped(1e-5);
                let mut w = W::new(unit);
                let item = w.solid(&points, &faces, kind);
                let what = format!("{kind:?} unit {unit} stated {stated}");
                let b = solid(&w.file(item, stated), proofs, &what);
                holds(&b, [8, 18, 12], 1000.0005, 1e-8, &what);
            }
        }
    }
}

/// [`stepped`] with a point in the middle of each of the step's two upright sides, in both faces that
/// have the side.
fn stepped_in_two(step: f64) -> (Vec<V>, Vec<Vec<usize>>) {
    let (mut points, mut faces) = stepped(step);
    for [low, high] in [[6, 9], [7, 8]] {
        let (mid, [x, y, _]) = (points.len(), points[low]);
        points.push([x, y, 10.0 + step / 2.0]);
        for f in &mut faces {
            let n = f.len();
            let side = (0..n).find(|&k| {
                let ends = [f[k], f[(k + 1) % n]];
                ends == [low, high] || ends == [high, low]
            });
            if let Some(k) = side {
                f.insert(k + 1, mid);
            }
        }
    }
    (points, faces)
}

/// A point in the middle of the step's short sides takes no step of the resolution away: the two thin
/// halves are one corner only where the whole side is thinner too. Else the solid is refused by the
/// loop, and read as written once the halves are sides themselves. So near the origin and 9e6 from it.
#[test]
fn a_step_in_two_halves_goes_only_where_the_whole_is_thin() {
    for step in [9e-6, 1e-5, 1.01e-5, 1.4e-5, 2.2e-5] {
        for (turned, up) in [(false, 0.0), (true, 0.0), (false, 9e6), (true, 9e6)] {
            for (kind, unit) in [(Kind::OnPlanes, 1.0), (Kind::Bare, 1.0), (Kind::Bare, 25.4)] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let (mut points, mut faces) = stepped_in_two(step);
                    for p in &mut points {
                        p[2] += up;
                    }
                    if turned {
                        faces.reverse();
                    }
                    let mut w = W::new(unit);
                    let item = w.solid(&points, &faces, kind);
                    let ex = w.file(item, 0.1);
                    let what = format!("{kind:?} unit {unit} step {step} up {up} {turned}");
                    // The volume's own rounding grows with the distance.
                    let within = if up == 0.0 { 1e-8 } else { 1e-2 };
                    if step < 1e-5 {
                        let b = solid(&ex, proofs, &what);
                        holds(&b, [7, 15, 10], 1000.0, 1e-3_f64.max(within), &what);
                    } else if step > 2e-5 {
                        let b = solid(&ex, proofs, &what);
                        holds(&b, [8, 20, 14], 1000.0 + 50.0 * step, within, &what);
                    } else {
                        let made = read(&ex, proofs);
                        assert!(made.built.is_empty(), "{what}");
                        let [un] = &made.unbuilt[..] else {
                            panic!("{what}: {:?}", made.unbuilt)
                        };
                        let why = &un.why;
                        assert!(
                            matches!(why, BuildError::Degenerate { .. }),
                            "{what}: {why:?}"
                        );
                    }
                }
            }
        }
    }
}

/// The limit leaves room for the rounding of the coordinates: 9e6 from the origin a step of 0.999 of the
/// resolution stays, where near the origin it goes.
#[test]
fn a_step_a_rounding_under_the_resolution_stays_far_out() {
    for (up, want) in [(0.0, [7, 15, 10]), (9e6, [8, 18, 12])] {
        let (mut points, faces) = stepped(0.999e-5);
        for p in &mut points {
            p[2] += up;
        }
        let mut w = W::new(1.0);
        let item = w.solid(&points, &faces, Kind::Bare);
        let what = format!("up {up}");
        let b = solid(&w.file(item, 0.1), Proofs::Prove, &what);
        holds(&b, want, 1000.0, 1e-2, &what);
    }
}

/// A thinner one is none: the cube closes with one top in two halves, the face of the step left out by
/// its name and its two short sides too, each once.
#[test]
fn a_step_thinner_than_the_resolution_closes_up() {
    for step in [9.9e-6, 5e-6, 1e-9] {
        for turned in [false, true] {
            for (kind, unit) in [(Kind::OnPlanes, 1.0), (Kind::Bare, 1.0), (Kind::Bare, 25.4)] {
                for (stated, proofs) in [(1e-7, Proofs::Prove), (0.1, Proofs::Sample)] {
                    let (points, mut faces) = stepped(step);
                    if turned {
                        faces.reverse();
                    }
                    let mut w = W::new(unit);
                    let item = w.solid(&points, &faces, kind);
                    let what = format!("{kind:?} unit {unit} stated {stated} step {step}");
                    let b = solid(&w.file(item, stated), proofs, &what);
                    holds(&b, [7, 15, 10], 1000.0, 1e-3, &what);
                    let sides: Vec<[u64; 2]> = (b.notes.iter())
                        .filter_map(|n| match n {
                            Note::EdgeCollapsed { vertices, .. } => Some(*vertices),
                            _ => None,
                        })
                        .collect();
                    // The corners are the first entities, in the order of `stepped`.
                    assert_eq!(sides.len(), 2, "{what}: {:?}", b.notes);
                    assert!(
                        sides.contains(&[8, 9]) && sides.contains(&[7, 10]),
                        "{what}"
                    );
                    let faces = b.notes.iter();
                    let gone = faces.filter(|n| matches!(n, Note::SliverDropped { .. }));
                    assert_eq!(gone.count(), 1, "{what}: {:?}", b.notes);
                }
            }
        }
    }
}

/// The solid is refused by the name of a loop, not built with two faces back to back.
fn refused_by_its_loop(points: &[V], faces: &[Vec<usize>], what: &str) {
    for kind in [Kind::OnPlanes, Kind::Bare] {
        for reversed in [false, true] {
            let mut faces = faces.to_vec();
            if reversed {
                faces.reverse();
            }
            let mut w = W::new(1.0);
            let item = w.solid(points, &faces, kind);
            let made = read(&w.file(item, 1e-3), Proofs::Prove);
            let notes = made.built.first().map(|b| &b.notes);
            assert!(notes.is_none(), "{what} {kind:?}: {notes:?}");
            let [un] = &made.unbuilt[..] else {
                panic!("{what} {kind:?}: {:?}", made.unbuilt)
            };
            assert!(
                matches!(un.why, BuildError::Degenerate { .. }),
                "{what} {kind:?}: {un:?}"
            );
        }
    }
}

/// The block 10 by 10 by 10 with a fin 10 long, 5 high and `thick` on its top, flush with its front:
/// front and fin are one face. With `slit` a groove as deep and wide, beside a front wall of 2.
fn fin(thick: f64, slit: bool) -> (Vec<V>, Vec<Vec<usize>>) {
    // The outline across, anticlockwise seen from x = 10.
    let across: Vec<[f64; 2]> = if slit {
        let y = 2.0 + thick;
        vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [y, 10.0],
            [y, 5.0],
            [2.0, 5.0],
            [2.0, 10.0],
            [0.0, 10.0],
        ]
    } else {
        vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [thick, 10.0],
            [thick, 15.0],
            [0.0, 15.0],
        ]
    };
    let n = across.len();
    let points = [0.0, 10.0]
        .into_iter()
        .flat_map(|x| across.iter().map(move |&[y, z]| [x, y, z]))
        .collect();
    let mut faces: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    faces.extend((0..n).map(|k| vec![k, (k + 1) % n, (k + 1) % n + n, k + n]));
    (points, faces)
}

/// A fin and a slit thinner than the resolution would leave two faces back to back; at 2e-5 each
/// is the solid it is.
#[test]
fn a_fin_or_a_slit_thinner_than_the_resolution_is_refused() {
    for slit in [false, true] {
        let (points, faces) = fin(5e-6, slit);
        refused_by_its_loop(&points, &faces, if slit { "slit" } else { "fin" });
        let (points, faces) = fin(2e-5, slit);
        let mut w = W::new(1.0);
        let item = w.solid(&points, &faces, Kind::Bare);
        let b = solid(&w.file(item, 0.1), Proofs::Prove, "2e-5 thick");
        let n = points.len() / 2;
        let by_hand = 1000.0 + if slit { -1e-3 } else { 1e-3 };
        holds(&b, [n + 2, 3 * n, 2 * n], by_hand, 1e-8, "2e-5 thick");
    }
}

/// A wedge whose blunt edge is thinner than the resolution is a sharp one: its two sides are apart
/// all but there. 10 long, 10 wide and 3 high at the back: 150.
#[test]
fn a_wedges_blunt_edge_closes_to_a_sharp_one() {
    for blunt in [5e-6, 2e-5] {
        let across = [[0.0, 0.0], [10.0, 0.0], [10.0, 3.0], [0.0, blunt]];
        let points: Vec<V> = [0.0, 10.0]
            .into_iter()
            .flat_map(|x| across.map(|[y, z]| [x, y, z]))
            .collect();
        let mut faces = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
        faces.extend((0..4).map(|k| vec![k, (k + 1) % 4, (k + 1) % 4 + 4, k + 4]));
        for kind in [Kind::OnPlanes, Kind::Bare] {
            let mut w = W::new(1.0);
            let item = w.solid(&points, &faces, kind);
            let what = format!("{kind:?} blunt {blunt}");
            let b = solid(&w.file(item, 0.1), Proofs::Prove, &what);
            let want = if blunt < 1e-5 { [5, 9, 6] } else { [6, 12, 8] };
            holds(&b, want, 150.0 + 50.0 * blunt, 1e-3, &what);
        }
    }
}

/// A plate thinner than the resolution is no solid: nothing of it is left but one face twice.
#[test]
fn a_plate_thinner_than_the_resolution_is_refused() {
    let corner = |i: usize| [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]][i % 4];
    let points: Vec<V> = (0..8)
        .map(|i| [corner(i)[0], corner(i)[1], if i < 4 { 0.0 } else { 5e-6 }])
        .collect();
    let mut faces = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
    faces.extend((0..4).map(|i| vec![i, (i + 1) % 4, (i + 1) % 4 + 4, i + 4]));
    refused_by_its_loop(&points, &faces, "plate");
}

/// Short sides one after another, farther round than the resolution: none is taken out, and the body is
/// refused by a loop that has one. A post of ten sides of 8e-6 each.
#[test]
fn a_ring_of_thin_sides_wider_than_the_resolution_is_refused() {
    let n = 10;
    let radius = 4e-6 / fmath::sin(core::f64::consts::PI / f64::from(n));
    let mut points = Vec::new();
    for z in [0.0, 10.0] {
        for k in 0..n {
            let (s, c) = fmath::sin_cos(core::f64::consts::TAU * f64::from(k) / f64::from(n));
            points.push([radius * c, radius * s, z]);
        }
    }
    let n = points.len() / 2;
    let mut faces: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    faces.extend((0..n).map(|k| vec![k, (k + 1) % n, (k + 1) % n + n, k + n]));
    let mut w = W::new(1.0);
    let item = w.solid(&points, &faces, Kind::Bare);
    let made = read(&w.file(item, 0.1), Proofs::Prove);
    assert!(made.built.is_empty());
    let why = format!("{:?}", made.unbuilt);
    assert!(why.contains("Degenerate"), "{why}");
}

/// A cube with one corner cut off by `cut` along each edge, the cut face last.
fn cut_corner(cut: f64) -> (Vec<V>, Vec<Vec<usize>>) {
    let c = 10.0 - cut;
    let mut points = Vec::new();
    for z in [0.0, 10.0] {
        points.extend([[0.0, 0.0, z], [10.0, 0.0, z], [0.0, 10.0, z]]);
    }
    points.push([10.0, 10.0, 0.0]);
    points.extend([[c, 10.0, 10.0], [10.0, c, 10.0], [10.0, 10.0, c]]);
    let faces = vec![
        vec![0, 2, 6, 1],
        vec![3, 4, 8, 7, 5],
        vec![0, 1, 4, 3],
        vec![0, 3, 5, 2],
        vec![1, 6, 9, 8, 4],
        vec![6, 2, 5, 7, 9],
        vec![7, 8, 9],
    ];
    (points, faces)
}

/// A face all of whose sides are under the stated accuracy stays, and one whose sides are all
/// thinner than the resolution goes: its corners are one.
#[test]
fn a_small_face_goes_only_under_the_resolution() {
    for kind in [Kind::OnPlanes, Kind::Bare] {
        for (cut, stays) in [(0.05, true), (0.002, true), (1e-5, true), (7e-6, false)] {
            let (points, faces) = cut_corner(cut);
            let mut w = W::new(1.0);
            let item = w.solid(&points, &faces, kind);
            let what = format!("{kind:?} cut {cut}");
            let b = solid(&w.file(item, 0.1), Proofs::Prove, &what);
            let want = if stays { [7, 15, 10] } else { [6, 12, 8] };
            holds(&b, want, 1000.0 - cut * cut * cut / 6.0, 1e-3, &what);
        }
    }
}

/// Written and read again, the cube is the same.
#[test]
fn the_cube_comes_back_as_it_was_written() {
    for step in [0.05, 0.002, 2e-5] {
        for kind in KINDS {
            let (points, faces) = stepped(step);
            let mut w = W::new(1.0);
            let item = w.solid(&points, &faces, kind);
            let what = format!("{kind:?} step {step}");
            let b = solid(&w.file(item, 0.1), Proofs::Prove, &what);
            let doc = Document::default();
            let cx = &mut PlainCx::new();
            let text = write_bodies(
                "part",
                &[Body::new("part", &b.body)],
                &WriteOptions::default(),
                &mut cx.cx(&doc),
            )
            .unwrap()
            .into_parts()
            .0
            .text;
            let again = solid(&parse(&text).unwrap().exchange, Proofs::Prove, &what);
            holds(&again, [8, 18, 12], 1000.0 + 50.0 * step, 1e-8, &what);
        }
    }
}

/// An outline with a step under the stated accuracy, swept 10 far: a face in a `POLY_LOOP`, and a
/// `POLYLINE` round a plane. 1000 and 50 times the step, in 8 faces.
#[test]
fn an_outlines_short_side_stays_in_what_is_swept_from_it() {
    for step in [0.002, 2e-5] {
        for stated in [1e-3, 0.1] {
            for polygon in [true, false] {
                let high = 10.0 + step;
                let corners = [
                    [0.0, 0.0, 0.0],
                    [10.0, 0.0, 0.0],
                    [10.0, 5.0, 0.0],
                    [high, 5.0, 0.0],
                    [high, 10.0, 0.0],
                    [0.0, 10.0, 0.0],
                ];
                let mut w = W::new(1.0);
                let mut p: Vec<u64> = corners.iter().map(|&q| w.point(q)).collect();
                let plane = w.plane(&corners);
                let (area, name) = if polygon {
                    let l = w.add(format!("POLY_LOOP('',({}))", list(&p)));
                    let bound = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
                    let f = w.add(format!("FACE_SURFACE('',(#{bound}),#{plane},.T.)"));
                    (f, "EXTRUDED_FACE_SOLID")
                } else {
                    p.push(p[0]);
                    let l = w.add(format!("POLYLINE('',({}))", list(&p)));
                    let s = w.add(format!("COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{l})"));
                    let b = w.add(format!("OUTER_BOUNDARY_CURVE('',(#{s}),.F.)"));
                    let f = w.add(format!("CURVE_BOUNDED_SURFACE('',#{plane},(#{b}),.F.)"));
                    (f, "EXTRUDED_AREA_SOLID")
                };
                let up = w.direction([0.0, 0.0, 1.0]);
                let item = w.add(format!("{name}('',#{area},#{up},10.)"));
                let what = format!("{name} step {step} stated {stated}");
                let b = solid(&w.file(item, stated), Proofs::Prove, &what);
                holds(&b, [8, 18, 12], 1000.0 + 50.0 * step, 1e-8, &what);
            }
        }
    }
}

/// Work that runs out says so at every limit up to the one that is enough, and a stop is a stop:
/// neither comes out as a refusal of the file, nor as another body.
#[test]
fn work_that_runs_out_or_is_stopped_says_so() {
    let (points, faces) = stepped(5e-6);
    let mut w = W::new(1.0);
    let item = w.solid(&points, &faces, Kind::Bare);
    let ex = w.file(item, 0.1);
    let doc = Document::default();
    let mut enough = false;
    for limit in 0..4_000 {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
        if let [b] = &made.built[..] {
            assert_eq!(counts(&b.body), [7, 15, 10], "{limit}");
            enough = true;
            continue;
        }
        let [un] = &made.unbuilt[..] else {
            panic!("{limit}: {:?}", made.unbuilt)
        };
        assert!(un.why.kind() == ErrorKind::Exhausted, "{limit}: {un:?}");
        assert!(!enough, "{limit}: enough before, and now {un:?}");
    }
    assert!(enough);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    if let Ok(made) = import(&ex, &ReadOptions::default(), &mut cx) {
        assert!(made.built.is_empty());
        let stopped = |u: &scx_step::Unbuilt| matches!(u.why, BuildError::Cancelled);
        assert!(made.unbuilt.iter().all(stopped), "{:?}", made.unbuilt);
    }
}

/// With `EDGE_CURVE`s too a step of exactly the resolution is a step (#4951), written and read again as
/// well, and a thinner one closes up, its two short edges and its face noted.
#[test]
fn an_edge_of_exactly_the_resolution_stays_and_a_shorter_one_goes() {
    for (stated, unit) in [(1e-7, 1.0), (1e-5, 1.0), (0.1, 1.0), (0.1, 25.4)] {
        for turned in [false, true] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let file = |step: f64| {
                    let (points, mut faces) = stepped(step);
                    if turned {
                        faces.reverse();
                    }
                    let mut w = W::new(unit);
                    let item = w.solid(&points, &faces, Kind::Edges);
                    w.file(item, stated)
                };
                let what = format!("unit {unit} stated {stated} turned {turned}");
                let b = solid(&file(1e-5), proofs, &what);
                holds(&b, [8, 18, 12], 1000.0005, 1e-8, &what);
                let text = written(&b.body);
                let again = solid(&parse(&text).unwrap().exchange, proofs, &what);
                holds(&again, [8, 18, 12], 1000.0005, 1e-8, &what);
                let b = solid(&file(9e-6), proofs, &what);
                holds(&b, [7, 15, 10], 1000.0, 1e-3, &what);
                let noted = |f: fn(&Note) -> bool| b.notes.iter().filter(|n| f(n)).count();
                let short = noted(|n| matches!(n, Note::EdgeCollapsed { .. }));
                let gone = noted(|n| matches!(n, Note::SliverDropped { .. }));
                assert_eq!((short, gone), (2, 1), "{what}: {:?}", b.notes);
            }
        }
    }
}

/// `body` as scx writes it.
fn written(body: &Brep) -> String {
    let (doc, cx) = (Document::default(), &mut PlainCx::new());
    let bodies = [Body::new("part", body)];
    write_bodies("part", &bodies, &WriteOptions::default(), &mut cx.cx(&doc))
        .unwrap()
        .into_parts()
        .0
        .text
}

/// Far from the origin the rounding of the coordinates counts: a step a little below the resolution
/// goes at height 0 and stays 9e6 above and below it, as the body check takes it there.
#[test]
fn an_edge_below_the_resolution_by_less_than_its_rounding_stays() {
    for (up, want) in [(0.0, [7, 15, 10]), (9e6, [8, 18, 12]), (-9e6, [8, 18, 12])] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (points, faces) = stepped(9.997e-6);
            let points: Vec<V> = points.iter().map(|&[x, y, z]| [x, y, z + up]).collect();
            let mut w = W::new(1.0);
            let item = w.solid(&points, &faces, Kind::Edges);
            let what = format!("{up}");
            let b = solid(&w.file(item, 1e-3), proofs, &what);
            holds(&b, want, 1000.0005, 1e-2, &what);
        }
    }
}
