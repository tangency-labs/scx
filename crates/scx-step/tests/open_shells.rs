// Written for solidcorex. Apache-2.0.
//! Surface models whose open shells close only together (#1433, its first task): a part written as
//! an `OPEN_SHELL` for each face, or for a few of them, in one `SHELL_BASED_SURFACE_MODEL`. Where the
//! shells share their edges they are a solid as read; where each face has edges of its own they are
//! one with [`ReadOptions::closing_gaps`]. What doesn't close stays a sheet and says so, and two
//! models never grow together.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;
use std::time::Duration;

use scx_brep::Document;
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_p21::parse;
use scx_step::{Built, ClosedModels, HollowDoubt, Import, Note, ReadOptions, SolidOrSheet, import};
use scx_stitch::{Left, open_edges};

/// The accuracy each file states, in mm.
const ACCURACY: f64 = 0.005;

fn imported(text: &str, opts: &ReadOptions) -> Import {
    imported_under(text, opts, Proofs::default())
}

fn imported_under(text: &str, opts: &ReadOptions, proofs: Proofs) -> Import {
    let ex = parse(text).unwrap().exchange;
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = import(&ex, opts, &mut cx).unwrap();
    assert!(r.read.skipped.is_empty(), "{:?}", r.read.skipped);
    r
}

/// The bodies of `text`, all of them built.
fn bodies(text: &str, opts: &ReadOptions) -> Vec<Built> {
    let r = imported(text, opts);
    let why: Vec<String> = r.unbuilt.iter().map(|u| u.why.to_string()).collect();
    assert!(why.is_empty(), "{why:?}");
    r.built
}

/// The one body of `text`.
fn one(text: &str, opts: &ReadOptions) -> Built {
    let mut all = bodies(text, opts);
    assert_eq!(all.len(), 1);
    all.remove(0)
}

fn plain() -> ReadOptions {
    ReadOptions::default()
}

fn closing() -> ReadOptions {
    ReadOptions::default().closing_gaps()
}

fn measured(b: &Built) -> (f64, f64) {
    let (acc, budget, stop) = (
        RelAccuracy::new(1e-9).unwrap(),
        &mut Budget::unlimited(),
        Stop::new(),
    );
    let v = volume(&b.body, acc, &mut Scratch::new(), budget, &stop);
    let a = area(&b.body, acc, &mut Scratch::new(), budget, &stop);
    (v.unwrap().value, a.unwrap().value)
}

/// `b` is a closed solid of `faces` faces and the volume `want` within `tol`, and its check is clean.
fn assert_solid(b: &Built, faces: usize, want: f64, tol: f64, what: &str) {
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}: {:?}", b.notes);
    assert_eq!(b.body.faces().len(), faces, "{what}");
    assert!(open_edges(&b.body).is_empty(), "{what}");
    assert!(b.findings.is_clean(), "{what}: {:?}", b.findings);
    let (got, _) = measured(b);
    assert!((got - want).abs() <= tol, "{what}: {got} for {want}");
}

/// `b` is a sheet of `faces` faces with `open` open edges, and no material in it.
fn assert_sheet(b: &Built, faces: usize, open: usize, what: &str) {
    assert_eq!(b.kind, SolidOrSheet::Sheet, "{what}");
    assert_eq!(b.body.faces().len(), faces, "{what}");
    assert_eq!(open_edges(&b.body).len(), open, "{what}");
    assert!(!b.body.regions().any(|r| r.is_solid()), "{what}");
}

/// The notes this file is about.
fn told(b: &Built) -> Vec<Note> {
    let ours = |n: &&Note| {
        matches!(
            n,
            Note::ShellsStayOpen { .. } | Note::OpenEdgesMeet { .. } | Note::ClosedNotSolid { .. }
        )
    };
    b.notes.iter().filter(ours).copied().collect()
}

type P = [f64; 3];

/// A file in the making.
#[derive(Default)]
struct File {
    data: Vec<String>,
    /// The vertices and edges made, by the face that has them for its own, 0 for all.
    vertices: BTreeMap<(usize, [i64; 3]), usize>,
    edges: BTreeMap<(usize, String), usize>,
    /// Whether each face has edges and vertices of its own.
    own: bool,
    /// Whether the flat faces are written as splines.
    spline: bool,
    faces: usize,
}

fn key(p: P) -> [i64; 3] {
    p.map(|x| (x * 1e6).round() as i64)
}

fn list(ids: &[usize]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    format!("({})", ids.join(","))
}

fn flag(t: bool) -> &'static str {
    if t { ".T." } else { ".F." }
}

/// A shell of a model: its faces, and whether the file calls it closed.
#[derive(Clone, Debug)]
struct Shell {
    faces: Vec<usize>,
    closed: bool,
}

fn open(faces: &[usize]) -> Shell {
    Shell {
        faces: faces.to_vec(),
        closed: false,
    }
}

/// A shell for each of `faces`.
fn each(faces: &[usize]) -> Vec<Shell> {
    faces.iter().map(|&f| open(&[f])).collect()
}

impl File {
    fn of_own_edges() -> Self {
        Self {
            own: true,
            ..Self::default()
        }
    }

    fn add(&mut self, e: String) -> usize {
        self.data.push(e);
        self.data.len() + 99
    }

    fn triple(&mut self, kind: &str, p: P) -> usize {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    fn axes(&mut self, o: P, z: P, x: P) -> usize {
        let o = self.triple("CARTESIAN_POINT", o);
        let [z, x] = [z, x].map(|d| self.triple("DIRECTION", d));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    /// Whose the vertices and edges made next are.
    fn owner(&self) -> usize {
        if self.own { self.faces + 1 } else { 0 }
    }

    fn vertex(&mut self, p: P) -> usize {
        let name = (self.owner(), key(p));
        if let Some(&v) = self.vertices.get(&name) {
            return v;
        }
        let at = self.triple("CARTESIAN_POINT", p);
        let v = self.add(format!("VERTEX_POINT('',#{at})"));
        self.vertices.insert(name, v);
        v
    }

    fn edge(&mut self, name: String, a: P, b: P, curve: impl FnOnce(&mut Self) -> usize) -> usize {
        let name = (self.owner(), name);
        if let Some(&e) = self.edges.get(&name) {
            return e;
        }
        let [v, w] = [a, b].map(|p| self.vertex(p));
        let c = curve(self);
        let e = self.add(format!("EDGE_CURVE('',#{v},#{w},#{c},.T.)"));
        self.edges.insert(name, e);
        e
    }

    /// The straight edge between `a` and `b`, and whether it runs from `a`.
    fn line(&mut self, a: P, b: P) -> (usize, bool) {
        let forward = key(a) < key(b);
        let (from, to) = if forward { (a, b) } else { (b, a) };
        let name = format!("{:?}{:?}", key(from), key(to));
        let e = self.edge(name, from, to, |f| {
            let d = [0, 1, 2].map(|k| to[k] - from[k]);
            let long = d.iter().map(|x| x * x).sum::<f64>().sqrt();
            let o = f.triple("CARTESIAN_POINT", from);
            let d = f.triple("DIRECTION", d.map(|x| x / long));
            let d = f.add(format!("VECTOR('',#{d},1.)"));
            f.add(format!("LINE('',#{o},#{d})"))
        });
        (e, forward)
    }

    /// The circle of radius `r` about z at the height `z`, counterclockwise from the angle `from`.
    fn circle(&mut self, r: f64, z: f64, from: f64) -> usize {
        let p = [r * from.cos(), r * from.sin(), z];
        self.edge(format!("circle {r} {z} {from}"), p, p, |f| {
            let c = f.axes([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            f.add(format!("CIRCLE('',#{c},{r:?})"))
        })
    }

    /// A face within one loop, its normal the surface's where `same`.
    fn face(&mut self, surface: usize, same: bool, uses: &[(usize, bool)]) -> usize {
        let uses: Vec<usize> = (uses.iter())
            .map(|&(e, along)| self.add(format!("ORIENTED_EDGE('',*,*,#{e},{})", flag(along))))
            .collect();
        let l = self.add(format!("EDGE_LOOP('',{})", list(&uses)));
        let b = self.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        self.faces += 1;
        self.add(format!(
            "ADVANCED_FACE('',(#{b}),#{surface},{})",
            flag(same)
        ))
    }

    /// The flat face within `corners`, counterclockwise about its normal.
    fn flat(&mut self, corners: &[P]) -> usize {
        let n = corners.len();
        let uses: Vec<(usize, bool)> = (0..n)
            .map(|k| self.line(corners[k], corners[(k + 1) % n]))
            .collect();
        let d = |k: usize| [0, 1, 2].map(|i| corners[k][i] - corners[k - 1][i]);
        let unit = |v: P| {
            let long = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            v.map(|x| x / long)
        };
        let (a, b) = (unit(d(1)), unit(d(2)));
        let normal = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        let surface = if self.spline && n == 4 {
            let [a, b, c, d] = [0, 1, 2, 3].map(|k| self.triple("CARTESIAN_POINT", corners[k]));
            self.add(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{a},#{d}),(#{b},#{c})),.UNSPECIFIED.,\
                 .F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)"
            ))
        } else {
            let axes = self.axes(corners[0], normal, a);
            self.add(format!("PLANE('',#{axes})"))
        };
        self.face(surface, true, &uses)
    }

    /// The six faces of the box from `low` to `high`, looking out of it, or into it where `inward`.
    /// The sides of the faces stand `off` farther out than the box's, or as far in, by turns.
    fn boxed(&mut self, low: P, high: P, off: f64, inward: bool) -> Vec<usize> {
        let mut faces = Vec::new();
        for axis in 0..3 {
            for top in [false, true] {
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let by = if (axis == 1) == top { off } else { -off };
                let corner = |a: bool, b: bool| {
                    let mut p = low;
                    p[axis] = if top { high[axis] } else { low[axis] };
                    p[u] = if a { high[u] + by } else { low[u] - by };
                    p[v] = if b { high[v] + by } else { low[v] - by };
                    p
                };
                let mut round = [(false, false), (true, false), (true, true), (false, true)]
                    .map(|(a, b)| corner(a, b));
                if top == inward {
                    round.reverse();
                }
                faces.push(self.flat(&round));
            }
        }
        faces
    }

    fn cube(&mut self, low: f64, high: f64) -> Vec<usize> {
        self.boxed([low; 3], [high; 3], 0.0, false)
    }

    /// The wall, the bottom and the top of a rod of radius `r` and height `h` about z. The wall's
    /// seam is at the angle `seam`, and the discs' rims start at the angle `rim`.
    fn rod(&mut self, r: f64, h: f64, seam: f64, rim: f64) -> Vec<usize> {
        let on = |z: f64| [r * seam.cos(), r * seam.sin(), z];
        let axes = self.axes([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let wall = self.add(format!("CYLINDRICAL_SURFACE('',#{axes},{r:?})"));
        let (low, high) = (self.circle(r, 0.0, seam), self.circle(r, h, seam));
        let (up, along) = self.line(on(0.0), on(h));
        let uses = [(low, true), (up, along), (high, false), (up, !along)];
        let mut faces = vec![self.face(wall, true, &uses)];
        for (z, top) in [(0.0, false), (h, true)] {
            let c = self.circle(r, z, rim);
            let axes = self.axes([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let plane = self.add(format!("PLANE('',#{axes})"));
            faces.push(self.face(plane, top, &[(c, top)]));
        }
        faces
    }

    /// A half ball of radius `r` over `z = 0` and its flat, the ball's seam at the angle `seam`.
    fn half_ball(&mut self, r: f64, seam: f64) -> Vec<usize> {
        let axes = self.axes([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let ball = self.add(format!("SPHERICAL_SURFACE('',#{axes},{r:?})"));
        let (foot, pole) = ([r * seam.cos(), r * seam.sin(), 0.0], [0.0, 0.0, r]);
        let rim = self.circle(r, 0.0, seam);
        let up = self.edge("seam".to_owned(), foot, pole, |f| {
            let (x, z) = (
                [seam.cos(), seam.sin(), 0.0],
                [seam.sin(), -seam.cos(), 0.0],
            );
            let c = f.axes([0.0; 3], z, x);
            f.add(format!("CIRCLE('',#{c},{r:?})"))
        });
        let round = self.face(ball, true, &[(rim, true), (up, true), (up, false)]);
        let rim = self.circle(r, 0.0, seam);
        let axes = self.axes([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let plane = self.add(format!("PLANE('',#{axes})"));
        vec![round, self.face(plane, false, &[(rim, false)])]
    }

    /// The file of the surface models `models`, each of its shells.
    fn of(mut self, models: &[Vec<Shell>]) -> String {
        let mut items = Vec::new();
        for shells in models {
            let shells: Vec<usize> = (shells.iter())
                .map(|s| {
                    let kind = if s.closed { "CLOSED" } else { "OPEN" };
                    self.add(format!("{kind}_SHELL('',{})", list(&s.faces)))
                })
                .collect();
            items.push(self.add(format!("SHELL_BASED_SURFACE_MODEL('',{})", list(&shells))));
        }
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
        let sr = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())".into());
        let acc = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({ACCURACY:?}),#{mm},\
             'distance_accuracy_value','')"
        ));
        let context = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{acc}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',{},#{context})",
            list(&items)
        ));
        let data: String = (self.data.iter().enumerate())
            .map(|(k, e)| format!("#{}={e};\n", k + 100))
            .collect();
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
        )
    }
}

/// The square from 20 to 30 in x and 0 to 10 in y, beside the cube of 10.
fn beside(f: &mut File) -> usize {
    f.flat(&[
        [20.0, 0.0, 0.0],
        [30.0, 0.0, 0.0],
        [30.0, 10.0, 0.0],
        [20.0, 10.0, 0.0],
    ])
}

/// The shape of the task: a cube with sides of 10 as a closed shell, and a square beside it as an
/// open one, in one model.
#[test]
fn a_cube_and_a_sheet_beside_it_are_a_solid_and_a_sheet() {
    for cube_first in [true, false] {
        let mut f = File::default();
        let cube = Shell {
            faces: f.cube(0.0, 10.0),
            closed: true,
        };
        let sheet = open(&[beside(&mut f)]);
        let shells = if cube_first {
            vec![cube, sheet]
        } else {
            vec![sheet, cube]
        };
        let text = f.of(&[shells]);
        for opts in [plain(), closing()] {
            let all = bodies(&text, &opts);
            assert_eq!(all.len(), 2);
            let solid = all.iter().find(|b| b.kind == SolidOrSheet::Solid).unwrap();
            assert_solid(solid, 6, 1000.0, 1e-9, "the cube");
            assert_eq!(solid.body.edges().len(), 12);
            let sheet = all.iter().find(|b| b.kind == SolidOrSheet::Sheet).unwrap();
            assert_sheet(sheet, 1, 4, "the square");
            assert!((measured(sheet).1 - 100.0).abs() < 1e-9);
            assert!(all.iter().all(|b| b.notes.is_empty()));
        }
    }
}

/// How a cube's faces are put in shells.
fn cuts(c: &[usize]) -> Vec<Vec<Shell>> {
    vec![
        each(c),
        vec![open(&c[..3]), open(&c[3..])],
        vec![open(&[c[0], c[1]]), open(&c[2..])],
        vec![open(&c[1..]), open(&c[..1])],
        vec![
            open(&[c[5], c[2]]),
            open(&[c[0]]),
            open(&[c[4], c[1], c[3]]),
        ],
    ]
}

#[test]
fn open_shells_that_share_their_edges_are_a_solid() {
    for k in 0..5 {
        let mut f = File::default();
        let cube = f.cube(0.0, 10.0);
        let shells = cuts(&cube)[k].clone();
        let text = f.of(&[shells]);
        for opts in [plain(), closing()] {
            let b = one(&text, &opts);
            assert_solid(&b, 6, 1000.0, 1e-9, &format!("cut {k}"));
            assert_eq!((b.body.edges().len(), b.body.vertices().len()), (12, 8));
            assert!(b.notes.is_empty() && b.stitch.is_none(), "{:?}", b.notes);
        }
    }
}

/// `CLOSED_SHELL`s that share edges are not put together: each says that it closes alone, and where
/// none does the model is refused, as before.
#[test]
fn closed_shells_that_do_not_close_are_refused() {
    let mut f = File::default();
    let cube = f.cube(0.0, 10.0);
    let shells: Vec<Shell> = (cube.chunks(3))
        .map(|c| Shell {
            faces: c.to_vec(),
            closed: true,
        })
        .collect();
    let r = imported(&f.of(&[shells]), &plain());
    assert!(r.built.is_empty() && r.unbuilt.len() == 1);
    let why = &r.unbuilt[0].why;
    assert!(why.to_string().contains("different shells"), "{why}");
}

/// Which way each shell faces doesn't matter for what they bound.
#[test]
fn open_shells_may_face_either_way() {
    for turned in 1..64_u32 {
        for own in [false, true] {
            let mut f = File {
                own,
                ..File::default()
            };
            let (out, inward) = (f.cube(0.0, 10.0), f.boxed([0.0; 3], [10.0; 3], 0.0, true));
            let cube: Vec<usize> = (0..6)
                .map(|k| {
                    if turned >> k & 1 == 1 {
                        inward[k]
                    } else {
                        out[k]
                    }
                })
                .collect();
            let b = one(&f.of(&[each(&cube)]), &closing());
            assert_solid(&b, 6, 1000.0, 1e-9, &format!("{turned:b}, own edges {own}"));
        }
    }
}

/// Faces with edges of their own. As read they are open, and two edges that lie on each other are
/// named. Sewn they are the cube, off by what the faces' sides are.
#[test]
fn open_shells_with_edges_of_their_own_are_a_solid_once_sewn() {
    for off in [0.0, 1e-4, 0.5e-3, 1e-3, -1e-3] {
        for k in 0..5 {
            let what = format!("off {off}, cut {k}");
            let mut f = File::of_own_edges();
            let cube = f.boxed([0.0; 3], [10.0; 3], off, false);
            let shells = cuts(&cube)[k].clone();
            let text = f.of(&[shells]);
            let b = one(&text, &plain());
            assert_sheet(&b, 6, 24, &what);
            assert!(
                matches!(told(&b)[..], [Note::OpenEdgesMeet { edge, with }] if edge != with),
                "{what}: {:?}",
                b.notes
            );
            let b = one(&text, &closing());
            assert_solid(&b, 6, 1000.0, 600.0 * off.abs() + 1e-9, &what);
            assert_eq!(b.body.edges().len(), 12, "{what}");
            assert!(b.stitch.is_some() && told(&b).is_empty(), "{:?}", b.notes);
        }
    }
}

/// The same in one open shell, and in one the file calls closed.
/// One shell alone is sewn as the sheet it is, as before.
#[test]
fn one_shell_with_edges_of_its_own_is_a_closed_sheet_once_sewn() {
    for closed in [false, true] {
        let mut f = File::of_own_edges();
        let faces = f.cube(0.0, 10.0);
        let text = f.of(&[vec![Shell { faces, closed }]]);
        let b = one(&text, &plain());
        assert_sheet(&b, 6, 24, "as read");
        assert!(matches!(told(&b)[..], [Note::OpenEdgesMeet { .. }]));
        let b = one(&text, &closing());
        assert_sheet(&b, 6, 0, "sewn");
        assert!(told(&b).is_empty(), "{:?}", b.notes);
    }
}

/// Edges that shells share make no solid of them: what encloses nothing stays a sheet, and the note
/// has its first shell, how many shells it is of and how many edges are open.
#[test]
fn shells_that_share_edges_and_enclose_nothing_stay_a_sheet() {
    // Faces of the cube, and the edges only one of them has: two at an edge, three at a corner, a
    // tube of four.
    let sets: [(&[usize], usize); 5] = [
        (&[0, 2], 6),
        (&[2, 0], 6),
        (&[0, 2, 4], 6),
        (&[0, 1, 2, 3], 8),
        (&[5, 1, 3], 6),
    ];
    for (own, opts) in [(false, plain()), (false, closing()), (true, closing())] {
        for (of, open) in sets {
            let what = format!("faces {of:?}, own edges {own}");
            let mut f = File {
                own,
                ..File::default()
            };
            let cube = f.cube(0.0, 10.0);
            let faces: Vec<usize> = of.iter().map(|&k| cube[k]).collect();
            let text = f.of(&[each(&faces)]);
            let first = text.find("=OPEN_SHELL").map(|at| {
                let id = text[..at].rsplit('#').next().unwrap();
                id.parse::<u64>().unwrap()
            });
            let b = one(&text, &opts);
            assert_sheet(&b, of.len(), open, &what);
            assert!((measured(&b).1 - 100.0 * of.len() as f64).abs() < 1e-9);
            let want = Note::ShellsStayOpen {
                shell: first.unwrap(),
                shells: of.len(),
                edges: open,
            };
            assert_eq!(told(&b), [want], "{what}");
        }
    }
}

/// Faces farther apart than the accuracy the file states stay apart.
#[test]
fn shells_farther_apart_than_the_accuracy_stay_open() {
    for off in [3.0 * ACCURACY, 0.1, 1.0] {
        let mut f = File::of_own_edges();
        let cube = f.boxed([0.0; 3], [10.0; 3], off, false);
        let text = f.of(&[each(&cube)]);
        let b = one(&text, &plain());
        assert_eq!(b.kind, SolidOrSheet::Sheet);
        let b = one(&text, &closing());
        assert_eq!(b.kind, SolidOrSheet::Sheet, "off {off}");
        let edges = open_edges(&b.body).len();
        assert!(edges > 0);
        let [
            Note::ShellsStayOpen {
                shells: 6,
                edges: n,
                ..
            },
        ] = told(&b)[..]
        else {
            panic!("off {off}: {:?}", b.notes)
        };
        assert_eq!(n, edges, "off {off}");
    }
}

/// A cube without its top: open, and told so.
#[test]
fn a_missing_face_leaves_a_sheet() {
    for own in [false, true] {
        let mut f = File {
            own,
            ..File::default()
        };
        let mut cube = f.cube(0.0, 10.0);
        cube.pop();
        let text = f.of(&[each(&cube)]);
        let stays = |b: &Built| {
            assert_sheet(b, 5, 4, "no top");
            assert!((measured(b).1 - 500.0).abs() < 1e-9);
            assert!(
                matches!(
                    told(b)[..],
                    [Note::ShellsStayOpen {
                        shells: 5,
                        edges: 4,
                        ..
                    }]
                ),
                "{:?}",
                b.notes
            );
        };
        stays(&one(&text, &closing()));
        let b = one(&text, &plain());
        if own {
            assert_sheet(&b, 5, 20, "as read");
            assert!(matches!(told(&b)[..], [Note::OpenEdgesMeet { .. }]));
        } else {
            stays(&b);
        }
    }
}

/// An open box that is one shell, on edges its faces share, is the sheet it always was: there is
/// nothing to say of it.
#[test]
fn a_sheet_of_one_shell_is_told_nothing() {
    for n in [1, 5] {
        let mut f = File::default();
        let mut cube = f.cube(0.0, 10.0);
        cube.truncate(n);
        let text = f.of(&[vec![open(&cube)]]);
        for opts in [plain(), closing()] {
            let b = one(&text, &opts);
            assert_sheet(&b, n, 4, "an open box");
            assert!(b.notes.is_empty(), "{:?}", b.notes);
        }
    }
}

/// Shells that close as written stay a solid where a sheet lies in their material, with the gaps
/// closed too. The same shells on edges of their own are a sheet: nothing says which is meant.
#[test]
fn a_sheet_within_shells_that_close_takes_no_solid() {
    for own in [false, true] {
        let mut f = File {
            own,
            ..File::default()
        };
        let mut faces = f.cube(0.0, 10.0);
        faces.push(f.flat(&[[3.0, 3.0, 5.0], [6.0, 3.0, 5.0], [6.0, 6.0, 5.0]]));
        let b = one(&f.of(&[each(&faces)]), &closing());
        assert_eq!(b.kind, SolidOrSheet::Sheet);
        let want = if own { 0.0 } else { 1000.0 };
        assert!((measured(&b).0 - want).abs() < 1e-9);
        assert!(
            matches!(told(&b)[..], [Note::ClosedNotSolid { face: Some(_), .. }]),
            "{:?}",
            b.notes
        );
    }
}

/// A real open sheet stays one beside what closes, in the same model.
#[test]
fn a_sheet_beside_shells_that_close_stays_a_sheet() {
    for own in [false, true] {
        for one_shell in [false, true] {
            let what = format!("own edges {own}, the cube one shell {one_shell}");
            let mut f = File {
                own,
                ..File::default()
            };
            let cube = f.cube(0.0, 10.0);
            let square = beside(&mut f);
            let mut shells = if one_shell {
                vec![open(&cube)]
            } else {
                each(&cube)
            };
            shells.insert(shells.len() / 2, open(&[square]));
            let text = f.of(&[shells]);
            let b = one(&text, &closing());
            // Material beside a face with none: a sheet with a solid in it, as such a model is read.
            assert_eq!(b.kind, SolidOrSheet::Sheet, "{what}");
            assert_eq!(b.body.faces().len(), 7, "{what}");
            assert_eq!(open_edges(&b.body).len(), 4, "{what}");
            assert_eq!(
                b.body.regions().filter(|r| r.is_solid()).count(),
                1,
                "{what}"
            );
            assert!(b.findings.is_clean(), "{what}: {:?}", b.findings);
            let (v, _) = measured(&b);
            assert!((v - 1000.0).abs() < 1e-9, "{what}: {v}");
            assert!(told(&b).is_empty(), "{what}: {:?}", b.notes);
            if !own {
                let b = one(&text, &plain());
                assert!((measured(&b).0 - 1000.0).abs() < 1e-9, "{what}");
                assert_eq!(open_edges(&b.body).len(), 4, "{what}");
            }
        }
    }
}

/// Two parts in one model, apart or one on the other, are two solids of one body.
#[test]
fn two_cubes_in_one_model_are_two_solids() {
    for own in [false, true] {
        for gap in [5.0, 0.0] {
            let what = format!("own edges {own}, {gap} apart");
            let mut f = File {
                own,
                ..File::default()
            };
            let mut faces = f.cube(0.0, 10.0);
            if !own && gap == 0.0 {
                // The same edges in both would be one edge of four faces.
                f.vertices.clear();
                f.edges.clear();
            }
            let low = 10.0 + gap;
            faces.extend(f.boxed([low, 0.0, 0.0], [low + 10.0, 10.0, 10.0], 0.0, false));
            let b = one(&f.of(&[each(&faces)]), &closing());
            assert_eq!(b.kind, SolidOrSheet::Solid, "{what}: {:?}", b.notes);
            assert_eq!(b.body.faces().len(), 12, "{what}");
            let (v, _) = measured(&b);
            assert!((v - 2000.0).abs() < 1e-9, "{what}: {v}");
        }
    }
}

/// Two objects of a file never grow together: two halves of a cube, each a model of its own, whether
/// on the same edges or not.
#[test]
fn two_models_stay_two_bodies() {
    for own in [false, true] {
        let mut f = File {
            own,
            ..File::default()
        };
        let c = f.cube(0.0, 10.0);
        let text = f.of(&[each(&c[..3]), each(&c[3..])]);
        let halves = bodies(&text, &closing());
        assert_eq!(halves.len(), 2);
        for b in halves {
            assert_eq!(b.kind, SolidOrSheet::Sheet);
            assert_eq!(b.body.faces().len(), 3);
            assert!(!open_edges(&b.body).is_empty());
            assert!(matches!(
                told(&b)[..],
                [Note::ShellsStayOpen { shells: 3, .. }]
            ));
        }
        // Two whole cubes in two models: a solid each.
        let mut f = File {
            own,
            ..File::default()
        };
        let models = [0.0, 10.0].map(|x| {
            let faces = f.boxed([x, 0.0, 0.0], [x + 10.0, 10.0, 10.0], 0.0, false);
            each(&faces)
        });
        let all = bodies(&f.of(&models), &closing());
        assert_eq!(all.len(), 2);
        for b in &all {
            assert_solid(b, 6, 1000.0, 1e-9, "a cube of two");
        }
    }
}

/// A face listed twice over: two faces on each other enclose nothing.
#[test]
fn two_faces_on_each_other_are_no_solid() {
    for down in [false, true] {
        let mut f = File::of_own_edges();
        let (a, mut round) = (
            beside(&mut f),
            [[20.0, 0.0, 0.0], [30.0, 0.0, 0.0]].to_vec(),
        );
        round.extend([[30.0, 10.0, 0.0], [20.0, 10.0, 0.0]]);
        if down {
            round.reverse();
        }
        let b = f.flat(&round);
        let text = f.of(&[each(&[a, b])]);
        let b = one(&text, &closing());
        assert_sheet(&b, 2, 0, "two squares");
        assert!(
            matches!(told(&b)[..], [Note::ClosedNotSolid { .. }]),
            "{:?}",
            b.notes
        );
    }
}

/// A cube with one of its faces there twice is no solid, and nothing is made of it in silence.
#[test]
fn a_cube_with_a_face_twice_is_no_solid() {
    for own in [false, true] {
        for k in 0..6 {
            let mut f = File {
                own,
                ..File::default()
            };
            let mut cube = f.cube(0.0, 10.0);
            let again = f.cube(0.0, 10.0)[k];
            cube.push(again);
            let text = f.of(&[each(&cube)]);
            for opts in [plain(), closing()] {
                let r = imported(&text, &opts);
                for b in &r.built {
                    let what = format!("own edges {own}, face {k}, {:?}", b.notes);
                    assert_eq!(b.kind, SolidOrSheet::Sheet, "{what}");
                    assert!(!b.body.regions().any(|r| r.is_solid()), "{what}");
                    assert!(!b.notes.is_empty() || !b.findings.is_clean(), "{what}");
                }
                assert_eq!(r.built.len() + r.unbuilt.len(), 1);
            }
        }
    }
}

/// A caller that asked for the surfaces gets them: nothing solid, whatever closes.
#[test]
fn shells_read_as_surfaces_stay_surfaces() {
    let surfaces = |o: ReadOptions| o.reading_closed_models(ClosedModels::Surfaces);
    for own in [false, true] {
        for k in 0..5 {
            let mut f = File {
                own,
                ..File::default()
            };
            let cube = f.cube(0.0, 10.0);
            let shells = cuts(&cube)[k].clone();
            let text = f.of(&[shells]);
            let b = one(&text, &surfaces(closing()));
            assert_sheet(&b, 6, 0, "a closed surface");
            assert!((measured(&b).1 - 600.0).abs() < 1e-9);
            assert!(told(&b).is_empty(), "{:?}", b.notes);
            let b = one(&text, &surfaces(plain()));
            assert_sheet(&b, 6, if own { 24 } else { 0 }, "as read");
        }
    }
}

/// A cube of 20 about one of 10: the inner one is a hollow where it faces into its own space.
/// Where it faces as a solid does, nothing tells what it is.
#[test]
fn a_hollow_in_open_shells() {
    for own in [false, true] {
        for hollow in [true, false] {
            let what = format!("own edges {own}, hollow {hollow}");
            let mut f = File {
                own,
                ..File::default()
            };
            let mut faces = f.cube(-10.0, 10.0);
            faces.extend(f.boxed([-5.0; 3], [5.0; 3], 0.0, hollow));
            let b = one(&f.of(&[each(&faces)]), &closing());
            if hollow {
                assert_solid(&b, 12, 7000.0, 1e-9, &what);
                assert!(told(&b).is_empty(), "{what}: {:?}", b.notes);
            } else if own {
                assert_sheet(&b, 12, 0, &what);
                assert!(
                    matches!(told(&b)[..], [Note::ClosedNotSolid { face: Some(_), .. }]),
                    "{what}: {:?}",
                    b.notes
                );
            } else {
                // As a closed shell that lies so: a solid, and named.
                let within = |n: &Note| {
                    matches!(
                        n,
                        Note::ClosedShellWithin {
                            why: HollowDoubt::FacesOutward,
                            ..
                        }
                    )
                };
                assert!(b.notes.iter().any(within), "{what}: {:?}", b.notes);
            }
        }
    }
}

/// A real hollow, its skin and the part's each in several open shells however they are cut and mixed, is
/// one solid with a hollow, and nothing says that it is none.
#[test]
fn a_hollow_of_several_open_shells_is_one_solid() {
    for (own, opts) in [(false, plain()), (false, closing()), (true, closing())] {
        for outer in 0..5 {
            for inner in 0..5 {
                let what = format!("own edges {own}, cuts {outer} and {inner}");
                let mut f = File {
                    own,
                    ..File::default()
                };
                let skin = f.cube(-10.0, 10.0);
                let hollow = f.boxed([-5.0; 3], [5.0; 3], 0.0, true);
                let (mut a, mut b) = (cuts(&skin)[outer].clone(), cuts(&hollow)[inner].clone());
                let mut shells = Vec::new();
                while !(a.is_empty() && b.is_empty()) {
                    shells.extend(b.pop());
                    shells.extend(a.pop());
                }
                let b = one(&f.of(&[shells]), &opts);
                assert_solid(&b, 12, 7000.0, 1e-9, &what);
                let solids: Vec<usize> = (b.body.regions())
                    .filter(|r| r.is_solid())
                    .map(|r| r.shells().count())
                    .collect();
                assert_eq!(solids, [2], "{what}");
                assert!(told(&b).is_empty(), "{what}: {:?}", b.notes);
            }
        }
    }
}

/// Two hollows in one part, and a sheet beside it that is no part of it.
#[test]
fn a_part_with_two_hollows_keeps_them_beside_a_sheet() {
    for (own, opts) in [(false, plain()), (false, closing()), (true, closing())] {
        for sheet in [false, true] {
            let what = format!("own edges {own}, a sheet {sheet}");
            let mut f = File {
                own,
                ..File::default()
            };
            let mut faces = f.cube(-10.0, 10.0);
            faces.extend(f.boxed([-6.0; 3], [-2.0; 3], 0.0, true));
            faces.extend(f.boxed([1.0; 3], [6.0; 3], 0.0, true));
            if sheet {
                faces.push(beside(&mut f));
            }
            let b = one(&f.of(&[each(&faces)]), &opts);
            let solids: Vec<usize> = (b.body.regions())
                .filter(|r| r.is_solid())
                .map(|r| r.shells().count())
                .collect();
            assert_eq!(solids, [3], "{what}");
            let (v, _) = measured(&b);
            assert!((v - (8000.0 - 64.0 - 125.0)).abs() < 1e-9, "{what}: {v}");
            assert_eq!(
                open_edges(&b.body).len(),
                if sheet { 4 } else { 0 },
                "{what}"
            );
            assert!(told(&b).is_empty(), "{what}: {:?}", b.notes);
        }
    }
}

/// A hollow that lies on the wall, or on two walls across from each other, would be open there. The
/// stitch makes no such solid of sheets, and nothing in the file says that it is one: the body is a
/// sheet, and the note is at a face of it.
#[test]
fn a_hollow_on_the_wall_is_no_solid() {
    for axis in 0..3 {
        for (down, up) in [(-5.0, 10.0), (-10.0, 5.0), (-10.0, 10.0)] {
            let what = format!("from {down} to {up} along axis {axis}");
            let (mut low, mut high) = ([-5.0; 3], [5.0; 3]);
            (low[axis], high[axis]) = (down, up);
            let mut f = File::of_own_edges();
            let mut faces = f.cube(-10.0, 10.0);
            faces.extend(f.boxed(low, high, 0.0, true));
            let of: Vec<u64> = faces.iter().map(|&x| x as u64).collect();
            let b = one(&f.of(&[each(&faces)]), &closing());
            assert_sheet(&b, 12, 0, &what);
            assert!(
                matches!(told(&b)[..], [Note::ClosedNotSolid { face: Some(f), .. }] if of.contains(&f)),
                "{what}: {:?}",
                b.notes
            );
        }
    }
}

/// A cube within a box that lacks a side: the cube is a solid, and the box a sheet round it.
#[test]
fn what_closes_within_an_open_box_is_a_solid() {
    for (own, opts) in [(false, plain()), (false, closing()), (true, closing())] {
        for inward in [false, true] {
            let what = format!("own edges {own}, inward {inward}");
            let mut f = File {
                own,
                ..File::default()
            };
            let mut faces = f.boxed([-20.0; 3], [20.0; 3], 0.0, false);
            faces.pop();
            faces.extend(f.boxed([-5.0; 3], [5.0; 3], 0.0, inward));
            let b = one(&f.of(&[each(&faces)]), &opts);
            assert_eq!(b.body.faces().len(), 11, "{what}");
            assert_eq!(open_edges(&b.body).len(), 4, "{what}");
            let (v, _) = measured(&b);
            assert!((v - 1000.0).abs() < 1e-9, "{what}: {v} {:?}", b.notes);
            assert!(
                matches!(
                    told(&b)[..],
                    [Note::ShellsStayOpen {
                        shells: 5,
                        edges: 4,
                        ..
                    }]
                ),
                "{what}: {:?}",
                b.notes
            );
        }
    }
}

/// Round parts, with the seam of their wall and the start of their rims anywhere.
#[test]
fn round_parts_close_wherever_their_seams_lie() {
    let angles = [0.0, 0.7, PI / 2.0, 2.5, PI, 5.0];
    for seam in angles {
        let mut f = File::default();
        let rod = f.rod(10.0, 20.0, seam, seam);
        let b = one(&f.of(&[each(&rod)]), &plain());
        assert_solid(&b, 3, 2000.0 * PI, 1e-6, &format!("a rod, seam {seam}"));
        let mut f = File::default();
        let half = f.half_ball(10.0, seam);
        let b = one(&f.of(&[each(&half)]), &plain());
        let want = 2.0 / 3.0 * PI * 1000.0;
        assert_solid(&b, 2, want, 1e-6, &format!("a half ball, seam {seam}"));
        for rim in angles {
            let what = format!("seam {seam}, rims from {rim}");
            let mut f = File::of_own_edges();
            let rod = f.rod(10.0, 20.0, seam, rim);
            let text = f.of(&[each(&rod)]);
            let b = one(&text, &plain());
            assert_sheet(&b, 3, 4, &what);
            assert!(
                matches!(told(&b)[..], [Note::OpenEdgesMeet { .. }]),
                "{what}"
            );
            let b = one(&text, &closing());
            assert_solid(&b, 3, 2000.0 * PI, 1e-6, &what);
        }
        let mut f = File::of_own_edges();
        let half = f.half_ball(10.0, seam);
        let b = one(&f.of(&[each(&half)]), &closing());
        assert_solid(&b, 2, want, 1e-6, &format!("a half ball sewn, seam {seam}"));
    }
}

/// Models that close, that close and are no solid, and that stay open, with shared edges and with edges
/// of their own.
fn of_each_kind() -> Vec<(String, String)> {
    let mut texts = Vec::new();
    for own in [false, true] {
        for what in 0..4 {
            let mut f = File {
                own,
                ..File::default()
            };
            let mut faces = f.cube(0.0, 10.0);
            match what {
                1 => faces.truncate(5),
                2 => faces.extend(f.cube(3.0, 5.0)),
                3 => faces = f.rod(10.0, 20.0, 0.7, 2.0),
                _ => {}
            }
            texts.push((format!("{what}, own edges {own}"), f.of(&[each(&faces)])));
        }
    }
    texts
}

/// On any budget a model is what it is with work enough, or is refused for the budget, or is a sheet
/// whose report names an edge the budget left undecided: the cube, and the sheets that close and are no
/// solid, or don't close. None is told to be another thing for a step that ran out.
#[test]
fn a_short_budget_is_told_and_makes_nothing_else() {
    let texts = of_each_kind();
    for (what, text) in &texts {
        let ex = parse(text).unwrap().exchange;
        let on = |limit: u64| {
            let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::default());
            let settings = Settings::new().with_budget(limit);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut r = import(&ex, &closing(), &mut cx).unwrap();
            let made = r.built.pop().ok_or_else(|| r.unbuilt.remove(0).why);
            (made, scratch.charged())
        };
        let (whole, work) = on(u64::MAX);
        let whole = whole.unwrap();
        // Whether a shell lies in another is told as far as the work goes, by a note of its own.
        let others = |n: &&Note| !matches!(n, Note::ClosedShellWithin { .. });
        let shape = |b: &Built| {
            let notes: Vec<&Note> = b.notes.iter().filter(others).collect();
            // Without what the body has read of itself so far.
            let body = format!("{:?}", b.body);
            let (body, _) = body.split_once(", cells: ").unwrap();
            format!("{:?} {body} {notes:?}", b.kind)
        };
        let spent = |l: &Left| matches!(l, Left::Undecided { spent: Some(_), .. });
        let (step, mut short) = ((work / 300).max(1), 0);
        // Every limit near the end, where what to note is looked for.
        let coarse = (0..work).step_by(usize::try_from(step).unwrap());
        for limit in coarse.chain(work.saturating_sub(300)..work) {
            match on(limit).0 {
                Err(why) => {
                    assert_eq!(why.kind(), ErrorKind::Exhausted, "{what}, {limit}: {why:?}");
                    short += 1;
                }
                // The search for an edge's partner has a share of the work. One that ends there leaves
                // the edge open, and says so.
                Ok(b) if b.stitch.as_ref().is_some_and(|s| s.left.iter().any(spent)) => {
                    assert_eq!(b.kind, SolidOrSheet::Sheet, "{what}, {limit} of {work}");
                    assert!(!b.body.regions().any(|r| r.is_solid()), "{what}, {limit}");
                    let open = |n: &Note| matches!(n, Note::ShellsStayOpen { .. });
                    assert!(b.notes.iter().any(open), "{what}, {limit}: {:?}", b.notes);
                    short += 1;
                }
                Ok(b) => {
                    assert_eq!(shape(&b), shape(&whole), "{what}, {limit} of {work}");
                    let sure = b.findings.list == whole.findings.list;
                    assert!(sure || !b.findings.undecided.is_empty(), "{what}, {limit}");
                }
            }
        }
        assert!(short > 10, "{what}: {short}");
    }
}

/// A face written twice beside a cube on edges of its own closes and is no solid. The body stays the
/// sheet it is written as, the cube too, and the note is at one of the two faces that stand in the way.
#[test]
fn a_face_twice_beside_a_cube_is_named() {
    let mut f = File::of_own_edges();
    let mut faces = f.cube(0.0, 10.0);
    let mut square = [
        [20.0, 0.0, 0.0],
        [30.0, 0.0, 0.0],
        [30.0, 10.0, 0.0],
        [20.0, 10.0, 0.0],
    ];
    let one_way = f.flat(&square);
    square.reverse();
    let twice = [one_way, f.flat(&square)].map(|f| f as u64);
    faces.extend(twice.map(|f| f as usize));
    let b = one(&f.of(&[each(&faces)]), &closing());
    assert_sheet(&b, 8, 0, "sewn");
    assert!(
        matches!(told(&b)[..], [Note::ClosedNotSolid { face: Some(f), .. }] if twice.contains(&f)),
        "{:?}",
        b.notes
    );
}

/// The cube of 10 with the corner at (10, 10, 10) cut off `by` along each edge there, and no face in
/// the cut.
fn clipped(f: &mut File, by: f64) -> Vec<usize> {
    let mut faces = Vec::new();
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        let at = |h: f64, a: f64, b: f64| {
            let mut p = [0.0; 3];
            (p[axis], p[u], p[v]) = (h, a, b);
            p
        };
        let (low, high) = (0.0, 10.0);
        faces.push(f.flat(&[
            at(low, low, low),
            at(low, low, high),
            at(low, high, high),
            at(low, high, low),
        ]));
        faces.push(f.flat(&[
            at(high, low, low),
            at(high, high, low),
            at(high, high, high - by),
            at(high, high - by, high),
            at(high, low, high),
        ]));
    }
    faces
}

/// What is open is asked of the body made: edges shorter than the document's zone are a point in it,
/// so three of them round a corner leave nothing open. Longer ones do.
#[test]
fn a_corner_cut_by_less_than_the_zone_is_closed() {
    for by in [2e-6, 5e-6] {
        let mut f = File::default();
        let faces = clipped(&mut f, by);
        let b = one(&f.of(&[each(&faces)]), &plain());
        assert_solid(&b, 6, 1000.0, 1e-3, &format!("cut by {by}"));
        assert!(told(&b).is_empty(), "cut by {by}: {:?}", b.notes);
    }
    let mut f = File::default();
    let faces = clipped(&mut f, 0.5);
    let b = one(&f.of(&[each(&faces)]), &plain());
    assert_sheet(&b, 6, 3, "cut by 0.5");
    assert!(
        matches!(
            told(&b)[..],
            [Note::ShellsStayOpen {
                shells: 6,
                edges: 3,
                ..
            }]
        ),
        "{:?}",
        b.notes
    );
}

/// Two squares on each other have edges that meet. Of three, each edge lies on two others, and no
/// pair of them is named.
#[test]
fn an_edge_on_several_is_no_pair() {
    for n in [2, 3, 4] {
        let mut f = File::of_own_edges();
        let squares: Vec<usize> = (0..n).map(|_| beside(&mut f)).collect();
        let b = one(&f.of(&[each(&squares)]), &plain());
        assert_sheet(&b, n, 4 * n, "squares");
        let meet = matches!(told(&b)[..], [Note::OpenEdgesMeet { .. }]);
        assert_eq!(meet, n == 2, "{n} squares: {:?}", b.notes);
        assert_eq!(told(&b).is_empty(), n > 2, "{n} squares");
    }
}

/// Planes and the same faces as splines, far from the origin too, under each way to prove.
#[test]
fn a_cube_of_splines_or_far_away_is_the_same_solid() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for spline in [false, true] {
            for at in [0.0, -3000.0] {
                for (own, opts) in [(false, plain()), (true, closing())] {
                    for k in 0..5 {
                        let what =
                            format!("{proofs:?}, spline {spline}, at {at}, own {own}, cut {k}");
                        let mut f = File {
                            own,
                            spline,
                            ..File::default()
                        };
                        let cube = f.cube(at, at + 10.0);
                        let text = f.of(&[cuts(&cube)[k].clone()]);
                        let mut r = imported_under(&text, &opts, proofs);
                        assert_eq!((r.built.len(), r.unbuilt.len()), (1, 0), "{what}");
                        let b = r.built.remove(0);
                        assert_solid(&b, 6, 1000.0, 1e-5, &what);
                        assert_eq!(b.body.edges().len(), 12, "{what}");
                        assert!(told(&b).is_empty(), "{what}: {:?}", b.notes);
                    }
                }
            }
        }
    }
}

/// Faces that meet by three or more at an edge: two cells with one wall between them, and two cubes with
/// one edge in common. Nothing closes on its own there, so nothing is solid, and the sheet says so. On
/// shared edges the model is refused. A cube with the wall twice, each on edges of its own, is two solids.
#[test]
fn faces_that_meet_by_three_at_an_edge_are_told() {
    for own in [false, true] {
        for cells in [true, false] {
            let what = format!("own edges {own}, two cells {cells}");
            let mut f = File {
                own,
                ..File::default()
            };
            let mut faces = f.cube(0.0, 10.0);
            let y = if cells { 0.0 } else { 10.0 };
            let mut more = f.boxed([10.0, y, 0.0], [20.0, y + 10.0, 10.0], 0.0, false);
            if cells {
                more.remove(0);
            }
            faces.extend(more);
            let of: Vec<u64> = faces.iter().map(|&x| x as u64).collect();
            let text = f.of(&[each(&faces)]);
            if own {
                let b = one(&text, &closing());
                assert_sheet(&b, faces.len(), 0, &what);
                assert!(
                    matches!(told(&b)[..], [Note::ClosedNotSolid { face: Some(f), .. }] if of.contains(&f)),
                    "{what}: {:?}",
                    b.notes
                );
            } else {
                for opts in [plain(), closing()] {
                    let r = imported(&text, &opts);
                    assert_eq!((r.built.len(), r.unbuilt.len()), (0, 1), "{what}");
                }
            }
        }
    }
}

/// Sets `stop` when the faces, each built alone, are about to be sewn.
struct StopAtSewing<'a>(&'a Stop);

impl Trace for StopAtSewing<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("closing.sewing") {
            self.0.set();
        }
    }
}

/// A stop by the caller is the import's own error, whenever it comes: no note stands for it, and no
/// body is another than without it.
#[test]
fn a_stop_is_told_and_makes_nothing_else() {
    for (what, text) in &of_each_kind() {
        let ex = parse(text).unwrap().exchange;
        let on = |stop: &Stop, trace: &dyn Trace| {
            let (doc, settings) = (Document::default(), Settings::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, trace);
            let mut r = import(&ex, &closing(), &mut cx).unwrap();
            r.built.pop().ok_or_else(|| r.unbuilt.remove(0).why)
        };
        let shape = |b: &Built| {
            let solids = b.body.regions().filter(|r| r.is_solid()).count();
            (b.kind, solids, open_edges(&b.body).len(), told(b))
        };
        let whole = on(&Stop::new(), &NoTrace).unwrap();
        let stop = Stop::new();
        match on(&stop, &StopAtSewing(&stop)) {
            Err(why) => assert_eq!(why.kind(), ErrorKind::Cancelled, "{what}: {why:?}"),
            // It closes as written, and nothing of it is sewn.
            Ok(b) => assert!(b.stitch.is_none() && !stop.is_set(), "{what}"),
        }
        for wait in 0..60 {
            let stop = Stop::new();
            let made = std::thread::scope(|s| {
                s.spawn(|| {
                    std::thread::sleep(Duration::from_micros(20 * wait));
                    stop.set();
                });
                on(&stop, &NoTrace)
            });
            match made {
                Ok(b) => assert_eq!(shape(&b), shape(&whole), "{what}, {wait}"),
                Err(why) => {
                    assert_eq!(why.kind(), ErrorKind::Cancelled, "{what}, {wait}: {why:?}");
                }
            }
        }
    }
}
