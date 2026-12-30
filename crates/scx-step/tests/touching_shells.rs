// Written for solidcorex. Apache-2.0.
//! Closed shells of one `SHELL_BASED_SURFACE_MODEL` that touch and share their `EDGE_CURVE`s
//! (#3237): each is read as a solid of its own. Every file is written here, each vertex and each
//! edge once however many shells use it. Every volume is the closed form of the shape.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_step::{ClosedModels, Import, ImportWarning, Note, ReadOptions, import};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A file in the making: its entities, and the vertices and edges already in it.
#[derive(Default)]
struct File {
    data: Vec<String>,
    vertices: BTreeMap<[i64; 3], usize>,
    edges: BTreeMap<String, usize>,
    shells: Vec<usize>,
    /// Whether each shell writes circles of its own, so that shells share only straight edges.
    own_circles: bool,
}

fn key(p: [f64; 3]) -> [i64; 3] {
    p.map(|x| (x * 1e6).round() as i64)
}

fn list(ids: &[usize]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    format!("({})", ids.join(","))
}

impl File {
    fn add(&mut self, e: String) -> usize {
        self.data.push(e);
        self.data.len() + 99
    }

    fn triple(&mut self, kind: &str, p: [f64; 3]) -> usize {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    fn axes(&mut self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> usize {
        let o = self.triple("CARTESIAN_POINT", o);
        let [z, x] = [z, x].map(|d| self.triple("DIRECTION", d));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    fn vertex(&mut self, p: [f64; 3]) -> usize {
        if let Some(&v) = self.vertices.get(&key(p)) {
            return v;
        }
        let at = self.triple("CARTESIAN_POINT", p);
        let v = self.add(format!("VERTEX_POINT('',#{at})"));
        self.vertices.insert(key(p), v);
        v
    }

    fn used(&mut self, edge: usize, forward: bool) -> usize {
        let sense = if forward { "T" } else { "F" };
        self.add(format!("ORIENTED_EDGE('',*,*,#{edge},.{sense}.)"))
    }

    /// A use of the straight edge from `a` to `b`, the edge written once for both ways.
    fn line(&mut self, a: [f64; 3], b: [f64; 3]) -> usize {
        let forward = key(a) < key(b);
        let (from, to) = if forward { (a, b) } else { (b, a) };
        let name = format!("{:?}{:?}", key(from), key(to));
        let edge = match self.edges.get(&name) {
            Some(&e) => e,
            None => {
                let [v, w] = [from, to].map(|p| self.vertex(p));
                let d = [0, 1, 2].map(|k| to[k] - from[k]);
                let long = d.iter().map(|x| x * x).sum::<f64>().sqrt();
                let o = self.triple("CARTESIAN_POINT", from);
                let d = self.triple("DIRECTION", d.map(|x| x / long));
                let d = self.add(format!("VECTOR('',#{d},1.)"));
                let l = self.add(format!("LINE('',#{o},#{d})"));
                let e = self.add(format!("EDGE_CURVE('',#{v},#{w},#{l},.T.)"));
                self.edges.insert(name, e);
                e
            }
        };
        self.used(edge, forward)
    }

    /// A use of the circle of radius `r` about z at height `z`, counter-clockwise if `forward`.
    fn circle(&mut self, r: f64, z: f64, forward: bool) -> usize {
        let own = if self.own_circles {
            self.shells.len()
        } else {
            0
        };
        let name = format!("circle {r} {z} {own}");
        let edge = match self.edges.get(&name) {
            Some(&e) => e,
            None => {
                let v = self.vertex([r, 0.0, z]);
                let axes = self.axes([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let c = self.add(format!("CIRCLE('',#{axes},{r:?})"));
                let e = self.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"));
                self.edges.insert(name, e);
                e
            }
        };
        self.used(edge, forward)
    }

    /// A face on `surface` within `loops`, its normal the surface's where `same`.
    fn face(&mut self, surface: usize, same: bool, loops: Vec<Vec<usize>>) -> usize {
        let mut bounds = Vec::new();
        for (k, uses) in loops.into_iter().enumerate() {
            let l = self.add(format!("EDGE_LOOP('',{})", list(&uses)));
            let kind = ["FACE_OUTER_BOUND", "FACE_BOUND"][k.min(1)];
            bounds.push(self.add(format!("{kind}('',#{l},.T.)")));
        }
        let sense = if same { "T" } else { "F" };
        let bounds = list(&bounds);
        self.add(format!("ADVANCED_FACE('',{bounds},#{surface},.{sense}.)"))
    }

    fn shell(&mut self, faces: &[usize]) {
        let s = self.add(format!("CLOSED_SHELL('',{})", list(faces)));
        self.shells.push(s);
    }

    /// The skin of the box from `low` to `high`, its faces turned into it where `inward`, without
    /// its last `open` faces.
    fn boxed(&mut self, low: [f64; 3], high: [f64; 3], inward: bool, open: usize) {
        let mut faces = Vec::new();
        for axis in 0..3 {
            for top in [false, true] {
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let corner = |a: bool, b: bool| {
                    let mut p = low;
                    p[axis] = if top { high[axis] } else { low[axis] };
                    p[u] = if a { high[u] } else { low[u] };
                    p[v] = if b { high[v] } else { low[v] };
                    p
                };
                // counter-clockwise about the axis; the face's normal is out of the box, or into it
                let mut round = [(false, false), (true, false), (true, true), (false, true)]
                    .map(|(a, b)| corner(a, b));
                let up = top != inward;
                if !up {
                    round.reverse();
                }
                let uses = (0..4)
                    .map(|k| self.line(round[k], round[(k + 1) % 4]))
                    .collect();
                let mut z = [0.0; 3];
                z[axis] = if up { 1.0 } else { -1.0 };
                let mut x = [0.0; 3];
                x[u] = 1.0;
                let axes = self.axes(round[0], z, x);
                let plane = self.add(format!("PLANE('',#{axes})"));
                faces.push(self.face(plane, true, vec![uses]));
            }
        }
        faces.truncate(6 - open);
        self.shell(&faces);
    }

    /// The skin of the ring between the radii `inner` and `outer` about z, `h` high; a rod where
    /// `inner` is 0.
    fn ring(&mut self, inner: f64, outer: f64, h: f64) {
        let mut faces = Vec::new();
        for (r, out) in [(outer, true), (inner, false)] {
            if r == 0.0 {
                continue;
            }
            let axes = self.axes([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let wall = self.add(format!("CYLINDRICAL_SURFACE('',#{axes},{r:?})"));
            let (low, high) = ([r, 0.0, 0.0], [r, 0.0, h]);
            let mut uses = vec![self.circle(r, 0.0, out)];
            if out {
                uses.push(self.line(low, high));
                uses.push(self.circle(r, h, false));
                uses.push(self.line(high, low));
            } else {
                // the same loop the other way round, from the same vertex
                uses.insert(0, self.line(high, low));
                uses.insert(0, self.circle(r, h, true));
                uses.insert(0, self.line(low, high));
            }
            faces.push(self.face(wall, out, vec![uses]));
        }
        for (z, up) in [(0.0, false), (h, true)] {
            let axes = self.axes(
                [0.0, 0.0, z],
                [0.0, 0.0, if up { 1.0 } else { -1.0 }],
                [1.0, 0.0, 0.0],
            );
            let plane = self.add(format!("PLANE('',#{axes})"));
            let mut loops = vec![vec![self.circle(outer, z, up)]];
            if inner > 0.0 {
                loops.push(vec![self.circle(inner, z, !up)]);
            }
            faces.push(self.face(plane, true, loops));
        }
        self.shell(&faces);
    }

    /// The skin of the tetrahedron on `p`, its faces turned into it where `inward`.
    fn tetrahedron(&mut self, p: [[f64; 3]; 4], inward: bool) {
        let less = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|k| a[k] - b[k]);
        let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| a[k] * b[k]).sum::<f64>();
        let mut faces = Vec::new();
        for off in 0..4 {
            let mut t: Vec<_> = (0..4).filter(|&k| k != off).map(|k| p[k]).collect();
            let normal = |t: &[[f64; 3]]| {
                let (a, b) = (less(t[1], t[0]), less(t[2], t[0]));
                [0, 1, 2].map(|k| a[(k + 1) % 3] * b[(k + 2) % 3] - a[(k + 2) % 3] * b[(k + 1) % 3])
            };
            // counter-clockwise about a normal away from the fourth corner, or towards it
            if (dot(normal(&t), less(p[off], t[0])) > 0.0) != inward {
                t.reverse();
            }
            let uses = (0..3).map(|k| self.line(t[k], t[(k + 1) % 3])).collect();
            let axes = self.axes(t[0], normal(&t), less(t[1], t[0]));
            let plane = self.add(format!("PLANE('',#{axes})"));
            faces.push(self.face(plane, true, vec![uses]));
        }
        self.shell(&faces);
    }

    fn text(&self) -> String {
        let mut out = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
             #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
             #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
             #3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n\
             #4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#1,'','');\n\
             #5=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#4))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))REPRESENTATION_CONTEXT('',''));\n",
        );
        out += &format!("#6=SHELL_BASED_SURFACE_MODEL('',{});\n", list(&self.shells));
        out += "#7=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#6),#5);\n";
        for (k, e) in self.data.iter().enumerate() {
            out += &format!("#{}={e};\n", k + 100);
        }
        out + "ENDSEC;\nEND-ISO-10303-21;\n"
    }
}

fn read(file: &File, opts: &ReadOptions) -> Import {
    let ex = scx_p21::parse(&file.text()).unwrap().exchange;
    run(|cx| import(&ex, opts, cx)).unwrap()
}

/// `body`'s volume and faces; it must pass the full check as one solid.
fn sound(body: &Brep) -> (f64, usize) {
    let found = run(|cx| check(body, cx, Scope::Full)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty() && found.class == Class::Solid,
        "{found:?}"
    );
    let v = run(|cx| {
        let accuracy = RelAccuracy::new(1e-10).unwrap();
        let mut budget = cx.budget();
        volume(body, accuracy, cx.scratch, &mut budget, cx.stop).unwrap()
    });
    (v.value, body.faces().len())
}

fn apart(imp: &Import) -> Vec<usize> {
    let said = imp.read.report.warnings.iter();
    said.filter_map(|w| match w {
        ImportWarning::ClosedShellsApart { shells, .. } => Some(*shells),
        _ => None,
    })
    .collect()
}

/// `file` reads as one sound solid for each of `want` (volume, faces), in the order the model lists
/// their shells, and says so once; so it does with the shells listed the other way round. The shells
/// `inside_out` are turned, each named in its solid's notes, and no other has a note.
fn solids(mut file: File, want: &[(f64, usize)], inside_out: &[usize]) {
    let mut want = want.to_vec();
    let turned: Vec<usize> = inside_out.iter().map(|&k| file.shells[k]).collect();
    for _ in 0..2 {
        let imp = read(&file, &ReadOptions::default());
        assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
        assert_eq!(imp.built.len(), want.len());
        for ((b, shell), (volume, count)) in imp.built.iter().zip(&file.shells).zip(&want) {
            let (v, faces) = sound(&b.body);
            assert!((v - volume).abs() <= 1e-9 * volume, "{v} vs {volume}");
            assert_eq!(faces, *count);
            let shell_note = Note::TurnedShell {
                shell: *shell as u64,
            };
            let notes = if turned.contains(shell) {
                vec![shell_note]
            } else {
                vec![]
            };
            assert_eq!(b.notes, notes);
        }
        assert_eq!(apart(&imp), [want.len()]);
        file.shells.reverse();
        want.reverse();
    }
}

/// Two boxes with a whole side in common: its four edges have four uses each.
#[test]
fn two_boxes_that_share_a_side() {
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0, 6.0, 4.0], false, 0);
    f.boxed([10.0, 0.0, 0.0], [13.0, 6.0, 4.0], false, 0);
    solids(f, &[(240.0, 6), (72.0, 6)], &[]);
}

/// Three round one edge, which has six uses, and the middle one written inside out.
#[test]
fn three_boxes_round_one_edge_with_one_inside_out() {
    let mut f = File::default();
    f.boxed([0.0; 3], [5.0; 3], false, 0);
    f.boxed([5.0, 0.0, 0.0], [10.0, 5.0, 5.0], true, 0);
    f.boxed([5.0, 5.0, 0.0], [10.0, 8.0, 5.0], false, 0);
    let want = [(125.0, 6), (125.0, 6), (75.0, 6)];
    solids(f, &want, &[1]);
}

/// Two boxes with one edge in common and no face.
#[test]
fn two_boxes_that_touch_along_an_edge() {
    let mut f = File::default();
    f.boxed([0.0; 3], [5.0; 3], false, 0);
    f.boxed([5.0, 5.0, 0.0], [10.0, 8.0, 5.0], false, 0);
    solids(f, &[(125.0, 6), (75.0, 6)], &[]);
}

/// A rod in a tube in a tube: the walls between them are two faces on one round wall, whose circles
/// four faces use and whose seam two faces use twice each.
#[test]
fn a_rod_and_two_tubes() {
    let mut f = File::default();
    let (r, h) = ([0.0, 3.5, 8.5, 12.25], 2.0);
    for k in 0..3 {
        f.ring(r[k], r[k + 1], h);
    }
    let v = |k: usize| PI * (r[k + 1] * r[k + 1] - r[k] * r[k]) * h;
    solids(f, &[(v(0), 3), (v(1), 4), (v(2), 4)], &[]);
}

/// The seam alone: a rod in a tube, each with circles of its own. The one edge they share has two
/// faces, each using it twice.
#[test]
fn a_rod_and_a_tube_that_share_only_the_seam() {
    let mut f = File {
        own_circles: true,
        ..File::default()
    };
    f.ring(0.0, 3.5, 2.0);
    f.ring(3.5, 8.5, 2.0);
    let text = f.text();
    let edges = text.matches("=EDGE_CURVE(").count();
    // the wall they meet at has its two circles twice, the tube's outside its own two, and two seams
    assert_eq!(edges, 2 * 3 + 2);
    let want = [(24.5 * PI, 3), ((72.25 - 12.25) * 2.0 * PI, 4)];
    solids(f, &want, &[]);
}

/// One of three shells does not read: its plane, an edge of its own, or a loop is broken. The other
/// two come in, whichever is listed first, and a warning names the third. So it is with one other.
#[test]
fn a_shell_that_does_not_read_is_named_and_the_others_come_in() {
    let boxes = [
        ([0.0; 3], [5.0; 3], 125.0),
        ([5.0, 0.0, 0.0], [10.0, 5.0, 5.0], 125.0),
        ([5.0, 5.0, 0.0], [10.0, 8.0, 5.0], 75.0),
    ];
    for (what, broken) in [
        ("PLANE(", "PLANE('',$)"),
        ("EDGE_CURVE(", "EDGE_CURVE('',$,$,$,.T.)"),
        ("EDGE_LOOP(", "EDGE_LOOP('',(#99999))"),
    ] {
        for good in [&boxes[..2], &boxes[1..2]] {
            for reversed in [false, true] {
                let mut f = File::default();
                for &(low, high, _) in good {
                    f.boxed(low, high, false, 0);
                }
                f.boxed(boxes[2].0, boxes[2].1, false, 0);
                let bad = *f.shells.last().unwrap() as u64;
                let last = f.data.iter().rposition(|e| e.starts_with(what)).unwrap();
                f.data[last] = broken.into();
                let mut want: Vec<f64> = good.iter().map(|b| b.2).collect();
                if reversed {
                    f.shells.reverse();
                    want.reverse();
                }
                let imp = read(&f, &ReadOptions::default());
                assert_eq!(imp.built.len(), want.len(), "{what} {:?}", imp.unbuilt);
                for (b, volume) in imp.built.iter().zip(&want) {
                    let (v, faces) = sound(&b.body);
                    assert!((v - volume).abs() <= 1e-9 * volume, "{v} vs {volume}");
                    assert_eq!(faces, 6);
                }
                assert_eq!(imp.unbuilt.len(), 1);
                let named = ImportWarning::ShellLeftOut {
                    model: 6,
                    shell: bad,
                };
                assert_eq!(left_out(&imp), [bad]);
                assert!(named.to_string().contains(&format!("#{bad} ")));
            }
        }
    }
}

/// The shells of `imp` that a warning says were left out.
fn left_out(imp: &Import) -> Vec<u64> {
    let said = imp.read.report.warnings.iter();
    said.filter_map(|w| match w {
        ImportWarning::ShellLeftOut { model: 6, shell } => Some(*shell),
        _ => None,
    })
    .collect()
}

/// Beside an open shell too: a box, one whose plane is broken, and an open one, all apart.
#[test]
fn a_shell_that_does_not_read_is_named_beside_an_open_one_too() {
    let mut f = File::default();
    f.boxed([0.0; 3], [5.0; 3], false, 0);
    f.boxed([10.0, 0.0, 0.0], [15.0, 5.0, 5.0], false, 0);
    let last = f.data.iter().rposition(|e| e.starts_with("PLANE("));
    f.data[last.unwrap()] = "PLANE('',$)".into();
    f.boxed([20.0, 0.0, 0.0], [25.0, 5.0, 5.0], false, 1);
    let open = f.data.last_mut().unwrap();
    *open = open.replace("CLOSED_SHELL", "OPEN_SHELL");
    let imp = read(&f, &ReadOptions::default());
    assert_eq!((imp.built.len(), imp.unbuilt.len()), (2, 1));
    assert!((sound(&imp.built[0].body).0 - 125.0).abs() < 1e-9 * 125.0);
    assert_eq!(imp.built[1].body.faces().len(), 5);
    assert_eq!(left_out(&imp), [f.shells[1] as u64]);
}

/// Two boxes whose wall between them is one `ADVANCED_FACE`, which the second lists turned round.
#[test]
fn two_boxes_that_share_the_face_between_them() {
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0, 6.0, 4.0], false, 0);
    f.boxed([10.0, 0.0, 0.0], [13.0, 6.0, 4.0], false, 0);
    // a box's faces are listed low x, high x, and so on
    let faces = |f: &File, k: usize| {
        let text = &f.data[f.shells[k] - 100];
        let inside = text.split_once("(#").unwrap().1.trim_end_matches(')');
        let ids: Vec<usize> = inside.split(",#").map(|i| i.parse().unwrap()).collect();
        ids
    };
    let wall = faces(&f, 0)[1];
    let turned = f.add(format!("ORIENTED_FACE('',*,#{wall},.F.)"));
    let mut second = faces(&f, 1);
    second[0] = turned;
    let at = f.shells[1] - 100;
    f.data[at] = format!("CLOSED_SHELL('',{})", list(&second));
    solids(f, &[(240.0, 6), (72.0, 6)], &[]);
}

/// What it can get wrong: a hollow whose skin touches the solid's along an edge they share, here a
/// tetrahedron on an upright edge of a box. No body of both was made before either. It comes in as
/// a solid of its own, `|(3, 1) x (1, 3)| 10 / 6 = 40 / 3`, beside the whole box, and the
/// import says both: that the shells were split, and that this one was turned.
#[test]
fn a_hollow_that_touches_its_solid_along_an_edge_is_a_turned_solid() {
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0; 3], false, 0);
    let tip = [[3.0, 1.0, 5.0], [1.0, 3.0, 5.0]];
    f.tetrahedron([[0.0; 3], [0.0, 0.0, 10.0], tip[0], tip[1]], true);
    solids(f, &[(1000.0, 6), (40.0 / 3.0, 4)], &[1]);
}

/// Shells of two faces on one loop of 100 edges. A body may have four times the uses the file lists
/// and 10,000 more, here 10,400: with 52 shells the model has as many and each shell is a body;
/// with 53 it is one body, refused for its uses as before.
#[test]
fn a_model_past_the_limit_of_uses_stays_one_body() {
    for (shells, bodies) in [(52, 52), (53, 1)] {
        let mut f = File::default();
        let at = |k: usize| {
            let a = 2.0 * PI * (k % 100) as f64 / 100.0;
            [10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0]
        };
        let uses: Vec<_> = (0..100).map(|k| f.line(at(k), at(k + 1))).collect();
        let l = f.add(format!("EDGE_LOOP('',{})", list(&uses)));
        let bound = f.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        let axes = f.axes([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let plane = f.add(format!("PLANE('',#{axes})"));
        for _ in 0..shells {
            let faces = ["T", "F"]
                .map(|same| f.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.{same}.)")));
            f.shell(&faces);
        }
        let imp = read(&f, &ReadOptions::default());
        assert_eq!(imp.read.bodies.len(), bodies);
        if bodies == 1 {
            let why = format!("{:?}", imp.unbuilt[0].why);
            assert!(why.contains("TooManyItems"), "{why}");
        }
    }
}

/// A model that is not all touching solids stays one body, as before: here a third box shares no
/// edge (it could be a hollow of the first), here one lacks a side, here a shell is listed twice,
/// and here the caller asked for the surfaces.
#[test]
fn other_models_stay_one_body() {
    let pair = |open: usize| {
        let mut f = File::default();
        f.boxed([0.0; 3], [10.0, 6.0, 4.0], false, 0);
        f.boxed([10.0, 0.0, 0.0], [13.0, 6.0, 4.0], false, open);
        f
    };
    let mut hollowed = pair(0);
    hollowed.boxed([1.0; 3], [3.0; 3], true, 0);
    // one shell listed twice, plainly and through an `ORIENTED_CLOSED_SHELL`: one solid, not two
    let mut twice = File::default();
    twice.boxed([0.0; 3], [5.0; 3], false, 0);
    let shell = twice.shells[0];
    let mut turned = pair(0);
    let first = turned.shells[0];
    let again = turned.add(format!("ORIENTED_CLOSED_SHELL('',*,#{first},.F.)"));
    turned.shells.push(again);
    twice.shells.push(shell);
    let surfaces = ReadOptions::default().reading_closed_models(ClosedModels::Surfaces);
    let solids = ReadOptions::default();
    for (f, opts) in [
        (&hollowed, &solids),
        (&twice, &solids),
        (&turned, &solids),
        (&pair(1), &solids),
        (&pair(0), &surfaces),
    ] {
        let imp = read(f, opts);
        assert_eq!((imp.read.bodies.len(), apart(&imp)), (1, vec![]));
    }
    // shells apart, one the hollow of the other: one body with its hollow
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0, 6.0, 4.0], false, 0);
    f.boxed([1.0; 3], [3.0; 3], true, 0);
    let imp = read(&f, &solids);
    assert_eq!((imp.built.len(), apart(&imp)), (1, vec![]));
    assert!((sound(&imp.built[0].body).0 - 232.0).abs() < 1e-9 * 232.0);
}
