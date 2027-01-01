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

use scx_brep::op::{Cx, Event, NoTrace, Scratch, Settings, Trace};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_step::{
    BuildError, Built, ClosedModels, Executor, Import, ImportWarning, ImportedBody, Note,
    Numbering, OldFace, ReadOptions, SolidOrSheet, Unresolved, Waits, build_bodies, build_body,
    import, import_with_executor,
};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    on(Settings::new(), f)
}

fn on<R>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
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
    /// The shells of a second model.
    beside: Vec<usize>,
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

    /// Writes shell `k` inside out: each of its faces against its loops and its surface.
    fn turn(&mut self, k: usize) {
        let ids = |text: &str| -> Vec<usize> {
            let refs = text.split('#').skip(1);
            let digits = |r: &str| {
                r.chars()
                    .take_while(char::is_ascii_digit)
                    .collect::<String>()
            };
            refs.map(|r| digits(r).parse().unwrap()).collect()
        };
        for face in ids(&self.data[self.shells[k] - 100]) {
            let text = self.data[face - 100].clone();
            let of = ids(&text);
            let (surface, bounds) = of.split_last().unwrap();
            for &b in bounds {
                let was = &self.data[b - 100];
                assert!(was.ends_with(",.T.)"));
                self.data[b - 100] = was.replace(",.T.)", ",.F.)");
            }
            let same = text.ends_with(",.T.)");
            let sense = if same { "F" } else { "T" };
            self.data[face - 100] =
                format!("ADVANCED_FACE('',{},#{surface},.{sense}.)", list(bounds));
        }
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
        let mut models = vec![6];
        if !self.beside.is_empty() {
            models.push(8);
            out += &format!("#8=SHELL_BASED_SURFACE_MODEL('',{});\n", list(&self.beside));
        }
        let models = list(&models);
        out += &format!("#7=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',{models},#5);\n");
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

/// That `why` is an edge that more than two faces use.
fn non_manifold(why: &BuildError) -> bool {
    let waits = Waits::NonManifold;
    matches!(why, BuildError::Pending { waits: w, .. } if *w == waits)
}

/// A hollow whose skin touches the solid's along an edge they share, here a tetrahedron on an
/// upright edge of a box: no body of both can be made, and the two are no solids of their own,
/// which would hold the hollow's space twice (1000 + 40 / 3 for 1000 - 40 / 3). They stay one body,
/// refused, and both are named, whichever is listed first and also where the file has the whole
/// part inside out; the solid beside them that the box shares a side with comes in. With the
/// surfaces of what is refused asked for, the two come in as one sheet.
#[test]
fn a_hollow_that_touches_its_solid_along_an_edge_is_refused_with_it() {
    let tip = [[3.0, 1.0, 5.0], [1.0, 3.0, 5.0]];
    for inside_out in [false, true] {
        for reversed in [false, true] {
            let mut f = File::default();
            f.boxed([0.0; 3], [10.0; 3], inside_out, 0);
            f.tetrahedron([[0.0; 3], [0.0, 0.0, 10.0], tip[0], tip[1]], !inside_out);
            f.boxed([10.0, 0.0, 0.0], [12.0, 10.0, 10.0], inside_out, 0);
            let mut both: Vec<u64> = f.shells[..2].iter().map(|&s| s as u64).collect();
            if reversed {
                f.shells.reverse();
                both.reverse();
            }
            let imp = read(&f, &ReadOptions::default());
            assert_eq!(imp.unbuilt.len(), 1, "{inside_out} {reversed}");
            assert!(non_manifold(&imp.unbuilt[0].why));
            assert_eq!(left_out(&imp), both);
            assert_eq!(imp.built.len(), 1);
            let (v, faces) = sound(&imp.built[0].body);
            assert!((v - 200.0).abs() < 1e-9 * 200.0 && faces == 6, "{v}");
            let opts = ReadOptions::default().keeping_refused_as_surfaces();
            let imp = read(&f, &opts);
            assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
            let sheets = imp.built.iter().filter(|b| b.surfaces.is_some());
            let faces: Vec<usize> = sheets.map(|b| b.body.faces().len()).collect();
            assert_eq!(faces, [10], "{inside_out} {reversed}");
            assert_eq!(imp.built.len(), 2);
        }
    }
}

/// A box, a hollow in it that touches nothing of it, and a solid that shares an edge with each.
fn tied_by_a_third() -> File {
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0; 3], false, 0);
    let (a, b) = ([3.0; 3], [5.0, 3.0, 3.0]);
    f.tetrahedron([a, b, [3.0, 5.0, 3.0], [3.0, 3.0, 5.0]], true);
    f.tetrahedron([[0.0; 3], [0.0, 0.0, 10.0], a, b], false);
    f
}

/// A box with a hollow that touches nothing of it, and a solid in the box that shares an edge with
/// each: the box less its hollow is one body, and the solid another. The hollow holds 2 * 2 * 2 / 6
/// and the solid, between the box's upright edge and an edge of the hollow, 10 * 3 * 2 / 6.
#[test]
fn a_hollow_tied_to_its_solid_by_another_shell_is_taken_from_it() {
    let f = tied_by_a_third();
    let imp = read(&f, &ReadOptions::default());
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let sizes: Vec<_> = imp.built.iter().map(|b| sound(&b.body)).collect();
    let want = [(1000.0 - 4.0 / 3.0, 10), (10.0, 4)];
    assert_eq!(sizes.len(), want.len());
    for ((v, faces), (volume, count)) in sizes.iter().zip(&want) {
        assert!((v - volume).abs() < 1e-9 * volume, "{v} vs {volume}");
        assert_eq!(faces, count);
    }
    assert_eq!(apart(&imp), [3]);
}

/// The volumes of the bodies `built`, which are sound.
fn volumes<'a>(built: impl IntoIterator<Item = &'a Built>) -> Vec<f64> {
    built.into_iter().map(|b| sound(&b.body).0).collect()
}

/// `read` gives the model as one body, and `build_body` refuses it as it is: a caller that builds
/// body by body never has a hollow as a solid. `build_bodies` gives what `import` does, and each
/// body `import` lists is, built alone, the one it gives.
#[test]
fn building_body_by_body_gives_the_bodies_of_the_import() {
    let opts = ReadOptions::default();
    let c = [[0.0; 3], [0.0, 0.0, 10.0], [3.0, 1.0, 5.0], [1.0, 3.0, 5.0]];
    for hollow in [false, true] {
        let mut f = File::default();
        f.boxed([0.0; 3], [10.0; 3], false, 0);
        f.boxed([10.0, 0.0, 0.0], [12.0, 10.0, 10.0], false, 0);
        if hollow {
            f.tetrahedron(c, true);
        }
        let ex = scx_p21::parse(&f.text()).unwrap().exchange;
        let plan = scx_step::read(&ex, &opts).unwrap();
        assert_eq!(plan.bodies.len(), 1);
        assert_eq!(plan.bodies[0].shells.len(), f.shells.len());
        let one = run(|cx| build_body(&ex, &plan.bodies[0], &opts, cx));
        assert!(non_manifold(&one.unwrap_err()), "{hollow}");

        let whole = read(&f, &opts);
        let want = if hollow {
            vec![200.0]
        } else {
            vec![1000.0, 200.0]
        };
        let made = run(|cx| build_bodies(&ex, &plan.bodies[0], &opts, cx));
        let built = made
            .bodies
            .iter()
            .filter_map(|(_, made)| made.as_ref().ok());
        for got in [volumes(built), volumes(&whole.built)] {
            assert_eq!(got.len(), want.len());
            for (v, volume) in got.iter().zip(&want) {
                assert!((v - volume).abs() < 1e-9 * volume, "{v} vs {volume}");
            }
        }
        assert_eq!(made.bodies.len(), 2);
        let of = |w: &ImportWarning| matches!(w, ImportWarning::ShellLeftOut { .. });
        assert_eq!(
            made.warnings.iter().filter(|w| of(w)).count(),
            2 * usize::from(hollow)
        );
        let numbers: Vec<usize> = made.bodies.iter().map(|(b, _)| b.number).collect();
        assert_eq!(numbers, [0, 1]);
        let before = opts.numbering_by(Numbering::V0_8);
        let plan = scx_step::read(&ex, &before).unwrap();
        let made = run(|cx| build_bodies(&ex, &plan.bodies[0], &before, cx));
        let numbers: Vec<usize> = made.bodies.iter().map(|(b, _)| b.number).collect();
        assert_eq!(numbers, [0, ImportedBody::UNNUMBERED]);

        assert_eq!(whole.read.bodies.len(), 2);
        for body in &whole.read.bodies {
            let again = run(|cx| build_body(&ex, body, &opts, cx));
            match whole.built.iter().find(|b| b.number == body.number) {
                Some(b) => assert_eq!(sound(&again.unwrap().body), sound(&b.body)),
                None => assert!(non_manifold(&again.unwrap_err())),
            }
        }
    }
}

struct Backwards;

impl Executor for Backwards {
    fn scope(&self, n: usize, run: &(dyn Fn(usize) + Sync)) {
        (0..n).rev().for_each(run);
    }
}

/// Each of the shells that touch has the number of its place in the file, and a shell with its hollow
/// both of theirs; the model after them has the next. As 0.8.0 counted, that model keeps its number,
/// 1, and the second and third shell of the first have those past it. Neither goes by what is made
/// of the shells.
#[test]
fn a_body_after_touching_shells_keeps_its_number() {
    for rule in [Numbering::File, Numbering::V0_8] {
        numbers_of_touching_shells(rule);
    }
}

/// By the numbers of 0.8.0 a second shell that touches has the number it had, whether a body written
/// as several types, which 0.8.0 skipped, is beside it or not: that comes after all of the shells. A
/// body 0.8.0 read, and that is left out for its types, leaves its number unused, also as the last.
#[test]
fn a_touching_shell_keeps_its_number_beside_a_body_of_several_types() {
    let file = |touching_first: bool| {
        let mut f = File::default();
        f.boxed([0.0; 3], [10.0; 3], false, 0);
        f.boxed([10.0, 0.0, 0.0], [12.0, 10.0, 10.0], false, 0);
        f.boxed([20.0, 0.0, 0.0], [21.0, 1.0, 1.0], false, 0);
        f.beside.extend(f.shells.pop());
        if !touching_first {
            std::mem::swap(&mut f.shells, &mut f.beside);
        }
        f
    };
    let own = "GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')";
    for (touching_first, several, want) in [
        (true, None, &[(0, 6), (1, 8), (2, 6)][..]),
        (true, Some(true), &[(0, 6), (1, 6), (2, 8)]),
        (true, Some(false), &[(0, 6), (2, 6)]),
        (false, Some(true), &[(0, 6), (1, 8), (2, 8)]),
    ] {
        let f = file(touching_first);
        let mut text = f.text();
        if let Some(reads) = several {
            let shells = list(&f.beside);
            let simple = format!("#8=SHELL_BASED_SURFACE_MODEL('',{shells});");
            assert!(text.contains(&simple));
            let types = if reads {
                format!("#8=({own}SHELL_BASED_SURFACE_MODEL({shells}));")
            } else {
                let solid = format!("MANIFOLD_SOLID_BREP(#{})", f.beside[0]);
                format!("#8=(SHELL_BASED_SURFACE_MODEL('',{shells}){solid});")
            };
            text = text.replace(&simple, &types);
        }
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let opts = ReadOptions::default().numbering_by(Numbering::V0_8);
        let imp = run(|cx| import(&ex, &opts, cx)).unwrap();
        let got: Vec<_> = imp.built.iter().map(|b| (b.number, b.entity)).collect();
        assert_eq!(got, want, "{touching_first} {several:?}");
    }
}

/// Such a shell also keeps it beside a solid by construction that reads only since a solid of several
/// types in its tree does: that comes after it too.
#[test]
fn a_touching_shell_keeps_its_number_beside_a_tree_of_a_body_of_several_types() {
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0; 3], false, 0);
    f.boxed([10.0, 0.0, 0.0], [12.0, 10.0, 10.0], false, 0);
    f.boxed([20.0, 0.0, 0.0], [21.0, 1.0, 1.0], false, 0);
    f.beside.extend(f.shells.pop());
    let shell = f.beside[0];
    let tree = format!(
        "#9=CSG_SOLID('',#10);\n#10=BOOLEAN_RESULT('',.UNION.,#11,#12);\n\
         #11=(GEOMETRIC_REPRESENTATION_ITEM()MANIFOLD_SOLID_BREP(#{shell})REPRESENTATION_ITEM(''));\n\
         #12=SPHERE('',1.,#13);\n#13=CARTESIAN_POINT('',(20.,0.,0.));\nENDSEC;\nEND-ISO"
    );
    let text = f.text().replace("ENDSEC;\nEND-ISO", &tree);
    let listed = format!("REPRESENTATION('',{},#5)", list(&[6, 8]));
    assert!(text.contains(&listed));
    let text = text.replace(
        &listed,
        &format!("REPRESENTATION('',{},#5)", list(&[9, 6, 8])),
    );
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let opts = ReadOptions::default().numbering_by(Numbering::V0_8);
    let imp = run(|cx| import(&ex, &opts, cx)).unwrap();
    let mut got: Vec<_> = imp.built.iter().map(|b| (b.number, b.entity)).collect();
    got.retain(|b| b.1 != 9);
    assert_eq!(got, [(0, 6), (1, 8), (2, 6)]);
    let of_tree = imp.read.bodies.iter().find(|b| b.entity == 9).unwrap();
    assert_eq!(of_tree.number, 3);
}

fn numbers_of_touching_shells(rule: Numbering) {
    let by_file = rule == Numbering::File;
    let c = [[0.0; 3], [0.0, 0.0, 10.0], [3.0, 1.0, 5.0], [1.0, 3.0, 5.0]];
    for hollow in [false, true] {
        let mut f = File::default();
        f.boxed([0.0; 3], [10.0; 3], false, 0);
        f.tetrahedron(
            c.map(|[x, y, z]| if hollow { [x, y, z] } else { [-x, y, z] }),
            true,
        );
        f.boxed([10.0, 0.0, 0.0], [12.0, 10.0, 10.0], false, 0);
        f.boxed([20.0, 0.0, 0.0], [21.0, 1.0, 1.0], false, 0);
        f.beside.extend(f.shells.pop());
        let opts = ReadOptions::default().numbering_by(rule);
        let imp = read(&f, &opts);
        let got: Vec<_> = imp.built.iter().map(|b| (b.number, b.entity)).collect();
        let want: &[_] = match (hollow, by_file) {
            (true, true) => &[(2, 6), (3, 8)],
            (false, true) => &[(0, 6), (1, 6), (2, 6), (3, 8)],
            (true, false) => &[(1, 8), (3, 6)],
            (false, false) => &[(0, 6), (1, 8), (2, 6), (3, 6)],
        };
        assert_eq!(got, want);
        let size = |n: usize| {
            let b = imp.built.iter().find(|b| b.number == n).unwrap();
            sound(&b.body).0
        };
        let (small, last) = if by_file { (3, 2) } else { (1, 3) };
        assert!((size(small) - 1.0).abs() < 1e-9 && (size(last) - 200.0).abs() < 1e-6);
        for b in &imp.built {
            let listed = imp.read.numbered(b.number).unwrap();
            assert_eq!((listed.entity, &listed.source), (b.entity, &b.source));
            assert_eq!(imp.read.holding(b.source.numbers()), [listed]);
            // the faces of this body, and none of another shell's
            assert_eq!(
                b.source_faces().len(),
                if by_file { b.body.faces().len() } else { 0 }
            );
        }
        // built by an executor, the last first: the same
        let ex = scx_p21::parse(&f.text()).unwrap().exchange;
        let other = run(|cx| import_with_executor(&ex, &opts, cx, &Backwards)).unwrap();
        let numbers = |i: &Import| i.built.iter().map(|b| b.number).collect::<Vec<_>>();
        assert_eq!(numbers(&other), numbers(&imp));
        assert_eq!(volumes(&other.built), volumes(&imp.built));
        assert_eq!(other.read.bodies, imp.read.bodies);
        assert_eq!(other.read.report.warnings, imp.read.report.warnings);
        let listed: Vec<usize> = imp.read.bodies.iter().map(|b| b.number).collect();
        let want: &[usize] = match (hollow, by_file) {
            (true, true) => &[0, 2, 3],
            (true, false) => &[0, 1, 3],
            (false, _) => &[0, 1, 2, 3],
        };
        assert_eq!(listed, want);
        if hollow && by_file {
            // refused as one body, which holds both numbers
            assert_eq!(imp.read.bodies[0].source.numbers(), [0, 1]);
            assert_eq!(imp.unbuilt_numbers(), [0]);
        }
    }
}

/// To 0.8.0 shells that touch were one body, a sheet of the faces of all, which had their numbers in
/// that. Each of the bodies they are now has those of its own faces: a number of another's names none, and
/// the numbers go on from the one body to the next.
#[test]
fn the_faces_of_touching_shells_keep_their_numbers_in_the_one_body_0_8_gave() {
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0; 3], false, 0);
    f.boxed([10.0, 0.0, 0.0], [12.0, 10.0, 10.0], false, 0);
    let left_out = Some(OldFace::Unresolved(Unresolved::LeftOut));
    for opts in [
        ReadOptions::default(),
        ReadOptions::default()
            .healing()
            .closing_gaps()
            .keeping_refused_as_surfaces(),
    ] {
        let imp = read(&f, &opts.numbering_by(Numbering::V0_8));
        let [first, second] = &imp.built[..] else {
            panic!("{} bodies", imp.built.len());
        };
        for (b, own) in [(first, 0..6), (second, 6..12)] {
            assert_eq!(b.face_numbers(), own.clone().collect::<Vec<_>>());
            for n in 0..12 {
                let face = b.body.faces().zip(b.face_numbers()).find(|f| f.1 == n);
                let want = face.map(|(face, _)| OldFace::Face(face.id()));
                let want = want.or_else(|| left_out.clone());
                assert_eq!(b.face_of_0_8(n), want, "{n}");
            }
            assert_eq!(b.face_of_0_8(12), Some(OldFace::None));
        }
    }
}

/// A solid that lies in another and faces the same way is a solid as read, as in a model whose
/// shells share nothing: the import says that nobody took one from the other.
#[test]
fn a_solid_in_another_that_shares_an_edge_is_a_solid() {
    let mut f = File::default();
    f.boxed([0.0; 3], [10.0; 3], false, 0);
    let tip = [[3.0, 1.0, 5.0], [1.0, 3.0, 5.0]];
    f.tetrahedron([[0.0; 3], [0.0, 0.0, 10.0], tip[0], tip[1]], false);
    solids(f, &[(1000.0, 6), (40.0 / 3.0, 4)], &[]);
}

/// Inside out, and with its box in the other's, but not in the other: the rod in a tube, the middle
/// tube of three, and the middle one of three boxes in a row, all of whose corners the others have.
#[test]
fn a_solid_inside_out_in_the_gap_of_another_is_turned() {
    for k in 0..2 {
        let mut f = File::default();
        let r = [0.0, 3.5, 8.5, 12.25];
        for n in 0..3 {
            f.ring(r[n], r[n + 1], 2.0);
        }
        f.turn(k);
        let v = |n: usize| PI * (r[n + 1] * r[n + 1] - r[n] * r[n]) * 2.0;
        solids(f, &[(v(0), 3), (v(1), 4), (v(2), 4)], &[k]);
    }
    // the middle one of three boxes in a row, all of whose corners the others have
    let mut f = File::default();
    f.boxed([0.0; 3], [3.0, 4.0, 3.0], false, 0);
    f.boxed([6.0, 0.0, 0.0], [9.0, 4.0, 3.0], false, 0);
    f.boxed([3.0, 0.0, 0.0], [6.0, 4.0, 3.0], true, 0);
    solids(f, &[(36.0, 6), (36.0, 6), (36.0, 6)], &[2]);
}

/// Two boxes with only a corner in common share no edge: one body of two solids, as before.
#[test]
fn two_boxes_that_touch_at_a_corner_stay_one_body() {
    let mut f = File::default();
    f.boxed([0.0; 3], [5.0; 3], false, 0);
    f.boxed([5.0; 3], [8.0; 3], false, 0);
    let imp = read(&f, &ReadOptions::default());
    assert_eq!((imp.read.bodies.len(), apart(&imp)), (1, vec![]));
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

/// What came of a model, in few words.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Came {
    /// Nothing, as the grant was too short.
    Short,
    /// One sheet, for the same reason.
    ShortSheet,
    /// Nothing, as more than two faces use an edge.
    Refused,
    /// One sheet, for the same reason.
    RefusedSheet,
    /// The solids it is of.
    Solids,
}

/// What came of a model of the solids `want` or, where that is `None`, of no solid; anything else
/// fails.
fn came(made: Vec<Result<&Built, &BuildError>>, want: Option<&[f64]>, at: &str) -> Came {
    let short = |why: &BuildError| match why {
        BuildError::Exhausted(_) => true,
        why => {
            assert!(non_manifold(why) && want.is_none(), "{at}: {why:?}");
            false
        }
    };
    match made[..] {
        [Err(why)] if short(why) => return Came::Short,
        [Err(_)] => return Came::Refused,
        [Ok(b)] if b.surfaces.is_some() => {
            assert_eq!(b.kind, SolidOrSheet::Sheet, "{at}");
            let why = &b.surfaces.as_ref().unwrap().refused;
            return if short(why) {
                Came::ShortSheet
            } else {
                Came::RefusedSheet
            };
        }
        _ => {}
    }
    let got = volumes(made.into_iter().map(|b| b.expect(at)));
    let want = want.unwrap_or_else(|| panic!("{at}: solids of {got:?}"));
    assert_eq!(got.len(), want.len(), "{at}: {got:?}");
    for (v, volume) in got.iter().zip(want) {
        assert!((v - volume).abs() < 1e-9 * volume, "{at}: {got:?}");
    }
    Came::Solids
}

/// `file` built on each of `grants` by every public way that gives several bodies, with and without
/// the surfaces of what is refused, the shells in both orders: `want` in the file's order. What came
/// of each, which is the same by each way.
fn on_grants(mut file: File, want: Option<&[f64]>, grants: &[u64], surfaces: bool) -> Vec<Came> {
    let mut opts = ReadOptions::default();
    if surfaces {
        opts = opts.keeping_refused_as_surfaces();
    }
    let mut want = want.map(<[f64]>::to_vec);
    let mut all = Vec::new();
    for reversed in [false, true] {
        let ex = scx_p21::parse(&file.text()).unwrap().exchange;
        let plan = scx_step::read(&ex, &opts).unwrap();
        for &grant in grants {
            let at = format!("grant {grant}, surfaces {surfaces}, reversed {reversed}");
            let with = Settings::new().with_budget(grant);
            let want = want.as_deref();
            let made = on(with, |cx| build_bodies(&ex, &plan.bodies[0], &opts, cx));
            let bodies = made.bodies.iter().map(|(_, b)| b.as_ref()).collect();
            let first = came(bodies, want, &at);
            assert_eq!(made.warnings.is_empty(), first != Came::Solids, "{at}");
            let whole = [
                on(with, |cx| import(&ex, &opts, cx)).unwrap(),
                on(with, |cx| import_with_executor(&ex, &opts, cx, &Backwards)).unwrap(),
            ];
            for imp in whole {
                let bad = imp.unbuilt.iter().map(|u| Err(&u.why));
                let bodies = imp.built.iter().map(Ok).chain(bad).collect();
                assert_eq!(came(bodies, want, &at), first, "{at}");
                assert_eq!(imp.read.bodies.len(), made.bodies.len(), "{at}");
            }
            all.push(first);
        }
        file.shells.reverse();
        if let Some(want) = &mut want {
            want.reverse();
        }
    }
    all
}

/// A box of 12 * 11 * 8 = 1056 and a tetrahedron of 8 * (4 * 4 - 2 * 1) / 6 = 56 / 3 on its upright
/// edge at 0, written inside out: in the box, its hollow, or outside.
fn box_and_tetrahedron(inside: bool) -> File {
    let mut f = File::default();
    f.boxed([0.0; 3], [12.0, 11.0, 8.0], false, 0);
    let s = if inside { 1.0 } else { -1.0 };
    let tips = [[s * 4.0, 2.0, 4.0], [s, 4.0, 5.0]];
    f.tetrahedron([[0.0; 3], [0.0, 0.0, 8.0], tips[0], tips[1]], true);
    f
}

/// The hollow has fewer faces than the box, so there are grants on which it alone is built. On none
/// does it come in as a solid: the two are one body, which a short grant refuses. Nor does one of two
/// solids come in alone.
#[test]
fn a_short_grant_makes_no_solid_of_a_hollow() {
    // and one, between two steps, that may tell what the model is and not have its sheet ready
    let grants = (0..=3000).step_by(50).chain([1310, 1_000_000]);
    let grants: Vec<u64> = grants.collect();
    for inside in [true, false] {
        for surfaces in [false, true] {
            let want = [1056.0, 56.0 / 3.0];
            let want = (!inside).then_some(&want[..]);
            let mut got = on_grants(box_and_tetrahedron(inside), want, &grants, surfaces);
            let enough = match (inside, surfaces) {
                (true, false) => Came::Refused,
                (true, true) => Came::RefusedSheet,
                (false, _) => Came::Solids,
            };
            assert_eq!(got[grants.len() - 1], enough);
            assert_eq!(got.last(), Some(&enough));
            got.sort_unstable();
            got.dedup();
            // With surfaces, which of the two takes more work, to judge the model or to make its
            // sheet, decides what comes between: a sheet for want of budget, or the model's own
            // refusal without a sheet (`build_as_surfaces` gives it back unchanged).
            assert!(got.contains(&Came::Short), "{inside}: {got:?}");
            got.retain(|c| *c != Came::Short && *c != enough);
            let between = |c: &Came| match c {
                Came::ShortSheet => surfaces,
                Came::Refused => surfaces && inside,
                _ => false,
            };
            assert!(got.iter().all(between), "{inside}: {got:?}");
        }
    }
}

/// So it is with a hollow that only a third shell ties to its solid: it is taken out, or nothing
/// comes in.
#[test]
fn a_short_grant_leaves_no_hollow_in_a_solid() {
    // close by each other where the two are first made one body
    let near = (1700..2200).step_by(4);
    let grants: Vec<u64> = (0..=4000)
        .step_by(200)
        .chain(near)
        .chain([1_000_000])
        .collect();
    for surfaces in [false, true] {
        let f = tied_by_a_third();
        let ex = scx_p21::parse(&f.text()).unwrap().exchange;
        let mut opts = ReadOptions::default();
        if surfaces {
            opts = opts.keeping_refused_as_surfaces();
        }
        let mut last = Vec::new();
        for &grant in &grants {
            let with = Settings::new().with_budget(grant);
            let imp = on(with, |cx| import(&ex, &opts, cx)).unwrap();
            let solids = imp.built.iter().filter(|b| b.surfaces.is_none());
            last = volumes(solids);
            let known = [1000.0 - 4.0 / 3.0, 10.0];
            for v in &last {
                let one = known.iter().any(|k| (v - k).abs() < 1e-9 * k);
                assert!(one, "grant {grant}, surfaces {surfaces}: {last:?}");
            }
        }
        assert_eq!(last.len(), 2);
    }
}

/// A stop set while the shells are built stops the whole model, however many of them are built by
/// then: the hollow, built first here, is no solid.
#[test]
fn a_stop_between_the_shells_leaves_none_of_them() {
    let opts = [
        ReadOptions::default(),
        ReadOptions::default().keeping_refused_as_surfaces(),
    ];
    for inside in [true, false] {
        let mut f = box_and_tetrahedron(inside);
        f.shells.reverse();
        let ex = scx_p21::parse(&f.text()).unwrap().exchange;
        for opts in &opts {
            let plan = scx_step::read(&ex, opts).unwrap();
            for wait in 0..100 {
                let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
                let made = std::thread::scope(|s| {
                    s.spawn(|| {
                        std::thread::sleep(std::time::Duration::from_micros(20 * wait));
                        stop.set();
                    });
                    let mut scratch = Scratch::default();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    build_bodies(&ex, &plan.bodies[0], opts, &mut cx)
                });
                match &made.bodies[..] {
                    [(_, Err(why))] => {
                        let refused = inside && !opts.surfaces_of_refused && non_manifold(why);
                        assert!(matches!(why, BuildError::Cancelled) || refused, "{why:?}");
                    }
                    [(_, Ok(b))] => assert!(inside && b.surfaces.is_some()),
                    both => {
                        assert!(!inside && both.len() == 2, "{both:?}");
                        assert!(both.iter().all(|(_, b)| b.is_ok()), "{both:?}");
                    }
                }
            }
        }
    }
}

/// Sets `stop` when the build says `at`, and counts how often it did.
struct StopAt<'a> {
    at: &'static str,
    stop: &'a Stop,
    said: std::sync::atomic::AtomicUsize,
}

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase(self.at) {
            self.said.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            self.stop.set();
        }
    }
}

/// The three shells are built, and the stop comes when the box and its hollow are made one body, or
/// when the budget has not told that hollow and their faces are asked for instead. The third shell, a
/// finished solid, does not come in alone: the model is one body, cancelled, and no warning says that
/// it came apart.
#[test]
fn a_stop_while_tied_shells_are_made_one_body_leaves_nothing() {
    let tied = "nested.tied";
    let untold = "nested.untold";
    // the grants on which the search for the hollow ends early, as in the test above
    let short: Vec<u64> = (1700..2200).step_by(4).collect();
    for (at, grants) in [(tied, &[1_000_000][..]), (untold, &short[..])] {
        for surfaces in [false, true] {
            let mut opts = ReadOptions::default();
            if surfaces {
                opts = opts.keeping_refused_as_surfaces();
            }
            let mut f = tied_by_a_third();
            for reversed in [false, true] {
                let ex = scx_p21::parse(&f.text()).unwrap().exchange;
                let plan = scx_step::read(&ex, &opts).unwrap();
                let mut stopped = 0;
                for &grant in grants {
                    let settings = Settings::new().with_budget(grant);
                    for way in 0..3 {
                        let (doc, stop) = (Document::default(), Stop::new());
                        let trace = StopAt {
                            at,
                            stop: &stop,
                            said: 0.into(),
                        };
                        let mut scratch = Scratch::default();
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
                        let (cancelled, warnings) = if way == 0 {
                            let made = build_bodies(&ex, &plan.bodies[0], &opts, &mut cx);
                            let one = matches!(&made.bodies[..], [(_, Err(BuildError::Cancelled))]);
                            (one, made.warnings)
                        } else {
                            let imp = if way == 1 {
                                import(&ex, &opts, &mut cx)
                            } else {
                                import_with_executor(&ex, &opts, &mut cx, &Backwards)
                            }
                            .unwrap();
                            let why = imp.unbuilt.iter().map(|u| &u.why).collect::<Vec<_>>();
                            let one =
                                imp.built.is_empty() && matches!(why[..], [BuildError::Cancelled]);
                            (one, imp.read.report.warnings)
                        };
                        if trace.said.into_inner() == 0 {
                            continue;
                        }
                        stopped += 1;
                        let at = format!("{at}, {grant}, {surfaces}, {reversed}, {way}");
                        assert!(cancelled, "{at}");
                        let split = warnings.iter().any(|w| {
                            matches!(
                                w,
                                ImportWarning::ClosedShellsApart { .. }
                                    | ImportWarning::ShellLeftOut { .. }
                            )
                        });
                        assert!(!split, "{at}: {warnings:?}");
                    }
                }
                assert!(stopped >= 3, "{at}, {surfaces}, {reversed}");
                f.shells.reverse();
            }
        }
    }
}
