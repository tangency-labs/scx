// Written for solidcorex. Apache-2.0.
//! Solids whose edges lie off their faces by up to a fiftieth of the body's size (#3236): each comes
//! in as a solid with the gap recorded on its edge and a warning that names it. Where the gap would
//! hide a face or an edge, join faces that do not meet, or run into something else, and in a sheet,
//! the body is refused by name.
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
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_step::{
    Blocked, BuildError, Built, GapKind, Import, Note, ReadOptions, SolidOrSheet, import,
};

type P = [f64; 3];

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A file in the making: its entities, and the vertices and straight edges already in it.
#[derive(Default)]
struct File {
    data: Vec<String>,
    vertices: BTreeMap<[i64; 3], usize>,
    edges: BTreeMap<([i64; 3], [i64; 3]), usize>,
}

fn key(p: P) -> [i64; 3] {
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

    fn triple(&mut self, kind: &str, p: P) -> usize {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    fn axes(&mut self, o: P, z: P, x: P) -> usize {
        let o = self.triple("CARTESIAN_POINT", o);
        let [z, x] = [z, x].map(|d| self.triple("DIRECTION", d));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    fn vertex(&mut self, p: P) -> usize {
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
    fn line(&mut self, a: P, b: P) -> usize {
        let forward = key(a) < key(b);
        let (from, to) = if forward { (a, b) } else { (b, a) };
        let name = (key(from), key(to));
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

    /// The circle of radius `r` about the upright through `c`, counter-clockwise from above.
    fn circle(&mut self, c: P, r: f64) -> usize {
        let v = self.vertex([c[0] + r, c[1], c[2]]);
        let axes = self.axes(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let c = self.add(format!("CIRCLE('',#{axes},{r:?})"));
        self.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
    }

    fn plane(&mut self, o: P, z: P) -> usize {
        let x = if z[0] == 0.0 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let axes = self.axes(o, z, x);
        self.add(format!("PLANE('',#{axes})"))
    }

    fn cylinder(&mut self, c: P, r: f64) -> usize {
        let axes = self.axes(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        self.add(format!("CYLINDRICAL_SURFACE('',#{axes},{r:?})"))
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

    /// The faces of the box from the origin to `high`: bottom, top, then the sides. The plane of
    /// the side at `high[0]` stands `off` past its edges. `holes` are more loops of the bottom and
    /// the top.
    fn boxed(&mut self, high: P, off: f64, holes: [Vec<Vec<usize>>; 2]) -> Vec<usize> {
        let [x, y, z] = high;
        let round = [[0.0, 0.0], [x, 0.0], [x, y], [0.0, y]];
        let at = |k: usize, z: f64| [round[k % 4][0], round[k % 4][1], z];
        let [low_holes, high_holes] = holes;
        let mut faces = Vec::new();
        let floor = self.plane([0.0; 3], [0.0, 0.0, -1.0]);
        let mut low: Vec<_> = (0..4)
            .map(|k| self.line(at(k + 1, 0.0), at(k, 0.0)))
            .collect();
        low.reverse();
        let mut loops = vec![low];
        loops.extend(low_holes);
        faces.push(self.face(floor, true, loops));
        let roof = self.plane([0.0, 0.0, z], [0.0, 0.0, 1.0]);
        let mut loops = vec![(0..4).map(|k| self.line(at(k, z), at(k + 1, z))).collect()];
        loops.extend(high_holes);
        faces.push(self.face(roof, true, loops));
        let out = [
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
        ];
        for (k, n) in out.into_iter().enumerate() {
            let mut o = at(k, 0.0);
            if k == 1 {
                o[0] += off;
            }
            let side = self.plane(o, n);
            let uses = vec![
                self.line(at(k, 0.0), at(k + 1, 0.0)),
                self.line(at(k + 1, 0.0), at(k + 1, z)),
                self.line(at(k + 1, z), at(k, z)),
                self.line(at(k, z), at(k, 0.0)),
            ];
            faces.push(self.face(side, true, vec![uses]));
        }
        faces
    }

    fn read(&mut self, faces: &[usize], solid: bool) -> Import {
        let (body, holder) = if solid {
            let s = self.add(format!("CLOSED_SHELL('',{})", list(faces)));
            (
                self.add(format!("MANIFOLD_SOLID_BREP('',#{s})")),
                "ADVANCED_BREP_SHAPE_REPRESENTATION",
            )
        } else {
            let s = self.add(format!("OPEN_SHELL('',{})", list(faces)));
            (
                self.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{s}))")),
                "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
            )
        };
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
        text += &format!("#6={holder}('',(#{body}),#5);\n");
        for (k, e) in self.data.iter().enumerate() {
            text += &format!("#{}={e};\n", k + 100);
        }
        text += "ENDSEC;\nEND-ISO-10303-21;\n";
        let ex = scx_p21::parse(&text).unwrap().exchange;
        run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap()
    }
}

fn vol(body: &Brep) -> f64 {
    run(|cx| {
        let accuracy = RelAccuracy::new(1e-9).unwrap();
        let mut budget = cx.budget();
        volume(body, accuracy, cx.scratch, &mut budget, cx.stop).unwrap()
    })
    .value
}

/// The one body of `imp`, a solid whose check at import is clean.
fn solid(imp: &Import) -> &Built {
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let [b] = &imp.built[..] else {
        panic!("{} bodies", imp.built.len());
    };
    assert_eq!(b.kind, SolidOrSheet::Solid);
    assert!(b.findings.list.is_empty(), "{:?}", b.findings);
    assert!(b.findings.undecided.is_empty(), "{:?}", b.findings);
    b
}

/// The edges a warning names, in order, each with its gap, which is the edge's raise too.
fn wide(b: &Built) -> Vec<(u64, f64)> {
    let mut named: Vec<(u64, f64)> = b
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::WideGap { edge, gap, .. } => Some((*edge, *gap)),
            _ => None,
        })
        .collect();
    named.sort_by_key(|n| n.0);
    for &(edge, gap) in &named {
        let raised = |r: &&scx_step::Raise| r.entity == edge && r.gap == GapKind::EdgeToFace;
        let raise = b.raised.iter().find(raised).unwrap();
        assert_eq!(raise.after, gap);
    }
    named
}

/// The gap a body is refused for, and what it is blocked by.
fn refused(imp: &Import) -> (f64, Option<Blocked>) {
    assert!(imp.built.iter().all(|b| b.kind == SolidOrSheet::Sheet));
    let [u] = &imp.unbuilt[..] else {
        let of = imp.built.iter().find_map(|b| b.surfaces.as_ref());
        panic!("{:?} {of:?}", imp.unbuilt);
    };
    match &u.why {
        BuildError::GapPastBody { gap, blocked, .. } => (*gap, *blocked),
        why => panic!("{why}"),
    }
}

/// A rod of radius 5 and height 10 whose wall and top lie `off` past its rims.
fn rod(off: f64) -> (Import, [u64; 2]) {
    let mut f = File::default();
    let rims = [f.circle([0.0; 3], 5.0), f.circle([0.0, 0.0, 10.0], 5.0)];
    let seam = [[5.0, 0.0, 0.0], [5.0, 0.0, 10.0]];
    let uses = vec![
        f.used(rims[0], true),
        f.line(seam[0], seam[1]),
        f.used(rims[1], false),
        f.line(seam[1], seam[0]),
    ];
    let wall = f.cylinder([0.0; 3], 5.0 + off);
    let mut faces = vec![f.face(wall, true, vec![uses])];
    for (rim, z, up) in [(rims[0], 0.0, false), (rims[1], 10.0 + off, true)] {
        let plane = f.plane([0.0, 0.0, z], [0.0, 0.0, if up { 1.0 } else { -1.0 }]);
        let rim = f.used(rim, up);
        faces.push(f.face(plane, true, vec![vec![rim]]));
    }
    (f.read(&faces, true), rims.map(|r| r as u64))
}

/// The rod is 10 sqrt(3) across, so a gap up to 0.346 is kept. Its volume is between the rod's at
/// its rims and the one its wall and its top bound.
#[test]
fn a_rod_whose_wall_and_top_lie_off_its_rims_is_a_solid() {
    for off in [0.02, 0.2, 0.34] {
        let (imp, rims) = rod(off);
        let b = solid(&imp);
        let named = wide(b);
        assert_eq!(named.iter().map(|n| n.0).collect::<Vec<_>>(), rims);
        for (_, gap) in named {
            assert!((off - 1e-9..off + 1e-5).contains(&gap), "{off}: {gap}");
        }
        let v = vol(&b.body);
        let far = PI * (5.0 + off) * (5.0 + off) * (10.0 + off);
        assert!((PI * 250.0..far + 1e-6).contains(&v), "{off}: {v}");
    }
}

#[test]
fn a_rod_farther_off_its_rims_is_refused() {
    for off in [0.35, 1.5] {
        let (gap, blocked) = refused(&rod(off).0);
        assert!((off - 1e-9..off + 1e-5).contains(&gap), "{off}: {gap}");
        assert_eq!(blocked, None);
    }
}

/// A plate 20 x 20 with a side `off` its four edges: 0.3 thick, two of them are shorter than a gap
/// of 0.4 and would vanish in it; 1 thick they are not, and it is a solid.
#[test]
fn an_edge_no_longer_than_the_gap_refuses_the_body() {
    for (thick, built) in [(1.0, true), (0.3, false)] {
        let mut f = File::default();
        let faces = f.boxed([20.0, 20.0, thick], 0.4, [vec![], vec![]]);
        let imp = f.read(&faces, true);
        if built {
            let b = solid(&imp);
            assert_eq!(wide(b).len(), 4);
            let v = vol(&b.body);
            assert!((400.0 - 1e-6..408.0 + 1e-6).contains(&v), "{v}");
        } else {
            assert_eq!(refused(&imp).1, None);
        }
    }
}

/// A hole of radius 2 through a block, the block's side 0.4 off its edges: with 3 between the hole
/// and those edges it is a solid; with 0.3 the edges, as wide as their gap, run into the hole's rims.
#[test]
fn a_gap_that_runs_into_a_hole_refuses_the_body() {
    for (between, built) in [(3.0, true), (0.3, false)] {
        let mut f = File::default();
        let c = |z: f64| [20.0 - 2.0 - between, 10.0, z];
        let rims = [f.circle(c(0.0), 2.0), f.circle(c(10.0), 2.0)];
        let low = f.used(rims[0], true);
        let high = f.used(rims[1], false);
        let mut faces = f.boxed([20.0, 20.0, 10.0], 0.4, [vec![vec![low]], vec![vec![high]]]);
        let ends = [0.0, 10.0].map(|z| [20.0 - between, 10.0, z]);
        // the wall faces into the hole: the rod's loop the other way round
        let uses = vec![
            f.line(ends[0], ends[1]),
            f.used(rims[1], true),
            f.line(ends[1], ends[0]),
            f.used(rims[0], false),
        ];
        let wall = f.cylinder(c(0.0), 2.0);
        faces.push(f.face(wall, false, vec![uses]));
        let imp = f.read(&faces, true);
        if built {
            let b = solid(&imp);
            assert_eq!(wide(b).len(), 4);
            let v = vol(&b.body) + PI * 40.0;
            assert!((4000.0 - 1e-6..4080.0 + 1e-6).contains(&v), "{v}");
        } else {
            let (gap, blocked) = refused(&imp);
            assert!((0.4 - 1e-9..0.4 + 1e-5).contains(&gap), "{gap}");
            assert!(
                matches!(blocked, Some(Blocked::RunsInto { .. })),
                "{blocked:?}"
            );
        }
    }
}

/// A block 300 x 300 x 20 with a round pocket 5.5 deep whose wall is left out: the floor's one edge
/// is the rim above it. 5.5 is within a fiftieth of the block's size (8.5) and past the deepest wall
/// built again, but the floor and the top are parallel and meet nowhere.
#[test]
fn a_floor_and_the_face_above_it_are_not_joined() {
    let mut f = File::default();
    let c = [150.0, 150.0, 20.0];
    let rim = f.circle(c, 50.0);
    let hole = f.used(rim, false);
    let mut faces = f.boxed([300.0, 300.0, 20.0], 0.0, [vec![], vec![vec![hole]]]);
    let floor = f.plane([150.0, 150.0, 14.5], [0.0, 0.0, 1.0]);
    let inside = f.used(rim, true);
    faces.push(f.face(floor, true, vec![vec![inside]]));
    let (gap, blocked) = refused(&f.read(&faces, true));
    assert!((5.5 - 1e-9..5.5 + 1e-5).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// A sheet keeps its limit of a thousandth: the box above without its top.
#[test]
fn a_sheet_is_refused_as_before() {
    let mut f = File::default();
    let mut faces = f.boxed([10.0; 3], 0.1, [vec![], vec![]]);
    faces.remove(1);
    let (gap, blocked) = refused(&f.read(&faces, false));
    assert!((0.1 - 1e-9..0.1 + 1e-5).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}
