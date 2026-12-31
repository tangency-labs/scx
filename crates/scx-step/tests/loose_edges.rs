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

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_step::{
    Blocked, BuildError, Built, GapKind, Import, Note, ReadOptions, SolidOrSheet, import,
};

type P = [f64; 3];

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    run_in(Proofs::Prove, f)
}

fn run_in<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, stop) = (Document::default(), Stop::new());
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

    /// `kind`, a ball or a cone, about the upright through `c`, `sizes` its radius and half angle.
    fn round(&mut self, kind: &str, c: P, sizes: &[f64]) -> usize {
        let axes = self.axes(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sizes: Vec<String> = sizes.iter().map(|x| format!("{x:?}")).collect();
        self.add(format!("{kind}('',#{axes},{})", sizes.join(",")))
    }

    /// The level flat patch over the square from the origin to `side` at height `z`, as a spline.
    fn patch(&mut self, side: f64, z: f64) -> usize {
        let at = [[0.0, 0.0], [0.0, side], [side, 0.0], [side, side]];
        let [a, b, c, d] = at.map(|[x, y]| self.triple("CARTESIAN_POINT", [x, y, z]));
        self.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{a},#{b}),(#{c},#{d})),.UNSPECIFIED.,.F.,.F.,.F.,\
             (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)"
        ))
    }

    /// The round of radius `r` about the upright through `c`, `high` tall, as a cubic spline, a piece
    /// a quarter turn, from the angle `start` over `sweep`: not exact, and it ends where the sweep does.
    fn cubic(&mut self, [x, y]: [f64; 2], r: f64, high: f64, [start, sweep]: [f64; 2]) -> usize {
        use scx_num::fmath::{cos, sin, tan};
        let pieces = (sweep / (PI / 2.0)).ceil().max(1.0);
        let step = sweep / pieces;
        let pull = r * 4.0 / 3.0 * tan(step / 4.0);
        let on = |k: f64, along: f64| {
            let (s, c) = (sin(start + k * step), cos(start + k * step));
            [x + r * c - along * s, y + r * s + along * c]
        };
        let mut poles = vec![on(0.0, 0.0)];
        let (mut k, mut inner, mut knots) = (0.0, String::new(), "0.".to_owned());
        while k < pieces {
            poles.extend([on(k, pull), on(k + 1.0, -pull), on(k + 1.0, 0.0)]);
            k += 1.0;
            knots += &format!(",{k:?}");
            inner += if k < pieces { ",3" } else { ",4" };
        }
        let rows: Vec<String> = poles
            .iter()
            .map(|&[x, y]| {
                let [a, b] = [0.0, high].map(|z| self.triple("CARTESIAN_POINT", [x, y, z]));
                format!("(#{a},#{b})")
            })
            .collect();
        self.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4{inner}),(2,2),\
             ({knots}),(0.,1.),.UNSPECIFIED.)",
            rows.join(",")
        ))
    }

    /// The arc of the circle of radius `r` about `c` from `a` to `b`, about the axis `z`.
    fn arc(&mut self, [a, c, b]: [P; 3], r: f64, z: P) -> usize {
        let [v, w] = [a, b].map(|p| self.vertex(p));
        let axes = self.axes(c, z, [0, 1, 2].map(|k| (a[k] - c[k]) / r));
        let c = self.add(format!("CIRCLE('',#{axes},{r:?})"));
        self.add(format!("EDGE_CURVE('',#{v},#{w},#{c},.T.)"))
    }

    /// A face on the upright round `surface` between the circles `low` and `high`, whose vertices
    /// are `ends`, with its seam between them; `out` where it looks away from its axis.
    fn barrel(
        &mut self,
        surface: usize,
        [low, high]: [usize; 2],
        [from, to]: [P; 2],
        out: bool,
    ) -> usize {
        let uses = vec![
            self.used(low, out),
            self.line(from, to),
            self.used(high, !out),
            self.line(to, from),
        ];
        self.face(surface, out, vec![uses])
    }

    /// A face on `surface`, looking up or down, within the circle `outer` and round `hole`.
    fn level(&mut self, surface: usize, up: bool, outer: usize, hole: Option<usize>) -> usize {
        let mut loops = vec![vec![self.used(outer, up)]];
        if let Some(h) = hole {
            loops.push(vec![self.used(h, !up)]);
        }
        self.face(surface, true, loops)
    }

    /// A face on `surface`, its normal the surface's where `same`.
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

    /// The faces of the box from the origin to `high`: bottom, top, then the sides. The planes of
    /// the sides at `high[0]` and `high[1]` stand `off` past their edges. `holes` are more loops of the bottom and
    /// the top.
    fn boxed(&mut self, high: P, off: [f64; 2], holes: [Vec<Vec<usize>>; 2]) -> Vec<usize> {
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
            if let Some(a) = [1, 2].iter().position(|&side| side == k) {
                o[a] += off[a];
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
        let proved = read_in(Proofs::Prove, &text);
        let sampled = read_in(Proofs::Sample, &text);
        let gist = |i: &Import| {
            let built = i.built.iter().map(|b| (b.kind, wide(b)));
            (built.collect::<Vec<_>>(), i.unbuilt.len())
        };
        assert_eq!(gist(&proved), gist(&sampled));
        proved
    }
}

fn read_in(proofs: Proofs, text: &str) -> Import {
    let ex = scx_p21::parse(text).unwrap().exchange;
    run_in(proofs, |cx| import(&ex, &ReadOptions::default(), cx)).unwrap()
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
    rod_of([5.0, 10.0], off)
}

/// [`rod`], of radius `r` and height `h`.
fn rod_of([r, h]: [f64; 2], off: f64) -> (Import, [u64; 2]) {
    let mut f = File::default();
    let rims = [f.circle([0.0; 3], r), f.circle([0.0, 0.0, h], r)];
    let seam = [[r, 0.0, 0.0], [r, 0.0, h]];
    let uses = vec![
        f.used(rims[0], true),
        f.line(seam[0], seam[1]),
        f.used(rims[1], false),
        f.line(seam[1], seam[0]),
    ];
    let wall = f.cylinder([0.0; 3], r + off);
    let mut faces = vec![f.face(wall, true, vec![uses])];
    for (rim, z, up) in [(rims[0], 0.0, false), (rims[1], h + off, true)] {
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

/// A rod of radius 1 and 40 long, its limit 0.80. A wall 0.4 inside its rims is on a radius of 0.6 and
/// kept, as one 0.79 outside them is. One 0.79 inside them is on a radius of 0.21: farther off than
/// that, it says nothing of the rod any more.
#[test]
fn a_wall_farther_off_its_rims_than_its_own_radius_is_refused() {
    for off in [-0.4, 0.79] {
        let (imp, rims) = rod_of([1.0, 40.0], off);
        let named: Vec<u64> = wide(solid(&imp)).iter().map(|n| n.0).collect();
        assert_eq!(named, rims, "{off}");
    }
    let (gap, blocked) = refused(&rod_of([1.0, 40.0], -0.79).0);
    assert!((0.79 - 1e-9..0.79 + 1e-5).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// A plate 20 x 20 with a side `off` its four edges: 0.3 thick, two of them are shorter than a gap
/// of 0.4 and would vanish in it; 1 thick they are not, and it is a solid.
#[test]
fn an_edge_no_longer_than_the_gap_refuses_the_body() {
    for (thick, built) in [(1.0, true), (0.3, false)] {
        let mut f = File::default();
        let faces = f.boxed([20.0, 20.0, thick], [0.4, 0.0], [vec![], vec![]]);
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
        let mut faces = f.boxed(
            [20.0, 20.0, 10.0],
            [0.4, 0.0],
            [vec![vec![low]], vec![vec![high]]],
        );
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
    let mut faces = f.boxed([300.0, 300.0, 20.0], [0.0; 2], [vec![], vec![vec![hole]]]);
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
    let mut faces = f.boxed([10.0; 3], [0.1, 0.0], [vec![], vec![]]);
    faces.remove(1);
    let (gap, blocked) = refused(&f.read(&faces, false));
    assert!((0.1 - 1e-9..0.1 + 1e-5).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// A box 20 x 20 x 10 with two sides next to each other 0.1 and 0.3 off all their edges: the edge
/// between them is off both, and its warning names the larger gap.
#[test]
fn a_box_with_two_sides_off_is_a_solid() {
    let mut f = File::default();
    let faces = f.boxed([20.0, 20.0, 10.0], [0.1, 0.3], [vec![], vec![]]);
    let imp = f.read(&faces, true);
    let b = solid(&imp);
    let mut gaps: Vec<f64> = wide(b).iter().map(|n| n.1).collect();
    gaps.sort_by(f64::total_cmp);
    assert_eq!(gaps.len(), 7);
    for (g, off) in gaps.iter().zip([0.1, 0.1, 0.1, 0.3, 0.3, 0.3, 0.3]) {
        assert!((off - 1e-9..off + 1e-5).contains(g), "{gaps:?}");
    }
    let v = vol(&b.body);
    assert!(
        (4000.0 - 1e-6..20.1 * 20.3 * 10.0 + 1e-6).contains(&v),
        "{v}"
    );
}

/// A block 30 x 20 x 10 with one long edge rounded by 5 and its top 0.05 off its edges, more than a
/// thousandth of the size: the round runs into the top smoothly, so no angle tells where they meet,
/// but it bends away from it, and the block is a solid, whether the top is a plane or a flat spline.
#[test]
fn a_round_that_runs_smoothly_into_a_plane_off_it_is_kept() {
    for spline in [false, true] {
        a_rounded_block_is_kept(spline);
    }
}

fn a_rounded_block_is_kept(spline: bool) {
    let mut f = File::default();
    let end = |x: f64| [[x, 0.0, 5.0], [x, 5.0, 5.0], [x, 5.0, 10.0]];
    let away = [-1.0, 0.0, 0.0];
    let arcs = [0.0, 30.0].map(|x| f.arc(end(x), 5.0, away));
    let at = |x: f64| {
        [
            [x, 0.0, 0.0],
            [x, 20.0, 0.0],
            [x, 20.0, 10.0],
            [x, 5.0, 10.0],
            [x, 0.0, 5.0],
        ]
    };
    let (l, h) = (at(0.0), at(30.0));
    let mut faces = Vec::new();
    for (k, x, z) in [(0, l, away), (1, h, [1.0, 0.0, 0.0])] {
        let plane = f.plane(x[0], z);
        let round = f.used(arcs[k], k == 0);
        let uses = if k == 0 {
            vec![
                f.line(x[0], x[4]),
                round,
                f.line(x[3], x[2]),
                f.line(x[2], x[1]),
                f.line(x[1], x[0]),
            ]
        } else {
            vec![
                f.line(x[0], x[1]),
                f.line(x[1], x[2]),
                f.line(x[2], x[3]),
                round,
                f.line(x[4], x[0]),
            ]
        };
        faces.push(f.face(plane, true, vec![uses]));
    }
    let flats = [
        ([0.0; 3], [0.0, 0.0, -1.0], [l[0], l[1], h[1], h[0]]),
        (l[1], [0.0, 1.0, 0.0], [l[1], l[2], h[2], h[1]]),
        ([0.0, 0.0, 10.05], [0.0, 0.0, 1.0], [l[3], h[3], h[2], l[2]]),
        ([0.0; 3], [0.0, -1.0, 0.0], [l[0], h[0], h[4], l[4]]),
    ];
    for (o, z, p) in flats {
        let plane = if spline && o[2] > 0.0 {
            f.patch(30.0, o[2])
        } else {
            f.plane(o, z)
        };
        let uses = (0..4).map(|k| f.line(p[k], p[(k + 1) % 4])).collect();
        faces.push(f.face(plane, true, vec![uses]));
    }
    let axes = f.axes([0.0, 5.0, 5.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let round = f.add(format!("CYLINDRICAL_SURFACE('',#{axes},5.)"));
    let uses = vec![
        f.line(l[4], h[4]),
        f.used(arcs[1], true),
        f.line(h[3], l[3]),
        f.used(arcs[0], false),
    ];
    faces.push(f.face(round, true, vec![uses]));
    let imp = f.read(&faces, true);
    let b = solid(&imp);
    assert_eq!(wide(b).len(), 4);
    let least = 30.0 * (200.0 - 25.0 + 25.0 * PI / 4.0);
    let v = vol(&b.body);
    assert!(
        (least - 1e-6..least + 30.0 * 20.0 * 0.05).contains(&v),
        "{v} {least}"
    );
}

/// The floor of a pocket 5.5 under a domed face: a drum 300 wide whose top is a ball of 1000. The
/// floor's plane meets the ball 66 mm from the rim.
#[test]
fn a_floor_under_a_dome_is_not_joined_to_it() {
    let mut f = File::default();
    let high = |r: f64| (1e6 - r * r).sqrt();
    let c = 20.0 - high(150.0);
    let rims = [(150.0, 0.0), (150.0, 20.0), (50.0, c + high(50.0))];
    let [low, top, rim] = rims.map(|(r, z)| f.circle([0.0, 0.0, z], r));
    let ground = f.plane([0.0; 3], [0.0, 0.0, -1.0]);
    let wall = f.cylinder([0.0; 3], 150.0);
    let dome = f.round("SPHERICAL_SURFACE", [0.0, 0.0, c], &[1000.0]);
    let floor = f.plane([0.0, 0.0, rims[2].1 - 5.5], [0.0, 0.0, 1.0]);
    let ends = [[150.0, 0.0, 0.0], [150.0, 0.0, 20.0]];
    let faces = [
        f.level(ground, false, low, None),
        f.barrel(wall, [low, top], ends, true),
        f.level(dome, true, top, Some(rim)),
        f.level(floor, true, rim, None),
    ];
    let (gap, blocked) = refused(&f.read(&faces, true));
    assert!((5.5 - 1e-9..5.5 + 1e-5).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// The block with a pocket above, its top and the floor written as flat splines, which never meet.
#[test]
fn a_floor_under_a_spline_is_not_joined_to_it() {
    let mut f = File::default();
    let rim = f.circle([150.0, 150.0, 20.0], 50.0);
    let hole = f.used(rim, false);
    let mut faces = f.boxed([300.0, 300.0, 20.0], [0.0; 2], [vec![], vec![vec![hole]]]);
    let round = [
        [0.0, 0.0, 20.0],
        [300.0, 0.0, 20.0],
        [300.0, 300.0, 20.0],
        [0.0, 300.0, 20.0],
    ];
    let (roof, floor) = (f.patch(300.0, 20.0), f.patch(300.0, 14.5));
    let outer = (0..4)
        .map(|k| f.line(round[k], round[(k + 1) % 4]))
        .collect();
    faces[1] = f.face(roof, true, vec![outer, vec![hole]]);
    faces.push(f.level(floor, true, rim, None));
    let (gap, blocked) = refused(&f.read(&faces, true));
    assert!((5.5 - 1e-9..5.5 + 1e-5).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// A bore of 50 through half a drum and a cone of 1 degree, 55 wide where it starts, through the
/// rest, the step between them left out: the two walls run beside each other and are not joined.
#[test]
fn two_bores_without_the_step_between_them_are_not_joined() {
    let mut f = File::default();
    let angle: f64 = PI / 180.0;
    let wide = 55.0 + 10.0 * scx_num::fmath::tan(angle);
    let rims = [
        (150.0, 0.0),
        (150.0, 20.0),
        (50.0, 0.0),
        (50.0, 10.0),
        (wide, 20.0),
    ];
    let [low, top, start, step, end] = rims.map(|(r, z)| f.circle([0.0, 0.0, z], r));
    let on = |k: usize| [rims[k].0, 0.0, rims[k].1];
    let ground = f.plane([0.0; 3], [0.0, 0.0, -1.0]);
    let roof = f.plane([0.0, 0.0, 20.0], [0.0, 0.0, 1.0]);
    let wall = f.cylinder([0.0; 3], 150.0);
    let bore = f.cylinder([0.0; 3], 50.0);
    let cone = f.round("CONICAL_SURFACE", [0.0, 0.0, 10.0], &[55.0, angle]);
    let faces = [
        f.level(ground, false, low, Some(start)),
        f.level(roof, true, top, Some(end)),
        f.barrel(wall, [low, top], [on(0), on(1)], true),
        f.barrel(bore, [start, step], [on(2), on(3)], false),
        f.barrel(cone, [step, end], [on(3), on(4)], false),
    ];
    let (gap, blocked) = refused(&f.read(&faces, true));
    assert!((4.99..5.01).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// A rod with a ring 0.1 wide round the foot of a thinner one, its wall 0.2 off its rims: the
/// ring's circles are long, but it would vanish in the gap, and the body is refused.
#[test]
fn a_ring_thinner_than_the_gap_refuses_the_body() {
    let mut f = File::default();
    let rims = [(5.0, 0.0), (5.0, 10.0), (4.9, 10.0), (4.9, 20.0)];
    let [low, high, foot, top] = rims.map(|(r, z)| f.circle([0.0, 0.0, z], r));
    let on = |k: usize| [rims[k].0, 0.0, rims[k].1];
    let ground = f.plane([0.0; 3], [0.0, 0.0, -1.0]);
    let ring = f.plane([0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    let roof = f.plane([0.0, 0.0, 20.0], [0.0, 0.0, 1.0]);
    let wall = f.cylinder([0.0; 3], 5.2);
    let thin = f.cylinder([0.0; 3], 4.9);
    let faces = [
        f.level(ground, false, low, None),
        f.barrel(wall, [low, high], [on(0), on(1)], true),
        f.level(ring, true, high, Some(foot)),
        f.barrel(thin, [foot, top], [on(2), on(3)], true),
        f.level(roof, true, top, None),
    ];
    let (gap, _) = refused(&f.read(&faces, true));
    assert!((0.2 - 1e-9..0.2 + 1e-5).contains(&gap), "{gap}");
}

/// An upright bar 200 thick and 300 long with a flat pocket in its side, 40 wide, its floor 5.5 below
/// the long edges of the outline and its wall left out: floor and bar cross 18 mm beyond
/// those edges.
#[test]
fn a_flat_floor_in_a_round_side_is_not_joined_to_it() {
    let mut f = File::default();
    let x = -(1e4f64 - 400.0).sqrt();
    let p = [
        [x, 20.0, 100.0],
        [x, -20.0, 100.0],
        [x, -20.0, 200.0],
        [x, 20.0, 200.0],
    ];
    let up = [0.0, 0.0, 1.0];
    let below = f.arc([p[0], [0.0, 0.0, 100.0], p[1]], 100.0, up);
    let above = f.arc([p[3], [0.0, 0.0, 200.0], p[2]], 100.0, up);
    let rims = [0.0, 300.0].map(|z| f.circle([0.0, 0.0, z], 100.0));
    let seam = [0.0, 300.0].map(|z| [100.0, 0.0, z]);
    let bar = f.cylinder([0.0; 3], 100.0);
    let round = vec![
        f.used(rims[0], true),
        f.line(seam[0], seam[1]),
        f.used(rims[1], false),
        f.line(seam[1], seam[0]),
    ];
    let hole = vec![
        f.used(below, false),
        f.line(p[0], p[3]),
        f.used(above, true),
        f.line(p[2], p[1]),
    ];
    let inside = vec![
        f.used(below, true),
        f.line(p[1], p[2]),
        f.used(above, false),
        f.line(p[3], p[0]),
    ];
    let ground = f.plane([0.0; 3], [0.0, 0.0, -1.0]);
    let roof = f.plane([0.0, 0.0, 300.0], up);
    let floor = f.plane([x + 5.5, 0.0, 0.0], [-1.0, 0.0, 0.0]);
    let faces = [
        f.face(bar, true, vec![round, hole]),
        f.level(ground, false, rims[0], None),
        f.level(roof, true, rims[1], None),
        f.face(floor, true, vec![inside]),
    ];
    let (gap, blocked) = refused(&f.read(&faces, true));
    assert!((5.5 - 1e-9..8.24).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// Two halves of balls of one radius, one shifted sideways by 0.1: they bend alike and leave a step
/// round most of their edge.
#[test]
fn two_halves_of_shifted_balls_are_not_joined() {
    let mut f = File::default();
    let rim = f.circle([0.0; 3], 5.0);
    let halves = [0.0, 0.1].map(|x| f.round("SPHERICAL_SURFACE", [x, 0.0, 0.0], &[5.0]));
    let faces = [
        f.level(halves[0], false, rim, None),
        f.level(halves[1], true, rim, None),
    ];
    let (gap, blocked) = refused(&f.read(&faces, true));
    assert!((0.099..0.1001).contains(&gap), "{gap}");
    assert_eq!(blocked, None);
}

/// A rod of radius 2 and 200 long about z, its upper half on the cylinder of 2 and its lower half on
/// `lower` of the file, the two flat steps between the halves left out; its faces in the file's
/// order or the other way round.
fn half_rods(lower: impl Fn(&mut File) -> usize, backwards: bool) -> Import {
    let mut f = File::default();
    let up = [0.0, 0.0, 1.0];
    let ends = [0.0, 200.0].map(|z| ([2.0, 0.0, z], [0.0, 0.0, z], [-2.0, 0.0, z]));
    let above = ends.map(|(a, c, b)| f.arc([a, c, b], 2.0, up));
    let below = ends.map(|(a, c, b)| f.arc([b, c, a], 2.0, up));
    let mut faces = Vec::new();
    for (k, z) in [(0, -1.0), (1, 1.0)] {
        let plane = f.plane(ends[k].1, [0.0, 0.0, z]);
        let arcs = if k == 0 {
            [below[k], above[k]]
        } else {
            [above[k], below[k]]
        };
        let uses = arcs.map(|a| f.used(a, k == 1)).to_vec();
        faces.push(f.face(plane, true, vec![uses]));
    }
    let (right, left) = ((ends[0].0, ends[1].0), (ends[0].2, ends[1].2));
    let walls = [f.cylinder([0.0; 3], 2.0), lower(&mut f)];
    for (arcs, wall, from, to) in [
        (above, walls[0], right, left),
        (below, walls[1], left, right),
    ] {
        let uses = vec![
            f.used(arcs[0], true),
            f.line(to.0, to.1),
            f.used(arcs[1], false),
            f.line(from.1, from.0),
        ];
        faces.push(f.face(wall, true, vec![uses]));
    }
    if backwards {
        faces.reverse();
    }
    f.read(&faces, true)
}

/// Two round walls one clear inside the other have no joint, and the step between them is not a gap: about one
/// axis, 1 apart all the way round, or about axes apart, where they come within 0.05 of each other at one
/// side and are 0.26 apart at the edges, or run into one another's direction at one edge and are 0.05
/// apart there. Each step is well within a fiftieth of the size (4.0).
#[test]
fn a_rod_of_two_radii_without_its_steps_is_not_joined() {
    let cases = [
        ([0.0, 0.0], 1.0),
        ([0.0, 0.0], 1.75),
        ([0.0, 0.125], 1.75),
        ([0.0, 0.2], 1.75),
        ([0.0, -0.2], 1.75),
        ([0.0, 0.235], 1.75),
        ([0.2, 0.0], 1.75),
        ([-0.2, 0.0], 1.75),
        // The outer one below: its wall lies outside the edges.
        ([0.0, 0.2], 2.25),
        ([0.2, 0.0], 2.25),
    ];
    // Each lower wall as a cylinder, as a spline that ends at the edges, and as one that goes an eighth
    // of a turn past each.
    let past = [None, Some(0.0), Some(PI / 4.0)];
    let every = cases.iter().flat_map(|&c| past.map(|p| (c, p)));
    for (([x, y], r), past) in every {
        for backwards in [false, true] {
            let wall = |f: &mut File| match past {
                None => f.cylinder([x, y, 0.0], r),
                Some(p) => f.cubic([x, y], r, 200.0, [PI - p, PI + 2.0 * p]),
            };
            let imp = half_rods(wall, backwards);
            // One that ends beside an edge, not under it, may be refused for that alone.
            let past_patch = |u: &scx_step::Unbuilt| matches!(u.why, BuildError::PastPatch { .. });
            if past == Some(0.0) && (x != 0.0 || y < 0.0) && imp.unbuilt.iter().any(past_patch) {
                assert!(imp.built.is_empty());
                continue;
            }
            let (gap, blocked) = refused(&imp);
            // The farther of the two straight edges, at (2, 0) and (-2, 0).
            let far = [2.0, -2.0].map(|e: f64| (((e - x) * (e - x) + y * y).sqrt() - r).abs());
            let far = far[0].max(far[1]);
            assert!(
                gap < far + 1e-3 && gap > 0.04,
                "{x} {y} {r} {past:?}: {gap} {far}"
            );
            assert_eq!(blocked, None, "{x} {y} {r} {past:?}");
        }
    }
}

/// About axes 0.5 apart the rounds of 2 and 1.75 do meet, 1.25 from the edges, and the rod is a solid:
/// with the lower one a cylinder or a spline that reaches the joint. A spline that ends at the edges
/// has no point there and is refused.
#[test]
fn two_round_walls_that_meet_are_joined_only_where_both_reach_the_joint() {
    let mut volumes = Vec::new();
    for past in [None, Some(PI / 4.0), Some(0.0)] {
        for backwards in [false, true] {
            let wall = |f: &mut File| match past {
                None => f.cylinder([0.0, 0.5, 0.0], 1.75),
                Some(p) => f.cubic([0.0, 0.5], 1.75, 200.0, [PI - p, PI + 2.0 * p]),
            };
            let imp = half_rods(wall, backwards);
            if past == Some(0.0) {
                assert_eq!(refused(&imp).1, None);
            } else {
                volumes.push(vol(&solid(&imp).body));
            }
        }
    }
    let first = volumes[0];
    assert!(
        volumes.iter().all(|v| (v - first).abs() < 1e-3 * first),
        "{volumes:?}"
    );
}

/// A half rod of 2 whose flat side is written past the whole round of 1.9 that carries its wall: the
/// plane is square to the wall at the edges, and still they never meet.
#[test]
fn a_flat_side_past_the_whole_round_is_not_joined_to_it() {
    let cases = [(-0.3, true), (1.95, false), (-1.95, false)];
    let every = cases.iter().flat_map(|&c| [false, true].map(|s| (c, s)));
    for ((y, built), spline) in every {
        for backwards in [false, true] {
            let mut f = File::default();
            let ends = [0.0, 200.0].map(|z| ([2.0, 0.0, z], [0.0, 0.0, z], [-2.0, 0.0, z]));
            let arcs = ends.map(|(a, c, b)| f.arc([a, c, b], 2.0, [0.0, 0.0, 1.0]));
            let mut faces = Vec::new();
            for (k, z) in [(0, -1.0), (1, 1.0)] {
                let plane = f.plane(ends[k].1, [0.0, 0.0, z]);
                let (a, _, b) = ends[k];
                let uses = if k == 0 {
                    vec![f.line(a, b), f.used(arcs[k], false)]
                } else {
                    vec![f.used(arcs[k], true), f.line(b, a)]
                };
                faces.push(f.face(plane, true, vec![uses]));
            }
            let (right, left) = ((ends[0].0, ends[1].0), (ends[0].2, ends[1].2));
            let wall = if spline {
                f.cubic([0.0; 2], 1.9, 200.0, [-PI / 4.0, 1.5 * PI])
            } else {
                f.cylinder([0.0; 3], 1.9)
            };
            let flat = f.plane([0.0, y, 0.0], [0.0, -1.0, 0.0]);
            let round = vec![
                f.used(arcs[0], true),
                f.line(left.0, left.1),
                f.used(arcs[1], false),
                f.line(right.1, right.0),
            ];
            let side = vec![
                f.line(left.0, right.0),
                f.line(right.0, right.1),
                f.line(right.1, left.1),
                f.line(left.1, left.0),
            ];
            faces.push(f.face(wall, true, vec![round]));
            faces.push(f.face(flat, true, vec![side]));
            if backwards {
                faces.reverse();
            }
            let imp = f.read(&faces, true);
            if built {
                // The flat side's four edges; the wall's 0.1 off its arcs is within a thousandth.
                assert_eq!(wide(solid(&imp)).len(), 4, "{y}");
            } else {
                let (gap, blocked) = refused(&imp);
                assert!((1.95 - 1e-9..1.95 + 1e-5).contains(&gap), "{y}: {gap}");
                assert_eq!(blocked, None, "{y}");
            }
        }
    }
}

/// A rod with a ball end, the wall 0.15 outside the ball's widest circle: a tube round a ball it never
/// touches. The wall runs into the ball smoothly, but only a plane may stand off a round so.
#[test]
fn a_tube_round_a_ball_it_never_touches_is_not_joined_to_it() {
    for (r, built) in [(4.85, true), (5.15, false)] {
        let mut f = File::default();
        let [low, high] = [0.0, 100.0].map(|z| f.circle([0.0, 0.0, z], 5.0));
        let ground = f.plane([0.0; 3], [0.0, 0.0, -1.0]);
        let wall = f.cylinder([0.0; 3], r);
        let ball = f.round("SPHERICAL_SURFACE", [0.0, 0.0, 100.0], &[5.0]);
        let ends = [[5.0, 0.0, 0.0], [5.0, 0.0, 100.0]];
        let faces = [
            f.level(ground, false, low, None),
            f.barrel(wall, [low, high], ends, true),
            f.level(ball, true, high, None),
        ];
        let imp = f.read(&faces, true);
        if built {
            assert_eq!(wide(solid(&imp)).len(), 2);
        } else {
            let (gap, blocked) = refused(&imp);
            assert!((0.15 - 1e-9..0.15 + 1e-5).contains(&gap), "{gap}");
            assert_eq!(blocked, None);
        }
    }
}

/// Two sides of a box each 0.5 off the edge between them, less than a fiftieth of its size (0.6): their
/// planes meet 0.71 from it, within what two square walls at the limit need, and the box is a solid.
#[test]
fn two_walls_that_meet_farther_off_than_each_lies_are_kept() {
    let mut f = File::default();
    let faces = f.boxed([20.0, 20.0, 10.0], [0.5, 0.5], [vec![], vec![]]);
    let imp = f.read(&faces, true);
    assert!(!wide(solid(&imp)).is_empty());
}

/// A rod read with a gap and written comes back with the same gap, edge by edge, and the same
/// volume.
#[test]
fn a_solid_with_a_wide_gap_is_written_and_read_again() {
    use scx_step::write::{Body, WriteOptions, write_bodies};
    let (imp, _) = rod(0.2);
    let b = solid(&imp);
    let written = run(|cx| {
        write_bodies(
            "rod",
            &[Body::new("rod", &b.body)],
            &WriteOptions::default(),
            cx,
        )
        .unwrap()
    });
    let again = read_in(Proofs::Prove, &written.into_parts().0.text);
    let c = solid(&again);
    let gaps = |b: &Built| wide(b).iter().map(|n| n.1).collect::<Vec<_>>();
    assert_eq!(gaps(c), gaps(b));
    let (v, w) = (vol(&b.body), vol(&c.body));
    assert!((v - w).abs() < 1e-9 * v, "{v} {w}");
}
