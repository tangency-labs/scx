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
    Blocked, BuildError, Built, GapKind, Import, Note, Numbering, OldFace, ReadOptions,
    SolidOrSheet, Unresolved, build_body, import, read,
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

    /// Writes the face `face` on `surface` instead, or the edge `face` on that curve, its sense as it
    /// was where `same`.
    fn put_on(&mut self, face: usize, surface: usize, same: bool) {
        let e = &mut self.data[face - 100];
        let (head, tail) = e.rsplit_once(",#").unwrap();
        let sense = tail.split_once(',').unwrap().1;
        let sense = if same { sense } else { ".F.)" };
        *e = format!("{head},#{surface},{sense}");
    }

    /// The flat patch of [`Self::patch`] as replicas of each other, each `scales` times as large as
    /// the one it is made from, the outermost first. The innermost is written in two halves, and
    /// they stand `apart` in its own units.
    fn split_patch(&mut self, side: f64, z: f64, scales: &[f64], apart: f64) -> usize {
        let long = side / scales.iter().product::<f64>();
        let half = 0.5 * long;
        let rows = [0.0, half, half + apart, long].map(|x| {
            let [a, b] = [0.0, long].map(|y| self.triple("CARTESIAN_POINT", [x, y, 0.0]));
            format!("(#{a},#{b})")
        });
        let mut s = self.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,\
             (2,2,2),(2,2),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.)",
            rows.join(",")
        ));
        for (k, scale) in scales.iter().enumerate().rev() {
            let up = if k == 0 { z } else { 0.0 };
            s = self.replica(s, [0.0, 0.0, up], *scale);
        }
        s
    }

    /// `surface` made `scale` times as large about the origin, and moved by `by`.
    fn replica(&mut self, surface: usize, by: P, scale: f64) -> usize {
        let o = self.triple("CARTESIAN_POINT", by);
        let map = self.add(format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#{o},{scale:?},$)"
        ));
        self.add(format!("SURFACE_REPLICA('',#{surface},#{map})"))
    }

    /// `surface` trimmed `times` over, each time to the same square.
    fn trimmed(&mut self, surface: usize, times: usize) -> usize {
        (0..times).fold(surface, |s, _| {
            self.add(format!(
                "RECTANGULAR_TRIMMED_SURFACE('',#{s},-99.,99.,-99.,99.,.T.,.T.)"
            ))
        })
    }

    fn text(&self, faces: &[usize], solid: bool) -> String {
        let mut own = Self {
            data: self.data.clone(),
            ..Self::default()
        };
        own.written(faces, solid)
    }

    fn written(&mut self, faces: &[usize], solid: bool) -> String {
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
        text
    }

    fn read(&mut self, faces: &[usize], solid: bool) -> Import {
        let text = self.written(faces, solid);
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
fn rod_of(sizes: [f64; 2], off: f64) -> (Import, [u64; 2]) {
    let (mut f, faces, rims) = rod_faces(sizes, [0.0, off]);
    (f.read(&faces, true), rims)
}

/// The faces of [`rod_of`]: its wall, floor and top, the floor `offs[0]` below its rim, the wall and the
/// top `offs[1]` past theirs. With them the file and the rims.
fn rod_faces([r, h]: [f64; 2], [low, off]: [f64; 2]) -> (File, Vec<usize>, [u64; 2]) {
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
    for (rim, z, up) in [(rims[0], -low, false), (rims[1], h + off, true)] {
        let plane = f.plane([0.0, 0.0, z], [0.0, 0.0, if up { 1.0 } else { -1.0 }]);
        let rim = f.used(rim, up);
        faces.push(f.face(plane, true, vec![vec![rim]]));
    }
    (f, faces, rims.map(|r| r as u64))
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
    // 0.8.0 kept all faces but the top.
    let old = old_numbers(&f.text(&faces, true), &faces);
    assert_eq!(old, [0, 1, 2, 3, 6, 4, 5].map(Some), "{spline}");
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

/// The options under which 0.8.0 gave a refused body as a sheet of its faces.
fn app() -> ReadOptions {
    ReadOptions::default()
        .healing()
        .closing_gaps()
        .keeping_refused_as_surfaces()
}

/// The one body of the file `text`, built under `opts` on a grant of `limit`, and what it took.
fn built_on(
    text: &str,
    opts: &ReadOptions,
    proofs: Proofs,
    limit: u64,
) -> (Result<Built, BuildError>, u64) {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let bodies = read(&ex, opts).unwrap().bodies;
    let settings = Settings::new().with_proofs(proofs).with_budget(limit);
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = build_body(&ex, &bodies[0], opts, &mut cx);
    (made, scratch.charged())
}

/// The number of each of the file's `faces` in `b`, by their order there.
fn numbers(b: &Built, faces: &[usize]) -> Vec<Option<usize>> {
    let of: Vec<_> = b.body.faces().zip(b.face_numbers()).collect();
    let id = |entity: usize| b.faces.iter().find(|f| f.0 == entity as u64).map(|f| f.1);
    (faces.iter())
        .map(|&f| Some(of.iter().find(|(face, _)| Some(face.id()) == id(f))?.1))
        .collect()
}

/// How many numbers 0.8.0 gave the faces of `b`: the first that names none.
fn sheet_of_0_8(b: &Built) -> usize {
    let none = Some(OldFace::None);
    (0..).find(|&n| b.face_of_0_8(n) == none).unwrap()
}

/// Reads the file by the numbers of 0.8.0 under every set of options and both proof modes, and gives
/// the number of each of `faces`. The body is the one read by the file's numbers, each number that
/// 0.8.0 used names its own face, and the others none.
fn old_numbers(text: &str, faces: &[usize]) -> Vec<Option<usize>> {
    let mut all = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in [
            ReadOptions::default(),
            ReadOptions::default().closing_gaps(),
            ReadOptions::default().keeping_refused_as_surfaces(),
            app(),
        ] {
            let Ok(b) = built_on(text, &opts, proofs, u64::MAX).0 else {
                panic!("not built");
            };
            assert_eq!(b.face_of_0_8(0), None);
            let old = opts.numbering_by(Numbering::V0_8);
            let o = built_on(text, &old, proofs, u64::MAX).0.unwrap();
            let shape = |b: &Built| format!("{:?} {:?} {:?}", b.body, b.notes, b.findings);
            assert_eq!(shape(&b), shape(&o));
            let given = numbers(&o, faces);
            let sheet = sheet_of_0_8(&o);
            for (&n, &f) in given.iter().zip(faces) {
                let Some(n) = n else { continue };
                let id = o.faces.iter().find(|x| x.0 == f as u64).unwrap().1;
                // A number given to a face 0.8.0 did not have is none of its.
                let of = if n < sheet {
                    OldFace::Face(id)
                } else {
                    OldFace::None
                };
                assert_eq!(o.face_of_0_8(n), Some(of));
            }
            let past = o.face_numbers().into_iter().max().unwrap() + 1;
            assert_eq!(o.face_of_0_8(past), Some(OldFace::None));
            all.push(given);
        }
    }
    assert!(all.iter().all(|n| *n == all[0]), "{all:?}");
    all.remove(0)
}

/// `faces` in the order `order`.
fn ordered(faces: &[usize], order: &[usize]) -> Vec<usize> {
    order.iter().map(|&k| faces[k]).collect()
}

/// 0.8.0 read a solid with a wide gap as a sheet of the faces that lie on their edges, and numbered
/// those. They keep these numbers in the solid it is now, in whatever order the file lists the
/// faces, and the faces it has more come after them.
#[test]
fn the_faces_0_8_kept_beside_a_wide_gap_keep_their_numbers() {
    let off = 0.13;
    // The wall and the top lie off the rims.
    let (f, faces, _) = rod_faces([4.0, 9.0], [0.0, off]);
    for (order, want) in [
        ([0, 1, 2], [1, 0, 2]),
        ([1, 0, 2], [0, 1, 2]),
        ([2, 0, 1], [1, 2, 0]),
    ] {
        let faces = ordered(&faces, &order);
        let got = old_numbers(&f.text(&faces, true), &faces);
        assert_eq!(got, want.map(Some), "{order:?}");
    }
    // One side of the box lies off, the fourth face there is: those before it stay as they are.
    let mut f = File::default();
    let faces = f.boxed([23.0, 17.0, 11.0], [off, 0.0], [vec![], vec![]]);
    for (order, want) in [
        ([0, 1, 2, 3, 4, 5], [0, 1, 2, 5, 3, 4]),
        ([3, 0, 1, 2, 4, 5], [5, 0, 1, 2, 3, 4]),
        ([5, 4, 2, 1, 0, 3], [0, 1, 2, 3, 4, 5]),
    ] {
        let faces = ordered(&faces, &order);
        let got = old_numbers(&f.text(&faces, true), &faces);
        assert_eq!(got, want.map(Some), "{order:?}");
    }
    // By the file's numbers nothing moves.
    let made = built_on(&f.text(&faces, true), &app(), Proofs::Prove, u64::MAX).0;
    let want = [0, 1, 2, 3, 4, 5].map(Some);
    assert_eq!(numbers(&made.unwrap(), &faces), want);
}

/// Bodies 0.8.0 read as they are now: a solid without a gap, and one it sewed, each face written with
/// edges of its own. Their numbers are the places, and nothing is built again to find them.
#[test]
fn a_body_0_8_read_whole_keeps_its_numbers() {
    let high = [23.0, 17.0, 11.0];
    let mut f = File::default();
    let whole = f.boxed(high, [0.0; 2], [vec![], vec![]]);
    let want = [0, 1, 2, 3, 4, 5].map(Some);
    let text = f.text(&whole, true);
    assert_eq!(old_numbers(&text, &whole), want);
    let took = |opts: ReadOptions| built_on(&text, &opts, Proofs::Prove, u64::MAX).1;
    // A unit for each face, to see that it is none of polygons.
    let old = app().numbering_by(Numbering::V0_8);
    assert_eq!(took(old), took(app()) + 6);

    // One face of each of six boxes, which share no edge.
    let mut f = File::default();
    let mut loose = Vec::new();
    for k in 0..6 {
        f.vertices.clear();
        f.edges.clear();
        loose.push(f.boxed(high, [0.0; 2], [vec![], vec![]])[k]);
    }
    let made = built_on(&f.text(&loose, true), &old, Proofs::Prove, u64::MAX).0;
    let b = made.unwrap();
    assert_eq!(b.kind, SolidOrSheet::Solid);
    assert!(b.stitch.is_some());
    assert_eq!(numbers(&b, &loose), want);
}

/// Where every face lies off its edges, 0.8.0 gave no body at all, and no number of it is known: none
/// names a face, with the reason, and none of the faces has a number that could be one of 0.8.0's.
#[test]
fn no_number_names_a_face_of_a_body_0_8_refused() {
    let (f, faces, _) = rod_faces([4.0, 9.0], [0.13; 2]);
    let old = app().numbering_by(Numbering::V0_8);
    let made = built_on(&f.text(&faces, true), &old, Proofs::Prove, u64::MAX).0;
    let b = made.unwrap();
    assert_eq!(b.kind, SolidOrSheet::Solid);
    for n in 0..4 {
        let OldFace::Unresolved(Unresolved::Refused(why)) = b.face_of_0_8(n).unwrap() else {
            panic!("{n}: {:?}", b.face_of_0_8(n));
        };
        assert!(matches!(*why, BuildError::GapPastBody { .. }), "{why}");
    }
    let first = 1 << 30;
    assert_eq!(b.face_numbers(), [first, first + 1, first + 2]);
}

/// A roof on a scaled replica of a patch in two halves. 0.8.0 took the accuracy as the same number in
/// the patch's own units, where the halves stand too far apart, and gave the sheet without the roof. In the
/// solid it is now the other faces keep their numbers, also where another wall lies off its edges, and so
/// they do on nested replicas and in any order of the list.
#[test]
fn the_faces_0_8_kept_beside_a_scaled_replica_keep_their_numbers() {
    let natural = [0, 1, 2, 3, 4, 5];
    let back = [5, 4, 3, 2, 1, 0];
    for scales in [&[0.01][..], &[0.1, 0.1], &[0.02, 0.5]] {
        for (off, order, want) in [
            (0.0, natural, [0, 5, 1, 2, 3, 4]),
            (0.0, back, [0, 1, 2, 3, 5, 4]),
            (0.13, natural, [0, 4, 1, 5, 2, 3]),
            (0.13, back, [0, 1, 4, 2, 5, 3]),
        ] {
            let mut f = File::default();
            let faces = f.boxed([23.0, 17.0, 11.0], [off, 0.0], [vec![], vec![]]);
            let roof = f.split_patch(30.0, 11.0, scales, 1e-4);
            f.put_on(faces[1], roof, true);
            let faces = ordered(&faces, &order);
            let got = old_numbers(&f.text(&faces, true), &faces);
            assert_eq!(got, want.map(Some), "{scales:?} {off} {order:?}");
        }
    }
    // With the scale undone, or none, both read the same.
    for scales in [&[1.0][..], &[0.25, 4.0]] {
        let mut f = File::default();
        let faces = f.boxed([23.0, 17.0, 11.0], [0.0; 2], [vec![], vec![]]);
        let roof = f.split_patch(30.0, 11.0, scales, 1e-6);
        f.put_on(faces[1], roof, true);
        let got = old_numbers(&f.text(&faces, true), &faces);
        assert_eq!(got, natural.map(Some), "{scales:?}");
    }
}

/// The other way round: on a replica 100 times as large 0.8.0 joined halves that stand 0.0005 apart in
/// the part, and gave the solid. Now the roof is left out of a sheet: its number names none, and the
/// faces after it keep theirs.
#[test]
fn a_face_0_8_read_on_a_larger_replica_leaves_its_number_unused() {
    let mut f = File::default();
    let faces = f.boxed([23.0, 17.0, 11.0], [0.0; 2], [vec![], vec![]]);
    let roof = f.split_patch(30.0, 11.0, &[100.0], 5e-6);
    f.put_on(faces[1], roof, true);
    let text = f.text(&faces, true);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in [app(), ReadOptions::default().keeping_refused_as_surfaces()] {
            let opts = opts.numbering_by(Numbering::V0_8);
            let b = built_on(&text, &opts, proofs, u64::MAX).0.unwrap();
            assert_eq!(b.kind, SolidOrSheet::Sheet);
            let want = [Some(0), None, Some(2), Some(3), Some(4), Some(5)];
            assert_eq!(numbers(&b, &faces), want);
            let gone = OldFace::Unresolved(Unresolved::LeftOut);
            assert_eq!(b.face_of_0_8(1), Some(gone));
            assert_eq!(b.face_of_0_8(6), Some(OldFace::None));
        }
    }
}

/// A wall on a surface nested deeper than the reader goes. 0.8.0 read it where the wall it shares the
/// surface with came first, and not where it came last, so no number is known: neither of the sheet the
/// box is now, nor of a solid that has such a surface beside one of its curves alone.
#[test]
fn numbers_beside_a_surface_nested_too_deep_are_not_known() {
    let mut f = File::default();
    let faces = f.boxed([23.0, 17.0, 11.0], [0.0; 2], [vec![], vec![]]);
    let near = f.plane([0.0; 3], [-1.0, 0.0, 0.0]);
    let near = f.trimmed(near, 8);
    let far = f.trimmed(near, 6);
    let far = f.replica(far, [23.0, 0.0, 0.0], 1.0);
    f.put_on(faces[5], near, true);
    let back = [5, 4, 3, 2, 1, 0].map(|k| faces[k]);
    let mut beside = File {
        data: f.data.clone(),
        ..File::default()
    };
    f.put_on(faces[3], far, false);
    let edge = beside
        .data
        .iter()
        .position(|e| e.starts_with("EDGE_CURVE"))
        .unwrap();
    let line = beside.data[edge].rsplit_once(",#").unwrap().1;
    let line = line.split_once(',').unwrap().0.to_owned();
    let curve = beside.add(format!("SURFACE_CURVE('',#{line},(#{far}),.CURVE_3D.)"));
    beside.put_on(edge + 100, curve, true);
    for (file, kind, count) in [
        (&f, SolidOrSheet::Sheet, 5),
        (&beside, SolidOrSheet::Solid, 6),
    ] {
        for faces in [&faces[..], &back] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let opts = app().numbering_by(Numbering::V0_8);
                let made = built_on(&file.text(faces, true), &opts, proofs, u64::MAX).0;
                let b = made.unwrap();
                assert_eq!((b.kind, b.body.faces().len()), (kind, count));
                let deep = OldFace::Unresolved(Unresolved::TooDeep);
                for n in 0..7 {
                    assert_eq!(b.face_of_0_8(n), Some(deep.clone()));
                }
                let first = 1 << 30;
                let all: Vec<usize> = (first..first + count).collect();
                assert_eq!(b.face_numbers(), all);
                assert_eq!(b.face_of_0_8(first), Some(OldFace::None));
            }
        }
    }
}

/// Whatever the grant, the body is the one read by the file's numbers on that grant, and each number
/// names the face of the file it names on any other grant, or none because the work ran out. For the
/// solid, more than what is enough is enough.
#[test]
fn a_short_grant_leaves_old_numbers_unresolved_never_wrong() {
    let (f, faces, _) = rod_faces([4.0, 9.0], [0.0, 0.13]);
    let text = f.text(&faces, true);
    let (file, old) = (app(), app().numbering_by(Numbering::V0_8));
    let on = |opts: &ReadOptions, limit| built_on(&text, opts, Proofs::Prove, limit);
    // The floor was the only face of the sheet.
    let floor = faces[1] as u64;
    let named = |b: &Built, n: usize| match b.face_of_0_8(n).unwrap() {
        OldFace::Face(id) => Ok(b.faces.iter().find(|f| f.1 == id).unwrap().0),
        other => Err(other),
    };
    let took = on(&old, u64::MAX).1;
    let is_known = |limit| {
        let made = on(&old, limit).0;
        made.is_ok_and(|b| b.kind == SolidOrSheet::Solid && named(&b, 0).is_ok())
    };
    // The least grant the numbers are known on, and one less.
    let (mut no, mut yes) = (0, took);
    assert!(is_known(yes));
    while yes - no > 1 {
        let mid = no + (yes - no) / 2;
        if is_known(mid) {
            yes = mid;
        } else {
            no = mid;
        }
    }
    let mut limits: Vec<u64> = (0..=60).map(|k| took * k / 60).chain([no, yes]).collect();
    limits.sort_unstable();
    let mut known = 0;
    for limit in limits {
        let Ok(b) = on(&old, limit).0 else {
            assert_eq!(known, 0, "{limit}");
            continue;
        };
        assert!(on(&file, limit).0.is_ok(), "{limit}");
        if b.kind == SolidOrSheet::Sheet {
            // The solid ran out of work, and so does the one by the rules of 0.8.0.
            assert_eq!(known, 0, "{limit}");
            for n in 0..2 {
                let got = named(&b, n);
                let ran_out =
                    OldFace::Unresolved(Unresolved::OutOfBudget(scx_num::budget::Exhausted {
                        limit,
                    }));
                assert!(
                    got == Err(ran_out)
                        || n == 0 && got == Ok(floor)
                        || n > 0 && got == Err(OldFace::None),
                    "{limit} {n}: {got:?}"
                );
            }
        } else if limit >= yes {
            known += 1;
            assert_eq!(named(&b, 0), Ok(floor), "{limit}");
            assert_eq!(named(&b, 1), Err(OldFace::None), "{limit}");
            assert_eq!(numbers(&b, &faces), [1, 0, 2].map(Some), "{limit}");
        } else {
            for n in 0..4 {
                let ran_out = Unresolved::OutOfBudget(scx_num::budget::Exhausted { limit });
                assert_eq!(named(&b, n), Err(OldFace::Unresolved(ran_out)), "{limit}");
            }
            assert!(b.face_numbers().iter().all(|&n| n >= 1 << 30));
        }
    }
    assert!(known > 0);
}

/// A tool of radius 1 or 1.5 by 1.25, its middle on the wall of radius `r` at `deg` and height 5: a
/// ball, or a rod or a box 4 long along the wall's normal.
fn tool_at(tool: &str, deg: f64, r: f64, cx: &mut Cx<'_>) -> Brep {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    let mm = Length::from_mm;
    // exact at the quarters
    let (s, c) = match deg {
        0.0 => (0.0, 1.0),
        90.0 => (1.0, 0.0),
        180.0 => (0.0, -1.0),
        _ => scx_num::fmath::sin_cos(deg.to_radians()),
    };
    let (at, out) = (Point3::new(r * c, r * s, 5.0), Vec3::new(c, s, 0.0));
    let across = Frame::new(at - out * 2.0, out, Vec3::Z).unwrap();
    match tool {
        "ball" => {
            let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            scx_make::sphere(&f, mm(1.0), cx).unwrap().body
        }
        "rod" => {
            let made = scx_make::cylinder(&across, mm(1.0), mm(4.0), cx);
            made.unwrap().body
        }
        _ => {
            let size = [mm(1.5), mm(1.25), mm(4.0)];
            scx_make::block(&across, size, cx).unwrap().body
        }
    }
}

/// What cutting `tool` from `body` takes, and what joining it adds.
fn changes(proofs: Proofs, body: &Brep, tool: (&str, f64), r: f64) -> [f64; 2] {
    use scx_boolean::{BooleanOp, boolean};
    let own = vol(body);
    [BooleanOp::Subtract, BooleanOp::Union].map(|op| {
        let made = run_in(proofs, |cx| {
            let t = tool_at(tool.0, tool.1, r, cx);
            boolean(body, &t, op, cx).map(|o| o.body)
        });
        let made = made.unwrap_or_else(|e| panic!("{tool:?} {op:?} {proofs:?}: {e}"));
        (vol(&made) - own).abs()
    })
}

/// `body`'s cuts and joins at `places` are those of the made rod or cone, `near` apart at most.
fn as_made(name: &str, body: &Brep, made: &Brep, (r, near): (f64, f64), places: &[(&str, f64)]) {
    for &tool in places {
        let want = changes(Proofs::Sample, made, tool, r);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = changes(proofs, body, tool, r);
            for (g, w) in got.iter().zip(want) {
                assert!(
                    (g - w).abs() < near,
                    "{name} {tool:?} {proofs:?}: {g} for {w}"
                );
            }
        }
    }
}

/// A rod or a cone made with its rims on its wall, the wall and top of [`walled`].
fn made(kind: &str, off: f64) -> Brep {
    use scx_num::units::Length;
    let f = scx_num::frame::Frame::WORLD;
    let mm = Length::from_mm;
    let (low, high) = (mm(5.0 + off), mm(10.0 + off));
    run(|cx| {
        if kind == "cone" {
            let top = mm(6.0 + 1.1 * off);
            scx_make::cone(&f, [low, top], high, cx).unwrap().body
        } else {
            scx_make::cylinder(&f, low, high, cx).unwrap().body
        }
    })
}

/// A ball of radius 1 about a point of the drawn wall halfway up, cut from a rod and joined to it, is
/// as on the rod made at the wall's size, whatever the gap at the rims: at the seam, a quarter and a
/// half turn from it, and between (PF13126). The gap was read all over the wall, and the seam's line
/// lay beside it.
#[test]
fn a_ball_on_the_wall_of_a_loose_rod_is_as_on_the_made_one() {
    let places = [0.0, 90.0, 180.0, 233.13].map(|d| ("ball", d));
    for off in [0.001, 0.005, 0.01, 0.02, 0.05, 0.2] {
        let (imp, _) = rod(off);
        let b = solid(&imp);
        as_made(
            &format!("{off}"),
            &b.body,
            &made("rod", off),
            (5.0, 1e-6),
            &places,
        );
    }
    // the figures at 0.005, of the ball and the cylinder alone
    let [cut, joined] = changes(Proofs::Prove, &rod(0.005).0.built[0].body, places[1], 5.0);
    assert!((cut - 2.031_521).abs() < 1e-6 && (joined - 2.157_269).abs() < 1e-6);
    assert!((cut + joined - 4.0 / 3.0 * PI).abs() < 1e-6);
}

/// The gap at a round wall's rims is the rims': each use of one is bound in closed form, some last digits
/// past its edge's own record and not a 64th of the zone, and is proved to be as far off as the edge, so
/// no gap is read over the whole wall.
#[test]
fn a_loose_wall_is_as_accurate_as_its_surface() {
    for (kind, seam) in [
        ("cylinder", 0.0),
        ("turned", 35.13),
        ("cone", 90.0),
        ("halves", 0.0),
    ] {
        for off in [0.001, 0.005, 0.02, 0.2] {
            let imp = walled(kind, seam, off);
            for f in solid(&imp).body.faces() {
                assert_eq!(f.accuracy(), None, "{kind} {off}: {}", f.id());
                for u in f.uses() {
                    let [held, bound] = [u.edge().accuracy(), u.bound()]
                        .map(|r| r.map_or(0.0, |r| r.acc.length().mm()));
                    assert!(bound <= held + 1e-9, "{kind} {off}: {bound} past {held}");
                }
            }
        }
    }
}

/// So are a rod and a box through the wall, on walls whose parameters start away from the seam, on a
/// cone, on a cubic spline of the rod (itself 0.0014 off the round) and on a rod of two halves.
#[test]
fn a_tool_on_any_loose_wall_is_as_on_the_made_one() {
    for (kind, seam, off) in [
        ("turned", 35.13, 0.02),
        ("cone", 0.0, 0.2),
        ("cone", 35.13, 0.2),
        ("cone", 35.13, 0.02),
        ("spline", 0.0, 0.005),
        ("spline", 35.13, 0.02),
        ("halves", 0.0, 0.005),
        ("halves", 90.0, 0.02),
    ] {
        let imp = walled(kind, seam, off);
        let b = solid(&imp);
        let r = if kind == "cone" { 5.5 } else { 5.0 };
        let near = if kind == "spline" { 0.02 } else { 1e-6 };
        let places = [
            ("ball", seam),
            ("ball", 90.0),
            ("ball", 180.0),
            ("rod", seam),
            ("box", 90.0),
        ];
        let name = format!("{kind} {seam} {off}");
        as_made(&name, &b.body, &made(kind, off), (r, near), &places);
    }
}

/// A rod with a slot through its lower rim takes the ball as the made one does: the pieces of the rim
/// are measured anew, each a hair otherwise than the rim was.
#[test]
fn a_ball_on_a_loose_rod_already_cut_is_as_on_the_made_one() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    let off = 0.005;
    let [read, made] = [rod(off).0.built.remove(0).body, made("rod", off)].map(|body| {
        run(|cx| {
            let at = Frame::new(Point3::new(0.0, 0.3, -1.0), Vec3::Z, Vec3::X).unwrap();
            let size = [40.0, 1.0, 2.5].map(Length::from_mm);
            let slot = scx_make::block(&at, size, cx).unwrap().body;
            boolean(&body, &slot, BooleanOp::Subtract, cx).unwrap().body
        })
    });
    let places = [0.0, 90.0, 180.0].map(|d| ("ball", d));
    as_made("slotted", &read, &made, (5.0, 1e-6), &places);
}

/// A rod or a cone whose wall and top lie `off` past its rims, its seam at `seam` degrees.
fn walled(kind: &str, seam: f64, off: f64) -> Import {
    let (s, c) = scx_num::fmath::sin_cos(seam.to_radians());
    let mut f = File::default();
    let up = [0.0, 0.0, 1.0];
    let radii = [5.0, if kind == "cone" { 6.0 } else { 5.0 }];
    let at = |k: usize, by: f64| [by * radii[k] * c, by * radii[k] * s, 10.0 * k as f64];
    let mid = |k: usize| [0.0, 0.0, 10.0 * k as f64];
    let x = if kind == "turned" {
        [0.6, 0.8, 0.0]
    } else {
        [c, s, 0.0]
    };
    let axes = f.axes([0.0; 3], up, x);
    let wall = match kind {
        "cone" => f.add(format!(
            "CONICAL_SURFACE('',#{axes},{:?},{:?})",
            5.0 + off,
            scx_num::fmath::atan(0.1)
        )),
        "spline" => f.cubic([0.0; 2], 5.0 + off, 10.0, [seam.to_radians(), 2.0 * PI]),
        _ => f.add(format!("CYLINDRICAL_SURFACE('',#{axes},{:?})", 5.0 + off)),
    };
    let planes =
        [([0.0; 3], -1.0), ([0.0, 0.0, 10.0 + off], 1.0)].map(|(o, z)| f.plane(o, [0.0, 0.0, z]));
    let mut faces = Vec::new();
    if kind == "halves" {
        let near = [0, 1].map(|k| f.arc([at(k, 1.0), mid(k), at(k, -1.0)], 5.0, up));
        let far = [0, 1].map(|k| f.arc([at(k, -1.0), mid(k), at(k, 1.0)], 5.0, up));
        for (arcs, from, to) in [(near, 1.0, -1.0), (far, -1.0, 1.0)] {
            let uses = vec![
                f.used(arcs[0], true),
                f.line(at(0, to), at(1, to)),
                f.used(arcs[1], false),
                f.line(at(1, from), at(0, from)),
            ];
            faces.push(f.face(wall, true, vec![uses]));
        }
        for k in [0, 1] {
            let arcs = if k == 1 {
                [near[k], far[k]]
            } else {
                [far[k], near[k]]
            };
            let uses = arcs.map(|a| f.used(a, k == 1)).to_vec();
            faces.push(f.face(planes[k], true, vec![uses]));
        }
    } else {
        let rims = [0, 1].map(|k| {
            let v = f.vertex(at(k, 1.0));
            let axes = f.axes(mid(k), up, [c, s, 0.0]);
            let c = f.add(format!("CIRCLE('',#{axes},{:?})", radii[k]));
            f.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
        });
        faces.push(f.barrel(wall, rims, [at(0, 1.0), at(1, 1.0)], true));
        for k in [0, 1] {
            let uses = vec![f.used(rims[k], k == 1)];
            faces.push(f.face(planes[k], true, vec![uses]));
        }
    }
    f.read(&faces, true)
}
