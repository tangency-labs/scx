// Written for solidcorex. Apache-2.0.
//! A face with more than ten thousand bounds is read, as solidcore reads it since #41387 (row
//! `PF11818`): a sieve's sheet comes in whole, is written and comes back.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

/// Holes across the sheet, and along it.
const HOLES: [usize; 2] = [137, 73];

/// A file being written.
#[derive(Default)]
struct Text {
    data: String,
    last: usize,
}

impl Text {
    fn add(&mut self, entity: &str) -> String {
        self.last += 1;
        writeln!(self.data, "#{}={entity};", self.last).unwrap();
        format!("#{}", self.last)
    }

    fn vertex(&mut self, [x, y]: [f64; 2]) -> String {
        let p = self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},0.))"));
        self.add(&format!("VERTEX_POINT('',{p})"))
    }

    fn axes(&mut self, [x, y]: [f64; 2]) -> String {
        let p = self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},0.))"));
        self.add(&format!("AXIS2_PLACEMENT_3D('',{p},$,$)"))
    }

    /// The bound `kind` of the edges `edges`, each run its own way or, for a hole, against it.
    fn bound(&mut self, kind: &str, edges: &[String], way: char) -> String {
        let uses: Vec<String> = edges
            .iter()
            .map(|e| self.add(&format!("ORIENTED_EDGE('',*,*,{e},.{way}.)")))
            .collect();
        let l = self.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        self.add(&format!("{kind}('',{l},.T.)"))
    }
}

/// The sheet of cells of 2 by 2 mm, a hole of radius 0.5 in the middle of each.
fn sieve() -> String {
    let mut t = Text::default();
    let [w, h] = HOLES.map(|n| 2.0 * n as f64);
    let corners = [[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]];
    let v = corners.map(|p| t.vertex(p));
    let rim: Vec<String> = (0..4)
        .map(|k| {
            let ([x, y], to) = (corners[k], corners[(k + 1) % 4]);
            let p = t.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},0.))"));
            let d = t.add(&format!(
                "DIRECTION('',({:?},{:?},0.))",
                to[0] - x,
                to[1] - y
            ));
            let along = t.add(&format!("VECTOR('',{d},1.)"));
            let line = t.add(&format!("LINE('',{p},{along})"));
            t.add(&format!(
                "EDGE_CURVE('',{},{},{line},.T.)",
                v[k],
                v[(k + 1) % 4]
            ))
        })
        .collect();
    let mut bounds = vec![t.bound("FACE_OUTER_BOUND", &rim, 'T')];
    for k in 0..HOLES[0] * HOLES[1] {
        let at = [k % HOLES[0], k / HOLES[0]].map(|i| 2.0 * i as f64 + 1.0);
        let start = t.vertex([at[0] + 0.5, at[1]]);
        let axes = t.axes(at);
        let circle = t.add(&format!("CIRCLE('',{axes},0.5)"));
        let edge = t.add(&format!("EDGE_CURVE('',{start},{start},{circle},.T.)"));
        bounds.push(t.bound("FACE_BOUND", &[edge], 'F'));
    }
    let axes = t.axes([0.0; 2]);
    let plane = t.add(&format!("PLANE('',{axes})"));
    let face = t.add(&format!(
        "ADVANCED_FACE('',({}),{plane},.T.)",
        bounds.join(",")
    ));
    let shell = t.add(&format!("OPEN_SHELL('',({face}))"));
    let model = t.add(&format!("SHELL_BASED_SURFACE_MODEL('',({shell}))"));
    let mm = t.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let rad = t.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let context = t.add(&format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
         GLOBAL_UNIT_ASSIGNED_CONTEXT(({mm},{rad}))REPRESENTATION_CONTEXT('',''))"
    ));
    t.add(&format!("SHAPE_REPRESENTATION('',({model}),{context})"));
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\n\
         DATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        t.data
    )
}

/// The one body of the file, whole: its one face with every hole, and the area worked out by hand.
fn read(text: &str, cx: &mut Cx<'_>) -> Brep {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let mut got = import(&ex, &ReadOptions::default(), cx).unwrap();
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    assert_eq!(got.built.len(), 1);
    let built = got.built.remove(0);
    assert!(built.surfaces.is_none());
    let [holes, cells] = [HOLES[0] * HOLES[1], 4 * HOLES[0] * HOLES[1]];
    assert_eq!(holes, 10_001);
    let loops: Vec<usize> = built.body.faces().map(|f| f.loops().count()).collect();
    assert_eq!(loops, [holes + 1]);
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let got = area(
        &built.body,
        accuracy,
        &mut Scratch::new(),
        &mut budget,
        &stop,
    );
    let (got, want) = (got.unwrap().value, cells as f64 - holes as f64 * PI / 4.0);
    assert!((got / want - 1.0).abs() < 1e-8, "{got} {want}");
    built.body
}

#[test]
fn a_face_of_ten_thousand_holes_is_read_and_read_back() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = read(&sieve(), cx);
    let bodies = [Body::new("sieve", &body)];
    let file = write_bodies("sieve", &bodies, &WriteOptions::default(), cx).unwrap();
    read(&file.into_parts().0.text, cx);
}
