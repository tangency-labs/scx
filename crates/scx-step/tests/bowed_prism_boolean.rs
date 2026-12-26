// Written for solidcorex. Apache-2.0.
//! The pin's #38532 (`boolean_after_measuring.rs`, row PF8063): a prism read from a file whose straight edges are
//! written bowed off their faces, up to 0.0082 mm, combined with a box. The result is the same whether or not the
//! prism was measured before. Truth: closed forms of the prism of the corners.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use std::fmt::Write as _;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::{ReadOptions, import};
use scx_testkit::bodies::made::block;

/// The file of a prism over the counter-clockwise `base`, from z = 0 to `top`: the middle control point of each
/// bottom edge is `up` above its corners, of each top edge `down` below them (0: a line).
fn prism(base: [[f64; 2]; 4], top: f64, up: [f64; 4], down: [f64; 4]) -> String {
    let mut s = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','2026-01-01T00:00:00',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n",
    );
    let mut n = 0;
    let mut put = |body: String| {
        n += 1;
        writeln!(s, "#{n}={body};").unwrap();
        n
    };
    let real = |x: f64| format!("{x:?}");
    let xyz = |p: [f64; 3]| format!("({},{},{})", real(p[0]), real(p[1]), real(p[2]));
    let mut corners = [[0; 4]; 2];
    let at = |i: usize, z: f64| [base[i % 4][0], base[i % 4][1], z];
    for (row, z) in corners.iter_mut().zip([0.0, top]) {
        for (i, corner) in row.iter_mut().enumerate() {
            let p = put(format!("CARTESIAN_POINT('',{})", xyz(at(i, z))));
            *corner = put(format!("VERTEX_POINT('',#{p})"));
        }
    }
    let mut edge = |a: [f64; 3], b: [f64; 3], bow: f64, ends: [i32; 2]| {
        let p = put(format!("CARTESIAN_POINT('',{})", xyz(a)));
        let curve = if bow == 0.0 {
            let d = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
            let d = d * (1.0 / d.length());
            let d = put(format!("DIRECTION('',{})", xyz([d.x, d.y, d.z])));
            let v = put(format!("VECTOR('',#{d},1.)"));
            put(format!("LINE('',#{p},#{v})"))
        } else {
            let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), a[2] + bow];
            let m = put(format!("CARTESIAN_POINT('',{})", xyz(mid)));
            let q = put(format!("CARTESIAN_POINT('',{})", xyz(b)));
            put(format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{p},#{m},#{q}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)"
            ))
        };
        put(format!(
            "EDGE_CURVE('',#{},#{},#{curve},.T.)",
            ends[0], ends[1]
        ))
    };
    let mut edges = [[0; 4]; 3];
    for i in 0..4 {
        let next = (i + 1) % 4;
        edges[0][i] = edge(
            at(i, 0.0),
            at(next, 0.0),
            up[i],
            [corners[0][i], corners[0][next]],
        );
        edges[1][i] = edge(
            at(i, top),
            at(next, top),
            -down[i],
            [corners[1][i], corners[1][next]],
        );
        edges[2][i] = edge(at(i, 0.0), at(i, top), 0.0, [corners[0][i], corners[1][i]]);
    }
    let mut face = |origin: [f64; 3], normal: [f64; 3], along: [f64; 3], uses: Vec<(i32, char)>| {
        let uses: Vec<String> = uses
            .into_iter()
            .map(|(e, sense)| format!("#{}", put(format!("ORIENTED_EDGE('',*,*,#{e},.{sense}.)"))))
            .collect();
        let looped = put(format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = put(format!("FACE_OUTER_BOUND('',#{looped},.T.)"));
        let p = put(format!("CARTESIAN_POINT('',{})", xyz(origin)));
        let z = put(format!("DIRECTION('',{})", xyz(normal)));
        let x = put(format!("DIRECTION('',{})", xyz(along)));
        let f = put(format!("AXIS2_PLACEMENT_3D('',#{p},#{z},#{x})"));
        let plane = put(format!("PLANE('',#{f})"));
        put(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
    };
    let mut faces = vec![
        face(
            at(0, 0.0),
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
            (0..4).rev().map(|i| (edges[0][i], 'F')).collect(),
        ),
        face(
            at(0, top),
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            (0..4).map(|i| (edges[1][i], 'T')).collect(),
        ),
    ];
    for i in 0..4 {
        let (a, b) = (at(i, 0.0), at(i + 1, 0.0));
        let d = Vec3::new(b[0] - a[0], b[1] - a[1], 0.0);
        let d = d * (1.0 / d.length());
        faces.push(face(
            a,
            [d.y, -d.x, 0.0],
            [d.x, d.y, 0.0],
            vec![
                (edges[0][i], 'T'),
                (edges[2][(i + 1) % 4], 'T'),
                (edges[1][i], 'F'),
                (edges[2][i], 'F'),
            ],
        ));
    }
    let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
    let shell = put(format!("CLOSED_SHELL('',({}))", list.join(",")));
    let solid = put(format!("MANIFOLD_SOLID_BREP('Part',#{shell})"));
    let mm = put("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
    let rad = put("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
    let sr = put("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())".into());
    let unsure = put(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.0001),#{mm},'distance_accuracy_value','')"
    ));
    let context = put(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unsure}))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr}))REPRESENTATION_CONTEXT('',''))"
    ));
    put(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
    ));
    s.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    s
}

/// The one body of `text`, read anew.
fn read(text: &str, doc: Document) -> Brep {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let read = import(&ex, &ReadOptions::default(), &mut PlainCx::new().cx(&doc)).unwrap();
    let [built] = read.built.as_slice() else {
        panic!("one body: {:?}", read.built.len());
    };
    built.body.clone()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `op` of the box `lo` to `hi` and the prism builds at `want`, and is one body whether or not the prism was measured.
fn same_either_way(text: &str, [lo, hi]: [[f64; 3]; 2], op: BooleanOp, want: f64) {
    let doc = Document::default();
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
    let tool = block(&at, size, &doc).unwrap().body;
    let made = [false, true].map(|measured| {
        let part = read(text, doc);
        if measured {
            assert!(volume(&part) > 0.0);
        }
        let mut plain = PlainCx::new();
        let made = boolean(&tool, &part, op, &mut plain.cx(&doc)).unwrap().body;
        let v = volume(&made);
        assert!((v - want).abs() < 1e-5 * want, "{v} for {want}");
        let found = scx_check::check(&made, &mut plain.cx(&doc), Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.class == Class::Solid,
            "{found:?}"
        );
        let wide = made
            .edges()
            .filter_map(scx_brep::Edge::accuracy)
            .map(|a| a.acc.length().mm())
            .fold(0.0, f64::max);
        [v, wide].map(f64::to_bits)
    });
    assert_eq!(made[0], made[1]);
}

/// All but one of its eight edges bowed 0.00819 mm off the faces; the box holds the whole base and ends 9.187 up it.
#[test]
fn an_intersection_is_the_same_whether_or_not_the_part_was_measured_before() {
    let base = [
        [0.0, 0.0],
        [4.177_784, 19.558_786],
        [-3.773_758, 21.257_247],
        [-7.951_541, 1.698_46],
    ];
    let bow = 0.016_38;
    let text = prism(base, 14.9434, [0.0, bow, bow, bow], [bow; 4]);
    let want = (4.177_784 * 1.698_46 + 19.558_786 * 7.951_541) * 9.187;
    let tool = [[-13.952, -6.0, -8.0], [10.177, 27.257, 9.187]];
    same_either_way(&text, tool, BooleanOp::Intersect, want);
}

/// Four of its edges bowed up to 0.0035 mm off the faces. The two volumes are the prism's and that of its part in the
/// box, from its outline clipped by the box's.
#[test]
fn a_join_is_the_same_whether_or_not_the_part_was_measured_before() {
    let base = [
        [-11.809_548, -5.017_024],
        [8.086_037, -7.327_296],
        [11.809_548, 5.017_024],
        [-8.086_037, 7.327_296],
    ];
    let up = [0.0, 0.003_445, 0.006_97, 0.003_244];
    let text = prism(base, 19.1981, up, [0.006_97, 0.0, 0.0, 0.0]);
    let (lo, hi) = ([-6.87, -16.576, -5.0], [22.71, -0.824, 10.023]);
    let (whole, shared) = (4_880.153_008, 908.635_816);
    let want = (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]) + whole - shared;
    same_either_way(&text, [lo, hi], BooleanOp::Union, want);
}
