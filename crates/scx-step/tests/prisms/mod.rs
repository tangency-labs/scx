// Written for solidcorex. Apache-2.0.
//! The STEP file of a prism whose straight edges are written bowed off their faces.

use std::fmt::Write as _;

use scx_num::vector3d::Vec3;

/// The file of a prism over the counter-clockwise `base`, from z = 0 to `top`: the middle control point of each
/// bottom edge is `up` above its corners, of each top edge `down` below them (0: a line).
pub(crate) fn prism(base: [[f64; 2]; 4], top: f64, up: [f64; 4], down: [f64; 4]) -> String {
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
