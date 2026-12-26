// Written for solidcorex. Apache-2.0.
//! The STEP files SolidCraft's STEP-import tests write by hand (`crates/kernel-solidcore/src/
//! step_in/tests.rs` at 3ca17ff6e4, PF3018 batch B19), as text generators: a unit cube, planar
//! lenses, Bezier prisms, spline-topped blocks, a stepped shaft, tubes with fitted edges, tori,
//! shallow cylinder patches, sheets on one edge, tessellated assemblies. Each builds a file
//! entity by entity; what the file means is in the test that reads it.
#![allow(
    dead_code,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use scx_num::fmath;

/// `f64`'s sine, cosine, tangent and powers as `scx_num::fmath` has them (the file generators
/// were written against the same names).
pub trait Det {
    fn det_sin(self) -> f64;
    fn det_cos(self) -> f64;
    fn det_tan(self) -> f64;
    fn det_sin_cos(self) -> (f64, f64);
    fn det_powi(self, n: i32) -> f64;
    fn det_acos(self) -> f64;
    fn det_atan2(self, x: f64) -> f64;
    fn det_atan(self) -> f64;
}

impl Det for f64 {
    fn det_sin(self) -> f64 {
        fmath::sin(self)
    }
    fn det_cos(self) -> f64 {
        fmath::cos(self)
    }
    fn det_tan(self) -> f64 {
        fmath::tan(self)
    }
    fn det_sin_cos(self) -> (f64, f64) {
        fmath::sin_cos(self)
    }
    fn det_powi(self, n: i32) -> f64 {
        fmath::powi(self, n)
    }
    fn det_acos(self) -> f64 {
        fmath::acos(self)
    }
    fn det_atan2(self, x: f64) -> f64 {
        fmath::atan2(self, x)
    }
    fn det_atan(self) -> f64 {
        fmath::atan(self)
    }
}

pub const HEAD: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";

pub const TAIL: &str = "ENDSEC;\nEND-ISO-10303-21;\n";

/// A hand-written unit cube brep (`#100`…) in a representation with the given unit and items.
pub fn cube_entities() -> String {
    let mut s = String::new();
    let pts = [
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    ];
    for (i, (x, y, z)) in pts.iter().enumerate() {
        s += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,{z}.));\n#{}=VERTEX_POINT('',#{});\n",
            200 + i,
            210 + i,
            200 + i
        );
    }
    // 12 edges, each on the line through its two vertices (trimmed by them). Their directions
    // and vectors are #340 to #363, clear of the ids the assembly fixtures add (#600 on).
    let edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    for (k, (a, b)) in edges.iter().enumerate() {
        let (p, q) = (pts[*a], pts[*b]);
        let d = (q.0 - p.0, q.1 - p.1, q.2 - p.2);
        s += &format!(
            "#{}=DIRECTION('',({}.,{}.,{}.));\n#{}=VECTOR('',#{},1.);\n",
            340 + 2 * k,
            d.0,
            d.1,
            d.2,
            341 + 2 * k,
            340 + 2 * k
        );
        s += &format!(
            "#{}=LINE('',#{},#{});\n#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            300 + k,
            200 + a,
            341 + 2 * k,
            320 + k,
            210 + a,
            210 + b,
            300 + k
        );
    }
    // Faces: (edge, forward?) loops counter-clockwise seen from outside, and plane frames.
    let faces: [(&[(usize, bool)], (i32, i32, i32), (i32, i32, i32)); 6] = [
        (
            &[(3, false), (2, false), (1, false), (0, false)],
            (0, 0, 0),
            (0, 0, -1),
        ),
        (
            &[(4, true), (5, true), (6, true), (7, true)],
            (0, 0, 1),
            (0, 0, 1),
        ),
        (
            &[(0, true), (9, true), (4, false), (8, false)],
            (0, 0, 0),
            (0, -1, 0),
        ),
        (
            &[(1, true), (10, true), (5, false), (9, false)],
            (1, 0, 0),
            (1, 0, 0),
        ),
        (
            &[(2, true), (11, true), (6, false), (10, false)],
            (1, 1, 0),
            (0, 1, 0),
        ),
        (
            &[(3, true), (8, true), (7, false), (11, false)],
            (0, 1, 0),
            (-1, 0, 0),
        ),
    ];
    let mut face_ids = Vec::new();
    for (f, (lp, o, n)) in faces.iter().enumerate() {
        let base = 400 + f * 20;
        let oes: Vec<String> = lp
            .iter()
            .enumerate()
            .map(|(j, (e, fwd))| {
                s += &format!(
                    "#{}=ORIENTED_EDGE('',*,*,#{},{});\n",
                    base + j,
                    320 + e,
                    if *fwd { ".T." } else { ".F." }
                );
                format!("#{}", base + j)
            })
            .collect();
        s += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + 5,
            oes.join(","),
            base + 6,
            base + 5
        );
        s += &format!(
            "#{}=CARTESIAN_POINT('',({}.,{}.,{}.));\n#{}=DIRECTION('',({}.,{}.,{}.));\n",
            base + 7,
            o.0,
            o.1,
            o.2,
            base + 8,
            n.0,
            n.1,
            n.2
        );
        s += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=PLANE('',#{});\n",
            base + 9,
            base + 7,
            base + 8,
            base + 10,
            base + 9
        );
        s += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},.T.);\n",
            base + 11,
            base + 6,
            base + 10
        );
        face_ids.push(format!("#{}", base + 11));
    }
    s += &format!(
        "#100=CLOSED_SHELL('',({}));\n#101=MANIFOLD_SOLID_BREP('Cube',#100);\n",
        face_ids.join(",")
    );
    s
}

/// A planar lens: the line from (0, 0, 0) to (`len`, 0, 0) and the arc back through
/// (`len` / 2, `width`, 0), as a sliver a part writes where two of its faces nearly meet,
/// on the plane z = 0 with its x axis across the lens (along y), in a file stating 1e-6 mm.
pub fn planar_lens(len: f64, width: f64) -> String {
    let r = (len * len / 4.0 + width * width) / (2.0 * width);
    let f = |x: f64| format!("{x:.17E}");
    let mut t = String::from(HEAD);
    t += "#10=CARTESIAN_POINT('',(0.,0.,0.));\n#11=DIRECTION('',(0.,0.,1.));\n#12=DIRECTION('',(0.,1.,0.));\n";
    t += "#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);\n#14=PLANE('',#13);\n";
    t += &format!(
        "#20=CARTESIAN_POINT('',({},0.,0.));\n#21=VERTEX_POINT('',#10);\n#22=VERTEX_POINT('',#20);\n",
        f(len)
    );
    t += "#30=DIRECTION('',(1.,0.,0.));\n#31=VECTOR('',#30,1.);\n#32=LINE('',#10,#31);\n#33=EDGE_CURVE('',#21,#22,#32,.T.);\n";
    // The arc from the line's end back to its start, centred below the line.
    t += &format!(
        "#40=CARTESIAN_POINT('',({},{},0.));\n",
        f(len / 2.0),
        f(width - r)
    );
    t += "#41=AXIS2_PLACEMENT_3D('',#40,#11,#30);\n";
    t += &format!(
        "#42=CIRCLE('',#41,{});\n#43=EDGE_CURVE('',#22,#21,#42,.T.);\n",
        f(r)
    );
    t += "#50=ORIENTED_EDGE('',*,*,#33,.T.);\n#51=ORIENTED_EDGE('',*,*,#43,.T.);\n#52=EDGE_LOOP('',(#50,#51));\n";
    t += "#53=FACE_OUTER_BOUND('',#52,.T.);\n#54=ADVANCED_FACE('',(#53),#14,.T.);\n";
    t += "#60=OPEN_SHELL('',(#54));\n#61=SHELL_BASED_SURFACE_MODEL('Lens',(#60));\n#62=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#61),#70);\n";
    t += &context(70, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}

/// A 20 × 30 × 10 mm block (in mm) whose 12 edges are straight cubic Béziers with the knots
/// (0, `span`), as Siemens NX writes them (`span` 1.020781457822E-07), and whose edge from
/// (0, 0, 0) to (20, 0, 0) is split at `split` mm from its start: a micro edge and the rest,
/// both on that edge's curve, used in its place by both its faces' loops.
pub fn bezier_block(span: &str, split: f64) -> String {
    let mut s = String::from(HEAD);
    let size = [20.0, 30.0, 10.0];
    let corners = [
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    ];
    let pts: Vec<[f64; 3]> = corners
        .iter()
        .map(|&(x, y, z)| [x as f64 * size[0], y as f64 * size[1], z as f64 * size[2]])
        .collect();
    let xyz = |p: [f64; 3]| format!("({:.17E},{:.17E},{:.17E})", p[0], p[1], p[2]);
    let mut vertices: Vec<[f64; 3]> = pts.clone();
    vertices.push([split, 0.0, 0.0]);
    for (i, p) in vertices.iter().enumerate() {
        s += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=VERTEX_POINT('',#{});\n",
            200 + i,
            xyz(*p),
            220 + i,
            200 + i
        );
    }
    let edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    for (k, &(a, b)) in edges.iter().enumerate() {
        let (p, q) = (pts[a], pts[b]);
        let base = 1000 + 10 * k;
        let cps: Vec<String> = (0..4)
            .map(|j| {
                let t = j as f64 / 3.0;
                let c = [
                    p[0] + t * (q[0] - p[0]),
                    p[1] + t * (q[1] - p[1]),
                    p[2] + t * (q[2] - p[2]),
                ];
                s += &format!("#{}=CARTESIAN_POINT('',{});\n", base + j, xyz(c));
                format!("#{}", base + j)
            })
            .collect();
        s += &format!(
            "#{}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,{span}),.PIECEWISE_BEZIER_KNOTS.);\n",
            300 + k,
            cps.join(",")
        );
        if k == 0 {
            // The micro edge from the start vertex to the split vertex, then the rest (#332).
            s += "#320=EDGE_CURVE('',#220,#228,#300,.T.);\n#332=EDGE_CURVE('',#228,#221,#300,.T.);\n";
        } else {
            s += &format!(
                "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
                320 + k,
                220 + a,
                220 + b,
                300 + k
            );
        }
    }
    // Edge 12 is the rest of edge 0; loops run counter-clockwise seen from outside.
    let faces: [(&[(usize, bool)], (i32, i32, i32), (i32, i32, i32)); 6] = [
        (
            &[(3, false), (2, false), (1, false), (12, false), (0, false)],
            (0, 0, 0),
            (0, 0, -1),
        ),
        (
            &[(4, true), (5, true), (6, true), (7, true)],
            (0, 0, 1),
            (0, 0, 1),
        ),
        (
            &[(0, true), (12, true), (9, true), (4, false), (8, false)],
            (0, 0, 0),
            (0, -1, 0),
        ),
        (
            &[(1, true), (10, true), (5, false), (9, false)],
            (1, 0, 0),
            (1, 0, 0),
        ),
        (
            &[(2, true), (11, true), (6, false), (10, false)],
            (1, 1, 0),
            (0, 1, 0),
        ),
        (
            &[(3, true), (8, true), (7, false), (11, false)],
            (0, 1, 0),
            (-1, 0, 0),
        ),
    ];
    let mut face_ids = Vec::new();
    for (fi, (lp, o, n)) in faces.iter().enumerate() {
        let base = 400 + fi * 20;
        let oes: Vec<String> = lp
            .iter()
            .enumerate()
            .map(|(j, (e, fwd))| {
                s += &format!(
                    "#{}=ORIENTED_EDGE('',*,*,#{},{});\n",
                    base + j,
                    320 + e,
                    if *fwd { ".T." } else { ".F." }
                );
                format!("#{}", base + j)
            })
            .collect();
        s += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + 5,
            oes.join(","),
            base + 6,
            base + 5
        );
        let o = [
            o.0 as f64 * size[0],
            o.1 as f64 * size[1],
            o.2 as f64 * size[2],
        ];
        s += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=DIRECTION('',({}.,{}.,{}.));\n",
            base + 7,
            xyz(o),
            base + 8,
            n.0,
            n.1,
            n.2
        );
        s += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=PLANE('',#{});\n",
            base + 9,
            base + 7,
            base + 8,
            base + 10,
            base + 9
        );
        s += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},.T.);\n",
            base + 11,
            base + 6,
            base + 10
        );
        face_ids.push(format!("#{}", base + 11));
    }
    s += &format!(
        "#100=CLOSED_SHELL('',({}));\n#101=MANIFOLD_SOLID_BREP('Bloco',#100);\n",
        face_ids.join(",")
    );
    s += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n";
    s += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    s += TAIL;
    s
}

/// [`bezier_block`] (split at 1 µm) with its first edge's curve, which the micro edge and the
/// rest of that edge share, lifted `lift` mm off the bottom face's plane: the reader gives both
/// edges the gap as their tolerance, which SMLib takes as a part, but its check refuses those
/// tolerances against the body's.
pub(super) fn lifted_bezier_block(lift: f64) -> String {
    bezier_block("20.", 1e-3)
        .lines()
        .map(|l| match l.rsplit_once(',') {
            Some((head, _))
                if ["#1000=", "#1001=", "#1002=", "#1003="]
                    .iter()
                    .any(|p| l.starts_with(p)) =>
            {
                format!("{head},{lift:.17E}));\n")
            }
            _ => format!("{l}\n"),
        })
        .collect()
}

/// A prism 4 mm high (in mm) whose section is bounded by the cubic Bézier through the control
/// points (0, 0), (6, 1), (6, 9), (0, 10) and by the line x = 0 back to its start: two planes at
/// z = 0 and z = 4, a flat wall on x = 0 and a curved wall, a B-spline of degree (3, 1). The
/// rims of the curved wall are that Bézier on the knots `knots`; each starts at the vertex at the
/// curve's parameter `knots[0] + lead`, not at its first knot.
pub fn bezier_prism(knots: [f64; 2], lead: f64) -> String {
    const H: f64 = 4.0;
    const P: [[f64; 2]; 4] = [[0.0, 0.0], [6.0, 1.0], [6.0, 9.0], [0.0, 10.0]];
    let [k0, k1] = knots;
    let bezier = |s: f64| {
        let t = (s - k0) / (k1 - k0);
        let b = [
            (1.0 - t).det_powi(3),
            3.0 * t * (1.0 - t).det_powi(2),
            3.0 * t * t * (1.0 - t),
            t.det_powi(3),
        ];
        [0, 1].map(|c| (0..4).map(|i| b[i] * P[i][c]).sum::<f64>())
    };
    let f = |x: f64| format!("{x:.17E}");
    let xyz = |p: [f64; 3]| format!("({},{},{})", f(p[0]), f(p[1]), f(p[2]));
    let mut s = String::from(HEAD);
    let start = bezier(k0 + lead);
    // V0, V3 at z = 0, then V0, V3 at z = H.
    let vertices = [
        [start[0], start[1], 0.0],
        [0.0, 10.0, 0.0],
        [start[0], start[1], H],
        [0.0, 10.0, H],
    ];
    for (i, p) in vertices.iter().enumerate() {
        s += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=VERTEX_POINT('',#{});\n",
            100 + i,
            xyz(*p),
            110 + i,
            100 + i
        );
    }
    // The rims (#300 at z = 0, #301 at z = H) and the curved wall (#330).
    let mut rows = Vec::new();
    for (k, z) in [0.0, H].into_iter().enumerate() {
        let cps: Vec<String> = (0..4)
            .map(|j| {
                s += &format!(
                    "#{}=CARTESIAN_POINT('',{});\n",
                    200 + 10 * k + j,
                    xyz([P[j][0], P[j][1], z])
                );
                format!("#{}", 200 + 10 * k + j)
            })
            .collect();
        s += &format!(
            "#{}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),({},{}),.PIECEWISE_BEZIER_KNOTS.);\n",
            300 + k,
            cps.join(","),
            f(k0),
            f(k1)
        );
        rows.push(cps);
    }
    let rows: Vec<String> = (0..4)
        .map(|j| format!("({},{})", rows[0][j], rows[1][j]))
        .collect();
    s += &format!(
        "#330=B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,4),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n",
        rows.join(",")
    );
    // The straight edges' lines: V3 → V0 and V3' → V0' (on x = 0), then V0 → V0' and V3 → V3'.
    for (k, (a, b)) in [(1, 0), (3, 2), (0, 2), (1, 3)].into_iter().enumerate() {
        let (p, q) = (vertices[a], vertices[b]);
        let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        let len = d.iter().map(|c| c * c).sum::<f64>().sqrt();
        let base = 340 + 10 * k;
        s += &format!(
            "#{base}=CARTESIAN_POINT('',{});\n#{}=DIRECTION('',{});\n#{}=VECTOR('',#{},{});\n#{}=LINE('',#{base},#{});\n",
            xyz(p),
            base + 1,
            xyz(d.map(|c| c / len)),
            base + 2,
            base + 1,
            f(len),
            base + 3,
            base + 2
        );
    }
    // The edges, #500 on: the rims, then the straight edges.
    let edges = [
        (0, 1, 300),
        (2, 3, 301),
        (1, 0, 343),
        (3, 2, 353),
        (0, 2, 363),
        (1, 3, 373),
    ];
    for (e, (a, b, geometry)) in edges.into_iter().enumerate() {
        s += &format!(
            "#{}=EDGE_CURVE('',#{},#{},#{geometry},.T.);\n",
            500 + e,
            110 + a,
            110 + b
        );
    }
    // Each face's loop counter-clockwise seen from outside: the top, the bottom (its rim used
    // against the rim's direction), the curved wall, the flat wall.
    let planes = [
        ([0.0, 0.0, H], [0.0, 0.0, 1.0]),
        ([0.0; 3], [0.0, 0.0, -1.0]),
        ([0.0; 3], [-1.0, 0.0, 0.0]),
    ];
    let faces: [(&[(usize, bool)], Option<usize>); 4] = [
        (&[(1, true), (3, true)], Some(0)),
        (&[(2, false), (0, false)], Some(1)),
        (&[(0, true), (5, true), (1, false), (4, false)], None),
        (&[(2, true), (4, true), (3, false), (5, false)], Some(2)),
    ];
    let mut face_ids = Vec::new();
    for (fi, (uses, plane)) in faces.iter().enumerate() {
        let base = 600 + 20 * fi;
        let oes: Vec<String> = uses
            .iter()
            .enumerate()
            .map(|(j, (e, forward))| {
                s += &format!(
                    "#{}=ORIENTED_EDGE('',*,*,#{},{});\n",
                    base + j,
                    500 + e,
                    if *forward { ".T." } else { ".F." }
                );
                format!("#{}", base + j)
            })
            .collect();
        s += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + 5,
            oes.join(","),
            base + 6,
            base + 5
        );
        let surface = match plane.and_then(|p| planes.get(p)) {
            Some((o, n)) => {
                s += &format!(
                    "#{}=CARTESIAN_POINT('',{});\n#{}=DIRECTION('',{});\n",
                    base + 7,
                    xyz(*o),
                    base + 8,
                    xyz(*n)
                );
                s += &format!(
                    "#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=PLANE('',#{});\n",
                    base + 9,
                    base + 7,
                    base + 8,
                    base + 10,
                    base + 9
                );
                base + 10
            }
            None => 330,
        };
        s += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{surface},.T.);\n",
            base + 11,
            base + 6
        );
        face_ids.push(format!("#{}", base + 11));
    }
    s += &format!(
        "#80=CLOSED_SHELL('',({}));\n#81=MANIFOLD_SOLID_BREP('Prism',#80);\n",
        face_ids.join(",")
    );
    s += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#81),#20);\n";
    s += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    s += TAIL;
    s
}

pub fn context(id: u64, unit: &str) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{}))REPRESENTATION_CONTEXT('',''));\n#{}=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{},'','');\n#{}={unit};\n#{}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n",
        id + 1,
        id + 2,
        id + 3,
        id + 1,
        id + 2,
        id + 2,
        id + 3
    )
}

pub fn product(pd: u64, name: &str) -> String {
    format!(
        "#{}=PRODUCT('{name}','{name}','',(#{}));\n#{}=PRODUCT_CONTEXT('',#9,'mechanical');\n#{}=PRODUCT_DEFINITION_FORMATION('','',#{});\n#{pd}=PRODUCT_DEFINITION('design','',#{},#8);\n#{}=PRODUCT_DEFINITION_SHAPE('','',#{pd});\n",
        pd + 1,
        pd + 2,
        pd + 2,
        pd + 3,
        pd + 1,
        pd + 3,
        pd + 4
    )
}

/// A cube part (in cm) placed twice in a millimetre assembly: the file asks one brep item for
/// two bodies.
pub fn two_instance_assembly() -> String {
    let mut t = String::from(HEAD);
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n#9=APPLICATION_CONTEXT('');\n";
    t += &cube_entities();
    t += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))");
    t += &context(30, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    // Part (cube, in cm) and assembly (mm) with two placed instances of it.
    t += &product(50, "Block");
    t += &product(70, "Assembly");
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101,#65),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n";
    t += "#65=AXIS2_PLACEMENT_3D('',#66,$,$);\n#66=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#80=SHAPE_REPRESENTATION('',(#81,#84),#30);\n#81=AXIS2_PLACEMENT_3D('',#82,$,$);\n#82=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#84=AXIS2_PLACEMENT_3D('',#85,#86,#87);\n#85=CARTESIAN_POINT('',(100.,0.,0.));\n#86=DIRECTION('',(0.,0.,1.));\n#87=DIRECTION('',(0.,1.,0.));\n";
    t += "#88=SHAPE_DEFINITION_REPRESENTATION(#74,#80);\n";
    for (k, item) in [(0u64, 81u64), (1, 84)] {
        let n = 600 + k * 10;
        t += &format!("#{n}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{k}','Block:{k}','',#70,#50,$);\n");
        t += &format!("#{}=PRODUCT_DEFINITION_SHAPE('','',#{n});\n", n + 1);
        t += &format!(
            "#{}=ITEM_DEFINED_TRANSFORMATION('','',#65,#{item});\n",
            n + 2
        );
        t += &format!(
            "#{}=(REPRESENTATION_RELATIONSHIP('','',#60,#80)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{})SHAPE_REPRESENTATION_RELATIONSHIP());\n",
            n + 3,
            n + 2
        );
        t += &format!(
            "#{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});\n",
            n + 4,
            n + 3,
            n + 1
        );
    }
    t += TAIL;
    t
}

// A centimetre tetrahedron replaces the second block occurrence (rotated and moved 100 mm).
pub fn tessellated_assembly(item: &str) -> String {
    two_instance_assembly()
        .replace("AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }", "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }")
        .replace("'Block:1','',#70,#50", "'Block:1','',#70,#750")
        .replace("RELATIONSHIP('','',#60,#80)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#612)",
                 "RELATIONSHIP('','',#760,#80)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#612)")
        .replace(TAIL, &format!(
            "{}#760=TESSELLATED_SHAPE_REPRESENTATION('',(#770),#20);\n#761=SHAPE_DEFINITION_REPRESENTATION(#754,#760);\n#771=COORDINATES_LIST('',4,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)));\n#770={item};\n{TAIL}",
            product(750, "Tetrahedron")))
}

pub const TETRAHEDRON: &str =
    "TRIANGULATED_SURFACE_SET('',#771,4,(),(),((1,3,2),(1,2,4),(2,3,4),(3,1,4)))";

/// An original analytic STEP patch: a 7 mm high, 0.002 radian strip on a 3 m
/// cylinder. Its explicit outer bound encloses the strip even when the surface's
/// supplied sense disagrees with the loop (#1974).
pub fn shallow_cylinder_patch(sense: bool, outer: bool) -> String {
    shallow_cylinder_patch_at_radius(sense, outer, 3000.0)
}

pub fn shallow_cylinder_patch_at_radius(sense: bool, outer: bool, r: f64) -> String {
    let (angle, h) = (6.0 / r, 7.0);
    let (x, y) = (10.0 + r * (angle.det_cos() - 1.0), r * angle.det_sin());
    let origin = 10.0 - r;
    let bound = if outer {
        "FACE_OUTER_BOUND"
    } else {
        "FACE_BOUND"
    };
    let sense = if sense { "T" } else { "F" };
    format!(
        "{HEAD}
#1=CARTESIAN_POINT('',({origin},0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CYLINDRICAL_SURFACE('',#4,{r});
#6=CARTESIAN_POINT('',(10.,0.,0.));
#7=CARTESIAN_POINT('',({x},{y},0.));
#8=CARTESIAN_POINT('',({x},{y},{h}));
#9=CARTESIAN_POINT('',(10.,0.,{h}));
#10=VERTEX_POINT('',#6);
#11=VERTEX_POINT('',#7);
#12=VERTEX_POINT('',#8);
#13=VERTEX_POINT('',#9);
#14=CIRCLE('',#4,{r});
#15=CARTESIAN_POINT('',({origin},0.,{h}));
#16=AXIS2_PLACEMENT_3D('',#15,#2,#3);
#17=CIRCLE('',#16,{r});
#18=VECTOR('',#2,1.);
#19=LINE('',#7,#18);
#20=LINE('',#6,#18);
#21=EDGE_CURVE('',#10,#11,#14,.T.);
#22=EDGE_CURVE('',#11,#12,#19,.T.);
#23=EDGE_CURVE('',#12,#13,#17,.F.);
#24=EDGE_CURVE('',#13,#10,#20,.F.);
#25=ORIENTED_EDGE('',*,*,#21,.T.);
#26=ORIENTED_EDGE('',*,*,#22,.T.);
#27=ORIENTED_EDGE('',*,*,#23,.T.);
#28=ORIENTED_EDGE('',*,*,#24,.T.);
#29=EDGE_LOOP('',(#25,#26,#27,#28));
#30={bound}('',#29,.T.);
#31=ADVANCED_FACE('',(#30),#5,.{sense}.);
#32=OPEN_SHELL('',(#31));
#33=SHELL_BASED_SURFACE_MODEL('Strip',(#32));
#34=SHAPE_REPRESENTATION('',(#33),$);
{TAIL}"
    )
}

/// A surface model of planar rectangular sheets standing on the z axis from (0,0,0) to (0,0,10),
/// one per `(x, y)` direction, all sharing the one `EDGE_CURVE` along the axis.
pub fn sheets_on_one_edge(directions: &[[f64; 2]]) -> String {
    let mut out = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n\
#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,10.));#3=VERTEX_POINT('',#1);#4=VERTEX_POINT('',#2);\n\
#5=DIRECTION('',(0.,0.,1.));#6=VECTOR('',#5,1.);#7=LINE('',#1,#6);#8=EDGE_CURVE('',#3,#4,#7,.T.);#9=ORIENTED_EDGE('',*,*,#8,.T.);\n",
    );
    let mut faces = Vec::new();
    let mut id = 10;
    for [dx, dy] in directions {
        let (a, b, c, d) = (id, id + 1, id + 2, id + 3);
        // Far corners (top, bottom), their vertices, and the three edges round the shared one.
        out += &format!(
            "#{a}=CARTESIAN_POINT('',({},{},10.));#{b}=CARTESIAN_POINT('',({},{},0.));\n",
            dx * 10.0,
            dy * 10.0,
            dx * 10.0,
            dy * 10.0
        );
        out += &format!("#{c}=VERTEX_POINT('',#{a});#{d}=VERTEX_POINT('',#{b});\n");
        let dir = id + 4;
        out += &format!(
            "#{dir}=DIRECTION('',({dx:.1},{dy:.1},0.));#{}=VECTOR('',#{dir},1.);#{}=LINE('',#2,#{});\n",
            dir + 1,
            dir + 2,
            dir + 1
        );
        out += &format!(
            "#{}=DIRECTION('',(0.,0.,-1.));#{}=VECTOR('',#{},1.);#{}=LINE('',#{a},#{});\n",
            dir + 3,
            dir + 4,
            dir + 3,
            dir + 5,
            dir + 4
        );
        out += &format!(
            "#{}=DIRECTION('',({:.1},{:.1},0.));#{}=VECTOR('',#{},1.);#{}=LINE('',#{b},#{});\n",
            dir + 6,
            -dx,
            -dy,
            dir + 7,
            dir + 6,
            dir + 8,
            dir + 7
        );
        let e = dir + 9;
        out += &format!(
            "#{e}=EDGE_CURVE('',#4,#{c},#{},.T.);#{}=EDGE_CURVE('',#{c},#{d},#{},.T.);#{}=EDGE_CURVE('',#{d},#3,#{},.T.);\n",
            dir + 2,
            e + 1,
            dir + 5,
            e + 2,
            dir + 8
        );
        let o = e + 3;
        out += &format!(
            "#{o}=ORIENTED_EDGE('',*,*,#{e},.T.);#{}=ORIENTED_EDGE('',*,*,#{},.T.);#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n",
            o + 1,
            e + 1,
            o + 2,
            e + 2
        );
        // The loop runs up the shared edge, out, down and back, so its normal is (-dy, dx, 0).
        let (nx, ny) = (-dy, *dx);
        out += &format!(
            "#{}=EDGE_LOOP('',(#9,#{o},#{},#{}));#{}=FACE_OUTER_BOUND('',#{},.T.);\n#{}=DIRECTION('',({nx:.1},{ny:.1},0.));#{}=AXIS2_PLACEMENT_3D('',#1,#{},#{dir});#{}=PLANE('',#{});\n",
            o + 3,
            o + 1,
            o + 2,
            o + 4,
            o + 3,
            o + 5,
            o + 6,
            o + 5,
            o + 7,
            o + 6
        );
        out += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},.T.);\n",
            o + 8,
            o + 4,
            o + 7
        );
        faces.push(format!("#{}", o + 8));
        id = o + 9;
    }
    out += &format!(
        "#{id}=OPEN_SHELL('',({}));#{}=SHELL_BASED_SURFACE_MODEL('Sheets',(#{id}));\n#{}=SHAPE_REPRESENTATION('',(#{}),$);\nENDSEC;\nEND-ISO-10303-21;\n",
        faces.join(","),
        id + 1,
        id + 2,
        id + 1
    );
    out
}

/// A tube 6 high whose wall is one polynomial cubic spline, of degree 1 up the axis and closed
/// round it: eight Bézier arcs approximating the circle of radius 4, joined with double knots, as
/// a CAD system writes a round wall it has fitted. The wall is three faces. Two cover arcs `first`
/// to `first + 4` (through the knots' end when `first` is past 3), one below and one above a wavy
/// edge at about half height; the third covers the other three arcs. The wavy edge is a cubic
/// through points of the wall (Hermite pieces, double knots) whose parameter is not the wall's,
/// as an intersection edge is written; every other edge is a piece of the wall's section or a
/// line along it. The wavy edge runs round the wall at the speed `1 + 0.2 cos 2πs` along its
/// parameter s, faster at its ends than in its middle. The file states its
/// lengths to 1e-2 mm, so its edges' tolerance is 5e-3 mm. The seam split keeps a use's trim,
/// split at the edge's parameter, only where the trim's point there is within a hundredth of
/// the edge's tolerance of the edge's: here it is 1.4e-5 mm off, within the 5e-5 mm allowed,
/// and the split keeps it, as it keeps the issue's file's (2.6e-6 mm against 5e-6 mm). Stated to
/// 1e-3 mm, this file's would be dropped and made again from the edge. Returns the file and the
/// solid's volume: the section's area, by Green's theorem over the arcs (three-point
/// Gauss-Legendre, exact for the quintic `x y' - y x'`), times the height.
pub fn tube_with_fitted_edge_step(first: usize) -> (String, f64) {
    use std::f64::consts::{PI, TAU};
    const ARCS: usize = 8;
    const SPANS: usize = 5;
    const PIECES: usize = 64;
    let (r, h) = (4.0, 6.0);
    let step = TAU / ARCS as f64;
    let reach = 4.0 / 3.0 * (step / 4.0).det_tan() * r;
    let joint = |i: usize| {
        let a = step * i as f64;
        [r * a.det_cos(), r * a.det_sin()]
    };
    // An arc's four Bézier points: its joints, and a point along each joint's tangent.
    let arc = |i: usize| {
        let (a, b) = (step * i as f64, step * (i + 1) as f64);
        let (p, q) = (joint(i), joint(i + 1));
        [
            p,
            [p[0] - reach * a.det_sin(), p[1] + reach * a.det_cos()],
            [q[0] + reach * b.det_sin(), q[1] - reach * b.det_cos()],
            q,
        ]
    };
    // The control points of arcs `from..from + count` with double knots: the end joints and each
    // arc's two inner points (an inner joint is the midpoint of the points beside it).
    let section = |from: usize, count: usize| {
        let mut pts = vec![joint(from)];
        for i in from..from + count {
            let c = arc(i);
            pts.extend([c[1], c[2]]);
        }
        pts.push(joint(from + count));
        pts
    };
    // The section at arc coordinate `w` in [first, first + SPANS] and its derivative by `w`.
    let on_section = |w: f64| {
        let i = (w.floor() as usize).clamp(first, first + SPANS - 1);
        let (t, c) = (w - i as f64, arc(i));
        let s = 1.0 - t;
        let p = std::array::from_fn::<f64, 2, _>(|k| {
            s * s * s * c[0][k]
                + 3.0 * s * s * t * c[1][k]
                + 3.0 * s * t * t * c[2][k]
                + t * t * t * c[3][k]
        });
        let d = std::array::from_fn::<f64, 2, _>(|k| {
            3.0 * (s * s * (c[1][k] - c[0][k])
                + 2.0 * s * t * (c[2][k] - c[1][k])
                + t * t * (c[3][k] - c[2][k]))
        });
        (p, d)
    };
    let mut out: Vec<String> = Vec::new();
    let mut add = |s: String| {
        out.push(format!("#{}={s};", out.len() + 1));
        out.len()
    };
    let point = |p: [f64; 3]| {
        format!(
            "CARTESIAN_POINT('',({:.17},{:.17},{:.17}))",
            p[0], p[1], p[2]
        )
    };
    let ids = |v: &[usize]| {
        v.iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    let reals = |v: &[f64]| {
        v.iter()
            .map(|x| format!("{x:.17}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    let mults = |pieces: usize| {
        std::iter::once("4".to_string())
            .chain(std::iter::repeat_n("2".to_string(), pieces - 1))
            .chain(std::iter::once("4".to_string()))
            .collect::<Vec<_>>()
            .join(",")
    };
    let (a, b) = (first, first + SPANS);
    let mut vertex = |j: usize, z: f64| {
        let [x, y] = joint(j);
        let p = add(point([x, y, z]));
        add(format!("VERTEX_POINT('',#{p})"))
    };
    let va = [vertex(a, 0.0), vertex(a, h / 2.0), vertex(a, h)];
    let vb = [vertex(b, 0.0), vertex(b, h / 2.0), vertex(b, h)];
    let mut rim = |from: usize, count: usize, z: f64, ends: (usize, usize)| {
        let pts: Vec<usize> = section(from, count)
            .into_iter()
            .map(|[x, y]| add(point([x, y, z])))
            .collect();
        let knots: Vec<f64> = (0..=count).map(|k| k as f64).collect();
        let c = add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
            ids(&pts),
            mults(count),
            reals(&knots)
        ));
        add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", ends.0, ends.1))
    };
    let low_a = rim(a, SPANS, 0.0, (va[0], vb[0]));
    let top_a = rim(a, SPANS, h, (va[2], vb[2]));
    let low_b = rim(b % ARCS, ARCS - SPANS, 0.0, (vb[0], va[0]));
    let top_b = rim(b % ARCS, ARCS - SPANS, h, (vb[2], va[2]));
    // The wavy edge at s in [0, 1]: round the wall faster at its ends than in its middle, up and
    // down about half height; its point on the wall and its derivative by s.
    let wave = |s: f64| {
        let (g, dg) = (
            s + 0.2 * (TAU * s).det_sin() / TAU,
            1.0 + 0.2 * (TAU * s).det_cos(),
        );
        let ([x, y], [dx, dy]) = on_section(a as f64 + SPANS as f64 * g);
        let z = h / 2.0 + 0.8 * (PI * s).det_sin() * (TAU * s).det_sin();
        let dz = 0.8
            * PI
            * ((PI * s).det_cos() * (TAU * s).det_sin()
                + 2.0 * (PI * s).det_sin() * (TAU * s).det_cos());
        (
            [x, y, z],
            [dx * SPANS as f64 * dg, dy * SPANS as f64 * dg, dz],
        )
    };
    let knots: Vec<f64> = (0..=PIECES).map(|i| i as f64 / PIECES as f64).collect();
    let mut controls = vec![wave(0.0).0];
    for pair in knots.windows(2) {
        let (span, (p, dp), (q, dq)) = (pair[1] - pair[0], wave(pair[0]), wave(pair[1]));
        controls.push(std::array::from_fn(|k| p[k] + dp[k] * span / 3.0));
        controls.push(std::array::from_fn(|k| q[k] - dq[k] * span / 3.0));
    }
    controls.push(wave(1.0).0);
    let controls: Vec<usize> = controls.into_iter().map(|p| add(point(p))).collect();
    let curve = add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
        ids(&controls),
        mults(PIECES),
        reals(&knots)
    ));
    let wavy = add(format!("EDGE_CURVE('',#{},#{},#{curve},.T.)", va[1], vb[1]));
    let up = add("DIRECTION('',(0.,0.,1.))".into());
    let mut side = |j: usize, (z0, z1): (f64, f64), (v0, v1): (usize, usize)| {
        let [x, y] = joint(j);
        let o = add(point([x, y, z0]));
        let d = add(format!("VECTOR('',#{up},{:.17})", z1 - z0));
        let l = add(format!("LINE('',#{o},#{d})"));
        add(format!("EDGE_CURVE('',#{v0},#{v1},#{l},.T.)"))
    };
    let (sa_low, sa_high) = (
        side(a, (0.0, h / 2.0), (va[0], va[1])),
        side(a, (h / 2.0, h), (va[1], va[2])),
    );
    let (sb_low, sb_high) = (
        side(b, (0.0, h / 2.0), (vb[0], vb[1])),
        side(b, (h / 2.0, h), (vb[1], vb[2])),
    );
    // The wall: u up the axis, v round it (closed); its normal points in.
    let mut wall = || {
        let rows: Vec<String> = [0.0, h]
            .into_iter()
            .map(|z| {
                format!(
                    "({})",
                    ids(&section(0, ARCS)
                        .into_iter()
                        .map(|[x, y]| add(point([x, y, z])))
                        .collect::<Vec<_>>())
                )
            })
            .collect();
        let knots: Vec<f64> = (0..=ARCS).map(|k| k as f64 / ARCS as f64).collect();
        add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,3,({}),.UNSPECIFIED.,.F.,.T.,.F.,(2,2),({}),(0.,1.),({}),.UNSPECIFIED.)",
            rows.join(","),
            mults(ARCS),
            reals(&knots)
        ))
    };
    let walls = [wall(), wall(), wall()];
    let mut plane = |z: f64, n: f64| {
        let (o, n, x) = (
            add(point([0.0, 0.0, z])),
            add(format!("DIRECTION('',(0.,0.,{n:.1}))")),
            add("DIRECTION('',(1.,0.,0.))".into()),
        );
        let p = add(format!("AXIS2_PLACEMENT_3D('',#{o},#{n},#{x})"));
        add(format!("PLANE('',#{p})"))
    };
    let (bottom, top) = (plane(0.0, -1.0), plane(h, 1.0));
    let mut face = |uses: &[(usize, bool)], surface: usize, sense: &str| {
        let oes: Vec<usize> = uses
            .iter()
            .map(|(e, o)| {
                add(format!(
                    "ORIENTED_EDGE('',*,*,#{e},{})",
                    if *o { ".T." } else { ".F." }
                ))
            })
            .collect();
        let l = add(format!("EDGE_LOOP('',({}))", ids(&oes)));
        let bound = add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        add(format!("ADVANCED_FACE('',(#{bound}),#{surface},{sense})"))
    };
    // Each face's loop runs counter-clockwise seen from outside the tube; the wall faces are
    // against their surface's normal.
    let faces = [
        face(
            &[
                (low_a, true),
                (sb_low, true),
                (wavy, false),
                (sa_low, false),
            ],
            walls[0],
            ".F.",
        ),
        face(
            &[
                (wavy, true),
                (sb_high, true),
                (top_a, false),
                (sa_high, false),
            ],
            walls[1],
            ".F.",
        ),
        face(
            &[
                (low_b, true),
                (sa_low, true),
                (sa_high, true),
                (top_b, false),
                (sb_high, false),
                (sb_low, false),
            ],
            walls[2],
            ".F.",
        ),
        face(&[(low_b, false), (low_a, false)], bottom, ".T."),
        face(&[(top_a, true), (top_b, true)], top, ".T."),
    ];
    let shell = add(format!("CLOSED_SHELL('',({}))", ids(&faces)));
    let solid = add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
    // Millimetres, stated to a hundredth (see above).
    let mm = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
    let rad = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
    let accuracy = add(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-2),#{mm},'distance_accuracy_value','')"
    ));
    let context = add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{accuracy}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
    ));
    add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
    ));
    let gauss = [
        (0.5 - 0.5 * 0.6_f64.sqrt(), 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + 0.5 * 0.6_f64.sqrt(), 5.0 / 18.0),
    ];
    let mut area = 0.0;
    for i in 0..ARCS {
        let c = arc(i);
        for (t, weight) in gauss {
            let s = 1.0 - t;
            let p = |k: usize| {
                s * s * s * c[0][k]
                    + 3.0 * s * s * t * c[1][k]
                    + 3.0 * s * t * t * c[2][k]
                    + t * t * t * c[3][k]
            };
            let d = |k: usize| {
                3.0 * (s * s * (c[1][k] - c[0][k])
                    + 2.0 * s * t * (c[2][k] - c[1][k])
                    + t * t * (c[3][k] - c[2][k]))
            };
            area += weight * 0.5 * (p(0) * d(1) - p(1) * d(0));
        }
    }
    (format!("{HEAD}{}\n{TAIL}", out.join("\n")), area * h)
}

/// A domed cubic patch 30 mm across whose four edges, cubic B-splines on its boundary rows,
/// are written `dz` mm above it, in a file that states 1e-6 mm: an intersection curve written
/// looser than its context. The patch has no closed-form pcurves for them, so SMLib makes them,
/// on the surface, and they lie `dz` from their edges.
pub fn dome_with_edges_raised(dz: f64) -> String {
    patch_with_edges_raised(dz, false)
}

/// [`dome_with_edges_raised`], or with `flat` the plane z = 0 in its place: its edges' pcurves
/// are then their control points' projections onto it, in closed form.
pub fn patch_with_edges_raised(dz: f64, flat: bool) -> String {
    let z = |i: usize, j: usize| {
        if !flat && (1..=2).contains(&i) && (1..=2).contains(&j) {
            6.0
        } else {
            0.0
        }
    };
    let mut t = String::from(HEAD);
    let mut rows = Vec::new();
    for i in 0..4 {
        let row: Vec<String> = (0..4).map(|j| format!("#{}", 100 + i * 4 + j)).collect();
        for j in 0..4 {
            t += &format!(
                "#{}=CARTESIAN_POINT('',({}.,{}.,{}));\n",
                100 + i * 4 + j,
                i * 10,
                j * 10,
                z(i, j)
            );
        }
        rows.push(format!("({})", row.join(",")));
    }
    if flat {
        t += "#10=PLANE('',#13);\n#11=CARTESIAN_POINT('',(0.,0.,0.));\n#12=DIRECTION('',(0.,0.,1.));\n#14=DIRECTION('',(1.,0.,0.));\n#13=AXIS2_PLACEMENT_3D('',#11,#12,#14);\n";
    } else {
        t += &format!(
            "#10=B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,4),(4,4),(0.,1.),(0.,1.),.UNSPECIFIED.);\n",
            rows.join(",")
        );
    }
    // The boundary, counter-clockwise from above: (i, j) runs i = 0 → 3 at j = 0, j = 0 → 3 at
    // i = 3, then back; each side's control points are the patch's, raised.
    let sides: [[(usize, usize); 4]; 4] = [
        [(0, 0), (1, 0), (2, 0), (3, 0)],
        [(3, 0), (3, 1), (3, 2), (3, 3)],
        [(3, 3), (2, 3), (1, 3), (0, 3)],
        [(0, 3), (0, 2), (0, 1), (0, 0)],
    ];
    let p = |(i, j): (usize, usize)| format!("({}.,{}.,{})", i * 10, j * 10, z(i, j) + dz);
    for (k, side) in sides.iter().enumerate() {
        t += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=VERTEX_POINT('',#{});\n",
            200 + k,
            p(side[0]),
            210 + k,
            200 + k
        );
        let pts: Vec<String> = (0..4).map(|m| format!("#{}", 300 + k * 4 + m)).collect();
        for (m, &q) in side.iter().enumerate() {
            t += &format!("#{}=CARTESIAN_POINT('',{});\n", 300 + k * 4 + m, p(q));
        }
        t += &format!(
            "#{}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n",
            400 + k,
            pts.join(",")
        );
    }
    for k in 0..4 {
        t += &format!(
            "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n",
            500 + k,
            210 + k,
            210 + (k + 1) % 4,
            400 + k,
            510 + k,
            500 + k
        );
    }
    t += "#520=EDGE_LOOP('',(#510,#511,#512,#513));\n#521=FACE_OUTER_BOUND('',#520,.T.);\n#522=ADVANCED_FACE('',(#521),#10,.T.);\n";
    t += "#530=OPEN_SHELL('',(#522));\n#531=SHELL_BASED_SURFACE_MODEL('Dome',(#530));\n#532=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#531),#540);\n";
    t += &context(540, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}

/// A ring torus (R 10, r 3) about z, as a closed solid: with `tube` its whole turn about the axis
/// and its tube from `tube.0` for `tube.1` radians, the gap across the tube closed by a cone
/// through the two circles where the tube ends (face #53, its seam a tube arc, the cone #57);
/// without it the whole tube for `sweep` radians from `start` about the axis, closed by two discs
/// (its seam an arc of the outer equator).
pub fn torus_part(tube: Option<(f64, f64)>, (start, sweep): (f64, f64)) -> String {
    let (big, small) = (10.0, 3.0);
    let p = |x: f64, y: f64, z: f64| format!("({x:.17},{y:.17},{z:.17})");
    let head = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#50=TOROIDAL_SURFACE('',#4,{big:?},{small:?});\n"
    );
    let tail = "#80=CLOSED_SHELL('',(#53,#57,#61));\n#81=MANIFOLD_SOLID_BREP('Torus part',#80);\n#82=SHAPE_REPRESENTATION('',(#81),$);\n";
    if let Some((v0, dv)) = tube {
        // The circles about the axis at the tube's two ends, and the cone through them from the
        // narrower one, its axis toward the wider; its sense outward from the tube.
        let v1 = v0 + dv;
        let ring = |v: f64| (big + small * v.det_cos(), small * v.det_sin());
        let ((ra, za), (rb, zb)) = (ring(v0), ring(v1));
        let ((r_near, z_near), (r_far, z_far)) = if ra < rb {
            ((ra, za), (rb, zb))
        } else {
            ((rb, zb), (ra, za))
        };
        let k = (z_far - z_near).signum();
        let semi = ((r_far - r_near) / (z_far - z_near).abs()).det_atan();
        // The cone's natural normal at u = 0, (1, 0, −k tan) in (radial, axial), against the way
        // out of the tube at the chord's middle.
        let (mx, mz) = (0.5 * (ra + rb) - big, 0.5 * (za + zb));
        let sense = if mx - k * semi.det_tan() * mz > 0.0 {
            "T"
        } else {
            "F"
        };
        format!(
            "{head}#5=DIRECTION('',(0.,0.,{k:.1}));
#6=CARTESIAN_POINT('',{});
#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);
#8=CARTESIAN_POINT('',{});
#9=AXIS2_PLACEMENT_3D('',#8,#2,#3);
#10=VERTEX_POINT('',#11);
#11=CARTESIAN_POINT('',{});
#12=VERTEX_POINT('',#13);
#13=CARTESIAN_POINT('',{});
#30=CIRCLE('',#7,{ra:.17});
#31=CIRCLE('',#9,{rb:.17});
#40=EDGE_CURVE('',#10,#10,#30,.T.);
#41=EDGE_CURVE('',#12,#12,#31,.T.);
#14=CARTESIAN_POINT('',({big:?},0.,0.));
#15=DIRECTION('',(0.,-1.,0.));
#16=AXIS2_PLACEMENT_3D('',#14,#15,#3);
#32=CIRCLE('',#16,{small:?});
#42=EDGE_CURVE('',#10,#12,#32,.T.);
#200=ORIENTED_EDGE('',*,*,#40,.T.);
#201=ORIENTED_EDGE('',*,*,#41,.F.);
#204=ORIENTED_EDGE('',*,*,#42,.T.);
#205=ORIENTED_EDGE('',*,*,#42,.F.);
#51=EDGE_LOOP('',(#200,#204,#201,#205));
#54=FACE_OUTER_BOUND('',#51,.T.);
#53=ADVANCED_FACE('Tube',(#54),#50,.T.);
#202=ORIENTED_EDGE('',*,*,#40,.F.);
#203=ORIENTED_EDGE('',*,*,#41,.T.);
#56=EDGE_LOOP('',(#202));
#58=EDGE_LOOP('',(#203));
#59=FACE_OUTER_BOUND('',#56,.T.);
#60=FACE_BOUND('',#58,.T.);
#62=CARTESIAN_POINT('',{});
#63=AXIS2_PLACEMENT_3D('',#62,#5,#3);
#64=CONICAL_SURFACE('',#63,{r_near:.17},{semi:.17});
#57=ADVANCED_FACE('Gap',(#59,#60),#64,.{sense}.);
#80=CLOSED_SHELL('',(#53,#57));
#81=MANIFOLD_SOLID_BREP('Torus part',#80);
#82=SHAPE_REPRESENTATION('',(#81),$);
{TAIL}",
            p(0.0, 0.0, za),
            p(0.0, 0.0, zb),
            p(ra, 0.0, za),
            p(rb, 0.0, zb),
            p(0.0, 0.0, z_near),
        )
    } else {
        // A tube circle in each end's meridian plane, run with the tube angle, and the discs.
        let end = |u: f64| {
            let (c, s) = (u.det_cos(), u.det_sin());
            ((big * c, big * s), (c, s), (s, -c))
        };
        let (((x0, y0), (c0, s0), (a0x, a0y)), ((x1, y1), (c1, s1), (a1x, a1y))) =
            (end(start), end(start + sweep));
        format!(
            "{head}#6=CARTESIAN_POINT('',{});
#7=DIRECTION('',{});
#8=DIRECTION('',{});
#9=AXIS2_PLACEMENT_3D('',#6,#7,#8);
#14=CARTESIAN_POINT('',{});
#15=DIRECTION('',{});
#16=DIRECTION('',{});
#17=AXIS2_PLACEMENT_3D('',#14,#15,#16);
#10=VERTEX_POINT('',#11);
#11=CARTESIAN_POINT('',{});
#12=VERTEX_POINT('',#13);
#13=CARTESIAN_POINT('',{});
#30=CIRCLE('',#9,{small:?});
#31=CIRCLE('',#17,{small:?});
#40=EDGE_CURVE('',#10,#10,#30,.T.);
#41=EDGE_CURVE('',#12,#12,#31,.T.);
#32=CIRCLE('',#4,{:.17});
#43=EDGE_CURVE('',#10,#12,#32,.T.);
#200=ORIENTED_EDGE('',*,*,#40,.F.);
#201=ORIENTED_EDGE('',*,*,#41,.T.);
#204=ORIENTED_EDGE('',*,*,#43,.T.);
#205=ORIENTED_EDGE('',*,*,#43,.F.);
#51=EDGE_LOOP('',(#204,#201,#205,#200));
#54=FACE_OUTER_BOUND('',#51,.T.);
#53=ADVANCED_FACE('Tube',(#54),#50,.T.);
#202=ORIENTED_EDGE('',*,*,#40,.T.);
#56=EDGE_LOOP('',(#202));
#59=FACE_OUTER_BOUND('',#56,.T.);
#64=PLANE('',#9);
#57=ADVANCED_FACE('Start',(#59),#64,.T.);
#203=ORIENTED_EDGE('',*,*,#41,.F.);
#58=EDGE_LOOP('',(#203));
#60=FACE_OUTER_BOUND('',#58,.T.);
#65=DIRECTION('',{});
#66=AXIS2_PLACEMENT_3D('',#14,#65,#16);
#67=PLANE('',#66);
#61=ADVANCED_FACE('End',(#60),#67,.T.);
{tail}{TAIL}",
            p(x0, y0, 0.0),
            p(a0x, a0y, 0.0),
            p(c0, s0, 0.0),
            p(x1, y1, 0.0),
            p(a1x, a1y, 0.0),
            p(c1, s1, 0.0),
            p(x0 + small * c0, y0 + small * s0, 0.0),
            p(x1 + small * c1, y1 + small * s1, 0.0),
            big + small,
            p(-a1x, -a1y, 0.0),
        )
    }
}

/// Entities written one by one, numbered as they come.
#[derive(Default)]
pub struct Entities(Vec<String>);

impl Entities {
    pub fn add(&mut self, e: impl Into<String>) -> usize {
        self.0.push(e.into());
        self.0.len()
    }
    pub fn axis(&mut self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> usize {
        let v = |p: [f64; 3]| format!("({:?},{:?},{:?})", p[0], p[1], p[2]);
        let o = self.add(format!("CARTESIAN_POINT('',{})", v(o)));
        let z = self.add(format!("DIRECTION('',{})", v(z)));
        let x = self.add(format!("DIRECTION('',{})", v(x)));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    pub fn vertex(&mut self, p: [f64; 3]) -> usize {
        let p = self.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p[0], p[1], p[2]
        ));
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    /// A face of one outer bound of `(edge, orientation)` uses.
    pub fn face(&mut self, uses: &[(usize, bool)], surface: usize) -> usize {
        let oes: Vec<String> = uses
            .iter()
            .map(|&(e, o)| {
                format!(
                    "#{}",
                    self.add(format!(
                        "ORIENTED_EDGE('',*,*,#{e},.{}.)",
                        if o { "T" } else { "F" }
                    ))
                )
            })
            .collect();
        let l = self.add(format!("EDGE_LOOP('',({}))", oes.join(",")));
        let b = self.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        self.add(format!("ADVANCED_FACE('',(#{b}),#{surface},.T.)"))
    }
    /// The file of one closed solid of `faces`, in millimetres.
    pub fn solid(mut self, faces: &[usize]) -> String {
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format!("CLOSED_SHELL('',({}))", list.join(",")));
        let brep = self.add(format!("MANIFOLD_SOLID_BREP('part',#{shell})"));
        let n = self.0.len();
        self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{}))REPRESENTATION_CONTEXT('',''))",
            n + 2,
            n + 3,
            n + 4
        ));
        self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-3),#{},'','')",
            n + 3
        ));
        self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{brep}),#{})",
            n + 1
        ));
        let body: String = self
            .0
            .iter()
            .enumerate()
            .map(|(i, e)| format!("#{}={e};\n", i + 1))
            .collect();
        format!("{HEAD}{body}{TAIL}")
    }
}

/// A STEP point: its number.
pub fn step_point(w: &mut Entities, p: [f64; 3]) -> usize {
    w.add(format!(
        "CARTESIAN_POINT('',({:?},{:?},{:?}))",
        p[0], p[1], p[2]
    ))
}

/// A line edge between two vertices (given with their places) along an axis-aligned or any straight run.
pub fn step_line_edge(
    w: &mut Entities,
    (v1, p): (usize, [f64; 3]),
    (v2, q): (usize, [f64; 3]),
) -> usize {
    let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let dir = w.add(format!(
        "DIRECTION('',({:?},{:?},{:?}))",
        d[0] / len,
        d[1] / len,
        d[2] / len
    ));
    let vec = w.add(format!("VECTOR('',#{dir},{len:?})"));
    let origin = step_point(w, p);
    let line = w.add(format!("LINE('',#{origin},#{vec})"));
    w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{line},.T.)"))
}

/// A face of several bounds, each a loop of `(edge, orientation)` uses (the first the outer one).
pub fn step_face_with_bounds(
    w: &mut Entities,
    loops: &[&[(usize, bool)]],
    surface: usize,
    sense: bool,
) -> usize {
    let mut bounds = Vec::new();
    for (k, uses) in loops.iter().enumerate() {
        let oes: Vec<String> = uses
            .iter()
            .map(|&(e, o)| {
                format!(
                    "#{}",
                    w.add(format!(
                        "ORIENTED_EDGE('',*,*,#{e},.{}.)",
                        if o { "T" } else { "F" }
                    ))
                )
            })
            .collect();
        let l = w.add(format!("EDGE_LOOP('',({}))", oes.join(",")));
        let kind = if k == 0 {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        bounds.push(format!("#{}", w.add(format!("{kind}('',#{l},.T.)"))));
    }
    w.add(format!(
        "ADVANCED_FACE('',({}),#{surface},.{}.)",
        bounds.join(","),
        if sense { "T" } else { "F" }
    ))
}

/// The file's stated tolerance is 1e-5 mm, as Inventor writes it, not the builder's.
pub fn with_file_tolerance(text: String) -> String {
    text.replace("LENGTH_MEASURE(1.E-3)", "LENGTH_MEASURE(1.E-5)")
}

/// A 10 mm cube whose top is a cubic B-spline net with a raised middle (its boundary rows straight
/// at z = 10) and whose front top edge is split 0.0002 mm before its end, the short piece a cubic
/// on the knot range `knots`, its inner control points 0.002 mm above the face.
pub fn cube_with_short_edge_on_spline_top(knots: (f64, f64)) -> String {
    let l = 10.0_f64;
    let mut w = Entities::default();
    let corner = |i: usize| {
        [
            (i & 1) as f64 * l,
            ((i >> 1) & 1) as f64 * l,
            ((i >> 2) & 1) as f64 * l,
        ]
    };
    let verts: Vec<usize> = (0..8).map(|i| w.vertex(corner(i))).collect();
    let q = [l - 2e-4, 0.0, l];
    let vq = w.vertex(q);
    let mut edges = std::collections::HashMap::new();
    let mut edge = |w: &mut Entities, i: usize, j: usize| {
        let (a, b) = (i.min(j), i.max(j));
        let id = *edges
            .entry((a, b))
            .or_insert_with(|| step_line_edge(w, (verts[a], corner(a)), (verts[b], corner(b))));
        (id, i == a)
    };
    let e_long = step_line_edge(&mut w, (verts[4], corner(4)), (vq, q));
    let p5 = corner(5);
    // The net's row at y = 0 is straight at z = 10, with x running linearly in the first
    // parameter. The two inner control points lie `LIFT` above it, so the edge runs up to 1.5e-3 mm off
    // the face: further than SMLib tolerates, which is when it gives the edge's trim on [0, 1]
    // whatever the edge's own knot range is.
    const LIFT: f64 = 2e-3;
    let on_row = |t: f64, lift: f64| [q[0] + (p5[0] - q[0]) * t, 0.0, l + lift];
    let pts: Vec<usize> = [(0.0, 0.0), (0.2, LIFT), (0.7, LIFT), (1.0, 0.0)]
        .iter()
        .map(|(t, lift)| step_point(&mut w, on_row(*t, *lift)))
        .collect();
    let curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,(#{},#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(4,4),({:?},{:?}),.UNSPECIFIED.)",
        pts[0], pts[1], pts[2], pts[3], knots.0, knots.1
    ));
    let e_short = w.add(format!("EDGE_CURVE('',#{vq},#{},#{curve},.T.)", verts[5]));
    // The net: Greville abscissae of each direction's knots, the middle raised 2 mm.
    let greville = |kn: &[f64], mult: &[usize]| -> Vec<f64> {
        let u: Vec<f64> = kn
            .iter()
            .zip(mult)
            .flat_map(|(k, m)| std::iter::repeat_n(*k, *m))
            .collect();
        (0..u.len() - 4)
            .map(|i| ((u[i + 1] + u[i + 2] + u[i + 3]) / 3.0 - u[0]) / (u[u.len() - 1] - u[0]))
            .collect()
    };
    let (ku, mu) = ([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], [4usize, 1, 1, 1, 1, 4]);
    let (kv, mv) = ([-6.0, -3.0, 0.0, 7.5, 15.0, 21.0], [4usize, 2, 3, 1, 3, 4]);
    let (gu, gv) = (greville(&ku, &mu), greville(&kv, &mv));
    let rows: Vec<String> = gu
        .iter()
        .enumerate()
        .map(|(i, x)| {
            let row: Vec<String> = gv
                .iter()
                .enumerate()
                .map(|(j, y)| {
                    let inner = i > 0 && i + 1 < gu.len() && j > 0 && j + 1 < gv.len();
                    format!(
                        "#{}",
                        step_point(&mut w, [l * x, l * y, l + if inner { 2.0 } else { 0.0 }])
                    )
                })
                .collect();
            format!("({})", row.join(","))
        })
        .collect();
    let list = |a: &[f64]| {
        a.iter()
            .map(|x| format!("{x:?}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    let ints = |a: &[usize]| {
        a.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    };
    let top = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.F.,.F.,.F.,({}),({}),({}),({}),.UNSPECIFIED.)",
        rows.join(","),
        ints(&mu),
        ints(&mv),
        list(&ku),
        list(&kv)
    ));
    let plane = |w: &mut Entities, o: usize, n: [f64; 3], x: [f64; 3]| {
        let a = w.axis(corner(o), n, x);
        w.add(format!("PLANE('',#{a})"))
    };
    let mut faces = Vec::new();
    let planes = [
        (
            plane(&mut w, 0, [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]),
            vec![
                edge(&mut w, 0, 2),
                edge(&mut w, 2, 3),
                edge(&mut w, 3, 1),
                edge(&mut w, 1, 0),
            ],
        ),
        (
            plane(&mut w, 0, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            vec![
                edge(&mut w, 0, 1),
                edge(&mut w, 1, 5),
                (e_short, false),
                (e_long, false),
                edge(&mut w, 4, 0),
            ],
        ),
        (
            plane(&mut w, 2, [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            vec![
                edge(&mut w, 2, 6),
                edge(&mut w, 6, 7),
                edge(&mut w, 7, 3),
                edge(&mut w, 3, 2),
            ],
        ),
        (
            plane(&mut w, 0, [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            vec![
                edge(&mut w, 0, 4),
                edge(&mut w, 4, 6),
                edge(&mut w, 6, 2),
                edge(&mut w, 2, 0),
            ],
        ),
        (
            plane(&mut w, 1, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            vec![
                edge(&mut w, 1, 3),
                edge(&mut w, 3, 7),
                edge(&mut w, 7, 5),
                edge(&mut w, 5, 1),
            ],
        ),
    ];
    for (surface, uses) in &planes {
        faces.push(step_face_with_bounds(
            &mut w,
            &[uses.as_slice()],
            *surface,
            true,
        ));
    }
    let top_uses = [
        (e_long, true),
        (e_short, true),
        edge(&mut w, 5, 7),
        edge(&mut w, 7, 6),
        edge(&mut w, 6, 4),
    ];
    faces.push(step_face_with_bounds(&mut w, &[&top_uses[..]], top, true));
    with_file_tolerance(w.solid(&faces))
}

/// A stepped shaft (radius 6 up to z = 10, then 5.99 to z = 20) whose shoulder is a cone `eps`
/// radians short of flat, falling `0.01 · tan(eps)` over its 0.01 mm width.
pub fn shaft_with_flat_cone_shoulder(eps: f64) -> String {
    let (r_out, r_in) = (6.0_f64, 5.99_f64);
    let d = (r_out - r_in) * eps.det_tan();
    let mut w = Entities::default();
    let ring = |w: &mut Entities, r: f64, z: f64| {
        let v = w.vertex([r, 0.0, z]);
        let a = w.axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let c = w.add(format!("CIRCLE('',#{a},{r:?})"));
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
    };
    let (c0, c1, c2, c3) = (
        ring(&mut w, r_out, 0.0),
        ring(&mut w, r_out, 10.0),
        ring(&mut w, r_in, 10.0 - d),
        ring(&mut w, r_in, 20.0),
    );
    let place = |w: &mut Entities, z: f64| w.axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let down = w.axis([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let bottom_plane = w.add(format!("PLANE('',#{down})"));
    let (a0, a1, a2, a3) = (
        place(&mut w, 0.0),
        place(&mut w, 10.0),
        place(&mut w, 10.0 - d),
        place(&mut w, 20.0),
    );
    let cyl_out = w.add(format!("CYLINDRICAL_SURFACE('',#{a0},{r_out:?})"));
    let cone = w.add(format!(
        "CONICAL_SURFACE('',#{a1},{r_out:?},{:?})",
        std::f64::consts::FRAC_PI_2 - eps
    ));
    let cyl_in = w.add(format!("CYLINDRICAL_SURFACE('',#{a2},{r_in:?})"));
    let top_plane = w.add(format!("PLANE('',#{a3})"));
    let faces = [
        step_face_with_bounds(&mut w, &[&[(c0, false)]], bottom_plane, true),
        step_face_with_bounds(&mut w, &[&[(c0, true)], &[(c1, false)]], cyl_out, true),
        step_face_with_bounds(&mut w, &[&[(c1, true)], &[(c2, false)]], cone, false),
        step_face_with_bounds(&mut w, &[&[(c2, true)], &[(c3, false)]], cyl_in, true),
        step_face_with_bounds(&mut w, &[&[(c3, true)]], top_plane, true),
    ];
    with_file_tolerance(w.solid(&faces))
}

pub type P3 = [f64; 3];

/// The knots of a clamped cubic spline of `n` control points, its spans equal over `[a, b]`.
pub fn clamped_knots(n: usize, a: f64, b: f64) -> Vec<f64> {
    let spans = n - 3;
    let mut knots = vec![a; 4];
    knots.extend((1..spans).map(|i| a + (b - a) * i as f64 / spans as f64));
    knots.extend([b; 4]);
    knots
}

/// `text` with `entities` added at the end of its data section.
pub fn stating(text: &str, entities: &str) -> String {
    let at = text.rfind("ENDSEC;").unwrap();
    format!("{}{entities}{}", &text[..at], &text[at..])
}

/// A validation property on `target` (a `PRODUCT_DEFINITION_SHAPE` or a `SHAPE_ASPECT`) stating
/// a volume of `volume` mm³ and a centre at `centre` mm, numbered from #300.
pub fn volume_and_centre(target: u64, volume: f64, centre: [f64; 3]) -> String {
    let [x, y, z] = centre;
    format!(
        "#300=PROPERTY_DEFINITION('geometric validation property','volume and centre',#{target});\n\
         #301=REPRESENTATION('',(#302,#303),#5);\n\
         #302=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({volume:?}),#304);\n\
         #303=CARTESIAN_POINT('centre point',({x:?},{y:?},{z:?}));\n\
         #304=DERIVED_UNIT((#305));\n#305=DERIVED_UNIT_ELEMENT(#1,3.);\n\
         #306=PROPERTY_DEFINITION_REPRESENTATION(#300,#301);\n"
    )
}

/// STEP text written entity by entity for the import benchmarks: shells of planes and extruded
/// cubic B-splines, every face's normal out of its material (a void is its shell written `.F.`).
#[derive(Default)]
pub struct Synthetic {
    text: String,
    next: u64,
}

impl Synthetic {
    pub fn add(&mut self, body: impl std::fmt::Display) -> u64 {
        use std::fmt::Write as _;
        self.next += 1;
        let _ = writeln!(self.text, "#{}={body};", self.next);
        self.next
    }

    pub fn point(&mut self, p: [f64; 3]) -> u64 {
        self.add(format_args!(
            "CARTESIAN_POINT('',({:.9},{:.9},{:.9}))",
            p[0], p[1], p[2]
        ))
    }

    pub fn direction(&mut self, d: [f64; 3]) -> u64 {
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        self.add(format_args!(
            "DIRECTION('',({:.12},{:.12},{:.12}))",
            d[0] / l,
            d[1] / l,
            d[2] / l
        ))
    }

    pub fn plane(&mut self, at: [f64; 3], normal: [f64; 3], x: [f64; 3]) -> u64 {
        let (o, z, x) = (self.point(at), self.direction(normal), self.direction(x));
        let frame = self.add(format_args!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format_args!("PLANE('',#{frame})"))
    }

    pub fn vertex(&mut self, p: [f64; 3]) -> u64 {
        let p = self.point(p);
        self.add(format_args!("VERTEX_POINT('',#{p})"))
    }

    pub fn line_edge(&mut self, (va, pa): (u64, [f64; 3]), (vb, pb): (u64, [f64; 3])) -> u64 {
        let d = self.direction([pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]]);
        let v = self.add(format_args!("VECTOR('',#{d},1.)"));
        let o = self.point(pa);
        let l = self.add(format_args!("LINE('',#{o},#{v})"));
        self.add(format_args!("EDGE_CURVE('',#{va},#{vb},#{l},.T.)"))
    }

    /// A clamped cubic B-spline through `poles` as its control points, uniform knots.
    pub fn spline(&mut self, poles: &[[f64; 3]]) -> u64 {
        let ps: Vec<String> = poles
            .iter()
            .map(|p| format!("#{}", self.point(*p)))
            .collect();
        let spans = poles.len() - 3;
        let mults: Vec<String> = (0..=spans)
            .map(|i| if i == 0 || i == spans { "4" } else { "1" }.to_string())
            .collect();
        let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
        self.add(format_args!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
            ps.join(","),
            mults.join(","),
            knots.join(",")
        ))
    }

    pub fn face(&mut self, uses: &[(u64, bool)], surface: u64) -> u64 {
        let oes: Vec<String> = uses
            .iter()
            .map(|(e, forward)| {
                format!(
                    "#{}",
                    self.add(format_args!(
                        "ORIENTED_EDGE('',*,*,#{e},{})",
                        if *forward { ".T." } else { ".F." }
                    ))
                )
            })
            .collect();
        let l = self.add(format_args!("EDGE_LOOP('',({}))", oes.join(",")));
        let b = self.add(format_args!("FACE_OUTER_BOUND('',#{l},.T.)"));
        self.add(format_args!("ADVANCED_FACE('',(#{b}),#{surface},.T.)"))
    }

    /// A closed shell over `sides` pieces round (`cx`, `cy`) from `z0` to `z1`: each side a plane
    /// (`poles` 0) or an extruded cubic B-spline of `poles` control points, its outline `radius`
    /// out with `waves` waves of a tenth of it.
    pub fn prism(
        &mut self,
        [cx, cy]: [f64; 2],
        radius: f64,
        sides: usize,
        poles: usize,
        waves: f64,
        [z0, z1]: [f64; 2],
    ) -> u64 {
        let at = |t: f64, z: f64| {
            let r = radius * (1.0 + 0.1 * (waves * t).det_sin());
            [cx + r * t.det_cos(), cy + r * t.det_sin(), z]
        };
        let corner = |i: usize| std::f64::consts::TAU * i as f64 / sides as f64;
        let bottom: Vec<(u64, [f64; 3])> = (0..sides)
            .map(|i| (self.vertex(at(corner(i), z0)), at(corner(i), z0)))
            .collect();
        let top: Vec<(u64, [f64; 3])> = (0..sides)
            .map(|i| (self.vertex(at(corner(i), z1)), at(corner(i), z1)))
            .collect();
        let ring = |s: &mut Self, ends: &[(u64, [f64; 3])], z: f64| -> Vec<(u64, Option<u64>)> {
            (0..sides)
                .map(|i| {
                    let (a, b) = (ends[i], ends[(i + 1) % sides]);
                    if poles == 0 {
                        (s.line_edge(a, b), None)
                    } else {
                        let pts: Vec<[f64; 3]> = (0..poles)
                            .map(|m| {
                                at(
                                    corner(i)
                                        + (corner(i + 1) - corner(i)) * m as f64
                                            / (poles - 1) as f64,
                                    z,
                                )
                            })
                            .collect();
                        let c = s.spline(&pts);
                        (
                            s.add(format_args!("EDGE_CURVE('',#{},#{},#{c},.T.)", a.0, b.0)),
                            Some(c),
                        )
                    }
                })
                .collect()
        };
        let low = ring(self, &bottom, z0);
        let high = ring(self, &top, z1);
        let up: Vec<u64> = (0..sides)
            .map(|i| self.line_edge(bottom[i], top[i]))
            .collect();
        let mut faces = Vec::new();
        for i in 0..sides {
            let j = (i + 1) % sides;
            let surface = match low[i].1 {
                Some(c) => {
                    let d = self.direction([0.0, 0.0, 1.0]);
                    let v = self.add(format_args!("VECTOR('',#{d},{:.9})", z1 - z0));
                    self.add(format_args!("SURFACE_OF_LINEAR_EXTRUSION('',#{c},#{v})"))
                }
                None => {
                    let (p, q) = (bottom[i].1, bottom[j].1);
                    let mid = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), z0];
                    self.plane(mid, [q[1] - p[1], p[0] - q[0], 0.0], [0.0, 0.0, 1.0])
                }
            };
            faces.push(self.face(
                &[
                    (low[i].0, true),
                    (up[j], true),
                    (high[i].0, false),
                    (up[i], false),
                ],
                surface,
            ));
        }
        let lid = self.plane([cx, cy, z1], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let uses: Vec<(u64, bool)> = high.iter().map(|e| (e.0, true)).collect();
        faces.push(self.face(&uses, lid));
        let floor = self.plane([cx, cy, z0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let uses: Vec<(u64, bool)> = low.iter().rev().map(|e| (e.0, false)).collect();
        faces.push(self.face(&uses, floor));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")))
    }

    /// A solid with `n` × `n` cavities 10 mm apart: its outer shell a prism of `outer` sides and
    /// control points per side, `n` × 10 mm out from the grid's middle; each cavity one of
    /// `cavity`'s, 3 mm out ([`Synthetic::prism`]; 0 control points for planes).
    pub fn voided_block(
        &mut self,
        at: [f64; 2],
        n: usize,
        outer: [usize; 2],
        cavity: [usize; 2],
    ) -> u64 {
        let size = 10.0 * n as f64;
        let shell = self.prism(
            [at[0] + 0.5 * size, at[1] + 0.5 * size],
            size,
            outer[0],
            outer[1],
            11.0,
            [0.0, 20.0],
        );
        let mut voids = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let centre = [
                    at[0] + 10.0 * (i as f64 + 0.5),
                    at[1] + 10.0 * (j as f64 + 0.5),
                ];
                let inner = self.prism(centre, 3.0, cavity[0], cavity[1], 7.0, [5.0, 15.0]);
                voids.push(format!(
                    "#{}",
                    self.add(format_args!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"))
                ));
            }
        }
        self.add(format_args!(
            "BREP_WITH_VOIDS('',#{shell},({}))",
            voids.join(",")
        ))
    }

    /// A clamped B-spline curve of `degree` on `poles`, uniform knots.
    pub fn spline_of_degree(&mut self, poles: &[[f64; 3]], degree: usize) -> u64 {
        let ps: Vec<String> = poles
            .iter()
            .map(|p| format!("#{}", self.point(*p)))
            .collect();
        let (mults, knots) = Self::clamped_knots(poles.len(), degree);
        self.add(format_args!("B_SPLINE_CURVE_WITH_KNOTS('',{degree},({}),.UNSPECIFIED.,.F.,.F.,({mults}),({knots}),.UNSPECIFIED.)", ps.join(",")))
    }

    /// A clamped uniform knot vector over `count` control points of `degree`, as STEP writes it:
    /// its multiplicities and its distinct knots.
    pub fn clamped_knots(count: usize, degree: usize) -> (String, String) {
        let spans = count - degree;
        let mults: Vec<String> = (0..=spans)
            .map(|i| if i == 0 || i == spans { degree + 1 } else { 1 }.to_string())
            .collect();
        let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
        (mults.join(","), knots.join(","))
    }

    /// A block `length` x 10 x 10 mm from the origin whose top is one B-spline surface of
    /// `poles` x 2 control points (`degree` along x, 1 across), its poles a millimetre apart
    /// along x at height `top(x)`; the other five faces planes, the top's two long edges
    /// B-spline curves on its poles. `length` is `poles - 1`.
    pub fn spline_lid_block(
        &mut self,
        poles: usize,
        degree: usize,
        top: impl Fn(f64) -> f64,
    ) -> u64 {
        let length = (poles - 1) as f64;
        let (z0, z1) = (top(0.0), top(length));
        let corners = [
            [0.0, 0.0, 0.0],
            [length, 0.0, 0.0],
            [length, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ];
        let lids = [
            [0.0, 0.0, z0],
            [length, 0.0, z1],
            [length, 10.0, z1],
            [0.0, 10.0, z0],
        ];
        let low: Vec<(u64, [f64; 3])> = corners.iter().map(|p| (self.vertex(*p), *p)).collect();
        let high: Vec<(u64, [f64; 3])> = lids.iter().map(|p| (self.vertex(*p), *p)).collect();
        let [a, b, c, d] = [low[0], low[1], low[2], low[3]];
        let [ta, tb, tc, td] = [high[0], high[1], high[2], high[3]];
        let row = |y: f64| -> Vec<[f64; 3]> {
            (0..poles).map(|i| [i as f64, y, top(i as f64)]).collect()
        };
        let (front_poles, back_poles) = (row(0.0), row(10.0));
        let front_curve = self.spline_of_degree(&front_poles, degree);
        let back_curve = self.spline_of_degree(&back_poles, degree);
        let front = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{front_curve},.T.)",
            ta.0, tb.0
        ));
        let back = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{back_curve},.T.)",
            td.0, tc.0
        ));
        let (ab, bc, dc, da) = (
            self.line_edge(a, b),
            self.line_edge(b, c),
            self.line_edge(d, c),
            self.line_edge(d, a),
        );
        let (a_up, b_up, c_up, d_up) = (
            self.line_edge(a, ta),
            self.line_edge(b, tb),
            self.line_edge(c, tc),
            self.line_edge(d, td),
        );
        let (top_left, top_right) = (self.line_edge(ta, td), self.line_edge(tb, tc));
        let ids = |s: &mut Self, ps: &[[f64; 3]]| -> Vec<String> {
            ps.iter().map(|p| format!("#{}", s.point(*p))).collect()
        };
        let rows: Vec<String> = ids(self, &front_poles)
            .iter()
            .zip(ids(self, &back_poles))
            .map(|(f, k)| format!("({f},{k})"))
            .collect();
        let (mults, knots) = Self::clamped_knots(poles, degree);
        let lid = self.add(format_args!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',{degree},1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({mults}),(2,2),({knots}),(0.,1.),.UNSPECIFIED.)",
            rows.join(",")
        ));
        let mut faces = vec![self.face(
            &[
                (front, true),
                (top_right, true),
                (back, false),
                (top_left, false),
            ],
            lid,
        )];
        let floor = self.plane([0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(&[(da, false), (dc, true), (bc, false), (ab, false)], floor));
        let near = self.plane([0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(ab, true), (b_up, true), (front, false), (a_up, false)],
            near,
        ));
        let far = self.plane([0.0, 10.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(d_up, true), (back, true), (c_up, false), (dc, false)],
            far,
        ));
        let left = self.plane([0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[(a_up, true), (top_left, true), (d_up, false), (da, true)],
            left,
        ));
        let right = self.plane([length, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[(bc, true), (c_up, true), (top_right, false), (b_up, false)],
            right,
        ));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")));
        self.add(format_args!("MANIFOLD_SOLID_BREP('spline lid',#{shell})"))
    }

    /// A block 100 x 50 mm from the origin under the top z = 10 + 0.003 x², written as one
    /// B-spline surface (degree 2 along x, 1 across, 3 x 2 control points) split into two faces by
    /// one edge from (0, y₀) to (100, y₁) across it: a clamped uniform cubic B-spline of `poles`
    /// control points with x(t) = t and z(t) = 10 + 0.003 t² exactly (control x the Greville
    /// abscissae, control z the blossom of t²), so it lies on the top, and y(t) the spline on
    /// 25 + 10 sin(2π · 2 x / 100) at those abscissae, so its trim on the top is curved. The
    /// bottom and the four walls are planes; the top's edges at y = 0 and 50 quadratic Béziers.
    pub fn split_top_block(&mut self, poles: usize) -> u64 {
        self.rippled_split_top_block(poles, 0.0)
    }

    /// [`Self::split_top_block`] with every other control point of the splitting edge moved
    /// `ripple` along y. The top runs straight along y, so the edge still lies on it.
    pub fn rippled_split_top_block(&mut self, poles: usize, ripple: f64) -> u64 {
        let (l, w, h, c) = (100.0_f64, 50.0_f64, 10.0_f64, 0.003_f64);
        let top = |x: f64| h + c * x * x;
        let spans = poles - 3;
        let knot = |i: usize| l * (i.saturating_sub(3).min(spans)) as f64 / spans as f64;
        let wavy: Vec<[f64; 3]> = (0..poles)
            .map(|i| {
                let (a, b, k) = (knot(i + 1), knot(i + 2), knot(i + 3));
                let (x, x2) = ((a + b + k) / 3.0, (a * b + a * k + b * k) / 3.0);
                let side = if i % 2 == 0 { 0.0 } else { ripple };
                [
                    x,
                    25.0 + 10.0 * (2.0 * std::f64::consts::TAU * x / l).det_sin() + side,
                    h + c * x2,
                ]
            })
            .collect();
        let (p, q) = ([0.0, wavy[0][1], top(0.0)], [l, wavy[poles - 1][1], top(l)]);
        let pts = [
            [0.0, 0.0, 0.0],
            [l, 0.0, 0.0],
            [l, w, 0.0],
            [0.0, w, 0.0],
            [0.0, 0.0, top(0.0)],
            [l, 0.0, top(l)],
            [l, w, top(l)],
            [0.0, w, top(0.0)],
            p,
            q,
        ];
        let v: Vec<(u64, [f64; 3])> = pts.iter().map(|p| (self.vertex(*p), *p)).collect();
        let [a0, b0, c0, d0, a, b, cc, d, p, q] =
            [v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9]];
        let (a0b0, b0c0, c0d0, d0a0) = (
            self.line_edge(a0, b0),
            self.line_edge(b0, c0),
            self.line_edge(c0, d0),
            self.line_edge(d0, a0),
        );
        let (a0a, b0b, c0c, d0d) = (
            self.line_edge(a0, a),
            self.line_edge(b0, b),
            self.line_edge(c0, cc),
            self.line_edge(d0, d),
        );
        let (bq, qc, dp, pa) = (
            self.line_edge(b, q),
            self.line_edge(q, cc),
            self.line_edge(d, p),
            self.line_edge(p, a),
        );
        let parabola = |s: &mut Self, (va, pa): (u64, [f64; 3]), (vb, _): (u64, [f64; 3])| {
            let y = pa[1];
            let curve = s.spline_of_degree(&[[0.0, y, h], [l / 2.0, y, h], [l, y, top(l)]], 2);
            s.add(format_args!("EDGE_CURVE('',#{va},#{vb},#{curve},.T.)"))
        };
        let (ab, dc) = (parabola(self, a, b), parabola(self, d, cc));
        let wavy_curve = self.spline_of_degree(&wavy, 3);
        let pq = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{wavy_curve},.T.)",
            p.0, q.0
        ));
        let net = [
            [0.0, 0.0, h],
            [0.0, w, h],
            [l / 2.0, 0.0, h],
            [l / 2.0, w, h],
            [l, 0.0, top(l)],
            [l, w, top(l)],
        ]
        .map(|p| self.point(p));
        let lid = self.add(format_args!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#{},#{}),(#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            net[0], net[1], net[2], net[3], net[4], net[5]
        ));
        let mut faces = vec![
            self.face(&[(bq, true), (pq, false), (pa, true), (ab, true)], lid),
            self.face(&[(dp, true), (pq, true), (qc, true), (dc, false)], lid),
        ];
        let floor = self.plane(a0.1, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(d0a0, false), (c0d0, false), (b0c0, false), (a0b0, false)],
            floor,
        ));
        let front = self.plane(a0.1, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(a0b0, true), (b0b, true), (ab, false), (a0a, false)],
            front,
        ));
        let back = self.plane(d0.1, [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
        faces.push(self.face(&[(d0d, true), (dc, true), (c0c, false), (c0d0, true)], back));
        let left = self.plane(a0.1, [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
        faces.push(self.face(
            &[
                (a0a, true),
                (pa, false),
                (dp, false),
                (d0d, false),
                (d0a0, true),
            ],
            left,
        ));
        let right = self.plane(b0.1, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[
                (b0c0, true),
                (c0c, true),
                (qc, false),
                (bq, false),
                (b0b, false),
            ],
            right,
        ));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")));
        self.add(format_args!("MANIFOLD_SOLID_BREP('split top',#{shell})"))
    }

    /// Like [`Self::split_top_block`], but the splitting edge is a rational cubic B-spline of
    /// `3 * spans + 1` control points (C0 Bézier spans with alternating Möbius weights
    /// `[1, α, α², α³]` / `[α³, α², α, 1]`, which reparameterise each span without moving it off
    /// the top surface z = 10 + 0.003 x²). `spans = 1_728` gives 5,185 control points (#28105).
    pub fn rational_split_top_block(&mut self, spans: usize) -> u64 {
        let (l, w, h, c) = (100.0_f64, 50.0_f64, 10.0_f64, 0.003_f64);
        let top = |x: f64| h + c * x * x;
        let alpha = 1.2_f64;
        let even_w = [1.0, alpha, alpha * alpha, alpha * alpha * alpha];
        let odd_w = [even_w[3], even_w[2], even_w[1], even_w[0]];
        let mut poles = Vec::with_capacity(3 * spans + 1);
        let mut weights = Vec::with_capacity(3 * spans + 1);
        for k in 0..spans {
            let (a, b) = (
                l * k as f64 / spans as f64,
                l * (k + 1) as f64 / spans as f64,
            );
            let xs = [a, (2.0 * a + b) / 3.0, (a + 2.0 * b) / 3.0, b];
            let x2s = [
                a * a,
                (a * a + 2.0 * a * b) / 3.0,
                (2.0 * a * b + b * b) / 3.0,
                b * b,
            ];
            let ws = if k % 2 == 0 { even_w } else { odd_w };
            let start = usize::from(k > 0);
            for j in start..4 {
                let x = xs[j];
                poles.push([
                    x,
                    25.0 + 10.0 * (2.0 * std::f64::consts::TAU * x / l).det_sin(),
                    h + c * x2s[j],
                ]);
                weights.push(ws[j]);
            }
        }
        let (p, q) = (
            [0.0, poles[0][1], top(0.0)],
            [l, poles[poles.len() - 1][1], top(l)],
        );
        let pts = [
            [0.0, 0.0, 0.0],
            [l, 0.0, 0.0],
            [l, w, 0.0],
            [0.0, w, 0.0],
            [0.0, 0.0, top(0.0)],
            [l, 0.0, top(l)],
            [l, w, top(l)],
            [0.0, w, top(0.0)],
            p,
            q,
        ];
        let v: Vec<(u64, [f64; 3])> = pts.iter().map(|p| (self.vertex(*p), *p)).collect();
        let [a0, b0, c0, d0, a, b, cc, d, p, q] =
            [v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9]];
        let (a0b0, b0c0, c0d0, d0a0) = (
            self.line_edge(a0, b0),
            self.line_edge(b0, c0),
            self.line_edge(c0, d0),
            self.line_edge(d0, a0),
        );
        let (a0a, b0b, c0c, d0d) = (
            self.line_edge(a0, a),
            self.line_edge(b0, b),
            self.line_edge(c0, cc),
            self.line_edge(d0, d),
        );
        let (bq, qc, dp, pa) = (
            self.line_edge(b, q),
            self.line_edge(q, cc),
            self.line_edge(d, p),
            self.line_edge(p, a),
        );
        let parabola = |s: &mut Self, (va, pa): (u64, [f64; 3]), (vb, _): (u64, [f64; 3])| {
            let y = pa[1];
            let curve = s.spline_of_degree(&[[0.0, y, h], [l / 2.0, y, h], [l, y, top(l)]], 2);
            s.add(format_args!("EDGE_CURVE('',#{va},#{vb},#{curve},.T.)"))
        };
        let (ab, dc) = (parabola(self, a, b), parabola(self, d, cc));
        let ps: Vec<String> = poles
            .iter()
            .map(|pt| format!("#{}", self.point(*pt)))
            .collect();
        let mults: Vec<String> = (0..=spans)
            .map(|i| if i == 0 || i == spans { "4" } else { "3" }.to_string())
            .collect();
        let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
        let ws: Vec<String> = weights
            .iter()
            .map(|weight| format!("{weight:.16}"))
            .collect();
        let wavy_curve = self.add(format_args!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(3,({}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS(({}),({}),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
            ps.join(","),
            mults.join(","),
            knots.join(","),
            ws.join(","),
        ));
        let pq = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{wavy_curve},.T.)",
            p.0, q.0
        ));
        let net = [
            [0.0, 0.0, h],
            [0.0, w, h],
            [l / 2.0, 0.0, h],
            [l / 2.0, w, h],
            [l, 0.0, top(l)],
            [l, w, top(l)],
        ]
        .map(|p| self.point(p));
        let lid = self.add(format_args!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#{},#{}),(#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            net[0], net[1], net[2], net[3], net[4], net[5]
        ));
        let mut faces = vec![
            self.face(&[(bq, true), (pq, false), (pa, true), (ab, true)], lid),
            self.face(&[(dp, true), (pq, true), (qc, true), (dc, false)], lid),
        ];
        let floor = self.plane(a0.1, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(d0a0, false), (c0d0, false), (b0c0, false), (a0b0, false)],
            floor,
        ));
        let front = self.plane(a0.1, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(a0b0, true), (b0b, true), (ab, false), (a0a, false)],
            front,
        ));
        let back = self.plane(d0.1, [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
        faces.push(self.face(&[(d0d, true), (dc, true), (c0c, false), (c0d0, true)], back));
        let left = self.plane(a0.1, [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
        faces.push(self.face(
            &[
                (a0a, true),
                (pa, false),
                (dp, false),
                (d0d, false),
                (d0a0, true),
            ],
            left,
        ));
        let right = self.plane(b0.1, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[
                (b0c0, true),
                (c0c, true),
                (qc, false),
                (bq, false),
                (b0b, false),
            ],
            right,
        ));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")));
        self.add(format_args!(
            "MANIFOLD_SOLID_BREP('rational split top',#{shell})"
        ))
    }

    /// The file: every item in one shape representation, in millimetres.
    pub fn file(mut self, items: &[u64]) -> String {
        let l = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let a = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let s = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
        let u = self.add(format_args!("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#{l},'distance_accuracy_value','')"));
        let c = self.add(format_args!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{l},#{a},#{s}))REPRESENTATION_CONTEXT('',''))"
        ));
        let list: Vec<String> = items.iter().map(|i| format!("#{i}")).collect();
        self.add(format_args!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{c})",
            list.join(",")
        ));
        format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('synthetic','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.text
        )
    }
}

/// Exact circular rims on a rational periodic wall exercise seam splitting with
/// the circle's quarter-arc parameter, independently of the wall's parameter.
pub fn rational_seam_end_tube_file() -> String {
    let mut w = Entities::default();
    let (r0, r1, h) = (4.0, 1.0, 14.0);
    let angle = -1e-6_f64;
    let section = |w: &mut Entities, r: f64, z: f64, a: f64| {
        let half = [-r, 0.0, z];
        let seam = [r * a.det_cos(), r * a.det_sin(), z];
        let (vh, vs) = (w.vertex(half), w.vertex(seam));
        let axis = w.axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
        let circle = w.add(format!("CIRCLE('',#{axis},{r:?})"));
        let upper = w.add(format!("EDGE_CURVE('',#{vh},#{vs},#{circle},.T.)"));
        let lower = w.add(format!("EDGE_CURVE('',#{vs},#{vh},#{circle},.T.)"));
        (vh, vs, half, seam, upper, lower)
    };
    let (bh, bs, bp, bq, bu, bl) = section(&mut w, r0, 0.0, 0.0);
    let (th, ts, tp, tq, tu, tl) = section(&mut w, r1, h, angle);
    let line = |w: &mut Entities, a: P3, b: P3, va: usize, vb: usize| {
        let points = [a, b];
        let ids = points
            .iter()
            .map(|p| {
                format!(
                    "#{}",
                    w.add(format!(
                        "CARTESIAN_POINT('',({:?},{:?},{:?}))",
                        p[0], p[1], p[2]
                    ))
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let c = w.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',1,({ids}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)"));
        w.add(format!("EDGE_CURVE('',#{va},#{vb},#{c},.T.)"))
    };
    let half = line(&mut w, bp, tp, bh, th);
    let seam = line(&mut w, bq, tq, bs, ts);
    let q = std::f64::consts::FRAC_1_SQRT_2;
    let circle = [
        (1., 0., 1.),
        (1., 1., q),
        (0., 1., 1.),
        (-1., 1., q),
        (-1., 0., 1.),
        (-1., -1., q),
        (0., -1., 1.),
        (1., -1., q),
        (1., 0., 1.),
    ];
    let mut rows = Vec::new();
    let mut weights = Vec::new();
    for (x, y, weight) in circle {
        let a = w.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},0.))",
            r0 * x,
            r0 * y
        ));
        let b = w.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{h:?}))",
            r1 * x,
            r1 * y
        ));
        rows.push(format!("(#{a},#{b})"));
        weights.push(format!("({weight:?},{weight:?})"));
    }
    let surface = w.add(format!("(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.T.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",rows.join(","),weights.join(",")));
    let lo = w.face(
        &[(bl, true), (half, true), (tl, false), (seam, false)],
        surface,
    );
    let hi = w.face(
        &[(bu, true), (seam, true), (tu, false), (half, false)],
        surface,
    );
    let ba = w.axis([0., 0., 0.], [0., 0., -1.], [1., 0., 0.]);
    let bs = w.add(format!("PLANE('',#{ba})"));
    let bottom = w.face(&[(bu, false), (bl, false)], bs);
    let ta = w.axis([0., 0., h], [0., 0., 1.], [1., 0., 0.]);
    let ts = w.add(format!("PLANE('',#{ta})"));
    let top = w.face(&[(tl, true), (tu, true)], ts);
    w.solid(&[lo, hi, bottom, top])
}

/// A closed polyhedron as a STEP file: planar faces, each a cycle of corner indices counter-
/// clockwise seen from outside, straight edges shared once, in a context stating `uncertainty` mm
/// (the one body is `#9000`, named `name`).
pub fn polyhedron_file(
    name: &str,
    corners: &[[f64; 3]],
    cycles: &[&[usize]],
    uncertainty: f64,
) -> String {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let unit = |a: [f64; 3]| {
        let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        [a[0] / n, a[1] / n, a[2] / n]
    };
    let f = |x: f64| format!("{x:.17E}");
    let xyz = |p: [f64; 3]| format!("({},{},{})", f(p[0]), f(p[1]), f(p[2]));
    let mut t = String::from(HEAD);
    // Vertices #100 + i (points #200 + i).
    for (i, p) in corners.iter().enumerate() {
        t += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=VERTEX_POINT('',#{});\n",
            200 + i,
            xyz(*p),
            100 + i,
            200 + i
        );
    }
    // Edges: one per unordered pair, in the direction of its first use.
    let mut edge_of: std::collections::BTreeMap<(usize, usize), (usize, bool)> =
        std::collections::BTreeMap::new();
    let mut next = 0usize;
    for cycle in cycles {
        for k in 0..cycle.len() {
            let (a, b) = (cycle[k], cycle[(k + 1) % cycle.len()]);
            if edge_of.contains_key(&(a, b)) || edge_of.contains_key(&(b, a)) {
                continue;
            }
            let (p, q) = (corners[a], corners[b]);
            let d = unit(sub(q, p));
            let base = 1000 + 10 * next;
            t += &format!(
                "#{base}=DIRECTION('',{});\n#{}=VECTOR('',#{base},1.);\n#{}=LINE('',#{},#{});\n",
                xyz(d),
                base + 1,
                base + 2,
                200 + a,
                base + 1
            );
            t += &format!(
                "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
                base + 3,
                100 + a,
                100 + b,
                base + 2
            );
            edge_of.insert((a, b), (base + 3, true));
            next += 1;
        }
    }
    let mut faces = Vec::new();
    for (fi, cycle) in cycles.iter().enumerate() {
        let base = 5000 + 100 * fi;
        let o = corners[cycle[0]];
        let x = unit(sub(corners[cycle[1]], o));
        let z = unit(cross(x, sub(corners[cycle[cycle.len() - 1]], o)));
        let mut oes = Vec::new();
        for k in 0..cycle.len() {
            let (a, b) = (cycle[k], cycle[(k + 1) % cycle.len()]);
            let (edge, forward) = match edge_of.get(&(a, b)) {
                Some(&(e, _)) => (e, true),
                None => (edge_of[&(b, a)].0, false),
            };
            t += &format!(
                "#{}=ORIENTED_EDGE('',*,*,#{edge},{});\n",
                base + k,
                if forward { ".T." } else { ".F." }
            );
            oes.push(format!("#{}", base + k));
        }
        let n = cycle.len();
        t += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + n,
            oes.join(","),
            base + n + 1,
            base + n
        );
        t += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=DIRECTION('',{});\n#{}=DIRECTION('',{});\n#{}=AXIS2_PLACEMENT_3D('',#{},#{},#{});\n#{}=PLANE('',#{});\n",
            base + n + 2,
            xyz(o),
            base + n + 3,
            xyz(z),
            base + n + 4,
            xyz(x),
            base + n + 5,
            base + n + 2,
            base + n + 3,
            base + n + 4,
            base + n + 6,
            base + n + 5
        );
        t += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},.T.);\n",
            base + n + 7,
            base + n + 1,
            base + n + 6
        );
        faces.push(format!("#{}", base + n + 7));
    }
    t += &format!(
        "#9100=CLOSED_SHELL('',({}));\n#9000=MANIFOLD_SOLID_BREP('{name}',#9100);\n",
        faces.join(",")
    );
    t += "#9200=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#9000),#9300);\n";
    t += &context(9300, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))").replace(
        "LENGTH_MEASURE(1.E-6)",
        &format!("LENGTH_MEASURE({uncertainty:?})"),
    );
    t += TAIL;
    t
}

/// The hair-step box (SolidCraft's `hair_step_body`): a 10 mm cube whose top is two planes, the
/// half at y > 5 raised by `step` (a riser face between them), in a file stating `tol` mm.
pub fn hair_step_file(step: f64, tol: f64) -> String {
    let h = 10.0 + step;
    let corners = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 5.0, 10.0],
        [0.0, 5.0, 10.0],
        [0.0, 5.0, h],
        [10.0, 5.0, h],
        [10.0, 10.0, h],
        [0.0, 10.0, h],
    ];
    let cycles: [&[usize]; 8] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[7, 6, 9, 8],
        &[8, 9, 10, 11],
        &[0, 1, 5, 4],
        &[2, 3, 11, 10],
        &[1, 2, 10, 9, 6, 5],
        &[0, 4, 7, 8, 11, 3],
    ];
    polyhedron_file("Hair", &corners, &cycles, tol)
}
