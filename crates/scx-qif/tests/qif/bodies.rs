// Written for solidcorex. Apache-2.0.
//! The bodies the tests write.

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeUse, Face, LoopRecord, ShellRecord};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::blend::Section;

pub type V = [f64; 3];

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

pub fn frame(o: V, z: V, x: V) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// A frame with no axis along the model's.
pub fn tilted() -> Frame {
    frame([0.5, -1.0, 2.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0])
}

pub fn block(lo: V, size: V) -> Brep {
    block_at(&frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), size)
}

pub fn block_at(f: &Frame, size: V) -> Brep {
    run(|cx| scx_make::block(f, size.map(mm), cx)).unwrap().body
}

pub fn cylinder(f: &Frame, r: f64, h: f64) -> Brep {
    run(|cx| scx_make::cylinder(f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

pub fn cone(f: &Frame, r: [f64; 2], h: f64) -> Brep {
    run(|cx| scx_make::cone(f, r.map(mm), mm(h), cx))
        .unwrap()
        .body
}

pub fn ball(f: &Frame, r: f64) -> Brep {
    run(|cx| scx_make::sphere(f, mm(r), cx)).unwrap().body
}

pub fn torus(f: &Frame, major: f64, minor: f64) -> Brep {
    run(|cx| scx_make::torus(f, mm(major), mm(minor), cx))
        .unwrap()
        .body
}

pub fn cut(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge of `b` whose middle is nearest `q`.
pub fn edge_at(b: &Brep, q: V) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let far = |e: &scx_brep::Edge<'_>| {
        let [a, b] = [e.start().point(), e.end().point()];
        (a.midpoint(b) - q).length()
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

/// A plate 40 x 30 x 10 with a hole of radius 4 through its middle and one upright edge rounded
/// by 5.
pub fn plate() -> Brep {
    let up = frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let drilled = cut(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &cylinder(&up, 4.0, 12.0),
    );
    let ask = BlendAsk {
        edges: vec![edge_at(&drilled, [0.0, 0.0, 5.0])],
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    run(|cx| blend(&drilled, &[ask], cx)).unwrap().done.body
}

/// A cylinder of radius 3 cut off by a plane at 45 degrees: a face bounded by an ellipse.
pub fn mitred() -> Brep {
    let pin = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        3.0,
        20.0,
    );
    let slope = frame([0.0, -10.0, 10.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]);
    let f = Frame::new(
        slope.origin() - *slope.x() * 20.0 - slope.y() * 10.0,
        *slope.z(),
        *slope.x(),
    )
    .unwrap();
    let tool = run(|cx| scx_make::block(&f, [40.0, 60.0, 30.0].map(mm), cx))
        .unwrap()
        .body;
    cut(&pin, &tool)
}

/// A block 10 x 10 x 10 with a closed cavity 4 x 4 x 4 in its middle.
pub fn hollow() -> Brep {
    cut(&block([0.0; 3], [10.0; 3]), &block([3.0; 3], [4.0; 3]))
}

/// `body` with no material: a closed surface.
pub fn emptied(body: &Brep) -> Brep {
    let solid: Vec<_> = body.regions().filter(|r| r.is_solid()).collect();
    let mut draft = body.edit();
    for r in solid {
        draft.region_mut(r.id()).unwrap().solid = false;
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The face of `body` that `which` finds, alone as a sheet; `outside` for all of its surface
/// but the piece it was, which is a face without an outer loop that nothing bounds.
pub fn alone(body: &Brep, which: impl Fn(&Face<'_>) -> bool, outside: bool) -> Brep {
    let face = body.faces().find(which).unwrap();
    let edges: Vec<_> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    let vertices: Vec<_> = body
        .edges()
        .filter(|e| edges.contains(&e.id()))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    let void = body.regions().find(|r| r.is_outside()).unwrap().id();
    let mut draft = body.edit();
    let shell = draft.add_shell(ShellRecord::new(void)).unwrap();
    for f in body.faces().filter(|f| f.id() != face.id()) {
        draft.remove_face(f.id()).unwrap();
    }
    for e in body.edges().filter(|e| !edges.contains(&e.id())) {
        draft.remove_edge(e.id()).unwrap();
    }
    for v in body.vertices().filter(|v| !vertices.contains(&v.id())) {
        draft.remove_vertex(v.id()).unwrap();
    }
    let record = draft.face_mut(face.id()).unwrap();
    record.sides = [shell; 2];
    if outside {
        for l in &mut record.loops {
            let back = l.uses.iter().rev();
            let back = back.map(|u| EdgeUse::new(u.edge, u.sense.reversed(), u.geom.clone()));
            *l = LoopRecord::new(back.collect());
        }
        for e in &edges {
            for fin in &mut draft.adjacency_mut(*e).unwrap().fins {
                fin.sense = fin.sense.reversed();
            }
        }
    }
    for r in body.regions() {
        for s in r.shells() {
            draft.remove_shell(s.id()).unwrap();
        }
        if r.id() != void {
            draft.remove_region(r.id()).unwrap();
        }
    }
    draft.finish(&Document::default()).unwrap().0
}

/// A sheet of one rational spline patch, 3 control points along u and 2 along v.
pub fn patch() -> Brep {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 1.0],
        [5.0, 0.0, 4.0],
        [5.0, 10.0, 6.0],
        [10.0, 0.0, 0.0],
        [10.0, 12.0, 0.0],
    ];
    let weights = vec![1.0, 1.0, 2.0, 2.0, 1.0, 1.0];
    let s = NurbsSurface::new(
        ku,
        kv,
        Net::new(3, 2, net).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap();
    run(|cx| scx_make::nurbs_sheet(s, None, cx)).unwrap().body
}

/// Every kind of curve and surface the writer has a form for, with the kind of `Body` written.
pub fn all() -> Vec<(&'static str, Brep, &'static str)> {
    let f = tilted();
    vec![
        ("block", block([1.0, 2.0, 3.0], [10.0, 20.0, 30.0]), "SOLID"),
        ("cylinder", cylinder(&f, 2.0, 5.0), "SOLID"),
        ("frustum", cone(&f, [3.0, 1.0], 4.0), "SOLID"),
        ("widening", cone(&f, [1.0, 3.0], 4.0), "SOLID"),
        ("cone", cone(&f, [3.0, 0.0], 4.0), "SOLID"),
        ("ball", ball(&f, 2.5), "SOLID"),
        ("torus", torus(&f, 5.0, 1.5), "SOLID"),
        ("plate", plate(), "SOLID"),
        ("mitred", mitred(), "SOLID"),
        ("hollow", hollow(), "SOLID"),
        ("patch", patch(), "SHEET"),
    ]
}
