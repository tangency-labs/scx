// Written for solidcorex. Apache-2.0.
//! The model as plain data (86 CD1): a unit cube written directly, as CD4's ports will write
//! theirs, and its references checked by walking it. The truths are the cube's own: 8 vertices,
//! 12 edges, 6 faces; each edge used by exactly two coedges in opposite senses; each loop
//! closed (every coedge starts where the one before ends). A hostile model (dangling ids, an
//! unread kind, a unit of no size) is a value too: the types hold it for the reader to refuse.

#![allow(clippy::pedantic, clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_cadir::{
    Body, BodyKind, Boundary, Coedge, Curve, CurveCarrier, Edge, EdgeCarrier, Face, FaceLoops,
    Frame, LengthUnit, Loop, Model, Region, Sense, Shell, Surface, SurfaceCarrier, Vertex,
};

fn corner(i: usize) -> [f64; 3] {
    [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]
}

/// Each face's corners, counter-clockwise about its outward normal.
const FACES: [[usize; 4]; 6] = [
    [0, 2, 3, 1],
    [4, 5, 7, 6],
    [0, 1, 5, 4],
    [2, 6, 7, 3],
    [0, 4, 6, 2],
    [1, 3, 7, 5],
];

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit_cube() -> Model {
    let mut m = Model {
        units: LengthUnit::Millimetre,
        tolerance: Some(1e-6),
        description: Vec::new(),
        bodies: vec![Body {
            id: "b".into(),
            name: None,
            kind: BodyKind::Solid,
            regions: vec!["r".into()],
            placement: None,
        }],
        regions: vec![Region {
            id: "r".into(),
            body: "b".into(),
            shells: vec!["s".into()],
        }],
        shells: vec![Shell {
            id: "s".into(),
            region: "r".into(),
            faces: (0..6).map(|f| format!("f{f}")).collect(),
            wire_edges: Vec::new(),
            free_vertices: Vec::new(),
        }],
        faces: Vec::new(),
        loops: Vec::new(),
        coedges: Vec::new(),
        edges: Vec::new(),
        vertices: (0..8)
            .map(|i| Vertex {
                id: format!("v{i}"),
                point: corner(i),
                tolerance: None,
            })
            .collect(),
        curves: Vec::new(),
        surfaces: Vec::new(),
        sources: Vec::new(),
    };
    let mut made = BTreeMap::new();
    for (f, quad) in FACES.iter().enumerate() {
        let (a, b, c) = (corner(quad[0]), corner(quad[1]), corner(quad[2]));
        m.surfaces.push(Surface {
            id: format!("p{f}"),
            carrier: SurfaceCarrier::Plane {
                frame: Frame {
                    origin: a,
                    axis: cross(sub(b, a), sub(c, b)),
                    x: sub(b, a),
                },
            },
        });
        let mut ring = Vec::new();
        for k in 0..4 {
            let (p, q) = (quad[k], quad[(k + 1) % 4]);
            let (lo, hi) = (p.min(q), p.max(q));
            let edge = made
                .entry((lo, hi))
                .or_insert_with(|| {
                    let id = format!("e{lo}{hi}");
                    m.curves.push(Curve {
                        id: format!("c{lo}{hi}"),
                        carrier: CurveCarrier::Line {
                            origin: corner(lo),
                            direction: sub(corner(hi), corner(lo)),
                        },
                    });
                    m.edges.push(Edge {
                        id: id.clone(),
                        carrier: EdgeCarrier::Bounded {
                            curve: format!("c{lo}{hi}"),
                            interval: [0.0, 1.0],
                        },
                        start: format!("v{lo}"),
                        end: format!("v{hi}"),
                        tolerance: None,
                    });
                    id
                })
                .clone();
            let id = format!("f{f}k{k}");
            m.coedges.push(Coedge {
                id: id.clone(),
                owner_loop: format!("l{f}"),
                edge,
                sense: if p == lo {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
                pcurve: None,
            });
            ring.push(id);
        }
        m.loops.push(Loop {
            id: format!("l{f}"),
            face: format!("f{f}"),
            boundary: Boundary::Ring(ring),
        });
        m.faces.push(Face {
            id: format!("f{f}"),
            shell: "s".into(),
            surface: format!("p{f}"),
            sense: Sense::Forward,
            loops: FaceLoops::Classified {
                outer: format!("l{f}"),
                inner: Vec::new(),
            },
            tolerance: None,
        });
    }
    m
}

#[test]
fn unit_cube_counts() {
    let m = unit_cube();
    assert_eq!(
        (
            m.vertices.len(),
            m.edges.len(),
            m.faces.len(),
            m.coedges.len()
        ),
        (8, 12, 6, 24)
    );
    assert_eq!(m.units.millimetres(), 1.0);
}

#[test]
fn unit_cube_edges_are_used_twice_oppositely() {
    let m = unit_cube();
    let mut uses: BTreeMap<&str, Vec<Sense>> = BTreeMap::new();
    for c in &m.coedges {
        uses.entry(&c.edge).or_default().push(c.sense);
    }
    assert_eq!(uses.len(), 12);
    for (e, s) in uses {
        assert_eq!(s.len(), 2, "{e}");
        assert_ne!(s[0], s[1], "{e}");
    }
}

#[test]
fn unit_cube_loops_close() {
    let m = unit_cube();
    let coedge: BTreeMap<&str, &Coedge> = m.coedges.iter().map(|c| (c.id.as_str(), c)).collect();
    let edge: BTreeMap<&str, &Edge> = m.edges.iter().map(|e| (e.id.as_str(), e)).collect();
    let ends = |c: &Coedge| {
        let e = edge[c.edge.as_str()];
        match c.sense {
            Sense::Forward => (e.start.clone(), e.end.clone()),
            Sense::Reversed => (e.end.clone(), e.start.clone()),
        }
    };
    for l in &m.loops {
        let Boundary::Ring(ring) = &l.boundary else {
            panic!("a vertex loop on a cube")
        };
        for k in 0..ring.len() {
            let here = ends(coedge[ring[k].as_str()]);
            let next = ends(coedge[ring[(k + 1) % ring.len()].as_str()]);
            assert_eq!(here.1, next.0, "{}", l.id);
        }
    }
}

#[test]
fn hostile_values_are_plain_values() {
    let mut m = unit_cube();
    m.units = LengthUnit::Other {
        name: "nothing".into(),
        millimetres: 0.0,
    };
    m.faces[0].surface = "no such surface".into();
    m.surfaces[1].carrier = SurfaceCarrier::Other {
        kind: "blend".into(),
    };
    m.edges[0].carrier = EdgeCarrier::Free;
    assert_eq!(m.units.millimetres(), 0.0);
    assert_ne!(m, unit_cube());
}
