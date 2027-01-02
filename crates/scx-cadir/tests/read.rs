// Written for solidcorex. Apache-2.0.
//! The reader (86 CD2) against closed forms and invariants: a unit cube is 8 vertices, 12 edges,
//! 6 faces and volume 1 (25.4³ mm³ in inches); a cylinder of radius r and height h is π r² h
//! wherever a rigid placement puts it; a tetrahedron whose apex is split across a collapsed edge
//! is one closed body of volume 1/6 after a recorded join. Hostile models refuse with typed
//! causes, each fault refusing only the face, region, body or model it is in, and a region with a
//! face refused is the sheet of the others. A cube read here and written to STEP reads back with
//! every face the same to the bit (the STEP build and this reader finish bodies alike).

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Entity};
use scx_cadir::{
    Body, BodyKind, Boundary, Cause, Coedge, Curve, CurveCarrier, Edge, EdgeCarrier, Face,
    FaceLoops, Frame, Gaps, Kind, LengthUnit, Loaded, Loop, Model, ModelError, Placement,
    PlacementFault, Read, Region, Sense, Shell, Surface, SurfaceCarrier, Vertex, read,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_step::{BuildError, Note, SolidOrSheet};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    run(|cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
        mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop)
            .unwrap()
            .volume
    })
}

fn read_model(m: &Model, gaps: Gaps) -> Read {
    run(|cx| read(m, gaps, cx)).unwrap()
}

fn empty(units: LengthUnit) -> Model {
    Model {
        units,
        tolerance: None,
        description: Vec::new(),
        bodies: vec![],
        regions: vec![],
        shells: vec![],
        faces: vec![],
        loops: vec![],
        coedges: vec![],
        edges: vec![],
        vertices: vec![],
        curves: vec![],
        surfaces: vec![],
        sources: vec![],
    }
}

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

/// A one-region solid body `b` of planar faces: `faces` lists each face's corners
/// counter-clockwise about its outward normal. Edges are shared by their corner pair, each a line
/// from the lower corner to the higher.
fn polyhedron(units: LengthUnit, points: &[[f64; 3]], faces: &[&[usize]]) -> Model {
    let mut m = empty(units);
    m.bodies.push(Body {
        id: "b".into(),
        name: None,
        kind: BodyKind::Solid,
        regions: vec!["r".into()],
        placement: None,
    });
    m.regions.push(Region {
        id: "r".into(),
        body: "b".into(),
        shells: vec!["s".into()],
    });
    m.vertices = points
        .iter()
        .enumerate()
        .map(|(i, &p)| Vertex {
            id: format!("v{i}"),
            point: p,
            tolerance: None,
        })
        .collect();
    let mut edge_of: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut face_ids = vec![];
    for (fi, corners) in faces.iter().enumerate() {
        let (p0, p1, p2) = (points[corners[0]], points[corners[1]], points[corners[2]]);
        let normal = cross(sub(p1, p0), sub(p2, p0));
        m.surfaces.push(Surface {
            id: format!("p{fi}"),
            carrier: SurfaceCarrier::Plane {
                frame: Frame {
                    origin: p0,
                    axis: normal,
                    x: sub(p1, p0),
                },
            },
        });
        let mut ring = vec![];
        for k in 0..corners.len() {
            let (a, b) = (corners[k], corners[(k + 1) % corners.len()]);
            let (lo, hi) = (a.min(b), a.max(b));
            let e = *edge_of.entry((lo, hi)).or_insert_with(|| {
                let e = m.edges.len();
                m.curves.push(Curve {
                    id: format!("l{e}"),
                    carrier: CurveCarrier::Line {
                        origin: points[lo],
                        direction: sub(points[hi], points[lo]),
                    },
                });
                m.edges.push(Edge {
                    id: format!("e{e}"),
                    carrier: EdgeCarrier::Curve(format!("l{e}")),
                    start: format!("v{lo}"),
                    end: format!("v{hi}"),
                    tolerance: None,
                });
                e
            });
            let c = format!("c{fi}_{k}");
            m.coedges.push(Coedge {
                id: c.clone(),
                owner_loop: format!("o{fi}"),
                edge: format!("e{e}"),
                sense: if a == lo {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
                pcurve: None,
            });
            ring.push(c);
        }
        m.loops.push(Loop {
            id: format!("o{fi}"),
            face: format!("f{fi}"),
            boundary: Boundary::Ring(ring),
        });
        m.faces.push(Face {
            id: format!("f{fi}"),
            shell: "s".into(),
            surface: format!("p{fi}"),
            sense: Sense::Forward,
            loops: FaceLoops::Classified {
                outer: format!("o{fi}"),
                inner: vec![],
            },
            tolerance: None,
        });
        face_ids.push(format!("f{fi}"));
    }
    m.shells.push(Shell {
        id: "s".into(),
        region: "r".into(),
        faces: face_ids,
        wire_edges: vec![],
        free_vertices: vec![],
    });
    m
}

const CUBE_FACES: [&[usize]; 6] = [
    &[0, 2, 3, 1],
    &[4, 5, 7, 6],
    &[0, 1, 5, 4],
    &[2, 6, 7, 3],
    &[0, 4, 6, 2],
    &[1, 3, 7, 5],
];

fn cube(units: LengthUnit) -> Model {
    let points: Vec<[f64; 3]> = (0..8)
        .map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64])
        .collect();
    polyhedron(units, &points, &CUBE_FACES)
}

/// The one region of the one body.
fn only(r: &Read) -> (&Result<Loaded, Cause>, &[scx_cadir::Refusal]) {
    assert_eq!(r.bodies.len(), 1);
    let body = r.bodies[0].outcome.as_ref().unwrap();
    assert_eq!(body.regions.len(), 1);
    (&body.regions[0].outcome, &body.regions[0].refused)
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.vertices().count(), b.edges().count(), b.faces().count())
}

#[test]
fn unit_cube_is_a_closed_solid_of_volume_one() {
    let m = cube(LengthUnit::Millimetre);
    let r = read_model(&m, Gaps::AsWritten);
    let (out, refused) = only(&r);
    assert!(refused.is_empty(), "{refused:?}");
    let l = out.as_ref().unwrap();
    assert_eq!(l.kind, SolidOrSheet::Solid);
    assert_eq!(counts(&l.body), (8, 12, 6));
    assert!((volume(&l.body) - 1.0).abs() < 1e-12);
    assert!(l.findings.is_clean(), "{:?}", l.findings);
    assert!(l.raised.is_empty() && l.recognized.is_empty());
    // Every face, edge and vertex key names the model's own entity.
    let mut faces: Vec<&str> = l.faces.iter().map(|&(k, _)| m.id_of(k).unwrap()).collect();
    faces.sort_unstable();
    assert_eq!(faces, ["f0", "f1", "f2", "f3", "f4", "f5"]);
    assert_eq!(l.edges.len(), 12);
    assert!(l.vertices.iter().all(|&(k, _)| {
        scx_cadir::key::entity(k).is_some_and(|(kind, _)| kind == Kind::Vertex)
    }));
}

#[test]
fn a_general_body_whose_edges_pair_is_a_solid() {
    let mut m = cube(LengthUnit::Millimetre);
    m.bodies[0].kind = BodyKind::General;
    let r = read_model(&m, Gaps::AsWritten);
    let l = only(&r).0.as_ref().unwrap();
    assert_eq!(l.kind, SolidOrSheet::Solid);
}

#[test]
fn an_inch_cube_is_in_millimetres() {
    let r = read_model(&cube(LengthUnit::Inch), Gaps::AsWritten);
    let l = only(&r).0.as_ref().unwrap();
    let v = volume(&l.body);
    let want = 25.4 * 25.4 * 25.4;
    assert!((v - want).abs() <= 1e-12 * want, "{v} vs {want}");
}

#[test]
fn a_rigid_body_placement_is_given_back_checked_and_not_applied() {
    let mut m = cube(LengthUnit::Centimetre);
    let (c, s) = (0.6f64, 0.8f64);
    m.bodies[0].placement = Some(Placement {
        rows: [[c, -s, 0.0, 1.0], [s, c, 0.0, 2.0], [0.0, 0.0, 1.0, 3.0]],
    });
    let r = read_model(&m, Gaps::AsWritten);
    let body = r.bodies[0].outcome.as_ref().unwrap();
    let p = body.placement.unwrap();
    assert_eq!([p[0][3], p[1][3], p[2][3]], [10.0, 20.0, 30.0]);
    let l = body.regions[0].outcome.as_ref().unwrap();
    assert!((volume(&l.body) - 1000.0).abs() < 1e-9);
    // A mirror, a scale and a shear are each refused, for the body alone.
    for (rows, fault) in [
        (
            [
                [-1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
            ],
            PlacementFault::Mirrored,
        ),
        (
            [
                [2.0, 0.0, 0.0, 0.0],
                [0.0, 2.0, 0.0, 0.0],
                [0.0, 0.0, 2.0, 0.0],
            ],
            PlacementFault::Scales,
        ),
        (
            [
                [1.0, 0.1, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
            ],
            PlacementFault::NotSimilar,
        ),
        (
            [
                [1.0, 0.0, 0.0, f64::NAN],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
            ],
            PlacementFault::NotFinite,
        ),
    ] {
        m.bodies[0].placement = Some(Placement { rows });
        let r = read_model(&m, Gaps::AsWritten);
        let why = r.bodies[0].outcome.as_ref().unwrap_err();
        assert_eq!(
            why,
            &Cause::Placement {
                kind: Kind::Body,
                id: "b".into(),
                fault
            }
        );
    }
}

/// A cylinder of radius `r` from z = 0 to z = `h` about +Z, every carrier placed by `p`: two
/// planar caps and the side, the side's loop crossing its seam twice (as STEP writes it).
fn cylinder(r: f64, h: f64, p: Placement) -> Model {
    let mut m = empty(LengthUnit::Millimetre);
    m.bodies.push(Body {
        id: "b".into(),
        name: Some("cylinder".into()),
        kind: BodyKind::Solid,
        regions: vec!["r".into()],
        placement: None,
    });
    m.regions.push(Region {
        id: "r".into(),
        body: "b".into(),
        shells: vec!["s".into()],
    });
    m.shells.push(Shell {
        id: "s".into(),
        region: "r".into(),
        faces: vec!["bottom".into(), "top".into(), "side".into()],
        wire_edges: vec![],
        free_vertices: vec![],
    });
    // The vertices are where the placement puts them.
    let at = |q: [f64; 3]| {
        let w = &p.rows;
        [
            w[0][0] * q[0] + w[0][1] * q[1] + w[0][2] * q[2] + w[0][3],
            w[1][0] * q[0] + w[1][1] * q[1] + w[1][2] * q[2] + w[1][3],
            w[2][0] * q[0] + w[2][1] * q[1] + w[2][2] * q[2] + w[2][3],
        ]
    };
    for (id, z) in [("v0", 0.0), ("v1", h)] {
        m.vertices.push(Vertex {
            id: id.into(),
            point: at([r, 0.0, z]),
            tolerance: None,
        });
    }
    let frame = |z: f64| Frame {
        origin: [0.0, 0.0, z],
        axis: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
    };
    let curves = [
        (
            "c0",
            CurveCarrier::Circle {
                frame: frame(0.0),
                radius: r,
            },
        ),
        (
            "c1",
            CurveCarrier::Circle {
                frame: frame(h),
                radius: r,
            },
        ),
        (
            "seam",
            CurveCarrier::Line {
                origin: [r, 0.0, 0.0],
                direction: [0.0, 0.0, 1.0],
            },
        ),
    ];
    for (id, carrier) in curves {
        m.curves.push(Curve {
            id: format!("{id}_"),
            carrier,
        });
        m.curves.push(Curve {
            id: id.into(),
            carrier: CurveCarrier::Placed {
                basis: format!("{id}_"),
                placement: p,
            },
        });
    }
    let surfaces = [
        ("bottom", SurfaceCarrier::Plane { frame: frame(0.0) }),
        ("top", SurfaceCarrier::Plane { frame: frame(h) }),
        (
            "side",
            SurfaceCarrier::Cylinder {
                frame: frame(0.0),
                radius: r,
            },
        ),
    ];
    for (id, carrier) in surfaces {
        m.surfaces.push(Surface {
            id: format!("{id}_"),
            carrier,
        });
        m.surfaces.push(Surface {
            id: id.into(),
            carrier: SurfaceCarrier::Placed {
                basis: format!("{id}_"),
                placement: p,
            },
        });
    }
    for (id, curve, v) in [("e0", "c0", "v0"), ("e1", "c1", "v1")] {
        m.edges.push(Edge {
            id: id.into(),
            carrier: EdgeCarrier::Curve(curve.into()),
            start: v.into(),
            end: v.into(),
            tolerance: None,
        });
    }
    m.edges.push(Edge {
        id: "es".into(),
        carrier: EdgeCarrier::Bounded {
            curve: "seam".into(),
            interval: [0.0, h],
        },
        start: "v0".into(),
        end: "v1".into(),
        tolerance: None,
    });
    // Each face: (id, surface sense, coedges as (edge, sense)).
    type Uses<'a> = Vec<(&'a str, Sense)>;
    let faces: [(&str, Sense, Uses<'_>); 3] = [
        ("bottom", Sense::Reversed, vec![("e0", Sense::Reversed)]),
        ("top", Sense::Forward, vec![("e1", Sense::Forward)]),
        (
            "side",
            Sense::Forward,
            vec![
                ("e0", Sense::Forward),
                ("es", Sense::Forward),
                ("e1", Sense::Reversed),
                ("es", Sense::Reversed),
            ],
        ),
    ];
    for (f, sense, uses) in faces {
        let lid = format!("{f}_loop");
        let mut ring = vec![];
        for (k, (e, s)) in uses.into_iter().enumerate() {
            let c = format!("{f}_{k}");
            m.coedges.push(Coedge {
                id: c.clone(),
                owner_loop: lid.clone(),
                edge: e.into(),
                sense: s,
                pcurve: None,
            });
            ring.push(c);
        }
        m.loops.push(Loop {
            id: lid.clone(),
            face: f.into(),
            boundary: Boundary::Ring(ring),
        });
        m.faces.push(Face {
            id: f.into(),
            shell: "s".into(),
            surface: f.into(),
            sense,
            loops: FaceLoops::Classified {
                outer: lid,
                inner: vec![],
            },
            tolerance: None,
        });
    }
    m
}

#[test]
fn a_placed_cylinder_has_its_closed_form_volume() {
    let (r, h) = (2.0, 5.0);
    let want = PI * r * r * h;
    // The identity, and a quarter turn about x then a translation.
    let identity = Placement {
        rows: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
    };
    let turned = Placement {
        rows: [
            [1.0, 0.0, 0.0, 7.0],
            [0.0, 0.0, -1.0, -3.0],
            [0.0, 1.0, 0.0, 11.0],
        ],
    };
    for p in [identity, turned] {
        let rd = read_model(&cylinder(r, h, p), Gaps::AsWritten);
        let (out, refused) = only(&rd);
        assert!(refused.is_empty(), "{refused:?}");
        let l = out.as_ref().unwrap();
        assert_eq!(l.kind, SolidOrSheet::Solid);
        assert_eq!(counts(&l.body), (2, 3, 3));
        let v = volume(&l.body);
        assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
        assert!(l.findings.is_clean(), "{:?}", l.findings);
    }
}

#[test]
fn a_cone_stays_a_cone() {
    // The side of the cylinder model made a cone of half-angle 0.3 through the bottom circle:
    // its top circle moves to the cone's radius at h.
    let (r, h, a) = (2.0, 5.0, 0.3f64);
    let identity = Placement {
        rows: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
    };
    let mut m = cylinder(r, h, identity);
    let top = r + h * scx_num::fmath::tan(a);
    for s in &mut m.surfaces {
        if s.id == "side_" {
            s.carrier = SurfaceCarrier::Cone {
                frame: Frame {
                    origin: [0.0; 3],
                    axis: [0.0, 0.0, 1.0],
                    x: [1.0, 0.0, 0.0],
                },
                radius: r,
                half_angle: a,
            };
        }
    }
    for c in &mut m.curves {
        if let ("c1_", CurveCarrier::Circle { radius, .. }) = (c.id.as_str(), &mut c.carrier) {
            *radius = top;
        }
        if c.id == "seam_" {
            c.carrier = CurveCarrier::Line {
                origin: [r, 0.0, 0.0],
                direction: [top - r, 0.0, h],
            };
        }
    }
    m.vertices[1].point = [top, 0.0, h];
    let rd = read_model(&m, Gaps::AsWritten);
    let l = only(&rd).0.as_ref().unwrap();
    assert!(l.recognized.is_empty());
    let side = l.faces.iter().find(|&&(k, _)| m.id_of(k) == Some("side"));
    let side = l.body.face(side.unwrap().1).unwrap();
    assert!(matches!(side.surface(), scx_surface::Surface::Cone(_)));
    // The frustum's closed form.
    let want = PI * h / 3.0 * (r * r + r * top + top * top);
    let v = volume(&l.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

#[test]
fn a_face_with_a_dangling_surface_is_refused_and_the_rest_is_a_sheet() {
    let mut m = cube(LengthUnit::Millimetre);
    m.faces[2].surface = "nowhere".into();
    let r = read_model(&m, Gaps::AsWritten);
    let (out, refused) = only(&r);
    assert_eq!(refused.len(), 1);
    assert_eq!(refused[0].face, "f2");
    assert_eq!(
        refused[0].cause,
        Cause::Missing {
            kind: Kind::Surface,
            id: "nowhere".into()
        }
    );
    let l = out.as_ref().unwrap();
    assert_eq!(l.kind, SolidOrSheet::Sheet);
    assert_eq!(l.body.faces().count(), 5);
}

#[test]
fn each_hostile_reference_is_its_own_typed_cause() {
    // (what is broken, the face refused, its cause name)
    type Break = fn(&mut Model);
    let cases: [(Break, &str, &str); 9] = [
        (|m| m.faces[0].shell = "t".into(), "f0", "cadir_owner"),
        (|m| m.loops[1].face = "f0".into(), "f1", "cadir_owner"),
        (|m| m.coedges[0].edge = "e99".into(), "f0", "cadir_missing"),
        (
            |m| m.vertices[7].point[0] = f64::NAN,
            "f1",
            "cadir_not_finite",
        ),
        (|m| m.edges[0].start = "v99".into(), "f0", "cadir_missing"),
        (
            |m| m.faces[3].tolerance = Some(-1.0),
            "f3",
            "cadir_not_finite",
        ),
        (
            |m| {
                m.curves[0].carrier = CurveCarrier::Other {
                    kind: "OFFSET_CURVE_3D".into(),
                }
            },
            "f0",
            "cadir_unsupported",
        ),
        (
            |m| m.surfaces.push(m.surfaces[4].clone()),
            "f4",
            "cadir_ambiguous",
        ),
        (
            |m| {
                if let Boundary::Ring(r) = &mut m.loops[5].boundary {
                    r.clear();
                }
            },
            "f5",
            "cadir_empty_loop",
        ),
    ];
    for (k, (broken, face, name)) in cases.into_iter().enumerate() {
        let mut m = cube(LengthUnit::Millimetre);
        broken(&mut m);
        let r = read_model(&m, Gaps::AsWritten);
        let (out, refused) = only(&r);
        assert!(
            refused
                .iter()
                .any(|f| f.face == face && f.cause.name() == name),
            "case {k}: {refused:?}"
        );
        // The faces not touched are read: the region is a sheet of them.
        let l = out.as_ref().unwrap();
        assert_eq!(l.kind, SolidOrSheet::Sheet, "case {k}");
        assert_eq!(l.body.faces().count(), 6 - refused.len(), "case {k}");
    }
}

#[test]
fn a_face_listed_twice_is_read_once() {
    let mut m = cube(LengthUnit::Millimetre);
    m.shells[0].faces.push("f0".into());
    let r = read_model(&m, Gaps::AsWritten);
    let (out, refused) = only(&r);
    assert_eq!(refused.len(), 1);
    assert_eq!(
        refused[0].cause,
        Cause::Twice {
            kind: Kind::Face,
            id: "f0".into()
        }
    );
    assert_eq!(out.as_ref().unwrap().body.faces().count(), 6);
}

#[test]
fn a_hostile_unit_or_tolerance_refuses_the_model() {
    for mm in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let m = cube(LengthUnit::Other {
            name: "bad".into(),
            millimetres: mm,
        });
        let e = run(|cx| read(&m, Gaps::AsWritten, cx)).unwrap_err();
        assert_eq!(e.name(), "cadir_unit");
    }
    let mut m = cube(LengthUnit::Millimetre);
    m.tolerance = Some(-1e-3);
    let e = run(|cx| read(&m, Gaps::AsWritten, cx)).unwrap_err();
    assert_eq!(e, ModelError::Tolerance(-1e-3));
}

#[test]
fn a_wire_body_and_a_cycle_of_placements_are_refused() {
    let mut m = cube(LengthUnit::Millimetre);
    m.bodies[0].kind = BodyKind::Wire;
    let r = read_model(&m, Gaps::AsWritten);
    assert_eq!(r.bodies[0].outcome.as_ref().unwrap_err(), &Cause::Wire);

    let mut m = cube(LengthUnit::Millimetre);
    let place = Placement {
        rows: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
    };
    m.surfaces[0].carrier = SurfaceCarrier::Placed {
        basis: "q".into(),
        placement: place,
    };
    m.surfaces.push(Surface {
        id: "q".into(),
        carrier: SurfaceCarrier::Placed {
            basis: "p0".into(),
            placement: place,
        },
    });
    let r = read_model(&m, Gaps::AsWritten);
    let refused = only(&r).1;
    assert_eq!(refused.len(), 1);
    assert_eq!(refused[0].cause.name(), "cadir_cycle");
}

#[test]
fn a_long_chain_of_placements_is_followed_without_recursion() {
    // 100 000 placed planes, each a quarter turn about z of the next; the face's plane is the
    // last, and is the cube's bottom plane turned 4·25 000 quarter turns: itself.
    let mut m = cube(LengthUnit::Millimetre);
    let n = 100_000;
    let quarter = Placement {
        rows: [
            [0.0, -1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
    };
    let base = m.surfaces[0].clone();
    for i in 0..n {
        let basis = if i + 1 == n {
            "base".to_owned()
        } else {
            format!("q{}", i + 1)
        };
        m.surfaces.push(Surface {
            id: format!("q{i}"),
            carrier: SurfaceCarrier::Placed {
                basis,
                placement: quarter,
            },
        });
    }
    // The bottom face's plane through the origin, so the turns keep it.
    m.surfaces.push(Surface {
        id: "base".into(),
        ..base
    });
    m.faces[0].surface = "q0".into();
    let r = read_model(&m, Gaps::AsWritten);
    let (out, refused) = only(&r);
    assert!(refused.is_empty(), "{refused:?}");
    assert!((volume(&out.as_ref().unwrap().body) - 1.0).abs() < 1e-12);

    // The chain is paid from the region's budget: one that does not reach its end is no reason to
    // refuse the face and to read the rest as a sheet.
    let (doc, settings) = (Document::default(), Settings::new().with_budget(n / 2));
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = read(&m, Gaps::Closing, &mut cx).unwrap();
    let (out, refused) = only(&r);
    assert!(refused.is_empty(), "{refused:?}");
    let why = out.as_ref().expect_err("half of the chain").kind();
    assert_eq!(why, ErrorKind::Exhausted);
}

/// The tetrahedron (0,0,0), (1,0,0), (0,1,0), (0,0,1) with its apex split in two at `gap` mm
/// apart, joined by an edge of no curve in the face (0, 1, apex).
fn split_tetrahedron(gap: f64) -> Model {
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let faces: [&[usize]; 4] = [&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[0, 3, 2]];
    let mut m = polyhedron(LengthUnit::Millimetre, &points, &faces);
    // A second apex, v4, `gap` along x from v3: the faces (1, 2, apex) and (0, apex, 2) use it.
    m.vertices.push(Vertex {
        id: "v4".into(),
        point: [gap, 0.0, 1.0],
        tolerance: None,
    });
    for e in &mut m.edges {
        let other = if e.start == "v3" { &e.end } else { &e.start };
        if (e.start == "v3" || e.end == "v3") && (other == "v2") {
            // The edge 2-3 now ends at v4.
            e.end = "v4".into();
        }
    }
    // The face (0, 1, 3) gets the collapsed edge v3 -> v4 after its use of 1-3... it is the face
    // whose loop meets both apexes: 0 -> 1 -> v3 -> v4 -> 0 needs edge 0-v4, so instead the
    // collapsed edge goes in face (1, 2, apex): 1 -> 2 -> v4 -> v3 -> 1.
    m.edges.push(Edge {
        id: "ex".into(),
        carrier: EdgeCarrier::Free,
        start: "v4".into(),
        end: "v3".into(),
        tolerance: None,
    });
    m.coedges.push(Coedge {
        id: "cx".into(),
        owner_loop: "o2".into(),
        edge: "ex".into(),
        sense: Sense::Forward,
        pcurve: None,
    });
    if let Boundary::Ring(r) = &mut m.loops[2].boundary {
        // Face 2's ring is 1 -> 2, 2 -> 3, 3 -> 1; the collapsed coedge goes between the second
        // and third uses (2 -> v4, then v4 -> v3, then v3 -> 1).
        r.insert(2, "cx".into());
    }
    m
}

#[test]
fn a_collapsed_edge_joins_its_vertices_within_the_allowance_only() {
    // Exactly at one point: no join is needed past the union, and the body closes.
    for gap in [0.0, 1e-9] {
        let m = split_tetrahedron(gap);
        let r = read_model(&m, Gaps::AsWritten);
        let body = r.bodies[0].outcome.as_ref().unwrap();
        let region = &body.regions[0];
        assert!(region.refused.is_empty(), "{:?}", region.refused);
        assert_eq!(region.joined.len(), 1);
        let j = &region.joined[0];
        assert_eq!(
            (m.id_of(j.vertex), m.id_of(j.into)),
            (Some("v4"), Some("v3"))
        );
        assert_eq!(j.distance, gap);
        let l = region.outcome.as_ref().unwrap();
        assert_eq!(l.kind, SolidOrSheet::Solid);
        assert_eq!(counts(&l.body), (4, 6, 4));
        let v = volume(&l.body);
        assert!((v - 1.0 / 6.0).abs() < 1e-9, "{v}");
    }
    // Past the allowance: the face through the edge is refused, and nothing is joined.
    let m = split_tetrahedron(0.5);
    let r = read_model(&m, Gaps::AsWritten);
    let region = &r.bodies[0].outcome.as_ref().unwrap().regions[0];
    assert_eq!(region.refused.len(), 1);
    assert_eq!(region.refused[0].face, "f2");
    assert!(
        matches!(region.refused[0].cause, Cause::Collapsed { distance, .. } if distance == 0.5)
    );
    assert!(region.joined.is_empty());
}

#[test]
fn a_cube_read_here_reads_back_from_step_face_for_face() {
    use scx_step::write::{Body as Written, WriteOptions, write_bodies};
    use scx_step::{ReadOptions, import};
    let r = read_model(&cube(LengthUnit::Millimetre), Gaps::AsWritten);
    let here = &only(&r).0.as_ref().unwrap().body;
    let text = run(|cx| {
        write_bodies(
            "part",
            &[Written::new("cube", here)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text;
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let there = &imp.built[0].body;
    assert_eq!(counts(there), counts(here));
    for f in here.faces() {
        assert!(
            there.faces().any(|g| g.same_content(f)),
            "face {:?} has no match",
            f.id()
        );
    }
}

#[test]
fn closing_gaps_sews_a_sheet_and_leaves_a_closed_body_as_written() {
    // A closed cube needs no closing: the same body either way, and no sewing.
    let m = cube(LengthUnit::Millimetre);
    let a = read_model(&m, Gaps::AsWritten);
    let b = read_model(&m, Gaps::Closing);
    let (a, b) = (only(&a).0.as_ref().unwrap(), only(&b).0.as_ref().unwrap());
    assert!(b.stitch.is_none());
    assert!(a.body.same_content(&b.body));
    // Five faces of it are an open sheet: sewn, still five faces, the hole left open.
    let mut m = cube(LengthUnit::Millimetre);
    m.faces[1].surface = "nowhere".into();
    let r = read_model(&m, Gaps::Closing);
    let l = only(&r).0.as_ref().unwrap();
    assert_eq!(l.kind, SolidOrSheet::Sheet);
    assert!(l.stitch.is_some());
    assert_eq!(counts(&l.body), (8, 12, 5));
    // PF1646: after sewing, the key map holds each key and every edge standing for it.
    let km = l.key_map();
    for &(k, e) in &l.edges {
        assert!(km.id_of(k).contains(&Entity::Edge(e)), "{k}");
        assert!(km.key_of(e).contains(&k), "{e:?}");
    }
    assert!(l.body.edges().all(|e| !km.key_of(e.id()).is_empty()));
}

/// SolidCraft cadmpeg `a_part_whose_solid_came_in_open_is_said_not_checked` (row PF5012, the
/// pin's `without_named_faces`): a cube whose top plane lies 0.5 mm above its edges. As
/// written, the finishing step refuses the region (the top's edges past what a body 1.7 mm
/// across carries); closing gaps, the top is left out, named, and the other five faces come in
/// as an open sheet.
#[test]
fn a_region_refused_on_one_face_comes_in_as_a_sheet_of_the_others() {
    let mut m = cube(LengthUnit::Millimetre);
    let SurfaceCarrier::Plane { frame } = &mut m.surfaces[1].carrier else {
        panic!("the top's plane");
    };
    frame.origin[2] += 0.5;
    let r = read_model(&m, Gaps::AsWritten);
    let (out, refused) = only(&r);
    assert!(refused.is_empty(), "{refused:?}");
    assert!(
        matches!(out, Err(Cause::Build(BuildError::GapPastBody { .. }))),
        "{out:?}"
    );
    let r = read_model(&m, Gaps::Closing);
    let (out, refused) = only(&r);
    assert_eq!(refused.len(), 1, "{refused:?}");
    assert_eq!(refused[0].face, "f1");
    assert!(
        matches!(
            refused[0].cause,
            Cause::Build(BuildError::GapPastBody { .. })
        ),
        "{refused:?}"
    );
    let l = out.as_ref().unwrap();
    assert_eq!(l.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(&l.body), (8, 12, 5));
}

/// A 10 x 20 x 30 box whose edge from (0,0,0) to (0,20,0) is written as the degree-1 NURBS
/// curve over `[0, 20]` through those two points with `weights` (SolidCraft's USD fuzz case,
/// PF1781): the straight segment whatever the weights, read as its line.
fn box_with_a_weighted_edge(weights: Option<Vec<f64>>) -> Model {
    let points: Vec<[f64; 3]> = (0..8)
        .map(|i| {
            [
                10.0 * (i & 1) as f64,
                20.0 * ((i >> 1) & 1) as f64,
                30.0 * ((i >> 2) & 1) as f64,
            ]
        })
        .collect();
    let mut m = polyhedron(LengthUnit::Millimetre, &points, &CUBE_FACES);
    assert_eq!(
        (m.edges[0].start.as_str(), m.edges[0].end.as_str()),
        ("v0", "v2")
    );
    m.curves.push(Curve {
        id: "n".into(),
        carrier: CurveCarrier::Nurbs(scx_cadir::NurbsCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 20.0, 20.0],
            points: vec![[0.0, 0.0, 0.0], [0.0, 20.0, 0.0]],
            weights,
            periodic: false,
        }),
    });
    m.edges[0].carrier = EdgeCarrier::Bounded {
        curve: "n".into(),
        interval: [0.0, 20.0],
    };
    m
}

/// A plate 1 x 1 whose bottom and top lie 0.027 off their edges, within a fiftieth of its size, as in
/// a STEP import (#3236): 1 thick it is a solid, each of the eight edges named. 0.05 thick the
/// edges, each as wide as its gap, run into each other: it is refused as written, and closing gaps
/// never makes it a solid.
#[test]
fn a_solid_with_wide_gaps_comes_in_only_where_its_check_is_clean() {
    for (thick, built) in [(1.0, true), (0.05, false)] {
        let points: Vec<[f64; 3]> = (0..8)
            .map(|i| {
                let [x, y, z] = [i & 1, (i >> 1) & 1, (i >> 2) & 1].map(|k| k as f64);
                [x, y, z * thick]
            })
            .collect();
        let mut m = polyhedron(LengthUnit::Millimetre, &points, &CUBE_FACES);
        for (k, off) in [(0, -0.027), (1, 0.027)] {
            let SurfaceCarrier::Plane { frame } = &mut m.surfaces[k].carrier else {
                panic!("a plane");
            };
            frame.origin[2] += off;
        }
        for gaps in [Gaps::AsWritten, Gaps::Closing] {
            let r = read_model(&m, gaps);
            let out = only(&r).0;
            if built {
                let l = out.as_ref().unwrap();
                assert_eq!(l.kind, SolidOrSheet::Solid);
                assert!(l.findings.is_clean(), "{:?}", l.findings);
                let wide = |n: &&Note| matches!(n, Note::WideGap { .. });
                assert_eq!(l.notes.iter().filter(wide).count(), 8);
            } else if gaps == Gaps::AsWritten {
                assert!(
                    matches!(
                        out,
                        Err(Cause::Build(BuildError::GapPastBody {
                            blocked: Some(_),
                            ..
                        }))
                    ),
                    "{out:?}"
                );
            } else {
                assert!(
                    out.as_ref().map_or(true, |l| l.kind == SolidOrSheet::Sheet),
                    "{out:?}"
                );
            }
        }
    }
}

/// Reading a region is one budget, booked once: the faces, every build, the sewing and the check. A
/// grant too small ends the region as out of budget, whichever step it ends in, and never as the open
/// surface that `Gaps::Closing` makes of a region refused for its shape; the stop ends it as stopped.
#[test]
fn a_region_out_of_budget_or_stopped_is_no_open_surface() {
    let points: Vec<[f64; 3]> = (0..8)
        .map(|i| [i & 1, (i >> 1) & 1, (i >> 2) & 1].map(f64::from))
        .collect();
    let mut m = polyhedron(LengthUnit::Millimetre, &points, &CUBE_FACES);
    for (k, off) in [(0, -0.027), (1, 0.027)] {
        let SurfaceCarrier::Plane { frame } = &mut m.surfaces[k].carrier else {
            panic!("a plane");
        };
        frame.origin[2] += off;
    }
    // The outcome of the one region on `limit` units, and what was booked.
    let on = |gaps, limit: u64, stop: &Stop| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let r = read(&m, gaps, &mut cx).unwrap();
        let made = match &only(&r).0 {
            Ok(l) => Ok((l.kind, l.findings.is_clean())),
            Err(why) => Err(why.kind()),
        };
        (made, scratch.charged())
    };
    let solid = Ok((SolidOrSheet::Solid, true));
    for gaps in [Gaps::AsWritten, Gaps::Closing] {
        let (made, all) = on(gaps, 1 << 24, &Stop::new());
        assert_eq!(made, solid);
        let (mut limit, mut short) = (1, 0);
        while limit <= 1 << 14 {
            let (made, booked) = on(gaps, limit, &Stop::new());
            if made == solid {
                assert!(booked <= limit, "{gaps:?} {limit}: {booked}");
            } else {
                assert_eq!(made, Err(ErrorKind::Exhausted), "{gaps:?} {limit}");
                assert!(booked > 0, "{gaps:?} {limit}");
                short += 1;
            }
            // Less than the whole work never makes the body.
            assert!(limit >= all || made != solid, "{gaps:?} {limit} of {all}");
            limit += 1 + limit / 8;
        }
        assert!(short > 10, "{gaps:?}: {short}");
        let stop = Stop::new();
        stop.set();
        let (made, _) = on(gaps, 1 << 24, &stop);
        assert_eq!(made, Err(ErrorKind::Cancelled), "{gaps:?}");
    }
}

/// A two-point degree-1 NURBS edge is its straight segment for any positive weights (PF1781):
/// with weights 1e20 and 1 the box reads as a solid of volume 6000 at once (on main it took
/// 1.7 s and left the region unbuilt, its volume sign undecided), as with no weights, one
/// weight, or 3 and 1.
#[test]
fn a_two_point_degree_one_edge_is_its_segment_whatever_the_weights() {
    for weights in [
        None,
        Some(vec![1.0, 1.0]),
        Some(vec![3.0, 1.0]),
        Some(vec![1e20, 1.0]),
        Some(vec![1.0, 1e-20]),
    ] {
        let m = box_with_a_weighted_edge(weights.clone());
        let r = read_model(&m, Gaps::Closing);
        let (out, refused) = only(&r);
        assert!(refused.is_empty(), "{weights:?}: {refused:?}");
        let l = out.as_ref().unwrap();
        assert_eq!(l.kind, SolidOrSheet::Solid, "{weights:?}");
        assert_eq!(counts(&l.body), (8, 12, 6), "{weights:?}");
        assert!(l.findings.is_clean(), "{weights:?}: {:?}", l.findings);
        let v = volume(&l.body);
        assert!((v - 6000.0).abs() < 1e-9 * 6000.0, "{weights:?}: {v}");
        assert!(
            l.body.edges().all(|e| matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Line(_),
                    ..
                }
            )),
            "{weights:?}"
        );
    }
}

/// The box of [`box_with_a_weighted_edge`] with that edge the rational quadratic through
/// (0, 0, 0), (0, 10, 0), (0, 20, 0) over `[0, 20]` with `weights`.
fn box_with_a_quadratic_edge(weights: [f64; 3]) -> Model {
    let mut m = box_with_a_weighted_edge(None);
    m.curves.last_mut().unwrap().carrier = CurveCarrier::Nurbs(scx_cadir::NurbsCurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 20.0, 20.0, 20.0],
        points: vec![[0.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 20.0, 0.0]],
        weights: Some(weights.to_vec()),
        periodic: false,
    });
    m
}

/// A rational edge whose weight function has a zero within a double's step of its domain is
/// refused at once with a typed cause (PF1803): weights `[1, 1e16, 1]` put a zero `1e-15`
/// past `u = 20`, where doubles are `3.6e-15` apart. On main the region took 2-3 s to refuse
/// its volume sign (no enclosure of the edge can settle). With `1e15` the zero is `1e-14`
/// away and the box reads, volume 6000; so do end-heavy and light weights at `1e20`, whose
/// zeros are far.
#[test]
fn a_rational_edge_with_a_weight_zero_by_its_domain_is_refused_early() {
    let r = read_model(&box_with_a_quadratic_edge([1.0, 1e16, 1.0]), Gaps::Closing);
    let (out, refused) = only(&r);
    // The two faces on the edge are refused with the typed cause; the region is the sheet of
    // the other four (the pin opens it the same way, its record limits refusing the weights).
    assert_eq!(refused.len(), 2, "{refused:?}");
    for f in refused {
        assert!(
            matches!(
                f.cause,
                Cause::Build(BuildError::Geometry {
                    cause: scx_step::GeomCause::Curve(scx_curve::CurveError::Nurbs(
                        scx_nurbs::NurbsError::WeightZeroNearDomain { at: 20.0, .. }
                    )),
                    ..
                })
            ),
            "{f:?}"
        );
    }
    let l = out.as_ref().unwrap();
    assert_eq!((l.kind, l.body.faces().count()), (SolidOrSheet::Sheet, 4));
    for w in [[1.0, 1e15, 1.0], [1e20, 1.0, 1.0], [1.0, 1e-20, 1.0]] {
        let r = read_model(&box_with_a_quadratic_edge(w), Gaps::Closing);
        let (out, refused) = only(&r);
        assert!(refused.is_empty(), "{w:?}: {refused:?}");
        let l = out.as_ref().unwrap();
        assert_eq!(l.kind, SolidOrSheet::Solid, "{w:?}");
        assert!((volume(&l.body) - 6000.0).abs() < 1e-9 * 6000.0, "{w:?}");
    }
}

/// `m` with its edge `of` written a second time as `copy`, which the uses `by` run on: alike, or
/// (`back`) the other way, its line from the other end.
fn written_twice(m: &mut Model, of: &str, copy: &str, by: &dyn Fn(&Coedge) -> bool, back: bool) {
    let mut e = m.edges.iter().find(|e| e.id == of).unwrap().clone();
    e.id = copy.into();
    if back {
        let at = |v: &str| m.vertices.iter().find(|x| x.id == *v).unwrap().point;
        let (from, to) = (at(&e.end), at(&e.start));
        let line = format!("{copy}_line");
        m.curves.push(Curve {
            id: line.clone(),
            carrier: CurveCarrier::Line {
                origin: from,
                direction: sub(to, from),
            },
        });
        e.carrier = EdgeCarrier::Curve(line);
        core::mem::swap(&mut e.start, &mut e.end);
    }
    m.edges.push(e);
    for c in m.coedges.iter_mut().filter(|c| c.edge == of && by(c)) {
        c.edge = copy.into();
        if back {
            c.sense = turned(c.sense);
        }
    }
}

const fn turned(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

/// `m` read as a solid with one edge of four fins, its import and full check clean, of `counts` and
/// `volume`.
#[track_caller]
fn touches_along_one_edge(m: &Model, want: (usize, usize, usize), volume_of: f64, what: &str) {
    let r = read_model(m, Gaps::AsWritten);
    let (out, refused) = only(&r);
    assert!(refused.is_empty(), "{what}: {refused:?}");
    let l = out.as_ref().unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert_eq!(l.kind, SolidOrSheet::Solid, "{what}");
    assert!(l.findings.is_clean(), "{what}: {:?}", l.findings);
    let full = run(|cx| scx_check::check(&l.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(full.is_clean(), "{what}: {full:?}");
    assert_eq!(counts(&l.body), want, "{what}");
    let four: Vec<_> = (l.body.edges().filter(|e| e.fins().len() == 4))
        .map(|e| e.id())
        .collect();
    assert_eq!(four.len(), 1, "{what}");
    // both of the model's edges name it
    let named = l.edges.iter().filter(|e| e.1 == four[0]).count();
    assert_eq!(named, 2, "{what}");
    let v = volume(&l.body);
    assert!((v - volume_of).abs() < 1e-9 * volume_of, "{what}: {v}");
}

/// A wall 1 x 10 x 10 and a plate 10 x 10 x 1 that touch along a line, one shell: the line is written
/// once for each of them, alike or from the other end. Either way it is one edge, as in a STEP
/// import, and the body of volume 200 is clean. Written from the other end it came in as two edges
/// in one place, with three findings.
#[test]
fn a_solid_that_touches_itself_along_a_line_is_clean_whichever_way_the_line_is_written() {
    let corners = |lo: [f64; 3], hi: [f64; 3]| {
        (0..8).map(move |i: usize| {
            core::array::from_fn(|k| if (i >> k) & 1 == 0 { lo[k] } else { hi[k] })
        })
    };
    let mut points: Vec<[f64; 3]> = corners([0.0, 0.0, 0.0], [1.0, 10.0, 10.0]).collect();
    points.extend(corners([1.0, 0.0, -1.0], [11.0, 10.0, 0.0]));
    // the plate's corners on the line are the wall's 1 and 3
    let of_plate = |i: usize| match i {
        4 => 1,
        6 => 3,
        i => 8 + i,
    };
    let plate: Vec<Vec<usize>> = (CUBE_FACES.iter())
        .map(|f| f.iter().map(|&i| of_plate(i)).collect())
        .collect();
    let faces: Vec<&[usize]> = (CUBE_FACES.iter().copied())
        .chain(plate.iter().map(Vec::as_slice))
        .collect();
    let mut m = polyhedron(LengthUnit::Millimetre, &points, &faces);
    m.vertices.retain(|v| v.id != "v12" && v.id != "v14");
    let line = (m.edges.iter())
        .find(|e| e.start == "v1" && e.end == "v3")
        .unwrap()
        .id
        .clone();
    for back in [false, true] {
        let mut m = m.clone();
        let of_plate = |c: &Coedge| c.owner_loop[1..].parse::<usize>().unwrap() >= 6;
        written_twice(&mut m, &line, "copy", &of_plate, back);
        touches_along_one_edge(&m, (14, 23, 12), 200.0, &format!("back {back}"));
    }
}

/// A plate 18 x 12 x 4 with two round posts on it, 6 high, of radius 4 about (0, 0) and 3 about
/// (7, 0): they touch along x = 4, y = 0. The first post's wall is one face whose seam lies there,
/// the other's two halves that meet there.
fn two_posts_that_touch() -> Model {
    let mut m = polyhedron(
        LengthUnit::Millimetre,
        &(0..8)
            .map(|i: usize| {
                [
                    [-6.0, 12.0][i & 1],
                    [-6.0, 6.0][(i >> 1) & 1],
                    [0.0, 4.0][(i >> 2) & 1],
                ]
            })
            .collect::<Vec<_>>(),
        &CUBE_FACES,
    );
    let frame = |x: f64, z: f64| Frame {
        origin: [x, 0.0, z],
        axis: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
    };
    for (id, x, z) in [
        ("p0", 4.0, 4.0),
        ("p1", 4.0, 10.0),
        ("q0", 10.0, 4.0),
        ("q1", 10.0, 10.0),
    ] {
        m.vertices.push(Vertex {
            id: id.into(),
            point: [x, 0.0, z],
            tolerance: None,
        });
    }
    let circle = |x, z, radius| CurveCarrier::Circle {
        frame: frame(x, z),
        radius,
    };
    let up = |x| CurveCarrier::Line {
        origin: [x, 0.0, 4.0],
        direction: [0.0, 0.0, 1.0],
    };
    for (id, start, end, carrier) in [
        ("a0", "p0", "p0", circle(0.0, 4.0, 4.0)),
        ("a1", "p1", "p1", circle(0.0, 10.0, 4.0)),
        ("touch", "p0", "p1", up(4.0)),
        ("b0", "p0", "q0", circle(7.0, 4.0, 3.0)),
        ("c0", "q0", "p0", circle(7.0, 4.0, 3.0)),
        ("b1", "p1", "q1", circle(7.0, 10.0, 3.0)),
        ("c1", "q1", "p1", circle(7.0, 10.0, 3.0)),
        ("far", "q0", "q1", up(10.0)),
    ] {
        m.curves.push(Curve {
            id: format!("{id}_"),
            carrier,
        });
        m.edges.push(Edge {
            id: id.into(),
            carrier: EdgeCarrier::Curve(format!("{id}_")),
            start: start.into(),
            end: end.into(),
            tolerance: None,
        });
    }
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let ring = |m: &mut Model, face: &str, name: &str, uses: &[(&str, Sense)]| {
        let id = format!("{face}_{name}");
        let coedges: Vec<String> = (0..uses.len()).map(|k| format!("{id}_{k}")).collect();
        for (c, &(edge, sense)) in coedges.iter().zip(uses) {
            m.coedges.push(Coedge {
                id: c.clone(),
                owner_loop: id.clone(),
                edge: edge.into(),
                sense,
                pcurve: None,
            });
        }
        m.loops.push(Loop {
            id: id.clone(),
            face: face.into(),
            boundary: Boundary::Ring(coedges),
        });
        id
    };
    let wall = |x, radius| SurfaceCarrier::Cylinder {
        frame: frame(x, 4.0),
        radius,
    };
    let top = |x| SurfaceCarrier::Plane {
        frame: frame(x, 10.0),
    };
    type Uses<'a> = &'a [(&'a str, Sense)];
    let faces: [(&str, SurfaceCarrier, Uses<'_>); 5] = [
        (
            "wall_a",
            wall(0.0, 4.0),
            &[("a0", f), ("touch", f), ("a1", r), ("touch", r)],
        ),
        ("top_a", top(0.0), &[("a1", f)]),
        (
            "wall_b",
            wall(7.0, 3.0),
            &[("b0", f), ("far", f), ("b1", r), ("touch", r)],
        ),
        (
            "wall_c",
            wall(7.0, 3.0),
            &[("c0", f), ("touch", f), ("c1", r), ("far", r)],
        ),
        ("top_b", top(7.0), &[("b1", f), ("c1", f)]),
    ];
    for (id, carrier, uses) in faces {
        m.surfaces.push(Surface {
            id: format!("{id}_"),
            carrier,
        });
        let outer = ring(&mut m, id, "rim", uses);
        m.faces.push(Face {
            id: id.into(),
            shell: "s".into(),
            surface: format!("{id}_"),
            sense: f,
            loops: FaceLoops::Classified {
                outer,
                inner: vec![],
            },
            tolerance: None,
        });
        m.shells[0].faces.push(id.into());
    }
    // the plate's top, which the posts stand on
    let feet = vec![
        ring(&mut m, "f1", "foot_a", &[("a0", r)]),
        ring(&mut m, "f1", "foot_b", &[("c0", r), ("b0", r)]),
    ];
    let FaceLoops::Classified { inner, .. } = &mut m.faces[1].loops else {
        unreachable!()
    };
    *inner = feet;
    m
}

/// Where a round post's seam lies on the line along which another post touches it, and each post has
/// its own copy of that line, the seam bounds the first post's material: the solid is read with one
/// edge of four fins there, clean, `18 * 12 * 4 + 6 pi (4^2 + 3^2)`. The seam was taken for a slit in
/// its face, and the body was refused (`RadialOrder`). So it is with the copy written from the other
/// end, and with a body whose faces all look inwards.
#[test]
fn a_post_whose_seam_lies_where_another_touches_it_is_read_clean() {
    let volume = 864.0 + 150.0 * PI;
    for inward in [false, true] {
        for (copied, back) in [
            ("wall_a", false),
            ("wall_a", true),
            ("wall_b", false),
            ("wall_b", true),
        ] {
            let mut m = two_posts_that_touch();
            let first = |c: &Coedge| c.owner_loop.starts_with("wall_a");
            let by = |c: &Coedge| first(c) == (copied == "wall_a");
            written_twice(&mut m, "touch", "copy", &by, back);
            if inward {
                for f in &mut m.faces {
                    f.sense = turned(f.sense);
                }
                for c in &mut m.coedges {
                    c.sense = turned(c.sense);
                }
                for l in &mut m.loops {
                    if let Boundary::Ring(r) = &mut l.boundary {
                        r.reverse();
                    }
                }
            }
            let what = format!("{copied} back {back} inward {inward}");
            touches_along_one_edge(&m, (12, 20, 11), volume, &what);
        }
    }
}
