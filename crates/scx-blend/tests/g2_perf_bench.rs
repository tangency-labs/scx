// Written for solidcorex. Apache-2.0.
//! Performance benchmark measuring wall-clock timings (`plan`, `blend_with`, `tessellate`)
//! for representative G1 and G2 fillets, 6-patch radial stars, 3x2 corners, curved-surface
//! G2 saddles, all-12-edge cubes, concave corners, and G2 rolling-ball corners.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::time::Instant;

use scx_blend::{
    BlendAsk, BlendOptions, CornerChoice, Order2Fill, SetBack, Size, TurnChoice, blend_with, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_tess::{MeshTolerance, display_mesh, spec_for, tessellate};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const G2_UNIMODAL: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::Unimodal,
};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn edge_at(body: &Brep, target: Point3) -> EdgeId {
    body.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            Some((e.id(), mid.distance(target)))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(id, d)| {
            assert!(d < 1e-2, "edge near {target:?} too far: {d}");
            id
        })
        .unwrap()
}

fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-5)
        .unwrap_or_else(|| panic!("no vertex at {q:?}"))
        .id()
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(
        p(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let dims = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    made::block(&frame, dims, &Document::default())
        .unwrap()
        .body
}

fn tilted_tower() -> (Brep, [EdgeId; 3]) {
    let doc = Document::default();
    let base_frame = Frame::new(
        p(-20.0, -20.0, -20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let base = made::block(&base_frame, [mm(40.0), mm(40.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let qy = 0.1625874647343426_f64;
    let qw = 0.9866941351357364_f64;
    let theta = 2.0 * qy.atan2(qw);
    let (st, ct) = theta.sin_cos();
    let rot_y = |v: Vec3| Vec3::new(v.x * ct + v.z * st, v.y, -v.x * st + v.z * ct);
    let tx = Vec3::new(-7.101509714721551, 0.0, 0.0);
    let origin = Point3::ORIGIN + rot_y(Vec3::new(-10.0, -10.0, -3.4)) + tx;
    let tower_frame = Frame::new(
        origin,
        rot_y(Vec3::new(0.0, 0.0, 1.0)),
        rot_y(Vec3::new(1.0, 0.0, 0.0)),
    )
    .unwrap();
    let top = made::block(&tower_frame, [mm(20.0), mm(20.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&base, &top, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let targets = [
        p(-10.88455289861724, 0.0, 20.0),
        p(-4.8297720746693455, 0.0, 37.87346311198343),
        p(-7.857162486643293, 10.0, 28.936731555991717),
    ];
    let edges = targets.map(|t| edge_at(&body, t));
    (body, edges)
}

fn tower() -> Brep {
    let base = block([-20.0, -20.0, -20.0], [20.0, 20.0, 20.0]);
    let top = block([-10.0, -10.0, 20.0], [10.0, 10.0, 36.6]);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&base, &top, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

fn cylinder_body(frame: &Frame, r: f64, from: f64, to: f64) -> Brep {
    let doc = Document::default();
    let a = Point2::new(r, 0.0);
    let b = Point2::new(-r, 0.0);
    let segs = vec![
        Segment::arc(Point2::ORIGIN, a, b, Sense::Forward),
        Segment::arc(Point2::ORIGIN, b, a, Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(from), mm(to)), &doc)
        .unwrap()
        .body
}

fn pipe_t_junction() -> (Brep, Vec<EdgeId>) {
    let fx = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let fz = Frame::WORLD;
    let main_pipe = cylinder_body(&fx, 16.0, -35.0, 35.0);
    let branch = cylinder_body(&fz, 10.0, 0.0, 35.0);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&main_pipe, &branch, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    // Pick all intersection edges around the saddle (both cylinders meet around z ~ 12..16).
    let saddle_edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let mid = curve.point(interval.mid());
            mid.x.abs() < 12.0 && mid.y.abs() < 12.0 && mid.z > 8.0 && mid.z < 20.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    (body, saddle_edges)
}

fn concave_l_corner() -> (Brep, VertexId, [EdgeId; 3]) {
    // 40x40x40 block minus 20x20x20 corner pocket at (+20, +20, +20) -> concave interior vertex at (0, 0, 0).
    let base = block([-20.0, -20.0, -20.0], [20.0, 20.0, 20.0]);
    let cut = block([0.0, 0.0, 0.0], [25.0, 25.0, 25.0]);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&base, &cut, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let v = vertex_at(&body, p(0.0, 0.0, 0.0));
    let edges = [
        edge_at(&body, p(10.0, 0.0, 0.0)),
        edge_at(&body, p(0.0, 10.0, 0.0)),
        edge_at(&body, p(0.0, 0.0, 10.0)),
    ];
    (body, v, edges)
}

struct TimingRow {
    name: String,
    plan_ms: f64,
    blend_ms: f64,
    tess_ms: f64,
    faces: usize,
    tris: usize,
    status: String,
}

fn time_case(name: &str, body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> TimingRow {
    let t0 = Instant::now();
    let (mut pbudget, pstop) = (Budget::unlimited(), Stop::new());
    let p_res = plan(body, asks, mm(1e-4), &mut pbudget, &pstop);
    let plan_ms = t0.elapsed().as_secs_f64() * 1000.0;
    if let Err(e) = p_res {
        return TimingRow {
            name: name.to_string(),
            plan_ms,
            blend_ms: 0.0,
            tess_ms: 0.0,
            faces: 0,
            tris: 0,
            status: format!("plan err: {e}"),
        };
    }

    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let t1 = Instant::now();
    let blended = blend_with(body, asks, opts, &mut cx);
    let blend_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let Ok(blended) = blended else {
        return TimingRow {
            name: name.to_string(),
            plan_ms,
            blend_ms,
            tess_ms: 0.0,
            faces: 0,
            tris: 0,
            status: format!("blend err: {}", blended.unwrap_err()),
        };
    };
    let b = &blended.done.body;
    let faces = b.faces().len();

    let tol = MeshTolerance::display(0.05);
    let spec = spec_for(&tol, b).unwrap().with_min_angle(0.25).unwrap();
    let (mut dbudget, dstop) = (Budget::unlimited(), Stop::new());
    let td = Instant::now();
    let dmesh = display_mesh(b, &spec, &mut dbudget, &dstop);
    let disp_ms = td.elapsed().as_secs_f64() * 1000.0;
    let dtris = dmesh
        .as_ref()
        .map(|(m, _)| m.triangles().len())
        .unwrap_or(0);
    if let Ok((dm, _)) = &dmesh
        && name.starts_with("tilted_tower")
    {
        let mut counts = std::collections::BTreeMap::<usize, usize>::new();
        for fid in dm.face_of() {
            *counts.entry(fid.index()).or_default() += 1;
        }
        eprintln!("  [{name}] display_mesh: {disp_ms:.2}ms total_tris={dtris} per-face={counts:?}");
    }
    let (mut tbudget, tstop) = (Budget::unlimited(), Stop::new());
    let t2 = Instant::now();
    let mesh = tessellate(b, &spec, &mut tbudget, &tstop);
    let tess_ms = t2.elapsed().as_secs_f64() * 1000.0;
    let (tris, status) = match mesh {
        Ok(m) => (
            m.triangles.len(),
            format!("ok (disp {disp_ms:.1}ms/{dtris}t)"),
        ),
        Err(e) => (0, format!("tess err: {e}")),
    };
    TimingRow {
        name: name.to_string(),
        plan_ms,
        blend_ms,
        tess_ms,
        faces,
        tris,
        status,
    }
}

#[test]
#[ignore = "performance benchmark; run explicitly with --ignored --nocapture"]
fn g2_perf_benchmark_suite() {
    let mut rows = Vec::new();

    // 1. Tilted tower G1 & G2
    let (tt_body, tt_edges) = tilted_tower();
    for (label, section) in [
        ("tilted_tower_g1_r2", Section::Circle),
        ("tilted_tower_g2_r2", G2_UNIMODAL),
    ] {
        let asks = vec![BlendAsk {
            edges: tt_edges.to_vec(),
            size: Size::Radius(mm(2.0)),
            section,
        }];
        let opts = BlendOptions {
            turn: TurnChoice::Mitre,
            order2_fill: Order2Fill::MinimumVariation,
            ..BlendOptions::default()
        };
        rows.push(time_case(label, &tt_body, &asks, &opts));
    }

    // 2. Tower G2 Setback (r=2, sb=4, convex + mixed 6-patch radial stars)
    let tw = tower();
    for (label, corner, mids) in [
        (
            "tower_convex_g2_r2_sb4",
            p(20.0, -20.0, 20.0),
            [p(0.0, -20.0, 20.0), p(20.0, 0.0, 20.0), p(20.0, -20.0, 0.0)],
        ),
        (
            "tower_mixed_g2_r2_sb4",
            p(10.0, -10.0, 20.0),
            [
                p(0.0, -10.0, 20.0),
                p(10.0, 0.0, 20.0),
                p(10.0, -10.0, 28.3),
            ],
        ),
    ] {
        let v = vertex_at(&tw, corner);
        let edges = mids.map(|q| edge_at(&tw, q));
        let asks: Vec<BlendAsk> = edges
            .iter()
            .map(|&e| BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(2.0)),
                section: G2_UNIMODAL,
            })
            .collect();
        let opts = BlendOptions {
            setbacks: edges
                .iter()
                .map(|&e| SetBack {
                    edge: e,
                    vertex: Some(v),
                    distance: mm(4.0),
                })
                .collect(),
            order2_fill: Order2Fill::MinimumVariation,
            ..BlendOptions::default()
        };
        rows.push(time_case(label, &tw, &asks, &opts));
    }

    // 3. All-12-edge G2 Cube (40x40x40, r=6, sb=12, 8 simultaneous 6-patch radial stars)
    let cube40 = block([0.0; 3], [40.0; 3]);
    let all_edges: Vec<EdgeId> = cube40.edges().map(scx_brep::Edge::id).collect();
    let asks = vec![BlendAsk {
        edges: all_edges.clone(),
        size: Size::Radius(mm(6.0)),
        section: G2_UNIMODAL,
    }];
    let mut setbacks = Vec::new();
    for &e in &all_edges {
        let ed = cube40.edge(e).unwrap();
        for v in [ed.start().id(), ed.end().id()] {
            setbacks.push(SetBack {
                edge: e,
                vertex: Some(v),
                distance: mm(12.0),
            });
        }
    }
    let opts = BlendOptions {
        setbacks,
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    rows.push(time_case("cube40_12e_g2_r6_sb12", &cube40, &asks, &opts));

    // 4. Pipe T-junction (R16 U R10, r=3 curved 3D G2 saddle)
    let (pipe, saddle_edges) = pipe_t_junction();
    let asks = vec![BlendAsk {
        edges: saddle_edges,
        size: Size::Radius(mm(3.0)),
        section: G2_UNIMODAL,
    }];
    let opts = BlendOptions {
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    rows.push(time_case("pipe_t_r16_r10_g2_r3", &pipe, &asks, &opts));

    // 5. Concave 3-edge interior corner (r=4, sb=8)
    let (conc_body, conc_v, conc_edges) = concave_l_corner();
    let asks: Vec<BlendAsk> = conc_edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(4.0)),
            section: G2_UNIMODAL,
        })
        .collect();
    let opts = BlendOptions {
        setbacks: conc_edges
            .iter()
            .map(|&e| SetBack {
                edge: e,
                vertex: Some(conc_v),
                distance: mm(8.0),
            })
            .collect(),
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    rows.push(time_case("concave_3e_g2_r4_sb8", &conc_body, &asks, &opts));

    // 6. G2 rolling-ball 3-edge corner (r=2 & r=5)
    let rb_edges = [
        edge_at(&cube40, p(20.0, 40.0, 40.0)),
        edge_at(&cube40, p(40.0, 20.0, 40.0)),
        edge_at(&cube40, p(40.0, 40.0, 20.0)),
    ];
    for (label, r) in [("rolling_ball_g2_r2", 2.0), ("rolling_ball_g2_r5", 5.0)] {
        let asks = vec![BlendAsk {
            edges: rb_edges.to_vec(),
            size: Size::Radius(mm(r)),
            section: G2_UNIMODAL,
        }];
        let opts = BlendOptions {
            corner: CornerChoice::RollingBall,
            ..BlendOptions::default()
        };
        rows.push(time_case(label, &cube40, &asks, &opts));
    }

    println!(
        "\n{:<26} {:>9} {:>10} {:>9} {:>10} {:>6} {:>7}  {}",
        "Case", "plan(ms)", "blend(ms)", "tess(ms)", "total(ms)", "faces", "tris", "status"
    );
    println!("{}", "-".repeat(95));
    for r in &rows {
        let total = r.plan_ms + r.blend_ms + r.tess_ms;
        println!(
            "{:<26} {:>9.2} {:>10.2} {:>9.2} {:>10.2} {:>6} {:>7}  {}",
            r.name, r.plan_ms, r.blend_ms, r.tess_ms, total, r.faces, r.tris, r.status
        );
    }
}
