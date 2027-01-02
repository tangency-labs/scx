// Written for solidcorex. Apache-2.0.
//! Surfaces given by their definition are read by their net, and the reader says so for each face.
//!
//! The bodies are written out by hand: a rod with both rims rounded, a round plate with the rim of
//! its hole rounded, a boss with a round at its foot, and a box with three edges rounded and the ball
//! where they meet. Each round is a `Defined` surface whose net is worked out here from its circle.
//! The volumes are closed forms (Pappus for the turned ones), and the bodies cut in half and moved
//! outward by 0.5 have theirs.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_cadir::definition::{
    Against, BallPatch, Blend, Claim, ClaimBasis, CurveForm, Defined, Offset, Section, Size,
    Source, Support, SurfaceDefinition,
};
use scx_cadir::{
    Body, BodyKind, Boundary, Cause, Coedge, Curve, CurveCarrier, Edge, EdgeCarrier, Face,
    FaceLoops, Frame, Gaps, Kind, LeftOut, LengthUnit, Loop, Model, NotKept, NurbsCurve,
    NurbsPcurve, NurbsSurface, Pcurve, Placement, Region, RegionRead, Sense, Shell, Surface,
    SurfaceCarrier, Vertex, WhyLeftOut, read,
};
use scx_check::{Class, Scope};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface as Made;

type P = [f64; 3];

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn add(a: P, b: P) -> P {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// A model of one body of one shell, made a face at a time.
struct Part(Model);

impl Part {
    fn new() -> Self {
        Self(Model {
            units: LengthUnit::Millimetre,
            tolerance: Some(1e-5),
            description: vec![],
            bodies: vec![Body {
                id: "body".into(),
                name: None,
                kind: BodyKind::Solid,
                regions: vec!["region".into()],
                placement: None,
            }],
            regions: vec![Region {
                id: "region".into(),
                body: "body".into(),
                shells: vec!["shell".into()],
            }],
            shells: vec![Shell {
                id: "shell".into(),
                region: "region".into(),
                faces: vec![],
                wire_edges: vec![],
                free_vertices: vec![],
            }],
            faces: vec![],
            loops: vec![],
            coedges: vec![],
            edges: vec![],
            vertices: vec![],
            curves: vec![],
            surfaces: vec![],
            sources: vec![],
        })
    }

    fn vertex(&mut self, id: &str, point: P) {
        self.0.vertices.push(Vertex {
            id: id.into(),
            point,
            tolerance: None,
        });
    }

    /// The edge `from-to` on `carrier`, a curve of the same name.
    fn edge(&mut self, from: &str, to: &str, carrier: CurveCarrier) {
        let id = format!("{from}-{to}");
        self.0.curves.push(Curve {
            id: id.clone(),
            carrier,
        });
        self.0.edges.push(Edge {
            id: id.clone(),
            carrier: EdgeCarrier::Curve(id),
            start: from.into(),
            end: to.into(),
            tolerance: None,
        });
    }

    /// The face `id` on `carrier`, a surface of the same name, its loops the edges in turn, each
    /// run forward or not.
    fn face(
        &mut self,
        id: &str,
        carrier: SurfaceCarrier,
        sense: Sense,
        loops: &[Vec<(String, bool)>],
    ) {
        self.0.surfaces.push(Surface {
            id: id.into(),
            carrier,
        });
        let mut ids = vec![];
        for (k, ring) in loops.iter().enumerate() {
            let l = format!("{id}.{k}");
            let mut uses = vec![];
            for (j, (edge, forward)) in ring.iter().enumerate() {
                let c = format!("{l}.{j}");
                self.0.coedges.push(Coedge {
                    id: c.clone(),
                    owner_loop: l.clone(),
                    edge: edge.clone(),
                    sense: if *forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    pcurve: None,
                });
                uses.push(c);
            }
            self.0.loops.push(Loop {
                id: l.clone(),
                face: id.into(),
                boundary: Boundary::Ring(uses),
            });
            ids.push(l);
        }
        self.0.faces.push(Face {
            id: id.into(),
            shell: "shell".into(),
            surface: id.into(),
            sense,
            loops: FaceLoops::Unspecified(ids),
            tolerance: None,
        });
        self.0.shells[0].faces.push(id.into());
    }
}

/// A plane's frame, or a cylinder's or circle's: `x` any direction that is not the axis.
fn frame(origin: P, axis: P, x: P) -> Frame {
    Frame { origin, axis, x }
}

/// A net of degrees `(u, v)` on one span each way, or on the four quarters of a turn in u.
fn net(u_degree: u32, v_degree: u32, points: Vec<Vec<P>>, weights: Vec<Vec<f64>>) -> NurbsSurface {
    let clamped = |degree: u32| {
        let n = degree as usize + 1;
        [vec![0.0; n], vec![1.0; n]].concat()
    };
    let turn = || {
        let inner = [0.25, 0.5, 0.75].iter().flat_map(|&k| [k, k]);
        [vec![0.0; 3], inner.collect(), vec![1.0; 3]].concat()
    };
    NurbsSurface {
        u_degree,
        v_degree,
        u_knots: if points.len() == 9 {
            turn()
        } else {
            clamped(u_degree)
        },
        v_knots: clamped(v_degree),
        points,
        weights: Some(weights),
        u_periodic: false,
        v_periodic: false,
    }
}

const W: f64 = FRAC_1_SQRT_2;

/// The conic from `a` to `b` about the corner `c`, of weight `w` there, turned about z: `u` once
/// round from the xz plane, `v` from `a` to `b`. Points are (distance from the axis, height).
fn turned(a: [f64; 2], c: [f64; 2], b: [f64; 2], w: f64) -> NurbsSurface {
    let round = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let at = |k: usize| if k % 2 == 1 { W } else { 1.0 };
    let points = round.iter();
    let points = points.map(|[x, y]| [a, c, b].map(|[r, z]| [r * x, r * y, z]).to_vec());
    let weights = (0..9).map(|k| [1.0, w, 1.0].map(|v| v * at(k)).to_vec());
    net(2, 2, points.collect(), weights.collect())
}

/// A round's definition beside its net: constant radius `r` between the surfaces `supports`.
fn round(net: NurbsSurface, supports: [&str; 2], r: f64) -> SurfaceCarrier {
    let support = |id: &str| Support {
        surface: id.into(),
        side: None,
        foot: None,
        stated_kind: None,
        stands_for: None,
    };
    defined(
        net,
        SurfaceDefinition::Blend(Box::new(Blend {
            supports: supports.map(support),
            spine: None,
            size: Size::Constant(r),
            section: Section::Circle,
            asked: None,
            exact: None,
        })),
    )
}

/// What the model claims of every net here: an estimate, which the reader hands on.
const CLAIM: Claim = Claim {
    bound: Some(2e-9),
    basis: ClaimBasis::Estimated,
    against: Against::Definition,
    aim: None,
};

fn defined(net: NurbsSurface, definition: SurfaceDefinition) -> SurfaceCarrier {
    SurfaceCarrier::Defined(Box::new(Defined {
        net,
        weighted: false,
        definition,
        source: None,
        placement: None,
        map: None,
        claim: CLAIM,
    }))
}

/// What joins two corners of a turned body's outline.
#[derive(Clone, Copy)]
enum Run {
    /// A line: a flat, or a wall about the axis.
    Line,
    /// A round that is tangent at both ends to the lines through the corner, a quarter circle of
    /// radius 2 (weight `W`) or another conic.
    Round { corner: [f64; 2], w: f64 },
}

/// The body whose outline, counter-clockwise in (distance from the axis, height), is turned about z.
/// Its faces are `f0`, `f1` and on in the outline's order; those on a round are defined.
fn turned_body(outline: &[([f64; 2], Run)]) -> Model {
    let mut part = Part::new();
    let n = outline.len();
    let up = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    for (k, ([r, z], _)) in outline.iter().enumerate() {
        if *r > 0.0 {
            let v = format!("v{k}");
            part.vertex(&v, [*r, 0.0, *z]);
            let carrier = CurveCarrier::Circle {
                frame: frame([0.0, 0.0, *z], up, x),
                radius: *r,
            };
            part.edge(&v, &v, carrier);
        }
    }
    for k in 0..n {
        let ((a, run), (b, _)) = (outline[k], outline[(k + 1) % n]);
        if a[0] == 0.0 && b[0] == 0.0 {
            continue;
        }
        let id = format!("f{k}");
        let circle = |k: usize| format!("v{k}-v{k}");
        let mut loops = vec![];
        if b[0] > 0.0 {
            loops.push(vec![(circle((k + 1) % n), false)]);
        }
        if a[0] > 0.0 {
            loops.push(vec![(circle(k), true)]);
        }
        let (carrier, sense) = match run {
            Run::Round { corner, w } => {
                let beside = [(k + n - 1) % n, (k + 1) % n].map(|k| format!("f{k}"));
                let beside = [beside[0].as_str(), beside[1].as_str()];
                (round(turned(a, corner, b, w), beside, 2.0), Sense::Forward)
            }
            Run::Line if a[1] == b[1] => {
                let axis = if b[0] > a[0] { [0.0, 0.0, -1.0] } else { up };
                let frame = frame([0.0, 0.0, a[1]], axis, x);
                (SurfaceCarrier::Plane { frame }, Sense::Forward)
            }
            Run::Line => {
                let frame = frame([0.0, 0.0, 0.0], up, x);
                let radius = a[0];
                let sense = if b[1] > a[1] {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                (SurfaceCarrier::Cylinder { frame, radius }, sense)
            }
        };
        part.face(&id, carrier, sense, &loops);
    }
    part.0
}

/// The round of radius `r` on a rod's rim of radius `of`: what it takes off.
fn rim(of: f64, r: f64) -> f64 {
    let quarter = PI * r * r / 4.0 * (of - r + 4.0 * r / (3.0 * PI));
    2.0 * PI * (r * r * (of - r / 2.0) - quarter)
}

/// The round of radius `r` on a hole's rim of radius `of`, which takes that off, or at a boss's foot,
/// which adds it.
fn mouth(of: f64, r: f64) -> f64 {
    let quarter = PI * r * r / 4.0 * (of + r - 4.0 * r / (3.0 * PI));
    2.0 * PI * (r * r * (of + r / 2.0) - quarter)
}

const fn about(corner: [f64; 2]) -> Run {
    Run::Round { corner, w: W }
}

/// A rod of radius 10 and height 20, both rims rounded 2, its rounds conics of weight `w`.
fn rod(w: f64) -> Model {
    let about = |corner| Run::Round { corner, w };
    turned_body(&[
        ([0.0, 0.0], Run::Line),
        ([8.0, 0.0], about([10.0, 0.0])),
        ([10.0, 2.0], Run::Line),
        ([10.0, 18.0], about([10.0, 20.0])),
        ([8.0, 20.0], Run::Line),
        ([0.0, 20.0], Run::Line),
    ])
}

/// A round plate of radius 30, 10 thick, with a hole of radius 6, its upper rim rounded 2.
fn holed() -> Model {
    turned_body(&[
        ([6.0, 0.0], Run::Line),
        ([30.0, 0.0], Run::Line),
        ([30.0, 10.0], Run::Line),
        ([8.0, 10.0], about([6.0, 10.0])),
        ([6.0, 8.0], Run::Line),
    ])
}

/// A round plate of radius 30, 10 thick, with a boss of radius 9 and height 12 on it, 2 round its
/// foot.
fn boss() -> Model {
    turned_body(&[
        ([0.0, 0.0], Run::Line),
        ([30.0, 0.0], Run::Line),
        ([30.0, 10.0], Run::Line),
        ([11.0, 10.0], about([9.0, 10.0])),
        ([9.0, 12.0], Run::Line),
        ([9.0, 22.0], Run::Line),
        ([0.0, 22.0], Run::Line),
    ])
}

/// The box's size, and the radius of its rounds.
const BOX: [f64; 3] = [30.0, 24.0, 18.0];
const R: f64 = 3.0;

/// The box [`BOX`] from the origin with the three edges at its far corner rounded [`R`], and the ball
/// there, a patch whose net shrinks to a point at its upper corner.
fn corner_box() -> Model {
    let [x, y, z] = BOX;
    let c = [x - R, y - R, z - R];
    let mut part = Part::new();
    for (id, p) in [
        ("o", [0.0, 0.0, 0.0]),
        ("d", [x, 0.0, 0.0]),
        ("e", [0.0, y, 0.0]),
        ("f", [0.0, 0.0, z]),
        ("pz", [c[0], c[1], z]),
        ("py", [c[0], y, c[2]]),
        ("px", [x, c[1], c[2]]),
        ("a1", [0.0, c[1], z]),
        ("a2", [0.0, y, c[2]]),
        ("b1", [c[0], 0.0, z]),
        ("b2", [x, 0.0, c[2]]),
        ("c1", [c[0], y, 0.0]),
        ("c2", [x, c[1], 0.0]),
    ] {
        part.vertex(id, p);
    }
    for (from, to, centre) in [
        ("a1", "a2", [0.0, c[1], c[2]]),
        ("b1", "b2", [c[0], 0.0, c[2]]),
        ("c1", "c2", [c[0], c[1], 0.0]),
        ("pz", "py", c),
        ("py", "px", c),
        ("px", "pz", c),
    ] {
        let at = |id: &str| part.0.vertices.iter().find(|v| v.id == id).unwrap().point;
        let (a, b) = (sub(at(from), centre), sub(at(to), centre));
        let carrier = CurveCarrier::Circle {
            frame: frame(centre, cross(a, b), a),
            radius: R,
        };
        part.edge(from, to, carrier);
    }
    // The quarter cylinder between two flats, from the line at `a` to the one at `b`, `to` along.
    let wall = |a: P, corner: P, b: P, to: P, supports| {
        let row = |by: P| vec![add(a, by), add(corner, by), add(b, by)];
        let w = vec![1.0, W, 1.0];
        let n = net(1, 2, vec![row([0.0; 3]), row(to)], vec![w.clone(), w]);
        round(n, supports, R)
    };
    let ball = {
        let (around, up) = (
            [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        );
        let w = [1.0, W, 1.0];
        let points = around.map(|[a, b]| {
            up.map(|[s, h]| add(c, [R * a * s, R * b * s, R * h]))
                .to_vec()
        });
        let weights = w.map(|u| w.map(|v| u * v).to_vec());
        let ball = BallPatch {
            centre: c,
            radius: R,
        };
        defined(
            net(2, 2, points.to_vec(), weights.to_vec()),
            SurfaceDefinition::BallPatch(ball),
        )
    };
    let flat = |origin: P, axis: P, x: P| SurfaceCarrier::Plane {
        frame: frame(origin, axis, x),
    };
    let (i, j, k) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let minus = |a: P| a.map(|x| -x);
    let faces: [(&str, SurfaceCarrier, &[&str]); 10] = [
        ("top", flat([0.0, 0.0, z], k, i), &["f", "b1", "pz", "a1"]),
        (
            "bottom",
            flat([0.0; 3], minus(k), i),
            &["o", "e", "c1", "c2", "d"],
        ),
        ("right", flat([x, 0.0, 0.0], i, j), &["d", "c2", "px", "b2"]),
        (
            "left",
            flat([0.0; 3], minus(i), j),
            &["o", "f", "a1", "a2", "e"],
        ),
        ("back", flat([0.0, y, 0.0], j, i), &["e", "a2", "py", "c1"]),
        (
            "front",
            flat([0.0; 3], minus(j), i),
            &["o", "d", "b2", "b1", "f"],
        ),
        (
            "along-x",
            wall(
                [0.0, c[1], z],
                [0.0, y, z],
                [0.0, y, c[2]],
                [c[0], 0.0, 0.0],
                ["top", "back"],
            ),
            &["a1", "pz", "py", "a2"],
        ),
        (
            "along-y",
            wall(
                [c[0], c[1], z],
                [x, c[1], z],
                [x, c[1], c[2]],
                [0.0, -c[1], 0.0],
                ["top", "right"],
            ),
            &["pz", "b1", "b2", "px"],
        ),
        (
            "along-z",
            wall(
                [x, c[1], c[2]],
                [x, y, c[2]],
                [c[0], y, c[2]],
                [0.0, 0.0, -c[2]],
                ["right", "back"],
            ),
            &["c2", "c1", "py", "px"],
        ),
        ("ball", ball, &["py", "pz", "px"]),
    ];
    for (id, carrier, corners) in faces {
        let mut ring = vec![];
        for (n, from) in corners.iter().enumerate() {
            let to = corners[(n + 1) % corners.len()];
            let has = |id: &str| part.0.edges.iter().any(|e| e.id == id);
            let (there, back) = (format!("{from}-{to}"), format!("{to}-{from}"));
            if has(&back) {
                ring.push((back, false));
                continue;
            }
            if !has(&there) {
                let at = |id: &str| part.0.vertices.iter().find(|v| v.id == id).unwrap().point;
                let (origin, end) = (at(from), at(to));
                let direction = sub(end, origin);
                part.edge(from, to, CurveCarrier::Line { origin, direction });
            }
            ring.push((there, true));
        }
        part.face(id, carrier, Sense::Forward, &[ring]);
    }
    part.0
}

/// The volume of [`corner_box`] with sides of `s` and rounds of `r`.
fn corner_volume([x, y, z]: [f64; 3], r: f64) -> f64 {
    let run = (x - r) + (y - r) + (z - r);
    x * y * z - (1.0 - FRAC_PI_4) * r * r * run - (1.0 - PI / 6.0) * r * r * r
}

fn region(m: &Model) -> RegionRead {
    let r = with_cx(|cx| read(m, Gaps::AsWritten, cx)).unwrap();
    let body = r.bodies.into_iter().next().unwrap().outcome.unwrap();
    body.regions.into_iter().next().unwrap()
}

/// The region's body, every face of it read.
fn whole(r: RegionRead) -> Brep {
    assert!(r.refused.is_empty(), "{:?}", r.refused);
    r.outcome.unwrap().body
}

/// A clean solid whose volume is `want`, as near as its own stated error and rounding.
fn holds(b: &Brep, want: f64, what: &str) {
    holds_within(b, want, 0.0, what);
}

/// [`holds`], or `off` farther.
fn holds_within(b: &Brep, want: f64, off: f64, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.is_clean(), "{what}: {report:?}");
    let (accuracy, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
    let v = volume(
        b,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    let near = v.error + 1e-10 * want + off;
    assert!((v.value - want).abs() <= near, "{what}: {v:?}, not {want}");
}

/// `b` without the part of it in the block from `lo`, of `size`.
fn cut(b: &Brep, lo: P, size: P) -> Brep {
    let at = scx_num::frame::Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let tool = with_cx(|cx| block(&at.unwrap(), size.map(Length::from_mm), cx)).unwrap();
    with_cx(|cx| boolean(b, &tool.body, BooleanOp::Subtract, cx))
        .unwrap_or_else(|e| panic!("cut: {e}"))
        .body
}

/// `b` with every face moved outward by `d`.
fn grown(b: &Brep, d: f64) -> Brep {
    let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("grown: {e}"))
        .body
}

fn left_out(id: &str, of: NotKept, why: WhyLeftOut) -> LeftOut {
    LeftOut {
        kind: Kind::Face,
        id: id.into(),
        of,
        why,
        claim: CLAIM,
    }
}

fn kept_as_nets(ids: &[&str]) -> Vec<LeftOut> {
    let out = |id: &&str| left_out(id, NotKept::Blend, WhyLeftOut::NotRead);
    ids.iter().map(out).collect()
}

/// The surface the face `id` of the region is read on.
fn on(r: &RegionRead, m: &Model, id: &str) -> Made {
    let l = r.outcome.as_ref().unwrap();
    let i = m.faces.iter().position(|f| f.id == id).unwrap();
    let k = scx_cadir::key::key(Kind::Face, i);
    let f = l.faces.iter().find(|f| f.0 == k).unwrap().1;
    l.body.face(f).unwrap().surface().clone()
}

/// A rod, a hole and a boss: each round is read by its net, which is a torus, and named with what was
/// left out. The body has its volume, and so has half of it and the body moved outward by 0.5.
#[test]
fn turned_rounds_are_read_by_their_nets() {
    let flat = |r: f64, h: f64| PI * r * r * h;
    let rod_of = |r: f64, h: f64, round: f64| flat(r, h) - 2.0 * rim(r, round);
    let holed_of = |r, h, hole, round| flat(r, h) - flat(hole, h) - mouth(hole, round);
    let boss_of = |r, h, b, up, round| flat(r, h) + flat(b, up) + mouth(b, round);
    for (what, m, rounds, volume, outward) in [
        (
            "rod",
            rod(W),
            vec!["f1", "f3"],
            rod_of(10.0, 20.0, 2.0),
            rod_of(10.5, 21.0, 2.5),
        ),
        (
            "hole",
            holed(),
            vec!["f3"],
            holed_of(30.0, 10.0, 6.0, 2.0),
            holed_of(30.5, 11.0, 5.5, 2.5),
        ),
        (
            "boss",
            boss(),
            vec!["f3"],
            boss_of(30.0, 10.0, 9.0, 12.0, 2.0),
            boss_of(30.5, 11.0, 9.5, 12.0, 1.5),
        ),
    ] {
        let r = region(&m);
        assert_eq!(r.left_out, kept_as_nets(&rounds), "{what}");
        for f in &rounds {
            let Made::Torus(t) = on(&r, &m, f) else {
                panic!("{what}: {f} is no torus");
            };
            assert!((t.minor().mm() - 2.0).abs() < 1e-9, "{what}: {t:?}");
        }
        let b = whole(r);
        holds(&b, volume, what);
        let half = cut(&b, [0.0, -40.0, -5.0], [40.0, 80.0, 40.0]);
        holds(&half, volume / 2.0, &format!("half the {what}"));
        holds(
            &grown(&b, 0.5),
            outward,
            &format!("the {what} moved outward"),
        );
    }
}

/// A rim round's net is the torus where it is one within the allowance of 1e-5, and stays a net where
/// it is bent by 2e-5; the definition is left out of both, and both say so. Each quarter of the turn is
/// bent along the axis, up and down in turn and not at its ends, so the net's volume stays to the last;
/// the torus that stands for a net may be off it by the bend, times the round's area of 183.
#[test]
fn a_bent_round_stays_its_net() {
    let want = 2000.0 * PI - 2.0 * rim(10.0, 2.0);
    for (bent, torus) in [(0.0, true), (2e-6, true), (2e-5, false)] {
        let mut m = rod(W);
        // At the middle of a quarter and of the section, a control point's part is 3 - 2 sqrt 2, and
        // the normal is 45 degrees from the axis.
        let by = bent / ((3.0 - 2.0 * 2.0_f64.sqrt()) * W);
        for (k, row) in surface_of(&mut m, "f3").net.points.iter_mut().enumerate() {
            row[1][2] += [0.0, by, 0.0, -by][k % 4];
        }
        let r = region(&m);
        assert!(r.refused.is_empty(), "{bent}: {:?}", r.refused);
        assert_eq!(r.left_out, kept_as_nets(&["f1", "f3"]), "{bent}");
        let off = match on(&r, &m, "f3") {
            Made::Torus(_) if torus => 183.0 * bent,
            Made::Nurbs(_) if !torus => 0.0,
            other => panic!("{bent}: {other:?}"),
        };
        holds_within(&whole(r), want, off, "rod");
    }
}

/// A claim that is no length is none, and never 0.
#[test]
fn a_claim_that_is_no_length_is_none() {
    for bound in [None, Some(f64::NAN), Some(f64::INFINITY), Some(-1.0)] {
        let mut m = rod(W);
        surface_of(&mut m, "f1").claim.bound = bound;
        assert_eq!(region(&m).left_out[0].claim.bound, None);
    }
}

/// A round whose net is no torus stays that net: a conic of weight 1, a parabola, on both rims of the
/// rod. Between the corner and a parabola tangent at 2 from it lie 4/6 of area, its centroid 2/5 in.
#[test]
fn a_round_that_is_no_torus_stays_its_net() {
    let m = rod(1.0);
    let r = region(&m);
    assert_eq!(r.left_out, kept_as_nets(&["f1", "f3"]));
    assert!(matches!(on(&r, &m, "f1"), Made::Nurbs(_)));
    let b = whole(r);
    let off = 2.0 * PI * (10.0 * 4.0 / 6.0 - 8.0 / 30.0);
    let want = 2000.0 * PI - 2.0 * off;
    holds(&b, want, "rod");
    let half = cut(&b, [0.0, -40.0, -5.0], [40.0, 80.0, 40.0]);
    holds(&half, want / 2.0, "half the rod");
}

/// The corner of three rounds: the straight rounds are read by their nets, which are cylinders, and
/// the ball is the sphere it states, to the bit, with nothing left out of it.
#[test]
fn a_corner_of_three_rounds_has_its_ball() {
    let m = corner_box();
    let r = region(&m);
    assert_eq!(r.left_out, kept_as_nets(&["along-x", "along-y", "along-z"]));
    assert!(matches!(on(&r, &m, "along-x"), Made::Cylinder(_)));
    let Made::Sphere(s) = on(&r, &m, "ball") else {
        panic!("the ball is no sphere");
    };
    assert_eq!(s.radius().mm(), R);
    assert_eq!(s.frame().origin(), Point3::new(27.0, 21.0, 15.0));
    let b = whole(r);
    let volume = corner_volume(BOX, R);
    holds(&b, volume, "box");
    // Half the box without the corner: one round of it runs there.
    let [x, y, z] = BOX;
    let off = x / 2.0 * (y * z - (1.0 - FRAC_PI_4) * R * R);
    let far = cut(&b, [-5.0, -5.0, -5.0], [x / 2.0 + 5.0, 40.0, 40.0]);
    holds(&far, volume - off, "half the box");
    let bigger = corner_volume(BOX.map(|s| s + 1.0), R + 0.5);
    holds(&grown(&b, 0.5), bigger, "the box moved outward");
}

fn surface_of<'m>(m: &'m mut Model, id: &str) -> &'m mut Defined {
    let s = m.surfaces.iter_mut().find(|s| s.id == id).unwrap();
    match &mut s.carrier {
        SurfaceCarrier::Defined(d) => d,
        other => panic!("{other:?}"),
    }
}

/// Every definition is read by the net, whatever it says: what an offset is made from may be missing,
/// and the claim may be anything. The body is the one of the bare nets.
#[test]
fn the_net_is_read_whatever_the_definition_says() {
    let mut bare = rod(W);
    for s in &mut bare.surfaces {
        if let SurfaceCarrier::Defined(d) = &s.carrier {
            s.carrier = SurfaceCarrier::Nurbs(d.net.clone());
        }
    }
    let plain = region(&bare);
    assert!(plain.left_out.is_empty());
    let plain = whole(plain);
    let mut m = rod(W);
    let d = surface_of(&mut m, "f1");
    d.definition = SurfaceDefinition::Offset(Offset {
        base: "nothing".into(),
        distance: 1e300,
    });
    d.claim.bound = Some(5.0);
    let r = region(&m);
    let mut offset = left_out("f1", NotKept::Offset, WhyLeftOut::NotRead);
    offset.claim.bound = Some(5.0);
    assert_eq!(r.left_out[0], offset);
    let b = whole(r);
    // An analytic surface whose form the net is, the surface missing too.
    let form = scx_cadir::definition::Form {
        surface: "nothing".into(),
        start: None,
    };
    surface_of(&mut m, "f1").definition = SurfaceDefinition::Form(form);
    let r = region(&m);
    assert_eq!(r.left_out[0].of, NotKept::SurfaceForm);
    let formed = whole(r);
    let same = |a: &Brep, b: &Brep| {
        let faces = a.faces().zip(b.faces());
        faces.fold(a.faces().count() == b.faces().count(), |ok, (f, g)| {
            ok && f.surface() == g.surface()
        })
    };
    assert!(same(&b, &plain) && same(&formed, &plain));
}

/// A claim allows nothing. The circle where the round meets the wall is 0.01 off the net: with a claim
/// of 1 the region is what it is with the bare net, which states no such distance.
#[test]
fn a_claim_does_not_widen_an_edge() {
    let mut m = rod(W);
    let d = surface_of(&mut m, "f1");
    for row in &mut d.net.points {
        for p in row {
            p[2] += 0.01;
        }
    }
    d.claim.bound = Some(1.0);
    let mut bare = m.clone();
    let net = surface_of(&mut bare, "f1").net.clone();
    bare.surfaces
        .iter_mut()
        .find(|s| s.id == "f1")
        .unwrap()
        .carrier = SurfaceCarrier::Nurbs(net);
    let says = |m: &Model| {
        let r = region(m);
        let out = r.outcome.map(|l| {
            let raised = l
                .raised
                .iter()
                .map(|x| format!("{x:?}"))
                .collect::<Vec<_>>();
            (l.kind, raised, l.findings.is_clean())
        });
        (format!("{:?}", r.refused), format!("{out:?}"))
    };
    assert_eq!(says(&m), says(&bare));
}

/// The ball is taken as stated only where the net is shown to lie on that sphere within the face's own
/// tolerance: a looser face elsewhere allows it nothing. Else the net is read, and the reason named.
#[test]
fn a_ball_is_held_to_its_own_face() {
    let ball = |m: &mut Model, f: &dyn Fn(&mut Defined)| f(surface_of(m, "ball"));
    let off = |d: &mut Defined| {
        let centre = [27.0 + 1e-4, 21.0, 15.0];
        d.definition = SurfaceDefinition::BallPatch(BallPatch { centre, radius: R });
    };
    let set = |m: &mut Model, id: &str, t: f64| {
        m.faces.iter_mut().find(|f| f.id == id).unwrap().tolerance = Some(t);
    };
    let of_ball = |r: &RegionRead| r.left_out.iter().find(|l| l.id == "ball").cloned();
    // The ball's own face allows 1e-3: the sphere stated, to whichever side it is off. One corner of the
    // net is a pole of the sphere the net lies on.
    let mut refused = vec![];
    for by in [
        [1e-9, 0.0, 0.0],
        [5e-6, 0.0, 0.0],
        [1e-5, 0.0, 0.0],
        [1e-4, 0.0, 0.0],
        [0.0, -1e-4, 0.0],
        [0.0, 0.0, 1e-4],
        [6e-5, 6e-5, -6e-5],
    ] {
        let centre = add([27.0, 21.0, 15.0], by);
        let mut m = corner_box();
        ball(&mut m, &|d| {
            d.definition = SurfaceDefinition::BallPatch(BallPatch { centre, radius: R });
        });
        set(&mut m, "ball", 1e-3);
        let r = region(&m);
        assert_eq!(of_ball(&r), None, "{by:?}");
        if let Err(e) = &r.outcome {
            refused.push(format!("{by:?}: {e:?}"));
            continue;
        }
        let Made::Sphere(s) = on(&r, &m, "ball") else {
            panic!("no sphere, {by:?}");
        };
        let at = s.frame().origin();
        assert_eq!([at.x, at.y, at.z], centre);
        // The eighth of the sphere, 14.2 mm2, is moved by 1.1e-4 at most.
        let what = format!("{by:?}");
        holds_within(&whole(r), corner_volume(BOX, R), 2e-3, &what);
    }
    assert!(refused.is_empty(), "{refused:#?}");
    // Another face does, and the ball's states nothing but the model's 1e-5.
    let mut m = corner_box();
    ball(&mut m, &off);
    set(&mut m, "bottom", 1e-3);
    let r = region(&m);
    let why = of_ball(&r).unwrap().why;
    let WhyLeftOut::NotShown {
        bound: Some(bound),
        limit,
    } = why
    else {
        panic!("{why:?}");
    };
    assert!((bound - 1e-4).abs() < 1e-9 && limit == 1e-5, "{why:?}");
    assert!(matches!(on(&r, &m, "ball"), Made::Nurbs(_)));
    holds(&whole(r), corner_volume(BOX, R), "box");
    // Another radius, no radius, and numbers that are none.
    for (radius, why) in [
        (R + 1e-3, None),
        (0.0, Some(WhyLeftOut::Unusable)),
        (-R, Some(WhyLeftOut::Unusable)),
        (f64::NAN, Some(WhyLeftOut::Unusable)),
    ] {
        let mut m = corner_box();
        let centre = [27.0, 21.0, 15.0];
        ball(&mut m, &|d| {
            d.definition = SurfaceDefinition::BallPatch(BallPatch { centre, radius });
        });
        let r = region(&m);
        let got = of_ball(&r).unwrap().why;
        match why {
            Some(why) => assert_eq!(got, why, "{radius}"),
            None => assert!(matches!(got, WhyLeftOut::NotShown { .. }), "{got:?}"),
        }
        holds(&whole(r), corner_volume(BOX, R), "box");
    }
}

/// A ball stated in another unit and put where it is by a turn, a mirror and a scale is the same
/// sphere; one whose source or placement cannot be used is left out by that name, and so is one that
/// stands on a placed surface.
#[test]
fn a_ball_from_a_source() {
    let inches = |id: &str| Source {
        id: id.into(),
        units: LengthUnit::Inch,
        surfaces: vec![],
        curves: vec![],
    };
    // (x, y, z) to (2y, 2x, 2z) and by (1, 2, 3): a mirror.
    let rows = [
        [0.0, 2.0, 0.0, 1.0],
        [2.0, 0.0, 0.0, 2.0],
        [0.0, 0.0, 2.0, 3.0],
    ];
    let make = |rows: [[f64; 4]; 3], sources: Vec<Source>| {
        let mut m = corner_box();
        m.sources = sources;
        let d = surface_of(&mut m, "ball");
        // Back from (27, 21, 15) and 3.
        d.definition = SurfaceDefinition::BallPatch(BallPatch {
            centre: [9.5 / 25.4, 13.0 / 25.4, 6.0 / 25.4],
            radius: 1.5 / 25.4,
        });
        d.source = Some("other".into());
        d.placement = Some(Placement { rows });
        m
    };
    let why = |m: &Model| {
        let r = region(m);
        let why = r.left_out.iter().find(|l| l.id == "ball").map(|l| l.why);
        match on(&r, m, "ball") {
            Made::Sphere(s) if why.is_none() => {
                let apart = s.frame().origin() - Point3::new(27.0, 21.0, 15.0);
                assert!(apart.length() < 1e-9 && (s.radius().mm() - R).abs() < 1e-9);
            }
            Made::Nurbs(_) if why.is_some() => {}
            other => panic!("{why:?}: {other:?}"),
        }
        holds(&whole(r), corner_volume(BOX, R), "box");
        why
    };
    assert_eq!(why(&make(rows, vec![inches("other")])), None);
    let unusable = Some(WhyLeftOut::Unusable);
    assert_eq!(why(&make(rows, vec![inches("one")])), unusable);
    assert_eq!(
        why(&make(rows, vec![inches("other"), inches("other")])),
        unusable
    );
    let mut sheared = rows;
    sheared[0][0] = 0.1;
    assert_eq!(why(&make(sheared, vec![inches("other")])), unusable);

    let mut m = corner_box();
    let i = m.surfaces.iter().position(|s| s.id == "ball").unwrap();
    m.surfaces[i].id = "patch".into();
    m.surfaces.push(Surface {
        id: "ball".into(),
        carrier: SurfaceCarrier::Placed {
            basis: "patch".into(),
            placement: Placement {
                rows: [
                    [1.0, 0.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0, 0.0],
                    [0.0, 0.0, 1.0, 0.0],
                ],
            },
        },
    });
    assert_eq!(why(&m), Some(WhyLeftOut::NotRead));
}

/// A ball stated far out and brought back by its placement: what the product rounds away is as large
/// as 1.2e-4, and the net is read, though the centre comes out right in numbers of 64 bits. One stated at
/// an ordinary distance is the sphere.
#[test]
fn a_ball_brought_back_from_afar() {
    for axis in 0..3 {
        for (x, back, taken) in [
            (1_099_511_627_776.000_2, 1_649_267_441_664.000_5, false),
            (118.0, 177.0, true),
        ] {
            let mut centre = [18.0, 14.0, 10.0];
            centre[axis] = x;
            let mut rows = [
                [1.5, 0.0, 0.0, 0.0],
                [0.0, 1.5, 0.0, 0.0],
                [0.0, 0.0, 1.5, 0.0],
            ];
            rows[axis][3] = [27.0, 21.0, 15.0][axis] - back;
            let mut m = corner_box();
            let d = surface_of(&mut m, "ball");
            d.definition = SurfaceDefinition::BallPatch(BallPatch {
                centre,
                radius: 2.0,
            });
            d.placement = Some(Placement { rows });
            let r = region(&m);
            let why = r.left_out.iter().find(|l| l.id == "ball").map(|l| l.why);
            if taken {
                assert_eq!(why, None, "{axis}");
                assert!(matches!(on(&r, &m, "ball"), Made::Sphere(_)), "{axis}");
            } else {
                let Some(WhyLeftOut::NotShown {
                    bound: Some(bound), ..
                }) = why
                else {
                    panic!("{axis}: {why:?}");
                };
                assert!(bound > 1.2e-4, "{axis}: {bound}");
            }
            holds(&whole(r), corner_volume(BOX, R), "box");
        }
    }
}

/// The corner box in inches, its definitions' lengths with it: read in millimetres, the claim too.
#[test]
fn a_body_in_inches_has_its_notes_in_millimetres() {
    let mut m = corner_box();
    m.units = LengthUnit::Inch;
    let r = region(&m);
    let claim = r.left_out[0].claim;
    assert_eq!(claim.bound, Some(2e-9 * 25.4));
    let Made::Sphere(s) = on(&r, &m, "ball") else {
        panic!("no sphere");
    };
    assert_eq!(s.radius().mm(), R * 25.4);
    holds(
        &whole(r),
        corner_volume(BOX.map(|s| s * 25.4), R * 25.4),
        "box",
    );
}

/// `n` with its points multiplied by their weights.
fn multiplied(mut n: NurbsSurface) -> NurbsSurface {
    let weights = n.weights.clone().unwrap();
    for (row, w) in n.points.iter_mut().zip(&weights) {
        for (p, w) in row.iter_mut().zip(w) {
            *p = p.map(|x| x * w);
        }
    }
    n
}

/// Points written multiplied by their weights are divided by them, on a bare surface, on a net with a
/// definition and on an edge's; without a good weight for each the face is refused by that name.
#[test]
fn weighted_points_are_divided() {
    let mut m = corner_box();
    let d = surface_of(&mut m, "ball");
    d.net = multiplied(d.net.clone());
    d.weighted = true;
    let s = m.surfaces.iter_mut().find(|s| s.id == "along-x").unwrap();
    let SurfaceCarrier::Defined(d) = &s.carrier else {
        panic!("{s:?}");
    };
    s.carrier = SurfaceCarrier::NurbsWeighted(multiplied(d.net.clone()));
    let r = region(&m);
    assert_eq!(r.left_out, kept_as_nets(&["along-y", "along-z"]));
    holds(&whole(r), corner_volume(BOX, R), "box");
    let good = vec![1.0, W, 1.0];
    for bad in [
        None,
        Some(vec![good.clone()]),
        Some(vec![good.clone(), vec![1.0, 1.0]]),
        Some(vec![good.clone(), vec![1.0, 0.0, 1.0]]),
        Some(vec![good.clone(), vec![1.0, -1.0, 1.0]]),
        Some(vec![good, vec![1.0, f64::INFINITY, 1.0]]),
    ] {
        let mut m = m.clone();
        let s = m.surfaces.iter_mut().find(|s| s.id == "along-x").unwrap();
        let SurfaceCarrier::NurbsWeighted(n) = &mut s.carrier else {
            panic!("{s:?}");
        };
        n.weights = bad;
        let r = region(&m);
        assert_eq!(r.refused.len(), 1);
        let (kind, id) = (Kind::Surface, "along-x".to_owned());
        assert_eq!(r.refused[0].cause, Cause::Weights { kind, id });
    }
}

/// An edge on the net of a circle is that net, and named once though two faces share it; its points
/// may be multiplied by their weights, and so may a pcurve's.
#[test]
fn an_edge_on_a_form_is_its_net() {
    let arc = |weighted: bool| {
        // From a1 to a2 about (0, 21, 15).
        let w = [1.0, W, 1.0];
        let points = [[0.0, 21.0, 18.0], [0.0, 24.0, 18.0], [0.0, 24.0, 15.0]];
        let points = points.iter().zip(w);
        let points = points.map(|(p, w)| if weighted { p.map(|x| x * w) } else { *p });
        NurbsCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points: points.collect(),
            weights: Some(w.to_vec()),
            periodic: false,
        }
    };
    let on_arc = |carrier: CurveCarrier, weights: Option<Vec<f64>>| {
        let mut m = corner_box();
        let c = m.curves.iter_mut().find(|c| c.id == "a1-a2").unwrap();
        c.carrier = carrier;
        // On the left face, whose axes are y and -z from the origin.
        let c = m.coedges.iter_mut();
        let mut c = c.filter(|c| c.edge == "a1-a2" && c.id.starts_with("left"));
        c.next().unwrap().pcurve = Some(Pcurve::NurbsWeighted(NurbsPcurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points: vec![[21.0, -18.0], [24.0 * W, -18.0 * W], [24.0, -15.0]],
            weights,
        }));
        m
    };
    let good = || Some(vec![1.0, W, 1.0]);
    for weighted in [false, true] {
        let form = CurveCarrier::Form(Box::new(CurveForm {
            exact: "nothing".into(),
            net: arc(weighted),
            weighted,
            within: Some(1e-7),
        }));
        let r = region(&on_arc(form, good()));
        let of_edge: Vec<_> = r.left_out.iter().filter(|l| l.kind == Kind::Edge).collect();
        let [one] = of_edge[..] else {
            panic!("{of_edge:?}");
        };
        assert_eq!((one.id.as_str(), one.of), ("a1-a2", NotKept::CurveForm));
        assert_eq!(
            (one.why, one.claim.bound),
            (WhyLeftOut::NotRead, Some(1e-7))
        );
        holds(&whole(r), corner_volume(BOX, R), "box");
    }
    let r = region(&on_arc(CurveCarrier::NurbsWeighted(arc(true)), good()));
    assert!(r.left_out.iter().all(|l| l.kind == Kind::Face));
    holds(&whole(r), corner_volume(BOX, R), "box");
    let mut n = arc(true);
    n.weights = None;
    let r = region(&on_arc(CurveCarrier::NurbsWeighted(n), good()));
    let (kind, id) = (Kind::Curve, "a1-a2".to_owned());
    let cause = Cause::Weights { kind, id };
    assert!(r.refused.len() == 2 && r.refused.iter().all(|f| f.cause == cause));
    let r = region(&on_arc(CurveCarrier::NurbsWeighted(arc(true)), None));
    assert!(matches!(r.refused[..], [ref f] if matches!(f.cause, Cause::Pcurve { .. })));
}

/// A wall that sweeps the net of a circle is read, and the form of its profile named.
#[test]
fn a_swept_form_is_named() {
    let mut m = corner_box();
    let net = NurbsCurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points: vec![[30.0, 21.0, 0.0], [30.0, 24.0, 0.0], [27.0, 24.0, 0.0]],
        weights: Some(vec![1.0, W, 1.0]),
        periodic: false,
    };
    let form = CurveForm {
        exact: "nothing".into(),
        net,
        weighted: false,
        within: None,
    };
    m.curves.push(Curve {
        id: "profile".into(),
        carrier: CurveCarrier::Form(Box::new(form)),
    });
    // The profile's way by z is outward.
    let s = m.surfaces.iter_mut().find(|s| s.id == "along-z").unwrap();
    s.carrier = SurfaceCarrier::Extrusion {
        profile: "profile".into(),
        vector: [0.0, 0.0, 1.0],
    };
    let r = region(&m);
    assert!(r.refused.is_empty(), "{:?}", r.refused);
    let swept = r.left_out.iter().find(|l| l.id == "along-z").unwrap();
    assert_eq!((swept.kind, swept.of), (Kind::Face, NotKept::CurveForm));
    holds(&whole(r), corner_volume(BOX, R), "box");
}

/// The corner ball is the sphere whatever the unit's size and however its points are written, and with
/// its net run the other way, its normal into the box: one side of it is a point only to rounding.
#[test]
fn a_ball_is_a_sphere_however_its_net_is_written() {
    for mm in [1.0, 0.1, 1.0 / 3.0, 25.4, 304.8, 7.3] {
        for weighted in [false, true] {
            for turned in [false, true] {
                let what = format!("unit {mm}, weighted {weighted}, turned {turned}");
                let mut m = corner_box();
                m.units = LengthUnit::Other {
                    name: "unit".into(),
                    millimetres: mm,
                };
                let d = surface_of(&mut m, "ball");
                if turned {
                    d.net.points.reverse();
                }
                if weighted {
                    d.net = multiplied(d.net.clone());
                    d.weighted = true;
                }
                if turned {
                    let f = m.faces.iter_mut().find(|f| f.id == "ball").unwrap();
                    f.sense = Sense::Reversed;
                }
                let r = region(&m);
                let ball = r.left_out.iter().find(|l| l.id == "ball");
                assert_eq!(ball, None, "{what}");
                assert!(matches!(on(&r, &m, "ball"), Made::Sphere(_)), "{what}");
                holds(&whole(r), corner_volume(BOX.map(|s| s * mm), R * mm), &what);
            }
        }
    }
}

/// A rim rounded to half its rod's radius is a torus whose two radii are equal: written as a torus and
/// read as that one, one way and the other.
#[test]
fn a_torus_of_equal_radii_goes_there_and_back() {
    let m = turned_body(&[
        ([0.0, 0.0], Run::Line),
        ([4.0, 0.0], Run::Line),
        ([4.0, 13.0], about([4.0, 15.0])),
        ([2.0, 15.0], Run::Line),
        ([0.0, 15.0], Run::Line),
    ]);
    let want = 240.0 * PI - rim(4.0, 2.0);
    let first = region(&m);
    assert!(matches!(on(&first, &m, "f2"), Made::Torus(t) if t.major() == t.minor()));
    let b = whole(first);
    holds(&b, want, "rod");
    let (written, _) = with_cx(|cx| scx_cadir::write(&b, cx)).unwrap().into_parts();
    let same = |c: &SurfaceCarrier| matches!(c, SurfaceCarrier::Torus { major, minor, .. } if major == minor);
    assert_eq!(
        written.surfaces.iter().filter(|s| same(&s.carrier)).count(),
        1
    );
    let r = region(&written);
    assert!(r.left_out.is_empty());
    let b = whole(r);
    let horn = |f: scx_brep::Face<'_>| matches!(f.surface(), Made::Torus(t) if t.pole().is_some());
    assert_eq!(b.faces().filter(|f| horn(*f)).count(), 1);
    holds(&b, want, "rod read back");
}
