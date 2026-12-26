// Written for solidcorex. Apache-2.0.
//! A smaller round on the walls of a scalloped knob whose rim is rounded too (row `PF6517`, the
//! pin's #34094): the rim goes first, and the walls' rounds run on up its mitres to where its
//! rails cross on the top, on closed forms.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, BlendOptions, EdgeOverflow, EdgeTurn, InsertError, Size, TurnChoice, blend_with,
};
use scx_bodyq::closest_to_point;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(q: [f64; 3]) -> Point3 {
    Point3::new(q[0], q[1], q[2])
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is one solid that checks clean.
fn sound(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
}

/// `b` has the pin's face count and its volume, to a part in 10^7.
fn as_the_pin(b: &Brep, faces: usize, volume: f64, what: &str) {
    assert_eq!(b.faces().count(), faces, "{what}");
    let got = vol(b);
    assert!(
        (got - volume).abs() <= 1e-7 * volume,
        "{what}: {got}, not {volume}"
    );
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(p(o), Vec3::Z, Vec3::X).unwrap()
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    made::cylinder(&up(o), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// How far `q` lies from the curve of `e`: the nearest of its samples, refined.
fn off_edge(body: &Brep, e: EdgeId, q: Point3) -> f64 {
    let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
        return f64::INFINITY;
    };
    let d = |t: f64| (curve.point(t) - q).length();
    let h = interval.length() / 64.0;
    let best = (0..=64)
        .map(|i| interval.min() + h * f64::from(i))
        .min_by(|a, b| d(*a).total_cmp(&d(*b)))
        .unwrap();
    let (mut lo, mut hi) = (
        (best - h).max(interval.min()),
        (best + h).min(interval.max()),
    );
    for _ in 0..80 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(a) < d(b) { hi = b } else { lo = a }
    }
    d(0.5 * (lo + hi))
}

/// The one edge of `body` through `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let hits: Vec<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| off_edge(body, e, p(q)) < 1e-3)
        .collect();
    assert_eq!(hits.len(), 1, "edges through {q:?}: {hits:?}");
    hits[0]
}

/// The edges of `body` that lie whole in the plane z = `z`.
fn level_edges(body: &Brep, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                (curve.point(t).z - z).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vertex_at(body: &Brep, q: [f64; 3]) -> bool {
    body.vertices().any(|v| (v.point() - p(q)).length() < 1e-4)
}

/// How far `q` lies from the surface of `body`.
fn off_body(body: &Brep, q: [f64; 3]) -> f64 {
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    closest_to_point(
        body,
        &faces,
        &[],
        p(q),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap()
    .distance
    .mm()
}

fn round_ask(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    with_cx(|cx| blend_with(b, asks, opts, cx)).map(|d| d.done.body)
}

/// Whether `b` owes the retry the pin makes after the single pass's refusal.
fn retried(b: &Brep) -> bool {
    b.edges()
        .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::PinRetry))
}

/// A knob of radius 20 and height 15 with `count` scallops of radius 8 cut 13 deep about axes
/// on its rim, each scallop's floor arc rounded 5 (the first at `phase` from +y); its top rim;
/// and, for scallop `which`, the five edges round its outside: its two walls, the floor round's
/// two feet on the side and the floor's arc between them. `frame` turns (0, 20) to its axis.
pub(crate) struct Knob {
    pub(crate) body: Brep,
    rim: Vec<EdgeId>,
    walls: Vec<EdgeId>,
    frame: (f64, f64),
}

/// Where the knob's side (radius 20 about the origin) crosses the scallop (radius 8 about
/// (0, 20)): `y = (400 + 400 - 64) / 40`.
const WALL_Y: f64 = 18.4;

fn turned(frame: (f64, f64), [u, v, z]: [f64; 3]) -> [f64; 3] {
    let (sin, cos) = frame;
    [u * cos - v * sin, u * sin + v * cos, z]
}

pub(crate) fn knob(count: u32, phase: f64, which: u32) -> Knob {
    let step = 2.0 * PI / f64::from(count);
    let axis = |i: u32| {
        let a = f64::from(i) * step + phase;
        (fmath::sin(a), fmath::cos(a))
    };
    let mut body = cylinder([0.0; 3], 20.0, 15.0);
    // the pin rounds the floor this way: its feet on the side roll past the scallop's edge
    let floor_turn = BlendOptions {
        turn: TurnChoice::Mitre,
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    for i in 0..count {
        let cut = cylinder(turned(axis(i), [0.0, 20.0, 2.0]), 8.0, 13.0);
        body = op(&body, &cut, BooleanOp::Subtract);
        let floor = edge_at(&body, turned(axis(i), [0.0, 12.0, 2.0]));
        body =
            run(&body, &[round_ask(&[floor], 5.0)], &floor_turn).expect("a scallop's floor round");
    }
    let frame = axis(which);
    let wall_x = (400.0 - WALL_Y * WALL_Y).sqrt();
    // the floor round is the torus of tube 5 about the circle of radius 3 at z = 7: 5.5 from
    // the scallop's axis its foot on the side lies at y = (800 - 5.5^2) / 40
    let foot_y: f64 = (800.0 - 5.5 * 5.5) / 40.0;
    let foot_x = (400.0 - foot_y * foot_y).sqrt();
    let foot_z = 7.0 - (25.0_f64 - 2.5 * 2.5).sqrt();
    let walls = [
        [wall_x, WALL_Y, 9.25],
        [foot_x, foot_y, foot_z],
        [0.0, 20.0, 2.0],
        [-foot_x, foot_y, foot_z],
        [-wall_x, WALL_Y, 9.25],
    ]
    .map(|q| edge_at(&body, turned(frame, q)))
    .to_vec();
    Knob {
        rim: level_edges(&body, 15.0),
        body,
        walls,
        frame,
    }
}

/// The knob's rim rounded 3.5 and the scallop's outside edges `r`, asked together: the rim's
/// turns mitred, the walls' mitred first.
pub(crate) fn knob_asks(k: &Knob, r: f64) -> ([BlendAsk; 2], BlendOptions) {
    let turns = |edges: &[EdgeId], turn, group| {
        edges
            .iter()
            .map(|&e| EdgeTurn::new(e, turn, group))
            .collect::<Vec<_>>()
    };
    let mut edge_turns = turns(&k.rim, TurnChoice::Mitre, 0);
    edge_turns.extend(turns(&k.walls, TurnChoice::MitreFirst, 1));
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        edge_turns,
        ..BlendOptions::default()
    };
    ([round_ask(&k.rim, 3.5), round_ask(&k.walls, r)], opts)
}

fn round_knob(k: &Knob, r: f64) -> Result<Brep, InsertError> {
    let (asks, opts) = knob_asks(k, r);
    run(&k.body, &asks, &opts)
}

/// The knob's blend on a budget of `limit` units, with the work it reports.
fn work_on(k: &Knob, r: f64, limit: u64) -> Result<u64, InsertError> {
    let (asks, opts) = knob_asks(k, r);
    let doc = Document::default();
    let settings = Settings::new().with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(&k.body, &asks, &opts, &mut cx).map(|d| d.done.report.work)
}

/// The rim's planning, a failed single pass and the two passes spend one budget: half the
/// work the blend reports is not enough for it, and is told as a spent budget.
fn spends_one_budget(k: &Knob, r: f64) {
    let work = work_on(k, r, u64::MAX).unwrap();
    for limit in [1, work / 8, work / 2] {
        let e = work_on(k, r, limit).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
    }
}

/// The rim's rails on the top, the circles of radius 20 - 3.5 about the knob's axis and
/// 8 + 3.5 about the scallop's, cross at `y = (400 + 16.5^2 - 11.5^2) / 40`.
pub(crate) fn tips(k: &Knob) -> [[f64; 3]; 2] {
    let y = (400.0 + 16.5 * 16.5 - 11.5 * 11.5) / 40.0;
    let x = (16.5_f64 * 16.5 - y * y).sqrt();
    [x, -x].map(|x| turned(k.frame, [x, y, 15.0]))
}

/// The pin's `the_wall_edges_of_a_scalloped_knob_round_without_setbacks` (#34094). Five
/// scallops leave too little side between two of them for a setback corner where a wall meets
/// the rim, so each wall's round runs on up the rim's mitre to the tip where the rails cross on
/// the top. Up the wall the ball's centre lies on the two offset circles; above z = 11.5 on the
/// offsets of the rim's two tori (tube 3.5 about the circles of radius 16.5 and 11.5), of tube
/// `3.5 - r`, a height `s` over them; the round's middle is `r` from it along the bisector of
/// the two contact normals.
#[test]
fn the_wall_edges_of_a_scalloped_knob_round_up_the_rims_mitres() {
    let k = knob(5, 0.0, 3);
    let rim_only = run(
        &k.body,
        &[round_ask(&k.rim, 3.5)],
        &BlendOptions {
            turn: TurnChoice::Mitre,
            ..BlendOptions::default()
        },
    )
    .expect("the rim's round");
    for (r, pin) in [
        (1.0, 12_996.306_073),
        (0.5, 13_003.267_690),
        (0.25, 13_005.080_471),
    ] {
        let what = format!("r {r}");
        let out = round_knob(&k, r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        as_the_pin(&out, 35, pin, &what);
        // chosen from the setbacks' room, before any pass
        assert!(!retried(&out), "{what}");
        assert!(vol(&out) < vol(&rim_only), "{what}");
        let tube = 3.5 - r;
        let middle = |sign: f64, s: f64, z: f64| {
            let q = (tube * tube - s * s).max(0.0).sqrt();
            let (outer, inner) = (16.5 + q, 11.5 - q);
            let y = (400.0 + outer * outer - inner * inner) / 40.0;
            let x = sign * (outer * outer - y * y).sqrt();
            let n = [
                q * x / outer - q * x / inner,
                q * y / outer + q * (20.0 - y) / inner,
                2.0 * s,
            ];
            let scale = r / (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            turned(
                k.frame,
                [x + n[0] * scale, y + n[1] * scale, z + n[2] * scale],
            )
        };
        for sign in [-1.0, 1.0] {
            for (s, z) in [
                (0.0, 9.25),
                (0.0, 11.5),
                (0.5 * tube, 11.5 + 0.5 * tube),
                (tube, 11.5 + tube),
            ] {
                let q = middle(sign, s, z);
                let off = off_body(&out, q);
                assert!(off <= 1e-4, "{what} at {q:?}: {off}");
            }
            // the scallop on +y was not picked: its crossing with the side is still sharp
            let sharp = [sign * (400.0 - WALL_Y * WALL_Y).sqrt(), WALL_Y, 9.25];
            assert!(off_body(&out, sharp) <= 1e-4, "{what}");
        }
        for q in tips(&k) {
            assert!(vertex_at(&out, q), "{what}: a tip at {q:?}");
        }
    }
    spends_one_budget(&k, 1.0);
}

/// The pin's `a_scalloped_knob_with_four_scallops_rounds_its_walls_too` (#34094): four
/// scallops, turned by half of one; the walls' rounds run up the rim's mitres to the tips.
#[test]
fn a_scalloped_knob_with_four_scallops_rounds_its_walls_too() {
    let k = knob(4, FRAC_PI_4, 1);
    let out = round_knob(&k, 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound(&out, "four scallops");
    // the pin's 31 part the rim's round at the wall's seam; here it is one face (row PF7072)
    as_the_pin(&out, 30, 14_101.589_025, "four scallops");
    // the setbacks fit; only the fill's certificate fails, after which the passes run
    assert!(retried(&out));
    for q in tips(&k) {
        assert!(vertex_at(&out, q), "a tip at {q:?}");
    }
    spends_one_budget(&k, 1.0);
}
