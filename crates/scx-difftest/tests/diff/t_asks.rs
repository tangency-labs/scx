// Written for solidcorex. Apache-2.0.
//! What it costs to ask a finished body about its edges (row PF11525).
//!
//! An app asks how the faces meet along the edges of a body once the operation that made it is
//! done: where a crease turns over ([`scx_bodyq::crease_turns`], each edge between two curved
//! faces), how smooth a joint is ([`scx_bodyq::join`], [`scx_bodyq::continuity`], each edge),
//! which edges go on smoothly from a picked one ([`scx_bodyq::tangent_all_along`]).
//! The other corpora run the operation alone, so these questions could grow dear unseen: beside
//! a thread they once cost thirty times the cut (docs/research/88, PF11509).
//!
//! Each case is `body/mode/question`; `nothing` is the operation alone, what the others are to
//! be measured against. Its line in `asks_count.txt` holds the body's faces and edges, on how
//! many edges the question was answered and on how many not, a tally of the answers, and the
//! budget units they took. The units are exact, so a question that starts to read more shows
//! here; what a unit costs shows in the instructions of a case run by itself.
//!
//! **The gate.** The test fails when any line differs from `asks_count.txt`. `SCX_BLESS_ASKS=1`
//! rewrites it; `SCX_ASKS_ONLY=text` runs the cases whose id holds the text and prints their
//! lines.
use std::collections::BTreeMap;
use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{
    ContinuityTolerances, Join, JoinTolerances, Tangency, continuity, crease_turns, join,
    tangent_all_along,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Orientation, PathFrame, Shape, block, cylinder};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, PathPiece, PathSeg, PointPath, sweep_helix, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BLESS: &str = "SCX_BLESS_ASKS";
const COUNT: &str = include_str!("asks_count.txt");
const COUNT_FILE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/diff/asks_count.txt");

/// Half a degree: below it two faces are smooth to an app.
const SMOOTH: f64 = 0.0087;

const MODES: [(&str, Proofs); 2] = [("prove", Proofs::Prove), ("sample", Proofs::Sample)];
const ASKS: [&str; 5] = [
    "nothing",
    "crease_turns",
    "join",
    "continuity",
    "tangent_all_along",
];

/// A body by name, made under the mode given.
type Make = fn(&mut Cx<'_>) -> Brep;
const BODIES: [(&str, Make); 7] = [
    ("round-groove-on-a-rod", round_groove),
    ("thread-on-a-rod", thread),
    ("square-coil-on-a-block", square_coil),
    ("pipe-with-a-coil", pipe),
    ("twisted-groove-in-a-hub", twisted),
    ("round-on-a-twisted-star", star),
    ("crossed-rods", crossed),
];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// `sides` (radius from the axis, height) carried round `z`.
fn coil(sides: Vec<Segment>, pitch: f64, turns: f64, cx: &mut Cx<'_>) -> Brep {
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    let helix = Helix {
        pitch,
        turns,
        law: &[],
    };
    sweep_helix(&region, &plane, Point3::ORIGIN, Vec3::Z, &helix, cx)
        .unwrap()
        .body
}

fn polygon(ps: &[[f64; 2]]) -> Vec<Segment> {
    let p = |i: usize| Point2::new(ps[i % ps.len()][0], ps[i % ps.len()][1]);
    (0..ps.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect()
}

fn rod(r: f64, h: f64, cx: &mut Cx<'_>) -> Brep {
    cylinder(&at(0.0, 0.0, 0.0), mm(r), mm(h), cx).unwrap().body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, op, cx).unwrap().body
}

/// One slow turn of a round section, sunk by half into a rod.
fn round_groove(cx: &mut Cx<'_>) -> Brep {
    let ring = vec![Segment::circle(
        Point2::new(10.0, 0.0),
        0.25,
        Sense::Forward,
    )];
    let (body, tool) = (rod(10.0, 40.0, cx), coil(ring, 120.0, 1.0, cx));
    combine(&body, &tool, BooleanOp::Subtract, cx)
}

/// Four turns of a V thread that starts below the rod and ends inside its length.
fn thread(cx: &mut Cx<'_>) -> Brep {
    let v = polygon(&[[4.1, -0.9], [5.2, -1.05], [5.2, 0.0], [4.1, -0.15]]);
    let (body, tool) = (rod(5.0, 10.0, cx), coil(v, 1.5, 4.0, cx));
    combine(&body, &tool, BooleanOp::Subtract, cx)
}

/// One turn of a square section standing out of a block's top.
fn square_coil(cx: &mut Cx<'_>) -> Brep {
    let base = block(&at(-5.0, -5.0, 0.0), [mm(10.0), mm(10.0), mm(10.5)], cx).unwrap();
    let s = polygon(&[[2.0, 9.5], [4.0, 9.5], [4.0, 11.5], [2.0, 11.5]]);
    let tool = coil(s, 4.0, 1.0, cx);
    combine(&base.body, &tool, BooleanOp::Union, cx)
}

/// A pipe with three turns of a square wire wound on it, sunk in by a little.
fn pipe(cx: &mut Cx<'_>) -> Brep {
    let (outer, inner) = (rod(10.0, 30.0, cx), rod(8.0, 30.0, cx));
    let tube = combine(&outer, &inner, BooleanOp::Subtract, cx);
    let s = polygon(&[[9.5, 6.0], [11.0, 6.0], [11.0, 7.5], [9.5, 7.5]]);
    let wire = coil(s, 5.0, 3.0, cx);
    combine(&tube, &wire, BooleanOp::Union, cx)
}

/// `region` swept `high` straight up from (`x`, 0, 0) under `twist` about that line.
fn twist_up(region: &Region, x: f64, high: f64, twist: f64, cx: &mut Cx<'_>) -> Brep {
    let up = PathSeg::Line {
        a: Point3::new(x, 0.0, 0.0),
        b: Point3::new(x, 0.0, high),
    };
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![up])],
    };
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist,
        end_scale: 1.0,
    });
    let (plane, mut budget) = (at(0.0, 0.0, 0.0), Budget::unlimited());
    sweep_point_path(region, &plane, &path, &frame, cx, &mut budget)
        .unwrap()
        .body
}

/// A round groove swept straight up a hub under half a turn of twist about a line beside the
/// circle's centre: its wall is a screw's sweep, though no helix was asked for.
fn twisted(cx: &mut Cx<'_>) -> Brep {
    let ring = vec![Segment::circle(Point2::new(13.0, 0.0), 3.0, Sense::Forward)];
    let region = Region::new(ring, Vec::new(), cx.doc.resolution()).unwrap();
    let tool = twist_up(&region, 15.0, 40.0, PI, cx);
    let body = rod(15.0, 40.0, cx);
    combine(&body, &tool, BooleanOp::Subtract, cx)
}

/// A six-pointed star swept up under a sixth of a turn, one of its edges up rounded by 1: the
/// round's two rails lie on straight walls that twist, and are smooth all along.
fn star(cx: &mut Cx<'_>) -> Brep {
    let corner = |i: u32| {
        let r = if i.is_multiple_of(2) { 12.0 } else { 7.0 };
        let a = f64::from(i) * PI / 6.0;
        [r * fmath::cos(a), r * fmath::sin(a)]
    };
    let sides = polygon(&(0..12).map(corner).collect::<Vec<_>>());
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    let body = twist_up(&region, 0.0, 20.0, PI / 3.0, cx);
    // the first point's edge: half way up it has turned by half the twist
    let half = Point3::new(12.0 * fmath::cos(PI / 6.0), 6.0, 10.0);
    let up = body
        .edges()
        .find(|e| (e.middle().unwrap() - half).length() < 1e-3);
    let ask = BlendAsk {
        edges: vec![up.unwrap().id()],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    blend(&body, &[ask], cx).unwrap().done.body
}

/// Two rods of unlike radius through each other: curved faces, and no screw among them.
fn crossed(cx: &mut Cx<'_>) -> Brep {
    let lying = Frame::new(Point3::new(-20.0, 0.0, 15.0), Vec3::X, Vec3::Y).unwrap();
    let across = cylinder(&lying, mm(6.0), mm(40.0), cx).unwrap().body;
    combine(&rod(10.0, 30.0, cx), &across, BooleanOp::Union, cx)
}

/// The answers to `ask` over `body`'s edges, tallied, and the units they took.
fn answers(body: &Brep, ask: &str) -> String {
    let (mut budget, stop) = (Budget::new(1 << 32), Stop::new());
    let curved = |f| !matches!(body.face(f).unwrap().surface(), Surface::Plane(_));
    let mut tally: BTreeMap<String, usize> = BTreeMap::new();
    let (mut said, mut not) = (0, 0);
    for e in body.edges() {
        let answer = match ask {
            "crease_turns" => {
                let faces: Vec<_> = e.fins().map(|f| f.face).collect();
                let [a, b] = faces[..] else { continue };
                if a == b || !curved(a) || !curved(b) {
                    continue;
                }
                crease_turns(body, e.id(), SMOOTH, &mut budget, &stop)
                    .map(|t| format!("turns-{}", t.turns.len()))
            }
            "join" => {
                let tol = JoinTolerances {
                    gap: mm(1e-3),
                    angle: SMOOTH,
                    curvature: 1e-3,
                };
                join(body, e.id(), &tol, &mut budget, &stop).map(|j| match j {
                    Join::Crease { .. } => "crease".to_owned(),
                    Join::Read { proved, .. } => format!("{proved:?}"),
                })
            }
            "continuity" => {
                let tol = ContinuityTolerances {
                    gap: mm(1e-3),
                    angle: SMOOTH,
                    curvature: 1e-3,
                    curvature_rate: 1e-3,
                    curvature_accel: 1e-3,
                };
                continuity(body, e.id(), &tol, &mut budget, &stop)
                    .map(|c| format!("{:?}", c.proved))
            }
            "tangent_all_along" => {
                tangent_all_along(body, e.id(), SMOOTH, &mut budget, &stop).map(|t| {
                    match t {
                        Tangency::Tangent { .. } => "smooth",
                        Tangency::NotTangent { .. } => "crease",
                        _ => "open",
                    }
                    .to_owned()
                })
            }
            _ => return "-".to_owned(),
        };
        match answer {
            Ok(a) => {
                said += 1;
                *tally.entry(a).or_default() += 1;
            }
            Err(_) => not += 1,
        }
    }
    let tally: Vec<String> = tally.iter().map(|(k, n)| format!("{k}:{n}")).collect();
    format!(
        "answered={said} not={not} units={} {}",
        budget.used(),
        tally.join(" ")
    )
}

fn made(make: Make, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    make(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn line(body: &Brep, ask: &str) -> String {
    let (faces, edges) = (body.faces().count(), body.edges().count());
    format!("built faces={faces} edges={edges} {}", answers(body, ask))
        .trim_end()
        .to_owned()
}

#[test]
fn asks_progress() {
    let only = std::env::var("SCX_ASKS_ONLY").ok();
    let mut rows: Vec<(String, String)> = Vec::new();
    for (name, make) in BODIES {
        for (mode, proofs) in MODES {
            let mut body = None;
            for q in ASKS {
                let id = format!("{name}/{mode}/{q}");
                if only.as_deref().is_none_or(|f| id.contains(f)) {
                    let body = body.get_or_insert_with(|| made(make, proofs));
                    rows.push((id, line(body, q)));
                }
            }
        }
    }
    let text: String = rows.iter().map(|(id, o)| format!("{id} {o}\n")).collect();
    println!("asks: {} cases", rows.len());
    if only.is_some() {
        print!("{text}");
        return;
    }
    if std::env::var(BLESS).is_ok() {
        super::bless::write(COUNT_FILE, &text);
        return;
    }
    let was: BTreeMap<&str, &str> = COUNT.lines().filter_map(|l| l.split_once(' ')).collect();
    let mut bad = Vec::new();
    for (id, now) in &rows {
        match was.get(id.as_str()) {
            None => bad.push(format!("{id}: not in the count file ({now})")),
            Some(w) if w != now => bad.push(format!("{id}: was {w}, now {now}")),
            _ => {}
        }
    }
    for id in was.keys() {
        if !rows.iter().any(|(i, _)| i == id) {
            bad.push(format!("{id}: recorded but not run"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
