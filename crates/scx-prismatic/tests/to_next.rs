// Written for solidcorex. Apache-2.0.
//! `to_next` (FE2) judged against closed forms: the area and top of the kept walls, the
//! refusals by cause, inputs unchanged and the same result twice. The pin's four tests
//! (`walls_stop_at_the_first_body_in_their_way`, `an_extension_runs_past_no_side_of_the_body`,
//! `an_extension_stops_on_every_face_of_the_body`, `hostile_stops_are_refused`) are the
//! cases; the ring of the third is a square tube of four planar walls here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::powi;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_prismatic::{FeatureError, Reach, Start, ToNext, ToNextCause, to_next};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder};

const UP: Vec3<f64> = Vec3 {
    x: 0.0,
    y: 0.0,
    z: 1.0,
};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// A sheet of planar polygons (each with its normal); polygons sharing a side share the edge.
fn sheet(polys: &[(&[[f64; 3]], [f64; 3])]) -> Brep {
    let doc = Document::default();
    let mut draft = Draft::new();
    let mut vertices: BTreeMap<[u64; 3], VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<([u64; 3], [u64; 3]), EdgeId> = BTreeMap::new();
    let key = |p: [f64; 3]| p.map(f64::to_bits);
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    for &(corners, n) in polys {
        let mut uses = Vec::new();
        for i in 0..corners.len() {
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            for c in [p, q] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(key(c)) {
                    let v = draft
                        .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], c[2])))
                        .unwrap();
                    slot.insert(v);
                }
            }
            if let Some(&e) = edges.get(&(key(q), key(p))) {
                uses.push((e, Sense::Reversed));
                continue;
            }
            let (a, b) = (Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = draft
                .add_edge(EdgeGeom::new(shape, [vertices[&key(p)], vertices[&key(q)]]))
                .unwrap();
            edges.insert((key(p), key(q)), e);
            uses.push((e, Sense::Forward));
        }
        let o = corners[0];
        let d = [0, 1, 2].map(|i| corners[1][i] - corners[0][i]);
        let surface = Surface::Plane(Plane::new(frame(o, n, d)));
        let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        draft
            .add_face(FaceRecord::new(surface, [outside, outside], loops))
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// A wall in the plane y = `y`, over `x0..x1` and `z0..z1`.
fn wall(x0: f64, x1: f64, y: f64, z0: f64, z1: f64) -> Brep {
    sheet(&[(
        &[[x0, y, z0], [x1, y, z0], [x1, y, z1], [x0, y, z1]],
        [0.0, -1.0, 0.0],
    )])
}

/// A closed square tube of four walls about the z axis, half-width `h`, from z 0 to `z1`.
fn tube(h: f64, z1: f64) -> Brep {
    let c = [[-h, -h], [h, -h], [h, h], [-h, h]];
    let mut quads = Vec::new();
    for i in 0..4 {
        let (p, q) = (c[i], c[(i + 1) % 4]);
        quads.push([
            [p[0], p[1], 0.0],
            [q[0], q[1], 0.0],
            [q[0], q[1], z1],
            [p[0], p[1], z1],
        ]);
    }
    let normals: Vec<[f64; 3]> = (0..4)
        .map(|i| {
            let (p, q) = (c[i], c[(i + 1) % 4]);
            let n = [q[1] - p[1], p[0] - q[0], 0.0];
            let l = (n[0] * n[0] + n[1] * n[1]).sqrt();
            [n[0] / l, n[1] / l, 0.0]
        })
        .collect();
    let polys: Vec<(&[[f64; 3]], [f64; 3])> = quads
        .iter()
        .zip(&normals)
        .map(|(q, n)| (&q[..], *n))
        .collect();
    sheet(&polys)
}

/// A polyline in the xz plane, swept `width` across y (centred), as a sheet of strips.
fn folded(points: &[[f64; 2]], width: f64) -> Brep {
    let w = 0.5 * width;
    let quads: Vec<[[f64; 3]; 4]> = points
        .windows(2)
        .map(|s| {
            let (p, q) = (s[0], s[1]);
            [
                [p[0], -w, p[1]],
                [q[0], -w, q[1]],
                [q[0], w, q[1]],
                [p[0], w, p[1]],
            ]
        })
        .collect();
    let normals: Vec<[f64; 3]> = points
        .windows(2)
        .map(|s| {
            let (dx, dz) = (s[1][0] - s[0][0], s[1][1] - s[0][1]);
            let l = (dx * dx + dz * dz).sqrt();
            [-dz / l, 0.0, dx / l]
        })
        .collect();
    let polys: Vec<(&[[f64; 3]], [f64; 3])> = quads
        .iter()
        .zip(&normals)
        .map(|(q, n)| (&q[..], *n))
        .collect();
    sheet(&polys)
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        size,
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The edges of `b` lying in the plane z = `z`.
fn edges_at(b: &Brep, z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            e.ends()
                .into_iter()
                .all(|v| (b.vertex(v).unwrap().point().z - z).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn go(
    walls: &Brep,
    starts: &[EdgeId],
    along: Vec3<f64>,
    reach: Reach<'_>,
    bodies: &[&Brep],
) -> Result<ToNext, FeatureError<ToNextCause>> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let start = Start {
        edges: starts,
        along,
    };
    to_next(walls, start, reach, bodies, &mut cx)
}

/// The kept sheet's area and highest z, after checking the run is repeatable.
fn stopped(walls: &Brep, reach: Reach<'_>, bodies: &[&Brep]) -> (f64, f64) {
    let starts = edges_at(walls, 0.0);
    let before = walls.clone();
    let ToNext::Stopped(a) = go(walls, &starts, UP, reach, bodies).unwrap() else {
        panic!("not stopped");
    };
    let ToNext::Stopped(b) = go(walls, &starts, UP, reach, bodies).unwrap() else {
        panic!("not stopped twice");
    };
    assert!(a.body.same_content(&b.body), "same result twice");
    assert_eq!(a.changes, b.changes);
    assert!(walls.same_content(&before), "walls unchanged");
    let area = a
        .body
        .faces()
        .map(|f| {
            scx_mass::face_area(
                f,
                scx_mass::RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    let top = a
        .body
        .vertices()
        .map(|v| v.point().z)
        .fold(f64::NEG_INFINITY, f64::max);
    (area, top)
}

fn cause(r: Result<ToNext, FeatureError<ToNextCause>>) -> ToNextCause {
    match r {
        Err(FeatureError::Op { cause, .. }) => cause,
        other => panic!("not an op error: {other:?}"),
    }
}

fn clear(r: &Result<ToNext, FeatureError<ToNextCause>>) {
    assert!(matches!(r, Ok(ToNext::Clear { .. })), "{r:?}");
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} vs {b}");
}

/// A wall 10 wide and 50 high: a slab across it at z 20 to 22 leaves 10 x 20 below it; a lid
/// at z 8 with it leaves 10 x 8, whichever is given first; a block beside the wall or behind
/// its start cuts nothing; a block over half the wall with a sheet high across all of it
/// leaves the wall above the block running on beside it, refused as a partial shadow.
#[test]
fn walls_stop_at_the_first_body_in_their_way() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let slab = cuboid([-5.0, -5.0, 20.0], [15.0, 5.0, 22.0]);
    let (area, top) = stopped(&w, Reach::Walls, &[&slab]);
    close(area, 200.0);
    close(top, 20.0);

    let lid = sheet(&[(
        &[
            [-5.0, -5.0, 8.0],
            [15.0, -5.0, 8.0],
            [15.0, 5.0, 8.0],
            [-5.0, 5.0, 8.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    for bodies in [[&slab, &lid], [&lid, &slab]] {
        let (area, top) = stopped(&w, Reach::Walls, &bodies);
        close(area, 80.0);
        close(top, 8.0);
    }

    let aside = cuboid([20.0, -5.0, 20.0], [30.0, 5.0, 22.0]);
    let behind = cuboid([-5.0, -5.0, -20.0], [15.0, 5.0, -10.0]);
    let starts = edges_at(&w, 0.0);
    clear(&go(&w, &starts, UP, Reach::Walls, &[&aside]));
    clear(&go(&w, &starts, UP, Reach::Walls, &[&behind]));
    let (area, _) = stopped(&w, Reach::Walls, &[&behind, &slab]);
    close(area, 200.0);

    let half = cuboid([-5.0, -5.0, 20.0], [5.0, 5.0, 30.0]);
    let high = sheet(&[(
        &[
            [-5.0, -5.0, 40.0],
            [15.0, -5.0, 40.0],
            [15.0, 5.0, 40.0],
            [-5.0, 5.0, 40.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let e = go(&w, &starts, UP, Reach::Walls, &[&half, &high]).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert!(matches!(cause(Err(e)), ToNextCause::PartialShadow(_)));
    // The bodies are unchanged.
    assert_eq!(half.faces().len(), 6);
}

/// A level sheet at `z` over `x0..x1` and `y0..y1`: it crosses the walls (y = 0) without cutting a
/// piece off them where it ends inside their width.
fn level(x0: f64, x1: f64, y0: f64, y1: f64, z: f64) -> Brep {
    sheet(&[(
        &[[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]],
        [0.0, 0.0, 1.0],
    )])
}

/// A sheet over part of the wall's width, at z 17 below a sheet over all of it at z 36: from one
/// side, in the middle or up to the side, the wall beside it runs on to z 36 and the wall over it
/// stops at 17, which no connected piece says. Refused as a partial shadow, whichever sheet is
/// given first and in one body with the other, for a surface extrude and for an extension; a
/// surface extrude with nothing behind the part is refused too (its far end stays only where
/// nothing is met), where an extension is still clear. Over all of the width the wall stops on it:
/// 10 x 17.
#[test]
fn a_sheet_over_part_of_the_width_is_a_partial_shadow() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let short = wall(0.0, 10.0, 0.0, 0.0, 2.0);
    let starts = edges_at(&w, 0.0);
    let high = level(-3.0, 13.0, -4.0, 4.0, 36.0);
    let parts = [[-3.0, 4.0], [3.0, 7.0], [6.0, 13.0], [6.0, 10.0]];
    for reach in [Reach::Walls, Reach::Extension { original: &short }] {
        for [x0, x1] in parts {
            let part = level(x0, x1, -4.0, 4.0, 17.0);
            let mut both = high.edit();
            both.append(&part).unwrap();
            let both = both.finish(&Document::default()).unwrap().0;
            for bodies in [&[&part, &high][..], &[&high, &part], &[&both]] {
                let c = cause(go(&w, &starts, UP, reach, bodies));
                assert!(
                    matches!(c, ToNextCause::PartialShadow(_)),
                    "{x0}..{x1}: {c:?}"
                );
            }
            let alone = go(&w, &starts, UP, reach, &[&part]);
            if matches!(reach, Reach::Walls) {
                assert!(matches!(cause(alone), ToNextCause::PartialShadow(_)));
            } else {
                clear(&alone);
            }
        }
        let whole = level(0.0, 10.0, -4.0, 4.0, 17.0);
        let (area, top) = stopped(&w, reach, &[&whole, &high]);
        close(area, 170.0);
        close(top, 17.0);
    }
}

/// Sheets that end inside the wall and stop none of it, below the sheet at z 36 it stops on
/// (10 x 36): one standing upright, met along the way the wall runs (and leaning so little that it
/// spans less than the resolution of the width), one with its edge on the wall, one behind the
/// stop, one that crosses only the surface the extension starts from, or its rim (also where that
/// surface was scaled up 25 times, and its edges record 2.5e-4). Leaning by a tenth, the upright
/// one stops 1.1 of the width and is refused.
#[test]
fn a_sheet_that_stops_no_width_leaves_the_walls() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let high = level(-3.0, 13.0, -4.0, 4.0, 36.0);
    let upright = |lean: f64| folded(&[[4.0, 12.0], [4.0 + 11.0 * lean, 23.0]], 8.0);
    let short = wall(0.0, 10.0, 0.0, 0.0, 2.0);
    for reach in [Reach::Walls, Reach::Extension { original: &short }] {
        for part in [
            upright(0.0),
            upright(1e-9),
            level(3.0, 7.0, 0.0, 4.0, 17.0),
            level(3.0, 7.0, -4.0, 4.0, 41.0),
        ] {
            for bodies in [[&part, &high], [&high, &part]] {
                let (area, top) = stopped(&w, reach, &bodies);
                close(area, 360.0);
                close(top, 36.0);
            }
        }
        let c = cause(go(
            &w,
            &edges_at(&w, 0.0),
            UP,
            reach,
            &[&upright(0.1), &high],
        ));
        assert!(matches!(c, ToNextCause::PartialShadow(_)), "{c:?}");
    }
    let tall = wall(0.0, 10.0, 0.0, 0.0, 9.0);
    let ext = Reach::Extension { original: &tall };
    let mut scaled = wall(0.0, 0.4, 0.0, 0.0, 0.36).edit();
    let by = Affine::uniform_scaling(Point3::ORIGIN, 25.0).unwrap();
    scaled.transform(&by, &Document::default()).unwrap();
    let scaled = scaled.finish(&Document::default()).unwrap().0;
    for original in [&tall, &scaled] {
        let ext = Reach::Extension { original };
        for z in [5.0, 9.0] {
            let (area, _) = stopped(&w, ext, &[&level(3.0, 7.0, -4.0, 4.0, z), &high]);
            close(area, 360.0);
        }
    }
    // Reaching out of it by a corner, the sheet hides the width there.
    let out = folded(&[[3.0, 5.0], [7.0, 13.0]], 8.0);
    let c = cause(go(&w, &edges_at(&w, 0.0), UP, ext, &[&out, &high]));
    assert!(matches!(c, ToNextCause::PartialShadow(_)), "{c:?}");
}

/// The sheet from (4, 12) to (4 + `width`, 23) in xz, folded at `n` - 1 points of its one line.
fn leaning(width: f64, n: u32) -> Vec<[f64; 2]> {
    (0..=n)
        .map(|i| {
            let t = f64::from(i) / f64::from(n);
            [4.0 + t * width, 12.0 + 11.0 * t]
        })
        .collect()
}

/// How a sheet is split into faces does not say how much of the wall it stops: one leaning by
/// 2^-14 over z 12 to 23, six resolutions wide, is refused in one piece, in 4, 8 or 16 (each of the
/// last two narrower than the resolution), and as eight bodies end to end; so is it with every
/// height ten thousand times as much, where it leans by less than any angle told apart, and with the
/// way the wall runs given as a vector of length 2^-530. Two fifths of a resolution wide in all it
/// stops nothing, in one piece or eight, and neither do three such sheets apart: 10 x 36.
#[test]
fn how_a_sheet_is_split_does_not_hide_its_width() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let short = wall(0.0, 10.0, 0.0, 0.0, 2.0);
    let high = level(-3.0, 13.0, -4.0, 4.0, 36.0);
    let shadow = |walls: &Brep, up: Vec3<f64>, reach: Reach<'_>, bodies: &[&Brep]| {
        let c = cause(go(walls, &edges_at(walls, 0.0), up, reach, bodies));
        assert!(matches!(c, ToNextCause::PartialShadow(_)), "{c:?}");
    };
    let six = powi(2.0, -14);
    let tiny = Vec3::new(0.0, 0.0, powi(2.0, -530));
    for reach in [Reach::Walls, Reach::Extension { original: &short }] {
        for n in [1, 4, 8, 16] {
            let near = folded(&leaning(six, n), 8.0);
            shadow(&w, UP, reach, &[&near, &high]);
            shadow(&w, UP, reach, &[&high, &near]);
            shadow(&w, tiny, reach, &[&near, &high]);
        }
        let apart: Vec<Brep> = leaning(six, 8).windows(2).map(|p| folded(p, 8.0)).collect();
        let mut bodies: Vec<&Brep> = apart.iter().collect();
        bodies.push(&high);
        shadow(&w, UP, reach, &bodies);
        for n in [1, 8] {
            let near = folded(&leaning(4e-6, n), 8.0);
            close(stopped(&w, reach, &[&near, &high]).0, 360.0);
        }
        let three = [2.0, 5.0, 8.0].map(|x| folded(&[[x, 12.0], [x + 6e-6, 23.0]], 8.0));
        let [a, b, c] = &three;
        close(stopped(&w, reach, &[a, b, c, &high]).0, 360.0);
    }
    let tall = wall(0.0, 10.0, 0.0, 0.0, 500_000.0);
    let low = wall(0.0, 10.0, 0.0, 0.0, 20_000.0);
    let high = level(-3.0, 13.0, -4.0, 4.0, 360_000.0);
    for reach in [Reach::Walls, Reach::Extension { original: &low }] {
        for n in [1, 8] {
            let mut line = leaning(six, n);
            for p in &mut line {
                p[1] *= 10_000.0;
            }
            shadow(&tall, UP, reach, &[&folded(&line, 8.0), &high]);
        }
    }
}

/// Sets the stop flag when the kept sheet is looked at once more.
struct AtSlits<'a>(&'a Stop);

impl scx_brep::op::Trace for AtSlits<'_> {
    fn event(&self, event: scx_brep::op::Event) {
        if matches!(event, scx_brep::op::Event::Phase("stop.slits")) {
            self.0.set();
        }
    }
}

/// The work of the second look at the kept sheet is on the one budget of the call: the units a stop
/// says it used build it, one less runs out, and what a failure spent is told once, also where the
/// answer is a refusal. The caller's stop ends it there.
#[test]
fn the_second_look_is_metered_and_can_be_stopped() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let high = level(-3.0, 13.0, -4.0, 4.0, 36.0);
    let upright = folded(&leaning(0.0, 1), 8.0);
    let part = level(3.0, 7.0, -4.0, 4.0, 17.0);
    let doc = Document::default();
    let edges = edges_at(&w, 0.0);
    let start = Start {
        edges: &edges,
        along: UP,
    };
    let run = |bodies: &[&Brep], limit: Option<u64>| {
        let settings = limit.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let r = to_next(&w, start, Reach::Walls, bodies, &mut cx);
        (r, scratch.unreported())
    };
    let (Ok(ToNext::Stopped(built)), 0) = run(&[&upright, &high], None) else {
        panic!("not built, or its work told twice");
    };
    let units = built.report.work;
    assert!(matches!(
        run(&[&upright, &high], Some(units)),
        (Ok(ToNext::Stopped(_)), 0)
    ));
    let (r, spent) = run(&[&upright, &high], Some(units - 1));
    assert_eq!(r.unwrap_err().kind(), ErrorKind::Exhausted);
    assert!(0 < spent && spent <= units, "{spent} of {units}");
    let (r, spent) = run(&[&part, &high], None);
    assert!(matches!(cause(r), ToNextCause::PartialShadow(_)));
    assert!(spent > 0);
    // Exactly what it takes to say so, and no less.
    assert!(matches!(
        cause(run(&[&part, &high], Some(spent)).0),
        ToNextCause::PartialShadow(_)
    ));
    let (r, _) = run(&[&part, &high], Some(spent - 1));
    assert_eq!(r.unwrap_err().kind(), ErrorKind::Exhausted);

    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let trace = AtSlits(&stop);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
    let r = to_next(&w, start, Reach::Walls, &[&upright, &high], &mut cx);
    assert_eq!(r.unwrap_err().kind(), ErrorKind::Cancelled);
    assert!(scratch.unreported() > 0);
}

/// A cylinder across the wall (axis along y through x 5, z 40, radius 8) cuts it in an arc:
/// the wall below keeps `10 x 40` less the circle's segment over `x` 0..10, and its top is
/// where the arc meets the wall's sides. The side is proved along the curved cut.
#[test]
fn walls_stop_on_a_curved_body() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let f = frame([5.0, -5.0, 40.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let doc = Document::default();
    let drum = cylinder(&f, Length::from_mm(8.0), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let (area, top) = stopped(&w, Reach::Walls, &[&drum]);
    let segment = 5.0 * 39.0_f64.sqrt() + 64.0 * scx_num::fmath::asin(5.0 / 8.0);
    close(area, 400.0 - segment);
    close(top, 40.0 - 39.0_f64.sqrt());

    // A drum inside the wall cuts a whole circle: the wall lies past its upper half and
    // behind its lower half, a sign change proved along the curve, refused.
    let f = frame([5.0, -5.0, 25.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let hole = cylinder(&f, Length::from_mm(3.0), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let starts = edges_at(&w, 0.0);
    assert!(matches!(
        cause(go(&w, &starts, UP, Reach::Walls, &[&hole])),
        ToNextCause::PartialShadow(_)
    ));
}

/// A wall 2 high extended to 100 meets a stair (a step at z 20 to x 5, a riser, a step at
/// z 30): the extension keeps 5 x 20 + 5 x 30 = 250 up to z 30. A riser leaning back over
/// the lower step leaves the wall past it, refused.
#[test]
fn an_extension_runs_past_no_side_of_the_body() {
    let short = wall(0.0, 10.0, 0.0, 0.0, 2.0);
    let long = wall(0.0, 10.0, 0.0, 0.0, 100.0);
    let ext = Reach::Extension { original: &short };
    let stair = folded(&[[-1.0, 20.0], [5.0, 20.0], [5.0, 30.0], [11.0, 30.0]], 1.0);
    let (area, top) = stopped(&long, ext, &[&stair]);
    close(area, 250.0);
    close(top, 30.0);
    let lean = folded(&[[-1.0, 20.0], [6.0, 20.0], [3.0, 30.0], [11.0, 30.0]], 1.0);
    let starts = edges_at(&long, 0.0);
    let e = go(&long, &starts, UP, ext, &[&lean]).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

/// A square tube (half-width 5) extended to 100 under the roof z = 20 - |x| / 2: the walls
/// x = ±5 keep 10 x 17.5 each, the walls y = ±5 keep the integral of 20 - |x| / 2 over
/// -5..5, 187.5 each: 725 in all, up to z 20 at the ridge. Half the roof leaves half the
/// tube with nothing to stop at, and a roof beside it all of it. A roof through the tube
/// before it was extended is refused.
#[test]
fn an_extension_stops_on_every_face_of_the_body() {
    let (short, long) = (tube(5.0, 2.0), tube(5.0, 100.0));
    let ext = Reach::Extension { original: &short };
    let roof = folded(&[[-20.0, 10.0], [0.0, 20.0], [20.0, 10.0]], 20.0);
    let (area, top) = stopped(&long, ext, &[&roof]);
    close(area, 725.0);
    close(top, 20.0);
    let starts = edges_at(&long, 0.0);
    let half = folded(&[[-20.0, 10.0], [0.0, 20.0]], 20.0);
    let aside = folded(&[[40.0, 10.0], [60.0, 20.0]], 20.0);
    for body in [&half, &aside] {
        clear(&go(&long, &starts, UP, ext, &[body]));
    }
    let low = folded(&[[-20.0, 1.0], [20.0, 1.0]], 20.0);
    let e = cause(go(&long, &starts, UP, ext, &[&low]));
    assert_eq!(e, ToNextCause::CutsOriginal { body: 0 });
    assert_eq!(roof.faces().len(), 2);
}

/// No start, a start that is no edge of the walls or has the wall behind it, and a zero,
/// NaN or infinite direction are refused before any body is touched.
#[test]
fn hostile_stops_are_refused() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let slab = cuboid([-5.0, -5.0, 20.0], [15.0, 5.0, 22.0]);
    let starts = edges_at(&w, 0.0);
    assert_eq!(
        cause(go(&w, &[], UP, Reach::Walls, &[&slab])),
        ToNextCause::NoStart
    );
    for along in [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(f64::NAN, 0.0, 1.0),
        Vec3::new(0.0, 0.0, f64::INFINITY),
    ] {
        assert_eq!(
            cause(go(&w, &starts, along, Reach::Walls, &[&slab])),
            ToNextCause::Direction
        );
    }
    let foreign = EdgeId::from_raw(10_000);
    assert_eq!(
        cause(go(&w, &[foreign], UP, Reach::Walls, &[&slab])),
        ToNextCause::NotAStartEdge(foreign)
    );
    let top = edges_at(&w, 50.0);
    assert!(matches!(
        cause(go(&w, &top, UP, Reach::Walls, &[&slab])),
        ToNextCause::StartNotBehind(_)
    ));
    // Down from the top edge is the same walls run the other way: stopped above the slab.
    let down = Vec3::new(0.0, 0.0, -1.0);
    let ToNext::Stopped(d) = go(&w, &top, down, Reach::Walls, &[&slab]).unwrap() else {
        panic!("not stopped");
    };
    let low = d
        .body
        .vertices()
        .map(|v| v.point().z)
        .fold(f64::INFINITY, f64::min);
    close(low, 22.0);
}

/// A budget too small for the side proof ends in `Exhausted`, never a partial answer.
#[test]
fn a_small_budget_is_exhausted() {
    let w = wall(0.0, 10.0, 0.0, 0.0, 50.0);
    let slab = cuboid([-5.0, -5.0, 20.0], [15.0, 5.0, 22.0]);
    let starts = edges_at(&w, 0.0);
    let doc = Document::default();
    let (settings, mut scratch, stop) =
        (Settings::new().with_budget(2), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let start = Start {
        edges: &starts,
        along: UP,
    };
    let e = to_next(&w, start, Reach::Walls, &[&slab], &mut cx).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
}
