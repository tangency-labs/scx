// Written for solidcorex. Apache-2.0.
//! Row `PF9050`: the upright edge between a hollow and a bulging wall chamfered where every face of
//! the body is a net, geometry promotion off and on, under a level top, one that falls
//! beside the edge and one that leans across it (row `PF9155`).
//!
//! Each foot stands the distance asked along its own wall (ruling D59). The body is upright, so
//! what the chamfer takes is the top's height over the plan between the walls and the chord of the
//! two feet, integrated here without a kernel.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::op::{WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const HIGH: f64 = 10.0;
/// How far beside the edge the falling top is level.
const LEVEL: f64 = 0.1;

/// The body's top, along `(1, -1)` from the edge.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Top {
    Level,
    /// Level for [`LEVEL`], then falling at slope 1.
    Falls,
    /// Falling at slope 1 up to [`LEVEL`] and at 1.5 from there: the face the edge ends on rises
    /// far past the edge's end on the other side.
    Leans,
}

impl Top {
    fn height(self, u: f64) -> f64 {
        match self {
            Self::Level => HIGH,
            Self::Falls => HIGH - (u - LEVEL).max(0.0),
            Self::Leans => HIGH - u - 0.5 * (u - LEVEL).max(0.0),
        }
    }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, nets read as the quadrics they are where it `promotes`.
fn within<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The nets of the upright body whose edge at the origin is between the bulging wall of radius
/// `bulge` about `(bulge, 0)` and the hollow one of radius `hollow` about `(0, -hollow)`, under
/// `top`.
fn between_walls(bulge: f64, hollow: f64, top: Top) -> Brep {
    let doc = Document::default();
    let rod = |x: f64, y: f64, r: f64| {
        let at = Frame::new(Point3::new(x, y, -1.0), Vec3::Z, Vec3::X).unwrap();
        made::cylinder(&at, mm(r), mm(HIGH + 12.0), &doc)
            .unwrap()
            .body
    };
    let k = 0.5_f64.sqrt();
    let at = Frame::new(
        Point3::ORIGIN,
        Vec3::new(-k, -k, 0.0),
        Vec3::new(k, -k, 0.0),
    )
    .unwrap();
    // across the fall and up
    let mut ring = vec![[-30.0, -40.0], [30.0, -40.0]];
    ring.extend([30.0, -30.0].map(|u| [u, top.height(u)]));
    if top != Top::Level {
        ring.insert(3, [LEVEL, top.height(LEVEL)]);
    }
    let p = |[u, z]: [f64; 2]| Point2::new(u, z);
    let outline: Vec<Segment> = (0..ring.len())
        .map(|i| Segment::line(p(ring[i]), p(ring[(i + 1) % ring.len()])))
        .collect();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let body = within(Proofs::Prove, false, |cx| {
        let under = extrude(&region, &at, Span::new(mm(-30.0), mm(30.0)), cx)
            .unwrap()
            .body;
        let keep = Frame::new(Point3::new(-5.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let keep = made::block(&keep, [mm(10.0), mm(40.0), mm(40.0)], &Document::default())
            .unwrap()
            .body;
        let mut op = |a: &Brep, b: &Brep, op| boolean(a, b, op, cx).unwrap().body;
        let cut = op(
            &rod(bulge, 0.0, bulge),
            &rod(0.0, -hollow, hollow),
            BooleanOp::Subtract,
        );
        let cut = op(&cut, &keep, BooleanOp::Intersect);
        op(&cut, &under, BooleanOp::Intersect)
    });
    let twin = nurbs_twin(&body, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    twin
}

/// The upright edge at the origin.
fn upright(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()]
                    .into_iter()
                    .all(|t| {
                        let q = curve.point(t);
                        q.x.abs() < 1e-9 && q.y.abs() < 1e-9
                    })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = *found.as_slice() else {
        panic!("{found:?}");
    };
    e
}

/// Simpson's rule for `f` over `[a, b]`.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2_000;
    let h = (b - a) / f64::from(n);
    let weight = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * f(a + h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// What a chamfer with each foot `d` along its wall takes. In plan `u` runs along `(1, -1)`, the
/// way the top falls, and `v` along `(1, 1)`; the walls and the chord are functions of `u`.
fn taken(bulge: f64, hollow: f64, top: Top, d: f64) -> f64 {
    let k = 0.5_f64.sqrt();
    let uv = |x: f64, y: f64| [k * (x - y), k * (x + y)];
    let foot = |r: f64| {
        let (s, c) = (fmath::sin(d / r), fmath::cos(d / r));
        (r * (1.0 - c), r * s)
    };
    let (x, y) = foot(bulge);
    let [u0, v0] = uv(x, y);
    let (y, x) = foot(hollow);
    let [u1, v1] = uv(x, -y);
    // the bulging wall's axis is at (a, a) in plan, the hollow one's at (b, -b)
    let (a, b) = (k * bulge, k * hollow);
    let wall = |u: f64| {
        if u < 0.0 {
            a - (bulge * bulge - (u - a) * (u - a)).sqrt()
        } else {
            (hollow * hollow - (u - b) * (u - b)).sqrt() - b
        }
    };
    let chord = |u: f64| v0 + (v1 - v0) * (u - u0) / (u1 - u0);
    [[u0, 0.0], [0.0, LEVEL], [LEVEL, u1]]
        .map(|[p, q]| integral(p, q, |u| top.height(u) * (chord(u) - wall(u))))
        .iter()
        .sum()
}

/// Refused before (`blend_unrolled`): the walls bend across the edge, and the region built there
/// was asked for a proof that they do not. A chamfer of 1 at radius 10 under the falling top takes
/// 4.956117. solidcore's feet there are those of the ball of radius 1, which take 5.040222.
#[test]
fn a_chamfer_between_a_hollow_and_a_bulging_net_wall_keeps_its_distances() {
    assert!((taken(10.0, 10.0, Top::Falls, 1.0) - 4.956_117).abs() < 1e-6);
    for (bulge, hollow, top) in [(10.0, 10.0, Top::Falls), (5.0, 20.0, Top::Level)] {
        let body = between_walls(bulge, hollow, top);
        let before = volume_of(&body);
        for (d, proofs, promotes) in [
            (0.25, Proofs::Sample, false),
            (1.0, Proofs::Sample, false),
            (1.0, Proofs::Prove, false),
            (1.0, Proofs::Sample, true),
            (1.0, Proofs::Prove, true),
        ] {
            let name = format!("{bulge} {hollow} {top:?}, {d} {proofs:?} {promotes}");
            let ask = BlendAsk {
                edges: vec![upright(&body)],
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let done = within(proofs, promotes, |cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .done
                .body;
            let report = within(proofs, promotes, |cx| {
                scx_check::check(&done, cx, Scope::Full)
            })
            .unwrap();
            assert!(report.is_clean(), "{name}: {report:?}");
            assert_eq!(done.faces().count(), body.faces().count() + 1, "{name}");
            let (took, want) = (before - volume_of(&done), taken(bulge, hollow, top, d));
            assert!(
                (took - want).abs() < 1e-5,
                "{name}: took {took}, not {want}"
            );
        }
    }
}

/// Refused before (`blend_unrolled`, row `PF9155`), as it stands and turned: the top the edge ends on
/// rises 6 past the edge's end on the far side of the body, farther than the chamfer's rails run on,
/// but 1 beside the edge, where the region is. Turned, the region was read in boxes on the world's
/// axes, and seemed to reach the top's net where it does not.
#[test]
fn a_chamfer_under_a_leaning_net_top_ends_on_it_however_the_body_is_turned() {
    let (bulge, hollow) = (20.0, 10.0);
    let body = between_walls(bulge, hollow, Top::Leans);
    let edge = upright(&body);
    let turn = Affine::rotation(
        Point3::ORIGIN,
        Vec3::new(1.0, 2.0, 3.0),
        37.0_f64.to_radians(),
    )
    .unwrap();
    for (stands, body) in [("upright", body.clone()), ("turned", placed(&body, &turn))] {
        let before = volume_of(&body);
        for (d, proofs, promotes) in [
            (1.0, Proofs::Sample, false),
            (1.0, Proofs::Defer, false),
            (1.0, Proofs::Prove, false),
            (2.0, Proofs::Sample, false),
            (1.0, Proofs::Sample, true),
        ] {
            let name = format!("{stands}, {d} {proofs:?} {promotes}");
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let done = within(proofs, promotes, |cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .done
                .body;
            let report = within(proofs, promotes, |cx| {
                scx_check::check(&done, cx, Scope::Full)
            })
            .unwrap();
            assert!(report.is_clean(), "{name}: {report:?}");
            assert_eq!(done.faces().count(), body.faces().count() + 1, "{name}");
            let took = before - volume_of(&done);
            let want = taken(bulge, hollow, Top::Leans, d);
            assert!(
                (took - want).abs() < 1e-5,
                "{name}: took {took}, not {want}"
            );
        }
    }
}

/// The bulging and the hollow wall of radius `hollow` beside the upright edge.
fn walls(body: &Brep, hollow: f64) -> [FaceId; 2] {
    let on_hollow = |f: FaceId| {
        let Surface::Nurbs(n) = body.face(f).unwrap().surface() else {
            panic!("{f:?} is no net");
        };
        let [x, y, _] = n.points().row(0).unwrap()[0];
        (fmath::hypot(x, y + hollow) - hollow).abs() < 1e-6
    };
    let beside = body.edge(upright(body)).unwrap().fins().map(|f| f.face);
    let (h, b): (Vec<FaceId>, Vec<FaceId>) = beside.partition(|f| on_hollow(*f));
    [b[0], h[0]]
}

/// `body` with two knots more in its hollow wall's net beside the edge, and the row of points
/// they leave third from it moved `by` along y: the edge and the wall's tangent there stay, and
/// the wall's bend at the edge changes by 1.4e-4 of 0.1 for `by` 1e-7.
fn with_row_moved(body: &Brep, hollow: f64, by: f64) -> Brep {
    let [_, wall] = walls(body, hollow);
    let Surface::Nurbs(n) = body.face(wall).unwrap().surface() else {
        panic!("no net");
    };
    let end = n.domain().x_max();
    let n = [0.06, 0.03].iter().fold(n.as_ref().clone(), |n, back| {
        n.insert_knot(ParamAxis::U, end - back, 1).unwrap()
    });
    let mut points = n.points().clone();
    let third = points.rows().count() - 3;
    for p in points.row_mut(third).unwrap() {
        p[1] += by;
    }
    let knots = |a| n.knot_vector(a).clone();
    let (u, v) = (knots(ParamAxis::U), knots(ParamAxis::V));
    let moved = NurbsSurface::new(u, v, points, n.weights().cloned()).unwrap();
    let mut draft = body.edit();
    draft.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(moved));
    draft.finish(&Document::default()).unwrap().0
}

/// How far along the bulging wall from the edge the chamfer's two vertices on it stand.
fn bulging_feet(done: &Brep, bulge: f64) -> Vec<f64> {
    done.vertices()
        .map(|v| v.record().point)
        .filter(|p| (fmath::hypot(p.x - bulge, p.y) - bulge).abs() < 1e-7)
        .map(|p| bulge * fmath::atan2(p.y, bulge - p.x))
        .filter(|s| (0.5..1.5).contains(s))
        .collect()
}

/// A net 1e-7 off the cylinder it stands for bends by 0.09986 for 0.1 at the edge. Read once
/// with that bend, both feet stood 1e-4 short of their distance and nothing said so: 0.999923711
/// on the bulging wall, which had not moved. The same knots with no point moved are the cylinder
/// but for rounding, and keep the constant feet and their proof.
#[test]
fn a_net_wall_a_little_off_its_cylinder_leaves_the_other_foot_where_it_was_asked() {
    for top in [Top::Level, Top::Falls] {
        let round = between_walls(10.0, 10.0, top);
        for by in [0.0, 1e-7] {
            let body = with_row_moved(&round, 10.0, by);
            let before = volume_of(&body);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for promotes in [false, true] {
                    let name = format!("{top:?} {by} {proofs:?} {promotes}");
                    let ask = BlendAsk {
                        edges: vec![upright(&body)],
                        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
                        section: Section::Chord,
                    };
                    let done = within(proofs, promotes, |cx| blend(&body, &[ask], cx))
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                        .done
                        .body;
                    let report = within(proofs, promotes, |cx| {
                        scx_check::check(&done, cx, Scope::Full)
                    })
                    .unwrap();
                    assert!(report.is_clean(), "{name}: {report:?}");
                    let feet = bulging_feet(&done, 10.0);
                    assert_eq!(feet.len(), 2, "{name}: {feet:?}");
                    assert!(
                        feet.iter().all(|s| (s - 1.0).abs() < 1e-9),
                        "{name}: {feet:?}"
                    );
                    let (took, want) = (before - volume_of(&done), taken(10.0, 10.0, top, 1.0));
                    let near = if by > 0.0 { 5e-6 } else { 1e-9 };
                    assert!(
                        (took - want).abs() < near,
                        "{name}: took {took}, not {want}"
                    );
                    // sampled only where the stations hold it
                    let along = WarningKind::Sampled {
                        owed: Owed::ChamferAlong,
                    };
                    let held = sampled_warnings(&done).iter().any(|w| w.kind == along);
                    assert_eq!(held, by > 0.0, "{name}");
                }
            }
        }
    }
}

/// What the chamfer takes at 1 along the bulging wall and 0.7 to its tangent there, both walls of
/// radius 10 under a level top: the height over the plan between the walls and the chord, which
/// leaves the foot at that angle and ends on the hollow wall's circle.
const TAKEN_AT_AN_ANGLE: f64 = 3.810_251_088_666_508;

/// A distance and angle beside a net 1e-7 off its cylinder. Refused before
/// (`AngleNotHeld`, row `BL30`): read on one section the foot asked at 1 along the
/// bulging wall stood at 0.999958. Held at every station (row `PF9077`) it stands where it was
/// asked, on the net as on the cylinder.
#[test]
fn an_angle_beside_a_net_a_little_off_its_cylinder_is_held() {
    let round = between_walls(10.0, 10.0, Top::Level);
    for by in [0.0, 1e-7] {
        let body = with_row_moved(&round, 10.0, by);
        let before = volume_of(&body);
        let [along, _] = walls(&body, 10.0);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for promotes in [false, true] {
                let name = format!("{by} {proofs:?} {promotes}");
                let ask = BlendAsk {
                    edges: vec![upright(&body)],
                    size: Size::Chamfer(Chamfer::DistanceAngle {
                        distance: mm(1.0),
                        angle: 0.7,
                        along,
                    }),
                    section: Section::Chord,
                };
                let done = within(proofs, promotes, |cx| blend(&body, &[ask], cx))
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    .done
                    .body;
                let report = within(proofs, promotes, |cx| {
                    scx_check::check(&done, cx, Scope::Full)
                })
                .unwrap();
                assert!(report.is_clean(), "{name}: {report:?}");
                let feet = bulging_feet(&done, 10.0);
                assert_eq!(feet.len(), 2, "{name}: {feet:?}");
                assert!(
                    feet.iter().all(|s| (s - 1.0).abs() < 1e-9),
                    "{name}: {feet:?}"
                );
                let took = before - volume_of(&done);
                assert!(
                    (took - TAKEN_AT_AN_ANGLE).abs() < 1e-9,
                    "{name}: took {took}, not {TAKEN_AT_AN_ANGLE}"
                );
            }
        }
    }
}

/// `body` moved along its upright edge by `up`.
fn lifted(body: &Brep, up: f64) -> Brep {
    placed(body, &Affine::translation(Vec3::new(0.0, 0.0, up)))
}

fn placed(body: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// `body` with its hollow wall's net rippled beside the edge: a knot every 0.05 over the last 1.6
/// of it and the points they leave moved `by` along y, to either side in turn. The last three rows
/// stay, and with them the edge and the wall's tangent and bend there.
fn rippled(body: &Brep, hollow: f64, by: f64) -> Brep {
    let [_, wall] = walls(body, hollow);
    let Surface::Nurbs(n) = body.face(wall).unwrap().surface() else {
        panic!("no net");
    };
    let end = n.domain().x_max();
    let n = (1..=32).fold(n.as_ref().clone(), |n, k| {
        n.insert_knot(ParamAxis::U, end - 0.05 * f64::from(k), 1)
            .unwrap()
    });
    let mut points = n.points().clone();
    let rows = points.rows().count();
    for i in rows - 30..rows - 3 {
        let by = if i % 2 == 0 { by } else { -by };
        for p in points.row_mut(i).unwrap() {
            p[1] += by;
        }
    }
    let knots = |a| n.knot_vector(a).clone();
    let (u, v) = (knots(ParamAxis::U), knots(ParamAxis::V));
    let moved = NurbsSurface::new(u, v, points, n.weights().cloned()).unwrap();
    let mut draft = body.edit();
    draft.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(moved));
    draft.finish(&Document::default()).unwrap().0
}

/// How far along the hollow wall of `body`, the net itself, the chamfer's vertices on it stand
/// from the edge: the length of the net's own line at their height.
fn hollow_feet(body: &Brep, done: &Brep, hollow: f64) -> Vec<f64> {
    let [_, wall] = walls(body, hollow);
    let net = body.face(wall).unwrap().surface().clone();
    let Surface::Nurbs(n) = &net else {
        panic!("no net");
    };
    let end = n.domain().x_max();
    done.vertices()
        .map(|v| v.record().point)
        .filter(|p| (0.5..1.5).contains(&p.x) && p.y < 0.0)
        .filter_map(|p| {
            let read = net
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            let foot = read.foot();
            // at 1e6 up the edge a vertex stands some 1e-6 past the net's end, along the edge
            let on = (foot.point - p).length() < 1e-5;
            let at = |k: u32| {
                let t = f64::from(k) / 40_000.0;
                net.point(Point2::new(foot.at.x + t * (end - foot.at.x), foot.at.y))
            };
            on.then(|| (0..40_000).map(|k| (at(k + 1) - at(k)).length()).sum())
        })
        .collect()
}

/// Neither where the body stands nor how often its wall rises and falls lets a wrong foot by. A
/// net 1e-7 off its cylinder, or one with 27 ripples of 1e-7 that leave its bend at the edge alone,
/// is solved on the net, at the origin and up its edge, where the coordinates are 1e3 and 1e6.
#[test]
fn a_net_wall_off_its_cylinder_is_held_wherever_it_stands_and_however_it_runs() {
    let round = between_walls(10.0, 10.0, Top::Level);
    let bodies = [
        ("round", round.clone()),
        ("moved row", with_row_moved(&round, 10.0, 1e-7)),
        ("rippled", rippled(&round, 10.0, 1e-7)),
    ];
    let runs = [
        (0.0, Proofs::Sample),
        (0.0, Proofs::Prove),
        (1024.0, Proofs::Sample),
        (1_048_576.0, Proofs::Sample),
    ];
    for (what, body) in bodies {
        for (up, proofs) in runs {
            let name = format!("{what} {up} {proofs:?}");
            let body = lifted(&body, up);
            let ask = BlendAsk {
                edges: vec![upright(&body)],
                size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
                section: Section::Chord,
            };
            let done = within(proofs, true, |cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .done
                .body;
            let report =
                within(proofs, true, |cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
            assert!(report.is_clean(), "{name}: {report:?}");
            for feet in [bulging_feet(&done, 10.0), hollow_feet(&body, &done, 10.0)] {
                assert_eq!(feet.len(), 2, "{name}: {feet:?}");
                assert!(
                    feet.iter().all(|s| (s - 1.0).abs() < 1e-9),
                    "{name}: {feet:?}"
                );
            }
            let along = WarningKind::Sampled {
                owed: Owed::ChamferAlong,
            };
            let held = sampled_warnings(&done).iter().any(|w| w.kind == along);
            if what != "round" || up == 0.0 {
                assert_eq!(held, what != "round", "{name}");
            }
        }
    }
}

/// Row `PF9050`: a quarter of a rod of radius 10 with a ring groove (a torus of radii 11 and 4 about its
/// axis), every face a net, both rims chamfered. The nets are the cylinder and the torus to rounding,
/// so the feet are read on them and nothing is sampled along the rims, however deep the chamfer. The
/// torus's lean was bounded by a third, in radians, of the millimetres allowed its place, which from a
/// chamfer of 1.4 on is all the lean allowed; the chamfer solved in its place took 4.2e-5 too much.
/// What goes, by Pappus, is a quarter turn of the piece between the rod's line, the tube's arc and
/// the chord of the feet.
#[test]
fn the_rims_of_a_groove_written_as_nets_are_chamfered_on_its_torus() {
    let doc = Document::default();
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let rod = made::cylinder(&at(-12.0), mm(10.0), mm(24.0), &doc)
        .unwrap()
        .body;
    let ring = made::torus(&at(0.0), mm(11.0), mm(4.0), &doc).unwrap().body;
    let quarter = made::block(&at(-12.0), [mm(20.0), mm(20.0), mm(24.0)], &doc)
        .unwrap()
        .body;
    let body = within(Proofs::Sample, true, |cx| {
        let part = boolean(&rod, &quarter, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        boolean(&part, &ring, BooleanOp::Subtract, cx).unwrap().body
    });
    let nets = nurbs_twin(&body, &[]).unwrap().body;
    // the rims stand at 15^0.5 either side of the middle, on the rod
    let high = 15.0_f64.sqrt();
    let rims: Vec<EdgeId> = nets
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()]
                    .into_iter()
                    .all(|t| (curve.point(t).z.abs() - high).abs() < 1e-6)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rims.len(), 2, "{rims:?}");
    let before = volume_of(&nets);
    for d in [0.2, 1.0, 1.4, 3.0] {
        // the section area's first moment about the axis: the integral of rho^2 / 2 along z
        let from = fmath::atan2(high, -1.0);
        let to = from + d / 4.0;
        let (rho, z) = (11.0 + 4.0 * fmath::cos(to), 4.0 * fmath::sin(to));
        let arc = integral(from, to, |a| {
            let c = fmath::cos(a);
            (11.0 + 4.0 * c) * (11.0 + 4.0 * c) * 2.0 * c
        });
        let chord = (high + d - z) * (100.0 + 10.0 * rho + rho * rho) / 6.0;
        let truth = core::f64::consts::PI * (50.0 * d - chord - arc);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for promotes in [false, true] {
                let name = format!("{d} {proofs:?} {promotes}");
                let ask = BlendAsk {
                    edges: rims.clone(),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                let done = within(proofs, promotes, |cx| blend(&nets, &[ask], cx))
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    .done
                    .body;
                let report =
                    within(proofs, true, |cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
                assert!(report.is_clean(), "{name}: {report:?}");
                let took = before - volume_of(&done);
                assert!((took - truth).abs() < 1e-7, "{name}: {took} for {truth}");
                let along = WarningKind::Sampled {
                    owed: Owed::ChamferAlong,
                };
                assert!(
                    !sampled_warnings(&done).iter().any(|w| w.kind == along),
                    "{name}"
                );
            }
        }
    }
}
