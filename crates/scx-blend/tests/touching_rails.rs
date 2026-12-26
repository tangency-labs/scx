// Written for solidcorex. Apache-2.0.
//! Two rounds whose rails touch at a point on the support they share (row `LP1-NG7`; the
//! pin's `a_boss_round_touching_the_pocket_floor_round_builds_on_every_side`,
//! tangency-labs/solidcraft#23835): each rail is split at the touch, and the support's
//! boundary there is one loop through the touch vertex, met by both rounds. Also the pin's
//! `a_full_rounds_rail_touched_at_a_point_by_a_third_round_builds`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::{Contacts, Scope, Undecided};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| block(&frame, [mm(size[0]), mm(size[1]), mm(size[2])], cx))
        .unwrap()
        .body
}

/// The edges all of whose points satisfy `on`.
fn edges_where(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                on(curve.point(t))
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A 90 x 90 x 8 plate with a 40 x 40 pocket 5 deep and a radius 5 boss standing on its
/// floor, its axis `15 - gap` from the middle towards side `(dx, dy)`, its seam turned
/// `seam` from that side; the floor's four edges rounded and the boss's foot, both `r`.
fn pocket_with_boss(dx: f64, dy: f64, gap: f64, r: f64, seam: f64) -> Brep {
    let plate = boxed([-45.0, -45.0, 0.0], [90.0, 90.0, 8.0]);
    let pocket = boxed([-20.0, -20.0, 3.0], [40.0, 40.0, 8.0]);
    let at = 20.0 - gap - 5.0;
    let (cx0, cy0) = (dx * at, dy * at);
    let (s, c) = fmath::sin_cos(fmath::atan2(dy, dx) + seam);
    let frame = Frame::new(
        Point3::new(cx0, cy0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let boss = with_cx(|cx| cylinder(&frame, mm(5.0), mm(6.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| {
        let p = boolean(&plate, &pocket, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        boolean(&p, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let floor = edges_where(&body, |p| {
        (p.z - 3.0).abs() < 1e-9
            && ((p.x.abs() - 20.0).abs() < 1e-9 || (p.y.abs() - 20.0).abs() < 1e-9)
    });
    let foot = edges_where(&body, |p| {
        (p.z - 3.0).abs() < 1e-9 && (fmath::hypot(p.x - cx0, p.y - cy0) - 5.0).abs() < 1e-9
    });
    assert_eq!(floor.len(), 4);
    assert!(!foot.is_empty());
    let round = |edges| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| {
        blend_with(
            &body,
            &[round(floor), round(foot)],
            &BlendOptions::default(),
            cx,
        )
        .unwrap()
        .done
        .body
    })
}

/// The closed form (the pin test's): plate less pocket, the boss standing 5 above the
/// floor, the floor's strips of section `A = r^2 (1 - pi/4)` along 160 less their four
/// mitred corners `r^3 (5/3 - pi/2)` each, and the foot round by Pappus.
fn expected(r: f64) -> f64 {
    let a = r * r * (1.0 - PI / 4.0);
    90.0 * 90.0 * 8.0 - 40.0 * 40.0 * 5.0 + 125.0 * PI + 160.0 * a
        - 4.0 * r * r * r * (5.0 / 3.0 - PI / 2.0)
        + 2.0 * PI * (5.0 * a + r * r * r * (5.0 / 6.0 - PI / 4.0))
}

/// The faces with a vertex within `near` of `p`, each as its loop count.
fn faces_at(b: &Brep, p: Point3, near: f64) -> Vec<(FaceId, usize)> {
    b.faces()
        .filter(|f| f.uses().any(|u| (u.start().point() - p).length() <= near))
        .map(|f| (f.id(), f.loops().len()))
        .collect()
}

/// What the body's warnings say it owes, and where for a vertex.
fn owed(b: &Brep) -> Vec<(Owed, Option<Point3>)> {
    sampled_warnings(b)
        .into_iter()
        .map(|w| {
            let WarningKind::Sampled { owed } = w.kind else {
                panic!("{w:?}");
            };
            let at = match w.entity {
                Entity::Vertex(v) => b.vertex(v).map(scx_brep::Vertex::point),
                _ => None,
            };
            (owed, at)
        })
        .collect()
}

/// No face has a vertex on two of its loops.
fn loops_apart(b: &Brep) -> bool {
    b.faces().all(|f| {
        let per: Vec<Vec<_>> = f
            .loops()
            .map(|l| l.uses().map(|u| u.start().id()).collect())
            .collect();
        per.iter().enumerate().all(|(i, a)| {
            per.iter()
                .skip(i + 1)
                .all(|b| a.iter().all(|v| !b.contains(v)))
        })
    })
}

#[test]
fn a_boss_round_touching_the_pocket_floor_round_builds_on_every_side() {
    let sides = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)];
    for r in [1.0, 0.5] {
        // touching, apart by less than a vertex's reach, and overlapping by as little (the
        // pin's third gap, row PF575: the touch is the middle of the run within the reach)
        for d in [0.0, 1e-5, -1e-5] {
            for (dx, dy) in sides {
                // the boss's seam away from the touch, at it, anywhere, and next to it: inside
                // the run within the reach (the pin's turns of 1e-5) and, at r 1, d 0 and the
                // sides along x as in the pin's test, past it (1e-4, 1e-3: a floor edge from the
                // touch to the seam vertex, 6e-4 and 6e-3 long, lies within reach of the wall's
                // rail all along and leaves it only past the seam vertex, row PF1693)
                let far: &[f64] = if r == 1.0 && d == 0.0 && dy == 0.0 {
                    &[1e-4, -1e-4, 1e-3, -1e-3]
                } else {
                    &[]
                };
                for &seam in [PI, 0.0, 0.6131, 1e-5, -1e-5].iter().chain(far) {
                    let case = format!("r {r} d {d:e} side ({dx}, {dy}) seam {seam}");
                    let b = pocket_with_boss(dx, dy, 2.0 * r + d, r, seam);
                    let touch = Point3::new(dx * (20.0 - r), dy * (20.0 - r), 3.0);
                    let at = faces_at(&b, touch, 1e-4);
                    // the floor, its one loop through the touch, and the two rounds
                    assert_eq!(at.len(), 3, "{case}: {at:?}");
                    assert!(at.iter().all(|f| f.1 == 1), "{case}: {at:?}");
                    assert!(loops_apart(&b), "{case}");
                    // the touch is proved the only one; where the bands overlap, the two
                    // rails also cross inside the run, past the reach of the touch, so the
                    // touch is not proved and the body owes it, there
                    // the two rounds' rails meet at the touch, so the band test reads them at
                    // its samples and the pieces' middles (row PF1970): they may owe RailBand
                    let owes: Vec<_> = owed(&b)
                        .into_iter()
                        .filter(|o| o.0 != Owed::RailBand)
                        .collect();
                    if d < 0.0 {
                        assert!(
                            matches!(&owes[..], [(Owed::RailMeetings, Some(p))]
                                if (*p - touch).length() < 1e-5),
                            "{case}: {owes:?}"
                        );
                    } else {
                        assert_eq!(owes, [], "{case}");
                    }
                    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
                    assert!(report.list.is_empty(), "{case}: {report:?}");
                    // the checker's intersector does not resolve the two rounds' tangent
                    // point; nothing else is left open
                    assert!(
                        report.undecided.iter().all(|u| matches!(
                            u,
                            Undecided::SsiRefused { a, b: o, .. }
                                if at.iter().any(|f| f.0 == *a) && at.iter().any(|f| f.0 == *o)
                        )),
                        "{case}: {report:?}"
                    );
                    with_cx(|cx| scx_check::contract(&b, cx, Contacts::Refused)).unwrap();
                    let (v, e) = (vol(&b), expected(r));
                    assert!((v - e).abs() / e < 1e-9, "{case}: {v} vs {e}");
                }
            }
        }
    }
}

/// Row `PF4355` (pin #31415's 24200 case, `fillets_bt`): the boss round's band overlapping the
/// floor round's by more than a vertex's reach but less than the pin's solver tolerance (4e-5
/// at the default zone). The two rails cross twice, 0.039 apart about the touch, and lie up to
/// the overlap apart between. The pin's `curve_contacts` reads the run as one stretch, which
/// its stitch makes one edge; here each rail is split at both crossings and the two pieces
/// between are one edge: the floor's one loop passes through both crossings, no face of the
/// three runs through another, and each crossing owes the meeting it is not proved.
#[test]
fn a_boss_round_overlapping_the_floor_round_by_under_the_pins_tolerance_shares_one_edge() {
    let r = 1.0;
    for d in [-3e-5, -2.5e-5, -3.5e-5] {
        for (dx, dy) in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)] {
            for seam in [PI, 0.6131] {
                let case = format!("d {d:e} side ({dx}, {dy}) seam {seam}");
                let b = pocket_with_boss(dx, dy, 2.0 * r + d, r, seam);
                let touch = Point3::new(dx * (20.0 - r), dy * (20.0 - r), 3.0);
                // the two crossings, each a vertex of the floor and both rounds, no other
                // vertex near the touch
                let near: Vec<Point3> = b
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .filter(|p| (*p - touch).length() < 0.1)
                    .collect();
                assert_eq!(near.len(), 2, "{case}: {near:?}");
                let at = faces_at(&b, touch, 0.1);
                assert_eq!(at.len(), 3, "{case}: {at:?}");
                assert!(at.iter().all(|f| f.1 == 1), "{case}: {at:?}");
                assert!(loops_apart(&b), "{case}");
                // the two crossings are one edge apart, shared by the two rounds
                let shared = b
                    .edges()
                    .filter(|e| {
                        let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
                        ends.iter().all(|p| near.contains(p))
                    })
                    .count();
                assert_eq!(shared, 1, "{case}");
                let owes: Vec<_> = owed(&b)
                    .into_iter()
                    .filter(|o| o.0 != Owed::RailBand)
                    .collect();
                assert!(
                    owes.len() == 2
                        && owes.iter().all(|o| o.0 == Owed::RailMeetings
                            && o.1
                                .is_some_and(|p| near.iter().any(|q| (*q - p).length() < 1e-9))),
                    "{case}: {owes:?}"
                );
                let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
                assert!(report.list.is_empty(), "{case}: {report:?}");
                let (v, e) = (vol(&b), expected(r));
                assert!((v - e).abs() / e < 1e-9, "{case}: {v} vs {e}");
            }
        }
    }
}

/// A plate's 40 x 40 pocket with a boss whose side towards the wall at x = 20 is an arc of
/// radius 500, its crest at x = 18 and its ends at y = `-half` and `half`. The wall's foot and
/// the arc's are each rounded 1, so the two rails touch at (19, 0, 3) and lie within a
/// vertex's reach of each other for too long a stretch to prove it the only place. What the
/// finished body owes, and how many warnings the report has.
fn flat_touch(half: f64) -> (Vec<(Owed, Option<Point3>)>, usize) {
    let (r, big) = (1.0, 500.0_f64);
    let plate = boxed([-45.0, -45.0, 0.0], [90.0, 90.0, 8.0]);
    let pocket = boxed([-20.0, -20.0, 3.0], [40.0, 40.0, 8.0]);
    let x = 18.0 - big + (big * big - half * half).sqrt();
    let c = [(x, -half), (x, half), (5.0, half), (5.0, -half)].map(|(x, y)| Point2::new(x, y));
    let side = Segment::Arc {
        centre: Point2::new(18.0 - big, 0.0),
        start: c[0],
        end: c[1],
        sense: Sense::Forward,
    };
    let segs = vec![
        side,
        Segment::line(c[1], c[2]),
        Segment::line(c[2], c[3]),
        Segment::line(c[3], c[0]),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(2.0), mm(8.0));
    let boss = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let body = with_cx(|cx| {
        let p = boolean(&plate, &pocket, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        boolean(&p, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let floor = |p: Point3| (p.z - 3.0).abs() < 1e-9;
    let edges = edges_where(&body, |p| {
        floor(p) && ((p.x - 20.0).abs() < 1e-9 || (p.x - 18.0).abs() < 0.4)
    });
    assert_eq!(edges.len(), 2);
    let asks: Vec<BlendAsk> = edges
        .into_iter()
        .map(|e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let done = with_cx(|cx| blend_with(&body, &asks, &BlendOptions::default(), cx))
        .unwrap()
        .done;
    (owed(&done.body), done.report.warnings.len())
}

#[test]
fn a_touch_too_flat_to_prove_is_owed_by_the_finished_body() {
    let (all, warnings) = flat_touch(18.0);
    // one warning for each thing owed
    assert_eq!(warnings, all.len());
    // the rails meet at the touch, so the band test reads them at samples (row PF1970): they
    // may owe RailBand
    let owed: Vec<_> = all.into_iter().filter(|o| o.0 != Owed::RailBand).collect();
    // the full round's run-out is decided up front (row PF1204): no retry is owed
    let [(Owed::RailMeetings, Some(p))] = owed[..] else {
        panic!("{owed:?}");
    };
    assert!((p - Point3::new(19.0, 0.0, 3.0)).length() <= 1e-4, "{p:?}");
}

/// The rails' nearest samples are away from the touch here, so the search misses it (as it did
/// before row `PF853`; a pair's one search is row `PF785`'s). The rails stay whole, and the
/// finished body owes their meetings at the first vertex of each, which is in the result.
#[test]
fn a_touch_the_search_misses_is_owed_by_the_finished_body() {
    let (all, warnings) = flat_touch(10.0);
    // one warning for each thing owed
    assert_eq!(warnings, all.len());
    // the band test's samples, owed at the same vertices (rows PF1970, PF7569), are not this
    // test's
    let owed: Vec<_> = all.into_iter().filter(|o| o.0 != Owed::RailBand).collect();
    assert_eq!(owed.len(), 2, "{owed:?}");
    for (o, p) in &owed {
        let p = p.unwrap();
        assert_eq!(*o, Owed::RailMeetings);
        assert!(
            (p.z - 3.0).abs() < 1e-9 && (p.x - 19.0).abs() < 0.2,
            "{p:?}"
        );
    }
}

/// A blend that replaces a vertex passes on what it owed, so a mixed corner's second pass
/// keeps what its first one recorded there (row `PF853`).
#[test]
fn a_vertex_a_blend_replaces_passes_on_what_it_owes() {
    let mut d = boxed([0.0; 3], [10.0; 3]).edit();
    let corner = Point3::new(0.0, 0.0, 10.0);
    let v = d
        .vertices()
        .find(|v| (v.point() - corner).length() < 1e-9)
        .map(scx_brep::Vertex::id)
        .unwrap();
    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(2e-6)).unwrap(),
        basis: Basis::Sampled {
            owed: Owed::RailMeetings,
        },
    }));
    let body = d.finish(&Document::default()).unwrap().0;
    let edges = edges_where(&body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
    let round = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend_with(&body, &[round], &BlendOptions::default(), cx)).unwrap();
    assert!(out.done.body.vertex(v).is_none(), "the corner is gone");
    let owed = owed(&out.done.body);
    assert_eq!(owed.len(), 2, "one at each rail's end there: {owed:?}");
    assert!(owed.iter().all(|(o, at)| *o == Owed::RailMeetings
        && at.is_some_and(|p| ((p - corner).length() - 1.0).abs() < 1e-9)));
    assert_eq!(out.done.report.warnings.len(), 2);
}

/// `p` turned a quarter about z, `q` times.
fn turn(q: usize, p: [f64; 3]) -> [f64; 3] {
    let (mut x, mut y) = (p[0], p[1]);
    for _ in 0..q {
        (x, y) = (-y, x);
    }
    [x, y, p[2]]
}

/// `p` turned back a quarter about z, `q` times.
fn unturn(q: usize, p: Point3) -> Point3 {
    let r = turn((4 - q % 4) % 4, [p.x, p.y, p.z]);
    Point3::new(r[0], r[1], r[2])
}

/// The box from `lo` to `hi` turned `q` quarters about z.
fn turned_box(q: usize, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let (a, b) = (turn(q, lo), turn(q, hi));
    boxed(
        [a[0].min(b[0]), a[1].min(b[1]), lo[2]],
        [(a[0] - b[0]).abs(), (a[1] - b[1]).abs(), hi[2] - lo[2]],
    )
}

/// The pin's third round: a wall 1 thick with both top edges rounded 0.5 (a full round),
/// a plate on its end, and a radius 0.2 boss on the plate whose foot round's rail (radius
/// `0.2 + rb`) touches the full round's rail at a point for `rb` 0.1, and misses it by
/// 1e-4 for 0.0999. Every quarter turn about z moves the faces' seams; each builds, valid,
/// to the closed form.
#[test]
fn a_full_rounds_rail_touched_at_a_point_by_a_third_round_builds() {
    let (rho, a) = (0.2, 1.0 - PI / 4.0);
    for q in 0..4 {
        for rb in [0.1, 0.0999] {
            let case = format!("turn {q}, boss round {rb}");
            let wall = turned_box(q, [9.0, -50.0, -20.0], [10.0, 0.0, 0.0]);
            let plate = turned_box(q, [0.0, 0.0, -20.0], [10.0, 1.0, 0.0]);
            let c = turn(q, [9.2, 0.5, 0.0]);
            let frame = Frame::new(
                Point3::new(c[0], c[1], -0.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let boss = with_cx(|cx| cylinder(&frame, mm(rho), mm(1.5), cx))
                .unwrap()
                .body;
            let body = with_cx(|cx| {
                let b = boolean(&wall, &plate, BooleanOp::Union, cx).unwrap().body;
                boolean(&b, &boss, BooleanOp::Union, cx).unwrap().body
            });
            let at = |q: usize, pick: fn(Point3) -> bool| {
                let got = edges_where(&body, |p| pick(unturn(q, p)));
                assert_eq!(got.len(), 1, "{case}: {got:?}");
                got
            };
            let outer = at(q, |p| (p.x - 10.0).abs() < 1e-9 && p.z.abs() < 1e-9);
            let inner = at(q, |p| {
                (p.x - 9.0).abs() < 1e-9 && p.z.abs() < 1e-9 && p.y < 1e-9
            });
            let foot = at(q, |p| {
                p.z.abs() < 1e-9 && (fmath::hypot(p.x - 9.2, p.y - 0.5) - 0.2).abs() < 1e-9
            });
            let round = |edges, r: f64| BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let b = with_cx(|cx| {
                blend_with(
                    &body,
                    &[round(outer, 0.5), round(inner, 0.5), round(foot, rb)],
                    &BlendOptions::default(),
                    cx,
                )
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body
            });
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.list.is_empty(), "{case}: {report:?}");
            with_cx(|cx| scx_check::contract(&b, cx, Contacts::Refused)).unwrap();
            let want = 1200.0 + PI * rho * rho - a * 0.25 * 101.0
                + 2.0 * PI * (rho * a * rb * rb + rb * rb * rb * (5.0 / 6.0 - PI / 4.0));
            let got = vol(&b);
            assert!((got - want).abs() <= 1e-9 * want, "{case}: {got} vs {want}");
        }
    }
}

/// Two rounds of one radius on the two top edges of a box that meet at a vertex, asked as
/// two separate blends (their rails on the shared top face end at the corner vertex, a
/// meeting at an end of both rails: row `LP1-NG7`, TG19), build as asked in one: no
/// split, the box's six faces and the two rounds. The volume is closed-form: the two
/// removed strips `A l` each less their overlap at the mitre, `r^3 (5/3 - pi/2)`.
#[test]
fn two_rounds_meeting_at_a_corner_split_nothing() {
    let l = 20.0;
    let b = boxed([0.0; 3], [l, l, l]);
    let along_x = edges_where(&b, |p| (p.y).abs() < 1e-9 && (p.z - l).abs() < 1e-9);
    let along_y = edges_where(&b, |p| (p.x - l).abs() < 1e-9 && (p.z - l).abs() < 1e-9);
    assert_eq!((along_x.len(), along_y.len()), (1, 1));
    let round = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let r = 2.0;
    let build = |asks: &[BlendAsk]| {
        with_cx(|cx| blend_with(&b, asks, &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body
    };
    let a = (1.0 - PI / 4.0) * r * r;
    let want = l * l * l - 2.0 * a * l + r * r * r * (5.0 / 3.0 - PI / 2.0);
    let both: Vec<EdgeId> = along_x.iter().chain(&along_y).copied().collect();
    for asks in [
        vec![round(along_x.clone(), r), round(along_y.clone(), r)],
        vec![round(both, r)],
    ] {
        let out = build(&asks);
        assert_eq!(out.faces().count(), 8, "no rail was split");
        // A sphere-like body: Euler's V - E + F = 2 with no vertex of a split rail.
        let (v, e) = (out.vertices().count(), out.edges().count());
        assert_eq!(v + 8, e + 2, "V = {v}, E = {e}");
        assert!(
            (vol(&out) - want).abs() < 1e-8 * want,
            "{} vs {want}",
            vol(&out)
        );
    }
}
