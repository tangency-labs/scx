// Written for solidcorex. Apache-2.0.
//! The space made again to the plane asked for, where its walls carry a landing to a gap that
//! may be none or a whole zone ([`super::space`]).

use super::*;
use scx_brep::op::{NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_num::frame::Sense;
use scx_planar::Segment;

/// A tilt, 2^-51, that is parallel to rounding.
const TILT: f64 = 2.0 * f64::EPSILON;

/// The block 60 x 50 x 65 on z = 0 with a pocket down to z 50 whose walls at x 17 and 31 run
/// apart by 0.25 a height downward: they reach x 4.5 and 43.5 at the underside. With it the
/// pocket's floor and the block's underside.
fn pocketed(cx: &mut Cx<'_>) -> (Brep, FaceId, Surface) {
    let v = |x, y, z| Vec3::new(x, y, z);
    let stock = scx_make::block(&Frame::WORLD, [60.0, 50.0, 65.0].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let at = Frame::new(
        Point3::new(0.0, 30.0, 0.0),
        v(0.0, -1.0, 0.0),
        v(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at_corner = [[17.0, 50.0], [31.0, 50.0], [26.0, 70.0], [22.0, 70.0]];
    let sides = (0..4)
        .map(|i| {
            let [a, b] = [at_corner[i], at_corner[(i + 1) % 4]];
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let tool = scx_make::extrude(&region, &at, span, cx).unwrap().body;
    let body = scx_boolean::boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let level = |z: f64| {
        let mut hit = body.faces().filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
        });
        let one = hit.next().unwrap();
        assert!(hit.next().is_none());
        (one.id(), one.surface().clone())
    };
    let (floor, under) = (level(50.0).0, level(0.0).1);
    (body, floor, under)
}

/// The plane at the height `mid + rise (x - 24)`.
fn sloped(mid: f64, rise: f64) -> Surface {
    let at = Frame::new(
        Point3::new(24.0, 25.0, mid),
        Vec3::new(-rise, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Plane(Plane::new(at))
}

/// t2 1226C: over the floor (x 17 to 31) the gap to the underside is a web, and at the wall's
/// foot (x 43.5) it is a zone and more, or less than nothing. The space then ends on the plane
/// asked for, with no web, as if it had not been told of the landing, and what the first try
/// cost is counted too. A gap that is a web all over is landed on.
#[test]
fn a_space_its_walls_carry_past_a_web_is_made_to_the_plane_asked_for() {
    let doc = scx_brep::Document::default();
    let zone = doc.resolution().zone().mm();
    for (mid, rise, lands) in [
        (zone - 12.0 * TILT, TILT, false),
        (12.0 * TILT, -TILT, false),
        (0.5 * zone, TILT, true),
    ] {
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let (body, floor, under) = pocketed(&mut cx);
        let to = sloped(mid, rise);
        let (Surface::Plane(q), Surface::Plane(past)) = (&to, &under) else {
            panic!()
        };
        // Over the floor alone it is a web.
        let down = Vec3::new(0.0, 0.0, -1.0);
        let own_box = body.face(floor).unwrap().bounding_box().unwrap();
        let most = gaps(own_box, q.frame(), past.frame(), down);
        assert!(is_web(&most, zone), "{most:?}");
        let most = most.iter().fold(0.0_f64, |a, h| a.max(h.hi));

        let none = BTreeSet::new();
        let sides = Sides {
            ends: &none,
            level: &none,
        };
        let mut made = |land: Option<&Landing>| {
            let since = cx.scratch.unreported();
            let s = space(
                &body,
                floor,
                &to,
                (land, sides),
                &mut Budget::unlimited(),
                &mut cx,
            )
            .unwrap()
            .unwrap();
            (s, cx.scratch.take_unreported(since))
        };
        let (plain, once) = made(None);
        let (s, work) = made(Some(&(under.clone(), most)));
        assert!(!s.add && plain.web.is_none());
        assert_eq!(s.web.is_some(), lands, "{mid}");
        assert!(once > 0);
        let cap = |s: &Space| {
            let b = s.body.bounding_box().unwrap();
            let floor_of = s.body.faces().filter(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().z.abs() > 0.5 && p.frame().origin().z < 25.0)
            });
            let at: Vec<f64> = floor_of
                .map(|f| match f.surface() {
                    Surface::Plane(p) => p.frame().origin().z,
                    _ => f64::NAN,
                })
                .collect();
            assert_eq!(at.len(), 1);
            (at[0], b.max().x - b.min().x)
        };
        let ((z, wide), (z0, wide0)) = (cap(&s), cap(&plain));
        // The rounding of the 50 the space is long.
        assert!((z0 - mid).abs() < 1e-13, "{z0} for {mid}");
        assert!((wide0 - 39.0).abs() < 4.0 * zone, "{wide0}");
        if lands {
            assert!(z.abs() < 1e-13, "{z}");
        } else {
            assert_eq!((z, wide), (z0, wide0));
            // The space to the landing, thrown away, and the one kept.
            assert!(work >= 2 * once, "{work} of {once}");
        }
    }
}

/// A bar whose section is the square of side 10 with one end a half circle, tangent to its two
/// sides: the outline, about the middle of the square.
fn round_ended(res: scx_num::units::Resolution) -> Region {
    let p = Point2::new;
    let sides = vec![
        Segment::line(p(-5.0, -5.0), p(5.0, -5.0)),
        Segment::arc(p(5.0, 0.0), p(5.0, -5.0), p(5.0, 5.0), Sense::Forward),
        Segment::line(p(5.0, 5.0), p(-5.0, 5.0)),
        Segment::line(p(-5.0, 5.0), p(-5.0, -5.0)),
    ];
    Region::new(sides, vec![], res).unwrap()
}

/// The edges of `body` the plane `at` may cross, with whether each is a rail and what that owes.
fn read(body: &Brep, at: &Plane, cx: &mut Cx<'_>) -> Vec<(EdgeId, bool, Vec<Owed>)> {
    let edges: Vec<_> = body.edges().map(Edge::id).collect();
    edges
        .into_iter()
        .filter_map(|e| {
            let (mark, budget) = (cx.scratch.owed_mark(), &mut Budget::unlimited());
            if !crosses(body, e, at, budget, cx.stop).unwrap() {
                assert!(cx.scratch.take_owed(mark).is_empty());
                return None;
            }
            let rail = is_rail(body, e, budget, cx).unwrap();
            let owed = cx.scratch.take_owed(mark).iter().map(|o| o.owed).collect();
            Some((e, rail, owed))
        })
        .collect()
}

fn level(z: f64) -> Plane {
    let at = Point3::new(0.0, 0.0, z);
    Plane::new(Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// A round-ended bar twisted by half a radian: its walls are sweeps, whose normals no proof reads.
/// Of its four long edges the half circle's two are rails and the square's two corners are not;
/// each answer is read at stations and owed, in both modes.
#[test]
fn a_rail_between_swept_walls_is_read_at_stations_and_owed() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = scx_brep::Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let line = scx_make::Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 12.0),
        };
        let path = scx_make::Path::new(&[line], doc.resolution()).unwrap();
        let shape = scx_make::Shape {
            twist: 0.5,
            ..scx_make::Shape::PLAIN
        };
        let body = scx_make::sweep(
            &round_ended(doc.resolution()),
            &Frame::WORLD,
            &path,
            &scx_make::PathFrame::Shaped(shape),
            cx,
        )
        .unwrap()
        .body;
        let got = read(&body, &level(6.0), cx);
        assert_eq!(got.len(), 4, "{got:?}");
        assert_eq!(got.iter().filter(|x| x.1).count(), 2, "{got:?}");
        assert!(got.iter().all(|x| x.2 == [Owed::TangentSampled]), "{got:?}");
    }
}

/// The same section turned about an axis 10 off its flat end: the half circle's two rails are circles between a
/// torus and a plane or a cylinder. A plane through the axis crosses every circle, and all of it
/// is proved: nothing is owed. A plane that only touches the rails'
/// sides, or lies past them, crosses neither.
#[test]
fn a_circle_rail_is_proved_and_owes_nothing() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(10.0, -5.0), p(20.0, -5.0)),
        Segment::arc(p(20.0, 0.0), p(20.0, -5.0), p(20.0, 5.0), Sense::Forward),
        Segment::line(p(20.0, 5.0), p(10.0, 5.0)),
        Segment::line(p(10.0, 5.0), p(10.0, -5.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let body = scx_make::revolve(&region, &Frame::WORLD, scx_make::Turn::Full, cx)
        .unwrap()
        .body;
    let got = read(&body, &level(0.0), cx);
    let round = |e: EdgeId| match body.edge(e).unwrap().shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } => Some(c.radius().mm()),
        _ => None,
    };
    let mut rings: Vec<_> = got
        .iter()
        .filter_map(|x| Some((round(x.0)?, x.1)))
        .collect();
    rings.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(
        rings,
        [(10.0, false), (10.0, false), (20.0, true), (20.0, true)]
    );
    assert!(got.iter().all(|x| x.2.is_empty()), "{got:?}");
    let zone = doc.resolution().zone().mm();
    let crossed = |z: f64, cx: &mut Cx<'_>| {
        let got = read(&body, &level(z), cx);
        got.iter().filter(|x| round(x.0).is_some()).count()
    };
    assert_eq!(crossed(20.0 - 2.0 * zone, cx), 2);
    assert_eq!(crossed(20.0, cx), 0);
    assert_eq!(crossed(26.0, cx), 0);
}

/// A plane whose origin is 2^43 along it from an edge 8e-5 long that it cuts in half square on
/// (review 1291R): in ordinary doubles both ends' heights, 2.8e-5 either way, are lost.
#[test]
fn an_edge_far_from_a_planes_origin_is_not_said_to_miss_it() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let side = 8e-5;
    let corner = Point3::new(-0.5 * side, 0.0, 0.0);
    let at = Frame::new(corner, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let body = scx_make::block(&at, [side, 1.0, 1.0].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let far = 8_796_093_022_208.0;
    let to = Frame::new(
        Point3::new(far, -far, 0.0),
        Vec3::new(1.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let to = Plane::new(to.unwrap());
    let short = body.edges().find(|e| {
        let [a, b] = [e.start().point(), e.end().point()];
        a.y == 0.0 && b.y == 0.0 && a.z == 0.0 && b.z == 0.0
    });
    let free = &mut Budget::unlimited();
    assert!(crosses(&body, short.unwrap().id(), &to, free, cx.stop).unwrap());
}

/// Two blocks face each other across a gap. The first is told clear of the other's wall only where
/// the gap is more than the one asked for and the wall's stated accuracy together: at the gap
/// itself it is not. Every edge read is charged, and the stop is asked for.
#[test]
fn a_wall_at_the_gap_itself_is_not_told_clear() {
    const GAP: f64 = 1.0 / 131_072.0;
    const HAIR: f64 = GAP / 1024.0;
    let doc = scx_brep::Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let side = [Length::from_mm(1.0); 3];
    let space = scx_make::block(&Frame::WORLD, side, &mut cx).unwrap().body;
    let target = Surface::Plane(Plane::new(
        Frame::new(Point3::new(1.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
    ));
    let mut asked = |away: f64, acc: f64, limit: u64, stop: &Stop| {
        let at = Frame::new(Point3::new(1.0 + away, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let mut other = scx_make::block(&at, side, &mut cx).unwrap().body;
        let id = other
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().x < 1.5 + away))
            .unwrap()
            .id();
        if acc > 0.0 {
            let corner = other.face(id).unwrap().uses().next().unwrap().start().id();
            let mut d = other.edit();
            d.vertex_mut(corner).unwrap().accuracy =
                Some(std::sync::Arc::new(scx_num::cert::Recorded {
                    acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
                    basis: scx_num::cert::Basis::Stated,
                }));
            other = d.finish(&doc).unwrap().0;
        }
        let mut budget = Budget::new(limit);
        let wall = other.face(id).unwrap();
        let clear = clear_of_flat(&space, &target, wall, GAP, &mut budget, stop);
        (clear, budget.used())
    };
    let go = Stop::new();
    let mut clear = |away, acc| asked(away, acc, u64::MAX, &go).0.unwrap();
    assert!(!clear(0.0, 0.0));
    assert!(!clear(GAP, 0.0));
    assert!(clear(GAP + HAIR, 0.0));
    assert!(!clear(GAP + HAIR, HAIR));
    assert!(clear(GAP + 3.0 * HAIR, HAIR));
    // The wall's four edges and those of the six faces, on the first axis.
    let (told, work) = asked(1.0, 0.0, u64::MAX, &go);
    assert!(told.unwrap() && work == 28);
    assert!(asked(1.0, 0.0, 28, &go).0.unwrap());
    let short = asked(1.0, 0.0, 27, &go).0.unwrap_err();
    assert_eq!(short.kind(), ErrorKind::Exhausted);
    let halt = Stop::new();
    halt.set();
    assert!(matches!(
        asked(1.0, 0.0, 28, &halt).0,
        Err(LocalError::Stopped)
    ));
}

/// Review 1390E. A prism whose bottom wall moves up by 0.5, or to 1.5e-5 below the end of the wall beside it, with the
/// faces still to move given one by one: every edge of each is paid for, found or not, and so is each entry of
/// the step's changes, once. The outline twice as long costs twice as much and no more, a grant one short of it
/// runs out, and a stop set as the last face is taken up ends the walk in that face's outline.
#[test]
fn a_hair_left_in_a_later_outline_is_sought_on_the_grant() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let mut all_missed = Vec::new();
    for n in [12_u32, 24] {
        // The wall at x = 20 is 1 high; from there an arc of `n` chords rises to (0, 3).
        let mut at = vec![[0.0, 0.0], [20.0, 0.0], [20.0, 1.0]];
        at.extend((1..n).map(|i| {
            let t = f64::from(i) / f64::from(n);
            [20.0 - 20.0 * t, 1.0 + 2.0 * t + 40.0 * t * (1.0 - t)]
        }));
        at.push([0.0, 3.0]);
        let count = at.len();
        let mut late = 0;
        for first in 0..count {
            let at: Vec<Point2> = (0..count)
                .map(|i| at[(i + first) % count])
                .map(|[x, y]| Point2::new(x, y))
                .collect();
            let sides = (0..count)
                .map(|i| Segment::line(at[i], at[(i + 1) % count]))
                .collect();
            let region = Region::new(sides, vec![], doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
            let body = scx_make::extrude(&region, &Frame::WORLD, span, cx)
                .unwrap()
                .body;
            let facing = |d: Vec3| {
                let is = |f: &Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.dot(d) > 0.999_999);
                body.faces().find(is).unwrap()
            };
            let (under, end) = (facing(-Vec3::Y), facing(Vec3::Z));
            // The edge of the end face the step may leave a hair of.
            let last = end.uses().last().unwrap().edge();
            let low = [last.start().point(), last.end().point()];
            let is_last = low.iter().all(|p| p.x > 19.9 && p.y < 1.1);
            if first > 0 && !is_last {
                continue;
            }
            // Clear of the step: the arc's chords, then the end face.
            let clear = body.faces().filter(|f| {
                f.outward_flat()
                    .is_some_and(|(_, m)| m.y > 0.1 && m.z.abs() < 0.1)
            });
            let later: Vec<FaceId> = clear.map(Face::id).chain([end.id()]).collect();
            let up = |by: f64, cx: &mut Cx<'_>| {
                let old = under.surface();
                let to = old.transformed(&scx_num::math::Affine::translation(Vec3::Y * by));
                replace_step(&body, &[(under.id(), to.unwrap().0)], cx)
                    .unwrap()
                    .0
            };
            let missed = up(0.5, cx);
            let found = up(1.0 - 1.5e-5, cx);
            for (done, hit) in [(&missed, false), (&found, true)] {
                if hit && !is_last {
                    continue;
                }
                late += u32::from(hit);
                let read = |budget: &mut Budget, stop: &Stop, halts: bool| {
                    let faces = later.iter().copied().inspect(|&g| {
                        if halts && g == end.id() {
                            stop.set();
                        }
                    });
                    left_a_hair(&body, faces, done, budget, stop)
                };
                let mut budget = Budget::unlimited();
                assert_eq!(read(&mut budget, &Stop::new(), false).unwrap(), hit);
                let mut entries = 0;
                let _ = done.changes.edges.kept_index(|k| {
                    entries += k as u64;
                    Ok::<_, LocalError>(())
                });
                // Four edges round each chord's wall and all of the end's, each and what it went to.
                let uses = 4 * u64::from(n) + count as u64;
                assert_eq!(budget.used(), entries + 2 * uses, "{n} {hit}");
                if first == 0 && !hit {
                    all_missed.push(budget.used() - entries);
                }
                for grant in 0..budget.used() {
                    let got = read(&mut Budget::new(grant), &Stop::new(), false);
                    assert_eq!(got.map_err(|e| e.kind()), Err(ErrorKind::Exhausted));
                }
                let mut paid = Budget::unlimited();
                let got = read(&mut paid, &Stop::new(), true);
                assert_eq!(got.map_err(|e| e.kind()), Err(ErrorKind::Cancelled));
                assert_eq!(paid.used(), entries + 8 * u64::from(n));
            }
        }
        assert!(late > 0, "no outline has it last");
    }
    // Five uses a chord and three more, each twice.
    assert_eq!(all_missed, [2 * (5 * 12 + 3), 2 * (5 * 24 + 3)]);
}

/// A space under a slope and many small blocks before the slope, in the space's box and clear of it.
/// Their reads share one grant: enough for any one of them, it runs out over them all, and what was
/// spent is noted. A stop ends them.
#[test]
fn the_walls_near_a_space_are_read_on_one_grant() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let n = 6;
    let far = 10.0 * f64::from(n);
    let section = [[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]];
    let points: Vec<Point3> = [0.0, far]
        .iter()
        .flat_map(|&y| section.map(|[x, z]| Point3::new(x, y, z)))
        .collect();
    let mut loops = vec![vec![0, 1, 2], vec![5, 4, 3]];
    loops.extend((0..3).map(|i| vec![i, i + 3, (i + 1) % 3 + 3, (i + 1) % 3]));
    let space = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let mut body: Option<Brep> = None;
    for i in 0..n {
        let low = Point3::new(7.0, 10.0 * f64::from(i) + 4.0, 7.0);
        let at = Frame::new(low, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let one = scx_make::block(&at, [1.0; 3].map(Length::from_mm), cx)
            .unwrap()
            .body;
        body = Some(match body {
            Some(b) => {
                scx_boolean::boolean(&b, &one, BooleanOp::Union, cx)
                    .unwrap()
                    .body
            }
            None => one,
        });
    }
    let body = body.unwrap();
    let slope = Frame::new(
        Point3::new(10.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::Y,
    )
    .unwrap();
    let to = Surface::Plane(Plane::new(slope));
    let f = body.faces().next().unwrap().id();
    let room = space.bounding_box().unwrap();
    let read = |budget: &mut Budget, cx: &mut Cx<'_>, only: Option<FaceId>| {
        let near = |g| only.is_none_or(|x| x == g);
        walls_met(
            &body,
            &space,
            (f, &to, room, far),
            near,
            Apart::Left,
            budget,
            cx,
        )
    };
    let each: Vec<u64> = body
        .faces()
        .map(|g| {
            let mut budget = Budget::unlimited();
            assert!(read(&mut budget, cx, Some(g.id())).unwrap().is_empty());
            budget.used()
        })
        .collect();
    let (most, sum) = (
        each.iter().copied().max().unwrap(),
        each.iter().sum::<u64>(),
    );
    assert!(most > 0 && 2 * most < sum);
    for limit in [most, 2 * most, sum - 1] {
        let (mut budget, since) = (Budget::new(limit), cx.scratch.unreported());
        let got = read(&mut budget, cx, None).map_err(|e| e.kind());
        assert_eq!(got, Err(ErrorKind::Exhausted), "{limit} of {sum}");
        assert_eq!(cx.scratch.take_unreported(since), budget.used());
        assert_eq!(budget.used(), limit + 1);
    }
    assert_eq!(read(&mut Budget::new(sum), cx, None).unwrap(), []);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = read(&mut Budget::unlimited(), cx, None).map_err(|e| e.kind());
    assert_eq!(got, Err(ErrorKind::Cancelled));
}

/// The prism over a polygon of `n` corners at radius 20, 10 high, and its top.
fn many_sided(n: u32, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let corner = |i: u32| {
        let a = f64::from(i % n) * core::f64::consts::TAU / f64::from(n);
        Point2::new(20.0 * fmath::cos(a), 20.0 * fmath::sin(a))
    };
    let sides = (0..n)
        .map(|i| Segment::line(corner(i), corner(i + 1)))
        .collect();
    drawn(sides, cx)
}

/// The region within `sides` in the ground plane, 10 high, and its top.
fn drawn(sides: Vec<Segment>, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let body = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let top = |f: &Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().z.abs() > 0.5 && p.frame().origin().z > 5.0)
    };
    let top = body.faces().find(top).unwrap().id();
    (body, top)
}

/// What the search round the top of `body` costs on a grant of `grant`, and its answer.
fn search(
    (body, top): &(Brep, FaceId),
    z: f64,
    grant: u64,
    stop: &Stop,
) -> (u64, Result<(), LocalError>) {
    let mut budget = Budget::new(grant);
    let to = [(*top, Surface::Plane(level(z)))];
    let made = none_left_behind(body, &to, &mut Meter::new(&mut budget, stop));
    (budget.used(), made)
}

/// The outline of the face is read once, not once for each wall: twice the sides cost twice as much, short of
/// the other end and past it.
#[test]
fn the_search_round_a_face_grows_as_its_sides_do() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    for z in [4.0, -3.0] {
        let used = [16, 32, 64].map(|n| {
            let part = many_sided(n, &mut own.cx(&doc));
            let (used, made) = search(&part, z, u64::MAX, &Stop::new());
            made.unwrap();
            used
        });
        assert!(used[1] <= 2 * used[0] && used[2] <= 2 * used[1], "{used:?}");
        assert!(used[2] <= 64 * 40, "{used:?}");
    }
}

/// Every unit of the search is one it can run out on: a grant too short is said, wherever it ends, and
/// never read as a wall that is not passed. One of the walls ends on a spline.
#[test]
fn a_search_cut_short_is_not_a_miss() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let at = |x: f64, y: f64| Point2::new(x, y);
    let wave = Segment::Cubic {
        start: at(0.0, 0.0),
        c1: at(7.0, 9.0),
        c2: at(13.0, -9.0),
        end: at(20.0, 0.0),
    };
    let sides = vec![
        wave,
        Segment::line(at(20.0, 0.0), at(20.0, 30.0)),
        Segment::line(at(20.0, 30.0), at(0.0, 30.0)),
        Segment::line(at(0.0, 30.0), at(0.0, 0.0)),
    ];
    let (body, _) = drawn(sides, &mut own.cx(&doc));
    // The back, moved in past the wave: the lid beside it ends there.
    let back = |f: &Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().y.abs() > 0.5 && p.frame().origin().y > 5.0)
    };
    let back = body.faces().find(back).unwrap();
    let Surface::Plane(p) = back.surface() else {
        unreachable!("read as a plane");
    };
    let (z, x) = (p.frame().z().as_vec(), p.frame().x().as_vec());
    let to = Plane::new(Frame::new(Point3::new(0.0, 0.2, 0.0), z, x).unwrap());
    let with = [(back.id(), Surface::Plane(to))];
    let run = |grant: u64| {
        let mut budget = Budget::new(grant);
        let stop = Stop::new();
        let made = none_left_behind(&body, &with, &mut Meter::new(&mut budget, &stop));
        (budget.used(), made)
    };
    let (all, made) = run(u64::MAX);
    made.unwrap();
    // More than its faces, edges and fins alone: the spline's pieces are paid for too.
    assert!(all > 60, "{all}");
    for grant in 0..all {
        let (_, made) = run(grant);
        assert!(
            made.as_ref()
                .is_err_and(|e| e.kind() == ErrorKind::Exhausted),
            "{grant} of {all}: {made:?}"
        );
    }
}

/// A stop that comes in the middle of a search that finds nothing ends it.
#[test]
fn a_stop_late_in_a_search_that_misses_ends_it() {
    let doc = scx_brep::Document::default();
    let part = many_sided(64, &mut PlainCx::new().cx(&doc));
    let whole = search(&part, 4.0, u64::MAX, &Stop::new()).0;
    // It may fall between two searches: then once more.
    let late = (0..1000).any(|_| {
        let stop = Stop::new();
        std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(std::time::Duration::from_micros(300));
                stop.set();
            });
            loop {
                let (used, made) = search(&part, 4.0, u64::MAX, &stop);
                if let Err(e) = made {
                    assert_eq!(e.kind(), ErrorKind::Cancelled);
                    return used > 0 && used < whole;
                }
                assert_eq!(used, whole);
            }
        })
    });
    assert!(late);
}

/// An edge starts between the two planes only where the bound on its lowest height says so on the far side of
/// the zone: one enclosed across that line may start on the new plane.
#[test]
fn an_edge_starts_on_the_way_only_where_that_is_proved() {
    let zone = 1e-5;
    let over = |lo: f64, hi: f64| HeightReach {
        least: Ivl::new(lo, hi),
        most: Ivl::new(3.0, 3.0),
    };
    let gone = over(2.0, 2.0);
    assert!(!starts_on_the_way(
        &[gone, over(-1.1 * zone, -0.9 * zone)],
        zone
    ));
    assert!(starts_on_the_way(
        &[gone, over(-1.2 * zone, -1.1 * zone)],
        zone
    ));
    let (doc, mut own) = (scx_brep::Document::default(), PlainCx::new());
    let (body, _) = many_sided(4, &mut own.cx(&doc));
    // An upright edge between the levels 0 and 10, from either end.
    let upright = body.edges().find(|e| {
        let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point().z);
        (a - b).abs() > 5.0
    });
    let upright = upright.unwrap().id();
    let stop = Stop::new();
    for ([from, to], up) in [([-2.0, 3.0], true), ([12.0, 7.0], false)] {
        let mut budget = Budget::unlimited();
        let planes = [&level(from), &level(to)];
        let meter = &mut Meter::new(&mut budget, &stop);
        let read = ahead(&body, upright, planes, up, meter).unwrap().unwrap();
        assert!(starts_on_the_way(&read, zone), "{read:?}");
        let on = [&level(from), &level(if up { zone } else { 10.0 - zone })];
        let read = ahead(&body, upright, on, up, meter).unwrap().unwrap();
        assert!(!starts_on_the_way(&read, zone), "{read:?}");
    }
}

/// A corner 2.2 zones off a plane is not on it wherever the plane's origin lies in it: the difference of two
/// far coordinates rounds, and what it hides is left open.
#[test]
fn a_far_origin_does_not_put_a_corner_on_a_plane() {
    let zone = 1e-5;
    let z = Vec3::new(1.0, 1.0, 0.0).normalized().unwrap().as_vec();
    let corner = Point3::new(1.0 / 32768.0, 0.0, 0.0);
    let big = f64::from(1_u32 << 20) * f64::from(1_u32 << 20);
    let near = height(corner, Point3::new(0.0, 0.0, 0.0), z);
    assert_eq!(on_level(near, zone), Some(false), "{near:?}");
    let far = height(corner, Point3::new(big, -big, 0.0), z);
    assert_ne!(on_level(far, zone), Some(true), "{far:?}");
}

/// How far one plane lies over another at the far end of a face 1e6 long, both near upright to it: the slopes
/// are about 909, and what their difference rounds by comes to more there than the step asked of it. The
/// bound holds the true height, computed by hand from the stored normals, so a gap just short of 1e-5 is not told
/// clear, either way round.
#[test]
fn a_height_over_a_long_face_holds_what_the_slope_rounds_by() {
    let (doc, mut own) = (scx_brep::Document::default(), PlainCx::new());
    let (body, top) = long(&mut own.cx(&doc));
    let step = 0.000_764_45;
    let plane = |z: f64, tilt: f64| {
        Frame::new(Point3::new(0.0, 0.0, z), Vec3::new(1.0, 0.0, tilt), Vec3::Y).unwrap()
    };
    let on = plane(0.0, 0.0011);
    for (ulps, want) in [
        (4210, -9.988_197_078_265_521e-6),
        (4209, -1.016_740_415_734_416_9e-5),
    ] {
        let past = plane(-step, f64::from_bits(0.0011_f64.to_bits() + ulps));
        let read = |pair| {
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let meter = &mut Meter::new(&mut budget, &stop);
            over_face(&body, (top, &level_frame()), pair, meter)
                .unwrap()
                .unwrap()
        };
        let (down, up) = (read([&on, &past]), read([&past, &on]));
        for (h, sign) in [(down, 1.0), (up, -1.0)] {
            assert!(h.lo <= sign * want && sign * want <= h.hi, "{ulps}: {h:?}");
        }
        // Not told clear of a step of 1e-5, and still near the truth.
        assert!(down.hi > -1e-5 && down.hi < want + 2e-6, "{down:?}");
        assert!(up.lo < 1e-5 && up.lo > -want - 2e-6, "{up:?}");
        assert!((down.lo + step).abs() < 2e-6 && (up.hi - step).abs() < 2e-6);
    }
}

/// Two planes turned from each other by a few last digits: the heights hold the true ones over all of the long
/// face, where the slope between them rounds to nothing too. Between two planes of one normal there is one height.
#[test]
fn planes_parallel_to_rounding_are_read_with_what_they_turn_by() {
    let (doc, mut own) = (scx_brep::Document::default(), PlainCx::new());
    let (body, top) = long(&mut own.cx(&doc));
    // The same direction at another length is one more normal after its rounding.
    let plane = |z: f64, tilt: f64, by: f64| {
        let n = Vec3::new(tilt * by, 0.0, by);
        Frame::new(Point3::new(0.0, 0.0, z), n, Vec3::Y).unwrap()
    };
    let read = |on: &Frame, past: &Frame| {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let meter = &mut Meter::new(&mut budget, &stop);
        over_face(&body, (top, &level_frame()), [on, past], meter)
            .unwrap()
            .unwrap()
    };
    let (mut hidden, mut turned) = (0, 0);
    for tilt in [0.3_f64, 0.7, 1.9] {
        let on = plane(0.0, tilt, 1.0);
        let n = on.z().as_vec();
        for i in 1..60_u32 {
            let ulps = u64::from(i % 3);
            let past = f64::from_bits(tilt.to_bits() + ulps);
            let past = plane(0.0, past, 1.0 + 0.1 * f64::from(i));
            let m = past.z().as_vec();
            // The two products are exact in two parts each.
            let (a, b) = (
                scx_num::eft::two_prod(n.x, m.z),
                scx_num::eft::two_prod(m.x, n.z),
            );
            let far = 1e6 * (((a.0 - b.0) + (a.1 - b.1)) / (m.z * n.z));
            turned += i32::from(far != 0.0);
            hidden += i32::from(far != 0.0 && m.x * (1.0 / m.z) == n.x * (1.0 / n.z));
            for (h, far) in [(read(&on, &past), far), (read(&past, &on), -far)] {
                assert!(h.lo <= far && far <= h.hi, "{tilt} {i}: {far:e} {h:?}");
                assert!(h.lo <= 0.0 && 0.0 <= h.hi, "{tilt} {i}: {h:?}");
                assert!(h.hi - h.lo < 1e-7, "{tilt} {i}: {h:?}");
            }
        }
    }
    let zone = 1e-5;
    let h = read(&plane(0.0, 0.0, 1.0), &plane(zone, 0.0, 1.0));
    assert!(h.hi >= zone && h.hi - h.lo < 1e-18, "{h:?}");
    assert!(hidden > 0 && turned > hidden, "{hidden} of {turned}");
}

fn level_frame() -> Frame {
    *level(0.0).frame()
}

/// The prism over [0, 1e6] x [0, 1000], from z -1000 to its top at 0.
fn long(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let at = [[0.0, 0.0], [1e6, 0.0], [1e6, 1000.0], [0.0, 1000.0]];
    let sides = (0..4)
        .map(|i| {
            let [a, b] = [at[i], at[(i + 1) % 4]];
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-1000.0), Length::from_mm(0.0));
    let body = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let top = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > -1.0);
    let top = body.faces().find(top).unwrap().id();
    (body, top)
}

/// What `read` costs. On that grant it is done; on every shorter one it runs out, and a stop set when it begins
/// or on its way ends it, each as itself.
fn all_paid<T: std::fmt::Debug>(read: impl Fn(&mut Meter<'_>) -> Result<T, LocalError>) -> u64 {
    let run = |grant: u64, stop_after: Option<u64>| {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let mut meter = Meter::new(&mut budget, &stop);
        meter.stop_after = stop_after;
        let kind = read(&mut meter).map(drop).map_err(|e| e.kind());
        (kind, budget.used())
    };
    let (made, all) = run(u64::MAX, None);
    assert_eq!(made, Ok(()));
    assert_eq!(run(all, None), (Ok(()), all));
    for grant in (0..all).step_by(1 + all as usize / 40).chain([all - 1]) {
        assert_eq!(
            run(grant, None).0,
            Err(ErrorKind::Exhausted),
            "{grant} of {all}"
        );
    }
    for after in [0, all / 3, all / 2] {
        let (made, used) = run(u64::MAX, Some(after));
        assert_eq!(made, Err(ErrorKind::Cancelled), "{after} of {all}");
        assert!(after <= used && used < all, "{after}: {used} of {all}");
    }
    all
}

/// A plate 10 high with `n` three-sided holes through it, and its top.
fn drilled(n: u32, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let ring = |at: &[[f64; 2]]| {
        let at: Vec<Point2> = at.iter().map(|q| Point2::new(q[0], q[1])).collect();
        (0..at.len())
            .map(|i| Segment::line(at[i], at[(i + 1) % at.len()]))
            .collect::<Vec<_>>()
    };
    let long = 3.0 * f64::from(n) + 1.0;
    let holes = (0..n)
        .map(|i| {
            let x = 3.0 * f64::from(i) + 1.0;
            ring(&[[x, 1.0], [x, 3.0], [x + 2.0, 1.0]])
        })
        .collect();
    let outline = ring(&[[0.0, 0.0], [long, 0.0], [long, 4.0], [0.0, 4.0]]);
    let region = Region::new(outline, holes, cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let body = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.0))
        .unwrap()
        .id();
    (body, top)
}

/// The walls round a top and their feet are read on the caller's grant, and what is read of the top is read
/// once, however many of its walls are gone: four times the sides, or the holes, cost four times as much.
#[test]
fn the_walls_and_feet_round_a_top_are_paid_for_and_read_once() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    for (holes, z) in [(false, 4.0), (false, -3.0), (true, 4.0), (true, -3.0)] {
        let costs = [16, 64].map(|n| {
            let cx = &mut own.cx(&doc);
            let (body, top) = if holes {
                drilled(n, cx)
            } else {
                many_sided(n, cx)
            };
            let (to, under) = (Surface::Plane(level(z)), z < 0.0);
            let with = [(top, to.clone())];
            let moves = BTreeMap::from([(top, (&to, false))]);
            let gone: Vec<FaceId> = beside(&body, top).into_iter().collect();

            let mut free = Budget::unlimited();
            let (stop, plenty) = (Stop::new(), &mut free);
            let mut free = Meter::new(plenty, &stop);
            assert_eq!(beside_paid(&body, top, &mut free), Ok(beside(&body, top)));
            assert_eq!(any_used_up(&body, &gone, &moves, &mut free), Ok(false));
            let past = past_the_plate(&body, &body, &with, &mut free);
            assert_eq!(past, Ok(under.then_some(top)));
            let cuts = cuts_inside_feet(&body, &body, &with, &mut free).unwrap();
            // The body itself is no cut, though the plane passes every foot.
            assert_eq!(cuts, BTreeSet::new());
            [
                all_paid(|m| beside_paid(&body, top, m)),
                all_paid(|m| any_used_up(&body, &gone, &moves, m)),
                all_paid(|m| past_the_plate(&body, &body, &with, m)),
                all_paid(|m| cuts_inside_feet(&body, &body, &with, m)),
            ]
        });
        for (few, many) in costs[0].iter().zip(costs[1]) {
            assert!(*few >= 16 && many <= 4 * few, "{holes} {z}: {costs:?}");
        }
    }
}

/// The use of `b` that starts beside the origin and runs along x.
fn way(b: &Brep) -> Use<'_> {
    let near = |u: &Use<'_>| u.start().point().distance(Point3::ORIGIN) < 0.1;
    (b.faces().flat_map(Face::uses))
        .find(|u| near(u) && u.end().point().x > 1.0)
        .unwrap()
}

/// Straight edges stand for one only where each stays within the tolerance of it: beside it across both ways
/// together, and not past its end.
#[test]
fn an_edge_past_the_end_of_another_is_not_in_its_place() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let bar = |y: f64, z: f64, long: f64, own: &mut PlainCx| {
        let frame = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
        let [long, one] = [long, 1.0].map(Length::from_mm);
        scx_make::block(&frame, [long, one, one], &mut own.cx(&doc))
            .unwrap()
            .body
    };
    let old = bar(0.0, 0.0, 10.0, &mut own);
    let tol = 1e-5;
    for ([y, z, past], is) in [
        ([0.0, 0.0, 0.0], true),
        ([6e-6, 6e-6, 0.0], true),
        ([8e-6, 8e-6, 0.0], false),
        ([0.0, 0.0, 9e-6], true),
        ([0.0, 0.0, 2e-5], false),
        ([6e-6, 6e-6, 8e-6], false),
    ] {
        let new = bar(y, z, 10.0 + past, &mut own);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let meter = &mut Meter::new(&mut budget, &stop);
        let read = runs_as(way(&old), way(&new), &mut std::iter::empty(), tol, meter);
        assert_eq!(read, Ok(is), "{y} {z} {past}");
    }
}

/// A round knob on the wall of a block, its foot cut by the plane: the loop is an inner one, as the proof says the foot
/// is a crease. The proof is paid for by the budget handed in, and where that is too short it ran out: the foot was
/// taken for a rail, which drops the loop, and the work was not counted.
#[test]
fn a_foot_not_proved_for_want_of_work_is_no_rail() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let mm = Length::from_mm;
    let wall = scx_make::block(&Frame::WORLD, [mm(40.0); 3], cx).unwrap();
    let out = Frame::new(Point3::new(39.0, 20.0, 20.0), Vec3::X, Vec3::Y).unwrap();
    let knob = scx_make::cylinder(&out, mm(5.0), mm(10.0), cx).unwrap();
    let body = scx_boolean::boolean(&wall.body, &knob.body, BooleanOp::Union, cx)
        .unwrap()
        .body;
    let pierced = body.faces().find(|f| f.loops().count() == 2).unwrap().id();
    let at = level(20.0);
    let mut budget = Budget::unlimited();
    let feet = inner_edges(&body, pierced, &at, &mut budget, cx).unwrap();
    assert!(!feet.is_empty());
    let work = budget.used();
    assert!(work > 0);
    for limit in 0..work {
        let mut short = Budget::new(limit);
        let e = inner_edges(&body, pierced, &at, &mut short, cx).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}");
        assert!(short.used() > limit, "{limit}");
    }
    let enough = &mut Budget::new(work);
    assert_eq!(inner_edges(&body, pierced, &at, enough, cx).unwrap(), feet);
}

/// Which faces stand about the resolution off a moved face's new plane, and what the history joined with it, is read
/// on the caller's grant: four times the sides cost no more than four times as much. Two faces joined a step apart are
/// refused, and so is a Boolean's own failure beside such a step; a little nearer they are one.
#[test]
fn a_step_beside_a_moved_face_is_paid_for_and_not_joined_unsaid() {
    let doc = scx_brep::Document::default();
    let zone = doc.resolution().zone().mm();
    let mut own = PlainCx::new();
    let costs = [16, 64].map(|n| {
        let cx = &mut own.cx(&doc);
        let (body, top) = many_sided(n, cx);
        let under = (body.faces())
            .find(|f| f.id() != top && f.uses().all(|u| u.start().point().z < 5.0))
            .unwrap()
            .id();
        let way = body.bounding_box().unwrap();
        // The top comes down to `z` over the underside.
        let near =
            |z: f64, m: &mut Meter<'_>| Steps::near(&body, [(top, &level(z), way)].into_iter(), m);
        let mut changes = scx_brep::Changes::default();
        changes.faces.merged.push(scx_brep::Merge {
            survivor: under,
            absorbed: vec![top],
            taken: vec![],
        });
        let joined: Done<scx_boolean::NoItems> =
            Done::new(body.clone(), changes, scx_brep::op::Report::empty(0));
        let (stop, mut free) = (Stop::new(), Budget::unlimited());
        let mut free = Meter::new(&mut free, &stop);
        let lost = Err(LocalError::from(MoveRefusal::StepLost {
            face: top,
            beside: under,
        }));
        for (z, want) in [
            (zone, &lost),
            (-zone, &lost),
            (0.999 * zone, &Ok(())),
            (0.0, &Ok(())),
        ] {
            let steps = near(z, &mut free).unwrap();
            let with = [(top, Surface::Plane(level(z)))];
            assert_eq!(&steps.kept(&body, &joined, &with, &mut free), want, "{z}");
        }
        let steps = near(zone, &mut Meter::new(&mut Budget::unlimited(), &stop)).unwrap();
        let with = [(top, Surface::Plane(level(zone)))];
        [
            all_paid(|m| near(zone, m).map(drop)),
            all_paid(|m| match steps.kept(&body, &joined, &with, m) {
                Err(e) if Err(e.clone()) == lost => Ok(()),
                other => other,
            }),
        ]
    });
    for (few, many) in costs[0].iter().zip(costs[1]) {
        assert!(*few >= 16 && many <= 4 * few, "{costs:?}");
    }
}

/// A failure of the Boolean is named as a lost step only where it is at a face of that step, and of the body.
#[test]
fn another_failure_beside_a_step_keeps_its_name() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let (body, top) = many_sided(8, &mut own.cx(&doc));
    let under = (body.faces())
        .find(|f| f.id() != top && f.uses().all(|u| u.start().point().z < 5.0))
        .unwrap()
        .id();
    let way = body.bounding_box().unwrap();
    let (stop, mut free) = (Stop::new(), Budget::unlimited());
    let at = level(doc.resolution().zone().mm());
    let moved = [(top, &at, way)].into_iter();
    let steps = Steps::near(&body, moved, &mut Meter::new(&mut free, &stop)).unwrap();
    let fails = |operand: u32, face| {
        LocalError::Boolean(BooleanError::Defect(scx_boolean::BooleanDefect::Loops {
            operand: scx_brep::Operand::from_raw(operand),
            face,
            cause: "pcurve_off_surface",
        }))
    };
    let lost = LocalError::from(MoveRefusal::StepLost {
        face: top,
        beside: under,
    });
    assert_eq!(steps.named(fails(0, under)), lost);
    for (operand, face) in [(1, under), (0, top)] {
        let e = fails(operand, face);
        assert_eq!(steps.named(e.clone()), e);
    }
}
