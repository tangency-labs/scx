// Written for solidcorex. Apache-2.0.
//! What the reading of a passed corner spends, and what is left of it where its grant ends early.
use super::*;
use crate::{Motion, move_faces};
use core::sync::atomic::{AtomicUsize, Ordering};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_make::{Span, extrude_joined};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The upright prism with `n` sides round `(x, y)`, from z `lo` to `hi`.
fn prism(n: usize, [x, y]: [f64; 2], r: f64, lo: f64, hi: f64, cx: &mut Cx<'_>) -> Brep {
    let ring = |z: f64| {
        (0..n).map(move |i| {
            let (sin, cos) = scx_num::fmath::sin_cos(core::f64::consts::TAU * i as f64 / n as f64);
            Point3::new(x + r * cos, y + r * sin, z)
        })
    };
    let corners: Vec<Point3> = ring(lo).chain(ring(hi)).collect();
    let mut rings = vec![(0..n).rev().collect(), (n..2 * n).collect::<Vec<_>>()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    scx_make::polyhedron(&corners, &rings, cx).unwrap().body
}

fn between(a: [f64; 3], b: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(a[0], a[1], a[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [b[0] - a[0], b[1] - a[1], b[2] - a[2]].map(Length::from_mm);
    scx_make::block(&at, size, cx).unwrap().body
}

fn facing(body: &Brep, n: Vec3, z: f64) -> FaceId {
    let n = n * (1. / n.length());
    let on = |f: &Face<'_>| {
        f.outward_flat()
            .is_some_and(|(_, m)| (m - n).length() < 1e-9)
            && f.uses().any(|u| (u.start().point().z - z).abs() < 1e-9)
    };
    body.faces().find(on).unwrap().id()
}

fn spent(e: &LocalError) -> bool {
    e.kind() == ErrorKind::Exhausted
}

/// A slope `z = 1.5 y - 11` in half of a plate, raised by 8 past the plate's top, which is said; and then a
/// post of 200 sides on the plate, asked for after it. Wherever the grant ends, a lip that was found stays said,
/// and the face not read to the end is named. A set stop is passed on.
#[test]
fn a_known_lip_outlives_a_costly_pick() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let corner = |x: f64, y: f64| Point3::new(x, y, 1.5 * y - 11.);
        // The stock over the slope: a prism along x with its section in y and z.
        let section = [
            corner(0., -10.),
            corner(0., 26.),
            Point3::new(0., -10., 60.),
        ];
        let far = section.map(|p| p + Vec3::X * 30.);
        let corners: Vec<Point3> = section.into_iter().chain(far).collect();
        let rings = [
            vec![2, 1, 0],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ];
        let off = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        let body = boolean(&plate, &off, BooleanOp::Subtract, cx).unwrap().body;
        let post = prism(200, [-10., 0.], 5., 20., 25., cx);
        let body = boolean(&body, &post, BooleanOp::Union, cx).unwrap().body;
        let slope = facing(&body, Vec3::new(0., -1.5, 1.), 19.);
        let (top, end) = (facing(&body, Vec3::Z, 20.), facing(&body, Vec3::Z, 25.));
        let up = Goes::By(Vec3::Z * 8.);
        let made = move_faces(&body, &[slope], Motion::Translate(Vec3::Z * 8.), cx).unwrap();
        let asks = [(slope, up), (end, Goes::By(-Vec3::Z))];
        let said = |grant: u64| {
            let mut bare = made.clone();
            bare.report.warnings.clear();
            let done = say_within(bare, &body, &asks, grant, cx.stop).unwrap();
            let mut lip = false;
            let mut unread = None;
            for w in done.report.warnings {
                match w.kind {
                    WarningKind::EndRunsOn { beside } => {
                        assert_eq!((w.entity, beside), (Entity::Face(slope), top));
                        lip = true;
                    }
                    WarningKind::EndRunsOnUnread => unread = Some(w.entity),
                    k => panic!("{k:?}"),
                }
            }
            (lip, unread)
        };
        let mut seen = BTreeSet::new();
        for grant in (0..600).chain((600..GRANT).step_by(100)) {
            let (lip, unread) = said(grant);
            assert!(lip || unread == Some(Entity::Face(slope)), "{grant}");
            seen.insert((lip, unread));
        }
        // The grant ended before the lip, after it in the same face, in the other face, and nowhere.
        assert_eq!(
            seen,
            BTreeSet::from([
                (false, Some(Entity::Face(slope))),
                (true, Some(Entity::Face(slope))),
                (true, Some(Entity::Face(end))),
                (true, None)
            ])
        );
        let stop = Stop::new();
        stop.set();
        let stopped = say_within(made.clone(), &body, &asks, GRANT, &stop);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
    });
}

/// The route's reading of a prism of 1,000 sides: its end pushed in, and every side pushed in, each a miss. It
/// goes with the corners, not with their square, and is paid for as it goes: a grant one short is
/// refused, and a stop is passed on. An end of a block costs the same for each corner.
#[test]
fn a_miss_on_a_large_face_is_paid_for_by_its_corners() {
    with_cx(|cx| {
        let block = between([0.; 3], [20.; 3], cx);
        let top = [(facing(&block, Vec3::Z, 20.), Goes::Out(-1.))];
        let (mut four, stop) = (Budget::unlimited(), Stop::new());
        assert!(!only_a_lip(&block, &top, &mut Meter::new(&mut four, &stop)).unwrap());
        assert!(four.used() < 4 * 45, "{}", four.used());
        let n = 1000;
        let body = prism(n, [0., 0.], 50., 0., 20., cx);
        let end = [(facing(&body, Vec3::Z, 20.), Goes::Out(-1.))];
        let flat = |f: &Face<'_>| f.outward_flat().unwrap().1.z.abs() > 0.5;
        let sides: Vec<_> = body
            .faces()
            .filter(|f| !flat(f))
            .map(|f| (f.id(), Goes::Out(-1.)))
            .collect();
        assert_eq!(sides.len(), n);
        for (asks, each) in [(&end[..], 45), (&sides[..], 60)] {
            let mut all = Budget::unlimited();
            let stop = Stop::new();
            assert!(!only_a_lip(&body, asks, &mut Meter::new(&mut all, &stop)).unwrap());
            assert!(all.used() < each * n as u64, "{}", all.used());
            for grant in [0, 1, all.used() / 2, all.used() - 1] {
                let mut short = Budget::new(grant);
                let e = only_a_lip(&body, asks, &mut Meter::new(&mut short, &stop)).unwrap_err();
                assert!(spent(&e) && short.used() <= grant + 1000, "{e:?}");
            }
            stop.set();
            let e = only_a_lip(&body, asks, &mut Meter::new(&mut all, &stop)).unwrap_err();
            assert!(matches!(e, LocalError::Stopped));
        }
    });
}

/// Three faces behind the corners of one held face, each level with the next and the first not with the last. The end
/// goes on up from the first and the second, and comes down to the last: that one lies wide for the second alone,
/// whichever of the three is known first.
#[test]
fn faces_level_with_a_third_are_not_taken_for_level() {
    let zone = 1e-5;
    let offs = [0.0, 0.75 * zone, 1.5 * zone];
    let comes = [(0.0, true), (2.0, true), (3.0, false)].map(|(at, up)| Contact { at, up });
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        // The face `k` goes by the name `order[k]`, and names are met in their order.
        let mut known: BTreeMap<usize, Reached> = BTreeMap::new();
        let mut off = [0.0_f64; 3];
        for ((name, c), o) in order.into_iter().zip(comes).zip(offs) {
            known.entry(name).or_default().note(c);
            off[name] = o;
        }
        let level = |a: usize, b: usize| Ok((off[a] - off[b]).abs() <= zone);
        let wide = [0, 1, 2].map(|k| lies_wide(order[k], comes[k], &known, zone, level).unwrap());
        assert_eq!(wide, [false, true, true], "{order:?}");
    }
}

/// The plate with a slope that is raised over its top, which is a lip to be said; a post of 600 sides on it; and
/// apart from it a block with a slope in one quarter, raised by 60 past the flat beside it with nothing left of
/// its walls: a second stop (row PF11267). It is refused on the operation's own budget, wherever the costly
/// post stands among the faces asked for; the warning's grant does not get past the post.
#[test]
fn a_second_stop_is_refused_on_the_operations_budget() {
    with_cx(|cx| {
        let of = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| boolean(a, b, op, cx).unwrap().body;
        // The stock over z = 1.5 y - 11 for x > 0.
        let prism_of = |near: &[Point3], far: &[Point3], cx: &mut Cx<'_>| {
            let n = near.len();
            let corners: Vec<Point3> = near.iter().chain(far).copied().collect();
            let mut rings = vec![(0..n).rev().collect(), (n..2 * n).collect::<Vec<_>>()];
            rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
            scx_make::polyhedron(&corners, &rings, cx).unwrap().body
        };
        let over =
            |x: f64| [[-10., -26.], [26., 28.], [-10., 60.]].map(|p| Point3::new(x, p[0], p[1]));
        let slope = prism_of(&over(0.), &over(30.), cx);
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let body = of(&plate, &slope, BooleanOp::Subtract, cx);
        let post = prism(600, [-10., 0.], 5., 20., 25., cx);
        let body = of(&body, &post, BooleanOp::Union, cx);
        // Its quarter over z = -1.5 x + 1.4 y - 9.
        let corners = [[0., 0.], [30., 0.], [30., 30.], [0., 30.]];
        let low = corners.map(|[x, y]| Point3::new(100. + x, y, -1.5 * x + 1.4 * y - 9.));
        let high = corners.map(|[x, y]| Point3::new(100. + x, y, 90.));
        let quarter = prism_of(&low, &high, cx);
        let block = between([80., -20., 0.], [120., 20., 20.], cx);
        let block = of(&block, &quarter, BooleanOp::Subtract, cx);
        let body = of(&body, &block, BooleanOp::Union, cx);
        let bad = facing(&body, Vec3::new(1.5, -1.4, 1.), 19.);
        let slope = facing(&body, Vec3::new(0., -1.5, 1.), 19.);
        let post = facing(&body, Vec3::Z, 25.);
        let goes = [
            (slope, Vec3::Z * 8.),
            (post, Vec3::ZERO - Vec3::Z),
            (bad, Vec3::Z * 60.),
        ];
        let step = |b: &Brep, i: usize, cx: &mut Cx<'_>| {
            crate::move_faces_unread(b, &[goes[i].0], Motion::Translate(goes[i].1), cx).unwrap()
        };
        let one = step(&body, 0, cx);
        let two = step(&one.body, 2, cx);
        let made = one.then(two);
        let (stop, doc) = (Stop::new(), cx.doc);
        // The entry looks for a notched bevel as well.
        let cuts = |asks: &[(FaceId, Goes)], m: &mut Meter<'_>| {
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let cx = &mut Cx::new(doc, &settings, &mut scratch, m.stop, &NoTrace);
            crate::notched_bevel::plain_cuts(&body, asks, m.budget, cx)
        };
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let asks = order.map(|i: usize| (goes[i].0, Goes::By(goes[i].1)));
            let read = |budget: &mut Budget, stop: &Stop| {
                refuse_spent(
                    &made,
                    &body,
                    &asks,
                    (Proofs::Prove, &mut |m| cuts(&asks, m)),
                    &mut Meter::new(budget, stop),
                )
            };
            let refused = |e: LocalError| match e {
                LocalError::Refused(crate::LocalRefusal::Move(MoveRefusal::PassesEnd {
                    faces,
                })) => {
                    assert_eq!(faces.first(), Some(&bad), "{order:?}");
                }
                e => panic!("{order:?}: {e:?}"),
            };
            let mut all = Budget::unlimited();
            refused(read(&mut all, &stop).unwrap_err());
            let work = all.used();
            // The warning's grant, where the post is asked for before the bad end, ends in the post.
            let warned = say_within(made.clone(), &body, &asks, GRANT, &stop).unwrap();
            let unread = |f: FaceId| {
                let at = |w: &&Warning| w.kind == WarningKind::EndRunsOnUnread;
                warned
                    .report
                    .warnings
                    .iter()
                    .filter(at)
                    .any(|w| w.entity == Entity::Face(f))
            };
            assert!(unread(post), "{order:?}");
            for grant in [0, 1, 100, 1000, GRANT] {
                assert!(say_within(made.clone(), &body, &asks, grant, &stop).is_ok());
            }
            for short in [0, 1, work / 2, work - 1] {
                assert!(
                    spent(&read(&mut Budget::new(short), &stop).unwrap_err()),
                    "{short}"
                );
            }
            refused(read(&mut Budget::new(work), &stop).unwrap_err());
            let set = Stop::new();
            set.set();
            let stopped = read(&mut Budget::unlimited(), &set);
            assert!(matches!(stopped, Err(LocalError::Stopped)));
            // At the entry it is what the work of the operation leaves of the settings' budget.
            for (left, ends) in [(work, false), (work - 1, true)] {
                let settings = Settings::new().with_budget(made.report.work + left);
                let mut scratch = Scratch::new();
                let cx = &mut Cx::new(cx.doc, &settings, &mut scratch, &stop, &NoTrace);
                let e = say_runs_on(made.clone(), &body, &asks, cx).unwrap_err();
                if ends {
                    assert!(spent(&e), "{e:?}");
                } else {
                    refused(e);
                }
                assert_eq!(cx.scratch.charged(), work);
            }
        }
        // Without the bad end the lip is said, and the refusal's reading is in the work reported.
        let asks = [(slope, Goes::By(goes[0].1))];
        let mut all = Budget::unlimited();
        refuse_spent(
            &made,
            &body,
            &asks,
            (Proofs::Prove, &mut |m| cuts(&asks, m)),
            &mut Meter::new(&mut all, &stop),
        )
        .unwrap();
        let done = say_runs_on(made.clone(), &body, &asks, cx).unwrap();
        assert_eq!(done.report.work, made.report.work + all.used());
        let lip = |w: &Warning| matches!(w.kind, WarningKind::EndRunsOn { .. });
        assert!(done.report.warnings.iter().any(lip));
    });
}

/// Each pair of ways is paid for and polls the stop, a long miss in one way too.
#[test]
fn ways_are_compared_on_the_budget() {
    let (a, mut b) = (vec![Vec3::Z; 300], vec![Vec3::Z; 300]);
    let stop = Stop::new();
    let ask = |b: &[Vec3], grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let told = two_ways(&a, b, &mut Meter::new(&mut budget, stop));
        (told, budget.used())
    };
    assert!(matches!(ask(&b, 90_000, &stop), (Ok(false), 90_000)));
    let (told, used) = ask(&b, 500, &stop);
    assert!(spent(&told.unwrap_err()) && used == 501);
    b[299] = Vec3::X;
    assert!(matches!(ask(&b, 90_000, &stop), (Ok(true), 300)));
    b[299] = Vec3::ZERO - Vec3::Z;
    assert!(matches!(ask(&b, 90_000, &stop), (Ok(true), 300)));
    stop.set();
    assert!(matches!(
        ask(&b, 90_000, &stop),
        (Err(LocalError::Stopped), 0)
    ));
}

/// Half a disc of 400 cubics, one curve, whose flat top is a net of four poles that ends 1e-7 short of the rim at x = 1:
/// that place comes late on the curve, so whether the top runs on past its net is told only by nearly all of the
/// rim. The cut side is moved out, and the reading for a second stop asks for the top, a wall beside it. It pays for
/// the rim's stored numbers as it reads them: a grant that ends in them is spent, a stop is a stop, and neither
/// is taken for a top that is not flat.
#[test]
fn a_dense_rim_of_a_flat_net_is_paid_for_as_it_is_read() {
    with_cx(|cx| {
        let n = 400;
        let turn = core::f64::consts::TAU / n as f64;
        let reach = 4.0 / 3.0 * scx_num::fmath::tan(turn / 4.0);
        let at = |k: usize, along: f64| {
            let (s, c) = scx_num::fmath::sin_cos((k % n) as f64 * turn);
            Point2::new(c - s * along, s + c * along)
        };
        let piece = |k| Segment::cubic(at(k, 0.0), at(k, reach), at(k + 1, -reach), at(k + 1, 0.0));
        let rim = (20..20 + n).map(piece).collect();
        let drawn = Region::new(rim, vec![], cx.doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let disc = extrude_joined(&drawn, &[vec![true; n]], &Frame::WORLD, span, cx).unwrap();
        let off = between([-2., 0.5, -1.], [2., 2., 2.], cx);
        let half = boolean(&disc.body, &off, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let top = facing(&half, Vec3::Z, 1.);
        let (low, end) = (-2.0, 1.0 - 1e-7);
        let poles = [[low, low], [low, 2.0], [end, low], [end, 2.0]].map(|[x, y]| [x, y, 1.0]);
        let knots = |a, b| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let net = Net::new(2, 2, poles.to_vec()).unwrap();
        let net = NurbsSurface::new(knots(low, end), knots(low, 2.0), net, None).unwrap();
        let mut draft = half.edit();
        draft.face_mut(top).unwrap().surface = net.into();
        let (body, _) = draft.finish(cx.doc).unwrap();

        // The read alone, ended by its caller at each of its charges.
        let face = body.face(top).unwrap();
        let count = || {
            let mut paid = vec![];
            let Ok(flat) = face.outward_flat_by(|n| {
                paid.push(n);
                Ok::<_, core::convert::Infallible>(())
            });
            (paid, flat.unwrap())
        };
        // A support proof can leave the boundary unread. Stop on the first
        // enclosure, after the stored uses, without filling a cold cache.
        let warm = face.uv_box_is_read();
        let uses = face.uses().count();
        let mut calls = 0;
        let interrupted = face.outward_flat_by(|_| {
            calls += 1;
            if calls > uses { Err(()) } else { Ok(()) }
        });
        assert_eq!(interrupted.err(), Some(()));
        assert_eq!(face.uv_box_is_read(), warm);

        let (first, answer) = count();
        let (_, normal, past) = answer;
        assert!((normal - Vec3::Z).length() < 1e-9 && past > 0.0);
        assert!(first.iter().all(|&n| n < 2_000), "{first:?}");
        assert!(face.uv_box_is_read());

        // Face::uv_box_by charges each enclosure on a cold read and the
        // same work in one call on reuse. Only that block may coalesce.
        let (paid, repeated) = count();
        assert_eq!(repeated, answer);
        let mut box_work = Vec::new();
        let Ok(_) = face.uv_box_by(|n| {
            box_work.push(n);
            Ok::<_, core::convert::Infallible>(())
        });
        let (before, after) = paid.split_at(uses);
        let (whole, tail) = after.split_first().unwrap();
        assert_eq!(box_work, [*whole]);
        let (start, rest) = first.split_at(uses);
        let (parts, end) = rest.split_at(rest.len() - tail.len());
        assert_eq!(start, before);
        assert_eq!(parts.iter().sum::<u64>(), *whole);
        assert_eq!(end, tail);
        if warm {
            assert_eq!(first, paid);
        }
        assert!(paid.iter().all(|&n| n < 2_000), "{paid:?}");
        assert_eq!(count().0, paid);
        let rim: u64 = paid.iter().sum();
        assert!(rim > 1_000, "{rim}");
        for k in 0..paid.len() {
            let mut asked = 0;
            let halted = face.outward_flat_by(|_| {
                asked += 1;
                if asked > k { Err(k) } else { Ok(()) }
            });
            assert_eq!(halted.err(), Some(k));
        }

        let side = facing(&body, Vec3::Y, 1.);
        let by = Vec3::Y * 0.01;
        let made = crate::move_faces_unread(&body, &[side], Motion::Translate(by), cx).unwrap();
        let asks = [(side, Goes::By(by))];
        let stop = Stop::new();
        let read = |budget: &mut Budget, stop: &Stop| {
            refuse_spent(
                &made,
                &body,
                &asks,
                (Proofs::Prove, &mut |_| Ok(BTreeSet::new())),
                &mut Meter::new(budget, stop),
            )
        };
        let mut all = Budget::unlimited();
        read(&mut all, &stop).unwrap();
        let work = all.used();
        assert!(work > rim, "{work}");
        for grant in (0..work).step_by(37).chain([work - 1]) {
            let e = read(&mut Budget::new(grant), &stop).unwrap_err();
            assert!(spent(&e), "{grant}: {e:?}");
        }
        read(&mut Budget::new(work), &stop).unwrap();
        stop.set();
        let stopped = read(&mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
        let done = say_runs_on(made.clone(), &body, &asks, cx).unwrap();
        assert_eq!(done.report.work, made.report.work + work);
    });
}

/// The wall of a rod cut in two along its length is one face to the reading of what an end has gone round, from either
/// half. The top is another.
#[test]
fn a_cylinder_in_two_pieces_is_one_face() {
    with_cx(|cx| {
        let at = |z: Vec3| Frame::new(Point3::new(0., 0., 0.), z, Vec3::X).unwrap();
        let [r, h] = [5., 10.].map(Length::from_mm);
        let rod = scx_make::cylinder(&at(Vec3::Z), r, h, cx).unwrap().body;
        let round = |b: &Brep| -> Vec<FaceId> {
            let on = |f: &Face<'_>| matches!(f.surface(), scx_surface::Surface::Cylinder(_));
            b.faces().filter(on).map(Face::id).collect()
        };
        let cut: scx_surface::Surface = scx_surface::Plane::new(at(Vec3::Y)).into();
        let tools = [scx_boolean::Tool::Surface(&cut)];
        let body = scx_boolean::split_faces(&rod, &round(&rod), &tools, cx);
        let body = body.unwrap().body;
        let walls: BTreeSet<FaceId> = round(&body).into_iter().collect();
        assert_eq!(walls.len(), 2);

        let top = facing(&body, Vec3::Z, 10.);
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let meter = &mut Meter::new(&mut budget, &stop);
        let goes = Goes::By(Vec3::Z);
        let mut end = End::of(&body, top, &goes, meter).unwrap().unwrap();
        for &wall in &walls {
            assert_eq!(end.pieces(wall, meter).unwrap(), walls);
        }
        let bottom = facing(&body, Vec3::ZERO - Vec3::Z, 0.);
        assert_eq!(end.pieces(bottom, meter).unwrap(), BTreeSet::from([bottom]));
    });
}

/// The stretches of an edge that stand beside the holes of a plate, 40 by 40 with its top at 20: one post of `n` sides and
/// radius 5 stands in the middle, or a round one.
fn beside(
    body: &Brep,
    curve: &scx_curve::Curve,
    over: [f64; 2],
    meter: &mut Meter<'_>,
) -> Result<Vec<([f64; 2], bool)>, LocalError> {
    let top = body.face(facing(body, Vec3::Z, 20.)).unwrap();
    let holes = over_holes::Holes::of(body, top, meter)?;
    let foot = |p: Point3| Point3::new(p.x, p.y, 20.);
    holes.beside(curve, over, Vec3::Z, foot, 1e-5, meter)
}

fn line(a: [f64; 3], way: Vec3) -> scx_curve::Curve {
    scx_curve::Line::new(Point3::new(a[0], a[1], a[2]), way)
        .unwrap()
        .into()
}

/// Only the stretch over a hole or on its rim is not beside the end: a long edge that crosses a small hole keeps both its
/// ends, whether or not it is cut there; a post's own edges are over the hole whole, and an edge that stands
/// clear of it is not touched.
#[test]
fn only_the_stretch_over_a_hole_is_exempt() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let square = between([-2., -2., 20.], [2., 2., 25.], cx);
        let square = boolean(&plate, &square, BooleanOp::Union, cx).unwrap().body;
        let at = Frame::new(Point3::new(0., 0., 20.), Vec3::Z, Vec3::X).unwrap();
        let round = scx_make::cylinder(&at, Length::from_mm(2.), Length::from_mm(5.), cx).unwrap();
        let round = boolean(&plate, &round.body, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let meter = &mut Meter::new(&mut budget, &stop);
        let near = |a: &[([f64; 2], bool)], b: &[[f64; 2]]| {
            let same = |x: f64, y: f64| (x - y).abs() < 1e-3;
            a.len() == b.len()
                && (a.iter().zip(b))
                    .all(|(&([a, b], doubt), &[c, d])| !doubt && same(a, c) && same(b, d))
        };
        for body in [&square, &round] {
            let across = line([0., 0., 24.], Vec3::X);
            for over in [
                [-15_f64, 15.],
                [-15., 2.],
                [-2., 15.],
                [-15., 0.3],
                [-1., 1.],
            ] {
                let want: Vec<[f64; 2]> = [[over[0], over[1].min(-2.)], [over[0].max(2.), over[1]]]
                    .into_iter()
                    .filter(|x| x[1] - x[0] > 1e-9)
                    .collect();
                let told = beside(body, &across, over, meter).unwrap();
                assert!(near(&told, &want), "{over:?}: {told:?}");
            }
            // Sloped, so that it is no copy of its foot.
            let sloped = line([0., 0., 24.], Vec3::X + Vec3::Z * 0.2);
            let told = beside(body, &sloped, [-15., 15.], meter).unwrap();
            assert!(told.len() == 2 && told.iter().all(|x| !x.1), "{told:?}");
            let clear = beside(body, &line([0., 2.5, 24.], Vec3::X), [-15., 15.], meter).unwrap();
            assert_eq!(clear, [([-15., 15.], false)]);
        }
        // The posts' own edges, at their tops and down their sides.
        for body in [&square, &round] {
            let own = body
                .edges()
                .filter(|e| [e.start(), e.end()].iter().any(|v| v.point().z > 20.1));
            let mut asked = 0;
            for e in own {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let told = beside(body, curve, [interval.min(), interval.max()], meter).unwrap();
                assert!(told.is_empty(), "{told:?}");
                asked += 1;
            }
            assert!(asked > 0);
        }
        // Along the side of the square post, and on past it.
        let told = beside(&square, &line([0., 2., 24.], Vec3::X), [-15., 15.], meter).unwrap();
        assert!(near(&told, &[[-15., -2.], [2., 15.]]), "{told:?}");
    });
}

/// A circle that is nearly a round hole's rim stands on it only where it is within the resolution of it: its centre and its
/// radius count together, and where the closed edge starts says nothing. A post cut flat has no rim along the flat.
#[test]
fn a_circle_near_a_round_rim_is_exempt_only_within_the_resolution() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let at = Frame::new(Point3::new(0., 0., 20.), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let post = scx_make::cylinder(&at, mm(2.), mm(5.), cx).unwrap().body;
        let round = boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body;
        let off = between([1., -5., 10.], [5., 5., 30.], cx);
        let cut = boolean(&post, &off, BooleanOp::Subtract, cx).unwrap().body;
        let cut = boolean(&plate, &cut, BooleanOp::Union, cx).unwrap().body;
        // Its mirror image, whose rim may run the other way about its axis.
        let over = Vec3::X * 0.6 + Vec3::Y * 0.8;
        let over = scx_num::math::Affine::reflection(Point3::ORIGIN, over).unwrap();
        let mut image = cut.edit();
        image.transform(&over, cx.doc).unwrap();
        let (image, _) = image.finish(cx.doc).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let meter = &mut Meter::new(&mut budget, &stop);
        let mut kept = |body: &Brep, d: f64, r: f64, start: Vec3| {
            let at = Frame::new(Point3::new(d, 0., 24.), Vec3::Z, start).unwrap();
            let circle = scx_curve::Circle::new(at, mm(r), Sense::Forward)
                .unwrap()
                .into();
            let told = beside(body, &circle, [0., core::f64::consts::TAU], meter).unwrap();
            let long: f64 = told.iter().map(|([a, b], _)| b - a).sum();
            (told, long)
        };
        for start in [Vec3::X, Vec3::Y, Vec3::X * 0.6 - Vec3::Y * 0.8] {
            for d in [0., 4e-6] {
                assert_eq!(kept(&round, d, 2. + d, start).0, [], "{d} {start:?}");
            }
            // At the angle t from the way of the shift the circle is d (1 + cos t) outside the rim.
            for d in [9e-6, 11e-6] {
                let (told, long) = kept(&round, d, 2. + d, start);
                let want = 2. * scx_num::fmath::acos(1e-5 / d - 1.);
                assert!((long - want).abs() < 1e-2, "{d} {start:?}: {told:?}");
                assert!(told.iter().all(|x| !x.1), "{d} {start:?}: {told:?}");
            }
            // The third of the circle that stands past the flat.
            for body in [&cut, &image] {
                let (told, long) = kept(body, 0., 2., start);
                let third = core::f64::consts::TAU / 3.;
                assert!((long - third).abs() < 1e-4, "{start:?}: {told:?}");
                assert!(told.iter().all(|x| !x.1), "{start:?}: {told:?}");
            }
        }
        // A piece shorter than twice the resolution, its middle on the rim and its far end off it.
        let across = line([0., 0., 24.], Vec3::X);
        let told = beside(&round, &across, [2. + 1e-6, 2. + 18e-6], meter).unwrap();
        let [([a, b], false)] = told[..] else {
            panic!("{told:?}")
        };
        assert!((a - 2. - 1e-5).abs() < 3e-6 && b == 2. + 18e-6, "{told:?}");
    });
}

/// `body` moved by `by`, which its coordinates hold exactly where they are whole numbers.
fn carried_out(body: &Brep, by: Vec3, cx: &Cx<'_>) -> Brep {
    let mut draft = body.edit();
    let by = scx_num::math::Affine::translation(by);
    draft.transform(&by, cx.doc).unwrap();
    draft.finish(cx.doc).unwrap().0
}

/// The places that a verdict must not hang on: at home, and as far out as a double still holds the case, each way.
fn places(far: f64) -> Vec<Vec3> {
    let ways = [Vec3::X, Vec3::Y, Vec3::Z, Vec3::X + Vec3::Y];
    let out = ways.into_iter().flat_map(|w| [w * far, w * -far]);
    [Vec3::ZERO].into_iter().chain(out).collect()
}

/// [`beside`] on the top of a plate with one post, wherever it stands.
fn beside_at(
    body: &Brep,
    by: Vec3,
    curve: &scx_curve::Curve,
    over: [f64; 2],
) -> Vec<([f64; 2], bool)> {
    let up = |f: &Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.z > 0.9);
    let top = body
        .faces()
        .find(|f| up(f) && f.record().loops.len() == 2)
        .unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let meter = &mut Meter::new(&mut budget, &stop);
    let holes = over_holes::Holes::of(body, top, meter).unwrap();
    let foot = |p: Point3| Point3::new(p.x, p.y, 20. + by.z);
    holes
        .beside(curve, over, Vec3::Z, foot, 1e-5, meter)
        .unwrap()
}

/// A circle outside a round rim by more than the resolution is kept whole wherever the body stands, and one within it is
/// over the hole. Far out no coordinate of a point between holds the difference: it is taken from the rim's own centre.
#[test]
fn a_round_edge_far_out_is_told_from_the_rims_centre() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let at = Frame::new(Point3::new(0., 0., 20.), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let post = scx_make::cylinder(&at, mm(2.), mm(5.), cx).unwrap().body;
        let home = boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body;
        let power = |n: i32| (0..n.abs()).fold(1., |x, _| if n > 0 { x * 2. } else { x / 2. });
        let circle = |by: Vec3, off: Vec3, start: Vec3, r: f64| -> scx_curve::Curve {
            let at = Point3::new(0., 0., 24.) + by + off;
            let at = Frame::new(at, Vec3::Z, start).unwrap();
            scx_curve::Circle::new(at, mm(r), Sense::Forward)
                .unwrap()
                .into()
        };
        let mut wrong = Vec::new();
        for (far, e, h) in [
            (power(40), power(-12), 0.000_064),
            (power(33), power(-16), 0.000_010_3),
        ] {
            for by in places(far) {
                let body = carried_out(&home, by, cx);
                // Its middle nearest to the rim's, and all of it more than the resolution outside.
                for way in [Vec3::X, Vec3::Y, Vec3::X * -1., Vec3::Y * -1.] {
                    let told = beside_at(
                        &body,
                        by,
                        &circle(by, way * e, way, 2. + h - e),
                        [-0.01, 0.01],
                    );
                    let long: f64 = told.iter().map(|([a, b], _)| b - a).sum();
                    if (long - 0.02).abs() > 1e-12 {
                        wrong.push(format!("{by:?} {way:?} by {e}: {told:?}"));
                    }
                }
                let turn = core::f64::consts::TAU;
                for (gap, out) in [(0., false), (5e-6, false), (0.0002, true)] {
                    let round = circle(by, Vec3::ZERO, Vec3::Y, 2. + gap);
                    let told = beside_at(&body, by, &round, [0., turn]);
                    let long: f64 = told.iter().map(|([a, b], _)| b - a).sum();
                    if (long - if out { turn } else { 0. }).abs() > 1e-9 {
                        wrong.push(format!("{by:?} gap {gap}: {told:?}"));
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
    });
}

/// The same for a straight edge along the side of a square post: on it, and outside it by the least step that a double
/// has there.
#[test]
fn a_straight_edge_far_out_is_told_from_the_rims_line() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let square = between([-2., -2., 20.], [2., 2., 25.], cx);
        let home = boolean(&plate, &square, BooleanOp::Union, cx).unwrap().body;
        let far = (0..40).fold(1., |x, _| x * 2.);
        let step = 1. / 4096.;
        let mut wrong = Vec::new();
        for by in places(far) {
            let body = carried_out(&home, by, cx);
            for (side, along) in [(Vec3::X, Vec3::Y), (Vec3::Y, Vec3::X)] {
                for (gap, out) in [(0., false), (step, true)] {
                    let at = Point3::new(0., 0., 24.) + by + side * (2. + gap);
                    let told = beside_at(&body, by, &line([at.x, at.y, at.z], along), [-2., 2.]);
                    let long: f64 = told.iter().map(|([a, b], _)| b - a).sum();
                    if (long - if out { 4. } else { 0. }).abs() > 1e-9 {
                        wrong.push(format!("{by:?} {side:?} gap {gap}: {told:?}"));
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
    });
}

/// Two readings of one corner are one cut, and no length goes with them: what lies between is left to the piece beside it.
/// A stretch whose ends are near each other is not short for that.
#[test]
fn cuts_closer_than_the_resolution_are_one() {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let meter = &mut Meter::new(&mut budget, &stop);
    let straight = line([0., 0., 0.], Vec3::X);
    let mut told = |curve: &scx_curve::Curve, cuts: &[f64]| {
        gone_round::apart(curve, cuts, 1e-5, meter).unwrap()
    };
    let e = 1e-14;
    assert_eq!(
        told(&straight, &[0., e, 2., 2. + e, 5. - e, 5.]),
        [0., 2., 5.]
    );
    // Short pieces in a row are a long one together.
    let row = [0., 6e-6, 1.2e-5, 1.8e-5, 1.];
    assert_eq!(told(&straight, &row), [0., 1.2e-5, 1.]);
    assert_eq!(told(&straight, &[0., 4e-6]), [0., 4e-6]);
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let round = scx_curve::Circle::new(at, Length::from_mm(2.), Sense::Forward);
    let round = round.unwrap().into();
    let turn = core::f64::consts::TAU;
    assert_eq!(told(&round, &[0., turn - 1e-9, turn]), [0., turn]);
}

/// A curve of 4,000 spans over a square hole, out of it only near its end. Each box round a stretch of it is paid for by
/// the spans it walks, before it is made; a short grant is spent and a late stop is a stop.
#[test]
fn a_dense_curve_is_paid_for_by_its_spans() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let square = between([-2., -2., 20.], [2., 2., 25.], cx);
        let body = boolean(&plate, &square, BooleanOp::Union, cx).unwrap().body;
        let curve = |spans: usize| -> scx_curve::Curve {
            let inner = (1..spans).map(|i| i as f64 / spans as f64);
            let knots = [0.; 4].into_iter().chain(inner).chain([1.; 4]).collect();
            let n = spans + 3;
            let points = (0..n)
                .map(|i| [-1.9 + 4.4 * i as f64 / (n - 1) as f64, 0.3, 24.])
                .collect();
            let knots = KnotVector::new(3, knots).unwrap();
            scx_nurbs::NurbsCurve::new(knots, points, None)
                .unwrap()
                .into()
        };
        let top = body.face(facing(&body, Vec3::Z, 20.)).unwrap();
        let read =
            |curve: &scx_curve::Curve, meter: &mut Meter<'_>, late: Option<(usize, &Stop)>| {
                let holes = over_holes::Holes::of(&body, top, meter)?;
                let feet = AtomicUsize::new(0);
                let foot = |p: Point3| {
                    let n = 1 + feet.fetch_add(1, Ordering::Relaxed);
                    if let Some((_, stop)) = late.filter(|x| x.0 == n) {
                        stop.set();
                    }
                    Point3::new(p.x, p.y, 20.)
                };
                holes.beside(curve, [0., 1.], Vec3::Z, foot, 1e-5, meter)
            };
        let stop = Stop::new();
        let work = |spans: usize| {
            let (curve, mut all) = (curve(spans), Budget::unlimited());
            let told = read(&curve, &mut Meter::new(&mut all, &stop), None).unwrap();
            let [([a, b], false)] = told[..] else {
                panic!("{told:?}")
            };
            assert!((curve.point(a).x - 2.).abs() < 2e-5 && b == 1., "{told:?}");
            all.used()
        };
        let (few, many) = (work(4), work(4000));
        // The whole of it at least once, and each halving down to the hole's side reads half as much again.
        assert!(many > few + 4000 && many < few + 5 * 4000, "{few} {many}");
        let dense = curve(4000);
        for grant in [0, 1, many / 4, many / 2, many - 1] {
            let mut short = Budget::new(grant);
            let e = read(&dense, &mut Meter::new(&mut short, &stop), None).unwrap_err();
            assert!(spent(&e) && short.used() <= grant + 4100, "{grant}: {e:?}");
        }
        read(&dense, &mut Meter::new(&mut Budget::new(many), &stop), None).unwrap();
        for after in [1, 5, 20] {
            let (late, mut all) = (Stop::new(), Budget::unlimited());
            let meter = &mut Meter::new(&mut all, &late);
            let e = read(&dense, meter, Some((after, &late))).unwrap_err();
            assert!(matches!(e, LocalError::Stopped), "{after}: {e:?}");
        }
    });
}

/// A post of 2,000 sides in the plate: each of its edges is over the hole, for work that goes with the rim and not with
/// its square. A grant one short is spent and a stop is a stop, wherever they come.
#[test]
fn a_dense_rim_is_read_once_and_paid_for() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let post = |n: usize, cx: &mut Cx<'_>| {
            let post = prism(n, [0., 0.], 5., 20., 25., cx);
            boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
        };
        // `late` sets a stop at that many feet.
        let read = |body: &Brep, meter: &mut Meter<'_>, late: Option<(usize, &Stop)>| {
            let top = body.face(facing(body, Vec3::Z, 20.)).unwrap();
            let holes = over_holes::Holes::of(body, top, meter)?;
            let feet = AtomicUsize::new(0);
            let foot = |p: Point3| {
                let n = 1 + feet.fetch_add(1, Ordering::Relaxed);
                if let Some((_, stop)) = late.filter(|x| x.0 == n) {
                    stop.set();
                }
                Point3::new(p.x, p.y, 20.)
            };
            for e in body.edges() {
                let ends = [e.start().point(), e.end().point()];
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                if ends.iter().all(|p| p.z > 24.9) {
                    let over = [interval.min(), interval.max()];
                    let told = holes.beside(curve, over, Vec3::Z, foot, 1e-5, meter)?;
                    assert!(told.is_empty(), "{told:?}");
                }
            }
            Ok::<(), LocalError>(())
        };
        let stop = Stop::new();
        let work = |body: &Brep| {
            let mut all = Budget::unlimited();
            read(body, &mut Meter::new(&mut all, &stop), None).unwrap();
            all.used()
        };
        let (few, many) = (post(250, cx), post(2000, cx));
        let (a, b) = (work(&few), work(&many));
        assert!(b < 8 * a * 3, "{a} {b}");
        for grant in [0, 1, b / 100, b / 10, b / 2, b - 1] {
            let mut short = Budget::new(grant);
            let e = read(&many, &mut Meter::new(&mut short, &stop), None).unwrap_err();
            // The uses of a loop are asked for in one charge.
            assert!(spent(&e) && short.used() <= grant + 2100, "{grant}: {e:?}");
        }
        read(&many, &mut Meter::new(&mut Budget::new(b), &stop), None).unwrap();
        for after in [1, 100, 1500] {
            let (late, mut all) = (Stop::new(), Budget::unlimited());
            let meter = &mut Meter::new(&mut all, &late);
            let e = read(&many, meter, Some((after, &late))).unwrap_err();
            assert!(matches!(e, LocalError::Stopped), "{after}: {e:?}");
        }
    });
}

/// `body` with nothing derived kept from before: no box is built.
fn cold(body: &Brep, cx: &Cx<'_>) -> Brep {
    let out = body.edit().finish(cx.doc).unwrap().0;
    assert!(!boxed(&out));
    out
}

/// Whether the boxes of `body` are built.
fn boxed(body: &Brep) -> bool {
    let text = format!("{body:?}");
    let (yes, no) = (text.contains("boxes: true"), text.contains("boxes: false"));
    assert_ne!(yes, no);
    yes
}

/// The quarter of a block raised past the flat beside it, a second stop, with a post of 1,500 sides apart from it that no
/// part of the reading is about. How coarse the finished body is, is read off its corners as they are paid
/// for: no box of it is built before that, where a grant ends as where it doesn't, and one built before changes neither
/// the verdict nor the charge.
#[test]
fn a_cold_result_is_not_read_through_unpaid() {
    with_cx(|cx| {
        let corners = [[0., 0.], [30., 0.], [30., 30.], [0., 30.]];
        let low = corners.map(|[x, y]| Point3::new(x, y, -1.5 * x + 1.4 * y - 9.));
        let high = corners.map(|[x, y]| Point3::new(x, y, 90.));
        let all: Vec<Point3> = low.into_iter().chain(high).collect();
        let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
        rings.extend((0..4).map(|i| vec![i, (i + 1) % 4, 4 + (i + 1) % 4, 4 + i]));
        let quarter = scx_make::polyhedron(&all, &rings, cx).unwrap().body;
        let block = between([-20., -20., 0.], [20., 20., 20.], cx);
        let block = boolean(&block, &quarter, BooleanOp::Subtract, cx).unwrap();
        let post = prism(1500, [200., 0.], 5., 0., 25., cx);
        let body = boolean(&block.body, &post, BooleanOp::Union, cx).unwrap();
        let body = body.body;
        let bad = facing(&body, Vec3::new(1.5, -1.4, 1.), 19.);
        let goes = Vec3::Z * 60.;
        let made = crate::move_faces_unread(&body, &[bad], Motion::Translate(goes), cx).unwrap();
        let stop = Stop::new();
        let picks = BTreeSet::from([bad]);
        let free = &mut Budget::unlimited();
        let went = Went::of(&made.changes.faces, &mut Meter::new(free, &stop)).unwrap();
        // The reading by itself, on a grant of its own.
        let read = |on: &Brep, grant: Option<u64>| {
            let free = &mut Budget::unlimited();
            let meter = &mut Meter::new(free, &stop);
            let mut end = End::of(&body, bad, &Goes::By(goes), meter)
                .unwrap()
                .unwrap();
            let mut own = grant.map_or_else(Budget::unlimited, Budget::new);
            let meter = &mut Meter::new(&mut own, &stop);
            let told = end.gone_round(&picks, on, &went, &[], Proofs::Prove, meter);
            (told.map(|r| (r.first, r.second, r.unread)), own.used())
        };
        let corners = made.body.vertices().len() as u64;
        assert!(corners > 3000);
        for grant in [0, 100, corners / 2, corners] {
            let on = cold(&made.body, cx);
            let (told, _) = read(&on, Some(grant));
            assert!(spent(&told.unwrap_err()) && !boxed(&on), "{grant}");
        }
        let (on, warm) = (cold(&made.body, cx), cold(&made.body, cx));
        assert!(warm.bounding_box().is_some() && boxed(&warm));
        let (told, work) = read(&on, None);
        let told = told.unwrap();
        assert!(told.1.is_some() && !told.2, "{told:?}");
        assert!(work > corners, "{work}");
        let (again, same) = read(&warm, None);
        assert_eq!((again.unwrap(), same), (told.clone(), work));
        for on in [cold(&made.body, cx), warm] {
            assert_eq!(read(&on, Some(work)).0.unwrap(), told);
            assert!(spent(&read(&on, Some(work - 1)).0.unwrap_err()));
        }
    });
}

/// The corners of a finished body are paid for one by one. A stop at one is a stop before the next, and one too
/// far out to place a point to the resolution leaves the edge unread, wherever it comes.
#[test]
fn corners_are_read_one_by_one_and_a_far_one_is_too_coarse() {
    let edge = line([0., 0., 0.], Vec3::X);
    let over = scx_num::extent1d::Extent1d::new(0., 10.).unwrap();
    let at = |i: usize| Point3::new(i as f64 * 0.01, if i == 500 { 0. } else { 1. }, 0.);
    let read = |far: Option<usize>, halt: Option<usize>, grant: Option<u64>| {
        let (stop, seen) = (Stop::new(), AtomicUsize::new(0));
        let places = (0..1000).map(|i| {
            seen.fetch_add(1, Ordering::Relaxed);
            if halt == Some(i) {
                stop.set();
            }
            let out = if far == Some(i) { 1e9 } else { 0. };
            at(i) + Vec3::Z * out
        });
        let mut own = grant.map_or_else(Budget::unlimited, Budget::new);
        let told =
            gone_round::corners_on(&edge, over, places, 1e-5, &mut Meter::new(&mut own, &stop));
        (told, seen.load(Ordering::Relaxed), own.used())
    };
    let (told, _, work) = read(None, None, None);
    let told = told.unwrap().unwrap();
    assert!(told.len() == 1 && (told[0] - 5.).abs() < 1e-9, "{told:?}");
    assert!(work >= 1000);
    for at in [0, 400, 999] {
        assert_eq!(read(Some(at), None, None).0.unwrap(), None);
        let (told, seen, _) = read(None, Some(at), None);
        assert!(matches!(told, Err(LocalError::Stopped)) && seen == at + 1);
    }
    for grant in [0, 1, work / 2, work - 1] {
        let (told, seen, _) = read(None, None, Some(grant));
        assert!(spent(&told.unwrap_err()) && seen as u64 <= grant + 1);
    }
}

/// A wall as a net against its place after: lengthened it holds the outline before; moved square it is measured off it; cut
/// to a stretch that neither holds nor is held by the one before, its outline's feet are on the net's rim, and nothing
/// is told.
#[test]
fn a_foot_on_the_rim_of_a_net_is_no_measured_miss() {
    with_cx(|cx| {
        let net = |x0: f64, x1: f64, y: f64, cx: &mut Cx<'_>| {
            let b = between([x0, y, 0.], [x1, y + 5., 10.], cx);
            let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            let front = facing(&b, Vec3::ZERO - Vec3::Y, 0.);
            (b, front)
        };
        let old = net(0., 10., 0., cx);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let meter = &mut Meter::new(&mut budget, &stop);
        let top = facing(&old.0, Vec3::Z, 10.);
        let end = End::of(&old.0, top, &Goes::Out(1.), meter)
            .unwrap()
            .unwrap();
        let told = [
            net(-3., 14., 0., cx),
            net(-3., 14., 0.5, cx),
            net(5., 15., 0., cx),
        ]
        .map(|new| {
            end.outline_on((&old.0, old.1), (&new.0, new.1), meter)
                .unwrap()
        });
        assert_eq!(told, [Some(true), Some(false), None]);
    });
}

/// A hole with `n` flat walls under a chamfer, its floor raised past the rim: the chamfer is named. The reading grows
/// with the walls and no faster. One unit short of what it needs it ends as spent, and a set stop as stopped.
#[test]
fn a_floor_out_over_a_slope_is_read_on_the_budget() {
    let work = [64, 256].map(|n| {
        with_cx(|cx| {
            let block = between([0.; 3], [40., 40., 20.], cx);
            let section = [[30., 20.], [40., 10.], [45., 10.], [45., 20.]];
            let at = |y: f64| section.map(|[x, z]| Point3::new(x, y, z));
            let corners: Vec<Point3> = at(-1.).into_iter().chain(at(41.)).collect();
            let mut rings = vec![vec![0, 1, 2, 3], vec![7, 6, 5, 4]];
            rings.extend((0..4).map(|i| vec![4 + i, 4 + (i + 1) % 4, (i + 1) % 4, i]));
            let off = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
            let all = boolean(&block, &off, BooleanOp::Subtract, cx).unwrap().body;
            let hole = prism(n, [32., 20.], 5., 6., 30., cx);
            let body = boolean(&all, &hole, BooleanOp::Subtract, cx).unwrap().body;
            let (floor, slope) = (
                facing(&body, Vec3::Z, 6.),
                facing(&body, Vec3::new(1., 0., 1.), 10.),
            );
            let made = move_faces(&body, &[floor], Motion::Translate(Vec3::Z * 10.), cx).unwrap();
            let read = |budget: &mut Budget, stop: &Stop| {
                let meter = &mut Meter::new(budget, stop);
                let goes = Goes::By(Vec3::Z * 10.);
                let end = End::of(&body, floor, &goes, meter)?.unwrap();
                let mut over = BTreeSet::new();
                end.stands_over(
                    &BTreeSet::from([floor]),
                    &made,
                    &mut None,
                    None,
                    meter,
                    |f| {
                        over.insert(f);
                    },
                )?;
                Ok(over)
            };
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            let over: Result<_, LocalError> = read(&mut all, &stop);
            assert_eq!(over.unwrap(), BTreeSet::from([Some(slope)]));
            let work = all.used();
            assert!(read(&mut Budget::new(work), &stop).is_ok());
            for short in [0, work / 2, work - 1] {
                assert!(spent(&read(&mut Budget::new(short), &stop).unwrap_err()));
            }
            let set = Stop::new();
            set.set();
            let stopped = read(&mut Budget::unlimited(), &set);
            assert!(matches!(stopped, Err(LocalError::Stopped)));
            work
        })
    });
    assert!(work[1] <= 5 * work[0], "{work:?}");
}

/// `n` square holes in a row across a step from 18 down to 14, their floors raised in one call to 19, where they have come
/// out whole: each names the lower level. What became of the body's faces is read once for all, so four
/// times the holes is four times the work. One unit short ends as spent, and a stop on the way as stopped.
#[test]
fn floors_raised_together_share_one_reading_of_the_body() {
    let work = [4, 16].map(|n| {
        with_cx(|cx| {
            let long = 4. * n as f64;
            let section = [
                [0., 0.],
                [16., 0.],
                [16., 14.],
                [8., 14.],
                [8., 18.],
                [0., 18.],
            ];
            let at = |y: f64| section.map(|[x, z]| Point3::new(x, y, z));
            let corners: Vec<Point3> = at(0.).into_iter().chain(at(long)).collect();
            let mut rings = vec![(0..6).collect::<Vec<_>>(), (6..12).rev().collect()];
            rings.extend((0..6).map(|i| vec![6 + i, 6 + (i + 1) % 6, (i + 1) % 6, i]));
            let mut body = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
            for i in 0..n {
                let hole = prism(4, [8.3, 4. * i as f64 + 2.], 1., 6., 30., cx);
                body = boolean(&body, &hole, BooleanOp::Subtract, cx).unwrap().body;
            }
            let floors: BTreeSet<FaceId> = (body.faces())
                .filter(|f| {
                    f.outward_flat()
                        .is_some_and(|(q, m)| m.z > 0.9 && (q.z - 6.).abs() < 1e-9)
                })
                .map(Face::id)
                .collect();
            assert_eq!(floors.len(), n);
            let level = facing(&body, Vec3::Z, 14.);
            let asked: Vec<FaceId> = floors.iter().copied().collect();
            let made = move_faces(&body, &asked, Motion::Translate(Vec3::Z * 13.), cx).unwrap();
            let read = |grant: u64, stop_after: Option<u64>| {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut meter = Meter::new(&mut budget, &stop);
                meter.stop_after = stop_after;
                let (mut went, mut over) = (None, BTreeSet::new());
                let mut all = || -> Result<(), LocalError> {
                    for &floor in &floors {
                        let end = End::of(&body, floor, &Goes::By(Vec3::Z * 13.), &mut meter)?;
                        end.unwrap().stands_over(
                            &floors,
                            &made,
                            &mut went,
                            None,
                            &mut meter,
                            |f| {
                                over.insert((floor, f));
                            },
                        )?;
                    }
                    Ok(())
                };
                let done = all();
                (done.map(|()| over), budget.used())
            };
            let (over, work) = read(u64::MAX, None);
            let want: BTreeSet<_> = floors.iter().map(|&f| (f, Some(level))).collect();
            assert_eq!(over.unwrap(), want);
            assert!(read(work, None).0.is_ok());
            assert!(spent(&read(work - 1, None).0.unwrap_err()));
            for after in [1, work / 3, work / 2] {
                let (stopped, used) = read(u64::MAX, Some(after));
                assert!(matches!(stopped, Err(LocalError::Stopped)), "{after}");
                assert!(used < work, "{after}: {used} of {work}");
            }
            work
        })
    });
    assert!(work[1] <= 5 * work[0], "{work:?}");
}
