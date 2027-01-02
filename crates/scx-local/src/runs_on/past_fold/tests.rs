// Written for solidcorex. Apache-2.0.
//! What each look at a move that was made, or was not, spends, and that it ends where the grant does or the stop is set.
use super::*;
use crate::Moved;
use scx_boolean::{Imprint, imprint};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;

type Look = fn(&mut EndsPassed, &Brep, &Done<Moved>, &mut Cx<'_>) -> Result<bool, LocalError>;

fn on<T>(grant: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_budget(grant));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A slope that rises to 8 over x from 0 to 10, and a step of 10 behind it, 10 deep.
fn step(cx: &mut Cx<'_>) -> Brep {
    let section = [
        [0., 0.],
        [20., 0.],
        [20., 10.],
        [10., 10.],
        [10., 8.],
        [0., 6.],
    ];
    along_y(section, cx)
}

/// The section (x, z), 10 deep.
fn along_y(section: [[f64; 2]; 6], cx: &mut Cx<'_>) -> Brep {
    let at = |y: f64| section.map(|[x, z]| Point3::new(x, y, z));
    let corners: Vec<Point3> = at(0.).into_iter().chain(at(10.)).collect();
    let mut rings = vec![(0..6).collect::<Vec<_>>(), (6..12).rev().collect()];
    rings.extend((0..6).map(|i| vec![6 + i, 6 + (i + 1) % 6, (i + 1) % 6, i]));
    scx_make::polyhedron(&corners, &rings, cx).unwrap().body
}

/// `body` with a line drawn on it where a block's side passes.
fn drawn(body: &Brep, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(-5., -5., -5.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, [40., 9., 40.].map(Length::from_mm), cx).unwrap();
    imprint(body, &block.body, Imprint::Edges, cx).unwrap().body
}

/// The step's top lowered by 2.5, past the slope's upper end. Each look afterwards is paid on what the reading and the move left:
/// one unit short it ends as a spent grant, and a stop set on the way ends it as a stop.
#[test]
fn each_look_ends_with_its_grant_and_at_a_stop() {
    let looks: [(&str, bool, Look); 5] = [
        ("a hair off", false, |e, b, _, cx| e.a_hair_off(b, cx)),
        ("round two", false, |e, b, _, cx| {
            let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
            e.round_two(b, &all, cx)
        }),
        ("missed", true, |e, _, d, cx| Ok(e.missed(d, cx)?.is_some())),
        ("stands", true, |e, _, d, cx| e.stands(d, cx)),
        ("settled", false, |e, b, d, cx| {
            // A move that was refused: every look before the stopped one, and that one.
            let refused = |_: &mut Cx<'_>| {
                Err::<Done<Moved>, LocalError>(d.body.faces().next().map_or_else(
                    || LocalError::Stopped,
                    |f| {
                        MoveRefusal::PassesEnd {
                            faces: vec![f.id()],
                        }
                        .into()
                    },
                ))
            };
            let made = e.settle(b, refused, EndsPassed::open, cx)?;
            Ok(made.is_ok())
        }),
    ];
    for lines in [false, true] {
        let (body, picks, made) = on(u64::MAX, |cx| {
            let plain = step(cx);
            let body = if lines { drawn(&plain, cx) } else { plain };
            let top = |f: &scx_brep::Face<'_>| {
                f.outward_flat()
                    .is_some_and(|(at, n)| n.z > 0.9 && (at.z - 10.).abs() < 1e-9)
            };
            let picks: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
            let by = Motion::Offset(Length::from_mm(-2.5));
            let made = crate::move_faces(&body, &picks, by, cx).unwrap();
            (body, picks, made)
        });
        assert_eq!(picks.len(), if lines { 2 } else { 1 });
        let ends = || {
            let ask = |i: usize| picks.get(i).map(|&f| (f, Goes::Out(-2.5)));
            on(u64::MAX, |cx| {
                EndsPassed::read(&body, (picks.len(), ask), PastEnd::Stop, cx)
            })
            .unwrap()
        };
        assert!(!ends().places.is_empty());
        for (name, after, look) in looks {
            let run = |grant: u64, stop_after: Option<u64>| {
                let mut ends = ends();
                ends.stop_after = stop_after;
                let was = ends.work;
                let got = on(grant, |cx| {
                    let got = look(&mut ends, &body, &made, cx);
                    let spent = cx.scratch.charged();
                    (
                        got.map_err(|e| (e.kind(), matches!(e, LocalError::Stopped))),
                        spent,
                    )
                });
                (got.0, was + if after { made.report.work } else { 0 }, got.1)
            };
            let (found, before, spent) = run(u64::MAX, None);
            let case = format!("{name}, lines {lines}: {spent} after {before}");
            assert!(found.is_ok() && spent > 0, "{case}: {found:?}");
            assert_eq!(run(before + spent, None).0, found, "{case}");
            let by = (spent / 200).max(1) as usize;
            for grant in (0..spent).step_by(by).chain([spent - 1]) {
                let got = run(before + grant, None).0;
                assert_eq!(got, Err((ErrorKind::Exhausted, false)), "{case}, {grant}");
            }
            for at in [0, spent / 3, spent / 2] {
                let (got, _, used) = run(u64::MAX, Some(before + at));
                assert_eq!(
                    got,
                    Err((ErrorKind::Cancelled, true)),
                    "{case}, stopped at {at}"
                );
                assert!(used < spent, "{case}, stopped at {at}: {used}");
            }
        }
    }
}

/// A plate 10 thick with `n` holes in a row, each a rim of a cone 2 deep over a bore of 2.
fn holed(n: u32, cx: &mut Cx<'_>) -> Brep {
    let on = |x: f64, z: f64| Frame::new(Point3::new(x, 5., z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let size = [10. * f64::from(n), 10., 10.].map(mm);
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mut b = scx_make::block(&at, size, cx).unwrap().body;
    for i in 0..n {
        let x = 10. * f64::from(i) + 5.;
        let bore = scx_make::cylinder(&on(x, -5.), mm(2.), mm(20.), cx).unwrap();
        let rim = scx_make::cone(&on(x, 8.), [mm(2.), mm(4.)], mm(2.), cx).unwrap();
        for tool in [&bore.body, &rim.body] {
            let op = scx_boolean::BooleanOp::Subtract;
            b = scx_boolean::boolean(&b, tool, op, cx).unwrap().body;
        }
    }
    b
}

/// The top lowered by 3 passes the rim of each hole. Decided, with work that grows as the holes do, and each grant short of it, and a
/// stop at any time, end as such.
#[test]
fn passing_rims_is_paid_for_and_grows_with_them() {
    let mut works = Vec::new();
    for n in [2, 8] {
        let body = on(u64::MAX, |cx| holed(n, cx));
        let top =
            |f: &scx_brep::Face<'_>| f.uses().all(|u| (u.start().point().z - 10.).abs() < 1e-9);
        let top = body.faces().find(top).unwrap().id();
        let asks = [(top, Goes::Out(-3.))];
        let picks = BTreeSet::from([top]);
        let look = |grant: u64, stop_after: Option<u64>| {
            let (mut budget, stop) = (scx_num::budget::Budget::new(grant), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            meter.stop_after = stop_after;
            let found = read(&body, (&asks, &picks), PastEnd::Stop, &mut meter);
            (
                found.map(|f| (f.places.len(), f.undecided.len())),
                budget.used(),
            )
        };
        let (found, whole) = look(u64::MAX, None);
        assert_eq!(found, Ok((0, 0)), "{n}");
        assert_eq!(look(whole, None).0, Ok((0, 0)));
        for grant in (0..whole)
            .step_by((whole / 97).max(1) as usize)
            .chain([whole - 1])
        {
            let e = look(grant, None).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{n}, {grant} of {whole}");
        }
        for k in 0..8 {
            let after = whole * k / 8;
            assert_eq!(
                look(u64::MAX, Some(after)).0,
                Err(LocalError::Stopped),
                "{n}, {after}"
            );
        }
        works.push(whole);
    }
    assert!(works[1] < 5 * works[0], "{works:?}");
}

/// A rational curve a hair off an arc is none: with its weight up by 9e-10, half way along it lies 2e-5 outside the circle of 100000 that its ends and
/// its corner have.
#[test]
fn a_curve_a_hair_off_an_arc_is_no_arc() {
    let c = 0.5_f64.sqrt();
    for r in [10., 1e5, 1e6] {
        for (w, arc) in [(c, true), (c + 9e-10, false), (c - 9e-10, false)] {
            let mut hull = vec![
                [r * c, -r * c, 0., 1.],
                [r * w / c, 0., 0., w],
                [r * c, r * c, 0., 1.],
            ];
            for turn in ["on", "back"] {
                let found = sweep::circle(&hull);
                assert_eq!(found.is_some(), arc, "{r}, {w}, {turn}");
                if let Some(round) = found {
                    let (middle, own) = (round.middle, round.radius);
                    assert!(
                        (middle - Point3::ORIGIN).length() <= 1e-13 * r,
                        "{middle:?}"
                    );
                    assert!((own - r).abs() <= 1e-13 * r, "{own}");
                    assert!(round.off <= 1e-11 * r, "{}", round.off);
                }
                hull.reverse();
            }
        }
    }
}

/// What a side that is the arc `hull`, in the plane z = 0, leaves clear along x, beside one at x = -1 and under the plane y = `at`; `None` where the
/// side tells nothing.
fn beside_arc(hull: &[[f64; 4]], at: f64) -> Option<sweep::Beside> {
    let flat = |o: Point3, n: Vec3| {
        let side = if n == Vec3::X { Vec3::Y } else { Vec3::X };
        scx_surface::Plane::new(Frame::new(o, n, side).unwrap())
    };
    let plane = sweep::Height::of(&Surface::Plane(flat(Point3::ORIGIN, Vec3::Y))).unwrap();
    let mut beside = sweep::Beside::along(Vec3::X);
    let ends = [hull[0], hull[2]].map(|[x, y, z, w]| Point3::new(x / w, y / w, z / w));
    beside.add(Point3::new(-1., ends[0].y.min(ends[1].y), 0.));
    for p in ends {
        beside.add(p);
    }
    (beside.add_arc(&hull.to_vec(), (plane, at), Vec3::Z, 1e-5)).then_some(beside)
}

/// A piece across y = 0 at `x`.
fn post(x: f64) -> Vec<[f64; 4]> {
    vec![[x, -0.1, 0., 1.], [x, 0.1, 0., 1.]]
}

/// A side so shallow that its circle can't be told from its corners leaves nothing clear: half way along it reaches half as far as its middle corner, and
/// what stands short of that is in what is swept.
#[test]
fn a_shallow_side_clears_nothing_within_its_bulge() {
    for (half, high) in [(1e5, 2e-4), (1e4, 6e-5), (1e4, 1e-4), (1e3, 1e-4)] {
        for side in [1., -1.] {
            let mut hull = vec![
                [0., -half, 0., 1.],
                [side * high, 0., 0., 1.],
                [0., half, 0., 1.],
            ];
            for turn in ["on", "back"] {
                let told = beside_arc(&hull, 1.);
                let clear = told.is_some_and(|b| b.clears(&post(side * high / 4.), 1e-5));
                assert!(!clear, "{half}, {high}, {side}, {turn}: {told:?}");
                hull.reverse();
            }
        }
    }
}

/// An arc of 10 about (0, 0) from -`a` to `a` counts with its whole circle, turned by `a` as short as it may be told, and no farther than its corners tell.
#[test]
fn an_arc_side_counts_with_its_whole_circle() {
    let r = 10.;
    for (a, loose) in [(1_f64, 1e-9), (0.1, 1e-7), (0.01, 1e-4), (1e-3, 1e-1)] {
        let (s, c) = scx_num::fmath::sin_cos(a);
        let mut hull = vec![
            [r * c, -r * s, 0., 1.],
            [r, 0., 0., c],
            [r * c, r * s, 0., 1.],
        ];
        for turn in ["on", "back"] {
            let b = beside_arc(&hull, 1.).unwrap();
            assert!(!b.clears(&post(r), 1e-5), "{a}, {turn}: {b:?}");
            assert!(!b.clears(&post(-r), 1e-5), "{a}, {turn}: {b:?}");
            assert!(
                b.clears(&post(r + 2e-5 + loose), 1e-5),
                "{a}, {turn}: {b:?}"
            );
            assert!(
                b.clears(&post(-r - 2e-5 - loose), 1e-5),
                "{a}, {turn}: {b:?}"
            );
            // A plane past it has no corner with it.
            assert!(beside_arc(&hull, r + 1e-3).is_none(), "{a}, {turn}");
            hull.reverse();
        }
    }
}

/// All three weights times one factor are the same curve. At 2e-162 the product of the outer two holds no digit, and the weight read
/// from it was that of an arc: a curve that reaches 2.82 was taken for one that ends at 2.67.
#[test]
fn a_side_with_tiny_or_huge_weights_is_no_other_curve() {
    for (weight, arc) in [(0.889_103_499_794_031_1, false), (0.8, true)] {
        for scale in [1., 2e-162, 1e-158, 1e-310, 1e170] {
            let v = weight * scale;
            let mut hull = vec![
                [0., -8. * scale, 0., scale],
                [6. * v, 0., 0., v],
                [0., 8. * scale, 0., scale],
            ];
            for turn in ["on", "back"] {
                let told = beside_arc(&hull, 1.);
                assert!(
                    told.is_none() || arc,
                    "{weight}, {scale:e}, {turn}: {told:?}"
                );
                assert!(told.is_some() || scale != 1. || !arc, "{turn}");
                // Half way along it is there.
                let reach = 6. * weight / (1. + weight);
                let clear = told.is_some_and(|b| b.clears(&post(reach - 0.07), 1e-5));
                assert!(!clear, "{weight}, {scale:e}, {turn}: {told:?}");
                hull.reverse();
            }
        }
    }
}

/// How far a point stands off a large cylinder is the rest of two long lengths: the bounds of it hold what their rounding takes.
#[test]
fn heights_off_a_large_cylinder_hold_their_rounding() {
    let r = 5e13;
    let at = Frame::new(Point3::new(-r, 0., 0.), Vec3::Z, Vec3::X).unwrap();
    let round =
        scx_surface::Cylinder::new(at, Length::from_mm(r), scx_num::frame::Sense::Forward).unwrap();
    let height = sweep::Height::of(&Surface::Cylinder(round)).unwrap();
    // At y = 1e5 the cylinder lies 1e-4 back from x = 0.
    let [least, most] = height
        .over(&vec![[0., 1e5, 0., 1.], [0., 1e5, 1., 1.]])
        .unwrap();
    assert!(least <= 1e-4 && 1e-4 <= most, "{least}, {most}");
}

/// A bar with a wall that widens from x = 0 on and a roof that falls from x = -1 to 1.
fn bar(cx: &mut Cx<'_>) -> Brep {
    let corners = [
        [-5., 0., 0.],
        [5., 0., 0.],
        [5., 8.75, 0.],
        [0., 8., 0.],
        [-5., 8., 0.],
        [-5., 0., 10.],
        [-1., 0., 10.],
        [1., 0., 5.],
        [5., 0., 5.],
        [5., 8.75, 5.],
        [1., 8.15, 5.],
        [0., 8., 7.5],
        [-1., 8., 10.],
        [-5., 8., 10.],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let rings = vec![
        vec![0, 4, 3, 2, 1],
        vec![0, 1, 8, 7, 6, 5],
        vec![3, 4, 13, 12, 11],
        vec![2, 3, 11, 10, 9],
        vec![5, 6, 12, 13],
        vec![6, 7, 10, 11, 12],
        vec![7, 8, 9, 10],
        vec![0, 5, 13, 4],
        vec![1, 2, 9, 8],
    ];
    scx_make::polyhedron(&corners, &rings, cx).unwrap().body
}

/// The wall's first run and the roof's slope both moved out by 0.3: the corner between them goes over the valley at the roof's foot,
/// which is no end. The reading ends with its grant, and at a stop.
#[test]
fn a_valley_beside_another_moved_face_is_no_end() {
    let body = on(u64::MAX, bar);
    let facing = |n: Vec3| {
        let n = n.normalized().unwrap().as_vec();
        let f = (body.faces()).find(|f| {
            f.outward_flat()
                .is_some_and(|(_, m)| (m - n).length() < 1e-9)
        });
        f.unwrap().id()
    };
    let (wall, slope) = (facing(Vec3::Y), facing(Vec3::new(2.5, 0., 1.)));
    let look = |ids: &[FaceId], grant: u64, stop_after: Option<u64>| {
        let asks: Vec<_> = ids.iter().map(|&f| (f, Goes::Out(0.3))).collect();
        let picks = ids.iter().copied().collect();
        on(grant, |cx| {
            let mut budget = cx.budget();
            let mut meter = Meter::new(&mut budget, cx.stop);
            meter.stop_after = stop_after;
            let found = read(&body, (&asks, &picks), PastEnd::Stop, &mut meter);
            let found = found.map(|f| {
                let ends = f.places.iter().filter(|p| p.takes != Takes::Along);
                (ends.count(), f.undecided.len(), f.held.len())
            });
            let found = found.map_err(|e| (e.kind(), matches!(e, LocalError::Stopped)));
            (found, budget.used())
        })
    };
    for ids in [[wall, slope], [slope, wall]] {
        let (found, spent) = look(&ids, u64::MAX, None);
        assert_eq!(found, Ok((0, 0, 0)), "{ids:?}");
        assert_eq!(look(&ids, spent, None).0, found);
        for grant in 0..spent {
            let got = look(&ids, grant, None).0;
            assert_eq!(got, Err((ErrorKind::Exhausted, false)), "{grant}");
            let got = look(&ids, u64::MAX, Some(grant)).0;
            assert_eq!(got, Err((ErrorKind::Cancelled, true)), "stop {grant}");
        }
    }
}

/// The low flat of a step goes up by 2, past the high one 1.5 above it. Where the high one runs level, to within the
/// resolution over the whole of it, the riser's plane goes on. So it does, as before, where the high one rises away from the
/// riser; where it falls by more than the resolution it takes over, as it did. The reading is paid for: its exact grant is enough, none smaller is, and a stop is a stop.
#[test]
fn a_level_flat_past_the_riser_takes_nothing_over() {
    for (far, want) in [
        (10.0, Takes::Own),
        (10.000_005, Takes::Own),
        (9.999_995, Takes::Own),
        (10.000_05, Takes::Own),
        (9.999_95, Takes::Next),
    ] {
        let section = [
            [0., 0.],
            [20., 0.],
            [20., 8.5],
            [10., 8.5],
            [9.7, 10.],
            [0., far],
        ];
        let body = on(u64::MAX, |cx| along_y(section, cx));
        let low = body.faces().find(|f| {
            f.outward_flat()
                .is_some_and(|(at, n)| n.z > 0.9 && (at.z - 8.5).abs() < 1e-9)
        });
        let low = low.unwrap().id();
        let read = |grant: u64| {
            on(grant, |cx| {
                let ask = |i: usize| (i == 0).then_some((low, Goes::Out(2.)));
                let ends = EndsPassed::read(&body, (1, ask), PastEnd::Stop, cx)?;
                let takes: Vec<Takes> = ends.places.iter().map(|p| p.takes).collect();
                Ok::<_, LocalError>((takes, ends.work))
            })
        };
        let (takes, spent) = read(u64::MAX).unwrap();
        assert_eq!(takes, [want], "{far}");
        assert_eq!(read(spent).unwrap().0, [want], "{far}");
        for grant in 0..spent {
            let e = read(grant).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{far}, {grant}");
        }
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        stop.set();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = |i: usize| (i == 0).then_some((low, Goes::Out(2.)));
        let halted = EndsPassed::read(&body, (1, ask), PastEnd::Stop, cx);
        assert!(matches!(halted, Err(LocalError::Stopped)), "{far}");
    }
}
