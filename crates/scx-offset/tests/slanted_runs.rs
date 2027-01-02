// Written for solidcorex. Apache-2.0.
//! A bar with a slanted run in its wall and in its roof, one run of each moved at once by different
//! distances. Past a fold of the roof the wall's run goes on under the roof's next run, and the edge
//! between the runs beside them is gone: it is not the same edge turned over, as in a shell.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Scope, check};
use scx_local::Motion;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, PastEnd, direct, offset_faces_with};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

type Prof = Vec<[f64; 2]>;

fn run<T>(p: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(p);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn prism(o: &[[f64; 2]], way: Vec3, span: [f64; 2]) -> Brep {
    let pt = |i: usize| Point2::new(o[i][0], o[i][1]);
    let sides = (0..o.len()).map(|i| Segment::line(pt(i), pt((i + 1) % o.len())));
    run(Proofs::Prove, |cx| {
        let region = Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
        let at = Frame::new(Point3::ORIGIN, way, Vec3::X).unwrap();
        let [a, b] = span.map(Length::from_mm);
        extrude(&region, &at, Span::new(a, b), cx).unwrap().body
    })
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut g) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut g,
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn bar(wall: &Prof, roof: &Prof) -> Brep {
    let (x0, x1) = (wall[0][0], wall[wall.len() - 1][0]);
    let mut plan = vec![[x0, 0.], [x1, 0.]];
    plan.extend(wall.iter().rev());
    let n = roof.len();
    // the roof's first and last run go on past the ends
    let on = |p: [f64; 2], q: [f64; 2], x: f64| p[1] + (x - p[0]) * (q[1] - p[1]) / (q[0] - p[0]);
    let mut side = vec![[x0 - 5., 0.], [x1 + 5., 0.]];
    side.push([x1 + 5., on(roof[n - 2], roof[n - 1], x1 + 5.)]);
    side.extend(roof[1..n - 1].iter().rev());
    side.push([x0 - 5., on(roof[0], roof[1], x0 - 5.)]);
    let (p, q) = (
        prism(&plan, Vec3::Z, [-5., 60.]),
        prism(&side, -Vec3::Y, [-60., 20.]),
    );
    run(Proofs::Prove, |cx| {
        boolean(&p, &q, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body
}

fn face(b: &Brep, p: &Prof, i: usize, axis: Vec3, into: f64) -> FaceId {
    let (a, c) = (p[i], p[i + 1]);
    let m = (c[1] - a[1]) / (c[0] - a[0]);
    let n = (axis - Vec3::X * m) * (into / (1.0 + m * m).sqrt());
    let on = Point3::ORIGIN + Vec3::X * a[0] + axis * a[1];
    b.faces()
        .find(|f| {
            f.outward_flat()
                .is_some_and(|(q, o)| (o - n).length() < 1e-9 && (q - on).dot(n).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// The line `y = m x + c` of each run of `p`, run `i` moved out by `d` square to itself.
fn lines(p: &Prof, (i, d): (usize, f64)) -> Vec<[f64; 2]> {
    let mut l: Vec<[f64; 2]> = p
        .windows(2)
        .map(|w| {
            let m = (w[1][1] - w[0][1]) / (w[1][0] - w[0][0]);
            [m, w[0][1] - m * w[0][0]]
        })
        .collect();
    l[i][1] += d * (1.0 + l[i][0] * l[i][0]).sqrt();
    l
}

/// The runs of `l` that are left and where each two of them meet, between the bar's ends: a run whose ends
/// passed each other is used up, and those beside it meet.
fn left(mut l: Vec<[f64; 2]>) -> (Vec<[f64; 2]>, Vec<f64>) {
    loop {
        let mut x = vec![-15.0];
        x.extend(
            l.windows(2)
                .map(|w| (w[1][1] - w[0][1]) / (w[0][0] - w[1][0])),
        );
        x.push(10.0);
        match x.windows(2).position(|w| w[1] <= w[0]) {
            Some(i) => drop(l.remove(i)),
            None => return (l, x),
        }
    }
}

fn at(l: &[[f64; 2]], folds: &[f64], x: f64) -> f64 {
    let i = (1..l.len()).find(|&i| x < folds[i]).unwrap_or(l.len());
    l[i - 1][0] * x + l[i - 1][1]
}

/// The bar's volume, its width times its height along x, and its corners over the folds of both.
/// Three Gauss points are exact on each piece, a square in x.
fn by_hand(w: Vec<[f64; 2]>, r: Vec<[f64; 2]>) -> (f64, Vec<Point3>) {
    let ((w, fw), (r, fr)) = (left(w), left(r));
    let mut x: Vec<f64> = fw.iter().chain(&fr).copied().collect();
    x.sort_by(f64::total_cmp);
    x.dedup();
    let y = |x: f64| at(&w, &fw, x);
    let z = |x: f64| at(&r, &fr, x);
    let v = x
        .windows(2)
        .map(|s| {
            let (m, h) = ((s[0] + s[1]) / 2.0, (s[1] - s[0]) / 2.0 * 0.6_f64.sqrt());
            let f = |x: f64| y(x) * z(x);
            (s[1] - s[0]) / 18.0 * (5.0 * f(m - h) + 8.0 * f(m) + 5.0 * f(m + h))
        })
        .sum();
    (v, x.iter().map(|&x| Point3::new(x, y(x), z(x))).collect())
}

/// `body` with every flat face on a spline net.
fn on_nets(body: &Brep) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    for face in body.faces() {
        let Surface::Plane(p) = face.surface() else {
            panic!("a flat face")
        };
        let over = Extent2d::from_corners(Point2::new(-150., -150.), Point2::new(150., 150.));
        let net = Surface::Nurbs(std::sync::Arc::new(p.to_nurbs(&over.unwrap()).unwrap()));
        let loops: Vec<Vec<_>> = (face.loops())
            .map(|l| l.uses().map(|u| (u.edge().id(), u.sense())).collect())
            .collect();
        let (mut g, s) = (Budget::unlimited(), Stop::new());
        let (written, _) = d
            .fitted_loops(&net, &loops, &[], &doc, Proofs::Prove, &mut g, &s)
            .unwrap();
        let f = d.face_mut(face.id()).unwrap();
        f.surface = net;
        f.loops = written;
    }
    d.finish(&doc).unwrap().0
}

/// Run `i` of the wall moved by `d` and run `j` of the roof by `e`, out of the bar, on the bar and on the
/// pocket of its shape, flat and with `nets` on nets too, both modes, in either order: by hand.
///
/// Both runs move at the same time. The corner of the one slides along the run beside it, under the folds of the other
/// profile as they move. Over a valley the run beside goes on, so there is no end to stop at: [`PastEnd::Stop`] gives the body of
/// [`PastEnd::AsBefore`], and no word that an end is not decided. Out past a `ridge` it is an end, and to stop at one
/// is not built round two faces: refused by name.
fn moves(wall: &Prof, roof: &Prof, i: (usize, f64), j: (usize, f64), ridge: bool) {
    let (want, corners) = by_hand(lines(wall, i), lines(roof, j));
    let nets = all_left(wall, roof, i, j);
    let bar = bar(wall, roof);
    let stands = Frame::new(Point3::new(-15., -10., -10.), Vec3::Z, Vec3::X).unwrap();
    let size = [35., 50., 40.].map(Length::from_mm);
    let pocket = run(Proofs::Prove, |cx| {
        let block = scx_make::block(&stands, size, cx).unwrap().body;
        boolean(&block, &bar, BooleanOp::Subtract, cx).unwrap().body
    });
    for (body, into, want) in [(&bar, 1.0, want), (&pocket, -1.0, 70_000.0 - want)] {
        let (f, g) = (
            face(body, wall, i.0, Vec3::Y, into),
            face(body, roof, j.0, Vec3::Z, into),
        );
        let on_nets = nets.then(|| ("nets", on_nets(body)));
        for (on, body) in [("flat", body.clone())].into_iter().chain(on_nets) {
            for p in [Proofs::Prove, Proofs::Sample] {
                for asks in [[(f, i.1), (g, j.1)], [(g, j.1), (f, i.1)]] {
                    let said = format!("{on} {into} {p:?} {asks:?}");
                    let asks = asks.map(|(f, d)| (f, Length::from_mm(into * d)));
                    for way in [PastEnd::AsBefore, PastEnd::Stop] {
                        let said = format!("{said} {way:?}");
                        let made = run(p, |cx| {
                            let made = offset_faces_with(&body, &asks, Join::Extend, way, cx);
                            if ridge && way == PastEnd::Stop {
                                let e = made.map(|m| vol(&m.body)).unwrap_err();
                                assert!(format!("{e:?}").contains("PastFold"), "{said}: {e:?}");
                                return None;
                            }
                            let made = made.unwrap_or_else(|e| panic!("{said}: {e:?}"));
                            let of_ends = |w: &&Warning| {
                                matches!(
                                    w.kind,
                                    WarningKind::EndNotDecided | WarningKind::StoppedAtEnd { .. }
                                )
                            };
                            let word = made.report.warnings.iter().find(of_ends);
                            assert!(word.is_none(), "{said}: {word:?}");
                            let whole = check(&made.body, cx, Scope::Full).unwrap();
                            assert!(whole.is_clean(), "{said}");
                            Some(made.body)
                        });
                        let Some(made) = made else { continue };
                        let got = vol(&made);
                        assert!((got - want).abs() < 1e-3, "{said}: {got} for {want}");
                        for c in &corners {
                            let near = made.vertices().map(|v| v.point().distance(*c));
                            let near = near.fold(f64::INFINITY, f64::min);
                            assert!(near < 1e-5, "{said}: no corner at {c:?}, {near} off");
                        }
                    }
                }
            }
        }
    }
}

/// A wall, a roof, the runs of each that move, how far, and the volume by hand.
type Row = (Prof, Prof, (usize, f64), (usize, f64), f64);

/// Whether all runs of both are left: on nets a move that uses one up can be refused (`EdgeVanishes`).
fn all_left(wall: &Prof, roof: &Prof, i: (usize, f64), j: (usize, f64)) -> bool {
    [lines(wall, i), lines(roof, j)]
        .into_iter()
        .all(|l| left(l.clone()).0.len() == l.len())
}

fn all(rows: Vec<Row>, ridge: bool) {
    for (wall, roof, i, j, want) in rows {
        let (hand, _) = by_hand(lines(&wall, i), lines(&roof, j));
        assert!((hand - want).abs() < 1e-4, "{i:?} {j:?}: {hand}, {want}");
        moves(&wall, &roof, i, j, ridge);
    }
}

fn falls() -> Prof {
    vec![[-15., 10.], [-1., 10.], [1., 5.], [10., 5.]]
}

fn widens() -> Prof {
    vec![[-15., 8.], [0., 8.], [10., 9.5]]
}

fn narrows() -> Prof {
    vec![[-15., 8.], [-2., 8.], [3., 6.5], [10., 6.5]]
}

/// The wall's slanted run goes out past the roof's last fold. What the two runs beside them enclosed
/// there was left open: 1952.5763 for 1954.1087, without a word. And the roof's low run goes up until next
/// to nothing is left of the slanted one: 2075.0087 for 2075.0587.
#[test]
fn a_run_goes_on_past_the_next_fold() {
    let hump = || vec![[-15., 10.], [-3., 10.], [2., 11.], [6., 9.], [10., 9.]];
    let far = (1, 2.001_435_198_964_417_2);
    all(
        vec![
            (narrows(), hump(), far, (2, 0.01), 1_954.108_706),
            (narrows(), hump(), far, (2, 0.5), 1_972.133_6),
            (narrows(), hump(), far, (2, 1.0), 1_991.539_6),
            (widens(), falls(), (1, 0.01), (2, 4.99), 2_075.058_741),
        ],
        false,
    );
}

/// Two faces moved out by one distance, the faces at the ends of the edge between them staying.
#[test]
fn two_runs_moved_alike_go_on_past_the_next_fold() {
    let rises = || vec![[-15., 8.], [-1., 8.], [1., 11.], [10., 11.]];
    all(
        vec![
            (widens(), falls(), (0, 0.3), (1, 0.3), 1_697.409_060),
            (widens(), falls(), (0, 2.0), (1, 2.0), 2_107.703_296),
            (widens(), rises(), (1, 0.3), (1, 0.3), 1_967.200_388),
            (widens(), rises(), (1, 1.0), (1, 1.0), 2_093.087_581),
            (narrows(), falls(), (2, 1.0), (2, 1.0), 1_638.129_630),
        ],
        false,
    );
}

/// The roof's run draws back along the one before it and out past the wall's ridge at x = -2, 0.2965 of the way along. Stopped
/// there it would keep to the plane of the wall's slanted run, a fin of 0.0862 more: 1706.1374. The wall moved first takes its
/// ridge out of the way.
#[test]
fn two_runs_moved_alike_past_a_ridge_do_not_stop_in_silence() {
    let dips = vec![[-20., 10.], [-1., 8.5], [1., 8.6], [12., 10.]];
    all(
        vec![(narrows(), dips, (1, 0.3), (1, 0.3), 1_706.051_191)],
        true,
    );
}

/// The moves as before were wrong here, 2064.79833, 1811.50668 and 2123.84707: to stop must not hand such a body on without a
/// word. In the first two the edge at the corner that closes first is taken alone (#4587), and both build. The third is right by hand or refused
/// by name.
#[test]
fn a_wrong_body_as_before_is_not_handed_on_where_a_move_stops() {
    let rises = vec![[-15., 8.], [-1., 8.], [1., 11.], [10., 11.]];
    let dips = vec![[-20., 10.], [-1., 8.5], [1., 8.6], [12., 10.]];
    for (wall, roof, i, j, hand, builds) in [
        (widens(), rises, (1, 1.0), (1, 0.3), 2_070.640_12, true),
        (widens(), falls(), (0, 1.0), (1, 0.3), 1_818.706_61, true),
        (widens(), dips, (1, 1.0), (2, 1.0), 2_123.868_28, false),
    ] {
        let (want, _) = by_hand(lines(&wall, i), lines(&roof, j));
        assert!((want - hand).abs() < 1e-4, "{want}");
        let body = bar(&wall, &roof);
        let asks = [
            (face(&body, &wall, i.0, Vec3::Y, 1.0), i.1),
            (face(&body, &roof, j.0, Vec3::Z, 1.0), j.1),
        ];
        for asks in [asks, [asks[1], asks[0]]] {
            let asks = asks.map(|(f, d)| (f, Length::from_mm(d)));
            let made = run(Proofs::Sample, |cx| {
                offset_faces_with(&body, &asks, Join::Extend, PastEnd::Stop, cx)
            });
            match made {
                Ok(made) => assert!((vol(&made.body) - want).abs() < 1e-3, "{}", vol(&made.body)),
                Err(e) => assert!(!builds && format!("{e:?}").contains("PastFold"), "{e:?}"),
            }
        }
    }
}

/// A roof that falls by 1.5 on a short run.
fn steps_down() -> Prof {
    vec![[-20., 10.], [-0.3, 10.], [0., 8.5], [12., 8.5]]
}

/// The two moved faces share an edge, or come to, and one of its ends goes on past the next fold as well (#4587).
/// What the planes round the old edge enclosed was counted wrong, without a word: 1847.6761 for the first bar.
#[test]
fn two_runs_moved_alike_go_past_a_fold_between_them() {
    let rises = || vec![[-20., 8.], [-1., 8.], [1., 11.], [12., 11.]];
    for (wall, roof, i, j, want) in [
        (widens(), falls(), (0, 1.0), (1, 1.0), 1_852.633_150),
        (widens(), rises(), (1, 2.0), (1, 2.0), 2_324.925_272),
    ] {
        let (hand, _) = by_hand(lines(&wall, i), lines(&roof, j));
        assert!((hand - want).abs() < 1e-4, "{i:?} {j:?}: {hand}, {want}");
        moves(&wall, &roof, i, j, false);
    }
}

/// The same by two distances: 1874.8501 came out (#4587).
#[test]
fn two_runs_moved_unlike_go_past_a_fold_between_them() {
    let (wall, roof, i, j) = (widens(), falls(), (0, 1.49), (1, 0.01));
    let (hand, _) = by_hand(lines(&wall, i), lines(&roof, j));
    assert!((hand - 1_898.512_719).abs() < 1e-4, "{hand}");
    moves(&wall, &roof, i, j, false);
}

/// The roof of #4799: it falls and rises again, so that the corner of the wall comes past two folds.
fn dips_between() -> Prof {
    vec![[-20., 9.], [-5., 9.], [-2., 6.], [2., 10.], [12., 10.]]
}

/// The bar, and the pocket of its shape in a block, with the way out of each and its volume.
fn bar_and_pocket(wall: &Prof, roof: &Prof, want: f64) -> [(Brep, f64, f64); 2] {
    let bar = bar(wall, roof);
    let stands = Frame::new(Point3::new(-15., -10., -10.), Vec3::Z, Vec3::X).unwrap();
    let size = [35., 50., 40.].map(Length::from_mm);
    let pocket = run(Proofs::Prove, |cx| {
        let block = scx_make::block(&stands, size, cx).unwrap().body;
        boolean(&block, &bar, BooleanOp::Subtract, cx).unwrap().body
    });
    [(bar, 1.0, want), (pocket, -1.0, 70_000.0 - want)]
}

/// Run `i` of the wall out by `d` and, where given, run `j` of the roof, in one call, in either order and both modes:
/// by hand, the corners too. With each of the other two ways past an end it is that, or refused by name, or has a
/// warning that the wall stopped or that the end is not decided: never another volume without a word.
fn goes_past(wall: &Prof, roof: &Prof, i: (usize, f64), j: Option<(usize, f64)>, want: f64) {
    let (hand, corners) = by_hand(lines(wall, i), lines(roof, j.unwrap_or((0, 0.0))));
    assert!((hand - want).abs() < 1e-5, "{i:?} {j:?}: {hand}, {want}");
    for (body, into, want) in bar_and_pocket(wall, roof, want) {
        let mut asks = vec![(face(&body, wall, i.0, Vec3::Y, into), i.1)];
        asks.extend(j.map(|j| (face(&body, roof, j.0, Vec3::Z, into), j.1)));
        for _ in 0..asks.len() {
            asks.rotate_left(1);
            let asks: Vec<_> = (asks.iter())
                .map(|&(f, d)| (f, Length::from_mm(into * d)))
                .collect();
            for p in [Proofs::Prove, Proofs::Sample] {
                for end in [PastEnd::AsBefore, PastEnd::Stop, PastEnd::CutThrough] {
                    let said = format!("{into} {p:?} {end:?} {i:?} {j:?}");
                    let made = run(p, |cx| {
                        let made = offset_faces_with(&body, &asks, Join::Extend, end, cx)?;
                        let clean = check(&made.body, cx, Scope::Full).unwrap().is_clean();
                        assert!(clean, "{said}");
                        Ok::<_, OffsetError>(made)
                    });
                    let made = match made {
                        Ok(made) => made,
                        Err(e) => {
                            let named = matches!(e.kind(), ErrorKind::Refused);
                            assert!(named && end != PastEnd::AsBefore, "{said}: {e:?}");
                            continue;
                        }
                    };
                    let got = vol(&made.body);
                    let said_so = |w: &Warning| {
                        matches!(
                            w.kind,
                            WarningKind::EndNotDecided | WarningKind::StoppedAtEnd { .. }
                        )
                    };
                    if end != PastEnd::AsBefore && made.report.warnings.iter().any(said_so) {
                        continue;
                    }
                    assert!((got - want).abs() < 1e-5, "{said}: {got} for {want}");
                    for c in &corners {
                        let near = made.body.vertices().map(|v| v.point().distance(*c));
                        let near = near.fold(f64::INFINITY, f64::min);
                        assert!(near < 2e-5, "{said}: no corner at {c:?}, {near} off");
                    }
                }
            }
        }
    }
}

/// The corner of the slanted wall goes past none, one and two folds of the roof. The edge behind the second fold
/// closes only once the one before it has flipped, and was left running backwards: 2214.2531 came out for the last
/// (#4799).
#[test]
fn a_walls_corner_goes_past_two_folds() {
    for (wall, roof, want) in [
        (0.2, 1.0, 1_933.661_059),
        (0.5, 1.0, 1_969.801_383),
        (1.0, 1.0, 2_040.773_687),
        (2.215_106_8, 1.0, 2_276.916_597),
    ] {
        goes_past(&widens(), &dips_between(), (1, wall), Some((2, roof)), want);
    }
}

/// It stops on the second fold: the edge between the two has no length then, and the corner is the fold's. 2001.6478
/// came out for the first, 1970.8580 for the last. The zone or a thousandth of a millimetre short of it that edge is
/// left, or squeezed out, and as far past it it flips: the volumes meet without a jump.
#[test]
fn a_walls_corner_stops_on_the_second_fold() {
    // How far the wall goes for its corner to come from x = 0 to this.
    let to = |x: f64| -0.15 * x / 1.0225_f64.sqrt();
    for (at, roof, want) in [
        (-5.0, 1.0, 2_002.250_508),
        (-5.0 + 1e-5, 1.0, 2_002.250_298),
        (-5.0 - 1e-5, 1.0, 2_002.250_717),
        (-4.999, 1.0, 2_002.229_560),
        (-5.001, 1.0, 2_002.271_457),
        (-5.0, 0.3, 1_971.941_424),
    ] {
        goes_past(
            &widens(),
            &dips_between(),
            (1, to(at)),
            Some((2, roof)),
            want,
        );
    }
}

/// The level wall goes out past the second fold by a hair: the new edge there is as short as the old one, and all four
/// faces meet in the fold's corner. 2081.6474 came out.
#[test]
fn a_walls_corner_goes_a_hair_past_the_second_fold() {
    let right = vec![[-20., 10.], [-1., 10.], [2., 6.], [5., 9.], [12., 9.]];
    for (wall, want) in [(0.75, 2_082.343_750), (0.750_001_5, 2_082.344_037)] {
        goes_past(&widens(), &right, (0, wall), Some((1, 1.0)), want);
    }
}

/// The slanted wall goes in past both folds, with the default, which stops at the ends of the faces beside it: what
/// stands over the plane of the roof's rising run, between where the wall was and where it is, stays. By hand that is
/// 5.197049 more than the wall that goes on. The level run of the roof goes out, which was refused, or in.
#[test]
fn a_wall_that_stops_leaves_what_lies_past_two_folds() {
    let wall = vec![[-15., 8.], [0., 8.], [10., 6.5]];
    for (roof, want) in [(1.0, 1_647.886_869), (-1.0, 1_550.415_868)] {
        for (body, into, want) in bar_and_pocket(&wall, &dips_between(), want) {
            let asks = [
                (face(&body, &wall, 1, Vec3::Y, into), -into),
                (face(&body, &dips_between(), 3, Vec3::Z, into), into * roof),
            ]
            .map(|(f, d)| (f, Length::from_mm(d)));
            for p in [Proofs::Prove, Proofs::Sample] {
                let said = format!("{into} {p:?} {roof}");
                let made = run(p, |cx| {
                    let made =
                        offset_faces_with(&body, &asks, Join::Extend, PastEnd::Stop, cx).unwrap();
                    assert!(
                        check(&made.body, cx, Scope::Full).unwrap().is_clean(),
                        "{said}"
                    );
                    made
                });
                let got = vol(&made.body);
                assert!((got - want).abs() < 1e-5, "{said}: {got} for {want}");
                let stopped = |w: &Warning| matches!(w.kind, WarningKind::StoppedAtEnd { .. });
                assert!(made.report.warnings.iter().any(stopped), "{said}");
            }
        }
    }
}

/// The level run of the roof behind both folds moves, and the two faces at the first edge stay: this was refused.
#[test]
fn a_walls_corner_goes_past_two_folds_between_faces_that_stay() {
    let (wall, by) = ((1, 2.215_106_8), (0, 1.0));
    goes_past(&widens(), &dips_between(), wall, Some(by), 2_307.187_231);
}

/// A face beside the moved wall runs on past the first fold, a lip, and that is said (D188): the roof's rising run over
/// a wall that goes in, also with the roof's level run out, and the roof's last run over a fall before it, a little
/// higher itself. A move saved before there was a choice keeps it. By hand it is the move without the lip, and the
/// lip's width times its height over x.
#[test]
fn a_lip_past_the_first_fold_is_kept() {
    let leans_in = || vec![[-15., 8.], [0., 8.], [10., 6.5]];
    let rises = || vec![[-20., 8.], [-1., 8.], [1., 11.], [12., 11.]];
    for (wall, roof, i, j, without, lip) in [
        (
            leans_in(),
            dips_between(),
            (1, -1.0),
            (0, 0.0),
            1_597.298_726,
            5.197_049,
        ),
        (
            leans_in(),
            dips_between(),
            (1, -1.0),
            (0, 1.0),
            1_673.176_923,
            5.318_851,
        ),
        (
            narrows(),
            rises(),
            (2, 1.49),
            (2, 0.01),
            1_839.460_167,
            1.903_731,
        ),
    ] {
        let (hand, _) = by_hand(lines(&wall, i), lines(&roof, j));
        assert!((hand - without).abs() < 1e-5, "{i:?} {j:?}: {hand}");
        for (body, into, want) in bar_and_pocket(&wall, &roof, without + lip) {
            let mut asks = vec![(face(&body, &wall, i.0, Vec3::Y, into), i.1)];
            if j.1 != 0.0 {
                asks.push((face(&body, &roof, j.0, Vec3::Z, into), j.1));
            }
            let asks: Vec<_> = (asks.iter())
                .map(|&(f, d)| (f, Length::from_mm(into * d)))
                .collect();
            for p in [Proofs::Prove, Proofs::Sample] {
                let end = PastEnd::AsBefore;
                let made = run(p, |cx| {
                    offset_faces_with(&body, &asks, Join::Extend, end, cx).unwrap()
                });
                let (got, said) = (vol(&made.body), format!("{into} {p:?} {i:?} {j:?}"));
                assert!((got - want).abs() < 1e-5, "{said}: {got} for {want}");
                let on = |w: &Warning| matches!(w.kind, WarningKind::EndRunsOn { .. });
                assert!(made.report.warnings.iter().any(on), "{said}");
            }
        }
    }
}

/// Forty grants short of the whole cost all end as that, and a stop that is set is heard.
#[test]
fn a_short_grant_past_two_folds_is_no_answer() {
    let (wall, roof) = (widens(), dips_between());
    let body = bar(&wall, &roof);
    let asks = [
        (face(&body, &wall, 1, Vec3::Y, 1.0), 2.215_106_8),
        (face(&body, &roof, 2, Vec3::Z, 1.0), 1.0),
    ]
    .map(|(f, d)| (f, Length::from_mm(d)));
    let goes = |grant: u64, stop: &Stop| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = settings.with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        offset_faces_with(&body, &asks, Join::Extend, PastEnd::AsBefore, &mut cx)
            .map(|m| m.report.work)
    };
    let whole = goes(u64::MAX, &Stop::new()).unwrap();
    for part in 0..40 {
        let got = goes(whole * part / 40, &Stop::new());
        let spent = matches!(&got, Err(e) if e.kind() == ErrorKind::Exhausted);
        assert!(spent, "{part} of 40 parts of {whole}: {got:?}");
    }
    let stop = Stop::new();
    stop.set();
    let got = goes(u64::MAX, &stop);
    assert!(
        matches!(&got, Err(e) if e.kind() == ErrorKind::Cancelled),
        "{got:?}"
    );
}

/// Both faces by the same distance as one direct move, which was refused. The space the wall sweeps reaches no further
/// than the faces beside it, and never stands in for the move past the second fold.
#[test]
fn a_direct_move_goes_past_two_folds() {
    let (wall, roof) = (widens(), dips_between());
    for (body, into, want) in bar_and_pocket(&wall, &roof, 2_040.773_687) {
        let two = [
            face(&body, &wall, 1, Vec3::Y, into),
            face(&body, &roof, 2, Vec3::Z, into),
        ];
        for p in [Proofs::Prove, Proofs::Sample] {
            for end in [PastEnd::AsBefore, PastEnd::Stop, PastEnd::CutThrough] {
                let made = run(p, |cx| {
                    let by = Motion::Offset(Length::from_mm(into));
                    direct::move_faces_with(&body, &two, by, end, cx)
                });
                let said = format!("{into} {p:?} {end:?}");
                match made {
                    Ok(made) => {
                        let got = vol(&made.body);
                        assert!((got - want).abs() < 1e-5, "{said}: {got} for {want}");
                    }
                    Err(e) => {
                        let named = matches!(e.kind(), ErrorKind::Refused);
                        assert!(named && end != PastEnd::AsBefore, "{said}: {e:?}");
                    }
                }
            }
        }
    }
}

/// Past three folds, and past two the other way: the level wall out, and the slanted one in.
#[test]
fn a_walls_corner_goes_past_three_folds_and_back() {
    let three = vec![
        [-20., 10.],
        [-7., 10.],
        [-4., 7.],
        [-2., 8.],
        [2., 11.],
        [12., 11.],
    ];
    for (wall, want) in [(1.5, 2_299.460_197), (2.215_106_8, 2_461.009_394)] {
        goes_past(&widens(), &three, (1, wall), Some((3, 0.3)), want);
    }
    let right = vec![[-20., 10.], [-1., 10.], [2., 6.], [5., 9.], [12., 9.]];
    for (i, j, want) in [
        ((0, 1.0), (1, 1.0), 2_131.982_143),
        ((1, -1.0), (1, -1.0), 1_815.596_704),
    ] {
        goes_past(&widens(), &right, i, Some(j), want);
    }
}

/// `body` less the outline, up through all of it.
fn less(body: &Brep, outline: Vec<Segment>) -> Brep {
    run(Proofs::Prove, |cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let [a, b] = [-60.0, 60.0].map(Length::from_mm);
        let tool = extrude(&region, &Frame::WORLD, Span::new(a, b), cx).unwrap();
        boolean(body, &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The same with a round hole in a far corner, and with a far upright edge rounded (#4587): neither is a body of
/// planes any more, and nothing of either is near the move.
#[test]
fn a_round_face_elsewhere_changes_nothing() {
    let rises = || vec![[-20., 8.], [-1., 8.], [1., 11.], [12., 11.]];
    // How high the bar stands at its far corner.
    for (roof, i, j, high) in [
        (falls(), (0, 1.0), (1, 1.0), 10.0),
        (falls(), (0, 1.49), (1, 0.01), 10.0),
        (rises(), (1, 2.0), (1, 2.0), 8.0),
        (dips_between(), (1, 2.215_106_8), (2, 1.0), 9.0),
    ] {
        let wall = widens();
        let (want, _) = by_hand(lines(&wall, i), lines(&roof, j));
        let bar = bar(&wall, &roof);
        let stands = Frame::new(Point3::new(-15., -10., -10.), Vec3::Z, Vec3::X).unwrap();
        let size = [35., 50., 40.].map(Length::from_mm);
        let pocket = run(Proofs::Prove, |cx| {
            let block = scx_make::block(&stands, size, cx).unwrap().body;
            boolean(&block, &bar, BooleanOp::Subtract, cx).unwrap().body
        });
        // The far corner, and the way from it into the body.
        for (body, into, want, at, way, high) in [
            (&bar, 1.0, want, [-15.0, 0.0], 1.0, high),
            (&pocket, -1.0, 70_000.0 - want, [20.0, 40.0], -1.0, 40.0),
        ] {
            let p = |x: f64, y: f64| Point2::new(at[0] + way * x, at[1] + way * y);
            let hole = vec![Segment::circle(p(3.0, 3.0), 1.0, Sense::Forward)];
            let corner = vec![
                Segment::line(p(-1.0, -1.0), p(1.0, -1.0)),
                Segment::line(p(1.0, -1.0), p(1.0, 0.0)),
                Segment::arc(p(1.0, 1.0), p(1.0, 0.0), p(0.0, 1.0), Sense::Reversed),
                Segment::line(p(0.0, 1.0), p(-1.0, 1.0)),
                Segment::line(p(-1.0, 1.0), p(-1.0, -1.0)),
            ];
            let quarter = core::f64::consts::FRAC_PI_4;
            for (what, tool, gone) in [
                ("hole", hole, 4.0 * quarter * high),
                ("round", corner, (1.0 - quarter) * high),
            ] {
                let body = less(body, tool);
                let (f, g) = (
                    face(&body, &wall, i.0, Vec3::Y, into),
                    face(&body, &roof, j.0, Vec3::Z, into),
                );
                let asks = [(f, i.1), (g, j.1)].map(|(f, d)| (f, Length::from_mm(into * d)));
                for p in [Proofs::Prove, Proofs::Sample] {
                    let said = format!("{what} {into} {p:?} {i:?} {j:?}");
                    let got = run(p, |cx| {
                        let made =
                            offset_faces_with(&body, &asks, Join::Extend, PastEnd::AsBefore, cx);
                        let made = made.unwrap_or_else(|e| panic!("{said}: {e:?}")).body;
                        assert!(check(&made, cx, Scope::Full).unwrap().is_clean(), "{said}");
                        vol(&made)
                    });
                    let want = want - gone;
                    assert!((got - want).abs() < 1e-3, "{said}: {got} for {want}");
                }
            }
        }
    }
}

/// A fold of the roof ends where the wall folds: four faces meet there, with two convex edges and two hollow ones.
/// Moved, the corner parts along an edge of two opposite faces, and nothing at it tells which two (#3737 asks the
/// same of a wall and a roof): the move is refused by name, as that of either face alone is. A bevel that nobody asked
/// for stood there, without a word: 2015.7854, 2209.5028 and 1574.7778 came out (#4587).
#[test]
fn two_folds_that_end_at_one_corner_are_refused_by_name() {
    let (wall, roof) = (widens(), steps_down());
    let bar = bar(&wall, &roof);
    let stands = Frame::new(Point3::new(-15., -10., -10.), Vec3::Z, Vec3::X).unwrap();
    let size = [35., 50., 40.].map(Length::from_mm);
    let pocket = run(Proofs::Prove, |cx| {
        let block = scx_make::block(&stands, size, cx).unwrap().body;
        boolean(&block, &bar, BooleanOp::Subtract, cx).unwrap().body
    });
    for (body, into) in [(&bar, 1.0), (&pocket, -1.0)] {
        let two = [
            face(body, &wall, 0, Vec3::Y, into),
            face(body, &roof, 2, Vec3::Z, into),
        ];
        for by in [0.3, 1.0, -2.0] {
            let by = Length::from_mm(into * by);
            let asks = two.map(|f| (f, by));
            for p in [Proofs::Prove, Proofs::Sample] {
                for end in [PastEnd::AsBefore, PastEnd::Stop, PastEnd::CutThrough] {
                    let offset = run(p, |cx| {
                        offset_faces_with(body, &asks, Join::Extend, end, cx).map(|m| m.body)
                    });
                    let moved = run(p, |cx| {
                        let by = Motion::Offset(by);
                        direct::move_faces_with(body, &two, by, end, cx).map(|m| m.body)
                    });
                    for made in [offset, moved] {
                        let named = |e: &OffsetError| {
                            matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
                        };
                        let declined = made.as_ref().is_err_and(named);
                        let made = made.map(|b| vol(&b));
                        assert!(declined, "{into} {by:?} {p:?} {end:?}: {made:?}");
                    }
                }
            }
        }
    }
}

/// Every order of `all`.
fn orders<T: Copy>(all: &[T]) -> Vec<Vec<T>> {
    let Some((&first, rest)) = all.split_first() else {
        return vec![Vec::new()];
    };
    let mut out = Vec::new();
    for order in orders(rest) {
        for at in 0..=order.len() {
            let mut order = order.clone();
            order.insert(at, first);
            out.push(order);
        }
    }
    out
}

/// Runs of one outline by number, each with its distance outward.
type Moved<'a> = &'a [(usize, f64)];

/// Runs of the wall and runs of the roof moved in one call, in every order, on the bar and the pocket of its shape, and with
/// `nets` on spline copies of both, proved and sampled, each of `ways`: the volume `want` and the corners by hand.
fn together(
    (wall, roof): (&Prof, &Prof),
    (i, j): (Moved, Moved),
    want: f64,
    (ways, nets): (&[PastEnd], bool),
) {
    let out = |p: &Prof, moved: Moved| {
        let mut l = lines(p, (0, 0.0));
        for &(run, d) in moved {
            l[run][1] += d * (1.0 + l[run][0] * l[run][0]).sqrt();
        }
        l
    };
    let (hand, corners) = by_hand(out(wall, i), out(roof, j));
    assert!((hand - want).abs() < 1e-5, "{i:?} {j:?}: {hand}, {want}");
    let bar = bar(wall, roof);
    let stands = Frame::new(Point3::new(-15., -10., -10.), Vec3::Z, Vec3::X).unwrap();
    let size = [35., 50., 40.].map(Length::from_mm);
    let pocket = run(Proofs::Prove, |cx| {
        let block = scx_make::block(&stands, size, cx).unwrap().body;
        boolean(&block, &bar, BooleanOp::Subtract, cx).unwrap().body
    });
    for (body, into, want) in [(&bar, 1.0, want), (&pocket, -1.0, 70_000.0 - want)] {
        let walls = (i.iter()).map(|&(run, d)| (face(body, wall, run, Vec3::Y, into), d));
        let roofs = (j.iter()).map(|&(run, d)| (face(body, roof, run, Vec3::Z, into), d));
        let asks: Vec<(FaceId, f64)> = walls.chain(roofs).collect();
        let on_nets = nets.then(|| ("nets", on_nets(body)));
        for (on, body) in [("flat", body.clone())].into_iter().chain(on_nets) {
            for asks in orders(&asks) {
                for p in [Proofs::Prove, Proofs::Sample] {
                    for &way in ways {
                        let said = format!("{on} {into} {p:?} {asks:?} {way:?}");
                        let asks: Vec<_> = (asks.iter())
                            .map(|&(f, d)| (f, Length::from_mm(into * d)))
                            .collect();
                        let made = run(p, |cx| {
                            let made = offset_faces_with(&body, &asks, Join::Extend, way, cx);
                            let made = made.unwrap_or_else(|e| panic!("{said}: {e:?}")).body;
                            let whole = check(&made, cx, Scope::Full).unwrap();
                            assert!(whole.is_clean(), "{said}");
                            made
                        });
                        let got = vol(&made);
                        assert!((got - want).abs() < 1e-4, "{said}: {got} for {want}");
                        for c in &corners {
                            let near = made.vertices().map(|v| v.point().distance(*c));
                            let near = near.fold(f64::INFINITY, f64::min);
                            assert!(near < 1e-5, "{said}: no corner at {c:?}, {near} off");
                        }
                    }
                }
            }
        }
    }
}

const EVERY: [PastEnd; 3] = [PastEnd::Stop, PastEnd::CutThrough, PastEnd::AsBefore];

/// The wall goes out by 1.2 while both roof runs at the valley go up: its corner passes the valley, in every order of the
/// three. 1863.451274 came out, without a word: the slant went on down to the floor. By less, the corner passes the
/// valley and stays over the floor on that slant, or doesn't reach the valley.
#[test]
fn a_wall_goes_out_past_a_valley_whose_runs_both_move() {
    for (wall, roofs, want) in [
        (1.2, vec![(1, 0.3), (2, 0.25)], 1_876.509_902),
        (1.2, vec![(1, 0.25), (2, 0.25)], 1_874.156_585),
        (0.5, vec![(1, 0.3), (2, 0.25)], 1_749.776_812),
        (0.3, vec![(1, 0.3), (2, 0.25)], 1_716.717_357),
        (0.1, vec![(1, 0.3), (2, 0.25)], 1_685.068_671),
    ] {
        let (profiles, moves) = ((&widens(), &falls()), (&[(0, wall)][..], &roofs[..]));
        // Every choice and the spline copies on the first only: this takes long.
        let first = (wall, roofs[0].1) == (1.2, 0.3);
        let ways = if first { &EVERY[..] } else { &EVERY[..1] };
        together(profiles, moves, want, (ways, first));
    }
}

/// With the run before them going up too.
#[test]
fn a_wall_goes_out_past_a_valley_as_the_whole_roof_goes_up() {
    let roofs = [(0, 0.25), (1, 0.25), (2, 0.25)];
    let (profiles, moves) = ((&widens(), &falls()), (&[(0, 1.2)][..], &roofs[..]));
    together(profiles, moves, 1_906.860_879, (&[PastEnd::Stop], false));
}

/// The roof's slanted run goes out past the wall's ridge, and the wall's run past that ridge bounds it there. To cut through is
/// to end on that one. It was refused, and the refusal named the other choice, which is refused there too.
#[test]
fn a_cut_through_past_a_ridge_ends_on_the_next_run() {
    let rises = vec![[-15., 8.], [-1., 8.], [1., 11.], [10., 11.]];
    let dips = vec![[-20., 10.], [-1., 8.5], [1., 8.6], [12., 10.]];
    for (roof, by, want) in [
        (&rises, 1.0, 1_769.516_096),
        (&rises, 2.0, 1_855.782_192),
        (&dips, 0.3, 1_706.051_191),
    ] {
        let moves = (&[(1, by)][..], &[(1, by)][..]);
        let ways = [PastEnd::CutThrough, PastEnd::AsBefore];
        // The two others are refused on spline copies, as before there was a choice (`EdgeVanishes`).
        together((&narrows(), roof), moves, want, (&ways, by < 1.0));
    }
}
