// Written for solidcorex. Apache-2.0.
//! A closed hollow that stands clear, moved until one of its corners meets a pocket's corner, edge or side at
//! a point (row `PF9487`). Corner on corner the two become one vertex, and the pinch is said, as the pin does;
//! on an edge or a side nothing can join them, and the move is refused by what meets.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, SQRT_2};

use scx_boolean::BooleanError;
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_check::{Class, Finding, Scope};
use scx_curve::Curve;
use scx_local::{LocalError, Motion};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, direct, offset_faces};
use scx_ssi::SsiError;
use scx_surface::SurfaceKind;

use crate::sc_b11::{block, cut, face_at, mm, vol};

/// The resolution.
const Z: f64 = 1e-5;
type Block = ([f64; 3], [f64; 3]);
/// The pocket, its lowest inside corner at (7, 4, 5), in a block 33 x 27 x 9.
const POCKET: Block = ([7., -5., 5.], [11., 4., 20.]);
/// A hollow one short of that corner, and the volume less both.
const HOLLOW: Block = ([4.; 3], [6., 8., 5.]);
const LEFT: f64 = 33. * 27. * 9. - 64. - 8.;

fn run<T>(proofs: Proofs, promote: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made((lo, hi): Block) -> Brep {
    block(lo, [0, 1, 2].map(|i| hi[i] - lo[i]))
}

fn less(cuts: &[Brep]) -> Brep {
    let stock = made(([0.; 3], [33., 27., 9.]));
    cuts.iter().fold(stock, |b, c| cut(&b, c))
}

fn put(b: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(by, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// `b` as it is, turned, far out, and on nets read as planes and not; each has the ids of `b`.
fn forms(b: &Brep) -> [(&'static str, Brep, bool); 5] {
    let axis = Vec3::new(1., 2., 3.) * (1. / 14_f64.sqrt());
    let turn = Affine::rotation(Point3::new(3., -7., 11.), axis, 0.7).unwrap();
    let far = Affine::translation(Vec3::new(3000., -7000., 5000.));
    let net = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    [
        ("planes", b.clone(), true),
        ("turned", put(b, &turn), true),
        ("far", put(b, &far), true),
        ("nets", net.clone(), true),
        ("nets kept", net, false),
    ]
}

type Told = Result<(Brep, Vec<Warning>), OffsetError>;

/// `f` moved out by `d`, by both operations and in both modes.
fn moves(b: &Brep, f: FaceId, d: f64, promote: bool) -> Vec<(String, Told)> {
    let mut all = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let offset = run(proofs, promote, |cx| {
            offset_faces(b, &[(f, mm(d))], Join::Extend, cx)
                .map(|d| (d.body.clone(), d.warnings().to_vec()))
        });
        all.push((format!("offset {d} {proofs:?}"), offset));
        let moved = run(proofs, promote, |cx| {
            direct::move_faces(b, &[f], Motion::Offset(mm(d)), cx)
                .map(|d| (d.body.clone(), d.warnings().to_vec()))
        });
        all.push((format!("move {d} {proofs:?}"), moved));
    }
    all
}

fn found(b: &Brep) -> Vec<Finding> {
    let c = run(Proofs::Prove, true, |cx| {
        scx_check::check(b, cx, Scope::Full)
    })
    .unwrap();
    assert_eq!(c.class, Class::Solid);
    c.list
}

/// Whether `e` is the cut's refusal of two nets whose crossing it cannot read.
const fn is_unread_crossing(e: &OffsetError) -> bool {
    use scx_boolean::BooleanUnsupported::SsiPair;
    let (OffsetError::Boolean(e) | OffsetError::Local(LocalError::Boolean(e))) = e else {
        return false;
    };
    matches!(
        e,
        BooleanError::Unsupported(SsiPair {
            kinds: [SurfaceKind::Nurbs, SurfaceKind::Nurbs],
            cause: SsiError::Unresolved { .. },
            ..
        })
    )
}

#[track_caller]
fn holds(name: &str, b: &Brep, want: f64) {
    let v = vol(b);
    assert!((v - want).abs() < 1e-9 * want, "{name}: {v} for {want}");
}

const fn is_pinch(w: &Warning) -> bool {
    matches!(w.kind, WarningKind::Pinched { .. })
}

/// `t` is the body of volume `want` that touches itself at one vertex, and says so.
#[track_caller]
fn pinched(name: &str, t: Told, want: f64) -> Brep {
    let (b, said) = t.unwrap_or_else(|e| panic!("{name}: {e:?}"));
    holds(name, &b, want);
    let all = found(&b);
    let [Finding::VertexNotManifold { vertex, pieces: 2 }] = all[..] else {
        panic!("{name}: {all:?}");
    };
    assert_eq!(b.vertices().count(), 23, "{name}");
    let at = |w: &Warning| is_pinch(w) && w.entity == Entity::Vertex(vertex);
    assert_eq!(said.iter().filter(|w| at(w)).count(), 1, "{name}: {said:?}");
    b
}

/// What of the input the refusal `t` says meets.
#[track_caller]
fn meets(name: &str, t: Told) -> [Option<Entity>; 2] {
    match t {
        Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            cause: Some(TopologyCause::ShellsMeet { on }),
            ..
        })) => on,
        // a line has the name of the two edges that run along each other (row PF9302)
        Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            cause: Some(TopologyCause::EdgesMeet { edges }),
            ..
        })) => edges.map(|e| e.map(Entity::Edge)),
        Err(e) => panic!("{name}: {e:?}"),
        Ok((b, _)) => panic!("{name}: built {}", vol(&b)),
    }
}

/// The hollow's side moved to `s` past the pocket's corner, drawn in either order.
#[test]
fn a_hollow_s_corner_on_a_pocket_s_corner_is_one_vertex() {
    for cuts in [[HOLLOW, POCKET], [POCKET, HOLLOW]] {
        let b = less(&cuts.map(made));
        let f = face_at(&b, [6., 6., 4.5]);
        for (form, b, promote) in forms(&b) {
            for s in [-0.5, -5. * Z, -2. * Z] {
                for (how, t) in moves(&b, f, -1. - s, promote) {
                    let name = format!("{form}, {how}");
                    let (b, said) = t.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    holds(&name, &b, LEFT - 4. * (1. + s));
                    assert!(found(&b).is_empty(), "{name}");
                    assert!(!said.iter().any(is_pinch), "{name}: {said:?}");
                    assert_eq!(b.vertices().count(), 24, "{name}");
                }
            }
            for s in [-0.5 * Z, 0., 0.5 * Z] {
                for (how, t) in moves(&b, f, -1. - s, promote) {
                    pinched(&format!("{form}, {how}"), t, LEFT - 4. * (1. + s));
                }
            }
        }
        // past the corner the hollow runs along the pocket's edge
        for s in [2. * Z, 0.3] {
            for (how, t) in moves(&b, f, -1. - s, true) {
                if how.starts_with("offset") {
                    let on = meets(&how, t);
                    let edges = on.iter().all(|e| matches!(e, Some(Entity::Edge(_))));
                    assert!(edges || s < 0.3, "{how}: {on:?}");
                } else {
                    assert!(t.is_err(), "{how}");
                }
            }
        }
    }
}

/// The pinched body goes on: the hollow's side back again, a face of the block, and a cut elsewhere.
#[test]
fn the_pinched_body_goes_on() {
    let b = less(&[HOLLOW, POCKET].map(made));
    let f = face_at(&b, [6., 6., 4.5]);
    for (how, t) in moves(&b, f, -1., true) {
        let b = pinched(&how, t, LEFT - 4.);
        for (back, t) in moves(&b, f, 0.5, true) {
            let name = format!("{how}, {back}");
            if back.starts_with("offset") {
                // two vertices again
                let (b, _) = t.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                holds(&name, &b, LEFT - 2.);
                assert!(found(&b).is_empty(), "{name}");
                assert_eq!(b.vertices().count(), 24, "{name}");
            } else {
                // the direct move keeps a corner's faces together
                let e = t.expect_err(&name);
                assert!(
                    format!("{e:?}").contains("GapDoesNotClose"),
                    "{name}: {e:?}"
                );
            }
        }
        let end = face_at(&b, [33., 13., 4.]);
        for (on, t) in moves(&b, end, 1., true) {
            let (b, _) = t.unwrap_or_else(|e| panic!("{how}, {on}: {e:?}"));
            holds(&on, &b, LEFT - 4. + 243.);
            let all = found(&b);
            assert!(
                matches!(all[..], [Finding::VertexNotManifold { pieces: 2, .. }]),
                "{how}, {on}: {all:?}"
            );
        }
        let holed = cut(&b, &made(([20., 10., -1.], [22., 12., 10.])));
        holds(&how, &holed, LEFT - 4. - 36.);
        assert_eq!(found(&holed).len(), 1, "{how}");
    }
}

/// Two of the hollow's corners on the corners of two pockets at once: refused.
#[test]
fn two_corners_at_once_are_refused() {
    let other = ([7., 8., 5.], [11., 30., 20.]);
    let b = less(&[HOLLOW, POCKET, other].map(made));
    let f = face_at(&b, [6., 6., 4.5]);
    for (how, t) in moves(&b, f, -1., true) {
        let on = meets(&how, t);
        assert!(
            on.iter().all(|e| matches!(e, Some(Entity::Vertex(_)))),
            "{how}: {on:?}"
        );
    }
}

/// A body, the side of it moved, its volume, the side's area, and what the corner meets.
type Met<'a> = (
    &'a Brep,
    [f64; 3],
    f64,
    f64,
    &'a dyn Fn(&Option<Entity>) -> bool,
);

/// A hollow turned by 45 degrees, its corner (9, 4) in plan, the top moved up onto the pocket's lower edge; and a
/// box at a slant in the way of the pocket's side.
#[test]
fn a_hollow_s_corner_on_an_edge_or_a_side_is_refused_by_both() {
    let turned = put(
        &made(([8., 3. + SQRT_2, 3.], [10., 5. + SQRT_2, 4.])),
        &Affine::rotation(Point3::new(9., 4. + SQRT_2, 3.), Vec3::Z, PI / 4.).unwrap(),
    );
    let edge = less(&[turned, made(POCKET)]);
    let axis = Vec3::new(1., 0.3, 0.4) * (1. / 1.25_f64.sqrt());
    let loose = put(
        &made(([8.25, 5.25, 6.25], [9.75, 6.75, 7.75])),
        &Affine::rotation(Point3::new(9., 6., 7.), axis, 0.7).unwrap(),
    );
    let low = loose.vertices().map(|v| v.point().y);
    let y = low.fold(f64::INFINITY, f64::min) - 1.;
    let side = less(&[loose, made((POCKET.0, [11., y, 20.]))]);
    let on_edge = |e: &Option<Entity>| matches!(e, Some(Entity::Edge(_)));
    let on_face = |e: &Option<Entity>| matches!(e, Some(Entity::Face(_)));
    let corner = |e: &Option<Entity>| matches!(e, Some(Entity::Vertex(_)));
    let full = 33. * 27. * 9.;
    let cases: [Met<'_>; 2] = [
        (&edge, [9., 4. + SQRT_2, 4.], full - 64. - 4., 4., &on_edge),
        (&side, [9., y, 7.], full - 16. * y - 3.375, 16., &on_face),
    ];
    for (b, at, v, area, met) in cases {
        let f = face_at(b, at);
        for (form, b, promote) in forms(b) {
            for s in [-0.5, -2. * Z] {
                for (how, t) in moves(&b, f, -1. - s, promote) {
                    let name = format!("{form}, {how}");
                    let (b, _) = t.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    holds(&name, &b, v - area * (1. + s));
                    assert!(found(&b).is_empty(), "{name}");
                }
            }
            for s in [-0.5 * Z, 0.] {
                for (how, t) in moves(&b, f, -1. - s, promote) {
                    let name = format!("{form}, {how}");
                    if how.starts_with("offset") {
                        let on = meets(&name, t);
                        assert!(
                            on.iter().any(corner) && on.iter().any(met),
                            "{name}: {on:?}"
                        );
                    } else if let Ok((b, _)) = t {
                        // the direct move's Boolean may hold the corner on the side as a vertex of both
                        holds(&name, &b, v - area * (1. + s));
                        assert!(found(&b).is_empty(), "{name}: {:?}", found(&b));
                    }
                }
            }
        }
    }
}

/// A hollow drawn with its corner on the pocket's edge: that touch is the body's own, and another face moves as
/// it did.
#[test]
fn a_touch_the_body_had_refuses_no_other_move() {
    let turned = put(
        &made(([8., 3. + SQRT_2, 4.], [10., 5. + SQRT_2, 5.])),
        &Affine::rotation(Point3::new(9., 4. + SQRT_2, 3.), Vec3::Z, PI / 4.).unwrap(),
    );
    for cuts in [[turned.clone(), made(POCKET)], [made(POCKET), turned]] {
        let b = less(&cuts);
        for (at, area) in [([33., 13., 4.], 243.), ([9., 0., 2.], 33. * 9. - 16.)] {
            for (how, t) in moves(&b, face_at(&b, at), 1., true) {
                let (b, _) = t.unwrap_or_else(|e| panic!("{at:?}, {how}: {e:?}"));
                holds(&how, &b, 8019. - 64. - 4. + area);
                let all = found(&b);
                assert!(
                    matches!(all[..], [Finding::VertexNotManifold { pieces: 2, .. }]),
                    "{at:?}, {how}: {all:?}"
                );
            }
        }
    }
}

/// `b` scaled by a half about the origin.
fn halved(b: &Brep) -> Brep {
    let half = Affine::uniform_scaling(Point3::new(0., 0., 0.), 0.5).unwrap();
    put(b, &half)
}

/// A body that came with two shells unjoined 0.6 of a zone apart, the hollow's edge along the pocket's from x = 7 to
/// 7.7 (drawn clear at twice the size, then halved): what the full check finds in it already refuses no other move. The hollow made
/// longer, so that the touch is, is refused by the two edges.
#[test]
fn a_touch_the_body_came_with_is_kept_and_not_made_longer() {
    let gap = 0.6 * Z;
    let twice = |(lo, hi): Block| made((lo.map(|x| 2. * x), hi.map(|x| 2. * x)));
    let hollow = ([3., 4. + gap, 4.], [7.7, 8., 5.]);
    let stock = twice(([0.; 3], [33., 27., 9.]));
    let b = halved(&cut(&cut(&stock, &twice(hollow)), &twice(POCKET)));
    let left = 8019. - 64. - 4.7 * (4. - gap);
    holds("as drawn", &b, left);
    let touches = |b: &Brep| {
        let all = found(b);
        let touch = |f: &Finding| matches!(f, Finding::ShellsTouch { .. });
        all.iter().filter(|f| touch(f)).count()
    };
    let base = 4.7 * (4. - gap);
    for (form, b, promote) in forms(&b) {
        if form == "turned" || form == "far" {
            continue;
        }
        let had = touches(&b);
        assert!(had > 0, "{form}");
        for (at, by, more) in [
            ([33., 13., 4.], 1., 243.),
            ([9., 0., 2.], 1., 33. * 9. - 16.),
            ([20., 20., 9.], 1., 33. * 27. - 16.),
            ([5., 6., 4.], -0.5, -0.5 * base),
        ] {
            let f = face_at(&b, at);
            for (how, t) in moves(&b, f, by, promote) {
                let name = format!("{form}, {at:?}, {how}");
                // on nets both cut (Offset Face to ask what the moved face passed), and the cut joins the two hollows
                // along the line, or cannot read it (row PF10335; Offset Face only where the block's top moves)
                let cuts = form.starts_with("nets");
                let (b, _) = match t {
                    Ok(t) => t,
                    Err(e) if cuts && (how.starts_with("move") || at == [20., 20., 9.]) => {
                        assert!(is_unread_crossing(&e), "{name}: {e:?}");
                        continue;
                    }
                    Err(e) => panic!("{name}: {e:?}"),
                };
                holds(&name, &b, left + more);
                let now = touches(&b);
                if cuts && now == 0 {
                    assert!(found(&b).is_empty(), "{name}");
                    assert_eq!(
                        (b.edges().count(), b.vertices().count()),
                        (37, 24),
                        "{name}"
                    );
                } else {
                    assert_eq!(now, had, "{name}");
                }
            }
        }
        // its end from 7.7 to 8.4
        let end = face_at(&b, [7.7, 6., 4.5]);
        for (how, t) in moves(&b, end, -0.7, promote) {
            let name = format!("{form}, {how}");
            if how.starts_with("offset") {
                let on = meets(&name, t);
                let edges = on.iter().all(|e| matches!(e, Some(Entity::Edge(_))));
                assert!(edges, "{name}: {on:?}");
            } else {
                assert!(t.is_err(), "{name}");
            }
        }
    }
}

/// `b` with its edge at `p` a spline of degree two that leaves the line between its ends by `bow` along -x.
fn bowed(b: &Brep, p: [f64; 3], bow: f64) -> Brep {
    let p = Point3::from_array(p);
    let middle = |e: &scx_brep::Edge<'_>| e.start().point().midpoint(e.end().point());
    let e = b.edges().find(|e| middle(e).distance(p) < 1e-3).unwrap();
    let mut d = b.clone().into_draft();
    let EdgeShape::Curve { curve, interval } = &mut d.edge_mut(e.id()).unwrap().shape else {
        panic!("an edge without a curve");
    };
    let (a, z) = (interval.min(), interval.max());
    let mut on = [a, 0.5 * (a + z), z].map(|t| curve.point(t));
    // the curve goes half as far as its middle control
    on[1].x -= 2. * bow;
    let knots = KnotVector::new(2, vec![a, a, a, z, z, z]).unwrap();
    let new = NurbsCurve::new(knots, on.map(|p| [p.x, p.y, p.z]).to_vec(), None).unwrap();
    *curve = Curve::Nurbs(std::sync::Arc::new(new));
    let made = d.finish_unoriented(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// A hollow that runs along the pocket's corner edge a zone and a half to two off it is clear, also where its own edge is
/// a spline: only a touch that is proved is asked about, so every other face still moves. Its side moved onto the line is
/// refused.
#[test]
fn a_near_miss_refuses_no_other_move() {
    for (gap, bow) in [
        (1.5 * Z, 0.),
        (1.5 * Z, 4.5e-6),
        (1.8 * Z, 4.5e-6),
        (2.1 * Z, 4.5e-6),
    ] {
        let x = 7. - gap;
        let up = less(&[([4.; 3], [x, 8., 5.7]), POCKET].map(made));
        let b = if bow > 0. {
            bowed(&up, [x, 4., 4.85], bow)
        } else {
            up
        };
        let base = (3. - gap) * 4.;
        let left = 8019. - 64. - base * 1.7;
        for (at, by, more) in [
            ([33., 20., 4.], 1., 243.),
            ([20., 20., 9.], 0.5, 0.5 * (33. * 27. - 16.)),
            ([8., 3., 5.], 0.2, 16. * 0.2),
            ([8., 3., 5.], -0.2, -16. * 0.2),
            ([5.5, 6., 5.7], 0.2, 0.2 * base),
        ] {
            for (how, t) in moves(&b, face_at(&b, at), by, true) {
                let name = format!("{gap:e} off, bowed by {bow:e}, {at:?}, {how}");
                let (b, _) = t.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert!((vol(&b) - left - more).abs() < 1e-3, "{name}: {}", vol(&b));
                assert!(found(&b).is_empty(), "{name}");
            }
        }
        for (how, t) in moves(&b, face_at(&b, [x, 6., 4.8]), -gap, true) {
            assert!(t.is_err(), "{gap:e} off, bowed by {bow:e}, {how}");
        }
    }
}

/// A body that came with a touch along the pocket's corner edge, the hollow's own edge there a spline, straight or bowed:
/// its floor moved makes that edge shorter, and the touch stays what it was. Its top moved on is refused.
#[test]
fn a_bent_edge_that_a_move_shortens_keeps_its_touch() {
    let x = 7. - 0.6 * Z;
    let twice = |(lo, hi): Block| made((lo.map(|x| 2. * x), hi.map(|x| 2. * x)));
    let hollow = ([4.; 3], [x, 8., 5.7]);
    let big = cut(
        &cut(&twice(([0.; 3], [33., 27., 9.])), &twice(hollow)),
        &twice(POCKET),
    );
    for bow in [0., 1.5e-6] {
        let b = halved(&bowed(&big, [2. * x, 8., 9.7], 2. * bow));
        let had = found(&b).len();
        assert!(had > 0, "bowed by {bow:e}");
        let base = (x - 4.) * 4.;
        for (how, t) in moves(&b, face_at(&b, [5.5, 6., 4.]), 0.5, true) {
            let name = format!("bowed by {bow:e}, {how}");
            let (b, _) = t.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let want = 8019. - 64. - base * 1.2;
            assert!((vol(&b) - want).abs() < 1e-3, "{name}: {}", vol(&b));
            assert_eq!(found(&b).len(), had, "{name}");
        }
        for (how, t) in moves(&b, face_at(&b, [5.5, 6., 5.7]), -0.7, true) {
            assert!(t.is_err(), "bowed by {bow:e}, {how}");
        }
    }
}

/// A hollow's edge 1.05 zones off the pocket's, bowed towards it by a fifth of one: nearer than the zone, whatever the check
/// says of it. Moves that leave both where they are still build.
#[test]
fn a_near_pair_that_stays_is_kept() {
    let x = 7. - 1.05 * Z;
    let up = less(&[([4.; 3], [x, 8., 5.7]), POCKET].map(made));
    let b = bowed(&up, [x, 4., 4.85], -0.2 * Z);
    let left = 8019. - 64. - (x - 4.) * 4. * 1.7;
    for (at, by, more) in [
        ([20., 20., 9.], 0.5, 0.5 * (33. * 27. - 16.)),
        ([33., 20., 4.], 1., 243.),
        ([8., 3., 5.], 0.2, 16. * 0.2),
    ] {
        for (how, t) in moves(&b, face_at(&b, at), by, true) {
            let (b, _) = t.unwrap_or_else(|e| panic!("{at:?}, {how}: {e:?}"));
            assert!(
                (vol(&b) - left - more).abs() < 1e-3,
                "{at:?}, {how}: {}",
                vol(&b)
            );
        }
    }
}

/// Two hollows 0.6 of a zone apart over an area, the lower one with a bite out of its side under the upper, the bite made deeper and less
/// deep, and a far side moved. The film between the two is no wall: a move opens it and says so, or is refused, and
/// no touch is left, longer or not.
#[test]
fn a_bite_in_a_touch_over_an_area_leaves_no_touch() {
    let gap = 0.6 * Z;
    let twice = |(lo, hi): Block| made((lo.map(|x| 2. * x), hi.map(|x| 2. * x)));
    let low = cut(
        &twice(([4., 4., 2.], [24., 12., 4.])),
        &twice(([10., 3., 1.], [16., 8., 5.])),
    );
    let high = twice(([5., 5., 4. + gap], [23., 10., 6.]));
    let stock = twice(([0.; 3], [33., 27., 9.]));
    let b = halved(&cut(&cut(&stock, &low), &high));
    let left = 8019. - (20. * 8. - 6. * 4.) * 2. - 18. * 5. * (2. - gap);
    holds("as drawn", &b, left);
    assert!(!found(&b).is_empty());
    let bite = face_at(&b, [13., 8., 3.]);
    let far = face_at(&b, [24., 10., 3.]);
    for (f, by, more) in [(bite, 1., 12.), (bite, -1., -12.), (far, -1., -16.)] {
        for (how, t) in moves(&b, f, by, true) {
            let name = format!("{more}, {how}");
            let (b, said) = match t {
                Ok(t) => t,
                Err(e) if f == far && how.starts_with("move") => {
                    assert!(
                        format!("{e:?}").contains("TopologyChanges"),
                        "{name}: {e:?}"
                    );
                    continue;
                }
                Err(e) => panic!("{name}: {e:?}"),
            };
            // the film's volume is gone at the most
            assert!(
                (vol(&b) - left - more).abs() < 90. * gap + 1e-6,
                "{name}: {}",
                vol(&b)
            );
            assert!(found(&b).is_empty(), "{name}");
            let gone = |w: &Warning| matches!(w.kind, WarningKind::FeatureRemoved { .. });
            assert_eq!(
                said.iter().filter(|w| gone(w)).count(),
                2,
                "{name}: {said:?}"
            );
        }
    }
}
