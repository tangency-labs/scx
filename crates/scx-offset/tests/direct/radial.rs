// Written for solidcorex. Apache-2.0.
//! A round on one arc of a cylinder between two oblique stops.
//! The other arc between the same supports must stay sharp.

use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::EdgeShape;
use scx_curve::Curve;

fn blank(alpha: f64, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(alpha);
    let frame = Frame::new(
        Point3::new(-1. + 8.5 * s, 1., 0.4 - 8.5 * c),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let drum = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let base = Frame::new(Point3::new(-10., -11.875, -9.5), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&base, [mm(20.), mm(23.75), mm(19.)], cx)
        .unwrap()
        .body;
    boolean(&block, &drum, BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

fn round(b: &Brep, r: f64, cx: &mut Cx<'_>) -> Brep {
    let e = b
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_) | Curve::Ellipse(_),
                    ..
                }
            ) && [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z < -6. && v.point().x > 0. && v.point().y > 0.)
        })
        .unwrap();
    let ask = BlendAsk {
        edges: vec![e.id()],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    scx_blend::blend(b, &[ask], cx).unwrap().done.body
}

fn same(a: &Brep, b: &Brep, cx: &mut Cx<'_>) {
    assert_eq!(a.faces().len(), b.faces().len());
    assert_eq!(a.edges().len(), b.edges().len());
    assert_eq!(a.vertices().len(), b.vertices().len());
    for v in a.vertices() {
        assert!(b.vertices().any(|w| v.point().distance(w.point()) < 1e-7));
    }
    assert!((valid(a, cx) - valid(b, cx)).abs() < 1e-6);
}

fn rim(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
        .id()
}

#[test]
fn the_round_takes_only_its_unpicked_sections() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (alpha, r, count) in [(0.04, 0.25, 1), (0.05, 0.5, 2)] {
        let stock = blank(alpha, cx);
        let b = round(&stock, r, cx);
        let pick = rim(&b);
        let ends = b
            .faces()
            .filter(|f| f.id() != pick && stock.face(f.id()).is_none())
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>();
        assert_eq!(ends.len(), count);
        let mut picks = vec![pick];
        for &end in &ends {
            let done = direct::delete_faces(&b, &picks, cx).unwrap();
            same(&stock, &done.body, cx);
            let used = done
                .report
                .warnings
                .iter()
                .filter(|w| matches!(w.kind, WarningKind::EndWentWithBlend { .. }))
                .map(|w| w.entity)
                .collect::<Vec<_>>();
            assert_eq!(
                used,
                ends.iter()
                    .filter(|id| !picks.contains(id))
                    .copied()
                    .map(Entity::Face)
                    .collect::<Vec<_>>()
            );
            picks.insert(0, end);
        }
    }
}

#[test]
fn turning_the_wall_then_rounding_the_same_arc_agrees() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = blank(0.04, cx);
    // A turn out of the symmetry plane puts the end flat closer
    // to the wrong intersection than to the one it has to restore.
    let skew = Vec3::new(1., 1.5, 0.12);
    for (r, angle, both, axis) in [
        (0.4, -0.01, false, Vec3::Y),
        (0.25, 0.0001, false, Vec3::Y),
        (0.4, 0.0001, true, Vec3::Y),
        (0.5, -0.01, true, Vec3::Y),
        (0.49, 0.008, true, skew),
        (0.49, -0.008, true, skew),
    ] {
        let b = round(&stock, r, cx);
        let pick = rim(&b);
        let wall = b
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Cylinder(_))
                    && f.uses().any(|u| u.edge().fins().any(|n| n.face == pick))
            })
            .unwrap()
            .id();
        // A wide round also has a flat clipped by the other stop.
        // At -0.01 the 0.4 round loses it, while the 0.5 round
        // keeps it and has to restore the near cylinder crossing.
        let ends = b
            .faces()
            .filter(|f| {
                f.id() != pick
                    && stock.face(f.id()).is_none()
                    && (both || f.uses().all(|u| u.edge().start().point().y > 10.))
            })
            .map(|f| (f.id(), true))
            .collect::<Vec<_>>();
        assert_eq!(ends.len(), if both { 2 } else { 1 });
        let turn = |b: &Brep, angle: f64, cx: &mut Cx<'_>| {
            direct::move_faces(
                b,
                &[wall],
                Motion::Rotate {
                    point: Point3::ORIGIN,
                    axis: axis.normalized().unwrap(),
                    angle,
                },
                cx,
            )
            .unwrap()
        };
        let moved = turn(&b, angle, cx);
        let sharp = turn(&stock, angle, cx).body;
        let expected = round(&sharp, r, cx);
        same(&expected, &moved.body, cx);
        let back = turn(&moved.body, -angle, cx);
        same(&b, &back.body, cx);
        let next = moved.changes.faces.kept(pick);
        let healed = direct::delete_faces(&moved.body, &next, cx).unwrap();
        same(&sharp, &healed.body, cx);
        for (old, flat) in std::iter::once((pick, false)).chain(ends) {
            let kept = moved.changes.faces.kept(old);
            assert_eq!(kept.len(), 1);
            let f = moved.body.face(*kept.first().unwrap()).unwrap();
            assert_eq!(matches!(f.surface(), Surface::Plane(_)), flat);
        }
    }
}

#[test]
fn the_two_radial_walls_of_a_sector_stay() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let drum = scx_make::cylinder(&Frame::WORLD, mm(10.), mm(5.), cx)
        .unwrap()
        .body;
    let cube = scx_make::block(&Frame::WORLD, [mm(12.); 3], cx)
        .unwrap()
        .body;
    let stock = boolean(&cube, &drum, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let e = stock
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && e.start().point().z > 4.
        })
        .unwrap();
    let b = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![e.id()],
            size: Size::Radius(mm(1.)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    assert_eq!(b.faces().len(), stock.faces().len() + 1);
    let done = direct::delete_faces(&b, &[rim(&b)], cx).unwrap();
    assert!(done.report.warnings.is_empty());
    same(&stock, &done.body, cx);
}

/// A wide round on the long arc: both its flats lean the same way, and the walls they stop at tell
/// which is which after a turn.
#[test]
fn a_wide_rounds_two_flats_keep_their_names_through_a_turn() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = blank(0.04, cx);
    let long = stock
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_) | Curve::Ellipse(_),
                    ..
                }
            ) && [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z < -6. && v.point().y < 0.)
        })
        .unwrap();
    let wall = long
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(stock.face(*f).unwrap().surface(), Surface::Cylinder(_)))
        .unwrap();
    let ask = BlendAsk {
        edges: vec![long.id()],
        size: Size::Radius(mm(3.)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
    let flats: Vec<_> = b
        .faces()
        .filter(|f| stock.face(f.id()).is_none() && matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(flats.len(), 2);
    let by = Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::Y.normalized().unwrap(),
        angle: 0.002,
    };
    let away = Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::Y.normalized().unwrap(),
        angle: -0.002,
    };
    // the turn is small: each flat stays by its own corner
    let mid = |b: &Brep, f: FaceId| {
        let uses = b.face(f).unwrap().uses();
        uses.fold(Vec3::new(0., 0., 0.), |a, u| {
            a + u.start().point().to_vec() * (1. / 3.)
        })
    };
    let turned = direct::move_faces(&b, &[wall], by, cx).unwrap();
    let back = direct::move_faces(&turned.body, &[wall], away, cx).unwrap();
    same(&b, &back.body, cx);
    let mut last = Vec::new();
    for f in flats {
        let kept = turned.changes.faces.kept(f);
        assert_eq!(kept.len(), 1, "{f:?}");
        assert!((mid(&turned.body, kept[0]) - mid(&b, f)).length() < 1.);
        let again = back.changes.faces.kept(kept[0]);
        assert_eq!(again.len(), 1, "{f:?} back");
        assert!((mid(&back.body, again[0]) - mid(&b, f)).length() < 1e-6);
        last.push(again[0]);
    }
    assert_ne!(last[0], last[1]);
}

/// A thin round on an arc that ends beside an upright stop, its wall turned by a hair. Made again it
/// ends on a flat that lies along the wall's own edge, and the wall would fold back on itself there: a
/// blend of the turned stock does. The turn is refused by name; the other way it is built.
#[test]
fn a_turn_that_would_fold_the_wall_back_is_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = blank(-0.03, cx);
    let arc = stock
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_) | Curve::Ellipse(_),
                    ..
                }
            ) && [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z < -6. && v.point().x < 0. && v.point().y > 0.)
        })
        .unwrap();
    let wall = arc
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(stock.face(*f).unwrap().surface(), Surface::Cylinder(_)))
        .unwrap();
    let ask = BlendAsk {
        edges: vec![arc.id()],
        size: Size::Radius(mm(0.25)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
    let turn = |angle: f64, cx: &mut Cx<'_>| {
        let by = Motion::Rotate {
            point: Point3::ORIGIN,
            axis: Vec3::new(0.2, 0.1, 1.).normalized().unwrap(),
            angle,
        };
        direct::move_faces(&b, &[wall], by, cx).map(|d| d.body)
    };
    let error = turn(-1e-4, cx).map(|_| ()).unwrap_err();
    assert!(format!("{error:?}").contains("FoldsBack"), "{error:?}");
    let built = turn(1e-4, cx).unwrap();
    valid(&built, cx);
}

/// Two arcs of a drum's foot with a stop between them that reaches 0.125 into the drum, one wall
/// turned by a hair. Made again, a round of 0.8 on either arc passes in front of the stop and takes the
/// other arc too, which nobody picked: refused by name. Smaller rounds end at the stop, and so do
/// wider ones.
#[test]
fn a_turn_whose_round_would_pass_the_stop_onto_the_next_arc_is_refused() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    use scx_offset::{BlendWhy, OffsetError, OffsetUnsupported};
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, stop, mut s) = (Document::default(), Stop::new(), Scratch::new());
        let cx = &mut Cx::new(&doc, &settings, &mut s, &stop, &NoTrace);
        let stock = blank(0.12, cx);
        for right in [true, false] {
            let arc = stock
                .edges()
                .find(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    let p = curve.point(interval.mid());
                    matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
                        && p.z < -5.
                        && p.y > 5.
                        && (p.x > 0.) == right
                })
                .unwrap();
            let wall = arc
                .fins()
                .map(|f| f.face)
                .find(|f| matches!(stock.face(*f).unwrap().surface(), Surface::Cylinder(_)))
                .unwrap();
            for (r, passes) in [(0.49, false), (0.8, true), (1.5, false)] {
                let ask = BlendAsk {
                    edges: vec![arc.id()],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let b = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
                let by = Motion::Rotate {
                    point: Point3::ORIGIN,
                    axis: Vec3::X.normalized().unwrap(),
                    angle: 0.008,
                };
                let turned = direct::move_faces(&b, &[wall], by, cx);
                if passes {
                    let why = turned.map(|_| ()).unwrap_err();
                    let named = matches!(
                        why,
                        OffsetError::Unsupported(OffsetUnsupported::Blend {
                            why: BlendWhy::RunsOn { .. },
                            ..
                        })
                    );
                    assert!(named, "{right} {r} {proofs:?} {why:?}");
                } else {
                    valid(&turned.unwrap().body, cx);
                }
            }
        }
    }
}

/// The look at the ends of a round made again is counted once on both ways out: a meter round the turn
/// reads what the report tells where it is built, and where it is refused by name one unit less than
/// that no longer gives the name.
#[test]
fn a_turn_is_paid_once_built_or_refused() {
    use scx_num::budget::Budget;
    let doc = Document::default();
    let cases = [
        (0.12, Vec3::X, 0.008, 0.49, None),
        (0.12, Vec3::X, 0.008, 0.8, Some("RunsOn")),
        (
            -0.03,
            Vec3::new(0.2, 0.1, 1.),
            -1e-4,
            0.25,
            Some("FoldsBack"),
        ),
    ];
    for (lean, axis, angle, r, refused) in cases {
        let mut pc = PlainCx::new();
        let stock = blank(lean, &mut pc.cx(&doc));
        let (b, wall) = low_arc(&stock, lean > 0., r, &mut pc.cx(&doc));
        let by = Motion::Rotate {
            point: Point3::ORIGIN,
            axis: axis.normalized().unwrap(),
            angle,
        };
        let turned = |cx: &mut Cx<'_>| direct::move_faces(&b, &[wall], by, cx);
        let mut full = PlainCx::new();
        let made = turned(&mut full.cx(&doc));
        let work = full.charged();
        match (&made, refused) {
            (Ok(d), None) => assert_eq!(d.report.work, work),
            (Err(e), Some(why)) => assert!(format!("{e:?}").contains(why), "{e:?}"),
            _ => panic!("{r} {:?}", made.map(|d| d.report.work)),
        }
        // a caller's own budget round it
        let mut budget = Budget::new(u64::MAX);
        let mut own = PlainCx::new();
        let again = (own.cx(&doc)).metered(&mut budget, |cx| turned(cx).is_ok());
        assert_eq!((again, budget.used()), (refused.is_none(), work));
        for grant in [work - 1, work / 2] {
            let mut short = PlainCx::with_budget(grant);
            let out = turned(&mut short.cx(&doc)).map(|_| ());
            // the last check of a built body names the two faces it had no budget left for
            let short = format!("{:?}", out.unwrap_err());
            assert!(
                short.contains("Exhausted"),
                "{r} {grant} of {work}: {short}"
            );
        }
    }
}

/// A round on the low arc of a [`blank`] at positive `y`, right or left, and the curved wall it is on.
fn low_arc(b: &Brep, right: bool, r: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let arc = b
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
                && p.z < -5.
                && p.y > 5.
                && (p.x > 0.) == right
        })
        .unwrap();
    let wall = arc
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(b.face(*f).unwrap().surface(), Surface::Cylinder(_)))
        .unwrap();
    let ask = BlendAsk {
        edges: vec![arc.id()],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    (scx_blend::blend(b, &[ask], cx).unwrap().done.body, wall)
}

/// A wide round on the long arc, its flats reaching far up the wall: the flat's tip is as far
/// from one crossing of its stop as from the other, and only the near one restores the edge.
#[test]
fn a_wide_round_turned_with_its_wall_comes_off_at_the_near_crossing() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = blank(0.04, cx);
    let long = |b: &Brep| {
        b.edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_) | Curve::Ellipse(_),
                        ..
                    }
                ) && [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().z < -6. && v.point().y < 0.)
            })
            .map(scx_brep::Edge::id)
            .collect::<Vec<_>>()
    };
    let arc = long(&stock);
    let wall = stock
        .edge(arc[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(stock.face(*f).unwrap().surface(), Surface::Cylinder(_)))
        .unwrap();
    let by = Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::X.normalized().unwrap(),
        angle: -0.008,
    };
    let sharp = direct::move_faces(&stock, &[wall], by, cx).unwrap().body;
    let ask = BlendAsk {
        edges: long(&sharp),
        size: Size::Radius(mm(3.)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&sharp, &[ask], cx).unwrap().done.body;
    let added = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| sharp.face(*f).is_none())
        .collect::<Vec<_>>();
    assert!(added.len() > 1);
    let healed = direct::delete_faces(&b, &added, cx).unwrap();
    same(&sharp, &healed.body, cx);
}

/// Moving the drum's wall out takes it past the block's side, which parts the one arc that was picked.
/// Both pieces are that arc, so both are round: as when the wall is moved first and the two are asked.
#[test]
fn an_arc_its_stop_parts_stays_round_on_both_pieces() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (doc, stop, mut s) = (Document::default(), Stop::new(), Scratch::new());
    let cx = &mut Cx::new(&doc, &settings, &mut s, &stop, &NoTrace);
    let (sin, cos) = scx_num::fmath::sin_cos(-0.1);
    let along = Vec3::new(0., -sin, cos);
    let frame = Frame::new(
        Point3::new(0.5, 2., 0.4) - along * 8.5,
        along,
        Vec3::new(0., cos, sin),
    )
    .unwrap();
    let drum = scx_make::cylinder(&frame, mm(10.6), mm(17.), cx)
        .unwrap()
        .body;
    let base = Frame::new(Point3::new(-10., -11.875, -9.5), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&base, [mm(20.), mm(23.75), mm(19.)], cx)
        .unwrap()
        .body;
    let stock = boolean(&block, &drum, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let arc = stock
        .edges()
        .find(|e| e.middle().is_some_and(|p| p.y > 11. && p.z < -5.))
        .unwrap();
    let wall = arc
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(stock.face(*f).unwrap().surface(), Surface::Cylinder(_)))
        .unwrap();
    let round = |b: &Brep, edges: &[EdgeId], cx: &mut Cx<'_>| {
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        };
        scx_blend::blend(b, &[ask], cx).unwrap().done.body
    };
    let out = |b: &Brep, cx: &mut Cx<'_>| {
        scx_offset::offset_faces(b, &[(wall, mm(0.2))], scx_offset::Join::Extend, cx).unwrap()
    };
    let sharp = out(&stock, cx);
    let pieces = sharp
        .changes
        .edges
        .split_of(arc.id())
        .unwrap()
        .pieces
        .clone();
    assert_eq!(pieces.len(), 2);
    let built = out(&round(&stock, &[arc.id()], cx), cx).body;
    same(&built, &round(&sharp.body, &pieces, cx), cx);
    for piece in pieces {
        let one = round(&sharp.body, &[piece], cx);
        assert!(one.faces().len() < built.faces().len());
    }
}

fn on_corner(b: &Brep, arc: bool, cx: &mut Cx<'_>) -> Brep {
    let edge = b
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                p.x > 9. && p.y > 9. && (!arc || p.z > 6.)
            })
        })
        .unwrap();
    let (size, section) = if arc {
        (
            Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.2))),
            Section::Chord,
        )
    } else {
        (Size::Radius(mm(0.4)), Section::Circle)
    };
    scx_blend::blend(
        b,
        &[BlendAsk {
            edges: vec![edge.id()],
            size,
            section,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
}

#[test]
fn the_bevel_runs_off_the_rim_and_back_with_its_cap() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = cube(cx);
    let lid = top(&stock);
    for (angle, count) in [(0.025, 2), (-0.025, 1)] {
        let tilted = direct::move_faces(
            &stock,
            &[lid],
            Motion::Rotate {
                point: Point3::ORIGIN,
                axis: Vec3::Y.normalized().unwrap(),
                angle,
            },
            cx,
        )
        .unwrap()
        .body;
        let rounded = on_corner(&tilted, false, cx);
        let b = on_corner(&rounded, true, cx);
        let patches: Vec<_> = b
            .faces()
            .filter(|f| rounded.face(f.id()).is_none())
            .collect();
        assert_eq!(patches.len(), count + 2);
        let mut edges = std::collections::BTreeSet::new();
        for f in &patches {
            edges.extend(f.uses().map(|u| u.edge().id()));
            if matches!(f.surface(), Surface::Plane(_)) {
                assert!(
                    direct::move_faces(&b, &[lid, f.id()], Motion::Offset(mm(0.015)), cx).is_err()
                );
            }
        }
        for by in [-0.015, 0.015] {
            let edit = |body: &Brep, x: f64, cx: &mut Cx<'_>| {
                direct::move_faces(body, &[lid], Motion::Offset(mm(x)), cx).unwrap()
            };
            // The one edge selected on the moved stock makes both panels.
            let expected = on_corner(&edit(&rounded, by, cx).body, true, cx);
            let d = edit(&b, by, cx);
            same(&d.body, &expected, cx);
            no_tool(&d.changes);
            let mut found = std::collections::BTreeSet::new();
            for f in &patches {
                let kept = d.changes.faces.kept(f.id());
                assert_eq!(kept.len(), 1);
                assert!(found.insert(kept[0]));
                assert_eq!(
                    d.body.face(kept[0]).unwrap().uses().count(),
                    f.uses().count()
                );
            }
            let mut rails = std::collections::BTreeSet::new();
            for &e in &edges {
                let kept = d.changes.edges.kept(e);
                assert_eq!(kept.len(), 1, "{e:?} {kept:?}");
                assert!(rails.insert(kept[0]));
            }
            same(&edit(&d.body, -by, cx).body, &b, cx);
        }
    }
}

#[test]
fn the_upright_round_carries_the_bevel_on_its_oblique_end() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = cube(cx);
    let lid = top(&stock);
    let [x, y] = [Vec3::X, Vec3::Y].map(|n| {
        stock
            .faces()
            .find(|f| {
                f.uses()
                    .all(|u| u.edge().start().point().to_vec().dot(n) > 9.)
            })
            .unwrap()
            .id()
    });
    for (axis, angle) in [
        (Vec3::Y, 0.025),
        (Vec3::Y, -0.025),
        (Vec3::X - Vec3::Y, -0.025),
    ] {
        let tilted = direct::move_faces(
            &stock,
            &[lid],
            Motion::Rotate {
                point: Point3::ORIGIN,
                axis: axis.normalized().unwrap(),
                angle,
            },
            cx,
        )
        .unwrap()
        .body;
        let rounded = on_corner(&tilted, false, cx);
        let b = on_corner(&rounded, true, cx);
        for (ids, by) in [
            (&[x][..], 0.015),
            (&[y][..], -0.015),
            (&[x, y][..], 0.015),
            (&[y, x][..], 0.015),
        ] {
            let edit = |body: &Brep, amount: f64, cx: &mut Cx<'_>| {
                direct::move_faces(body, ids, Motion::Offset(mm(amount)), cx).unwrap()
            };
            // The edit can also precede both treatments of the corner.
            let moved = edit(&tilted, by, cx);
            let expected = on_corner(&on_corner(&moved.body, false, cx), true, cx);
            let d = edit(&b, by, cx);
            same(&d.body, &expected, cx);
            no_tool(&d.changes);
            for f in b.faces().filter(|f| tilted.face(f.id()).is_none()) {
                let kept = d.changes.faces.kept(f.id());
                assert_eq!(kept.len(), 1);
                assert_eq!(
                    d.body.face(kept[0]).unwrap().uses().count(),
                    f.uses().count()
                );
            }
            same(&edit(&d.body, -by, cx).body, &b, cx);
        }
    }
}
