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
                .filter(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }))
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
