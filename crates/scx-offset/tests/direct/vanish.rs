// Written for solidcorex. Apache-2.0.
use super::*;

fn sloped(face: &scx_brep::Face<'_>) -> bool {
    let Surface::Plane(plane) = face.surface() else {
        return false;
    };
    let vertical = plane.frame().z().as_vec().z.abs();
    vertical > 0.1 && vertical < 0.99
}

/// `out`, a move of `lost` alone by `asked`, says one thing: the walls met at `at` after
/// `after`. On the plane asked for the face is used up, short of it the part ends there.
fn says(out: &Done<Moved>, lost: FaceId, at: [f64; 3], after: f64, asked: f64) {
    let near = |x: Option<Mm>, want: f64| (x.unwrap().mm() - want).abs() < 1e-8;
    let said = |w: &Warning| match w.kind {
        WarningKind::FaceUsedUp {
            at: p,
            after: a,
            clear,
            others: 0,
        } if asked - after < 1e-8 => {
            assert_eq!(w.entity, Entity::Face(lost));
            assert!(near(a, after) && near(clear, 0.), "{w:?}");
            p
        }
        WarningKind::EndedShort {
            at: p,
            reached,
            asked: a,
            lost: l,
            what: Ended::Part,
        } if asked - after > 1e-8 => {
            assert_eq!(l, Some(lost));
            assert!(near(reached, after) && near(Some(a), asked), "{w:?}");
            p
        }
        _ => panic!("{w:?}"),
    };
    let places: Vec<_> = out.report.warnings.iter().map(said).collect();
    let [p] = places[..] else {
        panic!("{:?}", out.report.warnings)
    };
    for (got, want) in p.iter().zip(at) {
        assert!((got.mm() - want).abs() < 1e-7, "{p:?} is not {at:?}");
    }
    assert_eq!(out.report.closed, []);
}

/// `out`, an offset that stops where `lost` faces of a rim close, bevels and the end panels
/// between them: every one is said, all after `after`, each event once. Gives the events' first
/// faces.
fn says_rim(out: &Done<Moved>, lost: usize, after: f64) -> Vec<FaceId> {
    let mut told = 0;
    let mut first = vec![];
    for w in &out.report.warnings {
        let (
            Entity::Face(id),
            WarningKind::FaceUsedUp {
                after: Some(a),
                clear: Some(clear),
                others,
                ..
            },
        ) = (w.entity, &w.kind)
        else {
            panic!("{w:?}")
        };
        assert!((a.mm() - after).abs() < 1e-6 && clear.mm() < 1e-6, "{w:?}");
        assert!(out.changes.faces.kept(id).is_empty());
        told += 1 + others;
        first.push(id);
    }
    assert_eq!(told, lost, "{:?}", out.report.warnings);
    assert_eq!(out.report.closed, []);
    first
}

/// How far each face `out` left standing is over the moved one, to 1e-6, and its other warnings.
pub(super) fn left_and_rest(out: &Done<Moved>) -> (Vec<f64>, Vec<Warning>) {
    let mut left = Vec::new();
    let mut rest = Vec::new();
    for w in &out.report.warnings {
        match w.kind {
            WarningKind::LeftStanding { above, .. } => left.push((above.mm() * 1e6).round() / 1e6),
            _ => rest.push(*w),
        }
    }
    (left, rest)
}

#[test]
fn parallel_motion_reaches_the_sharp_edge_and_stops_there() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    for (second, both) in [(2., false), (4., false), (2., true)] {
        let edges = b
            .face(lid)
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                let y = e.start().point().y;
                (e.end().point().y - y).abs() < 1e-8 && (both || y < 0.)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let size = if second == 2. {
            scx_blend::Chamfer::Equal(mm(2.))
        } else {
            scx_blend::Chamfer::Distances {
                along: lid,
                first: mm(2.),
                second: mm(second),
            }
        };
        let cut = scx_blend::blend(
            &b,
            &[BlendAsk {
                edges,
                size: Size::Chamfer(size),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
        assert_eq!(ids.len(), if both { 2 } else { 1 });
        let h = 2. * second / (4. + second * second).sqrt();
        let plan = direct::prepare(&cut, &ids, cx).unwrap();
        if both {
            let movement = Motion::Offset(mm(h));
            let mut short = PlainCx::with_budget(3);
            assert!(matches!(
                plan.apply(movement, &mut short.cx(&d)),
                Err(scx_offset::OffsetError::Exhausted)
            ));
            let mut full = PlainCx::new();
            let out = plan.apply(movement, &mut full.cx(&d)).unwrap();
            assert_eq!(out.report.work, full.charged());
            // Crossing work is divided among the remaining face pairs.
            // Its minimum allowance may exceed the final spend.
            let mut roomy = PlainCx::with_budget(full.charged() * 32);
            let repeated = plan.apply(movement, &mut roomy.cx(&d)).unwrap();
            assert_eq!(out.report.work, repeated.report.work);
            let mut short = PlainCx::with_budget(full.charged() - 1);
            assert!(plan.apply(movement, &mut short.cx(&d)).is_err());
        }
        for factor in [-0.5, 0.5, 1., 1.001, 2., 0.25] {
            let by = Motion::Offset(mm(factor * h));
            let out = plan
                .apply(by, cx)
                .unwrap_or_else(|e| panic!("{second} {both} {factor} {e:?}"));
            let remaining = (1. - factor).max(0.);
            let want = 8000. - 20. * second * (if both { 2. } else { 1. }) * remaining * remaining;
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
            assert_eq!(
                out.body.faces().len(),
                if factor >= 1. { 6 } else { cut.faces().len() }
            );
            for &id in &ids {
                assert_eq!(out.changes.faces.kept(id).is_empty(), factor >= 1.);
            }
            // each bevel is said once, on the middle of its sharp edge (row PF7500)
            if factor < 1. {
                assert_eq!(out.report.warnings, []);
            } else if let [id] = ids[..] {
                says(&out, id, [0., -10., 10.], h, factor * h);
            } else {
                assert_eq!(out.report.warnings.len(), 2, "{:?}", out.report.warnings);
            }
        }
    }
}

#[test]
fn the_end_of_a_triangular_frustum_can_reach_its_apex() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let b = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., 6.),
            p(4., 0., 6.),
            p(0., 4., 6.),
        ],
        &[
            vec![0, 2, 1],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
        cx,
    )
    .unwrap()
    .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    for dz in [4., 5.] {
        let target = b
            .face(lid)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(Vec3::Z * dz))
            .unwrap()
            .0;
        for out in [
            direct::move_faces(&b, &[lid], Motion::Offset(mm(dz)), cx).unwrap(),
            direct::replace_faces(&b, &[(lid, target)], cx).unwrap(),
        ] {
            assert_eq!(out.body.faces().len(), 4);
            assert!((valid(&out.body, cx) - 500. / 3.).abs() < 1e-7);
            says(&out, lid, [0., 0., 10.], 4., dz);
        }
    }
}

/// A 6 x 6 boss 5 high on a 20 cube, its top pulled down onto the cube and 2 past it, a pocket: its four
/// sides go at one distance and touch, so one warning, after 5, names the first of them.
#[test]
fn the_sides_of_a_boss_pulled_into_its_stock_are_said_once() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let boss = scx_make::block(&frame(-3., -3., 5.), [mm(6.), mm(6.), mm(10.)], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&cube(cx), &boss, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let all = |f: &scx_brep::Face<'_>, z: fn(f64) -> bool| f.uses().all(|u| z(u.start().point().z));
    let top = b.faces().find(|f| all(f, |z| z > 14.9)).unwrap().id();
    let sides = b
        .faces()
        .filter(|f| {
            f.id() != top && all(f, |z| z > 9.9) && f.uses().any(|u| u.start().point().z > 14.9)
        })
        .map(scx_brep::Face::id)
        .min()
        .unwrap();
    for (down, want) in [(4., 8036.), (5., 8000.), (7., 7928.)] {
        let out = direct::move_faces(&b, &[top], Motion::Offset(mm(-down)), cx).unwrap();
        assert!((valid(&out.body, cx) - want).abs() < 1e-7, "{down}");
        if down < 5. {
            assert_eq!(out.report.warnings, []);
            continue;
        }
        // 2 past it, the cube's top is left standing over the pocket (row PF8520).
        let (left, used) = left_and_rest(&out);
        let want: &[f64] = if down > 5. { &[2.] } else { &[] };
        assert_eq!(left, want);
        let [w] = &used[..] else {
            panic!("{down}: {:?}", out.report.warnings)
        };
        let WarningKind::FaceUsedUp {
            at,
            after: Some(after),
            others: 3,
            ..
        } = w.kind
        else {
            panic!("{down}: {w:?}")
        };
        assert_eq!(w.entity, Entity::Face(sides));
        assert!((after.mm() - 5.).abs() < 1e-8 && (at[2].mm() - 10.).abs() < 1e-8);
    }
}

/// Two 10 cubes 10 apart, the top of one pushed 15 down: that cube is gone and the other is the
/// result, with one warning at the middle of what is gone (row PF7500).
#[test]
fn a_piece_pushed_away_whole_is_said() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let [one, two] = [0., 20.].map(|x| {
        scx_make::block(&frame(x, 0., 0.), [mm(10.); 3], cx)
            .unwrap()
            .body
    });
    let b = scx_boolean::boolean(&one, &two, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let top = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let p = u.start().point();
                p.z > 9.9 && p.x < 11.
            })
        })
        .unwrap()
        .id();
    let by = Motion::Offset(mm(-15.));
    let outs = [
        direct::move_faces(&b, &[top], by, cx).unwrap(),
        scx_local::move_faces(&b, &[top], by, cx).unwrap(),
    ];
    for out in outs {
        assert!((valid(&out.body, cx) - 1000.).abs() < 1e-7);
        let [w] = &out.report.warnings[..] else {
            panic!("{:?}", out.report.warnings)
        };
        assert_eq!(w.entity, Entity::Face(top));
        let WarningKind::PieceGone { at, faces: 6 } = w.kind else {
            panic!("{w:?}")
        };
        assert!(at.iter().all(|x| (x.mm() - 5.).abs() < 1e-9), "{at:?}");
    }
}

/// The frustum beside a post 20 high, by a move and by a prepared one: its top asked to 11 ends at
/// 10, and as the post goes on what ends is an arm (row PF7500).
#[test]
fn a_top_beside_a_higher_post_ends_an_arm() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let boss = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., 6.),
            p(4., 0., 6.),
            p(0., 4., 6.),
        ],
        &[
            vec![0, 2, 1],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
        cx,
    )
    .unwrap()
    .body;
    let mut b = scx_make::block(&frame(-5., -5., -5.), [mm(30.), mm(20.), mm(5.)], cx)
        .unwrap()
        .body;
    let post = scx_make::block(&frame(15., 0., 0.), [mm(5.), mm(5.), mm(20.)], cx)
        .unwrap()
        .body;
    for part in [boss, post] {
        b = scx_boolean::boolean(&b, &part, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
    }
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 6.).abs() < 1e-8))
        .unwrap()
        .id();
    let by = Motion::Offset(mm(5.));
    let outs = [
        direct::move_faces(&b, &[top], by, cx).unwrap(),
        direct::prepare(&b, &[top], cx)
            .unwrap()
            .apply(by, cx)
            .unwrap(),
    ];
    for out in outs {
        assert!((valid(&out.body, cx) - (3500. + 500. / 3.)).abs() < 1e-7);
        let [w] = &out.report.warnings[..] else {
            panic!("{:?}", out.report.warnings)
        };
        let WarningKind::EndedShort {
            at,
            reached: Some(reached),
            asked,
            lost,
            what: Ended::Arm,
        } = w.kind
        else {
            panic!("{w:?}")
        };
        assert_eq!(lost, Some(top));
        assert!((reached.mm() - 4.).abs() < 1e-8 && (asked.mm() - 5.).abs() < 1e-12);
        for (got, want) in at.iter().zip([0., 0., 10.]) {
            assert!((got.mm() - want).abs() < 1e-7, "{at:?}");
        }
    }
}

/// The same frustum upside down as a pocket in a block, its walls meeting 10 deep: the floor, 6
/// deep, pushed 5 deeper ends 1 short, and what ends is the opening (row PF7500).
#[test]
fn a_pocket_floor_pushed_past_its_point_ends_the_opening() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let tool = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., -6.),
            p(4., 0., -6.),
            p(0., 4., -6.),
        ],
        &[
            vec![0, 1, 2],
            vec![3, 5, 4],
            vec![0, 3, 4, 1],
            vec![1, 4, 5, 2],
            vec![2, 5, 3, 0],
        ],
        cx,
    )
    .unwrap()
    .body;
    let block = scx_make::block(&frame(-5., -5., -20.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let floor = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z + 6.).abs() < 1e-8))
        .unwrap()
        .id();
    let out = direct::move_faces(&b, &[floor], Motion::Offset(mm(-5.)), cx).unwrap();
    assert!((valid(&out.body, cx) - (8000. - 500. / 3.)).abs() < 1e-7);
    let [w] = &out.report.warnings[..] else {
        panic!("{:?}", out.report.warnings)
    };
    let WarningKind::EndedShort {
        at,
        reached: Some(reached),
        asked,
        lost,
        what: Ended::Opening,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    assert_eq!(lost, Some(floor));
    assert!((reached.mm() - 4.).abs() < 1e-8 && (asked.mm() - 5.).abs() < 1e-12);
    for (got, want) in at.iter().zip([0., 0., -10.]) {
        assert!((got.mm() - want).abs() < 1e-7, "{at:?}");
    }
}

/// A slab with a post in its side, before and after a chamfer that ends on the post.
fn beside_a_post(cx: &mut Cx<'_>) -> (Brep, Brep, FaceId) {
    let slab = scx_make::block(&frame(-10., -11., -9.), [mm(20.), mm(22.), mm(18.)], cx)
        .unwrap()
        .body;
    let post = scx_make::cylinder(&frame(-11., 3., -1.5), mm(7.), mm(13.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x + 10.).abs() < 1e-8 && (p.z - 9.).abs() < 1e-8 && p.y > 9.
            })
        })
        .unwrap()
        .id();
    let b = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = b.faces().find(sloped).unwrap().id();
    (stock, b, id)
}

#[test]
fn the_rail_can_end_on_a_cylinder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let (stock, b, id) = beside_a_post(cx);
    for delta in [0.5, std::f64::consts::FRAC_1_SQRT_2, 0.9] {
        for route in 0..3 {
            let out = advance(&b, id, delta, route, cx);
            let volume = valid(&out.body, cx);
            if delta < 0.7 {
                assert!(volume < valid(&stock, cx));
            } else {
                assert_eq!(out.body.faces().len(), stock.faces().len());
                assert!((volume - valid(&stock, cx)).abs() < 1e-7);
            }
        }
    }
}

/// `b` with the plane of face `id` drawn from an origin `by` further along Y, its pcurves moved
/// to match: the same solid.
fn recharted(b: &Brep, id: FaceId, by: f64) -> Brep {
    let mut draft = b.edit();
    draft
        .edit_face(id, |r| {
            let Surface::Plane(plane) = &r.surface else {
                panic!()
            };
            let f = plane.frame();
            let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
            let m = [-by * x.y, -by * y.y];
            let origin = f.origin() + Vec3::Y * by;
            r.surface = Surface::Plane(scx_surface::Plane::new(Frame::new(origin, z, x).unwrap()));
            for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                let scx_brep::UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                    panic!()
                };
                *curve = if let scx_curve::Curve2::Ellipse(e) = &*curve {
                    let at = e.frame();
                    let by = scx_num::vector2d::Vec2::new(m[0], m[1]);
                    let at = at.moved_to(at.origin() + by);
                    scx_curve::Curve2::Ellipse(
                        scx_curve::Ellipse2::new(at.unwrap(), e.semi_x(), e.semi_y(), e.sense())
                            .unwrap(),
                    )
                } else {
                    scx_brep::pcurve::shifted(curve, m, [Some(1.); 2]).unwrap()
                };
            }
        })
        .unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// A bevel from a block's corner to a boss, its short ridge on -x + z = 19 near y = 10. The asked
/// plane is turned by 1.2e-14 and stops 1.6e-5 short of the whole ridge, yet 2^31 out along Y,
/// where the bevel's own origin may lie, it stands past it. Only the ridge counts.
#[test]
fn a_bevel_ending_on_a_cylinder_is_measured_at_its_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (stock, near, id) = beside_a_post(cx);
    let far = recharted(&near, id, f64::from(1u32 << 31));
    let want = valid(&stock, cx);
    let short = 3. / f64::from(1 << 17);
    for (chart, b) in [("near", &near), ("far", &far)] {
        for (tilt, gap) in [(1.2e-14, short), (0., short), (1.2e-14, 0.), (0., 0.)] {
            let n = Vec3::new(-1., 0., 1.) / 2f64.sqrt() - Vec3::Y * tilt;
            let q = Point3::new(-10., 0., 9. - gap);
            let frame = Frame::new(q, n, Vec3::X).unwrap();
            let target = Surface::Plane(scx_surface::Plane::new(frame));
            let made = direct::replace_faces(b, &[(id, target)], cx)
                .unwrap_or_else(|e| panic!("{chart} {tilt} {gap}: {e:?}"));
            let left = made.body.faces().filter(sloped).count();
            assert_eq!(left, usize::from(gap > 0.), "{chart} {tilt} {gap}");
            if gap == 0. {
                assert_eq!(made.body.faces().len(), stock.faces().len());
                assert!((valid(&made.body, cx) - want).abs() < 1e-7);
            }
        }
    }
}

#[test]
fn polygonal_caps_converge_without_a_diagonal() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for sides in [4usize, 5, 6, 9, 16] {
        let n = f64::from(u32::try_from(sides).unwrap());
        let tau = std::f64::consts::TAU;
        let mut pts = vec![];
        for z in [0., 6.] {
            for i in 0..sides {
                let t = tau * f64::from(u32::try_from(i).unwrap()) / n;
                let w = 10. - z;
                pts.push(Point3::new(
                    0.25 * z + w * scx_num::fmath::cos(t),
                    w * scx_num::fmath::sin(t),
                    z,
                ));
            }
        }
        let mut rings: Vec<Vec<_>> = vec![(0..sides).rev().collect(), (sides..2 * sides).collect()];
        for i in 0..sides {
            let j = (i + 1) % sides;
            rings.push(vec![i, j, j + sides, i + sides]);
        }
        let b = scx_make::polyhedron(&pts, &rings, cx).unwrap().body;
        let lid = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z > 5.))
            .unwrap()
            .id();
        let area = 50. * n * scx_num::fmath::sin(tau / n);
        for dz in [3., 4., 5.] {
            let out = direct::move_faces(&b, &[lid], Motion::Offset(mm(dz)), cx)
                .unwrap_or_else(|e| panic!("{sides} {dz} {e:?}"));
            let h = (4. - dz).max(0.);
            let want = area * (10. - h * h * h / 100.) / 3.;
            assert_eq!(out.body.faces().len(), sides + 1 + usize::from(h > 0.));
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
        }
    }
}

/// Two disjoint cuts of the same cylinder. At the first contact one
/// flat goes and the other still carries a chord. At the next both
/// are gone. The missing areas are separate circular segments.
#[test]
fn separate_flats_can_leave_the_same_wall_together() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let bar = scx_make::cylinder(&frame(0., 0., -10.), mm(10.), mm(20.), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&frame(-20., -20., -20.), [mm(28.), mm(29.), mm(40.)], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&bar, &block, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let [x, y] = [Vec3::X, Vec3::Y].map(|n| {
        b.faces()
            .find(
                |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n)>0.99),
            )
            .unwrap()
            .id()
    });
    let segment = |h: f64| {
        if h >= 10. {
            return 0.;
        }
        let w = ((10. - h) * (10. + h)).sqrt();
        100. * scx_num::fmath::atan2(w, h) - h * w
    };
    for d in [0.99, 1., 1.01, 2., 2.5] {
        let v = 20. * (100. * std::f64::consts::PI - segment(8. + d) - segment(9. + d));
        for ids in [[x, y], [y, x]] {
            let mut call = PlainCx::new();
            let out =
                direct::move_faces(&b, &ids, Motion::Offset(mm(d)), &mut call.cx(&doc)).unwrap();
            assert_eq!(out.report.work, call.charged());
            no_tool(&out.changes);
            assert!((valid(&out.body, cx) - v).abs() < 1e-6);
            assert_eq!(out.changes.faces.kept(x).len(), usize::from(d < 2.));
            assert_eq!(out.changes.faces.kept(y).len(), usize::from(d < 1.));
        }
    }
}

#[test]
fn the_rail_can_run_along_a_cylinder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let slab = scx_make::block(&frame(-11., -11.5, -9.5), [mm(22.), mm(23.), mm(19.)], cx)
        .unwrap()
        .body;
    let post = scx_make::cylinder(&frame(-1., 1., -8.1), mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let volume = valid(&stock, cx);
    for sign in [-1., 1.] {
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.y - 11.5).abs() < 1e-8 && sign * (p.x + 1.) > 0.
                })
            })
            .unwrap();
        let corner = edge.start().point();
        let b = scx_blend::blend(
            &stock,
            &[BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let (id, distance) = b
            .faces()
            .find_map(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return None;
                };
                let n = p.frame().z().as_vec();
                (n.x.abs() > 0.1 && n.y.abs() > 0.1)
                    .then(|| (f.id(), (corner - p.frame().origin()).dot(n).abs()))
            })
            .unwrap();
        // A reflection flips both the face side and cylinder sense.
        // The physical radial normal must still point out of the stock.
        let mut draft = b.edit();
        draft
            .transform(&Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap(), &d)
            .unwrap();
        let reflected = draft.finish(&d).unwrap().0;
        for b in [&b, &reflected] {
            let plan = direct::prepare(b, &[id], cx).unwrap();
            for route in 0..3 {
                for factor in [-1., 0.5, 1., 1.001, 5.] {
                    let out = if route == 1 {
                        plan.apply(Motion::Offset(mm(factor * distance)), cx)
                            .unwrap_or_else(|e| panic!("{sign} {factor} {e:?}"))
                    } else {
                        advance(b, id, factor * distance, route, cx)
                    };
                    let v = valid(&out.body, cx);
                    if factor < 1. {
                        assert!(v < volume - 1e-4);
                        assert_eq!(out.body.faces().len(), b.faces().len());
                    } else {
                        assert!((v - volume).abs() < 1e-7);
                        assert_eq!(out.body.faces().len(), stock.faces().len());
                        assert!(
                            out.body
                                .edges()
                                .any(|e| [e.start(), e.end()].iter().all(|v| {
                                    let p = v.point();
                                    (p.x - corner.x).abs() < 1e-8 && (p.y - corner.y).abs() < 1e-8
                                }))
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn the_end_of_a_bevel_can_retract_into_a_notch() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    for angle in [0_f64, 0.06] {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        let x = Vec3::new(c, 0., s);
        let z = Vec3::new(-s, 0., c);
        let base = Point3::new(9., 2., 0.) - x * 6.5 - z * 12.;
        let cutter = Frame::new(base, z, x).unwrap();
        let tool = scx_make::block(&cutter, [mm(13.), mm(12.), mm(24.)], cx)
            .unwrap()
            .body;
        let stock = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let v = valid(&stock, cx);
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.z + 10.).abs() < 1e-8 && p.y > 1.99 && p.x > 1. && p.x < 4.
                })
            })
            .unwrap();
        let cut = scx_blend::blend(
            &stock,
            &[BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let id = cut.faces().find(sloped).unwrap().id();
        for by in [0.5, 0.9] {
            let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(by)), cx).unwrap();
            let got = valid(&out.body, cx);
            if by < 0.7 {
                assert!(got < v - 1e-3);
            } else {
                assert!((got - v).abs() < 1e-7);
                assert_eq!(out.body.faces().len(), stock.faces().len());
            }
        }
    }
}

#[test]
fn closing_a_bevel_preserves_an_oblique_sphere_trim() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(&frame(-11., -12., -10.25), [mm(22.), mm(24.), mm(20.5)], cx)
        .unwrap()
        .body;
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let frame = Frame::new(
        Point3::new(6., 5., 8.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let ball = scx_make::sphere(&frame, mm(7.), cx).unwrap().body;
    let stock = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let volume = valid(&stock, cx);
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.z - 10.25).abs() < 1e-8 && (p.x + 11.).abs() < 1e-8
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = cut.faces().find(sloped).unwrap().id();
    let mut low = PlainCx::with_budget(10);
    assert!(matches!(
        direct::move_faces(&cut, &[id], Motion::Offset(mm(0.9)), &mut low.cx(&d)),
        Err(scx_offset::OffsetError::Exhausted)
    ));

    let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(0.9)), cx).unwrap();
    assert!((valid(&out.body, cx) - volume).abs() < 1e-6);
    assert_eq!(out.body.faces().len(), stock.faces().len());
}

#[test]
fn a_bevel_ending_on_a_sphere_keeps_the_other_planar_component() {
    check_sphere_end(6.);
}

#[test]
fn the_reach_can_lie_in_the_concavity_of_another_planar_component() {
    // At the sharp edge the ball cuts a chord of length 2h. As the
    // chord shrinks, the bounding boxes on the top plane overlap.
    for h in [0.6, 0.3, 0.01] {
        check_sphere_end(11.5 - (49_f64 - 1.75 * 1.75 - h * h).sqrt());
    }
}

/// The block with a ball cut out of its side, whole and with its top edge past the ball
/// chamfered by 1 mm.
fn sphere_end(center_x: f64, cx: &mut Cx<'_>) -> (Brep, Brep) {
    let b = scx_make::block(
        &frame(-11.5, -11.125, -9.75),
        [mm(23.), mm(22.25), mm(19.5)],
        cx,
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&frame(center_x, 5., 8.), mm(7.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.z - 9.75).abs() < 1e-8 && (p.x - 11.5).abs() < 1e-8 && p.y > 5.
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    (stock, cut)
}

/// The deleted bevel's reach stands in the concavity of the ball's other planar neighbour, so
/// the last clearance test is the scan of that trim. Whatever unit of work the limit falls
/// on, the edit is exhausted: never refused as geometry, never a different body.
#[test]
fn a_limit_inside_the_concave_trim_scan_is_exhaustion() {
    let d = Document::default();
    let h = 0.3_f64;
    let (stock, cut) = sphere_end(
        11.5 - (49. - 1.75 * 1.75 - h * h).sqrt(),
        &mut PlainCx::new().cx(&d),
    );
    let id = cut.faces().find(sloped).unwrap().id();
    let run =
        |pc: &mut PlainCx| direct::move_faces(&cut, &[id], Motion::Offset(mm(0.9)), &mut pc.cx(&d));
    let mut full = PlainCx::new();
    let out = run(&mut full).unwrap();
    assert_eq!(out.body.faces().len(), stock.faces().len());
    let total = full.charged();
    for limit in 0..total {
        let out = run(&mut PlainCx::with_budget(limit));
        // A limit in the last crossing check names the pair of faces it left open.
        assert_eq!(
            out.as_ref().err().map(scx_offset::OffsetError::kind),
            Some(scx_num::error::ErrorKind::Exhausted),
            "limit {limit} of {total}: {:?}",
            out.err()
        );
    }
}

fn check_sphere_end(center_x: f64) {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let (stock, cut) = sphere_end(center_x, cx);
    let volume = valid(&stock, cx);
    let id = cut.faces().find(sloped).unwrap().id();
    // Just before contact a curved end can move much farther than
    // the straight end. A bevel may remain, or the edit can decline,
    // but no result may fold two rails onto a single vertex.
    let at = std::f64::consts::FRAC_1_SQRT_2;
    let zone = d.resolution().zone().mm();
    for left in [10. * zone, zone, zone / 10.] {
        let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(at - left)), cx);
        if left > zone {
            assert!(out.is_ok(), "{:?}", out.as_ref().err());
        }
        if let Ok(out) = out {
            valid(&out.body, cx);
            assert_eq!(out.body.faces().len(), cut.faces().len());
        }
    }
    for by in [0.5, std::f64::consts::FRAC_1_SQRT_2, 0.9] {
        let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(by)), cx).unwrap();
        let v = valid(&out.body, cx);
        if by < 0.7 {
            assert!(v < volume - 1e-3);
            assert_eq!(out.body.faces().len(), cut.faces().len());
        } else {
            assert!((v - volume).abs() < 1e-6);
            assert_eq!(out.body.faces().len(), stock.faces().len());
            assert_eq!(out.body.faces().filter(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z.abs()>0.999 && (p.frame().origin().z-9.75).abs()<1e-8)).count(),2);
        }
    }
}

#[test]
fn a_five_sided_cap_must_not_lose_a_finite_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for shear in [0., 12.] {
        for d in [0., 11e-6, 13e-6, 15e-6, 19e-6, 21e-6, 30e-6] {
            let mut pts = Vec::new();
            for z in [0., 3.] {
                let w = 5. - z;
                for (x, y) in [(-w, -w), (d + w, -w), (d + 2. * w, 0.), (d + w, w), (-w, w)] {
                    pts.push(Point3::new(x + shear * z, y, z));
                }
            }
            for start in 0..5 {
                let mut rings = vec![
                    vec![4, 3, 2, 1, 0],
                    (0..5).map(|i| 5 + (i + start) % 5).collect(),
                ];
                for i in 0..5 {
                    let j = (i + 1) % 5;
                    rings.push(vec![i, j, j + 5, i + 5]);
                }
                let b = scx_make::polyhedron(&pts, &rings, cx).unwrap().body;
                valid(&b, cx);
                let id = b
                    .faces()
                    .find(|f| f.uses().all(|u| u.start().point().z > 2.))
                    .unwrap()
                    .id();
                for out in [
                    scx_local::delete_faces(&b, &[id], cx).ok().map(|m| m.body),
                    direct::move_faces(&b, &[id], Motion::Offset(mm(2.)), cx)
                        .ok()
                        .map(|m| m.body),
                ] {
                    let Some(out) = out else {
                        assert!(d > 0., "apex refused, shear {shear}, start {start}");
                        continue;
                    };
                    valid(&out, cx);
                    let mut ends = out
                        .vertices()
                        .filter(|v| v.point().z > 4.)
                        .collect::<Vec<_>>();
                    ends.sort_by(|a, b| a.point().x.total_cmp(&b.point().x));
                    assert_eq!(
                        ends.len(),
                        if d == 0. { 1 } else { 2 },
                        "shear {shear}, d {d}, start {start}"
                    );
                    for (v, x) in ends.iter().zip([0., d]) {
                        assert!(v.point().distance(Point3::new(5. * shear + x, 0., 5.)) < 1e-8);
                    }
                    if let [a, b] = ends.as_slice() {
                        assert!(
                            a.edges()
                                .any(|e| e.ends().contains(&b.id()) && e.fins().len() == 2)
                        );
                    }
                }
            }
        }
    }
}

// Shift the first corner as well as turning the ridge through 90 degrees.
fn two_rings(cx: &mut Cx<'_>, slope: f64, shear: f64, e: f64, start: usize) -> (Brep, FaceId) {
    let mut pts = Vec::new();
    for z in [0., 3.] {
        for (x, y) in [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)] {
            pts.push(Point3::new(
                shear * z + slope * x * (5. - z),
                slope * y * (5. - (1. + e * 0.5) * z),
                z,
            ));
        }
    }
    let mut rings = vec![
        vec![3, 2, 1, 0],
        (0..4).map(|i| 4 + (i + start) % 4).collect(),
    ];
    for i in 0..4 {
        let j = (i + 1) % 4;
        rings.push(vec![i, j, j + 4, i + 4]);
    }
    let b = scx_make::polyhedron(&pts, &rings, cx).unwrap().body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 2.))
        .unwrap()
        .id();
    (b, lid)
}

fn advance(b: &Brep, id: FaceId, d: f64, route: u8, cx: &mut Cx<'_>) -> Done<Moved> {
    let by = Motion::Offset(mm(d));
    match route {
        0 => direct::move_faces(b, &[id], by, cx).unwrap(),
        1 => direct::prepare(b, &[id], cx)
            .unwrap()
            .apply(by, cx)
            .unwrap(),
        _ => {
            let face = b.face(id).unwrap();
            let Surface::Plane(plane) = face.surface() else {
                panic!()
            };
            let n = plane.frame().z().as_vec()
                * if face.shell(scx_brep::FaceSide::Front).region().is_solid() {
                    -1.
                } else {
                    1.
                };
            let (target, _) = b
                .face(id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(n * d))
                .unwrap();
            direct::replace_faces(b, &[(id, target)], cx).unwrap()
        }
    }
}

#[test]
fn normal_travel_does_not_bound_a_fast_spoke() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, id) = two_rings(cx, 12., 24., 0., 0);
    for route in 0..3 {
        for d in [1.999_990_1, 2., 2.1] {
            let out = advance(&b, id, d, route, cx);
            let max_x = out
                .body
                .vertices()
                .map(|v| v.point().x)
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(
                (max_x - (120. - 12. * (2. - d).max(0.))).abs() < 1e-8,
                "{route} {d} {max_x}"
            );
            assert_eq!(out.body.vertices().len(), if d < 2. { 8 } else { 5 });
            valid(&out.body, cx);
        }
    }
}

#[test]
fn the_first_pair_of_spokes_sets_the_finite_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for e in [2e-6, 3e-6, 4e-6, 5e-6, -2e-6, -3e-6, -4e-6, -5e-6] {
        for start in 0..4 {
            let (b, id) = two_rings(cx, 1., 0., e, start);
            let z = 5. / (1. + e.max(0.) * 0.5);
            let half = if e > 0. { 5. - z } else { -2.5 * e };
            let axis = if e > 0. { Vec3::X } else { Vec3::Y };
            let centre = Point3::new(0., 0., z);
            let deleted = scx_local::delete_faces(&b, &[id], cx).unwrap().body;
            for out in [deleted, advance(&b, id, 2., 0, cx).body] {
                valid(&out, cx);
                let mut ends = out
                    .vertices()
                    .filter(|v| v.point().z > 4.)
                    .collect::<Vec<_>>();
                ends.sort_by(|a, b| {
                    (a.point() - centre)
                        .dot(axis)
                        .total_cmp(&(b.point() - centre).dot(axis))
                });
                if 2. * half <= b.resolution().zone().mm() {
                    assert_eq!(ends.len(), 1);
                    continue;
                }
                let [a, b] = ends.as_slice() else {
                    panic!("e={e} start={start}, got {} ends", ends.len())
                };
                assert!(
                    a.point().distance(centre - axis * half) < 1e-9,
                    "{e} {start} {:?}",
                    a.point()
                );
                assert!(b.point().distance(centre + axis * half) < 1e-9);
                assert!(
                    a.edges()
                        .any(|edge| edge.fins().len() == 2 && edge.ends().contains(&b.id()))
                );
            }
        }
    }
}

#[test]
fn a_sampled_heal_records_the_gate_on_every_route() {
    use scx_brep::op::{NoTrace, Settings, WarningKind};
    use scx_num::cert::{Owed, Proofs};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let (stock, id) = two_rings(&mut pc.cx(&doc), 1., 0., 0., 0);
    let bottom = stock
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z < 1.))
        .unwrap();
    let n = bottom
        .surface()
        .to_nurbs(&bottom.uv_box().unwrap())
        .unwrap();
    let mut draft = stock.edit();
    draft.face_mut(bottom.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(n));
    draft
        .write_pcurves_fitting(
            bottom.id(),
            &doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let b = draft.finish(&doc).unwrap().0;
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for route in 0..3 {
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = advance(&b, id, 2., route, &mut cx);
            assert_eq!(
                out.report.work,
                cx.scratch.charged(),
                "route {route}, {proofs:?}"
            );
            let owed = Owed::GateLiftSampled;
            let sample = proofs == Proofs::Sample;
            assert_eq!(
                scx_brep::op::decided(&out.body)
                    .iter()
                    .any(|&(_, o)| o == owed),
                sample
            );
            assert_eq!(
                out.report
                    .warnings
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::Decided { owed: o } if o == owed)),
                sample
            );
        }
    }
}

#[test]
fn adjacent_bevels_can_lose_their_shared_ends_together() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    for count in 2..=4 {
        let edges = b
            .face(top(&b))
            .unwrap()
            .uses()
            .take(count)
            .map(|u| u.edge().id())
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(2.))),
            section: Section::Chord,
        };
        let cut = scx_blend::blend(&b, &[ask], cx)
            .unwrap()
            .done
            .body
            .compact()
            .0;
        let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
        assert_eq!(ids.len(), count);
        let joints = if count == 4 { 4 } else { count - 1 };
        for _ in 0..2 {
            ids.reverse();
            let plan = direct::prepare(&cut, &ids, cx).unwrap();
            let at = 2f64.sqrt();
            let movement = Motion::Offset(mm(at));
            let mut short = PlainCx::with_budget((count + 3) as u64);
            assert!(matches!(
                plan.apply(movement, &mut short.cx(&d)),
                Err(scx_offset::OffsetError::Exhausted)
            ));
            for factor in [-0.5, 0.5, 1., 1.001, 2.] {
                let by = Motion::Offset(mm(factor * at));
                let out = plan.apply(by, cx).unwrap();
                // Add back the overlap of the two removed wedges at each mitre.
                let side = 2. * (1. - factor).max(0.);
                let want = 8000. - 10. * count as f64 * side * side
                    + joints as f64 * side * side * side / 3.;
                assert!((valid(&out.body, cx) - want).abs() < 1e-7);
                assert_eq!(
                    out.body.faces().len(),
                    if factor >= 1. { 6 } else { 6 + count }
                );
                for &id in &ids {
                    assert_eq!(out.changes.faces.kept(id).is_empty(), factor >= 1.);
                }
                // The bevels touch and close together, so they are one event (row PF7500).
                if factor < 1. {
                    assert_eq!(out.report.warnings, []);
                } else if factor == 1. {
                    assert_eq!(says_rim(&out, count, at), [*ids.iter().min().unwrap()]);
                } else {
                    let [w] = &out.report.warnings[..] else {
                        panic!("{:?}", out.report.warnings)
                    };
                    let WarningKind::EndedShort {
                        at: place,
                        reached: Some(reached),
                        what: Ended::Part,
                        ..
                    } = w.kind
                    else {
                        panic!("{w:?}")
                    };
                    assert!((reached.mm() - at).abs() < 1e-7, "{w:?}");
                    // The middle of one of the cube's top edges.
                    let mut place = place.map(|x| x.mm().abs());
                    place[..2].sort_by(f64::total_cmp);
                    let want = [0., 10., 10.];
                    assert!(place.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-7));
                }
            }
            let shift = Vec3::Z * 2.;
            let mut with: Vec<_> = ids
                .iter()
                .map(|&id| {
                    let s = cut.face(id).unwrap().surface();
                    (id, s.transformed(&Affine::translation(shift)).unwrap().0)
                })
                .collect();
            for out in [
                direct::move_faces(&cut, &ids, Motion::Translate(shift), cx).unwrap(),
                direct::replace_faces(&cut, &with, cx).unwrap(),
            ] {
                assert_eq!(out.body.faces().len(), 6);
                assert!((valid(&out.body, cx) - 8000.).abs() < 1e-7);
            }
            // Translating the frame along the ridge leaves a parallel
            // target unchanged. A tiny tilt at that distant origin
            // can instead leave one bevel short at both ends.
            if count == 2 {
                let mut remote = with.clone();
                let Surface::Plane(plane) = &with[0].1 else {
                    panic!()
                };
                let normal = plane.frame().z().as_vec();
                let axis = normal.cross(Vec3::Z);
                let origin = plane.frame().origin() + axis * 1e12;
                for tilt in [0., 1.0e-14] {
                    let frame =
                        Frame::new(origin, normal - axis * (tilt * normal.z.signum()), axis)
                            .unwrap();
                    remote[0].1 = Surface::Plane(scx_surface::Plane::new(frame));
                    let result = direct::replace_faces(&cut, &remote, cx);
                    if tilt == 0. {
                        assert_eq!(result.unwrap().body.faces().len(), 6);
                    } else if let Ok(out) = result {
                        assert!(out.body.faces().any(|f| sloped(&f)));
                        assert!(valid(&out.body, cx) < 8000.);
                    }
                }
            }
            // One neighbour has only travelled half as far.
            let (id, support) = &mut with[0];
            *support = cut
                .face(*id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(Vec3::Z))
                .unwrap()
                .0;
            if let Ok(out) = direct::replace_faces(&cut, &with, cx) {
                assert!(out.body.faces().any(|f| sloped(&f)));
                assert!(valid(&out.body, cx) < 8000.);
            }
        }
    }
}

#[test]
fn a_wall_outside_the_strip_does_not_block_the_new_ridges() {
    use scx_local::{DeleteRefusal, LocalError, LocalRefusal};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let slot = scx_make::block(&frame(-2., -3., -15.), [mm(4.), mm(6.), mm(30.)], cx)
        .unwrap()
        .body;
    let rectangular = scx_boolean::boolean(&b, &slot, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    for blank in [bore(&b, 0., cx), bore(&b, 4.7, cx), rectangular] {
        let want = valid(&blank, cx);
        for count in 2..=4 {
            let edges = blank
                .face(top(&blank))
                .unwrap()
                .uses()
                .map(scx_brep::Use::edge)
                .filter(|e| (e.start().point() - e.end().point()).length() > 19.)
                .take(count)
                .map(scx_brep::Edge::id)
                .collect();
            let ask = BlendAsk {
                edges,
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(2.))),
                section: Section::Chord,
            };
            let cut = scx_blend::blend(&blank, &[ask], cx)
                .unwrap()
                .done
                .body
                .compact()
                .0;
            let ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
            assert_eq!(ids.len(), count);
            for angle in [0., 0.84] {
                let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), angle).unwrap();
                let mut draft = cut.edit();
                draft.transform(&turn, &d).unwrap();
                let body = draft.finish(&d).unwrap().0;
                for factor in [1., 1.05] {
                    let by = Motion::Offset(mm(factor * 2f64.sqrt()));
                    let out = direct::move_faces(&body, &ids, by, cx).unwrap();
                    assert!((valid(&out.body, cx) - want).abs() < 1e-6);
                    assert_eq!(out.body.faces().len(), blank.faces().len());
                    no_tool(&out.changes);
                }
            }
            if count != 4 {
                continue;
            }
            for side in [0.5, 1.] {
                // A disconnected solid lies inside the wedge the heal
                // would fill, or cuts across both extended planes.
                let block =
                    scx_make::block(&frame(9.25, -0.5, 9.25), [mm(side), mm(1.), mm(side)], cx)
                        .unwrap()
                        .body;
                let with = scx_boolean::boolean(&cut, &block, scx_boolean::BooleanOp::Union, cx)
                    .unwrap()
                    .body;
                let faces: Vec<_> = with
                    .faces()
                    .filter(sloped)
                    .map(scx_brep::Face::id)
                    .collect();
                assert_eq!(faces.len(), 4);
                let closed = direct::move_faces(&with, &faces, Motion::Offset(mm(2.)), cx);
                assert!(matches!(
                    closed,
                    Err(scx_offset::OffsetError::Local(LocalError::Refused(
                        LocalRefusal::Delete(
                            DeleteRefusal::PatchEnclosesFace { .. }
                                | DeleteRefusal::PatchIntersectsFace { .. }
                        )
                    )))
                ));
            }
        }
    }
}

fn prism_with_rim(sides: usize, cx: &mut Cx<'_>) -> Brep {
    varying_rim(sides, 0., cx)
}

fn varying_rim(sides: usize, ripple: f64, cx: &mut Cx<'_>) -> Brep {
    let mut points = vec![];
    for z in [-10., 10.] {
        for k in 0..sides {
            let f = f64::from(u32::try_from(k).unwrap()) / f64::from(u32::try_from(sides).unwrap());
            let t = f * std::f64::consts::TAU;
            let r = if sides == 16 && k % 2 != 0 {
                20.
            } else {
                24. * (1. + ripple * scx_num::fmath::sin(2. * t))
            };
            points.push(Point3::new(
                r * scx_num::fmath::cos(t),
                r * scx_num::fmath::sin(t),
                z,
            ));
        }
    }
    let mut rings: Vec<Vec<_>> = vec![(0..sides).rev().collect(), (sides..2 * sides).collect()];
    for i in 0..sides {
        let j = (i + 1) % sides;
        rings.push(vec![i, j, j + sides, i + sides]);
    }

    scx_make::polyhedron(&points, &rings, cx).unwrap().body
}

#[test]
fn closing_the_last_spans_consumes_only_the_contracting_triangles() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    // The shallow turns of a regular prism leave triangular stops.
    // On the star, both ends of a retained edge can advance.
    for (sides, count, width) in [
        // The top triangle stays as a rail for the whole loop.
        (3usize, 3, 0.8),
        (50, 1, 0.25),
        (50, 2, 0.25),
        (50, 49, 0.1),
        (50, 49, 0.25),
        (16, 15, 0.8),
        // The first and last chosen edges meet across the seam,
        // with isolated bevels in between.
        (25, 13, 0.25),
    ] {
        let blank = prism_with_rim(sides, cx);
        let want = valid(&blank, cx);
        let edges = blank
            .face(top(&blank))
            .unwrap()
            .uses()
            .step_by(if sides == 25 { 2 } else { 1 })
            .take(count)
            .map(|u| u.edge().id())
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
            section: Section::Chord,
        };
        let cut = scx_blend::blend(&blank, &[ask], cx)
            .unwrap()
            .done
            .body
            .compact()
            .0;
        let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
        assert_eq!(ids.len(), count);
        let panels = cut.faces().any(|f| f.uses().count() == 3);
        if (sides, count) == (50, 49) && width > 0.2 {
            // Wide enough for the bevels to meet: no stops are left.
            assert!(!panels && cut.faces().len() == 101);
        } else if sides == 50 {
            assert!(panels);
        }
        let by = |factor| Motion::Offset(mm(factor * width / 2f64.sqrt()));
        for _ in 0..2 {
            ids.reverse();
            let plan = direct::prepare(&cut, &ids, cx).unwrap();
            for factor in [-0.5, 0.75] {
                let part = plan.apply(by(factor), cx).unwrap();
                assert!(valid(&part.body, cx) < want - 1e-6);
                assert!(part.body.faces().any(|f| sloped(&f)));
            }
            if count == 2 {
                // Both supports reach the ridge, but not together.
                // Treating the intervening triangle as a single event
                // would erase it while its third corner still moves.
                let with: Vec<_> = ids
                    .iter()
                    .zip([1., 1.5])
                    .map(|(&id, scale)| {
                        let shift = Affine::translation(Vec3::Z * (scale * width));
                        (
                            id,
                            cut.face(id)
                                .unwrap()
                                .surface()
                                .transformed(&shift)
                                .unwrap()
                                .0,
                        )
                    })
                    .collect();
                // The one moved farther closes first, and is named.
                let first = with[1].0;
                let named = |cause: &_| {
                    let gap = scx_local::GapCause::FaceCloses { face: first };
                    *cause == Some(scx_offset::TopologyCause::Gap(gap))
                };
                assert!(matches!(
                    direct::replace_faces(&cut, &with, cx),
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::TopologyChanges { cause, .. }
                    )) if named(&cause)
                ));
            }
            for factor in [1., 1.5] {
                let out = plan.apply(by(factor), cx).unwrap();
                assert!((valid(&out.body, cx) - want).abs() < 1e-5);
                assert_eq!(out.body.faces().len(), blank.faces().len());
                no_tool(&out.changes);
                if factor == 1. {
                    // The end panels are said with the bevels, though only those were picked.
                    let lost = cut.faces().len() - blank.faces().len();
                    says_rim(&out, lost, width / 2f64.sqrt());
                }
            }
        }
    }
}

#[test]
fn separate_strips_keep_a_bore_between_them() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for (sides, period) in [(6, 2), (6, 3), (8, 4)] {
        let blank = bore(&prism_with_rim(sides, cx), 1., cx);
        let want = valid(&blank, cx);
        let edges = blank
            .face(top(&blank))
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| (e.start().point() - e.end().point()).length() > 10.)
            .enumerate()
            .filter(|(i, _)| (i + 1) % period != 0)
            .map(|(_, e)| e.id())
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.8))),
            section: Section::Chord,
        };
        let cut = scx_blend::blend(&blank, &[ask], cx)
            .unwrap()
            .done
            .body
            .compact()
            .0;
        let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
        assert_eq!(ids.len(), sides - sides / period);
        // and with its flat faces stored as nets (issue #1241)
        let round = |f: &scx_brep::Face<'_>| !matches!(f.surface(), Surface::Plane(_));
        let keep: Vec<_> = cut.faces().filter(round).map(scx_brep::Face::id).collect();
        let nets = scx_bodyq::nurbs_twin(&cut, &keep).unwrap().body;
        for body in [&cut, &cut, &nets, &nets] {
            ids.reverse();
            let out =
                direct::move_faces(body, &ids, Motion::Offset(mm(0.8 / 2f64.sqrt())), cx).unwrap();
            assert!((valid(&out.body, cx) - want).abs() < 1e-6);
            assert_eq!(out.body.faces().len(), blank.faces().len());
            no_tool(&out.changes);
        }
    }
}

#[test]
fn closing_wide_bevels_that_met_across_skipped_edges() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    // Varying the radius mixes triangle stops and short panels
    // with bevels that end directly against the next wall.
    // On the larger rippled rims some turns are shallow enough for a
    // panel and others are not. Edges cut one by one keep both.
    for (sides, period, width, ripple, singly) in [
        (25, 2, 0.8, 0., false),
        (25, 3, 1.4, 0., false),
        (32, 2, 1.4, 0., false),
        (32, 3, 2.4, 0., false),
        (25, 2, 0.8, 0.08, false),
        (32, 2, 1.4, 0.08, true),
        (36, 3, 1.4, 0.08, true),
    ] {
        let blank = varying_rim(sides, ripple, cx);
        let blank = if period == 3 {
            bore(&blank, 1., cx)
        } else {
            blank
        };
        let want = valid(&blank, cx);
        let edges = blank
            .face(top(&blank))
            .unwrap()
            .uses()
            .filter(|u| {
                matches!(
                    u.edge().shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Line(_),
                        ..
                    }
                )
            })
            .map(|u| u.edge().id())
            .enumerate()
            .filter(|(i, _)| (i + 1) % period != 0)
            .map(|(_, e)| e);
        let runs: Vec<Vec<_>> = if singly {
            edges.map(|e| vec![e]).collect()
        } else {
            vec![edges.collect()]
        };
        let mut cut: Option<Brep> = None;
        for edges in runs {
            let ask = BlendAsk {
                edges,
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
                section: Section::Chord,
            };
            let one = scx_blend::blend(&blank, &[ask], cx).unwrap().done.body;
            cut = Some(match cut {
                Some(before) => {
                    scx_boolean::boolean(&before, &one, scx_boolean::BooleanOp::Intersect, cx)
                        .unwrap()
                        .body
                }
                None => one,
            });
        }
        let cut = cut.unwrap().compact().0;
        let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
        assert_eq!(ids.len(), sides - sides / period);
        assert!(
            ids.iter()
                .any(|&id| cut.face(id).unwrap().uses().count() > 4)
        );
        if singly {
            assert!(cut.faces().len() > blank.faces().len() + ids.len());
        }
        let at = width / 2f64.sqrt();
        for _ in 0..2 {
            ids.reverse();
            let plan = direct::prepare(&cut, &ids, cx).unwrap();
            let mut short = PlainCx::with_budget(ids.len() as u64 + 12);
            assert!(matches!(
                plan.apply(Motion::Offset(mm(at)), &mut short.cx(&d)),
                Err(scx_offset::OffsetError::Exhausted)
            ));
            // Stay within the same trimmed outline on the way out.
            for factor in [if ripple == 0. { -0.1 } else { -0.05 }, 0.98] {
                let part = plan.apply(Motion::Offset(mm(factor * at)), cx).unwrap();
                assert!(valid(&part.body, cx) < want - 1e-6);
                assert!(part.body.faces().any(|f| sloped(&f)));
            }
            // One cut that has not reached its supporting ridge or
            // is not in the request must survive.
            let shifted = |id, dz| {
                let shift = Affine::translation(Vec3::Z * dz);
                (
                    id,
                    cut.face(id)
                        .unwrap()
                        .surface()
                        .transformed(&shift)
                        .unwrap()
                        .0,
                )
            };
            let mut with: Vec<_> = ids.iter().map(|&id| shifted(id, width)).collect();
            let out = direct::replace_faces(&cut, &with, cx).unwrap();
            assert!((valid(&out.body, cx) - want).abs() < 1e-6);
            with[0] = shifted(ids[0], 0.5 * width);
            for selection in [&with[..], &with[1..]] {
                if let Ok(part) = direct::replace_faces(&cut, selection, cx) {
                    assert!(valid(&part.body, cx) < want - 1e-6);
                    assert!(part.body.faces().any(|f| sloped(&f)));
                }
            }
            for by in [
                Motion::Offset(mm(at)),
                Motion::Translate(Vec3::Z * (1.5 * width)),
            ] {
                let made = plan.apply(by, cx).unwrap();
                assert!((valid(&made.body, cx) - want).abs() < 1e-6);
                assert_eq!(made.body.faces().len(), blank.faces().len());
                no_tool(&made.changes);
                if matches!(by, Motion::Offset(_)) {
                    says_rim(&made, cut.faces().len() - blank.faces().len(), at);
                }
            }
        }
        if period == 2 && ripple == 0. {
            let rotate = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.137).unwrap();
            let tx = Affine::translation(Vec3::new(1e6, -9e5, 5e5));
            let mut draft = cut.edit();
            draft.transform(&rotate, &d).unwrap();
            draft.transform(&tx, &d).unwrap();
            let body = draft.finish(&d).unwrap().0;
            let plan = direct::prepare(&body, &ids, cx).unwrap();
            let by = Motion::Offset(mm(at - 10. * body.resolution().zone().mm()));
            let part = plan.apply(by, cx).unwrap();
            assert!(part.body.faces().any(|f| sloped(&f)));
            let out = plan.apply(Motion::Offset(mm(at)), cx).unwrap();
            assert_eq!(out.body.faces().len(), blank.faces().len());
            assert!((valid(&out.body, cx) - want).abs() < 1e-4);
        }
    }
}

#[test]
fn the_two_ends_of_a_stationary_ridge_can_cross() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for sides in [12, 24] {
        let solid = prism_with_rim(sides, cx);
        let half = std::f64::consts::PI / f64::from(u32::try_from(sides).unwrap());
        // At the midpoint of the intervening wall, the projection
        // onto either adjacent normal is the apothem times cos(2a).
        let at = 24. * scx_num::fmath::cos(half) * (1. - scx_num::fmath::cos(2. * half));
        for drilled in [false, true] {
            let blank = if drilled {
                bore(&solid, 1., cx)
            } else {
                solid.clone()
            };
            let edges: Vec<_> = blank
                .face(top(&blank))
                .unwrap()
                .uses()
                .filter(|u| {
                    matches!(
                        u.edge().shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Line(_),
                            ..
                        }
                    )
                })
                .step_by(2)
                .map(|u| u.edge().id())
                .collect();
            assert_eq!(edges.len(), sides / 2);
            let stock = |factor: f64, cx: &mut Cx<'_>| {
                let ask = BlendAsk {
                    edges: edges.clone(),
                    size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(at * factor))),
                    section: Section::Chord,
                };
                scx_blend::blend(&blank, &[ask], cx).map(|o| o.done.body.compact().0)
            };
            for initial in [0.85, 1.15] {
                let cut = stock(initial, cx).unwrap();
                let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
                assert_eq!(ids.len(), sides / 2);
                for _ in 0..2 {
                    ids.reverse();
                    let plan = direct::prepare(&cut, &ids, cx).unwrap();
                    for target in [0.95, 1., 1.05] {
                        let by = Motion::Offset(mm((initial - target) * at / 2f64.sqrt()));
                        let out = plan.apply(by, cx).unwrap();
                        let reference = stock(target, cx).unwrap();
                        assert!((valid(&out.body, cx) - valid(&reference, cx)).abs() < 1e-6);
                        assert_eq!(out.body.faces().len(), reference.faces().len());
                        assert_eq!(out.body.edges().len(), reference.edges().len());
                        assert_eq!(out.body.vertices().len(), reference.vertices().len());
                        for &id in &ids {
                            assert_eq!(out.changes.faces.kept(id).len(), 1);
                        }
                        no_tool(&out.changes);
                    }
                }
            }
        }
    }
}

#[test]
fn an_offset_passes_the_fixed_end_of_a_stationary_ridge() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    // A block bounded also by x+y <= 15 and x+z <= 18.
    let points = [
        (-10., -10., -10.),
        (10., -10., -10.),
        (10., 5., -10.),
        (5., 10., -10.),
        (-10., 10., -10.),
        (-10., -10., 10.),
        (8., -10., 10.),
        (8., 7., 10.),
        (5., 10., 10.),
        (-10., 10., 10.),
        (10., -10., 8.),
        (10., 5., 8.),
    ]
    .map(|(x, y, z)| Point3::new(x, y, z));
    let loops = [
        vec![4, 3, 2, 1, 0],
        vec![5, 6, 7, 8, 9],
        vec![0, 1, 10, 6, 5],
        vec![1, 2, 11, 10],
        vec![2, 3, 8, 7, 11],
        vec![3, 4, 9, 8],
        vec![4, 0, 5, 9],
        vec![6, 10, 11, 7],
    ];
    let stock = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let face = |b: &Brep| b.faces().find(sloped).unwrap().id();
    for drilled in [false, true] {
        let blank = if drilled {
            bore(&stock, -3., cx)
        } else {
            stock.clone()
        };
        let original = valid(&blank, cx);
        // At t = 10 - x the wedge has height w - t and length
        // 15 + min(t,5). Its width crosses the stationary corner at 5.
        let removed = |w: f64| {
            let beyond = (w - 5.).max(0.);
            7.5 * w * w + (w * w * w - beyond * beyond * beyond) / 6.
        };
        let by = |w: f64| Motion::Offset(mm((2. - w) / 2f64.sqrt()));
        let id = face(&blank);
        let ids = [id];
        let plan = direct::prepare(&blank, &ids, cx).unwrap();
        // When contact is within tolerance the surviving vertex
        // belongs exactly to the three unmoved planes.
        for w in [5. - 1e-8, 5. + 1e-8] {
            let out = plan.apply(by(w), cx).unwrap();
            assert!(
                out.body
                    .vertices()
                    .any(|v| v.point().distance(Point3::new(5., 10., 10.)) < 1e-12)
            );
            assert_eq!(out.body.vertices().len() + 1, blank.vertices().len());
            assert!((valid(&out.body, cx) - original - removed(2.) + removed(w)).abs() < 1e-7);
        }
        for w in [1., 4.9, 5., 5.1, 6.5, 8.] {
            let target = original + removed(2.) - removed(w);
            let out = plan.apply(by(w), cx).unwrap();
            assert!((valid(&out.body, cx) - target).abs() < 1e-7);
            assert_eq!(out.changes.faces.kept(id), vec![face(&out.body)]);
            no_tool(&out.changes);
            let loss = usize::from(w == 5.);
            assert_eq!(out.body.vertices().len() + loss, blank.vertices().len());
            assert_eq!(out.body.edges().len() + loss, blank.edges().len());
            assert_eq!(out.body.faces().len(), blank.faces().len());
            let key = face(&out.body);
            let back = direct::move_faces(&out.body, &[key], by(4. - w), cx).unwrap();
            assert!((valid(&back.body, cx) - original).abs() < 1e-7);
            for v in blank.vertices() {
                assert!(
                    back.body
                        .vertices()
                        .any(|q| q.point().distance(v.point()) < 1e-7)
                );
            }
        }
    }
}

#[test]
fn a_long_ridge_must_reach_the_actual_plane_at_both_ends() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut points = Vec::new();
    for x in [-1e9, 1e9] {
        for (y, z) in [
            (-10., -10.),
            (10., -10.),
            (10., 10.),
            (-8., 10.),
            (-10., 8.),
        ] {
            points.push(Point3::new(x, y, z));
        }
    }
    let mut loops = vec![vec![4, 3, 2, 1, 0], vec![5, 6, 7, 8, 9]];
    for i in 0..5 {
        let j = (i + 1) % 5;
        loops.push(vec![i, j, j + 5, i + 5]);
    }
    let b = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let f = b.faces().find(sloped).unwrap();
    let Surface::Plane(s) = f.surface() else {
        panic!()
    };
    let n = s.frame().z().as_vec();
    let q = s.frame().origin() + Vec3::Z * 2.;
    // Travel at the stored origin is identical in all three cases.
    // At the other end the residual is over twice the model zone.
    for tilt in [0., 1.3e-14, -1.3e-14] {
        let frame = Frame::new(q, n + Vec3::X * tilt, Vec3::X).unwrap();
        let target = Surface::Plane(scx_surface::Plane::new(frame));
        let result = direct::replace_faces(&b, &[(f.id(), target)], cx);
        if tilt > 0. {
            if let Ok(out) = result {
                assert!(out.body.faces().any(|f| sloped(&f)));
            }
        } else {
            assert_eq!(result.unwrap().body.faces().len(), 6);
        }
    }
}

/// Two cuts share the lid, the skipped wall and another wall reached
/// past the original corner. The whole stock follows from its base.
#[test]
fn two_overlapping_bevels_can_return_to_their_full_ridges() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut points = Vec::new();
    for z in [0., 10.] {
        for (x, y) in [
            (0., 0.),
            (0.3, 4.8),
            (-0.6, 9.7),
            (-2.6, 14.3),
            (-1.2, -4.5),
        ] {
            points.push(Point3::new(x, y, z));
        }
    }
    let mut loops = vec![vec![4, 3, 2, 1, 0], vec![5, 6, 7, 8, 9]];
    for i in 0..5 {
        let j = (i + 1) % 5;
        loops.push(vec![i, j, j + 5, i + 5]);
    }
    let stock = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let want = valid(&stock, cx);
    let width = 1.8;
    let mut one = |edge| {
        let ask = BlendAsk {
            edges: vec![EdgeId::from_raw(edge)],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
            section: Section::Chord,
        };
        scx_blend::blend(&stock, &[ask], cx).unwrap().done.body
    };
    let cut = scx_boolean::boolean(&one(5), &one(7), scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 2);
    for _ in 0..2 {
        ids.reverse();
        for factor in [0.99, 1., 1.1] {
            let distance = mm(width * factor / 2f64.sqrt());
            let out = direct::move_faces(&cut, &ids, Motion::Offset(distance), cx).unwrap();
            let v = valid(&out.body, cx);
            if factor < 1. {
                assert!(v < want && out.body.faces().count() > stock.faces().count());
            } else {
                assert!((v - want).abs() < 1e-8);
                assert_eq!(out.body.faces().count(), stock.faces().count());
                for p in stock.vertices() {
                    assert!(
                        out.body
                            .vertices()
                            .any(|q| q.point().distance(p.point()) < 1e-7)
                    );
                }
            }
        }
    }
}

/// Two bevels of a narrow prism cut deeper. The edge between the first one and the lid flips
/// at the end panel that stops it, and takes the corner of the lid's edge on the wall beside:
/// that edge, between two faces that stay, keeps its far end and must not flip as well.
#[test]
fn a_lid_edge_whose_corner_a_flip_takes_does_not_pass_its_end() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // the prism less a bevel of 2.6 along each side from the third corner, the first one stopped square to
    // its side at the first corner, as the blend stopped it once (#4681)
    let points = [
        Point3::new(9.360866172913656, -6.256895334837535, -10.0),
        Point3::new(6.633216315168949, 8.333351721487066, -10.0),
        Point3::new(10.477769961397163, 4.874560994196418, -10.0),
        Point3::new(11.06532616860628, 3.869266078696056, -10.0),
        Point3::new(10.477769961397165, 4.874560994196418, 7.400128465564919),
        Point3::new(11.06532616860628, 3.8692660786960555, 7.754512369150412),
        Point3::new(6.63321631516895, 8.333351721487066, 7.4001284655649195),
        Point3::new(9.360866172913656, -6.256895334837535, 7.400128465564923),
        Point3::new(11.06532616860628, 3.869266078696056, 10.0),
        Point3::new(10.613983862352407, 1.1878508167168387, 10.0),
        Point3::new(9.879109395663, 2.550749180968486, 9.528095477438573),
        Point3::new(9.879109395663, 2.550749180968486, 10.0),
        Point3::new(10.598928648447037, 1.26838142065101, 10.0),
    ];
    let loops = [
        vec![0, 1, 2, 3],
        vec![3, 2, 4, 5],
        vec![2, 1, 6, 4],
        vec![1, 0, 7, 6],
        vec![0, 3, 5, 8, 9, 7],
        vec![4, 6, 10, 5],
        vec![8, 5, 10, 11],
        vec![9, 8, 11, 12],
        vec![7, 9, 12, 10, 6],
        vec![11, 10, 12],
    ];
    let cut = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let width = 2.5998715344350787;
    let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 2);
    // The prism less what lies past each bevel's plane, between the end panels beside it: the
    // convex pieces' volumes by clipping their planes, the piece past both counted once.
    for (deeper, want) in [(0.3, 477.345224), (1.7, 383.117565), (3., 295.620453)] {
        for _ in 0..2 {
            ids.reverse();
            let by = Motion::Offset(mm(-deeper * width / 2f64.sqrt()));
            let out = direct::move_faces(&cut, &ids, by, cx).unwrap();
            assert!((valid(&out.body, cx) - want).abs() < 1e-5);
            assert_eq!(out.body.faces().len(), cut.faces().len());
            no_tool(&out.changes);
        }
    }
    // Stop exactly where the lid, the wall, the stop and the bevel
    // meet. Re-select the bevels on this body, with no edge to flip.
    // Reversing the motion and continuing it open different diagonals.
    let touch = 0.00555011562069;
    let by = |factor: f64| Motion::Offset(mm(-factor * width / 2f64.sqrt()));
    let at = direct::move_faces(&cut, &ids, by(touch), cx)
        .unwrap()
        .body
        .compact()
        .0;
    assert_eq!(at.edges().len() + 1, cut.edges().len());
    assert!((valid(&at, cx) - 497.163313).abs() < 1e-5);
    let mut again: Vec<_> = at.faces().filter(sloped).map(scx_brep::Face::id).collect();
    assert_eq!(again.len(), 2);
    for target in [0., 0.1] {
        let reference = if target == 0. {
            cut.clone()
        } else {
            direct::move_faces(&cut, &ids, by(target), cx).unwrap().body
        };
        for _ in 0..2 {
            again.reverse();
            let out = direct::move_faces(&at, &again, by(target - touch), cx).unwrap();
            assert_eq!(out.body.edges().len(), reference.edges().len());
            assert!((valid(&out.body, cx) - valid(&reference, cx)).abs() < 1e-7);
            for p in reference.vertices() {
                assert!(
                    out.body
                        .vertices()
                        .any(|q| q.point().distance(p.point()) < 1e-7)
                );
            }
            no_tool(&out.changes);
        }
    }
}

/// Two wide bevels of a prism 2^30 tall whose walls lean by about 2e-14, inside what counts as
/// upright. The lean carries the ridges out by 2.3e-5, more than two zones, so a move that would
/// reach the wall straight above its foot still leaves a bevel of that width.
#[test]
fn a_tall_leaning_wall_keeps_its_bevel_until_the_actual_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let h = f64::from(1 << 30);
    let lean = 3. / f64::from(1 << 17);
    let foot = 10. + lean * (1. - 2. / h);
    let mut points = Vec::new();
    for s in [1., -1.] {
        for (x, y, z) in [
            (10., -10., -h),
            (10., 9., -h),
            (9., 10., -h),
            (8., -10., 0.),
            (8., 10., 0.),
            (9., 10., -1.),
            (foot, 19. - foot, 8. - foot),
            (foot, -10., 8. - foot),
        ] {
            points.push(Point3::new(s * x, y, z));
        }
    }
    let mut loops = vec![
        vec![3, 4, 12, 11],
        vec![8, 9, 10, 2, 1, 0],
        vec![2, 10, 13, 12, 4, 5],
        vec![8, 0, 7, 3, 11, 15],
    ];
    for side in [vec![3, 7, 6, 5, 4], vec![0, 1, 6, 7], vec![1, 2, 5, 6]] {
        loops.push(side.iter().map(|&i| i + 8).rev().collect());
        loops.push(side);
    }
    let cut = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    assert!(lean > 2. * cut.resolution().zone().mm());
    let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 2);
    for _ in 0..2 {
        ids.reverse();
        // Past the wall's foot, not at the wall's top.
        let short = Motion::Offset(mm((2. + 1. / f64::from(1 << 20)) / 2f64.sqrt()));
        let out = direct::move_faces(&cut, &ids, short, cx).unwrap();
        assert_eq!(out.body.faces().filter(sloped).count(), 2);
        assert_eq!(out.body.faces().len(), cut.faces().len());
        for past in [0., 1e-3] {
            let by = Motion::Offset(mm((2. + lean + past) / 2f64.sqrt()));
            let out = direct::move_faces(&cut, &ids, by, cx).unwrap();
            assert_eq!(out.body.faces().len(), cut.faces().len() - 2);
            for (x, y) in [(10. + lean, -10.), (10. + lean, 9. - lean), (9., 10.)] {
                for s in [1., -1.] {
                    let q = Point3::new(s * x, y, 0.);
                    assert!(
                        out.body.vertices().any(|v| v.point().distance(q) < 1e-6),
                        "{q:?}"
                    );
                }
            }
        }
    }
}

/// Two wide bevels of a prism whose upright sides stand 2.3e-5 past the asked planes at the lid.
/// Those planes are the same whether their origins lie beside the body or 2^40 out along them,
/// where the rounded difference to a corner of the ridge is that whole gap short. Neither may
/// take the bevels away; a plane through the ridge itself does, from near or from 2^30 out.
/// From 2^40 out the corners of the narrow bevel cannot be shown on the plane: that refuses.
#[test]
fn a_target_with_a_far_origin_keeps_the_bevel_short_of_its_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let lean = 3. / f64::from(1 << 17);
    let w = 10. + lean;
    let mut points = Vec::new();
    for s in [1., -1.] {
        for (x, y, z) in [
            (w, -10., -20.),
            (w, 19. - w, -20.),
            (9., 10., -20.),
            (8., -10., 0.),
            (8., 10., 0.),
            (9., 10., -1.),
            (w, 19. - w, 8. - w),
            (w, -10., 8. - w),
        ] {
            points.push(Point3::new(s * x, y, z));
        }
    }
    let mut loops = vec![
        vec![3, 4, 12, 11],
        vec![8, 9, 10, 2, 1, 0],
        vec![2, 10, 13, 12, 4, 5],
        vec![8, 0, 7, 3, 11, 15],
    ];
    for side in [vec![3, 7, 6, 5, 4], vec![0, 1, 6, 7], vec![1, 2, 5, 6]] {
        loops.push(side.iter().map(|&i| i + 8).rev().collect());
        loops.push(side);
    }
    let cut = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    assert!(lean / 2f64.sqrt() > cut.resolution().zone().mm());
    let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 2);
    // The plane s x + z = reach, from an origin `out` along it.
    let target = |body: &Brep, id: FaceId, reach: f64, out: f64| {
        let s = scx_bodyq::outward_plane(body, id)
            .unwrap()
            .outward
            .x
            .signum();
        let q = Point3::new(s * (out + reach), 0., -out);
        let frame = Frame::new(q, Vec3::new(s, 0., 1.), Vec3::Y).unwrap();
        let z = frame.z().as_vec();
        assert!(z.x.abs() == z.z && q.x.abs() - out == reach);
        (id, Surface::Plane(scx_surface::Plane::new(frame)))
    };
    let far = f64::from(1 << 30);
    for _ in 0..2 {
        ids.reverse();
        let with: Vec<_> = ids
            .iter()
            .map(|&id| target(&cut, id, 10., 1024. * far))
            .collect();
        assert!(matches!(
            direct::replace_faces(&cut, &with, cx),
            Err(scx_offset::OffsetError::Local(
                scx_local::LocalError::Refused(scx_local::LocalRefusal::Replace(
                    scx_local::ReplaceRefusal::GapDoesNotClose { .. }
                ))
            ))
        ));
        for out in [0., far] {
            let with: Vec<_> = ids.iter().map(|&id| target(&cut, id, 10., out)).collect();
            let made = direct::replace_faces(&cut, &with, cx).unwrap();
            assert_eq!(made.body.faces().filter(sloped).count(), 2, "{out}");
            assert_eq!(made.body.faces().len(), cut.faces().len());
        }
        for out in [0., far] {
            let with: Vec<_> = ids.iter().map(|&id| target(&cut, id, w, out)).collect();
            let made = direct::replace_faces(&cut, &with, cx).unwrap();
            assert_eq!(made.body.faces().len(), cut.faces().len() - 2, "{out}");
            for (x, y) in [(w, -10.), (w, 19. - w), (9., 10.)] {
                for q in [Point3::new(x, y, 0.), Point3::new(-x, y, 0.)] {
                    assert!(
                        made.body.vertices().any(|v| v.point().distance(q) < 1e-9),
                        "{q:?}"
                    );
                }
            }
        }
        // The bevels themselves can also have their origins far out.
        let with: Vec<_> = ids.iter().map(|&id| target(&cut, id, 8.5, far)).collect();
        let start = direct::replace_faces(&cut, &with, cx).unwrap().body;
        let from: Vec<_> = start
            .faces()
            .filter(sloped)
            .map(scx_brep::Face::id)
            .collect();
        for (reach, left) in [(10., 2), (w, 0)] {
            let with: Vec<_> = from
                .iter()
                .map(|&id| target(&start, id, reach, 0.))
                .collect();
            let made = direct::replace_faces(&start, &with, cx).unwrap();
            assert_eq!(made.body.faces().filter(sloped).count(), left);
        }
    }
}

/// Two broad bevels, each across two clipped corners of a prism 2e9 long. A target turned by
/// 1.3e-14 passes the middle of its ridge and misses one end by more than the zone.
#[test]
fn a_long_broad_bevel_must_reach_its_whole_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let l = 1e9;
    let mut points = Vec::new();
    for (x, y) in [
        (-l, 0.),
        (l, 0.),
        (l + 1., 1.),
        (l + 1., 19.),
        (l, 20.),
        (-l, 20.),
        (-l - 1., 19.),
        (-l - 1., 1.),
    ] {
        points.push(Point3::new(x, y, -10.));
    }
    for (s, back) in [(1., false), (1., true), (-1., true), (-1., false)] {
        for (x, y, z) in [(l + 1., 3., 10.), (l + 1., 1., 8.), (l, 0., 7.)] {
            points.push(Point3::new(s * x, if back { 20. - y } else { y }, z));
        }
    }
    let loops = vec![
        vec![8, 11, 14, 17],
        (0..8).rev().collect(),
        vec![19, 10, 9, 8, 17, 18],
        vec![13, 16, 15, 14, 11, 12],
        vec![0, 1, 10, 19],
        vec![4, 5, 16, 13],
        vec![2, 3, 12, 11, 8, 9],
        vec![6, 7, 18, 17, 14, 15],
        vec![1, 2, 9, 10],
        vec![3, 4, 13, 12],
        vec![5, 6, 15, 16],
        vec![7, 0, 19, 18],
    ];
    let cut = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 2);
    for _ in 0..2 {
        ids.reverse();
        for tilt in [0., 1.3e-14, -1.3e-14] {
            let with: Vec<_> = ids
                .iter()
                .map(|&id| {
                    let p = scx_bodyq::outward_plane(&cut, id).unwrap().outward;
                    let front = p.y < 0.;
                    let n = Vec3::new(if front { tilt } else { 0. }, p.y.signum(), 1.);
                    let q = Point3::new(0., if front { 0. } else { 20. }, 10.);
                    let frame = Frame::new(q, n, Vec3::X).unwrap();
                    (id, Surface::Plane(scx_surface::Plane::new(frame)))
                })
                .collect();
            let made = direct::replace_faces(&cut, &with, cx);
            if tilt == 0. {
                assert_eq!(made.unwrap().body.faces().len(), cut.faces().len() - 2);
            } else if let Ok(made) = made {
                assert!(made.body.faces().any(|f| sloped(&f)));
            }
        }
    }
}

/// A bevel under an overhang, moved out past its corner until it reaches the overhang's front:
/// both its short ends cross, and a face of four edges cannot lose both, so neither flips. The
/// unchanged edge beside one of them meets its far end there. With or without that squeeze the
/// crossed end stays crossed, so the replacement refuses; the move closes the bevel instead.
#[test]
fn a_blocked_flip_beside_a_met_edge_stays_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut points = Vec::new();
    for (y, front) in [(0., 0.5), (10., 3.)] {
        for (x, z) in [
            (0., -5.),
            (0., -1.),
            (-1., 0.),
            (front, 0.),
            (front, 3.),
            (-5., 3.),
            (-5., -5.),
        ] {
            points.push(Point3::new(x, y, z));
        }
    }
    let mut loops = vec![(0..7).collect::<Vec<_>>(), (7..14).rev().collect()];
    for i in 0..7 {
        let j = (i + 1) % 7;
        loops.push(vec![j, i, i + 7, j + 7]);
    }
    let cut = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let want = 452.5;
    assert!((valid(&cut, cx) - (want - 5.)).abs() < 1e-9);
    let f = cut.faces().find(sloped).unwrap();
    let id = f.id();
    let travel = 1.5 / 2f64.sqrt();
    let out = Vec3::new(1., 0., 1.) * (travel / 2f64.sqrt());
    let target = f
        .surface()
        .transformed(&Affine::translation(out))
        .unwrap()
        .0;
    let refused = scx_local::replace_faces(&cut, &[(id, target)], cx);
    assert!(matches!(
        refused,
        Err(scx_local::LocalError::Refused(
            scx_local::LocalRefusal::Replace(scx_local::ReplaceRefusal::GapDoesNotClose {
                cause: scx_local::GapCause::EdgeVanishes { .. },
                ..
            })
        ))
    ));
    let made = direct::move_faces(&cut, &[id], Motion::Offset(mm(travel)), cx).unwrap();
    assert!((valid(&made.body, cx) - want).abs() < 1e-9);
    assert_eq!(made.body.faces().len(), cut.faces().len() - 1);
}

/// The plane through `at` with normal `n` turned by `2^-47` towards the unit vector `side`,
/// written through an origin `out` along `side`: the same plane for every `out`.
fn leaning(at: Point3, n: Vec3, side: Vec3, out: f64) -> Surface {
    let lean = scx_num::fmath::powi(2., -47);
    let o = at + side * out - n * (lean * out);
    let to = Frame::new(o, n + side * lean, side.cross(n)).unwrap();
    Surface::Plane(scx_surface::Plane::new(to))
}

/// A frustum whose sides meet at height 10, its lid at 6. The travel is read over the lid,
/// so a plane that stops 6e-5 short of the tip leaves the lid wherever its origin is.
#[test]
fn a_replaced_end_closes_the_same_through_any_origin() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let b = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., 6.),
            p(4., 0., 6.),
            p(0., 4., 6.),
        ],
        &[
            vec![0, 2, 1],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
        cx,
    )
    .unwrap()
    .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    for (short, faces) in [(two(-14), 5), (0., 4), (-0.25, 4)] {
        for out in [0., two(33), -two(33)] {
            let asked = leaning(p(0., 0., 10. - short), Vec3::Z, Vec3::X, out);
            let made = direct::replace_faces(&b, &[(lid, asked)], cx).unwrap();
            assert_eq!(made.body.faces().len(), faces, "{short:e} from {out:e}");
            assert!((valid(&made.body, cx) - 500. / 3.).abs() < 1e-7);
        }
    }
}

/// A chamfer ending on a cylinder, replaced by a plane that stops 2e-6 short of the edge it
/// was cut from, reaches it at its far end (`y = 11`) and so is past the rest, or passes it.
/// Only the first may not close.
#[test]
fn a_replaced_bevel_reaches_its_edge_the_same_through_any_origin() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let (stock, b, id) = beside_a_post(cx);
    let n = Vec3::new(-1., 0., 1.) * core::f64::consts::FRAC_1_SQRT_2;
    let whole = valid(&stock, cx);
    for (short, closes) in [(two(-19), false), (0., true), (-two(-19), true)] {
        for out in [0., two(28), -two(28)] {
            let at = Point3::new(-10., 11., 9.) - n * short;
            let made = direct::replace_faces(&b, &[(id, leaning(at, n, Vec3::Y, out))], cx);
            let closed = made.as_ref().is_ok_and(|m| m.body.face(id).is_none());
            assert_eq!(closed, closes, "{short:e} from {out:e}: {:?}", made.err());
            if let (true, Ok(made)) = (closes, made) {
                assert_eq!(made.body.faces().len(), stock.faces().len());
                assert!((valid(&made.body, cx) - whole).abs() < 1e-7);
            }
        }
    }
}

/// A bar over 900 long with a round end, its sharp edge along `x = -100, z = 50`, and a bevel on it
/// 128 wide and `h` high at `y = 0`, higher by `lean` for each unit of `y`.
fn shallow(bevel: Option<[f64; 2]>, cx: &mut Cx<'_>) -> Brep {
    let points: Vec<_> = [0., 1100.]
        .into_iter()
        .flat_map(|y| {
            let mut side = vec![[-100., 0.], [100., 0.], [100., 50.]];
            match bevel {
                Some([h, lean]) => {
                    side.extend([
                        [28. + 128. * y * lean / h, 50.],
                        [-100., 50. - h - y * lean],
                    ]);
                }
                None => side.push([-100., 50.]),
            }
            side.into_iter().map(move |[x, z]| Point3::new(x, y, z))
        })
        .collect();
    let k = points.len() / 2;
    let mut faces = vec![(0..k).collect::<Vec<_>>(), (k..2 * k).rev().collect()];
    faces.extend((0..k).map(|i| {
        let j = (i + 1) % k;
        vec![j, i, i + k, j + k]
    }));
    let bar = scx_make::polyhedron(&points, &faces, cx).unwrap().body;
    let bit = scx_make::cylinder(&frame(0., 1324., -10.), mm(400.), mm(70.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&bar, &bit, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The plane asked for reaches the sharp edge at one end, `y = 0`. The bevel, 2^-15 high, or the
/// plane leans by 2^-47. Leaning back the plane stops 7e-12 short at the other end, which is 3e-5
/// along the wide rail: the bevel is still there. Leaning on, it is past the edge everywhere.
#[test]
fn a_shallow_bevel_reached_at_one_end_only_stays() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let sharp = shallow(None, cx);
    let whole = valid(&sharp, cx);
    let (h, l) = (two(-15), two(-47));
    // The bevel's lean, the plane's own beside it, and whether all of the edge is reached.
    for (lean, turn, closes) in [
        (0., Some(Vec3::Y), false),
        (0., Some(-Vec3::Y), true),
        (l, None, false),
        (-l, None, true),
    ] {
        let b = shallow(Some([h, lean]), cx);
        let bevel = b
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let z = p.frame().z().as_vec();
                z.x != 0. && z.z.abs() > 0.5
            })
            .unwrap();
        let Surface::Plane(plane) = bevel.surface() else {
            unreachable!()
        };
        let n = plane.frame().z().as_vec();
        let n = if n.z < 0. { -n } else { n };
        let at = Point3::new(-100., 0., 50.);
        let asked = match turn {
            Some(side) => leaning(at, n, side, 0.),
            None => Surface::Plane(scx_surface::Plane::new(Frame::new(at, n, Vec3::Y).unwrap())),
        };
        let mut all = vec![direct::replace_faces(&b, &[(bevel.id(), asked)], cx)];
        if turn.is_none() && !closes {
            let by = Motion::Offset(mm(h * n.z));
            all.push(direct::move_faces(&b, &[bevel.id()], by, cx));
        }
        for made in all {
            let closed = made
                .as_ref()
                .is_ok_and(|m| m.body.face(bevel.id()).is_none());
            assert_eq!(closed, closes, "{lean:e} {turn:?}: {:?}", made.err());
            if let (true, Ok(made)) = (closes, made) {
                assert_eq!(made.body.faces().len(), sharp.faces().len());
                assert!((valid(&made.body, cx) - whole).abs() < 1e-5);
            }
        }
    }
}

/// The shallow bar turned by 45 degrees about the y axis, its wall on `x = z` and its top on
/// `x + z = 19 * 2^-20`, 860 wide where the bevel through the origin has not cut it yet. The top
/// is written through a point `out` from its edge; the whole stands `far` from the origin.
fn turned_bar(bevelled: bool, out: f64, far: f64, cx: &mut Cx<'_>) -> Brep {
    let t = 19. * scx_num::fmath::powi(2., -20);
    let k = scx_num::fmath::powi(2., -26);
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let top = t * c;
    let at = |u: f64, v: f64, y: f64| Point3::new(far + (u + v) * c, y, far + (v - u) * c);
    let mut side = vec![[0., -50.], [900., -50.], [900., top]];
    if bevelled {
        side.extend([[top / k, top], [0., 0.]]);
    } else {
        side.push([0., top]);
    }
    let n = side.len();
    let points: Vec<_> = [0., 1500.]
        .into_iter()
        .flat_map(|y| side.iter().map(move |&[u, v]| at(u, v, y)))
        .collect();
    let mut faces = vec![(0..n).collect::<Vec<_>>(), (n..2 * n).rev().collect()];
    faces.extend((0..n).map(|i| {
        let j = (i + 1) % n;
        vec![j, i, i + n, j + n]
    }));
    let bar = scx_make::polyhedron(&points, &faces, cx).unwrap().body;
    // The supports as they are meant, not as the rounded corners give them.
    let mut d = bar.edit();
    for f in bar.faces() {
        let Surface::Plane(plane) = f.surface() else {
            unreachable!()
        };
        let z = plane.frame().z().as_vec();
        let on = |p: Point3| {
            f.uses()
                .all(|u| (u.start().point() - p).dot(z).abs() < 1e-9)
        };
        let (o, m) = if z.y.abs() > 0.5 {
            continue;
        } else if on(at(0., 0., 0.)) && on(at(0., -50., 0.)) {
            (Point3::new(far, 0., far), Vec3::new(1., 0., -1.))
        } else if on(at(0., top, 0.)) && on(at(900., top, 0.)) {
            let o = Point3::new(far + (t / 2. + out), 0., far + (t / 2. - out));
            (o, Vec3::new(1., 0., 1.))
        } else if on(at(0., 0., 0.)) {
            (Point3::new(far, 0., far), Vec3::new(1. - k, 0., 1. + k))
        } else {
            continue;
        };
        let m = if m.dot(z) < 0. { -m } else { m };
        d.face_mut(f.id()).unwrap().surface =
            Surface::Plane(scx_surface::Plane::new(Frame::new(o, m, Vec3::Y).unwrap()));
    }
    for f in bar.faces() {
        d.write_pcurves(f.id(), cx.doc).unwrap();
    }
    let bar = d.finish(cx.doc).unwrap().0;
    let base = at(450., -60., 2000.);
    let bit = Frame::new(base, Vec3::new(1., 0., 1.), Vec3::Y).unwrap();
    let bit = scx_make::cylinder(&bit, mm(1000.), mm(80.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&bar, &bit, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// A bevel moved to within `2^-41` of its sharp edge, which leaves `2^-15` of it along the top.
/// The top written through a point 16384 out gives the edge's height only to 7e-13, by plain
/// rounding on the far side of the stop. The bevel stays however the top is written. A move to
/// the edge, or `2^-28` past it, closes it.
#[test]
fn a_shallow_bevel_stays_however_the_stationary_top_is_written() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let t = 19. * two(-20);
    for far in [0., 4096.] {
        let sharp = turned_bar(false, 0., far, cx);
        let whole = valid(&sharp, cx);
        for out in [0., 16384. - t / 2.] {
            let b = turned_bar(true, out, far, cx);
            let bevel = b
                .faces()
                .find(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return false;
                    };
                    let z = p.frame().z().as_vec();
                    (z.x - z.z).abs() > 1e-9 && (z.x + z.z).abs() > 1.
                })
                .unwrap();
            let Surface::Plane(plane) = bevel.surface() else {
                unreachable!()
            };
            let n = plane.frame().z().as_vec();
            let n = if n.z < 0. { -n } else { n };
            for (past, closes) in [(-two(-41), false), (0., true), (two(-28), true)] {
                let by = (n.x + n.z) * t / 2. + past;
                let to = bevel
                    .surface()
                    .transformed(&Affine::translation(n * by))
                    .unwrap()
                    .0;
                let by = Motion::Offset(mm(by));
                let mut all = vec![direct::move_faces(&b, &[bevel.id()], by, cx)];
                if far == 0. {
                    // Far out the stop is less than the asked plane's origin can hold.
                    all.push(direct::replace_faces(&b, &[(bevel.id(), to)], cx));
                }
                for made in all {
                    let closed = made
                        .as_ref()
                        .is_ok_and(|m| m.body.face(bevel.id()).is_none());
                    assert_eq!(
                        closed,
                        closes,
                        "{past:e}, {out} out, {far}: {:?}",
                        made.err()
                    );
                    if let (true, Ok(made)) = (closes, made) {
                        assert_eq!(made.body.faces().len(), sharp.faces().len());
                        assert!((valid(&made.body, cx) - whole).abs() < 1e-4);
                    }
                }
            }
        }
    }
}

/// The mouths of a hollow ball separate when the ball leaves the
/// ridge. Growing it again must recover the interrupted ridge.
#[test]
fn split_and_rejoin_the_mouth_of_a_spherical_recess() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_offset::direct::move_faces;

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);

    let block = scx_make::block(&frame(-10., -10., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let ball = frame(0., 7., 6.);
    let recess = |r, cx: &mut Cx<'_>| {
        let tool = scx_make::sphere(&ball, mm(r), cx).unwrap().body;
        boolean(&block, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let mut body = recess(5.5, cx);
    let mut id = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    for (dr, radius, mouths) in [(1., 4.5, 2), (-1., 5.5, 0), (2., 3.5, 1), (-2., 5.5, 0)] {
        let done = move_faces(&body, &[id], Motion::Offset(mm(dr)), cx).unwrap();
        let kept = done.changes.faces.kept(id);
        assert_eq!(kept.len(), 1);
        id = kept[0];
        body = done.body;
        let Surface::Sphere(s) = body.face(id).unwrap().surface() else {
            panic!()
        };
        assert_eq!(s.radius().mm(), radius);
        assert_eq!(s.frame().origin(), ball.origin());
        let holes = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(|f| f.loops().len() - 1)
            .sum::<usize>();
        assert_eq!(holes, mouths);
        let reference = recess(radius, cx);
        assert_eq!(body.edges().len(), reference.edges().len());
        assert_eq!(body.vertices().len(), reference.vertices().len());
        for v in reference.vertices() {
            assert!(
                body.vertices()
                    .any(|u| u.point().distance(v.point()) < 1e-8)
            );
        }
        assert!(
            scx_check::check(&body, cx, scx_check::Scope::Full)
                .unwrap()
                .is_clean()
        );
    }
}

/// A third window on y = 10 stays open as the two other windows meet
/// and separate. Its circle and seam vertex must remain selectable.
#[test]
fn a_persistent_window_keeps_its_rim_across_a_ridge_edit() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let block = scx_make::block(&frame(-10., -10., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let tool = scx_make::sphere(&frame(-7., 5.5, 6.), mm(4.8), cx)
        .unwrap()
        .body;
    let mut body = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let window = |b: &Brep| {
        let sphere = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap();
        let rim = sphere
            .uses()
            .find(|u| {
                u.edge().start().id() == u.edge().end().id()
                    && (u.start().point().y - 10.).abs() < 1e-8
            })
            .unwrap();
        (sphere.id(), rim.edge().id(), rim.start().id())
    };
    for dr in [-0.5, 0.5] {
        let (sphere, edge, vertex) = window(&body);
        let done = direct::move_faces(&body, &[sphere], Motion::Offset(mm(dr)), cx).unwrap();
        let (next, rim, seam) = window(&done.body);
        assert_eq!(done.changes.faces.kept(sphere), [next]);
        assert_eq!(done.changes.edges.kept(edge), [rim]);
        assert_eq!(done.changes.vertices.kept(vertex), [seam]);
        for u in body.face(sphere).unwrap().uses() {
            if u.edge().id() != edge {
                assert!(!done.changes.edges.kept(u.edge().id()).contains(&rim));
                assert!(!done.changes.vertices.kept(u.start().id()).contains(&seam));
            }
        }
        body = done.body;
    }
}

#[test]
fn the_two_sides_of_a_persistent_notch_keep_separate_history() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let block = scx_make::block(&frame(-10., -10., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let ball = scx_make::sphere(&frame(7., 6., 5.5), mm(5.2), cx)
        .unwrap()
        .body;
    let mut body = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    for dr in [-0.4, 0.4] {
        let sphere = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        let done = direct::move_faces(&body, &[sphere], Motion::Offset(mm(dr)), cx).unwrap();
        let mut sides = 0;
        for edge in body.edges() {
            let along = |p: Point3| (p.x - 10.).abs() < 1e-8 && (p.y - 10.).abs() < 1e-8;
            if !along(edge.start().point())
                || !along(edge.end().point())
                || !matches!(
                    edge.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Line(_),
                        ..
                    }
                )
            {
                continue;
            }
            let kept = done.changes.edges.kept(edge.id());
            assert_eq!(kept.len(), 1);
            let after = done.body.edge(kept[0]).unwrap();
            for (v, w) in [(edge.start(), after.start()), (edge.end(), after.end())] {
                assert_eq!(done.changes.vertices.kept(v.id()), [w.id()]);
            }
            sides += 1;
        }
        assert_eq!(sides, 2);
        body = done.body;
    }
}

/// The y wall keeps its notch as a second notch opens across x/z.
/// After swapping x and y, the same persistent notch also crosses
/// the sphere seam. Its lower crossing survives and the upper one
/// goes away. Only arcs on the same side of the lower crossing join.
#[test]
fn a_persistent_notch_carries_its_arc_across_a_recut() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let block = scx_make::block(&frame(-10., -10., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    for split in [false, true] {
        let axes = if split {
            frame(6., 7., 5.5)
        } else {
            frame(7., 6., 5.5)
        };
        let ball = scx_make::sphere(&axes, mm(5.2), cx).unwrap().body;
        let mut body = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let rim = |b: &Brep| {
            let mut edges = Vec::new();
            let mut lower = None;
            for e in b.edges() {
                let scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    ..
                } = e.shape()
                else {
                    continue;
                };
                let p = c.frame().origin();
                let on_wall = if split { p.x } else { p.y };
                if (on_wall - 10.).abs() > 1e-8 {
                    continue;
                }
                let mut below = false;
                for v in [e.start(), e.end()] {
                    let q = v.point();
                    if split && (q.y - 7.).abs() < 1e-8 && q.z < 5.5 {
                        lower = Some(v.id());
                    }
                    if split && (q.y - 10.).abs() < 1e-8 && q.z < 5.5 {
                        below = true;
                    }
                }
                edges.push((e.id(), below));
            }
            (edges, lower)
        };
        for dr in [-0.4, 0.4] {
            let sphere = body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Sphere(_)))
                .unwrap()
                .id();
            let done = direct::move_faces(&body, &[sphere], Motion::Offset(mm(dr)), cx).unwrap();
            let (before, old) = rim(&body);
            let (after, new) = rim(&done.body);
            let sizes = match (split, dr < 0.) {
                (false, _) => (1, 1),
                (true, true) => (3, 2),
                (true, false) => (2, 3),
            };
            assert_eq!((before.len(), after.len()), sizes);
            if split {
                assert_eq!(done.changes.vertices.kept(old.unwrap()), [new.unwrap()]);
            }
            for edge in body.edges() {
                let kept = done.changes.edges.kept(edge.id());
                for &(id, below) in &after {
                    assert_eq!(kept.contains(&id), before.contains(&(edge.id(), below)));
                }
                if before.iter().any(|&(id, _)| id == edge.id()) {
                    assert!(kept.iter().all(|k| after.iter().any(|&(id, _)| id == *k)));
                }
            }
            body = done.body;
        }
    }
}

/// Block 30 x 20 x 20 less the ball of radius `r` whose centre is 5 inside the walls y = 20 and
/// z = 20, their ridge sqrt(50) away, less `others` first.
fn recessed(r: f64, others: &[Brep], cx: &mut Cx<'_>) -> (Brep, FaceId) {
    use scx_boolean::{BooleanOp::Subtract, boolean};
    let mut body = scx_make::block(&frame(0., 0., 0.), [mm(30.), mm(20.), mm(20.)], cx)
        .unwrap()
        .body;
    let ball = scx_make::sphere(&frame(15., 15., 15.), mm(r), cx)
        .unwrap()
        .body;
    for tool in others.iter().chain([&ball]) {
        body = boolean(&body, tool, Subtract, cx).unwrap().body;
    }
    let id = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    (body, id)
}

/// The rest of the body is none of the recess's business: a bore through the top, a slot across
/// the same ridge and two voids, a box and a ball, all stay while the mouths part and join again.
#[test]
fn a_recess_parts_and_rejoins_beside_other_features() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let bore = scx_make::cylinder(&frame(4., 5., -1.), mm(2.), mm(22.), cx)
        .unwrap()
        .body;
    let mut block = |o: [f64; 3], s: [f64; 3]| {
        scx_make::block(&frame(o[0], o[1], o[2]), s.map(mm), cx)
            .unwrap()
            .body
    };
    let slot = block([2., 17., 17.], [3., 5., 5.]);
    let void = block([22., 2., 2.], [3.; 3]);
    let pearl = scx_make::sphere(&frame(24., 4., 14.), mm(2.), cx)
        .unwrap()
        .body;
    let (body, _) = recessed(7.5, &[bore, slot, void, pearl], cx);
    let id = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(s) if s.radius() == mm(7.5)))
        .unwrap()
        .id();
    let whole = valid(&body, cx);

    // Radius 6: two windows, each a cap 1 high off the ball, and the ridge is whole again.
    let parted = direct::move_faces(&body, &[id], Motion::Offset(mm(1.5)), cx).unwrap();
    let pi = std::f64::consts::PI;
    let stock = 12000. - 80. * pi - 2. * 27. - 32. / 3. * pi;
    let want = stock - (4. / 3. * pi * 216. - 2. * pi * 17. / 3.);
    assert!((valid(&parted.body, cx) - want).abs() < 1e-6);
    assert_eq!(parted.body.faces().len(), body.faces().len());
    let [next] = parted.changes.faces.kept(id)[..] else {
        panic!("{:?}", parted.changes.faces.kept(id))
    };
    no_tool(&parted.changes);
    let others = |b: &Brep| {
        b.faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Cylinder(_))
                    || f.uses().all(|u| u.start().point().y < 18.)
            })
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>()
    };
    for f in others(&body) {
        assert_eq!(parted.changes.faces.kept(f), [f]);
    }

    let joined = direct::move_faces(&parted.body, &[next], Motion::Offset(mm(-1.5)), cx).unwrap();
    assert!((valid(&joined.body, cx) - whole).abs() < 1e-6);
    assert_eq!(joined.body.edges().len(), body.edges().len());
    assert_eq!(joined.body.vertices().len(), body.vertices().len());
}

/// At the event itself the two windows touch in a point of the ridge, and a ball that has just
/// left a wall touches it in one: both are refused, naming the ball.
#[test]
fn a_recess_that_only_touches_a_ridge_or_a_wall_is_refused() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for (from, to) in [(7.5, 50_f64.sqrt()), (6., 50_f64.sqrt()), (7.5, 5.)] {
        let (body, id) = recessed(from, &[], cx);
        let out = direct::move_faces(&body, &[id], Motion::Offset(mm(from - to)), cx);
        assert!(
            matches!(
                out,
                Err(scx_offset::OffsetError::Unsupported(_) | scx_offset::OffsetError::Local(_))
            ),
            "{from} -> {to}: {out:?}"
        );
    }
    for to in [7.06, 7.08, 5.01] {
        let (body, id) = recessed(if to > 7.07 { 6. } else { 7.5 }, &[], cx);
        let from = if to > 7.07 { 6. } else { 7.5 };
        let out = direct::move_faces(&body, &[id], Motion::Offset(mm(from - to)), cx).unwrap();
        let (want, _) = recessed(to, &[], cx);
        let gap = valid(&out.body, cx) - valid(&want, cx);
        assert!(gap.abs() < 1e-6, "{from} -> {to}: {gap}");
    }
}

/// A hole that opens into the recess is part of its wall: nothing is healed over it, so the recess is
/// not drawn back from the ridge. Grown across it, the recess is cut at the ridge and keeps the hole:
/// it is the part made with the larger ball.
#[test]
fn a_recess_with_a_bore_in_it_is_cut_at_a_ridge_and_not_filled_across_it() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let bore = scx_make::cylinder(&frame(15., 15., -1.), mm(2.), mm(22.), cx)
        .unwrap()
        .body;
    let bore = std::slice::from_ref(&bore);
    let (body, id) = recessed(7.5, bore, cx);
    let out = direct::move_faces(&body, &[id], Motion::Offset(mm(1.5)), cx);
    assert!(out.is_err(), "7.5 -> 6: {out:?}");
    for to in [7.08, 7.5, 8.] {
        let (body, id) = recessed(6., bore, cx);
        let out = direct::move_faces(&body, &[id], Motion::Offset(mm(6. - to)), cx).unwrap();
        let (want, _) = recessed(to, bore, cx);
        let gap = valid(&out.body, cx) - valid(&want, cx);
        assert!(gap.abs() < 1e-6, "6 -> {to}: {gap}");
        assert_eq!(out.body.faces().count(), want.faces().count(), "6 -> {to}");
        assert_eq!(out.body.edges().count(), want.edges().count(), "6 -> {to}");
    }
}

/// The first block with its recess (centre (0, 7, 6), radius 5.5) and a plain block 20 beside it,
/// joined in either order.
fn recess_beside_a_block(swapped: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    use scx_boolean::{
        BooleanOp::{Subtract, Union},
        boolean,
    };
    let first = cube(cx);
    let ball = scx_make::sphere(&frame(0., 7., 6.), mm(5.5), cx)
        .unwrap()
        .body;
    let first = boolean(&first, &ball, Subtract, cx).unwrap().body;
    let second = scx_make::block(&frame(30., -10., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let (a, b) = if swapped {
        (&second, &first)
    } else {
        (&first, &second)
    };
    let body = boolean(a, b, Union, cx).unwrap().body;
    assert_eq!(body.lumps().count(), 2);
    let id = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    (body, id)
}

/// Only the solid the recess is in may be cut. Moved into the other block it is refused, moved
/// along its own it leaves that block as it was, and moved out into the open it is healed.
#[test]
fn a_recess_is_not_moved_into_another_solid() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let pi = std::f64::consts::PI;
    for swapped in [false, true] {
        let (body, id) = recess_beside_a_block(swapped, cx);
        let far: Vec<_> = body
            .faces()
            .filter(|f| f.uses().all(|u| u.start().point().x > 20.))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(far.len(), 6);
        // Across the first wall of the other block's ridge, and wholly inside that block.
        for v in [Vec3::new(40., -4., 0.), Vec3::new(40., -7., -6.)] {
            let out = direct::move_faces(&body, &[id], Motion::Translate(v), cx);
            assert!(
                matches!(
                    out,
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::TopologyChanges { .. }
                    ))
                ),
                "{swapped} {v:?}: {out:?}"
            );
        }
        for (v, sphere) in [
            (Vec3::new(0., -4., 0.), true),
            (Vec3::new(20., -4., 0.), false),
        ] {
            let out = direct::move_faces(&body, &[id], Motion::Translate(v), cx).unwrap();
            // Centre (0, 3, 6): one cap 1.5 high stands out over z = 10.
            let gone = if sphere {
                4. / 3. * pi * 166.375 - pi * 2.25 * 15. / 3.
            } else {
                0.
            };
            let got = valid(&out.body, cx);
            assert!(
                (got - (16000. - gone)).abs() < 1e-6,
                "{swapped} {v:?}: {got}"
            );
            assert_eq!(out.body.lumps().count(), 2);
            assert_eq!(out.changes.faces.kept(id).len(), usize::from(sphere));
            for f in &far {
                assert_eq!(out.changes.faces.kept(*f), [*f]);
                assert_eq!(
                    out.body.face(*f).unwrap().uses().count(),
                    body.face(*f).unwrap().uses().count()
                );
            }
            no_tool(&out.changes);
        }
    }
}

/// A ball through the three ridges of a corner and short of the corner itself cuts its tip loose.
/// Both solids stay. The volume is the block less the ball and its three caps, with the parts
/// beyond two walls added back (a sum along each ridge).
#[test]
fn a_recess_that_cuts_a_corner_loose_keeps_the_tip() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let block = scx_make::block(&frame(0., 0., 0.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let ball = scx_make::sphere(&frame(4., 6., 5.), mm(7.5), cx)
        .unwrap()
        .body;
    let body = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    assert_eq!(body.lumps().count(), 1);
    let id = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let out = direct::move_faces(&body, &[id], Motion::Offset(mm(-0.5)), cx).unwrap();
    let got = valid(&out.body, cx);
    assert!((got - 6465.074730).abs() < 1e-6, "{got}");
    assert_eq!(out.body.lumps().count(), 2);
    let solid = |f: FaceId| {
        let f = out.body.face(f).unwrap();
        [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back]
            .map(|s| f.shell(s).region())
            .into_iter()
            .find(|r| r.is_solid())
            .unwrap()
            .id()
    };
    // The ball had parted the wall x = 0 already: the tip keeps the piece at the corner, the
    // rest the other. The ball and the two other walls there part now.
    for f in body.faces() {
        let kept = out.changes.faces.kept(f.id());
        let on: std::collections::BTreeSet<_> = kept.iter().map(|&k| solid(k)).collect();
        let at_corner = f
            .uses()
            .any(|u| u.start().point().distance(Point3::ORIGIN) < 1e-9);
        let on_x = f.uses().all(|u| u.start().point().x.abs() < 1e-9);
        let want = if f.id() == id || (at_corner && !on_x) {
            2
        } else {
            1
        };
        assert_eq!((kept.len(), on.len()), (want, want), "{:?}", f.id());
        if on_x {
            let g = out.body.face(kept[0]).unwrap();
            let still = g
                .uses()
                .any(|u| u.start().point().distance(Point3::ORIGIN) < 1e-9);
            assert_eq!(still, at_corner);
        }
    }
    no_tool(&out.changes);
}

/// A groove leaves an arc in the same outer loop of the wall y = 10 as the ball's notch, which
/// stays while the ridge x, z opens and closes. Each arc is carried to itself.
#[test]
fn a_far_arc_in_the_wall_of_a_recess_is_not_taken_for_its_notch() {
    use scx_boolean::{BooleanOp::Subtract, boolean};
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let along_y = Frame::new(Point3::new(-10., -15., 0.), Vec3::Y, Vec3::X).unwrap();
    let groove = scx_make::cylinder(&along_y, mm(2.), mm(30.), cx)
        .unwrap()
        .body;
    let block = cube(cx);
    let grooved = boolean(&block, &groove, Subtract, cx).unwrap().body;
    let cut = |r: f64, cx: &mut Cx<'_>| {
        let ball = scx_make::sphere(&frame(7., 6., 5.5), mm(r), cx)
            .unwrap()
            .body;
        boolean(&grooved, &ball, Subtract, cx).unwrap().body
    };
    // The arcs on y = 10: the groove's, and the ball's.
    let arcs = |b: &Brep| {
        let (mut far, mut near) = (Vec::new(), Vec::new());
        for e in b.edges() {
            let scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } = e.shape()
            else {
                continue;
            };
            let o = c.frame().origin();
            if (o.y - 10.).abs() < 1e-8 {
                if o.x < 0. { &mut far } else { &mut near }.push(e.id());
            }
        }
        (far, near)
    };
    let mut body = cut(5.2, cx);
    for (dr, r) in [(-0.4, 5.6), (0.4, 5.2)] {
        let sphere = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        let (far, near) = arcs(&body);
        assert_eq!((far.len(), near.len()), (1, 1));
        let shared = body.faces().any(|f| {
            f.loops().next().is_some_and(|l| {
                let on: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
                on.contains(&far[0]) && on.contains(&near[0])
            })
        });
        assert!(shared);
        let done = direct::move_faces(&body, &[sphere], Motion::Offset(mm(dr)), cx).unwrap();
        let (far_after, near_after) = arcs(&done.body);
        assert_eq!(done.changes.edges.kept(far[0]), far_after);
        assert_eq!(done.changes.edges.kept(near[0]), near_after);
        let want = cut(r, cx);
        let gap = valid(&done.body, cx) - valid(&want, cx);
        assert!(gap.abs() < 1e-6, "{r}: {gap}");
        body = done.body;
    }
}

/// The bore has 0.1 of stock left at the ridge. A 0.25 chamfer
/// breaks into it. Returning to width 0.1 just touches the circle,
/// then a complete hole opens in the top and the bevel can vanish.
#[test]
fn a_returning_bevel_releases_a_bore_before_closing() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = scx_make::block(&Frame::WORLD, [mm(10.), mm(10.), mm(4.)], cx)
        .unwrap()
        .body;
    let drill = scx_make::cylinder(&frame(8.9, 5., -1.), mm(1.), mm(6.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &drill, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x - 10.).abs() < 1e-8 && (p.z - 4.).abs() < 1e-8
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.25))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = cut.faces().find(sloped).unwrap().id();
    let volume = valid(&stock, cx);
    let mut low = PlainCx::with_budget(10);
    assert!(matches!(
        direct::move_faces(&cut, &[id], Motion::Offset(mm(0.15)), &mut low.cx(&doc)),
        Err(scx_offset::OffsetError::Exhausted)
    ));
    for width in [0.1_f64, 0.099, 0.05, 0., -0.03] {
        let offset = mm((0.25 - width) / 2f64.sqrt());
        let out = direct::move_faces(&cut, &[id], Motion::Offset(offset), cx).unwrap();
        no_tool(&out.changes);
        let left = width.max(0.);
        let want = volume - 5. * left * left;
        assert!((valid(&out.body, cx) - want).abs() < 1e-8);
        if width <= 0. {
            assert!(!out.body.faces().any(|f| sloped(&f)));
            assert!(out.changes.faces.kept(id).is_empty());
        } else {
            let face = out.body.faces().find(sloped).unwrap().id();
            assert_eq!(out.changes.faces.kept(id), [face]);
            let back = direct::move_faces(&out.body, &[face], Motion::Offset(mm(-offset.mm())), cx)
                .unwrap();
            assert!((valid(&back.body, cx) - valid(&cut, cx)).abs() < 1e-8);
        }
    }
}

/// The block 10 x 10 x 4 less `drills`, before and after its top edge over x = 10 is
/// chamfered by 0.25, and the bevel.
fn drilled(drills: &[(Frame, f64)], cx: &mut Cx<'_>) -> (Brep, Brep, FaceId) {
    let size = [mm(10.), mm(10.), mm(4.)];
    let mut stock = scx_make::block(&Frame::WORLD, size, cx).unwrap().body;
    for (at, long) in drills {
        let drill = scx_make::cylinder(at, mm(1.), mm(*long), cx).unwrap().body;
        stock = scx_boolean::boolean(&stock, &drill, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    let on = |p: Point3| (p.x - 10.).abs() < 1e-8 && (p.z - 4.).abs() < 1e-8;
    let edge = stock
        .edges()
        .find(|e| on(e.start().point()) && on(e.end().point()))
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.25))),
        section: Section::Chord,
    };
    let cut = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
    let bevel = cut.faces().find(sloped).unwrap().id();
    (stock, cut, bevel)
}

/// Returned to the width 0.1, the bevel touches the bore's rim in one point and shares no edge
/// with the bore. From there it still closes at the ridge, and past it, on the
/// block with its whole bore, through or blind.
#[test]
fn a_bevel_closes_from_where_a_bore_touches_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for bottom in [-1., 2.] {
        let (stock, cut, bevel) = drilled(&[(frame(8.9, 5., bottom), 6. - bottom)], cx);
        let whole = valid(&stock, cx);
        let step = mm(0.15 / 2f64.sqrt());
        let touching = direct::move_faces(&cut, &[bevel], Motion::Offset(step), cx).unwrap();
        assert!((valid(&touching.body, cx) - (whole - 0.05)).abs() < 1e-8);
        let bevel = touching.changes.faces.kept(bevel)[0];
        for past in [0.1, 0.2] {
            let rest = Motion::Offset(mm(past / 2f64.sqrt()));
            let out = direct::move_faces(&touching.body, &[bevel], rest, cx).unwrap();
            no_tool(&out.changes);
            assert!((valid(&out.body, cx) - whole).abs() < 1e-8);
            assert_eq!(out.body.faces().count(), stock.faces().count());
            assert!(out.changes.faces.kept(bevel).is_empty());
            for f in touching.body.faces().filter(|f| f.id() != bevel) {
                assert_eq!(out.changes.faces.kept(f.id()).len(), 1);
            }
        }
    }
}

/// A bore that leans off the top's normal, and two bores in one bevel, are not released: the
/// move is refused, never built with a bore's wall run on.
#[test]
fn a_bevel_does_not_release_a_leaning_bore_or_two() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let lean = Vec3::new(0., 0.1, 1.);
    let leaning = Frame::new(Point3::new(8.9, 5., 4.) - lean * 8., lean, Vec3::X).unwrap();
    let two = [(frame(8.9, 2.5, -1.), 6.), (frame(8.9, 7., -1.), 6.)];
    for drills in [&[(leaning, 12.)][..], &two] {
        let (_, cut, bevel) = drilled(drills, cx);
        let out = direct::move_faces(&cut, &[bevel], Motion::Offset(mm(0.2 / 2f64.sqrt())), cx);
        assert!(matches!(
            out,
            Err(scx_offset::OffsetError::Local(
                scx_local::LocalError::Refused(_)
            ))
        ));
    }
}

/// On a turned body the bevel's place and the ridge are rounded at the size of its coordinates,
/// not of the last step. A last step of 0.05 to the ridge falls 1.8e-15 short here, and
/// 1.7e-12 at 1e5 off: within the rounding of the stored planes, so the bevel closes.
#[test]
fn a_bevel_closes_in_two_steps_on_a_turned_block() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let turned = Affine::rotation(Point3::ORIGIN, Vec3::X, 1e-3).unwrap();
    let turned_off = Affine::translation(Vec3::new(1e5, -7e4, 4e4))
        * Affine::rotation(Point3::new(0.3, -2., 5.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    for (place, near) in [(turned, 1e-8), (turned_off, 1e-6)] {
        let stock = scx_make::block(&Frame::WORLD, [mm(10.), mm(10.), mm(4.)], cx).unwrap();
        let drill = scx_make::cylinder(&frame(9.75, 5., -1.), mm(0.2), mm(6.), cx).unwrap();
        // The bevel cut by a plane, 0.125 wide.
        let slope = Vec3::new(1., 0., 1.) * core::f64::consts::FRAC_1_SQRT_2;
        let slab = Point3::new(9.875, -30., 4.) + slope.cross(Vec3::Y) * -30.;
        let slab = Frame::new(slab, slope, Vec3::Y).unwrap();
        let slab = scx_make::block(&slab, [mm(60.), mm(60.), mm(30.)], cx).unwrap();
        let mut cut = stock.body;
        for tool in [&drill.body, &slab.body] {
            cut = scx_boolean::boolean(&cut, tool, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let bevel = cut.faces().find(sloped).unwrap().id();
        let mut edit = cut.edit();
        edit.transform(&place, &doc).unwrap();
        let cut = edit.finish(&doc).unwrap().0;
        let per = 2f64.sqrt();
        let touch = Motion::Offset(mm((0.125 - 0.05) / per));
        let first = direct::move_faces(&cut, &[bevel], touch, cx).unwrap();
        let bevel = first.changes.faces.kept(bevel)[0];
        let rest = Motion::Offset(mm(0.05 / per));
        let out = direct::move_faces(&first.body, &[bevel], rest, cx).unwrap();
        assert!(out.changes.faces.kept(bevel).is_empty());
        let whole = 400. - 0.16 * core::f64::consts::PI;
        assert!((valid(&out.body, cx) - whole).abs() < near);
    }
}

/// Moving the walls can separate the openings of a stationary recess.
/// A third mouth on X can leave the top in two pieces before the move.
#[test]
fn walls_pass_a_stationary_recess_at_a_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (dims, centre, r, travel) in [
        ([20., 20., 20.], frame(0., 7., 6.), 5.5, 1.),
        ([23., 23.5, 18.], frame(6., 5., 8.), 7., 0.2),
        ([23., 23.5, 18.], frame(6., 5., 8.), 7., 0.4),
    ] {
        let ball = scx_make::sphere(&centre, mm(r), cx).unwrap().body;
        // Scaling the cut also scales the recorded reach of its straight trims.
        for k in [1., 2.] {
            for group in 0..3 {
                let fresh = |y: f64, cx: &mut Cx<'_>| {
                    let x = if group > 0 { y } else { 0. };
                    let [w, h, l] = dims;
                    let block = scx_make::block(
                        &frame(-0.5 * w - x, -0.5 * h, -0.5 * l),
                        [w + x, h + y, l].map(mm),
                        cx,
                    )
                    .unwrap()
                    .body;
                    let made =
                        scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
                            .unwrap()
                            .body
                            .compact()
                            .0;
                    if k == 1. {
                        return made;
                    }
                    let mut draft = made.edit();
                    draft
                        .transform(&Affine::uniform_scaling(Point3::ORIGIN, k).unwrap(), &doc)
                        .unwrap();
                    draft.finish(&doc).unwrap().0
                };
                let mut b = fresh(0., cx);
                for (by, at) in [(travel, travel), (-travel, 0.)] {
                    let id = |n| {
                        b.faces()
                        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.99))
                        .unwrap()
                        .id()
                    };
                    let mut ids = vec![id(Vec3::Y)];
                    if group > 0 {
                        ids.push(id(-Vec3::X));
                    }
                    if group == 2 {
                        ids.reverse();
                    }
                    let made =
                        direct::move_faces(&b, &ids, Motion::Offset(mm(k * by)), cx).unwrap();
                    no_tool(&made.changes);
                    for i in ids {
                        assert_eq!(made.changes.faces.kept(i).len(), 1);
                    }
                    let sphere = b
                        .faces()
                        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
                        .unwrap()
                        .id();
                    let kept = made.changes.faces.kept(sphere);
                    assert_eq!(kept.len(), 1);
                    assert!(
                        matches!(made.body.face(kept[0]).unwrap().surface(),Surface::Sphere(s) if s.frame().origin() == Point3::ORIGIN + (centre.origin()-Point3::ORIGIN)*k && s.radius() == mm(k*r))
                    );
                    b = made.body.compact().0;
                    let want = fresh(at, cx);
                    assert!((valid(&b, cx) - valid(&want, cx)).abs() < 1e-6);
                    assert_eq!(b.faces().len(), want.faces().len());
                    assert_eq!(b.edges().len(), want.edges().len());
                    for p in want.vertices() {
                        assert!(b.vertices().any(|q| q.point().distance(p.point()) < 1e-6));
                    }
                }
            }
        }
    }
}

/// The block from `lo` to `hi` less the ball about `c`.
fn balled(
    [lx, ly, lz]: [f64; 3],
    [hx, hy, hz]: [f64; 3],
    [x, y, z]: [f64; 3],
    r: f64,
    cx: &mut Cx<'_>,
) -> Brep {
    let size = [hx - lx, hy - ly, hz - lz].map(mm);
    let block = scx_make::block(&frame(lx, ly, lz), size, cx).unwrap();
    let ball = scx_make::sphere(&frame(x, y, z), mm(r), cx).unwrap();
    scx_boolean::boolean(
        &block.body,
        &ball.body,
        scx_boolean::BooleanOp::Subtract,
        cx,
    )
    .unwrap()
    .body
    .compact()
    .0
}

/// The faces of `b` that look along `n`.
fn looking(b: &Brep, n: Vec3) -> Vec<FaceId> {
    b.faces()
        .filter(
            |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.99),
        )
        .map(scx_brep::Face::id)
        .collect()
}

/// A ball across a narrow block parts its top. Picked whole, the top goes up
/// past the two ridges and is one wall with a window, and comes down into two
/// again. One of its pieces is not the wall.
#[test]
fn a_top_the_recess_has_parted_moves_whole_past_its_ridges() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (lo, hi, c, r) = ([-10., -4., -10.], [10., 4., 10.], [0., 0., 6.], 6.);
    let b = balled(lo, hi, c, r, cx);
    let start = valid(&b, cx);
    let top = looking(&b, Vec3::Z);
    assert_eq!(top.len(), 2);
    // Three windows apart from each other: the ball less three caps.
    let pi = std::f64::consts::PI;
    let cap = |depth: f64| pi * (r - depth) * (r - depth) * (2. * r + depth) / 3.;
    let open = 20. * 8. * 21. - (4. / 3. * pi * r * r * r - 2. * cap(4.) - cap(5.));
    for ids in [vec![top[0], top[1]], vec![top[1], top[0]]] {
        let up = direct::move_faces(&b, &ids, Motion::Offset(mm(1.)), cx).unwrap();
        no_tool(&up.changes);
        assert!((valid(&up.body, cx) - open).abs() < 1e-6);
        let one = looking(&up.body, Vec3::Z);
        assert_eq!(one.len(), 1);
        for &i in &top {
            assert_eq!(up.changes.faces.kept(i), one);
        }
        let down = direct::move_faces(&up.body, &one, Motion::Offset(mm(-1.)), cx).unwrap();
        assert!((valid(&down.body, cx) - start).abs() < 1e-6);
        let mut two = down.changes.faces.kept(one[0]);
        two.sort_unstable();
        assert_eq!(two, looking(&down.body, Vec3::Z));
        assert_eq!(two.len(), 2);

        // By planes of their own, which a step apart are no one wall.
        let to = |i: FaceId, d: f64| {
            let by = Affine::translation(Vec3::Z * d);
            (i, b.face(i).unwrap().surface().transformed(&by).unwrap().0)
        };
        let level = [to(ids[0], 1.), to(ids[1], 1.)];
        let up = direct::replace_faces(&b, &level, cx).unwrap();
        assert!((valid(&up.body, cx) - open).abs() < 1e-6);
        assert_eq!(looking(&up.body, Vec3::Z).len(), 1);
        let step = [to(ids[0], 1.), to(ids[1], 1.001)];
        assert!(direct::replace_faces(&b, &step, cx).is_err());
        assert!(direct::move_faces(&b, &ids[..1], Motion::Offset(mm(1.)), cx).is_err());
    }
}

/// The wall goes in past the end of a slanted one, which is gone, and past two
/// ridges the ball then opens. The healed stock cannot follow that, and the
/// recess as it is can.
#[test]
fn a_wall_joins_two_windows_and_uses_up_a_slanted_neighbour() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (c, r) = ([5., -6., 6.], 4.5);
    let whole = balled([-10.; 3], [10.; 3], c, r, cx);
    let n = Vec3::new(1., 1., 0.) * 0.5_f64.sqrt();
    let at = Frame::new(Point3::new(9., 9., -20.), n, Vec3::Z).unwrap();
    let at = Frame::new(at.origin() - at.y().as_vec() * 20., n, Vec3::Z).unwrap();
    let tool = scx_make::block(&at, [40., 40., 20.].map(mm), cx).unwrap();
    let b = scx_boolean::boolean(&whole, &tool.body, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    assert_eq!(b.faces().len(), 8);
    let wall = looking(&b, Vec3::X);
    let made = direct::move_faces(&b, &wall, Motion::Offset(mm(-3.2)), cx).unwrap();
    let want = balled([-10.; 3], [6.8, 10., 10.], c, r, cx);
    assert_eq!(made.body.faces().len(), want.faces().len());
    assert!((valid(&made.body, cx) - valid(&want, cx)).abs() < 1e-6);
}

/// The straight edges of a scaled cut carry a measured allowance. It says how far
/// an edge may be off, not that it is: a corner that is off by more than the
/// resolution keeps the recess from being cut anew, near the ball or far from it.
#[test]
fn an_allowance_does_not_hide_a_corner_that_is_off() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let made = balled([-10.; 3], [10.; 3], [0., 7., 6.], 5.5, cx);
    let mut draft = made.edit();
    draft
        .transform(&Affine::uniform_scaling(Point3::ORIGIN, 2.).unwrap(), &doc)
        .unwrap();
    let b = draft.finish(&doc).unwrap().0;
    let walls = [side_at(&b, Vec3::Y), side_at(&b, -Vec3::X)];
    for at in [Point3::new(20., 20., 20.), Point3::new(-20., -20., -20.)] {
        for (off, builds) in [(0., true), (2e-6, true), (3e-4, false)] {
            let v = b
                .vertices()
                .find(|v| v.point().distance(at) < 1e-6)
                .unwrap();
            let id = v.id();
            let mut draft = b.edit();
            let wide = std::sync::Arc::new(scx_num::cert::Recorded {
                acc: scx_num::Accuracy::new(mm(1e-3)).unwrap(),
                basis: scx_num::cert::Basis::Measured,
            });
            for e in b.edges().filter(|e| e.ends().contains(&id)) {
                draft.edge_mut(e.id()).unwrap().accuracy = Some(wide.clone());
            }
            let corner = draft.vertex_mut(id).unwrap();
            corner.point = at + Vec3::new(off, 0., 0.);
            corner.accuracy = Some(wide);
            let b = draft.finish(&doc).unwrap().0;
            let made = direct::move_faces(&b, &walls, Motion::Offset(mm(2.)), cx);
            assert_eq!(made.is_ok(), builds, "{at:?} {off}: {:?}", made.err());
            if let Ok(made) = made {
                let want = balled([-22., -20., -20.], [20., 22., 20.], [0., 14., 12.], 11., cx);
                assert!((valid(&made.body, cx) - valid(&want, cx)).abs() < 5e-3);
            }
        }
    }
}

/// The pieces of a parted wall go to planes a hair apart, or to one plane on
/// two frames. The wall is one, on one of the two planes, whichever piece was
/// picked first, and the body is the one cut there.
#[test]
fn a_parted_wall_takes_one_plane_whatever_the_order_of_its_picks() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (c, r) = ([0., 0., 6.], 6.);
    let b = balled([-10., -4., -10.], [10., 4., 10.], c, r, cx);
    let top = looking(&b, Vec3::Z);
    let &[one, two] = top.as_slice() else {
        panic!("{top:?}")
    };
    let to = |i: FaceId, x: f64, z: f64| {
        let by = Affine::translation(Vec3::new(x, 0., z));
        (i, b.face(i).unwrap().surface().transformed(&by).unwrap().0)
    };
    // The second piece is sent above and below the first, and across on its plane.
    for (x, z) in [(0., 1.000_009), (0., 0.999_991), (2., 1.), (-2., 1.000_001)] {
        let ask = [to(one, 0., 1.), to(two, x, z)];
        let [first, second] = [[0, 1], [1, 0]].map(|order| {
            let ask = order.map(|i: usize| ask.get(i).unwrap().clone());
            let made = direct::replace_faces(&b, &ask, cx).unwrap();
            let new = looking(&made.body, Vec3::Z);
            assert_eq!(new.len(), 1);
            for old in [one, two] {
                assert_eq!(made.changes.faces.kept(old), new);
            }
            let plane = made.body.face(*new.first().unwrap()).unwrap();
            let plane = plane.surface().clone();
            assert!(ask.iter().any(|(_, s)| *s == plane), "{plane:?}");
            let Surface::Plane(p) = &plane else { panic!() };
            let high = p.frame().origin().z;
            let want = balled([-10., -4., -10.], [10., 4., high], c, r, cx);
            assert!((valid(&made.body, cx) - valid(&want, cx)).abs() < 1e-8);
            (plane, made)
        });
        assert_eq!(first.0, second.0, "{x} {z}");
        assert_eq!(first.1.changes, second.1.changes, "{x} {z}");
        let at = |m: &Done<Moved>| -> Vec<_> {
            m.body.vertices().map(|v| (v.id(), v.point())).collect()
        };
        assert_eq!(at(&first.1), at(&second.1), "{x} {z}");
    }
    // A step apart they are no one wall, in either order.
    for order in [[0, 1], [1, 0]] {
        let ask = [to(one, 0., 1.), to(two, 0., 1.000_03)];
        let ask = order.map(|i: usize| ask.get(i).unwrap().clone());
        assert!(direct::replace_faces(&b, &ask, cx).is_err());
    }
}

/// The chamfer runs out before the opposite end stops. Both patches
/// share walls, but none of their vertices, and either pick order must
/// give the same sharp ridge and the full travel of the surviving end.
#[test]
fn one_bevel_closes_while_another_selected_plane_keeps_moving() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let base = cube(cx);
    let edge = base
        .face(top(&base))
        .unwrap()
        .uses()
        .next()
        .unwrap()
        .edge()
        .id();
    let cut = scx_blend::blend(
        &base,
        &[BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(2.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let bevel = cut.faces().find(sloped).unwrap().id();
    let bottom = cut.faces().find(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.99 && (p.frame().origin().z + 10.).abs() < 1e-8)
    }).unwrap().id();
    let limit = 2_f64.sqrt();
    for d in [-0.5, limit - 0.01, limit, limit + 0.01, 3.] {
        let leg = (2. - d * limit).max(0.);
        let expected = 400. * (20. + d) - 10. * leg * leg;
        for ids in [[bevel, bottom], [bottom, bevel]] {
            let out = direct::move_faces(&cut, &ids, Motion::Offset(mm(d)), cx).unwrap();
            let b = &out.body;
            assert!((valid(b, cx) - expected).abs() < 1e-7);
            assert_eq!(b.faces().any(|f| sloped(&f)), d < limit);
            assert_eq!(out.changes.faces.kept(bevel).is_empty(), d >= limit);
            assert!(!out.changes.faces.kept(bottom).is_empty());
            let floor = b
                .vertices()
                .map(|v| v.point().z)
                .fold(f64::INFINITY, f64::min);
            assert!((floor + 10. + d).abs() < 1e-8);
        }
    }
}

#[test]
fn different_bevels_close_in_order_with_the_other_end_selected() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let base = cube(cx);
    let asks: Vec<_> = base
        .face(top(&base))
        .unwrap()
        .uses()
        .filter_map(|u| {
            let edge = u.edge();
            let y = edge.start().point().y;
            if (edge.end().point().y - y).abs() > 1e-8 {
                return None;
            }
            let width = if y < 0. { 1. } else { 3. };
            Some(BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
                section: Section::Chord,
            })
        })
        .collect();
    assert_eq!(asks.len(), 2);
    let cut = scx_blend::blend(&base, &asks, cx).unwrap().done.body;
    let mut ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 2);
    let bottom = cut.faces().find(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.99 && (p.frame().origin().z + 10.).abs() < 1e-8)
    }).unwrap().id();
    ids.push(bottom);
    for _ in 0..3 {
        ids.rotate_left(1);
        let plan = direct::prepare(&cut, &ids, cx).unwrap();
        for d in [0.1, 1., 3.] {
            let by = Motion::Offset(mm(d));
            let mut full = PlainCx::new();
            let out = plan.apply(by, &mut full.cx(&doc)).unwrap();
            let loss: f64 = [1., 3.]
                .into_iter()
                .map(|width| {
                    let side = (width - d * 2_f64.sqrt()).max(0.);
                    10. * side * side
                })
                .sum();
            assert!((valid(&out.body, cx) - (400. * (20. + d) - loss)).abs() < 1e-7);
            assert_eq!(out.report.work, full.charged());
            let mut short = PlainCx::with_budget(full.charged() - 1);
            assert!(plan.apply(by, &mut short.cx(&doc)).is_err());
        }
    }
}

/// The face of `b` on the plane through (`x`, `z`), square to y, that looks along (`u`, `w`).
fn flat_through(b: &Brep, [x, z]: [f64; 2], [u, w]: [f64; 2]) -> FaceId {
    let n = Vec3::new(u, 0., w);
    let n = n / n.length();
    let on = |f: &scx_brep::Face<'_>| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let f = p.frame();
        f.z().as_vec().cross(n).length() < 1e-9
            && (f.origin() - Point3::new(x, 0., z)).dot(n).abs() < 1e-7
    };
    let found: Vec<_> = b.faces().filter(on).map(scx_brep::Face::id).collect();
    let [one] = found[..] else {
        panic!("{found:?}");
    };
    one
}

/// Turned, and far out too, in both proof modes: the bevel is lost and said, the floor goes on and
/// keeps its name, and any smaller allowance is refused, whichever step it runs out in. With the
/// back moved along too, which meets the floor, the bevel goes the same way.
#[test]
fn a_bevel_closes_beside_a_floor_wherever_the_part_stands() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // The cube's section, its edge at (10, 10) cut 2 wide.
    let section = [[-10., -10.], [10., -10.], [10., 8.], [8., 10.], [-10., 10.]];
    let at = |i: usize| scx_num::vector2d::Point2::new(section[i % 5][0], section[i % 5][1]);
    let sides = (0..5).map(|i| scx_planar::Segment::line(at(i), at(i + 1)));
    let region = scx_planar::Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let along = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let span = scx_make::Span::new(mm(0.), mm(20.));
    let part = scx_make::extrude(&region, &along, span, cx).unwrap().body;
    let bevel = flat_through(&part, [9., 9.], [1., 1.]);
    let floor = flat_through(&part, [0., -10.], [0., -1.]);
    let back = flat_through(&part, [-10., 0.], [-1., 0.]);
    let turn = Affine::rotation(Point3::new(1., 2., 3.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(1e3, -7e2, 4e2)) * turn;
    let limit = 2_f64.sqrt();
    for (place, near) in [(Affine::translation(Vec3::ZERO), 1e-8), (far, 1e-5)] {
        let mut draft = part.edit();
        draft.transform(&place, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        for proofs in [scx_brep::op::Proofs::Prove, scx_brep::op::Proofs::Sample] {
            let settings = scx_brep::op::Settings::new().with_proofs(proofs);
            for d in [-1., 1., limit, 1.5, 3.] {
                let by = Motion::Offset(mm(d));
                for ids in [[bevel, floor], [floor, bevel]] {
                    let run = |settings: &scx_brep::op::Settings| {
                        let (mut scratch, stop) = (Scratch::new(), Stop::new());
                        let mut cx =
                            Cx::new(&doc, settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
                        direct::move_faces(&body, &ids, by, &mut cx)
                    };
                    let out = run(&settings).unwrap();
                    let leg = (2. - d * limit).max(0.);
                    let want = 400. * (20. + d) - 10. * leg * leg;
                    assert!((valid(&out.body, cx) - want).abs() < near, "{d}");
                    assert_eq!(out.changes.faces.kept(floor).len(), 1);
                    let kept = out.changes.faces.kept(bevel).len();
                    assert_eq!(kept, usize::from(d < limit));
                    assert_eq!(out.report.warnings.len(), usize::from(d >= limit), "{d}");
                    assert_eq!(out.report.closed, []);
                    let work = out.report.work;
                    for few in [work / 4, work / 2, work * 3 / 4, work - 1] {
                        run(&settings.with_budget(few)).unwrap_err();
                    }
                }
                let meet = direct::move_faces(&body, &[floor, bevel, back], by, cx).unwrap();
                let leg = (2. - d * limit).max(0.);
                let want = 20. * ((20. + d) * (20. + d) - 0.5 * leg * leg);
                assert!((valid(&meet.body, cx) - want).abs() < near, "{d}");
                assert_eq!(
                    meet.changes.faces.kept(bevel).len(),
                    usize::from(d < limit),
                    "{d}"
                );
                // Used up at its closing, and past it a move that ended short there.
                let of_bevel = |w: &Warning| match w.kind {
                    WarningKind::EndedShort { lost, .. } => lost == Some(bevel),
                    _ => w.entity == Entity::Face(bevel),
                };
                let said = &meet.report.warnings;
                assert_eq!(said.len(), usize::from(d >= limit), "{d} {said:?}");
                assert!(said.iter().all(of_bevel), "{d} {said:?}");
            }
        }
    }
}

/// The move at which the bevel's cone, at the height of the top, cuts the circle where the round
/// meets the top.
const TOUCH: f64 = 0.07411318140480175;

/// A block with a spherical notch, open on one side: its edge on the top rounded by 0.15, its
/// edge on the wall `x = 11` bevelled by 0.15.
fn rounded_and_bevelled_notch(cx: &mut Cx<'_>) -> Brep {
    let b = scx_make::block(&frame(-11., -11.5, -9.5), [mm(22.), mm(23.), mm(19.)], cx)
        .unwrap()
        .body;
    let ball = scx_make::sphere(&frame(6., 5., 8.), mm(7.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let mut blend = |b: &Brep, top: bool, size, section| {
        let e = b
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    if top {
                        (p.z - 9.5).abs() < 1e-8
                    } else {
                        (p.x - 11.).abs() < 1e-8
                    }
                }) && e
                    .fins()
                    .any(|fin| matches!(b.face(fin.face).unwrap().surface(), Surface::Sphere(_)))
            })
            .unwrap();
        let ask = BlendAsk {
            edges: vec![e.id()],
            size,
            section,
        };
        scx_blend::blend(b, &[ask], cx)
            .unwrap()
            .done
            .body
            .compact()
            .0
    };
    let round = blend(&stock, true, Size::Radius(mm(0.15)), Section::Circle);
    blend(
        &round,
        false,
        Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.15))),
        Section::Chord,
    )
}

/// The round on a spherical notch meets the bevel on the wall. Only
/// one end reaches the top here. The section on the wall is a closed
/// oval, but only the piece ending at the tangency belongs to the part.
#[test]
fn a_wall_passes_the_end_of_a_round_against_a_bevel() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let cut = rounded_and_bevelled_notch(cx);
    let touch = TOUCH;
    let mut shift = |b: &Brep, by: f64| {
        let f = b
            .faces()
            .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().z().x>0.99))
            .unwrap();
        let out = direct::move_faces(b, &[f.id()], Motion::Offset(mm(by)), cx).unwrap();
        no_tool(&out.changes);
        let b = out.body.compact().0;
        let volume = valid(&b, cx);
        (b, volume)
    };
    let (at, meet) = shift(&cut, touch);
    assert_eq!(at.edges().len() + 1, cut.edges().len());
    let (after, high) = shift(&at, 0.03);
    let (before, low) = shift(&at, -touch);
    let (past, through) = shift(&cut, touch + 0.03);
    let (back, original) = shift(&after, -touch - 0.03);
    let (again, second) = shift(&past, -0.03);
    let volume = valid(&cut, cx);
    // Integrate slices normal to X. From 23 by 19 subtract the cone
    // disk below the lid and the additional strip cut by the inner
    // quarter of the torus on the rounded side.
    assert!((meet - volume - 28.29231958).abs() < 1e-5);
    assert!((high - volume - 39.73237735).abs() < 1e-5);
    for (expected, got, want, v) in [
        (&cut, &before, volume, low),
        (&cut, &back, volume, original),
        (&after, &past, high, through),
        (&at, &again, meet, second),
    ] {
        assert_eq!(expected.edges().len(), got.edges().len());
        assert_eq!(expected.faces().len(), got.faces().len());
        assert!((want - v).abs() < 1e-5, "{want} {v}");
        for p in expected.vertices() {
            assert!(got.vertices().any(|q| q.point().distance(p.point()) < 2e-5));
        }
    }
}

/// Just short of the junction the arc of the round on the wall is still longer than the
/// resolution (16 and 13 nm at 11 and 9 nm): it stays an edge, and the move goes through. A stop
/// takes the arc away and the way back brings one again; every face can be followed.
#[test]
fn a_wall_short_of_the_end_of_a_round_keeps_its_arc() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let cut = rounded_and_bevelled_notch(cx);
    let volume = valid(&cut, cx);
    let wall = |b: &Brep| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().x.abs() > 0.99 && p.frame().origin().x > 0.))
            .unwrap()
            .id()
    };
    let mut shift = |b: &Brep, by: f64| {
        let f = wall(b);
        let out = direct::move_faces(b, &[f], Motion::Offset(mm(by)), cx).unwrap();
        no_tool(&out.changes);
        // Each face goes to one face, and no two to the same.
        let mut heirs: Vec<_> = b
            .faces()
            .flat_map(|x| out.changes.faces.kept(x.id()))
            .collect();
        assert_eq!(out.changes.faces.kept(f), [wall(&out.body)]);
        assert_eq!(heirs.len(), b.faces().len());
        heirs.sort_unstable();
        heirs.dedup();
        assert_eq!(heirs.len(), out.body.faces().len());
        let v = valid(&out.body, cx);
        (out.body, v)
    };
    // The slices normal to X again, integrated to these places.
    for (short, gain) in [(1.1e-5, 28.288_123_59), (9e-6, 28.288_886_50)] {
        let (near, v) = shift(&cut, TOUCH - short);
        assert_eq!(near.edges().len(), cut.edges().len());
        assert!((v - volume - gain).abs() < 1e-6, "{short}: {}", v - volume);
    }
    let (at, _) = shift(&cut, TOUCH);
    assert_eq!(at.edges().len() + 1, cut.edges().len());
    let (back, v) = shift(&at, -TOUCH);
    assert_eq!(back.edges().len(), cut.edges().len());
    assert!((v - volume).abs() < 1e-6, "{}", v - volume);
}

/// The same wall past the junction, its new plane given by an origin 1 km off along the wall,
/// facing out and facing in: the body of the plane given from nearby. An origin 1,000 km off
/// leaves the corner undecided, and the move is refused.
#[test]
fn a_wall_given_from_far_off_passes_the_end_of_a_round() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let cut = rounded_and_bevelled_notch(cx);
    let volume = valid(&cut, cx);
    let wall = cut
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().x > 0.99))
        .unwrap()
        .id();
    let mut to = |off: f64, z: Vec3| {
        let at = Point3::new(11. + TOUCH + 0.03, off, 0.);
        let plane = scx_surface::Plane::new(Frame::new(at, z, Vec3::Y).unwrap());
        direct::replace_faces(&cut, &[(wall, Surface::Plane(plane))], cx).map(|x| {
            let b = x.body.compact().0;
            let v = valid(&b, cx);
            (b.edges().len(), v)
        })
    };
    for (off, z) in [(0., Vec3::X), (-1e6, Vec3::X), (1e6, -Vec3::X)] {
        let (edges, v) = to(off, z).unwrap();
        assert_eq!(edges, cut.edges().len());
        assert!((v - volume - 39.732_377_35).abs() < 1e-6, "{off}: {v}");
    }
    assert!(to(-1e9, Vec3::X).is_err());
}

/// The same move with the wall's new normal turned by 1e-12 about the top's: no longer the same
/// wall moved along itself, by what the rule for a ring's end proves. The volume would be right
/// to 1e-9, but the arc the edge flips on is not ordered by its chord, so no other rule may
/// flip it: it stays, and the move is refused by its name (review 1329Y, row PF10226).
#[test]
fn a_wall_not_proved_at_the_end_of_a_round_is_refused() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let cut = rounded_and_bevelled_notch(cx);
    let wall = cut
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().x > 0.99))
        .unwrap()
        .id();
    let mut leaned = |by: f64, lean: Vec3| {
        let at = Point3::new(11. + by, 5., 9.);
        let z = Vec3::X + lean;
        let plane = scx_surface::Plane::new(Frame::new(at, z, Vec3::Z).unwrap());
        direct::replace_faces(&cut, &[(wall, Surface::Plane(plane))], cx)
    };
    let mut to = |by: f64, lean: f64| leaned(by, Vec3::Y * lean);
    // Past the end of the round: proved, the edge flips; not proved, it stays.
    assert!(to(TOUCH + 0.03, 0.).is_ok());
    // Short of it nothing is asked of the edge, and the lean is no matter.
    assert!(to(TOUCH - 0.03, 1e-12).is_ok());
    // The refusal names the arc, for the least lean and for a large one (row PF10226).
    for lean in [Vec3::Y * 1e-12, Vec3::Z * 0.05] {
        let e = leaned(TOUCH + 0.03, lean).unwrap_err();
        let scx_offset::OffsetError::Local(scx_local::LocalError::Refused(
            scx_local::LocalRefusal::Replace(scx_local::ReplaceRefusal::EndsPassed { edge }),
        )) = e
        else {
            panic!("{lean:?}: {e:?}");
        };
        let edge = cut.edge(edge).unwrap();
        assert!(edge.fins().any(|u| u.face == wall));
    }
}

/// Initially the two openings share a notch in the top ridge. Turning
/// the side parts them. The volume is then a wedge less a ball with
/// two disjoint caps, independent of how the intersection is traced.
#[test]
fn tilt_a_wall_past_a_spherical_notch_and_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let r = 5.5;
    let ball = scx_make::sphere(&frame(0., 7., 6.), mm(r), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&cube(cx), &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let start = valid(&b, cx);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().y > 0.99))
        .unwrap()
        .id();
    let turn = |angle| Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::X.normalized().unwrap(),
        angle,
    };
    let a: f64 = -0.12;
    let (sn, cs) = scx_num::fmath::sin_cos(a);
    let cap = |depth: f64| (r - depth) * (r - depth) * (2. * r + depth);
    let missing =
        std::f64::consts::PI / 3. * (4. * r * r * r - cap(4.) - cap(10. - 7. * cs - 6. * sn));
    let expected = 4000. * (1. + 1. / cs) - missing;
    let target = Surface::Plane(scx_surface::Plane::new(
        Frame::new(
            Point3::new(0., 10. * cs, 10. * sn),
            Vec3::new(0., cs, sn),
            Vec3::X,
        )
        .unwrap(),
    ));
    for by_support in [false, true] {
        let out = if by_support {
            direct::replace_faces(&b, &[(wall, target.clone())], cx)
        } else {
            direct::move_faces(&b, &[wall], turn(a), cx)
        }
        .unwrap();
        no_tool(&out.changes);
        assert!((valid(&out.body, cx) - expected).abs() < 1e-6);
        let kept = out.changes.faces.kept(wall);
        assert_eq!(kept.len(), 1);
        assert_eq!(out.body.face(kept[0]).unwrap().loops().count(), 2);
        let back = direct::move_faces(&out.body, &kept, turn(-a), cx).unwrap();
        no_tool(&back.changes);
        assert!((valid(&back.body, cx) - start).abs() < 1e-6);
        let next = back.changes.faces.kept(kept[0]);
        assert_eq!(next.len(), 1);
        assert_eq!(back.body.face(next[0]).unwrap().loops().count(), 1);
    }
}

/// The side starts inclined, so it can turn through a right angle without
/// losing any stock corner. Compare with cutting the ball after the turn.
#[test]
fn turn_a_notched_side_through_a_right_angle() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(&frame(-10., -30., -10.), [mm(20.), mm(40.), mm(20.)], cx)
        .unwrap()
        .body;
    let ball = scx_make::sphere(&frame(0., -1., 6.), mm(5.5), cx)
        .unwrap()
        .body;
    let side = |b: &Brep| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().y > 0.6))
            .unwrap()
            .id()
    };
    let turn = |angle| Motion::Rotate {
        point: Point3::new(0., 10., 0.),
        axis: Vec3::X.normalized().unwrap(),
        angle,
    };
    let notch = |angle, cx: &mut Cx<'_>| {
        let tilted = direct::move_faces(&block, &[side(&block)], turn(angle), cx).unwrap();
        scx_boolean::boolean(&tilted.body, &ball, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    // Rotating the original +Y normal about X gives (0, cos a, sin a).
    // The plane must also contain the fixed axis through (0, 10, 0).
    let check_side = |body: &Brep, id: FaceId, angle: f64| {
        let face = body.face(id).unwrap();
        let Surface::Plane(p) = face.surface() else {
            panic!("expected a planar wall")
        };
        let z = p.frame().z().as_vec();
        let outward = if face.shell(scx_brep::FaceSide::Front).region().is_solid() {
            -z
        } else {
            z
        };
        let (s, c) = scx_num::fmath::sin_cos(angle);
        let expected = Vec3::new(0., c, s);
        assert!((outward - expected).length() < 1e-10);
        assert!(
            (p.frame().origin() - Point3::new(0., 10., 0.))
                .dot(expected)
                .abs()
                < 1e-8
        );
    };
    for angle in [std::f64::consts::FRAC_PI_4, 0.81] {
        let b = notch(angle, cx);
        let reference = notch(-angle, cx);
        let id = side(&b);
        check_side(&b, id, angle);
        let out = direct::move_faces(&b, &[id], turn(-2. * angle), cx).unwrap();
        no_tool(&out.changes);
        assert!((valid(&out.body, cx) - valid(&reference, cx)).abs() < 1e-6);
        let kept = out.changes.faces.kept(id);
        assert_eq!(kept.len(), 1);
        check_side(&out.body, kept[0], -angle);
        let back = direct::move_faces(&out.body, &kept, turn(2. * angle), cx).unwrap();
        no_tool(&back.changes);
        let returned = back.changes.faces.kept(kept[0]);
        assert_eq!(returned.len(), 1);
        check_side(&back.body, returned[0], angle);
        assert!((valid(&back.body, cx) - valid(&b, cx)).abs() < 1e-6);
    }
}

/// PF10981. Two walls turned together, picked in either order, also far from the origin on a turned
/// block, and near the angle where the ridge touches the ball. There the two openings would share
/// a point: refused by name, and right 1e-4 mm to either side. A plane written facing inwards, with
/// its origin far along it, is the same plane.
#[test]
fn walls_turn_past_a_spherical_notch_wherever_the_block_stands() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (c, r) = (Vec3::new(0., 7., 6.), 5.5);
    let far = Affine::translation(Vec3::new(1e5, -6e4, 3e4))
        * Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.7).unwrap();
    let cap = |h: f64| std::f64::consts::PI / 3. * (r - h) * (r - h) * (2. * r + h);
    let ball = 4. / 3. * std::f64::consts::PI * r * r * r;
    // Turned about the origin's X, a wall 10 from it stays 10 from it.
    let normal = |start: f64, a: f64| {
        let (s, c) = scx_num::fmath::sin_cos(start + a);
        Vec3::new(0., c, s)
    };
    let quarter = std::f64::consts::FRAC_PI_2;
    // The ridge of the turned side and the still top, from the centre of the ball.
    let ridge = |a: f64| {
        let n = normal(0., a);
        let (u, v) = (10. - n.dot(c), 4.);
        scx_num::fmath::hypot(u, (v - n.z * u) / n.y) - r
    };
    let (mut lo, mut hi) = (-0.12, 0.);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if ridge(mid) > 0. { lo = mid } else { hi = mid }
    }
    let touch = 0.5 * (lo + hi);
    let slope = (ridge(touch + 1e-6) - ridge(touch - 1e-6)) / 2e-6;
    for place in [None, Some(far)] {
        let vec = |v: Vec3| place.map_or(v, |p| p.apply_vec(v));
        let point = |v: Vec3| place.map_or(Point3::ORIGIN + v, |p| p.apply(Point3::ORIGIN + v));
        let mut b = balled([-10.; 3], [10.; 3], [0., 7., 6.], r, cx);
        if let Some(p) = place {
            let mut draft = b.edit();
            draft.transform(&p, &doc).unwrap();
            b = draft.finish(&doc).unwrap().0;
        }
        let near = if place.is_some() { 1e-3 } else { 1e-6 };
        let start = valid(&b, cx);
        let [side, top] = [Vec3::Y, Vec3::Z].map(|n| looking(&b, vec(n))[0]);
        let turn = |angle| Motion::Rotate {
            point: point(Vec3::ZERO),
            axis: vec(Vec3::X).normalized().unwrap(),
            angle,
        };

        // Both walls one way: a prism on the outline of its end.
        let a = 0.25;
        let [n, m] = [normal(0., a), normal(quarter, a)];
        let corner = |p: Vec3, d: f64, q: Vec3, e: f64| {
            let det = p.y * q.z - p.z * q.y;
            ((d * q.z - e * p.z) / det, (e * p.y - d * q.y) / det)
        };
        let outline = [
            (-10., -10.),
            corner(n, 10., -Vec3::Z, 10.),
            corner(n, 10., m, 10.),
            corner(-Vec3::Y, 10., m, 10.),
        ];
        let area: f64 = (0..4)
            .map(|i| {
                let ((y, z), (v, w)) = (outline[i], outline[(i + 1) % 4]);
                0.5 * (y * w - v * z)
            })
            .sum();
        // The ridge between them turns away from the ball.
        let [u, v] = [n, m].map(|n| 10. - n.dot(c));
        assert!(scx_num::fmath::hypot(u, v) > r + 1e-3);
        let want =
            20. * area - (ball - [u, v].into_iter().filter(|h| *h < r).map(cap).sum::<f64>());
        for ids in [[side, top], [top, side]] {
            let out = direct::move_faces(&b, &ids, turn(a), cx).unwrap();
            no_tool(&out.changes);
            assert!((valid(&out.body, cx) - want).abs() < near);
            for i in ids {
                assert_eq!(out.changes.faces.kept(i).len(), 1);
            }
        }

        // One wall about the contact.
        let wedge = |a: f64| 4000. * (1. + 1. / scx_num::fmath::cos(a));
        for gap in [0., 1e-4, -1e-4] {
            let a = touch + gap / slope;
            let n = normal(0., a);
            let flipped = Point3::ORIGIN + n * 10. + n.cross(Vec3::X) * 1e3 - Point3::ORIGIN;
            let plane = Surface::Plane(scx_surface::Plane::new(
                Frame::new(point(flipped), vec(-n), vec(Vec3::X)).unwrap(),
            ));
            let made = [
                direct::move_faces(&b, &[side], turn(a), cx),
                direct::replace_faces(&b, &[(side, plane)], cx),
            ];
            for made in made {
                if gap == 0. {
                    let e = format!("{:?}", made.unwrap_err());
                    assert!(e.contains(&format!("{side:?}")), "{e}");
                    continue;
                }
                let made = made.unwrap();
                let u = 10. - n.dot(c);
                // The caps overlap by nothing, or by a sliver under 1e-6 mm3.
                let want = wedge(a) - (ball - cap(u) - cap(4.));
                assert!((valid(&made.body, cx) - want).abs() < near, "{gap}");
                let kept = made.changes.faces.kept(side);
                let loops = made.body.face(kept[0]).unwrap().loops().count();
                assert_eq!(loops, if gap > 0. { 2 } else { 1 });
                let back = direct::move_faces(&made.body, &kept, turn(-a), cx).unwrap();
                assert!((valid(&back.body, cx) - start).abs() < near);
            }
        }
    }
}

/// A grant that ends anywhere in the turn is exhaustion, never a refusal of the geometry.
#[test]
fn a_short_grant_for_a_turn_past_a_notch_is_exhaustion() {
    let doc = Document::default();
    let b = balled(
        [-10.; 3],
        [10.; 3],
        [0., 7., 6.],
        5.5,
        &mut PlainCx::new().cx(&doc),
    );
    let side = looking(&b, Vec3::Y);
    let turn = Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::X.normalized().unwrap(),
        angle: -0.12,
    };
    let run = |pc: &mut PlainCx| direct::move_faces(&b, &side, turn, &mut pc.cx(&doc));
    let mut full = PlainCx::new();
    let out = run(&mut full).unwrap();
    let total = full.charged();
    assert_eq!(out.report.work, total);
    let step = usize::try_from(total / 60 + 1).unwrap();
    for limit in (0..total.min(120)).chain((0..total).step_by(step)) {
        let out = run(&mut PlainCx::with_budget(limit));
        assert_eq!(
            out.as_ref().err().map(scx_offset::OffsetError::kind),
            Some(scx_num::error::ErrorKind::Exhausted),
            "limit {limit} of {total}: {:?}",
            out.err()
        );
    }
}
/// The bottom reaches the sloping underside of the overhang first at
/// (2, 10, -9). Lifting it cuts its footprint, not the overhang beyond
/// y = 10. A picked right wall bounds that footprint at its new x.
#[test]
fn pull_a_floor_past_a_sloping_shelf() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = Frame::new(
        Point3::new(2., -1., -9.),
        Vec3::new(-5., 0., 12.),
        Vec3::new(12., 0., 5.),
    )
    .unwrap();
    let bar = scx_make::block(&at, [mm(18.), mm(15.), mm(22.)], cx)
        .unwrap()
        .body;
    let stock = |width, cx: &mut Cx<'_>| {
        let block = scx_make::block(&frame(-10., -10., -10.), [mm(width), mm(20.), mm(20.)], cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    };
    let b = stock(20., cx);
    let [bottom,right] = [-Vec3::Z, Vec3::X].map(|n| b.faces().find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n)>0.99999)).unwrap().id());
    for depth in [0.9, 1., 2., 52. / 17., 4., 13. / 3.] {
        for ids in [vec![bottom], vec![bottom, right], vec![right, bottom]] {
            let width = if ids.len() == 1 { 20. } else { 20. - depth };
            let want = valid(&stock(width, cx), cx) - width * 20. * depth;
            let out = direct::move_faces(&b, &ids, Motion::Offset(mm(-depth)), cx).unwrap();
            no_tool(&out.changes);
            assert!((valid(&out.body, cx) - want).abs() < 1e-6);
            let kept = out.changes.faces.kept(bottom);
            assert_eq!(kept.len(), 1);
            let face = out.body.face(kept[0]).unwrap();
            assert!(
                face.uses()
                    .all(|u| (u.start().point().z + 10. - depth).abs() < 1e-8)
            );
            // Start a fresh edit at the contact and on either side of it.
            // Only the floor is picked again. The right wall stands.
            for delta in [-0.025, 0.025] {
                let next =
                    direct::move_faces(&out.body, kept.as_slice(), Motion::Offset(mm(-delta)), cx)
                        .unwrap();
                no_tool(&next.changes);
                assert!((valid(&next.body, cx) - (want - width * 20. * delta)).abs() < 1e-6);
                assert_eq!(next.changes.faces.kept(kept[0]).len(), 1);
                // A fresh cut to the same level leaves no seams where
                // the previous split used to be.
                let slab = scx_make::block(
                    &frame(-10., -10., -11.),
                    [mm(width), mm(20.), mm(1. + depth + delta)],
                    cx,
                )
                .unwrap()
                .body;
                let reference = scx_boolean::boolean(
                    &stock(width, cx),
                    &slab,
                    scx_boolean::BooleanOp::Subtract,
                    cx,
                )
                .unwrap()
                .body;
                assert_eq!(next.body.faces().len(), reference.faces().len());
                assert_eq!(next.body.vertices().len(), reference.vertices().len());
                for p in reference.vertices() {
                    assert!(
                        next.body
                            .vertices()
                            .any(|q| (q.point() - p.point()).length() < 1e-8)
                    );
                }
            }
        }
    }
}

/// A small cut just past first contact leaves a joint in the long
/// straight side. The floor must be able to return to contact, with
/// the same corners and the same stock to either side of the joint.
#[test]
fn return_a_distant_floor_to_a_sloping_shelf() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (sn, cs) = scx_num::fmath::sin_cos(30_f64.to_radians());
    let x = Vec3::new(cs, sn, 0.);
    let y = Vec3::new(-sn, cs, 0.);
    let (s, c) = scx_num::fmath::sin_cos(0.03);
    let along = x * c + Vec3::Z * s;
    let up = Vec3::Z * c - x * s;
    let depth = 11. - s * 6. - c * 10.5;
    for distance in [0., 10_000., 630_000.] {
        let o = Point3::new(distance, -0.35 * distance, 1.1 * distance);
        let at = o + (x * 9. + y * 6. + Vec3::Z * 2. - along * 6. - y * 7. - up * 10.5);
        let tool = scx_make::block(
            &Frame::new(at, up, along).unwrap(),
            [mm(12.), mm(14.), mm(21.)],
            cx,
        )
        .unwrap()
        .body;
        let base = o + (x * -11. + y * -11.625 - Vec3::Z * 9.);
        let block = scx_make::block(
            &Frame::new(base, Vec3::Z, x).unwrap(),
            [mm(22.), mm(23.25), mm(18.)],
            cx,
        )
        .unwrap()
        .body;
        let body = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
            .compact()
            .0;
        let floor = body
            .faces()
            .find(
                |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z < -0.99999),
            )
            .unwrap()
            .id();
        let volume = valid(&body, cx) - 22. * 23.25 * depth;
        let mut moved = |b: &Brep, id: FaceId, by: f64, want: f64| {
            let r = direct::move_faces(b, &[id], Motion::Offset(mm(by)), cx).unwrap();
            no_tool(&r.changes);
            let kept = r.changes.faces.kept(id);
            assert_eq!(kept.len(), 1);
            assert!((valid(&r.body, cx) - want).abs() < 1e-6);
            (r.body, kept[0])
        };
        // Past the far end of the slope the original floor walls
        // cannot all be extended to meet. Cross in a single move,
        // then pick the floor again and come back to the far end.
        let far = depth + (2. + 6. * c - 10.5 * s) * s / c;
        let at_far = volume - 22. * 23.25 * (far - depth);
        let (past, kept) = moved(&body, floor, -far - 0.0001, at_far - 22. * 23.25 * 0.0001);
        let (back, end) = moved(&past, kept, 0.0001, at_far);
        assert!(
            back.face(end)
                .unwrap()
                .uses()
                .all(|u| (u.start().point().z - o.z + 9. - far).abs() < 1e-8)
        );
        let (before, id) = moved(&body, floor, -depth, volume);
        let (cut, next) = moved(&before, id, -0.0002, volume - 22. * 23.25 * 0.0002);
        let (after, _) = moved(&cut, next, 0.0002, volume);
        assert_eq!(before.faces().len(), after.faces().len());
        assert_eq!(before.edges().len(), after.edges().len());
        assert_eq!(before.vertices().len(), after.vertices().len());
        for v in before.vertices() {
            assert!(
                after
                    .vertices()
                    .any(|w| (w.point() - v.point()).length() < 1e-8)
            );
        }
    }
}

/// The union can already split the bottom rim at first contact.
/// A lift beyond the high end of the slope must work both with
/// that split and with the first gap still open.
#[test]
fn shelf_at_the_modelling_zone_matches_a_fresh_cut() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let slab = scx_make::block(&frame(-10., -10., -1.), [mm(20.), mm(20.), mm(5.)], cx)
        .unwrap()
        .body;
    let zone = slab.resolution().zone().mm();
    // At natural size the union can already sew the tip into the rim.
    // Building twice as large and scaling down preserves the unsplit rim.
    for (scale, first) in [
        (1., zone),
        (1., 1.1 * zone),
        (2., zone.next_down()),
        (2., zone),
        (2., zone.next_up()),
    ] {
        let block = scx_make::block(
            &frame(-10. * scale, -10. * scale, 0.),
            [mm(20. * scale); 3],
            cx,
        )
        .unwrap()
        .body;
        let at = Frame::new(
            Point3::new(2. * scale, -scale, first * scale),
            Vec3::new(-5., 0., 12.),
            Vec3::new(12., 0., 5.),
        )
        .unwrap();
        let bar = scx_make::block(&at, [mm(18. * scale), mm(15. * scale), mm(22. * scale)], cx)
            .unwrap()
            .body;
        let mut b = scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        if scale > 1. {
            let mut draft = b.edit();
            draft
                .transform(&Affine::uniform_scaling(Point3::ORIGIN, 0.5).unwrap(), &doc)
                .unwrap();
            b = draft.finish(&doc).unwrap().0;
            let nearest = b
                .vertices()
                .map(|p| p.point().z)
                .filter(|z| *z > 0.)
                .min_by(f64::total_cmp)
                .unwrap();
            assert_eq!(nearest.to_bits(), first.to_bits());
        }
        let floor = b
            .faces()
            .find(
                |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z < -0.99999),
            )
            .unwrap();
        assert_eq!(
            floor.uses().count(),
            if scale < 2. && first <= zone { 5 } else { 4 }
        );
        let id = floor.id();
        if scale > 1. {
            // The travel itself can also be exactly one zone. The
            // floor reaches the tip without crossing the overhang.
            let expected = valid(&b, cx) - 400. * zone;
            let at = direct::move_faces(&b, &[id], Motion::Offset(mm(-zone)), cx).unwrap();
            let by = scx_offset::offset_faces(&b, &[(id, mm(-zone))], scx_offset::Join::Extend, cx)
                .unwrap();
            for body in [&at.body, &by.body] {
                assert!((valid(body, cx) - expected).abs() < 1e-7);
                assert_eq!(body.faces().len(), by.body.faces().len());
            }
        }
        let reference = scx_boolean::boolean(&b, &slab, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let want = valid(&reference, cx);
        let moved = direct::move_faces(&b, &[id], Motion::Offset(mm(-4.)), cx).unwrap();
        let shifted =
            scx_offset::offset_faces(&b, &[(id, mm(-4.))], scx_offset::Join::Extend, cx).unwrap();
        for (body, changes) in [
            (&moved.body, &moved.changes),
            (&shifted.body, &shifted.changes),
        ] {
            no_tool(changes);
            assert_eq!(changes.faces.kept(id).len(), 1);
            assert!((valid(body, cx) - want).abs() < 1e-7);
            assert_eq!(body.faces().len(), reference.faces().len());
            assert_eq!(body.vertices().len(), reference.vertices().len());
            for p in reference.vertices() {
                assert!(
                    body.vertices()
                        .any(|q| (q.point() - p.point()).length() < 1e-8)
                );
            }
        }
    }
}

/// A block of side 10 with a bar through its walls at `y = 0` and `y = 10`, or its wall at
/// `y = 10` alone, and the floor of the block. The underside of the bar starts at `(4.5, 0.5)`
/// in x and z and rises by `(c, s)` over `long`; its thickness is 1.5.
fn block_over_a_shelf(
    [c, s]: [f64; 2],
    long: f64,
    through: bool,
    cx: &mut Cx<'_>,
) -> (Brep, FaceId) {
    let block = scx_make::block(&frame(0., 0., 0.), [mm(10.); 3], cx)
        .unwrap()
        .body;
    let from = if through { -2. } else { 4.5 };
    let at = Frame::new(
        Point3::new(4.5, from, 0.5),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let bar = scx_make::block(&at, [mm(long), mm(12. - from), mm(1.5)], cx)
        .unwrap()
        .body;
    let body = scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body
        .compact()
        .0;
    let floor = body
        .faces()
        .find(
            |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z < -0.99999999),
        )
        .unwrap()
        .id();
    (body, floor)
}

/// A floor that stops the resolution short of a shelf's tip leaves a real gap, and one that passes
/// it by no more leaves a film beside it: neither is a wall that stands next to the floor. The
/// floor is 100 mm2 at every height. The offset past the tip by exactly the resolution and the move
/// that stops so far short of it are refused (row `PF10945`), so each is asked where it builds.
#[test]
fn a_floor_the_resolution_from_a_shelfs_tip_is_built() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (sn, cs) = scx_num::fmath::sin_cos(0.2);
    let (b, floor) = block_over_a_shelf([cs, sn], 7., true, cx);
    let whole = valid(&b, cx);
    let zone = b.resolution().zone().mm();
    let mut built = |by: f64, moves: bool| {
        let depth = 0.5 + by;
        let (body, changes) = if moves {
            let r = direct::move_faces(&b, &[floor], Motion::Offset(mm(-depth)), cx).unwrap();
            (r.body.clone(), r.changes.clone())
        } else {
            let asks = [(floor, mm(-depth))];
            let r = scx_offset::offset_faces(&b, &asks, scx_offset::Join::Extend, cx).unwrap();
            (r.body.clone(), r.changes.clone())
        };
        let want = whole - 100. * depth;
        assert!((valid(&body, cx) - want).abs() < 1e-7, "{by} {moves}");
        assert_eq!(changes.faces.kept(floor).len(), 1, "{by} {moves}");
    };
    for (by, moves) in [(-zone, false), (zone, true)] {
        built(by, moves);
    }
    for by in [-1e-3, -2. * zone, 0., 2. * zone, 1e-3] {
        built(by, false);
        built(by, true);
    }
}

/// A block of side `20 s` with a bar through its wall at `y = 20 s`, its floor and its right wall, and
/// its volume with the floor in by a depth and the wall by another; turned, and `far` away. The
/// underside of the bar starts at `(9, 1) s` in x and z and rises by `slope` through the right wall.
fn turned_shelf(
    s: f64,
    slope: f64,
    far: Vec3,
    cx: &mut Cx<'_>,
) -> (
    Brep,
    [FaceId; 2],
    [Vec3; 2],
    impl Fn(f64, f64) -> f64 + use<>,
) {
    turned_shelf_along(s, slope, [9., 24.], far, cx)
}

/// [`turned_shelf`] with a bar between two other places in y, in units of `s`.
fn turned_shelf_along(
    s: f64,
    slope: f64,
    [y0, y1]: [f64; 2],
    far: Vec3,
    cx: &mut Cx<'_>,
) -> (
    Brep,
    [FaceId; 2],
    [Vec3; 2],
    impl Fn(f64, f64) -> f64 + use<>,
) {
    let (sn, cs) = scx_num::fmath::sin_cos(slope);
    let start = |o: Point3, x: Vec3, y: Vec3, z: Vec3| o + (x * 9. + y * y0 + z) * s;
    let bar = [14., y1 - y0, 3.];
    let (b, faces, ways) = turned_bar_in_a_block(s, slope, &start, bar, far, cx);
    // How far the bar lies in the block in y; in the section it lies between its two sides up to the wall.
    let inside = y1.min(20.) - y0.max(0.);
    let within = move |wall: f64| {
        let w = 11. * s - wall;
        let slab = 3. * s / cs * w;
        let corner = 9. * s * s * sn / cs / 2.;
        inside * s * (slab + corner)
    };
    let volume = move |floor: f64, wall: f64| {
        let w = 20. * s;
        (w - wall) * w * (w - floor) + 14. * (y1 - y0) * 3. * s * s * s - within(wall)
    };
    (b, faces, ways, volume)
}

/// A block of side `20 s` joined with a bar, turned, and `far` away: its floor and its right wall, and
/// the ways into the block from them. The bar starts at `start` of the block's origin and its x, y and z,
/// and has the three sizes `bar` along its slope, in y and up, in units of `s`. The start is written out
/// by the caller since the order of its sums is in the last bits, and they decide some of the rows.
fn turned_bar_in_a_block(
    s: f64,
    slope: f64,
    start: &dyn Fn(Point3, Vec3, Vec3, Vec3) -> Point3,
    bar: [f64; 3],
    far: Vec3,
    cx: &mut Cx<'_>,
) -> (Brep, [FaceId; 2], [Vec3; 2]) {
    let turn = |a: f64| scx_num::fmath::sin_cos(a);
    let ((sa, ca), (sb, cb), (sc, cc)) = (turn(0.7), turn(-0.4), turn(1.1));
    let x = Vec3::new(ca * cb, sa * cb, -sb);
    let y = Vec3::new(ca * sb * sc - sa * cc, sa * sb * sc + ca * cc, cb * sc);
    let z = x.cross(y);
    let o = Point3::ORIGIN + far;
    let block = scx_make::block(&Frame::new(o, z, x).unwrap(), [mm(20. * s); 3], cx)
        .unwrap()
        .body;
    let (sn, cs) = turn(slope);
    let (along, up) = (x * cs + z * sn, z * cs - x * sn);
    let at = start(o, x, y, z);
    let bar = scx_make::block(
        &Frame::new(at, up, along).unwrap(),
        bar.map(|l| mm(l * s)),
        cx,
    )
    .unwrap()
    .body;
    let b = scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body
        .compact()
        .0;
    let faces = [-z, x].map(|n| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.99999999))
            .unwrap()
            .id()
    });
    (b, faces, [z, -x])
}

/// A step of exactly the resolution is a step. The floor of a turned block goes to the tip of a
/// shelf together with the right wall, then on by `1e-5`, and back by as much. The floor by itself
/// stood still for the second step, `1e-5` of stock left over all of it, or was refused the third.
#[test]
fn a_step_of_the_resolution_at_a_shelfs_tip_is_made() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let far = Vec3::new(1e5, -3.5e4, 1.1e5);
    let near = Vec3::new(3., -7., 2.);
    for (s, slope, at, slides) in [
        (0.5, 0.03, far, true),
        (0.5, 0.2, far, true),
        (0.5, 0.39479111969976155, far, true),
        (0.5, 0.2, near, false),
        (0.5, 0.39479111969976155, near, false),
        (10., 0.2, near, false),
        (10., 0.39479111969976155, near, false),
    ] {
        let what = format!("{s} {slope} {slides}");
        let (b, [floor, right], [up, inward], volume) = turned_shelf(s, slope, at, cx);
        let zone = b.resolution().zone().mm();
        let near_tol = 1e-8 * s * s * s.max(1.) + 2e-8;
        assert!((valid(&b, cx) - volume(0., 0.)).abs() < near_tol, "{what}");
        let mut go = |b: &Brep, ids: &[FaceId], by: f64, wall: bool, want: f64| {
            let how = if slides {
                Motion::Translate((if wall { up + inward } else { up }) * by)
            } else {
                Motion::Offset(mm(-by))
            };
            let r = direct::move_faces(b, ids, how, cx)
                .unwrap_or_else(|e| panic!("{what} {by}: {e:?}"));
            assert!((valid(&r.body, cx) - want).abs() < near_tol, "{what} {by}");
            let [kept] = r.changes.faces.kept(*ids.last().unwrap())[..] else {
                panic!("{what} {by}")
            };
            (r.body, kept)
        };
        let (first, floor) = go(&b, &[right, floor], s, true, volume(s, s));
        let (on, floor) = go(&first, &[floor], zone, false, volume(s + zone, s));
        let (back, _) = go(&on, &[floor], -zone, false, volume(s, s));
        assert_eq!(back.vertices().len(), first.vertices().len(), "{what}");
    }
}

fn size(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Steps about the resolution, on from a shelf's tip and back: no answer jumps between a step just
/// too thin for a tool and the next. Each volume is off the exact one by no more than a layer of the
/// step over the floor, and from the resolution itself on by rounding alone.
#[test]
fn steps_about_the_resolution_at_a_shelfs_tip_do_not_jump() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut told = Vec::new();
    for s in [0.5, 1., 10.] {
        for far in [Vec3::new(3., -7., 2.), Vec3::new(1e5, -3.5e4, 1.1e5)] {
            let (b, [floor, _], [up, _], volume) = turned_shelf(s, 0.2, far, cx);
            let zone = b.resolution().zone().mm();
            let first =
                scx_offset::offset_faces(&b, &[(floor, mm(-s))], scx_offset::Join::Extend, cx)
                    .unwrap();
            let [floor] = first.changes.faces.kept(floor)[..] else {
                panic!("{s}")
            };
            let first = first.body;
            let tol = 1e-8 * s * s * s.max(1.) + 2e-8;
            for by in [
                0.9 * zone,
                zone.next_down(),
                zone,
                zone.next_up(),
                1.1 * zone,
                1.5 * zone,
                (2. * zone).next_down(),
                2. * zone,
                (2. * zone).next_up(),
                2.1 * zone,
                3. * zone,
            ] {
                for way in ["move", "translate", "offset"] {
                    let mut go = |b: &Brep, floor: FaceId, by: f64| match way {
                        "move" => direct::move_faces(b, &[floor], Motion::Offset(mm(-by)), cx)
                            .map(|r| (r.body.clone(), r.changes.faces.kept(floor))),
                        "translate" => {
                            direct::move_faces(b, &[floor], Motion::Translate(up * by), cx)
                                .map(|r| (r.body.clone(), r.changes.faces.kept(floor)))
                        }
                        _ => scx_offset::offset_faces(
                            b,
                            &[(floor, mm(-by))],
                            scx_offset::Join::Extend,
                            cx,
                        )
                        .map(|r| (r.body.clone(), r.changes.faces.kept(floor))),
                    };
                    let on = go(&first, floor, by);
                    let back = on.as_ref().ok().map(|(on, kept)| go(on, kept[0], -by));
                    let mut off = |r: &Brep, floor: f64| {
                        let c = scx_check::check(r, cx, scx_check::Scope::Full).unwrap();
                        // At twice the resolution a corner stands off an edge by the two reaches
                        // themselves, and no check can say on which side of that it is.
                        let open = |u: &scx_check::Undecided| {
                            matches!(u, scx_check::Undecided::VertexOffEdge { gap, allowed, .. }
                                if gap.lower() <= allowed.mm() && allowed.mm() <= gap.upper())
                        };
                        let twice = (by - 2. * zone).abs() < 1e-3 * zone;
                        if !c.list.is_empty() || !c.undecided.iter().all(|u| twice && open(u)) {
                            return Err(format!("{:?} {:?}", c.list, c.undecided));
                        }
                        assert_eq!(c.class, scx_check::Class::Solid);
                        Ok(size(r) - volume(floor, 0.))
                    };
                    let layer = 400. * s * s * by + tol;
                    let allowed = if by >= zone.next_down() { tol } else { layer };
                    let mut tell = |what: &str, r: Result<f64, String>| {
                        if !r.as_ref().is_ok_and(|v| v.abs() <= allowed) {
                            told.push(format!("{s} {:e} {way} {by:e} {what}: {r:?}", far.x));
                        }
                    };
                    tell(
                        "on",
                        on.as_ref()
                            .map_err(|e| format!("{e:?}"))
                            .and_then(|(r, _)| off(r, s + by)),
                    );
                    if let Some(back) = back {
                        tell(
                            "back",
                            back.as_ref()
                                .map_err(|e| format!("{e:?}"))
                                .and_then(|(r, _)| off(r, s)),
                        );
                    }
                }
            }
        }
    }
    assert!(told.is_empty(), "{}", told.join("\n"));
}

/// An offset out of the stock goes on from a rim that a slope splits, as the move does: from just
/// past the far end of the slope, on and back.
#[test]
fn a_split_rim_is_offset_out_as_it_is_moved() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, [floor, _], _, volume) = turned_shelf(1., 0.03, Vec3::new(3., -7., 2.), cx);
    let zone = b.resolution().zone().mm();
    let far = 1. + 11. * scx_num::fmath::tan(0.03) + 2. * zone;
    let mut offset = |b: &Brep, floor: FaceId, by: f64, want: f64| {
        let r = scx_offset::offset_faces(b, &[(floor, mm(-by))], scx_offset::Join::Extend, cx)
            .unwrap_or_else(|e| panic!("{by}: {e:?}"));
        assert!((valid(&r.body, cx) - want).abs() < 1e-7, "{by}");
        let [kept] = r.changes.faces.kept(floor)[..] else {
            panic!("{by}")
        };
        (r.body, kept)
    };
    let (first, floor) = offset(&b, floor, far, volume(far, 0.));
    for by in [2e-4, 0.03] {
        let (on, floor) = offset(&first, floor, by, volume(far + by, 0.));
        let (back, _) = offset(&on, floor, -by, volume(far, 0.));
        assert_eq!(back.vertices().len(), first.vertices().len(), "{by}");
    }
}

/// The floor stands the resolution past the far end of a shelf. A tool that starts from there has
/// a cap within reach of that end's corner. The next offset goes on all the same, and so does one
/// of the resolution itself, too thin for a tool.
#[test]
fn a_floor_goes_on_from_the_resolution_past_a_shelfs_far_end() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, floor) = block_over_a_shelf([12. / 13., 5. / 13.], 3.5, false, cx);
    let whole = valid(&b, cx);
    let zone = b.resolution().zone().mm();
    let depth = 0.5 + 3.5 * 5. / 13. + zone;
    let mut offset = |b: &Brep, face: FaceId, by: f64, want: f64| {
        let asks = [(face, mm(-by))];
        let r = scx_offset::offset_faces_with(
            b,
            &asks,
            scx_offset::Join::Extend,
            scx_local::PastEnd::AsBefore,
            cx,
        )
        .unwrap();
        assert!((valid(&r.body, cx) - want).abs() < 1e-7, "{by}");
        (r.body.clone(), r.changes.faces.kept(face)[0])
    };
    let (first, next) = offset(&b, floor, depth, whole - 100. * depth);
    for on in [zone, 2e-4, 0.015] {
        offset(&first, next, on, whole - 100. * (depth + on));
    }
    // To stop at the shelf's end isn't built for some of these: the spaces swept come to a defect there, and the refusal by
    // name holds it.
    let mut held = 0;
    for (on, face, by) in [
        (&b, floor, depth),
        (&first, next, zone),
        (&first, next, 2e-4),
        (&first, next, 0.015),
    ] {
        let asks = [(face, mm(-by))];
        let Err(e) = scx_offset::offset_faces(on, &asks, scx_offset::Join::Extend, cx) else {
            continue;
        };
        let scx_offset::OffsetError::Local(scx_local::LocalError::Refused(
            scx_local::LocalRefusal::Move(scx_local::MoveRefusal::PastFold { cause, .. }),
        )) = &e
        else {
            panic!("{by}: {e:?}");
        };
        if let Some(cause) = cause {
            held += 1;
            assert!(e.to_string().contains(&format!(" ({cause})")), "{by}: {e}");
        }
    }
    assert!(held > 0);
}

/// Steps of one to a few times the resolution beside the two tips of a shelf, on and back. Each was
/// built before a split rim was swept, and the sweep had no tool for it: too little of the slope
/// left for the tool's two corners, a corner that stands ahead of the end, a tip passed or not
/// reached by a film, a tip sewn into the rim that the next step parts from it. The floor is 100 mm2 at every height, and what is asked of a volume is a
/// thousandth of the resolution over it: a tip half the resolution off is sewn into the rim. The
/// near tip is asked with a bar through one wall: through both, its first place takes a layer with it
/// and most steps from there are refused, as before.
#[test]
fn small_steps_beside_a_shelfs_tips_are_built() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let z = 1e-5;
    // Slope, length of the bar, whether the floor starts from the far tip, how far past the tip its
    // first place is, the steps from there, and whether they are moves.
    for (slope, long, from_far, past, steps, moves) in [
        (1.2, 7., true, -1.5 * z, vec![2. * z], true),
        (1.2, 7., true, -1.5 * z, vec![2.1 * z], true),
        (0.03, 7., false, -0.5 * z, vec![2.1 * z, -2.1 * z], false),
        (0.2, 7., false, -0.5 * z, vec![2.1 * z, -2.1 * z], false),
        (0.8, 3.5, true, 0., vec![1.1 * z, -1.1 * z], false),
        (0.8, 7., true, 0., vec![1.1 * z, -1.1 * z], false),
        (0.03, 3.5, true, 1.1 * z, vec![-1.5 * z, 1.5 * z], true),
        (0.39, 3.5, true, -z, vec![1.1 * z, -1.1 * z], false),
        (0.39, 3.5, true, -z, vec![-1.5 * z, 1.5 * z], false),
        (1.2, 7., true, z, vec![-1.5 * z, 1.5 * z], false),
    ] {
        let (sn, cs) = scx_num::fmath::sin_cos(slope);
        let bars: &[bool] = if from_far { &[false, true] } else { &[false] };
        for &through in bars {
            let (b, floor) = block_over_a_shelf([cs, sn], long, through, cx);
            let whole = valid(&b, cx);
            let tip = if from_far {
                0.5 + (long * sn).min(5.5 * sn / cs)
            } else {
                0.5
            };
            let (mut body, mut face, mut depth) = (b, floor, 0.);
            for by in [tip + past].iter().chain(&steps) {
                let what = format!("{slope} {long} {past:e} {by:e} {through}");
                let kept = if moves {
                    let r = direct::move_faces(&body, &[face], Motion::Offset(mm(-by)), cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    body = r.body.clone();
                    r.changes.faces.kept(face)
                } else {
                    let asks = [(face, mm(-by))];
                    let r = scx_offset::offset_faces(&body, &asks, scx_offset::Join::Extend, cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    body = r.body.clone();
                    r.changes.faces.kept(face)
                };
                depth += by;
                let off = valid(&body, cx) - (whole - 100. * depth);
                assert!(off.abs() < 1e-6, "{what}: {off:e}");
                let [f] = kept[..] else { panic!("{what}") };
                face = f;
            }
        }
    }
}

/// A bar leans out through two walls of the block at once, and the floor goes in past its tip and back
/// out below it. What stands beyond the wall ends at the tip, so the wall under the bar is not there to
/// run on: an offset may refuse the way back, or fill what the floor sweeps, but not leave it hollow.
#[test]
fn a_floor_back_past_a_shelfs_tip_leaves_no_hollow() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(&frame(0., 0., 0.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let (s, c) = (5. / 13., 12. / 13.);
    let at = Frame::new(
        Point3::new(9., 9., 1.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let bar = scx_make::block(&at, [mm(14.), mm(15.), mm(3.)], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body
        .compact()
        .0;
    let floor = b
        .faces()
        .find(
            |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z < -0.99999999),
        )
        .unwrap()
        .id();
    let tip = 1. + 11. * 5. / 12.;
    let offset = |b: &Brep, f: FaceId, by: f64, cx: &mut Cx<'_>| {
        scx_offset::offset_faces(b, &[(f, mm(by))], scx_offset::Join::Extend, cx)
    };
    for past in [1e-3, 0.1] {
        let first = offset(&b, floor, -(tip + past), cx).unwrap();
        let kept = first.changes.faces.kept(floor);
        let [f] = kept[..] else { panic!("{past}") };
        let was = valid(&first.body, cx);
        for back in [past + 0.029, tip + past - 1., tip + past] {
            // The floor is 400 mm2 at every height of the block.
            if let Ok(r) = offset(&first.body, f, back, cx) {
                let off = valid(&r.body, cx) - (was + 400. * back);
                assert!(off.abs() < 1e-6, "{past} {back}: {off:e}");
            }
        }
        // Short of the tip it is built.
        let r = offset(&first.body, f, past / 2., cx).unwrap();
        let off = valid(&r.body, cx) - (was + 200. * past);
        assert!(off.abs() < 1e-6, "{past}: {off:e}");
    }
}

/// A way back that is refused by a known name today. It may be built one day, and then right: `want`
/// is its volume, and a film of a hundredth of the resolution over the floor is already too much.
fn refused_by_name_or_right<E: std::fmt::Debug>(
    back: Result<Brep, E>,
    name: [&str; 2],
    (want, floor): (f64, f64),
    cx: &mut Cx<'_>,
) {
    match back {
        Ok(r) => {
            let off = valid(&r, cx) - want;
            assert!(off.abs() < 1e-7 * floor, "{name:?}: {off:e}");
        }
        Err(e) => {
            let e = format!("{e:?}");
            assert!(name.iter().all(|n| e.contains(n)), "{e}");
        }
    }
}

/// Ways back by a few times the resolution that are refused by name or right, and never built wrong.
/// Two bodies whose Boolean parts at a corner of the tool (row `PF11806`), as moves: a bar through one
/// wall, and one that falls towards the right wall and leaves through both side walls. Rounding
/// decides them: a step a little longer or shorter, or a corner of the bar summed in another order, is
/// built. Then an offset far out (row `PF11958`), whichever of the two faces was picked first: it is right,
/// and the check can't decide one question at its allowance.
#[test]
fn small_ways_back_beside_a_shelfs_tip_are_refused_by_name() {
    type Start<'a> = &'a dyn Fn(Point3, Vec3, Vec3, Vec3) -> Point3;
    type Row<'a> = (f64, f64, Start<'a>, [f64; 3], f64, f64, f64);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let near = Vec3::new(3., -7., 2.);
    let (rise, _) = scx_num::fmath::sin_cos(0.8);
    let rises = |o: Point3, x: Vec3, y: Vec3, z: Vec3| o + (x * 9. + y * 9. + z);
    let falls =
        |o: Point3, x: Vec3, y: Vec3, z: Vec3| o + x * 110. + y * -40. + z * (10. + 70. * rise);
    let bars: [Row<'_>; 2] = [
        (
            1.,
            0.8,
            &rises,
            [14., 15., 3.],
            11.042990272593318,
            2.1e-5,
            4. * 42.,
        ),
        (
            10.,
            -0.8,
            &falls,
            [7., 28., 3.],
            60.214931362966594,
            2e-5,
            8. * 21.,
        ),
    ];
    // Both bars end short of the right wall; `aside` is what stands beyond the walls.
    for (s, slope, start, bar, d, by, aside) in bars {
        let (b, [floor, _], _) = turned_bar_in_a_block(s, slope, start, bar, near, cx);
        let area = 400. * s * s;
        let volume = |d: f64| area * (20. * s - d) + aside * s * s * s;
        let (mut body, mut face, mut depth) = (b, floor, 0.);
        for step in [d, by] {
            let r = direct::move_faces(&body, &[face], Motion::Offset(mm(-step)), cx).unwrap();
            depth += step;
            let off = valid(&r.body, cx) - volume(depth);
            assert!(off.abs() < 1e-7 * area, "{s} {step}: {off:e}");
            face = r.changes.faces.kept(face)[0];
            body = r.body;
        }
        let back = direct::move_faces(&body, &[face], Motion::Offset(mm(by)), cx).map(|r| r.body);
        refused_by_name_or_right(back, ["Boolean(Defect(Build", ""], (volume(d), area), cx);
    }

    let far = Vec3::new(1e5, -3.5e4, 1.1e5);
    let (b, [floor, right], _, volume) = turned_shelf(10., 0.39479111969976155, far, cx);
    for picks in [[floor, right], [right, floor]] {
        let (on, floor) = floor_on_from_a_tip(&b, picks, floor, 10.00001, 1.98e-5, cx);
        let back = offset_by(&on, floor, 1.98e-5, cx).unwrap();
        // The strip left is just as high as the check allows, so far out it can't tell.
        let found = scx_check::check(&back, cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{found:?}");
        let off = size(&back) - volume(10.00001, 10.00001);
        assert!(off.abs() < 1e-7 * 4e4, "{off:e}");
    }
}

fn offset_by(
    b: &Brep,
    face: FaceId,
    by: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, scx_offset::OffsetError> {
    scx_offset::offset_faces(b, &[(face, mm(by))], scx_offset::Join::Extend, cx).map(|r| r.body)
}

/// Two faces offset inwards by `d` in the order they are picked, then the `floor`, one of them, on by `by`.
fn floor_on_from_a_tip(
    b: &Brep,
    picks: [FaceId; 2],
    floor: FaceId,
    d: f64,
    by: f64,
    cx: &mut Cx<'_>,
) -> (Brep, FaceId) {
    let extend = scx_offset::Join::Extend;
    let first = scx_offset::offset_faces(b, &picks.map(|f| (f, mm(-d))), extend, cx).unwrap();
    let [floor] = first.changes.faces.kept(floor)[..] else {
        panic!("the floor is one face")
    };
    let on = scx_offset::offset_faces(&first.body, &[(floor, mm(-by))], extend, cx).unwrap();
    let [floor] = on.changes.faces.kept(floor)[..] else {
        panic!("the floor is one face")
    };
    (on.body, floor)
}

/// The floor and the right wall go in together to exactly the resolution past a shelf's near tip, the
/// floor goes on by 1.05e-5 and back. What is left of the bar's end at the tip is a triangle whose least
/// altitude is exactly the resolution. One winding takes both faces and keeps it; a pull of the one face
/// after the other put it at 9.99999999975e-6, and the way back was refused (row `PF12123`).
#[test]
fn a_way_back_to_exactly_the_resolution_past_a_shelfs_tip_is_made() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let near = Vec3::new(3., -7., 2.);
    let (b, [floor, right], _, volume) = turned_shelf_along(1., 0.2, [-4., 14.], near, cx);
    assert!((valid(&b, cx) - volume(0., 0.)).abs() < 1e-7);
    // The way there and back is 21 half steps of 1e-6, multiplied out: the last bits decide.
    let by = 21. * 5e-7;
    for picks in [[floor, right], [right, floor]] {
        for past in [1., 1.001, 1.1] {
            let d = 1. + past * 1e-5;
            let (on, floor) = floor_on_from_a_tip(&b, picks, floor, d, by, cx);
            assert!((valid(&on, cx) - volume(d + by, d)).abs() < 4e-5, "{past}");
            let back = offset_by(&on, floor, by, cx).unwrap();
            let off = valid(&back, cx) - volume(d, d);
            assert!(off.abs() < 1e-7, "{past}: {off:e}");
        }
    }
}

/// Row PF11159: the stops on either side of each place where the sweep hands over to the offset
/// join, on a block of 60 whose bar rises at 0.45, and one more step from there.
#[test]
fn a_floor_stops_on_either_side_of_where_the_sweep_cannot_be_read() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let near = Vec3::new(3., -7., 2.);
    let (b, [floor, right], _, volume) = turned_shelf_along(3., 0.45, [4., 24.], near, cx);
    assert!((valid(&b, cx) - volume(0., 0.)).abs() < 1e-7 * 3600.);
    let (sn, cs) = scx_num::fmath::sin_cos(0.45);
    let far = 3. + 33. * sn / cs;
    for d in [
        3. + (2. * cs - 0.05) * 1e-5,
        3. + (2. * cs + 0.05) * 1e-5,
        far - 2.05e-5,
        far - 1.95e-5,
        far,
        far + 1.05e-5,
        far + 1e-3,
    ] {
        let made = direct::move_faces_with(
            &b,
            &[floor],
            Motion::Offset(mm(-d)),
            scx_local::PastEnd::AsBefore,
            cx,
        )
        .unwrap();
        let off = valid(&made.body, cx) - volume(d, 0.);
        assert!(off.abs() < 1e-7 * 3600., "{d}: {off:e}");
        let [on] = made.changes.faces.kept(floor)[..] else {
            panic!("{d}: the floor is one face")
        };
        let made = direct::move_faces_with(
            &made.body,
            &[on],
            Motion::Offset(mm(-0.09)),
            scx_local::PastEnd::AsBefore,
            cx,
        )
        .unwrap();
        let off = valid(&made.body, cx) - volume(d + 0.09, 0.);
        assert!(off.abs() < 1e-7 * 3600., "{d} and on: {off:e}");
    }
    // Both pulled in: where the shelf ends on the moved wall, and well past it.
    let moved = far / (1. + sn / cs);
    for d in [moved - 1.25e-5, moved + 1.25e-5, moved + 1., far] {
        for picks in [[floor, right], [right, floor]] {
            let asks = picks.map(|f| (f, mm(-d)));
            let made = scx_offset::offset_faces_with(
                &b,
                &asks,
                scx_offset::Join::Extend,
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .unwrap();
            let off = valid(&made.body, cx) - volume(d, d);
            assert!(off.abs() < 1e-7 * 3600., "{d}: {off:e}");
        }
    }
}

/// Row PF11159: a small step from a first move that is the plain sweep's stays right, as it was
/// before that move had a route of its own.
#[test]
fn small_steps_from_beside_a_shelfs_far_end_stay_right() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let slope: f64 = 0.39479111969976155;
    let near = Vec3::new(3., -7., 2.);
    let (b, [floor, _], _, volume) = turned_shelf_along(1., slope, [9., 24.], near, cx);
    let d = 1. + 11. * scx_num::fmath::tan(slope) + 1e-3;
    let made = direct::move_faces(&b, &[floor], Motion::Offset(mm(-d)), cx).unwrap();
    assert!((valid(&made.body, cx) - volume(d, 0.)).abs() < 4e-5);
    let [on] = made.changes.faces.kept(floor)[..] else {
        panic!("the floor is one face")
    };
    let made = direct::move_faces(&made.body, &[on], Motion::Offset(mm(1.5e-5)), cx).unwrap();
    assert!((valid(&made.body, cx) - volume(d - 1.5e-5, 0.)).abs() < 4e-5);
}

/// Row PF11159: far from the origin the sweep leaves the wall under the shelf in two pieces whose
/// normals differ in the last bits. Both are long, so they are read as one wall, and the floor goes on past
/// the shelf and back.
#[test]
fn a_distant_floor_goes_on_from_beside_a_shelfs_tip() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let far = Vec3::new(1e5, -3.5e4, 1.1e5);
    let (b, [mut floor, _], _, volume) = turned_shelf(1., 0.2, far, cx);
    let (mut on, mut d) = (b, 0.);
    for step in [1.001, 2e-4, -2e-4] {
        d += step;
        let made = direct::move_faces(&on, &[floor], Motion::Offset(mm(-step)), cx).unwrap();
        let off = valid(&made.body, cx) - volume(d, 0.);
        assert!(off.abs() < 1e-7 * 400., "{d}: {off:e}");
        let [next] = made.changes.faces.kept(floor)[..] else {
            panic!("{d}: the floor is one face")
        };
        (on, floor) = (made.body, next);
    }
}

/// Row PF11159: what stands under the bar's end once the floor has passed the shelf's near tip is a
/// triangle as high as the floor went past it. Above the resolution it stays, beside the origin and
/// 1.5e5 mm away alike. The film's height is told from the input.
///
/// Known fault (#3374): up to the resolution it should be left out and named, and the move is refused instead, as
/// since row PF12182: the floor's outline crosses the bar's tip there.
#[test]
fn a_strip_above_the_resolution_stays_wherever_the_body_lies() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for at in [Vec3::new(3., -7., 2.), Vec3::new(1e5, -3.5e4, 1.1e5)] {
        for slope in [0.2, 0.45] {
            let (b, [floor, _], _, volume) = turned_shelf_along(1., slope, [4., 24.], at, cx);
            for past in [0.5, 0.999, 0.99999] {
                let d = 1. + past * 1e-5;
                let refused = direct::move_faces(&b, &[floor], Motion::Offset(mm(-d)), cx);
                assert!(
                    matches!(
                        &refused,
                        Err(scx_offset::OffsetError::Local(
                            scx_local::LocalError::Refused(scx_local::LocalRefusal::Replace(
                                scx_local::ReplaceRefusal::LoopCrossesItself { .. }
                            ))
                        ))
                    ),
                    "{at:?} {slope} {past}: {refused:?}"
                );
            }
            for (past, faces) in [(0., 13), (1.00001, 14), (1.0001, 14), (1.01, 14)] {
                let d = 1. + past * 1e-5;
                let made = direct::move_faces(&b, &[floor], Motion::Offset(mm(-d)), cx).unwrap();
                assert_eq!(made.body.faces().count(), faces, "{at:?} {slope} {past}");
                let off = valid(&made.body, cx) - volume(d, 0.);
                assert!(off.abs() < 1e-7 * 400., "{at:?} {slope} {past}: {off:e}");
            }
        }
    }
}

/// Row PF11159: the same wall with a groove close by the shelf's tip, so the piece of it that is left
/// there is 0.001 to 1 long and its normal far from the origin may be off by more than is allowed for one wall.
/// Such a wall need not be recognised: the next step is right or refused by name.
#[test]
fn a_short_piece_of_wall_beside_a_shelfs_tip_is_never_built_wrong() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let turn = |a: f64| scx_num::fmath::sin_cos(a);
    let ((sa, ca), (sb, cb), (sc, cc)) = (turn(0.7), turn(-0.4), turn(1.1));
    let x = Vec3::new(ca * cb, sa * cb, -sb);
    let y = Vec3::new(ca * sb * sc - sa * cc, sa * sb * sc + ca * cc, cb * sc);
    let z = x.cross(y);
    for (at, near) in [
        (Vec3::new(3., -7., 2.), true),
        (Vec3::new(1e5, -3.5e4, 1.1e5), false),
    ] {
        for wide in [1e-3, 1e-2, 1e-1, 1.] {
            let (b, _, _, volume) = turned_shelf(1., 0.2, at, cx);
            let from = Point3::ORIGIN + at + x * (9. - wide - 0.01) + y * 19. - z;
            let groove = scx_make::block(
                &Frame::new(from, z, x).unwrap(),
                [mm(0.01), mm(2.), mm(2.003)],
                cx,
            )
            .unwrap()
            .body;
            let b = scx_boolean::boolean(&b, &groove, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let floor = b
                .faces()
                .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(-z) > 0.99999999))
                .unwrap()
                .id();
            let grooved = |d: f64| volume(d, 0.) - 0.01 * (1.003 - d);
            assert!((valid(&b, cx) - grooved(0.)).abs() < 4e-5);
            let made = direct::move_faces(&b, &[floor], Motion::Offset(mm(-1.001)), cx).unwrap();
            assert!((valid(&made.body, cx) - grooved(1.001)).abs() < 4e-5);
            let [on] = made.changes.faces.kept(floor)[..] else {
                panic!("{wide}: the floor is one face")
            };
            let next = direct::move_faces(&made.body, &[on], Motion::Offset(mm(-2e-4)), cx);
            let next = next.map(|m| m.body);
            let want = (grooved(1.0012), 400.);
            if near {
                assert!((valid(&next.unwrap(), cx) - want.0).abs() < 4e-5);
            } else {
                refused_by_name_or_right(next, ["PassesEnd", "Move"], want, cx);
            }
        }
    }
}
