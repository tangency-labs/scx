// Written for solidcorex. Apache-2.0.
use super::*;

fn sloped(face: &scx_brep::Face<'_>) -> bool {
    let Surface::Plane(plane) = face.surface() else {
        return false;
    };
    let vertical = plane.frame().z().as_vec().z.abs();
    vertical > 0.1 && vertical < 0.99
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
        }
    }
}

#[test]
fn the_rail_can_end_on_a_cylinder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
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

fn advance(
    b: &Brep,
    id: FaceId,
    d: f64,
    route: u8,
    cx: &mut Cx<'_>,
) -> scx_brep::op::Done<scx_local::Moved> {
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
        if sides == 50 {
            assert!(cut.faces().any(|f| f.uses().count() == 3));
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
                assert!(matches!(
                    direct::replace_faces(&cut, &with, cx),
                    Err(scx_offset::OffsetError::Local(
                        scx_local::LocalError::Refused(scx_local::LocalRefusal::Replace(
                            scx_local::ReplaceRefusal::GapDoesNotClose { .. }
                        ))
                    ))
                ));
            }
            for factor in [1., 1.5] {
                let out = plan.apply(by(factor), cx).unwrap();
                assert!((valid(&out.body, cx) - want).abs() < 1e-5);
                assert_eq!(out.body.faces().len(), blank.faces().len());
                no_tool(&out.changes);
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
        for _ in 0..2 {
            ids.reverse();
            let out =
                direct::move_faces(&cut, &ids, Motion::Offset(mm(0.8 / 2f64.sqrt())), cx).unwrap();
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
    for (sides, period, width, ripple) in [
        (25, 2, 0.8, 0.),
        (25, 3, 1.4, 0.),
        (32, 2, 1.4, 0.),
        (32, 3, 2.4, 0.),
        (25, 2, 0.8, 0.08),
        (32, 2, 1.4, 0.08),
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
            .enumerate()
            .filter(|(i, _)| (i + 1) % period != 0)
            .map(|(_, u)| u.edge().id())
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
        assert_eq!(ids.len(), sides - sides / period);
        assert!(
            ids.iter()
                .any(|&id| cut.face(id).unwrap().uses().count() > 4)
        );
        if sides == 32 {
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
