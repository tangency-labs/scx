// Written for solidcorex. Apache-2.0.
//! The first and last intersection of a beveled end with the stock wall.
use super::*;

fn stock(cx: &mut Cx<'_>) -> Brep {
    turned([[10., 0.], [10., 16.25], [9.25, 17.]], cx)
}

/// The solid turned about Z from the axis out to the end, the wall and the
/// bevel between these points, given as radius and height, and back.
fn turned([foot, edge, rim]: [[f64; 2]; 3], cx: &mut Cx<'_>) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let q = Point2::new;
    let pts = [
        q(0., foot[1]),
        q(foot[0], foot[1]),
        q(edge[0], edge[1]),
        q(rim[0], rim[1]),
        q(0., rim[1]),
    ];
    let edges = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(edges, vec![], cx.doc.resolution()).unwrap();
    let fr = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    scx_make::revolve(&region, &fr, scx_make::Turn::Full, cx)
        .unwrap()
        .body
}

fn rim(b: &Brep) -> (FaceId, FaceId, EdgeId) {
    let cone = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    // Both ends can lie high, but only the cap meets the bevel.
    let (cap, edge) = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .find_map(|f| {
            let mut uses = f.uses();
            let met = uses.find(|u| u.edge().fins().any(|f| f.face == cone))?;
            Some((f.id(), met.edge().id()))
        })
        .unwrap();
    (cap, cone, edge)
}

#[test]
fn a_conical_bevel_can_break_through_and_close_again() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let (cap, cone, edge) = rim(&b);
    let v = valid(&b, cx);
    let shifted = direct::move_faces(&b, &[cone, cap], Motion::Translate(Vec3::X), cx).unwrap();
    no_tool(&shifted.changes);
    let (lid, cut, arc) = rim(&shifted.body);
    assert_eq!(shifted.changes.edges.kept(edge), [arc]);
    assert_eq!(shifted.changes.faces.kept(cap), [lid]);
    assert_eq!(shifted.changes.faces.kept(cone), [cut]);
    // The wall seam may divide the new arc. Only the bevel arc continues the pick.
    let cylinder = wall(&shifted.body);
    let ends = shifted.body.face(lid).unwrap();
    assert!(
        ends.uses()
            .any(|u| u.edge().fins().any(|f| f.face == cylinder))
    );
    assert!(
        ends.uses()
            .all(|u| u.edge().id() == arc || u.edge().fins().any(|f| f.face == cylinder))
    );
    // In polar coordinates about the displaced axis integrate the height
    // min(17,26.25-r) out to the cylinder r = sqrt(100-sin² t)-cos t.
    assert!((valid(&shifted.body, cx) - 5308.00754167549).abs() < 1e-6);
    let back = direct::replace_faces(
        &shifted.body,
        &[
            (lid, b.face(cap).unwrap().surface().clone()),
            (cut, b.face(cone).unwrap().surface().clone()),
        ],
        cx,
    )
    .unwrap();
    no_tool(&back.changes);
    let (lid2, cut2, circle) = rim(&back.body);
    assert_eq!(back.changes.edges.kept(arc), [circle]);
    assert_eq!(back.changes.faces.kept(lid), [lid2]);
    assert_eq!(back.changes.faces.kept(cut), [cut2]);
    assert_eq!(back.body.face(lid2).unwrap().uses().count(), 1);
    assert!((valid(&back.body, cx) - v).abs() < 1e-6);
}

/// The faces and rim edge of a bevel on stock along Z, the seam of its wall
/// and of the bevel at the given angles, its cap square to `n` through
/// (0, 0, 17) with a rim of 9.25 and a 45 degree bevel.
fn leaning(n: Vec3, seams: [f64; 2], cx: &mut Cx<'_>) -> Brep {
    let dir = |deg: f64| {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        Vec3::new(c, s, 0.)
    };
    let bar = Frame::new(Point3::ORIGIN, Vec3::Z, dir(seams[0])).unwrap();
    let bar = scx_make::cylinder(&bar, mm(10.), mm(40.), cx).unwrap().body;
    let foot = Point3::new(0., 0., 17.) - n * 60.;
    let x = dir(seams[1]) - n * n.dot(dir(seams[1]));
    let cone = Frame::new(foot, n, x).unwrap();
    let cone = scx_make::cone(&cone, [mm(69.25), mm(9.25)], mm(60.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&bar, &cone, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

const LEAN: Vec3 = Vec3::new(0.28, 0., 0.96);

/// The volumes are integrals over the depth below the cap of what the bevel
/// leaves of the wall's section, worked out apart from the kernel.
#[test]
fn a_bevel_on_leaning_stock_opens_and_closes_wherever_the_seams_lie() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    const HOME: f64 = 5_309.955_706_409_6;
    // Both sideways moves pass the wall by 0.15 and 1.25 on one side only.
    // At 0.9 up the lean the rim is still 0.22 inside.
    let up = Vec3::new(0.96, 0., -0.28);
    let opening = [
        (Vec3::Y * 0.9, 5_296.580_208_646_4),
        (Vec3::Y * 2., 5_251.719_385_380_4),
        (up * 2., 5_269.402_512_592_1),
    ];
    let inside = (up * 0.9, 5_305.731_937_142_5);
    // Every move with the seams off the lean; the first with them on it, across
    // it, and sampled.
    let runs = [
        (Proofs::Prove, [37., 200.], 3),
        (Proofs::Prove, [0., 0.], 1),
        (Proofs::Prove, [90., 90.], 1),
        (Proofs::Sample, [37., 200.], 1),
    ];
    for (proofs, seams, count) in runs {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = leaning(LEAN, seams, cx);
        let (cap, cone, edge) = rim(&b);
        assert!((valid(&b, cx) - HOME).abs() < 1e-6);
        let at = |b: &Brep, id: FaceId, v: Vec3| {
            let s = b.face(id).unwrap().surface();
            (id, s.transformed(&Affine::translation(v)).unwrap().0)
        };
        for (v, want) in opening.into_iter().take(count) {
            let out = direct::move_faces(&b, &[cap, cone], Motion::Translate(v), cx)
                .unwrap_or_else(|e| panic!("{seams:?} {v:?}: {e:?}"));
            no_tool(&out.changes);
            let (lid, cut, arc) = rim(&out.body);
            let got = valid(&out.body, cx);
            assert!((got - want).abs() < 1e-6, "{seams:?} {v:?} {got}");
            assert_eq!(out.changes.edges.kept(edge), [arc]);
            assert_eq!(out.changes.faces.kept(cap), [lid]);
            assert_eq!(out.changes.faces.kept(cone), [cut]);
            // Back home, and to where the rim clears the wall by less
            // than its projection narrows.
            for (to, want) in [(Vec3::ZERO, HOME), inside] {
                let with = [at(&out.body, lid, to - v), at(&out.body, cut, to - v)];
                let back = direct::replace_faces(&out.body, &with, cx)
                    .unwrap_or_else(|e| panic!("{seams:?} {v:?} to {to:?}: {e:?}"));
                no_tool(&back.changes);
                let (lid2, cut2, circle) = rim(&back.body);
                let got = valid(&back.body, cx);
                assert!((got - want).abs() < 1e-6, "{seams:?} {v:?} to {to:?} {got}");
                assert_eq!(back.changes.edges.kept(arc), [circle]);
                assert_eq!(back.changes.faces.kept(lid), [lid2]);
                assert_eq!(back.changes.faces.kept(cut), [cut2]);
                assert_eq!(back.body.face(lid2).unwrap().uses().count(), 1);
            }
        }
    }
}

/// A hole, a void and a bevel at the other end are no part of the restored
/// stock, so the edit must not take this way and lose them.
#[test]
fn nothing_else_on_the_stock_is_lost() {
    use scx_boolean::BooleanOp::{Intersect, Subtract};
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let hole = scx_make::cylinder(&frame(0., 0., -1.), mm(2.), mm(6.), cx)
        .unwrap()
        .body;
    let void = scx_make::sphere(&frame(0., 0., 6.), mm(2.), cx)
        .unwrap()
        .body;
    let foot = scx_make::cone(&frame(0., 0., 0.), [mm(9.), mm(39.)], mm(30.), cx)
        .unwrap()
        .body;
    for (tool, op) in [(&hole, Subtract), (&void, Subtract), (&foot, Intersect)] {
        let b = scx_boolean::boolean(&b, tool, op, cx).unwrap().body;
        let whole = valid(&b, cx);
        let cap = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z > 10.))
            .unwrap();
        let cone = cap.uses().next().unwrap().edge();
        let cone = cone.fins().find(|f| f.face != cap.id()).unwrap().face;
        // The move takes as much off the bevel as off the plain stock.
        let taken = 5_323.477_838_893_1 - 5_308.007_541_675_5;
        if let Ok(out) = direct::move_faces(&b, &[cap.id(), cone], Motion::Translate(Vec3::X), cx) {
            assert!((valid(&out.body, cx) - (whole - taken)).abs() < 1e-6);
        }
    }
}

/// The same body in nets has no cylinder or cone to read.
#[test]
fn a_nurbs_twin_of_the_bevel_is_refused_or_right() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let (cap, cone, _) = rim(&b);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    if let Ok(out) = direct::move_faces(&twin, &[cap, cone], Motion::Translate(Vec3::X), cx) {
        assert!((valid(&out.body, cx) - 5_308.007_541_675_5).abs() < 1e-5);
    }
}

/// A wall 0.01 in radius under a rim of 0.009 and a bevel of slope 5, which
/// moves by 0.002 and then meets the wall 0.0006 down. An end at 0.000605 is
/// half a resolution from it there, one at 0.00062 nearly two.
#[test]
fn a_steep_bevel_keeps_a_resolution_off_the_opposite_end() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for (depth, want, clear) in [
        (0.000_605, 1.724_707_156e-7, false),
        (0.000_62, 1.771_831_046e-7, true),
    ] {
        let b = turned([[0.01, 17. - depth], [0.01, 16.9998], [0.009, 17.]], cx);
        let (cap, cone, _) = rim(&b);
        let out = direct::move_faces(&b, &[cap, cone], Motion::Translate(Vec3::X * 0.002), cx);
        assert!(out.is_ok() || !clear, "{:?}", out.err());
        if let Ok(out) = out {
            let got = valid(&out.body, cx);
            assert!((got - want).abs() < 1e-14, "{depth} {got:e}");
        }
    }
}

#[test]
fn the_conical_bevel_can_return_from_a_point_contact() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let (cap, cone, edge) = rim(&b);
    let v = valid(&b, cx);
    for by in [Vec3::X * 0.75, Vec3::Y * 0.75] {
        let touch = direct::move_faces(&b, &[cone], Motion::Translate(by), cx).unwrap();
        no_tool(&touch.changes);
        let (lid, cut, circle) = rim(&touch.body);
        assert_eq!(touch.changes.faces.kept(cap), [lid]);
        assert_eq!(touch.changes.edges.kept(edge), [circle]);
        assert!((valid(&touch.body, cx) - 5314.645217323997).abs() < 1e-6);
        let e = touch.body.edge(circle).unwrap();
        assert_eq!(e.start().id(), e.end().id());
        let cylinder = wall(&touch.body);
        assert!(
            e.start()
                .edges()
                .any(|e| e.fins().any(|f| f.face == cylinder))
        );
        let back = direct::move_faces(&touch.body, &[cut], Motion::Translate(-by), cx).unwrap();
        no_tool(&back.changes);
        assert!((valid(&back.body, cx) - v).abs() < 1e-6);
        assert_eq!(back.changes.edges.kept(circle), [rim(&back.body).2]);
    }
}

/// The projected circle has semiaxes 9.999 and 9.0001. A shift
/// almost along the minor axis gives four crossings of the wall.
#[test]
fn an_oblique_rim_can_separate_and_rejoin() {
    use scx_num::{fmath, frame::Sense, vector2d::Point2};
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let q = Point2::new;
    let pts = [q(0., 0.), q(10., 0.), q(10., 20.), q(0., 20.)];
    let edges = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(edges, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let b = scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
        .unwrap()
        .body;
    let z: f64 = 9.0001 / 9.999;
    let y = (1. - z * z).sqrt();
    let targets = b
        .faces()
        .filter_map(|f| {
            let Surface::Plane(plane) = f.surface() else {
                return None;
            };
            let m = Affine::rotation(plane.frame().origin(), Vec3::X, -fmath::acos(z)).unwrap();
            Some((f.id(), f.surface().transformed(&m).unwrap().0))
        })
        .collect::<Vec<_>>();
    let stock = direct::replace_faces(&b, &targets, cx).unwrap().body;
    let frame = Frame::new(Point3::new(0., 0., 20.), Vec3::new(0., y, z), Vec3::X).unwrap();
    let cutter = Surface::Cone(
        scx_surface::Cone::new(
            frame,
            Length::from_mm(9.999),
            -core::f64::consts::FRAC_PI_4,
            Sense::Forward,
        )
        .unwrap(),
    );
    let cut = scx_boolean::split(&stock, &scx_boolean::Tool::Surface(&cutter), cx).unwrap();
    let b = cut.done.body.part(&cut.back, &doc).unwrap().0;
    let (cap, cone, edge) = rim(&b);
    let by = Vec3::new(0.017_452_406_4, 0.999_847_695_2, -0.999_847_695_2 * y / z);
    let forward = direct::move_faces(&b, &[cap, cone], Motion::Translate(by), cx).unwrap();
    no_tool(&forward.changes);
    // Integrate the height removed under the cone out to the
    // cylinder in polar coordinates about the shifted centre.
    assert!((valid(&forward.body, cx) - 6_259.400_853_350_276).abs() < 1e-6);
    let pieces = forward.changes.faces.kept(cone);
    let arcs = forward.changes.edges.kept(edge);
    assert_eq!(pieces.len(), 2);
    assert_eq!(arcs.len(), 2);
    let back = direct::move_faces(&forward.body, &pieces, Motion::Translate(-by), cx).unwrap();
    no_tool(&back.changes);
    let (_, band, circle) = rim(&back.body);
    for piece in pieces {
        assert_eq!(back.changes.faces.kept(piece), [band]);
    }
    for arc in arcs {
        assert_eq!(back.changes.edges.kept(arc), [circle]);
    }
    assert!((valid(&back.body, cx) - valid(&b, cx)).abs() < 1e-6);
}

/// The volume of the stock with its bevel moved sideways by `d`: in polar
/// coordinates about the moved axis the height is `min(17, 26.25 - s)` out
/// to the wall, the wall as far as the bevel leaves it.
fn moved_volume(d: f64) -> f64 {
    use core::f64::consts::PI;
    let n = 4000_u32;
    let mut sum = 0.;
    for i in 0..n {
        let t = 2. * PI * f64::from(i) / f64::from(n);
        let (s, c) = scx_num::fmath::sin_cos(t);
        let y = d * s;
        let out = (100. - y * y).sqrt() - d * c;
        let flat = out.min(9.25);
        // 17 s up to the rim, then (26.25 - s) s to the wall.
        let slant = |x: f64| 13.125 * x * x - x * x * x / 3.;
        sum += 8.5 * flat * flat + slant(out) - slant(flat);
    }
    sum * 2. * PI / f64::from(n)
}

/// Beside the contact an edit gives the right solid or none. The split of a
/// solid is wrong for an overlap between about 1e-8 and 3e-7 mm (row PF8129).
#[test]
fn a_bevel_beside_its_contact_is_right_or_refused() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let (cap, cone, _) = rim(&b);
    for along in [Vec3::X, -Vec3::X, Vec3::Y] {
        for off in [
            -5e-6, -1e-6, -1e-7, 0., 1e-10, 1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5,
        ] {
            let d = 0.75 + off;
            let by = Motion::Translate(along * d);
            for ids in [&[cone][..], &[cap, cone]] {
                match direct::move_faces(&b, ids, by, cx) {
                    Ok(out) => {
                        let v = valid(&out.body, cx);
                        assert!((v - moved_volume(d)).abs() < 1e-6, "{along:?} {off}: {v}");
                    }
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::TopologyChanges { .. },
                    )) => assert!(off > 0., "{along:?} {off} is refused"),
                    Err(e) => panic!("{along:?} {off}: {e:?}"),
                }
            }
        }
    }
}

/// Short of the wall the bevel stays a face of its own while its narrowest
/// width is above one zone, 1e-5 mm: at 45 degrees from a gap of 7.1e-6 mm on.
/// The two seams stand 1.7e-5 mm either side of the point nearest the wall.
#[test]
fn a_bevel_a_hair_from_the_wall_is_moved_as_before() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let turned = |z: f64, a: f64| {
        let (s, c) = scx_num::fmath::sin_cos(a);
        Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::new(c, s, 0.)).unwrap()
    };
    let bar = scx_make::cylinder(&turned(0., 1.7e-6), mm(10.), mm(60.), cx)
        .unwrap()
        .body;
    let cone = scx_make::cone(&turned(-53., -1.7e-6), [mm(79.25), mm(9.25)], mm(70.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&bar, &cone, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let (cap, cone, _) = rim(&b);
    for gap in [8e-6, 1e-5, 1.1e-5] {
        for ids in [&[cone][..], &[cap, cone]] {
            let by = Motion::Translate(Vec3::X * (0.75 - gap));
            let out = direct::move_faces(&b, ids, by, cx).unwrap();
            assert!(out.report.warnings.is_empty(), "{gap}");
            assert_eq!(out.body.faces().count(), 4);
            let v = valid(&out.body, cx);
            assert!((v - moved_volume(0.75 - gap)).abs() < 1e-6, "{gap}: {v}");
        }
    }
}

/// The volume of a bar of radius `r` and height `top` with a bevel of rim
/// `rim`, which grows by `k` per unit down, moved sideways by `d`.
fn bar_volume(r: f64, top: f64, rim: f64, k: f64, d: f64) -> f64 {
    use core::f64::consts::PI;
    let n = 4000_u32;
    let mut sum = 0.;
    for i in 0..n {
        let t = 2. * PI * f64::from(i) / f64::from(n);
        let (s, c) = scx_num::fmath::sin_cos(t);
        let y = d * s;
        let out = (r * r - y * y).sqrt() - d * c;
        let flat = out.min(rim);
        // The bevel stands (x - rim) / k below the cap.
        let cut = |x: f64| (x * x * x / 3. - rim * x * x / 2.) / k;
        sum += 0.5 * top * out * out - (cut(out) - cut(flat));
    }
    sum * 2. * PI / f64::from(n)
}

/// A flat bevel on a bar so short that it all but reaches the far end: on the
/// far side its rim on the wall stands 5e-6 mm above the end, less than one
/// zone. Onto the contact and across it, the edit is right or refused. On a
/// bar 1.5e-5 mm longer the same moves are built.
#[test]
fn a_bevel_that_all_but_reaches_the_far_end_is_right_or_refused() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let (r, rim_r, k) = (0.01, 0.009, 5.);
    for d in [0.001, 0.002] {
        // Where the moved bevel meets the wall on the side it leaves.
        let deep = (r + d - rim_r) / k;
        for (left, must) in [(5e-6, false), (2e-5, true), (0.002, true)] {
            let top = deep + left;
            let bar = scx_make::cylinder(&frame(0., 0., 0.), mm(r), mm(top), cx)
                .unwrap()
                .body;
            let cone = scx_make::cone(
                &frame(0., 0., top - 0.02),
                [mm(rim_r + k * 0.02), mm(rim_r)],
                mm(0.02),
                cx,
            )
            .unwrap()
            .body;
            let b = scx_boolean::boolean(&bar, &cone, scx_boolean::BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            let face = |up: bool| {
                b.faces()
                    .find(|f| match f.surface() {
                        Surface::Plane(p) => up && p.frame().origin().z > 0.5 * top,
                        Surface::Cone(_) => !up,
                        _ => false,
                    })
                    .unwrap()
                    .id()
            };
            let by = Motion::Translate(Vec3::X * d);
            match direct::move_faces(&b, &[face(false), face(true)], by, cx) {
                Ok(out) => {
                    let want = bar_volume(r, top, rim_r, k, d);
                    let v = valid(&out.body, cx);
                    assert!((v - want).abs() < 1e-6 * want, "{d} {top}: {v} {want}");
                }
                Err(e) => assert!(!must, "{d} {top}: {e:?}"),
            }
        }
    }
}

/// Where the plane given for the cap has its origin says nothing of an overlap:
/// a real one is refused by name or built right, and the exact contact is built.
#[test]
fn a_far_origin_of_the_cap_hides_no_overlap() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let (cap, cone, _) = rim(&b);
    let away = Frame::new(Point3::new(1_048_576., 0., 17.), Vec3::Z, Vec3::X).unwrap();
    let plane = Surface::Plane(scx_surface::Plane::new(away));
    for along in [Vec3::X, -Vec3::X, Vec3::Y] {
        for off in [0., 3e-8, 1e-7, 3e-7] {
            let by = Affine::translation(along * (0.75 + off));
            let bevel = b.face(cone).unwrap().surface().transformed(&by).unwrap().0;
            match direct::replace_faces(&b, &[(cap, plane.clone()), (cone, bevel)], cx) {
                Ok(out) => {
                    let v = valid(&out.body, cx);
                    assert!(
                        (v - moved_volume(0.75 + off)).abs() < 1e-6,
                        "{along:?} {off}: {v}"
                    );
                }
                Err(scx_offset::OffsetError::Unsupported(
                    scx_offset::OffsetUnsupported::TopologyChanges { .. },
                )) => assert!(off > 0., "{along:?} {off} is refused"),
                Err(e) => panic!("{along:?} {off}: {e:?}"),
            }
        }
    }
}

fn partly_bevelled_bar(y: f64, cx: &mut Cx<'_>) -> Brep {
    let c = scx_make::cylinder(&Frame::WORLD, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let origin = Frame::new(Point3::new(-9., y - 30., -1.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&origin, [mm(30.), mm(30.), mm(20.)], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&block, &c, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    // The lower arc running past the positive X axis.
    let e = b
        .edges()
        .find(|e| {
            let [a, z] = e.geometry().ends.map(|v| b.vertex(v).unwrap().point());
            a.z.abs() < 1e-6 && z.z.abs() < 1e-6 && a.x.max(z.x) > 0. && a.y.min(z.y) < 0.
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.3))),
        section: Section::Chord,
    };
    scx_blend::blend(&b, &[ask], cx).unwrap().done.body
}

fn bevel_stop(b: &Brep) -> FaceId {
    b.faces().find(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().x>0.05 && p.frame().z().as_vec().y< -0.01)).unwrap().id()
}

// The original stop is radial. At distance t into the stock the
// flat cuts the radial coordinate at 11 - t*x/y. Between that line
// and the smaller circle the missing height is radius minus 10.7.
fn bevel_loss(y: f64, d: f64) -> f64 {
    fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
        let step = (b - a) / 32.;
        (0..=32)
            .map(|i| {
                let w = if i == 0 || i == 32 {
                    1.
                } else if i % 2 == 0 {
                    2.
                } else {
                    4.
                };
                w * f(a + step * f64::from(i))
            })
            .sum::<f64>()
            * step
            / 3.
    }
    let x = (121. - y * y).sqrt();
    integral(0., d, |t| {
        integral((10.7 * 10.7 - t * t).sqrt(), 11. - t * x / y, |s| {
            scx_num::fmath::hypot(s, t) - 10.7
        })
    })
}

#[test]
fn a_bevel_stop_slides_over_the_end_of_a_round_wall() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for y in [10.875, 10.99] {
        let b = partly_bevelled_bar(y, cx);
        let before = valid(&b, cx);
        for d in [0.01, 0.1, 0.2] {
            let out =
                direct::move_faces(&b, &[bevel_stop(&b)], Motion::Offset(mm(-d)), cx).unwrap();
            no_tool(&out.changes);
            assert_eq!(out.body.vertices().count(), b.vertices().count() + 1);
            assert_eq!(out.body.edges().count(), b.edges().count() + 1);
            assert_eq!(
                out.changes.faces.kept(bevel_stop(&b)),
                &[bevel_stop(&out.body)]
            );
            let removed = before - valid(&out.body, cx);
            assert!((removed - bevel_loss(y, d)).abs() < 1e-7);
            let next = direct::move_faces(
                &out.body,
                &[bevel_stop(&out.body)],
                Motion::Offset(mm(-0.05)),
                cx,
            )
            .unwrap();
            let removed = before - valid(&next.body, cx);
            assert!((removed - bevel_loss(y, d + 0.05)).abs() < 1e-7);
            let back = direct::move_faces(
                &next.body,
                &[bevel_stop(&next.body)],
                Motion::Offset(mm(d + 0.05)),
                cx,
            )
            .unwrap();
            no_tool(&back.changes);
            assert_eq!(
                back.changes.faces.kept(bevel_stop(&next.body)),
                &[bevel_stop(&back.body)]
            );
            assert_eq!(back.body.vertices().count(), b.vertices().count());
            assert_eq!(back.body.edges().count(), b.edges().count());
            assert!((valid(&back.body, cx) - before).abs() < 1e-7);
            // The stopped bar in a mirror goes back the same way.
            for normal in [Vec3::Y, Vec3::Z] {
                let mirror = Affine::reflection(Point3::ORIGIN, normal).unwrap();
                let mut draft = next.body.edit();
                draft.transform(&mirror, &doc).unwrap();
                let image = draft.finish(&doc).unwrap().0;
                let stop = bevel_stop(&next.body);
                let back =
                    direct::move_faces(&image, &[stop], Motion::Offset(mm(d + 0.05)), cx).unwrap();
                assert_eq!(back.body.vertices().count(), b.vertices().count());
                assert_eq!(back.body.edges().count(), b.edges().count());
                assert!((valid(&back.body, cx) - before).abs() < 1e-7);
            }
        }
    }
}

/// Every corner of `b`, and its edges as pairs of corners, to a micron.
fn shape(b: &Brep) -> Vec<[[i64; 3]; 2]> {
    #[allow(clippy::cast_possible_truncation)]
    let at = |p: Point3| [p.x, p.y, p.z].map(|c| (c * 1e3).round() as i64);
    let mut out: Vec<_> = b
        .edges()
        .map(|e| {
            let mut ends = [at(e.start().point()), at(e.end().point())];
            ends.sort_unstable();
            ends
        })
        .collect();
    out.sort_unstable();
    out
}

/// A body far off and turned gives the same answers, and the way back is the body before.
/// The bar scaled a hundred times is cut by a tool, whose face is stored facing inward: the way
/// back reads the side of the solid, not the stored normal.
#[test]
fn a_bevel_stop_comes_back_wherever_the_bar_lies() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let y = 10.99;
    let made = partly_bevelled_bar(y, cx);
    let stop = bevel_stop(&made);
    let turn = Affine::rotation(Point3::new(0.3, -2., 5.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    for (map, s) in [
        (Affine::translation(Vec3::new(1e3, -7e2, 4e2)) * turn, 1.),
        (Affine::uniform_scaling(Point3::ORIGIN, 100.).unwrap(), 100.),
    ] {
        let mut d = made.edit();
        d.transform(&map, &doc).unwrap();
        let b = d.finish(&doc).unwrap().0;
        let before = valid(&b, cx);
        let volume = s * s * s;
        let (mut at, mut face, mut gone) = (b.clone(), stop, 0.);
        for d in [0.1, 0.05] {
            let out = direct::move_faces(&at, &[face], Motion::Offset(mm(-d * s)), cx).unwrap();
            gone += d;
            let lost = (before - valid(&out.body, cx)) / volume;
            assert!((lost - bevel_loss(y, gone)).abs() < 1e-7, "{lost}");
            assert_eq!(out.changes.faces.kept(face).len(), 1);
            face = out.changes.faces.kept(face)[0];
            at = out.body;
        }
        let back = direct::move_faces(&at, &[face], Motion::Offset(mm(gone * s)), cx).unwrap();
        no_tool(&back.changes);
        assert_eq!(shape(&back.body), shape(&b));
        assert!((valid(&back.body, cx) - before).abs() < 1e-7 * volume);
    }
}

/// The rule reads a cylinder, a cone and a plane: the same bar on spline faces is refused by
/// name.
#[test]
fn a_bevel_stop_on_spline_faces_is_refused() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = partly_bevelled_bar(10.875, cx);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let err =
        direct::move_faces(&twin, &[bevel_stop(&b)], Motion::Offset(mm(-0.1)), cx).unwrap_err();
    assert!(format!("{err:?}").contains("GapDoesNotClose"), "{err:?}");
}

fn countersink(cx: &mut Cx<'_>) -> Brep {
    let b = bore(&cube(cx), 0., cx);
    let e = b
        .edges()
        .find(|e| e.start().id() == e.end().id() && e.start().point().z > 9.)
        .unwrap();
    scx_blend::blend(
        &b,
        &[BlendAsk {
            edges: vec![e.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
}

#[test]
fn sideways_countersink() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = countersink(cx);
    let (lid, cone, arc) = rim(&b);
    let v = valid(&b, cx);
    let lip = |b: &Brep, id| {
        b.face(id)
            .unwrap()
            .uses()
            .filter(|u| u.edge().fins().any(|f| f.face == wall(b)))
            .map(|u| u.edge().id())
            .collect::<Vec<_>>()
    };
    let old = lip(&b, cone);
    assert_eq!(old.len(), 1);
    // Integrate about the displaced axis. In each direction let
    // t = sqrt(9 - d² sin² a) - d cos a be the radius of the bore.
    // The part removed outside the bore per radian is
    // max(3.5 - t, 0)² (3.5 + 2t) / 6 for this 45 degree cone.
    for (x, volume) in [
        (0.49, 7_430.896_674_323),
        (0.5, 7_430.850_180_998),
        (0.6, 7_430.344_097_216),
    ] {
        for d in [x, -x] {
            let ids = if d > 0. { vec![cone, lid] } else { vec![cone] };
            let made = direct::move_faces(&b, &ids, Motion::Translate(Vec3::X * d), cx).unwrap();
            let (top, cut, edge) = rim(&made.body);
            assert!((valid(&made.body, cx) - volume).abs() < 1e-6);
            assert_eq!(made.changes.faces.kept(lid), [top]);
            assert_eq!(made.changes.faces.kept(cone), [cut]);
            assert_eq!(made.changes.edges.kept(arc), [edge]);
            let current = lip(&made.body, cut);
            let kept = made.changes.edges.kept(old[0]);
            assert!(
                !current.is_empty()
                    && current.len() == kept.len()
                    && current.iter().all(|e| kept.contains(e))
            );
            let e = made.body.edge(edge).unwrap();
            assert_eq!(e.start().id() == e.end().id(), x <= 0.5);
            let vertex = e.start().id();
            let shared = current.iter().any(|&id| {
                let lip = made.body.edge(id).unwrap();
                lip.start().id() == vertex || lip.end().id() == vertex
            });
            assert_eq!(shared, x >= 0.5);
            no_tool(&made.changes);
            let back = direct::move_faces(
                &made.body,
                &[top, cut],
                Motion::Translate(Vec3::X * (-d)),
                cx,
            )
            .unwrap();
            no_tool(&back.changes);
            let (_, again, upper) = rim(&back.body);
            assert!((valid(&back.body, cx) - v).abs() < 1e-6);
            assert_eq!(back.changes.edges.kept(edge), [upper]);
            let lower = lip(&back.body, again);
            assert_eq!(lower.len(), 1);
            for id in current {
                assert_eq!(back.changes.edges.kept(id), lower);
            }
        }
    }
}

/// The wall's seam lies in turn on the contact, across it and beside it, so
/// at the contact it is the bore's seam that starts there, the bevel's, or
/// neither; far from the origin the contact is met as at home. The pinched
/// bevel fills whichever of its two rims is read first,
/// and beside a step, which the bevel's cone would cut, the move is refused.
#[test]
fn a_pinched_countersink_fills_and_none_is_moved_into_a_step() {
    use scx_boolean::BooleanOp::{Subtract, Union};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = |o: Vec3, z: f64, up: f64, deg: f64| {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        Frame::new(
            Point3::new(0., 0., z) + o,
            Vec3::Z * up,
            Vec3::new(c, s, 0.),
        )
        .unwrap()
    };
    // 20 by 20 by 20 less a bore of 3.
    let whole = 8_000. - core::f64::consts::PI * 180.;
    let far = Vec3::new(812.3, -4431.7, 2207.1);
    for (o, seams, step) in [
        (Vec3::ZERO, [0., 200.], false),
        (Vec3::ZERO, [200., 0.], false),
        (Vec3::ZERO, [0., 0.], false),
        (Vec3::ZERO, [90., 200.], false),
        (far, [37., 200.], false),
        (Vec3::ZERO, [0., 0.], true),
    ] {
        let plate = Frame::new(Point3::new(-10., -10., -10.) + o, Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&plate, [mm(20.); 3], cx).unwrap().body;
        let hole = scx_make::cylinder(&at(o, -20., 1., seams[0]), mm(3.), mm(40.), cx)
            .unwrap()
            .body;
        let mut b = scx_boolean::boolean(&plate, &hole, Subtract, cx)
            .unwrap()
            .body;
        if step {
            let up = scx_make::block(&frame(6., -10., 10.), [mm(4.), mm(20.), mm(6.)], cx)
                .unwrap()
                .body;
            b = scx_boolean::boolean(&b, &up, Union, cx).unwrap().body;
        }
        let sink = scx_make::cone(&at(o, 10., -1., seams[1]), [mm(3.5), mm(2.5)], mm(1.), cx)
            .unwrap()
            .body;
        let b = scx_boolean::boolean(&b, &sink, Subtract, cx).unwrap().body;
        let cone = rim(&b).1;
        let made = direct::move_faces(&b, &[cone], Motion::Translate(Vec3::X * 0.5), cx);
        if step {
            let err = format!("{:?}", made.unwrap_err());
            assert!(err.contains("TopologyChanges"), "{err}");
            continue;
        }
        let made = made.unwrap_or_else(|e| panic!("{seams:?}: {e:?}")).body;
        // By slices: the bevel's circle less the bore's, over its depth.
        assert!((valid(&made, cx) - 7_430.850_180_998).abs() < 1e-6);
        let filled = scx_local::delete_faces(&made, &[rim(&made).1], cx)
            .unwrap_or_else(|e| panic!("{seams:?}: {e:?}"));
        assert!((valid(&filled.body, cx) - whole).abs() < 1e-6);
    }
}

/// The mouth stands 1e-5 short of the bore. The last step, at 263 degrees to
/// the seam, brings the rim onto it but for the last digit stored. The exact
/// contact is the answer. Before, the input's body came back as made.
#[test]
#[ignore = "PF10529: the split of a solid meets a tangency missed by one rounding, Defect(Trace)"]
fn the_last_step_onto_the_bore_is_made() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = bore(&cube(cx), 0., cx);
    let e = b
        .edges()
        .find(|e| e.start().id() == e.end().id() && e.start().point().z > 9.)
        .unwrap();
    let ask = BlendAsk {
        edges: vec![e.id()],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.5))),
        section: Section::Chord,
    };
    let b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
    let u = Vec3::new(-0.121_869_343_405_147_17, -0.992_546_151_641_322_1, 0.);
    let by = |b: &Brep, d: f64, cx: &mut Cx<'_>| {
        direct::move_faces(b, &[rim(b).1], Motion::Translate(u * d), cx)
            .unwrap()
            .body
    };
    let (near, end) = (0.5 - 1e-5, 0.5);
    let short = by(&b, near, cx);
    // What the bevel takes outside the bore, by the angle about its axis.
    assert!((valid(&short, cx) - 7_430.850_227_957).abs() < 1e-7);
    let met = by(&short, end - near, cx);
    assert!((valid(&met, cx) - 7_430.850_180_998).abs() < 1e-7);
}

#[test]
fn resize_countersink() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let base = countersink(cx);
    // In the integral above the bore radius becomes 3k, the
    // displacement 0.6k and the mouth radius 3.5k + 10(1-k).
    // For z = 10 - 0.02y, divide that mouth radius by
    // 1 + 0.02 sin(a) and multiply the integrand by the same factor.
    // Only the two walls scale. Both cap planes stay put.
    // With the axis at -0.6k on X and that leaning plane, the
    // last contact occurs at 10 / (6.5 + max_a (sqrt(9.36 +
    // 3.6 cos a) + 0.06 sin a)). The maximum is at a ≈ 0.11931206.
    let square = 10. / 10.1;
    let tilted = 0.989_747_661_985_261_3;
    for (k, volume, lean, reverse) in [
        (0.995, 7_435.505_967_027, false, false),
        (square, 7_440.500_529_679, false, true),
        (0.98, 7_450.572_497_474, false, false),
        (0.985, 7_445.594_233_550, true, false),
        (tilted, 7_440.827_467_443, true, true),
        (tilted + 1e-5, 7_440.817_357_016, true, false),
    ] {
        let contact = if lean { tilted } else { square };
        let (cap, _, _) = rim(&base);
        let b = if lean {
            let Surface::Plane(old) = base.face(cap).unwrap().surface() else {
                panic!()
            };
            let m = Vec3::new(0., 0.02, 1.) * old.frame().z().as_vec().z.signum();
            let frame = Frame::new(Point3::new(0., 0., 10.), m, Vec3::X).unwrap();
            let plane = Surface::Plane(scx_surface::Plane::new(frame));
            direct::replace_faces(&base, &[(cap, plane)], cx)
                .unwrap()
                .body
        } else {
            base.clone()
        };
        let (_, cone, _) = rim(&b);
        let b = direct::move_faces(
            &b,
            &[cone],
            Motion::Translate(Vec3::X * if lean { -0.6 } else { 0.6 }),
            cx,
        )
        .unwrap()
        .body;
        let (cap, band, edge) = rim(&b);
        let v = valid(&b, cx);
        let mut ids = [wall(&b), band];
        if reverse {
            ids.reverse();
        }
        let mut g = b.clone();
        let mut rim_id = edge;
        let mut lid = cap;
        for (scale, want) in [(k, volume), (1. / k, v)] {
            let m = Affine::uniform_scaling(Point3::ORIGIN, scale).unwrap();
            let ask = ids.map(|id| (id, g.face(id).unwrap().surface().transformed(&m).unwrap().0));
            let made = direct::replace_faces(&g, &ask, cx).unwrap();
            no_tool(&made.changes);
            let next = &made.body;
            assert!((valid(next, cx) - want).abs() < 1e-6);
            let (top, cut, lip) = rim(next);
            let e = next.edge(lip).unwrap();
            assert_eq!(e.start().id() == e.end().id(), scale <= contact);
            let vertex = e.start().id();
            let bore = wall(next);
            let shared = next.face(cut).unwrap().uses().any(|u| {
                let rail = u.edge();
                rail.fins().any(|f| f.face == bore)
                    && (rail.start().id() == vertex || rail.end().id() == vertex)
            });
            assert_eq!(shared, scale >= contact);
            assert_eq!(made.changes.edges.kept(rim_id), [lip]);
            assert_eq!(made.changes.faces.kept(lid), [top]);
            assert_eq!(
                next.face(top).unwrap().surface(),
                b.face(cap).unwrap().surface()
            );
            ids = ids.map(|id| {
                let [kept] = made.changes.faces.kept(id)[..] else {
                    panic!()
                };
                kept
            });
            assert!(ids.contains(&cut) && ids.contains(&wall(next)));
            g = made.body;
            rim_id = lip;
            lid = top;
        }
    }
}

/// An open mouth lies over the bore's seam. The bore shrinks to 2.95 while the
/// cone turns about it, and the seam comes under the cone. At 30 degrees each
/// corner of the mouth is still nearest its own old place, from 45 on not.
/// The turn changes no volume: a cube of 20 less the bore and, by the angle
/// about its axis, what the cone of 3.5 at the cap takes outside it.
#[test]
fn a_mouth_turned_off_the_bores_seam_is_made() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let base = countersink(cx);
    let id = wall(&base);
    let Surface::Cylinder(w) = base.face(id).unwrap().surface() else {
        panic!()
    };
    let x = w.frame().x().as_vec();
    let y = Vec3::Z.cross(x);
    let slim = scx_surface::Cylinder::new(*w.frame(), mm(2.95), w.sense()).unwrap();
    let cone = rim(&base).1;
    let b = direct::move_faces(&base, &[cone], Motion::Translate(x * -0.6), cx)
        .unwrap()
        .body;
    let (id, cone) = (wall(&b), rim(&b).1);
    for turn in [30_f64, -30., 45., -45., 90.] {
        let (s, c) = scx_num::fmath::sin_cos(turn.to_radians());
        let by = Affine::translation((x * (1. - c) - y * s) * 0.6);
        let to = b.face(cone).unwrap().surface().transformed(&by).unwrap().0;
        let ask = [(id, Surface::Cylinder(slim)), (cone, to)];
        let made = direct::replace_faces(&b, &ask, cx).unwrap().body;
        assert!(
            (valid(&made, cx) - 7_448.565_992_142).abs() < 1e-6,
            "{turn}"
        );
        assert_eq!((made.faces().len(), made.edges().len()), (8, 18), "{turn}");
    }
}
