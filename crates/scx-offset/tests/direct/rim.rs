// Written for solidcorex. Apache-2.0.
//! Plane offsets through full circular chamfers.
use super::*;

fn stock(cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    let stock = scx_make::cylinder(&frame(0., 0., 0.), mm(10.), mm(17.), cx)
        .unwrap()
        .body;
    let edges = stock
        .edges()
        .filter(|e| e.start().id() == e.end().id())
        .map(scx_brep::Edge::id)
        .collect();
    let b = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges,
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.2))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let ids = [0., 17.].map(|z| {
        b.faces()
            .find(
                |f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-8),
            )
            .unwrap()
            .id()
    });
    (b, ids)
}

fn volume(h: f64, lands: [f64; 2]) -> f64 {
    let loss = lands
        .into_iter()
        .map(|w| 10. * w * w - w * w * w / 3.)
        .sum::<f64>();
    core::f64::consts::PI * (100. * h - loss)
}

// At distance d between the axes the final contact of a 45-degree
// land of width w is at depth w + d, not w. Until then, integrate
// the overlap of the cylindrical and conical disks in each section.
#[test]
fn two_partial_lands_end_at_their_last_generators() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ends) = stock(cx);
    let by = Motion::Translate(Vec3::new(0.18, 0.24, 0.));
    let off = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    let caps = ends.map(|id| off.changes.faces.kept(id)[0]);
    let b = off.body;
    for (depth, expected) in [
        (0.499, 5027.176563390297),
        (0.5, 5026.548245743669),
        (0.501, 5025.919927212951),
    ] {
        let mut ids = caps;
        for _ in 0..2 {
            ids.reverse();
            let result = direct::move_faces(&b, &ids, Motion::Offset(mm(-depth)), cx).unwrap();
            let gone = depth >= 0.5;
            assert_eq!(result.body.faces().len(), if gone { 3 } else { 5 });
            assert!((valid(&result.body, cx) - expected).abs() < 1e-7);
            no_tool(&result.changes);
            for f in b.faces() {
                let lost = gone && matches!(f.surface(), Surface::Cone(_));
                assert_eq!(result.changes.faces.kept(f.id()).is_empty(), lost);
            }
            assert_eq!(result.report.warnings.len(), if gone { 2 } else { 0 });
            for w in &result.report.warnings {
                let WarningKind::FaceUsedUp {
                    after: Some(after), ..
                } = w.kind
                else {
                    panic!("{w:?}");
                };
                assert!((after.mm() - 0.5).abs() < 1e-8);
            }
        }
    }
}

#[test]
fn moving_one_end_off_a_partial_land_keeps_the_opposite_trim() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ends) = stock(cx);
    let by = Motion::Translate(Vec3::new(0.18, 0.24, 0.));
    let off = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    let [lo, hi] = ends.map(|id| off.changes.faces.kept(id)[0]);
    let b = off.body;
    let before = valid(&b, cx);
    for (cap, other, dz) in [(lo, hi, 0.5), (hi, lo, -0.7)] {
        let mut full = PlainCx::new();
        let motion = Motion::Translate(Vec3::Z * dz);
        let cut = direct::move_faces(&b, &[cap], motion, &mut full.cx(&doc)).unwrap();
        assert_eq!(cut.report.work, full.charged());
        no_tool(&cut.changes);
        for id in [cap, wall(&b), other] {
            assert_eq!(cut.changes.faces.kept(id), [id]);
        }
        for edge in b.edges().filter(|e| {
            e.ends().iter().all(|&v| {
                let z = b.vertex(v).unwrap().point().z;
                if cap == lo { z > 16. } else { z < 1. }
            })
        }) {
            assert_eq!(
                edge.geometry(),
                cut.body.edge(edge.id()).unwrap().geometry()
            );
        }
        let area = 100. * core::f64::consts::PI;
        let want = (before + area * 17.) / 2. - dz.abs() * area;
        assert_eq!(cut.body.faces().len(), 4);
        assert!((valid(&cut.body, cx) - want).abs() < 1e-7);
        let mut short = PlainCx::with_budget(cut.report.work - 1);
        assert!(direct::move_faces(&b, &[cap], motion, &mut short.cx(&doc)).is_err());
        let again = direct::move_faces(&cut.body, &[other], Motion::Offset(mm(-0.6)), cx).unwrap();
        assert_eq!(again.body.faces().len(), 3);
        assert!((valid(&again.body, cx) - area * (16.4 - dz.abs())).abs() < 1e-7);
    }
}

// Each horizontal slice is the overlap of disks of radii 10 and
// min(9.8 + z, 9.8 + 17 - z), centres separated by the lateral travel.
// The reference volumes integrate that lens area over the cap interval.
#[test]
fn an_eccentric_wall_leaves_only_part_of_each_bevel() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, [bottom, top]) = stock(cx);
    let side = wall(&b);
    let by = Vec3::new(0.18, 0.24, -0.05);
    for picks in [[side, bottom], [bottom, side]] {
        let prepared = direct::prepare(&b, &picks, cx).unwrap();
        let mut full = PlainCx::new();
        let moved = prepared
            .apply(Motion::Translate(by), &mut full.cx(&doc))
            .unwrap();
        assert_eq!(moved.report.work, full.charged());
        no_tool(&moved.changes);
        assert_eq!(moved.body.faces().len(), 5);
        let [c, lo, hi] = [side, bottom, top].map(|id| {
            let kept = moved.changes.faces.kept(id);
            assert_eq!(kept.len(), 1);
            kept[0]
        });
        for f in [lo, hi] {
            let cap = moved.body.face(f).unwrap();
            assert!(cap.uses().any(|u| u.edge().fins().any(|fin| fin.face == c)));
            assert!(cap.uses().any(|u| u.edge().fins().any(|fin| {
                matches!(
                    moved.body.face(fin.face).unwrap().surface(),
                    Surface::Cone(_)
                )
            })));
        }
        assert!((valid(&moved.body, cx) - 5350.444029475856).abs() < 1e-7);
        let back = direct::move_faces(&moved.body, &[lo, c], Motion::Translate(-by), cx).unwrap();
        assert_eq!(back.body.edges().len(), b.edges().len());
        assert!((valid(&back.body, cx) - volume(17., [0.2; 2])).abs() < 1e-7);
    }
}

#[test]
fn both_bevels_touch_at_a_single_generator_before_the_wall_cuts_the_caps() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, _) = stock(cx);
    let side = wall(&b);
    let motion = Motion::Translate(Vec3::new(0.12, 0.16, 0.));
    let out = direct::move_faces(&b, &[side], motion, cx).unwrap();
    no_tool(&out.changes);
    assert!((valid(&out.body, cx) - 5336.954386496133).abs() < 1e-7);
    assert_eq!(out.body.faces().len(), 5);
    let mut short = PlainCx::with_budget(out.report.work - 1);
    assert!(direct::move_faces(&b, &[side], motion, &mut short.cx(&doc)).is_err());
}

#[test]
fn a_cap_can_land_on_or_pass_the_parallel_and_move_again() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    for depth in [0.19_f64, 0.2, 0.21, 0.5] {
        let moved = direct::move_faces(&b, &[ids[0]], Motion::Offset(mm(-depth)), cx).unwrap();
        let w = (0.2 - depth).max(0.);
        assert_eq!(moved.body.faces().len(), if w > 0. { 5 } else { 4 });
        assert!((valid(&moved.body, cx) - volume(17. - depth, [w, 0.2])).abs() < 1e-7);
        assert_eq!(moved.changes.faces.kept(ids[0]), [ids[0]]);
        assert_eq!(
            moved.body.face(ids[1]).unwrap().surface(),
            b.face(ids[1]).unwrap().surface()
        );
        no_tool(&moved.changes);
        // the land is used up after its own 0.2, on the rim the cap has now (row PF7500)
        if w > 0. {
            assert_eq!(moved.report.warnings, []);
        } else {
            let [w] = &moved.report.warnings[..] else {
                panic!("{depth}: {:?}", moved.report.warnings)
            };
            let WarningKind::FaceUsedUp {
                at,
                after: Some(after),
                clear: None,
                others: 0,
            } = w.kind
            else {
                panic!("{depth}: {w:?}")
            };
            let [x, y, z] = at.map(Mm::mm);
            assert!((after.mm() - 0.2).abs() < 1e-8 && (z - depth).abs() < 1e-8);
            assert!((x * x + y * y - 100.).abs() < 1e-8, "{depth}: {at:?}");
        }
        let next = direct::move_faces(
            &moved.body,
            &[ids[0]],
            Motion::Translate(Vec3::Z * 0.25),
            cx,
        )
        .unwrap();
        assert!((valid(&next.body, cx) - volume(16.75 - depth, [0., 0.2])).abs() < 1e-7);
    }
}

#[test]
fn two_caps_lose_only_the_lands_they_pass_in_either_order() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    for top in [0.15_f64, 0.2, 0.5] {
        let mut with = [
            (ids[0], Vec3::new(0.25, 0., 0.5)),
            (ids[1], Vec3::new(0., 0.75, -top)),
        ]
        .map(|(id, v)| {
            (
                id,
                b.face(id)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(v))
                    .unwrap()
                    .0,
            )
        });
        for _ in 0..2 {
            with.reverse();
            let made = direct::replace_faces(&b, &with, cx).unwrap();
            let w = (0.2 - top).max(0.);
            assert!((valid(&made.body, cx) - volume(16.5 - top, [0., w])).abs() < 1e-7);
            assert_eq!(made.body.faces().len(), if w > 0. { 4 } else { 3 });
            for (id, target) in &with {
                assert_eq!(made.changes.faces.kept(*id), [*id]);
                assert_eq!(made.body.face(*id).unwrap().surface(), target);
            }
            for face in b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            {
                let upper = face
                    .uses()
                    .any(|u| u.edge().fins().any(|v| v.face == ids[1]));
                assert_eq!(
                    made.changes.faces.kept(face.id()).is_empty(),
                    !upper || w == 0.
                );
            }
            no_tool(&made.changes);
        }
    }
    assert!(
        direct::move_faces(
            &b,
            &ids,
            Motion::Offset(mm(-0.5)),
            &mut PlainCx::with_budget(1).cx(&doc)
        )
        .is_err()
    );
}

#[test]
fn a_rotated_distant_pair_closes_at_the_same_offset() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    let mut draft = b.edit();
    draft
        .transform(
            &Affine::rotation(Point3::ORIGIN, Vec3::Y, 1.07).unwrap(),
            &doc,
        )
        .unwrap();
    draft
        .transform(
            &Affine::translation(Vec3::new(630000., -220500., 693000.)),
            &doc,
        )
        .unwrap();
    let far = draft.finish(&doc).unwrap().0;
    for depth in [0.1999_f64, 0.2, 0.2001] {
        let made = direct::move_faces(&far, &ids, Motion::Offset(mm(-depth)), cx).unwrap();
        let w = (0.2 - depth).max(0.);
        assert_eq!(made.body.faces().len(), if w > 0. { 5 } else { 3 });
        assert!((valid(&made.body, cx) - volume(17. - 2. * depth, [w; 2])).abs() < 1e-6);
        no_tool(&made.changes);
    }
}

#[test]
fn countersinks_on_one_lid_end_at_their_own_parallels() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut b = scx_make::block(&frame(-10., -10., 0.), [mm(20.), mm(20.), mm(12.)], cx)
        .unwrap()
        .body;
    for (x, width) in [(-4., 0.5), (4., 1.)] {
        let bit = scx_make::cylinder(&frame(x, 0., -1.), mm(2.), mm(14.), cx)
            .unwrap()
            .body;
        b = scx_boolean::boolean(&b, &bit, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let edge = b
            .edges()
            .find(|e| {
                let p = e.start().point();
                e.start().id() == e.end().id() && (p.z - 12.).abs() < 1e-8 && (p.x - x).abs() < 3.
            })
            .unwrap()
            .id();
        b = scx_blend::blend(
            &b,
            &[BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body;
    }
    let lid = b
        .faces()
        .find(|f| {
            matches!(
                f.surface(), Surface::Plane(p)
                    if (p.frame().origin().z - 12.).abs() < 1e-8
                        && p.frame().z().as_vec().z.abs() > 0.99
            )
        })
        .unwrap()
        .id();
    for d in [0.5_f64, 0.75, 1., 1.25] {
        let moved = direct::move_faces(&b, &[lid], Motion::Offset(mm(-d)), cx).unwrap();
        let w = (1. - d).max(0.);
        let pi = core::f64::consts::PI;
        let want = (400. - 8. * pi) * (12. - d) - pi * w * w * (2. + w / 3.);
        assert!((valid(&moved.body, cx) - want).abs() < 1e-7);
        assert_eq!(moved.body.faces().len(), if w > 0. { 9 } else { 8 });
        assert_eq!(moved.body.face(lid).unwrap().loops().len(), 3);
        no_tool(&moved.changes);
    }
}

/// The profile `(radius, height)` turned about the z axis.
fn turned(profile: &[[f64; 2]], cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    turned_in(&f, profile, cx)
}

/// The profile turned about the y axis of `f`, its radii along x.
fn turned_in(f: &Frame, profile: &[[f64; 2]], cx: &mut Cx<'_>) -> Brep {
    use scx_num::vector2d::Point2;
    let points = profile.iter().map(|&[r, z]| Point2::new(r, z));
    let sides = points
        .clone()
        .zip(points.cycle().skip(1))
        .map(|(p, q)| scx_planar::Segment::line(p, q))
        .collect();
    let region = scx_planar::Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    scx_make::revolve(&region, f, scx_make::Turn::Full, cx)
        .unwrap()
        .body
}

/// A frustum's volume.
fn frustum(a: f64, b: f64, h: f64) -> f64 {
    core::f64::consts::PI * h * (a * a + a * b + b * b) / 3.
}

/// The outer wall tapers from 12 to 10 over the whole height, so the lid never passes it. The
/// countersink at the lid's hole still goes, for a move as for an offset.
#[test]
fn a_taper_the_lid_does_not_pass_is_no_obstacle() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = turned(
        &[[3., 0.], [12., 0.], [10., 17.], [3.5, 17.], [3., 16.5]],
        cx,
    );
    let lid = b
        .faces()
        .find(
            |f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 17.).abs() < 1e-8),
        )
        .unwrap()
        .id();
    for d in [0.25_f64, 0.5, 0.625, 3.] {
        let h = 17. - d;
        let left = (0.5 - d).max(0.);
        let hole = core::f64::consts::PI * 9. * (h - left) + frustum(3., 3. + left, left);
        let want = frustum(12., 12. - 2. * h / 17., h) - hole;
        let moved = direct::move_faces(&b, &[lid], Motion::Offset(mm(-d)), cx).unwrap();
        assert!((valid(&moved.body, cx) - want).abs() < 1e-7, "{d}");
        assert_eq!(moved.body.faces().len(), if left > 0. { 5 } else { 4 });
        no_tool(&moved.changes);
        // An offset of exactly the band's height is refused.
        if d != 0.5 {
            let ask = [(lid, mm(-d))];
            let by = scx_offset::offset_faces(&b, &ask, scx_offset::Join::Extend, cx).unwrap();
            assert!((valid(&by.body, cx) - want).abs() < 1e-7, "{d}");
        }
    }
}

/// A picked chamfer goes with the cap, and one whose cylinder is replaced by a wider one is
/// judged against the new cylinder: neither is healed away.
#[test]
fn a_band_moved_with_the_cap_or_its_wall_stays() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, [_, cap]) = stock(cx);
    let beside = |face: FaceId, cone: bool| {
        b.faces()
            .find(|f| {
                (if cone {
                    matches!(f.surface(), Surface::Cone(_))
                } else {
                    matches!(f.surface(), Surface::Cylinder(_))
                }) && f.uses().any(|u| u.edge().fins().any(|v| v.face == face))
            })
            .unwrap()
            .id()
    };
    let land = beside(cap, true);
    let wall = beside(land, false);
    let made = direct::move_faces(&b, &[cap, land], Motion::Translate(-Vec3::Z * 0.5), cx).unwrap();
    assert!((valid(&made.body, cx) - volume(16.5, [0.2, 0.2])).abs() < 1e-7);
    assert_eq!(made.changes.faces.kept(land), [land]);

    // The cone runs on to radius 10.1 at 16.7, below the new cap at 16.75.
    let shift = Affine::translation(-Vec3::Z * 0.25);
    let lid = b
        .face(cap)
        .unwrap()
        .surface()
        .transformed(&shift)
        .unwrap()
        .0;
    let Surface::Cylinder(c) = b.face(wall).unwrap().surface() else {
        unreachable!()
    };
    let wide = scx_surface::Cylinder::new(*c.frame(), mm(10.1), c.sense()).unwrap();
    let with = [(cap, lid), (wall, Surface::Cylinder(wide))];
    let made = direct::replace_faces(&b, &with, cx).unwrap();
    let want = frustum(9.8, 10.1, 0.3)
        + core::f64::consts::PI * 10.1 * 10.1 * (16.7 - 0.3)
        + frustum(10.1, 10.05, 0.05);
    assert!((valid(&made.body, cx) - want).abs() < 1e-7);
    assert_eq!(made.changes.faces.kept(land), [land]);
}

/// A shaft of radius 10 from -10 to 0, and on it a land `r = 10 - 32 z` up to the cap of radius
/// 6 at 1/8. The planes are `z = at - 2^-47 x`, each written through an origin on the axis and
/// through one `2^28` out: the same plane. How far the cap has travelled is read over
/// the circle the land ends on, so it cannot depend on that origin. A plane that stops short
/// of any of the circle by more than rounding leaves the land.
#[test]
fn a_replacement_plane_is_the_same_through_any_of_its_points() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = turned(
        &[[0., -10.], [10., -10.], [10., 0.], [6., 0.125], [0., 0.125]],
        cx,
    );
    let cap = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 0.125))
        .unwrap()
        .id();
    let (lean, far) = (scx_num::fmath::powi(2., -47), scx_num::fmath::powi(2., 28));
    let zone = b.resolution().zone().mm();
    // Faces and volume, or a refusal.
    let disc = |at: f64| 100. * core::f64::consts::PI * (10. + at);
    let short = far * lean;
    let cut = 10. - 32. * short;
    let cases = [
        // Short of the circle by 2^-19: 6e-5 of radius, and the land stays.
        (short, Some((4, disc(0.) + frustum(10., cut, short)))),
        // Across the circle by 7e-14 either way: the shaft cut there.
        (0., Some((3, disc(0.)))),
        // Touches the circle at its highest point, and well past it.
        (-10. * lean, Some((3, disc(0.)))),
        (-0.25, Some((3, disc(-0.25)))),
        // The far rim: just clear of it, and nearer than the resolution.
        (-10. + 1.1 * zone, Some((3, disc(-10. + 1.1 * zone)))),
        (-10. + 0.9 * zone, None),
    ];
    for (at, want) in cases {
        for (x, z) in [(0., at), (far, at - short)] {
            let to = Frame::new(Point3::new(x, 0., z), Vec3::new(lean, 0., 1.), Vec3::Y).unwrap();
            let asked = Surface::Plane(scx_surface::Plane::new(to));
            let made = direct::replace_faces(&b, &[(cap, asked.clone())], cx);
            let Some((faces, volume)) = want else {
                assert!(made.is_err(), "{at:e} from {x}");
                continue;
            };
            let made = made.unwrap();
            assert_eq!(made.body.faces().len(), faces, "{at:e} from {x}");
            assert!(
                (valid(&made.body, cx) - volume).abs() < 1e-6,
                "{at:e} from {x}"
            );
            let kept = made.changes.faces.kept(cap);
            assert_eq!(kept.len(), 1, "{at:e} from {x}");
            assert_eq!(made.body.face(kept[0]).unwrap().surface(), &asked);
            no_tool(&made.changes);
        }
    }
}

/// A shaft along `(2, 1, 2) / 3` with a land of slope 32768 up to a cap at the origin, moved by
/// a long oblique translation whose products along the axis cancel. In the first the sum comes
/// out past the land's far circle by `2^-31`, though the cap stops short of it by `3 x 2^-31`,
/// which is 4.6e-5 of radius. The second goes a quarter further. The same plane given as a
/// replacement is answered alike.
#[test]
fn an_oblique_translation_passes_only_what_it_surely_passes() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let h = two(-12) - two(-31);
    let axis = Vec3::new(2., 1., 2.) / 3.;
    let side = Vec3::new(1., 0., -1.);
    let f = Frame::new(Point3::ORIGIN, side.cross(axis), side).unwrap();
    let b = turned_in(
        &f,
        &[
            [0., -h - 10.],
            [10., -h - 10.],
            [10., -h],
            [10. - 32768. * h, 0.],
            [0., 0.],
        ],
        cx,
    );
    let cap = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin() == Point3::ORIGIN))
        .unwrap();
    let short = Vec3::new(-two(26), 3. * two(-29), two(26) - 3. * two(-13));
    let Surface::Plane(plane) = cap.surface() else {
        unreachable!()
    };
    let n = plane.frame().z().as_vec();
    let n = if n.dot(axis) < 0. { -n } else { n };
    assert_eq!(n.x.to_bits(), n.z.to_bits());
    // The rounded sum is past the circle, the sum itself is not.
    let travel = n.x * (short.x + short.z) + n.y * short.y;
    assert!(short.dot(n) < -h && travel > -h);
    for (extra, gone) in [(0., false), (0.375, true)] {
        let v = short - Vec3::Z * extra;
        let to = cap
            .surface()
            .transformed(&Affine::translation(v))
            .unwrap()
            .0;
        for made in [
            direct::move_faces(&b, &[cap.id()], Motion::Translate(v), cx),
            direct::replace_faces(&b, &[(cap.id(), to)], cx),
        ] {
            if !gone {
                // As without the rule: what is left of the land is under the resolution.
                assert!(made.is_err(), "{extra}");
                continue;
            }
            let made = made.unwrap();
            assert_eq!(made.body.faces().len(), 3);
            let want = 100. * core::f64::consts::PI * (travel - 0.25 + h + 10.);
            assert!((valid(&made.body, cx) - want).abs() < 1e-5);
            no_tool(&made.changes);
        }
    }
}

/// The same land standing on the z axis and `2^17` beside it. The cap stops `2^-30` short of the
/// land's far circle, which leaves it `2^-15` wide, over three times the resolution: it has not
/// been passed, and stays as a fourth face, wherever the shaft stands.
#[test]
fn a_steep_land_is_passed_or_not_wherever_the_shaft_stands() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let h = two(-12) - two(-31);
    for x in [0., two(17)] {
        let f = Frame::new(Point3::new(x, 0., 0.), -Vec3::Y, Vec3::X).unwrap();
        let b = turned_in(
            &f,
            &[
                [0., -h - 10.],
                [10., -h - 10.],
                [10., -h],
                [10. - 32768. * h, 0.],
                [0., 0.],
            ],
            cx,
        );
        let cap = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 0.))
            .unwrap();
        for (by, gone) in [(-h + two(-30), false), (-h - 0.25, true)] {
            let v = Vec3::Z * by;
            let to = cap
                .surface()
                .transformed(&Affine::translation(v))
                .unwrap()
                .0;
            for made in [
                direct::move_faces(&b, &[cap.id()], Motion::Translate(v), cx),
                direct::move_faces(&b, &[cap.id()], Motion::Offset(mm(by)), cx),
                direct::replace_faces(&b, &[(cap.id(), to)], cx),
            ] {
                let made = made.unwrap();
                let top = by + h;
                // The far circle of the land, and the rim of the cap when it stops above that.
                let (mut rings, want) = if gone {
                    (vec![10.], 100. * core::f64::consts::PI * (10. + top))
                } else {
                    let r = 10. - 32768. * top;
                    (
                        vec![r, 10.],
                        1000. * core::f64::consts::PI + frustum(10., r, top),
                    )
                };
                rings.push(10.);
                assert_eq!(made.body.faces().len(), rings.len() + 1, "{by:e} at {x:e}");
                let mut radii: Vec<f64> = made
                    .body
                    .vertices()
                    .map(|v| scx_num::fmath::hypot(v.point().x - x, v.point().y))
                    .collect();
                radii.sort_by(f64::total_cmp);
                assert_eq!(radii.len(), rings.len(), "{by:e} at {x:e}");
                for (r, ring) in radii.iter().zip(&rings) {
                    assert!((r - ring).abs() < 1e-7, "{radii:?}, {by:e} at {x:e}");
                }
                assert!(
                    (valid(&made.body, cx) - want).abs() < 1e-6,
                    "{by:e} at {x:e}"
                );
                no_tool(&made.changes);
            }
        }
    }
}
