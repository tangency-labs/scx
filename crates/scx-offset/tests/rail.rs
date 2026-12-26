// Written for solidcorex. Apache-2.0.
//! Replace a plane and its fillet together while translating the line of contact.
#![allow(clippy::unwrap_used, clippy::panic)]
use core::f64::consts::FRAC_PI_2;
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Document, EdgeId, EdgeShape, FaceId,
    op::{Cx, PlainCx},
};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    fmath,
    frame::{Frame, Sense},
    math::Affine,
    units::Length,
    vector2d::Point2,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::{Surface, blend::Section};

fn extrude(section: Vec<Segment>, cx: &mut Cx<'_>) -> Brep {
    let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
    let frame = Frame::new(P::new(-10., 0., 0.), V::X, V::Y).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(20.));
    scx_make::extrude(&region, &frame, span, cx).unwrap().body
}

// The re-entrant corner of an L has the same contact lines as the block, with
// the material on the other side. Mirror either specimen in Y with sign = -1.
fn rounded(sign: f64, inside: bool, cx: &mut Cx<'_>) -> Brep {
    let blank = if inside {
        let mut points = [
            (-20., -10.),
            (-10., -10.),
            (-10., 10.),
            (10., 10.),
            (10., 32.),
            (-20., 32.),
        ]
        .map(|(y, z)| Point2::new(sign * y, z));
        if sign < 0. {
            points.reverse();
        }
        let profile = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        extrude(profile, cx)
    } else {
        let fr = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
        scx_make::block(&fr, [Length::from_mm(20.); 3], cx)
            .unwrap()
            .body
    };
    let sharp = blank
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().y == -10. * sign && v.point().z == 10.)
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![sharp],
        size: Size::Radius(Length::from_mm(4.)),
        section: Section::Circle,
    };
    scx_blend::blend(&blank, &[ask], cx)
        .unwrap()
        .done
        .body
        .compact()
        .0
}

fn check_arcs(body: &Brep, radius: f64, angle: f64, cx: &mut Cx<'_>) {
    let check = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
    assert!(
        check.is_clean() && check.class == scx_check::Class::Solid,
        "{check:?}"
    );
    let mut count = 0;
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        {
            assert!((c.radius().mm() - radius).abs() < 1e-8);
            assert!(
                (interval.length() - angle).abs() < 1e-8,
                "{interval:?}, expected {angle}"
            );
            count += 1;
        }
    }
    assert_eq!(count, 2);
}

fn rail(body: &Brep, y: f64, z: f64) -> EdgeId {
    let edge = body
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.y - y).abs() < 1e-8 && (p.z - z).abs() < 1e-8
            })
        })
        .unwrap();
    assert!(((edge.start().point().x - edge.end().point().x).abs() - 20.).abs() < 1e-8);
    assert!(matches!(
        scx_bodyq::tangent_all_along(
            body,
            edge.id(),
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .unwrap(),
        scx_bodyq::Tangency::Tangent { .. }
    ));
    edge.id()
}

fn cylinder(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id()
}

fn sequence(initial: &Brep, sign: f64, steps: &[f64], cx: &mut Cx<'_>) {
    let plane = initial
        .faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            p.frame().z().as_vec().z.abs() > 0.99 && (p.frame().origin().z - 10.).abs() < 1e-6
        })
        .unwrap();
    let cyl = initial.face(cylinder(initial)).unwrap();
    let mut faces = [plane.id(), cyl.id()];
    let mut rails = [
        rail(initial, -6. * sign, 10.),
        rail(initial, -10. * sign, 6.),
    ];
    let mut body = initial.clone();
    for (i, &dz) in steps.iter().enumerate() {
        // Absolute targets from the starting geometry. The hinge stays at (10,10)
        // in section and the moving rail stays at y = -6 before reflection.
        let angle = fmath::atan(dz / 16.);
        let a = Affine::rotation(P::new(0., 10. * sign, 10.), V::X, -sign * angle).unwrap();
        let h = fmath::hypot(16., dz);
        let r = 4. / (1. + dz / h);
        let z = 10. + dz - r * 16. / h;
        let k = r / 4.;
        let m = Affine::from_axes(
            V::X * k,
            V::Y * k,
            V::Z * k,
            P::new(0., sign * (-10. + r + 6. * k), z - 6. * k),
        );
        let [lid, round] = faces;
        let mut wall = cyl.surface().transformed(&m).unwrap().0;
        if i > 0 {
            // The same support can also be supplied with its parameters reversed.
            wall = wall.reversed(ParamAxis::U).0;
        }
        let with = [
            (lid, plane.surface().transformed(&a).unwrap().0),
            (round, wall),
        ];
        let local = scx_local::replace_faces(&body, &with, cx)
            .unwrap_or_else(|e| panic!("sign={sign} dz={dz} step={i}: {e:?}"));
        let done = scx_offset::direct::replace_faces(&body, &with, cx)
            .unwrap_or_else(|e| panic!("sign={sign} dz={dz} step={i}: {e:?}"));
        assert!(local.body.same_content(&done.body));
        check_arcs(&done.body, r, FRAC_PI_2 + angle, cx);
        let contacts = [
            rail(&done.body, -6. * sign, 10. + dz),
            rail(&done.body, -10. * sign, z),
        ];
        for (old, new) in rails.into_iter().zip(contacts) {
            assert_eq!(local.changes.edges.kept(old), vec![new]);
            assert_eq!(done.changes.edges.kept(old), vec![new]);
        }
        let (next, map) = done.body.compact();
        rails = contacts.map(|id| map.edge(id).unwrap());
        faces = faces.map(|id| {
            let kept = done.changes.faces.kept(id);
            let [one] = kept.as_slice() else {
                panic!("expected one face for {id:?}")
            };
            map.face(*one).unwrap()
        });
        body = next;
    }
}

#[test]
fn translating_a_tangent_rail_preserves_the_short_arc() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for inside in [false, true] {
        for sign in [1., -1.] {
            let b = rounded(sign, inside, cx);
            for dz in [0.1, 1., 3., 5., 8., 10., 12., -3.] {
                sequence(&b, sign, &[dz], cx);
            }
            sequence(&b, sign, &[5., 12., -3., 0.], cx);
        }
    }
}

#[test]
fn replacing_a_sector_wall_keeps_its_major_arc() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let o = Point2::new(0., 0.);
    let a = Point2::new(5., 0.);
    let b = Point2::new(0., -5.);
    let body = extrude(
        vec![
            Segment::arc(o, a, b, Sense::Forward),
            Segment::line(b, o),
            Segment::line(o, a),
        ],
        cx,
    );
    let id = cylinder(&body);
    let scale = Affine::from_axes(V::X * 1.2, V::Y * 1.2, V::Z * 1.2, P::new(0., 0., 0.));
    let wall = body
        .face(id)
        .unwrap()
        .surface()
        .transformed(&scale)
        .unwrap()
        .0;
    let with = [(id, wall)];
    let local = scx_local::replace_faces(&body, &with, cx).unwrap();
    let done = scx_offset::direct::replace_faces(&body, &with, cx).unwrap();
    assert!(local.body.same_content(&done.body));
    check_arcs(&done.body, 6., 3. * FRAC_PI_2, cx);
}

#[test]
fn an_open_round_turned_with_its_wall_stays_tangent() {
    use scx_offset::direct::replace_faces;

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let body = rounded(1., false, cx);
    let round = body.face(cylinder(&body)).unwrap();
    let plane = |axis: V| {
        body.faces().find(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(axis) > 0.99)
    }).unwrap()
    };
    let top = plane(V::Z);
    let end = plane(V::X);
    let translate = |v| Affine::from_axes(V::X, V::Y, V::Z, P::ORIGIN + v);
    let turn = Affine::rotation(P::new(0., -6., 10.), V::Y, 0.05).unwrap();
    let request = |c: &Affine, lid: &Affine| {
        [
            (round.id(), round.surface().transformed(c).unwrap().0),
            (top.id(), top.surface().transformed(lid).unwrap().0),
            (
                end.id(),
                end.surface().transformed(&translate(V::X * 0.2)).unwrap().0,
            ),
        ]
    };
    for reverse in [false, true] {
        let mut good = request(&turn, &turn);
        if reverse {
            good.reverse();
        }
        let local = scx_local::replace_faces(&body, &good, cx).unwrap();
        let done = replace_faces(&body, &good, cx).unwrap();
        assert!(local.body.same_content(&done.body));
        let checked = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
        assert!(checked.is_clean() && checked.class == scx_check::Class::Solid);
        let f = done.body.face(cylinder(&done.body)).unwrap();
        let mut count = 0;
        for u in f.uses() {
            if matches!(
                scx_bodyq::tangent_all_along(
                    &done.body,
                    u.edge().id(),
                    scx_local::TANGENT_ANGLE,
                    &mut Budget::unlimited(),
                    &Stop::new()
                )
                .unwrap(),
                scx_bodyq::Tangency::Tangent { .. }
            ) {
                count += 1;
            }
        }
        assert_eq!(count, 2);
    }
}

/// The section left of a 20 mm square, less what an arc of 4 mm takes from its corner when the
/// arc stands `out` past the wall: the arc meets the top at its crest and is cut by the wall.
fn cut_section(out: f64) -> f64 {
    let (r, x) = (4., 4. - out);
    let under = 0.5 * (x * (r * r - x * x).sqrt() + r * r * fmath::asin(x / r));
    400. - (r * x - under)
}

/// A round put where it no longer touches a wall goes there: the wall cuts it, or a step closes
/// the gap. solidcore's `transform_face` of the one face gives the same volumes.
#[test]
fn an_open_round_goes_where_it_is_put_and_leaves_a_sharp_edge() {
    use scx_offset::direct::replace_faces;

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let body = rounded(1., false, cx);
    let round = body.face(cylinder(&body)).unwrap();
    let top = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z > 0.99))
        .unwrap();
    let at = |v| Affine::from_axes(V::X, V::Y, V::Z, P::ORIGIN + v);
    // The round's move, the top's, the volume and the faces. Over the round left behind, the
    // raised top is a slab 16 mm by 20 mm on the old top, ending in a wall above the old rail.
    let cases = [
        // Carry the top with the round while the side stays fixed.
        // Its nearer ruling would extend the arc below the new cut.
        (
            V::Y * -0.1 + V::Z * 0.1,
            0.1,
            20. * (cut_section(0.1) + 2.),
            7,
        ),
        (
            V::Y * -0.1 - V::Z * 0.1,
            -0.1,
            20. * (cut_section(0.1) - 2.),
            7,
        ),
        (V::Y * -0.03, 0., 20. * cut_section(0.03), 7),
        (V::Y * -1., 0., 20. * cut_section(1.), 7),
        (V::Z * 0.03, 0., 20. * cut_section(0.03), 7),
        (V::Z * 0., 0.03, 20. * (cut_section(0.) + 16. * 0.03), 8),
    ];
    for (by, lift, volume, faces) in cases {
        let mut with = [
            (round.id(), round.surface().transformed(&at(by)).unwrap().0),
            (
                top.id(),
                top.surface().transformed(&at(V::Z * lift)).unwrap().0,
            ),
        ];
        for _ in 0..2 {
            with.reverse();
            let done = replace_faces(&body, &with, cx).unwrap();
            let check = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
            assert!(check.is_clean() && check.class == scx_check::Class::Solid);
            assert_eq!(done.body.faces().count(), faces);
            let got = scx_mass::volume(
                &done.body,
                scx_mass::RelAccuracy::new(1e-12).unwrap(),
                &mut scx_brep::op::Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!((got - volume).abs() < 1e-8, "{by:?} {lift}: {got} {volume}");
            // Every corner of the step's wall stands above the old rail.
            let step = done.body.faces().any(|f| {
                f.uses().all(|u| {
                    [u.edge().start(), u.edge().end()].iter().all(|v| {
                        let p = v.point();
                        (p.y + 6.).abs() < 1e-9 && (p.z - 10.015).abs() < 0.015 + 1e-9
                    })
                })
            });
            assert_eq!(step, lift > 0. && by.z == 0.);
        }
    }
}

/// Shift a round out along both walls and lean them to touch it at one
/// end. At the other each wall cuts the end arc twice. The nearer hit
/// extends the old arc outside the wall, the farther one trims it.
#[test]
fn leaning_walls_cut_the_moved_round_on_its_own_side() {
    use scx_offset::direct::replace_faces;
    use scx_surface::Plane;

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for sign in [1., -1.] {
        let blank = rounded(sign, false, cx);
        for end in [1., -1.] {
            let out: f64 = 0.1;
            let x = -end * 10.;
            let a = 4. - out;
            let b = 6. + out + (16. - a * a).sqrt();
            let points = [P::new(x, -sign * b, 10.), P::new(x, -sign * 10., b)];
            let normal = V::X * -end;
            let cap = blank
                .faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().as_vec().dot(normal) > 0.99)
                })
                .unwrap();
            // Tilt about the line through the two expected hits. The old end
            // arc becomes an ellipse but the new endpoints stay the same.
            for slope in [0., -0.03, 0.03] {
                let axis = normal + (V::Z - V::Y * sign) * slope;
                let tilted;
                let body = if slope == 0. {
                    &blank
                } else {
                    let frame = Frame::new(points[0], axis, V::Y).unwrap();
                    tilted =
                        replace_faces(&blank, &[(cap.id(), Surface::Plane(Plane::new(frame)))], cx)
                            .unwrap();
                    &tilted.body
                };
                let round = body.face(cylinder(body)).unwrap();
                let by = (V::Z - V::Y * sign) * out;
                let shift = Affine::from_axes(V::X, V::Y, V::Z, P::ORIGIN + by);
                let mut with = vec![(round.id(), round.surface().transformed(&shift).unwrap().0)];
                for normal in [V::Z, V::Y * -sign] {
                    let wall = body
                        .faces()
                        .find(|f| {
                            matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().dot(normal) > 0.99)
                        })
                        .unwrap();
                    let hinge = P::ORIGIN + normal * 10. - V::X * (end * 10.);
                    let tilt = normal - V::X * (end * out / 20.);
                    let frame = Frame::new(hinge, tilt, V::X).unwrap();
                    with.push((wall.id(), Surface::Plane(Plane::new(frame))));
                }
                for _ in 0..2 {
                    with.reverse();
                    let done = replace_faces(body, &with, cx)
                        .unwrap_or_else(|e| panic!("{sign} {end} {slope}: {e:?}"));
                    let check = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
                    assert!(check.is_clean() && check.class == scx_check::Class::Solid);
                    for p in points {
                        assert!(
                            done.body.vertices().any(|v| v.point().distance(p) < 1e-8),
                            "{p:?}"
                        );
                    }
                }
            }
        }
    }
}

/// The end parameter of a small round can lose the direction of the
/// ruling by rounding when the block is made away from the origin.
#[test]
fn a_small_round_leaned_at_a_distance() {
    use scx_offset::direct::replace_faces;
    use scx_surface::Plane;
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let r: f64 = 0.4;
    let out: f64 = 0.04;
    let skew = 0.15;
    for off in [0., 1000.] {
        let origin = P::new(off, -0.35 * off, 1.1 * off);
        let y = V::Y;
        let z = V::Z;
        let corner = origin + y * 10. + z * 10.;
        let frame = Frame::new(origin - V::X * 10. - y * 10. - z * 10., z, V::X).unwrap();
        let blank = scx_make::block(&frame, [Length::from_mm(20.); 3], cx)
            .unwrap()
            .body;
        let tilted = *(y + z * skew).normalized().unwrap();
        let wall = blank
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(y) > 0.99))
            .unwrap()
            .id();
        let blank = replace_faces(
            &blank,
            &[(
                wall,
                Surface::Plane(Plane::new(Frame::new(corner, tilted, V::X).unwrap())),
            )],
            cx,
        )
        .unwrap()
        .body;
        let sharp = blank
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point() - corner).cross(V::X).length() < 1e-8)
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![sharp],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let body = scx_blend::blend(&blank, &[ask], cx).unwrap().done.body;
        let round = body.face(cylinder(&body)).unwrap();
        // The displacement has the same projection on both wall normals.
        let along = y * ((1. + skew * skew).sqrt() - skew) + z;
        let shift = Affine::from_axes(V::X, V::Y, V::Z, P::ORIGIN + along * out);
        let mut with = vec![(round.id(), round.surface().transformed(&shift).unwrap().0)];
        for normal in [tilted, z] {
            let wall = body.faces().find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(normal) > 0.999)
            }).unwrap();
            let frame = Frame::new(corner - V::X * 10., normal - V::X * (out / 20.), V::X).unwrap();
            with.push((wall.id(), Surface::Plane(Plane::new(frame))));
        }
        let done = replace_faces(&body, &with, cx).unwrap();
        // On the near cap each wall now cuts the circle twice.
        // The two endpoints run into the old arc from the tangent feet.
        let center = corner - V::X * 10. - along * (r - out);
        for (normal, perp) in [(tilted, *(z - y * skew).normalized().unwrap()), (z, y)] {
            let expected =
                center + normal * (r - out) + perp * (r * r - (r - out) * (r - out)).sqrt();
            assert!(
                done.body
                    .vertices()
                    .any(|v| v.point().distance(expected) < 1e-8),
                "wrong endpoint"
            );
        }
        assert!(
            scx_check::check(&done.body, cx, scx_check::Scope::Full)
                .unwrap()
                .is_clean()
        );
    }
}

/// The scaled top ruling lies on both new supports. At a small tilt
/// the depth of the cut is sub-resolution, but replacing it by the
/// tangent line would move both ends by much more than the zone.
#[test]
fn a_scaled_ruling_stays_on_the_tilted_lid() {
    use scx_offset::direct::replace_faces;
    use scx_surface::Plane;

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for sign in [1., -1.] {
        let body = rounded(sign, false, cx);
        let round = body.face(cylinder(&body)).unwrap();
        let lid = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z > 0.999))
            .unwrap();
        for k in [1.001, 1.0001, 1.003, 1.004] {
            let map = Affine::from_axes(V::X * k, V::Y * k, V::Z * k, P::ORIGIN);
            let slope = (10. * k - 10.) / (10. + 6. * k);
            let hinge = P::new(0., sign * 10., 10.);
            let normal = V::Z + V::Y * (sign * slope);
            let center = P::new(0., -sign * 6. * k, 6. * k);
            let tangent = center + *normal.normalized().unwrap() * (4. * k);
            let carried = P::new(0., -sign * 6. * k, 10. * k);
            // Moving the same plane out to true tangency must give
            // the new tangent, not the carried ruling just beside it.
            for (anchor, target) in [(hinge, carried), (tangent, tangent)] {
                let frame = Frame::new(anchor, normal, V::X).unwrap();
                let mut with = [
                    (round.id(), round.surface().transformed(&map).unwrap().0),
                    (lid.id(), Surface::Plane(Plane::new(frame))),
                ];
                for _ in 0..2 {
                    let done = replace_faces(&body, &with, cx).unwrap();
                    for x in [-10., 10.] {
                        let expected = target + V::X * x;
                        assert!(
                            done.body
                                .vertices()
                                .any(|v| v.point().distance(expected) < 1e-8),
                            "lost the scaled ruling at {x} for {k} on side {sign}"
                        );
                    }
                    assert!(
                        scx_check::check(&done.body, cx, scx_check::Scope::Full)
                            .unwrap()
                            .is_clean()
                    );
                    with.reverse();
                }
            }
        }
    }
}

/// A lid turned by 6e-4 about its line with a round of 4 stands no deeper than 7e-7 in it, and
/// meets it in two rulings 4.8e-3 apart. It ends at the one on the round's side of the axis,
/// whichever way it turns and whether the round moves with it, on the block and in the notch, and
/// where the body is held as nets; never midway between them.
#[test]
fn a_lid_turned_less_than_the_resolution_ends_on_the_rounds_side() {
    use scx_offset::direct::replace_faces;
    use scx_surface::Plane;

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for (sign, inside, net, crossed) in [
        (1., false, false, false),
        (-1., false, false, false),
        (1., true, false, false),
        (1., false, true, false),
        (1., false, false, true),
    ] {
        let mut body = rounded(sign, inside, cx);
        // A face by a point and its normal, with its own normal: into the notch it points the
        // other way.
        let at = |p: P, n: V| {
            body.faces()
                .find_map(|f| {
                    let Surface::Plane(s) = f.surface() else {
                        return None;
                    };
                    let (z, o) = (s.frame().z().as_vec(), s.frame().origin());
                    let on = z.cross(n).length() < 1e-9 && (p - o).dot(z).abs() < 1e-9;
                    on.then_some((f.id(), z))
                })
                .unwrap()
        };
        let (lid, top) = at(P::new(0., 0., 10.), V::Z);
        let (side, out) = at(P::new(0., -sign * 10., 0.), V::Y);
        let round = body.face(cylinder(&body)).unwrap();
        let (round, was) = (round.id(), round.surface().clone());
        if net {
            body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        }
        // Across from the axis toward the side wall, and up, in the section.
        let to = |v: f64, u: f64| P::new(0., -sign * v, u);
        let plane = |p: P, n: V| Surface::Plane(Plane::new(Frame::new(p, n, V::X).unwrap()));
        let lean = |m: f64| (V::Z + V::Y * (sign * m)) * top.z;
        if crossed {
            // The lid has cut the round in the same ruling, well past a touch.
            let with = [(lid, plane(to(6., 10.), lean(0.05)))];
            body = scx_local::replace_faces(&body, &with, cx).unwrap().body;
        }
        for k in [1., 0.999, 1.001] {
            for m in [6e-4, -6e-4, 1e-4, -1e-4] {
                // The ruling carried with the round, and where the chord from it ends.
                let far = -8. * k * m / (1. + m * m);
                let v = if m > 0. { 0. } else { far };
                let expected = to(6. * k + v, 10. * k + m * v);
                let map = Affine::from_axes(V::X * k, V::Y * k, V::Z * k, P::ORIGIN);
                let mut with = vec![(lid, plane(to(6. * k, 10. * k), lean(m)))];
                if k != 1. {
                    with.push((round, was.transformed(&map).unwrap().0));
                    with.push((side, plane(to(10. * k, 0.), out)));
                }
                // A direct edit of the lid alone rolls the round after it, so the round that stands
                // is asked of the replacement itself.
                let done = if k == 1. {
                    let done = scx_local::replace_faces(&body, &with, cx).unwrap();
                    done.body
                } else {
                    replace_faces(&body, &with, cx).unwrap().body
                };
                for x in [-10., 10.] {
                    let off = done
                        .vertices()
                        .map(|p| p.point().distance(expected + V::X * x))
                        .fold(f64::INFINITY, f64::min);
                    assert!(
                        off < 1e-8,
                        "{off} off: {sign} {inside} {net} {crossed} {k} {m}"
                    );
                }
                let check = scx_check::check(&done, cx, scx_check::Scope::Full).unwrap();
                assert!(check.is_clean(), "{check:?}");
            }
        }
    }
}

/// A lid that touches the round at the middle of its length and leans along it by `h` per mm drops
/// 1e-8 into it over 10 mm at `h` 1e-9, where the round's two rulings stand 2.8e-4 to either side of the
/// middle one, and misses it at the other end. No one line is the section there: the edge ends within
/// the resolution of the section, or the replacement is refused by name.
#[test]
fn a_lid_that_leans_along_the_round_keeps_no_middle_line() {
    use scx_local::{LocalCause, LocalError, ReplaceUnsupported};
    use scx_surface::Plane;

    /// The resolution two places are told apart by.
    const ZONE: f64 = 2e-5;
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let (mut kept, mut refused) = (0, 0);
    for (sign, inside, net) in [
        (1., false, false),
        (-1., false, false),
        (1., true, false),
        (1., false, true),
    ] {
        let mut body = rounded(sign, inside, cx);
        let (lid, top) = body
            .faces()
            .find_map(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return None;
                };
                let (z, o) = (p.frame().z().as_vec(), p.frame().origin());
                (z.z.abs() > 0.999 && (o.z - 10.).abs() < 1e-9).then_some((f.id(), z.z))
            })
            .unwrap();
        if net {
            body = scx_bodyq::nurbs_twin_of(&body, &[lid]).unwrap().body;
        }
        // Unturned and moved in by less than the resolution the old touch stands: not asked here.
        let deep = [
            (2e-12, 1e-3_f64),
            (2e-12, -1e-3),
            (2e-12, 0.),
            (1e-8, 1e-3),
            (1e-8, -1e-3),
        ];
        for (depth, m) in deep {
            for h in [0_f64, 1e-12, 1e-9, -1e-9, 1e-8] {
                let s = (1. + m * m).sqrt();
                let up = 4. * s - depth;
                let normal = V::new(h, sign * m, 1.);
                let frame = Frame::new(P::new(0., -sign * 6., 6. + up), normal * top, V::X);
                let with = [(lid, Surface::Plane(Plane::new(frame.unwrap())))];
                let done = match scx_local::replace_faces(&body, &with, cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        assert!(
                            h.abs() > 1e-10,
                            "{e:?} at {sign} {inside} {net} {depth} {m} {h}"
                        );
                        assert!(
                            matches!(
                                e,
                                LocalError::Unsupported(LocalCause::Replace(
                                    ReplaceUnsupported::Section { .. }
                                ))
                            ),
                            "{e:?}"
                        );
                        refused += 1;
                        continue;
                    }
                };
                assert!(
                    h.abs() < 1e-10,
                    "kept at {sign} {inside} {net} {depth} {m} {h}"
                );
                kept += 1;
                for x in [-10., 10.] {
                    // The wall stands this far inside the round there, and leaves half this chord.
                    let into = (h * x + depth) / s;
                    let half = (into * (8. - into)).max(0.).sqrt();
                    let foot =
                        P::new(x, -sign * 6., 6.) + V::new(0., sign * m, 1.) * ((4. - into) / s);
                    let along = V::new(0., 1., -sign * m) * (half / s);
                    let end = done
                        .vertices()
                        .map(scx_brep::Vertex::point)
                        .min_by(|a, b| a.distance(foot).total_cmp(&b.distance(foot)))
                        .unwrap();
                    let off = [foot + along, foot - along].map(|p| end.distance(p));
                    let off = off[0].min(off[1]);
                    assert!(
                        off <= ZONE,
                        "{off} off at {sign} {inside} {net} {depth} {m} {h} {x}"
                    );
                }
                let check = scx_check::check(&done, cx, scx_check::Scope::Full).unwrap();
                assert!(check.is_clean(), "{check:?}");
            }
        }
    }
    assert_eq!((kept, refused), (40, 60));
}

/// On a block of 1000 with a round of 200 the last bits of a stored normal are worth more than the
/// placement allowance in the chord they open: 8e-15 of lean is 4e-12 deep at one end, and half that
/// chord is 4e-5, twice the allowance. By convention the old touch is carried on over it: the lid
/// keeps the line it touches the round in.
#[test]
fn a_long_lids_rounding_is_no_lean() {
    use scx_surface::Plane;

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let frame = Frame::new(P::new(-500., -500., -500.), V::Z, V::X).unwrap();
    let blank = scx_make::block(&frame, [Length::from_mm(1000.); 3], cx)
        .unwrap()
        .body;
    let sharp = blank
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().y == -500. && v.point().z == 500.)
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![sharp],
        size: Size::Radius(Length::from_mm(200.)),
        section: Section::Circle,
    };
    let body = scx_blend::blend(&blank, &[ask], cx).unwrap().done.body;
    let lid = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z > 0.999))
        .unwrap()
        .id();
    for h in [0., 2e-15, 8e-15, -8e-15] {
        let frame = Frame::new(P::new(0., -300., 500.), V::new(h, 0., 1.), V::X).unwrap();
        let with = [(lid, Surface::Plane(Plane::new(frame)))];
        let done = scx_local::replace_faces(&body, &with, cx).unwrap().body;
        for x in [-500., 500.] {
            let off = done
                .vertices()
                .map(|v| v.point().distance(P::new(x, -300., 500.)))
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-9, "{off} off at {h} {x}");
        }
        let check = scx_check::check(&done, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
    }
}
