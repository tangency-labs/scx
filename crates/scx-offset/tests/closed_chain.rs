// Written for solidcorex. Apache-2.0.
//! Move one contact of a mitred chain, with or without a sharp side.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, PlainCx},
};
use scx_num::{
    budget::{Budget, Stop},
    fmath,
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_surface::{Surface, blend::Section};

fn smooth(body: &Brep, count: usize) -> bool {
    let rails = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(|f| {
            f.uses()
                .filter(|u| {
                    matches!(
                        scx_bodyq::tangent_all_along(
                            body,
                            u.edge().id(),
                            1e-6,
                            &mut Budget::unlimited(),
                            &Stop::new()
                        ),
                        Ok(scx_bodyq::Tangency::Tangent { .. })
                    )
                })
                .count()
        })
        .collect::<Vec<_>>();
    rails.len() == count && rails.iter().all(|&n| n == 2)
}
fn check(b: &Brep, count: usize, cx: &mut Cx<'_>) {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    assert!(smooth(b, count));
}

fn one<T: Copy>(ids: Vec<T>) -> T {
    let [id]: [T; 1] = ids
        .try_into()
        .unwrap_or_else(|_| panic!("expected a single descendant"));
    id
}

#[test]
fn one_lid_contact_follows_the_smooth_corner_but_not_the_other_mitres() {
    let doc = Document::default();
    let stop = Stop::new();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx_stopping(&doc, &stop);
    let frame = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
    let cube = scx_make::block(&frame, [Length::from_mm(20.); 3], cx)
        .unwrap()
        .body;
    let ask = |edges, r| BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let upright = cube
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                p.x == -10. && p.y == -10.
            })
        })
        .unwrap();
    let stock = scx_blend::blend(&cube, &[ask(vec![upright.id()], 5.)], cx)
        .unwrap()
        .done
        .body;
    let lid = stock
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z == 10.))
        .unwrap();
    let edges = lid.uses().map(|u| u.edge().id()).collect();
    let b = scx_blend::blend(&stock, &[ask(edges, 2.)], cx)
        .unwrap()
        .done
        .body
        .compact()
        .0;
    let rail = b
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.y + 8.).abs() < 1e-6 && (p.z - 10.).abs() < 1e-6
            })
        })
        .unwrap();
    let plane = rail
        .fins()
        .filter_map(|f| b.face(f.face))
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap();
    let cyl = rail
        .fins()
        .filter_map(|f| b.face(f.face))
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let mut ids = (plane.id(), cyl.id(), rail.id());
    let mut body = b.clone();
    for dz in [1., 1.35, 0.] {
        let a = Affine::rotation(P::new(0., 8., 10.), V::X, -fmath::atan(dz / 16.)).unwrap();
        let h = fmath::hypot(16., dz);
        let r = 2. / (1. + dz / h);
        let k = r / 2.;
        let m = Affine::from_axes(
            V::X * k,
            V::Y * k,
            V::Z * k,
            P::new(0., -10. + r + 8. * k, 10. + dz - r * 16. / h - 8. * k),
        );
        let targets = [
            (ids.0, plane.surface().transformed(&a).unwrap().0),
            (ids.1, cyl.surface().transformed(&m).unwrap().0),
        ];
        let out = scx_offset::direct::replace_faces(&body, &targets, cx).unwrap();
        let checked = scx_check::check(&out.body, cx, scx_check::Scope::Full).unwrap();
        assert!(checked.is_clean() && checked.class == scx_check::Class::Solid);
        let mut sizes = out
            .body
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some(c.radius().mm()),
                _ => None,
            })
            .collect::<Vec<_>>();
        sizes.sort_by(f64::total_cmp);
        assert_eq!(sizes.len(), 5);
        for (actual, want) in sizes.iter().zip([r, r, 2., 2., 5.]) {
            assert!((actual - want).abs() < 1e-7, "{sizes:?}");
        }
        ids = (
            one(out.changes.faces.kept(ids.0)),
            one(out.changes.faces.kept(ids.1)),
            one(out.changes.edges.kept(ids.2)),
        );
        let e = out.body.edge(ids.2).unwrap();
        for v in [e.start(), e.end()] {
            let p = v.point();
            assert!((p.y + 8.).abs() < 1e-6 && (p.z - 10. - dz).abs() < 1e-6);
        }
        body = out.body;
    }
}

fn radii(b: &Brep, selected: FaceId, r: f64) {
    for f in b.faces() {
        if let Surface::Cylinder(c) = f.surface() {
            let expected = if f.id() == selected { r } else { 4. };
            assert!((c.radius().mm() - expected).abs() < 1e-8);
        }
    }
}

#[test]
fn edit_one_contact_of_a_closed_fillet_chain() {
    edit(None);
}

#[test]
fn edit_an_end_or_the_middle_of_an_open_fillet_chain() {
    // Omit the side beside the moving rail, then the one across from it.
    edit(Some(V::X));
    edit(Some(V::Y));
}

fn rounded(omit: Option<V>, radius: f64, cx: &mut Cx<'_>) -> Brep {
    let count = if omit.is_some() { 3 } else { 4 };
    let fr = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
    let cube = scx_make::block(&fr, [Length::from_mm(20.); 3], cx)
        .unwrap()
        .body;
    let edges = cube
        .edges()
        .filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().to_array()[2] == 10.)
        })
        .filter(|e| {
            !omit.is_some_and(|axis| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point() - P::ORIGIN).dot(axis) == 10.)
            })
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), count);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(radius)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&cube, &[ask], cx)
        .unwrap()
        .done
        .body
        .compact()
        .0;
    assert!(smooth(&b, count));
    b
}

fn edit(omit: Option<V>) {
    let count = if omit.is_some() { 3 } else { 4 };
    let doc = Document::default();
    let stop = Stop::new();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx_stopping(&doc, &stop);
    let b = rounded(omit, 4., cx);
    let plane = b
        .faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            p.frame().z().as_vec().z > 0.99 && (p.frame().origin().z - 10.).abs() < 1e-6
        })
        .unwrap();
    for sign in [1., -1.] {
        let opposite_sharp = omit == Some(V::Y);
        if opposite_sharp && sign < 0. {
            continue;
        }
        let across = if opposite_sharp { 10. } else { 6. };
        let width = 6. + across;
        let y = -6. * sign;
        let rail = b
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().y - y).abs() < 1e-6 && (v.point().z - 10.).abs() < 1e-6)
            })
            .unwrap();
        let cyl = rail
            .fins()
            .filter_map(|s| b.face(s.face))
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        if sign > 0. {
            // Move the side rail. The mitres belong to the stationary
            // lid's loop, while the side has just one round.
            let wall = b
                .faces()
                .find(|f| f.uses().all(|u| (u.start().point().y + 10.).abs() < 1e-8))
                .unwrap();
            let side = b
                .edges()
                .find(|e| {
                    e.fins().any(|f| f.face == wall.id()) && e.fins().any(|f| f.face == cyl.id())
                })
                .unwrap();
            for dy in [-1., 1.] {
                let a =
                    Affine::rotation(P::new(0., -10., -10.), V::X, -fmath::atan(dy / 16.)).unwrap();
                let h = fmath::hypot(16., dy);
                let r = 4. / (1. - dy / h);
                let k = r / 4.;
                let m = Affine::from_axes(
                    V::X * k,
                    V::Y * k,
                    V::Z * k,
                    P::new(0., -10. + dy + r * 16. / h + 6. * k, 10. - r - 6. * k),
                );
                let with = [
                    (wall.id(), wall.surface().transformed(&a).unwrap().0),
                    (cyl.id(), cyl.surface().transformed(&m).unwrap().0),
                ];
                let done = scx_offset::direct::replace_faces(&b, &with, cx).unwrap();
                check(&done.body, count, cx);
                radii(&done.body, one(done.changes.faces.kept(cyl.id())), r);
                let target = done
                    .body
                    .edge(one(done.changes.edges.kept(side.id())))
                    .unwrap();
                for v in [target.start(), target.end()] {
                    assert!(
                        (v.point().y + 10. - dy).abs() < 1e-6 && (v.point().z - 6.).abs() < 1e-6
                    );
                }
            }
        }
        let other: Vec<_> = b
            .faces()
            .filter(|f| f.id() != cyl.id() && matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(other.len(), count - 1);
        if omit.is_none() {
            assert!(scx_local::delete_faces(&b, &other, cx).is_err());
        }
        let replace = |a: &Affine, m: &Affine| {
            [
                (plane.id(), plane.surface().transformed(a).unwrap().0),
                (cyl.id(), cyl.surface().transformed(m).unwrap().0),
            ]
        };
        for dz in [0.1, 1., -1., 3., -3.] {
            // Hinge about the opposite edge, including when it is sharp.
            let a = Affine::rotation(
                P::new(0., sign * across, 10.),
                V::X,
                -sign * fmath::atan(dz / width),
            )
            .unwrap();
            let h = fmath::hypot(width, dz);
            let r = 4. / (1. + dz / h);
            let z = 10. + dz - r * width / h;
            let k = r / 4.;
            let m = Affine::from_axes(
                V::X * k,
                V::Y * k,
                V::Z * k,
                P::new(0., sign * (-10. + r + 6. * k), z - 6. * k),
            );
            let with = replace(&a, &m);
            let done = scx_offset::direct::replace_faces(&b, &with, cx).unwrap();
            check(&done.body, count, cx);
            let kept = one(done.changes.edges.kept(rail.id()));
            let target = done.body.edge(kept).unwrap();
            for v in [target.start(), target.end()] {
                let p = v.point();
                assert!((p.y - y).abs() < 1e-6 && (p.z - 10. - dz).abs() < 1e-6);
            }
            let wall = one(done.changes.faces.kept(cyl.id()));
            radii(&done.body, wall, r);
            if dz == 1. {
                // A different radius breaks equal-size recognition at the mitres.
                let lid = one(done.changes.faces.kept(plane.id()));
                let (next, map) = done.body.compact();
                let back = [
                    (map.face(wall).unwrap(), cyl.surface().clone()),
                    (map.face(lid).unwrap(), plane.surface().clone()),
                ];
                let restored = scx_offset::direct::replace_faces(&next, &back, cx).unwrap();
                check(&restored.body, count, cx);
                radii(
                    &restored.body,
                    one(restored.changes.faces.kept(map.face(wall).unwrap())),
                    4.,
                );
                let contact = restored
                    .body
                    .edge(one(restored.changes.edges.kept(map.edge(kept).unwrap())))
                    .unwrap();
                for v in [contact.start(), contact.end()] {
                    assert!((v.point().y - y).abs() < 1e-6 && (v.point().z - 10.).abs() < 1e-6);
                }
                // A cylinder of the right radius translated off the side is incompatible.
                let off =
                    Affine::from_axes(V::X * k, V::Y * k, V::Z * k, m.apply(P::ORIGIN) + V::Y);
                assert!(scx_offset::direct::replace_faces(&b, &replace(&a, &off), cx).is_err());
            }
        }
        // A rigid turn about the rail midpoint leaves the side plane invariant.
        for degrees in [-10_f64, 10.] {
            let pivot = P::new(0., y, 10.);
            let a = Affine::rotation(pivot, V::Y, degrees.to_radians()).unwrap();
            let done = scx_offset::direct::replace_faces(&b, &replace(&a, &a), cx).unwrap();
            check(&done.body, count, cx);
            radii(&done.body, one(done.changes.faces.kept(cyl.id())), 4.);
            let target = done
                .body
                .edge(one(done.changes.edges.kept(rail.id())))
                .unwrap();
            for v in [target.start(), target.end()] {
                assert!((v.point() - pivot).cross(a.apply_vec(V::X)).length() < 1e-6);
            }
        }
    }
}

#[test]
fn a_side_rail_still_meets_its_neighbours_after_a_radius_change() {
    let omit = Some(V::Y);
    let count = 3;
    let doc = Document::default();
    let stop = Stop::new();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx_stopping(&doc, &stop);
    let b = rounded(omit, 2., cx);
    let wall = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().y + 10.).abs() < 1e-8))
        .unwrap();
    let side = b
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().y + 10.).abs() < 1e-8 && (v.point().z - 8.).abs() < 1e-8)
        })
        .unwrap();
    let cylinder = side.fins().find(|f| f.face != wall.id()).unwrap().face;
    let wall = wall.id();
    // Each target is absolute. Only the side and the cylinder are supplied.
    // The lid stays put, even on the way back after the radii have split.
    let mut ids = (wall, cylinder, side.id());
    let mut body = b.clone();
    for dy in [-0.73, -1.39, -1.12, -0.66] {
        let a = Affine::rotation(P::new(0., -10., -10.), V::X, -fmath::atan(dy / 18.)).unwrap();
        let h = fmath::hypot(18., dy);
        let r = 2. / (1. - dy / h);
        let k = r / 2.;
        let m = Affine::from_axes(
            V::X * k,
            V::Y * k,
            V::Z * k,
            P::new(0., -10. + dy + r * 18. / h + 8. * k, 10. - r - 8. * k),
        );
        let with = [
            (
                ids.0,
                b.face(wall).unwrap().surface().transformed(&a).unwrap().0,
            ),
            (
                ids.1,
                b.face(cylinder)
                    .unwrap()
                    .surface()
                    .transformed(&m)
                    .unwrap()
                    .0,
            ),
        ];
        let done = scx_offset::direct::replace_faces(&body, &with, cx).unwrap();
        ids = (
            one(done.changes.faces.kept(ids.0)),
            one(done.changes.faces.kept(ids.1)),
            one(done.changes.edges.kept(ids.2)),
        );
        check(&done.body, count, cx);
        for f in done.body.faces() {
            if let Surface::Cylinder(c) = f.surface() {
                let want = if f.id() == ids.1 { r } else { 2. };
                assert!((c.radius().mm() - want).abs() < 1e-8);
            }
        }
        let rail = done.body.edge(ids.2).unwrap();
        for v in [rail.start(), rail.end()] {
            assert!((v.point().y + 10. - dy).abs() < 1e-6 && (v.point().z - 8.).abs() < 1e-6);
        }
        body = done.body;
    }
}
