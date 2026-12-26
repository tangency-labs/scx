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
use scx_surface::{Cylinder, Surface, blend::Section};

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
    rounded_to(10., omit, radius, cx)
}

/// The block from -`half` to `half` along X and from -10 to 10 along Y and Z, its top edges
/// rounded but for the one towards `omit`.
fn rounded_to(half: f64, omit: Option<V>, radius: f64, cx: &mut Cx<'_>) -> Brep {
    let count = if omit.is_some() { 3 } else { 4 };
    let fr = Frame::new(P::new(-half, -10., -10.), V::Z, V::X).unwrap();
    let cube = scx_make::block(&fr, [2. * half, 20., 20.].map(Length::from_mm), cx)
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
                [e.start(), e.end()].iter().all(|v| {
                    let far = if axis == V::X { half } else { 10. };
                    (v.point() - P::ORIGIN).dot(axis) == far
                })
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

/// A block of 20 mm, its upright edges rounded by `upright` where that is not zero, then its top
/// edges towards -X, +Y and -Y rounded by `radius`.
fn three_sides(upright: f64, radius: f64, cx: &mut Cx<'_>) -> Brep {
    let fr = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
    let mut body = scx_make::block(&fr, [Length::from_mm(20.); 3], cx)
        .unwrap()
        .body;
    let mut round = |body: &Brep, edges: Vec<_>, r: f64, count: usize| {
        assert_eq!(edges.len(), count);
        let ask = BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let made = scx_blend::blend(body, &[ask], cx).unwrap();
        made.done.body.compact().0
    };
    let picked = |b: &Brep, on: &dyn Fn(P, P) -> bool| -> Vec<_> {
        b.edges()
            .filter(|e| on(e.start().point(), e.end().point()))
            .map(scx_brep::Edge::id)
            .collect()
    };
    if upright > 0. {
        let edges = picked(&body, &|a, b| (a - b).cross(V::Z).length() < 1e-9);
        body = round(&body, edges, upright, 4);
    }
    let edges = picked(&body, &|a, b| {
        [V::X * -1., V::Y, V::Y * -1.].iter().any(|&side| {
            [a, b].iter().all(|p| {
                (p.z - 10.).abs() < 1e-9 && ((*p - P::ORIGIN).dot(side) - 10.).abs() < 1e-9
            })
        })
    });
    round(&body, edges, radius, 3)
}

/// The plane whose outward normal is `out` at 10 mm from the middle, and the round towards -Y,
/// both moved by `by`.
fn moved_with_round(body: &Brep, out: V, radius: f64, by: V) -> [(FaceId, Surface); 2] {
    let to = Affine::from_axes(V::X, V::Y, V::Z, P::ORIGIN + by);
    let plane = body.faces().find(|f| {
        f.uses()
            .all(|u| ((u.edge().start().point() - P::ORIGIN).dot(out) - 10.).abs() < 1e-9)
    });
    let round = body.faces().find(|f| {
        matches!(f.surface(), Surface::Cylinder(c)
            if (c.radius().mm() - radius).abs() < 1e-9
                && c.frame().z().as_vec().cross(V::X).length() < 1e-9
                && c.frame().origin().y < 0.)
    });
    [plane.unwrap(), round.unwrap()].map(|f| (f.id(), f.surface().transformed(&to).unwrap().0))
}

fn volume(body: &Brep) -> f64 {
    let c = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let mut scratch = scx_brep::op::Scratch::new();
    scx_mass::volume(
        body,
        c,
        &mut scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn bored_lid(r: f64, cx: &mut Cx<'_>) -> Brep {
    let whole = three_sides(0., r, cx);
    let at = Frame::new(P::new(0., 0., -20.), V::Z, V::X).unwrap();
    let tool = scx_make::cylinder(&at, Length::from_mm(1.), Length::from_mm(40.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&whole, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
        .compact()
        .0
}

/// The bore is clear of the run. Moving the side with its round
/// must preserve the section of the two mitres.
#[test]
fn a_side_moves_with_its_round_beside_a_bored_lid() {
    use core::f64::consts::PI;
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let (r, out) = (2.5, 0.3);
    let b = bored_lid(r, cx);
    let with = moved_with_round(&b, V::Y * -1., r, V::Y * -out);
    let done = scx_offset::direct::replace_faces(&b, &with, cx).unwrap();
    let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    // The three rounds take their section along 20, 20 and 20.3 mm, less what two of them share
    // at each mitre: over a corner square of side r, the lesser of their two depths.
    let section = (1. - PI / 4.) * r * r;
    let shared = (5. / 3. - PI / 2.) * r * r * r;
    let want = 400. * (20. + out) - section * (60. + out) + 2. * shared - 20. * PI;
    let got = volume(&done.body);
    assert!((got - want).abs() < 1e-7, "{got} for {want}");
}

/// The bore lies inside the bounding box of the three rounds together,
/// outside all three individually. Name an end round along with the lid.
/// Both move normally to the lid, so the material gained is a full slice
/// of the drilled stock. The end round does not break away at its mitre.
#[test]
fn a_lid_moves_with_its_end_round_around_a_bore() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let r = 2.5;
    let body = bored_lid(r, cx);
    let before = volume(&body);
    for by in [-0.3, 0.3] {
        let mut with = moved_with_round(&body, V::Z, r, V::Z * by);
        for _ in 0..2 {
            let done = scx_offset::direct::replace_faces(&body, &with, cx).unwrap();
            let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
            assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
            let more = volume(&done.body) - before;
            assert!((more - by * (400. - core::f64::consts::PI)).abs() < 1e-7);
            for (id, target) in &with {
                let kept = done.changes.faces.kept(*id);
                assert!(!kept.is_empty());
                for &f in &kept {
                    let arrived = done.body.face(f).unwrap();
                    assert!(scx_surface::same_surface(
                        arrived.surface(),
                        target,
                        &arrived.bounding_box().unwrap(),
                        done.body.resolution()
                    ));
                }
            }
            with.reverse();
        }
    }
}

/// A separate piece of stock crosses the sharp edge that would
/// replace one round. It must still count even on a bent run.
#[test]
fn stock_at_one_round_stands_in_reach_of_the_run() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let r = 2.5;
    let whole = three_sides(0., r, cx);
    let at = Frame::new(P::new(-1., -10.1, 9.85), V::Z, V::X).unwrap();
    let stop = scx_make::block(&at, [2., 0.25, 0.25].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&whole, &stop, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let ids = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == r))
        .map(scx_brep::Face::id)
        .collect::<Vec<_>>();
    assert_eq!(ids.len(), 3);
    assert!(scx_local::stands_in_reach(&b, &ids));
}

/// Between rounded upright edges a round of the lid has others on both its supports, the lid and
/// the side, so no single run comes off with it. The lid rises with it, and the side moves with
/// it, as without a rebuilt run.
#[test]
fn a_round_between_upright_ones_moves_with_either_support() {
    use core::f64::consts::PI;
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let section = 400. - (4. - PI) * 49.;
    // The lid up by 0.2 mm: the block is taller by its section and the rounds are the same.
    // The side out by 0.3 mm: the upright rounds follow, and the lid's round towards -X is longer.
    for (radius, out, by) in [(1., V::Z, 0.2), (2.5, V::Y * -1., 0.3)] {
        let b = three_sides(7., radius, cx);
        let before = volume(&b);
        let with = moved_with_round(&b, out, radius, out * by);
        let done = scx_offset::direct::replace_faces(&b, &with, cx).unwrap();
        let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
        assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
        let more = if out == V::Z {
            by * section
        } else {
            by * 400. - by * (1. - PI / 4.) * radius * radius
        };
        let got = volume(&done.body) - before;
        assert!((got - more).abs() < 1e-6, "{got} for {more}");
    }
}

/// The side towards -Y goes out by 0.3 mm with its round, whose axis is asked for a little beside
/// the one that touches the side and the lid, and a little out of parallel with them. The two
/// add up at one end of the round: past the zone together, no body has a round that far off, and
/// within it the round is built touching both.
#[test]
fn a_round_asked_beside_its_contact_and_turned_keeps_to_one_zone() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let r = 4.;
    for half in [10., 900.] {
        let b = rounded_to(half, Some(V::X), r, cx);
        for (beside, turn) in [(9.99e-6, 9e-9), (4e-6, 5e-9)] {
            for sign in [1., -1.] {
                let mut with = moved_with_round(&b, V::Y * -1., r, V::Y * -0.3);
                let Surface::Cylinder(c) = &with[1].1 else {
                    panic!()
                };
                let o = P::new(0., -6.3, 6.) - V::Y * beside;
                let d = V::X + V::Y * (sign * turn);
                let at = Frame::new(o, d, V::Z).unwrap();
                with[1].1 = Surface::Cylinder(Cylinder::new(at, c.radius(), c.sense()).unwrap());
                let made = scx_offset::direct::replace_faces(&b, &with, cx);
                if beside > 5e-6 {
                    assert!(made.is_err(), "{half} {sign}");
                    continue;
                }
                let done = made.unwrap();
                check(&done.body, 3, cx);
                let round = one(done.changes.faces.kept(with[1].0));
                for u in done.body.face(round).unwrap().uses() {
                    let p = u.start().point();
                    let off = (p - o).cross(at.z().as_vec()).length() - r;
                    assert!(off.abs() <= 1e-5, "{half} {sign}: {off} at {p:?}");
                }
            }
        }
    }
}

/// The cylinder asked for is stored with its origin 2^65 or 2^66 mm away along its axis, on a
/// loop of rounds and on an open run, in either direction. Turned by 2^-27 the axis passes the
/// round one zone off or more, which is less than the origin's own rounding, and no body has
/// that round. With the axis along X the far origin changes nothing.
#[test]
fn a_round_asked_from_a_far_origin_is_measured_where_it_lies() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let (r, up) = (4., 0.3);
    let turn = fmath::powi(2., -27);
    for omit in [None, Some(V::X)] {
        let b = rounded(omit, r, cx);
        let count = if omit.is_some() { 3 } else { 4 };
        for far in [fmath::powi(2., 65), fmath::powi(2., 66)] {
            for way in [1., -1.] {
                for turned in [turn, -turn, 0.] {
                    let mut with = moved_with_round(&b, V::Z, r, V::Z * up);
                    let Surface::Cylinder(c) = &with[1].1 else {
                        panic!()
                    };
                    let h = far * way;
                    let o = P::new(h, -6., h * turned + 6. + up);
                    let at = Frame::new(o, V::X + V::Z * turned, V::Z).unwrap();
                    with[1].1 =
                        Surface::Cylinder(Cylinder::new(at, c.radius(), c.sense()).unwrap());
                    // The height at which the stored axis passes x = 0, both terms exact.
                    let passes = o.z - h * turned;
                    let made = scx_offset::direct::replace_faces(&b, &with, cx);
                    if turned != 0. {
                        let miss = (passes - 6. - up).abs();
                        assert!(miss > 1.2e-5 && miss < 5e-5, "{miss}");
                        assert!(made.is_err(), "{omit:?} {h:e} {turned:e}: {miss}");
                        continue;
                    }
                    let done = made.unwrap();
                    check(&done.body, count, cx);
                    let round = one(done.changes.faces.kept(with[1].0));
                    for u in done.body.face(round).unwrap().uses() {
                        let p = u.start().point();
                        let miss = (p - P::new(p.x, -6., 6. + up)).length() - r;
                        assert!(miss.abs() < 1e-9, "{miss} at {p:?}");
                    }
                }
            }
        }
    }
}
