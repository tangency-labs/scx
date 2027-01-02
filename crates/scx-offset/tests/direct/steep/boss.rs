// Written for solidcorex. Apache-2.0.
//! #741: the top runs out on the deck of a plate, not on the bottom of the solid.

use super::*;
use scx_brep::op::{Event, Trace};
use scx_local::{AtPlate, DraftAngle, draft_faces_with, move_faces_with};
use scx_num::error::ErrorKind;

const PLATE: f64 = 30. * 24. * 4.;

/// The boss stands inside the plate, away from all four edges.
fn on_plate(boss: &Brep, cx: &mut Cx<'_>) -> (Brep, FaceId, FaceId) {
    let plate = scx_make::block(&frame(-8., -6., -4.), [mm(30.), mm(24.), mm(4.)], cx).unwrap();
    let b = scx_boolean::boolean(&plate.body, boss, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let deck = b.faces().find(|f| f.loops().len() == 2).unwrap().id();
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 0.))
        .unwrap()
        .id();
    (b, lid, deck)
}

fn area(b: &Brep, id: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(id).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Check the plate by its original ids, independently of the volume. A
/// through cut can give the right sloping face but shorten a plate wall.
fn plate_kept(before: &Brep, after: &Brep, deck: FaceId, foot: f64) {
    let deck_now = after.face(deck).unwrap();
    assert_eq!(deck_now.loops().len(), 2);
    assert_eq!(
        deck_now.loops().next().unwrap().record(),
        before.face(deck).unwrap().loops().next().unwrap().record()
    );
    close(area(after, deck), 30. * 24. - foot);
    let mut count = 0;
    for f in before
        .faces()
        .filter(|f| f.uses().any(|u| u.start().point().z < -1.))
    {
        count += 1;
        assert_eq!(after.face(f.id()).unwrap().record(), f.record());
        close(area(after, f.id()), area(before, f.id()));
        for u in f.uses() {
            assert_eq!(
                after.edge(u.edge().id()).unwrap().geometry(),
                u.edge().geometry()
            );
            assert_eq!(
                after.vertex(u.start().id()).unwrap().point(),
                u.start().point()
            );
        }
    }
    assert_eq!(count, 5);
}

#[test]
fn the_turned_or_drafted_lid_stops_on_the_plate() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        let east = side(&b, Vec3::X);
        let neutral = Plane::new(Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap());
        for degrees in [30_f64, 44.99, 45., 45.01, 60., 89.9] {
            let angle = degrees.to_radians();
            let slope = fmath::tan(angle);
            let clipped = degrees >= 45.;
            let foot = if clipped { 10. / slope } else { 10. };
            let far = if clipped { 0. } else { 10. - slope * foot };
            let added = 10. * foot * (10. + far) / 2.;
            let turned = move_faces_with(&b, &[lid], turn(0., angle), AtPlate::Stop, cx).unwrap();
            let drafted = draft_faces(
                &b,
                &[lid],
                &neutral,
                UnitVec3::X,
                DraftAngle::FromPull(angle),
                cx,
            )
            .unwrap();
            for done in [turned, drafted.kind()] {
                let out = &done.body;
                solid(out, if clipped { 10 } else { 11 }, PLATE + added, cx);
                plate_kept(&b, out, deck, 10. * foot);
                close(area(out, lid), 10. * foot / fmath::cos(angle));
                assert_eq!(done.changes.faces.kept(deck), [deck]);
                assert_eq!(done.changes.faces.kept(lid), [lid]);
                assert_eq!(out.edges().len(), if clipped { 21 } else { 24 });
                assert_eq!(out.vertices().len(), if clipped { 14 } else { 16 });
                let rim = out.face(deck).unwrap().loops().nth(1).unwrap();
                assert_eq!(rim.len(), 4);
                let mut found = 0;
                for u in rim.uses() {
                    let p = u.start().point();
                    close(p.z, 0.);
                    close(p.x, if p.x < foot / 2. { 0. } else { foot });
                    close(p.y, if p.y < 5. { 0. } else { 10. });
                    if u.edge().fins().any(|f| f.face == lid) {
                        found += 1;
                        close(p.x, foot);
                        close(u.end().point().x, foot);
                    }
                }
                assert_eq!(found, usize::from(clipped));
                if clipped {
                    assert_eq!(done.changes.faces.removed, [east]);
                    assert!(out.face(east).is_none());
                    let mut lost = done
                        .report
                        .warnings
                        .iter()
                        .filter(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }));
                    let warning = lost.next().unwrap();
                    assert!(lost.next().is_none());
                    assert_eq!(warning.entity, Entity::Face(east));
                    let WarningKind::FaceUsedUp {
                        at, clear, others, ..
                    } = warning.kind
                    else {
                        panic!("missing closure")
                    };
                    let [x, y, z] = at.map(Mm::mm);
                    close(x, foot);
                    close(y, 5.);
                    close(z, 0.);
                    close(clear.unwrap().mm(), 10. - foot);
                    assert_eq!(others, 0);
                } else {
                    assert!(done.changes.faces.removed.is_empty());
                    close(area(out, east), 10. * far);
                }
            }
        }
    });
}

/// A non-square foot and a hinge along the other edge, in a turned frame.
#[test]
fn the_limit_follows_the_boss_and_not_the_plate() {
    both(|_, _, cx| {
        let boss = scx_make::block(&frame(0., 0., 0.), [mm(12.), mm(6.), mm(8.)], cx).unwrap();
        let (b, lid, deck) = on_plate(&boss.body, cx);
        let map = Affine::translation(Vec3::new(37., -50., 17.))
            * Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.73).unwrap();
        let mut d = b.edit();
        d.transform(&map, cx.doc).unwrap();
        let b = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
        let x = map.apply_vec(Vec3::X);
        let y = map.apply_vec(Vec3::Y);
        let hinge = map.apply(Point3::new(0., 0., 8.));
        let plane = Plane::new(Frame::new(hinge, y, x).unwrap());
        for slope in [1., 8. / 6., 2.] {
            let angle = fmath::atan(slope);
            let by = Motion::Rotate {
                point: hinge,
                axis: (-x).normalized().unwrap(),
                angle,
            };
            let turned = move_faces_with(&b, &[lid], by, AtPlate::Stop, cx).unwrap();
            let draft = draft_faces(
                &b,
                &[lid],
                &plane,
                y.normalized().unwrap(),
                DraftAngle::FromPull(angle),
                cx,
            )
            .unwrap();
            let length = (8. / slope).min(6.);
            for done in [turned, draft.kind()] {
                let volume = PLATE + 12. * length * (8. - 0.5 * slope * length);
                solid(
                    &done.body,
                    if slope < 8. / 6. { 11 } else { 10 },
                    volume,
                    cx,
                );
                close(area(&done.body, deck), 720. - 12. * length);
            }
        }
    });
}

/// Both ways of tilting `lid` about the line through `at` along Y, by `angle`, each as `mode` says.
fn tilt(
    b: &Brep,
    lid: FaceId,
    (at, angle): (Point3, f64),
    mode: AtPlate,
    cx: &mut Cx<'_>,
) -> [Result<Done<Moved>, LocalError>; 2] {
    let by = Motion::Rotate {
        point: at,
        axis: UnitVec3::Y,
        angle,
    };
    let neutral = Plane::new(Frame::new(at, Vec3::X, Vec3::Y).unwrap());
    let drafted = draft_faces_with(
        b,
        &[lid],
        &neutral,
        (UnitVec3::X, DraftAngle::FromPull(angle)),
        mode,
        cx,
    );
    [
        move_faces_with(b, &[lid], by, mode, cx),
        drafted.map(Done::kind),
    ]
}

/// What a tilt at `slope` over the foot from 0 to 10 leaves over the plate's face and takes out from
/// under it, the plate 4 thick, where the plane is `top` over the face at x = 0. Per mm of width.
fn areas(top: f64, slope: f64) -> [f64; 2] {
    let over = |h: f64, long: f64| {
        let far = h - slope * long;
        if h <= 0. {
            0.
        } else if far >= 0. {
            0.5 * (h + far) * long
        } else {
            0.5 * h * h / slope
        }
    };
    // Kept of the column from 4 below the face up.
    [over(top, 10.), 40. - (over(top + 4., 10.) - over(top, 10.))]
}

/// The hinge on the block's edge, a hair and 3 mm beside it, over its middle: one meaning each.
#[test]
fn each_choice_means_one_thing_wherever_the_hinge_is() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        for (x, degrees) in [
            (0., 60_f64),
            (-1e-9, 60.),
            (-1e-6, 60.),
            (-1e-3, 60.),
            (1e-6, 60.),
            (0., 50.),
            (5., 70.),
            (-3., 45.),
        ] {
            let angle = degrees.to_radians();
            let slope = fmath::tan(angle);
            let [added, cut] = areas(10. + slope * x, slope);
            let at = (Point3::new(x, 0., 10.), angle);
            for done in tilt(&b, lid, at, AtPlate::Stop, cx) {
                let out = done.unwrap().body;
                close(valid(&out, cx), PLATE + 10. * added);
                assert_eq!(out.faces().len(), 10);
                assert_eq!(out.face(deck).unwrap().loops().len(), 2);
            }
            for done in tilt(&b, lid, at, AtPlate::CutIn, cx) {
                let done = done.unwrap();
                close(valid(&done.body, cx), PLATE + 10. * (added - cut));
                // The top can be followed, as one face.
                let [top] = done.changes.faces.kept(lid)[..] else {
                    panic!("{x}: {:?}", done.changes.faces)
                };
                assert!(done.body.face(top).is_some());
            }
        }
        let volume = |done: Done<Moved>, cx: &mut Cx<'_>| valid(&done.body, cx);
        let of = |x: f64, degrees: f64| (Point3::new(x, 0., 10.), degrees.to_radians());
        for (at, cut, stop) in [
            (of(0., 60.), 3_045.803, 3_168.675),
            (of(-3., 45.), 3_080., 3_125.),
        ] {
            for (mode, want) in [(AtPlate::CutIn, cut), (AtPlate::Stop, stop)] {
                for done in tilt(&b, lid, at, mode, cx) {
                    assert!((volume(done.unwrap(), cx) - want).abs() < 1e-3);
                }
            }
            // A move starts with cutting in, a draft with stopping.
            let by = turn(at.0.x, at.1);
            let moved = move_faces(&b, &[lid], by, cx).unwrap();
            assert!((volume(moved, cx) - cut).abs() < 1e-3);
            let neutral = Plane::new(Frame::new(at.0, Vec3::X, Vec3::Y).unwrap());
            let drafted = draft_faces(
                &b,
                &[lid],
                &neutral,
                UnitVec3::X,
                DraftAngle::FromPull(at.1),
                cx,
            )
            .unwrap();
            assert!((valid(&drafted.body, cx) - stop).abs() < 1e-3);
        }
        // Straight down is no tilt: it cuts in.
        let by = Motion::Translate(Vec3::Z * -12.);
        let done = direct::move_faces(&b, &[lid], by, cx).unwrap();
        close(volume(done, cx), 2_680.);
    });
}

/// Turned over and far from the origin, the answers are the same.
#[test]
fn a_turned_body_far_off_is_cut_or_stopped_alike() {
    both(|cube, _, cx| {
        let (b, lid, _) = on_plate(cube, cx);
        let map = Affine::translation(Vec3::new(1e3, -700., 300.))
            * Affine::rotation(Point3::ORIGIN, Vec3::new(3., -5., 8.), 1.9).unwrap();
        let mut d = b.edit();
        d.transform(&map, cx.doc).unwrap();
        let b = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
        // Down along X, and the other way about.
        for (x, axis, angle) in [
            (0., Vec3::Y, 60_f64),
            (10., -Vec3::Y, 60.),
            (13., -Vec3::Y, 45.),
        ] {
            let by = Motion::Rotate {
                point: map.apply(Point3::new(x, 0., 10.)),
                axis: map.apply_vec(axis).normalized().unwrap(),
                angle: angle.to_radians(),
            };
            let slope = fmath::tan(angle.to_radians());
            let beside = if x > 10. { x - 10. } else { 0. };
            let [added, cut] = areas(10. - slope * beside, slope);
            for (mode, area) in [(AtPlate::Stop, added), (AtPlate::CutIn, added - cut)] {
                let done = move_faces_with(&b, &[lid], by, mode, cx).unwrap();
                let got = valid(&done.body, cx);
                assert!(
                    (got - PLATE - 10. * area).abs() < 1e-6,
                    "{x} {mode:?} {got}"
                );
            }
        }
    });
}

/// The block's end over the plate, its foot closed: only the plate is left, as it was before.
fn plate_alone(done: &Done<Moved>, walls: usize, volume: f64, deck: FaceId, cx: &mut Cx<'_>) {
    assert!((valid(&done.body, cx) - volume).abs() < 1e-3);
    assert_eq!(done.changes.faces.removed.len(), walls + 1);
    assert_eq!(done.changes.faces.kept(deck), [deck]);
    let used = |w: &&Warning| matches!(w.kind, WarningKind::FaceUsedUp { .. });
    assert!(done.report.warnings.iter().any(|w| used(&w)));
}

/// At 45 degrees about x = -10 the near edge alone meets the plate, and past it the whole top is
/// below. The block goes and the plate is whole. A sliver thinner than the resolution goes too.
#[test]
fn a_block_with_nothing_left_goes_and_the_plate_is_whole() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        let angle = 45_f64.to_radians();
        for x in [-10., -11., -50.] {
            for done in tilt(&b, lid, (Point3::new(x, 0., 10.), angle), AtPlate::Stop, cx) {
                let done = done.unwrap();
                plate_alone(&done, 4, PLATE, deck, cx);
                assert_eq!(done.body.faces().len(), 6);
                assert_eq!(done.body.edges().len(), 12);
                assert_eq!(done.body.vertices().len(), 8);
            }
        }
        for (left, gone) in [(1e-6, true), (9e-6, true), (1e-3, false)] {
            let at = Point3::new(left - 10., 0., 10.);
            for done in tilt(&b, lid, (at, angle), AtPlate::Stop, cx) {
                let done = done.unwrap();
                assert_eq!(done.body.faces().len(), if gone { 6 } else { 10 });
                let said = |w: &Warning| matches!(w.kind, WarningKind::FeatureRemoved { .. });
                assert_eq!(done.report.warnings.iter().any(said), gone);
            }
        }
    });
}

fn prism(at: &[[f64; 2]], z: [f64; 2], cx: &mut Cx<'_>) -> Brep {
    let from = at.iter().map(|&[x, y]| Point2::new(x, y));
    let sides = from
        .clone()
        .zip(from.cycle().skip(1))
        .map(|(a, b)| Segment::line(a, b))
        .collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(z[0]), mm(z[1]));
    scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body
}

fn slab(cx: &mut Cx<'_>) -> Brep {
    prism(
        &[[-8., -6.], [22., -6.], [22., 18.], [-8., 18.]],
        [-4., 0.],
        cx,
    )
}

/// The plate and its neighbours, by id and by history. The picked block
/// alone has vertices at z = 10. Its foot alone can change on the deck.
fn neighbour_kept(b: &Brep, done: &Done<Moved>, deck: FaceId, neighbours: usize) {
    let after = &done.body;
    assert_eq!(done.changes.faces.kept(deck), [deck]);
    let now = after.face(deck).unwrap();
    assert_eq!(now.loops().len(), 2 + neighbours);
    let mut kept = 0;
    for lp in b.face(deck).unwrap().loops() {
        if lp.index() == 0 || lp.len() == 1 || lp.uses().all(|u| u.start().point().x > 10.) {
            assert_eq!(now.loops().nth(lp.index()).unwrap().record(), lp.record());
            kept += 1;
        }
    }
    assert_eq!(kept, 1 + neighbours);
    let mut count = 0;
    for f in b.faces() {
        if f.id() == deck || f.uses().any(|u| (u.start().point().z - 10.).abs() < 1e-8) {
            continue;
        }
        count += 1;
        assert_eq!(done.changes.faces.kept(f.id()), [f.id()]);
        assert_eq!(after.face(f.id()).unwrap().record(), f.record());
        for u in f.uses() {
            let (e, v) = (u.edge(), u.start());
            assert_eq!(done.changes.edges.kept(e.id()), [e.id()]);
            assert_eq!(after.edge(e.id()).unwrap().geometry(), e.geometry());
            assert_eq!(done.changes.vertices.kept(v.id()), [v.id()]);
            assert_eq!(after.vertex(v.id()).unwrap().point(), v.point());
        }
    }
    assert_eq!(count, b.faces().len() - 6);
}

fn check_neighbours(
    b: &Brep,
    deck: FaceId,
    neighbours: usize,
    bare: f64,
    opening: f64,
    cx: &mut Cx<'_>,
) {
    let lid = top(b);
    let east = side(b, Vec3::X);
    close(valid(b, cx), bare + 1000.);
    for degrees in [44.99_f64, 45., 45.01, 60.] {
        let angle = degrees.to_radians();
        let slope = fmath::tan(angle);
        let [added, _] = areas(10., slope);
        let at = (Point3::new(0., 0., 10.), angle);
        for done in tilt(b, lid, at, AtPlate::Stop, cx) {
            let done = done.unwrap();
            close(valid(&done.body, cx) - bare, 10. * added);
            close(
                area(&done.body, deck),
                720. - opening - 10. * (10. / slope).min(10.),
            );
            assert_eq!(done.changes.faces.kept(lid), [lid]);
            if degrees >= 45. {
                assert_eq!(done.changes.faces.removed, [east]);
                let lost: Vec<_> = done
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }))
                    .map(|w| w.entity)
                    .collect();
                assert_eq!(lost, [Entity::Face(east)]);
            } else {
                assert!(done.changes.faces.removed.is_empty());
            }
            neighbour_kept(b, &done, deck, neighbours);
        }
    }
}

#[test]
fn the_foot_that_changes_is_the_one_below_the_picked_top() {
    use scx_boolean::{BooleanOp::Subtract, BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let plate = slab(cx);
        let square = [[15., 0.], [18., 0.], [18., 3.], [15., 3.]];
        let hole = prism(&square, [-9., 9.], cx);
        let post = prism(&square, [0., 12.], cx);
        let holed = boolean(&plate, &hole, Subtract, cx).unwrap().body;
        let raised = boolean(&plate, &post, Union, cx).unwrap().body;
        // The hole clears the corner, though both its x and y ranges overlap the foot.
        let centre = Point3::new(12.5, 12.5, -9.);
        let at = Frame::new(centre, Vec3::Z, -Vec3::X - Vec3::Y).unwrap();
        let drill = scx_make::cylinder(&at, mm(3.), mm(18.), cx).unwrap();
        let round = boolean(&plate, &drill.body, Subtract, cx).unwrap().body;
        let circle = 9. * core::f64::consts::PI;
        for (base, bare, opening) in [
            (&holed, PLATE - 36., 9.),
            (&raised, PLATE + 108., 9.),
            (&round, PLATE - 4. * circle, circle),
        ] {
            let b = boolean(base, cube, Union, cx).unwrap().body;
            let lid = top(&b);
            let deck = b.faces().find(|f| f.loops().len() == 3).unwrap().id();
            check_neighbours(&b, deck, 1, bare, opening, cx);
            // Swap the two inner loops of exactly the same solid.
            let mut d = b.edit();
            d.edit_face(deck, |f| f.loops.swap(1, 2)).unwrap();
            let swapped = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
            let at = (Point3::new(0., 0., 10.), 60_f64.to_radians());
            for done in tilt(&swapped, lid, at, AtPlate::Stop, cx) {
                let done = done.unwrap();
                close(valid(&done.body, cx) - bare, 500. / 3_f64.sqrt());
                neighbour_kept(&swapped, &done, deck, 1);
            }
        }
    });
}

/// A rectangle 3 by 8 whose long side stands 0.5 from the corner (10, 10) of the foot, square to the
/// direction `degrees` there. Its box overlaps the foot's both ways and so do the two along the foot's own
/// sides: only its own side parts the two.
fn beside_the_corner(degrees: f64) -> [[f64; 2]; 4] {
    let (x, y) = (
        fmath::cos(degrees.to_radians()),
        fmath::sin(degrees.to_radians()),
    );
    [[0.5, -4.], [3.5, -4.], [3.5, 4.], [0.5, 4.]]
        .map(|[out, along]| [10. + x * out - y * along, 10. + y * out + x * along])
}

/// A neighbour at an angle to the picked block, as a post and as a hole.
#[test]
fn a_neighbour_turned_to_the_boss_is_kept_too() {
    use scx_boolean::{BooleanOp::Subtract, BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let plate = slab(cx);
        for turned in [30., 45., 60.] {
            let at = beside_the_corner(turned);
            for (z, op, net) in [([0., 7.], Union, 168.), ([-9., 9.], Subtract, -96.)] {
                let other = prism(&at, z, cx);
                let base = boolean(&plate, &other, op, cx).unwrap().body;
                let b = boolean(&base, cube, Union, cx).unwrap().body;
                let lid = top(&b);
                let deck = b.faces().find(|f| f.loops().len() == 3).unwrap().id();
                for degrees in [45_f64, 60.] {
                    let angle = degrees.to_radians();
                    let [added, _] = areas(10., fmath::tan(angle));
                    let hinge = (Point3::new(0., 0., 10.), angle);
                    for done in tilt(&b, lid, hinge, AtPlate::Stop, cx) {
                        let done = done.unwrap();
                        close(valid(&done.body, cx), PLATE + net + 10. * added);
                        assert_eq!(done.changes.faces.kept(deck), [deck]);
                        let now = done.body.face(deck).unwrap();
                        assert_eq!(now.loops().len(), 3);
                        let foot = 10. * 10. / fmath::tan(angle);
                        close(area(&done.body, deck), 720. - 24. - foot);
                    }
                }
            }
        }
    });
}

/// A through hole of radius 1 in the plate, before the block is put on it.
fn drill_plate(plate: &Brep, x: f64, y: f64, cx: &mut Cx<'_>) -> Brep {
    let drill = scx_make::cylinder(&frame(x, y, -9.), mm(1.), mm(18.), cx).unwrap();
    scx_boolean::boolean(plate, &drill.body, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// All six orders of the three inner loops. With two holes, also swap
/// their exits independently: the order on one face says nothing about the other.
fn check_orders(b: &Brep, bare: f64, opening: f64, cx: &mut Cx<'_>) {
    let deck = b.faces().find(|f| f.loops().len() == 4).unwrap().id();
    let underside = b
        .faces()
        .find(|f| f.loops().len() == 3)
        .map(scx_brep::Face::id);
    for first in 1..=3 {
        for reverse in [false, true] {
            for swap_exits in [None].into_iter().chain(underside.map(Some)) {
                let mut d = b.edit();
                d.edit_face(deck, |f| {
                    f.loops.swap(1, first);
                    if reverse {
                        f.loops.swap(2, 3);
                    }
                })
                .unwrap();
                if let Some(bottom) = swap_exits {
                    d.edit_face(bottom, |f| f.loops.swap(1, 2)).unwrap();
                }
                let permuted = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
                check_neighbours(&permuted, deck, 2, bare, opening, cx);
            }
        }
    }
}

#[test]
fn the_slope_stops_between_two_holes() {
    use core::f64::consts::PI;
    use scx_boolean::{BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let left = drill_plate(&slab(cx), -4., 5., cx);
        let holes = drill_plate(&left, 16., 5., cx);
        let b = boolean(&holes, cube, Union, cx).unwrap().body;
        check_orders(&b, PLATE - 8. * PI, 2. * PI, cx);
    });
}

#[test]
fn the_slope_stops_between_a_hole_and_a_boss() {
    use core::f64::consts::PI;
    use scx_boolean::{BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let left = drill_plate(&slab(cx), -4., 5., cx);
        let post = prism(&[[15., 0.], [18., 0.], [18., 3.], [15., 3.]], [0., 4.], cx);
        let mixed = boolean(&left, &post, Union, cx).unwrap().body;
        let b = boolean(&mixed, cube, Union, cx).unwrap().body;
        check_orders(&b, PLATE - 4. * PI + 36., PI + 9., cx);
    });
}

/// The bore and a square hole turned 30 degrees, on a body turned over and far off, the underside
/// read either way round: the same volume. A blind pocket from below, or a third hole, is refused by name.
#[test]
fn a_square_hole_and_a_bore_stay_beside_the_slope_wherever_the_body_is() {
    use core::f64::consts::PI;
    use scx_boolean::{BooleanOp::Subtract, BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let drilled = drill_plate(&slab(cx), -4., 5., cx);
        let square = prism(&beside_the_corner(30.), [-9., 9.], cx);
        let plate = boolean(&drilled, &square, Subtract, cx).unwrap().body;
        let b = boolean(&plate, cube, Union, cx).unwrap().body;
        let lid = top(&b);
        let under = b.faces().find(|f| f.loops().len() == 3).unwrap().id();
        let angle = 60_f64.to_radians();
        let want = PLATE - 4. * PI - 96. + 500. / 3_f64.sqrt();
        for swap in [false, true] {
            for (shift, by) in [(Vec3::ZERO, 0.), (Vec3::new(1e3, -700., 300.), 1.9)] {
                let map = Affine::translation(shift)
                    * Affine::rotation(Point3::ORIGIN, Vec3::new(3., -5., 8.), by).unwrap();
                let mut d = b.edit();
                if swap {
                    d.edit_face(under, |f| f.loops.swap(1, 2)).unwrap();
                }
                d.transform(&map, cx.doc).unwrap();
                let b = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
                let turn = Motion::Rotate {
                    point: map.apply(Point3::new(0., 0., 10.)),
                    axis: map.apply_vec(Vec3::Y).normalized().unwrap(),
                    angle,
                };
                let done = move_faces_with(&b, &[lid], turn, AtPlate::Stop, cx).unwrap();
                let got = valid(&done.body, cx);
                assert!(
                    (got - want).abs() < 1e-5,
                    "{shift:?} {swap}: {got}, not {want}"
                );
            }
        }
        let pocket = prism(
            &[[14., 14.], [17., 14.], [17., 17.], [14., 17.]],
            [-9., -2.],
            cx,
        );
        let dented = boolean(&b, &pocket, Subtract, cx).unwrap().body;
        let thrice = drill_plate(&b, 16., -3., cx);
        for b in [&dented, &thrice] {
            let lid = top(b);
            for done in tilt(b, lid, (Point3::new(0., 0., 10.), angle), AtPlate::Stop, cx) {
                let named = LocalCause::Move(MoveUnsupported::StopAtPlate { face: lid });
                assert_eq!(done.err(), Some(LocalError::Unsupported(named)));
            }
        }
    });
}

/// The underside's first outer edge in `pieces` equal parts, on a body nobody has read yet.
fn cut_under(b: &Brep, pieces: u32, cx: &Cx<'_>) -> Brep {
    let low = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z < -3.);
    let under = b.faces().find(low).unwrap();
    let edge = under.loops().next().unwrap().uses().next().unwrap().edge();
    let scx_brep::EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("no curve")
    };
    let (from, to) = (interval.min(), interval.max());
    let at = (1..pieces).map(|i| from + (to - from) * f64::from(i) / f64::from(pieces));
    let mut d = b.edit();
    d.split_edge_at(edge.id(), &at.collect::<Vec<_>>()).unwrap();
    d.finish(cx.doc).map_err(|u| u.cause).unwrap().0
}

/// An underside of many edges is turned away by its size: no table of its uses is built under any
/// grant, and the boss read ends at the same one with 64 edges there as with 2,048.
#[test]
fn an_underside_of_many_edges_is_not_gone_through() {
    use scx_boolean::{BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let one = drill_plate(&slab(cx), -4., 5., cx);
        let two = drill_plate(&one, 16., 5., cx);
        for plate in [&one, &two] {
            let whole = boolean(plate, cube, Union, cx).unwrap().body;
            let lid = top(&whole);
            let short = LocalError::from(MoveUnsupported::ClipBudget { face: lid });
            let named = LocalError::from(MoveUnsupported::StopAtPlate { face: lid });
            // As before there was a choice past an end: that one reads no ends first.
            let how =
                scx_local::MoveOptions::from(AtPlate::Stop).past_end(scx_local::PastEnd::AsBefore);
            let by = turn(0., 60_f64.to_radians());
            let asked = |pieces: u32, grant: u64, stop: &Stop| {
                let b = cut_under(&whole, pieces, cx);
                assert!(!b.has_use_tables());
                let mut own = PlainCx::with_budget(grant);
                let got = move_faces_with(&b, &[lid], by, how, &mut own.cx_stopping(cx.doc, stop));
                assert!(!b.has_use_tables(), "{pieces} edges, a grant of {grant}");
                got.err().unwrap()
            };
            let go = Stop::new();
            let ends = [64, 2048].map(|pieces| {
                let read = (0..200).find(|&grant| asked(pieces, grant, &go) != short);
                let read = read.unwrap();
                // Past the boss read the next method runs short, and never says it refuses.
                assert!(asked(pieces, read, &go).spent());
                assert_eq!(asked(pieces, 1 << 32, &go), named);
                read
            });
            assert_eq!(ends[0], ends[1]);
            let halt = Stop::new();
            halt.set();
            assert_eq!(asked(64, 1 << 32, &halt), LocalError::Stopped);
        }
    });
}

/// At x = 10 / tan(60°) the edge of the slope crosses the opening at
/// y = 0, and in the second case another one at y = 10.
#[test]
fn one_or_both_holes_under_the_slope_refuse_in_either_order() {
    use scx_boolean::{BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let one = drill_plate(&slab(cx), 6., -0.5, cx);
        for (x, y) in [(16., 5.), (6., 10.5)] {
            let two = drill_plate(&one, x, y, cx);
            let original = boolean(&two, cube, Union, cx).unwrap().body;
            // Each obstructing hole opens into the foot. The underside
            // still has both exits, even when the deck has a single inner loop.
            let mut d = original.edit();
            let pairs = original.faces().filter(|f| f.loops().len() == 3);
            assert_eq!(pairs.clone().count(), if y > 10. { 1 } else { 2 });
            for f in pairs {
                d.edit_face(f.id(), |f| f.loops.swap(1, 2)).unwrap();
            }
            let swapped = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
            for b in [&original, &swapped] {
                close(valid(b, cx), PLATE - 8. * core::f64::consts::PI + 1000.);
                let lid = top(b);
                let at = (Point3::new(0., 0., 10.), 60_f64.to_radians());
                for done in tilt(b, lid, at, AtPlate::Stop, cx) {
                    let named = LocalCause::Move(MoveUnsupported::StopAtPlate { face: lid });
                    assert_eq!(done.err(), Some(LocalError::Unsupported(named)));
                }
            }
        }
    });
}

/// Two other bosses stay out of scope. [`AtPlate::CutIn`] makes the tilt.
#[test]
fn two_neighbours_are_refused_by_name_when_both_are_bosses() {
    use scx_boolean::{BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let mut b = boolean(&slab(cx), cube, Union, cx).unwrap().body;
        for x in [12., 17.] {
            let post = prism(
                &[[x, 0.], [x + 3., 0.], [x + 3., 3.], [x, 3.]],
                [0., 4.],
                cx,
            );
            b = boolean(&b, &post, Union, cx).unwrap().body;
        }
        let lid = top(&b);
        let slope = fmath::tan(60_f64.to_radians());
        let [added, cut] = areas(10., slope);
        let at = (Point3::new(0., 0., 10.), 60_f64.to_radians());
        for done in tilt(&b, lid, at, AtPlate::Stop, cx) {
            let named = LocalCause::Move(MoveUnsupported::StopAtPlate { face: lid });
            assert_eq!(done.err(), Some(LocalError::Unsupported(named)));
        }
        for done in tilt(&b, lid, at, AtPlate::CutIn, cx) {
            close(
                valid(&done.unwrap().body, cx),
                PLATE + 72. + 10. * (added - cut),
            );
        }
    });
}

/// The square opening used to rule out stopping. Keep the cut-in and
/// whole-block removal checks on this same plate as well.
#[test]
fn the_choice_at_a_plate_with_a_through_hole() {
    use scx_boolean::{BooleanOp::Subtract, BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let plate = slab(cx);
        let hole = prism(&[[15., 0.], [18., 0.], [18., 3.], [15., 3.]], [-9., 9.], cx);
        let holed = boolean(&plate, &hole, Subtract, cx).unwrap().body;
        let bare = PLATE - 36.;
        let b = boolean(&holed, cube, Union, cx).unwrap().body;
        let lid = top(&b);
        let deck = b.faces().find(|f| f.loops().len() == 3).unwrap().id();
        for x in [0., -1e-6, -3.] {
            let angle = 60_f64.to_radians();
            let slope = fmath::tan(angle);
            let [added, cut] = areas(10. + x * slope, slope);
            assert!(cut > 0.);
            let at = (Point3::new(x, 0., 10.), angle);
            for (mode, net) in [(AtPlate::Stop, added), (AtPlate::CutIn, added - cut)] {
                for done in tilt(&b, lid, at, mode, cx) {
                    close(valid(&done.unwrap().body, cx) - bare, 10. * net);
                }
            }
        }
        let at = (Point3::new(-11., 0., 10.), 45_f64.to_radians());
        for done in tilt(&b, lid, at, AtPlate::Stop, cx) {
            plate_alone(&done.unwrap(), 4, bare, deck, cx);
        }
    });
}

/// At x = 10 the lower block just shares a side with the picked block.
/// With a hole from x = 3 to x = 7 the slope runs out over the opening:
/// the line x = 10 / tan(60°) crosses the unsupported part of the foot.
#[test]
fn a_shared_side_or_an_opening_under_the_slope_is_refused_by_name() {
    use scx_boolean::{BooleanOp::Subtract, BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let plate = slab(cx);
        let post = prism(&[[10., 2.], [14., 2.], [14., 8.], [10., 8.]], [0., 4.], cx);
        let hole = prism(&[[3., 7.], [7., 7.], [7., 14.], [3., 14.]], [-9., 9.], cx);
        let raised = boolean(&plate, &post, Union, cx).unwrap().body;
        let holed = boolean(&plate, &hole, Subtract, cx).unwrap().body;
        for (base, volume) in [(&raised, PLATE + 96.), (&holed, PLATE - 112.)] {
            let b = boolean(base, cube, Union, cx).unwrap().body;
            close(valid(&b, cx), volume + 1000.);
            let lid = top(&b);
            let at = (Point3::new(0., 0., 10.), 60_f64.to_radians());
            for done in tilt(&b, lid, at, AtPlate::Stop, cx) {
                let named = LocalCause::Move(MoveUnsupported::StopAtPlate { face: lid });
                assert_eq!(done.err(), Some(LocalError::Unsupported(named)));
            }
        }
    });
}

/// Blocks and plates the clip does not take: a block with three walls, a
/// block flush with the plate's side. Stopping is refused by name, never cut in, and the refusal
/// does not hang on the hinge's place. Only the flush one cannot be cut in either.
#[test]
fn what_stopping_does_not_take_is_refused_by_name() {
    use scx_boolean::{BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let plate = slab(cx);
        let three = prism(&[[10., 0.], [10., 10.], [0., 5.]], [0., 10.], cx);
        let short = prism(
            &[[-8., -6.], [10., -6.], [10., 18.], [-8., 18.]],
            [-4., 0.],
            cx,
        );
        for (plate, block, walls, flush) in [(&plate, &three, 3, false), (&short, cube, 0, true)] {
            let bare = valid(plate, cx);
            let b = boolean(plate, block, Union, cx).unwrap().body;
            let high = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 9.);
            let lid = b.faces().find(high).unwrap().id();
            for x in [0., -1e-6, -3.] {
                let at = (Point3::new(x, 0., 10.), 60_f64.to_radians());
                for done in tilt(&b, lid, at, AtPlate::Stop, cx) {
                    let named = LocalCause::Move(MoveUnsupported::StopAtPlate { face: lid });
                    assert_eq!(done.err(), Some(LocalError::Unsupported(named)));
                }
                for done in tilt(&b, lid, at, AtPlate::CutIn, cx) {
                    match done {
                        Ok(done) => assert!(!flush && valid(&done.body, cx) < bare + 334.),
                        Err(e) => assert!(flush, "{e:?}"),
                    }
                }
            }
            // With nothing left of it any block goes that stands on the plate alone.
            if !flush {
                let deck = b.faces().find(|f| {
                    f.loops().len() > 1 && { f.uses().all(|u| u.start().point().z.abs() < 1e-9) }
                });
                let deck = deck.unwrap().id();
                let at = (Point3::new(-11., 0., 10.), 45_f64.to_radians());
                for done in tilt(&b, lid, at, AtPlate::Stop, cx) {
                    plate_alone(&done.unwrap(), walls, bare, deck, cx);
                }
            }
        }
    });
}

/// A plate whose own wall leans out over the boss: the lid's rising side could meet it.
#[test]
fn a_plate_that_rises_over_its_face_is_not_clipped() {
    both(|cube, _, cx| {
        let at = [[-10., 0.], [30., -20.], [8., 24.], [16., 0.]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let side = Frame::new(Point3::new(0., 20., 0.), -Vec3::Y, Vec3::X).unwrap();
        let plate =
            scx_make::extrude(&region, &side, scx_make::Span::new(mm(0.), mm(40.)), cx).unwrap();
        let b = scx_boolean::boolean(&plate.body, cube, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        let lid = b
            .faces()
            .find(|f| f.uses().all(|u| (u.start().point().z - 10.).abs() < 1e-9))
            .unwrap()
            .id();
        // About x = 5 the lid runs out at x = 1.7 and rises to 25 at x = 10, where the wall is at 18.
        let by = turn(5., fmath::atan(-3.));
        for mode in [AtPlate::Stop, AtPlate::CutIn] {
            assert!(move_faces_with(&b, &[lid], by, mode, cx).is_err());
        }
    });
}

/// Turned about a line through a corner, askew to the sides, so that the far corner of the foot alone
/// goes below the plate's face. A move did this before there was a choice, and stopped at the plate:
/// one without a choice still does. The volumes are integrals over the foot, of the height left over
/// the face and of the depth under it.
#[test]
fn a_corner_below_the_plate_is_cut_only_where_that_is_asked() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        // The plane is 10 - (0.8 x + 0.4 y) over the face: 2, 6 and -2 at the other corners.
        let by = askew();
        // Its mean over the foot is 4. The corner under the face is 2.5 by 5, and 2 deep.
        let cut = PLATE + 400.;
        let stop = cut + 0.5 * 2.5 * 5. * 2. / 3.;
        for (mode, want) in [
            (AtPlate::Stop, stop),
            (AtPlate::AsBefore, stop),
            (AtPlate::CutIn, cut),
        ] {
            let done = move_faces_with(&b, &[lid], by, mode, cx).unwrap();
            close(valid(&done.body, cx), want);
            assert_eq!(done.body.face(deck).unwrap().loops().len(), 2);
        }
        let named = |done: &Done<Moved>| {
            let kind = WarningKind::CutIntoPlate { plate: deck };
            done.report.warnings.iter().any(|w| w.kind == kind)
        };
        let done = move_faces(&b, &[lid], by, cx).unwrap();
        close(valid(&done.body, cx), stop);
        assert!(!named(&done));
        // One always refused, a side of the foot gone, says that it cuts in.
        let by = turn(0., 60_f64.to_radians());
        assert!(named(&move_faces(&b, &[lid], by, cx).unwrap()));
        let asked = move_faces_with(&b, &[lid], by, AtPlate::CutIn, cx).unwrap();
        assert!(!named(&asked));
    });
}

/// Stop during the read of the deck, before building any part of the cut.
#[test]
fn the_boss_read_obeys_the_callers_limits() {
    both(|cube, _, cx| {
        let (b, lid, _) = on_plate(cube, cx);
        let by = turn(0., 60_f64.to_radians());
        let mut low = PlainCx::with_budget(16);
        // As before there was a choice past an end: that one reads no ends first.
        let how =
            scx_local::MoveOptions::from(AtPlate::Stop).past_end(scx_local::PastEnd::AsBefore);
        let limited = move_faces_with(&b, &[lid], by, how, &mut low.cx(cx.doc));
        assert!(
            matches!(limited, Err(LocalError::Unsupported(LocalCause::Move(MoveUnsupported::ClipBudget { face }))) if face == lid)
        );
        let stop = Stop::new();
        stop.set();
        let mut plain = PlainCx::default();
        let cancelled = move_faces_with(
            &b,
            &[lid],
            by,
            AtPlate::Stop,
            &mut plain.cx_stopping(cx.doc, &stop),
        );
        assert_eq!(cancelled.err(), Some(LocalError::Stopped));
    });
}

/// The turn that takes just one corner of the foot.
fn askew() -> Motion {
    askew_at(0.4)
}

/// Turn the lid to z = 10 - s (2x + y).
fn askew_at(s: f64) -> Motion {
    Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::new(-s, 2. * s, 0.).normalized().unwrap(),
        angle: fmath::atan(fmath::hypot(2. * s, s)),
    }
}

/// The turn, the draft, and the draft of a feature saved before there was a choice, which is
/// [`AtPlate::Stop`] too.
fn oblique_stop(
    b: &Brep,
    lid: FaceId,
    s: f64,
    cx: &mut Cx<'_>,
) -> [Result<Done<Moved>, LocalError>; 3] {
    let across = Vec3::new(2., 1., 0.);
    let neutral = Plane::new(Frame::new(Point3::ORIGIN, across, Vec3::Z).unwrap());
    let pull = across.normalized().unwrap();
    let angle = DraftAngle::FromPull(fmath::atan(s * 5_f64.sqrt()));
    let turned = move_faces_with(b, &[lid], askew_at(s), AtPlate::Stop, cx);
    let [stop, before] = [AtPlate::Stop, AtPlate::AsBefore]
        .map(|mode| draft_faces_with(b, &[lid], &neutral, (pull, angle), mode, cx).map(Done::kind));
    [turned, stop, before]
}

/// At 1/2 only (10, 0) remains of the east wall. Beyond it the two ends of
/// the cut both move west. Integrating (10 - sy)^2 / (4s) from y = 0 to 10
/// gives the added volume in both cases.
#[test]
fn an_oblique_cut_uses_up_one_wall_even_at_point_contact() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        let east = side(&b, Vec3::X);
        for (s, x0, x10, added) in [
            (0.5, 10., 5., 875. / 3.),
            (0.6, 25. / 3., 10. / 3., 650. / 3.),
        ] {
            for done in oblique_stop(&b, lid, s, cx) {
                let done = done.unwrap();
                let out = &done.body;
                let mid = (x0 + x10) / 2.;
                solid(out, 10, PLATE + added, cx);
                plate_kept(&b, out, deck, 10. * mid);
                assert_eq!(out.edges().len(), 21);
                assert_eq!(out.vertices().len(), 14);
                assert_eq!(done.changes.faces.kept(deck), [deck]);
                assert_eq!(done.changes.faces.kept(lid), [lid]);
                assert_eq!(done.changes.faces.removed, [east]);
                assert!(out.face(east).is_none());
                let top = out.face(lid).unwrap();
                for u in top.uses() {
                    let p = u.start().point();
                    close(p.z, 10. - s * (2. * p.x + p.y));
                }
                let mut cuts = top
                    .uses()
                    .filter(|u| u.edge().fins().any(|f| f.face == deck));
                let cut = cuts.next().unwrap();
                assert!(cuts.next().is_none());
                let mut ends = [cut.start().point(), cut.end().point()];
                ends.sort_by(|a, b| a.y.total_cmp(&b.y));
                let [south, north] = ends;
                close(south.distance(Point3::new(x0, 0., 0.)), 0.);
                close(north.distance(Point3::new(x10, 10., 0.)), 0.);

                let mut lost = done.report.warnings.iter().filter_map(|w| match w.kind {
                    WarningKind::FaceUsedUp {
                        at, clear, others, ..
                    } => Some((w.entity, at, clear, others)),
                    _ => None,
                });
                let (face, at, clear, others) = lost.next().unwrap();
                assert!(lost.next().is_none());
                assert_eq!((face, others), (Entity::Face(east), 0));
                let [x, y, z] = at.map(Mm::mm);
                close(x, mid);
                close(y, 5.);
                close(z, 0.);
                close(clear.unwrap().mm(), 10. - mid);
            }
        }
    });
}

/// A saved turn of before there was a choice cut into the plate where a whole wall goes, and still does.
#[test]
fn a_saved_oblique_turn_goes_on_into_the_plate() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        for s in [0.5, 0.6] {
            let mut made = |mode| move_faces_with(&b, &[lid], askew_at(s), mode, cx).unwrap();
            let [before, cut, stop] =
                [AtPlate::AsBefore, AtPlate::CutIn, AtPlate::Stop].map(&mut made);
            let [old, new, stop] = [&before, &cut, &stop].map(|done| valid(&done.body, cx));
            close(old, new);
            assert!(old < stop - 1., "{old} {stop}");
            let said = |w: &Warning| w.kind == WarningKind::CutIntoPlate { plate: deck };
            assert!(before.report.warnings.iter().any(said));
        }
    });
}

/// At x = 10 a triangle 0.002 mm high remains. The integral over the square
/// includes a negative tetrahedron at (10, 10), with legs d/(2s), d/s and d.
#[test]
fn just_before_point_contact_the_east_wall_still_has_area() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        let east = side(&b, Vec3::X);
        let s = 0.4999;
        let d = 30. * s - 10.;
        let removed = d * d / (4. * s * s);
        let added = 100. * (10. - 15. * s) + removed * d / 3.;
        for done in oblique_stop(&b, lid, s, cx) {
            let done = match done {
                Err(LocalError::Unsupported(LocalCause::Move(MoveUnsupported::StopAtPlate {
                    face,
                }))) => {
                    assert_eq!(face, lid);
                    continue;
                }
                other => other.unwrap(),
            };
            solid(&done.body, 11, PLATE + added, cx);
            close(area(&done.body, deck), 720. - (100. - removed));
            assert_eq!(done.changes.faces.kept(east), [east]);
            assert!(done.changes.faces.removed.is_empty());
            close(area(&done.body, east), 0.5 * 0.002 * (0.002 / s));
            assert!(
                !done
                    .report
                    .warnings
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }))
            );
        }
    });
}

/// Sets the stop where a cut has raised the top and goes on to the space it takes.
struct StopAtTheCut<'a>(&'a Stop);

impl Trace for StopAtTheCut<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("at_plate.cut") {
            self.0.set();
        }
    }
}

/// In these cases what a move by a choice reports is the least grant that makes it: one unit less is not
/// enough, wherever the grant ends, and what was done by then is told once. Where the body is made by
/// the choice the scratch is charged the same. Seen here, and no rule: where the choice leaves the turn
/// to the plain move (the hinge beside the block, a corner stopped) the scratch is charged only what
/// was read alone, and another such turn may need a larger grant than it reports.
#[test]
fn the_work_reported_is_enough_for_these_turns() {
    both(|cube, _, cx| {
        let (b, lid, _) = on_plate(cube, cx);
        let holed = bore(&b, 16., cx);
        let twice = bore(&holed, -4., cx);
        let steep = turn(0., 60_f64.to_radians());
        for (body, cap, by, mode, here) in [
            (&b, lid, steep, AtPlate::CutIn, true),
            (&b, lid, askew(), AtPlate::CutIn, true),
            (
                &b,
                lid,
                turn(-3., 45_f64.to_radians()),
                AtPlate::CutIn,
                false,
            ),
            (&b, lid, steep, AtPlate::AsBefore, true),
            (&b, lid, steep, AtPlate::Stop, true),
            (&holed, top(&holed), steep, AtPlate::Stop, true),
            (&twice, top(&twice), steep, AtPlate::Stop, true),
            (&b, lid, askew(), AtPlate::Stop, false),
            (&b, lid, askew_at(0.6), AtPlate::Stop, true),
            (
                &b,
                lid,
                turn(-11., 45_f64.to_radians()),
                AtPlate::Stop,
                true,
            ),
        ] {
            let run = |grant: u64, stop: &Stop, sink: &dyn Trace| {
                let settings = Settings::new()
                    .with_proofs(cx.settings.proofs)
                    .with_budget(grant);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(cx.doc, &settings, &mut scratch, stop, sink);
                let made = move_faces_with(body, &[cap], by, mode, &mut cx);
                let work = made.map(|done| done.report.work);
                (work, scratch.charged(), scratch.unreported())
            };
            let clear = Stop::new();
            let plain = |grant: u64| run(grant, &clear, &NoTrace);
            let (all, charged, lost) = plain(1 << 32);
            let all = all.unwrap();
            assert_eq!(lost, 0, "{mode:?}");
            assert_eq!(charged == all, here, "{mode:?} {charged} of {all}");
            assert_eq!(plain(all), (Ok(all), charged, 0), "{mode:?}");
            for grant in (0..all).step_by(1 + all as usize / 60).chain([all - 1]) {
                let (made, charged, lost) = plain(grant);
                let kind = made.map_err(|e| e.kind());
                assert_eq!(kind, Err(ErrorKind::Exhausted), "{mode:?} {grant} of {all}");
                if here {
                    assert_eq!(charged, lost, "{mode:?} {grant} of {all}");
                    assert!(charged >= grant, "{mode:?} {charged} on {grant}");
                }
            }
            if mode == AtPlate::CutIn && here {
                // The last search, for the space the raised top takes, asks the stop too.
                let stop = Stop::new();
                let (made, charged, lost) = run(1 << 32, &stop, &StopAtTheCut(&stop));
                assert!(stop.is_set());
                assert_eq!(made, Err(LocalError::Stopped));
                assert_eq!(charged, lost);
                assert!(0 < charged && charged < all, "{charged} of {all}");
            }
        }
    });
}

/// A plate 4 thick whose side at x = 10 is the block's own side too, one face with it, and the top's face.
fn flush(cube: &Brep, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let plate = scx_make::block(&frame(-8., -6., -4.), [mm(18.), mm(24.), mm(4.)], cx).unwrap();
    let b = scx_boolean::boolean(&plate.body, cube, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let lid = (b.faces())
        .find(|f| f.uses().all(|u| u.start().point().z > 9.))
        .unwrap()
        .id();
    assert_eq!(b.faces().len(), 10);
    (b, lid)
}

/// The top comes down on the plate a hair before the side they share, less than the resolution: no strip of
/// the plate is left there, and the top ends in the side's old edge. The edges up the block's corners are up to
/// 1.8e-5 past their ends by then, more than the resolution (PF11477).
#[test]
fn a_top_that_lands_a_hair_before_the_plates_side_ends_there() {
    both(|cube, _, cx| {
        let (b, lid) = flush(cube, cx);
        for (hinge, short) in [(0., 5e-6), (0., 9e-6), (5., 2e-6), (5., 5e-6), (5., 9e-6)] {
            let slope = 10. / (10. - hinge - short);
            let by = turn(hinge, fmath::atan(slope));
            let done = move_faces_with(&b, &[lid], by, AtPlate::AsBefore, cx).unwrap();
            let under = 10. * (100. - slope * (50. - 10. * hinge));
            solid(&done.body, 10, 18. * 24. * 4. + under, cx);
            assert_eq!(done.body.edges().len(), b.edges().len() - 2);
            assert!(done.body.face(lid).is_some());
        }
    });
}

/// A three-sided block whose top comes 1e-5 under the plate at the one sharp corner of its foot, 4.5e-6 along
/// the turn. The edge the top would cut there is 1.08e-5 long, but the corner beyond it is thinner than the
/// resolution: the foot keeps its corner (PF11477).
#[test]
fn a_top_that_lands_a_hair_before_a_sharp_corner_ends_in_it() {
    both(|_, _, cx| {
        let foot = [[0., 0.], [10., 0.], [0., 10.]];
        let points: Vec<Point3> = [0., 10.]
            .iter()
            .flat_map(|&z| foot.map(|[x, y]| Point3::new(x, y, z)))
            .collect();
        let loops = [
            vec![2, 1, 0],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ];
        let boss = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
        let (b, lid, _) = on_plate(&boss, cx);
        let (x, y) = (0.9, 0.19_f64.sqrt());
        let slope = (10. + 1e-5) / 4.5;
        let by = Motion::Rotate {
            point: Point3::new(4.5 * x, 4.5 * y, 10.),
            axis: Vec3::new(-y, x, 0.).normalized().unwrap(),
            angle: fmath::atan(slope),
        };
        let done = move_faces_with(&b, &[lid], by, AtPlate::AsBefore, cx).unwrap();
        let middle = 10. - slope * ((x + y) * 10. / 3. - 4.5);
        solid(&done.body, 10, PLATE + 50. * middle, cx);
        assert_eq!(done.body.edges().len(), b.edges().len() - 1);
    });
}

/// The top as a flat net, turned down over a corner of the foot until 9e-6 of it is short: the corner is closed
/// as under a plane (PF11477).
#[test]
fn a_flat_net_that_lands_a_hair_before_a_corner_ends_in_it() {
    both(|cube, _, cx| {
        let (b, lid, _) = on_plate(cube, cx);
        let face = b.face(lid).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        let mut d = b.edit();
        d.face_mut(lid).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        let stop = Stop::new();
        d.write_pcurves_fitting(lid, cx.doc, Proofs::Prove, &mut Budget::unlimited(), &stop)
            .unwrap();
        let b = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
        let (x, y) = (0.9, 0.19_f64.sqrt());
        let middle = 5. * (x + y);
        let by = Motion::Rotate {
            point: Point3::new(middle * x, middle * y, 10.),
            axis: Vec3::new(-y, x, 0.).normalized().unwrap(),
            angle: fmath::atan(10. / (middle - 9e-6)),
        };
        let done = move_faces_with(&b, &[lid], by, AtPlate::AsBefore, cx).unwrap();
        solid(&done.body, 11, PLATE + 1000., cx);
    });
}

/// The volume of the plate of [`post_on_plate`].
const WIDE: f64 = 40. * 30. * 5.;

/// A post 12 x 12 x 8, its corner at the origin, on a plate 40 x 30 x 5; its top edges are divided
/// at their middles where `divided`. With the ids of its top and of the plate's upper face.
fn post_on_plate(divided: bool, cx: &mut Cx<'_>) -> (Brep, FaceId, FaceId) {
    let plate = scx_make::block(&frame(-10., -8., -5.), [mm(40.), mm(30.), mm(5.)], cx).unwrap();
    let post = scx_make::block(&frame(0., 0., 0.), [mm(12.), mm(12.), mm(8.)], cx).unwrap();
    let b = scx_boolean::boolean(&plate.body, &post.body, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let deck = b.faces().find(|f| f.loops().len() == 2).unwrap().id();
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 0.))
        .unwrap()
        .id();
    if !divided {
        return (b, lid, deck);
    }
    let mut d = b.edit();
    for u in b.face(lid).unwrap().uses() {
        let scx_brep::EdgeShape::Curve { interval, .. } = u.edge().shape() else {
            unreachable!("a block's edge is a line")
        };
        let middle = 0.5 * (interval.min() + interval.max());
        d.split_edge_at(u.edge().id(), &[middle]).unwrap();
    }
    let b = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
    (b, lid, deck)
}

/// A post's top is turned about a line 4 in front of it until the far wall has no height left, or
/// less than the resolution: the wall goes, in both modes, on planes and on their spline copies with
/// geometry promotion on and off, and the plate stays. One that keeps more stays (row PF13027).
#[test]
fn a_top_turned_until_the_far_wall_is_gone_ends_on_its_foot() {
    let doc = Document::default();
    for (proofs, promoted, splines, divided) in [Proofs::Prove, Proofs::Sample]
        .into_iter()
        .flat_map(|p| {
            [
                (p, true, false),
                (p, false, false),
                (p, true, true),
                (p, false, true),
            ]
        })
        .flat_map(|(p, on, n)| [(p, on, n, false), (p, on, n, true)])
    {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promoted);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (mut b, lid, deck) = post_on_plate(divided, cx);
        if splines {
            let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap();
            assert!(twin.kept.is_empty());
            b = twin.body;
        }
        for left in [0., 1e-7, -1e-7, 5e-6, -5e-6, 9.9e-6, 1.01e-5, 2e-5, 1e-3] {
            let at = format!(
                "{proofs:?} promoted {promoted} splines {splines} divided {divided}, {left}"
            );
            let slope = (8. - left) / 16.;
            let by = turn_at(-4., 8., fmath::atan(slope));
            for mode in [AtPlate::CutIn, AtPlate::Stop, AtPlate::AsBefore] {
                let done = move_faces_with(&b, &[lid], by, mode, cx)
                    .unwrap_or_else(|e| panic!("{at} {mode:?}: {e:?}"));
                let stays = left > 1e-5;
                assert_eq!(done.body.faces().len(), if stays { 11 } else { 10 }, "{at}");
                // Over the foot the height falls evenly from 8 - 4 slope to `left`.
                let want = WIDE + 144. * (8. - 10. * slope);
                let got = valid(&done.body, cx);
                // What goes with the wall is no more than a slab of that height.
                let slab = if stays { 0. } else { 144. * left.abs() };
                assert!((got - want).abs() <= 1e-8 + slab, "{at}: {got} vs {want}");
                assert!(done.body.face(deck).is_some(), "{at}");
            }
        }
    }
}

/// A far wall that keeps exactly the resolution stays, in both modes (D190).
#[test]
fn a_far_wall_left_the_resolution_high_stays() {
    both(|cube, _, cx| {
        let (b, lid, _) = on_plate(cube, cx);
        for mode in [AtPlate::CutIn, AtPlate::Stop, AtPlate::AsBefore] {
            let slope = (10. - 1e-5) / 13.;
            let done =
                move_faces_with(&b, &[lid], turn(-3., fmath::atan(slope)), mode, cx).unwrap();
            solid(&done.body, 11, PLATE + 100. * (10. - 8. * slope), cx);
        }
    });
}

/// Two posts on one plate, their tops turned about one line in one move, in both pick orders: the second
/// post's far wall goes, its height nothing, and the first post keeps all its walls.
#[test]
fn two_tops_turned_together_each_end_as_alone() {
    both(|_, _, cx| {
        let (b, first, _) = post_on_plate(false, cx);
        let post = scx_make::block(&frame(16., 0., 0.), [mm(6.), mm(12.), mm(8.)], cx).unwrap();
        let b = scx_boolean::boolean(&b, &post.body, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        let second = b
            .faces()
            .find(|f| {
                f.uses()
                    .all(|u| u.start().point().z > 0. && u.start().point().x > 15.)
            })
            .unwrap()
            .id();
        assert_ne!(first, second);
        // The far wall of the second post, 26 from the line, goes; the first's keeps 8 - 8 * 16 / 26.
        let slope = 8. / 26.;
        let by = turn_at(-4., 8., fmath::atan(slope));
        let picks = [[first, second], [second, first]];
        for pick in picks {
            let done = move_faces_with(&b, &pick, by, AtPlate::CutIn, cx).unwrap();
            let want = WIDE + 144. * (8. - 10. * slope) + 72. * (8. - 23. * slope);
            solid(&done.body, 6 + 5 + 4, want, cx);
        }
    });
}

/// A top turned about a line 9:4 across the post until its far corner is under the plate: asked to stop
/// there it never cuts a pit into the plate inside the post's foot, whose edges would all stay.
#[test]
fn a_corner_under_the_foot_is_no_stop_at_the_plate() {
    both(|_, _, cx| {
        for divided in [false, true] {
            let (b, lid, _) = post_on_plate(divided, cx);
            let way = Vec3::new(9., 4., 0.).normalized().unwrap();
            // The height left at the far corner (12, 12), the farthest from the line, 1 before the post.
            for left in [-0.1, -1.] {
                let far = Vec3::new(12., 12., 0.).dot(way.as_vec());
                let by = Motion::Rotate {
                    point: Point3::new(0., 0., 8.) - way.as_vec(),
                    axis: UnitVec3::Z
                        .as_vec()
                        .cross(way.as_vec())
                        .normalized()
                        .unwrap(),
                    angle: fmath::atan((8. - left) / (far + 1.)),
                };
                let cut = move_faces_with(&b, &[lid], by, AtPlate::CutIn, cx).unwrap();
                let pit = valid(&cut.body, cx);
                if let Ok(done) = move_faces_with(&b, &[lid], by, AtPlate::Stop, cx) {
                    let got = valid(&done.body, cx);
                    assert!(
                        got > pit + 1e-4,
                        "{divided} {left}: {got}, with the pit {pit}"
                    );
                }
            }
        }
    });
}

/// A top turned until it is under the whole foot takes the post off and cuts into the plate. The turn from
/// before there was a choice was refused there: made now, it says that it cuts in; asked to cut in, nothing
/// is to be said. (With divided top edges over an undivided foot, as here, the turn was always built, and
/// says nothing.)
#[test]
fn a_turn_under_the_whole_foot_says_that_it_cuts_in() {
    both(|_, _, cx| {
        let (b, lid, deck) = post_on_plate(false, cx);
        // 1 under the foot at the near wall, 60 from the line, and 2.8 at the far one.
        let slope = 9. / 60.;
        let by = turn_at(-60., 8., fmath::atan(slope));
        for (mode, says) in [(AtPlate::AsBefore, true), (AtPlate::CutIn, false)] {
            let done = move_faces_with(&b, &[lid], by, mode, cx).unwrap();
            close(valid(&done.body, cx), WIDE - 144. * (66. * slope - 8.));
            let told =
                done.report.warnings.iter().any(
                    |w| matches!(w.kind, WarningKind::CutIntoPlate { plate } if plate == deck),
                );
            assert_eq!(told, says, "{mode:?}: {:?}", done.report.warnings);
        }
    });
}

/// The turn by `angle` about the line along y at `x` and the height `z`.
fn turn_at(x: f64, z: f64, angle: f64) -> Motion {
    Motion::Rotate {
        point: Point3::new(x, 0., z),
        axis: UnitVec3::Y,
        angle,
    }
}

/// Two posts on the plate of [`post_on_plate`], 12 x 12 over x = 0 to 12 and 6 x 12 over x = 16 to 22, tops at 8.
/// Where `raised`, the plate is 1 higher from x = 14 on, so the far post stands on another face. The far post is
/// put on first where `far_first`. The body, its tops and the faces they stand on, the near post's first.
fn two_posts(raised: bool, far_first: bool, cx: &mut Cx<'_>) -> (Brep, [FaceId; 2], [FaceId; 2]) {
    let up = if raised { 1. } else { 0. };
    let near = (frame(0., 0., 0.), [mm(12.), mm(12.), mm(8.)]);
    let far = (frame(16., 0., up), [mm(6.), mm(12.), mm(8. - up)]);
    let step = (frame(14., -8., 0.), [mm(16.), mm(30.), mm(1.)]);
    let mut parts = if far_first {
        vec![far, near]
    } else {
        vec![near, far]
    };
    if raised {
        parts.insert(0, step);
    }
    let mut b = scx_make::block(&frame(-10., -8., -5.), [mm(40.), mm(30.), mm(5.)], cx)
        .unwrap()
        .body;
    for (at, size) in parts {
        let part = scx_make::block(&at, size, cx).unwrap().body;
        b = scx_boolean::boolean(&b, &part, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
    }
    let level = |z: f64, x: [f64; 2]| {
        let on = |p: Point3| (p.z - z).abs() < 1e-9 && x[0] < p.x && p.x < x[1];
        let mut found = b
            .faces()
            .filter(|f| f.uses().all(|u| on(u.start().point())));
        let one = found.next().unwrap().id();
        assert!(found.next().is_none());
        one
    };
    let tops = [level(8., [-1., 13.]), level(8., [15., 23.])];
    let feet = if raised {
        [level(0., [-11., 15.]), level(1., [13., 31.])]
    } else {
        [level(0., [-11., 31.]); 2]
    };
    (b, tops, feet)
}

/// The tops said to have cut into the plate, each with the face it went into.
fn cut_in(done: &Done<Moved>) -> Vec<(FaceId, FaceId)> {
    let one = |w: &Warning| match (w.entity, &w.kind) {
        (Entity::Face(top), WarningKind::CutIntoPlate { plate }) => Some((top, *plate)),
        _ => None,
    };
    done.report.warnings.iter().filter_map(one).collect()
}

/// Two tops turned in one move: the one that went under its whole foot is named, with the face it went into, and
/// not whichever is asked first or has the lower id. Where both did, both are; where the other is under a part of
/// its own foot, that has no say. Asked to stop, the refusal names a top that went under, the same in either order.
#[test]
fn the_top_that_cut_in_is_the_one_named() {
    both(|_, _, cx| {
        for (raised, far_first) in [(false, false), (false, true), (true, false), (true, true)] {
            let (b, tops, feet) = two_posts(raised, far_first, cx);
            assert_eq!(tops[0] < tops[1], !far_first);
            let up = if raised { 1. } else { 0. };
            let whole = WIDE + 480. * up + 144. * 8. + 72. * (8. - up);
            // What goes of each post and of the plate under it.
            let near_goes = |x: f64, s: f64| 144. * s * (6. - x);
            let far_goes = |x: f64, s: f64| 72. * s * (19. - x);
            // Where the turn's line is, its slope, and which tops are under their whole feet.
            for (x, s, cut) in [
                (-4., 8. / 18., [false, true]),
                (-60., 9. / 60., [true, true]),
                // The near post keeps a wedge, and beyond x = 11 its top is in the plate.
                (-20., 8. / 31., [false, true]),
            ] {
                let at = format!("raised {raised}, far first {far_first}, from {x}");
                let by = turn_at(x, 8., fmath::atan(s));
                let want: Vec<_> = {
                    let mut named: Vec<_> = (0..2)
                        .filter(|&i| cut[i])
                        .map(|i| (tops[i], feet[i]))
                        .collect();
                    named.sort();
                    named
                };
                let left = whole - near_goes(x, s) - far_goes(x, s);
                for pick in [tops, [tops[1], tops[0]]] {
                    let done = move_faces_with(&b, &pick, by, AtPlate::AsBefore, cx).unwrap();
                    close(valid(&done.body, cx), left);
                    assert_eq!(cut_in(&done), want, "{at}");
                    let done = move_faces_with(&b, &pick, by, AtPlate::CutIn, cx).unwrap();
                    close(valid(&done.body, cx), left);
                    assert_eq!(cut_in(&done), [], "{at}");
                    let stopped = move_faces_with(&b, &pick, by, AtPlate::Stop, cx);
                    // From x = -20 both tops go past a foot, and the least id is named.
                    let named = if x == -4. {
                        tops[1]
                    } else {
                        tops[0].min(tops[1])
                    };
                    assert!(
                        matches!(
                            &stopped,
                            Err(LocalError::Unsupported(LocalCause::Move(
                                MoveUnsupported::StopAtPlate { face }
                            ))) if *face == named
                        ),
                        "{at}: {named:?}, {:?}",
                        stopped.map(|d| d.report.warnings)
                    );
                }
            }
        }
    });
}

/// A block whose side is the plate's own side too: that wall runs on past the block, and the plane of the top
/// goes under edges of it the top never comes to. A top that ends on its foot tells of no cut there.
#[test]
fn a_wall_that_runs_on_as_the_plates_side_tells_of_no_cut() {
    both(|cube, _, cx| {
        let (b, lid) = flush(cube, cx);
        // Turned down towards +y until the far wall ends that far under its foot, less than the resolution.
        for under in [0., 9e-6] {
            let slope = (10. + under) / 13.;
            let by = Motion::Rotate {
                point: Point3::new(0., -3., 10.),
                axis: UnitVec3::X,
                angle: -fmath::atan(slope),
            };
            let done = move_faces_with(&b, &[lid], by, AtPlate::AsBefore, cx).unwrap();
            let want = 18. * 24. * 4. + 100. * (10. - 8. * slope);
            let got = valid(&done.body, cx);
            // What goes with the wall is no more than a slab of that height.
            assert!((got - want).abs() <= 1e-8 + 100. * under, "{got} vs {want}");
            assert_eq!(cut_in(&done), [], "{under}");
        }
    });
}

/// Sets the stop where a space is swept and the feet are read next.
struct StopAtTheFeet<'a>(&'a Stop);

impl Trace for StopAtTheFeet<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("swept.feet") {
            self.0.set();
        }
    }
}

/// A stop while the feet are read ends the move, and the work of the space made by then is told.
#[test]
fn a_stop_at_the_feet_tells_the_work_of_the_space_made() {
    both(|_, _, cx| {
        let (b, tops, _) = two_posts(false, false, cx);
        let by = turn_at(-60., 8., fmath::atan(9. / 60.));
        let run = |mode: AtPlate, stop: &Stop, sink: &dyn Trace| {
            let settings = Settings::new().with_proofs(cx.settings.proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(cx.doc, &settings, &mut scratch, stop, sink);
            let made = move_faces_with(&b, &tops, by, mode, &mut cx);
            (made, scratch.unreported())
        };
        let (made, lost) = run(AtPlate::AsBefore, &Stop::new(), &NoTrace);
        let made = made.unwrap();
        assert_eq!(lost, 0);
        // The last step, after the feet are read: the look for a foot blend left hanging.
        let mut look = Budget::unlimited();
        let hanging =
            scx_local::hanging_foot(&b, (&made.body, &made.changes), (&mut look, &Stop::new()));
        assert_eq!(hanging.unwrap(), None);
        let all = made.report.work - look.used();
        for mode in [AtPlate::AsBefore, AtPlate::Stop] {
            let stop = Stop::new();
            let (made, lost) = run(mode, &stop, &StopAtTheFeet(&stop));
            assert_eq!(
                made.map(|d| d.report.work),
                Err(LocalError::Stopped),
                "{mode:?}"
            );
            // All but the reading of eight walls and their feet, and that look, was done.
            assert!(lost < all && all - lost < 400, "{mode:?}: {lost} of {all}");
        }
    });
}

/// A union leaves sampled gaps on the edges of the plate it makes, in Sample. A cut that takes nothing of the
/// plate leaves them there, and a top turned until the far wall has no height left ends on its foot all the
/// same: the wall that goes is what counts, not what is written on the plate.
#[test]
fn a_wall_goes_and_the_gaps_of_its_plate_stay() {
    both(|_, _, cx| {
        let (b, lid, deck) = post_on_plate(true, cx);
        let gaps = |b: &Brep| -> Vec<_> {
            let loops = &b.face(deck).unwrap().record().loops;
            let uses = loops.iter().flat_map(|l| &l.uses);
            uses.map(|u| (u.edge, u.bound.clone())).collect()
        };
        let was = gaps(&b);
        if cx.settings.proofs == Proofs::Sample {
            assert!(was.iter().any(|(_, gap)| gap.is_some()));
        }
        let by = turn_at(-4., 8., fmath::atan(0.5));
        for mode in [AtPlate::CutIn, AtPlate::AsBefore] {
            let done = move_faces_with(&b, &[lid], by, mode, cx).unwrap();
            solid(&done.body, 10, WIDE + 144. * 3., cx);
            assert_eq!(gaps(&done.body), was, "{mode:?}");
        }
    });
}
