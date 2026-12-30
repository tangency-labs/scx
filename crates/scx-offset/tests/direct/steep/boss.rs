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

/// Blocks and plates the clip does not take: a block with three walls, a hole in the plate, a
/// block flush with the plate's side. Stopping is refused by name, never cut in, and the refusal
/// does not hang on the hinge's place. Only the flush one cannot be cut in either.
#[test]
fn what_stopping_does_not_take_is_refused_by_name() {
    use scx_boolean::{BooleanOp::Subtract, BooleanOp::Union, boolean};
    both(|cube, _, cx| {
        let square = [[-8., -6.], [22., -6.], [22., 18.], [-8., 18.]];
        let plate = prism(&square, [-4., 0.], cx);
        let three = prism(&[[10., 0.], [10., 10.], [0., 5.]], [0., 10.], cx);
        let hole = prism(&[[15., 0.], [18., 0.], [18., 3.], [15., 3.]], [-9., 9.], cx);
        let short = prism(
            &[[-8., -6.], [10., -6.], [10., 18.], [-8., 18.]],
            [-4., 0.],
            cx,
        );
        let holed = boolean(&plate, &hole, Subtract, cx).unwrap().body;
        for (plate, block, walls, flush) in [
            (&plate, &three, 3, false),
            (&holed, cube, 4, false),
            (&short, cube, 0, true),
        ] {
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
        let limited = move_faces_with(&b, &[lid], by, AtPlate::Stop, &mut low.cx(cx.doc));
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

/// The turn of the lid that puts the plane 10 - (0.8 x + 0.4 y) in its place.
fn askew() -> Motion {
    Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::new(-0.4, 0.8, 0.).normalized().unwrap(),
        angle: fmath::atan(fmath::hypot(0.8, 0.4)),
    }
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
        let steep = turn(0., 60_f64.to_radians());
        for (by, mode, here) in [
            (steep, AtPlate::CutIn, true),
            (askew(), AtPlate::CutIn, true),
            (turn(-3., 45_f64.to_radians()), AtPlate::CutIn, false),
            (steep, AtPlate::AsBefore, true),
            (steep, AtPlate::Stop, true),
            (askew(), AtPlate::Stop, false),
            (turn(-11., 45_f64.to_radians()), AtPlate::Stop, true),
        ] {
            let run = |grant: u64, stop: &Stop, sink: &dyn Trace| {
                let settings = Settings::new()
                    .with_proofs(cx.settings.proofs)
                    .with_budget(grant);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(cx.doc, &settings, &mut scratch, stop, sink);
                let made = move_faces_with(&b, &[lid], by, mode, &mut cx);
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
