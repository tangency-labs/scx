// Written for solidcorex. Apache-2.0.
//! #741: the top reaches the floor. Exercise the local operations
//! themselves, not the offset crate's separate direct-edit route.
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, MoveRefusal, MoveUnsupported, draft_faces, move_faces,
};
use scx_num::{fmath, frame::Sense, vector2d::Point2, vector3d::UnitVec3};
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Plane;

mod boss;

fn both(mut test: impl FnMut(&Brep, FaceId, &mut Cx<'_>)) {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let block = scx_make::block(&frame(0., 0., 0.), [mm(10.); 3], cx).unwrap();
        test(&block.body, block.faces.top, cx);
    }
}

fn turn(x: f64, angle: f64) -> Motion {
    Motion::Rotate {
        point: Point3::new(x, 0., 10.),
        axis: UnitVec3::Y,
        angle,
    }
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-8, "{got} vs {want}");
}

fn solid(b: &Brep, count: usize, volume: f64, cx: &mut Cx<'_>) {
    close(valid(b, cx), volume);
    assert_eq!(b.faces().len(), count);
    assert!(
        b.edges()
            .all(|e| e.start().point().distance(e.end().point()) > b.resolution().zone().mm())
    );
}

fn side(b: &Brep, dir: Vec3) -> FaceId {
    b.faces()
        .find(|f| {
            f.uses()
                .all(|u| ((u.start().point() - Point3::ORIGIN).dot(dir) - 10.).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

#[test]
fn the_turn_and_draft_close_at_the_same_foot() {
    both(|b, lid, cx| {
        let east = side(b, Vec3::X);
        let neutral = Plane::new(Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap());
        // At 89.9 degrees the old and new normals still have dot
        // product 0.001745..., above the square-angle cutoff of 0.001.
        for degrees in [30_f64, 44.99, 45., 45.01, 60., 89.9] {
            let angle = degrees.to_radians();
            // The area below 10 - x tan(a) is a trapezoid up to 45
            // degrees and a triangle with base 10 cot(a) thereafter.
            let slope = fmath::tan(angle);
            let clipped = degrees >= 45.;
            let foot = (10. / slope).min(10.);
            let volume = if clipped {
                500. / slope
            } else {
                1000. - 500. * slope
            };
            let turned = move_faces(b, &[lid], turn(0., angle), cx).unwrap();
            let drafted = draft_faces(
                b,
                &[lid],
                &neutral,
                UnitVec3::X,
                scx_local::DraftAngle::FromPull(angle),
                cx,
            )
            .unwrap();
            for done in [turned, drafted.kind()] {
                solid(&done.body, if clipped { 5 } else { 6 }, volume, cx);
                assert_eq!(done.changes.faces.kept(lid), [lid]);
                assert_eq!(done.changes.faces.kept(east).is_empty(), clipped);
                let mut warnings = done
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }));
                if clipped {
                    assert_eq!(done.body.edges().len(), 9);
                    assert_eq!(done.body.vertices().len(), 6);
                    assert_eq!(done.changes.faces.removed, [east]);
                    let warning = warnings.next().unwrap();
                    assert_eq!(warning.entity, Entity::Face(east));
                    let WarningKind::FaceUsedUp {
                        at, clear, others, ..
                    } = warning.kind
                    else {
                        unreachable!()
                    };
                    assert_eq!(others, 0);
                    let [x, y, z] = at.map(Mm::mm);
                    close(x, foot);
                    close(y, 5.);
                    close(z, 0.);
                    close(clear.unwrap().mm(), 10. - foot);
                }
                assert!(warnings.next().is_none());
                close(
                    done.body.vertices().map(|v| v.point().x).fold(0., f64::max),
                    foot,
                );
            }
        }
    });
}

#[test]
fn the_diagonal_cut_consumes_two_walls_and_an_empty_cut_is_refused() {
    both(|b, lid, cx| {
        // z = 10 - 2(x+y). The tetrahedron has intercepts 5, 5, 10.
        let diagonal = Motion::Rotate {
            point: Point3::new(0., 0., 10.),
            axis: (Vec3::Y - Vec3::X).normalized().unwrap(),
            angle: fmath::atan(2. * core::f64::consts::SQRT_2),
        };
        let done = move_faces(b, &[lid], diagonal, cx).unwrap();
        solid(&done.body, 4, 5. * 5. * 10. / 6., cx);
        let mut lost = [side(b, Vec3::X), side(b, Vec3::Y)];
        lost.sort();
        assert_eq!(done.changes.faces.removed, lost);
        assert!(
            done.report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FaceUsedUp { others: 1, .. }))
        );
        let again = move_faces(b, &[lid], diagonal, cx).unwrap();
        assert_eq!(
            scx_record::encode(&done.body).unwrap(),
            scx_record::encode(&again.body).unwrap()
        );
        // At x=0 even the highest point has z = 10 - 10 sqrt(3) < 0.
        assert!(
            matches!(move_faces(b, &[lid], turn(-10., 60_f64.to_radians()), cx),
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::NoSolid { faces }))) if faces == [lid])
        );
        let mut low = PlainCx::with_budget(1);
        assert!(
            matches!(scx_local::move_faces_with(b, &[lid], diagonal, scx_local::PastEnd::AsBefore, &mut low.cx(cx.doc)),
            Err(LocalError::Unsupported(LocalCause::Move(MoveUnsupported::ClipBudget { face }))) if face == lid)
        );
        assert_eq!(low.charged(), 2);
    });
}

#[test]
fn lowering_a_sloping_top_still_closes_by_shift_or_normal_offset() {
    both(|b, _, cx| {
        // Make the initial slope independently by taking the half
        // space below z = 10 - x/2, just as in the original example.
        let x = Vec3::new(1., 0., -0.5).normalized().unwrap().as_vec();
        let z = Vec3::new(0.5, 0., 1.).normalized().unwrap().as_vec();
        let o = Point3::new(0., -100., 10.) - x * 100. - z * 200.;
        let cutter = scx_make::block(&Frame::new(o, z, x).unwrap(), [mm(200.); 3], cx).unwrap();
        let slope = scx_boolean::boolean(b, &cutter.body, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let lid = slope
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                p.frame().z().as_vec().cross(z).length() < 1e-10
            })
            .unwrap()
            .id();
        // Width 10. The section area is 10h - 25 down to h=5,
        // then h², for h the height left at the hinge.
        for (down, volume, count) in [(4.99, 251., 6), (5., 250., 5), (6., 160., 5)] {
            let shift = Motion::Translate(-Vec3::Z * down);
            let moved = move_faces(&slope, &[lid], shift, cx).unwrap();
            let offset = offset_faces(
                &slope,
                &[(lid, mm(-down / 1.25_f64.sqrt()))],
                Join::Extend,
                cx,
            )
            .unwrap();
            for body in [&moved.body, &offset.body] {
                solid(body, count, volume, cx);
            }
        }
    });
}

fn prism(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let region = Region::new(outer, holes, cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.), mm(10.));
    let b = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let lid = top(&b);
    (b, lid)
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    let next = p.iter().cycle().skip(1);
    p.iter()
        .zip(next)
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

/// The faces said to be used up, and whether something under the resolution was left out.
fn said<K>(done: &Done<K>) -> (Vec<usize>, bool) {
    let used = done.report.warnings.iter().filter_map(|w| match w.kind {
        WarningKind::FaceUsedUp { others, .. } => Some(others + 1),
        _ => None,
    });
    let gone = |w: &Warning| matches!(w.kind, WarningKind::FeatureRemoved { .. });
    (used.collect(), done.report.warnings.iter().any(gone))
}

// The top through (0, 0, 10) leaves h = 10 (cos a - sin a) / cos a at x = 10.
fn wall_limit(h: f64, draft: bool) {
    both(|b, lid, cx| {
        let east = side(b, Vec3::X);
        let zone = b.resolution().zone().mm();
        assert_eq!(zone, 1e-5);
        let mut angle = fmath::atan((10. - h) / 10.);
        if h == zone {
            // With the rounded normal, 0.7853976633971983 rad gives
            // 9.99999999991772 nm and its predecessor gives 10.000000003057902 nm.
            // No angle between them represents equality. Use the retaining side.
            let height = |a| {
                // Draft recovers its tilt from the sine of the angle.
                let tilt = if draft { fmath::asin(fmath::sin(a)) } else { a };
                let (s, c) = fmath::sin_cos(tilt);
                10. * (c - s) / c
            };
            assert!(height(angle) < zone);
            angle = angle.next_down();
            assert!(height(angle) > zone);
        }
        let done = if draft {
            let neutral = Plane::new(Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap());
            draft_faces(b, &[lid], &neutral, UnitVec3::X, angle, cx)
                .unwrap()
                .kind()
        } else {
            move_faces(b, &[lid], turn(0., angle), cx).unwrap()
        };
        let body = &done.body;
        let volume = valid(body, cx);
        let want = 500. + 50. * h; // width 10 times the trapezoid under the requested top
        let counts = (
            body.faces().len(),
            body.edges().len(),
            body.vertices().len(),
        );
        assert_eq!(done.changes.faces.kept(lid), [lid]);
        let z = if h < zone {
            assert_eq!(counts, (5, 9, 6));
            assert_eq!(done.changes.faces.removed, [east]);
            assert!(done.changes.faces.kept(east).is_empty());
            assert_eq!(said(&done), (vec![1], true));
            let [removed] = body.removed() else {
                panic!("expected one removal");
            };
            assert_eq!(removed.how, scx_brep::op::Removal::Collapsed);
            assert!(removed.owed.is_none());
            assert!(removed.bound.is_finite() && removed.bound > 0.);
            assert!((volume - want).abs() <= removed.bound);
            0.
        } else {
            assert_eq!(counts, (6, 12, 8));
            assert!(done.changes.faces.removed.is_empty());
            assert_eq!(done.changes.faces.kept(east), [east]);
            assert_eq!(said(&done), (vec![], false));
            assert!(body.removed().is_empty());
            close(volume, want);
            h
        };
        // Both ends of the top's far edge must reach the foot or the retained wall.
        let at = |p: Point3, y| {
            let height_ok = if z == 0. { p.z == 0. } else { p.z >= zone };
            height_ok && p.distance(Point3::new(10., y, z)) < 32. * f64::EPSILON * 10.
        };
        assert!(body.face(lid).unwrap().uses().any(|u| {
            let a = u.start().point();
            let b = u.end().point();
            (at(a, 0.) && at(b, 10.)) || (at(a, 10.) && at(b, 0.))
        }));
    });
}

#[test]
fn turn_removes_an_8_nm_wall() {
    wall_limit(8e-6, false);
}

#[test]
fn turn_keeps_a_nominal_10_nm_wall() {
    wall_limit(1e-5, false);
}

#[test]
fn turn_keeps_a_12_nm_wall() {
    wall_limit(12e-6, false);
}

#[test]
fn draft_removes_an_8_nm_wall() {
    wall_limit(8e-6, true);
}

#[test]
fn draft_keeps_a_nominal_10_nm_wall() {
    wall_limit(1e-5, true);
}

#[test]
fn draft_keeps_a_12_nm_wall() {
    wall_limit(12e-6, true);
}

/// The far side of the top comes to stand `h` over the foot, or as much under it.
#[test]
fn a_side_thinner_than_the_resolution_goes_with_a_warning() {
    both(|b, lid, cx| {
        for h in [
            1e-4, 1.5e-5, 1.01e-5, 6e-6, 1e-6, 1e-8, -1e-8, -6e-6, -1.01e-5, -1e-4,
        ] {
            let slope: f64 = (10. - h) / 10.;
            let by = turn(0., fmath::atan(slope));
            let done = move_faces(b, &[lid], by, cx).unwrap();
            let want = if h > 0. {
                1000. - 500. * slope
            } else {
                500. / slope
            };
            let thin = h > 0. && h < 1e-5;
            solid(&done.body, if h > 1e-5 { 6 } else { 5 }, want, cx);
            let used = if h > 1e-5 { vec![] } else { vec![1] };
            assert_eq!(said(&done), (used, thin), "{h}");
            assert_eq!(done.body.removed().len(), usize::from(thin), "{h}");
            let bound: f64 = done.body.removed().iter().map(|r| r.bound).sum();
            assert!((valid(&done.body, cx) - want).abs() <= bound + 1e-9, "{h}");
        }
    });
}

#[test]
fn any_straight_section_is_cut_by_the_one_rule() {
    both(|_, _, cx| {
        let steep = turn(0., fmath::atan(2.)); // the height is 10 - 2x, nothing from x = 5 on
        // An L: 4 wide over the triangle of 25, 6 more over x 0..4 of area 24.
        let ell = [
            [0., 0.],
            [10., 0.],
            [10., 4.],
            [4., 4.],
            [4., 10.],
            [0., 10.],
        ];
        // A square whose far side is in two pieces in line.
        let split = [[0., 0.], [10., 0.], [10., 5.], [10., 10.], [0., 10.]];
        let square = [[0., 0.], [10., 0.], [10., 10.], [0., 10.]];
        let circle = Segment::circle(Point2::new(5., 5.), 2., Sense::Reversed);
        let mut round = polygon(&[[0., 0.], [10., 0.], [10., 7.], [7., 10.], [0., 10.]]);
        let at = |x, y| Point2::new(x, y);
        round[2] = Segment::arc(at(7., 7.), at(10., 7.), at(7., 10.), Sense::Forward);
        let cases = [
            ("ell", polygon(&ell), vec![], 7, 100. + 144.),
            ("split", polygon(&split), vec![], 5, 250.),
            // Half the hole is left: less twice the first moment of a half disc, 2 r^3 / 3.
            (
                "holed",
                polygon(&square),
                vec![vec![circle]],
                6,
                250. - 32. / 3.,
            ),
            ("round", round, vec![], 5, 250.),
        ];
        for (name, outer, holes, faces, volume) in cases {
            let (b, lid) = prism(outer, holes, cx);
            let done = move_faces(&b, &[lid], steep, cx).unwrap();
            assert_eq!(done.body.faces().len(), faces, "{name}");
            solid(&done.body, faces, volume, cx);
            let gone = done.changes.faces.removed.len();
            assert_eq!(said(&done), (vec![gone], false), "{name}");
        }
    });
}

#[test]
fn a_cut_that_parts_the_section_is_refused_by_name() {
    both(|_, _, cx| {
        // A U open to +x: turned down towards its web, the two arms stand apart.
        let u = [
            [0., 0.],
            [10., 0.],
            [10., 3.],
            [4., 3.],
            [4., 7.],
            [10., 7.],
            [10., 10.],
            [0., 10.],
        ];
        let (b, lid) = prism(polygon(&u), vec![], cx);
        let by = turn(10., -fmath::atan(2.)); // the height is 10 - 2 (10 - x)
        assert!(matches!(
            move_faces(&b, &[lid], by, cx),
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::Separates { faces })))
                if faces == [lid]
        ));
        // Down to the inner corner of an L: its two arms would meet in that corner alone.
        let ell = [
            [0., 0.],
            [10., 0.],
            [10., 4.],
            [4., 4.],
            [4., 10.],
            [0., 10.],
        ];
        let (b, lid) = prism(polygon(&ell), vec![], cx);
        let by = Motion::Rotate {
            point: Point3::new(9., 9., 10.),
            axis: (Vec3::X - Vec3::Y).normalized().unwrap(),
            angle: fmath::atan(2_f64.sqrt()), // the height is 10 - (18 - x - y)
        };
        assert!(matches!(
            move_faces(&b, &[lid], by, cx),
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::Touches { faces })))
                if faces == [lid]
        ));
    });
}

/// The other end gives the way of the walls, so a top that slants already goes on turning.
#[test]
fn a_top_turned_twice_ends_as_turned_once() {
    both(|b, lid, cx| {
        let part = |deg: f64| turn(0., deg.to_radians());
        let slant = move_faces(b, &[lid], part(30.), cx).unwrap().body;
        for (more, volume) in [(15., 500.), (30., 500. / 3_f64.sqrt())] {
            let done = move_faces(&slant, &[lid], part(more), cx).unwrap();
            solid(&done.body, 5, volume, cx);
            // The second turn's plane may stand a rounding over the foot: that much is said, and
            // what it can be.
            let gone = done.body.removed();
            assert_eq!(said(&done), (vec![1], !gone.is_empty()), "{more}");
            assert!(gone.iter().all(|r| r.bound < 1e-11), "{more}");
        }
    });
}

/// `scx_offset`'s own entry names the wall too, and makes the same body.
#[test]
fn both_entries_say_the_wall_that_goes() {
    both(|b, lid, cx| {
        let by = turn(0., 60_f64.to_radians());
        let done = direct::move_faces(b, &[lid], by, cx).unwrap();
        solid(&done.body, 5, 500. / 3_f64.sqrt(), cx);
        assert_eq!(said(&done), (vec![1], false));
    });
}

/// The right end of the block 1 x 1 x 1 turned until `h` is left over its foot at x = 0, on a
/// slope of `sqrt(15)`, with the whole `y` along the axis of the turn.
fn leaning(h: f64, y: f64, cx: &mut Cx<'_>) -> Result<Done<Moved>, LocalError> {
    let b = scx_make::block(&frame(-1., y, 0.), [mm(1.), mm(1.), mm(4.)], cx).unwrap();
    let by = Motion::Rotate {
        point: Point3::new(-1., y, 4.),
        axis: UnitVec3::Y,
        angle: fmath::atan(4. - h),
    };
    move_faces(&b.body, &[b.faces.top], by, cx)
}

/// The slope brings a ruling of up to twice the resolution within half of it from the plane. What
/// goes is what is thinner than the resolution, and what is exactly that is never left out.
#[test]
fn on_a_slope_only_what_is_thinner_goes() {
    both(|_, _, cx| {
        for (h, faces) in [(9.9e-6, 5), (1e-5, 0), (1.01e-5, 6), (1.6e-5, 6)] {
            let made = leaning(h, 0., cx);
            if faces == 0 {
                assert!(made.map_or(true, |d| d.body.removed().is_empty()), "{h}");
                continue;
            }
            let done = made.unwrap();
            assert_eq!(done.body.faces().len(), faces, "{h}");
            assert_eq!(done.body.removed().len(), usize::from(faces == 5), "{h}");
            close(valid(&done.body, cx), 2. + 0.5 * h);
        }
    });
}

/// Far along the axis of the turn the same wall of 1.6e-5 is there: it is made or refused, and
/// never left out unsaid.
#[test]
fn a_far_place_along_the_axis_takes_no_wall() {
    both(|_, _, cx| {
        for y in [0., 1e5, fmath::powi(2., 29), fmath::powi(2., 30)] {
            if let Ok(done) = leaning(1.6e-5, y, cx) {
                assert_eq!(done.body.faces().len(), 6, "{y}");
                assert!(done.body.removed().is_empty(), "{y}");
            } else {
                assert!(y > 1e5);
            }
        }
    });
}

/// A long way off, turned, the corner the plane goes through reads a rounding to one side of it or
/// the other. The cut stays inside the side it is on.
#[test]
fn an_exact_touch_far_away_closes() {
    both(|_, _, cx| {
        let mut left_out = 0;
        for i in 0..12 {
            let (sin, cos) = fmath::sin_cos(0.3 + 0.5 * f64::from(i));
            let z = Vec3::new(sin, 0.3, cos).normalized().unwrap().as_vec();
            let x = Vec3::new(cos, 0., -sin).normalized().unwrap().as_vec();
            let y = z.cross(x);
            let at = Point3::new(1e5, -7e4, 3e4);
            let b = scx_make::block(&Frame::new(at, z, x).unwrap(), [mm(10.); 3], cx).unwrap();
            // Down to the edge at x 10, and through the corner (10, 10) of the diagonal.
            for (axis, tan, faces, volume) in [
                (y, 1., 5, 500.),
                (y - x, 0.5_f64.sqrt(), 6, 1000. - 100. * 5.),
            ] {
                let by = Motion::Rotate {
                    point: at + z * 10.,
                    axis: axis.normalized().unwrap(),
                    angle: fmath::atan(tan),
                };
                let done = move_faces(&b.body, &[b.faces.top], by, cx).unwrap();
                assert_eq!(done.body.faces().len(), faces, "{i}");
                assert!((valid(&done.body, cx) - volume).abs() < 1e-6, "{i}");
                // Where the numbers stand a rounding under the plane, that much is left out, and
                // it is said, with how much it can be.
                let gone = done.body.removed();
                assert_eq!(said(&done).1, !gone.is_empty(), "{i}");
                assert!(gone.iter().all(|r| r.bound > 0. && r.bound < 1e-7), "{i}");
                left_out += gone.len();
            }
        }
        assert!(left_out > 0);
    });
}

/// The neutral plane x + y = 1 cuts the top along its hinge, and its point is slid along it, by
/// numbers that hold it to the last digit. At a slope of 1 in 4 along x and y the top stays clear
/// of the foot; at 5 it leaves the pyramid z = 15 - 5 (x + y) over the foot's corner.
#[test]
fn a_draft_turns_about_the_neutral_plane_wherever_its_point_is() {
    let far = f64::from(1 << 20) * f64::from(1 << 20);
    both(|b, lid, cx| {
        let across = Vec3::new(1., 1., 0.);
        for w in [0., far, -far] {
            let neutral =
                Plane::new(Frame::new(Point3::new(1. + w, -w, 10.), across, Vec3::Z).unwrap());
            let pull = across.normalized().unwrap();
            for (slope, faces, want) in [(0.25, 6, 775.), (5., 4, 22.5)] {
                let angle = fmath::atan(slope * 2_f64.sqrt());
                let done = draft_faces(
                    b,
                    &[lid],
                    &neutral,
                    pull,
                    scx_local::DraftAngle::FromPull(angle),
                    cx,
                )
                .unwrap();
                solid(&done.body, faces, want, cx);
                let top = done.body.faces().filter_map(|f| match f.surface() {
                    Surface::Plane(p) if p.frame().z().z.abs() < 0.999 => Some(*p.frame()),
                    _ => None,
                });
                let tops: Vec<_> = top.filter(|f| f.z().z.abs() > 1e-9).collect();
                assert_eq!(tops.len(), 1);
                for f in tops {
                    let o = f.origin();
                    close(o.x + o.y, 1.);
                    close(o.z, 10.);
                    close(f.z().x / f.z().z, slope);
                    close(f.z().y / f.z().z, slope);
                }
            }
        }
    });
}
