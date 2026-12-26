// Written for solidcorex. Apache-2.0.
//! Flats of a round bar that meet in an edge, moved until they part (PF7700, PF8021).
use super::bar::{flat, in_both};
use super::*;

/// A bar of radius 11 about Z from -8.5 to `top`, with flats at (degrees from X, distance).
fn stock(flats: &[(f64, f64)], top: f64, cx: &mut Cx<'_>) -> Brep {
    let mut b = scx_make::cylinder(&frame(0., 0., -8.5), mm(11.), mm(top + 8.5), cx)
        .unwrap()
        .body;
    for &(degrees, h) in flats {
        b = flat(&b, degrees, Vec3::Y, h, cx);
    }
    b
}

/// What a flat `h` from the middle of the disk of radius 11 takes of its area.
fn segment(h: f64) -> f64 {
    let half = ((11. - h) * (11. + h)).sqrt();
    121. * scx_num::fmath::atan2(half, h) - h * half
}

/// The face with outward normal `n`.
fn facing(b: &Brep, n: Vec3) -> FaceId {
    all_facing(b, n).next().unwrap()
}

fn at(degrees: f64) -> Vec3 {
    let a = degrees.to_radians();
    Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.)
}

/// The area of a square corner past the disk of radius 11, of two flats 60 degrees apart at
/// `d`: the kite to the corner less the 60 degrees of the disk it covers.
fn past_the_wall(d: f64) -> f64 {
    let half = ((11. - d) * (11. + d)).sqrt();
    let sixth = std::f64::consts::PI / 6.;
    let bar = d * half + 121. * (sixth - scx_num::fmath::atan2(half, d));
    d * d / 3_f64.sqrt() - bar
}

/// The volume of the disk less segments that do not overlap, `long` high.
fn apart(long: f64, flats: &[f64]) -> f64 {
    let cut: f64 = flats.iter().map(|&h| segment(h)).sum();
    long * (121. * std::f64::consts::PI - cut)
}

/// Two flats 40 degrees apart at 10 meet 10.64 from the axis. With one of them, or both, further
/// out they do not meet inside the bar, and the wall stands between them again.
#[test]
fn two_flats_that_part_leave_the_wall_between_them() {
    in_both(|cx| {
        let b = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let [x, y] = [0., 40.].map(|a| facing(&b, at(a)));
        let top = facing(&b, Vec3::Z);
        for d in [0.7, 0.8, 0.95] {
            let made = direct::move_faces(&b, &[x], Motion::Offset(mm(d)), cx).unwrap();
            no_tool(&made.changes);
            let want = apart(17., &[10. + d, 10.]);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
            assert_eq!(made.body.faces().count(), 6);
            for id in [x, y] {
                assert_eq!(made.changes.faces.kept(id).len(), 1);
            }
            // The same with the other flat, and with the top moved in the same edit.
            let both = direct::move_faces(&b, &[y, top], Motion::Offset(mm(d)), cx).unwrap();
            no_tool(&both.changes);
            let want = apart(17. + d, &[10. + d, 10.]);
            assert!((valid(&both.body, cx) - want).abs() < 1e-6, "{d}");
            let both = direct::move_faces(&b, &[x, y], Motion::Offset(mm(d)), cx).unwrap();
            no_tool(&both.changes);
            let want = apart(17., &[10. + d, 10. + d]);
            assert!((valid(&both.body, cx) - want).abs() < 1e-6, "{d}");
        }
        // At the wall and past it that flat is gone.
        for d in [1., 1.4, 5.] {
            let made = direct::move_faces(&b, &[x], Motion::Offset(mm(d)), cx).unwrap();
            assert!(
                (valid(&made.body, cx) - apart(17., &[10.])).abs() < 1e-6,
                "{d}"
            );
            assert!(made.changes.faces.kept(x).is_empty());
            assert!(made.report.warnings.is_empty());
        }
    });
}

/// PF7977. Flats 25 degrees apart, 10.5 and 10.4 from the axis, meet inside the bar until both go
/// 0.29 further out. Moved together with the top, in any order of the picks, or one by one, they
/// leave the wall between them.
#[test]
fn two_flats_and_the_end_moved_together_leave_the_wall_between_them() {
    in_both(|cx| {
        let b = stock(&[(0., 10.5), (25., 10.4)], 8.5, cx);
        let faces = [at(0.), at(25.), Vec3::Z].map(|n| facing(&b, n));
        for (d, e) in [(0.3, 0.3), (0.4, 0.4), (0.4, 2.), (0.4, -2.), (0.45, 0.)] {
            let want = apart(17. + e, &[10.5 + d, 10.4 + d]);
            let to = |b: &Brep, i: usize, id: FaceId| {
                let (n, by) = [(at(0.), d), (at(25.), d), (Vec3::Z, e)][i];
                let s = b.face(id).unwrap().surface();
                (id, s.transformed(&Affine::translation(n * by)).unwrap().0)
            };
            for order in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let with = order.map(|i| to(&b, i, faces[i]));
                let made = direct::replace_faces(&b, &with, cx).unwrap();
                no_tool(&made.changes);
                assert!(
                    (valid(&made.body, cx) - want).abs() < 1e-6,
                    "{d} {e} {order:?}"
                );
                assert_eq!(made.body.faces().count(), 6);
                for id in faces {
                    assert_eq!(made.changes.faces.kept(id).len(), 1);
                }
                let mut step = b.clone();
                for i in order {
                    let id = facing(&step, [at(0.), at(25.), Vec3::Z][i]);
                    let with = [to(&step, i, id)];
                    step = direct::replace_faces(&step, &with, cx).unwrap().body;
                }
                assert!((valid(&step, cx) - want).abs() < 1e-6, "{d} {e} {order:?}");
            }
        }
    });
}

/// Short of the wall the corner stays, and it can come back from outside: from the parted flats
/// the way in gives the corner again.
#[test]
fn flats_that_part_can_meet_again() {
    in_both(|cx| {
        let b = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let first = valid(&b, cx);
        let x = facing(&b, at(0.));
        let near = direct::move_faces(&b, &[x], Motion::Offset(mm(0.1)), cx).unwrap();
        assert_eq!(near.body.faces().count(), 5);
        let far = direct::move_faces(&b, &[x], Motion::Offset(mm(0.8)), cx).unwrap();
        let x = far.changes.faces.kept(x)[0];
        let back = direct::move_faces(&far.body, &[x], Motion::Offset(mm(-0.8)), cx).unwrap();
        assert!((valid(&back.body, cx) - first).abs() < 1e-6);
        assert_eq!(back.body.faces().count(), 5);
    });
}

/// The flat between two others is used up only outside the bar: the wall stands on both sides of
/// it first, and all the way between the other two once it is gone.
#[test]
fn the_middle_of_three_flats_leaves_the_wall_on_both_sides() {
    in_both(|cx| {
        let b = stock(&[(0., 10.), (40., 10.), (80., 10.)], 8.5, cx);
        let mid = facing(&b, at(40.));
        for (d, faces) in [(0.7, 8), (0.95, 8), (1.2, 6), (5., 6)] {
            let made = direct::move_faces(&b, &[mid], Motion::Offset(mm(d)), cx).unwrap();
            no_tool(&made.changes);
            let want = apart(17., &[10., (10. + d).min(11.), 10.]);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
            assert_eq!(made.body.faces().count(), faces, "{d}");
        }
    });
}

/// A plate with a bulged end is not read as a bar: its square corners stay square wherever they go, inside
/// the circle of the bulge or outside it.
#[test]
fn the_corners_of_a_plate_with_a_bulged_end_stay_square() {
    in_both(|cx| {
        // The disk's part with x over -6, less the segments past y = 8 and y = -8.
        let block = scx_make::block(&frame(-6., -8., -8.5), [mm(30.), mm(16.), mm(17.)], cx)
            .unwrap()
            .body;
        let disk = stock(&[], 8.5, cx);
        let b = scx_boolean::boolean(&disk, &block, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let first = valid(&b, cx);
        let back = facing(&b, -Vec3::X);
        for d in [1., 3., 6., 20.] {
            let made = direct::move_faces(&b, &[back], Motion::Offset(mm(d)), cx).unwrap();
            assert!(
                (valid(&made.body, cx) - first - 16. * 17. * d).abs() < 1e-6,
                "{d}"
            );
            assert_eq!(made.body.faces().count(), 6);
            // An end alone slides. With the top it is read as flats that may part.
            let picks = [back, facing(&b, Vec3::Z)];
            let made = direct::move_faces(&b, &picks, Motion::Offset(mm(d)), cx).unwrap();
            let want = (first / 17. + 16. * d) * (17. + d);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
            assert_eq!(made.body.faces().count(), 6);
        }
    });
}

/// The same corner on a bar with a chamfer round its top, where the edge ends on the cone.
#[test]
fn flats_part_below_a_chamfered_rim() {
    in_both(|cx| {
        // The cylinder with a chamfer of 1 by 1 round its top.
        let cut = |flats: &[(f64, f64)], cx: &mut Cx<'_>| {
            let post = stock(&[], 8.5, cx);
            let rim = post
                .edges()
                .find(|e| (e.start().point().z - 8.5).abs() < 1e-9 && e.fins().count() == 2)
                .unwrap()
                .id();
            let mut b = scx_blend::blend(
                &post,
                &[BlendAsk {
                    edges: vec![rim],
                    size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
                    section: Section::Chord,
                }],
                cx,
            )
            .unwrap()
            .done
            .body;
            for &(a, h) in flats {
                b = flat(&b, a, Vec3::Y, h, cx);
            }
            b
        };
        let b = cut(&[(0., 10.), (40., 10.)], cx);
        let x = facing(&b, at(0.));
        for d in [0.7, 0.95] {
            let want = cut(&[(0., 10. + d), (40., 10.)], cx);
            // Built right, or refused by name: never with the corner outside the bar.
            // Refused, by name: the flat does not come off the cone. Not built with the corner
            // outside the bar.
            if let Ok(made) = direct::move_faces(&b, &[x], Motion::Offset(mm(d)), cx) {
                assert!(
                    (valid(&made.body, cx) - valid(&want, cx)).abs() < 1e-6,
                    "{d}"
                );
            }
        }
    });
}

/// On a bar leaning by 0.04 the common edge leaves the wall part of the way along. That end
/// slides along the wall: the edge is there as far as it is inside, and no further.
#[test]
fn an_edge_that_leaves_a_leaning_bar_part_way_ends_on_the_wall() {
    in_both(|cx| {
        let s = 0.04_f64;
        let axis = Vec3::new(-s, 0., (1. - s * s).sqrt());
        let at_end = Frame::new(Point3::ORIGIN - axis * 8.5, axis, Vec3::Y).unwrap();
        let mut b = scx_make::cylinder(&at_end, mm(11.), mm(17.), cx)
            .unwrap()
            .body;
        for a in [0., 34.] {
            b = flat(&b, a, Vec3::Y, 10.5, cx);
        }
        let x = facing(&b, at(0.));
        // Integrals over the disk's sections, no kernel in them.
        for (d, want) in [(-0.3, 6_351.265_696_0), (0.1, 6_396.329_351_3)] {
            let made = direct::move_faces(&b, &[x], Motion::Offset(mm(d)), cx).unwrap();
            let got = valid(&made.body, cx);
            assert!((got - want).abs() < 1e-6, "{d}: {got}");
            no_tool(&made.changes);
        }
    });
}

/// Two flats 60 degrees apart, both moved out by 5. Cut at 5.5, half the radius, the wall goes
/// exactly half a turn and the corner stays square whichever way the bar is turned. Cut a tenth
/// shallower the wall comes back, a tenth deeper the corner is square again.
#[test]
fn half_a_turn_of_wall_reads_the_same_whichever_way_it_faces() {
    in_both(|cx| {
        for k in [0., 249., 300.] {
            for (h, faces) in [(5.4, 5), (5.5, 5), (5.6, 6)] {
                let b = stock(&[(k, h), (k + 60., h)], 8.5, cx);
                let pick = [k, k + 60.].map(|a| facing(&b, at(a)));
                let made = direct::move_faces(&b, &pick, Motion::Offset(mm(5.)), cx).unwrap();
                let d = h + 5.;
                let round = apart(17., &[d, d]);
                let want = if faces == 5 {
                    round + 17. * past_the_wall(d)
                } else {
                    round
                };
                assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{k} {h}");
                assert_eq!(made.body.faces().count(), faces, "{k} {h}");
            }
        }
    });
}

/// A vertex that only parts a straight edge in two changes nothing, at the height the wall is
/// read and beside it, on an edge of the wall and on the one the flats share.
#[test]
fn a_vertex_on_a_straight_edge_does_not_change_the_wall() {
    in_both(|cx| {
        let whole = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let upright: Vec<_> = whole
            .edges()
            .filter(|e| {
                (e.start().point() - e.end().point())
                    .cross(Vec3::Z)
                    .length()
                    < 1e-9
            })
            .filter(|e| {
                let [i, j] = e.fins().map(|f| f.face).collect::<Vec<_>>()[..] else {
                    return false;
                };
                i != j
            })
            .collect();
        assert_eq!(upright.len(), 3);
        let mut stocks = vec![whole.clone()];
        for e in &upright {
            let scx_brep::EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!("a straight edge");
            };
            for past in [0., 0.001] {
                let t = interval.mid() + past;
                let split = scx_local::split_edge(&whole, e.id(), t, cx).unwrap();
                assert_eq!(split.done.body.edges().count(), whole.edges().count() + 1);
                stocks.push(split.done.body);
            }
        }
        for (k, b) in stocks.iter().enumerate() {
            let [x, y] = [0., 40.].map(|a| facing(b, at(a)));
            for (picks, flats) in [
                (&[x, y][..], [10.8, 10.8]),
                (&[x], [10.8, 10.]),
                (&[y], [10., 10.8]),
            ] {
                let made = direct::move_faces(b, picks, Motion::Offset(mm(0.8)), cx).unwrap();
                let v = valid(&made.body, cx);
                assert!((v - apart(17., &flats)).abs() < 1e-6, "{k} {flats:?} {v}");
                assert_eq!(made.body.faces().count(), 6, "{k} {flats:?}");
            }
        }
    });
}

/// `b` with its face `id` cut along `z = 0`, in two or, where its seam stays an edge, in three.
fn cut_level(b: &Brep, id: FaceId, curve: scx_curve::Curve, cx: &mut Cx<'_>) -> Brep {
    let cut = scx_boolean::Cut::whole(curve);
    let made = scx_boolean::imprint_curves(b, id, &[cut], cx).unwrap();
    let made = made.done.body;
    assert!([1, 2].contains(&(made.faces().count() - b.faces().count())));
    made
}

/// A wall cut in two level with the middle of the flats' edge is not read there. The edit is
/// refused by name and no corner is left outside the bar.
#[test]
fn a_wall_that_cannot_be_read_is_refused() {
    in_both(|cx| {
        let b = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let round =
            scx_curve::Circle::new(frame(0., 0., 0.), mm(11.), scx_num::frame::Sense::Forward)
                .unwrap();
        let b = cut_level(&b, wall, scx_curve::Curve::Circle(round), cx);
        let [x, y] = [0., 40.].map(|a| facing(&b, at(a)));
        let refused = direct::move_faces(&b, &[x], Motion::Offset(mm(0.8)), cx).unwrap_err();
        let said = format!("{refused:?}");
        assert!(said.contains("TopologyChanges"), "{said}");
        for id in [x, y] {
            assert!(said.contains(&format!("{id:?}")), "{said}");
        }
        // Short of the wall there is nothing to read.
        let near = direct::move_faces(&b, &[x], Motion::Offset(mm(0.1)), cx).unwrap();
        assert_eq!(near.body.faces().count(), 6);
    });
}

/// The bulge of a plate goes less than half way round whatever its contour is cut into: its
/// corners stay square where the contour is not read.
#[test]
fn a_plate_whose_side_is_cut_level_keeps_its_square_corners() {
    in_both(|cx| {
        let block = scx_make::block(&frame(-6., -8., -8.5), [mm(30.), mm(16.), mm(17.)], cx)
            .unwrap()
            .body;
        let disk = stock(&[], 8.5, cx);
        let b = scx_boolean::boolean(&disk, &block, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let first = valid(&b, cx);
        let side = facing(&b, -Vec3::Y);
        let line = scx_curve::Line::new(Point3::new(0., -8., 0.), Vec3::X).unwrap();
        let b = cut_level(&b, side, scx_curve::Curve::Line(line), cx);
        let picks = [facing(&b, -Vec3::X), facing(&b, Vec3::Z)];
        for d in [1., 3., 6.] {
            let made = direct::move_faces(&b, &picks, Motion::Offset(mm(d)), cx).unwrap();
            let v = valid(&made.body, cx);
            let want = (first / 17. + 16. * d) * (17. + d);
            assert!((v - want).abs() < 1e-6, "{d} {v} {want}");
        }
    });
}

/// A bar of radius 0.55 and height 0.85 times `size` about the origin, its seam on X, with flats
/// `h` from its axis at the angles.
fn small(size: f64, h: f64, flats: &[f64], cx: &mut Cx<'_>) -> Brep {
    let at = frame(0., 0., -0.425 * size);
    let mut b = scx_make::cylinder(&at, mm(0.55 * size), mm(0.85 * size), cx)
        .unwrap()
        .body;
    for &degrees in flats {
        b = flat(&b, degrees, Vec3::Y, h * size, cx);
    }
    b
}

/// The wall of `b` cut in two level with the origin.
fn wall_cut(b: &Brep, r: f64, cx: &mut Cx<'_>) -> Brep {
    let mut walls = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
    let wall = walls.next().unwrap().id();
    assert!(walls.next().is_none());
    let sense = scx_num::frame::Sense::Forward;
    let round = scx_curve::Circle::new(frame(0., 0., 0.), mm(r), sense).unwrap();
    cut_level(b, wall, scx_curve::Curve::Circle(round), cx)
}

/// How far a wall goes is an angle at every size: a small bar whose wall cannot be read is
/// refused as a large one is, with the wall's seam on a flat and inside the wall.
#[test]
fn a_wall_that_cannot_be_read_is_refused_at_every_size() {
    in_both(|cx| {
        for size in [1., 2., 20.] {
            for first in [0., 180.] {
                let angles = [first, first + 40.];
                let whole = small(size, 0.5, &angles, cx);
                let cut = wall_cut(&whole, 0.55 * size, cx);
                for (picks, hs) in [
                    (&[0_usize][..], [0.54, 0.5]),
                    (&[1], [0.5, 0.54]),
                    (&[0, 1], [0.54, 0.54]),
                ] {
                    let by = Motion::Offset(mm(0.04 * size));
                    let ids = |b: &Brep| -> Vec<FaceId> {
                        picks.iter().map(|&i| facing(b, at(angles[i]))).collect()
                    };
                    let made = direct::move_faces(&whole, &ids(&whole), by, cx).unwrap();
                    // The segments scale from the disk of radius 11.
                    let to = size / 20.;
                    let cube = to * to * to;
                    let want = apart(17., &hs.map(|h| h * 20.)) * cube;
                    let v = valid(&made.body, cx);
                    assert!(
                        (v - want).abs() < 1e-7 * cube.max(1e-3),
                        "{size} {v} {want}"
                    );
                    let refused = direct::move_faces(&cut, &ids(&cut), by, cx);
                    let said =
                        format!("{:?}", refused.map(|m| m.body.faces().count()).unwrap_err());
                    assert!(said.contains("TopologyChanges"), "{size} {said}");
                    for a in angles {
                        let id = facing(&cut, at(a));
                        assert!(said.contains(&format!("{id:?}")), "{size} {said}");
                    }
                }
            }
        }
    });
}

/// A wall that goes less than half way round and cannot be read keeps the square corner at every
/// size, with the seam inside the wall and on a flat.
#[test]
fn a_short_wall_that_cannot_be_read_keeps_its_square_corner_at_every_size() {
    in_both(|cx| {
        for size in [1., 2., 20.] {
            // From the disk of radius 11: flats 60 degrees apart at 4.6 leave 170 degrees.
            let to = size / 20.;
            let cube = to * to * to;
            for first in [0., 180.] {
                let angles = [first, first + 60.];
                let whole = small(size, 0.23, &angles, cx);
                let cut = wall_cut(&whole, 0.55 * size, cx);
                for (b, faces) in [(&whole, 5), (&cut, 6)] {
                    let ids = angles.map(|a| facing(b, at(a)));
                    let by = Motion::Offset(mm(5.4 * to));
                    let made = direct::move_faces(b, &ids, by, cx).unwrap();
                    let want = (apart(17., &[10., 10.]) + 17. * past_the_wall(10.)) * cube;
                    let v = valid(&made.body, cx);
                    assert!(
                        (v - want).abs() < 1e-6 * cube.max(1e-3),
                        "{size} {v} {want}"
                    );
                    assert_eq!(made.body.faces().count(), faces);
                }
            }
        }
    });
}

/// A plate with a bulged end over a round foot of the bulge's radius, a neck between them. The
/// foot goes all the way round, at another height: the corners stay square where the bulge
/// cannot be read.
#[test]
fn a_foot_below_a_bulge_that_cannot_be_read_does_not_count() {
    in_both(|cx| {
        for (half, d) in [(8., 5.), (10., 1.), (10., 3.)] {
            let at = frame(-4., -half, -8.5);
            let block = scx_make::block(&at, [mm(30.), mm(2. * half), mm(17.)], cx)
                .unwrap()
                .body;
            let disk = stock(&[], 8.5, cx);
            let plate = scx_boolean::boolean(&disk, &block, scx_boolean::BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            let plate = wall_cut(&plate, 11., cx);
            let mut b = plate;
            for (z, r) in [(-12.5, 3.), (-16.5, 11.)] {
                let under = scx_make::cylinder(&frame(0., 0., z), mm(r), mm(4.), cx)
                    .unwrap()
                    .body;
                b = scx_boolean::boolean(&b, &under, scx_boolean::BooleanOp::Union, cx)
                    .unwrap()
                    .body;
            }
            let first = valid(&b, cx);
            let back = facing(&b, -Vec3::X);
            let made = direct::move_faces(&b, &[back], Motion::Offset(mm(d)), cx).unwrap();
            let v = valid(&made.body, cx);
            assert!(
                (v - first - 2. * half * 17. * d).abs() < 1e-6,
                "{half} {d} {v}"
            );
        }
    });
}

/// A plate with a bulged end right on a round foot of the bulge's radius: the wall and the foot are
/// one face, which goes all the way round. The bulge goes less than half way at the height of the
/// corners, so they stay square where its contour cannot be read, a side or the wall being cut
/// level with it. By hand: under the bulge `w (121 - w^2)^(1/2) + 121 asin (w/11) + 8 w` over
/// 17, and the foot.
#[test]
fn a_foot_right_under_a_bulge_that_cannot_be_read_does_not_count() {
    in_both(|cx| {
        for size in [1., 0.05] {
            for (half, d) in [(5., 1.), (8., 5.), (10., 1.), (10., 3.)] {
                let at = frame(-4. * size, -half * size, -8.5 * size);
                let sides = [30., 2. * half, 17.].map(|x| mm(x * size));
                let block = scx_make::block(&at, sides, cx).unwrap().body;
                let mut disk = |z: f64, long: f64| {
                    let at = frame(0., 0., z * size);
                    scx_make::cylinder(&at, mm(11. * size), mm(long * size), cx)
                        .unwrap()
                        .body
                };
                let (bar, under) = (disk(-8.5, 17.), disk(-12.5, 4.));
                let op = scx_boolean::BooleanOp::Intersect;
                let plate = scx_boolean::boolean(&bar, &block, op, cx).unwrap().body;
                let op = scx_boolean::BooleanOp::Union;
                let b = scx_boolean::boolean(&plate, &under, op, cx).unwrap().body;
                let side = facing(&b, -Vec3::Y);
                let line = Point3::new(0., -half * size, 0.);
                let line = scx_curve::Line::new(line, Vec3::X).unwrap();
                let side = cut_level(&b, side, scx_curve::Curve::Line(line), cx);
                let out = (121. - half * half).sqrt();
                let area = half * out + 121. * scx_num::fmath::atan2(half, out) + 8. * half;
                for (what, b) in [("side", side), ("wall", wall_cut(&b, 11. * size, cx))] {
                    let back = facing(&b, -Vec3::X);
                    let made =
                        direct::move_faces(&b, &[back], Motion::Offset(mm(d * size)), cx).unwrap();
                    let v = valid(&made.body, cx) / (size * size * size);
                    let want = (area + 2. * half * d) * 17. + 484. * std::f64::consts::PI;
                    assert!(
                        (v - want).abs() < 2e-6,
                        "{size} {half} {d} {what} {v} {want}"
                    );
                }
            }
        }
    });
}

/// A bar of more than half a turn right on such a foot. Neither flat can come off, as the foot
/// stands out past both, so the edit is refused by their names, whether its wall is read or is cut
/// level with the middle of their edge. Its square corner would be outside the bar.
#[test]
fn a_bar_right_on_a_foot_is_refused_read_or_not() {
    in_both(|cx| {
        let bar = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let under = scx_make::cylinder(&frame(0., 0., -12.5), mm(11.), mm(4.), cx)
            .unwrap()
            .body;
        let op = scx_boolean::BooleanOp::Union;
        let whole = scx_boolean::boolean(&bar, &under, op, cx).unwrap().body;
        let cut = wall_cut(&whole, 11., cx);
        for b in [&whole, &cut] {
            let ids = [0., 40.].map(|a| facing(b, at(a)));
            for picks in [&ids[..1], &ids[1..], &ids[..]] {
                let made = direct::move_faces(b, picks, Motion::Offset(mm(0.8)), cx);
                let said = format!("{:?}", made.map(|m| m.body.faces().count()).unwrap_err());
                assert!(said.contains("TopologyChanges"), "{said}");
                for id in ids {
                    assert!(said.contains(&format!("{id:?}")), "{said}");
                }
            }
        }
    });
}

/// `a` and `b`, apart from each other, as one body.
fn beside(a: &Brep, b: &Brep, cx: &Cx<'_>) -> Brep {
    scx_brep::compound(&[a, b], cx.doc).unwrap().0
}

fn block(x: f64, y: f64, z: f64, sides: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&frame(x, y, z), sides.map(mm), cx)
        .unwrap()
        .body
}

/// PF9306, PF9167. The wall comes back whatever else is in the body: a loose cube before the bar
/// or after it, one with a side in the plane the flat goes to, a second bar edited with it, and a
/// box around the bar.
#[test]
fn flats_part_on_a_bar_beside_other_lumps() {
    in_both(|cx| {
        let bar = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        for d in [0.7, 0.8] {
            let want = apart(17., &[10. + d, 10.]);
            // The cube's side at 10 + d lies in the plane asked for.
            for x in [30., 10. + d] {
                let cube = block(x, 20., 0., [5.; 3], cx);
                for b in [beside(&bar, &cube, cx), beside(&cube, &bar, cx)] {
                    let made =
                        direct::move_faces(&b, &[facing_at(&b, 10.)], Motion::Offset(mm(d)), cx)
                            .unwrap();
                    no_tool(&made.changes);
                    assert!(
                        (valid(&made.body, cx) - want - 125.).abs() < 1e-6,
                        "{d} {x}"
                    );
                    assert_eq!(made.body.lumps().count(), 2);
                    assert_eq!(made.body.faces().count(), 12);
                }
            }
            // Both bars, the second 50 along Y.
            let far = Affine::translation(Vec3::Y * 50.);
            let mut other = bar.edit();
            other.transform(&far, cx.doc).unwrap();
            let other = other.finish(cx.doc).unwrap().0;
            let b = beside(&bar, &other, cx);
            let picks: Vec<FaceId> = all_facing(&b, Vec3::X).collect();
            assert_eq!(picks.len(), 2);
            let made = direct::move_faces(&b, &picks, Motion::Offset(mm(d)), cx).unwrap();
            no_tool(&made.changes);
            assert!((valid(&made.body, cx) - 2. * want).abs() < 1e-6, "{d}");
            assert_eq!(made.body.lumps().count(), 2);
            // In the cavity of a box.
            let shell = scx_boolean::boolean(
                &block(-20., -20., -20., [40.; 3], cx),
                &block(-15., -15., -15., [30.; 3], cx),
                scx_boolean::BooleanOp::Subtract,
                cx,
            )
            .unwrap()
            .body;
            let b = scx_boolean::boolean(&shell, &bar, scx_boolean::BooleanOp::Union, cx)
                .unwrap()
                .body;
            assert_eq!(b.lumps().count(), 2);
            let made =
                direct::move_faces(&b, &[facing_at(&b, 10.)], Motion::Offset(mm(d)), cx).unwrap();
            assert!((valid(&made.body, cx) - want - 37000.).abs() < 1e-6, "{d}");
        }
    });
}

/// The plane faces with outward normal `n`.
fn all_facing(b: &Brep, n: Vec3) -> impl Iterator<Item = FaceId> {
    b.faces()
        .filter(move |f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let z = p.frame().z().as_vec();
            let out = f.shell(scx_brep::FaceSide::Back).region().is_solid();
            ((if out { z } else { -z }) - n).length() < 1e-9
        })
        .map(scx_brep::Face::id)
}

/// The face with outward normal X at `x`.
fn facing_at(b: &Brep, x: f64) -> FaceId {
    all_facing(b, Vec3::X)
        .find(|&f| {
            b.face(f)
                .unwrap()
                .uses()
                .all(|u| (u.edge().start().point().x - x).abs() < 1e-9)
        })
        .unwrap()
}

/// A lump that stands where the wall would be back, in front of the flat, is not run into: the
/// move is refused, or right.
#[test]
fn a_lump_in_front_of_the_flat_is_not_swallowed() {
    in_both(|cx| {
        let bar = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        for (x, side) in [(10.2, 0.1), (10.75, 0.1), (10.2, 3.)] {
            let cube = block(x, -0.05, 0., [side; 3], cx);
            let b = beside(&bar, &cube, cx);
            let made = direct::move_faces(&b, &[facing_at(&b, 10.)], Motion::Offset(mm(0.7)), cx);
            if let Ok(made) = made {
                let want = apart(17., &[10.7, 10.]) + side * side * side;
                assert!(x > 10.7, "{x} {side}");
                assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{x} {side}");
            }
        }
    });
}

/// `b` with its round walls written as nets, and with `rims` their edges too.
fn as_nets(b: &Brep, rims: bool, doc: Document) -> Brep {
    let mut draft = b.edit();
    let mut beside = std::collections::BTreeSet::new();
    for f in b.faces() {
        if matches!(f.surface(), Surface::Cylinder(_)) {
            for u in f.uses().filter(|_| rims) {
                let e = u.edge();
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    panic!()
                };
                let net = curve.nurbs_over(*interval).unwrap();
                draft.edge_mut(e.id()).unwrap().shape = scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Nurbs(std::sync::Arc::new(net)),
                    interval: *interval,
                };
                beside.extend(e.fins().map(|f| f.face));
            }
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface =
                Surface::Nurbs(std::sync::Arc::new(net).with_smooth_periods());
            beside.insert(f.id());
        }
    }
    for id in beside {
        draft
            .write_pcurves_fitting(
                id,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// PF9147, and PF9375 with the edges of the wall nets too. A wall written as nets gives the analytic wall's answer where it is proved to be the
/// cylinder of its rims. With geometry promotion off it stays a net: the flats that part are
/// refused by name, and those that still meet, and a plate's square corners, stay as they are.
#[test]
fn flats_that_part_on_a_wall_of_nets_are_right_or_refused_by_name() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    for (proofs, off, rims) in [
        (Proofs::Prove, false, false),
        (Proofs::Sample, false, false),
        (Proofs::Prove, true, false),
        (Proofs::Sample, true, false),
        (Proofs::Prove, false, true),
        (Proofs::Sample, false, true),
        (Proofs::Prove, true, true),
        (Proofs::Sample, true, true),
    ] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(off);
        let (doc, stop) = (Document::default(), Stop::new());
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = as_nets(&stock(&[(0., 10.), (40., 10.)], 8.5, cx), rims, doc);
        let [x, y] = [0., 40.].map(|a| facing(&b, at(a)));
        let top = facing(&b, Vec3::Z);
        for d in [0.7, 0.8] {
            for (picks, long, flats) in [
                (vec![x], 17., [10. + d, 10.]),
                (vec![x, y], 17., [10. + d, 10. + d]),
                (vec![y, top], 17. + d, [10., 10. + d]),
            ] {
                let made = direct::move_faces(&b, &picks, Motion::Offset(mm(d)), cx);
                if off {
                    let e = format!("{:?}", made.unwrap_err());
                    assert!(
                        e.contains(&format!("{x:?}")) && e.contains(&format!("{y:?}")),
                        "{e}"
                    );
                } else {
                    let made = made.unwrap();
                    no_tool(&made.changes);
                    let want = apart(long, &flats);
                    assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
                }
            }
        }
        let near = direct::move_faces(&b, &[x], Motion::Offset(mm(0.1)), cx).unwrap();
        assert_eq!(near.body.faces().count(), 5);
        // Turned, no rim is level in the axes of space.
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.7);
        let mut draft = stock(&[(0., 10.), (40., 10.)], 8.5, cx).edit();
        draft.transform(&turn.unwrap(), &doc).unwrap();
        let turned = as_nets(&draft.finish(&doc).unwrap().0, rims, doc);
        let made = direct::move_faces(&turned, &[x], Motion::Offset(mm(0.7)), cx);
        assert_eq!(made.is_err(), off);
        if let Ok(made) = made {
            let want = apart(17., &[10.7, 10.]);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6);
        }
        // A plate with a bulged end: 16 wide, its back moved out with the top.
        let half = block(-6., -8., -8.5, [30., 16., 17.], cx);
        let disk = stock(&[], 8.5, cx);
        let plate = scx_boolean::boolean(&disk, &half, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let first = valid(&plate, cx);
        let plate = as_nets(&plate, rims, doc);
        let picks = [facing(&plate, -Vec3::X), facing(&plate, Vec3::Z)];
        for d in [1., 3., 6.] {
            let made = direct::move_faces(&plate, &picks, Motion::Offset(mm(d)), cx).unwrap();
            let want = (first / 17. + 16. * d) * (17. + d);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
        }
    }
}

/// PF9376. Flats square to each other at 8 and 7 that still meet in the bar: the 7 one and the top
/// moved out run the net of the wall on. Its two sides stay apart, so the body is clean.
#[test]
fn a_net_wall_that_runs_on_does_not_meet_itself() {
    in_both(|cx| {
        let doc = *cx.doc;
        let b = as_nets(&stock(&[(0., 8.), (90., 7.)], 8.5, cx), false, doc);
        let picks = [facing(&b, at(90.)), facing(&b, Vec3::Z)];
        for d in [0.1, 0.4] {
            let made = direct::move_faces(&b, &picks, Motion::Offset(mm(d)), cx).unwrap();
            // Both flats' segments hold the corner past them: the area under the circle from the
            // one flat to where the other leaves it, less the other's height.
            let h = 7. + d;
            let under = |x: f64| {
                let y = ((11. - x) * (11. + x)).sqrt();
                0.5 * (x * y + 121. * scx_num::fmath::atan2(x, y))
            };
            let far = ((11. - h) * (11. + h)).sqrt();
            let both = under(far) - under(8.) - h * (far - 8.);
            let want = apart(17. + d, &[8., h]) + (17. + d) * both;
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
        }
    });
}

/// `b` with its faces `ids` written as nets of degree 3 both ways, an inner control point of
/// each moved `out` along the normal.
pub(super) fn as_cubics(b: &Brep, ids: &[FaceId], out: f64, doc: Document) -> Brep {
    use scx_nurbs_surface::{NurbsSurface, ParamAxis};
    let mut draft = b.edit();
    for &id in ids {
        let f = b.face(id).unwrap();
        let Surface::Plane(plane) = f.surface() else {
            panic!()
        };
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        let net = net.elevate(ParamAxis::U, 2).unwrap();
        let net = net.elevate(ParamAxis::V, 2).unwrap();
        let knots = [ParamAxis::U, ParamAxis::V].map(|a| net.knot_vector(a).clone());
        let points = net.points();
        let n = plane.frame().z().as_vec() * out;
        let mut at = points.points().to_vec();
        let [x, y, z] = at.get_mut(5).unwrap();
        (*x, *y, *z) = (*x + n.x, *y + n.y, *z + n.z);
        let points = scx_nurbs_surface::Net::new(points.nrows(), points.ncols(), at).unwrap();
        let [u, v] = knots;
        let net = NurbsSurface::new(u, v, points, None).unwrap();
        draft.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        draft.write_pcurves(id, &doc).unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// PF9508. The flats themselves written as nets, both or one of them, with the rest of the bar
/// or alone: the planes' answer where the nets are proved to be planes. With geometry promotion
/// off, or a net that is not quite flat, the flats that part are refused by name. Those that
/// still meet are built.
#[test]
fn parted_flats_that_are_nets_are_right_or_refused_by_name() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    for (proofs, off) in [
        (Proofs::Prove, false),
        (Proofs::Sample, false),
        (Proofs::Prove, true),
        (Proofs::Sample, true),
    ] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(off);
        let (doc, stop) = (Document::default(), Stop::new());
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let bar = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let [x, y] = [0., 40.].map(|a| facing(&bar, at(a)));
        let top = facing(&bar, Vec3::Z);
        let keep = |flats: &[FaceId]| -> Vec<FaceId> {
            let all = bar.faces().map(scx_brep::Face::id);
            all.filter(|f| !flats.contains(f)).collect()
        };
        let twin = |keep: &[FaceId]| scx_bodyq::nurbs_twin(&bar, keep).unwrap().body;
        for (name, b, named) in [
            ("all", twin(&[]), off),
            ("both", twin(&keep(&[x, y])), off),
            ("one", twin(&keep(&[y])), off),
            ("cubic", as_cubics(&bar, &[x, y], 0., doc), off),
            ("bulged", as_cubics(&bar, &[x], 1e-6, doc), true),
        ] {
            let say = |e: scx_offset::OffsetError| {
                let e = format!("{e:?}");
                assert!(e.contains("TopologyChanges"), "{name} {e}");
                for id in [x, y] {
                    assert!(e.contains(&format!("{id:?}")), "{name} {e}");
                }
            };
            for d in [0.7, 0.8, 1.4] {
                let out = |h: f64| (h + d).min(11.);
                for (picks, long, flats) in [
                    (vec![x], 17., [out(10.), 10.]),
                    (vec![x, y], 17., [out(10.), out(10.)]),
                    (vec![y, top], 17. + d, [10., out(10.)]),
                ] {
                    match direct::move_faces(&b, &picks, Motion::Offset(mm(d)), cx) {
                        Ok(made) => {
                            assert!(!named, "{name} {d}");
                            no_tool(&made.changes);
                            let v = valid(&made.body, cx);
                            assert!((v - apart(long, &flats)).abs() < 1e-6, "{name} {d} {v}");
                        }
                        Err(e) => {
                            assert!(named, "{name} {d} {e:?}");
                            say(e);
                        }
                    }
                }
            }
            // Each by its own distance, to where its own surface goes.
            let with = [(x, 0., 0.8), (y, 40., 0.5)].map(|(id, a, d)| {
                let go = Affine::translation(at(a) * d);
                let on = b.face(id).unwrap().surface();
                (id, on.transformed(&go).unwrap().0)
            });
            match direct::replace_faces(&b, &with, cx) {
                Ok(made) => {
                    assert!(!named, "{name}");
                    let v = valid(&made.body, cx);
                    assert!((v - apart(17., &[10.8, 10.5])).abs() < 1e-6, "{name} {v}");
                }
                Err(e) => {
                    assert!(named, "{name} {e:?}");
                    say(e);
                }
            }
            // The corner stays in the bar.
            let near = direct::move_faces(&b, &[x], Motion::Offset(mm(0.1)), cx).unwrap();
            assert_eq!(near.body.faces().count(), 5, "{name}");
        }
    }
}

/// `b` with its flat `id` written as a net of two spans each way that goes on past the face,
/// 10 mm all round. The face uses the first alone, and is flat to the last digit; the last row
/// of points, a span of 1 mm that starts 9 mm past the trim, stands `out` off the plane.
pub(super) fn bent_past_its_trim(b: &Brep, id: FaceId, out: f64, doc: Document) -> Brep {
    use scx_nurbs::KnotVector;
    let f = b.face(id).unwrap();
    let Surface::Plane(plane) = f.surface() else {
        panic!()
    };
    let (p, q) = (f.uv_box().unwrap().min(), f.uv_box().unwrap().max());
    let (a, c, d) = (p.x - 10., q.x + 9., q.x + 10.);
    let (l, h) = (p.y - 10., q.y + 10.);
    let mut points = Vec::new();
    for (u, up) in [(a, 0.), (c, 0.), (d, out)] {
        for v in [l, h] {
            let at = plane.point(scx_num::vector2d::Point2::new(u, v));
            let at = at + plane.frame().z().as_vec() * up;
            points.push([at.x, at.y, at.z]);
        }
    }
    let net = scx_nurbs_surface::NurbsSurface::new(
        KnotVector::new(1, vec![a, a, c, d, d]).unwrap(),
        KnotVector::new(1, vec![l, l, h, h]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let mut draft = b.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    draft.finish(&doc).unwrap().0
}

/// `b` with its flat `id` written as a cubic net of 9 by 9 points, its inner knots `w` apart
/// from `from` of the way across on. One point stands 1.1e-5 off the plane: a bump some `w`
/// wide, lower than half the resolution, with the edges of the face and all beside them flat.
pub(super) fn with_a_bump(b: &Brep, id: FaceId, from: f64, w: f64, doc: Document) -> Brep {
    use scx_nurbs::KnotVector;
    let f = b.face(id).unwrap();
    let Surface::Plane(plane) = f.surface() else {
        panic!()
    };
    let (p, q) = (f.uv_box().unwrap().min(), f.uv_box().unwrap().max());
    let (t, m) = (p.x + from * (q.x - p.x), 0.5 * (p.y + q.y));
    let knots = |lo: f64, inner: [f64; 5], hi: f64| -> Vec<f64> {
        [vec![lo; 4], inner.to_vec(), vec![hi; 4]].concat()
    };
    let us = knots(p.x, [-1., 0., 1., 2., 3.].map(|i| t + i * w), q.x);
    let vs = knots(p.y, [-2., -1., 0., 1., 2.].map(|j| m + 0.1 * j), q.y);
    // Each point stands over the mean of the three knots after its own.
    let over = |k: &[f64]| -> Vec<f64> {
        let means = k.windows(3).map(|k| k.iter().sum::<f64>() / 3.);
        means.skip(1).take(9).collect()
    };
    let mut points = Vec::new();
    for (i, u) in over(&us).into_iter().enumerate() {
        for (j, v) in over(&vs).into_iter().enumerate() {
            let up = if (i, j) == (4, 4) { 1.1e-5 } else { 0. };
            let at = plane.point(scx_num::vector2d::Point2::new(u, v));
            let at = at + plane.frame().z().as_vec() * up;
            points.push([at.x, at.y, at.z]);
        }
    }
    let net = scx_nurbs_surface::NurbsSurface::new(
        KnotVector::new(3, us).unwrap(),
        KnotVector::new(3, vs).unwrap(),
        scx_nurbs_surface::Net::new(9, 9, points).unwrap(),
        None,
    )
    .unwrap();
    let mut draft = b.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    draft.finish(&doc).unwrap().0
}

/// Whether a net is flat all over, its control points and spans no face uses included, says
/// whether a plane may be written for it. It does not say that the flats can't part: with a net
/// that is flat only where the face is, or only nearly (the domed one stands off by 0.01), they are refused by name, whichever is
/// moved, and with promotion on or off. Those that still meet are built.
#[test]
fn a_flat_net_that_bends_out_of_sight_does_not_hide_that_the_flats_part() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    for (proofs, off) in [
        (Proofs::Prove, false),
        (Proofs::Sample, false),
        (Proofs::Prove, true),
        (Proofs::Sample, true),
    ] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(off);
        let (doc, stop) = (Document::default(), Stop::new());
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let bar = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let [x, y] = [0., 40.].map(|a| facing(&bar, at(a)));
        for (name, b, named, bulge) in [
            ("flat", bent_past_its_trim(&bar, x, 0., doc), off, 1e-6),
            ("bent", bent_past_its_trim(&bar, x, 1e-3, doc), true, 1e-6),
            // Nor does it matter how steep the net is beside an edge.
            (
                "bump 3",
                with_a_bump(&bar, x, 0.005, 0.0003, doc),
                true,
                1e-6,
            ),
            (
                "bump 5",
                with_a_bump(&bar, x, 0.005, 0.0005, doc),
                true,
                1e-6,
            ),
            (
                "bump 10",
                with_a_bump(&bar, x, 0.005, 0.001, doc),
                true,
                1e-6,
            ),
            (
                "bump in the middle",
                with_a_bump(&bar, x, 0.5, 0.0003, doc),
                true,
                1e-6,
            ),
            ("high dome", as_cubics(&bar, &[x], 2., doc), true, 80.),
            ("domed", as_cubics(&bar, &[x], 0.05, doc), true, 2.),
            ("cubic", as_cubics(&bar, &[x], 1.6e-5, doc), true, 2e-3),
            ("both", as_cubics(&bar, &[x, y], 1.6e-5, doc), true, 2e-3),
        ] {
            let mut look = |made: Result<Done<Moved>, scx_offset::OffsetError>,
                            flats: &[f64],
                            own: bool| match made {
                Ok(made) => {
                    assert!(!named, "{name}");
                    let v = valid(&made.body, cx);
                    assert!((v - apart(17., flats)).abs() < 1e-6, "{name} {v}");
                }
                Err(e) => {
                    let e = format!("{e:?}");
                    // A net with a crease or a narrow bump has no normal offset that far, and
                    // one sent out as it is may end short of the wall, wherever the edge goes.
                    let short = ["Move(Offset", "GapDoesNotClose"].map(|why| e.contains(why));
                    if named && own && short.contains(&true) {
                        return;
                    }
                    assert!(named && e.contains("TopologyChanges"), "{name} {e}");
                    for id in [x, y] {
                        assert!(e.contains(&format!("{id:?}")), "{name} {e}");
                    }
                }
            };
            for (picks, flats) in [
                (vec![x], [10.7, 10.]),
                (vec![y], [10.7, 10.]),
                (vec![x, y], [10.7, 10.7]),
            ] {
                let mut scratch = Scratch::new();
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                look(
                    direct::move_faces(&b, &picks, Motion::Offset(mm(0.7)), cx),
                    &flats,
                    picks.contains(&x),
                );
            }
            // Sent to a net that bends there too.
            let go = Affine::translation(at(0.) * 0.7);
            let on = b.face(x).unwrap().surface().transformed(&go).unwrap().0;
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            look(
                direct::replace_faces(&b, &[(x, on)], cx),
                &[10.7, 10.],
                true,
            );
            // The corner stays in the bar.
            let near = direct::move_faces(&b, &[y], Motion::Offset(mm(0.1)), cx).unwrap();
            assert_eq!(near.body.faces().count(), 5, "{name}");
            let v = valid(&near.body, cx);
            let same = direct::move_faces(&bar, &[y], Motion::Offset(mm(0.1)), cx).unwrap();
            assert!((v - valid(&same.body, cx)).abs() < bulge, "{name} {v}");
        }
    }
}

/// The flat `id` of a bar of `stock`, sent to an unweighted net of degree 2 both ways on its
/// chart, 3 mm larger all round. At `z` along `along` it stands `d + a (1 - k^2) + lean k`
/// further out, with `k = z / 8.5`.
pub(super) fn barrelled(b: &Brep, id: FaceId, [d, a, lean]: [f64; 3], along: Vec3) -> Surface {
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    let f = b.face(id).unwrap();
    let Surface::Plane(plane) = f.surface() else {
        panic!()
    };
    let uv = f.uv_box().unwrap();
    let out = scx_bodyq::outward_normal(b, id, uv.mid()).unwrap().unwrap();
    let grow = scx_num::vector2d::Vec2::new(3., 3.);
    let (l, h) = (uv.min() - grow, uv.max() + grow);
    let on = |i: i32, j: i32| {
        let [i, j] = [i, j].map(|k| 0.5 * f64::from(k));
        plane.point(Point2::new(l.x + i * (h.x - l.x), l.y + j * (h.y - l.y)))
    };
    // Whichever way the chart runs along the bar.
    let upright = (on(0, 0) - on(2, 0)).dot(along).abs() > 1.;
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let ends = if upright {
                [on(0, j), on(2, j)]
            } else {
                [on(i, 0), on(i, 2)]
            };
            // The height a control point stands at is the square's with one factor from each
            // of two ends: twice the first, one of each, twice the last.
            let [first, last] = ends.map(|p| p.to_vec().dot(along) / 8.5);
            let row = if upright { i } else { j };
            let [k, m] = match row {
                0 => [first, first],
                1 => [first, last],
                _ => [last, last],
            };
            let p = on(i, j) + out * (d + a * (1. - k * m) + 0.5 * lean * (k + m));
            points.push([p.x, p.y, p.z]);
        }
    }
    let knots = |a: f64, b: f64| KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let net = scx_nurbs_surface::NurbsSurface::new(
        knots(l.x, h.x),
        knots(l.y, h.y),
        scx_nurbs_surface::Net::new(3, 3, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(std::sync::Arc::new(net))
}

/// The volume of the bar where its flats 40 degrees apart meet at every height: the first on
/// the net of `barrelled`, the second at `h`. In polar form each section is the wall's
/// sector and four right triangles; Simpson's rule over the height.
pub(super) fn meeting([d, a, tilt]: [f64; 3], h: f64) -> f64 {
    let lean = 40_f64.to_radians();
    let (c, s) = (scx_num::fmath::cos(lean), scx_num::fmath::sin(lean));
    let area = |z: f64| {
        let k = z / 8.5;
        let g = 10. + d + a * (1. - k * k) + tilt * k;
        // Half chords, how far the corner is along each flat, and the angles of the chords.
        let [m, n] = [g, h].map(|h| ((11. - h) * (11. + h)).sqrt());
        let (along, back) = ((h - g * c) / s, (g - h * c) / s);
        let gone = lean + scx_num::fmath::atan2(m, g) + scx_num::fmath::atan2(n, h);
        0.5 * (121. * (std::f64::consts::TAU - gone) + g * (along + m) + h * (back + n))
    };
    let step = 17. / 400.;
    let sum: f64 = (0..=400)
        .map(|k| {
            let weight = match k {
                0 | 400 => 1.,
                k if k % 2 == 1 => 4.,
                _ => 2.,
            };
            weight * area(-8.5 + step * f64::from(k))
        })
        .sum();
    sum * step / 3.
}

/// No plane says of a curved net where it meets the next flat. The two part where the edge they
/// come to share passes the wall anywhere: only between the caps, only at them, or by less than
/// a micrometre. That is refused by name. Where all of the edge stands in the bar
/// the edit is made, however close: the wall is passed at 0.60607.
#[test]
fn a_curved_flat_parts_from_the_next_only_where_their_edge_leaves_the_bar() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    for (proofs, off) in [
        (Proofs::Prove, false),
        (Proofs::Sample, false),
        (Proofs::Prove, true),
        (Proofs::Sample, true),
    ] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(off);
        let (doc, stop) = (Document::default(), Stop::new());
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let bar = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let [x, y] = [0., 40.].map(|a| facing(&bar, at(a)));
        let top = facing(&bar, Vec3::Z);
        let named = |e: scx_offset::OffsetError, what: &str| {
            let e = format!("{e:?}");
            assert!(e.contains("TopologyChanges"), "{what} {e}");
            for id in [x, y] {
                assert!(e.contains(&format!("{id:?}")), "{what} {e}");
            }
        };
        let look = |made: Result<Done<Moved>, scx_offset::OffsetError>,
                    parts: bool,
                    want: f64,
                    what: &str| match made {
            Ok(made) => {
                assert!(!parts, "{what} {proofs:?} {off}");
                assert_eq!(made.body.faces().count(), 5, "{what}");
                for v in made.body.vertices() {
                    let p = v.point();
                    assert!((p.x * p.x + p.y * p.y).sqrt() < 11. + 1e-5, "{what} {p:?}");
                }
                let mut scratch = Scratch::new();
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let v = valid(&made.body, cx);
                assert!((v - want).abs() < 1e-3, "{what} {v} {want}");
            }
            Err(e) => {
                assert!(parts, "{what} {proofs:?} {off} {e:?}");
                named(e, what);
            }
        };
        for (d, a, lean, parts) in [
            (0.7, 0.05, 0., true),
            (0.7, 0.01, 0., true),
            (0.607, -0.01, 0., true),
            (0.61, -0.01, 0., true),
            // Out of the wall between the caps alone, and at one cap.
            (0.6, 0.01, 0., true),
            (0.6, -0.002, 0.02, true),
            (0.6, -0.002, 0.004, false),
            (0.6, -0.01, 0., false),
            (0.6055, -0.01, 0., false),
            (0.6, 0.005, 0., false),
            (0.1, 0.05, 0., false),
            (0.1, -0.4, 0., false),
        ] {
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made =
                direct::replace_faces(&bar, &[(x, barrelled(&bar, x, [d, a, lean], Vec3::Z))], cx);
            look(
                made,
                parts,
                meeting([d, a, lean], 10.),
                &format!("to {d} {a} {lean}"),
            );
        }
        // The other flat moved, or both, the first being such a net.
        for (d, a, parts) in [
            (0.7, 0.05, true),
            (0.7, 0.01, true),
            (0.607, -0.01, true),
            (0.6, 0.05, true),
            (0.6, -0.01, false),
            (0.1, 0.05, false),
        ] {
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let net =
                direct::replace_faces(&bar, &[(x, barrelled(&bar, x, [0., a, 0.], Vec3::Z))], cx);
            let net = net.unwrap().body;
            let made = direct::move_faces(&net, &[y], Motion::Offset(mm(d)), cx);
            let want = meeting([0., a, 0.], 10. + d);
            look(made, parts, want, &format!("other {d} {a}"));
            if d == 0.7 {
                let made = direct::move_faces(&net, &[x, y], Motion::Offset(mm(d)), cx);
                look(made, true, 0., &format!("both {d} {a}"));
            }
        }
        // Two planes, one moved out as the end is sent to a net.
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let go = Affine::translation(at(0.) * 0.7);
        let on = bar.face(x).unwrap().surface().transformed(&go).unwrap().0;
        let end = barrelled(&bar, top, [0.7, 0.05, 0.], Vec3::X);
        let made = direct::replace_faces(&bar, &[(x, on), (top, end)], cx);
        look(made, true, 0., "arched end");
    }
}

/// A third flat parts the wall into two faces. An edit that moves the wall too says where each
/// of the two goes. Sent to different cylinders they say nothing of which runs on between the
/// first two flats, whichever is stored or picked first, so the edge has to stand in both.
#[test]
fn a_wall_in_two_faces_that_moves_with_the_flats_counts_whole() {
    in_both(|cx| {
        // The bar with the wider wall, cut anew.
        let mut round = scx_make::cylinder(&frame(0., 0., -8.5), mm(12.), mm(17.), cx)
            .unwrap()
            .body;
        for (degrees, h) in [(0., 10.7), (40., 10.), (200., 10.)] {
            round = flat(&round, degrees, Vec3::Y, h, cx);
        }
        let v12 = valid(&round, cx);
        for flats in [
            [(0., 10.), (40., 10.), (200., 10.)],
            [(200., 10.), (40., 10.), (0., 10.)],
        ] {
            let bar = stock(&flats, 8.5, cx);
            let [x, y] = [0., 40.].map(|a| facing(&bar, at(a)));
            let walls: Vec<FaceId> = bar
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .map(scx_brep::Face::id)
                .collect();
            let &[p, q] = walls.as_slice() else {
                panic!("two faces");
            };
            let wide = |r: f64| {
                let on = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
                let forward = scx_num::frame::Sense::Forward;
                Surface::Cylinder(scx_surface::Cylinder::new(on, mm(r), forward).unwrap())
            };
            let out = |d: f64| {
                let go = Affine::translation(at(0.) * d);
                bar.face(x).unwrap().surface().transformed(&go).unwrap().0
            };
            for [p, q] in [[p, q], [q, p]] {
                // With the first flat out by 0.7 the edge stands at 11.0617.
                for (r, s, d, held) in [
                    (12., 12., 0.7, true),
                    (12., 11., 0.7, false),
                    (11., 12., 0.7, false),
                    (12., 11.02, 0.7, false),
                    (12., 11., 0.5, true),
                    (11.02, 11.02, 0.7, false),
                ] {
                    let with = [(p, wide(r)), (x, out(d)), (q, wide(s))];
                    let made = direct::replace_faces(&bar, &with, cx);
                    if !held {
                        let e = format!("{:?}", made.unwrap_err());
                        assert!(e.contains("TopologyChanges"), "{r} {s} {d} {e}");
                        for id in [x, y] {
                            assert!(e.contains(&format!("{id:?}")), "{r} {s} {d} {e}");
                        }
                        continue;
                    }
                    let made = made.unwrap();
                    assert_eq!(made.body.faces().count(), 7, "{r} {s} {d}");
                    let v = valid(&made.body, cx);
                    if r == s {
                        assert!((v - v12).abs() < 1e-6, "{v} {v12}");
                    }
                }
            }
        }
    });
}

/// The round wall `id` of a body of radius 11 about Z as a net, stretched by `x` and `y`
/// along those axes and 2 mm larger all round.
fn stretched(b: &Brep, id: FaceId, [x, y]: [f64; 2]) -> Surface {
    let f = b.face(id).unwrap();
    let uv = f.uv_box().unwrap();
    let grow = scx_num::vector2d::Vec2::new(2., 2.);
    let uv = scx_num::extent2d::Extent2d::spanning(uv.min() - grow, uv.max() + grow);
    let Surface::Cylinder(c) = f.surface() else {
        panic!()
    };
    let round = Surface::Cylinder(*c).to_nurbs(&uv.unwrap()).unwrap();
    let points = round.points().map(|&[px, py, pz]| [x * px, y * py, pz]);
    Surface::Nurbs(std::sync::Arc::new(round.with_points(points).unwrap()))
}

/// The wall is sent to a net as the first flat moves out. Where the net reads as a cylinder, the
/// edge of the two flats is held against that. An oval one says nothing of where the wall
/// is, and the edit is refused with the names of the flats. A plate's bulge, no more than
/// half way round, asks nothing of its corners: they stay square under the same oval.
#[test]
fn a_wall_sent_to_a_net_that_is_not_round_is_refused_by_the_flats_names() {
    in_both(|cx| {
        let wall = |b: &Brep| {
            let mut walls = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
            let id = walls.next().unwrap().id();
            assert!(walls.next().is_none());
            id
        };
        let out = |b: &Brep, id: FaceId, by: Vec3| {
            let go = Affine::translation(by);
            b.face(id).unwrap().surface().transformed(&go).unwrap().0
        };
        let bar = stock(&[(0., 10.), (40., 10.)], 8.5, cx);
        let [x, y] = [0., 40.].map(|a| facing(&bar, at(a)));
        let w = wall(&bar);
        // The bar with the wider wall, cut anew.
        let mut anew = scx_make::cylinder(&frame(0., 0., -8.5), mm(12.), mm(17.), cx)
            .unwrap()
            .body;
        for (degrees, h) in [(0., 10.7), (40., 10.)] {
            anew = flat(&anew, degrees, Vec3::Y, h, cx);
        }
        let want = valid(&anew, cx);
        for with in [[0, 1], [1, 0]] {
            let to = |k: [f64; 2]| {
                let both = [(w, stretched(&bar, w, k)), (x, out(&bar, x, at(0.) * 0.7))];
                with.map(|i: usize| both[i].clone())
            };
            let made = direct::replace_faces(&bar, &to([12. / 11.; 2]), cx).unwrap();
            assert_eq!(made.body.faces().count(), 5);
            let v = valid(&made.body, cx);
            assert!((v - want).abs() < 1e-6, "{v} {want}");
            let made = direct::replace_faces(&bar, &to([12. / 11., 12.2 / 11.]), cx);
            let e = format!("{:?}", made.unwrap_err());
            assert!(e.contains("TopologyChanges"), "{e}");
            for id in [x, y] {
                assert!(e.contains(&format!("{id:?}")), "{e}");
            }
        }
        // The disk's part with x over -6 and y within 8, its back out by 6.
        let block = scx_make::block(&frame(-6., -8., -8.5), [mm(30.), mm(16.), mm(17.)], cx)
            .unwrap()
            .body;
        let disk = stock(&[], 8.5, cx);
        let plate = scx_boolean::boolean(&disk, &block, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let (w, back) = (wall(&plate), facing(&plate, -Vec3::X));
        let with = [
            (w, stretched(&plate, w, [12. / 11., 12.2 / 11.])),
            (back, out(&plate, back, -Vec3::X * 6.)),
        ];
        let made = direct::replace_faces(&plate, &with, cx).unwrap();
        assert_eq!(made.body.faces().count(), 6);
        // The oval's half axes are 12 and 12.2: the part of it over y within 8.
        let (a, b) = (12_f64, 12.2_f64);
        let c = ((b - 8.) * (b + 8.)).sqrt();
        let bulge = a / b * (8. * c + b * b * scx_num::fmath::atan2(8., c));
        let v = valid(&made.body, cx);
        assert!((v - 17. * (16. * 12. + bulge)).abs() < 1e-6, "{v}");
    });
}

/// The two faces of a parted wall may lie on cylinders 8 nm apart and count as one wall. The edge
/// two flats share is held against each face's own: on the wider one it stands outside the other
/// by more than half the resolution, whichever of the two that is.
#[test]
fn a_wall_in_two_faces_not_quite_alike_is_held_by_the_narrower() {
    in_both(|cx| {
        let bar = stock(&[(0., 10.), (40., 10.), (200., 10.)], 8.5, cx);
        let x = facing(&bar, at(0.));
        let walls: Vec<FaceId> = bar
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(walls.len(), 2);
        // Where the first flat stands, at the caps, as the edge comes to stand `r` out.
        let to = |r: f64| {
            let turn = 40_f64.to_radians() - scx_num::fmath::atan2((r * r - 100.).sqrt(), 10.);
            r * scx_num::fmath::cos(turn) - 10.
        };
        for narrow in [None, Some(walls[0]), Some(walls[1])] {
            let b = narrow.map(|id| {
                let Surface::Cylinder(c) = bar.face(id).unwrap().surface() else {
                    panic!()
                };
                let c = scx_surface::Cylinder::new(*c.frame(), mm(11. - 8e-6), c.sense());
                let to = Surface::Cylinder(c.unwrap());
                direct::replace_faces(&bar, &[(id, to)], cx).unwrap().body
            });
            let b = b.as_ref().unwrap_or(&bar);
            let radii = b.faces().filter_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some(c.radius().mm()),
                _ => None,
            });
            let narrower = radii.filter(|&r| r < 11. - 7e-6).count();
            assert_eq!(narrower, usize::from(narrow.is_some()));
            for (r, held) in [(11., narrow.is_none()), (10.99999, true)] {
                let net = barrelled(b, x, [to(r), -0.01, 0.], Vec3::Z);
                let made = direct::replace_faces(b, &[(x, net)], cx);
                if held {
                    assert_eq!(made.unwrap().body.faces().count(), 7, "{narrow:?} {r}");
                } else {
                    let e = format!("{:?}", made.unwrap_err());
                    assert!(e.contains("TopologyChanges"), "{narrow:?} {e}");
                    assert!(e.contains(&format!("{x:?}")), "{narrow:?} {e}");
                }
            }
        }
    });
}

/// Two flats 10 degrees apart, the first a net, are sent out by unlike distances and still meet in
/// the bar, 10.681 from its axis. The net is run on to its new ends, and the edge starts one
/// number before a knot of its curve: it is read all the same, and the body is the plane one.
#[test]
fn flats_that_still_meet_are_kept_where_their_edge_starts_beside_a_knot() {
    in_both(|cx| {
        let bar = stock(&[(0., 9.5), (10., 10.2)], 8.5, cx);
        let [x, y] = [0., 10.].map(|a| facing(&bar, at(a)));
        let anew = stock(&[(0., 10.45), (10., 10.675)], 8.5, cx);
        let want = valid(&anew, cx);
        let keep: Vec<FaceId> = bar
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != x)
            .collect();
        let net = scx_bodyq::nurbs_twin(&bar, &keep).unwrap().body;
        let with = [(x, 0., 0.95), (y, 10., 0.475)].map(|(id, a, d)| {
            let go = Affine::translation(at(a) * d);
            (
                id,
                net.face(id).unwrap().surface().transformed(&go).unwrap().0,
            )
        });
        let made = direct::replace_faces(&net, &with, cx).unwrap();
        assert_eq!(made.body.faces().count(), 5);
        let v = valid(&made.body, cx);
        assert!((v - want).abs() < 1e-6, "{v} {want}");
    });
}
