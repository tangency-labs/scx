// Written for solidcorex. Apache-2.0.
//! A flat leaves a ball, a ring torus or a taper, whatever its cut holds of
//! their seams and poles. The volumes come from closed forms.
use super::bar::{facing, flat, in_both};
use super::*;
use core::f64::consts::PI;
use scx_brep::op::WarningKind;

const R: f64 = 11.;
const BALL: f64 = 4. / 3. * PI * R * R * R;

/// What a plane `h` from the centre takes off the ball.
fn cap(h: f64) -> f64 {
    let t = (R - h).max(0.);
    PI * t * t * (3. * R - t) / 3.
}

/// The unit direction `degrees` from X towards Y.
fn turned(degrees: f64) -> Vec3 {
    let a = degrees.to_radians();
    Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.)
}

/// The ball with its poles along `z` and its seam towards `x`, less a flat 9.5 from its centre
/// towards X and, with `two`, another towards Y.
fn ball(z: Vec3, x: Vec3, two: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let at = Frame::new(Point3::ORIGIN, z, x).unwrap();
    let b = scx_make::sphere(&at, mm(R), cx).unwrap().body;
    let b = flat(&b, 0., Vec3::Y, 9.5, cx);
    let b = if two {
        flat(&b, 90., Vec3::Y, 9.5, cx)
    } else {
        b
    };
    let side = facing(&b, Vec3::X);
    (b, side)
}

/// PF7849. The cut holds a pole, or the seam crosses it, or neither. One prepared edit goes to
/// the last contact, past it and back.
#[test]
fn a_flat_leaves_a_ball_whatever_its_cut_holds_of_the_chart() {
    in_both(|cx| {
        let charts = [
            (Vec3::Z, turned(200.)),
            (Vec3::Z, Vec3::X),
            (Vec3::Z, turned(20.)),
            (Vec3::X, Vec3::Y),
            (-Vec3::X, Vec3::Z),
        ];
        for (z, x) in charts {
            for two in [false, true] {
                let (b, side) = ball(z, x, two, cx);
                let rest = BALL - if two { cap(9.5) } else { 0. };
                let drag = direct::prepare(&b, &[side], cx).unwrap();
                for d in [1.49, 1.5, 2.2, 0.3, 1.5 + 1e-7, -0.2] {
                    let made = drag.apply(Motion::Offset(mm(d)), cx).unwrap();
                    let error = (valid(&made.body, cx) - rest + cap(9.5 + d)).abs();
                    assert!(error < 1e-6, "{z:?} {x:?} {two} {d}: {error}");
                    let kept = usize::from(d < 1.5);
                    assert_eq!(made.changes.faces.kept(side).len(), kept);
                    assert_eq!(made.body.faces().len(), 1 + usize::from(two) + kept);
                    no_tool(&made.changes);
                    assert!(made.report.warnings.is_empty());
                }
            }
        }
    });
}

/// PF7849. The ball that is left is one the next edit reads: its other flat goes as well, and it
/// takes a new cut across the joined seam.
#[test]
fn a_ball_whose_seam_was_joined_can_be_edited_again() {
    in_both(|cx| {
        let (b, side) = ball(Vec3::Z, Vec3::X, true, cx);
        let first = direct::move_faces(&b, &[side], Motion::Offset(mm(2.)), cx).unwrap();
        let other = facing(&first.body, Vec3::Y);
        let whole = direct::move_faces(&first.body, &[other], Motion::Offset(mm(2.)), cx).unwrap();
        assert_eq!(whole.body.faces().len(), 1);
        assert!((valid(&whole.body, cx) - BALL).abs() < 1e-6);
        let cut = flat(&whole.body, 0., Vec3::Y, 9., cx);
        assert!((valid(&cut, cx) - BALL + cap(9.)).abs() < 1e-6);
    });
}

/// PF7849. A flat no more than the resolution inside the ball is gone, and the result says what
/// it left out; a whole one farther in it stays.
#[test]
fn a_flat_within_the_resolution_of_leaving_a_ball_is_gone_and_said() {
    in_both(|cx| {
        for x in [Vec3::X, turned(200.)] {
            let (b, side) = ball(Vec3::Z, x, false, cx);
            for (left, gone) in [(5e-6, true), (1e-4, false)] {
                let by = Motion::Offset(mm(1.5 - left));
                let made = direct::move_faces(&b, &[side], by, cx).unwrap();
                assert_eq!(made.changes.faces.kept(side).is_empty(), gone);
                let said = made
                    .report
                    .warnings
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
                assert_eq!(said, gone);
                assert!((valid(&made.body, cx) - BALL + cap(R - left)).abs() < 1e-6);
            }
        }
    });
}

/// PF7849. The same contact far from the origin, and turned.
#[test]
fn a_flat_leaves_a_ball_at_the_same_move_anywhere() {
    in_both(|cx| {
        let (home, side) = ball(Vec3::Z, Vec3::X, true, cx);
        let turn = Frame::new(
            Point3::new(3000., -2000., 1200.),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::X,
        )
        .unwrap();
        for map in [
            Affine::translation(Vec3::new(6.3e5, -2.205e5, 6.93e5)),
            turn.to_affine(),
        ] {
            let mut draft = home.edit();
            draft.transform(&map, cx.doc).unwrap();
            let b = draft.finish(cx.doc).unwrap().0;
            for (d, h) in [(1.4, 10.9), (1.5, R), (1.7, R)] {
                let made = direct::move_faces(&b, &[side], Motion::Offset(mm(d)), cx).unwrap();
                assert_eq!(made.changes.faces.kept(side).is_empty(), d >= 1.5);
                let error = (valid(&made.body, cx) - BALL + cap(9.5) + cap(h)).abs();
                assert!(error < 1e-5, "{d} {error}");
            }
        }
    });
}

/// PF7849. Where another cut meets the flat's, or touches it in one point, the flat is not taken
/// for a lone one: the edit is refused or right. So is a cut through or past the centre.
#[test]
fn a_flat_that_meets_another_on_a_ball_is_right_or_refused() {
    in_both(|cx| {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let whole = scx_make::sphere(&at, mm(R), cx).unwrap().body;
        // At 9.5 from the centre two caps touch where their directions are this far apart.
        let touch = 2. * scx_num::fmath::acos(9.5 / R).to_degrees();
        for degrees in [touch, touch - 5.] {
            let b = flat(&whole, 0., Vec3::Y, 9.5, cx);
            let b = flat(&b, degrees, Vec3::Y, 9.5, cx);
            let side = facing(&b, Vec3::X);
            if let Ok(m) = direct::move_faces(&b, &[side], Motion::Offset(mm(2.)), cx) {
                assert!((valid(&m.body, cx) - BALL + cap(9.5)).abs() < 1e-6);
            }
        }
        for h in [0., -1.] {
            let b = flat(&whole, 0., Vec3::Y, h, cx);
            let side = at_height(&b, h);
            let by = Motion::Offset(mm(R + 1. - h));
            if let Ok(m) = direct::move_faces(&b, &[side], by, cx) {
                assert!((valid(&m.body, cx) - BALL).abs() < 1e-6);
            }
        }
    });
}

fn at_height(b: &Brep, h: f64) -> FaceId {
    b.faces()
        .find(|g| {
            matches!(g.surface(), Surface::Plane(t)
                if (t.frame().origin().x - h).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// What a plane `h` from the axis takes off the ring torus of radii 10 and 3: a segment of the
/// outer circle at every height.
fn off_ring(h: f64) -> f64 {
    if h >= 13. {
        return 0.;
    }
    let top = ((3. - (h - 10.)) * (3. + (h - 10.))).sqrt();
    let n = 4000;
    (0..n)
        .map(|i| {
            let u = (2. * f64::from(i) + 1.) / f64::from(n) - 1.;
            let z = top * u * (3. - u * u) / 2.;
            let wide = 3. * top * (1. - u * u) / f64::from(n);
            let q = 10. + (9. - z * z).sqrt();
            let half = ((q - h) * (q + h)).max(0.).sqrt();
            wide * (q * q * scx_num::fmath::atan2(half, h) - h * half)
        })
        .sum()
}

/// PF7899. The same repair on a ring torus, its seam's crossing away from the cut on either side.
#[test]
fn a_flat_leaves_a_ring_torus_and_its_seam_is_joined() {
    in_both(|cx| {
        for seam in [90., 200.] {
            let at = Frame::new(Point3::ORIGIN, Vec3::Z, turned(seam)).unwrap();
            let ring = scx_make::torus(&at, mm(10.), mm(3.), cx).unwrap().body;
            let b = flat(&ring, 0., Vec3::Y, 11.5, cx);
            let side = facing(&b, Vec3::X);
            for (d, kept) in [(1.4, 1), (1.5 - 5e-6, 0), (1.5, 0), (2., 0)] {
                let made = direct::move_faces(&b, &[side], Motion::Offset(mm(d)), cx).unwrap();
                assert_eq!(made.changes.faces.kept(side).len(), kept);
                let want = 180. * PI * PI - off_ring(11.5 + d);
                let error = (valid(&made.body, cx) - want).abs();
                assert!(error < 1e-5, "{seam} {d} {error}");
            }
        }
    });
}

/// PF7849. The same ball turned and far from the origin, where the seam's two pieces start a
/// roundoff apart after a first move. The second move takes the flat past the last contact.
#[test]
fn a_flat_moved_once_still_leaves_a_ball_whose_seam_it_cuts() {
    in_both(|cx| {
        let (b, side) = ball(Vec3::Z, Vec3::X, false, cx);
        let z = Vec3::new(0.3, -0.5, 0.81);
        let z = z / z.length();
        let at = Frame::new(
            Point3::new(3000., -2000., 1200.),
            z,
            Vec3::new(1., 0.2, 0.1),
        )
        .unwrap();
        let mut draft = b.edit();
        draft.transform(&at.to_affine(), cx.doc).unwrap();
        let b = draft.finish(cx.doc).unwrap().0;
        for first in [-0.2, 0.05, 1.4] {
            let one = direct::move_faces(&b, &[side], Motion::Offset(mm(first)), cx).unwrap();
            let side = one.changes.faces.kept(side)[0];
            let by = Motion::Offset(mm(1.7 - first));
            let made = direct::move_faces(&one.body, &[side], by, cx).unwrap();
            assert_eq!(made.body.faces().count(), 1);
            assert!((valid(&made.body, cx) - BALL).abs() < 1e-6);
        }
    });
}

/// PF7849. A leaning taper with a flat towards X and one across towards Y. Just before the X flat
/// lets go of the first end its chord there is still long, 0.02 at 5e-6, so it stays until the
/// contact itself. There the edit builds the body it should, or refuses by name.
#[test]
fn a_flat_keeps_a_taper_s_first_chord_until_it_touches() {
    in_both(|cx| {
        let a = Vec3::new(-0.04, 0., 1.);
        let a = a / a.length();
        let across: f64 = a.cross(Vec3::X).length();
        let at = Frame::new(Point3::ORIGIN - a * 8.5, a, Vec3::X).unwrap();
        let body = scx_make::cone(&at, [mm(11.), mm(10.)], mm(17.), cx)
            .unwrap()
            .body;
        // Where the plane square to X touches the nearer end.
        let first = (11. * across - 8.5 * a.x).min(10. * across + 8.5 * a.x);
        let b = flat(&body, 0., Vec3::Y, first - 0.5, cx);
        let b = flat(&b, 90., Vec3::Y, 9.6, cx);
        let side = facing(&b, Vec3::X);
        let segment = |r: f64, h: f64| {
            if h >= r {
                0.
            } else {
                r * r * scx_num::fmath::acos(h / r) - h * (r * r - h * h).sqrt()
            }
        };
        let volume = |h: f64| {
            let n = 200_000;
            let step = 17. / f64::from(n);
            let section = |k: i32| {
                let t = -8.5 + (f64::from(k) + 0.5) * step;
                let r = 10.5 - t / 17.;
                PI * r * r - segment(r, (h - t * a.x) / across) - segment(r, 9.6)
            };
            (0..n).map(section).sum::<f64>() * step
        };
        let drag = direct::prepare(&b, &[side], cx).unwrap();
        let mut built = Vec::new();
        for left in [
            1e-2, 1e-5, 5e-6, 4e-6, 3e-6, 2e-6, 1e-6, 3e-7, 1e-7, 0., -1e-6, -1e-2,
        ] {
            let Ok(made) = drag.apply(Motion::Offset(mm(0.5 - left)), cx) else {
                continue;
            };
            assert_eq!(made.changes.faces.kept(side).len(), 1, "{left}");
            assert!(
                (valid(&made.body, cx) - volume(first - left)).abs() < 2e-6,
                "{left}"
            );
            built.push(left);
        }
        for left in [1e-2, 1e-5, 5e-6, 0., -1e-6, -1e-2] {
            assert!(built.contains(&left), "{left}");
        }
    });
}

/// The traced sphere/cone intersection closes opposite the existing vertex
/// on the cone seam. The edge still has to start and end at that vertex.
#[test]
fn a_ball_moves_across_the_seam_of_its_chamfer() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let ball = scx_make::sphere(&frame(0., 8., 0.), mm(5.), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&cube(cx), &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let sphere = |b: &Brep| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id()
    };
    let rim = cut
        .face(sphere(&cut))
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.start().id() == e.end().id() && (e.start().point().y - 10.).abs() < 1e-9)
        .unwrap()
        .id();
    let body = scx_blend::blend(
        &cut,
        &[BlendAsk {
            edges: vec![rim],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.1))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let moved = |by: Vec3, cx: &mut Cx<'_>| {
        let done = direct::move_faces(&body, &[sphere(&body)], Motion::Translate(by), cx).unwrap();
        no_tool(&done.changes);
        let out = &done.body;
        assert_eq!(out.edges().count(), body.edges().count());
        let Surface::Sphere(s) = out.face(sphere(out)).unwrap().surface() else {
            panic!("expected the pocket wall");
        };
        assert!(s.frame().origin().distance(Point3::new(0., 8., 0.) + by) < 1e-10);
        valid(out, cx)
    };
    let left = moved(Vec3::X * -0.01, cx);
    // The cut along Z puts the new start within rounding of an existing knot.
    for by in [Vec3::X * 0.01, Vec3::Z * 0.01] {
        assert!((left - moved(by, cx)).abs() < 1e-7);
    }
}

/// The union of two disks of radius `a` and `b`, their centres `d` apart.
pub(super) fn two_disks(a: f64, b: f64, d: f64) -> f64 {
    let (small, large) = (a.min(b), a.max(b));
    if d <= large - small {
        return PI * large * large;
    }
    let x = (d * d + a * a - b * b) / (2. * d);
    let half = (a * a - x * x).max(0.).sqrt();
    let part = |r: f64, x: f64| r * r * (PI - scx_num::fmath::atan2(half, x)) + x * half;
    part(a, x) + part(b, d - x)
}

/// PF9435. A ball in a cube's side, a pocket or a boss with its mouth chamfered, moved every way
/// with its seam in several places clear of the mouth: the volume is the cube less or with the disks of the
/// moved ball and of the bevel, layer by layer. No face's seam moves for it.
#[test]
fn a_ball_with_a_chamfered_mouth_moves_whichever_way_its_seams_lie() {
    in_both(|cx| {
        for (x, boss) in [
            (Vec3::X, false),
            (turned(200.), false),
            (-Vec3::Y, false),
            (Vec3::X, true),
            (turned(200.), true),
        ] {
            use scx_boolean::BooleanOp::{Subtract, Union};
            let at = Frame::new(Point3::new(0., 8., 0.), Vec3::Z, x).unwrap();
            let ball = scx_make::sphere(&at, mm(5.), cx).unwrap().body;
            let cut =
                scx_boolean::boolean(&cube(cx), &ball, if boss { Union } else { Subtract }, cx)
                    .unwrap()
                    .body;
            let mouth: Vec<EdgeId> = cut
                .edges()
                .filter(|e| {
                    [e.start(), e.end()].iter().all(|v| {
                        let p = v.point();
                        (p.y - 10.).abs() < 1e-9
                            && (scx_num::fmath::hypot(p.x, p.z) - 21_f64.sqrt()).abs() < 1e-9
                    })
                })
                .map(scx_brep::Edge::id)
                .collect();
            let ask = BlendAsk {
                edges: mouth,
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.1))),
                section: Section::Chord,
            };
            let body = scx_blend::blend(&cut, &[ask], cx).unwrap().done.body;
            let of = |b: &Brep, bevel: bool| {
                b.faces()
                    .find(|f| match f.surface() {
                        Surface::Sphere(_) => !bevel,
                        Surface::Cone(_) => bevel,
                        _ => false,
                    })
                    .unwrap()
                    .id()
            };
            let (wall, bevel) = (of(&body, false), of(&body, true));
            // the bevel's two circles, `(y, radius)`: 0.1 out along the top, an arc of 0.1 on along the ball
            let sign = if boss { 1. } else { -1. };
            let out = (10., 21_f64.sqrt() + 0.1);
            let a = scx_num::fmath::asin(0.4) + sign * 0.02;
            let inner = (
                8. + 5. * scx_num::fmath::sin(a),
                5. * scx_num::fmath::cos(a),
            );
            let layers = |by: Vec3| {
                let c = 8. + by.y;
                let n = 40_000;
                let (from, to) = if boss { (10., c + 5.) } else { (c - 5., 10.) };
                let h = (to - from) / f64::from(n);
                let sum: f64 = (0..n)
                    .map(|i| {
                        let y = from + (f64::from(i) + 0.5) * h;
                        let cone = if (y - 10.).abs() < 0.6 {
                            inner.1 + (y - inner.0) * (out.1 - inner.1) / (out.0 - inner.0)
                        } else {
                            0.
                        };
                        let ball = (25. - (y - c) * (y - c)).max(0.).sqrt();
                        two_disks(ball, cone, scx_num::fmath::hypot(by.x, by.z))
                    })
                    .sum();
                8000. + sign * sum * h
            };
            for by in [
                Vec3::X * 0.001,
                Vec3::X * -0.099,
                Vec3::Z * 0.05,
                Vec3::new(-0.03, 0.04, 0.05),
            ] {
                let done = direct::move_faces(&body, &[wall], Motion::Translate(by), cx).unwrap();
                no_tool(&done.changes);
                let made = &done.body;
                let off = (valid(made, cx) - layers(by)).abs();
                assert!(off < 1e-6, "{x:?} {boss} {by:?}: {off}");
                assert_eq!(made.edges().count(), body.edges().count());
                let moved = body.face(wall).unwrap().surface();
                let moved = moved.transformed(&Affine::translation(by)).unwrap().0;
                assert_eq!(made.face(of(made, false)).unwrap().surface(), &moved);
                let [old, new] = [(&body, bevel), (made, of(made, true))]
                    .map(|(b, f)| b.face(f).unwrap().surface().clone());
                assert_eq!(old, new);
            }
        }
    });
}

/// The box over the groove reaches the removed round. The groove itself
/// stays behind the plane through the rails, including when tilted.
#[test]
fn heal_a_straight_round_beside_a_ring_groove() {
    let d = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&d);
    let block = scx_make::block(&frame(-10., -11., -10.25), [mm(20.), mm(22.), mm(20.5)], cx)
        .unwrap()
        .body;
    for angle in [0.0_f64, 0.02] {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        let at = Frame::new(
            Point3::new(0.7, 0., 9.),
            Vec3::new(-s, 0., c),
            Vec3::new(c, 0., s),
        )
        .unwrap();
        let ring = scx_make::torus(&at, mm(7.), mm(2.), cx).unwrap().body;
        let stock = scx_boolean::boolean(&block, &ring, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let on = |p: Point3| (p.x - 10.).abs() < 1e-7 && (p.z - 10.25).abs() < 1e-7;
        let edges = stock
            .edges()
            .filter(|e| on(e.start().point()) && on(e.end().point()))
            .map(scx_brep::Edge::id)
            .collect::<Vec<_>>();
        assert_eq!(edges.len(), 1);
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        };
        let rounded = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
        let groove = rounded
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap()
            .id();
        let pick = wall(&rounded);
        let healed = direct::delete_faces(&rounded, &[pick], cx).unwrap();
        assert_eq!(healed.changes.faces.kept(groove), vec![groove]);
        assert!(healed.changes.faces.kept(pick).is_empty());
        assert_eq!(healed.body.faces().len(), stock.faces().len());
        assert!((valid(&healed.body, cx) - valid(&stock, cx)).abs() < 1e-6);
    }
}

/// A ring groove, and a ball pocket whose nearest point is 1e-3 short of the plane through the
/// rails, or a closed ring-shaped void: the round beside them comes off, and the wall it stands on
/// moves with it. At home, and turned a kilometre off. The volumes are closed forms.
#[test]
fn a_round_comes_off_beside_a_ring_and_a_ball_almost_at_its_rails() {
    let root = core::f64::consts::SQRT_2;
    // What a ring of 7 and 2 and a ball of 2 take below a plane 1.25 over their centres.
    let h = 1.25_f64;
    let half = h * (4. - h * h).sqrt() + 4. * scx_num::fmath::asin(h / 2.);
    let open = 14. * PI * (2. * PI + half) + PI * (16. / 3. + 4. * h - h * h * h / 3.);
    let void = 56. * PI * PI;
    // (ring x, ring z, ball x, radius of the round, what is taken away)
    let cases = [
        (0.7, 9., Some(10.75 - 2. * root - 1e-3 * root), 0.5, open),
        (0.95, 8.2, None, 0.9, void),
    ];
    let away = Frame::new(
        Point3::new(1e6, -4e5, 2e5),
        Vec3::new(1., 2., 3.),
        Vec3::new(1., 0.2, 0.1),
    )
    .unwrap();
    in_both(|cx| {
        for (x, z, ball, r, gone) in cases {
            let size = [mm(20.), mm(22.), mm(20.5)];
            let mut stock = scx_make::block(&frame(-10., -11., -10.25), size, cx)
                .unwrap()
                .body;
            let ring = scx_make::torus(&frame(x, 0., z), mm(7.), mm(2.), cx);
            let ball = ball.map(|x| scx_make::sphere(&frame(x, 8.9, 9.), mm(2.), cx));
            let tools = [Some(ring.unwrap().body), ball.map(|b| b.unwrap().body)];
            for tool in tools.into_iter().flatten() {
                stock = scx_boolean::boolean(&stock, &tool, scx_boolean::BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
            }
            let on = |p: Point3| (p.x - 10.).abs() < 1e-7 && (p.z - 10.25).abs() < 1e-7;
            let edges = stock.edges();
            let ask = BlendAsk {
                edges: edges
                    .filter(|e| on(e.start().point()) && on(e.end().point()))
                    .map(scx_brep::Edge::id)
                    .collect(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            assert_eq!(ask.edges.len(), 1);
            let home = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
            let side = facing(&home, Vec3::X);
            for far in [false, true] {
                let mut draft = home.edit();
                if far {
                    draft.transform(&away.to_affine(), cx.doc).unwrap();
                }
                let b = draft.finish(cx.doc).unwrap().0;
                let room = if far { 1e-4 } else { 1e-6 };
                let healed = direct::delete_faces(&b, &[wall(&b)], cx).unwrap().body;
                assert_eq!(healed.faces().len(), stock.faces().len());
                let off = valid(&healed, cx) - (9020. - gone);
                assert!(off.abs() < room, "{x} {far}: {off}");
                let moved = direct::move_faces(&b, &[side], Motion::Offset(mm(0.2)), cx).unwrap();
                assert_eq!(moved.body.faces().len(), b.faces().len());
                let want = 9020. + 0.2 * 22. * 20.5 - 22. * r * r * (1. - PI / 4.) - gone;
                let off = valid(&moved.body, cx) - want;
                assert!(off.abs() < room, "{x} {far}: {off}");
            }
        }
    });
}
