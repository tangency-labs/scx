// Written for solidcorex. Apache-2.0.
//! A round post that hangs over the stock's rim, moved by its wall.
use super::*;
use scx_boolean::BooleanOp::{Subtract, Union};
use std::f64::consts::PI;

const FOOT: f64 = 10.;
/// The cube of 20 mm and a post of radius 3, 6 high, wherever it stands.
const WITH_POST: f64 = 8000. + 54. * PI;

fn joined(a: &Brep, b: &Brep, op: scx_boolean::BooleanOp, cx: &mut Cx<'_>) -> Brep {
    scx_boolean::boolean(a, b, op, cx).unwrap().body
}
fn posted(stock: &Brep, x: f64, cx: &mut Cx<'_>) -> Brep {
    let post = scx_make::cylinder(&frame(x, 0., FOOT), mm(3.), mm(6.), cx)
        .unwrap()
        .body;
    joined(stock, &post, Union, cx)
}
/// The wall of the post of radius 3.
fn side(b: &Brep) -> FaceId {
    b.faces()
        .find(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 3.).abs() < 1e-9),
        )
        .unwrap()
        .id()
}
fn shift(b: &Brep, x: f64, cx: &mut Cx<'_>) -> Result<Done<Moved>, scx_offset::OffsetError> {
    direct::move_faces(b, &[side(b)], Motion::Translate(Vec3::X * x), cx)
}

/// The area of the post's foot past the rim, its centre `d` short of it.
fn past(d: f64) -> f64 {
    9. * scx_num::fmath::acos(d / 3.) - d * (9. - d * d).sqrt()
}

/// A pit from below that ends in the post is not the post's, and what the post moves by
/// must not fill it. Its tip is 3 mm above the foot, 0.144 mm wide where the post begins.
#[test]
fn a_pit_that_ends_in_the_post_stays_open() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let cone = scx_make::cone(&frame(7.4, 0., -12.), [mm(1.2), mm(0.)], mm(25.), cx)
        .unwrap()
        .body;
    // 23 of the cone's 25 mm are in the solid.
    let r = 1.2 * 23. / 25.;
    let want = WITH_POST - PI / 3. * r * r * 23.;
    let stock = cube(cx);
    let b = posted(&stock, 8., cx);
    let b = joined(&b, &cone, Subtract, cx).compact().0;
    assert!((valid(&b, cx) - want).abs() < 1e-7);
    // The post crosses the rim as before.
    let moved = shift(&b, 0.3, cx).unwrap();
    assert!((valid(&moved.body, cx) - want).abs() < 1e-7);
    assert_eq!(moved.body.faces().len(), b.faces().len());
    // Taken in from the rim over the pit: no body without the tip.
    match shift(&b, -1.5, cx) {
        Ok(done) => assert!((valid(&done.body, cx) - want).abs() < 1e-7),
        Err(e) => assert!(!matches!(e, scx_offset::OffsetError::Defect(_)), "{e:?}"),
    }
}

/// A ball-shaped hollow wholly in the post, or half in it and half in the stock.
#[test]
fn a_hollow_in_the_post_stays_where_it_is() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let want = WITH_POST - 4. / 3. * PI * 0.343;
    for z in [10., 10.2, 13.] {
        let ball = scx_make::sphere(&frame(7.4, 0., z), mm(0.7), cx)
            .unwrap()
            .body;
        let stock = cube(cx);
        let b = posted(&stock, 8., cx);
        let b = joined(&b, &ball, Subtract, cx).compact().0;
        let moved = shift(&b, 0.3, cx).unwrap();
        assert!((valid(&moved.body, cx) - want).abs() < 1e-7, "{z}");
        assert_eq!(moved.body.faces().len(), b.faces().len());
    }
}

/// An opening on the rim itself is a bite out of the stock face, no hole in it. A ball half in
/// the post, and a cone whose tip ends there.
#[test]
fn an_opening_on_the_rim_stays_open_in_the_post() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let stock = cube(cx);
    let b = posted(&stock, 8., cx);
    let ball = scx_make::sphere(&frame(10., 0., FOOT), mm(0.7), cx)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(10., 0., -12.), Vec3::Z, -Vec3::X).unwrap();
    let cone = scx_make::cone(&at, [mm(1.2), mm(0.)], mm(25.), cx)
        .unwrap()
        .body;
    // The ball loses the quarter that is under the post and outside the stock. The cone has
    // half of what is below the foot in the stock, and all of its tip in the post.
    let part = |h: f64| PI / 3. * (1.2 * h / 25.) * (1.2 * h / 25.) * h;
    let tip = part(3.);
    for (tool, want) in [
        (&ball, WITH_POST - PI * 0.343),
        (&cone, WITH_POST - (part(23.) - tip) / 2. - tip),
    ] {
        let b = joined(&b, tool, Subtract, cx).compact().0;
        assert!((valid(&b, cx) - want).abs() < 1e-7);
        for x in [8.3, 9., 10.5, 12.] {
            let moved = shift(&b, x - 8., cx).unwrap();
            assert!((valid(&moved.body, cx) - want).abs() < 1e-7, "{x}");
            assert_eq!(moved.body.faces().len(), b.faces().len());
            let back = moved.body.compact().0;
            let back = shift(&back, 8. - x, cx).unwrap();
            assert!((valid(&back.body, cx) - want).abs() < 1e-7, "back from {x}");
        }
    }
}

/// While the post stays across the same rim nothing changes but its place, and the faces
/// stay the same ones.
#[test]
fn a_post_that_stays_over_the_rim_is_moved_as_it_stands() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let stock = cube(cx);
    let b = posted(&stock, 8., cx).compact().0;
    let square = 2400. + 36. * PI;
    // As far as twice the resolution short of leaving the rim on either side.
    for x in [7.00002, 7.5, 9.99, 10., 12., 12.99998] {
        let moved = shift(&b, x - 8., cx).unwrap();
        assert!((valid(&moved.body, cx) - WITH_POST).abs() < 1e-7, "{x}");
        assert!(
            (area(&moved.body) - square - 2. * past(10. - x)).abs() < 1e-6,
            "{x}"
        );
        no_tool(&moved.changes);
        // The last goes too far round for the local move: the post is taken away and set down.
        if x <= 12. {
            assert!(moved.changes.faces.created.is_empty());
            assert!(moved.changes.faces.removed.is_empty());
        }
        let back = moved.body.compact().0;
        let back = shift(&back, 8. - x, cx).unwrap();
        assert!((valid(&back.body, cx) - WITH_POST).abs() < 1e-7);
        assert!((area(&back.body) - square - 2. * past(2.)).abs() < 1e-6);
    }
}

/// Two limits choose who moves the post: a quarter turn of the rim's ends about it, and four
/// resolutions from a tangency. The body is the same on either side of each, there and back.
#[test]
fn the_route_does_not_change_the_body() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let round = scx_make::cylinder(&frame(0., 0., -10.), mm(10.), mm(20.), cx)
        .unwrap()
        .body;
    let block = cube(cx);
    // From 8 the ends have turned a quarter at 12.236.
    let near = [(8., 12.2), (8., 12.3)];
    // Three and five resolutions from the tangency inside at 7 and outside at 13, where the
    // ends of a straight rim turn by more than a quarter.
    let hairs = [
        (12., 7.000_03),
        (12., 7.000_05),
        (8., 12.999_97),
        (8., 12.999_95),
    ];
    for (stock, own, moves) in [
        (&block, 8000., near.iter().chain(&hairs)),
        (&round, 2000. * PI, hairs.iter().chain(&near)),
    ] {
        for &(from, to) in moves {
            let b = posted(stock, from, cx).compact().0;
            let want = own + 54. * PI;
            let there = shift(&b, to - from, cx).unwrap().body.compact().0;
            assert!((valid(&there, cx) - want).abs() < 1e-7, "{own} {to}");
            let back = shift(&there, from - to, cx).unwrap().body.compact().0;
            assert!((valid(&back, cx) - want).abs() < 1e-7, "{own} back {to}");
            assert!((area(&back) - area(&b)).abs() < 1e-6);
            assert_eq!(back.faces().len(), b.faces().len());
        }
    }
}

/// The wall of a cavity 4 mm under the foot stands in line with the wall of the post when
/// that is moved to x = 9. They do not meet.
#[test]
fn a_cavity_under_the_foot_is_not_met_by_the_post() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let hollow = scx_make::block(&frame(-8., -8., -8.), [mm(14.), mm(16.), mm(14.)], cx)
        .unwrap()
        .body;
    let whole = cube(cx);
    let stock = joined(&whole, &hollow, Subtract, cx);
    let want = WITH_POST - 14. * 16. * 14.;
    for from in [0., 6.5, 13.5] {
        let b = posted(&stock, from, cx).compact().0;
        let moved = shift(&b, 9. - from, cx).unwrap();
        assert!((valid(&moved.body, cx) - want).abs() < 1e-7, "{from}");
        assert_eq!(moved.body.faces().len(), stock.faces().len() + 3);
    }
}

/// Each step of the reading is paid for, and a stop is heard.
#[test]
fn a_post_taken_back_pays_for_its_reading_and_hears_a_stop() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let stock = cube(&mut pc.cx(&d));
    let b = posted(&stock, 8., &mut pc.cx(&d)).compact().0;
    let whole = shift(&b, -4., &mut pc.cx(&d)).unwrap().report.work;
    for limit in (0..60).chain([whole / 4, whole / 2, whole - 1]) {
        let mut short = PlainCx::with_budget(limit);
        let e = shift(&b, -4., &mut short.cx(&d)).unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit}: {e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let e = shift(&b, -4., &mut pc.cx_stopping(&d, &stop)).unwrap_err();
    assert!(matches!(e, scx_offset::OffsetError::Stopped), "{e:?}");
}

/// A cut from below whose roof rises 2^-16 mm, 1.5 resolutions, into the post. Filled, the
/// body would have that much too much.
#[test]
fn a_shallow_bite_in_the_post_is_not_filled() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let roof = |x: f64| FOOT + (x - 7.5) / 65_536.;
    let (a, b) = (6.5, 8.5);
    let p = [
        [a, -1., -20.],
        [b, -1., -20.],
        [b, 1., -20.],
        [a, 1., -20.],
        [a, -1., roof(a)],
        [b, -1., roof(b)],
        [b, 1., roof(b)],
        [a, 1., roof(a)],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let f: [&[usize]; 6] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    let wedge = scx_make::polyhedron(&p, &f, cx).unwrap().body;
    let stock = cube(cx);
    let posted = posted(&stock, 8., cx);
    let b = joined(&posted, &wedge, Subtract, cx).compact().0;
    let want = WITH_POST - 80.;
    assert!((valid(&b, cx) - want).abs() < 1e-7);
    // Slid along x by a power of two, nothing about the heights changes.
    let mut far = b.edit();
    let by = Affine::translation(Vec3::X * 1_073_741_824.);
    far.transform(&by, &d).unwrap();
    let far = far.finish(&d).unwrap().0.compact().0;
    for b in [&b, &far] {
        for x in [4., 6.5, 6.8, 7.5, 9.] {
            if let Ok(done) = shift(b, x - 8., cx) {
                assert!((valid(&done.body, cx) - want).abs() < 1e-7, "{x}");
            }
        }
    }
    for x in [7.5, 9.] {
        assert!(shift(&b, x - 8., cx).is_ok());
    }
}

/// Turned, a post moved to where it hangs over the rim by exactly the resolution is refused by
/// name, though that much counts. The local move built this one. It leaves an unsound body on
/// others that end there, so it is not asked.
#[test]
fn a_turned_post_over_the_rim_by_exactly_the_resolution_is_refused_by_name() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let seam = 37_f64.to_radians();
    let at = Frame::new(
        Point3::new(7.000_02, 0., FOOT),
        Vec3::Z,
        Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.),
    )
    .unwrap();
    let post = scx_make::cylinder(&at, mm(3.), mm(6.), cx).unwrap().body;
    let stock = cube(cx);
    let turn = Affine::rotation(Point3::new(3., 4., 5.), Vec3::new(0.6, 0.48, 0.64), 0.7).unwrap();
    let mut e = joined(&stock, &post, Union, cx).edit();
    e.transform(&turn, &d).unwrap();
    let b = e.finish(&d).unwrap().0.compact().0;
    let by = turn.apply_vec(Vec3::X * (7.000_01 - 7.000_02));
    let e = direct::move_faces(&b, &[side(&b)], Motion::Translate(by), cx).unwrap_err();
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported, "{e:?}");
    // Twice as far from the tangency it is moved.
    let by = turn.apply_vec(Vec3::X * 1e-5);
    let moved = direct::move_faces(&b, &[side(&b)], Motion::Translate(by), cx).unwrap();
    assert!((valid(&moved.body, cx) - WITH_POST).abs() < 1e-7);
}
