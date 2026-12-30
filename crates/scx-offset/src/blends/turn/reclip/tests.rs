// Written for solidcorex. Apache-2.0.
//! The choice of [`Recut::plan`]: read to the last digit wherever a plane is stored, and paid for.
use super::*;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Span, cylinder, extrude};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

const ZONE: f64 = 1e-5;
const O: Point3 = Point3::ORIGIN;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// One plane 9 from the Z axis in the plane z = 0, stored near the axis and 2^39 mm along itself.
/// Upright, or leaning by 60 degrees.
fn stored(leaning: bool) -> [(Point3, Vec3); 2] {
    let (k, z) = if leaning {
        (0.5, 0.75_f64.sqrt())
    } else {
        (1., 0.)
    };
    let n = Vec3::new(0.6 * k, 0.8 * k, z);
    let far = scx_num::fmath::powi(2., 39);
    [
        (Point3::new(15., 0., 0.), n),
        (Point3::new(0.8 * far + 15., -0.6 * far, 0.), n),
    ]
}

/// A move of three zones added to an origin 2^39 mm off is lost, and with it the change of the
/// bevel's end. Read over the old centre it is not.
#[test]
fn an_end_does_not_turn_on_where_its_plane_is_stored() {
    use End::{Stopped, Through, Touching};
    let step = 3. * ZONE;
    for (p, n) in stored(false) {
        let at = |radius, out, lift| End::at((p, n, out), (O, Vec3::Z, radius), lift, ZONE);
        // out to the contact and past it, and back
        assert_eq!(at(9. + step, 0., 0.), Some(Through));
        assert_eq!(at(9. + step, step, 0.), Some(Touching));
        assert_eq!(at(9. + step, 2. * step, 0.), Some(Stopped));
        assert_eq!(at(9., 0., 0.), Some(Touching));
        assert_eq!(at(9., -step, 0.), Some(Through));
        assert_eq!(at(9. - step, 0., 0.), Some(Stopped));
        assert_eq!(at(9. - step, -step, 0.), Some(Touching));
        // the same by the cap, and by both at once
        assert_eq!(at(9. + step, 0., step), Some(Touching));
        assert_eq!(at(9. + step, step, step), Some(Stopped));
        assert_eq!(at(9., 0., -step), Some(Through));
        assert_eq!(at(9., -step, step), Some(Touching));
    }
    for (p, n) in stored(true) {
        let at = |radius, out, lift| End::at((p, n, out), (O, Vec3::Z, radius), lift, ZONE);
        // the flat going out by d takes its line out by 2 d
        assert_eq!(at(9. + step, 0., 0.), Some(Through));
        assert_eq!(at(9. + step, 0.5 * step, 0.), Some(Touching));
        assert_eq!(at(9. + step, step, 0.), Some(Stopped));
        assert_eq!(at(9., -0.5 * step, 0.), Some(Through));
        // the cap going out by d brings the line in by tan 60 d, and the circle by d
        assert_eq!(
            at(9. + step, 0., -step / (3_f64.sqrt() - 1.)),
            Some(Touching)
        );
        assert_eq!(at(9., 0., 2. * step), Some(Through));
        assert_eq!(at(9., 0., -2. * step), Some(Stopped));
    }
}

/// A setback is read off two planes square to the axis, wherever their origins lie on them.
#[test]
fn a_height_does_not_turn_on_where_its_plane_is_stored() {
    for (p, n) in stored(false).into_iter().chain(stored(true)) {
        let near = height(O, n, Point3::new(15., 0., 0.));
        assert!((height(O, n, p) - near).abs() < 1e-15 * near);
        assert!((height(p, n, O) + near).abs() < 1e-15 * near);
    }
}

fn ring(sides: usize, r: f64) -> Vec<Segment> {
    let at = |k: usize| {
        let a = core::f64::consts::TAU * (k % sides) as f64 / sides as f64;
        Point2::new(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a))
    };
    (0..sides)
        .map(|k| Segment::line(at(k), at(k + 1)))
        .collect()
}

fn prism(sides: usize, r: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let region = Region::new(ring(sides, r), vec![], cx.doc.resolution()).unwrap();
    let made = extrude(&region, &Frame::WORLD, Span::new(mm(0.), mm(17.)), cx).unwrap();
    (made.body, made.faces.end)
}

/// A round bar between flats at x = -8 and 9, a many-sided hole through it, its bottom rim on one
/// side bevelled 0.5: the body with its top, its bottom and the flat at 9.
fn bored(sides: usize, cx: &mut Cx<'_>) -> (Brep, [FaceId; 3]) {
    use scx_boolean::{BooleanOp, boolean};
    let bar = cylinder(&Frame::WORLD, mm(10.), mm(17.), cx).unwrap().body;
    let frame = Frame::new(Point3::new(-8., -11., -2.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&frame, [mm(17.), mm(22.), mm(22.)], cx).unwrap();
    let bar = boolean(&bar, &block.body, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let hole = prism(sides, 3., cx).0;
    let bar = boolean(&bar, &hole, BooleanOp::Subtract, cx).unwrap().body;
    let rim = bar.edges().find(|e| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        ) && [e.start(), e.end()]
            .iter()
            .all(|v| v.point().z.abs() < 1e-6 && v.point().y < 0.)
    });
    let ask = scx_blend::BlendAsk {
        edges: vec![rim.unwrap().id()],
        size: scx_blend::Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.5))),
        section: Section::Chord,
    };
    let b = scx_blend::blend(&bar, &[ask], cx).unwrap().done.body;
    let face = |n: Vec3| {
        let far = |f: &Face<'_>| outward_plane(*f).is_some_and(|(_, m)| m.dot(n) > 0.999);
        let most = |f: &Face<'_>| outward_plane(*f).unwrap().0.to_vec().dot(n);
        let all = b.faces().filter(far);
        all.max_by(|x, y| most(x).total_cmp(&most(y))).unwrap().id()
    };
    let faces = [face(Vec3::Z), face(-Vec3::Z), face(Vec3::X)];
    (b, faces)
}

/// What [`Recut::plan`] says of moving `faces` out by `d` within `limit` units, and what it spent.
fn asked(
    b: &Brep,
    faces: &[FaceId],
    d: f64,
    limit: u64,
    stopped: bool,
    doc: Document,
) -> (Result<bool, OffsetError>, u64) {
    let mut pc = PlainCx::with_budget(limit);
    let stop = scx_num::budget::Stop::new();
    if stopped {
        stop.set();
    }
    let by = |_: &mut Budget, _: &mut Cx<'_>| Ok(Some(faces.iter().map(|&f| (f, mm(d))).collect()));
    let plan = Recut::plan(b, faces, None, by, &mut pc.cx_stopping(&doc, &stop));
    (plan.map(|p| p.is_some()), pc.charged())
}

/// Every side read is paid for before it is read, also where nothing comes of it: a cap of many
/// sides without a bevel, one beside the cap that has it, and a flat whose cap carries it.
#[test]
fn the_choice_is_paid_for_also_where_it_is_no() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let sides = 400;
    let (plain, end) = prism(sides, 10., &mut pc.cx(&doc));
    let (b, [top, bottom, flat]) = bored(120, &mut pc.cx(&doc));
    let cases = [
        (&plain, vec![end], sides, false),
        (&b, vec![top], 120, false),
        (&b, vec![top, bottom], 240, true),
        (&b, vec![flat], 4, true),
    ];
    for (body, faces, least, want) in cases {
        let ask = |limit, stopped| asked(body, &faces, 0.625, limit, stopped, doc);
        let (said, all) = ask(u64::MAX, false);
        assert_eq!(said, Ok(want), "{faces:?}");
        assert!(all > least as u64, "{all} for {least} sides");
        assert_eq!(ask(all, false), (Ok(want), all));
        for short in [0, 1, all / 3, all / 2, all - 1] {
            let (said, spent) = ask(short, false);
            assert_eq!(said, Err(OffsetError::Exhausted), "{short} of {all}");
            assert!(spent > short && spent <= all, "{spent} on {short} of {all}");
        }
        assert_eq!(ask(u64::MAX, true), (Err(OffsetError::Stopped), 0));
    }
}
