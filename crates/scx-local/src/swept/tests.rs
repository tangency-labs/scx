// Written for solidcorex. Apache-2.0.
//! The space made again to the plane asked for, where its walls carry a landing to a gap that
//! may be none or a whole zone ([`super::space`]).

use super::*;
use scx_brep::op::{NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_num::frame::Sense;
use scx_planar::Segment;

/// A tilt, 2^-51, that is parallel to rounding.
const TILT: f64 = 2.0 * f64::EPSILON;

/// The block 60 x 50 x 65 on z = 0 with a pocket down to z 50 whose walls at x 17 and 31 run
/// apart by 0.25 a height downward: they reach x 4.5 and 43.5 at the underside. With it the
/// pocket's floor and the block's underside.
fn pocketed(cx: &mut Cx<'_>) -> (Brep, FaceId, Surface) {
    let v = |x, y, z| Vec3::new(x, y, z);
    let stock = scx_make::block(&Frame::WORLD, [60.0, 50.0, 65.0].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let at = Frame::new(
        Point3::new(0.0, 30.0, 0.0),
        v(0.0, -1.0, 0.0),
        v(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at_corner = [[17.0, 50.0], [31.0, 50.0], [26.0, 70.0], [22.0, 70.0]];
    let sides = (0..4)
        .map(|i| {
            let [a, b] = [at_corner[i], at_corner[(i + 1) % 4]];
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let tool = scx_make::extrude(&region, &at, span, cx).unwrap().body;
    let body = scx_boolean::boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let level = |z: f64| {
        let mut hit = body.faces().filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
        });
        let one = hit.next().unwrap();
        assert!(hit.next().is_none());
        (one.id(), one.surface().clone())
    };
    let (floor, under) = (level(50.0).0, level(0.0).1);
    (body, floor, under)
}

/// The plane at the height `mid + rise (x - 24)`.
fn sloped(mid: f64, rise: f64) -> Surface {
    let at = Frame::new(
        Point3::new(24.0, 25.0, mid),
        Vec3::new(-rise, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Plane(Plane::new(at))
}

/// t2 1226C: over the floor (x 17 to 31) the gap to the underside is a web, and at the wall's
/// foot (x 43.5) it is a zone and more, or less than nothing. The space then ends on the plane
/// asked for, with no web, as if it had not been told of the landing, and what the first try
/// cost is counted too. A gap that is a web all over is landed on.
#[test]
fn a_space_its_walls_carry_past_a_web_is_made_to_the_plane_asked_for() {
    let doc = scx_brep::Document::default();
    let zone = doc.resolution().zone().mm();
    for (mid, rise, lands) in [
        (zone - 12.0 * TILT, TILT, false),
        (12.0 * TILT, -TILT, false),
        (0.5 * zone, TILT, true),
    ] {
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let (body, floor, under) = pocketed(&mut cx);
        let to = sloped(mid, rise);
        let (Surface::Plane(q), Surface::Plane(past)) = (&to, &under) else {
            panic!()
        };
        // Over the floor alone it is a web.
        let down = Vec3::new(0.0, 0.0, -1.0);
        let own_box = body.face(floor).unwrap().bounding_box().unwrap();
        let most = gaps(own_box, q.frame(), past.frame(), down);
        assert!(is_web(&most, zone), "{most:?}");
        let most = most.iter().fold(0.0_f64, |a, h| a.max(h.hi));

        let mut made = |land: Option<&Landing>| {
            let since = cx.scratch.unreported();
            let s = space(&body, floor, &to, land, &mut cx).unwrap().unwrap();
            (s, cx.scratch.take_unreported(since))
        };
        let (plain, once) = made(None);
        let (s, work) = made(Some(&(under.clone(), most)));
        assert!(!s.add && plain.web.is_none());
        assert_eq!(s.web.is_some(), lands, "{mid}");
        assert!(once > 0);
        let cap = |s: &Space| {
            let b = s.body.bounding_box().unwrap();
            let floor_of = s.body.faces().filter(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().z.abs() > 0.5 && p.frame().origin().z < 25.0)
            });
            let at: Vec<f64> = floor_of
                .map(|f| match f.surface() {
                    Surface::Plane(p) => p.frame().origin().z,
                    _ => f64::NAN,
                })
                .collect();
            assert_eq!(at.len(), 1);
            (at[0], b.max().x - b.min().x)
        };
        let ((z, wide), (z0, wide0)) = (cap(&s), cap(&plain));
        // The rounding of the 50 the space is long.
        assert!((z0 - mid).abs() < 1e-13, "{z0} for {mid}");
        assert!((wide0 - 39.0).abs() < 4.0 * zone, "{wide0}");
        if lands {
            assert!(z.abs() < 1e-13, "{z}");
        } else {
            assert_eq!((z, wide), (z0, wide0));
            // The space to the landing, thrown away, and the one kept.
            assert!(work >= 2 * once, "{work} of {once}");
        }
    }
}

/// A bar whose section is the square of side 10 with one end a half circle, tangent to its two
/// sides: the outline, about the middle of the square.
fn round_ended(res: scx_num::units::Resolution) -> Region {
    let p = Point2::new;
    let sides = vec![
        Segment::line(p(-5.0, -5.0), p(5.0, -5.0)),
        Segment::arc(p(5.0, 0.0), p(5.0, -5.0), p(5.0, 5.0), Sense::Forward),
        Segment::line(p(5.0, 5.0), p(-5.0, 5.0)),
        Segment::line(p(-5.0, 5.0), p(-5.0, -5.0)),
    ];
    Region::new(sides, vec![], res).unwrap()
}

/// The edges of `body` the plane `at` may cross, with whether each is a rail and what that owes.
fn read(body: &Brep, at: &Plane, cx: &mut Cx<'_>) -> Vec<(EdgeId, bool, Vec<Owed>)> {
    let edges: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
    edges
        .into_iter()
        .filter_map(|e| {
            let mark = cx.scratch.owed_mark();
            if !crosses(body, e, at, cx).unwrap() {
                assert!(cx.scratch.take_owed(mark).is_empty());
                return None;
            }
            let rail = is_rail(body, e, cx).unwrap();
            let owed = cx.scratch.take_owed(mark).iter().map(|o| o.owed).collect();
            Some((e, rail, owed))
        })
        .collect()
}

fn level(z: f64) -> Plane {
    let at = Point3::new(0.0, 0.0, z);
    Plane::new(Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// A round-ended bar twisted by half a radian: its walls are sweeps, whose normals no proof reads.
/// Of its four long edges the half circle's two are rails and the square's two corners are not;
/// each answer is read at stations and owed, in both modes.
#[test]
fn a_rail_between_swept_walls_is_read_at_stations_and_owed() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = scx_brep::Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let line = scx_make::Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 12.0),
        };
        let path = scx_make::Path::new(&[line], doc.resolution()).unwrap();
        let shape = scx_make::Shape {
            twist: 0.5,
            ..scx_make::Shape::PLAIN
        };
        let body = scx_make::sweep(
            &round_ended(doc.resolution()),
            &Frame::WORLD,
            &path,
            &scx_make::PathFrame::Shaped(shape),
            cx,
        )
        .unwrap()
        .body;
        let got = read(&body, &level(6.0), cx);
        assert_eq!(got.len(), 4, "{got:?}");
        assert_eq!(got.iter().filter(|x| x.1).count(), 2, "{got:?}");
        assert!(got.iter().all(|x| x.2 == [Owed::TangentSampled]), "{got:?}");
    }
}

/// The same section turned about an axis 10 off its flat end: the half circle's two rails are circles between a
/// torus and a plane or a cylinder. A plane through the axis crosses every circle, and all of it
/// is proved: nothing is owed. A plane that only touches the rails'
/// sides, or lies past them, crosses neither.
#[test]
fn a_circle_rail_is_proved_and_owes_nothing() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(10.0, -5.0), p(20.0, -5.0)),
        Segment::arc(p(20.0, 0.0), p(20.0, -5.0), p(20.0, 5.0), Sense::Forward),
        Segment::line(p(20.0, 5.0), p(10.0, 5.0)),
        Segment::line(p(10.0, 5.0), p(10.0, -5.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let body = scx_make::revolve(&region, &Frame::WORLD, scx_make::Turn::Full, cx)
        .unwrap()
        .body;
    let got = read(&body, &level(0.0), cx);
    let round = |e: EdgeId| match body.edge(e).unwrap().shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } => Some(c.radius().mm()),
        _ => None,
    };
    let mut rings: Vec<_> = got
        .iter()
        .filter_map(|x| Some((round(x.0)?, x.1)))
        .collect();
    rings.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(
        rings,
        [(10.0, false), (10.0, false), (20.0, true), (20.0, true)]
    );
    assert!(got.iter().all(|x| x.2.is_empty()), "{got:?}");
    let zone = doc.resolution().zone().mm();
    let crossed = |z: f64, cx: &mut Cx<'_>| {
        let got = read(&body, &level(z), cx);
        got.iter().filter(|x| round(x.0).is_some()).count()
    };
    assert_eq!(crossed(20.0 - 2.0 * zone, cx), 2);
    assert_eq!(crossed(20.0, cx), 0);
    assert_eq!(crossed(26.0, cx), 0);
}

/// A plane whose origin is 2^43 along it from an edge 8e-5 long that it cuts in half square on
/// (review 1291R): in ordinary doubles both ends' heights, 2.8e-5 either way, are lost.
#[test]
fn an_edge_far_from_a_planes_origin_is_not_said_to_miss_it() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let side = 8e-5;
    let corner = Point3::new(-0.5 * side, 0.0, 0.0);
    let at = Frame::new(corner, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let body = scx_make::block(&at, [side, 1.0, 1.0].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let far = 8_796_093_022_208.0;
    let to = Frame::new(
        Point3::new(far, -far, 0.0),
        Vec3::new(1.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let to = Plane::new(to.unwrap());
    let short = body.edges().find(|e| {
        let [a, b] = [e.start().point(), e.end().point()];
        a.y == 0.0 && b.y == 0.0 && a.z == 0.0 && b.z == 0.0
    });
    assert!(crosses(&body, short.unwrap().id(), &to, cx).unwrap());
}
