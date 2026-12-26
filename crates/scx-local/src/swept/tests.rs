// Written for solidcorex. Apache-2.0.
//! The space made again to the plane asked for, where its walls carry a landing to a gap that
//! may be none or a whole zone ([`super::space`]).

use super::*;
use scx_brep::op::PlainCx;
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
