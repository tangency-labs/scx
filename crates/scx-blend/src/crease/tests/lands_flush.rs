// Written for solidcorex. Apache-2.0.
//! A rail that comes down on a face level with its end face ([`super::super::lands_flush`]).

use super::*;

/// A block 6 high whose corner is cut straight from (20, 6) to (14, 12), and on it a step to x = 19 and
/// y = 11, which stands out over the cut past x = 15 on the one side and past y = 7 on the other. `nets`
/// writes every face as a spline.
fn step(nets: bool) -> Brep {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = Point2::new;
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mut prism = |ring: &[Point2], from: f64, to: f64| {
        let next = ring.iter().cycle().skip(1);
        let sides = ring.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(from), Length::from_mm(to));
        extrude(&region, &at, span, cx).unwrap().body
    };
    let cut = [
        p(0.0, 0.0),
        p(20.0, 0.0),
        p(20.0, 6.0),
        p(14.0, 12.0),
        p(0.0, 12.0),
    ];
    let low = prism(&cut, 0.0, 6.0);
    let high = [p(4.0, 1.0), p(19.0, 1.0), p(19.0, 11.0), p(4.0, 11.0)];
    let high = prism(&high, 6.0, 8.0);
    let body = boolean(&low, &high, BooleanOp::Union, cx).unwrap().body;
    if nets {
        scx_bodyq::nurbs_twin(&body, &[]).unwrap().body
    } else {
        body
    }
}

/// The face whose vertices all satisfy `on`.
fn face(b: &Brep, on: impl Fn(Point3) -> bool) -> FaceId {
    b.faces()
        .find(|f| f.uses().all(|u| on(u.start().point())))
        .unwrap()
        .id()
}

/// On either side of the step the rail ends on the block's top where that goes on beside it, and not where
/// only the overhang is there; the answer is the same on splines, and where the round looks down no face
/// looks back at it. The exact work is enough, one less is not, and a stop ends the call.
#[test]
fn a_rail_lands_on_a_level_face_and_pays_for_the_look() {
    for nets in [false, true] {
        let b = step(nets);
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let under = face(&b, |p| {
            near(p.z, 6.0) && p.x > 15.0 - 1e-9 && p.y > 7.0 - 1e-9 && p.x + p.y > 26.0 - 1e-9
        });
        let long = face(&b, |p| near(p.y, 11.0) && p.z > 5.0);
        let short = face(&b, |p| near(p.x, 19.0) && p.z > 5.0);
        let at = |x: f64, y: f64| Point3::new(x, y, 6.0);
        for (f, q, up, want) in [
            (long, at(13.0, 11.0), Vec3::Z, true),
            (long, at(17.0, 11.0), Vec3::Z, false),
            (long, at(13.0, 11.0), -Vec3::Z, false),
            (short, at(19.0, 5.0), Vec3::Z, true),
            (short, at(19.0, 9.0), Vec3::Z, false),
        ] {
            let what = format!("nets {nets} at {q:?}");
            let tol = b.resolution().approx().mm();
            let run = |grant: u64, halted: bool| {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                if halted {
                    stop.set();
                }
                let got = lands_flush(&b, (f, under), up, q, tol, &mut budget, &stop);
                (got, budget.used())
            };
            let (got, work) = run(u64::MAX, false);
            assert!(matches!(got, Ok(x) if x == want), "{what}");
            assert!(work > 0, "{what}");
            assert!(matches!(run(work, false).0, Ok(x) if x == want), "{what}");
            let short_of = run(work - 1, false).0;
            assert!(matches!(short_of, Err(Halt::Exhausted(_))), "{what}");
            assert!(
                matches!(run(u64::MAX, true).0, Err(Halt::Stopped)),
                "{what}"
            );
        }
    }
}
