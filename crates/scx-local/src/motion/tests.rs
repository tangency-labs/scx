// Written for solidcorex. Apache-2.0.
//! What a move pays before it is read as an offset.
use super::*;
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

const POLES: u16 = 120;

/// A plate 10 x 10 x 1 whose top is a net of 120 x 120 points that runs 2 on past it all round. With `miss` the
/// last of them, far off the plate, stands 1 off the plane.
fn plate(miss: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let body = scx_make::block(&Frame::WORLD, [10.0, 10.0, 1.0].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 0.5))
        .unwrap()
        .id();
    let at: Vec<f64> = (0..POLES)
        .map(|i| 14.0 * f64::from(i) / f64::from(POLES - 1) - 2.0)
        .collect();
    let mut points: Vec<[f64; 3]> = at
        .iter()
        .flat_map(|&x| at.iter().map(move |&y| [x, y, 1.0]))
        .collect();
    if miss {
        points.last_mut().unwrap()[2] = 2.0;
    }
    let ends = |i: usize| at[i];
    let mut knots = vec![ends(0)];
    knots.extend(&at);
    knots.push(ends(at.len() - 1));
    let knots = KnotVector::new(1, knots).unwrap();
    let net = Net::new(at.len(), at.len(), points).unwrap();
    let net = NurbsSurface::new(knots.clone(), knots, net, None).unwrap();
    let mut draft = body.edit();
    draft.face_mut(top).unwrap().surface = net.into();
    (draft.finish(cx.doc).unwrap().0, top)
}

/// A net asked to move is read for its plane on the move's grant: every point is paid for before it is
/// read, a net that stands off at its last point no less than a flat one. A grant that ends on the way is
/// spent and a stop is a stop, neither is a net that is not flat, and what was read is in the account of the
/// move whichever way it ends.
#[test]
fn a_net_is_paid_for_before_it_is_read_as_a_plane() {
    let doc = Document::default();
    let by = Vec3::Z * 0.5;
    let all_points = u64::from(POLES) * u64::from(POLES);
    for miss in [false, true] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (body, top) = plate(miss, &mut cx);
        let ask = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let meter = &mut Meter::new(&mut budget, stop);
            let asks = level_asks(&body, &[top], Motion::Translate(by), meter);
            (budget.used(), asks)
        };
        let (all, asks) = ask(u64::MAX, &stop);
        let asks = asks.unwrap();
        assert_eq!(asks.is_none(), miss);
        if let Some(asks) = asks {
            assert!((asks[0].1.mm() - 0.5).abs() < 1e-12);
        }
        assert!(all >= all_points, "{all}");
        for grant in [0, 3, all / 2, all - 1] {
            let (used, asks) = ask(grant, &stop);
            let spent = asks.is_err_and(|e| e.kind() == ErrorKind::Exhausted);
            assert!(spent && used <= grant + 256, "{used} of {grant}");
        }
        // Stopped at its last charge, at the net's last points.
        let face = body.face(top).unwrap();
        let mut asked = 0;
        let count = |_| {
            asked += 1;
            Ok::<_, LocalError>(())
        };
        crate::loops::flat_face_by(face, 1e-5, count).unwrap();
        let (late, mut left) = (Stop::new(), asked);
        let mut budget = Budget::unlimited();
        let mut meter = Meter::new(&mut budget, &late);
        let halted = crate::loops::flat_face_by(face, 1e-5, |n| {
            left -= 1;
            if left == 0 {
                late.set();
            }
            meter.spend(usize::try_from(n).unwrap())
        });
        assert!(matches!(halted, Err(LocalError::Stopped)));
        assert!(budget.used() < all && budget.used() + 256 >= all);

        // The whole move: made, and ended in the read.
        let made = move_faces(&body, &[top], Motion::Translate(by), &mut cx).unwrap();
        assert!(made.report.work >= all, "{}", made.report.work);
        let short = Settings::new().with_budget(all / 2);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &short, &mut scratch, &stop, &NoTrace);
        let ended = move_faces(&body, &[top], Motion::Translate(by), &mut cx);
        assert!(ended.is_err_and(|e| e.kind() == ErrorKind::Exhausted));
        let since = scratch.unreported();
        assert!(since > all / 2 - 256, "{since} of {all}");
    }
}
