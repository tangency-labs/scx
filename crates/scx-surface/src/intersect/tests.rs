// Written for solidcorex. Apache-2.0.
//! How far whole turns move a conic's angle, against the angle itself.

#![allow(clippy::unwrap_used)]

use core::f64::consts::FRAC_PI_2;

use scx_curve::Ellipse;

use super::*;

/// Review 1276T of row PF7507: the angle pi/2 on a closed ellipse, one semiaxis much shorter than
/// the other, whose extent starts 134217729 turns on. Placing it there moves it by 6.65e-8 and the
/// turn that joins the curve's two ends by 5.56e-8 more, the same way: the end of the joined
/// piece is 1.2211e-7 off (exact arithmetic on the doubles), past what either alone allows. A
/// curve that is not closed has no such join.
#[test]
fn a_cut_carried_over_a_closed_conics_join_is_charged_both_turns() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let (a, b) = (Length::from_mm(2.0), Length::from_mm(0.01));
    let c = Curve::from(Ellipse::new(frame, a, b, Sense::Forward).unwrap());
    let lo = 134_217_729.0 * TAU;
    let closed = Path::of(&c, &Extent1d::new(lo, lo + TAU).unwrap()).unwrap();
    assert!(closed.closed);
    let t = FRAC_PI_2;
    let to = closed.turned(t);
    let on = to + TAU;
    // The sine of the angle from `t`: the cross product of the two directions.
    let off = |x: f64| fmath::sin(x) * fmath::cos(t) - fmath::cos(x) * fmath::sin(t);
    assert!((off(to).abs() - 6.647_38e-8).abs() < 1e-12, "{}", off(to));
    assert!((off(on).abs() - 1.221_10e-7).abs() < 1e-12, "{}", off(on));
    let each = closed.turn_error(t, to).max(closed.turn_error(to, on));
    assert!(each < off(on).abs(), "{each}");
    let charged = closed.placing_error(t);
    assert!(
        charged >= off(on).abs() && charged < 2.0 * off(on).abs(),
        "{charged}"
    );
    let open = Path::of(&c, &Extent1d::new(lo, lo + 2.0).unwrap()).unwrap();
    assert_eq!(open.placing_error(t), open.turn_error(t, to));
}
