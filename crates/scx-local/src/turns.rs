// Written for solidcorex. Apache-2.0.
//! Parameters of periodic curves moved by whole periods.
//!
//! Each of the four half-open turns is told from the end it is given: that end is exact, the
//! other is where the sum rounds to. A parameter in the turn keeps its bits; one on a written
//! end the turn leaves out goes to the other; any other lands inside, however far off it is.

use scx_curve::{Curve, CurveError};
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;

/// `t` moved by whole periods `per` into `[from, from + per)`.
pub(crate) fn from_on(t: f64, from: f64, per: f64) -> f64 {
    let end = from + per;
    if t >= from && t < end {
        return t;
    }
    let on = from + ahead(t, from, per);
    if on < end { on } else { from }
}

/// `t` moved by whole periods `per` into `(from, from + per]`.
pub(crate) fn past(t: f64, from: f64, per: f64) -> f64 {
    let end = from + per;
    if t > from && t <= end {
        return t;
    }
    let on = from + ahead(t, from, per);
    if on > from && on < end { on } else { end }
}

/// `t` moved by whole periods `per` into `[to - per, to)`.
pub(crate) fn before(t: f64, to: f64, per: f64) -> f64 {
    -past(-t, -to, per)
}

/// `t` moved by whole periods `per` into `(to - per, to]`.
pub(crate) fn up_to(t: f64, to: f64, per: f64) -> f64 {
    -from_on(-t, -to, per)
}

/// How far `t` is past the last whole turn from `from`, in `[0, per)`: 0 where it is written a
/// period from `from`. The remainders are exact, so no turn is lost however many there are.
fn ahead(t: f64, from: f64, per: f64) -> f64 {
    if t == from || t == from + per || t == from - per {
        return 0.0;
    }
    // In (-2 per, 2 per).
    let d = t % per - from % per;
    let d = if d < -per { d + per } else { d };
    let d = if d < 0.0 { d + per } else { d };
    // What rounds up to a turn is one.
    if d < per { d } else { d - per }
}

/// Whether the parameter of `curve` tells a step of `tol` apart at both ends of `over`, each by
/// the curve's own speed there.
pub(crate) fn holds_step(curve: &Curve, over: &Extent1d, tol: f64) -> bool {
    [over.min(), over.max()].iter().all(|&t| {
        let eps = param_tol(curve, t, tol);
        t + eps > t && t - eps < t
    })
}

/// The pieces an arc's length is cut into at most, to tell it from the tolerance: one so near
/// it that these do not settle it is taken as longer.
const ARC_PIECES: usize = 64;

/// Whether `curve` from `from` on to `to`, at most a turn, is no longer than `tol`: proved so by
/// its own length, not by its speed at an end, which near an ellipse's tip is far below the
/// speed a little on. Ends farther apart than `tol` settle it at once.
///
/// # Errors
///
/// As [`Curve::length_at_most`].
pub(crate) fn negligible(curve: &Curve, from: f64, to: f64, tol: f64) -> Result<bool, CurveError> {
    let Some(arc) = Extent1d::new(from, to).filter(|i| i.length() > 0.0) else {
        return Ok(true);
    };
    if curve.point(from).distance(curve.point(to)) > tol {
        return Ok(false);
    }
    Ok(curve.length_at_most(arc, tol, ARC_PIECES)? == Some(true))
}

/// Whether closed `curve` of period `per` from `from` on to `to`, past it, is its whole turn or
/// leaves no more than `tol` of it ([`negligible`]).
///
/// # Errors
///
/// As [`negligible`].
pub(crate) fn whole_turn(
    curve: &Curve,
    from: f64,
    to: f64,
    per: f64,
    tol: f64,
) -> Result<bool, CurveError> {
    negligible(curve, to, from + per, tol)
}

/// The range `was` of closed `curve`, of period `per`, grown to the feet `[t0, t1]` of its new
/// ends: `t0` read back from the old start and `t1` on from the old end, each a turn off where it
/// must be. A foot inside `was` is an end that did not grow only where the arc it cuts off is
/// proved no longer than `tol` ([`negligible`]); every other is read outwards, so the old range is
/// kept, and the result can be more than a turn. The two can cross only where `was` is itself
/// no longer than two such arcs.
///
/// # Errors
///
/// As [`negligible`].
pub(crate) fn grown_range(
    curve: &Curve,
    was: &Extent1d,
    [t0, t1]: [f64; 2],
    per: f64,
    tol: f64,
) -> Result<[f64; 2], CurveError> {
    let (from, to) = (was.min(), was.max());
    let start = from_on(t0, from, per);
    let end = up_to(t1, to, per);
    Ok([
        if negligible(curve, from, start, tol)? {
            start
        } else {
            up_to(t0, from, per)
        },
        if negligible(curve, end, to, tol)? {
            end
        } else {
            from_on(t1, to, per)
        },
    ])
}

/// The range `was` of closed `curve` with new ends of feet `[t0, t1]`: an end that is `cut` lies
/// inside `was` and is read there, the other as [`grown_range`] reads it. Two cut past each other
/// come back in that order.
///
/// # Errors
///
/// As [`negligible`].
pub(crate) fn cut_range(
    curve: &Curve,
    was: &Extent1d,
    [t0, t1]: [f64; 2],
    cut: [bool; 2],
    per: f64,
    tol: f64,
) -> Result<[f64; 2], CurveError> {
    let [start, end] = grown_range(curve, was, [t0, t1], per, tol)?;
    Ok([
        if cut[0] {
            from_on(t0, was.min(), per)
        } else {
            start
        },
        if cut[1] {
            up_to(t1, was.max(), per)
        } else {
            end
        },
    ])
}

/// The feet `[t0, t1]` of new ends as a range inside `was`, trimmed at will: `None` where one lies
/// outside `was` by more than an arc proved no longer than `tol` ([`negligible`]), or where they
/// do not run on from the first to the second.
///
/// # Errors
///
/// As [`negligible`].
pub(crate) fn trimmed(
    curve: &Curve,
    was: &Extent1d,
    [t0, t1]: [f64; 2],
    per: f64,
    tol: f64,
) -> Result<Option<Extent1d>, CurveError> {
    let (from, to) = (was.min(), was.max());
    let within = |t: f64| -> Result<Option<f64>, CurveError> {
        let on = from_on(t, from, per);
        if on <= to || negligible(curve, to, on, tol)? {
            return Ok(Some(on));
        }
        let back = up_to(t, from, per);
        Ok(negligible(curve, back, from, tol)?.then_some(back))
    };
    let (Some(a), Some(b)) = (within(t0)?, within(t1)?) else {
        return Ok(None);
    };
    Ok(Extent1d::new(a, b).filter(|_| b > a))
}

/// `tol` as a step of `curve`'s parameter at `t`.
fn param_tol(curve: &Curve, t: f64, tol: f64) -> f64 {
    tol / curve.jet::<1>(t, Approach::Above).d[0].length().max(tol)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use core::f64::consts::{FRAC_PI_2, TAU};

    use scx_curve::Ellipse;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    const PERIODS: [f64; 5] = [1.0, TAU, 0.1, 360.0, 1.0e-3];

    /// Row `PF6607`: a parameter any number of turns off is brought back in one step (turn by
    /// turn, 1e17 less a period of 1 is 1e17 again), and one in place is left bit for bit.
    #[test]
    fn a_parameter_many_turns_off_is_brought_back_in_one_step() {
        for t in [0.25, 1.25, -7.75, 3.0e9 + 0.25, -3.0e9 + 0.25] {
            assert_eq!(from_on(t, 0.0, 1.0), 0.25);
            assert_eq!(past(t, 0.0, 1.0), 0.25);
            assert_eq!(before(t, 1.0, 1.0), 0.25);
            assert_eq!(up_to(t, 1.0, 1.0), 0.25);
        }
        assert_eq!(from_on(0.1 + 0.2, 0.0, 1.0), 0.1 + 0.2);
        // What rounds onto the end left out is the other end, and a small step is kept.
        assert_eq!(from_on(-1.0e-20, 0.0, 1.0), 0.0);
        assert_eq!(past(-1.0e-20, 0.0, 1.0), 1.0);
        assert_eq!(past(1.0e-20, 0.0, 1.0), 1.0e-20);
        assert_eq!(before(-1.0e-20, 0.0, 1.0), -1.0e-20);
    }

    /// The written ends of a turn, and the parameters next to them on both sides: an end goes
    /// to the end its turn takes, exactly, and its neighbours stay the turn's first and last.
    #[test]
    fn a_written_end_goes_to_the_end_its_turn_takes() {
        for per in PERIODS {
            for at in [0.0, 0.1, 0.2, -0.3, 2.9, 1.0e3, -1.0e3 / 3.0] {
                let what = format!("{at} by {per}");
                let (hi, lo) = (at + per, at - per);
                // two roundings of the sum, and the step to the neighbour
                let near = 4.0 * f64::EPSILON * (at.abs() + per);
                for t in [at, hi, lo] {
                    assert_eq!(from_on(t, at, per), at, "{what}: {t}");
                    assert_eq!(past(t, at, per), hi, "{what}: {t}");
                    assert_eq!(before(t, at, per), lo, "{what}: {t}");
                    assert_eq!(up_to(t, at, per), at, "{what}: {t}");
                }
                for t in [at, hi, lo].map(f64::next_up) {
                    let on = [from_on(t, at, per), past(t, at, per)];
                    assert!(on[0] >= at && on[0] - at <= near, "{what}: {t} {on:?}");
                    // a step too small to be told from the end is that end, a turn on
                    assert!(
                        on[1] > at && (on[1] - at <= near || on[1] == hi),
                        "{what}: {t} {on:?}"
                    );
                    let on = [before(t, at, per), up_to(t, at, per)];
                    assert!(on[0] >= lo && on[0] - lo <= near, "{what}: {t} {on:?}");
                    assert!(
                        on[1] > lo && (on[1] - lo <= near || on[1] == at),
                        "{what}: {t} {on:?}"
                    );
                }
                for t in [at, hi, lo].map(f64::next_down) {
                    let on = [from_on(t, at, per), past(t, at, per)];
                    assert!(
                        on[0] < hi && (hi - on[0] <= near || on[0] == at),
                        "{what}: {t} {on:?}"
                    );
                    assert!(on[1] <= hi && hi - on[1] <= near, "{what}: {t} {on:?}");
                    let on = [before(t, at, per), up_to(t, at, per)];
                    assert!(
                        on[0] < at && (at - on[0] <= near || on[0] == lo),
                        "{what}: {t} {on:?}"
                    );
                    assert!(on[1] <= at && at - on[1] <= near, "{what}: {t} {on:?}");
                }
            }
        }
    }

    /// The upper end is the one given: a foot at `t` itself is a whole turn back from it,
    /// where `(t - TAU) + TAU` is a step past `t` and would leave it in place.
    #[test]
    fn a_turn_told_from_its_upper_end_keeps_that_end() {
        let t = 0.2;
        assert!((t - TAU) + TAU > t);
        assert_eq!(before(t, t, TAU), t - TAU);
        assert_eq!(up_to(t, t, TAU), t);
        assert_eq!(from_on(0.1 + TAU, 0.1, TAU), 0.1);
    }

    /// Any shift, both ways and by any period: what comes back is in its turn, and whole
    /// periods from what went in (checked by the exact remainder of the difference).
    #[test]
    fn a_large_shift_lands_in_its_turn_and_keeps_its_phase() {
        for per in PERIODS {
            for size in [1.0, 1.0e3, 1.0e6, 1.0e9, 1.0e12, 1.0e18, 1.0e300] {
                for t in [size, -size, size / 3.0, -size / 7.0] {
                    for at in [0.0_f64, 0.1, -2.0, 50.0] {
                        let what = format!("{t} from {at} by {per}");
                        let near = 8.0 * f64::EPSILON * (at.abs() + per);
                        let phase = |on: f64| {
                            let d = (on % per - t % per).abs();
                            d.min((d - per).abs()).min((d - 2.0 * per).abs()) <= near
                        };
                        let on = from_on(t, at, per);
                        assert!(on >= at && on < at + per && phase(on), "{what}: {on}");
                        let on = past(t, at, per);
                        assert!(on > at && on <= at + per && phase(on), "{what}: {on}");
                        let on = before(t, at, per);
                        assert!(on >= at - per && on < at && phase(on), "{what}: {on}");
                        let on = up_to(t, at, per);
                        assert!(on > at - per && on <= at && phase(on), "{what}: {on}");
                    }
                }
            }
        }
    }

    /// An ellipse of half axes 1e6 and 1: at its tip the parameter runs at speed 1, a quarter
    /// on at 1e6. Out at 1e6 a parameter tells 1.2e-10 apart, so a step of 1e-5 there (1e-5 of
    /// parameter at the tip, 1e-11 at the quarter) is held at the one end and not at the other.
    #[test]
    fn each_end_of_a_range_is_held_to_its_own_speed() {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let e = Curve::Ellipse(Ellipse::new(at, mm(1.0e6), mm(1.0), Sense::Forward).unwrap());
        let tip = (1.0e6 / TAU).round() * TAU;
        let over = |a: f64, b: f64| Extent1d::new(tip + a, tip + b).unwrap();
        assert!(holds_step(&e, &over(0.0, 1.0e-6), 1e-5));
        assert!(!holds_step(&e, &over(0.0, FRAC_PI_2), 1e-5));
        assert!(!holds_step(&e, &over(-FRAC_PI_2, 0.0), 1e-5));
        let home = Extent1d::new(0.0, FRAC_PI_2).unwrap();
        assert!(holds_step(&e, &home, 1e-5));
    }

    /// The ellipse `(100 cos t, 0.01 sin t)` grown round to just short of its tip: 8e-4 of its
    /// parameter there is an arc of 3.36e-5, 4e-4 one of 9.29e-6, though the speed at the tip
    /// takes both for less than 1e-5.
    #[test]
    fn a_turn_is_whole_by_the_length_it_leaves() {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let e = Curve::Ellipse(Ellipse::new(at, mm(100.0), mm(0.01), Sense::Forward).unwrap());
        for off in [0.0, TAU, -TAU, 1.0e3 * TAU] {
            let whole = |a: f64, b: f64| whole_turn(&e, a + off, b + off, TAU, 1e-5).unwrap();
            assert!(!whole(8.0e-4, TAU));
            assert!(!whole(0.0, TAU - 8.0e-4));
            assert!(whole(4.0e-4, TAU));
            assert!(whole(0.0, TAU - 4.0e-4));
            assert!(whole(0.2, 0.2 + TAU));
            assert!(whole(0.2, 0.3 + TAU));
            assert!(!whole(0.2, 3.0));
        }
    }

    /// The ellipse of [`a_turn_is_whole_by_the_length_it_leaves`].
    fn flat() -> Curve {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        Curve::Ellipse(Ellipse::new(at, mm(100.0), mm(0.01), Sense::Forward).unwrap())
    }

    /// That ellipse from its tip on to 1, grown: a foot 8e-4 inside its old start would leave out
    /// an arc of 3.36e-5, so it is read a turn back and the range is more than a turn; one 4e-4
    /// inside leaves out 9.29e-6 and is that end. Both ends, by mirror, and whole turns off.
    #[test]
    fn a_foot_inside_the_old_range_is_its_end_only_within_the_tolerance() {
        let e = flat();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        for off in [0.0, TAU, -TAU, 1.0e3 * TAU] {
            for foot in [0.0, TAU, -TAU] {
                let run = |was: [f64; 2], t: [f64; 2]| {
                    let was = Extent1d::new(was[0] + off, was[1] + off).unwrap();
                    let [a, b] = grown_range(&e, &was, t.map(|t| t + foot), TAU, 1e-5).unwrap();
                    let full = whole_turn(&e, a, b, TAU, 1e-5).unwrap();
                    ([a - off, b - off], full)
                };
                let what = format!("{off} {foot}");
                let (r, full) = run([0.0, 1.0], [8.0e-4, 1.1]);
                assert!(
                    near(r[0], 8.0e-4 - TAU) && near(r[1], 1.1) && full,
                    "{what}: {r:?}"
                );
                let (r, full) = run([0.0, 1.0], [4.0e-4, 1.1]);
                assert!(
                    near(r[0], 4.0e-4) && near(r[1], 1.1) && !full,
                    "{what}: {r:?}"
                );
                let (r, full) = run([-1.0, 0.0], [-1.1, -8.0e-4]);
                assert!(
                    near(r[0], -1.1) && near(r[1], TAU - 8.0e-4) && full,
                    "{what}: {r:?}"
                );
                let (r, full) = run([-1.0, 0.0], [-1.1, -4.0e-4]);
                assert!(
                    near(r[0], -1.1) && near(r[1], -4.0e-4) && !full,
                    "{what}: {r:?}"
                );
                // grown at both ends, and at neither
                let (r, full) = run([0.0, 1.0], [-0.3, 1.1]);
                assert!(
                    near(r[0], -0.3) && near(r[1], 1.1) && !full,
                    "{what}: {r:?}"
                );
                let (r, full) = run([0.0, 1.0], [0.0, 1.0]);
                assert!(near(r[0], 0.0) && near(r[1], 1.0) && !full, "{what}: {r:?}");
            }
        }
    }

    /// Mated, the same ellipse is trimmed anywhere inside its old range, and a foot past an end
    /// is taken only by the arc it adds: 4e-4 past the tip, not 8e-4. Both ends, by mirror.
    #[test]
    fn a_trim_past_an_old_end_is_held_to_the_length_it_adds() {
        let e = flat();
        for off in [0.0, TAU, -TAU, 1.0e3 * TAU] {
            for foot in [0.0, TAU, -TAU] {
                let run = |was: [f64; 2], t: [f64; 2]| {
                    let was = Extent1d::new(was[0] + off, was[1] + off).unwrap();
                    let on = trimmed(&e, &was, t.map(|t| t + foot), TAU, 1e-5).unwrap();
                    on.map(|r| [r.min() - off, r.max() - off])
                };
                let what = format!("{off} {foot}");
                for (was, t) in [
                    ([0.0, 1.0], [8.0e-4, 0.9]),
                    ([0.0, 1.0], [0.4, 0.5]),
                    ([0.0, 1.0], [-4.0e-4, 0.9]),
                    ([-1.0, 0.0], [-0.9, -8.0e-4]),
                    ([-1.0, 0.0], [-0.9, 4.0e-4]),
                ] {
                    let r = run(was, t).unwrap();
                    let off = (r[0] - t[0]).abs().max((r[1] - t[1]).abs());
                    assert!(off < 1e-9, "{what}: {t:?} {r:?}");
                }
                for (was, t) in [
                    ([0.0, 1.0], [-8.0e-4, 0.9]),
                    ([-1.0, 0.0], [-0.9, 8.0e-4]),
                    ([0.0, 1.0], [0.9, 0.4]),
                    ([0.0, 1.0], [0.4, 1.1]),
                ] {
                    assert_eq!(run(was, t), None, "{what}: {t:?}");
                }
            }
        }
    }
}
