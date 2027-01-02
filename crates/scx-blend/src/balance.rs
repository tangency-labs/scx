// Written for solidcorex. Apache-2.0.
//! How the work of an operation run inside a blend (a sweep, a Boolean, a split) stands to the budget its
//! caller charges its own steps to.
//!
//! A sweep notes its work in the scratch ([`scx_brep::op::Scratch::charged`]), a Boolean and a split state
//! theirs in the report, and where they fail note it as in no report. A route that cuts several regions one
//! after another has all of it on one budget ([`on_balance`]): each operation starts on what is left, and
//! what it spent is charged to the budget and noted in the scratch once, finished or not.

use scx_boolean::NoItems;
use scx_brep::op::{Cx, Done};
use scx_num::budget::{Budget, Exhausted};

use crate::{Blended, InsertError};

/// `f` run on what `budget` has left, what it spent charged to it once: what the scratch notes inside, and
/// what only its report, `work`, carries.
///
/// # Errors
///
/// A spent budget.
pub(crate) fn on_balance<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> T,
    work: impl FnOnce(&T) -> u64,
) -> Result<T, Exhausted> {
    let (before, since) = (cx.scratch.charged(), cx.scratch.unreported());
    let made = cx.metered(budget, f);
    let inside = cx.scratch.charged().saturating_sub(before);
    let lost = cx.scratch.take_unreported(since);
    let rest = work(&made).saturating_sub(inside).saturating_add(lost);
    cx.scratch.note_charged(rest);
    budget.record_counted(rest);
    // a stop is `made`'s own answer, or the next step's, and goes before a budget it ran out beside
    if !cx.stop.is_set() {
        budget.charge(0)?;
    }
    Ok(made)
}

/// The operation `f` inside a blend, a Boolean, a split or a sweep, on what `budget` has left: what it did
/// is charged to `budget` and noted in the scratch once, built or not ([`on_balance`]). The one way a step
/// of a blend runs an operation whose report it does not hand on.
///
/// # Errors
///
/// `f`'s, or a spent budget.
pub(crate) fn nested<E: From<Exhausted>>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<Done<NoItems>, E>,
) -> Result<Done<NoItems>, E> {
    on_balance(budget, cx, f, |r| r.as_ref().map_or(0, |d| d.report.work))?
}

/// [`nested`] of an operation whose answer is a blend.
///
/// # Errors
///
/// `f`'s, or a spent budget.
pub(crate) fn nested_blend(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    on_balance(budget, cx, f, |r| {
        r.as_ref().map_or(0, |b| b.done.report.work)
    })?
}

/// [`nested`] of a sweep, which notes its work in the scratch itself.
///
/// # Errors
///
/// `f`'s, or a spent budget.
pub(crate) fn swept<T, E: From<Exhausted>>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
) -> Result<T, E> {
    on_balance(budget, cx, f, |_| 0)?
}

/// `f`, a route of several operations, on one budget, the context's: its report has all that was
/// spent on the way, whatever `f` stated there, and so has the scratch, built or not.
///
/// # Errors
///
/// `f`'s.
pub(crate) fn route(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    route_told(cx, f, |made| Some(made))
}

/// [`route`] of one that may have nothing to do (`None`), its look paid for all the same.
///
/// # Errors
///
/// `f`'s.
pub(crate) fn route_tried(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<Option<Blended>, InsertError>,
) -> Result<Option<Blended>, InsertError> {
    route_told(cx, f, Option::as_mut)
}

fn route_told<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<T, InsertError>,
    blend: impl FnOnce(&mut T) -> Option<&mut Blended>,
) -> Result<T, InsertError> {
    let mut budget = cx.budget();
    let since = cx.scratch.charged();
    let mut made = f(&mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    if let Some(made) = made.as_mut().ok().and_then(blend) {
        made.done.report.work = cx.scratch.charged().saturating_sub(since);
    }
    made
}

/// `f`, a reading that charges its steps to `budget` and notes them in the scratch itself: `budget` keeps
/// them apart, so that whoever tells its work ([`Budget::uncounted`]) does not tell them again.
pub(crate) fn told<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> T,
) -> T {
    let (told, paid) = (budget.counted(), budget.charged());
    let before = cx.scratch.charged();
    let made = f(budget, cx);
    // no more than was paid here: what the scratch has beyond that is no step of `budget`
    let noted = cx.scratch.charged().saturating_sub(before);
    let own = budget.charged().saturating_sub(paid);
    budget.set_counted(told.saturating_add(noted.min(own)));
    made
}

/// `f`, a reading that charges its steps to `budget` and notes nothing itself, with what it spent noted in
/// the scratch, finished or not.
pub(crate) fn noted<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> T,
) -> T {
    let before = budget.uncounted();
    let read = f(budget, cx);
    let steps = budget.uncounted().saturating_sub(before);
    cx.scratch.note_charged(steps);
    budget.set_counted(budget.counted().saturating_add(steps));
    read
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_boolean::{BooleanError, BooleanRefusal, SplitRefusal, Tool, split};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};
    use scx_testkit::bodies::made::block;

    /// What the caller's budget had spent before.
    const BEFORE: u64 = 7;

    /// A 10 mm cube split by `by` on `grant` units left of a budget: what came of it, and what it spent.
    /// The scratch notes the same, and holds nothing back as in no report.
    fn halved(by: &Surface, grant: u64) -> (Result<(), BooleanError>, u64) {
        let doc = Document::default();
        let cube = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(BEFORE.saturating_add(grant));
        budget.charge(BEFORE).unwrap();
        let made = on_balance(
            &mut budget,
            &mut cx,
            |cx| split(&cube, &Tool::Surface(by), cx),
            |r| r.as_ref().map_or(0, |s| s.done.report.work),
        );
        let made = match made {
            Ok(made) => made.map(|_| ()),
            Err(Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        };
        let spent = budget.used() - BEFORE;
        assert_eq!(scratch.charged(), spent, "{grant}");
        assert_eq!(scratch.unreported(), 0, "{grant}");
        (made, spent)
    }

    fn at_five() -> Frame {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        Frame::new(Point3::new(0.0, 0.0, 5.0), z, x).unwrap()
    }

    /// A reading that notes its own steps is told once, and a step of nobody's budget that it notes beside
    /// them takes nothing off what is still to be told.
    #[test]
    fn what_a_reading_noted_itself_is_not_told_again() {
        let doc = Document::default();
        let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(100);
        budget.charge(3).unwrap();
        for beside in [0, 50] {
            let (before, scratch) = (budget.charged(), cx.scratch.charged());
            told(&mut budget, &mut cx, |budget, cx| {
                budget.charge(7).unwrap();
                cx.scratch.note_charged(7 + beside);
            });
            assert_eq!(budget.charged(), before + 7);
            assert_eq!(cx.scratch.charged(), scratch + 7 + beside);
            assert_eq!(budget.uncounted(), 3, "{beside}");
        }
        // one that notes nothing itself is noted, and an operation's own share stays apart
        noted(&mut budget, &mut cx, |budget, cx| {
            budget.charge(4).unwrap();
            cx.metered(budget, |cx| cx.scratch.note_charged(5));
        });
        assert_eq!((budget.charged(), budget.uncounted()), (26, 3));
        assert_eq!(cx.scratch.charged(), 7 + 57 + 9);
    }

    /// A stop in a step that also spent more than was left comes out as the stop.
    #[test]
    fn a_stop_goes_before_a_budget_spent_beside_it() {
        let doc = Document::default();
        for stops in [false, true] {
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut budget = Budget::new(5);
            let made: Result<(), InsertError> = swept(&mut budget, &mut cx, |cx| {
                cx.scratch.note_charged(6);
                if stops {
                    cx.stop.set();
                }
                cx.stop.check()?;
                Ok(())
            });
            if stops {
                assert!(matches!(made, Err(InsertError::Stopped)));
            } else {
                assert!(matches!(made, Err(InsertError::Exhausted(_))));
            }
            assert_eq!((budget.charged(), budget.uncounted()), (6, 0));
        }
    }

    /// A split that runs out has spent what it was given, and the caller's budget says so.
    #[test]
    fn a_split_that_runs_out_is_paid_for() {
        let by = Surface::Plane(Plane::new(at_five()));
        let (made, all) = halved(&by, u64::MAX - BEFORE);
        made.unwrap();
        assert!(all > 1);
        assert_eq!(halved(&by, all), (Ok(()), all));
        for grant in [1, all / 2, all - 1] {
            let (made, spent) = halved(&by, grant);
            assert!(
                matches!(made, Err(BooleanError::Exhausted { .. })),
                "{grant}"
            );
            assert!(spent > grant, "{spent} of {grant}");
        }
    }

    /// So has one refused at its end, when the sheet it met the body with does not part it, or short of
    /// that.
    #[test]
    fn a_split_by_a_sheet_that_fails_is_paid_for() {
        let across = |hi: f64| {
            let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |x: f64, y: f64| [x, y, 5.0];
            let points = vec![at(-1.0, -1.0), at(-1.0, 11.0), at(hi, -1.0), at(hi, 11.0)];
            let net = Net::new(2, 2, points).unwrap();
            let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
            Surface::Nurbs(Arc::new(net))
        };
        let (made, all) = halved(&across(11.0), u64::MAX - BEFORE);
        made.unwrap();
        assert_eq!(halved(&across(11.0), all), (Ok(()), all));
        let (made, spent) = halved(&across(11.0), all - 1);
        assert!(matches!(made, Err(BooleanError::Exhausted { .. })));
        assert!(spent >= all, "{spent} of {all}");
        // the sheet ends inside the cube
        let (made, spent) = halved(&across(5.0), u64::MAX - BEFORE);
        assert!(matches!(
            made,
            Err(BooleanError::Refused(BooleanRefusal::Split(
                SplitRefusal::DoesNotDivide
            )))
        ));
        assert!(spent > 1);
    }
}
