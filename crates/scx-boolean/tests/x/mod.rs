// Written for solidcorex. Apache-2.0.
//! Checks shared by this crate's tests: what Brett's 12-12 ruling (PF3173, "sub-resolution
//! geometry is gone") asks of a result that left geometry thinner than the resolution out.

use scx_brep::op::{Done, WarningKind};

/// How many warnings of `d` name a feature removed ([`WarningKind::FeatureRemoved`]).
pub(crate) fn removed_named<I>(d: &Done<I>) -> usize {
    d.report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count()
}

/// The sum of the removal records' volume bounds on `d`'s body (the ruling's (d)).
pub(crate) fn removed_bound<I>(d: &Done<I>) -> f64 {
    d.body.removed().iter().map(|r| r.bound).sum()
}

/// `d` is the empty result (no faces, no solid region, as a disjoint intersection; there is
/// no body to hold to the contract), named by a removal warning and recorded with a bound no
/// less than `exact`, the closed form of what was removed.
pub(crate) fn gone<I>(d: &Done<I>, exact: f64, what: &str) {
    assert_eq!(d.body.faces().count(), 0, "{what}: faces");
    assert!(d.body.regions().all(|r| !r.is_solid()), "{what}: a solid");
    removal_recorded(d, exact, what);
}

/// `d` names a removal and records a bound no less than `exact`, the closed form of what it
/// left out.
pub(crate) fn removal_recorded<I>(d: &Done<I>, exact: f64, what: &str) {
    assert!(removed_named(d) > 0, "{what}: {:?}", d.report.warnings);
    let bound = removed_bound(d);
    assert!(bound >= exact, "{what}: bound {bound} < {exact}");
}

/// `d` says it touches itself at one point ([`WarningKind::Pinched`], `PF8581`) and nothing else.
pub(crate) fn touch_named_alone<I>(d: &Done<I>, what: &str) {
    let list = &d.report.warnings;
    assert!(
        matches!(
            list[..],
            [scx_brep::op::Warning {
                kind: WarningKind::Pinched { .. },
                ..
            }]
        ),
        "{what}: {list:?}"
    );
}
