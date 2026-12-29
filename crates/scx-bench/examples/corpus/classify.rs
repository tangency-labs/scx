// Written for solidcorex. Apache-2.0.
//! The categories of research 74 §7.3. Each file lands in exactly one, so the totals add up
//! and nothing can be relabelled: a body's outcome is read from the typed error that ended it,
//! never from a message, and a file takes the worst outcome of its bodies.

use scx_num::error::ErrorKind;
use scx_step::{BuildError, SkipReason, StepError, Waits};

/// Where a file lands, from best to worst (the order is the severity a file takes its
/// category by).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Category {
    /// `read` returned every body; each finished.
    Imported,
    /// As [`Category::Imported`], with one or more recorded raises.
    ImportedWithRaises,
    /// A body was skipped for a kind on 04's finite pending list ([`Waits`]), and nothing
    /// else failed.
    SkippedPending,
    /// A body was skipped because a gap bound stayed undecided at its budget share.
    SkippedUndecided,
    /// A typed `Refused`, naming its cause.
    Refused,
    /// Anything else: a defect, a panic, a kind not on the pending list, `finish` refusing
    /// after the raises, a timeout.
    Failed,
}

impl Category {
    /// The name written in the TSV.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Imported => "imported",
            Self::ImportedWithRaises => "imported_with_raises",
            Self::SkippedPending => "skipped_pending",
            Self::SkippedUndecided => "skipped_undecided",
            Self::Refused => "refused",
            Self::Failed => "failed",
        }
    }

    /// Every category, in report order.
    pub const ALL: [Self; 6] = [
        Self::Imported,
        Self::ImportedWithRaises,
        Self::SkippedPending,
        Self::SkippedUndecided,
        Self::Refused,
        Self::Failed,
    ];

    /// Whether the file's bodies were all imported.
    pub const fn imported(self) -> bool {
        matches!(self, Self::Imported | Self::ImportedWithRaises)
    }
}

/// One body's (or the file's) outcome and the stable name of its cause.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Outcome {
    /// Where it lands.
    pub category: Category,
    /// The stable name of the cause; empty for an import.
    pub cause: String,
}

impl Outcome {
    fn new(category: Category, cause: &str) -> Self {
        Self {
            category,
            cause: cause.to_owned(),
        }
    }

    /// The outcome of an imported body.
    pub fn imported(raises: usize) -> Self {
        let category = if raises == 0 {
            Category::Imported
        } else {
            Category::ImportedWithRaises
        };
        Self::new(category, "")
    }

    /// A timeout (the stop flag the runner set after its wall limit).
    pub fn timeout() -> Self {
        Self::new(Category::Failed, "timeout")
    }

    /// A panic.
    pub fn panic() -> Self {
        Self::new(Category::Failed, "panic")
    }

    /// A file that lists no body at all (the importer's `NoBodies` warning).
    pub fn no_bodies() -> Self {
        Self::new(Category::Refused, "step_no_bodies")
    }
}

/// A typed error by its kind alone: a refusal is `Refused`, anything else is `Failed`.
fn by_kind(kind: ErrorKind, name: &str) -> Outcome {
    match kind {
        ErrorKind::Refused => Outcome::new(Category::Refused, name),
        _ => Outcome::new(Category::Failed, name),
    }
}

/// The outcome of a file the read refused (or the Part 21 parse refused).
pub fn of_read_error(e: &StepError) -> Outcome {
    by_kind(e.kind(), e.name())
}

/// The outcome of a file that does not parse.
pub fn of_parse_error(e: &scx_p21::P21Error) -> Outcome {
    by_kind(e.kind(), e.name())
}

/// The outcome of a body the read skipped. A faceted brep is a kind this importer does not
/// read (tessellated models are not B-rep: on the pending list); a body whose entities are not
/// what its kind needs is the file's fault, by its error's kind.
pub fn of_skip(why: &SkipReason) -> Outcome {
    match why {
        SkipReason::BodyKind(_) => Outcome::new(Category::SkippedPending, "step_body_kind"),
        SkipReason::Malformed(e) => by_kind(e.kind(), e.name()),
        _ => Outcome::new(Category::Failed, "step_skip_unknown"),
    }
}

/// The outcome of a body the build did not make.
///
/// A pending kind is skipped, except the two catch-alls ([`Waits::OtherCurve`],
/// [`Waits::OtherSurface`]): a kind not named on the list is a failure to be named. A gap that
/// stayed undecided is skipped as undecided. `finish` refusing, a failed check or integral,
/// and every other kind but a refusal are failures.
pub fn of_build_error(e: &BuildError) -> Outcome {
    match e {
        BuildError::Pending { waits, .. } => match waits {
            Waits::OtherCurve | Waits::OtherSurface => Outcome::new(Category::Failed, waits.name()),
            _ => Outcome::new(Category::SkippedPending, waits.name()),
        },
        BuildError::Undecided { .. } => Outcome::new(Category::SkippedUndecided, e.name()),
        BuildError::Unfinished { .. }
        | BuildError::Check(_)
        | BuildError::Mass { .. }
        | BuildError::TableFull(_) => Outcome::new(Category::Failed, e.name()),
        _ => by_kind(e.kind(), e.name()),
    }
}

/// The file's outcome: its worst body (a cause is the first of that severity), or
/// [`Outcome::no_bodies`] when it has none.
pub fn worst(bodies: &[Outcome]) -> Outcome {
    let mut best: Option<&Outcome> = None;
    for o in bodies {
        if best.is_none_or(|b| o.category > b.category) {
            best = Some(o);
        }
    }
    best.cloned().unwrap_or_else(Outcome::no_bodies)
}

/// Whether the findings of an import check pass: none, and nothing undecided but a pair of
/// faces the intersector refused (`NeedsSsi`, a finite named list).
pub fn check_passes(f: &scx_check::Findings) -> bool {
    f.list.is_empty()
        && f.undecided
            .iter()
            .all(|u| matches!(u, scx_check::Undecided::SsiRefused { .. }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_check::Bracket;

    fn o(c: Category) -> Outcome {
        Outcome::new(c, "x")
    }

    #[test]
    fn a_file_takes_its_worst_body_and_totals_add_up() {
        let all = [
            Category::Imported,
            Category::ImportedWithRaises,
            Category::SkippedPending,
            Category::SkippedUndecided,
            Category::Refused,
            Category::Failed,
        ];
        // Every pair lands in the worse one, in either order.
        for a in all {
            for b in all {
                let w = worst(&[o(a), o(b)]);
                assert_eq!(w.category, a.max(b));
                assert_eq!(worst(&[o(b), o(a)]).category, a.max(b));
            }
        }
        assert_eq!(Category::ALL.len(), 6);
        assert_eq!(worst(&[]), Outcome::no_bodies());
    }

    #[test]
    fn imports_split_on_raises() {
        assert_eq!(Outcome::imported(0).category, Category::Imported);
        assert_eq!(Outcome::imported(3).category, Category::ImportedWithRaises);
        assert!(Category::ImportedWithRaises.imported());
        assert!(!Category::SkippedPending.imported());
    }

    #[test]
    fn pending_kinds_are_skipped_but_the_catch_alls_fail() {
        let pending = |waits| BuildError::Pending { entity: 1, waits };
        let b = of_build_error(&pending(Waits::BSplineSurface));
        assert_eq!(b.category, Category::SkippedPending);
        assert_eq!(b.cause, "step_waits_bspline_surface");
        for w in [Waits::OtherCurve, Waits::OtherSurface] {
            assert_eq!(of_build_error(&pending(w)).category, Category::Failed);
        }
    }

    #[test]
    fn undecided_is_skipped_and_a_refusal_names_its_cause() {
        let u = BuildError::Undecided {
            entity: 4,
            gap: scx_step::GapKind::EdgeToFace,
            reached: Bracket::new(0.0, 1.0).unwrap(),
            why: scx_surface::Short::Exhausted(scx_num::budget::Exhausted { limit: 1 }),
        };
        assert_eq!(of_build_error(&u).category, Category::SkippedUndecided);
        // A typed refusal names its cause.
        let d = BuildError::Degenerate { edge: 9 };
        let r = of_build_error(&d);
        assert_eq!(
            (r.category, r.cause.as_str()),
            (Category::Refused, "step_degenerate_edge")
        );
    }

    #[test]
    fn a_read_refusal_is_refused() {
        let e = StepError::BadAssumedUnits;
        assert_eq!(of_read_error(&e).category, Category::Refused);
    }
}
