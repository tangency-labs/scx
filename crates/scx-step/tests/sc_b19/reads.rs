// Written for solidcorex. Apache-2.0.
//! Reads that are stopped, healed or read finer than the file states: the hair-step box (a
//! cube whose top steps by 3e-4 mm in a file stating 1e-3 mm), a plate finer than its file, and
//! two cylinders a micrometre apart.

use super::*;
use scx_brep::Document;
use scx_num::budget::Stop;
use scx_p21::Exchange;
use scx_repair::{OnItemFailure, heal};
use scx_step::{BuildError, Note, import};

fn exchange(text: &str) -> Exchange {
    scx_p21::parse(text).unwrap().exchange
}

/// `ex` built under a stop that is `stopped` or not.
fn built_under(ex: &Exchange, opts: &ReadOptions, stopped: bool) -> Import {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    if stopped {
        stop.set();
    }
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(ex, &(*opts).assuming_units(Units::default()), &mut cx).unwrap()
}

/// SolidCraft `a_stopped_heal_changes_nothing` (#17689): a heal is stopped by the token over the
/// import's work, and a stopped heal changes nothing: a heal run under a stop is cancelled and the
/// part stays as read, and the import's healing, stopped, builds no body and says it was
/// stopped, never a part refused. (The hair step the file writes passes scx's import check at
/// the file's tolerance, so there is nothing for an unstopped heal to mend, and a healing read
/// leaves it as read with no note: SolidCraft's version of this part fails SMLib's check and
/// loses its riser to the heal.)
#[test]
fn a_stopped_heal_changes_nothing() {
    let ex = exchange(&hair_step_file(3e-4, 1e-3));
    let plain = built_under(&ex, &ReadOptions::default(), false);
    let hair = the_body(&plain, SolidOrSheet::Solid, "hair step");
    assert_eq!(hair.body.faces().count(), 8);
    let before = (
        hair.body.faces().count(),
        hair.body.edges().count(),
        vol(&hair.body),
    );
    // A heal under a stop is cancelled, and the part stays as it was.
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::default();
    let healed = heal(
        &hair.body,
        OnItemFailure::Skip,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    );
    assert!(
        healed.is_err(),
        "{:?}",
        healed.map(|d| d.changes.is_empty())
    );
    assert_eq!(
        before,
        (
            hair.body.faces().count(),
            hair.body.edges().count(),
            vol(&hair.body)
        )
    );
    // The import's heal, stopped, builds nothing and says so: not a part refused.
    let stopped = built_under(&ex, &ReadOptions::default().healing(), true);
    assert!(stopped.built.is_empty(), "{:?}", stopped.built.len());
    assert!(
        stopped
            .unbuilt
            .iter()
            .all(|u| matches!(u.why, BuildError::Cancelled)),
        "{:?}",
        stopped.unbuilt
    );
    // Not stopped, a part whose check passes is left as it is, with no note.
    let kept = built_under(&ex, &ReadOptions::default().healing(), false);
    let b = the_body(&kept, SolidOrSheet::Solid, "healing read");
    assert_eq!(b.body.faces().count(), 8);
    assert!(
        !b.notes.iter().any(|n| matches!(n, Note::Healed { .. })),
        "{:?}",
        b.notes
    );
}

/// SolidCraft `a_stopped_import_stops_in_the_check` (#17689 review): the check at import runs on
/// a copy it owns, so the token over the import's work stops it, and the import says it was
/// stopped (the import then fails as cancelled): every body of a stopped import is unbuilt as
/// cancelled, none refused; unstopped, the same file builds.
#[test]
fn a_stopped_import_stops_in_the_check() {
    let ex = exchange(&hair_step_file(3e-4, 1e-3));
    let stopped = built_under(&ex, &ReadOptions::default(), true);
    assert!(stopped.built.is_empty());
    assert_eq!(stopped.unbuilt.len(), 1, "{:?}", stopped.unbuilt);
    assert!(
        matches!(stopped.unbuilt[0].why, BuildError::Cancelled),
        "{:?}",
        stopped.unbuilt
    );
    let found = built_under(&ex, &ReadOptions::default(), false);
    assert_eq!(found.built.len(), 1);
}

/// SolidCraft `a_stopped_heal_at_a_stretched_placement_stops_the_import` (#17689): a stop met in
/// the import's checks is the import's stop at every placement. scx builds a body once and the
/// product tree places it (a torus stretched along its axis is a placement, not a second
/// build), so the stop is the same: a torus ring and the hair step both end stopped, with
/// nothing healed, never as a part refused.
#[test]
fn a_stopped_heal_at_a_stretched_placement_stops_the_import() {
    let ring = torus_part(None, (0.0, 2.0 * std::f64::consts::PI));
    for text in [ring, hair_step_file(3e-4, 1e-3)] {
        let ex = exchange(&text);
        let stopped = built_under(&ex, &ReadOptions::default().healing(), true);
        assert!(stopped.built.is_empty(), "{:?}", stopped.built.len());
        assert!(!stopped.unbuilt.is_empty());
        assert!(
            stopped
                .unbuilt
                .iter()
                .all(|u| matches!(u.why, BuildError::Cancelled)),
            "{:?}",
            stopped.unbuilt
        );
    }
}
