// Written for solidcorex. Apache-2.0.
//! Listed faces that do not read, wrapped many times: what is walked and held for them grows with
//! the wrappers and not with what they wrap (row PF12200).

use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_p21::error::{EntityCause, Refusal};
use scx_p21::product::BodyKind;

use super::*;
use crate::ClosedModels;
use crate::skeleton::{self, NAME_HELD, REFS_AT_ONCE};

/// Parts of the long face's list of bounds.
const PARTS: usize = 8;

/// A solid whose shell lists `n` oriented faces of `#5`, which is `inner`.
fn wrapped(n: usize, inner: &str) -> Exchange {
    let mut text = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n#5={inner};"
    );
    let mut list = String::new();
    for k in 0..n {
        write!(text, "#{}=ORIENTED_FACE('',*,#5,.T.);", 100 + k).unwrap();
        write!(list, "{}#{}", if k == 0 { "" } else { "," }, 100 + k).unwrap();
    }
    write!(
        text,
        "#1=MANIFOLD_SOLID_BREP('',#2);#2=CLOSED_SHELL('',({list}));\nENDSEC;\nEND-ISO-10303-21;\n"
    )
    .unwrap();
    scx_p21::parse(&text).unwrap().exchange
}

/// A face of as many bounds as fill [`PARTS`], without a sense.
fn long() -> String {
    let bounds = vec!["#9"; PARTS * REFS_AT_ONCE].join(",");
    format!("ADVANCED_FACE('',({bounds}),#8,$)")
}

/// The faces planned for [`wrapped`], and how often the read was asked to go on, up to `most`.
fn planned(ex: &Exchange, most: usize) -> (core::result::Result<Vec<FacePlan>, P21Error>, usize) {
    let mut asked = 0;
    let read = skeleton::body_sparing(ex, 1, BodyKind::ManifoldSolidBrep, &mut || {
        asked += 1;
        if asked > most {
            return Err(P21Error::Cancelled);
        }
        Ok(())
    });
    let faces = read.map(|shells| shells.into_iter().flat_map(|s| s.faces).collect());
    (faces, asked)
}

/// The faces of [`wrapped`] called bad alone on a grant of `limit`, stopped before face `stop_at`,
/// and what was charged.
fn told(ex: &Exchange, limit: u64, stop_at: Option<u64>) -> (Option<Vec<Unbuilt>>, u64) {
    let planned = skeleton::body(ex, 1, BodyKind::ManifoldSolidBrep, ClosedModels::default());
    let faces = planned.unwrap().1.remove(0).faces;
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (mut work, mut faults) = (Budget::new(limit), Faults::default());
    let plans = faces.iter().map(|f| (f.entity, f));
    let bad = each_alone(plans, &mut cx, &mut work, |plan, cx, work| {
        assert!(!plan.reads);
        if Some(plan.entity) == stop_at {
            stop.set();
        }
        readable(ex, plan, &mut faults, work, cx.stop)
    });
    (bad, work.used())
}

/// What is at fault for the face `u`.
fn at_fault(u: &Unbuilt) -> &P21Error {
    match &u.why {
        BuildError::Malformed(e) => e.innermost(),
        why => panic!("{why:?}"),
    }
}

#[test]
fn a_face_wrapped_many_times_is_walked_once() {
    let [once, twice] = [100, 200].map(|n| {
        let ex = wrapped(n, &long());
        let (faces, asked) = planned(&ex, usize::MAX);
        let faces = faces.unwrap();
        assert_eq!(faces.len(), n);
        assert!(faces.iter().all(|f| !f.reads));
        // The shell's list, each face, and the bounds once.
        assert_eq!(asked, 1 + n + PARTS);
        // A read that is stopped anywhere ends so, and calls no face bad.
        for most in [0, 1, 2, PARTS, PARTS + 3, asked - 1] {
            assert_eq!(
                planned(&ex, most).0.unwrap_err().kind(),
                ErrorKind::Cancelled
            );
        }

        let (bad, charged) = told(&ex, u64::MAX, None);
        let bad = bad.unwrap();
        assert!(
            bad.iter()
                .map(|u| u.entity)
                .eq((0..n as u64).map(|k| 100 + k))
        );
        assert!(bad.iter().all(|u| at_fault(u).to_string().contains("#5")));
        charged
    });
    assert_eq!((once, twice), (100 + PARTS as u64, 200 + PARTS as u64));
}

#[test]
fn faces_not_judged_for_a_stop_or_a_spent_grant_are_not_called_bad() {
    let ex = wrapped(100, &long());
    // Spent in the first face's bounds: the charge that is one too many counts.
    for limit in [1, PARTS as u64] {
        assert_eq!(told(&ex, limit, None), (None, limit + 1));
    }
    // Spent to the unit by a later face: the next is not begun.
    assert_eq!(told(&ex, 50, None), (None, 50));
    // Stopped before the first face is read, and before a later one.
    assert_eq!(told(&ex, u64::MAX, Some(100)), (None, 0));
    assert_eq!(told(&ex, u64::MAX, Some(110)), (None, 10 + PARTS as u64));
}

#[test]
fn a_long_name_is_not_held_for_each_wrapper() {
    let held = |n: usize, letters: usize| {
        let ex = wrapped(n, &format!("{}('')", "A".repeat(letters)));
        let bad = told(&ex, u64::MAX, None).0.unwrap();
        assert_eq!(bad.len(), n);
        let names = bad.iter().map(|u| {
            let P21Error::Refused(Refusal::Entity {
                id: 5,
                cause: EntityCause::WrongType { found, .. },
            }) = at_fault(u)
            else {
                panic!("{:?}", u.why)
            };
            assert!(found.starts_with("AAAAAAAA"));
            found.len()
        });
        names.sum::<usize>()
    };
    // A name of the standard's lengths is told whole.
    assert_eq!(held(100, NAME_HELD), 100 * NAME_HELD);
    let long = held(100, 4_096);
    assert!(long <= 100 * NAME_HELD, "{long}");
    assert_eq!(held(200, 4_096), 2 * long);
    assert_eq!(held(100, 40_960), long);
}
