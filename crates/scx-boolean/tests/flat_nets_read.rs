// Written for solidcorex. Apache-2.0.
//! Reading the flat nets of a body as planes, and putting them back (issue #1252): as every operation, for a
//! body of the document's resolution alone.
#![allow(clippy::unwrap_used)]

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanRefusal, with_analytics, with_flat_nets, with_nets};
use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_testkit::bodies::made::block;

/// A body of another resolution is refused by name, whatever is asked of it: every face on a net, every face on
/// a plane, or no face at all. With its own document each is read and put back.
#[test]
fn a_body_of_another_resolution_is_refused_whatever_is_asked() {
    let own = Document::default();
    let other = Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap());
    let planes = block(&Frame::WORLD, [Length::from_mm(4.0); 3], &own).unwrap();
    let nets = scx_bodyq::nurbs_twin(&planes.body, &[]).unwrap().body;
    let (proofs, stop) = (Proofs::Sample, Stop::new());
    let refused = |r: Result<_, BooleanError>| {
        matches!(
            r,
            Err(BooleanError::Refused(BooleanRefusal::OtherDocument { .. }))
        )
    };
    for body in [&nets, &planes.body] {
        let every: BTreeSet<_> = body.faces().map(scx_brep::Face::id).collect();
        let on: Vec<_> = nets
            .faces()
            .map(|f| (f.id(), f.surface().clone()))
            .collect();
        for (faces, back) in [(every, on), (BTreeSet::new(), Vec::new())] {
            let budget = &mut Budget::unlimited();
            assert!(refused(with_analytics(body, &other, proofs, budget, &stop)));
            assert!(refused(with_flat_nets(
                body, &faces, &other, proofs, budget, &stop
            )));
            assert!(refused(with_nets(
                body,
                back.clone(),
                &other,
                proofs,
                budget,
                &stop
            )));
            with_flat_nets(body, &faces, &own, proofs, budget, &stop).unwrap();
            with_nets(body, back, &own, proofs, budget, &stop).unwrap();
        }
    }
}
