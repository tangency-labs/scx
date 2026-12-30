// Written for solidcorex. Apache-2.0.
//! Reuse across edits without trusting the operation's change list.

use scx_brep::{Brep, EdgeId, FaceId, op::Cx};
use scx_num::budget::{Budget, Stop};
use scx_surface::Surface;

use crate::{CheckError, Findings, Scope, check};

/// Full checks for successive previews, independent of how each body was built.
///
/// Keep one of these for a drag. Pass each result (even one built from the original
/// rather than the previous preview) to [`Self::inspect`]. Only a proved result
/// replaces the reference. Drop it to release the last body's shared records.
///
/// This is an opt-in time/space tradeoff. It compares records and keeps per-edge
/// work counts. It helps when many expensive edges stand still. All face pairs,
/// including pairs of unchanged faces, are still checked in the ordinary way.
#[derive(Debug, Default)]
pub struct PreviewChecks {
    last: Option<(Brep, Work)>,
}

impl PreviewChecks {
    /// Like [`check`] with [`Scope::Full`], including the work charged.
    /// A finite budget or a non-proving context uses the ordinary check
    /// without reading or updating the preview history.
    ///
    /// # Errors
    ///
    /// As [`check`]. Cancellation also stops the comparison of the two bodies.
    pub fn inspect(&mut self, body: &Brep, cx: &mut Cx<'_>) -> Result<Findings, CheckError> {
        if !cx.proves() || cx.settings.budget().limit() != u64::MAX {
            return check(body, cx, Scope::Full);
        }
        cx.stop.check().map_err(|_| CheckError::Cancelled)?;
        let mut pass = Pass::new(body, self.last.as_ref(), cx.stop)?;
        let result = crate::findings::preview(body, cx, &mut pass)?;
        if result.is_proved() && !result.ran_short() {
            self.last = Some((body.clone(), pass.next));
        }
        Ok(result)
    }
}

/// A successful full check has no diagnostics to replay at these three sites.
/// Keep the original sub-budget too: a different share can change a search.
#[derive(Debug, Default)]
struct Work {
    gaps: Vec<(EdgeId, Budget)>,
    order: Vec<(EdgeId, Budget)>,
    nesting: Vec<(FaceId, u64)>,
}

#[derive(Default)]
pub(crate) struct Pass<'a> {
    old: Option<&'a Work>,
    edges: Vec<EdgeId>,
    faces: Vec<FaceId>,
    next: Work,
}

impl<'a> Pass<'a> {
    fn new(body: &Brep, last: Option<&'a (Brep, Work)>, stop: &Stop) -> Result<Self, CheckError> {
        let Some((base, old)) = last else {
            return Ok(Self::default());
        };
        let poll = |_| stop.check().map_err(|_| CheckError::Cancelled);
        let Some(since) = body.changed_since_by(base, poll)? else {
            return Ok(Self::default());
        };
        // Includes changed end points, fins, ordered uses, bounds and support
        // surfaces. In particular leaving the edge curve alone is not enough.
        let mut edges = body.edges_since(base, &since);
        let mut faces = since.faces;
        // A reconstructed spline may have the same net but carry different
        // construction evidence. Require the actual same spline for a hit.
        for f in body.faces() {
            poll(1)?;
            if let Surface::Nurbs(n) = f.surface()
                && !base.face(f.id()).is_some_and(|was| {
                    matches!(was.surface(), Surface::Nurbs(m) if std::sync::Arc::ptr_eq(n, m))
                })
            {
                faces.push(f.id());
                edges.extend(f.uses().map(|u| u.edge().id()));
            }
        }
        faces.sort_unstable();
        faces.dedup();
        edges.sort_unstable();
        edges.dedup();
        Ok(Self {
            old: Some(old),
            edges,
            faces,
            next: Work::default(),
        })
    }

    pub(crate) fn gap(&self, id: EdgeId, share: u64) -> Option<Budget> {
        replay(self.old?.gaps.as_slice(), &self.edges, id, share)
    }

    pub(crate) fn order(&self, id: EdgeId, share: u64) -> Option<Budget> {
        replay(self.old?.order.as_slice(), &self.edges, id, share)
    }

    pub(crate) fn keep_gap(&mut self, id: EdgeId, budget: Budget) {
        self.next.gaps.push((id, budget));
    }

    pub(crate) fn keep_order(&mut self, id: EdgeId, budget: Budget) {
        self.next.order.push((id, budget));
    }

    pub(crate) fn nesting(&self, id: FaceId) -> Option<u64> {
        lookup(&self.old?.nesting, &self.faces, id)
    }

    pub(crate) fn keep_nesting(&mut self, id: FaceId, work: u64) {
        self.next.nesting.push((id, work));
    }
}

// Both the live records and the differences are in id order. No allocation
// indexed by the largest id ever issued, even after many deletions.
fn lookup<I: Ord + Copy, T: Copy>(rows: &[(I, T)], moved: &[I], id: I) -> Option<T> {
    if moved.binary_search(&id).is_ok() {
        return None;
    }
    let at = rows.binary_search_by_key(&id, |r| r.0).ok()?;
    rows.get(at).map(|r| r.1)
}

fn replay(rows: &[(EdgeId, Budget)], moved: &[EdgeId], id: EdgeId, share: u64) -> Option<Budget> {
    lookup(rows, moved, id).filter(|b| b.limit() == share && b.used() <= share)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;
    use scx_brep::{
        Document,
        op::{PlainCx, Proofs, Settings},
    };
    use scx_num::{
        frame::Frame,
        units::{Length, Resolution},
    };
    use scx_testkit::bodies::{
        made::{Hole, cylinder, plate},
        spline_block,
    };

    fn plate_at(holes: usize, delta: f64, doc: Document) -> Brep {
        let holes = (0..holes)
            .map(|i| Hole {
                centre: [
                    5.0 + 10.0 * (i % 10) as f64 + if i == 0 { delta } else { 0.0 },
                    5.0 + 10.0 * (i / 10) as f64,
                ],
                radius: 2.0,
            })
            .collect::<Vec<_>>();
        plate(
            &Frame::WORLD,
            [100.0; 2],
            Length::from_mm(6.0),
            &holes,
            &doc,
        )
        .unwrap()
        .body
    }

    fn compare(session: &mut PreviewChecks, b: &Brep, doc: Document) -> Findings {
        let expected = check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        let mut plain = PlainCx::new();
        let actual = session.inspect(b, &mut plain.cx(&doc)).unwrap();
        assert_eq!(expected, actual);
        assert_eq!(plain.charged(), actual.spent.work);
        actual
    }

    #[test]
    fn siblings_new_holes_and_return_match_the_whole_check() {
        let doc = Document::default();
        let mut session = PreviewChecks::default();
        for n in [1, 25, 100] {
            let a = plate_at(n, 0.0, doc);
            let b = plate_at(n, 0.125, doc);
            assert!(compare(&mut session, &a, doc).is_proved());
            let pass = Pass::new(&b, session.last.as_ref(), &Stop::new()).unwrap();
            let old = pass.old.unwrap();
            let reused = old
                .gaps
                .iter()
                .filter(|(id, work)| pass.gap(*id, work.limit()).is_some())
                .count();
            assert!(reused > 0 && reused < old.gaps.len());
            assert!(
                old.nesting
                    .iter()
                    .all(|(id, _)| pass.nesting(*id).is_none())
            );
            for p in [&b, &b, &a] {
                assert!(compare(&mut session, p, doc).is_proved());
            }
        }
    }

    #[test]
    fn rejected_or_cancelled_steps_do_not_replace_a_proved_reference() {
        let doc = Document::default();
        let mut session = PreviewChecks::default();
        let b = cylinder(
            &Frame::WORLD,
            Length::from_mm(4.0),
            Length::from_mm(10.0),
            &doc,
        )
        .unwrap()
        .body;
        assert!(compare(&mut session, &b, doc).is_proved());
        let old = session.last.as_ref().unwrap();
        let same = Pass::new(&b, Some(old), &Stop::new()).unwrap();
        assert!(!old.1.order.is_empty());
        for &(id, sub) in &old.1.order {
            assert_eq!(same.order(id, sub.limit()), Some(sub));
            assert_eq!(same.order(id, sub.limit() - 1), None);
        }
        let mut draft = b.edit();
        let v = b.vertices().next().unwrap().id();
        draft.vertex_mut(v).unwrap().accuracy =
            Some(std::sync::Arc::new(scx_num::cert::Recorded {
                acc: scx_num::units::Accuracy::new(Length::from_mm(0.1)).unwrap(),
                basis: scx_num::cert::Basis::Measured,
            }));
        let bad = draft.finish(&doc).unwrap().0;
        let changed = Pass::new(&bad, Some(old), &Stop::new()).unwrap();
        for e in bad.vertex(v).unwrap().edges() {
            assert!(changed.edges.contains(&e.id()));
        }
        assert!(!compare(&mut session, &bad, doc).is_clean());
        let stop = Stop::new();
        stop.set();
        let other = plate_at(3, 0.0, doc);
        assert!(matches!(
            session.inspect(&other, &mut PlainCx::new().cx_stopping(&doc, &stop)),
            Err(CheckError::Cancelled)
        ));
        assert!(session.last.as_ref().unwrap().0.same_content(&b));
        assert!(compare(&mut session, &b, doc).is_proved());
    }

    #[test]
    fn limits_modes_and_resolution_do_not_inherit_the_wrong_proof() {
        let doc = Document::default();
        let mut s = PreviewChecks::default();
        let b = plate_at(4, 0.0, doc);
        assert!(compare(&mut s, &b, doc).is_proved());
        let other = plate_at(4, 0.125, doc);
        for limit in [0, 1, 128, 100_000] {
            let mut plain = PlainCx::with_budget(limit);
            let mut warm = PlainCx::with_budget(limit);
            let expected = check(&other, &mut plain.cx(&doc), Scope::Full);
            assert_eq!(s.inspect(&other, &mut warm.cx(&doc)), expected);
            assert_eq!(plain.charged(), warm.charged());
        }
        for mode in [Proofs::Defer, Proofs::Sample] {
            let mut plain = PlainCx::new();
            let settings = Settings::new().with_proofs(mode);
            let mut cx = plain.cx(&doc);
            cx.settings = &settings;
            let expected = check(&other, &mut cx, Scope::Full);
            assert_eq!(s.inspect(&other, &mut cx), expected);
        }
        assert!(s.last.as_ref().unwrap().0.same_content(&b));
        let finer = Document::with_resolution(Resolution::new(Length::from_mm(1e-6)).unwrap());
        let c = plate_at(4, 0.0, finer);
        assert!(
            Pass::new(&c, s.last.as_ref(), &Stop::new())
                .unwrap()
                .old
                .is_none()
        );
        assert!(compare(&mut s, &c, finer).is_proved());
    }

    #[test]
    fn a_reconstructed_net_needs_its_own_edge_checks() {
        let doc = Document::default();
        let make = || {
            let block = spline_block(
                (2, &[0., 0., 0., 1., 1., 1.]),
                &[[0., 0.], [2., -1.], [4., 0.]],
                5.,
                [0., 3.],
                &doc,
            )
            .unwrap();
            (block.draft.finish(&doc).unwrap().0, block.foot)
        };
        let (a, foot) = make();
        let (b, _) = make();
        let last = (a, Work::default());
        let cold = Pass::new(&b, Some(&last), &Stop::new()).unwrap();
        assert!(cold.edges.contains(&foot));
        let same = Pass::new(&last.0, Some(&last), &Stop::new()).unwrap();
        assert!(!same.edges.contains(&foot));
        let mut session = PreviewChecks::default();
        for body in [&last.0, &b, &b] {
            compare(&mut session, body, doc);
        }
    }
}
