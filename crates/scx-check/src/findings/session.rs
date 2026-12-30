// Written for solidcorex. Apache-2.0.
//! Concurrent full checks. Each pass gets the same complete body and
//! retains its own ordering, proof limits and internal caches. In
//! particular, no incident pair gets a fresh crease allowance.

use super::{CheckError, Findings, Found, Scope, checked};
use scx_algo::executor::Executor;
use scx_brep::{Brep, Document, op::PlainCx};
use scx_num::budget::{Budget, Stop};
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// Scratch space for repeated full checks through a caller's executor.
/// Only immutable per-record enclosure cells are shared between passes.
/// Each inspection checks the entire current body, even after an edit.
#[derive(Debug, Default)]
pub struct FullSession {
    main: PlainCx,
}

impl FullSession {
    /// Cumulative work charged, including inspections stopped by the caller.
    #[must_use]
    pub const fn charged(&self) -> u64 {
        self.main.charged()
    }

    /// The ordinary [full check](crate::check) with default settings
    /// (proofs, unlimited work). Independent passes can run concurrently.
    /// The executor supplies the threads. A serial executor also works.
    /// For a finite budget use [the context-based check](crate::check).
    ///
    /// # Errors
    ///
    /// A stop request or missing executor work returns [`CheckError::Cancelled`].
    pub fn inspect(
        &mut self,
        body: &Brep,
        doc: &Document,
        stop: &Stop,
        exec: &dyn Executor,
    ) -> Result<Findings, CheckError> {
        checked(
            body,
            &[],
            None,
            &mut self.main.cx_stopping(doc, stop),
            Scope::Full,
            Some(exec),
        )
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Pass {
    Cross,
    Gaps,
    Loops,
    Order,
    Clear,
    Twins,
    Chains,
    Tubes,
}

// Warm cold spline trims before the concurrent readers compete for
// the same cells. Jobs omitted here still have the lazy read available.
fn warm(body: &Brep, exec: &dyn Executor, stop: &Stop) {
    let cold: Vec<_> = body
        .faces()
        .filter(|f| {
            !f.uv_box_is_read()
                && f.uses().any(|u| {
                    matches!(
                        u.geom(),
                        scx_brep::UseGeom::Pcurve {
                            curve: scx_curve::Curve2::Nurbs(_),
                            ..
                        }
                    )
                })
        })
        .collect();
    if !cold.is_empty() {
        scx_brep::prepare_face_boxes(&cold, &|n, job| {
            exec.scope(n, &|i| {
                if !stop.is_set() {
                    job(i);
                }
            });
        });
    }
}

// Use no split budgets here. A finite-budget check cannot issue a later
// pass before the earlier ones have returned their unused allowance.
pub(super) fn prepare(
    body: &Brep,
    exec: &dyn Executor,
    stop: &Stop,
    budget: &mut Budget,
    run: &(dyn Fn(Pass, &mut Budget) -> Result<Found, CheckError> + Sync),
) -> Result<BTreeMap<Pass, Found>, CheckError> {
    warm(body, exec, stop);
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let jobs = [
        Pass::Cross,
        Pass::Gaps,
        Pass::Loops,
        Pass::Order,
        Pass::Clear,
        Pass::Twins,
        Pass::Chains,
        Pass::Tubes,
    ]
    .map(|what| (what, OnceLock::new()));
    exec.scope(jobs.len(), &|i| {
        if let Some((what, slot)) = jobs.get(i)
            && !stop.is_set()
        {
            slot.get_or_init(|| {
                let mut part = Budget::unlimited();
                let result = run(*what, &mut part);
                (result, part.used())
            });
        }
    });
    // Count even the work done by later jobs before a stop. A missing
    // slot is never a successful check.
    for (_, slot) in &jobs {
        if let Some((_, cost)) = slot.get() {
            budget.record(*cost);
        }
    }
    stop.check().map_err(|_| CheckError::Cancelled)?;
    jobs.into_iter()
        .map(|(what, slot)| {
            let (answer, _) = slot.into_inner().ok_or(CheckError::Cancelled)?;
            Ok((what, answer?))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_algo::executor::{Scoped, Serial};
    use scx_num::{frame::Frame, units::Length};
    use scx_testkit::bodies::{Kind, generate, made::torus, spline_block};

    struct Reverse;
    impl Executor for Reverse {
        fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
            for i in (0..n).rev() {
                f(i);
            }
        }
    }

    fn from_spline(doc: Document) -> Brep {
        spline_block(
            (3, &[0., 0., 0., 0., 1., 1., 1., 1.]),
            &[[0., 0.], [1., 0.15], [2., -0.1], [3., 0.]],
            2.,
            [0., 1.],
            &doc,
        )
        .unwrap()
        .draft
        .finish(&doc)
        .map_err(|e| e.cause)
        .unwrap()
        .0
    }

    fn spline_prism(doc: Document) -> Brep {
        use scx_brep::UseGeom;
        use scx_curve::Curve2;
        use scx_nurbs::{KnotVector, NurbsCurve};
        let mut draft = generate(Kind::Prism, 0, 24).unwrap().draft;
        let caps: Vec<_> = draft
            .faces()
            .filter(|f| f.record().loops.iter().any(|l| l.uses.len() >= 24))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(caps.len(), 2);
        for id in caps {
            for u in &mut draft.face_mut(id).unwrap().loops[0].uses {
                let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                    unreachable!()
                };
                assert!(matches!(curve, Curve2::Line(_)));
                let (lo, hi) = (interval.min(), interval.max());
                let points = [lo, hi].map(|t| {
                    let p = curve.point(t);
                    [p.x, p.y]
                });
                let knots = KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
                *curve = Curve2::Nurbs(std::sync::Arc::new(
                    NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
                ));
            }
        }
        draft
            .finish_unoriented(&doc)
            .map_err(|e| e.cause)
            .unwrap()
            .0
    }

    /// Two 27-use spline caps start cold. The other body is also
    /// cold, so this compares the block fill to a real ordinary read.
    #[test]
    fn cold_spline_caps_have_the_ordinary_report_and_cost() {
        let doc = Document::default();
        let b = spline_prism(doc);
        assert!(b.faces().all(|f| !f.uv_box_is_read()));
        let mut session = FullSession::default();
        let scoped = Scoped::new(4.try_into().unwrap());
        let first = session.inspect(&b, &doc, &Stop::new(), &scoped).unwrap();
        let mut plain = PlainCx::default();
        let want = crate::check(&spline_prism(doc), &mut plain.cx(&doc), Scope::Full).unwrap();
        assert!(want.is_clean());
        assert_eq!(first, want);
        assert_eq!(session.charged(), want.spent.work);
    }
    fn compare(session: &mut FullSession, body: &Brep, doc: Document) {
        let mut plain = PlainCx::default();
        let scoped = Scoped::new(4.try_into().unwrap());
        // Build through the executor first, including any cold cells.
        let before = session.charged();
        let first = session.inspect(body, &doc, &Stop::new(), &scoped).unwrap();
        let want = crate::check(body, &mut plain.cx(&doc), Scope::Full).unwrap();
        assert_eq!(first, want);
        assert_eq!(session.charged() - before, want.spent.work);
        for exec in [&Serial as &dyn Executor, &Reverse, &scoped] {
            let before = session.charged();
            let got = session.inspect(body, &doc, &Stop::new(), exec).unwrap();
            assert_eq!(got, want);
            assert_eq!(session.charged() - before, want.spent.work);
        }
    }

    #[test]
    fn full_proof_and_work_match_after_reordering_and_reuse() {
        let doc = Document::default();
        let mut session = FullSession::default();
        compare(&mut session, &from_spline(doc), doc);
        for kind in [Kind::QuadSheet, Kind::Holed, Kind::Checker, Kind::Sphere] {
            let body = generate(kind, 0, 2)
                .unwrap()
                .draft
                .finish(&doc)
                .map_err(|e| e.cause)
                .unwrap()
                .0;
            compare(&mut session, &body, doc);
        }
        let mm = Length::from_mm;
        for r in [1., 4., 1.] {
            let body = torus(&Frame::WORLD, mm(4.), mm(r), &doc).unwrap().body;
            compare(&mut session, &body, doc);
        }
    }

    struct Partial<'a>(Option<&'a Stop>);
    impl Executor for Partial<'_> {
        fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
            if n > 0 {
                f(0);
            }
            if let Some(stop) = self.0 {
                stop.set();
            }
        }
    }

    #[test]
    fn interrupted_or_incomplete_work_never_produces_a_report() {
        let doc = Document::default();
        let body = generate(Kind::Block, 0, 1)
            .unwrap()
            .draft
            .finish(&doc)
            .map_err(|e| e.cause)
            .unwrap()
            .0;
        let mut session = FullSession::default();
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            session.inspect(&body, &doc, &stop, &Serial),
            Err(CheckError::Cancelled)
        ));
        assert_eq!(session.charged(), 0);
        let stop = Stop::new();
        for exec in [Partial(None), Partial(Some(&stop))] {
            let before = session.charged();
            assert!(matches!(
                session.inspect(&body, &doc, &stop, &exec),
                Err(CheckError::Cancelled)
            ));
            assert!(session.charged() > before);
        }
        compare(&mut session, &body, doc);
    }
}
