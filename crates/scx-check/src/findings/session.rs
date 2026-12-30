// Written for solidcorex. Apache-2.0.
//! Concurrent full checks. Each pass gets the same complete body and
//! retains its own ordering, proof limits and internal caches. In
//! particular, no incident pair gets a fresh crease allowance.

use super::{
    CheckError, Finding, Findings, Found, Scope, Shapes, checked, fold, gaps, health, radial,
    shapes_of,
};
use scx_algo::executor::Executor;
use scx_brep::{Brep, Document, op::PlainCx};
use scx_num::budget::{Budget, Stop};
use std::collections::BTreeMap;
use std::sync::{Mutex, OnceLock};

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
    Nesting,
    Pinches,
    Slits,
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

pub(super) struct Ready {
    pub(super) passes: BTreeMap<Pass, Found>,
    pub(super) folds: fold::Folds,
    pub(super) shapes: (Vec<Finding>, Shapes),
}

// A single writer publishes both the answer and its cost. On a stop
// or a missing job, charge all work completed before returning an error.
struct Reply<T>(OnceLock<(Result<T, CheckError>, u64)>);
impl<T> Reply<T> {
    fn new() -> Self {
        Self(OnceLock::new())
    }

    fn fill(&self, run: impl FnOnce(&mut Budget) -> Result<T, CheckError>) {
        self.0.get_or_init(|| {
            let mut part = Budget::unlimited();
            let answer = run(&mut part);
            (answer, part.used())
        });
    }

    fn charge(&self, budget: &mut Budget) {
        if let Some((_, cost)) = self.0.get() {
            budget.record(*cost);
        }
    }

    fn answer(self) -> Result<T, CheckError> {
        self.0.into_inner().ok_or(CheckError::Cancelled)?.0
    }
}

// A cohort keeps at most sixteen replies on large inputs and always
// joins them in their original order, independent of the worker count.
fn collect<T>(jobs: Vec<(&[T], Reply<Found>)>) -> (Result<Vec<Found>, CheckError>, u64) {
    let mut work = Budget::unlimited();
    for (_, slot) in &jobs {
        slot.charge(&mut work);
    }
    let results = jobs.into_iter().map(|(_, slot)| slot.answer()).collect();
    (results, work.used())
}

// Only the unlimited full proof can run these tasks concurrently.
// A finite-budget check cannot issue a later pass before the earlier
// ones have returned their unused allowance.
pub(super) fn prepare(
    body: &Brep,
    exec: &dyn Executor,
    cx: &mut scx_brep::op::Cx<'_>,
    budget: &mut Budget,
    run: &(dyn Fn(Pass, &mut Budget) -> Result<Found, CheckError> + Sync),
) -> Result<Ready, CheckError> {
    let stop = cx.stop;
    let proofs = cx.settings.proofs;
    warm(body, exec, stop);
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let jobs = [
        Pass::Cross,
        Pass::Loops,
        Pass::Clear,
        Pass::Twins,
        Pass::Chains,
        Pass::Tubes,
        Pass::Nesting,
        Pass::Pinches,
        Pass::Slits,
    ]
    .map(|what| (what, Reply::new()));
    let order = radial::Order::new(body, Scope::Full, proofs, stop)?;
    let blocks: Vec<_> = order.blocks().map(|edges| (edges, Reply::new())).collect();
    let ids: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
    let groups: Vec<_> = ids
        .chunks(ids.len().div_ceil(16).max(1))
        .map(|slice| (slice, Reply::new()))
        .collect();
    let folds = Reply::new();
    let shapes = Reply::new();
    // Exactly one job reads the memo. It keeps the original insertion
    // order and capacities across repeated inspections.
    let memo = Mutex::new(&mut *cx.scratch);
    exec.scope(jobs.len() + blocks.len() + groups.len() + 2, &|i| {
        if stop.is_set() {
            return;
        }
        if let Some((what, slot)) = jobs.get(i) {
            slot.fill(|work| run(*what, work));
            return;
        }
        let j = i - jobs.len();
        match j {
            0 => shapes.fill(|work| {
                let mut scratch = memo.lock().map_err(|_| CheckError::Cancelled)?;
                let health = health::run(body, &mut scratch, proofs, work, stop)?;
                Ok((health, shapes_of(body, &mut scratch, proofs, work, stop)?))
            }),
            1 => folds.fill(|work| fold::run(body, None, work, stop)),
            _ => {
                if let Some((edges, slot)) = blocks.get(j - 2) {
                    slot.fill(|work| order.read(edges, work, stop));
                } else if let Some((edges, slot)) = groups.get(j - 2 - blocks.len()) {
                    slot.fill(|work| gaps::run_on(body, edges, work, stop));
                }
            }
        }
    });
    // Reconstruct the exact allowance available at each group site
    // in the sequential walk. No other pass precedes the gap pass.
    let mut paid = Budget::new(budget.remaining());
    let mut after_gaps = Budget::unlimited();
    for (what, slot) in &jobs {
        slot.charge(budget);
        if matches!(what, Pass::Clear | Pass::Twins | Pass::Chains | Pass::Tubes) {
            slot.charge(&mut after_gaps);
        }
    }
    shapes.charge(budget);
    folds.charge(budget);
    let (parts, spend) = collect(blocks);
    let (reports, used) = collect(groups);
    // Resolve both before committing either group's work. If the second
    // group is missing, never charge the first group a second time.
    let (parts, reports) = stop
        .check()
        .map_err(|_| CheckError::Cancelled)
        .and_then(|()| Ok((parts?, reports?)))
        .inspect_err(|_| {
            budget.record(spend);
            budget.record(used);
        })?;
    let gap = gaps::join(body, reports, used, &mut paid, stop);
    budget.record(paid.used());
    let mut radial = Budget::new(paid.remaining().saturating_sub(after_gaps.used()));
    let report = order.finish(parts, spend, &mut radial, stop);
    budget.record(radial.used());
    let mut passes = jobs
        .into_iter()
        .map(|(what, slot)| Ok((what, slot.answer()?)))
        .collect::<Result<BTreeMap<_, _>, CheckError>>()?;
    passes.insert(Pass::Order, report?);
    passes.insert(Pass::Gaps, gap?);
    Ok(Ready {
        passes,
        folds: folds.answer()?,
        shapes: shapes.answer()?,
    })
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

    #[test]
    fn missing_any_one_job_cancels_the_check() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        struct Omit {
            index: usize,
            count: AtomicUsize,
        }
        impl Executor for Omit {
            fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
                self.count.store(n, Ordering::Relaxed);
                for i in (0..n).rev() {
                    if i != self.index {
                        f(i);
                    }
                }
            }
        }

        let doc = Document::default();
        let body = from_spline(doc);
        let mut session = FullSession::default();
        let mut exec = Omit {
            index: usize::MAX,
            count: AtomicUsize::new(0),
        };
        let stop = Stop::new();
        let full = session.inspect(&body, &doc, &stop, &exec).unwrap();
        let jobs = exec.count.load(Ordering::Relaxed);
        assert!(jobs > 1);
        // After the first read there are no optional warm-ups. Each
        // remaining job is required, even if it reports no findings.
        for i in 0..jobs {
            exec.index = i;
            let before = session.charged();
            assert!(matches!(
                session.inspect(&body, &doc, &stop, &exec),
                Err(CheckError::Cancelled)
            ));
            assert!(session.charged() - before <= full.spent.work);
        }
        compare(&mut session, &body, doc);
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
