// Written for solidcorex. Apache-2.0.
//! Sparse checkpoints for the unconstrained insertion walk. A block reads
//! its input points and the old triangles visited by location, splitting,
//! legalisation and back-link updates. Its writes are local to those slots,
//! the new triangle tail, vertex anchors and the walk cursor. Constraints
//! and refinement are applied to the reconstructed state as usual.

use super::{Budget, Cdt, CdtError, Point2, Tri, slot};
use std::sync::Arc;

const BLOCK: usize = 16;

#[derive(Clone, Debug)]
struct Block {
    start: u32,
    end: u32,
    work: u64,
    order: Vec<u32>,
    before: Vec<(u32, Tri)>,
    changed: Vec<(u32, Tri)>,
    added: Vec<Tri>,
    anchors: Vec<(u32, u32)>,
}

impl Block {
    fn apply(
        &self,
        t: &mut Cdt,
        order: &[u32],
        same: &[bool],
        budget: &mut Budget,
    ) -> Result<bool, CdtError> {
        let stable = |v| same.get(slot(v)) == Some(&true);
        if self.work > budget.remaining()
            || t.last != self.start
            || order != self.order
            || !order.iter().copied().all(stable)
            || !self.before.iter().all(|&(i, tri)| {
                t.tris.get(i as usize) == Some(&tri) && tri.v.into_iter().all(stable)
            })
        {
            return Ok(false);
        }
        budget.charge(self.work)?;
        for &(i, tri) in &self.changed {
            *t.tri_mut(i)? = tri;
        }
        t.tris.extend_from_slice(&self.added);
        for &(v, i) in &self.anchors {
            *t.at.get_mut(slot(v)).ok_or(CdtError::Lost)? = i;
        }
        t.last = self.end;
        Ok(true)
    }
}

/// Insertion checkpoints for one planar point set. Clones share their
/// immutable blocks. Each new run checks exact coordinates and topology.
/// Neither the number of loops nor the source of the edit is significant.
#[derive(Clone, Debug, Default)]
pub struct InsertionCache {
    points: Arc<[Point2]>,
    blocks: Vec<Arc<Block>>,
    reused: usize,
}

impl InsertionCache {
    /// Number of input points in the last insertion walk.
    #[must_use]
    pub fn len(&self) -> usize {
        self.points.len().saturating_sub(3)
    }

    /// Whether there are no input points.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Number of point insertions replayed by the last construction.
    #[must_use]
    pub const fn reused(&self) -> usize {
        self.reused
    }

    pub(super) fn build(
        &mut self,
        t: &mut Cdt,
        order: &[u32],
        budget: &mut Budget,
    ) -> Result<(), CdtError> {
        let same = self
            .points
            .iter()
            .zip(&t.p)
            .map(|(a, b)| a == b)
            .collect::<Vec<_>>();
        let mut writer = Trace {
            seen: vec![0; 2 * order.len() + 1],
            anchored: vec![0; t.p.len()],
            ..Default::default()
        };
        let mut todo = Vec::new();
        let mut blocks = Vec::with_capacity(order.len().div_ceil(BLOCK));
        let mut reused = 0;
        let mut footprint = 0;
        for (i, seq) in order.chunks(BLOCK).enumerate() {
            // perf: a replayed block writes exactly what inserting `seq` would: every slot
            // the walk read, every point it read and the cursor are checked equal first.
            let record = footprint <= 6 * order.len() && budget.used() != u64::MAX;
            if record
                && let Some(old) = self.blocks.get(i)
                && old.apply(t, seq, &same, budget)?
            {
                reused += seq.len();
                footprint += old.before.len();
                blocks.push(Arc::clone(old));
                continue;
            }
            // Bound storage even if the insertion walk visits nearly the
            // entire mesh every time. Never discard work already charged.
            if !record {
                for &q in seq {
                    budget.charge(1)?;
                    t.insert(q, &mut todo, budget)?;
                }
                continue;
            }
            writer.base = t.tris.len();
            let start = t.last;
            let spent = budget.used();
            for &q in seq {
                budget.charge(1)?;
                t.insert_recording(q, &mut todo, budget, &mut writer)?;
            }
            // An unlimited counter can saturate midway through a block.
            // Retain the exact prefix only. The truncated difference
            // would undercharge a later run with a finite budget.
            if budget.used() == u64::MAX {
                continue;
            }
            let mut changed = Vec::new();
            for &(id, tri) in &writer.before {
                let now = t.tri(id)?;
                if now != tri {
                    changed.push((id, now));
                }
            }
            let anchors = writer
                .vertices
                .drain(..)
                .map(|v| Ok((v, *t.at.get(slot(v)).ok_or(CdtError::Lost)?)))
                .collect::<Result<Vec<_>, CdtError>>()?;
            footprint += writer.before.len();
            blocks.push(Arc::new(Block {
                start,
                end: t.last,
                work: budget.used() - spent,
                order: seq.to_vec(),
                before: std::mem::take(&mut writer.before),
                changed,
                added: t.tris.get(writer.base..).ok_or(CdtError::Lost)?.to_vec(),
                anchors,
            }));
        }
        *self = Self {
            points: Arc::from(t.p.as_slice()),
            blocks,
            reused,
        };
        Ok(())
    }
}

pub(super) trait Watch {
    fn read(&mut self, _i: u32, _tri: Tri) {}
    fn write(&mut self, _v: u32) {}
}

impl Watch for () {}

#[derive(Default)]
struct Trace {
    base: usize,
    seen: Vec<usize>,
    anchored: Vec<usize>,
    before: Vec<(u32, Tri)>,
    vertices: Vec<u32>,
}

impl Watch for Trace {
    fn read(&mut self, i: u32, tri: Tri) {
        if (i as usize) < self.base
            && let Some(mark) = self.seen.get_mut(i as usize)
            && *mark != self.base
        {
            *mark = self.base;
            self.before.push((i, tri));
        }
    }
    fn write(&mut self, v: u32) {
        if let Some(mark) = self.anchored.get_mut(slot(v))
            && *mark != self.base
        {
            *mark = self.base;
            self.vertices.push(v);
        }
    }
}
