// Written for solidcorex. Apache-2.0.
//! Reuse across wire refinements of a single display request.
//!
//! The grid and surface for each face are immutable for this entire
//! walk, including speculative jobs and repairs. Neither a view cache
//! nor the next walk sees this storage. A miss, a full table, or a
//! poisoned lock always goes through the original computation.

use super::{
    Budget, CdtError, Comparisons, Corners, Held, Lenient, Miss, Point2, Points, Triangulation,
};
use crate::memo::WordState;
use crate::sampled::Limits;

use std::collections::HashMap;
use std::sync::{Arc, Mutex};

const MAX_FACES: usize = 12;
const MAX_READS: usize = 896;
const MAX_SEEDS: usize = 24;
const MAX_VERTICES: usize = 8192;

#[derive(Default)]
pub(crate) struct Walk {
    readings: Mutex<HashMap<usize, Arc<Successful>, WordState>>,
    seeds: Mutex<Vec<Seed>>,
}

struct Seed {
    sites: Vec<Point2>,
    rim: Vec<[u32; 2]>,
    work: u64,
    cdt: Arc<Triangulation>,
}

impl Seed {
    // Preserve insertion order, constraints, signed zeroes and ties.
    // Leniency is disabled at the caller. No edge or face ID enters
    // this operation.
    fn matches(&self, s: &Points) -> bool {
        self.sites.len() == s.xy.len()
            && self.rim == s.segments
            && self
                .sites
                .iter()
                .zip(&s.xy)
                .all(|(a, b)| a.x.to_bits() == b.x.to_bits() && a.y.to_bits() == b.y.to_bits())
    }
}

impl Walk {
    pub(super) fn initial(
        &self,
        s: &mut Points,
        budget: &mut Budget,
    ) -> Result<Arc<Triangulation>, CdtError> {
        if s.lenient == Lenient::Yes
            || s.creases.is_empty()
            || !(128..=1024).contains(&s.xy.len())
            || s.segments.len() > 2048
        {
            return s.initial_local(budget);
        }
        if let Ok(seeds) = self.seeds.lock()
            && let Some(old) = seeds.iter().find(|old| old.matches(s))
            && old.work <= budget.remaining()
        {
            budget.charge(old.work)?;
            return Ok(old.cdt.clone());
        }
        let start = budget.used();
        let cdt = s.initial_local(budget)?;
        if budget.used() < u64::MAX
            && let Ok(mut seeds) = self.seeds.lock()
            && seeds.len() < MAX_SEEDS
            && seeds.iter().map(|seed| seed.sites.len()).sum::<usize>() + s.xy.len() <= MAX_VERTICES
            && !seeds.iter().any(|old| old.matches(s))
        {
            seeds.push(Seed {
                sites: s.xy.clone(),
                rim: s.segments.clone(),
                work: budget.used() - start,
                cdt: cdt.clone(),
            });
        }
        Ok(cdt)
    }

    pub(crate) fn for_face(&self, index: usize) -> Option<Recheck<'_>> {
        let readings = self.readings.lock().ok()?;
        let previous = readings.get(&index).cloned();
        if previous.is_none() && readings.len() >= MAX_FACES {
            return None;
        }
        drop(readings);
        Some(Recheck {
            walk: self,
            index,
            previous,
            fresh: Mutex::default(),
        })
    }
}

// Store every input to the grid bound. Hash equality is never enough.
// This is the ordered triangle: rotating even an otherwise identical
// triangle can change the evaluation order of floating point sums.
type Triangle = [u64; 25];
fn key(c: &Corners) -> Triangle {
    let Corners {
        uv,
        at,
        pole,
        rim,
        on,
    } = c;
    let mut bits = [0_u64; 25];
    for (dst, v) in bits.iter_mut().zip(uv.iter().flat_map(|p| [p.x, p.y])) {
        *dst = v.to_bits();
    }
    for (dst, v) in bits
        .iter_mut()
        .skip(6)
        .zip(at.iter().flat_map(|p| p.to_array()))
    {
        *dst = v.to_bits();
    }
    if let Some(q) = on {
        for (dst, v) in bits
            .iter_mut()
            .skip(15)
            .zip(q.iter().flat_map(|p| p.to_array()))
        {
            *dst = v.to_bits();
        }
        bits[24] |= 64;
    }
    for (i, (a, b)) in pole.iter().zip(rim).enumerate() {
        bits[24] |= (u64::from(*a) << i) | (u64::from(*b) << (3 + i));
    }
    bits
}
type Successful = HashMap<Triangle, (Held, Limits), WordState>;

pub(crate) struct Recheck<'a> {
    walk: &'a Walk,
    index: usize,
    previous: Option<Arc<Successful>>,
    fresh: Mutex<Successful>,
}

impl Drop for Recheck<'_> {
    fn drop(&mut self) {
        if self.previous.is_none()
            && self
                .fresh
                .get_mut()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .len()
                >= 128
            && let Ok(mut map) = self.walk.readings.lock()
            && map.len() < MAX_FACES
        {
            map.entry(self.index).or_insert_with(|| {
                Arc::new(core::mem::take(
                    self.fresh
                        .get_mut()
                        .unwrap_or_else(std::sync::PoisonError::into_inner),
                ))
            });
        }
    }
}

impl Recheck<'_> {
    // Retain every comparison used by a successful bound, including
    // the failed intermediate bounds. The caller still evaluates the
    // boundary, the gap, inter-face folds and the refinement decision.
    pub(crate) fn check(
        &self,
        c: &Corners,
        tests: &Comparisons,
        read: impl FnOnce() -> Result<Held, Miss>,
    ) -> Result<Held, Miss> {
        if let Some(hit) = &self.previous {
            if let Some((result, limits)) = hit.get(&key(c)) {
                tests.include(limits.passed, true);
                tests.include(limits.failed, false);
                return Ok(*result);
            }
            return read();
        }
        if self
            .fresh
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .len()
            >= MAX_READS
        {
            return read();
        }
        let before = tests.limits();
        tests.reset();
        let value = read();
        let limits = tests.limits();
        tests.include(before.passed, true);
        tests.include(before.failed, false);
        if let Ok(result) = &value {
            let mut fresh = self
                .fresh
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            if fresh.is_empty() {
                fresh.reserve(256);
            }
            fresh.insert(key(c), (*result, limits));
        }
        value
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Check, Point3};
    use super::*;

    fn triangle(i: usize) -> Corners {
        let a = Point3::new(i as f64, 1., 2.);
        Corners {
            uv: [
                Point2::new(0., 0.),
                Point2::new(1., 0.),
                Point2::new(1., 1.),
            ],
            at: [a, Point3::new(2., 2., 0.), Point3::new(1., 2., 1.)],
            rim: [false, true, false],
            pole: [false; 3],
            on: None,
        }
    }

    #[test]
    fn recheck_preserves_limits_and_reads_every_new_input() {
        let walk = Walk::default();
        let tests = Comparisons::new();
        let ok = Held {
            sag: 0.31,
            leans: true,
        };
        {
            let filling = walk.for_face(1).unwrap();
            for i in 0..128 {
                filling
                    .check(&triangle(i), &tests, || {
                        tests.include(0.13, true);
                        tests.include(0.41, false);
                        Ok(ok)
                    })
                    .unwrap();
            }
            assert!(
                filling
                    .check(&triangle(130), &tests, || Err(Miss::new(Check::Fold)))
                    .is_err()
            );
        }
        let table = walk.for_face(1).unwrap();
        tests.reset();
        let value = table
            .check(&triangle(0), &tests, || panic!("fresh input was lost"))
            .unwrap();
        assert_eq!(value.sag, ok.sag);
        assert!(value.leans);
        assert_eq!(tests.limits().passed, 0.13);
        assert_eq!(tests.limits().failed, 0.41);
        let fail = || Err(Miss::new(Check::Fold));
        let miss = |c: &Corners| assert!(table.check(c, &tests, fail).is_err());
        miss(&triangle(130));
        assert!(
            walk.for_face(2)
                .unwrap()
                .check(&triangle(0), &tests, fail)
                .is_err()
        );
        for i in 0..3 {
            let mut c = triangle(0);
            c.rim[i] = !c.rim[i];
            miss(&c);
            let mut c = triangle(0);
            c.pole[i] = true;
            miss(&c);
            let mut c = triangle(0);
            c.uv[i] = Point2::new(c.uv[i].x.next_up(), c.uv[i].y);
            miss(&c);
            let mut c = triangle(0);
            c.at[i] = Point3::new(c.at[i].x, c.at[i].y, c.at[i].z.next_up());
            miss(&c);
        }
        let mut c = triangle(0);
        c.on = Some(c.at);
        miss(&c);
        let mut c = triangle(0);
        c.uv[0] = Point2::new(-0., 0.);
        miss(&c);
    }

    #[test]
    fn seed_matches_only_insertion_order_and_identical_constraints() {
        let walk = Walk::default();
        let mut p = Points::default();
        for i in 0..128 {
            p.xy.push(Point2::new(f64::from(i % 16), f64::from(i / 16)));
        }
        p.segments = vec![[0, 1], [1, 2]];
        let mut work = Budget::unlimited();
        p.creases.push([0, 1]);
        let cdt = walk.initial(&mut p, &mut work).unwrap();
        let mut exact = Budget::new(work.used());
        let again = walk.initial(&mut p, &mut exact).unwrap();
        assert!(Arc::ptr_eq(&again, &cdt));
        assert_eq!(exact.used(), work.used());
        let mut short = Budget::new(work.used() - 1);
        let mut original = Budget::new(work.used() - 1);
        assert!(walk.initial(&mut p, &mut short).is_err());
        assert!(p.initial_local(&mut original).is_err());
        assert_eq!(short.used(), original.used());
        let seed = Seed {
            sites: p.xy.clone(),
            rim: p.segments.clone(),
            work: work.used(),
            cdt,
        };
        assert!(seed.matches(&p));
        p.xy[0] = Point2::new(-0., 0.);
        assert!(!seed.matches(&p));
        p.xy[0] = Point2::new(0., 0.);
        p.xy.swap(0, 1);
        assert!(!seed.matches(&p));
        p.xy.swap(0, 1);
        p.segments.swap(0, 1);
        assert!(!seed.matches(&p));
        assert_eq!(walk.seeds.lock().unwrap().len(), 1);
    }
}
