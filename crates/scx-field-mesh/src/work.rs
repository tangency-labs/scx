// Written for solidcorex.
//! Route every provider call through the same operation limits. The original
//! preview API also accepts fields without budget-aware implementations.
use super::{Aabb, Error, Field, Mesh, MeshError, Settings, Vec3, extract};
use scx_field::Interval;
use scx_num::budget::{Budget, Stop};

/// Like [`crate::mesh`], sharing the caller's work counter and cancellation
/// token with the field. Any hard failure discards the whole preview.
pub fn mesh_with_budget(
    field: &dyn Field,
    bounds: Aabb,
    settings: Settings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, MeshError> {
    mesh_refined_with_budget(field, bounds, settings, 0, budget, stop)
}

/// Like [`crate::mesh_refined`]. Extra queries are capped independently but
/// spend from the same budget as extraction. Exhaustion aborts extraction.
pub fn mesh_refined_with_budget(
    field: &dyn Field,
    bounds: Aabb,
    settings: Settings,
    queries: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, MeshError> {
    let mut work = Work::Shared(budget, stop);
    Ok(extract(field, bounds, settings, false, queries, &mut work)?.0)
}

pub(super) enum Work<'a> {
    Legacy,
    Shared(&'a mut Budget, &'a Stop),
}

impl Work<'_> {
    pub(super) fn poll(&self) -> Result<(), MeshError> {
        if let Self::Shared(_, stop) = self {
            stop.check()
                .map_err(|_| MeshError::Field(Error::Cancelled))?;
        }
        Ok(())
    }
    pub(super) fn step(&mut self) -> Result<(), MeshError> {
        self.poll()?;
        if let Self::Shared(budget, _) = self {
            budget
                .charge(1)
                .map_err(|_| MeshError::Field(Error::Limit))?;
        }
        Ok(())
    }
    pub(super) fn bounds(&mut self, field: &dyn Field, b: Aabb) -> Result<Interval, Error> {
        match self {
            Self::Legacy => field.bounds(b),
            Self::Shared(budget, stop) => field.bounds_with(b, budget, stop),
        }
    }
    pub(super) fn sample(&mut self, field: &dyn Field, p: Vec3) -> Result<f64, Error> {
        match self {
            Self::Legacy => field.sample(p),
            Self::Shared(budget, stop) => field.sample_with(p, budget, stop),
        }
    }
    pub(super) fn gradient(&mut self, field: &dyn Field, p: Vec3) -> Result<Vec3, Error> {
        match self {
            Self::Legacy => field.gradient(p),
            Self::Shared(budget, stop) => field.gradient_with(p, budget, stop),
        }
    }
}
