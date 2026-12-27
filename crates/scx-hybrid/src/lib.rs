// Written for solidcorex.
//! Revisioned solid adapters for external field nodes.
//!
//! The host keeps the B-rep, resolves model units to mm and applies assembly
//! placement via a Rigid graph node. Native queries operate in that local frame.
//! A new source, units, tolerance or clearance requires a fresh revision.
#![forbid(unsafe_code)]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

use scx_field::{Aabb, Error, Field, Interval, Provider, Vec3};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::{fmath::hypot, vector2d::Vec2};
use std::collections::BTreeMap;

/// A closed solid snapshot. Distance must be Euclidean in mm and negative inside.
/// Return Unsupported for open solids and Unknown when a sign cannot be resolved.
/// Approximate sources must include their geometric error in the enclosure.
pub trait NativeSolid {
    /// Native topology if this snapshot retains a kernel body.
    fn as_brep(&self) -> Option<&native::BrepSolid> {
        None
    }
    /// Standalone signed distance for exact source geometry. A snapshot may
    /// refuse this call or apply a private limit. Use [`Self::signed_distance_with`]
    /// for operations with a shared budget and cancellation token.
    fn signed_distance(&self, point: Vec3) -> Result<f64, Error>;
    /// Query using the caller's remaining search work. Implementors must
    /// explicitly support accounting before a metered plan can call them.
    fn signed_distance_with(
        &self,
        _p: Vec3,
        _budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        Err(Error::Unsupported)
    }
    /// Enclose distances using the same work counter as evaluation.
    fn distance_range_with(
        &self,
        _b: Aabb,
        _budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        Err(Error::Unsupported)
    }
    /// Compute the derivative without starting a separate search budget.
    /// For a [`native::BrepSolid`] without an analytic primitive shortcut,
    /// the projection search may visit every face even with an index.
    fn normal_with(&self, _p: Vec3, _budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        Err(Error::Unsupported)
    }
    /// Enclose signed distances across the entire closed cell.
    fn distance_range(&self, _cell: Aabb) -> Result<Interval, Error> {
        Err(Error::Unsupported)
    }
    /// Optional local derivative at smooth points.
    fn normal(&self, _point: Vec3) -> Result<Vec3, Error> {
        Err(Error::Unsupported)
    }
}

struct Envelope {
    revision: u64,
    source: Box<dyn NativeSolid>,
    clearance: f64,
}

fn kernel_error(kind: ErrorKind) -> Error {
    match kind {
        ErrorKind::Exhausted => Error::Limit,
        ErrorKind::Cancelled => Error::Cancelled,
        ErrorKind::Refused => Error::Refused,
        ErrorKind::Defect => Error::Defect,
        ErrorKind::Unsupported => Error::Unsupported,
    }
}

fn finite(x: f64) -> Result<f64, Error> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(Error::Unknown)
    }
}

fn point(p: Vec3) -> Result<(), Error> {
    if p.into_iter().all(f64::is_finite) {
        Ok(())
    } else {
        Err(Error::Invalid)
    }
}

impl Field for Envelope {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        point(p)?;
        finite(self.source.signed_distance(p)? - self.clearance)
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        point(p)?;
        checked_normal(self.source.normal(p)?)
    }
    fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        b.validate()?;
        self.expand(self.source.distance_range(b)?)
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        point(p)?;
        finite(self.source.signed_distance_with(p, budget, stop)? - self.clearance)
    }
    fn gradient_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        point(p)?;
        checked_normal(self.source.normal_with(p, budget, stop)?)
    }
    fn bounds_with(&self, b: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        b.validate()?;
        self.expand(self.source.distance_range_with(b, budget, stop)?)
    }
}

fn checked_normal(n: Vec3) -> Result<Vec3, Error> {
    point(n).map_err(|_| Error::Unknown)?;
    Ok(n)
}

impl Envelope {
    fn expand(&self, d: Interval) -> Result<Interval, Error> {
        if !d.lo.is_finite() || !d.hi.is_finite() || d.lo > d.hi {
            return Err(Error::Unknown);
        }
        Ok(Interval {
            lo: finite((d.lo - self.clearance).next_down())?,
            hi: finite((d.hi - self.clearance).next_up())?,
        })
    }
    // Retain Metric::General. A dilated nonconvex solid's level set need
    // not give the true distance to its new boundary.
}

/// One live revision per source. Stale graphs fail until explicitly rebound.
#[derive(Default)]
pub struct Registry {
    sources: BTreeMap<u64, Envelope>,
}
impl Registry {
    /// Empty registry.
    pub fn new() -> Self {
        Self::default()
    }

    /// Classify a point using a conservative range, never a sampled sign.
    /// True means strictly inside the keep-out. Exact contact and unresolved
    /// approximation error both yield Unknown.
    pub fn inside_keepout(&self, id: u64, revision: u64, p: Vec3) -> Result<bool, Error> {
        let interval = self
            .resolve(id, revision)?
            .bounds(Aabb { min: p, max: p })?;
        Self::classify(interval)
    }

    /// Classify with caller-owned work and cancellation. Stale revisions
    /// fail before calling the geometry provider.
    pub fn inside_keepout_with(
        &self,
        id: u64,
        revision: u64,
        p: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        let interval =
            self.resolve(id, revision)?
                .bounds_with(Aabb { min: p, max: p }, budget, stop)?;
        Self::classify(interval)
    }

    fn classify(interval: Interval) -> Result<bool, Error> {
        if interval.hi < 0.0 {
            Ok(true)
        } else if interval.lo > 0.0 {
            Ok(false)
        } else {
            Err(Error::Unknown)
        }
    }

    /// Install or replace an immutable geometry snapshot. Clearance is in mm.
    pub fn insert(
        &mut self,
        id: u64,
        revision: u64,
        source: impl NativeSolid + 'static,
        clearance: f64,
    ) -> Result<(), Error> {
        if !clearance.is_finite()
            || clearance < 0.0
            || self
                .sources
                .get(&id)
                .is_some_and(|old| revision <= old.revision)
        {
            return Err(Error::Invalid);
        }
        self.sources.insert(
            id,
            Envelope {
                revision,
                source: Box::new(source),
                clearance,
            },
        );
        Ok(())
    }
}

impl Provider for Registry {
    fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
        let body = self
            .sources
            .get(&id)
            .filter(|body| body.revision == revision)
            .ok_or(Error::Missing)?;
        Ok(body)
    }
}

/// Analytic capped cylinder parallel to local Z, for adapter conformance tests.
#[derive(Clone, Copy, Debug)]
pub struct Cylinder {
    center: Vec3,
    radius: f64,
    half_height: f64,
}

impl Cylinder {
    /// Lengths are positive and in mm.
    pub fn new(center: Vec3, radius: f64, half_height: f64) -> Result<Self, Error> {
        point(center)?;
        if !radius.is_finite() || !half_height.is_finite() || radius <= 0.0 || half_height <= 0.0 {
            return Err(Error::Invalid);
        }
        Ok(Self {
            center,
            radius,
            half_height,
        })
    }

    fn local(&self, p: Vec3) -> Result<Vec3, Error> {
        point(p)?;
        Ok([
            finite(p[0] - self.center[0])?,
            finite(p[1] - self.center[1])?,
            finite(p[2] - self.center[2])?,
        ])
    }

    // The capped-cylinder distance is monotone in each absolute coordinate.
    // Evaluate the two extrema with directed padding on every arithmetic step.
    fn bound(&self, [x, y, z]: Vec3, up: bool) -> Result<f64, Error> {
        let round = |v: f64| if up { v.next_up() } else { v.next_down() };
        // scx_num::fmath::hypot rounds once, including at subnormal scale.
        let norm = |a: f64, b: f64| round(hypot(a, b)).max(0.0);
        let side = round(norm(x, y) - self.radius);
        let cap = round(z - self.half_height);
        finite(round(
            norm(side.max(0.0), cap.max(0.0)) + side.max(cap).min(0.0),
        ))
    }
}

// Scale before normalization so a nonzero subnormal vector still supplies
// a direction, without dividing by its rounded subnormal length.
fn unit(x: f64, y: f64) -> Result<Vec2, Error> {
    let scale = x.abs().max(y.abs());
    if scale == 0.0 {
        return Err(Error::Unknown);
    }
    Ok(Vec2::new(x / scale, y / scale)
        .normalized()
        .ok_or(Error::Unknown)?
        .as_vec())
}

impl NativeSolid for Cylinder {
    fn signed_distance_with(
        &self,
        p: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Error> {
        scx_field::charge(budget, stop, 1)?;
        self.signed_distance(p)
    }
    fn distance_range_with(
        &self,
        b: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        scx_field::charge(budget, stop, 1)?;
        self.distance_range(b)
    }
    fn normal_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        scx_field::charge(budget, stop, 1)?;
        self.normal(p)
    }
    fn signed_distance(&self, p: Vec3) -> Result<f64, Error> {
        let [x, y, z] = self.local(p)?;
        let side = finite(hypot(x, y) - self.radius)?;
        let cap = z.abs() - self.half_height;
        finite(hypot(side.max(0.0), cap.max(0.0)) + side.max(cap).min(0.0))
    }
    fn distance_range(&self, b: Aabb) -> Result<Interval, Error> {
        b.validate()?;
        let mut near = [0.0; 3];
        let mut far = [0.0; 3];
        let axes = b.min.into_iter().zip(b.max).zip(self.center);
        for (((min, max), center), (n, f)) in axes.zip(near.iter_mut().zip(&mut far)) {
            let l = (min - center).next_down();
            let h = (max - center).next_up();
            *n = l.max(-h).max(0.0);
            *f = l.abs().max(h.abs());
        }
        Ok(Interval {
            lo: self.bound(near, false)?,
            hi: self.bound(far, true)?,
        })
    }
    fn normal(&self, p: Vec3) -> Result<Vec3, Error> {
        let [x, y, z] = self.local(p)?;
        let rho = finite(hypot(x, y))?;
        let a = rho - self.radius;
        let b = z.abs() - self.half_height;
        if a <= 0.0 && b > a {
            return if z == 0.0 {
                Err(Error::Unknown)
            } else {
                Ok([0.0, 0.0, z.signum()])
            };
        }
        if rho == 0.0 || (a == b && b <= 0.0) {
            return Err(Error::Unknown);
        }
        let radial = unit(x, y)?;
        if b <= 0.0 {
            return Ok([radial.x, radial.y, 0.0]);
        }
        let rim = unit(a, b)?;
        Ok([radial.x * rim.x, radial.y * rim.x, z.signum() * rim.y])
    }
}

pub mod body;
mod solid;
pub use solid::Solid;
pub mod native;
pub mod quilt;
pub mod ray;
pub mod sweep;
#[cfg(test)]
mod tests;
pub mod triangle;
