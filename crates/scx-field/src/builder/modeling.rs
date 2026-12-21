// Written for solidcorex.
//! Modeling combinators lower to portable scalar instructions.
use super::{Error, GraphBuilder, Id};
use crate::check;

impl GraphBuilder {
    // Never leave a partial feature in the graph, even at NODE_LIMIT.
    fn feature<T>(
        &mut self,
        inputs: &[Id],
        f: impl FnOnce(&mut Self) -> Result<T, Error>,
    ) -> Result<T, Error> {
        let len = self.nodes.len();
        check(inputs.iter().all(|&id| (id as usize) < len))?;
        let result = f(self);
        if result.is_err() {
            self.nodes.truncate(len);
        }
        result
    }
    /// Local coordinate nodes in XYZ order. Supply other coordinate triples
    /// to construct features in warped space.
    pub fn coordinates(&mut self) -> Result<[Id; 3], Error> {
        self.feature(&[], |g| Ok([g.x()?, g.y()?, g.z()?]))
    }
    /// Euclidean radius in a plane. Squaring can overflow for extreme inputs.
    pub fn radial(&mut self, x: Id, y: Id) -> Result<Id, Error> {
        self.feature(&[x, y], |g| {
            let xx = g.mul(x, x)?;
            let yy = g.mul(y, y)?;
            let squared = g.add(xx, yy)?;
            g.sqrt(squared)
        })
    }
    /// Inverse twist about local Z. Positive rates rotate geometry
    /// counterclockwise with increasing Z, viewed from positive Z.
    pub fn twist_z(&mut self, [x, y, z]: [Id; 3], radians_per_mm: f64) -> Result<[Id; 3], Error> {
        self.feature(&[x, y, z], |g| {
            let k = g.constant(radians_per_mm)?;
            let angle = g.mul(z, k)?;
            let c = g.cos(angle)?;
            let s = g.sin(angle)?;
            let xc = g.mul(x, c)?;
            let ys = g.mul(y, s)?;
            let yc = g.mul(y, c)?;
            let xs = g.mul(x, s)?;
            Ok([g.add(xc, ys)?, g.sub(yc, xs)?, z])
        })
    }
    /// Intersect a section with a slab symmetric about axial coordinate zero.
    /// The section may vary along the axis. The result preserves sign semantics.
    pub fn extrude(&mut self, section: Id, axis: Id, half_length: f64) -> Result<Id, Error> {
        check(half_length > 0.)?;
        self.feature(&[section, axis], |g| {
            let d = g.abs(axis)?;
            let half = g.constant(half_length)?;
            let cap = g.sub(d, half)?;
            g.intersection(section, cap)
        })
    }
    /// Ring torus around Z. A circular section swept about the axis.
    pub fn torus(&mut self, [x, y, z]: [Id; 3], major: f64, minor: f64) -> Result<Id, Error> {
        check(major > minor && minor > 0.)?;
        self.feature(&[x, y, z], |g| {
            let r = g.radial(x, y)?;
            let a = g.constant(major)?;
            let d = g.sub(r, a)?;
            let q = g.radial(d, z)?;
            let b = g.constant(minor)?;
            g.sub(q, b)
        })
    }
    /// Symmetric band around zero in field units. Thickness is geometric
    /// only where the input is a true signed distance.
    pub fn shell(&mut self, field: Id, half_width: f64) -> Result<Id, Error> {
        check(half_width > 0.)?;
        self.feature(&[field], |g| {
            let d = g.abs(field)?;
            let w = g.constant(half_width)?;
            g.sub(d, w)
        })
    }
    /// Polynomial smooth minimum with blend width in common field units.
    /// Changes the zero set in the blend region. Derivatives at ties may
    /// conservatively remain unknown after lowering to primitive operations.
    pub fn smooth_union(&mut self, a: Id, b: Id, width: f64) -> Result<Id, Error> {
        check(width > 0.)?;
        self.feature(&[a, b], |g| {
            let k = g.constant(width)?;
            let zero = g.constant(0.)?;
            let quarter = g.constant(0.25)?;
            let delta = g.sub(a, b)?;
            let d = g.abs(delta)?;
            let overlap = g.sub(k, d)?;
            let h = g.intersection(overlap, zero)?;
            let weight = g.div(h, k)?;
            let correction = g.mul(h, weight)?;
            let correction = g.mul(correction, quarter)?;
            let minimum = g.union(a, b)?;
            g.sub(minimum, correction)
        })
    }
    /// Periodic gyroid approximation. Returns a dimensionless scalar.
    /// To build a sheet, take a band and intersect it with a finite stock.
    pub fn gyroid(&mut self, coords: [Id; 3], period_mm: f64) -> Result<Id, Error> {
        check(period_mm.is_finite() && period_mm > 0.)?;
        self.feature(&coords, |g| {
            let k = g.constant(std::f64::consts::TAU / period_mm)?;
            let term = |g: &mut Self, a, b| {
                let u = g.mul(a, k)?;
                let v = g.mul(b, k)?;
                let s = g.sin(u)?;
                let c = g.cos(v)?;
                g.mul(s, c)
            };
            let [x, y, z] = coords;
            let xy = term(g, x, y)?;
            let yz = term(g, y, z)?;
            let zx = term(g, z, x)?;
            let partial = g.add(xy, yz)?;
            g.add(partial, zx)
        })
    }
}
