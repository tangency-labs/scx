// Written for solidcorex. Apache-2.0.
//! Preview a circular wall from a literal field graph. A radial wall can be
//! thinner than a cell at every affordable octree depth. Here each rim is
//! explicit and all rims use the same angular stations.
use crate::{Mesh, MeshError, Work};
use scx_field::{Error, Graph, Id, Node, charge};
use scx_num::{
    budget::{Budget, Stop},
    eft::two_sum,
    fmath::sin_cos,
};

/// Storage cap for a preview and its indexed link audit, including wasm32.
pub const MAX_STATIONS: u32 = 65_536;

/// An indexed display mesh, without a surface-distance or embedding certificate.
#[derive(Debug)]
pub struct Preview {
    /// The four rims share meridians. No octree cells are visited.
    pub mesh: Mesh,
    /// Number of chords around each nonzero rim.
    pub stations: u32,
    /// The two walls end at coincident tips with separate vertex IDs.
    /// Such a preview has self-contact even if its indexed links pass.
    pub pinched: bool,
}

#[derive(Clone, Copy)]
struct Rim {
    z: f64,
    inner: f64,
    outer: f64,
}

struct Cylinder {
    radius: f64,
    low: f64,
    high: f64,
}

struct Read<'a>(&'a Graph);

impl Read<'_> {
    fn node(&self, key: Id) -> Option<Node> {
        self.0.nodes.get(key as usize).copied()
    }

    fn positive(&self, key: Id) -> Option<f64> {
        let Node::Constant(v) = self.node(key)? else {
            return None;
        };
        (v > 0.).then_some(v)
    }

    fn radial(&self, key: Id) -> Option<()> {
        let Node::Sqrt(q) = self.node(key)? else {
            return None;
        };
        let Node::Add(a, b) = self.node(q)? else {
            return None;
        };
        let Node::Mul(x, xx) = self.node(a)? else {
            return None;
        };
        let Node::Mul(y, yy) = self.node(b)? else {
            return None;
        };
        (x == xx && y == yy && self.node(x)? == Node::X && self.node(y)? == Node::Y).then_some(())
    }

    fn cylinder(&self, key: Id) -> Option<Cylinder> {
        let Node::Intersection(a, b) = self.node(key)? else {
            return None;
        };
        // Allow an overhanging box to trim a centered cylinder in Z.
        let (side, slab, clip) = match (self.node(a)?, self.node(b)?) {
            (Node::Intersection(side, slab), Node::Box { center, half }) => {
                (side, slab, Some((center, half)))
            }
            _ => (a, b, None),
        };
        let Node::Sub(radial, size) = self.node(side)? else {
            return None;
        };
        self.radial(radial)?;
        let radius = self.positive(size)?;
        let Node::Sub(abs, length) = self.node(slab)? else {
            return None;
        };
        let Node::Abs(z) = self.node(abs)? else {
            return None;
        };
        if self.node(z)? != Node::Z {
            return None;
        }
        let h = self.positive(length)?;
        let mut c = Cylinder {
            radius,
            low: -h,
            high: h,
        };
        if let Some(([x, y, z], [u, v, w])) = clip {
            if x != 0. || y != 0. || u < radius || v < radius {
                return None;
            }
            let (lo, e) = two_sum(z, -w);
            let (hi, f) = two_sum(z, w);
            if e != 0. || f != 0. {
                return None;
            }
            c.low = c.low.max(lo);
            c.high = c.high.min(hi);
        }
        (c.low < c.high).then_some(c)
    }

    // End radii of r * (1 - z/d) on [0,h]. Restrict d >= h so the
    // radius cannot change sign in the interior.
    fn taper(&self, key: Id, h: f64) -> Option<(f64, f64)> {
        if let Some(r) = self.positive(key) {
            return Some((r, r));
        }
        let Node::Mul(a, b) = self.node(key)? else {
            return None;
        };
        let (scale, t) = if self.positive(a).is_some() {
            (a, b)
        } else {
            (b, a)
        };
        let Node::Sub(one, fraction) = self.node(t)? else {
            return None;
        };
        let Node::Div(z, denominator) = self.node(fraction)? else {
            return None;
        };
        let r = self.positive(scale)?;
        let d = self.positive(denominator)?;
        if self.node(one)? != Node::Constant(1.) || self.node(z)? != Node::Z || d < h {
            return None;
        }
        let end = r * ((d - h) / d);
        (end > 0. || d == h).then_some((r, end))
    }

    fn profile(&self) -> Option<[Rim; 2]> {
        match self.node(self.0.root)? {
            Node::Difference(outer, inner) => {
                let a = self.cylinder(outer)?;
                let b = self.cylinder(inner)?;
                if b.low > a.low || b.high < a.high {
                    return None;
                }
                Some([a.low, a.high].map(|z| Rim {
                    z,
                    inner: b.radius,
                    outer: a.radius,
                }))
            }
            Node::Intersection(walls, ends) => {
                let Node::Intersection(a, b) = self.node(walls)? else {
                    return None;
                };
                let Node::Sub(radial, outer) = self.node(a)? else {
                    return None;
                };
                let Node::Sub(inner, rho) = self.node(b)? else {
                    return None;
                };
                self.radial(radial)?;
                self.radial(rho)?;
                let Node::Intersection(lo, hi) = self.node(ends)? else {
                    return None;
                };
                let Node::Neg(low) = self.node(lo)? else {
                    return None;
                };
                let Node::Sub(high, height) = self.node(hi)? else {
                    return None;
                };
                if self.node(low)? != Node::Z || self.node(high)? != Node::Z {
                    return None;
                }
                let h = self.positive(height)?;
                let (ri, ti) = self.taper(inner, h)?;
                let (ro, to) = self.taper(outer, h)?;
                Some([
                    Rim {
                        z: 0.,
                        inner: ri,
                        outer: ro,
                    },
                    Rim {
                        z: h,
                        inner: ti,
                        outer: to,
                    },
                ])
            }
            _ => None,
        }
    }
}

// With n stations the sag on a rim of radius R is R*(1-cos(pi/n))
// <= R*pi^2/(2*n^2) < 5R/n^2. Both radius and radial thickness vary
// linearly, so the two endpoint inequalities suffice throughout.
fn stations(rims: [Rim; 2], sag: f64, limit: u32) -> Result<u32, MeshError> {
    let mut n = 4.;
    for Rim { inner, outer, .. } in rims {
        if inner == 0. && outer == 0. {
            continue;
        }
        if inner <= 0. || outer <= inner {
            return Err(MeshError::Field(Error::Unsupported));
        }
        // The literal radial graph squares both transverse coordinates.
        if !(inner * inner).is_normal() || !(2. * outer * outer).is_normal() {
            return Err(MeshError::Precision);
        }
        let target = sag.min((outer - inner) / 16.);
        n = f64::max(n, (5. * (outer / target)).sqrt().ceil());
    }
    // Limit both storage and the indexed link audit, including on wasm32.
    if n > f64::from(limit.min(MAX_STATIONS)) {
        return Err(MeshError::Budget);
    }
    Ok(n as u32)
}

/// Preview a Z-axis annular wall with chord sag targeted at `max_sag`
/// (mm) or one sixteenth of the radial wall, whichever is smaller.
/// The station cap is the smaller of `max_stations` and [`MAX_STATIONS`].
///
/// Recognizes the difference of centered Z cylinders, optionally clipped
/// by coaxial boxes with exactly representable cap heights, with a through bore.
/// Previews the boundary of the negative region, excluding any coincident
/// zero sheets on equal caps. Also recognizes
/// `max(max(rho-outer,inner-rho),max(-z,z-height))`, where
/// `rho = sqrt(x*x+y*y)` and each radius is a positive constant or
/// `r*(1-z/d)` with `d >= height`. Other graphs return
/// `MeshError::Field(Error::Unsupported)`. No field samples are fitted.
/// A shared apex gives a [pinched preview](Preview::pinched).
///
/// Charges the shared budget for graph nodes, angular stations and
/// the indexed closure audit. On failure no partial result is returned.
pub fn preview(
    graph: &Graph,
    max_sag: f64,
    max_stations: u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Preview, MeshError> {
    let spend = |budget: &mut Budget, units| charge(budget, stop, units).map_err(MeshError::Field);
    spend(budget, graph.nodes.len() as u64)?;
    if !max_sag.is_finite() || max_sag <= 0. {
        return Err(MeshError::InvalidInput);
    }
    graph.validate().map_err(MeshError::Field)?;
    let rims = Read(graph)
        .profile()
        .ok_or(MeshError::Field(Error::Unsupported))?;
    let [bottom, top] = rims;
    let n = stations(rims, max_sag, max_stations)?;
    let pinched = top.outer == 0.;
    spend(budget, u64::from(n))?;
    let mut mesh = Mesh::default();
    let stride = if pinched { 2 } else { 4 };
    let tip = n * stride;
    mesh.vertices.reserve(tip as usize + 2);
    mesh.triangles.reserve((n * 2 * stride) as usize);
    for i in 0..n {
        spend(budget, 0)?;
        let (s, c) = sin_cos(std::f64::consts::TAU * f64::from(i) / f64::from(n));
        let add = |r: f64, z| [r * c, r * s, z];
        mesh.vertices.push(add(bottom.inner, bottom.z));
        mesh.vertices.push(add(bottom.outer, bottom.z));
        let a = stride * i;
        let b = stride * ((i + 1) % n);
        mesh.triangles.extend([[a, b, a + 1], [b, b + 1, a + 1]]);
        if pinched {
            mesh.triangles
                .extend([[a + 1, b + 1, tip], [tip + 1, b, a]]);
        } else {
            mesh.vertices.push(add(top.outer, top.z));
            mesh.vertices.push(add(top.inner, top.z));
            for j in 1..4 {
                let k = (j + 1) % 4;
                mesh.triangles
                    .extend([[a + j, b + j, a + k], [b + j, b + k, a + k]]);
            }
        }
    }
    if pinched {
        mesh.vertices.extend([[0., 0., top.z]; 2]);
    }
    mesh.check_closed(&mut Work::Shared(budget, stop))?;
    Ok(Preview {
        mesh,
        stations: n,
        pinched,
    })
}

#[cfg(test)]
mod tests;
