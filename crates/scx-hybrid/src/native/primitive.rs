// Written for solidcorex. Apache-2.0.
//! Exact support recognition for a limited family of validated closed solids.
//! No fitting, angular thresholds or inference from tessellation.
use super::support::gram_bounds;
use super::{Aabb, Brep, Error, Interval, NativeSolid, Vec3, cylinder_face, outward_plane};
use crate::Cylinder;
use scx_field::{BoxField, Field, Sphere};
use scx_num::{eft::two_sum, fmath::hypot, frame::Frame, interval::Ivl};

pub(super) struct Primitive {
    shape: Shape,
    vertices: Box<[Vec3]>,
    zone: f64,
    skew: Skew,
}

enum Shape {
    Block(BoxField),
    Ball(Sphere),
    Round(Cylinder, usize),
}

fn axis(direction: Vec3) -> Option<usize> {
    match direction.map(f64::abs) {
        [1., 0., 0.] => Some(0),
        [0., 1., 0.] => Some(1),
        [0., 0., 1.] => Some(2),
        _ => None,
    }
}

/// What a stored frame can do to a round support that the radius alone does not say.
#[derive(Clone, Copy)]
struct Skew {
    /// No point of the stored support is further than this from the round one.
    off: f64,
    /// A bound on `off` in the direction: at the distance `rho` from the centre or axis, the
    /// stored support's normal is within `turn / rho` of the round one's.
    turn: f64,
}

impl Skew {
    const NONE: Self = Self { off: 0., turn: 0. };

    // The radius-only fields discard the stored transverse directions. A dyadic unit vector in 3D
    // is a signed coordinate axis: with a minimal denominator 2^k > 1 the three integer squares
    // sum to a multiple of four, forcing all three numerators even. So these frames alone are
    // exact. In any other the support is c + r A u with |u| = 1 for the stored axes A.
    //
    // The Gershgorin discs of G = AᵀA enclose its eigenvalues, the squared stretches, in [a, b]
    // (bherbruck's bound of #813). The radii of the support are then in r [√a, √b]. For a wall the
    // free height only shortens a radius, down to r √a at the least, and height 0 gives the top.
    // The body is between the two round ones, so its signed distance is between theirs.
    //
    // Direction: at the foot r A u the normal is N = A⁻ᵀu, and r A u = r (A Aᵀ) N. So the query's
    // offset is a multiple of N and r (A Aᵀ - m) N, m = (a + b) / 2, whose length is at most
    // r (b - a) / 2 / √a. Over |x| = rho that is the sine of the angle. A wall is the same in the
    // plane across its axis. The angle is acute inside the support too: in the principal axes a
    // nearest foot has no component against the query's, as mirroring it would come nearer, and N
    // has the foot's signs. So the angle is at most π/2 times its sine, under twice.
    fn of(f: &Frame, radius: f64) -> Option<Self> {
        let axes = [f.x(), f.y(), f.z()].map(|a| a.as_vec().to_array());
        if axes.iter().all(|&a| axis(a).is_some()) {
            return Some(Self::NONE);
        }
        let g = gram_bounds(axes.map(|a| a.map(Ivl::from)));
        if !g.is_finite() || !g.is_positive() {
            return None;
        }
        let r = Ivl::from(radius);
        let off = r.mul_ulp(g.sqrt_ulp()).sub_ulp(r).mag();
        let turn = Ivl::difference(g.hi, g.lo)
            .mul_ulp(r)
            .div_ulp(g.sqrt_ulp())
            .hi;
        (off.is_finite() && turn.is_finite()).then_some(Self { off, turn })
    }
}

fn swap(mut p: Vec3, axis: usize) -> Vec3 {
    p.swap(axis, 2);
    p
}

// Reject a floating midpoint or half length that would move either plane.
fn dimensions(low: f64, high: f64) -> Option<(f64, f64)> {
    let mid = low.midpoint(high);
    let half = high - mid;
    (half.is_finite()
        && half > 0.
        && two_sum(mid, half) == (high, 0.)
        && two_sum(mid, -half) == (low, 0.))
        .then_some((mid, half))
}

impl Shape {
    fn recognize(body: &Brep, vertices: &[Vec3]) -> Option<(Self, Skew)> {
        // A closed embedded boundary made of one exact spherical face
        // covers the whole sphere. A proper patch would have a boundary.
        // Require the maker's seam and two collapsed pole layout, with
        // no accuracy record on either the face or its rim.
        if body.faces().len() == 1 {
            let face = body.faces().next()?;
            let scx_surface::Surface::Sphere(s) = face.surface() else {
                return None;
            };
            let skew = Skew::of(s.frame(), s.radius().mm())?;
            if body.regions().len() != 2
                || body.shells().len() != 2
                || body.edges().len() != 3
                || vertices.len() != 2
                || face.loops().count() != 1
                || face.uses().count() != 4
                || face.rim_accuracy().is_some()
                || body
                    .edges()
                    .filter(|e| matches!(e.geometry().shape, scx_brep::EdgeShape::Collapsed))
                    .count()
                    != 2
            {
                return None;
            }
            let ball = Sphere {
                center: s.frame().origin().to_array(),
                radius: s.radius().mm(),
            };
            return Some((Self::Ball(ball), skew));
        }
        // In a bounded, valid solid with only these outward-facing supports,
        // crossing any support outward can only leave material. The six
        // planes (or two planes and the outer wall) thus bound the whole
        // intersection. Refuse split, perforated or approximate layouts.
        if body.regions().len() != 2
            || body.shells().len() != 2
            || body.edges().any(|edge| edge.fins().len() != 2)
            || !matches!(
                (body.faces().len(), body.edges().len(), vertices.len()),
                (6, 12, 8) | (3, 3, 2)
            )
        {
            return None;
        }
        let mut low = [None; 3];
        let mut high = [None; 3];
        let mut wall = None;
        for face in body.faces() {
            if face.loops().count() != 1 || face.rim_accuracy().is_some() {
                return None;
            }
            if let Ok(plane) = outward_plane(body, face.id()) {
                // Each cap must have a single closed rim, and a block has
                // four distinct sides per plane. Counts alone also admit
                // non-canonical seam and pole layouts.
                if body.faces().len() == 3 {
                    let edge = face.uses().next()?.edge();
                    if face.uses().count() != 1 || edge.start().id() != edge.end().id() {
                        return None;
                    }
                } else if face.uses().count() != 4 {
                    return None;
                }
                let n = plane.outward.to_point().to_array();
                let i = axis(n)?;
                // A plane's points are its origin and steps along its stored x and y. Its
                // coordinate along the normal is one number only where neither has a part of it:
                // the least lean can make the other of two sides the nearer one.
                let scx_surface::Surface::Plane(stored) = face.surface() else {
                    return None;
                };
                let f = stored.frame();
                for a in [f.x(), f.y()] {
                    if *a.as_vec().to_array().get(i)? != 0. {
                        return None;
                    }
                }
                let slot = if *n.get(i)? > 0. { &mut high } else { &mut low };
                if slot
                    .get_mut(i)?
                    .replace(*plane.point.to_array().get(i)?)
                    .is_some()
                {
                    return None;
                }
            } else {
                let scx_surface::Surface::Cylinder(s) = face.surface() else {
                    return None;
                };
                let i = axis(s.frame().z().as_vec().to_array())?;
                let skew = Skew::of(s.frame(), s.radius().mm())?;
                let c = cylinder_face(body, face.id()).ok()?;
                if face.uses().count() != 4
                    || !c.material_toward_axis
                    || wall.replace((c, i, skew)).is_some()
                {
                    return None;
                }
            }
        }
        let extent = |i| dimensions((*low.get(i)?)?, (*high.get(i)?)?);
        if let Some((c, i, skew)) = wall {
            if body.faces().len() != 3 {
                return None;
            }
            let (mid, half) = extent(i)?;
            let mut center = swap(c.axis_point.to_array(), i);
            let [x, y, _] = center;
            let mut ends = [false; 2];
            for &vertex in vertices {
                let [u, v, z] = swap(vertex, i);
                if hypot(u - x, v - y) != c.radius.mm() {
                    return None;
                }
                if z == mid - half {
                    ends[0] = true;
                } else if z == mid + half {
                    ends[1] = true;
                }
            }
            if ends != [true, true] {
                return None;
            }
            center[2] = mid;
            let round = Cylinder::new(center, c.radius.mm(), half).ok()?;
            return Some((Self::Round(round, i), skew));
        }
        let [(x, a), (y, b), (z, c)] = [extent(0)?, extent(1)?, extent(2)?];
        // A tolerant join can carry the right plane normals while its
        // corners differ. Verify all eight corners before using the box.
        let mut corners = 0_u8;
        for &vertex in vertices {
            let mut index = 0;
            for ((v, l), h) in vertex.into_iter().zip(low).zip(high) {
                index <<= 1;
                if v == h? {
                    index |= 1;
                } else if v != l? {
                    return None;
                }
            }
            corners |= 1 << index;
        }
        if corners != u8::MAX {
            return None;
        }
        let block = BoxField {
            center: [x, y, z],
            half: [a, b, c],
        };
        Some((Self::Block(block), Skew::NONE))
    }
}

impl Primitive {
    pub(super) fn recognize(body: &Brep) -> Option<Self> {
        // Vertex IDs can be sparse. Walk the slot table only at registration
        // and use the same live coordinates for recognition and queries.
        let live = body.vertices();
        if !matches!(live.len(), 2 | 8) {
            return None;
        }
        let vertices: Box<[_]> = live.map(|v| v.point().to_array()).collect();
        let (shape, skew) = Shape::recognize(body, &vertices)?;
        Some(Self {
            shape,
            skew,
            vertices,
            zone: body.resolution().zone().mm(),
        })
    }

    /// The error a body admits beside its own resolution, as for the travel of a trim past its net.
    fn limit(&self) -> f64 {
        self.zone / 1024.
    }

    /// Whether the round support's distance stands for the stored one's at every point. Known from
    /// the frame and the radius alone.
    pub(super) fn samples(&self) -> bool {
        self.skew.off <= self.limit()
    }

    pub(super) fn sample(&self, p: Vec3) -> Result<f64, Error> {
        match &self.shape {
            Shape::Block(b) => b.sample(p),
            Shape::Ball(s) => s.sample(p),
            Shape::Round(c, i) => c.signed_distance(swap(p, *i)),
        }
    }

    // A seam foot can give only an upper estimate from the trim search.
    // Check the numerical witness against an independently computed unique
    // projection. No tolerance-based tie breaking on the medial axis.
    pub(super) fn matches_projection(&self, p: Vec3, foot: Vec3, distance: f64) -> bool {
        let (Ok(d), Ok(n)) = (self.sample(p), self.gradient(p)) else {
            return false;
        };
        self.skew.off == 0.
            && d.abs() == distance
            && p.into_iter()
                .zip(n)
                .zip(foot)
                .all(|((x, g), q)| x - d * g == q)
    }

    /// The direction away from the support. Of a stored frame that is not exact it is given where
    /// it is proved to be off by no more than [`Self::limit`] for each mm along it.
    pub(super) fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        if self.skew.off > 0. && !self.turned(p).is_some_and(|by| by <= self.limit()) {
            return Err(Error::Unknown);
        }
        match &self.shape {
            Shape::Block(b) => b.gradient(p),
            Shape::Ball(s) => s.gradient(p),
            Shape::Round(c, i) => Ok(swap(c.normal(swap(p, *i))?, *i)),
        }
    }

    /// A bound on the angle between the round support's direction and the stored one's; none
    /// where the two may leave from different faces or from either side of the centre.
    fn turned(&self, p: Vec3) -> Option<f64> {
        let Skew { off, turn } = self.skew;
        let size = |v: Ivl| Ivl::new(v.mig(), v.mag());
        let long = |[x, y, z]: [Ivl; 3]| {
            let square = [x, y, z].map(|v| size(v).mul_ulp(size(v)));
            let sum = square.into_iter().fold(Ivl::from(0.), Ivl::add_ulp);
            Ivl::new(sum.lo.max(0.), sum.hi).sqrt_ulp()
        };
        let offset = |[x, y, z]: Vec3, [a, b, c]: Vec3| {
            [
                Ivl::difference(x, a),
                Ivl::difference(y, b),
                Ivl::difference(z, c),
            ]
        };
        let about = |rho: Ivl| (rho.lo > self.zone).then(|| Ivl::from(turn).div_ulp(rho));
        let by = match &self.shape {
            Shape::Block(_) => Ivl::from(0.),
            Shape::Ball(s) => about(long(offset(p, s.center)))?,
            Shape::Round(c, i) => {
                let [x, y, z] = offset(swap(p, *i), c.center);
                let rho = long([x, y, Ivl::from(0.)]);
                let side = rho
                    .sub_ulp(Ivl::from(c.radius))
                    .add_ulp(Ivl::new(-off, off));
                let cap = size(z).sub_ulp(Ivl::from(c.half_height));
                if cap.lo > side.hi && side.hi <= 0. {
                    // The cap alone, whose plane is exact.
                    Ivl::from(0.)
                } else if side.lo > cap.hi && cap.hi <= 0. {
                    about(rho)?
                } else if side.lo > 0. && cap.lo > 0. {
                    // The rim can also lie further in or out by `off`, seen from the gap.
                    let gap = long([side, cap, Ivl::from(0.)]);
                    let shift = Ivl::from(2.).mul_ulp(Ivl::from(off)).div_ulp(gap);
                    about(rho)?.add_ulp(shift)
                } else {
                    return None;
                }
            }
        };
        by.is_finite().then_some(by.hi)
    }

    pub(super) fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        let mut range = match &self.shape {
            Shape::Block(source) => source.bounds(b),
            Shape::Ball(s) => s.bounds(b),
            Shape::Round(c, i) => c.distance_range(Aabb {
                min: swap(b.min, *i),
                max: swap(b.max, *i),
            }),
        }?;
        // The stored support is inside the round one grown by `off` and holds the one shrunk by it.
        if self.skew.off > 0. {
            range.lo = (range.lo - self.skew.off).next_down();
            range.hi = (range.hi + self.skew.off).next_up();
        }
        // The kernel tests vertex coincidence along each axis (docs/12,
        // vertex-box-band). A diagonal gap can exceed one zone. Recognised
        // primitives have at most eight vertices and no rim accuracy records.
        let zone = self.zone;
        if self.vertices.iter().any(|&v| {
            b.min
                .into_iter()
                .zip(b.max)
                .zip(v)
                .all(|((lo, hi), x)| lo - x <= zone && x - hi <= zone)
        }) {
            range.lo = range.lo.min(0.);
            range.hi = range.hi.max(0.);
        }
        Ok(range)
    }
}
