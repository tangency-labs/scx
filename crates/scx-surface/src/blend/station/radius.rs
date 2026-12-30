// Written for solidcorex. Apache-2.0.
//! Continuation of a station on one proved branch as a constant radius varies.

use super::{
    ABOVE, Approach, Blend, Foot, Infallible, Invert, Ivl, Point2, Point3, Settle, Size, SizeAt,
    Station, Surface, Value, Vec3, alone, breaks, contraction, foot, heading, heading_over,
    in_piece, krawczyk_region, left, point_columns, reach, root_near, rows_of, solve_over,
    start_minus_y, system, uvs, value_at, value_finite, vec_finite,
};
use scx_num::units::Length;

/// One branch over closed intervals of spine parameters and constant radii.
/// Created by [`Blend::radius_band`] or [`Blend::radius_band_over`]. This borrows the original supports,
/// spine and size. It proves station equations only, not a whole rail or
/// the absence of collisions elsewhere on a body.
/// As for [`Blend::station_from`], an outer polynomial piece may
/// continue past the support domain. Check [`Station::bound`], domains
/// and trims separately before using a station on a face.
pub struct RadiusBand<'a> {
    blend: &'a Blend,
    ts: Ivl,
    radii: Ivl,
    seed: [f64; 4],
    region: [Ivl; 4],
    inverse: [[f64; 4]; 4],
    q: f64,
    over: [Foot<Ivl>; 2],
    heading: (Vec3<Ivl>, Vec3<Ivl>),
}

/// Both the point residual and the derivative enclosure use the same
/// corrected walls and the same home pieces as the anchor's proof.
fn feet(blend: &Blend, home: [f64; 4], y: [Ivl; 4]) -> Option<[Foot<Ivl>; 2]> {
    let [a, b] = blend.supports();
    let [p, q] = uvs(home);
    let [u, v, s, t] = y;
    if !(in_piece(a.surface(), p, u, v) && in_piece(b.surface(), q, s, t)) {
        return None;
    }
    Some([
        foot(&a.wall(p, ABOVE)?.jet(u, v)?, a.side().sign()),
        foot(&b.wall(q, ABOVE)?.jet(s, t)?, b.side().sign()),
    ])
}

impl Blend {
    /// Prove a single branch through [`Self::station_from`] at `t`,
    /// for every radius in `radii` (mm), including this blend's own.
    /// The caller can then solve just this station as the radius changes.
    ///
    /// Returns `None` if no common box and contraction can be proved,
    /// including a box crossing a knot or arc boundary. Only constant
    /// radii and analytic or NURBS supports are handled.
    #[must_use]
    pub fn radius_band(&self, t: f64, seed: [Point2; 2], radii: Ivl) -> Option<RadiusBand<'_>> {
        self.radius_band_over(Ivl::from(t), seed, radii)
    }

    /// Prove the same branch over both spine parameter and radius. The
    /// anchor is [`Self::station_from`] at the midpoint of `ts` and the
    /// original radius. All points here use a single contraction box.
    /// This does not select a root at a neighbouring span or prove trims.
    ///
    /// For an interval wider than one point, require one straight spine
    /// or one smooth NURBS span. Returns `None` if a common proof fails.
    #[must_use]
    pub fn radius_band_over(
        &self,
        ts: Ivl,
        seed: [Point2; 2],
        radii: Ivl,
    ) -> Option<RadiusBand<'_>> {
        if !ts.is_finite() {
            return None;
        }
        let t = ts.lo.midpoint(ts.hi);
        if ts.lo < ts.hi {
            // The plane must vary continuously throughout the closed
            // interval, including its ends. Exclude joins, knots, changes
            // of heading convention at still ends and periodic wraps.
            if !self.spine().is_single() || self.leads.iter().any(Option::is_some) {
                return None;
            }
            match self.spine().single()? {
                scx_curve::Curve::Line(_) => {}
                scx_curve::Curve::Nurbs(n)
                    if n.domain().min() < ts.lo
                        && ts.hi < n.domain().max()
                        && n.knot_vector().span(ts.lo, Approach::Below).ok()?
                            == n.knot_vector().span(ts.hi, Approach::Above).ok()? => {}
                _ => return None,
            }
        }
        let Size::Constant(r) = self.size() else {
            return None;
        };
        if !radii.is_finite()
            || radii.lo <= 0.0
            || !(radii.lo <= r.mm() && r.mm() <= radii.hi)
            || self
                .supports()
                .iter()
                .any(|s| matches!(s.surface(), Surface::Procedural(_)))
        {
            return None;
        }
        let [a, b] = seed;
        let (anchor, read) = solve_over(self, t, [a.x, a.y, b.x, b.y]).ok()?;
        let read = read.ok()?;
        let [p, q] = anchor.uv();
        let x = [p.x, p.y, q.x, q.y];
        let (c, d) = heading_over(self, ts, Approach::Above);
        let at = |y| -> Option<Value<Ivl>> {
            let [a, b] = feet(self, x, y)?;
            let z = system(&a, &b, SizeAt::Radii(radii, radii), c, d);
            value_finite(&z).then_some(z)
        };
        let here = at(x.map(Ivl::from))?;
        let inverse = point_columns(Some(&here))?.inverse_of_columns()?;
        let Ok(proof) = krawczyk_region(
            x,
            inverse,
            |_| Ok::<_, Infallible>(Some(here.f)),
            |y| Ok(at(y).map(|v| v.columns)),
        );
        let region = proof?.region;
        // The known root must lie in this very box. Even if Newton can
        // reach a second solution at another size, it cannot be accepted
        // here. Stay on the same analytic charts as well as knot spans.
        for ((a, y), arc) in read.root.iter().zip(region).zip(breaks::homes(self, x)) {
            if !(y.lo < a.lo && a.hi < y.hi) {
                return None;
            }
            if let Some(arc) = arc {
                let [lo, hi] = arc.ends();
                if !(lo < y.lo && y.hi < hi) {
                    return None;
                }
            }
        }
        let over = feet(self, x, region)?;
        let [a, b] = &over;
        let v = system(a, b, SizeAt::Radii(radii, radii), c, d);
        let (_, q) = contraction(&inverse, &rows_of(&v.columns));
        // Together with strict inclusion this gives a unique fixed
        // point for every r, continuous in r on this common box.
        (q < 1.0).then_some(RadiusBand {
            blend: self,
            ts,
            radii,
            seed: x,
            region,
            inverse,
            q,
            over,
            heading: (c, d),
        })
    }
}

impl RadiusBand<'_> {
    /// A station at the midpoint of the parameter interval at this radius on the anchor's branch, with its own
    /// outward-rounded error bound. Returns `None` outside the interval
    /// or if the new iterate cannot be certified in the common box.
    #[must_use]
    pub fn at(&self, radius: Length) -> Option<Station> {
        self.at_parameter(self.ts.lo.midpoint(self.ts.hi), radius)
    }

    /// As [`Self::at`], at a chosen parameter inside the proved interval.
    /// A returned point belongs to the branch through the anchor, even
    /// if a separate solve from a different seed would pick another root.
    #[must_use]
    pub fn at_parameter(&self, t: f64, radius: Length) -> Option<Station> {
        if !(self.ts.lo <= t && t <= self.ts.hi) {
            return None;
        }
        let r = radius.mm();
        if !(self.radii.lo <= r && r <= self.radii.hi) {
            return None;
        }
        let mut current = self.blend.clone();
        current.size = Size::Constant(radius);
        let (c, d) = heading(&current, t);
        let x = alone(|work| root_near(&current, t, self.seed, (c, d), Settle::Step, work)).ok()?;
        if !self
            .region
            .iter()
            .zip(x)
            .all(|(y, u)| y.lo <= u && u <= y.hi)
        {
            return None;
        }
        let [a, b] = feet(&current, self.seed, x.map(Ivl::from))?;
        let (ci, di) = if self.ts.lo == self.ts.hi {
            self.heading
        } else {
            heading_over(&current, Ivl::from(t), Approach::Above)
        };
        let ri = Ivl::from(r);
        let z = system(&a, &b, SizeAt::Radii(ri, ri), ci, di);
        if !value_finite(&z) {
            return None;
        }
        // F(x*,r)=0, so x*-x = -C F(x,r) + (I-C J)(x*-x)
        // for the mean Jacobian between x and x* inside the common box.
        // Its second term contracts by at most q in the infinity norm.
        let step = start_minus_y([Ivl::from(0.0); 4], &self.inverse, &z.f);
        if !step.iter().all(|d| d.is_finite()) {
            return None;
        }
        let residual = step.iter().map(|d| d.mag()).fold(0.0_f64, f64::max);
        let err = (Ivl::from(residual) / (Ivl::from(1.0) - Ivl::from(self.q))).hi;
        if !err.is_finite() {
            return None;
        }
        let delta = Ivl::new(-err, err);
        let mut proved = self.region;
        for (u, y) in x.into_iter().zip(&mut proved) {
            let tight = Ivl::from(u) + delta;
            *y = Ivl::new(y.lo.max(tight.lo), y.hi.min(tight.hi));
            if !y.is_finite() {
                return None;
            }
        }
        let (points, centre, v) = value_at(&current, t, x, c, d)?;
        // The foot and its offset move by their respective partials
        // over the same region times the enclosed parameter change.
        let mut bound = 0.0_f64;
        for (((p, offset), w), at) in [a, b].iter().zip(z.centres).zip(&self.over).zip(points) {
            let shift = w.su * delta + w.sv * delta;
            let position = p.p + shift;
            let lifted = offset + shift + (w.mu * delta + w.mv * delta) * ri;
            if !vec_finite(position) || !vec_finite(lifted) {
                return None;
            }
            bound = bound.max(reach(position, at)).max(reach(lifted, centre));
        }
        if !value_finite(&v)
            || !vec_finite(centre - Point3::ORIGIN)
            || !points.iter().all(|p| vec_finite(*p - Point3::ORIGIN))
        {
            return None;
        }
        let residual = left(current.size(), v.f, v.radii, d)?;
        bound.is_finite().then_some(Station {
            t,
            uv: uvs(x),
            feet: points,
            centre,
            radius: r,
            offsets: [r, r],
            proved,
            bound,
            residual,
        })
    }
}
