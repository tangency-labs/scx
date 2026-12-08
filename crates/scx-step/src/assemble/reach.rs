// Written for solidcorex. Apache-2.0.
//! What each gap search of the build is asked ([`Reach`], PF2387), and the source's smallest
//! feature, which bounds it under [`ProvedTo::Source`] (the pin's `topology.rs`,
//! `tolerance`, `feature_tolerance`, `smallest_feature`, `shortest_edge` and
//! `narrowest_strip`).
//!
//! Under [`ProvedTo::Document`] every gap is decided against the document's zone. Under
//! [`ProvedTo::Source`] it is decided against the source's stated uncertainty (the body's
//! allowance, capped at the pin's `MAX_FIT_TOLERANCE`), as the pin takes that uncertainty
//! for every edge's tolerance, except where the body has a feature that uncertainty cannot
//! tell apart: an edge shorter than twice it, or a strip between two circles narrower than
//! twice it. The pin then reads the solid again at a quarter of that smallest feature; here
//! the feature is measured before the gap pass, from the vertices' points and the circles as
//! given, so the one pass is asked the finer reach from the start and nothing is read twice.
//!
//! The pin goes back to the stated read where the finer one leaves an edge's gap at least the
//! smallest feature and the stated read takes in every gap (its issues #18848 and #6591):
//! its records hold one tolerance per edge, and the finer read mixes them. Not ported: every
//! gap here is recorded as its own proved bound whichever reach asked it, and the finer reach
//! only tightens bounds the stated one would record (as [`ProvedTo::Document`] always does),
//! so there is nothing to go back to.

use scx_curve::Curve;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::{Assembler, Sense};
use crate::ProvedTo;

/// The loosest reach (mm) a gap is decided against: the pin's `MAX_FIT_TOLERANCE`, its
/// clamp of the stated uncertainty (`tolerance`).
const MAX_FIT_TOLERANCE: f64 = 1.0;

/// The share of the smallest feature the reach is lowered to where the stated uncertainty
/// cannot tell that feature apart: the pin's `FEATURE_MARGIN`. Measured by the pin, not
/// derived: in a file of 96 solids, two with a shortest edge of 3.4 um fail SMLib's full
/// check at a half (partially coincident edges) and at 0.9, and are valid at a quarter.
const FEATURE_MARGIN: f64 = 0.25;

/// What a gap search is asked (PF2387): `zone`, the document's, within which a gap is
/// recorded as none, and `to`, the distance each gap is decided against (past it, a gap is
/// searched to a bracket half the zone wide, as the document's). `to` is the zone under [`ProvedTo::Document`]; under
/// [`ProvedTo::Source`] it is the body's allowance (capped at [`MAX_FIT_TOLERANCE`]), or
/// [`FEATURE_MARGIN`] of the body's smallest feature where that is under twice it, never
/// below the zone.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Reach {
    pub(super) zone: f64,
    pub(super) to: f64,
}

impl Reach {
    /// The document's: decided against `zone` and recorded to within half of it.
    pub(crate) const fn document(zone: f64) -> Self {
        Self { zone, to: zone }
    }

    /// How far a recorded bound may sit above the gap it bounds, for comparing two of them:
    /// half of `to` (a bound decided within `to` may be that loose; one past it is within
    /// half the zone).
    pub(crate) fn bracket(self) -> f64 {
        0.5 * self.to
    }
}

/// `stated` lowered for a body whose smallest feature is `smallest` (the pin's
/// `feature_tolerance`): where the feature is under twice `stated` (each of an edge's two
/// vertices carries it, and on a shorter edge their balls overlap; a strip's two sides lie in
/// each other's tubes), [`FEATURE_MARGIN`] of it, never below `zone`; else `stated`. The
/// slack keeps a feature of exactly twice it whose size rounds just below.
pub(crate) fn feature_reach(stated: f64, smallest: f64, zone: f64) -> f64 {
    if smallest >= 2.0 * stated * (1.0 - 1e-9) {
        return stated;
    }
    (FEATURE_MARGIN * smallest).max(zone).min(stated)
}

impl Assembler<'_> {
    /// What each edge's and vertex's gap is proved to ([`Reach`], [`ProvedTo`]), and under
    /// [`ProvedTo::Source`] the smallest feature where it lowered the reach.
    pub(crate) fn reach(&self) -> (Reach, Option<f64>) {
        let zone = self.doc.resolution().zone().mm();
        match self.proved_to {
            ProvedTo::Document => (Reach::document(zone), None),
            ProvedTo::Source => {
                let stated = self.allowance().min(MAX_FIT_TOLERANCE).max(zone);
                let smallest = self.smallest_feature();
                let to = feature_reach(stated, smallest, zone);
                (Reach { zone, to }, (to < stated).then_some(smallest))
            }
        }
    }

    /// The body's smallest feature (the pin's `smallest_feature`): its shortest edge between
    /// two vertices or its narrowest strip between two circles, whichever is smaller;
    /// infinite with neither.
    pub(crate) fn smallest_feature(&self) -> f64 {
        self.shortest_edge().min(self.narrowest_strip())
    }

    /// The shortest distance between the two vertices of an edge, infinite when there is none
    /// (the pin's `shortest_edge`).
    fn shortest_edge(&self) -> f64 {
        let mut shortest = f64::INFINITY;
        for e in &self.edges {
            let [a, b] = e.ends;
            if a == b {
                continue;
            }
            let (Some(p), Some(q)) = (self.point_of(a), self.point_of(b)) else {
                continue;
            };
            let d = (p - q).length();
            if d > 0.0 && d < shortest {
                shortest = d;
            }
        }
        shortest
    }

    /// The narrowest strip any face has between two circle edges, measured at its widest (the
    /// pin's `narrowest_strip`, #25974): over every pair of uses in a row of one loop, each on
    /// a circle with two vertices, that leave the vertex between them within 90 degrees of
    /// each other, `|c1 - c2| + |r1 - r2| + r |n1 - n2|` (centres, radii, unit normals, `n2`
    /// turned to `n1`'s side, `r` the larger radius): a point of one circle at angle t lies
    /// no farther than that from the other's point at t, its frame turned by the least
    /// rotation taking `n1` to `n2`. Infinite with no such pair.
    fn narrowest_strip(&self) -> f64 {
        let circle = |id: super::EdgeId| {
            let e = self.edges.iter().find(|e| e.id == id)?;
            match &e.curve {
                Curve::Circle(c) if e.ends[0] != e.ends[1] => Some((e, c)),
                _ => None,
            }
        };
        let mut narrowest = f64::INFINITY;
        for f in &self.faces {
            for l in &f.loops {
                for (a, b) in l.iter().zip(l.iter().cycle().skip(1)) {
                    let (Some((ea, ca)), Some((eb, cb))) = (circle(a.0), circle(b.0)) else {
                        continue;
                    };
                    // The vertex between them: where `a` ends and `b` starts.
                    let a_end = if a.1 == Sense::Forward {
                        ea.ends[1]
                    } else {
                        ea.ends[0]
                    };
                    let b_start = if b.1 == Sense::Forward {
                        eb.ends[0]
                    } else {
                        eb.ends[1]
                    };
                    if a_end != b_start {
                        continue;
                    }
                    let at = b_start;
                    // The way an edge leaves that vertex: along its parameter from its start,
                    // against it from its end.
                    let leaving = |e: &super::EdgeIn| {
                        let (t, s) = if e.ends[0] == at {
                            (e.interval.min(), 1.0)
                        } else {
                            (e.interval.max(), -1.0)
                        };
                        e.curve.jet::<1>(t, Approach::Above).d[0] * s
                    };
                    if leaving(ea).dot(leaving(eb)) <= 0.0 {
                        continue;
                    }
                    let (na, nb): (Vec3, Vec3) = (ca.frame().z().into(), cb.frame().z().into());
                    let turn = (na - nb).length().min((na + nb).length());
                    let (ra, rb) = (ca.radius().mm(), cb.radius().mm());
                    let apart = (ca.frame().origin() - cb.frame().origin()).length()
                        + (ra - rb).abs()
                        + ra.max(rb) * turn;
                    if apart > 0.0 && apart < narrowest {
                        narrowest = apart;
                    }
                }
            }
        }
        narrowest
    }
}

#[cfg(test)]
mod tests {
    use super::feature_reach;

    /// The pin's `feature_tolerance`: a feature of twice the stated or more keeps it; a
    /// shorter one lowers it to a quarter of the feature, never below the zone.
    #[test]
    fn feature_reach_is_a_quarter_of_a_feature_under_twice_the_stated() {
        assert_eq!(feature_reach(0.01, 0.02, 1e-6), 0.01);
        assert_eq!(feature_reach(0.01, f64::INFINITY, 1e-6), 0.01);
        assert_eq!(feature_reach(0.01, 0.0141, 1e-6), 0.25 * 0.0141);
        assert_eq!(feature_reach(0.01, 3.4e-3, 1e-6), 0.25 * 3.4e-3);
        assert_eq!(feature_reach(0.01, 2e-6, 1e-6), 1e-6);
    }
}
