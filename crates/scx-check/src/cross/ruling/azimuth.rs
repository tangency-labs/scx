// Written for solidcorex. Apache-2.0.
//! Displacement bounds on a toroidal chart and distance to physical endpoints.
use super::controls::{X, iv};
use scx_brep::{EdgeShape, Face};
use scx_curve::arcs::Arcs;
use scx_num::interval::Ivl as I;
use scx_nurbs::Approach::{Above, Below};
pub(super) struct Sweep {
    pub p: X,
    pub q: X,
    pub base: X,
}
impl Sweep {
    pub fn at(&self, t: f64, side: scx_nurbs::Approach) -> X {
        let a = Arcs::turn(1.);
        let (c, s) = a.cos_sin(iv(t), a.piece(t, side));
        self.base + self.p * c + self.q * s
    }
    pub fn slope(&self, lo: f64, hi: f64, d: X) -> Option<(I, I, I)> {
        self.rates(lo, hi, d).map(|(k, j, s, _)| (k, j, s))
    }
    pub fn rates(&self, lo: f64, hi: f64, d: X) -> Option<(I, I, I, I)> {
        let mut lower = f64::INFINITY;
        if !(lo >= -2. && hi <= 2. && lo <= hi && hi - lo < 0.5) {
            return None;
        }
        let mut k = 0f64;
        let mut speed = 0f64;
        let mut jump = iv(0.);
        let a = Arcs::turn(1.);
        for i in -8..=8 {
            let t = f64::from(i) * 0.25;
            if t >= lo && t <= hi {
                let (ca, sa) = a.cos_sin(iv(t), a.piece(t, Above));
                let (cb, sb) = a.cos_sin(iv(t), a.piece(t, Below));
                jump = jump + (self.p * (ca - cb) + self.q * (sa - sb)).norm();
            }
            if t + 0.25 <= lo || t >= hi {
                continue;
            }
            for j in 0..16 {
                let x = lo.max(t + f64::from(j) / 64.);
                let y = hi.min(t + f64::from(j + 1) / 64.);
                if x >= y {
                    continue;
                }
                let (c, s) = a.cos_sin_taylor::<2>(I::new(x, y), a.piece(t + 0.125, Above))[1];
                let v = self.p * c + self.q * s;
                // Project the basis before applying the interval coefficients.
                // This retains the cancellation of near-normal components.
                let slope = self.p.dot(d) * c + self.q.dot(d) * s;
                if !slope.is_finite() || slope.lo <= 0. {
                    return None;
                }
                lower = lower.min(slope.lo);
                k = k.max((v.norm() / slope).hi);
                speed = speed.max(v.norm().hi);
            }
        }
        if !lower.is_finite() || !k.is_finite() || !jump.is_finite() {
            return None;
        }
        Some((iv(k), jump, iv(speed), iv(lower)))
    }
}
pub(super) fn unit(v: X) -> Option<X> {
    Some(
        v.map(scx_num::interval::Ivl::mid)
            .normalized()?
            .as_vec()
            .map(iv),
    )
}
pub(super) fn distance(f: Face<'_>, point: X) -> Option<I> {
    let mut bound = f64::INFINITY;
    for v in f.uses() {
        // Only a physical boundary contributes to crossing depth.
        // Subdivision can introduce an interior vertex on a seam.
        if super::super::seam(v.edge(), f) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = v.edge().shape() else {
            continue;
        };
        for t in [interval.min(), interval.max()] {
            let d = (curve.enclose_over(t, t).to_vec() - point).norm();
            if d.is_finite() {
                bound = bound.min(d.hi);
            }
        }
    }
    bound.is_finite().then_some(iv(bound))
}
#[cfg(test)]
mod seam_tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_testkit::bodies::made::{cut_torus, torus};

    #[test]
    fn only_a_physical_endpoint_can_bound_a_crossing() {
        let doc = Document::default();
        for off in [0., 630000.] {
            let frame =
                Frame::new(Point3::new(off, -off, off), Vec3::new(1., -2., 3.), Vec3::X).unwrap();
            let mm = Length::from_mm;
            for r in [1., 4.] {
                let b = torus(&frame, mm(4.), mm(r), &doc).unwrap().body;
                let f = b.faces().next().unwrap();
                let p = b.vertices().next().unwrap().point().to_vec().map(iv);
                let d = distance(f, p);
                assert!(
                    f.uses()
                        .all(|u| matches!(u.edge().shape(), EdgeShape::Collapsed)
                            || super::super::super::seam(u.edge(), f))
                );
                assert!(
                    super::super::extremum::boundary(
                        f,
                        iv(0.),
                        1e-5,
                        1e-5,
                        &mut Budget::unlimited(),
                        &Stop::new()
                    )
                    .is_none()
                );
                assert!(d.is_none());
            }
            let m = cut_torus(&frame, mm(4.), mm(1.), mm(0.5), &doc).unwrap();
            let f = m.body.face(m.faces.torus).unwrap();
            let e = f
                .uses()
                .find(|u| super::super::super::seam(u.edge(), f))
                .unwrap()
                .edge();
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!()
            };
            let mut work = m.body.edit();
            let (v, _) = work.split_edge(e.id(), interval.mid()).unwrap();
            let split = work.finish(&doc).unwrap().0;
            let f = split.face(f.id()).unwrap();
            let p = split.vertex(v).unwrap().point().to_vec().map(iv);
            let d = distance(f, p).unwrap().hi;
            assert!(d > 0.5);
            let other = f
                .uses()
                .find(|u| !super::super::super::seam(u.edge(), f))
                .unwrap();
            let q = other.edge().start().point().to_vec().map(iv);
            assert!(distance(f, q).unwrap().hi < 1e-5);
        }
    }
}
