// Written for solidcorex. Apache-2.0.
//! Two curves that cross at a touch on a cylinder's seam, the way a moved round meets the next one of
//! a rounded tunnel that changes its slope (row PF13366, #4096).
//!
//! About the touch `(0, 1, 0)` the net stands `s x a - s t x^2 + g` over the cylinder of radius 1
//! about x, `a` the angle from its seam: over `g = 0` they cross on `x = 0` and on the line
//! `a = t x`, which leaves the seam by `t` radians. With `g` a net's error the curves are the
//! hyperbola `a = t x - g / (s x)`, which passes the touch by and crosses the seam at
//! `x^2 = g / (s t)`.

use std::sync::Arc;

use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Surface};

use crate::error::SsiError;
use crate::general::{RimCrossing, SideReach, Traced, intersect_crossing_under};

use super::super::touch_end::{TouchEnd, stated_node, stated_touch};

const RES: f64 = 1e-5;
/// Half the net's angle about x.
const HALF: f64 = 0.5;

/// What the net is over the cylinder: `s`, `t` and `g` above, and a simple knot in x or none.
#[derive(Clone, Copy, Debug)]
struct Bent {
    s: f64,
    t: f64,
    g: f64,
    knot: Option<f64>,
}

impl Bent {
    /// Quadratic and rational about x, cubic along it.
    fn net(self) -> Surface {
        let ends = |at: f64| [at; 4];
        let knots: Vec<f64> = (ends(-1.0).into_iter())
            .chain(self.knot)
            .chain(ends(1.0))
            .collect();
        let (sin, cos) = scx_num::fmath::sin_cos(HALF);
        let mean = 0.5 * (1.0 + cos);
        // `a` is about the row's own parameter from the middle times this
        let a = 2.0 * sin / mean / 2.0;
        let c = self.s * a * mean / (2.0 * cos);
        let rows = [[cos, -sin, -1.0], [1.0 / cos, 0.0, 0.0], [cos, sin, 1.0]];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (i, [y, z, side]) in rows.into_iter().enumerate() {
            for w in knots.windows(5) {
                // the blossoms of x and x^2
                let (p, q, r) = (w[1], w[2], w[3]);
                let (x, xx) = ((p + q + r) / 3.0, (p * q + q * r + r * p) / 3.0);
                let up = 1.0 + side * c * x - self.s * self.t * xx + self.g;
                points.push([x, y * up, z * up]);
                weights.push(if i == 1 { cos } else { 1.0 });
            }
        }
        let cols = points.len() / 3;
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
            .unwrap_or_else(|e| panic!("{e:?}"));
        let kv = KnotVector::new(3, knots).unwrap_or_else(|e| panic!("{e:?}"));
        let net = Net::new(3, cols, points).unwrap_or_else(|e| panic!("{e:?}"));
        let weights = Net::new(3, cols, weights).unwrap_or_else(|e| panic!("{e:?}"));
        let n = NurbsSurface::new(ku, kv, net, Some(weights)).unwrap_or_else(|e| panic!("{e:?}"));
        Surface::Nurbs(Arc::new(n))
    }

    /// The cylinder and the net, each with its whole extent.
    fn pair(self) -> ([Surface; 2], [Extent2d; 2]) {
        let f = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap_or_else(|| panic!("frame"));
        let a = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward);
        let a = Surface::Cylinder(a.unwrap_or_else(|e| panic!("{e:?}")));
        let turn = 2.0 * core::f64::consts::PI;
        let e = [turn, 1.0]
            .map(|u| Extent2d::from_bounds(0.0, -1.0, u, 1.0).unwrap_or_else(|| panic!("extent")));
        ([a, self.net()], e)
    }

    /// The touch as a caller tells of it, beside `others`; or stated as a node.
    fn end(
        self,
        others: Option<&[Point3]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<TouchEnd>, SsiError> {
        let ([a, b], [ae, be]) = self.pair();
        let (s, e, at) = ([&a, &b], [&ae, &be], Point3::new(0.0, 1.0, 0.0));
        match others {
            Some(others) => stated_touch(s, e, at, RES, others, budget, stop),
            None => stated_node(s, e, at, RES, budget, stop),
        }
    }

    fn met(self, proofs: Proofs, budget: &mut Budget, stop: &Stop) -> Result<Traced, SsiError> {
        self.met_as(proofs, false, budget, stop)
    }

    /// [`Self::met`], the net asked first with `swap`.
    fn met_as(
        self,
        proofs: Proofs,
        swap: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Traced, SsiError> {
        let ([a, b], [ae, be]) = self.pair();
        let [(a, ae), (b, be)] = if swap {
            [(b, be), (a, ae)]
        } else {
            [(a, ae), (b, be)]
        };
        let res = Resolution::new(Length::from_mm(RES)).unwrap_or_else(|| panic!("resolution"));
        intersect_crossing_under(
            &a,
            &ae,
            &b,
            &be,
            [Accuracy::ZERO; 2],
            [Length::ZERO; 2],
            &[RimCrossing::Touch {
                at: Point3::new(0.0, 1.0, 0.0),
            }],
            res,
            res.approx(),
            false,
            proofs,
            SideReach::Half,
            budget,
            stop,
        )
        .map(|d| d.settle_with(|_| ()).0)
        .map_err(|r| r.error)
    }

    /// What is wrong with an answer: every point of each arc is on both surfaces, beside the touch
    /// to the resolution, one arc runs out at the net's side by each of the four arms, and inside it
    /// no arc ends alone: the ends at the touch, and at the seam where one crosses it, come in pairs.
    fn wrong(self, t: &Traced) -> Option<String> {
        let mut ends: Vec<Point3> = Vec::new();
        let (on, _) = self.pair();
        for b in &t.branches {
            let ps = b.curve.points();
            let (Some(&p), Some(&q)) = (ps.first(), ps.last()) else {
                return Some("no points".into());
            };
            ends.extend([p, q].map(Point3::from));
            let d = b.curve.domain();
            for i in 0..=400_u32 {
                let u = f64::from(i) / 400.0;
                let p = (b.curve).point(d.min() + u * (d.max() - d.min()), Approach::Above);
                let p = Point3::from(p.unwrap_or_else(|e| panic!("{e:?}")));
                let off = [&on[0], &on[1]].map(|s| {
                    let foot = s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new());
                    let foot = foot.unwrap_or_else(|e| panic!("{e:?}")).into_foot();
                    (s.point(foot.at) - p).length()
                });
                if off.iter().any(|&d| d > 1.1 * RES) {
                    return Some(format!("{off:?} off the surfaces at {p:?}"));
                }
            }
        }
        // the arms: up and down the cylinder's circle at the touch, and either way along it
        let arms = |p: &Point3| {
            let up = p.x.abs() < 0.1 && p.z.abs() > 0.4;
            let along = p.x.abs() > 0.5;
            [
                up && p.z > 0.0,
                up && p.z < 0.0,
                along && p.x > 0.0,
                along && p.x < 0.0,
            ]
        };
        let by = [0, 1, 2, 3].map(|k| ends.iter().filter(|p| arms(p)[k]).count());
        if by != [1; 4] {
            return Some(format!("{by:?} arcs by the arms: {ends:?}"));
        }
        let near = |p: &Point3| {
            ends.iter()
                .filter(|q| (**q - *p).length() < 4.0 * RES)
                .count()
        };
        let alone = |p: &&Point3| arms(p) == [false; 4] && near(p) % 2 != 0;
        ends.iter()
            .find(alone)
            .map(|p| format!("an arc ends alone at {p:?}"))
    }
}

/// The rows of a table that are not right, under both proof modes, each with what is wrong.
fn not_right(rows: impl Iterator<Item = Bent>) -> Vec<(Bent, String)> {
    let mut bad = Vec::new();
    for bent in rows {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let said = match bent.met(proofs, &mut Budget::unlimited(), &Stop::new()) {
                Ok(t) => bent.wrong(&t),
                Err(e) => Some(format!("refused: {e:?}")),
            };
            bad.extend(said.map(|w| (bent, format!("{proofs:?} {bent:?}: {w:.300}"))));
        }
    }
    bad
}

/// The net at a slope of 1 in 4 and of 1 in 1, the line `a = t x` leaving the seam slowly and fast,
/// the net over the cylinder and under it by what a fitted one is off, and a knot line of the net
/// beside the touch or none: the last span to the touch crosses the knot line, or comes to the seam from
/// its other side.
#[test]
fn two_curves_that_cross_on_a_seam_are_four_arcs() {
    let rows = [0.25, 1.0].into_iter().flat_map(|s| {
        [0.01, 0.125, -0.25].into_iter().flat_map(move |t| {
            [1e-7, -1e-7, 1e-6]
                .into_iter()
                .flat_map(move |g| [None, Some(1e-3)].map(move |knot| Bent { s, t, g, knot }))
        })
    });
    let bad: Vec<String> = not_right(rows).into_iter().map(|(_, w)| w).collect();
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// At a slope of 1 in 20 the surfaces are within the resolution of each other far along the seam.
/// Where a curve crosses it there, 9e-3 from the touch and more, the crossing is not decided and the
/// touch is refused by name; every other row is right, and none is answered wrong.
#[test]
fn two_curves_that_cross_slowly_are_four_arcs_or_refused_at_the_touch() {
    let rows = [0.0, 0.01, -0.025, 0.05, 0.125].into_iter().flat_map(|t| {
        [1e-7, -1e-7].map(|g| Bent {
            s: 0.05,
            t,
            g,
            knot: None,
        })
    });
    let far = |b: &Bent| b.t.abs() < 0.03 && b.t * b.g >= 0.0;
    let bad: Vec<String> = (not_right(rows).into_iter())
        .filter(|(b, w)| !(far(b) && w.contains("refused: NodeArms")))
        .map(|(_, w)| w)
        .collect();
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A touch told of has a disc four times as wide as the least, where the surfaces are proved within
/// the resolution over it: with the net 1e-8 over the cylinder at a slope of 1 in 4 they are, by
/// 1e-8 + 0.25 x a. Another touch told inside twice such a disc leaves it a narrower one, wherever in
/// the list it stands, and so does a disc past what a vertex can hold in its accuracy.
#[test]
fn a_touch_told_of_has_a_wide_disc_where_there_is_room() {
    let bent = |s: f64, g: f64| Bent {
        s,
        t: 0.1,
        g,
        knot: None,
    };
    let held = |b: Bent, others: Option<&[Point3]>| {
        let t = b.end(others, &mut Budget::unlimited(), &Stop::new());
        let t = t.unwrap_or_else(|e| panic!("{e:?}"));
        t.unwrap_or_else(|| panic!("no end: {b:?}")).held
    };
    let b = bent(0.25, 1e-8);
    let (least, wide) = (held(b, None), held(b, Some(&[])));
    assert!((3.5..4.5).contains(&(wide / least)), "{least} {wide}");
    let at = |x: f64| Point3::new(x, 1.0, 0.0);
    // the touch itself, however often, and one farther off are no hindrance
    for others in [vec![at(0.0)], vec![at(0.0), at(2.1 * wide)]] {
        assert_eq!(held(b, Some(&others)).to_bits(), wide.to_bits());
    }
    let near = at(1.5 * wide);
    let two =
        [vec![near, at(0.0), at(0.5)], vec![at(0.5), at(0.0), near]].map(|o| held(b, Some(&o)));
    assert_eq!(two[0].to_bits(), two[1].to_bits());
    assert!((1.7..2.3).contains(&(two[0] / least)), "{least} {two:?}");
    // the least disc of the slope of 1 in 20 is 3e-3 or so wide: four times that is past 1e-2
    let flat = bent(0.05, 1e-7);
    let (least, wide) = (held(flat, None), held(flat, Some(&[])));
    assert!(
        4.0 * least > 1e-2 && wide < 1e-2 && wide >= least,
        "{least} {wide}"
    );
}

/// Each disc tried is paid for before it is read: with all it takes the answer is the same, with any
/// less it is refused for that, and a stop is a stop.
#[test]
fn the_discs_of_a_touch_told_of_are_counted() {
    for (s, g) in [(0.25, 1e-8), (0.05, 1e-7), (1.0, 1e-6)] {
        let bent = Bent {
            s,
            t: 0.1,
            g,
            knot: Some(0.0),
        };
        let others = [Point3::new(0.0, 1.0, 0.0), Point3::new(0.4, 1.0, 0.0)];
        let ask = |budget: &mut Budget, stop: &Stop| bent.end(Some(&others), budget, stop);
        let mut all = Budget::unlimited();
        let whole = ask(&mut all, &Stop::new());
        assert!(matches!(whole, Ok(Some(_))), "{bent:?}: {whole:?}");
        assert!(all.used() > 4, "{bent:?}: {}", all.used());
        let exact = ask(&mut Budget::new(all.used()), &Stop::new());
        assert_eq!(format!("{exact:?}"), format!("{whole:?}"));
        for less in 0..all.used() {
            let short = ask(&mut Budget::new(less), &Stop::new());
            assert!(
                matches!(short, Err(SsiError::Budget(_))),
                "{less}: {short:?}"
            );
        }
        let halt = Stop::new();
        halt.set();
        let halted = ask(&mut Budget::unlimited(), &halt);
        assert!(matches!(halted, Err(SsiError::Stopped)), "{halted:?}");
    }
}

/// Asked with the net first the answer is as right, and has as many arcs.
#[test]
fn two_curves_on_a_seam_are_four_arcs_in_either_order() {
    for (t, g) in [(0.125, 1e-7), (0.125, -1e-7), (-0.25, 1e-7)] {
        let bent = Bent {
            s: 0.25,
            t,
            g,
            knot: Some(1e-3),
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let [one, other] = [false, true].map(|swap| {
                let got = bent.met_as(proofs, swap, &mut Budget::unlimited(), &Stop::new());
                let got = got.unwrap_or_else(|e| panic!("{proofs:?} {bent:?} {swap}: {e:?}"));
                assert_eq!(bent.wrong(&got), None, "{proofs:?} {bent:?} {swap}");
                got.branches.len()
            });
            assert_eq!(one, other, "{proofs:?} {bent:?}");
        }
    }
}
