// Written for solidcorex. Apache-2.0.
//! The passes a face's loops make of a pole: which collapsed side of the surface each collapsed
//! edge runs along, and which boundary uses it stands between (PF7889).
//!
//! A loop may pass one pole more than once (a ball cut through its pole keeps a pass either side
//! of its seam). The passes are of one pole where they run along one collapsed side of the surface,
//! read from the side itself and never from how near two lines of the chart are: a horn torus has
//! two sides at one point, and they stay two however its chart is moved or scaled.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeUse, UseGeom, VertexId};
use scx_curve::Curve2;
use scx_num::eft::exact_product;
use scx_num::frame::Sense;
use scx_nurbs_surface::Boundary;
use scx_surface::Surface;

use super::Piece;

/// A collapsed side of a surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum PoleSide {
    /// The line at the pole of this place in [`Surface::pole_lines`].
    Closed(usize),
    /// A side of a net that is one point.
    Net(Boundary),
}

/// The coordinate the whole of `curve` holds, in its stored numbers: whether it is `u`, and its
/// value. `None` for a curve that moves in both, by however little, or in neither.
///
/// A rational curve is the quotient of its stored numerators and weights, so equal control
/// coordinates `k` do not hold it: each numerator must be `k` times its weight exactly. One rounded
/// is not shown to be held (weights 1, 1.5, 1 at `k = 1 + 2^-52` leave `k` by a fifth of that).
fn held(curve: &Curve2) -> Option<(bool, f64)> {
    let (u, v) = match curve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            ((d.x == 0.0).then_some(o.x), (d.y == 0.0).then_some(o.y))
        }
        Curve2::Nurbs(n) => {
            let all = |k: usize| {
                let mut at = n.points().iter().map(|p| p.get(k).copied());
                let first = at.next().flatten()?;
                let exact = || {
                    let rational = n.weights().zip(n.weighted_points());
                    rational.is_none_or(|(w, q)| {
                        w.len() == q.len()
                            && w.iter().zip(q).all(|(&w, q)| {
                                q.get(k).is_some_and(|&q| exact_product(w, first, q))
                            })
                    })
                };
                (at.all(|x| x == Some(first)) && exact()).then_some(first)
            };
            (all(0), all(1))
        }
        _ => return None,
    };
    match (u, v) {
        (Some(u), None) => Some((true, u)),
        (None, Some(v)) => Some((false, v)),
        _ => None,
    }
}

/// The collapsed side of `surface` the use `u` of a collapsed edge runs along; `None` where that
/// is not shown.
///
/// A ball's two poles are two points and a cone has one, so at one vertex a line of constant `v`
/// is that pole's: this names the pass of a valid edge, and shows nothing of the edge's lift. A net's side is the end of its range the pcurve holds, exactly, the side being
/// one point; a revolution's is the pole at that very `v`. A torus's one pole stands at both ends
/// of its `v` and is never named.
pub(super) fn pole_side(surface: &Surface, u: &EdgeUse) -> Option<PoleSide> {
    let UseGeom::Pcurve { curve, .. } = &u.geom else {
        return None;
    };
    let (of_u, at) = held(curve)?;
    let lines = || surface.pole_lines().into_iter().flatten().enumerate();
    match surface {
        Surface::Sphere(_) | Surface::Cone(_) if !of_u => lines()
            .min_by(|(_, p), (_, q)| (p.v - at).abs().total_cmp(&(q.v - at).abs()))
            .map(|(i, _)| PoleSide::Closed(i)),
        Surface::Procedural(_) if !of_u => lines()
            .find(|(_, p)| p.v == at)
            .map(|(i, _)| PoleSide::Closed(i)),
        Surface::Nurbs(n) => {
            let d = n.domain();
            let sides = if of_u {
                [(d.x_min(), Boundary::UMin), (d.x_max(), Boundary::UMax)]
            } else {
                [(d.y_min(), Boundary::VMin), (d.y_max(), Boundary::VMax)]
            };
            sides
                .into_iter()
                .find(|&(end, side)| end == at && surface.collapsed_side(side))
                .map(|(_, side)| PoleSide::Net(side))
        }
        _ => None,
    }
}

/// A use of an edge.
type Use = (EdgeId, Sense);

/// A use as a map's key: its edge, and whether it runs forward.
type Key = (EdgeId, bool);

fn key((edge, sense): Use) -> Key {
    (edge, sense == Sense::Forward)
}

/// The collapsed edges a face's loops use.
#[derive(Debug, Default)]
pub(super) struct Poles {
    /// The first at each vertex.
    first: BTreeMap<VertexId, Use>,
    /// Each by the use of a curve edge before it in its loop, and by the one after it.
    after: BTreeMap<Key, Use>,
    before: BTreeMap<Key, Use>,
    /// The vertex of each.
    at: BTreeMap<EdgeId, VertexId>,
}

impl Poles {
    /// The collapsed edges of `loops` on `surface`; `None` where two at one vertex are not shown
    /// to run along one side of it.
    // perf: the side is read only at a vertex two collapsed edges share.
    pub(super) fn of(surface: &Surface, loops: &[Vec<(Piece, Sense, &EdgeUse)>]) -> Option<Self> {
        let mut out = Self::default();
        let mut uses: BTreeMap<VertexId, &EdgeUse> = BTreeMap::new();
        for l in loops {
            for (i, (p, s, u)) in l.iter().enumerate() {
                if p.t.is_some() {
                    continue;
                }
                let v = p.ends[0];
                if let Some(one) = uses.insert(v, u) {
                    let (a, b) = (pole_side(surface, one)?, pole_side(surface, u)?);
                    if a != b {
                        return None;
                    }
                }
                let pass = (p.edge, *s);
                out.first.entry(v).or_insert(pass);
                out.at.insert(p.edge, v);
                let curve = |x: &&(Piece, Sense, &EdgeUse)| x.0.t.is_some();
                let (head, tail) = l.split_at(i);
                if let Some((q, t, _)) = head.iter().rev().chain(tail.iter().rev()).find(curve) {
                    out.after.insert(key((q.edge, *t)), pass);
                }
                if let Some((q, t, _)) = tail.iter().chain(head).find(curve) {
                    out.before.insert(key((q.edge, *t)), pass);
                }
            }
        }
        Some(out)
    }

    /// Whether a collapsed edge stands at `v`.
    pub(super) fn stands_at(&self, v: VertexId) -> bool {
        self.first.contains_key(&v)
    }

    /// The vertex of the collapsed edge `e`.
    pub(super) fn vertex(&self, e: EdgeId) -> Option<VertexId> {
        self.at.get(&e).copied()
    }

    /// The collapsed edge a cycle passes at `v` between the uses `arrives` and `leaves`: the one
    /// the face's loop has beside either of them, so a pass no cut reaches keeps its own edge and
    /// a cut one's parts are both its. Between two cuts neither use names a pass; by convention it
    /// is the vertex's first, which such a pass's edge then gives as its origin.
    pub(super) fn pass(&self, v: VertexId, arrives: Use, leaves: Use) -> Option<Use> {
        let first = self.first.get(&v)?;
        let own = |u: Option<&Use>| u.copied().filter(|u| self.vertex(u.0) == Some(v));
        own(self.after.get(&key(arrives)))
            .or_else(|| own(self.before.get(&key(leaves))))
            .or(Some(*first))
    }
}

#[cfg(test)]
mod tests {
    use super::{PoleSide, pole_side};
    use scx_brep::{EdgeId, EdgeUse, UseGeom};
    use scx_curve::{Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Boundary, Net, NurbsSurface};
    use scx_surface::{Sphere, Surface, Torus};
    use std::sync::Arc;

    fn pass(curve: Curve2) -> EdgeUse {
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve { curve, interval },
        )
    }

    fn line(a: [f64; 2], b: [f64; 2]) -> EdgeUse {
        let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
        pass(Curve2::Line(Line2::through(at(a), at(b)).unwrap()))
    }

    /// A net whose two ends in `v`, `lo` and `hi`, or in `u` where `turned`, are one point, as a
    /// horn torus's are.
    fn pinched(lo: f64, hi: f64, turned: bool) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
        let (p, l, r) = ([1.0, 2.0, 3.0], [2.0, 2.0, 5.0], [1.0, 4.0, 5.0]);
        let net = if turned {
            let points = Net::new(3, 2, vec![p, p, l, r, p, p]).unwrap();
            NurbsSurface::new(across, along, points, None)
        } else {
            let points = Net::new(2, 3, vec![p, l, p, p, r, p]).unwrap();
            NurbsSurface::new(along, across, points, None)
        };
        Surface::Nurbs(Arc::new(net.unwrap()))
    }

    /// Two collapsed sides at one point are two, however the chart is moved or scaled: the lines
    /// 1e10 and 1e10 + 1 are 1e-10 of their size apart.
    #[test]
    fn two_sides_at_one_point_are_two_in_every_chart() {
        for (lo, hi) in [(0.0, 1.0), (1e10, 1e10 + 1.0), (-3e-12, 2e-12), (5.0, 5e9)] {
            for (turned, sides) in [
                (false, [Boundary::VMin, Boundary::VMax]),
                (true, [Boundary::UMin, Boundary::UMax]),
            ] {
                let s = pinched(lo, hi, turned);
                let along = |c: f64, from: f64, to: f64| {
                    if turned {
                        line([c, from], [c, to])
                    } else {
                        line([from, c], [to, c])
                    }
                };
                let what = format!("{lo} to {hi}, turned {turned}");
                for (c, side) in [(lo, sides[0]), (hi, sides[1])] {
                    for (from, to) in [(0.0, 0.25), (1.0, 0.25)] {
                        let got = pole_side(&s, &along(c, from, to));
                        assert_eq!(got, Some(PoleSide::Net(side)), "{what}");
                    }
                }
                assert_eq!(
                    pole_side(&s, &along(lo.midpoint(hi), 0.0, 1.0)),
                    None,
                    "{what}"
                );
            }
        }
    }

    /// A pcurve on the side at its ends and its middle, off it between; and one that is a point.
    #[test]
    fn a_curve_that_leaves_the_side_names_none() {
        let s = pinched(0.0, 1.0, false);
        let curve = |v: [f64; 4]| {
            let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let points = [0.0, 0.25, 0.75, 1.0]
                .into_iter()
                .zip(v)
                .map(<[f64; 2]>::from);
            let c = NurbsCurve::<2>::new(k, points.collect(), None).unwrap();
            assert_eq!(c.point(0.5, Approach::Above).unwrap()[1], 0.0);
            pass(Curve2::Nurbs(Arc::new(c)))
        };
        assert_eq!(pole_side(&s, &curve([0.0, 0.01, -0.01, 0.0])), None);
        assert_eq!(
            pole_side(&s, &curve([0.0; 4])),
            Some(PoleSide::Net(Boundary::VMin))
        );
        let at = UseGeom::Point(Point2::new(0.5, 0.0));
        let point = EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, at);
        assert_eq!(pole_side(&s, &point), None);
    }

    /// A rational pcurve with every `v` control at `k`. At `k = 1` its numerators are exact and it
    /// holds the side; at `k = 1 + 2^-52` the middle one is rounded, and it leaves it.
    #[test]
    fn a_rational_curve_holds_a_side_only_by_exact_numerators() {
        let along = |k: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, k], [0.5, k], [1.0, k]];
            let c = NurbsCurve::<2>::new(knots, points, Some(vec![1.0, 1.5, 1.0])).unwrap();
            pass(Curve2::Nurbs(Arc::new(c)))
        };
        for (k, side) in [
            (1.0, Some(PoleSide::Net(Boundary::VMin))),
            (1.0 + f64::EPSILON, None),
        ] {
            let s = pinched(k, 2.0, false);
            assert_eq!(pole_side(&s, &along(k)), side, "{k:e}");
            let held = Some(PoleSide::Net(Boundary::VMin));
            assert_eq!(pole_side(&s, &line([0.0, k], [1.0, k])), held, "{k:e}");
        }
    }

    /// A ball's two poles by the line's own side; a horn torus's one, at both ends of `v`, never.
    #[test]
    fn a_ball_names_its_poles_and_a_horn_torus_none() {
        let two = Length::from_mm(2.0);
        let ball = Surface::Sphere(Sphere::new(Frame::WORLD, two, Sense::Forward).unwrap());
        let horn = Surface::Torus(Torus::horn(Frame::WORLD, two, Sense::Forward).unwrap());
        for (i, v) in [0.0, 1.0].into_iter().enumerate() {
            let at = ball.pole_lines()[i].unwrap().v;
            let got = pole_side(&ball, &line([0.0, v], [1.0, v]));
            assert_eq!(got, Some(PoleSide::Closed(i)));
            assert_eq!(at, v);
            assert_eq!(pole_side(&ball, &line([0.0, v], [1.0, v + 1e-12])), None);
        }
        for v in [-0.5, 0.5, 1.5] {
            assert_eq!(pole_side(&horn, &line([0.0, v], [1.0, v])), None);
        }
    }
}
