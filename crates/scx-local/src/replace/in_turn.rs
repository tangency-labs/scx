// Written for solidcorex. Apache-2.0.
//! Two edges that share a corner, and whose new ends both stand the other way round (#4587).
//!
//! A bar's wall `w0` runs on into a slanted one `w1`, and its roof falls in a run `r1` to a level one `r2`.
//! Moved out together, `w0` and `r1` take the corner `w0 w1 r1` past the fold of `r1` and `r2`: the edge
//! of `w1` and `r1` closes, and from there on `w0` and `r2` meet instead ([`super::flip`]). The edge of the two walls,
//! from the floor up to that corner, then ends under `r2`. Read by where the three planes `w0`, `w1` and `r1`
//! meet, it seems to close as well, further on and far below the floor. That corner was gone by then.
//!
//! So of two such edges the one that closes first does, and the other one is asked again with its ends
//! where the first one leaves them. Where it runs the right way there, it never closed. Where it
//! still does not, it closes too, later and on what the first one leaves ([`super::onward`]), or, where that is not
//! told there, both stay refused as before.
//!
//! **When an edge closes** is told only where all four faces at it are planes, or nets that lie by one within the
//! tolerance, that keep their directions: then its corners go evenly along lines, and its length along itself is
//! linear in the part of the move. Two that close together, the other one no longer than the tolerance as the first
//! closes, are in no order that is told.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{FaceId, VertexId};
use scx_num::vector3d::{Point3, Vec3};

use super::flip::Flip;
use super::{LocalError, Work, absent};

/// An edge that closes on the way.
#[derive(Clone, Copy, Debug)]
pub(super) struct Closing {
    /// The way it ran, and how long it was.
    run: Vec3,
    long: f64,
    /// The part of the move at which it has no length.
    at: f64,
}

impl Closing {
    /// The edge from `was[0]` to `was[1]`, which the move takes to `now`; `None` where it does not turn round.
    fn of(was: [Point3; 2], now: [Point3; 2]) -> Option<Self> {
        let along = was[1] - was[0];
        let long = along.length();
        let run = along.normalized()?.as_vec();
        let left = (now[1] - now[0]).dot(run);
        (left < 0.0).then(|| Self {
            run,
            long,
            at: long / (long - left),
        })
    }

    /// Whether this one closes before `other`, which is longer than `tol` then.
    fn before(self, other: Self, tol: f64) -> bool {
        other.long * (1.0 - self.at / other.at) > tol
    }
}

impl Work<'_, '_> {
    /// Takes out of `flips` those that an earlier one at the same corner leaves no cause for (module docs).
    /// `vertices` are the corners' new places before any of them.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent; an entity the body lacks.
    pub(super) fn in_turn(
        &mut self,
        vertices: &BTreeMap<VertexId, Point3>,
        flips: &mut Vec<Flip>,
    ) -> Result<(), LocalError> {
        if flips.len() < 2 {
            return Ok(());
        }
        super::joints::turn(flips.len(), self.budget, self.stop)?;
        let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (i, flip) in flips.iter().enumerate() {
            for v in flip.ends {
                at.entry(v).or_default().push(i);
            }
        }
        at.retain(|_, all| all.len() > 1);
        let mut order: Vec<(usize, Closing)> = Vec::new();
        for i in at.values().flatten().copied().collect::<BTreeSet<_>>() {
            super::joints::turn(1, self.budget, self.stop)?;
            if let Some(flip) = flips.get(i)
                && let Some(closing) = self.closing(flip, vertices)?
            {
                order.push((i, closing));
            }
        }
        order.sort_by(|a, b| a.1.at.total_cmp(&b.1.at));
        let closes: BTreeMap<usize, Closing> = order.iter().copied().collect();
        let mut never: BTreeSet<usize> = BTreeSet::new();
        for (i, first) in order {
            let Some(flip) = flips.get(i).filter(|_| !never.contains(&i)) else {
                continue;
            };
            let beside = flip.ends.iter().filter_map(|v| at.get(v)).flatten();
            for &j in beside.filter(|&&j| j != i) {
                super::joints::turn(1, self.budget, self.stop)?;
                let (Some(other), Some(&then)) = (flips.get(j), closes.get(&j)) else {
                    continue;
                };
                if !first.before(then, self.tol) {
                    continue;
                }
                let place = |v: VertexId| {
                    if v == flip.ends[0] {
                        Some(flip.p)
                    } else if v == flip.ends[1] {
                        Some(flip.q)
                    } else {
                        self.stands(v, vertices)
                    }
                };
                let [a, b] = flip.leaves(other.edge, other.ends).map(place);
                if let (Some(a), Some(b)) = (a, b)
                    && (b - a).dot(then.run) > self.res.zone().mm()
                {
                    never.insert(j);
                }
            }
        }
        let mut i = 0;
        flips.retain(|_| {
            i += 1;
            !never.contains(&(i - 1))
        });
        Ok(())
    }

    /// Where the corner `v` stands: at its new place, or where it was.
    fn stands(&self, v: VertexId, vertices: &BTreeMap<VertexId, Point3>) -> Option<Point3> {
        let was = || self.body.vertex(v).map(scx_brep::Vertex::point);
        vertices.get(&v).copied().or_else(was)
    }

    /// When the edge of `flip` closes; `None` where a face at it is not flat or turns
    /// ([`Self::keeps_its_direction`]).
    pub(super) fn closing(
        &mut self,
        flip: &Flip,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Option<Closing>, LocalError> {
        let body = self.body;
        let edge = body
            .edge(flip.edge)
            .ok_or_else(|| absent(flip.edge.into()))?;
        let was = [edge.start().point(), edge.end().point()];
        let [Some(a), Some(b)] = flip.ends.map(|v| self.stands(v, vertices)) else {
            return Ok(None);
        };
        // As far as the corners go a face may turn by the tolerance.
        let reach = was[0].distance(was[1]) + was[0].distance(a) + was[1].distance(b);
        for f in edge.fins().map(|fin| fin.face).chain(flip.sides) {
            if !self.keeps_its_direction(f, reach)? {
                return Ok(None);
            }
        }
        Ok(Closing::of(was, [a, b]))
    }

    /// Whether face `f` is a plane, or a net that lies by one within the tolerance, and goes to one parallel to
    /// it, to the tolerance over `reach`.
    pub(super) fn keeps_its_direction(
        &mut self,
        f: FaceId,
        reach: f64,
    ) -> Result<bool, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let (Some(was), Some(now)) = (self.by_a_plane(face.surface())?, self.flat_side(f)?) else {
            return Ok(false);
        };
        let ((_, n), off) = was;
        let ((_, m), to) = now;
        Ok(off.max(to) <= self.tol && n.cross(m).length() * reach <= self.tol)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeId, FaceId, VertexId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use super::super::{LocalError, Work};
    use super::{Closing, Flip};

    fn edge(was: f64, now: f64) -> Option<Closing> {
        let to = |z| [Point3::ORIGIN, Point3::new(0.0, 0.0, z)];
        Closing::of(to(was), to(now))
    }

    /// The edges of the bar of #4587 along themselves: 2.697 to -12.377 and 7.5 to -6.474.
    #[test]
    fn the_order_is_that_of_the_closings() {
        let (run, upright) = (edge(2.697, -12.377).unwrap(), edge(7.5, -6.474).unwrap());
        assert!((run.at - 0.179).abs() < 1e-3 && (upright.at - 0.537).abs() < 1e-3);
        assert!(run.before(upright, 2e-5) && !upright.before(run, 2e-5));
    }

    /// An edge that keeps its way never closes; of two that close within the tolerance none is first.
    #[test]
    fn what_is_not_told_has_no_order() {
        assert!(edge(2.0, 1.0).is_none());
        let (one, two) = (edge(1.0, -1.0).unwrap(), edge(1.0, -0.999_99).unwrap());
        assert!(!one.before(two, 2e-5) && !two.before(one, 2e-5));
        assert!(one.before(two, 1e-6));
    }

    /// The bar of #4587: its wall y = 8 runs to x = 0 and then out to (10, 9.5), its roof z = 10 falls from x = -1 to 5
    /// at x = 1. Its corners once the wall and the falling run are both out by 1, where the planes meet.
    fn bar() -> (Brep, [FaceId; 2], BTreeMap<VertexId, Point3>) {
        let out = 7.25_f64.sqrt();
        let (high, low, bend) = ((out - 2.5) / 2.5, (out + 2.5) / 2.5, 20.0 / 3.0);
        // Each corner, and where it goes.
        let corners = [
            ([-15.0, 0.0, 0.0], None),
            ([10.0, 0.0, 0.0], None),
            ([10.0, 9.5, 0.0], None),
            ([0.0, 8.0, 0.0], Some([bend, 9.0, 0.0])),
            ([-15.0, 8.0, 0.0], Some([-15.0, 9.0, 0.0])),
            ([-15.0, 0.0, 10.0], None),
            ([-1.0, 0.0, 10.0], Some([high, 0.0, 10.0])),
            ([1.0, 0.0, 5.0], Some([low, 0.0, 5.0])),
            ([10.0, 0.0, 5.0], None),
            ([-15.0, 8.0, 10.0], Some([-15.0, 9.0, 10.0])),
            ([-1.0, 8.0, 10.0], Some([high, 9.0, 10.0])),
            ([0.0, 8.0, 7.5], Some([bend, 9.0, 7.5 + out - 2.5 * bend])),
            ([1.0, 8.15, 5.0], Some([low, 8.0 + 0.15 * low, 5.0])),
            ([10.0, 9.5, 5.0], None),
        ];
        let at = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
        let points: Vec<Point3> = corners.iter().map(|c| at(c.0)).collect();
        let loops = [
            vec![0, 4, 3, 2, 1],
            vec![0, 1, 8, 7, 6, 5],
            vec![0, 5, 9, 4],
            vec![1, 2, 13, 8],
            vec![4, 9, 10, 11, 3],
            vec![3, 11, 12, 13, 2],
            vec![5, 6, 10, 9],
            vec![6, 7, 12, 11, 10],
            vec![7, 8, 13, 12],
        ];
        let doc = Document::default();
        let made = scx_make::polyhedron(&points, &loops, &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().body;
        let facing = |n: Vec3| {
            let mut all = body.faces().filter(|f| {
                f.outward_flat()
                    .is_some_and(|(_, out)| (out - n).length() < 1e-9)
            });
            all.next().unwrap().id()
        };
        let moved = [facing(Vec3::Y), facing(Vec3::new(2.5, 0.0, 1.0) / out)];
        let places = body.vertices().filter_map(|v| {
            let of = corners
                .iter()
                .find(|c| at(c.0).distance(v.point()) < 1e-9)?;
            Some((v.id(), at(of.1?)))
        });
        let places = places.collect();
        (body, moved, places)
    }

    /// The flips of [`bar`] on `budget`, and what they cost.
    fn flips(budget: &mut Budget, stop: &Stop) -> Result<Vec<(EdgeId, [Point3; 2])>, LocalError> {
        let (body, moved, mut places) = bar();
        let doc = Document::default();
        let mut work = Work::new(&body, doc.resolution(), budget, stop);
        let mut changed = BTreeSet::new();
        for f in moved {
            let face = body.face(f).unwrap();
            let (Surface::Plane(p), (_, out)) = (face.surface(), face.outward_flat().unwrap())
            else {
                unreachable!("a polyhedron's face")
            };
            let (at, z, x) = (p.frame().origin(), p.frame().z(), p.frame().x());
            let to = Frame::new(at + out, z.as_vec(), x.as_vec()).unwrap();
            work.new.insert(f, Surface::Plane(Plane::new(to)));
            changed.extend(face.uses().map(|u| u.edge().id()));
        }
        let (none, curves) = (BTreeSet::new(), BTreeMap::new());
        let found = work.reshape(&changed, &changed, &mut places, &none, (&curves, None))?;
        let flips = found.flips.iter();
        Ok(flips.map(|f| (f.edge, [f.p, f.q])).collect())
    }

    /// The edge of the slanted wall and the falling run flips alone: the walls' upright edge ends under the level
    /// run then, 5 over the floor.
    #[test]
    fn the_upright_edge_never_closed() {
        let found = flips(&mut Budget::unlimited(), &Stop::new()).unwrap();
        let [(_, ends)] = found[..] else {
            panic!("one flip: {found:?}")
        };
        let low = (7.25_f64.sqrt() + 2.5) / 2.5;
        for x in [20.0 / 3.0, low] {
            let to = Point3::new(x, 9.0, 5.0);
            assert!(ends.iter().any(|p| p.distance(to) < 1e-9), "{ends:?}");
        }
    }

    /// The rule by itself, on the two flips as [`Work::reshape`] finds them: how many are left.
    fn in_turn(budget: &mut Budget, stop: &Stop) -> Result<usize, LocalError> {
        let (body, moved, places) = bar();
        let doc = Document::default();
        let mut work = Work::new(&body, doc.resolution(), budget, stop);
        for f in moved {
            let (Surface::Plane(p), (_, out)) = (
                body.face(f).unwrap().surface(),
                body.face(f).unwrap().outward_flat().unwrap(),
            ) else {
                unreachable!("a polyhedron's face")
            };
            let (at, z, x) = (p.frame().origin(), p.frame().z(), p.frame().x());
            let to = Frame::new(at + out, z.as_vec(), x.as_vec()).unwrap();
            work.new.insert(f, Surface::Plane(Plane::new(to)));
        }
        let corner = Point3::new(0.0, 8.0, 7.5);
        let low = (7.25_f64.sqrt() + 2.5) / 2.5;
        let on = [
            Point3::new(20.0 / 3.0, 9.0, 5.0),
            Point3::new(low, 9.0, 5.0),
        ];
        let flip = |far: Point3| {
            let edge = body.edges().find(|e| {
                let ends = [e.start().point(), e.end().point()];
                [corner, far]
                    .iter()
                    .all(|p| ends.iter().any(|q| q.distance(*p) < 1e-9))
            });
            let edge = edge.unwrap();
            let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let ends = [edge.start().id(), edge.end().id()];
            let round = ends.map(|v| {
                let at = super::super::flip::corner(&body, edge.id(), v, [fins[0], fins[1]]);
                at.unwrap().unwrap()
            });
            // `p` lies on the first of the edge's two faces.
            let (q, n) = super::super::flip::plane(work.surface_of(fins[0]).unwrap()).unwrap();
            let first = usize::from((on[0] - q).dot(n).abs() > 1e-9);
            Flip {
                edge: edge.id(),
                ends,
                wall_edges: round.map(|r| r.1),
                across_edges: round.map(|r| r.2),
                sides: round.map(|r| r.0),
                p: on[first],
                q: on[1 - first],
                curve: None,
                stop: None,
            }
        };
        let mut two = vec![
            flip(Point3::new(0.0, 8.0, 0.0)),
            flip(Point3::new(1.0, 8.15, 5.0)),
        ];
        let real = two[1].edge;
        work.in_turn(&places, &mut two)?;
        assert!(two.iter().any(|f| f.edge == real));
        Ok(two.len())
    }

    /// The rule pays and hears the stop itself, whatever is read before and after it.
    #[test]
    fn the_order_is_paid_for() {
        let mut all = Budget::unlimited();
        assert_eq!(in_turn(&mut all, &Stop::new()).unwrap(), 1);
        assert!(all.used() > 0);
        for grant in 0..all.used() {
            let got = in_turn(&mut Budget::new(grant), &Stop::new());
            assert!(matches!(&got, Err(e) if e.spent()), "{grant}: {got:?}");
        }
        let stop = Stop::new();
        stop.set();
        let got = in_turn(&mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(LocalError::Stopped)), "{got:?}");
    }

    /// Every grant short of the whole cost ends as that, and a stop that is set is heard.
    #[test]
    fn a_short_grant_is_no_answer() {
        let mut all = Budget::unlimited();
        flips(&mut all, &Stop::new()).unwrap();
        assert!(all.used() > 0);
        for grant in 0..all.used() {
            let got = flips(&mut Budget::new(grant), &Stop::new());
            assert!(matches!(&got, Err(e) if e.spent()), "{grant}: {got:?}");
        }
        assert!(flips(&mut Budget::new(all.used()), &Stop::new()).is_ok());
        let stop = Stop::new();
        stop.set();
        let got = flips(&mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(LocalError::Stopped)), "{got:?}");
    }
}
