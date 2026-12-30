// Written for solidcorex. Apache-2.0.
//! How far the crossing of two walls runs beside a node where they are also tangent (#652): read off
//! a trace, and noted at the vertices its sections end at.
//!
//! Each walk calls `look` before each thing it looks at, a miss too: the Boolean pays a unit and
//! polls its stop there.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_brep::{CrossingRun, CrossingRuns};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_ssi::general::{CurveBound, End, Ends, NodeKind, Traced};
use scx_surface::Cylinder;

use crate::error::BooleanError;

/// The part of a crossing that the node holds. The ball contains the traced spans,
/// and the certificate places their true points within `bound` of those spans.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct NodeRun {
    at: Point3,
    radius: f64,
    bound: f64,
}

impl NodeRun {
    /// As in scx-local's replace: the farthest a true point can stand from the
    /// vertex at `p`. A vertex outside the node ball cannot claim the run.
    pub(crate) fn reach(self, p: Point3) -> Option<f64> {
        let d = p.distance(self.at);
        (d <= self.radius).then_some((d + self.radius + self.bound) * (1.0 + 16.0 * f64::EPSILON))
    }
}

/// Whether the trace `t` has a crossing node, and if so whether samples were read for one of its
/// branches. A look for each node and each branch read.
pub(crate) fn read_at_crossing(
    t: &Traced,
    look: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<Option<bool>, BooleanError> {
    let mut crossing = false;
    for n in &t.nodes {
        look()?;
        if n.kind == NodeKind::Crossing {
            crossing = true;
            break;
        }
    }
    if !crossing {
        return Ok(None);
    }
    for b in &t.branches {
        look()?;
        if b.certificate.read.is_some() {
            return Ok(Some(true));
        }
    }
    Ok(Some(false))
}

/// The runs at the crossing nodes of `t`: only bounds of the intersection itself at an actual
/// crossing node. A sampled span's reading and a bound to the two walls alone cannot place it.
/// A look for each branch, a closed one too, and for each end of an open one, at a node or not.
pub(crate) fn at_nodes(
    t: &Traced,
    look: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<Vec<NodeRun>, BooleanError> {
    let mut out = Vec::new();
    for b in &t.branches {
        look()?;
        let Ends::Open { start, end } = b.ends else {
            continue;
        };
        for end in [start, end] {
            look()?;
            let End::Node(node) = end else { continue };
            let c = &b.certificate;
            let (CurveBound::ToIntersection(bound), Some(away), None) = (c.curve, c.away, c.read)
            else {
                continue;
            };
            let node = t.nodes.get(node);
            let Some(node) = node.filter(|n| n.kind == NodeKind::Crossing) else {
                continue;
            };
            // At most two balls, one about each end's node.
            let ball = (away.balls.into_iter().flatten()).find(|b| b.0 == node.point);
            if let Some((at, r)) = ball {
                out.push(NodeRun {
                    at,
                    radius: r.mm(),
                    bound: bound.mm(),
                });
            }
        }
    }
    Ok(out)
}

/// A section of two cylinder walls whose crossing has runs at nodes: the walls, the vertices it ends
/// at, and those runs.
pub(crate) struct Ended<'a, V> {
    pub(crate) walls: [Cylinder; 2],
    pub(crate) ends: [Option<(V, Point3)>; 2],
    pub(crate) runs: &'a [NodeRun],
}

/// The runs each vertex has once those of `sections` over `zone` are noted, beside those `had` of it
/// already; only the vertices that get one. `resolve` reads a section, `None` where it is no such
/// crossing. A run within the resolution is none.
///
/// A look for each section, before it is resolved, for each run looked at for an end of it, one that is not at the vertex
/// too, and for each run a vertex had.
pub(crate) fn noted<'a, S, V: Copy + Ord>(
    sections: impl IntoIterator<Item = S>,
    mut resolve: impl FnMut(S) -> Option<Ended<'a, V>>,
    had: impl Fn(V) -> &'a [CrossingRun],
    zone: f64,
    look: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<BTreeMap<V, CrossingRuns>, BooleanError> {
    let mut out = BTreeMap::new();
    for s in sections {
        look()?;
        let Some(s) = resolve(s) else { continue };
        for (v, at) in s.ends.into_iter().flatten() {
            let mut reach = 0.0_f64;
            for r in s.runs {
                look()?;
                reach = reach.max(r.reach(at).unwrap_or(0.0));
            }
            if reach > zone
                && let Some(run) = CrossingRun::new(at, s.walls, Length::from_mm(reach))
            {
                match out.entry(v) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => e.insert(listed(had(v), look)?),
                }
                .note(run);
            }
        }
    }
    Ok(out)
}

/// The runs `had` with those of `more` that are of the point `at`; `None` where none is. A look for
/// each run of either.
pub(crate) fn joined(
    had: &[CrossingRun],
    more: &[CrossingRun],
    at: Point3,
    look: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<Option<CrossingRuns>, BooleanError> {
    let mut out = None;
    for &run in more {
        look()?;
        if run.at() == at {
            if out.is_none() {
                out = Some(listed(had, look)?);
            }
            if let Some(runs) = &mut out {
                runs.note(run);
            }
        }
    }
    Ok(out)
}

fn listed(
    had: &[CrossingRun],
    look: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<CrossingRuns, BooleanError> {
    let mut out = CrossingRuns::default();
    for &run in had {
        look()?;
        out.note(run);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Accuracy, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_ssi::general::{Away, Node, Reading, intersect};
    use scx_surface::{Plane, Surface};

    use super::*;

    const AT: Point3 = Point3::new(0.0, 15.0, 0.0);

    /// Every look of `walk` ends it: a stop set at the k-th look, for each k, comes back with no
    /// answer after exactly k, and `walk` takes `looks` of them when nothing stops it.
    fn every_look_ends_it<T>(
        looks: usize,
        walk: impl Fn(&mut dyn FnMut() -> Result<(), BooleanError>) -> Result<T, BooleanError>,
    ) -> T {
        for k in 1..=looks {
            let mut n = 0;
            let got = walk(&mut || {
                n += 1;
                if n == k {
                    Err(BooleanError::Cancelled)
                } else {
                    Ok(())
                }
            });
            assert!(matches!(got, Err(BooleanError::Cancelled)), "{k}");
            assert_eq!(n, k);
        }
        let mut n = 0;
        let got = walk(&mut || {
            n += 1;
            Ok(())
        });
        assert_eq!(n, looks);
        got.unwrap()
    }

    fn wall(y: f64, z: Vec3, x: Vec3, r: f64) -> Cylinder {
        let f = Frame::new(Point3::new(0.0, y, 0.0), z, x).unwrap();
        Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
    }

    fn drum_and_bore(r: f64) -> [Cylinder; 2] {
        [
            wall(0.0, Vec3::Z, Vec3::X, 15.0),
            wall(15.0 - r, Vec3::X, Vec3::Y, r),
        ]
    }

    /// #652. Forty closed branches, forty that end at no node, and the crossing at the end of the last:
    /// each branch and each end is a look, and a stop at any of them ends the walk. So too for what
    /// tells whether there is a crossing and whether samples were read.
    #[test]
    fn the_walk_over_the_branch_ends_is_paid_to_the_last() {
        let plane = |z, x| Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, z, x).unwrap()));
        let unit = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let res = Resolution::DEFAULT;
        let acc = Accuracy::new(res.zone()).unwrap();
        let nets = [plane(Vec3::Z, Vec3::X), plane(Vec3::X, Vec3::Y)]
            .map(|s| Surface::from(s.to_nurbs(&unit).unwrap()));
        let mut t = intersect(
            &nets[0],
            &unit,
            &nets[1],
            &unit,
            [acc; 2],
            res,
            res.approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let mut b = t.branches[0].clone();
        b.ends = Ends::Open {
            start: End::Node(1),
            end: End::Node(1),
        };
        b.certificate.curve = CurveBound::ToIntersection(Length::from_mm(1e-6));
        b.certificate.read = None;
        let ball = Some((AT, Length::from_mm(1e-4)));
        b.certificate.away = Some(Away {
            within: Length::from_mm(1e-9),
            balls: [ball, None],
        });
        let node = |kind| Node {
            point: AT,
            uv: [Point2::ORIGIN; 2],
            kind,
            owed: None,
        };
        t.nodes = vec![node(NodeKind::Crossing), node(NodeKind::Tangent)];
        t.branches = vec![b; 81];
        for b in &mut t.branches[..40] {
            b.ends = Ends::Closed;
        }
        t.branches[80].ends = Ends::Open {
            start: End::Node(1),
            end: End::Node(0),
        };
        let got = every_look_ends_it(81 + 82, |mut look| at_nodes(&t, &mut look));
        let want = NodeRun {
            at: AT,
            radius: 1e-4,
            bound: 1e-6,
        };
        assert_eq!(got, [want]);

        let read = |t: &Traced, looks| {
            every_look_ends_it(looks, |mut look| read_at_crossing(t, &mut look))
        };
        assert_eq!(read(&t, 1 + 81), Some(false));
        t.nodes.reverse();
        t.branches[80].certificate.read = Some(Reading {
            curve: Length::ZERO,
            on_surface: [Length::ZERO; 2],
        });
        assert_eq!(read(&t, 2 + 81), Some(true));
        t.nodes.pop();
        assert_eq!(read(&t, 1), None);
    }

    /// #652. The section that has the run comes after forty that have none, its run after forty
    /// about other nodes, and the vertex had three already: each is a look, and a stop at any of them
    /// ends the walk with nothing noted.
    #[test]
    fn the_walk_over_the_sections_is_paid_to_the_last() {
        let run = |x: f64| NodeRun {
            at: Point3::new(x, 15.0, 0.0),
            radius: 1e-4,
            bound: 0.0,
        };
        let mut runs: Vec<_> = (1..=40).map(|i| run(f64::from(i))).collect();
        runs.push(run(0.0));
        let had = [4.0, 3.0, 2.0]
            .map(|r| CrossingRun::new(AT, drum_and_bore(r), Length::from_mm(2e-4)).unwrap());
        let last = || Ended {
            walls: drum_and_bore(5.0),
            ends: [None, Some((7, AT))],
            runs: &runs,
        };
        let walk = |mut look: &mut dyn FnMut() -> Result<(), BooleanError>| {
            let resolve = |i: i32| (i == 40).then(last);
            noted(0..=40, resolve, |_: i32| &had[..], 1e-5, &mut look)
        };
        // Paid before it is read: with a grant of `n` no more than `n` sections are resolved.
        for grant in [0, 1, 40] {
            let (mut budget, mut resolved) = (Budget::new(grant), 0);
            let resolve = |i: i32| {
                resolved += 1;
                (i == 40).then(last)
            };
            let got = noted(0..=40, resolve, |_: i32| &had[..], 1e-5, &mut || {
                Ok(budget.charge(1)?)
            });
            assert!(matches!(got, Err(BooleanError::Exhausted { .. })));
            assert_eq!(resolved, grant);
        }
        let got = every_look_ends_it(40 + 1 + 41 + 3, walk);
        assert_eq!(got.keys().copied().collect::<Vec<_>>(), [7]);
        let [first @ .., own] = got[&7].as_slice() else {
            unreachable!()
        };
        assert_eq!(first, had);
        assert_eq!(own.walls(), drum_and_bore(5.0));
        assert_eq!(Some(own.length().mm()), run(0.0).reach(AT));
    }

    /// #652. A joined vertex: forty runs of other points first, then the one that is at it.
    #[test]
    fn the_walk_over_a_joined_vertexs_runs_is_paid_to_the_last() {
        let of = |at, r| CrossingRun::new(at, drum_and_bore(r), Length::from_mm(2e-4)).unwrap();
        let had = [of(AT, 4.0), of(AT, 3.0)];
        let mut more: Vec<_> = (1..=40)
            .map(|i| of(Point3::new(f64::from(i), 15.0, 0.0), 5.0))
            .collect();
        let missed = every_look_ends_it(40, |mut look| joined(&had, &more, AT, &mut look));
        assert!(missed.is_none());
        more.push(of(AT, 5.0));
        let got = every_look_ends_it(43, |mut look| joined(&had, &more, AT, &mut look));
        assert_eq!(got.unwrap().as_slice(), [had[0], had[1], of(AT, 5.0)]);
    }
}
