// Written for solidcorex. Apache-2.0.
//! The ring a rail in arcs leaves of a face (rows `PF4803`, `PF7192`, `PF7553`), read as a whole
//! before any of it changes: which vertices become one, where each side is cut at the other's, which
//! old piece takes each new piece's place, and whether every one of them is held by the faces that
//! receive it. [`Insert::arc_ring`](super::Insert::arc_ring) then does what the [`Taken`] says, or
//! leaves the face as it is.

use core::f64::consts::TAU;

use scx_brep::{Draft, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Circle, Curve, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::pcurve_of;

use super::{InsertError, along_within, inside, invert_on, round_holds, same_circle};

/// A ring that goes: what is done to it, in this order.
#[derive(Debug, Default, PartialEq)]
pub(super) struct Taken {
    /// The vertices that become one: the one kept, then the one gone.
    pub(super) merges: Vec<[VertexId; 2]>,
    /// The edges cut.
    pub(super) cuts: Vec<Cuts>,
    /// Each new piece with the old one that takes its place.
    pub(super) pairs: Vec<[Piece; 2]>,
}

/// Where an edge is cut: its parameters, increasing, each with the vertex the cut is made.
#[derive(Debug, PartialEq)]
pub(super) struct Cuts {
    pub(super) edge: EdgeId,
    pub(super) at: Vec<(f64, VertexId)>,
}

/// The `nth` piece of an edge from its start, `0` where it is not cut.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Piece {
    pub(super) edge: EdgeId,
    pub(super) nth: usize,
}

/// Whether two stretches, a new edge's and an old one's, are proved not to be one edge.
pub(super) type Apart<'a> =
    dyn Fn([(EdgeId, Extent1d); 2], &mut Budget) -> Result<bool, InsertError> + 'a;

/// What the ring `face` is read with.
pub(super) struct RingReader<'a> {
    pub(super) draft: &'a Draft,
    pub(super) face: FaceId,
    /// Of two vertices that become one, the one kept, then the one gone.
    pub(super) survivor: &'a dyn Fn([VertexId; 2]) -> [VertexId; 2],
    pub(super) apart: &'a Apart<'a>,
    pub(super) reach: f64,
    pub(super) res: Resolution,
    pub(super) stop: &'a Stop,
}

/// How a face's two sides are told to be a ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Told {
    /// The arcs of one circle, each side once round it, in closed form: they are one curve.
    Circle,
    /// The face's two loops, of any curves: one curve only where their pieces are proved so.
    Loops,
}

/// An edge of the ring and where the other side cuts it.
struct Arc<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    over: Extent1d,
    ends: [VertexId; 2],
    cuts: Vec<(f64, VertexId)>,
}

/// A stretch of an [`Arc`] between two of its cuts.
struct Stretch<'a> {
    piece: Piece,
    curve: &'a Curve,
    over: Extent1d,
    /// In order of their ids.
    ends: [VertexId; 2],
}

impl<'a> RingReader<'a> {
    /// What is done to the ring between the edges `new` and `old`; `None` where the face stays: it
    /// is no ring of no width, or an old piece is not proved to be held by a face it is put on
    /// ([`round_holds`], row `PF7192`). Each piece is asked of every face its own new piece bounds,
    /// as the edges will be cut: an old arc the round's vertices part goes on several of them.
    ///
    /// # Errors
    ///
    /// Arcs of one circle whose pieces do not match one for one: [`InsertError::Ring`]. Other curves
    /// not decided to be one: [`InsertError::OneCurve`].
    // perf: a projection per vertex left inside the other side, a curve-to-surface gap per piece and
    // face it goes on, and a curve-to-curve gap per piece (each way beside a rail that is no circle)
    pub(super) fn read(
        &self,
        new: &[EdgeId],
        old: &[EdgeId],
        budget: &mut Budget,
    ) -> Result<Option<Taken>, InsertError> {
        let (Some(mut a), Some(mut b)) = (self.arcs(new), self.arcs(old)) else {
            return Ok(None);
        };
        let Some(told) = self.told(&a, &b, budget)? else {
            return Ok(None);
        };
        // sides told to be one curve that do not match are refused, any others are no ring
        let unmatched = || match told {
            Told::Circle => Err(InsertError::Ring { face: self.face }),
            Told::Loops => Ok(None),
        };
        let Some(merges) = self.merges(&mut a, &mut b) else {
            return unmatched();
        };
        if !(self.cut(&mut a, &b, budget)? && self.cut(&mut b, &a, budget)?) {
            return unmatched();
        }
        let (Some(news), Some(olds)) = (stretches(&a), stretches(&b)) else {
            return unmatched();
        };
        let Some(pairs) = self.pairs(&news, &olds, budget)? else {
            return unmatched();
        };
        for (n, o) in &pairs {
            for f in self.beside(n.piece.edge) {
                if !self.holds(f, o, budget)? {
                    return Ok(None);
                }
            }
        }
        let mut open = false;
        for (n, o) in &pairs {
            if (self.apart)([(o.piece.edge, o.over), (n.piece.edge, n.over)], budget)? {
                return unmatched();
            }
            let mut ways = vec![(*o, *n)];
            if told == Told::Loops {
                ways.push((*n, *o));
            }
            for (on, x) in ways {
                match along_within(
                    (on.curve, &on.over),
                    (x.curve, &x.over),
                    self.reach,
                    budget,
                    self.stop,
                )? {
                    Some(true) => {}
                    Some(false) => return unmatched(),
                    None if told == Told::Circle => return unmatched(),
                    None => open = true,
                }
            }
        }
        if open {
            return Err(InsertError::OneCurve { face: self.face });
        }
        let pairs = pairs.iter().map(|(n, o)| [n.piece, o.piece]).collect();
        let cuts = a
            .into_iter()
            .chain(b)
            .filter(|x| !x.cuts.is_empty())
            .map(|x| Cuts {
                edge: x.edge,
                at: x.cuts,
            })
            .collect();
        Ok(Some(Taken {
            merges,
            cuts,
            pairs,
        }))
    }

    /// The edges `set` as they are; `None` where one has no curve.
    fn arcs(&self, set: &[EdgeId]) -> Option<Vec<Arc<'a>>> {
        set.iter()
            .map(|&edge| {
                let e = self.draft.edge(edge)?;
                let EdgeShape::Curve { curve, interval } = e.shape()? else {
                    return None;
                };
                Some(Arc {
                    edge,
                    curve,
                    over: *interval,
                    ends: e.ends(),
                    cuts: Vec::new(),
                })
            })
            .collect()
    }

    /// Whether the arcs `new` and `old` may each go once round one curve, within the reach, and by
    /// what: the arcs of one circle by their turn; any others (row `PF7553`: a G2 round's rail is a
    /// row of its net) as the two loops of the face, unless an arc's middle is in the box of none of
    /// the other loop's.
    fn told(
        &self,
        new: &[Arc<'_>],
        old: &[Arc<'_>],
        budget: &mut Budget,
    ) -> Result<Option<Told>, InsertError> {
        let circles = |set: &[Arc<'_>]| {
            set.iter()
                .map(|x| match x.curve {
                    Curve::Circle(c) => Some((*c, x.over)),
                    _ => None,
                })
                .collect::<Option<Vec<(Circle, Extent1d)>>>()
        };
        let count = (new.len() + old.len()) as u64;
        if let (Some(a), Some(b)) = (circles(new), circles(old)) {
            budget.charge(count)?;
            let Some((first, _)) = a.first().or_else(|| b.first()) else {
                return Ok(None);
            };
            let whole = |arcs: &[(Circle, Extent1d)]| {
                let turn = arcs.iter().map(|(_, i)| i.length()).sum::<f64>();
                !arcs.is_empty() && (turn - TAU).abs() * first.radius().mm() <= self.reach
            };
            let one = a
                .iter()
                .chain(&b)
                .all(|(c, _)| same_circle(first, c) <= self.reach);
            return Ok((one && whole(&a) && whole(&b)).then_some(Told::Circle));
        }
        let Some(rec) = self.draft.face(self.face).map(scx_brep::Face::record) else {
            return Ok(None);
        };
        let [l, m] = rec.loops.as_slice() else {
            return Ok(None);
        };
        let all = |l: &scx_brep::LoopRecord, set: &[Arc<'_>]| {
            l.uses.len() == set.len() && l.uses.iter().all(|u| set.iter().any(|x| x.edge == u.edge))
        };
        if !((all(l, new) && all(m, old)) || (all(l, old) && all(m, new))) {
            return Ok(None);
        }
        budget.charge(count)?;
        let near = |x: &Arc<'_>, by: &[Arc<'_>]| {
            let p = x.curve.point(x.over.mid());
            by.iter().any(|y| {
                let b = y.curve.enclose_over(y.over.min(), y.over.max());
                [(b.x, p.x), (b.y, p.y), (b.z, p.z)]
                    .iter()
                    .all(|(b, p)| b.lo - self.reach <= *p && *p <= b.hi + self.reach)
            })
        };
        let both = old.iter().all(|x| near(x, new)) && new.iter().all(|x| near(x, old));
        Ok(both.then_some(Told::Loops))
    }

    /// The vertices of the two sides that become one, each new end with the first old one within
    /// the reach, and the sides' ends as they are then; `None` where a vertex is not there.
    fn merges(&self, new: &mut [Arc<'a>], old: &mut [Arc<'a>]) -> Option<Vec<[VertexId; 2]>> {
        let mut merges = Vec::new();
        for v in ends_of(new) {
            let olds = ends_of(old);
            if olds.contains(&v) {
                continue;
            }
            let at = self.point(v)?;
            let one = olds.into_iter().find(|&w| {
                self.point(w)
                    .is_some_and(|p| (p - at).length() <= self.reach)
            });
            let Some(w) = one else { continue };
            let [keep, gone] = (self.survivor)([w, v]);
            for x in new.iter_mut().chain(old.iter_mut()) {
                for end in x.ends.iter_mut().filter(|end| **end == gone) {
                    *end = keep;
                }
            }
            merges.push([keep, gone]);
        }
        Some(merges)
    }

    /// Cuts the arcs `side` where the ends of `by` that are none of theirs stand inside them;
    /// whether each stands inside one.
    fn cut(
        &self,
        side: &mut [Arc<'_>],
        by: &[Arc<'_>],
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let own = ends_of(side);
        for v in ends_of(by).into_iter().filter(|v| !own.contains(v)) {
            budget.charge(1)?;
            let Some(p) = self.point(v) else {
                return Ok(false);
            };
            let mut inside_one = false;
            for x in side.iter_mut() {
                if let Some(t) = inside(x.curve, x.over, p, self.reach, budget, self.stop)? {
                    x.cuts.push((t, v));
                    inside_one = true;
                    break;
                }
            }
            if !inside_one {
                return Ok(false);
            }
        }
        for x in side {
            x.cuts.sort_by(|p, q| p.0.total_cmp(&q.0));
        }
        Ok(true)
    }

    /// Each of `news` with the one of `olds` between the same vertices, and every one of them used
    /// once; of two there (a ring in two arcs) the one its middle is beside. `None` where they do
    /// not match so.
    fn pairs<'s>(
        &self,
        news: &'s [Stretch<'a>],
        olds: &'s [Stretch<'a>],
        budget: &mut Budget,
    ) -> Result<Option<Vec<(&'s Stretch<'a>, &'s Stretch<'a>)>>, InsertError> {
        if news.len() != olds.len() {
            return Ok(None);
        }
        let mut pairs: Vec<(&Stretch<'_>, &Stretch<'_>)> = Vec::with_capacity(news.len());
        for n in news {
            let ends: Vec<&Stretch<'_>> = olds.iter().filter(|o| o.ends == n.ends).collect();
            let found = if let [o] = ends.as_slice() {
                Some(*o)
            } else {
                let mid = n.curve.point(n.over.mid());
                let mut found = None;
                for o in ends {
                    budget.charge(1)?;
                    if let Some(Inversion::Inside(foot)) =
                        invert_on(o.curve, &o.over, mid, budget, self.stop)?
                        && (o.curve.point(foot.at) - mid).length() <= self.reach
                    {
                        found = Some(o);
                        break;
                    }
                }
                found
            };
            let Some(o) = found.filter(|o| pairs.iter().all(|(_, p)| p.piece != o.piece)) else {
                return Ok(None);
            };
            pairs.push((n, o));
        }
        Ok(Some(pairs))
    }

    /// The faces edge `e` bounds beside the ring.
    fn beside(&self, e: EdgeId) -> Vec<FaceId> {
        let mut faces: Vec<FaceId> = self
            .draft
            .edge(e)
            .into_iter()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .filter(|&f| f != self.face)
            .collect();
        faces.sort_unstable();
        faces.dedup();
        faces
    }

    /// Whether face `f` is proved to hold the old stretch `o` put on it. One whose distance is not
    /// known is held only by its closed form there.
    fn holds(&self, f: FaceId, o: &Stretch<'_>, budget: &mut Budget) -> Result<bool, InsertError> {
        let Some(f) = self.draft.face(f) else {
            return Ok(false);
        };
        let surface = &f.record().surface;
        let held = round_holds(
            surface,
            (o.curve, o.over),
            (self.res, self.res.zone().mm()),
            true,
            budget,
            self.stop,
        )?;
        Ok(held.unwrap_or_else(|| pcurve_of(o.curve, surface, o.over, self.res).is_ok()))
    }

    fn point(&self, v: VertexId) -> Option<Point3> {
        self.draft.vertex(v).map(scx_brep::Vertex::point)
    }
}

/// The ends of `side`, each once.
fn ends_of(side: &[Arc<'_>]) -> Vec<VertexId> {
    let mut ends: Vec<VertexId> = side.iter().flat_map(|x| x.ends).collect();
    ends.sort_unstable();
    ends.dedup();
    ends
}

/// The stretches of `side` between its cuts; `None` where two cuts are at one parameter.
fn stretches<'a>(side: &[Arc<'a>]) -> Option<Vec<Stretch<'a>>> {
    let mut out = Vec::new();
    for x in side {
        let [start, end] = x.ends;
        let mut from = (x.over.min(), start);
        let last = (x.over.max(), end);
        for (nth, &to) in x.cuts.iter().chain([&last]).enumerate() {
            let mut ends = [from.1, to.1];
            ends.sort_unstable();
            out.push(Stretch {
                piece: Piece { edge: x.edge, nth },
                curve: x.curve,
                over: Extent1d::new(from.0, to.0).filter(|i| i.length() > 0.0)?,
                ends,
            });
            from = to;
        }
    }
    Some(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
mod tests {
    use core::f64::consts::PI;

    use scx_brep::{EdgeGeom, EdgeUse, FaceRecord, LoopRecord, ShellRecord, UseGeom, VertexRecord};
    use scx_curve::{Curve2, Line, Line2};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::Vec3;
    use scx_surface::{Plane, Surface, Torus};

    use super::*;

    /// What the insert joins two vertices within: twice the resolution, and a trace's bound.
    const REACH: f64 = 2.42e-5;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn up(z: f64) -> Frame {
        let [z_axis, x_axis] = [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)];
        Frame::new(Point3::new(0.0, 0.0, z), z_axis, x_axis).unwrap()
    }

    /// The tube of radius 1 under the plane `z = 0`, touching it along the circle of 5: a round
    /// that runs on past its rail there.
    fn tube() -> Torus {
        Torus::new(up(-1.0), mm(5.0), mm(1.0), Sense::Forward).unwrap()
    }

    /// The part of [`tube`] inside the circle of 5 between two angles as a net, which ends at its
    /// rail.
    fn ending([from, to]: [f64; 2]) -> Surface {
        // in turns: from the tube's top round to its inner side
        let over = Extent2d::from_bounds(from / TAU, 0.25, to / TAU, 0.5).unwrap();
        Surface::Nurbs(std::sync::Arc::new(tube().to_nurbs(&over).unwrap()))
    }

    /// A face on `surface` with the edges of each of `loops` in turn.
    fn face(draft: &mut Draft, surface: Surface, loops: &[&[EdgeId]]) -> FaceId {
        let region = draft.add_region(true).unwrap();
        let shell = draft.add_shell(ShellRecord::new(region)).unwrap();
        let line = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let loops = loops
            .iter()
            .map(|l| {
                let uses = l
                    .iter()
                    .map(|&e| EdgeUse::new(e, Sense::Forward, geom.clone()));
                LoopRecord::new(uses.collect())
            })
            .collect();
        draft
            .add_face(FaceRecord::new(surface, [shell; 2], loops))
            .unwrap()
    }

    fn read(
        draft: &Draft,
        face: FaceId,
        new: &[EdgeId],
        old: &[EdgeId],
    ) -> Result<Option<Taken>, InsertError> {
        let stop = Stop::new();
        let reader = RingReader {
            draft,
            face,
            survivor: &|[a, b]| if b < a { [b, a] } else { [a, b] },
            apart: &|_, _| Ok(false),
            reach: REACH,
            res: Resolution::default(),
            stop: &stop,
        };
        reader.read(new, old, &mut Budget::unlimited())
    }

    /// The ring of `z = 0` from the circle of 5, a round's rim in two arcs that part at the angles
    /// `0` and `at`, out to the circle `gap` wider, one edge from the angle `0`. The arc `ends` (0
    /// up to `at`, 1 past it) is the rail of the net that ends there, the other of the tube that
    /// runs on. `swapped` makes the arc past `at` first.
    fn ring(gap: f64, at: f64, ends: usize, swapped: bool) -> Result<Option<Taken>, InsertError> {
        let mut draft = Draft::new();
        let circle = |r: f64| Circle::new(up(0.0), mm(r), Sense::Forward).unwrap();
        let mut vertex = |r: f64, a: f64| {
            let p = circle(r).point(a);
            draft.add_vertex(VertexRecord::new(p)).unwrap()
        };
        let [w, u, v] = [vertex(5.0 + gap, 0.0), vertex(5.0, 0.0), vertex(5.0, at)];
        let mut edge = |r: f64, [from, to]: [f64; 2], ends: [VertexId; 2]| {
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle(r)),
                interval: Extent1d::new(from, to).unwrap(),
            };
            draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let old = edge(5.0 + gap, [0.0, TAU], [w, w]);
        let mut new = [([0.0, at], [u, v]), ([at, TAU], [v, u])];
        if swapped {
            new.reverse();
        }
        let overs = new.map(|(over, _)| over);
        let new = new.map(|(over, ends)| edge(5.0, over, ends));
        for (k, e) in new.into_iter().enumerate() {
            let past = usize::from(swapped) ^ k;
            let on = if past == ends {
                ending(overs[k])
            } else {
                Surface::Torus(tube())
            };
            face(&mut draft, on, &[&[e]]);
        }
        let top = face(
            &mut draft,
            Surface::Plane(Plane::new(up(0.0))),
            &[&[old], &new],
        );
        read(&draft, top, &new, &[old])
    }

    /// Review 1240T: an old rim the round's two arcs part goes on two faces. The tube holds its
    /// part of a rim 1.5e-5 away; the net, which ends at its rail, does not, wherever the parting is
    /// and whichever of the two is made first, though the rim's middle is on the tube. A rim 6e-6
    /// away is held by both.
    #[test]
    fn each_part_of_a_rim_is_asked_of_the_face_it_goes_on() {
        // 270 and 90 degrees, and the parting on either side of the rim's middle
        for (at, ends, swapped) in [
            (1.5 * PI, 1, false),
            (0.5 * PI, 0, true),
            (1.01 * PI, 1, true),
            (0.99 * PI, 0, false),
        ] {
            let what = format!("{at} {ends} {swapped}");
            assert_eq!(ring(1.5e-5, at, ends, swapped).unwrap(), None, "{what}");
            let taken = ring(6e-6, at, ends, swapped).unwrap().unwrap();
            assert_eq!(taken.merges.len(), 1, "{what}");
            let [cut] = taken.cuts.as_slice() else {
                panic!("{what}: {taken:?}")
            };
            assert_eq!(cut.at.len(), 1, "{what}");
            assert!((cut.at[0].0 - at).abs() < 1e-9, "{what}");
            let mut old = taken.pairs.iter().map(|[_, o]| o.nth).collect::<Vec<_>>();
            old.sort_unstable();
            assert_eq!(old, [0, 1], "{what}");
        }
    }

    /// The control: where both arcs are the tube's, a rim 1.5e-5 away goes.
    #[test]
    fn a_rim_both_faces_hold_goes() {
        assert!(ring(1.5e-5, 1.5 * PI, 2, false).unwrap().is_some());
    }

    /// Review 1240T: two loops of the sides of a square, one with a spike at a corner that is under
    /// the reach along every axis and `sqrt 3` times that long. Its tip is on nothing of the other
    /// loop, so the two are not one curve. The control is the loop without it.
    #[test]
    fn a_piece_shorter_than_the_reach_is_still_measured() {
        for spike in [false, true] {
            let mut draft = Draft::new();
            let side = |draft: &mut Draft, pts: &[Point3]| -> Vec<EdgeId> {
                let at: Vec<VertexId> = pts
                    .iter()
                    .map(|&p| draft.add_vertex(VertexRecord::new(p)).unwrap())
                    .collect();
                (0..pts.len())
                    .map(|i| {
                        let j = (i + 1) % pts.len();
                        let d = pts[j] - pts[i];
                        let shape = EdgeShape::Curve {
                            curve: Curve::Line(Line::new(pts[i], d).unwrap()),
                            interval: Extent1d::new(0.0, d.length()).unwrap(),
                        };
                        draft
                            .add_edge(EdgeGeom::new(shape, [at[i], at[j]]))
                            .unwrap()
                    })
                    .collect()
            };
            let square = |by: f64| {
                [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
                    .map(|[x, y]| Point3::new(x, y, by))
                    .to_vec()
            };
            let old = side(&mut draft, &square(0.0));
            let mut pts = square(1e-6);
            if spike {
                let d = 0.95 * REACH;
                // out from the first corner and back to a point 1e-6 beside it
                pts.push(Point3::new(0.0, 1e-6, 1e-6));
                pts.push(Point3::new(-d, -d, d));
            }
            let new = side(&mut draft, &pts);
            let plane = || Surface::Plane(Plane::new(up(0.0)));
            face(&mut draft, plane(), &[&new]);
            let top = face(&mut draft, plane(), &[&old, &new]);
            let got = read(&draft, top, &new, &old).unwrap();
            assert_eq!(got.is_none(), spike, "{got:?}");
        }
    }
}
