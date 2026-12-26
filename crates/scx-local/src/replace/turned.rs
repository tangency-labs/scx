// Written for solidcorex. Apache-2.0.
//! A tangent wall turned about its round by less than the resolution can tell in depth (row
//! `PF9517`).
//!
//! A plane tangent to a cylinder, turned by a small angle `a`, cuts it no deeper than
//! `r (1 - cos a)`, which goes with the angle's square; the two rulings it cuts it in stand
//! `2 r sin a` apart, which goes with the angle. Below a depth of the resolution the closed form
//! reads one touch midway between them, and at a radius of 4 that is up to 9e-3 off either. As a
//! section that is no farther off the two surfaces than the resolution; as the edge that was asked
//! for it is off its place. So where the wall has turned against the round, the edge gets the two
//! rulings, and the side of the round's axis its face lies on ([`super::beside`]) picks between
//! them, as it does where the cut is deeper.
//!
//! It is the turn that tells, not the depth: a round and a wall that touched and move together keep
//! the touch they had, to whatever accuracy they had it. A wall that crossed the round has no touch
//! to keep: moved until it nearly parts, it ends on the ruling on its face's side. A wall turned
//! and moved out to a true touch has its rulings within the resolution of each other, and keeps
//! the one line. Both are read from the surfaces' own normals at the edge, so a body held as nets
//! is read alike.
//!
//! One line or two, where the pair is one [`Work::turn`] takes, a cylinder and a plane, they are held to
//! the section over the edge's whole run and not at its middle ([`Turn::over`]), within the allowance an
//! edge is placed to, which is twice the zone two points are one in: the half chord goes with the root of the depth, so a wall that touches at the
//! middle may be cut wide at one end and miss the round at the other. The choice is made over the
//! run the edge's new ends are to give it, and the edge as built is held to it once more
//! ([`Work::turned_edges_stand`]): where neither stands for the section it is refused. A touch that is
//! carried on is not held so: the pair met in a touch, and has turned and leaned by no more than a
//! touch is carried on over. For the lean that is [`SAME_DIRECTION`], a convention and no bound on
//! the directions that can be stored: a lean of 8e-15 is told from none, and over 1000 mm at a radius
//! of 200 it parts the rulings by twice the placement allowance; the old line is kept there.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Line};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_ssi::SsiError;
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_surface::Surface;

use super::beside::{beside, touches};
use super::flip::plane;
use super::{SAME_DIRECTION, SIDES, Work};
use crate::error::LocalError;

/// A round and a plane that meet in rulings.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Turn {
    /// A point of the round's new axis, and its direction.
    round: (Point3, Vec3),
    /// A point of the new plane, and its normal.
    wall: (Point3, Vec3),
    /// The round's new radius.
    r: f64,
    /// The edge is given the two rulings, not the one touch.
    two: bool,
}

/// The section of a [`Turn`] over a span, in the coordinates square to the round's axis: away from
/// the axis along the wall's normal, and along the wall. Each holds every value over the span.
struct Over {
    /// How far the wall stands from the axis, where it meets the round.
    off: Ivl,
    /// Half the chord it leaves there.
    half: Ivl,
    /// The most by which it misses the round.
    miss: f64,
}

impl Turn {
    /// The numbers the stored surfaces and `line` give at its parameter `t`, before any root:
    /// how far the wall stands from the axis, and where the line does, each times the length of
    /// the axis squared and of the normal's part square to it.
    ///
    /// Taken exactly: a plane's origin may lie far along it, where a rounded product is worth more
    /// than the depth of the cut.
    fn at(&self, line: &Line, t: f64) -> [Ivl; 3] {
        let ((at, axis), (on, normal)) = (self.round, self.wall);
        let (a, n) = (of(axis), of(normal));
        let (p, d) = (line.origin(), of(line.direction()));
        let t = Expansion::of(t);
        let from = |p: Point3| {
            [(p.x, at.x), (p.y, at.y), (p.z, at.z)].map(|(p, o)| Expansion::difference(p, o))
        };
        let [x, y, z] = from(p);
        let [dx, dy, dz] = d;
        let q = [x.add(&dx.mul(&t)), y.add(&dy.mul(&t)), z.add(&dz.mul(&t))];
        let (long, lean) = (dot(&a, &a), dot(&a, &n));
        let along = dot(&q, &a).mul(&lean);
        let wall = dot(&from(on), &n).mul(&long).sub(&along);
        let out = dot(&q, &n).mul(&long).sub(&along);
        let side = dot(&q, &cross(&a, &n));
        [wall, out, side].map(|x| x.enclosure())
    }

    /// The lengths [`Self::at`]'s numbers are divided by: for the two away from the axis, and for
    /// the one along the wall.
    fn scales(&self) -> [Ivl; 2] {
        let (a, n) = (of(self.round.1), of(self.wall.1));
        let c = cross(&a, &n);
        let square = dot(&c, &c).enclosure().sqrt_ulp();
        let long = dot(&a, &a).enclosure().sqrt_ulp();
        [square.mul_ulp(long), square]
    }

    /// The section over `span`, a range of `line`'s parameter. The wall's distance from the axis
    /// is linear along it, so its values at the ends hold it, and the hull of the two holds 0
    /// where it changes sign between them.
    fn over(&self, line: &Line, span: Extent1d) -> Over {
        let [scale, _] = self.scales();
        let [a, b] = [span.min(), span.max()].map(|t| self.at(line, t)[0].div_ulp(scale));
        let off = a.hull(b);
        let r = Ivl::from(self.r);
        let far = Ivl::new(off.mig(), off.mag());
        let square = r.sub_ulp(far).mul_ulp(r.add_ulp(far));
        // Wholly clear of the round there is no chord.
        let half = if square.hi > 0.0 {
            Ivl::new(square.lo.max(0.0), square.hi).sqrt_ulp()
        } else {
            Ivl::from(0.0)
        };
        Over {
            off: Ivl::new(off.lo.clamp(-self.r, self.r), off.hi.clamp(-self.r, self.r)),
            half,
            miss: Ivl::from(off.mag()).sub_ulp(r).hi.max(0.0),
        }
    }

    /// The most `line` stands from the ruling on the side `side` of the section `over` `span`.
    fn apart(&self, line: &Line, span: Extent1d, over: &Over, side: f64) -> f64 {
        let [scale, wide] = self.scales();
        let ends = [span.min(), span.max()].map(|t| self.at(line, t));
        let [a, b] = ends;
        let out = a[1].hull(b[1]).div_ulp(scale);
        let along = a[2].hull(b[2]).div_ulp(wide);
        let (x, y) = (
            out.sub_ulp(over.off),
            along.sub_ulp(over.half.mul_ulp(Ivl::from(side))),
        );
        x.square().add_ulp(y.square()).sqrt_ulp().hi
    }

    /// Whether `line` stands for the ruling on the side `side` of the section `over` `span` to
    /// within `tol`, and the wall nowhere misses the round by more.
    fn stands(&self, line: &Line, span: Extent1d, over: &Over, side: f64, tol: f64) -> bool {
        over.miss <= tol && self.apart(line, span, over, side) <= tol
    }

    /// Whether `line` stands for both rulings over `span`.
    fn touch_stands(&self, line: &Line, span: Extent1d, tol: f64) -> bool {
        let over = self.over(line, span);
        [1.0, -1.0]
            .into_iter()
            .all(|side| self.stands(line, span, &over, side, tol))
    }

    /// The two rulings at the middle of `span`, along `line`; `None` where they do not stand for
    /// the section over all of it.
    fn rulings(&self, line: &Line, span: Extent1d, tol: f64) -> Option<[Line; 2]> {
        let ((at, axis), (on, normal), r) = (self.round, self.wall, self.r);
        let square = normal - axis * normal.dot(axis);
        let s = square.length();
        let out = square * (1.0 / s);
        let foot = |t: f64| at + axis * (line.point(t) - at).dot(axis);
        let off = (on - foot(span.mid())).dot(normal) / s;
        let half = sqrt(((r - off.abs()) * (r + off.abs())).max(0.0));
        let from = foot(0.0) + out * off;
        let over = self.over(line, span);
        let ruling = |side: f64| {
            let from = from + axis.cross(out) * (side * half);
            Line::new(from, line.direction())
                .ok()
                .filter(|l| self.stands(l, span, &over, side, tol))
        };
        Some([ruling(1.0)?, ruling(-1.0)?])
    }
}

fn of(v: Vec3) -> [Expansion; 3] {
    [v.x, v.y, v.z].map(Expansion::of)
}

fn dot(a: &[Expansion; 3], b: &[Expansion; 3]) -> Expansion {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

fn cross(a: &[Expansion; 3], b: &[Expansion; 3]) -> [Expansion; 3] {
    [
        a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
        a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
        a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
    ]
}

impl Work<'_, '_> {
    /// The two rulings in which the new surfaces of `a` and `b` meet at the edge `e`, where the
    /// closed form's section `pieces` is one touch and the faces, a round and a wall, have turned
    /// against each other or did not touch before. `None` where the touch stands: both rulings
    /// lie within the resolution of it over the edge's run. It is left too where the two rulings
    /// stand for the section no better; [`Self::turned_edges_stand`] judges the edge as built.
    pub(super) fn turned_touch(
        &mut self,
        e: EdgeId,
        (a, b): (FaceId, FaceId),
        pieces: &[IntersectionCurve],
    ) -> Option<Vec<IntersectionCurve>> {
        let [touch] = pieces else {
            return None;
        };
        let (Curve::Line(line), Contact::Tangent) = (&touch.curve, touch.contact) else {
            return None;
        };
        let run = self.new_run(e, (a, b), line)?;
        let mut turn = [(a, b), (b, a)]
            .into_iter()
            .find_map(|(round, wall)| self.turn(e, (round, wall), run.length()))?;
        let lines = if turn.touch_stands(line, run, self.tol) {
            None
        } else {
            turn.rulings(line, run, self.tol)
        };
        turn.two = lines.is_some();
        self.turns.insert(e, turn);
        lines.map(|lines| {
            lines
                .map(|l| IntersectionCurve::new(Curve::Line(l), touch.span, Contact::Transversal))
                .to_vec()
        })
    }

    /// Whether `e` has the two rulings of a wall turned against its round.
    pub(super) fn has_rulings(&self, e: EdgeId) -> bool {
        self.turns.get(&e).is_some_and(|t| t.two)
    }

    /// Holds the edges between a round and a wall that turned against each other, as they are
    /// built, to the section over their whole run.
    ///
    /// # Errors
    ///
    /// [`ReplaceUnsupported::Section`](super::ReplaceUnsupported::Section) where the wall leans
    /// along the round too, so that neither the one line nor two stand for the section within the
    /// resolution.
    pub(super) fn turned_edges_stand(
        &self,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<(), LocalError> {
        for (&e, turn) in &self.turns {
            let Some((curve, run)) = edges.get(&e) else {
                continue;
            };
            let Some(line) = curve.as_line() else {
                continue;
            };
            let stands = if turn.two {
                let over = turn.over(&line, *run);
                [1.0, -1.0]
                    .into_iter()
                    .any(|side| turn.stands(&line, *run, &over, side, self.tol))
            } else {
                turn.touch_stands(&line, *run, self.tol)
            };
            if !stands {
                let at = line.point(run.mid());
                return Err(super::section_error(e, SsiError::Uncertified { at }));
            }
        }
        Ok(())
    }

    /// The run on `line`, the new section of `e` between `a` and `b`, that its ends give it: where
    /// the new planes at an end cross it, or beside no plane the old end's foot.
    fn new_run(&self, e: EdgeId, (a, b): (FaceId, FaceId), line: &Line) -> Option<Extent1d> {
        let dir = line.direction();
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for v in self.body.edge(e)?.geometry().ends {
            let end = self.body.vertex(v)?;
            let mut met = false;
            let others: BTreeSet<FaceId> = end
                .edges()
                .flat_map(|e| e.fins().map(|fin| fin.face))
                .filter(|&f| f != a && f != b)
                .collect();
            for f in others {
                let Some((on, n)) = self.surface(f).and_then(plane) else {
                    continue;
                };
                let across = dir.dot(n);
                if across.abs() > SAME_DIRECTION * dir.length() * n.length() {
                    let t = (on - line.origin()).dot(n) / across;
                    (lo, hi, met) = (lo.min(t), hi.max(t), true);
                }
            }
            if !met {
                let t = (end.point() - line.origin()).dot(dir) / dir.dot(dir);
                (lo, hi) = (lo.min(t), hi.max(t));
            }
        }
        Extent1d::spanning(lo, hi)
    }

    /// `round`, a cylinder now, and `wall`, a plane now, that met along `e`. `None` where they
    /// were tangent there and since then the place the wall touches has not moved round the
    /// cylinder by more than the placement allowance, nor has the wall leaned along it so far that over
    /// `length` its rulings part by more; a lean within [`SAME_DIRECTION`] carries the touch on however
    /// far they part.
    fn turn(&self, e: EdgeId, (round, wall): (FaceId, FaceId), length: f64) -> Option<Turn> {
        let Surface::Cylinder(c) = self.surface(round)? else {
            return None;
        };
        let (on, normal) = plane(self.surface(wall)?)?;
        let was = |f: FaceId| {
            let face = self.body.face(f)?;
            face.surface().normal(beside(face, e)?.0, SIDES)
        };
        let (old, own) = (*was(wall)?, *was(round)?);
        let (r, axis) = (c.radius().mm(), c.frame().z().as_vec());
        let square = |n: Vec3| (n - axis * n.dot(axis)).normalized();
        let turned = r * square(old)?.cross(*square(normal)?).length();
        let touched = touches(r, old.cross(own).length(), self.tol);
        // The edge ran along the round's axis as it was.
        let leaned = self.edge_run(e).is_none_or(|run| {
            let sign = |x: f64| if x < 0.0 { -1.0 } else { 1.0 };
            let before = run.dot(old) * sign(run.dot(axis)) * sign(old.dot(normal));
            let lean = (axis.dot(normal) / normal.length() - before).abs();
            // An old touch is carried on over a lean this small, by convention and not because
            // smaller ones cannot be stored: a round of 217 whose own axis was 2e-15 off its edge
            // keeps its touch, though over 1007 mm that parts the rulings by more than the allowance.
            // It carries on a touch alone, never a pair that crossed or has turned past the allowance.
            lean > SAME_DIRECTION && 2.0 * r * lean * length > self.tol * self.tol
        });
        (!touched || leaned || turned > self.tol).then_some(Turn {
            round: (c.frame().origin(), axis),
            wall: (on, normal),
            r,
            two: false,
        })
    }

    /// The direction of the straight edge `e` before the replacement.
    fn edge_run(&self, e: EdgeId) -> Option<Vec3> {
        let edge = self.body.edge(e)?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        Some(*curve.as_line()?.direction().normalized()?)
    }
}
