// Written for solidcorex. Apache-2.0.
//! Whether an extension runs back through the face it continues ([`runs_back`]; the pin's
//! `runs_back_through_nothing`, SolidCraft #34464).
//!
//! The grown face is one face on one surface, so no pair of faces of the sheet shows it: the
//! surface is asked whether it comes back to one place at two parameters, one of them in the
//! extension. The box of the grown face's parameters is cut into cells, the old face's own box a
//! cell where the face is its surface's whole box, and each pair of cells is
//!
//! - **left out**, where both are the old face (as it was), or either is off the grown face;
//! - **clear**, where their images are apart, or, for two cells that touch, where the surface is
//!   one to one over the box holding both ([`scx_surface::one_to_one`]). That box is what keeps
//!   the edge the extension leaves the face along out of the question: next to it the two are
//!   proved one sheet, over as much of either as the proof reaches;
//! - **searched for a crossing** ([`Grown::crossing`]), where they do not touch and their boxes are
//!   not apart: one place of the surface at two parameters, proved to be there (Krawczyk's test on
//!   the surface itself, not on a piece cut out of it), both of them inside the grown face and one
//!   of them outside the old one. That is [`ExtendRefusal::RunsBack`], however near the crossing
//!   lies to a trim: the room asked round each parameter is a guard in the parameters, no distance
//!   in space;
//! - cut, else. Two cells that do not touch are clear where their boxes are more than the
//!   resolution apart, or apart and the surface one to one over the box holding both (either side
//!   of a thin cell): a search that finds nothing proves nothing.
//!
//! The pin splits the extension off, imprints each piece on the old face and reads points along
//! what they share, dropping those within a thousandth of the face's least side of its edges;
//! where its kernel can do neither, it reads a grid of 17 by 17. Nothing is dropped here.
//!
//! What is left undecided (a surface that comes back to touch itself or its edge, one too bent or
//! too near itself for [`PIECES`]) is no crossing found and none ruled out: Prove
//! refuses by name ([`ExtendUnsupported::RunBackUndecided`]); any other mode builds the sheet,
//! which owes [`Owed::RunsBack`] and warns (the pin's `ExtendNote::SelfCrossingUnchecked`).
//!
//! A plane, a cylinder, a cone, a sphere or a ring torus never passes through itself, and an
//! extension that is still on one is not asked.

use std::collections::VecDeque;
use std::sync::Arc;

use scx_algo::krawczyk::{inverse3, krawczyk};
use scx_brep::{Brep, CellSides, Entity, FaceId, UseGeom, UvSide};
use scx_curve::{AngleAxis, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::one_to_one::{Halted, injective, injective_over, less};
use scx_surface::{Definition, Surface};

use super::{BTreeSet, Cx, ExtendRefusal, ExtendUnsupported, LocalError, absent, net_view};

/// Cells and pairs of cells looked at for one face at most.
const PIECES: usize = 1 << 14;

/// Pieces one box holding two touching cells is cut into at most before the cells are.
const TOGETHER: usize = 16;

/// Pairs of cells a crossing is searched from at most ([`Grown::crossing`]).
const SEARCHES: usize = 256;

/// Newton steps of one search at most.
const STEPS: usize = 16;

/// Halvings of a cell's side at most in finding where to cut it ([`Grown::cut`]).
const HALVINGS: usize = 24;

/// The vector of no length.
const NIL: Vec3 = Vec3::new(0.0, 0.0, 0.0);

/// What is known of a grown face and itself.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Verdict {
    /// Proved clear of itself, but where the old face is: one sheet where its parts touch in the
    /// parameters, more than the resolution apart where they do not.
    Clear,
    /// Proved to cross itself.
    Crosses,
    /// Neither.
    Undecided,
}

/// Refuses `made`, `sheet` with its faces `faces` grown, where one of them runs back through
/// itself (module docs).
pub(super) fn runs_back(
    sheet: &Brep,
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    proofs: Proofs,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let mut budget = cx.budget();
    for &f in faces {
        let was = sheet.face(f).ok_or_else(|| absent(f.into()))?;
        let now = made.face(f).ok_or_else(|| absent(f.into()))?;
        if never_meets_itself(now.surface()) {
            continue;
        }
        let verdict = match Grown::of(was, now) {
            Some(mut g) => g.verdict(cx.doc.resolution(), &mut budget, cx.stop)?,
            None => Verdict::Undecided,
        };
        match (verdict, proofs) {
            (Verdict::Clear, _) => {}
            (Verdict::Crosses, _) => return Err(ExtendRefusal::RunsBack(f).into()),
            (Verdict::Undecided, Proofs::Prove) => {
                return Err(ExtendUnsupported::RunBackUndecided(f).into());
            }
            (Verdict::Undecided, _) => cx.scratch.owe(Owed::RunsBack, Some(Entity::Face(f))),
        }
    }
    Ok(())
}

/// Whether `s` passes through no place twice, by its kind: a torus's tube short of its axis.
fn never_meets_itself(s: &Surface) -> bool {
    match s {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => true,
        Surface::Torus(t) => t.minor().mm() < t.major().mm(),
        _ => false,
    }
}

/// A grown face, read on its surface.
struct Grown<'a> {
    /// Its surface, by its net where it has one that is the surface exactly.
    s: Surface,
    /// The box of its parameters.
    to: Extent2d,
    /// The old face's box on it, where that is a whole box of the surface as it was.
    old_box: Option<Extent2d>,
    /// The old face, where its parameters are the grown one's.
    old: Option<CellSides<'a>>,
    now: CellSides<'a>,
    /// Whether the surface joins itself across the cut of each parameter, at the ends of `to`.
    joins: [bool; 2],
}

/// What is proved of the images of two cells that do not touch.
#[derive(Clone, Copy)]
enum Apart {
    /// More than the resolution apart.
    Far,
    /// Apart, by no more than the resolution as proved: one place to the kernel, so that they are
    /// clear only where they are one sheet.
    Near,
    /// Nothing.
    Unproved,
}

/// Two cells to settle, or one with itself.
#[derive(Clone, Copy)]
enum Ask {
    One(Extent2d),
    Two(Extent2d, Extent2d),
}

impl<'a> Grown<'a> {
    /// The grown face `now`, `was` before; `None` where its parameters have no finite box.
    fn of(was: scx_brep::Face<'a>, now: scx_brep::Face<'a>) -> Option<Self> {
        let boxed = whole_box(now);
        let to = match boxed {
            Some(b) => b,
            None => now.uv_enclosure()?,
        };
        let s = match now.surface() {
            Surface::Procedural(p)
                // a blend's own net is the blend; a revolution's or an extrusion's would be cut to
                // the box with rounding, so theirs is read by its definition
                if matches!(p.definition(), Definition::Blend(_)) =>
            {
                Surface::Nurbs(Arc::new(net_view(now.surface(), to)?.into_owned()))
            }
            s => s.clone(),
        };
        // An analytic or swept face grown by its B-spline form keeps the ends of its box, not the
        // parameters between.
        let same = matches!(
            (was.surface(), now.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
                | (Surface::Procedural(_), Surface::Procedural(_))
        );
        let old_box = whole_box(was).filter(|_| boxed.is_some());
        let joins = [ParamAxis::U, ParamAxis::V].map(|axis| joined(&s, to, axis));
        Some(Self {
            s,
            to,
            old_box,
            old: same.then(|| was.cell_sides()),
            now: now.cell_sides(),
            joins,
        })
    }

    /// Whether all of `cell` is the old face.
    fn is_old(&mut self, cell: Extent2d) -> bool {
        if let Some(b) = self.old_box {
            return b.intersect(cell) == Some(cell);
        }
        self.old
            .as_mut()
            .is_some_and(|o| o.side_of(cell) == Some(UvSide::Inside))
    }

    /// Whether none of `cell` is in the grown face.
    fn is_off(&mut self, cell: Extent2d) -> bool {
        self.old_box.is_none() && self.now.side_of(cell) == Some(UvSide::Outside)
    }

    fn verdict(
        &mut self,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Verdict, LocalError> {
        let cells = match self.old_box {
            Some(b) => {
                let mut cells = less(self.to, b);
                cells.push(b);
                cells
            }
            None => vec![self.to],
        };
        // the largest first, so that a crossing is searched for all over the face
        let mut asks: VecDeque<Ask> = VecDeque::new();
        for (i, &a) in cells.iter().enumerate() {
            asks.push_back(Ask::One(a));
            asks.extend(cells.iter().skip(i + 1).map(|&b| Ask::Two(a, b)));
        }
        let (mut looked, mut searches) = (0, 0);
        while let Some(ask) = asks.pop_front() {
            looked += 1;
            if looked > PIECES {
                return Ok(Verdict::Undecided);
            }
            let cells = match ask {
                Ask::One(c) => [c, c],
                Ask::Two(a, b) => [a, b],
            };
            if cells.iter().all(|&c| self.is_old(c)) || cells.iter().any(|&c| self.is_off(c)) {
                continue;
            }
            match ask {
                Ask::One(c) => {
                    if injective(&self.s, c, TOGETHER, budget, stop)? {
                        continue;
                    }
                    let [a, b] = self.cut(c, self.longer(c))?;
                    asks.extend([Ask::One(a), Ask::One(b), Ask::Two(a, b)]);
                }
                Ask::Two(a, b) => {
                    let touching = self.touch(a, b);
                    if touching.is_empty() {
                        budget.charge(1).map_err(Halted::Exhausted)?;
                        if stop.is_set() {
                            return Err(LocalError::Stopped);
                        }
                        match self.apart(a, b, res) {
                            Apart::Far => continue,
                            // either side of a thin cell of one sheet, or a sheet back at itself
                            Apart::Near => {
                                if injective(&self.s, a.union(b), TOGETHER, budget, stop)? {
                                    continue;
                                }
                            }
                            Apart::Unproved => {}
                        }
                        if searches < SEARCHES {
                            searches += 1;
                            budget.charge(1).map_err(Halted::Exhausted)?;
                            if self.crossing([a.mid(), b.mid()], res).is_some() {
                                return Ok(Verdict::Crosses);
                            }
                        }
                    }
                    // Touching both ways round a closed surface, no one box holds all they share.
                    if let [parts] = touching.as_slice() {
                        let at = parts.first().map_or_else(|| a.mid(), Extent2d::mid);
                        if injective_over(&self.s, parts.clone(), at, TOGETHER, budget, stop)? {
                            continue;
                        }
                    }
                    asks.extend(self.parted(a, b)?);
                }
            }
        }
        Ok(Verdict::Clear)
    }

    /// How far the surface over `a` is proved from the surface over `b`.
    fn apart(&self, a: Extent2d, b: Extent2d, res: Resolution) -> Apart {
        let (Some(a), Some(b)) = (self.s.box_over(a), self.s.box_over(b)) else {
            return Apart::Unproved;
        };
        if a.intersect(b).is_some() {
            return Apart::Unproved;
        }
        match a.expanded(res.zone().mm()) {
            Some(wide) if wide.intersect(b).is_none() => Apart::Far,
            _ => Apart::Near,
        }
    }

    /// The pairs left of `a` and `b` with the larger in space cut in two: across the side whose halves'
    /// boxes clear more of the other cell, so that two parts near each other along a line are not cut
    /// along it; the longer one where they clear as many.
    fn parted(&self, a: Extent2d, b: Extent2d) -> Result<Vec<Ask>, LocalError> {
        let size = |c: Extent2d| {
            self.s
                .box_over(c)
                .map_or(f64::INFINITY, |b| b.size().length())
        };
        let (cell, kept) = if size(a) >= size(b) { (a, b) } else { (b, a) };
        let other = self.s.box_over(kept);
        let clears = |halves: &[Extent2d; 2]| {
            let clear = |h: &&Extent2d| match (self.s.box_over(**h), other) {
                (Some(h), Some(o)) => h.intersect(o).is_none(),
                _ => false,
            };
            halves.iter().filter(clear).count()
        };
        let longer = self.longer(cell);
        let first = self.cut(cell, longer)?;
        let second = self.cut(cell, longer.opposite())?;
        let halves = if clears(&second) > clears(&first) {
            second
        } else {
            first
        };
        Ok(halves.map(|h| Ask::Two(h, kept)).to_vec())
    }

    /// The surface's point at `t` along `axis`, the middle of `c` in the other parameter.
    fn across(&self, c: Extent2d, axis: ParamAxis, t: f64) -> Point3 {
        let m = c.mid();
        self.s.point(match axis {
            ParamAxis::U => Point2::new(t, m.y),
            ParamAxis::V => Point2::new(m.x, t),
        })
    }

    /// The chords from `t` back to the start of `c` along `axis` and on to its end.
    fn chords(&self, c: Extent2d, axis: ParamAxis, t: f64) -> [f64; 2] {
        let o = self.across(c, axis, t);
        sides(c, axis).map(|end| self.across(c, axis, end).distance(o))
    }

    /// The side of `c` the longer in space, by its chords from the middle.
    fn longer(&self, c: Extent2d) -> ParamAxis {
        let m = c.mid();
        let [u, v] = [(ParamAxis::U, m.x), (ParamAxis::V, m.y)].map(|(axis, t)| {
            let [back, on] = self.chords(c, axis, t);
            back + on
        });
        if u >= v { ParamAxis::U } else { ParamAxis::V }
    }

    /// `c` in two across `axis`, where the two parts are about as
    /// long as each other in space: the parameter's middle, unless one is more than twice the other
    /// there. A net grown nearly as far as its parameter goes has a long stretch of it over next to no
    /// length, and its middle cuts nothing off.
    fn cut(&self, c: Extent2d, axis: ParamAxis) -> Result<[Extent2d; 2], LocalError> {
        let ends = sides(c, axis);
        let [mut lo, mut hi] = ends;
        let mut t = 0.5 * (lo + hi);
        // any place inside serves as a cut: this only finds a good one
        for _ in 0..HALVINGS {
            let [back, on] = self.chords(c, axis, t);
            if back > 2.0 * on {
                hi = t;
            } else if on > 2.0 * back {
                lo = t;
            } else {
                break;
            }
            let next = 0.5 * (lo + hi);
            if next <= lo || next >= hi {
                break;
            }
            t = next;
        }
        let two = match axis {
            ParamAxis::U => [
                Extent2d::from_bounds(c.x_min(), c.y_min(), t, c.y_max()),
                Extent2d::from_bounds(t, c.y_min(), c.x_max(), c.y_max()),
            ],
            ParamAxis::V => [
                Extent2d::from_bounds(c.x_min(), c.y_min(), c.x_max(), t),
                Extent2d::from_bounds(c.x_min(), t, c.x_max(), c.y_max()),
            ],
        };
        match two {
            [Some(a), Some(b)] => Ok([a, b]),
            _ => Err(super::LocalDefect::NoBox.into()),
        }
    }

    /// Each way `a` and `b` touch or overlap in the parameters, as the parts of the box holding
    /// both: straight, and across a cut the surface joins itself at.
    fn touch(&self, a: Extent2d, b: Extent2d) -> Vec<Vec<Extent2d>> {
        let mut out = Vec::new();
        if a.intersect(b).is_some() {
            out.push(vec![a.union(b)]);
        }
        let to = self.to;
        for (lo, hi) in [(a, b), (b, a)] {
            if self.joins[0]
                && lo.x_min() == to.x_min()
                && hi.x_max() == to.x_max()
                && lo.x_max() < hi.x_min()
                && lo.y_interval().intersect(hi.y_interval()).is_some()
            {
                let y = lo.union(hi).y_interval();
                out.push(vec![
                    Extent2d::from_intervals(hi.x_interval(), y),
                    Extent2d::from_intervals(lo.x_interval(), y),
                ]);
            }
            if self.joins[1]
                && lo.y_min() == to.y_min()
                && hi.y_max() == to.y_max()
                && lo.y_max() < hi.y_min()
                && lo.x_interval().intersect(hi.x_interval()).is_some()
            {
                let x = lo.union(hi).x_interval();
                out.push(vec![
                    Extent2d::from_intervals(x, hi.y_interval()),
                    Extent2d::from_intervals(x, lo.y_interval()),
                ]);
            }
        }
        out
    }

    /// A place where the surface is proved to pass through itself, searched from the parameters
    /// `start`: the boxes of its two parameters, each `res` in space wider than proved, inside the
    /// grown face and one of them outside the old one. `None` proves nothing.
    ///
    /// The search is Newton's on `S(p) = S(q)`, three equations in four numbers, by the shortest
    /// step in space. The proof holds one of the four where it landed, the one whose loss leaves
    /// the other three partials the least flat, and asks Krawczyk's test for the root in those: they
    /// are independent there, so the two sheets are not tangent, and cross.
    fn crossing(&mut self, start: [Point2; 2], res: Resolution) -> Option<[Extent2d; 2]> {
        let mut x = start.map(|p| [p.x, p.y]).as_flattened().try_into().ok()?;
        let [lo, hi] = [self.to.min(), self.to.max()];
        let ends = [[lo.x, hi.x], [lo.y, hi.y]];
        for _ in 0..STEPS {
            let (gap, partials) = self.gap(x)?;
            let step = shortest(gap, partials)?;
            let mut moved = false;
            for ((x, d), [lo, hi]) in x.iter_mut().zip(step).zip(ends.into_iter().cycle()) {
                let to = (*x + d).clamp(lo, hi);
                moved |= (to - *x).abs() > 1e-13 * (hi - lo);
                *x = to;
            }
            if !moved {
                break;
            }
        }
        let (_, partials) = self.gap(x)?;
        // the three unknowns: all but the one held
        let (held, columns) = (0..4)
            .filter_map(|held| {
                let keep: [usize; 3] = others(held);
                let [a, b, c] = keep.map(|i| partials.get(i).copied().unwrap_or(NIL));
                let volume = a.dot(b.cross(c)).abs() / (a.length() * b.length() * c.length());
                volume.is_finite().then_some((held, [a, b, c], volume))
            })
            .max_by(|a, b| a.2.total_cmp(&b.2))
            .map(|(held, columns, _)| (held, columns))?;
        let free: [usize; 3] = others(held);
        let fixed = Ivl::from(*x.get(held)?);
        let all = |y: [Ivl; 3]| {
            let mut out = [fixed; 4];
            for (i, y) in free.into_iter().zip(y) {
                if let Some(o) = out.get_mut(i) {
                    *o = y;
                }
            }
            out
        };
        let s = &self.s;
        let jets = |y: [Ivl; 3]| {
            let [pu, pv, qu, qv] = all(y);
            Some([s.jet_over(cell(pu, pv)?)?, s.jet_over(cell(qu, qv)?)?])
        };
        let mid = free.map(|i| x.get(i).copied().unwrap_or(f64::NAN));
        let root = krawczyk::<core::convert::Infallible, _, _, 3>(
            mid,
            inverse3(columns)?,
            |y| Ok(jets(y).map(|[p, q]| (p.p - q.p).to_array())),
            |y| {
                Ok(jets(y).map(|[p, q]| {
                    let c = [p.su, p.sv, -q.su, -q.sv];
                    free.map(|i| c.get(i).map_or([Ivl::whole(); 3], |c| c.to_array()))
                }))
            },
        );
        let Ok(root) = root;
        let [pu, pv, qu, qv] = all(root?);
        // a guard round each root, `res` over the length of each partial there
        let wide = |u: Ivl, v: Ivl, [su, sv]: [Vec3; 2]| {
            cell(u, v)?.expanded_vec(Vec2::new(
                res.zone().mm() / su.length(),
                res.zone().mm() / sv.length(),
            ))
        };
        let [pa, pb, qa, qb] = partials;
        let (p, q) = (wide(pu, pv, [pa, pb])?, wide(qu, qv, [qa, qb])?);
        let holds = p.intersect(q).is_none()
            && self.is_in(p)
            && self.is_in(q)
            && (self.is_new(p) || self.is_new(q));
        holds.then_some([p, q])
    }

    /// `S(p) - S(q)` at `x`, the two parameters `p` and `q`, and its partials in the four.
    fn gap(&self, [pu, pv, qu, qv]: [f64; 4]) -> Option<(Vec3, [Vec3; 4])> {
        let at = |u, v| {
            let j = self.s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
            Some((j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?))
        };
        let ((p, a, b), (q, c, d)) = (at(pu, pv)?, at(qu, qv)?);
        Some((p - q, [a, b, -c, -d]))
    }

    /// Whether all of `cell` is proved in the grown face.
    fn is_in(&mut self, cell: Extent2d) -> bool {
        self.now.side_of(cell) == Some(UvSide::Inside)
    }

    /// Whether all of `cell` is proved off the old face.
    fn is_new(&mut self, cell: Extent2d) -> bool {
        match (self.old_box, self.old.as_mut()) {
            (Some(b), _) => b.intersect(cell).is_none(),
            (None, Some(o)) => o.side_of(cell) == Some(UvSide::Outside),
            (None, None) => false,
        }
    }
}

/// The ends of `c` along `axis`.
fn sides(c: Extent2d, axis: ParamAxis) -> [f64; 2] {
    match axis {
        ParamAxis::U => [c.x_min(), c.x_max()],
        ParamAxis::V => [c.y_min(), c.y_max()],
    }
}

/// The three of the four unknowns that are not `held`.
fn others(held: usize) -> [usize; 3] {
    [1, 2, 3].map(|k| (held + k) % 4)
}

/// The box of parameters `u` by `v`.
fn cell(u: Ivl, v: Ivl) -> Option<Extent2d> {
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// The step of four numbers that takes `gap` to 0 as its partials tell it, the shortest in space:
/// each number measured by its partial's length.
fn shortest(gap: Vec3, partials: [Vec3; 4]) -> Option<[f64; 4]> {
    let units = partials.map(|c| c.normalized().map_or(NIL, UnitVec3::as_vec));
    let mut columns = [NIL; 3];
    for c in units {
        for (m, x) in columns.iter_mut().zip([c.x, c.y, c.z]) {
            *m += c * x;
        }
    }
    let [x, y, z] = inverse3(columns)?.map(|[a, b, c]| a * gap.x + b * gap.y + c * gap.z);
    let y = Vec3::new(x, y, z);
    let mut out = [0.0; 4];
    for ((o, c), u) in out.iter_mut().zip(partials).zip(units) {
        let l = c.length();
        if l > 0.0 {
            *o = -u.dot(y) / l;
        }
    }
    out.iter().all(|x| x.is_finite()).then_some(out)
}

/// The box of `f`'s parameters where its trim is all of that box, to the bit: one loop of straight
/// pcurves each on one number of `u` or of `v`, the least or the greatest of its kind; a side that
/// is one place of the surface has a point use at its number. `None` for any other trim.
fn whole_box(f: scx_brep::Face<'_>) -> Option<Extent2d> {
    if f.loops().count() != 1 {
        return None;
    }
    let (mut us, mut vs, mut poles) = (Vec::new(), Vec::new(), Vec::new());
    for u in f.uses() {
        match u.geom() {
            UseGeom::Point(p) => poles.push(*p),
            UseGeom::Pcurve { curve, .. } => match curve {
                Curve2::Line(l) if l.direction().x == 0.0 => us.push(l.origin().x),
                Curve2::Line(l) if l.direction().y == 0.0 => vs.push(l.origin().y),
                Curve2::AngleLine(a) if a.rate() == 0.0 => match a.axis() {
                    AngleAxis::U => vs.push(a.other()),
                    AngleAxis::V => us.push(a.other()),
                },
                _ => return None,
            },
        }
    }
    let ends = |xs: &[f64], poles: Vec<f64>| {
        let span = |xs: &[f64]| {
            let lo = xs.iter().copied().reduce(f64::min)?;
            let hi = xs.iter().copied().reduce(f64::max)?;
            (lo < hi).then_some([lo, hi])
        };
        let [lo, hi] = span(xs).or_else(|| span(&[xs, &poles].concat()))?;
        xs.iter().all(|&x| x == lo || x == hi).then_some([lo, hi])
    };
    let [u0, u1] = ends(&us, poles.iter().map(|p| p.x).collect())?;
    let [v0, v1] = ends(&vs, poles.iter().map(|p| p.y).collect())?;
    Extent2d::from_bounds(u0, v0, u1, v1)
}

/// Whether the ends of `to` along `axis` are one row of `s`: the ends of its net, clamped, the
/// same points and weights there.
fn joined(s: &Surface, to: Extent2d, axis: ParamAxis) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let (d, t) = match axis {
        ParamAxis::U => (n.domain().x_interval(), to.x_interval()),
        ParamAxis::V => (n.domain().y_interval(), to.y_interval()),
    };
    d == t && n.knot_vector(axis).is_clamped() && one_row(n, axis)
}

/// Whether the first and last rows of `n` along `axis` are the same to the bit, and the surface is
/// the same there: a rational net is its homogeneous rows, whose points are only their quotients
/// rounded.
fn one_row(n: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    fn meet<P: PartialEq>(net: &scx_nurbs_surface::Net<P>, axis: ParamAxis) -> bool {
        match axis {
            ParamAxis::U => net.row(0) == net.row(net.nrows().saturating_sub(1)),
            ParamAxis::V => net.rows().all(|r| r.first() == r.last()),
        }
    }
    meet(n.points(), axis)
        && n.weights().is_none_or(|w| meet(w, axis))
        && n.weighted_points().is_none_or(|w| meet(w, axis))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::{NurbsSurface, ParamAxis, one_row};

    /// Two rows of weight 1.5 whose homogeneous points differ in the last place and whose points,
    /// the quotients rounded, are the same: not one row of the surface.
    #[test]
    fn rows_that_only_round_alike_are_not_one_row() {
        // the first number from 1.75 up whose next gives the same quotient
        let mut x = 1.75_f64;
        while x / 1.5 != x.next_up() / 1.5 {
            x = x.next_up();
        }
        let closed = |last: f64| {
            let rows = [[x, 0.0], [3.0, 3.0], [last, 0.0]];
            let h = rows.iter().flat_map(|&[a, b]| [[a, b, 0.0], [a, b, 6.0]]);
            NurbsSurface::from_homogeneous(
                KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(3, 2, h.collect()).unwrap(),
                Net::new(3, 2, vec![1.5; 6]).unwrap(),
            )
            .unwrap()
        };
        let near = closed(x.next_up());
        assert_eq!(near.points().row(0), near.points().row(2));
        assert!(!one_row(&near, ParamAxis::U));
        assert!(one_row(&closed(x), ParamAxis::U));
    }
}
