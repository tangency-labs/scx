// Written for solidcorex. Apache-2.0.
//! Whether a flat bead's face, the chord between the toes at each station, stays clear of
//! the two faces it welds. The pin does not ask: its check reads a curved face's sagitta
//! only, so a short leg beside a rod is built with its face through the rod.
//!
//! In a station's plane each support's section leaves the root and ends at its toe, and the
//! chord starts at that toe. What is asked depends on the support ([`Shape`]):
//!
//! - a plane, or the outside of a cylinder, a cone or a sphere: the section bounds a convex
//!   region on one side of its tangent at the toe, so the chord is clear of it exactly where
//!   the other toe is on the bead's side of that tangent;
//! - the inside of one: the bead is in the convex region, so the chord is clear exactly where
//!   the other toe is inside too;
//! - any other surface: the section is read in the boxes that chain the toe to the root
//!   ([`Joint::prove_chain`]). Where it bends away from the bead in all of them, it is the
//!   first case. Else it is followed from the toe back to the root: while it heads away from
//!   the chord's line it is on the root's side of it; past those boxes each box itself has
//!   to lie on that side.
//!
//! A chord that dips no deeper than the resolution's zone touches: legs of a rod's own radius
//! are such a weld, their chord the tangent at the toe. In a quadric the chord's depth is in
//! closed form ([`dip`]); elsewhere it is bounded by how far the other toe is under the
//! tangent plane or outside the bore, or by how far the section can fall to the chord's line.
//!
//! The check stations are read first ([`Joint::cut_at`]), which can only refuse. A bead is
//! taken as clear on enclosures over every piece of the joint ([`Joint::clear_over`]), a
//! piece not decided halved. In a shaped end's zone, whose net is sampled
//! ([`Owed::FootRamp`](scx_num::cert::Owed)), the shrunk sections are read at the check
//! stations only.

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::bound::{self, Model, Part};
use super::proof::{LegLaw, PROOF_HALVINGS, StripCover};
use super::{Joint, Piece, Plan, Station, normal_at};
use crate::error::{BeadError, BeadRefusal, BeadUnsupported};

/// The most times a piece is halved for a section read in the chain's boxes, the boxes' steps
/// halved with it: eight times as fine, along the joint and up the leg.
const BRANCH_HALVINGS: usize = 3;
/// The halvings of the search for the leg a refusal names.
const FIT_STEPS: usize = 64;
/// The search stops once its bracket is this share of its upper end.
const FIT_BRACKET: f64 = 1e-7;
/// The shares the leg found at the stations is taken down by until the bead is proved at it:
/// the enclosures need some room at the limit.
const FIT_SHARES: [f64; 4] = [1e-7, 1e-5, 1e-3, 1e-2];

/// How a support's section lies to the bead.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Shape {
    /// A plane.
    Flat,
    /// The outside of a quadric: on one side of each of its tangents.
    Outside,
    /// The inside of a quadric: the bead is in the convex region.
    Hollow,
    /// Any other surface.
    Any,
}

/// A support as the test reads it: its shape, and the sign that turns its natural normal to
/// the bead's side.
#[derive(Clone, Copy)]
struct Seen {
    shape: Shape,
    towards: f64,
}

/// What is known of the chord over a piece, or over the whole joint.
#[derive(Clone, Copy)]
pub(super) enum Chord {
    Clear,
    /// It enters support `.0`, near the toe `.1`.
    Cuts(usize, Point3),
    /// Not decided for support `.0`, near the toe `.1`.
    Open(usize, Point3),
    /// A toe is not made, or the feet are not proved.
    NoFeet,
}

/// What is known of one support over a piece.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Sees {
    Clear,
    Cuts,
    Open,
}

impl Sees {
    /// Clear where every value is above `floor`, cut where one is below it.
    fn all_above(floor: f64, values: impl IntoIterator<Item = Ivl>) -> Self {
        let mut all = Self::Clear;
        for v in values {
            if v.hi < floor {
                return Self::Cuts;
            }
            if v.lo.is_nan() || v.lo <= floor {
                all = Self::Open;
            }
        }
        all
    }
}

/// Two values both above 0 exactly where `p` is inside the quadric `surface`, or outside it by
/// at most `within`: its radius at `p` and `within`, squared, less `p`'s distance from the axis
/// squared; and its radius there (a cone's falls below 0 past
/// its apex). `None` for another surface.
fn inside<T: Ring>(surface: &Surface, p: Vec3<T>, within: f64) -> Option<[T; 2]> {
    let lifted = |v: Vec3| Vec3::new(T::lift(v.x), T::lift(v.y), T::lift(v.z));
    let (frame, radius, slope) = match surface {
        Surface::Sphere(s) => {
            let (w, r) = (p - lifted(s.frame().origin().to_vec()), s.radius().mm());
            let reach = T::lift(r + within);
            return Some([reach * reach - w.dot(w), T::lift(r)]);
        }
        Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0),
        Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope()),
        _ => return None,
    };
    let w = p - lifted(frame.origin().to_vec());
    let along = w.dot(lifted(frame.z().as_vec()));
    let here = T::lift(radius) + T::lift(slope) * along;
    let reach = here + T::lift(within);
    Some([reach * reach - (w.dot(w) - along * along), here])
}

/// How the chord `chord` from `toe`, a point of the quadric `surface`, dips into it. Along the
/// chord, `s` from 0 to 1, the surface's radius squared less the distance from the axis
/// squared is `b s - a s²`: `[b, a, 4a w (2r - w) - b²]`, `r` the radius at the toe and `w` =
/// `within`. The chord leaves the surface outwards where `b <= 0`. Else that is at most
/// `b² / 4a`, and a depth of `w` is `r² - (r - w)²`: the chord is no deeper where the last value
/// is above 0 and `a` is too. `None` for another surface.
fn dip<T: Ring>(surface: &Surface, toe: Vec3<T>, chord: Vec3<T>, within: f64) -> Option<[T; 3]> {
    let lifted = |v: Vec3| Vec3::new(T::lift(v.x), T::lift(v.y), T::lift(v.z));
    let (frame, radius, slope, round) = match surface {
        Surface::Sphere(s) => (s.frame(), s.radius().mm(), 0.0, true),
        Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0, false),
        Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope(), false),
        _ => return None,
    };
    let w = toe - lifted(frame.origin().to_vec());
    let axis = lifted(frame.z().as_vec());
    let (mut across, mut square, mut here) = (w.dot(chord), chord.dot(chord), T::lift(radius));
    if !round {
        let (up, run) = (w.dot(axis), chord.dot(axis));
        let grows = T::lift(slope) * run;
        here = here + T::lift(slope) * up;
        across = across - up * run - here * grows;
        square = square - run * run - grows * grows;
    }
    let b = T::lift(-2.0) * across;
    let room = T::lift(4.0 * within) * (T::lift(2.0) * here - T::lift(within)) * square - b * b;
    Some([b, square, room])
}

/// The curvature at `uv` of the section of `surface` square to the unit vector `e`, positive
/// where it bends towards the natural normal; as `Ray::over` encloses it.
fn bend_at(surface: &Surface, uv: Point2, e: Vec3) -> Option<f64> {
    let j = surface.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let n = su.cross(sv).normalized()?.as_vec();
    let (a, b) = (-sv.dot(e), su.dot(e));
    let form = a * a * j.get(2, 0)?.dot(n)
        + 2.0 * a * b * j.get(1, 1)?.dot(n)
        + b * b * j.get(0, 2)?.dot(n);
    let along = su * a + sv * b;
    Some(form / along.dot(along)).filter(|k| k.is_finite())
}

/// The sine squared of the slope under the tangent at which a chord dips `within` into a
/// section of curvature `bend`: at the slope `θ` it is at most `(1 - cos θ) / bend` in.
fn slope_within(bend: f64, within: f64) -> f64 {
    let v = (bend * within).clamp(0.0, 1.0);
    v * (2.0 - v)
}

/// The direction out of the quadric `surface` at its point `p`, not a unit vector; `None` for
/// another surface.
fn out_of(surface: &Surface, p: Point3) -> Option<Vec3> {
    let (frame, axis) = match surface {
        Surface::Sphere(s) => return Some(p - s.frame().origin()),
        Surface::Cylinder(c) => (c.frame(), c.frame().z().as_vec()),
        Surface::Cone(c) => (c.frame(), c.frame().z().as_vec()),
        _ => return None,
    };
    let w = p - frame.origin();
    Some(w - axis * w.dot(axis))
}

impl Joint<'_> {
    /// Whether a flat bead's chord has to be read: not between two planes, where it is the
    /// third side of a triangle.
    pub(super) fn chord_read(&self) -> bool {
        !self
            .supports
            .iter()
            .all(|s| matches!(s.surface, Surface::Plane(_)))
    }

    /// Each support as it lies at the station `s`: the bead is on the side of its tangent
    /// plane at the root that the other face leaves to (one side all along the joint, as the
    /// corner's rise is proved to keep its sign, [`Joint::prove_rise`]).
    fn seen(&self, s: &Station) -> Option<[Seen; 2]> {
        let [s1, s2] = &self.supports;
        let [u1, u2] = s.root_uv;
        let (n1, n2) = (normal_at(s1.surface, u1)?, normal_at(s2.surface, u2)?);
        let into = |n: Vec3, side: f64| n.cross(s.tangent) * side;
        let one = |surface: &Surface, n: Vec3, other: Vec3| {
            let towards = n.dot(other).signum();
            let shape = match (surface, out_of(surface, s.root)) {
                (Surface::Plane(_), _) => Shape::Flat,
                (_, Some(out)) if out.dot(n) * towards > 0.0 => Shape::Outside,
                (_, Some(_)) => Shape::Hollow,
                _ => Shape::Any,
            };
            Seen { shape, towards }
        };
        Some([
            one(s1.surface, n1, into(n2, s2.side)),
            one(s2.surface, n2, into(n1, s1.side)),
        ])
    }

    /// The first support the chord of the station `s` enters by more than `within`. On a
    /// surface that is not a plane or a quadric only the way the section comes to the toe is
    /// read, so `None` is no proof there.
    pub(super) fn cut_at(&self, s: &Station, within: f64) -> Option<usize> {
        let seen = self.seen(s)?;
        let [f1, f2] = s.feet;
        let [u1, u2] = s.uv;
        [(f1, f2, u1), (f2, f1, u2)]
            .into_iter()
            .zip(self.supports.iter().zip(seen))
            .position(|((foot, other, uv), (sup, seen))| {
                if seen.shape == Shape::Outside {
                    return dip(sup.surface, foot.to_vec(), other - foot, within)
                        .is_some_and(|[b, a, room]| b > 0.0 && (a <= 0.0 || room <= 0.0));
                }
                if seen.shape == Shape::Hollow {
                    return inside(sup.surface, other.to_vec(), within)
                        .is_some_and(|q| q.iter().any(|&v| v <= 0.0));
                }
                let Some(n) = normal_at(sup.surface, uv) else {
                    return false;
                };
                if seen.shape == Shape::Flat {
                    return n.dot(other - foot) * seen.towards <= -within;
                }
                // the sine of the chord's slope past the section's tangent at the toe
                let line = (other - foot).cross(s.tangent);
                let rootward = line * line.dot(s.root - foot).signum();
                let out = n.cross(s.tangent) * sup.side;
                let sine = out.dot(rootward) / (out.length() * line.length());
                if sine <= 0.0 {
                    return false;
                }
                // where the section bends away from the bead; else the chord is in for the leg
                let bend = bend_at(sup.surface, uv, s.tangent).map_or(0.0, |k| -k * seen.towards);
                sine * sup.leg > within && sine * sine >= slope_within(bend, within)
            })
    }

    /// Whether the chord is clear of both supports at every parameter of `span`, at the
    /// joint's legs.
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn clear_over(
        &self,
        span: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Chord, BeadError> {
        let legs = self.legs();
        let [a, b] = span;
        let middle = self.try_station(0.5 * (a + b), legs, None, None, budget, cx)?;
        let Some(seen) = middle.ok().and_then(|s| self.seen(&s)) else {
            return Ok(Chord::NoFeet);
        };
        let law = LegLaw::whole(legs);
        let Some(paired) = self.paired_pieces(law, a, b, budget, cx)? else {
            return Ok(Chord::NoFeet);
        };
        // (ends, halvings for the feet's proof, halvings for the test)
        let mut work: Vec<_> = paired.into_iter().map(|ends| (ends, 0, 0)).collect();
        while let Some((ends, proving, deciding)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            let (proving, deciding) = match self.prove_part(&ends, legs) {
                None if proving >= PROOF_HALVINGS => return Ok(Chord::NoFeet),
                None => (proving + 1, deciding),
                Some(part) => match self.part_clear(&part, seen, deciding, budget, cx)? {
                    Chord::Clear => continue,
                    Chord::Open(i, _)
                        if deciding
                            < match seen.get(i).map(|s| s.shape) {
                                Some(Shape::Any) => BRANCH_HALVINGS,
                                _ => bound::BOUND_HALVINGS,
                            } =>
                    {
                        (proving, deciding + 1)
                    }
                    decided => return Ok(decided),
                },
            };
            let Some(mid) = self.middle_toes(&ends, legs, budget, cx)? else {
                return Ok(Chord::NoFeet);
            };
            let [from, to] = ends;
            work.push(([mid, to], proving, deciding));
            work.push(([from, mid], proving, deciding));
        }
        Ok(Chord::Clear)
    }

    /// The module's test over one part, halved `halved` times.
    fn part_clear(
        &self,
        part: &Part,
        seen: [Seen; 2],
        halved: usize,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Chord, BeadError> {
        let [from, _] = &part.ends;
        let Some((root, tangent, feet)) = self.feet_models(part) else {
            let at = from.first().map_or(Point3::ORIGIN, |t| t.foot);
            return Ok(Chord::Open(0, at));
        };
        let within = cx.doc.resolution().zone().mm();
        let [(f1, n1), (f2, n2)] = feet;
        for (i, ((foot, other, n), seen)) in [(f1, f2, n1), (f2, f1, n2)]
            .into_iter()
            .zip(seen)
            .enumerate()
        {
            let (Some(sup), Some(toe)) = (self.supports.get(i), from.get(i)) else {
                continue;
            };
            let sees = match seen.shape {
                Shape::Outside => match dip(sup.surface, foot, other - foot, within) {
                    Some(q) => {
                        let [b, a, room] = q.map(|v: Model| v.range());
                        if b.hi <= 0.0 || (a.lo > 0.0 && room.lo > 0.0) {
                            Sees::Clear
                        } else if b.lo > 0.0 && (a.hi <= 0.0 || room.hi < 0.0) {
                            Sees::Cuts
                        } else {
                            Sees::Open
                        }
                    }
                    None => Sees::Open,
                },
                Shape::Flat => {
                    let over = n.dot(other - foot) / n.dot(n).sqrt_tm();
                    Sees::all_above(-within, [over.range() * Ivl::from(seen.towards)])
                }
                Shape::Hollow => match inside(sup.surface, other, within) {
                    Some(q) => Sees::all_above(0.0, q.map(|v: Model| v.range())),
                    None => Sees::Open,
                },
                Shape::Any => {
                    let models = [root, tangent, foot, other, n];
                    self.branch_clear(i, (part, halved), &models, seen.towards, budget, cx)?
                }
            };
            match sees {
                Sees::Clear => {}
                Sees::Cuts => return Ok(Chord::Cuts(i, toe.foot)),
                Sees::Open => return Ok(Chord::Open(i, toe.foot)),
            }
        }
        Ok(Chord::Clear)
    }

    /// Whether support `i`'s section from the root to its toe is on the root's side of the
    /// chord's line over `part`, for any surface, the leg's steps as fine as the part is
    /// `halved`: `models` are the root, the joint's derivative, the toe, the other toe and the
    /// support's normal at the toe, which `towards` turns to the bead.
    fn branch_clear(
        &self,
        i: usize,
        (part, halved): (&Part, usize),
        models: &[Vec3<Model>; 5],
        towards: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Sees, BeadError> {
        let [root, tangent, foot, other, n] = *models;
        let [from, to] = &part.ends;
        let (Some(sup), Some(path), Some(a), Some(b)) = (
            self.supports.get(i),
            part.paths.get(i),
            from.get(i),
            to.get(i),
        ) else {
            return Ok(Sees::Open);
        };
        let range = |v: Vec3<Model>| Vec3::new(v.x.range(), v.y.range(), v.z.range());
        // the unit vector square to the chord in the station's plane, towards the root
        let line = (other - foot).cross(tangent);
        let line = line * line.dot(line).sqrt_tm().recip();
        let side = line.dot(root - foot).range();
        let rootward = if side.lo > 0.0 {
            range(line)
        } else if side.hi < 0.0 {
            range(line) * Ivl::from(-1.0)
        } else {
            return Ok(Sees::Open);
        };
        let mut cover = StripCover::with_rays(halved);
        if self
            .prove_chain(i, a, b, sup.leg, path, Some(&mut cover), budget, cx)?
            .is_none()
        {
            return Ok(Sees::Open);
        }
        let within = cx.doc.resolution().zone().mm();
        let toe = range(foot - root);
        if let Some(bend) = cover.bends_away(towards) {
            // the other toe over the tangent at the toe, or so little under it that the chord
            // dips less than `within`, by the least curvature
            let chord = other - foot;
            let over = (n.dot(chord) / n.dot(n).sqrt_tm()).range() * Ivl::from(towards);
            let room =
                chord.dot(chord).range() * Ivl::from(slope_within(bend, within)) - over * over;
            return Ok(if over.lo >= 0.0 || room.lo > 0.0 {
                Sees::Clear
            } else if over.hi < 0.0 && room.hi < 0.0 {
                Sees::Cuts
            } else {
                Sees::Open
            });
        }
        // from the toe's box down: how far under the chord's line the section can have got,
        // each box adding its rate towards the root times its share of the leg. Once that is
        // past `within`, each box itself has to be over the line
        let mut under = Some(0.0_f64);
        let mut sees = Sees::Clear;
        for (k, ray) in cover.rays.iter().flatten().rev().enumerate() {
            let [r0, r1] = ray.rho;
            // the section's direction, and its rate over the line as its distance from the
            // root grows: `P' = d ρ / (w · d)`
            let forth = ray.w.dot(ray.out);
            let rate = ray.out.dot(rootward) * Ivl::new(r0, r1);
            let (step, climbs) = (r1 - r0, forth.lo > 0.0);
            if k == 0 && climbs && (rate / forth).lo * step > within {
                return Ok(Sees::Cuts);
            }
            under = under
                .filter(|_| climbs)
                .map(|u| u + ((rate / forth).hi * step).max(0.0))
                .filter(|&u| u <= within);
            if under.is_some() {
                continue;
            }
            match Sees::all_above(-within, [(ray.w - toe).dot(rootward)]) {
                Sees::Clear => {}
                // (the toe's own box reaches the line)
                Sees::Cuts if k > 0 => return Ok(Sees::Cuts),
                _ => sees = Sees::Open,
            }
        }
        Ok(sees)
    }

    /// The spans of `plan` outside the shaped ends' zones `laws` ([`Joint::toe_laws`]).
    fn whole_spans(plan: &Plan, laws: &[Piece]) -> Vec<[f64; 2]> {
        let cut = |&[mut lo, mut hi]: &[f64; 2]| {
            for zone in laws {
                let (a, b) = (zone.a.min(zone.b), zone.a.max(zone.b));
                if a <= lo && b < hi {
                    lo = lo.max(b);
                } else if b >= hi && a > lo {
                    hi = hi.min(a);
                } else if a <= lo && b >= hi {
                    return None;
                }
            }
            (lo < hi).then_some([lo, hi])
        };
        plan.within.iter().filter_map(cut).collect()
    }

    /// Refuses a flat bead whose chord enters a support: `cut` is what the check stations
    /// found ([`Joint::cut_at`]: the support, its toe there), else the chord is proved clear
    /// over the spans of `plan` outside the zones `laws`.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::ChordCutsFace`]; the feet's own refusal where they are not proved, and
    /// [`BeadUnsupported::ChordNotProved`] where the chord is not decided; budget and stop.
    pub(super) fn chord_clears(
        &self,
        cut: Option<(usize, Point3)>,
        plan: &Plan,
        laws: &[Piece],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        if let Some((i, at)) = cut {
            return Err(self.chord_cuts(i, at, plan, budget, cx)?);
        }
        for span in Self::whole_spans(plan, laws) {
            let (i, at) = match self.clear_over(span, budget, cx)? {
                Chord::Clear => continue,
                Chord::Cuts(i, at) => return Err(self.chord_cuts(i, at, plan, budget, cx)?),
                Chord::Open(i, at) => (i, at),
                Chord::NoFeet => {
                    let [a, b] = span;
                    self.prove_law(LegLaw::whole(self.legs()), a, b, budget, cx)?;
                    (0, self.curve.point(0.5 * (a + b)))
                }
            };
            let face = self.supports.get(i).map(|s| s.face);
            return Err(face.map_or(
                BeadError::Defect(crate::error::BeadDefect::Station),
                |face| BeadError::Unsupported(BeadUnsupported::ChordNotProved { face, at }),
            ));
        }
        Ok(())
    }

    /// The refusal of a chord that enters support `i` near its toe `at`, naming the largest
    /// leg that clears both supports with the other kept: the leg on `i` where its section
    /// curves out to the chord, the other face's where the other toe is behind a plane or
    /// outside a bore.
    fn chord_cuts(
        &self,
        i: usize,
        at: Point3,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        let defect = || BeadError::Defect(crate::error::BeadDefect::Station);
        let cuts = self.supports.get(i).ok_or_else(defect)?;
        let own = match (cuts.surface, self.seen_at(plan, budget, cx)?) {
            (Surface::Plane(_), _) => false,
            (_, Some(seen)) => seen.get(i).is_none_or(|s| s.shape != Shape::Hollow),
            _ => true,
        };
        let on = if own { i } else { 1 - i };
        let shrunk = self.supports.get(on).ok_or_else(defect)?;
        let fit = self.leg_clear(on, plan, budget, cx)?;
        Ok(BeadError::Refused(BeadRefusal::ChordCutsFace {
            cuts: cuts.face,
            at,
            face: shrunk.face,
            leg: Length::from_mm(shrunk.leg),
            fit: fit.map(Length::from_mm),
        }))
    }

    /// `refused` (side `i`'s refusal at a check station) with the leg a "no toe" names taken
    /// down, where the bead is `flat`, until its chord is proved clear too: a leg a retry
    /// passes. Any other refusal is as it is.
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn no_toe_chord(
        &self,
        i: usize,
        flat: bool,
        mut refused: BeadError,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        if let BeadError::Refused(BeadRefusal::NoToe { fit, .. }) = &mut refused
            && let Some(leg) = fit.map(Length::mm).filter(|_| flat)
        {
            let trial = self.with_leg(i, leg);
            if !trial.chord_proved(budget, cx)? {
                *fit = trial.leg_clear(i, plan, budget, cx)?.map(Length::from_mm);
            }
        }
        Ok(refused)
    }

    /// [`Joint::seen`] at the middle of `plan`'s first span.
    fn seen_at(
        &self,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[Seen; 2]>, BeadError> {
        let Some(&[a, b]) = plan.within.first() else {
            return Ok(None);
        };
        let s = self.try_station(0.5 * (a + b), self.legs(), None, None, budget, cx)?;
        Ok(s.ok().and_then(|s| self.seen(&s)))
    }

    /// The largest leg on support `on` whose chords clear both supports at the check
    /// stations, not even touching, taken down until the bead's feet and chord are proved at it
    /// over every span; `None` where none is.
    fn leg_clear(
        &self,
        on: usize,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<f64>, BeadError> {
        let Some(asked) = self.supports.get(on).map(|s| s.leg) else {
            return Ok(None);
        };
        let ts = self.check_stations(&plan.within);
        let clear = |leg: f64, budget: &mut Budget| -> Result<bool, BeadError> {
            let trial = self.with_leg(on, leg);
            let mut near: Option<Station> = None;
            for &t in &ts {
                cx.stop.check()?;
                match trial.try_station(t, trial.legs(), near.as_ref(), None, budget, cx)? {
                    Ok(s) if trial.cut_at(&s, 0.0).is_none() => near = Some(s),
                    _ => return Ok(false),
                }
            }
            Ok(true)
        };
        let (mut lo, mut hi) = (0.0_f64, asked);
        for _ in 0..FIT_STEPS {
            if hi - lo <= FIT_BRACKET * hi {
                break;
            }
            let mid = 0.5 * (lo + hi);
            if clear(mid, budget)? {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let zone = cx.doc.resolution().zone().mm();
        for share in FIT_SHARES {
            let leg = lo * (1.0 - share);
            if leg <= zone {
                return Ok(None);
            }
            if self.with_leg(on, leg).chord_proved(budget, cx)? {
                return Ok(Some(leg));
            }
        }
        Ok(None)
    }

    /// Whether the feet and the chord are proved over every segment at the joint's legs.
    fn chord_proved(&self, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, BeadError> {
        for span in self.segments() {
            let [a, b] = span;
            match self.prove_law(LegLaw::whole(self.legs()), a, b, budget, cx) {
                Ok(_) => {}
                Err(BeadError::Refused(_) | BeadError::Unsupported(_)) => return Ok(false),
                Err(e) => return Err(e),
            }
            if !matches!(self.clear_over(span, budget, cx)?, Chord::Clear) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}
