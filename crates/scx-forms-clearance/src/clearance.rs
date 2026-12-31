// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-forms/src/form_clearance.rs` (pin a04dce878a,
// #32523), which has no upstream. Changes: the pin's `ControlCage` is scx's [`Cage`] with the bound
// on its coordinates' rounding passed beside it, and its `Links` are [`Incidence`], made once by
// [`asked`] (which also refuses what the pin's `creases_checked` does, and the cage's other rules
// with it: before the answers that need no surface, where the pin refuses those later). The body
// is read, never changed (the pin makes its missing UV trims). The kernel's cancel token is the
// caller's [`Stop`]; the body's measures run on an unlimited budget, as the pin's have none.
// Errors are [`ClearanceError`].
//! Whether a subdivision surface keeps a distance from a body, over the whole surface and
//! decided only where it is proved ([`clearance`]).
//!
//! **What is proved.** `sd(x)` is the distance of `x` from the body's material, negative inside
//! it. For an offset `o` and a tolerance `T`, [`Answer::Kept`] states for every point `x` of the
//! limit surface over the faces asked about:
//!
//! - `o >= 0`: `sd(x) >= o - T`. For `o = 0` the surface may touch the body and cuts at most `T`
//!   into it.
//! - `o < 0`: `sd(x) <= o + T`: inside the material everywhere, at least `|o| - T` deep.
//! - a body without material (a sheet), `o > T`: the distance from it is at least `o - T`.
//!
//! **How.** The surface is cut into cells ([`scx_forms_model::cells`]) and the body's faces into
//! pieces ([`crate::target`]), each in the hull of its control points. Every cell must be at
//! least `g` from every piece of every face, by a plane between the two hulls
//! ([`crate::separate`]), or be split. A plane loses how far a cell is bent, not how large it
//! is, so a flat fit exactly at the offset is proved on its first cells, and a concentric one on
//! cells of about `sqrt(8 T r)`. A pin or a ridge has pieces of its own, so a cell it goes
//! through is never separated from them, however thin it is.
//!
//! Then the side. A connected part of the surface all of which is at least `g` from every face is
//! on one side of the material: to change sides it would have to cross a face, or pass between
//! two faces at their edge. A gap there is within the edge's tolerance of the edge's curve, and
//! the curve within it of each face, so for `g` above twice the body's largest tolerance no path
//! passes. One point of each part is classified.
//!
//! With `g = |o| - T` that is the statement. Where `|o| - T` is not above twice the tolerance (the
//! surface may touch), a *shadow* is proved in its place: every control point moved by at most
//! `t < T` away from where the surface must not be. The surface is a mean of its control points,
//! so no point of it moves farther than `t`, and a shadow proved on the right side and
//! `max(|o| - T + t, 2 tolerance)` from every face proves `sd >= o - T` (or its mirror image) for
//! the surface.
//!
//! **What is measured.** [`Answer::Broken`] means that a point of the surface was measured
//! ([`closest_to_points`] and the body's classification) too near or on the wrong side. Neither
//! proved nor broken is [`Answer::Unproven`], with the reason. scx's closest point on a curved
//! face whose foot is off the face is its boundary's nearest point, an upper bound of the
//! distance (`Nearest::exact` false): it is taken where an upper bound can only make a place
//! look farther on the side asked for, and not at all on the other side (module `measured`).
//!
//! Every bound includes its rounding; a comparison with NaN proves nothing. The work is counted in
//! looks, each at one cell or one point of the surface; the answers about one edit share
//! [`MAX_LOOKS`] of them. It polls the caller's stop. No recursion.

use std::collections::{BTreeSet, VecDeque};

use scx_bodyq::{classified_material, classify_point, closest_to_points};
use scx_brep::{Brep, FaceId};
use scx_forms_model::cells::{Cell, Cut, Place, Weights, largest};
use scx_forms_model::{Cage, Incidence};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::ClearanceError;
use crate::target::{Near, Target, boxed};

const OP: &str = "clearance";

/// The looks to begin with for all answers about one edit. Each answer takes at most half of those
/// left, so there are some for the next.
pub const MAX_LOOKS: usize = 1 << 20;
/// The places measured exactly for the smallest distance reported.
const MEASURED: usize = 16;
/// The most times the cells around those places are cut for it.
const LOWERED: usize = 24;
/// Cells waiting beyond which the newest is taken first, so few wait.
const WAITING: usize = 1 << 14;

/// Why nothing was proved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Why {
    /// The looks were used up, the body's tree of pieces is full, or cells stayed undecided down
    /// to the smallest.
    WorkLimit,
    /// A face of the body has no form whose control points enclose it, or no boundary (a whole
    /// sphere or torus without a loop), which the body's closest-point measure does not see.
    TargetSurface,
    /// The body's own tolerance is too coarse for the offset and tolerance asked.
    TargetTolerance,
    /// The side of the material a part of the surface lies on was not decided.
    Side,
    /// The body is a sheet: at an offset of nothing it has no side to keep to.
    Sheet,
}

/// The answer of [`clearance`] (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Answer {
    /// Proved for the whole surface asked about.
    Kept,
    /// A point of the surface was measured that does not keep it.
    Broken,
    /// Neither.
    Unproven(Why),
}

/// What [`clearance`] found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Clearance {
    /// Whether the offset is kept.
    pub answer: Answer,
    /// Of the places measured the one that keeps it least: its signed distance from the material
    /// and where it is. The surface may be a little lower between the places measured; what
    /// holds for all of it is the answer. Where the body gives a distance only as an upper bound
    /// (a curved face's boundary point, its foot being off it) the value is an upper bound of
    /// the place's value on the side asked for: the bound itself on that side, and 0 on the
    /// other, where the place is known to be but not how deep. So a place is never shown lower
    /// than it is, and a Broken from it is sound.
    pub least: Option<(f64, Point3)>,
    /// How many cells of the surface were compared with the body.
    pub cells: usize,
}

/// What is asked of the surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Want {
    /// The distance to keep from the material; negative: how deep to stay in it.
    pub offset: f64,
    /// How much of it may be missing.
    pub tolerance: f64,
}

/// The distances a proof works with. Values are on the side asked for: `side * sd`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Goal {
    /// 1 to stay outside the material, -1 to stay in it.
    pub(crate) side: f64,
    /// The distance every cell must be proved to have.
    pub(crate) floor: f64,
    /// The distance aimed at.
    pub(crate) aim: f64,
    /// How far the shadow's control points are moved; 0 for none.
    pub(crate) shift: f64,
    /// The least value of the surface itself that is not broken.
    pub(crate) least: f64,
    /// The tolerance asked for.
    pub(crate) tolerance: f64,
}

/// A refusal of the request.
const fn invalid(why: &'static str) -> ClearanceError {
    ClearanceError::Invalid { op: OP, why }
}

impl Want {
    /// Refuses distances that are none.
    fn checked(self) -> Result<Self, ClearanceError> {
        let Self { offset, tolerance } = self;
        if !(offset.is_finite() && tolerance.is_finite() && tolerance > 0.0) {
            return Err(invalid(
                "the offset is finite and the tolerance finite and positive",
            ));
        }
        Ok(self)
    }
}

/// The request, refused before any work and before any answer of "not proved": distances that
/// are distances, faces the cage has, and a cage its rules take (creases with a sharpness among
/// them), whose incidence it returns.
///
/// # Errors
///
/// [`ClearanceError::Invalid`] for the distances or a face; [`ClearanceError::Cage`] for the
/// cage ([`Cage::incidence`]).
pub(crate) fn asked(cage: &Cage, faces: &[usize], want: Want) -> Result<Incidence, ClearanceError> {
    want.checked()?;
    if faces.iter().any(|&face| face >= cage.faces.len()) {
        return Err(invalid("a face the cage does not have"));
    }
    Ok(cage.incidence()?)
}

impl Goal {
    /// The goal of a request whose distances are distances ([`asked`]), or why the target
    /// leaves it unproved.
    pub(crate) fn new(want: Want, target: &Target) -> Result<Self, Why> {
        let Want { offset, tolerance } = want;
        let reach = offset.abs();
        let side = if offset < 0.0 { -1.0 } else { 1.0 };
        // above twice the body's tolerance no path slips between two faces (module docs)
        let passable = 2.0 * target.tolerance * (1.0 + 1e-9);
        let direct = Self {
            side,
            floor: reach - tolerance,
            aim: reach,
            shift: 0.0,
            least: reach - tolerance,
            tolerance,
        };
        if direct.floor > passable {
            return if target.solid || offset > 0.0 {
                Ok(direct)
            } else {
                Err(Why::Sheet)
            };
        }
        if !target.solid {
            return Err(Why::Sheet);
        }
        let shift = tolerance * (1.0 - 1.0 / 1024.0);
        let floor = (reach - (tolerance - shift)).max(passable);
        if floor >= reach + 0.75 * shift {
            return Err(Why::TargetTolerance);
        }
        Ok(Self {
            floor,
            aim: reach + shift,
            shift,
            ..direct
        })
    }
}

/// A place of the surface and how it stands, as [`Target::seen`] sees it.
#[derive(Clone, Debug)]
pub(crate) struct Find {
    /// The place.
    pub(crate) place: Place,
    /// Its distance on the side asked for.
    pub(crate) value: f64,
    /// The unit direction in which that distance grows fastest.
    pub(crate) away: Vec3,
}

/// What looking at the surface's cells found.
pub(crate) struct Exam {
    /// Every cell was proved far enough from every face.
    pub(crate) clear: bool,
    /// A cell's middle could not be seen: the target's tree is full.
    pub(crate) blind: bool,
    /// The cells whose middles stand lowest, lowest first.
    lowest: Vec<Low>,
}

/// A cell, where it is and how its middle stands.
#[derive(Clone)]
struct Low {
    value: f64,
    place: Place,
    cell: Cell,
}

/// Keeps what `low` makes if its `value` is among the [`MEASURED`] lowest.
fn keep_low(lowest: &mut Vec<Low>, value: f64, low: impl FnOnce() -> Low) {
    if lowest.len() >= MEASURED && lowest.last().is_some_and(|last| last.value <= value) {
        return;
    }
    lowest.push(low());
    lowest.sort_by(|a, b| a.value.total_cmp(&b.value));
    lowest.truncate(MEASURED);
}

/// Whether a cell low enough to be a find is cut further.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Depth {
    /// Only until it is small beside what is missing: enough to know where that is.
    Coarse,
    /// Until it is proved or measured to be broken.
    Full,
}

/// A cell waiting to be looked at.
struct Open {
    cell: Cell,
    cuts: Vec<Cut>,
    face: usize,
    near: Vec<Near>,
}

/// A surface about the target's origin: its cage, the bound on its coordinates' rounding and
/// its incidence.
#[derive(Clone, Copy)]
pub(crate) struct Form<'c> {
    pub(crate) cage: &'c Cage,
    pub(crate) error: f64,
    pub(crate) inc: &'c Incidence,
}

/// A body made ready.
pub(crate) struct Work<'a> {
    body: &'a Brep,
    pub(crate) target: Target,
    pub(crate) goal: Goal,
    /// The looks left, and how many of them are not this work's.
    pub(crate) looks: &'a mut usize,
    pub(crate) spared: usize,
    stop: &'a Stop,
}

/// A cage point about the origin as a vector.
fn about_origin(p: Point3) -> Vec3 {
    p - Point3::ORIGIN
}

impl<'a> Work<'a> {
    /// The work on half of `looks`.
    pub(crate) fn new(
        body: &'a Brep,
        target: Target,
        goal: Goal,
        looks: &'a mut usize,
        stop: &'a Stop,
    ) -> Self {
        let spared = *looks - *looks / 2;
        Self {
            body,
            target,
            goal,
            looks,
            spared,
            stop,
        }
    }

    /// The caller's stop as the target's `ask`.
    fn ask(stop: &Stop) -> impl FnMut() -> Result<(), ClearanceError> + '_ {
        move || Ok(stop.check()?)
    }

    /// Takes a look; `false` when none is left. Polls the stop.
    pub(crate) fn look(&mut self) -> Result<bool, ClearanceError> {
        if self.looks.trailing_zeros() >= 5 {
            self.stop.check()?;
        }
        let left = *self.looks > self.spared;
        if left {
            *self.looks -= 1;
        }
        Ok(left)
    }

    /// Runs `f` with the larger half of the work's looks left kept back for what comes after it.
    fn sparing<R>(
        &mut self,
        f: impl FnOnce(&mut Self) -> Result<R, ClearanceError>,
    ) -> Result<R, ClearanceError> {
        let spared = self.spared;
        let left = self.looks.saturating_sub(spared);
        self.spared += left - left / 2;
        let out = f(self);
        self.spared = spared;
        out
    }

    /// The target seen from `x` to `accuracy` ([`Target::seen`]).
    pub(crate) fn seen(
        &mut self,
        x: Vec3,
        accuracy: f64,
    ) -> Result<Option<crate::target::Seen>, ClearanceError> {
        self.target
            .seen(self.body, x, accuracy, &mut Self::ask(self.stop))
    }

    /// How the surface's `faces` stand against the target: every cell is proved at least the
    /// goal's floor from every face, or looked at in its middle and cut. Places below the aim go
    /// to `finds`. A coarse look takes at most half of the work's looks, so one hard place does not
    /// end the work.
    pub(crate) fn examine(
        &mut self,
        form: Form<'_>,
        faces: &[usize],
        depth: Depth,
        mut finds: Option<&mut Vec<Find>>,
    ) -> Result<Exam, ClearanceError> {
        let Goal {
            side,
            floor,
            aim,
            tolerance,
            ..
        } = self.goal;
        let fine = 0.125 * tolerance;
        let spared = self.spared;
        if depth == Depth::Coarse {
            self.spared += self.looks.saturating_sub(spared) / 2;
        }
        let mut exam = Exam {
            clear: true,
            blind: false,
            lowest: Vec::new(),
        };
        let mut waiting = VecDeque::new();
        let mut largest_cell = 0.0_f64;
        for &face in faces {
            let cell = Cell::of_face(form.cage, form.error, form.inc, face)?;
            largest_cell = largest_cell.max(diagonal(cell.points()));
            waiting.push_back(Open {
                cell,
                cuts: Vec::new(),
                face,
                near: self.target.all(),
            });
        }
        let mut worst = f64::INFINITY;
        while let Some(open) = if waiting.len() > WAITING {
            waiting.pop_back()
        } else {
            waiting.pop_front()
        } {
            if !self.look()? {
                exam.clear = false;
                break;
            }
            let Open {
                cell,
                cuts,
                face,
                near,
            } = open;
            let bend = cell.bend();
            // a cell is cut small where little is to spare, so the pieces near it become as fine
            let size = diagonal(cell.points());
            let points: Vec<Vec3> = cell.points().iter().map(|&p| about_origin(p)).collect();
            let near = self.target.not_clear(
                self.body,
                (&points, cell.error, bend),
                &near,
                (floor, fine.min(0.05 * size)),
                &mut Self::ask(self.stop),
            )?;
            // (the middle of a whole face is looked at even when the face is clear: it may be
            // far from the boundary on the wrong side of it)
            if near.is_empty() && !cuts.is_empty() {
                continue;
            }
            let x = about_origin(cell.centre()?);
            let Some(seen) = self.seen(x, fine)? else {
                (exam.clear, exam.blind) = (false, true);
                break;
            };
            let mut value = side * seen.distance;
            if value < floor && depth == Depth::Full {
                // the last word is the body's own; without it only the planes decide
                value = match self.measured(&[x])?.first() {
                    Some(&Some(distance)) => side * distance,
                    _ => aim,
                };
            }
            worst = worst.min(value);
            let place = || Place {
                face,
                cuts: cuts.clone(),
            };
            keep_low(&mut exam.lowest, value, || Low {
                value,
                place: place(),
                cell: cell.clone(),
            });
            if let Some(finds) = finds.as_mut().filter(|_| value < aim - 0.1 * tolerance) {
                finds.push(Find {
                    place: place(),
                    value,
                    away: seen.away * side,
                });
            }
            if value < floor {
                exam.clear = false;
                if depth == Depth::Full {
                    break;
                }
            }
            if near.is_empty() {
                continue;
            }
            let missing = aim - worst;
            if depth == Depth::Coarse
                && worst < floor
                && bend < 0.25 * missing
                && size < (4.0 * missing).max(largest_cell / 6.0)
            {
                exam.clear = false;
                continue;
            }
            if size < 0.25 * tolerance {
                exam.clear = false;
                continue;
            }
            for (cut, cell) in cell.split(0.1 * tolerance)? {
                let mut cuts = cuts.clone();
                cuts.push(cut);
                waiting.push_back(Open {
                    cell,
                    cuts,
                    face,
                    near: near.clone(),
                });
            }
        }
        self.spared = spared;
        Ok(exam)
    }

    /// The lowest places around `lowest`, found by cutting their cells as long as that leads lower:
    /// for the distance told, not for the proof.
    fn lower(&mut self, mut lowest: Vec<Low>) -> Result<Vec<Low>, ClearanceError> {
        let fine = 0.1 * self.goal.tolerance;
        let least = |lowest: &[Low]| lowest.first().map_or(f64::INFINITY, |low| low.value);
        let mut cells = lowest.clone();
        let mut still = 0;
        'cutting: for _ in 0..LOWERED {
            let before = least(&lowest);
            let mut next = Vec::new();
            for low in &cells {
                for (cut, cell) in low.cell.split(fine)? {
                    if !self.look()? {
                        break 'cutting;
                    }
                    let Some(seen) = self.seen(about_origin(cell.centre()?), fine)? else {
                        continue;
                    };
                    let mut place = low.place.clone();
                    place.cuts.push(cut);
                    let value = self.goal.side * seen.distance;
                    keep_low(&mut next, value, || Low { value, place, cell });
                }
            }
            cells = next;
            for low in &cells {
                keep_low(&mut lowest, low.value, || low.clone());
            }
            still = if least(&lowest) < before - fine {
                0
            } else {
                still + 1
            };
            if still == 3 {
                break;
            }
        }
        Ok(lowest)
    }

    /// The cage whose surface is proved: `form`'s, or its shadow.
    pub(crate) fn shadow(
        &mut self,
        form: Form<'_>,
        faces: &[usize],
    ) -> Result<Cage, ClearanceError> {
        let Goal {
            side,
            shift,
            tolerance,
            ..
        } = self.goal;
        let mut moved = form.cage.clone();
        if shift == 0.0 {
            return Ok(moved);
        }
        for v in form.inc.ring_points(form.cage, faces) {
            let Some(&from) = moved.points.get(v) else {
                continue;
            };
            // where several faces are as near, away from all of them: each look from where the
            // last move led finds the one left too near
            let (mut sum, mut by) = (Vec3::ZERO, Vec3::ZERO);
            for _ in 0..4 {
                if !self.look()? {
                    break;
                }
                let Some(seen) = self.seen(about_origin(from) + by, 0.02 * tolerance)? else {
                    break;
                };
                sum += seen.away * side;
                let Some(unit) = sum.normalized() else { break };
                by = unit * (shift * (1.0 - gamma(16)));
            }
            if let Some(point) = moved.points.get_mut(v) {
                *point = from + by;
            }
        }
        Ok(moved)
    }

    /// `points` (about the origin) measured on the body itself: each one's signed distance from
    /// the material; `None` where the body gives no answer. A distance that is only an upper
    /// bound over the whole body (a curved face's boundary point, its foot being off it, or the
    /// least of the faces while such a face may be nearer: [`closest_to_points`]'s `exact`) is
    /// taken on the side asked for, where it can only make the place look farther; on the other
    /// side it is no bound of the depth, and the place counts 0, the most it can be there: the
    /// side alone breaks a request that allows no depth.
    fn measured(&mut self, points: &[Vec3]) -> Result<Vec<Option<f64>>, ClearanceError> {
        let faces: Vec<FaceId> = self.body.faces().map(scx_brep::Face::id).collect();
        let at: Vec<Point3> = points.iter().map(|&p| self.target.origin + p).collect();
        let found = closest_to_points(self.body, &faces, &at, &mut Budget::unlimited(), self.stop)?;
        let inside = if self.target.solid {
            self.inside(points)?
        } else {
            vec![Some(false); points.len()]
        };
        let side = self.goal.side;
        let mut out = Vec::with_capacity(points.len());
        for (found, inside) in found.into_iter().zip(inside) {
            let Ok(Some(found)) = found else {
                out.push(None);
                continue;
            };
            let (distance, exact) = (found.distance.mm(), found.exact);
            let signed = match inside {
                Some(true) if distance > 0.0 => Some(-distance),
                Some(_) => Some(distance),
                // (on the boundary to within the classification's tolerance: the distance is
                // measured, its side is not. Taken on the side asked for it is too low only
                // where it is too low on either side, so it breaks nothing the other side keeps)
                None if distance <= 2.0 * self.target.tolerance => Some(side * distance),
                None => None,
            };
            // (an upper bound of the distance is an upper bound of the value on the side asked
            // for only where the place is on that side; on the other the value is below 0)
            out.push(signed.map(|d| if exact || side * d >= 0.0 { d } else { 0.0 }));
        }
        Ok(out)
    }

    /// Whether each of `points` (about the origin) is in the material; `None` on its boundary or
    /// where that is not decided.
    fn inside(&mut self, points: &[Vec3]) -> Result<Vec<Option<bool>>, ClearanceError> {
        let mut out = Vec::with_capacity(points.len());
        for &p in points {
            self.stop.check()?;
            let at = self.target.origin + p;
            let class = classify_point(self.body, at, &mut Budget::unlimited(), self.stop);
            out.push(classified_material(self.body, class)?);
        }
        Ok(out)
    }

    /// Whether each connected part of `faces`, all of it proved clear, is on the side asked for:
    /// one point of each, the middle of its first face.
    pub(crate) fn on_its_side(
        &mut self,
        form: Form<'_>,
        faces: &[usize],
    ) -> Result<Option<bool>, ClearanceError> {
        if !self.target.solid {
            return Ok(Some(true));
        }
        let mut middles = Vec::new();
        for face in form.inc.parts(faces) {
            let cell = Cell::of_face(form.cage, form.error, form.inc, face)?;
            middles.push(about_origin(cell.centre()?));
        }
        for inside in self.inside(&middles)? {
            match inside {
                None => return Ok(None),
                Some(inside) if inside != (self.goal.side < 0.0) => return Ok(Some(false)),
                Some(_) => {}
            }
        }
        Ok(Some(true))
    }
}

/// The diagonal of the points' box.
fn diagonal(points: &[Point3]) -> f64 {
    let points: Vec<Vec3> = points.iter().map(|&p| about_origin(p)).collect();
    let (low, high) = boxed(&points, 0.0);
    (high - low).length()
}

/// The cage about `origin`, and the bound on its coordinates' rounding from `error`, the cage's.
pub(crate) fn about(cage: &Cage, error: f64, origin: Point3) -> (Cage, f64) {
    let far = largest(&cage.points).max(largest(&[origin]));
    let mut moved = cage.clone();
    for p in &mut moved.points {
        *p = Point3::ORIGIN + (*p - origin);
    }
    // the difference, and the shadow's sum after it
    (moved, error + gamma(4) * 2.0 * far)
}

/// The middle of the body's and the surface's points: what coordinates are taken about.
pub(crate) fn common_origin(body: &Brep, cage: &Cage) -> Result<Point3, ClearanceError> {
    let mut points: Vec<Vec3> = cage.points.iter().map(|&p| about_origin(p)).collect();
    points.extend(body.vertices().map(|v| about_origin(v.point())));
    let (low, high) = boxed(&points, 0.0);
    let middle = Point3::ORIGIN + (low + high) * 0.5;
    if middle.is_finite() {
        Ok(middle)
    } else {
        Err(invalid("a point is not finite"))
    }
}

/// Whether the limit surface over `faces` of `cage` (each coordinate within `error` of its
/// exact value) keeps `want` from `body` (module docs), with at most half of the `looks` left
/// ([`MAX_LOOKS`] for a first answer), which it counts down.
///
/// # Errors
///
/// [`ClearanceError::Invalid`] for an offset or tolerance that is not a distance or a face the
/// cage does not have; [`ClearanceError::Cage`] for a cage its rules refuse; those of the
/// body's measures; [`ClearanceError::Cancelled`] once `stop` is set.
pub fn clearance(
    body: &Brep,
    (cage, error): (&Cage, f64),
    faces: &[usize],
    want: Want,
    looks: &mut usize,
    stop: &Stop,
) -> Result<Clearance, ClearanceError> {
    let unproven = |why| Clearance {
        answer: Answer::Unproven(why),
        least: None,
        cells: 0,
    };
    let inc = asked(cage, faces, want)?;
    let origin = common_origin(body, cage)?;
    let Some(target) = Target::new(body, origin, &mut Work::ask(stop))? else {
        return Ok(unproven(Why::TargetSurface));
    };
    let goal = match Goal::new(want, &target) {
        Ok(goal) => goal,
        Err(why) => return Ok(unproven(why)),
    };
    let faces: Vec<usize> = faces
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let (surface, error) = about(cage, error, origin);
    let form = Form {
        cage: &surface,
        error,
        inc: &inc,
    };
    let mut work = Work::new(body, target, goal, looks, stop);
    let proved = work.shadow(form, &faces)?;
    let shadow = Form {
        cage: &proved,
        ..form
    };
    let mut weights = Weights::new(&surface, &inc);
    let mut least: Option<(f64, Point3)> = None;
    let mut cells = 0;
    let mut answer = Answer::Unproven(Why::WorkLimit);
    for depth in [Depth::Coarse, Depth::Full] {
        let before = *work.looks;
        let exam = work.examine(shadow, &faces, depth, None)?;
        cells += before - *work.looks;
        // the lowest places, on the surface itself and measured on the body itself; after the
        // coarse look they leave the full look, which decides, the larger half of the looks
        let lowest = if depth == Depth::Coarse {
            work.sparing(|work| work.lower(exam.lowest))?
        } else {
            work.lower(exam.lowest)?
        };
        let mut at = Vec::new();
        for low in lowest {
            let row = weights.of_watched(&low.place, Work::ask(stop))?;
            at.push(
                row.into_iter()
                    .filter_map(|(id, w)| Some(about_origin(*surface.points.get(id)?) * w))
                    .fold(Vec3::ZERO, |sum, p| sum + p),
            );
        }
        for (&x, distance) in at.iter().zip(work.measured(&at)?) {
            if let Some(distance) = distance
                && least.is_none_or(|(d, _)| goal.side * distance < goal.side * d)
            {
                least = Some((distance, origin + x));
            }
        }
        // A place is measured where the stored control points put it. The exact ones may be
        // `error` off in each coordinate, a point of the surface, a mean of them, as much, so its
        // distance by at most sqrt(3) < 1.75 times that: only a place lower by more is broken.
        let doubt = 1.75 * error * (1.0 + gamma(4));
        if least.is_some_and(|(d, _)| goal.side * d < goal.least - doubt) {
            answer = Answer::Broken;
            break;
        }
        if exam.clear {
            answer = match work.on_its_side(shadow, &faces)? {
                Some(true) => Answer::Kept,
                Some(false) => Answer::Broken,
                None => Answer::Unproven(Why::Side),
            };
            break;
        }
    }
    Ok(Clearance {
        answer,
        least,
        cells,
    })
}

#[cfg(test)]
#[path = "clearance_tests.rs"]
mod tests;
