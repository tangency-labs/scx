// Written for solidcorex. Apache-2.0.
//! A concave round whose end lies on the wall of an opening cut beside it, carried on across
//! the opening as if the opening were cut after the round (row `PF4577`, the pin's
//! `blend::past_opening` and solidcore-ops `past_opening::round_past_opening`,
//! tangency-labs/solidcraft #20515, pin #31193).
//!
//! A concave round along the edge where two faces meet ends where that edge meets a third
//! face, the end face. Where the end face is the wall of an opening (a pocket or a slot cut
//! down into the part past the edge's end), the round's two faces fall away into the opening
//! there and the blend refuses the End (the rail overflows the side edge,
//! [`crate::GeomError::OverflowsSideEdge`], or leaves its face there). The round the part is
//! drawn for is the one on the part before the opening was cut, the opening then cut through
//! it. [`plan`] decides where that applies and measures it; [`round_past_opening`] then:
//!
//! 1. builds the opening's column: the floor's outline seen along the walls' direction
//!    ([`crate::fill_past_rim::faces_profile`]) extruded along it from below the floor to
//!    above the end face. Its sides are the opening's walls' own surfaces, so it lies within
//!    the part's own outline wherever the walls do;
//! 2. fills the column with the material of the round's two faces carried on ([`Support`]:
//!    what lies behind a plane, or within or outside a cylinder or cone), below the faces the
//!    walls rise to over the floor (the lids, the part's top the opening was cut down from),
//!    and joins again the part's curves the fill parted at the column's sides;
//! 3. rounds the picked edges and their run-on inside the column on that body;
//! 4. cuts the opening again: the column less the part as it was, short of any other blend the
//!    column reaches, one across a channel or on the far side of a round foot
//!    ([`short_of_others`]);
//! 5. heals the curve cusps the cut leaves where an opening's rim touches the chain
//!    ([`cusps_healed`], the pin's `heal_curve_cusps`, T-7369), a failed heal keeping the
//!    body as it was (pin #34868, row PF5686).
//!
//! The faces' kinds that decide and build it (the round's two faces, the walls, the floor and
//! the lids) are read only from surfaces that are exactly a plane, cylinder or cone (the pin's
//! `exact_implicit_of`, #31193): a B-spline face does not decide it, and the refusal stands.
//! Every step that gives nothing (no plan, a Boolean, a prism, the round on the filled part)
//! leaves the blend's own refusal standing; only a stop or the budget ends the route with its
//! own cause. Tried after the blend's refusal, where the pin tries it (after the rounds in
//! turns, before the full round): the pin's own retry, each face it makes owing
//! [`Owed::PinRetry`].
//!
//! pin-shape: the pin marks the made faces with an attribute carried through the last cut;
//! here they are followed through the composed [`Changes`].

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{PointClass, classify_point_under, closest_to_point, face_contains, tight_box};
use scx_boolean::{BooleanOp, NoItems, Tool, boolean, split};
use scx_brep::op::{Cx, Done, NotHonoured, Report, Warning, WarningKind, settle};
use scx_brep::{Brep, Changes, EdgeId, Entity, FaceId, KeptIndex, Origin, RegionId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_make::{Span, Turn};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Place, Region, Segment};
use scx_repair::heal_cusps_kept;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::balance::on_balance;
use crate::carry_on::{own, stopped, stops};
use crate::chain::seam_continuation;
use crate::fill_past_rim::{Ruling, SQUARE, faces_profile, frame_square_to, seen, walls_direction};
use crate::insert::{Blended, InsertError, MadeFace};
use crate::made_corner::MadeCorner;
use crate::plan::{Character, character};
use crate::round_into_wall::{Pick, carried};
use crate::{Bend, BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size};

pub(crate) mod lone_piece;
mod own_ends;
pub(crate) mod past_bevel;
pub(crate) mod past_face;
pub(crate) mod past_side;
mod put_back;
pub(crate) mod rim_past_edge;
mod shares;
pub(crate) mod slot;
pub(crate) mod standing;
mod unpicked;

/// How far the column reaches past the floor below and the end face above, and the support
/// solids past the column, in radii of the round (the pin's `MARGIN`).
const MARGIN: f64 = 4.0;

/// How near the picked edges' middles lie to the filled part's edges that carry them, and the
/// walls' top edges to the floor's outline, in sizes of the part (the pin's `FIND`).
const FIND: f64 = 1e-6;

/// The pin's `TURN_OVER_ANGLE`, 2 degrees: the tangent chain's join angle for the run-on.
const TURN_OVER_ANGLE: f64 = 0.034_906_585_039_886_59;

/// The rounding allowed a height worked in `f64`, in sizes of what it is worked from.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// A plane, or a cone about a line (a cylinder where `tan` is 0): `radius + tan h` from the
/// axis at height `h` along `axis` from `origin` (the pin's `Implicit` of those kinds).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Quadric {
    Plane {
        origin: Point3,
        normal: Vec3,
    },
    Cone {
        origin: Point3,
        axis: Vec3,
        radius: f64,
        tan: f64,
    },
}

impl Quadric {
    /// The face's surface, exactly a plane, cylinder or cone (the pin's
    /// `exact_implicit_of`); `None` for another kind.
    fn of(body: &Brep, f: FaceId) -> Option<Self> {
        Self::from_surface(body.face(f)?.surface())
    }

    /// [`Self::of`] a surface.
    fn from_surface(s: &Surface) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => Self::Plane {
                origin: p.frame().origin(),
                normal: p.frame().z().into(),
            },
            Surface::Cylinder(c) => Self::Cone {
                origin: c.frame().origin(),
                axis: c.frame().z().into(),
                radius: c.radius().mm(),
                tan: 0.0,
            },
            // the height runs along the frame's z axis in the surface's sense
            Surface::Cone(c) => Self::Cone {
                origin: c.frame().origin(),
                axis: Vec3::from(c.frame().z()) * c.sense().sign(),
                radius: c.radius().mm(),
                tan: c.slope(),
            },
            _ => return None,
        })
    }

    /// Whether the plane through `o` with the unit normal `n` supports the surface over the heights
    /// `at` stand at along its axis: no point of it there is above the plane by more than the
    /// rounding of the coordinates. A section across the axis is a circle, whose highest point's
    /// height over the plane is linear along the axis, so the two end heights tell. Only on the
    /// nappe where the radius is above zero; `false` for a plane, or for no place.
    fn under(&self, o: Point3, n: Vec3, at: &[Point3]) -> bool {
        let Self::Cone {
            origin,
            axis,
            radius,
            tan,
        } = *self
        else {
            return false;
        };
        let Some(over) = at
            .iter()
            .map(|&p| Ivl::from((p - origin).dot(axis)))
            .reduce(Ivl::hull)
        else {
            return false;
        };
        let wide = |v: Vec3| v.map(Ivl::from);
        let (n, axis) = (wide(n), wide(axis));
        let start = Vec3::new(
            Ivl::from(origin.x) - Ivl::from(o.x),
            Ivl::from(origin.y) - Ivl::from(o.y),
            Ivl::from(origin.z) - Ivl::from(o.z),
        );
        let lean = n.dot(axis);
        // how much of the normal is square to the axis
        let across = (n.dot(n) - lean.square()).sqrt();
        let size = [o, origin].map(|p| (p - Point3::ORIGIN).length());
        [over.lo, over.hi].into_iter().all(|h| {
            let h = Ivl::from(h);
            let r = Ivl::from(radius) + Ivl::from(tan) * h;
            let crown = start.dot(n) + h * lean + r * across;
            let scale = size[0] + size[1] + r.mag() + h.mag();
            r.lo > 0.0 && crown.hi <= ROUNDING * scale
        })
    }

    /// Whether `self` and `q` are one surface within `tol` in length and `tol / size` in
    /// angle (the pin's `same_implicit`).
    fn same(&self, q: &Self, tol: f64, size: f64) -> bool {
        let turn = tol / size;
        match (*self, *q) {
            (
                Self::Plane { origin, normal },
                Self::Plane {
                    origin: o2,
                    normal: n2,
                },
            ) => normal.cross(n2).length() <= turn && (o2 - origin).dot(normal).abs() <= tol,
            (
                Self::Cone {
                    origin,
                    axis,
                    radius,
                    tan,
                },
                Self::Cone {
                    origin: o2,
                    axis: a2,
                    radius: r2,
                    tan: t2,
                },
            ) => {
                let flip = if axis.dot(a2) < 0.0 { -1.0 } else { 1.0 };
                let along = (o2 - origin).dot(axis);
                let off = (o2 - origin) - axis * along;
                axis.cross(a2).length() <= turn
                    && (tan - flip * t2).abs() <= turn
                    && off.length() <= tol
                    && (radius + tan * along - r2).abs() <= tol
            }
            _ => false,
        }
    }

    /// Where the line through `p` along the unit `d` meets the surface, as a distance along
    /// `d`: a plane not parallel to `d`, or a cone (not a cylinder) about a line along `d`
    /// within the angle `turn` (the pin's `level_under`).
    fn level_under(&self, p: Point3, d: Vec3, turn: f64) -> Option<f64> {
        let s = match *self {
            Self::Plane { origin, normal } => {
                let across = d.dot(normal);
                if across.abs() <= turn {
                    return None;
                }
                (origin - p).dot(normal) / across
            }
            Self::Cone {
                origin,
                axis,
                radius,
                tan,
            } => {
                if axis.cross(d).length() > turn || tan == 0.0 {
                    return None;
                }
                let q = p - origin;
                let along = q.dot(axis);
                let from_axis = (q - axis * along).length();
                let at = (from_axis - radius) / tan;
                (at - along) * axis.dot(d).signum()
            }
        };
        s.is_finite().then_some(s)
    }
}

/// The material of one of the round's faces carried on across the opening, as a solid
/// reaching past the column every way (the pin's `Support`).
#[derive(Debug, Clone, PartialEq)]
enum Support {
    /// What lies behind a plane: the prism of the square of half-width `half` about
    /// `origin` in (`x`, `y`), `x × y` the plane's outward normal, from `from` to `to` along
    /// it.
    Behind {
        origin: Point3,
        x: Vec3,
        y: Vec3,
        half: f64,
        from: f64,
        to: f64,
    },
    /// The solid of the profile (`axis_from`, `rim_from`, `rim_to`, `axis_to`) turned once
    /// about the unit `axis` through `axis_from`; the material is that solid (`inside`) or
    /// what lies outside it.
    Turned {
        axis_from: Point3,
        rim_from: Point3,
        rim_to: Point3,
        axis_to: Point3,
        axis: Vec3,
        inside: bool,
    },
    /// The side of the surface `by` its normal points to (`front`), or the other: a wall
    /// written as a NURBS surface, as it stands (row `PF7262`). What it is applied to, or
    /// `block` where that is given, is cut by the surface's whole domain, which must divide it.
    Net {
        by: Surface,
        front: bool,
        block: Option<Box<Block>>,
    },
}

impl Support {
    /// The other side of the same surface.
    fn turned_over(self) -> Self {
        match self {
            // the frame's directions exchanged: `x × y` turns round
            Self::Behind {
                origin,
                x,
                y,
                half,
                from,
                to,
            } => Self::Behind {
                origin,
                x: y,
                y: x,
                half,
                from,
                to,
            },
            Self::Turned {
                axis_from,
                rim_from,
                rim_to,
                axis_to,
                axis,
                inside,
            } => Self::Turned {
                axis_from,
                rim_from,
                rim_to,
                axis_to,
                axis,
                inside: !inside,
            },
            Self::Net { by, front, block } => Self::Net {
                by,
                front: !front,
                block,
            },
        }
    }
}

/// A box over ranges of `frame`'s axes.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Block {
    frame: Frame,
    x: [f64; 2],
    y: [f64; 2],
    levels: [f64; 2],
}

/// Where a concave round's end on an opening's wall is carried on across the opening (the
/// pin's `PastOpening`).
#[derive(Debug, Clone)]
struct PastOpening {
    /// The profile's frame, its z axis the walls' direction up out of the opening.
    frame: Frame,
    /// The floor's outline seen along the direction.
    profile: Region,
    /// The column's extent along the direction from the frame's origin.
    levels: [f64; 2],
    /// Where the opening's own blend ends along the frame's z axis at each open end where the
    /// column goes on past it (`[low, high]`); `None` where an end is closed, capped or not read.
    cut_levels: [Option<f64>; 2],
    /// The faces of `body` that the opening comes out through at its open ends: another picked edge
    /// on one of them (a ceiling's blend reaching down over a window, say) stands before the opening
    /// too.
    exits: BTreeSet<FaceId>,
    /// The parts of the column taken, where that is not all of it: past a NURBS face it
    /// stands through (row `PF7262`), a cone's turned solid, an opening's own flat faces
    /// across from its floors or leaning to its run, or its ceiling.
    stands: Vec<Support>,
    /// The material of the round's two faces at its end, carried on.
    supports: [Support; 2],
    /// The material of the faces the walls rise to over the floor.
    lids: Vec<Support>,
    /// Lids that meet each other at inside corners, a slot's walls and floor the opening comes out
    /// through: the part there is what lies behind any one of them, not behind all.
    either: Vec<Support>,
    /// A point on the edge's line just past its end, inside the opening.
    beyond: Point3,
    /// The part's tolerance for finding the edges again.
    tolerance: f64,
    /// The end face, the opening's wall the end lies on, and the same opening's walls at the
    /// chain's other ends.
    walls: Vec<FaceId>,
    /// Whether the fill is the column within both faces' material (a convex round, whose part
    /// is what lies behind both faces); else within either face's (a concave round's).
    both: bool,
    /// Where the column stops within the opening, short of the rest of its wall: a point of each
    /// such end and the wall's axis (row PF7443).
    caps: Vec<(Point3, Vec3)>,
    /// The opening's faces the wall gives way to farther in, not filled by this column.
    rest: Vec<FaceId>,
    /// Where it does, as [`Self::caps`].
    gives: Vec<(Point3, Vec3)>,
}

/// A step's answer: `None` where it gives nothing (the refusal stands).
type Step<T> = Result<Option<T>, InsertError>;

/// The one balance a past-opening route runs on (row PF6211, t2's review 1221zzPW): from what
/// the blend's own judgement spent before the route, through the plan, the fills, the blend
/// on the filled part and the cuts, each step run on what is left and charged once (what its
/// constructors charged the scratch, and the rest of the work only its report carries). A
/// result that cannot be paid for is [`InsertError::Exhausted`]; a route that builds fits its
/// limit, and its report's work is the balance spent.
pub(crate) struct Meter {
    /// The balance.
    budget: scx_brep::op::StepBudget,
    /// Whether a defect is the route's answer (the round over an opening, PF6211) rather than
    /// a step giving nothing (the pin's retry past an opening, PF4577, as it was).
    hard: bool,
    /// The opening's wall the route was chosen for, named by a defect.
    wall: Option<FaceId>,
}

impl Meter {
    /// The caller's limit, `spent` already charged to it.
    pub(crate) fn new(
        cx: &Cx<'_>,
        spent: u64,
        hard: bool,
        wall: Option<FaceId>,
    ) -> Result<Self, InsertError> {
        let mut budget = cx.budget();
        budget.charge(spent)?;
        Ok(Self { budget, hard, wall })
    }

    /// The opening's wall where a defect is the route's answer (PF6211).
    const fn hard_wall(&self) -> Option<FaceId> {
        if self.hard { self.wall } else { None }
    }

    /// The work spent so far.
    fn used(&self) -> u64 {
        self.budget.used()
    }

    /// What was spent here since [`Self::new`] took over `budget`, on `budget` again: the scratch
    /// has it already ([`Budget::uncounted`](scx_num::budget::Budget::uncounted)).
    fn settle(&self, budget: &mut Budget) {
        budget.record_counted(self.used().saturating_sub(budget.used()));
    }

    /// `work` done outside any step, charged to the balance and the scratch.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] where the balance is spent past the limit.
    fn charge(&mut self, work: u64, cx: &mut Cx<'_>) -> Result<(), InsertError> {
        cx.scratch.note_charged(work);
        self.budget.charge(work)?;
        Ok(())
    }

    /// [`Self::charge`] for work about to be done, the stop looked at first.
    ///
    /// # Errors
    ///
    /// As [`Self::charge`], and a stop.
    fn pay(&mut self, work: u64, cx: &mut Cx<'_>) -> Result<(), InsertError> {
        #[cfg(test)]
        if tests::fails_here(cx.stop, "pay") {
            cx.stop.set();
        }
        cx.stop.check()?;
        self.charge(work, cx)
    }

    /// `f` run on what is left, charged once: the scratch's charges inside, and the rest of
    /// `work` (what only its report carries).
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] where the balance is spent past the limit.
    fn run<T>(
        &mut self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> T,
        work: impl FnOnce(&T) -> u64,
    ) -> Result<T, InsertError> {
        Ok(on_balance(&mut self.budget, cx, f, work)?)
    }

    /// A step's failure of kind `kind`: a stop or the budget's end always the answer, a
    /// defect the answer on the round over an opening ([`InsertError::OverOpening`]); any
    /// other cause, the step giving nothing.
    fn failed<T>(
        &self,
        kind: scx_num::error::ErrorKind,
        cause: impl FnOnce() -> crate::insert::OverOpeningWhy,
        cx: &Cx<'_>,
    ) -> Step<T> {
        if stops(kind) {
            return Err(stopped(kind, cx));
        }
        match self.wall {
            Some(wall) if self.hard && kind == scx_num::error::ErrorKind::Defect => {
                Err(InsertError::OverOpening {
                    wall,
                    cause: Box::new(cause()),
                })
            }
            _ => Ok(None),
        }
    }

    /// Whether the blend's error `e` is the route's answer: one that is final however wrapped
    /// ([`InsertError::is_final`]), or on the round over an opening a defect.
    fn hard_error(&self, e: &InsertError) -> bool {
        let kind = e.kind();
        e.is_final() || (self.hard && kind == scx_num::error::ErrorKind::Defect)
    }

    /// `a` with `b` by `how` ([`op`]), metered.
    fn op(&mut self, a: &Brep, b: &Brep, how: BooleanOp, cx: &mut Cx<'_>) -> Step<Done<NoItems>> {
        let r = self.run(
            cx,
            |cx| boolean(a, b, how, cx),
            |r| r.as_ref().map_or(0, |d| d.report.work),
        )?;
        #[cfg(test)]
        let r = if tests::fails_here(cx.stop, "boolean") {
            Err(tests::boolean_defect(a))
        } else {
            r
        };
        match r {
            Ok(done) => Ok(Some(done)),
            Err(e) => self.failed(e.kind(), || crate::insert::OverOpeningWhy::Boolean(e), cx),
        }
    }

    /// The prism of [`prism`], metered.
    fn prism(
        &mut self,
        frame: &Frame,
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        span: [f64; 2],
        cx: &mut Cx<'_>,
    ) -> Step<Brep> {
        let Ok(region) = Region::new(outer, holes, cx.doc.resolution()) else {
            return Ok(None);
        };
        let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
        let r = self.run(
            cx,
            |cx| scx_make::extrude(&region, frame, span, cx),
            // the maker charges the scratch itself
            |_| 0,
        )?;
        #[cfg(test)]
        let r = if tests::fails_here(cx.stop, "make") {
            Err(scx_make::MakeError::Defect(scx_make::Defect::Interval))
        } else {
            r
        };
        match r {
            Ok(made) => Ok(Some(made.body)),
            Err(e) => self.failed(e.kind(), || crate::insert::OverOpeningWhy::Make(e), cx),
        }
    }

    /// The `outline` turned all the way about `frame`'s y axis, metered.
    fn ring(&mut self, frame: &Frame, outline: Vec<Segment>, cx: &mut Cx<'_>) -> Step<Brep> {
        self.pay(outline.len() as u64, cx)?;
        let Ok(region) = Region::new(outline, Vec::new(), cx.doc.resolution()) else {
            return Ok(None);
        };
        let r = self.run(
            cx,
            |cx| scx_make::revolve(&region, frame, Turn::Full, cx),
            |_| 0,
        )?;
        match r {
            Ok(made) => Ok(Some(made.body)),
            Err(e) => self.failed(e.kind(), || crate::insert::OverOpeningWhy::Make(e), cx),
        }
    }

    /// Where `p` lies in `body`, on the balance.
    fn class(&mut self, body: &Brep, p: Point3, cx: &mut Cx<'_>) -> Step<PointClass> {
        let before = self.budget.uncounted();
        cx.rest_on_nets(body);
        let c = classify_point_under(body, p, cx.settings.proofs, &mut self.budget, cx.stop);
        cx.scratch
            .note_charged(self.budget.uncounted().saturating_sub(before));
        #[cfg(test)]
        let c = if tests::fails_here(cx.stop, "bodyq") {
            let face = body.faces().next().unwrap().id();
            Err(scx_bodyq::BodyqError::Defect(
                scx_bodyq::BodyqDefect::Surface { face },
            ))
        } else {
            c
        };
        match c {
            Ok(c) => Ok(Some(c)),
            Err(e) => self.failed(e.kind(), || crate::insert::OverOpeningWhy::Bodyq(e), cx),
        }
    }

    /// The tight box of face `f` of `body`, on the balance.
    fn tight_box(&mut self, body: &Brep, f: FaceId, cx: &mut Cx<'_>) -> Step<Extent3d> {
        let before = self.budget.used();
        let res = scx_bodyq::tight_box_charged(
            body,
            Entity::Face(f),
            cx.scratch,
            &mut self.budget,
            cx.stop,
        );
        cx.scratch
            .note_charged(self.budget.used().saturating_sub(before));
        match res {
            Ok(b) => Ok(Some(b)),
            Err(e) => self.failed(e.kind(), || crate::insert::OverOpeningWhy::Bodyq(e), cx),
        }
    }
}

/// Whether the blend's refusal `e` is the one this route answers: the End's rail overflowing
/// its side edge on the end face (the pin's `EndOverflowsSideEdge`), or, where scx reads the
/// same End as a rail leaving its face there, that leave, or as a rail that runs out of its
/// reach at the vertex, that corner (the pin's `Unsupported`; #38102, a hole nicking the wall).
pub(crate) fn answers(e: &InsertError) -> bool {
    match e {
        InsertError::Geom { cause, .. } => {
            matches!(cause, crate::GeomError::OverflowsSideEdge { .. })
        }
        InsertError::Unrolled { overflow, .. } => {
            matches!(**overflow, crate::plan::Overflow::Leaves { .. })
        }
        InsertError::Corner { kind, .. } => {
            matches!(kind, crate::CornerKind::End(crate::plan::EndKind::RunsOut))
        }
        _ => false,
    }
}

/// The asked rounds' one radius, where every ask is a circular round of it and no setback or
/// turn rule is asked (the pin's `kind == Round`, `Corners::Filled`, `edge_turns` empty).
fn one_radius(asks: &[BlendAsk], opts: &BlendOptions) -> Option<f64> {
    if !opts.setbacks.is_empty() || !opts.edge_turns.is_empty() {
        return None;
    }
    let mut radius = None;
    for a in asks {
        let Size::Radius(r) = &a.size else {
            return None;
        };
        if a.section != Section::Circle || radius.is_some_and(|x: f64| x != r.mm()) {
            return None;
        }
        let r = r.mm();
        radius = Some(r);
    }
    radius.filter(|r| r.is_finite() && *r > 0.0)
}

/// The asks' one size, section and reach (a round's radius, a chamfer's equal distance, a
/// chord's width), where every ask is the same blend of a constant size and no setback or
/// turn rule is asked; `None` otherwise.
fn one_size(asks: &[BlendAsk], opts: &BlendOptions) -> Option<(Size, Section, f64)> {
    if !opts.setbacks.is_empty() || !opts.edge_turns.is_empty() {
        return None;
    }
    let first = asks.first()?;
    if asks.iter().any(|a| !alike(a, first)) {
        return None;
    }
    constant(&first.size).map(|reach| (first.size.clone(), first.section, reach))
}

/// The reach of a constant size, as [`one_size`] gives it; `None` for one that varies or has two
/// distances.
fn constant(size: &Size) -> Option<f64> {
    let reach = match size {
        Size::Radius(r) | Size::ChordWidth(r) | Size::Chamfer(Chamfer::Equal(r)) => r.mm(),
        _ => return None,
    };
    (reach.is_finite() && reach > 0.0).then_some(reach)
}

/// The reach of a size that is the same all along its edge: [`constant`]'s, or the larger of the lengths
/// a chamfer names, at an angle its distance: there the other foot may lie farther off, which
/// [`lone_piece::widest`] tells where that counts. `None` for one that varies.
fn reach_of(size: &Size) -> Option<f64> {
    let reach = match size {
        Size::Chamfer(
            Chamfer::Distances { first, second, .. } | Chamfer::Offsets { first, second, .. },
        ) => first.mm().max(second.mm()),
        Size::Chamfer(Chamfer::DistanceAngle { distance, .. }) => distance.mm(),
        _ => return constant(size),
    };
    (reach.is_finite() && reach > 0.0).then_some(reach)
}

/// What a chamfer asks of the two sides of its edge, whichever of their faces it names.
#[derive(Debug, Clone, Copy, PartialEq)]
enum BySide {
    /// Its setback along each.
    Along([f64; 2]),
    /// Its offset from each.
    Off([f64; 2]),
    /// Its distance along side `on`, and its angle to that side.
    Angled {
        distance: f64,
        angle: f64,
        on: usize,
    },
}

impl BySide {
    /// Of `size`, the side a face lies on told by `on`; `None` for another size than a chamfer's, and
    /// where that is not told.
    fn of(size: &Size, on: impl Fn(FaceId) -> Option<usize>) -> Option<Self> {
        let Size::Chamfer(chamfer) = size else {
            return None;
        };
        let placed = |first: Length, second: Length, along: FaceId| -> Option<[f64; 2]> {
            let lengths = [first.mm(), second.mm()];
            let [one, two] = lengths;
            Some(if on(along)? == 0 { lengths } else { [two, one] })
        };
        Some(match *chamfer {
            Chamfer::Equal(d) => Self::Along([d.mm(); 2]),
            Chamfer::Distances {
                first,
                second,
                along,
            } => Self::Along(placed(first, second, along)?),
            Chamfer::Offsets {
                first,
                second,
                along,
            } => Self::Off(placed(first, second, along)?),
            Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            } => Self::Angled {
                distance: distance.mm(),
                angle,
                on: on(along)?,
            },
        })
    }
}

/// The face a chamfer's lengths are named by.
const fn named(size: &Size) -> Option<FaceId> {
    match size {
        Size::Chamfer(
            Chamfer::Distances { along, .. }
            | Chamfer::Offsets { along, .. }
            | Chamfer::DistanceAngle { along, .. },
        ) => Some(*along),
        _ => None,
    }
}

/// Which of two `faces` one is; `None` where it is neither, or both.
fn side_of(faces: [FaceId; 2], f: FaceId) -> Option<usize> {
    match faces.map(|g| g == f) {
        [true, false] => Some(0),
        [false, true] => Some(1),
        _ => None,
    }
}

/// Whether `a` and `b`, each asked of an edge between the two faces beside it, are one blend where the
/// first face of one edge goes on as the first of the other, or, `turned`, as its second. Each piece of an
/// edge an opening parts may have a face of its own, and a chamfer names one of them.
fn alike_across(
    (a, of_a): (&BlendAsk, [FaceId; 2]),
    (b, of_b): (&BlendAsk, [FaceId; 2]),
    turned: bool,
) -> bool {
    if constant(&a.size).is_some() && alike(a, b) {
        return true;
    }
    let of_b = if turned { [of_b[1], of_b[0]] } else { of_b };
    let asked = BySide::of(&a.size, |f| side_of(of_a, f));
    a.section == b.section && asked.is_some() && asked == BySide::of(&b.size, |f| side_of(of_b, f))
}

/// Whether the two ask the same blend.
fn alike(a: &BlendAsk, b: &BlendAsk) -> bool {
    a.size == b.size && a.section == b.section
}

/// `asks` with those of one constant size and section as one, in the order they first come:
/// pieces of one edge asked apart are one edge where an opening between them is filled.
fn joined_asks(asks: &[BlendAsk]) -> Vec<BlendAsk> {
    let mut out: Vec<BlendAsk> = Vec::with_capacity(asks.len());
    for a in asks {
        match out
            .iter_mut()
            .find(|b| constant(&a.size).is_some() && alike(a, b))
        {
            Some(one) => one.edges.extend(a.edges.iter().copied()),
            None => out.push(a.clone()),
        }
    }
    out
}

/// `groups` with the picks `found_by` one edge of the `filled` part in one of them, where they ask the same
/// of it: two pieces of an edge may each name a face of their own, which the filling made one (`before`
/// leads from the part's faces to the filled one's). The first found holds the edge.
///
/// # Errors
///
/// A spent budget and a stop.
fn joined_by_side(
    mut groups: Vec<BlendAsk>,
    found_by: &[(EdgeId, EdgeId)],
    (filled, before): (&Brep, &Changes),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Vec<BlendAsk>, InsertError> {
    let sided = |a: &BlendAsk| constant(&a.size).is_none() && reach_of(&a.size).is_some();
    if !groups.iter().any(sided) {
        return Ok(groups);
    }
    // perf: #4684: where a chamfer names a face, a map of the picks, and for each found edge after the first of
    // its pick what became of the two faces named
    m.pay(groups.iter().map(|a| 1 + a.edges.len() as u64).sum(), cx)?;
    let mut group_of: BTreeMap<EdgeId, usize> = groups
        .iter()
        .enumerate()
        .flat_map(|(g, a)| a.edges.iter().map(move |e| (*e, g)))
        .collect();
    let faces = before.faces.kept_index(|n| m.pay(n as u64, cx))?;
    let mut first: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (on, pick) in found_by {
        m.pay(1, cx)?;
        let Some(&g) = group_of.get(pick) else {
            continue;
        };
        let to = *first.entry(*on).or_insert(g);
        let (Some(a), Some(b)) = (groups.get(to), groups.get(g)) else {
            continue;
        };
        let [f0, f1] = faces_of(filled, *on)[..] else {
            continue;
        };
        if to == g || a.section != b.section {
            continue;
        }
        let mut by_side = |size: &Size| -> Step<BySide> {
            let (mut sides, mut kept) = ([false; 2], named(size).map(|f| faces.of(f)));
            for f in kept.iter_mut().flatten() {
                m.pay(1, cx)?;
                let side = side_of([f0, f1], f);
                sides = [sides[0] || side == Some(0), sides[1] || side == Some(1)];
            }
            Ok(BySide::of(size, |_| match sides {
                [true, false] => Some(0),
                [false, true] => Some(1),
                _ => None,
            }))
        };
        let asked = by_side(&a.size)?;
        if asked.is_none() || asked != by_side(&b.size)? {
            continue;
        }
        if let Some(b) = groups.get_mut(g) {
            m.pay(b.edges.len() as u64, cx)?;
            b.edges.retain(|e| e != pick);
        }
        if let Some(a) = groups.get_mut(to) {
            a.edges.push(*pick);
        }
        group_of.insert(*pick, to);
    }
    groups.retain(|a| !a.edges.is_empty());
    Ok(groups)
}

/// The faces of edge `e`.
pub(crate) fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    if let Some(edge) = body.edge(e) {
        for f in edge.fins() {
            if !out.contains(&f.face) {
                out.push(f.face);
            }
        }
    }
    out
}

/// The faces around vertex `v`.
pub(crate) fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    if let Some(vx) = body.vertex(v) {
        for e in vx.edges() {
            for f in faces_of(body, e.id()) {
                if !out.contains(&f) {
                    out.push(f);
                }
            }
        }
    }
    out
}

/// The ends of the `picked` edges at which no other of them ends (there two blends meet at a
/// corner) and that lie on one face besides the edge's two: the edge, the end, its faces, that face.
fn free_ends(body: &Brep, picked: &[EdgeId]) -> Vec<FreeEnd> {
    match free_ends_paid(body, picked, || Ok::<_, core::convert::Infallible>(())) {
        Ok(ends) => ends,
        Err(never) => match never {},
    }
}

/// An end of a picked edge ([`free_ends`]): the edge, the end, its faces, the one face past it.
type FreeEnd = (EdgeId, VertexId, [FaceId; 2], FaceId);

/// [`free_ends`], with `each` asked before each picked edge and each edge at an end of one is read, for a
/// caller that pays for the walk or may stop it.
///
/// # Errors
///
/// `each`'s, at once.
fn free_ends_paid<E>(
    body: &Brep,
    picked: &[EdgeId],
    mut each: impl FnMut() -> Result<(), E>,
) -> Result<Vec<FreeEnd>, E> {
    // one picked edge at each vertex, and whether there are more
    let mut at: BTreeMap<VertexId, (EdgeId, bool)> = BTreeMap::new();
    for &e in picked {
        each()?;
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            let here = at.entry(v).or_insert((e, false));
            here.1 |= here.0 != e;
        }
    }
    let mut out = Vec::new();
    for &e in picked {
        let (Some(edge), &[s0, s1]) = (body.edge(e), &faces_of(body, e)[..]) else {
            continue;
        };
        for v in edge.ends() {
            if at.get(&v).is_some_and(|x| x.1) {
                continue;
            }
            // the one other face there, if no second one is
            let (mut wall, mut more) = (None, false);
            for x in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                each()?;
                for f in faces_of(body, x.id()) {
                    if f != s0 && f != s1 {
                        more |= *wall.get_or_insert(f) != f;
                    }
                }
                if more {
                    break;
                }
            }
            if let Some(wall) = wall.filter(|_| !more) {
                out.push((e, v, [s0, s1], wall));
            }
        }
    }
    Ok(out)
}

/// Where a point stands on a face: within it, on its boundary or off it, or not told.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Stands {
    In,
    Rim,
    Out,
    Unread,
}

/// Where `p` stands on the face `f`, its boundary taken `clear` wide on either side.
///
/// # Errors
///
/// The kind of a spent budget or a stop.
pub(crate) fn stands(
    body: &Brep,
    f: FaceId,
    p: Point3,
    clear: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stands, scx_num::error::ErrorKind> {
    let within = match face_contains(body, f, p, budget, stop) {
        Ok(within) => within,
        Err(x) if stops(x.kind()) => return Err(x.kind()),
        Err(_) => return Ok(Stands::Unread),
    };
    let mut edges = Vec::new();
    for u in body
        .face(f)
        .into_iter()
        .flat_map(scx_brep::Face::loops)
        .flat_map(scx_brep::Loop::uses)
    {
        budget
            .charge(1)
            .map_err(|_| scx_num::error::ErrorKind::Exhausted)?;
        stop.check()
            .map_err(|_| scx_num::error::ErrorKind::Cancelled)?;
        edges.push(u.edge().id());
    }
    match closest_to_point(body, &[], &edges, p, budget, stop) {
        Ok(Some(c)) if c.distance.mm() <= clear => Ok(Stands::Rim),
        Ok(_) if within => Ok(Stands::In),
        Ok(_) => Ok(Stands::Out),
        Err(x) if stops(x.kind()) => Err(x.kind()),
        Err(_) => Ok(Stands::Unread),
    }
}

/// The faces across the boundary edges of the faces `group`, none of them in it.
fn neighbours_of(body: &Brep, group: &[FaceId]) -> Vec<FaceId> {
    let mut out = Vec::new();
    for &f in group {
        let Some(face) = body.face(f) else {
            continue;
        };
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            for g in faces_of(body, u.edge().id()) {
                if !group.contains(&g) && !out.contains(&g) {
                    out.push(g);
                }
            }
        }
    }
    out
}

/// Whether `face` meets one of the faces `on` across its border. Each loop and each face met there is paid
/// for before it is looked at, and the first of them met ends it. A fin names its face; the use behind it
/// is not asked for, as finding that may read all of the other face's border.
///
/// # Errors
///
/// A spent budget or a stop.
fn borders_on(
    body: &Brep,
    face: FaceId,
    on: &BTreeSet<FaceId>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(face) = body.face(face) else {
        return Ok(false);
    };
    for l in face.loops() {
        m.pay(1, cx)?;
        for fin in l.uses().flat_map(|u| u.edge().fins()) {
            m.pay(1, cx)?;
            if on.contains(&fin.face) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The floor and the faces of its surface joined to it across edges (the pin's
/// `floor_faces`): one floor to the opening.
fn floor_faces(body: &Brep, floor: FaceId, tol: f64, size: f64) -> Vec<FaceId> {
    let mut group = vec![floor];
    let Some(own) = Quadric::of(body, floor) else {
        return group;
    };
    let mut i = 0;
    while let Some(&f) = group.get(i) {
        i += 1;
        for g in neighbours_of(body, &[f]) {
            if !group.contains(&g) && Quadric::of(body, g).is_some_and(|q| own.same(&q, tol, size))
            {
                group.push(g);
            }
        }
    }
    group
}

/// The least and greatest levels of the face's box's corners along `d` from `origin`.
fn face_levels(body: &Brep, f: FaceId, origin: Point3, d: Vec3, cx: &mut Cx<'_>) -> Step<[f64; 2]> {
    let ext = match tight_box(body, Entity::Face(f), cx) {
        Ok(b) => b,
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Err(_) => return Ok(None),
    };
    let (lo, hi) = (ext.min(), ext.max());
    let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..8 {
        let c = Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        );
        let h = (c - origin).dot(d);
        a = a.min(h);
        b = b.max(h);
    }
    Ok(Some([a, b]))
}

/// The material of face `f` beside its edge at the point `p` (outward normal `n` there), as
/// a solid reaching past the box of `corners` (the pin's `support`); `None` for a face not
/// exactly on a plane, cylinder or cone.
fn support(body: &Brep, f: FaceId, p: Point3, corners: &[Point3], reach: f64) -> Option<Support> {
    let n = crate::cliff::outward_at(body, f, p)?;
    Some(match Quadric::of(body, f)? {
        Quadric::Plane { normal, .. } => {
            let normal = if normal.dot(n) < 0.0 { -normal } else { normal };
            let x = crate::fill_past_rim::any_square_to(normal)?;
            let y = normal.cross(x);
            let mut centre = Vec3::ZERO;
            for c in corners {
                centre += c.to_vec();
            }
            centre *= 1.0 / f64::from(u32::try_from(corners.len().max(1)).ok()?);
            let centre = Point3::ORIGIN + centre;
            let at = centre - normal * (centre - p).dot(normal);
            Support::Behind {
                origin: at,
                x,
                y,
                half: reach,
                from: -2.0 * reach,
                to: 0.0,
            }
        }
        Quadric::Cone {
            origin,
            axis,
            radius,
            tan,
        } => {
            let height = |q: Point3| (q - origin).dot(axis);
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for c in corners {
                lo = lo.min(height(*c));
                hi = hi.max(height(*c));
            }
            if !(lo.is_finite() && hi.is_finite()) {
                return None;
            }
            // a cone's apex among the corners ends the turned profile there
            if tan != 0.0 {
                let apex = -radius / tan;
                if radius + tan * lo < 0.0 {
                    lo = apex;
                }
                if radius + tan * hi < 0.0 {
                    hi = apex;
                }
            }
            let (r0, r1) = ((radius + tan * lo).max(0.0), (radius + tan * hi).max(0.0));
            if !(hi > lo && (r0 > 0.0 || r1 > 0.0)) {
                return None;
            }
            let v = p - origin;
            let radial = v - axis * v.dot(axis);
            let out: Vec3 = radial.normalized()?.into();
            // the material within the surface where the outward normal leans away from the
            // axis
            let inside = radial.dot(n) > 0.0;
            let (a0, a1) = (origin + axis * lo, origin + axis * hi);
            // the profile on the far side of the axis from the end: the turned solid's seam
            // stays out of the opening
            let back = -out;
            Support::Turned {
                axis_from: a0,
                rim_from: if r0 > 0.0 { a0 + back * r0 } else { a0 },
                rim_to: if r1 > 0.0 { a1 + back * r1 } else { a1 },
                axis_to: a1,
                axis,
                inside,
            }
        }
    })
}

/// Pays for `work` units before they are read, and hears the caller's stop.
///
/// # Errors
///
/// [`InsertError::Exhausted`] past the limit, and a stop.
pub(crate) fn pay(work: u64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
    budget.charge(work).map_err(InsertError::Exhausted)?;
    #[cfg(test)]
    if tests::fails_here(cx.stop, "pay") {
        cx.stop.set();
    }
    cx.stop
        .check()
        .map_err(|_| stopped(scx_num::error::ErrorKind::Cancelled, cx))
}

/// Edge `e`'s end at its vertex `v`: the vertex's point, the unit direction on past it along
/// the edge's chord from a hundredth of the way back, and the edge curve's own end point (the
/// pin's `plan_at`).
fn end_onward(body: &Brep, e: EdgeId, v: VertexId) -> Option<(Point3, Vec3, Point3)> {
    let (edge, vx) = (body.edge(e)?, body.vertex(v)?);
    let end = vx.point();
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (p_lo, p_hi) = (curve.point(interval.min()), curve.point(interval.max()));
    let (t_end, t_back) = if p_lo.distance(end) <= p_hi.distance(end) {
        (interval.min(), interval.evaluate(0.01))
    } else {
        (interval.max(), interval.evaluate(0.99))
    };
    let onward: Vec3 = (end - curve.point(t_back)).normalized()?.into();
    Some((end, onward, curve.point(t_end)))
}

/// The plan at the chain's end vertex `v` on its edge `e` (the pin's `plan_at`); `None`
/// where it does not apply.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn plan_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    radius: f64,
    tol: f64,
    near: f64,
    size: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<PastOpening> {
    let [s0, s1] = faces_of(body, e)[..] else {
        return Ok(None);
    };
    let others: Vec<FaceId> = faces_at(body, v)
        .into_iter()
        .filter(|f| *f != s0 && *f != s1)
        .collect();
    let [wall] = others[..] else {
        return Ok(None);
    };
    let Some(wall_ruling) = body.face(wall).and_then(|w| Ruling::of(w.surface())) else {
        return Ok(None);
    };
    let Some((end, onward, p_end)) = end_onward(body, e, v) else {
        return Ok(None);
    };
    let mut found: Option<PastOpening> = None;
    let mut met: Vec<FaceId> = Vec::new();
    for floor in neighbours_of(body, &[wall]) {
        if floor == s0 || floor == s1 || met.contains(&floor) {
            continue;
        }
        let floors = floor_faces(body, floor, near, size);
        met.extend(floors.iter().copied());
        if floors.contains(&s0) || floors.contains(&s1) {
            continue;
        }
        // the faces beside the floor's boundary, all ruled along one direction with the wall
        let mut rulings = Vec::new();
        let mut ruled = true;
        for g in neighbours_of(body, &floors) {
            let Some(r) = body.face(g).and_then(|g| Ruling::of(g.surface())) else {
                ruled = false;
                break;
            };
            rulings.push(r);
        }
        if !ruled {
            continue;
        }
        let Some(mut d) = walls_direction(&rulings, onward) else {
            continue;
        };
        if !wall_ruling.holds(d) {
            continue;
        }
        // up out of the opening: the floor's material faces down the direction
        let Some(fe) = body
            .face(floor)
            .and_then(|f| f.loops().flat_map(scx_brep::Loop::uses).next())
            .map(scx_brep::Use::edge)
        else {
            continue;
        };
        let scx_brep::EdgeShape::Curve {
            curve: fc,
            interval: fi,
        } = fe.shape()
        else {
            continue;
        };
        let Some(floor_out) = crate::cliff::outward_at(body, floor, fc.point(fi.evaluate(0.5)))
        else {
            continue;
        };
        let lean = floor_out.dot(d);
        if lean.abs() <= SQUARE {
            continue;
        }
        if lean < 0.0 {
            d = -d;
        }
        let Some(frame) = frame_square_to(end, d) else {
            continue;
        };
        let (mut floor_lo, mut floor_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &f in &floors {
            let levels = m.run(cx, |cx| face_levels(body, f, end, d, cx), |_| 0)??;
            let Some([lo, hi]) = levels else {
                return Ok(None);
            };
            floor_lo = floor_lo.min(lo);
            floor_hi = floor_hi.max(hi);
        }
        let levels = m.run(cx, |cx| face_levels(body, wall, end, d, cx), |_| 0)??;
        let Some([_, wall_hi]) = levels else {
            return Ok(None);
        };
        // the end stands above the floor
        let under = Quadric::of(body, floor).and_then(|q| q.level_under(end, d, near / size));
        if under.unwrap_or(floor_hi) >= -tol {
            continue;
        }
        let Some(profile) = faces_profile(body, &floors, &frame) else {
            continue;
        };
        let Some(bx) = profile_box(&profile) else {
            continue;
        };
        let margin = MARGIN * radius;
        let levels = [floor_lo - margin, wall_hi.max(0.0) + margin];
        let (o, x, y) = (frame.origin(), Vec3::from(frame.x()), Vec3::from(frame.y()));
        let corners: Vec<Point3> = (0..8)
            .map(|i| {
                let px = if i & 1 == 0 { bx.x_min() } else { bx.x_max() };
                let py = if i & 2 == 0 { bx.y_min() } else { bx.y_max() };
                let h = if i & 4 == 0 { levels[0] } else { levels[1] };
                o + x * px + y * py + d * h
            })
            .collect();
        let (Some(&first), Some(&last)) = (corners.first(), corners.last()) else {
            return Ok(None);
        };
        let reach = first.distance(last) + margin;
        let (Some(a), Some(c)) = (
            support(body, s0, p_end, &corners, reach),
            support(body, s1, p_end, &corners, reach),
        ) else {
            return Ok(None);
        };
        // the faces the walls rise to over the floor's outline: across a wall's edge whose
        // middle, seen along the direction, lies on the outline, and neither the floor, a
        // wall, nor on the surface of one of the round's two faces
        let walls = neighbours_of(body, &floors);
        m.pay(walls.len() as u64, cx)?;
        let flat_walls: BTreeSet<FaceId> = (walls.iter().copied())
            .filter(|g| matches!(Quadric::of(body, *g), Some(Quadric::Plane { .. })))
            .collect();
        let own: Vec<Quadric> = [s0, s1]
            .into_iter()
            .filter_map(|f| Quadric::of(body, f))
            .collect();
        let mut lid_faces: Vec<FaceId> = Vec::new();
        let mut exits: BTreeSet<FaceId> = BTreeSet::new();
        let mut wall_pts: Vec<Point3> = Vec::new();
        for l in body.face(wall).into_iter().flat_map(scx_brep::Face::loops) {
            m.pay(1, cx)?;
            for u in l.uses() {
                m.pay(1, cx)?;
                let ends = u.edge().ends().into_iter();
                wall_pts.extend(ends.filter_map(|v| body.vertex(v).map(scx_brep::Vertex::point)));
            }
        }
        for f in [s0, s1] {
            m.pay(wall_pts.len() as u64, cx)?;
            if let (Some(q), Some(out)) = (
                Quadric::of(body, f),
                crate::cliff::outward_at(body, f, p_end),
            ) && out.dot(d) > SQUARE
                && !wall_pts.is_empty()
                && slot::out_of(&q, (p_end, out), &wall_pts)[1] <= near
            {
                exits.insert(f);
            }
        }
        let (mut lids, mut stands) = (Vec::new(), Vec::new());
        for &g in &walls {
            let Some(gf) = body.face(g) else {
                continue;
            };
            for u in gf.loops().flat_map(scx_brep::Loop::uses) {
                let ge = u.edge();
                for h in faces_of(body, ge.id()) {
                    if h == g
                        || floors.contains(&h)
                        || h == s0
                        || h == s1
                        || walls.contains(&h)
                        || lid_faces.contains(&h)
                    {
                        continue;
                    }
                    if Quadric::of(body, h)
                        .is_some_and(|i| own.iter().any(|o| o.same(&i, near, size)))
                    {
                        continue;
                    }
                    let scx_brep::EdgeShape::Curve {
                        curve: gc,
                        interval: gi,
                    } = ge.shape()
                    else {
                        return Ok(None);
                    };
                    let mid = gc.point(gi.evaluate(0.5));
                    if profile.classify(seen(&frame, mid)) != Ok(Place::Boundary) {
                        continue;
                    }
                    let Some(sp) = support(body, h, mid, &corners, reach) else {
                        return Ok(None);
                    };
                    // a ceiling (a blind cut's end, where the opening is let into one of the
                    // round's faces) bounds the fill from above: its own material lies over it.
                    // Where a wall under it is flat, as a window's are, the opening ends there too,
                    // and the round goes on over it (row PF11232); a hole's column is cut on through
                    // the round, however little the hole nicks the face (#38102)
                    let out = crate::cliff::outward_at(body, h, mid);
                    let ceiling = out.is_some_and(|n| n.dot(d) < -SQUARE);
                    let flat = ceiling && borders_on(body, h, &flat_walls, m, cx)?;
                    match (ceiling, flat) {
                        (true, true) => stands.push(sp.turned_over()),
                        (true, false) => lids.push(sp.turned_over()),
                        (false, _) => {
                            lids.push(sp);
                            if out.is_some_and(|n| n.dot(d) > SQUARE) {
                                exits.insert(h);
                            }
                        }
                    }
                    lid_faces.push(h);
                }
            }
        }
        // how far the opening's walls reach along `d`, on the frame's own axes; `None` where one is not
        // read
        let moved = if axis_aligned(d) {
            None
        } else {
            in_frame(body, &frame, m, cx)?
        };
        let mut walls_hi = if axis_aligned(d) {
            Some(wall_hi)
        } else {
            moved.as_ref().map(|_| f64::NEG_INFINITY)
        };
        for &g in &walls {
            let Some(so_far) = walls_hi else { break };
            if g == wall && moved.is_none() {
                continue;
            }
            walls_hi =
                face_z_levels(body, moved.as_ref(), g, &frame, m, cx)?.map(|[_, h]| h.max(so_far));
        }
        let cut_hi = walls_hi
            .filter(|h| h.is_finite())
            .zip(round_reach(
                body,
                e,
                [s0, s1],
                (end, onward, p_end, d),
                radius,
                near,
            ))
            .map(|(w, r)| w.max(r));
        // a step past the end along the edge, inside the opening: where the edge's line leaves it
        // again before that (a hole that only nicks the edge), half way across it. A floor the
        // line does not run over (the ceiling of a hole let into one of the round's faces, seen
        // from below) is not the opening the round ends in (#38102)
        let Some(step) = step_inside(&profile, seen(&frame, end + onward), 0.25 * radius, near)
        else {
            continue;
        };
        let beyond = end + onward * step;
        let plan = PastOpening {
            frame,
            profile,
            levels,
            cut_levels: [None, cut_hi],
            exits,
            stands,
            supports: [a, c],
            lids,
            either: Vec::new(),
            beyond,
            tolerance: near,
            walls: vec![wall],
            both: false,
            caps: Vec::new(),
            rest: Vec::new(),
            gives: Vec::new(),
        };
        if found.is_some() {
            // two floors: which opening the round runs into is not decided
            return Ok(None);
        }
        found = Some(plan);
    }
    Ok(found)
}

/// How far along `d` from `end` a concave round of `radius` along edge `e` (between `sides`,
/// running on along `onward` at `p_end`) reaches; `None` where the edge or its faces are not read,
/// where a straight edge slopes along `d` (so its far end may lie past `end`), or where a circular
/// edge opens inward toward its axis (where the full circle's extreme would cross the bore).
fn round_reach(
    body: &Brep,
    e: EdgeId,
    [s0, s1]: [FaceId; 2],
    (end, onward, p_end, d): (Point3, Vec3, Point3, Vec3),
    radius: f64,
    near: f64,
) -> Option<f64> {
    let (q0, q1) = (Quadric::of(body, s0)?, Quadric::of(body, s1)?);
    let (n0, n1) = (
        crate::cliff::outward_at(body, s0, p_end)?,
        crate::cliff::outward_at(body, s1, p_end)?,
    );
    let circle = match body.edge(e).map(scx_brep::Edge::shape) {
        Some(scx_brep::EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        }) => Some((
            c.frame().origin(),
            Vec3::from(c.frame().z()),
            c.radius().mm(),
        )),
        _ => slot::circle_between([q0, q1], (end, onward), near),
    };
    let feet = (lone_piece::Feet::Off([1.0, 1.0]), radius);
    if let Some((c, axis, r)) = circle {
        // inward-facing bore: the full circle's max along `d` lies across the bore
        let radial = (end - c) - axis * (end - c).dot(axis);
        if radial.dot(d) <= FIND * r {
            return None;
        }
        let sides = [
            slot::round_side(&q0, (c, axis), n0, near)?,
            slot::round_side(&q1, (c, axis), n1, near)?,
        ];
        let tan = Vec3::from(axis.cross(end - c).normalized()?);
        let tan = if tan.dot(onward) < 0.0 { -tan } else { tan };
        let corners = lone_piece::about(&sides, tan, feet, Bend::Concave)?;
        let across = (d - axis * d.dot(axis)).length();
        let mut hi = f64::NEG_INFINITY;
        for v in corners {
            let p = end + v;
            let c_p = c + axis * (p - c).dot(axis);
            let r_p = (p - c_p).length();
            hi = hi.max((c_p - end).dot(d) + r_p * across);
        }
        return hi.is_finite().then_some(hi);
    }
    if onward.dot(d).abs() > FIND {
        return None;
    }
    let sides = [
        lone_piece::Side::of(&q0, onward, end, n0)?,
        lone_piece::Side::of(&q1, onward, end, n1)?,
    ];
    let corners = lone_piece::about(&sides, onward, feet, Bend::Concave)?;
    let hi = corners
        .into_iter()
        .map(|v| v.dot(d))
        .fold(f64::NEG_INFINITY, f64::max);
    hi.is_finite().then_some(hi)
}

/// How far from the profile frame's origin along the edge's line, seen in it as `along` a unit of
/// length, a point is inside the opening of `profile`: `step`, or where that is past it half way
/// to where the line next meets the outline, farther than `near` from the origin; `None` where
/// the line does not run over it, or its outline has pieces other than lines and arcs.
fn step_inside(profile: &Region, along: Point2, step: f64, near: f64) -> Option<f64> {
    let at = |t: f64| Point2::new(along.x * t, along.y * t);
    let place = |t: f64| profile.classify(at(t));
    match place(step) {
        Ok(Place::Outside) => {}
        // the class the column is asked for next
        _ => return Some(step),
    }
    let length = fmath::hypot(along.x, along.y);
    if !(length.is_finite() && length > 0.0) {
        return None;
    }
    let unit = Vec2::new(along.x / length, along.y / length);
    let mut first: Option<f64> = None;
    let loops = std::iter::once(profile.outer()).chain(profile.holes());
    for piece in loops.flat_map(scx_planar::Loop::segments) {
        let circle = |centre: Point2, radius: f64| {
            let c = Vec2::new(centre.x, centre.y);
            let (middle, off) = (unit.dot(c), unit.cross(c));
            // half the chord the line cuts from the circle, squared
            let half = ((radius - off) * (radius + off)).max(0.0).sqrt();
            [Some(middle - half), Some(middle + half)].map(|t| t.filter(|_| half > 0.0))
        };
        let met = match *piece {
            Segment::Line { start, end } => {
                let (a, e) = (Vec2::new(start.x, start.y), end - start);
                let across = unit.cross(e);
                // a piece along the line is left at the next piece's end
                let crosses = across.abs() > SQUARE * fmath::hypot(e.x, e.y);
                [crosses.then(|| a.cross(e) / across), None]
            }
            Segment::Arc { centre, start, .. } => circle(centre, centre.distance(start)),
            Segment::Circle { centre, radius, .. } => circle(centre, radius),
            _ => return None,
        };
        for t in met.into_iter().flatten() {
            if t > near && first.is_none_or(|f| t < f) && place(t / length) == Ok(Place::Boundary) {
                first = Some(t);
            }
        }
    }
    let half = 0.5 * first? / length;
    (place(half) == Ok(Place::Inside)).then_some(half)
}

/// The profile's box in its plane: each segment's ends, and an arc's whole circle.
fn profile_box(profile: &Region) -> Option<Extent2d> {
    let loops = std::iter::once(profile.outer()).chain(profile.holes());
    Extent2d::hull(loops.flat_map(scx_planar::Loop::segments).flat_map(|s| {
        let whole = match *s {
            Segment::Arc { centre, start, .. } => {
                let r = centre.distance(start);
                let r = Vec2::new(r, r);
                Some([centre - r, centre + r])
            }
            _ => None,
        };
        [s.start(), s.end()]
            .into_iter()
            .chain(whole.into_iter().flatten())
    }))
}

/// Where a concave round of `radius` along the chain `edges` ends on an opening's wall and
/// is carried on across the opening, one plan per such end (the pin's `plan`); `None` where
/// no end does, or the chain is not a run of concave edges. All it reads is on `m`, the balance the
/// columns go on with.
#[allow(clippy::type_complexity)]
fn plan(
    body: &Brep,
    edges: &[EdgeId],
    radius: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Vec<VertexId>, Vec<PastOpening>)> {
    let mut seen_at: Vec<(VertexId, usize, EdgeId)> = Vec::new();
    for &e in edges {
        let before = m.budget.uncounted();
        let read = character(body, e, radius, &mut m.budget, cx.stop);
        cx.scratch
            .note_charged(m.budget.uncounted().saturating_sub(before));
        match read {
            Ok(Character::Sharp(Bend::Concave)) => {}
            Err(cause) if stops(cause.kind()) => return Err(InsertError::Plan(cause)),
            Ok(_) | Err(_) => return Ok(None),
        }
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        for v in edge.ends() {
            match seen_at.iter_mut().find(|(w, _, _)| *w == v) {
                Some((_, n, _)) => *n += 1,
                None => seen_at.push((v, 1, e)),
            }
        }
    }
    let (mut at, mut plans) = (Vec::new(), Vec::new());
    for (v, n, e) in seen_at {
        if n != 1 {
            continue;
        }
        // how near is by the opening's own wall and the round, not by a body that may reach far off
        let sides = faces_of(body, e);
        let wall = faces_at(body, v).into_iter().find(|f| !sides.contains(f));
        let ext = wall.and_then(|w| body.face(w)?.bounding_box());
        let (Some(end), Some(ext)) = (body.vertex(v).map(scx_brep::Vertex::point), ext) else {
            continue;
        };
        let size = ext.min().distance(ext.max()) + radius;
        let near = lone_piece::allowance(body, end, size, cx);
        let tol = (size * SQUARE).max(1e-9);
        if let Some(p) = plan_at(body, e, v, radius, tol, near, size, m, cx)? {
            at.push(v);
            plans.push(p);
        }
    }
    Ok((!plans.is_empty()).then_some((at, plans)))
}

/// The traced edge and end face of a blend's refusal `e` where it is a rail passing over
/// its end face ([`crate::GeomError::PassesOverEndFace`]: the rail never meets the end
/// face's surface, so the round runs on past it): the geometric witness that chooses
/// [`round_over_opening`] where that face is the wall its plan names (row PF6211); `None`
/// for any other refusal.
pub(crate) fn passes_over(e: &InsertError) -> Option<(EdgeId, FaceId)> {
    match e {
        InsertError::Geom {
            cause: crate::GeomError::PassesOverEndFace { edge, face, .. },
            ..
        } => Some((*edge, *face)),
        _ => None,
    }
}

/// Whether the edges `picked` run on past the end `v` of `e` across an opening of several walls
/// (row PF8692): the outline of `e`'s face `on`, followed from `v` away from `e` over edges not
/// picked, comes back to a picked edge between the same two surfaces, each of the two ends
/// lying ahead of the other. The rim is then parted by the opening alone, and a blend whose
/// rail passes over the walls runs on to the other side ([`round_over_opening`]): a cap at
/// either end would leave the material between the walls and the rail unblended. Where the
/// outline does not come back so, the rim past `v` is not asked and the cap is the end.
///
/// An opening of one wall is not read here: its two ends face each other on one side edge, and
/// their caps meet or leave room as the pin's do ([`crate::insert`]'s `facing_crests`).
pub(crate) fn runs_on_across(
    body: &Brep,
    picked: impl Fn(EdgeId) -> bool,
    (e, v): (EdgeId, VertexId),
    on: FaceId,
) -> bool {
    across(body, picked, (e, v), on).is_some()
}

/// Whether faces `f` and `g` of `body` lie on one exact surface, to the body's resolution. Two
/// cutters nearer each other than the search tolerance ([`FIND`]) but not one within the
/// resolution are two surfaces.
pub(crate) fn one_surface(body: &Brep, f: FaceId, g: FaceId) -> bool {
    if f == g {
        return true;
    }
    let size = || {
        let size = body.bounding_box().map(|b| b.min().distance(b.max()));
        Ok::<_, core::convert::Infallible>(size)
    };
    let Ok(one) = one_quadric(body, f, g, size);
    one
}

/// [`one_surface`] of two faces, the body's size asked of `size` alone, and only for two quadrics no
/// farther apart than the resolution whatever it is: the first read of the body's own box fills every
/// face's, so a caller that pays for its work brings a size it has paid for.
///
/// # Errors
///
/// What `size` gives.
pub(crate) fn one_quadric<E>(
    body: &Brep,
    f: FaceId,
    g: FaceId,
    size: impl FnOnce() -> Result<Option<f64>, E>,
) -> Result<bool, E> {
    let Some((a, b)) = Quadric::of(body, f).zip(Quadric::of(body, g)) else {
        return Ok(false);
    };
    let tol = body.resolution().zone().mm();
    // a smaller size takes a wider angle: two that are not one by the widest are not one
    if !a.same(&b, tol, tol) {
        return Ok(false);
    }
    Ok(size()?.is_some_and(|size| a.same(&b, tol, size)))
}

/// Whether the picked run `loose` is a piece of the rim `e` that the opening past `e`'s end `v`
/// cut loose, so that one blend over the opening is the blend of both (row PF8693): the rim runs
/// on across the opening ([`runs_on_across`]) over walls [`round_over_opening`] plans, every edge
/// of `loose` lies between `e`'s own two surfaces, and `loose` ends on two different walls of
/// that opening. A run elsewhere on the part, or one another opening cut, is not.
pub(crate) fn cut_loose(
    body: &Brep,
    picked: impl Fn(EdgeId) -> bool,
    (e, v): (EdgeId, VertexId),
    on: FaceId,
    (loose, ends): (&[EdgeId], [(EdgeId, VertexId); 2]),
) -> bool {
    let Some(walls) = across(body, picked, (e, v), on) else {
        return false;
    };
    let one = |f: FaceId, g: FaceId| one_surface(body, f, g);
    let beside = |x: EdgeId| {
        let ([a, b], [c, d]) = (&faces_of(body, e)[..], &faces_of(body, x)[..]) else {
            return false;
        };
        (one(*a, *c) && one(*b, *d)) || (one(*a, *d) && one(*b, *c))
    };
    let wall_at = |(x, w): (EdgeId, VertexId)| {
        let wall = opened_at(body, x, w)?.wall;
        walls.iter().position(|&u| one(u, wall))
    };
    wall_at((e, v)).is_some()
        && !loose.is_empty()
        && loose.iter().all(|&x| x != e && beside(x))
        && matches!(ends.map(wall_at), [Some(i), Some(j)] if i != j)
}

/// Whether `asks` are blends [`round_over_opening`] takes: one constant size and section.
pub(crate) fn takes(asks: &[BlendAsk], opts: &BlendOptions) -> bool {
    one_size(asks, opts).is_some()
}

/// The walls [`runs_on_across`] passes, one face for each surface; `None` where the rim does not
/// run on so, or a record is not read.
fn across(
    body: &Brep,
    picked: impl Fn(EdgeId) -> bool,
    (e, v): (EdgeId, VertexId),
    on: FaceId,
) -> Option<Vec<FaceId>> {
    let one = |f: FaceId, g: FaceId| one_surface(body, f, g);
    let beside = |x: EdgeId| faces_of(body, x).into_iter().find(|&f| f != on);
    let wall = beside(e)?;
    let face = body.face(on)?;
    let outline: Vec<EdgeId> = face
        .loops()
        .map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .find(|l| l.contains(&e))?;
    let n = outline.len();
    let from = outline.iter().position(|&x| x == e)?;
    let ends = |x: EdgeId| body.edge(x).map(scx_brep::Edge::ends);
    let forward = ends(*outline.get((from + 1) % n)?)?.contains(&v);
    let (mut at, mut walls) = (v, Vec::<FaceId>::new());
    for i in 1..=n {
        let x = *outline.get(if forward { from + i } else { from + n - i } % n)?;
        let side = beside(x)?;
        if picked(x) {
            if walls.len() < 2 || !one(side, wall) {
                return None;
            }
            let (p, out, _) = end_onward(body, e, v)?;
            let (q, back, _) = end_onward(body, x, at)?;
            return ((q - p).dot(out) > 0.0 && (p - q).dot(back) > 0.0).then_some(walls);
        }
        // the rim goes on, not asked
        if one(side, wall) {
            return None;
        }
        if !walls.iter().any(|&w| one(w, side)) {
            walls.push(side);
        }
        let [a, b] = ends(x)?;
        at = if a == at { b } else { a };
    }
    None
}

/// A free end of the picked run on the wall of an opening cut through the part: one end face,
/// exactly a cylinder, the part lying outside it there.
struct Opened {
    /// The run's edge ending there.
    edge: EdgeId,
    /// The round's two faces.
    sides: [FaceId; 2],
    /// The end face.
    wall: FaceId,
    /// The point of its axis level with the end.
    base: Point3,
    /// Its unit axis.
    axis: Vec3,
    /// Its radius.
    radius: f64,
    /// Where the edge ends, the way it runs on there, and a point of it near the end.
    end: (Point3, Vec3, Point3),
}

impl Opened {
    /// Whether `self` and `o` are ends on one opening: walls on one cylinder, between round
    /// faces on the same two surfaces ([`one_surface`]).
    fn one_with(&self, o: &Self, body: &Brep) -> bool {
        let one = |f: FaceId, g: FaceId| one_surface(body, f, g);
        let ([a, b], [c, d]) = (self.sides, o.sides);
        one(self.wall, o.wall) && ((one(a, c) && one(b, d)) || (one(a, d) && one(b, c)))
    }
}

/// The opening the chain's end vertex `v` on its edge `e` lies on ([`Opened`]); `None` where
/// the end face is no such wall.
fn opened_at(body: &Brep, e: EdgeId, v: VertexId) -> Option<Opened> {
    let [s0, s1] = faces_of(body, e)[..] else {
        return None;
    };
    let others: Vec<FaceId> = faces_at(body, v)
        .into_iter()
        .filter(|f| *f != s0 && *f != s1)
        .collect();
    let [wall] = others[..] else {
        return None;
    };
    let Quadric::Cone {
        origin,
        axis,
        radius,
        tan,
    } = Quadric::of(body, wall)?
    else {
        return None;
    };
    if tan != 0.0 || !(radius > 0.0 && radius.is_finite()) {
        return None;
    }
    let (end, onward, p_end) = end_onward(body, e, v)?;
    // the part lies outside the cylinder: the wall faces in toward its axis
    let n = crate::cliff::outward_at(body, wall, end)?;
    let base = origin + axis * (end - origin).dot(axis);
    if (end - base).dot(n) >= 0.0 {
        return None;
    }
    Some(Opened {
        edge: e,
        sides: [s0, s1],
        wall,
        base,
        axis,
        radius,
        end: (end, onward, p_end),
    })
}

/// The cylinder of radius `rw` about the axis of the opening's wall at `at`, past the part's box by the
/// margin of a blend of `radius`: its frame, its circle and its extent along the axis.
fn bore(
    body: &Brep,
    at: &Opened,
    rw: f64,
    radius: f64,
    cx: &Cx<'_>,
) -> Option<(Frame, Region, [f64; 2])> {
    let Opened { base, axis, .. } = *at;
    let frame = frame_square_to(base, axis)?;
    let ext = body.bounding_box()?;
    // the part's extent along the axis
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (a, b) = (ext.min(), ext.max());
    for i in 0..8 {
        let c = Point3::new(
            if i & 1 == 0 { a.x } else { b.x },
            if i & 2 == 0 { a.y } else { b.y },
            if i & 4 == 0 { a.z } else { b.z },
        );
        let h = (c - base).dot(axis);
        lo = lo.min(h);
        hi = hi.max(h);
    }
    let margin = MARGIN * radius;
    let circle = Segment::circle_seamed_at(
        Point2::new(0.0, 0.0),
        rw,
        Point2::new(rw, 0.0),
        Sense::Forward,
    )?;
    let profile = Region::new(vec![circle], Vec::new(), cx.doc.resolution()).ok()?;
    Some((frame, profile, [lo - margin, hi + margin]))
}

/// The plan at the end `at` of the chain on the wall of an opening cut through the part (row
/// PF6211). The column is the wall's whole cylinder along its axis, past the part's box by the
/// margin; the supports, the round's two faces' material carried on; the lids, the material of
/// every other face across the wall's edges, where the opening comes out of the part. A face
/// on the wall of one of the chain's `openings`, this one or another it runs into (row
/// PF8692), is no lid: what lies past it is that opening, filled as well. An opening another
/// one cuts in two has a wall face on each piece of the part: they are one opening's `walls`,
/// under the lids of all (row PF8693). With `both` (a convex round) the fill is the column
/// within both supports. `None` where it does not apply.
#[allow(clippy::too_many_arguments)]
fn plan_over_at(
    body: &Brep,
    at: &Opened,
    walls: &[FaceId],
    openings: &[Opened],
    radius: f64,
    near: f64,
    size: f64,
    both: bool,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<PastOpening> {
    let Opened {
        sides: [s0, s1],
        base,
        axis,
        radius: rw,
        end: (end, onward, p_end),
        ..
    } = *at;
    // a step past the end along the edge, inside the opening: no further than halfway to where
    // that line leaves the cylinder, which a blend wider than the opening would pass (PF8894)
    let across = onward - axis * onward.dot(axis);
    let half = -(end - base).dot(across) / across.dot(across);
    if half.is_nan() || half <= 0.0 {
        return Ok(None);
    }
    let beyond = end + onward * half.min(0.25 * radius);
    let Some((frame, profile, levels)) = bore(body, at, rw, radius, cx) else {
        return Ok(None);
    };
    let margin = MARGIN * radius;
    let (o, x, y) = (frame.origin(), Vec3::from(frame.x()), Vec3::from(frame.y()));
    let corners: Vec<Point3> = (0..8)
        .map(|i| {
            let px = if i & 1 == 0 { -rw } else { rw };
            let py = if i & 2 == 0 { -rw } else { rw };
            let h = if i & 4 == 0 { levels[0] } else { levels[1] };
            o + x * px + y * py + axis * h
        })
        .collect();
    let (Some(&first), Some(&last)) = (corners.first(), corners.last()) else {
        return Ok(None);
    };
    let reach = first.distance(last) + margin;
    let (Some(sa), Some(sc)) = (
        support(body, s0, p_end, &corners, reach),
        support(body, s1, p_end, &corners, reach),
    ) else {
        return Ok(None);
    };
    // the faces across the wall's edges other than the round's two: where the opening comes
    // out of the part
    let own: Vec<Quadric> = [s0, s1]
        .into_iter()
        .filter_map(|f| Quadric::of(body, f))
        .collect();
    let mut lid_faces: Vec<FaceId> = Vec::new();
    let mut lids = Vec::new();
    let around = walls.iter().filter_map(|&w| body.face(w));
    for u in around.flat_map(|w| w.loops().flat_map(scx_brep::Loop::uses)) {
        let we = u.edge();
        for h in faces_of(body, we.id()) {
            if walls.contains(&h) || h == s0 || h == s1 || lid_faces.contains(&h) {
                continue;
            }
            if openings.iter().any(|o| one_surface(body, o.wall, h))
                || Quadric::of(body, h).is_some_and(|i| own.iter().any(|o| o.same(&i, near, size)))
            {
                continue;
            }
            let Some(sp) =
                edge_middle(body, we.id()).and_then(|mid| support(body, h, mid, &corners, reach))
            else {
                return Ok(None);
            };
            lids.push(sp);
            lid_faces.push(h);
        }
    }
    let (lids, either) = inside_corners(body, &lid_faces, lids, radius, m, cx)?;
    Ok(Some(PastOpening {
        frame,
        profile,
        levels,
        cut_levels: [None; 2],
        exits: BTreeSet::new(),
        stands: Vec::new(),
        supports: [sa, sc],
        lids,
        either,
        beyond,
        tolerance: near,
        walls: walls.to_vec(),
        both,
        caps: Vec::new(),
        rest: Vec::new(),
        gives: Vec::new(),
    }))
}

/// The `lids` on `faces` parted: those the part lies behind all of, and the runs of them that meet each
/// other at inside corners only (a slot's two walls and its floor), behind any one of which it lies.
/// A lid that meets one at an outside corner, or smoothly, stays among the first. So do all where there is
/// more than one run, two slots side by side: what stands between them was gone in the opening, and a fill
/// behind each lid of the one for each lid of the other would leave its edge there, which nobody picked.
///
/// # Errors
///
/// A spent budget or a stop, and a step's defect.
fn inside_corners(
    body: &Brep,
    faces: &[FaceId],
    lids: Vec<Support>,
    reach: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Support>, Vec<Support>), InsertError> {
    let n = faces.len();
    if n < 2 {
        return Ok((lids, Vec::new()));
    }
    // the runs and the parting, each lid held against the others
    m.pay((n * n) as u64, cx)?;
    // the run each lid is in, by its least lid; and whether one meets another otherwise
    let mut run: Vec<usize> = (0..faces.len()).collect();
    let mut other = vec![false; faces.len()];
    for (i, &f) in faces.iter().enumerate() {
        let uses = body.face(f).into_iter().flat_map(scx_brep::Face::loops);
        for u in uses.flat_map(scx_brep::Loop::uses) {
            m.pay(n as u64, cx)?;
            let e = u.edge().id();
            let met = faces_of(body, e).into_iter().find(|&g| g != f);
            let Some(j) = met.and_then(|g| faces.iter().position(|&x| x == g)) else {
                continue;
            };
            if j < i {
                continue;
            }
            let before = m.budget.used();
            let bend = character(body, e, reach, &mut m.budget, cx.stop);
            cx.scratch
                .note_charged(m.budget.used().saturating_sub(before));
            match bend {
                Ok(Character::Sharp(Bend::Concave)) => {
                    let (a, b) = (run.get(i).copied(), run.get(j).copied());
                    if let (Some(a), Some(b)) = (a, b) {
                        for r in &mut run {
                            if *r == a.max(b) {
                                *r = a.min(b);
                            }
                        }
                    }
                }
                Err(cause) if stops(cause.kind()) => return Err(InsertError::Plan(cause)),
                Ok(_) | Err(_) => {
                    for k in [i, j] {
                        if let Some(o) = other.get_mut(k) {
                            *o = true;
                        }
                    }
                }
            }
        }
    }
    let mixed: BTreeSet<usize> = run
        .iter()
        .zip(&other)
        .filter_map(|(r, o)| o.then_some(*r))
        .collect();
    let mut many: BTreeMap<usize, usize> = BTreeMap::new();
    for r in run.iter().filter(|r| !mixed.contains(r)) {
        *many.entry(*r).or_default() += 1;
    }
    let mut runs = many.into_iter().filter(|x| x.1 > 1).map(|x| x.0);
    let (Some(one), None) = (runs.next(), runs.next()) else {
        return Ok((lids, Vec::new()));
    };
    let (mut all, mut either) = (Vec::new(), Vec::new());
    for (r, lid) in run.into_iter().zip(lids) {
        if r == one {
            either.push(lid);
        } else {
            all.push(lid);
        }
    }
    Ok((all, either))
}

/// Where the rounds of `radius` along `edges` end on the wall of an opening cut through the
/// part ([`plan_over_at`]), one plan per such wall; `None` where no end does, the chain is
/// not a run of sharp edges of one convexity, or the refusal's witness `failed` (its traced
/// edge and end face) is not one of them: the traced edge not picked, or no end of the
/// picked run holding it planned on that face. The witness binds the route to the end that
/// refused, not to an opening elsewhere on the picks.
fn plan_over(
    body: &Brep,
    edges: &[EdgeId],
    radius: f64,
    failed: (EdgeId, FaceId),
    meter: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Vec<PastOpening>> {
    if !edges.contains(&failed.0) {
        return Ok(None);
    }
    let before = meter.budget.uncounted();
    let mut bend = None;
    let mut seen_at: Vec<(VertexId, usize, EdgeId)> = Vec::new();
    for &e in edges {
        match character(body, e, radius, &mut meter.budget, cx.stop) {
            Ok(Character::Sharp(b)) if bend.is_none_or(|x| x == b) => bend = Some(b),
            Err(cause) if stops(cause.kind()) => {
                cx.scratch
                    .note_charged(meter.budget.uncounted().saturating_sub(before));
                return Err(InsertError::Plan(cause));
            }
            // a defect is the route's answer (t2's review 1221zzQW); a refusal plans nothing
            Err(cause) => {
                cx.scratch
                    .note_charged(meter.budget.uncounted().saturating_sub(before));
                return meter.failed(
                    cause.kind(),
                    || crate::insert::OverOpeningWhy::Plan(cause),
                    cx,
                );
            }
            Ok(_) => {
                cx.scratch
                    .note_charged(meter.budget.uncounted().saturating_sub(before));
                return Ok(None);
            }
        }
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        for v in edge.ends() {
            match seen_at.iter_mut().find(|(w, _, _)| *w == v) {
                Some((_, n, _)) => *n += 1,
                None => seen_at.push((v, 1, e)),
            }
        }
    }
    cx.scratch
        .note_charged(meter.budget.uncounted().saturating_sub(before));
    let both = bend == Some(Bend::Convex);
    let run = run_of(body, edges, failed.0);
    let openings: Vec<Opened> = seen_at
        .into_iter()
        .filter(|&(_, n, _)| n == 1)
        .filter_map(|(v, _, e)| opened_at(body, e, v))
        .collect();
    let mut plans: Vec<PastOpening> = Vec::new();
    let mut witnessed = false;
    for at in &openings {
        // an opening's walls are planned together, once
        if plans.iter().any(|p| p.walls.contains(&at.wall)) {
            continue;
        }
        let of_one: Vec<&Opened> = openings
            .iter()
            .filter(|o| o.wall == at.wall || o.one_with(at, body))
            .collect();
        let mut walls: Vec<FaceId> = Vec::new();
        for o in &of_one {
            if !walls.contains(&o.wall) {
                walls.push(o.wall);
            }
        }
        // how near is by the opening and the blend, not by a body that may reach far off
        let size = 2.0 * at.radius + radius;
        let near = lone_piece::allowance(body, at.end.0, size, cx);
        if let Some(p) = plan_over_at(
            body, at, &walls, &openings, radius, near, size, both, meter, cx,
        )? {
            witnessed |= of_one
                .iter()
                .any(|o| o.wall == failed.1 && run.contains(&o.edge));
            plans.push(p);
        }
    }
    Ok(witnessed.then_some(plans))
}

/// Two of the picked edges of `asks` that are pieces of one straight edge, parted by an opening
/// cut through the part, where the blend passes beside that opening: the first piece's edge and
/// the opening's wall, for [`round_over_opening`] (row `PF8894`). `None` where no pair is.
///
/// The pieces lie on one line between the same two surfaces, and the ends that face each other
/// are the only things on one wall there, exactly a cylinder. Each line of the blend along the
/// edge meets that wall or passes it; how far it passes the wall's axis is linear over the
/// section, so its greatest is at the edge or at a rail. Where every line meets the wall, each
/// piece's blend ends on it and this gives `None`. Where one passes beside it, there is no end
/// on the wall at all: which refusal the blend then meets, or which route, turned on where the
/// wall's seam lies. The section's rails are read exactly between planes; beside a curved face
/// the blend is taken to pass. The wall is read as the whole cylinder. What stands in an opening is
/// asked of every one that is filled ([`stands_clear`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn parted_picks(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<(EdgeId, FaceId)>, InsertError> {
    if asks.iter().map(|a| a.edges.len()).sum::<usize>() < 2 {
        return Ok(None);
    }
    let Some((size, _, reach)) = one_size(asks, opts) else {
        return Ok(None);
    };
    let ends = parted_ends(body, asks);
    for (i, a) in ends.iter().enumerate() {
        for b in ends.iter().skip(i + 1) {
            if a.faces_across(b, body, reach) && a.passes_beside(body, (&size, reach), cx)? {
                return Ok(Some((a.edge, a.wall)));
            }
        }
    }
    Ok(None)
}

/// Each end of an edge `asks` picks that lies on one cylinder besides the edge's two faces; none where
/// a pick is no edge.
fn parted_ends(body: &Brep, asks: &[BlendAsk]) -> Vec<Parted> {
    let mut ends: Vec<Parted> = Vec::new();
    for e in asks.iter().flat_map(|a| a.edges.iter().copied()) {
        let Some(edge) = body.edge(e) else {
            return Vec::new();
        };
        let [s0, s1] = faces_of(body, e)[..] else {
            continue;
        };
        for v in edge.ends() {
            let mut others = faces_at(body, v);
            others.retain(|f| *f != s0 && *f != s1);
            let [wall] = others[..] else {
                continue;
            };
            let Some(Quadric::Cone {
                origin,
                axis,
                radius,
                tan: 0.0,
            }) = Quadric::of(body, wall)
            else {
                continue;
            };
            let Some((at, onward, _)) = end_onward(body, e, v) else {
                continue;
            };
            ends.push(Parted {
                edge: e,
                faces: [s0, s1],
                wall,
                axis: (origin, axis, radius),
                at,
                onward,
            });
        }
    }
    ends
}

/// Whether the blend `out` of picks parted by an opening ([`parted_picks`]) leaves some of the
/// opening's mouth between them that the whole edge's blend takes away: an edge of `out` with its
/// middle on the wall's cylinder and in one of the edge's two flat faces, nearer to the edge's line than the
/// rail there. Where more openings come out into this one, what stands beside it has an edge that
/// nobody could pick, and the two blends may end on either side of it.
///
/// One point of each edge is read: a screen for what is left standing, no proof that nothing is. Beside a
/// curved face nothing is read.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn mouth_left(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    out: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some((size, _, reach)) = one_size(asks, opts) else {
        return Ok(false);
    };
    let flat = |f| matches!(Quadric::of(body, f), Some(Quadric::Plane { .. }));
    let ends = parted_ends(body, asks);
    for (i, a) in ends.iter().enumerate() {
        pay((ends.len() - i) as u64, budget, cx)?;
        for b in ends.iter().skip(i + 1) {
            if !(a.faces_across(b, body, reach) && a.faces.into_iter().all(flat)) {
                continue;
            }
            let away = match character(body, a.edge, reach, budget, cx.stop) {
                Ok(Character::Sharp(Bend::Convex)) => -1.0,
                Ok(Character::Sharp(_)) => 1.0,
                Err(e) if stops(e.kind()) => return Err(InsertError::Plan(e)),
                Ok(_) | Err(_) => continue,
            };
            let Some(rails) = a.rails(body, (&size, reach), away) else {
                continue;
            };
            let (origin, axis, radius) = a.axis;
            let near = FIND * radius;
            let gap = (b.at - a.at).dot(a.onward);
            for e in out.edges() {
                pay(1, budget, cx)?;
                let Some(p) = edge_middle(out, e.id()) else {
                    continue;
                };
                let from = p - a.at;
                let along = from.dot(a.onward);
                let off_wall = ((p - origin).cross(axis).length() - radius).abs();
                if !(0.0..=gap).contains(&along) || off_wall > near {
                    continue;
                }
                let short = |(into, back): (Vec3, f64)| {
                    let deep = from.dot(into);
                    let off_face = (from - a.onward * along - into * deep).length();
                    off_face <= near && (-near..back - near).contains(&deep)
                };
                if rails.into_iter().any(short) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether nothing of the part is seen to stand in the opening of the wall
/// `(origin, axis, radius, tan)` between the two `ends` of the edge's pieces, within [`MARGIN`]
/// of the blend's `reach`: no edge comes inside the wall there, read at its ends, its middle and
/// its point nearest the gap's middle; one not read counts as standing there. It only chooses
/// who answers: that each filling is empty is proved by a Boolean ([`columns`]), and one that is
/// not is a refusal by name. `level` leaves out the edges square to the axis: a floor's, whole or
/// cut by the part's side, or a narrower wall's farther in. What stands there has others.
///
/// Every edge is paid from `budget` before it is read, one left out by its level too.
fn looks_clear(
    body: &Brep,
    (origin, axis, radius, tan): (Point3, Vec3, f64, f64),
    [a, b]: [Point3; 2],
    (reach, near): (f64, f64),
    level: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let gap = b - a;
    let mid = a + gap * 0.5;
    let within = 0.5 * gap.length() + MARGIN * reach;
    // how far off the axis, and along it
    let about = |p: Point3| ((p - origin).cross(axis).length(), (p - origin).dot(axis));
    let stands = |p: Point3| {
        let (off, along) = about(p);
        p.distance(mid) <= within && off < radius + tan * along - near
    };
    for e in body.edges() {
        // its two ends and its middle
        pay(3, budget, cx)?;
        let read: Vec<Point3> = e
            .ends()
            .into_iter()
            .filter_map(|v| body.vertex(v))
            .map(scx_brep::Vertex::point)
            .chain(edge_middle(body, e.id()))
            .collect();
        if level
            && let Some((_, along)) = read.first().map(|p| about(*p))
            && read.iter().all(|p| (about(*p).1 - along).abs() <= near)
        {
            continue;
        }
        if read.into_iter().any(stands) {
            return Ok(false);
        }
        match closest_to_point(body, &[], &[e.id()], mid, budget, cx.stop) {
            Ok(Some(n)) if !stands(n.point) => {}
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            // a pole's edge has no curve; its end is read above
            Ok(None) => {}
            Ok(Some(_)) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// An end of a picked edge on the wall of a round opening ([`parted_picks`]).
struct Parted {
    /// The edge.
    edge: EdgeId,
    /// Its two faces.
    faces: [FaceId; 2],
    /// The opening's wall.
    wall: FaceId,
    /// The wall's axis (a point and its direction) and radius.
    axis: (Point3, Vec3, f64),
    /// The end.
    at: Point3,
    /// The direction on past it.
    onward: Vec3,
}

impl Parted {
    /// Whether `b` is the end of the same straight edge's next piece, across the same wall.
    /// How near is by the opening, so that no solid far off, nor the part's own size, takes two
    /// edges beside each other for one.
    fn faces_across(&self, b: &Self, body: &Brep, reach: f64) -> bool {
        let near = FIND * self.axis.2;
        let size = 2.0 * self.axis.2 + reach;
        let gap = b.at - self.at;
        let straight = |e: EdgeId| {
            matches!(
                body.edge(e).map(scx_brep::Edge::shape),
                Some(scx_brep::EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                })
            )
        };
        let same = |f: FaceId, g: FaceId| {
            f == g
                || matches!((Quadric::of(body, f), Quadric::of(body, g)), (Some(p), Some(q))
                    if p.same(&q, near, size))
        };
        let [f0, f1] = self.faces;
        let [g0, g1] = b.faces;
        self.edge != b.edge
            && self.wall == b.wall
            && straight(self.edge)
            && straight(b.edge)
            && gap.dot(self.onward) > 0.0
            && gap.cross(self.onward).length() <= near
            && self.onward.dot(b.onward) < 0.0
            && self.onward.cross(b.onward).length() <= FIND
            && ((same(f0, g0) && same(f1, g1)) || (same(f0, g1) && same(f1, g0)))
    }

    /// Whether a line of the blend of `size` along the edge passes beside the wall
    /// ([`parted_picks`]): one that only touches it, to
    /// [`FIND`] of its radius, counts.
    fn passes_beside(
        &self,
        body: &Brep,
        (size, reach): (&Size, f64),
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        let axis = self.axis.1;
        // the wall's opening runs along the edge: no line of the blend crosses it
        let Some(off): Option<Vec3> = self.onward.cross(axis).normalized().map(Into::into) else {
            return Ok(false);
        };
        let [f0, f1] = self.faces;
        let flat = |f| matches!(Quadric::of(body, f), Some(Quadric::Plane { .. }));
        if !(flat(f0) && flat(f1)) {
            return Ok(true);
        }
        let mut budget = cx.budget();
        let bend = character(body, self.edge, reach, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.uncounted());
        let away = match bend {
            Ok(Character::Sharp(Bend::Convex)) => -1.0,
            Ok(Character::Sharp(_)) => 1.0,
            Err(e) if stops(e.kind()) => return Err(InsertError::Plan(e)),
            Ok(_) | Err(_) => return Ok(false),
        };
        Ok(self.rails_pass(body, off, (size, reach), away))
    }

    /// [`Self::passes_beside`] of a convex edge, its bend read by the caller.
    fn passes_beside_convex(&self, body: &Brep, size: &Size, reach: f64) -> bool {
        let Some(off) = self.onward.cross(self.axis.1).normalized().map(Into::into) else {
            return false;
        };
        let flat = |f| matches!(Quadric::of(body, f), Some(Quadric::Plane { .. }));
        !self.faces.into_iter().all(flat) || self.rails_pass(body, off, (size, reach), -1.0)
    }

    /// Whether a rail of the blend, on one of the edge's two flat faces, runs past the wall: farther from its
    /// axis along `off` than its radius. The rails run into the faces the way `away` says, -1 at a convex edge.
    fn rails_pass(&self, body: &Brep, off: Vec3, sized: (&Size, f64), away: f64) -> bool {
        let (origin, _, radius) = self.axis;
        let past = |p: Point3| (p - origin).dot(off).abs() > radius * (1.0 - FIND);
        self.rails(body, sized, away)
            .is_some_and(|rails| rails.into_iter().any(|(d, back)| past(self.at + d * back)))
    }

    /// The way from the edge into each of its two flat faces, square to it, and how far from the edge the
    /// rail of the blend runs there; `away` as [`Self::rails_pass`] has it.
    fn rails(
        &self,
        body: &Brep,
        (size, reach): (&Size, f64),
        away: f64,
    ) -> Option<[(Vec3, f64); 2]> {
        let [f0, f1] = self.faces;
        let (n0, n1) = (
            crate::cliff::outward_at(body, f0, self.at)?,
            crate::cliff::outward_at(body, f1, self.at)?,
        );
        // from the edge into each face, square to the edge
        let into = |n: Vec3, m: Vec3| -> Option<Vec3> {
            Some(Vec3::from((m - n * m.dot(n)).normalized()?) * away)
        };
        let (d0, d1) = (into(n0, n1)?, into(n1, n0)?);
        let half = 0.5 * fmath::atan2(d0.cross(d1).length(), d0.dot(d1));
        let back = match size {
            Size::Radius(_) => reach / fmath::tan(half),
            Size::ChordWidth(_) => 0.5 * reach / fmath::sin(half),
            _ => reach,
        };
        Some([(d0, back), (d1, back)])
    }
}

/// The picked `edges` joined to `from` through shared vertices: the run (chain) holding it.
fn run_of(body: &Brep, edges: &[EdgeId], from: EdgeId) -> Vec<EdgeId> {
    let ends = |e: EdgeId| body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec());
    let mut run = vec![from];
    let mut grew = true;
    while grew {
        grew = false;
        for &e in edges {
            if run.contains(&e) {
                continue;
            }
            let ev = ends(e);
            if run.iter().any(|&r| ends(r).iter().any(|v| ev.contains(v))) {
                run.push(e);
                grew = true;
            }
        }
    }
    run
}

/// `a` with `b` by `how`: `None` where the Boolean refuses.
pub(crate) fn op(a: &Brep, b: &Brep, how: BooleanOp, cx: &mut Cx<'_>) -> Step<Done<NoItems>> {
    match boolean(a, b, how, cx) {
        Ok(done) => Ok(Some(done)),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// The prism of `outer` (holes `holes`) in `frame`'s plane from `span[0]` to `span[1]`
/// along its z axis.
pub(crate) fn prism(
    frame: &Frame,
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    span: [f64; 2],
    cx: &mut Cx<'_>,
) -> Step<Brep> {
    let Ok(region) = Region::new(outer, holes, cx.doc.resolution()) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    match scx_make::extrude(&region, frame, span, cx) {
        Ok(made) => Ok(Some(made.body)),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// The opening's column: its floor's outline extruded along the walls' direction.
fn column(p: &PastOpening, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Brep> {
    let outer = p.profile.outer().segments().to_vec();
    let holes = p
        .profile
        .holes()
        .iter()
        .map(|h| h.segments().to_vec())
        .collect();
    let Some(mut col) = m.prism(&p.frame, outer, holes, p.levels, cx)? else {
        return Ok(None);
    };
    for past in &p.stands {
        let Some(cut) = within(&col, past, m, cx)? else {
            return Ok(None);
        };
        col = cut;
    }
    Ok(Some(col))
}

/// The material of `s` within `within`: `None` where a step gives nothing.
fn within(within: &Brep, s: &Support, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Brep> {
    let (tool, how) = match *s {
        Support::Net {
            ref by,
            front,
            block: None,
        } => return beside(within, by, front, m, cx),
        Support::Net {
            ref by,
            front,
            block: Some(ref b),
        } => {
            let at = [
                [b.x[0], b.y[0]],
                [b.x[1], b.y[0]],
                [b.x[1], b.y[1]],
                [b.x[0], b.y[1]],
            ]
            .map(|[x, y]| Point2::new(x, y));
            let sides = at
                .iter()
                .zip(at.iter().cycle().skip(1))
                .map(|(a, b)| Segment::line(*a, *b))
                .collect();
            let Some(whole) = m.prism(&b.frame, sides, Vec::new(), b.levels, cx)? else {
                return Ok(None);
            };
            let Some(side) = beside(&whole, by, front, m, cx)? else {
                return Ok(None);
            };
            return Ok(m
                .op(within, &side, BooleanOp::Intersect, cx)?
                .map(|d| d.body));
        }
        Support::Behind {
            origin,
            x,
            y,
            half,
            from,
            to,
        } => {
            let Some(frame) = Frame::new(origin, x.cross(y), x) else {
                return Ok(None);
            };
            let corners = [[-half, -half], [half, -half], [half, half], [-half, half]];
            let outer = corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
                .collect();
            let Some(tool) = m.prism(&frame, outer, Vec::new(), [from, to], cx)? else {
                return Ok(None);
            };
            (tool, BooleanOp::Intersect)
        }
        Support::Turned {
            axis_from,
            rim_from,
            rim_to,
            axis_to,
            axis,
            inside,
        } => {
            // the profile in the plane of the axis and the rims, the axis the frame's y
            let off = |p: Point3| p - axis_from - axis * (p - axis_from).dot(axis);
            let Some(x) = off(rim_from)
                .normalized()
                .or_else(|| off(rim_to).normalized())
            else {
                return Ok(None);
            };
            let x: Vec3 = x.into();
            let Some(frame) = Frame::new(axis_from, x.cross(axis), x) else {
                return Ok(None);
            };
            let at = |p: Point3| {
                let v = p - axis_from;
                Point2::new(v.dot(x), v.dot(axis))
            };
            let mut points: Vec<Point2> = Vec::with_capacity(4);
            for p in [axis_from, rim_from, rim_to, axis_to] {
                let q = at(p);
                if points.last().is_none_or(|l| *l != q) {
                    points.push(q);
                }
            }
            let n = points.len();
            let outer: Vec<Segment> = (0..n)
                .filter_map(|i| {
                    let (a, b) = (*points.get(i)?, *points.get((i + 1) % n)?);
                    (a != b).then(|| Segment::line(a, b))
                })
                .collect();
            let Ok(region) = Region::new(outer, Vec::new(), cx.doc.resolution()) else {
                return Ok(None);
            };
            let made = m.run(
                cx,
                |cx| scx_make::revolve(&region, &frame, Turn::Full, cx),
                |_| 0,
            )?;
            let tool = match made {
                Ok(made) => made.body,
                Err(e) => {
                    return m.failed(e.kind(), || crate::insert::OverOpeningWhy::Make(e), cx);
                }
            };
            let how = if inside {
                BooleanOp::Intersect
            } else {
                BooleanOp::Subtract
            };
            (tool, how)
        }
    };
    Ok(m.op(within, &tool, how, cx)?.map(|d| d.body))
}

/// The part of `within` on the side `front` of the surface `by`: `None` where it does not
/// divide `within` or the split is refused.
fn beside(within: &Brep, by: &Surface, front: bool, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Brep> {
    let sides = m.run(
        cx,
        |cx| split(within, &Tool::Surface(by), cx),
        |r| r.as_ref().map_or(0, |s| s.done.report.work),
    )?;
    let sides = match sides.and_then(|s| s.all_on_a_side().map(|()| s)) {
        Ok(s) => s,
        Err(e) => return m.failed(e.kind(), || crate::insert::OverOpeningWhy::Boolean(e), cx),
    };
    if sides.front.is_empty() || sides.back.is_empty() {
        return Ok(None);
    }
    let side = if front { &sides.front } else { &sides.back };
    Ok(sides.done.body.part(side, cx.doc).ok().map(|(b, _)| b))
}

const OUTSIDE: PointClass = PointClass::In(RegionId::OUTSIDE);

/// `body` (the part filled within `columns`) with the faces either side of each edge whose
/// middle lies within or on a column merged where they lie on one surface
/// ([`scx_brep::Draft::merge_faces_across`]); an edge whose merge is refused stays. `None`
/// where the draft does not finish.
fn splits_merged(
    body: Brep,
    columns: &[Brep],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, Changes)> {
    let mut on_column = Vec::new();
    let ids: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    for e in ids {
        let Some(mid) = edge_middle(&body, e) else {
            continue;
        };
        for col in columns {
            if m.class(col, mid, cx)?.is_some_and(|c| c != OUTSIDE) {
                on_column.push(e);
                break;
            }
        }
    }
    let mut draft = body.edit();
    let none = BTreeSet::new();
    let mut any = false;
    for e in on_column {
        // an edge a merge before took away, or between faces on two surfaces, stays as it is
        any |= draft.merge_faces_across(e, &none, cx.doc).is_ok();
    }
    if !any {
        return Ok(Some((body, Changes::default())));
    }
    Ok(draft.finish(cx.doc).ok())
}

/// Pays for a copy of `c`: `pay` is told of each entry and all it names before that is read. Composing it with
/// another is more, and paid for there ([`Changes::then_by`]).
///
/// # Errors
///
/// The one `pay` gives, which ends the reading.
fn read_history<E>(c: &Changes, mut pay: impl FnMut(u64) -> Result<(), E>) -> Result<(), E> {
    fn kind<I, E>(
        k: &scx_brep::EntityChanges<I>,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<(), E> {
        for (_, from) in &k.created {
            pay(1 + from.as_slice().len() as u64)?;
        }
        for m in &k.merged {
            pay(1 + (m.absorbed.len() + m.taken.len()) as u64)?;
        }
        for s in &k.split {
            pay(1 + s.pieces.len() as u64)?;
        }
        pay((k.replaced.len() + k.removed.len() + k.coincident.len()) as u64)
    }
    kind(&c.faces, &mut pay)?;
    kind(&c.edges, &mut pay)?;
    kind(&c.vertices, &mut pay)
}

/// `changes` and then `cuts`, whose result is `out`, as one, both left as they are: the copies are paid for
/// before they are made, and then each read of the composing.
///
/// # Errors
///
/// A spent balance or a stop.
fn composed(
    changes: &Changes,
    cuts: Option<&Changes>,
    out: &Brep,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Changes, InsertError> {
    for c in core::iter::once(changes).chain(cuts) {
        read_history(c, |n| m.pay(n, cx))?;
    }
    Ok(match cuts {
        Some(c) => (changes.clone()).then_by(c.clone(), out, |o| o, |n| m.pay(n as u64, cx))?,
        None => changes.clone(),
    })
}

/// How many slots of a table are paid for at once, the stop looked at before them.
const SLOTS: usize = 256;

/// The `i`-th slot of `slots` about to be read, a deleted entity's too: the next [`SLOTS`] of them are paid
/// for where it is the first of those.
fn slot_read(i: usize, slots: usize, m: &mut Meter, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    if i.is_multiple_of(SLOTS) {
        m.pay(SLOTS.min(slots - i) as u64, cx)?;
    }
    Ok(())
}

/// Whether the entity `id` with the origins `from` (`None`: one that was there before, its own origin) is to
/// be taken for new, none of them being `own`, one of its kind that stays. The origins are paid for before
/// they are read.
fn is_new(
    id: Origin,
    from: Option<&scx_brep::Origins>,
    own: impl Fn(&Origin) -> bool,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(from) = from else {
        return Ok(!own(&id));
    };
    m.pay(from.as_slice().len() as u64, cx)?;
    Ok(!from.iter().any(own))
}

/// Edges and vertices of the part as it was given that are taken for a route's own: what they bounded is gone.
pub(crate) type Gone = (BTreeSet<EdgeId>, BTreeSet<VertexId>);

/// `body` with the ends of the fills within their openings taken out again: for each of `caps`, planes (a
/// point and the normal) and the column the fill was of, the faces either side of each edge that lies on such
/// a plane and on or in that column merged where they lie on one surface, and the curves parted there
/// joined. Only what is not the part's own by `changes`, all that was done to the part so far from the part as
/// it was given but for `gone`: a line drawn on it stays, level with a fill's end or on it (row `PF12375`). A division that
/// does not merge or join stays too, so the part's edges are not counted on to be as many as before.
/// `None` where nothing merges or the draft does not finish.
///
/// # Errors
///
/// A spent balance or a stop, looked at in every walk and before each merge and each join.
// perf: PF12375: a point of each new edge and vertex on such a plane is classified against the column; a
// merge or a join passes over the tables, which is paid before it is made
pub(crate) fn caps_merged(
    body: &Brep,
    caps: &[(&[(Point3, Vec3)], &Brep)],
    changes: &Changes,
    gone: &Gone,
    near: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, Changes)> {
    let on = |planes: &[(Point3, Vec3)], p: Point3| {
        let level = |(o, n): &(Point3, Vec3)| (p - *o).dot(*n).abs() <= near;
        planes.iter().any(level)
    };
    let slot = |i: usize| u32::try_from(i).unwrap_or(u32::MAX);
    // in the order they are found, each once
    let (mut along, mut held) = (Vec::new(), BTreeSet::new());
    let slots = body.edge_slots();
    for (planes, column) in caps {
        for i in 0..slots {
            slot_read(i, slots, m, cx)?;
            let id = EdgeId::from_raw(slot(i));
            let Some(e) = body.edge(id).filter(|_| !held.contains(&id)) else {
                continue;
            };
            if !(on(planes, e.start().point()) && on(planes, e.end().point())) {
                continue;
            }
            let own = |o: &Origin| matches!(o, Origin::Edge(e) if !gone.0.contains(e));
            if !is_new(Origin::Edge(id), changes.edges.origins(id), own, m, cx)? {
                continue;
            }
            let Some(mid) = edge_middle(body, id).filter(|p| on(planes, *p)) else {
                continue;
            };
            if m.class(column, mid, cx)?.is_some_and(|c| c != OUTSIDE) {
                along.push(id);
                held.insert(id);
            }
        }
    }
    if along.is_empty() {
        return Ok(None);
    }
    let pass = (body.face_slots() + slots + body.vertex_slots()) as u64;
    m.pay(pass, cx)?;
    let mut draft = body.edit();
    let none = BTreeSet::new();
    let mut any = false;
    for e in along {
        m.pay(pass, cx)?;
        any |= draft.merge_faces_across(e, &none, cx.doc).is_ok();
    }
    if !any {
        return Ok(None);
    }
    let (mut at, mut held) = (Vec::new(), BTreeSet::new());
    let slots = body.vertex_slots();
    for (planes, column) in caps {
        for i in 0..slots {
            slot_read(i, slots, m, cx)?;
            let id = VertexId::from_raw(slot(i));
            let Some(v) = body.vertex(id).filter(|_| !held.contains(&id)) else {
                continue;
            };
            let own = |o: &Origin| matches!(o, Origin::Vertex(v) if !gone.1.contains(v));
            if on(planes, v.point())
                && is_new(Origin::Vertex(id), changes.vertices.origins(id), own, m, cx)?
                && m.class(column, v.point(), cx)?
                    .is_some_and(|c| c != OUTSIDE)
            {
                at.push(id);
                held.insert(id);
            }
        }
    }
    for v in at {
        m.pay(2 * pass, cx)?;
        // a vertex the merge took away, or one that joins anything else, stays as it is
        let _joined = draft.join_edges_at(v, &none, cx.doc).is_ok()
            || draft.join_curves_at(v, cx.doc).is_ok();
    }
    m.pay(pass, cx)?;
    Ok(draft.finish(cx.doc).ok())
}

/// `body` with the faces `made` merged across each edge between two of them where they lie
/// on one surface ([`scx_brep::Draft::merge_faces_across`]), and the vertices those edges
/// ended at that are left between two edges of one curve taken out (as [`join_run_on`]). A
/// merge or join that is refused leaves the edge or vertex as it was; `None` where nothing
/// merges or the draft does not finish.
fn made_merged(body: &Brep, made: &[FaceId], cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let between: Vec<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| {
            let faces = faces_of(body, e);
            faces.len() == 2 && faces.iter().all(|f| made.contains(f))
        })
        .collect();
    if between.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let none = BTreeSet::new();
    let mut ends: Vec<VertexId> = Vec::new();
    let mut any = false;
    for e in between {
        if let Some(edge) = body.edge(e) {
            ends.extend(edge.ends());
        }
        any |= draft.merge_faces_across(e, &none, cx.doc).is_ok();
    }
    if !any {
        return None;
    }
    for v in ends {
        // a vertex the merge took away, or one that joins anything else, stays as it is
        let _joined = draft.join_edges_at(v, &none, cx.doc).is_ok()
            || draft.join_curves_at(v, cx.doc).is_ok();
    }
    draft.finish(cx.doc).ok()
}

/// The vertices where two of the edges `picked` run on into each other and nothing else ends.
fn plain_joints(body: &Brep, picked: &[EdgeId]) -> Vec<Point3> {
    body.vertices()
        .filter(|v| v.edges().count() == 2 && v.edges().all(|e| picked.contains(&e.id())))
        .map(scx_brep::Vertex::point)
        .collect()
}

/// The vertices `at` of `body` taken out where the fill parted one curve of the part (the
/// pin's `join_run_on`): a vertex of two edges between the same two faces, the two edges
/// joined into one. A vertex that joins anything else, or whose join is refused, stays.
pub(crate) fn join_run_on(body: Brep, at: &[VertexId], cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let mut draft = body.edit();
    let none = BTreeSet::new();
    let mut any = false;
    for &v in at {
        if faces_at(&body, v).len() != 2 || body.vertex(v).is_none_or(|x| x.edges().count() != 2) {
            continue;
        }
        // a join the two curves refuse leaves the vertex (the pin's rollback)
        if draft.join_edges_at(v, &none, cx.doc).is_ok() || draft.join_curves_at(v, cx.doc).is_ok()
        {
            any = true;
        }
    }
    if !any {
        return Some((body, Changes::default()));
    }
    draft.finish(cx.doc).ok()
}

/// The edges of a body with the faces beside each, gathered once for the reads of [`edges_through`].
pub(crate) struct Beside(Vec<(EdgeId, Vec<FaceId>)>);

impl Beside {
    /// The edges, in the order of their ids.
    pub(crate) fn edges(&self) -> impl ExactSizeIterator<Item = EdgeId> {
        self.0.iter().map(|(e, _)| *e)
    }
}

/// The edges of `body` that have a face, in the order of their ids: every slot, a deleted edge's too, and
/// every fin is paid for before it is read.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn edges_beside(body: &Brep, cx: &mut Cx<'_>) -> Result<Beside, InsertError> {
    let mut budget = cx.budget();
    let mut read = || {
        let slots = body.edge_slots();
        let mut out = Vec::new();
        for i in 0..slots {
            if i.is_multiple_of(SLOTS) {
                crate::opposite::pay(&mut budget, cx.stop, SLOTS.min(slots - i))?;
            }
            let id = EdgeId::from_raw(u32::try_from(i).unwrap_or(u32::MAX));
            let Some(edge) = body.edge(id) else { continue };
            let (mut faces, mut held) = (Vec::new(), BTreeSet::new());
            for (k, f) in edge.fins().enumerate() {
                if k.is_multiple_of(SLOTS) {
                    let left = edge.fins().len() - k;
                    crate::opposite::pay(&mut budget, cx.stop, SLOTS.min(left))?;
                }
                if held.insert(f.face) {
                    faces.push(f.face);
                }
            }
            if !faces.is_empty() {
                out.push((id, faces));
            }
        }
        Ok(Beside(out))
    };
    let got = read();
    cx.scratch.note_charged(budget.uncounted());
    got
}

/// The edges of `body`, `edges` with their faces, through `p`: on each of the edge's faces and within `tol` of the
/// edge itself (the pin's `edges_through`): of two spans of one curve between the same two
/// faces, only the span holding `p`. Of those, the edges that run along `along`, the
/// direction there of the edge `p` was read on, to the angle a chain runs on over
/// ([`TURN_OVER_ANGLE`]): where a vertex stands at `p`, an edge that only ends there is not
/// the edge meant (row PF7104: a rim's middle at the top of its wall's seam).
pub(crate) fn edges_through(
    body: &Brep,
    edges: &Beside,
    (p, along): (Point3, Vec3),
    tol: f64,
    over: Option<FaceId>,
    cx: &mut Cx<'_>,
) -> Step<Vec<EdgeId>> {
    // on the round over the opening `over` (row PF6211) a read's defect is the route's
    // answer, whatever other edge the reads find (t2's review 1221zzQW); elsewhere a failed
    // read leaves its edge out
    let defect = |e: scx_bodyq::BodyqError, cx: &mut Cx<'_>, used: u64| match over {
        Some(wall) if e.kind() == scx_num::error::ErrorKind::Defect => {
            cx.scratch.note_charged(used);
            Some(InsertError::OverOpening {
                wall,
                cause: Box::new(crate::insert::OverOpeningWhy::Bodyq(e)),
            })
        }
        _ => None,
    };
    let mut budget = cx.budget();
    let mut out = Vec::new();
    for (e, faces) in &edges.0 {
        let e = *e;
        if let Err(end) = crate::opposite::pay(&mut budget, cx.stop, 1) {
            cx.scratch.note_charged(budget.uncounted());
            return Err(end);
        }
        let mut on = true;
        for &f in faces {
            let read = face_contains(body, f, p, &mut budget, cx.stop);
            // a defect put in this read on the round over an opening (the tests)
            #[cfg(test)]
            let read = if over.is_some() {
                tests::injected(f, read, cx.stop)
            } else {
                read
            };
            match read {
                Ok(true) => {}
                Err(e) if stops(e.kind()) => {
                    cx.scratch.note_charged(budget.uncounted());
                    return Err(stopped(e.kind(), cx));
                }
                Err(e) if let Some(hard) = defect(e, cx, budget.used()) => return Err(hard),
                Ok(false) | Err(_) => {
                    on = false;
                    break;
                }
            }
        }
        if !on {
            continue;
        }
        match closest_to_point(body, &[], &[e], p, &mut budget, cx.stop) {
            Ok(Some(n)) if n.distance.mm() <= tol => {
                let runs = runs_along(body, e, (p, along), tol, &mut budget, cx.stop);
                match runs {
                    Ok(true) => out.push(e),
                    Ok(false) => {}
                    Err(e) => {
                        cx.scratch.note_charged(budget.uncounted());
                        return Err(e);
                    }
                }
            }
            Err(e) if stops(e.kind()) => {
                cx.scratch.note_charged(budget.uncounted());
                return Err(stopped(e.kind(), cx));
            }
            Err(e) if let Some(hard) = defect(e, cx, budget.used()) => return Err(hard),
            Ok(_) | Err(_) => {}
        }
    }
    cx.scratch.note_charged(budget.uncounted());
    Ok(Some(out))
}

/// Whether edge `e` runs along `along`, either way, at its point nearest `p`, to
/// [`TURN_OVER_ANGLE`] ([`curve_runs_along`]). An edge with no curve does not.
///
/// # Errors
///
/// A spent budget or a stop.
fn runs_along(
    body: &Brep,
    e: EdgeId,
    at: (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
        body.edge(e).map(scx_brep::Edge::shape)
    else {
        return Ok(false);
    };
    curve_runs_along(curve, interval, at, tol, budget, stop)
}

/// Whether the piece of `curve` over `interval` runs along `along`, either way, at its point
/// nearest `p`, to [`TURN_OVER_ANGLE`]. That point is on the piece ([`Curve::foot_within`]):
/// the foot of a `p` just past an end is the end, not the curve's own past it, where a small
/// arc has turned on. A piece with no point within `tol` of `p`, no direction there, or
/// whose foot is refused, does not.
///
/// # Errors
///
/// A spent budget or a stop.
fn curve_runs_along(
    curve: &Curve,
    interval: &Extent1d,
    (p, along): (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    Ok(curve_along(curve, interval, (p, along), tol, budget, stop)?.unwrap_or(false))
}

/// [`curve_runs_along`], `None` where it is not read: `p` not inverted on the curve, or no unit
/// tangent at its foot.
///
/// # Errors
///
/// A spent budget or a stop.
fn curve_along(
    curve: &Curve,
    interval: &Extent1d,
    (p, along): (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    let foot = match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(inv) => curve.foot_within(interval, p, inv),
        Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    if foot.distance > tol {
        return Ok(Some(false));
    }
    let there = direction(curve, interval, foot.at);
    Ok(there.map(|d| d.cross(along).length() <= fmath::sin(TURN_OVER_ANGLE)))
}

/// The unit direction of `curve` at `at`, read from inside `interval`.
fn direction(curve: &Curve, interval: &Extent1d, at: f64) -> Option<Vec3> {
    let side = if at < interval.max() {
        Approach::Above
    } else {
        Approach::Below
    };
    curve.jet::<1>(at, side).d[0].normalized().map(Vec3::from)
}

/// The middle of edge `e` and its unit direction there ([`edges_through`]).
pub(crate) fn edge_middle_along(body: &Brep, e: EdgeId) -> Option<(Point3, Vec3)> {
    let scx_brep::EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    let at = interval.evaluate(0.5);
    Some((curve.point(at), direction(curve, interval, at)?))
}

/// The unit directions of edge `e` at its start and at its end, both the way it runs.
pub(crate) fn edge_ends_along(body: &Brep, e: EdgeId) -> Option<[Vec3; 2]> {
    let scx_brep::EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    let along = |at: f64| direction(curve, interval, at);
    Some([along(interval.min())?, along(interval.max())?])
}

/// The middle point of edge `e`.
pub(crate) fn edge_middle(body: &Brep, e: EdgeId) -> Option<Point3> {
    let scx_brep::EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    Some(curve.point(interval.evaluate(0.5)))
}

/// `c` then `next`.
pub(crate) fn then(c: Option<Changes>, next: Changes, body: &Brep) -> Changes {
    match c {
        None => next,
        Some(c) => c.then(next, body, |o| o),
    }
}

/// What [`cusps_healed`] did: the heal kept, if it was, and the work spent.
pub(crate) struct Heal {
    /// The healed body and its changes, where the heal is kept.
    pub(crate) done: Option<Done<scx_repair::CuspCause>>,
    /// The work of the shape tests and the heal.
    pub(crate) work: u64,
}

/// `body` (the round run on past the openings, cut again) with its curve cusps healed: the
/// pin's `heal_curve_cusps` (solidcore-ops `heal.rs`, kernel heal `heal::curve_cusps`) as its
/// `round_past_opening` calls it after the cut (T-7369, #34594), ported as
/// [`scx_repair::heal_cusps_kept`] on the shape tests of every edge ([`scx_check::shapes`],
/// tests 13 and 14, which the pin's kernel heal reads first). Where none fails, nothing more
/// is asked. The pin keeps the healed body where its full check of both bodies says it is
/// strictly better with no class more; here, as for the import (PF2127), where the edges the
/// heal touched fail fewer shape tests, none undecided (an operation does not check its own
/// result, 12-08; every edit the heal keeps is certified on its own).
///
/// The heal only ever helps (pin #34868): where the heal fails on the body (anything but a
/// stop or the budget: a body of another document, a defect in its draft), `body` goes on as
/// it came, the heal's notes set aside (the pin's `note_back`), and the result owes
/// [`Owed::PinRetry`] at body level (RD107, row PF5686): the pin's own carry-on past a failed
/// step.
///
/// With `whole` (the round over an opening, row PF6211) the reading and the heal it selects
/// run on one balance and are finished or the call is exhausted (t2's review 1221zzQW,
/// docs/01's budget): a reading that spent its share of the budget, the body's or a check the
/// heal asks (of a trial or of the edges it touched, [`scx_repair::CuspsHealed::spent`]), is
/// [`InsertError::Exhausted`], never a heal passed over or another kept in its place. An edge
/// left undecided by its geometry, and a failed heal, are as above either way.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn cusps_healed(body: &Brep, whole: bool, cx: &mut Cx<'_>) -> Result<Heal, InsertError> {
    let found = match scx_check::shapes(body, &[], cx) {
        Ok(f) => f,
        Err(e) => return Err(stopped(e.kind(), cx)),
    };
    let work = found.spent.work;
    let exhausted = |cx: &Cx<'_>| Err(stopped(scx_num::error::ErrorKind::Exhausted, cx));
    // the reading and the heal on one balance (PF6211)
    let mut balance = cx.budget();
    if whole && (found.ran_short() || balance.charge(work).is_err()) {
        return exhausted(cx);
    }
    let mark = cx.scratch.owed_mark();
    let healed = if whole {
        cx.metered(&mut balance, |cx| heal_cusps_kept(body, &found, cx))
    } else {
        heal_cusps_kept(body, &found, cx)
    };
    match healed {
        Ok(healed)
            if whole && (healed.spent || work.saturating_add(healed.work) > balance.limit()) =>
        {
            exhausted(cx)
        }
        // the heal's work counts whether it is kept or not (row PF5686)
        Ok(healed) => Ok(Heal {
            done: healed.kept.map(|k| k.done),
            work: work.saturating_add(healed.work),
        }),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        // the heal's work up to its failure is not counted: its error does not carry it
        Err(_) => {
            drop(cx.scratch.take_owed(mark));
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(Heal { done: None, work })
        }
    }
}

/// The concave rounds `asks` of one radius, refused as overflowing their end on an opening's
/// wall, built as the module says (the pin's `round_past_opening`). `None`, the refusal
/// standing, where no end is planned, a step gives nothing, the edges are not found again on
/// the filled part, or the round there is refused. So it is where an opening of `high`, which the
/// blend is higher than, is not among those planned: the round would end on its walls. `spent` is what
/// the call has spent before; the plan, the columns and the blend go on with that one balance.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn round_past_opening(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    high: &[slot::High],
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mark = cx.scratch.owed_mark();
    let mut meter = Meter::new(cx, spent, false, None)?;
    let Some(radius) = one_radius(asks, opts) else {
        return Ok(None);
    };
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if picked.is_empty() {
        return Ok(None);
    }
    let Some((at, plans)) = plan(body, &picked, radius, &mut meter, cx)? else {
        return Ok(None);
    };
    // by the ends, as two openings may have their walls on the same faces
    meter.pay((at.len() + high.len()) as u64, cx)?;
    let at: BTreeSet<VertexId> = at.into_iter().collect();
    if !high.iter().all(|h| h.ends.iter().any(|v| at.contains(v))) {
        return Ok(None);
    }
    let Columns::Made(columns) = columns(body, &plans, false, &mut meter, cx)? else {
        return Ok(None);
    };
    // another solid in an opening is filled over and cut out again, made anew: set aside instead
    // (row PF9243)
    let boxes: Vec<_> = columns.iter().map(|c| c.col.bounding_box()).collect();
    let set_aside = crate::set_aside::around(body, &picked, &boxes, true, cx, |part, cx| {
        round_past_opening(part, asks, opts, high, meter.used(), cx)
    })?;
    if let Some(made) = set_aside {
        return Ok(made);
    }
    let made = Made {
        picked: &picked,
        plans: &plans,
        columns,
        notches: &[],
        near: 0.0,
        retry: true,
        parted: false,
        clear: false,
        mark,
    };
    built(body, asks, opts, made, &mut meter, cx)
}

/// Whether [`round_over_opening`] applies, and what it built.
pub(crate) enum Over {
    /// No end is planned: the route does not apply and the refusal goes on as it was.
    NotPlanned,
    /// The route applies: the blend built on it, or `None` where a step of it gave nothing
    /// (the judgement's refusal is then the answer).
    Planned(Option<Box<Blended>>),
}

/// The blends `asks` of one constant size (rounds, equal chamfers: [`one_size`]), refused
/// as a rail passing over its end face ([`passes_over`]) where that face is the wall of an
/// opening cut through the part, a cylinder the part lies outside ([`plan_over`], row
/// PF6211): the blend on the part before the opening was cut, the opening then cut through
/// it, as the module says, the column the wall's whole cylinder through the part. The
/// judgement chooses the route: where the plan applies the route's answer stands
/// ([`Over::Planned`]). The plan is bound to the refusal's
/// witness `failed` (its traced edge and end face, [`plan_over`]); a plan whose geometry does
/// not fit ([`Columns::Inapplicable`]) leaves the refusal to the other routes, while a step
/// that gives nothing once planned ([`Columns::Failed`]) or a blend refused on the filled part
/// is the route's answer. With `parted` the route is chosen before any blend
/// ([`parted_picks`], row PF8894), so there is no refusal to stand: a blend too large on the filled
/// part is refused as too large on the pick it was found by.
///
/// # Errors
///
/// A spent budget or a stop, a step's defect, a piece run into that is not picked, and with
/// `parted` a blend too large.
pub(crate) fn round_over_opening(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    failed: (EdgeId, FaceId),
    spent: u64,
    parted: bool,
    cx: &mut Cx<'_>,
) -> Result<Over, InsertError> {
    let mark = cx.scratch.owed_mark();
    // one balance from the blend's own judgement on (t2's review 1221zzPW)
    let mut meter = Meter::new(cx, spent, true, Some(failed.1))?;
    let Some((_, _, reach)) = one_size(asks, opts) else {
        return Ok(Over::NotPlanned);
    };
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if picked.is_empty() {
        return Ok(Over::NotPlanned);
    }
    let Some(plans) = plan_over(body, &picked, reach, failed, &mut meter, cx)? else {
        return Ok(Over::NotPlanned);
    };
    // chosen before any blend, every opening filled must be empty there, each on its own: what
    // stands in one leaves the blend to its ends, as it was
    if parted && !stands_clear(body, &plans, &mut meter, cx)? {
        return Ok(Over::NotPlanned);
    }
    // the plan's own geometry decides whether the route applies; once it does, a step that
    // gives nothing is the route's answer (the refusal stands), not a way back to the
    // remaining routes
    let columns = match columns(body, &plans, true, &mut meter, cx)? {
        Columns::Made(c) => c,
        Columns::Inapplicable => return Ok(Over::NotPlanned),
        Columns::Failed => return Ok(Over::Planned(None)),
    };
    // as in [`round_past_opening`]; one that stands in the fill itself left the plan above
    let boxes: Vec<_> = columns.iter().map(|c| c.col.bounding_box()).collect();
    let mut planned = true;
    let set_aside = crate::set_aside::around(body, &picked, &boxes, true, cx, |part, cx| {
        Ok(
            match round_over_opening(part, asks, opts, failed, meter.used(), parted, cx)? {
                Over::NotPlanned => {
                    planned = false;
                    None
                }
                Over::Planned(made) => made.map(|made| *made),
            },
        )
    })?;
    if let Some(made) = set_aside {
        return Ok(if planned {
            Over::Planned(made.map(Box::new))
        } else {
            Over::NotPlanned
        });
    }
    let made = Made {
        picked: &picked,
        plans: &plans,
        columns,
        notches: &[],
        near: 0.0,
        retry: false,
        parted,
        clear: false,
        mark,
    };
    Ok(Over::Planned(
        built(body, asks, opts, made, &mut meter, cx)?.map(Box::new),
    ))
}

/// An opening's column, the fills of the part within it and the cut that takes the opening
/// out again.
struct Column {
    /// The column ([`column`]).
    col: Brep,
    /// The part's material within the column: the round's two faces' carried on, under the
    /// lids.
    fills: Vec<Brep>,
    /// The column less the part as it was: what the opening took.
    tool: Brep,
    /// What of the part stands within the fill, where the caller has it filled round ([`Apart::Round`]).
    /// The blend may take nothing of it: that is for the caller to see to.
    stands: Option<Brep>,
}

/// What [`columns`] gives.
enum Columns {
    /// The column, fills and cut of each plan.
    Made(Vec<Column>),
    /// The plans' geometry does not fit the route: an end not on its opening's wall (a step
    /// past it not in the opening, both classes decided), or with `apart` a fill proven to
    /// meet the part's material, unless that is filled round ([`Apart::Round`]).
    Inapplicable,
    /// A step gave nothing: a prism, a support's cut, a Boolean or a class not decided.
    Failed,
}

/// Whether nothing of `body` stands in any of the `plans`' openings: each opening's own cylinder,
/// over its whole planned length (past the part's box, `PastOpening::levels`), has no material in
/// common with the part, by the Boolean, so what comes in through a face's inside is found as an
/// edge is. A blend of the whole edge would run through what stands there (a loose chip, an arm),
/// and along a bore nearly parallel to the edge it reaches far, so no shorter stretch is asked.
/// Where the Boolean does not tell, the opening is not clear.
///
/// # Errors
///
/// A spent budget or a stop.
fn stands_clear(
    body: &Brep,
    plans: &[PastOpening],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let mut empty = |p: &PastOpening| -> Step<bool> {
        let Some(col) = column(p, m, cx)? else {
            return Ok(None);
        };
        // perf: PF8894: one Boolean per opening, on this route only
        let meet = m.op(&col, body, BooleanOp::Intersect, cx)?;
        Ok(meet.map(|x| x.body.faces().len() == 0))
    };
    for p in plans {
        match empty(p) {
            Ok(Some(true)) => {}
            Err(e) if stops(e.kind()) => return Err(e),
            Ok(_) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether a fill may meet the part's material ([`columns_as`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Apart {
    /// It may.
    No,
    /// Where it does the plans are inapplicable.
    Yes,
    /// Of a convex edge's opening it may: that is what stands in it, and comes with the column.
    Round,
}

/// [`columns_as`], `apart` or not.
///
/// # Errors
///
/// A spent budget or a stop.
fn columns(
    body: &Brep,
    plans: &[PastOpening],
    apart: bool,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Columns, InsertError> {
    let apart = if apart { Apart::Yes } else { Apart::No };
    columns_as(body, plans, apart, m, cx)
}

/// The column, fills and cut of each plan ([`Columns`]). With [`Apart::Yes`], a fill that meets the
/// part's material makes the plans inapplicable: the faces carried on over the opening then
/// do not bound what the opening took (a blind opening's floor, whose material lies under
/// it), so the part before the cut is not theirs. With [`Apart::Round`] what a convex edge's fill
/// meets comes with its column.
///
/// # Errors
///
/// A spent budget or a stop.
fn columns_as(
    body: &Brep,
    plans: &[PastOpening],
    apart: Apart,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Columns, InsertError> {
    let mut out = Vec::with_capacity(plans.len());
    for p in plans {
        let Some(col) = column(p, m, cx)? else {
            return Ok(Columns::Failed);
        };
        // the end lies on the opening's wall: a step past it is in the opening
        let (Some(in_body), Some(in_col)) =
            (m.class(body, p.beyond, cx)?, m.class(&col, p.beyond, cx)?)
        else {
            return Ok(Columns::Failed);
        };
        if in_body != OUTSIDE || !matches!(in_col, PointClass::In(r) if r != RegionId::OUTSIDE) {
            return Ok(Columns::Inapplicable);
        }
        let mut fills = Vec::with_capacity(2);
        let mut stands = None;
        let groups: Vec<Vec<Support>> = if p.both {
            vec![p.supports.to_vec()]
        } else {
            p.supports.iter().map(|s| vec![s.clone()]).collect()
        };
        for group in groups {
            let mut fill = col.clone();
            // within the round's face(s), below the part's top over the opening
            for s in group.iter().chain(&p.lids) {
                let Some(under) = within(&fill, s, m, cx)? else {
                    return Ok(Columns::Failed);
                };
                fill = under;
            }
            // and behind any one of the lids that meet at inside corners, a fill each: where they
            // lie over each other their union is the part's material there
            // perf: PF14011: one Boolean per such lid, at a slot the opening comes out through
            let mut parts = Vec::with_capacity(p.either.len().max(1));
            for s in &p.either {
                let Some(under) = within(&fill, s, m, cx)? else {
                    return Ok(Columns::Failed);
                };
                parts.push(under);
            }
            if parts.is_empty() {
                parts.push(fill);
            }
            for fill in parts {
                if apart != Apart::No {
                    // perf: PF6211: one Boolean per fill, on this route only
                    let Some(meet) = m.op(&fill, body, BooleanOp::Intersect, cx)? else {
                        return Ok(Columns::Failed);
                    };
                    if meet.body.faces().len() > 0 {
                        // one fill where it is both faces' material and no lid parts it
                        if !(apart == Apart::Round && p.both && p.either.is_empty()) {
                            return Ok(Columns::Inapplicable);
                        }
                        stands = Some(meet.body);
                    }
                }
                fills.push(fill);
            }
        }
        let Some(tool) = m.op(&col, body, BooleanOp::Subtract, cx)? else {
            return Ok(Columns::Failed);
        };
        out.push(Column {
            col,
            fills,
            tool: tool.body,
            stands,
        });
    }
    Ok(Columns::Made(out))
}

/// A new face of a blend, for [`alone`].
struct NewFace {
    /// The edge it runs on; `None` for a corner's.
    edge: Option<EdgeId>,
    /// Whether its blend may add material.
    adds: bool,
    /// The box of its blend there: of it and what it runs on, the edge or the corner's vertex, as the
    /// material lies between the two and a face at a slant has it outside its own box. `None`, near
    /// everything, where a wall is not [`straight_across`]: the material reaches past both there.
    bounds: Option<Extent3d>,
}

/// Whether both faces at the edge `e` are straight in a section square to it: flat ones, and a cylinder
/// or a cone along a circle about its own axis. In a ball, a ring or a bore along the edge the wall bows
/// out between the edge and the blend's far line, past the box of the two.
fn straight_across(body: &Brep, e: EdgeId) -> bool {
    let circle = body.edge(e).is_some_and(|e| {
        matches!(
            e.shape(),
            scx_brep::EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
    });
    faces_of(body, e).into_iter().all(|f| {
        body.face(f).is_some_and(|f| match f.surface() {
            Surface::Plane(_) => true,
            Surface::Cylinder(_) | Surface::Cone(_) => circle,
            _ => false,
        })
    })
}

/// Pays for reading the border of `face`, one unit, one for each loop and one for each of its uses, each
/// loop's by its length before it is walked; and how many that is.
///
/// # Errors
///
/// A spent budget or a stop.
fn border_paid(
    face: scx_brep::Face<'_>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<u64, InsertError> {
    m.pay(1, cx)?;
    let mut all = 1;
    for l in face.loops() {
        let long = 1 + l.len() as u64;
        m.pay(long, cx)?;
        all += long;
    }
    Ok(all)
}

/// The faces of the blends `made` on `filled`, and of their `corners`. A convex edge's blend only takes
/// material away, and so does a corner where every edge is convex; an edge that is not read may add
/// some.
///
/// # Errors
///
/// A spent budget or a stop.
fn new_faces(
    filled: &Brep,
    out: &Brep,
    (made, corners): (&[MadeFace], &[MadeCorner]),
    size: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Vec<NewFace>, InsertError> {
    let mut read: BTreeMap<EdgeId, bool> = BTreeMap::new();
    let mut convex = |e: EdgeId, m: &mut Meter, cx: &mut Cx<'_>| -> Result<bool, InsertError> {
        if let Some(&c) = read.get(&e) {
            return Ok(c);
        }
        let before = m.budget.uncounted();
        let c = crate::plan::convex(filled, e, size, &mut m.budget, cx.stop);
        cx.scratch
            .note_charged(m.budget.uncounted().saturating_sub(before));
        let c = match c {
            Err(cause) if stops(cause.kind()) => return Err(InsertError::Plan(cause)),
            c => c.unwrap_or(false),
        };
        read.insert(e, c);
        Ok(c)
    };
    let mut faces = Vec::with_capacity(made.len());
    let mut push = |edge, adds, f, on: Option<Extent3d>| {
        let face = out.face(f).and_then(scx_brep::Face::bounding_box);
        let bounds = face.zip(on).and_then(|(f, on)| {
            let mut both = Hull3d::EMPTY;
            both.add_extent(f);
            both.add_extent(on);
            both.finish()
        });
        faces.push(NewFace { edge, adds, bounds });
    };
    // a face's box reads its border
    let border = |f: FaceId, m: &mut Meter, cx: &mut Cx<'_>| match out.face(f) {
        Some(f) => border_paid(f, m, cx).map(|_| ()),
        None => Ok(()),
    };
    for f in made {
        border(f.face, m, cx)?;
        let on = filled
            .edge(f.edge)
            .filter(|e| straight_across(filled, e.id()))
            .and_then(scx_brep::Edge::bounding_box);
        push(Some(f.edge), !convex(f.edge, m, cx)?, f.face, on);
    }
    for c in corners {
        let (mut adds, mut on) = (true, None);
        if let Some(v) = filled.vertex(c.vertex()) {
            (adds, on) = (false, v.bounding_box());
            for e in v.edges() {
                m.pay(1, cx)?;
                adds |= !convex(e.id(), m, cx)?;
                on = on.filter(|_| straight_across(filled, e.id()));
            }
        }
        for &f in &c.faces {
            border(f, m, cx)?;
            push(None, adds, f, on);
        }
    }
    Ok(faces)
}

/// Whether no blend but the one over an opening adds material near its cut `tool`, by the boxes of the
/// new `faces`: none near it adds any, or all of them run on one straight edge of `body`. That edge is
/// the opening's own, as its own blend is always near.
fn alone(body: &Brep, faces: &[NewFace], tool: &Brep) -> bool {
    let Some(reach) = tool.bounding_box() else {
        return false;
    };
    let near = |f: &&NewFace| !f.bounds.is_some_and(|b| b.are_disjoint(&reach, 0.0));
    if !faces.iter().filter(near).any(|f| f.adds) {
        return true;
    }
    let mut edges = faces.iter().filter(near).map(|f| f.edge);
    let Some(Some(on)) = edges.next() else {
        return false;
    };
    let straight = body.edge(on).is_some_and(|e| {
        matches!(
            e.shape(),
            scx_brep::EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    });
    straight && edges.all(|e| e == Some(on))
}

/// Whether the unit vector `d` lies along one of the world axes (transverse components within
/// [`SQUARE`]).
fn axis_aligned(d: Vec3) -> bool {
    d.x.abs() + d.y.abs() + d.z.abs() <= 1.0 + SQUARE
}

/// `body` moved into `frame`'s coordinates (`frame.origin()` at the origin, `frame.z()` along
/// `+z`), so world-axis tight boxes measure exact extent along `frame.z()`, and where its faces went.
/// The move goes over all of the body, which is paid for first.
///
/// # Errors
///
/// A spent budget or a stop.
fn in_frame(
    body: &Brep,
    frame: &Frame,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, KeptIndex<FaceId>)> {
    let Some(inv) = frame.to_affine().inverse() else {
        return Ok(None);
    };
    m.pay(
        (body.face_slots() + body.edge_slots() + body.vertex_slots()) as u64,
        cx,
    )?;
    let mut draft = body.edit();
    if draft.transform(&inv, cx.doc).is_err() {
        return Ok(None);
    }
    let Ok((moved, changes)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    let faces = changes.faces.kept_index(|n| m.pay(n as u64, cx))?;
    Ok(Some((moved, faces)))
}

/// The least and greatest levels of face `f` along `frame.z()` from `frame.origin()`, metered on
/// `m`. When `moved` is `Some((local, went))`, `local` is `body` in `frame`'s coordinates so
/// the `z` range is rotation-invariant; when `None`, `frame.z()` is world-axis-aligned.
fn face_z_levels(
    body: &Brep,
    moved: Option<&(Brep, KeptIndex<FaceId>)>,
    f: FaceId,
    frame: &Frame,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<[f64; 2]> {
    if let Some((local, went)) = moved {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for fl in went.of(f) {
            m.pay(1, cx)?;
            let Some(ext) = m.tight_box(local, fl, cx)? else {
                return Ok(None);
            };
            lo = lo.min(ext.min().z);
            hi = hi.max(ext.max().z);
        }
        return Ok((lo.is_finite() && hi.is_finite()).then_some([lo, hi]));
    }
    let Some(ext) = m.tight_box(body, f, cx)? else {
        return Ok(None);
    };
    let (o, d) = (frame.origin(), Vec3::from(frame.z()));
    let (lo, hi) = (ext.min(), ext.max());
    let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..8 {
        let c = Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        );
        let h = (c - o).dot(d);
        a = a.min(h);
        b = b.max(h);
    }
    Ok(Some([a, b]))
}

/// The blend faces on `out` that tell [`clip_to_blend`] whether another blend may add material
/// past where the opening's own blend ends: faces of other picked edges on an exit face of the
/// opening (which the cut must still take, e.g. a ceiling's blend reaching down over a window),
/// and whether any other blend elsewhere on the part may add material.
#[derive(Default)]
struct CutBlends {
    /// Blend faces on `out` that may add material, of the edges this opening parts and of other
    /// picked edges on an exit face of it, with the corners those end at.
    extra_own: BTreeSet<FaceId>,
    /// Whether any blend elsewhere on the part (not on this opening's split edges or exit faces)
    /// may add material.
    has_other: bool,
}

/// What every opening's look at the blends reads, read once for all of them ([`cut_blends_for`]).
struct BlendsRead {
    /// The edges whose blend may add material.
    adding: BTreeSet<EdgeId>,
    /// Where the part's faces are on the filled part.
    on_filled: KeptIndex<FaceId>,
    /// Where the blend's faces went in the cuts made so far.
    cuts: Option<KeptIndex<FaceId>>,
}

impl BlendsRead {
    /// Reads them. The edges at each vertex of the part and of the filled part are found here, and paid
    /// for the same whether or not an earlier read has found them.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn of(
        (body, filled): (&Brep, &Brep),
        (before, cuts): (&Changes, Option<&Changes>),
        faces: &[NewFace],
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Self, InsertError> {
        body.read_stars_by(|n| m.pay(n as u64, cx))?;
        filled.read_stars_by(|n| m.pay(n as u64, cx))?;
        let mut adding = BTreeSet::new();
        for face in faces {
            m.pay(1, cx)?;
            adding.extend(face.edge.filter(|_| face.adds));
        }
        let on_filled = before.faces.kept_index(|n| m.pay(n as u64, cx))?;
        let cuts = match cuts {
            Some(c) => Some(c.faces.kept_index(|n| m.pay(n as u64, cx))?),
            None => None,
        };
        Ok(Self {
            adding,
            on_filled,
            cuts,
        })
    }

    /// Adds the faces that `f` of the blend is now to `to`, each paid for first.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn add_now(
        &self,
        f: FaceId,
        to: &mut BTreeSet<FaceId>,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<(), InsertError> {
        m.pay(1, cx)?;
        let Some(cuts) = &self.cuts else {
            to.insert(f);
            return Ok(());
        };
        for now in cuts.of(f) {
            m.pay(1, cx)?;
            to.insert(now);
        }
        Ok(())
    }
}

/// Pays for one edge or fin of a walk round a vertex or an edge, before it is read.
///
/// # Errors
///
/// A spent budget or a stop.
fn read_one(m: &mut Meter, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    m.pay(1, cx)?;
    #[cfg(test)]
    if tests::fails_here(cx.stop, "read") {
        cx.stop.set();
    }
    Ok(())
}

/// Whether edge `e` of `body` borders on one of the faces `on`. Each fin is paid for before it is read.
///
/// # Errors
///
/// A spent budget or a stop.
fn edge_on(
    body: &Brep,
    e: EdgeId,
    on: &BTreeSet<FaceId>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
        read_one(m, cx)?;
        if on.contains(&fin.face) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether an edge of `body` ends at a vertex of one of the faces `walls`. `read` keeps the answer at
/// each vertex, so that the edges round one are gone over once, however many asked edges end there.
///
/// # Errors
///
/// A spent budget or a stop.
fn ends_on(
    body: &Brep,
    e: EdgeId,
    walls: &BTreeSet<FaceId>,
    read: &mut BTreeMap<VertexId, bool>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
        let met = if let Some(&met) = read.get(&v) {
            met
        } else {
            let mut met = false;
            for spoke in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                read_one(m, cx)?;
                met = edge_on(body, spoke.id(), walls, m, cx)?;
                if met {
                    break;
                }
            }
            read.insert(v, met);
            met
        };
        if met {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Classifies the blend faces (`made`, `corners`) relative to the opening `plan`:
/// the opening's own split edges (covered by `plan.cut_levels`), other edges on `plan.exits` that
/// may add material (`extra_own`), and whether any blend elsewhere on the part may add material
/// (`has_other`). Strictly convex blends only remove material and are excluded. Each entry of a list,
/// and each edge and fin round a vertex, is paid for before it is read.
///
/// # Errors
///
/// A spent budget or a stop.
fn cut_blends_for(
    (body, filled): (&Brep, &Brep),
    blends: &BlendsRead,
    picks: [&[(EdgeId, EdgeId)]; 2],
    (made, corners): (&[MadeFace], &[MadeCorner]),
    plan: &PastOpening,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<CutBlends, InsertError> {
    let mut out = CutBlends::default();
    if plan.cut_levels.iter().all(Option::is_none) {
        return Ok(out);
    }
    m.pay(plan.walls.len() as u64, cx)?;
    let walls: BTreeSet<FaceId> = plan.walls.iter().copied().collect();
    let mut at_wall: BTreeMap<VertexId, bool> = BTreeMap::new();
    let mut split_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for &(fe, pick) in picks.into_iter().flatten() {
        m.pay(1, cx)?;
        if !split_edges.contains(&fe) && ends_on(body, pick, &walls, &mut at_wall, m, cx)? {
            split_edges.insert(fe);
        }
    }
    let mut exits: BTreeSet<FaceId> = BTreeSet::new();
    for &f in &plan.exits {
        m.pay(1, cx)?;
        for now in blends.on_filled.of(f) {
            m.pay(1, cx)?;
            exits.insert(now);
        }
    }
    for mf in made {
        m.pay(1, cx)?;
        if !blends.adding.contains(&mf.edge) {
            continue;
        }
        // The blend of another edge the same opening parts (a wall's second foot) must be cut too.
        if split_edges.contains(&mf.edge) || edge_on(filled, mf.edge, &exits, m, cx)? {
            blends.add_now(mf.face, &mut out.extra_own, m, cx)?;
        } else {
            out.has_other = true;
        }
    }
    for c in corners {
        m.pay(1, cx)?;
        let Some(v) = filled.vertex(c.vertex()) else {
            continue;
        };
        let (mut has_other, mut has_extra) = (false, false);
        for e in v.edges() {
            if has_other && has_extra {
                break;
            }
            read_one(m, cx)?;
            let id = e.id();
            if !blends.adding.contains(&id) || split_edges.contains(&id) {
                continue;
            }
            if edge_on(filled, id, &exits, m, cx)? {
                has_extra = true;
            } else {
                has_other = true;
            }
        }
        out.has_other |= has_other;
        // Where the next wall's blend ends at the corner too, the corner's own faces still stand before
        // the opening as far as they reach. Past them only that wall's blend is left.
        if has_extra {
            for &f in &c.faces {
                blends.add_now(f, &mut out.extra_own, m, cx)?;
            }
        }
    }
    Ok(out)
}

/// Whether face `f` of `body` bounds any region in `lumps`.
fn in_lumps(body: &Brep, f: FaceId, lumps: &BTreeSet<RegionId>) -> bool {
    body.face(f).is_some_and(|face| {
        [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back]
            .into_iter()
            .any(|s| lumps.contains(&face.shell(s).region().id()))
    })
}

/// Clips `tool` along the opening's run at any open end where another blend elsewhere on the part
/// may add material (`blends.has_other`) and `own_lumps` of `taken` (`out ∩ tool`) extends past
/// where the blends over the opening end: `plan.cut_levels`, extended by any other blend on an
/// exit face or on an edge the opening parts (`blends.extra_own`) present in `own_lumps`, and by the
/// opening's own `fills`, which end on the faces it comes out through. Measuring `own_lumps` directly handles
/// the case where `tool` is wholly submerged inside another blend and meets none of its faces.
/// Where an `extra_own` face or a fill is not read, `in_frame` does not finish, or `own_lumps` does not
/// extend past that end, the end stays as long as today.
///
/// # Errors
///
/// A spent budget, a stop, or (on a hard route) a tight-box defect.
fn clip_to_blend(
    taken: &Done<NoItems>,
    (own_lumps, fills): (&[RegionId], &[Brep]),
    plan: &PastOpening,
    blends: &CutBlends,
    tool: &mut Brep,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<()> {
    if !blends.has_other || plan.cut_levels.iter().all(Option::is_none) {
        return Ok(Some(()));
    }
    m.pay((own_lumps.len() + taken.body.face_slots()) as u64, cx)?;
    let own_lumps: BTreeSet<RegionId> = own_lumps.iter().copied().collect();
    let lump_faces: BTreeSet<FaceId> = taken
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| in_lumps(&taken.body, f, &own_lumps))
        .collect();
    if lump_faces.is_empty() {
        return Ok(Some(()));
    }
    let mut extra_in_lump: BTreeSet<FaceId> = BTreeSet::new();
    if !blends.extra_own.is_empty() {
        let went = taken.changes.faces.kept_index(|n| m.pay(n as u64, cx))?;
        for &f in &blends.extra_own {
            m.pay(1, cx)?;
            for now in went.of(f) {
                m.pay(1, cx)?;
                if lump_faces.contains(&now) {
                    extra_in_lump.insert(now);
                }
            }
        }
    }
    let o = plan.frame.origin();
    let (fx, fy, run) = (
        Vec3::from(plan.frame.x()),
        Vec3::from(plan.frame.y()),
        Vec3::from(plan.frame.z()),
    );
    let moved = if axis_aligned(run) {
        None
    } else {
        let Some(moved) = in_frame(&taken.body, &plan.frame, m, cx)? else {
            return Ok(Some(()));
        };
        Some(moved)
    };
    // how far the opening's own fills reach along the run
    let mut filled = [f64::INFINITY, f64::NEG_INFINITY];
    for fill in fills {
        m.pay(fill.face_slots() as u64, cx)?;
        let moved = if axis_aligned(run) {
            None
        } else {
            let Some(moved) = in_frame(fill, &plan.frame, m, cx)? else {
                return Ok(Some(()));
            };
            Some(moved)
        };
        for f in fill.faces() {
            let levels = face_z_levels(fill, moved.as_ref(), f.id(), &plan.frame, m, cx)?;
            let Some([lo, hi]) = levels else {
                return Ok(Some(()));
            };
            filled = [filled[0].min(lo), filled[1].max(hi)];
        }
    }
    let mut z_of: BTreeMap<FaceId, Option<[f64; 2]>> = BTreeMap::new();
    let mut levels_of = |ft: FaceId, m: &mut Meter, cx: &mut Cx<'_>| -> Step<[f64; 2]> {
        m.pay(1, cx)?;
        if let Some(&cached) = z_of.get(&ft) {
            return Ok(cached);
        }
        let got = face_z_levels(&taken.body, moved.as_ref(), ft, &plan.frame, m, cx)?;
        z_of.insert(ft, got);
        Ok(got)
    };
    for (((&cut_at, &level), way), fill_at) in plan
        .cut_levels
        .iter()
        .zip(&plan.levels)
        .zip([-1.0_f64, 1.0_f64])
        .zip(filled)
    {
        let Some(cut_at) = cut_at else { continue };
        let d = run * way;
        let mut limit = cut_at * way;
        let mut unread = false;
        for &ft in &extra_in_lump {
            let Some([lo, hi]) = levels_of(ft, m, cx)? else {
                unread = true;
                break;
            };
            let far = if way > 0.0 { hi } else { -lo };
            limit = limit.max(far);
        }
        limit = limit.max(fill_at * way);
        // The boxes above reach past their faces by the part's resolution: no reason to cut further.
        if limit <= cut_at * way + 2.0 * taken.body.resolution().zone().mm() {
            limit = cut_at * way;
        }
        if unread || limit >= level * way - plan.tolerance {
            continue;
        }
        // `tool` excludes the part itself, so any material of `own_lumps` past `limit` belongs to
        // another blend (even where `tool` is wholly submerged inside it and meets none of its faces)
        let mut past = false;
        for &ft in &lump_faces {
            let Some([lo, hi]) = levels_of(ft, m, cx)? else {
                continue;
            };
            let far = if way > 0.0 { hi } else { -lo };
            if far > limit + plan.tolerance {
                past = true;
                break;
            }
        }
        if !past {
            continue;
        }
        let Some(ext) = tool.bounding_box() else {
            return Ok(None);
        };
        let diag = ext.min().distance(ext.max());
        let mid = ext.min() + (ext.max() - ext.min()) * 0.5;
        let on_plane = o + d * limit;
        let at = mid - d * (mid - on_plane).dot(d);
        let (x, y) = if way > 0.0 { (fx, fy) } else { (fy, fx) };
        let half = diag + 1.0;
        let cap = Support::Behind {
            origin: at,
            x,
            y,
            half,
            from: -2.0 * half,
            to: 0.0,
        };
        let Some(clipped) = within(tool, &cap, m, cx)? else {
            return Ok(None);
        };
        if clipped.lumps().next().is_none() {
            return Ok(None);
        }
        *tool = clipped;
    }
    Ok(Some(()))
}

/// The cuts of the opening `plans[i]`, whose column less the part is `tool`, short of the blends of `out`
/// that are not over it. A column goes on well past its opening, so it may reach the blend across a
/// channel, or on the far side of a round foot. What `tool` would take there hangs together with none
/// of the opening's fills, `all_fills[i]`, and is left out of it. Where another blend joins the
/// opening's own into one solid past where the blends over the opening end, `tool` is shortened to
/// that end ([`clip_to_blend`]). Where the column reaches another opening of the call, the piece there
/// is that one's to cut, and only what of this one's fills lies in it is cut for this one. Two plans
/// are of one opening where they share a wall.
///
/// No cut at all where nothing of the filling is left, a convex edge's blend having taken it. `None`
/// where a step gives nothing, or it is not told whose a piece is: the refusal stands.
///
/// perf: PF12216: for each piece of what the cut would take, all of that body's faces, borders, edges and
/// vertices.
///
/// perf: PF8894: one Boolean per opening, asked only where another blend may add material near the cut
/// ([`alone`]); where the cut would take one, one more per fill and piece, and one to leave each such
/// piece out, plus one to shorten `tool` where another blend joins our own lump past it.
///
/// # Errors
///
/// A spent budget or a stop.
fn short_of_others(
    out: &Brep,
    mut tool: Brep,
    all_fills: &[Vec<Brep>],
    (plans, i): (&[PastOpening], usize),
    blends: &CutBlends,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Vec<Brep>> {
    let (Some(plan), Some(fills)) = (plans.get(i), all_fills.get(i)) else {
        return Ok(None);
    };
    let Some(taken) = m.op(out, &tool, BooleanOp::Intersect, cx)? else {
        return Ok(None);
    };
    let pieces: Vec<RegionId> = taken.body.lumps().collect();
    if pieces.len() == 1 && inside(&taken.body, plan.beyond, m, cx)? == Some(true) {
        if clip_to_blend(&taken, (&pieces, fills), plan, blends, &mut tool, m, cx)?.is_none() {
            return Ok(None);
        }
        return Ok(Some(vec![tool]));
    }
    // taking one piece out goes over all of the body: each time that is paid first, and the stop looked at
    let mut whole = 0;
    for f in taken.body.faces() {
        whole += border_paid(f, m, cx)?;
    }
    whole += (taken.body.edges().len() + taken.body.vertices().len()) as u64;
    let (mut cuts, mut others, mut own_lumps) = (Vec::new(), Vec::new(), Vec::new());
    for r in pieces {
        m.pay(whole, cx)?;
        let Ok((piece, _)) = taken.body.part(&[r], cx.doc) else {
            return Ok(None);
        };
        let held = inside(&piece, plan.beyond, m, cx)?;
        if held == Some(true) {
            own_lumps.push(r);
            continue;
        }
        let mut filled = Vec::new();
        for fill in fills {
            let Some(met) = m.op(&piece, fill, BooleanOp::Intersect, cx)? else {
                return Ok(None);
            };
            if met.body.lumps().next().is_some() {
                filled.push(met.body);
            }
        }
        let mut own = !filled.is_empty();
        if own {
            for (j, (p, theirs)) in plans.iter().zip(all_fills).enumerate() {
                if j == i || !own {
                    continue;
                }
                // not told whose it is: the refusal stands, also where a shared wall leaves out what follows
                let Some(theirs_too) = inside(&piece, p.beyond, m, cx)? else {
                    return Ok(None);
                };
                own = !theirs_too;
                if p.walls.iter().any(|w| plan.walls.contains(w)) {
                    continue;
                }
                for fill in theirs {
                    if !own {
                        break;
                    }
                    let Some(met) = m.op(&piece, fill, BooleanOp::Intersect, cx)? else {
                        return Ok(None);
                    };
                    own = met.body.lumps().next().is_none();
                }
            }
        }
        if own {
            own_lumps.push(r);
        } else if held.is_none() {
            return Ok(None);
        } else {
            cuts.append(&mut filled);
            others.push(piece);
        }
    }
    if own_lumps.is_empty() {
        return Ok(Some(cuts));
    }
    if clip_to_blend(&taken, (&own_lumps, fills), plan, blends, &mut tool, m, cx)?.is_none() {
        return Ok(None);
    }
    for piece in &others {
        if let (Some(a), Some(b)) = (tool.bounding_box(), piece.bounding_box())
            && a.are_disjoint(&b, 0.0)
        {
            continue;
        }
        let Some(less) = m.op(&tool, piece, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        tool = less.body;
    }
    cuts.push(tool);
    Ok(Some(cuts))
}

/// Whether `p` lies inside `body`; `None` where that is not told.
///
/// # Errors
///
/// A spent budget or a stop.
fn inside(body: &Brep, p: Point3, m: &mut Meter, cx: &mut Cx<'_>) -> Step<bool> {
    let at = m.class(body, p, cx)?;
    Ok(at.map(|c| matches!(c, PointClass::In(r) if r != RegionId::OUTSIDE)))
}

/// Places of an edge to both sides of its middle, the nearest first, asked where the middle only touches:
/// a short piece of a line leaves an arc by more than the resolution near its ends alone.
const BESIDE_MIDDLE: [[f64; 2]; 3] = [[0.4375, 0.5625], [0.25, 0.75], [0.0625, 0.9375]];

/// Whether the edge `e` of `body`, whose middle lies on one of the edges `at` of `filled` in its direction,
/// goes on along them: a pocket's straight rim that only touches a round foot is no piece of it. It is not
/// where it is farther than `tol` from them all to both sides of the middle; to one side alone it may have
/// come to their end. `None` where that is not read.
///
/// # Errors
///
/// A spent budget or a stop.
fn stays_on(
    body: &Brep,
    e: EdgeId,
    (filled, at): (&Brep, &[EdgeId]),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
        body.edge(e).map(scx_brep::Edge::shape)
    else {
        return Ok(None);
    };
    for pair in BESIDE_MIDDLE {
        let mut off = true;
        for part in pair {
            let p = curve.point(interval.evaluate(part));
            match closest_to_point(filled, &[], at, p, budget, cx.stop) {
                Ok(Some(n)) => off &= n.distance.mm() > tol,
                Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
                Ok(None) | Err(_) => return Ok(None),
            }
        }
        if off {
            return Ok(Some(false));
        }
    }
    Ok(Some(true))
}

/// What [`built`] builds from.
struct Made<'a> {
    /// The picked edges.
    picked: &'a [EdgeId],
    /// The plans.
    plans: &'a [PastOpening],
    /// Their columns.
    columns: Vec<Column>,
    /// The notches that end picks short on the filled part ([`lone_piece`], row PF7443).
    notches: &'a [lone_piece::Notch],
    /// The part's tolerance for finding the picks again where no plan names one.
    near: f64,
    /// Whether the route is the pin's retry after the blend's refusal: each made face owes
    /// [`Owed::PinRetry`].
    retry: bool,
    /// Whether the route was chosen before any blend ([`parted_picks`]).
    parted: bool,
    /// Whether the blend on the filled part must keep off the columns' own sides and top (row
    /// `PF7084`, [`on_columns`]): where it meets one, the route gives nothing.
    clear: bool,
    /// The owed mark taken before the route.
    mark: scx_brep::op::OwedMark,
}

/// How many blends on a filled part may be asked one within another. Two were the most seen, in rows of up
/// to nine slots and bores, at about 195 KB of stack each in an optimised build; a thread has 2 MB.
const MOST_NESTED: u8 = 6;

/// Whether the step past every one of the `plans`' ends is still outside `filled`: one on its boundary, or
/// not read, counts as filled.
///
/// # Errors
///
/// A spent budget or a stop, and a step's defect.
fn still_open(
    filled: &Brep,
    plans: &[PastOpening],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    for p in plans {
        if m.class(filled, p.beyond, cx)?.is_none_or(|c| c != OUTSIDE) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The flat faces of `filled` no face of `body` went to by `changes`: the sides and tops the
/// columns gave the fills (a fill's other faces are the walls', curved).
fn on_columns(body: &Brep, filled: &Brep, changes: &Changes) -> Vec<FaceId> {
    let kept: Vec<FaceId> = body
        .faces()
        .flat_map(|f| changes.faces.kept(f.id()))
        .collect();
    filled
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .filter(|f| !kept.contains(f))
        .collect()
}

/// Whether each face of `own` is in `after` whole, no face beside it (over an edge or at a
/// corner) one that `changes` made: then the edit reached none of them.
fn untouched(own: &[FaceId], before: &Brep, after: &Brep, changes: &Changes) -> bool {
    let kept: Vec<FaceId> = before
        .faces()
        .flat_map(|f| changes.faces.kept(f.id()))
        .collect();
    own.iter().all(|&f| {
        let [now] = changes.faces.kept(f)[..] else {
            return false;
        };
        let Some(face) = after.face(now) else {
            return false;
        };
        face.loops().flat_map(scx_brep::Loop::uses).all(|u| {
            let e = u.edge();
            faces_of(after, e.id())
                .into_iter()
                .chain(e.ends().into_iter().flat_map(|v| faces_at(after, v)))
                .all(|g| kept.contains(&g))
        })
    })
}

/// What [`unpicked_on`] finds.
#[derive(Debug, PartialEq, Eq)]
enum Unpicked {
    /// No unpicked edge lies on an edge to be blended.
    None,
    /// This one does.
    Piece {
        /// The edge of the part.
        edge: EdgeId,
        /// The edge of the filled part it lies on.
        on: EdgeId,
    },
    /// Whether one that comes to an edge to be blended lies on it was not read.
    NotRead,
}

/// The picked edge `e` and the pieces of its own curve that only seams part from it
/// ([`seam_continuation`]); one the seam step cannot read is not among them.
fn seam_run(body: &Brep, e: EdgeId) -> Vec<EdgeId> {
    let mut run = vec![e];
    let mut i = 0;
    while let Some(&e) = run.get(i) {
        i += 1;
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            if let Ok(Some(next)) = seam_continuation(body, e, v)
                && !run.contains(&next)
            {
                run.push(next);
            }
        }
    }
    run
}

/// The first edge of `body` in none of the `picks` ([`seam_run`]s) that lies on one of the edges
/// `at` of the part `filled`: its middle within its own `tol` of the edge and its direction the edge's
/// ([`curve_along`]). It is read on the filled edge itself, so it does not matter which wall of
/// the opening the piece ends on. The middle's distance rules an edge out first; one that is
/// close and whose direction is not read, its own or the filled edge's, is
/// [`Unpicked::NotRead`], never passed over. A collapsed edge (a pole) has no curve and is no
/// piece of one that is blended. No other edge read to lie elsewhere clears one that is not read
/// (row PF8693).
///
/// # Errors
///
/// A spent budget or a stop, and on the round over an opening ([`Meter::hard_wall`]) a defect of
/// the middle's distance.
fn unpicked_on(
    body: &Brep,
    picks: &[Vec<EdgeId>],
    (filled, at): (&Brep, &[EdgeId]),
    tol: &dyn Fn(EdgeId) -> f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Unpicked, InsertError> {
    let before = m.budget.uncounted();
    let over = m.hard_wall();
    let found = lying_on(body, picks, (filled, at), (tol, over), &mut m.budget, cx);
    cx.scratch
        .note_charged(m.budget.uncounted().saturating_sub(before));
    found
}

/// [`unpicked_on`] on `budget`; `over` the wall of the round over an opening, which a read's
/// defect is the answer of.
fn lying_on(
    body: &Brep,
    picks: &[Vec<EdgeId>],
    (filled, at): (&Brep, &[EdgeId]),
    (tol, over): (&dyn Fn(EdgeId) -> f64, Option<FaceId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Unpicked, InsertError> {
    let mut found = Unpicked::None;
    for e in body.edges().map(scx_brep::Edge::id) {
        if picks.iter().any(|run| run.contains(&e)) {
            continue;
        }
        let Some(mid) = edge_middle(body, e) else {
            continue;
        };
        let tol = tol(e);
        for &f in at {
            let near = closest_to_point(filled, &[], &[f], mid, budget, cx.stop);
            #[cfg(test)]
            let near = tests::unread_near((filled, f, tol), cx.stop, near);
            match near {
                Ok(Some(n)) if n.distance.mm() > tol => continue,
                Ok(Some(_)) => {}
                Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
                Err(x)
                    if let (Some(wall), scx_num::error::ErrorKind::Defect) = (over, x.kind()) =>
                {
                    return Err(InsertError::OverOpening {
                        wall,
                        cause: Box::new(crate::insert::OverOpeningWhy::Bodyq(x)),
                    });
                }
                Ok(None) | Err(_) => {
                    found = Unpicked::NotRead;
                    continue;
                }
            }
            let on = match (
                edge_middle_along(body, e),
                filled.edge(f).map(scx_brep::Edge::shape),
            ) {
                // within `tol` by the distance above: the foot found here may round past it
                (Some(middle), Some(scx_brep::EdgeShape::Curve { curve, interval })) => {
                    curve_along(curve, interval, middle, 2.0 * tol, budget, cx.stop)?
                }
                _ => None,
            };
            #[cfg(test)]
            let on = tests::unread_along(cx.stop, on);
            let on = match on {
                Some(true) => stays_on(body, e, (filled, at), tol, budget, cx)?,
                other => other,
            };
            match on {
                Some(true) => return Ok(Unpicked::Piece { edge: e, on: f }),
                Some(false) => {}
                None => found = Unpicked::NotRead,
            }
        }
    }
    Ok(found)
}

/// The pick and the opening's wall that lead to the `unpicked` piece: of the `picks` found on the
/// filled edge it lies on and the walls of `plans`, a pick that ends on a wall the piece ends on
/// too, or on another face of that wall's surface (a sliver between two bites has its own); else the one pick and wall there are, the piece ending on another wall of that
/// opening. `None` where neither tells.
fn led_to(
    body: &Brep,
    picks: &[&Vec<EdgeId>],
    plans: &[PastOpening],
    unpicked: EdgeId,
) -> Option<(EdgeId, FaceId)> {
    let ends_on = |e: EdgeId, wall: FaceId| {
        body.edge(e).is_some_and(|x| {
            x.ends()
                .into_iter()
                .flat_map(|v| faces_at(body, v))
                .any(|f| one_surface(body, f, wall))
        })
    };
    let mut pairs = Vec::new();
    for run in picks {
        for p in plans {
            // the walls of one plan are one surface: one opening's, and one pair
            let wall = p
                .walls
                .iter()
                .find(|&&w| run.iter().any(|&e| ends_on(e, w)));
            if let (Some(&pick), Some(&wall)) = (run.first(), wall) {
                pairs.push((pick, wall));
            }
        }
    }
    let shared = pairs.iter().find(|(_, wall)| ends_on(unpicked, *wall));
    match (shared, pairs.as_slice()) {
        (Some(&pair), _) | (None, &[pair]) => Some(pair),
        _ => None,
    }
}

/// What the blend on the filled part `warned` of its edges at a face's far edge (row `PF7858`: the
/// distance that stops there, or the edge rolled past), said of each pick `found_by` on such an
/// edge, the far edge named by the piece of it `body` has. One the fill made is not named.
fn said_of_picks(
    body: &Brep,
    warned: &[Warning],
    found_by: &[(EdgeId, EdgeId)],
    before: &Changes,
) -> Vec<Warning> {
    let own = |on: EdgeId| {
        body.edges()
            .map(scx_brep::Edge::id)
            .find(|&e| before.edges.kept(e).contains(&on))
    };
    let mut said = Vec::new();
    for w in warned {
        let (Entity::Edge(on), WarningKind::PickNotHonoured { why }) = (w.entity, w.kind) else {
            continue;
        };
        let why = match why {
            NotHonoured::DistanceStopsAtEdge { edge } => {
                own(edge).map(|edge| NotHonoured::DistanceStopsAtEdge { edge })
            }
            NotHonoured::EdgeRolledPast => Some(why),
            _ => None,
        };
        let Some(why) = why else {
            continue;
        };
        said.extend(
            found_by
                .iter()
                .filter(|(e, _)| *e == on)
                .map(|&(_, pick)| Warning {
                    entity: Entity::Edge(pick),
                    kind: WarningKind::PickNotHonoured { why },
                }),
        );
    }
    said
}

/// The blends `asks` built on the part filled within the columns, the openings cut again. Each
/// ask keeps its own size and section there; more than one, and options by edge or vertex, only
/// where the route is `parted`.
#[allow(clippy::too_many_lines)]
fn built(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    made_from: Made<'_>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Made {
        picked,
        plans,
        columns: cols,
        notches,
        near,
        retry,
        parted,
        clear,
        mark,
    } = made_from;
    let mut mids = Vec::with_capacity(picked.len());
    for &e in picked {
        let Some(mid) = edge_middle_along(body, e) else {
            return Ok(None);
        };
        mids.push((e, mid));
    }
    // the part filled within each column with its round's faces' material, and the column
    // less the part (what the opening took), cut away again at the end
    let mut filled = body.clone();
    let mut changes: Option<Changes> = None;
    let mut columns = Vec::with_capacity(cols.len());
    let mut tools = Vec::with_capacity(cols.len());
    let mut all_fills = Vec::with_capacity(cols.len());
    for c in cols {
        for fill in &c.fills {
            let Some(joined) = m.op(&filled, fill, BooleanOp::Union, cx)? else {
                return Ok(None);
            };
            changes = Some(then(changes, joined.changes, &joined.body));
            filled = joined.body;
        }
        columns.push(c.col);
        tools.push(c.tool);
        all_fills.push(c.fills);
    }
    // the filled part is asked the same blend: with every fill empty and no notch to cut it is the part
    // itself, and the blend would ask itself the same again without an end (scx issue 4736)
    let filled_any = all_fills.iter().flatten().any(|f| f.faces().len() > 0);
    if notches.is_empty() && !filled_any {
        return Ok(None);
    }
    // a fill of the pin's retry may lie within the part: a screen, no proof that material was added
    if retry && still_open(&filled, plans, m, cx)? {
        return Ok(None);
    }
    // the fill's splits of the part's faces within the columns taken out (the round past an
    // opening cut through the part, row PF6211): the faces either side of each such edge lie
    // on one surface, as the part's were before the opening was cut, and the round on it is
    // one face along the rim where it runs on (the pin's Booleans merge them in their
    // post-process)
    if !retry {
        let Some((merged, merge_changes)) = splits_merged(filled, &columns, m, cx)? else {
            return Ok(None);
        };
        changes = Some(then(changes, merge_changes, &merged));
        filled = merged;
    }
    // where the picked edges were cut before this route, a chamfer's where it starts to narrow
    // (row PF8082): made whole again, so that the blend cuts them where it narrows on the filled
    // part, one place an end
    let cut_at: Vec<Point3> = plain_joints(body, picked);
    let zone = cx.doc.resolution().zone().mm();
    // the part's curves the fill cut at the columns' sides, joined again
    let mut on_column = Vec::new();
    let vertices: Vec<(VertexId, Point3)> =
        filled.vertices().map(|v| (v.id(), v.point())).collect();
    for (v, q) in vertices {
        if cut_at.iter().any(|p| (*p - q).length() <= zone) {
            on_column.push(v);
            continue;
        }
        for col in &columns {
            if m.class(col, q, cx)?.is_some_and(|c| c != OUTSIDE) {
                on_column.push(v);
                break;
            }
        }
    }
    let Some((joined, join_changes)) = join_run_on(filled, &on_column, cx) else {
        return Ok(None);
    };
    let mut filled = joined;
    let mut before = then(changes, join_changes, &filled);
    let tolerance = plans.iter().map(|p| p.tolerance).fold(near, f64::max);
    // how near is near about one edge: by the openings it ends at, not by a far wider one that
    // another pick of the call ends at; where it ends at none, by the least of them
    let openings: Vec<(&[FaceId], f64)> = plans
        .iter()
        .map(|p| (&p.walls[..], p.tolerance))
        .chain(
            notches
                .iter()
                .map(|n| (core::slice::from_ref(&n.wall), n.near)),
        )
        .collect();
    let least = openings.iter().map(|x| x.1).reduce(f64::min);
    let near_by = |e: EdgeId| -> f64 {
        let Some(least) = least.filter(|l| *l < tolerance) else {
            return tolerance;
        };
        // perf: PF7443: an edge's ends read again, only where the openings are not of one size
        let at: Vec<FaceId> = seam_run(body, e)
            .into_iter()
            .filter_map(|e| body.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .flat_map(|v| faces_at(body, v))
            .collect();
        let beside = openings
            .iter()
            .filter(|(w, _)| w.iter().any(|w| at.contains(w)));
        beside.map(|x| x.1).reduce(f64::max).unwrap_or(least)
    };
    // the columns' own sides and tops, before a notch adds its own
    let mut keep_off = if clear {
        on_columns(body, &filled, &before)
    } else {
        Vec::new()
    };
    // (row PF7443) the notches that end a pick short of the piece past its opening; what each
    // takes is put back once the blend is made
    // perf: PF7443: two Booleans per notch here and one after the blend, on this route only
    let mut taken = Vec::with_capacity(notches.len());
    let mut notch_solids = Vec::with_capacity(notches.len());
    // whether a fill added or a notch took anything
    let mut altered = filled_any;
    for notch in notches {
        let Some(solid) = notch.solid(m, cx)? else {
            return Ok(None);
        };
        let Some(plug) = m.op(&filled, &solid, BooleanOp::Intersect, cx)? else {
            return Ok(None);
        };
        altered |= plug.body.faces().len() > 0;
        let Some(cut) = m.op(&filled, &solid, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        let old: Vec<FaceId> = filled
            .faces()
            .flat_map(|f| cut.changes.faces.kept(f.id()))
            .collect();
        let new: Vec<FaceId> = cut
            .body
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| !old.contains(f))
            .collect();
        // the picked edge's faces and the wall's rim, and a flat wall itself, as they are now
        let faces = |f: FaceId| {
            let kept = before.faces.kept(f).into_iter();
            kept.flat_map(|f| cut.changes.faces.kept(f))
        };
        let mut sides: Vec<FaceId> = faces_of(body, notch.edge)
            .into_iter()
            .flat_map(faces)
            .collect();
        // the rest of a filled opening, past its filling's end: farther along the wall than the
        // blend goes
        for p in plans {
            sides.extend(p.walls.iter().flat_map(|f| faces(*f)));
            sides.extend(p.rest.iter().flat_map(|f| faces(*f)));
            sides.extend(cut.body.faces().map(scx_brep::Face::id).filter(|f| {
                p.caps.iter().chain(&p.gives).any(|(o, n)| {
                    matches!(Quadric::of(&cut.body, *f), Some(Quadric::Plane { origin, normal })
                        if normal.cross(*n).length() <= FIND
                            && (origin - *o).dot(*n).abs() <= tolerance)
                })
            }));
        }
        let mut flat = new.clone();
        flat.extend(faces(notch.wall));
        let rim: Vec<EdgeId> = body
            .face(notch.wall)
            .into_iter()
            .flat_map(scx_brep::Face::loops)
            .flat_map(scx_brep::Loop::uses)
            .flat_map(|u| before.edges.kept(u.edge().id()))
            .flat_map(|e| cut.changes.edges.kept(e))
            .collect();
        if !notch.stands_free(&flat, (&sides, &rim), &cut.body, m, cx)? {
            return Err(InsertError::BesideOpening {
                edge: notch.edge,
                wall: notch.wall,
                why: lone_piece::BesideWhy::Crowded,
            });
        }
        keep_off = keep_off
            .into_iter()
            .flat_map(|f| cut.changes.faces.kept(f))
            .collect();
        keep_off.extend(notch.others(&new, &cut.body));
        // (the piece is the part's, and named so once it is back)
        let whole = composed(&before, Some(&plug.changes), &plug.body, m, cx)?;
        taken.push((plug.body, put_back::Names::of(&whole, m, cx)?));
        before = then(Some(before), cut.changes, &cut.body);
        filled = cut.body;
        notch_solids.push(solid);
    }
    // empty fills and notches that take nothing: the part itself again, as above
    if !altered {
        return Ok(None);
    }
    // the picked edges on the filled part, and their run-on within the columns
    let mut at: Vec<EdgeId> = Vec::new();
    // each filled edge with the pick found on it
    let mut found_by: Vec<(EdgeId, EdgeId)> = Vec::new();
    let over = m.hard_wall();
    let beside = m.run(cx, |cx| edges_beside(&filled, cx), |_| 0)??;
    for &(pick, at_mid) in &mids {
        let tolerance = near_by(pick);
        let Some(through) = m.run(
            cx,
            |cx| edges_through(&filled, &beside, at_mid, tolerance, over, cx),
            |_| 0,
        )??
        else {
            return Ok(None);
        };
        if through.is_empty() {
            return Ok(None);
        }
        for e in through {
            found_by.push((e, pick));
            if !at.contains(&e) {
                at.push(e);
            }
        }
    }
    // the asks on the filled part, those alike as one, and the edges each runs on along there
    let groups = joined_by_side(joined_asks(asks), &found_by, (&filled, &before), m, cx)?;
    let Some(run_on) = shares::run_on(&filled, &groups, opts, &found_by, &columns, m, cx)? else {
        return Ok(None);
    };
    for (e, _) in &run_on {
        if !at.contains(e) {
            at.push(*e);
        }
    }
    // the pieces of one edge an opening parts are one edge on the filled part: a piece nobody
    // picked is not blended with the picked one, whichever of the opening's walls it ends on
    // (row PF8589)
    // perf: PF8589: a point of each unpicked edge of the part held against the filled edges
    let runs: Vec<Vec<EdgeId>> = picked.iter().map(|&e| seam_run(body, e)).collect();
    match unpicked_on(body, &runs, (&filled, &at), &near_by, m, cx)? {
        Unpicked::None => {}
        // the retry gives nothing, and so does a comparison that is not read
        Unpicked::NotRead => return Ok(None),
        Unpicked::Piece { .. } if retry => return Ok(None),
        Unpicked::Piece { edge: unpicked, on } => {
            let here: Vec<&Vec<EdgeId>> = runs
                .iter()
                .filter(|run| {
                    run.first()
                        .is_some_and(|&pick| found_by.contains(&(on, pick)))
                })
                .collect();
            // where the pick or the wall is not told, the blend's own refusal stands
            let Some((edge, wall)) = led_to(body, &here, plans, unpicked) else {
                return Ok(None);
            };
            return Err(InsertError::RunsIntoUnpicked {
                edge,
                unpicked,
                wall,
            });
        }
    }
    let (asked, opts) = if parted {
        // every ask, and what the options say of an edge or a vertex, on the filled part
        let mut each = Vec::with_capacity(picked.len());
        let mut found = Vec::with_capacity(picked.len());
        for (ask, a) in groups.iter().enumerate() {
            for &edge in &a.edges {
                let reach = a.size.scale().mm();
                each.push(Pick { edge, ask, reach });
                let of = |(e, pick): &(EdgeId, EdgeId)| (*pick == edge).then_some(*e);
                found.push(found_by.iter().chain(&run_on).filter_map(of).collect());
            }
        }
        let opts = &shares::at_own_ends(body, &filled, opts, &found_by, zone);
        let Some(on) = carried(body, &filled, &before, &groups, opts, &each, &found, zone) else {
            return Ok(None);
        };
        on
    } else {
        let Some(one) = groups.first() else {
            return Ok(None);
        };
        let one = BlendAsk {
            edges: at,
            size: one.size.clone(),
            section: one.section,
        };
        (vec![one], opts.clone())
    };
    // two pieces asked roll past a face's far edge as two edges do, or are left once the request's
    // feet are decided on each by itself (row PF7858); here they are one edge, which keeps it, and
    // `blend_step` counts the edges of this ask, and decides their feet, itself
    let whole = BlendOptions {
        edge_overflow: match opts.edge_overflow {
            EdgeOverflow::KeepGrooveRim | EdgeOverflow::FeetDecided => EdgeOverflow::KeepEdges,
            asked => asked,
        },
        ..opts.clone()
    };
    // no measure falls with every blend asked within another (a filling leaves as many picks, and
    // longer ones), so how many may be is set: past that the route gives nothing
    let rounded = m.run(
        cx,
        |cx| {
            cx.nested(MOST_NESTED, |cx| {
                // chosen before any blend, nothing yet judged the undrilled part: a round deeper than
                // its face, say, is that part's own blend, so all of it is asked
                if parted {
                    crate::insert::step_within(&filled, &asked, &whole, cx)
                } else {
                    crate::insert::blend_seams_narrowing(
                        &filled,
                        &asked,
                        &opts,
                        crate::plan::Earlier::default(),
                        cx,
                    )
                }
            })
        },
        |r| match r {
            Some(Ok(b)) => b.done.report.work,
            _ => 0,
        },
    )?;
    let Some(rounded) = rounded else {
        return Ok(None);
    };
    let rounded = match rounded {
        Ok(done) => done,
        // a final error however wrapped, and on PF6211 a defect, is the answer
        Err(e) if m.hard_error(&e) => {
            let picks = found_by.iter().chain(&run_on).copied().collect();
            return Err(e.end_as_asked(body, (&filled, &before), &picks, 0));
        }
        // the notched part's side folds, or its blend was to end flat once more: named on the part's own
        Err(InsertError::BesideOpening {
            why: why @ lone_piece::BesideWhy::Folds,
            ..
        }) if let Some(n) = notches.first() => {
            let (edge, wall) = (n.edge, n.wall);
            return Err(InsertError::BesideOpening { edge, wall, why });
        }
        Err(InsertError::TooLarge { edge, fits, .. }) if parted => {
            // named on the part asked: the filled part's own edges and faces are not the caller's
            let pick = found_by.iter().find(|(e, _)| *e == edge).map(|x| x.1);
            let Some(edge) = pick.or_else(|| picked.first().copied()) else {
                return Ok(None);
            };
            return Err(InsertError::too_large(edge, fits));
        }
        // the same, where the edge and face it runs over are the part's own; one the fill made
        // cannot be named
        Err(InsertError::IntoMaterial { edge, across, face }) if parted => {
            let pick = found_by.iter().find(|(e, _)| *e == edge).map(|x| x.1);
            let across = body
                .edges()
                .map(scx_brep::Edge::id)
                .find(|&e| before.edges.kept(e).contains(&across));
            let face = body
                .faces()
                .map(scx_brep::Face::id)
                .find(|&f| before.faces.kept(f).contains(&face));
            let (Some(edge), Some(across), Some(face)) = (pick, across, face) else {
                return Ok(None);
            };
            return Err(InsertError::IntoMaterial { edge, across, face });
        }
        Err(_) => return Ok(None),
    };
    let Blended {
        done,
        made,
        corners,
        ..
    } = rounded;
    let size = asked
        .iter()
        .map(|a| a.size.scale().mm())
        .fold(0.0, f64::max);
    let faces = new_faces(&filled, &done.body, (&made, &corners), size, m, cx)?;
    // what the blend of the whole edge did at a face's far edge is said of every piece asked
    let said = if parted {
        said_of_picks(body, &done.report.warnings, &found_by, &before)
    } else {
        Vec::new()
    };
    // a blend that ran onto a side or the top of a column was shaped by it, not by the part
    if clear && !untouched(&keep_off, &filled, &done.body, &done.changes) {
        return Ok(None);
    }
    let mut changes = before.clone().then(done.changes, &done.body, |o| o);
    // the openings cut again
    let mut out = done.body;
    let mut cuts: Option<Changes> = None;
    // what the notches took, put back: the part's own faces and edges whole again
    for (plug, names) in &taken {
        let Some(joined) = m.op(&out, plug, BooleanOp::Union, cx)? else {
            return Ok(None);
        };
        let changes = names.mark(joined.changes, m, cx)?;
        cuts = Some(then(cuts, changes, &joined.body));
        out = joined.body;
    }
    if !taken.is_empty() {
        let Some((merged, merge_changes)) = splits_merged(out, &notch_solids, m, cx)? else {
            return Ok(None);
        };
        cuts = Some(then(cuts, merge_changes, &merged));
        let mut on_notch = Vec::new();
        for (v, q) in merged
            .vertices()
            .map(|v| (v.id(), v.point()))
            .collect::<Vec<_>>()
        {
            for solid in &notch_solids {
                if m.class(solid, q, cx)?.is_some_and(|c| c != OUTSIDE) {
                    on_notch.push(v);
                    break;
                }
            }
        }
        let Some((joined, join_changes)) = join_run_on(merged, &on_notch, cx) else {
            return Ok(None);
        };
        cuts = Some(then(cuts, join_changes, &joined));
        out = joined;
    }
    // every cut is judged before the first is made: what one leaves of an opening shared by two plans
    // no longer hangs together with the filling
    let mut own_tools = Vec::with_capacity(tools.len());
    let mut read: Option<BlendsRead> = None;
    for (i, tool) in tools.into_iter().enumerate() {
        // each opening against every new face
        m.pay(faces.len() as u64, cx)?;
        if alone(&filled, &faces, &tool) {
            own_tools.push(tool);
            continue;
        }
        let Some(plan) = plans.get(i) else {
            return Ok(None);
        };
        // what was blended, for whether another blend may be before this opening
        let on = (body, &filled);
        let read = match &mut read {
            Some(read) => read,
            none => none.insert(BlendsRead::of(on, (&before, cuts.as_ref()), &faces, m, cx)?),
        };
        let picks: [&[_]; 2] = [&found_by, &run_on];
        let blends = cut_blends_for(on, read, picks, (&made, &corners), plan, m, cx)?;
        let Some(own) = short_of_others(&out, tool, &all_fills, (plans, i), &blends, m, cx)? else {
            return Ok(None);
        };
        own_tools.extend(own);
    }
    for tool in &own_tools {
        let Some(cut) = m.op(&out, tool, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        cuts = Some(then(cuts, cut.changes, &cut.body));
        out = cut.body;
    }
    // (row PF7443) the wall either side of a column's end within the opening, one face again, and
    // its seam and rims whole
    let caps: Vec<(&[(Point3, Vec3)], &Brep)> = (plans.iter().zip(&columns))
        .filter(|(p, _)| !p.caps.is_empty())
        .map(|(p, column)| (&p.caps[..], column))
        .collect();
    if !caps.is_empty() {
        let so_far = composed(&changes, cuts.as_ref(), &out, m, cx)?;
        if let Some((merged, merge_changes)) =
            caps_merged(&out, &caps, &so_far, &Gone::default(), near, m, cx)?
        {
            cuts = Some(match cuts {
                Some(c) => c.then_by(merge_changes, &merged, |o| o, |n| m.pay(n as u64, cx))?,
                None => merge_changes,
            });
            out = merged;
        }
    }
    // (the pin's T-7369, #34594) where an opening's rim touches the chain, its wall and the
    // round both run tangent to the round's other face there and the curve they meet in turns
    // sharply: the pin's curve-cusp heal, which only ever helps (#34868)
    let heal = m.run(
        cx,
        |cx| cusps_healed(&out, !retry, cx),
        |r| r.as_ref().map_or(0, |h| h.work),
    )??;
    if let Some(healed) = heal.done {
        cuts = Some(then(cuts, healed.changes, &healed.body));
        out = healed.body;
    }
    // (row PF6211) the round's faces either side of an edge, on one surface, one face again:
    // the round ran on over the opening along a rim parted where the fill met the part (or at
    // a seam of the part's), and the cut leaves its pieces side by side (the pin's Booleans
    // merge them in their post-process)
    if !retry {
        let mut now: Vec<FaceId> = Vec::new();
        for f in &made {
            match &cuts {
                Some(c) => now.extend(c.faces.kept(f.face)),
                None => now.push(f.face),
            }
        }
        if let Some((merged, merge_changes)) = made_merged(&out, &now, cx) {
            cuts = Some(then(cuts, merge_changes, &merged));
            out = merged;
        }
    }
    let cuts = cuts.unwrap_or_default();
    // the made faces as they are after the cuts (and the heal), each named by the asked edge it runs on
    // (a run-on edge by its ask's first edge)
    let ask_of = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e)).unwrap_or(0);
    // perf: PF12349: at two or more picks, what lies about their ends, each entry of the changes, and
    // each new face and edge that several of them share against those
    let pieces = own_ends::Pieces::of(body, picked, notches, m, cx)?;
    // the pieces an opening parts are one edge here, found by each of them
    let mut finders: BTreeMap<EdgeId, BTreeSet<EdgeId>> = BTreeMap::new();
    for &(e, pick) in &found_by {
        finders.entry(e).or_default().insert(pick);
    }
    let mut groups_on: BTreeMap<EdgeId, own_ends::Group<'_>> = BTreeMap::new();
    let mut faces = Vec::new();
    for mf in made {
        let on = finders.get(&mf.edge);
        if let Some(on) = on.filter(|on| on.len() > 1)
            && !groups_on.contains_key(&mf.edge)
        {
            groups_on.insert(mf.edge, pieces.group(on, body, m, cx)?);
        }
        let group = groups_on.get(&mf.edge);
        for f in cuts.faces.kept(mf.face) {
            if out.face(f).is_none() {
                continue;
            }
            let beside = match group {
                Some(group) => {
                    let at = own_ends::corners(&out, f, m, cx)?;
                    group.beside(&at, m, cx)?.first().copied()
                }
                None => on.and_then(|on| on.first()).copied(),
            };
            let went = |p: &EdgeId| before.edges.kept(*p).contains(&mf.edge);
            let original = beside
                .or_else(|| picked.iter().copied().find(went))
                .or_else(|| groups.get(mf.ask)?.edges.first().copied());
            if let Some(edge) = original {
                faces.push(MadeFace {
                    wedge: None,
                    face: f,
                    edge,
                    chain: mf.chain,
                    ask: ask_of(edge),
                    blend: mf.blend.clone(),
                });
            }
        }
    }
    if faces.is_empty() {
        return Ok(None);
    }
    changes = changes.then(cuts, &out, |o| o);
    if !taken.is_empty() {
        changes = put_back::named(changes, &out, m, cx)?;
    }
    let mut changes = own(changes, &faces);
    let on: BTreeSet<FaceId> = faces.iter().map(|f| f.face).collect();
    pieces.give_back(&mut changes, &out, body, &on, m, cx)?;
    // the pin's round past an opening, tried after the blend's refusal (PF4577)
    if retry {
        for f in &faces {
            cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(f.face)));
        }
    }
    let mut warnings = settle(&mut out, cx.scratch, mark);
    if !said.is_empty() {
        warnings.extend(said);
        warnings.sort();
        warnings.dedup();
    }
    let mut done = Done::new(
        out,
        changes,
        Report::new(warnings, Vec::new(), Vec::new(), 0),
    );
    // the edges beside the blend, which the fill joined and the cut parted again
    if !unpicked::give_back(&mut done, body, picked, &faces, m, cx)? {
        return Ok(None);
    }
    // the work of the whole route, the judgement before it included: the balance spent
    done.report.work = m.used();
    Ok(Some(Blended::new(done, faces, Vec::new())))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
pub(crate) mod tests {
    use std::sync::Arc;

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{
        Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, ShellRecord,
        UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Line};
    use scx_num::budget::Stop;
    use scx_num::cert::{Basis, Proofs, Recorded};
    use scx_num::error::ErrorKind;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::Sense;
    use scx_num::units::{Accuracy, Resolution};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Plane, pcurve_of};

    use super::*;

    fn recorded(mm: f64) -> Arc<Recorded> {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    }

    /// The pin's unit tests of `next_crossing` (#38102): the circle of radius 1 whose centre lies
    /// 0.998 to the side of the line along x through the origin, where the line enters it, is left
    /// a chord of `2 sqrt(1 - 0.998^2) = 0.126428` on, so a step past that is halved to the
    /// chord's middle, whatever the length of the line's image; the other way the line meets
    /// nothing. A step short of the chord's end stands.
    #[test]
    fn a_step_past_a_nick_ends_half_way_across_it() {
        let chord = 2.0 * (1.0_f64 - 0.998 * 0.998).sqrt();
        let centre = Point2::new(0.5 * chord, -0.998);
        let side = Point2::new(0.5 * chord + 1.0, -0.998);
        let circle = Segment::circle_seamed_at(centre, 1.0, side, Sense::Forward).unwrap();
        let hole = Region::new(vec![circle], vec![], Resolution::DEFAULT).unwrap();
        for unit in [1.0, 0.5] {
            let along = Point2::new(unit, 0.0);
            let got = step_inside(&hole, along, 0.75 / unit, 1e-6).unwrap();
            assert!((got * unit - 0.5 * chord).abs() < 1e-12, "{got}");
            assert_eq!(
                step_inside(&hole, along, 0.1 / unit, 1e-6),
                Some(0.1 / unit)
            );
        }
        let away = Point2::new(-1.0, 0.0);
        assert_eq!(step_inside(&hole, away, 0.75, 1e-6), None);
    }

    /// Row PF7104 (t2's review 1239M): a quarter of a circle of radius 1e-4, `p` on the circle
    /// 0.05 past either end, 5e-6 off it: within a reach of 1e-5. The curve's own foot of `p`
    /// is past the end, where the circle has turned 2.865 degrees, over the 2 a chain runs on
    /// over. The arc runs along its own tangent at its end, not along the one past it; and past
    /// the reach along none.
    #[test]
    fn a_small_arc_runs_as_it_does_at_its_end_not_past_it() {
        const R: f64 = 1e-4;
        const PAST: f64 = 0.05;
        let quarter = Extent1d::new(0.0, core::f64::consts::FRAC_PI_2).unwrap();
        let runs = |c: &Curve, at: (Point3, Vec3), tol: f64| {
            curve_runs_along(c, &quarter, at, tol, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        for sense in [Sense::Forward, Sense::Reversed] {
            let c = scx_curve::Circle::new(Frame::WORLD, Length::from_mm(R), sense).unwrap();
            let c = Curve::Circle(c);
            let unit =
                |t: f64| Vec3::from(c.jet::<1>(t, Approach::Above).d[0].normalized().unwrap());
            for (end, out) in [(quarter.min(), -PAST), (quarter.max(), PAST)] {
                let p = c.point(end + out);
                // the case is what it says: within the reach, the curve's own foot past the end
                let off = p.distance(c.point(end));
                assert!((off - 2.0 * R * fmath::sin(PAST / 2.0)).abs() < 1e-15 && off < 1e-5);
                assert!(!c.invert(p, Some(&quarter)).unwrap().is_inside());
                for way in [1.0, -1.0] {
                    let (own, past) = (unit(end) * way, unit(end + out) * way);
                    assert!(runs(&c, (p, own), 1e-5), "{sense:?} {end} {way}: missed");
                    assert!(!runs(&c, (p, past), 1e-5), "{sense:?} {end} {way}: taken");
                    assert!(
                        !runs(&c, (p, own), 0.9 * off),
                        "{sense:?} {end} {way}: off it"
                    );
                }
            }
        }
    }

    /// A sheet in `z = 0` bounded by the cubic `(0, 0) (5, 0) (10, 0) (10, 0.01)`, which turns
    /// sharply at its end (its radius there far below its tolerance: test 14 fails), and two
    /// lines back through `(0, 5)`; every record of accuracy `1e-6`. The heal's sharp-end
    /// split (the pin's `split_sharp_ends`) mends it (scx-repair's `a_sharp_end_is_split_off`).
    fn sharp_end_sheet() -> Brep {
        cubic_sheet([[0., 0.], [5., 0.], [10., 0.], [10., 0.01]])
    }

    /// As [`sharp_end_sheet`] on t2's stopped cubic `(0, 0) (0, 0) (10, 0) (10, 0.005)`
    /// (scx-repair's `the_heal_cuts_the_same_places_in_both_modes`): under Sample its own check
    /// fails the stopped start, so every edit of the heal is refused (`StillFails`) and the
    /// heal skips the edge (row PF5720).
    fn stopped_end_sheet() -> Brep {
        cubic_sheet([[0., 0.], [0., 0.], [10., 0.], [10., 0.005]])
    }

    /// A sheet in `z = 0` bounded by the cubic of the planar controls `xy` over `[0, 1]` and
    /// two lines back through `(0, 5)`; every record of accuracy `1e-6`.
    fn cubic_sheet(xy: [[f64; 2]; 4]) -> Brep {
        cubic_sheet_knotted(xy, false)
    }

    /// [`cubic_sheet`], with `knotted` its edge 1 (the line from the cubic's end back to
    /// `(0, 5)`) a clamped nonrational cubic along it, each knot `j / 128` (`j` 1 to 127)
    /// inserted once in turn: an edge whose shape test costs more than its share of a tight
    /// budget (t2's review 1221zzRD).
    fn cubic_sheet_knotted(xy: [[f64; 2]; 4], knotted: bool) -> Brep {
        let [x1, y1] = xy[3];
        let corners = [
            Point3::new(xy[0][0], xy[0][1], 0.0),
            Point3::new(x1, y1, 0.0),
            Point3::new(0.0, 5.0, 0.0),
        ];
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let points: Vec<[f64; 3]> = xy.iter().map(|&[x, y]| [x, y, 0.0]).collect();
        let first = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let mut d = Draft::new();
        let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vs: Vec<VertexId> = corners
            .iter()
            .map(|&p| {
                let mut r = VertexRecord::new(p);
                r.accuracy = Some(recorded(1e-6));
                d.add_vertex(r).unwrap()
            })
            .collect();
        let frame =
            Frame::new(Point3::ORIGIN, Vec3::new(0., 0., 1.), Vec3::new(1., 0., 0.)).unwrap();
        let surface = Surface::Plane(Plane::new(frame));
        let res = Document::default().resolution();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let mut uses = Vec::new();
        for k in 0..3 {
            let (a, b) = (k, (k + 1) % 3);
            let curve = if k == 0 {
                first.clone()
            } else if k == 1 && knotted {
                let (p, q) = (corners[a], corners[b]);
                let points: Vec<[f64; 3]> = (0..4)
                    .map(|i| {
                        let t = f64::from(i) / 3.0;
                        let m = p + (q - p) * t;
                        [m.x, m.y, m.z]
                    })
                    .collect();
                let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
                let mut c = NurbsCurve::new(knots, points, None).unwrap();
                for j in 1..128 {
                    c = c.insert_knot(f64::from(j) / 128.0, 1).unwrap();
                }
                Curve::Nurbs(Arc::new(c))
            } else {
                Curve::Line(Line::new(corners[a], corners[b] - corners[a]).unwrap())
            };
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval: over,
                },
                [vs[a], vs[b]],
            );
            g.accuracy = Some(recorded(1e-6));
            let e = d.add_edge(g).unwrap();
            let pc = pcurve_of(&curve, &surface, over, res).unwrap();
            let mut u = EdgeUse::new(
                e,
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: pc,
                    interval: over,
                },
            );
            u.bound = Some(recorded(1e-6));
            uses.push(u);
        }
        d.add_face(FaceRecord::new(
            surface,
            [outer, outer],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// [`cusps_healed`] on `b` in a document of `res` under `proofs`, with the notes it left.
    fn healed(b: &Brep, res: Resolution, proofs: Proofs) -> (Heal, Vec<scx_brep::op::Owing>) {
        let doc = Document::with_resolution(res);
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mark = cx.scratch.owed_mark();
        let heal = cusps_healed(b, false, &mut cx).unwrap();
        let notes = cx.scratch.take_owed(mark);
        (heal, notes)
    }

    fn radius_fails(b: &Brep) -> usize {
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::shapes(b, &[], &mut cx).unwrap();
        found.list.iter().filter(|f| scx_repair::mends(f)).count()
    }

    /// The pin's heal after a round past an opening (T-7369): an edge whose curve turns
    /// sharply at its end fails test 14; the heal splits it there and the healed body, whose
    /// touched edges fail fewer shape tests, is kept, owing nothing. In both modes alike (row
    /// PF5700: the heal cuts at the certified places under Sample too, as scx-repair's
    /// `a_sharp_end_is_split_off`), with the same pieces.
    #[test]
    fn a_cusp_left_by_the_cut_is_healed() {
        let b = sharp_end_sheet();
        assert!(radius_fails(&b) >= 1);
        let mut edges = Vec::new();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (heal, notes) = healed(&b, b.resolution(), proofs);
            let done = heal.done.expect("the healed body is kept");
            assert!(!done.changes.is_empty(), "{proofs:?}");
            assert_eq!(radius_fails(&done.body), 0, "{proofs:?}");
            assert!(
                done.body.edges().count() > b.edges().count(),
                "{proofs:?}: the edge is split"
            );
            assert!(
                notes.iter().all(|n| n.owed != Owed::PinRetry),
                "{proofs:?}: a kept heal is no carry-on: {notes:?}"
            );
            assert!(heal.work > 0, "{proofs:?}");
            edges.push(done.body.edges().count());
        }
        assert_eq!(edges[0], edges[1]);
    }

    /// Under Sample the heal skips t2's stopped cubic ([`stopped_end_sheet`]) and keeps the
    /// body as it came, owing nothing: a skipped edge is no carry-on (the next test's control).
    #[test]
    fn a_skipped_cusp_keeps_the_body_owing_nothing() {
        let b = stopped_end_sheet();
        let (skipped, notes) = healed(&b, b.resolution(), Proofs::Sample);
        assert!(skipped.done.is_none());
        assert!(notes.is_empty(), "a skipped edge is no carry-on: {notes:?}");
    }

    /// Row PF5686: the work a heal spends counts whether its body is kept or not. Under
    /// Sample the heal skips the stopped edge (previous test) and keeps nothing, yet the work
    /// reported is the shape tests' plus all the skipped heal spent, as a direct call of the
    /// same heal on the supplied findings measures it, under `Skip`: `Ok`, the body unchanged
    /// (on the sharp end, before row PF5700 healed it under Sample: 44 against 4023 work
    /// units before the fix). The skipped heal's work includes the selection's certified
    /// reading of the edge (row PF5700), counted once.
    #[test]
    fn a_skipped_heal_still_counts_its_work() {
        let b = stopped_end_sheet();
        let (heal, _) = healed(&b, b.resolution(), Proofs::Sample);
        assert!(heal.done.is_none());
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::shapes(&b, &[], &mut cx).unwrap();
        let skipped =
            scx_repair::heal_cusps_found(&b, &found, scx_repair::OnItemFailure::Skip, &mut cx)
                .unwrap();
        assert!(skipped.changes.is_empty(), "the edge is skipped");
        assert_eq!(
            skipped.report.skipped.len(),
            1,
            "{:?}",
            skipped.report.skipped
        );
        assert!(skipped.report.work > 0);
        assert_eq!(heal.work, found.spent.work + skipped.report.work);
    }

    /// Pin #34868: the heal only ever helps. A heal that fails (here: the body is of another
    /// document, which the heal refuses) leaves the body as it came, its notes set aside,
    /// and the result owing the pin's carry-on, [`Owed::PinRetry`].
    #[test]
    fn a_failed_heal_keeps_the_body_owing_the_pins_carry_on() {
        let b = sharp_end_sheet();
        let other = Resolution::new(Length::from_mm(b.resolution().zone().mm() * 10.0)).unwrap();
        let (heal, notes) = healed(&b, other, Proofs::Prove);
        assert!(heal.done.is_none());
        assert_eq!(notes.len(), 1, "{notes:?}");
        assert_eq!(notes[0].owed, Owed::PinRetry);
        assert_eq!(notes[0].at, None);
    }

    /// A body every shape test passes is given back as it came, unchecked further and owing
    /// nothing (the pin's check-once): a box's edges are lines.
    #[test]
    fn a_body_without_cusps_is_left_alone() {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let size = [
            Length::from_mm(10.0),
            Length::from_mm(20.0),
            Length::from_mm(5.0),
        ];
        let b = scx_make::block(&Frame::WORLD, size, &mut cx).unwrap().body;
        let (heal, notes) = healed(&b, b.resolution(), Proofs::Prove);
        assert!(heal.done.is_none());
        assert!(notes.is_empty(), "{notes:?}");
    }

    /// Runs `f` under a fresh operation context (Sample).
    pub(super) fn in_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// The case lab's bitten disc (row PF6211): radius 80, thickness 40, less a through
    /// cylinder of radius 20 about the rim point at -30 degrees, and with `slot` a through slot
    /// 16 wide from radius 60 out at 180 degrees (flat walls). Its top rim's edges, the bite's
    /// wall and the top face.
    pub(super) fn bitten_disc(slot: bool) -> (Brep, Vec<EdgeId>, FaceId, FaceId) {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let mm = Length::from_mm;
        in_cx(|cx| {
            let f = Frame::new(Point3::ORIGIN, z, x).unwrap();
            let cyl = scx_make::cylinder(&f, mm(80.0), mm(80.0), cx).unwrap().body;
            let bf = Frame::new(Point3::new(-160.0, -160.0, -1.0), z, x).unwrap();
            let slab = scx_make::block(&bf, [mm(320.0), mm(320.0), mm(41.0)], cx)
                .unwrap()
                .body;
            let disc = boolean(&cyl, &slab, BooleanOp::Intersect, cx).unwrap().body;
            let a = (-30.0_f64).to_radians();
            let c = Point3::new(80.0 * fmath::cos(a), 80.0 * fmath::sin(a), -1.0);
            let bite = scx_make::cylinder(&Frame::new(c, z, x).unwrap(), mm(20.0), mm(42.0), cx)
                .unwrap()
                .body;
            let mut body = boolean(&disc, &bite, BooleanOp::Subtract, cx).unwrap().body;
            if slot {
                let sf = Frame::new(Point3::new(-90.0, -8.0, -1.0), z, x).unwrap();
                let tool = scx_make::block(&sf, [mm(30.0), mm(16.0), mm(42.0)], cx)
                    .unwrap()
                    .body;
                body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
            }
            let wall = body
                .faces()
                .map(scx_brep::Face::id)
                .find(|&f| {
                    matches!(Quadric::of(&body, f), Some(Quadric::Cone { radius, .. }) if (radius - 20.0).abs() < 1e-6)
                })
                .unwrap();
            let rims: Vec<EdgeId> = body
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|&e| {
                    let m = edge_middle(&body, e).unwrap();
                    (m.z - 40.0).abs() < 1e-6 && (fmath::hypot(m.x, m.y) - 80.0).abs() < 1e-6
                })
                .collect();
            let top = faces_of(&body, rims[0])
                .into_iter()
                .find(|&f| {
                    f != wall && matches!(Quadric::of(&body, f), Some(Quadric::Plane { .. }))
                })
                .unwrap();
            (body, rims, wall, top)
        })
    }

    /// A step's concave edge parted by a pocket whose floor lies below the step (row PF8589, t2's
    /// review 1275L): the plan at the left piece keeps the left wall, the right piece ends on the
    /// wall across from it, and on the filled part both are one edge. The guard names the piece
    /// nobody picked, either way round; with both picked there is none.
    #[test]
    fn a_piece_that_ends_on_the_pockets_other_wall_is_found_on_the_filled_edge() {
        let mm = Length::from_mm;
        in_cx(|cx| {
            let mut block = |at: [f64; 3], size: [f64; 3]| {
                let z = Vec3::new(0.0, 0.0, 1.0);
                let x = Vec3::new(1.0, 0.0, 0.0);
                let f = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
                scx_make::block(&f, size.map(mm), cx).unwrap().body
            };
            let low = block([0.0; 3], [60.0, 20.0, 10.0]);
            let high = block([0.0, 10.0, 0.0], [60.0, 10.0, 20.0]);
            let step = boolean(&low, &high, BooleanOp::Union, cx).unwrap().body;
            // the end walls slant, so the pocket is a prism along z alone: with square ones its
            // long walls read as floors too, and the plan does not decide between them
            let line = |a: [f64; 2], b: [f64; 2]| {
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            };
            let pocket = |c: [[f64; 2]; 4], cx: &mut Cx<'_>| {
                let sides = (0..4).map(|i| line(c[i], c[(i + 1) % 4])).collect();
                let z = Vec3::new(0.0, 0.0, 1.0);
                let f = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
                let tool = prism(&f, sides, Vec::new(), [6.0, 26.0], cx)
                    .unwrap()
                    .unwrap();
                boolean(&step, &tool, BooleanOp::Subtract, cx).unwrap().body
            };
            let square = pocket([[25.0, 9.0], [35.0, 9.0], [35.0, 11.0], [25.0, 11.0]], cx);
            let body = pocket([[24.0, 9.0], [36.0, 9.0], [34.0, 11.0], [26.0, 11.0]], cx);
            let piece = |b: &Brep, x: f64| {
                b.edges()
                    .map(scx_brep::Edge::id)
                    .find(|&e| {
                        edge_middle(b, e)
                            .unwrap()
                            .distance(Point3::new(x, 10.0, 10.0))
                            < 1e-6
                    })
                    .unwrap()
            };
            let (left, right) = (piece(&body, 12.5), piece(&body, 47.5));
            let mut m = Meter::new(cx, 0, false, None).unwrap();
            assert!(
                plan(&square, &[piece(&square, 12.5)], 2.0, &mut m, cx)
                    .unwrap()
                    .is_none()
            );
            for (picked, other) in [(left, right), (right, left)] {
                let (_, plans) = plan(&body, &[picked], 2.0, &mut m, cx).unwrap().unwrap();
                assert_eq!(plans.len(), 1);
                let ends = |e: EdgeId| body.edge(e).unwrap().ends();
                assert!(
                    ends(picked)
                        .into_iter()
                        .any(|v| faces_at(&body, v).contains(&plans[0].walls[0]))
                );
                assert!(
                    !ends(other)
                        .into_iter()
                        .any(|v| faces_at(&body, v).contains(&plans[0].walls[0]))
                );
                let mut mt = Meter::new(cx, 0, false, None).unwrap();
                let Columns::Made(made) = columns(&body, &plans, false, &mut mt, cx).unwrap()
                else {
                    panic!("no columns");
                };
                let mut filled = body.clone();
                for fill in &made[0].fills {
                    filled = boolean(&filled, fill, BooleanOp::Union, cx).unwrap().body;
                }
                let on: Vec<VertexId> = filled.vertices().map(scx_brep::Vertex::id).collect();
                let (filled, _) = join_run_on(filled, &on, cx).unwrap();
                let tol = plans[0].tolerance;
                let at = [piece(&filled, 30.0)];
                let mut read = |picks: &[EdgeId]| {
                    let runs: Vec<_> = picks.iter().map(|&e| seam_run(&body, e)).collect();
                    unpicked_on(&body, &runs, (&filled, &at), &|_| tol, &mut mt, cx)
                };
                assert_eq!(
                    read(&[picked]).unwrap(),
                    Unpicked::Piece {
                        edge: other,
                        on: at[0]
                    }
                );
                assert_eq!(read(&[left, right]).unwrap(), Unpicked::None);
            }
        });
    }

    /// A bore wider than the slot it comes out through takes two blends on a filled part, one in the
    /// other. With room for both it is built; with room for one or none it is refused by name.
    #[test]
    fn blends_nested_as_deep_as_allowed_are_refused_by_name() {
        fn within<R>(levels: u8, cx: &mut Cx<'_>, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
            if levels == 0 {
                return f(cx);
            }
            cx.nested(u8::MAX, |cx| within(levels - 1, cx, f)).unwrap()
        }
        in_cx(|cx| {
            let at = |x: f64, y: f64, z: f64| {
                let (z_way, x_way) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
                Frame::new(Point3::new(x, y, z), z_way, x_way).unwrap()
            };
            let mm = Length::from_mm;
            let plain =
                scx_make::block(&at(0.0, 0.0, 0.0), [60.0, 30.0, 20.0].map(mm), cx).unwrap();
            let slot =
                scx_make::block(&at(29.0, -1.0, 19.0), [2.0, 32.0, 2.0].map(mm), cx).unwrap();
            let bore = scx_make::cylinder(&at(30.0, 0.0, -1.0), mm(1.3), mm(25.0), cx).unwrap();
            let less = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
                boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
            };
            let slotted = less(&plain.body, &slot.body, cx);
            let body = less(&slotted, &bore.body, cx);
            let edges = body
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|&e| {
                    let mid = edge_middle(&body, e).unwrap();
                    mid.y.abs() < 1e-6 && (mid.z - 20.0).abs() < 1e-6
                })
                .collect::<Vec<_>>();
            assert_eq!(edges.len(), 2);
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(2.5)),
                section: Section::Circle,
            };
            for (levels, built) in [
                (0, true),
                (MOST_NESTED - 2, true),
                (MOST_NESTED - 1, false),
                (MOST_NESTED, false),
            ] {
                let got = within(levels, cx, |cx| {
                    crate::blend_step(
                        &body,
                        core::slice::from_ref(&ask),
                        &BlendOptions::default(),
                        cx,
                    )
                });
                match got {
                    Ok(_) => assert!(built, "{levels}"),
                    Err(InsertError::PastPartedEdge { .. }) => assert!(!built, "{levels}"),
                    Err(e) => panic!("{levels}: {e:?}"),
                }
            }
        });
    }

    /// The retry's screen: a fill wholly within the part leaves the step past the end open, and the
    /// route gives nothing; with one of two such steps covered it goes on, in either order.
    #[test]
    fn a_retry_whose_fills_lie_within_the_part_gives_nothing() {
        in_cx(|cx| {
            let at = |x: f64, y: f64, z: f64| {
                let (z_way, x_way) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
                Frame::new(Point3::new(x, y, z), z_way, x_way).unwrap()
            };
            let mut block = |f: Frame, size: [f64; 3]| {
                scx_make::block(&f, size.map(Length::from_mm), cx)
                    .unwrap()
                    .body
            };
            let low = block(at(0.0, 0.0, 0.0), [60.0, 20.0, 10.0]);
            let high = block(at(0.0, 10.0, 0.0), [60.0, 10.0, 20.0]);
            let hole = block(at(25.0, 9.0, 6.0), [10.0, 2.0, 20.0]);
            let inside = block(at(5.0, 2.0, 2.0), [3.0, 3.0, 3.0]);
            let step = boolean(&low, &high, BooleanOp::Union, cx).unwrap().body;
            let body = boolean(&step, &hole, BooleanOp::Subtract, cx).unwrap().body;
            let picked = body
                .edges()
                .map(scx_brep::Edge::id)
                .find(|&e| {
                    let mid = edge_middle(&body, e).unwrap();
                    mid.distance(Point3::new(12.5, 10.0, 10.0)) < 1e-6
                })
                .unwrap();
            let held = Support::Behind {
                origin: Point3::ORIGIN,
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 1.0, 0.0),
                half: 1.0,
                from: 0.0,
                to: 1.0,
            };
            let plan = PastOpening {
                frame: at(30.0, 10.0, 6.0),
                profile: Region::new(
                    vec![
                        Segment::circle_seamed_at(
                            Point2::new(0.0, 0.0),
                            1.0,
                            Point2::new(1.0, 0.0),
                            Sense::Forward,
                        )
                        .unwrap(),
                    ],
                    Vec::new(),
                    cx.doc.resolution(),
                )
                .unwrap(),
                levels: [0.0, 20.0],
                cut_levels: [None; 2],
                exits: BTreeSet::new(),
                stands: Vec::new(),
                supports: [held.clone(), held],
                lids: Vec::new(),
                either: Vec::new(),
                beyond: Point3::new(25.5, 10.0, 10.0),
                tolerance: 1e-6,
                walls: Vec::new(),
                both: false,
                caps: Vec::new(),
                rest: Vec::new(),
                gives: Vec::new(),
            };
            let mut m = Meter::new(cx, 0, false, None).unwrap();
            let same = boolean(&body, &inside, BooleanOp::Union, cx).unwrap().body;
            assert!(still_open(&same, core::slice::from_ref(&plan), &mut m, cx).unwrap());
            let ask = BlendAsk {
                edges: vec![picked],
                size: Size::Radius(Length::from_mm(2.0)),
                section: Section::Circle,
            };
            let made = Made {
                picked: &[picked],
                plans: core::slice::from_ref(&plan),
                columns: vec![Column {
                    col: inside.clone(),
                    fills: vec![inside.clone()],
                    tool: inside,
                    stands: None,
                }],
                notches: &[],
                near: 0.0,
                retry: true,
                parted: false,
                clear: false,
                mark: cx.scratch.owed_mark(),
            };
            let got = built(&body, &[ask], &BlendOptions::default(), made, &mut m, cx).unwrap();
            assert!(got.is_none());
            // the pocket filled: that end's step is covered, the other's is not
            let filled = boolean(&body, &hole, BooleanOp::Union, cx).unwrap().body;
            let far = PastOpening {
                beyond: Point3::new(-5.0, 10.0, 10.0),
                ..plan.clone()
            };
            for plans in [[plan.clone(), far.clone()], [far.clone(), plan.clone()]] {
                assert!(!still_open(&filled, &plans, &mut m, cx).unwrap());
                assert!(still_open(&body, &plans, &mut m, cx).unwrap());
            }
        });
    }

    /// A straight piece whose curve stands still at its middle (the cubic of poles A, B, A, B: its
    /// fraction 3t - 6t^2 + 4t^3 grows all the way, its derivative 0 at 1/2) has no direction
    /// read there: close to a filled edge it is not read, never passed over as a pole is; far
    /// from it, it is ruled out. The same piece drawn evenly is found (t2's review 1276R).
    #[test]
    fn a_piece_whose_middle_has_no_direction_is_not_passed_over() {
        let still = cubic_sheet([[0., 0.], [9., 0.], [0., 0.], [9., 0.]]);
        let even = cubic_sheet([[0., 0.], [3., 0.], [6., 0.], [9., 0.]]);
        in_cx(|cx| {
            let line_at = |z: f64, cx: &mut Cx<'_>| {
                let up = Vec3::new(0.0, 0.0, 1.0);
                let x = Vec3::new(1.0, 0.0, 0.0);
                let f = Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
                let b = scx_make::block(&f, [9.0, 5.0, 1.0].map(Length::from_mm), cx)
                    .unwrap()
                    .body;
                let mid = Point3::new(4.5, 0.0, z);
                let e = b
                    .edges()
                    .map(scx_brep::Edge::id)
                    .find(|&e| edge_middle(&b, e).unwrap().distance(mid) < 1e-9)
                    .unwrap();
                (b, e)
            };
            let bottom = |b: &Brep| {
                b.edges()
                    .map(scx_brep::Edge::id)
                    .find(|&e| edge_middle(b, e).unwrap().y.abs() < 1e-9)
                    .unwrap()
            };
            assert!(edge_middle_along(&still, bottom(&still)).is_none());
            let mut mt = Meter::new(cx, 0, false, None).unwrap();
            let (near, on) = line_at(0.0, cx);
            let (far, off) = line_at(3.0, cx);
            let mut read = |b: &Brep, filled: (&Brep, &[EdgeId])| {
                unpicked_on(b, &[], filled, &|_| 1e-6, &mut mt, cx).unwrap()
            };
            assert_eq!(read(&still, (&near, &[on])), Unpicked::NotRead);
            assert_eq!(read(&still, (&far, &[off])), Unpicked::None);
            let edge = bottom(&even);
            assert_eq!(read(&even, (&near, &[on])), Unpicked::Piece { edge, on });
        });
    }

    /// Two bores right through a block, one in at each long edge of its top, both pieces picked at the first and
    /// one at the second: the refusal names the second's pick, its other piece and its wall,
    /// in whichever order the edges are picked (t2's review 1276R).
    #[test]
    fn the_refusal_names_the_pick_and_the_wall_that_lead_to_the_piece() {
        let mm = Length::from_mm;
        in_cx(|cx| {
            let f = Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let mut body = scx_make::block(&f, [mm(60.0), mm(30.0), mm(20.0)], cx)
                .unwrap()
                .body;
            let lean = 20.0_f64.to_radians();
            let (s, c) = (fmath::sin(lean), fmath::cos(lean));
            // each leans 20 degrees off the top and goes right through, clear of the other
            for (x, y, way) in [(30.0, 0.0, 1.0), (20.0, 30.0, -1.0)] {
                let d = Vec3::new(0.0, way * c, -s);
                let at = Point3::new(x, y, 20.0) - d * 20.0;
                let f = Frame::new(at, d, Vec3::new(1.0, 0.0, 0.0)).unwrap();
                let bore = scx_make::cylinder(&f, mm(0.602), mm(80.0), cx)
                    .unwrap()
                    .body;
                body = boolean(&body, &bore, BooleanOp::Subtract, cx).unwrap().body;
            }
            let piece = |x: f64, y: f64| {
                body.edges()
                    .map(scx_brep::Edge::id)
                    .find(|&e| {
                        edge_middle(&body, e)
                            .unwrap()
                            .distance(Point3::new(x, y, 20.0))
                            < 1e-6
                    })
                    .unwrap()
            };
            // the middles of the pieces either side of a bore at `x`
            let middles = |x: f64| [0.5 * (x - 0.602), 0.5 * (x + 0.602 + 60.0)];
            let first = middles(30.0).map(|x| piece(x, 0.0));
            let [pick, other] = middles(20.0).map(|x| piece(x, 30.0));
            let wall = |e: EdgeId| {
                let ends = body.edge(e).unwrap().ends();
                ends.into_iter()
                    .flat_map(|v| faces_at(&body, v))
                    .find(|&f| matches!(Quadric::of(&body, f), Some(Quadric::Cone { .. })))
                    .unwrap()
            };
            let picks = [[first[0], first[1], pick], [pick, first[1], first[0]]];
            for (edges, failed) in picks.into_iter().flat_map(|p| [(p, first[0]), (p, pick)]) {
                let ask = BlendAsk {
                    edges: edges.to_vec(),
                    size: Size::Radius(mm(1.8)),
                    section: Section::Circle,
                };
                let got = round_over_opening(
                    &body,
                    &[ask],
                    &BlendOptions::default(),
                    (failed, wall(failed)),
                    0,
                    false,
                    cx,
                );
                match got {
                    Err(InsertError::RunsIntoUnpicked {
                        edge,
                        unpicked,
                        wall: named,
                    }) => assert_eq!((edge, unpicked, named), (pick, other, wall(pick))),
                    Err(e) => panic!("{edges:?} {failed:?}: {e:?}"),
                    Ok(_) => panic!("{edges:?} {failed:?}: not refused"),
                }
            }
        });
    }

    /// The route is bound to the refusal's witness (row PF6211, t2's review): the traced
    /// edge picked and its end planned on the named face. A witness naming another face, or
    /// an edge not picked, plans nothing.
    #[test]
    fn the_over_route_is_bound_to_the_refusals_edge_and_face() {
        let (body, rims, wall, top) = bitten_disc(false);
        let rim = rims[0];
        in_cx(|cx| {
            let mut mt = Meter::new(cx, 0, true, None).unwrap();
            let planned = plan_over(&body, &[rim], 26.0, (rim, wall), &mut mt, cx).unwrap();
            assert_eq!(planned.map(|p| p.len()), Some(1));
            assert!(
                plan_over(&body, &[rim], 26.0, (rim, top), &mut mt, cx)
                    .unwrap()
                    .is_none()
            );
            let other = body
                .edges()
                .map(scx_brep::Edge::id)
                .find(|&e| e != rim)
                .unwrap();
            assert!(
                plan_over(&body, &[rim], 26.0, (other, wall), &mut mt, cx)
                    .unwrap()
                    .is_none()
            );
        });
    }

    /// A refusal at a slot's flat wall with the eligible bite at the picks' other ends (row
    /// PF6211, t2's review): the slot's witness plans nothing, though the bite would plan, in
    /// both pick orders; the bite's witness plans the bite alone.
    #[test]
    fn a_slots_refusal_is_not_taken_for_the_bites_plan() {
        let (body, rims, wall, top) = bitten_disc(true);
        let [r0, r1] = rims[..] else {
            panic!("{rims:?}");
        };
        let ends: Vec<VertexId> = body.edge(r0).unwrap().ends().to_vec();
        let side = faces_of(&body, r0).into_iter().find(|&f| f != top).unwrap();
        let slot_wall = ends
            .iter()
            .flat_map(|&v| faces_at(&body, v))
            .find(|&f| f != wall && f != top && f != side)
            .unwrap();
        assert!(matches!(
            Quadric::of(&body, slot_wall),
            Some(Quadric::Plane { .. })
        ));
        in_cx(|cx| {
            let mut mt = Meter::new(cx, 0, true, None).unwrap();
            for picks in [[r0, r1], [r1, r0]] {
                for traced in picks {
                    assert!(
                        plan_over(&body, &picks, 26.0, (traced, slot_wall), &mut mt, cx)
                            .unwrap()
                            .is_none()
                    );
                    let bite = plan_over(&body, &picks, 26.0, (traced, wall), &mut mt, cx)
                        .unwrap()
                        .unwrap();
                    assert!(bite.iter().all(|p| p.walls == [wall]), "{picks:?}");
                }
            }
        });
    }

    /// Once planned, a step that gives nothing is the route's failure, not its inapplicability
    /// (row PF6211, t2's review): a column of no height (the prism refused: the failed-tool
    /// control) fails; an end whose step past it is not in the opening does not apply; the
    /// plan as made gives its column, fills and cut.
    #[test]
    fn a_failed_step_is_not_an_inapplicable_plan() {
        let (body, rims, wall, _) = bitten_disc(false);
        let rim = rims[0];
        in_cx(|cx| {
            let mut mt = Meter::new(cx, 0, true, None).unwrap();
            let plans = plan_over(&body, &[rim], 26.0, (rim, wall), &mut mt, cx)
                .unwrap()
                .unwrap();
            assert!(
                matches!(columns(&body, &plans, true, &mut mt, cx).unwrap(), Columns::Made(c) if c.len() == 1)
            );
            let mut flat = plans.clone();
            flat[0].levels = [flat[0].levels[0]; 2];
            assert!(matches!(
                columns(&body, &flat, true, &mut mt, cx).unwrap(),
                Columns::Failed
            ));
            let mut away = plans;
            away[0].beyond = Point3::new(0.0, 0.0, 20.0);
            assert!(matches!(
                columns(&body, &away, true, &mut mt, cx).unwrap(),
                Columns::Inapplicable
            ));
        });
    }

    /// The blend's whole work under `limit` units (Sample), or its error (t2's public call): the case lab's
    /// round 26 of the bitten disc's top rim (row PF6211).
    fn blend_under(body: &Brep, rims: &[EdgeId], limit: u64) -> Result<u64, InsertError> {
        blend_injected(body, rims, limit, false).map(|(work, _)| work)
    }

    /// The faces' surfaces and the edges' shapes of `body`, in table order: two runs of one
    /// operation that cut the same body read the same.
    pub(super) fn shapes(body: &Brep) -> Vec<String> {
        let faces = body.faces().map(|f| format!("{:?}", f.surface()));
        let edges = body.edges().map(|e| format!("{:?}", e.geometry().shape));
        faces.chain(edges).collect()
    }

    /// [`blend_under`], with `inject` the first face read finding the picked edges again on
    /// the filled part failing with a defect ([`INJECT`]).
    fn blend_injected(
        body: &Brep,
        rims: &[EdgeId],
        limit: u64,
        inject: bool,
    ) -> Result<(u64, Brep), InsertError> {
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if inject {
            *INJECT.lock().unwrap() = key(&stop);
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: rims.to_vec(),
            size: Size::Radius(Length::from_mm(26.0)),
            section: Section::Circle,
        };
        // the blend alone: the read after it for cut edges refuses nothing (row PF6853)
        let made = crate::blend_step(body, &[ask], &BlendOptions::default(), &mut cx)
            .map(|b| (b.done.report.work, b.done.body));
        // the work reported is all the call charged
        if let Ok((work, _)) = &made {
            assert_eq!(*work, scratch.charged(), "{limit}");
        }
        if inject {
            let armed = std::mem::take(&mut *INJECT.lock().unwrap());
            assert_eq!(armed, 0, "the read was made");
        }
        made
    }

    /// The round over the bite runs on one balance (t2's review 1221zzPW): the work it reports
    /// fits the caller's limit, and a limit that cannot pay for it is exhaustion, never a
    /// body past the limit nor the refusal it was chosen after.
    #[test]
    fn the_round_over_a_bite_fits_its_budget() {
        let (body, rims, _, _) = bitten_disc(false);
        let (full, round) = blend_injected(&body, &rims, 100_000_000, false).unwrap();
        let round = shapes(&round);
        // One behaviour per operation (row PF6291): a limit that pays builds the same round
        // at the same work; the cut's Sample refit once took a quarter of what was left and,
        // at the full work's limit, was dropped (15,898 units for the cut, not 15,948).
        for limit in [full, full + 1] {
            let (work, made) = blend_injected(&body, &rims, limit, false)
                .unwrap_or_else(|e| panic!("{limit} of {full}: {e:?}"));
            assert_eq!(work, full, "{limit}");
            assert!(shapes(&made) == round, "{limit}: another round");
        }
        // and a limit short of it is exhaustion, never a body built on less
        for limit in [full - 1, full * 3 / 4, full / 2] {
            let e = blend_under(&body, &rims, limit).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e:?}");
        }
    }

    /// A stop or the budget's end however wrapped is the route's answer, and on the round over
    /// an opening a defect too (t2's review 1221zzPW); on the pin's retry past an opening a
    /// defect is still a step giving nothing, and a refusal gives nothing on both.
    #[test]
    fn hard_errors_are_the_routes_answer() {
        let (_, _, wall, _) = bitten_disc(false);
        in_cx(|cx| {
            let over = Meter::new(cx, 0, true, Some(wall)).unwrap();
            let past = Meter::new(cx, 0, false, None).unwrap();
            let wrapped = InsertError::Plan(crate::error::PlanError::Exhausted(
                scx_num::budget::Exhausted { limit: 1 },
            ));
            assert!(over.hard_error(&wrapped) && past.hard_error(&wrapped));
            assert!(over.hard_error(&InsertError::Full) && !past.hard_error(&InsertError::Full));
            let real =
                scx_bodyq::BodyqError::Defect(scx_bodyq::BodyqDefect::Surface { face: wall });
            let defect = || crate::insert::OverOpeningWhy::Bodyq(real);
            let e = over.failed::<()>(real.kind(), defect, cx).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Defect);
            assert!(matches!(
                &e,
                InsertError::OverOpening { wall: w, cause }
                    if *w == wall && **cause == crate::insert::OverOpeningWhy::Bodyq(real)
            ));
            assert!(matches!(
                past.failed::<()>(real.kind(), defect, cx),
                Ok(None)
            ));
            assert!(matches!(
                over.failed::<()>(ErrorKind::Refused, defect, cx),
                Ok(None)
            ));
            assert!(matches!(
                over.failed::<()>(ErrorKind::Exhausted, defect, cx),
                Err(InsertError::Exhausted(_))
            ));
        });
    }

    /// Two openings that share a wall: what the first one's column would take before the second is the
    /// second's to cut. Where it is not told whose a piece is, nothing is cut: with any one of the
    /// questions left without an answer, the second one's piece is in no cut.
    #[test]
    fn a_piece_not_told_to_be_another_openings_is_in_no_cut() {
        let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let f = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
            scx_make::block(&f, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        in_cx(|cx| {
            let first = block([0.0; 3], [2.0; 3], cx);
            let second = block([6.0, 0.0, 0.0], [2.0; 3], cx);
            let out = boolean(&first, &second, BooleanOp::Union, cx).unwrap().body;
            // flush with their tops, so what is left of it without a piece is open there
            let tool = block([-1.0; 3], [10.0, 4.0, 3.0], cx);
            // the first one's filling reaches a little into the second one's piece
            let reaches = block([6.0, 0.0, 0.0], [1.0, 2.0, 2.0], cx);
            let fills = [vec![first.clone(), reaches], vec![second.clone()]];
            let wall = first.faces().next().unwrap().id();
            let theirs = Point3::new(7.5, 1.0, 1.0);
            let plans = [Point3::new(1.0, 1.0, 1.0), theirs].map(|beyond| {
                let side = |a: [f64; 2], b: [f64; 2]| {
                    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
                };
                let c = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
                let ring: Vec<_> = (0..4).map(|i| side(c[i], c[(i + 1) % 4])).collect();
                let behind = || Support::Behind {
                    origin: Point3::ORIGIN,
                    x: Vec3::new(1.0, 0.0, 0.0),
                    y: Vec3::new(0.0, 1.0, 0.0),
                    half: 1.0,
                    from: 0.0,
                    to: 1.0,
                };
                PastOpening {
                    frame: Frame::WORLD,
                    profile: Region::new(ring, Vec::new(), cx.doc.resolution()).unwrap(),
                    levels: [0.0, 1.0],
                    cut_levels: [None; 2],
                    exits: BTreeSet::new(),
                    stands: Vec::new(),
                    supports: [behind(), behind()],
                    lids: Vec::new(),
                    either: Vec::new(),
                    beyond,
                    tolerance: 1e-6,
                    walls: vec![wall],
                    both: false,
                    caps: Vec::new(),
                    rest: Vec::new(),
                    gives: Vec::new(),
                }
            });
            let stop = cx.stop;
            // whether the cuts leave the second one's piece alone; `None` where nothing is cut
            let leaves = |cx: &mut Cx<'_>| {
                let mut m = Meter::new(cx, 0, false, None).unwrap();
                let cuts = short_of_others(
                    &out,
                    tool.clone(),
                    &fills,
                    (&plans, 0),
                    &CutBlends::default(),
                    &mut m,
                    cx,
                );
                cuts.unwrap()
            };
            let clear = |cuts: &[Brep], cx: &mut Cx<'_>| {
                let mut m = Meter::new(cx, 0, false, None).unwrap();
                cuts.iter()
                    .all(|c| inside(c, theirs, &mut m, cx).unwrap() == Some(false))
            };
            let mut all = None;
            let n = steps(stop, "bodyq", || all = leaves(cx));
            let all = all.unwrap();
            assert!(all.len() == 2 && clear(&all, cx), "{} cuts", all.len());
            assert!(n >= 3, "{n} questions");
            let mut refused = 0;
            for i in 0..n {
                let fails = fail_after(stop, ("bodyq", i));
                let cuts = leaves(cx);
                assert!(!fails.waits(), "question {i}");
                drop(fails);
                match cuts {
                    None => refused += 1,
                    Some(cuts) => assert!(clear(&cuts, cx), "question {i} without an answer"),
                }
            }
            assert!(refused > 0);
        });
    }

    /// A cut that would take many pieces: taking each out goes over the whole of them, which is paid for
    /// first. The work that is granted is enough, one unit less is not, and a stop between two pieces is
    /// heard before the next one is taken out.
    #[test]
    fn taking_the_pieces_of_a_cut_apart_is_paid_for() {
        let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let f = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
            scx_make::block(&f, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        for n in [4_u32, 16] {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            // a row of posts, the first one the opening's own
            let first = block([0.0; 3], [2.0; 3], &mut cx);
            let mut out = first.clone();
            for i in 1..n {
                let post = block([4.0 * f64::from(i), 0.0, 0.0], [2.0; 3], &mut cx);
                out = boolean(&out, &post, BooleanOp::Union, &mut cx)
                    .unwrap()
                    .body;
            }
            let tool = block([-1.0; 3], [4.0 * f64::from(n) + 2.0, 4.0, 4.0], &mut cx);
            let side = |a: [f64; 2], b: [f64; 2]| {
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            };
            let c = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
            let ring = (0..4).map(|i| side(c[i], c[(i + 1) % 4])).collect();
            let behind = || Support::Behind {
                origin: Point3::ORIGIN,
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 1.0, 0.0),
                half: 1.0,
                from: 0.0,
                to: 1.0,
            };
            let plans = [PastOpening {
                frame: Frame::WORLD,
                profile: Region::new(ring, Vec::new(), doc.resolution()).unwrap(),
                levels: [0.0, 1.0],
                cut_levels: [None; 2],
                exits: BTreeSet::new(),
                stands: Vec::new(),
                supports: [behind(), behind()],
                lids: Vec::new(),
                either: Vec::new(),
                beyond: Point3::new(1.0, 1.0, 1.0),
                tolerance: 1e-6,
                walls: vec![first.faces().next().unwrap().id()],
                both: false,
                caps: Vec::new(),
                rest: Vec::new(),
                gives: Vec::new(),
            }];
            let fills = [vec![first]];
            let judged = |grant: u64, stop: &Stop| {
                let settings = Settings::new().with_budget(grant);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let mut m = Meter::new(&cx, 0, false, None).unwrap();
                let cuts = short_of_others(
                    &out,
                    tool.clone(),
                    &fills,
                    (&plans, 0),
                    &CutBlends::default(),
                    &mut m,
                    &mut cx,
                );
                (cuts, m.used())
            };
            let mut free = (Ok(None), 0);
            let paid = steps(&stop, "pay", || free = judged(u64::MAX, &stop));
            let (cuts, work) = free;
            assert_eq!(cuts.unwrap().unwrap().len(), 1);
            // a post has 6 faces of one loop and 4 uses, 12 edges and 8 vertices: all of them for each
            let whole = u64::from(n) * (6 * 6 + 12 + 8);
            assert!(work > u64::from(n) * whole, "{n} posts: {work}");
            assert!(judged(work, &stop).0.is_ok(), "{n} posts: {work}");
            for less in [1, work / 4, work / 2, work - 10] {
                let (cuts, _) = judged(work - less, &stop);
                assert!(
                    matches!(cuts, Err(ref e) if stops(e.kind())),
                    "{n} posts, {less} less"
                );
            }
            // the last payments are the extractions, one a piece: stopped at each in turn
            let mut before = 0;
            for i in paid - n as usize..paid {
                let stop = Stop::new();
                let fails = fail_after(&stop, ("pay", i));
                let (cuts, used) = judged(u64::MAX, &stop);
                assert!(!fails.waits(), "payment {i} of {paid}");
                assert!(matches!(cuts, Err(InsertError::Stopped)), "{cuts:?}");
                assert!(before == 0 || used >= before + whole, "payment {i}: {used}");
                assert!(used < work);
                before = used;
            }
        }
    }

    /// A single lump that holds another blend past where the opening's own blend ends (`cut_levels`)
    /// shortens the cut tool to that end; with no other blend, or with `cut_levels` unread (`None`),
    /// the tool keeps its full length.
    #[test]
    fn a_lump_with_another_blend_past_the_end_shortens_the_cut() {
        let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let f = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
            scx_make::block(&f, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        in_cx(|cx| {
            // one connected lump running along +z from 0 to 8
            let out = block([0.0; 3], [2.0, 2.0, 8.0], cx);
            let tool = block([0.0; 3], [2.0, 2.0, 8.0], cx);
            let fills = [vec![block([0.0; 3], [2.0, 2.0, 2.0], cx)]];
            let face = out.faces().next().unwrap().id();
            let side = |a: [f64; 2], b: [f64; 2]| {
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            };
            let c = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
            let ring: Vec<_> = (0..4).map(|i| side(c[i], c[(i + 1) % 4])).collect();
            let behind = || Support::Behind {
                origin: Point3::ORIGIN,
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 1.0, 0.0),
                half: 2.0,
                from: 0.0,
                to: 2.0,
            };
            let plan = |cut_levels| PastOpening {
                frame: Frame::WORLD,
                profile: Region::new(ring.clone(), Vec::new(), cx.doc.resolution()).unwrap(),
                levels: [0.0, 8.0],
                cut_levels,
                exits: BTreeSet::new(),
                stands: Vec::new(),
                supports: [behind(), behind()],
                lids: Vec::new(),
                either: Vec::new(),
                beyond: Point3::new(1.0, 1.0, 1.0),
                tolerance: 1e-6,
                walls: vec![face],
                both: false,
                caps: Vec::new(),
                rest: Vec::new(),
                gives: Vec::new(),
            };
            let near = Point3::new(1.0, 1.0, 1.0);
            let far = Point3::new(1.0, 1.0, 5.0);
            let run = |cut_levels, blends: &CutBlends, cx: &mut Cx<'_>| {
                let plans = [plan(cut_levels)];
                let mut m = Meter::new(cx, 0, false, None).unwrap();
                let cuts =
                    short_of_others(&out, tool.clone(), &fills, (&plans, 0), blends, &mut m, cx)
                        .unwrap()
                        .unwrap();
                assert_eq!(cuts.len(), 1);
                let has_near = inside(&cuts[0], near, &mut m, cx).unwrap() == Some(true);
                let has_far = inside(&cuts[0], far, &mut m, cx).unwrap() == Some(true);
                (has_near, has_far)
            };
            let with_other = CutBlends {
                extra_own: BTreeSet::new(),
                has_other: true,
            };
            assert_eq!(run([None, Some(2.0)], &with_other, cx), (true, false));
            assert_eq!(run([None, None], &with_other, cx), (true, true));
            assert_eq!(
                run([None, Some(2.0)], &CutBlends::default(), cx),
                (true, true)
            );
            // clipping charges the balance for `tight_box` and `within`
            let plans = [plan([None, Some(2.0)])];
            let mut m_clip = Meter::new(cx, 0, false, None).unwrap();
            let _ = short_of_others(
                &out,
                tool.clone(),
                &fills,
                (&plans, 0),
                &with_other,
                &mut m_clip,
                cx,
            )
            .unwrap();
            let mut m_plain = Meter::new(cx, 0, false, None).unwrap();
            let _ = short_of_others(
                &out,
                tool.clone(),
                &fills,
                (&plans, 0),
                &CutBlends::default(),
                &mut m_plain,
                cx,
            )
            .unwrap();
            assert!(
                m_clip.used() > m_plain.used(),
                "clipping must charge the balance: {} vs {}",
                m_clip.used(),
                m_plain.used()
            );
            // the look over the lump's faces is paid for first: a stop there is heard
            let stopped = fail_after(cx.stop, ("pay", 0));
            let mut m = Meter::new(cx, 0, false, None).unwrap();
            let cut = short_of_others(&out, tool, &fills, (&plans, 0), &with_other, &mut m, cx);
            assert!(!stopped.waits());
            assert!(matches!(cut, Err(InsertError::Stopped)), "{cut:?}");
        });
    }

    /// `round_reach` reads an outward boss foot's reach along `d` and returns `None` for an inward
    /// bore (whose full circle crosses the bore) or a straight edge sloping along `d`.
    #[test]
    fn round_reach_guards_inward_bores_and_sloped_edges() {
        let mm = Length::from_mm;
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        in_cx(|cx| {
            let base = scx_make::block(&Frame::WORLD, [mm(40.0), mm(40.0), mm(5.0)], cx)
                .unwrap()
                .body;
            let boss_f = Frame::new(Point3::new(20.0, 20.0, 5.0), z, x).unwrap();
            let cyl = scx_make::cylinder(&boss_f, mm(9.0), mm(10.0), cx)
                .unwrap()
                .body;
            let boss = boolean(&base, &cyl, BooleanOp::Union, cx).unwrap().body;
            let foot = boss
                .edges()
                .find(|e| {
                    edge_middle(&boss, e.id()).is_some_and(|p| {
                        (p.z - 5.0).abs() < 1e-6
                            && (fmath::hypot(p.x - 20.0, p.y - 20.0) - 9.0).abs() < 1e-6
                    })
                })
                .unwrap()
                .id();
            let [s0, s1] = faces_of(&boss, foot)[..] else {
                panic!("foot has two faces");
            };
            let end = Point3::new(29.0, 20.0, 5.0);
            let onward = Vec3::new(0.0, 1.0, 0.0);
            // outward boss along +x: reaches 5 mm past end
            let out = round_reach(&boss, foot, [s0, s1], (end, onward, end, x), 5.0, 1e-5).unwrap();
            assert!((out - 5.0).abs() < 1e-9, "{out}");
            // inward direction (-x): guarded as None
            assert!(
                round_reach(&boss, foot, [s0, s1], (end, onward, end, -x), 5.0, 1e-5).is_none()
            );
            // sloped straight edge: guarded as None
            let wall = scx_make::block(
                &Frame::new(Point3::new(0.0, 0.0, 5.0), z, x).unwrap(),
                [mm(20.0), mm(40.0), mm(10.0)],
                cx,
            )
            .unwrap()
            .body;
            let step = boolean(&base, &wall, BooleanOp::Union, cx).unwrap().body;
            let straight = step
                .edges()
                .find(|e| {
                    edge_middle(&step, e.id())
                        .is_some_and(|p| (p.x - 20.0).abs() < 1e-6 && (p.z - 5.0).abs() < 1e-6)
                })
                .unwrap()
                .id();
            let [f0, f1] = faces_of(&step, straight)[..] else {
                panic!("step edge has two faces");
            };
            let p = Point3::new(20.0, 20.0, 5.0);
            let flat =
                round_reach(&step, straight, [f0, f1], (p, onward, p, x), 5.0, 1e-5).unwrap();
            assert!((flat - 5.0).abs() < 1e-9, "{flat}");
            let sloped = Vec3::from(Vec3::new(0.9, 0.4, 0.0).normalized().unwrap());
            assert!(
                round_reach(&step, straight, [f0, f1], (p, onward, p, sloped), 5.0, 1e-5).is_none()
            );
        });
    }

    /// Which walls are straight in a section square to the edge: flat ones, and a cylinder round its
    /// axis. A groove along the edge and a ball bow out past the box of a blend's face and its edge.
    #[test]
    fn a_wall_that_bows_out_across_its_edge_has_no_box() {
        let mm = Length::from_mm;
        let (disc, rims, ..) = bitten_disc(true);
        assert!(!rims.is_empty() && rims.iter().all(|&e| straight_across(&disc, e)));
        in_cx(|cx| {
            let slab = scx_make::block(&Frame::WORLD, [mm(20.0), mm(20.0), mm(10.0)], cx)
                .unwrap()
                .body;
            assert!(slab.edges().all(|e| straight_across(&slab, e.id())));
            let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
            let along = Frame::new(Point3::new(-1.0, 10.0, 12.0), x, z).unwrap();
            let bar = scx_make::cylinder(&along, mm(5.0), mm(22.0), cx)
                .unwrap()
                .body;
            let ball = scx_make::sphere(
                &Frame::new(Point3::new(10.0, 10.0, 12.0), z, x).unwrap(),
                mm(5.0),
                cx,
            )
            .unwrap()
            .body;
            for (tool, bowed) in [(bar, 2), (ball, 1)] {
                let body = boolean(&slab, &tool, BooleanOp::Subtract, cx).unwrap().body;
                // the ball's seam is no edge to blend: it goes down to the pole
                let on_top = |e: &scx_brep::Edge<'_>| {
                    e.ends().into_iter().all(|v| {
                        body.vertex(v)
                            .is_some_and(|v| (v.point().z - 10.0).abs() < 1e-9)
                    })
                };
                let found: Vec<EdgeId> = body
                    .edges()
                    .filter(|e| on_top(e) && !straight_across(&body, e.id()))
                    .map(scx_brep::Edge::id)
                    .collect();
                // a seam at the rim may part it
                assert!((bowed..=bowed + 1).contains(&found.len()), "{found:?}");
            }
        });
    }

    /// The stop (by address) of the call whose next face read of `edges_through` on the round
    /// over an opening fails with a defect (t2's review 1221zzQW, its fault injection): one
    /// call's own, so the tests running beside it read as they are.
    static INJECT: std::sync::Mutex<usize> = std::sync::Mutex::new(0);

    /// The steps to fail: for the stop (by address) of a call and a kind of step, how many of that kind
    /// go first. One entry a call and kind, so that tests running beside each other keep their own.
    static FAILS: std::sync::Mutex<BTreeMap<(usize, &'static str), usize>> =
        std::sync::Mutex::new(BTreeMap::new());

    /// A step asked to fail ([`fail_after`]). It holds the call's stop, so no other call has its address
    /// meanwhile, and dropping it asks no more.
    #[must_use]
    pub(crate) struct Failing<'a> {
        stop: &'a Stop,
        what: &'static str,
    }

    impl Failing<'_> {
        /// How many steps would still go first, `None` where the step has failed.
        pub(crate) fn left(&self) -> Option<usize> {
            let fails = FAILS.lock().unwrap();
            fails.get(&(key(self.stop), self.what)).copied()
        }

        /// Whether the step was not reached.
        pub(super) fn waits(&self) -> bool {
            self.left().is_some()
        }
    }

    impl Drop for Failing<'_> {
        fn drop(&mut self) {
            if let Ok(mut fails) = FAILS.lock() {
                fails.remove(&(key(self.stop), self.what));
            }
        }
    }

    /// Has the step of kind `what` after `after` more of the call with `stop` fail.
    pub(crate) fn fail_after<'a>(
        stop: &'a Stop,
        (what, after): (&'static str, usize),
    ) -> Failing<'a> {
        let before = FAILS.lock().unwrap().insert((key(stop), what), after);
        assert_eq!(before, None, "{what} is asked to fail already in this call");
        Failing { stop, what }
    }

    /// How many steps of kind `what` the call `f` with `stop` takes.
    pub(crate) fn steps(stop: &Stop, what: &'static str, f: impl FnOnce()) -> usize {
        let count = fail_after(stop, (what, usize::MAX));
        f();
        // a count that is gone is this test's failure, not none left
        usize::MAX - count.left().unwrap()
    }

    /// Whether this step of kind `what` is the one to fail.
    pub(crate) fn fails_here(stop: &Stop, what: &'static str) -> bool {
        let mut fails = FAILS.lock().unwrap();
        let at = (key(stop), what);
        match fails.get_mut(&at) {
            None => false,
            Some(0) => fails.remove(&at).is_some(),
            Some(left) => {
                *left -= 1;
                false
            }
        }
    }

    /// A pyramid of `n` sides, 5 high over a base of radius 1: its spokes and its sides.
    fn pyramid(n: usize) -> (Brep, VertexId, Vec<EdgeId>, Vec<FaceId>) {
        let mut at: Vec<Point3> = (0..n)
            .map(|i| {
                let a = core::f64::consts::TAU * i as f64 / n as f64;
                Point3::new(fmath::cos(a), fmath::sin(a), 0.0)
            })
            .collect();
        at.push(Point3::new(0.0, 0.0, 5.0));
        let mut rings: Vec<Vec<usize>> = (0..n).map(|i| vec![i, (i + 1) % n, n]).collect();
        rings.push((0..n).rev().collect());
        let body = in_cx(|cx| scx_make::polyhedron(&at, &rings, cx).unwrap().body);
        let apex = (body.vertices().find(|v| v.point().z > 4.0)).unwrap().id();
        let spokes = body.vertex(apex).unwrap().edges();
        let spokes: Vec<EdgeId> = spokes.map(scx_brep::Edge::id).collect();
        let sides = body.faces().filter(|f| f.uses().count() == 3);
        let sides: Vec<FaceId> = sides.map(scx_brep::Face::id).collect();
        assert_eq!((spokes.len(), sides.len()), (n, n));
        (body, apex, spokes, sides)
    }

    /// The upright column of a square of `side` at the origin, from the first of `levels` to the second,
    /// on the axes of `frame`, as the opening of the walls `walls`.
    fn square_opening(
        frame: Frame,
        side: f64,
        (levels, cut_levels): ([f64; 2], [Option<f64>; 2]),
        (walls, exits): (Vec<FaceId>, BTreeSet<FaceId>),
        res: Resolution,
    ) -> PastOpening {
        let c = [[0.0, 0.0], [side, 0.0], [side, side], [0.0, side]];
        let at = |i: usize| Point2::new(c[i % 4][0], c[i % 4][1]);
        let ring = (0..4).map(|i| Segment::line(at(i), at(i + 1))).collect();
        let behind = || Support::Behind {
            origin: frame.origin(),
            x: frame.x().into(),
            y: frame.y().into(),
            half: side,
            from: 0.0,
            to: side,
        };
        PastOpening {
            frame,
            profile: Region::new(ring, Vec::new(), res).unwrap(),
            levels,
            cut_levels,
            exits,
            stands: Vec::new(),
            supports: [behind(), behind()],
            lids: Vec::new(),
            either: Vec::new(),
            beyond: frame.origin(),
            tolerance: 1e-6,
            walls,
            both: false,
            caps: Vec::new(),
            rest: Vec::new(),
            gives: Vec::new(),
        }
    }

    /// The look at the blends of a pyramid's spokes, all of which end at one vertex: the edges and fins
    /// round each vertex are read once, whatever the number of picks, and paid for before. The reads are
    /// counted by hand from the pyramid, and grow as the sides do. The work it takes is enough, cold or
    /// warm, one unit less is not, and a stop on the way is heard.
    #[test]
    fn the_blends_round_a_crowded_vertex_are_read_once() {
        let mut last: Option<(usize, u64)> = None;
        for n in [40_usize, 160, 640] {
            let (mut body, apex, spokes, sides) = pyramid(n);
            let doc = Document::default();
            let faces: Vec<NewFace> = (spokes.iter())
                .map(|&e| NewFace {
                    edge: Some(e),
                    adds: true,
                    bounds: None,
                })
                .collect();
            let picks: Vec<(EdgeId, EdgeId)> = spokes.iter().map(|&e| (e, e)).collect();
            let shape = crate::CornerShape::Other;
            let corners = [MadeCorner::new(&body, apex, shape, Vec::new()).unwrap()];
            // no wall anywhere, so that nothing ends a walk early; the spokes all border on exits
            let plan = square_opening(
                Frame::WORLD,
                1.0,
                ([0.0, 1.0], [None, Some(0.5)]),
                (Vec::new(), sides.iter().copied().collect()),
                doc.resolution(),
            );
            let before = Changes::default();
            let look = |body: &Brep, plan: &PastOpening, grant: u64, stop: &Stop| {
                let settings = Settings::new().with_budget(grant);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let mut m = Meter::new(&cx, 0, false, None).unwrap();
                let on = (body, body);
                let found =
                    BlendsRead::of(on, (&before, None), &faces, &mut m, &mut cx).and_then(|read| {
                        let made = (&[][..], &corners[..]);
                        cut_blends_for(on, &read, [&picks, &[]], made, plan, &mut m, &mut cx)
                    });
                (found, m.used())
            };
            body.shed_cells();
            let stop = Stop::new();
            let mut cold = (Ok(CutBlends::default()), 0);
            let read = steps(&stop, "read", || {
                cold = look(&body, &plan, u64::MAX, &stop);
            });
            let (found, work) = cold;
            assert!(!found.unwrap().has_other, "{n}: every spoke is on an exit");
            // at the apex n edges, at each of the n corners of the base 3, and 2 fins at each of them; the
            // corner's walk once more over the n spokes, each of them told by its first fin
            assert_eq!(read, (n + 3 * n) * 3 + 2 * n, "{n}");
            assert!(read as u64 <= work, "{n}: {read} read for {work}");
            if let Some((r, w)) = last.replace((read, work)) {
                assert_eq!(read, 4 * r, "{n}");
                assert!(work <= 4 * w + 16, "{n}: {w} to {work}");
            }
            // warm, then cold again
            for shed in [false, true] {
                if shed {
                    body.shed_cells();
                }
                assert!(matches!(look(&body, &plan, work, &stop), (Ok(_), w) if w == work));
                if shed {
                    body.shed_cells();
                }
                let short = look(&body, &plan, work - 1, &stop).0;
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{n}");
            }
            // stopped before anything is read, in the walk round the picks' ends, and in the corner's
            let pays = steps(&stop, "pay", || drop(look(&body, &plan, u64::MAX, &stop)));
            for at in [0, pays / 2, pays - n] {
                let stop = Stop::new();
                let fails = fail_after(&stop, ("pay", at));
                let (found, used) = look(&body, &plan, u64::MAX, &stop);
                assert!(!fails.waits(), "{n}: payment {at} of {pays}");
                assert!(matches!(found, Err(InsertError::Stopped)), "{n}: {at}");
                assert!(used < work, "{n}: {at}");
            }
            // one side as the wall: every spoke ends at it, and the walks end where that is found
            let walled = PastOpening {
                walls: vec![sides[n / 2]],
                ..plan.clone()
            };
            let fewer = steps(&stop, "read", || {
                look(&body, &walled, u64::MAX, &stop).0.unwrap();
            });
            assert!(fewer <= read, "{n}: {fewer} of {read}");
        }
    }

    /// Shortening one opening's cut, along the axes and turned (where the bodies are moved to be
    /// measured): the work it takes is enough, cold or warm, one unit less is not, and a stop at any
    /// payment is heard. A blend face of the opening's own that reaches further, to 5, moves the end there.
    #[test]
    fn shortening_a_cut_is_paid_for_to_the_unit() {
        let mm = Length::from_mm;
        let axes = [
            (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0)),
        ];
        for (z, x) in axes {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let frame = Frame::new(Point3::new(3.0, -2.0, 1.0), z, x).unwrap();
            let post = |high: f64, cx: &mut Cx<'_>| {
                let size = [mm(2.0), mm(2.0), mm(high)];
                scx_make::block(&frame, size, cx).unwrap().body
            };
            // a post 8 high with a step at 5 on one side: the step's face is a blend of the opening's own
            let beside = Frame::new(frame.origin() + Vec3::from(frame.x()) * 1.0, z, x).unwrap();
            let step = scx_make::block(&beside, [mm(2.0), mm(2.0), mm(5.0)], &mut cx)
                .unwrap()
                .body;
            let tall = post(8.0, &mut cx);
            let out = boolean(&tall, &step, BooleanOp::Union, &mut cx)
                .unwrap()
                .body;
            let tool = scx_make::block(&frame, [mm(4.0), mm(2.0), mm(8.0)], &mut cx)
                .unwrap()
                .body;
            let fills = [post(2.0, &mut cx)];
            let mut taken = boolean(&out, &tool, BooleanOp::Intersect, &mut cx).unwrap();
            let pieces: Vec<RegionId> = taken.body.lumps().collect();
            let height = |p: Point3| (p - frame.origin()).dot(frame.z().into());
            let tops = |b: &Brep, h: f64| -> BTreeSet<FaceId> {
                let level = |f: &scx_brep::Face<'_>| {
                    f.uses()
                        .flat_map(|u| u.edge().ends())
                        .all(|v| (height(b.vertex(v).unwrap().point()) - h).abs() < 1e-6)
                };
                b.faces().filter(level).map(scx_brep::Face::id).collect()
            };
            let plan = square_opening(
                frame,
                2.0,
                ([0.0, 8.0], [None, Some(2.0)]),
                (Vec::new(), BTreeSet::new()),
                doc.resolution(),
            );
            let own = tops(&out, 5.0);
            assert_eq!(own.len(), 1);
            for (extra_own, end) in [(BTreeSet::new(), 2.0), (own, 5.0)] {
                let blends = CutBlends {
                    extra_own,
                    has_other: true,
                };
                let clip = |taken: &Done<NoItems>, fills: &[Brep], grant: u64, stop: &Stop| {
                    let settings = Settings::new().with_budget(grant);
                    let mut scratch = Scratch::new();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                    let mut m = Meter::new(&cx, 0, false, None).unwrap();
                    let mut tool = tool.clone();
                    tool.shed_cells();
                    let own = (&pieces[..], fills);
                    let done =
                        clip_to_blend(taken, own, &plan, &blends, &mut tool, &mut m, &mut cx);
                    (done.map(|d| d.map(|()| tool)), m.used())
                };
                let mut fills = fills.clone();
                let mut shed = |taken: &mut Done<NoItems>| {
                    taken.body.shed_cells();
                    fills[0].shed_cells();
                    fills.clone()
                };
                let fresh = shed(&mut taken);
                let mut free = (Ok(None), 0);
                let pays = steps(&stop, "pay", || {
                    free = clip(&taken, &fresh, u64::MAX, &stop);
                });
                let (cut, work) = free;
                let cut = cut.unwrap().unwrap();
                let high = cut.vertices().map(|v| height(v.point()));
                let high = high.fold(f64::NEG_INFINITY, f64::max);
                assert!(
                    (high - end).abs() < 3e-5,
                    "{z:?}: ends at {high}, not {end}"
                );
                for cold in [false, true] {
                    let fresh = if cold {
                        shed(&mut taken)
                    } else {
                        fresh.clone()
                    };
                    let (done, used) = clip(&taken, &fresh, work, &stop);
                    assert!(done.is_ok(), "{z:?} to {end}, cold {cold}: {work}");
                    assert_eq!(used, work, "{z:?} to {end}, cold {cold}");
                    let fresh = if cold { shed(&mut taken) } else { fresh };
                    let short = clip(&taken, &fresh, work - 1, &stop).0;
                    assert!(
                        matches!(short, Err(ref e) if e.kind() == ErrorKind::Exhausted),
                        "{z:?} to {end}, cold {cold}: one short of {work}"
                    );
                }
                for at in 0..pays {
                    let stop = Stop::new();
                    let fails = fail_after(&stop, ("pay", at));
                    let (done, used) = clip(&taken, &fresh, u64::MAX, &stop);
                    assert!(!fails.waits(), "payment {at} of {pays}");
                    assert!(
                        matches!(done, Err(InsertError::Stopped)),
                        "payment {at} of {pays}"
                    );
                    assert!(used <= work, "payment {at} of {pays}");
                }
            }
        }
    }

    /// The whole call, a window 1 from a room's corner under rounds of 5, along the axes and turned: a grant
    /// of twice its work gives the same body, a quarter of it is exhaustion, and a stop in the walk round
    /// the picks' ends is a stop, not a refusal and not a body with the longer cut.
    #[test]
    fn a_window_near_a_corner_hands_on_a_spent_budget_and_a_stop() {
        let mm = Length::from_mm;
        for deg in [0.0_f64, 37.0] {
            let a = deg.to_radians();
            let (z, x) = (
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
            );
            let y = z.cross(x);
            let at = |p: [f64; 3]| Point3::ORIGIN + x * p[0] + y * p[1] + z * p[2];
            let body = in_cx(|cx| {
                let mut block = |p: [f64; 3], size: [f64; 3]| {
                    let f = Frame::new(at(p), z, x).unwrap();
                    scx_make::block(&f, size.map(mm), cx).unwrap().body
                };
                let solid = block([-25.0, -25.0, 0.0], [50.0, 50.0, 20.0]);
                let hollow = block([-20.0, -20.0, 5.0], [40.0, 40.0, 16.0]);
                let window = block([14.0, 16.0, 5.0], [16.0, 3.0, 1.0]);
                let room = boolean(&solid, &hollow, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
                boolean(&room, &window, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            let feet: Vec<EdgeId> = body
                .edges()
                .filter(|e| {
                    let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
                    let on = |n: Vec3, h: f64| {
                        (ends.iter()).all(|p| ((*p - Point3::ORIGIN).dot(n) - h).abs() < 1e-6)
                    };
                    on(z, 5.0) && (on(x, 20.0) || on(y, 20.0))
                })
                .map(scx_brep::Edge::id)
                .collect();
            // the window's wall in two pieces and the next wall
            assert_eq!(feet.len(), 3, "turned {deg}");
            let ask = BlendAsk {
                edges: feet,
                size: Size::Radius(mm(5.0)),
                section: Section::Circle,
            };
            let doc = Document::default();
            let call = |grant: u64, stop: &Stop| {
                let settings = Settings::new()
                    .with_proofs(Proofs::Sample)
                    .with_budget(grant);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let asks = core::slice::from_ref(&ask);
                crate::blend_step(&body, asks, &BlendOptions::default(), &mut cx)
                    .map(|b| (b.done.report.work, shapes(&b.done.body)))
            };
            let stop = Stop::new();
            let mut free = None;
            let read = steps(&stop, "read", || free = Some(call(u64::MAX, &stop)));
            let (work, whole) = free.unwrap().unwrap();
            assert!(read > 0, "turned {deg}: the walk is made");
            assert_eq!(call(2 * work, &stop).unwrap().1, whole, "turned {deg}");
            let short = call(work / 4, &stop).unwrap_err();
            assert_eq!(
                short.kind(),
                ErrorKind::Exhausted,
                "turned {deg}: {short:?}"
            );
            for at in [0, read / 2, read - 1] {
                let stop = Stop::new();
                let fails = fail_after(&stop, ("read", at));
                let stopped = call(u64::MAX, &stop).unwrap_err();
                assert!(!fails.waits(), "turned {deg}: read {at} of {read}");
                assert_eq!(stopped.kind(), ErrorKind::Cancelled, "turned {deg}: {at}");
            }
        }
    }

    /// A lid with many holes: each of its loops and each face met across them is paid for before it is
    /// looked at. The first one looked for ends the walk, one unit too few exhausts it, and a stop during
    /// it is heard at once.
    #[test]
    fn what_a_lid_borders_on_is_paid_for_as_it_is_read() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let mm = Length::from_mm;
        let mut prices = Vec::new();
        for n in [3_u32, 24] {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let f = Frame::new(Point3::ORIGIN, z, x).unwrap();
            let long = 4.0 * f64::from(n) + 4.0;
            let mut body = scx_make::block(&f, [mm(long), mm(4.0), mm(2.0)], &mut cx)
                .unwrap()
                .body;
            for i in 1..=n {
                let f = Frame::new(Point3::new(4.0 * f64::from(i), 2.0, -1.0), z, x).unwrap();
                let hole = scx_make::cylinder(&f, mm(1.0), mm(4.0), &mut cx)
                    .unwrap()
                    .body;
                body = boolean(&body, &hole, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
            }
            let lid = (body.faces().max_by_key(|f| f.loops().len())).unwrap();
            let loops = lid.loops().len() as u64;
            assert_eq!(loops, u64::from(n) + 1);
            let fins: u64 = (lid.uses().map(|u| u.edge().fins().len() as u64)).sum();
            let (lid, none) = (lid.id(), BTreeSet::new());
            // the answer and what it took, on a grant
            let asked = |on: &BTreeSet<FaceId>, grant: u64| {
                let settings = Settings::new().with_budget(grant);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let mut m = Meter::new(&cx, 0, false, None).unwrap();
                let found = borders_on(&body, lid, on, &mut m, &mut cx);
                (found, m.used())
            };
            let whole = loops + fins;
            assert!(matches!(asked(&none, whole), (Ok(false), w) if w == whole));
            assert!(matches!(
                asked(&none, whole - 1).0,
                Err(InsertError::Exhausted(_))
            ));
            let first = BTreeSet::from([neighbours_of(&body, &[lid])[0]]);
            assert!(matches!(asked(&first, 4), (Ok(true), w) if w < 4));
            let half = fail_after(&stop, ("pay", (whole / 2) as usize));
            let (stopped, paid) = asked(&none, whole);
            assert!(!half.waits());
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
            assert!(paid <= whole / 2, "{paid} of {whole}");
            prices.push(whole);
        }
        // three units a hole, its loop and the two faces at its rim
        assert_eq!(prices[1] - prices[0], 3 * 21, "{prices:?}");
    }

    /// A face that meets a wall of many holes at one of the last uses of that wall's border, on a body
    /// nothing has read yet: the answer takes a few units and leaves the wall's uses unread. Asking for
    /// the use there reads them all, which is what is held here not to happen.
    #[test]
    fn a_large_neighbours_border_is_not_read_for_its_name() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let square = |x: f64, y: f64, long: f64, high: f64| -> Vec<Segment> {
            let p = Point2::new;
            let c = [
                p(x, y),
                p(x + long, y),
                p(x + long, y + high),
                p(x, y + high),
            ];
            (0..4)
                .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                .collect()
        };
        let holes = (0..20)
            .map(|i| square(1.0 + 3.0 * f64::from(i), 1.0, 2.0, 2.0))
            .collect();
        let made = prism(
            &Frame::WORLD,
            square(0.0, 0.0, 62.0, 4.0),
            holes,
            [0.0, 2.0],
            &mut cx,
        );
        let (body, _) = made.unwrap().unwrap().edit().finish(&doc).unwrap();
        let wall = body.faces().max_by_key(|f| f.loops().len()).unwrap();
        let last = wall.uses().last().unwrap();
        assert!(wall.uses().count() > 80);
        let edge = last.edge();
        let beside = edge.fins().find(|f| f.face != wall.id()).unwrap().face;
        // whether the uses of any face have been looked up
        let looked_up = || {
            let said = format!("{body:?}");
            let (yes, no) = (
                said.contains("uses: true, "),
                said.contains("uses: false, "),
            );
            assert_ne!(yes, no);
            yes
        };
        assert!(!looked_up());
        let mut m = Meter::new(&cx, 0, false, None).unwrap();
        let on = BTreeSet::from([wall.id()]);
        assert!(borders_on(&body, beside, &on, &mut m, &mut cx).unwrap());
        assert!(m.used() <= 9, "{}", m.used());
        assert!(!looked_up());
        // the use itself is found by reading them
        assert_eq!(edge.uses().count(), 2);
        assert!(edge.uses().any(|u| u.face().id() == wall.id()));
        assert!(looked_up());
    }

    /// Two calls that count and fail the same kind of step at once each see their own, whichever comes
    /// first, on one thread and on several (t2's review 1393I).
    #[test]
    fn calls_that_overlap_count_and_fail_their_own_steps() {
        let (a, b) = (Stop::new(), Stop::new());
        let counted = steps(&a, "pay", || {
            assert!(!fails_here(&a, "pay"));
            let other = fail_after(&b, ("pay", 1));
            assert!(!fails_here(&a, "pay") && !fails_here(&b, "pay"));
            assert!(other.waits());
            assert!(fails_here(&b, "pay") && !other.waits());
            assert!(!fails_here(&a, "pay") && !fails_here(&a, "make"));
        });
        assert_eq!(counted, 3);
        // asked no more once dropped, reached or not
        drop(fail_after(&b, ("pay", 0)));
        assert!(!fails_here(&b, "pay"));
        let together = std::sync::Barrier::new(8);
        std::thread::scope(|s| {
            for n in 1..=8 {
                let together = &together;
                s.spawn(move || {
                    let stop = Stop::new();
                    for _ in 0..200 {
                        together.wait();
                        let counted = steps(&stop, "pay", || {
                            for _ in 0..n {
                                assert!(!fails_here(&stop, "pay"));
                            }
                        });
                        assert_eq!(counted, n);
                        let step = fail_after(&stop, ("pay", n));
                        assert!((0..n).all(|_| !fails_here(&stop, "pay")));
                        assert!(fails_here(&stop, "pay") && !step.waits());
                    }
                });
            }
        });
    }

    pub(super) fn boolean_defect(body: &Brep) -> scx_boolean::BooleanError {
        scx_boolean::BooleanError::Defect(scx_boolean::BooleanDefect::NoFaceBox {
            operand: scx_brep::Operand::from_raw(0),
            face: body.faces().next().unwrap().id(),
        })
    }

    fn key(stop: &Stop) -> usize {
        std::ptr::from_ref(stop) as usize
    }

    /// `read`, or a surface defect of `face` where one was asked for this call ([`INJECT`]).
    pub(super) fn injected(
        face: FaceId,
        read: Result<bool, scx_bodyq::BodyqError>,
        stop: &Stop,
    ) -> Result<bool, scx_bodyq::BodyqError> {
        let mut armed = INJECT.lock().unwrap();
        if *armed != 0 && *armed == key(stop) {
            *armed = 0;
            return Err(scx_bodyq::BodyqError::Defect(
                scx_bodyq::BodyqDefect::Surface { face },
            ));
        }
        read
    }

    /// t2's review 1221zzQW: a defect in the first face read finding the picked edges again on
    /// the filled disc is the round's answer through the public call, named by the bite's
    /// wall and carrying the read's own defect, though another edge would be found.
    #[test]
    fn a_defect_finding_the_picked_edges_again_is_the_answer() {
        let (body, rims, wall, _) = bitten_disc(false);
        let e = blend_injected(&body, &rims, 99_999_999, true).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Defect);
        assert!(
            matches!(
                &e,
                InsertError::OverOpening { wall: w, cause }
                    if *w == wall && matches!(
                        **cause,
                        crate::insert::OverOpeningWhy::Bodyq(scx_bodyq::BodyqError::Defect(
                            scx_bodyq::BodyqDefect::Surface { .. }
                        ))
                    )
            ),
            "{e:?}"
        );
        // and with no defect, the round
        assert!(blend_under(&body, &rims, 99_999_999).is_ok());
    }

    /// How a read of [`lying_on`] fails.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum Fails {
        /// How far the filled edge is from the piece's middle: not supported.
        Near,
        /// The same read, with a defect.
        NearDefect,
        /// Whether the filled edge runs along the piece there.
        Along,
    }

    /// A failure asked of one call's reads of the pieces nobody picked (t2's review 1288D), as
    /// [`INJECT`] is one call's own.
    #[derive(Debug, Clone, Copy)]
    struct Unread {
        /// The call's stop ([`key`]).
        call: usize,
        /// The read that fails, for a filled edge a piece lies near.
        which: Fails,
        /// How often it failed.
        failed: usize,
    }

    static UNREAD: std::sync::Mutex<Option<Unread>> = std::sync::Mutex::new(None);

    /// `read`, how far edge `e` of `body` is from a piece's middle, or its failure where [`UNREAD`] asks for
    /// one and it is within `tol`.
    pub(super) fn unread_near(
        (body, e, tol): (&Brep, EdgeId, f64),
        stop: &Stop,
        read: Result<Option<scx_bodyq::Nearest>, scx_bodyq::BodyqError>,
    ) -> Result<Option<scx_bodyq::Nearest>, scx_bodyq::BodyqError> {
        let mut asked = UNREAD.lock().unwrap();
        let Some(u) = asked.as_mut().filter(|u| u.call == key(stop)) else {
            return read;
        };
        if !matches!(&read, Ok(Some(n)) if n.distance.mm() <= tol) {
            return read;
        }
        let e = match u.which {
            Fails::Along => return read,
            Fails::Near => scx_bodyq::BodyqError::Unsupported(scx_bodyq::BodyqUnsupported::Nurbs {
                at: Entity::Edge(e),
            }),
            Fails::NearDefect => scx_bodyq::BodyqError::Defect(scx_bodyq::BodyqDefect::Surface {
                face: faces_of(body, e)[0],
            }),
        };
        u.failed += 1;
        Err(e)
    }

    /// `read`, or `None` where [`UNREAD`] asks for that failure.
    pub(super) fn unread_along(stop: &Stop, read: Option<bool>) -> Option<bool> {
        let mut asked = UNREAD.lock().unwrap();
        match asked.as_mut() {
            Some(u) if u.call == key(stop) && u.which == Fails::Along => {
                u.failed += 1;
                None
            }
            _ => read,
        }
    }

    /// The lab's disc (R 50, h 20) less two bites of radius 10, 23 degrees apart: the sliver
    /// between them is a body of its own. And its top rim but the sliver's, in `pieces` edges.
    fn sliver_disc(pieces: u32) -> (Brep, Vec<EdgeId>) {
        let mm = Length::from_mm;
        let at = |x: f64, y: f64, z: f64| {
            Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap()
        };
        let rims = |body: &Brep| -> Vec<EdgeId> {
            body.edges()
                .map(scx_brep::Edge::id)
                .filter(|&e| {
                    let m = edge_middle(body, e).unwrap();
                    (m.z - 20.0).abs() < 1e-6 && (fmath::hypot(m.x, m.y) - 50.0).abs() < 1e-6
                })
                .collect()
        };
        let length = |body: &Brep, e: EdgeId| {
            let [a, b] = body.edge(e).unwrap().ends();
            let p = |v| body.vertex(v).unwrap().point();
            p(a).distance(p(b))
        };
        in_cx(|cx| {
            let tall = scx_make::cylinder(&at(0.0, 0.0, 0.0), mm(50.0), mm(40.0), cx).unwrap();
            let slab = scx_make::block(&at(-100.0, -100.0, -1.0), [200.0, 200.0, 21.0].map(mm), cx);
            let slab = slab.unwrap().body;
            let mut body = boolean(&tall.body, &slab, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            for a in [-85.0_f64, -62.0] {
                let a = a.to_radians();
                let axis = at(50.0 * fmath::cos(a), 50.0 * fmath::sin(a), -1.0);
                let bite = scx_make::cylinder(&axis, mm(10.0), mm(22.0), cx)
                    .unwrap()
                    .body;
                body = boolean(&body, &bite, BooleanOp::Subtract, cx).unwrap().body;
            }
            let sliver = rims(&body)
                .into_iter()
                .find(|&e| length(&body, e) < 2.0)
                .unwrap();
            for left in (2..=pieces).rev() {
                // the piece the last cut left longest, parted where one share of it ends
                let e = rims(&body)
                    .into_iter()
                    .filter(|&e| e != sliver)
                    .max_by(|&a, &b| {
                        let turn = |e| match body.edge(e).unwrap().shape() {
                            EdgeShape::Curve { interval, .. } => interval.length(),
                            EdgeShape::Collapsed => 0.0,
                        };
                        turn(a).total_cmp(&turn(b))
                    })
                    .unwrap();
                let EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape() else {
                    panic!("the rim is a curve");
                };
                let t = interval.evaluate(1.0 / f64::from(left));
                body = scx_local::split_edge(&body, e, t, cx).unwrap().done.body;
            }
            let rest: Vec<EdgeId> = rims(&body).into_iter().filter(|&e| e != sliver).collect();
            assert_eq!(rest.len(), pieces as usize);
            (body, rest)
        })
    }

    /// t2's review 1288D: the sliver between two bites not picked, and the one filled rim edge
    /// it lies on not readable where it is looked for. Not known is not clear: the refusal
    /// stands, whichever read fails, also where the rest of the rim is in three edges and
    /// another of them is read not to hold it; a read's defect is the answer. Read, the sliver
    /// is named (row PF8589).
    #[test]
    fn an_unread_edge_does_not_clear_an_unpicked_piece() {
        for pieces in [1, 3] {
            let (body, rest) = sliver_disc(pieces);
            let reads = [Fails::Near, Fails::Along, Fails::NearDefect].map(Some);
            for which in reads.into_iter().chain([None]) {
                let (made, failed) = in_cx(|cx| {
                    *UNREAD.lock().unwrap() = which.map(|which| Unread {
                        call: key(cx.stop),
                        which,
                        failed: 0,
                    });
                    let ask = BlendAsk {
                        edges: rest.clone(),
                        size: Size::Radius(Length::from_mm(12.0)),
                        section: Section::Circle,
                    };
                    let made = crate::blend_step(&body, &[ask], &BlendOptions::default(), cx)
                        .map(|b| b.done.body.faces().len());
                    let failed = UNREAD.lock().unwrap().take().map_or(0, |u| u.failed);
                    (made, failed)
                });
                assert_eq!(failed > 0, which.is_some(), "{pieces} {which:?}: {failed}");
                let as_expected = match which {
                    None => matches!(
                        &made,
                        Err(InsertError::RunsIntoUnpicked { edge, unpicked, .. })
                            if rest.contains(edge) && !rest.contains(unpicked)
                    ),
                    Some(Fails::NearDefect) => matches!(
                        &made,
                        Err(e @ InsertError::OverOpening { .. }) if e.kind() == ErrorKind::Defect
                    ),
                    Some(Fails::Near | Fails::Along) => matches!(
                        made,
                        Err(InsertError::Geom {
                            cause: crate::GeomError::PassesOverEndFace { .. },
                            ..
                        })
                    ),
                };
                assert!(as_expected, "{pieces} {which:?}: {made:?}");
            }
        }
    }

    /// The sharp sheet's cusp heal under `limit` (Sample), `whole` as on the round over an
    /// opening.
    fn healed_under(b: &Brep, limit: u64, whole: bool) -> Result<Heal, InsertError> {
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        cusps_healed(b, whole, &mut cx)
    }

    /// t2's review 1221zzQW on the sharp sheet: on the round over an opening the cusp heal's
    /// reading and the repair it selects finish, or the call is exhausted, at every limit; an
    /// edge whose shape test spent its share (t2's limit 10) is exhaustion, never a heal
    /// passed over. Elsewhere (the PF5686 policy) that heal is passed over as before.
    #[test]
    fn a_heal_cut_short_by_the_budget_is_exhaustion() {
        let b = sharp_end_sheet();
        assert!(healed_under(&b, 1_000_000, true).unwrap().done.is_some());
        assert!(matches!(
            healed_under(&b, 10, true),
            Err(InsertError::Exhausted(_))
        ));
        assert!(healed_under(&b, 10, false).unwrap().done.is_none());
        for limit in 0..=400 {
            match healed_under(&b, limit, true) {
                Ok(heal) => {
                    assert!(heal.done.is_some(), "{limit}: passed over");
                    assert!(heal.work <= limit, "{limit}: {}", heal.work);
                }
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}"),
            }
        }
        // a check the heal asks runs out at some limit, and the heal says so
        let found = in_cx(|cx| scx_check::shapes(&b, &[], cx).unwrap());
        let spent = (0..=400).any(|limit| {
            let doc = Document::with_resolution(b.resolution());
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            matches!(heal_cusps_kept(&b, &found, &mut cx), Ok(h) if h.spent)
        });
        assert!(spent, "no limit spends a check of the heal");
    }

    /// t2's review 1221zzRD: on the sharp sheet whose edge 1 is a 128-span cubic, the heal's
    /// 3D edit is followed by a reading of every edge again (before the 2D edits); where edge 1
    /// spends its share there (t2's limits 3,137 and 3,136) the heal is exhausted on the round
    /// over an opening, never kept the cheaper; a generous limit keeps it, and every limit
    /// keeps it within the limit or is exhausted.
    #[test]
    fn a_rescan_cut_short_by_the_budget_is_exhaustion() {
        let b = cubic_sheet_knotted([[0., 0.], [5., 0.], [10., 0.], [10., 0.01]], true);
        let full = healed_under(&b, 1_000_000, true).unwrap();
        assert!(full.done.is_some());
        for limit in [3_137, 3_136] {
            assert!(
                matches!(
                    healed_under(&b, limit, true),
                    Err(InsertError::Exhausted(_))
                ),
                "{limit}"
            );
        }
        for limit in (full.work.saturating_sub(64)..=full.work + 1).chain([full.work / 2, 0]) {
            match healed_under(&b, limit, true) {
                Ok(heal) => {
                    assert!(heal.done.is_some(), "{limit}: passed over");
                    assert!(heal.work <= limit, "{limit}: {}", heal.work);
                }
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}"),
            }
        }
    }

    /// A prism of `n` sides, its sides parted at half its height, and the parting's changes.
    fn parted_prism(n: u32) -> (Brep, Changes) {
        in_cx(|cx| {
            let corner = |k: u32| {
                let turn = core::f64::consts::TAU * (f64::from(k) + 0.25) / f64::from(n);
                let (s, c) = fmath::sin_cos(turn);
                Point2::new(20.0 * c, 20.0 * s)
            };
            let sides = (0..n)
                .map(|k| Segment::line(corner(k), corner((k + 1) % n)))
                .collect();
            let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let span = Span::new(Length::ZERO, Length::from_mm(10.0));
            let prism = scx_make::extrude(&region, &frame, span, cx).unwrap().body;
            let walls: Vec<FaceId> = (prism.faces())
                .filter(|f| {
                    f.bounding_box()
                        .is_some_and(|b| b.max().z - b.min().z > 9.0)
                })
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(walls.len(), n as usize);
            let half = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
            let half = Surface::Plane(Plane::new(half));
            let done =
                scx_boolean::split_faces(&prism, &walls, &[Tool::Surface(&half)], cx).unwrap();
            assert_eq!(done.body.faces().count(), 2 * n as usize + 2);
            (done.body, done.changes)
        })
    }

    /// Of many lines level with a fill's end, those the route made within the fill's column go, each once
    /// however many columns hold it, and the others stay; with none its own all stay, and there is no body.
    /// Each walk is paid for, that which finds nothing too, and short of it or stopped at any payment the
    /// route ends there.
    #[test]
    fn the_ends_of_fills_are_taken_out_in_paid_steps() {
        let (body, changes) = parted_prism(96);
        let column = in_cx(|cx| {
            let at = Frame::new(Point3::new(0.0, -30.0, 1.0), Vec3::Z, Vec3::X).unwrap();
            let size = [30.0, 60.0, 5.0].map(Length::from_mm);
            scx_make::block(&at, size, cx).unwrap().body
        });
        let plane = [(Point3::new(0.0, 0.0, 5.0), Vec3::Z)];
        let above = [(Point3::new(0.0, 0.0, 6.0), Vec3::Z)];
        // the last cap has none of the lines, and the one before only lines that are held already
        let caps = [
            (&plane[..], &column),
            (&plane[..], &column),
            (&above[..], &column),
        ];
        let within = (body.edges().map(scx_brep::Edge::id))
            .filter_map(|e| edge_middle(&body, e))
            .filter(|p| (p.z - 5.0).abs() < 1e-9 && p.x > 0.0)
            .count();
        assert!((44..52).contains(&within), "{within}");
        // the route on the budget `limit`, stopped at its payment `stop_at`
        let run_on = |body: &Brep, changes: &Changes, limit: u64, stop_at: Option<usize>| {
            let doc = Document::default();
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut m = Meter::new(cx, 0, false, None).unwrap();
            let step = stop_at.map(|k| fail_after(&stop, ("pay", k)));
            let got = composed(changes, None, body, &mut m, cx).and_then(|so_far| {
                caps_merged(body, &caps, &so_far, &Gone::default(), 1e-6, &mut m, cx)
            });
            let not_reached = step.is_some_and(|s| s.waits());
            (got, m.used(), not_reached)
        };
        let run = |changes: &Changes, limit, stop_at| run_on(&body, changes, limit, stop_at);
        let (merged, used, _) = run(&changes, 1_000_000_000, None);
        let (merged, _) = merged.unwrap().unwrap();
        assert_eq!(merged.faces().count(), body.faces().count() - within);
        let slots = (body.edge_slots() * caps.len()) as u64;
        assert!(used > slots, "{used} for {slots}");
        // every line the part's own: nothing merges, and the walks are paid for all the same
        let (none, own, _) = run(&Changes::default(), 1_000_000_000, None);
        assert!(none.unwrap().is_none());
        assert!((slots..used).contains(&own), "{own} for {slots}");
        // the slots of the lines taken out are walked and paid for too
        assert!(merged.edges().count() + within <= merged.edge_slots());
        let (none, holes, _) = run_on(&merged, &Changes::default(), 1_000_000_000, None);
        assert!(none.unwrap().is_none());
        assert!(
            holes >= (merged.edge_slots() * caps.len()) as u64,
            "{holes}"
        );
        for (changes, all) in [(&changes, used), (&Changes::default(), own)] {
            assert!(run(changes, all, None).0.is_ok());
            for limit in (0..12).map(|k| all * k / 12).chain([all - 1]) {
                let short = run(changes, limit, None).0;
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
            }
            for k in 0.. {
                let (got, _, not_reached) = run(changes, 1_000_000_000, Some(k));
                if not_reached {
                    // with nothing to merge: one for each kind of the history, and each walk's blocks
                    let walks = caps.len() * body.edge_slots().div_ceil(SLOTS);
                    assert!(walks > caps.len() && k >= 3 + walks, "{k} payments");
                    assert!(all != own || k == 3 + walks, "{k} payments");
                    break;
                }
                assert!(matches!(got, Err(InsertError::Stopped)), "{k}");
            }
        }
    }

    /// What comes back as an operand is named as the part's own: the pieces of parted walls as the walls, a
    /// face that took others in as all of them, what is no part of it as new. Every entry is paid for, in
    /// proportion to their number; a unit short, or stopped at any payment, the naming ends there.
    #[test]
    fn what_is_put_back_gets_the_parts_own_names_in_paid_steps() {
        use scx_brep::{Merge, Operand, Origins};
        let run = |(body, whole): &(Brep, Changes), limit: u64, stop_at: Option<usize>| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut m = Meter::new(cx, 0, false, None).unwrap();
            let step = stop_at.map(|k| fail_after(&stop, ("pay", k)));
            // every new face is one of the operand's
            let mut joined = whole.clone();
            for (f, from) in &mut joined.faces.created {
                *from = Origins::new(vec![Origin::Operand(Operand::from_raw(1), (*f).into())]);
            }
            let got = put_back::Names::of(whole, &mut m, cx)
                .and_then(|names| names.mark(joined, &mut m, cx))
                .and_then(|marked| put_back::named(marked, body, &mut m, cx));
            (got, m.used(), step.is_some_and(|s| s.waits()))
        };
        let (few, many) = (parted_prism(24), parted_prism(96));
        let (got, used, _) = run(&many, 1_000_000_000, None);
        assert_eq!(got.unwrap().faces.created, many.1.faces.created);
        let (_, less, _) = run(&few, 1_000_000_000, None);
        assert!((3 * less..=5 * less).contains(&used), "{less} and {used}");
        assert!(run(&many, used, None).0.is_ok());
        for limit in (0..12).map(|k| used * k / 12).chain([used - 1]) {
            let short = run(&many, limit, None).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
        }
        for k in 0.. {
            let (got, _, not_reached) = run(&few, 1_000_000_000, Some(k));
            if not_reached {
                break;
            }
            assert!(matches!(got, Err(InsertError::Stopped)), "{k}");
        }
        // a face that took two in, and one of no part
        let id = FaceId::from_raw;
        let mut whole = Changes::default();
        whole.faces.merged = vec![Merge {
            survivor: id(0),
            absorbed: vec![id(1)],
            taken: vec![Origin::Face(id(2))],
        }];
        whole.faces.created = vec![(id(7), Origins::new(vec![Origin::Free]))];
        let mut joined = Changes::default();
        joined.faces.created = [0, 7, 3]
            .map(|f| Origin::Operand(Operand::from_raw(1), id(f).into()))
            .into_iter()
            .zip(8..)
            .map(|(o, f)| (id(f), Origins::new(vec![o])))
            .collect();
        let got = in_cx(|cx| {
            let mut m = Meter::new(cx, 0, false, None).unwrap();
            let names = put_back::Names::of(&whole, &mut m, cx).unwrap();
            let marked = names.mark(joined, &mut m, cx).unwrap();
            put_back::named(marked, &few.0, &mut m, cx).unwrap()
        });
        let from = |f: u32| got.faces.origins(id(f)).unwrap().as_slice().to_vec();
        assert_eq!(from(8), [0, 1, 2].map(|f| Origin::Face(id(f))));
        assert_eq!(from(9), [Origin::Free]);
        assert_eq!(from(10), [Origin::Face(id(3))]);
    }

    /// Histories are paid for by every entry and all it names, as often as it is read: 50 edges the second makes
    /// of one that the first made of 5000. A short balance ends that anywhere, one unit short too, and a stop at
    /// any payment, the last too.
    #[test]
    fn composing_the_histories_is_paid_for_before_it() {
        use scx_brep::Origins;
        let body = in_cx(|cx| {
            scx_make::block(&Frame::WORLD, [1.0; 3].map(Length::from_mm), cx)
                .unwrap()
                .body
        });
        let id = EdgeId::from_raw;
        let (origins, times) = (5000, 50);
        let mut first = Changes::default();
        let many = (0..origins).map(|k| Origin::Edge(id(k))).collect();
        first.edges.created.push((id(6000), Origins::new(many)));
        let mut next = Changes::default();
        next.edges.created = (0..times)
            .map(|k| (id(7000 + k), Origins::new(vec![Origin::Edge(id(6000))])))
            .collect();
        next.edges.removed.push(id(6000));
        let run = |limit: u64, stop_at: Option<usize>| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut m = Meter::new(cx, 0, false, None).unwrap();
            let step = stop_at.map(|k| fail_after(&stop, ("pay", k)));
            let got = composed(&first, Some(&next), &body, &mut m, cx);
            (got, m.used(), step.is_some_and(|s| s.waits()))
        };
        let (got, used, _) = run(u64::MAX, None);
        let got = got.unwrap();
        let named = (got.edges.created.iter()).map(|(_, os)| os.as_slice().len() as u64);
        let named: u64 = named.sum();
        assert_eq!(named, u64::from(origins * times));
        assert!(used > named, "{used} for {named}");
        assert_eq!(run(used, None).0.unwrap(), got);
        for limit in (0..12).map(|k| used * k / 12).chain([used - 1]) {
            let short = run(limit, None).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
        }
        // how many payments there are, the last of them the first that a stop is not late for
        let (mut heard, mut late) = (0, 1 << 20);
        assert!(run(u64::MAX, Some(late)).2);
        while late - heard > 1 {
            let k = usize::midpoint(heard, late);
            let (got, _, not_reached) = run(u64::MAX, Some(k));
            if not_reached {
                assert!(got.is_ok(), "{k}");
                late = k;
            } else {
                assert!(matches!(got, Err(InsertError::Stopped)), "{k}");
                heard = k;
            }
        }
        // no payment is for more than a block
        assert!(late as u64 >= used / 1024, "{late} for {used}");
    }
}
