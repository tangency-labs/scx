// Written for solidcorex. Apache-2.0.
//! The Setback's geometry (row `BL14a`; research 80 §5.6, F15): the hole a setback corner
//! leaves, and the search for the least scale of its setbacks at which a property holds.
//!
//! **The hole.** Where every edge at a vertex is rounded by a ball's circular round between
//! planes and each round stops at its setback ([`setbacks`]), the rounds and faces leave a
//! hole bounded by `2n` curves in one loop: each round's end section, the circular arc of
//! its ball between its two rail ends, and on each face a spring curve from one round's
//! rail end to the next one's ([`setback_hole`]).
//!
//! - A **section** is the circle of the round's radius about its ball's centre in the plane
//!   normal to the edge at the setback, the short arc between the rail ends (it faces the
//!   edge). The centre is where the two lines through the rail ends normal to their faces
//!   meet in that plane, so it is the same for a convex and a concave round. A round of a
//!   chord width is a ball's round too, its section found the same way. A **chord**
//!   section (a chamfer's, or any chord section's of a constant size; row `BL14g`) is the
//!   straight line between its rail ends, in the same plane ([`SectionForm::Chord`]).
//! - A **spring** is the parabola `B(u) = (1-u)² P + 2u(1-u) X + u² Q` on the face, from
//!   `P`, round `i`'s rail end, to `Q`, round `j`'s, with `X` where the two rails' lines
//!   cross. It lies on the face, is tangent to both rails at their ends (G1: its end
//!   tangents are along `X - P` and `Q - X`, the rails), and lies inside the triangle
//!   `P X Q`. Its base point is its middle, `(P + 2X + Q) / 4`, where the fill's sides
//!   split it in two. It is returned as an exact [`Parabola`] over its parameter interval.
//!   `X` lies before both rail ends exactly where both setbacks pass the least on that face;
//!   at the least the spring has no room ([`HoleError::Pinched`]).
//!
//! **The scale search.** [`search_scale`] finds, on a grid of scales ([`ScaleGrid`], by
//! default thousandths in `[1, 2]`), the least scale at which a predicate holds, testing
//! the grid's first scale, its last, and bisecting between: at most `2 + ⌈log₂ n⌉` tests
//! for `n` steps. Bisection finds the least scale only if the predicate is monotone (once it
//! holds, it holds at every larger scale). The caller says which with a [`Monotone`]:
//! [`Monotone::unproven`] for any predicate, and a proved one only from this crate, with
//! its argument. A search on an unproven predicate answers [`ScaleClaim::Unproven`]: the
//! scale holds and its grid neighbour below fails, both tested, and nothing between is
//! claimed (research 61 F15: the pin's search is "monotonicity checked, not proved").
//! [`open_scale`] is the proved one built here: the least scale at which every spring has
//! room, monotone because each spring's room grows linearly with the scale.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Circle, Curve, Line, Parabola};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::corner::curved::{CurvedCorner, FaceShape, curved_setbacks};
use crate::corner::{BlendOptions, EdgeSetback, SetBack, SetbackError, ask_of, setbacks};

pub(crate) mod piece;
pub(crate) mod spring_on;

use crate::{BlendAsk, Corner, CornerKind, JoinKind, Plan, Size};
use spring_on::spring_on;
pub use spring_on::{CurvedFace, SpringWhy};

/// One round's end section at a setback corner: the arc of its ball, or a chamfer's chord,
/// between its rail ends (row `BL14g` the chord).
#[derive(Debug, Clone, PartialEq)]
pub struct HoleSection {
    /// The round's edge.
    pub edge: EdgeId,
    /// What the section is.
    pub form: SectionForm,
    /// The section in the plane normal to the edge at the setback: a [`Curve::Circle`] for
    /// an arc, a [`Curve::Line`] for a chord.
    pub curve: Curve,
    /// The curve's parameter interval, from `ends[0]` to `ends[1]`; an arc's shorter than
    /// `π`, a chord's its length.
    pub over: Extent1d,
    /// The section's ends, the rail ends: on the face shared with the round before in the
    /// loop, then on the face shared with the round after.
    pub ends: [Point3; 2],
    /// The faces of `ends`, in the same order.
    pub faces: [FaceId; 2],
    /// The unit direction of the edge away from the vertex: the section plane's normal.
    pub along: Vec3,
}

/// What a [`HoleSection`] is.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SectionForm {
    /// A ball's circular arc: the round's section is a circle (of a radius or a chord
    /// width), the arc's ball found from its rail ends.
    Arc {
        /// The ball's centre.
        centre: Point3,
        /// The ball's radius.
        radius: Length,
    },
    /// A chamfer's (or any chord section's) straight chord between the rail ends; the
    /// chamfer's plane holds it and the edge's direction.
    Chord {
        /// The unit normal of the chamfer's plane.
        normal: Vec3,
    },
    /// A rolling-ball law round's parallel between planes (row `PF1244`,
    /// [`crate::law_hole`]): the circle its cone, of the unit `axis` through `origin`, of
    /// radius `radius + slope h` at `h` along the axis, touches its end ball along. The
    /// section's plane is square to the axis, not to the edge.
    Cone {
        /// The parallel's centre, on the axis.
        origin: Point3,
        /// The cone's unit axis, away from the vertex.
        axis: Vec3,
        /// The parallel's radius.
        radius: f64,
        /// The cone's change of radius per unit along the axis.
        slope: f64,
    },
}

impl HoleSection {
    /// The plane the section lies in, normal to the edge at the setback: a point of it and
    /// its unit normal.
    #[must_use]
    pub fn plane(&self) -> (Point3, Vec3) {
        match &self.curve {
            Curve::Circle(c) => (c.frame().origin(), c.frame().z().as_vec()),
            _ => (self.ends[0], self.along),
        }
    }

    /// The ball's radius, or for a chord its half length, or for a law round's parallel its
    /// radius: the section's size.
    #[must_use]
    pub fn size(&self) -> Length {
        match self.form {
            SectionForm::Arc { radius, .. } => radius,
            SectionForm::Cone { radius, .. } => Length::from_mm(radius),
            SectionForm::Chord { .. } => {
                Length::from_mm(0.5 * (self.ends[1] - self.ends[0]).length())
            }
        }
    }
}

/// The spring curve on the face (or the two coplanar faces) between two rounds' rail ends
/// at a setback corner.
#[derive(Debug, Clone, PartialEq)]
pub struct Spring {
    /// The face of each half (from `ends[0]` to the base point, then on to `ends[1]`): the
    /// same face, but at a join whose face is split at a seam through the base point
    /// (row `BL14e`), the face on each side of it.
    pub faces: [FaceId; 2],
    /// The round it leaves.
    pub from: EdgeId,
    /// The round it reaches.
    pub to: EdgeId,
    /// The curve: a [`Curve::Parabola`] where the rails cross, a cubic [`Curve::Nurbs`]
    /// where they run parallel, a creased quadratic [`Curve::Nurbs`] across a sharp edge
    /// ([`SpringForm`]).
    pub curve: Curve,
    /// Its parameter interval, from `ends[0]` to `ends[1]`.
    pub over: Extent1d,
    /// Its ends: `from`'s rail end, then `to`'s.
    pub ends: [Point3; 2],
    /// Its form, with its inner Bezier control points.
    pub form: SpringForm,
    /// The base point, where the fill's sides split it: its middle.
    pub base: Point3,
    /// The base point's parameter, inside `over`.
    pub base_at: f64,
}

/// What a [`Spring`] is, as a Bezier from `ends[0]` to `ends[1]` over `[0, 1]`.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SpringForm {
    /// The parabola `P, X, Q` (module docs), `X` where the two rails' lines cross.
    Parabola {
        /// The rails' crossing.
        crossing: Point3,
    },
    /// Between parallel rails (a join of unequal rounds, row `BL14e`), or the rail-rail
    /// interpolation's cubic Hermite between law rounds' rails (row `PF1244`,
    /// [`crate::law_hole`]): a cubic Bezier `P, inner[0], inner[1], Q` tangent to each rail
    /// at its end. Between parallel rails it is
    /// `P, P + (L/3) d, Q - (L/3) d, Q`, `d` the edges' direction from `P`'s round to `Q`'s
    /// and `L` the distance along it, tangent to each rail at its end; its middle is the
    /// middle of `P Q`. Across a seam with unequal setbacks (row `BL14f`) both inner points
    /// move along `d` by one amount so the middle is on the seam.
    Cubic {
        /// The two inner control points.
        inner: [Point3; 2],
    },
    /// Across a sharp edge between two rounds (rows `BL14f`, `PF5177`): two parabolas joined
    /// at `at` on the edge, the degree-2 B-spline `P, inner[0], at, inner[1], Q` on knots
    /// `0, 0, 0, ½, ½, 1, 1, 1`. Each half lies on its own face, tangent to its rail at the
    /// rail end; `inner[k]` is where its rail's line meets the edge, so each half is tangent
    /// to the edge at `at` and the two meet there in a cusp. The fill takes each half as a
    /// side of its own, tangent to its own face ([`crate::fill`]): the sharp edge ends at
    /// `at` and fades into the fill, which is G1 to both faces up to that point (row
    /// `PF5177`, ruled 12-17: no crease at the corner).
    Crease {
        /// The two inner control points, where the rails' lines meet the sharp edge.
        inner: [Point3; 2],
        /// The point on the sharp edge, the spring's middle.
        at: Point3,
        /// The unit normal of the mitre plane through the edge, halfway between the faces.
        normal: Vec3,
    },
    /// On a cylinder, a cone or a sphere (#2343, [`spring_on`](mod@spring_on)): the parabola
    /// between the rails' tangents in the face's rational parameter plane, mapped up onto
    /// the face, a rational Bezier of degree 4 (6 on a cone) exactly on it and tangent to
    /// both rails at their ends.
    Curved {
        /// The face's surface.
        face: CurvedFace,
    },
    /// The rail-rail interpolation's circular arc (row `PF1244`, [`crate::law_hole`], the
    /// pin's `interpolate_endpts_and_tangents` where the rails' tangent lines meet as far
    /// from both ends): the rational quadratic `P, X, Q` with middle weight `weight`, the
    /// cosine of the angle each rail makes with the chord `P Q`.
    Arc {
        /// The rails' tangent lines' crossing.
        crossing: Point3,
        /// The middle control point's weight.
        weight: f64,
    },
    /// Between two law rounds whose rails both end at their crossing on the face (row
    /// `PF1244`): no spring, the hole's sections meet there; the curve is the point, a line
    /// over a zero interval, and the fill takes no side for it.
    Point,
}

impl Spring {
    /// The spring's control points, from `ends[0]` to `ends[1]`: its Bezier's, or for a
    /// [`SpringForm::Crease`] its B-spline's.
    #[must_use]
    pub fn controls(&self) -> Vec<Point3> {
        let [p, q] = self.ends;
        match self.form {
            SpringForm::Parabola { crossing } | SpringForm::Arc { crossing, .. } => {
                vec![p, crossing, q]
            }
            SpringForm::Cubic { inner: [a, b] } => vec![p, a, b, q],
            SpringForm::Crease {
                inner: [a, b], at, ..
            } => vec![p, a, at, b, q],
            SpringForm::Point => vec![p],
            SpringForm::Curved { .. } => match &self.curve {
                Curve::Nurbs(c) => c.points().iter().map(|&x| Point3::from_array(x)).collect(),
                _ => vec![p, q],
            },
        }
    }

    /// The weights of [`Self::controls`]: `None` where the Bezier is polynomial (every form
    /// but [`SpringForm::Arc`] and [`SpringForm::Curved`]).
    #[must_use]
    pub fn weights(&self) -> Option<Vec<f64>> {
        match self.form {
            SpringForm::Arc { weight, .. } => Some(vec![1.0, weight, 1.0]),
            SpringForm::Curved { .. } => match &self.curve {
                Curve::Nurbs(c) => c.weights().map(<[f64]>::to_vec),
                _ => None,
            },
            _ => None,
        }
    }
}

/// The hole a setback corner leaves ([`setback_hole`]): `2n` curves in one loop, each
/// round's section followed by the spring on the face it shares with the next round.
#[derive(Debug, Clone, PartialEq)]
pub struct SetbackHole {
    /// The corner's vertex.
    pub vertex: VertexId,
    /// Each round's setback, in loop order.
    pub setbacks: Vec<EdgeSetback>,
    /// Each round's section, in loop order.
    pub sections: Vec<HoleSection>,
    /// The spring after each section, from its round to the next one's.
    pub springs: Vec<Spring>,
}

/// Why [`setback_hole`] gives no hole.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum HoleError {
    /// The setbacks have no closed form ([`setbacks`]).
    Setback(SetbackError),
    /// An edge at the vertex is not rounded and the hole does not cross it: anywhere but
    /// the one sharp edge at a turn of two rounds (row `BL14g`).
    SharpEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// A round's section is neither a ball's arc nor a chord: a law size, a conic, or a Gⁿ
    /// section outside the G2 fill (row `BL14g`).
    NotCircle {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The faces about the vertex do not close in one loop through its rounds.
    NoLoop {
        /// The vertex.
        vertex: VertexId,
    },
    /// A round's section has no ball: the lines normal to its faces through its rail ends
    /// do not meet at one distance.
    NoCentre {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The rails' lines on a face cross at or past a rail end: a setback is at the least on
    /// that face, so the spring has no room.
    Pinched {
        /// The face.
        face: FaceId,
    },
    /// No spring is made on a curved face between its rails' ends (the pin's refusals of
    /// `spring_curve`, #2343).
    Spring {
        /// The face.
        face: FaceId,
        /// Why.
        why: SpringWhy,
    },
    /// At a join of unequal rounds, an edge not asked is no seam the spring crosses at its
    /// middle: a line from the vertex between two coplanar faces, square to the rounds, with
    /// the rounds' setbacks within a ratio of 3 (row `BL14g`).
    Seam {
        /// The edge.
        edge: EdgeId,
    },
    /// At the pin's convex N x N corner of more than four rounds (row `PF5933`): the round's
    /// rails cross the rails beside it at different distances along its edge (drafted
    /// faces), so its end between the two crossings is no section of it, which this hole
    /// does not take.
    RibOffSection {
        /// The round's edge.
        edge: EdgeId,
    },
}

impl HoleError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Setback(cause) => cause.kind(),
            _ => ErrorKind::Unsupported,
        }
    }

    /// The row that builds what is refused, where it is a row's.
    #[must_use]
    pub const fn row(&self) -> Option<&'static str> {
        match self {
            Self::SharpEdge { .. }
            | Self::NotCircle { .. }
            | Self::Setback(_)
            | Self::Seam { .. } => Some("BL14g"),
            _ => None,
        }
    }
}

impl fmt::Display for HoleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Setback(cause) => write!(f, "the corner's setbacks: {cause}"),
            Self::SharpEdge { .. } => write!(f, "the edge at the corner is not rounded"),
            Self::NotCircle { .. } => {
                write!(
                    f,
                    "the section along the edge is neither a ball's arc nor a chord"
                )
            }
            Self::NoLoop { .. } => {
                write!(f, "the faces about the vertex close in no one loop")
            }
            Self::NoCentre { .. } => {
                write!(f, "the section of the round along the edge has no ball")
            }
            Self::Pinched { .. } => write!(
                f,
                "the rails on the face cross at a rail end: no room for its spring"
            ),
            Self::Spring { why, .. } => {
                write!(f, "no spring curve on the curved face: {why}")
            }
            Self::Seam { .. } => write!(
                f,
                "the edge at the join is no seam its spring crosses at its middle"
            ),
            Self::RibOffSection { .. } => write!(
                f,
                "the round's rails cross the rails beside it at different distances along it"
            ),
        }
    }
}

impl std::error::Error for HoleError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Setback(cause) => Some(cause),
            _ => None,
        }
    }
}

impl From<SetbackError> for HoleError {
    fn from(e: SetbackError) -> Self {
        Self::Setback(e)
    }
}

/// The unit direction of line edge `e` away from its end `v`: a line, or a NURBS curve
/// proved to lie on one ([`crate::flat::line_of`], row `PT12`). The direction is the line's
/// own, turned away from `v` ([`crate::corner::line_away`]).
fn away(body: &Brep, e: EdgeId, v: VertexId) -> Option<Vec3> {
    crate::corner::line_away(body, e, v).map(|(dir, _)| dir)
}

/// The rounds about `v` in loop order, each with its face shared with the next: from the
/// first round, across its second face (fin order) to the round there, and so on.
pub(crate) fn loop_order(
    v: VertexId,
    sets: &[EdgeSetback],
) -> Result<Vec<(usize, FaceId)>, HoleError> {
    let bad = HoleError::NoLoop { vertex: v };
    let n = sets.len();
    let mut out: Vec<(usize, FaceId)> = Vec::with_capacity(n);
    let mut at = 0usize;
    let mut face = sets.first().ok_or(bad)?.faces[1];
    for _ in 0..n {
        out.push((at, face));
        let next = sets
            .iter()
            .enumerate()
            .find(|(k, s)| *k != at && s.faces.contains(&face))
            .map(|(k, _)| k)
            .ok_or(bad)?;
        let s = sets.get(next).ok_or(bad)?;
        face = if s.faces[0] == face {
            s.faces[1]
        } else {
            s.faces[0]
        };
        at = next;
    }
    let mut seen: Vec<usize> = out.iter().map(|x| x.0).collect();
    seen.sort_unstable();
    seen.dedup();
    if at != 0 || seen.len() != n {
        return Err(bad);
    }
    Ok(out)
}

/// The rail end of `s` on `face`.
fn end_on(s: &EdgeSetback, face: FaceId) -> Option<Point3> {
    s.faces
        .iter()
        .zip(s.section)
        .find_map(|(f, p)| (*f == face).then_some(p))
}

/// The hole the rounds at `corner` of `plan` (planned from `asks` on `body`) leave when each
/// stops at its setback ([`setbacks`] under `opts`): each round's section and the spring on
/// each face, in one loop (module docs).
///
/// # Errors
///
/// [`HoleError::Setback`] where the setbacks have no closed form;
/// [`HoleError::SharpEdge`] for a vertex with an edge that is not rounded, except one such
/// edge at a turn, or such edges among three or more rounds of one convexity each between
/// two rounds ([`turn_hole`]);
/// [`HoleError::NotCircle`] for a round whose section is neither an arc of a radius or a
/// chord width nor a chord of a constant size (at a turn or a join, an arc of a radius);
/// [`HoleError::Pinched`] for a setback at the least on a face;
/// [`HoleError::NoLoop`] and [`HoleError::NoCentre`] where the faces or sections do not
/// close.
pub fn setback_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<SetbackHole, HoleError> {
    hole(body, plan, asks, corner, opts, false)
}

/// [`setback_hole`], taking also rounds of a Gⁿ section where `smooth` (row `BL14c`): their
/// balls are the circular rounds' (the same radius, the same feet), so the hole's setbacks,
/// rail ends and springs are the same, and its sections are still the balls' arcs (the
/// caller puts the Gⁿ curve in their place).
pub(crate) fn hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    smooth: bool,
) -> Result<SetbackHole, HoleError> {
    let v = corner.vertex();
    let circles = || -> Result<(), HoleError> {
        for &e in corner.blended() {
            let taken = |s: Section| {
                s == Section::Circle || (smooth && matches!(s, Section::Smooth { .. }))
            };
            if !ask_of(plan, asks, e)
                .is_some_and(|a| taken(a.section) && matches!(a.size, Size::Radius(_)))
            {
                return Err(HoleError::NotCircle { edge: e });
            }
        }
        Ok(())
    };
    if corner.kind() == CornerKind::Join(JoinKind::Unequal) {
        circles()?;
        return join_hole(body, plan, asks, corner, opts);
    }
    if let Some(&edge) = corner.others().first() {
        // a turn's one sharp edge; among three or more rounds, a sharp edge between any two
        // ([`turn_hole`], one rule)
        let chain = match corner.kind() {
            CornerKind::Turn => corner.others().len() == 1,
            CornerKind::Meet { bend: Some(_) } => corner.blended().len() >= 3,
            _ => false,
        };
        if chain {
            circles()?;
            return turn_hole(body, plan, asks, corner, opts);
        }
        return Err(HoleError::SharpEdge { edge });
    }
    // each round's section (row BL14g): a chord for a chord section of any constant size, an
    // arc for a circle of a radius or a chord width (its ball found from its rail ends), or
    // for a Gⁿ section of a radius where `smooth`; a law or a conic has no closed form here
    let chords = corner
        .blended()
        .iter()
        .map(|&e| {
            let a = ask_of(plan, asks, e).ok_or(HoleError::NotCircle { edge: e })?;
            let constant = !matches!(a.size, Size::Law(_));
            match a.section {
                Section::Chord if constant => Ok(true),
                Section::Circle if matches!(a.size, Size::Radius(_) | Size::ChordWidth(_)) => {
                    Ok(false)
                }
                Section::Smooth { .. } if smooth && matches!(a.size, Size::Radius(_)) => Ok(false),
                _ => Err(HoleError::NotCircle { edge: e }),
            }
        })
        .collect::<Result<Vec<bool>, HoleError>>()?;
    let is_chord = |e: EdgeId| {
        corner
            .blended()
            .iter()
            .zip(&chords)
            .any(|(&x, &c)| x == e && c)
    };
    // beside a curved face (#2343): the balls and rails the curved setbacks found
    if let Some(curved) = curved_setbacks(body, plan, asks, corner, opts)? {
        return curved_hole(v, &curved);
    }
    let sets = setbacks(body, plan, asks, corner, opts)?;
    let order = loop_order(v, &sets)?;
    let scale = sets.iter().fold(0.0_f64, |m, s| m.max(s.chosen.mm()));
    let n = order.len();
    let mut out = SetbackHole {
        vertex: v,
        setbacks: Vec::with_capacity(n),
        sections: Vec::with_capacity(n),
        springs: Vec::with_capacity(n),
    };
    let bad_loop = HoleError::NoLoop { vertex: v };
    for k in 0..n {
        let (i, next_face) = *order.get(k).ok_or(bad_loop)?;
        let (_, prev_face) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let si = sets.get(i).ok_or(bad_loop)?;
        let sj = sets.get(j).ok_or(bad_loop)?;
        let (base, ai, _) = crate::corner::foot_away(body, si.edge, v)
            .ok_or(HoleError::NoCentre { edge: si.edge })?;
        let aj = away(body, sj.edge, v).ok_or(HoleError::NoCentre { edge: sj.edge })?;
        let p_prev = end_on(si, prev_face).ok_or(bad_loop)?;
        let p_next = end_on(si, next_face).ok_or(bad_loop)?;
        // on the edge's line, as the setbacks' rail ends (row PF5999)
        let foot = base + ai * si.chosen.mm();
        let ends = [p_prev, p_next];
        let faces = [prev_face, next_face];
        out.sections.push(if is_chord(si.edge) {
            chord(si.edge, ai, ends, faces)?
        } else {
            section(si.edge, ai, foot, ends, faces)?
        });
        let q = end_on(sj, next_face).ok_or(bad_loop)?;
        out.springs.push(spring(
            next_face,
            [si.edge, sj.edge],
            [p_next, q],
            [ai, aj],
            scale,
        )?);
        out.setbacks.push(*si);
    }
    Ok(out)
}

/// The hole at a corner beside curved faces ([`curved_setbacks`]): each round's section the
/// arc of its ball at the setback in the plane square to its edge there; each spring on a
/// plane the parabola between its rails' tangents at their ends ([`spring`]), on a curved
/// face the one [`spring_on`] makes, tangent to the rails at their ends.
fn curved_hole(v: VertexId, curved: &CurvedCorner) -> Result<SetbackHole, HoleError> {
    let sets: Vec<EdgeSetback> = curved.ends.iter().map(|e| e.set).collect();
    let order = loop_order(v, &sets)?;
    let scale = sets.iter().fold(0.0_f64, |m, s| m.max(s.chosen.mm()));
    let n = order.len();
    let mut out = SetbackHole {
        vertex: v,
        setbacks: Vec::with_capacity(n),
        sections: Vec::with_capacity(n),
        springs: Vec::with_capacity(n),
    };
    let bad_loop = HoleError::NoLoop { vertex: v };
    // the rail end of `e` on `face`, and the rail's unit tangent there away from the vertex
    let rail_on = |e: &crate::corner::curved::CurvedEnd, face: FaceId| {
        e.set
            .faces
            .iter()
            .zip(e.set.section)
            .zip(e.rails)
            .find_map(|((f, p), t)| (*f == face).then_some((p, t)))
            .ok_or(bad_loop)
    };
    for k in 0..n {
        let (i, next_face) = *order.get(k).ok_or(bad_loop)?;
        let (_, prev_face) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let ei = curved.ends.get(i).ok_or(bad_loop)?;
        let ej = curved.ends.get(j).ok_or(bad_loop)?;
        let (p_prev, _) = rail_on(ei, prev_face)?;
        let (p, tp) = rail_on(ei, next_face)?;
        let (q, tq) = rail_on(ej, next_face)?;
        out.sections.push(arc(
            ei.set.edge,
            ei.along,
            ei.centre,
            ei.radius,
            [p_prev, p],
            [prev_face, next_face],
        )?);
        let edges = [ei.set.edge, ej.set.edge];
        let face = match curved.shape(next_face).ok_or(bad_loop)? {
            FaceShape::Plane => {
                out.springs
                    .push(spring(next_face, edges, [p, q], [tp, tq], scale)?);
                out.setbacks.push(ei.set);
                continue;
            }
            FaceShape::Round {
                origin,
                axis,
                radius,
                slope,
            } => CurvedFace::Round {
                origin,
                axis,
                radius,
                slope,
            },
            FaceShape::Sphere { centre, radius } => CurvedFace::Sphere { centre, radius },
        };
        // the spring leaves P towards the vertex, against its rail, and reaches Q along Q's
        let made = spring_on(face, p, -tp, q, tq).map_err(|why| HoleError::Spring {
            face: next_face,
            why,
        })?;
        let unit = Extent1d::new(0.0, 1.0).ok_or(bad_loop)?;
        out.springs.push(Spring {
            faces: [next_face; 2],
            from: ei.set.edge,
            to: ej.set.edge,
            curve: made.curve,
            over: unit,
            ends: [p, q],
            form: SpringForm::Curved { face },
            base: made.base,
            base_at: 0.5,
        });
        out.setbacks.push(ei.set);
    }
    Ok(out)
}

/// One round at a join of unequal rounds: its direction away from the vertex, its faces
/// (fin order), the unit direction from its edge into each, its rails' distance from the
/// edge, and its radius.
struct JoinRound {
    edge: EdgeId,
    away: Vec3,
    faces: [FaceId; 2],
    into: [Vec3; 2],
    rail: f64,
    radius: f64,
}

/// Round `e` at its end `v` of a join: a line between two planes, its size a radius.
fn join_round(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    e: EdgeId,
    v: VertexId,
) -> Result<JoinRound, HoleError> {
    let not_line = HoleError::Setback(SetbackError::NotLine { edge: e });
    let a = away(body, e, v).ok_or(not_line)?;
    let edge = body.edge(e).ok_or(not_line)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(not_line);
    };
    let run = (curve.point(interval.max()) - curve.point(interval.min()))
        .normalized()
        .ok_or(not_line)?
        .as_vec();
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = fins.as_slice() else {
        return Err(not_line);
    };
    if f0.face == f1.face {
        return Err(not_line);
    }
    let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (slot, fin) in into.iter_mut().zip([f0, f1]) {
        let face = fin.face;
        let Some(Surface::Plane(plane)) = body.face(face).map(scx_brep::Face::surface) else {
            return Err(HoleError::Setback(SetbackError::NotPlanar { face }));
        };
        // the natural normal across the face's run of the edge points into the face
        let dir = if fin.sense == Sense::Forward {
            run
        } else {
            run * -1.0
        };
        *slot = plane
            .normal(Point2::new(0.0, 0.0))
            .as_vec()
            .cross(dir)
            .normalized()
            .ok_or(HoleError::Setback(SetbackError::FaceCorner { face }))?
            .as_vec();
    }
    let phi = fmath::acos(into[0].dot(into[1]).clamp(-1.0, 1.0));
    if !(phi > 1e-9 && phi < core::f64::consts::PI - 1e-9) {
        return Err(HoleError::Setback(SetbackError::FaceCorner {
            face: f0.face,
        }));
    }
    let r = match ask_of(plan, asks, e).and_then(|x| x.size.radius()) {
        Some(r) if r.mm().is_finite() && r.mm() > 0.0 => r.mm(),
        _ => return Err(HoleError::NotCircle { edge: e }),
    };
    Ok(JoinRound {
        edge: e,
        away: a,
        faces: [f0.face, f1.face],
        into,
        rail: r / fmath::tan(0.5 * phi),
        radius: r,
    })
}

/// The hole at a join of two unequal ball rounds between planes along one line (row
/// `BL14e`): each round stops at its setback, `1.5` times the larger radius unless asked, and
/// the hole is the two sections and, on each side, the cubic spring between the rails' ends
/// ([`SpringForm::Cubic`]). A side may be two coplanar faces split by a seam from the
/// vertex, square to the line: the spring's middle is then on the seam, with unequal
/// setbacks by shifting its inner points along the line (row `BL14f`), which needs the
/// setbacks within a ratio of 3.
fn join_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<SetbackHole, HoleError> {
    let v = corner.vertex();
    let bad_loop = HoleError::NoLoop { vertex: v };
    let &[ea, eb] = corner.blended() else {
        return Err(bad_loop);
    };
    let at = body
        .vertex(v)
        .map(scx_brep::Vertex::point)
        .ok_or(bad_loop)?;
    let ra = join_round(body, plan, asks, ea, v)?;
    let rb = join_round(body, plan, asks, eb, v)?;
    if !(ra.away.dot(rb.away) <= -1.0 + 1e-9) {
        return Err(bad_loop);
    }
    // the face of b on each side of a: the one it runs into the same way
    let mut pair = [0usize; 2];
    for (slot, ia) in pair.iter_mut().zip(ra.into) {
        *slot = (0..2)
            .find(|&m| rb.into.get(m).is_some_and(|ib| ia.dot(*ib) >= 1.0 - 1e-9))
            .ok_or(bad_loop)?;
    }
    if pair[0] == pair[1] {
        return Err(bad_loop);
    }
    let face_b = |k: usize| {
        pair.get(k)
            .and_then(|&m| rb.faces.get(m))
            .copied()
            .ok_or(bad_loop)
    };
    // every edge not asked is a seam between a side's two faces
    let mut seam = None;
    let mut split_side = [false; 2];
    for &x in corner.others() {
        let no = HoleError::Seam { edge: x };
        let dir = away(body, x, v).ok_or(no)?;
        let on: Vec<FaceId> = body.edge(x).ok_or(no)?.fins().map(|f| f.face).collect();
        let split = |k: usize| -> bool {
            let (Some(&fa), Ok(fb), Some(ik)) = (ra.faces.get(k), face_b(k), ra.into.get(k)) else {
                return false;
            };
            fa != fb
                && on.len() == 2
                && on.contains(&fa)
                && on.contains(&fb)
                && dir.dot(*ik) >= 1.0 - 1e-9
        };
        let sides = [split(0), split(1)];
        if !(sides[0] || sides[1]) {
            return Err(no);
        }
        for (slot, on) in split_side.iter_mut().zip(sides) {
            *slot |= on;
        }
        seam.get_or_insert(x);
    }
    let default = 1.5 * ra.radius.max(rb.radius);
    let chosen = |r: &JoinRound| -> Result<f64, HoleError> {
        match opts.asked(r.edge, v) {
            None => Ok(default),
            Some(d) if d.mm().is_finite() && d.mm() > 0.0 => Ok(d.mm()),
            Some(_) => Err(HoleError::Setback(SetbackError::TooShort {
                edge: r.edge,
                least: Length::from_mm(0.0),
            })),
        }
    };
    let (sa, sb) = (chosen(&ra)?, chosen(&rb)?);
    // unequal setbacks with a seam (row BL14f): the seam's side's cubic is shifted so its
    // middle is on the seam, which needs the setbacks within a ratio of 3 (`cubic_spring`)
    let unequal = !((sa - sb).abs() <= 1e-9 * sa.max(sb));
    if let Some(edge) = seam
        && unequal
        && !(3.0 * sa.min(sb) > sa.max(sb) * (1.0 + 1e-9))
    {
        return Err(HoleError::Seam { edge });
    }
    let shifted = |k: usize| unequal && split_side.get(k).copied().unwrap_or(false);
    let set = |r: &JoinRound, s: f64| {
        let foot = at + r.away * s;
        EdgeSetback {
            edge: r.edge,
            least: Length::from_mm(0.0),
            default: Length::from_mm(default),
            chosen: Length::from_mm(s),
            faces: r.faces,
            section: r.into.map(|i| foot + i * r.rail),
        }
    };
    let (xa, xb) = (set(&ra, sa), set(&rb, sb));
    let (b0, b1) = (pair[0], pair[1]);
    let end_b = |m: usize| xb.section.get(m).copied().ok_or(bad_loop);
    let (fb0, fb1) = (face_b(0)?, face_b(1)?);
    let along = (rb.away - ra.away).normalized().ok_or(bad_loop)?.as_vec();
    let sections = vec![
        section(ea, ra.away, at + ra.away * sa, xa.section, ra.faces)?,
        section(
            eb,
            rb.away,
            at + rb.away * sb,
            [end_b(b1)?, end_b(b0)?],
            [fb1, fb0],
        )?,
    ];
    let springs = vec![
        cubic_spring(
            [ra.faces[1], fb1],
            [ea, eb],
            [xa.section[1], end_b(b1)?],
            along,
            shifted(1).then_some(at),
        )?,
        cubic_spring(
            [fb0, ra.faces[0]],
            [eb, ea],
            [end_b(b0)?, xa.section[0]],
            along * -1.0,
            shifted(0).then_some(at),
        )?,
    ];
    Ok(SetbackHole {
        vertex: v,
        setbacks: vec![xa, xb],
        sections,
        springs,
    })
}

/// The hole at a corner of ball rounds with sharp edges between them (rows `BL14f`,
/// `PF1297`, `PF5177`): going round the vertex, each round shares a face with the next, or
/// its face and the next round's meet along a sharp edge `C`. Each round stops at its
/// setback ([`setbacks`]); the hole is each round's section and after it, on the face it
/// shares with the next round, the parabola between their rails ([`spring`]), or across `C`
/// the creased spring ([`SpringForm::Crease`]) through the point `C*` at `C`'s setback,
/// where the sharp edge now ends.
///
/// One rule for every such corner: a turn of two rounds with one sharp edge (`BL14f`), three
/// or more rounds of one convexity with one sharp edge (`PF1297`, the pin's crowded corner),
/// and three or more rounds with a sharp edge between each two (`PF5177`, a saddle such as
/// three concave rounds between three convex sharp edges). Two sharp edges side by side, with
/// no round between, are no such corner ([`HoleError::SharpEdge`]).
///
/// Each `C`'s least setback is the farther of the points where its two rails' lines meet
/// it; its default is `max(1.5 r, least + r/4)` with `r` the corner's largest radius, as a
/// round's; an asked one is honoured above the least.
fn turn_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<SetbackHole, HoleError> {
    let v = corner.vertex();
    let bad_loop = HoleError::NoLoop { vertex: v };
    let sharps = corner.others();
    let first = *sharps.first().ok_or(bad_loop)?;
    let sets = setbacks(body, plan, asks, corner, opts)?;
    // the two faces of a sharp edge
    let faces_of = |e: EdgeId| -> Result<[FaceId; 2], HoleError> {
        let not_taken = HoleError::SharpEdge { edge: e };
        let on: Vec<FaceId> = body
            .edge(e)
            .ok_or(not_taken)?
            .fins()
            .map(|f| f.face)
            .collect();
        let [on0, on1] = <[FaceId; 2]>::try_from(on).map_err(|_| not_taken)?;
        if on0 == on1 {
            return Err(not_taken);
        }
        Ok([on0, on1])
    };
    let [on0, on1] = faces_of(first)?;
    // the chain from the first round (in the setbacks' order) beside the first sharp edge,
    // each round with the face it comes from and the face it goes on to, and the sharp edge
    // crossed after it, if any
    let mut from = sets
        .iter()
        .find_map(|s| s.faces.iter().copied().find(|f| *f == on0 || *f == on1))
        .ok_or(HoleError::SharpEdge { edge: first })?;
    let start = from;
    let mut chain: Vec<(EdgeSetback, [FaceId; 2])> = Vec::with_capacity(sets.len());
    let mut crossed: Vec<Option<EdgeId>> = Vec::with_capacity(sets.len());
    for _ in 0..sets.len() {
        let s = sets
            .iter()
            .find(|s| s.faces.contains(&from) && !chain.iter().any(|(t, _)| t.edge == s.edge))
            .ok_or(bad_loop)?;
        let to = s
            .faces
            .iter()
            .copied()
            .find(|f| *f != from)
            .ok_or(bad_loop)?;
        chain.push((*s, [from, to]));
        if sets
            .iter()
            .any(|t| t.edge != s.edge && t.faces.contains(&to))
        {
            crossed.push(None);
            from = to;
        } else {
            let c = sharps
                .iter()
                .copied()
                .find(|&e| faces_of(e).is_ok_and(|f| f.contains(&to)))
                .ok_or(HoleError::SharpEdge { edge: first })?;
            let [f0, f1] = faces_of(c)?;
            from = if f0 == to { f1 } else { f0 };
            crossed.push(Some(c));
        }
    }
    // the walk closes, each sharp edge crossed once
    let each_once = sharps
        .iter()
        .all(|e| crossed.iter().filter(|c| **c == Some(*e)).count() == 1);
    if from != start || !each_once || crossed.iter().flatten().count() != sharps.len() {
        return Err(HoleError::SharpEdge { edge: first });
    }
    let end = |s: &EdgeSetback, f: FaceId| end_on(s, f).ok_or(bad_loop);
    let mut axes = Vec::with_capacity(chain.len());
    let mut sections = Vec::with_capacity(chain.len());
    for (s, faces) in &chain {
        let (base, a, _) = crate::corner::foot_away(body, s.edge, v)
            .ok_or(HoleError::NoCentre { edge: s.edge })?;
        let ends = [end(s, faces[0])?, end(s, faces[1])?];
        let foot = base + a * s.chosen.mm();
        sections.push(section(s.edge, a, foot, ends, *faces)?);
        axes.push(a);
    }
    let r = sections.iter().fold(0.0_f64, |m, x| m.max(x.size().mm()));
    let scale = chain.iter().fold(r, |m, (s, _)| m.max(s.chosen.mm()));
    let room = 1e-12 * scale.max(1.0);
    // the creased spring across sharp edge `sharp`, from round `sb` (axis `ab`) on its face
    // `fb` to round `sa` (axis `aa`) on its face `fa`
    let crease = |sharp: EdgeId,
                  (sb, ab, fb): (&EdgeSetback, Vec3, FaceId),
                  (sa, aa, fa): (&EdgeSetback, Vec3, FaceId)|
     -> Result<Spring, HoleError> {
        let not_taken = HoleError::SharpEdge { edge: sharp };
        // C's own line through the vertex's foot on it, which the faces hold (row PF5999)
        let (at, c, _) = crate::corner::foot_away(body, sharp, v).ok_or(not_taken)?;
        // where round R's rail on face f, P + a t, meets C, at + c u: with w = P - at and
        // k = a.c, u = (w.c - k w.a) / (1 - k²); the rail end is past it (t < 0)
        let meet = |p: Point3, a: Vec3, face: FaceId| -> Result<(f64, Point3), HoleError> {
            let pinched = HoleError::Pinched { face };
            let w = p - at;
            let k = a.dot(c);
            let det = 1.0 - k * k;
            if !(det > 1e-12) {
                return Err(pinched);
            }
            let u = (w.dot(c) - k * w.dot(a)) / det;
            let t = k * u - w.dot(a);
            let hit = at + c * u;
            if !((p + a * t - hit).length() <= 1e-9 * scale.max(1.0)) {
                return Err(bad_loop);
            }
            if !(u > room && t < -room) {
                return Err(pinched);
            }
            Ok((u, hit))
        };
        let (pa, pb) = (end(sa, fa)?, end(sb, fb)?);
        let (ua, ka) = meet(pa, aa, fa)?;
        let (ub, kb) = meet(pb, ab, fb)?;
        let least = ua.max(ub);
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(sharp, v) {
            Some(d) if !(d.mm() > least + room) => {
                return Err(HoleError::Setback(SetbackError::TooShort {
                    edge: sharp,
                    least: Length::from_mm(least),
                }));
            }
            Some(d) => d.mm(),
            None => default,
        };
        // the sharp edge must reach past its setback
        let long = body
            .edge(sharp)
            .and_then(|e| {
                let [x, y] = e.ends();
                let far = if x == v { y } else { x };
                body.vertex(far).map(|f| (f.point() - at).length())
            })
            .ok_or(not_taken)?;
        if !(chosen < long - room) {
            return Err(HoleError::Pinched { face: fb });
        }
        let cut = at + c * chosen;
        // the mitre plane's normal: each face's direction into it from C, square to C
        let into = |a: Vec3| {
            (a - c * a.dot(c))
                .normalized()
                .map(scx_num::math::UnitVec3::as_vec)
        };
        let (wa, wb) = (into(aa).ok_or(not_taken)?, into(ab).ok_or(not_taken)?);
        let normal = (wa - wb).normalized().ok_or(not_taken)?.as_vec();
        // each half tangent to the edge at the cut (the cusp, row PF5177)
        let inner = [kb, ka];
        let pinched = HoleError::Pinched { face: fb };
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0])
            .map_err(|_| pinched)?;
        let curve = NurbsCurve::new(
            knots,
            vec![
                pb.to_array(),
                inner[0].to_array(),
                cut.to_array(),
                inner[1].to_array(),
                pa.to_array(),
            ],
            None,
        )
        .map_err(|_| pinched)?;
        Ok(Spring {
            faces: [fb, fa],
            from: sb.edge,
            to: sa.edge,
            curve: Curve::Nurbs(Arc::new(curve)),
            over: Extent1d::new(0.0, 1.0).ok_or(pinched)?,
            ends: [pb, pa],
            form: SpringForm::Crease {
                inner,
                at: cut,
                normal,
            },
            base: cut,
            base_at: 0.5,
        })
    };
    // after each round, a parabola on the face it shares with the next, or the crease across
    // the sharp edge between them
    let n = chain.len();
    let mut springs = Vec::with_capacity(n);
    for (k, ((si, [_, top]), ai)) in chain.iter().zip(&axes).enumerate() {
        let (Some((sj, [next, _])), Some(&aj), Some(&over)) = (
            chain.get((k + 1) % n),
            axes.get((k + 1) % n),
            crossed.get(k),
        ) else {
            return Err(bad_loop);
        };
        springs.push(match over {
            Some(c) => crease(c, (si, *ai, *top), (sj, aj, *next))?,
            None => spring(
                *top,
                [si.edge, sj.edge],
                [end(si, *top)?, end(sj, *top)?],
                [*ai, aj],
                scale,
            )?,
        });
    }
    Ok(SetbackHole {
        vertex: v,
        setbacks: chain.iter().map(|(s, _)| *s).collect(),
        sections,
        springs,
    })
}

/// The spring between parallel rails ([`SpringForm::Cubic`]): from `ends[0]` (round
/// `edges[0]`, on `faces[0]`) to `ends[1]`, `d` the rails' direction from the first to the
/// second.
///
/// With a `seam` point (row `BL14f`, a seam square to `d` through it), the inner points move
/// along `d` by `δ = −2 (x_P + x_Q) / 3`, `x` the distance along `d` from the seam: the
/// curve's coordinate along `d` is the cubic Bernstein form of `x_P, x_P + L/3 + δ,
/// x_Q − L/3 + δ, x_Q`, which is `(4 (x_P + x_Q) + 6 δ) / 8 = 0` at `½`, so the middle is
/// on the seam; its derivative's coefficients `L/3 + δ, L/3, L/3 − δ` stay positive while
/// `|δ| < L/3` (the setbacks within a ratio of 3), so it crosses the seam once and each
/// end still leaves along its rail. Across `d` nothing moves: the middle is as before.
fn cubic_spring(
    faces: [FaceId; 2],
    edges: [EdgeId; 2],
    ends: [Point3; 2],
    d: Vec3,
    seam: Option<Point3>,
) -> Result<Spring, HoleError> {
    let pinched = HoleError::Pinched { face: faces[0] };
    let [p, q] = ends;
    let l = (q - p).dot(d);
    if !(l > 0.0) {
        return Err(pinched);
    }
    let shift = seam.map_or(0.0, |o| -2.0 * ((p - o).dot(d) + (q - o).dot(d)) / 3.0);
    if !(shift.abs() < l / 3.0) {
        return Err(pinched);
    }
    let inner = [p + d * (l / 3.0 + shift), q - d * (l / 3.0 - shift)];
    let knots =
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).map_err(|_| pinched)?;
    let curve = NurbsCurve::new(
        knots,
        vec![
            p.to_array(),
            inner[0].to_array(),
            inner[1].to_array(),
            q.to_array(),
        ],
        None,
    )
    .map_err(|_| pinched)?;
    let over = Extent1d::new(0.0, 1.0).ok_or(pinched)?;
    Ok(Spring {
        faces,
        from: edges[0],
        to: edges[1],
        curve: Curve::Nurbs(Arc::new(curve)),
        over,
        ends,
        form: SpringForm::Cubic { inner },
        base: if seam.is_some() {
            // the cubic's middle, (P + 3 A + 3 B + Q) / 8
            p + ((inner[0] - p) * 3.0 + (inner[1] - p) * 3.0 + (q - p)) * 0.125
        } else {
            p + (q - p) * 0.5
        },
        base_at: 0.5,
    })
}

/// The chord section of chord round `edge` (direction `a` away from the vertex) between its
/// rail ends `ends` on `faces`: the line from `ends[0]` to `ends[1]` over its length, in the
/// plane through them normal to `a` (row `BL14g`).
fn chord(
    edge: EdgeId,
    a: Vec3,
    ends: [Point3; 2],
    faces: [FaceId; 2],
) -> Result<HoleSection, HoleError> {
    let bad = HoleError::NoCentre { edge };
    let [p, q] = ends;
    let d = q - p;
    let length = d.length();
    // both rail ends in the one plane normal to the edge: the setbacks' stations
    let off = d.dot(a);
    if !(length > 0.0) || !(off.abs() <= 1e-9 * length) {
        return Err(bad);
    }
    let normal = a.cross(d).normalized().ok_or(bad)?.as_vec();
    let line = Line::new(p, d * (1.0 / length)).map_err(|_| bad)?;
    let over = Extent1d::new(0.0, length).ok_or(bad)?;
    Ok(HoleSection {
        edge,
        form: SectionForm::Chord { normal },
        curve: Curve::Line(line),
        over,
        ends,
        faces,
        along: a,
    })
}

/// The section of round `edge` (direction `a` away from the vertex) at `foot` on the edge,
/// between its rail ends `ends` on `faces`: its ball's arc.
pub(crate) fn section(
    edge: EdgeId,
    a: Vec3,
    foot: Point3,
    ends: [Point3; 2],
    faces: [FaceId; 2],
) -> Result<HoleSection, HoleError> {
    let bad = HoleError::NoCentre { edge };
    let [p, q] = ends;
    // each face's normal in the section plane: square to the edge and to the rail's offset
    let n = |x: Point3| -> Option<Vec3> { Some(a.cross(x - foot).normalized()?.as_vec()) };
    let (Some(np), Some(nq)) = (n(p), n(q)) else {
        return Err(bad);
    };
    // p + l np = q + m nq: l - c m = d.np, c l - m = d.nq, d = q - p
    let d = q - p;
    let c = np.dot(nq);
    let det = c * c - 1.0;
    if !(det.abs() > 1e-12) {
        return Err(bad);
    }
    let m = (d.dot(nq) - c * d.dot(np)) / det;
    let l = d.dot(np) + c * m;
    let centre = p + np * l;
    let r = l.abs();
    let far = (centre - (q + nq * m)).length();
    if !(r > 0.0) || !((r - m.abs()).abs() <= 1e-9 * r) || !(far <= 1e-9 * r) {
        return Err(bad);
    }
    arc(edge, a, centre, r, ends, faces)
}

/// The arc of the ball of radius `r` about `centre` in the plane normal to `a` through it,
/// from `ends[0]` to `ends[1]` (each `r` from `centre` in that plane), the short way.
pub(crate) fn arc(
    edge: EdgeId,
    a: Vec3,
    centre: Point3,
    r: f64,
    ends: [Point3; 2],
    faces: [FaceId; 2],
) -> Result<HoleSection, HoleError> {
    let bad = HoleError::NoCentre { edge };
    let [p, q] = ends;
    let frame = Frame::new(centre, a, p - centre).ok_or(bad)?;
    let (x, y) = (
        frame.x().as_vec(),
        frame.z().as_vec().cross(frame.x().as_vec()),
    );
    let t = fmath::atan2((q - centre).dot(y), (q - centre).dot(x));
    let sense = if t >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let over = Extent1d::new(0.0, t.abs())
        .filter(|e| e.length() > 0.0 && e.max() < core::f64::consts::PI)
        .ok_or(bad)?;
    let circle = Circle::new(frame, Length::from_mm(r), sense).map_err(|_| bad)?;
    Ok(HoleSection {
        edge,
        form: SectionForm::Arc {
            centre,
            radius: Length::from_mm(r),
        },
        curve: Curve::Circle(circle),
        over,
        ends,
        faces,
        along: a,
    })
}

/// The spring on `face` from `ends[0]` (round `edges[0]`, direction `dirs[0]` away from the
/// vertex) to `ends[1]` (round `edges[1]`), tangent to both rails; `scale` the corner's size.
pub(crate) fn spring(
    face: FaceId,
    edges: [EdgeId; 2],
    ends: [Point3; 2],
    dirs: [Vec3; 2],
    scale: f64,
) -> Result<Spring, HoleError> {
    let pinched = HoleError::Pinched { face };
    let [p, q] = ends;
    let [a, b] = dirs;
    // X = p - s a = q - t b, with s, t > 0 (towards the vertex along each rail)
    let r = p - q;
    let c = a.dot(b);
    let det = c * c - 1.0;
    if !(det.abs() > 1e-12) {
        return Err(pinched);
    }
    let t = (r.dot(b) - c * r.dot(a)) / det;
    let s = r.dot(a) + t * c;
    let x = p - a * s;
    let room = 1e-12 * scale.max(1.0);
    let met = (x - (q - b * t)).length() <= 1e-9 * scale.max(1.0);
    if !(s > room && t > room && met) {
        return Err(pinched);
    }
    // B(u) = p + 2u D + u² A, D = X - p, A = p - 2X + q; its vertex at u0 = -D.A / |A|², and
    // B(u0 + τ) = V + τ² A + 2τ (D + u0 A): the parabola V + F t² x + 2F t y with
    // t = τ |A| / g, g = |D + u0 A|, F = g² / |A|
    let dv = x - p;
    let av = (p - x) + (q - x);
    let al = av.length();
    if !(al > room) {
        return Err(pinched);
    }
    let u0 = -dv.dot(av) / (al * al);
    let w = dv + av * u0;
    let g = w.length();
    if !(g > room) {
        return Err(pinched);
    }
    let vertex = p + dv * (2.0 * u0) + av * (u0 * u0);
    let xa = av * (1.0 / al);
    let ya = w * (1.0 / g);
    let frame = Frame::new(vertex, xa.cross(ya), xa).ok_or(pinched)?;
    let parabola =
        Parabola::new(frame, Length::from_mm(g * g / al), Sense::Forward).map_err(|_| pinched)?;
    let at = |u: f64| (u - u0) * al / g;
    let over = Extent1d::new(at(0.0), at(1.0)).ok_or(pinched)?;
    let base = p + (dv * 2.0 + (q - p)) * 0.25;
    Ok(Spring {
        faces: [face; 2],
        from: edges[0],
        to: edges[1],
        curve: Curve::Parabola(parabola),
        over,
        ends,
        form: SpringForm::Parabola { crossing: x },
        base,
        base_at: at(0.5),
    })
}

/// Options that ask each round at `corner` for `k` times its setback under `opts` there,
/// ahead of `opts`' own asks: the setbacks [`search_scale`] scales.
///
/// # Errors
///
/// [`HoleError::Setback`] where the setbacks under `opts` have no closed form.
pub fn scaled_options(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    k: f64,
) -> Result<BlendOptions, HoleError> {
    let sets = setbacks(body, plan, asks, corner, opts)?;
    let mut out = opts.clone();
    let mine = sets.iter().map(|s| SetBack {
        edge: s.edge,
        vertex: Some(corner.vertex()),
        distance: Length::from_mm(s.chosen.mm() * k),
    });
    out.setbacks = mine.chain(opts.setbacks.iter().copied()).collect();
    Ok(out)
}

/// A grid of scales `lo / per, (lo + 1) / per, …, hi / per` for [`search_scale`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ScaleGrid {
    lo: u32,
    hi: u32,
    per: u32,
}

impl ScaleGrid {
    /// Thousandths from 1 to 2, the pin's grid.
    pub const THOUSANDTHS: Self = Self {
        lo: 1000,
        hi: 2000,
        per: 1000,
    };

    /// The grid from `lo / per` to `hi / per`; `None` unless `0 < lo < hi` and `per > 0`.
    #[must_use]
    pub const fn new(lo: u32, hi: u32, per: u32) -> Option<Self> {
        if lo > 0 && lo < hi && per > 0 {
            Some(Self { lo, hi, per })
        } else {
            None
        }
    }

    /// The scale at grid index `i`.
    #[must_use]
    pub fn scale(&self, i: u32) -> f64 {
        f64::from(i) / f64::from(self.per)
    }

    /// The first and last grid indices.
    #[must_use]
    pub const fn ends(&self) -> [u32; 2] {
        [self.lo, self.hi]
    }
}

/// Whether a predicate of the scale is proved monotone (once it holds, it holds at every
/// larger scale). Only this crate proves one; any caller may say [`Monotone::unproven`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Monotone(Option<&'static str>);

impl Monotone {
    /// No proof: the search's answer is [`ScaleClaim::Unproven`] past the grid's first scale.
    #[must_use]
    pub const fn unproven() -> Self {
        Self(None)
    }

    /// Proved, by `argument`.
    pub(crate) const fn proved(argument: &'static str) -> Self {
        Self(Some(argument))
    }

    /// The argument, where proved.
    #[must_use]
    pub const fn argument(&self) -> Option<&'static str> {
        self.0
    }
}

/// What a [`search_scale`] answer claims.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScaleClaim {
    /// The answer is the least on the grid (or none on the grid holds), proved.
    Proved(ScaleProof),
    /// Not proved: only the tested scales are known.
    Unproven(ScaleWhy),
}

/// Why a [`ScaleClaim::Proved`] holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScaleProof {
    /// The predicate holds at the grid's first scale.
    GridStart,
    /// The predicate is monotone, by this argument.
    Monotone(&'static str),
}

/// Why a [`ScaleClaim::Unproven`] is not proved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScaleWhy {
    /// The predicate is not proved monotone, so the scale is not proved least: it holds and
    /// its grid neighbour below fails (both tested), and the scales between the bracket's
    /// tests were not (research 61 F15). For [`ScaleFound::Nowhere`], only the grid's first
    /// and last scales were tested.
    NotMonotone,
}

impl fmt::Display for ScaleWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotMonotone => f.write_str(
                "the scale is not proved: the predicate is not proved monotone, so only the scales tested are known",
            ),
        }
    }
}

/// Where [`search_scale`] found the predicate to hold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ScaleFound {
    /// It holds at grid index `index` (scale `scale`), and at the index below it fails
    /// (unless `index` is the grid's first).
    At {
        /// The grid index.
        index: u32,
        /// The scale.
        scale: f64,
        /// What is claimed.
        claim: ScaleClaim,
    },
    /// It fails at the grid's last scale.
    Nowhere {
        /// What is claimed of the scales below.
        claim: ScaleClaim,
    },
}

/// What [`search_scale`] finds, and its tests.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScaleSearch {
    /// The answer.
    pub found: ScaleFound,
    /// The predicate's tests.
    pub attempts: u32,
}

/// The least scale on `grid` at which `holds` is true: its first scale if it holds there,
/// none if the last fails, else by bisection of the grid indices, every bracket end tested
/// (module docs). `monotone` says whether the least is proved.
///
/// # Errors
///
/// The predicate's first error, at once.
pub fn search_scale<E>(
    grid: ScaleGrid,
    monotone: Monotone,
    mut holds: impl FnMut(f64) -> Result<bool, E>,
) -> Result<ScaleSearch, E> {
    let mut attempts = 0u32;
    let mut test = |i: u32| {
        attempts += 1;
        holds(grid.scale(i))
    };
    let claim = match monotone.argument() {
        Some(a) => ScaleClaim::Proved(ScaleProof::Monotone(a)),
        None => ScaleClaim::Unproven(ScaleWhy::NotMonotone),
    };
    let [mut lo, mut hi] = grid.ends();
    let found = if test(lo)? {
        ScaleFound::At {
            index: lo,
            scale: grid.scale(lo),
            claim: ScaleClaim::Proved(ScaleProof::GridStart),
        }
    } else if !test(hi)? {
        ScaleFound::Nowhere { claim }
    } else {
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if test(mid)? {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        ScaleFound::At {
            index: hi,
            scale: grid.scale(hi),
            claim,
        }
    };
    Ok(ScaleSearch { found, attempts })
}

/// The proof of [`open_scale`]'s monotonicity.
const OPEN_MONOTONE: &str = "at scale k each setback is k d (d its own); a spring's room along each rail is k d minus the distance to the rails' crossing, which k does not move, so it grows with k and once positive stays positive";

/// The least scale on `grid` of the setbacks at `corner` under `opts` at which the hole
/// has room for every spring ([`HoleError::Pinched`] nowhere), proved least
/// ([`ScaleProof::Monotone`]).
///
/// # Errors
///
/// Any [`setback_hole`] error but [`HoleError::Pinched`], at the first scale it meets.
pub fn open_scale(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    grid: ScaleGrid,
) -> Result<ScaleSearch, HoleError> {
    search_scale(grid, Monotone::proved(OPEN_MONOTONE), |k| {
        let at = scaled_options(body, plan, asks, corner, opts, k)?;
        match setback_hole(body, plan, asks, corner, &at) {
            Ok(_) => Ok(true),
            Err(HoleError::Pinched { .. }) => Ok(false),
            Err(e) => Err(e),
        }
    })
}

impl scx_brep::Located for HoleError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Setback(c0) => c0.loci(),
            Self::SharpEdge { edge }
            | Self::NotCircle { edge }
            | Self::NoCentre { edge }
            | Self::Seam { edge }
            | Self::RibOffSection { edge } => edge.loci(),
            Self::NoLoop { vertex } => vertex.loci(),
            Self::Pinched { face } | Self::Spring { face, .. } => face.loci(),
        }
    }
}
