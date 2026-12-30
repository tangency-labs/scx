// Written for solidcorex. Apache-2.0.
//! Sketch Fillet on two drawn 3-D lines (research 88 PT40; the pin's
//! `wire_fillet::Sketch::fillet_drawn_lines`): the corner where they meet is rounded with a
//! drawn 3-D arc, for the bends of a tube or pipe path.
//!
//! Two lines that meet lie in one plane, so the round is the arc in that plane tangent to
//! both ([`scx_planar::wire3d::fillet_corner`]). Each line is shortened to its tangent point
//! and held there by a Tangent with the arc, so the bend follows the lines when the system is
//! solved. What held the sharp corner (a Fix, a dimension to it, a third curve joined there)
//! goes to a 3-D point kept at the corner on both lines.
//!
//! The pin works on its sketch record, by ids; here the record is the caller's and the
//! system is [`WireSystem`], by index: a line is a curve of two points built
//! [`CurveShape::Through`], and the result says where every old constraint went
//! ([`DrawnFillet::constraints`]) so the caller can carry its ids over. Two checks of the
//! pin read what only the record knows and stay the caller's: that both lines are in one
//! coordinate space and neither is linked to model geometry. A third is asked of the caller:
//! whether two Fix constraints place their point alike (both by number, or by the same
//! expressions), the pin's `exprs` test.

use scx_num::vector3d::Point3;
use scx_planar::wire3d::{CornerRefusal, MEET, fillet_corner};

use super::{ACCEPT, CurveShape, Operand, WireConstraint, WireCurve, WireKind, WireSystem};

/// What [`fillet_lines`] made, by index into the system it returned.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DrawnFillet {
    /// The arc that rounds the corner (a curve).
    pub arc: usize,
    /// The Tangent constraints that hold each line's end on an end of the arc, the first
    /// line's then the second's.
    pub tangents: [usize; 2],
    /// The 3-D point kept at the sharp corner (a curve of one point), where a constraint held
    /// the corner.
    pub corner: Option<usize>,
    /// The constraints that now hold that point instead of a line's end.
    pub moved: Vec<usize>,
    /// Each constraint of the system given: its index in the system returned, `None` where it
    /// went (the two lines' joint, a repeat of another).
    pub constraints: Vec<Option<usize>>,
}

/// Why a corner is not rounded. The system given is left as it was.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum FilletRefusal {
    /// A corner is between two different lines.
    SameLine,
    /// One of the curves is not a drawn 3-D line (two points, built through them).
    NotLines,
    /// The lines do not share an end point, at one place or joined.
    NoSharedEnd,
    /// The lines are joined at ends that are apart: the system is not solved there.
    JoinedApart,
    /// A line is already tangent to an arc at the corner's end (the Tangent constraint).
    AlreadyTangent {
        /// The constraint.
        constraint: usize,
    },
    /// A line is held equal in length to another line, and a fillet shortens it.
    HeldEqual {
        /// The Equal constraint.
        constraint: usize,
    },
    /// Both lines' ends at the corner are fixed, each by coordinates of its own: neither Fix
    /// can be dropped.
    FixedApart {
        /// The earlier Fix.
        first: usize,
        /// The later one.
        second: usize,
    },
    /// The corner's geometry has no round of that radius (the radius, the angle, the lines'
    /// lengths, or an arc too slight to hold as built).
    Corner(CornerRefusal),
}

impl core::fmt::Display for FilletRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::SameLine => write!(f, "a corner is between two different 3-D lines"),
            Self::NotLines => write!(f, "a 3-D corner is rounded between two drawn 3-D lines"),
            Self::NoSharedEnd => write!(f, "the lines do not share an end point"),
            Self::JoinedApart => write!(f, "the lines are joined at ends that are apart"),
            Self::AlreadyTangent { constraint } => {
                write!(
                    f,
                    "a line is already tangent to an arc at that end ({constraint})"
                )
            }
            Self::HeldEqual { constraint } => {
                write!(
                    f,
                    "a line is held equal in length to another ({constraint})"
                )
            }
            Self::FixedApart { first, second } => write!(
                f,
                "both lines' ends at the corner are fixed, each by its own coordinates ({first} and {second})"
            ),
            Self::Corner(why) => write!(f, "no round of that radius: {why}"),
        }
    }
}

impl core::error::Error for FilletRefusal {}

/// The operand positions of the points a constraint names itself (the pin's `own_points`):
/// its lines and arcs are named by curve and follow their curves.
fn own_points(kind: &WireKind) -> &'static [usize] {
    match kind {
        WireKind::Coincident | WireKind::Distance { .. } | WireKind::AxisDistance { .. } => &[0, 1],
        WireKind::PointOnLine
        | WireKind::Fix { .. }
        | WireKind::OnPlane { .. }
        | WireKind::PlaneDistance { .. }
        | WireKind::PointOnCurve => &[0],
        WireKind::AlongAxis { .. }
        | WireKind::Angle { .. }
        | WireKind::Radius { .. }
        | WireKind::Parallel
        | WireKind::Perpendicular
        | WireKind::Collinear
        | WireKind::Equal { .. }
        | WireKind::Tangent { .. }
        | WireKind::ParallelToPlane { .. }
        | WireKind::PlaneAngle { .. } => &[],
    }
}

/// The same relation, whichever order its operands were given in (the pin's `same_as`, for
/// the kinds a fillet moves or adds: the others are never the same here).
fn same_as(c: &WireConstraint, o: &WireConstraint) -> bool {
    let (Some(x), Some(y)) = (&c.operands, &o.operands) else {
        return false;
    };
    match (&c.kind, &o.kind) {
        (WireKind::Coincident, WireKind::Coincident) => {
            matches!((x.as_slice(), y.as_slice()), ([a, b], [c, d]) if (a == c && b == d) || (a == d && b == c))
        }
        (WireKind::Fix { .. }, WireKind::Fix { .. }) => x.first() == y.first(),
        (WireKind::OnPlane { plane }, WireKind::OnPlane { plane: other }) => {
            plane == other && x == y
        }
        (WireKind::PointOnLine, WireKind::PointOnLine)
        | (WireKind::PointOnCurve, WireKind::PointOnCurve)
        | (WireKind::Tangent { .. }, WireKind::Tangent { .. }) => x == y,
        _ => false,
    }
}

/// Where an operand is.
fn at(points: &[Point3], o: Operand) -> Option<Point3> {
    match o {
        Operand::Moving(i) => points.get(i).copied(),
        Operand::Fixed(p) => Some(p),
    }
}

/// Whether a constraint holds as the points are now (every residual within [`ACCEPT`]).
fn holds(points: &[Point3], c: &WireConstraint) -> bool {
    let Some(ops) = &c.operands else {
        return false;
    };
    let Some(pos) = ops
        .iter()
        .map(|o| at(points, *o))
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    c.kind.residuals_at(&pos).iter().all(|v| v.abs() <= ACCEPT)
}

/// A constraint on moving points.
fn on(kind: WireKind, points: &[usize]) -> WireConstraint {
    WireConstraint {
        kind,
        operands: Some(points.iter().map(|i| Operand::Moving(*i)).collect()),
    }
}

/// Round the corner where the drawn 3-D lines `a` and `b` (curve indices) share an end with
/// an arc of radius `r` (mm) in the plane of the two lines: both lines are shortened to where
/// the arc leaves them, and a Tangent holds each on its end of the arc. The radius is the
/// caller's to dimension. A constraint that held the corner now holds a 3-D point kept there,
/// on both lines. `fixed_alike(i, j)` says whether the Fix constraints `i` and `j` place
/// their point alike (both by number, or by the same expressions); two that do not cannot
/// become one Fix. Refused, with the reason, where there is no such corner or the round does
/// not fit; the system given is not changed either way.
///
/// # Errors
///
/// [`FilletRefusal`], as the pin refuses: the same line twice, a curve that is no line, no
/// shared end, ends joined apart, a line already tangent at the corner or held equal to a
/// line outside the corner, two Fixes of their own coordinates, and the corner's geometry
/// ([`CornerRefusal`]).
pub fn fillet_lines(
    sys: &WireSystem,
    a: usize,
    b: usize,
    r: f64,
    fixed_alike: impl Fn(usize, usize) -> bool,
) -> Result<(WireSystem, DrawnFillet), FilletRefusal> {
    if a == b {
        return Err(FilletRefusal::SameLine);
    }
    let line = |i: usize| {
        sys.curves
            .get(i)
            .filter(|c| c.len == 2 && c.shape == CurveShape::Through)
            .filter(|c| sys.points.get(c.slots()).is_some())
            .map(|c| [c.first, c.first + 1])
    };
    let (Some(la), Some(lb)) = (line(a), line(b)) else {
        return Err(FilletRefusal::NotLines);
    };
    if !(r.is_finite() && r > 0.0) {
        return Err(FilletRefusal::Corner(CornerRefusal::BadRadius));
    }
    let point = |i: usize| sys.points.get(i).copied();
    let joined = |p: usize, q: usize| {
        sys.constraints.iter().any(|c| {
            c.kind == WireKind::Coincident && same_as(c, &on(WireKind::Coincident, &[p, q]))
        })
    };
    // The end they share: at one place, or joined.
    let shared = [(0usize, 0usize), (0, 1), (1, 0), (1, 1)]
        .into_iter()
        .find(|&(ia, ib)| {
            let (pa, pb) = (la.get(ia).copied(), lb.get(ib).copied());
            let (Some(pa), Some(pb)) = (pa, pb) else {
                return false;
            };
            matches!((point(pa), point(pb)), (Some(p), Some(q)) if p.distance(q) < MEET)
                || joined(pa, pb)
        });
    let Some((ia, ib)) = shared else {
        return Err(FilletRefusal::NoSharedEnd);
    };
    // A line's end `i` and its other end.
    let ends = |l: [usize; 2], i: usize| if i == 0 { (l[0], l[1]) } else { (l[1], l[0]) };
    let ((ca, fa), (cb, fb)) = (ends(la, ia), ends(lb, ib));
    let (Some(corner), Some(corner_b), Some(far_a), Some(far_b)) =
        (point(ca), point(cb), point(fa), point(fb))
    else {
        return Err(FilletRefusal::NotLines);
    };
    if corner.distance(corner_b) > ACCEPT {
        return Err(FilletRefusal::JoinedApart);
    }
    // What shortening a line would break, and cannot follow the corner.
    let is_line =
        |pair: &[Operand], l: [usize; 2]| pair == [Operand::Moving(l[0]), Operand::Moving(l[1])];
    for (i, c) in sys.constraints.iter().enumerate() {
        let Some(ops) = &c.operands else { continue };
        match c.kind {
            WireKind::Tangent { line_at_end, .. } => {
                let l = ops.get(..2).unwrap_or(&[]);
                if (is_line(l, la) && line_at_end == (ia == 1))
                    || (is_line(l, lb) && line_at_end == (ib == 1))
                {
                    return Err(FilletRefusal::AlreadyTangent { constraint: i });
                }
            }
            WireKind::Equal { arcs: false } => {
                let ours = |s: &[Operand]| is_line(s, la) || is_line(s, lb);
                if ours(ops.get(..2).unwrap_or(&[])) != ours(ops.get(2..4).unwrap_or(&[])) {
                    return Err(FilletRefusal::HeldEqual { constraint: i });
                }
            }
            _ => {}
        }
    }
    let (round, _) = fillet_corner(corner, far_a, far_b, r).map_err(FilletRefusal::Corner)?;

    // Built on a copy, so a refusal leaves the system as it was. Each constraint carries its
    // index in the system given.
    let mut points = sys.points.clone();
    let mut curves = sys.curves.clone();
    for (i, to) in [(ca, round.on_a), (cb, round.on_b)] {
        if let Some(p) = points.get_mut(i) {
            *p = to;
        }
    }
    let arc_first = points.len();
    points.extend([round.on_a, round.middle, round.on_b]);
    let arc = curves.len();
    curves.push(WireCurve {
        first: arc_first,
        len: 3,
        shape: CurveShape::Arc,
    });
    let joint = on(WireKind::Coincident, &[ca, cb]);
    let mut list: Vec<(Option<usize>, WireConstraint)> = sys
        .constraints
        .iter()
        .enumerate()
        // The lines no longer meet: their joint goes.
        .filter(|(_, c)| !(c.kind == WireKind::Coincident && same_as(c, &joint)))
        .map(|(i, c)| (Some(i), c.clone()))
        .collect();
    let at_corner = |o: &Operand| *o == Operand::Moving(ca) || *o == Operand::Moving(cb);
    let holds_corner = |c: &WireConstraint| {
        c.operands.as_ref().is_some_and(|ops| {
            own_points(&c.kind)
                .iter()
                .any(|&k| ops.get(k).is_some_and(at_corner))
        })
    };
    // What else held the corner holds a point kept there, on both lines.
    let mut moved: Vec<usize> = list
        .iter()
        .filter(|(_, c)| holds_corner(c))
        .filter_map(|(i, _)| *i)
        .collect();
    let mut kept = None;
    if !moved.is_empty() {
        let kept_at = points.len();
        points.push(corner);
        kept = Some(curves.len());
        curves.push(WireCurve {
            first: kept_at,
            len: 1,
            shape: CurveShape::Through,
        });
        for (_, c) in &mut list {
            let own = own_points(&c.kind);
            if let Some(ops) = &mut c.operands {
                for &k in own {
                    if let Some(o) = ops.get_mut(k)
                        && at_corner(o)
                    {
                        *o = Operand::Moving(kept_at);
                    }
                }
            }
        }
        // Both lines' ends held alike now say one thing twice: once is enough.
        let mut twice: Vec<usize> = Vec::new();
        for (k, (id, c)) in list.iter().enumerate() {
            let Some(id) = *id else { continue };
            if !moved.contains(&id) {
                continue;
            }
            let Some((earlier, _)) = list.iter().take(k).find(|(_, e)| same_as(e, c)) else {
                continue;
            };
            // Two ends fixed by coordinates of their own cannot become one point fixed once:
            // dropping either would lose what places it.
            if let (Some(first), WireKind::Fix { .. }) = (*earlier, c.kind)
                && !fixed_alike(first, id)
            {
                return Err(FilletRefusal::FixedApart { first, second: id });
            }
            twice.push(id);
        }
        // And what a move left naming one point twice (a distance between the two ends).
        list.retain(|(id, c)| {
            let repeat = id.is_some_and(|id| twice.contains(&id));
            let collapsed = own_points(&c.kind).len() == 2
                && c.operands
                    .as_ref()
                    .is_some_and(|ops| matches!(ops.as_slice(), [x, y, ..] if x == y));
            !(repeat || collapsed)
        });
        moved.retain(|id| list.iter().any(|(i, _)| *i == Some(*id)));
        for l in [la, lb] {
            add(&mut list, on(WireKind::PointOnLine, &[kept_at, l[0], l[1]]));
        }
    }
    let arc_pts = [arc_first, arc_first + 1, arc_first + 2];
    let tangent = |l: [usize; 2], line_at_end: bool, arc_at_end: bool| {
        on(
            WireKind::Tangent {
                line_at_end,
                arc_at_end,
            },
            &[l[0], l[1], arc_pts[0], arc_pts[1], arc_pts[2]],
        )
    };
    let tangents = [
        add(&mut list, tangent(la, ia == 1, false)),
        add(&mut list, tangent(lb, ib == 1, true)),
    ];
    // Nor a round that does not hold as built: an arc too slight for its points to say its
    // circle.
    let radius = WireKind::Radius { value: r }.measure(&[round.on_a, round.middle, round.on_b]);
    let slight = tangents
        .iter()
        .any(|t| list.get(*t).is_none_or(|(_, c)| !holds(&points, c)))
        || !radius.is_some_and(|m| (m - r).abs() <= ACCEPT);
    if slight {
        return Err(FilletRefusal::Corner(CornerRefusal::TooSlight));
    }
    let mut map = vec![None; sys.constraints.len()];
    for (new, (old, _)) in list.iter().enumerate() {
        if let Some(slot) = old.and_then(|o| map.get_mut(o)) {
            *slot = Some(new);
        }
    }
    let moved = moved
        .iter()
        .filter_map(|o| map.get(*o).copied().flatten())
        .collect();
    let constraints = list.into_iter().map(|(_, c)| c).collect();
    Ok((
        WireSystem {
            points,
            curves,
            constraints,
        },
        DrawnFillet {
            arc,
            tangents,
            corner: kept,
            moved,
            constraints: map,
        },
    ))
}

/// Add a constraint; one that says what another already says gives that one's index (the
/// pin's `add_wire_constraint`).
fn add(list: &mut Vec<(Option<usize>, WireConstraint)>, c: WireConstraint) -> usize {
    if let Some(k) = list.iter().position(|(_, e)| same_as(e, &c)) {
        return k;
    }
    list.push((None, c));
    list.len() - 1
}

/// Whether every constraint of a system holds as its points are now.
#[cfg(test)]
pub(super) fn holds_all(sys: &WireSystem) -> bool {
    sys.constraints.iter().all(|c| holds(&sys.points, c))
}
