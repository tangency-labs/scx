// Written for solidcorex. Apache-2.0.
//! An offset field (Edit Face, row PF6090): a displacement over a surface's normalised
//! parameter box, kept apart from the surface it was made on, so an edit made once is added
//! again to that surface after it changed upstream (refined, refitted, moved).
//!
//! The field is itself a B-spline over `[0, 1] x [0, 1]`, its control points displacement
//! vectors. Made from control points moved on a surface ([`OffsetField::from_moves`]), it is
//! that surface's own basis with the moves as its points, so applying it to the same surface
//! gives exactly the moved net. Applied to another surface ([`OffsetField::apply`]), the field
//! is mapped onto that surface's box, both are raised to one degree and refined to one knot
//! vector each way (exact edits), and the points are added: the result is `S(u, v) + D(u, v)`
//! exactly, to the rounding of those edits.
//!
//! Sides can be locked ([`Locks`]): the field's rows along a locked side are zero to the order
//! asked (one row for G0, two for G1, three for G2), so the field and its cross derivatives to
//! that order vanish there, and the surface keeps its boundary curve and its continuity with
//! the faces beyond it. A move of a held point is refused, never dropped.
//!
//! A rational surface (an analytic face's exact form, as an Edit Face takes one when asked)
//! takes the field on the net it was made on: each vector moves its control point, the weight
//! kept, which is exactly the control-point edit the field was made of. `S + D` is not one
//! rational B-spline on the same weights, so a field is not carried onto a rational surface
//! on another net ([`FieldError::OtherNet`]).
//!
//! Which sides of the box an applied field moved ([`moved_sides`]) is read off the two
//! surfaces at `degree + 1` stations on each span of the displaced one: two boundary curves
//! of one knot vector and degree (and, for a rational pair, one set of weights) that agree
//! there agree along the whole span, so the reading is exact up to the rounding it allows.
//!
//! A port of the pin's kernel `nurbs::offset_field` (solidcore, not upstream), its method
//! kept:
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `offset_field::{Lock, Locks}` | [`Lock`], [`Locks`] |
//! | `OffsetField { degrees, u_knots, v_knots, vectors }` | [`OffsetField`], its parts checked once ([`OffsetField::new`]) |
//! | ops `surface_cvs::offset_field` (the field from plain parts) | [`OffsetField::new`] |
//! | `OffsetField::from_moves`, `is_zero`, `on_net`, `apply` | the same names |
//! | none | [`OffsetField::range`], the parameter box the field was made on ([`OffsetField::with_range`]) |
//! | `OffsetField::plus` | [`OffsetField::plus`], which takes the locks again, and refuses a held point and one named twice |
//! | `moved_sides(&Surface, &Surface)` | [`moved_sides`] |
//! | `SolidError::InvalidInput` with a reason string | [`FieldError`], a typed cause each |

use core::fmt;
use std::collections::BTreeSet;

use scx_num::error::ErrorKind;
use scx_nurbs::{Approach, KnotVector};

use crate::net_edit::Index;
use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// How far, relative to the coordinates, a point of a still side may read off where it was:
/// the rounding of the knot insertion and degree raising the field's sum is made with (the
/// pin's `SIDE_ROUNDING`).
const SIDE_ROUNDING: f64 = 1e-12;

/// The relative tolerance under which two knots, mapped onto one box, are one knot (the pin's
/// `KNOT_TOL`).
const KNOT_TOL: f64 = 1e-12;

/// Why an offset field was refused.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum FieldError {
    /// A moved control point past the net.
    OutsideNet {
        /// Its u index.
        row: usize,
        /// Its v index.
        column: usize,
    },
    /// A move or a displacement not finite.
    NotFinite,
    /// A moved control point a locked side holds.
    Held {
        /// Its u index.
        row: usize,
        /// Its v index.
        column: usize,
    },
    /// A control point named twice in one weighted move ([`OffsetField::plus`]).
    Twice {
        /// Its u index.
        row: usize,
        /// Its v index.
        column: usize,
    },
    /// The field's parts do not make a net on its knots: no displacements, a count that is
    /// not the displacements', knots that are not a valid vector of the degree on `[0, 1]`.
    Shape,
    /// A rational surface given a field made on another net (its counts, degrees or knots
    /// differ).
    OtherNet,
    /// The field's knots and the surface's could not be put on one vector: after the
    /// refinement they differ past the knot tolerance, or the nets differ in size.
    Merge,
    /// The two surfaces of [`moved_sides`] are not on one parameter box.
    Boxes,
    /// The surface was refused (an elevation, an insertion, an evaluation, or the sum's
    /// points). A context frame over the error.
    Surface(NurbsSurfaceError),
}

impl FieldError {
    /// What the caller can do about it.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::OutsideNet { .. } => "field_outside_net",
            Self::NotFinite => "field_not_finite",
            Self::Held { .. } => "field_held",
            Self::Twice { .. } => "field_twice",
            Self::Shape => "field_shape",
            Self::OtherNet => "field_other_net",
            Self::Merge => "field_merge",
            Self::Boxes => "field_boxes",
            Self::Surface(_) => "field_surface",
        }
    }
}

impl fmt::Display for FieldError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutsideNet { row, column } => {
                write!(f, "a moved point ({row}, {column}) is outside the net")
            }
            Self::NotFinite => f.write_str("a move is not finite"),
            Self::Held { row, column } => {
                write!(
                    f,
                    "a moved point ({row}, {column}) is held by a locked side"
                )
            }
            Self::Twice { row, column } => {
                write!(f, "a moved point ({row}, {column}) is named twice")
            }
            Self::Shape => f.write_str("the field's displacements are not a net on its knots"),
            Self::OtherNet => {
                f.write_str("a rational surface takes the field only on the net it was made on")
            }
            Self::Merge => f.write_str("the field's knots could not be merged with the surface's"),
            Self::Boxes => f.write_str("the surfaces are not on one parameter box"),
            Self::Surface(_) => f.write_str("the displaced surface was refused"),
        }
    }
}

impl std::error::Error for FieldError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

impl From<NurbsSurfaceError> for FieldError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Surface(e)
    }
}

/// The continuity an edit keeps along one side of the box.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Lock {
    /// The side moves with the edit.
    #[default]
    Free,
    /// The side's curve stays (G0): its row of points does not move.
    G0,
    /// The side's curve and tangent plane stay (G1): two rows do not move.
    G1,
    /// The side's curve, tangent plane and curvature stay (G2): three rows do not move.
    G2,
}

impl Lock {
    /// How many rows along the side are held still.
    #[must_use]
    pub const fn rows(self) -> usize {
        match self {
            Self::Free => 0,
            Self::G0 => 1,
            Self::G1 => 2,
            Self::G2 => 3,
        }
    }
}

/// The locks on the four sides of the box: `u_min` the side at the first u knot (net row 0),
/// `u_max` the last row, `v_min` the first column, `v_max` the last column.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Locks {
    /// The side at the first u knot.
    pub u_min: Lock,
    /// The side at the last u knot.
    pub u_max: Lock,
    /// The side at the first v knot.
    pub v_min: Lock,
    /// The side at the last v knot.
    pub v_max: Lock,
}

impl Locks {
    /// Every side held to `lock`.
    #[must_use]
    pub const fn all(lock: Lock) -> Self {
        Self {
            u_min: lock,
            u_max: lock,
            v_min: lock,
            v_max: lock,
        }
    }

    /// Whether net point `(i, j)` of a net of `rows` by `cols` lies in a held row or column.
    #[must_use]
    pub const fn holds(&self, (i, j): Index, (rows, cols): (usize, usize)) -> bool {
        i < self.u_min.rows()
            || i.saturating_add(self.u_max.rows()) >= rows
            || j < self.v_min.rows()
            || j.saturating_add(self.v_max.rows()) >= cols
    }
}

/// A displacement over a surface's normalised `[0, 1] x [0, 1]` parameter box (module docs):
/// a B-spline of its degrees on its knots, its control points the displacement vectors, row
/// `i` the vectors of u index `i`. Every field that exists is a valid net on its knots.
#[derive(Clone, Debug, PartialEq)]
pub struct OffsetField {
    /// The u and v knots, on `[0, 1]`, each with its degree.
    knots: [KnotVector; 2],
    /// The displacement vectors.
    vectors: Net<[f64; 3]>,
    /// The parameter box of the surface it was made on, `[[u0, u1], [v0, v1]]`, where that is
    /// known.
    range: Option<[[f64; 2]; 2]>,
}

/// The parameter box of `s`, `[[u0, u1], [v0, v1]]`, from its first and last knots.
fn range_of(s: &NurbsSurface<3>) -> Option<[[f64; 2]; 2]> {
    let ends = |a: ParamAxis| {
        let k = s.knots(a);
        Some([*k.first()?, *k.last()?])
    };
    Some([ends(ParamAxis::U)?, ends(ParamAxis::V)?])
}

/// `knots` mapped from their first and last values onto `[0, 1]`, the ends exactly 0 and 1.
fn normalised(knots: &[f64]) -> Option<Vec<f64>> {
    let (a, b) = (*knots.first()?, *knots.last()?);
    let span = b - a;
    if !(span.is_finite() && span > 0.0) {
        return None;
    }
    Some(
        knots
            .iter()
            .map(|&k| {
                if k <= a {
                    0.0
                } else if k >= b {
                    1.0
                } else {
                    (k - a) / span
                }
            })
            .collect(),
    )
}

/// `knots` mapped from `[0, 1]` onto `[a, b]`, the ends exactly `a` and `b`.
fn mapped(knots: &[f64], [a, b]: [f64; 2]) -> Vec<f64> {
    knots
        .iter()
        .map(|&k| {
            if k <= 0.0 {
                a
            } else if k >= 1.0 {
                b
            } else {
                a + k * (b - a)
            }
        })
        .collect()
}

/// How far apart two knots on `[a, b]` may be and still be one: [`KNOT_TOL`] of its width, so that
/// knots that differ stay apart on a narrow range too, and one rounding step of the larger end, as
/// each of the two is off its place by up to half a step.
fn knot_tol([a, b]: [f64; 2]) -> f64 {
    let end = a.abs().max(b.abs());
    KNOT_TOL * (b - a).abs() + (end.next_up() - end)
}

/// The distinct values of a non-decreasing knot vector with their multiplicities, a value
/// within `tol` of the one before counted as that one.
fn multiplicities(knots: &[f64], tol: f64) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &k in knots {
        match out.last_mut() {
            Some((value, count)) if (k - *value).abs() <= tol => *count += 1,
            _ => out.push((k, 1)),
        }
    }
    out
}

/// [`multiplicities`] of the knots raised by `more` degrees: every distinct value is held `more`
/// times more.
fn raised_multiplicities(knots: &[f64], tol: f64, more: usize) -> Vec<(f64, usize)> {
    let mut all = multiplicities(knots, tol);
    for (value, count) in &mut all {
        let from = knots.partition_point(|k| k < value);
        let own = knots.get(from..from + *count).unwrap_or_default();
        let steps = own.iter().zip(own.iter().skip(1));
        *count += more * (1 + steps.filter(|(a, b)| a < b).count());
    }
    all
}

/// The inner knots `a` lacks to hold every knot of `b` at its multiplicity in `b` (a value
/// within `tol` of one of `a`'s taken as `a`'s own), each value with how many times.
fn missing(a: &[f64], b: &[f64], tol: f64) -> Vec<(f64, usize)> {
    let (Some(&first), Some(&last)) = (a.first(), a.last()) else {
        return Vec::new();
    };
    let (have, needed) = (multiplicities(a, tol), multiplicities(b, tol));
    lacking(&have, &needed, [first, last], tol)
}

/// [`missing`] for knots given by their [`multiplicities`]. Within `tol` of an end, `first` or
/// `last`, nothing is lacking, however many knots are needed there.
fn lacking(
    have: &[(f64, usize)],
    needed: &[(f64, usize)],
    [first, last]: [f64; 2],
    tol: f64,
) -> Vec<(f64, usize)> {
    let mut out = Vec::new();
    for &(value, need) in needed {
        if (value - first).abs() <= tol || (value - last).abs() <= tol {
            continue;
        }
        let at = have.partition_point(|&(v, _)| value - v > tol);
        let own = have.get(at).filter(|(v, _)| (v - value).abs() <= tol);
        let at = own.map_or(value, |&(v, _)| v);
        let count = own.map_or(0, |&(_, c)| c);
        let times = need.saturating_sub(count);
        if times > 0 {
            out.push((at, times));
        }
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    out
}

/// `s` with each of `knots` inserted along `axis` its number of times.
fn refined(
    s: NurbsSurface<3>,
    knots: &[(f64, usize)],
    axis: ParamAxis,
) -> Result<NurbsSurface<3>, FieldError> {
    let mut s = s;
    for &(t, times) in knots {
        s = s.insert_knot(axis, t, times)?;
    }
    Ok(s)
}

/// `s` raised along `axis` to `degree`, unchanged when it is there already.
fn raised(
    s: NurbsSurface<3>,
    degree: usize,
    axis: ParamAxis,
) -> Result<NurbsSurface<3>, FieldError> {
    let have = s.degree(axis);
    Ok(if degree > have {
        s.elevate(axis, degree - have)?
    } else {
        s
    })
}

/// The two axes, u first.
const AXES: [ParamAxis; 2] = [ParamAxis::U, ParamAxis::V];

impl OffsetField {
    /// The field from its plain parts, as a client keeps it: the u and v degrees, the u and v
    /// knots on `[0, 1]`, and `count[0] * count[1]` displacements row by row (the u index
    /// first). The pin's ops `surface_cvs::offset_field`, with the knots checked here, once.
    ///
    /// # Errors
    ///
    /// [`FieldError::Shape`] when the displacements are not `count[0] * count[1]`, a count is
    /// 0, the knots are not a valid vector of their degree for that count running from 0 to
    /// 1; [`FieldError::NotFinite`] for a displacement not finite.
    pub fn new(
        degrees: [usize; 2],
        knots: [Vec<f64>; 2],
        count: [usize; 2],
        vectors: &[[f64; 3]],
    ) -> Result<Self, FieldError> {
        let [nu, nv] = count;
        if nu == 0 || nv == 0 || nu.checked_mul(nv) != Some(vectors.len()) {
            return Err(FieldError::Shape);
        }
        if !vectors.iter().flatten().all(|x| x.is_finite()) {
            return Err(FieldError::NotFinite);
        }
        let [ku, kv] = knots;
        let vector = |degree: usize, k: Vec<f64>, n: usize| {
            let fits =
                k.len() == n + degree + 1 && k.first() == Some(&0.0) && k.last() == Some(&1.0);
            if !fits {
                return Err(FieldError::Shape);
            }
            KnotVector::new(degree, k).map_err(|_| FieldError::Shape)
        };
        let knots = [vector(degrees[0], ku, nu)?, vector(degrees[1], kv, nv)?];
        let vectors = Net::new(nu, nv, vectors.to_vec()).map_err(|_| FieldError::Shape)?;
        Ok(Self {
            knots,
            vectors,
            range: None,
        })
    }

    /// The field with the parameter box of the surface it was made on, `[[u0, u1], [v0, v1]]`,
    /// which [`Self::new`] can't know: the knots are on `[0, 1]`. [`Self::from_moves`] gives its
    /// base's. It changes nothing of [`Self::apply`]; it lets a caller tell that the surface has
    /// another box now ([`Self::range_changed`]).
    ///
    /// # Errors
    ///
    /// [`FieldError::Shape`] for a box not finite or with no width along an axis.
    pub fn with_range(self, range: [[f64; 2]; 2]) -> Result<Self, FieldError> {
        let held = range
            .iter()
            .all(|&[a, b]| a.is_finite() && b.is_finite() && a < b);
        if !held {
            return Err(FieldError::Shape);
        }
        Ok(Self {
            range: Some(range),
            ..self
        })
    }

    /// The parameter box of the surface the field was made on, where that is known.
    #[must_use]
    pub const fn range(&self) -> Option<[[f64; 2]; 2]> {
        self.range
    }

    /// Whether the field is known to be made on another parameter box than `base` has: an end
    /// farther off than [`KNOT_TOL`] of the box's width along that axis, the narrower of the two,
    /// and two rounding steps of the largest end, wherever the box lies. `false` for a field that
    /// holds no box, whatever `base`'s is.
    #[must_use]
    pub fn range_changed(&self, base: &NurbsSurface<3>) -> bool {
        let (Some(was), Some(now)) = (self.range, range_of(base)) else {
            return false;
        };
        was.iter().zip(&now).any(|(&[a, b], &[c, d])| {
            let far = [a, b, c, d].iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let tol = KNOT_TOL * (b - a).min(d - c) + 2.0 * (far.next_up() - far);
            (a - c).abs() > tol || (b - d).abs() > tol
        })
    }

    /// The field of control points of `base` moved by `moves` (net index, displacement), every
    /// other point still: on `base`'s own basis, so [`Self::apply`] to `base` gives exactly
    /// the moved net (a rational `base` its points moved, their weights kept). Two moves of
    /// one point add.
    ///
    /// # Errors
    ///
    /// [`FieldError::NotFinite`] for a move not finite, [`FieldError::OutsideNet`] for a point
    /// past the net, [`FieldError::Held`] for a point `locks` holds (checked in the order
    /// given); [`FieldError::Shape`] for knots that span nothing.
    pub fn from_moves(
        base: &NurbsSurface<3>,
        moves: &[(Index, [f64; 3])],
        locks: Locks,
    ) -> Result<Self, FieldError> {
        let dims = (base.points().nrows(), base.points().ncols());
        let mut vectors = Net::new(dims.0, dims.1, vec![[0.0; 3]; dims.0 * dims.1])
            .map_err(|_| FieldError::Shape)?;
        for &((i, j), by) in moves {
            if !by.iter().all(|x| x.is_finite()) {
                return Err(FieldError::NotFinite);
            }
            let cell = vectors
                .row_mut(i)
                .and_then(|row| row.get_mut(j))
                .ok_or(FieldError::OutsideNet { row: i, column: j })?;
            if locks.holds((i, j), dims) {
                return Err(FieldError::Held { row: i, column: j });
            }
            for (c, d) in cell.iter_mut().zip(by) {
                *c += d;
            }
        }
        let knots = AXES.map(|a| {
            let k = base.knot_vector(a);
            normalised(k.knots())
                .and_then(|n| KnotVector::new(k.degree(), n).ok())
                .ok_or(FieldError::Shape)
        });
        let [ku, kv] = knots;
        Ok(Self {
            knots: [ku?, kv?],
            vectors,
            range: range_of(base),
        })
    }

    /// The field with the points `weights` names (net index, weight) moved by `by` more, each by
    /// its weight of it: 1 all the way, 0.5 half of it, below 0 the other way. On the field's own
    /// net and knots, so an edit made of several such moves is the sum of them, and one of them can
    /// be made again with another `by`. No points give the field back as it is.
    ///
    /// The field does not keep the locks it was made with, so `locks` is given again: a point a
    /// locked side holds is refused, whatever its weight, as [`Self::from_moves`] refuses it. That
    /// one adds two moves of one point; here a point is named once, as its weight is its share of
    /// one move.
    ///
    /// # Errors
    ///
    /// [`FieldError::NotFinite`] for a weight, a displacement or a sum that is not finite,
    /// [`FieldError::OutsideNet`] for a point past the net, [`FieldError::Held`] for a point `locks`
    /// holds, [`FieldError::Twice`] for a point named twice (checked in the order given).
    pub fn plus(
        &self,
        weights: &[(Index, f64)],
        by: [f64; 3],
        locks: Locks,
    ) -> Result<Self, FieldError> {
        if !by.iter().all(|x| x.is_finite()) {
            return Err(FieldError::NotFinite);
        }
        let mut vectors = self.vectors.clone();
        let dims = (vectors.nrows(), vectors.ncols());
        let mut seen = BTreeSet::new();
        for &((i, j), weight) in weights {
            let cell = vectors
                .row_mut(i)
                .and_then(|row| row.get_mut(j))
                .ok_or(FieldError::OutsideNet { row: i, column: j })?;
            if locks.holds((i, j), dims) {
                return Err(FieldError::Held { row: i, column: j });
            }
            if !seen.insert((i, j)) {
                return Err(FieldError::Twice { row: i, column: j });
            }
            for (c, d) in cell.iter_mut().zip(by) {
                *c += weight * d;
            }
            if !(weight.is_finite() && cell.iter().all(|x| x.is_finite())) {
                return Err(FieldError::NotFinite);
            }
        }
        Ok(Self {
            knots: self.knots.clone(),
            vectors,
            range: self.range,
        })
    }

    /// The u and v degrees.
    #[must_use]
    pub fn degrees(&self) -> [usize; 2] {
        self.knots.each_ref().map(KnotVector::degree)
    }

    /// The knots along `axis`, on `[0, 1]`.
    #[must_use]
    pub fn knots(&self, axis: ParamAxis) -> &[f64] {
        match axis {
            ParamAxis::U => self.knots[0].knots(),
            ParamAxis::V => self.knots[1].knots(),
        }
    }

    /// The displacement vectors, row `i` the vectors of u index `i`.
    #[must_use]
    pub const fn vectors(&self) -> &Net<[f64; 3]> {
        &self.vectors
    }

    /// Whether the field moves nothing.
    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.vectors.points().iter().flatten().all(|&x| x == 0.0)
    }

    /// Whether the field is on `base`'s own net: the same degrees, the same counts and the
    /// same knots, mapped onto `[0, 1]` (within [`KNOT_TOL`]).
    #[must_use]
    pub fn on_net(&self, base: &NurbsSurface<3>) -> bool {
        let net = base.points();
        (self.vectors.nrows(), self.vectors.ncols()) == (net.nrows(), net.ncols())
            && AXES.iter().zip(&self.knots).all(|(&a, mine)| {
                let k = base.knot_vector(a);
                mine.degree() == k.degree()
                    && normalised(k.knots()).is_some_and(|theirs| {
                        theirs.len() == mine.knots().len()
                            && theirs
                                .iter()
                                .zip(mine.knots())
                                .all(|(x, y)| (x - y).abs() <= KNOT_TOL)
                    })
            })
    }

    /// `base`'s control points each moved by the field's vector at its index, the weights
    /// kept: [`Self::apply`] on a rational surface.
    fn moved_points(&self, base: &NurbsSurface<3>) -> Result<NurbsSurface<3>, FieldError> {
        if !self.on_net(base) {
            return Err(FieldError::OtherNet);
        }
        let mut net = base.points().clone();
        for (i, row) in self.vectors.rows().enumerate() {
            let to = net.row_mut(i).ok_or(FieldError::OtherNet)?;
            for (p, d) in to.iter_mut().zip(row) {
                for (x, dx) in p.iter_mut().zip(d) {
                    *x += dx;
                }
            }
        }
        Ok(base.with_points(net)?)
    }

    /// The field as a polynomial surface over `u` by `v`: its points the displacements.
    fn surface_over(&self, u: [f64; 2], v: [f64; 2]) -> Result<NurbsSurface<3>, FieldError> {
        let [ku, kv] = &self.knots;
        let ku =
            KnotVector::new(ku.degree(), mapped(ku.knots(), u)).map_err(|_| FieldError::Shape)?;
        let kv =
            KnotVector::new(kv.degree(), mapped(kv.knots(), v)).map_err(|_| FieldError::Shape)?;
        Ok(NurbsSurface::new(ku, kv, self.vectors.clone(), None)?)
    }

    /// `base` displaced by the field over its own parameter box: `S(u, v) + D(u, v)`, as one
    /// B-spline surface on the union of both knot vectors (a knot of the field's within the
    /// knot tolerance of one of `base`'s taken as `base`'s) at the higher of both degrees. A
    /// rational `base` takes the field only on the net it was made on ([`Self::on_net`]):
    /// each control point moved by its vector, its weight kept. On `base`'s own net the result
    /// is `base`'s net with each vector added, its knots `base`'s bit for bit.
    ///
    /// # Errors
    ///
    /// [`FieldError::OtherNet`] for a rational `base` on another net; [`FieldError::Merge`]
    /// for knots that do not merge; [`FieldError::Surface`] for an elevation or insertion the
    /// surface refuses, or a sum not finite.
    pub fn apply(&self, base: &NurbsSurface<3>) -> Result<NurbsSurface<3>, FieldError> {
        let [_, sum] = self.apply_on_joint_net(base)?;
        Ok(sum)
    }

    /// [`Self::apply`] with the surface it is added to on the same net: `[S, S + D]`, `S` being
    /// `base` itself on the higher of both degrees and the union of both knot vectors (the
    /// surface `base` is, its net finer), so that the two nets differ by the displacements alone.
    /// A rational `base`, or one the field is on already, is given back as it is.
    ///
    /// # Errors
    ///
    /// As [`Self::apply`].
    pub fn apply_on_joint_net(
        &self,
        base: &NurbsSurface<3>,
    ) -> Result<[NurbsSurface<3>; 2], FieldError> {
        if base.is_rational() {
            return Ok([base.clone(), self.moved_points(base)?]);
        }
        let ends = |a: ParamAxis| {
            let k = base.knots(a);
            match (k.first(), k.last()) {
                (Some(&lo), Some(&hi)) => Ok([lo, hi]),
                _ => Err(FieldError::Shape),
            }
        };
        let (bu, bv) = (ends(ParamAxis::U)?, ends(ParamAxis::V)?);
        let field = self.surface_over(bu, bv)?;
        // One degree each way, then one knot vector each way: both exact edits.
        let (p, q) = (
            base.degree(ParamAxis::U).max(field.degree(ParamAxis::U)),
            base.degree(ParamAxis::V).max(field.degree(ParamAxis::V)),
        );
        let mut a = raised(raised(base.clone(), p, ParamAxis::U)?, q, ParamAxis::V)?;
        let mut b = raised(raised(field, p, ParamAxis::U)?, q, ParamAxis::V)?;
        for (axis, [lo, hi]) in [(ParamAxis::U, bu), (ParamAxis::V, bv)] {
            let tol = knot_tol([lo, hi]);
            let into_a = missing(a.knots(axis), b.knots(axis), tol);
            // The field takes the surface's own values for the knots they share, so both end
            // on one knot vector, bit for bit.
            let into_b = missing(b.knots(axis), a.knots(axis), tol);
            a = refined(a, &into_a, axis)?;
            b = refined(b, &into_b, axis)?;
            let (ka, kb) = (a.knots(axis), b.knots(axis));
            if ka.len() != kb.len() || ka.iter().zip(kb).any(|(x, y)| (x - y).abs() > tol) {
                return Err(FieldError::Merge);
            }
        }
        let (na, nb) = (a.points(), b.points());
        if (na.nrows(), na.ncols()) != (nb.nrows(), nb.ncols()) {
            return Err(FieldError::Merge);
        }
        let sum = na.zip_map(nb, |s, d| [s[0] + d[0], s[1] + d[1], s[2] + d[2]]);
        let sum = a.with_points(sum)?;
        Ok([a, sum])
    }

    /// How many points the net of [`Self::apply`] on a polynomial `base` has, `[rows, columns]`,
    /// counted from both nets' knots before any is raised or inserted: along each axis the knots
    /// of either at the higher of both degrees, and those it lacks of the other's. Where the two
    /// don't come out alike, and [`Self::apply`] refuses them, it is the longer one. `None` past
    /// the count's range.
    #[must_use]
    pub fn joint_dims(&self, base: &NurbsSurface<3>) -> Option<[usize; 2]> {
        let along = |axis: ParamAxis, mine: &KnotVector| -> Option<usize> {
            let theirs = base.knot_vector(axis);
            let ends = [*theirs.knots().first()?, *theirs.knots().last()?];
            let tol = knot_tol(ends);
            let p = theirs.degree().max(mine.degree());
            let a = raised_multiplicities(theirs.knots(), tol, p - theirs.degree());
            let b = raised_multiplicities(&mapped(mine.knots(), ends), tol, p - mine.degree());
            let held = |own: &[(f64, usize)], other: &[(f64, usize)]| {
                let more = lacking(own, other, ends, tol);
                let mut all = own.iter().chain(&more).map(|&(_, m)| m);
                all.try_fold(0_usize, usize::checked_add)
            };
            held(&a, &b)?.max(held(&b, &a)?).checked_sub(p + 1)
        };
        let [u, v] = &self.knots;
        Some([along(ParamAxis::U, u)?, along(ParamAxis::V, v)?])
    }
}

/// The stations along `axis` of `s` that decide whether two of its curves are one: `degree +
/// 1` evenly spread parameters on each span of its box, ends included. Two polynomials of
/// that degree that agree there agree all along the span.
fn stations(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
    let k = s.knot_vector(axis);
    let steps = u32::try_from(k.degree().max(1)).unwrap_or(u32::MAX);
    let breaks: Vec<f64> = k.breakpoints().map(|(t, _)| t).collect();
    let mut out = Vec::new();
    for w in breaks.windows(2) {
        if let [a, b] = *w {
            for i in 0..=steps {
                out.push(a + (b - a) * f64::from(i) / f64::from(steps));
            }
        }
    }
    out
}

/// Which sides of the box of `base` moved in `displaced`, the surface [`OffsetField::apply`]
/// made of it (`[u_min, u_max, v_min, v_max]`, as [`Locks`] names them): each side's boundary
/// curve read on both at the stations of `displaced`'s knots (which hold `base`'s, at least at
/// its degrees), a side still where every station lies within a rounding of where it was.
/// The field's own rows are not read: a field whose knots are not clamped moves a side whose
/// row is zero. The pin's kernel `offset_field::moved_sides`.
///
/// # Errors
///
/// [`FieldError::Boxes`] for surfaces on different boxes; [`FieldError::Surface`] for an
/// evaluation the surface refuses.
pub fn moved_sides(
    base: &NurbsSurface<3>,
    displaced: &NurbsSurface<3>,
) -> Result<[bool; 4], FieldError> {
    if base.domain() != displaced.domain() {
        return Err(FieldError::Boxes);
    }
    let (su, sv) = (
        stations(displaced, ParamAxis::U),
        stations(displaced, ParamAxis::V),
    );
    let (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) =
        (su.first(), su.last(), sv.first(), sv.last())
    else {
        return Err(FieldError::Boxes);
    };
    // the high end is read from its own span
    let side = |t: f64, end: f64| {
        if t >= end {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let moved = |uvs: &mut dyn Iterator<Item = (f64, f64)>| -> Result<bool, FieldError> {
        for (u, v) in uvs {
            let at = [side(u, u1), side(v, v1)];
            let (p, q) = (base.point([u, v], at)?, displaced.point([u, v], at)?);
            let scale = p.iter().chain(&q).fold(1.0_f64, |m, c| m.max(c.abs()));
            let off = p
                .iter()
                .zip(&q)
                .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
            if off > SIDE_ROUNDING * scale {
                return Ok(true);
            }
        }
        Ok(false)
    };
    Ok([
        moved(&mut sv.iter().map(|&v| (u0, v)))?,
        moved(&mut sv.iter().map(|&v| (u1, v)))?,
        moved(&mut su.iter().map(|&u| (u, v0)))?,
        moved(&mut su.iter().map(|&u| (u, v1)))?,
    ])
}

#[cfg(test)]
#[path = "offset_field_tests.rs"]
mod tests;
