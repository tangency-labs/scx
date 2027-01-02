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
use scx_num::expansion::Expansion;
use scx_nurbs::{Approach, KnotVector};

use crate::net_edit::Index;
use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// How far, relative to the coordinates, a point of a still side may read off where it was:
/// the rounding of the knot insertion and degree raising the field's sum is made with (the
/// pin's `SIDE_ROUNDING`).
const SIDE_ROUNDING: f64 = 1e-12;

/// How far apart, in fractions of the range, a knot of the field's and one of a surface's may be and
/// still be taken as one (the pin's `KNOT_TOL`), where that leaves the displacement as it is too
/// ([`FOLLOWS`]).
const KNOT_TOL: f64 = 1e-12;

/// How far the displacement may be off, in mm, because a knot of the field's lies a little off its
/// place on a surface's range: a tenth of the resolution.
const FOLLOWS: f64 = 1e-6;

/// The most that an end of a box may be off for its rounding and the box still be the same, in
/// fractions of its width.
const RANGE_TOL: f64 = 1e-9;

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
    /// The field's knots and the surface's could not be put on one vector: the field's can't be
    /// placed on the surface's range closely enough, or can't be told apart there.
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

/// How far each of `knots` may lie off its place for a field of degree `p` whose vectors are at most
/// `longest` long to stay within [`FOLLOWS`], along both axes together.
///
/// A knot moved by `d` changes the field by a sum of `d (c_i - c_(i-1)) / (t_(i+p) - t_i)` over the
/// spans that hold it, each on a basis function of the net with that knot put in once more. Those
/// functions add up to 1 at most, at most `2 p + 2` knots count at one place, two vectors differ by
/// `2 longest` at most, and a width of `p` spans at least halves while no knot moves by more than a
/// quarter of it.
fn leeway(knots: &[f64], p: usize, longest: f64) -> Vec<f64> {
    let count = knots.len().saturating_sub(p + 1);
    let widths: Vec<f64> = knots
        .iter()
        .zip(knots.iter().skip(p))
        .map(|(a, b)| b - a)
        .collect();
    let share = FOLLOWS / (16.0 * (p as f64 + 1.0) * longest);
    (0..knots.len())
        .map(|k| {
            let held = k.saturating_sub(p).max(1)..(k + 1).min(count);
            let least = widths.get(held).unwrap_or_default().iter().copied();
            least.fold(1.0, f64::min) * share.min(0.25)
        })
        .collect()
}

/// The distinct values of a non-decreasing knot vector with their multiplicities.
fn multiplicities(knots: &[f64]) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &k in knots {
        match out.last_mut() {
            Some((value, count)) if *value == k => *count += 1,
            _ => out.push((k, 1)),
        }
    }
    out
}

/// The inner knots `a` lacks to hold every knot of `b` at its multiplicity in `b`, each value with
/// how many times.
fn missing(a: &[f64], b: &[f64]) -> Vec<(f64, usize)> {
    let (Some(&first), Some(&last)) = (a.first(), a.last()) else {
        return Vec::new();
    };
    lacking(&multiplicities(a), &multiplicities(b), [first, last])
}

/// [`missing`] for knots given by their [`multiplicities`]. At an end, `first` or `last`, nothing is
/// lacking, however many knots are needed there.
fn lacking(have: &[(f64, usize)], needed: &[(f64, usize)], ends: [f64; 2]) -> Vec<(f64, usize)> {
    let inner = needed.iter().filter(|(value, _)| !ends.contains(value));
    inner
        .filter_map(|&(value, need)| {
            let at = have.partition_point(|&(v, _)| v < value);
            let own = have.get(at).filter(|(v, _)| *v == value);
            let times = need.saturating_sub(own.map_or(0, |&(_, c)| c));
            (times > 0).then_some((value, times))
        })
        .collect()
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
    /// and two rounding steps of the largest end, but never than 1e-9 of that width: where a rounding
    /// step is more, any other end is another box. A surface turned over along an axis whose box is
    /// its own mirror image, `[-1, 1]` say, has the same box, and that can't be told. `false` for a field that
    /// holds no box, whatever `base`'s is.
    #[must_use]
    pub fn range_changed(&self, base: &NurbsSurface<3>) -> bool {
        let (Some(was), Some(now)) = (self.range, range_of(base)) else {
            return false;
        };
        was.iter().zip(&now).any(|(&[a, b], &[c, d])| {
            let far = [a, b, c, d].iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let width = (b - a).min(d - c);
            let tol = (KNOT_TOL * width + 2.0 * (far.next_up() - far)).min(RANGE_TOL * width);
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
    /// given); [`FieldError::Shape`] for knots that span nothing; [`FieldError::Merge`] where the
    /// knots in fractions of the range don't say closely enough where `base`'s lie for vectors this
    /// long ([`Self::on_net`]): the field could not be added to `base` again.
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
        let field = Self {
            knots: [ku?, kv?],
            vectors,
            range: range_of(base),
        };
        if !field.on_net(base) {
            return Err(FieldError::Merge);
        }
        Ok(field)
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

    /// Whether the field is on `base`'s own net: the same degrees, the same counts and the same
    /// knots, each at its fraction of `base`'s box, as [`Self::apply`] takes knots for the same.
    #[must_use]
    pub fn on_net(&self, base: &NurbsSurface<3>) -> bool {
        let net = base.points();
        let alike = (self.vectors.nrows(), self.vectors.ncols()) == (net.nrows(), net.ncols())
            && AXES.iter().zip(&self.knots).all(|(&a, mine)| {
                let k = base.knot_vector(a);
                mine.degree() == k.degree() && mine.knots().len() == k.knots().len()
            });
        alike
            && AXES
                .iter()
                .all(|&a| self.knots_on(base, a).is_some_and(|k| k == base.knots(a)))
    }

    /// The field's knots along `axis` on `base`'s range, in its parameter. A knot's place is its
    /// fraction of the range, taken exactly; a number stands for it where it lies so close to that
    /// place that the displacement stays within [`FOLLOWS`] of what it was. A knot of `base`'s that
    /// does, and is within [`KNOT_TOL`], is the field's knot; else the field's goes to its own place.
    /// `None` where no number lies that close: far from 0 they are too far apart.
    ///
    /// That a knot of `base`'s reads as the same fraction is not enough: on `[-1, 1]` both 0 and 1e-16
    /// read 0.5. Nor is it that the field was made with that knot: one place counts for a saved knot on
    /// every net, so that no two of them read it differently.
    fn knots_on(&self, base: &NurbsSurface<3>, axis: ParamAxis) -> Option<Vec<f64>> {
        let mine = match axis {
            ParamAxis::U => &self.knots[0],
            ParamAxis::V => &self.knots[1],
        };
        let (p, mine) = (mine.degree(), mine.knots());
        let theirs = base.knots(axis);
        let (a, b) = (*theirs.first()?, *theirs.last()?);
        if !((b - a).is_finite() && a < b) {
            return None;
        }
        let width = Expansion::difference(b, a);
        let out: Option<Vec<f64>> = mine
            .iter()
            .zip(leeway(mine, p, self.longest(base)))
            .enumerate()
            .map(|(i, (&m, most))| {
                if m <= 0.0 {
                    return Some(a);
                }
                if m >= 1.0 {
                    return Some(b);
                }
                let place = width.mul(&Expansion::of(m)).add(&Expansion::of(a));
                let off = |k: f64| place.sub(&Expansion::of(k)).quotient(&width).abs();
                let is = |k: f64| off(k) <= most.min(KNOT_TOL);
                // On a net of as many knots the one at the same index comes first, so that knots
                // closer together than the displacement can tell stay as they are.
                let same = theirs.get(i).filter(|_| theirs.len() == mine.len());
                if let Some(&k) = same.filter(|&&k| is(k)) {
                    return Some(k);
                }
                let own = place.quotient(&Expansion::of(1.0));
                let at = theirs.partition_point(|&k| k < own);
                let near = [Some(at), at.checked_sub(1)].into_iter().flatten();
                let near = near.filter_map(|i| theirs.get(i).copied());
                let near = near.min_by(|&x, &y| off(x).total_cmp(&off(y)));
                if let Some(k) = near.filter(|&k| is(k)) {
                    return Some(k);
                }
                (off(own) <= most).then_some(own)
            })
            .collect();
        out.filter(|k| k.is_sorted())
    }

    /// The most a vector of the field moves a place of `base`, or moves it more beside another, in
    /// mm: the longest vector's length, and for a rational `base` twice that times the ratio of its
    /// largest to its smallest weight.
    fn longest(&self, base: &NurbsSurface<3>) -> f64 {
        let vectors = self.vectors.points().iter();
        let longest = vectors
            .map(|v| v.iter().map(|x| x * x).sum::<f64>())
            .fold(0.0, f64::max)
            .sqrt();
        let Some(w) = base.weights() else {
            return longest;
        };
        let (least, most) = w
            .points()
            .iter()
            .fold((f64::INFINITY, 0.0), |(a, b), &w| (w.min(a), w.max(b)));
        2.0 * longest * most / least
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

    /// The field as a polynomial surface on the knots `u` and `v`: its points the displacements.
    fn surface_on(&self, u: Vec<f64>, v: Vec<f64>) -> Result<NurbsSurface<3>, FieldError> {
        let [p, q] = self.degrees();
        let ku = KnotVector::new(p, u).map_err(|_| FieldError::Merge)?;
        let kv = KnotVector::new(q, v).map_err(|_| FieldError::Merge)?;
        Ok(NurbsSurface::new(ku, kv, self.vectors.clone(), None)?)
    }

    /// `base` displaced by the field over its own parameter box: `S(u, v) + D(u, v)`, as one
    /// B-spline surface on the union of both knot vectors at the higher of both degrees. A knot of the
    /// field's within 1e-12 of the range of one of `base`'s is taken as `base`'s where that moves no
    /// displacement by more than a tenth of the resolution; else both stay, so that on a range far
    /// from 0 one that both share can be held twice, a rounding step apart: a row more, the same
    /// surface. The field is read in fractions of `base`'s box, whichever way it runs. A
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
        let on = |a: ParamAxis| self.knots_on(base, a).ok_or(FieldError::Merge);
        let field = self.surface_on(on(ParamAxis::U)?, on(ParamAxis::V)?)?;
        // One degree each way, then one knot vector each way: both exact edits.
        let (p, q) = (
            base.degree(ParamAxis::U).max(field.degree(ParamAxis::U)),
            base.degree(ParamAxis::V).max(field.degree(ParamAxis::V)),
        );
        let mut a = raised(raised(base.clone(), p, ParamAxis::U)?, q, ParamAxis::V)?;
        let mut b = raised(raised(field, p, ParamAxis::U)?, q, ParamAxis::V)?;
        for axis in AXES {
            let into_a = missing(a.knots(axis), b.knots(axis));
            let into_b = missing(b.knots(axis), a.knots(axis));
            a = refined(a, &into_a, axis)?;
            b = refined(b, &into_b, axis)?;
            if a.knots(axis) != b.knots(axis) {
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
            let p = theirs.degree().max(mine.degree());
            // Every distinct value is held once more for each degree raised.
            let raised = |knots: &[f64], by: usize| -> Vec<(f64, usize)> {
                let all = multiplicities(knots).into_iter();
                all.map(|(value, count)| (value, count + by)).collect()
            };
            let a = raised(theirs.knots(), p - theirs.degree());
            let b = raised(&self.knots_on(base, axis)?, p - mine.degree());
            let held = |own: &[(f64, usize)], other: &[(f64, usize)]| {
                let more = lacking(own, other, ends);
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
