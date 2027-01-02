// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_match.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: positions are `Point3` and directions `Vec3`; a surface's derivatives are
// `scx_num::jet::SurfaceJet<Vec3, 2>` (what `Surface::jet` gives), where the pin had its own
// `SurfaceJet` with `normal` and `curvature` methods: those two are [`jet_normal`] and
// [`jet_curvature`] here, the pin's arithmetic and its relative cut-offs (`1e-20` on the
// normal, `1e-16` on the first fundamental form); the damped fit is
// `scx_num::regularized::damped_least_squares` (the pin's `regularized_fit::solve`), its
// refusals `FormsError::Fit`; unit directions keep the pin's `1e-9` cut off
// (`curves::PinUnit`).
//! The numerical constraints of one damped Form Match iteration: a Form's boundary pulled onto
//! a target curve or support surface in position (G0), tangent plane (G1) and curvature (G2).
//! The caller orders the controls that move and supplies each one's influence on the point
//! and derivatives at every station ([`step`]); topology and accepting the fit are the
//! caller's.

use crate::curves::PinUnit as _;
use scx_num::fmath;
use scx_num::jet::SurfaceJet;
use scx_num::regularized::damped_least_squares;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{FormsError, Result, invalid};

const OP: &str = "matching";

fn bad(why: &'static str) -> FormsError {
    invalid(OP, why)
}

/// A surface's point and partials to second order.
pub type Jet = SurfaceJet<Vec3, 2>;

/// The source's differential directions at a station, and whether it locks position.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// The direction across the boundary, in chart coordinates.
    pub across: [f64; 2],
    /// Whether the target has a tangent-plane condition here.
    pub differential: bool,
    /// The sign that orients the target's tangent.
    pub direction: f64,
    /// Whether this station fixes all three position components.
    pub vertex: bool,
}

/// The exact target and its support's derivatives at one station.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Target {
    /// A true corner, without one tangent or normal.
    pub corner: bool,
    /// The boundary point.
    pub point: Point3,
    /// The boundary tangent, before orientation.
    pub tangent: Vec3,
    /// The oriented support normal.
    pub normal: Vec3,
    /// The support surface's derivatives, in the target's frame.
    pub support: Jet,
}

/// The partials `[S, Su, Sv, Suu, Suv, Svv]` of a second-order jet.
fn partials(jet: &Jet) -> [Vec3; 6] {
    // A second-order jet holds every `(i, j)` with `i + j <= 2`: the zero is never read.
    let d = |i, j| jet.get(i, j).unwrap_or(Vec3::ZERO);
    [jet.point(), d(1, 0), d(0, 1), d(2, 0), d(1, 1), d(0, 2)]
}

/// The relative cut-off of a normal: `|Su × Sv|² <= 1e-20 |Su|² |Sv|²` has none (the pin's).
const NORMAL_CUT: f64 = 1e-20;
/// The relative cut-off of the first fundamental form's determinant (the pin's).
const FORM_CUT: f64 = 1e-16;

/// `v` scaled to its largest coordinate, then made unit (the pin's `normal::direction`).
fn direction(v: Vec3) -> Option<Vec3> {
    let scale = v.x.abs().max(v.y.abs()).max(v.z.abs());
    if !(scale > 0.0 && scale.is_finite()) {
        return None;
    }
    let v = v / scale;
    Some(v / v.length())
}

/// The unit normal `Su × Su` of a jet in parameter orientation, if its tangents span a plane
/// (the pin's `SurfaceJet::normal`): the plain cross product where it and the relative test
/// are representable, the tangents rescaled first where their sizes under- or overflow.
#[must_use]
pub fn jet_normal(jet: &Jet) -> Option<Vec3> {
    let [_, a, b, ..] = partials(jet);
    let n = a.cross(b);
    let scale = a.length_squared() * b.length_squared();
    if scale.is_normal() && n.length_squared().is_normal() {
        if n.length_squared() <= NORMAL_CUT * scale {
            return None;
        }
        if let Some(unit) = n.pin_unit() {
            return Some(unit);
        }
    }
    let n = direction(a)?.cross(direction(b)?);
    if n.length_squared() > NORMAL_CUT {
        direction(n)
    } else {
        None
    }
}

/// The second fundamental form of a jet on two world tangent directions `a` and `b` (the
/// pin's `SurfaceJet::curvature`): for unit square directions, entries of the curvature
/// tensor. `None` for a direction not finite, degenerate tangents or no normal.
#[must_use]
pub fn jet_curvature(jet: &Jet, a: Vec3, b: Vec3) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() {
        return None;
    }
    let [_, du, dv, duu, duv, dvv] = partials(jet);
    let (e, f, g) = (du.length_squared(), du.dot(dv), dv.length_squared());
    let determinant = e * g - f * f;
    if determinant <= FORM_CUT * e * g || !determinant.is_finite() {
        return None;
    }
    let coefficients = |v: Vec3| {
        [
            (v.dot(du) * g - v.dot(dv) * f) / determinant,
            (v.dot(dv) * e - v.dot(du) * f) / determinant,
        ]
    };
    let ([au, av], [bu, bv]) = (coefficients(a), coefficients(b));
    let value = jet_normal(jet)?.dot(duu * (au * bu) + duv * (au * bv + av * bu) + dvv * (av * bv));
    value.is_finite().then_some(value)
}

/// Continue three inward control rows with the same quadratic finite difference:
/// `3 point - 3 inward + second`.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a point or answer not finite.
pub fn quadratic_extension(point: Point3, inward: Point3, second: Point3) -> Result<Point3> {
    let out = (point.to_vec() * 3.0 - inward.to_vec() * 3.0 + second.to_vec()).to_point();
    if !point.is_finite() || !inward.is_finite() || !second.is_finite() || !out.is_finite() {
        return Err(bad("non-finite Match continuation"));
    }
    Ok(out)
}

/// The share of the position tolerance within which an original target keeps its exact
/// station (the pin's).
const RETAIN: f64 = 0.1;

/// Whether an original target is near enough to keep its exact station.
#[must_use]
pub fn retain_station(point: Point3, target: Point3, position_tolerance: f64) -> bool {
    point.is_finite() && target.is_finite() && point.distance(target) <= position_tolerance * RETAIN
}

/// The golden-section steps of [`closest`] (the pin's).
const GOLDEN_STEPS: usize = 48;

/// The station of a closed boundary nearest `point`: a golden-section search over the
/// boundary's fraction, read from `interval[0]` for `interval[1]` of a turn (wrapping past
/// one), then the nearer of the search's two last stations and the two ends. `at`'s error
/// is passed on as it is.
///
/// # Errors
///
/// `at`'s.
pub fn closest<T, E>(
    point: Point3,
    interval: [f64; 2],
    at: impl Fn(f64) -> core::result::Result<T, E>,
    position: impl Fn(&T) -> Point3,
) -> core::result::Result<T, E> {
    let [start, length] = interval;
    let sample = |t: f64| at((start + length * t).rem_euclid(1.0));
    let (mut a, mut b) = (0.0, 1.0);
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut c, mut d) = (b - ratio * (b - a), a + ratio * (b - a));
    let (mut pc, mut pd) = (sample(c)?, sample(d)?);
    for _ in 0..GOLDEN_STEPS {
        if position(&pc).distance(point) <= position(&pd).distance(point) {
            b = d;
            d = c;
            pd = pc;
            c = b - ratio * (b - a);
            pc = sample(c)?;
        } else {
            a = c;
            c = d;
            pc = pd;
            d = a + ratio * (b - a);
            pd = sample(d)?;
        }
    }
    let mut best = sample(0.0)?;
    for candidate in [sample(1.0)?, pc, pd] {
        if position(&candidate)
            .distance(point)
            .total_cmp(&position(&best).distance(point))
            .is_lt()
        {
            best = candidate;
        }
    }
    Ok(best)
}

/// The smallest model diagonal the curvature scale assumes (the pin's).
const MIN_DIAGONAL: f64 = 1e-6;

/// The residual of a matched jet against its target: the position distance, the tangent
/// plane angle in degrees (`order >= 1`, not at a corner) and the relative curvature error
/// (`order == 2`), scaled by the target's curvature or the inverse of the model `diagonal`.
///
/// # Errors
///
/// [`FormsError::Invalid`] for an input or answer not finite, an order above 2, or a jet or
/// support with no normal, tangent plane or curvature where the order needs one.
pub fn residual(jet: &Jet, target: &Target, order: usize, diagonal: f64) -> Result<[f64; 3]> {
    let mut out = [jet.point().to_point().distance(target.point), 0.0, 0.0];
    let [position, angle, curvature] = &mut out;
    if !position.is_finite() || !diagonal.is_finite() || diagonal < 0.0 || order > 2 {
        return Err(bad("invalid Match residual input"));
    }
    if order == 0 || target.corner {
        return Ok(out);
    }
    let normal =
        jet_normal(jet).ok_or_else(|| bad("Match produced a singular boundary surface"))?;
    let target_normal = target
        .normal
        .pin_unit()
        .ok_or_else(|| bad("Match support has no normal"))?;
    *angle = fmath::acos(normal.dot(target_normal).abs().clamp(0.0, 1.0)).to_degrees();
    if order < 2 {
        return Ok(out);
    }
    let a = target
        .tangent
        .pin_unit()
        .ok_or_else(|| bad("Match support has no boundary tangent"))?;
    let b = target_normal
        .cross(a)
        .pin_unit()
        .ok_or_else(|| bad("Match support has no tangent plane"))?;
    let mut error = 0.0;
    let mut reference = 0.0;
    let source_sign = if normal.dot(target_normal) < 0.0 {
        -1.0
    } else {
        1.0
    };
    let target_sign = if jet_normal(&target.support)
        .ok_or_else(|| bad("singular Match support"))?
        .dot(target_normal)
        < 0.0
    {
        -1.0
    } else {
        1.0
    };
    for (u, v, weight) in [(a, a, 1.0), (a, b, 2.0), (b, b, 1.0)] {
        let source =
            jet_curvature(jet, u, v).ok_or_else(|| bad("invalid matched curvature"))? * source_sign;
        let target = jet_curvature(&target.support, u, v)
            .ok_or_else(|| bad("support curvature is unavailable"))?
            * target_sign;
        error += fmath::powi(source - target, 2) * weight;
        reference += fmath::powi(target, 2) * weight;
    }
    *curvature = error.sqrt() / reference.sqrt().max(1.0 / diagonal.max(MIN_DIAGONAL));
    if out.iter().any(|v| !v.is_finite()) {
        return Err(bad("invalid Match residual"));
    }
    Ok(out)
}

/// The most controls a Match moves, and stations it reads (the pin's).
pub const MAX_CONTROLS: usize = 256;

/// The reflection partners among the solve's ordered controls, and the axis whose sign the
/// reflection turns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MirrorColumns {
    partners: Vec<usize>,
    axis: usize,
}

impl MirrorColumns {
    /// The reflection pairing each control `i` with `partners[i]`, turning the sign of
    /// coordinate `axis` (0, 1 or 2).
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] for an axis past 2, more than [`MAX_CONTROLS`] controls, or a
    /// pairing that is not an involution.
    pub fn new(partners: Vec<usize>, axis: usize) -> Result<Self> {
        if axis >= 3
            || partners.len() > MAX_CONTROLS
            || partners
                .iter()
                .enumerate()
                .any(|(index, &partner)| partners.get(partner) != Some(&index))
        {
            return Err(bad("invalid Match mirror columns"));
        }
        Ok(Self { partners, axis })
    }

    /// `row` (three columns per control) made symmetric: each pair's columns averaged, the
    /// mirrored axis with its sign turned.
    fn project(&self, row: &mut [f64]) -> Result<()> {
        let column = || bad("invalid Match mirror column");
        for (i, &partner) in self.partners.iter().enumerate().filter(|&(i, p)| i <= *p) {
            for axis in 0..3 {
                let (a, b) = (3 * i + axis, 3 * partner + axis);
                let sign = if axis == self.axis { -1.0 } else { 1.0 };
                let va = *row.get(a).ok_or_else(column)?;
                let vb = *row.get(b).ok_or_else(column)?;
                let value = (va + sign * vb) * 0.5;
                *row.get_mut(a).ok_or_else(column)? = value;
                *row.get_mut(b).ok_or_else(column)? = sign * value;
            }
        }
        Ok(())
    }
}

/// The axis the pin crosses a direction with: x unless the direction is mostly x (the pin's
/// `0.9`).
const NEAR_X: f64 = 0.9;

fn perpendicular(v: Vec3) -> Option<Vec3> {
    let a = if v.x.abs() < NEAR_X { Vec3::X } else { Vec3::Y };
    v.cross(a).pin_unit().unwrap_or(Vec3::Z).pin_unit()
}

/// The weight of a position condition, against `1` for a tangent-plane or curvature one (the
/// pin's).
const POSITION_WEIGHT: f64 = 10.0;
/// The weight of the soft in-plane preference across the boundary (the pin's).
const ACROSS_WEIGHT: f64 = 0.01;
/// A row shorter than this has no direction (the pin's).
const MIN_ROW: f64 = 1e-14;
/// The most a row with no direction may ask for (the pin's).
const MAX_EMPTY_RHS: f64 = 1e-9;
/// The damping of the fit (the pin's).
const DAMPING: f64 = 1e-10;

struct Rows<'a> {
    coefficients: Vec<Vec<f64>>,
    rhs: Vec<f64>,
    columns: usize,
    mirror: Option<&'a MirrorColumns>,
}

impl Rows<'_> {
    fn add(&mut self, mut row: Vec<f64>, mut rhs: f64, weight: f64) -> Result<()> {
        if row.len() != self.columns
            || row.iter().any(|v| !v.is_finite())
            || !rhs.is_finite()
            || self.rhs.len() >= scx_num::regularized::MAX_ROWS
        {
            return Err(bad("Match constraint budget or numeric range exceeded"));
        }
        if let Some(mirror) = self.mirror {
            mirror.project(&mut row)?;
        }
        let norm = row.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm < MIN_ROW {
            if rhs.abs() > MAX_EMPTY_RHS {
                return Err(bad(if self.mirror.is_some() {
                    "the Match support condition conflicts with the Form's symmetry"
                } else {
                    "the nearby controls cannot supply the requested Match condition"
                }));
            }
            return Ok(());
        }
        for v in &mut row {
            *v *= weight / norm;
        }
        rhs *= weight / norm;
        self.coefficients.push(row);
        self.rhs.push(rhs);
        Ok(())
    }

    fn xyz(&mut self, coefficients: &[f64], rhs: Vec3, weight: f64) -> Result<()> {
        for (axis, rhs) in rhs.to_array().into_iter().enumerate() {
            let mut row = vec![0.0; self.columns];
            for (i, &v) in coefficients.iter().enumerate() {
                *row.get_mut(3 * i + axis)
                    .ok_or_else(|| bad("invalid Match constraint column"))? = v;
            }
            self.add(row, rhs, weight)?;
        }
        Ok(())
    }

    fn solve(self) -> Result<Vec<Vec3>> {
        if self.rhs.is_empty() {
            return Err(bad("Match has no usable constraints"));
        }
        let mut delta = damped_least_squares(&self.coefficients, &self.rhs, self.columns, DAMPING)?;
        if let Some(mirror) = self.mirror {
            mirror.project(&mut delta)?;
        }
        if delta.iter().any(|v| !v.is_finite()) {
            return Err(bad("Match produced non-finite control changes"));
        }
        Ok(delta
            .as_chunks::<3>()
            .0
            .iter()
            .map(|&p| Vec3::from_array(p))
            .collect())
    }
}

/// A transverse extent under this is none (the pin's).
const MIN_ACROSS: f64 = 1e-8;
/// Below this share of its length along the leaving direction, the source's transverse
/// derivative is replaced by that direction (the pin's).
const LEAVING: f64 = 0.25;
/// The share of the curvature tolerance under which a curvature component is already met
/// (the pin's).
const CURVATURE_MET: f64 = 0.25;
/// The smallest tangent-length product the curvature test scales by (the pin's).
const MIN_TANGENTS: f64 = 1e-12;

/// One Match step: the control moves, in the caller's order, that best meet every station's
/// conditions. Each sample is a station, its target, the source jet before the Match began
/// and the jet now; each response row gives, per control, its influence on the point and on
/// the derivatives `[S, Su, Sv, Suu, Suv, Svv]` there.
///
/// A vertex or corner station fixes the whole position; another fixes only the two
/// directions square to the target tangent (a curve match may slide along it). With
/// `order >= 1` a differential station adds the tangent-plane condition and a soft preference
/// for the source's transverse derivative; with `order == 2`, each curvature component not
/// already within a quarter of `curvature_tolerance`.
///
/// # Errors
///
/// [`FormsError::Invalid`] for dimensions or tolerances out of range, a target with no
/// tangent or normal where one is needed, a condition that the nearby controls (or the
/// symmetry) cannot meet, or no usable condition; [`FormsError::Fit`] where the fit refuses.
pub fn step(
    samples: impl ExactSizeIterator<Item = (Station, Target, Jet, Jet)>,
    response: &[Vec<[f64; 6]>],
    mirror: Option<&MirrorColumns>,
    order: usize,
    curvature_tolerance: f64,
    diagonal: f64,
) -> Result<Vec<Vec3>> {
    let count = response
        .first()
        .ok_or_else(|| bad("missing Match response"))?
        .len();
    if !(1..=MAX_CONTROLS).contains(&count)
        || samples.len() != response.len()
        || samples.len() > MAX_CONTROLS
        || response.iter().any(|row| row.len() != count)
        || mirror.is_some_and(|m| m.partners.len() != count)
        || order > 2
        || !curvature_tolerance.is_finite()
        || curvature_tolerance < 0.0
        || !diagonal.is_finite()
        || diagonal < MIN_DIAGONAL
    {
        return Err(bad("invalid Match solve dimensions or tolerances"));
    }
    let columns = count * 3;
    let mut rows = Rows {
        coefficients: Vec::new(),
        rhs: Vec::new(),
        columns,
        mirror,
    };
    for ((station, target, original, jet), response) in samples.zip(response) {
        let [point, du, dv, duu, duv, dvv] = partials(&jet);
        let [_, original_du, original_dv, ..] = partials(&original);
        let position = response
            .iter()
            .map(|&[position, ..]| position)
            .collect::<Vec<_>>();
        let difference = target.point - point.to_point();
        if station.vertex || target.corner {
            rows.xyz(&position, difference, POSITION_WEIGHT)?;
        } else {
            // A geometric curve match has two positional conditions. Locking its
            // tangent coordinate would oppose the bound vertices when a support
            // changes size and force slow, artificial parameter relaxation.
            let tangent = target
                .tangent
                .pin_unit()
                .ok_or_else(|| bad("Match support has no boundary tangent"))?;
            let u =
                perpendicular(tangent).ok_or_else(|| bad("Match support has no normal plane"))?;
            let v = tangent.cross(u);
            for normal in [u, v] {
                let row = position
                    .iter()
                    .flat_map(|&c| [normal.x * c, normal.y * c, normal.z * c])
                    .collect();
                rows.add(row, difference.dot(normal), POSITION_WEIGHT)?;
            }
        }
        if order == 0 || !station.differential || target.corner {
            continue;
        }
        let normal = target
            .normal
            .pin_unit()
            .ok_or_else(|| bad("Match support has no normal"))?;
        let tangent = (target.tangent * station.direction)
            .pin_unit()
            .ok_or_else(|| bad("Match support has no boundary tangent"))?;
        let leave = normal
            .cross(tangent)
            .pin_unit()
            .ok_or_else(|| bad("Match support has no transverse tangent"))?;
        let [u, v] = station.across;
        let before = original_du * u + original_dv * v;
        let scale = before.length();
        if scale < MIN_ACROSS {
            return Err(bad("the source opening has no transverse extent"));
        }
        let projected = before - normal * before.dot(normal);
        let desired = if projected.dot(leave) < scale * LEAVING {
            leave * scale
        } else {
            projected
        };
        let across = du * u + dv * v;
        let coefficients = response
            .iter()
            .map(|&[_, du, dv, ..]| du * u + dv * v)
            .collect::<Vec<_>>();
        let mut normal_row = Vec::with_capacity(columns);
        for &c in &coefficients {
            normal_row.extend([normal.x * c, normal.y * c, normal.z * c]);
        }
        rows.add(normal_row, -normal.dot(across), 1.0)?;
        // The normal condition is geometric. The in-plane direction/magnitude is
        // only a soft preference that keeps a usable transverse extent; enforcing
        // it exactly would overconstrain the boundary's independent curve fit.
        rows.xyz(&coefficients, desired - across, ACROSS_WEIGHT)?;
        if order < 2 {
            continue;
        }
        let sign = if jet_normal(&target.support)
            .ok_or_else(|| bad("singular Match support"))?
            .dot(normal)
            < 0.0
        {
            -1.0
        } else {
            1.0
        };
        let transverse = normal
            .cross(tangent)
            .pin_unit()
            .ok_or_else(|| bad("invalid support tangent plane"))?;
        let curvature_scale = [
            (tangent, tangent),
            (tangent, transverse),
            (transverse, transverse),
        ]
        .into_iter()
        .map(|(a, b)| jet_curvature(&target.support, a, b).map_or(0.0, f64::abs))
        .fold(1.0 / diagonal.max(MIN_DIAGONAL), f64::max);
        for (field, a, b, actual) in [(3, du, du, duu), (4, du, dv, duv), (5, dv, dv, dvv)] {
            let desired = jet_curvature(&target.support, a, b)
                .ok_or_else(|| bad("support curvature is unavailable"))?
                * sign;
            let residual = desired - normal.dot(actual);
            // An already qualified curvature component must not amplify tiny
            // fitting noise in a natural boundary's nearly-null second derivative.
            if residual.abs()
                <= curvature_tolerance
                    * CURVATURE_MET
                    * curvature_scale
                    * (a.length() * b.length()).max(MIN_TANGENTS)
            {
                continue;
            }
            let mut row = Vec::with_capacity(columns);
            for c in response {
                let c = *c
                    .get(field)
                    .ok_or_else(|| bad("invalid Match derivative column"))?;
                row.extend([normal.x * c, normal.y * c, normal.z * c]);
            }
            rows.add(row, residual, 1.0)?;
        }
    }
    rows.solve()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The jet with point `p` and partials `[Su, Sv, Suu, Suv, Svv]`.
    fn jet(p: Vec3, [du, dv, duu, duv, dvv]: [Vec3; 5]) -> Jet {
        SurfaceJet::from_fn(|i, j| match (i, j) {
            (1, 0) => du,
            (0, 1) => dv,
            (2, 0) => duu,
            (1, 1) => duv,
            (0, 2) => dvv,
            _ => p,
        })
    }

    fn flat() -> Jet {
        jet(
            Vec3::ZERO,
            [Vec3::X, Vec3::Y, Vec3::ZERO, Vec3::ZERO, Vec3::ZERO],
        )
    }

    /// The cubic Bernstein polynomials at `t`, each with two derivatives.
    fn cubic(t: f64) -> [[f64; 3]; 4] {
        let s = 1.0 - t;
        [
            [s * s * s, -3.0 * s * s, 6.0 * s],
            [
                3.0 * t * s * s,
                3.0 * s * s - 6.0 * t * s,
                6.0 * t - 12.0 * s,
            ],
            [
                3.0 * t * t * s,
                6.0 * t * s - 3.0 * t * t,
                6.0 * s - 12.0 * t,
            ],
            [t * t * t, 3.0 * t * t, 6.0 * t],
        ]
    }

    /// More stations than a cubic edge has freedom: their conditions depend on each other, and
    /// the controls still move by the least change, with no slide along the edge (issue #4259).
    #[test]
    fn more_stations_than_the_edge_has_freedom_give_the_least_change() {
        // Two bicubic patches with controls 10 apart, given by their heights: the one that moves
        // and the one whose side it must meet.
        let patch = |height: fn(f64, f64) -> f64, v: f64| {
            let (across, along) = (cubic(0.0), cubic(v));
            SurfaceJet::from_fn(|i, j| {
                let mut sum = Vec3::ZERO;
                for (r, a) in (0..4_u8).map(f64::from).zip(&across) {
                    for (c, b) in (0..4_u8).map(f64::from).zip(&along) {
                        sum += Vec3::new(10.0 * r, 10.0 * c, height(r, c)) * (a[i] * b[j]);
                    }
                }
                sum
            })
        };
        let stations: Vec<f64> = (0..64_u8).map(|i| f64::from(i) / 63.0).collect();
        let side = |r: f64, c: f64| 0.5 * r + 0.1 * r * r + 0.4 * c * (3.0 - c);
        let sample = |form: fn(f64, f64) -> f64, v: f64| {
            let form = patch(form, v);
            let support: Jet = patch(side, v);
            let [_, su, sv, ..] = partials(&support);
            let station = Station {
                across: [1.0, 0.0],
                differential: true,
                direction: 1.0,
                vertex: v == 0.0 || v == 1.0,
            };
            let target = Target {
                corner: false,
                point: support.point().to_point(),
                tangent: sv,
                normal: su.cross(sv),
                support,
            };
            (station, target, form, form)
        };
        let response: Vec<Vec<[f64; 6]>> = stations
            .iter()
            .map(|&v| {
                let across = cubic(0.0)[0];
                let influence = |b: &[f64; 3]| {
                    [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)].map(|(i, j)| across[i] * b[j])
                };
                cubic(v).iter().map(influence).collect()
            })
            .collect();
        let samples = |form| stations.iter().map(move |&v| sample(form, v));
        let moves = step(
            samples(|r, c| 1.0 + 0.3 * r * c - 0.2 * r),
            &response,
            None,
            0,
            1e-6,
            60.0,
        )
        .unwrap();
        // The edge drops straight onto the controls of the support's side.
        let exact = [-1.0, -0.2, -0.2, -1.0].map(|z| Vec3::new(0.0, 0.0, z));
        assert_eq!(moves.len(), exact.len());
        for (got, want) in moves.iter().zip(exact) {
            assert!((*got - want).length() < 1e-9, "{got:?} is not {want:?}");
        }
        // A patch that meets the side already stays as it is.
        let moves = step(samples(side), &response, None, 0, 1e-6, 60.0).unwrap();
        assert_eq!(moves, vec![Vec3::ZERO; 4]);
    }

    #[test]
    fn closest_station_wraps_and_preserves_callback_failure() {
        let at = Point3::new(0.3, 0.0, 0.0);
        let selected = closest(
            at,
            [0.9, 0.5],
            |t| Ok::<_, &'static str>(Point3::new(t, 0.0, 0.0)),
            |p| *p,
        )
        .unwrap();
        assert!(selected.distance(at) < 1e-9);
        let failed = closest(
            Point3::ORIGIN,
            [0.0, 1.0],
            |_| Err::<Point3, _>("missing source"),
            |p| *p,
        );
        assert_eq!(failed, Err("missing source"));
        assert_eq!(
            quadratic_extension(
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::ORIGIN
            )
            .unwrap(),
            Point3::new(9.0, 0.0, 0.0)
        );
        assert!(
            quadratic_extension(
                Point3::new(f64::NAN, 0.0, 0.0),
                Point3::ORIGIN,
                Point3::ORIGIN
            )
            .is_err()
        );
    }

    #[test]
    fn residual_measures_position_plane_angle_and_oriented_curvature() {
        let flat = flat();
        let target = Target {
            corner: false,
            point: Point3::new(0.0, 0.0, 2.0),
            tangent: Vec3::X,
            normal: Vec3::Z,
            support: flat,
        };
        let curved = jet(
            Vec3::ZERO,
            [Vec3::X, Vec3::Y, Vec3::Z * 0.5, Vec3::ZERO, Vec3::Z * 0.25],
        );
        let [position, angle, curvature] = residual(&curved, &target, 2, 4.0).unwrap();
        assert_eq!(position, 2.0);
        assert_eq!(angle, 0.0);
        assert!((curvature - 0.3125_f64.sqrt() * 4.0).abs() < 1e-12);
        let tilted = jet(
            Vec3::ZERO,
            [
                Vec3::X,
                Vec3::Y + Vec3::Z,
                Vec3::ZERO,
                Vec3::ZERO,
                Vec3::ZERO,
            ],
        );
        assert!((residual(&tilted, &target, 1, 4.0).unwrap()[1] - 45.0).abs() < 1e-12);
        let degenerate = jet(
            Vec3::ZERO,
            [Vec3::X, Vec3::X, Vec3::ZERO, Vec3::ZERO, Vec3::ZERO],
        );
        assert!(residual(&degenerate, &target, 1, 4.0).is_err());
    }

    #[test]
    fn interior_curve_match_can_slide_along_its_tangent() {
        let jet = flat();
        let target = Target {
            corner: false,
            point: Point3::new(9.0, 3.0, -2.0),
            tangent: Vec3::X,
            normal: Vec3::Z,
            support: jet,
        };
        let station = Station {
            across: [0.0, 1.0],
            differential: false,
            direction: 1.0,
            vertex: false,
        };
        let delta = step(
            std::iter::once((station, target, jet, jet)),
            &[vec![[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]]],
            None,
            0,
            0.01,
            3.0,
        )
        .unwrap();
        assert!(
            matches!(delta.as_slice(), [point] if (*point - Vec3::new(0.0, 3.0, -2.0)).length() < 1e-10)
        );

        let station = Station {
            vertex: true,
            ..station
        };
        let mirror = MirrorColumns::new(vec![0], 0).unwrap();
        let incompatible = step(
            std::iter::once((station, target, jet, jet)),
            &[vec![[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]]],
            Some(&mirror),
            0,
            0.01,
            3.0,
        );
        assert!(incompatible.is_err());
    }

    #[test]
    fn the_jet_normal_and_curvature_are_the_fundamental_forms() {
        let bowl = jet(
            Vec3::ZERO,
            [Vec3::X, Vec3::Y, Vec3::Z * 2.0, Vec3::ZERO, Vec3::Z],
        );
        assert_eq!(jet_normal(&bowl), Some(Vec3::Z));
        assert_eq!(jet_curvature(&bowl, Vec3::X, Vec3::X), Some(2.0));
        assert_eq!(jet_curvature(&bowl, Vec3::X, Vec3::Y), Some(0.0));
        assert_eq!(jet_curvature(&bowl, Vec3::Y, Vec3::Y), Some(1.0));
        // Tiny tangents still have a normal: the cut-off is relative.
        let tiny = jet(
            Vec3::ZERO,
            [
                Vec3::X * 1e-200,
                Vec3::Y * 1e-200,
                Vec3::ZERO,
                Vec3::ZERO,
                Vec3::ZERO,
            ],
        );
        assert_eq!(jet_normal(&tiny), Some(Vec3::Z));
        assert_eq!(
            jet_curvature(&bowl, Vec3::new(f64::NAN, 0.0, 0.0), Vec3::X),
            None
        );
        assert!(MirrorColumns::new(vec![1, 1], 0).is_err());
    }
}
