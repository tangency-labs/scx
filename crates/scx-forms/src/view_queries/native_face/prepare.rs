// Written for solidcorex. Apache-2.0.
// Ported from solidcore `.../eval/forms_view_queries/native_face/prepare.rs` (pin ba1011fe0d,
// #26471). Changes: see the parent module; the surface is a [`NativeSurface`], its NURBS net a
// [`TensorNet`] read from scx's `NurbsSurface<3>`; a point is `Point3`.
//! Prepare a face's parametric surface and certify its trim joins against the native vertex
//! tolerances.

use std::collections::BTreeMap;

use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::parameter_line::homogeneous_net;

use super::enclosure::{self, ChartSpan};
use super::{
    Homogeneous, JoinBand, MAX_CONTROLS, MAX_DEGREE, MAX_DEPTH, PreparedFace, Result, Tile,
    TrimEndpoint, TrimPiece, bad, enclosed_control, ivl, spend, valid_controls, zip,
};

type Domain = [[f64; 2]; 2];

/// A NURBS surface's net as the region proofs read it: per axis (u, v) the degree, the
/// number of controls and the knots, and the homogeneous controls `[w x, w y, w z, w]`, u
/// fastest (index `v * nu + u`).
#[derive(Clone, Debug)]
pub struct TensorNet {
    pub(super) degree: [usize; 2],
    pub(super) count: [usize; 2],
    pub(super) knots: [Vec<f64>; 2],
    pub(super) ctrl: Vec<Homogeneous>,
}

impl TensorNet {
    /// `surface`'s net, its homogeneous controls as stored.
    #[must_use]
    pub fn of(surface: &NurbsSurface<3>) -> Self {
        let degree = [ParamAxis::U, ParamAxis::V].map(|axis| surface.degree(axis));
        let knots = [ParamAxis::U, ParamAxis::V].map(|axis| surface.knots(axis).to_vec());
        let [pu, pv] = degree;
        let [ku, kv] = [&knots[0], &knots[1]].map(Vec::len);
        let count = [ku.saturating_sub(pu + 1), kv.saturating_sub(pv + 1)];
        // scx's net is u outer; the proofs read u fastest.
        let stored = homogeneous_net(surface);
        let [nu, nv] = count;
        let mut ctrl = Vec::with_capacity(stored.len());
        for v in 0..nv {
            for u in 0..nu {
                if let Some(h) = stored.get(u * nv + v) {
                    ctrl.push(*h);
                }
            }
        }
        Self {
            degree,
            count,
            knots,
            ctrl,
        }
    }
}

/// A face's surface as the region proofs take it: a plane's affine chart
/// `origin + u du + v dv` (not necessarily orthonormal), or a NURBS net.
#[derive(Clone, Debug)]
pub enum NativeSurface {
    /// A plane's chart.
    Plane {
        /// The point at `(0, 0)`.
        origin: Point3,
        /// The derivative along u.
        du: Vec3,
        /// The derivative along v.
        dv: Vec3,
    },
    /// A NURBS surface's net.
    Nurbs(TensorNet),
}

impl NativeSurface {
    fn plane_point(origin: Point3, du: Vec3, dv: Vec3, [u, v]: [f64; 2]) -> Option<[f64; 3]> {
        let p = [
            origin.x + du.x * u + dv.x * v,
            origin.y + du.y * u + dv.y * v,
            origin.z + du.z * u + dv.z * v,
        ];
        p.iter().all(|x| x.is_finite()).then_some(p)
    }
}

/// Builds one prepared face from its surface and its oriented stored pcurves.
pub struct FaceBuilder {
    surface: NativeSurface,
    domain: Option<Domain>,
    join_chart: Option<Vec<Tile>>,
    pub(super) face: PreparedFace,
    pub(super) trim_controls: usize,
}

fn trim_count(previous: usize, add: usize) -> Result<usize> {
    let total = previous.saturating_add(add);
    if total > MAX_CONTROLS {
        return Err(bad(
            "Form face trim extraction exceeds its coefficient budget",
        ));
    }
    Ok(total)
}

impl FaceBuilder {
    /// The surface's Bézier tiles over the face's stored domain
    /// `[[u0, u1], [v0, v1]]`.
    ///
    /// # Errors
    ///
    /// [`crate::FormsError::Invalid`] for a domain that is not finite and increasing, a net
    /// past [`MAX_CONTROLS`] or [`MAX_DEGREE`] or with malformed knots, a domain outside the
    /// net's, or a coefficient the extraction cannot enclose; [`crate::FormsError::Exhausted`]
    /// when the budget runs out.
    pub fn new(
        surface: NativeSurface,
        domain: Domain,
        native_face: usize,
        budget: &mut Budget,
    ) -> Result<Self> {
        if domain
            .iter()
            .any(|r| !r[0].is_finite() || !r[1].is_finite() || r[0] >= r[1])
        {
            return Err(bad("Form face has no finite raw parameter domain"));
        }
        let (tiles, natural) = surface_tiles(&surface, domain, budget)?;
        // Native vertices can straddle independently rounded trim ends. Keep the original
        // single patch for their topology proof.
        let join_chart = match (&surface, natural) {
            (NativeSurface::Nurbs(net), Some(chart))
                if chart != domain && net.count == net.degree.map(|d| d + 1) =>
            {
                Some(surface_tiles(&surface, chart, budget)?.0)
            }
            _ => None,
        };
        Ok(Self {
            surface,
            domain: natural,
            join_chart,
            face: PreparedFace {
                native_face,
                tiles,
                trims: Vec::new(),
                trim_bounds: BTreeMap::new(),
                joins: Vec::new(),
            },
            trim_controls: 0,
        })
    }

    /// Append one edge use's restrictions, keeping their homogeneous ends; returns the ends.
    ///
    /// # Errors
    ///
    /// [`crate::FormsError::Invalid`] for no pieces, a piece of more than `MAX_DEGREE + 1`
    /// or fewer than 2 controls, a coefficient not finite or of weight under the least
    /// normal, or past [`MAX_CONTROLS`] in all.
    pub fn append(&mut self, pieces: Vec<TrimPiece>) -> Result<[TrimEndpoint; 2]> {
        let start = pieces
            .first()
            .ok_or_else(|| bad("missing Form trim start"))?
            .end(true)?;
        let end = pieces
            .last()
            .ok_or_else(|| bad("missing Form trim end"))?
            .end(false)?;
        let mut count = self.trim_controls;
        if pieces.len() > MAX_CONTROLS.saturating_sub(self.face.trims.len()) {
            return Err(bad(
                "Form face trim extraction exceeds its coefficient budget",
            ));
        }
        for span in &pieces {
            let piece = &span.nominal;
            count = trim_count(count, piece.len())?;
            if !(2..=MAX_DEGREE + 1).contains(&piece.len()) {
                return Err(bad(
                    "Form face trim extraction exceeds its coefficient budget",
                ));
            }
            if piece
                .iter()
                .any(|h| h.iter().any(|v| !v.is_finite()) || h[3] < f64::MIN_POSITIVE)
            {
                return Err(bad("invalid Form trim coefficients"));
            }
        }
        self.trim_controls = count;
        for span in pieces {
            // The interval path takes the whole positive normal weight range, the least
            // normal included, where a scalar projector stops.
            let bounds = span.bounds.or_else(|| {
                span.nominal
                    .iter()
                    .any(|h| h[3] == f64::MIN_POSITIVE)
                    .then(|| span.nominal.iter().map(enclosed_control).collect())
            });
            if let Some(bounds) = bounds {
                self.face.trim_bounds.insert(self.face.trims.len(), bounds);
            }
            self.face.trims.push(span.nominal);
        }
        Ok([start, end])
    }

    /// Certify the connector from `a` to `b`, the ends of two oriented edge uses that share
    /// the stored vertex at `point`, of tolerance `vertex_tolerance`, the edges of
    /// tolerances `edge_tolerances`.
    ///
    /// # Errors
    ///
    /// [`crate::FormsError::Invalid`] where the connector's world image cannot be proved
    /// inside the vertex's ball (vertex tolerance plus twice the larger edge tolerance), or
    /// a bound overflows; [`crate::FormsError::Exhausted`] when the budget runs out.
    pub fn join(
        &mut self,
        a: impl Into<TrimEndpoint>,
        b: impl Into<TrimEndpoint>,
        point: Point3,
        vertex_tolerance: f64,
        edge_tolerances: [f64; 2],
        budget: &mut Budget,
    ) -> Result<()> {
        let a = a.into();
        let b = b.into();
        let index = self.face.trims.len();
        let next = if a.same(b) {
            self.trim_controls
        } else {
            trim_count(self.trim_controls, 2)?
        };
        close_native_uv(
            [a, b],
            &self.surface,
            self.domain.as_ref(),
            &NativeJoin {
                point,
                vertex_tolerance,
                edge_tolerances,
                tiles: self.join_chart.as_deref().unwrap_or(&self.face.tiles),
            },
            JoinOutput {
                curves: &mut self.face.trims,
                joins: &mut self.face.joins,
            },
            budget,
        )?;
        if self.face.trims.len() != index {
            let ends = [a.connector_control(), b.connector_control()];
            if ends.iter().flatten().any(|r| r.lo != r.hi) {
                self.face.trim_bounds.insert(index, Vec::from(ends));
            }
        }
        self.trim_controls = next;
        Ok(())
    }

    /// The prepared face, with at least one bounded trim.
    ///
    /// # Errors
    ///
    /// [`crate::FormsError::Invalid`] with no trim or past [`MAX_CONTROLS`] trims.
    pub fn finish(self) -> Result<PreparedFace> {
        if self.face.trims.is_empty() || self.face.trims.len() > MAX_CONTROLS {
            return Err(bad("Form face has no bounded exact trim region"));
        }
        Ok(self.face)
    }
}

/// The surface's tiles over `domain`, and a NURBS net's natural domain.
fn surface_tiles(
    surface: &NativeSurface,
    domain: Domain,
    budget: &mut Budget,
) -> Result<(Vec<Tile>, Option<Domain>)> {
    match surface {
        NativeSurface::Plane { origin, du, dv } => {
            let mut bounds = Vec::new();
            let mut controls = Vec::with_capacity(4);
            let o = vector_bounds(origin.to_array());
            let (du_b, dv_b) = (vector_bounds(du.to_array()), vector_bounds(dv.to_array()));
            for v in domain[1] {
                for u in domain[0] {
                    let ou = zip(o, du_b, |o, d| o.add_ulp(ivl::scale(d, u)));
                    let [x, y, z] = zip(ou, dv_b, |o, d| o.add_ulp(ivl::scale(d, v)));
                    bounds.push([x, y, z, ivl::at(1.0)]);
                    let [px, py, pz] = NativeSurface::plane_point(*origin, *du, *dv, [u, v])
                        .ok_or_else(|| bad("raw Form plane does not evaluate"))?;
                    controls.push([px, py, pz, 1.0]);
                }
            }
            Ok((
                vec![Tile {
                    degree: [1, 1],
                    uv: domain,
                    enclosed: Tile::restriction(&controls, bounds)?,
                    controls,
                }],
                None,
            ))
        }
        NativeSurface::Nurbs(net) => nurbs_tiles(net, domain, budget),
    }
}

fn nurbs_tiles(
    net: &TensorNet,
    domain: Domain,
    budget: &mut Budget,
) -> Result<(Vec<Tile>, Option<Domain>)> {
    let degree = net.degree;
    let count = net.count;
    let ctrl = &net.ctrl;
    if degree.iter().any(|&p| p == 0 || p > MAX_DEGREE)
        || ctrl.len() > MAX_CONTROLS
        || count[0].checked_mul(count[1]) != Some(ctrl.len())
    {
        return Err(bad("Form face surface exceeds its exact query budget"));
    }
    for ((&p, &n), knots) in degree.iter().zip(&count).zip(&net.knots) {
        if n <= p || n > MAX_CONTROLS || knots.len() != n + p + 1 || knots.len() > MAX_CONTROLS {
            return Err(bad("invalid Form tensor shape"));
        }
    }
    spend(
        budget,
        ctrl.len() * (degree[0] + degree[1] + 2) + net.knots[0].len() + net.knots[1].len(),
    )?;
    let mut natural = [[0.; 2]; 2];
    let mut total_controls = (degree[0] + 1) * (degree[1] + 1);
    let mut single_patch = true;
    for ((((&p, &n), k), [low, high]), range) in degree
        .iter()
        .zip(&count)
        .zip(&net.knots)
        .zip(domain)
        .zip(&mut natural)
    {
        if k.iter().any(|v| !v.is_finite())
            || k.windows(2).any(|w| matches!(w, [a, b] if a > b))
            || k.chunk_by(|a, b| a == b).any(|run| run.len() > p + 1)
        {
            return Err(bad("invalid Form tensor knots"));
        }
        let spans = k
            .windows(2)
            .filter(|w| matches!(*w, [a, b] if a < b && *a < high && *b > low))
            .count();
        total_controls = total_controls.saturating_mul(spans);
        *range = [
            *k.get(p).ok_or_else(|| bad("missing Form surface domain"))?,
            *k.get(n).ok_or_else(|| bad("missing Form surface domain"))?,
        ];
        if low < range[0] || high > range[1] {
            return Err(bad("Form face trims leave the raw NURBS parameter domain"));
        }
        single_patch &= n == p + 1
            && k.iter().take(n).all(|v| *v == range[0])
            && k.iter().skip(n).all(|v| *v == range[1]);
    }
    if total_controls > MAX_CONTROLS {
        return Err(bad(
            "Form surface Bezier extraction exceeds its control budget",
        ));
    }
    if single_patch && natural == domain {
        if !valid_controls(ctrl) {
            return Err(bad("invalid Form surface coefficients"));
        }
        return Ok((
            vec![Tile {
                degree,
                uv: natural,
                enclosed: None,
                controls: ctrl.clone(),
            }],
            Some(natural),
        ));
    }
    // One tensor extraction gives both the numeric witness coefficients and the outward
    // enclosures every proof uses.
    if ctrl
        .iter()
        .any(|h| h.iter().any(|v| !v.is_finite()) || h[3] < f64::MIN_POSITIVE)
    {
        return Err(bad("invalid Form surface coefficients"));
    }
    let u_basis =
        enclosure::Extraction::spans(&net.knots[0], degree[0], count[0], domain[0], budget)?;
    let v_basis =
        enclosure::Extraction::spans(&net.knots[1], degree[1], count[1], domain[1], budget)?;
    let mut tiles = Vec::new();
    for u in &u_basis {
        let columns = u.columns(net, budget)?;
        for v in &v_basis {
            let coefficients = v.tile(&columns, budget)?;
            spend(budget, coefficients.len())?;
            let (controls, bounds): (Vec<_>, Vec<_>) = coefficients
                .into_iter()
                .map(|h| (h.nominal, h.bounds))
                .unzip();
            if !valid_controls(&controls) {
                return Err(bad("invalid Form surface coefficients"));
            }
            tiles.push(Tile {
                degree,
                uv: [u.range, v.range],
                enclosed: Tile::restriction(&controls, bounds)?,
                controls,
            });
        }
    }
    if tiles.is_empty() {
        return Err(bad("Form face has no exact surface tiles"));
    }
    Ok((tiles, Some(natural)))
}

fn vector_bounds(point: [f64; 3]) -> [Ivl; 3] {
    point.map(ivl::at)
}

fn dot_bounds(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a.into_iter()
        .zip(b)
        .fold(ivl::ZERO, |sum, (a, b)| sum.add_ulp(a.mul_ulp(b)))
}

fn hull(a: Ivl, b: Ivl) -> Ivl {
    a.hull(b)
}

struct JoinOutput<'a> {
    curves: &'a mut Vec<Vec<Homogeneous>>,
    joins: &'a mut Vec<JoinBand>,
}

struct NativeJoin<'a> {
    point: Point3,
    vertex_tolerance: f64,
    edge_tolerances: [f64; 2],
    tiles: &'a [Tile],
}

/// The straight uv connector `[a, b]`, weight 1.
fn connector([a, b]: [[f64; 2]; 2]) -> Vec<Homogeneous> {
    vec![[a[0], a[1], 0.0, 1.0], [b[0], b[1], 0.0, 1.0]]
}

fn close_native_uv(
    [first_end, last_end]: [TrimEndpoint; 2],
    surface: &NativeSurface,
    spline: Option<&Domain>,
    native: &NativeJoin<'_>,
    output: JoinOutput<'_>,
    budget: &mut Budget,
) -> Result<()> {
    let JoinOutput {
        curves: trims,
        joins,
    } = output;
    let [a, b] = [first_end.nominal, last_end.nominal];
    let rectangle = zip(first_end.uv, last_end.uv, hull);
    if rectangle.iter().any(|r| !r.is_finite())
        || a.iter().chain(b.iter()).any(|value| !value.is_finite())
    {
        return Err(bad("native Form join endpoints must be finite"));
    }
    if first_end.same(last_end) {
        return Ok(());
    }
    if closes_at_pole(
        rectangle.map(|r| r.lo),
        rectangle.map(|r| r.hi),
        surface,
        spline,
        budget,
    )? {
        trims.push(connector([a, b]));
        return Ok(());
    }
    spend(budget, 128)?;
    if !native.point.to_array().iter().all(|x| x.is_finite())
        || !native.vertex_tolerance.is_finite()
        || native.vertex_tolerance < 0.0
        || native
            .edge_tolerances
            .iter()
            .any(|value| !value.is_finite() || *value < 0.0)
    {
        return Err(bad("invalid native Form join tolerance"));
    }
    let radius = ivl::at(native.vertex_tolerance).add_ulp(ivl::at(2.0).mul_ulp(ivl::at(
        native.edge_tolerances[0].max(native.edge_tolerances[1]),
    )));
    if !radius.is_finite() || radius.lo < 0.0 {
        return Err(bad("invalid native Form join radius"));
    }
    let NativeSurface::Plane { origin, du, dv } = surface else {
        let spline = spline
            .ok_or_else(|| bad("raw nonplanar Form join has no retained exact tensor chart"))?;
        let NativeSurface::Nurbs(net) = surface else {
            return Err(bad("unsupported native Form join surface"));
        };
        return close_nurbs_native_uv(
            [first_end, last_end],
            net,
            spline,
            native,
            radius,
            &mut JoinOutput {
                curves: trims,
                joins,
            },
            budget,
        );
    };
    let origin = vector_bounds(origin.to_array());
    let du = vector_bounds(du.to_array());
    let dv = vector_bounds(dv.to_array());
    let point = vector_bounds(native.point.to_array());
    let lifted = |uv: [Ivl; 2]| {
        zip(
            zip(origin, du, |o, u| o.add_ulp(u.mul_ulp(uv[0]))),
            dv,
            |o, v| o.add_ulp(v.mul_ulp(uv[1])),
        )
    };
    let first: [Ivl; 3] = lifted(first_end.uv);
    let last: [Ivl; 3] = lifted(last_end.uv);
    for end in [first, last] {
        let delta: [Ivl; 3] = zip(end, point, Ivl::sub_ulp);
        let squared = delta
            .into_iter()
            .fold(ivl::ZERO, |sum, value| sum.add_ulp(value.square_ulp()));
        let distance = ivl::sqrt(Ivl::new(squared.lo.max(0.0), squared.hi));
        if !distance.is_finite() || distance.hi > radius.lo {
            return Err(bad(
                "raw planar Form pcurve endpoints exceed their certified shared native vertex tolerance",
            ));
        }
    }
    // The ends and the whole affine connector are in the tolerance ball. Bound the ball's
    // whole inverse uv ellipse with the certified dual metric.
    let uu = dot_bounds(du, du);
    let vv = dot_bounds(dv, dv);
    let uv_dot = dot_bounds(du, dv);
    let det = uu.mul_ulp(vv).sub_ulp(uv_dot.square_ulp());
    if !det.is_finite() || det.lo <= 0.0 {
        return Err(bad(
            "raw Form join plane metric is singular or cannot be certified",
        ));
    }
    let delta = zip(point, origin, Ivl::sub_ulp);
    let a_dot = dot_bounds(delta, du);
    let b_dot = dot_bounds(delta, dv);
    let centers = [
        a_dot
            .mul_ulp(vv)
            .sub_ulp(b_dot.mul_ulp(uv_dot))
            .div_ulp(det),
        b_dot
            .mul_ulp(uu)
            .sub_ulp(a_dot.mul_ulp(uv_dot))
            .div_ulp(det),
    ];
    let widths = [
        radius.mul_ulp(ivl::sqrt(vv.div_ulp(det))),
        radius.mul_ulp(ivl::sqrt(uu.div_ulp(det))),
    ];
    if centers
        .iter()
        .chain(&widths)
        .any(|bound| !bound.is_finite())
    {
        return Err(bad("native Form join dual bounds overflowed"));
    }
    let uv = zip(
        zip(centers, widths, |c, w| (c, ivl::at(w.hi))),
        rectangle,
        |(c, w), r| [c.sub_ulp(w).lo.min(r.lo), c.add_ulp(w).hi.max(r.hi)],
    );
    let world = zip(point, zip(first, last, hull), |p, ends| {
        [
            p.sub_ulp(radius).lo.min(ends.lo),
            p.add_ulp(radius).hi.max(ends.hi),
        ]
    });
    if uv
        .iter()
        .flatten()
        .chain(world.iter().flatten())
        .any(|value| !value.is_finite())
    {
        return Err(bad("native Form join uncertainty overflowed"));
    }
    joins.push(JoinBand { uv, world });
    trims.push(connector([a, b]));
    Ok(())
}

/// The connector the topology allows only closes the loop's parity. Its whole world image
/// must lie in the native tolerance ball, and every chart preimage of that ball is held back
/// from exact material and boundary decisions.
fn close_nurbs_native_uv(
    [first, last]: [TrimEndpoint; 2],
    net: &TensorNet,
    surface: &Domain,
    native: &NativeJoin<'_>,
    radius: Ivl,
    output: &mut JoinOutput<'_>,
    budget: &mut Budget,
) -> Result<()> {
    if native.tiles.is_empty() {
        return Err(bad("native Form join has no retained tensor tiles"));
    }
    let [a, b] = [first.nominal, last.nominal];
    let original_rectangle = zip(first.uv, last.uv, hull).map(|r| [r.lo, r.hi]);
    let natural = *surface;
    let mut rectangle = original_rectangle;
    for (rect, natural) in rectangle.iter_mut().zip(natural) {
        let slack = 8.0 * f64::EPSILON * natural[0].abs().max(natural[1].abs()).max(1.0);
        if rect[0] < natural[0] - slack || rect[1] > natural[1] + slack {
            return Err(bad("native Form join leaves its raw tensor domain"));
        }
        // The evaluator reads an end as its clamped value. The stored ends are kept; only
        // the surface's constant clamped tails serve the world image's certificate.
        *rect = rect.map(|value| value.clamp(natural[0], natural[1]));
    }
    let center = vector_bounds(native.point.to_array());
    let radius_squared = radius.square_ulp();
    let mut chart = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    spend(budget, native.tiles.len())?;
    for tile in native.tiles {
        for (range, [low, high]) in chart.iter_mut().zip(tile.uv) {
            range[0] = range[0].min(low);
            range[1] = range[1].max(high);
        }
    }
    if rectangle
        .into_iter()
        .zip(chart)
        .any(|([lo, hi], [a, b])| lo < a || hi > b)
    {
        return Err(bad(
            "native Form join escaped its retained tensor chart cover",
        ));
    }
    let mut restrictions = 0usize;
    for tile in native.tiles {
        spend(budget, 1)?;
        if rectangle
            .into_iter()
            .zip(tile.uv)
            .any(|([lo, hi], [a, b])| hi < a || lo > b)
        {
            continue;
        }
        let chart = ChartSpan::new(net, tile.uv)?;
        let clipped = zip(tile.uv, rectangle, |[u, v], [a, b]| [u.max(a), v.min(b)]);
        let mut pending = vec![(clipped, 0usize)];
        while let Some((part, depth)) = pending.pop() {
            let bounds = chart.bounds(part, budget)?;
            let squared = zip(bounds, center, Ivl::sub_ulp)
                .into_iter()
                .fold(ivl::ZERO, |sum, x| sum.add_ulp(x.square_ulp()));
            if squared.is_finite() && squared.hi <= radius_squared.lo {
                continue;
            }
            // A Cartesian box can reach corners past the ball while the whole connector is
            // inside: refine both closed children.
            let widths = part.map(|[a, b]| b - a);
            let axis = usize::from(widths[1] > widths[0]);
            let split =
                enclosure::children(part, axis).or_else(|| enclosure::children(part, 1 - axis));
            if squared.lo > radius_squared.hi || depth == MAX_DEPTH || split.is_none() {
                return Err(bad(
                    "raw nonplanar Form join exceeds its recorded shared native vertex tolerance",
                ));
            }
            if let Some(children) = split {
                pending.extend(children.into_iter().map(|child| (child, depth + 1)));
            }
        }
        restrictions += 1;
    }
    if restrictions == 0 {
        return Err(bad(
            "native Form join has no exact covered connector restriction",
        ));
    }
    let mut uv = original_rectangle;
    for root in native.tiles {
        let chart = ChartSpan::new(net, root.uv)?;
        if let Some(part) = preimage_cover(&chart, root.uv, center, radius_squared, budget)? {
            uv = join_rectangles(uv, part);
        }
    }
    let world = center.map(|v| [v.sub_ulp(radius).lo, v.add_ulp(radius).hi]);
    if uv
        .iter()
        .flatten()
        .chain(world.iter().flatten())
        .any(|x| !x.is_finite())
    {
        return Err(bad("native Form join uncertainty bounds overflowed"));
    }
    output.joins.push(JoinBand { uv, world });
    output.curves.push(connector([a, b]));
    Ok(())
}

fn join_rectangles(a: Domain, b: Domain) -> Domain {
    zip(a, b, |[lo, hi], [u, v]| [lo.min(u), hi.max(v)])
}

fn quarters([lo, hi]: [f64; 2]) -> impl Iterator<Item = [f64; 2]> {
    let middle = lo.midpoint(hi);
    let a = lo.midpoint(middle);
    let b = middle.midpoint(hi);
    [[lo, a], [a, middle], [middle, b], [b, hi]]
        .into_iter()
        .filter(|[a, b]| a < b)
}

/// One uv box covering every preimage of the ball on this span, even several. The box is
/// contracted rather than its cells listed: each partition covers its parent (cuts merged by
/// rounding included) and only a certified miss drops a cell, so the hull of the survivors
/// covers every preimage.
pub(super) fn preimage_cover(
    chart: &ChartSpan<'_>,
    mut part: Domain,
    center: [Ivl; 3],
    radius_squared: Ivl,
    budget: &mut Budget,
) -> Result<Option<Domain>> {
    for _ in 0..MAX_DEPTH {
        let bounds = chart.bounds(part, budget)?;
        if ball_misses_box(bounds, center, radius_squared) {
            return Ok(None);
        }
        let diameter = bounds.into_iter().fold(ivl::ZERO, |sum, b| {
            sum.add_ulp(ivl::at(b.hi).sub_ulp(ivl::at(b.lo)).square_ulp())
        });
        if diameter.hi <= radius_squared.lo {
            break;
        }
        let mut next = None;
        for u in quarters(part[0]) {
            let rows = chart.u_rows(u, budget)?;
            for v in quarters(part[1]) {
                let cell = [u, v];
                if !ball_misses_box(
                    chart.v_bounds(rows.clone(), v, budget)?,
                    center,
                    radius_squared,
                ) {
                    next = Some(next.map_or(cell, |cover| join_rectangles(cover, cell)));
                }
            }
        }
        let Some(next) = next else {
            return Ok(None);
        };
        if next == part {
            break;
        }
        part = next;
    }
    Ok(Some(part))
}

fn ball_misses_box(bounds: [Ivl; 3], center: [Ivl; 3], radius_squared: Ivl) -> bool {
    let squared = zip(bounds, center, Ivl::sub_ulp)
        .into_iter()
        .fold(ivl::ZERO, |sum, v| sum.add_ulp(v.square_ulp()));
    squared.is_finite() && squared.lo > radius_squared.hi
}

/// Whether the gap from `a` to `b` runs along a side of the net that is one homogeneous
/// point: a clamped side evaluates to its own control row, and every basis function
/// supported inside the open gap adds a positive multiple of the same point.
pub(super) fn closes_at_pole(
    a: [f64; 2],
    b: [f64; 2],
    surface: &NativeSurface,
    domain: Option<&Domain>,
    budget: &mut Budget,
) -> Result<bool> {
    let (NativeSurface::Nurbs(net), Some(domain)) = (surface, domain) else {
        return Ok(false);
    };
    let [nu, _] = net.count;
    let [du, dv] = *domain;
    let [ku, kv] = &net.knots;
    let u = ([a[0], b[0]], du, net.count[0], net.degree[0], ku);
    let v = ([a[1], b[1]], dv, net.count[1], net.degree[1], kv);
    let (side_axis, gap_axis, fixed_u) = if a[0] == b[0] && du.contains(&a[0]) {
        (u, v, true)
    } else if a[1] == b[1] && dv.contains(&a[1]) {
        (v, u, false)
    } else {
        return Ok(false);
    };
    let ([fixed, _], side_domain, side_count, side_degree, side_knots) = side_axis;
    let ([from, to], gap_domain, _, gap_degree, gap_knots) = gap_axis;
    let (lo, hi) = (from.min(to), from.max(to));
    if lo < gap_domain[0] || hi > gap_domain[1] {
        return Ok(false);
    }
    let first = fixed == side_domain[0];
    let mult = side_degree + 1;
    spend(budget, mult)?;
    let side = if first {
        0
    } else {
        side_count
            .checked_sub(1)
            .ok_or_else(|| bad("missing Form pole side"))?
    };
    let end_knots = if first {
        side_knots.get(..mult)
    } else {
        side_knots.get(side_count..)
    };
    if !end_knots.is_some_and(|k| k.len() == mult && k.iter().all(|&x| x == fixed)) {
        return Ok(false);
    }
    let mut previous: Option<Homogeneous> = None;
    for (i, span) in gap_knots.windows(gap_degree + 2).enumerate() {
        spend(budget, 1)?;
        let [start, .., end] = span else {
            return Err(bad("invalid Form pole knot span"));
        };
        if *start >= hi || *end <= lo {
            continue;
        }
        let [u, v] = if fixed_u { [side, i] } else { [i, side] };
        let point = *net
            .ctrl
            .get(v * nu + u)
            .ok_or_else(|| bad("missing Form pole coefficient"))?;
        spend(budget, 4)?;
        if let Some(other) = previous {
            let equal = if point[3] == other[3] {
                point == other
            } else {
                let [x, y, z, w] = point;
                let [ox, oy, oz, ow] = other;
                [x, y, z].into_iter().zip([ox, oy, oz]).all(|(c, oc)| {
                    Expansion::of(c)
                        .mul(&Expansion::of(ow))
                        .sub(&Expansion::of(oc).mul(&Expansion::of(w)))
                        .sign()
                        == 0
                })
            };
            if !equal {
                return Ok(false);
            }
        } else {
            previous = Some(point);
        }
    }
    Ok(previous.is_some())
}
