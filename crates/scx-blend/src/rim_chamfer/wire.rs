// Written for solidcorex. Apache-2.0.
//! Construct and bound an equal-distance ruled strip in the normal sections of a closed rim.
use scx_brep::{Brep, EdgeId, EdgeShape, UseGeom};
mod round;
use scx_num::interval::Ivl;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{
    Net, NurbsSurface,
    ParamAxis::{U, V},
};
use scx_surface::Surface;

use scx_num::ring::Ring;
use std::array::from_fn as arr;
use std::ops::{Add, Div, Mul, Neg, Sub};
type I = Ivl;
fn positive(x: f64) -> bool {
    x > 0. && x.is_finite()
}
fn below(x: f64, y: f64) -> bool {
    x < y && x.is_finite() && y.is_finite()
}
// All polynomial tables use zero extension in each dimension. For the
// spatial tuples the caller walks exactly the dimension of that tuple.
trait Terms<T> {
    fn term(&self, index: usize) -> T;
}
impl<const K: usize, T: Copy + Default> Terms<T> for [T; K] {
    #[inline]
    fn term(&self, index: usize) -> T {
        self.get(index).copied().unwrap_or_default()
    }
}
fn ii(a: f64) -> I {
    I::from(a)
}
const N: usize = 8;
const D: usize = N - 1;
const NODES: [f64; N] = [-1., -0.875, -0.625, -0.25, 0.25, 0.625, 0.875, 1.];

// A center polynomial plus a uniform absolute error. All exact values at
// |z|<=1 are enclosed. A derivative is taken only of the initial Bernstein
// conversion, whose error is an L1 bound on coefficient errors.
#[derive(Copy, Clone, Default)]
struct Encl {
    c: [f64; N],
    e: f64,
}
const FLOOR: f64 = 1e-190;
fn inflate(x: f64) -> f64 {
    x * (1. + 128. * f64::EPSILON) + FLOOR
}
impl Encl {
    fn coeff(t: [I; N]) -> Self {
        let c = t.map(I::mid);
        let mut e = 0.;
        for k in 0..N {
            e += (t.term(k) - ii(c.term(k))).mag();
        }
        Self { c, e: inflate(e) }
    }
    fn const_i(v: I) -> Self {
        let mut c = [0.; N];
        c[0] = v.mid();
        Self {
            c,
            e: (v - ii(c[0])).mag().max(FLOOR),
        }
    }
    fn abs(self) -> f64 {
        self.c.iter().map(|x| x.abs()).sum()
    }
    fn range(self) -> I {
        let delta = inflate(self.c[1..].iter().map(|x| x.abs()).sum::<f64>() + self.e);
        ii(self.c[0]) + I::new(-delta, delta)
    }
    fn scaled(self, k: I) -> Self {
        let x = k.mid();
        let z = self.abs();
        let err =
            (self.e * x.abs()) + (k - ii(x)).mag() * (z + self.e) + f64::EPSILON * z * x.abs();
        Self {
            c: self.c.map(|t| t * x),
            e: inflate(err),
        }
    }
    fn euclidean(self, o: I, s: I) -> Self {
        (self - Self::const_i(o)).scaled(ii(1.) / s)
    }
    fn derivative(self) -> Self {
        let mut c = [0.; N];
        for j in 1..=D {
            let value = self.c.term(j) * (j as f64);
            if let Some(slot) = c.get_mut(j - 1) {
                *slot = value;
            }
        }
        let err = (D as f64) * (self.e + f64::EPSILON * self.abs());
        Self { c, e: inflate(err) }
    }
}
impl Add for Encl {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let c = arr(|i| self.c.term(i) + b.c.term(i));
        let err = self.e + b.e + f64::EPSILON * (self.abs() + b.abs());
        Self { c, e: inflate(err) }
    }
}
impl Sub for Encl {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        let c = arr(|i| self.c.term(i) - b.c.term(i));
        let err = self.e + b.e + f64::EPSILON * (self.abs() + b.abs());
        Self { c, e: inflate(err) }
    }
}
impl Mul for Encl {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let mut c = [0.; N];
        let mut tail = 0.;
        let mut sum = 0.;
        for k in 0..N {
            let mut p = self.c.term(k) * b.c[0];
            for j in 1..=k {
                p += self.c.term(k - j) * b.c.term(j);
            }
            let value = p;
            if let Some(slot) = c.get_mut(k) {
                *slot = value;
            }
            if k > 0 {
                sum += b.c.term(N - k).abs();
                tail += self.c.term(k).abs() * sum;
            }
        }
        let x = self.abs();
        let y = b.abs();
        let err = (y + b.e) * self.e + x * b.e + tail + (2 * N) as f64 * f64::EPSILON * x * y;
        Self { c, e: inflate(err) }
    }
}

type E = Encl;
impl Neg for E {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            c: self.c.map(|v| -v),
            e: self.e,
        }
    }
}
impl Ring for E {
    fn lift(x: f64) -> Self {
        let mut c = [0.; N];
        c[0] = x;
        Self { c, e: 0. }
    }
}
impl Div for E {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let mut c = [0.; N];
        for i in 0..N {
            let mut y = self.c.term(i);
            for j in 1..=i {
                y -= c.term(i - j) * b.c.term(j);
            }
            let value = y / b.c[0];
            if let Some(slot) = c.get_mut(i) {
                *slot = value;
            }
        }
        let guess = Self { c, e: 0. };
        let residue = (self - guess * b).range();
        let range = b.range();
        if range.lo <= 0. && range.hi >= 0. {
            return Self {
                c,
                e: f64::INFINITY,
            };
        }
        Self {
            c,
            e: (residue / range).mag(),
        }
    }
}
impl E {
    fn sqrt(self) -> Self {
        let mut c = [0.; N];
        c[0] = self.c[0].sqrt();
        for i in 1..N {
            let mut y = self.c.term(i);
            for j in 1..i {
                y -= c.term(i - j) * c.term(j);
            }
            let value = y / (2. * c[0]);
            if let Some(slot) = c.get_mut(i) {
                *slot = value;
            }
        }
        let g = Self { c, e: 0. };
        let r = self.range();
        let p = g.range();
        if !(p.lo > 0. && r.lo > 0.) {
            return Self {
                c,
                e: f64::INFINITY,
            };
        }
        let rem = (self - g * g).range();
        Self {
            c,
            e: (rem / (p + r.sqrt())).mag(),
        }
    }
    fn variable(t: I, h: I) -> Self {
        let mut p = [ii(0.); N];
        p[0] = t;
        p[1] = h;
        Self::coeff(p)
    }
}
fn bern() -> [[f64; N]; N] {
    let mut a = [[0.; N]; N];
    for j in 0..N {
        let mut p = [0.; N];
        p[0] = 1.;
        for (k, &x) in NODES.iter().enumerate() {
            if k == j {
                continue;
            }
            let d = if k > j { k - 1 } else { k };
            let l = (-1. - x) / (NODES.term(j) - x);
            let r = (1. - x) / (NODES.term(j) - x);
            for i in (0..=d + 1).rev() {
                let b = if i > 0 {
                    i as f64 * p.term(i - 1) * r
                } else {
                    0.
                };
                let value = ((d + 1 - i) as f64 * p.term(i) * l + b) / (d + 1) as f64;
                if let Some(slot) = p.get_mut(i) {
                    *slot = value;
                }
            }
        }
        for i in 0..N {
            let value = p.term(i);
            if let Some(slot) = a.get_mut(i).and_then(|p| p.get_mut(j)) {
                *slot = value;
            }
        }
    }
    a
}
fn extraction() -> [[f64; N]; N] {
    // Degree 7 binomial coefficients and powers of two are exact.
    let mut m = [[0.; N]; N];
    let bin = [1., 7., 21., 35., 35., 21., 7., 1.];
    for i in 0..N {
        let value = bin.term(i) / 128.;
        if let Some(slot) = m.get_mut(0).and_then(|p| p.get_mut(i)) {
            *slot = value;
        }
        for j in 0..D {
            let s = if j < i { 1. } else { -1. };
            for k in (0..=j).rev() {
                let value = s * m.term(k).term(i);
                if let Some(slot) = m.get_mut(k + 1).and_then(|p| p.get_mut(i)) {
                    *slot += value;
                }
            }
        }
    }
    m
}
fn from_bernstein(m: &[[f64; N]; N], controls: [I; N]) -> Encl {
    let o = ii(controls[0].mid());
    let p = controls.map(|a| a - o);
    Encl::coeff(arr(|i| {
        let mut a = if i == 0 { o } else { ii(0.) };
        for j in 0..N {
            a = a + p.term(j) * ii(m.term(i).term(j));
        }
        a
    }))
}
pub struct Fit {
    fit: [[f64; N]; N],
    mat: [[f64; N]; N],
}
impl Fit {
    pub fn new() -> Self {
        Self {
            fit: bern(),
            mat: extraction(),
        }
    }
    fn make(&self, a: [f64; N]) -> [f64; N] {
        let mut z = arr(|j| {
            a[0] + (0..N)
                .map(|k| (a.term(k) - a[0]) * self.fit.term(j).term(k))
                .sum::<f64>()
        });
        z[0] = a[0];
        z[D] = a[D];
        z
    }
    fn read(&self, p: [f64; N]) -> E {
        from_bernstein(&self.mat, p.map(ii))
    }
}

// A proper signed permutation. The cross product of the partials and
// the sense of the material stay fixed. No translation or knot fitting.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Axes {
    Forward,
    Left,
    Back,
    Right,
}
impl Axes {
    fn inverse(self) -> Self {
        match self {
            Self::Left => Self::Right,
            Self::Right => Self::Left,
            x => x,
        }
    }
    fn map(self, [x, y]: [f64; 2]) -> [f64; 2] {
        match self {
            Self::Forward => [x, y],
            Self::Back => [-x, -y],
            Self::Left => [-y, x],
            Self::Right => [y, -x],
        }
    }
    fn along(a: [f64; 2], b: [f64; 2], vertical: bool) -> Result<Self, String> {
        let j = usize::from(!vertical);
        if a.term(j) < b.term(j) {
            Ok(if vertical { Self::Forward } else { Self::Right })
        } else if b.term(j) < a.term(j) {
            Ok(if vertical { Self::Back } else { Self::Left })
        } else {
            Err("ambiguous chain direction".into())
        }
    }
    fn chart(self, s: &NurbsSurface<3>) -> NurbsSurface<3> {
        match self {
            Self::Forward => s.clone(),
            Self::Back => s.reversed(U).reversed(V),
            Self::Left => s.swapped().reversed(U),
            Self::Right => s.swapped().reversed(V),
        }
    }
}
impl Plan {
    pub(super) fn cells(&self) -> usize {
        self.span.len()
    }
    // One planar cap and an untrimmed common wall. Source-edge parameters
    // need not be angular, uniform or identical to wall U. Read the actual
    // longitudinal seams, which are exact isoparametric lines on the wall.
    pub fn new(base: &Brep, ids: &[EdgeId]) -> Result<Self, String> {
        use scx_curve::Curve2;
        use scx_num::frame::Sense;
        if ids.len() < 2 {
            return Err("incomplete chain".into());
        }
        // Find the planar rim once. Looking up the use of each edge
        // separately would scan the same long loop for every member.
        let cap = base
            .edge(*ids.first().ok_or("empty rim")?)
            .ok_or("absent edge")?
            .uses_on(|face| matches!(face.surface(), Surface::Plane(_)))
            .next()
            .ok_or("missing plane")?
            .face();
        if cap.loops().len() != 1 || cap.uses().count() != ids.len() {
            return Err("inconsistent cap".into());
        }
        let mut members = std::collections::BTreeSet::new();
        for p in cap.uses() {
            if p.sense() != Sense::Forward
                || !matches!(p.geom(), UseGeom::Pcurve { .. })
                || !members.insert(p.edge().id())
            {
                return Err("inconsistent cap".into());
            }
        }
        let mut target = None;
        let mut frame = None;
        let mut range = None;
        let mut records = Vec::with_capacity(ids.len());
        let mut wall = None;
        let mut solid = true;
        for &id in ids {
            let edge = base.edge(id).ok_or("absent edge")?;
            if !matches!(edge.shape(), EdgeShape::Curve { .. })
                || edge.fins().len() != 2
                || !members.remove(&id)
            {
                return Err("unsupported edge".into());
            }
            let side = edge
                .uses_on(|f| matches!(f.surface(), Surface::Nurbs(_)))
                .next()
                .ok_or("missing wall")?;
            if !matches!(side.geom(), UseGeom::Pcurve { .. }) {
                return Err("unsupported edge".into());
            }
            let w = side.face();
            solid &= w.shell(scx_brep::FaceSide::Front).region().is_solid()
                != w.shell(scx_brep::FaceSide::Back).region().is_solid();
            let support = (
                w.surface(),
                w.shell(scx_brep::FaceSide::Back).region().is_solid(),
            );
            if wall.is_some_and(|prev| prev != support) {
                return Err("support mismatch".into());
            }
            wall = Some(support);
            if w.loops().len() != 1 || w.uses().count() != 4 {
                return Err("wall is trimmed".into());
            }
            let Surface::Nurbs(net) = w.surface() else {
                return Err("unexpected support".into());
            };
            if !(1..ORDER).contains(&net.degree(U)) || !(1..ORDER).contains(&net.degree(V)) {
                return Err("unsupported degree".into());
            }
            let seam = |k: usize| -> Result<([f64; 2], bool), String> {
                let endpoint = *edge.ends().get(k).ok_or("missing endpoint")?;
                let mut found = w
                    .uses()
                    .filter(|u| u.edge().id() != id && u.edge().ends().contains(&endpoint));
                let line = found.next().ok_or("missing wall trim")?;
                let UseGeom::Pcurve {
                    curve: Curve2::Line(v),
                    interval,
                } = line.geom()
                else {
                    return Err("nonlinear wall trim".into());
                };
                let vertical = v.direction().x == 0.;
                if found.next().is_some() || vertical == (v.direction().y == 0.) {
                    return Err("not an iso trim".into());
                }
                let j = usize::from(line.edge().ends()[1] == endpoint);
                let uv = v
                    .point(if j == 0 {
                        interval.min()
                    } else {
                        interval.max()
                    })
                    .to_array();
                Ok((uv, vertical))
            };
            let (a, vertical) = seam(0)?;
            let (b, same) = seam(1)?;
            let axes = Axes::along(a, b, vertical)?;
            if vertical != same || frame.is_some_and(|x| x != axes) {
                return Err("mixed trim frames".into());
            }
            frame = Some(axes);
            let [u0, y] = axes.map(a);
            let [u1, z] = axes.map(b);
            let (p, q) = if vertical { (U, V) } else { (V, U) };
            let end = |axis| net.knot_vector(axis).ends();
            let domain = match axes {
                Axes::Left | Axes::Back => (-end(p).1, -end(p).0),
                _ => end(p),
            };
            let cross = match axes {
                Axes::Right | Axes::Back => (-end(q).1, -end(q).0),
                _ => end(q),
            };
            if range.is_some_and(|x| x != domain) || !net.knot_vector(p).is_clamped() {
                return Err("different or unclamped domains".into());
            }
            range = Some(domain);
            if y != z || (y != cross.0 && y != cross.1) || target.is_some_and(|t| t != y) {
                return Err("non-end or inconsistent wall trim".into());
            }
            target = Some(y);
            records.push((u0, u1, id, edge.ends()));
        }
        records.sort_by(|a, b| a.0.total_cmp(&b.0));
        let first = records.first().ok_or("empty rim")?;
        let last = records.last().ok_or("missing rim")?;
        let target = target.ok_or("no end")?;
        let (lo, hi) = range.ok_or("no range")?;
        if first.0 != lo
            || last.1 != hi
            || last.3[1] != first.3[0]
            || records
                .array_windows::<2>()
                .any(|p| p[0].1 != p[1].0 || p[0].3[1] != p[1].3[0])
        {
            return Err("incomplete coverage".into());
        }
        let axes = frame.ok_or("empty chain")?;

        let back = cap.shell(scx_brep::FaceSide::Back).region().is_solid();
        solid &= back != cap.shell(scx_brep::FaceSide::Front).region().is_solid();
        let signs = solid.then_some([
            if back { -1. } else { 1. },
            if wall.is_some_and(|(_, back)| back) {
                -1.
            } else {
                1.
            },
        ]);
        let Surface::Plane(p) = cap.surface() else {
            return Err("unexpected support".into());
        };
        let Surface::Nurbs(w) = wall.ok_or("missing wall")?.0 else {
            return Err("unexpected support".into());
        };
        if !std::ptr::eq(w.as_ref(), w.formula()) {
            return Err("non-base formula".into());
        }
        let net = axes.chart(w);
        if !net.knot_vector(V).is_clamped()
            || net.knot_vector(U).check_continuous().is_err()
            || net.knot_vector(V).check_continuous().is_err()
        {
            return Err("discontinuous or unclamped support".into());
        }
        let frame = p.frame();
        let o = frame.origin().to_vec().to_array();
        let x = frame.x().to_array();
        let y = frame.y().to_array();
        let n = frame.x().cross(*frame.y()).to_array();
        let ordered = records.iter().map(|r| r.2).collect();
        let starts = records.iter().map(|r| (r.0 - lo) / (hi - lo)).collect();
        let enclose = matches!(
            base.edge(*ids.first().ok_or("empty rim")?)
                .ok_or("missing edge")?
                .shape(),
            EdgeShape::Curve {
                curve: scx_curve::Curve::Ellipse(_),
                ..
            }
        );
        let mut span = vec![];
        let us = net.knots(U);
        for a in net.degree(U)..us.len() - 1 - net.degree(U) {
            if us.get(a).ok_or("knot")? < us.get(a + 1).ok_or("knot")? {
                let mut c = cell(&net, o, a, target, lo, hi, false)?;
                if enclose {
                    c.cert = cell(&net, o, a, target, lo, hi, true)?.cert;
                }
                span.push(c);
            }
        }
        if span.is_empty()
            || span
                .iter()
                .zip(span.iter().cycle().skip(1))
                .any(|(a, b)| !closure(a, b, 0., 1., 6))
        {
            return Err("unproven chart join".into());
        }
        let seams = records.iter().map(|r| r.0).chain([hi]).collect();
        let mut circle = None;
        let iso = net.iso(V, target).map_err(err)?;
        let mut other_limits = vec![];
        let mut checked: Vec<&NurbsCurve<3>> = vec![];
        let mut drift = RimError::default();
        let cap = base.resolution().zone().mm().min(1e-6);
        let oval = if let EdgeShape::Curve {
            curve: scx_curve::Curve::Ellipse(e),
            ..
        } = base
            .edge(*ids.first().ok_or("empty rim")?)
            .ok_or("missing edge")?
            .shape()
        {
            if e.frame().origin() != frame.origin() {
                return Err("noncentral oval".into());
            }
            let mut arcs = vec![];
            for &(a, b, key, _) in &records {
                let EdgeShape::Curve {
                    curve: scx_curve::Curve::Ellipse(h),
                    interval,
                } = base.edge(key).ok_or("missing edge")?.shape()
                else {
                    return Err("mixed oval".into());
                };
                if h != e
                    || arcs
                        .last()
                        .is_some_and(|p: &(f64, f64, f64, f64)| p.3 != interval.min())
                {
                    return Err("discontinuous oval".into());
                }
                arcs.push((a, b, interval.min(), interval.max()));
            }
            if arcs.last().ok_or("no ellipse")?.3
                != arcs.first().ok_or("missing arc")?.2 + std::f64::consts::TAU
            {
                return Err("incomplete oval".into());
            }
            let v = oval::prove(e, &span, &arcs).ok_or("unproven oval")?;
            drift.merge(
                RimError {
                    gap: v.gap,
                    turn: v.tangent,
                },
                cap,
            )?;
            Some(v)
        } else {
            None
        };
        for (i, &(s, t, id, _)) in records.iter().enumerate() {
            let EdgeShape::Curve { curve, interval } = base.edge(id).ok_or("missing edge")?.shape()
            else {
                return Err("unexpected support".into());
            };
            let domain = [interval.min(), interval.max()];
            let rad = match curve {
                scx_curve::Curve::Circle(c) if c.frame().origin() == frame.origin() => {
                    let v = circle_match(
                        c,
                        icross(x.map(ii), y.map(ii)),
                        o,
                        &span,
                        [s, t],
                        domain,
                        cap,
                    )
                    .ok_or("circular rim not certified")?;
                    drift.merge(v, cap)?;
                    Some(c.radius().mm())
                }
                scx_curve::Curve::Ellipse(_) if oval.is_some() => None,
                scx_curve::Curve::Nurbs(w) if [s, t] == domain => {
                    let v = rim_match(w, &iso, &span, s, t).ok_or("NURBS rim not certified")?;
                    if v.gap > 0. && !checked.contains(&w.as_ref()) {
                        other_limits.push(
                            source::Limits::from_curve(w)
                                .ok_or("cannot certify source curvature")?,
                        );
                        checked.push(w);
                    }
                    drift.merge(v, cap)?;
                    None
                }
                _ => {
                    return Err(format!(
                        "unsupported rim {id:?} domain={domain:?} expected {s} {t}"
                    ));
                }
            };
            if i > 0 && circle != rad {
                return Err("mixed rim".into());
            }
            circle = rad;
        }
        let grid = net.weighted_points().unwrap_or_else(|| net.points());
        let z = grid.nrows() - 1;
        let stitched = (0..grid.ncols()).all(|j| {
            grid.get(0, j) == grid.get(z, j)
                && net.weights().is_none_or(|t| t.get(0, j) == t.get(z, j))
        });
        let bridges = bridges(&net, &span);
        Ok(Self {
            signs,
            drift,
            other_limits,
            oval,
            stitched,
            ordered,
            starts,
            bridges,
            circle,
            seams,
            span,
            fit: Fit::new(),
            o,
            x,
            y,
            n,
            axes,
            limits: if circle.is_none() {
                source::Limits::from_curve(&iso)
            } else {
                None
            },
        })
    }
}

const ORDER: usize = 5;
type Coef<T> = [[[T; 4]; ORDER]; ORDER];
#[derive(Clone)]
struct Cell {
    read: Coef<f64>,
    cert: Coef<I>,
    pu: usize,
    pv: usize,
    begin: f64,
    end: f64,
    ox: f64,
    oy: f64,
    dx: f64,
    dy: f64,
    ta: f64,
    tb: f64,
    range: [I; 2],
}
fn local_coord(h: f64, w: f64, o: f64) -> I {
    let v = scx_num::eft::fma(-w, o, h);
    I::new(v.next_down(), v.next_up())
}
fn basis(
    knots: &[f64],
    i: usize,
    origin: I,
    d: I,
    degree: usize,
) -> Result<[[I; ORDER]; ORDER], String> {
    let mut v = [[ii(0.); ORDER]; ORDER];
    v[ORDER - 1][0] = ii(1.);
    for p in 1..=degree {
        let mut w = [[ii(0.); ORDER]; ORDER];
        for j in (ORDER - p)..ORDER {
            let r = i + j - (ORDER - 1);
            let den = ii(*knots.get(r + p).ok_or("missing knot")?)
                - ii(*knots.get(r).ok_or("missing knot")?);
            if !positive(den.lo) {
                return Err("unresolved span".into());
            }
            let (a, b, c) = (
                (origin - ii(*knots.get(r).ok_or("missing knot")?)) / den,
                (ii(*knots.get(r + p).ok_or("missing knot")?) - origin) / den,
                d / den,
            );
            for m in 0..p {
                let value = w.term(j).term(m) + a * v.term(j).term(m);
                if let Some(slot) = w.get_mut(j).and_then(|p| p.get_mut(m)) {
                    *slot = value;
                }
                let value = w.term(j).term(m + 1) + c * v.term(j).term(m);
                if let Some(slot) = w.get_mut(j).and_then(|p| p.get_mut(m + 1)) {
                    *slot = value;
                }
                let value = w.term(j - 1).term(m) + b * v.term(j).term(m);
                if let Some(slot) = w.get_mut(j - 1).and_then(|p| p.get_mut(m)) {
                    *slot = value;
                }
                let value = w.term(j - 1).term(m + 1) - c * v.term(j).term(m);
                if let Some(slot) = w.get_mut(j - 1).and_then(|p| p.get_mut(m + 1)) {
                    *slot = value;
                }
            }
        }
        v = w;
    }
    Ok(v)
}

fn cell(
    w: &NurbsSurface<3>,
    o: [f64; 3],
    a: usize,
    target: f64,
    lo: f64,
    hi: f64,
    enclose: bool,
) -> Result<Cell, String> {
    let pu = w.degree(U);
    let pv = w.degree(V);
    let u = w.knots(U);
    let v = w.knots(V);
    let low = target == *v.get(pv).ok_or("missing knot")?;
    let b = if low { pv } else { v.len() - pv - 2 };
    let [l, h] = [*u.get(a).ok_or("knot")?, *u.get(a + 1).ok_or("knot")?];
    let ox = (l + h) * 0.5;
    let dx = (h - l) * 0.5;
    let range = [(ii(l) + ii(h)) * ii(0.5), (ii(h) - ii(l)) * ii(0.5)];
    let oy = if low {
        *v.get(b).ok_or("missing knot")?
    } else {
        *v.get(b + 1).ok_or("missing knot")?
    };
    let dy = if low {
        *v.get(b + 1).ok_or("missing knot")? - *v.get(b).ok_or("missing knot")?
    } else {
        *v.get(b).ok_or("missing knot")? - *v.get(b + 1).ok_or("missing knot")?
    };
    let qx = basis(u, a, range[0], range[1], pu)?;
    let qy = basis(v, b, ii(oy), ii(dy), pv)?;
    let mut c = [[[ii(0.); 4]; ORDER]; ORDER];
    for i in ORDER - 1 - pu..ORDER {
        for j in ORDER - 1 - pv..ORDER {
            let (m, l) = (a + i - (ORDER - 1), b + j - (ORDER - 1));
            let weight = match w.weights() {
                None => 1.,
                Some(t) => *t.get(m, l).ok_or("missing weight")?,
            };
            let pt = w
                .weighted_points()
                .unwrap_or_else(|| w.points())
                .get(m, l)
                .ok_or("missing control point")?;
            let xyz = w.points().get(m, l).ok_or("missing control point")?;
            let h = std::array::from_fn::<_, 4, _>(|h| {
                if h < 3 {
                    let z = local_coord(pt.term(h), weight, o.term(h));
                    if enclose {
                        z.hull((ii(xyz.term(h)) - ii(o.term(h))) * ii(weight))
                    } else {
                        z
                    }
                } else {
                    ii(weight)
                }
            });
            for p in 0..=pu {
                for q in 0..=pv {
                    let k = qx.term(i).term(p) * qy.term(j).term(q);
                    for dim in 0..4 {
                        let value = c.term(p).term(q).term(dim) + h.term(dim) * k;
                        if let Some(slot) = c
                            .get_mut(p)
                            .and_then(|p| p.get_mut(q))
                            .and_then(|p| p.get_mut(dim))
                        {
                            *slot = value;
                        }
                    }
                }
            }
        }
    }

    Ok(Cell {
        read: c.map(|e| e.map(|f| f.map(I::mid))),
        cert: c,
        pu,
        pv,
        begin: l,
        end: h,
        ox,
        oy,
        dx,
        dy,
        ta: (l - lo) / (hi - lo),
        tb: (h - lo) / (hi - lo),
        range,
    })
}

// An upper bound for replacing a stored edge by the wall isoparametric
// rim. Errors are carried into every station, including the end knots.
#[derive(Clone, Copy, Debug, Default)]
struct RimError {
    gap: f64,
    turn: f64,
}
impl RimError {
    fn merge(&mut self, next: Self, cap: f64) -> Result<(), String> {
        if !(next.gap >= 0. && next.gap < cap && next.turn >= 0.
           // Angle = 2 asin(chord/2) <= 2 chord on [0,1].
           && 2.*next.turn < scx_num::consts::PARALLEL_ANGLE_RAD)
        {
            return Err(format!("rim bound {next:?}"));
        }
        self.gap = self.gap.max(next.gap);
        self.turn = self.turn.max(next.turn);
        Ok(())
    }
}
fn homogeneous(c: &Cell, q: E) -> (T3, T3, E) {
    let mut h = c.cert.term(c.pu)[0].map(E::const_i);
    let mut hu = [iv(0.); 4];
    for i in (0..c.pu).rev() {
        for k in 0..4 {
            let value = hu.term(k) * q + h.term(k);
            if let Some(slot) = hu.get_mut(k) {
                *slot = value;
            }
            let value = h.term(k) * q + E::const_i(c.cert.term(i).term(0).term(k));
            if let Some(slot) = h.get_mut(k) {
                *slot = value;
            }
        }
    }
    (
        arr(|j| h.term(j)),
        arr(|j| hu.term(j) * h[3] - h.term(j) * hu[3]),
        h[3],
    )
}
fn coordinate(z: f64, w: f64) -> E {
    let mut q = iv(z);
    q.c[1] = w;
    q
}
fn rim_match(
    edge: &NurbsCurve<3>,
    iso: &NurbsCurve<3>,
    span: &[Cell],
    lo: f64,
    hi: f64,
) -> Option<RimError> {
    // Equal B-spline bases and equal positive weights imply identical
    // convex coefficients. Use homogeneous controls, not rounded points.
    if edge.knot_vector() != iso.knot_vector() || edge.weights() != iso.weights() {
        return None;
    }
    let a = edge.weighted_points().unwrap_or_else(|| edge.points());
    let b = iso.weighted_points().unwrap_or_else(|| iso.points());
    if a == b {
        return Some(RimError::default());
    }
    let d = edge.knot_vector().degree();
    let knots = edge.knot_vector().knots();
    let weight = |i: usize| match edge.weights() {
        Some(w) => w.get(i).copied(),
        None => Some(1.),
    };
    let delta = |i: usize| -> Option<S3> {
        let (p, q) = (a.get(i)?, b.get(i)?);
        Some(arr(|j| ii(p.term(j)) - ii(q.term(j))))
    };
    let mut bound = RimError::default();
    let mut active = false;
    let mut next = lo;
    for (i, c) in knots
        .array_windows::<2>()
        .enumerate()
        .skip(d)
        .take(a.len() - d)
        .filter_map(|(j, [a, b])| (a < b).then_some(j))
        .zip(span)
    {
        if c.begin >= hi || c.end <= lo {
            continue;
        }
        if c.begin.max(lo) != next || c.begin != *knots.get(i)? || c.end != *knots.get(i + 1)? {
            return None;
        }
        next = c.end.min(hi);
        active = true;
        let mut gap = 0f64;
        let mut dw = 0f64;
        let mut dh = 0f64;
        let mut w = 0f64;
        for j in i - d..=i {
            if !(weight(j)? > 0. && weight(j)?.is_finite()) {
                return None;
            }
            let e = (imag2(delta(j)?).sqrt() / ii(weight(j)?)).hi;
            if !e.is_finite() {
                return None;
            }
            gap = gap.max(e);
            w = w.max(weight(j)?);
            if j < i {
                // Derivative hull on this span in its normalized coordinate.
                let k = c.range[1] * ii(d as f64)
                    / (ii(*knots.get(j + d + 1)?) - ii(*knots.get(j + 1)?));
                let (p, q) = (delta(j)?, delta(j + 1)?);
                let h = imag2(arr(|m| q.term(m) - p.term(m))).sqrt() * k;
                let v = ((ii(weight(j + 1)?) - ii(weight(j)?)) * k).mag();
                if !(h.hi.is_finite() && v.is_finite()) {
                    return None;
                }
                dh = dh.max(h.hi);
                dw = dw.max(v);
            }
        }
        // T = H'W-HW', so |delta T| <= W (|delta H'|+|delta P| |W'|).
        let upper = ii(w) * (ii(dh) + ii(gap) * ii(dw));
        let mut minimum = f64::INFINITY;
        for z in [-0.5, 0.5] {
            let (_, t, _) = homogeneous(c, coordinate(z, 0.5));
            let s = imag2(vals(t)).sqrt().lo;
            if !positive(s) {
                return None;
            }
            minimum = minimum.min(s);
        }
        let turn = (ii(2.) * upper / ii(minimum)).hi;
        if !below(turn, 1.) {
            return None;
        }
        bound.gap = bound.gap.max(gap);
        bound.turn = bound.turn.max(turn);
    }
    (active && next == hi).then_some(bound)
}
fn circle_match(
    c: &scx_curve::Circle,
    n: S3,
    o: [f64; 3],
    span: &[Cell],
    u: [f64; 2],
    theta: [f64; 2],
    cap: f64,
) -> Option<RimError> {
    let x = c.frame().x().to_array().map(ii);
    let y = c
        .frame()
        .y()
        .to_array()
        .map(|q| ii(q) * ii(c.sense().sign()));
    let r = ii(c.radius().mm());
    let zone = imag2(n).sqrt();
    if !(zone.lo > 0. && idot(icross(x, y), n).lo > 0.) {
        return None;
    }
    // Project the circle axes to the support plane. Bound the Gram
    // defect of both axes. It bounds radial drift for every phase.
    let height = (ii(idot(x, n).mag()) + ii(idot(y, n).mag())) / zone;
    let defect = ii((imag2(x) - ii(1.)).mag())
        + ii((imag2(y) - ii(1.)).mag())
        + ii(2.) * ii(idot(x, y).mag())
        + height.square();
    // With d = defect below 1/4 the projected radius and derivative
    // both have length >= sqrt(1-d) and their dot product is <= d in
    // absolute value. The radial part of the tangent is <= d/sqrt(1-d).
    // Normalizing costs at most 2/sqrt(1-d) on this error plus height.
    let turn = (ii(4.) * (defect + height)).hi;
    let gap = (r * (height + defect)).hi;
    if !(turn < 1. && gap < cap && theta[0] < theta[1]) {
        return None;
    }
    let ray = |angle: I| {
        let p = c.point_over(angle);
        [p.x - ii(o[0]), p.y - ii(o[1]), p.z - ii(o[2])]
    };
    let phase = |v: I| {
        ii(theta[0]) + (v - ii(u[0])) * (ii(theta[1]) - ii(theta[0])) / (ii(u[1]) - ii(u[0]))
    };

    let mut endpoint = 0f64;
    let mut radial = 0f64;
    let mut next = u[0];
    let unit = n.map(|a| a / zone);
    let zaxis = unit.map(E::const_i);
    let mut ends = 0;
    for s in span {
        let (lo, hi) = (s.begin.max(u[0]), s.end.min(u[1]));
        if lo >= hi {
            continue;
        }
        if lo != next {
            return None;
        }
        next = hi;
        let [qa, qb] = [lo, hi].map(|a| {
            if a == s.begin {
                ii(-1.)
            } else if a == s.end {
                ii(1.)
            } else {
                (ii(a) - s.range[0]) / s.range[1]
            }
        });
        for j in 0..2 {
            if [lo, hi].term(j) == u.term(j) {
                let (p, _) = rim(s, E::const_i([qa, qb].term(j)));
                let q = ray(ii(theta.term(j)));
                let delta = imag2(arr(|k| p.term(k).range() - q.term(k))).sqrt().hi;
                if !below(delta, cap) {
                    return None;
                }
                endpoint = endpoint.max(delta);
                ends += 1;
            }
        }
        // Split the clipped span into four intervals. Evaluate entire
        // intervals, never just the four midpoint samples. Coefficients
        // are enclosed after conversion to local coordinates.
        for j in 0..4 {
            let z = qa + (qb - qa) * ii(f64::from(2 * j + 1) / 8.);
            let half = (qb - qa) * ii(1. / 8.);
            let q = E::coeff(arr(|k| match k {
                0 => z,
                1 => half,
                _ => ii(0.),
            }));
            let (h, t, w) = homogeneous(s, q);
            let weight = w.range();
            if !positive(weight.lo) {
                return None;
            }
            let elevation = mdot(h, zaxis);
            let off = mdot(h, h) - elevation * elevation - w * w * E::const_i(r.square());
            // |rho-r| = |rho²-r²|/(rho+r) <= |rho²-r²|/r.
            let error = (ii(elevation.range().mag()) / weight
                + ii(off.range().mag()) / (weight.square() * r))
                .hi;
            if !(error < cap && error < r.lo) {
                return None;
            }
            radial = radial.max(error);
            // The projected polar angles increase throughout each span.
            // Their common half-plane at every parameter fixes the lift,
            // ruling out an extra turn between coincident seam endpoints.
            let direction = mdot(normal(h, t), zaxis).range();
            let b = ray(phase(s.range[0] + s.range[1] * q.range()));
            let proj = idot(vals(h), b) - elevation.range() * idot(b, unit);
            if !(direction.lo > 0. && proj.lo > 0.) {
                return None;
            }
        }
    }
    // Pair equal fractions of the two lifted *polar* intervals. Their
    // angular difference is affine and bounded at the two ends (< pi/2).
    // Projected unit directions times r there differ by at most the sum
    // of both projection errors and the measured endpoint disagreement.
    let projections = ii(radial) + ii(gap);
    let chord = projections + ii(endpoint);
    (ends == 2 && next == u[1]).then_some(RimError {
        gap: (projections + chord).hi,
        turn: (ii(turn) + chord / r).hi,
    })
}

#[cfg(test)]
mod rim_tests {
    use super::*;
    use scx_curve::Circle;
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
        vector3d::{Point3, Vec3},
    };
    const PI: f64 = std::f64::consts::PI;
    const TAU: f64 = std::f64::consts::TAU;
    const ROOT: f64 = std::f64::consts::FRAC_1_SQRT_2;
    const BUDGET: f64 = 1e-6;
    fn data(o: [f64; 3], drift: f64) -> (Vec<Cell>, NurbsCurve<3>) {
        let xy = [
            [1., 0.],
            [1. + drift, 1.],
            [0., 1.],
            [-1., 1.],
            [-1., 0.],
            [-1., -1.],
            [0., -1.],
            [1., -1.],
            [1., 0.],
        ];
        let u = KnotVector::new(
            2,
            vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.],
        )
        .unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let grid = Net::new(
            9,
            2,
            xy.iter()
                .flat_map(|&[x, y]| [0., 1.].map(|z| [o[0] + x, o[1] + y, o[2] + z]))
                .collect(),
        )
        .unwrap();
        let weights = Net::new(
            9,
            2,
            (0..9)
                .flat_map(|k| [if k % 2 == 0 { 1. } else { ROOT }; 2])
                .collect(),
        )
        .unwrap();
        let net = NurbsSurface::new(u, v, grid, Some(weights)).unwrap();
        (
            [2, 4, 6, 8]
                .map(|i| cell(&net, o, i, 0., 0., 1., false).unwrap())
                .to_vec(),
            net.iso(V, 0.).unwrap(),
        )
    }
    fn circle(o: [f64; 3], tilt: f64, sense: Sense) -> Circle {
        let f = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0., tilt, 1.),
            Vec3::X,
        )
        .unwrap();
        Circle::new(f, Length::from_mm(1.), sense).unwrap()
    }
    fn allowed(q: Option<RimError>) -> bool {
        q.is_some_and(|v| RimError::default().merge(v, BUDGET).is_ok())
    }
    #[test]
    fn exact_and_clipped() {
        for o in [[0.; 3], [630000., -220500., 693000.]] {
            let (s, _) = data(o, 0.);
            let c = circle(o, 1e-14, Sense::Forward);
            for (u, p) in [
                ([0., 1.], [0., TAU]),
                ([0., 0.5], [0., PI]),
                ([0.5, 1.], [-PI, 0.]),
                ([0.125, 0.375], [PI / 4., 3. * PI / 4.]),
            ] {
                let b = circle_match(&c, [0., 0., 1.].map(ii), o, &s, u, p, BUDGET);
                assert!(allowed(b), "{b:?}, o={o:?} u={u:?}");
            }
        }
    }
    #[test]
    fn extra_turn_or_backwards_or_tilted() {
        let o = [0.; 3];
        let (s, _) = data(o, 0.);
        let ok = |tilt, sense, p| {
            allowed(circle_match(
                &circle(o, tilt, sense),
                [0., 0., 1.].map(ii),
                o,
                &s,
                [0., 1.],
                p,
                BUDGET,
            ))
        };
        assert!(!ok(0., Sense::Forward, [0., 2. * TAU]));
        assert!(!ok(0., Sense::Forward, [0., TAU + 1e-5]));
        assert!(!ok(0., Sense::Reversed, [0., TAU]));
        assert!(!ok(2e-6, Sense::Forward, [0., TAU]));
    }
    #[test]
    fn warped_wall_with_perfect_ends() {
        let o = [0.; 3];
        let (s, _) = data(o, 1e-4);
        let c = circle(o, 0., Sense::Forward);
        assert!(!allowed(circle_match(
            &c,
            [0., 0., 1.].map(ii),
            o,
            &s,
            [0., 1.],
            [0., TAU],
            BUDGET
        )));
    }
    #[test]
    fn changed_control_or_weight_or_direction() {
        let o = [0.; 3];
        let (s, k) = data(o, 0.);
        let (w, h) = (k.weights().unwrap(), k.weighted_points().unwrap());
        let build = |i: usize, dh: f64, dw: f64| {
            let mut a = h.to_vec();
            let mut v = w.to_vec();
            a[i][1] += dh;
            v[i] += dw;
            NurbsCurve::from_homogeneous(k.knot_vector().clone(), a, v).unwrap()
        };
        let ok = |p: &NurbsCurve<3>, right: f64| allowed(rim_match(p, &k, &s, 0., right));
        assert!(ok(&build(1, 1e-14, 0.), 1.));
        assert!(!ok(&build(1, 1e-4, 0.), 1.));
        assert!(!ok(&build(3, 0., 1e-6), 1.));
        assert!(!ok(&build(8, 1e-5, 0.), 1.));
        assert!(ok(&build(7, 1., 0.), 0.5));
        assert!(!ok(&build(7, 1., 0.), 1.));
        let rev = NurbsCurve::from_homogeneous(
            k.knot_vector().clone(),
            h.iter().rev().copied().collect(),
            w.to_vec(),
        )
        .unwrap();
        assert!(!ok(&rev, 1.));
    }
}

pub struct Rail {
    pub space: NurbsCurve<3>,
    pub support: NurbsCurve<2>,
}
#[derive(Clone, Copy, Debug, Default)]
pub struct Bounds {
    pub gap: f64,
    pub section: f64,
    pub length: f64,
    pub jacobian: f64,
    pub segments: usize,
}
impl Bounds {
    pub fn clean(&self, zone: f64) -> bool {
        let zone = zone.min(1e-6);
        self.jacobian > 0.
            && self.gap <= zone
            && self.section <= zone
            && self.length <= zone
            && self.segments > 0
    }
}
pub struct Rails {
    pub net: NurbsSurface<3>,
    pub wall: Rail,
    pub plane: Rail,
    pub bounds: Bounds,
    pub starts: Vec<f64>,
    pub ordered: Vec<EdgeId>,
}

// An analytical rim need not have the wall's parameters. On each
// polynomial span lift its radial image to an increasing angle. The
// coefficients are homogeneous and translated before dehomogenizing.
mod oval {
    use super::{Cell, I, Terms, arr, ii, positive};
    use scx_curve::Ellipse;
    use scx_num::trig::Trig;
    type Poly = Vec<I>;
    fn sum(p: &Poly, q: &Poly, sign: f64) -> Poly {
        (0..p.len().max(q.len()))
            .map(|i| {
                p.get(i).copied().unwrap_or_else(|| ii(0.))
                    + ii(sign) * q.get(i).copied().unwrap_or_else(|| ii(0.))
            })
            .collect()
    }
    fn sub(p: &Poly, q: &Poly) -> Poly {
        sum(p, q, -1.)
    }
    fn mul(p: &Poly, q: &Poly) -> Poly {
        let mut m = vec![ii(0.); p.len() + q.len() - 1];
        for (i, &x) in p.iter().enumerate() {
            for (v, &y) in m.iter_mut().skip(i).zip(q) {
                *v = *v + x * y;
            }
        }
        m
    }
    fn scaled(p: &Poly, k: I) -> Poly {
        p.iter().map(|&v| k * v).collect()
    }
    fn deriv(p: &Poly) -> Poly {
        p.iter()
            .enumerate()
            .skip(1)
            .map(|(i, &a)| a * ii(i as f64))
            .collect()
    }
    fn at(p: &Poly, x: I) -> I {
        p.iter().rev().fold(ii(0.), |q, &v| v + x * q)
    }
    fn dot(a: &[Poly; 3], b: &[Poly; 3]) -> Poly {
        a.iter()
            .zip(b)
            .fold(vec![ii(0.)], |v, (p, q)| sum(&v, &mul(p, q), 1.))
    }
    fn mag(p: &[Poly; 3], q: I) -> I {
        p.iter().fold(ii(0.), |a, x| a + at(x, q).square()).sqrt()
    }
    fn projection(p: &[Poly; 3], axis: [f64; 3], length: I) -> Poly {
        p.iter().zip(axis).fold(vec![ii(0.)], |v, (p, x)| {
            sum(&v, &scaled(p, ii(x) / length), 1.)
        })
    }
    #[derive(Clone, Copy)]
    pub(super) struct Certificate {
        pub gap: f64,
        pub tangent: f64,
        pub reach: f64,
    }
    pub(super) fn prove(
        c: &Ellipse,
        spans: &[Cell],
        arcs: &[(f64, f64, f64, f64)],
    ) -> Option<Certificate> {
        let x = c.frame().x().to_array();
        let y = c.frame().y().to_array();
        let rx = ii(c.semi_x().mm());
        let ry = ii(c.semi_y().mm()) * ii(c.sense().sign());
        let a = x.map(|v| ii(v) * rx);
        let b = y.map(|v| ii(v) * ry);
        // Gershgorin bounds for the singular values of [A B], even for
        // stored axes that are only approximately orthonormal.
        let gram = |p: [I; 3], q: [I; 3]| (0..3).fold(ii(0.), |s, k| s + p.term(k) * q.term(k));
        let (aa, bb, ab) = (gram(a, a), gram(b, b), ii(gram(a, b).mag()));
        let low = (ii(aa.lo.min(bb.lo)) - ab).sqrt();
        let high = (ii(aa.hi.max(bb.hi)) + ab).sqrt();
        if !(low.lo > 0. && high.is_finite()) {
            return None;
        }
        let mut gap = 0f64;
        let mut turn = 0f64;
        let mut endpoint = 0f64;
        let mut count = 0;
        for &(from, to, t0, t1) in arcs {
            let mut theta = ii(0.);
            let first = count;
            let mut begin = from;
            let mut end_error = ii(0.);
            if !(t0 < t1 && from < to) {
                return None;
            }
            while begin < to {
                let span = spans.get(count)?;
                if span.begin != begin || span.end > to || span.pu == 0 {
                    return None;
                }
                count += 1;
                begin = span.end;
                let col = |k: usize| {
                    span.cert
                        .iter()
                        .take(span.pu + 1)
                        .map(|p| p[0].term(k))
                        .collect::<Poly>()
                };
                let h: [Poly; 3] = arr(col);
                let w = col(3);
                let (u, v) = (projection(&h, x, rx), projection(&h, y, ry));
                let norm = sum(&mul(&u, &u), &mul(&v, &v), 1.);
                let radial = sub(&norm, &mul(&w, &w));
                let det = sub(&mul(&u, &deriv(&v)), &mul(&v, &deriv(&u)));
                let mut rest = h.clone();
                for ((p, x), y) in rest.iter_mut().zip(a).zip(b) {
                    *p = sub(&sub(p, &scaled(&u, x)), &scaled(&v, y));
                }
                let d = h
                    .each_ref()
                    .map(|p| sub(&mul(&w, &deriv(p)), &mul(p, &deriv(&w))));
                let tangent = arr(|i| sub(&scaled(&u, b.term(i)), &scaled(&v, a.term(i))));
                let facing = dot(&d, &tangent);
                let wedge = [
                    sub(&mul(&d[1], &tangent[2]), &mul(&d[2], &tangent[1])),
                    sub(&mul(&d[2], &tangent[0]), &mul(&d[0], &tangent[2])),
                    sub(&mul(&d[0], &tangent[1]), &mul(&d[1], &tangent[0])),
                ];
                for (endpoint, q, t) in [(first + 1 == count, -1., t0), (begin == to, 1., t1)] {
                    if !endpoint {
                        continue;
                    }
                    let (s, c) = ii(t).sin_cos();
                    let m = at(&norm, ii(q)).sqrt();
                    if !positive(m.lo) {
                        return None;
                    }
                    let sep = ((at(&u, ii(q)) / m - c).square() + (at(&v, ii(q)) / m - s).square())
                        .sqrt();
                    // For unit vectors the principal angle is <= 2 * chord.
                    if !sep.is_finite() {
                        return None;
                    }
                    end_error = end_error.hull(ii(2.) * sep);
                }
                // Subdivision tightens bounds only. Determinants, norm
                // residuals and wedge products retain their cancellations.
                for k in 0..16 {
                    let x = I::new(f64::from(k) / 8. - 1., f64::from(k + 1) / 8. - 1.);
                    let ww = at(&w, x);
                    let rr = at(&norm, x);
                    let slope = at(&det, x) / rr;
                    let align = at(&facing, x);
                    if !(ww.lo > 0. && rr.lo > 0. && slope.lo > 0. && align.lo > 0.) {
                        return None;
                    }
                    theta = theta + slope * ii(0.125);
                    let error = mag(&rest, x) / ww + high * ii(at(&radial, x).mag()) / ww.square();
                    let angle = ii(2.) * mag(&wedge, x) / align;
                    if !(error.is_finite() && angle.is_finite()) {
                        return None;
                    }
                    gap = gap.max(error.hi);
                    turn = turn.max(angle.hi);
                }
            }
            // The entire angular lift must be in the requested winding
            // class. A monotone linear correction in angle can then pair the
            // endpoints exactly without moving any angle by more than err.
            let width = ii(t1) - ii(t0);
            if !(theta.is_finite() && (ii((theta - width).mag()) + ii(2.) * end_error).hi < 3.) {
                return None;
            }
            endpoint = endpoint.max(end_error.hi);
        }
        let adjustment = high * ii(endpoint);
        gap = (ii(gap) + adjustment).hi;
        turn = (ii(turn) + ii(2.) * adjustment / low).hi;
        if count != spans.len() || !(gap < 1e-6 && turn.is_finite()) {
            return None;
        }
        Some(Certificate {
            gap,
            tangent: turn,
            reach: (low.square() / high).lo,
        })
    }
}

pub struct Plan {
    signs: Option<[f64; 2]>,
    oval: Option<oval::Certificate>,
    pub ordered: Vec<EdgeId>,
    pub starts: Vec<f64>,
    stitched: bool,
    bridges: Vec<Option<Bridge>>,
    circle: Option<f64>,
    drift: RimError,
    other_limits: Vec<source::Limits>,
    seams: Vec<f64>,
    axes: Axes,
    limits: Option<source::Limits>,
    span: Vec<Cell>,
    fit: Fit,
    o: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    n: [f64; 3],
}

type F = [f64; 3];
fn dot(a: F, b: F) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn add(a: F, b: F) -> F {
    arr(|i| a.term(i) + b.term(i))
}
fn sub(a: F, b: F) -> F {
    arr(|i| a.term(i) - b.term(i))
}
fn mul(a: F, b: f64) -> F {
    a.map(|x| x * b)
}
fn norm(a: F) -> f64 {
    dot(a, a).sqrt()
}
fn cross(a: F, b: F) -> F {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
struct Jet {
    p: F,
    du: F,
    dv: F,
    duu: F,
}
impl Cell {
    fn jet<const RIM: bool>(&self, t: f64, v: f64) -> Jet {
        let s = 2. / (self.tb - self.ta);
        let x = (t - self.ta) * s - 1.;
        let mut h = [0.; 4];
        let mut hu = [0.; 4];
        let mut hv = [0.; 4];
        let mut huu = [0.; 4];
        for i in (0..=self.pu).rev() {
            let mut y = self.read.term(i)[0];
            let mut z = [0.; 4];
            if !RIM {
                y = self.read.term(i).term(self.pv);
                for l in (0..self.pv).rev() {
                    for k in 0..4 {
                        let value = z.term(k) * v + y.term(k);
                        if let Some(slot) = z.get_mut(k) {
                            *slot = value;
                        }
                        let value = y.term(k) * v + self.read.term(i).term(l).term(k);
                        if let Some(slot) = y.get_mut(k) {
                            *slot = value;
                        }
                    }
                }
            }
            for k in 0..4 {
                if RIM {
                    let value = huu.term(k) * x + 2. * hu.term(k);
                    if let Some(slot) = huu.get_mut(k) {
                        *slot = value;
                    }
                } else {
                    let value = hv.term(k) * x + z.term(k);
                    if let Some(slot) = hv.get_mut(k) {
                        *slot = value;
                    }
                }
                let value = hu.term(k) * x + h.term(k);
                if let Some(slot) = hu.get_mut(k) {
                    *slot = value;
                }
                let value = h.term(k) * x + y.term(k);
                if let Some(slot) = h.get_mut(k) {
                    *slot = value;
                }
            }
        }
        let inv = 1. / h[3];
        let p = arr(|i| h.term(i) * inv);
        let du = arr(|i| (hu.term(i) - p.term(i) * hu[3]) * inv);
        let dv = arr(|i| (hv.term(i) - p.term(i) * hv[3]) * inv);
        let duu = if RIM {
            arr(|i| (huu.term(i) - p.term(i) * huu[3] - 2. * du.term(i) * hu[3]) * inv * s * s)
        } else {
            [0.; 3]
        };
        Jet {
            p,
            du: mul(du, s),
            dv,
            duu,
        }
    }
}
struct Shot {
    a: F,
    tang: F,
    wall: F,
    v: f64,
    q: f64,
}
const GAUSS: [(f64, f64); 4] = [
    (0.06943184420297371, 0.17392742256872693),
    (0.33000947820757187, 0.32607257743127305),
    (0.6699905217924281, 0.32607257743127305),
    (0.9305681557970262, 0.17392742256872693),
];
impl Plan {
    fn at<const RIM: bool>(&self, cell: &Cell, t: f64, v: f64) -> Jet {
        if t >= cell.ta && t <= cell.tb {
            return cell.jet::<RIM>(t, v);
        }
        let t = t.rem_euclid(1.);
        let j = self
            .span
            .partition_point(|c| c.tb < t)
            .min(self.span.len() - 1);
        self.span.get(j).unwrap_or(cell).jet::<RIM>(t, v)
    }
    fn hit(&self, c: &Cell, u: f64, v: f64, mut q: f64) -> Option<(Shot, f64)> {
        let wall = c.jet::<false>(u, v);
        let mut a = self.at::<true>(c, q, 0.);
        for _ in 0..8 {
            let d = sub(wall.p, a.p);
            let f = dot(a.du, d);
            let den = dot(a.du, a.du) - dot(a.duu, d);
            if !positive(den) {
                return None;
            }
            if f.abs() < 1e-12 * norm(a.du) {
                break;
            }
            q += f / den;
            a = self.at::<true>(c, q, 0.);
        }
        let tang = mul(a.du, 1. / norm(a.du));
        if !below(dot(tang, sub(wall.p, a.p)).abs(), 1e-10) {
            return None;
        }
        let eval = |t: f64| {
            let mut x = q + t * (u - q);
            let mut h = self.at::<false>(c, x, v * t);
            for _ in 0..6 {
                let res = dot(tang, sub(h.p, a.p));
                if res.abs() < 1e-12 {
                    break;
                }
                x -= res / dot(tang, h.du);
                h = self.at::<false>(c, x, v * t);
            }
            norm(sub(h.dv, mul(h.du, dot(tang, h.dv) / dot(tang, h.du))))
        };
        let arc = |a: f64, b: f64| {
            (b - a)
                * GAUSS
                    .iter()
                    .map(|&(s, w)| w * eval(a + (b - a) * s))
                    .sum::<f64>()
        };
        let length = if c.pu == 3 && self.circle.is_none() && (q < c.ta || q > c.tb) {
            let side = if q < c.ta { c.ta } else { c.tb };
            let mut s = ((side - q) / (u - q)).clamp(0., 1.);
            for _ in 0..10 {
                let jet = c.jet::<false>(side, v * s);
                let f = dot(tang, sub(jet.p, a.p));
                if f.abs() < 1e-13 {
                    break;
                }
                s = (s - f / (v * dot(tang, jet.dv))).clamp(0., 1.);
            }
            v * (arc(0., s) + arc(s, 1.))
        } else {
            v * arc(0., 1.)
        };
        Some((
            Shot {
                a: a.p,
                tang,
                wall: wall.p,
                v,
                q,
            },
            length,
        ))
    }
    fn shoot(&self, c: &Cell, u: f64, r: f64) -> Option<Shot> {
        let j = c.jet::<false>(u, 0.);
        let speed = norm(sub(j.dv, mul(j.du, dot(j.du, j.dv) / dot(j.du, j.du))));
        let mut v = (r / speed).min(1.);
        let mut q = u;
        let mut prev = (0., 0.);
        for _ in 0..10 {
            if !(0. < v && v <= 1.) {
                return None;
            }
            let (s, l) = self.hit(c, u, v, q)?;
            if (l - r).abs() < 2e-12 {
                return Some(s);
            }
            q = s.q;
            let dv = (v - prev.0) * (r - l) / (l - prev.1);
            prev = (v, l);
            v += dv;
        }
        None
    }
}

#[derive(Clone, Copy)]
struct Section {
    lo: f64,
    hi: f64,
    id: usize,
    cp: [[f64; 11]; N],
}
impl Plan {
    fn node(&self, id: usize, u: f64, r: f64) -> Result<[f64; 11], String> {
        let c = self.span.get(id).ok_or("no span")?;
        let s = self
            .shoot(c, u, r)
            .ok_or_else(|| format!("section outside span {id}, {u}"))?;
        let inward = cross(self.n, s.tang);
        let q = add(s.a, mul(inward, r));
        let x = if u == 1. {
            *self.seams.last().ok_or("no seam")?
        } else if let Ok(k) = self.starts.binary_search_by(|s| s.total_cmp(&u)) {
            *self.seams.get(k).ok_or("no seam")?
        } else if u == c.ta || u == c.tb {
            if u == c.ta { c.begin } else { c.end }
        } else {
            c.ox + c.dx * (2. * (u - c.ta) / (c.tb - c.ta) - 1.)
        };
        let y = c.oy + c.dy * s.v;
        Ok([
            s.wall[0],
            s.wall[1],
            s.wall[2],
            q[0],
            q[1],
            q[2],
            x,
            y,
            dot(q, self.x),
            dot(q, self.y),
            self.pullback(id, s.q),
        ])
    }
    fn piece(&self, id: usize, lo: f64, hi: f64, r: f64) -> Result<Section, String> {
        let mut p = [[0.; 11]; N];
        for (i, t) in NODES.into_iter().enumerate() {
            let u = if i == D {
                hi
            } else {
                lo + (hi - lo) * (t + 1.) * 0.5
            };
            let value = self.node(id, u, r)?;
            if let Some(slot) = p.get_mut(i) {
                *slot = value;
            }
        }
        let cp: [[f64; N]; 11] = arr(|k| self.fit.make(p.map(|t| t.term(k))));
        Ok(Section {
            lo,
            hi,
            id,
            cp: arr(|i| arr(|k| cp.term(k).term(i))),
        })
    }
    fn process(
        &self,
        id: usize,
        a: f64,
        b: f64,
        r: f64,
        depth: usize,
        cuts: &mut Vec<Section>,
        bound: &mut Bounds,
    ) -> Result<(), String> {
        let mut s = self.piece(id, a, b, r)?;
        if id > 0 && a == self.span.get(id).ok_or("no span")?.ta {
            let prev = self.node(id - 1, a, r)?;
            s.cp[0][..10].copy_from_slice(&prev[..10]);
        }
        if b == 1. {
            let first = self.node(0, 0., r)?;
            s.cp[D][..6].copy_from_slice(&first[..6]);
            s.cp[D][7..10].copy_from_slice(&first[7..10]);
        }
        {
            if let Some(new) = self.constrained(&s, r) {
                s = new;
            }
            let candidate = if self.limits.is_some() && !coherent(&s) {
                Err("orientation of control line".into())
            } else {
                self.certificate(&s, cuts.len(), r)
            };
            match candidate {
                Ok(m) => {
                    bound.jacobian = bound.jacobian.min(m.jacobian);
                    bound.gap = bound.gap.max(m.gap);
                    bound.section = bound.section.max(m.section);
                    bound.length = bound.length.max(m.length);
                    bound.segments += 1;
                }
                Err(msg) => {
                    let mid = if msg.starts_with("orientation") {
                        self.source_split(&s, r).unwrap_or((a + b) * 0.5)
                    } else {
                        (a + b) * 0.5
                    };
                    if depth == 0 || !(a < mid && mid < b) {
                        return Err(msg);
                    }
                    self.process(id, a, mid, r, depth - 1, cuts, bound)?;
                    return self.process(id, mid, b, r, depth - 1, cuts, bound);
                }
            }
        }
        cuts.push(s);
        Ok(())
    }

    fn tasks(&self, r: f64) -> Result<Vec<(usize, f64, f64)>, String> {
        if !(r > 0. && r.is_finite()) {
            return Err("positive finite width required".into());
        }
        if self.oval.is_some_and(|o| r >= o.reach) {
            return Err("elliptic curvature limit".into());
        }
        if self
            .limits
            .iter()
            .chain(&self.other_limits)
            .any(|l| !l.allows(r))
        {
            return Err("source at curvature limit".into());
        }
        let mut packets = vec![];
        for (id, c) in self.span.iter().enumerate() {
            let n = ((c.tb - c.ta) * 32.).round().max(3.) as usize;
            let mut splitters = self.station_nodes(id, r)?;
            splitters.extend_from_slice(&self.starts);
            splitters.sort_by(f64::total_cmp);
            for j in 0..n {
                let knot = |k| {
                    if k == n {
                        c.tb
                    } else {
                        c.ta + (c.tb - c.ta) * (k as f64) / (n as f64)
                    }
                };
                let (mut start, end) = (knot(j), knot(j + 1));
                for &split in &splitters {
                    if start < split && split < end {
                        packets.push((id, start, split));
                        start = split;
                    }
                }
                packets.push((id, start, end));
            }
        }

        Ok(packets)
    }
    fn packet(&self, (id, a, b): (usize, f64, f64), r: f64) -> Result<Block, String> {
        let mut cuts = Vec::with_capacity(1);
        let mut bounds = Bounds {
            jacobian: f64::INFINITY,
            ..Bounds::default()
        };
        self.process(id, a, b, r, 7, &mut cuts, &mut bounds)?;
        Ok(Block { cuts, bounds })
    }

    pub(super) fn prepare_packets(&self, r: f64) -> Result<Vec<(usize, f64, f64)>, String> {
        self.tasks(r)
    }
    pub(super) fn apply(
        &self,
        r: f64,
        packets: &[(usize, f64, f64)],
        executor: &dyn scx_algo::executor::Executor,
        stop: &scx_num::budget::Stop,
    ) -> Result<Rails, String> {
        let out = scx_algo::executor::map(executor, packets.len(), |i| {
            stop.check().map_err(err)?;
            self.packet(*packets.get(i).ok_or("missing packet")?, r)
        })
        .ok_or("incomplete dispatch")?;
        self.finish(out.into_iter().collect::<Result<Vec<_>, _>>()?)
    }
    fn finish(&self, out: Vec<Block>) -> Result<Rails, String> {
        let mut cuts = Vec::with_capacity(out.len());
        let mut bounds = Bounds {
            jacobian: f64::INFINITY,
            ..Bounds::default()
        };
        for mut block in out {
            let m = block.bounds;
            bounds.jacobian = bounds.jacobian.min(m.jacobian);
            bounds.section = bounds.section.max(m.section);
            bounds.length = bounds.length.max(m.length);
            bounds.gap = bounds.gap.max(m.gap);
            bounds.segments += m.segments;
            cuts.append(&mut block.cuts);
        }
        if cuts.first().is_none_or(|q| q.lo != 0.)
            || cuts.last().is_none_or(|q| q.hi != 1.)
            || cuts
                .array_windows::<2>()
                .any(|[a, b]| a.hi != b.lo || a.cp[D][..10] != b.cp[0][..10])
        {
            return Err("mismatched packets".into());
        }
        let mut ticks = vec![0.; N];
        let mut wall = vec![];
        let mut end = vec![];
        let mut front = vec![];
        let mut back = vec![];
        let mut grid = vec![];

        for (i, p) in cuts.iter_mut().enumerate() {
            if i > 0 {
                ticks.extend(std::iter::repeat_n(p.lo, D));
            }
            for (j, row) in p.cp.iter().enumerate() {
                if i > 0 && j == 0 {
                    continue;
                }

                let a = add(self.o, [row[0], row[1], row[2]]);
                let b = add(self.o, [row[3], row[4], row[5]]);
                grid.extend([a, b]);
                end.push(b);
                wall.push(a);
                front.push(self.axes.inverse().map([row[6], row[7]]));
                back.push([row[8], row[9]]);
            }
        }
        ticks.extend([1.; N]);
        let u = KnotVector::new(D, ticks).map_err(err)?;
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).map_err(err)?;
        let net = NurbsSurface::new(
            u.clone(),
            v.clone(),
            Net::new(grid.len() / 2, 2, grid).map_err(err)?,
            None,
        )
        .map_err(err)?
        .with_period(U)
        .map_err(err)?;
        let rail = |p, q| -> Result<Rail, String> {
            Ok(Rail {
                space: NurbsCurve::new(u.clone(), p, None).map_err(err)?,
                support: NurbsCurve::new(u.clone(), q, None).map_err(err)?,
            })
        };
        let out = Rails {
            net,
            wall: rail(wall, front)?,
            plane: rail(end, back)?,
            ordered: self.ordered.clone(),
            starts: self.starts.clone(),
            bounds,
        };
        Ok(out)
    }
}
fn err(x: impl std::fmt::Debug) -> String {
    format!("{x:?}")
}

pub struct Block {
    cuts: Vec<Section>,
    bounds: Bounds,
}

// Generated with exact rational root bracketing in gauss.py.
const G3: [(f64, f64); 3] = [
    (0.11270166537925831, 0.2777777777777778),
    (0.5, 0.4444444444444444),
    (0.8872983346207417, 0.2777777777777778),
];
const G4: [(f64, f64); 4] = [
    (0.06943184420297371, 0.17392742256872692),
    (0.33000947820757187, 0.32607257743127305),
    (0.6699905217924281, 0.32607257743127305),
    (0.9305681557970263, 0.17392742256872692),
];
const G5: [(f64, f64); 5] = [
    (0.046910077030668004, 0.11846344252809454),
    (0.23076534494715845, 0.23931433524968324),
    (0.5, 0.28444444444444444),
    (0.7692346550528415, 0.23931433524968324),
    (0.953089922969332, 0.11846344252809454),
];
const G6: [(f64, f64); 6] = [
    (0.03376524289842399, 0.08566224618958518),
    (0.16939530676686773, 0.1803807865240693),
    (0.38069040695840156, 0.23395696728634552),
    (0.6193095930415985, 0.23395696728634552),
    (0.8306046932331322, 0.1803807865240693),
    (0.966234757101576, 0.08566224618958518),
];
const G7: [(f64, f64); 7] = [
    (0.025446043828620736, 0.06474248308443485),
    (0.12923440720030277, 0.13985269574463832),
    (0.2970774243113014, 0.19091502525255946),
    (0.5, 0.2089795918367347),
    (0.7029225756886985, 0.19091502525255946),
    (0.8707655927996972, 0.13985269574463832),
    (0.9745539561713793, 0.06474248308443485),
];
fn knots(k: usize) -> (&'static [(f64, f64)], f64) {
    match k {
        3 => (&G3, 2800.),
        4 => (&G4, 44100.),
        5 => (&G5, 698544.),
        6 => (&G6, 11099088.),
        7 => (&G7, 176679360.),
        _ => unreachable!(),
    }
}

type T3 = [E; 3];
type S3 = [I; 3];
type A4 = [I; 4];
type H4 = [E; 4];

fn iv(a: f64) -> E {
    E::lift(a)
}
fn vals(a: T3) -> S3 {
    a.map(E::range)
}
fn normal(a: T3, b: T3) -> T3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn mdot(a: T3, b: T3) -> E {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn idot(a: S3, b: S3) -> I {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn imag2(a: S3) -> I {
    a[0].square() + a[1].square() + a[2].square()
}
fn diff(a: T3, b: T3) -> T3 {
    arr(|i| a.term(i) - b.term(i))
}
fn norm_hi(a: T3) -> f64 {
    imag2(vals(a)).sqrt().hi
}
fn horner(c: &Cell, x: E, y: E) -> (H4, H4, H4) {
    let mut h = [iv(0.); 4];
    let mut d = h;
    let mut v = h;
    for i in (0..=c.pu).rev() {
        let mut a = c.cert.term(i).term(c.pv).map(E::const_i);
        let mut b = [iv(0.); 4];
        for j in (0..c.pv).rev() {
            for k in 0..4 {
                let value = b.term(k) * y + a.term(k);
                if let Some(slot) = b.get_mut(k) {
                    *slot = value;
                }
                let value = a.term(k) * y + E::const_i(c.cert.term(i).term(j).term(k));
                if let Some(slot) = a.get_mut(k) {
                    *slot = value;
                }
            }
        }
        for k in 0..4 {
            let value = d.term(k) * x + h.term(k);
            if let Some(slot) = d.get_mut(k) {
                *slot = value;
            }
            let value = v.term(k) * x + b.term(k);
            if let Some(slot) = v.get_mut(k) {
                *slot = value;
            }
            let value = h.term(k) * x + a.term(k);
            if let Some(slot) = h.get_mut(k) {
                *slot = value;
            }
        }
    }
    (h, d, v)
}
fn rim(c: &Cell, q: E) -> (T3, T3) {
    let mut h = c.cert.term(c.pu)[0].map(E::const_i);
    let mut hu = [iv(0.); 4];
    for i in (0..c.pu).rev() {
        for k in 0..4 {
            let value = hu.term(k) * q + h.term(k);
            if let Some(slot) = hu.get_mut(k) {
                *slot = value;
            }
            let value = h.term(k) * q + E::const_i(c.cert.term(i).term(0).term(k));
            if let Some(slot) = h.get_mut(k) {
                *slot = value;
            }
        }
    }
    let a = arr(|i| h.term(i) / h[3]);
    let t = arr(|i| hu.term(i) - a.term(i) * hu[3]);
    (a, t)
}
fn read_rail<const K: usize>(fit: &Fit, p: &[[f64; K]; N], o: [f64; K]) -> [E; K] {
    arr(|j| from_bernstein(&fit.mat, p.map(|row| ii(row.term(j)) - ii(o.term(j)))))
}
struct Proof<'a> {
    c: &'a Cell,
    f: [[E; ORDER]; ORDER],
    x: E,
    y: E,
    slope: I,
    tube: I,
    r: f64,
}
impl Plan {
    fn certificate(&self, p: &Section, i: usize, r: f64) -> Result<Bounds, String> {
        if !r.is_finite() || r <= 0. || p.cp.iter().flatten().any(|a| !a.is_finite()) {
            return Err("non-finite sample".into());
        }
        let c = self.span.get(p.id).ok_or("no span")?;

        if p.cp[0][6] < c.begin
            || p.cp[D][6] > c.end
            || p.cp.array_windows::<2>().any(|s| s[1][6] <= s[0][6])
        {
            return Err(format!(
                "invalid trim {:?} {:?} {:?} {:?}",
                p.cp[0][6], p.cp[D][6], c.begin, c.end
            ));
        }
        let [u, v] = read_rail(&self.fit, &p.cp.map(|k| [k[6], k[7]]), [0.; 2]);
        let x = u.euclidean(c.range[0], c.range[1]);
        let y = v.euclidean(ii(c.oy), ii(c.dy));

        let source = p.cp.map(|z| z[10]);
        if source.array_windows::<2>().any(|[u, v]| u >= v) {
            return Err("source turns".into());
        }

        let br = self.bridges.get(p.id).ok_or("no bridge")?.as_ref();
        let hc = br.map_or(c, |b| &b.hull);
        let transition = if br.is_none() && self.circle.is_none() && c.pu == 3 {
            if source[D] <= c.ta + 1e-12 && source[0] < c.ta {
                -1
            } else {
                i32::from(source[0] >= c.tb - 1e-12 && source[D] > c.tb)
            }
        } else {
            0
        };
        let n = self.span.len();
        let (src, shift) = match transition {
            -1 => (
                self.span.get((p.id + n - 1) % n).ok_or("previous span")?,
                if p.id == 0 { 1. } else { 0. },
            ),
            1 => (
                self.span.get((p.id + 1) % n).ok_or("next span")?,
                if p.id == n - 1 { -1. } else { 0. },
            ),
            _ => (hc, 0.),
        };
        if transition != 0 && !self.stitched {
            return Err("discontinuous chart transition".into());
        }
        let (ox, dx) = (
            (ii(src.ta) + ii(src.tb)) * ii(0.5) - ii(shift),
            (ii(src.tb) - ii(src.ta)) * ii(0.5),
        );
        let native = |z: f64| (ii(z) - ox) / dx;
        let inset = if qlo_needs(native(source[0]), native(source[D])) {
            ii(1.) - ii(1e-10)
        } else {
            ii(1.)
        };
        let qlo = native(source[0]) * inset;
        let qhi = native(source[D]) * inset;
        if br.is_none() && !(qlo.lo >= -1. && qhi.hi <= 1.) {
            return Err(format!("transition {qlo:?} {qhi:?}"));
        }
        let q = self.fit.read(source).euclidean(ox, dx).scaled(inset);
        let (a, derivative) = rim(src, q);
        let nn = icross(self.x.map(ii), self.y.map(ii));
        let t = if self.circle.is_some() {
            normal(nn.map(E::const_i), a)
        } else {
            derivative
        };
        let hn = imag2(nn).sqrt();
        if !positive(hn.lo) {
            return Err("invalid plane basis".into());
        }
        let height = mdot(a, nn.map(E::const_i)).range() / hn;
        let rim_gap = if let Some(radius) = self.circle {
            let residual = (mdot(a, a) - E::const_i(ii(radius).square())).range();
            (ii(height.mag()) + ii(((residual - height.square()) / ii(radius)).mag())).hi
        } else {
            height.mag()
        };
        let rim_gap = if self.drift.gap > 0. {
            (ii(rim_gap) + ii(self.drift.gap)).hi
        } else {
            rim_gap
        };
        if !below(rim_gap, 1e-6) {
            return Err(format!("original rim {rim_gap:e}"));
        }

        let wall = read_rail(
            &self.fit,
            &p.cp.map(|k| add(self.o, [k[0], k[1], k[2]])),
            self.o,
        );
        let plane = read_rail(
            &self.fit,
            &p.cp.map(|k| add(self.o, [k[3], k[4], k[5]])),
            self.o,
        );
        let [m, n] = read_rail(&self.fit, &p.cp.map(|k| [k[8], k[9]]), [0.; 2]);
        let plane_gap = norm_hi(arr(|j| {
            m.scaled(ii(self.x.term(j))) + n.scaled(ii(self.y.term(j))) - plane.term(j)
        }));
        let (h, _, _) = horner(c, x, y);
        let w = h[3].range();
        let tmin = imag2(vals(t)).sqrt().lo;
        if !(w.lo > 0. && tmin > 0. && y.range().lo >= 0. && y.range().hi <= 1.) {
            return Err("singular support".into());
        }
        let wall_gap = (ii(norm_hi(arr(|j| h.term(j) - h[3] * wall.term(j)))) / w).hi;
        let plane_seg = diff(plane, a);
        let side = mdot(plane_seg, normal(nn.map(E::const_i), t)).range();
        let margin = if self.drift.gap > 0. || self.drift.turn > 0. {
            hn * imag2(vals(t)).sqrt()
                * (ii(self.drift.gap) + ii(self.drift.turn) * ii(norm_hi(plane_seg)))
        } else {
            ii(0.)
        };
        if !below(margin.hi, side.lo) {
            return Err("reversed material side".into());
        }
        let len = (mdot(plane_seg, plane_seg) - E::const_i(ii(r).square())).range();
        let perr = (len / (ii(r) + (ii(r).square() + len).sqrt())).mag();
        let ts = [diff(wall, a), plane_seg].map(|d| (mdot(d, t).range() / ii(tmin)).mag());
        if ![plane_gap, wall_gap, perr, ts[0], ts[1]]
            .into_iter()
            .all(f64::is_finite)
        {
            return Err("undecidable station".into());
        }
        let section = ts[0].max(ts[1]);
        let section = if self.drift.gap > 0. || self.drift.turn > 0. {
            (ii(section)
                + ii(self.drift.gap)
                + ii(self.drift.turn) * ii(norm_hi(diff(wall, a)).max(norm_hi(plane_seg))))
            .hi
        } else {
            section
        };
        let gap = wall_gap.max(plane_gap);
        let span = diff(plane, wall);
        let mut jac = f64::INFINITY;
        let mid = normal(wall.map(E::derivative), span);
        let dir = mid.map(|q| iv(q.c[0]));
        for (offset, curve) in [(0, wall), (3, plane)] {
            let bound = mdot(normal(curve.map(E::derivative), span), dir).range();
            if !positive(bound.lo) {
                if self.limits.is_none() {
                    return Err(format!("orientation {bound:?}"));
                }
                let Some(lower) = bern_orientation(p, self.o, offset, dir.map(|v| ii(v.c[0])))
                else {
                    return Err(format!("orientation {bound:?}"));
                };
                jac = jac.min(lower);
                continue;
            }
            jac = jac.min(bound.lo);
        }
        if !(gap < 1e-6 && perr < 1e-6 && section < 1e-6 && jac > 0.) {
            return Err(format!(
                "rail i={i} gap={gap:e} section={section:e} perr={perr:e} jac={jac:e}"
            ));
        }
        let offset = if self.circle.is_some() {
            iv(0.)
        } else {
            mdot(a, t)
        };

        let f = projection(hc, t, offset);
        let mut pf = Proof {
            c,
            f,
            x,
            y,
            slope: ii(0.),
            tube: ii(0.),
            r,
        };
        let residual = (mdot(arr(|j| h.term(j)), t) - offset * h[3]).range().mag();
        let mut ymax = y.range().hull(ii(0.));
        let mut gate = ii(0.);
        let side = ii(f64::from(transition));
        if transition != 0 {
            gate = pf.cut_rate(side, ymax);
            if !positive((gate * side).lo) {
                return Err(format!("non-transverse root {gate:?}"));
            }
            let pad = (ii(residual) * ii(2.) / gate).mag();
            ymax.hi = (ymax + ii(pad)).hi;
            if !ymax.hi.is_finite() || ymax.hi > 1. {
                return Err("exit V".into());
            }
            gate = pf.cut_rate(side, ymax);
            if !((gate * side).lo > 0. && (ii(residual) / gate).mag() < pad) {
                return Err("unbounded seam".into());
            }
        }
        pf.prepare(ymax).or_else(|_| pf.establish(ymax))?;
        let qbox = qlo.hull(qhi);
        let mut extra = ii(0.);
        let len = if transition == 0 {
            for (s, near, inside) in [
                (ii(-1.), qlo, pf.tube.lo > -1.),
                (ii(1.), qhi, pf.tube.hi < 1.),
            ] {
                if br.is_none()
                    && !inside
                    && let Err(e) = one_side(c, s, near, qbox, ymax, self.circle.map(|_| nn))
                {
                    let gate = pf.cut_rate(s, ymax);
                    if (s * gate).lo >= 0. {
                        continue;
                    }
                    if !below((s * gate).hi, 0.) {
                        return Err(format!("{e} gate={gate:?}"));
                    }
                    extra = extra + pf.worst_speed(ymax)? * ii((ii(residual) / gate).mag());
                }
            }
            if !(qbox.lo >= pf.tube.lo && qbox.hi <= pf.tube.hi) {
                return Err("start not enclosed".into());
            }
            if let Some(b) = br {
                extra = extra + ii(b.defect(&pf, t, offset, qbox)?);
            }
            pf.length()?
        } else {
            let mut other = Proof {
                c: src,
                f: projection(src, t, offset),
                x: q,
                y,
                slope: ii(0.),
                tube: ii(0.),
                r,
            };
            other.prepare(ymax).or_else(|_| other.establish(ymax))?;
            let anchor = -side;
            if !((other.tube * anchor).lo > -1.
                && (pf.tube * side).lo > -1.
                && qbox.lo >= other.tube.lo
                && qbox.hi <= other.tube.hi
                && other.tube.lo <= anchor.lo
                && other.tube.hi >= anchor.hi
                && pf.tube.lo <= side.lo
                && pf.tube.hi >= side.hi)
            {
                return Err(format!(
                    "transition coverage {:?} {:?} {:?}",
                    other.tube, pf.tube, qbox
                ));
            }
            let switch = pf.station(side, ymax, gate)?;
            extra = extra + pf.worst_speed(ymax)? * ii((ii(residual) / gate).mag());
            let l = other.segment(iv(0.), switch, ymax)? + pf.segment(switch, y, ymax)?;
            (l - iv(r)).range().mag()
        };
        let (_, du, _) = ijet(hc, pf.tube, y.range())?;
        let end_cost = imag2(du).sqrt() * ii(residual) / pf.slope;
        if !len.is_finite() {
            return Err("unbounded length".into());
        }
        let gap = (ii(gap) + end_cost + ii(rim_gap) + extra).hi;
        let length = (ii(len.max(perr)) + ii(rim_gap) + extra).hi;
        if !(gap < 1e-6 && length < 1e-6) {
            return Err(format!("endpoint {gap:e} {length:e}"));
        }
        Ok(Bounds {
            gap,
            length,
            section,
            jacobian: jac,
            segments: 1,
        })
    }
}
impl Proof<'_> {
    fn prepare(&mut self, y: I) -> Result<(), String> {
        let c = self.c;
        let x = self.x;
        let mut b = ii(0.);
        for j in (0..=c.pv).rev() {
            let mut r = self.f.term(c.pu).term(j);
            for k in (0..c.pu).rev() {
                r = r * x + self.f.term(k).term(j);
            }
            b = b * y + r.range();
        }
        let xr = x.range();
        let mut extension = 1e-10;
        for _ in 0..10 {
            let tube = xr + I::new(-extension, extension);
            let mut lo = ii(0.);
            for j in (0..=c.pv).rev() {
                let mut s = ii(0.);
                for k in (1..=c.pu).rev() {
                    s = s * tube + self.f.term(k).term(j).range() * ii(k as f64);
                }
                lo = lo * y + s;
            }
            if !positive(lo.lo) {
                return Err(format!("slope {lo:?}"));
            }
            let need = (b / lo).mag();
            if need <= extension {
                self.tube = tube;
                self.slope = lo;
                return Ok(());
            }
            extension = need * 1.1;
        }
        Err("tube".into())
    }
    fn sample(&self, y: E) -> Result<E, String> {
        let c = self.c;

        let mut co = [iv(0.); ORDER];
        let mut dv = [iv(0.); ORDER];
        for i in 0..=c.pu {
            let value = self.f.term(i).term(c.pv);
            if let Some(slot) = co.get_mut(i) {
                *slot = value;
            }
            for j in (0..c.pv).rev() {
                let value = dv.term(i) * y + co.term(i);
                if let Some(slot) = dv.get_mut(i) {
                    *slot = value;
                }
                let value = co.term(i) * y + self.f.term(i).term(j);
                if let Some(slot) = co.get_mut(i) {
                    *slot = value;
                }
            }
        }
        let mut x = self.x;
        for _ in 0..3 {
            let mut a = co.term(c.pu);
            let mut d = iv(0.);
            for k in (0..c.pu).rev() {
                d = d * x + a;
                a = a * x + co.term(k);
            }
            x = x - a / d;
            x.e = 0.;
        }
        let mut f = co.term(c.pu);
        for k in (0..c.pu).rev() {
            f = f * x + co.term(k);
        }
        let xr = x.range();
        if !(xr.lo >= self.tube.lo && xr.hi <= self.tube.hi) {
            return Err("probe left tube".into());
        }
        x.e = (f.range() / self.slope).mag();
        let mut fx = iv(0.);
        let mut fy = dv.term(c.pu);
        for k in (1..=c.pu).rev() {
            fx = fx * x + co.term(k).scaled(ii(k as f64));
            fy = fy * x + dv.term(k - 1);
        }
        let dx = -fy / fx;
        let (h, hu, hv) = horner(c, x, y);
        let w = h[3];
        let wt = hv[3] + dx * hu[3];
        let speed: T3 = arr(|i| (hv.term(i) + dx * hu.term(i) - (h.term(i) / w) * wt) / w);
        let length = mdot(speed, speed).sqrt();
        if !length.range().lo.is_finite() {
            return Err("sample speed".into());
        }
        Ok(length)
    }

    fn segment(&self, a: E, b: E, domain: I) -> Result<E, String> {
        let d = b - a;
        'outer: for parts in [1, 2, 4] {
            let mut sum = iv(0.);
            let mut error = ii(0.);
            let m = ii(1. / f64::from(parts));
            for j in 0..parts {
                let off = ii(f64::from(j)) * m;
                let size = ii(d.range().mag()) * m;
                let Ok((k, e)) = self.bound(domain, size, m * ii(0.1)) else {
                    continue 'outer;
                };
                error = error + e;
                for &(t, w) in knots(k).0 {
                    let z = off + m * I::new(t.next_down(), t.next_up());
                    sum = sum
                        + self
                            .sample(a + d.scaled(z))?
                            .scaled(m * I::new(w.next_down(), w.next_up()));
                }
            }
            let mut arc = sum * d;
            arc.e = (ii(arc.e) + error).hi;
            return Ok(arc);
        }
        Err("failed part".into())
    }
    fn length(&mut self) -> Result<f64, String> {
        let mut total = f64::INFINITY;
        'outer: for pieces in [1, 2, 4] {
            let m = ii(1. / pieces as f64);
            let mut nodes = [(4usize, ii(0.)); 4];
            let mut err = ii(0.);
            for (j, node) in nodes.iter_mut().take(pieces).enumerate() {
                let l = ii(j as f64) * m;
                let y = self.y.range() * l.hull(l + m);
                let size = self.y.range() * m;
                let Ok((order, e)) = self.bound(y, size, m) else {
                    continue 'outer;
                };
                *node = (order, l);
                err = err + e;
            }
            let mut arc = iv(0.);
            for (n, l) in nodes.into_iter().take(pieces) {
                for &(s, w) in knots(n).0 {
                    let z = l + I::new(s.next_down(), s.next_up()) * m;
                    arc = arc
                        + self
                            .sample(self.y.scaled(z))?
                            .scaled(I::new(w.next_down(), w.next_up()) * m);
                }
            }
            let dif = (arc * self.y - iv(self.r)).range().mag();
            total = (ii(dif) + err).hi;
            if total < 1e-6 {
                return Ok(total);
            }
        }
        Err(format!("length {:.2e} x{:.3}", total, self.x.c[0]))
    }
}
impl Proof<'_> {
    fn bound(&self, y: I, len: I, part: I) -> Result<(usize, I), String> {
        let c = self.c;
        let (x, slope) = if part.hi < 0.7 {
            self.narrower(y)
        } else {
            (self.tube, self.slope)
        };
        let mut a = [[[ii(0.); 5]; ORDER]; ORDER];
        for i in 0..=c.pu {
            for j in 0..=c.pv {
                let row = a
                    .get_mut(i)
                    .and_then(|row| row.get_mut(j))
                    .ok_or("projection degree")?;
                row[..4].copy_from_slice(&c.cert.term(i).term(j));
                row[4] = self.f.term(i).term(j).range();
            }
        }
        for m in 0..c.pu {
            for k in (m..c.pu).rev() {
                for j in 0..=c.pv {
                    for l in 0..5 {
                        let value = a.term(k).term(j).term(l) + x * a.term(k + 1).term(j).term(l);
                        if let Some(slot) = a
                            .get_mut(k)
                            .and_then(|p| p.get_mut(j))
                            .and_then(|p| p.get_mut(l))
                        {
                            *slot = value;
                        }
                    }
                }
            }
        }
        for m in 0..c.pv {
            for k in (m..c.pv).rev() {
                for i in 0..=c.pu {
                    for l in 0..5 {
                        let value = a.term(i).term(k).term(l) + y * a.term(i).term(k + 1).term(l);
                        if let Some(slot) = a
                            .get_mut(i)
                            .and_then(|p| p.get_mut(k))
                            .and_then(|p| p.get_mut(l))
                        {
                            *slot = value;
                        }
                    }
                }
            }
        }
        let mut power = [[ii(0.); 16]; ORDER];
        power[0][0] = ii(1.);
        let mut h = [[ii(0.); 4]; 16];
        let mut p = [[ii(0.); 3]; 16];
        let mut speed = [ii(0.); 15];
        let mut velocity = [[ii(0.); 3]; 15];
        let w = a[0][0][3];
        if !positive(w.lo) {
            return Err("zero weight".into());
        }
        let mut power_h = len;
        for n in 0..=15 {
            for i in 2..=c.pu.min(n) {
                for j in 1..=n + 1 - i {
                    let value = power.term(i).term(n)
                        + power.term(1).term(j) * power.term(i - 1).term(n - j);
                    if let Some(slot) = power.get_mut(i).and_then(|p| p.get_mut(n)) {
                        *slot = value;
                    }
                }
            }
            let mut r = [ii(0.); 5];
            for i in 0..=c.pu.min(n) {
                for j in 0..=c.pv.min(n - i) {
                    if i == 0 && j != n || i == 1 && j == 0 {
                        continue;
                    }
                    for l in 0..5 {
                        let value =
                            r.term(l) + power.term(i).term(n - j) * a.term(i).term(j).term(l);
                        if let Some(slot) = r.get_mut(l) {
                            *slot = value;
                        }
                    }
                }
            }
            if n > 0 {
                let value = -r[4] / slope;
                if let Some(slot) = power.get_mut(1).and_then(|p| p.get_mut(n)) {
                    *slot = value;
                }
            }
            for k in 0..4 {
                let value = r.term(k) + power.term(1).term(n) * a.term(1).term(0).term(k);
                if let Some(slot) = h.get_mut(n).and_then(|p| p.get_mut(k)) {
                    *slot = value;
                }
            }
            for k in 0..3 {
                let mut e = h.term(n).term(k);
                for j in 1..=n {
                    e = e - h.term(j)[3] * p.term(n - j).term(k);
                }
                let value = e / w;
                if let Some(slot) = p.get_mut(n).and_then(|p| p.get_mut(k)) {
                    *slot = value;
                }
            }
            if n == 0 {
                continue;
            }
            let m = n - 1;
            let value = p.term(n).map(|z| z * ii(n as f64));
            if let Some(slot) = velocity.get_mut(m) {
                *slot = value;
            }
            if m == 0 {
                speed[0] = imag2(velocity[0]).sqrt();
                if !positive(speed[0].lo) {
                    return Err("singular speed".into());
                }
            } else {
                let mut remainder = idot(velocity[0], velocity.term(m)) * ii(2.);
                for i in 1..m {
                    remainder = remainder + idot(velocity.term(i), velocity.term(m - i))
                        - speed.term(i) * speed.term(m - i);
                }
                let value = remainder / (ii(2.) * speed[0]);
                if let Some(slot) = speed.get_mut(m) {
                    *slot = value;
                }
            }

            if m >= 6 && m % 2 == 0 {
                let k = m / 2;
                let e = power_h * ii(speed.term(m).mag()) / ii(knots(k).1);
                if e.hi < (part * ii(6e-7)).lo {
                    return Ok((k, e));
                }
            }
            power_h = power_h * len;
        }
        Err("quadrature".into())
    }
}

fn icross(a: S3, b: S3) -> S3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn isub(a: S3, b: S3) -> S3 {
    arr(|i| a.term(i) - b.term(i))
}
fn hjet(c: &Cell, q: I, y: I) -> (A4, A4, A4) {
    let mut h = [ii(0.); 4];
    let mut d = h;
    let mut v = h;
    for i in (0..=c.pu).rev() {
        let mut a = c.cert.term(i).term(c.pv);
        for j in (0..c.pv).rev() {
            for k in 0..4 {
                let value = a.term(k) * y + c.cert.term(i).term(j).term(k);
                if let Some(slot) = a.get_mut(k) {
                    *slot = value;
                }
            }
        }
        for k in 0..4 {
            let value = v.term(k) * q + d.term(k) * ii(2.);
            if let Some(slot) = v.get_mut(k) {
                *slot = value;
            }
            let value = d.term(k) * q + h.term(k);
            if let Some(slot) = d.get_mut(k) {
                *slot = value;
            }
            let value = h.term(k) * q + a.term(k);
            if let Some(slot) = h.get_mut(k) {
                *slot = value;
            }
        }
    }
    (h, d, v)
}
fn ijet(c: &Cell, q: I, y: I) -> Result<(S3, S3, S3), String> {
    let (h, d, b) = hjet(c, q, y);
    let w = h[3];
    if !positive(w.lo) {
        return Err("angle weight".into());
    }
    let a = arr(|i| h.term(i) / w);
    let t = arr(|i| (d.term(i) - a.term(i) * d[3]) / w);
    let s = arr(|i| (b.term(i) - a.term(i) * b[3] - ii(2.) * t.term(i) * d[3]) / w);
    Ok((a, t, s))
}
fn one_side(c: &Cell, face: I, closest: I, range: I, y: I, n: Option<S3>) -> Result<(), String> {
    // F(s,v,q) has a definite sign on this side of the U domain.
    // Test at the nearest station and enclose its derivative to all
    // other stations instead of subtracting dependent intervals.
    let (a, t, _) = ijet(c, closest, ii(0.))?;
    let (b, g, h) = ijet(c, range, ii(0.))?;
    let (co, dco) = if let Some(nn) = n {
        (icross(nn, a), icross(nn, g))
    } else {
        (t, h)
    };
    let mut f = ii(0.);
    let mut df = ii(0.);
    for j in (0..=c.pv).rev() {
        let mut p = c.cert.term(c.pu).term(j);
        for i in (0..c.pu).rev() {
            for k in 0..4 {
                let value = p.term(k) * face + c.cert.term(i).term(j).term(k);
                if let Some(slot) = p.get_mut(k) {
                    *slot = value;
                }
            }
        }
        let xyz = arr(|k| p.term(k));
        let (z, dz) = if n.is_some() {
            (idot(xyz, co), idot(xyz, dco))
        } else {
            (
                idot(isub(xyz, a.map(|x| x * p[3])), co),
                idot(isub(xyz, b.map(|x| x * p[3])), dco) - imag2(g) * p[3],
            )
        };
        f = f * y + z;
        df = df * y + dz;
    }
    if !((face * f).lo > 0. && df.hi < 0.) {
        return Err(format!("domain side {} f {f:?} df {df:?}", face.lo));
    }
    Ok(())
}

// Continue a homogeneous tensor across a parameter seam by pulling the
// actual opposite chart into the selected chart with a Mobius map.
// The two tensors are NEVER assumed identical; the envelope contains
// both and the speed integration pays their measured derivative defect.
struct Bridge {
    hull: Cell,
    beta: [f64; 2],
}
fn mobius(a: &Cell, b: &Cell, sign: f64) -> (f64, Coef<I>) {
    let s = ii(sign);
    let (h, d, _) = hjet(a, s, ii(0.));
    let (_, e, _) = hjet(b, -s, ii(0.));
    let beta = ((d[3] - e[3]) * s / h[3] / ii(a.pu as f64)).mid();
    let k = ii(beta);
    let den = [ii(1.) - k, k * s];
    let num = [s * (k - ii(2.)), ii(1.) - k];
    let mut out = [[[ii(0.); 4]; ORDER]; ORDER];
    for i in 0..=b.pu {
        let mut coeff = [ii(0.); ORDER];
        coeff[0] = ii(1.);
        for j in 0..b.pu {
            let [c, d] = if j < i { num } else { den };
            for l in (1..=j + 1).rev() {
                let value = coeff.term(l) * c + coeff.term(l - 1) * d;
                if let Some(slot) = coeff.get_mut(l) {
                    *slot = value;
                }
            }
            coeff[0] = coeff[0] * c;
        }
        for j in 0..=b.pu {
            for l in 0..=b.pv {
                for dim in 0..4 {
                    let value = out.term(j).term(l).term(dim)
                        + b.cert.term(i).term(l).term(dim) * coeff.term(j);
                    if let Some(slot) = out
                        .get_mut(j)
                        .and_then(|p| p.get_mut(l))
                        .and_then(|p| p.get_mut(dim))
                    {
                        *slot = value;
                    }
                }
            }
        }
    }
    (beta, out)
}
fn bridges(w: &NurbsSurface<3>, span: &[Cell]) -> Vec<Option<Bridge>> {
    let h = w.weighted_points().unwrap_or_else(|| w.points());
    let last = h.nrows() - 1;
    let closed = (0..h.ncols()).all(|j| {
        h.get(0, j) == h.get(last, j) && w.weights().is_none_or(|t| t.get(0, j) == t.get(last, j))
    });
    let n = span.len();
    let mut out = Vec::new();
    for (i, c) in span.iter().enumerate() {
        if !closed || c.pu != 2 {
            out.push(None);
            continue;
        }
        let mut hull = c.clone();
        let mut beta = [0.; 2];
        let mut error = 0f64;
        for (j, id) in [(i + n - 1) % n, (i + 1) % n].into_iter().enumerate() {
            let Some(other) = span.get(id) else {
                return std::iter::repeat_with(|| None).take(span.len()).collect();
            };
            let (k, h) = mobius(c, other, if j == 0 { -1. } else { 1. });
            if let Some(b) = beta.get_mut(j) {
                *b = k;
            }
            for x in 0..=c.pu {
                for y in 0..=c.pv {
                    for l in 0..4 {
                        let Some(p) = hull
                            .cert
                            .get_mut(x)
                            .and_then(|m| m.get_mut(y))
                            .and_then(|r| r.get_mut(l))
                        else {
                            return std::iter::repeat_with(|| None).take(span.len()).collect();
                        };
                        *p = p.hull(h.term(x).term(y).term(l));
                        error = error.max((*p - c.cert.term(x).term(y).term(l)).mag());
                    }
                }
            }
        }
        out.push((error < 1e-8).then_some(Bridge { hull, beta }));
    }
    out
}
impl Plan {
    fn pullback(&self, i: usize, q: f64) -> f64 {
        let Some(Some(br)) = self.bridges.get(i) else {
            return q;
        };
        let Some(c) = self.span.get(i) else {
            return q;
        };
        if q >= c.ta && q <= c.tb {
            return q;
        }
        let right = q > c.tb;
        let j = (i + if right { 1 } else { self.span.len() - 1 }) % self.span.len();
        let Some(adj) = self.span.get(j) else {
            return q;
        };
        let h = 2. * (if right { q - c.tb } else { c.ta - q }) / (adj.tb - adj.ta);
        let h = h / (1. - br.beta.term(usize::from(right)) * h) * (c.tb - c.ta) * 0.5;
        if right { c.tb + h } else { c.ta - h }
    }
}
fn abs4(a: A4) -> I {
    ii(a.into_iter().map(I::mag).fold(0., f64::max))
}
fn partial(c: &Cell, x: I, y: I, ox: usize, oy: usize) -> A4 {
    let mut h = [ii(0.); 4];
    for i in (ox..=c.pu).rev() {
        let mut r = [ii(0.); 4];
        for j in (oy..=c.pv).rev() {
            let mut scale = 1;
            for k in 0..ox {
                scale *= i - k;
            }
            for k in 0..oy {
                scale *= j - k;
            }
            for d in 0..4 {
                let value = r.term(d) * y + c.cert.term(i).term(j).term(d) * ii(scale as f64);
                if let Some(slot) = r.get_mut(d) {
                    *slot = value;
                }
            }
        }
        for d in 0..4 {
            let value = h.term(d) * x + r.term(d);
            if let Some(slot) = h.get_mut(d) {
                *slot = value;
            }
        }
    }
    h
}
impl Bridge {
    fn defect(&self, pf: &Proof, t: T3, o: E, q: I) -> Result<f64, String> {
        let x = pf.tube.hull(q);
        // Inside the active chart there is no continuation error.
        if x.lo >= -1. && x.hi <= 1. {
            return Ok(0.);
        }
        let y = pf.y.range().hull(ii(0.));
        for (i, u) in [-x.lo, x.hi].into_iter().enumerate() {
            if u <= 1. {
                continue;
            }
            let h = I::new(0., (ii(u) - ii(1.)).hi);
            let d = ii(1.) + ii(self.beta.term(i)) * h;
            if !(d.lo > 0. && (h / d).hi < 2.) {
                return Err("transition domain".into());
            }
        }
        let c = &self.hull;
        let mut delta = c.clone();
        for i in 0..=c.pu {
            for j in 0..=c.pv {
                for d in 0..4 {
                    let value =
                        delta.cert.term(i).term(j).term(d) - pf.c.cert.term(i).term(j).term(d);
                    if let Some(slot) = delta
                        .cert
                        .get_mut(i)
                        .and_then(|p| p.get_mut(j))
                        .and_then(|p| p.get_mut(d))
                    {
                        *slot = value;
                    }
                }
            }
        }
        let h = partial(c, x, y, 0, 0);
        let w = ii(h[3].lo);
        if !positive(w.lo) {
            return Err("transition weight".into());
        }
        let (a, b) = (abs4(partial(c, x, y, 1, 0)), abs4(partial(c, x, y, 0, 1)));
        let m = pf.slope;
        let k = t
            .into_iter()
            .fold(ii(o.range().mag()), |s, v| s + ii(v.range().mag()));
        // At a crossed knot the two homogeneous charts agree for all V.
        // The Mobius denominator is 1 there. The periodic join was checked
        // on every control column. Thus Delta H and Delta H_v both vanish
        // at this knot, and each is bounded by the excursion times its
        // derivative with respect to the local U coordinate.
        let mut d = abs4(partial(&delta, x, y, 0, 0));
        let mut dv = abs4(partial(&delta, x, y, 0, 1));
        let dix = abs4(partial(&delta, x, y, 1, 0));
        // Use the tighter of the independent direct and seam bounds.
        {
            let mut bound = 0f64;
            let mut derivative = 0f64;
            for (tip, edge) in [(x.lo, -1.), (x.hi, 1.)] {
                if (edge < 0. && tip >= edge) || (edge > 0. && tip <= edge) {
                    continue;
                }
                // The derivative must cover the whole path, even if x is
                // entirely outside the chart and does not contain the knot.
                let path = ii(tip).hull(ii(edge));
                let reach = ii((ii(tip) - ii(edge)).mag());
                let value = reach * abs4(partial(&delta, path, y, 1, 0));
                let slope = reach * abs4(partial(&delta, path, y, 1, 1));
                if !(value.hi.is_finite() && slope.hi.is_finite()) {
                    return Err("unbounded transition derivative".into());
                }
                bound = bound.max(value.hi);
                derivative = derivative.max(slope.hi);
            }
            d = ii(d.hi.min(bound));
            dv = ii(dv.hi.min(derivative));
        }
        let e = k * d / m;
        let dh = d + e * a;
        let dx = dix + e * abs4(partial(c, x, y, 2, 0));
        let dy = dv + e * abs4(partial(c, x, y, 1, 1));
        let rate = k * b / m;
        let drate = k * (dy + rate * dx) / m;
        let j = b + rate * a;
        let dj = dy + rate * dx + drate * a;
        let p = ii(1.) + abs4(h) / w;
        let dp = p * dh / w;
        let v = j * p / w;
        let dv = (dj * p + j * dp + v * dh) / w;
        Ok((ii(3.).sqrt() * dv * y).hi)
    }
}

impl Plan {
    fn station_nodes(&self, id: usize, r: f64) -> Result<Vec<f64>, String> {
        let c = self.span.get(id).ok_or("no span")?;
        let mut nodes = vec![];
        if c.pu != 3 || self.circle.is_some() || self.bridges.get(id).ok_or("no bridge")?.is_some()
        {
            return Ok(nodes);
        }
        let mut ends = [0.; 2];
        for (i, u) in [c.ta, c.tb].into_iter().enumerate() {
            *ends.get_mut(i).ok_or("no end")? = self.shoot(c, u, r).ok_or("end shooting")?.q;
        }
        if !below(ends[0], ends[1]) {
            return Err("nonmonotone endpoints".into());
        }
        for target in [c.ta, c.tb] {
            if !(target > ends[0] + 1e-12 && target < ends[1] - 1e-12) {
                continue;
            }
            let (mut a, mut b) = (c.ta, c.tb);
            let (mut q, mut t) = (ends[0], ends[1]);
            let mut x = a;
            for _ in 0..18 {
                x = a + (b - a) * ((target - q) / (t - q));
                let y = self.shoot(c, x, r).ok_or("seam shooting")?.q;
                if (y - target).abs() < 2e-14 {
                    break;
                }
                if y < target {
                    a = x;
                    q = y;
                } else {
                    b = x;
                    t = y;
                }
            }
            if x > c.ta && x < c.tb {
                nodes.push(x);
            }
        }
        Ok(nodes)
    }
}
impl Proof<'_> {
    fn seam_poly(&self, side: I) -> [E; ORDER] {
        arr(|j| {
            let mut a = self.f.term(self.c.pu).term(j);
            for i in (0..self.c.pu).rev() {
                a = a.scaled(side) + self.f.term(i).term(j);
            }
            a
        })
    }
    fn cut_rate(&self, side: I, y: I) -> I {
        let f = self.seam_poly(side);
        let mut d = ii(0.);
        for j in (1..=self.c.pv).rev() {
            d = d * y + f.term(j).range() * ii(j as f64);
        }
        d
    }
    fn station(&self, side: I, y: I, rate: I) -> Result<E, String> {
        let f = self.seam_poly(side);
        let mut v = self.y.scaled(ii(0.5));
        let solve = |t: E| {
            let mut r = f.term(self.c.pv);
            let mut d = iv(0.);
            for j in (0..self.c.pv).rev() {
                d = d * t + r;
                r = r * t + f.term(j);
            }
            (r, d)
        };
        for _ in 0..5 {
            let (r, d) = solve(v);
            v = v - r / d;
            v.e = 0.;
        }
        let residue = solve(v).0.range();
        let expanded = self.cut_rate(side, y.hull(v.range()));
        if !positive((expanded * rate).lo) {
            return Err("transition witness outside".into());
        }
        let excess = (residue / expanded).mag();
        v.e = excess;
        Ok(v)
    }
    fn worst_speed(&self, y: I) -> Result<I, String> {
        let c = self.c;
        let x = self.tube;
        let h = partial(c, x, y, 0, 0);
        if !positive(h[3].lo) {
            return Err("invalid transfer denominator".into());
        }
        let hu = partial(c, x, y, 1, 0);
        let hv = partial(c, x, y, 0, 1);
        let mut fy = ii(0.);
        for j in (1..=c.pv).rev() {
            let mut z = self.f.term(c.pu).term(j).range();
            for i in (0..c.pu).rev() {
                z = z * x + self.f.term(i).term(j).range();
            }
            fy = fy * y + z * ii(j as f64);
        }
        let rate = -fy / self.slope;
        let dir = arr(|i| {
            (hv.term(i) + hu.term(i) * rate - (hv[3] + hu[3] * rate) * h.term(i) / h[3]) / h[3]
        });
        Ok(imag2(dir).sqrt())
    }
}
fn projection(c: &Cell, t: T3, o: E) -> [[E; ORDER]; ORDER] {
    let mut f = [[iv(0.); ORDER]; ORDER];
    for i in 0..=c.pu {
        for j in 0..=c.pv {
            let d = c.cert.term(i).term(j);
            let value = t[0].scaled(d[0]) + t[1].scaled(d[1]) + t[2].scaled(d[2]) - o.scaled(d[3]);
            if let Some(slot) = f.get_mut(i).and_then(|p| p.get_mut(j)) {
                *slot = value;
            }
        }
    }
    f
}
fn qlo_needs(lo: I, hi: I) -> bool {
    lo.lo <= -1. + 1e-11 || hi.hi >= 1. - 1e-11
}
impl Proof<'_> {
    fn slope_over(&self, x: I, y: I) -> I {
        let c = self.c;
        let mut d = ii(0.);
        for j in (0..=c.pv).rev() {
            let mut a = ii(0.);
            for i in (1..=c.pu).rev() {
                a = a * x + self.f.term(i).term(j).range() * ii(i as f64);
            }
            d = d * y + a;
        }
        d
    }
    fn projected_residue(&self, x: E, y: I) -> I {
        let c = self.c;
        let mut h = ii(0.);
        for j in (0..=c.pv).rev() {
            let mut p = self.f.term(c.pu).term(j);
            for i in (0..c.pu).rev() {
                p = p * x + self.f.term(i).term(j);
            }
            h = h * y + p.range();
        }
        h
    }
    fn narrower(&self, y: I) -> (I, I) {
        let mut x = self.tube;
        let mut d = self.slope;
        for _ in 0..3 {
            let mid = x.mid();
            let next = ii(mid) - self.projected_residue(iv(mid), y) / d;
            if next.lo > x.hi || next.hi < x.lo {
                break;
            }
            let a = I::new(x.lo.max(next.lo), x.hi.min(next.hi));
            if a.lo == x.lo && a.hi == x.hi {
                break;
            }
            x = a;
            d = self.slope_over(x, y);
        }
        (x, d)
    }
    fn establish(&mut self, y: I) -> Result<(), String> {
        let xr = self.x.range();
        let b = self.projected_residue(self.x, y);
        let mut zone = xr + I::new(-1e-10, 1e-10);
        for _ in 0..14 {
            let d = self.slope_over(zone, y);
            if !positive(d.lo) {
                return Err(format!("nonpositive slope {d:?}"));
            }
            let next = -b / d;
            let target = xr + next;
            if target.lo >= zone.lo && target.hi <= zone.hi {
                self.tube = zone;
                self.slope = d;
                return Ok(());
            }
            zone = zone.hull(xr + next * ii(1.05));
        }
        Err("no interval continuation".into())
    }
}

fn closure(c: &Cell, d: &Cell, a: f64, b: f64, depth: usize) -> bool {
    let y = E::variable(ii(0.5 * (a + b)), ii(0.5 * (b - a)));
    let (l, lu, lv) = horner(c, iv(1.), y);
    let (h, hu, hv) = horner(d, iv(-1.), y);
    let ll = l[3].range();
    let hh = h[3].range();
    let dir = |x: H4, w: H4| -> T3 { arr(|i| w.term(i) * x[3] - x.term(i) * w[3]) };
    let aligned = |u: T3, v: T3| {
        let dot = mdot(u, v).range();
        dot.lo > 0. && (ii(norm_hi(normal(u, v))) / dot).hi <= 1e-7
    };
    if ll.lo > 0.
        && hh.lo > 0.
        && (ii(norm_hi(dir(l, h))) / (ll * hh)).hi < 1e-6
        && aligned(dir(l, lu), dir(h, hu))
        && aligned(dir(l, lv), dir(h, hv))
        && aligned(
            normal(dir(l, lu), dir(l, lv)),
            normal(dir(h, hu), dir(h, hv)),
        )
    {
        return true;
    }
    if depth == 0 {
        return false;
    }
    let mid = (a + b) * 0.5;
    closure(c, d, a, mid, depth - 1) && closure(c, d, mid, b, depth - 1)
}

// Compute the projected Jacobian directly on the stored control points.
// For S(u,v)=A(u)+v(B(u)-A(u)) the projection is affine in v, so both rails
// use the *same* projection vector, exactly as in the power-basis proof.
fn bern_orientation(p: &Section, origin: [f64; 3], offset: usize, dir: S3) -> Option<f64> {
    let curve = |i: usize, off: usize| arr(|k| ii(origin.term(k) + p.cp.term(i).term(off + k)));
    let delta = |a: S3, b: S3| arr(|k| a.term(k) - b.term(k));
    let normals: [S3; N] = arr(|j| icross(delta(curve(j, 3), curve(j, 0)), dir));
    let mut coeff = [ii(0.); 2 * D];
    for i in 0..D {
        let d = delta(curve(i + 1, offset), curve(i, offset));
        for j in 0..=D {
            let value =
                coeff.term(i + j) + idot(d, normals.term(j)) * ii(choose(D - 1, i) * choose(D, j));
            if let Some(slot) = coeff.get_mut(i + j) {
                *slot = value;
            }
        }
    }
    for (i, c) in coeff.iter_mut().enumerate() {
        *c = *c * ii(0.5 * D as f64) / ii(choose(2 * D - 1, i));
    }
    bern_positive(coeff, 8)
}
fn choose(n: usize, i: usize) -> f64 {
    (0..i).fold(1u64, |x, j| x * ((n - j) as u64) / ((j + 1) as u64)) as f64
}
fn bern_positive(mut p: [I; 2 * D], depth: usize) -> Option<f64> {
    if p.iter()
        .any(|i| !(i.lo <= i.hi && i.lo.is_finite() && i.hi.is_finite()))
    {
        return None;
    }
    if p[0].lo <= 0. || p.last()?.lo <= 0. {
        return None;
    }
    let lower = p.iter().fold(f64::INFINITY, |s, v| s.min(v.lo));
    if lower > 0. {
        return Some(lower);
    }
    if depth == 0 {
        return None;
    }
    let (mut a, mut b) = (p, p);
    for k in 1..p.len() {
        for i in 0..p.len() - k {
            let value = (p.term(i) + p.term(i + 1)) * ii(0.5);
            if let Some(slot) = p.get_mut(i) {
                *slot = value;
            }
        }
        let value = p[0];
        if let Some(slot) = a.get_mut(k) {
            *slot = value;
        }
        let value = p.term(p.len() - k - 1);
        if let Some(slot) = b.get_mut(p.len() - k - 1) {
            *slot = value;
        }
    }
    Some(bern_positive(a, depth - 1)?.min(bern_positive(b, depth - 1)?))
}

// Magnitude of curvature, homogeneous form. Check the original curve,
// not an approximation of the chamfer: a rounded fitted rail may be
// strictly regular even on an offset known to turn backwards.
mod source {
    use super::{I, NurbsCurve, Terms, choose, ii};
    use scx_num::expansion::Expansion as X;
    use std::sync::OnceLock;
    trait Scalar: Clone {
        fn from_value(x: f64) -> Self;
        fn plus(&self, y: &Self) -> Self;
        fn minus(&self, y: &Self) -> Self;
        fn times(&self, y: &Self) -> Self;
        fn scale(&self, x: f64) -> Self {
            self.times(&Self::from_value(x))
        }
    }
    impl Scalar for X {
        fn from_value(x: f64) -> Self {
            X::of(x)
        }
        fn plus(&self, y: &Self) -> Self {
            self.add(y)
        }
        fn minus(&self, y: &Self) -> Self {
            self.sub(y)
        }
        fn times(&self, y: &Self) -> Self {
            self.mul(y)
        }
    }
    impl Scalar for I {
        fn from_value(x: f64) -> Self {
            ii(x)
        }
        fn plus(&self, y: &Self) -> Self {
            *self + *y
        }
        fn minus(&self, y: &Self) -> Self {
            *self - *y
        }
        fn times(&self, y: &Self) -> Self {
            *self * *y
        }
    }
    // Coefficients already contain C(n,i), so products are convolutions.
    fn prod<T: Scalar>(a: &[T], b: &[T]) -> Vec<T> {
        let mut out = vec![T::from_value(0.); a.len() + b.len() - 1];
        for (i, p) in a.iter().enumerate() {
            for (slot, q) in out.iter_mut().skip(i).zip(b) {
                *slot = slot.plus(&p.times(q));
            }
        }
        out
    }
    fn diff<T: Scalar>(a: &[T]) -> Vec<T> {
        a.array_windows::<2>()
            .enumerate()
            .map(|(i, x)| {
                x[1].scale((i + 1) as f64)
                    .minus(&x[0].scale((a.len() - 1 - i) as f64))
            })
            .collect()
    }
    fn det<T: Scalar>(a: &[T], b: &[T], c: &[T], d: &[T]) -> Vec<T> {
        let p = prod(a, b);
        let q = prod(c, d);
        p.iter().zip(q).map(|(x, y)| x.minus(&y)).collect()
    }
    fn norm2<T: Scalar>(a: &[Vec<T>; 3]) -> Vec<T> {
        let mut s = prod(&a[0], &a[0]);
        for x in &a[1..] {
            for (p, q) in s.iter_mut().zip(prod(x, x)) {
                *p = p.plus(&q);
            }
        }
        s
    }
    struct Pair<T> {
        speed: Vec<T>,
        turn: Vec<T>,
    }
    impl<T: Scalar> Pair<T> {
        fn make(row: &[[f64; 4]]) -> Self {
            let d = row.len() - 1;
            let xyz: [Vec<T>; 4] = std::array::from_fn(|k| {
                row.iter()
                    .enumerate()
                    .map(|(j, p)| T::from_value(p.term(k)).scale(choose(d, j)))
                    .collect()
            });
            let w = &xyz[3];
            let wd = diff(w);
            let a: [Vec<T>; 3] = [&xyz[0], &xyz[1], &xyz[2]].map(|x| det(&diff(x), w, x, &wd));
            let cross = |p: &[T], q: &[T]| det(p, &diff(q), q, &diff(p));
            let h = [
                cross(&a[1], &a[2]),
                cross(&a[2], &a[0]),
                cross(&a[0], &a[1]),
            ];

            let w2 = prod(w, w);
            let s = norm2(&a);
            Self {
                speed: prod(&prod(&s, &s), &s),
                turn: prod(&prod(&w2, &w2), &norm2(&h)),
            }
        }
    }
    // Restrict to t=x/2 and multiply all coefficients by 2^n.
    // The integer binomials are exactly representable up to degree 42.
    fn left(p: &[X]) -> Vec<X> {
        let n = p.len() - 1;
        (0..=n)
            .map(|i| {
                let mut s = X::default();
                for (j, p) in p.iter().enumerate().take(i + 1) {
                    s = s.add(&p.scale(choose(n - j, i - j)));
                }
                s.scale((1u64 << (n - i)) as f64)
            })
            .collect()
    }
    fn positive(mut q: Vec<X>, depth: usize) -> bool {
        if q.iter().all(|x| x.sign() > 0) {
            return true;
        }
        if depth == 0
            || q.first().is_none_or(|x| x.sign() <= 0)
            || q.last().is_none_or(|x| x.sign() <= 0)
        {
            return false;
        }
        if !positive(left(&q), depth - 1) {
            return false;
        }
        q.reverse();
        positive(left(&q), depth - 1)
    }
    // First two scaled Bernstein coefficients only. Truncate after
    // differentiation, so the derivative retains the original degree.
    fn end_pair(row: &[[f64; 4]]) -> Pair<X> {
        use scx_num::expansion::{add3, cross3, dot3};
        let d = row.len() - 1;
        let xyz: [Vec<X>; 4] = std::array::from_fn(|k| {
            row.iter()
                .enumerate()
                .map(|(j, p)| X::of(p.term(k)).scale(choose(d, j)))
                .collect()
        });
        let w = &xyz[3];
        let wd = diff(w);
        let a: [Vec<X>; 3] = [&xyz[0], &xyz[1], &xyz[2]].map(|x| det(&diff(x), w, x, &wd));
        let v0 = a.each_ref().map(|v| v.first().cloned().unwrap_or_default());
        let v1 = a.each_ref().map(|v| v.get(1).cloned().unwrap_or_default());
        let v2 = a
            .each_ref()
            .map(|v| v.get(2).map_or_else(X::default, |x| x.scale(2.)));
        let h0 = cross3(&v0, &v1);
        let h1 = add3(&h0, &cross3(&v0, &v2));
        let s0 = dot3(&v0, &v0);
        let s1 = dot3(&v0, &v1).scale(2.);
        let h = dot3(&h0, &h0);
        let j = dot3(&h0, &h1).scale(2.);
        let w0 = w.first().cloned().unwrap_or_default();
        let w1 = w.get(1).cloned().unwrap_or_default();
        let w2 = w0.mul(&w0);
        let w4 = w2.mul(&w2);
        let w3 = w2.mul(&w0);
        let s2 = s0.mul(&s0);
        Pair {
            speed: vec![s0.mul(&s2), s1.mul(&s2).scale(3.)],
            turn: vec![h.mul(&w4), j.mul(&w4).add(&h.mul(&w3).mul(&w1).scale(4.))],
        }
    }

    pub(super) struct Bound {
        row: Vec<[f64; 4]>,
        quick: Pair<I>,
        end: [OnceLock<Pair<X>>; 2],
        exact: OnceLock<Pair<X>>,
    }
    impl Bound {
        fn allows(&self, r: f64) -> bool {
            let rr = ii(r).square();
            if self
                .quick
                .speed
                .iter()
                .zip(&self.quick.turn)
                .all(|(&s, &h)| (s - h * rr).lo > 0.)
            {
                return true;
            }
            let q = |i: usize| {
                self.quick.speed.get(i).copied().unwrap_or_default()
                    - self.quick.turn.get(i).copied().unwrap_or_default() * rr
            };
            let n = self.quick.speed.len() - 1;
            if q(0).hi <= 0. || q(n).hi <= 0. {
                return false;
            }
            let r2 = X::of(r).mul(&X::of(r));
            // Certify the middle coefficients independently and group
            // each end as a homogeneous quadratic. A negative q1 alone
            // is not a reversal when 4 q0 q2 > q1^2.
            if n >= 6 && (2..=n - 2).all(|i| q(i).lo > 0.) {
                let mut proved = true;
                for (idx, k) in [(0, 0), (1, n)] {
                    if q(k).lo > 0. && q(k.abs_diff(1)).lo > 0. {
                        continue;
                    }
                    let Some(end) = self.end.get(idx) else {
                        return false;
                    };
                    let pair = end.get_or_init(|| {
                        let mut row = self.row.clone();
                        if idx == 1 {
                            row.reverse();
                        }
                        end_pair(&row)
                    });
                    let value = |i: usize| {
                        pair.speed
                            .get(i)
                            .cloned()
                            .unwrap_or_default()
                            .sub(&pair.turn.get(i).cloned().unwrap_or_default().mul(&r2))
                    };
                    let a = value(0);
                    if a.sign() <= 0 {
                        return false;
                    }
                    let b = value(1);
                    let c = q(k.abs_diff(2)).lo;
                    if b.sign() < 0
                        && !(c.is_finite() && a.scale(4.).scale(c).sub(&b.mul(&b)).sign() > 0)
                    {
                        proved = false;
                    }
                }
                if proved {
                    return true;
                }
            }
            let p = self.exact.get_or_init(|| Pair::make(&self.row));
            positive(
                p.speed
                    .iter()
                    .zip(&p.turn)
                    .map(|(s, h)| s.sub(&h.mul(&r2)))
                    .collect(),
                6,
            )
        }
    }
    pub(super) struct Limits(Vec<Bound>);
    impl Limits {
        pub(super) fn from_curve(s: &NurbsCurve<3>) -> Option<Self> {
            let k = s.knot_vector();
            let d = s.degree();
            if !(1..=4).contains(&d) || !k.is_clamped() {
                return None;
            }
            let p = s.weighted_points().unwrap_or_else(|| s.points());
            let knots = k.knots();
            let n = (p.len() - 1) / d;
            if n == 0 || n * d + 1 != p.len() {
                return None;
            }
            let mut spans = Vec::new();
            for i in 0..n {
                let m = i * d + d;
                let upper = knots.get(m + 1)?;
                if !(knots.get(m)? < upper && (1..=d).all(|j| knots.get(m + j) == Some(upper))) {
                    return None;
                }
                let mut row = Vec::new();
                for j in i * d..=i * d + d {
                    let w = match s.weights() {
                        Some(v) => *v.get(j)?,
                        None => 1.,
                    };
                    let [x, y, z] = *p.get(j)?;
                    if !(w > 0. && w.is_finite() && [x, y, z].iter().all(|v| v.is_finite())) {
                        return None;
                    }
                    row.push([x, y, z, w]);
                }
                spans.push(Bound {
                    quick: Pair::make(&row),
                    row,
                    end: Default::default(),
                    exact: OnceLock::new(),
                });
            }
            Some(Self(spans))
        }
        pub(super) fn allows(&self, r: f64) -> bool {
            r > 0. && r.is_finite() && self.0.iter().all(|s| s.allows(r))
        }
    }
}

// If the fit makes a nearly stationary contact turn backwards, refit just
// the two Hermite end handles. A one-sided secant estimates speed, the
// source derivative gives direction. No speed floor and no width change.
// Every output must pass the complete geometric certificate again.
impl Plan {
    fn constrained(&self, p: &Section, r: f64) -> Option<Section> {
        self.limits.as_ref()?;
        let mut m = *p;
        for (i, j, u, orientation) in [(0, 1, p.lo, 1.), (D, D - 1, p.hi, -1.)] {
            let start = arr(|k| p.cp.term(i).term(k + 3));
            let current = arr(|k| p.cp.term(j).term(k + 3));
            let third = arr(|k| p.cp.term(i.abs_diff(3)).term(k + 3));
            if norm(sub(current, start)) * 6. > norm(sub(third, start)) {
                continue;
            }
            let shot = self.shoot(self.span.get(p.id)?, u, r)?;
            let dir = mul(shot.tang, orientation);
            let step = (NODES[1] - NODES[0]) * 0.5;
            let nearby = self
                .node(p.id, u + orientation * step * (p.hi - p.lo), r)
                .ok()?;
            let next = arr(|k| nearby.term(k + 3));
            let arm = dot(sub(next, start), dir) / (step * (D as f64));
            if dot(sub(current, start), dir) >= arm {
                continue;
            }
            if !(arm > 0. && arm.is_finite()) {
                return None;
            }
            let update = add(start, mul(dir, arm));
            let row = m.cp.get_mut(j)?;
            row[3..6].copy_from_slice(&update);
            row[8] = dot(update, self.x);
            row[9] = dot(update, self.y);
            let j = i.abs_diff(2);
            let second = arr(|k| p.cp.term(j).term(k + 3));
            if dot(sub(second, start), dir) < 2. * arm {
                let follow = add(start, mul(dir, 2. * arm));
                let row = m.cp.get_mut(j)?;
                row[3..6].copy_from_slice(&follow);
                row[8] = dot(follow, self.x);
                row[9] = dot(follow, self.y);
            }
        }
        (m.cp != p.cp).then_some(m)
    }
}
// Localize a low-speed point tied to the source seam before fitting again.
// The exact certification of every piece remains mandatory.
impl Plan {
    fn source_split(&self, p: &Section, r: f64) -> Option<f64> {
        self.limits.as_ref()?;
        self.bridges.get(p.id)?.as_ref()?;
        let c = self.span.get(p.id)?;
        let mut a = p.lo;
        let mut b = p.hi;
        let mut q = self.shoot(c, a, r)?.q;
        let mut t = self.shoot(c, b, r)?.q;
        let knot = [c.ta, c.tb]
            .into_iter()
            .find(|k| q + 1e-12 < *k && *k < t - 1e-12)?;
        for _ in 0..18 {
            let x = a + (b - a) * ((knot - q) / (t - q));
            let y = self.shoot(c, x, r)?.q;
            if (y - knot).abs() < 2e-14 {
                return Some(x);
            }
            if y < knot {
                a = x;
                q = y;
            } else {
                b = x;
                t = y;
            }
        }
        None
    }
}
fn coherent(p: &Section) -> bool {
    let at = |i: usize| arr(|k| p.cp.term(i).term(3 + k));
    (1..D).all(|j| dot(sub(at(j), at(j - 1)), sub(at(j + 1), at(j))) > 0.)
}
