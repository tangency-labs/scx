// Written for solidcorex. Apache-2.0.
//! Bounded, surface-local evaluation. Each cached item is indexed by
//! exact parameter bits and side. Positions/partials are computed in
//! precisely the order of the scalar tensor and quotient.
use scx_nurbs::Approach;
use scx_nurbs_surface::{
    NurbsSurface, ParamAxis,
    ParamAxis::{U, V},
};
// Exact small widths are compiled as before. Other degrees use the
// same tensor loop on a bounded active submatrix. Never pad a sum with
// floating-point zero, since it can change the sign of a zero result.
const CAP: usize = 16;
#[inline]
fn active<const K: usize>(s: &S, d: ParamAxis) -> usize {
    if K == CAP { s.degree(d) + 1 } else { K }
}
type H = [f64; 4];
type P = [f64; 3];
type S = NurbsSurface<3>;
type Basis<const M: usize> = (usize, [f64; M], [f64; M]);
type Column<const M: usize> = [H; M];
#[inline]
fn slot(bits: u64, len: usize) -> usize {
    // Mix the high bits too. Exactly representable grid parameters
    // often coincide in their entire low mantissa.
    let a = (bits ^ (bits >> 32)).wrapping_mul(0x9e3779b97f4a7c15);
    (a >> (64 - len.ilog2())) as usize
}
#[inline]
fn column<const M: usize, const N: usize>(
    data: &[H],
    width: usize,
    b: [f64; N],
    m: usize,
    n: usize,
) -> Option<Column<M>> {
    let mut base = [[0.; 4]; M];

    for (k, a) in base.get_mut(..m)?.iter_mut().enumerate() {
        let v = data.get(k * width..k * width + n)?;
        for (&coef, point) in b.iter().zip(v) {
            for (out, x) in a.iter_mut().zip(point) {
                *out += coef * x;
            }
        }
    }
    Some(base)
}
#[inline]
fn quotient(h: H, u: H, v: H, rational: bool) -> Option<[P; 3]> {
    let mut out = [[0.; 3]; 3];
    for i in 0..3 {
        let [p, pu, pv] = if rational {
            let p = *h.get(i)? / h[3];
            [
                p,
                ((*u.get(i)? + (-u[3]) * p) + -0.0) / h[3],
                (*v.get(i)? + (-v[3]) * p) / h[3],
            ]
        } else {
            [*h.get(i)?, *u.get(i)?, *v.get(i)?]
        };
        if !(p.is_finite() && pu.is_finite() && pv.is_finite()) {
            return None;
        }
        *out[0].get_mut(i)? = p;
        *out[1].get_mut(i)? = pu;
        *out[2].get_mut(i)? = pv;
    }
    Some(out)
}
// The padded table supports arbitrary degrees. Also the independent
// reference for exact-width reads on both sides of repeated knots.
fn ordinary<const M: usize>(
    s: &S,
    d: ParamAxis,
    u: f64,
    us: Approach,
    hint: &mut usize,
) -> Option<Basis<M>> {
    let knots = s.knot_vector(d);
    let jet = if *hint >= s.degree(d) && *hint < knots.point_count() {
        knots.basis_jet_near::<1>(u, us, *hint).ok()?
    } else {
        knots.basis_jet::<1>(u, us).ok()?
    };
    *hint = jet.span();
    let mut v = [0.; M];
    let mut g = [0.; M];
    let width = s.degree(d) + 1;
    v.get_mut(..width)?.copy_from_slice(jet.row(0)?);
    g.get_mut(..width)?.copy_from_slice(jet.row(1)?);
    Some((jet.first(), v, g))
}
type Key = (u64, Approach);
struct Axis<const M: usize> {
    entries: Vec<Option<(Key, Basis<M>)>>,
    hint: usize,
}
impl<const M: usize> Axis<M> {
    fn new(size: usize) -> Self {
        Self {
            entries: vec![None; size],
            hint: 0,
        }
    }
    fn get(&mut self, s: &S, d: ParamAxis, x: f64, side: Approach) -> Option<&Basis<M>> {
        let key = (x.to_bits(), side);
        let k = slot(key.0, self.entries.len());
        if self
            .entries
            .get(k)?
            .as_ref()
            .is_none_or(|(id, _)| *id != key)
        {
            let (u, us) = s.home(d, x, side);
            let q = if M == CAP {
                ordinary(s, d, u, us, &mut self.hint)?
            } else if M >= 4 {
                let p = M - 1;
                let knots = s.knots(d);
                let i = if self.hint >= p
                    && *knots.get(self.hint)? < u
                    && u < *knots.get(self.hint + 1)?
                {
                    self.hint
                } else {
                    s.knot_vector(d).span(u, us).ok()?
                };
                self.hint = i;
                let l = *knots.get(i)?;
                let r = *knots.get(i + 1)?;
                // C0 and C1 spans share all factors *through the penultimate*
                // column. Only the two outside contributions in the final column
                // can see the neighboring spans. Keep A2.3's arithmetic order.
                if knots
                    .get(i + 2 - p..=i)?
                    .iter()
                    .all(|x| x.to_bits() == l.to_bits())
                    && knots
                        .get(i + 1..i + p)?
                        .iter()
                        .all(|x| x.to_bits() == r.to_bits())
                {
                    let mut v = [0.; M];
                    let mut g = [0.; M];
                    v[0] = 1.;
                    let (left, right) = (u - l, r - u);
                    let den = right + left;
                    let (a, b) = (right / den, left / den);
                    for h in 1..p {
                        let mut save = 0.;
                        for x in &mut v[..h] {
                            let before = *x;
                            *x = save + before * a;
                            save = before * b;
                        }
                        *v.get_mut(h)? = save;
                    }

                    let ll = u - *knots.get(i + 1 - p)?;
                    let first = right + ll;
                    let mut save = v[0] * (ll / first);
                    let mut prev = (1. / first) * v[0];
                    g[0] = (0. + (-1. / first) * v[0]) * p as f64;
                    v[0] = 0. + v[0] * (right / first);
                    let inv = 1. / den;
                    for h in 1..p - 1 {
                        let before = *v.get(h)?;
                        *v.get_mut(h)? = save + before * a;
                        save = before * b;
                        *g.get_mut(h)? = (prev + (-inv) * before) * p as f64;
                        prev = inv * before;
                    }
                    let rr = *knots.get(i + p)? - u;
                    let last = rr + left;
                    let h = p - 1;
                    let before = *v.get(h)?;
                    *v.get_mut(h)? = save + before * (rr / last);
                    save = before * (left / last);
                    *g.get_mut(h)? = (prev + (-1. / last) * before) * p as f64;
                    prev = (1. / last) * before;
                    *v.get_mut(p)? = save;
                    *g.get_mut(p)? = prev * p as f64;
                    if !v.iter().chain(&g).all(|x| x.is_finite()) {
                        return None;
                    }
                    (i - p, v, g)
                } else {
                    s.knot_vector(d)
                        .first_rows_near::<M>(u, us, &mut self.hint)?
                }
            } else {
                s.knot_vector(d)
                    .first_rows_near::<M>(u, us, &mut self.hint)?
            };
            *self.entries.get_mut(k)? = Some((key, q));
        }
        Some(&self.entries.get(k)?.as_ref()?.1)
    }
}

// Dense control nets fit in the original bounded cache. Larger nets
// only need a rectangle of (degree_u+1)*(degree_v+1) homogeneous
// controls. Store the last exact knot rectangle independently of the
// total number of knots and do not repack the rest of the surface.
struct Packed {
    data: Vec<H>,
    local: bool,
    anchor: Option<(usize, usize)>,
}
impl Packed {
    fn new(s: &S) -> Self {
        let controls = s.weighted_points().unwrap_or_else(|| s.points()).points();
        let local = controls.len() > 4096;
        let data = if local {
            Vec::new()
        } else if let Some(weights) = s.weights() {
            controls
                .iter()
                .zip(weights.points())
                .map(|(&[x, y, z], &w)| [x, y, z, w])
                .collect()
        } else {
            controls.iter().map(|&[x, y, z]| [x, y, z, 1.]).collect()
        };
        Self {
            data,
            local,
            anchor: None,
        }
    }

    #[inline]
    fn block<const M: usize, const N: usize>(
        &mut self,
        s: &S,
        i: usize,
        j: usize,
    ) -> Option<(&[H], usize)> {
        let width = s.points().ncols();
        if !self.local {
            return Some((self.data.get(i * width + j..)?, width));
        }
        if self.anchor != Some((i, j)) {
            self.fill::<M, N>(s, i, j)?;
        }
        Some((&self.data, active::<N>(s, V)))
    }

    #[inline(never)]
    fn fill<const M: usize, const N: usize>(&mut self, s: &S, i: usize, j: usize) -> Option<()> {
        let controls = s.weighted_points().unwrap_or_else(|| s.points()).points();
        let wt = s.weights().map(scx_nurbs_surface::Net::points);
        let width = s.points().ncols();
        self.anchor = None;
        self.data.clear();
        let m = active::<M>(s, U);
        let n = active::<N>(s, V);
        self.data.reserve(m * n);
        for k in 0..m {
            let first = (i + k) * width + j;
            let row = controls.get(first..first + n)?;
            for (l, &[x, y, z]) in row.iter().enumerate() {
                self.data.push([
                    x,
                    y,
                    z,
                    match wt {
                        None => 1.,
                        Some(w) => *w.get(first + l)?,
                    },
                ]);
            }
        }
        self.anchor = Some((i, j));
        Some(())
    }
}
struct Cache<'a, const M: usize, const N: usize> {
    data: Packed,
    s: &'a S,
    u: Axis<M>,
    v: Axis<N>,
    cols: Vec<Option<((usize, Key), Column<M>)>>,
}
impl<'a, const M: usize, const N: usize> Cache<'a, M, N> {
    fn new(s: &'a S) -> Self {
        let data = Packed::new(s);
        let compact = s.points().nrows() <= 32;
        Self {
            data,
            s,
            u: Axis::new(if compact { 64 } else { 512 }),
            v: Axis::new(128),
            cols: vec![None; if compact { 64 } else { 128 }],
        }
    }
    // The tensor product at one point in exactly the same order as
    // the zeroth jet component. Do not mix in homogeneous derivatives.
    #[inline]
    fn position(&mut self, [u, v]: [f64; 2]) -> Option<P> {
        let side = Approach::Above;
        let (m, n) = (active::<M>(self.s, U), active::<N>(self.s, V));
        let &(first, ref a, _) = self.u.get(self.s, U, u, side)?;
        let key = (first, (v.to_bits(), side));
        let i = slot(key.1.0 ^ (first as u64).rotate_left(17), self.cols.len());
        let read = self.cols.get_mut(i)?;
        if read.as_ref().is_none_or(|(k, _)| *k != key) {
            let b = *self.v.get(self.s, V, v, side)?;
            let (data, width) = self.data.block::<M, N>(self.s, first, b.0)?;
            *read = Some((key, column(data, width, b.1, m, n)?));
        }
        let (_, col) = read.as_ref()?;
        let mut h = [0.; 4];
        for (&x, v) in a.iter().zip(col).take(m) {
            for (out, y) in h.iter_mut().zip(v) {
                *out += x * y;
            }
        }
        let [x, y, z, w] = h;
        let p = if self.s.weights().is_some() {
            [x / w, y / w, z / w]
        } else {
            [x, y, z]
        };
        p.iter().all(|v| v.is_finite()).then_some(p)
    }
    #[inline]
    fn eval(&mut self, [u, v]: [f64; 2], side: [Approach; 2]) -> Option<[P; 3]> {
        let (m, n) = (active::<M>(self.s, U), active::<N>(self.s, V));
        let a = self.u.get(self.s, U, u, side[0])?;

        let &(j, b, db) = self.v.get(self.s, V, v, side[1])?;
        let (data, width) = self.data.block::<M, N>(self.s, a.0, j)?;
        let (mut h, mut u, mut v) = ([0.; 4], [0.; 4], [0.; 4]);
        for k in 0..m {
            let mut base = [0.; 4];
            let mut slope = [0.; 4];
            let rows = data.get(k * width..k * width + n)?;
            for ((&x, &dx), v) in b.iter().zip(&db).zip(rows) {
                for ((val, der), component) in base.iter_mut().zip(&mut slope).zip(v) {
                    *val += x * component;
                    *der += dx * component;
                }
            }
            let x = *a.1.get(k)?;
            let dx = *a.2.get(k)?;
            for (((out, du), dv), (y, dy)) in h
                .iter_mut()
                .zip(&mut u)
                .zip(&mut v)
                .zip(base.into_iter().zip(slope))
            {
                *out += x * y;
                *du += dx * y;
                *dv += x * dy;
            }
        }
        quotient(h, u, v, self.s.weights().is_some())
    }
}
use scx_num::{
    jet::SurfaceJet,
    vector2d::Point2,
    vector3d::{UnitVec3, Vec3},
};
use scx_surface::{Surface, SurfaceJets};
type J = SurfaceJet<Vec3, 1>;
trait Eval: Send {
    fn at(&mut self, uv: [f64; 2]) -> Option<P>;
    fn values(&mut self, uv: [f64; 2], side: [Approach; 2]) -> Option<[P; 3]>;
}
impl<const M: usize, const N: usize> Eval for Cache<'_, M, N> {
    fn at(&mut self, uv: [f64; 2]) -> Option<P> {
        self.position(uv)
    }
    fn values(&mut self, uv: [f64; 2], side: [Approach; 2]) -> Option<[P; 3]> {
        self.eval(uv, side)
    }
}
pub(crate) struct Reader<'a> {
    quick: Option<Box<dyn Eval + 'a>>,
    surface: &'a Surface,
    scalar: Option<SurfaceJets<'a, 1>>,
}
impl<'a> Reader<'a> {
    pub(crate) fn new(surface: &'a Surface) -> Self {
        let quick: Option<Box<dyn Eval + 'a>> = match surface {
            Surface::Nurbs(n) => match (n.degree(U), n.degree(V)) {
                (1, 3) => Some(Box::new(Cache::<2, 4>::new(n))),
                (2, 2) => Some(Box::new(Cache::<3, 3>::new(n))),
                (3, 1) => Some(Box::new(Cache::<4, 2>::new(n))),
                (3, 2) => Some(Box::new(Cache::<4, 3>::new(n))),
                (3, 3) => Some(Box::new(Cache::<4, 4>::new(n))),
                (7, 1) => Some(Box::new(Cache::<8, 2>::new(n))),
                (7, 2) => Some(Box::new(Cache::<8, 3>::new(n))),
                (11, 2) => Some(Box::new(Cache::<12, 3>::new(n))),
                (p, q)
                    if p < CAP
                        && q < CAP
                        && p > 0
                        && q > 0
                        && std::ptr::eq(n.as_ref(), n.formula()) =>
                {
                    match q {
                        1 => Some(Box::new(Cache::<CAP, 2>::new(n))),
                        2 => Some(Box::new(Cache::<CAP, 3>::new(n))),
                        3 => Some(Box::new(Cache::<CAP, 4>::new(n))),
                        _ => Some(Box::new(Cache::<CAP, CAP>::new(n))),
                    }
                }
                _ => None,
            },
            _ => None,
        };
        Self {
            surface,
            quick,
            scalar: None,
        }
    }
    pub(crate) fn jet(&mut self, q: Point2, side: [Approach; 2]) -> J {
        if let Some(data) = self
            .quick
            .as_mut()
            .and_then(|r| r.values(q.to_array(), side))
        {
            let jet = J::from_fn(|i, j| {
                let [x, y, z] = match (i, j) {
                    (0, 0) => data[0],
                    (1, 0) => data[1],
                    _ => data[2],
                };
                Vec3::new(x, y, z)
            });
            #[cfg(test)]
            {
                let base = self.surface.jet::<1>(q, side);
                for (i, j) in [(0, 0), (1, 0), (0, 1)] {
                    let bits = |f: &J| f.get(i, j).unwrap().to_array().map(f64::to_bits);
                    assert_eq!(bits(&jet), bits(&base), "{q:?} {side:?} {i} {j}");
                }
            }
            return jet;
        }
        self.scalar
            .get_or_insert_with(|| self.surface.jets::<1>())
            .jet(q, side)
    }
    // The zeroth component and Surface::point use the same
    // tensor order and the same side. If partials overflow an
    // otherwise finite position can still be recovered by point().
    pub(crate) fn point(&mut self, q: Point2) -> scx_num::vector3d::Point3 {
        if let Some(p) = self.quick.as_mut().and_then(|r| r.at(q.to_array())) {
            #[cfg(test)]
            {
                assert_eq!(
                    p.map(f64::to_bits),
                    self.surface.point(q).to_array().map(f64::to_bits)
                );
            }
            return scx_num::vector3d::Point3::new(p[0], p[1], p[2]);
        }
        self.surface.point(q)
    }
    pub(crate) fn normal(&mut self, q: Point2, side: [Approach; 2]) -> Option<UnitVec3> {
        if self.quick.is_none() {
            return self.surface.normal(q, side);
        }
        let j = self.jet(q, side);
        j.get(1, 0)?.cross(j.get(0, 1)?).normalized()
    }
}

#[cfg(test)]
mod c1_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    fn compare<const M: usize>() {
        let p = M - 1;
        for l in [1, p - 1, p] {
            for r in [1, p - 1, p] {
                let mut knots = vec![-1.; M];
                knots.extend(std::iter::repeat_n(-0.2, l));
                knots.extend(std::iter::repeat_n(0.625, r));
                knots.extend(std::iter::repeat_n(1.37, M));
                let rows = knots.len() - M;
                let k = KnotVector::new(p, knots).unwrap();
                let t = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
                let s = S::new(
                    k,
                    t,
                    Net::new(
                        rows,
                        2,
                        (0..2 * rows)
                            .map(|j| [j as f64, (j % 2) as f64, 0.])
                            .collect(),
                    )
                    .unwrap(),
                    None,
                )
                .unwrap();
                let mut reader = Axis::<M>::new(8);
                for x in [-2., -1., -0.7, -0.2, -0., 0., 0.4, 0.625, 0.9, 1.37, 2.] {
                    for side in [Approach::Above, Approach::Below] {
                        for value in [x, f64::next_up(x), f64::next_down(x)] {
                            let (i, a, b) = *reader.get(&s, U, value, side).unwrap();
                            let (j, c, d) = ordinary::<M>(&s, U, value, side, &mut 0).unwrap();
                            assert_eq!(i, j);
                            assert_eq!(a.map(f64::to_bits), c.map(f64::to_bits));
                            assert_eq!(b.map(f64::to_bits), d.map(f64::to_bits));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn c1_axis_matches_knot_reader_at_seams_and_extensions() {
        compare::<2>();
        compare::<3>();
        compare::<4>();
        compare::<8>();
        compare::<12>();
    }
}

#[cfg(test)]
mod varied_degree {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use std::sync::Arc;

    fn axis(p: usize, n: usize) -> KnotVector {
        let mut knots = vec![0.; p + 1];
        for i in 1..n - p {
            knots.push(i as f64 / (n - p) as f64);
        }
        knots.extend(std::iter::repeat_n(1., p + 1));
        KnotVector::new(p, knots).unwrap()
    }
    fn check(p: usize, q: usize, m: usize, n: usize, rational: bool) {
        let mut xyz = Vec::new();
        let mut weights = Vec::new();
        for i in 0..m {
            for j in 0..n {
                xyz.push([
                    630000. + i as f64,
                    -220500. - j as f64,
                    ((i * 3 + j * 5) % 11) as f64,
                ]);
                weights.push(0.75 + ((i * 7 + j) % 9) as f64 / 16.);
            }
        }
        let w = rational.then(|| Net::new(m, n, weights).unwrap());
        let surface = Surface::Nurbs(Arc::new(
            S::new(axis(p, m), axis(q, n), Net::new(m, n, xyz).unwrap(), w).unwrap(),
        ));
        let mut reader = Reader::new(&surface);
        assert!(reader.quick.is_some());
        let mut test = |u, v| {
            let pt = Point2::new(u, v);
            let x = reader.point(pt);
            let y = surface.point(pt);
            assert_eq!(
                x.to_array().map(f64::to_bits),
                y.to_array().map(f64::to_bits)
            );
            for a in [Approach::Above, Approach::Below] {
                for b in [Approach::Above, Approach::Below] {
                    let actual = reader.jet(pt, [a, b]);
                    let reference = surface.jet::<1>(pt, [a, b]);
                    for (i, j) in [(0, 0), (1, 0), (0, 1)] {
                        let bits = |f: &J| f.get(i, j).unwrap().to_array().map(f64::to_bits);
                        assert_eq!(
                            bits(&actual),
                            bits(&reference),
                            "({p},{q}) {pt:?} {a:?} {b:?} [{i},{j}]"
                        );
                    }
                }
            }
        };
        for u in [
            0.,
            1.,
            0.5,
            0.5f64.next_down(),
            0.5f64.next_up(),
            0.73,
            0.11,
            1.,
        ] {
            for v in [0., 1., 0.5, 0.37] {
                test(u, v);
            }
        }
    }

    #[test]
    fn mixed_tensor_degrees_match_scalar_at_knots_and_interior() {
        for p in 1..CAP {
            for q in 1..CAP {
                for rational in [false, true] {
                    check(p, q, p + 2, q + 2, rational);
                }
            }
        }
    }
    #[test]
    fn cache_window_tracks_changes_in_both_knot_spans() {
        for (p, q) in [(2, 6), (4, 1), (5, 2), (6, 2), (8, 2), (12, 4), (14, 15)] {
            for rational in [true, false] {
                check(p, q, 73, 71, rational);
            }
        }
    }
}

/// Second derivatives on a tensor grid. Contract the V basis once
/// per (horizontal span, ordinate) in the scalar evaluation order.
type Second = SurfaceJet<Vec3, 2>;
type TensorColumn = (u64, usize, [[H; 3]; CAP]);
pub(crate) struct Tensor<'a> {
    s: &'a S,
    packed: Packed,
    prev: Option<(u64, usize, [[f64; CAP]; 3])>,
    cols: Vec<Option<TensorColumn>>,
}
impl<'a> Tensor<'a> {
    pub(crate) fn new(surface: &'a Surface, rows: usize) -> Option<Self> {
        let Surface::Nurbs(n) = surface else {
            return None;
        };
        if !std::ptr::eq(n.as_ref(), n.formula()) || n.degree(U) >= CAP || n.degree(V) >= CAP {
            return None;
        }
        Some(Self {
            s: n,
            packed: Packed::new(n),
            prev: None,
            cols: vec![None; rows],
        })
    }
    pub(crate) fn sample(&mut self, p: Point2, row: usize) -> Option<Second> {
        let (m, n) = (self.s.degree(U) + 1, self.s.degree(V) + 1);
        let x = p.x.to_bits();
        if self.prev.as_ref().is_none_or(|t| t.0 != x) {
            let (value, side) = self.s.home(U, p.x, Approach::Above);
            let b = self.s.knot_vector(U).basis_jet::<2>(value, side).ok()?;
            let mut rows = [[0.; CAP]; 3];
            for (j, a) in rows.iter_mut().enumerate() {
                a.get_mut(..m)?.copy_from_slice(b.row(j)?);
            }
            self.prev = Some((x, b.first(), rows));
        }
        let (_, i, a) = self.prev.as_ref()?;
        let i = *i;
        let y = p.y.to_bits();
        let col = self.cols.get_mut(row)?;
        if col.as_ref().is_none_or(|q| (q.0, q.1) != (y, i)) {
            let (value, side) = self.s.home(V, p.y, Approach::Above);
            let b = self.s.knot_vector(V).basis_jet::<2>(value, side).ok()?;
            let (data, stride) = self.packed.block::<CAP, CAP>(self.s, i, b.first())?;
            let mut parts = [[[0.; 4]; 3]; CAP];
            for (k, part) in parts.get_mut(..m)?.iter_mut().enumerate() {
                let v = data.get(k * stride..k * stride + n)?;
                for (j, acc) in part.iter_mut().enumerate() {
                    let basis = b.row(j)?;
                    if basis.len() != n {
                        return None;
                    }
                    for (&coef, point) in basis.iter().zip(v) {
                        for (dest, x) in acc.iter_mut().zip(point) {
                            *dest += coef * x;
                        }
                    }
                }
            }
            *col = Some((y, i, parts));
        }
        let (_, _, parts) = col.as_ref()?;
        let mut h = [[0.; 4]; 6];
        for (k, w) in parts.get(..m)?.iter().enumerate() {
            for (out, r, s) in [
                (0, 0, 0),
                (1, 0, 1),
                (2, 0, 2),
                (3, 1, 0),
                (4, 1, 1),
                (5, 2, 0),
            ] {
                let coefficient = *a.get(r)?.get(k)?;
                for (dest, value) in h.get_mut(out)?.iter_mut().zip(w.get(s)?) {
                    *dest += coefficient * value;
                }
            }
        }
        let wt = h.map(|r| r[3]);
        if self.s.weights().is_some() {
            for t in 0..3 {
                let [z, v, vv, u, uv, uu] = [
                    *h[0].get(t)?,
                    *h[1].get(t)?,
                    *h[2].get(t)?,
                    *h[3].get(t)?,
                    *h[4].get(t)?,
                    *h[5].get(t)?,
                ];
                let d = z / wt[0];
                let dv = (v + (-wt[1]) * d) / wt[0];
                let du = ((u + (-wt[3]) * d) + -0.0) / wt[0];
                *h[0].get_mut(t)? = d;
                *h[1].get_mut(t)? = dv;
                *h[2].get_mut(t)? = ((vv + (-(2. * wt[1])) * dv) + (-wt[2]) * d) / wt[0];
                *h[3].get_mut(t)? = du;
                *h[4].get_mut(t)? =
                    (((uv + (-wt[1]) * du) + (-wt[3]) * dv) + -(0. + wt[4] * d)) / wt[0];
                *h[5].get_mut(t)? =
                    ((((uu + (-(2. * wt[3])) * du) + (-2.) * 0.) + (-wt[5]) * d) + -0.) / wt[0];
            }
        }
        if !h.iter().all(|q| q[..3].iter().all(|v| v.is_finite())) {
            return None;
        }
        let jet = Second::from_fn(|r, s| {
            let v = match (r, s) {
                (0, 0) => h[0],
                (0, 1) => h[1],
                (0, 2) => h[2],
                (1, 0) => h[3],
                (1, 1) => h[4],
                _ => h[5],
            };
            Vec3::new(v[0], v[1], v[2])
        });
        #[cfg(test)]
        {
            let want = self.s.jet::<2>(p.to_array(), [Approach::Above; 2]).ok()?;
            for ((i, j), q) in jet.iter() {
                assert_eq!(
                    q.to_array().map(f64::to_bits),
                    want.get(i, j)?.map(f64::to_bits)
                );
            }
        }
        Some(jet)
    }
}
