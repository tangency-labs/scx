// Written for solidcorex. Apache-2.0.
//! Constant-radius rolling contact between a common spline wall and
//! a plane. The local y coordinate runs into the wall from the old rim.
//! For each u there is just one scalar equation to solve. Its bracket,
//! rail gaps, angles and the complete ribbon are proved over intervals,
//! independently of the guesses used for interpolation.

use super::{
    A4, Bounds, Cell, D, E, F, H4, I, N, NODES, Plan, Rail, Rails, S3, T3, Terms, add, arr, below,
    cross, diff, dot, err, from_bernstein, horner, icross, idot, ii, imag2, isub, iv, mdot, mul,
    norm, norm_hi, normal, partial, positive, sub, vals,
};
use scx_algo::executor::{Executor, map};
use scx_num::budget::Stop;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis::U};

type Packet = (usize, f64, f64);
type Row = [[f64; 4]; 3];
type Patch = [[A4; 3]; N];
type R<T> = Result<T, String>;
#[derive(Clone, Copy)]
struct Cut {
    packet: Packet,
    arc: [Row; N],
    uv: [[f64; 2]; N],
}
fn xyz<T: Copy>([x, y, z, _]: [T; 4]) -> [T; 3] {
    [x, y, z]
}
fn homogeneous([x, y, z]: F, w: f64) -> [f64; 4] {
    [x * w, y * w, z * w, w]
}
fn scale(p: S3, s: I) -> S3 {
    p.map(|v| v * s)
}
fn unit(p: S3) -> S3 {
    scale(p, ii(1.) / imag2(p).sqrt())
}
fn e_mul(p: T3, s: E) -> T3 {
    p.map(|v| v * s)
}

impl Plan {
    pub(in super::super) fn round_packets(&self) -> R<Vec<Packet>> {
        self.signs.ok_or("solid sides required")?;
        if !self.stitched {
            return Err("open wall seam".into());
        }
        let mut out = Vec::new();
        for (i, c) in self.span.iter().enumerate() {
            let count = ((c.tb - c.ta) * 64.).ceil().max(4.) as usize;
            let mut a = c.ta;
            for k in 1..=count {
                let b = if k == count {
                    c.tb
                } else {
                    c.ta + (c.tb - c.ta) * (k as f64) / (count as f64)
                };
                for &split in &self.starts {
                    if a < split && split < b {
                        out.push((i, a, split));
                        a = split;
                    }
                }
                if !below(a, b) {
                    return Err("unresolved round span".into());
                }
                out.push((i, a, b));
                a = b;
            }
        }
        Ok(out)
    }
    fn round_node(&self, c: &Cell, t: f64, r: f64) -> R<(Row, [f64; 2])> {
        let [cap, wall] = self.signs.ok_or("unknown material side")?;
        let axis = mul(self.n, cap / norm(self.n));
        // Axes is orientation preserving. The local y axis runs
        // inward, so it reverses the normal at a high-v end.
        let sign = wall * c.dy.signum();
        // The secant iteration proposes parameters only. A complete
        // interval proof from the original rim is mandatory below.
        let read = |v| {
            let jet = c.jet::<false>(t, v);
            let d = cross(jet.du, jet.dv);
            let m = mul(d, sign / norm(d));
            let centre = add(jet.p, mul(m, r));
            (dot(centre, axis) - r, jet, m, centre)
        };
        let (mut f, jet, _, _) = read(0.);
        let mut a = 0.;
        let mut v = -f / dot(jet.dv, axis);
        for _ in 0..10 {
            let g = read(v).0;
            if g == 0. || f == g {
                break;
            }
            let next = v - g * (v - a) / (g - f);
            if next == v {
                break;
            }
            (a, f, v) = (v, g, next);
        }
        let (_, wall, m, centre) = read(v);
        let twice = 1. + dot(m, axis);
        let w = (twice * 0.5).sqrt();
        let apex = sub(centre, mul(add(m, axis), r / twice));
        let plane = sub(centre, mul(axis, r));
        let u = if t == c.ta {
            c.begin
        } else if t == c.tb {
            c.end
        } else if let Ok(i) = self.starts.binary_search_by(|s| s.total_cmp(&t)) {
            *self.seams.get(i).ok_or("missing trim")?
        } else {
            c.ox + c.dx * (2. * (t - c.ta) / (c.tb - c.ta) - 1.)
        };
        let row = [
            homogeneous(wall.p, 1.),
            homogeneous(apex, w),
            homogeneous(plane, 1.),
        ];
        if !(positive(w) && v > 0. && v < 1. && row.iter().flatten().all(|x| x.is_finite())) {
            return Err("round leaves the end span".into());
        }
        Ok((row, [u, c.oy + c.dy * v]))
    }
    fn round_cut(&self, packet: Packet, r: f64) -> R<Cut> {
        let (id, lo, hi) = packet;
        let c = self.span.get(id).ok_or("missing span")?;
        let mut rows = [[[0.; 4]; 3]; N];
        let mut uv = [[0.; 2]; N];
        for (j, (row, p)) in rows.iter_mut().zip(&mut uv).enumerate() {
            let t = if j == D {
                hi
            } else {
                lo + (hi - lo) * 0.5 * (1. + NODES.term(j))
            };
            (*row, *p) = self.round_node(c, t, r)?;
        }
        // Keep the u coordinate monotone, including the actual seam
        // positions. The proof uses the stored curve, not this recipe.
        let [u0, u1] = [uv[0][0], uv[D][0]];
        let v = self.fit.make(uv.map(|p| p[1]));
        let uv = arr(|j| {
            [
                if j == D {
                    u1
                } else {
                    u0 + (u1 - u0) * ((j as f64) / (D as f64))
                },
                v.term(j),
            ]
        });
        let coeff: [[[f64; N]; 4]; 3] =
            arr(|j| arr(|k| self.fit.make(rows.map(|p| p.term(j).term(k)))));
        Ok(Cut {
            packet,
            arc: arr(|i| arr(|j| arr(|k| coeff.term(j).term(k).term(i)))),
            uv,
        })
    }
}

// A proof from the rim to the proposed contact, not just near a
// numerical root. P is the wall, M its inward normal and A the inward
// cap normal. F=<P+rM,A>-r. Enclose F_y, |P_y|, |M_y| by evaluating
// the rational partials on an entire strip. A positive slope excludes
// every earlier contact and a focal point of this solve.
fn slope(c: &Cell, x: I, y: I, axis: S3, sign: f64, r: f64, depth: usize) -> R<[f64; 3]> {
    let h = partial(c, x, y, 0, 0);
    let u = partial(c, x, y, 1, 0);
    let v = partial(c, x, y, 0, 1);
    let uv = partial(c, x, y, 1, 1);
    let vv = partial(c, x, y, 0, 2);
    let w = h[3];
    let p = scale(xyz(h), ii(1.) / w);
    let project = |a: A4| isub(xyz(a), scale(p, a[3]));
    let pu = scale(project(u), ii(1.) / w);
    let pv = scale(project(v), ii(1.) / w);
    let second = |a, b: [I; 3], d| {
        scale(
            isub(isub(project(a), scale(b, v[3])), scale(pv, d)),
            ii(1.) / w,
        )
    };
    let puv = second(uv, pu, u[3]);
    let pvv = second(vv, pv, v[3]);
    let q = icross(pu, pv);
    let qa = icross(puv, pv);
    let qb = icross(pu, pvv);
    let dq = arr(|j| qa.term(j) + qb.term(j));
    let len = imag2(q).sqrt();
    let m = scale(q, ii(sign) / len);
    let dm = scale(isub(dq, scale(m, idot(m, dq))), ii(sign) / len);
    let f = idot(axis, pv) + I::new(0., r) * idot(axis, dm);
    if positive(w.lo) && positive(len.lo) && positive(f.lo) {
        return Ok([f.lo, imag2(pv).sqrt().hi, imag2(dm).sqrt().hi]);
    }
    if depth == 0 {
        return Err("ambiguous rolling branch".into());
    }
    let mid = y.mid();
    let a = slope(c, x, I::new(y.lo, mid), axis, sign, r, depth - 1)?;
    let b = slope(c, x, I::new(mid, y.hi), axis, sign, r, depth - 1)?;
    Ok([a[0].min(b[0]), a[1].max(b[1]), a[2].max(b[2])])
}

// The sheet inherits the cap's sides. Its natural normal, times
// the cap sense, must point into the solid at both rails. The
// sine threshold is stricter than the face join angle G1_ANGLE.
fn contact(a: T3, b: T3, n: T3, sign: f64) -> bool {
    let j = normal(a, b);
    let len = imag2(vals(j)).sqrt();
    positive(len.lo)
        && positive((mdot(j, n).range() * ii(sign)).lo)
        && (ii(norm_hi(normal(j, n))) / len).hi <= 1e-7
}

impl Plan {
    // All coordinates here are local to the original plane origin.
    fn verify_round(
        &self,
        c: &Cell,
        uv: [[f64; 2]; N],
        rows: &[[A4; 4]; N],
        r: f64,
        limit: f64,
    ) -> R<Bounds> {
        let [cap, wall] = self.signs.ok_or("unknown material side")?;
        let sign = wall * c.dy.signum();
        let axis = scale(unit(icross(self.x.map(ii), self.y.map(ii))), ii(cap));
        let n = axis.map(E::const_i);
        let x = self
            .fit
            .read(uv.map(|p| p[0]))
            .euclidean(c.range[0], c.range[1]);
        let y = self
            .fit
            .read(uv.map(|p| p[1]))
            .euclidean(ii(c.oy), ii(c.dy));
        let yr = y.range();
        if !positive(yr.lo)
            || !below(yr.hi, 1.)
            || !uv.iter().all(|p| p[0] >= c.begin && p[0] <= c.end)
            || !uv.array_windows::<2>().all(|[a, b]| a[0] < b[0])
        {
            return Err("wall trim outside span".into());
        }
        let (h, u, v) = horner(c, x, y);
        if !positive(h[3].range().lo) {
            return Err("singular wall".into());
        }
        let p = xyz(h).map(|a| a / h[3]);
        let tangent = |a: H4| diff(xyz(a), e_mul(p, a[3]));
        let q = normal(tangent(u), tangent(v));
        let m = e_mul(q, iv(sign) / mdot(q, q).sqrt());
        let centre = arr(|j| p.term(j) + m.term(j) * iv(r));
        let error = (mdot(centre, n) - iv(r)).range().mag();
        // The interval around the interpolated root stays in the
        // first wall span. The error over this interval puts opposite
        // signs on its two sides by the mean value theorem.
        let high = (ii(yr.hi) + (ii(1.) - ii(yr.hi)) * ii(0.01)).hi.min(1.);
        if !below(high, 1.) {
            return Err("unresolved end span".into());
        }
        let [len_lower, dp, dm] = slope(c, x.range(), I::new(0., high), axis, sign, r, 4)?;
        let delta = ii(error) / ii(len_lower);
        if !(delta.is_finite() && delta.hi < yr.lo && (ii(yr.hi) + delta).hi < high) {
            return Err("unproved rolling root".into());
        }
        let widen = |mut a: E, w: I| {
            a.e = (ii(a.e) + w).hi;
            a
        };
        let true_p = p.map(|a| widen(a, delta * ii(dp)));
        let true_m = m.map(|a| widen(a, delta * ii(dm)));
        let ball: T3 = arr(|j| true_p.term(j) + true_m.term(j) * iv(r));
        let end = diff(ball, e_mul(n, iv(r)));
        let w = ((iv(1.) + mdot(true_m, n)) * iv(0.5)).sqrt();
        if !positive(w.range().lo) {
            return Err("degenerate arc".into());
        }
        let apex = diff(
            e_mul(ball, w),
            e_mul(arr(|j| true_m.term(j) + n.term(j)), iv(r * 0.5) / w),
        );
        let read = |j| arr(|k| from_bernstein(&self.fit.mat, rows.map(|row| row.term(j).term(k))));
        let [a, b, d, e]: [H4; 4] = [0, 1, 2, 3].map(read);
        let (left, right) = (xyz(a), xyz(e));
        let gap = norm_hi(diff(left, p));
        if !below(gap, limit) {
            return Err(format!("wall gap {gap}"));
        }
        if !contact(
            left.map(E::derivative),
            diff(xyz(b), e_mul(left, b[3])),
            m,
            cap,
        ) || !contact(
            right.map(E::derivative),
            diff(e_mul(right, d[3]), xyz(d)),
            n,
            cap,
        ) {
            return Err("unproved tangent".into());
        }
        // The ideal arc has controls P, apex, end, weights 1,w,1.
        // Inserting the middle knot once gives the four columns
        // below. Subdivision is a convex combination. Dehomogenizing
        // costs at most 2 since the ideal denominator is >= 1/2.
        let mut hull = 0_f64;
        for actual in [a, b, d, e] {
            let min = actual[3].range().lo;
            if !positive(min) {
                return Err("nonpositive weight".into());
            }
            let radius = (ii(norm_hi(xyz(actual))) / ii(min)).hi;
            if !radius.is_finite() {
                return Err("unbounded projected hull".into());
            }
            hull = hull.max(radius);
        }
        let mut bound = 0_f64;
        for (actual, point, weight) in [
            (a, true_p, iv(1.)),
            (
                b,
                arr(|j| (true_p.term(j) + apex.term(j)) * iv(0.5)),
                (iv(1.) + w) * iv(0.5),
            ),
            (
                d,
                arr(|j| (end.term(j) + apex.term(j)) * iv(0.5)),
                (iv(1.) + w) * iv(0.5),
            ),
            (e, end, iv(1.)),
        ] {
            let diff_h = ii(norm_hi(diff(xyz(actual), point)));
            let diff_w = ii((actual[3] - weight).range().mag());
            let err = ((diff_h + ii(hull) * diff_w) * ii(2.)).hi;
            if !below(err, limit) {
                return Err(format!("round error {err}"));
            }
            bound = bound.max(err);
        }
        Ok(Bounds {
            gap,
            section: bound,
            length: 0.,
            jacobian: len_lower,
            segments: 1,
        })
    }
}

// A Bernstein patch of rational degree D x 2. A differential along
// either coordinate may be multiplied by a common positive scalar.
// U uses H_u - P W_u. Across the three homogeneous columns A,B,C,
// the numerator H_v W - H W_v is in the convex hull of B x A,
// (C x A)/2 and C x B, with X x Y = X.h Y.w - X.w Y.h.
fn projected(net: &Patch, dir: S3) -> (I, I) {
    let val = net.map(|row| row.map(|p| idot(xyz(p), dir)));
    let hull = |a: I, b: I| a.hull(b);
    let mut along = ii(0.);
    let mut weights = ii(0.);
    let mut positions = val[0][0] / net[0][0][3];
    for (i, (row, v)) in net.iter().zip(&val).enumerate() {
        for (j, (&e, p)) in v.iter().zip(row).enumerate() {
            positions = positions.hull(e / p[3]);
            if i > 0 {
                let dh = e - val.term(i - 1).term(j);
                let dw = p[3] - net.term(i - 1).term(j)[3];
                if i == 1 && j == 0 {
                    along = dh;
                    weights = dw;
                } else {
                    along = along.hull(dh);
                    weights = weights.hull(dw);
                }
            }
        }
    }
    let across = |j: usize, i: usize| {
        let spans = |x: [I; N]| x.into_iter().fold(x[0], hull);
        let a = spans(val.map(|v| v.term(i)));
        let aw = spans(net.map(|v| v.term(i)[3]));
        let d = spans(val.map(|v| v.term(j) - v.term(i)));
        let dw = spans(net.map(|v| v.term(j)[3] - v.term(i)[3]));
        d * aw - dw * a
    };
    (
        along - positions * weights,
        across(1, 0).hull(across(2, 1)).hull(across(2, 0) * ii(0.5)),
    )
}

struct Chart {
    origin: S3,
    axis: S3,
    ray: S3,
    side: S3,
    sense: f64,
}
fn average(a: A4, b: A4) -> A4 {
    arr(|j| (a.term(j) + b.term(j)) * ii(0.5))
}
impl Chart {
    // A one-to-one chart (polar angle, radius + axial depth). Prove
    // monotone angle in U and a fixed Jacobian sign. A single winding
    // on the wall then gives one point at each angle for every V, and
    // at fixed angle the second coordinate is strictly monotone in V.
    fn piece(&self, net: &Patch, depth: usize) -> bool {
        let p = net.map(|row| {
            row.map(|v| {
                let [x, y, z] = isub(xyz(v), scale(self.origin, v[3]));
                [x, y, z, v[3]]
            })
        });
        let tang = unit(icross(self.axis, xyz(p[D / 2][0])));
        let rad = icross(tang, self.axis);
        let mut a = 0_f64;
        for v in p.iter().flatten() {
            let x = idot(xyz(*v), rad);
            if !positive(x.lo) {
                return false;
            }
            a = a.max((idot(xyz(*v), tang) / x).mag());
        }
        let x = I::new(-a, a);
        let d = (ii(1.) + x.square()).sqrt() - ii(1.);
        let (ut, vt) = projected(&p, tang);
        let (ur, vr) = projected(&p, rad);
        let (ud, vd) = projected(&p, arr(|j| rad.term(j) + self.axis.term(j) * ii(4.)));
        // With x=T/R, angle has the sign of dT-x dR. In its
        // determinant with d(rho+4z), subtract x/sqrt(1+x^2)
        // times that angular row from the second. Its radial
        // part becomes sqrt(1+x^2) dR. The stored cap loop runs
        // forward about the natural plane normal, while this
        // chart uses the inward axis = sense * plane normal.
        let turn = (ut - x * ur) * ii(self.sense);
        let det = turn * (vd + d * vr) - (ud + d * ur) * (vt - x * vr) * ii(self.sense);
        if positive(turn.lo) && below(det.hi, 0.) {
            return true;
        }
        if depth == 0 {
            return false;
        }
        // A thin ribbon can be much narrower than the U extent
        // of a patch. Split the longer direction first so its
        // projected derivative cannot hide the narrow direction.
        if depth >= 3 {
            let mut work = *net;
            let mut left = *net;
            let mut right = *net;
            for k in 1..=D {
                for j in 0..=D - k {
                    let x = work.term(j);
                    let y = work.term(j + 1);
                    if let Some(row) = work.get_mut(j) {
                        *row = arr(|i| average(x.term(i), y.term(i)));
                    }
                }
                if let Some(slot) = left.get_mut(k) {
                    *slot = work[0];
                }
                if let Some(slot) = right.get_mut(D - k) {
                    *slot = work.term(D - k);
                }
            }
            return self.piece(&left, depth - 1) && self.piece(&right, depth - 1);
        }
        let halves = net.map(|[a, b, c]| {
            let (left, right) = (average(a, b), average(b, c));
            let m = average(left, right);
            [[a, left, m], [m, right, c]]
        });
        self.piece(&halves.map(|h| h[0]), depth - 1) && self.piece(&halves.map(|h| h[1]), depth - 1)
    }
    fn check(&self, rows: &[[A4; 4]; N]) -> R<usize> {
        let halves = rows.map(|[a, b, c, d]| {
            let mid = average(b, c);
            [[a, b, mid], [mid, c, d]]
        });
        if !self.piece(&halves.map(|h| h[0]), 5) || !self.piece(&halves.map(|h| h[1]), 5) {
            return Err("unproved chart".into());
        }
        let wall = rows.map(|p| isub(xyz(p[0]), scale(self.origin, p[0][3])));
        let side = |p| idot(p, self.side);
        let a = side(wall[0]);
        let b = side(wall[D]);
        if positive((a * b).lo) {
            return Ok(0);
        }
        if !below((a * b).hi, 0.) {
            return Err("uncertain winding".into());
        }
        if wall.iter().all(|&p| positive(idot(p, self.ray).lo)) {
            return Ok(1);
        }
        if wall.iter().all(|&p| below(idot(p, self.ray).hi, 0.)) {
            return Ok(0);
        }
        Err("winding ambiguous".into())
    }
}

fn arc_knots(cuts: &[Cut], count: usize) -> R<KnotVector> {
    let mut v = vec![0.; N];
    for p in cuts.iter().skip(1) {
        v.extend(std::iter::repeat_n(p.packet.1, count));
    }
    v.extend([1.; N]);
    KnotVector::new(D, v).map_err(err)
}

impl Plan {
    pub(in super::super) fn round(
        &self,
        r: f64,
        packets: &[Packet],
        limit: f64,
        executor: &dyn Executor,
        stop: &Stop,
        retry: bool,
    ) -> R<Option<Rails>> {
        let out = map(executor, packets.len(), |i| {
            stop.check().map_err(err)?;
            self.round_cut(*packets.get(i).ok_or("missing round packet")?, r)
        })
        .ok_or("incomplete dispatch")?;
        let mut cuts = out.into_iter().collect::<R<Vec<_>>>()?;
        let first = cuts.first().ok_or("missing first cut")?;
        let last = cuts.last().ok_or("missing last cut")?;
        let h0 = first.packet.2 - first.packet.1;
        let h1 = last.packet.2 - last.packet.1;
        let join: Row = arr(|j| {
            arr(|k| {
                let a = last.arc[D - 1].term(j).term(k);
                let b = first.arc[1].term(j).term(k);
                a + (b - a) * h1 / (h0 + h1)
            })
        });
        let mut v = last.uv[D][1];
        for cut in &mut cuts {
            cut.uv[0][1] = v;
            v = cut.uv[D][1];
        }
        if cuts
            .array_windows::<2>()
            .any(|[a, b]| a.packet.2 != b.packet.1 || a.uv[D] != b.uv[0])
        {
            return Err("open rim".into());
        }
        let u = arc_knots(&cuts, D - 1)?;
        let mut points = Vec::new();
        let mut weights = Vec::new();
        let mut plane = Vec::new();
        let mut wall = Vec::new();
        let mut face = Vec::new();
        let mut back = Vec::new();
        let mut add_row = |row: Row| -> R<()> {
            for (i, j) in [(0, 0), (0, 1), (1, 2), (2, 2)] {
                let [x, y, z, w] = arr(|k| (row.term(i).term(k) + row.term(j).term(k)) * 0.5);
                if !positive(w) {
                    return Err("nonpositive weight".into());
                }
                let p = add([x / w, y / w, z / w], self.o);
                if i == 0 && j == 0 {
                    wall.push(p);
                }
                if i == 2 && j == 2 {
                    plane.push(p);
                    let q = sub(p, self.o);
                    back.push([dot(self.x, q), dot(self.y, q)]);
                }
                points.push(p);
                weights.push(w);
            }
            Ok(())
        };
        add_row(join)?;
        for (i, p) in cuts.iter().enumerate() {
            for &row in &p.arc[1..D] {
                add_row(row)?;
            }
            for &q in p.uv.iter().skip(usize::from(i > 0)) {
                face.push(self.axes.inverse().map(q));
            }
        }
        add_row(join)?;
        let v = KnotVector::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).map_err(err)?;
        let rows = points.len() / 4;
        let net = NurbsSurface::new(
            u.clone(),
            v,
            Net::new(rows, 4, points).map_err(err)?,
            Some(Net::new(rows, 4, weights).map_err(err)?),
        )
        .map_err(err)?
        .with_period(U)
        .map_err(err)?;
        let w = net.weights().ok_or("missing weights")?;
        let h = net.weighted_points().ok_or("missing homogeneous net")?;
        let read = |i: usize, j: usize| -> R<A4> {
            let v = *w.get(i, j).ok_or("missing weight")?;
            let a = h.get(i, j).ok_or("missing control point")?;
            let p = net.points().get(i, j).ok_or("missing pole")?;
            let [x, y, z] = arr(|k| {
                super::local_coord(a.term(k), v, self.o.term(k))
                    .hull((ii(p.term(k)) - ii(self.o.term(k))) * ii(v))
            });
            Ok([x, y, z, ii(v)])
        };
        // The clamped seam repeats the same row. Bound the jump of
        // H' - P W' in the stored rational net before dividing by W.
        let mut jump = 0_f64;
        let mut dw = 0_f64;
        let mut reach = 0_f64;
        let mut low = 1_f64;
        for j in 0..4 {
            let a = read(0, j)?;
            if a != read(rows - 1, j)? {
                return Err("open round seam".into());
            }
            let lo = read(1, j)?;
            let hi = read(rows - 2, j)?;
            let forward = ii(cuts.first().ok_or("empty")?.packet.2);
            let backward = ii(1.) - ii(cuts.last().ok_or("empty")?.packet.1);
            let diff: A4 =
                arr(|k| (lo.term(k) - a.term(k)) / forward - (a.term(k) - hi.term(k)) / backward);
            jump = jump.max(imag2(xyz(diff)).sqrt().hi);
            dw = dw.max(diff[3].mag());
            reach = reach.max((imag2(xyz(a)).sqrt() / a[3]).hi);
            low = low.min(a[3].lo);
        }
        if !positive(low)
            || !below(
                (ii(D as f64) * (ii(jump) + ii(dw) * ii(reach)) / ii(low)).hi,
                limit,
            )
        {
            return Err("unproved seam tangent".into());
        }
        let axis = unit(icross(self.x.map(ii), self.y.map(ii)));
        let sense = self.signs.ok_or("solid sides required")?[0];
        let axis = scale(axis, ii(sense));
        let opposite = cuts.len() / 2 * (D - 1) + 1;
        let a = plane.first().ok_or("missing first rail point")?;
        let b = plane.get(opposite).ok_or("missing opposite rail point")?;
        let origin = scale(
            arr(|j| ii(a.term(j) - self.o.term(j)) + ii(b.term(j) - self.o.term(j))),
            ii(0.5),
        );
        let side = unit(icross(axis, isub(xyz(read(D / 2, 0)?), origin)));
        let chart = Chart {
            origin,
            side,
            axis,
            ray: icross(side, axis),
            sense,
        };
        let stamp = |i: usize| -> R<Option<(usize, Bounds)>> {
            stop.check().map_err(err)?;
            let cut = cuts.get(i).ok_or("missing cut")?;
            let c = self.span.get(cut.packet.0).ok_or("missing cell")?;
            let mut at = [[[ii(0.); 4]; 4]; N];
            let interval = |n: usize| -> R<I> {
                let (_, lo, hi) = cuts.get(n).ok_or("missing interval")?.packet;
                Ok(ii(hi) - ii(lo))
            };
            for (k, row) in at.iter_mut().enumerate() {
                let index = i * (D - 1) + k;
                for (j, p) in row.iter_mut().enumerate() {
                    let a = read(index, j)?;
                    if (j == 0 || j == 3) && a[3] != ii(1.) {
                        return Err("nonunit rail weight".into());
                    }
                    *p = if k == 0 && i > 0 || k == D && i + 1 < cuts.len() {
                        let (other, span) = if k == 0 {
                            (index + 1, i - 1)
                        } else {
                            (index - 1, i + 1)
                        };
                        let b = read(other, j)?;
                        let t = interval(span)? / (interval(i)? + interval(span)?);
                        arr(|j| a.term(j) + (b.term(j) - a.term(j)) * t)
                    } else {
                        a
                    };
                }
            }
            let proof = match self.verify_round(c, cut.uv, &at, r, limit) {
                Ok(proof) => proof,
                Err(_) if retry => return Ok(None),
                Err(message) => return Err(message),
            };
            let count = chart.check(&at)?;
            Ok(Some((count, proof)))
        };
        let checked = map(executor, cuts.len(), stamp).ok_or("incomplete proof")?;
        let mut crossings = 0;
        let mut bounds = Bounds {
            jacobian: f64::INFINITY,
            ..Bounds::default()
        };
        for check in checked {
            let Some((n, b)) = check? else {
                return Ok(None);
            };
            crossings += n;
            bounds.section = bounds.section.max(b.section);
            bounds.gap = bounds.gap.max(b.gap);
            bounds.jacobian = bounds.jacobian.min(b.jacobian);
            bounds.segments += 1;
        }
        if crossings != 1 {
            return Err("multiple windings".into());
        }
        for (&q, &[a, b]) in plane.iter().zip(&back) {
            let err = isub(
                isub(q.map(ii), self.o.map(ii)),
                arr(|i| ii(a) * ii(self.x.term(i)) + ii(b) * ii(self.y.term(i))),
            );
            if !below(imag2(err).sqrt().hi, limit) {
                return Err("cap contact gap".into());
            }
        }
        Ok(Some(Rails {
            net,
            wall: Rail {
                space: NurbsCurve::new(u.clone(), wall, None).map_err(err)?,
                support: NurbsCurve::new(arc_knots(&cuts, D)?, face, None).map_err(err)?,
            },
            plane: Rail {
                space: NurbsCurve::new(u.clone(), plane, None).map_err(err)?,
                support: NurbsCurve::new(u, back, None).map_err(err)?,
            },
            bounds,
            starts: self.starts.clone(),
            ordered: self.ordered.clone(),
        }))
    }
}
