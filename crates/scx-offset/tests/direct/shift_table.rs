// PF9896 probe, not for landing.
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};
use std::collections::{BTreeMap, BTreeSet};
type H = (Vec3, f64);

struct Rng(u64);
impl Rng {
    fn f(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn r(&mut self, a: f64, b: f64) -> f64 {
        let x = a + (b - a) * self.f();
        (x * 64.).round() / 64.
    }
    fn n(&mut self, k: usize) -> usize {
        (self.f() * k as f64) as usize
    }
}
/// Area of polygon and of the polygon in the disc of radius r about the origin.
fn areas(q: &[[f64; 2]], r: f64) -> (f64, f64) {
    let (mut a, mut b) = (0., 0.);
    for i in 0..q.len() {
        let (p, s) = (q[i], q[(i + 1) % q.len()]);
        a += 0.5 * (p[0] * s[1] - p[1] * s[0]);
        if r <= 0. {
            continue;
        }
        let d = [s[0] - p[0], s[1] - p[1]];
        let (aa, bb, cc) = (
            d[0] * d[0] + d[1] * d[1],
            p[0] * d[0] + p[1] * d[1],
            p[0] * p[0] + p[1] * p[1] - r * r,
        );
        if aa < 1e-28 {
            continue;
        }
        let disc = bb * bb - aa * cc;
        let at = |t: f64| [p[0] + d[0] * t, p[1] + d[1] * t];
        let sector = |u: [f64; 2], v: [f64; 2]| {
            0.5 * r * r * (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1])
        };
        let tri = |u: [f64; 2], v: [f64; 2]| 0.5 * (u[0] * v[1] - u[1] * v[0]);
        if disc <= 0. {
            b += sector(p, s);
            continue;
        }
        let (t0, t1) = ((-bb - disc.sqrt()) / aa, (-bb + disc.sqrt()) / aa);
        let (lo, hi) = (t0.clamp(0., 1.), t1.clamp(0., 1.));
        if hi <= lo {
            b += sector(p, s);
            continue;
        }
        if lo > 0. {
            b += sector(p, at(lo));
        }
        b += tri(at(lo), at(hi));
        if hi < 1. {
            b += sector(at(hi), s);
        }
    }
    (a, b)
}
fn poly(hs: &[H], c: Point3, z: f64) -> Vec<[f64; 2]> {
    let mut q = vec![[-200., -200.], [200., -200.], [200., 200.], [-200., 200.]];
    for (n, d) in hs {
        let f = |p: [f64; 2]| n.x * (p[0] + c.x) + n.y * (p[1] + c.y) + n.z * z - d;
        let mut out = Vec::new();
        for i in 0..q.len() {
            let (p, s) = (q[i], q[(i + 1) % q.len()]);
            let (a, b) = (f(p), f(s));
            if a <= 0. {
                out.push(p);
            }
            if (a < 0. && b > 0.) || (a > 0. && b < 0.) {
                let t = a / (a - b);
                out.push([p[0] + (s[0] - p[0]) * t, p[1] + (s[1] - p[1]) * t]);
            }
        }
        q = out;
        if q.len() < 3 {
            return Vec::new();
        }
    }
    q
}
/// (stock, stock less ball), by slices along z.
fn truth(hs: &[H], c: Point3, r: f64) -> (f64, f64) {
    let at = |v: Vec3| Point3::ORIGIN + v;
    let inside = |p: Point3, skip: &[usize]| {
        hs.iter()
            .enumerate()
            .all(|(i, (n, d))| skip.contains(&i) || (p - Point3::ORIGIN).dot(*n) <= d + 1e-9)
    };
    let o = c - Point3::ORIGIN;
    let mut z = vec![c.z - r, c.z + r];
    for i in 0..hs.len() {
        let (n, d) = hs[i];
        let h = d - o.dot(n);
        if h.abs() < r {
            let f = c.z + n.z * h;
            let w = (r * r - h * h).sqrt() * (1. - n.z * n.z).max(0.).sqrt();
            z.extend([f - w, f + w]);
        }
        for j in 0..i {
            let (m, e) = hs[j];
            let x = n.cross(m);
            let l2 = x.dot(x);
            if l2 < 1e-12 {
                continue;
            }
            let k = n.dot(m);
            let g = e - o.dot(m);
            let (a, b) = ((h - k * g) / l2, (g - k * h) / l2);
            let foot = n * a + m * b;
            let left = r * r - foot.dot(foot);
            if left > 0. {
                let u = x * (left / l2).sqrt();
                for p in [c + foot + u, c + foot - u] {
                    if inside(p, &[i, j]) {
                        z.push(p.z);
                    }
                }
            }
            for q in 0..j {
                let (w, f) = hs[q];
                let det = x.dot(w);
                if det.abs() < 1e-9 {
                    continue;
                }
                let p = at((m.cross(w) * d + w.cross(n) * e + x * f) * (1. / det));
                if inside(p, &[i, j, q]) {
                    z.push(p.z);
                }
            }
        }
    }
    let verts = |z: f64| !poly(hs, c, z).is_empty();
    z.sort_by(f64::total_cmp);
    z.dedup_by(|a, b| (*a - *b).abs() < 1e-11);
    let (mut s, mut b) = (0., 0.);
    for w in z.windows(2) {
        let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
        if !verts(m) {
            continue;
        }
        let step = 0.0625 * 1.5;
        for k in -34i32..=34 {
            let t = f64::from(k) * step;
            let u = std::f64::consts::FRAC_PI_2 * t.sinh();
            let x = u.tanh();
            let we = std::f64::consts::FRAC_PI_2 * t.cosh() / u.cosh().powi(2) * step * h;
            let y = m + h * x;
            let q = poly(hs, c, y);
            if q.is_empty() {
                continue;
            }
            let q: Vec<_> = q;
            let (a, d) = areas(&q, (r * r - (y - c.z).powi(2)).max(0.).sqrt());
            s += we * a;
            b += we * d;
        }
    }
    (s, s - b)
}
struct Stock {
    key: String,
    hs: Vec<H>,
    c: Point3,
    r: f64,
}
fn build(s: &Stock, hs: &[H], cx: &mut Cx<'_>) -> Option<Brep> {
    let lo = |i: usize| -hs[i].1;
    let mut b = scx_make::block(
        &frame(lo(0), lo(2), lo(4)),
        [
            mm(hs[0].1 + hs[1].1),
            mm(hs[2].1 + hs[3].1),
            mm(hs[4].1 + hs[5].1),
        ],
        cx,
    )
    .ok()?
    .body;
    for (n, d) in &hs[6..] {
        let x = n.any_perp_();
        let y = n.cross(x);
        let f = Frame::new(Point3::ORIGIN + *n * *d - x * 80. - y * 80., *n, x).unwrap();
        let t = scx_make::block(&f, [mm(160.), mm(160.), mm(80.)], cx)
            .ok()?
            .body;
        b = scx_boolean::boolean(&b, &t, scx_boolean::BooleanOp::Subtract, cx)
            .ok()?
            .body;
    }
    let ball = scx_make::sphere(&Frame::new(s.c, Vec3::Z, Vec3::X).unwrap(), mm(s.r), cx)
        .ok()?
        .body;
    Some(
        scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
            .ok()?
            .body
            .compact()
            .0,
    )
}
trait Perp {
    fn any_perp_(&self) -> Vec3;
}
impl Perp for Vec3 {
    fn any_perp_(&self) -> Vec3 {
        let a = if self.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
        self.cross(a).normalized().unwrap().as_vec()
    }
}
fn measure(b: &Brep, cx: &mut Cx<'_>) -> (bool, f64) {
    let c = scx_check::check(b, cx, scx_check::Scope::Full);
    let ok = c.is_ok_and(|c| c.is_clean() && c.class == scx_check::Class::Solid)
        && scx_check::contract(b, cx, scx_check::Contacts::Manifold).is_ok();
    let v = scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value);
    (ok, v)
}
/// Which half-space each plane face lies on, and the stock corners it holds.
struct Read {
    face: BTreeMap<FaceId, usize>,
    tag: BTreeMap<FaceId, BTreeSet<usize>>,
    edge: BTreeMap<EdgeId, (Vec<usize>, BTreeSet<Vec<usize>>)>,
}
fn read(b: &Brep, hs: &[H], back: &Affine, k: f64) -> Read {
    let on = |p: Point3| -> Vec<usize> {
        let p = back.apply_point_(p) - Point3::ORIGIN;
        hs.iter()
            .enumerate()
            .filter(|(_, (n, d))| (p.dot(*n) - d).abs() < 3e-6 / k.min(1.))
            .map(|x| x.0)
            .collect()
    };
    let mut face = BTreeMap::new();
    let mut tag = BTreeMap::new();
    let mut edge = BTreeMap::new();
    for f in b.faces() {
        let Surface::Plane(_) = f.surface() else {
            continue;
        };
        let mut all: Option<BTreeSet<usize>> = None;
        let mut corners = BTreeSet::new();
        for u in f.uses() {
            for p in [
                u.start().point(),
                u.edge().middle().unwrap_or(u.start().point()),
            ] {
                let s: BTreeSet<_> = on(p).into_iter().collect();
                all = Some(all.map_or(s.clone(), |a| a.intersection(&s).copied().collect()));
            }
            let s = on(u.start().point());
            if s.len() > 2 {
                corners.insert(s.iter().fold(0, |a, x| a * 16 + x + 1));
            }
        }
        let i = all.and_then(|a| a.first().copied()).unwrap_or(99);
        face.insert(f.id(), i);
        tag.insert(f.id(), corners);
    }
    for e in b.edges() {
        if !matches!(
            e.shape(),
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Line(_),
                ..
            }
        ) {
            continue;
        }
        let mut two: Vec<usize> = e
            .fins()
            .filter_map(|f| face.get(&f.face).copied())
            .collect();
        two.sort_unstable();
        edge.insert(
            e.id(),
            (
                two,
                [e.start(), e.end()]
                    .iter()
                    .map(|v| on(v.point()))
                    .filter(|s| s.len() > 2)
                    .collect(),
            ),
        );
    }
    Read { face, tag, edge }
}
trait App {
    fn apply_point_(&self, p: Point3) -> Point3;
}
impl App for Affine {
    fn apply_point_(&self, p: Point3) -> Point3 {
        self.apply(p)
    }
}
fn names(o: &Read, n: &Read, m: &Done<Moved>) -> String {
    let mut bad = [0; 5];
    let mut got = BTreeSet::new();
    for (&f, &i) in &o.face {
        for g in m.changes.faces.kept(f) {
            got.insert(g);
            match n.face.get(&g) {
                Some(&j) if j == i => {
                    let (a, b) = (&o.tag[&f], &n.tag[&g]);
                    if !a.is_empty() && !b.is_empty() && a.is_disjoint(b) {
                        bad[1] += 1;
                    }
                }
                _ => bad[0] += 1,
            }
        }
    }
    bad[2] += n.face.keys().filter(|g| !got.contains(g)).count();
    for (&f, &i) in &o.face {
        for (&g, &j) in &n.face {
            if i == j && !o.tag[&f].is_disjoint(&n.tag[&g]) && !m.changes.faces.kept(f).contains(&g)
            {
                bad[4] += 1;
            }
        }
    }
    for (&e, (p, c)) in &o.edge {
        for g in m.changes.edges.kept(e) {
            if let Some((q, d)) = n.edge.get(&g) {
                if p != q || (!c.is_empty() && !d.is_empty() && c.is_disjoint(d)) {
                    bad[3] += 1;
                }
            }
        }
    }
    let mut s = String::new();
    for (k, v) in ["XWALL", "ISLAND", "NOSRC", "EDGE", "MISS"].iter().zip(bad) {
        if v > 0 {
            s += &format!(" {k}{v}");
        }
    }
    s
}
fn stocks(seed: u64, count: usize, near: bool) -> Vec<Stock> {
    let mut g = Rng(seed);
    for _ in 0..10 {
        g.f();
    }
    let mut out = vec![
        Stock {
            key: "s0".into(),
            hs: vec![
                (-Vec3::X, 10.),
                (Vec3::X, 10.),
                (-Vec3::Y, 10.),
                (Vec3::Y, 10.),
                (-Vec3::Z, 10.),
                (Vec3::Z, 10.),
            ],
            c: Point3::new(0., 7., 6.),
            r: 5.5,
        },
        Stock {
            key: "s1".into(),
            hs: vec![
                (-Vec3::X, 11.5),
                (Vec3::X, 11.5),
                (-Vec3::Y, 11.75),
                (Vec3::Y, 11.75),
                (-Vec3::Z, 9.),
                (Vec3::Z, 9.),
            ],
            c: Point3::new(6., 5., 8.),
            r: 7.,
        },
    ];
    let _ = near;
    while out.len() < count {
        let i = out.len();
        let mut hs: Vec<H> = [-Vec3::X, Vec3::X, -Vec3::Y, Vec3::Y, -Vec3::Z, Vec3::Z]
            .iter()
            .map(|&n| (n, g.r(7., 13.)))
            .collect();
        let kind = g.n(10);
        if kind >= 6 {
            let t: f64 = [30., 45., 60., 20.][g.n(4)];
            let (a, b) = (t.to_radians().cos(), t.to_radians().sin());
            let n = match g.n(3) {
                0 => Vec3::new(a, b, 0.),
                1 => Vec3::new(0., a, b),
                _ => Vec3::new(a * 0.6, b, a * 0.8),
            };
            let far: f64 = [(n.x, 1), (n.y, 3), (n.z, 5)]
                .iter()
                .map(|&(x, k)| x * hs[k].1)
                .sum();
            hs.push((n, far * (0.7 + 0.2 * g.f())));
        }
        let r = g.r(3., 8.);
        // depths of the ball behind two or three walls
        let mut c = [0.; 3];
        let shut = g.n(3);
        for a in 0..3 {
            let k = 2 * a + g.n(2);
            let sg = hs[k].0;
            let d = if a == shut && g.n(3) > 0 {
                g.r(0.8, 1.6) * r
            } else {
                g.r(0.15, 1.02) * r
            };
            c[a] = (sg.x + sg.y + sg.z) * (hs[k].1 - d);
        }
        let c = Point3::new(c[0], c[1], c[2]);
        if hs
            .iter()
            .any(|(n, d)| d - (c - Point3::ORIGIN).dot(*n) < 0.3)
        {
            continue;
        }
        out.push(Stock {
            key: format!("s{i}"),
            hs,
            c,
            r,
        });
    }
    out
}
macro_rules! out_line { ($o:expr, $($a:tt)*) => { $o.push(format!($($a)*)) } }
fn table(
    form: &str,
    sample: bool,
    near: bool,
    count: usize,
    part: [usize; 2],
    out: &mut Vec<String>,
) {
    let dump = false;
    let only = "";
    let settings = Settings::new()
        .with_proofs(if sample {
            Proofs::Sample
        } else {
            Proofs::Prove
        })
        .with_geometry_promotion_disabled(form == "nets_off");
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::new();
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let k: f64 = match form {
        "x2" => 2.,
        "x05" => 0.5,
        "x10" => 10.,
        _ => 1.,
    };
    let place = match form {
        "x2" | "x05" | "x10" => Affine::uniform_scaling(Point3::ORIGIN, k).unwrap(),
        "far" => Affine::translation(Vec3::new(63000.3, -22050.7, 39300.1)),
        "turned" => Affine::rotation(
            Point3::new(3., -7., 11.),
            Vec3::new(-0.3, 0.5, -0.8).normalized().unwrap().as_vec(),
            1.1,
        )
        .unwrap(),
        _ => Affine::translation(Vec3::new(0., 0., 0.)),
    };
    let back = place.inverse().unwrap();
    let mut g = Rng(77);
    for _ in 0..10 {
        g.f();
    }
    for (si, s) in stocks(4242, count, near).iter().enumerate() {
        let mut asks: Vec<(String, Vec<(usize, f64)>)> = Vec::new();
        let gap = |hs: &[H], i: usize, j: usize| {
            let o = s.c - Point3::ORIGIN;
            let (n, m) = (hs[i].0, hs[j].0);
            let c = n.dot(m);
            let h = n.cross(m).length();
            let (u, v) = (hs[i].1 - o.dot(n), hs[j].1 - o.dot(m));
            if h < 1e-9 {
                return 1e9;
            }
            let w = (v - c * u) / h;
            (u * u + w * w).sqrt() - s.r
        };
        let close: Vec<usize> = (0..s.hs.len())
            .filter(|&i| s.hs[i].1 - (s.c - Point3::ORIGIN).dot(s.hs[i].0) < s.r + 2.)
            .collect();
        if close.is_empty() {
            continue;
        }
        for _ in 0..16 {
            let any = |g: &mut Rng| {
                if g.n(5) > 0 {
                    close[g.n(close.len())]
                } else {
                    g.n(s.hs.len())
                }
            };
            let d = |g: &mut Rng| {
                let x = g.r(0.1, 3.);
                if g.n(2) == 0 { x } else { -x }
            };
            let t = g.n(5);
            let mut mv: Vec<(usize, f64)> = Vec::new();
            let n = match t {
                0 => 1,
                1 => 2,
                _ => 2 + g.n(3),
            };
            let same = d(&mut g);
            while mv.len() < n.min(s.hs.len()) {
                let i = any(&mut g);
                if mv.iter().all(|m| m.0 != i) {
                    mv.push((i, if t < 3 { same } else { d(&mut g) }));
                } else if g.n(4) == 0 {
                    break;
                }
            }
            asks.push((if t < 3 { "off".into() } else { "mix".into() }, mv));
        }
        if near {
            asks.clear();
            for &i in &close {
                for &j in &close {
                    if i == j || gap(&s.hs, i, j) > 5e8 {
                        continue;
                    }
                    for (both, tag) in [(false, "one"), (true, "two")] {
                        let shifted = |x: f64| {
                            let mut h = s.hs.clone();
                            h[i].1 += x;
                            if both {
                                h[j].1 += x;
                            }
                            gap(&h, i, j)
                        };
                        if both && j < i {
                            continue;
                        }
                        // the root on either side
                        for (mut a, mut b) in [(0., 4.), (-4., 0.)] {
                            if (shifted(a) < 0.) == (shifted(b) < 0.) {
                                continue;
                            }
                            let up = shifted(b) > 0.;
                            for _ in 0..80 {
                                let m = 0.5 * (a + b);
                                if (shifted(m) > 0.) == up {
                                    b = m
                                } else {
                                    a = m
                                }
                            }
                            for e in [
                                0., 1e-8, -1e-8, 5e-7, -5e-7, 1.2e-6, -1.2e-6, 1e-5, -1e-5, 1e-4,
                                -1e-4, 1e-3, -1e-3, 1e-2, -1e-2,
                            ] {
                                let x = a + e;
                                asks.push((
                                    format!("{tag}{e:+.0e}"),
                                    if both {
                                        vec![(i, x), (j, x)]
                                    } else {
                                        vec![(i, x)]
                                    },
                                ));
                            }
                        }
                    }
                }
            }
        }
        if si % part[1] != part[0] || !(only.is_empty() || only == s.key) {
            continue;
        }
        let Some(b0) = build(s, &s.hs, cx) else {
            out_line!(out, "NOSTOCK {}", s.key);
            continue;
        };
        let mut draft = b0.edit();
        draft.transform(&place, &doc).unwrap();
        let mut b = draft.finish(&doc).unwrap().0;
        if form.starts_with("nets") {
            let mut draft = b.edit();
            let mut beside = BTreeSet::new();
            for f in b.faces() {
                if let Surface::Sphere(_) = f.surface() {
                    let Some(uv) = f.uv_box() else { continue };
                    let net = f.surface().to_nurbs(&uv).unwrap_or_else(|_| {
                        // The patch lies across the seam: a whole turn from its start.
                        let u = uv.x_min();
                        let turn = scx_num::extent2d::Extent2d::from_corners(
                            scx_num::vector2d::Point2::new(u, 0.),
                            scx_num::vector2d::Point2::new(u + 1., 1.),
                        );
                        f.surface().to_nurbs(&turn.unwrap()).unwrap()
                    });
                    draft.face_mut(f.id()).unwrap().surface =
                        Surface::Nurbs(std::sync::Arc::new(net).with_smooth_periods());
                    beside.insert(f.id());
                }
            }
            for id in beside {
                draft
                    .write_pcurves_fitting(
                        id,
                        &doc,
                        Proofs::Prove,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
            }
            b = draft.finish(&doc).unwrap().0;
        }
        let was = truth(&s.hs, s.c, s.r).1;
        let r0 = read(&b, &s.hs, &back, k);
        let m0 = measure(&b, cx);
        out_line!(
            out,
            "STOCK {} {} faces {} diff {:+.1e} clean {}",
            s.key,
            if s.hs.len() > 6 { "slant" } else { "box" },
            b.faces().len(),
            m0.1 / k.powi(3) - was,
            m0.0
        );
        if dump {
            out_line!(out, "BODY {} {:?} {} | {:?}", s.key, s.c, s.r, s.hs);
        }
        for (qi, (tag, mv)) in asks.iter().enumerate() {
            let mut hs = s.hs.clone();
            for &(i, d) in mv {
                hs[i].1 += d;
            }
            let mut ids: Vec<(FaceId, usize, f64)> = Vec::new();
            for &(i, d) in mv {
                ids.extend(
                    r0.face
                        .iter()
                        .filter(|(_, j)| **j == i)
                        .map(|(f, _)| (*f, i, d)),
                );
            }
            let parted = ids.len() > mv.len();
            let missing = mv.iter().any(|m| ids.iter().all(|x| x.1 != m.0));
            if missing {
                continue;
            }
            if dump && s.hs.len() == 6 && form == "plain" {
                let h: Vec<f64> =
                    s.hs.iter()
                        .enumerate()
                        .map(|(i, x)| if i % 2 == 0 { -x.1 } else { x.1 })
                        .collect();
                out_line!(
                    out,
                    "P {}.{qi} {tag} {} {} {} {} {} {} {} {} {} {} {}{}",
                    s.key,
                    h[0],
                    h[1],
                    h[2],
                    h[3],
                    h[4],
                    h[5],
                    s.c.x,
                    s.c.y,
                    s.c.z,
                    s.r,
                    truth(&hs, s.c, s.r).1,
                    mv.iter()
                        .map(|m| format!(" {} {}", m.0, m.1))
                        .collect::<String>()
                );
            }
            // what the move does
            let ev: String = {
                let o = s.c - Point3::ORIGIN;
                let mut e = String::new();
                for i in 0..hs.len() {
                    for j in 0..i {
                        let (a, z) = (gap(&s.hs, i, j), gap(&hs, i, j));
                        let near = |h: &[H], i: usize| h[i].1 - o.dot(h[i].0) < s.r;
                        if (a < 0.) != (z < 0.)
                            && ((near(&s.hs, i) && near(&s.hs, j))
                                || (near(&hs, i) && near(&hs, j)))
                        {
                            e += if a < 0. { "P" } else { "J" };
                        }
                    }
                }
                for i in 0..hs.len() {
                    let (a, z) = (
                        s.hs[i].1 - o.dot(s.hs[i].0) < s.r,
                        hs[i].1 - o.dot(hs[i].0) < s.r,
                    );
                    if a != z {
                        e += if a { "c" } else { "o" };
                    }
                }
                if e.is_empty() { "-".into() } else { e }
            };
            for way in 0..3 {
                let mut q = ids.clone();
                if way == 1 {
                    if q.len() < 2 {
                        continue;
                    }
                    q.reverse();
                }
                let one = way == 2;
                if one {
                    if !parted {
                        continue;
                    }
                    let i = q
                        .iter()
                        .map(|x| x.1)
                        .find(|&i| q.iter().filter(|y| y.1 == i).count() > 1)
                        .unwrap();
                    let p = q.iter().position(|x| x.1 == i).unwrap();
                    q.remove(p);
                }
                let f: Vec<FaceId> = q.iter().map(|x| x.0).collect();
                let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    if tag == "off" || tag.starts_with("one") || tag.starts_with("two") {
                        direct::move_faces(&b, &f, Motion::Offset(mm(k * q[0].2)), cx)
                    } else {
                        let with: Vec<(FaceId, Surface)> = q
                            .iter()
                            .map(|&(f, i, d)| {
                                let n = place.vector_(s.hs[i].0);
                                (
                                    f,
                                    b.face(f)
                                        .unwrap()
                                        .surface()
                                        .transformed(&Affine::translation(n * d))
                                        .unwrap()
                                        .0,
                                )
                            })
                            .collect();
                        direct::replace_faces(&b, &with, cx)
                    }
                }));
                let (want_s, want) = truth(&hs, s.c, s.r);
                let (kind, note) = match res {
                    Err(_) => ("PANIC", String::new()),
                    Ok(Err(e)) => ("refused", format!("{e:?}").chars().take(110).collect()),
                    Ok(Ok(m)) => {
                        let (ok, v) = measure(&m.body, cx);
                        let v = v / k.powi(3);
                        let right = (v - want).abs() < 2e-6 * want_s.max(1.) * 1e-3 + 1e-7;
                        let note = if ok && right && !one {
                            let mut note = names(&r0, &read(&m.body, &hs, &back, k), &m);
                            if let Some(fresh) = build(s, &hs, cx) {
                                if fresh.faces().len() != m.body.faces().len() {
                                    note += &format!(
                                        " FACES{}/{}",
                                        m.body.faces().len(),
                                        fresh.faces().len()
                                    );
                                }
                                let miss = fresh
                                    .vertices()
                                    .filter(|p| {
                                        !m.body.vertices().any(|q| {
                                            back.apply(q.point()).distance(p.point()) < 3e-6
                                        })
                                    })
                                    .count();
                                let extra = m
                                    .body
                                    .vertices()
                                    .filter(|p| {
                                        !fresh.vertices().any(|q| {
                                            back.apply(p.point()).distance(q.point()) < 3e-6
                                        })
                                    })
                                    .count();
                                if miss + extra > 0 {
                                    note += &format!(" VERT{miss}/{extra}");
                                }
                            }
                            let warn = m.report.warnings.len();
                            if warn > 0 {
                                note += &format!(" warn{warn}");
                            }
                            use std::hash::{Hash, Hasher};
                            let mut h = std::hash::DefaultHasher::new();
                            format!("{:?}", m.changes).hash(&mut h);
                            let mut ids: Vec<_> = m
                                .body
                                .vertices()
                                .map(|v| format!("{:?}{:?}", v.id(), v.point()))
                                .collect();
                            ids.sort();
                            ids.hash(&mut h);
                            note + &format!(" #{:x}", h.finish() & 0xffff_ffff)
                        } else {
                            format!(
                                "v {v:.6} want {want:.6} d {:+.2e} {}",
                                v - want,
                                m.report.warnings.len()
                            )
                        };
                        (
                            match (ok, right) {
                                (true, true) => "right",
                                (true, false) => "WRONG",
                                (false, true) => "UNCLEAN",
                                _ => "WRONGUNCLEAN",
                            },
                            note,
                        )
                    }
                };
                out_line!(
                    out,
                    "R {}.{qi}.{way} {tag} {ev} {}{} n{} | {kind} | {note} | {mv:?}",
                    s.key,
                    if s.hs.len() > 6 { "slant" } else { "box" },
                    if one {
                        " ISLE"
                    } else if parted {
                        " parted"
                    } else {
                        ""
                    },
                    q.len()
                );
            }
        }
    }
}
trait V {
    fn vector_(&self, v: Vec3) -> Vec3;
}
impl V for Affine {
    fn vector_(&self, v: Vec3) -> Vec3 {
        self.apply_vec(v)
    }
}

type Row = (String, String);
fn rows(form: &'static str, sample: bool, near: bool, count: usize) -> BTreeMap<String, Row> {
    let n = std::thread::available_parallelism().map_or(8, |n| n.get());
    let parts: Vec<_> = (0..n)
        .map(|i| {
            std::thread::spawn(move || {
                let mut o = Vec::new();
                table(form, sample, near, count, [i, n], &mut o);
                o
            })
        })
        .collect();
    let mut all = BTreeMap::new();
    for p in parts {
        for l in p.join().unwrap() {
            if let Some(r) = l.strip_prefix("R ") {
                let c: Vec<&str> = r.splitn(4, " | ").collect();
                all.insert(
                    c[0].split(' ').next().unwrap().to_owned(),
                    (format!("{} {}", c[0], c[1]), format!("{} | {}", c[2], c[3])),
                );
            } else if l.starts_with("NOSTOCK") || l.contains("clean false") {
                println!("{l}");
            }
        }
    }
    all
}
#[test]
fn shift_table() {
    use std::sync::atomic::Ordering::SeqCst;

    let count = |f: &str| if f == "all" { 300 } else { 100 };
    for (name, form, sample, near, n) in [
        ("nets", "nets", false, false, 100),
        ("nets sample", "nets", true, false, 100),
        ("nets, promotion off", "nets_off", false, false, 100),
        ("nets, promotion off, sample", "nets_off", true, false, 100),
        ("turned sample", "turned", true, false, 100),
    ] {
        let t = std::time::Instant::now();
        direct::PROBE_OFF.store(true, SeqCst);
        let a = rows(form, sample, near, n);
        direct::PROBE_OFF.store(false, SeqCst);
        let b = rows(form, sample, near, n);
        assert_eq!(a.len(), b.len());
        let mut c: BTreeMap<(bool, String, String, &str), usize> = BTreeMap::new();
        let kind = |r: &Row| r.0.rsplit(' ').next().unwrap().to_owned();
        let mut order = [BTreeMap::new(), BTreeMap::new()];
        for (k, x) in &a {
            let y = &b[k];
            let isle = x.0.contains("ISLE");
            let (p, q) = (kind(x), kind(y));
            *c.entry((
                isle,
                p.clone(),
                q.clone(),
                if x.1 == y.1 { "same" } else { "differs" },
            ))
            .or_default() += 1;
            if (p == "right" && q != "right") || (q != "right" && q != "refused" && x.1 != y.1) {
                println!("BAD {name}: {} | {} || {}", y.0, x.1, y.1);
            }
            if let Some(z) = k.strip_suffix(".1") {
                for (i, m) in [&a, &b].into_iter().enumerate() {
                    let (u, v) = (&m[&format!("{z}.0")], &m[k]);
                    if kind(u) != kind(v) || (kind(u) == "right" && u.1 != v.1) {
                        let same =
                            a[k].1 == b[k].1 && a[&format!("{z}.0")].1 == b[&format!("{z}.0")].1;
                        *order[i]
                            .entry((kind(u), kind(v), if same { "as before" } else { "route" }))
                            .or_insert(0) += 1;
                        if i == 1 && !same {
                            println!("ORDER {name}: {} | {} || {}", v.0, u.1, v.1);
                        }
                    }
                }
            }
        }
        println!("TABLE {name}: {} rows, {:?}", a.len(), t.elapsed());
        for (k, v) in &c {
            println!("   {k:?} {v}");
        }
        println!(
            "   order before {:?}\n   order after {:?}",
            order[0], order[1]
        );
    }
}
