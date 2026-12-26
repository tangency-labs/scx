#![allow(warnings, clippy::all, clippy::pedantic)]
//! probe: sections with slants, one to three faces moved by one distance.
use scx_blend::{BlendAsk, Chamfer, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::{budget::{Budget, Stop}, frame::Frame, math::Affine, units::Length, vector3d::{Point3 as P, Vec3 as V}, vector2d::Point2};
use scx_offset::direct;
use scx_planar::{Region, Segment};
use scx_surface::{Surface, blend::Section};
fn mm(x: f64) -> Length { Length::from_mm(x) }
type R<T> = Result<T, String>;
fn short(e: impl std::fmt::Debug) -> String { let s = format!("{e:?}"); s.chars().take(130).collect() }
struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / (1u64 << 53) as f64 }
    fn n(&mut self, k: usize) -> usize { ((self.u() * k as f64) as usize).min(k - 1) }
    fn r(&mut self, a: f64, b: f64) -> f64 { a + (b - a) * self.u() }
}
fn fnew(o: P, z: V, x: V) -> Frame { Frame::new(o, z, x).unwrap() }
fn block(a: [f64; 3], b: [f64; 3], cx: &mut Cx<'_>) -> R<Brep> {
    scx_make::block(&fnew(P::new(a[0], a[1], a[2]), V::Z, V::X), [0, 1, 2].map(|i| mm(b[i] - a[i])), cx).map(|m| m.body).map_err(short)
}
fn op(a: &Brep, b: &Brep, o: BooleanOp, cx: &mut Cx<'_>) -> R<Brep> { boolean(a, b, o, cx).map(|d| d.body).map_err(short) }
fn vol(b: &Brep) -> f64 { let (mut s, mut n) = (Scratch::new(), Budget::unlimited()); volume(b, RelAccuracy::new(1e-12).unwrap(), &mut s, &mut n, &Stop::new()).map_or(f64::NAN, |v| v.value) }
fn clean(b: &Brep, cx: &mut Cx<'_>) -> bool {
    scx_check::check(b, cx, scx_check::Scope::Full).map_or(false, |c| c.is_clean() && c.class == scx_check::Class::Solid) && scx_check::contract(b, cx, scx_check::Contacts::Manifold).is_ok()
}
fn place(b: &Brep, i: usize, doc: &Document) -> (Brep, Affine, f64) {
    let rot = Affine::rotation(P::new(0.3, -2., 5.), V::new(1., 2., 3.), 0.7).unwrap();
    let sc = |f: f64| Affine::uniform_scaling(P::ORIGIN, f).unwrap();
    let (a, s) = match i { 0 => return (b.clone(), Affine::translation(V::ZERO), 1.), 1 => (rot, 1.), 2 => (Affine::translation(V::new(1e3, -7e2, 4e2)) * rot, 1.),
        3 => (Affine::translation(V::new(1e5, -7e4, 4e4)), 1.), 4 => (Affine::translation(V::new(1e5, -7e4, 4e4)) * rot, 1.), 5 => (sc(0.1) * rot, 0.1), _ => (sc(50.) * rot, 50.) };
    let mut e = b.edit(); e.transform(&a, doc).unwrap(); (e.finish(doc).unwrap().0, a, s)
}
/// the face on the plane through p with outward normal n, holding p
fn at(b: &Brep, p: P, n: V) -> Option<FaceId> {
    let mut best: Option<(f64, FaceId)> = None;
    for f in b.faces() {
        let Surface::Plane(q) = f.surface() else { continue };
        let z = q.frame().z().as_vec();
        if z.cross(n).length() > 1e-6 || (p - q.frame().origin()).dot(n).abs() > 1e-6 { continue; }
        let mut c = V::ZERO; let mut k = 0.; for u in f.uses() { c += u.start().point().to_vec(); k += 1.; }
        let d = (c * (1. / k) - p.to_vec()).length();
        if best.is_none_or(|x| d < x.0) { best = Some((d, f.id())); }
    }
    best.map(|x| x.1)
}
// ---------- prisms
type Pt = [f64; 2];
fn prism(p: &[Pt], h: f64, doc: &Document, cx: &mut Cx<'_>) -> R<Brep> {
    let n = p.len();
    let s = (0..n).map(|i| Segment::line(Point2::new(p[i][0], p[i][1]), Point2::new(p[(i + 1) % n][0], p[(i + 1) % n][1]))).collect();
    let r = Region::new(s, vec![], doc.resolution()).map_err(short)?;
    scx_make::extrude(&r, &fnew(P::ORIGIN, V::Z, V::X), scx_make::Span::new(mm(0.), mm(h)), cx).map(|m| m.body).map_err(short)
}
fn area(p: &[Pt]) -> f64 { let n = p.len(); (0..n).map(|i| { let (a, b) = (p[i], p[(i + 1) % n]); a[0] * b[1] - a[1] * b[0] }).sum::<f64>() / 2. }
fn simple(p: &[Pt]) -> bool {
    let n = p.len(); let o = |a: Pt, b: Pt, c: Pt| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    for i in 0..n { for j in i + 2..n { if i == 0 && j == n - 1 { continue; }
        let (a, b, c, d) = (p[i], p[(i + 1) % n], p[j], p[(j + 1) % n]);
        let e = 1e-9; let (g, h, i2, j2) = (o(a, b, c), o(a, b, d), o(c, d, a), o(c, d, b)); let cross = |x: f64, y: f64| (x > e && y < -e) || (x < -e && y > e); if cross(g, h) && cross(i2, j2) { return false; } let on = |p: Pt, a: Pt, b: Pt, o: f64| { let l = (b[0] - a[0]).hypot(b[1] - a[1]); let t = ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / (l * l); o.abs() < 1e-7 * l && t > -1e-9 && t < 1. + 1e-9 }; if on(c, a, b, g) || on(d, a, b, h) || on(a, c, d, i2) || on(b, c, d, j2) { return false; } } }
    area(p) > 0.
}
/// the area where the outline winds a positive number of times
fn wound(p: &[Pt]) -> f64 {
    let n = p.len(); let mut xs: Vec<f64> = p.iter().map(|q| q[0]).collect();
    for i in 0..n { for j in i + 1..n { let (a, b, c, d) = (p[i], p[(i + 1) % n], p[j], p[(j + 1) % n]); let (u, v) = ([b[0] - a[0], b[1] - a[1]], [d[0] - c[0], d[1] - c[1]]); let k = u[0] * v[1] - u[1] * v[0]; if k == 0. { continue; }
        let t = ((c[0] - a[0]) * v[1] - (c[1] - a[1]) * v[0]) / k; let s = ((c[0] - a[0]) * u[1] - (c[1] - a[1]) * u[0]) / k; if t > 0. && t < 1. && s > 0. && s < 1. { xs.push(a[0] + t * u[0]); } } }
    xs.sort_by(f64::total_cmp); let mut sum = 0.;
    for w in xs.windows(2) { let m = 0.5 * (w[0] + w[1]); if w[1] - w[0] < 1e-13 { continue; }
        let mut e: Vec<(f64, i32)> = (0..n).filter_map(|i| { let (a, b) = (p[i], p[(i + 1) % n]); if (a[0] < m) == (b[0] < m) { return None; } Some((a[1] + (b[1] - a[1]) * (m - a[0]) / (b[0] - a[0]), if b[0] > a[0] { 1 } else { -1 })) }).collect();
        e.sort_by(|x, y| x.0.total_cmp(&y.0)); let mut k = 0; for i in 0..e.len() { if k > 0 { sum += (e[i].0 - e[i - 1].0) * (w[1] - w[0]); } k += e[i].1; } }
    sum
}
struct Env { net: usize, sample: bool, place: usize, how: usize }
/// how: 0 move_faces, 1 prepare + apply, 2 offset_faces
fn go(b: &Brep, ids: &[FaceId], d: f64, how: usize, cx: &mut Cx<'_>) -> R<(Brep, String, Vec<usize>)> {
    let ks = |c: &scx_brep::Changes| ids.iter().map(|&i| c.faces.kept(i).len()).collect::<Vec<_>>();
    let ws = |r: &[scx_brep::op::Warning]| r.iter().map(|w| short(&w.kind).split([' ', '{']).next().unwrap().to_string()).collect::<Vec<_>>().join(",");
    match how {
        0 => direct::move_faces(b, ids, Motion::Offset(mm(d)), cx).map(|r| (r.body.clone(), ws(&r.report.warnings), ks(&r.changes))).map_err(short),
        1 => direct::prepare(b, ids, cx).map_err(short)?.apply(Motion::Offset(mm(d)), cx).map(|r| (r.body.clone(), ws(&r.report.warnings), ks(&r.changes))).map_err(short),
        _ => scx_offset::offset_faces(b, &ids.iter().map(|&i| (i, mm(d))).collect::<Vec<_>>(), scx_offset::Join::Extend, cx).map(|r| (r.body.clone(), ws(&r.report.warnings), ks(&r.changes))).map_err(short),
    }
}
fn judge(r: R<(Brep, String, Vec<usize>)>, want: f64, faces: usize, s: f64, far: bool, cx: &mut Cx<'_>) -> (String, Option<Brep>) {
    let spy = scx_offset::between::spy::take(); match r { Err(e) => (format!("REFUSED {e} SPY{spy}"), None), Ok((b, w, k)) => {
        let off = vol(&b) / (s * s * s) - want; let c = clean(&b, cx); let nf = b.faces().len();
        let tag = if off.abs() > if far { 1e-5 } else { 1e-7 } || off.is_nan() { if want.is_nan() { "NOTRUTH" } else { "WRONG" } } else if !c { "UNCLEAN" } else if nf != faces { "FACES" } else { "OK" };
        if tag == "WRONG" { println!("  SPYW {spy}"); } (format!("{tag} off {off:.2e} clean {c} f{nf}/{faces} kept{k:?} w[{w}]"), Some(b)) } }
}
fn with<T>(e: &Env, f: impl FnOnce(&Document, &mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(e.net == 2).with_proofs(if e.sample { Proofs::Sample } else { Proofs::Prove });
    let (mut scratch, stp) = (Scratch::new(), Stop::new());
    f(&doc, &mut Cx::new(&doc, &settings, &mut scratch, &stp, &NoTrace))
}
fn put(b: &Brep, e: &Env, picks: &[(P, V)], doc: &Document) -> R<(Brep, Vec<FaceId>, f64)> {
    let ids = picks.iter().map(|&(p, n)| at(b, p, n).ok_or("no pick".to_string())).collect::<R<Vec<_>>>()?;
    let mut u = ids.clone(); u.sort(); u.dedup(); if u.len() != ids.len() { return Err("same pick".into()); }
    let (c, a, s) = place(b, e.place, doc);
    // ids survive a transform of the same body
    let (c, ids) = if e.net > 0 { let t = scx_bodyq::nurbs_twin(&c, &[]).map_err(short)?; (t.body, ids) } else { (c, ids) };
    if ids.iter().any(|&i| c.face(i).is_none()) { return Err("lost id".into()); }
    Ok((c, ids, s))
}

type L = (Pt, Pt);
fn lines(p: &[Pt]) -> Vec<L> { let n = p.len(); (0..n).map(|i| { let (a, b) = (p[i], p[(i + 1) % n]); let (x, y) = (b[0] - a[0], b[1] - a[1]); let l = x.hypot(y); (a, [y / l, -x / l]) }).collect() }
fn meets(l: &[L]) -> Vec<Pt> { let n = l.len(); (0..n).map(|i| { let ((a, u), (b, v)) = (l[(i + n - 1) % n], l[i]); let (p, q) = (a[0] * u[0] + a[1] * u[1], b[0] * v[0] + b[1] * v[1]); let det = u[0] * v[1] - u[1] * v[0]; [(p * v[1] - q * u[1]) / det, (u[0] * q - v[0] * p) / det] }).collect() }
fn mv(l: &[L], ids: &[usize], picks: &[usize], t: f64) -> Vec<L> { l.iter().zip(ids).map(|(&(a, n), i)| if picks.contains(i) { ([a[0] + n[0] * t, a[1] + n[1] * t], n) } else { (a, n) }).collect() }
fn lens(l: &[L]) -> Vec<f64> { let q = meets(l); let k = q.len(); (0..k).map(|i| { let (a, b) = (q[i], q[(i + 1) % k]); (b[0] - a[0]) * -l[i].1[1] + (b[1] - a[1]) * l[i].1[0] }).collect() }
/// what the polygon's own offset does: the sides that go, each with its time; the end; notes
struct End { q: Vec<Pt>, gone: Vec<(usize, f64)>, note: String }
fn walk(p: &[Pt], picks: &[usize], d: f64) -> End {
    let mut l = lines(p); let mut ids: Vec<usize> = (0..p.len()).collect(); let mut gone = vec![]; let mut note = String::new(); let mut at = 0.0f64; let s = d.signum(); let mut kept: Vec<usize> = vec![];
    loop {
        let (a, b) = (lens(&mv(&l, &ids, picks, 0.)), lens(&mv(&l, &ids, picks, s)));
        // length = a + (b-a) t
        let next = (0..l.len()).filter(|&i| !kept.contains(&ids[i])).filter_map(|i| { let v = b[i] - a[i]; (v < -1e-12).then(|| (i, -a[i] / v)) }).filter(|x| x.1 > at - 1e-9).min_by(|x, y| x.1.total_cmp(&y.1));
        let end = next.map_or(d.abs(), |x| x.1.min(d.abs()));
        for k in 1..=8 { let t = at + (end - at) * (k as f64 / 8.).min(0.999999); let q = meets(&mv(&l, &ids, picks, s * t)); if !simple(&q) { if !note.contains("hits") { note += "hits "; } } }
        let Some((i, t)) = next else { break };
        if t > d.abs() + 1e-9 { break; }
        { let k = l.len(); let (u, v) = (l[(i + k - 1) % k].1, l[(i + 1) % k].1); if k > 3 && (u[0] * v[1] - u[1] * v[0]).abs() < 1e-9 { note += if u[0] * v[0] + u[1] * v[1] > 0. { "lands " } else { "shuts " }; kept.push(ids[i]); at = t; continue; } }
        at = t; gone.push((ids[i], t)); l.remove(i); ids.remove(i);
        if l.len() < 3 { note += "empty "; return End { q: vec![], gone, note }; }
    }
    let q = meets(&mv(&l, &ids, picks, d)); if !simple(&q) { note += "crossed "; } End { q, gone, note }
}
fn section(r: &mut Rng) -> Vec<Pt> {
    loop {
        let p: Vec<Pt> = match r.n(6) {
            0 => { let (y1, y2, y3) = (r.r(3., 7.), r.r(8., 11.), r.r(12., 15.)); let c = r.r(0.4, 2.8); vec![[0., 0.], [21., 0.], [21., y1], [15., y1], [15., y2 - c * r.r(0.3, 1.1)], [15. - c, y2], [9., y2], [9., y3], [0., y3]] }
            1 => { let (y1, y2) = (r.r(3., 7.), r.r(9., 13.)); let (a, b) = (r.r(-3., 3.), r.r(-3., 3.)); vec![[0., 0.], [21., 0.], [21. + a, y1], [14., y1 + r.r(-1., 1.)], [14. + b, y2], [0., y2 + r.r(-2., 2.)]] }
            2 => { let (y1, y2) = (r.r(5., 7.), r.r(1., 4.)); vec![[0., 0.], [24., 0.], [24., 12.], [17. + r.r(-1.5, 1.5), 12.], [16. + r.r(-1.5, 1.5), y1], [16. - r.r(0.5, 4.), y1 - y2 + 0.2], [8., y1 - y2], [8. - r.r(-1.5, 2.), 12.], [0., 12.]] }
            3 => { let k = 5 + r.n(4); let o = r.r(0., 1.); (0..k).map(|i| { let t = (i as f64 + o + r.r(-0.3, 0.3)) * std::f64::consts::TAU / k as f64; let s = r.r(7., 12.); [10. + s * t.cos(), 8. + s * t.sin()] }).collect() }
            4 => { let mut v = vec![[0., 0.], [26., 0.]]; let (mut x, mut y) = (26., r.r(2., 4.)); for _ in 0..3 { v.push([x + r.r(-1., 1.), y]); x -= r.r(4., 6.5); v.push([x, y + r.r(-0.8, 0.8)]); y += r.r(1.5, 4.); } v.push([x + r.r(-1., 1.), y]); v.push([0., y + r.r(-1., 1.)]); v }
            _ => vec![[0., 0.], [21., 0.], [21., 5.], [15., 5.], [15., 8.348], [13.567, 9.], [9., 9.], [9., 13.], [0., 13.]],
        };
        if simple(&p) && lens(&lines(&p)).iter().all(|x| *x > 0.15) { return p; }
    }
}
fn row(seed: u64) -> Vec<String> {
    let mut r = Rng(seed.wrapping_mul(0x9E3779B97F4A7C15) | 1); for _ in 0..5 { r.u(); }
    let mut p = section(&mut r); let m = p.len();
    if r.u() < 0.3 { for q in &mut p { q[0] = 24. - q[0]; } p.reverse(); }
    let want = 1 + r.n(3); let first = r.n(m); let mut picks = vec![first];
    for _ in 0..9 { if picks.len() >= want { break; } let j = if r.u() < 0.75 { (picks[r.n(picks.len())] + if r.u() < 0.5 { 1 } else { m - 1 }) % m } else { r.n(m) }; if !picks.contains(&j) { picks.push(j); } }
    let caps = if r.u() < 0.12 { 1 } else { 0 };
    // the times of the first events, either way
    let times: Vec<(f64, f64)> = [1., -1.].iter().flat_map(|s| walk(&p, &picks, 9. * s).gone.into_iter().map(move |g| (g.1, *s))).collect();
    if times.is_empty() { return vec![]; }
    let (t, s) = times[r.n(times.len())]; let f = [0.5, 1. - 1e-3, 1. - 1e-7, 1., 1. + 1e-7, 1.003, 1.05, 1.15, 1.33, 1.8, 2.5][r.n(11)]; let d = s * t * f;
    let e = walk(&p, &picks, d); let h = 11.; let l = lines(&p);
    let kind: String = if e.gone.is_empty() { "none".into() } else { { let mut ids: Vec<usize> = (0..m).collect(); e.gone.iter().map(|g| { let k = ids.iter().position(|x| *x == g.0).unwrap(); let n = ids.len(); let c = |j: usize| if picks.contains(&ids[j % n]) { 'm' } else { 's' }; let mut w = [c(k + n - 1), c(k + 1)]; w.sort(); let r = format!("{}{}{},", w[0], c(k).to_ascii_uppercase(), w[1]); ids.remove(k); r }).collect() } };
    let ok = !e.note.contains("empty"); let truth = if ok { wound(&e.q) * (h + caps as f64 * d) } else { f64::NAN }; let nf = e.q.len() + 2;
    let mut out = vec![];
    let rnd = Env { net: r.n(3), sample: r.u() < 0.5, place: r.n(7), how: 0 };
    for (k, base) in [Env { net: 0, sample: false, place: 0, how: 0 }, rnd].into_iter().enumerate() { for how in [0, 2] { for rev in [false, true] {
        if rev && picks.len() + caps < 2 { continue; }
        let en = Env { how, net: base.net, sample: base.sample, place: base.place };
        if [812, 1104, 1382, 576, 1061, 1345, 5].contains(&seed) { println!("  LOOK {seed} p {p:?} picks {picks:?} d {d} gone {:?} end {:?} truth {truth} {}", e.gone, e.q, e.note); }
        let head = format!("{seed}.{k} n{} caps{caps} d{d:.7} f{f} gone:{kind} {}| how{how} rev{} net{} smp{} pl{}", picks.len(), e.note, rev as u8, en.net, en.sample as u8, en.place);
        out.push(with(&en, |doc, cx| {
            let b = match prism(&p, h, doc, cx) { Ok(b) => b, Err(x) => return format!("{head}\tSETUP {x}") };
            let mut at: Vec<_> = picks.iter().map(|&i| { let (a, z) = (p[i], p[(i + 1) % m]); (P::new((a[0] + z[0]) / 2., (a[1] + z[1]) / 2., h / 2.), V::new(l[i].1[0], l[i].1[1], 0.)) }).collect();
            if caps > 0 { let c = p.iter().fold([0., 0.], |c, q| [c[0] + q[0] / m as f64, c[1] + q[1] / m as f64]); at.push((P::new(c[0], c[1], h), V::Z)); }
            if rev { at.reverse(); }
            let (c, ids, s) = match put(&b, &en, &at, doc) { Ok(x) => x, Err(x) => return format!("{head}\tSETUP {x}") };
            let (say, made) = judge(go(&c, &ids, d * s, how, cx), truth, nf, s, matches!(en.place, 3 | 4), cx);
            format!("{head}\t{say}{}", made.map_or(String::new(), |x| format!(" v {:.6}", vol(&x) / (s * s * s))))
        }));
    } } }
    if std::env::var("LOOK").is_ok() { out.push(format!("  p {p:?}\n  picks {picks:?} gone {:?} end {:?} truth {truth}", e.gone, e.q)); }
    out
}
#[test]
fn zz10121_table() {
    let get = |k: &str, or: u64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(or); let (a, b): (u64, u64) = (get("FROM", 0), get("TO", 1500));
    let next = std::sync::atomic::AtomicU64::new(a);
    std::thread::scope(|s| { for _ in 0..12 { std::thread::Builder::new().stack_size(64 << 20).spawn_scoped(s, || loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= b { break; }
        let r = std::panic::catch_unwind(|| row(i)).unwrap_or_else(|_| vec![format!("{i}.0\tPANIC")]); if !r.is_empty() { println!("@{}", r.join("\n@")); } }).unwrap(); } });
}
/// the row's own section
#[test]
fn zz10121_own() {
    let p: Vec<Pt> = vec![[0., 0.], [21., 0.], [21., 5.], [15., 5.], [15., 8.348], [13.567, 9.], [9., 9.], [9., 13.], [0., 13.]]; let l = lines(&p);
    for d in [-1., 1., 2.3, 2.3011, 2.31, 2.6, 3.0692, 3.9, 4.1, 5.] { for how in [0, 1, 2] { for picks in [vec![2usize, 3], vec![3, 2]] { for place in [0, 1] {
        let e = walk(&p, &picks, d); let en = Env { net: 0, sample: false, place, how };
        println!("@d{d} how{how} {picks:?} pl{place} {}", with(&en, |doc, cx| { let b = prism(&p, 11., doc, cx).unwrap(); let at: Vec<_> = picks.iter().map(|&i| { let (a, z) = (p[i], p[(i + 1) % 9]); (P::new((a[0] + z[0]) / 2., (a[1] + z[1]) / 2., 5.5), V::new(l[i].1[0], l[i].1[1], 0.)) }).collect();
            let (c, ids, _) = put(&b, &en, &at, doc).unwrap(); format!("{} {}", e.note, judge(go(&c, &ids, d, how, cx), area(&e.q) * 11., e.q.len() + 2, 1., false, cx).0) }));
    } } } }
}

/// a second row's section: an arm whose two sides pass each other
#[test]
fn zz10121_bent() {
    let p: Vec<Pt> = vec![[0., 0.], [23., 0.], [23., 6.], [18.468, 6.378], [9.524, 14.088], [9.219, 14.037], [8.89, 13.233], [8., 7.], [0., 6.]]; let l = lines(&p);
    for d in [-1., -2., -3., -3.5, -5.5393] { for how in [0, 2] { for picks in [vec![5usize, 7, 0], vec![0, 7, 5], vec![7, 0], vec![0, 7]] { for place in [0, 1] {
        let e = walk(&p, &picks, d); let en = Env { net: 0, sample: false, place, how };
        println!("@b{d} how{how} {picks:?} pl{place} {} {:?} {}", e.note, e.gone, with(&en, |doc, cx| { let b = prism(&p, 11., doc, cx).unwrap(); let at: Vec<_> = picks.iter().map(|&i| { let (a, z) = (p[i], p[(i + 1) % 9]); (P::new((a[0] + z[0]) / 2., (a[1] + z[1]) / 2., 5.5), V::new(l[i].1[0], l[i].1[1], 0.)) }).collect();
            let (c, ids, _) = put(&b, &en, &at, doc).unwrap(); judge(go(&c, &ids, d, how, cx), area(&e.q) * 11., e.q.len() + 2, 1., false, cx).0 }));
    } } } }
}

/// what a deletion makes of a sliver of the riser, and the offset exactly at its closing, with and without a bore
#[test]
fn zz10121_look() {
    let en = Env { net: 0, sample: false, place: 0, how: 2 };
    for w in [1.5, 0.3, 0.05, 1e-3] { for bore in [false, true] {
        // tread at 7, riser at 17 of height w, slant 1 in 2 up to (13, y)
        let p: Vec<Pt> = vec![[0., 0.], [21., 0.], [21., 7.], [17., 7.], [17., 7. + w], [13., 9. + w], [0., 9. + w]];
        println!("@look w{w} bore{bore} {}", with(&en, |doc, cx| { let mut b = prism(&p, 11., doc, cx).unwrap();
            if bore { let t = scx_make::cylinder(&fnew(P::new(5., -5., 5.5), V::Y, V::X), mm(1.), mm(40.), cx).unwrap().body; b = op(&b, &t, BooleanOp::Subtract, cx).unwrap(); }
            let v0 = vol(&b); let f = at(&b, P::new(17., 7. + w / 2., 5.5), V::X).unwrap();
            match scx_local::delete_faces(&b, &[f], cx) { Err(e) => format!("REFUSED {}", format!("{e:?}").chars().take(300).collect::<String>()), Ok(r) => format!("built f{} grew {:.9} want {:.9} clean {}", r.body.faces().len(), vol(&r.body) - v0, w * 2. * w / 2. * 11., clean(&r.body, cx)) } }));
    } }
    let p: Vec<Pt> = vec![[0., 0.], [21., 0.], [21., 5.], [15., 5.], [15., 8.], [13., 9.], [0., 9.]];
    for d in [1.9, 2., 2.4] { for bore in [0, 1, 2] { for how in [0, 2] {
        println!("@look d{d} bore{bore} how{how} {}", with(&en, |doc, cx| { let mut b = prism(&p, 11., doc, cx).unwrap();
            if bore > 0 { let t = scx_make::cylinder(&fnew(P::new(if bore == 1 { 5. } else { 19.5 }, -5., 5.5), V::Y, V::X), mm(1.), mm(40.), cx).unwrap().body; b = op(&b, &t, BooleanOp::Subtract, cx).unwrap(); }
            let ids = vec![at(&b, P::new(18., 5., 5.5), V::Y).unwrap(), at(&b, P::new(15., 6.5, 5.5), V::X).unwrap()];
            let e = walk(&p, &[2, 3], d); let h = std::f64::consts::PI * match bore { 0 => 0., 1 => 9., _ => 5. + d };
            judge(go(&b, &ids, d, how, cx), area(&e.q) * 11. - h, e.q.len() + 2 + bore.min(1), 1., false, cx).0 }));
    } } }
}
