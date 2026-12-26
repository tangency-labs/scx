// Written for solidcorex. Apache-2.0.
//! A temporary table: two crossing cylinders, every seam position, against an integral.
#![allow(warnings, clippy::all, clippy::pedantic)]

use crate::common::{doc, mm};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};

#[derive(Clone, Debug)]
struct Row {
    fam: &'static str,
    r: [f64; 2],
    /// axes' angle, degrees; axes' distance
    phi: f64,
    d: f64,
    /// seam angles from the common normal, radians
    q: [f64; 2],
    place: u8,
    nets: u8,
}

fn common(ra: f64, rb: f64, d: f64) -> f64 {
    let (lo, hi) = ((-ra).max(d - rb), ra.min(d + rb));
    let n = 40000;
    let h = PI / n as f64;
    let (m, w) = ((lo + hi) / 2.0, (hi - lo) / 2.0);
    let f = |t: f64| {
        let y = m - w * cos(t);
        let g = |r: f64, y: f64| ((r - y) * (r + y)).max(0.0).sqrt();
        4.0 * g(ra, y) * g(rb, y - d) * w * sin(t)
    };
    let s: f64 = (1..n).map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * f(h * k as f64)).sum();
    s * h / 3.0
}

fn turn(p: u8, v: Vec3) -> Vec3 {
    if p == 0 {
        return v;
    }
    // a fixed turn by quaternion (1,2,3,4)/sqrt 30
    let (w, x, y, z) = (1.0, 2.0, 3.0, 4.0);
    let q = Vec3::new(x, y, z);
    let t = q.cross(v) * (2.0 / 30.0);
    v + t * w + q.cross(t)
}

fn bodies(row: &Row) -> Result<([Brep; 2], [f64; 2]), String> {
    let s = sin(row.phi.to_radians());
    let half = 2.2 * row.r[0].max(row.r[1]) / s + 5.0;
    let far = match row.place {
        2 => Vec3::new(1e5, -7e4, 3e4),
        3 => Vec3::new(1e3, 2e3, -5e2),
        _ => Vec3::new(0.0, 0.0, 0.0),
    };
    let n = Vec3::new(0.0, 0.0, 1.0);
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(cos(row.phi.to_radians()), s, 0.0),
    ];
    let axes = if row.phi == 90.0 { [axes[0], Vec3::new(0.0, 1.0, 0.0)] } else { axes };
    let mut out = Vec::new();
    for i in 0..2 {
        let z = axes[i];
        let y = z.cross(n);
        let (c, k) = match row.q[i] {
            q if q == 0.0 => (1.0, 0.0),
            q if q == PI => (-1.0, 0.0),
            q => (cos(q), sin(q)),
        };
        let x = n * c + y * k;
        let o = n * (if i == 1 { row.d } else { 0.0 }) - z * half;
        let o = turn(row.place, o) + far;
        let f = Frame::new(Point3::new(o.x, o.y, o.z), turn(row.place, z), turn(row.place, x))
            .ok_or_else(|| "frame".to_string())?;
        let b = cylinder(&f, mm(row.r[i]), mm(2.0 * half), &doc()).map_err(|e| format!("{e:?}"))?.body;
        let b = if row.nets & (1 << i) != 0 {
            scx_bodyq::nurbs_twin(&b, &[]).map_err(|e| format!("{e:?}"))?.body
        } else {
            b
        };
        out.push(b);
    }
    let v = [0, 1].map(|i| PI * row.r[i] * row.r[i] * 2.0 * half);
    let b = out.pop().unwrap();
    Ok(([out.pop().unwrap(), b], v))
}

fn cell(x: &Brep, y: &Brep, op: BooleanOp, proofs: Proofs, want: f64) -> String {
    let (d, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let b = match boolean(x, y, op, &mut cx) {
        Ok(b) => b.body,
        Err(e) => {
            let e: String = format!("{e:?}").chars().filter(|c| *c != ' ' && *c != '\t').take(if std::env::var("SEAM_ROWS").is_ok() { 400 } else { 60 }).collect();
            return format!("ref:{e}");
        }
    };
    let vol = volume(&b, RelAccuracy::new(1e-11).unwrap(), &mut Scratch::new(), &mut Budget::unlimited(), &Stop::new())
        .map_or(f64::NAN, |v| v.value);
    let r = scx_check::check(&b, &mut cx, scx_check::Scope::Full);
    let word = match r {
        Ok(r) if r.is_proved() => "proved".to_string(),
        Ok(r) if r.is_clean() => "clean".to_string(),
        Ok(r) => {
            let t = format!("{r:?}").replace([':', '\t'], "=");
            let k = if t.contains("list= []") { "UNDEC" } else { "FOUND" };
            let i = t.find(if k == "UNDEC" { "undecided= [" } else { "list= [" }).unwrap_or(0);
            format!("UNCLEAN-{k}[{}]", t.chars().skip(i + 6).take(if std::env::var("SEAM_ROWS").is_ok() { 900 } else { 150 }).filter(|c| *c != ' ').collect::<String>())
        }
        Err(_) => "CHECKERR".to_string(),
    };
    format!("{word}:{:.1e}:{}/{}/{}", vol - want, b.faces().len(), b.edges().len(), b.vertices().len())
}

fn rows() -> Vec<Row> {
    let mut out = Vec::new();
    let mut seed = 77u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let q90 = PI / 2.0;
    let deltas = [1e-9, 1e-8, 1e-7, 1e-6, 3e-6, 9e-6, 1e-5, 1.1e-5, 2e-5, 1e-4, 1e-3, 1e-2];
    let base = |fam, r, q| Row { fam, r, phi: 90.0, d: 0.0, q, place: 0, nets: 0 };
    // 1: thinner by delta, its seam round it; the other's seam away, then on the normal too
    for &e in &deltas {
        for q in [0.0, PI, 1e-5f64.to_radians(), 1e-3, 37f64.to_radians(), rnd() * 2.0 * PI, rnd() * 2.0 * PI] {
            out.push(base("thin", [25.0, 25.0 - e], [q90, q]));
        }
        out.push(base("both0", [25.0, 25.0 - e], [0.0, 0.0]));
        out.push(base("anti", [25.0, 25.0 - e], [PI, 0.0]));
    }
    // 2: a seam at height R - dip on a wall that is equal, or thicker
    for &e in &deltas {
        for r in [25.0, 25.0 + 1e-5, 25.001, 30.0, 60.0] {
            for s in [1.0, -1.0] {
                out.push(base("high", [25.0, r], [q90, acos(s * (25.0 - e) / r)]));
            }
        }
        out.push(base("high2", [25.0, 25.0 - e / 2.0], [q90, acos((25.0 - e) / (25.0 - e / 2.0))]));
    }
    // 3: offset axes, reaching to R - e and R + e; the seam at the top, and at height R - dip
    for &e in &deltas {
        for r in [20.0, 5.0] {
            out.push(Row { d: 25.0 - r - e, ..base("offin", [25.0, r], [q90, 0.0]) });
            let d = 25.0 - r + e;
            for dip in [1e-6, 1e-5, 1e-4] {
                out.push(Row { d, ..base("offout", [25.0, r], [q90, acos(((25.0 - dip - d) / r).clamp(-1.0, 1.0))]) });
            }
            // a hole's wall: the thick one's seam at the thin one's far side
            out.push(Row { d: 25.0 - r - 1.0, ..base("offbig", [25.0, r], [acos((25.0 - 1.0 - e) / 25.0), q90]) });
        }
    }
    let first: Vec<Row> = out.clone();
    // 4: slanted, turned, far, nets
    for (k, x) in first.iter().enumerate() {
        let phi = [60.0, 20.0, 3.0][k % 3];
        if x.q[1] == 0.0 || x.fam != "thin" {
            out.push(Row { phi, ..x.clone() });
            out.push(Row { place: 1 + (k % 3) as u8, phi: if k % 2 == 0 { 90.0 } else { 35.0 }, ..x.clone() });
        }
        if k % 4 == 0 {
            out.push(Row { nets: 1 + ((k / 4) % 3) as u8, ..x.clone() });
        }
    }
    // 5: held out: other gaps, radii and distances of the axes, the seam at the top and beside it
    for r in [12.0, 22.0, 24.9, 24.99] {
        for e in [-3e-5, -6e-6, -2e-6, -5e-7, -5e-8, -2e-8, -5e-9, 5e-9, 2e-8, 5e-8, 5e-7, 2e-6, 6e-6, 3e-5] {
            for (k, dip) in [0.0f64, 2e-6, 3e-5].into_iter().enumerate() {
                let d = 25.0 - r - e;
                let phi = [90.0, 47.0, 90.0][k];
                out.push(Row { d, phi, ..base("held", [25.0, r], [q90, if dip == 0.0 { 0.0 } else { acos(((25.0 - dip - d) / r).clamp(-1.0, 1.0)) }]) });
            }
        }
    }
    out
}

fn table(part: usize, of: usize) {
    let t0 = std::time::Instant::now();
    let rows = rows();
    let next = AtomicUsize::new(0);
    println!("ROWS\t{}", rows.len());
    let want: Vec<usize> = std::env::var("SEAM_ROWS").unwrap_or_default().split(',').filter_map(|x| x.parse().ok()).collect();
    std::thread::scope(|s| {
        for _ in 0..std::thread::available_parallelism().map_or(8, |n| n.get()) {
            s.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(row) = rows.get(i) else { break };
                    if (of > 0 && (i % of != part || row.fam == "held")) || (of == 0 && !(want.contains(&i) || want.is_empty() && row.fam == "held")) {
                        continue;
                    }
                    if t0.elapsed().as_secs() > 480 {
                        println!("LATE\t{i}");
                        continue;
                    }
                    let id = format!("{i}\t{}\tr{:?} phi{} d{:.9} q[{:.7},{:.7}] at{} nets{}", row.fam, row.r, row.phi, row.d, row.q[0], row.q[1], row.place, row.nets);
                    let ([a, b], [va, vb]) = match bodies(row) {
                        Ok(x) => x,
                        Err(e) => {
                            println!("NOBODY\t{id}\t{e}");
                            continue;
                        }
                    };
                    let both = common(row.r[0], row.r[1], row.d) / sin(row.phi.to_radians());
                    let p = Proofs::Prove;
                    if std::env::var("DBG").is_ok() {
                        for (n, x, y, p) in [("Prove ab", &a, &b, Proofs::Prove), ("Sample ab", &a, &b, Proofs::Sample), ("Sample ba", &b, &a, Proofs::Sample)] {
                            println!("DBG ===== {id} {n}");
                            println!("DBG result {}", cell(x, y, BooleanOp::Union, p, va + vb - both));
                        }
                        continue;
                    }
                    let cells = [
                        cell(&a, &b, BooleanOp::Union, p, va + vb - both),
                        cell(&b, &a, BooleanOp::Union, p, va + vb - both),
                        cell(&a, &b, BooleanOp::Intersect, p, both),
                        cell(&b, &a, BooleanOp::Intersect, p, both),
                        cell(&a, &b, BooleanOp::Subtract, p, va - both),
                        cell(&b, &a, BooleanOp::Subtract, p, vb - both),
                        cell(&a, &b, BooleanOp::Union, Proofs::Sample, va + vb - both),
                    ];
                    println!("ROW\t{id}\t{}", cells.join("\t"));
                }
            });
        }
    });
    println!("DONE\t{:?}", t0.elapsed());
}

#[test]
fn seam_table_a() {
    table(0, 2);
}

#[test]
fn seam_table_b() {
    table(1, 2);
}

#[test]
fn seam_held() {
    table(0, 0);
}

#[test]
fn seam_look() {
    table(0, 0);
}
