// Written for solidcorex. Apache-2.0.
//! Prints what comes out of some shapes built from plain values.
#![allow(
    dead_code,
    clippy::cast_precision_loss,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::print_stdout
)]
use core::f64::consts::PI;
use core::fmt::Debug;
use scx_boolean::{BooleanOp, boolean, trim};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{
    Bound, PathFrame, Piece, Shape, Span, extrude, extrude_sheet, face, sweep, sweep_path,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Polycurve, Region, Segment, nurbs_segments};
use scx_repair::{Continuity, crown_sheet};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}
fn up(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}
fn say(name: &str, want: f64, made: Result<Brep, String>) -> Option<Brep> {
    match made {
        Err(e) => {
            println!(
                "C35 {name} | want {want} | refused {}",
                &e[..e.len().min(260)]
            );
            None
        }
        Ok(b) => {
            let v = volume(
                &b,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map_or(f64::NAN, |m| m.value);
            let doc = Document::default();
            let r = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full);
            let r = r.map_or_else(
                |e| format!("{e:?}"),
                |r| {
                    format!("{:?} {}", r.class, {
                        let s = format!("{:?}", r.list);
                        s[..s.len().min(200)].to_owned()
                    })
                },
            );
            println!(
                "C35 {name} | want {want} | made {v:.9} off {:+.3e} | {} faces | {r}",
                v - want,
                b.faces().len()
            );
            Some(b)
        }
    }
}
fn txt<T, E: Debug>(r: Result<T, E>) -> Result<T, String> {
    r.map_err(|e| format!("{e:?}"))
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    txt(boolean(a, b, o, &mut PlainCx::new().cx(&doc)).map(|m| m.body))
}
fn region(s: Vec<Segment>) -> Region {
    Region::new(s, vec![], Document::default().resolution()).unwrap()
}
fn poly(c: &[(f64, f64)]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect()
}
fn prism(s: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    extrude(
        &region(s),
        &up([0.0; 3]),
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// A clamped cubic with controls `(i, ys[i])`, knots 1 apart, as its Bezier spans.
fn wave(ys: &[f64]) -> Vec<Segment> {
    let n = ys.len();
    let spans = n - 3;
    let mut k = vec![0.0; 4];
    k.extend((1..spans).map(|i| i as f64));
    k.extend([spans as f64; 4]);
    let c = NurbsCurve::<2>::new(
        KnotVector::new(3, k).unwrap(),
        ys.iter().enumerate().map(|(i, &y)| [i as f64, y]).collect(),
        None,
    )
    .unwrap();
    nurbs_segments(&c).unwrap()
}

/// The area of the wave above y = 0, by de Boor and the midpoint rule.
fn crests(ys: &[f64]) -> f64 {
    let spans = ys.len() - 3;
    let knot = |i: usize| i.saturating_sub(3).min(spans) as f64;
    let at = |s: usize, t: f64| {
        let mut d: Vec<[f64; 2]> = (s..s + 4).map(|i| [i as f64, ys[i]]).collect();
        for r in 1..4 {
            for j in (r..4).rev() {
                let (lo, hi) = (knot(s + j), knot(s + j + 4 - r));
                let w = (t - lo) / (hi - lo);
                for q in 0..2 {
                    d[j][q] = (1.0 - w) * d[j - 1][q] + w * d[j][q];
                }
            }
        }
        d[3]
    };
    let mut sum = 0.0;
    let m = 20_000;
    for s in 0..spans {
        let p = |i: f64| at(s, s as f64 + i / f64::from(m));
        for i in 0..m {
            let i = f64::from(i);
            sum += p(i + 0.5)[1].max(0.0) * (p(i + 1.0)[0] - p(i)[0]);
        }
    }
    sum
}

#[test]
fn c35_wavy_plate() {
    let long = [
        0.0, 0.0, 0.0, -0.0008, -0.0005, 0.00046, 0.0, 0.0115, 0.1786, 0.0, -0.0039, -0.0014,
        0.003, 0.603,
    ];
    let short = [0.0, 0.0, 0.0, 0.00022, 0.00059, 0.0, -0.0694, 0.0];
    for (name, ys) in [("long", &long[..]), ("short", &short[..])] {
        for k in [1.0, 0.1, 10.0] {
            let ys: Vec<f64> = ys.iter().map(|y| y * k).collect();
            let end = (ys.len() - 1) as f64;
            let last = ys[ys.len() - 1];
            let mut s = wave(&ys);
            s.push(Segment::line(p2(end, last), p2(end, -3.0)));
            s.push(Segment::line(p2(end, -3.0), p2(0.0, -3.0)));
            s.push(Segment::line(p2(0.0, -3.0), p2(0.0, ys[0])));
            let plate = prism(s, 0.0, 2.0);
            let bx = prism(
                poly(&[
                    (-1.0, -5.0),
                    (end + 1.0, -5.0),
                    (end + 1.0, 0.0),
                    (-1.0, 0.0),
                ]),
                -1.0,
                3.0,
            );
            let above = 2.0 * crests(&ys);
            let whole = 20.0 * (end + 2.0) + above;
            say(
                &format!("wave {name} x{k} a+b"),
                whole,
                op(&plate, &bx, BooleanOp::Union),
            );
            say(
                &format!("wave {name} x{k} b+a"),
                whole,
                op(&bx, &plate, BooleanOp::Union),
            );
            say(
                &format!("wave {name} x{k} a-b"),
                above,
                op(&plate, &bx, BooleanOp::Subtract),
            );
        }
    }
}

#[test]
fn c35_disc_thick() {
    let doc = Document::default();
    let square = |s: f64| {
        let f = Surface::Plane(Plane::new(up([0.0; 3])));
        face(
            &f,
            &Bound::Region(region(poly(&[(0.0, 0.0), (s, 0.0), (s, s), (0.0, s)]))),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    for (s, frac) in [
        (20.0, 0.5),
        (2000.0, 0.5),
        (20_000.0, 0.5),
        (20_000.0, 0.49),
        (32_768.0, 0.5),
        (65_536.0, 0.5),
        (65_536.0, 0.4),
        (200_000.0, 0.5),
        (200_000.0, 0.45),
    ] {
        let (r, c, t) = (s * frac, 0.5 * s, 0.1 * s);
        let want = PI * r * r * t;
        let ring = Segment::circle(p2(c, c), r, Sense::Forward);
        let wall = extrude_sheet(
            &Polycurve::new(vec![ring], doc.resolution()).unwrap(),
            &up([0.0; 3]),
            Span::new(mm(-c), mm(c)),
            &mut PlainCx::new().cx(&doc),
        );
        let cut = txt(wall).and_then(|w| {
            txt(trim(
                &square(s),
                &w.body,
                &[Point3::new(c, c, 0.0)],
                &mut PlainCx::new().cx(&doc),
            ))
        });
        let grown = cut.and_then(|d| {
            txt(thicken(
                &d.body,
                Thicken::Out(mm(t)),
                Join::Extend,
                &mut PlainCx::new().cx(&doc),
            ))
        });
        say(&format!("disc {s} {frac} rel"), want, grown.map(|d| d.body));
    }
}

#[test]
fn c35_bend_about_its_own_axis() {
    let doc = Document::default();
    let res = doc.resolution();
    // up to x 98 along y 0, round the corner of radius 2, on along x 100
    let (a, b, c, d) = (
        Point3::new(0.0, 0.0, 20.0),
        Point3::new(98.0, 0.0, 20.0),
        Point3::new(100.0, 2.0, 20.0),
        Point3::new(100.0, 100.0, 20.0),
    );
    let path = [
        Piece::Line { from: a, to: b },
        Piece::Arc {
            centre: Point3::new(98.0, 2.0, 20.0),
            axis: Vec3::Z.normalized().unwrap(),
            start: b,
            angle: PI / 2.0,
        },
        Piece::Line { from: c, to: d },
    ];
    let base = {
        let mut o = vec![
            Segment::line(p2(0.0, 0.0), p2(98.0, 0.0)),
            Segment::arc(p2(98.0, 2.0), p2(98.0, 0.0), p2(100.0, 2.0), Sense::Forward),
        ];
        o.extend(
            poly(&[(100.0, 2.0), (100.0, 100.0), (0.0, 100.0), (0.0, 0.0)])
                .into_iter()
                .take(3),
        );
        prism(o, 0.0, 20.0)
    };
    let whole = 200_000.0 - 20.0 * (4.0 - PI);
    // the profile's x runs along +y, into the block, its y along z
    let plane = frame([0.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for (w, h, made) in [
        (
            1.9,
            1.9,
            2.0 * 98.0 * 1.9 * 1.9 + 1.9 * 1.9 * 1.05 * PI / 2.0,
        ),
        (1.999_999, 2.0, 2.0 * 98.0 * 1.999_999 * 2.0 + 2.0 * PI),
        (2.0, 2.0, 784.0 + 2.0 * PI),
        (3.0, 2.0, 1176.0 + 2.0 * PI - 2.0),
    ] {
        let r = region(poly(&[(0.0, -h), (w, -h), (w, 0.0), (0.0, 0.0)]));
        let swept = sweep_path(&path, &r, res)
            .map_err(|e| format!("{e:?}"))
            .and_then(|p| {
                txt(sweep(
                    &r,
                    &plane,
                    &p,
                    &PathFrame::Shaped(Shape::PLAIN),
                    &mut PlainCx::new().cx(&doc),
                ))
            });
        if let Some(t) = say(&format!("bend {w}"), made, swept.map(|m| m.body)) {
            say(
                &format!("bend {w} cut"),
                whole - made,
                op(&base, &t, BooleanOp::Subtract),
            );
        }
    }
}

#[test]
fn c35_crown_beside_an_inward_corner() {
    let doc = Document::default();
    for (name, c) in [
        ("wide", [(0.0, 0.0), (40.0, 0.0), (16.0, 17.0), (0.0, 40.0)]),
        (
            "skew",
            [(0.0, 0.0), (47.0, -14.0), (8.0, 5.0), (-9.0, 33.0)],
        ),
        ("deep", [(0.0, 0.0), (40.0, 0.0), (8.0, 8.0), (0.0, 40.0)]),
        ("slit", [(0.0, 0.0), (40.0, 0.0), (2.0, 2.0), (0.0, 40.0)]),
        (
            "square",
            [(0.0, 0.0), (40.0, 0.0), (40.0, 40.0), (0.0, 40.0)],
        ),
    ] {
        let flat = face(
            &Surface::Plane(Plane::new(up([0.0; 3]))),
            &Bound::Region(region(poly(&c))),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let shoe: f64 = (0..4)
            .map(|i| 0.5 * (c[i].0 * c[(i + 1) % 4].1 - c[i].1 * c[(i + 1) % 4].0))
            .sum();
        for crown in [0.05, 0.2] {
            match crown_sheet(&flat, crown, Continuity::G1, &mut PlainCx::new().cx(&doc)) {
                Err(e) => println!("C35 crown {name} {crown} | refused {e:?}"),
                Ok(m) => {
                    let b = m.done.body;
                    let a = scx_mass::area(
                        &b,
                        RelAccuracy::new(1e-6).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .map_or(f64::NAN, |m| m.value);
                    let f = b.faces().next().unwrap();
                    let Surface::Nurbs(n) = f.surface() else {
                        println!("C35 crown {name} {crown} | no net");
                        continue;
                    };
                    // the net's own highest control bounds the height closely enough
                    let hi = n
                        .points()
                        .points()
                        .iter()
                        .map(|p| p[2])
                        .fold(0.0f64, f64::max);
                    let g = PI * hi * hi;
                    println!(
                        "C35 crown {name} {crown} | {:?} | area {shoe} gains {:.3} | net height {hi:.3} | a dome gains {:.3} to {:.3} | warnings {:?}",
                        m.holes.iter().map(|h| h.fill).collect::<Vec<_>>(),
                        a - shoe,
                        g * 4.0 / 7.0,
                        g,
                        m.done.report.warnings,
                    );
                }
            }
        }
    }
}

#[test]
fn c35b_low_crest_warnings() {
    let doc = Document::default();
    for k in [1.0, 0.5, 0.2, 0.1, 0.05] {
        let ys: Vec<f64> = [0.0, 0.0, 0.0, 0.00022, 0.00059, 0.0, -0.0694, 0.0]
            .iter()
            .map(|y| y * k)
            .collect();
        let mut s = wave(&ys);
        for g in &s {
            let top =
                (0..=200)
                    .map(|i| g.point_at(f64::from(i) / 200.0))
                    .fold(
                        (0.0f64, 0.0f64),
                        |m, p| if p.y > m.1 { (p.x, p.y) } else { m },
                    );
            println!("C35 low x{k} span top {:.3e} at x {:.3}", top.1, top.0);
        }
        s.push(Segment::line(p2(7.0, ys[7]), p2(7.0, -3.0)));
        s.push(Segment::line(p2(7.0, -3.0), p2(0.0, -3.0)));
        s.push(Segment::line(p2(0.0, -3.0), p2(0.0, ys[0])));
        let plate = prism(s, 0.0, 2.0);
        let bx = prism(
            poly(&[(-1.0, -5.0), (8.0, -5.0), (8.0, 0.0), (-1.0, 0.0)]),
            -1.0,
            3.0,
        );
        for (n, a, b, o) in [
            ("a+b", &plate, &bx, BooleanOp::Union),
            ("b+a", &bx, &plate, BooleanOp::Union),
            ("a-b", &plate, &bx, BooleanOp::Subtract),
        ] {
            match boolean(a, b, o, &mut PlainCx::new().cx(&doc)) {
                Err(e) => println!("C35 low x{k} {n} | refused {e:?}"),
                Ok(m) => println!(
                    "C35 low x{k} {n} | {} faces | warnings {:?}",
                    m.body.faces().len(),
                    m.report.warnings
                ),
            }
        }
    }
}

#[test]
fn c35b_crown_heights() {
    let doc = Document::default();
    for (name, c, crown) in [
        (
            "skew",
            [(0.0, 0.0), (47.0, -14.0), (8.0, 5.0), (-9.0, 33.0)],
            0.05,
        ),
        (
            "wide",
            [(0.0, 0.0), (40.0, 0.0), (16.0, 17.0), (0.0, 40.0)],
            0.05,
        ),
        (
            "wide",
            [(0.0, 0.0), (40.0, 0.0), (16.0, 17.0), (0.0, 40.0)],
            0.2,
        ),
    ] {
        let flat = face(
            &Surface::Plane(Plane::new(up([0.0; 3]))),
            &Bound::Region(region(poly(&c))),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let m = match crown_sheet(&flat, crown, Continuity::G1, &mut PlainCx::new().cx(&doc)) {
            Err(e) => {
                println!("C35 line {name} {crown} | refused {e:?}");
                continue;
            }
            Ok(m) => m,
        };
        let b = m.done.body;
        let f = b.faces().next().unwrap();
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        let [du, dv] = [
            scx_nurbs_surface::ParamAxis::U,
            scx_nurbs_surface::ParamAxis::V,
        ]
        .map(|a| n.knot_vector(a).domain());
        // the plan of the net is affine in its parameters
        let at = |u: f64, v: f64| {
            f.surface().point(p2(
                (du.min() + (du.max() - du.min()) * u).clamp(du.min(), du.max()),
                (dv.min() + (dv.max() - dv.min()) * v).clamp(dv.min(), dv.max()),
            ))
        };
        let (o, a, d) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
        let (ax, ay, dx, dy) = (a.x - o.x, a.y - o.y, d.x - o.x, d.y - o.y);
        let det = ax * dy - ay * dx;
        let over = |x: f64, y: f64| {
            let (px, py) = (x - o.x, y - o.y);
            at((px * dy - py * dx) / det, (ax * py - ay * px) / det)
        };
        let far = over(5.0, 5.0);
        println!(
            "C35 line {name} {crown} plan off {:.1e}",
            (far.x - 5.0).hypot(far.y - 5.0)
        );
        let inside = |x: f64, y: f64| {
            let mut odd = false;
            for i in 0..4 {
                let (p, q) = (c[i], c[(i + 1) % 4]);
                if (p.1 > y) != (q.1 > y) && x < p.0 + (q.0 - p.0) * (y - p.1) / (q.1 - p.1) {
                    odd = !odd;
                }
            }
            odd
        };
        let (mut top, mut low) = ((0.0, 0.0, 0.0f64), 0.0f64);
        for i in 0..240 {
            for j in 0..240 {
                let (x, y) = (-10.0 + 0.25 * f64::from(i), -15.0 + 0.25 * f64::from(j));
                if inside(x, y) {
                    let z = over(x, y).z;
                    low = low.min(z);
                    if z > top.2 {
                        top = (x, y, z);
                    }
                }
            }
        }
        println!("C35 line {name} {crown} top {top:?} lowest {low:.4}");
        let mut worst = (0, (0.0, 0.0));
        for i in 0..4 {
            for s in 0..24 {
                let t = (f64::from(s) + 0.37) / 24.0;
                let (p, q) = (c[i], c[(i + 1) % 4]);
                let rim = (p.0 + (q.0 - p.0) * t, p.1 + (q.1 - p.1) * t);
                let on = |w: f64| (top.0 + (rim.0 - top.0) * w, top.1 + (rim.1 - top.1) * w);
                if !(1..100).all(|w| {
                    let p = on(f64::from(w) / 100.0);
                    inside(p.0, p.1)
                }) {
                    continue;
                }
                let z: Vec<f64> = (0..=200)
                    .map(|w| {
                        let p = on(f64::from(w) / 200.0);
                        over(p.0, p.1).z
                    })
                    .collect();
                let bend: Vec<f64> = z.windows(3).map(|w| w[0] - 2.0 * w[1] + w[2]).collect();
                let most = bend.iter().fold(0.0f64, |m, b| m.max(b.abs()));
                let signs: Vec<bool> = bend
                    .iter()
                    .filter(|b| b.abs() > 5e-3 * most)
                    .map(|b| *b > 0.0)
                    .collect();
                let turns = signs.windows(2).filter(|w| w[0] != w[1]).count();
                if turns > worst.0 {
                    worst = (turns, rim);
                }
            }
        }
        println!(
            "C35 line {name} {crown} most bends {} toward {:?}",
            worst.0, worst.1
        );
        let line: Vec<String> = (0..=40)
            .map(|w| {
                let w = f64::from(w) / 40.0;
                let p = (
                    top.0 + (worst.1.0 - top.0) * w,
                    top.1 + (worst.1.1 - top.1) * w,
                );
                format!("{:.4}", over(p.0, p.1).z)
            })
            .collect();
        println!("C35 line {name} {crown} heights {}", line.join(" "));
    }
}
