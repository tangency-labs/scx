// Written for solidcorex. Apache-2.0.
//! PF7143: a body's area is that of its surfaces up to its edges, within the error stated,
//! with how far those edges stand off beside it, where its trims run off the edges: a post on
//! NURBS surfaces cut by a slanted plane.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::print_stdout
)]

use std::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Edge, EdgeShape};
use scx_lab::case::Value;
use scx_lab::run::{Mode, run_mode_body};
use scx_lab::{Point, load};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, powf, sin, tan};
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;

const CONE: &str = include_str!("../cases/slanted_cut.rhai");
const CYLINDER: &str = include_str!("../cases/slanted_cylinder.rhai");

/// The post from `z = 0` to the plane `z = h - t y`: its base's disc of radius `r`, the cut's
/// ellipse and the wall. The wall's area is that of its shadow on `z = 0` over the sine of
/// its lean `a`: the base's circle less the ellipse's shadow. For the cylinder it is `2 pi r h`.
fn truth(kind: &str, h: f64, t: f64) -> f64 {
    let slant = (1.0 + t * t).sqrt();
    if kind == "cylinder" {
        let r = 10.0;
        return PI * r * r + PI * r * r * slant + 2.0 * PI * r * h;
    }
    // rho = r0 - k z and z = h - t y: rho = m + n y, whose shadow is the ellipse of semi-axes
    // m / (1 - n^2) along y and m / sqrt(1 - n^2) along x
    let (r0, a) = (20.0, 20.0_f64.to_radians());
    let k = tan(a);
    let (m, n) = (r0 - k * h, k * t);
    let shadow = PI * m * m / powf(1.0 - n * n, 1.5);
    PI * r0 * r0 + shadow * slant + (PI * r0 * r0 - shadow) / sin(a)
}

/// The cone's area from its base to its cut's edge as stored, worked out from that edge's points
/// alone: the wall's shadow ends at their feet on the cone and the cut's at their feet on the
/// plane. Each shadow is the polygon of 2^13 points an edge and of twice as many, the first
/// order of the chords' miss taken off by the two (no more than 1e-9 is left).
fn up_to_the_stored_cut(body: &Brep, h: f64, t: f64) -> f64 {
    let (r0, a) = (20.0, 20.0_f64.to_radians());
    let (k, c, slant) = (tan(a), cos(a), (1.0 + t * t).sqrt());
    let on_cone = |p: Point3| {
        let rho = scx_num::fmath::hypot(p.x, p.y);
        let foot = rho - (rho - r0 + k * p.z) * c * c;
        (p.x * foot / rho, p.y * foot / rho)
    };
    let on_plane = |p: Point3| (p.x, p.y - (p.z - h + t * p.y) * t / (slant * slant));
    let top = body.faces().find(|f| {
        let lowest = |e: Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8)
                .map(|i| interval.min() + interval.length() * f64::from(i) / 8.0)
                .map(|x| curve.point(x).z)
                .fold(f64::INFINITY, f64::min),
            _ => f64::INFINITY,
        };
        (f.loops().flat_map(|l| l.uses())).all(|u| lowest(u.edge()) > 1.0)
    });
    let shadow = |foot: &dyn Fn(Point3) -> (f64, f64), n: u32| {
        let mut twice = 0.0;
        for u in top.unwrap().loops().flat_map(|l| l.uses()) {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            let at = |i: u32| {
                let x = interval.min() + interval.length() * f64::from(i) / f64::from(n);
                foot(curve.point(x))
            };
            let mut own = 0.0;
            for i in 0..n {
                let ((x0, y0), (x1, y1)) = (at(i), at(i + 1));
                own += x0 * y1 - x1 * y0;
            }
            twice += if u.sense() == Sense::Forward {
                own
            } else {
                -own
            };
        }
        0.5 * twice.abs()
    };
    let settled = |foot: &dyn Fn(Point3) -> (f64, f64)| {
        let (coarse, fine) = (shadow(foot, 1 << 13), shadow(foot, 1 << 14));
        fine + (fine - coarse) / 3.0
    };
    let base = PI * r0 * r0;
    base + settled(&on_plane) * slant + (base - settled(&on_cone)) / sin(a)
}

#[test]
fn a_slanted_cuts_area_holds_its_closed_form() {
    for mode in [Mode::Sample, Mode::Prove] {
        for (kind, case) in [("cylinder", CYLINDER), ("cone", CONE)] {
            for nurbs in ["off", "on"] {
                for (h, t) in [(12.0, 0.3), (15.0, 0.5)] {
                    let text = |v: &str| Value::Text(v.to_string());
                    let at: Point = [
                        ("nurbs", text(nurbs)),
                        ("blend", text("none")),
                        ("h", Value::Num(h)),
                        ("t", Value::Num(t)),
                    ]
                    .into_iter()
                    .map(|(k, v)| (k.to_string(), v))
                    .collect();
                    let (_, body) = run_mode_body(&load(case, &at).unwrap(), mode);
                    let body = body.unwrap();
                    let a = area(
                        &body,
                        RelAccuracy::new(1e-12).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    let miss = a.value - truth(kind, h, t);
                    let stated = format!("stated {:e}, edges off by {:e}", a.error, a.edges);
                    println!("{kind} {nurbs} h {h} t {t}: miss {miss:e}, {stated}");
                    // the stated error is of the area up to the stored edges; the cone twin's cut
                    // edge is traced, and stands off the true section by what `edges` estimates
                    let traced = kind == "cone" && nurbs == "on";
                    let held = a.error + if traced { a.edges } else { 0.0 };
                    assert!(
                        miss.abs() <= held,
                        "{kind} {nurbs} h {h} t {t}: miss {miss:e}, {stated}"
                    );
                    if kind == "cone" {
                        // up to the edge as stored, `error` alone holds it
                        let miss = a.value - up_to_the_stored_cut(&body, h, t);
                        println!("{kind} {nurbs} h {h} t {t}: stored rim {miss:e}, {stated}");
                        assert!(
                            miss.abs() <= a.error + 1e-9,
                            "{nurbs} h {h} t {t}: {miss:e} from the stored rim, {stated}"
                        );
                    }
                }
            }
        }
    }
}
