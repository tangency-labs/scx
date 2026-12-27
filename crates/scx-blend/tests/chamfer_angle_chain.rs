// Written for solidcorex. Apache-2.0.
//! A chamfer of a distance and an angle along a chain whose faces meet at changing wedges (row
//! `PF9077`, the pin's #37347): the distance along its face and the angle to it hold at every
//! station, so at a wedge `w` between flat faces the other foot stands `d sin a / sin(w + a)` from
//! the edge and the chamfer takes `d^2 sin a sin w / (2 sin(w + a))` by the mm.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Chamfer, InsertError, Size};
use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_planar::{Segment, Sense};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::b4::{Side, chamfer_sides_of, first_face};
use crate::sc::{
    self, block, chain, common, cut, edge_at, extrude_in, extrude_xy, frame, line, mm, p2, polygon,
    sound, vol, with_cx,
};

/// The pocket's half widths and corner radius, square to its axis.
const HALF: [f64; 2] = [7.0, 6.0];
const CORNER: f64 = 2.5;

/// What the chamfer takes by the mm at the wedge `w` between flat faces.
fn section(d: f64, a: f64, w: f64) -> f64 {
    d * d * fmath::sin(a) * fmath::sin(w) / (2.0 * fmath::sin(w + a))
}

/// How much `made` holds of the box at `lo` past what `before` does.
fn gained(before: &Brep, made: &Brep, lo: [f64; 3], size: [f64; 3]) -> f64 {
    let t = block(lo, size);
    vol(&common(made, &t)) - vol(&common(before, &t))
}

/// A slab over the plane `z = 0`, 14 thick, with a pocket of rounded rectangular section cut
/// through it at the slant `q` along +Y, or the slab's part inside that section (`boss`).
fn slanted(q: f64, boss: bool) -> Brep {
    let [hx, hy] = HALF;
    let (ix, iy) = (hx - CORNER, hy - CORNER);
    let arc = |c: [f64; 2], from: f64| {
        let at = |t: f64| {
            let (s, k) = fmath::sin_cos(t.to_radians());
            p2(c[0] + CORNER * k, c[1] + CORNER * s)
        };
        Segment::Arc {
            centre: p2(c[0], c[1]),
            start: at(from),
            end: at(from + 90.0),
            sense: Sense::Forward,
        }
    };
    let profile = vec![
        line([hx, -iy], [hx, iy]),
        arc([ix, iy], 0.0),
        line([ix, hy], [-ix, hy]),
        arc([-ix, iy], 90.0),
        line([-hx, iy], [-hx, -iy]),
        arc([-ix, -iy], 180.0),
        line([-ix, -hy], [ix, -hy]),
        arc([ix, -iy], 270.0),
    ];
    let (s, c) = fmath::sin_cos(q);
    let along = frame([0.0, -15.0 * s, -15.0 * c], [0.0, s, c], [1.0, 0.0, 0.0]);
    let tool = extrude_in(&along, profile, vec![], 0.0, 60.0);
    let slab = block([-30.0, -30.0, 0.0], [60.0, 60.0, 14.0]);
    if boss {
        common(&slab, &tool)
    } else {
        cut(&slab, &tool)
    }
}

/// What the chamfer round the mouth of [`slanted`]'s pocket takes, its distance on the slab's
/// face, integrated on its own from the definition: at each point of the mouth, in the plane
/// square to it, the part between the wall and the line from `d` out on the face at the angle
/// `a`, each strip as long as the mouth's offset there.
fn mouth(q: f64, d: f64, a: f64) -> f64 {
    let [hx, hy] = HALF;
    let (ix, iy) = (hx - CORNER, hy - CORNER);
    let (sq, cq) = fmath::sin_cos(q);
    // outside the pocket at height `z`
    let outside = |x: f64, y: f64, z: f64| {
        let v = y * cq - z * sq;
        let (gx, gy) = ((x.abs() - ix).max(0.0), (v.abs() - iy).max(0.0));
        let deep = (x.abs() - ix).max(v.abs() - iy).min(0.0);
        fmath::hypot(gx, gy) + deep > CORNER
    };
    // the far foot is deepest on the flat wall of the widest wedge
    let deepest = 1.1 * d * fmath::sin(a) * cq / fmath::sin(FRAC_PI_2 + q + a);
    // the strip from the wall to the line at the point `p` of the mouth, `n` out, bend `k`
    let strip = |p: [f64; 2], n: [f64; 2], k: f64| {
        let wall = |z: f64| {
            let (mut lo, mut hi) = (-3.0, 3.0);
            for _ in 0..60 {
                let r = 0.5 * (lo + hi);
                if outside(p[0] + r * n[0], p[1] + r * n[1], z) {
                    hi = r;
                } else {
                    lo = r;
                }
            }
            0.5 * (lo + hi)
        };
        let ray = |z: f64| d - z * fmath::cos(a) / fmath::sin(a);
        // where the line meets the wall
        let (mut lo, mut hi) = (0.0, deepest);
        for _ in 0..60 {
            let z = 0.5 * (lo + hi);
            if ray(z) > wall(z) {
                lo = z;
            } else {
                hi = z;
            }
        }
        let long = |r: f64| r + 0.5 * k * r * r;
        let n = 64;
        let step = hi / f64::from(n);
        (0..n)
            .map(|i| (f64::from(i) + 0.5) * step)
            .map(|z| (long(ray(z)) - long(wall(z))) * step)
            .sum::<f64>()
    };
    // one quarter of each kind of side, both senses of Y, and the four corners
    let mut out = 0.0;
    for up in [1.0, -1.0] {
        out += 2.0 * ix * strip([0.0, up * hy / cq], [0.0, up], 0.0);
        out += 2.0 * (iy / cq) * strip([hx, 0.0], [1.0, 0.0], 0.0);
        let n = 400;
        let step = FRAC_PI_2 / f64::from(n);
        for i in 0..n {
            let (s, c) = fmath::sin_cos((f64::from(i) + 0.5) * step);
            let (rx, ry) = (CORNER, CORNER / cq);
            let speed = fmath::hypot(rx * s, ry * c);
            let p = [ix + rx * c, up * (iy / cq + ry * s)];
            let normal = [ry * c / speed, up * rx * s / speed];
            let bend = rx * ry / (speed * speed * speed);
            out += 2.0 * speed * step * strip(p, normal, bend);
        }
    }
    out
}

/// `edges` chamfered `d` along the face of each that faces `towards` more, kept on one side of the
/// chain, at the angle `a` to it.
fn angled_along(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    a: f64,
    towards: [f64; 3],
) -> Result<Brep, InsertError> {
    let [x, y, z] = towards;
    let leans: Vec<_> = edges
        .iter()
        .map(|&e| {
            let to = Vec3::new(x, y, z);
            let pair =
                scx_blend::edge_faces_along(b, e, to, &mut Budget::unlimited(), &Stop::new());
            (e, pair.unwrap())
        })
        .collect();
    let sides = scx_blend::sides_kept_along_chains(b, &leans).unwrap();
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(sides)
        .map(|(&e, along)| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(d),
                angle: a,
                along,
            }),
            section: Section::Chord,
        })
        .collect();
    with_cx(|cx| scx_blend::blend(b, &asks, cx).map(|done| done.done.body))
}

/// Whether [`chamfer_sides_of`] measures unflipped from the slab's face at the mouth.
fn on_slab(b: &Brep, edges: &[EdgeId]) -> bool {
    let e = *edges.first().unwrap();
    let (first, _) = first_face(b, e);
    match b.face(first).unwrap().surface() {
        Surface::Plane(p) => p.frame().z().dot(Vec3::new(0.0, 0.0, 1.0)).abs() > 0.999,
        _ => false,
    }
}

/// The mouth of a slanted pocket, and the foot of a slanted boss: four flat walls at three
/// wedges, the corners between them at every wedge from one to the next.
#[test]
fn an_angle_holds_round_a_slanted_pocket_s_mouth() {
    for (q, a, d, boss) in [
        (10.0_f64, 45.0_f64, 0.4_f64, false),
        (30.0, 40.0, 0.4, false),
        (30.0, 40.0, 0.4, true),
        (30.0, 30.0, 0.4, false),
        (30.0, 25.0, 0.4, false),
        (36.0, 10.0, 0.4, false),
        (30.0, 30.0, 0.4, true),
        (30.0, 29.5, 0.4, false),
        (30.0, 25.0, 0.4, true),
        (30.0, 30.0, 0.02, false),
        (30.0, 25.0, 0.02, true),
        // the widest wedge leaves the angle 2 degrees: the far foot is 23 times the distance off
        (35.4, 52.6, 0.1, false),
        (40.0, 45.0, 0.2, true),
    ] {
        let (slant, angle) = (q.to_radians(), a.to_radians());
        let body = slanted(slant, boss);
        let edges = chain(&body, &[edge_at(&body, [HALF[0], 0.0, 0.0])]);
        assert_eq!(edges.len(), 8);
        for flip in [false, true] {
            let what = format!("slant {q} angle {a} d {d} boss {boss} flip {flip}");
            let made = chamfer_sides_of(&body, &edges, d, Side::Angle(angle), flip)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&what, &made);
            let far = HALF[1] / fmath::cos(slant);
            let lean = if boss { -slant } else { slant };
            for (lo, size, long, wedge) in [
                (
                    [-2.0, far - 4.0, 0.0],
                    [4.0, 10.0, 5.0],
                    4.0,
                    FRAC_PI_2 - lean,
                ),
                (
                    [-2.0, -far - 6.0, 0.0],
                    [4.0, 10.0, 5.0],
                    4.0,
                    FRAC_PI_2 + lean,
                ),
                ([HALF[0] - 3.0, -1.0, 0.0], [6.0, 2.0, 5.0], 2.0, FRAC_PI_2),
                ([-HALF[0] - 3.0, -1.0, 0.0], [6.0, 2.0, 5.0], 2.0, FRAC_PI_2),
            ] {
                let want = -long * section(d, angle, wedge);
                let got = gained(&body, &made, lo, size);
                assert!((got / want - 1.0).abs() < 1e-5, "{what}: {got} for {want}");
            }
            // the integral is of the distance along the slab, whose face is flat
            if !boss && on_slab(&body, &edges) != flip {
                let (taken, want) = (vol(&body) - vol(&made), mouth(slant, d, angle));
                assert!(
                    (taken / want - 1.0).abs() < 3e-5,
                    "{what}: {taken} for {want}"
                );
            }
        }
    }
}

/// A line that misses the wall is no chamfer: at a slant and an angle of 42 degrees it is 6 degrees
/// off the steepest flat wall and meets it 5.7 mm down, but round the corners beside that wall
/// (50 and 60 degrees round, stepped along the line on its own) it passes the cylinder by 0.1 mm.
#[test]
fn an_angle_whose_line_misses_the_wall_is_refused() {
    let slant = 42.0_f64.to_radians();
    let body = slanted(slant, false);
    let edges = chain(&body, &[edge_at(&body, [HALF[0], 0.0, 0.0])]);
    let flip = !on_slab(&body, &edges);
    let made = chamfer_sides_of(&body, &edges, 0.8, Side::Angle(slant), flip);
    assert!(matches!(made, Err(InsertError::Plan(_))), "{made:?}");
}

/// A bar with one long edge of its top rounded off by a spline, its end cut at a lean and the
/// edge round that end rounded first: the chain turns from the top's straight edge down the
/// leaning end's upright, whose wedge is a right angle and the lean.
#[test]
fn an_angle_holds_into_a_leaning_end() {
    let f = frame([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let bend = |a: [f64; 2], m: [f64; 2], b: [f64; 2]| Segment::Cubic {
        start: p2(a[0], a[1]),
        c1: p2((a[0] + 2.0 * m[0]) / 3.0, (a[1] + 2.0 * m[1]) / 3.0),
        c2: p2((b[0] + 2.0 * m[0]) / 3.0, (b[1] + 2.0 * m[1]) / 3.0),
        end: p2(b[0], b[1]),
    };
    let flat = [0.7925, 8.0];
    for lean in [-3.0_f64, 0.0, 0.5, 3.0, 8.0] {
        let t = fmath::tan(lean.to_radians());
        let bar = extrude_in(
            &f,
            vec![
                line([-8.0, 0.0], [8.0, 0.0]),
                line([8.0, 0.0], [8.0, 11.0]),
                bend([8.0, 11.0], [5.271, 8.0], flat),
                line(flat, [-8.0, 8.0]),
                line([-8.0, 8.0], [-8.0, 0.0]),
            ],
            vec![],
            0.0,
            40.0,
        );
        let end = polygon(&[
            [-30.0 * t, -30.0],
            [60.0, -30.0],
            [60.0, 30.0],
            [30.0 * t, 30.0],
        ]);
        let body = cut(&bar, &extrude_xy(end, vec![], -5.0, 35.0));
        let top = chain(&body, &[edge_at(&body, [-3.644_875 * t, -3.644_875, 8.0])]);
        let body = sc::round(&body, &top, 2.0).unwrap();
        let edges = chain(&body, &[edge_at(&body, [-10.0, -8.0, 8.0])]);
        let (d, a) = (0.4, PI / 6.0);
        for flip in [false, true] {
            let what = format!("lean {lean} flip {flip}");
            let made = angled_along(
                &body,
                &edges,
                d,
                a,
                if flip {
                    [0.0, -1.0, 0.0]
                } else {
                    [0.0, 0.0, 1.0]
                },
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&what, &made);
            let along = gained(&body, &made, [-15.0, -9.0, 6.0], [10.0, 3.0, 3.0]);
            let up = gained(&body, &made, [-6.0, -9.0, 1.0], [12.0, 3.0, 4.0]);
            for (got, long, wedge) in [
                (along, 10.0, FRAC_PI_2),
                (up, 4.0, FRAC_PI_2 + lean.to_radians()),
            ] {
                let want = -long * section(d, a, wedge);
                assert!((got / want - 1.0).abs() < 1e-5, "{what}: {got} for {want}");
            }
        }
    }
}
