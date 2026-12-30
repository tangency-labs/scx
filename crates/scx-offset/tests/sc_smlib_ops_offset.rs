// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel tests of an offset, a shell or a draft that scx held no case of (row
//! PF6481; `crates/smlib` `core/offset_tests.rs` and `ops_tests.rs`), judged against closed
//! forms:
//!
//! - a drilled frustum shelled, a hair of its top left beside the drill or none;
//! - a cone's top with a pad whose corner is on its rim, or a hair inside it, shelled;
//! - a plate's side between two profile rounds moved out;
//! - the top beside a round all along a spline outline moved up and down;
//! - a prism's cut tip drafted past where its neighbours meet.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_brep::Brep;
use scx_local::{GapCause, LocalError, LocalRefusal, ReplaceRefusal};
use scx_num::fmath;
use scx_num::vector3d::UnitVec3;
use scx_offset::{Join, OffsetError, draft_faces, offset_faces};
use scx_planar::{Segment, Sense};
use scx_surface::Plane;

use crate::sc_b11::{
    at, cut, cylinder, extrude_xy, face_at, fillet, mm, p2, polygon, rel, shelled, sound, union,
    vol, with_cx,
};

fn cone(r0: f64, r1: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cone(&at([0.0; 3]), [mm(r0), mm(r1)], mm(h), cx))
        .unwrap()
        .body
}

fn moved(b: &Brep, q: [f64; 3], d: f64) -> Result<Brep, OffsetError> {
    let asks = [(face_at(b, q), mm(d))];
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// The area two discs of radii `a` and `b`, their centres `d` apart, share.
fn shared(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        let r = a.min(b);
        return PI * r * r;
    }
    let (x, y) = (
        (d * d + a * a - b * b) / (2.0 * d),
        (d * d + b * b - a * a) / (2.0 * d),
    );
    let part = |r: f64, x: f64| r * r * fmath::acos(x / r) - x * f64::sqrt(r * r - x * x);
    part(a, x) + part(b, y)
}

/// Simpson's rule on `n` (even) panels.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let sum: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + sum + f(b)) * h / 3.0
}

/// SolidCraft's `shell_of_a_drilled_frustum_builds_with_or_without_its_web` (#18802, #22791): a
/// frustum of radii 25 and 10, 50 high, drilled 1.2 at `x` from z = 40 and 1 on its axis from
/// z = 42, shelled 1.2 inward, closed. At x = 8.79998 the drill leaves 0.00002 of the top
/// beside it, at 8.8 it touches the top's rim. The cavity at z is the disc of radius
/// `25 - 0.3 z - 1.2 sqrt(1.09)` for z in [1.2, 48.8], less the disc 2.2 about the axis above
/// 40.8 and the disc 2.4 about the drill above 38.8, which runs out through the wall once the
/// wall is less than `x + 2.4` from the axis.
#[test]
fn a_drilled_frustum_shells_with_a_hair_of_its_top_beside_the_drill_or_none() {
    for x in [8.79998, 8.8] {
        let z = [0.0, 0.0, 1.0];
        let solid = cone(25.0, 10.0, 50.0);
        let drilled = cut(&solid, &cylinder([x, 0.0, 40.0], z, 1.2, 10.0));
        let drilled = cut(&drilled, &cylinder([0.0, 0.0, 42.0], z, 1.0, 8.0));
        assert!(rel(vol(&drilled), 16227.6 * PI) < 1e-9, "x {x}: drilled");
        sound(&format!("x {x}: drilled"), &drilled);
        let wall = |z: f64| 25.0 - 0.3 * z - 1.2 * f64::sqrt(1.09);
        let whole = simpson(|z| PI * wall(z) * wall(z), 1.2, 48.8, 2);
        let out = (wall(0.0) - x - 2.4) / 0.3;
        let drill = simpson(|z| shared(wall(z), 2.4, x), 38.8, out, 2)
            + simpson(|z| shared(wall(z), 2.4, x), out, 48.8, 20_000);
        let want = 16227.6 * PI - (whole - drill - PI * 2.2 * 2.2 * 8.0);
        let hollow = shelled(&drilled, &[], 1.2).unwrap_or_else(|e| panic!("x {x}: {e:?}"));
        sound(&format!("x {x}"), &hollow);
        assert_eq!(solids(&hollow), 1, "x {x}");
        let got = vol(&hollow);
        assert!(rel(got, want) < 1e-8, "x {x}: {got} vs {want}");
    }
}

/// SolidCraft's `a_shell_of_a_face_whose_outline_touches_itself_builds_its_hollow` (#18568,
/// #22791): a cone of radii 3 and 0.5, 10 high, a 0.12 square pad on its top turned 45 degrees,
/// its corner `inset` inside the rim, shelled 0.05 open at the top. The hollow is the cone's
/// inset from z = 0.05 to the open top (the side's slope 1/4, so 0.05 of wall takes
/// `0.05 sqrt(17) / 4` off the radius) and a 0.02 square column up into the pad, 0.07 high.
#[test]
fn a_shell_open_at_a_face_whose_outline_touches_itself_builds_its_hollow() {
    let d = 0.05 * f64::sqrt(1.0625);
    let (a, b, h) = (3.0 - 0.0125 - d, 0.5 - d, 9.95);
    let want = PI * 10.0 / 3.0 * 10.75 + 0.12 * 0.12 * 0.12
        - PI * h / 3.0 * (a * a + a * b + b * b)
        - 0.02 * 0.02 * 0.07;
    for (inset, tol) in [(2e-5, 1e-6), (1e-4, 1e-7)] {
        let (x, h) = (0.5 - inset, 0.06 * f64::sqrt(2.0));
        let diamond = [[x, 0.0], [x - h, h], [x - 2.0 * h, 0.0], [x - h, -h]];
        let padded = union(
            &cone(3.0, 0.5, 10.0),
            &extrude_xy(polygon(&diamond), 10.0, 10.12),
        );
        let hollow = shelled(&padded, &[[0.15, -0.25, 10.0]], 0.05)
            .unwrap_or_else(|e| panic!("inset {inset}: {e:?}"));
        sound(&format!("inset {inset}"), &hollow);
        assert_eq!(solids(&hollow), 1, "inset {inset}");
        let got = vol(&hollow);
        assert!(rel(got, want) < tol, "inset {inset}: {got} vs {want}");
    }
}

/// SolidCraft's `a_side_between_profile_rounds_moves` (#17414): a 100 x 60 x 5 plate extruded
/// from a profile with R2 corners, its long side moved out by `d`, is the 100 x (60 + d) plate
/// with R2 corners.
#[test]
fn a_plates_side_between_two_profile_rounds_moves_out() {
    let (w, h, r) = (100.0, 60.0, 2.0);
    let round = |c: [f64; 2], from: f64| {
        let on = |a: f64| p2(c[0] + r * fmath::cos(a), c[1] + r * fmath::sin(a));
        Segment::arc(
            p2(c[0], c[1]),
            on(from),
            on(from + FRAC_PI_2),
            Sense::Forward,
        )
    };
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let plate = extrude_xy(
        vec![
            line([r, 0.0], [w - r, 0.0]),
            round([w - r, r], -FRAC_PI_2),
            line([w, r], [w, h - r]),
            round([w - r, h - r], 0.0),
            line([w - r, h], [r, h]),
            round([r, h - r], FRAC_PI_2),
            line([0.0, h - r], [0.0, r]),
            round([r, r], PI),
        ],
        0.0,
        5.0,
    );
    for d in [80.0, 1.0] {
        let b = moved(&plate, [55.0, 0.0, 2.5], d).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        sound(&format!("d {d}"), &b);
        let want = (w * (h + d) - 4.0 * (4.0 - PI)) * 5.0;
        assert_eq!(b.faces().count(), 10, "d {d}");
        assert!(rel(vol(&b), want) < 1e-9, "d {d}: {} vs {want}", vol(&b));
    }
}

/// The Bezier pieces of the clamped uniform cubic of control points `c`, by its polar form.
fn cubic_pieces(c: &[[f64; 2]]) -> Vec<Segment> {
    let spans = c.len() - 3;
    let knot = |i: usize| (i.max(3) - 3).min(spans) as f64;
    // the polar form at (a, b, t) on the span from knot(k) to knot(k + 1)
    let polar = |k: usize, u: [f64; 3]| {
        let mut p: Vec<[f64; 2]> = (k - 3..=k).map(|i| c[i]).collect();
        for (r, t) in (1..=3).zip(u) {
            for j in (r..=3).rev() {
                let i = k - 3 + j;
                let s = (t - knot(i)) / (knot(i + 4 - r) - knot(i));
                p[j] = [0, 1].map(|x| (1.0 - s) * p[j - 1][x] + s * p[j][x]);
            }
        }
        p2(p[3][0], p[3][1])
    };
    (3..3 + spans)
        .map(|k| {
            let (a, b) = (knot(k), knot(k + 1));
            Segment::cubic(
                polar(k, [a, a, a]),
                polar(k, [a, a, b]),
                polar(k, [a, b, b]),
                polar(k, [b, b, b]),
            )
        })
        .collect()
}

/// SolidCraft's `offset_face_beside_a_round_all_round_a_spline_outline_moves_the_round` (#18575):
/// a closed spline outline extruded 25, its top edge rounded 1.6 all round, its top moved up 10
/// or down 2. The round follows, so the body is the outline's section by the new height less
/// what the round took before.
#[test]
fn the_top_beside_a_round_along_a_spline_outline_moves_with_its_round() {
    let c = [
        [30.0, 0.0],
        [30.0, 14.0],
        [12.0, 22.0],
        [-12.0, 22.0],
        [-30.0, 14.0],
        [-30.0, -14.0],
        [-12.0, -22.0],
        [12.0, -22.0],
        [30.0, -14.0],
        [30.0, 0.0],
    ];
    let outline = cubic_pieces(&c);
    let picks: Vec<[f64; 3]> = outline
        .iter()
        .map(|s| match s {
            Segment::Cubic { start, .. } => [start.x, start.y, 25.0],
            other => panic!("{other:?}"),
        })
        .collect();
    let joins = [vec![true; outline.len()]];
    let plain = with_cx(|cx| {
        let region = scx_planar::Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(25.0));
        scx_make::extrude_joined(&region, &joins, &at([0.0; 3]), span, cx)
    })
    .unwrap()
    .body;
    let section = vol(&plain) / 25.0;
    let rounded = fillet(&plain, &picks[1..2], 1.6);
    let round = vol(&plain) - vol(&rounded);
    // the spandrel (1 - pi / 4) 1.6^2 along the outline, about 158 round
    let along = round / ((1.0 - FRAC_PI_4) * 1.6 * 1.6);
    assert!((along - 158.0).abs() < 10.0, "{along}");
    for (d, height) in [(10.0, 35.0), (-2.0, 23.0)] {
        let b = moved(&rounded, [0.0, 0.0, 25.0], d).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        sound(&format!("d {d}"), &b);
        let want = section * height - round;
        assert!(rel(vol(&b), want) < 1e-7, "d {d}: {} vs {want}", vol(&b));
        assert_eq!(b.faces().count(), rounded.faces().count(), "d {d}");
    }
}

/// SolidCraft's `a_draft_past_the_neighbours_meeting_is_refused_as_an_edge_that_vanishes`
/// (#13989): the tip cut off a triangular prism 2 short of where its sides meet, drafted 2
/// degrees about a plane 100 below. Out, the face moves `100 tan 2 = 3.49` at its foot, past
/// where its neighbours meet, and has nothing left: refused. In, it is `(100 + z) tan 2` lower
/// at z, where the prism is `20 - y` wide.
#[test]
fn a_draft_past_where_the_neighbours_meet_is_refused() {
    let prism = extrude_xy(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [11.0, 18.0], [9.0, 18.0]]),
        0.0,
        10.0,
    );
    let tip = [face_at(&prism, [10.0, 18.0, 5.0])];
    let low = at([0.0, 0.0, -100.0]);
    let draft = |angle: f64| {
        with_cx(|cx| {
            draft_faces(
                &prism,
                &tip,
                &Plane::new(low),
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(angle),
                cx,
            )
        })
    };
    let angle = 2f64.to_radians();
    let out = draft(-angle).unwrap_err();
    let OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
        ReplaceRefusal::GapDoesNotClose {
            cause: GapCause::EdgeVanishes { edge },
            ..
        },
    ))) = out
    else {
        panic!("{out:?}");
    };
    // The edge that goes is one the drafted end shares: a short one across, at y = 18.
    let gone = prism.edge(edge).unwrap();
    assert!((gone.start().point().y - 18.0).abs() < 1e-9);
    assert!((gone.end().point().y - 18.0).abs() < 1e-9);
    let b = draft(angle).unwrap().body;
    sound("in", &b);
    assert_eq!(b.faces().count(), 6);
    let want = simpson(
        |z| {
            let y = 18.0 - (100.0 + z) * fmath::tan(angle);
            20.0 * y - 0.5 * y * y
        },
        0.0,
        10.0,
        2,
    );
    assert!(rel(vol(&b), want) < 1e-10, "{} vs {want}", vol(&b));
}
