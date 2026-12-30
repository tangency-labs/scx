// Written for solidcorex. Apache-2.0.
//! A block's top moved with its rim's rounds, which end on ball corners (solidcore's #3755 by
//! #33597; row PF7800): the upright edges rounded 12 and the rim rounded alike, or nearly alike.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_num::fmath::{cos, sin};
use scx_num::vector3d::UnitVec3;
use scx_offset::draft_faces;
use scx_surface::Plane;
use scx_surface::blend::Section;

use crate::sc_b12::{
    at, block, chain, counts, edge_at, edges_at, extrude_in, face_at, fillet, frame, mm, offset_at,
    polygon, rel, vol, with_cx,
};

/// A block 42 x 44 x 40 with its upright edges rounded 12 and its rim `r`.
fn rounded(r: f64) -> Brep {
    let b = block([0.0; 3], [42.0, 44.0, 40.0]);
    let upright = [[0.0, 0.0], [42.0, 0.0], [0.0, 44.0], [42.0, 44.0]].map(|[x, y]| [x, y, 20.0]);
    let b = fillet(&b, &upright, 12.0);
    let ask = BlendAsk {
        edges: chain(&b, &edges_at(&b, &[[21.0, 0.0, 40.0]])),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// Only the prism part grows: by the rounded rectangle's area, `42 44 - (4 - pi) 12^2`, times the
/// move.
#[test]
fn a_rim_with_ball_corners_follows_the_moved_top() {
    let area = 42.0 * 44.0 - (4.0 - PI) * 144.0;
    let mut wrong = Vec::new();
    for r in [12.0, 11.9] {
        let b = rounded(r);
        for by in [22.0, -5.0] {
            let want = vol(&b) + by * area;
            let made = match offset_at(&b, &[([21.0, 22.0, 40.0], by)]) {
                Ok(b) => b,
                Err(e) => {
                    wrong.push(format!("rim {r} by {by}: {e:?}"));
                    continue;
                }
            };
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
            let clean = report.is_clean() && report.class == Class::Solid;
            let faces = (counts(&made)[0], counts(&b)[0]);
            if !clean || rel(vol(&made), want) > 1e-9 || faces.0 != faces.1 {
                wrong.push(format!(
                    "rim {r} by {by}: {} for {want}, faces {faces:?}, {report:?}",
                    vol(&made)
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A wall of the same block moved: its two upright rounds, its rim round and the two balls between
/// them go with it. The body grows by the wall's outline, two of its corners rounded, times the
/// move.
#[test]
fn a_wall_between_ball_corners_moves_with_its_rounds() {
    let b = rounded(12.0);
    let outline = 44.0 * 40.0 - (2.0 - PI / 2.0) * 144.0;
    let mut wrong = Vec::new();
    for by in [6.0, -5.0] {
        let want = vol(&b) + by * outline;
        match offset_at(&b, &[([42.0, 22.0, 14.0], by)]) {
            Err(e) => wrong.push(format!("by {by}: {e:?}")),
            Ok(made) => {
                let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
                let clean = report.is_clean() && report.class == Class::Solid;
                if !clean || rel(vol(&made), want) > 1e-9 || counts(&made) != counts(&b) {
                    wrong.push(format!("by {by}: {} for {want}, {report:?}", vol(&made)));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `b` with every edge at its point rounded by its radius, in one blend.
fn each(b: &Brep, asks: &[([f64; 3], f64)]) -> Brep {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&(p, r)| BlendAsk {
            edges: vec![edge_at(b, p)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// `b` with every face its NURBS image.
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// What `(1 - pi / 4) r^2` a round takes off a square edge's section.
fn spandrel(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

/// What is wrong with `made` as a clean solid of volume `want` and `faces` faces.
fn off(made: &Brep, want: f64, faces: usize) -> Option<String> {
    let report = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
    let clean = report.is_clean() && report.class == Class::Solid;
    (!clean || rel(vol(made), want) > 1e-9 || counts(made)[0] != faces).then(|| {
        format!(
            "{} for {want}, {} faces for {faces}, {report:?}",
            vol(made),
            counts(made)[0]
        )
    })
}

/// `b` with its face at `at` moved `d`, against `want`: what is wrong. A refusal is wrong only
/// where the move `must` build.
fn moves(b: &Brep, at: [f64; 3], d: f64, want: f64, must: bool) -> Option<String> {
    match offset_at(b, &[(at, d)]) {
        Ok(made) => off(&made, want, counts(b)[0]),
        Err(e) => must.then(|| format!("{e:?}")),
    }
}

/// A 10 cube with the upright edge of one corner rounded `up` and the top's two `x` and `y`.
fn corner([up, x, y]: [f64; 3]) -> Brep {
    each(
        &block([0.0; 3], [10.0; 3]),
        &[
            ([10.0, 0.0, 5.0], up),
            ([5.0, 0.0, 10.0], x),
            ([10.0, 5.0, 10.0], y),
        ],
    )
}

/// Below the corner's rounds the section is the square less the upright round's corner.
fn corner_moves(b: &Brep, up: f64, d: f64, must: bool) -> Option<String> {
    let want = vol(b) + d * (100.0 - spandrel(up));
    moves(b, [2.0, 8.0, 10.0], d, want, must)
}

/// The top's two rounds of one size, smaller than the upright one's: they run on round it,
/// `pi / 2 (R A - M)`, `A` their section and `M = (5/6 - pi/4) r^3` that section's moment about its
/// outer side.
#[test]
fn a_corner_of_two_sizes_follows_the_moved_top() {
    for (up, r) in [(3.0, 2.0), (2.0, 1.0)] {
        let m = (5.0 / 6.0 - PI / 4.0) * r * r * r;
        let form = 1000.0
            - 10.0 * spandrel(up)
            - 2.0 * (10.0 - up) * spandrel(r)
            - PI / 2.0 * (up * spandrel(r) - m);
        let b = corner([up, r, r]);
        assert!(rel(vol(&b), form) < 1e-9, "{up} {r}: {}", vol(&b));
        for d in [2.0, -2.0] {
            let wrong = corner_moves(&b, up, d, true);
            assert!(wrong.is_none(), "{up} {r} by {d}: {wrong:?}");
        }
    }
}

/// An upright round smaller than one of the top's: solidcore refuses these moves. A body made is
/// the right one; the corner is never lost.
#[test]
fn a_corner_whose_upright_round_is_not_the_largest_is_right_or_refused() {
    for sizes in [[2.0, 3.0, 3.0], [3.0, 2.0, 1.0]] {
        let b = corner(sizes);
        for d in [2.0, -2.0] {
            let wrong = corner_moves(&b, sizes[0], d, false);
            assert!(wrong.is_none(), "{sizes:?} by {d}: {wrong:?}");
        }
    }
}

/// The same corners with every face a net: right or refused.
#[test]
fn a_ball_corner_on_nets_is_right_or_refused() {
    for sizes in [[2.0, 2.0, 2.0], [3.0, 2.0, 2.0]] {
        let b = nets(&corner(sizes));
        let wrong = corner_moves(&b, sizes[0], 2.0, false);
        assert!(wrong.is_none(), "{sizes:?}: {wrong:?}");
    }
}

/// Three rounds of 2 where two upright walls meet at another angle than a square one, the block
/// standing upright or turned in space: the ball touches both walls and the top. The section below
/// it is the outline less `r^2 (cot(a / 2) - (pi - a) / 2)` at the corner of angle `a`.
#[test]
fn a_ball_between_leaning_walls_follows_the_moved_top() {
    let r = 2.0_f64;
    let mut wrong = Vec::new();
    for degrees in [60.0_f64, 110.0] {
        let a = degrees.to_radians();
        let (s, c) = (sin(a), cos(a));
        let pts = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0 + 15.0 * c, 15.0 * s],
            [15.0 * c, 15.0 * s],
        ];
        let area = 20.0 * 15.0 * s - r * r * ((1.0 + c) / s - (PI - a) / 2.0);
        for (place, f) in [
            ("upright", at([0.0; 3])),
            (
                "turned",
                frame(
                    [3.0, -7.0, 11.0],
                    [0.28, 0.576, 0.768],
                    [0.96, -0.168, -0.224],
                ),
            ),
        ] {
            let put = |[x, y, z]: [f64; 3]| {
                let p = f.origin() + f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z;
                [p.x, p.y, p.z]
            };
            let b = extrude_in(&f, polygon(&pts), Vec::new(), 0.0, 12.0);
            let edges = [
                put([0.0, 0.0, 6.0]),
                put([10.0, 0.0, 12.0]),
                put([7.5 * c, 7.5 * s, 12.0]),
            ];
            let b = fillet(&b, &edges, r);
            for d in [2.5, -2.5] {
                let q = put([10.0 + 7.5 * c, 7.5 * s, 12.0]);
                let what = moves(&b, q, d, vol(&b) + d * area, true);
                wrong.extend(what.map(|e| format!("{degrees} {place} by {d}: {e}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A wall drafted beside a ball corner takes the rounds with it as a body rounded after the draft
/// has them, or the draft is refused; the ball is never lost.
#[test]
fn a_draft_beside_a_ball_corner_is_right_or_refused() {
    let base = block([0.0; 3], [10.0; 3]);
    let round = |b: &Brep, lean: f64| {
        fillet(
            b,
            &[
                [10.0 - 5.0 * lean, 0.0, 5.0],
                [5.0, 0.0, 10.0],
                [10.0 - 10.0 * lean, 5.0, 10.0],
            ],
            2.0,
        )
    };
    let n = Plane::new(at([0.0; 3]));
    let draft = |b: &Brep, degrees: f64| {
        let f = face_at(b, [10.0, 6.0, 4.0]);
        with_cx(|cx| {
            draft_faces(
                b,
                &[f],
                &n,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(degrees.to_radians()),
                cx,
            )
        })
        .map(|d| d.body)
    };
    let mut wrong = Vec::new();
    for degrees in [3.0_f64, -3.0] {
        let sharp = draft(&base, degrees).unwrap();
        // the wall leans in or out by the angle, whichever way the draft counts it
        let lean = (1000.0 - vol(&sharp)) / 500.0;
        let want = vol(&round(&sharp, lean));
        let b = round(&base, 0.0);
        if let Ok(made) = draft(&b, degrees) {
            wrong.extend(off(&made, want, counts(&b)[0]).map(|e| format!("{degrees}: {e}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
