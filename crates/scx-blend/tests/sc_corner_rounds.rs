// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of rounds meeting at corners, one after another and together (row
//! `PF3018`, batch B4; SolidCraft `crates/kernel-solidcore/src/blend_corner.rs` at
//! 3ca17ff6e4), restated on scx's blend: SolidCraft's `fillet` is a round of the picked
//! edges with mitred turns ([`fillet_turn`] with [`TurnChoice::Mitre`]), its `fillet_radii`
//! one radius per edge, and its `tangent_chain` the chain walk of [`chain`]. Every truth is
//! SolidCraft's closed form or its exact strips ([`strips`]), the body checked at
//! [`Scope::Full`](scx_check::Scope::Full). SolidCraft's history (`history().is_some()`,
//! rebased across later fillets) is its own record, not the kernel's. So is its record of the
//! rounds that made a body: a later round reaching a corner where earlier rounds meet in a
//! mitre is, in SolidCraft, one blend of the body before them with all their edges, each
//! feature's turn choice and place in time kept ([`later_round`], rows `PF3044`, `PF3046`,
//! `PF3047`). Where the blend of the body as it is makes the same body (the sphere corner of
//! equal rounds, a smaller upright on the bottom rounds) the test keeps that blend: it is the
//! kernel's own answer to the same question. Where it cannot (a larger round than the ones it
//! meets, whose ball cannot roll on onto them, or an upright that leaves the mitre's seam
//! sharp) the test asks what SolidCraft asks.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use crate::sc::b4::base::{block, chain, cut, faces, full_clean, p3, plane_xy, vol};
use crate::sc::b4::{
    fillet_radii, fillet_turn, inside, kink, later_round, on_face, outside, pick, strips,
};
use scx_blend::{BlendOptions, Blended, TakenWhole, TurnChoice};
use scx_brep::Brep;
use scx_brep::Entity;
use scx_brep::op::{NotHonoured, Warning, WarningKind};
use scx_num::vector3d::Point3;

/// SolidCraft's `fillet`: mitred turns.
fn fillet(b: &Brep, picks: &[Point3], r: f64) -> Result<Brep, scx_blend::InsertError> {
    fillet_turn(b, picks, r, TurnChoice::Mitre)
}

/// SolidCraft's `fillet` of the edges `edges`, mitred.
fn fillet_edges(b: &Brep, edges: Vec<scx_brep::EdgeId>, r: f64) -> Brep {
    crate::sc::b4::blend_turn(
        b,
        &[crate::sc::b4::base::round_ask(edges, r)],
        TurnChoice::Mitre,
    )
    .unwrap()
    .done
    .body
}

/// The 20 mm cube and the three edges at its corner (20, 0, 20): `a` along y, `b` along x,
/// `c` up.
fn setup() -> (Brep, Point3, Point3, Point3) {
    (
        block([0.0; 3], [20.0; 3]),
        p3(20.0, 10.0, 20.0),
        p3(10.0, 0.0, 20.0),
        p3(20.0, 0.0, 10.0),
    )
}

/// The 25 x 25 x 10 box with its bottom edges rounded R2 (mitred at its corners), the box,
/// its bottom picks and the vertical edge at (25, 0).
fn bottom_rounded() -> (Brep, Brep, [Point3; 4], Point3) {
    let b = block([0.0; 3], [25.0, 25.0, 10.0]);
    let bottom = [
        p3(12.5, 0.0, 0.0),
        p3(25.0, 12.5, 0.0),
        p3(12.5, 25.0, 0.0),
        p3(0.0, 12.5, 0.0),
    ];
    let rounded = fillet(&b, &bottom, 2.0).unwrap();
    (b, rounded, bottom, p3(25.0, 0.0, 6.0))
}

/// The seam where the two bottom rounds at the corner (25, 0) meet: the edge of `rounded`
/// lying in the bisector plane `x + y = 25`, below the rounds' top, picked at its middle
/// (SolidCraft picks it at its recorded point (24.2873, 0.7127, 0.4827)).
fn bottom_seam(rounded: &Brep) -> Point3 {
    let mut found = None;
    for e in rounded.edges() {
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let ends = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        if ends
            .iter()
            .all(|q| (q.x + q.y - 25.0).abs() < 1e-6 && q.z < 2.0 + 1e-6 && q.x > 20.0)
            && (ends[0] - ends[2]).length() > 1e-3
        {
            found = Some(ends[1]);
        }
    }
    found.expect("the bottom rounds' seam at (25, 0)")
}

/// SolidCraft `blend_corner.rs::issue1557_vertical_after_bottom_rounds`: the vertical edge
/// at a corner whose bottom edges are rounded R2, alone or with the rounds' seam, with its
/// tangent chain (as the Fillet feature asks), gives the body all five rounds make together.
#[test]
fn issue1557_vertical_after_bottom_rounds() {
    let (b, rounded, bottom, vertical) = bottom_rounded();
    let seam = bottom_seam(&rounded);
    let mut together = bottom.to_vec();
    together.push(vertical);
    let reference = fillet(&b, &together, 2.0).unwrap();
    full_clean(&reference, "reference");
    for picks in [vec![vertical], vec![vertical, seam], vec![seam, vertical]] {
        let result = fillet_edges(&rounded, chain(&rounded, &picks), 2.0);
        full_clean(&result, "after");
        assert_eq!(faces(&result), faces(&reference), "{picks:?}");
        assert!(
            (vol(&result) - vol(&reference)).abs() < 0.05,
            "{picks:?}: {} vs {}",
            vol(&result),
            vol(&reference)
        );
        assert!(outside(&result, p3(24.9, 0.1, 5.0)));
        assert!(inside(&result, p3(24.0, 1.0, 5.0)));
    }
}

/// SolidCraft `blend_corner.rs::issue1557_connected_rounds_keep_their_radii`: the vertical
/// edge rounded after the bottom rounds, at another radius, is the body all five make
/// together with their own radii; the bottom rounds keep R2 away from the corner. A round's
/// tangent boundary is no sharp edge to round, and the seam with another radius than the
/// vertical's is refused; the seam alone is rounded, as in the pin. The pin's R3 is [`issue1557_connected_r3_keeps_its_radius`].
#[test]
fn issue1557_connected_rounds_keep_their_radii() {
    let (b, rounded, bottom, vertical) = bottom_rounded();
    let seam = bottom_seam(&rounded);
    for radius in [0.5, 1.0] {
        let mut together: Vec<(Point3, f64)> = bottom.iter().map(|p| (*p, 2.0)).collect();
        together.push((vertical, radius));
        let reference = fillet_radii(&b, &together).unwrap();
        let result = fillet(&rounded, &[seam, vertical], radius).unwrap();
        full_clean(&result, "after");
        assert!(
            (vol(&result) - vol(&reference)).abs() < 0.05,
            "radius {radius}: {} vs {}",
            vol(&result),
            vol(&reference)
        );
        assert!(outside(&result, p3(12.5, 0.5, 0.5)), "radius {radius}");
        assert!(inside(&result, p3(12.5, 1.0, 1.0)), "radius {radius}");
    }
    // the R2 round's tangent boundary on the front face
    assert!(fillet(&rounded, &[p3(12.5, 0.0, 2.0)], 1.0).is_err());
    assert!(fillet_radii(&rounded, &[(vertical, 1.0), (seam, 2.0)]).is_err());
    // the seam alone: a ball as wide as the rounds stands still in their corner, and takes off the room
    // between it and the two rounds (row PF11307)
    let alone = fillet_radii(&rounded, &[(seam, 2.0)]).unwrap();
    full_clean(&alone, "the seam alone");
    let took = vol(&rounded) - vol(&alone);
    assert!((took - 8.0 * (2.0 / 3.0 - PI / 6.0)).abs() < 1e-6, "{took}");
}

/// SolidCraft `blend_corner.rs::issue1557_connected_rounds_keep_their_radii` at R3 (row
/// `PF3046`): the vertical edge R3 after the R2 bottom rounds (with their seam) is the body all
/// five make together with their own radii. The R3 ball cannot roll on onto the R2 rounds, so
/// SolidCraft blends the bottom rounds again with it ([`later_round`]; the seam names no edge
/// of the box). Truth: the corner is the R2 section swept a quarter turn about the R3
/// cylinder's axis (Pappus, as [`three_rounds_at_a_corner_torus`]), the three other corners
/// mitred (each `2 r³ M` less than the full-length rounds remove, `M = 5/6 - π/4`):
/// `6250 - 10 R² A - (100 - 2R) r² A + 6 r³ M - (π/2)(R r² A - r³ M)`, `A = 1 - π/4`.
#[test]
fn issue1557_connected_r3_keeps_its_radius() {
    let (b, rounded, bottom, vertical) = bottom_rounded();
    // the seam SolidCraft's pick names is on the rounded body; it adds no edge to the blend
    let _ = bottom_seam(&rounded);
    let mut together: Vec<(Point3, f64)> = bottom.iter().map(|p| (*p, 2.0)).collect();
    together.push((vertical, 3.0));
    let reference = fillet_radii(&b, &together).unwrap();
    let result = later_round(
        &b,
        &[
            (&bottom, 2.0, TurnChoice::Mitre),
            (&[vertical], 3.0, TurnChoice::Mitre),
        ],
    )
    .unwrap();
    full_clean(&result, "after");
    assert_eq!(faces(&result), 12);
    let (r, big) = (2.0_f64, 3.0_f64);
    let (a, m) = (1.0 - FRAC_PI_4, 5.0 / 6.0 - FRAC_PI_4);
    let r3 = scx_num::fmath::powi(r, 3);
    let want = 6250.0 - 10.0 * big * big * a - (100.0 - 2.0 * big) * r * r * a + 6.0 * r3 * m
        - FRAC_PI_2 * (big * r * r * a - r3 * m);
    assert!(
        (vol(&result) - want).abs() < 1e-11 * want,
        "{} vs {want}",
        vol(&result)
    );
    assert!(
        (vol(&result) - vol(&reference)).abs() < 0.05,
        "{} vs {}",
        vol(&result),
        vol(&reference)
    );
    assert!(outside(&result, p3(12.5, 0.5, 0.5)));
    assert!(inside(&result, p3(12.5, 1.0, 1.0)));
}

/// SolidCraft `blend_corner.rs::issue1557_all_vertical_corners_match_analytic_volume`: a
/// 25 x 25 x 10 box (moved off the origin) with its bottom rounded R2, then its four
/// vertical edges with their tangent chains R2: horizontal sections are rounded squares,
/// `(h - r)(L² - (4 - π) r²) + a² r + π a r² + 2π r³/3` with `a = L - 2r` (the four
/// sphere-octant corners), G1 across every curved seam.
#[test]
fn issue1557_all_vertical_corners_match_analytic_volume() {
    let o = p3(10.0, -5.0, 7.0);
    let at = |x: f64, y: f64, z: f64| p3(o.x + x, o.y + y, o.z + z);
    let b = block([o.x, o.y, o.z], [o.x + 25.0, o.y + 25.0, o.z + 10.0]);
    let bottom = [
        at(12.5, 0.0, 0.0),
        at(25.0, 12.5, 0.0),
        at(12.5, 25.0, 0.0),
        at(0.0, 12.5, 0.0),
    ];
    let vertical = [
        at(0.0, 0.0, 6.0),
        at(25.0, 0.0, 6.0),
        at(25.0, 25.0, 6.0),
        at(0.0, 25.0, 6.0),
    ];
    let rounded = fillet(&b, &bottom, 2.0).unwrap();
    let result = fillet_edges(&rounded, chain(&rounded, &vertical), 2.0);
    full_clean(&result, "all vertical");
    assert!(kink(&result) < 0.05, "kink {}", kink(&result));
    let (l, h, r) = (25.0, 10.0, 2.0);
    let a = l - 2.0 * r;
    let want = (h - r) * (l * l - (4.0 - PI) * r * r)
        + a * a * r
        + PI * a * r * r
        + 2.0 * PI * r * r * r / 3.0;
    assert!(
        (vol(&result) - want).abs() < 0.1,
        "{} vs {want}",
        vol(&result)
    );
}

/// SolidCraft `blend_corner.rs::three_rounds_at_a_corner`: three rounds at a cube's corner.
/// Two R2 mitred, then the third with its tangent chain: the sphere octant,
/// `8000 - 3 (1 - π/4) 4 · 18 - 8 (1 - π/6)`, 10 faces. The pin's other two corners are
/// [`three_rounds_at_a_corner_torus`] and [`three_rounds_at_a_corner_setback`].
#[test]
fn three_rounds_at_a_corner() {
    let (bx, a, b, c) = setup();
    let ab = fillet(&bx, &[a, b], 2.0).unwrap();
    let r = fillet_edges(&ab, chain(&ab, &[c]), 2.0);
    let sphere = 8000.0 - 3.0 * (1.0 - FRAC_PI_4) * 4.0 * 18.0 - 8.0 * (1.0 - PI / 6.0);
    assert_eq!(faces(&r), 10);
    full_clean(&r, "sphere corner");
    assert!(
        (vol(&r) - sphere).abs() < 1e-11 * sphere,
        "{} vs {sphere}",
        vol(&r)
    );
    assert!(kink(&r) < 0.01, "kink {}", kink(&r));
}

/// SolidCraft `blend_corner.rs::three_rounds_at_a_corner`, its second corner (row `PF3044`):
/// R2, R2 mitred and then R3 on the upright: the rolling ball's ring torus about the R3
/// cylinder, by Pappus, 10 faces (6 planes, 3 cylinders, the torus), G1 across every seam.
/// The R3 ball cannot roll on onto the R2 rounds, so SolidCraft blends them again with it
/// ([`later_round`]). A blend of the mitred body as it is ends the R3 round on the R2 rounds at
/// a crease (9 faces, Full clean, kink 67 degrees): the kernel's answer to another question,
/// the pin's too (row PF3264: the pin blends the mitred body as it is to 9 faces, valid,
/// volume `7929.9109913536295`).
#[test]
fn three_rounds_at_a_corner_torus() {
    let (bx, a, b, c) = setup();
    {
        let ab = fillet(&bx, &[a, b], 2.0).unwrap();
        let r = fillet(&ab, &[c], 3.0).unwrap();
        assert_eq!(faces(&r), 9);
        full_clean(&r, "as-is crease");
        let pin = 7929.9109913536295;
        assert!(
            (vol(&r) - pin).abs() < 1e-9 * pin,
            "{} vs the pin's {pin}",
            vol(&r)
        );
    }
    {
        let r = later_round(
            &bx,
            &[
                (&[a, b], 2.0, TurnChoice::Mitre),
                (&[c], 3.0, TurnChoice::Mitre),
            ],
        )
        .unwrap();
        assert_eq!(faces(&r), 10);
        full_clean(&r, "ring torus");
        assert!(kink(&r) < 0.01, "kink {}", kink(&r));
        let (sr, br) = (2.0_f64, 3.0_f64);
        let spandrel = 1.0 - 0.25 * PI;
        let want = 8000.0
            - 20.0 * br * br * spandrel
            - 2.0 * (20.0 - br) * sr * sr * spandrel
            - 0.5
                * PI
                * (br * sr * sr * spandrel - scx_num::fmath::powi(sr, 3) * (5.0 / 6.0 - 0.25 * PI));
        assert!(
            (vol(&r) - want).abs() < 1e-11 * want,
            "{} vs {want}",
            vol(&r)
        );
    }
}

/// SolidCraft `blend_corner.rs::three_rounds_at_a_corner`, its third corner: R2, R3, R4 at once:
/// the setback corner, its volume within the product of the setbacks of the exact strips
/// ([`strips`]), G1 across every seam.
#[test]
fn three_rounds_at_a_corner_setback() {
    let (bx, a, b, c) = setup();
    {
        let (ra, rb, rc) = (2.0, 3.0, 4.0);
        let r = fillet_radii(&bx, &[(a, ra), (b, rb), (c, rc)]).unwrap();
        full_clean(&r, "setback corner");
        assert!(kink(&r) < 0.01, "kink {}", kink(&r));
        let vs: Vec<Point3> = r.vertices().map(scx_brep::Vertex::point).collect();
        // an edge's setback: where its round's section meets both faces, at two vertices
        let setback = |at: &dyn Fn(f64) -> [Point3; 2], rr: f64| -> Option<f64> {
            vs.iter()
                .flat_map(|q| [q.y, 20.0 - q.x, 20.0 - q.z])
                .find(|d| {
                    *d >= 1.5 * rr - 1e-9
                        && *d < 20.0
                        && at(*d)
                            .iter()
                            .all(|q| vs.iter().any(|v| (*v - *q).length() < 1e-9))
                })
        };
        let da = setback(&|d| [p3(20.0 - ra, d, 20.0), p3(20.0, d, 20.0 - ra)], ra);
        let db = setback(
            &|d| [p3(20.0 - d, 0.0, 20.0 - rb), p3(20.0 - d, rb, 20.0)],
            rb,
        );
        let dc = setback(
            &|d| [p3(20.0 - rc, 0.0, 20.0 - d), p3(20.0, rc, 20.0 - d)],
            rc,
        );
        let (Some(da), Some(db), Some(dc)) = (da, db, dc) else {
            panic!("a round's setback section is missing: {da:?} {db:?} {dc:?}")
        };
        let (v, s) = (vol(&r), strips(ra, rb, rc));
        assert!((v - s).abs() < db * da * dc, "{v} vs {s}");
    }
}

/// SolidCraft `blend_corner.rs::corners_refuse_what_they_cannot_build`: R15 beside R2 at a
/// corner builds; sizes that are not sizes, nothing asked and a pick on no edge are refused.
/// The pin's R25 beside R2 is [`a_round_past_both_faces_takes_the_round_beside_it`].
#[test]
fn corners_refuse_what_they_cannot_build() {
    let (bx, a, b, _) = setup();
    let big = fillet_radii(&bx, &[(a, 15.0), (b, 2.0)]).unwrap();
    full_clean(&big, "R15 and R2");
    assert!(fillet_radii(&bx, &[(a, f64::NAN)]).is_err());
    assert!(fillet_radii(&bx, &[(a, 0.0)]).is_err());
    assert!(
        crate::sc::b4::blend_turn(
            &bx,
            &[crate::sc::b4::base::round_ask(vec![], 2.0)],
            TurnChoice::Mitre
        )
        .is_err()
    );
    assert_eq!(pick(&bx, p3(500.0, 0.0, 0.0), 1e-3), None);
}

/// The 20 mm cube's edge `a` rounded `r` alone: its section, the square less what lies
/// outside the circle of radius `r` about `(x, z) = (c, c)`, `c = 20 - r`, times 20. Past
/// 20 the circle meets neither the top nor the side (it reaches them at `c < 0`): the section
/// is `c x1 + G(√(r² - c²)) - G(-c)` from `x = 0` to where the circle meets the floor, `x1 =
/// c + √(r² - c²)`, with `G(u) = (u √(r² - u²) + r² asin(u/r)) / 2`; under 20 it is the
/// square less the round's `r² (1 - π/4)`.
fn edge_a_alone(r: f64) -> f64 {
    if r <= 20.0 {
        return 20.0 * (400.0 - r * r * (1.0 - FRAC_PI_4));
    }
    let c = 20.0 - r;
    let g = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r));
    let w = (r * r - c * c).sqrt();
    20.0 * (c * (c + w) + g(w) - g(-c))
}

/// What edge `b`'s R2 alone takes away that edge `a`'s round at `r` leaves (the two single
/// rounds' intersection is [`edge_a_alone`] less this): over the height `z` from 18 up to
/// where `a`'s circle leaves the band (`20`, or `z1 = c + √(r² - c²)` past 20), the R2's
/// width `2 - √(4 - (z - 18)²)` in `y` times the length `x < c + √(r² - (z - c)²)` the
/// round at `r` keeps. Both factors are smooth on the band (the first's square root has its
/// branch point at `z = 16`), each piece by Gauss-Legendre.
fn b_taken_beside(r: f64) -> f64 {
    let c = 20.0 - r;
    let top = if r > 20.0 {
        c + (r * r - c * c).sqrt()
    } else {
        20.0
    };
    if top <= 18.0 {
        return 0.0;
    }
    let f = |z: f64| {
        let wy = 2.0 - (4.0 - (z - 18.0) * (z - 18.0)).max(0.0).sqrt();
        let xa = (c + (r * r - (z - c) * (z - c)).max(0.0).sqrt()).clamp(0.0, 20.0);
        wy * xa
    };
    let (nodes, panels) = (crate::knife_tip_loop::gauss_legendre(24), 64);
    let step = (top - 18.0) / f64::from(panels);
    (0..panels)
        .map(|k| {
            let mid = 18.0 + step * (f64::from(k) + 0.5);
            nodes
                .iter()
                .map(|&(t, w)| 0.5 * step * w * f(mid + 0.5 * step * t))
                .sum::<f64>()
        })
        .sum()
}

/// Edge `a` at `r` and edge `b` at R2 in one blend, mitred, asked in that order or (`b_first`)
/// the other, what becomes of a pick taken away whole `taken`.
fn a_and_b(bx: &Brep, r: f64, b_first: bool, taken: TakenWhole) -> Blended {
    let (_, a, b, _) = setup();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        taken_whole: taken,
        ..BlendOptions::default()
    };
    let mut asks = vec![
        crate::sc::b4::base::round_ask(vec![crate::sc::b4::base::edge_at(bx, a)], r),
        crate::sc::b4::base::round_ask(vec![crate::sc::b4::base::edge_at(bx, b)], 2.0),
    ];
    if b_first {
        asks.reverse();
    }
    crate::sc::b4::base::with_cx(|cx| scx_blend::blend_with(bx, &asks, &opts, cx)).unwrap()
}

/// The warning that edge a's round goes past the far edges of its faces, 20 wide (row PF9129).
fn a_goes_past(bx: &Brep) -> Warning {
    let (_, a, ..) = setup();
    Warning {
        entity: Entity::Edge(crate::sc::b4::base::edge_at(bx, a)),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::EdgeRolledPast,
        },
    }
}

/// The warning that edge b was taken away whole by edge a's round and its own adds nothing.
fn taken_by_a(bx: &Brep) -> Warning {
    let (_, a, b, _) = setup();
    Warning {
        entity: Entity::Edge(crate::sc::b4::base::edge_at(bx, b)),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::TakenByRound {
                by: Some(crate::sc::b4::base::edge_at(bx, a)),
            },
        },
    }
}

/// [`a_and_b`] in both ask orders: Full-clean, of volume `v` (to `1e-9` relative), `n` faces
/// and, by `named`, the warning that b was taken by a's round. Past 20 a's round says that it goes
/// past its faces; else nothing is said.
fn a_and_b_give(bx: &Brep, r: f64, taken: TakenWhole, v: f64, n: Option<usize>, named: bool) {
    let want = if named {
        vec![taken_by_a(bx)]
    } else {
        Vec::new()
    };
    for b_first in [false, true] {
        let got = a_and_b(bx, r, b_first, taken);
        let out = &got.done.body;
        let what = format!("R{r} {taken:?} b first {b_first}");
        full_clean(out, &what);
        assert!(
            (vol(out) - v).abs() < 1e-9 * v,
            "{what}: {} vs {v}",
            vol(out)
        );
        if let Some(n) = n {
            assert_eq!(faces(out), n, "{what}");
        }
        // A film a round's intersection leaves out names what its amount owes (PF7597): at R30.93,
        // where R2's sliver under the resolution lies between a round and a plane, and nowhere else.
        let film = Warning {
            entity: Entity::Region(scx_brep::RegionId::from_raw(0)),
            kind: WarningKind::Sampled {
                owed: scx_num::cert::Owed::FilmLocal,
            },
        };
        let mut warned: Vec<_> = (r == 30.93)
            .then_some(film)
            .into_iter()
            .chain(want.clone())
            .chain((r > 20.0).then(|| a_goes_past(bx)))
            .collect();
        warned.sort();
        let mut said = got.done.report.warnings;
        said.sort();
        assert_eq!(said, warned, "{what}");
    }
}

/// SolidCraft `blend_corner.rs::corners_refuse_what_they_cannot_build`, its R25 (row
/// `PF3045`): R25 on edge a overflows both its faces and takes the top, with R2's edge b,
/// whole. By the owner's rule (12-12: each edge rounded alone, the results intersected; a
/// warning where a round contributes nothing) R2 still takes the 0.442 mm³ of its region
/// that R25 leaves ([`b_taken_beside`]), carried (row `PF2798`, [`TakenWhole::Carry`], the
/// default): six faces, no warning of b. SolidCraft's `fillet_radii` builds the same. Left out
/// ([`TakenWhole::Drop`]) it is the pin's body, R25's section alone, `20 (g(√600) - g(5) -
/// 5 (√600 - 5))` with `g(t) = (t √(625 - t²) + 625 asin(t/25)) / 2` ([`edge_a_alone`]),
/// five faces, b named. Both ask orders.
#[test]
fn a_round_past_both_faces_takes_the_round_beside_it() {
    let (bx, a, b, _) = setup();
    let g = |t: f64| 0.5 * (t * (625.0 - t * t).sqrt() + 625.0 * scx_num::fmath::asin(t / 25.0));
    let w = 600f64.sqrt();
    let want = 20.0 * (g(w) - g(5.0) - 5.0 * (w - 5.0));
    assert!((edge_a_alone(25.0) - want).abs() < 1e-12 * want);
    let carried = want - b_taken_beside(25.0);
    assert!((want - carried - 0.442_214_8).abs() < 1e-6);
    let r = fillet_radii(&bx, &[(a, 25.0), (b, 2.0)]).unwrap();
    full_clean(&r, "R25 and R2");
    assert!(
        (vol(&r) - carried).abs() < 1e-9 * want,
        "{} vs {carried}",
        vol(&r)
    );
    assert_eq!(faces(&r), 6);
    a_and_b_give(&bx, 25.0, TakenWhole::Carry, carried, Some(6), false);
    a_and_b_give(&bx, 25.0, TakenWhole::Drop, want, Some(5), true);
}

/// Row `PF3045`: edge b is taken away whole exactly from R = 20 (the round's circle about
/// `(20 - r, 20 - r)` reaches the top at `x = 20 - r`, so under 20 the piece of b over `x <
/// 20 - r` lives on). Just under, at R19 and R19.99, the two rounds go together and build
/// the intersection of the single rounds. Just over, at R20.01 and on to R30, b is taken
/// whole and carried to that same intersection (continuous through 20, where R2 takes
/// 3.248 mm³), with no warning of b: R2 still takes something, at R30 0.0004 mm³ (a sliver up to
/// 0.02 wide, far above the resolution). From `22 + √80` (30.944, where the circle meets
/// `x = 0` at the band's foot `z = 18`) R2's region lies wholly in what the round takes:
/// at R31 the body is the round alone and b is named. Just short of it the sliver R2 would
/// take is thinner than the resolution: 1.4e-5 wide at R30.92, built (six faces, no
/// warning), 4.9e-6 at R30.93, not made (the round alone, its volume within 2.1e-11 of the
/// intersection's) and b named. Left out, every size past 20 is the round alone with b
/// named. Both ask orders.
#[test]
fn the_round_beside_is_taken_whole_from_twenty() {
    let (bx, ..) = setup();
    for r in [19.0, 19.99] {
        let v = edge_a_alone(r) - b_taken_beside(r);
        a_and_b_give(&bx, r, TakenWhole::Carry, v, None, false);
        a_and_b_give(&bx, r, TakenWhole::Drop, v, None, false);
    }
    for r in [20.01, 20.5, 21.0, 22.0, 24.9, 30.0, 30.92] {
        let v = edge_a_alone(r) - b_taken_beside(r);
        a_and_b_give(&bx, r, TakenWhole::Carry, v, Some(6), false);
        a_and_b_give(&bx, r, TakenWhole::Drop, edge_a_alone(r), Some(5), true);
    }
    let edge = 22.0 + 80f64.sqrt();
    assert!(b_taken_beside(edge + 1e-9) <= 0.0);
    assert!(b_taken_beside(30.0) > 3e-4 && b_taken_beside(30.0) < 5e-4);
    for taken in [TakenWhole::Carry, TakenWhole::Drop] {
        a_and_b_give(&bx, 31.0, taken, edge_a_alone(31.0), Some(5), true);
    }
    let v = edge_a_alone(30.93);
    assert!(b_taken_beside(30.93) < 1e-10);
    a_and_b_give(&bx, 30.93, TakenWhole::Carry, v, Some(5), true);
}

/// The pocket SolidCraft lofts between the rectangle [20, 80] x [4, 50] at z = 30 and
/// [30, 70] x [20, 40] at z = 10: every side is a plane (each pair of its edges parallel),
/// so it is the polyhedron of those eight corners.
fn sloped_pocket() -> Brep {
    let corners = [
        p3(20.0, 4.0, 30.0),
        p3(80.0, 4.0, 30.0),
        p3(80.0, 50.0, 30.0),
        p3(20.0, 50.0, 30.0),
        p3(30.0, 20.0, 10.0),
        p3(70.0, 20.0, 10.0),
        p3(70.0, 40.0, 10.0),
        p3(30.0, 40.0, 10.0),
    ];
    let rings: [&[usize]; 6] = [
        &[0, 1, 2, 3],
        &[4, 7, 6, 5],
        &[0, 4, 5, 1],
        &[1, 5, 6, 2],
        &[2, 6, 7, 3],
        &[3, 7, 4, 0],
    ];
    crate::sc::b4::base::with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// SolidCraft `blend_corner.rs::sloped_basin_rim_fillets`: one to four edges of a sloped
/// basin's rim rounded R2: each body is a clean solid, smaller, holding a point under the
/// rim's round and not one at the old rim, taking less than the R2 square along the rim and
/// never leaving the slab.
#[test]
fn sloped_basin_rim_fillets() {
    let slab = block([0.0; 3], [100.0, 60.0, 30.0]);
    let basin = cut(&slab, &sloped_pocket());
    let picks = [
        p3(50.0, 4.0, 30.0),
        p3(80.0, 27.0, 30.0),
        p3(50.0, 50.0, 30.0),
        p3(20.0, 27.0, 30.0),
    ];
    let before = vol(&basin);
    for count in 1..=4 {
        let result = fillet(&basin, &picks[..count], 2.0).unwrap();
        full_clean(&result, "basin");
        let v = vol(&result);
        assert!(v < before, "{count}");
        assert!(inside(&result, p3(50.0, 2.0, 27.0)), "{count}");
        assert!(!inside(&result, p3(50.0, 3.9, 29.99)), "{count}");
        assert!(
            before - v < 4.0 * (60.0 + 46.0) * 2.0,
            "{count}: {}",
            before - v
        );
        for q in result.vertices().map(scx_brep::Vertex::point) {
            assert!(
                (0.0..=100.0).contains(&q.x)
                    && (0.0..=60.0).contains(&q.y)
                    && q.z >= 0.0
                    && q.z <= 30.0 + 1e-8,
                "{count}: {q:?}"
            );
        }
    }
}

/// The L block of SolidCraft's reblend test: 30 x 30 less 15 x 15, 10 high.
fn l_block() -> Brep {
    crate::sc::b4::base::extrude_on(
        &plane_xy(),
        crate::sc::b4::base::polygon(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 15.0],
            [15.0, 15.0],
            [15.0, 30.0],
            [0.0, 30.0],
        ]),
        vec![],
        0.0,
        10.0,
    )
}

/// SolidCraft `blend_corner.rs::reblend_preserves_earlier_turn_choice_and_history`: on the L
/// block (5 convex corners and one reflex corner B at (15, 15)), the top loop R2 mitred
/// removes `120 r² A - 8 r³ M` and swept `120 r² A - (10 - π/2) r³ M`
/// (`A = 1 - π/4`, `M = 5/6 - π/4`); each later vertical R2 removes
/// `(10 - r) r² A + (2/3 - π/6) r³` (its sphere octant at the top loop), or with both loops
/// `(10 - 2r) r² A + 2 (2/3 - π/6) r³`. A later round with another turn choice leaves the
/// earlier corner B as it was built (a point on the mitre's face, none on the sweep's, or
/// the other way round). On a 30 x 20 x 10 box, R3 uprights after the R2 top loop and then R2
/// uprights compose to the body one blend of all eight edges makes. Every later round here
/// meets the top loop's mitres, so each is SolidCraft's blend of the block again with every
/// round so far, each in its own group ([`later_round`], row `PF3047`): a blend of the
/// mitred body as it is leaves the mitre's seam sharp above the upright (15 faces, no
/// sphere octant).
#[test]
fn reblend_preserves_earlier_turn_choice_and_history() {
    let l = l_block();
    assert!((vol(&l) - 6750.0).abs() < 1e-6);
    let top = [
        p3(15.0, 0.0, 10.0),
        p3(30.0, 7.5, 10.0),
        p3(22.5, 15.0, 10.0),
        p3(15.0, 22.5, 10.0),
        p3(7.5, 30.0, 10.0),
        p3(0.0, 15.0, 10.0),
    ];
    let bottom = top.map(|q| p3(q.x, q.y, 0.0));
    let (corner_c, corner_d, corner_a) =
        (p3(30.0, 15.0, 5.0), p3(30.0, 0.0, 5.0), p3(15.0, 30.0, 5.0));
    let r = 2.0_f64;
    let a = 1.0 - FRAC_PI_4;
    let m = 5.0 / 6.0 - FRAC_PI_4;
    let loop_mitre = 120.0 * r * r * a - 8.0 * scx_num::fmath::powi(r, 3) * m;
    let loop_swept = 120.0 * r * r * a - (10.0 - FRAC_PI_2) * scx_num::fmath::powi(r, 3) * m;
    let vert_top = (10.0 - r) * r * r * a + (2.0 / 3.0 - PI / 6.0) * scx_num::fmath::powi(r, 3);
    let vert_both =
        (10.0 - 2.0 * r) * r * r * a + 2.0 * (2.0 / 3.0 - PI / 6.0) * scx_num::fmath::powi(r, 3);
    // corner B at (15, 15), its material bisector (-1, -1)/√2, one in along it
    let (bx, by) = (15.0 - FRAC_1_SQRT_2, 15.0 - FRAC_1_SQRT_2);
    let top_swept = p3(bx, by, 8.0 + 3.0_f64.sqrt());
    let top_mitre = p3(
        bx,
        by,
        8.0 + (4.0 - scx_num::fmath::powi(2.0 - FRAC_1_SQRT_2, 2)).sqrt(),
    );
    let bot_swept = p3(bx, by, 2.0 - 3.0_f64.sqrt());

    // 1. the top loop mitred, then uprights with Auto: B stays mitred
    let f1 = fillet_turn(&l, &top, r, TurnChoice::Mitre).unwrap();
    assert_eq!(faces(&f1), 14);
    assert!(
        (vol(&f1) - (6750.0 - loop_mitre)).abs() < 1e-6,
        "{}",
        vol(&f1)
    );
    assert!(on_face(&f1, top_mitre) && !on_face(&f1, top_swept));
    let uprights = [[corner_c], [corner_d], [corner_a]];
    let mut rounds: Vec<crate::sc::b4::Round<'_>> = vec![(&top, r, TurnChoice::Mitre)];
    for (step, edge) in uprights.iter().enumerate() {
        rounds.push((edge, r, TurnChoice::Auto));
        let cur = later_round(&l, &rounds).unwrap();
        let k = (step + 1) as f64;
        full_clean(&cur, "mitred then auto");
        assert_eq!(faces(&cur), 14 + 2 * (step + 1), "step {}", step + 2);
        let want = 6750.0 - loop_mitre - k * vert_top;
        assert!(
            (vol(&cur) - want).abs() < 1e-6,
            "step {}: {} vs {want}",
            step + 2,
            vol(&cur)
        );
        assert!(
            on_face(&cur, top_mitre) && !on_face(&cur, top_swept),
            "step {}",
            step + 2
        );
    }

    // 2. the top loop with Auto (B swept), then uprights mitred: B stays swept
    let g1 = fillet_turn(&l, &top, r, TurnChoice::Auto).unwrap();
    assert_eq!(faces(&g1), 15);
    assert!(
        (vol(&g1) - (6750.0 - loop_swept)).abs() < 1e-6,
        "{}",
        vol(&g1)
    );
    assert!(on_face(&g1, top_swept) && !on_face(&g1, top_mitre));
    let mut rounds: Vec<crate::sc::b4::Round<'_>> = vec![(&top, r, TurnChoice::Auto)];
    for (step, edge) in uprights.iter().enumerate() {
        rounds.push((edge, r, TurnChoice::Mitre));
        let cur = later_round(&l, &rounds).unwrap();
        let k = (step + 1) as f64;
        full_clean(&cur, "swept then mitred");
        assert_eq!(faces(&cur), 15 + 2 * (step + 1), "rev step {}", step + 2);
        let want = 6750.0 - loop_swept - k * vert_top;
        assert!(
            (vol(&cur) - want).abs() < 1e-6,
            "rev step {}: {} vs {want}",
            step + 2,
            vol(&cur)
        );
        assert!(
            on_face(&cur, top_swept) && !on_face(&cur, top_mitre),
            "rev step {}",
            step + 2
        );
    }

    // 3. after the mitred top loop, upright C and the bottom loop with Auto
    let mut picks = vec![corner_c];
    picks.extend_from_slice(&bottom);
    let h2 = later_round(
        &l,
        &[(&top, r, TurnChoice::Mitre), (&picks, r, TurnChoice::Auto)],
    )
    .unwrap();
    full_clean(&h2, "mixed turns");
    assert_eq!(faces(&h2), 24);
    let want = 6750.0 - loop_mitre - loop_swept - vert_both;
    assert!((vol(&h2) - want).abs() < 1e-6, "{} vs {want}", vol(&h2));
    assert!(on_face(&h2, top_mitre) && !on_face(&h2, top_swept));
    assert!(on_face(&h2, bot_swept));

    // 4. the box: R2 top loop, R3 uprights one by one, then the last two R2
    let bx = block([0.0; 3], [30.0, 20.0, 10.0]);
    let bx_top = [
        p3(15.0, 0.0, 10.0),
        p3(30.0, 10.0, 10.0),
        p3(15.0, 20.0, 10.0),
        p3(0.0, 10.0, 10.0),
    ];
    let (v1, v2, v3, v4) = (
        p3(30.0, 0.0, 5.0),
        p3(30.0, 20.0, 5.0),
        p3(0.0, 0.0, 5.0),
        p3(0.0, 20.0, 5.0),
    );
    let s1 = (&bx_top[..], 2.0, TurnChoice::Mitre);
    let s2 = later_round(&bx, &[s1, (&[v1], 3.0, TurnChoice::Auto)]).unwrap();
    full_clean(&s2, "s2");
    assert_eq!(faces(&s2), 12);
    let s3 = later_round(
        &bx,
        &[
            s1,
            (&[v1], 3.0, TurnChoice::Auto),
            (&[v2], 3.0, TurnChoice::Auto),
        ],
    )
    .unwrap();
    full_clean(&s3, "s3");
    assert_eq!(faces(&s3), 14);
    let s4 = later_round(
        &bx,
        &[
            s1,
            (&[v1], 3.0, TurnChoice::Auto),
            (&[v2], 3.0, TurnChoice::Auto),
            (&[v3, v4], 2.0, TurnChoice::Auto),
        ],
    )
    .unwrap();
    full_clean(&s4, "s4");
    assert_eq!(faces(&s4), 18);
    assert!(kink(&s4) < 0.01, "kink {}", kink(&s4));
    let mut all: Vec<(Point3, f64)> = bx_top.iter().map(|q| (*q, 2.0)).collect();
    all.extend([(v1, 3.0), (v2, 3.0), (v3, 2.0), (v4, 2.0)]);
    let oracle = fillet_radii(&bx, &all).unwrap();
    assert_eq!(faces(&s4), faces(&oracle));
    assert!(
        (vol(&s4) - vol(&oracle)).abs() < 1e-6,
        "{} vs {}",
        vol(&s4),
        vol(&oracle)
    );
}

/// SolidCraft `drawing_sheet_page_tests.rs::dimension_tool_dimensions_the_radius_where_two_fillets_meet`
/// (#25975, gate 911 G20, row PF4616), the kernel's part: a 30 x 20 x 10 box's front and left
/// top edges rounded 2 meet at the front left corner in the curve where the two R2 cylinders
/// cross, through (0.586, 0.586, 9.414). scx holds it as an exact elliptic arc in the plane
/// x = y (the pin as a spline). It lies in no plane square to the front view, but on the left
/// round's cylinder, whose axis is the view's: read along that axis
/// ([`scx_bodyq::cylinder_edge_projection`]) it is the R2 arc about (2, 8), a quarter turn.
#[test]
fn where_two_rounds_meet_is_read_as_the_arc_of_the_round_seen_along() {
    use crate::sc::b4::base::{edge_at, round_ask, with_cx};
    use crate::sc::b4::blended;
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_planar::Seg2;

    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let edges = vec![
        edge_at(&b, p3(15.0, 0.0, 10.0)),
        edge_at(&b, p3(0.0, 10.0, 10.0)),
    ];
    let m = blended(&b, &[round_ask(edges, 2.0)]).unwrap().done.body;
    let meet: Vec<_> = m
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(0.5 * (interval.min() + interval.max()));
                !matches!(curve, Curve::Line(_))
                    && (p - p3(
                        2.0 - FRAC_1_SQRT_2 * 2.0,
                        2.0 - FRAC_1_SQRT_2 * 2.0,
                        8.0 + FRAC_1_SQRT_2 * 2.0,
                    ))
                    .length()
                        < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = meet[..] else { panic!("{meet:?}") };
    assert!(matches!(
        m.edge(e).unwrap().shape(),
        EdgeShape::Curve {
            curve: Curve::Ellipse(_),
            ..
        }
    ));
    // the front view: model (x, z) on its plane, looking along y
    let front = Frame::new(
        p3(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        assert!(!scx_bodyq::edge_has_parallel_projection(&m, e, &front, cx).unwrap());
    });
    let read = scx_bodyq::cylinder_edge_projection(&m, e, &front);
    let Some(
        [
            Seg2::Arc {
                centre,
                radius,
                sweep,
                ..
            },
        ],
    ) = read.as_deref()
    else {
        panic!("{read:?}")
    };
    assert!((radius - 2.0).abs() < 1e-9, "R{radius}");
    assert!(
        (centre.x - 2.0).abs() < 1e-9 && (centre.y - 8.0).abs() < 1e-9,
        "{centre:?}"
    );
    assert!((sweep.abs() - FRAC_PI_2).abs() < 1e-9, "{sweep}");
}
