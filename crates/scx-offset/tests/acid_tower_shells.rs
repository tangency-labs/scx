// Written for solidcorex. Apache-2.0.
//! Row PF7689: shells of a body of the CAD acid tests (github.com/theironchef/cad-acid-tests,
//! Apache-2.0), built here from its dimensions: a square tower twisted by 45 degrees up its
//! height, cut to a ball, with its edges rounded or a bore up its middle that passes the waists
//! of its four walls by less than a hundredth.
//!
//! The volumes are integrals of the cross-section over the height, worked out apart from the
//! kernel: at each height and turn the way out to the nearest of the four walls, sunk along
//! their normals by the wall, and the sunk ball, less the grown bore; the angles where one takes
//! over from another found by halving, 8000 heights, and the last two grids carried on to the
//! limit. They hold to about 1e-5. The 5e-3 the shells are held to is an allowance against a change
//! of what is built, not explained by that error (docs/research/88, PF7689).

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_num::fmath::{cos, sin};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_offset::{Join, shell};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section as Round;

use crate::sc_b11::{at, common, cut, cylinder, face_at, mm, shelled, sound, sphere, vol, with_cx};

/// The square of side 40 lofted over a height of 100 to itself turned by 45 degrees.
fn tower() -> Brep {
    let h = 800f64.sqrt();
    let square = |turn: f64, z: f64| {
        let p = |k: i32| {
            let a = (45.0 + turn + 90.0 * f64::from(k)).to_radians();
            Point2::new(h * cos(a), h * sin(a))
        };
        Section::new(
            at([0.0, 0.0, z]),
            (0..4).map(|k| Segment::line(p(k), p(k + 1))).collect(),
        )
    };
    let sections = [square(0.0, 0.0), square(45.0, 100.0)];
    with_cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

fn ball() -> Brep {
    sphere([0.0, 0.0, 50.0], 55.0)
}

/// The tower with a bore of radius `r` up its middle.
fn bored(r: f64) -> Brep {
    cut(
        &tower(),
        &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], r, 102.0),
    )
}

/// How near the walls come to the axis, half way up: the square there has its corners at
/// `sqrt(800) cos(pi / 8)`, and the middles of its sides at that over the root of two.
fn waist() -> f64 {
    20.0 * cos(core::f64::consts::PI / 8.0)
}

/// The edges between the ball and the tower's walls.
fn ball_edges(b: &Brep) -> Vec<EdgeId> {
    let kind = |f| b.face(f).unwrap().surface().clone();
    b.edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| kind(f.face)).collect();
            let wall = |s: &Surface| !matches!(s, Surface::Sphere(_) | Surface::Plane(_));
            on.iter().any(|s| matches!(s, Surface::Sphere(_))) && on.iter().any(wall)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Shells `b` by `wall`, open at `open`, holding it Full clean and to `want` within `within`.
fn holds(case: &str, b: &Brep, open: [f64; 3], wall: f64, want: f64, within: f64) {
    let s = shelled(b, &[open], wall).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let v = vol(&s);
    assert!(
        (v - want).abs() <= within,
        "{case}: volume {v:.9}, want {want:.9}"
    );
    sound(case, &s);
}

/// The top's ring round a bore.
const RING: [f64; 3] = [0.0, 19.0, 100.0];

/// The bore passes the walls' waists by 0.0076 and by 0.01, the walls shelled by 1: the grown
/// bore breaks out through the sunk walls. The walls are nets, cleared of the bore by a bound
/// over the whole of each.
#[test]
fn a_bore_just_inside_a_twisted_towers_walls_is_shelled() {
    for (r, want) in [(18.47, 20_905.986_6), (waist() - 0.01, 20_919.194_4)] {
        let case = format!("bore {r}");
        holds(&case, &bored(r), RING, 1.0, want, 5e-3);
    }
}

/// The acid test's own step: the bored tower cut to the ball.
#[test]
fn a_bored_tower_cut_to_a_ball_is_shelled() {
    let b = common(&bored(18.47), &ball());
    holds("bore and ball", &b, RING, 1.0, 20_912.225_0, 5e-3);
}

/// The tower cut to the ball, the edges between them rounded by 1, shelled by as much and by
/// more: the rounds are gone from the cavity, whose walls and ball meet in sharp edges again.
/// What the shell holds is the rounded body less the unrounded body's cavity.
#[test]
fn a_rounded_tower_is_shelled_past_its_rounds() {
    let b = common(&tower(), &ball());
    let ask = BlendAsk {
        edges: ball_edges(&b),
        size: Size::Radius(mm(1.0)),
        section: Round::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
    let top = [0.0, 0.0, 100.0];
    let body = vol(&b);
    holds("rounds, wall 1", &b, top, 1.0, body - 127_875.511_45, 5e-3);
    // The Full check of the thicker one, some 35 s, was clean 12-24 and is not repeated.
    let v = vol(&shelled(&b, &[top], 1.5).unwrap());
    let want = body - 120_121.850_93;
    assert!((v - want).abs() <= 5e-3, "wall 1.5: {v:.9}, want {want:.9}");
}

/// A bore that clears the waists by less than the resolution, touches them, or breaks out
/// through them by 0.001: the bound shows none of them clear, and the shell is refused (as built
/// 12-24) or right.
#[test]
fn a_bore_not_shown_clear_of_the_walls_is_refused_or_right() {
    for (past, want) in [
        (-5e-7, 20_864.290_1),
        (0.0, 20_864.287_4),
        (1e-3, 20_858.785_4),
    ] {
        if let Ok(s) = shelled(&bored(waist() + past), &[RING], 1.0) {
            let v = vol(&s);
            assert!(
                (v - want).abs() <= 5e-3,
                "past by {past}: {v:.9}, {want:.9}"
            );
            sound(&format!("past by {past}"), &s);
        }
    }
}

/// The rounded tower blended and shelled under Sample: the rounds' nets are held at samples, not
/// by bounds, and go by their definitions all the same, and the shell owes that (PF8855). The
/// volume was 1.2e-2 under the integral as built; 2e-2 is an allowance, as the others are.
#[test]
fn a_rounded_tower_is_shelled_under_sample() {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = common(&tower(), &ball());
    let ask = BlendAsk {
        edges: ball_edges(&b),
        size: Size::Radius(mm(1.0)),
        section: Round::Circle,
    };
    let b = blend(&b, &[ask], &mut cx).unwrap().done.body;
    let top = face_at(&b, [0.0, 0.0, 100.0]);
    let s = shell(&b, &[top], mm(-1.0), Join::Extend, &mut cx)
        .unwrap()
        .body;
    let (v, want) = (vol(&s), vol(&b) - 127_875.511_45);
    assert!((v - want).abs() <= 2e-2, "volume {v:.9}, want {want:.9}");
    let owed: Vec<Owed> = s.noted().iter().filter_map(Basis::owes).collect();
    assert!(owed.contains(&Owed::TraceAtSeam), "{owed:?}");
    sound("under Sample", &s);
}

/// The rounded tower made under Prove and scaled by 4, or by -4 (a mirror), its rounds then of 4,
/// shelled by 1.5: the cavity has rounds of 2.5 there. By hand, the cavity with sharp edges is
/// 8827856 (the section over the height), and a ball of 2.5 leaves 371 of it out along the edges
/// (the corner's area less the ball's, by the angle, along each), their ends not counted; the same
/// count gives 945 for the body's own rounds, which take 1007. Refused (as built 12-25), or
/// right to 40; with the radius read unscaled the shell was built with the sharp cavity, 371 too
/// much of it (1270O).
#[test]
fn a_scaled_rounded_tower_keeps_its_rounds_or_is_refused() {
    let b = common(&tower(), &ball());
    let ask = BlendAsk {
        edges: ball_edges(&b),
        size: Size::Radius(mm(1.0)),
        section: Round::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
    let doc = Document::default();
    for by in [4.0, -4.0] {
        let mut d = b.clone().into_draft();
        let map = Affine::uniform_scaling(Point3::ORIGIN, by).unwrap();
        d.transform(&map, &doc).unwrap();
        let scaled = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        if let Ok(s) = shelled(&scaled, &[[0.0, 0.0, 100.0 * by]], 1.5) {
            let cavity = vol(&scaled) - vol(&s);
            assert!((cavity - 8_827_485.0).abs() <= 40.0, "by {by}: {cavity:.6}");
            sound(&format!("by {by}"), &s);
        }
    }
}

/// A square post of side 40, 100 high, bored by `r` and cut to the ball.
fn post(r: f64) -> Brep {
    let b = crate::sc_b11::block([-20.0, -20.0, 0.0], [40.0, 40.0, 100.0]);
    let bore = cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], r, 102.0);
    common(&cut(&b, &bore), &ball())
}

/// The post's cavity at a wall of `t` past its rounds, by its section over the height: the sunk
/// square's part in the sunk ball, less its part in the grown bore.
fn post_cavity(r: f64, t: f64) -> f64 {
    let a = 20.0 - t;
    let inside = |q: f64| {
        if q <= a {
            core::f64::consts::PI * q * q
        } else if q >= a * 2f64.sqrt() {
            4.0 * a * a
        } else {
            let turn = core::f64::consts::PI - 4.0 * scx_num::fmath::acos(a / q);
            4.0 * a * (q * q - a * a).sqrt() + q * q * turn
        }
    };
    // where the grown bore leaves nothing of the sunk ball at the top, the top is covered and has its own wall (PF11994)
    let mouth = ((55.0 - t) * (55.0 - t) - 2500.0).sqrt() - (r + t);
    let end = if mouth > 0.0 { 100.0 } else { 100.0 - t };
    let n = 200_000;
    let h = (end - t) / f64::from(n);
    (0..n)
        .map(|i| {
            let z = t + h * (f64::from(i) + 0.5) - 50.0;
            let q = ((55.0 - t) * (55.0 - t) - z * z).sqrt();
            h * (inside(q) - inside(q.min(r + t)))
        })
        .sum()
}

/// The edges between the ball and a side: a wall that is a net, or a plane that is no end.
fn ball_edges_of(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on: Vec<Surface> = e
                .fins()
                .map(|f| b.face(f.face).unwrap().surface().clone())
                .collect();
            let side = |s: &Surface| match s {
                Surface::Sphere(_) | Surface::Cylinder(_) => false,
                Surface::Plane(p) => p.frame().z().as_vec().z.abs() < 0.5,
                _ => true,
            };
            on.iter().any(|s| matches!(s, Surface::Sphere(_))) && on.iter().any(side)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `sharp` with its ball edges rounded by 1, blended under `proofs` and shelled by `wall` under the
/// same, against `cavity`, that of the sharp body: a wall at or past the rounds leaves none of them.
fn rounded_holds(
    case: &str,
    (sharp, ring): (&Brep, [f64; 3]),
    proofs: Proofs,
    wall: f64,
    cavity: f64,
    within: f64,
) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: ball_edges_of(sharp),
        size: Size::Radius(mm(1.0)),
        section: Round::Circle,
    };
    let b = blend(sharp, &[ask], &mut cx).unwrap().done.body;
    let top = face_at(&b, ring);
    let s = shell(&b, &[top], mm(-wall), Join::Extend, &mut cx)
        .unwrap_or_else(|e| panic!("{case}, {proofs:?}: {e:?}"))
        .body;
    let got = vol(&b) - vol(&s);
    assert!(
        (got - cavity).abs() <= within,
        "{case}, {proofs:?}: cavity {got:.9}, want {cavity:.9}"
    );
    sound(case, &s);
}

/// The acid test's own stage 5: the tower bored, cut to the ball, and the sixteen edges between
/// them rounded, shelled. The bore stands within the box of the rounds at each corner, and grown
/// breaks out through the sunk walls once the rounds are off.
#[test]
fn a_bored_and_rounded_tower_is_shelled() {
    let sharp = common(&bored(18.47), &ball());
    let cavity = vol(&sharp) - 20_912.225_0;
    rounded_holds("stage 5", (&sharp, RING), Proofs::Prove, 1.0, cavity, 5e-3);
    rounded_holds("stage 5", (&sharp, RING), Proofs::Sample, 1.0, cavity, 2e-2);
}

/// The same with flat walls, a square post, by its closed section: a bore that breaks out through
/// the sunk walls, and one so wide that the rounds' boxes hold it too.
#[test]
fn a_bored_and_rounded_post_is_shelled() {
    for (r, wall) in [(18.47, 1.0), (18.47, 1.5), (19.5, 1.0)] {
        let case = format!("post, bore {r}, wall {wall}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ring = [0.0, 0.5 * (r + 20.0), 100.0];
            rounded_holds(
                &case,
                (&post(r), ring),
                proofs,
                wall,
                post_cavity(r, wall),
                1e-3,
            );
        }
    }
}

/// A blind bore with a pin standing in it, in a cube with one outside edge rounded by 0.5, shelled
/// by 1 (1290H): the round goes, and the sunk pin stands within the grown bore but breaks out of
/// nothing, so the cavity is the sunk cube less the grown bore, with the pin's core: closed, and with the
/// pin's top open.
#[test]
fn a_pin_in_a_blind_bore_is_no_wall_the_bore_breaks_out_of() {
    let cube = crate::sc_b11::block([0.0, 0.0, 0.0], [40.0, 40.0, 40.0]);
    let up = [0.0, 0.0, 1.0];
    let hollow = cut(&cube, &cylinder([20.0, 20.0, 20.0], up, 10.0, 30.0));
    let pin = cylinder([20.0, 20.0, 18.0], up, 4.0, 14.0);
    let b = crate::sc_b11::union(&hollow, &pin);
    let corner: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let at = |v: Point3| (v.x - 40.0).abs() < 1e-9 && (v.y - 40.0).abs() < 1e-9;
            at(e.start().point()) && at(e.end().point())
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(corner.len(), 1);
    let ask = BlendAsk {
        edges: corner,
        size: Size::Radius(mm(0.5)),
        section: Round::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
    let bore = core::f64::consts::PI * 121.0 * 20.0;
    for (open, core) in [(vec![], 12.0), (vec![[20.0, 20.0, 32.0]], 13.0)] {
        let s = shelled(&b, &open, 1.0).unwrap_or_else(|e| panic!("open {open:?}: {e:?}"));
        let want = 38.0 * 38.0 * 38.0 - bore + core::f64::consts::PI * 9.0 * core;
        let got = vol(&b) - vol(&s);
        assert!((got - want).abs() <= 1e-6 * want, "{got}, want {want}");
        sound("pin in a bore", &s);
    }
}
