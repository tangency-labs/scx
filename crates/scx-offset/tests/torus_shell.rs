// Written for solidcorex. Apache-2.0.
//! Rows PF5781 and PF5782 (a user's torus-and-ball part, reduced to plain values): a ring
//! torus about z (major 10, minor 9) united with the ball of radius 10 at its centre meets it
//! in two sharp concave valleys (rho 5.95, z +-8.0372570). Shelled 2 inward, each valley's
//! walls (the tube of minor 7, the ball of radius 8) meet in a sharp cavity ridge (rho 5.75,
//! z +-5.5621433). The tube is the torus's own whole tube, so its offset continues on the
//! torus of minor 7 past its face's end to the ridge, as the pin's does (a side where the
//! surface closes is never extended): never Ruled, as a round's partial tube is (row PF5101).
//! The part is a solid of revolution, so the shell is the revolved 2D erosion of its meridian
//! section; a half cut through the axis and opened there is half of it.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::Turn;
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cos, hypot, sin};
use scx_num::frame::Sense;
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc_b11::{
    block, cut, face_at, fillet, frame, p2, shelled, solid_shells, sound, sphere, torus, union,
    vol, with_cx,
};

/// #657. A wall just short of the tube radius leaves a very thin complete torus.
/// Check the tessellator on the primitives as well as both operations that produce it.
mod thin_ring {
    use super::*;
    use crate::sc_b11::{at, mm};
    use scx_brep::op::{Cx, NoTrace, Settings};
    use scx_num::cert::Proofs;
    use scx_offset::{Join, offset_faces, shell};
    use scx_tess::{Mesh, TessSpec, display_plan, face_id, tessellate};
    use std::collections::BTreeSet;

    fn mesh(b: &Brep, chord: f64, proofs: Proofs) -> Mesh {
        let spec = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let (budget, stop) = (&mut Budget::new(1_000_000), &Stop::new());
        if proofs == Proofs::Prove {
            return tessellate(b, &spec, budget, stop).unwrap();
        }
        let (plan, stats) = display_plan(b, &spec, proofs, budget, stop).unwrap();
        assert!(plan.is_whole(), "{:?}", plan.unmeshed);
        assert!(stats.over_chord.is_empty(), "{:?}", stats.over_chord);
        assert!(stats.folds_held.is_empty(), "{:?}", stats.folds_held);
        plan.mesh().clone()
    }

    /// Distance to the generating circle in the meridian, independent of the mesh's
    /// parameterisation and error estimate. Check both seam wraps by vertex index.
    fn check_ring(b: &Brep, m: &Mesh, major: f64, tube: f64, chord: f64, cap: usize) {
        assert_eq!(m.triangles.len(), m.normals.len());
        assert_eq!(m.triangles.len(), m.face_of.len());
        assert_eq!(m.chord_bound.len(), b.faces().len());
        let mut target = None;
        for &(id, bound) in &m.chord_bound {
            assert!(bound.mm() <= chord, "{bound:?} vs {chord}");
            let Surface::Torus(t) = b.face(face_id(id)).unwrap().surface() else {
                panic!("expected a torus");
            };
            if (t.minor().mm() - tube).abs() <= 1e-12 {
                assert!(target.replace(id).is_none());
            }
        }
        let id = target.unwrap();
        let mut directed = BTreeSet::new();
        let mut vertices = BTreeSet::new();
        let mut count = 0;
        for ((&tri, ns), &face) in m.triangles.iter().zip(&m.normals).zip(&m.face_of) {
            if face != id {
                continue;
            }
            let [a, b, c] = tri.map(|i| m.positions[i as usize]);
            count += 1;
            let normal = (b - a).cross(c - a);
            assert!(ns.iter().all(|&n| normal.dot(n) > 0.0));
            let [i, j, k] = tri;
            for edge in [(i, j), (j, k), (k, i)] {
                assert!(directed.insert(edge), "duplicate {edge:?}");
                vertices.insert(edge.0);
            }
            for i in 0..=8 {
                for j in 0..=8 - i {
                    let p = a + (b - a) * (f64::from(i) / 8.0) + (c - a) * (f64::from(j) / 8.0);
                    let miss = (hypot(hypot(p.x, p.y) - major, p.z) - tube).abs();
                    assert!(miss <= chord, "R={major}, r={tube}, miss {miss} > {chord}");
                }
            }
        }
        assert!(
            count > 0 && count <= cap,
            "R={major}, r={tube}: {count} triangles"
        );
        assert!(directed.iter().all(|&(i, j)| directed.contains(&(j, i))));
        assert_eq!(vertices.len() + count, directed.len() / 2);
    }

    #[test]
    fn fewer_triangles_as_the_tube_gets_thinner() {
        // The display's counts are the pin's grid (11,264 triangles at 1 mm): a display mesh
        // does not take the proved mesh's steps, which are finer there.
        let chord = 0.0057;
        for (r, proved, display) in [
            (1.0, 16_384, 12_000),
            (0.1, 4096, 4096),
            (0.03, 4096, 2304),
            (0.01, 2048, 1024),
            (0.003, 1024, 1024),
            (0.001, 1024, 1024),
        ] {
            let b = torus([0.0; 3], 10.0, r);
            for (proofs, cap) in [(Proofs::Sample, display), (Proofs::Prove, proved)] {
                let m = mesh(&b, chord, proofs);
                check_ring(&b, &m, 10.0, r, chord, cap);
            }
        }
    }

    #[test]
    fn a_shell_and_an_inward_offset_keep_the_last_ten_thousandth() {
        let doc = Document::default();
        let small = 1e-4;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            for (major, tube, hollow) in [(10.0, 3.0, true), (5.0, 2.0, false)] {
                let ring = scx_make::torus(&at([0.0; 3]), mm(major), mm(tube), cx).unwrap();
                let by = mm(small - tube);
                let b = if hollow {
                    shell(&ring.body, &[], by, Join::Extend, cx).unwrap().body
                } else {
                    offset_faces(&ring.body, &[(ring.faces.face, by)], Join::Extend, cx)
                        .unwrap()
                        .body
                };
                let section = if hollow {
                    tube * tube - small * small
                } else {
                    small * small
                };
                let want = 2.0 * PI * PI * major * section;
                let got = vol(&b);
                assert!(
                    (got - want).abs() <= 1e-8 * want,
                    "{proofs:?}: {got} vs {want}"
                );
                let chord = (b.span() * 2e-4).max(2e-5);
                let m = mesh(&b, chord, proofs);
                check_ring(&b, &m, major, small, chord, 2048);
            }
        }
    }
}

/// The closed forms below are given to 1e-6; the volume is integrated to 1e-12 relative.
const CLOSE: f64 = 1e-6;

/// The bottom valley, where the round goes.
const LOW: [f64; 3] = [-5.95, 0.0, -8.037_256_994_771_287];
/// The top valley.
const HIGH: [f64; 3] = [-5.95, 0.0, 8.037_256_994_771_287];
/// A point of the section face of the half `x <= 0`.
const SECTION: [f64; 3] = [0.0, -8.141_016, 0.093_398];

fn part() -> Brep {
    union(&torus([0.0; 3], 10.0, 9.0), &sphere([0.0; 3], 10.0))
}

/// The half `x <= 0`, as a split by the plane `x = 0` keeps it.
fn half(b: &Brep) -> Brep {
    cut(b, &block([0.0, -30.0, -30.0], [30.0, 60.0, 60.0]))
}

fn area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// The chamfered part's volume, the closed form `16625.157135`, wherever the body does not
/// owe `Owed::HeldRevolutionFit`: the held chamfer about the axis is built as the net fitted
/// through its held stations (row PF1992, PF5146), 4.5e-6 under the exact cone, the fit owed
/// until the held revolution's net is exact (row PF6261).
fn chamfered_part(whole: &Brep) {
    let owes = whole
        .noted()
        .iter()
        .any(|b| b.owed() == Some(scx_num::cert::Owed::HeldRevolutionFit));
    if !owes {
        close(vol(whole), 16_625.157_135, "the chamfered part");
    }
}

fn close(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= CLOSE, "{what}: {got} against {want}");
}

/// The area of the torus (major `big`, minor `r`) and the ball of radius `s` about its centre
/// that lies outside the other: the tube's band round its outside between the circles where
/// they meet (`2 pi r (big a + r (sin a - sin -a))` for the half-angle `a` about the tube's
/// centre), and the ball's two caps beyond them (`2 pi s h` each).
fn ring_and_ball_area(big: f64, r: f64, s: f64) -> f64 {
    let rho = (s * s - r * r + big * big) / (2.0 * big);
    let z = (s * s - rho * rho).sqrt();
    let a = atan2(z, rho - big);
    2.0 * PI * r * (big * 2.0 * a + 2.0 * r * sin(a)) + 2.0 * (2.0 * PI * s * (s - z))
}

/// PF5781: the closed shell 2 inward is the part less the union of the torus of minor 7 and
/// the ball of radius 8: `16603.948787 - 10474.825208` (the pin builds the same, area
/// 6150.096). Before the fix the tube's offset ran on straight past its face's end, and each
/// ridge came out at rho 5.661, z 5.652, off the tube of minor 7: 2.0300 short per ridge.
#[test]
fn a_torus_and_ball_shelled_closed_meet_in_sharp_ridges_on_the_tube() {
    let b = part();
    close(vol(&b), 16_603.948_787, "the part");
    let s = shelled(&b, &[], 2.0).unwrap();
    sound("closed shell", &s);
    assert_eq!(solid_shells(&s), 2, "the skin and the cavity");
    close(vol(&s), 16_603.948_787 - 10_474.825_208, "closed shell");
    let want = ring_and_ball_area(10.0, 9.0, 10.0) + ring_and_ball_area(10.0, 7.0, 8.0);
    assert!(
        (area(&s) - want).abs() <= 1e-9 * want,
        "{} against {want}",
        area(&s)
    );
    assert!((want - 6150.096).abs() < 5e-4, "the pin's area: {want}");
    // the cavity's tube is the exact torus of minor 7
    assert!(
        s.faces().any(
            |f| matches!(f.surface(), Surface::Torus(t) if (t.minor().mm() - 7.0).abs() < 1e-12)
        )
    );
}

/// PF5781 with the bottom valley rounded 2: one sharp ridge left, `6103.405470` (pin same).
#[test]
fn a_torus_and_ball_one_valley_rounded_shelled_closed() {
    let b = fillet(&part(), &[LOW], 2.0);
    close(vol(&b), 16_610.046_278, "the rounded part");
    let s = shelled(&b, &[], 2.0).unwrap();
    sound("closed shell", &s);
    close(vol(&s), 6_103.405_470, "closed shell");
}

/// PF5782: the half `x <= 0` with the bottom valley rounded 2, shelled 2 inward open at its
/// section: `(16610.046278 - 10506.640808) / 2`, 9 faces (pin same). It was refused
/// (`TopologyChanges`) where the top ridge crosses the section, as the half's torus face, a
/// new face of the cut, had lost the whole tube it was made over and its offset ran on
/// straight. The cut's face keeps it now.
#[test]
fn a_torus_and_ball_half_one_valley_rounded_shells_open() {
    let b = half(&fillet(&part(), &[LOW], 2.0));
    let tube = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(t) if (t.major().mm() - 10.0).abs() < 1e-12))
        .unwrap();
    let made = tube.record().made_box().unwrap();
    assert!(
        made.y_max() - made.y_min() >= 1.0,
        "the whole tube: {made:?}"
    );
    let s = shelled(&b, &[SECTION], 2.0).unwrap();
    sound("open half", &s);
    close(vol(&s), 3_051.702_735, "open half");
    assert_eq!(s.faces().count(), 9);
}

/// The controls of PF5782: both valleys sharp (`3064.561789`) and both rounded 2
/// (`3038.843681`), each the pin's too.
#[test]
fn a_torus_and_ball_half_sharp_or_both_rounded_shells_open() {
    for (name, b, want) in [
        ("sharp", half(&part()), 3_064.561_789),
        (
            "both rounded",
            half(&fillet(&part(), &[LOW, HIGH], 2.0)),
            3_038.843_681,
        ),
    ] {
        let s = shelled(&b, &[SECTION], 2.0).unwrap();
        sound(name, &s);
        close(vol(&s), want, name);
    }
}

/// The face the half's cut made of the torus keeps no box it was not made over: a round's
/// tube, made by the blend, keeps its own region only, so it still runs on straight past its
/// tube's end (row PF5101).
#[test]
fn a_rounds_tube_cut_in_half_keeps_its_own_region() {
    let b = half(&fillet(&part(), &[LOW], 2.0));
    let round = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(t) if (t.minor().mm() - 2.0).abs() < 1e-12))
        .unwrap();
    let made = round.record().made_box().unwrap();
    assert!(
        made.y_max() - made.y_min() < 0.5,
        "the round's own tube: {made:?}"
    );
}

/// The chamfer's cone (the top valley chamfered 1, each setback 1 along its face: ruling D59)
/// and its offset 2 into the material, read in the meridian half-plane: the line through the
/// setback points `(5.117888, 8.591113)` on the ball and `(6.866166, 8.436770)` on the tube,
/// arc 1 round each circle from the edge `(5.95, 8.037257)`, moved 2 along its
/// normal, meets the ball of radius 8 and the tube of minor 7 at these points (row PF5784,
/// Brett's `case_27` note "should be cone?").
const INNER_LINE: [[f64; 2]; 2] = [
    [4.460_001_704_751_428, 6.641_414_366_956_361],
    [7.169_507_307_447_178, 6.402_211_423_985_082],
];

/// The cone faces of `s` whose line in the half-plane `y = 0`, `x >= 0` passes through both
/// `line` points (to 1e-9).
fn cones_through(s: &Brep, line: [[f64; 2]; 2]) -> Vec<scx_surface::Cone> {
    s.faces()
        .filter_map(|f| match f.surface() {
            Surface::Cone(c)
                if line.iter().all(|&[rho, z]| {
                    c.closest(scx_num::vector3d::Point3::new(rho, 0.0, z))
                        .distance()
                        < 1e-9
                }) =>
            {
                Some(*c)
            }
            _ => None,
        })
        .collect()
}

/// PF5784 (X, beyond the pin): the user's part (`case_27`) as plain values: the bottom valley
/// rounded 2, the top valley chamfered 1, the half `x <= 0` shelled 2 open at its section.
/// The chamfer is a cone about the part's axis, and a cone's offset about its own axis is a
/// cone, so the cavity's wall under the chamfer is the exact Cone of the same half-angle
/// through `INNER_LINE`. The pin builds the same solid with its chord setback (3037.338491023,
/// Full valid; docs/12 `chamfer-section-chord-setback`) but writes
/// every cavity face of the open half as a rational spline, that wall included
/// (docs/12 `open-shell-cavity-faces-as-splines`). The volume is the revolved 2D erosion of
/// the meridian, `(16625.157135 - 10550.473284) / 2` with the setbacks along the faces (the
/// drop's closed form, Green's theorem round the meridian with exact arcs); the closed shell,
/// where the pin keeps its cone too, is `6074.683851`.
#[test]
fn a_chamfered_valley_shelled_keeps_its_wall_a_cone() {
    let whole = crate::sc_b11::chamfer(&fillet(&part(), &[LOW], 2.0), &[HIGH], 1.0);
    chamfered_part(&whole);
    let outer: Vec<_> = whole
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cone(c) => Some(*c),
            _ => None,
        })
        .collect();
    assert_eq!(outer.len(), 1, "the chamfer is one cone");
    for (name, b, open, want, faces) in [
        ("closed", whole.clone(), vec![], 6_074.683_851, 10),
        ("open half", half(&whole), vec![SECTION], 3_037.341_925, 11),
    ] {
        let s = shelled(&b, &open, 2.0).unwrap();
        sound(name, &s);
        close(vol(&s), want, name);
        assert_eq!(s.faces().count(), faces, "{name}");
        let inner = cones_through(&s, INNER_LINE);
        assert_eq!(
            inner.len(),
            1,
            "{name}: the cavity's chamfer wall is a cone"
        );
        assert!(
            (inner[0].half_angle() - outer[0].half_angle()).abs() < 1e-12,
            "{name}: the offset keeps the half-angle: {:?} {:?}",
            inner[0],
            outer[0]
        );
        // nothing of the cavity is free-form
        assert!(
            s.faces().all(|f| !matches!(f.surface(), Surface::Nurbs(_))),
            "{name}"
        );
    }
}

/// A point of the bottom cap, the ball's face below the lower valley (row PF6241).
const CAP: [f64; 3] = [0.6, 0.8, -9.949_874_371_066_2];
/// A point of the torus's face, 0.5 rad above its outer equator, 0.3 rad round the axis.
const TUBE: [f64; 3] = [
    17.098_844_683_603_89,
    5.289_292_487_083_472,
    4.314_829_847_437_827,
];
/// A point of the lower valley's round (radius 2, its centre circle at rho 6.15, z
/// -10.304247), half-way between its ends in the meridian, 0.3 rad round the axis.
const ROUND: [f64; 3] = [
    5.703_093_673_279_27,
    1.764_173_608_064_579,
    -8.312_388_268_653_148,
];

/// PF6241: the part opened at its bottom cap and shelled 2 (1 and 3) inward. Each wall's
/// offset ends on the open face's surface, the ball of radius 10, where it reaches it: the
/// tube of minor `9 - t` meets the ball at rho `(100 - (9 - t)^2 + 100) / 20` (7.55 at t 2),
/// below the equator. The cavity is bounded, round the meridian, by the ball from the axis to
/// that circle, the tube of minor `9 - t` round its outside to the ridge, and the ball of
/// radius `10 - t`: the volume is the part less it, Green's theorem round the meridian with
/// exact arcs (the drop's `expect.py` method). 5 faces: the tube and the top cap, their
/// offsets, and the rim on the ball. The pin builds the same (`5798.945109` at t 2).
#[test]
fn a_torus_and_ball_opened_at_its_bottom_cap_ends_its_walls_on_the_ball() {
    let b = part();
    for (t, want) in [
        (1.0, 3_113.420_613),
        (2.0, 5_798.945_109),
        (3.0, 8_087.853_525),
    ] {
        let s = shelled(&b, &[CAP], t).unwrap();
        sound("open at the bottom cap", &s);
        close(vol(&s), want, "open at the bottom cap");
        assert_eq!(s.faces().count(), 5, "t {t}");
        assert_eq!(solid_shells(&s), 1, "t {t}");
        // the rim: the tube of minor 9 - t meets the ball below the equator
        let rho = (200.0 - (9.0 - t) * (9.0 - t)) / 20.0;
        let z = -(100.0 - rho * rho).sqrt();
        assert!(
            s.vertices().any(|v| {
                let p = v.point();
                (hypot(p.x, p.y) - rho).abs() < 1e-9 && (p.z - z).abs() < 1e-9
            }),
            "t {t}: a vertex on the rim at rho {rho}, z {z}"
        );
    }
}

/// PF6248: the bottom valley rounded 2, the part opened at its bottom cap alone. The round is
/// tangent to the opened ball, so its wall ends where the offset round does, on the ball of
/// radius `10 - t`, and a wall square to both runs from the cap's own edge to it: the whole
/// cap is open, no lip of it left. The volumes are Green's theorem round the meridian with
/// exact arcs (the cap's ball to its edge, the square wall's segment, the round's tube of
/// minor `2 + t`, the tube of minor `9 - t`, the ball of radius `10 - t`), and the pin's.
#[test]
fn a_rounded_valley_opened_at_its_ball_ends_its_wall_square_to_the_cap() {
    let b = fillet(&part(), &[LOW], 2.0);
    for (t, want) in [
        (1.0, 3_167.664_198),
        (2.0, 5_958.974_655),
        (3.0, 8_401.973_788),
    ] {
        let s = shelled(&b, &[CAP], t).unwrap();
        sound("rounded, open at the cap", &s);
        close(vol(&s), want, "rounded, open at the cap");
        assert_eq!(solid_shells(&s), 1, "t {t}");
        // the cap's own edge: the round's centre circle at rho 6.15, scaled onto the ball
        let rho = 6.15 * 10.0 / 12.0;
        for r in [10.0, 10.0 - t] {
            let at = rho * r / 10.0;
            assert!(
                s.vertices().any(|v| {
                    let p = v.point();
                    (hypot(p.x, p.y) - at).abs() < 1e-7 && p.z < 0.0
                }),
                "t {t}: a vertex on the square wall at rho {at}"
            );
        }
    }
}

/// `b` with the face at `q` recorded the other way over: its surface reversed, its two sides
/// swapped and its loops run the other way. The same solid.
fn turned_over(b: &Brep, q: [f64; 3]) -> Brep {
    let (f, doc) = (face_at(b, q), Document::default());
    let mut d = b.edit();
    d.edit_face(f, |r| {
        r.surface = r.surface.reversed(ParamAxis::V).0;
        r.sides.swap(0, 1);
        for l in &mut r.loops {
            l.uses.reverse();
            for u in &mut l.uses {
                u.sense = match u.sense {
                    Sense::Forward => Sense::Reversed,
                    Sense::Reversed => Sense::Forward,
                };
            }
        }
    })
    .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    d.finish_checking_all(&doc).unwrap().0
}

/// PF6248's part with the ball's cap, or the round beside it, recorded backwards: the same
/// solid, and the same shell.
#[test]
fn a_round_beside_an_open_ball_is_read_whichever_way_a_face_is_recorded() {
    let b = fillet(&part(), &[LOW], 2.0);
    let (cz, up) = (-(144.0_f64 - 6.15 * 6.15).sqrt(), 0.3_f64);
    // the round's own middle, about its centre circle (6.15, cz)
    let to = |c: [f64; 2]| {
        let (x, z) = (c[0] - 6.15, c[1] - cz);
        [x / hypot(x, z), z / hypot(x, z)]
    };
    let (m, n) = (to([0.0, 0.0]), to([10.0, 0.0]));
    let (x, z) = (m[0] + n[0], m[1] + n[1]);
    let l = hypot(x, z);
    let rho = 6.15 + 2.0 * x / l;
    let round = [rho * cos(up), rho * sin(up), cz + 2.0 * z / l];
    for (what, q) in [("the cap", CAP), ("the round", round)] {
        let s = shelled(&turned_over(&b, q), &[CAP], 2.0).unwrap();
        sound(what, &s);
        close(vol(&s), 5_958.974_655, what);
    }
}

/// A ball of 10 and a tube of 2 inside it, tangent at 45 degrees and both trimmed back below
/// the ring, over a flat foot: the material runs out in a cusp there. Opened at the ball by a
/// wall of 0.5, the tube's wall runs on to the ball, and no square wall belongs at the cusp.
/// The expected volume is Green's theorem round the meridian.
#[test]
fn a_cusp_between_a_ball_and_a_tube_is_no_round_running_on() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let (k, tip) = (8.0 * h, p2(10.0 * h, 10.0 * h));
    let profile = vec![
        Segment::arc(p2(k, k), tip, p2(k, k - 2.0), Sense::Reversed),
        Segment::line(p2(k, k - 2.0), p2(k, 0.0)),
        Segment::line(p2(k, 0.0), p2(10.0, 0.0)),
        Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), tip, Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    // the profile's y up the z axis
    let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = with_cx(|cx| {
        scx_make::revolve(&region, &axis, Turn::Full, cx)
            .unwrap()
            .body
    });
    close(vol(&b), 905.739_379_218, "the cusped body");
    let s = shelled(&b, &[[10.0 * cos(0.2), 0.0, 10.0 * sin(0.2)]], 0.5).unwrap();
    sound("the cusped body, open at its ball", &s);
    close(
        vol(&s),
        250.035_180_912,
        "the cusped body, open at its ball",
    );
}

/// PF6248 with the top valley chamfered 1 as well: the square wall at the cap, and the
/// chamfer's offset line between the tube of minor 7 and the ball of radius 8 at the top.
/// Green's theorem round the meridian gives 5930.253036177; the pin builds 5930.246167,
/// 6.9e-3 less.
#[test]
fn a_rounded_and_a_chamfered_valley_opened_at_the_ball_alone() {
    let b = crate::sc_b11::chamfer(&fillet(&part(), &[LOW], 2.0), &[HIGH], 1.0);
    let s = shelled(&b, &[CAP], 2.0).unwrap();
    sound("rounded and chamfered, open at the cap", &s);
    close(
        vol(&s),
        5_930.253_036,
        "rounded and chamfered, open at the cap",
    );
    assert_eq!(solid_shells(&s), 1);
}

/// PF6241, the user's part (`case_27`, variant `open_botcap`) as plain values: the bottom
/// valley rounded 2, the top valley chamfered 1, the closed part opened at its bottom cap
/// and shelled 2, with SolidCraft's Tangent Chain on. The round is tangent to the cap and to
/// the tube, so the chain opens the cap, the round and the torus: only the top cap and the
/// chamfer keep walls. The cavity's boundary round the meridian is the opened faces
/// themselves up to where the chamfer's offset line (through `INNER_LINE`), run on, meets
/// the tube of minor 9 (rho 17.104433, z 5.525128), then that line and the ball of radius 8:
/// `1938.584512593` (Green's theorem round the meridian with exact arcs, the chamfer's
/// setbacks 1 along each face, D59), 5 faces, nothing below z 5.525128. It is the drop's
/// `1938.584513` (its bbox z 5.5..10): right for the faces opened, no partial shell. The pin
/// refuses it (`EdgeVanishes`).
#[test]
fn the_users_part_opened_at_its_bottom_cap_with_its_tangent_chain() {
    let whole = crate::sc_b11::chamfer(&fillet(&part(), &[LOW], 2.0), &[HIGH], 1.0);
    chamfered_part(&whole);
    let s = shelled(&whole, &[CAP, ROUND, TUBE], 2.0).unwrap();
    sound("tangent chain", &s);
    close(vol(&s), 1_938.584_513, "tangent chain");
    assert_eq!(s.faces().count(), 5);
    assert_eq!(solid_shells(&s), 1);
    let low = s
        .vertices()
        .map(|v| v.point().z)
        .fold(f64::INFINITY, f64::min);
    assert!(
        (low - 5.525_127_649_906_239).abs() < 1e-9,
        "lowest vertex {low}"
    );
}

/// PF6241: the part opened at its bottom cap and its torus keeps only its top cap's wall:
/// the ball's band between radii 8 and 10 above the tube of minor 9 (which meets the ball of
/// radius 8 at rho 4.15), `174.903182641`, 3 faces (Green's theorem round the meridian). The
/// pin builds 2909.286502, valid but wrong (docs/12 `open-tube-shell-keeps-cap-wall-wrong`).
#[test]
fn a_torus_and_ball_opened_at_its_cap_and_tube_keeps_the_top_caps_wall() {
    let s = shelled(&part(), &[CAP, TUBE], 2.0).unwrap();
    sound("cap and tube open", &s);
    close(vol(&s), 174.903_182_641, "cap and tube open");
    assert_eq!(s.faces().count(), 3);
}

/// Row PF12617: the closed shell of the ring and the ball is one body whichever of the two is
/// named first in the union. With the ball first, the ring is the second operand, and its face had
/// lost the whole tube it was made over: the hollow's tube ran on straight past its face's end, and
/// each ridge took 2.0300 too much.
#[test]
fn a_ball_and_torus_united_the_other_way_round_shell_the_same() {
    let b = union(&sphere([0.0; 3], 10.0), &torus([0.0; 3], 10.0, 9.0));
    let tube = (b.faces())
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap();
    let made = tube.record().made_box().unwrap();
    assert!(made.y_max() - made.y_min() >= 1.0, "{made:?}");
    let s = shelled(&b, &[], 2.0).unwrap();
    sound("closed shell", &s);
    close(vol(&s), 16_603.948_787 - 10_474.825_208, "closed shell");
}

/// Row PF12617 (issue #3301): a pipe bend of radius 20 and tube radius 7 about z, from -85 to 85
/// degrees, runs through a plate 10 x 50 x 50 that stands at x 12 to 22.
mod bend_through_a_plate {
    use super::*;
    use crate::sc_b11::{extrude_xy, frame, mm, polygon};

    /// The bend, its ring's seam `turn` degrees round from +x.
    fn bend(turn: f64) -> Brep {
        let (t, a) = (turn.to_radians(), 85f64.to_radians());
        let at = frame([0.0; 3], [0.0, 0.0, 1.0], [cos(t), sin(t), 0.0]);
        let ring = with_cx(|cx| scx_make::torus(&at, mm(20.0), mm(7.0), cx).unwrap().body);
        let (x, y) = (60.0 * cos(a), 60.0 * sin(a));
        let beyond = [[0.0, 0.0], [x, y], [-60.0, 60.0], [-60.0, -60.0], [x, -y]];
        cut(&ring, &extrude_xy(polygon(&beyond), -12.0, 12.0))
    }

    fn plate() -> Brep {
        block([12.0, -25.0, -25.0], [10.0, 50.0, 50.0])
    }

    /// The bend's end at 85 degrees, where it is open.
    fn end() -> [f64; 3] {
        let a = 85f64.to_radians();
        [20.0 * cos(a), 20.0 * sin(a), 1.0]
    }

    /// Shelled `wall` (below 0: outward) and checked: every wall of the bend, the hollow's too, is on
    /// its ring's own torus, and the volume is `want`.
    fn shell_is(b: &Brep, wall: f64, want: f64, what: &str) {
        let s = shelled(b, &[end()], wall).unwrap();
        sound(what, &s);
        assert_eq!(s.faces().count(), 21, "{what}");
        let tubes = |r: f64| {
            (s.faces())
                .filter(|f| {
                    matches!(f.surface(), Surface::Torus(t) if (t.minor().mm() - r).abs() < 1e-12)
                })
                .count()
        };
        assert_eq!((tubes(7.0), tubes(7.0 - wall)), (3, 3), "{what}");
        close(vol(&s), want, what);
    }

    /// The body less the plate and the tube each moved 1.2 in, worked out by slices square to z (each a
    /// ring's sector cut by the plate's planes): `8793.003226`, wherever the ring's seam lies and
    /// whichever of the two is named first. The hollow's middle piece of the bend had run on straight
    /// past its face's ends (0.2202 too much taken), and where the seam lay at or near the closed end the
    /// shell was not decided in minutes.
    #[test]
    fn its_shell_is_one_body_wherever_the_seam_lies() {
        for turn in [0.0, 35.128, 90.0, 120.0, -45.0, -85.0, -150.0] {
            let b = union(&plate(), &bend(turn));
            close(vol(&b), 29_417.985_746_893, "the part");
            shell_is(&b, 1.2, INWARD, &format!("seam at {turn}"));
        }
    }

    #[test]
    fn its_shell_is_the_same_with_the_bend_named_first() {
        for turn in [0.0, -85.0] {
            let b = union(&bend(turn), &plate());
            shell_is(&b, 1.2, INWARD, &format!("bend first, seam at {turn}"));
        }
    }

    /// Grown 1.2 outward, the open end in its plane.
    #[test]
    fn its_outward_shell_keeps_the_tube_too() {
        for turn in [0.0, -85.0] {
            let b = union(&plate(), &bend(turn));
            shell_is(&b, -1.2, OUTWARD, &format!("outward, seam at {turn}"));
        }
    }

    /// Row PF12807: the plate's side at y = 15 cuts the bend, so the plane at x = 22 cuts the ring once
    /// at the plate and once more past the plate's edge. Traced, such
    /// pairs of a side and the ring made this shell cost twice what it did before PF12617.
    #[test]
    fn a_plate_that_ends_inside_the_bend_is_shelled() {
        let plate = block([12.0, -25.0, -25.0], [10.0, 40.0, 50.0]);
        for turn in [0.0, -85.0] {
            let s = shelled(&union(&plate, &bend(turn)), &[end()], 1.2).unwrap();
            let what = format!("side in the bend, seam at {turn}");
            sound(&what, &s);
            close(vol(&s), 7_623.355_475_387, &what);
        }
    }

    /// Row PF12617: a part read from its record keeps no box. Its pieces in a union are then made over
    /// what its faces were in the part, whichever operand it is; a face not cut keeps none.
    #[test]
    fn a_part_read_from_its_record_was_made_as_it_was_read() {
        let doc = Document::default();
        let read = |b: &Brep| {
            let bytes = scx_record::encode(b).unwrap();
            scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap()
        };
        let part = read(&bend(-85.0));
        assert!(part.faces().all(|f| f.record().made_box().is_none()));
        let tube = |b: &Brep| {
            let mut boxes: Vec<_> = (b.faces())
                .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                .map(|f| f.record().made_box())
                .collect();
            assert_eq!(boxes.len(), 3);
            boxes.dedup();
            boxes
        };
        let was = part
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap();
        let want = vec![was.uv_extent()];
        assert_eq!(tube(&union(&plate(), &part)), want);
        assert_eq!(tube(&union(&part, &plate())), want);
        // The bend's ends, planes the plate doesn't reach.
        let flat = |b: &Brep| {
            (b.faces())
                .filter(|f| matches!(f.surface(), Surface::Plane(_)))
                .filter(|f| f.record().made_box().is_none())
                .count()
        };
        assert_eq!(flat(&union(&plate(), &part)), flat(&union(&part, &plate())));
    }

    /// Row PF12617: where a piece's face was made is read once, and paid for: nothing where the face keeps
    /// its box, a search along each traced edge where it keeps none, all of it or a refusal.
    #[test]
    fn where_a_face_was_made_is_paid_for() {
        let b = union(&plate(), &bend(0.0));
        let kept = (b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap())
        .record();
        let read = |r: &scx_brep::FaceRecord, grant: u64| {
            let mut budget = Budget::new(grant);
            (
                r.made_for_pieces_within(&mut budget, &Stop::new()),
                budget.used(),
            )
        };
        assert_eq!(read(kept, 0), (Ok(kept.made_box()), 0));
        assert!(kept.made_box().is_some());
        // The same face with no box kept, each time read anew.
        let bare =
            || scx_brep::FaceRecord::new(kept.surface.clone(), kept.sides, kept.loops.clone());
        let (whole, cost) = read(&bare(), u64::MAX - 1);
        assert_eq!(whole.unwrap(), bare().uv_extent());
        assert!(cost > 0);
        assert!(read(&bare(), cost).0.is_ok());
        assert!(matches!(
            read(&bare(), cost - 1).0,
            Err(scx_curve::CurveError::Exhausted(_))
        ));
    }

    const INWARD: f64 = 8_793.003_225_717;
    const OUTWARD: f64 = 10_089.365_940_976;
}
