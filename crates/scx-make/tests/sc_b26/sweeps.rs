// Written for solidcorex. Apache-2.0.
//! SolidCraft kernel tests of PF3018 batch B26 whose result is a volume or a mesh of a body
//! built from makers and the Boolean:
//!
//! - `a_box_slid_aslant_through_the_interface` and `a_whole_turn_is_refused_by_name`
//!   (`crates/kernel-solidcore/src/swept_volume.rs`), over [`sweep_solid`]: the slide is held
//!   to the Minkowski sum's closed form `abc + ab v_z + ac v_y + bc v_x` (812, brep-bench's
//!   `swept/box-slid-aslant`); a turn of more than a whole one, which the pin refuses by name,
//!   is built here as the annulus the whole turn sweeps (see the test);
//! - `equal_bores_crossing_at_an_angle` (`issue_788_tests.rs`, #788): a block less two bores of
//!   one radius at 60 degrees, `side^3 - pi r^2 side - pi r^2 side / sin t + 16 r^3 / (3 sin t)`;
//! - `a_hole_far_below_the_tolerance_keeps_its_area` and `holes_and_trimmed_faces_are_watertight`
//!   (`display_plan_tests.rs`), over [`scx_tess::plan`]: the mesh of a plate with a hole far
//!   below the chord, and of a block and a cylinder with holes, is closed and outward, and holds
//!   the body's volume to the chord.

use core::f64::consts::PI;

use scx_make::{Motion, sweep_solid};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{Mesh, TessSpec, plan};

use super::{cuboid, cut, cyl, near, sound, volume, with_cx};

#[test]
fn a_box_slid_aslant_through_the_interface() {
    let b = cuboid([0.0; 3], [10.0, 6.0, 4.0]);
    let swept = with_cx(|cx| sweep_solid(&b, &Motion::Translate(Vec3::new(8.0, 5.0, 3.0)), cx))
        .unwrap()
        .body;
    sound("swept box", &swept);
    // the Minkowski sum of the box and the segment: abc + ab vz + ac vy + bc vx
    let want = 10.0 * 6.0 * 4.0 + 10.0 * 6.0 * 3.0 + 10.0 * 4.0 * 5.0 + 6.0 * 4.0 * 8.0;
    assert_eq!(want, 812.0);
    near("volume", volume(&swept), 812.0, 1e-9);
}

/// SolidCraft refuses a turn of 7 radians by name ("a whole turn"); scx's [`Motion::Turn`]
/// sweeps what a whole turn does for any angle past one. The box at x 5..6, y 0..1, z 0..1
/// reaches radii 5 to `sqrt 37` about the Z axis (the section is connected, so every radius
/// between is met), so the swept body is the annulus `pi (37 - 25)` high 1.
#[test]
fn a_whole_turn_is_refused_by_name() {
    let b = cuboid([5.0, 0.0, 0.0], [6.0, 1.0, 1.0]);
    let turn = |angle: f64| {
        with_cx(|cx| {
            sweep_solid(
                &b,
                &Motion::Turn {
                    origin: Point3::ORIGIN,
                    axis: Vec3::Z,
                    angle,
                },
                cx,
            )
        })
    };
    let swept = turn(7.0).unwrap().body;
    sound("whole turn", &swept);
    near("volume", volume(&swept), 12.0 * PI, 1e-9);
    // a whole turn and a turn of more than one sweep the same body
    let exact = turn(core::f64::consts::TAU).unwrap().body;
    near("whole turn", volume(&exact), 12.0 * PI, 1e-9);
}

#[test]
fn equal_bores_crossing_at_an_angle() {
    const SIDE: f64 = 45.0;
    // two infinite cylinders of radius r at angle t share 16 r^3 / (3 sin t)
    let (r, t) = (5.0f64, PI / 3.0);
    let block = cuboid([-SIDE / 2.0; 3], [SIDE / 2.0; 3]);
    let axis = [0.0, t.sin(), t.cos()];
    let first = cut(&block, &cyl([0.0, 0.0, -30.0], [0.0, 0.0, 1.0], r, 60.0));
    let base = [-30.0 * axis[0], -30.0 * axis[1], -30.0 * axis[2]];
    let body = cut(&first, &cyl(base, axis, r, 60.0));
    sound("crossed bores", &body);
    let (a, b) = (PI * r * r * SIDE, PI * r * r * SIDE / t.sin());
    let shared = 16.0 * r.powi(3) / (3.0 * t.sin());
    near(
        "60 degrees",
        volume(&body),
        SIDE.powi(3) - a - b + shared,
        1e-8,
    );
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(Length::from_mm(chord), Resolution::DEFAULT).unwrap()
}

fn meshed(b: &scx_brep::Brep, chord: f64) -> Mesh {
    plan(b, &spec(chord), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .0
}

/// The mesh's directed edges cancel in pairs: closed and consistently oriented.
fn assert_watertight(m: &Mesh, name: &str) {
    use std::collections::HashMap;
    let key = |i: u32| {
        let p = m.positions[i as usize];
        [
            (p.x + 0.0).to_bits(),
            (p.y + 0.0).to_bits(),
            (p.z + 0.0).to_bits(),
        ]
    };
    let mut uses: HashMap<([u64; 3], [u64; 3]), i32> = HashMap::new();
    for t in &m.triangles {
        for e in 0..3 {
            let (a, b) = (key(t[e]), key(t[(e + 1) % 3]));
            if a == b {
                continue;
            }
            *uses.entry((a, b)).or_default() += 1;
            *uses.entry((b, a)).or_default() -= 1;
        }
    }
    let open = uses.values().filter(|n| **n != 0).count();
    assert_eq!(open, 0, "{name}: {open} unmatched directed edges");
}

/// The mesh's signed volume and area.
fn measure(m: &Mesh) -> (f64, f64) {
    let (mut v, mut a) = (0.0, 0.0);
    for t in &m.triangles {
        let [p, q, r] = t.map(|i| m.positions[i as usize]);
        let (p, q, r) = (p.to_vec(), q.to_vec(), r.to_vec());
        v += p.dot(q.cross(r)) / 6.0;
        a += 0.5 * (q - p).cross(r - p).length();
    }
    (v, a)
}

/// A 1 mm hole through a 990 mm plate at a 2 mm chord: each rim edge is sampled to no more
/// than a quarter turn, so the hole keeps a polygon with area. Each half arc of the hole once
/// was one chord, two chords on one line: a hole of no area.
#[test]
fn a_hole_far_below_the_tolerance_keeps_its_area() {
    let plate = cuboid([0.0; 3], [990.0, 990.0, 10.0]);
    let r = 0.5;
    let axis = [495.0, 495.0, 0.0];
    let body = cut(&plate, &cyl([495.0, 495.0, -1.0], [0.0, 0.0, 1.0], r, 12.0));
    sound("plate with a small hole", &body);
    let m = meshed(&body, 2.0);
    // every mesh point at the hole's rim is on the hole's circle, and the chords between
    // neighbouring rim points span at most a quarter turn, r sqrt 2
    let on_rim: Vec<_> = m
        .positions
        .iter()
        .filter(|p| {
            let d = ((p.x - axis[0]).powi(2) + (p.y - axis[1]).powi(2)).sqrt();
            d < 2.0 * r
        })
        .collect();
    assert!(on_rim.len() >= 8, "{} points near the hole", on_rim.len());
    for p in &on_rim {
        let d = ((p.x - axis[0]).powi(2) + (p.y - axis[1]).powi(2)).sqrt();
        assert!((d - r).abs() < 1e-6, "{p:?} is not on the hole");
    }
    assert_watertight(&m, "plate with a small hole");
    // the hole's wall: pi * 1 * 10 less its chords' shortfall (a square: 2 sqrt 2 * 0.5 * 10 at
    // least)
    let (_, area) = measure(&m);
    let wall = area - 2.0 * (990.0 * 990.0 + 2.0 * 990.0 * 10.0) + 2.0 * PI * r * r;
    assert!(
        wall > 4.0 * 2f64.sqrt() * r * 10.0 * 0.99,
        "the hole's wall measures {wall}"
    );
}

#[test]
fn holes_and_trimmed_faces_are_watertight() {
    let tol = 0.01;
    let bx = cuboid([0.0; 3], [10.0, 10.0, 4.0]);
    let pin = cyl([5.0, 5.0, -1.0], [0.0, 0.0, 1.0], 2.0, 6.0);
    let holed = cut(&bx, &pin);
    sound("box with a hole", &holed);
    let m = meshed(&holed, tol);
    assert_watertight(&m, "box with a hole");
    let (v, a) = measure(&m);
    let want = 400.0 - PI * 4.0 * 4.0;
    // chord error tol over the surface: the volume is short by at most about area * tol
    assert!(
        (v - want).abs() <= a * tol * 1.5 + 1e-9 && v > 0.0,
        "box with a hole: {v} vs {want}"
    );
    // a cylinder with a cross hole: trimmed cylinder halves cut by the hole's wall
    let body = cut(
        &cyl([5.0, 5.0, -1.0], [0.0, 0.0, 1.0], 2.0, 6.0),
        &cyl([5.0, -1.0, 2.0], [0.0, 1.0, 0.0], 1.0, 12.0),
    );
    sound("cross hole", &body);
    let m = meshed(&body, tol);
    assert_watertight(&m, "cross hole");
    // against the body's own volume (no closed form for the two-cylinder intersection) and
    // against its mesh at a fifth of the tolerance
    let exact = volume(&body);
    let (coarse, _) = measure(&m);
    assert!(
        (coarse - exact).abs() < 0.01 * exact,
        "cross hole volume {coarse} vs {exact}"
    );
    let (fine, _) = measure(&meshed(&body, tol * 0.2));
    assert!(
        (coarse - fine).abs() < 0.01 * fine,
        "cross hole volume {coarse} vs {fine}"
    );
}
