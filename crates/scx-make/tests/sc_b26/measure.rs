// Written for solidcorex. Apache-2.0.
//! SolidCraft's measure tests of PF3018 batch B26 that read a made body's volume, area, moments
//! or counts, each held to a closed form worked out by hand (the volume of a frustum
//! `pi h (R^2 + R r + r^2) / 3`, Pappus for a ring, the moments of a cylinder), never to a
//! recorded figure:
//!
//! - `box_extrude_measures`, `cylinder_measures_match_analytic`,
//!   `measure_of_a_body_with_many_faces` and `region_with_hole`
//!   (`crates/kernel-solidcore/src/tests.rs`; its "merged" counts are the body's own counts
//!   in scx, which has no unmerged form);
//! - `cylinder_and_cone_volumes_far_from_the_origin`, `ring_volume_does_not_depend_on_placement`,
//!   `a_scaled_or_mirrored_body_integrates_its_own_inertia`, `levels_along_a_plane_are_the_bodys_own`
//!   and `selected_cylinder_faces_measure_their_exact_gap`
//!   (`crates/kernel-solidcore/src/measure.rs`);
//! - `a_box_scaled_or_sheared_keeps_its_planes` (`placement_tests.rs`, #14422);
//! - `the_flux_of_p_over_3_out_of_a_tetrahedron_is_its_volume` (`record_eval_tests.rs`), as the
//!   volume of a tetrahedron about the origin and about points far off it.

use core::f64::consts::{PI, TAU};

use scx_bodyq::{faces_contact, levels_along};
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Turn, polyhedron, revolve};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Aim, Surface};

use super::{
    at, boolean_of, cuboid, cyl, frame, mass, near, p2, polygon, prism, region, sound, volume,
    with_cx,
};

/// `b` moved by `a`.
fn moved(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The matrix `[x; y; z; origin]` of the pin's row convention: the images of the unit axes.
fn rows(x: [f64; 3], y: [f64; 3], z: [f64; 3], o: [f64; 3]) -> Affine {
    Affine::from_axes(
        Vec3::new(x[0], x[1], x[2]),
        Vec3::new(y[0], y[1], y[2]),
        Vec3::new(z[0], z[1], z[2]),
        Point3::new(o[0], o[1], o[2]),
    )
}

/// A profile `(r, z)` revolved a whole turn about the axis through `o` along world Z: its
/// plane is the world XZ plane (its y axis the world Z), at `o`.
fn revolved(o: [f64; 3], pts: &[[f64; 2]]) -> Brep {
    let r = region(polygon(pts), vec![]);
    with_cx(|cx| {
        revolve(
            &r,
            &frame(o, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            Turn::Full,
            cx,
        )
    })
    .unwrap()
    .body
}

fn rect(w: f64, h: f64) -> Vec<Segment> {
    polygon(&[[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]])
}

#[test]
fn box_extrude_measures() {
    let b = prism(&region(rect(40.0, 30.0), vec![]), &at([0.0; 3]), 0.0, 20.0);
    sound("box", &b);
    let m = mass(&b);
    near("volume", m.volume, 24000.0, 1e-9);
    near("area", m.area, 5200.0, 1e-9);
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (6, 12, 8)
    );
    let c = m.centroid().unwrap();
    assert!(
        (c.x - 20.0).abs() < 1e-6 && (c.y - 15.0).abs() < 1e-6 && (c.z - 10.0).abs() < 1e-6,
        "{c:?}"
    );
}

#[test]
fn cylinder_measures_match_analytic() {
    let disc = region(
        vec![Segment::circle(
            p2(0.0, 0.0),
            15.0,
            scx_num::frame::Sense::Forward,
        )],
        vec![],
    );
    let b = prism(&disc, &at([0.0; 3]), 0.0, 50.0);
    sound("cylinder", &b);
    let m = mass(&b);
    near("volume", m.volume, PI * 225.0 * 50.0, 1e-9);
    near(
        "area",
        m.area,
        2.0 * PI * 225.0 + 2.0 * PI * 15.0 * 50.0,
        1e-9,
    );
    // two closed circles and the side's seam; a vertex on each circle, three faces, one of
    // them the cylinder's wall
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (3, 3, 2)
    );
    let walls = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count();
    assert_eq!(walls, 1);
}

/// 5000 faces round a 40 mm disc: the counts are `n + 2` faces, `3n` edges and `2n` vertices
/// and the volume is the polygon's area times 10.
#[test]
fn measure_of_a_body_with_many_faces() {
    let n = 5000usize;
    let pts: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let a = TAU * i as f64 / n as f64;
            [20.0 * a.cos(), 20.0 * a.sin()]
        })
        .collect();
    let b = prism(&region(polygon(&pts), vec![]), &at([0.0; 3]), 0.0, 10.0);
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (n + 2, 3 * n, 2 * n)
    );
    // the regular n-gon of circumradius 20: n/2 R^2 sin(2 pi / n)
    let area = n as f64 / 2.0 * 400.0 * (TAU / n as f64).sin();
    near("volume", volume(&b), area * 10.0, 1e-9);
}

#[test]
fn region_with_hole() {
    let hole = vec![Segment::circle(
        p2(20.0, 15.0),
        5.0,
        scx_num::frame::Sense::Forward,
    )];
    let b = prism(
        &region(rect(40.0, 30.0), vec![hole]),
        &at([0.0; 3]),
        0.0,
        10.0,
    );
    sound("plate with a hole", &b);
    near("volume", volume(&b), (1200.0 - PI * 25.0) * 10.0, 1e-9);
}

#[test]
fn cylinder_and_cone_volumes_far_from_the_origin() {
    let (r, h) = (7.0, 12.0);
    // a frustum, radii 7 and 3, height 10: pi h / 3 (R^2 + R r + r^2)
    let frustum = [[0.0, 0.0], [7.0, 0.0], [3.0, 10.0], [0.0, 10.0]];
    let cone_volume = PI * 10.0 / 3.0 * (49.0 + 21.0 + 9.0);
    for o in [[0.0; 3], [5000.0, -3000.0, 8000.0]] {
        let c = cyl(o, [0.0, 0.0, 1.0], r, h);
        sound("cylinder", &c);
        near("cylinder", volume(&c), PI * r * r * h, 1e-9);
        let cone = revolved(o, &frustum);
        sound("frustum", &cone);
        near("frustum", volume(&cone), cone_volume, 1e-9);
    }
}

/// Pappus: `2 pi` times the section's first moment about the axis, the section a hexagon
/// with a slanted outer wall.
#[test]
fn ring_volume_does_not_depend_on_placement() {
    const PROFILE: [[f64; 2]; 6] = [
        [5.0, 0.0],
        [9.0, 0.0],
        [11.0, 2.0],
        [11.0, 6.0],
        [8.0, 8.0],
        [5.0, 8.0],
    ];
    let mut moment6 = 0.0;
    for (i, &[x0, y0]) in PROFILE.iter().enumerate() {
        let [x1, y1] = PROFILE[(i + 1) % PROFILE.len()];
        moment6 += (x0 + x1) * (x0 * y1 - x1 * y0);
    }
    let want = TAU * moment6 / 6.0;
    let base = revolved([0.0; 3], &PROFILE);
    sound("ring", &base);
    let at_origin = mass(&base);
    near("ring", at_origin.volume, want, 1e-9);
    let c0 = at_origin.centroid().unwrap();
    for d in [100.0, 1000.0, 10000.0] {
        for axis in [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ] {
            let by = Vec3::new(axis[0] * d, axis[1] * d, axis[2] * d);
            let b = moved(&base, &Affine::translation(by));
            let m = mass(&b);
            assert!(
                (m.volume - at_origin.volume).abs() <= 1e-9 * at_origin.volume,
                "moved {d} along {axis:?}: {} vs {}",
                m.volume,
                at_origin.volume
            );
            let c = m.centroid().unwrap();
            let off = [c.x - c0.x - by.x, c.y - c0.y - by.y, c.z - c0.z - by.z];
            let len = (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt();
            assert!(
                len < 1e-6 * d,
                "centroid moved {d} along {axis:?}: off by {off:?}"
            );
        }
    }
}

/// The cylinder of radius 2 and height 10, measured, scaled by 2 about the origin (every
/// moment grows by `2^5`) and mirrored in the plane `x = z` (its axis then along X: `V r^2 / 2`
/// about X, `V (3 r^2 + h^2) / 12` about Y and Z).
#[test]
fn a_scaled_or_mirrored_body_integrates_its_own_inertia() {
    let (r, h) = (2.0f64, 10.0f64);
    let v = PI * r * r * h;
    let (side, axial) = (v * (3.0 * r * r + h * h) / 12.0, v * r * r / 2.0);
    let near_tensor = |what: &str, b: &Brep, want: [f64; 3]| {
        let t = mass(b).inertia().unwrap();
        let scale = want.iter().fold(0.0f64, |a, b| a.max(*b));
        for (got, w) in [(t.xx, want[0]), (t.yy, want[1]), (t.zz, want[2])] {
            assert!((got - w).abs() <= 1e-9 * scale, "{what}: {t:?} vs {want:?}");
        }
        for off in [t.yz, t.zx, t.xy] {
            assert!(off.abs() <= 1e-9 * scale, "{what}: {t:?}");
        }
    };
    let post = cyl([0.0; 3], [0.0, 0.0, 1.0], r, h);
    near_tensor("post", &post, [side, side, axial]);
    let scaled = moved(
        &post,
        &Affine::uniform_scaling(Point3::ORIGIN, 2.0).unwrap(),
    );
    sound("scaled", &scaled);
    near_tensor("scaled", &scaled, [32.0 * side, 32.0 * side, 32.0 * axial]);
    let mirrored = moved(
        &post,
        &rows([0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]),
    );
    sound("mirrored", &mirrored);
    near("mirrored volume", volume(&mirrored), v, 1e-9);
    near_tensor("mirrored", &mirrored, [axial, side, side]);
}

/// A box's reach along a plane's normal, from the plane: away from the origin, and on a plane
/// whose normal is not a world axis (its world box would overstate it). The span encloses the
/// body within its coincidence (one resolution each way).
#[test]
fn levels_along_a_plane_are_the_bodys_own() {
    let block = cuboid([0.0; 3], [10.0; 3]);
    let [lo, hi] =
        with_cx(|cx| levels_along(&block, Point3::new(3.0, 4.0, 5.0), Vec3::X, Vec3::Y, cx))
            .unwrap();
    assert!(
        (lo + 5.0).abs() < 2e-5 && (hi - 5.0).abs() < 2e-5,
        "{lo} {hi}"
    );
    assert!(
        lo <= -5.0 + 1e-12 && hi >= 5.0 - 1e-12,
        "encloses: {lo} {hi}"
    );
    // a plane through the origin whose normal is (1, 1, 0) / sqrt 2: the box's corners reach
    // from 0 to 20 / sqrt 2 along it
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let [lo, hi] = with_cx(|cx| {
        levels_along(
            &block,
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(s, -s, 0.0),
            cx,
        )
    })
    .unwrap();
    assert!(lo.abs() < 2e-5 && (hi - 20.0 * s).abs() < 2e-5, "{lo} {hi}");
}

/// The selected sides of nested cylinders are their radii apart; whole-body distance would
/// instead see coincident caps. Both witnesses belong to the selected surfaces.
#[test]
fn selected_cylinder_faces_measure_their_exact_gap() {
    let a = cyl([0.0; 3], [0.0, 0.0, 1.0], 20.0, 5.0);
    let b = cyl([0.0; 3], [0.0, 0.0, 1.0], 35.0, 5.0);
    let side = |b: &Brep| -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let (af, bf) = (side(&a), side(&b));
    assert!(!af.is_empty() && !bf.is_empty());
    let c = faces_contact(
        &a,
        &af,
        &b,
        &bf,
        Aim::Width(1e-9),
        &mut Budget::new(10_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        c.gap.lower() <= 15.0 + 1e-9 && 15.0 - 1e-9 <= c.gap.upper(),
        "{c:?}"
    );
    assert!(c.gap.upper() - c.gap.lower() <= 1e-6, "{c:?}");
    let w = c.witness.unwrap();
    let rad = |p: Point3| (p.x * p.x + p.y * p.y).sqrt();
    assert!(
        (rad(w.a.point) - 20.0).abs() < 1e-6 && (rad(w.b.point) - 35.0).abs() < 1e-6,
        "{c:?}"
    );
}

/// A scaling or shear of a box maps its record as a rigid motion does: its faces stay planes
/// and the volume is the determinant's (#14422). A reflection still keeps the right volume,
/// and so does a stretched cylinder (it stays a cylinder).
#[test]
fn a_box_scaled_or_sheared_keeps_its_planes() {
    let source = cuboid([0.0; 3], [10.0; 3]);
    let planes = |b: &Brep| b.faces().all(|f| matches!(f.surface(), Surface::Plane(_)));
    assert!(planes(&source));
    for (name, map, want) in [
        (
            "scaled",
            rows([2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 0.5], [0.0; 3]),
            3000.0,
        ),
        (
            "stretched and shifted",
            rows(
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0001],
                [5.0, 0.0, 0.0],
            ),
            1000.1,
        ),
        (
            "sheared",
            rows([1.0, 0.0, 0.0], [0.5, 1.0, 0.0], [0.0, 0.0, 2.0], [0.0; 3]),
            2000.0,
        ),
    ] {
        let b = moved(&source, &map);
        assert_eq!(
            (b.faces().len(), b.edges().len(), b.vertices().len()),
            (6, 12, 8),
            "{name}"
        );
        assert!(planes(&b), "{name}");
        sound(name, &b);
        near(name, volume(&b), want, 1e-9);
    }
    let mirrored = moved(
        &source,
        &rows([-2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0; 3]),
    );
    sound("mirrored", &mirrored);
    near("mirrored", volume(&mirrored), 2000.0, 1e-9);
    let post = cyl([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let stretched = moved(
        &post,
        &rows([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0], [0.0; 3]),
    );
    sound("stretched cylinder", &stretched);
    near("stretched cylinder", volume(&stretched), 4000.0 * PI, 1e-9);
}

/// The flux of `p / 3` out of the tetrahedron on the origin and the three unit points is its
/// volume, 1/6, to rounding; the measure about a point `c` far off it reads the same volume
/// (a constant added to the field adds nothing, however large the faces' shares grow), and
/// its first moment about `c` is `V (centroid - c)` with the centroid (1/4, 1/4, 1/4).
#[test]
fn the_flux_of_p_over_3_out_of_a_tetrahedron_is_its_volume() {
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    let rings: [&[usize]; 4] = [&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[0, 3, 2]];
    let tetra = with_cx(|cx| polyhedron(&corners, &rings, cx)).unwrap().body;
    sound("tetrahedron", &tetra);
    for c in [Point3::ORIGIN, Point3::new(1e3, -2e3, 5e2)] {
        let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(c);
        let m = scx_mass::mass(
            &tetra,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let scale = 1.0 + (c.x * c.x + c.y * c.y + c.z * c.z).sqrt();
        assert!(
            (m.volume - 1.0 / 6.0).abs() < 1e-12 * scale,
            "{c:?}: {}",
            m.volume
        );
        let centre = m.centroid().unwrap();
        for got in [centre.x, centre.y, centre.z] {
            assert!((got - 0.25).abs() < 1e-9, "{c:?}: centre {centre:?}");
        }
    }
    // a body boolean-built far from the origin reads the same way
    let far = boolean_of(
        &cuboid([1e3, -2e3, 5e2], [1e3 + 1.0, -2e3 + 1.0, 5e2 + 1.0]),
        &cuboid(
            [1e3 + 0.5, -2e3 + 0.5, 5e2 + 0.5],
            [1e3 + 2.0, -2e3 + 2.0, 5e2 + 2.0],
        ),
        scx_boolean::BooleanOp::Subtract,
    );
    near("notched cube far off", volume(&far), 1.0 - 0.125, 1e-9);
}
