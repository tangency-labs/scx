// Written for solidcorex. Apache-2.0.
//! MK8 `sweep_solid` truth: each swept body's volume against the closed form of the
//! Minkowski sum of the body and the motion segment (75 "MK8 as built"), the result checked
//! as a solid, and the typed refusals.
//!
//! - A box `a x b x c` moved by `v` fills `abc + |v_x| bc + |v_y| ac + |v_z| ab` (in the box's
//!   own axes).
//! - A sphere of radius `r` moved by `v` fills the capsule `4/3 pi r^3 + pi r^2 |v|`.
//! - A convex body moved by `v` fills its volume plus `|v|` times the area of its shadow
//!   along `v` (Cauchy-Cavalieri): for a cylinder at angle `g` to `v`, the shadow is
//!   `pi r^2 |cos g| + 2 r h sin g`.
//! - A non-convex U profile moved along its opening closes the gap: the swept area is
//!   `7 + 5 d` for `d <= 1` and `15` at `d = 2`; a hair short of `d = 1`, the gap the union
//!   closes is warned and recorded (`PF4223`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean_all};
use scx_brep::op::{Cx, NoTrace, Outcome, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{
    MakeError, MeetingFault, Motion, Route, Span, SweepSolidError, SweepSolidRefusal, Swept,
    Unsupported, block, cone, cylinder, extrude, sphere, sweep_solid,
};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionBooleanError, Segment};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn sweep(body: &Brep, v: Vec3) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(body, &Motion::Translate(v), &mut cx)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn is_solid(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

#[track_caller]
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "volume {got}, closed form {want}, off by {:e}",
        (got - want) / want
    );
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, -0.2, 1.0),
        Vec3::new(1.0, 0.4, 0.0),
    )
    .unwrap()
}

const BOX: (f64, f64, f64) = (2.0, 3.0, 4.0);

/// Motions in the box's own axes.
const MOTIONS: [Vec3; 5] = [
    Vec3::new(0.0, 0.0, 5.0),
    Vec3::new(-1.5, 0.0, 0.0),
    Vec3::new(1.0, 2.0, 0.0),
    Vec3::new(1.5, -0.7, 2.3),
    Vec3::new(-6.0, 4.0, -9.0),
];

/// The box at `frame` moved by `local` (in the frame's axes), and the Minkowski box's volume.
fn box_case(frame: &Frame, local: Vec3) -> (Result<Swept, SweepSolidError>, f64) {
    let (a, b, c) = BOX;
    let body = block(frame, [mm(a), mm(b), mm(c)], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let v = *frame.x() * local.x + *frame.y() * local.y + *frame.z() * local.z;
    let want = a * b * c + local.x.abs() * b * c + local.y.abs() * a * c + local.z.abs() * a * b;
    (sweep(&body, v), want)
}

#[test]
fn box_along_lines_is_the_minkowski_box() {
    for local in MOTIONS {
        let (s, want) = box_case(&Frame::WORLD, local);
        let s = s.unwrap();
        assert_eq!(s.route, Route::Planar);
        is_solid(&s.body);
        close(volume(&s.body), want);
    }
}

/// The same boxes in a tilted frame: the prisms share faces with the box there, which the
/// Boolean once answered `Defect(LooseSpan)` for (75 "MK8 as built", Bugs; fixed by BO-tilt,
/// 81 §34).
#[test]
fn box_along_lines_in_a_tilted_frame() {
    for local in MOTIONS {
        let (s, want) = box_case(&tilted(), local);
        let s = s.unwrap();
        is_solid(&s.body);
        close(volume(&s.body), want);
    }
}

/// A block and thinner ones against its face, all in the tilted frame, with no sweep: each
/// union is the joined block. The shared face's edges lie along the face's uv box, where
/// the clip once cut the overlap at a parameter of the rounding's choosing (BO-tilt).
#[test]
fn two_tilted_blocks_sharing_a_face() {
    let (a, b, c) = BOX;
    let t = tilted();
    let doc = doc();
    let one = block(&t, [mm(a), mm(b), mm(c)], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for dx in [1.5, 1.0, 0.5, 0.25, 2.0, 3.0] {
        let at = Frame::new(t.origin() - *t.x() * dx, t.z().as_vec(), t.x().as_vec()).unwrap();
        let two = block(&at, [mm(dx), mm(b), mm(c)], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        for (p, q) in [(&one, &two), (&two, &one)] {
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let d = boolean_all(p, &[q], BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("dx {dx}: {e:?}"));
            is_solid(&d.body);
            close(volume(&d.body), (a + dx) * b * c);
        }
    }
}

#[test]
fn sphere_along_lines_is_the_capsule() {
    let r = 3.0;
    let centre = Frame::new(Point3::new(0.5, 1.0, -2.0), Vec3::Z, Vec3::X).unwrap();
    let body = sphere(&centre, mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    for v in [
        Vec3::new(0.0, 0.0, 5.0),
        Vec3::new(4.0, 0.0, 0.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-0.5, 7.0, -2.0),
    ] {
        let s = sweep(&body, v).unwrap_or_else(|e| panic!("{v:?}: {e:?}"));
        assert_eq!(s.route, Route::Quadric);
        is_solid(&s.body);
        close(
            volume(&s.body),
            4.0 / 3.0 * PI * scx_num::fmath::powi(r, 3) + PI * r * r * v.length(),
        );
    }
}

#[test]
fn cylinder_along_its_axis_extends_it() {
    let (r, h, d) = (1.5, 2.0, 3.25);
    let body = cylinder(&tilted(), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let s = sweep(&body, *tilted().z() * -d).unwrap();
    assert_eq!(s.route, Route::Planar);
    is_solid(&s.body);
    close(volume(&s.body), PI * r * r * (h + d));
}

/// A block swept along its own axis is a block: 6 faces, 12 edges, 8 vertices, whether or
/// not the union met the sides at the leading face's prism (the edges are joined after it).
#[test]
fn block_along_its_axis_is_a_block_by_count() {
    let body = block(
        &tilted(),
        [mm(2.0), mm(3.0), mm(4.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    for k in [1.0, 3.0] {
        let s = sweep(&body, *tilted().z() * (1.5 * k)).unwrap();
        is_solid(&s.body);
        let counts = (
            s.body.faces().len(),
            s.body.edges().len(),
            s.body.vertices().len(),
        );
        assert_eq!(counts, (6, 12, 8));
    }
}

/// A cylinder swept along its axis keeps its seam one edge: 3 faces, 3 edges, 2 vertices.
#[test]
fn cylinder_along_its_axis_is_a_cylinder_by_count() {
    let body = cylinder(&tilted(), mm(1.5), mm(2.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let s = sweep(&body, *tilted().z() * 3.25).unwrap();
    is_solid(&s.body);
    let counts = (
        s.body.faces().len(),
        s.body.edges().len(),
        s.body.vertices().len(),
    );
    assert_eq!(counts, (3, 3, 2));
}

#[test]
fn cylinder_across_its_axis_adds_its_shadow() {
    let (r, h) = (1.5, 2.0);
    let body = cylinder(&Frame::WORLD, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let want = |v: Vec3| {
        let len = v.length();
        let (cos, sin) = (v.z.abs() / len, scx_num::fmath::hypot(v.x, v.y) / len);
        PI * r * r * h + len * (PI * r * r * cos + 2.0 * r * h * sin)
    };
    // Square across the axis the caps slide along themselves.
    let v = Vec3::new(3.0, 0.0, 0.0);
    let s = sweep(&body, v).unwrap();
    assert_eq!(s.route, Route::Quadric);
    is_solid(&s.body);
    close(volume(&s.body), want(v));
    // At an angle to the axis the drum's sum with the motion is written face by face: the
    // two cap arcs that lead or trail across the motion sweep half elliptic cylinders.
    for v in [
        Vec3::new(2.0, 1.0, 1.5),
        Vec3::new(-0.5, 2.0, -3.0),
        Vec3::new(0.2, 0.1, 6.0),
    ] {
        let s = sweep(&body, v).unwrap_or_else(|e| panic!("{v:?}: {e:?}"));
        assert_eq!(s.route, Route::Drum);
        is_solid(&s.body);
        close(volume(&s.body), want(v));
    }
}

#[test]
fn frustum_along_and_across_its_axis() {
    let (big, small, h) = (2.0, 1.0, 3.0);
    let own = PI * h / 3.0 * (big * big + big * small + small * small);
    // Along the axis the shadow is the big cap; across it, the trapezoid through the axis.
    for frame in [Frame::WORLD, tilted()] {
        let body = cone(
            &frame,
            [mm(big), mm(small)],
            mm(h),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        // Along its axis it is a body of revolution slid along it (MR1y); across, the union.
        for (v, shadow, route) in [
            (*frame.z() * 2.5, PI * big * big, Route::Revolved),
            (*frame.z() * -2.5, PI * big * big, Route::Revolved),
            (*frame.x() * -1.75, (big + small) * h, Route::Quadric),
        ] {
            let s = sweep(&body, v).unwrap();
            assert_eq!(s.route, route);
            is_solid(&s.body);
            close(volume(&s.body), own + v.length() * shadow);
        }
    }
}

/// The U profile `[0, 3]^2` less the notch `[1, 2] x [1, 3]`, extruded to `h`.
fn u_block(h: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 0.0),
        p(3.0, 0.0),
        p(3.0, 3.0),
        p(2.0, 3.0),
        p(2.0, 1.0),
        p(1.0, 1.0),
        p(1.0, 3.0),
        p(0.0, 3.0),
    ];
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn u_block_along_its_opening_closes_the_gap() {
    let h = 1.25;
    let body = u_block(h);
    for (d, area) in [(0.5, 9.5), (2.0, 15.0)] {
        let s = sweep(&body, Vec3::new(d, 0.0, 0.0)).unwrap();
        assert_eq!(s.route, Route::Planar);
        is_solid(&s.body);
        close(volume(&s.body), area * h);
    }
}

/// The U block slid along its opening a hair short of closing it: the swept arm stops a
/// hair from the other arm, and the union of the pieces closes that gap. The sweep warns it
/// ([`WarningKind::FeatureRemoved`], `Closed`) as the union does (row `PF4223`; main kept
/// only the union's body and said nothing), and records it on the body.
#[test]
fn u_block_slid_a_hair_short_warns_the_gap_closed() {
    let h = 1.25;
    let body = u_block(h);
    for g in [1e-6, 5e-6] {
        let s = sweep(&body, Vec3::new(1.0 - g, 0.0, 0.0)).unwrap();
        assert_eq!(s.route, Route::Planar);
        is_solid(&s.body);
        let closed: Vec<_> = Outcome::warnings(&s)
            .iter()
            .filter(|w| {
                matches!(
                    w.kind,
                    WarningKind::FeatureRemoved {
                        how: Removal::Closed
                    }
                )
            })
            .copied()
            .collect();
        assert!(!closed.is_empty(), "gap {g}: {:?}", s.warnings);
        assert!(!s.body.removed().is_empty(), "gap {g}: no record");
        let want = 12.0 * h;
        let bound: f64 = s.body.removed().iter().map(|r| r.bound).sum();
        let got = volume(&s.body);
        assert!(
            (got - want).abs() <= 1e-7 * want + bound,
            "gap {g}: volume {got} against {want}, bound {bound}"
        );
    }
}

#[test]
fn a_still_or_unbounded_motion_is_refused() {
    let body = block(&Frame::WORLD, [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    for v in [
        Vec3::ZERO,
        Vec3::new(1e-9, 0.0, 0.0),
        Vec3::new(f64::NAN, 0.0, 0.0),
        Vec3::new(f64::INFINITY, 1.0, 0.0),
    ] {
        let e = sweep(&body, v).unwrap_err();
        assert!(
            matches!(
                e,
                SweepSolidError::Refused(SweepSolidRefusal::Motion { .. })
            ),
            "{e:?}"
        );
        assert_eq!(e.name(), "sweep_solid_motion");
    }
}

/// The union of two overlapping balls (radius 2, centres 2.5 apart on x) slid along z and
/// along y. No one quadric covers them and they are not convex (their spheres meet in a
/// concave circle), so the pin's prism route takes them: the body cut on its characteristics
/// and each leading half sphere's prism, the half sphere keeping its pole with no wall on it
/// (the pin's `assemble` keeps a pole as a vertex loop). Along z the pole lies inside the
/// leading piece; along y the cut plane runs through both poles, so they sit on its rim.
/// Every line along either slide meets the body in one segment (both centres lie on it at
/// the same height), so the swept solid is the body and the prism of its shadow: `V + L A`,
/// `V` the two balls less their lens `pi (4 r + d) (2 r - d)^2 / 12` and `A` the two discs
/// less theirs `2 r^2 acos(d / 2 r) - (d / 2) sqrt(4 r^2 - d^2)`.
#[test]
fn two_spheres_slid_are_the_union_of_their_prisms() {
    let doc = doc();
    let a = sphere(&Frame::WORLD, mm(2.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let mut d = a.edit();
    d.transform(&Affine::translation(Vec3::new(2.5, 0.0, 0.0)), &doc)
        .unwrap();
    let b = d.finish(&doc).unwrap().0;
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let both = boolean_all(&a, &[&b], BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let (r, c) = (2.0_f64, 2.5_f64);
    let balls = 2.0 * 4.0 / 3.0 * PI * (r * r * r)
        - PI * (4.0 * r + c) * (2.0 * r - c) * (2.0 * r - c) / 12.0;
    let discs = 2.0 * PI * r * r
        - (2.0 * r * r * scx_num::fmath::acos(c / (2.0 * r))
            - 0.5 * c * (4.0 * r * r - c * c).sqrt());
    for v in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 3.0, 0.0)] {
        let s = sweep(&both, v).unwrap();
        assert_eq!(s.route, Route::SlideFaces, "{v:?}");
        is_solid(&s.body);
        close(volume(&s.body), balls + v.length() * discs);
    }
}

/// `MR1e` (research 74 §80.5): the coaxial sweeps whose union once refused with
/// `Defect(LooseSpan)` (the frustum turned and scaled by 0.3, the slot a million out), and
/// their kin, against their closed forms. Moved along its own axis by `d`, a body whose
/// sections along the axis never grow past its base fills itself plus a prism of its
/// largest section: a block `10 x 6 x 4` gives `240 + 60 d`; a cylinder `r 3, h 7` gives
/// `9 pi (7 + d)`; the frustum `R 4, r 2, h 5` gives its own `28 pi 5 / 3` plus `16 pi d`;
/// the slot (stadium `10 x 6` less a hole `r 1.5`, height 3) gives its region times
/// `3 + d`. Areas likewise: the two ends plus the side over the new height (the frustum's
/// cone kept, its big rim's cylinder added). Under each map (turned, mirrored, scaled by 3
/// and 0.3, far) both scale by `s^3` and `s^2`; the band is the measure's stated error
/// plus the map's rounding, never a number chosen to pass.
#[test]
fn coaxial_sweeps_under_maps_are_their_closed_forms() {
    use scx_testkit::relations::{self as rel, Map};
    let doc = doc();
    let shapes = rel::shapes(&doc).unwrap();
    // The stock frame's axis (`rel::shapes`), and its length.
    let z = Vec3::new(0.2, -0.3, 1.0);
    let zl = z.length();
    let slot_region = 60.0 + 9.0 * PI - 2.25 * PI;
    let slot_rim = 20.0 + 6.0 * PI + 3.0 * PI;
    let truth = |name: &str, d: f64| -> Option<(f64, f64)> {
        Some(match name {
            "block" => (240.0 + 60.0 * d, 120.0 + 32.0 * (4.0 + d)),
            "cylinder" => (9.0 * PI * (7.0 + d), 18.0 * PI + 6.0 * PI * (7.0 + d)),
            "frustum" => (
                28.0 * PI * 5.0 / 3.0 + 16.0 * PI * d,
                20.0 * PI + 6.0 * PI * 29f64.sqrt() + 8.0 * PI * d,
            ),
            "slot" => (
                slot_region * (3.0 + d),
                2.0 * slot_region + slot_rim * (3.0 + d),
            ),
            _ => return None,
        })
    };
    let mut maps = vec![Map::IDENTITY];
    maps.extend(rel::wide_maps());
    let mut held = 0;
    for (name, body) in &shapes {
        for k in [0.5_f64, 3.0, -2.0] {
            let Some((v0, a0)) = truth(name, k.abs() * zl) else {
                continue;
            };
            for m in &maps {
                let label = format!("{name} along {k} {}", m.name);
                let moved = if m == &Map::IDENTITY {
                    body.clone()
                } else {
                    rel::moved(body, m).unwrap()
                };
                let s = sweep(&moved, m.vector(z * k)).unwrap_or_else(|e| panic!("{label}: {e:?}"));
                let got = rel::measure(&s.body).unwrap_or_else(|e| panic!("{label}: {e}"));
                let sc = m.scale;
                let (v, a) = (v0 * sc * sc * sc, a0 * sc * sc);
                // The body's recorded accuracy and the map's rounding as a displacement
                // (the relations' bands): volume within A δ, area within 2 A δ / ρ.
                let delta = got.accuracy + m.rounding(&got);
                let rho = 3.0 * got.volume / got.area;
                assert!(
                    (got.volume - v).abs() <= got.volume_err + got.area * delta,
                    "{label}: volume {}, closed form {v}",
                    got.volume
                );
                assert!(
                    (got.area - a).abs() <= got.area_err + 2.0 * got.area * delta / rho,
                    "{label}: area {}, closed form {a}",
                    got.area
                );
                held += 1;
            }
        }
    }
    assert_eq!(held, 4 * 3 * 6);
}

/// Task `MR1y`: a frustum within a small ratio of a cylinder (radii 4 and `4 (1 + e)`, height 6),
/// slid along its axis by `k` heights' worth under maps, is built to the closed form within
/// the measure's own bound (by the revolved route but for a cone at the edge of the zone,
/// left to the union). The volume is the frustum's plus the big
/// end's disc times the slide (the wider end leads or trails; either way it sweeps the
/// cylinder past it). Before `MR1y` the union of the body and its moved copy met two coaxial
/// cones as near as the slide was short: some cases came out a sliver short (within the
/// resolution, the cones merged), others were refused by the Boolean's classifier or pcurve,
/// or as having no diametral plane (research 74, `MR1y` as built).
#[test]
fn near_cylinder_cone_along_its_axis_is_the_closed_form() {
    use scx_testkit::relations::{self as rel, Map};
    let doc = doc();
    let z = Vec3::new(0.2, -0.3, 1.0);
    let f = Frame::new(Point3::new(1.0, -2.0, 0.5), z, Vec3::new(1.0, 0.4, 0.1)).unwrap();
    let mut maps = vec![Map::IDENTITY, rel::turned(), rel::mirrored(), rel::far()];
    for s in [0.05, 0.2, 0.45] {
        maps.push(rel::scaled("s", s));
    }
    let s = rel::scaled("s", 0.1);
    maps.push(Map {
        name: "turned*s",
        affine: rel::turned().affine * s.affine,
        scale: s.scale,
    });
    let (mut built, mut refused) = (0, 0);
    for e in [1e-3, 1e-4, 2.5e-5, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9] {
        for radii in [[4.0, 4.0 * (1.0 + e)], [4.0 * (1.0 + e), 4.0]] {
            let body = cone(&f, radii.map(mm), mm(6.0), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let [r0, r1] = radii;
            let big = r0.max(r1);
            for k in [0.5_f64, 3.0, -2.0] {
                let own = 2.0 * PI * (r0 * r0 + r0 * r1 + r1 * r1);
                let want = own + PI * big * big * k.abs() * z.length();
                for m in &maps {
                    let label = format!("e {e:e} radii {radii:?} k {k} {}", m.name);
                    let moved = if m == &Map::IDENTITY {
                        body.clone()
                    } else {
                        rel::moved(&body, m).unwrap()
                    };
                    let s = match sweep(&moved, m.vector(z * k)) {
                        Ok(s) => s,
                        // The cone at the edge of the zone that `revolve` cannot place a pcurve
                        // on goes the union, which refuses some of it by name, as on main (74
                        // "MR1y as built", Open).
                        Err(SweepSolidError::Boolean(BooleanError::Unsupported(
                            BooleanUnsupported::Pcurve { .. },
                        ))) if e == 2.5e-5 && m.name == "turned*s" => {
                            refused += 1;
                            continue;
                        }
                        Err(e) => panic!("{label}: {e:?}"),
                    };
                    built += 1;
                    let got = rel::measure(&s.body).unwrap_or_else(|e| panic!("{label}: {e}"));
                    let want = want * m.scale * m.scale * m.scale;
                    let bound = got.volume_err + got.area * (got.accuracy + m.rounding(&got));
                    let err = (got.volume - want).abs();
                    assert!(err <= bound, "{label}: off by {err:e}, bound {bound:e}");
                }
            }
        }
    }
    assert!(
        refused <= 2 && built + refused == 384,
        "{built} built, {refused} refused"
    );
}

/// `body` with every straight edge's curve written as its degree-1 NURBS form over the same
/// interval (the same parameter), as recorded and imported bodies carry them.
fn with_nurbs_lines(body: &Brep) -> Brep {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let mut d = body.edit();
    let ids: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
    for id in ids {
        let edge = d.edge_mut(id).unwrap();
        if let EdgeShape::Curve { curve, interval } = &edge.shape
            && matches!(curve, Curve::Line(_))
        {
            let form = curve.nurbs_form(*interval).unwrap();
            edge.shape = EdgeShape::Curve {
                curve: Curve::Nurbs(form.curve),
                interval: *interval,
            };
        }
    }
    d.finish(&doc()).unwrap().0
}

/// A box whose edges are degree-1 NURBS curves sweeps as the box with line edges does: each
/// planar face's NURBS edges read as the lines they are proved to be (the pin's
/// `prism::read::read_pieces`, brepmake3 slice 2). Before, each was refused `Edge`.
#[test]
fn a_box_with_nurbs_line_edges_sweeps_as_the_box() {
    let (a, b, c) = BOX;
    let body = block(
        &tilted(),
        [mm(a), mm(b), mm(c)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let body = with_nurbs_lines(&body);
    assert!(body.edges().all(|e| matches!(
        e.shape(),
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(_),
            ..
        }
    )));
    let f = tilted();
    for local in MOTIONS {
        let v = *f.x() * local.x + *f.y() * local.y + *f.z() * local.z;
        let want =
            a * b * c + local.x.abs() * b * c + local.y.abs() * a * c + local.z.abs() * a * b;
        let s = sweep(&body, v).unwrap();
        assert_eq!(s.route, Route::Planar);
        is_solid(&s.body);
        close(volume(&s.body), want);
    }
}

/// A cylinder of radius 1 and height 6 on the z axis cut by the plane `z = 3 + y / 2`: its top
/// face is bounded by an ellipse.
fn truncated_cylinder() -> (Brep, Vec3) {
    let (s, c) = (0.5 / 1.25_f64.sqrt(), 1.0 / 1.25_f64.sqrt());
    let n = Vec3::new(0.0, -s, c);
    let doc = doc();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let cyl = cylinder(&Frame::WORLD, mm(1.0), mm(6.0), cx).unwrap().body;
    let frame = Frame::new(Point3::new(-5.0, -10.0 * c, 3.0 - 10.0 * s), n, Vec3::X).unwrap();
    let cutter = block(&frame, [mm(10.0), mm(20.0), mm(10.0)], cx)
        .unwrap()
        .body;
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean_all(&cyl, &[&cutter], BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    close(volume(&body), 3.0 * PI);
    assert!(body.edges().any(|e| matches!(
        e.shape(),
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Ellipse(_),
            ..
        }
    )));
    (body, n)
}

/// A planar face bounded by an ellipse (row PF2966; umbrella-scan-1 case D): the truncated
/// cylinder, convex, fills its volume `3 pi` plus `|v|` times its shadow along `v`. Its top face
/// reads as two ellipse arcs, and its prism takes the quadric route.
/// - Slid 5 along y: `3 pi + 5 (6 + pi / 4)`, the pin's 43.351768778. Before, refused `Edge`.
/// - Slid 5 along x (the control, built before): the ellipse face slides along itself,
///   `3 pi + 30`.
#[test]
fn a_face_bounded_by_an_ellipse_sweeps_exactly() {
    let (body, _) = truncated_cylinder();
    let pin = 43.351_768_778;
    for (v, want) in [
        (Vec3::new(0.0, 5.0, 0.0), 3.0 * PI + 5.0 * (6.0 + PI / 4.0)),
        (Vec3::new(5.0, 0.0, 0.0), 3.0 * PI + 30.0),
    ] {
        let swept = sweep(&body, v).unwrap_or_else(|e| panic!("{v:?}: {e:?}"));
        assert_eq!(swept.route, Route::Quadric, "{v:?}");
        is_solid(&swept.body);
        close(volume(&swept.body), want);
        if v.y == 5.0 {
            assert!((want - pin).abs() < 1e-8, "{want} vs the pin's {pin}");
        }
    }
}

/// Row PF2974: the truncated cylinder slid 2 along its cut plane's normal `n`. The body is
/// not certified convex (its ellipse edge turns by a varying angle), so it takes the pin's
/// prism route: each leading face's slid piece. The ellipse top's piece stands a wall on
/// the ellipse (an extrusion of the conic, over a turn past `2 pi`) whose rulings at the
/// arc's ends had no exact pcurve, a `Defect(Pcurve(NeedsFit))` (the ruling's turn was
/// sought only within one turn of `atan2`'s). It builds `3 pi + 2 (pi sqrt(5 / 4) +
/// s (6 - pi / 4))`, `s = 1 / sqrt 5` (its volume plus 2 times its shadow along `n`), the
/// pin's 21.113674365.
#[test]
fn a_face_bounded_by_an_ellipse_slides_along_its_normal() {
    let (body, n) = truncated_cylinder();
    let s = 1.0 / 5.0_f64.sqrt();
    let want = 3.0 * PI + 2.0 * (PI * 1.25_f64.sqrt() + s * (6.0 - PI / 4.0));
    let pin = 21.113_674_365;
    assert!((want - pin).abs() < 1e-8, "{want} vs the pin's {pin}");
    let swept = sweep(&body, n * 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(swept.route, Route::SlideFaces);
    is_solid(&swept.body);
    close(volume(&swept.body), want);
}

/// Row PF2973: the truncated cylinder slid 2 along its axis fills the cylinder up to the
/// moved top, `3 pi + 2 pi` = 5 pi (the pin's). The top's ellipse slides along the body's
/// own cylinder, so its wall is that cylinder (`shadow_cylinder`), and the slide takes the
/// pin's prism route (the body and the top's slid piece). Before, the quadric route's
/// sheared prism laid a NURBS wall on the cylinder, whose abutting overlap the union refused
/// (`RoundOverlap`). The slide along y (PF2966) keeps the quadric route: the ellipse's
/// shadow along y is no circle.
#[test]
fn a_face_bounded_by_an_ellipse_slides_along_its_cylinder() {
    let (body, _) = truncated_cylinder();
    let swept = sweep(&body, Vec3::new(0.0, 0.0, 2.0)).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(swept.route, Route::SlideFaces);
    is_solid(&swept.body);
    close(volume(&swept.body), 5.0 * PI);
    // the wall is the cylinder: the result's curved faces are all on it
    assert!(swept.body.faces().all(|f| match f.surface() {
        scx_surface::Surface::Plane(_) => true,
        scx_surface::Surface::Cylinder(c) => (c.radius().mm() - 1.0).abs() < 1e-12,
        _ => false,
    }));
}

/// The error of a planar Boolean is of one kind in each error that holds it. Only pieces that do
/// not close are a defect: a meet that is not settled and a curve that is not taken are valid input
/// that is not supported.
#[test]
fn a_planar_booleans_error_has_one_kind_in_each_error_that_holds_it() {
    for (cause, kind) in [
        (RegionBooleanError::Undecided, ErrorKind::Unsupported),
        (
            RegionBooleanError::Exhausted(Exhausted { limit: 3 }),
            ErrorKind::Exhausted,
        ),
        (RegionBooleanError::Stopped, ErrorKind::Cancelled),
        (RegionBooleanError::Defect, ErrorKind::Defect),
        (RegionBooleanError::GeneralCurve, ErrorKind::Unsupported),
        (
            RegionBooleanError::TouchAtResolution,
            ErrorKind::Unsupported,
        ),
        (RegionBooleanError::Pinched, ErrorKind::Unsupported),
    ] {
        assert_eq!(MeetingFault::Planar(cause).kind(), kind, "{cause:?}");
        for held in [
            Unsupported::RegionUnion,
            Unsupported::EndsOverlap,
            Unsupported::BendCut,
        ] {
            let e = MakeError::Unsupported(held(cause));
            assert_eq!(e.kind(), kind, "{e:?}");
        }
        assert_eq!(SweepSolidError::Planar(cause).kind(), kind, "{cause:?}");
    }
}

/// The error of a planar Boolean is the source of each [`MakeError`] that holds it.
#[test]
fn a_planar_booleans_error_is_the_source_of_each_error_that_holds_it() {
    let cause = RegionBooleanError::Undecided;
    for held in [
        Unsupported::RegionUnion,
        Unsupported::EndsOverlap,
        Unsupported::BendCut,
    ] {
        let e = MakeError::Unsupported(held(cause));
        let source = core::error::Error::source(&e);
        assert_eq!(
            source.and_then(|s| s.downcast_ref::<RegionBooleanError>()),
            Some(&cause),
            "{e:?}"
        );
    }
}
