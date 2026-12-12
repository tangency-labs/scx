// Written for solidcorex. Apache-2.0.
//! PF3018 batch B29: SolidCraft's thread display tests (`crates/kernel-solidcore/src/thread_display_tests.rs`,
//! issue 1289) restated on scx: an ISO metric ridge (60 degree flanks, P/8 crest) screwed
//! [`screw`] on a core of the minor diameter and joined to it, as made and after a STEP round
//! trip, meshed at the display tolerance (`MeshTolerance::display_of`, with `DISPLAY_ANGLE`).
//! The mesh is closed, has no sliver and no triangle turned against its corners' normals, no
//! corner under a degree; it stays between the core and the crest cylinders; its volume is
//! the thread's within its area times the tolerance, the thread's own exactly (the core plus
//! `2 pi int r w(r) dr` a turn of the ridge, a screw motion of a section in a plane through
//! the axis).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_tess::{Mesh, MeshTolerance, extent, spec_for, tessellate};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The core and crest radii of an ISO thread of `major` diameter and `pitch`.
fn radii(major: f64, pitch: f64) -> (f64, f64) {
    let h = pitch * 3_f64.sqrt() / 2.0;
    (major / 2.0 - 5.0 * h / 8.0, major / 2.0)
}

/// The ridge's half width at radius `r`, along its flanks: `3p/8` at the core, `p/16` at the
/// crest.
fn half(major: f64, pitch: f64, r: f64) -> f64 {
    let (rc, rm) = radii(major, pitch);
    let (foot, crest) = (3.0 * pitch / 8.0, pitch / 16.0);
    foot + (crest - foot) * (r - rc) / (rm - rc)
}

/// SolidCraft's `ridge_thread`: the ridge's section, reaching a tenth of a pitch into the
/// core, screwed `turns` turns from z = pitch, joined to the core from z = 0 to `(turns + 2)`
/// pitches.
fn ridge_thread(major: f64, pitch: f64, turns: f64) -> Brep {
    let doc = Document::default();
    let (rc, rm) = radii(major, pitch);
    let crest = pitch / 16.0;
    let r0 = rc - 0.1 * pitch;
    let w0 = half(major, pitch, r0);
    let pts = [
        Point2::new(r0, -w0),
        Point2::new(rm, -crest),
        Point2::new(rm, crest),
        Point2::new(r0, w0),
    ];
    let segs = (0..4)
        .map(|k| Segment::line(pts[k], pts[(k + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let plane = Frame::new(
        Point3::new(0.0, 0.0, pitch),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let motion = Screw {
        pitch,
        turns,
        law: vec![],
    };
    let ridge = screw(
        &region,
        &plane,
        ScrewAxis::of(&plane),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let core = cylinder(
        &f,
        Length::from_mm(rc),
        Length::from_mm(pitch * (turns + 2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    boolean(
        &core,
        &ridge,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// SolidCraft's `ridge_volume`, in closed form: the core, and a turn of the ridge outside it
/// `2 pi int_rc^rm r 2 w(r) dr` with `w` linear.
fn ridge_volume(major: f64, pitch: f64, turns: f64) -> f64 {
    let (rc, rm) = radii(major, pitch);
    let foot = half(major, pitch, rc);
    let k = (half(major, pitch, rm) - foot) / (rm - rc);
    let a = foot - k * rc;
    let per_turn = TAU
        * 2.0
        * (a * (rm * rm - rc * rc) / 2.0 + k * (fmath::powi(rm, 3) - fmath::powi(rc, 3)) / 3.0);
    PI * rc * rc * pitch * (turns + 2.0) + per_turn * turns
}

fn step_round_trip(b: &Brep) -> Brep {
    let text = run(|cx| {
        write_bodies(
            "thread",
            &[Body::new("thread", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .text;
    let ex = parse(&text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built[0].body.clone()
}

/// SolidCraft's `threads`: M10 x 1.5 of 6 turns and M12 x 1.75 of 8, as made and from STEP.
fn threads() -> Vec<(String, Brep, f64, f64, f64)> {
    let mut out = Vec::new();
    for (d, p, turns) in [(10.0, 1.5, 6.0), (12.0, 1.75, 8.0)] {
        let b = ridge_thread(d, p, turns);
        let step = step_round_trip(&b);
        out.push((format!("M{d}x{p}"), b, d, p, turns));
        out.push((format!("M{d}x{p} from STEP"), step, d, p, turns));
    }
    out
}

fn tol(b: &Brep) -> f64 {
    MeshTolerance::display_of(extent(b)).chord
}

fn display(b: &Brep) -> Mesh {
    let spec = spec_for(&MeshTolerance::display(tol(b)), b).unwrap();
    tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// Triangle sides used by other than two triangles: none on a closed mesh.
fn open_sides(m: &Mesh) -> usize {
    let mut uses: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for t in &m.triangles {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    uses.values().filter(|&&n| n != 2).count()
}

/// The mesh's enclosed volume and its area.
fn measure(m: &Mesh) -> (f64, f64) {
    let (mut v, mut a) = (0.0, 0.0);
    for t in &m.triangles {
        let [p, q, r] = t.map(|i| {
            let p = m.positions[i as usize];
            Vec3::new(p.x, p.y, p.z)
        });
        v += p.dot(q.cross(r)) / 6.0;
        a += (q - p).cross(r - p).length() / 2.0;
    }
    (v, a)
}

/// SolidCraft `thread_display_mesh_has_no_degenerate_or_flipped_triangles`: no sliver
/// (thinner than 1e-3 of its longest side), none turned against its corners' normals, no
/// corner under a degree, more than 1000 triangles.
#[test]
fn thread_display_mesh_has_no_degenerate_or_flipped_triangles() {
    for (name, b, ..) in threads() {
        let m = display(&b);
        assert!(
            m.triangles.len() > 1000,
            "{name}: {} triangles",
            m.triangles.len()
        );
        let (mut slivers, mut flipped, mut least) = (0, 0, 180.0_f64);
        for (t, normals) in m.triangles.iter().zip(&m.normals) {
            let [a, b2, c] = t.map(|i| m.positions[i as usize]);
            let n = (b2 - a).cross(c - a);
            let longest = (b2 - a)
                .length()
                .max((c - b2).length())
                .max((a - c).length());
            let angle = |p: Point3, q: Point3, r: Point3| {
                let (u, v) = ((q - p).normalized().unwrap(), (r - p).normalized().unwrap());
                fmath::acos((*u).dot(*v).clamp(-1.0, 1.0)).to_degrees()
            };
            least = least.min(angle(a, b2, c).min(angle(b2, c, a)).min(angle(c, a, b2)));
            if n.length() < 1e-3 * longest * longest {
                slivers += 1;
                continue;
            }
            if n.dot(normals[0] + normals[1] + normals[2]) < 0.0 {
                flipped += 1;
            }
        }
        assert_eq!(slivers, 0, "{name}: degenerate triangles");
        assert_eq!(flipped, 0, "{name}: triangles facing against their normals");
        assert!(
            least > 1.0,
            "{name}: a triangle with a {least:.3} degree corner"
        );
        assert_eq!(open_sides(&m), 0, "{name}: the mesh is closed");
    }
}

/// SolidCraft `thread_display_mesh_stays_on_its_surfaces`: the proved chord within 1.5 times
/// the tolerance; a triangle with its corners on the core or the crest cylinder does not cut
/// in by more than twice the tolerance; every triangle but the end discs' lies between the
/// cylinders; the mesh's volume is the thread's within its area times the tolerance, and the
/// body's own volume is the thread's.
#[test]
fn thread_display_mesh_stays_on_its_surfaces() {
    for (name, b, d, p, turns) in threads() {
        let tol = tol(&b);
        let m = display(&b);
        let chord = m
            .chord_bound
            .iter()
            .map(|(_, c)| c.mm())
            .fold(0.0, f64::max);
        assert!(
            chord <= 1.5 * tol,
            "{name}: chord {chord} (tolerance {tol})"
        );
        let (rc, rm) = radii(d, p);
        let top = (turns + 2.0) * p;
        let r = |v: Point3| fmath::hypot(v.x, v.y);
        for (ti, t) in m.triangles.iter().enumerate() {
            let [a, b2, c] = t.map(|i| m.positions[i as usize]);
            let centre = r(Point3::new(
                (a.x + b2.x + c.x) / 3.0,
                (a.y + b2.y + c.y) / 3.0,
                0.0,
            ));
            let end_disc = [a, b2, c].iter().all(|v| v.z.abs() < 1e-9)
                || [a, b2, c].iter().all(|v| (v.z - top).abs() < 1e-9);
            for want in [rc, rm] {
                if !end_disc && [a, b2, c].iter().all(|v| (r(*v) - want).abs() < 1e-4) {
                    assert!(
                        centre > want - 2.0 * tol,
                        "{name}: triangle {ti} on the r = {want} cylinder cuts in to {centre}"
                    );
                }
            }
            assert!(
                end_disc || (centre > rc - 2.0 * tol && centre < rm + 1e-6),
                "{name}: triangle {ti} at radius {centre}, outside {rc} to {rm}"
            );
        }
        let want = ridge_volume(d, p, turns);
        let (volume, area) = measure(&m);
        assert!(
            (volume - want).abs() < area * tol,
            "{name}: display mesh volume {volume}, the thread's {want}"
        );
        let exact = scx_mass::volume(
            &b,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (exact - want).abs() < want * 1e-7,
            "{name}: the body's volume {exact}, the thread's {want}"
        );
    }
}
