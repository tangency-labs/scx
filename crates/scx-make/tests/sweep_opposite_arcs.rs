// Written for solidcorex. Apache-2.0.
//! A disc or a ring swept along two arcs that meet at a corner, from 0.5 rad down to one below the
//! resolution (issue 753).
//!
//! The sweep cuts its two runs at the mitre plane and unites them. The tubes' surfaces run on past
//! the plane. Where the arcs bend opposite ways they cross at the joint and again
//! `2 t / (1 / R0 + 1 / R1)` from it, and at a small corner `t` the search for that took minutes and
//! then refused the path. The walls lie on either side of the plane and meet only at their rims.
//!
//! **What is expected** is worked out from the path and the section, without the kernel.
//! - *Volume.* It is the integral over the section of the length of each point's own path up to the
//!   mitre plane, which halves the corner (`b = t / 2`). A point `u` off the joint toward the
//!   outside of the corner goes on straight by `u tan b`. One `u` toward the inside stops short on its
//!   arc by an angle `f`: with the arc's centre on the inside `rho = R - u` and
//!   `f = asin(R sin b / rho) - b`, else `rho = R + u` and `f = b - asin(R sin b / rho)`.
//! - *Faces.* Two ends, and for each circle of the section one wall a run. A corner that takes the
//!   rims off the mitre plane by more than the resolution (`r b > 1e-5`) adds the straight part of
//!   each run past its arc. The two outlines on the plane are `(r b)^2 (1 / R0 + 1 / R1) / 2` apart
//!   inside the corner; where that is more than the resolution, a crescent of the plane is left
//!   between them.
//!
//! **No clock.** Each sweep has a budget of a million units, at least five times what it needs. The
//! search that is spared ran past that budget.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::{BodyqError, meet_at_rims_on_a_plane};
use scx_brep::op::{Outcome, PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document, Face};
use scx_check::{Class, Scope};
use scx_make::{Made, Path, PathFrame, Piece, Shape, SweepFaces, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The units a sweep may spend.
const BUDGET: u64 = 1_000_000;

/// One piece of a path in its plane. An arc bends to the left where its radius is above 0.
#[derive(Debug, Clone, Copy)]
enum Run {
    Arc { radius: f64, angle: f64 },
    Line { length: f64 },
}

/// A path of two pieces that meet at the origin, where it turns by `corner` to the left.
#[derive(Debug, Clone, Copy)]
struct Corner {
    corner: f64,
    runs: [Run; 2],
}

/// Two arcs of 1 rad, `radii` as [`Run::Arc`] reads them.
fn arcs(corner: f64, radii: [f64; 2]) -> Corner {
    let runs = radii.map(|radius| Run::Arc { radius, angle: 1.0 });
    Corner { corner, runs }
}

impl Corner {
    /// The path in the plane of `place`'s first two axes, and the frame of the section at its start.
    fn path(&self, place: &Frame) -> (Vec<Piece>, Frame) {
        let at = |x: f64, y: f64| place.origin() + place.x().as_vec() * x + place.y().as_vec() * y;
        let along = |x: f64, y: f64| place.x().as_vec() * x + place.y().as_vec() * y;
        let joint = at(0.0, 0.0);
        let axis = |radius: f64| {
            if radius > 0.0 { place.z() } else { -place.z() }
        };
        let [before, after] = self.runs;
        // up to the origin along the first axis, and on from it at the corner
        let (first, start, heading) = match before {
            Run::Line { length } => {
                let from = at(-length, 0.0);
                (Piece::Line { from, to: joint }, from, along(1.0, 0.0))
            }
            Run::Arc { radius, angle } => {
                let (s, c) = fmath::sin_cos(-angle * radius.signum());
                let start = at(radius * s, radius * (1.0 - c));
                let arc = Piece::Arc {
                    centre: at(0.0, radius),
                    axis: axis(radius),
                    start,
                    angle,
                };
                (arc, start, along(c, s))
            }
        };
        let (s, c) = fmath::sin_cos(self.corner);
        let second = match after {
            Run::Line { length } => Piece::Line {
                from: joint,
                to: at(length * c, length * s),
            },
            Run::Arc { radius, angle } => Piece::Arc {
                centre: at(-radius * s, radius * c),
                axis: axis(radius),
                start: joint,
                angle,
            },
        };
        let section = Frame::new(start, heading, place.z().as_vec()).unwrap();
        (vec![first, second], section)
    }

    /// The volume swept by the disc of radius `r` up to the mitre (module doc).
    fn volume_of_disc(&self, r: f64) -> f64 {
        const STEPS: u32 = 400;
        let b = 0.5 * self.corner.abs();
        let mut volume = 0.0;
        for run in self.runs {
            volume += PI
                * r
                * r
                * match run {
                    Run::Line { length } => length,
                    Run::Arc { radius, angle } => radius.abs() * angle,
                };
            for i in 0..STEPS {
                // the strip `u = r sin x` of the half disc, its width `2 r cos x`
                let x = (f64::from(i) + 0.5) / f64::from(STEPS) * FRAC_PI_2;
                let (s, c) = fmath::sin_cos(x);
                let u = r * s;
                let strip = 2.0 * r * r * c * c * FRAC_PI_2 / f64::from(STEPS);
                let short = match run {
                    Run::Line { .. } => u * fmath::tan(b),
                    Run::Arc { radius, .. } => {
                        let to = |rho: f64| fmath::asin(radius.abs() * fmath::sin(b) / rho);
                        if radius * self.corner > 0.0 {
                            let rho = radius.abs() - u;
                            rho * (to(rho) - b)
                        } else {
                            let rho = radius.abs() + u;
                            rho * (b - to(rho))
                        }
                    }
                };
                volume += strip * (u * fmath::tan(b) - short);
            }
        }
        volume
    }
}

/// The section of `path` swept: a disc of radius `r`, or a ring with a hole.
fn swept(c: &Corner, place: &Frame, r: f64, hole: Option<f64>) -> Result<Brep, String> {
    made(c, place, r, hole).map(|made| made.body)
}

/// [`swept`] with all the sweep says of it.
fn made(c: &Corner, place: &Frame, r: f64, hole: Option<f64>) -> Result<Made<SweepFaces>, String> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(BUDGET);
    let (pieces, section) = c.path(place);
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let circle = |r: f64| Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
    let holes = hole.map(|h| vec![circle(h)]).into_iter().collect();
    let region = Region::new(vec![circle(r)], holes, doc.resolution()).unwrap();
    sweep(
        &region,
        &section,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut plain.cx(&doc),
    )
    .map_err(|e| e.to_string())
}

/// What is wrong with the sweep of `c`: `faces` of them expected.
fn wrong(c: &Corner, place: &Frame, (r, hole): (f64, Option<f64>), faces: usize) -> Vec<String> {
    let what = format!("{c:?}, r {r}, hole {hole:?}");
    let body = match swept(c, place, r, hole) {
        Ok(body) => body,
        Err(e) => return vec![format!("{what}: {e}")],
    };
    let mut out = Vec::new();
    let doc = Document::default();
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    if !found.list.is_empty() || found.class != Class::Solid {
        out.push(format!("{what}: {:?} {:?}", found.class, found.list));
    }
    if body.faces().count() != faces {
        out.push(format!(
            "{what}: {} faces, want {faces}",
            body.faces().count()
        ));
    }
    let volume = mass(
        &body,
        &MassSpec::new(RelAccuracy::new(1e-10).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    let want = c.volume_of_disc(r) - hole.map_or(0.0, |h| c.volume_of_disc(h));
    if (volume - want).abs() > 5e-8 {
        out.push(format!("{what}: volume {volume}, want {want}"));
    }
    out
}

/// Two arcs of opposite bend, radii 8 and 10, at the corners of the issue, turning both ways. All but the
/// one of 1e-5: there each rim stands the whole resolution off the mitre plane, no bound within it holds,
/// and the walls are traced, which takes more than this budget.
#[test]
fn two_arcs_of_opposite_bend_are_united_at_any_corner() {
    let place = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let corners = [
        (0.5, 7),
        (0.1, 7),
        (1e-2, 7),
        (1e-3, 6),
        (1e-4, 6),
        (5e-6, 4),
        (1e-6, 4),
    ];
    let mut failed = Vec::new();
    for (corner, faces) in corners {
        for corner in [corner, -corner] {
            let c = arcs(corner, [-8.0, 10.0]);
            failed.extend(wrong(&c, &place, (2.0, None), faces));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same with a hole, with other radii and bends, with a line, and turned in space.
#[test]
fn other_sections_and_paths_are_united_at_a_small_corner() {
    let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let turned = Frame::new(
        Point3::new(100.0, -50.0, 30.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(3.0, 0.0, -1.0),
    )
    .unwrap();
    let ring = (2.0, Some(1.0));
    let disc = (2.0, None);
    let line = |corner: f64| Corner {
        corner,
        runs: [
            Run::Line { length: 8.0 },
            Run::Arc {
                radius: 10.0,
                angle: 1.0,
            },
        ],
    };
    let cases = [
        // the hole's outlines are a quarter as far apart as the ring's: one crescent, not two
        (arcs(1e-2, [-8.0, 10.0]), &flat, ring, 11),
        (arcs(1e-3, [-8.0, 10.0]), &flat, ring, 10),
        (arcs(5e-6, [-8.0, 10.0]), &flat, ring, 6),
        (arcs(1e-3, [-10.0, 10.0]), &flat, disc, 6),
        (arcs(-1e-3, [-10.0, 10.0]), &flat, disc, 6),
        (arcs(1e-3, [-2.5, 3.0]), &flat, disc, 6),
        (arcs(1e-3, [8.0, 10.0]), &flat, disc, 6),
        (arcs(1e-3, [-8.0, 10.0]), &turned, disc, 6),
        // a line's wall and its own straight part past the joint are one face
        (line(1e-3), &flat, disc, 5),
    ];
    let mut failed = Vec::new();
    for (c, place, section, faces) in cases {
        failed.extend(wrong(&c, place, section, faces));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A sweep whose walls were left untraced as one mitre cut them both says so, and one whose rims were found
/// along the other wall from end to end owes nothing for it.
#[test]
fn a_sweep_that_rests_on_its_one_cut_owes_it() {
    let place = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    for (corner, owes) in [
        (0.1, true),
        (1e-2, true),
        (1e-3, true),
        (5e-6, false),
        (1e-6, false),
    ] {
        let made = made(&arcs(corner, [-8.0, 10.0]), &place, 2.0, None).unwrap();
        let owed = WarningKind::Sampled {
            owed: Owed::SharedCut,
        };
        let said = made.warnings().iter().any(|w| w.kind == owed);
        assert_eq!(said, owes, "{corner}");
    }
}

/// The torus wall of a body swept along one arc.
fn wall(body: &Brep) -> Face<'_> {
    body.faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
}

/// The disc of radius 2 swept along the arc of `radius` that leaves `at` along the first axis.
fn bend(at: Point3, axis: Vec3, radius: f64, angle: f64, back: bool) -> Brep {
    let doc = Document::default();
    let way = if back { -Vec3::X } else { Vec3::X };
    let piece = Piece::Arc {
        centre: at + axis.cross(way) * radius,
        axis: axis.normalized().unwrap(),
        start: at,
        angle,
    };
    let path = Path::new(&[piece], doc.resolution()).unwrap();
    let circle = Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward);
    let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
    let plane = Frame::new(at, way, Vec3::Z).unwrap();
    let mut plain = PlainCx::new();
    let frame = PathFrame::Shaped(Shape::PLAIN);
    sweep(&disc, &plane, &path, &frame, &mut plain.cx(&doc))
        .unwrap()
        .body
}

/// Walls are told to lie on either side of a plane only where they do. Walls that run into each
/// other, by more than the reach at their rims or well inside, are not.
#[test]
fn walls_that_cross_are_not_told_apart_by_a_plane() {
    let o = Point3::ORIGIN;
    let near = |a: &Brep, b: &Brep| {
        let stop = Stop::new();
        meet_at_rims_on_a_plane(wall(a), wall(b), 1e-5, &mut Budget::unlimited(), &stop).unwrap()
    };
    let (z, down) = (Vec3::Z, -Vec3::Z);
    // two tubes that leave the plane `x = 0` to either side, bent the same way and opposite ways
    let on = bend(o, z, 10.0, 1.0, false);
    for axis in [z, down] {
        for angle in [1.0, 3.0] {
            let back = bend(o, axis, 8.0, angle, true);
            assert!(near(&on, &back).is_some_and(|d| d <= 1e-5));
            assert!(near(&back, &on).is_some_and(|d| d <= 1e-5));
        }
    }
    // drawn into each other by three times the reach, and by a tenth of a millimetre
    for by in [3e-5, 0.1] {
        let back = bend(o + Vec3::X * by, down, 8.0, 1.0, true);
        assert_eq!(near(&on, &back), None, "{by}");
        assert_eq!(near(&back, &on), None, "{by}");
    }
    // side by side on one side of the plane, and one that comes back through it
    assert_eq!(near(&on, &bend(o, down, 8.0, 1.0, false)), None);
    assert_eq!(near(&on, &bend(o, down, 8.0, 4.0, true)), None);
}

/// Whether two walls lie on either side of a plane is asked with a limit of its own. Far from the
/// origin the coordinates do not tell it as finely as it is asked: `2^22` out nothing is told, and at
/// once. Up to there, and for a reach as small as the rounding, the question ends however much the
/// caller would spend; a caller with less than it takes is told so.
#[test]
fn walls_far_out_are_asked_with_a_limit() {
    let ask = |far: f64, reach: f64, limit: u64| {
        let at = Point3::new(far, far, 0.0);
        let on = bend(at, Vec3::Z, 10.0, 1.0, false);
        let back = bend(at, -Vec3::Z, 8.0, 1.0, true);
        let (stop, mut budget) = (Stop::new(), Budget::new(limit));
        let near = meet_at_rims_on_a_plane(wall(&on), wall(&back), reach, &mut budget, &stop);
        (near, budget.used())
    };
    for far in [0.0, 1e5] {
        let (near, used) = ask(far, 1e-5, u64::MAX);
        assert!(near.unwrap().is_some() && used < 1_000, "{far}: {used}");
    }
    for limit in [1_000_000, u64::MAX] {
        let (near, used) = ask(4_194_304.0, 1e-5, limit);
        assert!(near == Ok(None) && used < 5, "{near:?} {used}");
    }
    for k in 5..16 {
        let (near, used) = ask(0.0, fmath::powi(10.0, -k), u64::MAX);
        assert!(near.is_ok() && used <= 10_100, "1e-{k}: {near:?} {used}");
    }
    let (near, _) = ask(0.0, 1e-5, 10);
    assert_eq!(near, Err(BodyqError::Exhausted { limit: 10 }));
}
