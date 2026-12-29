// Written for solidcorex. Apache-2.0.
//! Two round tubes about arcs that meet at a corner, each cut where it is equally far from both arcs
//! (PF11512). The rim they share is then no plane curve, and the Full check has to tell that the two
//! walls meet nowhere else.
//!
//! **The geometry**, without the kernel. The path runs into the origin along `x` on an arc of radius
//! `r0` and leaves it turned by `t` on one of radius `r1`; a radius is above 0 where its arc bends to
//! the left. A place at `d` to the left of a path is `r - d` from that arc's centre. So the places at
//! one `d` from both paths are where two circles about the centres cross, and there are two of them:
//! one through the corner, and one `2 t / (1 / r1 - 1 / r0)` from it at a small `t`. The walls cross over both.
//! - Cut at the first, with each tube on its own side of the cut, the walls share only their rim. The
//!   volume is each run's own: the section times the arc, and what the cut takes and leaves.
//! - Both tubes kept on the side where the second lies, the walls do cross there.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_bodyq::{BodyqError, meet_at_rims_on_a_plane};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Face};
use scx_check::{Class, Finding, Findings, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, Span, extrude, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;

/// How far each arc runs from the corner, in radians.
const RUN: f64 = 1.0;

/// The two arcs, by their corner and radii.
#[derive(Debug, Clone, Copy)]
struct Arcs {
    corner: f64,
    radii: [f64; 2],
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn less(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn unit(v: [f64; 2]) -> [f64; 2] {
    let l = fmath::hypot(v[0], v[1]);
    [v[0] / l, v[1] / l]
}

impl Arcs {
    fn centres(&self) -> [[f64; 2]; 2] {
        let (s, c) = fmath::sin_cos(self.corner);
        [
            [0.0, self.radii[0]],
            [-self.radii[1] * s, self.radii[1] * c],
        ]
    }

    /// The place at `d` from both paths on the corner's side (`first`) or the other.
    fn place(&self, d: f64, first: bool) -> [f64; 2] {
        let [c0, c1] = self.centres();
        let [q0, q1] = self.radii.map(|r| (r - d).abs());
        let v = less(c1, c0);
        let l = fmath::hypot(v[0], v[1]);
        let e = unit(v);
        let a = (l * l + q0 * q0 - q1 * q1) / (2.0 * l);
        let h = (q0 * q0 - a * a).max(0.0).sqrt();
        // the corner's own side of the line of centres
        let own = -cross(e, c0);
        let s = if (own > 0.0) == first { h } else { -h };
        [c0[0] + a * e[0] - s * e[1], c0[1] + a * e[1] + s * e[0]]
    }

    /// The way that [`Arcs::place`] goes as `d` changes: square to the difference of the two spokes.
    fn way(&self, d: f64) -> [f64; 2] {
        let p = self.place(d, true);
        let spoke = |k: usize| {
            let v = unit(less(p, self.centres()[k]));
            v.map(|x| x * self.radii[k].signum())
        };
        let f = less(spoke(0), spoke(1));
        [-f[1], f[0]]
    }

    /// All within 12 mm of the corner on the `side` (along `x`) of the places at one distance from both
    /// paths, from `d = -2.5` to 2.5: they lie on a conic, held as its Bezier through the one at 0.
    fn beyond(&self, side: f64, cx: &mut Cx<'_>) -> Brep {
        let [p0, mid, p2] = [-2.5, 0.0, 2.5].map(|d| self.place(d, true));
        let (w0, w2) = (self.way(-2.5), self.way(2.5));
        let chord = less(p2, p0);
        let s = cross(chord, w2) / cross(w0, w2);
        let p1 = [p0[0] + s * w0[0], p0[1] + s * w0[1]];
        let area = |a, b, c| cross(less(b, a), less(c, a));
        let [b0, b1, b2] = [area(p1, p2, mid), area(p2, p0, mid), area(p0, p1, mid)];
        let weight = b1.abs() / (2.0 * (b0 * b2).abs().sqrt());
        let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
        let corners = [
            p2,
            [p2[0], 12.0],
            [12.0 * side, 12.0],
            [12.0 * side, -12.0],
            [p0[0], -12.0],
            p0,
        ];
        let mut outline = vec![Segment::conic(at(p0), at(p1), at(p2), weight).unwrap()];
        outline.extend(corners.windows(2).map(|w| Segment::Line {
            start: at(w[0]),
            end: at(w[1]),
        }));
        // counter-clockwise
        if side > 0.0 {
            outline = outline.iter().rev().map(Segment::reversed).collect();
        }
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let below = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(10.0));
        extrude(&region, &below, span, cx).unwrap().body
    }

    /// The tube of radius 2 about the arc `k`, [`RUN`] to either side of the corner.
    fn tube(&self, k: usize, cx: &mut Cx<'_>) -> Brep {
        let (centre, r) = (self.centres()[k], self.radii[k]);
        let heading = [0.0, self.corner][k] - RUN * r.signum();
        let (s, c) = fmath::sin_cos(heading);
        let on = |p: [f64; 2]| Point3::new(p[0], p[1], 0.0);
        let start = on([centre[0] + r * s, centre[1] - r * c]);
        let piece = Piece::Arc {
            centre: on(centre),
            axis: (Vec3::Z * r.signum()).normalized().unwrap(),
            start,
            angle: 2.0 * RUN,
        };
        let path = Path::new(&[piece], cx.doc.resolution()).unwrap();
        let circle = Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward);
        let disc = Region::new(vec![circle], vec![], cx.doc.resolution()).unwrap();
        let plane = Frame::new(start, Vec3::new(c, s, 0.0), Vec3::Z).unwrap();
        let shape = PathFrame::Shaped(Shape::PLAIN);
        sweep(&disc, &plane, &path, &shape, cx).unwrap().body
    }

    /// The two tubes cut at the corner and sewn there, the one and the other on the sides `kept`.
    fn sewn(&self, kept: [f64; 2], want: Want) -> Brep {
        let doc = Document::default();
        // (the cuts are quicker made than proved, and only the check of what they leave is asked here)
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let halves = [0, 1].map(|k| {
            let gone = self.beyond(-kept[k], cx);
            let whole = self.tube(k, cx);
            let part = boolean(&whole, &gone, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let cut = part
                .faces()
                .filter(|f| !matches!(f.surface(), Surface::Torus(_) | Surface::Plane(_)));
            let cut: Vec<_> = cut.map(Face::id).collect();
            assert_eq!(cut.len(), 1, "{self:?}");
            part.without_faces(&cut, cx.doc).unwrap()
        });
        stitch(&[&halves[0], &halves[1]], want, cx)
            .unwrap()
            .done
            .body
    }

    /// The volume of the two tubes, each up to the cut: over the section, the length at each `d` of the
    /// arc of radius `|r - d|` from the tube's end to the cut.
    fn volume(&self) -> f64 {
        const STEPS: u32 = 400;
        let mut volume = 0.0;
        for i in 0..STEPS {
            // the strip `d = 2 sin x` of the disc, `4 cos x` high
            let x = PI * ((f64::from(i) + 0.5) / f64::from(STEPS) - 0.5);
            let (s, c) = fmath::sin_cos(x);
            let p = self.place(2.0 * s, true);
            for (k, way) in [(0, 1.0), (1, -1.0)] {
                let (r, centre) = (self.radii[k], self.centres()[k]);
                // how far round the spoke of the cut is from the corner's, the way the path goes
                let (sin, cos) = fmath::sin_cos([0.0, self.corner][k]);
                let from = [sin * r.signum(), -cos * r.signum()];
                let to = unit(less(p, centre));
                let past = fmath::asin(cross(from, to)) * r.signum();
                let long = (r - 2.0 * s).abs() * (RUN + way * past);
                volume += long * 8.0 * c * c * PI / f64::from(STEPS);
            }
        }
        volume
    }
}

fn full(body: &Brep) -> Findings {
    let doc = Document::default();
    scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap()
}

/// The two walls of `body`.
fn tubes(body: &Brep) -> [Face<'_>; 2] {
    let of_tubes = |f: &Face<'_>| matches!(f.surface(), Surface::Torus(_));
    let found: Vec<Face<'_>> = body.faces().filter(of_tubes).collect();
    let [a, b] = found[..] else {
        panic!("{} walls", found.len());
    };
    [a, b]
}

/// What [`meet_at_rims_on_a_plane`] says of the two walls of `body`, either way round, and its work.
fn walls(body: &Brep) -> [(Option<f64>, u64); 2] {
    let [a, b] = tubes(body);
    [(a, b), (b, a)].map(|(a, b)| {
        let mut budget = Budget::unlimited();
        let near = meet_at_rims_on_a_plane(a, b, 1e-5, &mut budget, &Stop::new());
        (near.unwrap(), budget.used())
    })
}

/// The arcs of the table, which bend opposite ways and the same way, from 0.0005 rad to 0.3.
fn table() -> Vec<Arcs> {
    let radii = [[-8.0, 10.0], [8.0, 10.0], [-10.0, 10.0], [-5.0, 6.0]];
    let corners = [5e-4, 1e-3, 3e-3, 1e-2, 0.1, 0.3];
    let all = radii.into_iter().flat_map(|radii| {
        let one = corners
            .into_iter()
            .map(move |corner| Arcs { corner, radii });
        one.chain([-1e-3, -0.1].map(|corner| Arcs { corner, radii }))
    });
    all.collect()
}

/// The walls of two runs that share a rim on no plane are told to meet nowhere else, and the body is clean.
#[test]
fn walls_on_either_side_of_a_curved_cut_are_clean() {
    let mut failed = Vec::new();
    for arcs in table() {
        let body = arcs.sewn([-1.0, 1.0], Want::Solid);
        for (near, used) in walls(&body) {
            if near.is_none_or(|d| d > 1e-5) || used > 6_000 {
                failed.push(format!("{arcs:?}: {near:?}, {used} units"));
            }
        }
        let found = full(&body);
        if !found.is_clean() || found.class != Class::Solid {
            failed.push(format!("{arcs:?}: {:?} {:?}", found.list, found.undecided));
        }
        let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
        let (scratch, stop) = (&mut Scratch::new(), Stop::new());
        let made = mass(&body, &spec, scratch, &mut Budget::unlimited(), &stop);
        let (volume, want) = (made.unwrap().volume, arcs.volume());
        if (volume - want).abs() > 1e-4 {
            failed.push(format!("{arcs:?}: volume {volume}, want {want}"));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Both tubes on the side where their surfaces cross a second time: the walls share the same rim, and the
/// place where they cross is on both. Nothing tells them apart, on whichever side they are kept, and
/// the body is never clean.
#[test]
fn walls_that_cross_again_beside_the_rim_are_not_told_apart() {
    for arcs in table() {
        // where the second place is, and not the other side: walls that part there are not told either
        let second = arcs.place(1.0, false)[0].signum();
        for side in [second, -second] {
            let body = arcs.sewn([side; 2], Want::Sheets);
            assert!(
                walls(&body).iter().all(|(near, _)| near.is_none()),
                "{arcs:?}"
            );
        }
    }
    // The full check is dear where the search for the crossing does not end: one it finds, one it leaves.
    for (corner, finds) in [(0.3, true), (0.1, false)] {
        let arcs = Arcs {
            corner,
            radii: [-8.0, 10.0],
        };
        let at = arcs.place(1.0, false);
        assert!(fmath::hypot(at[0], at[1]) < 6.0, "on both tubes: {at:?}");
        let body = arcs.sewn([at[0].signum(); 2], Want::Sheets);
        let found = full(&body);
        assert!(!found.is_clean(), "{corner}");
        // the walls, and not the tubes' ends, which may run into the other tube
        let on_wall = |f| {
            let face = body.face(f);
            face.is_some_and(|f| matches!(f.surface(), Surface::Torus(_)))
        };
        let crosses = |f: &Finding| match f {
            Finding::FacesCross { a, b, .. } => on_wall(*a) && on_wall(*b),
            _ => false,
        };
        assert_eq!(found.list.iter().any(crosses), finds, "{corner}");
        assert!(finds || !found.undecided.is_empty(), "{corner}");
    }
}

/// The numbers of faces and edges are those of one body: the walls of two bodies made alike have equal ones
/// and share no rim, wherever the other body lies, and are not told by it.
#[test]
fn walls_of_two_bodies_share_no_rim_whatever_their_numbers() {
    let arcs = |corner| Arcs {
        corner,
        radii: [-8.0, 10.0],
    };
    let [one, same, other] = [0.1, 0.1, 0.3].map(|c| arcs(c).sewn([-1.0, 1.0], Want::Solid));
    let near = |a, b| {
        let mut budget = Budget::unlimited();
        meet_at_rims_on_a_plane(a, b, 1e-5, &mut budget, &Stop::new()).unwrap()
    };
    let [a, b] = tubes(&one);
    assert!(near(a, b).is_some());
    for body in [&same, &other] {
        let [c, d] = tubes(body);
        assert_eq!([a.id(), b.id()], [c.id(), d.id()]);
        let edges = |f: Face<'_>| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>();
        assert_eq!([edges(a), edges(b)], [edges(c), edges(d)]);
        assert_eq!([near(a, d), near(c, b)], [None, None]);
    }
}

/// A grant that ends in the proof is the caller's to hear of, and so is a stop: neither is a "not proved".
#[test]
fn a_short_grant_and_a_stop_are_not_an_answer() {
    let arcs = Arcs {
        corner: 0.1,
        radii: [-8.0, 10.0],
    };
    let body = arcs.sewn([-1.0, 1.0], Want::Solid);
    let [a, b] = tubes(&body);
    let [(_, whole), _] = walls(&body);
    for grant in [whole / 8, whole / 2, whole - 1] {
        let asked = meet_at_rims_on_a_plane(a, b, 1e-5, &mut Budget::new(grant), &Stop::new());
        let Err(BodyqError::Exhausted { limit }) = asked else {
            panic!("{grant} of {whole}: {asked:?}");
        };
        assert_eq!(limit, grant);
    }
    // The limit of the proof itself is no answer either, but it is not the caller's: at a sharp corner the
    // pieces are too many, and with less than that limit granted the same faces run out.
    let sharp = Arcs {
        corner: 1.0,
        radii: [8.0, 10.0],
    };
    let sharp = sharp.sewn([-1.0, 1.0], Want::Solid);
    assert!(
        walls(&sharp)
            .iter()
            .all(|(near, used)| near.is_none() && *used <= 10_000)
    );
    let [c, d] = tubes(&sharp);
    let asked = meet_at_rims_on_a_plane(c, d, 1e-5, &mut Budget::new(5_000), &Stop::new());
    assert!(
        matches!(asked, Err(BodyqError::Exhausted { limit: 5_000 })),
        "{asked:?}"
    );
    let stop = Stop::new();
    stop.set();
    let asked = meet_at_rims_on_a_plane(a, b, 1e-5, &mut Budget::unlimited(), &stop);
    assert!(matches!(asked, Err(BodyqError::Cancelled)), "{asked:?}");
}
