// Written for solidcorex. Apache-2.0.
//! What the proof reads besides the faces, and what it costs (review 1362Z).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Document};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::{Extrusion, Procedural};
use scx_testkit::bodies::made::{self, Span};

use super::*;
use crate::clearance::Extent;
use crate::findings::{Undecided, Why};
use crate::gaps::Found;

const ZONE: f64 = 1e-5;

fn cylinder(r: f64, x: f64) -> Brep {
    let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let (r, h) = (Length::from_mm(r), Length::from_mm(2.0));
    made::cylinder(&at, r, h, &Document::default())
        .unwrap()
        .body
}

fn wall(b: &Brep) -> Face<'_> {
    let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    b.faces().find(round).unwrap()
}

fn asked(faces: [Face<'_>; 2], budget: &mut Budget, stop: &Stop) -> Result<Place, Halt> {
    let far = Extent::known([5.0; 3]);
    let limit = Limit::new(ZONE, Resolution::default(), &far);
    stand_apart(faces, limit, budget, stop)
}

/// `b` with the vertex at the seam's foot moved by `d` along x.
fn nudged(b: &Brep, d: f64) -> Brep {
    let foot = b.vertices().find(|v| v.point().z == 0.0).unwrap().id();
    let mut draft = b.clone().into_draft();
    draft.vertex_mut(foot).unwrap().point.x += d;
    let done = draft.finish(&Document::default());
    done.map_err(|u| u.cause).unwrap().0
}

/// Two rods 1.2e-5 apart, the seam of one towards the other: apart by their radii, but not once a vertex of the
/// seam is recorded 4e-6 out, 8e-6 from the other wall. The same of a rod in its bore, 1.2e-5 all round.
#[test]
fn a_vertex_off_its_wall_is_not_read_as_on_it() {
    let rod = cylinder(1.0, 0.0);
    let out = nudged(&rod, 4e-6);
    for other in [cylinder(1.0, 2.000_012), cylinder(1.000_012, 0.0)] {
        for (one, want) in [(&rod, true), (&out, false)] {
            for faces in [[wall(one), wall(&other)], [wall(&other), wall(one)]] {
                let got = asked(faces, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert_eq!(got == Place::Two, want, "{got:?}");
            }
        }
    }
}

/// A prism of `n` sides, `h` tall from `z`, its sides leaning on no other's normal.
fn prism(n: u32, z: f64, h: f64) -> Brep {
    let at = |k: u32| {
        let t = core::f64::consts::TAU * f64::from(k % n) / f64::from(n);
        Point2::new(2.0 * fmath::cos(t), 2.0 * fmath::sin(t))
    };
    let ring = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
    let doc = Document::default();
    let region = Region::new(ring, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(h));
    made::extrude(&region, &frame, span, &doc).unwrap().body
}

/// The flat face of `b` at the height `z`.
fn flat(b: &Brep, z: f64) -> Face<'_> {
    let at = |f: &Face<'_>| f.uses().all(|u| u.edge().start().point().z == z);
    b.faces().find(at).unwrap()
}

/// Two caps nearer than the limit, among 200 sides each its own way: every normal misses, the vertices alone say so,
/// and no more than [`DIRECTIONS`] of them are asked.
#[test]
fn many_normals_that_miss_are_dropped_by_the_vertices_and_capped() {
    let (low, high) = (prism(200, 0.0, 1.0), prism(200, 1.0 + 0.5 * ZONE, 1.0));
    let faces = [flat(&low, 1.0), flat(&high, 1.0 + 0.5 * ZONE)];
    let mut budget = Budget::unlimited();
    assert_eq!(asked(faces, &mut budget, &Stop::new()).unwrap(), Place::One);
    // 400 uses, twice 400 vertices a direction, and a unit for each of 800 neighbours and for its way
    let most = 400 + 800 * DIRECTIONS as u64 + 1602;
    assert!(budget.used() <= most, "{} of {most}", budget.used());
}

/// Short of what the proof takes it is exhausted, never a proof, and nothing is spent past the grant; a raised stop
/// ends it.
#[test]
fn a_short_grant_or_a_stop_is_no_proof() {
    let (low, high) = (prism(12, 0.0, 1.0), prism(12, 1.0 + ZONE, 1.0));
    let (a, b) = (cylinder(1.0, 0.0), cylinder(1.0, 2.0 + 2.0 * ZONE));
    let flats = [flat(&low, 1.0), flat(&high, 1.0 + ZONE)];
    for faces in [flats, [wall(&a), wall(&b)]] {
        let (mut whole, go) = (Budget::unlimited(), Stop::new());
        assert_eq!(asked(faces, &mut whole, &go).unwrap(), Place::Two);
        for grant in 0..whole.used() {
            let mut short = Budget::new(grant);
            let got = asked(faces, &mut short, &go);
            assert!(matches!(got, Err(Halt::Exhausted)), "{grant}: {got:?}");
        }
        let stop = Stop::new();
        stop.set();
        let got = asked(faces, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(Halt::Cancelled)), "{got:?}");
    }
}

/// A stop raised at the third piece of an edge's hull ends the walk there.
#[test]
fn a_stop_during_a_walk_ends_it() {
    let points = (0..=20).map(|k| [f64::from(k), 0.0, 0.0]).collect();
    let mut knots = vec![0.0];
    knots.extend((0..=20).map(f64::from));
    knots.push(20.0);
    let knots = KnotVector::new(1, knots).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let (stop, mut n) = (Stop::new(), 0);
    let got = hull(&c, (0.0, 20.0), &mut Budget::unlimited(), &stop, |_| {
        n += 1;
        if n == 5 {
            stop.set();
        }
    });
    assert!(matches!(got, Err(Halt::Cancelled)), "{got:?}");
    assert!(n < 10, "{n}");
}

/// A stop raised at the third face beside two caps with straight edges alone ends the walk there, and one raised
/// before keeps the body's extent from being read.
#[test]
fn a_stop_among_flat_faces_ends_the_walk() {
    let (low, high) = (prism(200, 0.0, 1.0), prism(200, 1.0 + ZONE, 1.0));
    let faces = [flat(&low, 1.0), flat(&high, 1.0 + ZONE)];
    let (stop, mut n) = (Stop::new(), 0);
    let got = neighbours(faces, &mut Budget::unlimited(), &stop, |_| {
        n += 1;
        if n == 3 {
            stop.set();
        }
    });
    assert!(matches!(got, Err(Halt::Cancelled)), "{got:?}");
    assert_eq!(n, 3);
    for up in [false, true] {
        let stop = Stop::new();
        if up {
            stop.set();
        }
        let far = Extent::of(&low, &stop);
        let limit = Limit::new(ZONE, Resolution::default(), &far);
        assert_eq!(limit.bar(Vec3::Z, &mut Budget::unlimited()).is_none(), up);
        let got = crate::clearance::run(&low, None, &mut Budget::unlimited(), &stop);
        assert_eq!(got.is_err(), up);
    }
}

/// A sheet extruded from a generator of 5000 points, its four edges plain lines, 1.5 resolutions over a cap: its
/// fitted net is read at no charge paid here, so it is not ranged and nothing is said, though its vertices lie clear.
#[test]
fn a_dense_fitted_wall_is_not_ranged() {
    let n = 5000;
    let z = 1.0 + 1.5 * ZONE;
    let at = |k: u32| 2.0 * f64::from(k) / f64::from(n) - 1.0;
    let mut knots = vec![-1.0];
    knots.extend((0..=n).map(at));
    knots.push(1.0);
    let points = (0..=n).map(|k| [at(k), -1.0, z]).collect();
    let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    let unit = |a, b| Extent1d::new(a, b).unwrap();
    let made = Extrusion::new(
        &Curve::Nurbs(Arc::new(line)),
        unit(-1.0, 1.0),
        Vec3::Y,
        unit(0.0, 2.0),
    );
    let wall = Procedural::new(made.unwrap()).unwrap();
    let net = wall.net().clone();
    let on = Surface::Procedural(Arc::new(wall));
    let over = Extent2d::from_bounds(-1.0, 0.0, 1.0, 2.0).unwrap();
    let doc = Document::default();
    let loops = box_loops(&over).unwrap();
    let (sheet, id) = iso_sheet(&on, &net, loops, false, &mut Budget::unlimited(), doc).unwrap();
    let face = sheet.face(id).unwrap();
    assert!(matches!(face.surface(), Surface::Procedural(_)));
    let low = prism(4, 0.0, 1.0);
    let mut budget = Budget::unlimited();
    let got = asked([flat(&low, 1.0), face], &mut budget, &Stop::new()).unwrap();
    assert_eq!(got, Place::One);
    assert!(budget.used() < 200, "{}", budget.used());
}

/// The caller says so: a pair whose proof runs out is undecided for that reason, and a stop cancels the check.
#[test]
fn the_near_touch_passes_a_short_grant_and_a_stop_on() {
    // a block with a slit 1.2e-5 inside its side at x = 0
    let ring = |q: [[f64; 2]; 4]| -> Vec<Segment> {
        let p = |i: usize| Point2::new(q[i % 4][0], q[i % 4][1]);
        (0..4).map(|i| Segment::line(p(i), p(i + 1))).collect()
    };
    let t = 1.2 * ZONE;
    let outer = ring([[0.0, 0.0], [6.0, 0.0], [6.0, 4.0], [0.0, 4.0]]);
    let slit = ring([[t, 1.0], [t, 3.0], [1.0, 3.0], [1.0, 1.0]]);
    let doc = Document::default();
    let region = Region::new(outer, vec![slit], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(2.0));
    let both = made::extrude(&region, &frame, span, &doc).unwrap().body;
    let side = |x: f64| -> Face<'_> {
        let at = |f: &Face<'_>| f.uses().all(|u| u.edge().start().point().x == x);
        both.faces().find(at).unwrap()
    };
    let faces = [side(0.0), side(t)];
    let far = Extent::known([5.0; 3]);
    let limit = Limit::new(ZONE, Resolution::default(), &far);
    let ask = |budget: &mut Budget, stop: &Stop, out: &mut Found| {
        super::super::near_touch(&both, faces, (limit, 5.0), budget, stop, out)
    };
    let mut out = Found::default();
    ask(&mut Budget::unlimited(), &Stop::new(), &mut out).unwrap();
    assert!(out.list.is_empty() && out.undecided.is_empty());
    ask(&mut Budget::new(3), &Stop::new(), &mut out).unwrap();
    let why = |u: &Undecided| {
        matches!(
            u,
            Undecided::ShellsTouch {
                why: Why::Exhausted,
                ..
            }
        )
    };
    assert!(out.list.is_empty() && out.undecided.len() == 1 && out.undecided.iter().all(why));
    let stop = Stop::new();
    stop.set();
    assert!(ask(&mut Budget::unlimited(), &stop, &mut out).is_err());
}

/// Two flat sheets 1.5 resolutions apart, the trim along one end of the upper one a straight line of 100,000 points:
/// what the box it is ranged over reads of that trim is paid for before, a short grant ends it, and so does a stop
/// raised between two parts of it.
#[test]
fn a_dense_trim_along_an_end_is_paid_for_and_stopped() {
    const N: u32 = 100_000;
    let z = 1.0 + 1.5 * ZONE;
    let ends = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let points = [[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]].map(|[x, y]| [x, y, z]);
    let points = scx_nurbs_surface::Net::new(2, 2, points.to_vec()).unwrap();
    let net = scx_nurbs_surface::NurbsSurface::new(ends(0.0, 1.0), ends(0.0, 1.0), points, None);
    let net = net.unwrap();
    let on = Surface::Nurbs(Arc::new(net.clone()));
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let doc = Document::default();
    let loops = box_loops(&over).unwrap();
    let (sheet, id) = iso_sheet(&on, &net, loops, false, &mut Budget::unlimited(), doc).unwrap();
    let mut draft = sheet.into_draft();
    let u = &mut draft.face_mut(id).unwrap().loops[0].uses[0];
    let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
        panic!("a trim");
    };
    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
    let part = |k: u32| f64::from(k) / f64::from(N);
    let mut knots = vec![0.0];
    knots.extend((0..=N).map(part));
    knots.push(1.0);
    let at = |t: f64| [a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t];
    let line = NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        (0..=N).map(|k| at(part(k))).collect(),
        None,
    );
    let dense = Curve2::Nurbs(Arc::new(line.unwrap()));
    // the edge's own parameter is kept where it runs over the unit interval
    assert_eq!((interval.min(), interval.max()), (0.0, 1.0));
    *curve = dense;
    let (sheet, _) = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap();
    let (face, low) = (sheet.face(id).unwrap(), prism(4, 0.0, 1.0));
    let faces = [flat(&low, 1.0), face];
    let mut whole = Budget::unlimited();
    assert_eq!(asked(faces, &mut whole, &Stop::new()).unwrap(), Place::Two);
    assert!(whole.used() > u64::from(N), "{}", whole.used());
    let mut short = Budget::new(1000);
    let got = asked(faces, &mut short, &Stop::new());
    assert!(matches!(got, Err(Halt::Exhausted)), "{got:?}");
    let (stop, mut read) = (Stop::new(), 0);
    let got = Ranged::new(face).read(|n| {
        read += n;
        if read > 1000 {
            stop.set();
        }
        step(n, &mut Budget::unlimited(), &stop)
    });
    assert!(matches!(got, Err(Halt::Cancelled)), "{got:?}");
    assert!(read < 2000, "{read}");
}

/// A slab between two flats says nothing of how the shortest way across it leans: 80 km out along x, a flat leaning
/// that way, its slab thinner than the resolution by what the rounding there would allow along its normal.
#[test]
fn a_leaning_slab_is_not_told_by_its_normal_s_rounding() {
    let far = Extent::known([8e7, 1.0, 1.0]);
    let limit = Limit::new(ZONE, Resolution::default(), &far);
    let lean = [0.06, 0.0, (1.0 - 0.06_f64 * 0.06).sqrt()].map(Ivl::from);
    let mut budget = Budget::unlimited();
    let mut told = |gap: f64, n| told_across(limit, gap, n, &mut budget);
    assert_eq!(told(0.9977 * ZONE, lean), Place::Open);
    assert_eq!(told(0.99 * ZONE, lean), Place::One);
    assert_eq!(told(ZONE, lean), Place::Two);
    let up = [0.0, 0.0, 1.0].map(Ivl::from);
    assert_eq!(told(ZONE - 1e-15, up), Place::Two);
    assert_eq!(told(ZONE - 1e-13, up), Place::One);
}

/// Two prisms either side of a slab exactly the resolution thick that leans 45 degrees: every face of one is parted
/// from every face of the other along the slab, the sides too, whose boxes reach over it.
#[test]
fn a_leaning_slab_parts_the_sides_beside_it() {
    let doc = Document::default();
    let slab = |at: &[[f64; 2]]| {
        let at: Vec<Point2> = at.iter().map(|&[x, z]| Point2::new(x, z)).collect();
        let outer = (0..at.len())
            .map(|i| Segment::line(at[i], at[(i + 1) % at.len()]))
            .collect();
        let region = Region::new(outer, vec![], Resolution::default()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(5.0));
        made::extrude(&region, &frame, span, &doc).unwrap().body
    };
    for (t, want) in [(1.0, Place::Two), (0.999, Place::One)] {
        // along the frame's x, the body's z, and its y, the body's x
        let d = t * ZONE * 2.0_f64.sqrt();
        let one = slab(&[[0.0, 0.0], [2.0, 2.0], [0.0, 2.0]]);
        let other = slab(&[[0.0, -d], [2.0, 2.0 - d], [2.0, -5.0], [0.0, -5.0]]);
        for a in one.faces() {
            for b in other.faces() {
                let got = asked([a, b], &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert!(got == Place::Two || want != Place::Two, "{t}: {got:?}");
            }
        }
        // the two walls themselves
        let leans = |f: &Face<'_>| {
            let n = across(f.surface()).unwrap();
            n.x.abs() > 0.1 && n.z.abs() > 0.1
        };
        let walls = [&one, &other].map(|b| b.faces().find(leans).unwrap());
        let got = asked(walls, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(got, want, "{t}");
    }
}
