// Written for solidcorex. Apache-2.0.
//! A patch is bounded by the body's own edges (row PF6637): the pin's fill
//! (`kernel::fill`'s `quilt_body`) puts each side on the edge's own curve record, cut where
//! the patch has a vertex inside it, so a circle stays that circle and a line that line, and a
//! caller can name the edge each piece came from. SolidCraft's
//! `surface_fixed_rim_keeps_more_source_corners_...` and its three circular rim tests read
//! that; here it is asked of plain shapes with closed forms:
//!
//! - a disc missing from a plane, G1: the plane again, the disc's area `pi r^2`;
//! - the round rim of a ball cut by a plane, G1 and through a point: the rim stays the
//!   circle, and the solid's volume lies between the cut ball's and the same with the tangent
//!   cone's tip (or the cylinder to the point's height) on it;
//! - half a post's side, its rim two lines and two half circles, G0: the half cylinder,
//!   `pi r h`;
//! - each of them moved and turned, and each on its NURBS twin (edges and faces).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, RegionId, ShellRecord};
use scx_check::{Scope, Undecided};
use scx_curve::Curve;
use scx_make::{G1_ANGLE, Tangency};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{Continuity, Fill, Patched, patch_loop};
use scx_stitch::open_edges;
use scx_surface::Surface;
use scx_tess::{
    DisplayGuide, DisplayGuidePoint, TessSpec, edge_index, face_index, mesh_with_guides,
};
use scx_testkit::bodies::made::{self, Region, Segment, Span, extrude};

const ZONE: f64 = 1e-6;

fn doc() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(ZONE)).unwrap())
}

fn with_cx<T>(d: &Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn area(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    scx_mass::area(b, acc, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn volume(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `body` with its faces but `keep` taken away: a sheet, outside on both sides.
fn sheet(body: &Brep, keep: &[FaceId], d: &Document) -> Brep {
    let mut dr = body.edit();
    for f in body.faces().filter(|f| !keep.contains(&f.id())) {
        dr.remove_face(f.id()).unwrap();
    }
    let used: Vec<EdgeId> = keep
        .iter()
        .flat_map(|&f| body.face(f).unwrap().record().loops.clone())
        .flat_map(|l| l.uses.into_iter().map(|u| u.edge))
        .collect();
    let mut ends = Vec::new();
    for e in body.edges() {
        if used.contains(&e.id()) {
            ends.extend(e.ends());
        } else {
            dr.remove_edge(e.id()).unwrap();
        }
    }
    for v in body.vertices().filter(|v| !ends.contains(&v.id())) {
        dr.remove_vertex(v.id()).unwrap();
    }
    for s in body.shells() {
        dr.remove_shell(s.id()).unwrap();
    }
    for r in body.regions().filter(|r| r.id() != RegionId::OUTSIDE) {
        dr.remove_region(r.id()).unwrap();
    }
    let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    for &f in keep {
        dr.edit_face(f, |r| r.sides = [shell, shell]).unwrap();
    }
    dr.finish(d).map_err(|u| u.cause).unwrap().0
}

/// A sheet with a rim to fill, and the rim.
struct Case {
    open: Brep,
    rim: Vec<EdgeId>,
    /// The world origin, moved with the body.
    centre: Point3,
}

/// A 40 x 40 plane face with a hole of radius 8 about (3, -2).
fn holed_plane(d: &Document) -> Case {
    let p = Point2::new;
    let c = [
        p(-20.0, -20.0),
        p(20.0, -20.0),
        p(20.0, 20.0),
        p(-20.0, 20.0),
    ];
    let outer = (0..4)
        .map(|k| Segment::line(c[k], c[(k + 1) % 4]))
        .collect();
    let hole = vec![Segment::circle(p(3.0, -2.0), 8.0, Sense::Reversed)];
    let region = Region::new(outer, vec![hole], d.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(5.0));
    let m = extrude(&region, &Frame::WORLD, span, d).unwrap();
    let top = m
        .body
        .faces()
        .find(|f| {
            f.record().loops.len() == 2
                && f.record().loops[0].uses.iter().all(|u| {
                    let e = m.body.edge(u.edge).unwrap();
                    let v = m.body.vertex(e.ends()[0]).unwrap();
                    (v.point().z - 5.0).abs() < 1e-9
                })
        })
        .unwrap()
        .id();
    let open = sheet(&m.body, &[top], d);
    let rim = open_edges(&open)
        .into_iter()
        .filter(|&e| is_circle(&open, e))
        .collect();
    Case {
        open,
        rim,
        centre: Point3::ORIGIN,
    }
}

fn is_circle(b: &Brep, e: EdgeId) -> bool {
    matches!(
        b.edge(e).unwrap().shape(),
        EdgeShape::Curve {
            curve: Curve::Circle(_),
            ..
        }
    )
}

/// The ball of radius 10 below z = 6 without its flat face: its rim the circle of radius 8.
fn cut_ball(d: &Document) -> Case {
    let ball = made::sphere(&Frame::WORLD, mm(10.0), d).unwrap().body;
    let at = Frame::new(Point3::new(-20.0, -20.0, 6.0), Vec3::Z, Vec3::X).unwrap();
    let block = made::block(&at, [mm(40.0); 3], d).unwrap().body;
    let cut = with_cx(d, |cx| boolean(&ball, &block, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let round: Vec<FaceId> = cut
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(|f| f.id())
        .collect();
    let open = sheet(&cut, &round, d);
    let rim = open_edges(&open);
    Case {
        open,
        rim,
        centre: Point3::ORIGIN,
    }
}

/// Half the side of a post of radius 5, 20 tall.
fn half_post(d: &Document) -> Case {
    let p = Point2::new;
    let outer = vec![
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
        Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
    ];
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    let m = extrude(&region, &Frame::WORLD, span, d).unwrap();
    let side = m.faces.walls[0][0];
    let rim = m.body.face(side).unwrap().record().loops[0]
        .uses
        .iter()
        .map(|u| u.edge)
        .collect();
    Case {
        open: m.body,
        rim,
        centre: Point3::ORIGIN,
    }
}

/// `c` turned about a skew axis and moved.
fn moved(c: &Case, d: &Document) -> Case {
    let axis = Vec3::new(1.0, 2.0, -0.7);
    let turn = Affine::rotation(Point3::new(3.0, -1.0, 2.0), axis, 0.83).unwrap();
    let mut dr = c.open.edit();
    dr.transform(&turn, d).unwrap();
    let by = Vec3::new(31.0, -17.0, 12.5);
    dr.transform(&Affine::translation(by), d).unwrap();
    let open = dr.finish(d).map_err(|u| u.cause).unwrap().0;
    let rim = c.rim.clone();
    Case {
        open,
        rim,
        centre: turn.apply(c.centre) + by,
    }
}

/// `c` with every face and every edge on its NURBS form.
fn twin(c: &Case, d: &Document) -> Case {
    let faces = scx_bodyq::nurbs_twin(&c.open, &[]).unwrap().body;
    let mut dr = faces.edit();
    for e in faces.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if matches!(curve, Curve::Nurbs(_)) {
            continue;
        }
        let n = curve.nurbs_over(*interval).unwrap();
        let interval = n.domain();
        dr.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(n)),
            interval,
        };
    }
    for f in faces.faces() {
        let (mut b, stop) = (Budget::unlimited(), Stop::new());
        dr.write_pcurves_fitting(f.id(), d, Proofs::Prove, &mut b, &stop)
            .unwrap();
    }
    let open = dr.finish(d).map_err(|u| u.cause).unwrap().0;
    let rim = c.rim.clone();
    Case {
        open,
        rim,
        centre: c.centre,
    }
}

/// `c`'s rim filled at `g` through `through`, and what every fill owes: each rim edge kept
/// under its id on its own curve, the edges round the patch on those curves alone and covering
/// each rim edge's interval once, every use's recorded distance and every raise within the zone
/// (a matched fill's within that fill's tolerance), and the check clean.
fn filled(
    (shape, at): (&str, Placed),
    c: &Case,
    g: Continuity,
    through: &[Point3],
    d: &Document,
) -> Patched {
    let name = &format!("{shape}, {at:?}, {g:?}");
    let p = with_cx(d, |cx| patch_loop(&c.open, &c.rim, g, through, 0.0, cx))
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let b = &p.done.body;
    let patch = &p.holes[0].faces;
    let within = p.holes[0].matched.map_or(ZONE, |m| m.tol);
    let mut covered: BTreeMap<EdgeId, Vec<Extent1d>> = BTreeMap::new();
    for e in b.edges() {
        let on = e.uses().filter(|u| patch.contains(&u.face().id()));
        if on.count() != 1 {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let own = c.rim.iter().find(|&&r| {
            let EdgeShape::Curve {
                curve: was,
                interval: over,
            } = c.open.edge(r).unwrap().shape()
            else {
                return false;
            };
            was == curve && over.min() <= interval.min() && interval.max() <= over.max()
        });
        let own = own.unwrap_or_else(|| panic!("{name}: {} is on no rim edge", e.id()));
        covered.entry(*own).or_default().push(*interval);
        for u in e.uses().filter(|u| patch.contains(&u.face().id())) {
            let off = u.bound().map_or(0.0, |x| x.acc.length().mm());
            assert!(off <= within, "{name}: {} is {off} off the patch", e.id());
        }
    }
    assert_eq!(covered.len(), c.rim.len(), "{name}");
    for (r, mut parts) in covered {
        assert!(b.edge(r).is_some(), "{name}: {r} is gone");
        let EdgeShape::Curve { interval, .. } = c.open.edge(r).unwrap().shape() else {
            panic!("{name}");
        };
        parts.sort_by(|a, b| a.min().total_cmp(&b.min()));
        assert_eq!(parts[0].min(), interval.min(), "{name}");
        assert_eq!(parts[parts.len() - 1].max(), interval.max(), "{name}");
        for w in parts.windows(2) {
            assert_eq!(w[0].max(), w[1].min(), "{name}");
        }
    }
    for r in &p.done.report.raised {
        assert!(r.after.length().mm() <= within, "{name}: {r:?}");
    }
    // The full check, its face pairs with it. Every pair it cannot decide is one of
    // [`UNDECIDED`]'s: no pair found crossing, and none undecided anywhere else.
    let findings = with_cx(d, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(findings.list.is_empty(), "{name}: {findings:?}");
    let known = UNDECIDED
        .iter()
        .filter(|(of, by, order, _)| (*of, *by, *order) == (shape, at, g))
        .flat_map(|(_, _, _, pairs)| *pairs)
        .collect::<Vec<_>>();
    for u in &findings.undecided {
        let (Undecided::SsiRefused { a, b, .. } | Undecided::FacesCross { a, b, .. }) = u else {
            panic!("{name}: {u:?}");
        };
        let pair = [a, b].map(|f| f.index());
        assert!(known.contains(&&pair), "{name}: {u:?}");
    }
    p
}

/// How a shape stands: as made, moved, on its NURBS twin, and that moved. Each is its own test:
/// the full check of one can take a minute (PF6799).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Placed {
    Made,
    Moved,
    Twin,
    TwinMoved,
}

/// A shape filled, and the pairs of faces the full check cannot decide there.
type Open = (&'static str, Placed, Continuity, &'static [[usize; 2]]);

/// The face pairs the full check leaves undecided on these bodies: a pair here may come to be
/// decided, no other may come to be undecided.
const UNDECIDED: &[Open] = &[
    // The turned ball and the ring's four patches round its rim, near tangent there (row
    // PF3321). With the one height field main had, the other three placements were undecided
    // and this one was not.
    (
        "ball",
        Placed::Moved,
        Continuity::G1,
        &[[1, 9], [1, 10], [1, 11], [1, 12]],
    ),
];

impl Placed {
    fn of(self, c: Case, d: &Document) -> Case {
        match self {
            Self::Made => c,
            Self::Moved => moved(&c, d),
            Self::Twin => twin(&c, d),
            Self::TwinMoved => moved(&twin(&c, d), d),
        }
    }
}

/// The whole square again: the rim is held within the zone, so the area to its length times
/// that.
fn flat(name: &str, p: &Patched) {
    let got = area(&p.done.body);
    assert!((got - 1600.0).abs() <= 16.0 * PI * ZONE, "{name}: {got}");
}

/// A disc missing from a plane is filled flat on its circle.
fn disc(at: Placed) {
    let d = doc();
    let name = &format!("disc, {at:?}");
    let c = at.of(holed_plane(&d), &d);
    let p = filled(("disc", at), &c, Continuity::G1, &[], &d);
    assert_eq!(p.holes[0].fill, Fill::Matched, "{name}");
    flat(name, &p);
    // Through the disc's centre it is the general fill's ring, the circle in quarters.
    let EdgeShape::Curve { curve, interval } = c.open.edge(c.rim[0]).unwrap().shape() else {
        panic!("{name}");
    };
    let [a, b] = [0.0, 0.5].map(|f| curve.point(interval.min() + interval.length() * f));
    let p = filled(("disc", at), &c, Continuity::G0, &[a.lerp(b, 0.5)], &d);
    assert_eq!(
        (p.holes[0].fill, p.holes[0].faces.len()),
        (Fill::Iso, 5),
        "{name}"
    );
    flat(name, &p);
    guided(name, &c, &p, &d);
}

/// The patch's faces alone, meshed with a guide from each piece of the rim to the middle of its
/// face's chart: a circle's angle along a side is a straight side of the chart, so every face is
/// one, and each guide starts at the rim's own point.
fn guided(name: &str, c: &Case, p: &Patched, d: &Document) {
    let quilt = sheet(&p.done.body, &p.holes[0].faces, d);
    let mut guides = Vec::new();
    let mut starts = Vec::new();
    for e in quilt.edges().filter(|e| e.uses().count() == 1) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{name}");
        };
        let face = e.uses().next().unwrap().face();
        let Surface::Nurbs(net) = face.surface() else {
            panic!("{name}");
        };
        let at = interval.min() + 0.3 * interval.length();
        let over = net.domain();
        guides.push(DisplayGuide {
            face: face_index(face.id()),
            points: vec![
                DisplayGuidePoint::Edge {
                    edge: edge_index(e.id()),
                    parameter: at,
                },
                DisplayGuidePoint::Surface(Point2::new(
                    0.5 * (over.x_min() + over.x_max()),
                    0.5 * (over.y_min() + over.y_max()),
                )),
            ],
        });
        starts.push(curve.point(at));
    }
    assert!(starts.len() >= 4 * c.rim.len(), "{name}");
    let spec = TessSpec::new(mm(0.01), d.resolution()).unwrap();
    let (mut b, stop) = (Budget::unlimited(), Stop::new());
    let got = mesh_with_guides(&quilt, &spec, &guides, &mut b, &stop)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let firsts: Vec<Point3> = got.guides.iter().map(|g| g[0]).collect();
    assert_eq!(firsts, starts, "{name}");
}

/// A cut ball's round rim stays its circle.
fn ball(at: Placed) {
    let d = doc();
    // Below z = 6: pi (z r^2 - z^3 / 3) from -10 to 6. The cone tangent to the ball along the
    // rim has its tip at z = 100 / 6.
    let low = PI * (1600.0 - (216.0 + 1000.0) / 3.0);
    let cone = low + PI * 64.0 * (100.0 / 6.0 - 6.0) / 3.0;
    let made = cut_ball(&d);
    let first = with_cx(&d, |cx| {
        patch_loop(&made.open, &made.rim, Continuity::G1, &[], 0.0, cx)
    });
    let first = volume(&first.unwrap().done.body);
    let name = &format!("ball, {at:?}");
    let c = at.of(made, &d);
    let p = filled(("ball", at), &c, Continuity::G1, &[], &d);
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Iso, 5), "{name}");
    for j in &h.joins {
        // Proved on the ball's twin. On the ball itself the proof gives up and the angle is
        // measured, 2.5e-5 and 3.1e-5 rad, as on the main before the rims were kept.
        let ok = match j.tangency {
            Tangency::Within { angle } => angle <= G1_ANGLE,
            Tangency::Unproven { sampled } => {
                matches!(at, Placed::Made | Placed::Moved) && sampled <= 1e-4
            }
        };
        assert!(ok, "{name}: {j:?}");
    }
    let v = volume(&p.done.body);
    assert!(low < v && v < cone, "{name}: {v}");
    // However the body stands or is written, the patch leaves the rim within `G1_ANGLE` of
    // the ball: two of them part by at most twice that over the rim's radius.
    assert!(
        (v - first).abs() <= 2.0 * G1_ANGLE * 8.0 * PI * 64.0,
        "{name}: {v}, {first}"
    );

    // Through a point 4 over the rim's centre at G0 it is the general fill's ring, the
    // circle in quarters, inside the cylinder that tall on the rim.
    let EdgeShape::Curve { curve, .. } = c.open.edge(c.rim[0]).unwrap().shape() else {
        panic!("{name}");
    };
    let middle = match curve {
        Curve::Circle(k) => k.frame().origin(),
        Curve::Nurbs(n) => {
            let over = n.domain();
            curve.point(over.min()).lerp(curve.point(over.mid()), 0.5)
        }
        k => panic!("{name}: {k:?}"),
    };
    let up = (middle - c.centre).normalized().unwrap();
    let p = filled(("ball", at), &c, Continuity::G0, &[middle + up * 4.0], &d);
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Iso, 5), "{name}");
    let v = volume(&p.done.body);
    assert!(low < v && v < low + PI * 64.0 * 4.0, "{name}: {v}");
}

/// A rim of lines and arcs is filled on them.
fn post(at: Placed) {
    let d = doc();
    let want = PI * 5.0 * 20.0;
    let name = &format!("post, {at:?}");
    let c = at.of(half_post(&d), &d);
    let p = filled(("post", at), &c, Continuity::G0, &[], &d);
    assert_eq!(p.holes[0].fill, Fill::Coons, "{name}");
    let got = area(&p.done.body);
    assert!((got - want).abs() <= 1e-9 * want, "{name}: {got}");
}

#[test]
fn a_disc_missing_from_a_plane_is_filled_flat_on_its_circle_as_made() {
    disc(Placed::Made);
}

#[test]
fn a_disc_missing_from_a_plane_is_filled_flat_on_its_circle_moved() {
    disc(Placed::Moved);
}

#[test]
fn a_disc_missing_from_a_plane_is_filled_flat_on_its_circle_on_its_twin() {
    disc(Placed::Twin);
}

#[test]
fn a_disc_missing_from_a_plane_is_filled_flat_on_its_circle_on_its_twin_moved() {
    disc(Placed::TwinMoved);
}

#[test]
fn a_cut_ball_s_round_rim_stays_its_circle_as_made() {
    ball(Placed::Made);
}

#[test]
fn a_cut_ball_s_round_rim_stays_its_circle_moved() {
    ball(Placed::Moved);
}

#[test]
fn a_cut_ball_s_round_rim_stays_its_circle_on_its_twin() {
    ball(Placed::Twin);
}

#[test]
fn a_cut_ball_s_round_rim_stays_its_circle_on_its_twin_moved() {
    ball(Placed::TwinMoved);
}

#[test]
fn a_rim_of_lines_and_arcs_is_filled_on_them_as_made() {
    post(Placed::Made);
}

#[test]
fn a_rim_of_lines_and_arcs_is_filled_on_them_moved() {
    post(Placed::Moved);
}

#[test]
fn a_rim_of_lines_and_arcs_is_filled_on_them_on_its_twin() {
    post(Placed::Twin);
}

#[test]
fn a_rim_of_lines_and_arcs_is_filled_on_them_on_its_twin_moved() {
    post(Placed::TwinMoved);
}
