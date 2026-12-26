// Written for solidcorex. Apache-2.0.
//! The places [`nearest_places`] lists at the corners of a face, along a cone in a bore, and over
//! faces with very many edges (issue 523).
//!
//! The lids are flat sheets, so that what is nearest at a corner has a closed form, and a corner is
//! one inside an edge, one between a line and an arc that touch, or the one end of a closed curve.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_bodyq::{ContactError, NearestPlaces, Place, SmallMotion, Spread, nearest_places};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, Entity, Face, FaceId, FaceRecord, RegionId,
    ShellRecord, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{Region, Segment, Span, cone, extrude, sphere};

/// The rounding allowed on a gap and on a rate.
const CLOSE: f64 = 1e-9;

/// Numbers from a seed, the same in every run.
struct Dice(u64);

impl Dice {
    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * ((self.0 >> 11) as f64 / (1_u64 << 53) as f64)
    }
}

/// The world frame and `n` drawn ones.
fn frames(n: usize) -> Vec<Frame> {
    let mut dice = Dice(523);
    let mut way = || {
        let [x, y, z] = [(); 3].map(|()| dice.within(-1.0, 1.0));
        Vec3::new(x, y, z)
    };
    let mut out = vec![Frame::WORLD];
    while out.len() <= n {
        out.extend(Frame::new((way() * 100.0).to_point(), way(), way()));
    }
    out
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(f: &Frame, [x, y, z]: [f64; 3]) -> Point3 {
    f.to_world(Point3::new(x, y, z))
}

fn way(f: &Frame, [x, y, z]: [f64; 3]) -> Vec3 {
    f.dir_to_world(Vec3::new(x, y, z))
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(Face::id).collect()
}

fn places(a: &Brep, b: &Brep, within: f64) -> NearestPlaces {
    let mut budget = Budget::new(200_000);
    let stop = Stop::new();
    nearest_places(a, &faces(a), b, &faces(b), within, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e}: {e:?}"))
}

/// Both ways round.
fn both(a: &Brep, b: &Brep, within: f64) -> [NearestPlaces; 2] {
    [places(a, b, within), places(b, a, within)]
}

#[track_caller]
fn check_gap(p: &Place, want: f64) {
    assert!(
        p.gap.lower() <= want + CLOSE && want - CLOSE <= p.gap.upper() && p.gap.width() < 1e-8,
        "{want} not in {:?}",
        p.gap
    );
}

/// An edge of a [`lid`], drawn in its plane from one corner to the next.
#[derive(Clone)]
enum Bit {
    /// Straight on to the next corner.
    Straight,
    /// The arc about a centre, anticlockwise or not.
    Arc([f64; 2], Sense),
    /// One spline of this degree over these points between the corners.
    Spline(usize, Vec<[f64; 2]>),
}

/// The flat sheet of the frame's plane inside `outline`, each corner with the edge that leaves it,
/// anticlockwise. With `turned` every edge is drawn the other way and used against its run.
fn lid(f: &Frame, outline: &[([f64; 2], Bit)], turned: bool) -> Brep {
    let doc = Document::default();
    let flat = |[x, y]: [f64; 2]| at(f, [x, y, 0.0]);
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let mut corners = Vec::new();
    for (p, _) in outline {
        corners.push(draft.add_vertex(VertexRecord::new(flat(*p))).unwrap());
    }
    let mut uses = Vec::new();
    for (i, (from, bit)) in outline.iter().enumerate() {
        let next = (i + 1) % outline.len();
        let (from, to) = (*from, outline[next].0);
        let (mut ends, mut run) = ([corners[i], corners[next]], [from, to]);
        if turned {
            ends.reverse();
            run.reverse();
        }
        let [from, to] = run;
        let (curve, over) = match bit {
            Bit::Straight => {
                let line = Line::new(flat(from), flat(to) - flat(from)).unwrap();
                (Curve::Line(line), [0.0, 1.0])
            }
            Bit::Arc(c, sense) => {
                // (a circle that turns the other way runs its parameter the other way)
                let sense = if turned { sense.reversed() } else { *sense };
                let circle = Frame::new(flat(*c), f.z().as_vec(), f.x().as_vec()).unwrap();
                let (dx, dy) = (from[0] - c[0], from[1] - c[1]);
                let r = fmath::hypot(dx, dy);
                let circle = Circle::new(circle, mm(r), sense).unwrap();
                let turn = |p: [f64; 2]| fmath::atan2(p[1] - c[1], p[0] - c[0]) * sense.sign();
                let start = turn(from);
                let mut end = turn(to);
                while end <= start {
                    end += core::f64::consts::TAU;
                }
                (Curve::Circle(circle), [start, end])
            }
            Bit::Spline(degree, between) => {
                let mut between = between.clone();
                if turned {
                    between.reverse();
                }
                let points: Vec<[f64; 3]> = core::iter::once(from)
                    .chain(between)
                    .chain([to])
                    .map(|p| {
                        let p = flat(p);
                        [p.x, p.y, p.z]
                    })
                    .collect();
                let inner = points.len() - degree - 1;
                let mut knots = vec![0.0; degree + 1];
                knots.extend((1..=inner).map(|k| k as f64));
                knots.extend(vec![inner as f64 + 1.0; degree + 1]);
                let knots = KnotVector::new(*degree, knots).unwrap();
                let spline = NurbsCurve::<3>::new(knots, points, None).unwrap();
                (Curve::Nurbs(Arc::new(spline)), [0.0, inner as f64 + 1.0])
            }
        };
        let interval = Extent1d::new(over[0], over[1]).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        let edge = draft.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        uses.push((
            edge,
            if turned {
                Sense::Reversed
            } else {
                Sense::Forward
            },
        ));
    }
    let plane = Surface::Plane(Plane::new(*f));
    let loops = draft.exact_loops(&plane, &[uses], &doc).unwrap();
    draft
        .add_face(FaceRecord::new(plane, [outside, outside], loops))
        .unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A ball of radius 0.5.
fn ball(f: &Frame, o: [f64; 3]) -> Brep {
    let o = Frame::new(at(f, o), way(f, [0.0, 0.6, 0.8]), way(f, [1.0, 0.0, 0.0])).unwrap();
    sphere(&o, mm(0.5), &Document::default()).unwrap().body
}

/// The gap of [`ball`] to a point of the lid's plane.
fn off([x, y, z]: [f64; 3], [u, v]: [f64; 2]) -> f64 {
    fmath::hypot(fmath::hypot(x - u, y - v), z) - 0.5
}

/// The places are the single pairs at the lid's points `want`, to `by`.
#[track_caller]
fn check_points(got: &NearestPlaces, f: &Frame, side: usize, o: [f64; 3], want: &[[f64; 2]]) {
    assert_eq!(got.places().len(), want.len(), "{:?}", got.places());
    for &w in want {
        let p = at(f, [w[0], w[1], 0.0]);
        let place = got.places().iter().find(|q| {
            let foot = if side == 0 {
                &q.witness.a
            } else {
                &q.witness.b
            };
            foot.point.distance(p) < 1e-7
        });
        check_gap(
            place.unwrap_or_else(|| panic!("no {w:?}: {:?}", got.places())),
            off(o, w),
        );
    }
}

/// A lid with a sharp corner inside an edge, a polyline that is one spline, and one between two
/// edges, the ball beside both. The corner inside the edge is a place as the other is.
#[test]
fn a_corner_inside_an_edge_is_a_place() {
    let outline = [
        ([0.0, 0.0], Bit::Spline(1, vec![[4.0, 0.0]])),
        ([2.0, 2.0], Bit::Straight),
        ([4.0, 4.0], Bit::Straight),
        ([0.0, 4.0], Bit::Straight),
    ];
    for f in frames(3) {
        for turned in [false, true] {
            let a = lid(&f, &outline, turned);
            // (the first is square to both slants)
            for o in [[6.0, 2.0, 1.0], [7.0, 2.3, 0.6]] {
                let b = ball(&f, o);
                for (side, got) in both(&a, &b, 1.0).iter().enumerate() {
                    check_points(got, &f, side, o, &[[4.0, 0.0], [4.0, 4.0]]);
                }
            }
            // on the far side of the corner the edge itself is nearer
            let o = [2.5, -1.5, 0.5];
            let got = places(&a, &ball(&f, o), 0.1);
            check_points(&got, &f, 0, o, &[[2.5, 0.0]]);
        }
    }
}

/// 1319F: an edge that leaves a corner at next to no speed, bulges away from the ball by 7e-5 and
/// comes nearer at its other end. Whether its first pole is a hair before the corner, on it or
/// behind it, the corner is a place, also where its vertex is stored nearer than its edges.
#[test]
fn a_corner_an_edge_leaves_at_next_to_no_speed_is_a_place() {
    let o = [0.0, 0.0, 0.0];
    for f in frames(1) {
        for k in 0..=44_i32 {
            // 0, and 1e-15 to 1e-10 either way
            let size = 1e-15 * fmath::exp2(0.8 * f64::from((k - 1).rem_euclid(22)));
            let s = match k {
                0 => 0.0,
                1..=22 => size,
                _ => -size,
            };
            let outline = [
                ([1.0, 0.0], Bit::Straight),
                ([2.0, 0.0], Bit::Straight),
                ([2.0, 1.0], Bit::Straight),
                ([0.8, 1.0], Bit::Straight),
                (
                    [0.8, 0.02],
                    Bit::Spline(3, vec![[1.01, 0.01], [1.0 - s, 0.0]]),
                ),
            ];
            for turned in [false, true] {
                for by in [0.0, 1e-9, 1e-8] {
                    let a = lid(&f, &outline, turned);
                    let corner = at(&f, [1.0, 0.0, 0.0]);
                    let v = a.vertices().find(|v| v.point().distance(corner) < 1e-9);
                    let v = v.unwrap().id();
                    let mut draft = a.edit();
                    draft.vertex_mut(v).unwrap().point += way(&f, [-by, 0.0, 0.0]);
                    let a = draft.finish(&Document::default()).unwrap().0;
                    for (side, got) in both(&a, &ball(&f, o), 0.3).iter().enumerate() {
                        let case = format!("{s:e} {turned} {by} {side}");
                        assert_eq!(got.places().len(), 2, "{case}: {got:?}");
                        for want in [0.5 - by, off(o, [0.8, 0.02])] {
                            let holds = |p: &Place| {
                                p.gap.lower() <= want + CLOSE && want - CLOSE <= p.gap.upper()
                            };
                            assert!(got.places().iter().any(holds), "{case} {want}: {got:?}");
                        }
                    }
                }
            }
        }
    }
}

/// A corner that turns by a right angle, the ball straight out of it along one of its edges.
#[test]
fn a_right_corner_inside_an_edge_is_a_place() {
    let outline = [
        ([0.0, 0.0], Bit::Spline(1, vec![[4.0, 0.0], [4.0, 4.0]])),
        ([0.0, 4.0], Bit::Straight),
    ];
    for f in frames(3) {
        for turned in [false, true] {
            let a = lid(&f, &outline, turned);
            for o in [[5.5, -1.0, 1.0], [5.5, 0.0, 1.0], [4.0, -1.5, 1.0]] {
                for (side, got) in both(&a, &ball(&f, o), 0.05).iter().enumerate() {
                    check_points(got, &f, side, o, &[[4.0, 0.0]]);
                }
            }
        }
    }
}

/// A ball beside the long edge of a lid, from the middle of the edge out to more than its distance:
/// the search over the edge starts from the middle, and there Newton's steps may jump to and fro.
#[test]
fn a_place_far_from_the_middle_of_an_edge_is_exact() {
    let outline = [
        ([0.0, 0.0], Bit::Straight),
        ([12.0, 0.0], Bit::Straight),
        ([12.0, 3.0], Bit::Straight),
        ([0.0, 3.0], Bit::Straight),
    ];
    for f in frames(3) {
        let a = lid(&f, &outline, false);
        for k in 0..60 {
            let c = 2.6;
            let x = 6.0 + c * (0.4 + 0.015 * f64::from(k));
            let o = [x, -0.6 * c, 0.8 * c];
            let got = places(&a, &ball(&f, o), 0.5);
            check_points(&got, &f, 0, o, &[[x, 0.0]]);
        }
    }
}

/// A line that touches an arc at a corner: the face fills no angle there, and rounding says which
/// of the two comes first.
#[test]
fn a_corner_of_no_angle_is_a_place() {
    let (s, c) = fmath::sin_cos(1.0);
    let outline = [
        ([0.0, 0.0], Bit::Straight),
        ([3.0 * s, 0.0], Bit::Straight),
        (
            [3.0 * s, 3.0 - 3.0 * c],
            Bit::Arc([0.0, 3.0], Sense::Reversed),
        ),
    ];
    let o = [-1.0, 0.3, 0.8];
    for f in frames(24) {
        for turned in [false, true] {
            let a = lid(&f, &outline, turned);
            for (side, got) in both(&a, &ball(&f, o), 0.1).iter().enumerate() {
                check_points(got, &f, side, o, &[[0.0, 0.0]]);
            }
        }
    }
}

/// A drop: one closed curve with a corner where it closes.
#[test]
fn the_corner_of_a_closed_curve_is_a_place() {
    let outline = [([0.0, 0.0], Bit::Spline(3, vec![[5.0, -4.0], [5.0, 4.0]]))];
    for f in frames(3) {
        for turned in [false, true] {
            let a = lid(&f, &outline, turned);
            for o in [[-1.5, 0.2, 1.0], [-1.0, -0.4, 0.3]] {
                for (side, got) in both(&a, &ball(&f, o), 0.05).iter().enumerate() {
                    check_points(got, &f, side, o, &[[0.0, 0.0]]);
                }
            }
        }
    }
}

/// An edge that leaves a corner square to the ball and then bends towards it: the corner is no
/// place, and the edge's far end is.
#[test]
fn a_corner_an_edge_bends_nearer_from_is_none() {
    let (s, c) = fmath::sin_cos(1.0);
    let end = [2.0 * c - 2.0, 2.0 * s];
    let outline = [
        ([0.0, 0.0], Bit::Straight),
        ([4.0, -4.0], Bit::Straight),
        ([4.0, 4.0], Bit::Straight),
        (end, Bit::Arc([-2.0, 0.0], Sense::Reversed)),
    ];
    let kinked = [
        ([0.0, 0.0], Bit::Straight),
        ([4.0, -4.0], Bit::Spline(1, vec![[4.0, 4.0]])),
        (end, Bit::Arc([-2.0, 0.0], Sense::Reversed)),
    ];
    let o = [-3.0, 0.0, 0.4];
    for f in frames(3) {
        for turned in [false, true] {
            for outline in [&outline[..], &kinked[..]] {
                let a = lid(&f, outline, turned);
                let got = places(&a, &ball(&f, o), 1.0);
                check_points(&got, &f, 0, o, &[end]);
            }
        }
    }
}

/// A cone of 10 degrees to a side with its apex at `from` before the frame's origin, so that one of
/// its straight lines, not its seam, runs along `x` from there to `to`. Its axis leans to `z`.
fn leaning(f: &Frame, from: f64, to: f64) -> Brep {
    let (s, c) = fmath::sin_cos(10.0_f64.to_radians());
    let l = to - from;
    let axis = way(f, [c, 0.0, s]);
    let foot = at(f, [from, 0.0, 0.0]) + axis * (l * c);
    // (the seam a quarter turn off that line)
    let base = Frame::new(foot, -axis, way(f, [0.0, 1.0, 0.0])).unwrap();
    let radii = [mm(l * s), mm(0.0)];
    cone(&base, radii, mm(l * c), &Document::default())
        .unwrap()
        .body
}

/// A plate over `x` from `from` to `to` with a bore along `x` about `z = up`.
fn bored(f: &Frame, radius: f64, up: f64, [from, to]: [f64; 2]) -> Brep {
    let doc = Document::default();
    let base = Frame::new(
        at(f, [from, 0.0, up]),
        way(f, [1.0, 0.0, 0.0]),
        way(f, [0.0, 0.6, 0.8]),
    );
    let c = radius + 5.0;
    let p = Point2::new;
    let outline = [[-c, -c], [c, -c], [c, c], [-c, c]];
    let outline = (0..4)
        .map(|i| {
            let ([x, y], [u, v]) = (outline[i], outline[(i + 1) % 4]);
            Segment::line(p(x, y), p(u, v))
        })
        .collect();
    let hole = vec![Segment::circle(p(0.0, 0.0), radius, Sense::Forward)];
    let region = Region::new(outline, vec![hole], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(to - from));
    extrude(&region, &base.unwrap(), span, &doc).unwrap().body
}

/// The one place is a run of one piece from `ends[0]` to `ends[1]` along the frame's `x`, on the
/// line the cone lies along (`side` says which body it is).
#[track_caller]
fn check_run(got: &NearestPlaces, f: &Frame, side: usize, gap: f64, ends: [f64; 2]) {
    assert_eq!(got.places().len(), 1, "{:?}", got.places());
    let p = &got.places()[0];
    check_gap(p, gap);
    let Spread::Run(runs) = &p.spread else {
        panic!("{:?}", p.spread)
    };
    assert_eq!(runs.len(), 1, "{runs:?}");
    let r = &runs[0];
    let on = if side == 0 { &r.a } else { &r.b };
    let [s, e] = [on.point(r.from), on.point(r.to)];
    let [t, u] = ends.map(|x| at(f, [x, 0.0, 0.0]));
    let off = s.distance(t).max(e.distance(u));
    let back = s.distance(u).max(e.distance(t));
    assert!(off.min(back) < 1e-7, "{s:?} to {e:?} for {t:?} to {u:?}");
}

/// A cone in a bore that one of its straight lines runs along: as near all along that line, 0.1
/// from the wall. (Its axis crosses the bore's nowhere near square.)
#[test]
fn a_cone_along_the_wall_of_a_bore_is_nearest_along_a_line() {
    for f in frames(3) {
        let a = bored(&f, 20.0, 19.9, [-5.0, 30.0]);
        let b = leaning(&f, 0.0, 20.0);
        for (side, got) in both(&b, &a, 0.01).iter().enumerate() {
            check_run(got, &f, side, 0.1, [0.0, 20.0]);
            let entity = |e: Entity| matches!(e, Entity::Face(_));
            assert!(got.places()[0].on[0].iter().all(|e| entity(*e)));
            // the cone moved up, and turned about the middle of the line
            let up = way(&f, [0.0, 0.0, if side == 0 { -1.0 } else { 1.0 }]);
            let r = got.rate(&SmallMotion::shifted(up)).unwrap();
            assert!((r.along.lower() - 1.0).abs() < 1e-6 && (r.against.upper() + 1.0).abs() < 1e-6);
            let lean = way(&f, [0.0, 1.0, 0.0]);
            let lean = SmallMotion::turned(lean, at(&f, [10.0, 0.0, 0.0]));
            let r = got.rate(&lean).unwrap();
            assert!((r.along.lower() + 10.0).abs() < 1e-6, "{r:?}");
            assert!((r.against.lower() + 10.0).abs() < 1e-6, "{r:?}");
        }
        // the plate ends before the cone does
        let short = bored(&f, 20.0, 19.9, [3.0, 12.0]);
        check_run(&places(&b, &short, 0.01), &f, 0, 0.1, [3.0, 12.0]);
    }
}

/// Where the cone is rounder than the bore it leaves the line: past the place at which it bends as
/// a circle of the depth of the bore's axis does, 2.9 here, the far side of the cone is nearer.
#[test]
fn a_cone_too_wide_for_the_line_is_nearest_along_a_part_of_it() {
    let (s, c) = fmath::sin_cos(10.0_f64.to_radians());
    let end = 2.9 * c / s;
    for f in frames(3) {
        let a = bored(&f, 3.0, 2.9, [-5.0, 30.0]);
        // it ends just before, at, or a little after that place
        for to in [end - 1.0, end + 0.2] {
            let b = leaning(&f, 0.0, to);
            for (side, got) in both(&b, &a, 0.02).iter().enumerate() {
                let run = got.places().iter().find(|p| {
                    let Spread::Run(r) = &p.spread else {
                        return false;
                    };
                    let on = |t: f64| {
                        let r = &r[0];
                        if side == 0 {
                            r.a.point(t)
                        } else {
                            r.b.point(t)
                        }
                    };
                    let long = on(r[0].from).distance(on(r[0].to));
                    (long - to.min(end)).abs() < 1e-6
                });
                check_gap(run.unwrap_or_else(|| panic!("{:?}", got.places())), 0.1);
            }
        }
    }
}

/// The cone on the wall of the bore, touching it all along a line. The search for a crossing beside
/// the line does not end, and the answer says so: it is no list and no rate.
#[test]
fn a_cone_that_touches_along_a_line_is_no_list() {
    let f = Frame::WORLD;
    let (a, b) = (bored(&f, 20.0, 20.0, [-5.0, 30.0]), leaning(&f, 0.0, 20.0));
    let mut budget = Budget::new(20_000);
    let got = nearest_places(
        &b,
        &faces(&b),
        &a,
        &faces(&a),
        0.01,
        &mut budget,
        &Stop::new(),
    );
    let Err(ContactError::Short { reached, .. }) = got else {
        panic!("{got:?}");
    };
    assert!(reached.gap.lower() <= 1e-9, "{reached:?}");
}

/// Two parts that keep one distance along a line none of the closed forms knows, a cone in a wider
/// one that leans so that a straight line of each runs along the other's: no list, and never a
/// short one.
#[test]
fn a_line_with_no_closed_form_is_no_list() {
    let f = Frame::WORLD;
    let doc = Document::default();
    let b = leaning(&f, 0.0, 20.0);
    // a hollow cone of 20 degrees to a side, its line along `x` at `z = -0.1`
    let (s, c) = fmath::sin_cos(20.0_f64.to_radians());
    let l = 30.0;
    let axis = way(&f, [c, 0.0, s]);
    let foot = at(&f, [-5.0, 0.0, -0.1]) + axis * (l * c);
    let base = Frame::new(foot, -axis, way(&f, [0.0, 1.0, 0.0])).unwrap();
    let made = cone(&base, [mm(l * s), mm(0.0)], mm(l * c), &doc).unwrap();
    let wall = [made.faces.wall];
    let mut budget = Budget::new(20_000);
    let stop = Stop::new();
    let got = nearest_places(&b, &faces(&b), &made.body, &wall, 0.01, &mut budget, &stop);
    assert!(matches!(got, Err(ContactError::Short { .. })), "{got:?}");
}

/// A plate of `n` by `n` round holes of radius 1, 4 apart, `thick` high.
fn holes(f: &Frame, n: usize, thick: f64) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let l = 4.0 * n as f64;
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(l, 0.0)),
        Segment::line(p(l, 0.0), p(l, l)),
        Segment::line(p(l, l), p(0.0, l)),
        Segment::line(p(0.0, l), p(0.0, 0.0)),
    ];
    let inner = (0..n * n)
        .map(|i| {
            let c = p(4.0 * (i % n) as f64 + 2.0, 4.0 * (i / n) as f64 + 2.0);
            vec![Segment::circle(c, 1.0, Sense::Forward)]
        })
        .collect();
    let region = Region::new(outline, inner, doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(thick));
    extrude(&region, f, span, &doc).unwrap().body
}

/// The work over many edges grows with their number and not with its square, and the pairs that lie
/// near are counted as they are found.
#[test]
fn many_holes_cost_what_lies_near() {
    let f = Frame::WORLD;
    let over = Frame::new(Point3::new(1.3, 0.7, 1.5), Vec3::Z, Vec3::X).unwrap();
    let stop = Stop::new();
    let cost = |n: usize| {
        let (a, b) = (holes(&f, n, 1.0), holes(&over, n, 1.0));
        let mut budget = Budget::unlimited();
        let got = nearest_places(&a, &faces(&a), &b, &faces(&b), 0.1, &mut budget, &stop);
        let got = got.unwrap();
        // the two flats, whatever is cut out of them
        assert_eq!(got.places().len(), 1);
        check_gap(&got.places()[0], 0.5);
        assert!(matches!(got.places()[0].spread, Spread::Area(_)));
        budget.used()
    };
    let (few, many) = (cost(3), cost(9));
    println!("{few} units for 9 holes a plate and {many} for 81");
    assert!(many < 20 * few, "{few} and {many} units");
}

/// The region a polygon bounds holds `p`.
fn is_in(polygon: &[[f64; 2]], [x, y]: [f64; 2]) -> bool {
    let mut inside = false;
    for (i, &[x0, y0]) in polygon.iter().enumerate() {
        let [x1, y1] = polygon[(i + 1) % polygon.len()];
        if (y0 > y) != (y1 > y) && x < x0 + (y - y0) / (y1 - y0) * (x1 - x0) {
            inside = !inside;
        }
    }
    inside
}

/// The points of the polygon's region nearest to `u` among those beside them. `None` where it is a
/// matter of rounding whether one is.
fn nearest_in(polygon: &[[f64; 2]], u: [f64; 2]) -> Option<Vec<[f64; 2]>> {
    const STEP: f64 = 1e-6;
    const NEAR: f64 = 1e-3;
    let to = |[x, y]: [f64; 2], [z, w]: [f64; 2]| [z - x, w - y];
    let unit = |[x, y]: [f64; 2]| {
        let l = fmath::hypot(x, y);
        [x / l, y / l]
    };
    let dot = |[x, y]: [f64; 2], [z, w]: [f64; 2]| x * z + y * w;
    let mut out = Vec::new();
    if is_in(polygon, u) {
        out.push(u);
    }
    // a step straight at `u` stays inside
    let opens = |p: [f64; 2]| {
        let [x, y] = unit(to(p, u));
        is_in(polygon, [p[0] + STEP * x, p[1] + STEP * y])
    };
    let n = polygon.len();
    for i in 0..n {
        let (p, next, last) = (polygon[i], polygon[(i + 1) % n], polygon[(i + n - 1) % n]);
        let (on, back) = (unit(to(p, next)), unit(to(p, last)));
        let away = to(p, u);
        let [s, t] = [dot(on, away), dot(back, away)];
        let long = dot(to(p, next), on);
        let foot = [p[0] + on[0] * s, p[1] + on[1] * s];
        let [x, y] = to(foot, u);
        if s.abs()
            .min(t.abs())
            .min((s - long).abs())
            .min(fmath::hypot(x, y))
            < NEAR
        {
            return None;
        }
        if s < 0.0 && t < 0.0 && !opens(p) {
            out.push(p);
        }
        if s > 0.0 && s < long && !opens(foot) {
            out.push(foot);
        }
    }
    Some(out)
}

/// Lids of random corners, some of them inside an edge, against the points nearest to the middle of
/// a ball that the polygon itself gives.
#[test]
fn every_place_of_random_lids_is_listed() {
    let mut dice = Dice(8523);
    let frames = frames(7);
    let (mut asked, mut found, mut inner) = (0, 0, 0);
    for case in 0..400 {
        let n = 3 + (dice.within(0.0, 6.0) as usize);
        // round the origin, near and far by turns, so that some corners go in
        let polygon: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let turn = (i as f64 + dice.within(-0.3, 0.3)) / n as f64;
                let (s, c) = fmath::sin_cos(turn * core::f64::consts::TAU);
                let r = dice.within(1.0, 5.0);
                [r * c, r * s]
            })
            .collect();
        let u = [dice.within(-8.0, 8.0), dice.within(-8.0, 8.0)];
        let o = [u[0], u[1], dice.within(0.6, 2.0)];
        let within = dice.within(0.0, 3.0);
        // the first corner is a vertex, and about half of the others are
        let mut outline: Vec<([f64; 2], Bit)> = Vec::new();
        let mut kinks = Vec::new();
        for (i, &p) in polygon.iter().enumerate() {
            if i > 0 && dice.within(0.0, 1.0) < 0.5 {
                kinks.push(p);
                match outline.last_mut() {
                    Some((_, Bit::Spline(_, between))) => between.push(p),
                    Some((_, bit)) => *bit = Bit::Spline(1, vec![p]),
                    None => {}
                }
            } else {
                outline.push((p, Bit::Straight));
            }
        }
        let Some(mut want) = nearest_in(&polygon, u) else {
            continue;
        };
        let least = want
            .iter()
            .map(|&w| off(o, w))
            .fold(f64::INFINITY, f64::min);
        if want
            .iter()
            .any(|&w| (off(o, w) - least - within).abs() < 1e-6)
        {
            continue;
        }
        want.retain(|&w| off(o, w) < least + within);
        let f = &frames[case % frames.len()];
        let a = lid(f, &outline, case % 2 == 1);
        let b = ball(f, o);
        for (side, got) in both(&a, &b, within).iter().enumerate() {
            check_points(got, f, side, o, &want);
        }
        asked += 1;
        found += want.len();
        inner += want.iter().filter(|w| kinks.contains(w)).count();
    }
    println!("{asked} lids, {found} places, {inner} at corners inside an edge");
    assert!(asked > 350 && inner > 40, "{asked} {inner}");
}
