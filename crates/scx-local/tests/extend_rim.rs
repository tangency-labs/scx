// Written for solidcorex. Apache-2.0.
//! The free rim of a tube with a lid, extended (scx#4092). The lid's vertex need not lie beside the
//! rim's: a wall read from a file without a seam gets one at the lid's vertex, and the rim comes in
//! two arcs. A pick of any arc extends the whole rim, as a pick of a rim in one piece does; the
//! areas are the whole tube's, cone's and disc's.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Draft, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    Measure, extend_sheet,
};
use scx_make::{Bound, face};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::interpolate_periodic;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Cylinder, Extrusion, Plane, Procedural, Sphere, Surface};

use crate::common::{class, doc, edge_through, mm, procedural_sheet, total_area, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const TURN: f64 = 2.0 * PI;

/// The tube's or cone's wall: how it is made and its slant, zero a tube.
#[derive(Clone, Copy, Debug)]
struct Wall {
    /// Its radius at the free rim, in the plane z = 0.
    r: f64,
    /// Its height.
    h: f64,
    /// Its half angle.
    half: f64,
    /// On its spline image.
    net: bool,
    /// Its faces, side by side round the turn.
    faces: u32,
    /// The seam's angle from the lid's vertex, in degrees.
    seam: f64,
}

const TUBE: Wall = Wall {
    r: 6.0,
    h: 20.0,
    half: 0.0,
    net: false,
    faces: 1,
    seam: 0.0,
};

fn turned(degrees: f64) -> Frame {
    let a = degrees.to_radians();
    let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap()
}

impl Wall {
    /// The wall alone.
    fn sheet(self) -> Brep {
        let frame = turned(self.seam);
        let s = if self.half == 0.0 {
            Surface::Cylinder(Cylinder::new(frame, mm(self.r), Sense::Forward).unwrap())
        } else {
            Surface::Cone(Cone::new(frame, mm(self.r), self.half, Sense::Forward).unwrap())
        };
        let at = |a: f64, v: f64| match &s {
            Surface::Cone(k) => k.from_step(Point2::new(a, v)),
            _ => Point2::new(self.r * a, v),
        };
        let step = TURN / f64::from(self.faces);
        let parts: Vec<Brep> = (0..self.faces)
            .map(|k| {
                let (lo, hi) = (
                    at(f64::from(k) * step, 0.0),
                    at(f64::from(k + 1) * step, self.h),
                );
                let over = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
                if self.net {
                    let n = s.to_nurbs(&over).unwrap();
                    let on = Surface::Nurbs(Arc::new(n.clone()));
                    let loops = scx_brep::iso_face::box_loops(&n.domain()).unwrap();
                    let mut budget = Budget::unlimited();
                    scx_brep::iso_face::iso_sheet(&on, &n, loops, true, &mut budget, doc())
                        .unwrap()
                        .0
                } else {
                    let bound = Bound::Box(over);
                    face(&s, &bound, &mut PlainCx::new().cx(&doc()))
                        .unwrap()
                        .body
                }
            })
            .collect();
        sewn(&parts)
    }

    /// The wall with a disc on its far rim, whose vertex lies at angle zero.
    fn lidded(self) -> Brep {
        let slant = self.h / fmath::cos(self.half);
        let (z, r) = (self.h, self.r + slant * fmath::sin(self.half));
        let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let disc =
            Segment::circle_seamed_at(Point2::ORIGIN, r, Point2::new(r, 0.0), Sense::Forward)
                .unwrap();
        let bound = Bound::Region(Region::new(vec![disc], vec![], doc().resolution()).unwrap());
        let lid = face(
            &Surface::Plane(Plane::new(f)),
            &bound,
            &mut PlainCx::new().cx(&doc()),
        );
        let whole = sewn(&[self.sheet(), lid.unwrap().body]);
        let free = whole.edges().filter(|e| e.fins().len() == 1).count();
        assert_eq!(free, self.faces as usize, "the lid is sewn on");
        whole
    }

    /// The area of the wall, `d` longer down its slant, and of the lid.
    fn area(self, d: f64, lid: bool) -> f64 {
        let end = |s: f64| self.r + s * fmath::sin(self.half);
        let slant = self.h / fmath::cos(self.half);
        let wall = PI * (end(-d) + end(slant)) * (slant + d);
        wall + if lid {
            PI * end(slant) * end(slant)
        } else {
            0.0
        }
    }
}

fn sewn(parts: &[Brep]) -> Brep {
    let refs: Vec<&Brep> = parts.iter().collect();
    stitch(&refs, Want::Sheets, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .done
        .body
}

/// The edges of the rim in the plane z = 0.
fn rim(b: &Brep) -> Vec<EdgeId> {
    let low = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        e.fins().len() == 1 && curve.point(interval.mid()).z.abs() < 1e-6
    };
    b.edges().filter(low).map(scx_brep::Edge::id).collect()
}

/// `b` with its rim split at the angles `cuts`, in degrees; one where a vertex is adds none.
fn cut(mut b: Brep, cuts: &[f64]) -> Brep {
    let on_rim = b.edge(rim(&b)[0]).unwrap().ends()[0];
    let start = b.vertex(on_rim).unwrap().point();
    for &a in cuts {
        let at = Point3::ORIGIN + turned(a).x().as_vec() * fmath::hypot(start.x, start.y);
        let foot = |e: EdgeId| {
            let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                panic!("a rim is a curve");
            };
            let mut budget = Budget::unlimited();
            let found = curve
                .invert_within(at, Some(interval), &mut budget, &Stop::new())
                .unwrap();
            let t = found.foot().at;
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t).distance(at));
            let within = interval.min() < t && t < interval.max();
            let inside =
                within && curve.point(t).distance(at) < 1e-6 && ends.iter().all(|&d| d > 1e-6);
            (t, inside)
        };
        let Some((e, (t, _))) = rim(&b).into_iter().map(|e| (e, foot(e))).find(|x| x.1.1) else {
            continue;
        };
        let mut d = b.edit();
        d.split_edge(e, t).unwrap();
        b = d.finish(&doc()).unwrap().0;
    }
    b
}

fn grown(
    b: &Brep,
    picks: &[EdgeId],
    d: f64,
    settings: &Settings,
) -> Result<Done<Extended>, LocalError> {
    measured(b, picks, d, Measure::AllAlong, settings)
}

fn measured(
    b: &Brep,
    picks: &[EdgeId],
    d: f64,
    measure: Measure,
    settings: &Settings,
) -> Result<Done<Extended>, LocalError> {
    let (dc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&dc, settings, &mut scratch, &stop, &NoTrace);
    extend_sheet(b, picks, mm(d), Continuation::Natural, measure, &mut cx)
}

/// Whether `x` says that a face may run back through itself.
fn owes_run_back(x: &Done<Extended>) -> bool {
    let owes = |w: &Warning| {
        matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::RunsBack
            }
        )
    };
    x.report.warnings.iter().any(owes)
}

/// `b` extended by `d` past its whole rim and past each arc of it alone: one answer, of the area
/// `want`, with every arc still an edge. A spline face that goes all round touches itself at its
/// seam; that it does not run back through itself is proved there too, so nothing is owed for it.
fn grows(what: &str, b: &Brep, d: f64, want: f64) {
    let arcs = rim(b);
    let picks = core::iter::once(arcs.clone()).chain(arcs.iter().map(|&e| vec![e]));
    for picked in picks {
        for proofs in BOTH {
            let what = format!("{what}, {picked:?} of {}, {proofs:?}", arcs.len());
            let settings = Settings::new().with_proofs(proofs);
            let got = grown(b, &picked, d, &settings);
            let x = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(!owes_run_back(&x), "{what}: {:?}", x.report.warnings);
            let got = total_area(&x.body);
            assert!((got - want).abs() < 1e-6, "{what}: {got} vs {want}");
            assert_eq!(class(&x.body), Class::Sheet, "{what}");
            assert_eq!(x.body.edges().len(), b.edges().len(), "{what}");
            let r = scx_check::check(&x.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
            assert!(r.is_clean(), "{what}: {r:?}");
        }
    }
}

/// The lid's vertex at any angle from the rim's, down to under a degree and at it: the tube of
/// radius 6 and length 20, its rim 5 on, has 2π·6·25 + 36π.
#[test]
fn the_free_rim_of_a_lidded_tube_extends_wherever_the_lid_has_its_vertex() {
    assert!((TUBE.area(5.0, true) - 1055.5751).abs() < 1e-4);
    for net in [false, true] {
        for degrees in [0.0, 0.5, 1.0, 35.13, 90.0, 180.0, 359.0] {
            // a spline face that goes all round takes seconds
            if net && degrees != 1.0 {
                continue;
            }
            let b = cut(Wall { net, ..TUBE }.lidded(), &[degrees]);
            assert_eq!(rim(&b).len(), if degrees == 0.0 { 1 } else { 2 });
            let what = format!("net {net}, the rim's vertex at {degrees}");
            grows(&what, &b, 5.0, TUBE.area(5.0, true));
        }
    }
}

/// A rim in any number of arcs, on a wall of one face or of four, its seam at the lid's vertex or
/// not, with the lid and without it; a tube, a cone that opens and one that closes, and their
/// spline images.
#[test]
fn a_rim_in_several_arcs_extends_as_one() {
    for half in [0.0, 0.2, -0.15] {
        for net in [false, true] {
            for (faces, seam) in [(1, 0.0), (1, 70.3), (4, 0.0), (4, 35.13)] {
                // spline pieces of a cone grow by lengths that differ along the rim, and are
                // refused by name with a rim in one piece a face too
                if net && half != 0.0 && faces > 1 {
                    continue;
                }
                let wall = Wall {
                    half,
                    net,
                    faces,
                    seam,
                    ..TUBE
                };
                for cuts in [&[][..], &[180.0], &[200.0, 10.0, 91.3]] {
                    for lid in [true, false] {
                        // a spline face that goes all round takes seconds: one of them
                        let one = half == 0.0 && seam != 0.0 && cuts.len() == 3 && lid;
                        if net && faces == 1 && !one {
                            continue;
                        }
                        let b = if lid { wall.lidded() } else { wall.sheet() };
                        let b = cut(b, cuts);
                        let what = format!("{wall:?}, cuts {cuts:?}, lid {lid}");
                        grows(&what, &b, 1.5, wall.area(1.5, lid));
                    }
                }
            }
        }
    }
}

/// Another tube with a lid, its rim's vertex a quarter turn and a bit from the lid's.
#[test]
fn a_shorter_wider_tube_with_a_lid_extends_too() {
    let tube = Wall {
        r: 7.25,
        h: 13.5,
        ..TUBE
    };
    let b = cut(tube.lidded(), &[97.0]);
    let want = PI * (2.0 * 7.25 * 18.3 + 7.25 * 7.25);
    grows("7.25 by 13.5", &b, 4.8, want);
}

/// Two closed splines: a smooth one through four points, and a drop, with a corner of 56 degrees at
/// its ends. Turned round, the drop sets out within a right angle of the way it did before.
fn closed_splines() -> [(&'static str, NurbsCurve<3>); 2] {
    let through = [
        [18.0, 0.0, 0.0],
        [0.0, 13.0, 0.0],
        [-18.0, 0.0, 0.0],
        [0.0, -13.0, 0.0],
    ];
    let smooth = interpolate_periodic(&through, &[0.0, 1.0, 2.0, 3.0, 4.0], 3).unwrap();
    let knots = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat());
    let drop = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 15.0],
        [10.0, 15.0],
        [0.0, 0.0],
    ];
    let drop = drop.map(|[x, y]| [x, y, 0.0]).to_vec();
    [
        ("smooth", smooth.into_curve().unwrap()),
        ("drop", NurbsCurve::new(knots.unwrap(), drop, None).unwrap()),
    ]
}

/// A tube on a closed spline, its rim one closed edge with one vertex (scx#4226) that runs either
/// way, or cut in two: 30 high, it grows by 7, so by 7/30 of its area, and its rim keeps its way.
#[test]
fn a_tube_on_a_closed_spline_extends_past_its_rim() {
    for (name, c) in closed_splines() {
        let turn = c.domain();
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let c = Curve::Nurbs(Arc::new(c));
        let e = Extrusion::new(&c, turn, Vec3::new(0.0, 0.0, 30.0), unit).unwrap();
        let extrusion: Surface = Procedural::new(e).unwrap().into();
        let over = Extent2d::from_intervals(turn, unit);
        let net = Surface::Nurbs(Arc::new(extrusion.to_nurbs(&over).unwrap()));
        for (kind, s) in [("extrusion", extrusion), ("net", net)] {
            let b = procedural_sheet(&s, over);
            let want = total_area(&b) * 37.0 / 30.0;
            let edited = |f: &dyn Fn(&mut Draft)| {
                let mut d = b.edit();
                f(&mut d);
                d.finish(&doc()).unwrap().0
            };
            let at = turn.min() + 0.425 * (turn.max() - turn.min());
            let one = rim(&b)[0];
            let turned = edited(&|d| d.turn_edge(one));
            let halved = edited(&|d| {
                d.split_edge(one, at).unwrap();
            });
            for (what, b) in [
                ("one edge", &b),
                ("turned", &turned),
                ("two edges", &halved),
            ] {
                let asked = BOTH.map(|p| [(p, Measure::AllAlong), (p, Measure::AtMiddle)]);
                for (proofs, measure) in asked.into_iter().flatten() {
                    let what = format!("{name} {kind}, {what}, {measure:?}, {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let (dc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&dc, &settings, &mut scratch, &stop, &NoTrace);
                    let how = Continuation::Natural;
                    let got = extend_sheet(b, &[one], mm(7.0), how, measure, &mut cx);
                    let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert!(!owes_run_back(&got), "{what}: {:?}", got.report.warnings);
                    let got = got.body;
                    let area = total_area(&got);
                    assert!((area - want).abs() < 1e-6, "{what}: {area} vs {want}");
                    assert_eq!(got.edges().len(), b.edges().len(), "{what}");
                    assert_eq!(class(&got), Class::Sheet, "{what}");
                    let moved = Vec3::new(0.0, 0.0, -7.0);
                    let (old, new) = (inside(b, one), inside(&got, one));
                    for (p, q) in old.into_iter().zip(new) {
                        assert!((p + moved).distance(q) < 1e-6, "{what}: {p:?} {q:?}");
                    }
                    let r = scx_check::check(&got, &mut PlainCx::new().cx(&doc()), Scope::Full);
                    assert!(r.unwrap().is_clean(), "{what}");
                }
            }
        }
    }
}

/// Two places inside edge `e`, in the order it runs.
fn inside(b: &Brep, e: EdgeId) -> [Point3; 2] {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("a rim is a curve");
    };
    [0.2, 0.7].map(|k| curve.point(interval.min() + k * (interval.max() - interval.min())))
}

/// The half of a ball has a rim that is one circle through both poles, but a meridian turns about
/// them: the two are no arcs of one rim, joined at a pole and moved together. A pick of one is
/// refused for the pole it ends at.
#[test]
fn the_meridians_of_half_a_ball_are_no_rim() {
    let ball = Sphere::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap();
    let at = |a: f64, b: f64| ball.from_step(Point2::new(a, b));
    let (lo, hi) = (at(0.0, -0.5 * PI), at(PI, 0.5 * PI));
    let over = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    let bound = Bound::Box(over);
    let half = face(
        &Surface::Sphere(ball),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    );
    let half = half.unwrap().body;
    let side = edge_through(&half, [10.0, 0.0, 0.0]);
    let (how, measure) = (Continuation::Natural, Measure::AtMiddle);
    let got = with_cx(|cx| extend_sheet(&half, &[side], mm(1.0), how, measure, cx));
    let ends = half.edge(side).unwrap().ends();
    let pole = |e: &LocalError| {
        matches!(e, LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::Vertex(v)))
            if ends.contains(v))
    };
    assert!(got.as_ref().is_err_and(pole), "{got:?}");
}

/// Two picks on two sides of four faces that are the pieces of one surface are no one side: refused
/// by name, though either alone builds.
#[test]
fn picks_on_both_rims_of_one_surface_in_pieces_are_refused() {
    let b = Wall {
        net: true,
        faces: 4,
        ..TUBE
    }
    .sheet();
    let far = edge_through(
        &b,
        [
            6.0 * core::f64::consts::FRAC_1_SQRT_2,
            6.0 * core::f64::consts::FRAC_1_SQRT_2,
            20.0,
        ],
    );
    let (near, settings) = (rim(&b)[0], Settings::new());
    for one in [near, far] {
        let got = grown(&b, &[one], 1.0, &settings).unwrap().body;
        assert!((total_area(&got) - TUBE.area(1.0, false)).abs() < 1e-6);
    }
    let got = grown(&b, &[near, far], 1.0, &settings);
    let refused = |e: &LocalError| {
        matches!(
            e,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::NotSide(_)))
        )
    };
    assert!(got.as_ref().is_err_and(refused), "{got:?}");
}

/// The arcs of a rim are looked for on the budget of the call: every grant below the least that
/// makes the sheet ends it as exhausted, and a stop ends it.
#[test]
fn a_rim_in_arcs_is_paid_for_and_can_be_stopped() {
    let b = cut(TUBE.lidded(), &[90.0, 200.0]);
    let run = |grant: u64, stopped: bool| {
        let (dc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let settings = Settings::new().with_budget(grant);
        let mut cx = Cx::new(&dc, &settings, &mut scratch, &stop, &NoTrace);
        let (picks, natural) = (&rim(&b)[..1], Continuation::Natural);
        extend_sheet(&b, picks, mm(5.0), natural, Measure::AllAlong, &mut cx)
            .map(|x| total_area(&x.body))
    };
    // three arcs, each asked for at its two ends, at least
    let least = (0..10_000)
        .find(|&grant| run(grant, false).is_ok())
        .unwrap();
    assert!(least >= 6, "{least}");
    for (grant, stopped, kind) in (0..least)
        .map(|grant| (grant, false, ErrorKind::Exhausted))
        .chain([(u64::MAX, true, ErrorKind::Cancelled)])
    {
        let got = run(grant, stopped);
        let found = got.as_ref().err().map(LocalError::kind);
        assert_eq!(found, Some(kind), "{grant}: {got:?}");
    }
    assert!((run(least, false).unwrap() - TUBE.area(5.0, true)).abs() < 1e-6);
}

/// A spline wall that closes on itself and narrows down to its rim: half as wide and a fifth as deep
/// every 20 down, so that its long sides meet in a line 25 below the top. The rim, in one edge and cut
/// in two, is extended to short of that line and is refused past it, in both modes, the wall one way
/// round and mirrored.
#[test]
fn a_closed_wall_is_extended_up_to_where_its_sides_meet() {
    let ring = [
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 20.0],
        [0.0, 20.0],
        [-15.0, 20.0],
        [-30.0, 10.0],
        [-30.0, 0.0],
        [-30.0, -10.0],
        [-15.0, -20.0],
        [0.0, -20.0],
        [15.0, -20.0],
        [30.0, -10.0],
        [30.0, 0.0],
    ];
    let inner = [0.25, 0.5, 0.75].map(|k| [k; 3]).concat();
    let round = KnotVector::new(3, [vec![0.0; 4], inner, vec![1.0; 4]].concat()).unwrap();
    let down = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    for side in [1.0, -1.0] {
        // from 20 above the rim's plane, where it is whole, to it
        let at = |[x, y]: [f64; 2]| [[side * x, y, 20.0], [side * x * 0.5, y * 0.2, 0.0]];
        let net = Net::new(13, 2, ring.into_iter().flat_map(at).collect()).unwrap();
        let n = NurbsSurface::new(round.clone(), down.clone(), net, None).unwrap();
        let over = n.domain();
        let b = procedural_sheet(&Surface::Nurbs(Arc::new(n)), over);
        let halved = {
            let mut d = b.edit();
            d.split_edge(rim(&b)[0], 0.425).unwrap();
            d.finish(&doc()).unwrap().0
        };
        for b in [&b, &halved] {
            for proofs in BOTH {
                let what = format!("{side} {} {proofs:?}", b.edges().len());
                let settings = Settings::new().with_proofs(proofs);
                // measured down the wall at the middle of the rim, where it leans by 15 in 20: 4
                // ends 3.2 below the rim and 8 ends 6.4 below it, the line lies 5 below it
                let to = |d| measured(b, &rim(b), d, Measure::AtMiddle, &settings);
                let short = to(4.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert!(!owes_run_back(&short), "{what}");
                let full =
                    scx_check::check(&short.body, &mut PlainCx::new().cx(&doc()), Scope::Full);
                assert!(full.unwrap().is_clean(), "{what}");
                let past = to(8.0).map(|x| total_area(&x.body));
                assert!(
                    matches!(
                        past,
                        Err(LocalError::Refused(LocalRefusal::Extend(
                            ExtendRefusal::RunsBack(_)
                        )))
                    ),
                    "{what}: {past:?}"
                );
            }
        }
    }
}

/// The proof across the seam is paid for by the call and can be stopped: the least grant that extends
/// a closed spline tube under exact proofs, one less, and a stop.
#[test]
fn the_proof_across_a_seam_is_paid_for_and_can_be_stopped() {
    let b = Wall { net: true, ..TUBE }.lidded();
    let run = |grant: u64, stopped: bool| {
        let (dc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let settings = Settings::new().with_budget(grant);
        let settings = settings.with_proofs(Proofs::Prove);
        let mut cx = Cx::new(&dc, &settings, &mut scratch, &stop, &NoTrace);
        let (picks, natural) = (rim(&b), Continuation::Natural);
        extend_sheet(&b, &picks, mm(5.0), natural, Measure::AllAlong, &mut cx)
            .map(|x| total_area(&x.body))
    };
    let (mut short, mut enough) = (0, 1 << 24);
    while enough - short > 1 {
        let grant = u64::midpoint(short, enough);
        if run(grant, false).is_ok() {
            enough = grant;
        } else {
            short = grant;
        }
    }
    // eight cells round the old wall and eight round the new part, each with each
    assert!(enough > 136, "{enough}");
    for (grant, stopped, kind) in [
        (short, false, ErrorKind::Exhausted),
        (short / 2, false, ErrorKind::Exhausted),
        (u64::MAX, true, ErrorKind::Cancelled),
    ] {
        let got = run(grant, stopped);
        let found = got.as_ref().err().map(LocalError::kind);
        assert_eq!(found, Some(kind), "{grant}: {got:?}");
    }
    assert!((run(enough, false).unwrap() - TUBE.area(5.0, true)).abs() < 1e-6);
}
