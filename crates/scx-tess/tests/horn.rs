// Written for solidcorex. Apache-2.0.
//! A quarter of a ring whose tube touches the ring's axis (issue 4788). Its curved face, held as a
//! spline, has two sides across the tube that are both the one point on the axis, and the tube
//! stands on end there: the face runs into the point as two needles, one from above and one from
//! below.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};
use scx_tess::{
    DisplayGuide, DisplayGuidePoint, TessError, TessSpec, display_plan, face_index,
    mesh_with_guides, plan,
};
use scx_testkit::mesh as oracle;

/// The area of every quarter here is less: the tube's a quarter of `4 pi^2 5 5`, and two discs of 5.
/// So is that of a smaller turn and of a flatter tube.
const AREA: f64 = 410.0;

/// A quarter of a ring, and how its curved face is written down.
#[derive(Clone, Copy, Debug)]
struct Quarter {
    /// How far the tube's middle is from the axis, and the tube's radius.
    c: f64,
    r: f64,
    /// Only what is under the plane z = 0.
    lower: bool,
    /// The net's first parameter runs round the tube, not round the axis.
    turned: bool,
    /// The first circle is two edges that meet at this share of it.
    split: Option<f64>,
    /// The two circles are held as circles, at the pace of their own angle and not the net's.
    circles: bool,
    /// The turn round the axis, and the tube's height as a share of its width.
    turn: f64,
    tall: f64,
    /// Where the ring's centre is.
    at: [f64; 3],
}

const HORN: Quarter = Quarter {
    c: 5.0,
    r: 5.0,
    lower: false,
    turned: false,
    split: None,
    circles: false,
    turn: FRAC_PI_2,
    tall: 1.0,
    at: [0.0; 3],
};

impl Quarter {
    /// The circle's part on this side of the axis: its first moment about the axis by a quarter
    /// turn (Pappus), half of it where only the lower half is kept.
    fn volume(self) -> f64 {
        let Self { c, r, .. } = self;
        let moment = if c < r {
            let h = (r * r - c * c).sqrt();
            c * (r * r * (PI - fmath::acos(c / r)) + c * h) + 2.0 / 3.0 * h * h * h
        } else {
            c * PI * r * r
        };
        moment * self.turn * self.tall * if self.lower { 0.5 } else { 1.0 }
    }

    /// The tube's net: 3 points round the axis by 9 round the tube, from the axis underneath and
    /// back up to it, or by 5 down to the plane z = 0.
    fn net(self) -> NurbsSurface<3> {
        let Self { c, r, .. } = self;
        let half = if c < r { fmath::acos(-c / r) } else { PI };
        let piece = half / 4.0;
        let count = if self.lower { 5_u32 } else { 9 };
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (turn, wu) in [
            ([1.0, 0.0], 1.0),
            (
                [
                    1.0,
                    fmath::sin(self.turn / 2.0) / fmath::cos(self.turn / 2.0),
                ],
                fmath::cos(self.turn / 2.0),
            ),
            (self.last(), 1.0),
        ] {
            for j in 0..count {
                let at = -half + piece * f64::from(j);
                let (reach, wv) = if j % 2 == 0 {
                    (r, 1.0)
                } else {
                    (r / fmath::cos(piece), fmath::cos(piece))
                };
                let end = c <= r && (j == 0 || j == 8);
                let level = end && c == r || j == 4;
                let x = if end { 0.0 } else { c + reach * fmath::cos(at) };
                let z = if level { 0.0 } else { reach * fmath::sin(at) };
                // on the tangent at the axis itself
                let x = if c == r && (j == 1 || j == 7) { 0.0 } else { x };
                let [ox, oy, oz] = self.at;
                points.push([ox + x * turn[0], oy + x * turn[1], oz + z * self.tall]);
                weights.push(wu * wv);
            }
        }
        let round = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut knots = vec![0.0; 3];
        let arcs = (count - 1) / 2;
        for k in 1..arcs {
            knots.extend([f64::from(k) / f64::from(arcs); 2]);
        }
        knots.extend([1.0; 3]);
        let tube = KnotVector::new(2, knots).unwrap();
        let n = count as usize;
        let (points, weights) = (
            Net::new(3, n, points).unwrap(),
            Net::new(3, n, weights).unwrap(),
        );
        NurbsSurface::new(round, tube, points, Some(weights)).unwrap()
    }

    /// The way from the axis to the last flat face.
    fn last(self) -> [f64; 2] {
        if self.turn == FRAC_PI_2 {
            [0.0, 1.0]
        } else {
            [fmath::cos(self.turn), fmath::sin(self.turn)]
        }
    }

    fn centre(self) -> Point3 {
        let [x, y, z] = self.at;
        Point3::new(x, y, z)
    }

    fn body(self) -> Brep {
        self.built(false)
    }

    /// The body, or its curved face alone as a sheet.
    fn built(self, sheet: bool) -> Brep {
        let Self { c, r, .. } = self;
        let doc = Document::default();
        let net = self.net();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let inside = if sheet {
            outside
        } else {
            let region = d.add_region(true).unwrap();
            d.add_shell(ShellRecord::new(region)).unwrap()
        };
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let curve = |held, at, from, to| EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(net.iso(held, at).unwrap())),
            interval: Extent1d::new(from, to).unwrap(),
        };
        let straight = |from: Point3, to: Point3| EdgeShape::Curve {
            curve: Curve::Line(Line::new(from, to - from).unwrap()),
            interval: unit,
        };
        let own = Surface::Nurbs(Arc::new(net.clone()));
        let place = |u: f64, v: f64| own.point(Point2::new(u, v));
        let mut vertex = |u, v| d.add_vertex(VertexRecord::new(place(u, v))).unwrap();
        // the corners of the net: at u = 0, then at u = 1, one vertex wherever one point
        let low = vertex(0.0, 0.0);
        let low = [low, if c > r { vertex(1.0, 0.0) } else { low }];
        let high = if self.lower {
            [vertex(0.0, 1.0), vertex(1.0, 1.0)]
        } else if c < r {
            [vertex(0.0, 1.0); 2]
        } else {
            low
        };
        // A circle about the tube's middle, from the axis on, where the flat face turned by `turn`.
        let circle = |turn: [f64; 2]| {
            let [x, y] = turn;
            let at = self.centre() + Vec3::new(c * x, c * y, 0.0);
            let frame = Frame::new(at, Vec3::new(y, -x, 0.0), Vec3::new(-x, -y, 0.0)).unwrap();
            Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let pace = if self.circles { TAU } else { 1.0 };
        let middle = self.split.map(|t| {
            let at = if self.circles {
                Curve::Circle(circle([1.0, 0.0])).point(t * TAU)
            } else {
                place(0.0, t)
            };
            (t, d.add_vertex(VertexRecord::new(at)).unwrap())
        });
        let side = |u: f64, from: f64, to: f64| {
            if self.circles {
                EdgeShape::Curve {
                    curve: Curve::Circle(circle(if u == 0.0 { [1.0, 0.0] } else { self.last() })),
                    interval: Extent1d::new(from * TAU, to * TAU).unwrap(),
                }
            } else {
                curve(ParamAxis::U, u, from, to)
            }
        };
        let mut edge = |shape, ends| d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let first = match middle {
            Some((t, m)) => vec![
                (edge(side(0.0, 0.0, t), [low[0], m]), 0.0, t),
                (edge(side(0.0, t, 1.0), [m, high[0]]), t, 1.0),
            ],
            None => vec![(edge(side(0.0, 0.0, 1.0), [low[0], high[0]]), 0.0, 1.0)],
        };
        let last = edge(side(1.0, 0.0, 1.0), [low[1], high[1]]);
        let seam = (c > r).then(|| edge(curve(ParamAxis::V, 0.0, 0.0, 1.0), low));
        let rim = self
            .lower
            .then(|| edge(curve(ParamAxis::V, 1.0, 0.0, 1.0), high));
        let (fw, rv) = (Sense::Forward, Sense::Reversed);
        let along = |o: [f64; 2], w: [f64; 2], from, to| {
            let (o, w) = if self.turned {
                ([o[1], 1.0 - o[0]], [w[1], -w[0]])
            } else {
                (o, w)
            };
            let line = Line2::new(Point2::new(o[0], o[1]), Vec2::new(w[0], w[1])).unwrap();
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: Extent1d::new(from, to).unwrap(),
            }
        };
        // Up the net at `u`, where the side there is.
        let up = |u: f64, from: f64, to: f64| {
            if !self.circles {
                return along([u, 0.0], [0.0, 1.0], from, to);
            }
            let (axis, other) = if self.turned {
                (AngleAxis::U, 1.0 - u)
            } else {
                (AngleAxis::V, u)
            };
            let line = AngleLine2::new(Arcs::turn(1.0), axis, 0.0, Sense::Forward, other, 0.0);
            UseGeom::Pcurve {
                curve: Curve2::AngleLine(line.unwrap()),
                interval: Extent1d::new(from * pace, to * pace).unwrap(),
            }
        };
        // The curved face's loop: along v = 0, up u = 1, back along v = 1 and down u = 0.
        let mut uses = Vec::new();
        let across = [1.0, 0.0];
        if let Some(seam) = seam {
            uses.push(EdgeUse::new(seam, fw, along([0.0, 0.0], across, 0.0, 1.0)));
        } else {
            let point = edge(EdgeShape::Collapsed, low);
            uses.push(EdgeUse::new(point, fw, along([0.0, 0.0], across, 0.0, 1.0)));
        }
        uses.push(EdgeUse::new(last, fw, up(1.0, 0.0, 1.0)));
        if let Some(back) = rim.or(seam) {
            uses.push(EdgeUse::new(back, rv, along([0.0, 1.0], across, 0.0, 1.0)));
        } else {
            let point = edge(EdgeShape::Collapsed, high);
            uses.push(EdgeUse::new(
                point,
                fw,
                along([1.0, 1.0], [-1.0, 0.0], 0.0, 1.0),
            ));
        }
        for &(e, from, to) in first.iter().rev() {
            uses.push(EdgeUse::new(e, rv, up(0.0, from, to)));
        }
        // what closes the two flat faces: nothing, a piece of the axis, or a line each at z = 0
        let closing = if self.lower {
            let (o, x, y) = (place(0.0, 0.0), place(0.0, 1.0), place(1.0, 1.0));
            let lines = [
                edge(straight(o, x), [low[0], high[0]]),
                edge(straight(o, y), [low[1], high[1]]),
            ];
            Some(lines)
        } else {
            (c < r).then(|| {
                [edge(
                    straight(place(0.0, 0.0), place(0.0, 1.0)),
                    [low[0], high[0]],
                ); 2]
            })
        };
        let surface = if self.turned {
            turned(&net)
        } else {
            net.clone()
        };
        let surface = Surface::Nurbs(Arc::new(surface));
        let tube = FaceRecord::new(surface, [outside, inside], vec![LoopRecord::new(uses)]);
        d.add_face(tube).unwrap();
        if sheet {
            return d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        }
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let mut front: Vec<_> = first.iter().map(|f| (f.0, fw)).collect();
        let mut back = vec![(last, rv)];
        if let Some([a, b]) = closing {
            front.push((a, rv));
            back.push((b, fw));
        }
        let [lx, ly] = self.last();
        let mut flat = vec![
            (-y, x, front),
            (Vec3::new(-ly, lx, 0.0), Vec3::new(lx, ly, 0.0), back),
        ];
        if let (Some([a, b]), Some(rim)) = (closing, rim) {
            flat.push((z, x, vec![(a, fw), (rim, fw), (b, rv)]));
        }
        for (normal, x, ring) in flat {
            let plane = Surface::Plane(Plane::new(Frame::new(self.centre(), normal, x).unwrap()));
            let loops = d.exact_loops(&plane, &[ring], &doc).unwrap();
            let face = FaceRecord::new(plane, [outside, inside], loops);
            d.add_face(face).unwrap();
        }
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The triangles of its mesh at `chord`: whole, closed, and as large as the body to the chord.
    fn mesh(self, chord: f64) -> usize {
        let body = self.body();
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let (m, stats) = plan(&body, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{self:?} at {chord}: {e}"));
        let left: Vec<_> = stats
            .unmeshed
            .iter()
            .map(|u| u.reason.to_string())
            .collect();
        assert!(left.is_empty(), "{self:?} at {chord}: {left:?}");
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        let bad = oracle::violations(&m, oracle::Limits::default());
        assert!(bad.is_empty(), "{self:?} at {chord}: {:?}", bad.first());
        let gap = oracle::volume_gap(&m, self.volume(), chord * AREA);
        assert!(gap.holds(), "{self:?} at {chord}: {gap:?}");
        m.triangles.len()
    }
}

/// `net` with its first parameter along the other's second, and its second back along the first:
/// the same side of it is up.
fn turned(net: &NurbsSurface<3>) -> NurbsSurface<3> {
    let (points, weights) = (net.points(), net.weights().unwrap());
    let (n, m) = (points.nrows(), points.ncols());
    let (mut p, mut w) = (Vec::new(), Vec::new());
    for j in 0..m {
        for i in (0..n).rev() {
            p.push(*points.get(i, j).unwrap());
            w.push(*weights.get(i, j).unwrap());
        }
    }
    NurbsSurface::new(
        net.knot_vector(ParamAxis::V).clone(),
        net.knot_vector(ParamAxis::U).clone(),
        Net::new(m, n, p).unwrap(),
        Some(Net::new(m, n, w).unwrap()),
    )
    .unwrap()
}

const CHORDS: [f64; 8] = [1.0, 0.1, 0.03, 0.01, 0.005, 0.003, 0.002, 0.001];

/// The same with the tube a little thinner has no point to close on: about as many triangles.
#[test]
fn a_ring_s_quarter_whose_tube_touches_the_axis_is_meshed_at_every_chord() {
    for turned in [false, true] {
        let horn = Quarter { turned, ..HORN };
        let clear = Quarter { r: 4.9, ..horn };
        for chord in CHORDS {
            let (here, there) = (horn.mesh(chord), clear.mesh(chord));
            assert!(
                here * 5 <= there * 6,
                "{here} triangles, {there} beside the axis"
            );
        }
    }
}

#[test]
fn a_ring_s_quarter_whose_tube_passes_the_axis_is_meshed_at_every_chord() {
    for c in [4.0, 4.9, 4.999] {
        for turned in [false, true] {
            for chord in CHORDS {
                Quarter { c, turned, ..HORN }.mesh(chord);
            }
        }
    }
}

#[test]
fn half_the_tube_closes_on_one_point_and_is_meshed_at_every_chord() {
    for turned in [false, true] {
        for chord in CHORDS {
            let half = Quarter {
                lower: true,
                turned,
                ..HORN
            };
            half.mesh(chord);
        }
    }
}

/// A vertex on one of the two circles puts a sample on it that the other has not.
#[test]
fn a_ring_s_quarter_with_a_vertex_on_one_circle_is_meshed_at_every_chord() {
    for split in [0.01, 0.37] {
        for turned in [false, true] {
            for chord in CHORDS {
                let cut = Quarter {
                    split: Some(split),
                    turned,
                    ..HORN
                };
                cut.mesh(chord);
            }
        }
    }
}

/// Circles held as circles: a place asked for on the net is not the same share of the circle's
/// angle.
#[test]
fn a_ring_s_quarter_between_two_circles_is_meshed_at_every_chord() {
    for split in [None, Some(0.01), Some(0.37)] {
        for turned in [false, true] {
            for chord in CHORDS {
                let round = Quarter {
                    split,
                    turned,
                    circles: true,
                    ..HORN
                };
                round.mesh(chord);
            }
        }
    }
}

/// A line held on the curved face stays the triangles' side, as long as on the surface to the
/// chord: a quarter of the circle of 10 the tube's outside is, less 0.2 of the net at each end.
#[test]
fn a_ring_s_quarter_holds_a_line_drawn_on_it_at_every_chord() {
    for turned in [false, true] {
        let body = Quarter { turned, ..HORN }.built(true);
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)));
        let face = face.unwrap().id();
        let ends = [0.2, 0.8].map(|u| {
            let at = if turned { [0.5, 1.0 - u] } else { [u, 0.5] };
            DisplayGuidePoint::Surface(Point2::new(at[0], at[1]))
        });
        let guide = DisplayGuide {
            face: face_index(face),
            points: ends.to_vec(),
        };
        // the angle of a rational quarter turn at the parameter u
        let angle = |u: f64| {
            let (a, b, c) = (
                (1.0 - u) * (1.0 - u),
                FRAC_1_SQRT_2 * 2.0 * u * (1.0 - u),
                u * u,
            );
            fmath::atan2(b + c, a + b)
        };
        let long = 10.0 * (angle(0.8) - angle(0.2));
        for chord in CHORDS {
            let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
            let guides = [guide.clone()];
            let budget = &mut Budget::unlimited();
            let m = mesh_with_guides(&body, &spec, &guides, budget, &Stop::new())
                .unwrap_or_else(|e| panic!("turned {turned} at {chord}: {e}"));
            let drawn: f64 = m.guides[0].windows(2).map(|w| (w[1] - w[0]).length()).sum();
            assert!(
                drawn <= long + 1e-9 && drawn > long - 3.0 * chord,
                "turned {turned} at {chord}: {drawn} of {long}"
            );
        }
    }
}

/// Other turns round the axis, a flattened tube, and the same body far from the origin.
#[test]
fn other_turns_heights_and_places_are_meshed_too() {
    let far = [1e4, -2e4, 3e4];
    for (turn, tall, at) in [
        (0.3, 1.0, [0.0; 3]),
        (1.0, 0.5, [0.0; 3]),
        (FRAC_PI_2, 0.2, [0.0; 3]),
        (FRAC_PI_2, 1.0, far),
        (1.0, 0.5, far),
    ] {
        for turned in [false, true] {
            for chord in [0.005, 0.003, 0.001] {
                let other = Quarter {
                    turned,
                    turn,
                    tall,
                    at,
                    ..HORN
                };
                other.mesh(chord);
            }
        }
    }
}

/// A display plan names no face as left out, whatever it may prove.
#[test]
fn a_display_plan_of_the_ring_s_quarter_has_every_face() {
    let body = HORN.body();
    for chord in [0.03, 0.005, 0.003] {
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        for proofs in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
            let budget = &mut Budget::unlimited();
            let (plan, _) = display_plan(&body, &spec, proofs, budget, &Stop::new()).unwrap();
            assert!(plan.unmeshed.is_empty(), "{proofs:?} at {chord}");
        }
    }
}

/// The rows are chosen at the first triangulation, not once the rounds have failed: the quarter
/// takes no more than four times the work of the tube a little off the axis. By the rounds first
/// it took eighteen times at the finest chord here.
#[test]
fn the_rows_are_laid_before_any_round_is_paid_for() {
    let work = |q: Quarter, chord: f64| {
        let body = q.body();
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let mut budget = Budget::unlimited();
        plan(&body, &spec, &mut budget, &Stop::new()).unwrap();
        budget.used()
    };
    for turned in [false, true] {
        let horn = Quarter { turned, ..HORN };
        for chord in CHORDS {
            let here = work(horn, chord);
            let there = work(Quarter { c: 5.1, ..horn }, chord);
            assert!(here <= 4 * there, "{here} against {there} at {chord}");
        }
    }
}

/// Sides with different samples and circles at their own pace, so edges are cut and rows laid:
/// the work it took is enough, one unit less is not, and a stop is a stop.
#[test]
fn the_rows_keep_to_the_budget_and_the_stop() {
    let round = Quarter {
        split: Some(0.37),
        circles: true,
        ..HORN
    };
    let body = round.body();
    let spec = TessSpec::new(Length::from_mm(0.005), body.resolution()).unwrap();
    let run = |budget: &mut Budget, stop: &Stop| plan(&body, &spec, budget, stop);
    let mut whole = Budget::unlimited();
    let (mesh, _) = run(&mut whole, &Stop::new()).unwrap();
    let (again, _) = run(&mut Budget::new(whole.used()), &Stop::new()).unwrap();
    assert_eq!(mesh.triangles, again.triangles);
    let short = run(&mut Budget::new(whole.used() - 1), &Stop::new());
    assert!(matches!(short, Err(TessError::Exhausted { .. })));
    let stop = Stop::new();
    stop.set();
    let stopped = run(&mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(TessError::Cancelled)));
}
