// Written for solidcorex. Apache-2.0.
//! A quarter of a ring whose tube touches the ring's axis (issue 4788). Its curved face, held as a
//! spline, has two sides across the tube that are both the one point on the axis, and the tube
//! stands on end there: the face runs into the point as two needles, one from above and one from
//! below.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};
use scx_tess::{TessSpec, plan};
use scx_testkit::mesh as oracle;

/// The area of every quarter here is less: the tube's a quarter of `4 pi^2 5 5`, and two discs of 5.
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
}

const HORN: Quarter = Quarter {
    c: 5.0,
    r: 5.0,
    lower: false,
    turned: false,
    split: None,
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
        moment * FRAC_PI_2 * if self.lower { 0.5 } else { 1.0 }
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
            ([1.0, 1.0], FRAC_1_SQRT_2),
            ([0.0, 1.0], 1.0),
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
                points.push([x * turn[0], x * turn[1], z]);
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

    fn body(self) -> Brep {
        let Self { c, r, .. } = self;
        let doc = Document::default();
        let net = self.net();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let region = d.add_region(true).unwrap();
        let inside = d.add_shell(ShellRecord::new(region)).unwrap();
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
        let middle = self.split.map(|t| (t, vertex(0.0, t)));
        let mut edge = |shape, ends| d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let first = match middle {
            Some((t, m)) => vec![
                (edge(curve(ParamAxis::U, 0.0, 0.0, t), [low[0], m]), 0.0, t),
                (edge(curve(ParamAxis::U, 0.0, t, 1.0), [m, high[0]]), t, 1.0),
            ],
            None => vec![(
                edge(curve(ParamAxis::U, 0.0, 0.0, 1.0), [low[0], high[0]]),
                0.0,
                1.0,
            )],
        };
        let last = edge(curve(ParamAxis::U, 1.0, 0.0, 1.0), [low[1], high[1]]);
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
        // The curved face's loop: along v = 0, up u = 1, back along v = 1 and down u = 0.
        let mut uses = Vec::new();
        let across = [1.0, 0.0];
        if let Some(seam) = seam {
            uses.push(EdgeUse::new(seam, fw, along([0.0, 0.0], across, 0.0, 1.0)));
        } else {
            let point = edge(EdgeShape::Collapsed, low);
            uses.push(EdgeUse::new(point, fw, along([0.0, 0.0], across, 0.0, 1.0)));
        }
        uses.push(EdgeUse::new(
            last,
            fw,
            along([1.0, 0.0], [0.0, 1.0], 0.0, 1.0),
        ));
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
            uses.push(EdgeUse::new(e, rv, along([0.0, 0.0], [0.0, 1.0], from, to)));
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
        let mut flat = vec![(-y, x, front), (-x, y, back)];
        if let (Some([a, b]), Some(rim)) = (closing, rim) {
            flat.push((z, x, vec![(a, fw), (rim, fw), (b, rv)]));
        }
        for (normal, x, ring) in flat {
            let plane = Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, normal, x).unwrap()));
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
