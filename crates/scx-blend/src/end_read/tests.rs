// Written for solidcorex. Apache-2.0.
//! The normals an edge comes in to at a pole, against planes and closed forms.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::{End, Leg, end, net_normal, normal};
use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Surface};
use std::sync::Arc;

type P = [f64; 3];

/// The sheet of the bilinear net `[[S(0, 0), S(0, 1)], [S(1, 0), S(1, 1)]]`.
fn sheet(points: [P; 4]) -> Brep {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, points.to_vec()).unwrap();
    let net = NurbsSurface::new(k(), k(), net, None).unwrap();
    let doc = Document::default();
    scx_make::nurbs_sheet(net, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The floor `z = 0` over `y <= 0` and a wall that rises from the x axis by `turn`, with a pole at
/// the origin whose other stored point is `off`; and the edge between them.
fn wedge(turn: f64, off: P) -> (Brep, EdgeId) {
    let floor = sheet([
        [0.0, -10.0, 0.0],
        [0.0, 0.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 0.0, 0.0],
    ]);
    let up = [0.0, 10.0 * fmath::cos(turn), 10.0 * fmath::sin(turn)];
    let wall = sheet([[0.0; 3], [10.0, 0.0, 0.0], off, up]);
    let doc = Document::default();
    let body = stitch(&[&floor, &wall], Want::Sheets, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    let e = body.edges().find(|e| e.uses().len() == 2).unwrap().id();
    (body, e)
}

/// The end of the edge at the origin.
fn at_the_pole(body: &Brep, e: EdgeId, within: f64) -> End {
    let edge = body.edge(e).unwrap();
    let [t0, t1] = crate::chain::curve_of(body, e).unwrap().1;
    let first = edge.start().point().to_vec().length() < 1e-9;
    let t = if first { t0 } else { t1 };
    let tol = Document::default().resolution().approx().mm();
    end(
        body,
        e,
        t,
        (tol, within),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A wall that stands off its floor by 2 degrees all along the edge does so at a pole too, stored
/// as one point or as two a rounding apart in any direction, those among them that give the pole
/// the floor's own normal; and one that lies on along the floor's plane is tangent there.
#[test]
fn a_rounding_at_a_pole_does_not_turn_its_faces() {
    let two = 2.0_f64.to_radians();
    let ulp = 10.0_f64.next_up() - 10.0;
    let offs = [
        [0.0; 3],
        [0.0, ulp, 0.0],
        [0.0, -ulp, 0.0],
        [0.0, 0.0, ulp],
        [ulp, 0.0, 0.0],
        [0.0, 1e-9, 0.0],
    ];
    for off in offs {
        let (body, e) = wedge(two, off);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (false, true), "{off:?}");
        // the sine itself, from either side
        let sine = fmath::sin(two);
        for (within, tangent) in [(sine - 1e-6, false), (sine + 1e-6, true)] {
            let got = at_the_pole(&body, e, within);
            assert_eq!((got.tangent, got.held), (tangent, true), "{off:?} {within}");
        }
        let (body, e) = wedge(0.0, off);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (true, true), "{off:?}");
    }
}

/// An edge that comes in to a cone's apex along a generator has the generator's normal there, on
/// a cone that opens up or down.
#[test]
fn an_edge_at_a_cones_apex_has_its_generators_normal() {
    for half in [0.3, -0.3] {
        let r = Length::from_mm(2.0);
        let cone = Surface::Cone(Cone::new(Frame::WORLD, r, half, Sense::Forward).unwrap());
        let pole = cone.pole_lines()[0].unwrap();
        for u in [0.0, 0.2, 0.7] {
            let on = cone.normal(Point2::new(u, 0.0), [Approach::Above; 2]);
            let want: Vec3 = on.unwrap().as_vec();
            let p: Point3 = pole.point;
            let up = pcurve(&[[u, pole.v], [u, pole.v + 1.0]], [0.0, 1.0]);
            let (n, error) =
                normal(&cone, &leg(&up, [0.0, 1.0], 1.0), (p, 5e-6, 5e-6), None).unwrap();
            assert!(
                (n - want).length() < 1e-14 + error,
                "{half} {u}: {n:?} {want:?}"
            );
            assert!(error < 1e-12, "{error}");
        }
    }
}

/// The degree and knots, one direction of a net or a curve.
fn knots(degree: usize, at: &[f64]) -> KnotVector {
    KnotVector::new(degree, at.to_vec()).unwrap()
}

/// `S = (v, v h, v^2 h + v max(h, 0))`, `h = u - 1/2`, on the unit square: the side `v = 0` is one
/// point, and there the net is creased along `u = 1/2`. The normal's limit at it is along z over
/// the lower `u` and along `(0, 1, -1)` over the upper.
fn creased() -> NurbsSurface<3> {
    let points = vec![
        [0.0; 3],
        [0.5, -0.25, 0.0],
        [1.0, -0.5, -0.5],
        [0.0; 3],
        [0.5, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0; 3],
        [0.5, 0.25, 0.25],
        [1.0, 0.5, 1.0],
    ];
    let u = knots(1, &[0.0, 0.0, 0.5, 1.0, 1.0]);
    let v = knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), None).unwrap()
}

/// How a net on the unit square is stored: either parameter reversed, the two exchanged.
#[derive(Debug, Clone, Copy)]
struct Stored {
    back: [bool; 2],
    swap: bool,
}

impl Stored {
    fn all() -> impl Iterator<Item = Self> {
        (0..8).map(|k| Self {
            back: [k & 1 != 0, k & 2 != 0],
            swap: k & 4 != 0,
        })
    }

    fn net(self, mut net: NurbsSurface<3>) -> NurbsSurface<3> {
        for (back, axis) in self.back.into_iter().zip([ParamAxis::U, ParamAxis::V]) {
            if back {
                net = net.reversed(axis);
            }
        }
        if self.swap { net.swapped() } else { net }
    }

    fn point(self, [u, v]: [f64; 2]) -> [f64; 2] {
        let u = if self.back[0] { -u } else { u };
        let v = if self.back[1] { -v } else { v };
        if self.swap { [v, u] } else { [u, v] }
    }

    /// Whether `S_u x S_v` is the other way.
    fn turned(self) -> bool {
        (self.back[0] != self.back[1]) != self.swap
    }

    /// The pcurve through the poles as stored, over `range`.
    fn pcurve(self, poles: &[[f64; 2]], range: [f64; 2]) -> Curve2 {
        let poles: Vec<_> = poles.iter().map(|&x| self.point(x)).collect();
        pcurve(&poles, range)
    }
}

/// The Bezier curve through the poles, over `range`.
fn pcurve(poles: &[[f64; 2]], [a, b]: [f64; 2]) -> Curve2 {
    let p = poles.len() - 1;
    let mut at = vec![a; p + 1];
    at.resize(2 * p + 2, b);
    Curve2::Nurbs(Arc::new(
        NurbsCurve::new(knots(p, &at), poles.to_vec(), None).unwrap(),
    ))
}

/// The leg of an edge that runs along the whole of `curve` from the start of its range `[from, to]`,
/// or from its end where `from > to`, its face to the side of `left`.
fn leg(curve: &Curve2, [from, to]: [f64; 2], left: f64) -> Leg<'_> {
    let (side, way) = if from < to {
        (Approach::Above, 1.0)
    } else {
        (Approach::Below, -1.0)
    };
    let d = curve.tangent_dir(from, side).unwrap();
    Leg {
        curve,
        from,
        to,
        at: curve.point(from),
        into: [way * d.x, way * d.y],
        left,
    }
}

/// The ranges a pcurve is stored over, the second one ulp long: its middle rounds to its end.
fn ranges() -> [[f64; 2]; 2] {
    let e = f64::EPSILON;
    [[0.0, 1.0], [1.0 + e, 1.0 + 2.0 * e]]
}

/// The limits of [`creased`]'s normal at its pole over the lower and the upper `u`.
fn creased_limits() -> [Vec3; 2] {
    [[0.0, 0.0, -1.0], [0.0, 1.0, -1.0]].map(|n| Vec3::from_array(n).normalized().unwrap().as_vec())
}

/// The normal [`creased`] is read to have at its pole by an edge whose pcurve is the Bezier curve
/// through `poles` from the pole, its face on the left of it or not: over both [`ranges`], the
/// curve run either way, however the net is stored. They are `want`, one for each range.
fn reads(poles: &[[f64; 2]], on_left: bool, want: [Option<Vec3>; 2]) {
    let p = poles.len() - 1;
    for ([a, b], want) in ranges().into_iter().zip(want) {
        let mut at = vec![a; p + 1];
        at.resize(2 * p + 2, b);
        reads_on(&knots(p, &at), poles, on_left, want);
    }
}

/// [`reads`] for one pcurve on the knots `at`, over its whole domain; run the other way on them.
fn reads_on(at: &KnotVector, poles: &[[f64; 2]], on_left: bool, want: Option<Vec3>) {
    reads_net(&creased(), at, poles, on_left, want);
}

/// [`reads_on`] on `net`, whose limits at its pole are [`creased`]'s.
fn reads_net(
    net: &NurbsSurface<3>,
    at: &KnotVector,
    poles: &[[f64; 2]],
    on_left: bool,
    want: Option<Vec3>,
) {
    let (a, b) = (at.domain().min(), at.domain().max());
    for stored in Stored::all() {
        let net = Surface::Nurbs(Arc::new(stored.net(net.clone())));
        let want = want.map(|n| if stored.turned() { -n } else { n });
        // what lies on the left stays there but where the parameters are turned over
        let left = if on_left == stored.turned() {
            -1.0
        } else {
            1.0
        };
        let forth: Vec<_> = poles.iter().map(|&x| stored.point(x)).collect();
        let back: Vec<_> = forth.iter().rev().copied().collect();
        for (poles, span) in [(forth, [a, b]), (back, [b, a])] {
            let curve = NurbsCurve::new(at.clone(), poles, None).unwrap();
            let curve = Curve2::Nurbs(Arc::new(curve));
            let leg = leg(&curve, span, left);
            let got = normal(&net, &leg, (Point3::new(0.0, 0.0, 0.0), 5e-6, 5e-6), None);
            let what = format!("{stored:?} {span:?} {curve:?}: {got:?}");
            match (got, want) {
                (Some((n, error)), Some(want)) => {
                    assert!((n - want).length() <= error + 1e-14, "{what}");
                    assert!(error < 1e-12, "{what}");
                }
                (got, want) => assert_eq!(got.is_some(), want.is_some(), "{what}"),
            }
        }
    }
}

/// The normal at a pole on a crease is the limit over the piece the edge comes in from, however
/// the net is stored, whichever side its face is on.
#[test]
fn a_pole_on_a_crease_has_the_normal_of_the_edges_own_side() {
    let [flat, steep] = creased_limits();
    let pole = [0.5, 0.0];
    for on_left in [true, false] {
        reads(&[pole, [0.25, 0.5]], on_left, [Some(flat); 2]);
        reads(&[pole, [0.75, 0.5]], on_left, [Some(steep); 2]);
        // it leaves to one side and goes over to the other: over one ulp it has no point between
        // its ends to tell that by
        reads(
            &[pole, [0.25, 0.25], [1.0, 1.0]],
            on_left,
            [Some(flat), None],
        );
        reads(
            &[pole, [0.75, 0.25], [0.0, 1.0]],
            on_left,
            [Some(steep), None],
        );
    }
}

/// `u - 1/2 = -3 t (1 - 2 t)^2 / 8`: the edge comes in from the lower piece and is back on the crease
/// at its middle exactly, or by a millionth less than that. Its face
/// says nothing of it. Over one ulp there is no point between its ends to tell that by.
#[test]
fn an_edge_back_on_the_crease_at_its_middle_has_its_own_side() {
    let [flat, steep] = creased_limits();
    for less in [0.0, 1.0 / 1_048_576.0] {
        let u = [0.5, 0.375, 0.75 - less, 0.125];
        let poles = |u: [f64; 4]| [[u[0], 0.0], [u[1], 0.25], [u[2], 0.75], [u[3], 1.0]];
        for on_left in [true, false] {
            reads(&poles(u), on_left, [Some(flat), None]);
            reads(&poles(u.map(|u| 1.0 - u)), on_left, [Some(steep), None]);
        }
    }
}

/// [`creased`] with its crease at `u = c` in place of 1/2, its points as they are.
fn creased_at(c: f64) -> NurbsSurface<3> {
    let net = creased();
    let u = knots(1, &[0.0, 0.0, c, 1.0, 1.0]);
    NurbsSurface::new(
        u,
        net.knot_vector(ParamAxis::V).clone(),
        net.points().clone(),
        None,
    )
    .unwrap()
}

/// The crease at `u = 2^-36`, and an edge that first goes to the lower side of it by `2^-49`: a rounding of
/// the domain, but 3e-5 mm on the net, six tolerances. It then crosses to `u = 3/4`. It comes in
/// from the lower piece, and with the first step the other way from the upper one.
#[test]
fn an_edge_that_dips_by_a_rounding_of_the_domain_has_the_side_it_dips_to() {
    let [flat, steep] = creased_limits();
    let ulps = |k: i32| (0..k).fold(1.0, |x, _| 0.5 * x);
    let (c, dip) = (ulps(36), ulps(49));
    let net = creased_at(c);
    let at = knots(1, &[0.0, 0.0, 0.5, 1.0, 1.0]);
    for on_left in [true, false] {
        for (step, want) in [(-dip, flat), (dip, steep)] {
            let poles = [[c, 0.0], [c + step, 0.5], [0.75, 1.0]];
            reads_net(&net, &at, &poles, on_left, Some(want));
        }
        // and one that stays below
        let below = [[c, 0.0], [c - dip, 0.5], [0.0, 1.0]];
        reads_net(&net, &at, &below, on_left, Some(flat));
    }
}

/// An edge that runs along the crease, exactly or to the tolerance all the way, has the normal of
/// the piece its face lies on. One that does neither, here off by less than the
/// tolerance on the one side before it crosses to the other, has none.
#[test]
fn an_edge_along_a_crease_has_the_normal_of_its_faces_side() {
    let [flat, steep] = creased_limits();
    // up the crease the lower u is on the left
    for (on_left, want) in [(true, flat), (false, steep)] {
        reads(&[[0.5, 0.0], [0.5, 1.0]], on_left, [Some(want); 2]);
        for off in [1e-7, -1e-7] {
            let wave = [[0.5, 0.0], [0.5 + off, 0.3], [0.5 - off, 0.6], [0.5, 1.0]];
            reads(&wave, on_left, [Some(want); 2]);
        }
        // along it for a piece of its own, then off to either side
        for u in [0.25, 0.75] {
            let at = knots(1, &[0.0, 0.0, 0.5, 1.0, 1.0]);
            reads_on(
                &at,
                &[[0.5, 0.0], [0.5, 0.5], [u, 1.0]],
                on_left,
                Some(want),
            );
        }
        let crosses = [[0.5, 0.0], [0.5 - 1e-7, 0.3], [0.5, 0.6], [0.75, 1.0]];
        reads(&crosses, on_left, [None; 2]);
    }
}

/// `S = (v, v h^2, v^2 h)`: at the pole on `h = 0` the normal's first term is of the second order
/// and turns with the line the edge comes in on, so it is not read off a line straight in.
#[test]
fn a_poles_normal_that_turns_with_the_line_in_is_not_read() {
    // h = -1/2 .. 1/2 and h^2 in Bernstein form
    let (h, hh) = ([-0.5, 0.0, 0.5], [0.25, -0.25, 0.25]);
    let points = (0..3)
        .flat_map(|i| [[0.0; 3], [0.5, 0.5 * hh[i], 0.0], [1.0, hh[i], h[i]]])
        .collect();
    let bezier = || knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let net = Net::new(3, 3, points).unwrap();
    let net = NurbsSurface::new(bezier(), bezier(), net, None).unwrap();
    for stored in Stored::all() {
        let net = Surface::Nurbs(Arc::new(stored.net(net.clone())));
        let read =
            |leg: &Leg<'_>| normal(&net, leg, (Point3::new(0.0, 0.0, 0.0), 5e-6, 5e-6), None);
        let line = |far| stored.pcurve(&[[0.5, 0.0], far], [0.0, 1.0]);
        let (aslant, straight) = (line([0.25, 0.5]), line([0.5, 0.5]));
        assert!(read(&leg(&aslant, [0.0, 1.0], 1.0)).is_none(), "{stored:?}");
        assert!(
            read(&leg(&straight, [0.0, 1.0], 1.0)).is_some(),
            "{stored:?}"
        );
    }
}

/// A Bezier curve through the control points.
fn bezier<const D: usize>(points: &[[f64; D]]) -> NurbsCurve<D> {
    let p = points.len() - 1;
    let mut at = vec![0.0; p + 1];
    at.resize(2 * p + 2, 1.0);
    NurbsCurve::new(knots(p, &at), points.to_vec(), None).unwrap()
}

/// A sheet of [`joined`]: its net, the shared edge's pcurve, its other edges from that edge's end
/// round to the origin (each a curve, none at a pole's side, its pcurve and its ends, run from the
/// origin's side), and whether its loop runs the other way.
type Side = (
    NurbsSurface<3>,
    Curve2,
    Vec<(Option<Curve>, Curve2, [P; 2])>,
    bool,
);

/// The body of two sheets that share an edge from the origin to `to`: the edge's curve and
/// its range, and the sheets, every other edge over `[0, 1]`.
fn joined((curve, over): (Curve, Extent1d), to: P, sides: Vec<Side>) -> (Brep, EdgeId) {
    let doc = Document::default();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut placed: Vec<(P, _)> = Vec::new();
    let mut vertex = |d: &mut Draft, p: P| {
        if let Some(&(_, id)) = placed.iter().find(|(q, _)| *q == p) {
            return id;
        }
        let at = Point3::new(p[0], p[1], p[2]);
        let id = d.add_vertex(VertexRecord::new(at)).unwrap();
        placed.push((p, id));
        id
    };
    let mut edge = |d: &mut Draft, curve: Option<Curve>, interval: Extent1d, ends: [P; 2]| {
        let ends = ends.map(|p| vertex(d, p));
        let shape = curve.map_or(EdgeShape::Collapsed, |curve| EdgeShape::Curve {
            curve,
            interval,
        });
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let e = edge(&mut d, Some(curve), over, [[0.0; 3], to]);
    for (net, pcurve, others, turned) in sides {
        let used =
            |e, sense, curve, interval| EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval });
        let mut uses = vec![used(e, Sense::Forward, pcurve, over)];
        for (curve, pcurve, ends) in others {
            let e = edge(&mut d, curve, unit, ends);
            uses.push(used(e, Sense::Reversed, pcurve, unit));
        }
        if turned {
            uses.reverse();
            for u in &mut uses {
                u.sense = u.sense.reversed();
            }
        }
        let net = Surface::Nurbs(Arc::new(net));
        d.add_face(FaceRecord::new(
            net,
            [shell; 2],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    let (body, _) = d.finish(&doc).map_err(|e| e.cause).unwrap();
    (body, e)
}

/// The net of [`creased`] trimmed along `u = (1 - v) / 2`, on its lower piece, and the sheet
/// `z = -x^3 / 2` it runs on into: the two share the edge `(v, -v^2 / 2, -v^3 / 2)` and are tangent
/// at the pole, however the net is stored. Its upper piece stands 45 degrees off there.
#[test]
fn an_edge_into_a_creased_pole_is_tangent_by_its_own_piece() {
    let curve = |points: &[P]| Curve::Nurbs(Arc::new(bezier(points)));
    let plane = |points: &[[f64; 2]]| Curve2::Nurbs(Arc::new(bezier(points)));
    let third = 1.0 / 3.0;
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let to = [1.0, -0.5, -0.5];
    let corner = [1.0, 1.0, -0.5];
    for stored in Stored::all() {
        let on = |a, b| plane(&[stored.point(a), stored.point(b)]);
        let side = (
            Some(curve(&[[0.0; 3], [0.5, -0.25, 0.0], to])),
            on([0.0, 0.0], [0.0, 1.0]),
            [[0.0; 3], to],
        );
        let pole = (None, on([0.5, 0.0], [0.0, 0.0]), [[0.0; 3]; 2]);
        let net = (
            stored.net(creased()),
            on([0.5, 0.0], [0.0, 1.0]),
            vec![side, pole],
            stored.turned(),
        );
        let x = [0.0, third, 2.0 * third, 1.0];
        let points = (0..4)
            .flat_map(|i| {
                let z = if i == 3 { -0.5 } else { 0.0 };
                [[x[i], -1.0, z], [x[i], 1.0, z]]
            })
            .collect();
        let ku = knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        let kv = knots(1, &[-1.0, -1.0, 1.0, 1.0]);
        let next = NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap();
        let next = (
            next,
            plane(&[[0.0, 0.0], [0.5, 0.0], [1.0, -0.5]]),
            vec![
                (
                    Some(curve(&[corner, to])),
                    plane(&[[1.0, 1.0], [1.0, -0.5]]),
                    [corner, to],
                ),
                (
                    Some(curve(&[
                        [0.0; 3],
                        [third, third, 0.0],
                        [2.0 * third, 2.0 * third, 0.0],
                        corner,
                    ])),
                    plane(&[[0.0, 0.0], [1.0, 1.0]]),
                    [[0.0; 3], corner],
                ),
            ],
            false,
        );
        let shared = curve(&[
            [0.0; 3],
            [third, 0.0, 0.0],
            [2.0 * third, -third / 2.0, 0.0],
            to,
        ]);
        let (body, e) = joined((shared, unit), to, vec![net, next]);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (true, true), "{stored:?}");
    }
}

/// An edge ends at a knot its stored curve turns at: the edge's direction there is the one it
/// comes in with, not the one the curve goes on with.
#[test]
fn an_edges_direction_at_its_end_is_from_inside_it() {
    let two = 2.0_f64.to_radians();
    let (body, e) = wedge(two, [0.0; 3]);
    let mut d = body.edit();
    let old = body.edge(e).unwrap();
    let forward = old.start().point().to_vec().length() < 1e-9;
    let EdgeShape::Curve { interval, .. } = old.shape() else {
        panic!("not a curve");
    };
    let (a, b) = (interval.min(), interval.max());
    let w = b - a;
    let mut points = vec![
        [0.0, 0.0, -5.0],
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 5.0],
    ];
    if !forward {
        points.reverse();
    }
    let turned =
        NurbsCurve::new(knots(1, &[a - w, a - w, a, b, b + w, b + w]), points, None).unwrap();
    d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(turned)),
        interval: *interval,
    };
    let (body, _) = d.finish(&Document::default()).map_err(|e| e.cause).unwrap();
    let [t0, t1] = crate::chain::curve_of(&body, e).unwrap().1;
    let tol = Document::default().resolution().approx().mm();
    for t in [t0, t1] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = end(&body, e, t, (tol, 5e-6), &mut budget, &stop).unwrap();
        assert_eq!((got.tangent, got.held), (false, true), "{t}");
    }
}

/// The same at the ends of an edge one ulp long, whose middle rounds to its upper end, with its
/// pcurves turning there too.
#[test]
fn an_edge_one_ulp_long_is_read_from_inside_at_both_ends() {
    let two = 2.0_f64.to_radians();
    let e = f64::EPSILON;
    let at = [
        1.0,
        1.0,
        1.0 + e,
        1.0 + 2.0 * e,
        1.0 + 3.0 * e,
        1.0 + 3.0 * e,
    ];
    let over = Extent1d::new(at[2], at[3]).unwrap();
    let plane = |points: [[f64; 2]; 4]| {
        let c = NurbsCurve::new(knots(1, &at), points.to_vec(), None).unwrap();
        Curve2::Nurbs(Arc::new(c))
    };
    let on = |a, b| Curve2::Nurbs(Arc::new(bezier(&[a, b])));
    let side = |a: P, b: P| Some(Curve::Nurbs(Arc::new(bezier(&[a, b]))));
    let net = |points: [P; 4]| {
        let k = || knots(1, &[0.0, 0.0, 1.0, 1.0]);
        NurbsSurface::new(k(), k(), Net::new(2, 2, points.to_vec()).unwrap(), None).unwrap()
    };
    let (o, to) = ([0.0; 3], [10.0, 0.0, 0.0]);
    let (p, q) = ([0.0, -10.0, 0.0], [10.0, -10.0, 0.0]);
    let up = [0.0, 10.0 * fmath::cos(two), 10.0 * fmath::sin(two)];
    let floor = (
        net([p, o, q, to]),
        plane([[0.0, 0.5], [0.0, 1.0], [1.0, 1.0], [1.0, 0.5]]),
        vec![
            (side(q, to), on([1.0, 0.0], [1.0, 1.0]), [q, to]),
            (side(p, q), on([0.0, 0.0], [1.0, 0.0]), [p, q]),
            (side(o, p), on([0.0, 1.0], [0.0, 0.0]), [o, p]),
        ],
        true,
    );
    let wall = (
        net([o, to, o, up]),
        plane([[0.5, 0.0], [0.0, 0.0], [0.0, 1.0], [0.5, 1.0]]),
        vec![
            (side(up, to), on([1.0, 1.0], [0.0, 1.0]), [up, to]),
            (side(o, up), on([1.0, 0.0], [1.0, 1.0]), [o, up]),
            (None, on([0.0, 0.0], [1.0, 0.0]), [o; 2]),
        ],
        true,
    );
    let turned = [[0.0, 0.0, -5.0], o, to, [10.0, 0.0, 5.0]];
    let turned = NurbsCurve::new(knots(1, &at), turned.to_vec(), None).unwrap();
    let shared = (Curve::Nurbs(Arc::new(turned)), over);
    let (body, edge) = joined(shared, to, vec![floor, wall]);
    let tol = Document::default().resolution().approx().mm();
    for t in [over.min(), over.max()] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = end(&body, edge, t, (tol, 5e-6), &mut budget, &stop).unwrap();
        assert_eq!((got.tangent, got.held), (false, true), "{t}");
    }
}

/// The normal of `net` for an edge that runs from `from` to `to` in its parameters, its point's foot
/// found at `foot`.
fn at_foot(
    net: &NurbsSurface<3>,
    [from, to]: [[f64; 2]; 2],
    foot: [f64; 2],
) -> Option<(Vec3, f64)> {
    let curve = pcurve(&[from, to], [0.0, 1.0]);
    let foot = Some(Point2::new(foot[0], foot[1]));
    net_normal(net, &leg(&curve, [0.0, 1.0], 1.0), (1e-5, 1e-5), foot)
}

/// The walls over a polygon in the plane, one unit high along z.
fn walls_over(at: &[f64], polygon: &[[f64; 2]]) -> NurbsSurface<3> {
    let points = polygon
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
    let net = Net::new(polygon.len(), 2, points.collect()).unwrap();
    NurbsSurface::new(knots(1, at), knots(1, &[0.0, 0.0, 1.0, 1.0]), net, None).unwrap()
}

/// An edge that starts on the seam of a round wall held as a net, and leaves it on the net's last
/// side or on its first, has the wall's normal there, whichever of the net's two ends the foot of its
/// point is found on (row PF8248: the two were taken for one end read a whole turn off). A pcurve
/// that starts further from the seam than the tolerance, or a foot at another height, is not read.
#[test]
fn an_edge_that_starts_on_a_closed_nets_seam_has_the_normal_of_its_own_side() {
    use scx_num::extent2d::Extent2d;
    let whole = 10.0 * core::f64::consts::TAU;
    let wall =
        scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let net = wall
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, whole, 60.0).unwrap())
        .unwrap();
    for (start, into) in [(whole, -1.0), (0.0, 1.0)] {
        let end = [start + 20.0 * into, 45.0];
        for off in [0.0, 1e-7] {
            let from = [start + off * into, 40.0];
            for foot in [0.0, whole] {
                let (n, error) = at_foot(&net, [from, end], [foot, 40.0])
                    .unwrap_or_else(|| panic!("from {from:?}, foot {foot}: not read"));
                assert!(
                    (n - Vec3::X).length() <= 1e-12 && error <= 1e-10,
                    "from {from:?}, foot {foot}: {n:?}, {error:e}"
                );
            }
        }
        let other = whole - start;
        let far = [start + 1e-3 * into, 40.0];
        assert!(
            at_foot(&net, [far, end], [other, 40.0]).is_none(),
            "{far:?}"
        );
        let from = [start, 40.0];
        assert!(
            at_foot(&net, [from, end], [other, 41.0]).is_none(),
            "{from:?}"
        );
    }
}

/// Two places of an open net that are within the tolerance in space and lie to either side of a crease
/// are not a seam's two ends, however far apart their parameters: no normal is read. Nor is one
/// at a seam with a crease as near it as the pcurve starts.
#[test]
fn a_crease_between_a_foot_and_its_station_leaves_the_normal_unread() {
    let open = walls_over(
        &[0.0, 0.0, 0.1, 0.9, 1.0, 1.0],
        &[[0.0, 0.0], [1.0, 0.0], [1.000_003, 0.0], [1.000_003, 1.0]],
    );
    let along = |u: f64| [[u, 0.5], [u, 0.75]];
    assert!(at_foot(&open, along(0.900_000_1), [0.2, 0.5]).is_none());

    let shut = walls_over(
        &[0.0, 0.0, 0.3, 0.6, 0.999_999, 1.0, 1.0],
        &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1e-6], [0.0, 0.0]],
    );
    let from = |u: f64| [[u, 0.5], [0.8, 0.75]];
    assert!(at_foot(&shut, from(0.999_998_9), [0.0, 0.5]).is_none());
}
