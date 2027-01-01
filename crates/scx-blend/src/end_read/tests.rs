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

/// The body of two sheets that share an edge from `from` to `to`: the edge's curve and
/// its range, and the sheets, every other edge over `[0, 1]`.
fn joined(
    (curve, over): (Curve, Extent1d),
    [from, to]: [P; 2],
    sides: Vec<Side>,
) -> (Brep, EdgeId) {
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
    let e = edge(&mut d, Some(curve), over, [from, to]);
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
        let (body, e) = joined((shared, unit), [[0.0; 3], to], vec![net, next]);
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
    let (body, edge) = joined(shared, [[0.0; 3], to], vec![floor, wall]);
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

/// The net of degree 1 in `u` over `[0, long]` and 2 in `v` over `[0, 1]` whose side `u = 0` is the line
/// along y from `off` to `off + 1`, and whose side `u = long` has the control points `far`.
fn fan(long: f64, far: [P; 3], off: f64) -> NurbsSurface<3> {
    let near = [0.0, 0.5, 1.0].map(|y| [0.0, off + y, 0.0]);
    let net = Net::new(2, 3, [near, far].concat()).unwrap();
    let ku = knots(1, &[0.0, 0.0, long, long]);
    NurbsSurface::new(ku, knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]), net, None).unwrap()
}

/// Whether [`fan`]'s sheet and the flat one that ends on its side `u = 0`, coming in along `way`, run on
/// into each other at the origin, as a blend asks where a face closes to a point.
fn runs_on(stored: Stored, long: f64, far: [P; 3], way: P) -> bool {
    runs_on_at(0.0, stored, long, far, way)
}

/// [`runs_on`] with everything moved by `off` along y, the edge's own direction.
fn runs_on_at(off: f64, stored: Stored, long: f64, far: [P; 3], way: P) -> bool {
    let moved = |[x, y, z]: P| [x, off + y, z];
    let far = far.map(moved);
    let origin = moved([0.0; 3]);
    let curve = |points: &[P]| Curve::Nurbs(Arc::new(bezier(points)));
    let plane = |points: &[[f64; 2]]| Curve2::Nurbs(Arc::new(bezier(points)));
    let on = |a, b| plane(&[stored.point(a), stored.point(b)]);
    let (to, end) = (moved([0.0, 1.0, 0.0]), far[2]);
    let net = (
        stored.net(fan(long, far, off)),
        on([0.0, 0.0], [0.0, 1.0]),
        vec![
            (
                Some(curve(&[end, to])),
                on([long, 1.0], [0.0, 1.0]),
                [end, to],
            ),
            (
                Some(curve(&far)),
                on([long, 0.0], [long, 1.0]),
                [origin, end],
            ),
            (None, on([0.0, 0.0], [long, 0.0]), [origin; 2]),
        ],
        !stored.turned(),
    );
    let [a, b] = [0.0, 1.0].map(|y| moved([-way[0], y, -way[2]]));
    let points = vec![a, b, origin, to];
    let next = NurbsSurface::new(
        knots(1, &[-1.0, -1.0, 0.0, 0.0]),
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(2, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let next = (
        next,
        plane(&[[0.0, 0.0], [0.0, 1.0]]),
        vec![
            (
                Some(curve(&[b, to])),
                plane(&[[-1.0, 1.0], [0.0, 1.0]]),
                [b, to],
            ),
            (
                Some(curve(&[a, b])),
                plane(&[[-1.0, 0.0], [-1.0, 1.0]]),
                [a, b],
            ),
            (
                Some(curve(&[origin, a])),
                plane(&[[0.0, 0.0], [-1.0, 0.0]]),
                [origin, a],
            ),
        ],
        false,
    );
    let shared = curve(&[origin, to]);
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let (body, e) = joined((shared, unit), [origin, to], vec![net, next]);
    let v = body.edge(e).unwrap().start().id();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let closing = crate::plan::closing_at(&body, v, budget, stop).unwrap();
    assert_eq!(closing.len(), 1);
    let got = crate::plan::smooth_at(&body, e, v, &closing, budget, stop).unwrap();
    assert!(got.retried.is_none());
    got.value
}

/// Where a face closes to a point, its normal is by the first term of its partials that is not nothing,
/// however long its parameters run: a flat face at a right angle to it doesn't run on into it, and the one
/// that lies on along it does. By hand: the side is `(u v / long, v, 10 u v^2 / long)`, whose normal along
/// `u = 0` goes as `(-10 v, 0, 1)`, so to +z.
#[test]
fn the_first_term_of_a_closing_face_counts_at_any_length_of_its_parameters() {
    let far = [[0.0; 3], [0.5, 0.5, 0.0], [1.0, 1.0, 10.0]];
    for long in [1.0, 1e8, 1e9, 1e10, 1e11] {
        for stored in Stored::all() {
            let on = |way| runs_on(stored, long, far, way);
            assert!(on([1.0, 0.0, 0.0]), "{long:e} {stored:?}");
            assert!(!on([0.0, 0.0, 1.0]), "{long:e} {stored:?}");
        }
    }
}

/// The same with a first term that is nothing, `(u v^2 / long, v, 10 u v^2 / long)`: the next one counts, and
/// the normal is that of the plane `z = 10 x`. So it is where the first is the rounding of a stored number.
/// One that leads over more than the tolerance counts, and one that leads over less, but more than
/// rounding, leaves the end unread: it is smooth to no face.
#[test]
fn the_next_term_of_a_closing_face_counts_where_the_first_is_nothing() {
    let row = |c: f64| [[0.0; 3], [c, 0.5, 0.0], [1.0, 1.0, 10.0]];
    let (along_x, aslant, up) = ([1.0, 0.0, 0.0], [0.1, 0.0, 1.0], [0.0, 0.0, 1.0]);
    for long in [1.0, 1e8, 1e9, 1e10, 1e11] {
        for stored in Stored::all() {
            for (c, want) in [
                (0.0, [false, true]),
                (1e-16, [false, true]),
                (-1e-16, [false, true]),
                (1e-9, [false, false]),
                (1e-7, [false, false]),
                (1e-3, [true, false]),
            ] {
                let what = format!("{long:e} {stored:?} {c:e}");
                let got = [along_x, aslant].map(|way| runs_on(stored, long, row(c), way));
                assert_eq!(got, want, "{what}");
                // 6 degrees off the plane z = 10 x, so within the tangency of it alone
                let on_up = runs_on(stored, long, row(c), up);
                assert_eq!(on_up, want[1], "{what}");
            }
        }
    }
}

/// A side one point to the tolerance but `1e-6` long as stored: where that turns the normal at its end by a
/// right angle, the end is not taken as smooth to either face; where it doesn't, it is read.
#[test]
fn a_closing_side_with_a_length_of_its_own_is_read_both_ways() {
    let far = |first: P| [first, [0.5, 0.5, 0.0], [1.0, 1.0, 10.0]];
    for stored in Stored::all() {
        let on = |first, way| runs_on(stored, 1.0, far(first), way);
        let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        assert!(on([1e-6, 0.0, 0.0], x), "{stored:?}");
        assert!(!on([1e-6, 0.0, 0.0], z), "{stored:?}");
        assert!(!on([0.0, 0.0, 1e-6], x), "{stored:?}");
        assert!(!on([0.0, 0.0, 1e-6], z), "{stored:?}");
    }
}

/// A net stored a thousand from the origin can't say whether a first term of one unit in the last place
/// is there. It is passed over where it could lead over no more than that rounding; where the next term is
/// so small that it could lead further, nothing is read.
#[test]
fn a_first_term_that_rounding_hides_is_passed_over_only_beside_a_strong_next_one() {
    let ulp = 1000.0_f64.next_up() - 1000.0;
    let at = |[x, y, z]: P| [1000.0 + x, y, 1000.0 + z];
    for (size, read) in [(1.0, true), (1e-8, false)] {
        let near = [[0.0; 3], [0.0, 0.5, 0.0], [0.0, 1.0, 0.0]];
        let far = [[0.0; 3], [ulp, 0.5, 0.0], [size, 1.0, 10.0 * size]];
        let points = [near, far].concat().into_iter().map(at).collect();
        let net = NurbsSurface::new(
            knots(1, &[0.0, 0.0, 1.0, 1.0]),
            knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            Net::new(2, 3, points).unwrap(),
            None,
        )
        .unwrap();
        let sides = [Approach::Above; 2];
        let next = net.pole_normal_from([0.0; 2], sides, [0.0, 1.0], 0.0, 2);
        let next = next.unwrap();
        assert_eq!(next.order, 2, "{size}");
        assert!(next.error < 0.01, "{size}: {}", next.error);
        let rounding = super::STORED * 1010.0;
        assert!(next.passed > 0.0, "{size}");
        assert_eq!(next.passed <= rounding, read, "{size}: {}", next.passed);
        let up = pcurve(&[[0.0, 0.0], [0.0, 1.0]], [0.0, 1.0]);
        let up = leg(&up, [0.0, 1.0], -1.0);
        let got = super::net_toward(&net, &up, (5e-6, 0.1), rounding);
        assert_eq!(got.is_some(), read, "{size}: {got:?}");
        if let Some((n, _)) = got {
            let want = Vec3::new(-10.0, 0.0, 1.0) / 101.0_f64.sqrt();
            assert!((n - want).length() < 1e-9, "{n:?}");
        }
    }
}

/// A closing net's control points are paid for before they are read: each grant under the cost is a spent
/// one, a stop is a stop, and a net of four times the points costs four times as much for them.
#[test]
fn a_closing_nets_points_are_paid_for() {
    let mut spent = Vec::new();
    for n in [1000_i32, 4000] {
        let row = |x: f64| (0..n).map(move |k| [x * f64::from(k), f64::from(k), 0.0]);
        let points: Vec<P> = row(0.0).chain(row(1.0)).collect();
        let at: Vec<f64> = [
            vec![0.0],
            (0..n).map(f64::from).collect(),
            vec![f64::from(n - 1)],
        ]
        .concat();
        let sheet = scx_make::nurbs_sheet(
            NurbsSurface::new(
                knots(1, &[0.0, 0.0, 1.0, 1.0]),
                knots(1, &at),
                Net::new(2, n as usize, points).unwrap(),
                None,
            )
            .unwrap(),
            None,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let edge = sheet
            .edges()
            .find(|e| {
                let far = [e.start(), e.end()].map(|v| v.point().x.abs());
                e.start().id() != e.end().id() && far == [0.0; 2]
            })
            .unwrap();
        let u = edge.uses().next().unwrap();
        let [t, _] = crate::chain::curve_of(&sheet, edge.id()).unwrap().1;
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = super::toward(u, t, Point3::ORIGIN, (5e-6, 0.1), &mut budget, stop);
            (got, budget.used())
        };
        let (got, used) = ask(u64::MAX, &Stop::new());
        assert!(got.is_ok());
        assert!(ask(used, &Stop::new()).0.is_ok());
        for limit in [0, 1, used / 2, used - 1] {
            let got = ask(limit, &Stop::new()).0;
            assert!(
                matches!(got, Err(crate::TraceError::Exhausted(_))),
                "{limit}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = ask(u64::MAX, &stop).0;
        assert!(matches!(got, Err(crate::TraceError::Stopped)), "{got:?}");
        spent.push(used);
    }
    assert_eq!(spent[1], 4 * spent[0]);
}

/// The side `(2 c u v, v, 10 u v^2)`, whose normal at the point goes to +z, moved along its edge, which
/// changes nothing across it: the plane at a right angle is never the smooth one. The first term leads over
/// `c / 5`, more than the tolerance; where a unit in the last place of the edge's own coordinate, times what
/// is allowed for rounding, is longer than that, nothing is read. With `c = 0` it is flat, on the plane
/// `x = 0`, wherever it stands.
#[test]
fn a_move_along_the_edge_does_not_change_which_plane_a_closing_face_runs_on_into() {
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    for off in [0.0, 1e6, 1e7, 1e8, 2e8, 1e9, -2e8] {
        for stored in Stored::all() {
            for (c, last) in [
                (1.0 / 8192.0, 1e8),
                (1.0 / 16384.0, 1e7),
                (0.0, f64::INFINITY),
            ] {
                let far = [[0.0; 3], [c, 0.5, 0.0], [2.0 * c, 1.0, 10.0]];
                let got = [x, z].map(|way| runs_on_at(off, stored, 1.0, far, way));
                let want = [c > 0.0 && f64::abs(off) <= last, c == 0.0];
                assert_eq!(got, want, "{off:e} {stored:?} {c:e}");
            }
        }
    }
}

/// A side whose parameter runs so long that the squares of its partials are nothing is read as any other:
/// its first term leads over 0.05, and is not taken for nothing.
#[test]
fn a_closing_face_is_read_where_its_partials_square_to_nothing() {
    let far = [[0.0; 3], [0.25, 0.5, 0.0], [0.5, 1.0, 10.0]];
    for long in [1.0, 1e100, 1e161, 1e162, 1e163] {
        for stored in Stored::all() {
            let on = |way| runs_on(stored, long, far, way);
            assert!(on([1.0, 0.0, 0.0]), "{long:e} {stored:?}");
            assert!(!on([0.0, 0.0, 1.0]), "{long:e} {stored:?}");
        }
    }
    for long in [1.0, 1e161, 1e163, 1e200] {
        let net = fan(long, far, 0.0);
        let read = |k| {
            let sides = [Approach::Above; 2];
            net.pole_normal_from([0.0; 2], sides, [0.0, 1.0], 0.0, k)
                .unwrap()
        };
        let (first, next) = (read(0), read(2));
        assert_eq!((first.order, first.passed), (1, 0.0), "{long:e}");
        assert_eq!(next.order, 2, "{long:e}");
        assert!((next.passed - 0.05).abs() < 1e-12, "{long:e}: {next:?}");
        let gap = |n: P, want: Vec3| (Vec3::from_array(n) - want).length();
        let along_z = Vec3::new(0.0, 0.0, 1.0);
        assert!(gap(first.normal, along_z) <= first.error, "{first:?}");
        let next_way = Vec3::new(-1.0, 0.0, 0.0);
        assert!(gap(next.normal, next_way) <= next.error, "{next:?}");
        assert!(first.error < 1e-12 && next.error < 1e-12, "{long:e}");
    }
}
