// Written for solidcorex. Apache-2.0.
//! A face whose trims lie off its edges (module doc, "A face ends at its trims"): what a corner
//! ball states against the distance of the two faces' common line, known in closed form.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use super::*;
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord, VertexRecord,
};
use scx_curve::{Line, Line2};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_surface::{Cylinder, Plane};

/// The pair's allowance, in mm.
const REACH: f64 = 0.01;
/// The upright face's side.
const SIDE: f64 = 0.1;

fn record(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

/// Where a pair stands and what its two faces are written as, both through the x axis there.
#[derive(Clone, Copy, Debug)]
struct Stand {
    form: Form,
    /// Turned a third of a turn about `(1, 1, 1)` and moved three metres out.
    far: bool,
}

#[derive(Clone, Copy, Debug)]
enum Form {
    Plane,
    Net,
    /// Cylinders of radius [`BEND`] with their axes along x.
    Curved,
}

const PLAIN: Stand = Stand {
    form: Form::Plane,
    far: false,
};
/// The curved faces' radius, in mm.
const BEND: f64 = 100.0;

impl Stand {
    fn all() -> impl Iterator<Item = Self> {
        let forms = [Form::Plane, Form::Net, Form::Curved];
        forms
            .into_iter()
            .flat_map(|form| [false, true].map(|far| Self { form, far }))
    }

    fn dir(self, [x, y, z]: [f64; 3]) -> Vec3 {
        if self.far {
            Vec3::new(z, x, y)
        } else {
            Vec3::new(x, y, z)
        }
    }

    fn at(self, p: [f64; 3]) -> Point3 {
        let o = if self.far {
            Point3::new(2000.0, -1000.0, 2000.0)
        } else {
            Point3::ORIGIN
        };
        o + self.dir(p)
    }

    /// The face through the x axis with normal `n` there.
    fn face(self, n: [f64; 3]) -> Surface {
        let normal = self.dir(n);
        let along = self.dir([1.0, 0.0, 0.0]);
        let origin = self.at([0.0; 3]);
        let plane = Plane::new(Frame::new(origin, normal, along).unwrap());
        match self.form {
            Form::Plane => Surface::Plane(plane),
            Form::Net => {
                let over = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
                Surface::Nurbs(Arc::new(plane.to_nurbs(&over).unwrap()))
            }
            // The x axis one radian round from the cylinder's own seam.
            Form::Curved => {
                let axis = origin + normal * -BEND;
                let from = normal * fmath::cos(1.0) - along.cross(normal) * fmath::sin(1.0);
                let frame = Frame::new(axis, along, from).unwrap();
                let radius = Length::from_mm(BEND);
                Surface::Cylinder(Cylinder::new(frame, radius, Sense::Forward).unwrap())
            }
        }
    }
}

/// The parameters on `surface` ([`Stand::face`]) of its point `(x, c)`, `c` along `n x X`.
fn uv(surface: &Surface, x: f64, c: f64) -> Point2 {
    match surface {
        Surface::Cylinder(s) => s.from_step(Point2::new(1.0 - fmath::asin(c / BEND), x)),
        _ => Point2::new(x, c),
    }
}

/// Two faces sharing only the vertex at the origin, as `stand` has them: a triangle on `z = 0`
/// about the x axis, and a polygon on `y = 0` whose corners stand `off` from that face, each
/// `[x, off, z]`. Every edge is straight, its trim straight between its ends' feet, both
/// recorded within `mm`.
fn upright(stand: Stand, corners: &[[f64; 3]], mm: f64) -> (Brep, VertexId) {
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let origin = stand.at([0.0; 3]);
    let tip = d.add_vertex(VertexRecord::new(origin)).unwrap();
    let far = 2.0 * SIDE;
    let flat = [[far, 0.0, -far], [far, 0.0, far]];
    let up = stand.dir([0.0, 1.0, 0.0]);
    for (n, ring) in [([0.0, 0.0, 1.0], &flat[..]), ([0.0, -1.0, 0.0], corners)] {
        let surface = stand.face(n);
        let mut at = vec![(tip, origin, uv(&surface, 0.0, 0.0))];
        for &[x, off, c] in ring {
            let foot = uv(&surface, x, c);
            let p = surface.point(foot) + up * off;
            at.push((d.add_vertex(VertexRecord::new(p)).unwrap(), p, foot));
        }
        let mut uses = Vec::new();
        for (i, &(a, p, pf)) in at.iter().enumerate() {
            let (b, q, qf) = at[(i + 1) % at.len()];
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            let curve = Curve::Line(Line::new(p, q - p).unwrap());
            let mut edge = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [a, b]);
            edge.accuracy = Some(record(mm));
            let curve = Curve2::Line(Line2::new(pf, qf - pf).unwrap());
            let mut x = EdgeUse::new(
                d.add_edge(edge).unwrap(),
                Sense::Forward,
                UseGeom::Pcurve { curve, interval },
            );
            x.bound = Some(record(mm));
            uses.push(x);
        }
        let loops = vec![LoopRecord::new(uses)];
        d.add_face(FaceRecord::new(surface, [shell; 2], loops))
            .unwrap();
    }
    let done = d.finish(&Document::default()).map_err(|u| u.cause);
    (done.unwrap().0, tip)
}

fn ball(body: &Brep, tip: VertexId) -> Local {
    ball_with(body, tip, REACH, &mut KeptCorners::default())
}

fn ball_with(body: &Brep, tip: VertexId, allowed: f64, kept: &mut KeptCorners) -> Local {
    let faces: Vec<Face<'_>> = body.faces().collect();
    let (a, b) = (faces[0], faces[1]);
    let (ba, bb) = (
        crate::cross::bounds(a).unwrap(),
        crate::cross::bounds(b).unwrap(),
    );
    local(
        kept,
        body,
        [a, b],
        [a.surface(), b.surface()],
        [&ba, &bb],
        tip,
        0.0,
        allowed,
        0.0,
        0.0,
        &Trims::of(body, &[]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

#[test]
fn a_corner_graph_keeps_its_own_reach() {
    for far in [false, true] {
        let stand = Stand {
            form: Form::Net,
            far,
        };
        let (body, tip) = upright(
            stand,
            &[[SIDE, 0.0, 0.2 * SIDE], [SIDE, 0.0, SIDE], [0.0, 0.0, SIDE]],
            REACH,
        );
        let mut kept = KeptCorners::default();
        let read = |allowed, memo: &mut KeptCorners| {
            let Local::Ball { r, inner, .. } = ball_with(&body, tip, allowed, memo) else {
                panic!("missing ball");
            };
            (r.to_bits(), inner.to_bits())
        };
        let first = read(REACH, &mut kept);
        assert_eq!(kept.graphs.len(), 2);
        let inputs = |m: &KeptCorners| m.graphs.values().map(|g| g.inputs).collect::<Vec<_>>();
        let original = inputs(&kept);
        assert_eq!(first, read(REACH, &mut kept));
        assert_eq!(
            read(2.0 * REACH, &mut kept),
            read(2.0 * REACH, &mut KeptCorners::default())
        );
        assert_ne!(inputs(&kept), original);
        assert_eq!(first, read(REACH, &mut kept));
        assert_eq!(inputs(&kept), original);
    }
}

/// A kept answer is handed out only where every part of its key is the one asked: with a wrong
/// answer kept in its place, the ball is lost; with any one part changed as well, it is read
/// afresh and is the ball of a fresh memo.
#[test]
fn a_kept_answer_is_read_only_under_its_whole_key() {
    let stand = Stand {
        form: Form::Net,
        far: true,
    };
    let (body, tip) = upright(
        stand,
        &[[SIDE, 0.0, 0.2 * SIDE], [SIDE, 0.0, SIDE], [0.0, 0.0, SIDE]],
        REACH,
    );
    // every digit is printed, so bit for bit
    let ask = |memo: &mut KeptCorners| format!("{:?}", ball_with(&body, tip, REACH, memo));
    let fresh = ask(&mut KeptCorners::default());
    assert!(fresh.starts_with("Ball"), "{fresh}");
    // The graphs kept wrong, `change` made to each.
    let graphs = |change: &dyn Fn(&mut KeptGraph)| {
        let mut memo = KeptCorners::default();
        ask(&mut memo);
        assert_eq!(memo.graphs.len(), 2);
        for g in memo.graphs.values_mut() {
            let wide = Ivl::new(-1e9, 1e9);
            g.graph.grad = (wide, wide);
            change(g);
        }
        ask(&mut memo)
    };
    assert_ne!(graphs(&|_| {}), fresh);
    for k in 0..20 {
        assert_eq!(graphs(&|g| g.inputs[k] ^= 1), fresh, "input {k}");
    }
    let copied = |g: &mut KeptGraph| g.net = Arc::new((*g.net).clone());
    assert_eq!(graphs(&copied), fresh);
}

/// The same of an edge's kept directions, on a loft whose edges are nets' curves.
#[test]
fn kept_directions_are_read_only_under_their_whole_ball() {
    let doc = Document::default();
    let text = include_str!("../../../tests/data/loft_tangent_tip.scx.txt");
    let body = scx_record::read_text(text, &doc, scx_record::Limits::default()).unwrap();
    let mut seen = 0;
    for e in body.edges() {
        let (id, at) = (e.start().id(), e.start().point());
        let mut memo = KeptCorners::default();
        let Some(fresh) = memo.directions(
            &mut Walk::new(&body, &mut Budget::unlimited(), &Stop::new()),
            e,
            id,
            true,
            at,
            0.1,
        ) else {
            continue;
        };
        if memo.ends.is_empty() {
            continue;
        }
        seen += 1;
        let mut kept = |k: Option<usize>| {
            for d in memo.ends.values_mut() {
                d.ball = [at.x, at.y, at.z, 0.1].map(f64::to_bits);
                d.directions.0.clear();
                if let Some(k) = k {
                    d.ball[k] ^= 1;
                }
            }
            memo.directions(
                &mut Walk::new(&body, &mut Budget::unlimited(), &Stop::new()),
                e,
                id,
                true,
                at,
                0.1,
            )
            .unwrap()
        };
        assert!(kept(None).0.is_empty());
        for k in 0..4 {
            assert_eq!(kept(Some(k)), fresh, "part {k} of the ball");
        }
    }
    assert!(seen > 0);
}

/// The square with its low corner `y` off its plane and `low` under the x axis.
fn lowered(y: f64, low: f64, mm: f64) -> (Brep, VertexId) {
    upright(
        PLAIN,
        &[[SIDE, y, -low], [SIDE, 0.0, SIDE], [0.0, 0.0, SIDE]],
        mm,
    )
}

/// How far `(x, 0, 0)`, on both faces, lies from the square's low edge.
fn off_low_edge(x: f64, y: f64, low: f64) -> f64 {
    x * (y * y + low * low).sqrt() / (SIDE * SIDE + y * y + low * low).sqrt()
}

/// The common line runs between the square's low edge and that edge's trim: a ball about the
/// corner states at least the line's distance from the edge.
#[test]
fn a_common_line_between_an_edge_and_its_trim_is_within_the_bound_stated() {
    for y in [0.99 * REACH, -0.99 * REACH] {
        let low = 0.8 * y.abs();
        let (body, tip) = lowered(y, low, REACH);
        if let Local::Ball { r, inner, .. } = ball(&body, tip) {
            let far = off_low_edge(0.98 * r, y, low);
            assert!(
                far <= inner,
                "{far:e} from the edge, {inner:e} stated, {r:e}"
            );
        }
    }
}

/// The two planes stand at 45 degrees to the ball's, so the strip's bound is `1 + sqrt 2` times
/// the trim's distance: one it fits the allowance with keeps the ball, however wide the edge's
/// record, and one past that does not.
#[test]
fn a_wide_record_costs_no_ball_where_the_trim_lies_close() {
    let (y, low) = (0.4 * REACH, 0.1 * REACH);
    let (body, tip) = lowered(y, low, REACH);
    let Local::Ball { r, inner, .. } = ball(&body, tip) else {
        panic!("no ball")
    };
    assert!(off_low_edge(r, y, low) <= inner, "{inner:e}");
    let (body, tip) = lowered(0.42 * REACH, low, REACH);
    assert!(!matches!(ball(&body, tip), Local::Ball { .. }));
}

/// A trim as far off its edge, on the square's side away from the common line, costs no ball.
#[test]
fn a_strip_away_from_the_common_line_keeps_the_ball() {
    for y in [0.99 * REACH, -0.99 * REACH] {
        let slope = 0.2 * SIDE;
        let (body, tip) = upright(
            PLAIN,
            &[[SIDE, 0.0, slope], [SIDE, 0.0, SIDE], [0.0, y, SIDE]],
            REACH,
        );
        assert!(matches!(ball(&body, tip), Local::Ball { .. }), "{y:e}");
    }
}

/// An arm of the upright face comes back over the common line, its edge there off the plane by
/// nearly the allowance: the ball, cut at that edge, reaches past the edge's trim, and a common
/// point there lies farther from the edge than the inner disc's bound.
#[test]
fn a_common_point_past_the_trim_of_an_edge_away_from_the_vertex_is_within_the_bound_stated() {
    let near = 1.2 * REACH;
    let both = [0.99 * REACH, -0.99 * REACH];
    for (stand, y) in Stand::all().flat_map(|s| both.map(|y| (s, y))) {
        let (body, tip) = upright(
            stand,
            &[
                [0.4 * SIDE, 0.0, SIDE],
                [near, y, SIDE],
                [near, y, -SIDE],
                [3.0 * SIDE, 0.0, -SIDE],
                [3.0 * SIDE, 0.0, 3.0 * SIDE],
                [-SIDE, 0.0, 3.0 * SIDE],
            ],
            REACH,
        );
        if let Local::Ball { r, inner, .. } = ball(&body, tip) {
            let x = 0.999 * r;
            let far = fmath::hypot(x - near, y);
            assert!(
                x < near || far <= inner,
                "{stand:?}: {far:e} from the edge, {inner:e} stated, {r:e}"
            );
        }
    }
}

/// The square's low edge and its trim either side of the common line again, on planes, their
/// nets and a pair of cylinders, turned and far out: a trim near enough keeps the ball, and no
/// ball states less than the line's distance.
#[test]
fn a_strip_is_held_alike_on_nets_and_curved_faces_turned_and_far_out() {
    for stand in Stand::all() {
        let mut balls = 0;
        for (y, share) in [(0.38, 0.25), (0.99, 0.8), (-0.38, 0.25), (-0.99, 0.8)] {
            let y = y * REACH;
            let low = share * y.abs();
            let square = [[SIDE, y, -low], [SIDE, 0.0, SIDE], [0.0, 0.0, SIDE]];
            let (body, tip) = upright(stand, &square, REACH);
            if let Local::Ball { r, inner, .. } = ball(&body, tip) {
                let far = off_low_edge(0.98 * r, y, low);
                assert!(far <= inner, "{stand:?}: {far:e}, {inner:e} stated, {r:e}");
                balls += 1;
            }
        }
        // One of the near ones: the other's edge lies on the common line's far side.
        assert!(balls > 0, "{stand:?}");
    }
}

/// A sliver whose edges, off its plane to either side, lie the other way round than its trims:
/// the common line runs between the trims, and a ball states at least its distance from both
/// edges.
#[test]
fn a_common_line_in_a_sliver_whose_edges_changed_sides_is_within_the_bound_stated() {
    let y = 0.99 * REACH;
    for side in [0.2, 0.4] {
        for (up, down) in (1..9).flat_map(|i| (1..9).map(move |j| (i, j))) {
            let (a, b) = (f64::from(up) * 2.2e-3, f64::from(down) * 2.2e-3);
            for y in [y, -y] {
                let (body, tip) = upright(PLAIN, &[[side, y, -b], [side, -y, a]], REACH);
                if let Local::Ball { r, inner, .. } = ball(&body, tip) {
                    let off = fmath::hypot(y, a.min(b));
                    let far = 0.98 * r * off / fmath::hypot(side, off);
                    assert!(far <= inner, "{far:e} stated {inner:e}: {side} {a} {b} {y}");
                }
            }
        }
    }
}

/// A plane rising `g` for 1 along y, read along directions `half` degrees either side of the x
/// axis, where another falling as steeply meets it: no point of it over the disc read there is
/// past the room, and the disc is as wide as the steepest of those directions lets it be. Read
/// in every direction, as where two faces come near parallel and their line is not determined,
/// it is no wider than the whole slope allows.
#[test]
fn a_disc_along_a_steep_faces_common_line_narrows_as_the_line_is_less_determined() {
    let room = 1e-5;
    for g in [0.5, 20.0, 2000.0] {
        let mut last = f64::INFINITY;
        for half in [0.1_f64, 1.0, 5.0, 30.0, 90.0] {
            let half = half.to_radians();
            let mut cone = Dirs::none();
            cone.arc(-half, 2.0 * half);
            cone.arc(core::f64::consts::PI - half, 2.0 * half);
            let r = disc_along((Ivl::from(0.0), Ivl::from(g)), room, &cone);
            let away = |turn: f64| r * fmath::hypot(1.0, g * fmath::sin(turn));
            assert!(away(half) <= room && r <= last, "{g} {half}: {r:e}");
            // A bin is a quarter of a degree, and a cone is read to the bins past its ends.
            assert!(
                away(half + 0.6_f64.to_radians()) >= 0.999 * room,
                "{g} {half}: {r:e}"
            );
            last = r;
        }
        let whole = room / fmath::hypot(1.0, g);
        assert!(
            (last / whole - 1.0).abs() < 1e-3,
            "{g}: {last:e}, {whole:e}"
        );
    }
}

/// Two planes leaning 1 for 8 either way beside `(0, 0, 2^31)`: their rounded points at the feet
/// are that vertex, and their common line runs along x above it by less than half the spacing of
/// numbers there. A disc about the vertex holds none of that line past the allowance.
#[test]
fn a_disc_far_from_the_origin_counts_what_the_feet_are_rounded_by() {
    let (allowed, step) = (1e-5, 1.0 / 524_288.0);
    let v = Point3::new(0.0, 0.0, 2_147_483_648.0);
    let root = 65.0_f64.sqrt();
    let mut cone = Dirs::none();
    let half = 0.5_f64.to_radians();
    cone.arc(-half, 2.0 * half);
    cone.arc(core::f64::consts::PI - half, 2.0 * half);
    for side in [1.0, -1.0] {
        let (x, z) = (Vec3::X, Vec3::new(0.0, -side / root, 8.0 / root));
        let foot = Point2::new(0.0, side * step);
        let along = Frame::from_axes(v, x, z).unwrap().y().y * foot.y;
        let origin = Point3::new(0.0, -along, v.z);
        let surface = Surface::Plane(Plane::new(Frame::from_axes(origin, x, z).unwrap()));
        assert_eq!(surface.point(foot), v);
        let lift = foot_lift(&surface, foot, v, root / 8.0).unwrap();
        let above = step / root;
        assert!(lift >= above, "{lift:e}, {above:e} above the vertex");
        let grad = (Ivl::from(0.0), Ivl::from(side / 8.0));
        let r = disc_at((grad, lift), allowed, 0.0, &cone);
        assert!(fmath::hypot(r, above) <= allowed, "{r:e}");
    }
}

/// A net drawn to a point at the origin, `z = -bend x^2` over the triangle `|y| <= 0.3 x`,
/// `x <= out`, beside a flat triangle on `x < 0` on the plane `z = lean x`: they share the
/// origin alone, and no other edge of either comes near it.
fn drawn_to_a_point(bend: f64, out: f64, lean: f64) -> (Brep, VertexId) {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut vertex = |x: f64, y: f64, z: f64| {
        let p = Point3::new(x, y, z);
        (d.add_vertex(VertexRecord::new(p)).unwrap(), p)
    };
    let tip = vertex(0.0, 0.0, 0.0);
    let (wide, low) = (0.3 * out, -bend * out * out);
    let ends = [vertex(out, -wide, low), vertex(out, wide, low)];
    let back = [vertex(-1.0, 0.5, -lean), vertex(-1.0, -0.5, -lean)];
    let rows = [
        [[0.0; 3]; 2],
        [[0.5 * out, -0.5 * wide, 0.0], [0.5 * out, 0.5 * wide, 0.0]],
        [[out, -wide, low], [out, wide, low]],
    ];
    let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let round = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = Net::new(3, 2, rows.iter().flatten().copied().collect()).unwrap();
    let net = NurbsSurface::new(along.clone(), round, points, None).unwrap();
    let side = |k: usize| {
        let points = rows.iter().map(|r| r[k]).collect();
        let curve = scx_nurbs::NurbsCurve::new(along.clone(), points, None).unwrap();
        Curve::Nurbs(Arc::new(curve))
    };
    let line = |a: Point3, b: Point3| Curve::Line(Line::new(a, b - a).unwrap());
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let mut edge =
        |shape: EdgeShape, ends: [VertexId; 2]| d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
    let mut curved = |curve: Curve, ends: [VertexId; 2]| {
        let interval = whole;
        edge(EdgeShape::Curve { curve, interval }, ends)
    };
    let [e0, e1] = ends;
    let [b0, b1] = back;
    let on_net = [
        curved(side(0), [tip.0, e0.0]),
        curved(line(e0.1, e1.1), [e0.0, e1.0]),
        curved(side(1), [tip.0, e1.0]),
    ];
    let flat = [
        curved(line(tip.1, b0.1), [tip.0, b0.0]),
        curved(line(b0.1, b1.1), [b0.0, b1.0]),
        curved(line(b1.1, tip.1), [b1.0, tip.0]),
    ];
    let point = edge(EdgeShape::Collapsed, [tip.0; 2]);
    let used = |id: EdgeId, sense: Sense, a: Point2, b: Point2| {
        let curve = Curve2::Line(Line2::new(a, b - a).unwrap());
        EdgeUse::new(
            id,
            sense,
            UseGeom::Pcurve {
                curve,
                interval: whole,
            },
        )
    };
    let at = Point2::new;
    let net_loop = vec![
        used(on_net[0], Sense::Forward, at(0.0, 0.0), at(1.0, 0.0)),
        used(on_net[1], Sense::Forward, at(1.0, 0.0), at(1.0, 1.0)),
        used(on_net[2], Sense::Reversed, at(0.0, 1.0), at(1.0, 1.0)),
        used(point, Sense::Forward, at(0.0, 1.0), at(0.0, 0.0)),
    ];
    let root = (1.0 + lean * lean).sqrt();
    let frame = Frame::from_axes(tip.1, Vec3::Y, Vec3::new(-lean / root, 0.0, 1.0 / root)).unwrap();
    let plane = Plane::new(frame);
    let foot = |p: Point3| {
        let d = p - tip.1;
        Point2::new(d.dot(*frame.x()), d.dot(*frame.y()))
    };
    let turn = [(tip.1, b0.1), (b0.1, b1.1), (b1.1, tip.1)];
    let flat_loop = flat
        .iter()
        .zip(turn)
        .map(|(&e, (p, q))| used(e, Sense::Forward, foot(p), foot(q)))
        .collect();
    for (surface, uses) in [
        (Surface::Nurbs(Arc::new(net)), net_loop),
        (Surface::Plane(plane), flat_loop),
    ] {
        let loops = vec![LoopRecord::new(uses)];
        d.add_face(FaceRecord::new(surface, [shell; 2], loops))
            .unwrap();
    }
    let done = d.finish(&Document::default()).map_err(|u| u.cause);
    (done.unwrap().0, tip.0)
}

/// The curved face falls 1 to 2 mm below its corner within the ball, so a strip beside its far
/// edge is bounded by more than the edge is away; in the corner's plane that edge lies 0.7 out,
/// and the ball, 0.57, is not cut. With the edge 0.5 out the ball ends short of it.
#[test]
fn a_steep_pointed_faces_far_edge_cuts_the_ball_by_where_it_lies_in_the_plane() {
    for bend in [2.0, 5.0, 20.0] {
        let (body, tip) = drawn_to_a_point(bend, 0.7, 0.1);
        let Local::Ball { r, .. } = ball(&body, tip) else {
            panic!("no ball, bend {bend}")
        };
        assert!(r > 0.57 && r < 0.7, "{r:e}, bend {bend}");
        let (body, tip) = drawn_to_a_point(bend, 0.5, 0.1);
        if let Local::Ball { r, .. } = ball(&body, tip) {
            assert!(r < 0.5, "{r:e}, bend {bend}");
        }
    }
}
