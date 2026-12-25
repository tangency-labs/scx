// Written for solidcorex. Apache-2.0.
//! A round ending at a smooth vertex after its rail has rolled over its side face's tangent
//! edge onto the next face (the pin's #2406 tests, `issue_2406_end_rail_rollover.rs`).
//!
//! The part is the pin's #851 plate with its concave R21 corner wall: the plate x 0..41 1/6,
//! y -21..0, z 0..10 and the corner x 41 1/6..62 1/6 less the cylinder r 21 about the axis
//! A = (62 1/6, -21). Its top front edge (y = -21, z = 10) is rounded R2, then the middle
//! edge, between that round and the arc wall, is rounded alone at r. The middle edge ends at
//! two smooth vertices: at the bottom (41 1/6, -21, 8) it runs on into the wall's upright
//! edge, at the top V = (62 1/6 - sqrt(437), -19, 10) into the arc's top edge. Each End cuts
//! the round on the plane through its vertex square to its edge: z = 8 at the bottom, where
//! the rail on the R2 round reaches its seam with the front face just in that plane, and the
//! plane P through V and the wall's axis at the top.
//!
//! The rail on the R2 round reaches the round's tangent edge T with the top face
//! (y = -19, z = 10) before P: a ball touching the round on T has its centre 21 + r from A,
//! at the angle asin(2 / (21 + r)) about A, short of V's asin(2 / 21). Past T the ball rolls
//! on the top face: from there to P the round is the one between the top face and the wall,
//! its rail on the top face the circle of radius 21 + r at z = 10, and the cap's edge on the
//! top face is the top face's line in P from that rail to V.
//!
//! Beyond the closed forms of edges, the checks cover the rolled rail's crease, each round's section at the seam and in P (points and normals), the R2-side rail's feet, and the rounds' record round trip.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(case: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{case}");
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx).map(|d| d.done.body))
}

fn prism(outer: Vec<Segment>, height: f64) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(height)), cx)
            .unwrap()
            .body
    })
}

/// The plate's width, x of the arc wall's axis less 21.
const W: f64 = 41.0 + 1.0 / 6.0;
/// The arc wall's axis (x, y), vertical, and its radius.
const AXIS: [f64; 2] = [W + 21.0, -21.0];
const WALL: f64 = 21.0;
/// A point of the plate's top front edge, and of the middle edge (the pin's picks).
const FRONT: [f64; 3] = [20.583_333_333_333_332, -21.0, 10.0];
const MIDDLE: [f64; 3] = [
    41.174_866_883_630_82,
    -20.413_218_067_968_561,
    9.415_188_112_149_071,
];
/// The closed forms' tolerance: off them by rounding only (the pin's).
const EXACT_TOL: f64 = 1e-9;
/// The bar of a traced round's feet on the round beside it (row PF8113). The net is fitted, and
/// its feet stand where the fit put them: its proved bound is 5e-6 at most, half the body's
/// resolution of 1e-5, so its feet are held to a hundredth of the
/// resolution, not to rounding. The balls' centres too: each is computed as its foot less the
/// radius along the round's normal there, so it is off by what the foot is.
const FEET_TOL: f64 = 1e-7;
/// The R2 round's radius, its axis along x at (y, z) = (-21 + 2, 10 - 2).
const FRONT_R: f64 = 2.0;

/// The pin's #851 plate with its concave R21 corner wall.
fn plate() -> Brep {
    let p = Point2::new;
    let plate = prism(
        vec![
            Segment::line(p(0.0, -21.0), p(W, -21.0)),
            Segment::arc(
                p(AXIS[0], AXIS[1]),
                p(W, -21.0),
                p(AXIS[0], 0.0),
                Sense::Reversed,
            ),
            Segment::line(p(AXIS[0], 0.0), p(0.0, 0.0)),
            Segment::line(p(0.0, 0.0), p(0.0, -21.0)),
        ],
        10.0,
    );
    sound("plate", &plate);
    plate
}

/// The pin's #851 plate with its concave R21 corner wall, its top front edge rounded R2.
fn front_rounded() -> Brep {
    let plate = plate();
    let b = round(&plate, &[edge_near(&plate, FRONT)], 2.0).unwrap();
    sound("front", &b);
    b
}

/// The middle edge of `b` rounded `r` alone.
fn middle(b: &Brep, r: f64) -> Result<Brep, InsertError> {
    round(b, &[edge_near(b, MIDDLE)], r)
}

/// The distance of `p` from the arc wall's axis.
fn rho(p: Point3) -> f64 {
    let (dx, dy) = (p.x - AXIS[0], p.y - AXIS[1]);
    (dx * dx + dy * dy).sqrt()
}

/// The point at angle `phi` about the arc wall's axis (from -x towards +y), `rho` from it,
/// at height `z`.
fn about_axis(phi: f64, rho: f64, z: f64) -> Point3 {
    Point3::new(
        AXIS[0] - rho * fmath::cos(phi),
        AXIS[1] + rho * fmath::sin(phi),
        z,
    )
}

/// The closed forms of the middle edge rounded `r`, at its top End.
struct TopEnd {
    /// V's angle about the axis, asin(2 / 21): P is the half-plane at this angle.
    phi_v: f64,
    /// Where the rail on the R2 round meets its tangent edge T with the top face.
    q: Point3,
    /// The rolled rail's end on P (on the top face), and the wall rail's end on P.
    rail_end: Point3,
    wall_end: Point3,
    /// The ball centres at Q and on P.
    centre_q: Point3,
    centre_p: Point3,
    /// The vertex V.
    v: Point3,
}

impl TopEnd {
    fn new(r: f64) -> Self {
        let phi_v = fmath::asin(2.0 / WALL);
        let phi_q = fmath::asin(2.0 / (WALL + r));
        Self {
            phi_v,
            q: about_axis(phi_q, WALL + r, 10.0),
            rail_end: about_axis(phi_v, WALL + r, 10.0),
            wall_end: about_axis(phi_v, WALL, 10.0 - r),
            centre_q: about_axis(phi_q, WALL + r, 10.0 - r),
            centre_p: about_axis(phi_v, WALL + r, 10.0 - r),
            v: about_axis(phi_v, WALL, 10.0),
        }
    }

    /// The signed distance of `p` from P (positive past it, away from the bottom).
    fn past_p(&self, p: Point3) -> f64 {
        let n = Vec3::new(fmath::sin(self.phi_v), fmath::cos(self.phi_v), 0.0);
        (p - self.v).dot(n)
    }
}

/// `n + 1` points along edge `e`'s curve.
fn samples(b: &Brep, e: EdgeId, n: u32) -> Vec<Point3> {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return Vec::new();
    };
    (0..=n)
        .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n)))
        .collect()
}

/// The one edge every sample of which `on` takes within `tol`, and its worst value.
fn the_edge(b: &Brep, what: &str, tol: f64, on: impl Fn(Point3) -> f64) -> (EdgeId, f64) {
    let found: Vec<(EdgeId, f64)> = b
        .edges()
        .filter_map(|g| {
            let pts = samples(b, g.id(), 16);
            let worst = pts.iter().map(|&p| on(p).abs()).fold(0.0, f64::max);
            (!pts.is_empty() && worst <= tol).then_some((g.id(), worst))
        })
        .collect();
    assert_eq!(found.len(), 1, "{what}: {found:?}");
    found.first().copied().unwrap()
}

/// Some end of edge `e` at `want`.
fn assert_ends_at(b: &Brep, e: EdgeId, what: &str, want: Point3, tol: f64) {
    let ends = b
        .edge(e)
        .unwrap()
        .ends()
        .map(|v| b.vertex(v).unwrap().point());
    let d = ends
        .iter()
        .map(|&p| (p - want).length())
        .fold(f64::INFINITY, f64::min);
    assert!(d <= tol, "{what}: ends {ends:?}, want {want:?} ({d:e} off)");
}

/// Edge `e`'s `n + 1` points, each with its image in every face that uses it: the face's
/// surface and the use's pcurve at the same parameter.
fn images(b: &Brep, e: EdgeId, n: u32) -> Vec<(Point3, Vec<(&Surface, Point2)>)> {
    let edge = b.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("edge {e:?} is collapsed");
    };
    (0..=n)
        .map(|i| {
            let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
            let on = edge
                .uses()
                .map(|u| {
                    let UseGeom::Pcurve { curve, .. } = u.geom() else {
                        panic!("edge {e:?} has a use with no pcurve");
                    };
                    (u.face().surface(), curve.point(t))
                })
                .collect();
            (curve.point(t), on)
        })
        .collect()
}

/// `s`'s unit normal at `uv`, as a vector.
fn unit_normal(s: &Surface, uv: Point2) -> Vec3 {
    s.normal(uv, [Approach::Above; 2]).unwrap().into()
}

/// The angle between two lines along `a` and `b` (radians), to rounding near 0.
fn angle(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b).abs())
}

/// The largest angle between the normals of the two faces of edge `e`, along it.
fn crease(b: &Brep, e: EdgeId) -> f64 {
    images(b, e, 16)
        .iter()
        .map(|(_, on)| {
            let [(s0, uv0), (s1, uv1)] = on.as_slice() else {
                panic!("edge {e:?} is not between two faces");
            };
            angle(unit_normal(s0, *uv0), unit_normal(s1, *uv1))
        })
        .fold(0.0, f64::max)
}

/// How far a round's normal may be off the definition's: rounding where the net is certified,
/// else (a sampled net, r 1.9: measured 4.2e-9 at Q) the tolerance it was fitted to.
fn normal_bar(round: &Surface) -> f64 {
    let Surface::Procedural(p) = round else {
        panic!("the round is not a net");
    };
    let Definition::Blend(d) = p.definition() else {
        panic!("the round is not a blend");
    };
    if d.base().bound().is_some() {
        EXACT_TOL
    } else {
        d.base().tolerance()
    }
}

/// The round (a blend definition) among the faces of edge `e`: the one whose surface is a
/// blend and, its supports' kinds sorted, those named by `supports`.
fn blend_use<'a>(b: &'a Brep, e: EdgeId, supports: [&str; 2]) -> &'a Surface {
    let kind = |s: &Surface| match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Nurbs(_) => "nurbs",
        _ => "other",
    };
    let found: Vec<&Surface> = b
        .edge(e)
        .unwrap()
        .uses()
        .map(|u| u.face().surface())
        .filter(|s| {
            let Surface::Procedural(p) = s else {
                return false;
            };
            let Definition::Blend(d) = p.definition() else {
                return false;
            };
            let mut got = d
                .base()
                .blend()
                .supports()
                .each_ref()
                .map(|s| kind(s.surface()));
            got.sort_unstable();
            let mut want = supports;
            want.sort_unstable();
            got == want
        })
        .collect();
    assert_eq!(found.len(), 1, "edge {e:?}: {} such rounds", found.len());
    found[0]
}

/// Checks the middle edge rounded `r` at its top End: the rail rolls over T onto the top
/// face, the round from there to P is the top face's and the wall's, and the cap's edges
/// lie on the faces' sections by P. The rolled rail's edge is the rail's fitted curve: off
/// its circle within `rail_tol`.
fn check_top_end(b: &Brep, r: f64, rail_tol: f64) {
    let t = TopEnd::new(r);

    // the rolled rail: on the top face (z = 10) on the circle of radius 21 + r about the
    // axis, from T (at Q) to P
    let (rail, off) = the_edge(b, "the rolled rail", rail_tol, |p| {
        if t.past_p(p) > EXACT_TOL || (p - t.q).length() > 4.0 * r {
            1.0
        } else {
            (p.z - 10.0).abs().max((rho(p) - (WALL + r)).abs())
        }
    });
    eprintln!("r {r}: the rolled rail off its closed form by {off:e}");
    assert_ends_at(b, rail, "the rolled rail at T", t.q, EXACT_TOL);
    assert_ends_at(b, rail, "the rolled rail on P", t.rail_end, EXACT_TOL);

    // the cap's edge on the top face: the top face's line in P from the rail's end to V
    let seg = t.v - t.rail_end;
    let (cap_top, _) = the_edge(b, "the cap's edge on the top face", EXACT_TOL, |p| {
        let s = ((p - t.rail_end).dot(seg) / seg.dot(seg)).clamp(0.0, 1.0);
        (p - (t.rail_end + seg * s)).length()
    });
    assert_ends_at(
        b,
        cap_top,
        "the top cap edge at the rail",
        t.rail_end,
        EXACT_TOL,
    );
    assert_ends_at(b, cap_top, "the top cap edge at V", t.v, EXACT_TOL);

    // the cap's edge on the wall: the wall's line in P (vertical) from the wall rail to V
    let (cap_wall, _) = the_edge(b, "the cap's edge on the wall", EXACT_TOL, |p| {
        (p - Point3::new(t.v.x, t.v.y, p.z.clamp(10.0 - r, 10.0))).length()
    });
    assert_ends_at(
        b,
        cap_wall,
        "the wall cap edge at its rail",
        t.wall_end,
        EXACT_TOL,
    );

    // the end rib: the ball's circle on P from the wall's rail to the top face's
    let (rib, off) = the_edge(b, "the end rib", EXACT_TOL, |p| {
        ((p - t.centre_p).length() - r).abs().max(t.past_p(p).abs())
    });
    eprintln!("r {r}: the end rib off its circle by {off:e}");
    assert_ends_at(b, rib, "the end rib on the top face", t.rail_end, EXACT_TOL);
    assert_ends_at(b, rib, "the end rib on the wall", t.wall_end, EXACT_TOL);

    // the seam where the rail rolls over: the ball's circle in the section plane at Q (the
    // half-plane through the axis and Q), between the round on the R2 round and the round
    // on the top face
    let nq = {
        let (dx, dy) = (t.centre_q.x - AXIS[0], t.centre_q.y - AXIS[1]);
        Vec3::new(dy, -dx, 0.0) * (1.0 / (dx * dx + dy * dy).sqrt())
    };
    let (seam, off) = the_edge(b, "the rollover seam", EXACT_TOL, |p| {
        ((p - t.centre_q).length() - r)
            .abs()
            .max((p - t.centre_q).dot(nq).abs())
    });
    eprintln!("r {r}: the rollover seam off its circle by {off:e}");
    assert_ends_at(b, seam, "the seam at T", t.q, EXACT_TOL);

    // TG149, the checks the first port left out. The rolled rail is G1 to the top face (the
    // round's normal along it is the top face's, up to rounding).
    let c = crease(b, rail);
    eprintln!("r {r}: the rolled rail's crease {c:e}");
    assert!(c <= EXACT_TOL, "the rolled rail is not G1: {c:e}");

    // The rounds on both sides of the seam are the ball's by their definitions: the round on
    // the R2 round (and the wall) up to Q, the round on the top face (and the wall) from Q to
    // P. Each one's section at Q is the ball's circle there, its normals along it the ball's
    // radii, and they meet G1.
    let before = blend_use(b, seam, ["cylinder", "cylinder"]);
    let rolled = blend_use(b, seam, ["cylinder", "plane"]);
    assert!(!core::ptr::eq(before, rolled));
    let mut worst = (0.0_f64, 0.0_f64, 0.0_f64);
    for (p, on) in images(b, seam, 16) {
        let [(s0, uv0), (s1, uv1)] = on.as_slice() else {
            panic!("the seam is not between two faces");
        };
        for (s, uv) in [(s0, uv0), (s1, uv1)] {
            let q = s.point(*uv);
            let off = ((q - t.centre_q).length() - r)
                .abs()
                .max((q - t.centre_q).dot(nq).abs())
                .max((q - p).length());
            worst.0 = worst.0.max(off);
            worst.1 = worst.1.max(angle(unit_normal(s, *uv), q - t.centre_q));
        }
        worst.2 = worst
            .2
            .max(angle(unit_normal(s0, *uv0), unit_normal(s1, *uv1)));
    }
    eprintln!(
        "r {r}: the definitions at Q off the ball's circle by {:e}, their normals off its radii by {:e}, across the seam by {:e}",
        worst.0, worst.1, worst.2
    );
    assert!(worst.0 <= EXACT_TOL, "the sections at Q: {:e}", worst.0);
    let bar = normal_bar(before).max(normal_bar(rolled));
    assert!(worst.1 <= bar, "the normals at Q: {:e}", worst.1);
    assert!(worst.2 <= bar, "the seam is not G1: {:e}", worst.2);

    // The rolled round's section in P (the end rib's image in it) is the ball's circle on P,
    // with the ball's radii for normals.
    let mut worst = (0.0_f64, 0.0_f64);
    for (_, on) in images(b, rib, 16) {
        for (s, uv) in on {
            if !core::ptr::eq(s, rolled) {
                continue;
            }
            let q = s.point(uv);
            worst.0 = worst
                .0
                .max(((q - t.centre_p).length() - r).abs().max(t.past_p(q).abs()));
            worst.1 = worst.1.max(angle(unit_normal(s, uv), q - t.centre_p));
        }
    }
    eprintln!(
        "r {r}: the rolled round's section in P off the ball's circle by {:e}, its normals off the radii by {:e}",
        worst.0, worst.1
    );
    assert!(worst.0 <= EXACT_TOL, "the section in P: {:e}", worst.0);
    assert!(
        worst.1 <= normal_bar(rolled),
        "the normals in P: {:e}",
        worst.1
    );

    // The rail on the R2 round runs up to T at Q, the ball on it touching the wall: at each
    // point the round's foot on the R2 round is on it, the ball's centre there (r in from it)
    // is 21 + r from the wall's axis, and the round's normal is the R2 round's (G1).
    let on_round = |p: Point3| {
        let (dy, dz) = (p.y + 21.0 - FRONT_R, p.z - 10.0 + FRONT_R);
        (fmath::hypot(dy, dz) - FRONT_R).abs()
    };
    let r2_rails: Vec<EdgeId> = b
        .edges()
        .filter(|e| e.id() != seam && e.id() != rail)
        .filter(|e| {
            let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
            ends.iter().any(|p| (*p - t.q).length() <= EXACT_TOL)
                && samples(b, e.id(), 16).iter().any(|p| p.z < 10.0 - r)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(r2_rails.len(), 1, "the rail on the R2 round: {r2_rails:?}");
    let r2_rail = r2_rails[0];
    let round = blend_use(b, r2_rail, ["cylinder", "cylinder"]);
    // The face is a net fitted within its certified bound of the definition and meets it at
    // the feet, so the feet and the balls hold to the fit; its normal there is the net's, off
    // the definition's by an angle well inside that bound (measured at most 7e-9 against bounds
    // of 8e-7 to 5e-6; a sampled net, r 1.9, has no bound and its fitted tolerance serves), the
    // bar for the normal.
    let Surface::Procedural(p) = round else {
        panic!("the round is not a net");
    };
    let Definition::Blend(d) = p.definition() else {
        panic!("the round is not a blend");
    };
    let normal_bar = d.base().bound().unwrap_or_else(|| d.base().tolerance());
    let mut worst = [0.0_f64; 4];
    for (p, on) in images(b, r2_rail, 32) {
        let (s, uv) = on
            .iter()
            .find(|(s, _)| core::ptr::eq(*s, round))
            .copied()
            .unwrap();
        let foot = s.point(uv);
        let (dy, dz) = (foot.y + 21.0 - FRONT_R, foot.z - 10.0 + FRONT_R);
        let l = fmath::hypot(dy, dz);
        let radial = Vec3::new(0.0, dy / l, dz / l);
        let centre = foot - radial * r;
        worst = [
            worst[0].max(on_round(foot)),
            worst[1].max((rho(centre) - (WALL + r)).abs()),
            worst[2].max(angle(unit_normal(s, uv), radial)),
            worst[3].max((p - foot).length()),
        ];
    }
    eprintln!(
        "r {r}: the round's feet off the R2 round by {:e}, their balls off the wall by {:e}, its normal off the R2 round's by {:e}; the rail {:e} off them",
        worst[0], worst[1], worst[2], worst[3]
    );
    assert!(
        worst[0] <= FEET_TOL,
        "the feet off the R2 round: {:e}",
        worst[0]
    );
    assert!(
        worst[1] <= FEET_TOL,
        "the balls off the wall: {:e}",
        worst[1]
    );
    assert!(
        worst[2] <= normal_bar,
        "the round is not G1 to the R2 round: {:e}, net bound {normal_bar:e}",
        worst[2]
    );
    assert!(
        worst[3] <= EXACT_TOL,
        "the rail off the round's feet: {:e}",
        worst[3]
    );
}

/// The middle edge rounded 0.25 builds: its rail rolls over T onto the top face before the
/// top End, and the cap's edge on the top face is the top face's line in P. The round takes
/// less than its ball's corner, r^2 (1 - pi/4), along the edge (a quarter of the R2 round's
/// circle and the rolled stretch).
#[test]
fn the_middle_edge_r0_25_rolls_over_onto_the_top_face_before_its_end() {
    let b = front_rounded();
    let a = middle(&b, 0.25).unwrap();
    sound("r 0.25", &a);
    let removed = vol(&b) - vol(&a);
    let corner = 0.0625 * (1.0 - core::f64::consts::FRAC_PI_4);
    assert!(
        removed > 0.0 && removed < corner * (core::f64::consts::PI + 0.1),
        "{removed}"
    );
    check_top_end(&a, 0.25, EXACT_TOL);
}

/// At r 1 the rolled stretch is four times as long: it builds the same way.
#[test]
fn the_middle_edge_r1_rolls_over_onto_the_top_face_before_its_end() {
    let b = front_rounded();
    let a = middle(&b, 1.0).unwrap();
    sound("r 1", &a);
    check_top_end(&a, 1.0, EXACT_TOL);
}

/// Closer to r 2 the ball's foot on the R2 round sits further past T at P: asin(2 r /
/// (21 (2 - r))), 42 degrees at r 1.75. It still builds the same way; its rolled stretch is
/// longer, and the rail's fitted curve lies off its circle (the pin's 1e-8).
#[test]
fn the_middle_edge_r1_75_rolls_over_onto_the_top_face_before_its_end() {
    let b = front_rounded();
    let a = middle(&b, 1.75).unwrap();
    sound("r 1.75", &a);
    check_top_end(&a, 1.75, 1e-8);
}

/// At r 2, the R2 round's own radius, the ball's offset of the R2 round collapses onto its
/// axis: refused as such (`OffsetCollapses`). 2 less the fit margin, 1.99, is refused when
/// built (a station not proved), so no size is named (row `PF3343`).
#[test]
fn the_middle_edge_at_the_front_round_s_radius_is_refused_as_a_collapsed_offset() {
    let b = front_rounded();
    match middle(&b, 2.0) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { fits, .. },
            ..
        })) => assert_eq!(fits, 0.0, "names no size"),
        got => panic!("{got:?}"),
    }
    assert!(middle(&b, 1.99).is_err(), "2 less the fit margin");
}

/// Just short of r 42/23 the ball's foot on the R2 round at P would be 90 degrees past T
/// (its centre on the R2 round's offset as far from the wall's axis's plane through T as
/// it goes), past where the R2 round runs on (45 degrees): the rails traced on it end short
/// of P. The ball rolls over T onto the top face long before P, as at r 0.25, and on it
/// reaches P.
#[test]
fn the_middle_edge_just_short_of_r_42_23_rolls_over_onto_the_top_face_before_its_end() {
    let r = 42.0 / 23.0 - 1e-3;
    let b = front_rounded();
    let a = middle(&b, r).unwrap();
    sound("r 42/23", &a);
    check_top_end(&a, r, 1e-8);
}

/// The round's ball touching the R2 round on T lies short of P (at the angle
/// asin(2 / (21 + r)) about the wall's axis, short of the vertex's asin(2 / 21)) for every r:
/// part of the round lies between the edge's ends, so it is not refused as rolling past an
/// end (#14846). At r 1.9 the wall rail's net stops at the bisection floor where the ball's
/// offset in the R2 round is 0.1, its sampled distance far inside the fit tolerance: it is
/// kept sampled (`Owed::NetSpanFloor`), and the round builds to the pin's closed forms.
#[test]
fn the_middle_edge_r1_9_is_not_refused_as_rolling_past_an_end() {
    let r: f64 = 1.9;
    assert!(2.0 / (21.0 + r) < 2.0 / 21.0);
    let b = front_rounded();
    let a = middle(&b, r).unwrap();
    sound("r 1.9", &a);
    check_top_end(&a, r, 1e-8);
}

/// The front edge of `arc` (the plate with its arc's top edge rounded R2) rounded R2: the
/// front round's rail on the front face (z = 8) reaches the arc round's cut by the front face
/// (its quarter circle from the wall's upright at (W, -21, 8) up to the top face) just at that
/// edge's far vertex, where the arc round meets the wall. The edge lies whole inside the front
/// round and goes (row `BL33`). The pin builds it: 8 faces, volume 9531.31018939753 in turn,
/// the same as both edges rounded together (9531.310189397527).
fn check_front_after_arc_top(case: &str, arc: &Brep) {
    const PIN_VOLUME: f64 = 9_531.310_189_397_53;
    let b = round(arc, &[edge_near(arc, FRONT)], 2.0).unwrap();
    sound(case, &b);
    assert_eq!(b.faces().count(), 8, "{case}");
    let v = vol(&b);
    assert!(
        (v - PIN_VOLUME).abs() <= 1e-9 * PIN_VOLUME,
        "{case}: volume {v:.12}, pin {PIN_VOLUME:.12}"
    );
    // the result meshes whole at SolidCraft's coarse and display chords
    for chord in [0.585, 0.1] {
        let spec = scx_tess::TessSpec::new(mm(chord), scx_num::units::Resolution::DEFAULT).unwrap();
        let (plan, _) = scx_tess::display_plan(
            &b,
            &spec,
            scx_num::cert::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(plan.is_whole(), "{case} chord {chord}: {:?}", plan.unmeshed);
    }
}

/// SolidCraft's #851 in the other order, on SolidCraft's own record of the plate with its
/// arc's top edge rounded R2: there the front rail's end reads one ulp past the arc round's
/// edge on the front face, which was refused `PastFace` as running past the face (row
/// `PF1785`, the regression SolidCraft reported); it is at that edge's far vertex by insert's
/// vertex test.
#[test]
fn the_front_edge_rounded_after_the_arc_top_edge_on_solidcraft_s_record_builds_as_the_pin() {
    let text = include_str!("data/851_arc_top_rounded.txt");
    let arc =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    sound("record", &arc);
    check_front_after_arc_top("record", &arc);
}

/// The same on the plate made here: the arc's top edge rounded R2, then the top front edge.
#[test]
fn the_front_edge_rounded_after_the_arc_top_edge_builds_as_the_pin() {
    const ARC_TOP: [f64; 3] = [47.317_424_261_749_17, -6.150_757_595_082_503, 10.0];
    let plate = plate();
    let arc = round(&plate, &[edge_near(&plate, ARC_TOP)], 2.0).unwrap();
    sound("arc top", &arc);
    check_front_after_arc_top("made", &arc);
}

/// TG149 (the pin's `the_rounds_by_their_definitions_round_trip`): the two rounds the middle
/// edge's rolled rail leaves, each a blend definition of a ball of radius r (one on the wall and
/// the R2 round, one on the wall and the top face), go to the body's record and back
/// unchanged: the same surface, the same points bit for bit.
#[test]
fn the_rounds_by_their_definitions_round_trip() {
    let r = 0.25;
    let b = middle(&front_rounded(), r).unwrap();
    let text = scx_record::write_text(&b).unwrap();
    let back =
        scx_record::read_text(&text, &Document::default(), scx_record::Limits::default()).unwrap();
    let rounds = |body: &Brep| -> Vec<Surface> {
        body.faces()
            .map(|f| f.surface().clone())
            .filter(|s| matches!(s, Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_))))
            .collect()
    };
    let (rounds, read) = (rounds(&b), rounds(&back));
    assert_eq!(rounds.len(), 2);
    assert_eq!(read.len(), 2);
    let mut kinds = Vec::new();
    for s in &rounds {
        let Surface::Procedural(p) = s else {
            unreachable!()
        };
        let Definition::Blend(d) = p.definition() else {
            unreachable!()
        };
        let mut supports = d
            .base()
            .blend()
            .supports()
            .each_ref()
            .map(|s| match s.surface() {
                Surface::Plane(_) => "plane",
                Surface::Cylinder(_) => "cylinder",
                _ => "other",
            });
        supports.sort_unstable();
        kinds.push(supports);
        assert_eq!(
            *d.base().blend().size(),
            scx_surface::blend::Size::Constant(mm(r))
        );
        // the same definition on the way back, evaluating alike bit for bit
        let again = read
            .iter()
            .find(|t| *t == s)
            .expect("a round read back as itself");
        let dom = s.domain();
        let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (dom.u, dom.v) else {
            panic!("a round's domain is not bounded");
        };
        for i in 0..=4 {
            for j in 0..=4 {
                let uv = Point2::new(
                    u.min() + u.length() * f64::from(i) / 4.0,
                    v.min() + v.length() * f64::from(j) / 4.0,
                );
                let (p, q) = (s.point(uv), again.point(uv));
                assert_eq!(
                    [p.x, p.y, p.z].map(f64::to_bits),
                    [q.x, q.y, q.z].map(f64::to_bits),
                    "at {uv:?}"
                );
            }
        }
    }
    kinds.sort_unstable();
    assert_eq!(kinds, [["cylinder", "cylinder"], ["cylinder", "plane"]]);
}

/// Rows `PF2590` (b) and `PF2630`: SolidCraft's #851 part, its front top edge, the arc's top
/// edge and the upright at the arc rounded together. From r 10, the plate's height, the
/// corner's ball takes the whole upright, so the blend is refused as too large, naming the
/// height less the fit margin (row `PF2602`; the pin refuses there too): r 1000 reaches the
/// same typed refusal as r 50 (so the app's search for a fitting size can start from it),
/// not a station undecided at its middle, as it did when the trace was asked first.
#[test]
fn a_huge_round_at_the_arc_corner_is_refused_as_too_large() {
    let plate = plate();
    let picks = [
        [20.0, -21.0, 10.0],
        [47.3174, -6.1508, 10.0],
        [41.1667, -21.0, 5.0],
    ];
    let edges: Vec<EdgeId> = picks.iter().map(|&p| edge_near(&plate, p)).collect();
    for r in [50.0, 1000.0] {
        match round(&plate, &edges, r) {
            // the upright's length, 10, less the fit margin (1000 of its accuracy, 1e-5)
            Err(InsertError::TooLarge { fits, .. }) => {
                assert!((fits - 9.99).abs() < 1e-9, "r {r}: fits {fits}");
            }
            other => panic!("r {r}: {other:?}"),
        }
    }
    for r in [2.0, 5.0] {
        assert!(round(&plate, &edges, r).is_ok(), "r {r}");
    }
}
