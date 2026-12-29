// Written for solidcorex. Apache-2.0.
//! Blends between chains that turn corners, and where a picked ring starts (rows PF3349,
//! PF7323): a face to each run between corners, meeting in an edge that leaves the corner,
//! judged against closed forms and integrals worked out apart from the kernel.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{ChainLine, EndOrder, Leave, SheetBlendError, nurbs_sheet};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_stitch::Want;
use scx_surface::SurfaceError;
use scx_surfacing::bridge::{
    Between, BetweenFace, BridgeError, ChainSide, CornerFault, FaceEnd, MIN_IN_PLANE,
    blend_between, stitch_blend,
};
use scx_testkit::bodies::made::{Span, block, cylinder, extrude, sphere};

fn doc() -> Document {
    Document::default()
}

fn zone() -> f64 {
    doc().resolution().zone().mm()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn upright(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(p(x, y, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap()
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area_of(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-10).unwrap();
    area(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-10).unwrap();
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A box `size` square and `h` high centred on `(x, y)`, standing on `z`.
fn boxed(x: f64, y: f64, z: f64, size: f64, h: f64) -> Brep {
    let half = 0.5 * size;
    block(
        &upright(x - half, y - half, z),
        [size, size, h].map(mm),
        &doc(),
    )
    .unwrap()
    .body
}

/// `b` without its plane faces at height `z`.
fn open_at(b: &Brep, z: f64) -> Brep {
    let gone: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .flat_map(|l| &l.uses)
                .all(|u| points(b, u.edge).iter().all(|q| (q.z - z).abs() < 1e-9))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(gone.len(), 1);
    b.without_faces(&gone, &doc()).unwrap()
}

fn curve(b: &Brep, e: EdgeId) -> (Curve, [f64; 2]) {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (curve.clone(), [interval.min(), interval.max()]),
        EdgeShape::Collapsed => panic!("a collapsed edge"),
    }
}

fn points(b: &Brep, e: EdgeId) -> Vec<Point3> {
    let (c, [lo, hi]) = curve(b, e);
    (0..=8)
        .map(|i| c.point(lo + (hi - lo) * f64::from(i) / 8.0))
        .collect()
}

/// The edges of `b` at height `z`, run on from one another.
fn ring(b: &Brep, z: f64) -> Vec<EdgeId> {
    let flat: Vec<_> = b
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        .filter(|e| points(b, e.id()).iter().all(|q| (q.z - z).abs() < 1e-9))
        .collect();
    let mut out = vec![flat[0].id()];
    let mut end = flat[0].ends()[1];
    while out.len() < flat.len() {
        let next = flat
            .iter()
            .find(|e| !out.contains(&e.id()) && e.ends().contains(&end))
            .unwrap();
        let [s, t] = next.ends();
        end = if s == end { t } else { s };
        out.push(next.id());
    }
    out
}

/// The edge of `b` whose middle is `at`.
fn edge(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { .. }) && points(b, e.id())[4].distance(at) < 1e-9
        })
        .unwrap()
        .id()
}

fn side<'a>(body: &'a Brep, chain: &'a [EdgeId], order: EndOrder) -> ChainSide<'a> {
    ChainSide {
        body,
        chain,
        order,
        align: None,
        seam: None,
    }
}

fn blend(a: &ChainSide<'_>, b: &ChainSide<'_>, samples: usize) -> Result<Between, BridgeError> {
    with_cx(|cx| blend_between(a, b, [0.0; 2], samples, cx))
}

fn solid(a: &ChainSide<'_>, b: &ChainSide<'_>, out: &Between) -> Brep {
    let s = with_cx(|cx| stitch_blend(a, b, out, Want::Solid, cx)).unwrap();
    let r = with_cx(|cx| scx_check::check(&s, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "{r:?}");
    s
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

/// The point and first two partials of a face's surface at `(u, w)`, read from inside: the
/// point, `S_u`, `S_v`, `S_uu`.
fn jet(f: &BetweenFace, u: f64, w: f64) -> [Vec3; 4] {
    let from = |t: f64| {
        if t >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let j = f
        .blend
        .surface
        .jet::<2>([u, w], [from(u), from(w)])
        .unwrap();
    [(0, 0), (1, 0), (0, 1), (2, 0)].map(|(i, k)| {
        let q = j.get(i, k).unwrap();
        v(q[0], q[1], q[2])
    })
}

fn at(f: &BetweenFace, u: f64, w: f64) -> Point3 {
    let q = jet(f, u, w)[0];
    p(q.x, q.y, q.z)
}

/// Every face's `v = 1` edge is the next one's `v = 0` edge, within the rounding of
/// two evaluations.
fn neighbours_share_their_edges(out: &Between) {
    let n = out.faces.len();
    let pairs = if out.closed { n } else { n - 1 };
    for k in 0..pairs {
        let (f, g) = (&out.faces[k], &out.faces[(k + 1) % n]);
        for i in 0..=16 {
            let u = f64::from(i) / 16.0;
            let gap = at(f, u, 1.0).distance(at(g, u, 0.0));
            assert!(gap < 1e-13, "faces {k} and the next at {u}: {gap}");
        }
    }
}

/// The volume between the lower rim (at 20, half as wide `20`) and the upper (at 40, `12`) of
/// the square loop's blend. With `h = 3u^2 - 2u^3`, a side is `x = 20 - 8h`,
/// `y = (2f - 1) x`, `z = 20 + 20h + c(f)/3 (2u^3 - 3u^2 + u)`, `c` the chord between
/// partners, `c^2 = 464 + 64 (2f - 1)^2`; the flux of `(x, y, 0)/2` through the four sides is
/// `4 int int x^2 z_u du df`, and `int x^2 dh = 784/3`,
/// `int x^2 (6u^2 - 6u + 1) du = 64 * 4/105`.
fn square_skirt() -> f64 {
    let c = 0.5 * 528f64.sqrt() + 464.0 / 16.0 * (8.0 / 464f64.sqrt()).asinh();
    4.0 * (20.0 * 784.0 / 3.0 + c / 3.0 * 256.0 / 105.0)
}

/// SolidCraft's case `tube-unstitch`: boxes 40 x 40 x 20 and 24 x 24 x 20 above it, blended G1
/// between their square rims, the caps there taken off. Four faces meeting in edges at the
/// corners, sewn to one solid of 14 faces; the pin's one face strays 0.33 mm beside the corners
/// and is sewn over that (11 faces).
#[test]
fn two_square_rims_blend_with_a_face_to_each_side() {
    let low = open_at(&boxed(0.0, 0.0, 0.0, 40.0, 20.0), 20.0);
    let high = open_at(&boxed(0.0, 0.0, 40.0, 24.0, 20.0), 40.0);
    let (rl, rh) = (ring(&low, 20.0), ring(&high, 40.0));
    let (sl, sh) = (
        side(&low, &rl, EndOrder::G1),
        side(&high, &rh, EndOrder::G1),
    );
    let out = blend(&sl, &sh, 41).unwrap();
    assert_eq!(out.faces.len(), 4);
    assert!(out.gap.upper() <= zone(), "{:?}", out.gap);
    neighbours_share_their_edges(&out);
    for f in &out.faces {
        assert_eq!(f.ends, [[FaceEnd::Corner; 2]; 2]);
        assert_eq!([f.edges[0].len(), f.edges[1].len()], [1, 1]);
    }
    let s = solid(&sl, &sh, &out);
    assert_eq!(counts(&s), (14, 28, 16));
    let want = 32_000.0 + 11_520.0 + square_skirt();
    assert!((vol(&s) - want).abs() < 1e-5, "{} against {want}", vol(&s));
}

/// SolidCraft's case `solid-loop`: the same between the whole boxes, whose rims each bound two
/// faces. The blend leaves the walls (the tops hold nothing of the way up), and is the same.
#[test]
fn a_solid_s_rim_blends_from_its_walls() {
    let (low, high) = (
        boxed(0.0, 0.0, 0.0, 40.0, 20.0),
        boxed(0.0, 0.0, 40.0, 24.0, 20.0),
    );
    let (rl, rh) = (ring(&low, 20.0), ring(&high, 40.0));
    let out = blend(
        &side(&low, &rl, EndOrder::G1),
        &side(&high, &rh, EndOrder::G1),
        41,
    )
    .unwrap();
    assert_eq!(out.faces.len(), 4);
    for f in &out.faces {
        for i in 0..=8 {
            let w = f64::from(i) / 8.0;
            for u in [0.0, 1.0] {
                let [_, su, ..] = jet(f, u, w);
                assert!(
                    su.z > 0.0 && su.x.abs() + su.y.abs() < 1e-9 * su.z,
                    "{su:?}"
                );
            }
        }
    }
}

/// SolidCraft's case `L-open`: two edges of each rim, one corner. Two faces, each corner's
/// edge straight above the diagonal.
#[test]
fn an_open_chain_with_one_corner_is_two_faces() {
    let (low, high) = (
        boxed(0.0, 0.0, 0.0, 40.0, 20.0),
        boxed(0.0, 0.0, 40.0, 24.0, 20.0),
    );
    let cl = [
        edge(&low, p(0.0, -20.0, 20.0)),
        edge(&low, p(20.0, 0.0, 20.0)),
    ];
    // the second chain given the other way round
    let ch = [
        edge(&high, p(12.0, 0.0, 40.0)),
        edge(&high, p(0.0, -12.0, 40.0)),
    ];
    let out = blend(
        &side(&low, &cl, EndOrder::G1),
        &side(&high, &ch, EndOrder::G1),
        41,
    )
    .unwrap();
    assert!(!out.closed);
    assert_eq!(out.faces.len(), 2);
    assert!(out.gap.upper() <= zone(), "{:?}", out.gap);
    neighbours_share_their_edges(&out);
    let (e, c) = (FaceEnd::ChainEnd, FaceEnd::Corner);
    assert_eq!(out.faces[0].ends, [[e, c]; 2]);
    assert_eq!(out.faces[1].ends, [[c, e]; 2]);
    assert_eq!(out.faces[0].edges, [vec![cl[0]], vec![ch[1]]]);
    assert_eq!(out.faces[1].edges, [vec![cl[1]], vec![ch[0]]]);
    for i in 0..=8 {
        let q = at(&out.faces[0], f64::from(i) / 8.0, 1.0);
        assert!((q.x + q.y).abs() < 1e-12, "{q:?}");
    }
}

/// Two corners of one plane each: the blend from the outside of a box's top down onto the top
/// of a larger box below, along the two edges at a corner. The corner's edge leaves along the
/// mitre, and between it and the edges' far ends every frame lies in the top it leaves, so
/// the blend is flat against both tops all along: its tangent plane at G1, its curvature
/// across too at G2 and G3.
#[test]
fn a_corner_in_one_plane_leaves_along_its_mitre() {
    let (small, large) = (
        boxed(0.0, 0.0, -10.0, 40.0, 10.0),
        boxed(0.0, 0.0, -40.0, 60.0, 20.0),
    );
    let cs = [
        edge(&small, p(0.0, -20.0, 0.0)),
        edge(&small, p(20.0, 0.0, 0.0)),
    ];
    let cl = [
        edge(&large, p(0.0, -30.0, -20.0)),
        edge(&large, p(30.0, 0.0, -20.0)),
    ];
    for order in [EndOrder::G1, EndOrder::G2, EndOrder::G3] {
        let out = blend(&side(&small, &cs, order), &side(&large, &cl, order), 41).unwrap();
        assert_eq!(out.faces.len(), 2, "{order:?}");
        neighbours_share_their_edges(&out);
        let [_, su, ..] = jet(&out.faces[0], 0.0, 1.0);
        let mitre = v(1.0, -1.0, 0.0) * 0.5f64.sqrt();
        assert!(su.cross(mitre).length() < 1e-9 * su.length() && su.dot(mitre) > 0.0);
        for f in &out.faces {
            for i in 0..=40 {
                let w = f64::from(i) / 40.0;
                for u in [0.0, 1.0] {
                    let [_, su, _, suu] = jet(f, u, w);
                    assert!(su.z.abs() < 1e-9 * su.length(), "{order:?} ({u}, {w})");
                    let bent = suu.z.abs() / su.dot(su);
                    assert!(order == EndOrder::G1 || bent < 1e-9, "{order:?}: {bent}");
                }
            }
        }
    }
}

/// The ball of radius `R` about `z = lift`, cut flat at `x = A` and, `up`, at `lift + H`, its
/// part below; otherwise at `lift - H`, its part above.
const R: f64 = 20.0;
const A: f64 = 8.0;
const H: f64 = 6.0;
fn cut_ball(lift: f64, up: bool) -> Brep {
    let ball = sphere(&upright(0.0, 0.0, lift), mm(R), &doc())
        .unwrap()
        .body;
    let z = if up { lift - 30.0 } else { lift - H };
    let keep = block(
        &upright(A - 60.0, -30.0, z),
        [60.0, 60.0, 30.0 + H].map(mm),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&ball, &keep, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// A corner between a sphere and a flat wall: the edge that leaves it follows both, so it is
/// their crossing to the order held, the circle of radius `sqrt(R^2 - A^2)`: its curvature
/// points to the circle's centre. Along the rims the blend repeats the sphere and the wall at
/// every station and between them: the tangent plane, and at G2 and G3 the curvature across
/// (1/R on the sphere, 0 on the wall), read off the finished surface.
#[test]
fn a_corner_between_a_sphere_and_a_wall_follows_their_crossing() {
    let (low, high) = (cut_ball(0.0, true), cut_ball(40.0, false));
    let (rl, rh) = (ring(&low, H), ring(&high, 40.0 - H));
    assert_eq!([rl.len(), rh.len()], [2, 2]);
    for order in [EndOrder::G1, EndOrder::G2, EndOrder::G3] {
        let out = blend(&side(&low, &rl, order), &side(&high, &rh, order), 41).unwrap();
        assert_eq!(out.faces.len(), 2, "{order:?}");
        assert!(out.gap.upper() <= zone(), "{order:?}: {:?}", out.gap);
        neighbours_share_their_edges(&out);
        for f in &out.faces {
            for i in 0..=64 {
                let w = f64::from(i) / 64.0;
                for (u, lift) in [(0.0, 0.0), (1.0, 40.0)] {
                    let [q, su, sv, suu] = jet(f, u, w);
                    let round = (f.edges[0][0] == rl[0]) == is_arc(&low, rl[0]);
                    let n = if round {
                        (q - v(0.0, 0.0, lift)) * (1.0 / R)
                    } else {
                        v(1.0, 0.0, 0.0)
                    };
                    let m = su.cross(sv);
                    let lean = m.cross(n).length() / m.length();
                    assert!(lean < 1e-5, "{order:?} ({u}, {w}): {lean} rad");
                    if order != EndOrder::G1 {
                        let across = suu.dot(n) / su.dot(su);
                        let want = if round { -1.0 / R } else { 0.0 };
                        assert!(
                            (across - want).abs() < 1e-5,
                            "{order:?} ({u}, {w}): {across} against {want}"
                        );
                    }
                }
            }
            // the corner's edge, in the wall's plane and on the sphere: to the centre of
            // their circle
            if order != EndOrder::G1 {
                let [q, su, _, suu] = jet(f, 0.0, 0.0);
                let t = su * (1.0 / su.length());
                let bend = (suu - t * suu.dot(t)) * (1.0 / su.dot(su));
                let centre = v(A, 0.0, 0.0) - q;
                let want = centre * (1.0 / centre.dot(centre));
                assert!((bend - want).length() < 1e-9, "{bend:?} against {want:?}");
            }
        }
    }
}

fn is_arc(b: &Brep, e: EdgeId) -> bool {
    !matches!(curve(b, e).0, Curve::Line(_))
}

/// A cylinder's rim blended to a square one: the square's four corners make four faces, which
/// meet on the round side without a crease. The volume of the skirt is the flux of
/// `(x, y, 0)/2` through one face, eight halves by symmetry, by Simpson's rule on its closed
/// form: partners at one share of a quarter turn and of a side, `P = A + (B - A) h` plus the
/// rise of the two vertical starts.
#[test]
fn a_round_rim_to_a_square_one_is_four_faces() {
    let low = open_at(
        &cylinder(&upright(0.0, 0.0, 0.0), mm(20.0), mm(20.0), &doc())
            .unwrap()
            .body,
        20.0,
    );
    let high = open_at(&boxed(0.0, 0.0, 40.0, 24.0, 20.0), 40.0);
    let (rl, rh) = (ring(&low, 20.0), ring(&high, 40.0));
    let (sl, sh) = (
        side(&low, &rl, EndOrder::G1),
        side(&high, &rh, EndOrder::G1),
    );
    let out = blend(&sl, &sh, 41).unwrap();
    assert_eq!(out.faces.len(), 4);
    assert!(out.gap.upper() <= zone(), "{:?}", out.gap);
    neighbours_share_their_edges(&out);
    for (k, f) in out.faces.iter().enumerate() {
        assert_eq!(f.ends, [[FaceEnd::Smooth; 2], [FaceEnd::Corner; 2]]);
        assert!(f.edges[0].iter().all(|e| rl.contains(e)));
        assert_eq!(f.edges[1].len(), 1);
        // on the round side a quarter from corner to corner, and no crease across the edge
        let q = at(f, 0.0, 0.0);
        assert!((q.x.abs() - q.y.abs()).abs() < 1e-5, "{q:?}");
        let next = &out.faces[(k + 1) % 4];
        let normal = |[_, su, sv, _]: [Vec3; 4]| {
            let n = su.cross(sv);
            n * (1.0 / n.length())
        };
        let turn = normal(jet(f, 0.0, 1.0)).cross(normal(jet(next, 0.0, 0.0)));
        // A cubic within `d` of the rim through stations `h` apart strays between the first two
        // as `t (t - h) (t - 2h) (t - 3h)`, at most `h^4` there and of slope `6 h^3` at the
        // end: `6 d / h` a face.
        let h = 10.0 * PI / f64::from(u32::try_from(f.stations - 1).unwrap());
        assert!(turn.length() < 12.0 * zone() / h, "{turn:?}");
    }
    // the side x = 12, from the angle -pi/4 to pi/4
    let n = 400;
    let simpson = |i: u32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut flux = 0.0;
    for i in 0..=n {
        let f = f64::from(i) / f64::from(n);
        let (s, c) = (PI * (f - 0.5) * 0.5).sin_cos();
        let (a, da) = ((20.0 * c, 20.0 * s), (-10.0 * PI * s, 10.0 * PI * c));
        let (b, db) = ((12.0, 24.0 * f - 12.0), (0.0, 24.0));
        let chord = ((a.0 - b.0).powi(2) + (a.1 - b.1).powi(2) + 400.0).sqrt();
        let dc = ((a.0 - b.0) * (da.0 - db.0) + (a.1 - b.1) * (da.1 - db.1)) / chord;
        for j in 0..=n {
            let u = f64::from(j) / f64::from(n);
            let h = u * u * (3.0 - 2.0 * u);
            let dh = 6.0 * u * (1.0 - u);
            let (r, dr) = (u * (1.0 - u) * (1.0 - 2.0 * u), 6.0 * u * u - 6.0 * u + 1.0);
            let x = a.0 + (b.0 - a.0) * h;
            let y = a.1 + (b.1 - a.1) * h;
            let (xu, yu) = ((b.0 - a.0) * dh, (b.1 - a.1) * dh);
            let (xf, yf) = (da.0 + (db.0 - da.0) * h, da.1 + (db.1 - da.1) * h);
            let (zu, zf) = (20.0 * dh + chord / 3.0 * dr, dc / 3.0 * r);
            // (x, y, 0) . (P_f x P_u)
            flux += simpson(i) * simpson(j) * (x * (yf * zu - zf * yu) + y * (zf * xu - xf * zu));
        }
    }
    let skirt = 4.0 * 0.5 * flux / (9.0 * f64::from(n) * f64::from(n));
    let s = solid(&sl, &sh, &out);
    assert_eq!(s.faces().count(), 11);
    let want = 8000.0 * PI + 11_520.0 + skirt;
    // the boundary may stray by the zone from the rim, over the skirt's area (under 3000)
    let room = 3000.0 * zone();
    assert!((vol(&s) - want).abs() < room, "{} against {want}", vol(&s));
}

/// The same split with a crown, held to G2 and G3: on the round side the blend still repeats the
/// wall (straight up the axis, no bend across) at every station, between them and across the
/// edges where the faces meet, and leaves it equally fast either side of those.
#[test]
fn a_crown_and_a_high_order_hold_across_a_smooth_split() {
    let low = cylinder(&upright(0.0, 0.0, 0.0), mm(20.0), mm(20.0), &doc())
        .unwrap()
        .body;
    let high = boxed(0.0, 0.0, 40.0, 24.0, 20.0);
    let (rl, rh) = (ring(&low, 20.0), ring(&high, 40.0));
    for order in [EndOrder::G2, EndOrder::G3] {
        let (sl, sh) = (side(&low, &rl, order), side(&high, &rh, order));
        let out = with_cx(|cx| blend_between(&sl, &sh, [0.7, 0.2], 41, cx)).unwrap();
        assert_eq!(out.faces.len(), 4);
        neighbours_share_their_edges(&out);
        for (k, f) in out.faces.iter().enumerate() {
            for i in 0..=40 {
                let [_, su, _, suu] = jet(f, 0.0, f64::from(i) / 40.0);
                let off = (su.x.abs() + su.y.abs()) / su.z;
                let bent = (suu.x.abs() + suu.y.abs()) / su.dot(su);
                assert!(off < 1e-9 && bent < 1e-9, "{order:?}: {off} {bent}");
            }
            let [_, su, ..] = jet(f, 0.0, 1.0);
            let [_, next, ..] = jet(&out.faces[(k + 1) % 4], 0.0, 0.0);
            assert!(
                (su - next).length() < 1e-12 * su.length(),
                "{su:?} {next:?}"
            );
        }
    }
}

/// A triangle's rim to a square's: three corners pair in order at the least summed distance,
/// and the fourth stands against a point inside a side of the triangle.
#[test]
fn a_corner_without_a_partner_stands_on_an_edge() {
    let (low, high) = (
        prism(0.0, &[(-20.0, -20.0), (20.0, -20.0), (-20.0, 20.0)]),
        boxed(0.0, 0.0, 40.0, 24.0, 10.0),
    );
    let (rl, rh) = (ring(&low, 10.0), ring(&high, 40.0));
    let out = blend(
        &side(&low, &rl, EndOrder::G1),
        &side(&high, &rh, EndOrder::G1),
        41,
    )
    .unwrap();
    assert_eq!(out.faces.len(), 4);
    assert!(out.gap.upper() <= zone(), "{:?}", out.gap);
    neighbours_share_their_edges(&out);
    let smooth: Vec<_> = (out.faces.iter())
        .filter(|f| f.ends[0][1] == FaceEnd::Smooth)
        .map(|f| (at(f, 0.0, 1.0), at(f, 1.0, 1.0)))
        .collect();
    assert_eq!(smooth.len(), 1);
    // the hypotenuse's middle, against the square's corner over it
    assert!(smooth[0].0.distance(p(0.0, 0.0, 10.0)) < 1e-9, "{smooth:?}");
    assert!(
        smooth[0].1.distance(p(12.0, 12.0, 40.0)) < 1e-12,
        "{smooth:?}"
    );
    // Each rim is left out of its own flat face all round. By the way to the other rim's middle,
    // station by station, the triangle's legs were left back over it.
    let mut legs = 0;
    for f in &out.faces {
        for w in [0.25, 0.5, 0.75] {
            let (low, high) = (at(f, 0.0, w), at(f, 1.0, w));
            let away = if low.x + 20.0 < 1e-6 {
                Vec3::new(-1.0, 0.0, 0.0)
            } else if low.y + 20.0 < 1e-6 {
                Vec3::new(0.0, -1.0, 0.0)
            } else {
                Vec3::new(1.0, 1.0, 0.0) * 0.5_f64.sqrt()
            };
            legs += usize::from(away.x + away.y < 0.0);
            let leaves = jet(f, 0.0, w)[1];
            assert!(
                leaves.dot(away) > 0.5 * leaves.length(),
                "{low:?} {leaves:?}"
            );
            let away = if high.x.abs() > high.y.abs() {
                Vec3::new(high.x.signum(), 0.0, 0.0)
            } else {
                Vec3::new(0.0, high.y.signum(), 0.0)
            };
            let leaves = -jet(f, 1.0, w)[1];
            assert!(
                leaves.dot(away) > 0.5 * leaves.length(),
                "{high:?} {leaves:?}"
            );
        }
    }
    assert_eq!(legs, 6);
}

const fn line(start: Point2, end: Point2) -> Segment {
    Segment::Line { start, end }
}

/// The prism of height 10 over a polygon.
fn prism(z: f64, corners: &[(f64, f64)]) -> Brep {
    let n = corners.len();
    let at = |i: usize| Point2::new(corners[i % n].0, corners[i % n].1);
    let sides = (0..n).map(|i| line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
    extrude(
        &region,
        &upright(0.0, 0.0, z),
        Span::new(mm(0.0), mm(10.0)),
        &doc(),
    )
    .unwrap()
    .body
}

/// A chain along a block's top front edge, down its corner and back along the bottom, which no
/// one face bounds: the blend leaves the first edge along the top and the second along the
/// front, and those two faces meet along the first edge itself. Refused, naming the corner.
#[test]
fn a_corner_whose_faces_meet_along_an_edge_is_refused_by_name() {
    let bar = |x: f64, y: f64| {
        block(&upright(x, y, 0.0), [10.0, 8.0, 6.0].map(mm), &doc())
            .unwrap()
            .body
    };
    let (a, b) = (bar(0.0, 0.0), bar(20.0, 16.0));
    let chain = |b: &Brep, x: f64, y: f64| {
        [
            edge(b, p(x + 5.0, y, 6.0)),
            edge(b, p(x + 10.0, y, 3.0)),
            edge(b, p(x + 10.0, y + 4.0, 0.0)),
        ]
    };
    let (ca, cb) = (chain(&a, 0.0, 0.0), chain(&b, 20.0, 16.0));
    let got = blend(
        &side(&a, &ca, EndOrder::G1),
        &side(&b, &cb, EndOrder::G1),
        25,
    );
    assert_eq!(
        got.unwrap_err(),
        BridgeError::ChainCorner {
            side: 0,
            edges: Some([ca[0], ca[1]]),
            at: p(10.0, 0.0, 6.0),
            fault: CornerFault::NoDirection,
        }
    );
}

/// Rims of tangent lines and arcs turn no corner: one face round the whole ring.
#[test]
fn a_rim_of_tangent_lines_and_arcs_stays_one_face() {
    let slot = |z: f64, r: f64| {
        let q = Point2::new;
        let turn = |centre, start, end| Segment::Arc {
            centre,
            start,
            end,
            sense: Sense::Forward,
        };
        let sides = vec![
            line(q(-10.0, -r), q(10.0, -r)),
            turn(q(10.0, 0.0), q(10.0, -r), q(10.0, r)),
            line(q(10.0, r), q(-10.0, r)),
            turn(q(-10.0, 0.0), q(-10.0, r), q(-10.0, -r)),
        ];
        let region = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
        extrude(
            &region,
            &upright(0.0, 0.0, z),
            Span::new(mm(0.0), mm(10.0)),
            &doc(),
        )
        .unwrap()
        .body
    };
    let (low, high) = (slot(0.0, 10.0), slot(30.0, 7.0));
    let (rl, rh) = (ring(&low, 10.0), ring(&high, 30.0));
    let (a, b) = (
        side(&low, &rl, EndOrder::G1),
        side(&high, &rh, EndOrder::G1),
    );
    let out = blend(&a, &b, 41).unwrap();
    assert_eq!(out.faces.len(), 1);
    let f = &out.faces[0];
    assert_eq!(f.ends, [[FaceEnd::Round; 2]; 2]);
    assert_eq!([f.edges[0].len(), f.edges[1].len()], [4, 4]);
    // Where a line runs into an arc the curvature jumps, so the cubic's gap falls only as the
    // square of the spacing: past the zone at the most stations, said so, and not sewn.
    assert_eq!(out.gap.exceeds(zone()), Some(true), "{:?}", out.gap);
    assert_eq!(
        with_cx(|cx| stitch_blend(&a, &b, &out, Want::Solid, cx)).unwrap_err(),
        BridgeError::GapPastZone {
            gap: out.gap,
            stations: f.stations
        }
    );
}

/// The cylinder's wall of radius 100, `z0` up to `z0 + 40`, as a NURBS sheet or as it is.
fn wall(z0: f64, nurbs: bool) -> Brep {
    let whole = cylinder(&upright(0.0, 0.0, z0), mm(100.0), mm(40.0), &doc()).unwrap();
    if !nurbs {
        return open_at(&open_at(&whole.body, z0), z0 + 40.0);
    }
    // round the wall by arc length, and up it
    let surface = whole.body.face(whole.faces.wall).unwrap().surface().clone();
    let over = Extent2d::from_bounds(0.0, 0.0, 200.0 * PI, 40.0).unwrap();
    let net = surface.to_nurbs(&over).unwrap();
    with_cx(|cx| nurbs_sheet(net, None, cx)).unwrap().body
}

/// A picked start is the picked point's foot on the rim, a station there: rims of radius 100 at
/// 41 stations, picked midway between two (7.85 mm from either), circles and their NURBS
/// twins, one pick turned from the other. From 21 stations, too few to hold the rims within
/// the zone, the count is refined and the start stays.
#[test]
fn a_picked_seam_starts_at_the_picked_point() {
    let on = |angle: f64, r: f64, z: f64| p(r * angle.cos(), r * angle.sin(), z);
    let half = 2.0 * PI / 80.0;
    for (nurbs, samples) in [(false, 41), (true, 41), (false, 21), (true, 21)] {
        let (low, high) = (wall(0.0, nurbs), wall(60.0, nurbs));
        let (rl, rh) = (ring(&low, 40.0), ring(&high, 60.0));
        let (ta, tb) = (5.0 * half, 7.0 * half);
        let mut sl = side(&low, &rl, EndOrder::G1);
        let mut sh = side(&high, &rh, EndOrder::G1);
        // one pick on the rim, one beside it
        sl.seam = Some(on(ta, 100.0, 40.0));
        sh.seam = Some(on(tb, 103.0, 61.0));
        let out = blend(&sl, &sh, samples).unwrap();
        assert_eq!(out.faces.len(), 1);
        let f = &out.faces[0];
        assert!(f.stations >= 41, "{}", f.stations);
        assert!(out.gap.upper() <= zone(), "{nurbs}: {:?}", out.gap);
        for w in [0.0, 1.0] {
            let (a, b) = (at(f, 0.0, w), at(f, 1.0, w));
            assert!(a.distance(on(ta, 100.0, 40.0)) < 1e-9, "{nurbs}: {a:?}");
            assert!(b.distance(on(tb, 100.0, 60.0)) < 1e-9, "{nurbs}: {b:?}");
        }
        // only the first picked: the second starts straight above it, not at its nearest
        // station
        sh.seam = None;
        let out = blend(&sl, &sh, samples).unwrap();
        let b = at(&out.faces[0], 1.0, 0.0);
        assert!(b.distance(on(ta, 100.0, 60.0)) < 1e-5, "{nurbs}: {b:?}");
    }
}

/// With corners a pick says which corner is meant: the second square's next corner picked
/// turns the pairing a quarter round.
#[test]
fn a_pick_beside_a_corner_chooses_the_pairing() {
    let low = open_at(&boxed(0.0, 0.0, 0.0, 40.0, 20.0), 20.0);
    let high = open_at(&boxed(0.0, 0.0, 40.0, 40.0, 20.0), 40.0);
    let (rl, rh) = (ring(&low, 20.0), ring(&high, 40.0));
    let mut sl = side(&low, &rl, EndOrder::G0);
    let mut sh = side(&high, &rh, EndOrder::G0);
    sl.seam = Some(p(19.0, 20.0, 20.0));
    let free = blend(&sl, &sh, 41).unwrap();
    assert!(at(&free.faces[0], 0.0, 0.0).distance(p(20.0, 20.0, 20.0)) < 1e-13);
    assert!(at(&free.faces[0], 1.0, 0.0).distance(p(20.0, 20.0, 40.0)) < 1e-13);
    sh.seam = Some(p(-20.0, 18.0, 40.0));
    let turned = blend(&sl, &sh, 41).unwrap();
    assert_eq!(turned.faces.len(), 4);
    assert!(at(&turned.faces[0], 0.0, 0.0).distance(p(20.0, 20.0, 20.0)) < 1e-13);
    assert!(at(&turned.faces[0], 1.0, 0.0).distance(p(-20.0, 20.0, 40.0)) < 1e-13);
}

/// A blend that starts away from the rims' own vertices still sews to them: two cups of radius
/// 5 joined to one solid, the start picked a quarter round from the seams.
#[test]
fn a_picked_seam_away_from_the_vertices_sews() {
    let cup = |z: f64, open: f64| {
        let c = cylinder(&upright(0.0, 0.0, z), mm(5.0), mm(10.0), &doc()).unwrap();
        open_at(&c.body, open)
    };
    let (low, high) = (cup(0.0, 10.0), cup(16.0, 16.0));
    let (rl, rh) = (ring(&low, 10.0), ring(&high, 16.0));
    let mut sl = side(&low, &rl, EndOrder::G1);
    let mut sh = side(&high, &rh, EndOrder::G1);
    sl.seam = Some(p(0.0, 5.0, 10.0));
    sh.seam = Some(p(0.0, 5.0, 16.0));
    let out = blend(&sl, &sh, 41).unwrap();
    let s = solid(&sl, &sh, &out);
    assert_eq!(s.faces().count(), 5);
    // the cylinder run on through: the walls stray by at most the zone
    let (want, room) = (26.0 * 25.0 * PI, 6.0 * 10.0 * PI * zone());
    assert!((vol(&s) - want).abs() < room, "{} against {want}", vol(&s));
}

/// The prism over a square `size` wide centred on the axis, one of its corners cut off by
/// `leg` along each side, from `z` to `z + 10`.
fn bevelled(z: f64, size: f64, leg: f64) -> Brep {
    let h = 0.5 * size;
    prism(z, &[(-h, -h), (h, -h), (h, h - leg), (h - leg, h), (-h, h)])
}

/// A bevelled prism's rim at height `z` from its bevel on, run on one way or the other.
fn from_bevel(b: &Brep, z: f64, size: f64, leg: f64, backwards: bool) -> Vec<EdgeId> {
    let mut out = ring(b, z);
    let bevel = edge(b, p(0.5 * (size - leg), 0.5 * (size - leg), z));
    let first = out.iter().position(|&e| e == bevel).unwrap();
    out.rotate_left(first);
    if backwards {
        out.reverse();
        out.rotate_right(1);
    }
    out
}

/// How far a face runs along the first (`u = 0`) or the second chain.
fn travelled(f: &BetweenFace, u: f64) -> f64 {
    let on: Vec<_> = (0..=512).map(|i| at(f, u, f64::from(i) / 512.0)).collect();
    on.windows(2).map(|w| w[0].distance(w[1])).sum()
}

/// A square rim 40 wide with a corner cut off by 0.0001 a side, blended to a circle of radius
/// 1: the bevel's share of the circle is about half a zone, so the partners of its two ends
/// are one place on the circle and the face between them has no run there. Refused, naming the
/// place, whichever end the blend starts from (the last cut then stands across the circle's
/// seam from the first), whichever way the square runs and whichever chain comes first.
#[test]
fn a_bevel_with_no_run_on_the_other_rim_is_refused_there() {
    let leg = 1e-4;
    let low = bevelled(0.0, 40.0, leg);
    let high = cylinder(&upright(0.0, 0.0, 30.0), mm(1.0), mm(10.0), &doc())
        .unwrap()
        .body;
    let rh = ring(&high, 30.0);
    let start = points(&high, rh[0])[0];
    let bevel = leg * 2f64.sqrt();
    let run = 2.0 * PI * bevel / (160.0 - 2.0 * leg + bevel);
    assert!(run < zone(), "{run}");
    for backwards in [false, true] {
        let rl = from_bevel(&low, 10.0, 40.0, leg, backwards);
        let ends = points(&low, rl[0]);
        for pick in [ends[0], ends[8]] {
            let mut sl = side(&low, &rl, EndOrder::G0);
            let mut sh = side(&high, &rh, EndOrder::G0);
            sl.seam = Some(pick);
            sh.seam = Some(start);
            for swapped in [false, true] {
                let (a, b) = if swapped { (&sh, &sl) } else { (&sl, &sh) };
                let got = blend(a, b, 41).map(|out| {
                    let on = |u: f64| out.faces.iter().map(|f| travelled(f, u)).sum::<f64>();
                    (out.faces.len(), on(0.0), on(1.0))
                });
                let Err(BridgeError::ShortRun { side, at, length }) = got else {
                    panic!("{backwards} {pick:?} {swapped}: {got:?}");
                };
                assert_eq!(side, usize::from(!swapped));
                assert!(at.distance(start) < zone(), "{at:?}");
                assert!((length.mm() - run).abs() < 1e-9, "{length:?} for {run}");
            }
        }
    }
}

/// The same rims with a bevel three times as long, picked at its middle: its ends' partners
/// stand 0.8 zone either side of the circle's seam vertex. Neither is put on the vertex, as
/// both would be: the bevel's face keeps its own short run and the five cover each rim once.
#[test]
fn partners_either_side_of_a_seam_stay_apart() {
    let leg = 3e-4;
    let low = bevelled(0.0, 40.0, leg);
    let high = cylinder(&upright(0.0, 0.0, 30.0), mm(1.0), mm(10.0), &doc())
        .unwrap()
        .body;
    let rh = ring(&high, 30.0);
    let bevel = leg * 2f64.sqrt();
    let round = 160.0 - 2.0 * leg + bevel;
    let run = 2.0 * PI * bevel / round;
    assert!(zone() < run && run < 2.0 * zone(), "{run}");
    for backwards in [false, true] {
        let rl = from_bevel(&low, 10.0, 40.0, leg, backwards);
        let mut sl = side(&low, &rl, EndOrder::G0);
        let mut sh = side(&high, &rh, EndOrder::G0);
        sl.seam = Some(points(&low, rl[0])[4]);
        sh.seam = Some(points(&high, rh[0])[0]);
        for swapped in [false, true] {
            let (a, b) = if swapped { (&sh, &sl) } else { (&sl, &sh) };
            let (square, circle) = if swapped { (1.0, 0.0) } else { (0.0, 1.0) };
            let out = blend(a, b, 41).unwrap();
            assert_eq!(out.faces.len(), 5);
            neighbours_share_their_edges(&out);
            let on = |u: f64| -> Vec<f64> { out.faces.iter().map(|f| travelled(f, u)).collect() };
            let (s, c) = (on(square), on(circle));
            assert!((s.iter().sum::<f64>() - round).abs() < 1e-6, "{s:?}");
            // chords of a quarter turn in 512 fall short of it by under 1e-6 of it
            assert!((c.iter().sum::<f64>() - 2.0 * PI).abs() < 1e-5, "{c:?}");
            let least = |v: &[f64]| v.iter().copied().fold(f64::INFINITY, f64::min);
            assert!((least(&s) - bevel).abs() < 1e-9, "{s:?}");
            assert!((least(&c) - run).abs() < 1e-9, "{c:?}");
        }
    }
}

/// Five corners against four: the bevel's corner left over stands against its share of the
/// small square's side, within the zone of the corner the bevel's other end pairs with.
/// Refused there, not taken for a whole turn of the small square.
#[test]
fn a_corner_left_over_beside_a_pair_is_refused_there() {
    let leg = 1e-4;
    let low = bevelled(0.0, 40.0, leg);
    let high = boxed(0.0, 0.0, 30.0, 2.0, 10.0);
    let rh = ring(&high, 30.0);
    let bevel = leg * 2f64.sqrt();
    let run = 2.0 * bevel / (bevel + 40.0 - leg);
    assert!(run < zone(), "{run}");
    for backwards in [false, true] {
        let rl = from_bevel(&low, 10.0, 40.0, leg, backwards);
        let sl = side(&low, &rl, EndOrder::G0);
        let sh = side(&high, &rh, EndOrder::G0);
        for swapped in [false, true] {
            let (a, b) = if swapped { (&sh, &sl) } else { (&sl, &sh) };
            let got = blend(a, b, 41).map(|out| out.faces.len());
            let Err(BridgeError::ShortRun { side, at, length }) = got else {
                panic!("{backwards} {swapped}: {got:?}");
            };
            assert_eq!(side, usize::from(!swapped));
            assert!(at.distance(p(1.0, 1.0, 30.0)) < zone(), "{at:?}");
            assert!((length.mm() - run).abs() < 1e-9, "{length:?} for {run}");
        }
    }
}

/// The refusal of [`up_to_a_smaller`].
fn unmet(aligned: bool, settings: &Settings, stop: &Stop) -> BridgeError {
    up_to_a_smaller(aligned, settings, stop).unwrap_err()
}

/// A blend from a square rim up to a smaller one, each side aligned or not.
fn up_to_a_smaller(
    aligned: bool,
    settings: &Settings,
    stop: &Stop,
) -> Result<Between, BridgeError> {
    let low = boxed(0.0, 0.0, 0.0, 40.0, 10.0);
    let high = boxed(0.0, 0.0, 30.0, 24.0, 10.0);
    let (rl, rh) = (ring(&low, 10.0), ring(&high, 30.0));
    let (mut a, mut b) = (
        side(&low, &rl, EndOrder::G0),
        side(&high, &rh, EndOrder::G0),
    );
    if aligned {
        a.align = Some(p(0.0, 0.0, 100.0));
        b.align = Some(p(0.0, 0.0, -100.0));
    }
    let (d, mut scratch) = (doc(), Scratch::new());
    let mut cx = Cx::new(&d, settings, &mut scratch, stop, &NoTrace);
    blend_between(&a, &b, [0.0; 2], 41, &mut cx)
}

/// The pairing of corners stops when asked, and when its budget is spent. The sides are aligned,
/// so no side is chosen before it.
#[test]
fn the_pairing_of_corners_stops_and_keeps_to_its_budget() {
    let stop = Stop::new();
    assert_eq!(
        unmet(true, &Settings::default().with_budget(1), &stop),
        BridgeError::Exhausted(Exhausted { limit: 1 })
    );
    stop.set();
    assert_eq!(
        unmet(true, &Settings::default(), &stop),
        BridgeError::Stopped(Stopped)
    );
}

/// So does choosing the side each chain is left on.
#[test]
fn choosing_the_sides_stops_and_keeps_to_its_budget() {
    let side = |e| BridgeError::Frames(SheetBlendError::Surface(e));
    let stop = Stop::new();
    assert_eq!(
        unmet(false, &Settings::default().with_budget(3), &stop),
        side(SurfaceError::Exhausted(Exhausted { limit: 3 }))
    );
    stop.set();
    assert_eq!(
        unmet(false, &Settings::default(), &stop),
        side(SurfaceError::Stopped)
    );
}

/// The two sides are paid from one budget: what pays for either alone does not for both.
#[test]
fn the_two_sides_are_chosen_from_one_budget() {
    let (low, high) = (
        boxed(0.0, 0.0, 0.0, 40.0, 10.0),
        boxed(0.0, 0.0, 30.0, 24.0, 10.0),
    );
    let cost = |b: &Brep, z: f64, up: f64| {
        let mut spent = Budget::unlimited();
        ChainLine::new(
            b,
            &ring(b, z),
            true,
            Vec3::new(0.0, 0.0, up),
            Leave::Across,
            MIN_IN_PLANE,
            EndOrder::G0,
            doc().resolution(),
            &mut spent,
            &Stop::new(),
        )
        .unwrap();
        spent.used()
    };
    let (a, b) = (cost(&low, 10.0, 1.0), cost(&high, 30.0, -1.0));
    let got = |limit| {
        let settings = Settings::default().with_budget(limit);
        up_to_a_smaller(false, &settings, &Stop::new()).map(|out| out.faces.len())
    };
    for limit in [a.max(b), a + b - 1] {
        let out = SurfaceError::Exhausted(Exhausted { limit });
        let want = BridgeError::Frames(SheetBlendError::Surface(out));
        assert_eq!(got(limit), Err(want), "{a} {b}");
    }
    assert_eq!(got(a + b), Ok(4), "{a} {b}");
}

/// The flat sheet between the radii `r[0]` and `r[1]` about z, `half` radians to either side of
/// x, at height `z`.
fn sector(r: [f64; 2], half: f64, z: f64) -> Brep {
    let at = |r: f64, a: f64| Point2::new(r * a.cos(), r * a.sin());
    let o = Point2::new(0.0, 0.0);
    let line = |start, end| Segment::Line { start, end };
    let region = Region::new(
        vec![
            line(at(r[0], -half), at(r[1], -half)),
            Segment::arc(o, at(r[1], -half), at(r[1], half), Sense::Forward),
            line(at(r[1], half), at(r[0], half)),
            Segment::arc(o, at(r[0], half), at(r[0], -half), Sense::Reversed),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let plane = scx_surface::Plane::new(upright(0.0, 0.0, z));
    with_cx(|cx| scx_make::face(&plane.into(), &scx_make::Bound::Region(region), cx))
        .unwrap()
        .body
}

/// Two flat sheets in one plane, the outer rim of one and the inner rim of the other round the
/// same centre: the blend is the flat ring between them, also where the rims run more than half
/// way round and their ends leave the sheets away from the other rim's middle.
#[test]
fn a_blend_of_rims_past_half_a_turn_leaves_its_sheets_outward_all_the_way() {
    for degrees in [60.0_f64, 100.0, 150.0] {
        let half = degrees.to_radians();
        let (a, b) = (
            sector([10.0, 20.0], half, 0.0),
            sector([40.0, 50.0], half, 0.0),
        );
        let ea = [edge(&a, p(20.0, 0.0, 0.0))];
        let eb = [edge(&b, p(40.0, 0.0, 0.0))];
        let (sa, sb) = (side(&a, &ea, EndOrder::G1), side(&b, &eb, EndOrder::G1));
        let out = blend(&sa, &sb, 41).unwrap();
        for (i, k) in (0..=40).flat_map(|i| (0..=40).map(move |k| (i, k))) {
            let q = jet(&out.faces[0], f64::from(i) / 40.0, f64::from(k) / 40.0)[0];
            let r = q.x.hypot(q.y);
            assert!(
                (20.0 - zone()..=40.0 + zone()).contains(&r) && q.z.abs() < 1e-9,
                "{degrees}: {q:?}, {r} from the centre"
            );
        }
    }
}

/// A whole round rim blended to one beside it and higher up leaves its flat disc outward all
/// round, also on the side away from the other.
#[test]
fn a_blend_of_a_whole_rim_leaves_its_disc_outward_all_round() {
    let disc = |x: f64, z: f64| {
        let rim = Segment::circle(Point2::new(0.0, 0.0), 10.0, Sense::Forward);
        let region = Region::new(vec![rim], vec![], doc().resolution()).unwrap();
        let plane = scx_surface::Plane::new(upright(x, 0.0, z));
        with_cx(|cx| scx_make::face(&plane.into(), &scx_make::Bound::Region(region), cx))
            .unwrap()
            .body
    };
    let (a, b) = (disc(0.0, 0.0), disc(30.0, 10.0));
    let (ea, eb) = (ring(&a, 0.0), ring(&b, 10.0));
    let (sa, sb) = (side(&a, &ea, EndOrder::G1), side(&b, &eb, EndOrder::G1));
    let out = blend(&sa, &sb, 41).unwrap();
    for f in &out.faces {
        for i in 0..=80 {
            let [q, su, ..] = jet(f, 0.0, f64::from(i) / 80.0);
            assert!(q.x * su.x + q.y * su.y > 0.0, "{q:?} leaves along {su:?}");
        }
    }
}

/// The flat sheet inside `outer` and round `holes` at height `z`.
fn flat(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, z: f64) -> Brep {
    let region = Region::new(outer, holes, doc().resolution()).unwrap();
    let plane = scx_surface::Plane::new(upright(0.0, 0.0, z));
    with_cx(|cx| scx_make::face(&plane.into(), &scx_make::Bound::Region(region), cx))
        .unwrap()
        .body
}

fn round(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

/// The blend from the outer edge (radius 40) of a flat ring to the closed line `far` at height
/// 20, checked: the ring's edge is left outward all round, the sheet flat to the ring on one side
/// there and, held G2, straight across it as the ring is, and no point of the sheet comes inside
/// the edge (`far` runs outside it). Every face passes the full check.
fn from_a_ring(far: Vec<Segment>, order: EndOrder, faces: usize) -> Between {
    let near = flat(round(40.0), vec![round(25.0)], 0.0);
    let far = flat(far, vec![], 20.0);
    let ea = [edge(&near, p(-40.0, 0.0, 0.0))];
    let eb = ring(&far, 20.0);
    let (sa, sb) = (side(&near, &ea, order), side(&far, &eb, EndOrder::G0));
    let out = blend(&sa, &sb, 41).unwrap();
    assert_eq!(out.faces.len(), faces);
    let mut up = Vec::new();
    let mut bend = 0.0_f64;
    for f in &out.faces {
        for (i, k) in (0..=48).flat_map(|i| (0..=96).map(move |k| (i, k))) {
            let [q, su, sv, suu] = jet(f, f64::from(i) / 48.0, f64::from(k) / 96.0);
            assert!(q.x.hypot(q.y) > 40.0 - zone(), "{order:?}: {q:?}");
            if i == 0 {
                assert!(q.x * su.x + q.y * su.y > 0.0, "{q:?} leaves along {su:?}");
                let n = Vec3::from(su.cross(sv).normalized().unwrap());
                up.push(n.z);
                bend = bend.max(n.dot(suu).abs() / su.dot(su));
            }
        }
    }
    if order != EndOrder::G0 {
        assert!(up.iter().all(|z| z * up[0] > 1.0 - 1e-6), "{order:?}");
        assert_eq!(bend <= 1e-6, order == EndOrder::G2, "{order:?}: {bend}");
    }
    let clean = |b: &Brep| {
        let full = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
        assert!(full.is_clean(), "{order:?}: {full:?}");
    };
    for f in &out.faces {
        clean(&f.blend.made.as_ref().unwrap().body);
    }
    // Sewn to both sheets too where that is quick: a cubic of many spans takes a minute to sew.
    if faces == 6 && order == EndOrder::G2 {
        clean(&with_cx(|cx| stitch_blend(&sa, &sb, &out, Want::Sheets, cx)).unwrap());
    }
    out
}

/// A flat ring's round edge blended to a closed curve whose middle is off to one side: the sheet
/// leaves the ring outward all round, where it folded back over it on the far side (PF11492).
#[test]
fn a_ring_s_edge_blends_outward_to_a_closed_curve_off_to_one_side() {
    let through = [[0.0, 60.0], [65.0, 5.0], [5.0, -70.0], [-60.0, -5.0]];
    let aside = [[70.0, 10.0], [20.0, 65.0], [-50.0, 5.0], [10.0, -55.0]];
    for q in [through, aside] {
        let q: Vec<Point2> = (0..=4)
            .map(|i| Point2::new(q[i % 4][0], q[i % 4][1]))
            .collect();
        let pieces =
            scx_planar::spline::fit_beziers(&q, scx_planar::spline::Closure::Closed).unwrap();
        // one smooth curve in four pieces
        let far: Vec<Segment> = pieces
            .iter()
            .map(|&[start, c1, c2, end]| Segment::Cubic { start, c1, c2, end })
            .collect();
        for order in [EndOrder::G1, EndOrder::G2] {
            from_a_ring(far.clone(), order, 1);
        }
    }
}

/// A hexagon, an ellipse and a circle right above the ring: the way to the other middle lies
/// square to the ring, which has one side to leave on all the same.
#[test]
fn a_ring_s_edge_blends_to_a_closed_line_right_above() {
    let at = |i: i32| {
        let a = f64::from(i) * 60.0_f64.to_radians();
        Point2::new(70.0 * a.cos(), 70.0 * a.sin())
    };
    let hexagon: Vec<Segment> = (0..6).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let half = |x: f64| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Point2::new(80.0, 0.0) - Point2::new(0.0, 0.0),
        ratio: 50.0 / 80.0,
        start: Point2::new(x, 0.0),
        end: Point2::new(-x, 0.0),
        sense: Sense::Forward,
    };
    for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2] {
        from_a_ring(hexagon.clone(), order, 6);
        from_a_ring(vec![half(80.0), half(-80.0)], order, 1);
        let cone = from_a_ring(round(70.0), order, 1);
        // Turned about z: every row of the sheet is a circle at one height.
        for i in 0..=8 {
            let row: Vec<Vec3> = (0..=24)
                .map(|k| jet(&cone.faces[0], f64::from(i) / 8.0, f64::from(k) / 24.0)[0])
                .collect();
            for q in &row {
                let off = (q.x.hypot(q.y) - row[0].x.hypot(row[0].y)).hypot(q.z - row[0].z);
                assert!(off <= zone(), "{order:?}: {off}");
            }
        }
        if order == EndOrder::G0 {
            // The cone's frustum from 40 to 70 over 20: pi (40 + 70) sqrt(30^2 + 20^2).
            let want = PI * 110.0 * 1300.0_f64.sqrt();
            let got = area_of(&cone.faces[0].blend.made.as_ref().unwrap().body);
            assert!((got - want).abs() <= 1e-6 * want, "{got} for {want}");
        }
    }
}
