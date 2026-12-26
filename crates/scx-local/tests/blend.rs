// Written for solidcorex. Apache-2.0.
//! `blend::identify` and `blend::remove` (research 78 LO6) on extruded and revolved bodies,
//! held to closed-form volumes. Round trips through `scx_blend::blend` are in scx-blend's
//! tests (this crate sits below it).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, plain, with_cx};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::blend::{
    FilletChain, Identified, NotAFillet, Recognised, RoundKind, identify, remove,
};
use scx_make::{Span, Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn ident(b: &Brep, f: FaceId) -> Recognised<FilletChain> {
    with_cx(|cx| identify(b, f, cx)).unwrap()
}

fn found(b: &Brep, f: FaceId) -> FilletChain {
    match ident(b, f) {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("face {f:?} not a fillet: {why:?}"),
    }
}

fn why(b: &Brep, f: FaceId) -> NotAFillet {
    match ident(b, f) {
        Recognised::Found(c) => panic!("face {f:?} read as a fillet: {c:?}"),
        Recognised::NotRecognised { why } => why,
    }
}

/// Removes `chains`, holds the result to `want`, a solid and the same bytes on a second run.
fn removed(b: &Brep, chains: &[FilletChain], want: f64) -> Brep {
    let done = with_cx(|cx| remove(b, chains, cx)).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = with_cx(|cx| remove(b, chains, cx)).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(
    segs: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    h: f64,
) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let region = Region::new(segs, holes, doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

/// The 10 mm cube with its vertical edge at `(10, 10)` rounded at `r`; the round is wall 2.
fn rounded_cube(r: f64) -> scx_make::Made<scx_make::ExtrudeFaces> {
    extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 10.0 - r)),
            Segment::arc(
                p(10.0 - r, 10.0 - r),
                p(10.0, 10.0 - r),
                p(10.0 - r, 10.0),
                Sense::Forward,
            ),
            Segment::line(p(10.0 - r, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
        10.0,
    )
}

#[test]
fn a_cube_edge_round_is_one_open_chain_and_removing_it_restores_the_cube() {
    let m = rounded_cube(2.0);
    let round = m.faces.walls[0][2];
    let chain = found(&m.body, round);
    assert_eq!(chain.faces(), &[round]);
    assert_eq!(chain.kinds(), &[RoundKind::Cylinder]);
    assert!(!chain.closed());
    // Two planes: BL4's line class certifies the round (research 80 BL19).
    assert_eq!(chain.how(), Identified::Certified);
    let cube = removed(&m.body, &[chain], 1000.0);
    assert_eq!(counts(&cube), [6, 12, 8]);
}

#[test]
fn planes_are_not_fillets() {
    let m = rounded_cube(2.0);
    for f in [
        m.faces.start,
        m.faces.end,
        m.faces.walls[0][0],
        m.faces.walls[0][3],
    ] {
        assert_eq!(why(&m.body, f), NotAFillet::Kind);
    }
}

#[test]
fn a_concave_round_in_an_l_is_removed_back_to_the_sharp_l() {
    // The L of 10 x 10 less the 6 x 6 square at (4, 4), its inner corner rounded at 1.
    let r = 1.0;
    let m = extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 4.0)),
            Segment::line(p(10.0, 4.0), p(4.0 + r, 4.0)),
            Segment::arc(
                p(4.0 + r, 4.0 + r),
                p(4.0 + r, 4.0),
                p(4.0, 4.0 + r),
                Sense::Reversed,
            ),
            Segment::line(p(4.0, 4.0 + r), p(4.0, 10.0)),
            Segment::line(p(4.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
        5.0,
    );
    let round = m.faces.walls[0][3];
    let chain = found(&m.body, round);
    assert_eq!(chain.faces(), &[round]);
    assert!(!chain.closed());
    removed(&m.body, &[chain], 64.0 * 5.0);
}

#[test]
fn a_slot_end_is_a_full_round_not_a_fillet() {
    // The 10 x 4 slot: two half discs of radius 2 joined by lines.
    let m = extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(10.0, 2.0), p(10.0, 0.0), p(10.0, 4.0), Sense::Forward),
            Segment::line(p(10.0, 4.0), p(0.0, 4.0)),
            Segment::arc(p(0.0, 2.0), p(0.0, 4.0), p(0.0, 0.0), Sense::Forward),
        ],
        vec![],
        3.0,
    );
    for f in [m.faces.walls[0][1], m.faces.walls[0][3]] {
        assert!(
            matches!(why(&m.body, f), NotAFillet::FullRound { .. }),
            "{f:?}"
        );
    }
}

#[test]
fn a_round_hole_wall_is_not_a_fillet() {
    let n = 4;
    let ring: Vec<Segment> = (0..n)
        .map(|k| {
            let a = |k: usize| 2.0 * PI * k as f64 / n as f64;
            let at = |t: f64| {
                p(
                    5.0 + 2.0 * scx_num::fmath::cos(t),
                    5.0 + 2.0 * scx_num::fmath::sin(t),
                )
            };
            Segment::arc(p(5.0, 5.0), at(a(k)), at(a(k + 1)), Sense::Forward)
        })
        .collect();
    let m = extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
            Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![ring],
        3.0,
    );
    for &f in &m.faces.walls[1] {
        // Its edges along the axis join quarters of one cylinder: none is a rail.
        assert_eq!(why(&m.body, f), NotAFillet::NoRails);
    }
    // Turned about an oblique axis, each quarter's cylinder is written on its own turned
    // frame; read over the faces' boxes they are still one cylinder (PF1015).
    let turn = scx_num::math::Affine::rotation(
        Point3::new(3.0, -2.0, 1.5),
        Vec3::new(1.0, 2.0, -0.7),
        0.937,
    )
    .unwrap();
    let doc = scx_brep::Document::default();
    let mut d = m.body.edit();
    d.transform(&turn, &doc).unwrap();
    let turned = d.finish(&doc).unwrap().0;
    for &f in &m.faces.walls[1] {
        assert_eq!(why(&turned, f), NotAFillet::NoRails);
    }
}

/// The revolve's frame: its region's `y` (the axis) along the world's z.
fn upright() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn wall(w: &Wall) -> FaceId {
    match w {
        Wall::Face(f) => *f,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_boss_base_torus_is_a_closed_ring_and_removing_it_restores_the_sharp_boss() {
    // A disc of radius 10 and height 2, a boss of radius 3 to height 6, the base rounded at 1.
    let region = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 2.0)),
            Segment::line(p(10.0, 2.0), p(4.0, 2.0)),
            Segment::arc(p(4.0, 3.0), p(4.0, 2.0), p(3.0, 3.0), Sense::Reversed),
            Segment::line(p(3.0, 3.0), p(3.0, 6.0)),
            Segment::line(p(3.0, 6.0), p(0.0, 6.0)),
            Segment::line(p(0.0, 6.0), p(0.0, 0.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &upright(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let torus = wall(&m.faces.walls[0][3]);
    let chain = found(&m.body, torus);
    assert_eq!(chain.faces(), &[torus]);
    assert_eq!(chain.kinds(), &[RoundKind::Torus]);
    assert!(chain.closed());
    let cyl = wall(&m.faces.walls[0][4]);
    assert!(!matches!(ident(&m.body, cyl), Recognised::Found(_)));
    // Removed: the boss stands sharp on the disc.
    let back = removed(&m.body, &[chain], 200.0 * PI + 36.0 * PI);
    assert_eq!(back.faces().len(), 5);
}

/// The round of radius `r` at the corner `b` of the path `a -> b -> c` (a line each way):
/// its tangent points, centre and the arc's sense. The tangent points are `r / tan(t / 2)`
/// from `b`, `t` the angle between the lines at `b`; the centre `r / sin(t / 2)` along the
/// bisector.
fn corner(a: Point2, b: Point2, c: Point2, r: f64) -> [Segment; 1] {
    let u1 = (a - b) * (1.0 / (a - b).length());
    let u2 = (c - b) * (1.0 / (c - b).length());
    // Half-angle forms of cos t = u1.u2 and sin t = |u1 x u2|, without libm.
    let (cos, sin) = (u1.dot(u2), (u1.x * u2.y - u1.y * u2.x).abs());
    let tan_half = sin / (1.0 + cos);
    let sin_half = ((1.0 - cos) / 2.0).sqrt();
    let (t1, t2) = (b + u1 * (r / tan_half), b + u2 * (r / tan_half));
    let bis = u1 + u2;
    let centre = b + bis * (r / sin_half / bis.length());
    let (d1, d2) = (t1 - centre, t2 - centre);
    let sense = if d1.x * d2.y - d1.y * d2.x > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    [Segment::arc(centre, t1, t2, sense)]
}

/// Revolves the closed profile `segs` (in `(rho, z)`) about the world's z; the face of
/// segment `ring` is the round. Identifies it as one closed ring of one certified torus and
/// removes it back to `sharp` (the closed-form volume without the round).
fn ring_case(segs: Vec<Segment>, ring: usize, sharp: f64) {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let m = scx_make::revolve(
        &region,
        &upright(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let torus = wall(&m.faces.walls[0][ring]);
    let chain = found(&m.body, torus);
    assert_eq!(chain.faces(), &[torus]);
    assert_eq!(chain.kinds(), &[RoundKind::Torus]);
    assert!(chain.closed());
    assert_eq!(chain.how(), Identified::Certified);
    let def = chain.definitions()[0].as_ref().unwrap();
    let exact = def.exact().unwrap().surface();
    let face = m.body.face(torus).unwrap().surface().clone();
    let (scx_surface::Surface::Torus(x), scx_surface::Surface::Torus(y)) = (&exact, &face) else {
        panic!("{exact:?}");
    };
    close(x.minor().mm(), y.minor().mm());
    close(x.major().mm(), y.major().mm());
    let back = removed(&m.body, &[chain], sharp);
    assert_eq!(back.faces().len(), m.body.faces().len() - 1);
}

#[test]
fn a_ring_between_a_post_and_a_frustum_is_removed_back_to_the_sharp_join() {
    // A post of radius 5 to height 6, a frustum 5 -> 2 over 4; sharp, 25*6 pi + 4/3 (25 +
    // 10 + 4) pi = 202 pi.
    for r in [0.5, 1.0] {
        let (a, b, c) = (p(5.0, 0.0), p(5.0, 6.0), p(2.0, 10.0));
        let [arc] = corner(a, b, c, r);
        let (t1, t2) = (arc.start(), arc.end());
        let segs = vec![
            Segment::line(p(0.0, 0.0), a),
            Segment::line(a, t1),
            arc,
            Segment::line(t2, c),
            Segment::line(c, p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ];
        ring_case(segs, 2, 202.0 * PI);
    }
}

#[test]
fn a_ring_between_two_frustums_is_removed_back_to_the_sharp_join() {
    // Frustums 3 -> 5 and 5 -> 2, each 4 high: 4/3 (9 + 15 + 25) pi + 4/3 (25 + 10 + 4) pi
    // = 352 pi / 3.
    let (a, b, c) = (p(3.0, 0.0), p(5.0, 4.0), p(2.0, 8.0));
    let [arc] = corner(a, b, c, 1.0);
    let (t1, t2) = (arc.start(), arc.end());
    let segs = vec![
        Segment::line(p(0.0, 0.0), a),
        Segment::line(a, t1),
        arc,
        Segment::line(t2, c),
        Segment::line(c, p(0.0, 8.0)),
        Segment::line(p(0.0, 8.0), p(0.0, 0.0)),
    ];
    ring_case(segs, 2, 352.0 * PI / 3.0);
}

#[test]
fn a_ring_between_a_post_and_its_spherical_cap_is_removed_back_to_the_sharp_join() {
    // A post of radius 4 to height 6 capped by the sphere of radius 5 about (0, 3), which
    // meets it at height 6 and tops out at 8: 16*6 pi + pi 2^2 (15 - 2) / 3 = 340 pi / 3.
    // The round of radius r: its centre r inside the post and 5 - r from the sphere's,
    // at height 3 + sqrt(9 - 2r).
    let r = 1.0_f64;
    let o = p(0.0, 3.0);
    let centre = p(4.0 - r, 3.0 + (9.0 - 2.0 * r).sqrt());
    let on_post = p(4.0, centre.y);
    let d = centre - o;
    let on_cap = o + d * (5.0 / d.length());
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::line(p(4.0, 0.0), on_post),
        Segment::arc(centre, on_post, on_cap, Sense::Forward),
        Segment::arc(o, on_cap, p(0.0, 8.0), Sense::Forward),
        Segment::line(p(0.0, 8.0), p(0.0, 0.0)),
    ];
    ring_case(segs, 2, 340.0 * PI / 3.0);
}

#[test]
fn a_concave_ring_between_a_plate_and_a_ball_is_removed_back_to_the_sharp_join() {
    // A plate of radius 8 from -2 to 0 and the ball of radius 3 about (0, 1), meeting it at
    // radius sqrt 8: 64*2 pi + pi 4^2 (9 - 4) / 3 = 464 pi / 3. The round of radius 1: its
    // centre 1 above the plate and 4 from the ball's, at (4, 1).
    let o = p(0.0, 1.0);
    let centre = p(4.0, 1.0);
    let on_cap = o + (centre - o) * (3.0 / 4.0);
    let segs = vec![
        Segment::line(p(0.0, -2.0), p(8.0, -2.0)),
        Segment::line(p(8.0, -2.0), p(8.0, 0.0)),
        Segment::line(p(8.0, 0.0), p(4.0, 0.0)),
        Segment::arc(centre, p(4.0, 0.0), on_cap, Sense::Reversed),
        Segment::arc(o, on_cap, p(0.0, 4.0), Sense::Forward),
        Segment::line(p(0.0, 4.0), p(0.0, -2.0)),
    ];
    ring_case(segs, 3, 464.0 * PI / 3.0);
}

#[test]
fn a_lone_nurbs_round_has_no_rails() {
    // The cube's round, its surface as the exact rational NURBS, as a sheet: the pin's
    // sampled test reads a NURBS round only between the two faces it is tangent to, and a
    // lone face has none.
    let m = rounded_cube(2.0);
    let round = m.faces.walls[0][2];
    let scx_surface::Surface::Cylinder(c) = m.body.face(round).unwrap().surface() else {
        panic!()
    };
    let over =
        scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, core::f64::consts::FRAC_PI_2, 10.0)
            .unwrap();
    let net = scx_surface::Surface::Nurbs(std::sync::Arc::new(c.to_nurbs(&over).unwrap()));
    let sheet = scx_make::face(
        &net,
        &scx_make::Bound::Box(over),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(why(&sheet.body, sheet.faces), NotAFillet::NoRails);
    // An incomplete reading is distinct from the completed negative
    // above. A caller must not use it to decide where a chain ends.
    let short = identify(
        &sheet.body,
        sheet.faces,
        &mut PlainCx::with_budget(0).cx(&doc()),
    );
    let err = short.unwrap_err();
    assert_eq!(
        err,
        scx_local::LocalError::RailProjectionExhausted(sheet.faces)
    );
    assert_eq!(err.kind(), scx_num::error::ErrorKind::Exhausted);
}

#[test]
fn adjacent_spheres_are_not_each_others_rounds() {
    use scx_boolean::{BooleanOp, boolean};

    let sphere = |z| {
        let frame = Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap();
        with_cx(|cx| scx_make::sphere(&frame, mm(5.), cx))
            .unwrap()
            .body
    };
    let (a, b) = (sphere(0.), sphere(4.));
    for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
        let solid = with_cx(|cx| boolean(&a, &b, op, cx)).unwrap().body;
        assert_eq!(solid.faces().len(), 2);
        for f in solid.faces() {
            let NotAFillet::BallOffRound { edge } = why(&solid, f.id()) else {
                panic!("a sphere on the far side is not a round");
            };
            assert!(solid.edge(edge).unwrap().fins().any(|g| g.face != f.id()));
        }
    }
}

/// Three balls that overlap, each beside the other two, and a post's cap of two spheres, the
/// first beside the rim's round: every face gets an answer, the round is still found, and a
/// sphere beside a sphere is no ball round.
#[test]
fn spheres_beside_spheres_and_a_round_are_each_answered() {
    use scx_boolean::{BooleanOp, boolean};

    let ball = |x, y| {
        let frame = Frame::new(Point3::new(x, y, 0.), Vec3::Z, Vec3::X).unwrap();
        with_cx(|cx| scx_make::sphere(&frame, mm(5.), cx))
            .unwrap()
            .body
    };
    let join = |a: &Brep, b: &Brep| with_cx(|cx| boolean(a, b, BooleanOp::Union, cx)).unwrap();
    let two = join(&ball(0., 0.), &ball(6., 0.)).body;
    let three = join(&two, &ball(3., 5.)).body;
    assert_eq!(three.faces().len(), 3);
    for f in three.faces() {
        assert!(matches!(
            why(&three, f.id()),
            NotAFillet::BallOffRound { .. }
        ));
    }

    // The capped post of `a_ring_between_a_post_and_its_spherical_cap_...`, a tighter sphere on
    // its cap.
    let o = p(0.0, 3.0);
    let centre = p(3.0, 3.0 + 7.0_f64.sqrt());
    let on_cap = o + (centre - o) * (5.0 / 4.0);
    let (split, o2) = (p(1.4, 7.8), p(0.0, 5.0));
    let top = p(0.0, 5.0 + (split - o2).length());
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::line(p(4.0, 0.0), p(4.0, centre.y)),
        Segment::arc(centre, p(4.0, centre.y), on_cap, Sense::Forward),
        Segment::arc(o, on_cap, split, Sense::Forward),
        Segment::arc(o2, split, top, Sense::Forward),
        Segment::line(top, p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let post = scx_make::revolve(
        &region,
        &upright(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let face = |i: usize| wall(&post.faces.walls[0][i]);
    for cap in [face(3), face(4)] {
        assert!(matches!(
            why(&post.body, cap),
            NotAFillet::BallOffRound { .. }
        ));
    }
    assert_eq!(found(&post.body, face(2)).faces(), &[face(2)]);
}
