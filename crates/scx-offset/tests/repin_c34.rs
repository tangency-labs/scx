// Written for solidcorex. Apache-2.0.
//! Shapes the pin builds from d3f0f86edc on and this kernel built before, held to their closed
//! forms: solidcore #38199, #40371 (shells), #40852, #39042, #40919 (Booleans) and #39689 (a
//! round along the foot of a drilled wall).
//!
//! The pin took #39042 out again at e1f9a0303d. Its cone tips stay: the forms are the truth.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, block, cylinder, extrude, revolve, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn slab(o: [f64; 3], size: [f64; 3]) -> Brep {
    block(
        &up(o),
        size.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn rod(f: &Frame, r: f64, h: f64) -> Brep {
    cylinder(
        f,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    boolean(a, b, o, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn region(corners: &[[f64; 2]]) -> Region {
    let next = corners.iter().cycle().skip(1);
    let p = |[x, y]: [f64; 2]| Point2::new(x, y);
    let sides = corners
        .iter()
        .zip(next)
        .map(|(&a, &b)| Segment::line(p(a), p(b)))
        .collect();
    Region::new(sides, vec![], Document::default().resolution()).unwrap()
}

fn size(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is a sound solid of `faces` faces, its Full check without a finding, and `want` in volume,
/// within `within`.
fn holds(name: &str, b: &Brep, faces: usize, want: f64, within: f64) {
    let doc = Document::default();
    let report = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
    assert!(report.is_clean(), "{name}: {report:?}");
    assert_eq!(b.faces().len(), faces, "{name}");
    let got = size(b);
    assert!((got - want).abs() <= within, "{name}: {got} for {want}");
}

/// The mean of `f` over `-pi / 2` to `pi / 2` times `pi`: the midpoint rule, 40000 steps.
fn half_turn(f: impl Fn(f64) -> f64) -> f64 {
    let n = 40_000;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| f(-0.5 * PI + step * (f64::from(i) + 0.5)))
        .sum::<f64>()
        * step
}

/// #38199: a plate with a hole lying along it that dips through the bottom, and a wider upright
/// hole across it, shelled open at that bottom. The cavity is the same shape, each wall 1.68 in.
#[test]
fn a_plate_whose_lying_hole_dips_through_the_open_bottom_shells() {
    let left = |g: f64| {
        let (r, u, top) = (2.72 + g, 3.35 + g, 20.0 - g);
        let (l, w) = (60.0 - 2.0 * g, 44.0 - 2.0 * g);
        let lying = half_turn(|t| {
            let (y, h) = (0.79 + r * fmath::sin(t), r * fmath::cos(t));
            (h + h.min(4.3294)) * (l - 2.0 * (u * u - (y - 0.18) * (y - 0.18)).sqrt()) * h
        });
        (l * w - PI * u * u) * top - lying
    };
    for seam in [0.6131_f64, 1.5 * PI] {
        let plate = slab([-30.0, -22.0, 0.0], [60.0, 44.0, 20.0]);
        let lying = frame([-31.0, 0.79, 4.3294], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let plate = op(&plate, &rod(&lying, 2.72, 62.0), BooleanOp::Subtract);
        let x = [fmath::cos(seam), fmath::sin(seam), 0.0];
        let upright = frame([2.15, 0.18, -1.0], [0.0, 0.0, 1.0], x);
        let plate = op(&plate, &rod(&upright, 3.35, 40.0), BooleanOp::Subtract);
        let open = bottoms(&plate);
        let doc = Document::default();
        let made = shell(
            &plate,
            &open,
            mm(-1.68),
            Join::Extend,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        holds("shell", &made, 17, left(0.0) - left(1.68), 1e-4);
    }
}

/// The faces all of whose edges lie in `z = 0`.
fn bottoms(b: &Brep) -> Vec<FaceId> {
    let low = |f: FaceId| {
        b.edges()
            .filter(|e| e.fins().any(|x| x.face == f))
            .all(|e| on_edge(b, e.id(), |p| p.z.abs() < 1e-9))
    };
    b.faces()
        .map(scx_brep::Face::id)
        .filter(|&f| low(f))
        .collect()
}

/// Whether `on` holds at five points of the edge.
fn on_edge(b: &Brep, e: EdgeId, on: impl Fn(Point3) -> bool) -> bool {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return false;
    };
    let (from, long) = (interval.min(), interval.max() - interval.min());
    (0..=4).all(|k| on(curve.point(from + long * f64::from(k) / 4.0)))
}

/// #40371: a round post of radius 4 at a block's side, tangent to it or 5e-6 proud, 2 past the
/// block at the top, shelled 0.5 closed and open at the bottom. The post's part above the block
/// adds a ring's wall; the 5e-6 changes the volume by under 1e-6 of a wall's section.
#[test]
fn a_post_barely_proud_of_a_blocks_side_shells() {
    let ring = 2.0 * PI * (16.0 - 12.25);
    for proud in [0.0, 5e-6] {
        let block = slab([0.0; 3], [20.0, 40.0, 20.0]);
        let post = rod(&up([4.0 - proud, 4.0, 0.0]), 4.0, 22.0);
        let part = op(&block, &post, BooleanOp::Union);
        for (open, faces, want) in [
            (vec![], 18, 16_000.0 - 19.0 * 39.0 * 19.0 + ring),
            (bottoms(&part), 17, 16_000.0 - 19.0 * 39.0 * 19.5 + ring),
        ] {
            let doc = Document::default();
            let made = shell(
                &part,
                &open,
                mm(-0.5),
                Join::Extend,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            holds(&format!("{proud} proud"), &made, faces, want, 1e-3);
        }
    }
}

/// #40852: two cylinders 20 tall that overlap by 0.1 to 0.02 micrometres' depth beside the first
/// one's seam. The lens is two circular segments, each by its half angle's series.
#[test]
fn cylinders_crossing_by_a_hair_beside_a_seam_build() {
    let (r, tall) = (5.0, 20.0);
    let segment = |half: f64, r: f64| {
        let q = half * half;
        r * r * half * q * (2.0 / 3.0 - q * (2.0 / 15.0 - q * 4.0 / 315.0))
    };
    for q in [5.0, 3.0] {
        for deep in [2.1e-5_f64, 1e-4] {
            for beside in [1.01, -1.02, 1.15] {
                let apart = r + q - deep;
                let sag = deep * (2.0 * q - deep) / (2.0 * apart);
                let half = 2.0 * fmath::asin((sag / (2.0 * r)).sqrt());
                let other = 2.0 * fmath::asin(((deep - sag) / (2.0 * q)).sqrt());
                let lens = (segment(half, r) + segment(other, q)) * tall;
                let at = beside * half;
                let a = rod(&up([0.0; 3]), r, tall);
                let b = rod(
                    &up([apart * fmath::cos(at), apart * fmath::sin(at), 0.0]),
                    q,
                    tall,
                );
                let name = format!("{q} {deep} {beside}");
                let joined = op(&a, &b, BooleanOp::Union);
                let both = PI * (r * r + q * q) * tall;
                holds(&name, &joined, 4, both - lens, 1e-6);
                let common = op(&a, &b, BooleanOp::Intersect);
                holds(&name, &common, 4, lens, 1e-6);
            }
        }
    }
}

/// #39042: a cone of half angle `atan(3/4)`, upright or leaning, its apex 2e-4 or 2e-5 mm inside
/// a block's top, joined to the block and met with it. What they share is the cone's tip, a cone
/// over the ellipse where it leaves the top.
///
/// At 2e-4 the tip's own volume is held, to 1e-6 of itself. 2e-5 is a test of the resolution: the
/// tip is a few zones across, and its rim may be any curve on the cone within a zone of the top.
/// There the rim is held to that, and the volume to what such a rim can add or take.
#[test]
fn a_leaning_cones_tip_a_hair_inside_a_block_joins_and_meets() {
    let block = slab([0.0; 3], [60.0, 40.0, 20.0]);
    for deep in [2e-5, 2e-4] {
        for lean in [0.0_f64, 5.0, 20.0] {
            let (s, c) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
            // The profile's own y axis is the cone's axis, `(0, s, c)`.
            let f = frame([30.0, 20.0, 20.0 - deep], [0.0, -c, s], [1.0, 0.0, 0.0]);
            let cone = revolve(
                &region(&[[0.0, 0.0], [7.5, 10.0], [0.0, 10.0]]),
                &f,
                Turn::Full,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body;
            // The tip is a cone over the ellipse where it leaves the top.
            let q = c * c - 0.5625 * s * s;
            let tip = PI * 0.5625 * deep * deep * deep / (3.0 * q * q.sqrt());
            let name = format!("{deep} deep, {lean} degrees");
            let joined = op(&block, &cone, BooleanOp::Union);
            let whole = 48_000.0 + PI * 7.5 * 7.5 * 10.0 / 3.0;
            holds(&name, &joined, 8, whole - tip, 1e-6);
            let common = op(&block, &cone, BooleanOp::Intersect);
            if deep > 1e-4 {
                holds(&name, &common, 2, tip, 1e-6 * tip);
            } else {
                let zone = Document::default().resolution().zone().mm();
                let rim: Vec<EdgeId> = common
                    .edges()
                    .filter(|e| {
                        let faces: Vec<FaceId> = e.fins().map(|x| x.face).collect();
                        faces.len() == 2 && faces[0] != faces[1]
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                assert!(!rim.is_empty(), "{name}: no rim");
                for e in rim {
                    let near = on_edge(&common, e, |p| (p.z - 20.0).abs() <= zone);
                    let shape = common.edge(e).unwrap().shape();
                    assert!(near, "{name}: the rim leaves the top: {shape:?}");
                }
                let mouth = 3.0 * tip / deep;
                holds(&name, &common, 2, tip, mouth * zone);
                assert!(size(&common) > 0.0, "{name}: nothing in common");
            }
        }
    }
}

/// #40919: a tilted ball about a block's corner edge, the edge a hair beside its centre, cut out
/// of the block. The volume taken is a quarter of the ball less the two strips to the block's
/// sides, to the second order in the offsets.
#[test]
fn a_tilted_ball_is_cut_out_of_a_block_with_a_corner_beside_its_centre() {
    let h = 0.5_f64.sqrt();
    for (r, x, y, tilt) in [
        (20.0, 6e-5, -1.5e-6, 45.0_f64),
        (50.0, -6e-5, -2.5e-6, 30.0),
        (100.0, 3e-4, -2.5e-6, 45.0),
    ] {
        let (s, c) = (fmath::sin(tilt.to_radians()), fmath::cos(tilt.to_radians()));
        let z = [h * s, -h * s, c];
        let across = [c + 0.5 * (1.0 - c), 0.5 * (1.0 - c), -h * s];
        let ball = sphere(
            &frame([0.0; 3], z, across),
            mm(r),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let block = slab([x, y, -2.0 * r], [2.0 * r, 2.0 * r, 4.0 * r]);
        let taken = PI * r * r * r / 3.0 - (x + y) * PI * r * r / 2.0 + 2.0 * r * x * y;
        let made = op(&block, &ball, BooleanOp::Subtract);
        let want = 16.0 * r * r * r - taken;
        holds(&format!("{r}"), &made, 7, want, 1e-9 * want);
    }
}

/// #39689: a wall 6 high with a hole of radius 1 through it 3 up, a round of 10 along its foot,
/// which runs over the wall's top. The round adds the area between floor, wall, top and its arc;
/// the hole goes on through the added material.
#[test]
fn a_round_along_the_foot_of_a_drilled_low_wall_leaves_the_hole_open() {
    let (r, high, hole, up_the_wall) = (10.0_f64, 6.0, 1.0, 3.0);
    let doc = Document::default();
    let outline = region(&[
        [-40.0, -12.0],
        [12.0, -12.0],
        [12.0, high],
        [0.0, high],
        [0.0, 0.0],
        [-40.0, 0.0],
    ]);
    // The profile's plane is x, z of the part; it runs 30 along -y.
    let plane = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let wall = extrude(
        &outline,
        &plane,
        Span::new(mm(0.0), mm(30.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let through = frame(
        [-20.0, -12.0, up_the_wall],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    );
    let part = op(&wall, &rod(&through, hole, 40.0), BooleanOp::Subtract);
    let foot: Vec<EdgeId> = part
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| on_edge(&part, e, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9))
        .collect();
    let ask = [BlendAsk {
        edges: foot,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let made = blend_with(
        &part,
        &ask,
        &BlendOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .done
    .body;
    // At height z the arc stands `sqrt(2 r z - z^2)` from its centre towards the wall, and the
    // centre `reach` from the wall: the arc ends at the wall's top edge.
    let reach = (r * r - (r - high) * (r - high)).sqrt();
    let depth = |z: f64| reach - (r * r - (r - z) * (r - z)).sqrt();
    let added = {
        let n = 40_000;
        // z = high s^2 takes the root at the floor out of the integrand
        (0..n)
            .map(|i| {
                let s = (f64::from(i) + 0.5) / f64::from(n);
                depth(high * s * s) * 2.0 * high * s / f64::from(n)
            })
            .sum::<f64>()
    };
    let drilled = half_turn(|t| {
        let half = hole * fmath::cos(t);
        depth(up_the_wall + hole * fmath::sin(t)) * 2.0 * half * half
    });
    let before = 30.0 * (52.0 * 12.0 + 12.0 * high) - PI * hole * hole * 12.0;
    holds("wall", &made, 9, before + 30.0 * added - drilled, 1e-5);
}
