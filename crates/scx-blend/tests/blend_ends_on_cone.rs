// Written for solidcorex. Apache-2.0.
//! PF12678 (issue 3389). A plate that runs into a round post wider than it, blended along a long
//! edge: the blend ends where it meets the post, on the plate's side. On a cone or a ball it ran
//! on through the post to its far side, as it did on a cylinder before PF7421.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerKind, EndKind, InsertError, Size, SurfaceExtension,
    blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plate: x to `LONG`, y from 0 to `WIDE`, z from 0 to `TALL`.
const LONG: f64 = 9.;
const WIDE: f64 = 10.;
const TALL: f64 = 24.;
/// The post's axis, upright at y = `WIDE` / 2.
const AXIS: f64 = -2.;

/// A post as tall as the plate.
#[derive(Clone, Copy, Debug)]
enum Post {
    /// Its radii at the bottom and the top.
    Turned([f64; 2]),
    /// A ball about the middle of its height, cut off flat at the bottom and the top.
    Ball(f64),
}

impl Post {
    /// How far it reaches along the plate from the axis, `z` up and `y` beside the axis.
    fn reach(self, y: f64, z: f64) -> f64 {
        let r = match self {
            Self::Turned([lo, hi]) => lo + (hi - lo) * z / TALL,
            Self::Ball(r) => (r * r - (z - 0.5 * TALL) * (z - 0.5 * TALL)).sqrt(),
        };
        (r * r - y * y).sqrt()
    }

    fn body(self, cx: &mut Cx<'_>) -> Brep {
        let up = |z| Frame::new(Point3::new(AXIS, 0.5 * WIDE, z), Vec3::Z, Vec3::Y).unwrap();
        match self {
            Self::Turned([lo, hi]) if lo == hi => {
                scx_make::cylinder(&up(0.), mm(lo), mm(TALL), cx)
                    .unwrap()
                    .body
            }
            Self::Turned(r) => {
                scx_make::cone(&up(0.), r.map(mm), mm(TALL), cx)
                    .unwrap()
                    .body
            }
            Self::Ball(r) => {
                let ball = scx_make::sphere(&up(0.5 * TALL), mm(r), cx).unwrap().body;
                let at = Point3::new(AXIS - 30., -30., 0.);
                let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                let slab = scx_make::block(&at, [mm(60.), mm(70.), mm(TALL)], cx).unwrap();
                boolean(&ball, &slab.body, BooleanOp::Intersect, cx)
                    .unwrap()
                    .body
            }
        }
    }
}

/// The plate and the post in one, or the post cut out of the plate.
fn plate(post: Post, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(AXIS, 0., 0.), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(LONG - AXIS), mm(WIDE), mm(TALL)];
    let block = scx_make::block(&at, size, cx).unwrap().body;
    let post = post.body(cx);
    boolean(&block, &post, op, cx).unwrap().body
}

/// The plate's long edge at `y` and `z`.
fn long_edge(b: &Brep, y: f64, z: f64) -> EdgeId {
    let on = |p: Point3| (p.y - y).abs() < 1e-7 && (p.z - z).abs() < 1e-7;
    let along = |shape: &EdgeShape| match shape {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid(), interval.max()]
            .iter()
            .all(|&t| on(curve.point(t))),
        EdgeShape::Collapsed => false,
    };
    b.edges().find(|e| along(e.shape())).unwrap().id()
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        c.is_clean() && c.class == scx_check::Class::Solid,
        "{:?}",
        c.list
    );
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `d` along the plate's flat side and `up` along its wall, or a round of radius `d`.
fn put(
    b: &Brep,
    edge: EdgeId,
    [d, up]: [f64; 2],
    round: bool,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let flat = b.edge(edge).unwrap().fins().map(|f| f.face).find(|&f| {
        matches!(b.face(f).unwrap().surface(), scx_surface::Surface::Plane(p)
            if Vec3::from(p.frame().z()).z.abs() > 0.9)
    });
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else if d == up {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    } else {
        let size = Chamfer::Distances {
            first: mm(d),
            second: mm(up),
            along: flat.unwrap(),
        };
        (Size::Chamfer(size), Section::Chord)
    };
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    // a round's end on the post's own surface, as a chamfer's always is
    let opts = BlendOptions {
        surface_extension: SurfaceExtension::Follow,
        ..BlendOptions::default()
    };
    Ok(blend_with(b, &[ask], &opts, cx)?.done.body)
}

/// What the blend takes: over the section, how far the plate reaches past the post, summed by the
/// midpoint rule (stations closer together towards both rails). `z` is the edge's height.
fn taken(post: Post, z: f64, [d, up]: [f64; 2], round: bool) -> f64 {
    let (n, m) = (1500, 400);
    let mut sum = 0.;
    for i in 0..n {
        let s = (f64::from(i) + 0.5) / f64::from(n);
        let y = d * s * s * (3. - 2. * s);
        let dy = d * 6. * s * (1. - s) / f64::from(n);
        let h = if round {
            d - (d * d - (d - y) * (d - y)).sqrt()
        } else {
            up * (1. - y / d)
        };
        for j in 0..m {
            let rise = h * (f64::from(j) + 0.5) / f64::from(m);
            let up = if z == 0. { rise } else { z - rise };
            let reach = AXIS + post.reach(y - 0.5 * WIDE, up);
            sum += (LONG - reach) * dy * h / f64::from(m);
        }
    }
    sum
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (stop, mut scratch) = (Stop::new(), Scratch::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

const CONES: [Post; 2] = [Post::Turned([5.4, 6.8]), Post::Turned([5.4, 5.1])];
const OTHERS: [Post; 2] = [Post::Turned([5.4, 5.4]), Post::Ball(13.2)];

/// Every blend of `sizes` on both long edges at `heights` takes what lies outside the post.
fn takes(posts: &[Post], op: BooleanOp, heights: &[f64], sizes: &[([f64; 2], bool)]) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for &post in posts {
            with_cx(proofs, |cx| {
                let b = plate(post, op, cx);
                let before = volume(&b, cx);
                for (&z, y) in heights.iter().flat_map(|z| [(z, 0.), (z, WIDE)]) {
                    for &(size, round) in sizes {
                        let case = format!("{proofs:?} {post:?} y {y} z {z} {size:?} {round}");
                        let out = put(&b, long_edge(&b, y, z), size, round, cx)
                            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        let (took, truth) =
                            (before - volume(&out, cx), taken(post, z, size, round));
                        assert!((took - truth).abs() < 1e-4, "{case}: {took} for {truth}");
                    }
                }
            });
        }
    }
}

#[test]
fn a_chamfer_ends_where_it_meets_a_cone() {
    let sizes = [[0.6, 0.6], [2.6, 2.6], [4.2, 4.2], [3.4, 1.7], [1.7, 3.4]];
    takes(
        &CONES,
        BooleanOp::Union,
        &[0., TALL],
        &sizes.map(|s| (s, false)),
    );
}

#[test]
fn a_round_ends_where_it_meets_a_cone() {
    let sizes = [0.6, 2.6, 4.2].map(|r| ([r, r], true));
    takes(&CONES, BooleanOp::Union, &[0., TALL], &sizes);
}

/// The cylinder as before, and a ball, which ran on as the cone did.
#[test]
fn a_blend_ends_where_it_meets_a_cylinder_or_a_ball() {
    let sizes = [([2.6, 2.6], false), ([3.4, 1.7], false), ([2.6, 2.6], true)];
    takes(&OTHERS[..1], BooleanOp::Union, &[0.], &sizes);
    takes(&OTHERS[1..], BooleanOp::Union, &[0.], &sizes[..2]);
}

/// The post cut out of the plate: the blend's end lies on the other side of the wall.
#[test]
fn a_blend_ends_on_a_cone_cut_out_of_the_plate() {
    let sizes = [([2.6, 2.6], false), ([2.6, 2.6], true)];
    takes(&CONES, BooleanOp::Subtract, &[0.], &sizes);
}

/// A cone that narrows below the plate's width: above the height 8 the plate's wall passes beside
/// it. A chamfer up to 7 on the wall ends on the cone, and one up to 9 has no end there and is
/// refused, not built through to somewhere else.
#[test]
fn a_chamfer_higher_than_the_cone_reaches_is_refused() {
    let post = Post::Turned([5.4, 4.2]);
    takes(&[post], BooleanOp::Union, &[0.], &[([2., 7.], false)]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with_cx(proofs, |cx| {
            let b = plate(post, BooleanOp::Union, cx);
            for y in [0., WIDE] {
                let edge = long_edge(&b, y, 0.);
                let out = put(&b, edge, [2., 9.], false, cx).map(|_| ());
                assert!(
                    matches!(
                        out,
                        Err(InsertError::Corner {
                            kind: CornerKind::End(EndKind::RunsOut),
                            ..
                        })
                    ),
                    "{proofs:?} y {y}: {out:?}"
                );
            }
        });
    }
}
