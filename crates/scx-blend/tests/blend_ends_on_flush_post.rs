// Written for solidcorex. Apache-2.0.
//! A short plate joined with a post as high as itself that is wider than the plate's end leaves room
//! for (row `PF12832`): the post stands out past the end, and its top is one face with the plate's. A
//! blend of a long edge stops at the post, also where it is wider than what is left of the end face. Its
//! foot on the end's plane then lies on the post's own top, which was read as a ledge past the end face,
//! and the blend was refused.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, SurfaceExtension, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{
    block, cut, cylinder, edge_at, extrude_xy, frame, mm, polygon, sound, union, vol, with_cx,
};

/// The plate's height and width; it begins inside the post.
const TALL: f64 = 30.0;
const WIDE: f64 = 12.0;
const FROM: f64 = -2.5;

/// What stands at the plate's start, its top level with the plate's.
#[derive(Debug, Clone, Copy)]
enum Post {
    /// About (-2.5, 6), its radii at the bottom and the top.
    Turned([f64; 2]),
    /// The lower half of a ball about (-2.5, 6), its middle level with the plate's top.
    Ball(f64),
    /// A flat across the plate, through (x, 0), by a slope.
    Flat([f64; 2]),
}

impl Post {
    fn body(self) -> Brep {
        let up = frame([FROM, 6.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        match self {
            Self::Turned([lo, hi]) if lo == hi => {
                cylinder([FROM, 6.0, 0.0], [0.0, 0.0, 1.0], lo, TALL)
            }
            Self::Turned(r) => {
                with_cx(|cx| scx_make::cone(&up, r.map(mm), mm(TALL), cx).unwrap().body)
            }
            Self::Ball(r) => {
                let at = frame([FROM, 6.0, TALL], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
                let slab = block([-60.0, -60.0, 0.0], [120.0, 120.0, TALL]);
                with_cx(|cx| {
                    let ball = scx_make::sphere(&at, mm(r), cx).unwrap().body;
                    boolean(&ball, &slab, BooleanOp::Intersect, cx)
                        .unwrap()
                        .body
                })
            }
            Self::Flat([x, k]) => {
                let on = |y: f64| [x + k * y, y];
                let outline = [[-20.0, -3.0], on(-3.0), on(15.0), [-20.0, 15.0]];
                extrude_xy(polygon(&outline), vec![], 0.0, TALL)
            }
        }
    }

    /// How far along the plate it reaches.
    fn reach(self, y: f64, z: f64) -> f64 {
        let round = |r2: f64| FROM + (r2 - (y - 6.0) * (y - 6.0)).max(0.0).sqrt();
        match self {
            Self::Turned([lo, hi]) => round(fmath::powi(lo + (hi - lo) * z / TALL, 2)),
            Self::Ball(r) => round(r * r - fmath::powi(z - TALL, 2)),
            Self::Flat([x, k]) => x + k * y,
        }
    }
}

/// What a blend of the edge at y = 0 or `WIDE` and the height `z` takes of a plate to x = `long`: over
/// the section, how far the plate reaches past the post, by the midpoint rule with stations closer
/// together towards both rails.
fn taken(post: Post, long: f64, (y, z): (f64, f64), [d, up]: [f64; 2], round: bool) -> f64 {
    let (n, m) = (3000, 400);
    let mut sum = 0.0;
    for i in 0..n {
        let s = (f64::from(i) + 0.5) / f64::from(n);
        let w = d * s * s * (3.0 - 2.0 * s);
        let dw = d * 6.0 * s * (1.0 - s) / f64::from(n);
        let h = if round {
            d - (d * d - (d - w) * (d - w)).sqrt()
        } else {
            up * (1.0 - w / d)
        };
        for j in 0..m {
            let rise = h * (f64::from(j) + 0.5) / f64::from(m);
            let at = [(y - w).abs(), (z - rise).abs()];
            sum += (long - post.reach(at[0], at[1])).max(0.0) * dw * h / f64::from(m);
        }
    }
    sum
}

/// `size` along the plate's flat side and down its wall, or a round of radius `size[0]`.
fn ask(b: &Brep, on: [f64; 3], size: [f64; 2], round: bool) -> BlendAsk {
    let edge = edge_at(b, on);
    let flat = b.edge(edge).unwrap().fins().map(|f| f.face).find(|&f| {
        matches!(b.face(f).unwrap().surface(), scx_surface::Surface::Plane(p)
            if scx_num::vector3d::Vec3::from(p.frame().z()).z.abs() > 0.9)
    });
    let [d, up] = size;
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
    BlendAsk {
        edges: vec![edge],
        size,
        section,
    }
}

fn takes(case: &str, b: &Brep, ask: &BlendAsk, ends: SurfaceExtension, truth: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = scx_brep::Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            surface_extension: ends,
            ..BlendOptions::default()
        };
        let done = blend_with(b, core::slice::from_ref(ask), &opts, &mut cx);
        let done = done.unwrap_or_else(|e| panic!("{case} {proofs:?}: {e:?}"));
        sound(case, &done.done.body);
        let took = vol(b) - vol(&done.done.body);
        assert!(
            (took - truth).abs() < 1e-4,
            "{case} {proofs:?}: {took}, not {truth}"
        );
    }
}

/// Every blend of `sizes` at `edges` (y and z) of a plate to x = `long`, wider than the end face there.
fn all(post: Post, long: f64, edges: &[(f64, f64)], sizes: &[([f64; 2], bool)]) {
    let plate = block([FROM, 0.0, 0.0], [long - FROM, WIDE, TALL]);
    let b = union(&plate, &post.body());
    for &(y, z) in edges {
        for &(size, round) in sizes {
            let case = format!("{post:?} to {long}, y {y} z {z}, {size:?} {round}");
            // the post passes the end's plane within the blend's foot
            assert!(post.reach((y - size[0]).abs(), z) > long, "{case}");
            let on = 0.5 * (post.reach(y, z) + long);
            let truth = taken(post, long, (y, z), size, round);
            let ask = ask(&b, [on, y, z], size, round);
            // the post's own surface, which a chamfer always ends on and a round where it is asked to
            takes(&case, &b, &ask, SurfaceExtension::Follow, truth);
            if !round {
                takes(&case, &b, &ask, SurfaceExtension::Tangent, truth);
                takes(&case, &b, &ask, SurfaceExtension::FollowUnlessLevel, truth);
            }
        }
    }
}

#[test]
fn a_blend_wider_than_the_end_face_stops_at_a_cone() {
    let top = [(0.0, TALL)];
    let post = Post::Turned([6.5, 8.0]);
    let chamfers = [([4.0, 4.0], false), ([5.0, 2.5], false)];
    all(post, 4.5, &top, &chamfers);
    all(post, 5.0, &top, &[([4.0, 4.0], true)]);
    // the wider end below
    let foot = [(0.0, 0.0), (WIDE, 0.0)];
    let post = Post::Turned([8.0, 6.5]);
    all(post, 4.5, &foot, &[([3.0, 1.5], false)]);
    all(post, 5.0, &foot, &[([4.0, 4.0], true)]);
}

#[test]
fn a_blend_wider_than_the_end_face_stops_at_a_cylinder() {
    let edges = [(0.0, TALL), (WIDE, TALL), (0.0, 0.0)];
    let sizes = [([4.0, 4.0], false), ([5.0, 2.5], false), ([4.0, 4.0], true)];
    all(Post::Turned([8.0; 2]), 4.5, &edges, &sizes);
}

#[test]
fn a_chamfer_wider_than_the_end_face_stops_at_a_ball_or_a_flat() {
    let sizes = [([4.0, 4.0], false)];
    for post in [Post::Ball(8.0), Post::Flat([2.8, 0.8])] {
        all(post, 4.5, &[(0.0, TALL)], &sizes);
    }
}

/// The cylinder in two parts that were made apart, the one turned over: the edge runs into one part and
/// the post passes the plate's end on the other.
#[test]
fn a_blend_wider_than_the_end_face_stops_at_a_cylinder_in_two_parts() {
    let far = [FROM, 6.0, TALL];
    let near = cut(
        &cylinder([FROM, 6.0, 0.0], [0.0, 0.0, 1.0], 8.0, TALL),
        &block([-60.0, 1.0, -5.0], [120.0, 60.0, 40.0]),
    );
    let rest = cut(
        &cylinder(far, [0.0, 0.0, -1.0], 8.0, TALL),
        &block([-60.0, -59.0, -5.0], [120.0, 60.0, 40.0]),
    );
    let plate = block([FROM, 0.0, 0.0], [4.5 - FROM, WIDE, TALL]);
    let b = union(&union(&plate, &near), &rest);
    let post = Post::Turned([8.0; 2]);
    let truth = taken(post, 4.5, (0.0, TALL), [4.0, 4.0], false);
    let ask = ask(&b, [3.6, 0.0, TALL], [4.0, 4.0], false);
    let ends = SurfaceExtension::Follow;
    takes("a cylinder in two parts", &b, &ask, ends, truth);
}

/// A post at the plate's end, away from the edge's start, is a ledge as before: the blend runs beside
/// it up to the plane of the end and cuts it back to there.
#[test]
fn a_post_the_edge_does_not_start_at_is_cut_back_to_the_end_s_plane() {
    let plate = block([-20.0, 0.0, 0.0], [24.5, WIDE, TALL]);
    let b = union(
        &plate,
        &cylinder([4.5, 5.0, 0.0], [0.0, 0.0, 1.0], 4.0, TALL),
    );
    let ask = ask(&b, [-8.0, 0.0, TALL], [3.0, 3.0], false);
    let ends = SurfaceExtension::Follow;
    takes("a post at the end", &b, &ask, ends, 4.5 * 24.5);
}
