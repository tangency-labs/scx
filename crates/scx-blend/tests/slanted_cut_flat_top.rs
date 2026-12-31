// Written for solidcorex. Apache-2.0.
//! A cone or cylinder cut by a slanted plane that leaves part of its flat top (row `PF7156`): the
//! cone has radius 20 at `z = 0`, narrows 20 degrees and ends flat at `z = 25`, and everything
//! above `z = h - t y` is taken off; the cylinder has radius 10 and ends at `z = 40`. The wall's
//! edge on the cut ends at two corners on the flat, where the crease between flat and cut and the
//! flat's own rim run on.
//!
//! Past a size with a closed form (round 3.3241 at `h` 25, `t` 0.3) the band's foot on the wall
//! lies below the flat all the way round: the flat's own rim is gone and the band is one ring,
//! cut by the flat's plane. Every size from there on was refused.
//!
//! The volumes are integrals apart from any kernel. For a round: over the normal planes of the
//! ball's centre curve (the whole ellipse where the wall and the cut, each moved in by the ball's
//! radius, meet), what lies past the ball and under the flat's plane; and the crease's own band by
//! its chords along the crease inside that body.
//!
//! A chamfer's feet stand its distance `d` along each face from the edge, everywhere on the edge
//! (D59, D70 = B, row `PF1992`). So over the planes square to the whole ellipse: the region between
//! the edge, the point `d` along the cut's line, the point where the wall's section is `d` long,
//! and their chord, clipped by the flat's plane and by the crease's chamfer; its area is summed
//! along the edge, each piece weighted by `1 - k . r` (`k` the edge's curvature, `r` the way to
//! the piece's centre, Pappus). What the crease's plane leaves of the body is an integral over
//! `z` of cut discs. 4000 and 16000 planes agree to 1e-5. The same sum over the ball's planes gives
//! the volumes that stood here while the size was read at the edge's middle alone.
//!
//! In a chamfer's plane at the back (`x = 0`, `y < 0`) the wall's section is its ruling, so the
//! flat's rim is gone from `d = 3.1376` at `h` 25, `t` 0.3: the edge is 2.9484 over the flat there,
//! over the cosine of 20 degrees.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerAt, CornerChoice, InsertError, KeepError, Size,
    blend, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, Origin, RegionId, ShellRecord,
    VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_make::cylinder;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::b3::{block, has_vertex, union};
use crate::sc::{chain, cut, edges_at, extrude_in, frame, mm, polygon, sound, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

#[derive(Clone, Copy, PartialEq)]
enum Post {
    Cone,
    /// The cone narrowing 28 degrees.
    Steep,
    Cylinder,
}

/// The body, and its wall edge's middle and the crease's.
struct Slanted {
    body: Brep,
    wall: [f64; 3],
    crease: [f64; 3],
}

/// `seam`: the direction, in degrees from +x, of the wall's seam.
fn slanted(post: Post, h: f64, t: f64, seam: f64) -> Slanted {
    let turn = seam.to_radians();
    let up = frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [fmath::cos(turn), fmath::sin(turn), 0.0],
    );
    let lean: f64 = if post == Post::Steep { 28.0 } else { 20.0 };
    let tan = fmath::tan(lean.to_radians());
    let (top, radius, k) = match post {
        Post::Cone | Post::Steep => (25.0, 20.0, tan),
        Post::Cylinder => (40.0, 10.0, 0.0),
    };
    let whole = with_cx(|cx| match post {
        Post::Cone | Post::Steep => {
            scx_make::cone(&up, [mm(20.0), mm(20.0 - 25.0 * tan)], mm(25.0), cx)
                .unwrap()
                .body
        }
        Post::Cylinder => cylinder(&up, mm(10.0), mm(40.0), cx).unwrap().body,
    });
    let along = frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let above = polygon(&[
        [-40.0, h + 40.0 * t],
        [40.0, h - 40.0 * t],
        [40.0, 90.0],
        [-40.0, 90.0],
    ]);
    let y = (radius - k * h) / (1.0 - k * t);
    Slanted {
        body: cut(&whole, &extrude_in(&along, above, vec![], 0.0, 80.0)),
        wall: [0.0, y, h - t * y],
        crease: [0.0, (h - top) / t, top],
    }
}

impl Slanted {
    /// The wall's edge on the cut, in the pieces the seam parts it in.
    fn rim(&self) -> Vec<EdgeId> {
        chain(&self.body, &edges_at(&self.body, &[self.wall]))
    }

    /// Every edge of the slanted face: that edge and the crease.
    fn around(&self) -> Vec<EdgeId> {
        chain(&self.body, &edges_at(&self.body, &[self.wall, self.crease]))
    }

    /// Every edge of the slanted face and of the flat top, and those of the flat's own rim.
    fn all_round(&self) -> (Vec<EdgeId>, Vec<EdgeId>) {
        let [_, cy, top] = self.crease;
        let [_, wy, wz] = self.wall;
        let fall = (top - wz) / (wy - cy);
        let on = |at: &dyn Fn(Point3) -> bool| -> Vec<EdgeId> {
            (self.body.edges())
                .filter(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        [interval.min(), interval.mid(), interval.max()]
                            .iter()
                            .all(|t| at(curve.point(*t)))
                    }
                    EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        let mut all = on(&|p| (p.z - top + fall * (p.y - cy)).abs() < 1e-7);
        let own: Vec<EdgeId> = on(&|p| (p.z - top).abs() < 1e-7)
            .into_iter()
            .filter(|e| !all.contains(e))
            .collect();
        assert!(!own.is_empty());
        all.extend(&own);
        (all, own)
    }
}

fn run(
    b: &Brep,
    edges: Vec<EdgeId>,
    (size, section): (Size, Section),
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    blend(b, &[ask], &mut cx)
}

/// Each of `edges` in an ask of its own.
fn apart_at(b: &Brep, edges: &[EdgeId], (size, section): (Size, Section)) -> Blended {
    let asks: Vec<BlendAsk> = edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: size.clone(),
            section,
        })
        .collect();
    with_cx(|cx| blend(b, &asks, cx)).unwrap()
}

/// Each of `edges` in an ask of its own, at the same round of `r`, under `opts`.
fn apart(b: &Brep, edges: &[EdgeId], r: f64, opts: &BlendOptions) -> Result<Blended, InsertError> {
    let (size, section) = ball(r);
    let asks: Vec<BlendAsk> = edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: size.clone(),
            section,
        })
        .collect();
    with_cx(|cx| blend_with(b, &asks, opts, cx))
}

fn ball(r: f64) -> (Size, Section) {
    (Size::Radius(mm(r)), Section::Circle)
}

fn flat(d: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

/// Whether a face of the flat top's plane is left.
fn has_flat(b: &Brep, top: f64) -> bool {
    b.faces().any(|f| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().z.abs() > 0.999_999 && (p.frame().origin().z - top).abs() < 1e-9)
    })
}

fn built(name: &str, b: &Brep, edges: Vec<EdgeId>, how: (Size, Section), proofs: Proofs) -> Brep {
    let made = run(b, edges, how, proofs).unwrap_or_else(|e| panic!("{name} {proofs:?}: {e:?}"));
    sound(&format!("{name} {proofs:?}"), &made.done.body);
    made.done.body
}

fn near(name: &str, b: &Brep, truth: f64, within: f64) {
    let v = vol(b);
    assert!((v - truth).abs() < within, "{name}: {v}, not {truth}");
}

/// Both edges, just under and just past the size at which the flat's own rim is gone: the same
/// law on both sides, the corners' build below and the ring above, wherever the wall's seam is.
#[test]
fn the_same_body_either_side_of_the_rims_end() {
    for seam in [0.0, 45.0, 90.0, 200.0, 270.0] {
        let s = slanted(Post::Cone, 25.0, 0.3, seam);
        for (how, truth) in [
            (ball(3.3), 18_965.878_95),
            (ball(3.35), 18_964.931_01),
            (flat(1.66), 18_937.048_75),
            (flat(3.1), 18_785.264_93),
            (flat(3.18), 18_773.483_93),
        ] {
            let name = format!("seam {seam} {how:?}");
            let out = built(&name, &s.body, s.around(), how, Proofs::Sample);
            near(&name, &out, truth, 5e-4);
            assert!(has_flat(&out, 25.0), "{name}");
        }
    }
}

/// Past it, both edges: the ring, and whether some of the flat is left between it and the crease's
/// band (none at `h` 22, at chamfer 4.5 or from round 2). At `h` 23, `t` 0.8 a chamfer of 3 leaves the
/// flat's rim, which goes at 5.54.
#[test]
fn both_edges_past_the_rims_end() {
    for (post, h, t, how, truth, flat_left) in [
        (Post::Cone, 25.0, 0.3, flat(4.5), 18_519.261_23, true),
        (Post::Cone, 25.0, 0.3, ball(4.5), 18_936.355_43, true),
        (Post::Cone, 25.0, 0.3, ball(8.0), 18_745.202_92, true),
        (Post::Cone, 25.0, 0.3, ball(11.0), 18_437.257_07, true),
        (Post::Cone, 22.0, 0.3, ball(2.0), 17_934.349_56, false),
        (Post::Cone, 22.0, 0.3, ball(8.0), 17_500.344_10, false),
        (Post::Cone, 22.0, 0.3, flat(4.5), 17_297.921_86, false),
        (Post::Cone, 23.0, 0.3, ball(2.0), 18_367.689_74, true),
        (Post::Cone, 23.0, 0.3, ball(6.0), 18_154.494_11, false),
        (Post::Cone, 26.0, 0.3, ball(4.5), 19_129.414_06, true),
        (Post::Cone, 27.0, 0.3, ball(6.0), 19_213.454_50, true),
        (Post::Cone, 21.0, 0.5, ball(2.0), 17_266.214_87, true),
        (Post::Cone, 21.0, 0.8, ball(3.5), 16_619.685_37, true),
        (Post::Cone, 23.0, 0.8, flat(3.0), 17_298.162_47, true),
        (Post::Cone, 25.0, 0.1, ball(2.0), 19_187.209_46, true),
        (Post::Cone, 25.0, 0.8, ball(6.0), 18_128.448_79, true),
        (Post::Cylinder, 40.0, 0.3, ball(4.0), 12_255.759_14, true),
        (Post::Cylinder, 40.0, 0.3, flat(4.0), 12_030.946_07, true),
    ] {
        let s = slanted(post, h, t, 0.0);
        let name = format!("h {h} t {t} {how:?}");
        for proofs in MODES {
            let out = built(&name, &s.body, s.around(), how.clone(), proofs);
            near(&name, &out, truth, 1e-3);
            let top = if post == Post::Cone { 25.0 } else { 40.0 };
            assert_eq!(has_flat(&out, top), flat_left, "{name}");
        }
    }
}

/// The flat top left as a sliver 0.04 wide and 1.5 long, on a cone narrowing 28 degrees: the band
/// takes all of it. Sized at one station the chamfer 0.5 took off 98 mm3 where 5.41 are due, with
/// no word (rows `PF7434`, `PF1992`). The volumes are the body left as a height over the base, each
/// height read off the band's own line through the point, and under the crease's plane.
#[test]
fn a_sliver_of_flat_top_goes_with_the_band() {
    let s = slanted(Post::Steep, 23.0, 0.3, 0.0);
    near("the body", &s.body, 14_795.382_825, 1e-3);
    // not by the tangent chain: the flat's own rim leaves the corners less than 10 degrees off
    let on_cut = |p: Point3| (p.z - 23.0 + 0.3 * p.y).abs() < 1e-7;
    let edges: Vec<EdgeId> = (s.body.edges())
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()].map(|t| on_cut(curve.point(t)))
                    == [true; 3]
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    for (d, truth) in [(0.5, 14_789.972_200), (1.0, 14_773.961_129)] {
        for proofs in MODES {
            let name = format!("{d} {proofs:?}");
            let out = built(&name, &s.body, edges.clone(), flat(d), proofs);
            near(&name, &out, truth, 1e-3);
            assert!(!has_flat(&out, 25.0), "{name}");
        }
    }
}

/// Where the ring's band and the crease's cross on the cut face, on the border of both (row
/// `PF7255`): refused at these sizes, their neighbours built. The wall's seam is elsewhere.
#[test]
fn bands_that_cross_on_the_cut_face() {
    for (h, t, r, truth) in [
        (22.0, 0.3, 0.95, 17_957.656_741),
        (22.0, 0.3, 1.0, 17_956.928_138),
        (23.0, 0.3, 2.3, 18_360.512_737),
        (23.0, 0.3, 3.0, 18_338.426_416),
        (23.0, 0.3, 4.0, 18_293.287_554),
        (24.0, 0.1, 1.0, 18_889.988_214),
    ] {
        let s = slanted(Post::Cone, h, t, 0.0);
        let name = format!("h {h} t {t} round {r}");
        for proofs in MODES {
            let out = built(&name, &s.body, s.around(), ball(r), proofs);
            near(&name, &out, truth, 3e-4);
        }
    }
}

/// At round 1.02 a joint of the ring's net lies some 0.01 beside a crossing: the crossing's arms are
/// proved alone there only where the joint is shown smooth.
#[test]
fn bands_that_cross_beside_a_joint_of_the_ring() {
    let s = slanted(Post::Cone, 22.0, 0.3, 0.0);
    let name = "h 22 t 0.3 round 1.02";
    for proofs in MODES {
        let out = built(name, &s.body, s.around(), ball(1.02), proofs);
        near(name, &out, 17_956.625_000, 3e-4);
    }
}

/// The same at round 1.05, whose Full check finds nothing and leaves one pair undecided at most:
/// the ring's band against the flat top beside the edge they share, not the two bands.
#[test]
fn bands_that_cross_on_the_cut_face_with_one_pair_the_check_leaves_open() {
    let s = slanted(Post::Cone, 22.0, 0.3, 0.0);
    for proofs in MODES {
        let name = format!("h 22 t 0.3 round 1.05 {proofs:?}");
        let made = run(&s.body, s.around(), ball(1.05), proofs);
        let out = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).done.body;
        let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full).unwrap());
        assert!(
            report.list.is_empty() && report.undecided.len() <= 1,
            "{name}: {report:?}"
        );
        near(&name, &out, 17_956.157_615, 3e-4);
    }
}

/// A cylinder's seam at the crease's end (row `PF7317`): the flat's plane meets the ring's band
/// beside its seam in a second branch, from the seam to the rail (0.21 mm at round 3), and without
/// it these sizes were refused, their neighbours built. The volumes with the seam at 90 degrees are
/// the same to 1e-10, up to 7e-4 from the integral.
#[test]
fn the_ring_with_its_seam_at_the_creases_end() {
    for (r, truth) in [
        (2.27, 12_338.291_078),
        (2.5, 12_331.375_532),
        (3.0, 12_312.390_430),
    ] {
        for seam in [0.0, 180.0] {
            let s = slanted(Post::Cylinder, 40.0, 0.3, seam);
            let name = format!("round {r} seam {seam}");
            for proofs in MODES {
                let out = built(&name, &s.body, s.around(), ball(r), proofs);
                near(&name, &out, truth, 1e-3);
                assert!(has_flat(&out, 40.0), "{name}");
            }
        }
    }
}

/// The wall's seam beside a crossing (row `PF7321`): the ring's band and the crease's cross on the
/// slanted face at an azimuth of 224.8 degrees, 0.04 mm from this seam. The march from the crossing
/// stopped there and the size was refused `blend_whole_rim` in both modes, where it built with the
/// seam at 0. The body is the same one, so its volume is the integral of
/// [`both_edges_past_the_rims_end`].
#[test]
fn the_ring_with_its_seam_beside_a_crossing() {
    let s = slanted(Post::Cone, 23.0, 0.3, 225.0);
    for proofs in MODES {
        let out = built("seam 225", &s.body, s.around(), ball(2.0), proofs);
        near("seam 225", &out, 18_367.689_747, 3e-4);
        assert!(has_flat(&out, 25.0));
    }
}

/// Row `PF7444`: the rails of these chamfers, whose distance is kept at every station (row
/// `PF1992`), stand within the bound each of their spans states, in both modes.
#[test]
fn the_rails_stand_within_the_bound_they_state() {
    for (post, h, d) in [
        (Post::Cone, 25.0, 4.5),
        (Post::Cylinder, 40.0, 4.0),
        (Post::Steep, 23.0, 0.5),
    ] {
        let s = slanted(post, h, 0.3, 0.0);
        let (size, section) = flat(d);
        let ask = [BlendAsk {
            edges: s.rim(),
            size,
            section,
        }];
        for proofs in MODES {
            let (read, past) = crate::roll_on::held_spans_past_their_bound(&s.body, &ask, proofs);
            assert!(read > 0, "h {h} {d} {proofs:?}");
            assert!(past.is_empty(), "h {h} {d} {proofs:?}: {past:?}");
        }
    }
}

/// The ring is one closed edge whatever the wall's seam is near: the crease's old ends parted the
/// rim, and with the seam just past one of them (181, 350 degrees) a link shorter than the rail's
/// own step round the wall was refused `blend_trim`, as was a cylinder's at `h` 41.
#[test]
fn the_ring_at_every_seam() {
    for seam in [
        0.0, 1.0, 10.0, 90.0, 181.0, 189.0, 190.0, 195.0, 270.0, 350.0, 359.0,
    ] {
        let s = slanted(Post::Cone, 25.0, 0.3, seam);
        let name = format!("seam {seam}");
        let made = run(&s.body, s.around(), flat(4.5), Proofs::Sample);
        let out = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).done.body;
        near(&name, &out, 18_519.261_23, 1e-3);
        sound(&name, &out);
    }
    let s = slanted(Post::Cylinder, 41.0, 0.3, 0.0);
    let out = built("cylinder", &s.body, s.around(), ball(6.0), Proofs::Sample);
    near("cylinder", &out, 12_272.086_79, 2e-3);
}

/// The wall's edge alone. Where the flat's own rim leaves the corner more than 10 degrees off it
/// (`h` 22.386 and up at `t` 0.3) the band ends on the flat, and past the rim's end is the ring;
/// nearer than that the flat's rim is the same edge running on, and the band ends square at the
/// corner at every size (`EndKind::AtSmooth`, the pin's too).
#[test]
fn the_wall_edge_alone_keeps_its_end() {
    for (h, r, truth, faces) in [
        (22.5, 0.5, 18_182.902_47, None),
        (22.5, 2.0, 18_159.850_39, None),
        (23.0, 2.0, 18_367.743_67, None),
        (26.0, 4.5, 19_129.748_16, None),
        (25.0, 4.0, 18_950.774_09, None),
        // either side of the 10 degree switch
        (22.39, 1.0, 18_131.458_15, None),
        (22.38, 1.0, 18_127.737_73, Some(2)),
        (22.3, 0.2, 18_097.793_07, Some(2)),
        (22.3, 2.0, 18_077.184_82, Some(2)),
        (22.0, 8.0, 17_590.967_23, Some(2)),
    ] {
        let s = slanted(Post::Cone, h, 0.3, 0.0);
        let name = format!("h {h} r {r}");
        let out = built(&name, &s.body, s.rim(), ball(r), Proofs::Sample);
        near(&name, &out, truth, 1e-3);
        // the square ends are two planes through the corners, square to the wall's edge there
        let caps = out
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Plane(p) if {
                    let z: Vec3 = p.frame().z().into();
                    z.x.abs() > 0.1
                })
            })
            .count();
        assert_eq!(caps, faces.unwrap_or(0), "{name}");
    }
}

/// The square end at `h` 22, round 8: each of the band's two rails runs on to its own place on the
/// plane through the corner square to the wall's edge, not both to one station of the ball's path.
/// With `u` the sine of the azimuth the ball's centre stands `A / (1 - t k u)` from the axis.
#[test]
fn each_rail_ends_on_the_square_plane() {
    let (h, t, r) = (22.0, 0.3_f64, 8.0);
    let s = slanted(Post::Cone, h, t, 0.0);
    let out = built("h 22 r 8", &s.body, s.rim(), ball(r), Proofs::Sample);
    let k = fmath::tan(20f64.to_radians());
    let (a, q) = ((1.0 + k * k).sqrt(), (1.0 + t * t).sqrt());
    let (top, radius) = (25.0, 20.0 - 25.0 * k);
    let high = h - top - r * q;
    let reach = radius - r * a - k * high;
    let y = (h - top) / t;
    let corner = Vec3::new((radius * radius - y * y).sqrt(), y, 0.0);
    let along = Vec3::new(0.0, t, 1.0).cross(Vec3::new(corner.x, corner.y, k * radius));
    // from the flat's middle: the foot on the cut, then the foot on the wall
    let foot = |on_wall: bool, angle: f64| {
        let (c, u) = (fmath::cos(angle), fmath::sin(angle));
        let out = reach / (1.0 - t * k * u);
        let centre = Vec3::new(out * c, out * u, high - t * out * u);
        let way = if on_wall {
            Vec3::new(c, u, k) * (1.0 / a)
        } else {
            Vec3::new(0.0, t, 1.0) * (1.0 / q)
        };
        centre + way * r
    };
    for on_wall in [false, true] {
        let (mut lo, mut hi) = (-core::f64::consts::FRAC_PI_2, 0.0);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if (foot(on_wall, mid) - corner).dot(along) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let end = foot(on_wall, lo);
        for x in [end.x, -end.x] {
            let p = Point3::new(x, end.y, end.z + top);
            assert!(
                has_vertex(&out, p, 1e-5),
                "wall {on_wall}: no vertex at {p:?}"
            );
        }
    }
}

/// The ring is for the slanted cut alone. A tower beside the post that reaches over the flat
/// comes into the prism that cuts the ring, so neither the ring nor its largest size answers; one
/// that stays below the flat changes nothing.
#[test]
fn a_face_in_the_prism_keeps_the_corners_path() {
    let s = slanted(Post::Cone, 25.0, 0.3, 0.0);
    let beside = |top: f64| {
        let foot = union(&s.body, &block([-19.0, -2.0, -5.0], [30.0, 2.0, 1.0]));
        union(&foot, &block([24.0, -2.0, 0.0], [30.0, 2.0, top]))
    };
    let (low, high) = (beside(15.0), beside(35.0));
    let edges = |b: &Brep| chain(b, &edges_at(b, &[s.wall, s.crease]));
    let out = built("below", &low, edges(&low), ball(4.5), Proofs::Sample);
    let taken = vol(&low) - vol(&out);
    let alone = vol(&s.body) - 18_936.355_43;
    assert!((taken - alone).abs() < 1e-3, "{taken}, not {alone}");
    for r in [4.5, 17.0] {
        let e = run(&high, edges(&high), ball(r), Proofs::Sample).map(|_| ());
        assert!(
            matches!(&e, Err(e) if !matches!(e, InsertError::WholeRim { .. })),
            "{r}: {e:?}"
        );
        if r > 16.0 {
            assert!(!format!("{e:?}").contains("at: Some"), "{e:?}");
        }
    }
}

/// A corner's style says how the two corners are built, and the ring has none: it stays on the
/// corners' own path, its vertex a vertex of the body as given.
#[test]
fn a_corner_pick_keeps_the_corners_path() {
    let s = slanted(Post::Cone, 25.0, 0.3, 0.0);
    let crease = edges_at(&s.body, &[s.crease])[0];
    let vertex = s.body.edge(crease).unwrap().start().id();
    let opts = BlendOptions {
        corner_at: vec![CornerAt {
            vertex,
            corner: CornerChoice::Setback,
        }],
        ..BlendOptions::default()
    };
    match apart(&s.body, &s.around(), 4.5, &opts) {
        Err(InsertError::WholeRim { .. }) => panic!("the ring took a corner's pick"),
        Err(_) => {}
        Ok(made) => {
            sound("setback", &made.done.body);
            assert_ne!(made.fills().len(), 0, "the pick was dropped");
        }
    }
}

/// Both edges chamfered on a higher cut, a little of the flat left, at sizes past 2.305 or so that
/// were refused at the corners (row PF7431): the two bands' rails on the slanted face cross inside
/// what is traced of them, but were first run on far past it, where they cross again nearer the
/// corner. Volumes by the integral.
#[test]
fn chamfers_whose_rails_cross_twice_when_run_on() {
    for (h, d, truth) in [
        (27.0, 2.31, 19_195.876_36),
        (27.0, 2.4, 19_190.518_23),
        (26.9, 2.4, 19_181.509_18),
    ] {
        let s = slanted(Post::Cone, h, 0.3, 0.0);
        let out = built("run on", &s.body, s.around(), flat(d), Proofs::Sample);
        near(&format!("h {h} chamfer {d}"), &out, truth, 2e-3);
    }
    // at h 27.1 the bands' feet meet at 2.286, so 2.4 leaves none of the slanted face
    let s = slanted(Post::Cone, 27.1, 0.3, 0.0);
    let past = run(&s.body, s.around(), flat(2.4), Proofs::Sample);
    assert!(
        matches!(past, Err(InsertError::TooLarge { .. })),
        "{:?}",
        past.err()
    );
}

/// The slanted face is used up at chamfer 6.388, where the wall's band's foot on it meets the
/// crease's.
#[test]
fn past_the_slanted_face_is_refused_by_size() {
    let s = slanted(Post::Cone, 25.0, 0.3, 0.0);
    // y on the cut, both linear in the size: the wall's band's foot from the rim's middle, the
    // crease's band's foot from the crease
    let (rim, turn) = (s.wall[1], fmath::cos(fmath::atan(0.3)));
    let most = rim / (2.0 * turn);
    assert!((most - 6.388).abs() < 5e-4, "{most}");
    // under it the round's ball passes the tightest bend of the ellipse, where planes square to the edge
    // stop cutting the band one to one, and the band is traced on the ball's centre ellipse (row
    // PF7256). Volumes by the integral
    for (how, truth) in [(flat(6.0), 18_109.939_72), (ball(12.0), 18_304.105_9)] {
        for proofs in MODES {
            let out = built("large", &s.body, s.around(), how.clone(), proofs);
            let v = vol(&out);
            assert!(
                (v - truth).abs() < 2e-3,
                "{how:?} {proofs:?}: {v}, not {truth}"
            );
        }
    }
    // nor is a smaller size named as the largest just under it, whatever the trace refuses there
    for under in [0.01, 0.05] {
        let made = run(&s.body, s.around(), flat(most - under), Proofs::Sample);
        assert!(
            !matches!(made, Err(InsertError::TooLarge { .. })),
            "{under}: {:?}",
            made.err()
        );
    }
    // past it, near or far: too large, at the place where the two feet meet, and the size named is
    // the largest just under it, which builds (row PF7256)
    for over in [most + 0.05, 9.0] {
        match run(&s.body, s.around(), flat(over), Proofs::Sample) {
            Err(InsertError::TooLarge { fits, site, .. }) => {
                assert!(fits < most && fits > most - 0.01, "{over}: {fits}");
                let at = site.unwrap().at.unwrap();
                assert!((at.y - 0.5 * rim).abs() < 1e-3, "{over}: {at:?}");
            }
            x => panic!("{over}: {:?}", x.err()),
        }
    }
    // a higher cut, whose largest round (7.650) the trace follows, names it. Both feet on the cut
    // are linear in the radius: `per` is how fast they close
    let s = slanted(Post::Cone, 27.0, 0.3, 0.0);
    let (k, t) = (fmath::tan(20f64.to_radians()), 0.3_f64);
    let (a, q) = ((1.0 + k * k).sqrt(), (1.0 + t * t).sqrt());
    let per = (a - k * q) / (1.0 - t * k) - t / q + t / ((1.0 + q) * q);
    let most = (s.wall[1] - s.crease[1]) / per;
    assert!((most - 7.650).abs() < 5e-4, "{most}");
    match run(&s.body, s.around(), ball(most + 0.1), Proofs::Sample) {
        Err(InsertError::TooLarge { fits, .. }) => {
            assert!(fits < most && fits > most - 0.01, "{fits}, not {most}");
        }
        x => panic!("{:?}", x.err()),
    }
}

/// The made faces name what they came from: the ring the wall's edge, the crease's band the
/// crease, and what is left of the flat is still the flat.
#[test]
fn the_ring_keeps_its_names() {
    let s = slanted(Post::Cone, 25.0, 0.3, 0.0);
    let crease = edges_at(&s.body, &[s.crease])[0];
    let made = run(&s.body, s.around(), ball(4.5), Proofs::Sample).unwrap();
    let from: std::collections::BTreeSet<EdgeId> =
        made.made.iter().map(scx_blend::MadeFace::edge).collect();
    assert!(from.contains(&crease) && from.len() == 2, "{from:?}");
    let old = s
        .body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.999_999 && (p.frame().origin().z - 25.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let kept = made.done.changes.faces.kept(old);
    assert_eq!(kept.len(), 1, "{kept:?}");
    assert!(made.done.body.face(kept[0]).is_some());
}

/// The rim in two pieces (the wall's seam at 90 degrees, halfway up it) and the crease, each
/// asked by itself: every band names an edge and the ask that edge is in, and the final changes
/// say the crease's band comes from the crease and the ring from the rim.
#[test]
fn separate_asks_name_their_own_edges() {
    let s = slanted(Post::Cone, 25.0, 0.3, 90.0);
    let edges = s.around();
    assert_eq!(edges.len(), 3);
    let crease = edges_at(&s.body, &[s.crease])[0];
    let made = apart(&s.body, &edges, 4.5, &BlendOptions::default()).unwrap();
    sound("apart", &made.done.body);
    near("apart", &made.done.body, 18_936.355_43, 1e-3);
    let mut of_crease = 0;
    for m in &made.made {
        assert_eq!(edges[m.ask()], m.edge(), "{m:?}");
        let from = made
            .done
            .changes
            .faces
            .created
            .iter()
            .find(|(f, _)| *f == m.face())
            .map(|(_, from)| from)
            .unwrap();
        if m.edge() == crease {
            of_crease += 1;
            assert!(from.contains(Origin::Edge(crease)), "{from:?}");
        } else {
            let of_rim = edges
                .iter()
                .any(|e| *e != crease && from.contains(Origin::Edge(*e)));
            assert!(of_rim, "{from:?}");
        }
    }
    assert_ne!(of_crease, 0);
}

/// The flat's own rim picked with the other two, as the tangent chain picks it where it leaves the
/// corners within ten degrees (row `PF8677`): its band is cut off the ring's body, down to a sliver
/// of 1e-4 mm3 on the cone of 28 degrees at `h` 23. That was refused `blend_unrolled`, and larger
/// flats `blend_corner`. The volumes are the body left as a height over the base, under the ring's
/// chord, the crease's plane and the cone from `d` in along the flat to `d` down the wall.
#[test]
fn the_flats_own_rim_picked_too() {
    for (post, h, d, truth) in [
        (Post::Steep, 23.0, 0.1, 14_795.164_615),
        (Post::Steep, 23.0, 0.5, 14_789.972_088),
        (Post::Steep, 23.0, 1.0, 14_773.961_015),
        (Post::Steep, 23.0, 3.0, 14_610.783_447),
        (Post::Cone, 22.6, 3.0, 17_924.154_077),
        (Post::Cone, 23.0, 3.0, 18_084.337_736),
        (Post::Cone, 23.0, 5.0, 17_591.553_711),
        (Post::Cylinder, 37.6, 1.0, 11_776.638_879),
        (Post::Cylinder, 38.0, 3.0, 11_660.970_041),
        (Post::Cylinder, 40.0, 5.0, 11_674.782_547),
    ] {
        let s = slanted(post, h, 0.3, 30.0);
        let (picks, own) = s.all_round();
        for proofs in MODES {
            let name = format!("h {h} chamfer {d}");
            let out = built(&name, &s.body, picks.clone(), flat(d), proofs);
            near(&name, &out, truth, 1e-3);
        }
        // the rim's own ask is the one its band names
        let apart = apart_at(&s.body, &picks, flat(d));
        let of_own: Vec<usize> = (apart.made.iter())
            .filter(|m| own.contains(&m.edge()))
            .map(scx_blend::MadeFace::ask)
            .collect();
        assert!(!of_own.is_empty(), "h {h} chamfer {d}");
        assert!(
            of_own.iter().all(|&a| own.contains(&picks[a])),
            "{of_own:?}"
        );
        near("apart", &apart.done.body, truth, 1e-3);
    }
}

/// Where each of the three bands ends: the height of the body left, at points about the axis, on
/// the ray through the crease's old end and round the circle that crosses the mitre of the wall's
/// band and the flat rim's, with the crease picked and left out, at both of its ends. A volume says
/// what was taken and not where. The heights are the least of the flat, the wall's chord, the
/// crease's plane and the rim's cone there, each by its own closed form or Newton's method; beside
/// every change of band stands a point of each.
#[test]
fn a_section_through_each_corner_shows_where_the_bands_end() {
    /// Radius, azimuth in degrees, the height with the crease picked and with it left out.
    type Row = [f64; 4];
    let cases: [(Post, f64, f64, &[Row]); 3] = [
        (
            Post::Cylinder,
            37.6,
            1.0,
            &[
                [8.7, -53.130, 39.687_997, 39.687_997],
                [8.95, -53.130, 39.729_944, 39.747_997],
                [9.3, -53.130, 39.546_376, 39.546_376],
                [8.3, -75.0, 39.855_753, 40.0],
                [9.65, -75.0, 39.35, 39.35],
                [9.65, -58.0, 39.35, 39.35],
                [9.65, -54.0, 39.291_607, 39.291_607],
                [9.65, -20.0, 37.915_647, 37.915_647],
            ],
        ),
        (
            Post::Cylinder,
            38.0,
            3.0,
            &[
                [5.0, -41.810, 38.999_994, 38.999_994],
                [6.7, -41.810, 39.236_798, 39.339_992],
                [7.5, -41.810, 39.032_481, 39.032_481],
                [8.95, -75.0, 38.05, 38.05],
                [8.95, -51.0, 38.05, 38.05],
                [8.95, -46.0, 37.957_617, 37.957_617],
                [8.95, -20.0, 36.889_961, 36.889_961],
            ],
        ),
        (
            Post::Cone,
            23.0,
            3.0,
            &[
                [5.0, -37.704, 23.917_373, 23.917_373],
                [7.4, -37.704, 24.245_468, 24.357_713],
                [8.6, -37.704, 24.072_347, 24.072_347],
                [9.851, -75.0, 23.634_416, 23.634_416],
                [9.851, -51.0, 23.634_416, 23.634_416],
                [9.851, -46.0, 23.561_854, 23.561_854],
                [9.851, -20.0, 22.781_264, 22.781_264],
            ],
        ),
    ];
    for (post, h, d, rows) in cases {
        let s = slanted(post, h, 0.3, 30.0);
        let (picks, _) = s.all_round();
        let crease = edges_at(&s.body, &[s.crease]);
        let left_out: Vec<EdgeId> = (picks.iter().copied())
            .filter(|e| !crease.contains(e))
            .collect();
        assert_eq!(left_out.len() + 1, picks.len());
        for proofs in MODES {
            for (column, edges) in [(2, &picks), (3, &left_out)] {
                let name = format!("h {h} chamfer {d} column {column}");
                let out = built(&name, &s.body, edges.clone(), flat(d), proofs);
                for row in rows {
                    let turn = row[1].to_radians();
                    for side in [1.0, -1.0] {
                        let (x, y) = (side * row[0] * fmath::cos(turn), row[0] * fmath::sin(turn));
                        for (off, solid) in [(-2e-4, true), (2e-4, false)] {
                            let p = Point3::new(x, y, row[column] + off);
                            let is = holds(&out, p);
                            assert_eq!(is, solid, "{name} {proofs:?} {row:?} side {side}");
                        }
                    }
                }
            }
        }
    }
}

/// Whether `p` is in the material of `b`.
fn holds(b: &Brep, p: Point3) -> bool {
    let mut budget = Budget::unlimited();
    match scx_bodyq::classify_point(b, p, &mut budget, &Stop::new()).unwrap() {
        scx_bodyq::PointClass::In(r) => b.region(r).unwrap().is_solid(),
        on => panic!("{p:?}: {on:?}"),
    }
}

/// Two rods of radius 5 and height 10 that stand 5e-6 into each other, far from the post, go
/// aside with the block that is in the band's way. The neck between them is left out, and its
/// record still names the line they keep once the band is on: a block laid over the line takes the record
/// away, as the neck is in the solid then. The block shares `2 sqrt 21 + 25 asin 0.4 - 8` with
/// each rod's circle.
#[test]
fn a_neck_set_aside_with_the_others_is_still_filled_by_a_later_block() {
    let s = slanted(Post::Cylinder, 37.6, 0.3, 30.0);
    let rod = |x: f64| {
        let at = frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        with_cx(|cx| cylinder(&at, mm(5.0), mm(10.0), cx))
            .unwrap()
            .body
    };
    let rods = union(&rod(100.0), &rod(110.0 - 5e-6));
    let near_by = block([10.6, -0.2, 38.65], [10.8, 0.2, 38.85]);
    let body = union(&union(&s.body, &near_by), &rods);
    assert!(body.removed_on(0).is_some(), "{:?}", body.removed());
    let two = Slanted { body, ..s };
    let (picks, _) = two.all_round();
    let over = block([102.0, -2.0, -1.0], [108.0, 2.0, 11.0]);
    let covered = 2.0 * 21.0_f64.sqrt() + 25.0 * fmath::asin(0.4) - 8.0;
    let rest = 11_776.638_879 + vol(&near_by) + 500.0 * core::f64::consts::PI;
    for proofs in MODES {
        let name = format!("{proofs:?}");
        let made = run(&two.body, picks.clone(), flat(1.0), proofs)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let out = &made.done.body;
        assert_eq!(out.removed(), two.body.removed(), "{name}");
        assert_eq!(out.removed_on(0), two.body.removed_on(0), "{name}");
        near(&name, out, rest, 1e-3);
        let filled = union(out, &over);
        assert!(filled.removed().is_empty(), "{:?}", filled.removed());
        near(&name, &filled, rest + 288.0 - 20.0 * covered, 1e-3);
    }
}

/// The body's other solids are not the picks': the cone's tool runs on past its band's feet, and a
/// block of its own in its way went with no word (0.6 clear of the post, below the prism that was
/// checked). It stays, faces and all, there and right over the flat.
#[test]
fn a_solid_beside_the_post_goes_through_untouched() {
    let s = slanted(Post::Cylinder, 37.6, 0.3, 30.0);
    let (_, own) = s.all_round();
    for (lo, hi) in [
        ([10.6, -0.2, 38.65], [10.8, 0.2, 38.85]),
        ([-1.0, -9.0, 40.5], [1.0, -8.0, 41.5]),
    ] {
        let block = block(lo, hi);
        let body = union(&s.body, &block);
        assert_eq!(body.lumps().count(), 2);
        let two = Slanted { body, ..s };
        let (picks, rim) = two.all_round();
        assert_eq!(rim.len(), own.len());
        let beside: Vec<FaceId> = (two.body.faces())
            .filter(|f| {
                let b = f.bounding_box().unwrap();
                (b.min().z > hi[2] - 1.5) && (b.max().z < hi[2] + 1e-3) && {
                    let m = b.mid();
                    (0..3).all(|i| {
                        let m = [m.x, m.y, m.z][i];
                        m > lo[i] - 1e-3 && m < hi[i] + 1e-3
                    })
                }
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(beside.len(), 6);
        for proofs in MODES {
            let name = format!("beside {lo:?} {proofs:?}");
            let made = run(&two.body, picks.clone(), flat(1.0), proofs)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let out = &made.done.body;
            sound(&name, out);
            assert_eq!(out.lumps().count(), 2, "{name}");
            near(&name, out, 11_776.638_879 + vol(&block), 1e-3);
            for &f in &beside {
                let now: Vec<FaceId> = (out.faces().map(scx_brep::Face::id))
                    .filter(|&g| {
                        let from = made.done.changes.faces.origins(g);
                        from.map_or(g == f, |os| os.contains(Origin::Face(f)))
                    })
                    .collect();
                assert_eq!(now.len(), 1, "{name}: {f:?} is {now:?}");
                assert!(made.made.iter().all(|m| m.face() != now[0]), "{name}");
            }
        }
    }
}

/// `b` and beside it, apart from it, what is in space with no solid.
fn with(b: &Brep, loose: &Brep) -> Brep {
    scx_brep::compound(&[b, loose], &Document::default())
        .unwrap()
        .0
}

/// A vertex in space.
fn point(at: [f64; 3]) -> Brep {
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(at[0], at[1], at[2])))
        .unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.lone_vertices.push(v);
    d.add_shell(shell).unwrap();
    d.finish(&Document::default()).unwrap().0
}

/// A straight wire of 2 along x.
fn wire(at: [f64; 3]) -> Brep {
    let mut d = Draft::new();
    let from = Point3::new(at[0], at[1], at[2]);
    let ends = [0.0, 2.0].map(|x| {
        d.add_vertex(VertexRecord::new(from + Vec3::new(x, 0.0, 0.0)))
            .unwrap()
    });
    let e = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(Line::new(from, Vec3::X).unwrap()),
                interval: Extent1d::new(0.0, 2.0).unwrap(),
            },
            ends,
        ))
        .unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(e);
    d.add_shell(shell).unwrap();
    d.finish(&Document::default()).unwrap().0
}

/// One face of a cube of 2, alone.
fn sheet(at: [f64; 3]) -> Brep {
    let cube = block(at, at.map(|x| x + 2.0));
    let gone: Vec<FaceId> = cube.faces().skip(1).map(scx_brep::Face::id).collect();
    cube.without_faces(&gone, &Document::default()).unwrap()
}

/// How many faces have no solid, wires and lone vertices `b` has.
fn in_space(b: &Brep) -> [usize; 3] {
    let sheets = b.faces().filter(|f| {
        !scx_brep::FaceSide::BOTH
            .iter()
            .any(|&s| f.shell(s).region().is_solid())
    });
    let count = |of: &dyn Fn(scx_brep::Shell<'_>) -> usize| b.shells().map(of).sum();
    [
        sheets.count(),
        count(&|s| s.wires().count()),
        count(&|s| s.lone_vertices().count()),
    ]
}

/// What is in the body with no solid, a vertex, a wire or a sheet, stays as it is or the picks are
/// refused by name; it went with no word where a block in the cone's way was set aside, which only a
/// solid can be. Clear of the cuts it stays, with the block beside it too where that is in no cut's
/// way (the flat's own rim left out), as the ring built without the rim has always kept it. A vertex
/// or a wire over the flat, in the way itself, went with no word there too.
#[test]
fn what_is_in_space_stays_or_is_refused_by_name() {
    let s = slanted(Post::Cylinder, 37.6, 0.3, 30.0);
    let beside = union(&s.body, &block([10.6, -0.2, 38.65], [10.8, 0.2, 38.85]));
    let (far, over) = ([70.0, 0.0, 0.0], [0.0, -9.0, 41.0]);
    for (kind, thing) in [(0, sheet as fn([f64; 3]) -> Brep), (1, wire), (2, point)] {
        for (post, at, own, kept) in [
            (&s.body, far, true, true),
            (&beside, far, true, false),
            (&s.body, over, true, false),
            (&s.body, far, false, true),
            (&beside, far, false, true),
            (&s.body, over, false, false),
        ] {
            let two = Slanted {
                body: with(post, &thing(at)),
                ..s
            };
            let was = in_space(&two.body);
            assert_eq!(was[kind], 1, "{was:?}");
            for proofs in MODES {
                let picks = if own { two.all_round().0 } else { two.around() };
                let name = format!("kind {kind} at {at:?} own rim {own} {proofs:?}");
                match run(&two.body, picks, flat(1.0), proofs) {
                    Ok(made) => {
                        assert!(kept, "{name}");
                        let out = &made.done.body;
                        assert_eq!(in_space(out), was, "{name}");
                        assert_eq!(out.lumps().count(), post.lumps().count(), "{name}");
                    }
                    Err(InsertError::WholeRim {
                        cause: KeepError::Loose,
                        ..
                    }) => assert!(!kept, "{name}"),
                    // a face over the flat, the rim not picked: the corners' own path answers
                    Err(e) => assert!(!kept && !own && kind == 0, "{name}: {e:?}"),
                }
            }
        }
    }
}

/// A solid that touches the post at one vertex is kept with it, alone and with a block set aside: no
/// solid is lost and the band takes what it takes off the post alone.
#[test]
fn a_solid_touching_at_a_vertex_goes_with_the_post() {
    let s = slanted(Post::Cylinder, 37.6, 0.3, 30.0);
    let foot = (s.body.vertices())
        .map(scx_brep::Vertex::point)
        .find(|p| p.z == 0.0)
        .unwrap();
    // the seam's foot, at 30 degrees: the block's own corner there lies outside the wall's tangent
    let touching = block([foot.x, foot.y, -2.0], [foot.x + 2.0, foot.y + 2.0, 0.0]);
    let loose = block([10.6, -0.2, 38.65], [10.8, 0.2, 38.85]);
    let doc = Document::default();
    for others in [vec![&touching], vec![&touching, &loose]] {
        let all: Vec<&Brep> = [&s.body].into_iter().chain(others).collect();
        let two = Slanted {
            body: scx_brep::compound(&all, &doc).unwrap().0,
            ..s
        };
        assert_eq!(two.body.region_contacts().len(), 1);
        for proofs in MODES {
            let name = format!("{} solids {proofs:?}", all.len());
            let made = run(&two.body, two.all_round().0, flat(1.0), proofs)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let out = &made.done.body;
            assert_eq!(out.lumps().count(), all.len(), "{name}");
            let beside: f64 = all.iter().skip(1).map(|b| vol(b)).sum();
            near(&name, out, 11_776.638_879 + beside, 1e-3);
        }
    }
}

/// A block on the post's own wall, in what the cone's tool takes past its band and under the prism:
/// refused naming a face of it. Lower down it is clear, and the band takes what it takes off the
/// post alone.
#[test]
fn a_block_on_the_wall_beside_the_flats_rim_is_refused_or_clear() {
    let s = slanted(Post::Cylinder, 37.6, 0.3, 30.0);
    let on_wall = |z: [f64; 2]| Slanted {
        body: union(&s.body, &block([-0.2, -10.8, z[0]], [0.2, -9.5, z[1]])),
        ..s
    };
    for proofs in MODES {
        let near_rim = on_wall([38.65, 38.85]);
        let refused = run(&near_rim.body, near_rim.all_round().0, flat(1.0), proofs);
        let Err(InsertError::WholeRim {
            cause: KeepError::Beside { face },
            ..
        }) = refused
        else {
            panic!("{proofs:?}: {:?}", refused.map(|m| vol(&m.done.body)));
        };
        let b = near_rim.body.face(face).unwrap().bounding_box().unwrap();
        assert!(b.min().z > 38.6 && b.max().z < 38.9, "{b:?}");

        let low = on_wall([38.0, 38.3]);
        let out = built("low", &low.body, low.all_round().0, flat(1.0), proofs);
        let (taken, alone) = (vol(&low.body) - vol(&out), vol(&s.body) - 11_776.638_879);
        assert!((taken - alone).abs() < 1e-3, "{taken}, not {alone}");
    }
}

/// Where the bands take the whole slanted face, all three picks are refused naming the size at which
/// they just leave some of it, and here that size builds. It speaks of the slanted face alone: a
/// smaller size may still be refused for a mitre elsewhere.
#[test]
fn the_size_named_with_the_flats_own_rim_builds() {
    let s = slanted(Post::Cone, 27.0, 0.3, 30.0);
    let (picks, _) = s.all_round();
    let refused = run(&s.body, picks.clone(), flat(4.0), Proofs::Sample);
    let Err(InsertError::TooLarge { fits, .. }) = refused else {
        panic!("{refused:?}");
    };
    assert!((fits - 2.476).abs() < 0.01, "{fits}");
    built("the size named", &s.body, picks, flat(fits), Proofs::Sample);
}
