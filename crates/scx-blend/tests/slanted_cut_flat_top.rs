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
    BlendAsk, BlendOptions, Blended, Chamfer, CornerAt, CornerChoice, InsertError, Size, blend,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Origin};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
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
        Post::Cylinder => {
            scx_make::cylinder(&up, mm(10.0), mm(40.0), cx)
                .unwrap()
                .body
        }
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
            // two bands crossing on the border of both, which Prove's intersector refuses here
            // (row PF7255)
            if proofs == Proofs::Prove && t == 0.1 {
                continue;
            }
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
            assert_ne!(made.fills.len(), 0, "the pick was dropped");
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
