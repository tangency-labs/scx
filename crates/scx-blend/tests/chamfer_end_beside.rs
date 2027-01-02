// Written for solidcorex. Apache-2.0.
//! A blend whose one end face, carried on, passes the other end beside the blend (issue 3242).
//!
//! The plate is 30 high, from `y = 0` to `y = 12`, and ends flat at `x = long`. At its other end
//! stands a post or a ball. The lower edge at `y = 0` is blended, and the post's side is carried on
//! into the plate. A post that leans away from the plate reaches furthest at the bottom, so it can
//! pass the flat end there and stay clear of it on the chamfer above. A ball can pass it in the
//! middle and stay clear of it all round. The body then kept a bump outside the plate.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, GeomError, InsertError, Size, SurfaceExtension, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, block, cylinder, extrude, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// What stands at the plate's end.
#[derive(Clone, Copy, Debug)]
enum Stands {
    /// A post of radius 6.5 whose axis runs through `(-2.5, 6, 0)` along `(-lean, 0, 1)`, its seam
    /// turned round it by `seam` degrees.
    Post { lean: f64, seam: f64 },
    /// A ball about `(-2.5, 3, 3)` through the origin.
    Ball,
    /// A hollow of the same ball.
    Hollow,
}

impl Stands {
    /// Where its side toward the plate's flat end stands at `y`, `z`.
    fn x(self, y: f64, z: f64) -> f64 {
        match self {
            // the section at `z` is an ellipse, longer in `x` than the post is thick
            Self::Post { lean, .. } => {
                let across = 6.5 * 6.5 - (y - 6.0) * (y - 6.0);
                (across * (1.0 + lean * lean)).sqrt() - lean * z - 2.5
            }
            Self::Ball | Self::Hollow => {
                (24.25 - (y - 3.0) * (y - 3.0) - (z - 3.0) * (z - 3.0)).sqrt() - 2.5
            }
        }
    }
}

struct Plate {
    long: f64,
    stands: Stands,
    body: Brep,
    /// The lower edge at `y = 0`.
    edge: EdgeId,
    /// The side of what stands at the end.
    round: FaceId,
}

/// The box between two corners.
fn slab(from: [f64; 3], to: [f64; 3], doc: Document) -> Brep {
    let [x, y, z] = from;
    let size = [to[0] - x, to[1] - y, to[2] - z].map(mm);
    let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    block(&frame, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

impl Plate {
    fn new(long: f64, stands: Stands) -> Self {
        let doc = Document::default();
        let plate = slab([-2.5, 0.0, 0.0], [long, 12.0, 30.0], doc);
        let mut plain = PlainCx::new();
        let round = match stands {
            Stands::Post { lean, seam } => {
                let axis = Vec3::new(-lean, 0.0, 1.0);
                let (s, c) = fmath::sin_cos(seam.to_radians());
                let foot = Point3::new(-2.5 + 10.0 * lean, 6.0, -10.0);
                let frame = Frame::new(foot, axis, Vec3::new(c, s, 0.0)).unwrap();
                let post = cylinder(&frame, mm(6.5), mm(60.0), &mut plain.cx(&doc))
                    .unwrap()
                    .body;
                let level = slab([-50.0, -50.0, 0.0], [50.0, 50.0, 30.0], doc);
                both(&post, &level, BooleanOp::Intersect, doc)
            }
            Stands::Ball | Stands::Hollow => {
                let frame = Frame::new(Point3::new(-2.5, 3.0, 3.0), Vec3::Z, Vec3::X).unwrap();
                sphere(&frame, mm(24.25_f64.sqrt()), &mut plain.cx(&doc))
                    .unwrap()
                    .body
            }
        };
        let op = if matches!(stands, Stands::Hollow) {
            BooleanOp::Subtract
        } else {
            BooleanOp::Union
        };
        let body = both(&plate, &round, op, doc);
        // the end stays flat where the round reaches past it
        let past = slab([long, -50.0, -50.0], [long + 100.0, 50.0, 50.0], doc);
        let body = both(&body, &past, BooleanOp::Subtract, doc);
        // of the lower edges on `y = 0`, the one that ends on the flat end
        let edge = body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
                    ends.iter().all(|p| p.y.abs() < 1e-7 && p.z.abs() < 1e-7)
                        && ends.iter().any(|p| (p.x - long).abs() < 1e-7)
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id();
        let round = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Cylinder(_) | Surface::Sphere(_))
                    && f.uses().any(|u| {
                        let ends = u.edge().ends();
                        let at = body.edge(edge).unwrap().ends();
                        ends.iter().any(|v| at.contains(v))
                    })
            })
            .map(|f: Face<'_>| f.id())
            .unwrap();
        Self {
            long,
            stands,
            body,
            edge,
            round,
        }
    }

    /// The post of the issue, leaning by 0.05 away from the plate.
    fn post(long: f64) -> Self {
        Self::new(
            long,
            Stands::Post {
                lean: 0.05,
                seam: 0.0,
            },
        )
    }

    /// What a chamfer of `a` on the bottom and `b` on the side takes: `long - x(y, z)` over the
    /// triangle `y / a + z / b < 1`, by Simpson's rule both ways.
    fn taken(&self, a: f64, b: f64) -> f64 {
        const N: u32 = 512;
        let n = f64::from(N);
        let weigh = |i: u32| match i {
            0 | N => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let mut sum = 0.0;
        for i in 0..=N {
            let y = a * f64::from(i) / n;
            let high = b * (1.0 - f64::from(i) / n);
            let across: f64 = (0..=N)
                .map(|j| weigh(j) * (self.long - self.stands.x(y, high * f64::from(j) / n)))
                .sum();
            sum += weigh(i) * across * high / (3.0 * n);
        }
        sum * a / (3.0 * n)
    }

    /// Where the leaning post, carried on, first reaches the flat end on the bottom.
    fn neck(&self) -> f64 {
        let Stands::Post { lean, .. } = self.stands else {
            panic!("no post");
        };
        let x = self.long + 2.5;
        6.0 - (6.5 * 6.5 - x * x / (1.0 + lean * lean)).sqrt()
    }

    fn blended(
        &self,
        size: Size,
        section: Section,
        extension: SurfaceExtension,
        proofs: Proofs,
    ) -> Result<f64, InsertError> {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![self.edge],
            size,
            section,
        };
        let opts = BlendOptions {
            surface_extension: extension,
            ..BlendOptions::default()
        };
        let out = blend_with(&self.body, &[ask], &opts, &mut cx)?.done.body;
        let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        assert!(report.list.is_empty(), "{report:?}");
        assert!(report.undecided.is_empty(), "{report:?}");
        Ok(vol(&self.body) - vol(&out))
    }

    /// What the chamfer of `d` takes off, its body a clean solid.
    fn chamfered(&self, d: f64, proofs: Proofs) -> Result<f64, InsertError> {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        self.blended(size, Section::Chord, SurfaceExtension::default(), proofs)
    }

    #[track_caller]
    fn holds(&self, d: f64, proofs: Proofs) {
        let (long, truth) = (self.long, self.taken(d, d));
        let got = self
            .chamfered(d, proofs)
            .unwrap_or_else(|e| panic!("{long} long, {d} {proofs:?}: {e:?}"));
        assert!(
            (got - truth).abs() < 1e-5,
            "{long} long, {:?}, {d} {proofs:?}: {got}, not {truth}",
            self.stands
        );
    }

    /// `got` is refused with a size short of the neck by less than `by`, on the edge and for the
    /// post.
    #[track_caller]
    fn named(&self, d: f64, got: Result<f64, InsertError>, by: f64) -> f64 {
        let neck = self.neck();
        match got {
            Err(InsertError::Geom {
                cause: GeomError::PassesOverEndFace { edge, face, fits },
                ..
            }) => {
                assert_eq!((edge, face), (self.edge, self.round), "{d}");
                assert!(fits <= neck && fits > neck - by, "{d}: {fits}, not {neck}");
                fits
            }
            other => panic!("{} long, {:?}, {d}: {other:?}", self.long, self.stands),
        }
    }
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// Simpson's rule against the closed form of an upright post.
#[test]
fn the_sum_is_the_closed_form() {
    let r = 6.5_f64;
    for (long, d) in [(3.9, 4.0), (5.0, 8.0), (5.0, 11.0)] {
        let plate = Plate::new(
            long,
            Stands::Post {
                lean: 0.0,
                seam: 0.0,
            },
        );
        let e = d - 6.0;
        let root = |u: f64| (r * r - u * u).sqrt();
        let disc = |u: f64| 0.5 * (u * root(u) + r * r * fmath::asin(u / r));
        let cube = |u: f64| root(u) * root(u) * root(u) / 3.0;
        let truth =
            0.5 * (long + 2.5) * d * d - e * (disc(e) - disc(-6.0)) - (cube(e) - cube(-6.0));
        let got = plate.taken(d, d);
        assert!(
            (got - truth).abs() < 1e-6,
            "{long} long, {d}: {got}, {truth}"
        );
    }
}

/// The issue's plate. From 8.4 on the ends no longer cross on the chamfer, only on the bottom.
#[test]
fn a_chamfer_that_leaves_a_bump_past_the_flat_end_is_refused_with_the_size_that_fits() {
    let plate = Plate::post(3.9);
    for proofs in BOTH {
        plate.holds(4.0, proofs);
        for d in [5.0, 8.0, 8.6, 9.0, 10.0, 11.0, 11.9] {
            let fits = plate.named(d, plate.chamfered(d, proofs), 1e-3);
            plate.holds(fits, proofs);
        }
    }
}

#[test]
fn a_plate_the_post_does_not_reach_past_is_chamfered_whole() {
    // the post reaches x = 4.0081 on the bottom
    for long in [4.009, 5.0] {
        let plate = Plate::post(long);
        for proofs in BOTH {
            for d in [4.0, 8.0, 10.0, 11.0] {
                plate.holds(d, proofs);
            }
        }
    }
}

/// The post's seam in the edges and in what is carried on.
#[test]
fn the_seam_s_place_does_not_change_the_answer() {
    for seam in [45.0, 90.0, 180.0, 247.0, 292.7, 330.0, 359.0] {
        let stands = Stands::Post { lean: 0.05, seam };
        let plate = Plate::new(3.9, stands);
        plate.holds(4.0, Proofs::Prove);
        plate.named(10.0, plate.chamfered(10.0, Proofs::Prove), 1e-3);
        Plate::new(5.0, stands).holds(10.0, Proofs::Prove);
    }
}

/// Only the length on the bottom decides: the post never passes the flat end on the side.
#[test]
fn a_chamfer_of_two_lengths_is_told_by_the_one_on_the_bottom() {
    let plate = Plate::post(3.9);
    let bottom = plate
        .body
        .edge(plate.edge)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| match plate.body.face(f).unwrap().surface() {
            Surface::Plane(p) => p.frame().z().z.abs() > 0.5,
            _ => false,
        })
        .unwrap();
    let cut = |a: f64, b: f64, proofs| {
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(a),
            second: mm(b),
            along: bottom,
        });
        plate.blended(size, Section::Chord, SurfaceExtension::default(), proofs)
    };
    for proofs in BOTH {
        for (a, b) in [(4.0, 4.0), (4.0, 10.0), (4.0, 20.0), (4.5, 2.0)] {
            let (got, truth) = (cut(a, b, proofs).unwrap(), plate.taken(a, b));
            assert!((got - truth).abs() < 1e-5, "{a} {b}: {got}, not {truth}");
        }
        for (a, b) in [(10.0, 4.0), (10.0, 14.0), (8.0, 20.0)] {
            let got = cut(a, b, proofs);
            assert!(
                matches!(
                    got,
                    Err(InsertError::Geom {
                        cause: GeomError::EndsCross { .. } | GeomError::PassesOverEndFace { .. },
                        ..
                    })
                ),
                "{a} {b} {proofs:?}: {got:?}"
            );
        }
    }
}

/// The ball reaches `x = 2.4244` at `y = z = 3`. On a plate 2.4 long it passes the flat end within
/// 0.49 of there, which lies below a chamfer of 6.7 and no longer meets it.
#[test]
fn a_ball_that_passes_the_flat_end_in_the_middle_only_is_refused_too() {
    for proofs in BOTH {
        let plate = Plate::new(2.4, Stands::Ball);
        for d in [6.0, 6.7, 6.8] {
            let got = plate.chamfered(d, proofs);
            assert!(
                matches!(
                    got,
                    Err(InsertError::Geom {
                        cause: GeomError::EndsCross { .. },
                        ..
                    })
                ),
                "{d} {proofs:?}: {got:?}"
            );
        }
        plate.holds(5.0, proofs);
        let plate = Plate::new(2.43, Stands::Ball);
        for d in [5.0, 6.0, 6.8] {
            plate.holds(d, proofs);
        }
    }
}

/// A ball that passes the flat end by less than the resolution, 1e-5, leaves nothing there, and one that
/// passes it by more does.
#[test]
fn a_ball_past_the_flat_end_by_less_than_the_resolution_is_no_bump() {
    let reach = 24.25_f64.sqrt() - 2.5;
    for proofs in BOTH {
        for by in [0.0, 1e-6, 5e-6, 9.9e-6] {
            Plate::new(reach - by, Stands::Ball).holds(6.7, proofs);
        }
        for by in [1.01e-5, 2e-5, 1e-4] {
            let got = Plate::new(reach - by, Stands::Ball).chamfered(6.7, proofs);
            assert!(
                matches!(
                    got,
                    Err(InsertError::Geom {
                        cause: GeomError::EndsCross { .. },
                        ..
                    })
                ),
                "{by:e} {proofs:?}: {got:?}"
            );
        }
    }
}

/// The hollow breaks through the flat end where the ball passes it, and a chamfer of 6.7 takes all of
/// that hole. Its wall looks away from what is taken, so nothing is carried on and nothing stands out.
#[test]
fn a_hollow_through_the_flat_end_is_no_bump() {
    let plate = Plate::new(2.4, Stands::Hollow);
    let doc = Document::default();
    for d in [6.7, 6.8] {
        let corners = [[0.0, 0.0], [d, 0.0], [0.0, d]].map(|[y, z]| Point2::new(y, z));
        let sides = [[0, 1], [1, 2], [2, 0]]
            .map(|[i, j]: [usize; 2]| Segment::line(corners[i], corners[j]));
        let region = Region::new(sides.to_vec(), vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let span = Span::new(mm(-10.0), mm(10.0));
        let wedge = extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let left = both(&plate.body, &wedge, BooleanOp::Subtract, doc);
        let truth = vol(&plate.body) - vol(&left);
        for proofs in BOTH {
            let got = plate.chamfered(d, proofs).unwrap();
            assert!((got - truth).abs() < 1e-6, "{d}: {got}, not {truth}");
        }
    }
}

/// A round lies lower than a chamfer between its rails, so on the plate of 3.9 its own ends cross. On
/// one of 4 they do not, and the post carried on passes the flat end by 0.008 on the bottom. The size
/// named for a round keeps a wider margin.
#[test]
fn a_round_that_leaves_a_bump_is_refused_too() {
    let rounded = |plate: &Plate, r: f64, proofs| {
        let size = Size::Radius(mm(r));
        plate.blended(size, Section::Circle, SurfaceExtension::Follow, proofs)
    };
    let (short, long) = (Plate::post(4.0), Plate::post(5.0));
    for proofs in BOTH {
        for r in [8.0, 10.0, 11.0] {
            let fits = short.named(r, rounded(&short, r, proofs), 0.02);
            rounded(&short, fits, proofs).unwrap();
        }
        rounded(&long, 10.0, proofs).unwrap();
    }
}
