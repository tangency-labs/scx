// Written for solidcorex. Apache-2.0.
//! A blend whose one end face is carried on over the other end and back (issue 3094).
//!
//! The plate is 30 high. Its outline runs from `(0, 0)` to `(long, 0)`, `(long, 12)` and `(0, 12)`,
//! and an arc of 6.5 about `(-2.5, 6)` closes it the long way round. The lower edge at `y = 0` is
//! blended. The arc's cylinder is carried on into the plate and reaches `x = 4` at `y = 6`, so on a
//! shorter plate it leaves by the far side and comes back in. A chamfer whose outer rail is past
//! that place is in two pieces, and was built as one face that crossed itself.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, GeomError, InsertError, Size, SurfaceExtension, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const R: f64 = 6.5;
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub(crate) struct Plate {
    long: f64,
    pub(crate) body: Brep,
    /// The lower edge at `y = 0`, its parts in order from the cylinder.
    pub(crate) edges: Vec<EdgeId>,
    /// The arc's cylinder.
    round: FaceId,
}

impl Plate {
    fn new(long: f64) -> Self {
        Self::turned(long, 0.0)
    }

    /// The plate turned about `z` by `degrees`, which moves the cylinder's seam along the arc.
    fn turned(long: f64, degrees: f64) -> Self {
        Self::parted(long, &[], degrees)
    }

    /// The plate with its side at `y = 0` parted at each of `at`, turned about `z` by `degrees`.
    pub(crate) fn parted(long: f64, at: &[f64], degrees: f64) -> Self {
        let (s, c) = (
            fmath::sin(degrees.to_radians()),
            fmath::cos(degrees.to_radians()),
        );
        let q = |x: f64, y: f64| Point2::new(x * c - y * s, x * s + y * c);
        let mut from = q(0.0, 0.0);
        let mut segments = vec![];
        for &x in at.iter().chain([&long]) {
            let to = q(x, 0.0);
            segments.push(Segment::line(from, to));
            from = to;
        }
        let (right, left) = (q(long, 12.0), q(0.0, 12.0));
        segments.extend([
            Segment::line(from, right),
            Segment::line(right, left),
            Segment::arc(q(-2.5, 6.0), left, q(0.0, 0.0), Sense::Forward),
        ]);
        let doc = Document::default();
        let region = Region::new(segments, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(30.0));
        let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        Self::of(body, long, degrees)
    }

    /// The plate `body`, turned about `z` by `degrees`.
    pub(crate) fn of(body: Brep, long: f64, degrees: f64) -> Self {
        let (s, c) = (
            fmath::sin(degrees.to_radians()),
            fmath::cos(degrees.to_radians()),
        );
        // the lower edges on the line y = 0, by the place of their middle along it
        let mut found: Vec<(f64, EdgeId)> = body
            .edges()
            .filter_map(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let p = curve.point(interval.mid());
                let (x, y) = (p.x * c + p.y * s, p.y * c - p.x * s);
                (y.abs() < 1e-9 && p.z < 1.0 && x < long - 1e-6).then_some((x, e.id()))
            })
            .collect();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == R))
            .unwrap()
            .id();
        Self {
            long,
            body,
            edges: found.into_iter().map(|(_, e)| e).collect(),
            round,
        }
    }

    /// What a chamfer of `d` takes: `(long - x) (d - y)` over `y` from 0 to `d`, with the end at
    /// `x = sqrt(R^2 - (y - 6)^2) - 2.5`. In closed form, for a chamfer in one piece.
    fn taken(&self, d: f64) -> f64 {
        let e = d - 6.0;
        let root = |u: f64| (R * R - u * u).sqrt();
        let disc = |u: f64| 0.5 * (u * root(u) + R * R * fmath::asin(u / R));
        let cube = |u: f64| root(u) * root(u) * root(u) / 3.0;
        0.5 * (self.long + 2.5) * d * d - e * (disc(e) - disc(-6.0)) - (cube(e) - cube(-6.0))
    }

    /// Where the carried on cylinder first reaches the far side.
    pub(crate) fn neck(&self) -> f64 {
        let x = self.long + 2.5;
        6.0 - (R * R - x * x).sqrt()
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
            edges: self.edges.clone(),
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
        // the two ends of a plate 4 long touch, which no reading in numbers decides
        let touches = (self.long - 4.0).abs() < 1e-6;
        assert!(touches || report.undecided.is_empty(), "{report:?}");
        Ok(vol(&self.body) - vol(&out))
    }

    /// What the chamfer of `d` takes off, its body a clean solid.
    pub(crate) fn chamfered(&self, d: f64, proofs: Proofs) -> Result<f64, InsertError> {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        self.blended(size, Section::Chord, SurfaceExtension::default(), proofs)
    }

    /// What the round of `r` takes off where it ends on the end face carried on.
    fn rounded(&self, r: f64, proofs: Proofs) -> Result<f64, InsertError> {
        let size = Size::Radius(mm(r));
        self.blended(size, Section::Circle, SurfaceExtension::Follow, proofs)
    }

    #[track_caller]
    pub(crate) fn holds(&self, d: f64, proofs: Proofs) {
        let (long, truth) = (self.long, self.taken(d));
        let got = self
            .chamfered(d, proofs)
            .unwrap_or_else(|e| panic!("{long} long, {d} {proofs:?}: {e:?}"));
        assert!(
            (got - truth).abs() < 1e-6,
            "{long} long, {d} {proofs:?}: {got}, not {truth}"
        );
    }

    /// The size a refusal of `got` names: on the edge, for the cylinder it runs over.
    #[track_caller]
    pub(crate) fn named(&self, d: f64, got: Result<f64, InsertError>) -> f64 {
        match got {
            Err(InsertError::Geom {
                cause: GeomError::PassesOverEndFace { edge, face, fits },
                ..
            }) => {
                assert!(self.edges.contains(&edge), "{d}: {edge:?}");
                assert_eq!(face, self.round, "{d}");
                fits
            }
            other => panic!("{} long, {d}: {other:?}", self.long),
        }
    }

    /// The chamfer of `d` is refused with a size just short of the neck, and that size is right.
    #[track_caller]
    fn refuses(&self, d: f64, proofs: Proofs) {
        let fits = self.named(d, self.chamfered(d, proofs));
        let neck = self.neck();
        assert!(
            fits <= neck && fits > neck - 1e-3,
            "{} long, {d} {proofs:?}: {fits}, not {neck}",
            self.long
        );
        self.holds(fits, proofs);
    }
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The closed form against the integral by the middle of many strips.
#[test]
fn the_closed_form_is_the_strips_sum() {
    for (long, d) in [(3.9, 4.0), (5.0, 4.0), (5.0, 8.0), (5.0, 11.9)] {
        let n = 200_000;
        let step = d / f64::from(n);
        let sum: f64 = (0..n)
            .map(|i| {
                let y = (f64::from(i) + 0.5) * step;
                let x = (R * R - (y - 6.0) * (y - 6.0)).sqrt() - 2.5;
                (long - x) * (d - y) * step
            })
            .sum();
        let got = Plate::new(long).taken(d);
        assert!((got - sum).abs() < 1e-7, "{long} long, {d}: {got}, {sum}");
    }
}

#[test]
fn a_chamfer_cut_in_two_by_its_end_face_is_refused_with_the_size_that_fits() {
    let plate = Plate::new(3.9);
    for proofs in BOTH {
        // the outer rail does not meet the cylinder on the plate, refused before
        for d in [5.0, 6.0, 7.0] {
            plate.refuses(d, proofs);
        }
        // it meets it beyond the neck: a faulty body before
        for d in [7.2, 8.0, 9.0, 10.0, 11.0, 11.9] {
            plate.refuses(d, proofs);
        }
        for d in [4.0, 4.8] {
            plate.holds(d, proofs);
        }
    }
}

#[test]
fn a_shorter_plate_is_refused_too() {
    let plate = Plate::new(3.5);
    for proofs in BOTH {
        for d in [8.0, 10.0, 11.0, 11.9] {
            plate.refuses(d, proofs);
        }
        plate.holds(3.0, proofs);
    }
}

#[test]
fn a_plate_longer_than_the_end_face_reaches_is_chamfered_whole() {
    let plate = Plate::new(5.0);
    for proofs in BOTH {
        for d in [4.0, 6.0, 8.0, 10.0, 11.0, 11.9] {
            plate.holds(d, proofs);
        }
    }
}

/// The cylinder's seam in the arc, by its ends and in what is carried on.
#[test]
fn the_seam_s_place_does_not_change_the_answer() {
    for degrees in [37.0, 67.0, 90.0, 113.2, 180.0, 270.0] {
        let plate = Plate::turned(3.9, degrees);
        for d in [8.0, 11.9] {
            plate.refuses(d, Proofs::Prove);
        }
        plate.holds(4.0, Proofs::Prove);
        Plate::turned(5.0, degrees).holds(8.0, Proofs::Prove);
    }
}

/// Ends that come nearer than the resolution and do not pass each other by it leave the chamfer
/// whole: it narrows to a point at most. The far side of the plate 4 long touches the cylinder.
#[test]
fn a_chamfer_that_narrows_and_is_not_cut_in_two_is_built() {
    for proofs in BOTH {
        for d in [7.0, 8.0, 9.0, 11.9] {
            Plate::new(4.0).holds(d, proofs);
        }
        for over in [1e-9, 1e-6, 1e-5, 1e-3] {
            Plate::new(4.0 + over).holds(8.0, proofs);
        }
        for short in [1e-5, 1e-3] {
            let got = Plate::new(4.0 - short).chamfered(8.0, proofs);
            assert!(
                matches!(
                    got,
                    Err(InsertError::Geom {
                        cause: GeomError::EndsCross { .. } | GeomError::PassesOverEndFace { .. },
                        ..
                    })
                ),
                "{short:e} short, {proofs:?}: {got:?}"
            );
        }
    }
}

/// A round narrows to a point beside the same end face, and is built too.
#[test]
fn a_round_that_narrows_to_a_point_is_built() {
    for proofs in BOTH {
        for r in [7.0, 9.0, 10.5] {
            for over in [0.0, 1e-9, 1e-6] {
                let got = Plate::new(4.0 + over).rounded(r, proofs);
                // longer by 1e-3, it takes that much more of its section
                let wide = Plate::new(4.0 + 1e-3).rounded(r, proofs).unwrap();
                let quarter = core::f64::consts::FRAC_PI_4;
                let want = wide - (1e-3 - over) * r * r * (1.0 - quarter);
                assert!(
                    matches!(got, Ok(v) if (want - v).abs() < 1e-6),
                    "{r} on {over:e}, {proofs:?}: {got:?}, not {want}"
                );
            }
        }
    }
}

/// A cone in place of the arc, 6.5 at the bottom and 8 at the top, 30 up, that shows on the far side
/// of a plate 4.1 long above `z = 2`. A chamfer of 11.9 is in two pieces beside it, and each is made.
/// What it takes is `int int (4.1 - x) dz dy` over `y + z < 11.9`, `x` the cone's, where above zero.
#[test]
fn a_chamfer_in_two_pieces_beside_an_end_that_shows_on_the_far_side_is_built() {
    let (doc, long, d) = (Document::default(), 4.1, 11.9);
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let frame = |x: f64, y: f64| Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(long + 2.5), mm(12.0), mm(30.0)];
    let block = scx_make::block(&frame(-2.5, 0.0), size, &mut cx)
        .unwrap()
        .body;
    let cone = scx_make::cone(&frame(-2.5, 6.0), [mm(6.5), mm(8.0)], mm(30.0), &mut cx)
        .unwrap()
        .body;
    let body = boolean(&block, &cone, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let on_edge = |p: Point3| p.y.abs() < 1e-7 && p.z.abs() < 1e-7;
    let edge = (body.edges())
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                on_edge(curve.point(interval.min())) && on_edge(curve.point(interval.max()))
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let round = (body.faces())
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    let plate = Plate {
        long,
        body,
        edges: vec![edge],
        round,
    };
    let n = 1500;
    let step = d / f64::from(n);
    let mut want = 0.0;
    for i in 0..n {
        for j in 0..n - i {
            let (y, z) = ((f64::from(i) + 0.5) * step, (f64::from(j) + 0.5) * step);
            let r = 6.5 + 0.05 * z;
            let x = (r * r - (y - 6.0) * (y - 6.0)).sqrt() - 2.5;
            // half of the cells on the slope
            let part = if i + j == n - 1 { 0.5 } else { 1.0 };
            want += part * (long - x).max(0.0) * step * step;
        }
    }
    for proofs in BOTH {
        let got = plate.chamfered(d, proofs).unwrap();
        assert!((got - want).abs() < 1e-3, "{proofs:?}: {got}, not {want}");
    }
}

/// A round that ends on the same end face carried on is cut in two by it as the chamfer is.
#[test]
fn a_round_cut_in_two_by_its_end_face_is_refused_too() {
    let (short, long) = (Plate::new(3.9), Plate::new(5.0));
    for proofs in BOTH {
        for r in [8.0, 10.0, 11.0] {
            let fits = short.named(r, short.rounded(r, proofs));
            assert!(fits < short.neck() && fits > 4.8, "{r} {proofs:?}: {fits}");
            short.rounded(fits, proofs).unwrap();
        }
        long.rounded(8.0, proofs).unwrap();
    }
}
