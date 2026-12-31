// Written for solidcorex. Apache-2.0.
//! A chamfer that ends on a curved end face, where the floor under it is split by a line (#3241).
//!
//! The plate is 30 high. Its outline runs from `(0, 0)` to `(long, 0)`, `(long, 12)` and `(0, 12)`,
//! and an arc of 6.5 about `(-2.5, 6)` closes it the long way round. The floor `z = 0` is split
//! along a line from `(2, 0)`, so the lower edge at `y = 0` is in two pieces, each on a floor of its
//! own. The arc's cylinder is carried on over the chamfer. It is past `x = 2` at `y = 1.31` and
//! ended the first piece alone, which left a step at `x = 2`: the plate of 3.9 lost 69.40 to a
//! chamfer of 8.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, GeomError, InsertError, Size, blend_with};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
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
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const R: f64 = 6.5;
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

struct Plate {
    long: f64,
    to: [f64; 2],
    body: Brep,
    /// The two pieces of the lower edge at `y = 0`.
    edges: Vec<EdgeId>,
}

impl Plate {
    /// The plate with its floor split from `(2, 0)` to `to`.
    fn new(long: f64, to: [f64; 2]) -> Self {
        let q = Point2::new;
        let segments = vec![
            Segment::line(q(0.0, 0.0), q(long, 0.0)),
            Segment::line(q(long, 0.0), q(long, 12.0)),
            Segment::line(q(long, 12.0), q(0.0, 12.0)),
            Segment::arc(q(-2.5, 6.0), q(0.0, 12.0), q(0.0, 0.0), Sense::Forward),
        ];
        let doc = Document::default();
        let region = Region::new(segments, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(30.0));
        let whole = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let along = Vec3::new(to[0] - 2.0, to[1], 0.0);
        let at = Point3::new(2.0, 0.0, 0.0);
        let cut = Surface::Plane(Plane::new(
            Frame::new(at, along.cross(Vec3::Z), along).unwrap(),
        ));
        let floor = whole
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().z.abs() > 0.5 && p.frame().origin().z.abs() < 1e-9)
            })
            .unwrap()
            .id();
        let body = split_faces(
            &whole,
            &[floor],
            &[Tool::Surface(&cut)],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let edges: Vec<EdgeId> = body
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let p = curve.point(interval.mid());
                    p.y.abs() < 1e-9 && p.z.abs() < 1e-9 && p.x > 1e-6 && p.x < long - 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), 2);
        Self {
            long,
            to,
            body,
            edges,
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

    /// What the chamfer of `d` takes off, its body a clean solid.
    fn chamfered(&self, d: f64, proofs: Proofs) -> Result<f64, InsertError> {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: self.edges.clone(),
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        };
        let out = blend_with(&self.body, &[ask], &BlendOptions::default(), &mut cx)?
            .done
            .body;
        let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        assert!(report.list.is_empty(), "{report:?}");
        assert!(report.undecided.is_empty(), "{report:?}");
        Ok(vol(&self.body) - vol(&out))
    }
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// Where the outer rail leaves the second floor onto the far side, the chamfer is built with the
/// volume of the edge in one piece.
#[test]
fn an_edge_on_two_floors_ends_as_one() {
    for (long, to, sizes) in [
        (3.9, [3.9, 4.0], [1.0, 2.0, 4.0]),
        (3.9, [3.9, 1.0], [1.0, 2.0, 4.0]),
        (5.0, [5.0, 4.0], [2.0, 4.0, 8.0]),
        (5.0, [5.0, 8.0], [1.0, 2.0, 8.0]),
    ] {
        let plate = Plate::new(long, to);
        for d in sizes {
            for proofs in BOTH {
                let truth = plate.taken(d);
                let got = plate
                    .chamfered(d, proofs)
                    .unwrap_or_else(|e| panic!("{long} long to {to:?}, {d} {proofs:?}: {e:?}"));
                assert!(
                    (got - truth).abs() < 1e-5 * truth.max(1.0),
                    "{long} long to {to:?}, {d} {proofs:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// On the plate of 3.9 the cylinder carried on is past the far side from `y = 4.86` on, so a chamfer
/// of 8 is in two pieces. It is refused on the first piece and for the arc's cylinder, wherever the
/// line across the floor runs.
#[test]
fn a_chamfer_the_end_face_parts_is_refused() {
    for to in [
        [3.9, 1.0],
        [3.9, 4.0],
        [3.9, 8.0],
        [3.0, 12.0],
        [2.0, 12.0],
        [1.0, 12.0],
    ] {
        let plate = Plate::new(3.9, to);
        for proofs in BOTH {
            let got = plate.chamfered(8.0, proofs);
            let Err(InsertError::Geom {
                cause:
                    GeomError::RunOut { edge, face, .. }
                    | GeomError::PassesOverEndFace { edge, face, .. },
                ..
            }) = got
            else {
                panic!("to {:?} {proofs:?}: {got:?}", plate.to);
            };
            assert!(plate.edges.contains(&edge), "{to:?}: {edge:?}");
            let on = plate.body.face(face).unwrap();
            assert!(matches!(on.surface(), Surface::Cylinder(_)), "{to:?}");
        }
    }
}
