// Written for solidcorex. Apache-2.0.
//! A slanted end of a bar with a leaning bore cut open by it, moved out until the bore comes through
//! another side of the bar (PF11936). The edges that run up to the end are splines that turn away past
//! their own runs, as fitted trims do. Moved a little, the end is where the bar cut there has it.
//! Moved on through the bore's other mouth, the end's outline crosses itself: two faces went through
//! each other. That is refused, or right.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::{Motion, move_faces};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

/// The bar less its bore: the bore's axis through `at` (at height -20) along `(lean, 1)`, its radius,
/// and the end's normal and place along it; how the splines turn away and what they record.
struct Part {
    at: [f64; 2],
    lean: [f64; 2],
    r: f64,
    normal: Vec3,
    place: f64,
    by: Vec3,
    held: f64,
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    let bar = scx_mass::RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, bar, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

impl Part {
    /// The bar with its bore, whole.
    fn whole(&self) -> Brep {
        let doc = Document::default();
        let p = Point2::new;
        let outline = vec![
            Segment::line(p(-12.0, -6.0), p(12.0, -6.0)),
            Segment::line(p(12.0, -6.0), p(12.0, 4.0)),
            Segment::Cubic {
                start: p(12.0, 4.0),
                c1: p(5.0, 9.0),
                c2: p(-3.0, 1.0),
                end: p(-12.0, 6.0),
            },
            Segment::line(p(-12.0, 6.0), p(-12.0, -6.0)),
        ];
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        let f = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let span = Span::new(mm(-9.0), mm(9.0));
        let bar = extrude(&region, &f, span, &mut PlainCx::new().cx(&doc)).unwrap();
        let axis = Vec3::new(self.lean[0], self.lean[1], 1.0);
        let x = Vec3::X - axis * (axis.x / axis.dot(axis));
        let f = Frame::new(Point3::new(self.at[0], self.at[1], -20.0), axis, x).unwrap();
        let bore = cylinder(&f, mm(self.r), mm(44.0), &doc).unwrap().body;
        both(&bar.body, &bore, BooleanOp::Subtract)
    }

    /// The bar cut off `d` past the end's place.
    fn cut(&self, whole: &Brep, d: f64) -> Brep {
        let n = self.normal * (1.0 / self.normal.length());
        let x = Vec3::X - n * n.x;
        let x = x * (1.0 / x.length());
        let corner = Point3::ORIGIN + n * (self.place + d - 80.0) - (x + n.cross(x)) * 60.0;
        let f = Frame::new(corner, n, x).unwrap();
        let keep = block(&f, [mm(120.0), mm(120.0), mm(80.0)], &Document::default());
        both(whole, &keep.unwrap().body, BooleanOp::Intersect)
    }

    /// The end of a bar cut off there.
    fn end(&self, b: &Brep) -> FaceId {
        let n = self.normal * (1.0 / self.normal.length());
        let on = |s: &Surface| match s {
            Surface::Plane(p) => {
                let f = p.frame();
                let off = (f.origin() - Point3::ORIGIN).dot(n) - self.place;
                f.z().as_vec().cross(n).length() < 1e-9 && off.abs() < 1e-7
            }
            _ => false,
        };
        b.faces().find(|f| on(f.surface())).unwrap().id()
    }

    /// `b` with every spline or line that ends on the face `end` turned away past its own run.
    fn turned(&self, b: &Brep, end: FaceId) -> Brep {
        let rim = |e: &scx_brep::Edge<'_>| e.fins().any(|u| u.face == end);
        let on: Vec<_> = b
            .edges()
            .filter(rim)
            .flat_map(scx_brep::Edge::ends)
            .collect();
        let mut d = b.edit();
        for e in b.edges().filter(|e| !rim(e)) {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if !e.ends().iter().any(|v| on.contains(v)) {
                continue;
            }
            let (a, z) = (interval.min(), interval.max());
            let spline = match curve {
                Curve::Nurbs(c) => (**c).clone(),
                Curve::Line(_) => {
                    let w = z - a;
                    let inner = [a - 0.5 * w, a, 0.5 * (a + z), z, z + 0.5 * w];
                    let knots: Vec<f64> = [&[a - w; 4][..], &inner, &[z + w; 4]].concat();
                    let points = (1..10)
                        .map(|i| {
                            curve
                                .point(knots[i..i + 3].iter().sum::<f64>() / 3.0)
                                .to_array()
                        })
                        .collect();
                    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
                }
                _ => continue,
            };
            let (deg, knots) = (spline.degree(), spline.knots());
            let past = |i: usize| knots[i] >= z || knots[i + deg + 1] <= a;
            if !(0..spline.points().len()).any(past) {
                continue;
            }
            let points = spline.points().iter().enumerate();
            let points = points
                .map(|(i, q)| {
                    let by = if past(i) { self.by } else { Vec3::ZERO };
                    [q[0] + by.x, q[1] + by.y, q[2] + by.z]
                })
                .collect();
            let weights = spline.weights().map(<[f64]>::to_vec);
            let knots = KnotVector::new(deg, knots.to_vec()).unwrap();
            let geom = d.edge_mut(e.id()).unwrap();
            geom.shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, weights).unwrap())),
                interval: *interval,
            };
            geom.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(self.held)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let made = d.finish(&Document::default()).map_err(|u| u.cause);
        made.unwrap().0
    }

    /// The end moved out: by `little`, built and as the bar cut there, and by `through`, that or
    /// refused; and so with its plane stored as a net (`net`).
    fn moves(&self, little: f64, through: f64, net: bool) {
        let whole = self.whole();
        let part = self.cut(&whole, 0.0);
        let end = self.end(&part);
        let part = self.turned(&part, end);
        let part = if net { netted(&part, end) } else { part };
        let n = self.normal * (1.0 / self.normal.length());
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for d in [little, through] {
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = move_faces(&part, &[end], Motion::Translate(n * d), &mut cx);
                let made = match made {
                    Ok(made) => made.body,
                    Err(_) if d > little => continue,
                    Err(e) => panic!("{proofs:?} by {d}: {e:?}"),
                };
                let full = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(
                    full.list.is_empty() && full.undecided.is_empty(),
                    "{proofs:?} by {d}: {:?} open {:?}",
                    full.list,
                    full.undecided
                );
                let (v, want) = (volume(&made), volume(&self.cut(&whole, d)));
                assert!(
                    (v - want).abs() <= 1e-5,
                    "{proofs:?} by {d}: {v} for {want}"
                );
            }
        }
    }
}

/// `b` with its plane face `f` stored as a net that reaches far past it.
fn netted(b: &Brep, f: FaceId) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    let wide = Extent2d::from_bounds(-90.0, -90.0, 90.0, 90.0).unwrap();
    let net = b.face(f).unwrap().surface().to_nurbs(&wide).unwrap();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The bore goes on through the flat side beside the end: its ellipse on the end crosses a line.
#[test]
fn an_end_moved_until_its_bore_opens_a_flat_side() {
    let part = Part {
        at: [4.58414, 1.36437],
        lean: [-0.258501, -0.0589492],
        r: 3.36113,
        normal: Vec3::new(0.654326, -0.622713, 0.429051),
        place: -2.06102,
        by: Vec3::new(-0.54246, 0.80669, -0.14275),
        held: 2.76e-6,
    };
    part.moves(0.01, 0.6684, false);
    part.moves(0.01, 0.6684, true);
}

/// It goes on through the side under the cubic: its ellipse crosses a traced spline.
#[test]
fn an_end_moved_until_its_bore_opens_a_curved_side() {
    let part = Part {
        at: [-2.79888, 3.03535],
        lean: [0.134351, -0.134376],
        r: 1.66697,
        normal: Vec3::new(-0.229038, -0.945305, -0.232252),
        place: -1.83759,
        by: Vec3::new(-0.0085137, -0.0072335, 0.0102335),
        held: 7.53e-9,
    };
    part.moves(0.01, 0.5825, false);
    part.moves(0.01, 0.5825, true);
}
