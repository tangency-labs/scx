// Written for solidcorex. Apache-2.0.
//! The plan's reads at a chain's end, on faces whose parameters are sheared (row `PF7319`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve2, Line2};
use scx_make::{Span, block as block_at, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let off = |e: &scx_brep::Edge| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body
        .edges()
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap();
    assert!(off(&e) < 1e-6, "no edge at {at:?}");
    e.id()
}

fn round(body: &Brep, at: Point3, r: f64, settings: &Settings) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    Ok(blend(body, &[ask], &mut cx)?.done.body)
}

const SLANT: f64 = 0.4;
/// Where the bottom meets the parabolic side, and how wide that side is.
const SEAM: f64 = 5.85;
const WIDE: f64 = 2.0;

/// The block over `x` from 0 to a side leaning by [`SLANT`], 10 high and 10 long, its bottom
/// running on smoothly into a parabolic side of radius 2 at the seam, all scaled by `g`.
fn block(g: f64) -> Brep {
    let doc = Document::default();
    let rise = 0.25 * WIDE * WIDE / (1.0 + SLANT * SLANT);
    let q = |x: f64, y: f64| Point2::new(x * g, y * g);
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(SEAM, 0.0)),
        Segment::parabola(
            q(SEAM, 0.0),
            q(SEAM + 0.5 * WIDE, 0.0),
            q(SEAM + WIDE, rise),
        ),
        Segment::line(q(SEAM + WIDE, rise), q(SEAM + WIDE, 10.0)),
        Segment::line(q(SEAM + WIDE, 10.0), q(0.0, 10.0)),
        Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let span = Span::new(mm(0.0), mm(10.0 * g));
    let straight = extrude(&region, &Frame::WORLD, span, &mut cx).unwrap().body;
    let mut d = straight.edit();
    let slant = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-SLANT, 0.0, 1.0),
        Point3::ORIGIN,
    );
    d.transform(&slant, &doc).unwrap();
    let slanted = d.finish(&doc).unwrap().0;
    let at = Frame::new(
        p(0.0, -g, -g),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [20.0, 12.0, 12.0].map(|x| mm(x * g));
    let far = block_at(&at, size, &mut cx).unwrap().body;
    boolean(&slanted, &far, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body
}

/// `body` ([`block`] at scale `g`) with its parabolic side's parameters leaning `lean` along
/// the side from one of its long edges to the other: the same points, the uses' images exact.
fn leaning(body: &Brep, g: f64, lean: f64) -> Result<Brep, String> {
    let face = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap();
    let rise = 0.25 * WIDE * WIDE / (1.0 + SLANT * SLANT);
    let (first, long) = (-lean - 1.0, lean + 12.0);
    let row = |i: usize, z: f64| {
        let (u, y) = [(0.0, 0.0), (0.5, 0.0), (1.0, rise)][i];
        let z = z + lean * u;
        p(g * (SEAM + WIDE * u - SLANT * z), g * y, g * z).to_array()
    };
    let (bend, rule) = (
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
    );
    let ends = [first, first + long];
    let across = (0..3).flat_map(|i| ends.map(|z| row(i, z))).collect();
    let along = ends
        .iter()
        .flat_map(|&z| (0..3).map(move |i| row(i, z)))
        .collect();
    let surfaces = [
        NurbsSurface::new(
            bend.clone(),
            rule.clone(),
            Net::new(3, 2, across).unwrap(),
            None,
        )
        .unwrap(),
        NurbsSurface::new(rule, bend, Net::new(2, 3, along).unwrap(), None).unwrap(),
    ];
    // the one whose normal is on the old surface's side
    let old = face.surface().clone();
    let at = |q: Point3| {
        let (x, z) = (q.x / g, q.z / g);
        let u = (x + SLANT * z - SEAM) / WIDE;
        [u, (z - lean * u - first) / long]
    };
    let mid = face.uv_box().unwrap().mid();
    let side = old.normal(mid, [Approach::Above; 2]).unwrap().as_vec();
    let [u, v] = at(old.point(mid));
    let n = Surface::Nurbs(Arc::new(surfaces[0].clone()))
        .normal(Point2::new(u, v), [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let swapped = n.dot(side) < 0.0;
    let [plain, turned] = surfaces;
    let surface = Surface::Nurbs(Arc::new(if swapped { turned } else { plain }));
    let mut loops = face.record().loops.clone();
    for l in &mut loops {
        for u in &mut l.uses {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                panic!()
            };
            let (t0, t1) = (interval.min(), interval.max());
            let end = |t: f64| {
                let [a, b] = at(old.point(curve.point(t)));
                if swapped {
                    Point2::new(b, a)
                } else {
                    Point2::new(a, b)
                }
            };
            let (a, b) = (end(t0), end(t1));
            let rate = (b - a) * (1.0 / (t1 - t0));
            let line = Line2::new(a - rate * t0, rate).unwrap();
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: *interval,
            };
            u.bound = None;
        }
    }
    let id = face.id();
    let mut draft = body.clone().into_draft();
    {
        let rec = draft.face_mut(id).unwrap();
        rec.surface = surface;
        rec.loops = loops;
    }
    let b = draft
        .finish(&Document::default())
        .map_err(|u| format!("{:?}", u.cause))?
        .0;
    Ok(b)
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-9).unwrap();
    volume(
        b,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value)
}

/// The round of `r` on the left bottom edge of `body`, checked as a solid: its volume in the
/// block's own units and its number of faces.
fn rounded(body: &Brep, g: f64, r: f64, proofs: Proofs) -> Result<(f64, usize), InsertError> {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let out = round(body, p(0.0, 0.0, 5.0 * g), r * g, &settings)?;
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "r {r} {proofs:?}: {report:?}");
    // the plan's reads at the chain's end are marked where they were sampled, and only there
    let marked = scx_brep::op::decided(&out)
        .iter()
        .any(|&(_, owed)| owed == Owed::EndReads);
    assert_eq!(marked, proofs == Proofs::Sample, "r {r} {proofs:?}");
    Ok((vol(&out) / (g * g * g), out.faces().count()))
}

/// A round whose rail crosses part way along onto a side of radius 2 at the seam rolls on over
/// it at 1.9 and is too large for it at 2.02 and 2.2, however the side's parameters lean: the
/// points are the same. Leaning 1e8 the side's curvature read 0.91 for its 0.5 in the pin's
/// form before row `PF7319` (`end_tight`'s
/// `a_shear_of_the_parameters_changes_nothing` holds that reading); such a round does not
/// finish, so the leans here are those the march takes.
#[test]
fn a_leaning_round_beyond_changes_nothing() {
    for g in [1.0, 0.05] {
        let straight = block(g);
        for (lean, proofs) in [
            (0.0, Proofs::Sample),
            (0.0, Proofs::Prove),
            (1.0, Proofs::Prove),
            (1e4, Proofs::Sample),
        ] {
            let body = leaning(&straight, g, lean).unwrap();
            let what = format!("scale {g}, lean {lean}, {proofs:?}");
            let (v, faces) = rounded(&body, g, 1.9, proofs).unwrap();
            assert_eq!(faces, 9, "{what}");
            assert!((v - 571.505_457_3).abs() < 1e-6, "{what}: {v}");
            for r in [2.02, 2.2] {
                let refused = rounded(&body, g, r, proofs).unwrap_err();
                assert!(
                    matches!(refused, InsertError::TooLarge { .. }),
                    "{what}, r {r}: {refused:?}"
                );
            }
        }
    }
}

/// Leaning 1e4, one search for a foot on the side takes some 160,000 units. The marches past the two
/// end faces ask for the same few points, each searched for once: the round took 1,364,150 units when
/// each time it was asked for was paid.
#[test]
fn a_leaning_side_is_searched_once_for_each_point() {
    let body = leaning(&block(1.0), 1.0, 1e4).unwrap();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(0.0, 0.0, 5.0))],
        size: Size::Radius(mm(1.9)),
        section: Section::Circle,
    };
    let work = blend(&body, &[ask], &mut cx).unwrap().done.report.work;
    assert!(work < 600_000, "{work}");
}
