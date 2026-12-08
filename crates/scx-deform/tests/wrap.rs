// Written for solidcorex. Apache-2.0.
//! The wrap of an emboss tool body by the bend (research 86, tasks `FE5a`/`FE5b`), judged
//! against closed forms. The tool is a prism of a profile drawn in the plane `u = r` of the
//! bend's frame (`v` round, `w` along the axis), extruded along `u` to `rr`; the bend at the
//! neutral radius `d = r` lays the profile on the cylinder of radius `r` keeping its lengths.
//!
//! Truths: the volume is the profile's area times `|rr^2 - r^2| / 2r` (the Jacobian is
//! `u / d`); every slanted edge is the exact helix to its recorded accuracy, and its pcurve
//! on the footprint and the cap is the exact helix line in the cylinder's uv; the helicoid
//! and arc walls are the bend of the source wall by definition; the contract holds; a
//! profile past half a turn is refused by name; and two runs give the same content.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::{Contacts, contract};
use scx_curve::Curve2;
use scx_deform::{DeformError, DeformRefusal, deform};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Bend, Surface, VolumeMap};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The bend's frame, leaning off every world axis.
fn skew() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

fn bend(d: f64) -> Bend {
    Bend::new(skew(), Length::from_mm(d)).unwrap()
}

/// The local `(u, v, w)` of a world point in the skew frame.
fn local(p: Point3) -> [f64; 3] {
    let f = skew();
    let q = p - f.origin();
    [q.dot(*f.x()), q.dot(*f.y()), q.dot(*f.z())]
}

/// The emboss tool: `segments` (in `(v, w)`) in the plane `u = r`, extruded to `u = rr`.
fn tool(segments: Vec<Segment>, r: f64, rr: f64) -> Brep {
    holed(segments, vec![], r, rr)
}

/// The tool of a profile with holes.
fn holed(segments: Vec<Segment>, holes: Vec<Vec<Segment>>, r: f64, rr: f64) -> Brep {
    let doc = Document::default();
    let f = skew();
    // z along local u, x along local v, so y is local w.
    let frame = Frame::new(f.origin(), *f.x(), *f.y()).unwrap();
    let region = Region::new(segments, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(r.min(rr)), Length::from_mm(r.max(rr)));
    made::extrude(&region, &frame, span, &doc).unwrap().body
}

fn polygon(points: &[[f64; 2]]) -> Vec<Segment> {
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn circle(c: [f64; 2], radius: f64) -> Vec<Segment> {
    vec![Segment::circle(
        Point2::new(c[0], c[1]),
        radius,
        Sense::Forward,
    )]
}

fn run(body: &Brep, d: f64) -> Result<Brep, DeformError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = deform(body, &VolumeMap::Bend(bend(d)), &mut cx)?;
    contract(&done.body, &mut cx, Contacts::Refused).unwrap_or_else(|e| panic!("contract: {e:?}"));
    Ok(done.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The slanted parallelogram of the application's slanted profile: area 15.
const SLANT: [[f64; 2]; 4] = [[-2.0, 5.0], [1.0, 5.0], [2.0, 10.0], [-1.0, 10.0]];

/// Raised (`rr > r`) and sunk or in a bore (`rr < r`), on walls of radius 10 and 8.
const DEPTHS: [(f64, f64); 4] = [(10.0, 11.0), (10.0, 9.0), (8.0, 7.0), (8.0, 9.5)];

/// The wrapped volume: area times `|rr^2 - r^2| / 2r`.
fn wrapped(area: f64, r: f64, rr: f64) -> f64 {
    area * (rr * rr - r * r).abs() / (2.0 * r)
}

#[track_caller]
fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got}, want {want}"
    );
}

#[test]
fn slanted_and_curved_profiles_wrap_to_the_analytic_volume() {
    let profiles: [(&str, Vec<Segment>, f64); 4] = [
        ("slant", polygon(&SLANT), 15.0),
        (
            "rectangle",
            polygon(&[[-2.0, 5.0], [2.0, 5.0], [2.0, 10.0], [-2.0, 10.0]]),
            20.0,
        ),
        ("circle", circle([0.0, 7.5], 2.0), PI * 4.0),
        (
            // A half disc on a slanted chord: an arc wall and a helicoid wall.
            "half disc",
            vec![
                Segment::line(Point2::new(-1.5, 6.0), Point2::new(1.5, 8.0)),
                Segment::arc(
                    Point2::new(0.0, 7.0),
                    Point2::new(1.5, 8.0),
                    Point2::new(-1.5, 6.0),
                    Sense::Forward,
                ),
            ],
            PI * (1.5_f64 * 1.5 + 1.0) / 2.0,
        ),
    ];
    for (name, segs, area) in &profiles {
        for (r, rr) in DEPTHS {
            let body = tool(segs.clone(), r, rr);
            let bent = run(&body, r).unwrap_or_else(|e| panic!("{name} {r} {rr}: {e}"));
            assert_eq!(bent.faces().count(), body.faces().count());
            close(vol(&bent), wrapped(*area, r, rr), 1e-9, name);
        }
    }
}

/// The exact helix of the source line through `a` and `b` (local `(u, v, w)`) at the line's
/// fraction `f`, by the bend's formula `(u cos(v/d), u sin(v/d), w)`.
fn helix_point(a: [f64; 3], b: [f64; 3], f: f64, d: f64) -> Point3 {
    let p = [0, 1, 2].map(|i| a[i] + (b[i] - a[i]) * f);
    let (u, th, w) = (p[0], p[1] / d, p[2]);
    let fr = skew();
    fr.origin() + *fr.x() * (u * cos(th)) + *fr.y() * (u * sin(th)) + *fr.z() * w
}

#[test]
fn a_holed_profile_wraps_to_the_analytic_volume() {
    // A slanted parallelogram round a circular hole: area 15 - pi.
    let hole = vec![Segment::circle(Point2::new(0.0, 7.5), 1.0, Sense::Reversed)];
    for (r, rr) in DEPTHS {
        let body = holed(polygon(&SLANT), vec![hole.clone()], r, rr);
        let bent = run(&body, r).unwrap_or_else(|e| panic!("{r} {rr}: {e}"));
        close(vol(&bent), wrapped(15.0 - PI, r, rr), 1e-9, "holed");
    }
}

#[test]
fn slanted_edges_are_the_exact_helix_and_their_pcurves_exact() {
    for (r, rr) in DEPTHS {
        let body = tool(polygon(&SLANT), r, rr);
        let bent = run(&body, r).unwrap();
        let mut helices = 0;
        for e0 in body.edges() {
            let EdgeShape::Curve { curve, interval } = &e0.geometry().shape else {
                continue;
            };
            let (a, b) = (
                local(curve.point(interval.min())),
                local(curve.point(interval.max())),
            );
            // Slanted: in a plane u = const, moving in both v and w.
            let slanted = (a[0] - b[0]).abs() < 1e-9
                && (a[1] - b[1]).abs() > 1e-9
                && (a[2] - b[2]).abs() > 1e-9;
            if !slanted {
                continue;
            }
            helices += 1;
            let e1 = bent.edge(e0.id()).unwrap();
            let EdgeShape::Curve {
                curve: c1,
                interval: i1,
            } = &e1.geometry().shape
            else {
                panic!("collapsed");
            };
            let acc = e1.accuracy().unwrap().acc.reveal_length().mm();
            assert!(acc <= 1e-3, "{acc}");
            // The image parameter is an increasing affine one of the source's, so the
            // source's fraction f is the image's.
            let at = |f: f64| i1.min() + (i1.max() - i1.min()) * f;
            for i in 0..=64 {
                let f = f64::from(i) / 64.0;
                let gap = c1.point(at(f)).distance(helix_point(a, b, f, r));
                assert!(gap <= acc, "{gap} > {acc}");
            }
            // Its uses: on the footprint and cap cylinders the exact helix line in uv, on
            // the helicoid wall the source pcurve carried; each on the exact helix.
            let mut cylinders = 0;
            for u in e1.uses() {
                let UseGeom::Pcurve { curve: p, interval } = u.geom() else {
                    panic!("{:?}", u.geom());
                };
                assert_eq!(interval, i1);
                let bound = u.bound().map_or(0.0, |b| b.acc.reveal_length().mm());
                let surface = u.face().surface();
                match surface {
                    Surface::Cylinder(_) => {
                        cylinders += 1;
                        assert!(matches!(p, Curve2::AngleLine(_)), "{p:?}");
                    }
                    // The source's own pcurve on the side plane, reparametrised.
                    Surface::Procedural(_) => {}
                    other => panic!("{other:?}"),
                }
                assert!(bound <= acc * (1.0 + 1e-9) + 1e-12, "{bound} {acc}");
                for i in 0..=32 {
                    let f = f64::from(i) / 32.0;
                    let on = surface.point(p.point(at(f)));
                    let exact = on.distance(helix_point(a, b, f, r));
                    assert!(exact <= 1e-9, "{exact}");
                    assert!(on.distance(c1.point(at(f))) <= bound + 1e-12);
                }
            }
            assert_eq!(cylinders, 1);
        }
        assert_eq!(helices, 4, "{r} {rr}");
    }
}

#[test]
fn a_helicoid_wall_is_the_bend_of_its_source_wall() {
    let body = tool(polygon(&SLANT), 10.0, 11.0);
    let bent = run(&body, 10.0).unwrap();
    let map = VolumeMap::Bend(bend(10.0));
    let mut walls = 0;
    for f0 in body.faces() {
        let f1 = bent.face(f0.id()).unwrap();
        if !matches!(f1.surface(), Surface::Procedural(_)) {
            continue;
        }
        walls += 1;
        let b = f0.uv_box().unwrap();
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    b.x_min() + b.x_length() * f64::from(i) / 8.0,
                    b.y_min() + (b.y_max() - b.y_min()) * f64::from(j) / 8.0,
                );
                let want = map.map(f0.surface().point(uv));
                assert!(f1.surface().point(uv).distance(want) <= 1e-12);
            }
        }
    }
    // The two slanted sides; the round sides' walls are planes.
    assert_eq!(walls, 2);
}

#[test]
fn a_wrap_past_half_a_turn_is_refused() {
    // v from -33 to 33 at d = 10: past pi d either way.
    let body = tool(
        polygon(&[[-33.0, 5.0], [33.0, 5.0], [34.0, 10.0], [-32.0, 10.0]]),
        10.0,
        11.0,
    );
    match run(&body, 10.0) {
        Err(DeformError::Refused(DeformRefusal::OutsideDomain { .. })) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_wrap_is_deterministic() {
    let body = tool(polygon(&SLANT), 10.0, 11.0);
    let (a, b) = (run(&body, 10.0).unwrap(), run(&body, 10.0).unwrap());
    // A procedural surface compares by address (`content` module), so each wall is
    // compared by its points, every other face and every edge by content.
    for e in a.edges() {
        assert!(e.same_content(b.edge(e.id()).unwrap()));
    }
    for f in a.faces() {
        let g = b.face(f.id()).unwrap();
        if let (Surface::Procedural(_), Surface::Procedural(_)) = (f.surface(), g.surface()) {
            let bx = f.uv_box().unwrap();
            assert_eq!(Some(bx), g.uv_box());
            for i in 0..=16 {
                let t = f64::from(i) / 16.0;
                let uv = Point2::new(
                    bx.x_min() + bx.x_length() * t,
                    bx.y_min() + (bx.y_max() - bx.y_min()) * (1.0 - t),
                );
                assert_eq!(f.surface().point(uv), g.surface().point(uv));
            }
        } else {
            assert!(f.same_content(g), "{:?}", f.id());
        }
    }
}
