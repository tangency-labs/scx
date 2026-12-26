// Written for solidcorex. Apache-2.0.
//! `tight_box` against closed forms (research 74 §22, BW2): bodies of known extent, trimmed
//! patches whose extent is known, the pin's `issue_1054` and `issue_1799` cases judged against
//! the exact values (not the pin's output), and the memo's rules.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::similar_names
)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_6, TAU};
use std::sync::Arc;

use scx_bodyq::{
    BodyqError, TightBox, tight_body_box, tight_body_boxes, tight_box, tight_box_charged,
    tight_boxes,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceRecord, LoopRecord,
    RegionId, ShellId, ShellRecord, UseGeom, UvSide, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, Ellipse, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::eft::two_prod;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Sphere, Surface, Torus, pcurve_of};
use scx_testkit::bodies::{Kind, generate};

// ---- helpers -------------------------------------------------------------------------------

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn generated(kind: Kind, seed: u64, size: usize) -> Brep {
    finish(generate(kind, seed, size).unwrap().draft)
}

/// Runs `f` with a context over a fresh scratch.
fn with_cx<R>(scratch: &mut Scratch, settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, settings, scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn tight(body: &Brep, e: Entity) -> Extent3d {
    let mut scratch = Scratch::new();
    with_cx(&mut scratch, &Settings::new(), |cx| {
        tight_box(body, e, cx).unwrap()
    })
}

fn corners(b: &Extent3d) -> [f64; 6] {
    let (l, h) = (b.min(), b.max());
    [l.x, l.y, l.z, h.x, h.y, h.z]
}

fn zone(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

/// `got` holds `truth` and exceeds it by at most `slack` on every side (the sides are
/// `[min x, min y, min z, max x, max y, max z]`).
fn assert_tight(what: &str, got: &Extent3d, truth: [f64; 6], slack: f64) {
    let g = corners(got);
    for i in 0..6 {
        let out = if i < 3 {
            truth[i] - g[i]
        } else {
            g[i] - truth[i]
        };
        assert!(
            out >= -1e-12,
            "{what}: side {i} is {} and cuts the true {} (box {g:?}, true {truth:?})",
            g[i],
            truth[i]
        );
        assert!(
            out <= slack,
            "{what}: side {i} is {} past the true {} by {out:e}, over {slack:e} (box {g:?})",
            g[i],
            truth[i]
        );
    }
}

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        pt(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

// ---- a small body builder ------------------------------------------------------------------

/// A sheet or wire body being written: the outside shell, both sides of every face.
struct B {
    d: Draft,
    outside: ShellId,
}

impl B {
    fn new() -> Self {
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        Self { d, outside }
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexId {
        self.d.add_vertex(VertexRecord::new(pt(p))).unwrap()
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, ends: [VertexId; 2]) -> EdgeId {
        let interval = Extent1d::new(lo, hi).unwrap();
        self.d
            .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    }

    fn line(&mut self, a: VertexId, b: VertexId) -> EdgeId {
        let p = self.d.vertex(a).unwrap().point();
        let q = self.d.vertex(b).unwrap().point();
        self.edge(Curve::Line(Line::new(p, q - p).unwrap()), 0.0, 1.0, [a, b])
    }

    /// A face of `surface` with one loop of `(edge, sense, pcurve, interval)` uses.
    fn face(&mut self, surface: Surface, uses: Vec<(EdgeId, Sense, Curve2, (f64, f64))>) {
        let uses = uses
            .into_iter()
            .map(|(e, s, c, (lo, hi))| {
                EdgeUse::new(
                    e,
                    s,
                    UseGeom::Pcurve {
                        curve: c,
                        interval: Extent1d::new(lo, hi).unwrap(),
                    },
                )
            })
            .collect();
        self.d
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
    }
}

fn line2(origin: [f64; 2], dir: [f64; 2]) -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1])).unwrap())
}

fn nurbs_curve(degree: usize, knots: &[f64], pts: &[[f64; 3]], w: Option<Vec<f64>>) -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            pts.to_vec(),
            w,
        )
        .unwrap(),
    ))
}

/// A wire body of one edge on `curve` over `interval`.
fn wire(curve: &Curve, lo: f64, hi: f64) -> Brep {
    let mut d = Draft::new();
    let a = d.add_vertex(VertexRecord::new(curve.point(lo))).unwrap();
    let b = d.add_vertex(VertexRecord::new(curve.point(hi))).unwrap();
    let e = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: Extent1d::new(lo, hi).unwrap(),
            },
            [a, b],
        ))
        .unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(e);
    d.add_shell(shell).unwrap();
    finish(d)
}

fn body_box(body: &Brep) -> Extent3d {
    let mut scratch = Scratch::new();
    with_cx(&mut scratch, &Settings::new(), |cx| {
        tight_body_box(body, cx).unwrap()
    })
}

// ---- closed bodies -------------------------------------------------------------------------

/// A body's tight box against its closed form: the box of the primitive, past it by at most
/// the entities' growth (the zone) and the search's tolerance.
#[test]
fn closed_bodies_are_boxed_to_their_closed_forms() {
    // Seed 0 is canonical: the cylinder is radius 1, height 2 about z; the cone radius 1,
    // height 1.
    let cyl = generated(Kind::Cylinder, 0, 3);
    let z = zone(&cyl);
    assert_tight(
        "cylinder",
        &body_box(&cyl),
        [-1.0, -1.0, 0.0, 1.0, 1.0, 2.0],
        2.0 * z,
    );
    let cone = generated(Kind::Cone, 0, 3);
    assert_tight(
        "cone",
        &body_box(&cone),
        [-1.0, -1.0, 0.0, 1.0, 1.0, 1.0],
        2.0 * z,
    );
    // The sphere and torus by their own surfaces.
    let sphere = generated(Kind::Sphere, 0, 3);
    let s = sphere
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(*s),
            _ => None,
        })
        .unwrap();
    let (o, r) = (s.frame().origin(), s.radius().mm());
    assert_tight(
        "sphere",
        &body_box(&sphere),
        [o.x - r, o.y - r, o.z - r, o.x + r, o.y + r, o.z + r],
        2.0 * zone(&sphere),
    );
    let torus = generated(Kind::Torus, 0, 3);
    let t = torus
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Torus(t) => Some(*t),
            _ => None,
        })
        .unwrap();
    let (o, big, small) = (t.frame().origin(), t.major().mm(), t.minor().mm());
    assert_tight(
        "torus",
        &body_box(&torus),
        [
            o.x - big - small,
            o.y - big - small,
            o.z - small,
            o.x + big + small,
            o.y + big + small,
            o.z + small,
        ],
        2.0 * zone(&torus),
    );
}

/// A sphere's sides have a closed form (research 74 §55c): where the face holds the point of
/// the sphere that reaches a side, or proves it outside, no search runs. The made sphere (one
/// face, one seam, two poles) is boxed to its closed form for 38 units of work, where the
/// search took 815.
#[test]
fn a_sphere_is_boxed_without_a_search() {
    let doc = Document::default();
    let r = 2.5;
    let body = scx_testkit::bodies::made::sphere(&Frame::WORLD, Length::from_mm(r), &doc)
        .unwrap()
        .body;
    assert_tight(
        "made sphere",
        &body_box(&body),
        [-r, -r, -r, r, r, r],
        2.0 * zone(&body),
    );
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut budget = Budget::unlimited();
    for f in body.faces() {
        tight_box_charged(
            &body,
            Entity::Face(f.id()),
            &mut scratch,
            &mut budget,
            &stop,
        )
        .unwrap();
    }
    assert!(budget.used() <= 100, "{} units", budget.used());
}

/// The pin's `sphere_faces_keep_the_box_of_every_entity_without_re_solving_edges` (#24861,
/// merged as #24893): a whole sphere tilted about x by 18, 25 and 89 degrees keeps its
/// closed-form box, and no face search runs for it: a tilted sphere's poles and seam lie off
/// the box's sides, so the closed form must not lean on them. Each tilt is boxed in the same
/// work as the upright sphere. A cut ball whose cut is tilted keeps the cut circle's side.
#[test]
fn a_tilted_sphere_is_boxed_to_its_closed_form_without_a_search() {
    let doc = Document::default();
    let r = 5.0;
    for deg in [0.0_f64, 18.0, 25.0, 89.0] {
        let (s, c) = fmath::sin_cos(-deg.to_radians());
        let tilt = frame([0.0, 0.0, 0.0], [0.0, -s, c], [1.0, 0.0, 0.0]);
        let body = scx_testkit::bodies::made::sphere(&tilt, Length::from_mm(r), &doc)
            .unwrap()
            .body;
        assert_tight(
            &format!("sphere tilted {deg}"),
            &body_box(&body),
            [-r, -r, -r, r, r, r],
            2.0 * zone(&body),
        );
        let stop = Stop::new();
        let mut scratch = Scratch::new();
        let mut budget = Budget::unlimited();
        for f in body.faces() {
            tight_box_charged(
                &body,
                Entity::Face(f.id()),
                &mut scratch,
                &mut budget,
                &stop,
            )
            .unwrap();
        }
        assert!(budget.used() <= 100, "tilt {deg}: {} units", budget.used());
    }
    // A cut ball turned so its cut faces +z: the top is the cut's plane, `d`.
    let d = 3.0;
    let up = frame([0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let body =
        scx_testkit::bodies::made::cut_sphere(&up, Length::from_mm(r), Length::from_mm(d), &doc)
            .unwrap()
            .body;
    assert_tight(
        "cut ball facing +z",
        &body_box(&body),
        [-r, -r, -r, r, r, d],
        2.0 * zone(&body),
    );
}

/// The cut ball's sphere face holds the sphere's `+y` point in neither its region nor its
/// boundary: it is the centre of the cut, level on both its `u` and `v` lines with a vertex
/// or piece end, which the boundary ray test now tells by an oblique ray (research 74 §55e).
/// So the `+y` side is the cut circle's, `offset`, where it was the sphere's radius, and no
/// search runs for it.
#[test]
fn a_cut_ball_is_boxed_to_its_cut() {
    let doc = Document::default();
    let (r, d) = (2.5, 1.0);
    let made = scx_testkit::bodies::made::cut_sphere(
        &Frame::WORLD,
        Length::from_mm(r),
        Length::from_mm(d),
        &doc,
    )
    .unwrap();
    let body = made.body;
    let sphere = body.face(made.faces.sphere).unwrap();
    let Surface::Sphere(s) = sphere.surface() else {
        panic!("not a sphere");
    };
    let foot = match s.invert(Point3::new(0.0, r, 0.0), sphere.uv_box().as_ref()) {
        scx_surface::Inversion::Inside(f) | scx_surface::Inversion::Outside(f) => f.at,
    };
    assert_eq!(sphere.contains_uv(foot), Some(UvSide::Outside));
    assert_tight(
        "cut ball",
        &body_box(&body),
        [-r, -r, -r, r, d, r],
        2.0 * zone(&body),
    );
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut budget = Budget::unlimited();
    tight_box_charged(
        &body,
        Entity::Face(made.faces.sphere),
        &mut scratch,
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(budget.used() <= 300, "{} units", budget.used());
}

/// A polyline (a NURBS curve of degree 1) is boxed at its corners inside the edge's interval
/// and the interval's ends, with no search: its box is the true one grown by the zone, where
/// the search could pass it by its tolerance, and the work is a unit for every 256 corners
/// read, where the search read every span each of its cells covered (research 74 §55e).
#[test]
fn a_polyline_is_boxed_at_its_corners() {
    let n = 3001;
    let pts: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = 0.002 * f64::from(i);
            [fmath::cos(t * 3.0), fmath::sin(t * 2.0), 0.1 * t]
        })
        .collect();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(f64::from));
    knots.push(f64::from(n - 1));
    let curve = nurbs_curve(1, &knots, &pts, None);
    let (lo, hi) = (10.25, 2950.5);
    let body = wire(&curve, lo, hi);
    let mut truth = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let ends = [curve.point(lo), curve.point(hi)];
    let inside = pts
        .iter()
        .skip(11)
        .take(2950 - 11 + 1)
        .map(|p| Point3::new(p[0], p[1], p[2]));
    for p in ends.into_iter().chain(inside) {
        for (i, v) in [p.x, p.y, p.z].into_iter().enumerate() {
            truth[i] = truth[i].min(v);
            truth[i + 3] = truth[i + 3].max(v);
        }
    }
    assert_tight(
        "polyline",
        &body_box(&body),
        truth,
        zone(&body) * (1.0 + 1e-9) + 1e-12,
    );
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let edge = body.edges().next().unwrap().id();
    tight_box_charged(
        &body,
        Entity::Edge(edge),
        &mut Scratch::new(),
        &mut budget,
        &stop,
    )
    .unwrap();
    assert_eq!(
        budget.used(),
        6 * (1 + 2940 / 256),
        "{} units",
        budget.used()
    );
}

/// Every face of a generated curved body whose uv region is its uv box (a wall between
/// rulings, a lune, a torus patch) is boxed against dense samples of its surface: the box
/// holds every sample and is not past the samples' hull by more than the sampling's own error
/// and the growth.
#[test]
fn rectangular_patches_match_their_sampled_extent() {
    const N: usize = 400;
    for kind in [Kind::Cylinder, Kind::Sphere, Kind::Torus] {
        for seed in [0, 1, 2] {
            for size in [2, 3, 5] {
                let body = generated(kind, seed, size);
                let mut checked = 0;
                for face in body.faces() {
                    let rect = face.uses().all(|u| {
                        matches!(
                            u.geom(),
                            UseGeom::Pcurve {
                                curve: Curve2::Line(_) | Curve2::AngleLine(_),
                                ..
                            } | UseGeom::Point(_)
                        )
                    });
                    let uv = face.uv_box().unwrap();
                    if !rect || matches!(face.surface(), Surface::Plane(_)) {
                        continue;
                    }
                    // The region is the rectangle of the uses' ends (the uv box is a hull
                    // of enclosures, a little larger).
                    let (mut lo, mut hi) = (
                        Point2::new(f64::MAX, f64::MAX),
                        Point2::new(f64::MIN, f64::MIN),
                    );
                    for u in face.uses() {
                        if let UseGeom::Pcurve { curve, interval } = u.geom() {
                            for t in [interval.min(), interval.max()] {
                                let p = curve.point(t);
                                lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                                hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
                            }
                        }
                    }
                    let _ = uv;
                    let mut hull = None::<Extent3d>;
                    for i in 0..=N {
                        for j in 0..=N {
                            let p = face.surface().point(Point2::new(
                                lo.x + (hi.x - lo.x) * i as f64 / N as f64,
                                lo.y + (hi.y - lo.y) * j as f64 / N as f64,
                            ));
                            let q = Extent3d::from_point(p).unwrap();
                            hull = Some(hull.map_or(q, |h| h.union(q)));
                        }
                    }
                    let got = tight(&body, Entity::Face(face.id()));
                    // The surface's size bounds the sampling error: a step of h along
                    // a radius R moves a coordinate by at most R h^2 / 2.
                    let h = (hi.x - lo.x).max(hi.y - lo.y) / N as f64;
                    let reach = got.max_dimension();
                    let slack = 2.0 * zone(&body) + reach * h * h + 1e-9;
                    let truth = corners(&hull.unwrap());
                    let g = corners(&got);
                    for i in 0..6 {
                        let out = if i < 3 {
                            truth[i] - g[i]
                        } else {
                            g[i] - truth[i]
                        };
                        assert!(
                            out >= -1e-12 && out <= slack,
                            "{kind:?} seed {seed} size {size} {}: side {i} {} vs sampled {} \
                             (slack {slack:e})",
                            face.id(),
                            g[i],
                            truth[i]
                        );
                    }
                    let loose = face.bounding_box().unwrap();
                    assert!(
                        corners(&loose)
                            .iter()
                            .zip(&g)
                            .enumerate()
                            .all(|(i, (l, t))| if i < 3 {
                                l <= &(t + 1e-12)
                            } else {
                                t <= &(l + 1e-12)
                            }),
                        "the tight box is inside the loose one"
                    );
                    checked += 1;
                }
                assert!(checked > 0, "{kind:?} has patches");
            }
        }
    }
}

// ---- a trimmed patch the loose box cannot follow --------------------------------------------

/// A cap of a sphere of radius `r` bounded by a small circle of angular radius `alpha` about
/// direction `c`, off the pole so the cap is one loop in uv.
fn cap(r: f64, c: [f64; 3], alpha: f64) -> Brep {
    let n = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    let c = [c[0] / n, c[1] / n, c[2] / n];
    let sphere = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let centre = [
        r * fmath::cos(alpha) * c[0],
        r * fmath::cos(alpha) * c[1],
        r * fmath::cos(alpha) * c[2],
    ];
    // The circle's x axis is the part of world x across c.
    let f = frame(centre, c, [1.0, 0.0, 0.0]);
    let circle = Curve::Circle(
        Circle::new(f, Length::from_mm(r * fmath::sin(alpha)), Sense::Forward).unwrap(),
    );
    let res = Resolution::default();
    let pc = pcurve_of(&circle, &sphere, Extent1d::new(0.0, TAU).unwrap(), res).unwrap();
    // The region is the cap: try the loop one way, then the other, and keep the one whose
    // cap holds the point of the sphere along `c`.
    let inside = sphere_uv(&sphere, [r * c[0], r * c[1], r * c[2]]);
    for sense in [Sense::Forward, Sense::Reversed] {
        let mut b = B::new();
        let v = b.vertex({
            let p = circle.point(0.0);
            [p.x, p.y, p.z]
        });
        let e = b.edge(circle.clone(), 0.0, TAU, [v, v]);
        b.face(sphere.clone(), vec![(e, sense, pc.clone(), (0.0, TAU))]);
        let body = finish(b.d);
        let f = body.faces().next().unwrap();
        if f.contains_uv(inside) == Some(UvSide::Inside) {
            return body;
        }
    }
    panic!("neither sense gives the cap");
}

fn sphere_uv(s: &Surface, p: [f64; 3]) -> Point2 {
    let Surface::Sphere(s) = s else { panic!() };
    s.invert(pt(p), None).into_foot().at
}

/// The extent of the cap along `e`: `r cos(max(0, gamma - alpha))`.
fn cap_extent(r: f64, c: [f64; 3], alpha: f64, e: [f64; 3]) -> f64 {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cn = dot(c, c).sqrt();
    let gamma = fmath::acos((dot(c, e) / cn).clamp(-1.0, 1.0));
    r * fmath::cos((gamma - alpha).max(0.0))
}

/// A tilted cap's box is the cap's, where the box of the lat-long rectangle round it
/// reaches past (the corners of the rectangle are not in the cap).
#[test]
fn a_tilted_cap_is_boxed_to_the_cap_not_its_uv_hull() {
    let (r, alpha) = (2.0, 20f64.to_radians());
    for c in [
        [0.5, 0.0, 0.866_025_403_784_438_6],
        [0.4, 0.5, 0.7],
        [-0.6, 0.3, 0.5],
    ] {
        let body = cap(r, c, alpha);
        let f = body.faces().next().unwrap();
        let got = tight(&body, Entity::Face(f.id()));
        let loose = f.bounding_box().unwrap();
        let truth = [
            -cap_extent(r, c, alpha, [-1.0, 0.0, 0.0]),
            -cap_extent(r, c, alpha, [0.0, -1.0, 0.0]),
            -cap_extent(r, c, alpha, [0.0, 0.0, -1.0]),
            cap_extent(r, c, alpha, [1.0, 0.0, 0.0]),
            cap_extent(r, c, alpha, [0.0, 1.0, 0.0]),
            cap_extent(r, c, alpha, [0.0, 0.0, 1.0]),
        ];
        let slack = 3.0 * zone(&body) + 1e-9;
        assert_tight("cap", &got, truth, slack);
        // The loose box holds the cap too, and is the looser.
        assert_tight("loose cap", &loose, truth, 10.0);
        let vol = |b: &Extent3d| {
            let g = corners(b);
            (g[3] - g[0]) * (g[4] - g[1]) * (g[5] - g[2])
        };
        assert!(
            vol(&got) < vol(&loose),
            "tight {} against loose {}",
            vol(&got),
            vol(&loose)
        );
    }
}

// ---- issue_1054: the tight box of an edge on part of a NURBS curve --------------------------

/// The quadratic rational quarter circle of radius 50 from (50, 0) to (0, 50), parameter 0 to
/// 1 (the half point at parameter 1/2 is the 45 degree point).
fn quarter_circle() -> Curve {
    let s = FRAC_1_SQRT_2;
    nurbs_curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[50.0, 0.0, 0.0], [50.0, 50.0, 0.0], [0.0, 50.0, 0.0]],
        Some(vec![1.0, s, 1.0]),
    )
}

/// The degree-one curve through the peaks (0,0) (1,8) (2,0) (3,4) (4,0) (5,20) (6,0): the x
/// of a point is its parameter.
fn degree_one_peaks() -> Curve {
    nurbs_curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 8.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 4.0, 0.0],
            [4.0, 0.0, 0.0],
            [5.0, 20.0, 0.0],
            [6.0, 0.0, 0.0],
        ],
        None,
    )
}

/// The edge's tight box with the zone it is grown by (and the zone it was found within)
/// taken as the slack.
fn assert_wire(curve: &Curve, lo: f64, hi: f64, truth: [f64; 6]) {
    let body = wire(curve, lo, hi);
    let got = body_box(&body);
    assert_tight("wire", &got, truth, 3.0 * zone(&body));
    let edge = body.edges().next().unwrap();
    assert_eq!(tight(&body, Entity::Edge(edge.id())), got);
}

/// `whole_body_box_of_a_wire_uses_its_arc_interval`: half of the quarter arc stops at its own
/// 45 degree point; the whole arc is the control.
#[test]
fn a_wire_boxes_its_arc_interval_only() {
    let r45 = 50.0 / 2f64.sqrt();
    let c = quarter_circle();
    assert_wire(&c, 0.0, 0.5, [r45, 0.0, 0.0, 50.0, r45, 0.0]);
    assert_wire(&c, 0.0, 1.0, [0.0, 0.0, 0.0, 50.0, 50.0, 0.0]);
}

/// `whole_body_box_keeps_an_interior_peak_but_not_outside_knots`, and the knots on the
/// interval's boundary.
#[test]
fn a_wire_keeps_an_interior_kink_and_not_the_outside_knots() {
    let c = degree_one_peaks();
    assert_wire(&c, 2.5, 3.5, [2.5, 2.0, 0.0, 3.5, 4.0, 0.0]);
    assert_wire(&c, 0.0, 6.0, [0.0, 0.0, 0.0, 6.0, 20.0, 0.0]);
    assert_wire(&c, 2.0, 4.0, [2.0, 0.0, 0.0, 4.0, 4.0, 0.0]);
}

/// `sphere_cap_seam_box_stays_on_the_cap`: a quadratic rational arc in the xz-plane over polar
/// angle -30 to 60 degrees, cut at its pole: the first 30 degrees of the cap.
#[test]
fn a_seam_arc_stops_at_its_pole() {
    // Radius 50, from angle -30 deg (25, 0, 43.30) over the pole to 60 deg (-43.30, 0, 25):
    // three spans of the arc by its tangent-intersection control points.
    let r = 50.0;
    let (a0, a1) = ((-30f64).to_radians(), 60f64.to_radians());
    let mid = 0.5 * (a0 + a1);
    let half = 0.5 * (a1 - a0);
    let pt_at = |a: f64, k: f64| [r * k * fmath::sin(a), 0.0, r * k * fmath::cos(a)];
    // x = r sin(a), z = r cos(a): the angle a runs -30 to 60 degrees, so x falls from -25 to
    // 43.3; flip x so the pole (a = 0) is where x = 0 and x falls along the curve.
    let flip = |p: [f64; 3]| [-p[0], p[1], p[2]];
    let c = nurbs_curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[
            flip(pt_at(a0, 1.0)),
            flip(pt_at(mid, 1.0 / fmath::cos(half))),
            flip(pt_at(a1, 1.0)),
        ],
        Some(vec![1.0, fmath::cos(half), 1.0]),
    );
    // The pole is at the parameter whose angle is 0: the rational arc's angle is not linear
    // in the parameter, so find it on the curve itself.
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if c.point(m).x > 0.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    let pole = 0.5 * (lo + hi);
    let z30 = r * fmath::cos(30f64.to_radians());
    // The first 30 degrees: from (25, 0, 43.30) to the pole (0, 0, 50).
    assert_wire(&c, 0.0, pole, [0.0, 0.0, z30, 25.0, 0.0, 50.0]);
}

/// The parameter of the quarter circle at height `y`, found on the curve.
fn parameter_at_y(c: &Curve, y: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if c.point(m).y < y {
            lo = m;
        } else {
            hi = m;
        }
    }
    0.5 * (lo + hi)
}

/// `interval_knots_tighten_a_rational_arc_subdomain`: to height 25 the arc is at x from
/// sqrt(50^2 - 25^2) to 50.
#[test]
fn a_rational_arc_subdomain_is_tight() {
    let c = quarter_circle();
    let t = parameter_at_y(&c, 25.0);
    let x = (50f64 * 50.0 - 25.0 * 25.0).sqrt();
    assert_wire(&c, 0.0, t, [x, 0.0, 0.0, 50.0, 25.0, 0.0]);
}

// ---- issue_1799: a trimmed face's box is the face's, not the surface's ---------------------

/// The arc's knots: three quarter spans of a rational quadratic, double knots at 1/3, 2/3.
fn arc_knots() -> Vec<f64> {
    let (a, b) = (1.0 / 3.0, 2.0 / 3.0);
    vec![0.0, 0.0, 0.0, a, a, b, b, 1.0, 1.0, 1.0]
}

/// The arc's control points `(x, y)` and weights, angle 0 to 270 degrees.
fn arc_net() -> [(f64, f64, f64); 7] {
    let s = FRAC_1_SQRT_2;
    [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, s),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, s),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, s),
        (0.0, -1.0, 1.0),
    ]
}

fn arc_at(z: f64) -> Curve {
    let pts: Vec<[f64; 3]> = arc_net().iter().map(|&(x, y, _)| [x, y, z]).collect();
    let w = arc_net().iter().map(|&(_, _, w)| w).collect();
    nurbs_curve(2, &arc_knots(), &pts, Some(w))
}

/// The 270 degree cylinder of radius 1 about z, `z = v` over `[0, 1]`: three rational
/// quadratic spans along `u`, linear along `v`.
fn rational_cylinder() -> Surface {
    let pts: Vec<[f64; 3]> = arc_net()
        .iter()
        .flat_map(|&(x, y, _)| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let w: Vec<f64> = arc_net().iter().flat_map(|&(_, _, w)| [w, w]).collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(2, arc_knots()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(7, 2, pts).unwrap(),
            Some(Net::new(7, 2, w).unwrap()),
        )
        .unwrap(),
    ))
}

/// The rational cylinder trimmed to `0 <= z <= top`, one face of four iso-parametric edges.
fn trimmed_cylinder(top: f64) -> Brep {
    let mut b = B::new();
    let v00 = b.vertex([1.0, 0.0, 0.0]);
    let v10 = b.vertex([0.0, -1.0, 0.0]);
    let v11 = b.vertex([0.0, -1.0, top]);
    let v01 = b.vertex([1.0, 0.0, top]);
    let bottom = b.edge(arc_at(0.0), 0.0, 1.0, [v00, v10]);
    let right = b.line(v10, v11);
    let upper = b.edge(arc_at(top), 0.0, 1.0, [v01, v11]);
    let left = b.line(v00, v01);
    b.face(
        rational_cylinder(),
        vec![
            (
                bottom,
                Sense::Forward,
                line2([0.0, 0.0], [1.0, 0.0]),
                (0.0, 1.0),
            ),
            (
                right,
                Sense::Forward,
                line2([1.0, 0.0], [0.0, top]),
                (0.0, 1.0),
            ),
            (
                upper,
                Sense::Reversed,
                line2([0.0, top], [1.0, 0.0]),
                (0.0, 1.0),
            ),
            (
                left,
                Sense::Reversed,
                line2([0.0, 0.0], [0.0, top]),
                (0.0, 1.0),
            ),
        ],
    );
    finish(b.d)
}

/// `trimmed_rational_cylinder_box_is_exact_with_the_search`: the box is
/// (-1, -1, 0) to (1, 1, 0.3), judged to the zone.
#[test]
fn a_trimmed_rational_cylinder_is_boxed_exactly() {
    let body = trimmed_cylinder(0.3);
    let f = body.faces().next().unwrap();
    let got = tight(&body, Entity::Face(f.id()));
    assert_tight(
        "trimmed cylinder",
        &got,
        [-1.0, -1.0, 0.0, 1.0, 1.0, 0.3],
        3.0 * zone(&body),
    );
}

/// A quarter of a cylinder of radius 10 about z, -30 to 60 degrees, `z = 10 v` over `[0, 1]`:
/// its greatest x, 10, runs along a whole line of angle 0 inside it (#13753), which no
/// halving of `u` reaches. The whole domain is the face.
#[test]
fn a_ridge_along_a_face_is_boxed_to_the_ridge() {
    let (r, s) = (10.0, FRAC_1_SQRT_2);
    let at = |deg: f64, k: f64| {
        let a = deg.to_radians();
        [k * fmath::cos(a), k * fmath::sin(a)]
    };
    let net = [
        (at(-30.0, r), 1.0),
        (at(15.0, r / s), s),
        (at(60.0, r), 1.0),
    ];
    let pts: Vec<[f64; 3]> = net
        .iter()
        .flat_map(|&(p, _)| [[p[0], p[1], 0.0], [p[0], p[1], 10.0]])
        .collect();
    let w: Vec<f64> = net.iter().flat_map(|&(_, w)| [w, w]).collect();
    let knots_u = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let surface = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(2, knots_u.clone()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            Some(Net::new(3, 2, w).unwrap()),
        )
        .unwrap(),
    ));
    let arc = |z: f64| {
        let p: Vec<[f64; 3]> = net.iter().map(|&(p, _)| [p[0], p[1], z]).collect();
        nurbs_curve(2, &knots_u, &p, Some(net.iter().map(|&(_, w)| w).collect()))
    };
    let corner = |z: f64, i: usize| {
        let p = net[i].0;
        [p[0], p[1], z]
    };
    let mut b = B::new();
    let v00 = b.vertex(corner(0.0, 0));
    let v10 = b.vertex(corner(0.0, 2));
    let v11 = b.vertex(corner(10.0, 2));
    let v01 = b.vertex(corner(10.0, 0));
    let bottom = b.edge(arc(0.0), 0.0, 1.0, [v00, v10]);
    let right = b.line(v10, v11);
    let upper = b.edge(arc(10.0), 0.0, 1.0, [v01, v11]);
    let left = b.line(v00, v01);
    b.face(
        surface,
        vec![
            (
                bottom,
                Sense::Forward,
                line2([0.0, 0.0], [1.0, 0.0]),
                (0.0, 1.0),
            ),
            (
                right,
                Sense::Forward,
                line2([1.0, 0.0], [0.0, 1.0]),
                (0.0, 1.0),
            ),
            (
                upper,
                Sense::Reversed,
                line2([0.0, 1.0], [1.0, 0.0]),
                (0.0, 1.0),
            ),
            (
                left,
                Sense::Reversed,
                line2([0.0, 0.0], [0.0, 1.0]),
                (0.0, 1.0),
            ),
        ],
    );
    let body = finish(b.d);
    let f = body.faces().next().unwrap();
    let got = tight(&body, Entity::Face(f.id()));
    assert_tight(
        "ridge",
        &got,
        [
            5.0,
            -5.0,
            0.0,
            10.0,
            10.0 * fmath::sin(60f64.to_radians()),
            10.0,
        ],
        3.0 * zone(&body),
    );
}

/// The ramp of `spans` knot spans: a rational quadratic along `u` (x rises from 0 to 10,
/// every other weight 0.8, z = 0.02 x^2 over the control points) and one linear span across
/// `v` (y from 0 to 1). Its z rises along u and does not change across v.
fn ramp(spans: usize) -> (NurbsSurface<3>, Vec<f64>, Vec<[f64; 3]>, Vec<f64>) {
    let n = spans + 2;
    let mut knots = vec![0.0; 3];
    knots.extend((1..spans).map(|i| i as f64 / spans as f64));
    knots.extend([1.0; 3]);
    let wt = |i: usize| if i % 2 == 1 { 0.8 } else { 1.0 };
    let xz = |i: usize| {
        let x = 10.0 * i as f64 / (n - 1) as f64;
        (x, 0.02 * x * x)
    };
    let pts: Vec<[f64; 3]> = (0..n)
        .flat_map(|i| {
            let (x, z) = xz(i);
            [[x, 0.0, z], [x, 1.0, z]]
        })
        .collect();
    let w: Vec<f64> = (0..n).flat_map(|i| [wt(i), wt(i)]).collect();
    let s = NurbsSurface::<3>::new(
        KnotVector::new(2, knots.clone()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, pts).unwrap(),
        Some(Net::new(n, 2, w.clone()).unwrap()),
    )
    .unwrap();
    let side = |y: f64| -> Vec<[f64; 3]> { (0..n).map(|i| [xz(i).0, y, xz(i).1]).collect() };
    let _ = side;
    (
        s,
        knots,
        (0..n).map(|i| [xz(i).0, 0.0, xz(i).1]).collect(),
        (0..n).map(wt).collect(),
    )
}

/// `a_wall_one_span_across_is_divided_only_along_its_spans`: the ramp trimmed to
/// `0.5 <= x <= 6.3` across all of y, its +z and -z extremes where the trim cuts it. The box is
/// the trimmed ramp's: z from its height at x = 0.5 to that at x = 6.3.
fn trimmed_ramp(spans: usize) -> (Brep, f64, f64) {
    let (s, knots, row, w) = ramp(spans);
    let surface = Surface::Nurbs(Arc::new(s));
    let at_x = |x: f64| {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if surface.point(Point2::new(m, 0.5)).x < x {
                lo = m;
            } else {
                hi = m;
            }
        }
        0.5 * (lo + hi)
    };
    let (u0, u1) = (at_x(0.5), at_x(6.3));
    let side = |y: f64| {
        let p: Vec<[f64; 3]> = row.iter().map(|q| [q[0], y, q[2]]).collect();
        nurbs_curve(2, &knots, &p, Some(w.clone()))
    };
    let (bottom, top) = (side(0.0), side(1.0));
    let mut b = B::new();
    let v00 = b.vertex({
        let p = bottom.point(u0);
        [p.x, p.y, p.z]
    });
    let v10 = b.vertex({
        let p = bottom.point(u1);
        [p.x, p.y, p.z]
    });
    let v11 = b.vertex({
        let p = top.point(u1);
        [p.x, p.y, p.z]
    });
    let v01 = b.vertex({
        let p = top.point(u0);
        [p.x, p.y, p.z]
    });
    let eb = b.edge(bottom, u0, u1, [v00, v10]);
    let er = b.line(v10, v11);
    let et = b.edge(top, u0, u1, [v01, v11]);
    let el = b.line(v00, v01);
    b.face(
        surface.clone(),
        vec![
            (eb, Sense::Forward, line2([0.0, 0.0], [1.0, 0.0]), (u0, u1)),
            (er, Sense::Forward, line2([u1, 0.0], [0.0, 1.0]), (0.0, 1.0)),
            (et, Sense::Reversed, line2([0.0, 1.0], [1.0, 0.0]), (u0, u1)),
            (
                el,
                Sense::Reversed,
                line2([u0, 0.0], [0.0, 1.0]),
                (0.0, 1.0),
            ),
        ],
    );
    let z = |x: f64| surface.point(Point2::new(at_x(x), 0.5)).z;
    (finish(b.d), z(0.5), z(6.3))
}

#[test]
fn a_ramp_trimmed_across_its_spans_is_boxed_to_its_trims() {
    for spans in [16, 128] {
        let (body, z0, z1) = trimmed_ramp(spans);
        let f = body.faces().next().unwrap();
        let got = tight(&body, Entity::Face(f.id()));
        assert_tight(
            "ramp",
            &got,
            [0.5, 0.0, z0, 6.3, 1.0, z1],
            3.0 * zone(&body),
        );
    }
}

// ---- the memo ------------------------------------------------------------------------------

/// A warm call gives the same bits and charges the same work as the cold one, so a budget
/// stops at the same place; a budget below the work is `Exhausted` both ways.
#[test]
fn a_hit_equals_the_fill_and_charges_the_same_work() {
    // A NURBS face (its box is searched, so it costs work; a torus's is closed form and costs
    // none, BW12: its warm hit is checked below).
    let body = trimmed_ramp(3).0;
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let entities: Vec<Entity> = body.faces().map(|f| Entity::Face(f.id())).collect();
    let mut cold = Vec::new();
    let mut cold_work = Vec::new();
    for &e in &entities {
        let mut budget = Budget::unlimited();
        cold.push(tight_box_charged(&body, e, &mut scratch, &mut budget, &stop).unwrap());
        cold_work.push(budget.used());
    }
    assert!(!scratch.is_empty());
    let filled = scratch.len();
    for (i, &e) in entities.iter().enumerate() {
        let mut budget = Budget::unlimited();
        let warm = tight_box_charged(&body, e, &mut scratch, &mut budget, &stop).unwrap();
        assert_eq!(
            corners(&warm),
            corners(&cold[i]),
            "warm is cold, bit for bit"
        );
        assert_eq!(
            budget.used(),
            cold_work[i],
            "a hit charges the work recorded"
        );
        assert!(cold_work[i] > 0);
    }
    assert_eq!(scratch.len(), filled, "a hit fills nothing");
    // A fresh scratch gives the same work again.
    let mut fresh = Scratch::new();
    let mut budget = Budget::unlimited();
    tight_box_charged(&body, entities[0], &mut fresh, &mut budget, &stop).unwrap();
    assert_eq!(budget.used(), cold_work[0]);
    // The same limit stops cold and warm alike.
    let limit = cold_work[0] - 1;
    let mut cold_scratch = Scratch::new();
    let mut b1 = Budget::new(limit);
    let r1 = tight_box_charged(&body, entities[0], &mut cold_scratch, &mut b1, &stop);
    let mut b2 = Budget::new(limit);
    let r2 = tight_box_charged(&body, entities[0], &mut scratch, &mut b2, &stop);
    assert_eq!(r1, Err(BodyqError::Exhausted { limit }));
    assert_eq!(r2, Err(BodyqError::Exhausted { limit }));
    assert!(
        cold_scratch.is_empty() || cold_scratch.len() < filled,
        "an unfinished fill keeps nothing"
    );
    // A closed-form face (a torus's patches) costs no work, cold or warm, and a hit is bit for
    // bit the fill.
    let torus = generated(Kind::Torus, 1, 3);
    let mut scratch = Scratch::new();
    let mut cold = Vec::new();
    for f in torus.faces() {
        let mut budget = Budget::unlimited();
        let e = Entity::Face(f.id());
        cold.push(tight_box_charged(&torus, e, &mut scratch, &mut budget, &stop).unwrap());
        assert_eq!(budget.used(), 0);
    }
    for (f, was) in torus.faces().zip(&cold) {
        let mut budget = Budget::unlimited();
        let e = Entity::Face(f.id());
        let warm = tight_box_charged(&torus, e, &mut scratch, &mut budget, &stop).unwrap();
        assert_eq!(corners(&warm), corners(was));
        assert_eq!(budget.used(), 0);
    }
}

/// The memo is keyed by what the answer reads: the same face of another body (other ids)
/// hits, and a changed curve does not.
#[test]
fn the_memo_follows_the_bits_not_the_ids() {
    let a = generated(Kind::Sphere, 0, 3);
    let b = generated(Kind::Sphere, 0, 3);
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let f = a.faces().next().unwrap().id();
    let mut b1 = Budget::unlimited();
    let x = tight_box_charged(&a, Entity::Face(f), &mut scratch, &mut b1, &stop).unwrap();
    let n = scratch.len();
    let mut b2 = Budget::unlimited();
    let y = tight_box_charged(&b, Entity::Face(f), &mut scratch, &mut b2, &stop).unwrap();
    assert_eq!(corners(&x), corners(&y));
    assert_eq!(scratch.len(), n, "the equal body's face hit");
    // Another seed is another sphere: new entries.
    let c = generated(Kind::Sphere, 1, 3);
    let mut b3 = Budget::unlimited();
    tight_box_charged(&c, Entity::Face(f), &mut scratch, &mut b3, &stop).unwrap();
    assert!(scratch.len() > n);
}

/// A shell's and a region's boxes are the hull of their faces', and an entity the body does not
/// have is refused.
#[test]
fn shells_regions_and_absent_entities() {
    let body = generated(Kind::Block, 0, 1);
    let whole = body_box(&body);
    for r in body.regions().filter(|r| r.is_solid()) {
        assert_eq!(
            corners(&tight(&body, Entity::Region(r.id()))),
            corners(&whole)
        );
    }
    let mut scratch = Scratch::new();
    let none = Entity::Face(scx_brep::FaceId::from_raw(9999));
    let r = with_cx(&mut scratch, &Settings::new(), |cx| {
        tight_box(&body, none, cx)
    });
    assert!(matches!(r, Err(BodyqError::Refused(_))), "{r:?}");
    let empty = finish(Draft::new());
    let r = with_cx(&mut scratch, &Settings::new(), |cx| {
        tight_body_box(&empty, cx)
    });
    assert!(matches!(r, Err(BodyqError::Refused(_))), "{r:?}");
}

// ---- a crowned height field, trimmed -------------------------------------------------------

/// The cubic height field over `[-20, 20]^2` (knots every 5, `x = u`, `y = v` at the Greville
/// points) with one control point raised to 9 at the middle and one at the corner `(-20, -20)`
/// raised to `corner`. A uniform cubic basis function is `2/3` at its middle knot, so the
/// middle is `9 * (2/3)^2 = 4` high, and the middle function's support is `[-10, 10]` each way,
/// so the surface is `0` on the square `[-10, 10]^2`'s sides.
///
/// The middle control point is at `centre` (9 for the crown, negative for a dip).
fn crowned_height_field(centre: f64, corner: f64) -> Surface {
    let n = 11;
    let mut knots = vec![-20.0; 4];
    knots.extend((1..8).map(|k| -20.0 + 5.0 * f64::from(k)));
    knots.extend([20.0; 4]);
    let greville: Vec<f64> = (0..n)
        .map(|i| (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0)
        .collect();
    let mut pts = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let z = match (i, j) {
                (5, 5) => centre,
                (0, 0) => corner,
                _ => 0.0,
            };
            pts.push([greville[i], greville[j], z]);
        }
    }
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(3, knots.clone()).unwrap(),
            KnotVector::new(3, knots).unwrap(),
            Net::new(n, n, pts).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// The field trimmed to the square `[-10, 10]^2`, whose sides lie on `z = 0`.
fn crowned_trimmed_face(corner: f64) -> Brep {
    crowned_trimmed_face_with(9.0, corner)
}

/// [`crowned_trimmed_face`] on [`crowned_height_field`].
fn crowned_trimmed_face_with(centre: f64, corner: f64) -> Brep {
    let surface = crowned_height_field(centre, corner);
    let c = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let mut b = B::new();
    let v: Vec<VertexId> = c.iter().map(|p| b.vertex([p[0], p[1], 0.0])).collect();
    let e: Vec<EdgeId> = (0..4).map(|i| b.line(v[i], v[(i + 1) % 4])).collect();
    // The sides run round the square counter-clockwise in uv; an edge's own direction is
    // along the next corner, so each use is forward and its pcurve a line over `0..1`.
    let uses = (0..4)
        .map(|i| {
            let (p, q) = (c[i], c[(i + 1) % 4]);
            (
                e[i],
                Sense::Forward,
                line2(p, [q[0] - p[0], q[1] - p[1]]),
                (0.0, 1.0),
            )
        })
        .collect();
    b.face(surface, uses);
    finish(b.d)
}

/// A trimmed face's box is the box of its trims and of the surface over them, not of the
/// surface's own extent: the middle of the field rises to exactly 4 whether or not the
/// surface rises higher outside the trim (the pin's WR-588 case, `9 * (2/3)^2 = 4`).
#[test]
fn a_trimmed_faces_peak_is_found_where_the_surface_peaks_outside() {
    for corner in [0.0, 50.0] {
        let body = crowned_trimmed_face(corner);
        let f = body.faces().next().unwrap();
        let got = tight(&body, Entity::Face(f.id()));
        assert_tight(
            &format!("crowned face, corner {corner}"),
            &got,
            [-10.0, -10.0, 0.0, 10.0, 10.0, 4.0],
            3.0 * zone(&body),
        );
    }
}

/// The same field with its middle pulled down to `-9 * (2/3)^2 = -4` and its corner out of the
/// trim pulled down to `-50`: the trimmed face's lowest point is the dip inside it, which a
/// search that took the surface's own extent or the trims' (all on `z = 0`) would miss (the
/// pin's #13753 dip beside a side, TP-sctests-a, 81 §47).
#[test]
fn a_trimmed_faces_dip_is_found_below_its_trims() {
    for corner in [0.0, -50.0] {
        let body = crowned_trimmed_face_with(-9.0, corner);
        let f = body.faces().next().unwrap();
        let got = tight(&body, Entity::Face(f.id()));
        assert_tight(
            &format!("dipped face, corner {corner}"),
            &got,
            [-10.0, -10.0, -4.0, 10.0, 10.0, 0.0],
            3.0 * zone(&body),
        );
    }
}

// ---- more closed forms (TP-bodyq-a) --------------------------------------------------------

/// The faces of a block in a frame off every axis are rectangles in planes off every axis,
/// each boxed to the hull of its four corners (the pin's `edgeless_plane_box...`: the plane's
/// box over its uv rectangle holds the analytic points and is not wider than them).
#[test]
fn a_turned_blocks_planar_faces_are_boxed_to_their_corners() {
    use scx_testkit::bodies::made::block;
    let frame = Frame::new(
        Point3::new(3.0, -7.0, 2.0),
        Vec3::new(0.3, -0.5, 0.81),
        Vec3::new(1.0, 0.2, 0.0),
    )
    .unwrap();
    let size = [
        Length::from_mm(35.2),
        Length::from_mm(13.6),
        Length::from_mm(4.4),
    ];
    let m = block(&frame, size, &Document::default()).unwrap();
    let (x, z) = (*frame.x(), *frame.z());
    let y = z.cross(x);
    let corner = |i: usize, j: usize, k: usize| {
        frame.origin()
            + x * (size[0].mm() * i as f64)
            + y * (size[1].mm() * j as f64)
            + z * (size[2].mm() * k as f64)
    };
    let hull = |cs: &[Point3]| {
        let mut b = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
        for c in cs {
            for (i, v) in [c.x, c.y, c.z].into_iter().enumerate() {
                b[i] = b[i].min(v);
                b[i + 3] = b[i + 3].max(v);
            }
        }
        b
    };
    let faces = [
        (
            m.faces.top,
            vec![
                corner(0, 0, 1),
                corner(1, 0, 1),
                corner(1, 1, 1),
                corner(0, 1, 1),
            ],
        ),
        (
            m.faces.bottom,
            vec![
                corner(0, 0, 0),
                corner(1, 0, 0),
                corner(1, 1, 0),
                corner(0, 1, 0),
            ],
        ),
        (
            m.faces.sides[0],
            vec![
                corner(0, 0, 0),
                corner(1, 0, 0),
                corner(1, 0, 1),
                corner(0, 0, 1),
            ],
        ),
        (
            m.faces.sides[1],
            vec![
                corner(1, 0, 0),
                corner(1, 1, 0),
                corner(1, 1, 1),
                corner(1, 0, 1),
            ],
        ),
        (
            m.faces.sides[2],
            vec![
                corner(0, 1, 0),
                corner(1, 1, 0),
                corner(1, 1, 1),
                corner(0, 1, 1),
            ],
        ),
        (
            m.faces.sides[3],
            vec![
                corner(0, 0, 0),
                corner(0, 1, 0),
                corner(0, 1, 1),
                corner(0, 0, 1),
            ],
        ),
    ];
    for (f, cs) in faces {
        let got = tight(&m.body, Entity::Face(f));
        assert_tight(&format!("face {f:?}"), &got, hull(&cs), 2.0 * zone(&m.body));
    }
}

/// A stop set before the call ends it as `Cancelled`, whatever the face (the pin's
/// `a_cancelled_search_stops_at_its_next_cell`, as far as a caller can see: the search polls
/// the stop each cell and returns the typed error, not a partial box).
#[test]
fn a_stop_cancels_the_search() {
    let body = crowned_trimmed_face(0.0);
    let f = body.faces().next().unwrap();
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        tight_box_charged(
            &body,
            Entity::Face(f.id()),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop
        ),
        Err(BodyqError::Cancelled)
    );
    // And nothing is kept from the stopped call: the same call, stopped no more, is whole.
    let mut scratch = Scratch::new();
    let got = tight_box_charged(
        &body,
        Entity::Face(f.id()),
        &mut scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_tight(
        "after a stop",
        &got,
        [-10.0, -10.0, 0.0, 10.0, 10.0, 4.0],
        3.0 * zone(&body),
    );
}

/// A rational quadratic arc on unclamped knots `[-2, -1, 0, 1, 2, 3]`, boxed over `[0.1, 0.9]`:
/// the pin's unclamped circle edge, whose box ended short of the curve because its
/// refinement read the knots as clamped (the arc here is the same net and weights; its
/// parameter is the span's own, so the box is judged against dense samples). The box holds every sample of the curve
/// and is no wider than the samples' hull plus the search's tolerance and the growth.
#[test]
fn an_unclamped_arc_edge_is_boxed_to_its_curve() {
    let s = FRAC_1_SQRT_2;
    let pts = [
        [2.0 * s - 1.0, -2.0 * s, 0.0],
        [1.0, 0.0, 0.0],
        [2.0 * s - 1.0, 2.0 * s, 0.0],
    ];
    let curve = nurbs_curve(
        2,
        &[-2.0, -1.0, 0.0, 1.0, 2.0, 3.0],
        &pts,
        Some(vec![2.0 - s, s, 2.0 - s]),
    );
    let (lo, hi) = (0.1, 0.9);
    let mut truth = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
    for i in 0..=20_000 {
        let p = curve.point(lo + (hi - lo) * f64::from(i) / 20_000.0);
        for (k, v) in [p.x, p.y, p.z].into_iter().enumerate() {
            truth[k] = truth[k].min(v);
            truth[k + 3] = truth[k + 3].max(v);
        }
    }
    // a real arc: the span is wide in x and y, and not the whole of the clamped one
    assert!(
        truth[3] - truth[0] > 0.1 && truth[4] - truth[1] > 1.0,
        "{truth:?}"
    );
    assert_wire(&curve, lo, hi, truth);
}

/// A face of a quadratic net over its whole parameter square (its four sides the net's
/// boundary curves) has the box of its surface; where a side of it turns back in `z`, the box
/// top is that side's own peak, not an end's. Judged by a dense grid refined at its best cell.
#[test]
fn a_whole_surface_face_whose_side_turns_back_is_boxed_to_its_peak() {
    let z: [[f64; 5]; 3] = [
        [
            0.336_409_316_230_782_1,
            0.448_428_932_357_200_6,
            0.412_240_069_159_368_5,
            -0.128_554_999_916_893,
            -0.388_250_346_477_554_63,
        ],
        [
            -0.464_284_290_957_214,
            0.263_688_656_688_936_7,
            0.294_186_553_657_282_3,
            -0.419_737_902_943_591_15,
            0.065_511_759_192_359_3,
        ],
        [
            0.056_174_992_418_487_78,
            -0.497_924_535_172_539_54,
            0.161_691_281_757_247_23,
            0.341_229_374_113_694_9,
            -0.463_918_657_057_931,
        ],
    ];
    // the first row is the line x = 0 on y = 0; the others run along y
    let at = |i: usize, j: usize| [i as f64, if i == 0 { 0.0 } else { j as f64 }, z[i][j]];
    let pts: Vec<[f64; 3]> = (0..3)
        .flat_map(|i| (0..5).map(move |j| (i, j)))
        .map(|(i, j)| at(i, j))
        .collect();
    let ku = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let kv = vec![
        0.0,
        0.0,
        0.0,
        0.324_471_410_413_183_8,
        0.897_412_383_425_158_5,
        1.0,
        1.0,
        1.0,
    ];
    let surface = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(2, ku.clone()).unwrap(),
            KnotVector::new(2, kv.clone()).unwrap(),
            Net::new(3, 5, pts).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let col = |j: usize| -> Vec<[f64; 3]> { (0..3).map(|i| at(i, j)).collect() };
    let row = |i: usize| -> Vec<[f64; 3]> { (0..5).map(|j| at(i, j)).collect() };
    let mut b = B::new();
    let v00 = b.vertex(at(0, 0));
    let v10 = b.vertex(at(2, 0));
    let v11 = b.vertex(at(2, 4));
    let v01 = b.vertex(at(0, 4));
    let bottom = b.edge(nurbs_curve(2, &ku, &col(0), None), 0.0, 1.0, [v00, v10]);
    let right = b.edge(nurbs_curve(2, &kv, &row(2), None), 0.0, 1.0, [v10, v11]);
    let upper = b.edge(nurbs_curve(2, &ku, &col(4), None), 0.0, 1.0, [v01, v11]);
    let left = b.edge(nurbs_curve(2, &kv, &row(0), None), 0.0, 1.0, [v00, v01]);
    b.face(
        surface.clone(),
        vec![
            (
                bottom,
                Sense::Forward,
                line2([0.0, 0.0], [1.0, 0.0]),
                (0.0, 1.0),
            ),
            (
                right,
                Sense::Forward,
                line2([1.0, 0.0], [0.0, 1.0]),
                (0.0, 1.0),
            ),
            (
                upper,
                Sense::Reversed,
                line2([0.0, 1.0], [1.0, 0.0]),
                (0.0, 1.0),
            ),
            (
                left,
                Sense::Reversed,
                line2([0.0, 0.0], [0.0, 1.0]),
                (0.0, 1.0),
            ),
        ],
    );
    let body = finish(b.d);
    let f = body.faces().next().unwrap();
    let got = tight(&body, Entity::Face(f.id()));
    let n = 600;
    let mut best = (f64::MIN, 0.0, 0.0);
    for i in 0..=n {
        for j in 0..=n {
            let (u, v) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
            let h = surface.point(Point2::new(u, v)).z;
            if h > best.0 {
                best = (h, u, v);
            }
        }
    }
    let mut step = 1.0 / f64::from(n);
    let (mut u, mut v) = (best.1, best.2);
    for _ in 0..80 {
        let mut here = surface.point(Point2::new(u, v)).z;
        for (du, dv) in [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)] {
            let (a, c) = ((u + du).clamp(0.0, 1.0), (v + dv).clamp(0.0, 1.0));
            let h = surface.point(Point2::new(a, c)).z;
            if h > here {
                (u, v, here) = (a, c, h);
            }
        }
        step *= 0.7;
    }
    let peak = surface.point(Point2::new(u, v)).z;
    assert!(
        got.max().z >= peak - 1e-12 && got.max().z <= peak + 3.0 * zone(&body),
        "box top {} against the surface's own peak {peak}",
        got.max().z
    );
}

// ---- closed forms on analytic faces and conic edges (BW12) ----------------------------------

/// A face of `surface` bounded by the chained segments `(curve, lo, hi, forward)` (a segment
/// run from `lo` to `hi`, or back), its region the side that holds `probe` in uv.
fn trimmed_face(surface: &Surface, segs: &[(Curve, f64, f64, bool)], probe: Point2) -> Brep {
    let res = Resolution::default();
    let mut orders: Vec<Vec<(Curve, f64, f64, bool)>> = vec![segs.to_vec()];
    orders.push(
        segs.iter()
            .rev()
            .map(|(c, lo, hi, fwd)| (c.clone(), *lo, *hi, !fwd))
            .collect(),
    );
    for order in orders {
        let mut b = B::new();
        let mut verts: Vec<(Point3, VertexId)> = Vec::new();
        let mut vertex = |b: &mut B, p: Point3| {
            if let Some((_, v)) = verts.iter().find(|(q, _)| (*q - p).length() < 1e-7) {
                return *v;
            }
            let v = b.vertex([p.x, p.y, p.z]);
            verts.push((p, v));
            v
        };
        let mut uses = Vec::new();
        for (curve, lo, hi, fwd) in &order {
            let a = vertex(&mut b, curve.point(*lo));
            let z = vertex(&mut b, curve.point(*hi));
            let e = b.edge(curve.clone(), *lo, *hi, [a, z]);
            let pc = pcurve_of(curve, surface, Extent1d::new(*lo, *hi).unwrap(), res).unwrap();
            let sense = if *fwd {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            uses.push((e, sense, pc, (*lo, *hi)));
        }
        b.face(surface.clone(), uses);
        let body = finish(b.d);
        let f = body.faces().next().unwrap();
        if f.contains_uv(probe) == Some(UvSide::Inside) {
            return body;
        }
    }
    panic!("neither sense of the loop holds the probe");
}

/// `tight_box` of the body's one face and the work it cost, on a fresh scratch.
fn face_box_work(body: &Brep) -> (Extent3d, u64) {
    let f = body.faces().next().unwrap();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut budget = Budget::unlimited();
    let b =
        tight_box_charged(body, Entity::Face(f.id()), &mut scratch, &mut budget, &stop).unwrap();
    (b, budget.used())
}

fn circle_at(f: Frame, r: f64) -> Curve {
    Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
}

/// The arc face of a cylinder over angles `a0..a1` and heights `0..h`: bounded by two circle
/// arcs and two lines. Its sides are the arc's closed forms, `x` from the end at `a1` to the
/// end at `a0`, `y` to the cylinder's own `+y` line (inside the angles), and `z` the
/// heights; no cell is searched.
#[test]
fn a_cylinder_arc_face_is_boxed_in_closed_form() {
    let (r, h) = (1.8, 2.5);
    let (a0, a1) = (30f64.to_radians(), 120f64.to_radians());
    let f0 = Frame::WORLD;
    let f1 = frame([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = Surface::Cylinder(Cylinder::new(f0, Length::from_mm(r), Sense::Forward).unwrap());
    let line = |a: f64| {
        let (p, q) = (
            [r * fmath::cos(a), r * fmath::sin(a), 0.0],
            [r * fmath::cos(a), r * fmath::sin(a), h],
        );
        Curve::Line(Line::through(pt(p), pt(q)).unwrap())
    };
    let segs = [
        (circle_at(f0, r), a0, a1, true),
        (line(a1), 0.0, 1.0, true),
        (circle_at(f1, r), a0, a1, false),
        (line(a0), 0.0, 1.0, false),
    ];
    let probe = surface_probe_cyl(&surface, 0.5 * (a0 + a1), 0.5 * h, r);
    let body = trimmed_face(&surface, &segs, probe);
    let (got, work) = face_box_work(&body);
    let truth = [
        r * fmath::cos(a1),
        r * fmath::sin(a0),
        0.0,
        r * fmath::cos(a0),
        r,
        h,
    ];
    assert_tight("cylinder arc", &got, truth, zone(&body) + 1e-9);
    assert_eq!(work, 0, "a closed form searches no cell");
}

fn surface_probe_cyl(s: &Surface, a: f64, z: f64, r: f64) -> Point2 {
    let Surface::Cylinder(c) = s else { panic!() };
    c.invert(pt([r * fmath::cos(a), r * fmath::sin(a), z]), None)
        .into_foot()
        .at
}

/// A torus patch over angles `u0..u1` about the axis and `v0..v1` about the tube, on a frame
/// of the given axis: bounded by two parallels and two meridian arcs. The truth is sampled.
fn torus_patch(f: Frame, big: f64, small: f64, u: (f64, f64), v: (f64, f64)) -> Brep {
    let surface = Surface::Torus(
        Torus::new(
            f,
            Length::from_mm(big),
            Length::from_mm(small),
            Sense::Forward,
        )
        .unwrap(),
    );
    let (x, z) = (*f.x(), *f.z());
    let y = *f.y();
    let parallel = |b: f64| {
        let o = f.origin() + z * (small * fmath::sin(b));
        let fr = Frame::new(o, Vec3::new(z.x, z.y, z.z), Vec3::new(x.x, x.y, x.z)).unwrap();
        circle_at(fr, big + small * fmath::cos(b))
    };
    let meridian = |a: f64| {
        let rad = x * fmath::cos(a) + y * fmath::sin(a);
        let tan = y * fmath::cos(a) - x * fmath::sin(a);
        let o = f.origin() + rad * big;
        let fr = Frame::new(o, tan, rad).unwrap();
        Curve::Circle(Circle::new(fr, Length::from_mm(small), Sense::Reversed).unwrap())
    };
    let segs = [
        (parallel(v.0), u.0, u.1, true),
        (meridian(u.1), v.0, v.1, true),
        (parallel(v.1), u.0, u.1, false),
        (meridian(u.0), v.0, v.1, false),
    ];
    let mid = torus_at(f, big, small, 0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
    let Surface::Torus(t) = &surface else {
        panic!()
    };
    let probe = t.invert(mid, None).into_foot().at;
    trimmed_face(&surface, &segs, probe)
}

/// The torus point at angle `a` about the axis and `b` about the tube, from the closed form
/// (the surface's own uv is not proportional to either angle between the quarter turns).
fn torus_at(f: Frame, big: f64, small: f64, a: f64, b: f64) -> Point3 {
    let rho = big + small * fmath::cos(b);
    f.origin()
        + *f.x() * (rho * fmath::cos(a))
        + *f.y() * (rho * fmath::sin(a))
        + *f.z() * (small * fmath::sin(b))
}

/// A quarter of a torus (a quarter turn about the axis, the tube from `30` to `150` degrees)
/// holds the torus's `+z` circle in its interior with no edge on it, so the top is the tube's
/// radius, found without a cell; the other sides are the meridian arcs' and parallels'.
#[test]
fn a_torus_quarter_is_boxed_in_closed_form() {
    let (big, small) = (5.0, 1.5);
    let (u, v) = ((0.0, FRAC_PI_2), (FRAC_PI_6, 5.0 * FRAC_PI_6));
    let body = torus_patch(Frame::WORLD, big, small, u, v);
    let (got, work) = face_box_work(&body);
    let reach = big + small * fmath::cos(FRAC_PI_6);
    let truth = [0.0, 0.0, 0.5 * small, reach, reach, small];
    assert_tight("torus quarter", &got, truth, zone(&body) + 1e-9);
    assert_eq!(work, 0, "a closed form searches no cell");
}

/// A tilted torus patch: the sampled surface over the patch is held by the box and reaches
/// it, on every side, with no cell searched.
#[test]
fn a_tilted_torus_patch_is_boxed_to_its_samples() {
    let f = frame([0.5, -1.0, 2.0], [0.3, -0.5, 0.8], [1.0, 0.2, 0.0]);
    let (big, small) = (4.0, 1.2);
    for (u, v) in [
        ((0.2, 2.9), (0.4, 2.2)),
        ((1.0, 3.0), (2.0, 4.5)),
        ((0.5, 5.5), (0.3, 1.1)),
    ] {
        let body = torus_patch(f, big, small, u, v);
        let (got, work) = face_box_work(&body);
        let n = 600;
        let mut hull = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
        for i in 0..=n {
            for j in 0..=n {
                let a = u.0 + (u.1 - u.0) * f64::from(i) / f64::from(n);
                let b = v.0 + (v.1 - v.0) * f64::from(j) / f64::from(n);
                let p = torus_at(f, big, small, a, b);
                for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                    hull[k] = hull[k].min(c);
                    hull[k + 3] = hull[k + 3].max(c);
                }
            }
        }
        // The grid's step is 0.01 rad: its sampled extreme is within `big * step^2 / 2`.
        assert_tight("tilted torus", &got, hull, zone(&body) + 5e-4);
        assert_eq!(work, 0, "a closed form searches no cell");
    }
}

/// A sphere cap whose peak along `+x` the cap holds, and whose other sides are not the
/// peak's: boxed to `r cos(max(0, gamma - alpha))` on each side to within the zone, with no
/// cell searched.
#[test]
fn a_trimmed_sphere_cap_is_boxed_in_closed_form() {
    let (r, alpha) = (2.0, 25f64.to_radians());
    let c = [0.8, 0.3, 0.5];
    let body = cap(r, c, alpha);
    let (got, work) = face_box_work(&body);
    let truth = [
        -cap_extent(r, c, alpha, [-1.0, 0.0, 0.0]),
        -cap_extent(r, c, alpha, [0.0, -1.0, 0.0]),
        -cap_extent(r, c, alpha, [0.0, 0.0, -1.0]),
        cap_extent(r, c, alpha, [1.0, 0.0, 0.0]),
        cap_extent(r, c, alpha, [0.0, 1.0, 0.0]),
        cap_extent(r, c, alpha, [0.0, 0.0, 1.0]),
    ];
    assert_tight("sphere cap", &got, truth, zone(&body) + 1e-9);
    assert_eq!(work, 0, "a closed form searches no cell");
}

/// A tilted ellipse edge, whole and in part: its box is the closed form `c +- hypot(a x_k,
/// b y_k)` where the interval holds the peak and the ends' coordinates where it does not,
/// judged against a fine sampling of the curve; no cell is searched.
#[test]
fn a_tilted_ellipse_edge_is_boxed_to_its_samples() {
    let f = frame([1.0, -2.0, 0.5], [0.4, 0.3, 0.86], [1.0, -0.5, 0.1]);
    let ellipse = Curve::Ellipse(
        Ellipse::new(
            f,
            Length::from_mm(3.0),
            Length::from_mm(1.4),
            Sense::Forward,
        )
        .unwrap(),
    );
    let reversed = Curve::Ellipse(
        Ellipse::new(
            f,
            Length::from_mm(3.0),
            Length::from_mm(1.4),
            Sense::Reversed,
        )
        .unwrap(),
    );
    for curve in [&ellipse, &reversed] {
        for (lo, hi) in [(0.0, TAU), (0.3, 2.9), (-1.0, 0.4), (2.0, 4.0), (5.0, 7.5)] {
            let body = wire(curve, lo, hi);
            let e = body.edges().next().unwrap().id();
            let stop = Stop::new();
            let mut scratch = Scratch::new();
            let mut budget = Budget::unlimited();
            let got = tight_box_charged(&body, Entity::Edge(e), &mut scratch, &mut budget, &stop)
                .unwrap();
            let n = 200_000;
            let mut hull = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
            for i in 0..=n {
                let p = curve.point(lo + (hi - lo) * f64::from(i) / f64::from(n));
                for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                    hull[k] = hull[k].min(c);
                    hull[k + 3] = hull[k + 3].max(c);
                }
            }
            // The sampling's step is under 4e-5 rad: its extreme is within `3 * step^2 / 2`.
            assert_tight("ellipse edge", &got, hull, zone(&body) + 1e-8);
            assert_eq!(budget.used(), 0, "a closed form searches no cell");
        }
    }
}

/// The made analytic bodies (cylinder, frustum, cone to its apex, torus, cut torus, bowl) are
/// boxed to their closed forms with no cell searched: before BW12 the same boxes cost 534,
/// 550, 286, 272, 925 and 556 units of work.
#[test]
fn made_analytic_bodies_are_boxed_without_a_search() {
    use scx_testkit::bodies::made;
    let doc = Document::default();
    let l = Length::from_mm;
    let f = Frame::WORLD;
    let cases = [
        (
            "cylinder",
            made::cylinder(&f, l(2.0), l(5.0), &doc).unwrap().body,
            [-2.0, -2.0, 0.0, 2.0, 2.0, 5.0],
        ),
        (
            "frustum",
            made::cone(&f, [l(3.0), l(1.0)], l(4.0), &doc).unwrap().body,
            [-3.0, -3.0, 0.0, 3.0, 3.0, 4.0],
        ),
        (
            "cone",
            made::cone(&f, [l(3.0), l(0.0)], l(4.0), &doc).unwrap().body,
            [-3.0, -3.0, 0.0, 3.0, 3.0, 4.0],
        ),
        (
            "torus",
            made::torus(&f, l(5.0), l(1.5), &doc).unwrap().body,
            [-6.5, -6.5, -1.5, 6.5, 6.5, 1.5],
        ),
        (
            "cut torus",
            made::cut_torus(&f, l(5.0), l(1.5), l(0.5), &doc)
                .unwrap()
                .body,
            [-6.5, -6.5, -1.5, 6.5, 6.5, 0.5],
        ),
        (
            "bowl",
            made::bowl(&f, l(2.0), l(3.0), &doc).unwrap().body,
            [-3.0, -3.0, -3.0, 3.0, 3.0, 0.0],
        ),
    ];
    for (name, body, truth) in cases {
        let stop = Stop::new();
        let mut scratch = Scratch::new();
        let mut budget = Budget::unlimited();
        let mut hull: Option<Extent3d> = None;
        for fc in body.faces() {
            let e = Entity::Face(fc.id());
            let b = tight_box_charged(&body, e, &mut scratch, &mut budget, &stop).unwrap();
            hull = Some(hull.map_or(b, |h| h.union(b)));
        }
        assert_tight(name, &hull.unwrap(), truth, zone(&body) + 1e-9);
        assert_eq!(budget.used(), 0, "{name}: a closed form searches no cell");
    }
}

// ---- PF1383: the values reached with the certified box ---------------------------------------

/// `got.inner` lies within `truth` (up to rounding) and within `slack` of it on every side,
/// inside `got.outer`.
fn assert_inner(what: &str, got: &TightBox, truth: [f64; 6], slack: f64) {
    let (i, o) = (corners(&got.inner), corners(&got.outer));
    for k in 0..6 {
        let short = if k < 3 {
            i[k] - truth[k]
        } else {
            truth[k] - i[k]
        };
        assert!(
            short >= -1e-12 * (1.0 + truth[k].abs()) && short <= slack,
            "{what}: inner side {k} is {} against the true {} ({short:e}, slack {slack:e})",
            i[k],
            truth[k]
        );
        let within = if k < 3 { o[k] <= i[k] } else { i[k] <= o[k] };
        assert!(
            within,
            "{what}: inner side {k} {} past outer {}",
            i[k], o[k]
        );
    }
}

fn boxes(body: &Brep, e: Option<Entity>) -> TightBox {
    let mut scratch = Scratch::new();
    with_cx(&mut scratch, &Settings::new(), |cx| match e {
        Some(e) => tight_boxes(body, e, cx).unwrap(),
        None => tight_body_boxes(body, cx).unwrap(),
    })
}

/// PF1383: closed bodies reach their closed-form box (the circles' peaks, the sphere's and
/// torus's points, the cone's apex), and the outer box is the one `tight_body_box` gives.
#[test]
fn closed_bodies_reach_their_closed_forms_inside_the_certified_box() {
    let cyl = generated(Kind::Cylinder, 0, 3);
    let got = boxes(&cyl, None);
    assert_eq!(got.outer, body_box(&cyl));
    assert_inner("cylinder", &got, [-1.0, -1.0, 0.0, 1.0, 1.0, 2.0], 1e-9);
    let cone = generated(Kind::Cone, 0, 3);
    assert_inner(
        "cone",
        &boxes(&cone, None),
        [-1.0, -1.0, 0.0, 1.0, 1.0, 1.0],
        1e-9,
    );
    let sphere = generated(Kind::Sphere, 0, 3);
    let s = sphere
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(*s),
            _ => None,
        })
        .unwrap();
    let (o, r) = (s.frame().origin(), s.radius().mm());
    let got = boxes(&sphere, None);
    assert_eq!(got.outer, body_box(&sphere));
    assert_inner(
        "sphere",
        &got,
        [o.x - r, o.y - r, o.z - r, o.x + r, o.y + r, o.z + r],
        1e-9,
    );
}

/// PF1383: a tilted cap reaches its true box (its circle's peaks, or the sphere's point inside
/// it), with the outer box `tight_box` gives.
#[test]
fn a_tilted_cap_reaches_its_true_box() {
    let (r, alpha) = (2.0, 20f64.to_radians());
    for c in [
        [0.5, 0.0, 0.866_025_403_784_438_6],
        [0.4, 0.5, 0.7],
        [-0.6, 0.3, 0.5],
    ] {
        let body = cap(r, c, alpha);
        let f = body.faces().next().unwrap().id();
        let got = boxes(&body, Some(Entity::Face(f)));
        assert_eq!(got.outer, tight(&body, Entity::Face(f)));
        let truth = [
            -cap_extent(r, c, alpha, [-1.0, 0.0, 0.0]),
            -cap_extent(r, c, alpha, [0.0, -1.0, 0.0]),
            -cap_extent(r, c, alpha, [0.0, 0.0, -1.0]),
            cap_extent(r, c, alpha, [1.0, 0.0, 0.0]),
            cap_extent(r, c, alpha, [0.0, 1.0, 0.0]),
            cap_extent(r, c, alpha, [0.0, 0.0, 1.0]),
        ];
        assert_inner("cap", &got, truth, 1e-9);
    }
}

/// PF1383: wires on NURBS curves (a rational quarter circle searched by cells, a polyline by
/// its corners) reach their true box within the search's tolerance (a thousandth of the
/// zone), not grown.
#[test]
fn nurbs_wires_reach_their_true_box_within_the_tolerance() {
    let r45 = 50.0 / 2f64.sqrt();
    for (curve, lo, hi, truth) in [
        (quarter_circle(), 0.0, 0.5, [r45, 0.0, 0.0, 50.0, r45, 0.0]),
        (quarter_circle(), 0.0, 1.0, [0.0, 0.0, 0.0, 50.0, 50.0, 0.0]),
        (degree_one_peaks(), 2.5, 3.5, [2.5, 2.0, 0.0, 3.5, 4.0, 0.0]),
        (
            degree_one_peaks(),
            0.0,
            6.0,
            [0.0, 0.0, 0.0, 6.0, 20.0, 0.0],
        ),
    ] {
        let body = wire(&curve, lo, hi);
        let got = boxes(&body, None);
        assert_eq!(got.outer, body_box(&body));
        assert_inner("wire", &got, truth, 1e-3 * zone(&body) + 1e-12);
    }
}

/// PF8904: `inner_error` bounds how far the values reached are from the true box where a point's
/// evaluation cancels, on whichever side of it they come out.
///
/// A circle of radius R about (-R, -R, 0) in the plane z = 0, its frame's x at an angle: along x
/// it reaches -R + R h, h the length of the x parts of the frame's two axes. As h² = 1 + d for a d
/// of a few roundings (found with error-free products), that is R d / 2 to a part in 1e16 of
/// itself, and the same along y. A point there is the difference of two numbers of size R.
#[test]
fn the_error_of_the_values_reached_holds_where_they_cancel() {
    for r in [1e6, 1e9, 1e12] {
        for i in 0..200 {
            let a = 0.01 + 0.031 * f64::from(i);
            let f = frame(
                [-r, -r, 0.0],
                [0.0, 0.0, 1.0],
                [fmath::cos(a), fmath::sin(a), 0.0],
            );
            let circle = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            let got = boxes(&wire(&Curve::Circle(circle), 0.0, TAU), None);
            let top = |x: f64, y: f64| {
                let ((xx, lost_x), (yy, lost_y)) = (two_prod(x, x), two_prod(y, y));
                let lost = lost_x + lost_y;
                let (big, small) = (xx.max(yy), xx.min(yy));
                0.5 * r * ((big - 1.0) + small + lost)
            };
            let (x, y) = (f.x(), f.y());
            let error = got.inner_error()[1];
            let reached = got.inner.max();
            for (truth, reached, error) in [
                (top(x.x, y.x), reached.x, error[0]),
                (top(x.y, y.y), reached.y, error[1]),
            ] {
                let off = (reached - truth).abs();
                assert!(off <= error, "{r:e} {i}: {off:e} past {error:e}");
                assert!(error <= 2e-5 + 1e-14 * r, "{r:e} {i}: {error:e}");
            }
        }
    }
}

/// PF8904: a rational curve in a plane x = X has X for its largest x and its least, exactly where
/// X and the weights have so few digits that their products are exact, while the float value of a point
/// of it is a quotient of two rounded sums and can come out past X. The certified side, a rounding
/// or two past X, then lies nearer to that value than X does, and only a point proved to be reached
/// bounds the error. X is far out, where the zone the box is grown by is less than a coordinate's
/// last place.
#[test]
fn a_value_reached_past_the_true_side_is_within_the_error() {
    let mut past = 0;
    for i in 0..600 {
        // 20 bits each.
        let x = f64::from((1 << 20) - 1 - i) * f64::from(1 << 21);
        let digits = |j: u32| 1 + (i * 7919 + j * 104_729 + i * j * 31) % ((1 << 20) - 1);
        let weights = (0..20).map(|j| f64::from(digits(j)) / f64::from(1 << 20));
        let points: Vec<[f64; 3]> = (0..20u32)
            .map(|j| [x, 10.0 * f64::from(j), f64::from(j % 2)])
            .collect();
        let knots: Vec<f64> = (0..30i32)
            .map(|k| f64::from((k - 9).clamp(0, 11)) / 11.0)
            .collect();
        let curve = nurbs_curve(9, &knots, &points, Some(weights.collect()));
        let got = boxes(&wire(&curve, 0.0, 1.0), None);
        let [low, high] = got.inner_error();
        for (reached, side, error, sign) in [
            (got.inner.max().x, got.outer.max().x, high[0], 1.0),
            (got.inner.min().x, got.outer.min().x, low[0], -1.0),
        ] {
            let off = (reached - x).abs();
            assert!(off <= error, "{i}: {off:e} past {error:e}");
            assert!(error <= 1e-13 * x, "{i}: {error:e}");
            assert!(sign * (side - x) >= 0.0, "{i}: {side}");
            past += usize::from(sign * (side - reached) < sign * (reached - x));
        }
    }
    assert!(past > 0, "no value came out past the true side");
}

/// PF8904: with a weight of 1e-320 the numerator w P has lost its last places, and the curve passes
/// through what is stored of it over the weight, not through P. Two arcs meet at a double knot at
/// such a weight of 10000 of the least float: for h = 1.000049 and 0.999951 the numerator is 10000
/// too, so the joint is at x = 1 (y = 2), and no other point is as far out (every other control is
/// at 0 or 0.5). Mirrored, the least x is -1.
#[test]
fn a_joint_is_where_the_stored_numerator_puts_it() {
    let knots = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    for h in [1.000_049, 0.999_951] {
        for sign in [1.0, -1.0] {
            let points = [
                [0.0, 0.0, 0.0],
                [sign * 0.5, 1.0, 0.0],
                [sign * h, 2.0, 0.0],
                [sign * 0.5, 3.0, 0.0],
                [0.0, 4.0, 0.0],
            ];
            let weights = vec![1.0, 1.0, f64::from_bits(10_000), 1.0, 1.0];
            let curve = nurbs_curve(2, &knots, &points, Some(weights));
            assert_eq!(curve.point(0.5), Point3::new(sign, 2.0, 0.0));
            let body = wire(&curve, 0.0, 1.0);
            let edge = Entity::Edge(body.edges().next().unwrap().id());
            for got in [boxes(&body, None), boxes(&body, Some(edge))] {
                let side = |b: Extent3d| (sign * b.min().x).max(sign * b.max().x);
                let [low, high] = got.inner_error();
                let error = if sign > 0.0 { high[0] } else { low[0] };
                let off = (side(got.inner) - 1.0).abs();
                assert!(side(got.outer) >= 1.0, "{h} {sign}: {got:?}");
                assert!(
                    off <= error && error <= 2e-5,
                    "{h} {sign}: {off:e} {error:e}"
                );
            }
        }
    }
}

/// PF8904: a cubic whose weights are all that small has no enclosure (their reciprocals are past a
/// number), so it gets no box, not one that says more than is known.
#[test]
fn a_cubic_of_lost_places_gets_no_box() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let points = [
        [0.0; 3],
        [1.0, 2.0, 0.0],
        [1.000_049, 1.0, 0.0],
        [0.0, 3.0, 0.0],
    ];
    let weights = vec![f64::from_bits(10_000); 4];
    let body = wire(&nurbs_curve(3, &knots, &points, Some(weights)), 0.0, 1.0);
    let mut scratch = Scratch::new();
    let got = with_cx(&mut scratch, &Settings::new(), |cx| {
        tight_body_boxes(&body, cx)
    });
    assert!(matches!(got, Err(BodyqError::Defect(_))), "{got:?}");
}

// ---- conic spans in closed form (PF1689, SD222) ---------------------------------------------

/// The work of boxing `body`'s one edge on a fresh scratch: one unit per side for reading
/// its spans, and one per cell searched.
fn edge_work(body: &Brep) -> u64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let e = body.edges().next().unwrap().id();
    tight_box_charged(
        body,
        Entity::Edge(e),
        &mut scratch,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    budget.used()
}

/// The largest `sign * coordinate(axis)` of `curve` over `[lo, hi]`, as a value it reaches:
/// the best of 20 000 even samples, refined by golden section in the cells beside it.
fn reached_max(curve: &Curve, lo: f64, hi: f64, axis: usize, sign: f64) -> f64 {
    let f = |t: f64| {
        let p = curve.point(t);
        sign * [p.x, p.y, p.z][axis]
    };
    let n = 20_000;
    let at = |i: usize| lo + (hi - lo) * i as f64 / n as f64;
    let best = (0..=n)
        .max_by(|&a, &b| f(at(a)).total_cmp(&f(at(b))))
        .unwrap();
    let (mut a, mut b) = (at(best.saturating_sub(1)), at((best + 1).min(n)));
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..200 {
        let (c, d) = (b - g * (b - a), a + g * (b - a));
        if f(c) < f(d) {
            a = c;
        } else {
            b = d;
        }
    }
    f(at(best)).max(f(0.5 * (a + b)))
}

/// The true box of `curve` over `[lo, hi]` as [`reached_max`] finds it.
fn reached_box(curve: &Curve, lo: f64, hi: f64) -> [f64; 6] {
    let mut t = [0.0; 6];
    for axis in 0..3 {
        t[axis] = -reached_max(curve, lo, hi, axis, -1.0);
        t[axis + 3] = reached_max(curve, lo, hi, axis, 1.0);
    }
    t
}

/// A screw sweep's edge, the path of the point `(12, 0, 0)` five turns about z at pitch 4
/// (the net's row: a rational quadratic arc per station span), is boxed span by span in
/// closed form: radius 12 across the axis, heights 0 to 20, with no cell searched (per side,
/// one unit of work for the ends and one for every 256 spans read).
#[test]
fn a_screw_path_is_boxed_by_its_conic_spans_with_no_cell() {
    let doc = Document::default();
    let m = scx_surface::Screw::new(
        pt([0.0; 3]),
        Vec3::new(0.0, 0.0, 1.0),
        4.0,
        Extent1d::new(0.0, 5.0 * TAU).unwrap(),
        None,
        doc.resolution(),
    )
    .unwrap();
    let path = m.path(pt([12.0, 0.0, 0.0])).unwrap();
    // A span per station gap: two control points each, and one more at the end.
    let spans = (path.points().len() as u64 - 1) / 2;
    let path = Curve::Nurbs(Arc::new(path));
    let (lo, hi) = (0.0, 5.0 * TAU);
    let body = wire(&path, lo, hi);
    let got = boxes(&body, None);
    let truth = [-12.0, -12.0, 0.0, 12.0, 12.0, 20.0];
    assert_tight("screw path", &got.outer, truth, zone(&body) + 1e-9);
    assert_inner("screw path", &got, truth, 1e-3 * zone(&body) + 1e-12);
    assert_eq!(
        edge_work(&body),
        6 * (1 + spans / 256),
        "no cell is searched"
    );
}

/// Rational quadratic spans of any positive weights (a middle weight below 1, an ellipse's;
/// above 1, a hyperbola's; 1, a parabola's; unequal end weights), joined at double knots:
/// each side is the reached largest to within the tolerance, the outer box holds it, and no
/// cell is searched. A cut inside the first span is still searched, and still tight.
#[test]
fn rational_quadratic_spans_of_any_weights_are_boxed_in_closed_form() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.5, 2.5, 3.0, 3.0, 3.0];
    let pts = [
        [0.0, 0.0, 0.0],
        [3.0, 7.0, -2.0],
        [6.0, 1.0, 1.0],
        [9.0, -6.0, 5.0],
        [11.0, 2.0, -4.0],
        [14.0, 9.0, 3.0],
        [15.0, -1.0, 0.5],
    ];
    for w in [
        [1.0, 0.3, 1.0, 2.5, 1.0, 1.0, 1.0],
        [0.7, 1.9, 1.3, 0.4, 2.2, 3.0, 0.9],
    ] {
        let c = nurbs_curve(2, &knots, &pts, Some(w.to_vec()));
        for (lo, hi, cells) in [(0.0, 3.0, false), (0.4, 3.0, true)] {
            let body = wire(&c, lo, hi);
            let got = boxes(&body, None);
            let truth = reached_box(&c, lo, hi);
            assert_tight("conic spans", &got.outer, truth, 3.0 * zone(&body));
            assert_inner("conic spans", &got, truth, 1e-3 * zone(&body) + 1e-12);
            if !cells {
                assert_eq!(edge_work(&body), 6, "weights {w:?}: no cell is searched");
            }
        }
    }
}

/// A cubic B-spline of 15 spans, a quarter of a smooth circle of radius 10 as a tapered
/// extrusion's section is fitted (PF1689's staper): each of its six sides reads the same
/// ends and knot points, evaluated once for all of them. Whole and cut inside its end spans,
/// each side is the reached largest to within the tolerance, and the whole curve, whose
/// control hull meets its ends' values, searches no cell.
#[test]
fn a_cubic_b_spline_is_boxed_from_its_knot_points_with_no_cell() {
    let mut knots = vec![0.0; 4];
    knots.extend((2..16).map(|k| f64::from(k) / 16.0));
    knots.extend([1.0; 4]);
    let pts = [
        [10.0, 0.0, 0.0],
        [10.0, 0.69035593725, 0.0],
        [9.89506673823438, 1.70138136665625, 0.0],
        [9.565395395339845, 2.9802921232695314, 0.0],
        [9.228288273646482, 3.8998870670175774, 0.0],
        [8.806354086511718, 4.7748673379726565, 0.0],
        [8.304619383016604, 5.600206387053711, 0.0],
        [7.728110712242188, 6.3708776651796875, 0.0],
        [7.081854623269532, 7.081854623269532, 0.0],
        [6.37087766517969, 7.728110712242188, 0.0],
        [5.600206387053711, 8.304619383016604, 0.0],
        [4.774867337972657, 8.806354086511718, 0.0],
        [3.8998870670175774, 9.228288273646484, 0.0],
        [2.9802921232695327, 9.565395395339849, 0.0],
        [2.0211090558095695, 9.812648902510743, 0.0],
        [1.0273644137187508, 9.965022246078123, 0.0],
        [0.34517796862499994, 10.000000000000002, 0.0],
        [0.0, 10.0, 0.0],
    ];
    let c = nurbs_curve(3, &knots, &pts, None);
    for (lo, hi, whole) in [(0.0, 1.0, true), (0.03, 0.96, false)] {
        let body = wire(&c, lo, hi);
        let got = boxes(&body, None);
        let truth = reached_box(&c, lo, hi);
        assert_tight("cubic", &got.outer, truth, 3.0 * zone(&body));
        assert_inner("cubic", &got, truth, 1e-3 * zone(&body) + 1e-12);
        if whole {
            assert_eq!(edge_work(&body), 6, "no cell is searched");
        }
    }
}

/// A cubic whose largest `y` is a corner (a knot of multiplicity 3, the control point
/// `(3, 10)`) with both spans rising to it under a hull that passes it (control `y` 11), so
/// both are searched: the knot points are float values (PF1689), only the search's bar, and
/// the side is still proved by the spans, the cells at the corner holding both sides'
/// slopes. The outer side holds the corner and the inner one reaches it.
#[test]
fn a_corner_peak_between_two_searched_spans_is_held() {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let ys = [0.0, 11.0, 9.0, 10.0, 9.0, 11.0, 0.0];
    let pts: Vec<[f64; 3]> = ys
        .iter()
        .zip(0..)
        .map(|(&y, i)| [f64::from(i), y, 0.0])
        .collect();
    let c = nurbs_curve(3, &knots, &pts, None);
    let body = wire(&c, 0.0, 1.0);
    let got = boxes(&body, None);
    let truth = [0.0, 0.0, 0.0, 6.0, 10.0, 0.0];
    assert_tight("corner", &got.outer, truth, 3.0 * zone(&body));
    assert_inner("corner", &got, truth, 1e-3 * zone(&body) + 1e-12);
    assert!(edge_work(&body) > 6, "the two spans are searched");
}

/// A body's box reads each edge once for all the faces that share it (area-mass-perf7): the
/// whole body's outer box holds every face's reached box, and each of its sides is no
/// further out than the farthest of the faces' own tight boxes, each face boxed alone.
#[test]
fn a_body_box_is_held_between_its_faces_reached_and_own_boxes() {
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere] {
        let body = generated(kind, 0, 3);
        let whole = corners(&boxes(&body, None).outer);
        let mut own = [
            f64::INFINITY,
            f64::INFINITY,
            f64::INFINITY,
            -f64::INFINITY,
            -f64::INFINITY,
            -f64::INFINITY,
        ];
        for f in body.faces() {
            let b = boxes(&body, Some(Entity::Face(f.id())));
            let (inner, outer) = (corners(&b.inner), corners(&b.outer));
            for k in 0..6 {
                let (w, i, o) = (whole[k], inner[k], outer[k]);
                if k < 3 {
                    assert!(
                        w <= i,
                        "{kind:?} face {:?}: side {k} {w} past reached {i}",
                        f.id()
                    );
                    own[k] = own[k].min(o);
                } else {
                    assert!(
                        w >= i,
                        "{kind:?} face {:?}: side {k} {w} short of reached {i}",
                        f.id()
                    );
                    own[k] = own[k].max(o);
                }
            }
        }
        for k in 0..6 {
            let within = if k < 3 {
                whole[k] >= own[k]
            } else {
                whole[k] <= own[k]
            };
            assert!(
                within,
                "{kind:?}: side {k} {} past the faces' own {}",
                whole[k], own[k]
            );
        }
    }
}

/// Research 98 (PF2329 S3, the tight boxes): a face's and a body's tight box grow by the
/// face's own accuracy, and by an edge's or vertex's record only where that entity is. The
/// unit cube's top edge along y = 0 records 1e-3: the top's box and the body's reach 1e-3
/// past that edge (low y and high z), but the side away from it (high y) stays within the
/// zone of the true 1 (the whole rim's record grew every side by 1e-3).
#[test]
fn a_record_grows_the_tight_box_only_where_it_is() {
    let cube = crate::common::unit_cube();
    let close = |a: f64, b: f64| (a - b).abs() < 1e-2;
    let edge = cube
        .edges()
        .find(|e| {
            e.bounding_box()
                .is_some_and(|b| close(b.mid().y, 0.0) && close(b.mid().z, 1.0))
        })
        .expect("the top edge along y = 0");
    let mut d = cube.edit();
    d.edge_mut(edge.id()).expect("edge").accuracy = Some(Arc::new(scx_num::cert::Recorded {
        acc: scx_num::units::Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        basis: scx_num::cert::Basis::Measured,
    }));
    let body = finish(d);
    let top = body
        .faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|b| close(b.min().z, 1.0) && close(b.max().z, 1.0))
        })
        .expect("top");
    let z = zone(&body);
    let mut scratch = Scratch::new();
    let whole = with_cx(&mut scratch, &Settings::new(), |cx| {
        tight_body_box(&body, cx).unwrap()
    });
    for (what, b, lo_z) in [
        ("top", tight(&body, Entity::Face(top.id())), 1.0),
        ("body", whole, 0.0),
    ] {
        let [_, ly, lz, _, hy, hz] = corners(&b);
        assert!(
            ly <= -1e-3 && hz >= 1.0 + 1e-3,
            "{what}: the edge's record: {b:?}"
        );
        assert!(hy - 1.0 <= 2.0 * z + 1e-12, "{what}: high y {hy}");
        assert!(lz <= lo_z, "{what}: {b:?}");
    }
}

/// Row PF8011: an edge's record inside the resolution still grows the box. An edge's box is grown by
/// its record and the resolution, and a face's margin does not hold its edges' records: a square whose
/// edge at x = 1 records half the resolution reaches 1.5 of it past that edge, so a point 1.25 out is
/// in the edge's box, and in the face's and the body's.
#[test]
fn an_edges_record_inside_the_resolution_grows_the_box() {
    let surface = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let at = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]].map(|[x, y]| pt([x, y, 0.0]));
    let segs = [0, 1, 2, 3].map(|i| {
        let line = Line::through(at[i], at[(i + 1) % 4]).unwrap();
        (Curve::Line(line), 0.0, 1.0, true)
    });
    let exact = trimmed_face(&surface, &segs, Point2::new(0.5, 0.5));
    let z = zone(&exact);
    let right = exact
        .edges()
        .find(|e| e.start().point().x > 0.5 && e.end().point().x > 0.5)
        .unwrap()
        .id();
    let mut d = exact.edit();
    d.edge_mut(right).unwrap().accuracy = Some(Arc::new(scx_num::cert::Recorded {
        acc: scx_num::units::Accuracy::new(Length::from_mm(0.5 * z)).unwrap(),
        basis: scx_num::cert::Basis::Measured,
    }));
    let body = finish(d);
    let edge = tight(&body, Entity::Edge(right));
    let out = 1.0 + 1.25 * z;
    assert!(edge.max().x >= out, "the edge's own box: {edge:?}");
    let face = body.faces().next().unwrap().id();
    for (what, b) in [
        ("face", tight(&body, Entity::Face(face))),
        ("body", body_box(&body)),
    ] {
        assert!(b.max().x >= out, "{what}: {b:?}");
        let holds = corners(&b).into_iter().zip(corners(&edge)).enumerate();
        for (i, (b, e)) in holds {
            let inside = if i < 3 { b <= e } else { b >= e };
            assert!(inside, "{what}, side {i}: {b} does not hold {e}");
        }
    }
    // with no record, neither box reaches the point
    assert!(body_box(&exact).max().x < out);
}
