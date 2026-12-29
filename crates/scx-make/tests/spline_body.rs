// Written for solidcorex. Apache-2.0.
//! Truth tests for [`scx_make::spline_body`] (88 `PT700`): bodies laid out from faces on
//! B-spline surfaces bounded by B-spline edges. Every expected value is a closed form (a box's
//! volume and area, a cylinder's `pi r^2 h` and `2 pi r (r + h)`) or a named refusal; none is
//! read from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{
    BodyKind, CavityCause, MakeError, SplineBody, SplineBodyFault, SplineEdge, SplineFace,
    spline_body,
};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn make(body: &SplineBody) -> Result<Brep, MakeError> {
    with_cx(|cx| spline_body(body, cx)).map(|m| m.body)
}

fn class(b: &Brep) -> Class {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    found.class
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "{got} (want {want})"
    );
}

fn bezier(d: usize) -> KnotVector {
    let mut k = vec![0.0; d + 1];
    k.extend(vec![1.0; d + 1]);
    KnotVector::new(d, k).unwrap()
}

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

/// The degree-1 B-spline line from `a` to `b` on `[0, 1]`.
fn spline_line(a: [f64; 3], b: [f64; 3]) -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(bezier(1), vec![a, b], None).unwrap(),
    ))
}

/// Faces of a polyhedron, each a bilinear B-spline patch on four corners counter-clockwise
/// about the outward normal (so the natural normal points out), bounded by B-spline lines
/// shared between the faces.
struct Patches {
    body: SplineBody,
    lines: BTreeMap<(usize, usize), usize>,
}

impl Patches {
    fn new(kind: BodyKind) -> Self {
        Self {
            body: SplineBody {
                collapsed: Vec::new(),
                points: Vec::new(),
                edges: Vec::new(),
                faces: Vec::new(),
                kind,
            },
            lines: BTreeMap::new(),
        }
    }

    fn line(&mut self, a: usize, b: usize) -> (usize, Sense) {
        let key = (a.min(b), a.max(b));
        let n = self.body.edges.len();
        let e = *self.lines.entry(key).or_insert(n);
        if e == n {
            let (p, q) = (self.body.points[key.0], self.body.points[key.1]);
            self.body.edges.push(SplineEdge {
                curve: spline_line([p.x, p.y, p.z], [q.x, q.y, q.z]),
                interval: unit(),
                ends: [key.0, key.1],
                accuracy: None,
            });
        }
        (
            e,
            if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            },
        )
    }

    fn quad(&mut self, c: [usize; 4]) {
        let p = c.map(|i| {
            let q = self.body.points[i];
            [q.x, q.y, q.z]
        });
        // P[i][j] at u = i, v = j: corners 0 (0,0), 1 (1,0), 2 (1,1), 3 (0,1).
        let net = Net::new(2, 2, vec![p[0], p[3], p[1], p[2]]).unwrap();
        let surface = Surface::Nurbs(Arc::new(
            NurbsSurface::new(bezier(1), bezier(1), net, None).unwrap(),
        ));
        let lp = (0..4).map(|k| self.line(c[k], c[(k + 1) % 4])).collect();
        self.body.faces.push(SplineFace {
            pcurves: Vec::new(),
            surface,
            front: Sense::Forward,
            loops: vec![lp],
        });
    }

    /// An axis-aligned box from `lo` with sides `d`.
    fn cube(&mut self, lo: [f64; 3], d: [f64; 3]) {
        let base = self.body.points.len();
        for i in 0..8 {
            let at = |k: usize| lo[k] + if (i >> k) & 1 == 1 { d[k] } else { 0.0 };
            self.body.points.push(Point3::new(at(0), at(1), at(2)));
        }
        let b = |i: usize| base + i;
        for q in [
            [0, 2, 3, 1], // z = lo, outward -z
            [4, 5, 7, 6], // z = hi
            [0, 1, 5, 4], // y = lo
            [2, 6, 7, 3], // y = hi
            [0, 4, 6, 2], // x = lo
            [1, 3, 7, 5], // x = hi
        ] {
            self.quad(q.map(b));
        }
    }
}

#[test]
fn a_box_of_bilinear_spline_patches_bounded_by_spline_lines_is_its_volume() {
    let mut p = Patches::new(BodyKind::Solid);
    p.cube([1.0, -2.0, 3.0], [10.0, 4.0, 5.0]);
    let b = make(&p.body).unwrap();
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (6, 12, 8)
    );
    close(volume(&b), 200.0);
    close(area(&b), 2.0 * (40.0 + 50.0 + 20.0));
}

#[test]
fn two_boxes_that_share_no_edge_are_two_solids() {
    let mut p = Patches::new(BodyKind::Solid);
    p.cube([0.0; 3], [2.0; 3]);
    p.cube([5.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let b = make(&p.body).unwrap();
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(b.regions().len(), 3, "the outside and two solids");
    close(volume(&b), 8.0 + 6.0);
}

#[test]
fn an_open_set_of_patches_is_a_sheet_of_their_area() {
    let mut p = Patches::new(BodyKind::Sheet);
    p.body.points = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 5.0, 0.0],
        [0.0, 5.0, 0.0],
        [10.0, 5.0, 4.0],
        [0.0, 5.0, 4.0],
    ]
    .map(pt)
    .to_vec();
    p.quad([0, 1, 2, 3]);
    p.quad([3, 2, 4, 5]);
    let b = make(&p.body).unwrap();
    assert_eq!(class(&b), Class::Sheet);
    assert_eq!(b.faces().len(), 2);
    close(area(&b), 50.0 + 40.0);
}

/// A cylinder of radius `r` and height `h`: its wall the exact rational quadratic circle (nine
/// points, weights `1/sqrt 2` at the square's corners) moved along z, its rims that circle as
/// closed B-spline edges, a B-spline line for the seam and planar caps.
fn spline_cylinder(r: f64, h: f64) -> SplineBody {
    spline_cylinder_from(r, h, 0.0, spline_line([r, 0.0, 0.0], [r, 0.0, h]))
}

/// [`spline_cylinder`] with its wall's net from angle `start` (its rims still from angle 0)
/// and `seam` from `(r, 0, 0)` to `(r, 0, h)` on `[0, 1]`.
fn spline_cylinder_from(r: f64, h: f64, start: f64, seam: Curve) -> SplineBody {
    let ring_from = |a0: f64, z: f64| -> (Vec<[f64; 3]>, Vec<f64>) {
        (0..9)
            .map(|k| {
                let a = a0 + k as f64 * PI / 4.0;
                let (d, w) = if k % 2 == 1 {
                    (r * 2f64.sqrt(), FRAC_1_SQRT_2)
                } else {
                    (r, 1.0)
                };
                {
                    let (s, c) = scx_num::fmath::sin_cos(a);
                    ([d * c, d * s, z], w)
                }
            })
            .unzip()
    };
    let knots = || {
        KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap()
    };
    let rim = |z: f64| {
        let (p, w) = ring_from(0.0, z);
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), p, Some(w)).unwrap()))
    };
    let (lo, w) = ring_from(start, 0.0);
    let (hi, _) = ring_from(start, h);
    let pts: Vec<[f64; 3]> = lo.iter().zip(&hi).flat_map(|(a, b)| [*a, *b]).collect();
    let ws: Vec<f64> = w.iter().flat_map(|&w| [w, w]).collect();
    let wall = NurbsSurface::new(
        knots(),
        bezier(1),
        Net::new(9, 2, pts).unwrap(),
        Some(Net::new(9, 2, ws).unwrap()),
    )
    .unwrap();
    let cap = |z: f64| {
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    };
    let whole = Extent1d::new(0.0, 4.0).unwrap();
    let (f, b) = (Sense::Forward, Sense::Reversed);
    SplineBody {
        collapsed: Vec::new(),
        points: vec![pt([r, 0.0, 0.0]), pt([r, 0.0, h])],
        edges: vec![
            SplineEdge {
                curve: rim(0.0),
                interval: whole,
                ends: [0, 0],
                accuracy: None,
            },
            SplineEdge {
                curve: rim(h),
                interval: whole,
                ends: [1, 1],
                accuracy: None,
            },
            SplineEdge {
                curve: seam,
                interval: unit(),
                ends: [0, 1],
                accuracy: None,
            },
        ],
        faces: vec![
            SplineFace {
                pcurves: Vec::new(),
                surface: Surface::Nurbs(Arc::new(wall)),
                front: f,
                loops: vec![vec![(0, f), (2, f), (1, b), (2, b)]],
            },
            SplineFace {
                pcurves: Vec::new(),
                surface: cap(0.0),
                front: b,
                loops: vec![vec![(0, f)]],
            },
            SplineFace {
                pcurves: Vec::new(),
                surface: cap(h),
                front: f,
                loops: vec![vec![(1, f)]],
            },
        ],
        kind: BodyKind::Solid,
    }
}

#[test]
fn a_rational_spline_cylinder_with_spline_rims_is_its_volume() {
    let (r, h) = (5.0, 4.0);
    let b = make(&spline_cylinder(r, h)).unwrap();
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(b.faces().len(), 3);
    close(volume(&b), PI * r * r * h);
    close(area(&b), 2.0 * PI * r * (r + h));
}

/// The cubic from `(r, 0, 0)` to `(r, 0, h)` bowed `bend` either way across angle 0.
fn bowed_seam(r: f64, h: f64, bend: f64) -> Curve {
    let pts = vec![
        [r, 0.0, 0.0],
        [r, bend, h / 3.0],
        [r, -bend, 2.0 * h / 3.0],
        [r, 0.0, h],
    ];
    Curve::Nurbs(Arc::new(NurbsCurve::new(bezier(3), pts, None).unwrap()))
}

/// The wall is closed with no period of its own; its seam bows across the net's cut (start
/// 0), or its rims cross it (start 0.3): the proved period carries the pcurves across (88
/// `PT700c`). The bowed seam cuts the wall but not the solid: `pi r^2 h` and `2 pi r (r + h)`.
#[test]
fn a_closed_spline_wall_with_a_curved_seam_is_its_volume_and_area() {
    let (r, h) = (5.0, 4.0);
    for start in [0.0, 0.3] {
        let b = make(&spline_cylinder_from(r, h, start, bowed_seam(r, h, 0.02))).unwrap();
        assert_eq!(class(&b), Class::Solid, "start {start}");
        assert_eq!(b.faces().len(), 3, "start {start}");
        close(volume(&b), PI * r * r * h);
        close(area(&b), 2.0 * PI * r * (r + h));
    }
}

fn fault(r: Result<Brep, MakeError>) -> SplineBodyFault {
    match r {
        Err(MakeError::SplineBody(f)) => f,
        other => panic!("{other:?}"),
    }
}

#[test]
fn no_faces_is_refused() {
    let p = Patches::new(BodyKind::Solid);
    assert_eq!(fault(make(&p.body)), SplineBodyFault::NoFaces);
}

#[test]
fn an_index_past_the_points_or_edges_is_refused_by_place() {
    let mut p = Patches::new(BodyKind::Solid);
    p.cube([0.0; 3], [1.0; 3]);
    let mut bad = p.body.clone();
    bad.faces[3].loops[0][2].0 = 99;
    assert_eq!(fault(make(&bad)), SplineBodyFault::Loop { face: 3, lp: 0 });
    let mut bad = p.body.clone();
    bad.faces[1].loops.push(Vec::new());
    assert_eq!(fault(make(&bad)), SplineBodyFault::Loop { face: 1, lp: 1 });
    let mut bad = p.body;
    bad.edges[5].ends[1] = 8;
    assert_eq!(fault(make(&bad)), SplineBodyFault::EdgePoint { edge: 5 });
}

#[test]
fn a_solid_that_does_not_close_or_is_inside_out_is_refused_by_finish() {
    let mut p = Patches::new(BodyKind::Solid);
    p.cube([0.0; 3], [1.0; 3]);
    let mut open = p.body.clone();
    open.faces.pop();
    assert!(matches!(fault(make(&open)), SplineBodyFault::Unfinished(_)));
    let mut inside_out = p.body;
    for f in &mut inside_out.faces {
        f.front = Sense::Reversed;
    }
    assert!(matches!(
        fault(make(&inside_out)),
        SplineBodyFault::Unfinished(_)
    ));
}

/// The body with a rim across its wall's cut, or a seam bowed across it.
fn over_the_cut() -> [(f64, Brep); 2] {
    [0.0, 0.3].map(|start| {
        let b = make(&spline_cylinder_from(
            5.0,
            4.0,
            start,
            bowed_seam(5.0, 4.0, 0.02),
        ))
        .unwrap();
        (start, b)
    })
}

/// Its pcurves run past the end of the wall's net, so the net's period has to go with it
/// wherever the body goes: turned and moved (PF717; the image lost it, and its wall's
/// pcurves stood off the net), and in a mirror, which reads the wall's net backwards.
#[test]
fn a_wall_over_its_nets_cut_moves() {
    let turn = Affine::rotation(Point3::new(3.0, 1.0, 2.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mirror = Affine::reflection(Point3::new(1.0, 2.0, 0.5), Vec3::new(1.0, 2.0, 3.0)).unwrap();
    for (start, b) in over_the_cut() {
        for (what, map) in [("turn", &turn), ("mirror", &mirror)] {
            let mut d = b.edit();
            d.transform(map, &Document::default())
                .unwrap_or_else(|e| panic!("start {start}, {what}: {e:?}"));
            let b = d
                .finish(&Document::default())
                .unwrap_or_else(|e| panic!("start {start}, {what}: {e:?}"))
                .0;
            assert_eq!(class(&b), Class::Solid, "start {start}, {what}");
            close(volume(&b), 100.0 * PI);
            close(area(&b), 90.0 * PI);
        }
    }
}

/// And in a record (PF717; versions up to 3 wrote the net without its period).
#[test]
fn a_wall_over_its_nets_cut_reads_back() {
    for (start, b) in over_the_cut() {
        let bytes = scx_record::encode(&b).unwrap();
        let back = scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default())
            .unwrap_or_else(|e| panic!("start {start}: {e:?}"));
        assert!(back.same_content(&b), "start {start}");
        assert_eq!(scx_record::encode(&back).unwrap(), bytes);
        assert_eq!(class(&back), Class::Solid, "start {start}");
        close(volume(&back), 100.0 * PI);
    }
}

/// A skewed cell of volume 4 in the corner of a box, bounding a cavity: clear of the box's own
/// corner it is one; at that corner it touches, whether it has a point of its own there or the
/// box's, and is refused as that.
#[test]
fn a_cavity_at_a_corner_of_its_solid_touches_it() {
    let cell = |at: f64, shared: bool| {
        let mut p = Patches::new(BodyKind::Solid);
        p.cube([0.0; 3], [10.0; 3]);
        // the cell's points but its first, which is the box's or is put last
        let base = p.body.points.len();
        let sides = [[2.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 2.0]];
        for i in 1..8 {
            let to = |x: usize| {
                at + (0..3)
                    .map(|k| ((i >> k) & 1) as f64 * sides[k][x])
                    .sum::<f64>()
            };
            p.body.points.push(Point3::new(to(0), to(1), to(2)));
        }
        if !shared {
            p.body.points.push(Point3::new(at, at, at));
        }
        let first = if shared { 0 } else { base + 7 };
        // the faces of `cube`, each the other way round
        for q in [
            [1, 3, 2, 0],
            [6, 7, 5, 4],
            [4, 5, 1, 0],
            [3, 7, 6, 2],
            [2, 6, 4, 0],
            [5, 7, 3, 1],
        ] {
            p.quad(q.map(|i: usize| if i == 0 { first } else { base + i - 1 }));
        }
        make(&p.body)
    };
    let clear = cell(1.0, false).unwrap();
    assert_eq!(class(&clear), Class::Solid);
    close(volume(&clear), 1000.0 - 4.0);
    for shared in [false, true] {
        let got = fault(cell(0.0, shared));
        assert!(
            matches!(
                got,
                SplineBodyFault::Cavity {
                    cause: CavityCause::Touching,
                    ..
                }
            ),
            "{shared}: {got:?}"
        );
    }
}
