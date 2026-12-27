// Written for solidcorex. Apache-2.0.
//! Nets of extreme size or coordinates through the enclosure and the NURBS mesher (the pin's
//! surface-cache tests `huge_homogeneous_control_points_with_small_geometry_build`,
//! `unmeasurable_corpus_surface_is_refused` and `supported_sizes_build`): a net whose weights
//! and homogeneous coordinates are near 1e306 but whose geometry is small, one with a control
//! point at 1e299, and an ordinary net a hundred million units wide. Each is a one-face sheet
//! over the net's whole domain.
//!
//! The first two build, or are refused with a typed cause: never a hang (a watchdog stops the
//! work after a minute), a defect, a NaN, or a box that does not hold the net's own corners. The
//! third meshes as the unit one scaled.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;
use std::sync::mpsc;
use std::time::Duration;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_tess::{Mesh, TessError, TessSpec, tessellate};

/// A clamped net: its knots in u (rows) and v (columns), points `p[i][j]` and the weights.
struct Clamped {
    u: Vec<f64>,
    v: Vec<f64>,
    degrees: [usize; 2],
    p: Vec<Vec<[f64; 3]>>,
    w: Option<Vec<Vec<f64>>>,
}

impl Clamped {
    fn surface(&self) -> NurbsSurface<3> {
        let flat = |rows: &Vec<Vec<[f64; 3]>>| rows.iter().flatten().copied().collect::<Vec<_>>();
        let (m, n) = (self.p.len(), self.p[0].len());
        let net = Net::new(m, n, flat(&self.p)).unwrap();
        let weights = self
            .w
            .as_ref()
            .map(|w| Net::new(m, n, w.iter().flatten().copied().collect()).unwrap());
        let ku = KnotVector::new(self.degrees[0], self.u.clone()).unwrap();
        let kv = KnotVector::new(self.degrees[1], self.v.clone()).unwrap();
        NurbsSurface::new(ku, kv, net, weights).unwrap()
    }

    /// The four corners of the net, which a clamped surface passes through: `(u, v)` low and
    /// high, in the order of the sheet's loop.
    fn corners(&self) -> [[f64; 3]; 4] {
        let (m, n) = (self.p.len() - 1, self.p[0].len() - 1);
        [self.p[0][0], self.p[m][0], self.p[m][n], self.p[0][n]]
    }

    /// A sheet of one face over the whole net: its four sides are the net's boundary control
    /// rows as curves (a clamped net's boundary iso curves), the loop counter-clockwise in uv.
    fn sheet(&self) -> Brep {
        self.sheet_on(Surface::Nurbs(Arc::new(self.surface())))
    }

    fn sheet_on(&self, surface: Surface) -> Brep {
        let doc = Document::default();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let [c00, c10, c11, c01] = self.corners().map(|[x, y, z]| {
            d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
                .unwrap()
        });
        let (m, n) = (self.p.len() - 1, self.p[0].len() - 1);
        let (u0, u1) = (
            self.u[self.degrees[0]],
            self.u[self.u.len() - 1 - self.degrees[0]],
        );
        let (v0, v1) = (
            self.v[self.degrees[1]],
            self.v[self.v.len() - 1 - self.degrees[1]],
        );
        let weights = |ws: Vec<usize>, along_v: bool, fixed: usize| {
            self.w.as_ref().map(|w| {
                ws.iter()
                    .map(|&k| if along_v { w[fixed][k] } else { w[k][fixed] })
                    .collect::<Vec<_>>()
            })
        };
        // The side along u at column `j`, along v at row `i`.
        let along_u = |j: usize| {
            let ks: Vec<usize> = (0..=m).collect();
            let pts = ks.iter().map(|&i| self.p[i][j]).collect();
            let k = KnotVector::new(self.degrees[0], self.u.clone()).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(k, pts, weights(ks, false, j)).unwrap(),
            ))
        };
        let along_v = |i: usize| {
            let ks: Vec<usize> = (0..=n).collect();
            let pts = ks.iter().map(|&j| self.p[i][j]).collect();
            let k = KnotVector::new(self.degrees[1], self.v.clone()).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(k, pts, weights(ks, true, i)).unwrap(),
            ))
        };
        let mut side = |curve: Curve, lo: f64, hi: f64, ends| {
            let shape = EdgeShape::Curve {
                curve,
                interval: Extent1d::new(lo, hi).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let bottom = side(along_u(0), u0, u1, [c00, c10]);
        let right = side(along_v(m), v0, v1, [c10, c11]);
        let top = side(along_u(n), u0, u1, [c01, c11]);
        let left = side(along_v(0), v0, v1, [c00, c01]);
        // A side's pcurve is its own line in uv, over the parameters of its curve.
        let line = |origin: [f64; 2], dir: [f64; 2], lo: f64, hi: f64| UseGeom::Pcurve {
            curve: Curve2::Line(
                Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1])).unwrap(),
            ),
            interval: Extent1d::new(lo, hi).unwrap(),
        };
        let (fw, rv) = (Sense::Forward, Sense::Reversed);
        let uses = vec![
            EdgeUse::new(bottom, fw, line([0.0, v0], [1.0, 0.0], u0, u1)),
            EdgeUse::new(right, fw, line([u1, 0.0], [0.0, 1.0], v0, v1)),
            EdgeUse::new(top, rv, line([0.0, v1], [1.0, 0.0], u0, u1)),
            EdgeUse::new(left, rv, line([u0, 0.0], [0.0, 1.0], v0, v1)),
        ];
        let face = FaceRecord::new(surface, [outside, outside], vec![LoopRecord::new(uses)]);
        d.add_face(face).unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }
}

/// `tessellate` of `body` at `chord`, stopped by a watchdog after a minute: `Err(Cancelled)` there
/// is the hang the pin's tests are about.
fn mesh_within_a_minute(body: &Brep, chord: f64) -> Result<Mesh, TessError> {
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
    let stop = Stop::new();
    let (done, wait) = mpsc::channel::<()>();
    std::thread::scope(|s| {
        let stop = &stop;
        s.spawn(move || {
            if wait.recv_timeout(Duration::from_secs(60)).is_err() {
                stop.set();
            }
        });
        let out = tessellate(body, &spec, &mut Budget::unlimited(), stop);
        drop(done);
        out
    })
}

/// The box of the surface over its domain is finite, and holds the net's four corners, which a
/// clamped surface passes through.
fn box_holds_the_corners(net: &Clamped) -> bool {
    let surface = Surface::Nurbs(Arc::new(net.surface()));
    let Surface::Nurbs(n) = &surface else {
        unreachable!()
    };
    let Some(b) = surface.box_over(n.domain()) else {
        // Refused: the typed answer for a box that cannot be enclosed.
        return false;
    };
    let finite = [b.min(), b.max()]
        .iter()
        .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite());
    assert!(finite, "a box with a non-finite side: {b:?}");
    for [x, y, z] in net.corners() {
        assert!(
            b.contains_point(Point3::new(x, y, z), 0.0),
            "{b:?} misses {x} {y} {z}"
        );
    }
    true
}

/// Every vertex of a mesh of a net is finite.
fn assert_finite(m: &Mesh) {
    for p in &m.positions {
        assert!(
            p.x.is_finite() && p.y.is_finite() && p.z.is_finite(),
            "{p:?}"
        );
    }
    for n in m.normals.iter().flatten() {
        assert!(
            n.x.is_finite() && n.y.is_finite() && n.z.is_finite(),
            "{n:?}"
        );
    }
}

/// A net of degree (2, 1) whose weights are all `weight` over the hundred-unit geometry of the
/// pin's `huge_homogeneous_control_points_with_small_geometry_build` (homogeneous coordinates
/// of `weight` times the points'). Equal weights cancel: the surface is the polynomial one on
/// the points, so by the convex hull property every point of it, and so every vertex of a
/// mesh, is in the box of the control points, and the box of the enclosure holds the corners.
fn assert_builds_over_weights_of(weight: f64) {
    let h = |x: f64, y: f64, z: f64| [x, y, z];
    let p = vec![
        vec![h(-57.74, -4.79, -20.02), h(-9.0, 3.69, -2.39)],
        vec![h(3.65, -7.33, -5.68), h(-9.0, 4.03, -0.80)],
        vec![h(6.12, -0.788, 2.96), h(6.83, 4.25, 1.05)],
    ];
    let net = Clamped {
        u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        v: vec![0.0, 0.0, 1.0, 1.0],
        degrees: [2, 1],
        w: Some(vec![vec![weight; 2]; 3]),
        p,
    };
    assert!(
        box_holds_the_corners(&net),
        "the enclosure refused a unit-size net"
    );
    let mesh = mesh_within_a_minute(&net.sheet(), 1.0)
        .unwrap_or_else(|e| panic!("a normalising huge net must build: {e:?}"));
    assert!(!mesh.triangles.is_empty());
    assert_finite(&mesh);
    let (lo, hi) = (
        net.p
            .iter()
            .flatten()
            .fold([f64::MAX; 3], |a, q| [0, 1, 2].map(|k| a[k].min(q[k]))),
        net.p
            .iter()
            .flatten()
            .fold([f64::MIN; 3], |a, q| [0, 1, 2].map(|k| a[k].max(q[k]))),
    );
    let slack = 1e-9 * 60.0;
    for q in &mesh.positions {
        let q = [q.x, q.y, q.z];
        assert!(
            (0..3).all(|k| q[k] >= lo[k] - slack && q[k] <= hi[k] + slack),
            "{q:?} outside the control points' box {lo:?} {hi:?}"
        );
    }
}

/// Weights of 1e300: the surface's weighted points are near 1e302, and it builds.
#[test]
fn a_net_over_weights_of_1e300_builds() {
    assert_builds_over_weights_of(1e300);
}

/// The pin's `huge_homogeneous_control_points_with_small_geometry_build` as it is: weights of
/// 1e306, the weighted points near 6e307 (1e306 below `f64::MAX`'s 1.8e308), geometry still
/// small. The pin builds it, and so does the mesher: its bounds read the net and its edges with
/// the weights scaled near one, exactly (PF1833; before, the first edge refused `NoBound`).
#[test]
fn a_net_of_huge_homogeneous_coordinates_over_small_geometry_builds() {
    assert_builds_over_weights_of(1e306);
}

/// The pin's `unmeasurable_corpus_surface_is_refused` (`surface.surface_point_solve_p3`'s
/// `fuzz00349_rust_hang`): a net of degree (1, 3) with a homogeneous `y` of 1e300 at one control
/// point, so a point at 7e299, and knots `[-0.767, 2.150]`. The pin refuses its approximation
/// (the angle arithmetic overflows); here the enclosure and the mesher either build it or refuse
/// it with a typed cause, in the time a watchdog gives them: not a hang, not a defect, no NaN.
#[test]
fn an_unmeasurable_net_is_refused_or_built_and_never_hangs() {
    let h = |x: f64, y: f64, z: f64, w: f64| [x / w, y / w, z / w];
    let p = vec![
        vec![
            h(
                0.000_282_115_039_950_964_9,
                0.0,
                0.0,
                0.940_383_466_503_216_2,
            ),
            h(
                0.000_596_645_716_953_504_6,
                0.000_198_881_905_651_168_2,
                0.0,
                1.988_819_056_511_682,
            ),
            h(
                0.000_413_727_792_694_957_6,
                1e300,
                0.0,
                1.379_092_642_316_525_3,
            ),
            h(
                0.000_544_244_248_406_755,
                0.000_544_244_248_406_755,
                0.0,
                1.814_147_494_689_183_1,
            ),
        ],
        vec![
            h(
                -0.000_254_573_732_578_935_63,
                0.0,
                0.000_190_172_254_527_736_9,
                1.059_209_724_859_549_1,
            ),
            h(
                -0.000_222_818_281_601_881_3,
                9.270_842_217_628_493e-5,
                0.000_166_450_224_589_008_12,
                0.927_084_221_762_849_2,
            ),
            h(
                -0.000_158_640_632_839_373_26,
                0.000_132_011_813_912_682_52,
                0.000_118_508_089_979_063_46,
                0.660_059_069_563_412_6,
            ),
            h(
                -0.000_345_623_933_991_531_4,
                0.000_431_413_203_930_455,
                0.000_258_188_785_151_016_86,
                1.438_044_013_101_516_6,
            ),
        ],
    ];
    let w = vec![
        vec![
            0.940_383_466_503_216_2,
            1.988_819_056_511_682,
            1.379_092_642_316_525_3,
            1.814_147_494_689_183_1,
        ],
        vec![
            1.059_209_724_859_549_1,
            0.927_084_221_762_849_2,
            0.660_059_069_563_412_6,
            1.438_044_013_101_516_6,
        ],
    ];
    let (lo, hi) = (-0.767_456_479_409_241_3, 2.150_404_835_288_109_8);
    let net = Clamped {
        u: vec![0.0, 0.0, 1.0, 1.0],
        v: [vec![lo; 4], vec![hi; 4]].concat(),
        degrees: [1, 3],
        w: Some(w),
        p,
    };
    // The box: refused (None), or finite and holding the corners.
    box_holds_the_corners(&net);
    match mesh_within_a_minute(&net.sheet(), 1.0) {
        Ok(m) => assert_finite(&m),
        Err(TessError::Cancelled) => panic!("the mesher did not finish in a minute"),
        Err(TessError::Defect(d)) => panic!("a defect, not a refusal: {d:?}"),
        // Refused, unsupported or out of budget: typed causes.
        Err(_) => {}
    }
}

/// The pin's `supported_sizes_build`: an ordinary cubic net and the same one a hundred million
/// units wide. The net `(i, j, 0.3 i j) s` for `i, j` in `0..4` is the saddle `x = 3 s u`,
/// `y = 3 s v`, `z = 0.3 x y / s`, so every vertex of the mesh is on it to rounding at either
/// scale, and the two meshes are one mesh with the same triangles, the larger `s` times the
/// smaller.
#[test]
fn an_ordinary_net_and_one_a_hundred_million_wide_mesh_alike() {
    let saddle = |s: f64| Clamped {
        u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        degrees: [3, 3],
        w: None,
        p: (0..4)
            .map(|i| {
                (0..4)
                    .map(|j| {
                        [
                            f64::from(i) * s,
                            f64::from(j) * s,
                            f64::from(i * j) * 0.3 * s,
                        ]
                    })
                    .collect()
            })
            .collect(),
    };
    let mesh = |s: f64| {
        let m = mesh_within_a_minute(&saddle(s).sheet(), 0.05 * s).unwrap();
        assert!(!m.triangles.is_empty(), "scale {s}");
        assert_finite(&m);
        for p in &m.positions {
            let want = 0.3 * p.x * p.y / s;
            assert!(
                (p.z - want).abs() <= 1e-9 * s,
                "scale {s}: {p:?} is {} off the saddle",
                (p.z - want).abs()
            );
        }
        m
    };
    let (small, big) = (mesh(1.0), mesh(1e8));
    // The same triangles: a quad cut on one diagonal or the other is the one rounding tie, and
    // the list's order and each triangle's first corner are the mesher's own.
    let canonical = |m: &Mesh| {
        let mut t: Vec<[u32; 3]> = m
            .triangles
            .iter()
            .map(|&[a, b, c]| [[a, b, c], [b, c, a], [c, a, b]].into_iter().min().unwrap())
            .collect();
        t.sort_unstable();
        t
    };
    assert_eq!(canonical(&small), canonical(&big));
    for (a, b) in small.positions.iter().zip(&big.positions) {
        let worst = [(a.x, b.x), (a.y, b.y), (a.z, b.z)]
            .iter()
            .map(|(a, b)| (a * 1e8 - b).abs())
            .fold(0.0_f64, f64::max);
        assert!(worst <= 1e-12 * 1e8, "{a:?} scaled is {worst} from {b:?}");
    }
}

/// A quarter circle between the coordinate planes, with two distinct, positive end
/// radii and zero slope at each end. The small section is a rim with its own samples.
fn check_positive_round(p: f64, q: f64) {
    use scx_curve::Line;
    use scx_num::{frame::Frame, vector3d::Vec3};
    use scx_nurbs_surface::ParamAxis::{U, V};
    use scx_surface::blend::{Blend, Law, LawRound, Measure, NetFit, Section, Side, Size, Support};
    use scx_surface::{BlendSurface, Plane, Procedural};

    let x = Vec3::X;
    let supports = [Vec3::Z, Vec3::Y].map(|z| {
        let plane = Plane::new(Frame::new(Point3::ORIGIN, z, x).unwrap());
        let rail = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        Support::new(
            Arc::new(Surface::Plane(plane)),
            Side::Front,
            Curve2::Line(rail),
        )
    });
    let spine = Curve::Line(Line::new(Point3::ORIGIN, x).unwrap());
    let law = Law::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[p, p, q, q],
        0.0,
        0.01,
    )
    .unwrap();
    let blend = Blend::new(supports, spine, Size::Law(law), Section::Circle).unwrap();
    let mut budget = Budget::new(10_000_000);
    let stop = Stop::new();
    let run = Extent1d::new(0.0, 100.0).unwrap();
    let net = blend
        .to_nurbs(run, 1e-6, NetFit::Exact, &mut budget, &stop)
        .unwrap();
    let face = Procedural::new(BlendSurface::from(net)).unwrap();
    let n = face.net();
    let rim = Clamped {
        u: n.knots(U).to_vec(),
        v: n.knots(V).to_vec(),
        degrees: [n.degree(U), n.degree(V)],
        p: n.points().rows().map(<[_]>::to_vec).collect(),
        w: n.weights().map(|w| w.rows().map(<[_]>::to_vec).collect()),
    };
    let body = rim.sheet_on(face.into());
    let spec = TessSpec::new(Length::from_mm(0.02), body.resolution())
        .unwrap()
        .with_angle(0.05)
        .unwrap();
    let m = tessellate(&body, &spec, &mut budget, &stop).unwrap();
    assert!(!m.triangles.is_empty());
    assert_eq!(m.normals.len(), m.triangles.len());
    assert_eq!(m.chord_bound.len(), 1);
    assert!(m.chord_bound[0].1 <= spec.chord());
    for &[a, b, c] in &m.normals {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            assert!(
                u.angle_between(v).unwrap() <= spec.angle().unwrap(),
                "{p} to {q}"
            );
        }
    }
}

/// The centroids of folded triangles used to run down the rim in one direction (#701).
#[test]
fn a_round_with_a_small_positive_radius_meshes_in_both_directions() {
    check_positive_round(0.001, 20.0);
    check_positive_round(20.0, 0.001);
}

/// The section turns more than 0.05 radians within the zone of each end vertex.
#[test]
fn a_small_end_section_keeps_its_turn_inside_the_vertex_zone() {
    check_positive_round(20.0, 0.0001);
}
