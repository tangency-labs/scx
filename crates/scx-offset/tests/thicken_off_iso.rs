// Written for solidcorex. Apache-2.0.
//! `thicken` of a bicubic sheet whose rim leaves the iso lines (row `PF718`, the pin's ruled
//! side wall between an edge use and its offset, `build_side_wall_of_edgeuse_with`): one
//! trimmed by a diagonal line in uv (the image on the net exact), and one cut by a plane (a
//! fitted pcurve, the image a certified fit). Each is thickened out and in, and its volume
//! judged against the Steiner integral over the trimmed region, by Gauss quadrature on the
//! source surface, read nowhere from the kernel's build.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::{Class, Scope, Undecided};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{BodyKind, Bound, SplineBody, SplineEdge, SplineFace, SplinePcurve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{Join, OffsetError, OffsetUnsupported, SheetWhy, Thicken, thicken};
use scx_surface::{Plane, Surface};

/// `z = f(x, y)` over `[0, 10]^2`, `x = 10 u` and `y = 10 v` exactly: one bicubic Bézier
/// patch, its control heights a gentle hill (least radius of curvature about 5).
fn hill() -> NurbsSurface<3> {
    let z = [
        [0.0, 0.6, 0.8, 0.2],
        [0.5, 2.0, 1.6, 0.6],
        [0.2, 1.4, 2.2, 0.9],
        [0.0, 0.3, 0.9, 0.4],
    ];
    let mut points = Vec::new();
    for (i, row) in z.iter().enumerate() {
        for (j, &h) in row.iter().enumerate() {
            let at = |k: usize| 10.0 * f64::from(u8::try_from(k).unwrap()) / 3.0;
            points.push([at(i), at(j), h]);
        }
    }
    let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(kv(), kv(), Net::new(4, 4, points).unwrap(), None).unwrap()
}

/// The quadrilateral of the hill over `(0, 0)`, `(1, 0)`, `(1, 1/4)`, `(0, 3/4)` in uv: three
/// sides on iso lines and the fourth the diagonal from `(1, 1/4)` to `(0, 3/4)`, its pcurve
/// that line (a cubic B-spline along it at the same speed where `spline`) and its curve the
/// net along it, exactly. Every pcurve is stated.
fn quad(s: &NurbsSurface<3>, spline: bool) -> Brep {
    quad_off(s, spline, Vec3::ZERO, Loose::Between)
}

/// How the diagonal of [`quad_off`] is off the hill.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Loose {
    /// Between its ends alone.
    Between,
    /// Its curve all along: it ends off its vertices, which record that too.
    Curve,
    /// Its pcurve, whose ends are off the vertices along the hill; its curve is the net's.
    Pcurve,
}

/// [`quad`] with the diagonal `loose` by no more than `off`, which it records: the control points of
/// its curve moved by it, or its pcurve moved so far along the hill.
fn quad_off(s: &NurbsSurface<3>, spline: bool, off: Vec3, loose: Loose) -> Brep {
    let corners =
        [(0.0, 0.0), (1.0, 0.0), (1.0, 0.25), (0.0, 0.75)].map(|(u, v)| Point2::new(u, v));
    let surface = Surface::Nurbs(Arc::new(s.clone()));
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edges = Vec::new();
    let mut pcurves = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let line = Line2::new(a, b - a).unwrap();
        let curve = scx_nurbs_surface::parameter_line::extract(
            s,
            [a.x, a.y],
            [b.x, b.y],
            &mut Budget::unlimited(),
        )
        .unwrap();
        let bowed = i == 2 && off != Vec3::ZERO;
        let curve = if bowed && loose != Loose::Pcurve {
            bow(&curve, off, loose == Loose::Curve)
        } else {
            curve
        };
        edges.push(SplineEdge {
            curve: Curve::Nurbs(Arc::new(curve)),
            interval: unit,
            ends: [i, (i + 1) % 4],
            accuracy: bowed.then(|| gap(off)),
        });
        let pcurve = if spline && i == 2 {
            let at = |k: f64| [a.x + (b.x - a.x) * k, a.y + (b.y - a.y) * k];
            let cubic = NurbsCurve::new(
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0)],
                None,
            )
            .unwrap();
            Curve2::Nurbs(Arc::new(cubic))
        } else if bowed && loose == Loose::Pcurve {
            // the hill is 10 across for 1 in uv
            let by = Vec2::new(0.0, off.length() / 20.0);
            Curve2::Line(Line2::new(a + by, b - a).unwrap())
        } else {
            Curve2::Line(line)
        };
        pcurves.push(SplinePcurve {
            edge: i,
            sense: Sense::Forward,
            pcurve,
            interval: unit,
        });
    }
    let body = SplineBody {
        points: corners.iter().map(|&uv| surface.point(uv)).collect(),
        edges,
        collapsed: Vec::new(),
        faces: vec![SplineFace {
            surface,
            front: Sense::Forward,
            loops: vec![(0..4).map(|i| (i, Sense::Forward)).collect()],
            pcurves,
        }],
        kind: BodyKind::Sheet,
    };
    let doc = Document::default();
    let body = scx_make::spline_body(&body, &PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    if loose == Loose::Between || off == Vec3::ZERO {
        return body;
    }
    let ends = body
        .edges()
        .find(|e| e.accuracy().is_some())
        .unwrap()
        .ends();
    let mut draft = body.edit();
    for v in ends {
        draft.vertex_mut(v).unwrap().accuracy = Some(gap(off));
    }
    draft.finish(&doc).unwrap().0
}

/// The length of `off`, recorded.
fn gap(off: Vec3) -> Arc<Recorded> {
    Arc::new(Recorded::measured(Length::from_mm(off.length())).unwrap())
}

/// `c` with its control points moved by `off`, those at its ends only where `whole`.
fn bow(c: &NurbsCurve<3>, off: Vec3, whole: bool) -> NurbsCurve<3> {
    let last = c.points().len() - 1;
    let points = c.points().iter().enumerate().map(|(i, p)| {
        let stays = !whole && (i == 0 || i == last);
        let d = if stays { Vec3::ZERO } else { off };
        [p[0] + d.x, p[1] + d.y, p[2] + d.z]
    });
    NurbsCurve::new(
        KnotVector::new(c.degree(), c.knots().to_vec()).unwrap(),
        points.collect(),
        None,
    )
    .unwrap()
}

fn thick(sheet: &Brep, how: Thicken) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).unwrap().body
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

/// `b` checked in full: a solid with no finding. The face pairs whose crossing the check
/// cannot settle (`Undecided::SsiRefused`, the walls against the nets) are the only items
/// left undecided; they are owed under Sample (PF4322). The diagonal's image once carried a
/// sliver piece a few ulps long where the line crosses a knot of each direction, its poles
/// noise (`CurveShape`, `SurfaceFlaw` on the wall; PF4845).
fn sound(name: &str, b: &Brep) -> scx_check::Findings {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{name}");
    assert!(r.list.is_empty(), "{name}: {:?}", r.list);
    assert!(
        r.undecided
            .iter()
            .all(|u| matches!(u, Undecided::SsiRefused { .. })),
        "{name}: {:?}",
        r.undecided
    );
    r
}

/// The knot values of `b`'s edge curves and face nets, each group a few ulps long or more:
/// none is a sliver (PF4845).
fn no_sliver_spans(name: &str, b: &Brep) {
    let sliver = |knots: &[f64]| {
        knots
            .windows(2)
            .any(|w| w[0] < w[1] && w[1] - w[0] <= 64.0 * f64::EPSILON * w[1].abs().max(1.0))
    };
    for e in b.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            ..
        } = e.shape()
        {
            assert!(
                !sliver(c.knots()),
                "{name}: edge {:?} {:?}",
                e.id(),
                c.knots()
            );
        }
    }
    for f in b.faces() {
        if let Surface::Nurbs(n) = f.surface() {
            for axis in [ParamAxis::U, ParamAxis::V] {
                assert!(
                    !sliver(n.knots(axis)),
                    "{name}: face {:?} {:?}",
                    f.id(),
                    n.knots(axis)
                );
            }
        }
    }
}

/// The volume swept by the normals of `s` from height 0 to `t` (negative against the natural
/// normal) over the region `0 <= u <= 1`, `0 <= v <= top(u)`: the integral of
/// `t - t^2 H + t^3 K / 3` over it, `H` the mean curvature on the natural normal and `K` the
/// Gauss curvature, by five Gauss points each way on `cells` columns, each mapped onto its
/// strip `v = s top(u)`.
fn steiner(s: &NurbsSurface<3>, t: f64, top: impl Fn(f64) -> f64, cells: u32) -> f64 {
    let g = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let s = Surface::Nurbs(Arc::new(s.clone()));
    let w = 1.0 / f64::from(cells);
    let mut total = 0.0;
    for i in 0..cells {
        for &(a, wa) in &g {
            let u = w * (f64::from(i) + f64::midpoint(a, 1.0));
            let h = top(u);
            for j in 0..cells {
                for &(b, wb) in &g {
                    let v = h * w * (f64::from(j) + f64::midpoint(b, 1.0));
                    let jet = s.jet::<2>(Point2::new(u, v), [Approach::Above; 2]);
                    let d = |i, j| jet.get(i, j).unwrap();
                    let (su, sv) = (d(1, 0), d(0, 1));
                    let m: Vec3 = su.cross(sv);
                    let n = m.normalized().unwrap().as_vec();
                    let (l, k, o) = (d(2, 0).dot(n), d(1, 1).dot(n), d(0, 2).dot(n));
                    let (e, f, gg) = (su.dot(su), su.dot(sv), sv.dot(sv));
                    let w2 = e * gg - f * f;
                    let mean = (e * o - 2.0 * f * k + gg * l) / (2.0 * w2);
                    let gauss = (l * o - k * k) / w2;
                    // the layer is on the side of t: t H with H on the natural normal
                    let layer = t.abs() - t * t.abs() * mean + t * t * t.abs() * gauss / 3.0;
                    total += wa * wb / 4.0 * w * w * h * m.length() * layer;
                }
            }
        }
    }
    total
}

fn close(what: &str, got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol, "{what}: {got} vs {want}");
}

/// The rim on the diagonal has a line for its pcurve: its image on each layer's net is the
/// net along that line, exactly, and the wall ruled between the two.
#[test]
fn a_hill_trimmed_on_a_diagonal_thickens_out_and_in() {
    let s = hill();
    let sheet = quad(&s, false);
    let diagonal = |u: f64| 0.75 - 0.5 * u;
    let truth = steiner(&s, 0.5, diagonal, 16);
    close(
        "the quadrature",
        steiner(&s, 0.5, diagonal, 8),
        truth,
        1e-9 * truth,
    );
    for (name, how, t) in [
        ("out", Thicken::Out(Length::from_mm(0.5)), 0.5),
        ("in", Thicken::In(Length::from_mm(0.5)), -0.5),
    ] {
        let made = thick(&sheet, how);
        // exact images: nothing left undecided either (the sliver also left a pair unsettled)
        assert!(sound(name, &made).undecided.is_empty(), "{name}");
        no_sliver_spans(name, &made);
        assert_eq!(made.faces().len(), 6, "{name}");
        let want = steiner(&s, t, diagonal, 16);
        // the net is within its aim (half the zone) of the offset over the area (about 60)
        close(name, vol(&made), want, 1e-6 * 60.0);
    }
}

/// The diagonal rim's pcurve stated as a cubic B-spline (the same line at the same speed):
/// the image on each net is then the certified cubic fit, its gap recorded on the use.
#[test]
fn a_hill_trimmed_on_a_spline_pcurve_thickens_out_and_in() {
    let s = hill();
    let sheet = quad(&s, true);
    let f = sheet.faces().next().unwrap();
    let splines = f
        .loops()
        .flat_map(|lp| lp.uses().collect::<Vec<_>>())
        .filter(|u| {
            matches!(
                u.geom(),
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(_),
                    ..
                }
            )
        })
        .count();
    assert_eq!(splines, 1);
    let diagonal = |u: f64| 0.75 - 0.5 * u;
    for (name, how, t) in [
        ("out", Thicken::Out(Length::from_mm(0.5)), 0.5),
        ("in", Thicken::In(Length::from_mm(0.5)), -0.5),
    ] {
        let made = thick(&sheet, how);
        sound(name, &made);
        no_sliver_spans(name, &made);
        assert_eq!(made.faces().len(), 6, "{name}");
        let fitted = made
            .faces()
            .flat_map(|f| {
                f.loops()
                    .flat_map(|lp| lp.uses().collect::<Vec<_>>())
                    .collect::<Vec<_>>()
            })
            // an exact image's use records what its proof leaves, about 1e-12 (row PF7143)
            .filter(|u| u.bound().is_some_and(|b| b.acc.length().mm() > 1e-9))
            .count();
        assert_eq!(fitted, 1, "{name}: the fitted image's use records its gap");
        let want = steiner(&s, t, diagonal, 16);
        close(name, vol(&made), want, 1e-6 * 60.0);
    }
}

/// The whole hill trimmed by the plane `x + 2 y = 12`, kept on the origin's side: the cut's
/// pcurve on the hill is the boolean's (a B-spline), so each net's image is a certified fit.
/// The kept region is `v <= 0.6 - u / 2` in uv.
#[test]
fn a_hill_cut_by_a_plane_thickens_out_and_in() {
    let s = hill();
    let doc = Document::default();
    let whole = scx_make::nurbs_sheet(s.clone(), None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let n = Vec3::new(1.0, 2.0, 0.0);
    let frame = Frame::new(Point3::new(12.0, 0.0, 0.0), n, Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let tool = scx_make::face(
        &Surface::Plane(Plane::new(frame)),
        &Bound::Box(Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let keep = [Surface::Nurbs(Arc::new(s.clone())).point(Point2::new(0.1, 0.1))];
    let sheet = scx_boolean::trim(&whole, &tool, &keep, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    assert_eq!(sheet.faces().len(), 1);
    let cut = |u: f64| 0.6 - 0.5 * u;
    for (name, how, t) in [
        ("out", Thicken::Out(Length::from_mm(0.5)), 0.5),
        ("in", Thicken::In(Length::from_mm(0.5)), -0.5),
    ] {
        let made = thick(&sheet, how);
        sound(name, &made);
        no_sliver_spans(name, &made);
        assert_eq!(made.faces().len(), 6, "{name}");
        let want = steiner(&s, t, cut, 16);
        close(name, vol(&made), want, 1e-6 * 60.0);
    }
}

/// A rim whose curve lies off the sheet by more than the resolution and records it, as an
/// imported face's or a patch's does: up off the hill, or along it. The offset's rim is made from
/// the pcurve, the sheet's own rim keeps its gap, and the volume is the hill's to within the gap
/// over the one wall that stands on it.
#[test]
fn a_rim_that_records_a_gap_thickens() {
    let s = hill();
    let diagonal = |u: f64| 0.75 - 0.5 * u;
    let m = Length::from_mm;
    for off in [
        Vec3::new(0.0, 0.0, 0.003),
        Vec3::new(0.002, 0.002, 0.0),
        Vec3::new(0.0, 0.0, 0.0099),
    ] {
        let sheet = quad_off(&s, false, off, Loose::Between);
        let gap = off.length();
        let loose = |b: &Brep| {
            b.edges()
                .filter(|e| e.accuracy().is_some_and(|r| r.acc.length().mm() >= gap))
                .count()
        };
        assert_eq!(loose(&sheet), 1);
        // the thinnest is twice the largest gap
        for t in [0.5, 0.1, 0.02] {
            // the wall on the diagonal, less than 12 long and as wide as the thickness
            let near = 12.0 * t * gap;
            let [up, down] = [t, -t].map(|t| steiner(&s, t, diagonal, 16));
            let both = Thicken::Both {
                out: m(t),
                inside: m(t),
            };
            for (name, how, right, kept) in [
                ("out", Thicken::Out(m(t)), up, 1),
                ("in", Thicken::In(m(t)), down, 1),
                // the sheet's own rim is in the middle of the wall: neither layer has it
                ("both", both, up + down, 0),
            ] {
                let name = format!("{name} {t}, off {off:?}");
                let made = thick(&sheet, how);
                sound(&name, &made);
                assert_eq!(made.faces().len(), 6, "{name}");
                assert_eq!(loose(&made), kept, "{name}: edges with the gap");
                close(&name, vol(&made), right, near);
            }
        }
    }
}

/// Past the gap at which the full check calls an edge too wide, 0.01, the rim is refused; so is one
/// whose curve ends off its vertices, where the walls beside it would part.
#[test]
fn a_rim_too_wide_or_off_its_vertices_is_refused() {
    let m = Length::from_mm;
    for (off, how_loose) in [
        (Vec3::new(0.0, 0.0, 0.0101), Loose::Between),
        (Vec3::new(0.0, 0.0, 0.003), Loose::Curve),
        (Vec3::new(0.002, 0.002, 0.0), Loose::Curve),
        (Vec3::new(0.0, 0.0, 0.000_02), Loose::Curve),
        (Vec3::new(0.0, 0.0, 0.003), Loose::Pcurve),
    ] {
        let sheet = quad_off(&hill(), false, off, how_loose);
        let loose = sheet.edges().find(|e| e.accuracy().is_some());
        let loose = loose.unwrap().id();
        let doc = Document::default();
        for how in [
            Thicken::Out(m(0.5)),
            Thicken::In(m(0.5)),
            Thicken::Both {
                out: m(0.5),
                inside: m(0.5),
            },
        ] {
            let made = thicken(&sheet, how, Join::Extend, &mut PlainCx::new().cx(&doc));
            let e = made.unwrap_err();
            let OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Edge { edge })) = e
            else {
                panic!("{off:?}: {e:?}");
            };
            assert_eq!(edge, loose, "{off:?}");
        }
    }
}

/// A wall on the sheet's own rim that is no thicker than the rim's gap is refused: that curve may lie
/// past the wall's other side. To both sides alike neither layer has the rim, and it builds.
#[test]
fn a_wall_no_thicker_than_its_rim_s_gap_is_refused() {
    let m = Length::from_mm;
    let s = hill();
    let sheet = quad_off(&s, false, Vec3::new(0.0, 0.0, 0.0099), Loose::Between);
    let doc = Document::default();
    for t in [0.0099, 0.005] {
        for how in [
            Thicken::Out(m(t)),
            Thicken::In(m(t)),
            Thicken::Both {
                out: m(t),
                inside: m(0.0),
            },
        ] {
            let made = thicken(&sheet, how, Join::Extend, &mut PlainCx::new().cx(&doc));
            let refused = matches!(
                made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                    SheetWhy::Edge { .. }
                )))
            );
            assert!(refused, "{how:?}");
        }
        let both = Thicken::Both {
            out: m(t),
            inside: m(t),
        };
        let diagonal = |u: f64| 0.75 - 0.5 * u;
        let right = steiner(&s, t, diagonal, 16) + steiner(&s, -t, diagonal, 16);
        let name = format!("both {t}");
        let made = thick(&sheet, both);
        sound(&name, &made);
        close(&name, vol(&made), right, 12.0 * t * 0.0099);
    }
}

/// The panel of #4777, ruled between two cubics, moved by `far` along each axis.
fn ruled(far: f64) -> NurbsSurface<3> {
    let low = [
        [12.496089815379731, 11.61081846417533, 0.0],
        [12.585292841455965, 10.374350896642262, -5.70256366639567],
        [12.674495867532197, 9.137883329109197, -11.40512733279134],
        [12.763698893608431, 7.90141576157613, -17.10769099918701],
    ];
    let high = [
        [-19.23736495765292, 4.701999806772769, 0.0],
        [-18.095447193348384, 5.578050696746255, -6.119265971692109],
        [-16.953529429043847, 6.454101586719741, -12.238531943384219],
        [-15.81161166473931, 7.330152476693226, -18.35779791507633],
    ];
    let points = low.into_iter().zip(high).flat_map(|(a, b)| [a, b]);
    let points = points.map(|p| p.map(|x| x + far)).collect();
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap()
}

/// `s` over `from <= v <= 1`, its edges and corners at `from` and the pcurves there at `read`.
fn panel(s: &NurbsSurface<3>, from: f64, read: f64) -> Brep {
    let surface = Surface::Nurbs(Arc::new(s.clone()));
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let corners =
        |v: f64| [(0.0, v), (1.0, v), (1.0, 1.0), (0.0, 1.0)].map(|(u, v)| Point2::new(u, v));
    let (at, seen) = (corners(from), corners(read));
    let (mut edges, mut pcurves) = (Vec::new(), Vec::new());
    for i in 0..4 {
        let j = (i + 1) % 4;
        let curve = scx_nurbs_surface::parameter_line::extract(
            s,
            [at[i].x, at[i].y],
            [at[j].x, at[j].y],
            &mut Budget::unlimited(),
        )
        .unwrap();
        edges.push(SplineEdge {
            curve: Curve::Nurbs(Arc::new(curve)),
            interval: unit,
            ends: [i, j],
            accuracy: None,
        });
        pcurves.push(SplinePcurve {
            edge: i,
            sense: Sense::Forward,
            pcurve: Curve2::Line(Line2::new(seen[i], seen[j] - seen[i]).unwrap()),
            interval: unit,
        });
    }
    let body = SplineBody {
        points: at.iter().map(|&uv| surface.point(uv)).collect(),
        edges,
        collapsed: Vec::new(),
        faces: vec![SplineFace {
            surface,
            front: Sense::Forward,
            loops: vec![(0..4).map(|i| (i, Sense::Forward)).collect()],
            pcurves,
        }],
        kind: BodyKind::Sheet,
    };
    scx_make::spline_body(&body, &PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// #4777: a panel whose corner is a few roundings off the place its pcurves give it. The corner's normal is read at the
/// corner's foot on the panel, the walk there from so near a start ended at none, and the panel was refused as
/// `Sheet(Corner)`. Where it is, and as far from the origin as a part may be.
#[test]
fn a_corner_a_few_roundings_off_its_pcurves_thickens() {
    let from = 0.0006805888884683579;
    for (far, read) in [
        (0.0, 0.0006805888884686101),
        (1e3, from + 1e-14),
        (1e4, from + 1e-13),
    ] {
        let s = ruled(far);
        let sheet = panel(&s, from, read);
        for (side, how, t) in [
            ("out", Thicken::Out(Length::from_mm(0.5)), 0.5),
            ("in", Thicken::In(Length::from_mm(0.5)), -0.5),
        ] {
            let name = format!("{far} {side}");
            let made = thick(&sheet, how);
            sound(&name, &made);
            assert_eq!(made.faces().len(), 6, "{name}");
            let want = steiner(&s, t, |_| 1.0, 8) - steiner(&s, t, |_| from, 8);
            // the net is within its aim (half the zone) of the offset over the area (about 600)
            close(&name, vol(&made), want, 1e-6 * 600.0);
        }
    }
}
