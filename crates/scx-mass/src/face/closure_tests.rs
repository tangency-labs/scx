// Written for solidcorex. Apache-2.0.
//! A far face's closure (PF7347): the corner fans and the strips beside them are read about the
//! face's reference and state what they round, whichever rail is moved there.

use super::*;
use scx_brep::Document;
use scx_curve::{Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::UnitVec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_surface::Plane;
use scx_testkit::bodies::{Kind, loose};

/// `2^30`, where the world's coordinates are `2^-22` apart, and `2^-24`.
const FAR: f64 = 1_073_741_824.0;
const D: f64 = 1.0 / 16_777_216.0;

/// The fan of a corner on the plane `z = 1` at `x = 2^30`, about a reference at that `x`: the
/// pcurve ends `d = 2^-24` off its edge's end `(0, 0, 1)`, which lies `w` short of the vertex
/// `(0, w, 1)`, and the use the other side of the vertex is exact. `first`: the strip's use
/// comes before the corner, otherwise after it; `reversed`: its pcurve is run backwards.
fn corner_flux(first: bool, reversed: bool, near: &Near) -> (f64, f64) {
    let (far, d, w) = (FAR, D, 1e-5);
    let frame = Frame::from_axes(
        Point3::new(far, 0.0, 1.0),
        UnitVec3::X.as_vec(),
        UnitVec3::Z.as_vec(),
    );
    let surface = Surface::Plane(Plane::new(frame.unwrap()));
    // The use runs along y between -1 and 0, towards the corner or away from it: its curves
    // the same way, or the other way and read backwards.
    let up = first != reversed;
    let (from, along) = if up { (-1.0, 1.0) } else { (0.0, -1.0) };
    let pcurve = Curve2::Line(Line2::new(Point2::new(d, from), Vec2::new(0.0, along)).unwrap());
    let line = Line::new(Point3::new(far, from, 1.0), Vec3::new(0.0, along, 0.0));
    let edge = Curve::Line(line.unwrap());
    let vertex = Point3::new(far, w, 1.0);
    let away = Point3::new(far, -1.0, 1.0);
    let (start, end) = if first {
        (away, vertex)
    } else {
        (vertex, away)
    };
    let loose = Piece {
        path: Path::Curve {
            curve: &pcurve,
            sign: if reversed { -1.0 } else { 1.0 },
        },
        lo: 0.0,
        hi: 1.0,
        strip: Some(Strip {
            edge: &edge,
            tol: d,
            proved: true,
            start,
            end,
            terms: closure::EdgeTerms::of(&edge),
        }),
    };
    let exact = |a: Point2, d: Vec2| Piece {
        path: Path::Segment { a, d },
        lo: 0.0,
        hi: 1.0,
        strip: None,
    };
    let corner = if first {
        Corner {
            from: loose,
            to: exact(Point2::new(0.0, w), Vec2::new(-1.0, 0.0)),
        }
    } else {
        Corner {
            from: exact(Point2::new(0.0, w + 1.0), Vec2::new(0.0, -1.0)),
            to: loose,
        }
    };
    let shift = Vec3::new(far, 0.0, 0.0);
    let (mut value, mut error) = ([0.0; MAX_COMPONENTS], [0.0; MAX_COMPONENTS]);
    close_corner(
        Set::Volume,
        &corner,
        (&surface, &near.rail(&surface, shift)),
        (shift, near.edges),
        1.0,
        &mut value,
        &mut error,
    )
    .unwrap();
    // The flux of `(0, 0, z)` at `z = 1` is the polygon's area by the right-hand rule: from the
    // pcurve's end `(d, 0)` by `(0, 0)` to `(0, w)` it turns clockwise.
    let sign = if first { -1.0 } else { 1.0 };
    (value[1] - sign * 0.5 * d * w, error[1])
}

/// The world's reading of the triangle `d` by `w` is no triangle at all, its points rounding by
/// more than `d`: moved to the reference it is read, and unmoved its loss is stated.
#[test]
fn a_far_corners_fan_holds_its_stated_error() {
    let area = 0.5 * D * 1e-5;
    let frame = Frame::from_axes(
        Point3::new(FAR, 0.0, 1.0),
        UnitVec3::X.as_vec(),
        UnitVec3::Z.as_vec(),
    );
    let surface = Surface::Plane(Plane::new(frame.unwrap()));
    let moved = || closure::surface_about(&surface, Vec3::new(FAR, 0.0, 0.0));
    for first in [true, false] {
        for reversed in [false, true] {
            for (on_face, edges) in [(true, true), (true, false), (false, true), (false, false)] {
                let near = Near {
                    net: None,
                    surface: on_face.then(moved).flatten(),
                    edges,
                    trims: Vec::new(),
                };
                let (off, stated) = corner_flux(first, reversed, &near);
                let case = format!("{first} {reversed}, moved {on_face} {edges}");
                assert!(
                    off.abs() <= stated,
                    "{case}: off {off:e}, stated {stated:e}"
                );
                if on_face && edges {
                    assert!(off.abs() <= 1e-6 * area, "{case}: off {off:e}");
                    // the closure's own model of the corner, a ball of `w`, is most of it
                    assert!(stated <= 0.02 * area, "{case}: stated {stated:e}");
                }
            }
        }
    }
}

/// One stored face reads the same, each time within what it states, whether its closure is
/// moved to its reference, left in the world, or only one of its rails is moved: so nothing
/// steps where [`LOCAL_REACH`] switches. So does its integral on a net, each surface also read
/// as the net of the same `uv` (rational for a curved kind, its numerators rounded far out).
#[test]
fn a_faces_closure_reads_the_same_on_both_sides_of_the_switch() {
    let doc = Document::default();
    let mut moved = [0; 2];
    for (kind, nets) in Kind::ALL.iter().flat_map(|&k| [(k, false), (k, true)]) {
        for at in [1e3, 3e4, 1e7] {
            let mut d = loose(kind, 0, 2, 1e-3).unwrap();
            let map = Affine::translation(Vec3::new(at, -0.7 * at, 0.3 * at));
            d.transform(&map, &doc).unwrap();
            // a kind whose gaps the default resolution does not cover is not a case here
            let Ok((mut body, _)) = d.finish(&doc) else {
                continue;
            };
            if nets {
                let of = |f: Face<'_>| {
                    let net = f.surface().to_nurbs(&f.uv_box()?).ok()?;
                    Some((f.id(), Surface::from(net)))
                };
                let nets: Vec<_> = body.faces().filter_map(of).collect();
                let mut d = body.into_draft();
                for (id, net) in nets {
                    d.face_mut(id).unwrap().surface = net;
                }
                let Ok((made, _)) = d.finish(&doc) else {
                    continue;
                };
                body = made;
            }
            for face in body.faces() {
                let b = face.bounding_box().unwrap();
                let shift = reference(b.mid(), b.max_length()) - Point3::new(0.0, 0.0, 0.0);
                let about = closure::surface_about(face.surface(), shift);
                let net = || Local::of(face.surface(), reference(b.mid(), b.max_length()));
                moved[0] += usize::from(about.is_some());
                // moved at all: about a reference on so coarse a grid these moves round nothing
                moved[1] += usize::from(net().is_some());
                let read = |on_face: bool, edges: bool| {
                    let near = Near {
                        net: on_face.then(net).flatten(),
                        surface: about.clone().filter(|_| on_face),
                        edges,
                        trims: Vec::new(),
                    };
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let meter = &mut Meter::new(&mut budget, &stop);
                    attempt(
                        face,
                        Set::Full,
                        1e-7,
                        0.0,
                        &near,
                        None,
                        InnerError::Carried,
                        meter,
                    )
                };
                let Ok(world) = read(false, false) else {
                    continue;
                };
                for (on_face, edges) in [(true, true), (true, false), (false, true)] {
                    let here = read(on_face, edges).unwrap();
                    // The area is no part of the closure. A net read in the world states less than
                    // its area is off by (block faces at 5e2, 1.7e-14 against 9e-15): its
                    // partials' polygon rounding is read in a stuck face's last attempt only.
                    let first = if nets { Set::Full.volume_start() } else { 0 };
                    for i in first..Set::Full.len() {
                        let apart = (here.value[i] - world.value[i]).abs();
                        let stated = here.error[i] + world.error[i];
                        assert!(
                            apart <= stated,
                            "{} at {at:e}, nets {nets}, moved {on_face} {edges}, component {i}: {apart:e} \
                             apart, stated {stated:e}",
                            kind.name()
                        );
                    }
                }
            }
        }
    }
    assert!(moved[0] > 100 && moved[1] > 10, "{moved:?}");
}

/// The stated error of a fan holds for any points within their own errors of the ones read,
/// also where those errors are wider than the fan.
#[test]
fn a_fans_rounding_covers_every_place_of_its_points() {
    // a fixed sequence in [-1, 1]
    let mut state = 7_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    };
    let mut any = |scale: f64| Vec3::new(next() * scale, next() * scale, next() * scale);
    let mut tight = 0.0_f64;
    for set in [Set::Volume, Set::Full] {
        for (size, off) in [(1e-2, 1e-6), (1e-5, 1e-5), (1e-9, 1e-4), (0.0, 1e-3)] {
            for _ in 0..200 {
                let lever = any(2.0);
                let read: [Vec3; 5] = core::array::from_fn(|_| lever + any(size));
                let offs: [Vec3; 5] = core::array::from_fn(|_| abs3(any(off)));
                let exact: [Vec3; 5] = core::array::from_fn(|i| {
                    let (s, o) = (any(1.0), offs[i]);
                    read[i] + Vec3::new(s.x * o.x, s.y * o.y, s.z * o.z)
                });
                let mut at = [[0.0; MAX_COMPONENTS]; 3];
                closure::fan(set, None, &read, &mut at[0]);
                closure::fan(set, None, &exact, &mut at[1]);
                closure::fan_rounding(set, &read, &offs, &mut at[2]);
                for i in set.volume_start()..set.len() {
                    let apart = (at[0][i] - at[1][i]).abs();
                    assert!(
                        apart <= at[2][i],
                        "{size:e} {off:e} {i}: {apart:e} {:e}",
                        at[2][i]
                    );
                    tight = tight.max(apart / at[2][i]);
                }
            }
        }
    }
    // not so wide that it says nothing
    assert!(tight > 0.05, "{tight}");
    let mut none = [0.0; MAX_COMPONENTS];
    closure::fan_rounding(Set::Full, &[Vec3::ZERO; 5], &[Vec3::ZERO; 5], &mut none);
    assert_eq!(none, [0.0; MAX_COMPONENTS]);
}

/// A corner on a surface whose `v` is the world's `y`, as `corner_flux`'s: the loose use runs
/// along `y` between -1 and 0, the vertex and the exact use beyond it `1e-5` past its end.
struct Weighted {
    surface: Surface,
    /// The `u` of the loose use's pcurve, and of the exact use.
    u: f64,
    /// The loose use's edge, run towards `y = 0` and away from it.
    edges: [Curve; 2],
    vertex: Point3,
    /// The exact local `x` of the pcurve's end, the edge's, the vertex and the exact use's end.
    x: [f64; 4],
}

impl Weighted {
    /// How far the fan read as `near` says is from the exact one, and the error it states.
    fn flux(&self, first: bool, reversed: bool, near: &Near) -> (f64, f64) {
        let w = self.vertex.y;
        let up = first != reversed;
        let (from, along) = if up { (-1.0, 1.0) } else { (0.0, -1.0) };
        let line = Line2::new(Point2::new(self.u, from), Vec2::new(0.0, along));
        let pcurve = Curve2::Line(line.unwrap());
        let edge = &self.edges[usize::from(!up)];
        let away = Point3::new(FAR, -1.0, 1.0);
        let (start, end) = if first {
            (away, self.vertex)
        } else {
            (self.vertex, away)
        };
        let loose = Piece {
            path: Path::Curve {
                curve: &pcurve,
                sign: if reversed { -1.0 } else { 1.0 },
            },
            lo: 0.0,
            hi: 1.0,
            strip: Some(Strip {
                edge,
                tol: 1e-5,
                proved: true,
                start,
                end,
                terms: closure::EdgeTerms::of(edge),
            }),
        };
        // the exact use runs along `u`, into the vertex or out of it
        let d = Vec2::new(-1.0, 0.0);
        let exact = Piece {
            path: Path::Segment {
                a: Point2::new(if first { self.u } else { self.u + 1.0 }, w),
                d,
            },
            lo: 0.0,
            hi: 1.0,
            strip: None,
        };
        let (from, to) = if first {
            (loose, exact)
        } else {
            (exact, loose)
        };
        let shift = Vec3::new(FAR, 0.0, 0.0);
        let (mut value, mut error) = ([0.0; MAX_COMPONENTS], [0.0; MAX_COMPONENTS]);
        close_corner(
            Set::Volume,
            &Corner { from, to },
            (&self.surface, &near.rail(&self.surface, shift)),
            (shift, near.edges),
            1.0,
            &mut value,
            &mut error,
        )
        .unwrap();
        (value[1] - self.area(first), error[1])
    }

    /// The exact fan's flux of `(0, 0, z)` at `z = 1`: its signed area.
    fn area(&self, first: bool) -> f64 {
        let ([p, e, v, q], w) = (self.x, self.vertex.y);
        let at = [(p, 0.0), (e, 0.0), (v, w), (q, w)];
        let next = at.iter().cycle().skip(1);
        let twice: f64 = at
            .iter()
            .zip(next)
            .map(|(a, b)| a.0 * b.1 - b.0 * a.1)
            .sum();
        if first { 0.5 * twice } else { -0.5 * twice }
    }
}

/// A corner whose rail is rational is read by the numerators the rail is stored by. With
/// `F = 2^30` and `u = 2^-22`, a weight 3 at `x = F + u` stores `3 F + 4 u`: the rail stands at
/// `F + 4 u / 3`, `u / 3` past its own control point, and moved by that point it would stand on
/// the other rail with nothing said of the `4e-13` lost. Of the edge, then of the surface.
#[test]
fn a_far_corner_on_a_rational_rail_is_read_by_its_stored_numerators() {
    let u = 1.0 / 4_194_304.0;
    let x = FAR + u;
    let (stood, w) = (4.0 * u / 3.0, 1e-5);
    let vertex = Point3::new(x, w, 1.0);
    let knots = |lo: f64, hi: f64| KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
    let frame = Frame::from_axes(
        Point3::new(x, 0.0, 1.0),
        UnitVec3::X.as_vec(),
        UnitVec3::Z.as_vec(),
    );
    let (near_end, far_end) = ([x, 0.0, 1.0], [x, -1.0, 1.0]);
    let curve = |points: [[f64; 3]; 2], weights: [f64; 2]| {
        let c = NurbsCurve::new(knots(0.0, 1.0), points.to_vec(), Some(weights.to_vec()));
        Curve::from(c.unwrap())
    };
    let edge = Weighted {
        surface: Surface::Plane(Plane::new(frame.unwrap())),
        u: 0.0,
        edges: [
            curve([far_end, near_end], [1.0, 3.0]),
            curve([near_end, far_end], [3.0, 1.0]),
        ],
        vertex,
        x: [u, stood, u, u],
    };
    let row = |x: f64| [[x, -1.0, 1.0], [x, 1.0, 1.0]];
    let net = Net::new(2, 2, [row(FAR - 1.0), row(x)].concat()).unwrap();
    let weights = Net::new(2, 2, vec![1.0, 1.0, 3.0, 3.0]).unwrap();
    let surface = NurbsSurface::new(knots(0.0, 1.0), knots(-1.0, 1.0), net, Some(weights));
    let line = |from: f64, along: f64| {
        let l = Line::new(Point3::new(x, from, 1.0), Vec3::new(0.0, along, 0.0));
        Curve::Line(l.unwrap())
    };
    let face = Weighted {
        surface: Surface::Nurbs(Arc::new(surface.unwrap())),
        u: 1.0,
        edges: [line(-1.0, 1.0), line(0.0, -1.0)],
        vertex,
        x: [stood, u, u, stood],
    };
    for (name, case) in [("edge", &edge), ("surface", &face)] {
        for first in [true, false] {
            for reversed in [false, true] {
                for (on_face, edges) in [(true, true), (true, false), (false, true), (false, false)]
                {
                    let mut near = Near {
                        net: None,
                        surface: None,
                        edges,
                        trims: Vec::new(),
                    };
                    if on_face {
                        near.net = Local::of(&case.surface, Point3::new(FAR, 0.0, 0.0));
                        near.surface =
                            closure::surface_about(&case.surface, Vec3::new(FAR, 0.0, 0.0));
                        assert!(near.net.is_some() || near.surface.is_some(), "{name}");
                    }
                    let area = case.area(first).abs();
                    let (off, stated) = case.flux(first, reversed, &near);
                    let of = format!("{name} {first} {reversed}, moved {on_face} {edges}");
                    assert!(off.abs() <= stated, "{of}: off {off:e}, stated {stated:e}");
                    if on_face && edges {
                        assert!(off.abs() <= 1e-6 * area, "{of}: off {off:e}");
                        assert!(stated <= 0.02 * area, "{of}: stated {stated:e}");
                    }
                }
            }
        }
    }
}

/// A place whose error reaches over a knot is as far off as the span beyond says: here the
/// partial along `u` is 0 below the knot at `1/2` and `2e6` above it.
#[test]
fn a_place_beside_a_knot_states_the_span_beyond_it() {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points: Vec<[f64; 3]> = [0.0, 0.0, 1e6]
        .iter()
        .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
        .collect();
    let net = Net::new(3, 2, points).unwrap();
    for weights in [
        None,
        Some(Net::new(3, 2, vec![1.0, 1.0, 2.0, 2.0, 3.0, 3.0]).unwrap()),
    ] {
        let surface = NurbsSurface::new(ku.clone(), kv.clone(), net.clone(), weights).unwrap();
        let surface = Surface::Nurbs(Arc::new(surface));
        let rail = FaceRail::of(&surface, Vec3::ZERO, None);
        let duv = 1e-12;
        for u in [0.5 - 0.5 * duv, 0.5_f64.next_down(), 0.5, 0.5 + 0.5 * duv] {
            let (at, off) = rail.point(Point2::new(u, 0.5), duv).unwrap();
            let mut most = 0.0_f64;
            for to in [u - duv, u, u + duv] {
                let (there, _) = rail.point(Point2::new(to, 0.5), 0.0).unwrap();
                let apart = (there.x - at.x).abs();
                assert!(apart <= off.x, "{u}: {apart:e} against {:e}", off.x);
                most = most.max(apart);
            }
            assert!(
                most > 5e-7 && off.x <= 4.0 * most,
                "{u}: {most:e} {:e}",
                off.x
            );
        }
    }
}

/// What a net's move rounds is in the face's own integral: with every control point off by up to
/// `off`, the point and both first derivatives stay within what the moved net's terms add.
#[test]
fn a_moved_nets_terms_cover_every_place_of_its_points() {
    let mut state = 11_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    };
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 2.0, 2.0]).unwrap();
    let off = 1e-3;
    let mut tight = [0.0_f64; 3];
    for turn in 0..200 {
        let weights = (turn % 2 == 0).then(|| {
            let w = (0..12).map(|_| 1.5 + next()).collect();
            Net::new(4, 3, w).unwrap()
        });
        let points: Vec<[f64; 3]> = (0..12).map(|_| [next(), next(), next()]).collect();
        let moved: Vec<[f64; 3]> = points
            .iter()
            .map(|p| p.map(|x| x + off * next().signum()))
            .collect();
        let of = |p: Vec<[f64; 3]>| {
            let net = Net::new(4, 3, p).unwrap();
            NurbsSurface::new(ku.clone(), kv.clone(), net, weights.clone()).unwrap()
        };
        let (read, exact) = (of(points), of(moved));
        let (u, v) = ((0.0, 1.0), (0.0, 2.0));
        let plain = Terms::hull(&read).with_polygon(&read, u, v);
        let terms = plain.with_move(&read, u, v, off);
        let (read, exact) = (Surface::from(read), Surface::from(exact));
        for i in 0..=8 {
            for j in 0..=8 {
                let q = Point2::new(f64::from(i) / 8.0, f64::from(j) / 4.0);
                let jets = [&read, &exact].map(|s| s.jet::<1>(q, [Approach::Above; 2]));
                let part = |k: usize, l: usize| jets.each_ref().map(|s| s.get(k, l).unwrap());
                let (su, sv) = (part(1, 0), part(0, 1));
                let at = [0, 1].map(|k| jets[k].point());
                let (point, d) = terms.rounding(at[0], su[0], sv[0]);
                let (du, dv) = d.unwrap();
                for (k, ([a, b], stated)) in [(at, point), (su, du), (sv, dv)].iter().enumerate() {
                    let apart = max_abs(*a - *b);
                    let least = stated.x.min(stated.y).min(stated.z);
                    assert!(
                        apart <= least,
                        "{turn} {q:?} {k}: {apart:e} against {least:e}"
                    );
                    tight[k] = tight[k].max(apart / least);
                }
            }
        }
    }
    // not so wide that it says nothing
    assert!(tight.iter().all(|t| *t > 0.05), "{tight:?}");
}

/// A net moved with a rounding is read wherever the trim goes, not only where its samples fall.
///
/// Along `u` the net's first span is `2^-20` wide and `x` stands still over it but for the rounding
/// of the move, `4.6e-16`: a partial `4.8e-10` off. The face is a strip past that span, and
/// its side runs to the span's start and back between two of the trim's samples. The exact flux of
/// `(0, 0, 1)` is the closed form of the stored numerators, `F + 4` less.
#[test]
fn a_trim_between_its_samples_states_the_span_it_reads() {
    let k = 1.0 / 1_048_576.0;
    // the uv are small, so the pcurve's own rounding is
    let top = 1.0 / 16_384.0;
    let (w, dw) = (1.9375, f64::EPSILON);
    let rows = [
        (FAR + 8.25, 1.0 / 262_144.0, w + dw),
        (FAR + 8.25, 0.0, w),
        (FAR + 7.5, 0.0, w),
    ];
    let points = rows.map(|(x, z, _)| [[x, 0.0, z], [x, 0.125, z]]).concat();
    let weights = rows.map(|(.., w)| [w; 2]).concat();
    let surface = Surface::from(
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, k, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, top, top]).unwrap(),
            Net::new(3, 2, points).unwrap(),
            Some(Net::new(3, 2, weights).unwrap()),
        )
        .unwrap(),
    );
    let (left, right) = (k + 1.0 / 65_536.0, k + 1.0 / 16_384.0);
    let trim = [
        (0.0, right, 0.0),
        (0.1, right, 1.0),
        (0.25, left, 1.0),
        (0.44, left, 0.98),
        (0.45, k, 0.96),
        (0.46, 0.0, 0.94),
        (0.48, 0.0, 0.06),
        (0.49, k, 0.04),
        (0.499, left, 0.02),
        (0.75, left, 0.0),
        (1.0, right, 0.0),
    ]
    .map(|(t, u, v)| (t, u, v * top));
    let body = one_face(&surface, &trim);
    let face = body.faces().next().unwrap();
    let near = Near {
        net: Local::of(&surface, Point3::new(FAR, 0.0, 0.0)),
        ..Near::WORLD
    };
    let net = near.net.as_ref().unwrap();
    assert_eq!((net.c.x, net.off > 0.0), (FAR + 4.0, true));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let meter = &mut Meter::new(&mut budget, &stop);
    let of = attempt(
        face,
        Set::Volume,
        1e-10,
        0.0,
        &near,
        None,
        InnerError::Carried,
        meter,
    )
    .unwrap();
    // past the knot `x` falls by `0.75 / (1 - k)` per unit of `u`; before it, by what is lost
    let first = 0.75 / (1.0 - k) * ((right - left) + (left - k) * 0.5 * (0.96 + 0.92));
    let rise = (-4.0 * dw - 4.25 * dw) / (w + dw);
    let last = rise * 0.5 * (0.92 + 0.88);
    let off = of.value[0].abs() - 0.125 * (first + last);
    assert!(
        off.abs() <= of.error[0],
        "{off:e} off, {:e} stated",
        of.error[0]
    );
}

/// A sheet of one face on `surface`, its loop one closed edge: straight in `uv` between the places
/// `(t, u, v)` of `trim`.
fn one_face(surface: &Surface, trim: &[(f64, f64, f64)]) -> scx_brep::Brep {
    use scx_brep::{EdgeGeom, EdgeUse, FaceRecord, LoopRecord, ShellRecord, VertexRecord};
    let ts = trim.iter().map(|p| p.0);
    let knots: Vec<f64> = [0.0].into_iter().chain(ts).chain([1.0]).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    let uv: Vec<[f64; 2]> = trim.iter().map(|&(_, u, v)| [u, v]).collect();
    let at = |&[u, v]: &[f64; 2]| surface.point(Point2::new(u, v));
    let xyz = uv.iter().map(|q| at(q).to_array()).collect();
    let edge = NurbsCurve::new(knots.clone(), xyz, None).unwrap();
    let pcurve = NurbsCurve::new(knots, uv.clone(), None).unwrap();
    let interval = Extent1d::new(0.0, 1.0).unwrap();
    let mut d = scx_brep::Draft::new();
    let shell = d
        .add_shell(ShellRecord::new(scx_brep::RegionId::OUTSIDE))
        .unwrap();
    let v = d.add_vertex(VertexRecord::new(at(&uv[0]))).unwrap();
    let curve = EdgeShape::Curve {
        curve: edge.into(),
        interval,
    };
    let e = d.add_edge(EdgeGeom::new(curve, [v, v])).unwrap();
    let along = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(pcurve)),
        interval,
    };
    let lp = LoopRecord::new(vec![EdgeUse::new(e, Sense::Forward, along)]);
    d.add_face(FaceRecord::new(surface.clone(), [shell; 2], vec![lp]))
        .unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Wherever a net is read, its terms cover what its points' errors move there: past the extent
/// its terms were bounded over, on a knot from either side, a hair past its ends, and a period on.
#[test]
fn a_nets_terms_cover_each_place_it_is_read_at() {
    let mut state = 23_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    };
    let k = 1.0 - 1.0 / 1024.0;
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, k, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, k, 1.0, 1.0]).unwrap();
    let off = 1e-3;
    let mut tight = 0.0_f64;
    for turn in 0..200 {
        let closed = turn % 4 >= 2;
        // a closed net's last row and its weights are its first's
        let wrap = |i: usize| if closed && i >= 12 { i - 12 } else { i };
        let w: Vec<f64> = (0..15).map(|_| 1.5 + next()).collect();
        let weights =
            (turn % 2 == 0).then(|| Net::new(5, 3, (0..15).map(|i| w[wrap(i)]).collect()).unwrap());
        let points: Vec<[f64; 3]> = (0..15).map(|_| [next(), next(), next()]).collect();
        let by: Vec<[f64; 3]> = (0..15)
            .map(|_| [(); 3].map(|()| off * next().signum()))
            .collect();
        let of = |by: &dyn Fn(usize, usize) -> f64| {
            let p = (0..15).map(|i| core::array::from_fn(|a| points[wrap(i)][a] + by(wrap(i), a)));
            let net = Net::new(5, 3, p.collect()).unwrap();
            let s = NurbsSurface::new(ku.clone(), kv.clone(), net, weights.clone()).unwrap();
            if closed {
                s.with_period(ParamAxis::U).unwrap()
            } else {
                s
            }
        };
        let (read, exact) = (of(&|_, _| 0.0), of(&|i, a| by[i][a]));
        let terms = NetRead::of(&read, off, (0.1, 0.4), (0.2, 0.3));
        let (at, to) = (Surface::from(read.clone()), Surface::from(exact));
        let hair = 1e-9 / 1024.0;
        let us = [
            0.0,
            0.2,
            0.4,
            0.5,
            0.7,
            k,
            0.5 + 0.5 * k,
            1.0,
            -hair,
            1.0 + hair,
        ];
        let us = us
            .into_iter()
            .chain([1.2, 1.0 + 0.5 * k, 2.0 - 1e-4, -1e-4, -0.7]);
        for u in us.filter(|u| closed || (-hair..=1.0 + hair).contains(u)) {
            for side in [Approach::Above, Approach::Below] {
                for v in [0.0, 0.25, 0.6, k, 0.5 + 0.5 * k, 1.0, 1.0 + hair] {
                    let jets =
                        [&at, &to].map(|s| s.jet::<1>(Point2::new(u, v), [side, Approach::Above]));
                    let part = |k: usize, l: usize| jets.each_ref().map(|s| s.get(k, l).unwrap());
                    let (su, sv) = (part(1, 0), part(0, 1));
                    let p = [0, 1].map(|k| jets[k].point());
                    let there = terms.node(terms.line(u, side), v);
                    let (point, d) = there.rounding(p[0], su[0], sv[0]);
                    let (du, dv) = d.unwrap();
                    for (k, ([a, b], stated)) in [(p, point), (su, du), (sv, dv)].iter().enumerate()
                    {
                        let apart = max_abs(*a - *b);
                        let least = stated.x.min(stated.y).min(stated.z);
                        assert!(
                            apart <= least,
                            "{turn} ({u}, {v}) {side:?} {k}: {apart:e} against {least:e}"
                        );
                        tight = tight.max(apart / least);
                    }
                }
            }
        }
    }
    assert!(tight > 0.05, "{tight}");
}

/// A strip's stated rounding holds for any rails whose points and derivatives lie within their
/// own errors of the ones read, also where a derivative's error is above the derivative.
#[test]
fn a_strips_rounding_covers_every_place_of_its_rails() {
    let mut state = 31_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    };
    let mut any = |scale: f64| Vec3::new(next() * scale, next() * scale, next() * scale);
    let mut tight = 0.0_f64;
    for set in [Set::Volume, Set::Full] {
        for (width, off, slope) in [(1e-2, 1e-6, 1e-3), (1e-3, 0.0, 10.0), (1e-9, 1e-4, 1e-6)] {
            for _ in 0..200 {
                let lever = any(2.0);
                let read = [lever, any(1.0), lever + any(width), any(1.0)];
                let (d, e) = (abs3(any(off)), abs3(any(slope)));
                // both rails' errors together are the stated ones
                let mut to = read;
                for (x, by) in to.iter_mut().zip([d, e, d, e]) {
                    let s = any(0.5);
                    *x += Vec3::new(s.x * by.x, s.y * by.y, s.z * by.z);
                }
                let mut at = [[0.0; MAX_COMPONENTS]; 3];
                for (at, [a, da, c, dc]) in at.iter_mut().zip([read, to]) {
                    closure::ruled(set, None, (a, da), (c, dc), 1.0, at);
                }
                let [a, da, c, dc] = read;
                closure::ruled_rounding(set, None, (a, da), (c, dc), (d, e), &mut at[2]);
                for i in set.volume_start()..set.len() {
                    let apart = (at[0][i] - at[1][i]).abs();
                    assert!(
                        apart <= at[2][i],
                        "{width:e} {off:e} {slope:e} {i}: {apart:e} {:e}",
                        at[2][i]
                    );
                    tight = tight.max(apart / at[2][i]);
                }
            }
        }
    }
    assert!(tight > 0.05, "{tight}");
}

/// How far before its start the nets of [`beside_a_pole`] are read, `2^-55`, their weights along `u`
/// 1 and `r`, and their second row's `x`, `2^-53`.
const PAST: f64 = 0.25 * X1;
const X1: f64 = f64::EPSILON * 0.5;

/// A bilinear net on the unit square, `y = v`, its weights 1 and `r` and its `x` `-off` and
/// `2^-53 + off` along `u`. At `u = -2^-55` its denominator is `1 + 2^-55 - 2^-55 r`.
fn beside_a_pole(r: f64, off: f64) -> NurbsSurface<3> {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = [-off, X1 + off].map(|x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
    let points = Net::new(2, 2, rows.concat()).unwrap();
    let weights = Net::new(2, 2, vec![1.0, 1.0, r, r]).unwrap();
    NurbsSurface::new(knots(), knots(), points, Some(weights)).unwrap()
}

/// Past a net's end the share its first control point has above 1 is lost in a rounding of 1, and
/// weights far apart make it count: the denominator is read `2^-55` off. Where it is certainly
/// positive the terms cover that, and where it is not (`5 2^-55`, `4 2^-55` as read; or past the
/// pole) there is no bound.
#[test]
fn a_net_read_beside_its_pole_states_its_denominators_rounding() {
    let q = Point2::new(-PAST, 0.25);
    let pole = 1.0 / PAST;
    for low in [1.0 / 64.0, 1.0 / 1024.0, 1.0 / 16_384.0] {
        // the weights, the denominator and the numerators are exact
        let (r, w) = (pole * (1.0 - low), low + PAST);
        let net = beside_a_pole(r, 0.0);
        let x = -PAST * r * X1 / w;
        let du = r * X1 / w / w;
        let terms = NetRead::of(&net, 0.0, NOWHERE, NOWHERE).at(q, [Approach::Above; 2]);
        let j = Surface::from(net).jet::<1>(q, [Approach::Above; 2]);
        let (s, su, sv) = (j.point(), j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
        let (point, slopes) = terms.rounding(s, su, sv);
        let (eu, ev) = slopes.unwrap();
        let apart = (s.x - x).abs();
        // more than the point's own size says
        assert!(apart > gamma(10) * x.abs(), "{low}: {apart:e}");
        assert!(apart <= point.x && point.x.is_finite(), "{low}: {apart:e}");
        assert!((s.y - 0.25).abs() <= point.y, "{low}: {}", s.y);
        assert!((su.x - du).abs() <= eu.x && eu.x.is_finite(), "{low}");
        assert!((sv.y - 1.0).abs() <= ev.y && ev.y.is_finite(), "{low}");
    }
    for r in [pole - 4.0, 2.0 * pole] {
        let net = beside_a_pole(r, 0.0);
        let terms = NetRead::of(&net, 0.0, NOWHERE, NOWHERE).at(q, [Approach::Above; 2]);
        let one = Vec3::new(1.0, 1.0, 0.0);
        let (point, slopes) = terms.rounding(one, one, one);
        let (eu, ev) = slopes.unwrap();
        for e in [point, eu, ev] {
            let none = [e.x, e.y, e.z].iter().all(|e| *e == f64::INFINITY);
            assert!(none, "{r}: {e:?}");
        }
    }
}

/// A strip read from below a knot states the derivative's rounding over the span below it, along each
/// axis: here that span is `2^-20` long and the one above it 1, and the control points a coordinate
/// of 1 apart by `2^-20`, so the derivative of size 1 has lost their size's rounding `2^20` times.
#[test]
fn a_strip_beside_a_crease_states_its_own_sides_rounding() {
    let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.6, 0.0, 0.8));
    let line = Curve::from(line.unwrap());
    let strip = Strip {
        edge: &line,
        tol: 4.0,
        proved: true,
        start: Point3::new(0.0, 0.0, 0.0),
        end: Point3::new(0.6, 0.0, 0.8),
        terms: closure::EdgeTerms::of(&line),
    };
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let edge = EdgeRail::of(&strip, zero, false);
    let short = 1.0 - 1.0 / f64::from(1 << 20);
    let bent = KnotVector::new(1, vec![short, short, 1.0, 2.0, 2.0]).unwrap();
    let even = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let at = [short, 1.0, 2.0];
    for along_u in [true, false] {
        let net = if along_u {
            let points = at.map(|x| [[x, 1.0, 1.0], [x, 2.0, 1.0]]).concat();
            let net = Net::new(3, 2, points).unwrap();
            NurbsSurface::new(bent.clone(), even.clone(), net, None)
        } else {
            let points = [1.0, 2.0].map(|y| at.map(|x| [x, y, 1.0])).concat();
            let net = Net::new(2, 3, points).unwrap();
            NurbsSurface::new(even.clone(), bent.clone(), net, None)
        };
        let surface = Surface::from(net.unwrap());
        let rail = FaceRail::of(&surface, zero, None);
        let stated = |side: Approach| {
            let (mut value, mut rounding) = ([0.0; 2], [0.0; 2]);
            let above = Approach::Above;
            let at = if along_u {
                (
                    [StripPlace::at(1.0, side), StripPlace::at(0.5, above)],
                    Vec2::new(1.0, 0.0),
                )
            } else {
                (
                    [StripPlace::at(0.5, above), StripPlace::at(1.0, side)],
                    Vec2::new(0.0, 1.0),
                )
            };
            let r = Some(&mut rounding[..]);
            let mut apart = [0.0; 2];
            let into = (&mut value[..], &mut apart[..]);
            closure::strip_at(Set::Volume, (&rail, &edge), 1.0, at, 0.5, into, r).unwrap();
            assert_eq!(apart, [0.0; 2]);
            (value[0], rounding[0])
        };
        let (below, above) = (stated(Approach::Below), stated(Approach::Above));
        // the same plane, read the same
        assert!((below.0 - above.0).abs() < 1e-9 && above.0.abs() > 1e-3);
        // half the least an ulp of the points makes over the short span
        let least = f64::EPSILON * f64::from(1 << 18);
        assert!(below.1 > least, "{along_u}: {:e}", below.1);
        assert!(above.1 < 1e-3 * below.1, "{along_u}: {below:?} {above:?}");
    }
}

/// A straight strip a float past a crease that its face runs on past, the edge `1e-6` over it: read on the
/// crease from the window's side the whole gap is area and none of it stands off the face, and read
/// where it is the other way round. What the two differ by is stated, for every component, and the larger
/// gap is told.
#[test]
fn a_strip_beside_an_inner_crease_states_its_two_sides() {
    let (hair, gap) = (f64::EPSILON, 1e-6);
    let line = Line::new(Point3::new(1.0 + hair, 0.0, gap), Vec3::new(0.0, 1.0, 0.0));
    let line = Curve::from(line.unwrap());
    let strip = Strip {
        edge: &line,
        tol: 1e-5,
        proved: true,
        start: Point3::new(1.0 + hair, 1.0, gap),
        end: Point3::new(1.0 + hair, 2.0, gap),
        terms: closure::EdgeTerms::of(&line),
    };
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let edge = EdgeRail::of(&strip, zero, false);
    let bent = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let even = KnotVector::new(1, vec![1.0, 1.0, 2.0, 2.0]).unwrap();
    // a wall down to the crease, and level from it on
    let across = [[1.0, 1.0], [1.0, 0.0], [2.0, 0.0]];
    for along_u in [true, false] {
        let net = if along_u {
            let points = [1.0, 2.0].map(|y| across.map(|[x, z]| [x, y, z])).concat();
            let net = Net::new(2, 3, points).unwrap();
            NurbsSurface::new(even.clone(), bent.clone(), net, None)
        } else {
            let points = across.map(|[x, z]| [[x, 1.0, z], [x, 2.0, z]]).concat();
            let net = Net::new(3, 2, points).unwrap();
            NurbsSurface::new(bent.clone(), even.clone(), net, None)
        };
        let surface = Surface::from(net.unwrap());
        let rail = FaceRail::of(&surface, zero, None);
        let (run, face) = ((1.0, 2.0), (-1.0, hair));
        let (extent, q, d) = if along_u {
            ([run, face], Point2::new(1.5, hair), Vec2::new(1.0, 0.0))
        } else {
            ([face, run], Point2::new(hair, 1.5), Vec2::new(0.0, 1.0))
        };
        let none = [0.0; 2];
        let lines = Across::of(&surface, extent, none, |_| Ok::<(), ()>(())).unwrap();
        let inferred = Across::read(lines.cells(q, none), q);
        let own = inferred.map(|p| StripPlace::at(p.x, p.side));
        assert_ne!(inferred, own);
        let read = |places| {
            let (mut value, mut apart) = ([0.0; MAX_COMPONENTS], [0.0; MAX_COMPONENTS]);
            let n = Set::Full.len();
            let into = (&mut value[..n], &mut apart[..n]);
            let of = (&rail, &edge);
            let gaps = closure::strip_at(Set::Full, of, 1.0, (places, d), 1.5, into, None);
            (value, apart, gaps.unwrap())
        };
        let (both, own) = (read(inferred), read(own));
        assert!(own.0[0].abs() < 1e-3 * gap && own.1 == [0.0; MAX_COMPONENTS]);
        assert!((both.0[0].abs() - gap).abs() < 1e-3 * gap, "{along_u}");
        for ((a, b), stated) in both.0.iter().zip(&own.0).zip(&both.1) {
            assert!((a - b).abs() <= *stated, "{along_u}: {a} {b} {stated}");
        }
        assert!(both.1[0] < 1.001 * gap);
        let (wide, off) = both.2;
        assert!((wide - gap).abs() < 1e-3 * gap && (off - gap).abs() < 1e-3 * gap);
        assert_eq!(own.2, (wide, off), "{along_u}");
    }
}

/// A strip beside a net's rail read past the net's end states the rail's grown point rounding and
/// its move's, here with the pcurve at rest, so no derivative's error hides them; and none
/// where the rail's denominator may not be positive.
#[test]
fn a_strip_past_its_nets_end_states_the_grown_rail() {
    let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let line = Curve::from(line.unwrap());
    let strip = Strip {
        edge: &line,
        tol: 1.0,
        proved: true,
        start: Point3::new(0.0, 0.0, 0.0),
        end: Point3::new(0.0, 1.0, 0.0),
        terms: closure::EdgeTerms::of(&line),
    };
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let edge = EdgeRail::of(&strip, zero, false);
    let (q, t) = (Point2::new(-PAST, 0.25), 0.75);
    let stated = |r: f64, off: f64| {
        let own = Surface::from(beside_a_pole(r, 0.0));
        let read = Surface::from(beside_a_pole(r, off));
        let rail = FaceRail::of(&own, zero, Some((&read, zero, Vec3::new(off, off, off))));
        let (mut value, mut rounding) = ([0.0; 2], [0.0; 2]);
        let above = [q.x, q.y].map(|x| StripPlace::at(x, Approach::Above));
        let at = (above, Vec2::new(0.0, 0.0));
        let of = (&rail, &edge);
        let r = Some(&mut rounding[..]);
        let into = (&mut value[..], &mut [][..]);
        closure::strip_at(Set::Volume, of, 1.0, at, t, into, r).unwrap();
        (value[0], rounding[0])
    };
    let pole = 1.0 / PAST;
    for low in [1.0 / 1024.0, 1.0 / 16_384.0] {
        for off in [0.0, X1 / 128.0] {
            let r = pole * (1.0 - low);
            let x = -PAST * r * X1 / (low + PAST);
            // the triangle from the rail's point to the edge's unit speed
            let (value, rounding) = stated(r, off);
            let apart = (value + 0.5 * x).abs().min((value - 0.5 * x).abs());
            assert!(
                apart > 16.0 * f64::EPSILON * x.abs(),
                "{low} {off}: {apart:e}"
            );
            assert!(
                apart <= rounding && rounding.is_finite(),
                "{low} {off}: {apart:e} against {rounding:e}"
            );
        }
    }
    for r in [pole - 4.0, 2.0 * pole] {
        assert!(!stated(r, 0.0).1.is_finite(), "{r}");
    }
}
