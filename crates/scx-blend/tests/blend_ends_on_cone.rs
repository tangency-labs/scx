// Written for solidcorex. Apache-2.0.
//! PF12678 (issue 3389). A plate that runs into a round post wider than it, blended along a long
//! edge: the blend ends where it meets the post, on the plate's side. On a cone or a ball it ran
//! on through the post to its far side, as it did on a cylinder before PF7421; so it did on a barrel
//! and an oval post.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerKind, EndKind, GeomError, InsertError, Size,
    SurfaceExtension, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plate: x to `LONG`, y from 0 to `WIDE`, z from 0 to `TALL`.
const LONG: f64 = 9.;
const WIDE: f64 = 10.;
const TALL: f64 = 24.;
/// The post's axis, upright at y = `WIDE` / 2.
const AXIS: f64 = -2.;

/// A post as tall as the plate.
#[derive(Clone, Copy, Debug)]
enum Post {
    /// Its radii at the bottom and the top.
    Turned([f64; 2]),
    /// A ball about the middle of its height, cut off flat at the bottom and the top.
    Ball(f64),
    /// An arc turned about the axis, its radii at both ends and in the middle.
    Barrel([f64; 2]),
    /// An oval, its half widths along the plate and across it.
    Oval([f64; 2]),
    /// An oval whose lower half is drawn as two arcs, parted at this angle (0 along the plate, a
    /// quarter turn back across it).
    Parted([f64; 2], f64),
}

impl Post {
    /// How far it reaches along the plate from the axis, `z` up and `y` beside the axis.
    fn reach(self, y: f64, z: f64) -> f64 {
        let r = match self {
            Self::Oval([a, b]) | Self::Parted([a, b], _) => {
                return a * (1. - y * y / (b * b)).sqrt();
            }
            Self::Turned([lo, hi]) => lo + (hi - lo) * z / TALL,
            Self::Ball(r) => (r * r - (z - 0.5 * TALL) * (z - 0.5 * TALL)).sqrt(),
            Self::Barrel([end, middle]) => {
                let (big, up) = (Self::arc(end, middle), z - 0.5 * TALL);
                middle - big + (big * big - up * up).sqrt()
            }
        };
        (r * r - y * y).sqrt()
    }

    /// The radius of a barrel's arc.
    fn arc(end: f64, middle: f64) -> f64 {
        let (bulge, half) = (middle - end, 0.5 * TALL);
        0.5 * (half * half + bulge * bulge) / bulge
    }

    fn body(self, cx: &mut Cx<'_>) -> Brep {
        let up = |z| Frame::new(Point3::new(AXIS, 0.5 * WIDE, z), Vec3::Z, Vec3::Y).unwrap();
        match self {
            Self::Turned([lo, hi]) if lo == hi => {
                scx_make::cylinder(&up(0.), mm(lo), mm(TALL), cx)
                    .unwrap()
                    .body
            }
            Self::Turned(r) => {
                scx_make::cone(&up(0.), r.map(mm), mm(TALL), cx)
                    .unwrap()
                    .body
            }
            Self::Barrel([end, middle]) => {
                let at = Point2::new;
                let centre = at(middle - Self::arc(end, middle), 0.5 * TALL);
                let (foot, top) = (at(end, 0.), at(end, TALL));
                let sides = vec![
                    Segment::line(at(0., 0.), foot),
                    Segment::arc(centre, foot, top, Sense::Forward),
                    Segment::line(top, at(0., TALL)),
                    Segment::line(at(0., TALL), at(0., 0.)),
                ];
                let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
                let on = Point3::new(AXIS, 0.5 * WIDE, 0.);
                let on = Frame::new(on, Vec3::new(0., -1., 0.), Vec3::X).unwrap();
                let turned = scx_make::revolve(&region, &on, scx_make::Turn::Full, cx);
                turned.unwrap().body
            }
            Self::Oval(_) | Self::Parted(..) => {
                let ([a, b], part) = match self {
                    Self::Parted(half, part) => (half, Some(part)),
                    Self::Oval(half) => (half, None),
                    _ => unreachable!(),
                };
                let centre = Point2::new(AXIS, 0.5 * WIDE);
                let at = |t: f64| {
                    let (sin, cos) = fmath::sin_cos(t);
                    Point2::new(centre.x + a * cos, centre.y + b * sin)
                };
                let mut stops = vec![at(0.), Point2::new(centre.x - a, centre.y)];
                stops.extend(part.map(at));
                stops.push(stops[0]);
                let sides = stops
                    .windows(2)
                    .map(|ends| {
                        let ends = [ends[0], ends[1]];
                        Segment::ellipse(centre, Vec2::new(a, 0.), b / a, ends, Sense::Forward)
                    })
                    .collect();
                let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
                let span = scx_make::Span {
                    start: mm(0.),
                    end: mm(TALL),
                };
                scx_make::extrude(&region, &Frame::WORLD, span, cx)
                    .unwrap()
                    .body
            }
            Self::Ball(r) => {
                let ball = scx_make::sphere(&up(0.5 * TALL), mm(r), cx).unwrap().body;
                let at = Point3::new(AXIS - 30., -30., 0.);
                let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                let slab = scx_make::block(&at, [mm(60.), mm(70.), mm(TALL)], cx).unwrap();
                boolean(&ball, &slab.body, BooleanOp::Intersect, cx)
                    .unwrap()
                    .body
            }
        }
    }
}

/// The plate and the post in one, or the post cut out of the plate.
fn plate(post: Post, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(AXIS, 0., 0.), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(LONG - AXIS), mm(WIDE), mm(TALL)];
    let block = scx_make::block(&at, size, cx).unwrap().body;
    let post = post.body(cx);
    boolean(&block, &post, op, cx).unwrap().body
}

/// The plate's long edge at `y` and `z`.
fn long_edge(b: &Brep, y: f64, z: f64) -> EdgeId {
    let on = |p: Point3| (p.y - y).abs() < 1e-7 && (p.z - z).abs() < 1e-7;
    let along = |shape: &EdgeShape| match shape {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid(), interval.max()]
            .iter()
            .all(|&t| on(curve.point(t))),
        EdgeShape::Collapsed => false,
    };
    b.edges().find(|e| along(e.shape())).unwrap().id()
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        c.is_clean() && c.class == scx_check::Class::Solid,
        "{:?}",
        c.list
    );
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `d` along the plate's flat side and `up` along its wall, or a round of radius `d`.
fn put(
    b: &Brep,
    edge: EdgeId,
    [d, up]: [f64; 2],
    round: bool,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let flat = b.edge(edge).unwrap().fins().map(|f| f.face).find(|&f| {
        matches!(b.face(f).unwrap().surface(), scx_surface::Surface::Plane(p)
            if Vec3::from(p.frame().z()).z.abs() > 0.9)
    });
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else if d == up {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    } else {
        let size = Chamfer::Distances {
            first: mm(d),
            second: mm(up),
            along: flat.unwrap(),
        };
        (Size::Chamfer(size), Section::Chord)
    };
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    // a round's end on the post's own surface, as a chamfer's always is
    let opts = BlendOptions {
        surface_extension: SurfaceExtension::Follow,
        ..BlendOptions::default()
    };
    Ok(blend_with(b, &[ask], &opts, cx)?.done.body)
}

/// What the blend takes: over the section, how far the plate reaches past the post, summed by the
/// midpoint rule (stations closer together towards both rails). `z` is the edge's height.
fn taken(post: Post, z: f64, [d, up]: [f64; 2], round: bool) -> f64 {
    let (n, m) = (1500, 400);
    let mut sum = 0.;
    for i in 0..n {
        let s = (f64::from(i) + 0.5) / f64::from(n);
        let y = d * s * s * (3. - 2. * s);
        let dy = d * 6. * s * (1. - s) / f64::from(n);
        let h = if round {
            d - (d * d - (d - y) * (d - y)).sqrt()
        } else {
            up * (1. - y / d)
        };
        for j in 0..m {
            let rise = h * (f64::from(j) + 0.5) / f64::from(m);
            let up = if z == 0. { rise } else { z - rise };
            let reach = AXIS + post.reach(y - 0.5 * WIDE, up);
            sum += (LONG - reach) * dy * h / f64::from(m);
        }
    }
    sum
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (stop, mut scratch) = (Stop::new(), Scratch::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

const CONES: [Post; 2] = [Post::Turned([5.4, 6.8]), Post::Turned([5.4, 5.1])];
const OTHERS: [Post; 2] = [Post::Turned([5.4, 5.4]), Post::Ball(13.2)];

/// Every blend of `sizes` on both long edges at `heights` takes what lies outside the post.
fn takes(posts: &[Post], op: BooleanOp, heights: &[f64], sizes: &[([f64; 2], bool)]) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for &post in posts {
            with_cx(proofs, |cx| {
                let b = plate(post, op, cx);
                let before = volume(&b, cx);
                for (&z, y) in heights.iter().flat_map(|z| [(z, 0.), (z, WIDE)]) {
                    for &(size, round) in sizes {
                        let case = format!("{proofs:?} {post:?} y {y} z {z} {size:?} {round}");
                        let out = put(&b, long_edge(&b, y, z), size, round, cx)
                            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        let (took, truth) =
                            (before - volume(&out, cx), taken(post, z, size, round));
                        assert!((took - truth).abs() < 1e-4, "{case}: {took} for {truth}");
                    }
                }
            });
        }
    }
}

#[test]
fn a_chamfer_ends_where_it_meets_a_cone() {
    let sizes = [[0.6, 0.6], [2.6, 2.6], [4.2, 4.2], [3.4, 1.7], [1.7, 3.4]];
    takes(
        &CONES,
        BooleanOp::Union,
        &[0., TALL],
        &sizes.map(|s| (s, false)),
    );
}

#[test]
fn a_round_ends_where_it_meets_a_cone() {
    let sizes = [0.6, 2.6, 4.2].map(|r| ([r, r], true));
    takes(&CONES, BooleanOp::Union, &[0., TALL], &sizes);
}

/// The cylinder as before, and a ball, which ran on as the cone did.
#[test]
fn a_blend_ends_where_it_meets_a_cylinder_or_a_ball() {
    let sizes = [([2.6, 2.6], false), ([3.4, 1.7], false), ([2.6, 2.6], true)];
    takes(&OTHERS[..1], BooleanOp::Union, &[0.], &sizes);
    takes(&OTHERS[1..], BooleanOp::Union, &[0.], &sizes[..2]);
}

/// A face whose crossings have no certain order: the first its own trim from the edge reaches.
#[test]
fn a_chamfer_ends_where_it_meets_a_barrel_or_an_oval() {
    let posts = [
        Post::Barrel([5.4, 5.8]),
        Post::Oval([7.5, 5.4]),
        Post::Oval([4.2, 5.4]),
    ];
    let sizes = [[0.6, 0.6], [2.6, 2.6], [4.2, 4.2], [1.7, 3.4]].map(|s| (s, false));
    takes(&posts, BooleanOp::Union, &[0.], &sizes);
}

/// An oval drawn in more arcs is the same oval. The plate's lower edge meets it at -1.18: parted
/// beside that on either side, across the far side, and where the chamfer ends.
#[test]
fn a_chamfer_ends_the_same_however_the_oval_is_parted() {
    let parts = [-1.186, -1.233, -1.383, -1.7, -2.5, -1.1, -0.6];
    let posts = parts.map(|part| Post::Parted([7.5, 5.4], part));
    let narrow = [-1.233, -2.2, -0.9].map(|part| Post::Parted([3.8, 5.4], part));
    let sizes = [[0.8, 0.8], [2.6, 2.6], [4.2, 4.2]].map(|s| (s, false));
    takes(&posts, BooleanOp::Union, &[0.], &sizes);
    takes(&narrow, BooleanOp::Union, &[0.], &sizes);
}

/// How far a folding wall stands across the plate at `t` along it. `FOLDS` rises to 0.0254, falls back
/// to 0.0145 and rises again, and `DIPS` falls back to below nothing.
fn wave([k, turn]: [f64; 2], t: f64) -> f64 {
    t + k * t * t * (t - turn)
}
const FOLDS: [f64; 2] = [40., 0.3];
const DIPS: [f64; 2] = [80., 0.25];

/// A plate 9 by 9 by 6 whose end is the wall `(side t, wave(t))` below its lower edge.
fn folded(wall: [f64; 2], side: f64, cx: &mut Cx<'_>) -> Brep {
    let at = Point2::new;
    let a = 0.5;
    let y = wave(wall, -a);
    let slope = 1. + wall[0] * a * (3. * a + 2. * wall[1]);
    let (start, end) = (at(-side * a, y), at(0., 0.));
    let mut sides = vec![Segment::Cubic {
        start,
        c1: at(-side * a * 2. / 3., y + slope * a / 3.),
        c2: at(-side * a / 3., -a / 3.),
        end,
    }];
    let rest = [
        end,
        at(LONG, 0.),
        at(LONG, 9.),
        at(-3., 9.),
        at(-3., y),
        start,
    ];
    sides.extend(rest.windows(2).map(|w| Segment::line(w[0], w[1])));
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    let (start, end) = (mm(0.), mm(6.));
    let span = scx_make::Span { start, end };
    scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body
}

/// A wall that folds on its way to the rail (row PF12742, review 1411O): for a chamfer between
/// 0.0145 and 0.0254 it has three crossings, for a larger one again a single one, at the end of a
/// trim that never crosses itself. Each builds, whichever way the wall leans.
#[test]
fn a_chamfer_ends_on_a_wall_that_folds_on_the_way() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for side in [1., -1.] {
            with_cx(proofs, |cx| {
                let b = folded(FOLDS, side, cx);
                let before = volume(&b, cx);
                for d in [0.15, 0.35, 0.6, 0.8, 1.0] {
                    let case = format!("{proofs:?} side {side} {d}");
                    let out = put(&b, long_edge(&b, 0., 0.), [d, d], false, cx)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    let took = before - volume(&out, cx);
                    // the plate's 9 to the chamfer's sharp end, less what the wall leaves out
                    let (mut to, mut past) = (0., 1.);
                    while past - to > 1e-13 {
                        let mid = 0.5 * (to + past);
                        if wave(FOLDS, mid) < d {
                            to = mid;
                        } else {
                            past = mid;
                        }
                    }
                    let n = 20_000;
                    let step = to / f64::from(n);
                    let beside: f64 = (0..n)
                        .map(|i| d - wave(FOLDS, (f64::from(i) + 0.5) * step))
                        .map(|w| 0.5 * w * w * step)
                        .sum();
                    let truth = 0.5 * LONG * d * d - side * beside;
                    assert!((took - truth).abs() < 1e-6, "{case}: {took} for {truth}");
                }
            });
        }
    }
}

/// A wall that goes back over the plate's edge on its way to the rail, inside the plate: the edge
/// meets it three times. The chamfer was built as a body that is none, and is refused by name.
#[test]
fn a_chamfer_is_refused_where_the_wall_parts_the_edge() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with_cx(proofs, |cx| {
            // the second wall's face, carried on by its own length, ends level with the rail
            for (wall, d) in [(DIPS, 0.1), (DIPS, 0.45), (DIPS, 1.0), ([12., 0.6], 0.2)] {
                let b = folded(wall, 1., cx);
                let out = put(&b, long_edge(&b, 0., 0.), [d, d], false, cx).map(|_| ());
                assert!(
                    matches!(
                        out,
                        Err(InsertError::Geom {
                            cause: GeomError::RunOut { .. },
                            ..
                        })
                    ),
                    "{proofs:?} {d}: {out:?}"
                );
            }
        });
    }
}

/// The post cut out of the plate: the blend's end lies on the other side of the wall.
#[test]
fn a_blend_ends_on_a_cone_cut_out_of_the_plate() {
    let sizes = [([2.6, 2.6], false), ([2.6, 2.6], true)];
    takes(&CONES, BooleanOp::Subtract, &[0.], &sizes);
}

/// A cone that narrows below the plate's width: above the height 8 the plate's wall passes beside
/// it. A chamfer up to 7 on the wall ends on the cone, and one up to 9 has no end there and is
/// refused, not built through to somewhere else.
#[test]
fn a_chamfer_higher_than_the_cone_reaches_is_refused() {
    let post = Post::Turned([5.4, 4.2]);
    takes(&[post], BooleanOp::Union, &[0.], &[([2., 7.], false)]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with_cx(proofs, |cx| {
            let b = plate(post, BooleanOp::Union, cx);
            for y in [0., WIDE] {
                let edge = long_edge(&b, y, 0.);
                let out = put(&b, edge, [2., 9.], false, cx).map(|_| ());
                assert!(
                    matches!(
                        out,
                        Err(InsertError::Corner {
                            kind: CornerKind::End(EndKind::RunsOut),
                            ..
                        })
                    ),
                    "{proofs:?} y {y}: {out:?}"
                );
            }
        });
    }
}
