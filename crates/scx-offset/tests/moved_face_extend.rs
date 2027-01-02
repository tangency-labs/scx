// Written for solidcorex. Apache-2.0.
//! A face moved onto a surface the move extends past the end of the surface it was offset
//! from (the pin's #34216, solidcore#34110): the outer wall of a solid revolved from a
//! parabola arc, moved in, reaches the two planes either end only along the offset's
//! extension past the arc's ends, and the move builds there (the pin refused it as having
//! moved no face before #34216). Moved out, the offset is trimmed inside the arc by the same
//! planes. Both against the volume of the exact offset meridian's solid of revolution.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use crate::in_plane::offset_faces;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, deferred};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Bound, Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{Join, OffsetError, OffsetFacesError, OffsetSurfaceError};
use scx_planar::{Region, Segment};
use scx_surface::{OffsetError as SurfaceOffsetError, Plane, RevolvedError, Surface};

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The region `(2,0)-(4,2)-(2,4)` (a parabola arc, its control points), then lines through
/// `(1,4)` and `(1,0)` back, revolved a full turn about `y`: the arc's wall and its face.
fn body() -> (Brep, FaceId) {
    let segs = vec![
        Segment::conic(p(2.0, 0.0), p(4.0, 2.0), p(2.0, 4.0), 1.0).unwrap(),
        Segment::line(p(2.0, 4.0), p(1.0, 4.0)),
        Segment::line(p(1.0, 4.0), p(1.0, 0.0)),
        Segment::line(p(1.0, 0.0), p(2.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made =
        scx_make::revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc())).unwrap();
    let Wall::Face(wall) = made.faces.walls[0][0] else {
        panic!("the arc's wall is one face: {:?}", made.faces.walls[0][0]);
    };
    (made.body, wall)
}

/// The volume of the body with the arc's wall moved out by `d` (in for `d < 0`): the arc
/// `x(t) = 2 + 4t(1 - t)`, `y(t) = 4t` has the offset meridian
/// `X = x + d / s`, `Y = y + d (2t - 1) / s`, `s = sqrt(1 + (2t - 1)^2)`, and the solid is
/// `pi * integral (X^2 - 1) dY` between `y = 0` and `y = 4`. Moved out, the offset meridian
/// crosses both planes inside `[0, 1]`; moved in, it stops short of them, and the face's
/// surface goes on as itself: the offset of the same parabola continued past `t = 0` and
/// `t = 1` to the planes (scx's Natural continuation, `crate::margin`, "Where offsets
/// part": an unmoved neighbour parts nothing). Either way the parameter range runs between
/// the two roots of `Y(t) = 0` and `Y(t) = 4`.
fn exact_volume(d: f64) -> f64 {
    let eval = |t: f64| -> (f64, f64, f64) {
        let u = 2.0 * t - 1.0;
        let s = (1.0 + u * u).sqrt();
        let x = 2.0 + 4.0 * t * (1.0 - t) + d / s;
        let y = 4.0 * t + d * u / s;
        let dy = 4.0 + 2.0 * d / (s * s * s);
        (x, y, dy)
    };
    let simpson = |a: f64, b: f64, n: u32| -> f64 {
        let h = (b - a) / f64::from(n);
        let mut sum = 0.0;
        for i in 0..=n {
            let (x, _, dy) = eval(a + f64::from(i) * h);
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            sum += w * (x * x - 1.0) * dy;
        }
        PI * sum * h / 3.0
    };
    let solve_y = |target: f64, mut t: f64| -> f64 {
        for _ in 0..40 {
            let (_, y, dy) = eval(t);
            t -= (y - target) / dy;
        }
        t
    };
    let (a, b) = (solve_y(0.0, 0.0), solve_y(4.0, 1.0));
    let (s1, s2) = (simpson(a, b, 500), simpson(a, b, 1000));
    assert!((s1 - s2).abs() < 1e-8, "oracle: {s1} vs {s2}");
    s2
}

#[test]
fn the_revolved_arc_has_its_closed_form_volume() {
    let (b, _) = body();
    let got = vol(&b);
    let want = 24.8 * PI;
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
}

/// solidcore#34110: the arc's wall moved in by 0.25 is continued past both its ends to meet
/// the planes `y = 0` and `y = 4` (59.769971152), and moved out by 0.25 is trimmed by them
/// (97.737589613); each one Full-clean solid of the exact offset's volume. The pin builds
/// the same move out (97.737589012) and continues the move in Ruled, along the offset's end
/// tangents (two cone frusta, 59.780173447, `bug:offset-face-continued-ruled-past-unmoved-neighbour`).
#[test]
fn a_revolved_arcs_wall_moved_either_way_meets_the_planes_at_its_ends() {
    for d in [-0.25_f64, 0.25] {
        let (b, wall) = body();
        let done = with_cx(|cx| offset_faces(&b, &[(wall, Length::from_mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        let r = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(
            r.is_clean() && r.class == Class::Solid && r.undecided.is_empty(),
            "d {d}: {r:?}"
        );
        assert_eq!(done.body.lumps().count(), 1, "d {d}");
        let (got, want) = (vol(&done.body), exact_volume(d));
        assert!(
            (got - want).abs() < 1e-4,
            "d {d}: volume {got:.9} vs exact {want:.9} ({:.3e})",
            (got - want).abs()
        );
    }
}

/// Row PF5863: moved in farther, the wall runs on farther past the arc's ends (the exact
/// offset meets the planes at `t` = -0.1 and 1.1 about, at 0.50), and every point of the new
/// face there stands `|d|` off the exact parabola, itself continued, within the zone. The
/// offset meridian was fitted over the arc alone and its continuation missed by 1.38e-5 at
/// 0.30 and 7.69e-5 at 0.50, eight times the zone, with nothing recorded. The distance is read
/// in the half-plane through the axis, to the parabola's nearest point, by Newton from the
/// height; stations with that foot outside the arc are asked for, not only met. The volume is
/// the exact offset's.
#[test]
fn a_revolved_arcs_wall_moved_in_stands_the_distance_off_the_arc_past_its_ends() {
    let zone = doc().resolution().zone().mm();
    for d in [-0.25_f64, -0.30, -0.40, -0.50] {
        let (b, wall) = body();
        let done = with_cx(|cx| offset_faces(&b, &[(wall, Length::from_mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        let r = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(
            r.is_clean() && r.class == Class::Solid && r.undecided.is_empty(),
            "d {d}: {r:?}"
        );
        let moved = done
            .body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let fb = moved.uv_box().unwrap();
        let (us, vs) = (fb.x_interval(), fb.y_interval());
        let at = |e: scx_num::extent1d::Extent1d, k: i32, n: i32| {
            e.min() + e.length() * f64::from(k) / f64::from(n)
        };
        let (mut worst, mut past) = (0.0_f64, [0_u32; 2]);
        for i in 0..=8 {
            for j in 0..=200 {
                // the turn may run along either parameter: each is read finely once
                for uv in [
                    Point2::new(at(us, i, 8), at(vs, j, 200)),
                    Point2::new(at(us, j, 200), at(vs, i, 8)),
                ] {
                    let q = moved.surface().point(uv);
                    let (x, y) = (fmath::hypot(q.x, q.z), q.y);
                    // the foot: (P(t) - q) . P'(t) = 0, P = (2 + 4t - 4t^2, 4t)
                    let mut t = y / 4.0;
                    for _ in 0..60 {
                        let (px, py) = (2.0 + 4.0 * t - 4.0 * t * t - x, 4.0 * t - y);
                        let dx = 4.0 - 8.0 * t;
                        t -= (px * dx + py * 4.0) / (dx * dx + 16.0 - 8.0 * px);
                    }
                    let gap = fmath::hypot(2.0 + 4.0 * t - 4.0 * t * t - x, 4.0 * t - y);
                    // `max` drops a NaN
                    assert!(t.is_finite() && gap.is_finite(), "d {d}: {uv:?}: {t} {gap}");
                    worst = worst.max((gap - d.abs()).abs());
                    past[0] += u32::from(t < -0.03);
                    past[1] += u32::from(t > 1.03);
                }
            }
        }
        assert!(past.iter().all(|&n| n > 0), "d {d}: past the ends {past:?}");
        assert!(worst < zone, "d {d}: {worst:e} off the exact offset");
        let (got, want) = (vol(&done.body), exact_volume(d));
        // tighter than the zone over the wall, whose area is about 20 pi: a regression's bar
        assert!((got - want).abs() < 1.2e-4, "d {d}: volume {got} vs {want}");
    }
}

/// Half of the body of [`body`] without its bore, cut by the plane `z = 0`: the arc's wall half a
/// turn on its net with `u` and `v` exchanged, the turn along `v` and the normal the other way.
/// The wall, the two half disks and the flat are made alone and stitched.
fn swapped_half() -> (Brep, FaceId) {
    let (made, wall) = body();
    let Surface::Procedural(turned) = made.face(wall).unwrap().surface() else {
        panic!("the arc's wall is a revolution")
    };
    let n = turned.net().swapped();
    let d = n.domain();
    let half = Extent2d::from_bounds(d.x_min(), 0.0, d.x_max(), 0.5).unwrap();
    let half = n.restrict(&half).unwrap();
    let whole = Bound::Box(half.domain());
    let half = Surface::Nurbs(Arc::new(half));
    let middle = half.point(Point2::new(0.5 * (d.x_min() + d.x_max()), 0.25));
    let sheet = |s: &Surface, bound: &Bound| {
        scx_make::face(s, bound, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let flat = |origin: Point3, normal: Vec3, segs: Vec<Segment>| {
        let plane = Frame::new(origin, normal, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let region = Region::new(segs, vec![], doc().resolution()).unwrap();
        sheet(&Surface::Plane(Plane::new(plane)), &Bound::Region(region))
    };
    let mut parts = vec![sheet(&half, &whole)];
    // in the disks' planes the second coordinate is -z
    let (a, b) = if middle.z < 0.0 {
        (p(2.0, 0.0), p(-2.0, 0.0))
    } else {
        (p(-2.0, 0.0), p(2.0, 0.0))
    };
    for y in [0.0, 4.0] {
        parts.push(flat(
            Point3::new(0.0, y, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            vec![
                Segment::arc(p(0.0, 0.0), a, b, Sense::Forward),
                Segment::line(b, a),
            ],
        ));
    }
    parts.push(flat(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        vec![
            Segment::line(p(-2.0, 0.0), p(2.0, 0.0)),
            Segment::conic(p(2.0, 0.0), p(4.0, 2.0), p(2.0, 4.0), 1.0).unwrap(),
            Segment::line(p(2.0, 4.0), p(-2.0, 4.0)),
            Segment::conic(p(-2.0, 4.0), p(-4.0, 2.0), p(-2.0, 0.0), 1.0).unwrap(),
        ],
    ));
    let refs: Vec<&Brep> = parts.iter().collect();
    let b = with_cx(|cx| scx_stitch::stitch(&refs, scx_stitch::Want::Solid, cx))
        .unwrap()
        .done
        .body;
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    (b, wall)
}

/// Row PF5863: the wall on a net whose turn runs along `v` moves as the other does, to the exact
/// offset's volume, in and out. Under Sample its meridian is fitted by samples, which the moved
/// body says it owes; Prove certifies it (row PF6906).
#[test]
fn a_revolved_arcs_wall_turning_along_v_moves_the_same() {
    let (b, wall) = swapped_half();
    // half the turn, with no bore: `exact_volume` leaves out the bore's 4 pi
    let exact = |d: f64| 0.5 * (exact_volume(d) + 4.0 * PI);
    assert!((vol(&b) - exact(0.0)).abs() < 1e-8);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for d in [-0.50_f64, -0.25, 0.25] {
            let what = format!("{proofs:?} d {d}");
            let done = moved(&b, &[(wall, d)], proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let r = with_cx(|cx| scx_check::check(&done, cx, Scope::Full).unwrap());
            assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
            let (got, want) = (vol(&done), exact(d));
            // tighter than the zone over the wall, whose area is 9.8 pi at -0.50 and 13.1 pi at
            // +0.25: a regression's bar
            assert!((got - want).abs() < 6e-5, "{what}: volume {got} vs {want}");
            let owed = deferred(&done).iter().any(|(_, o)| *o == Owed::FitWithin);
            assert_eq!(owed, proofs.samples(), "{what}");
        }
    }
}

/// Row PF5863: a budget that ends while the moved wall's meridian is continued refuses the move
/// with that cause; it does not go on to continue the fitted offset.
/// The looks whether the wall is flat, its box in uv too, come out of the same budget, for a hole through it
/// (`PF10906`) and for what the move closes (`PF10972`), and so does the reading of its net, by its points.
#[test]
fn a_moved_wall_whose_continuation_is_cut_short_is_refused() {
    let (b, wall) = body();
    let d = doc();
    let causes: Vec<Option<OffsetError>> = (0..512)
        .map(|limit| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let by = [(wall, Length::from_mm(-0.5))];
            offset_faces(&b, &by, Join::Extend, &mut cx).err()
        })
        .collect();
    let continued = |e: &Option<OffsetError>| {
        matches!(
            e,
            Some(OffsetError::Faces(OffsetFacesError::Face {
                face,
                cause: OffsetSurfaceError::Surface(SurfaceOffsetError::Revolved(
                    RevolvedError::Exhausted
                )),
            })) if *face == wall
        )
    };
    assert!(causes.iter().any(continued), "{causes:?}");
}

/// How [`two_pieces`] writes the wall.
#[derive(Debug, Clone, Copy, Default)]
#[allow(clippy::struct_excessive_bools)]
struct Cut {
    /// The nets turn along `v`.
    swapped: bool,
    /// Both pieces are on the whole turn's net, not each on its own part of it.
    whole: bool,
    /// The first piece is a quarter turn, not a half.
    quarter: bool,
    /// The second piece is written first.
    second_first: bool,
}

/// The body of [`body`] without its bore, its wall two pieces on nets, each net passed through
/// `write` with its piece's number.
fn two_pieces_with(
    cut: Cut,
    write: impl Fn(usize, NurbsSurface<3>) -> NurbsSurface<3>,
) -> (Brep, Vec<FaceId>) {
    let (made, wall) = body();
    let Surface::Procedural(turned) = made.face(wall).unwrap().surface() else {
        panic!("the arc's wall is a revolution")
    };
    let n = if cut.swapped {
        turned.net().swapped()
    } else {
        turned.net().clone()
    };
    let d = n.domain();
    let sheet = |s: &Surface, bound: &Bound| {
        scx_make::face(s, bound, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let (at, across) = if cut.quarter {
        (0.25, p(0.0, 2.0))
    } else {
        (0.5, p(-2.0, 0.0))
    };
    let mut parts: Vec<Brep> = [(0.0, at), (at, 1.0)]
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| {
            let of = if cut.swapped {
                Extent2d::from_bounds(d.x_min(), a, d.x_max(), b)
            } else {
                Extent2d::from_bounds(a, d.y_min(), b, d.y_max())
            }
            .unwrap();
            let on = if cut.whole {
                n.clone()
            } else {
                n.restrict(&of).unwrap()
            };
            sheet(&Surface::Nurbs(Arc::new(write(i, on))), &Bound::Box(of))
        })
        .collect();
    if cut.second_first {
        parts.reverse();
    }
    for y in [0.0, 4.0] {
        let plane = Frame::new(
            Point3::new(0.0, y, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let a = p(2.0, 0.0);
        let segs = vec![
            Segment::arc(p(0.0, 0.0), a, across, Sense::Forward),
            Segment::arc(p(0.0, 0.0), across, a, Sense::Forward),
        ];
        let region = Region::new(segs, vec![], doc().resolution()).unwrap();
        parts.push(sheet(
            &Surface::Plane(Plane::new(plane)),
            &Bound::Region(region),
        ));
    }
    let refs: Vec<&Brep> = parts.iter().collect();
    let b = with_cx(|cx| scx_stitch::stitch(&refs, scx_stitch::Want::Solid, cx))
        .unwrap()
        .done
        .body;
    let walls = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .map(scx_brep::Face::id)
        .collect();
    (b, walls)
}

/// [`two_pieces_with`] the nets as they are.
fn two_pieces(cut: Cut) -> (Brep, Vec<FaceId>) {
    two_pieces_with(cut, |_, n| n)
}

/// `b` with each of `by`'s faces moved by its distance, under `proofs`.
fn moved(b: &Brep, by: &[(FaceId, f64)], proofs: Proofs) -> Result<Brep, OffsetError> {
    let by: Vec<_> = by.iter().map(|&(f, d)| (f, Length::from_mm(d))).collect();
    let d = doc();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    offset_faces(b, &by, Join::Extend, &mut cx).map(|done| done.body)
}

/// Row PF7043: a wall cut into two along its turn, both pieces moved by one distance, builds as
/// the whole wall does: the two offsets are one surface along the meridians they share, so those
/// go to the offset's meridians there, not to a section of the two, which touch. In and out, each
/// piece on the whole net or on its own, turning along either parameter, equal pieces or not, in
/// either order, proved or sampled (every distance on one form, the farthest two on the others).
#[test]
fn a_revolved_wall_in_two_pieces_moves_as_the_whole_wall() {
    let plain = Cut::default();
    let far = &[-0.50, 0.50][..];
    let all = &[-0.50, -0.25, -0.01, 0.25, 0.50][..];
    for (cut, proofs, moves) in [
        (plain, Proofs::Prove, all),
        (plain, Proofs::Sample, far),
        (
            Cut {
                whole: true,
                ..plain
            },
            Proofs::Prove,
            far,
        ),
        (
            Cut {
                swapped: true,
                ..plain
            },
            Proofs::Prove,
            far,
        ),
        (
            Cut {
                swapped: true,
                whole: true,
                ..plain
            },
            Proofs::Prove,
            far,
        ),
        (
            Cut {
                quarter: true,
                ..plain
            },
            Proofs::Prove,
            far,
        ),
        (
            Cut {
                quarter: true,
                ..plain
            },
            Proofs::Sample,
            far,
        ),
        (
            Cut {
                quarter: true,
                second_first: true,
                ..plain
            },
            Proofs::Prove,
            far,
        ),
    ] {
        let (b, walls) = two_pieces(cut);
        assert_eq!(walls.len(), 2);
        // no bore: `exact_volume` leaves out its 4 pi
        let exact = |d: f64| exact_volume(d) + 4.0 * PI;
        assert!((vol(&b) - exact(0.0)).abs() < 1e-8);
        for &d in moves {
            let what = format!("{cut:?} {proofs:?} d {d}");
            let by: Vec<_> = walls.iter().map(|&w| (w, d)).collect();
            let done = moved(&b, &by, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let r = with_cx(|cx| scx_check::check(&done, cx, Scope::Full).unwrap());
            assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
            assert_eq!(done.faces().len(), 4, "{what}");
            let (got, want) = (vol(&done), exact(d));
            assert!(
                (got - want).abs() < 1.2e-4,
                "{what}: volume {got} vs {want}"
            );
            // the two shared meridians say how far off either face they may be
            let meridians: Vec<_> = done
                .edges()
                .filter(|e| {
                    e.uses()
                        .all(|u| matches!(u.face().surface(), Surface::Nurbs(_)))
                })
                .collect();
            assert_eq!(meridians.len(), 2, "{what}");
            for e in meridians {
                let r = e.accuracy().unwrap_or_else(|| panic!("{what}: no record"));
                assert!(r.acc.length() <= doc().resolution().zone(), "{what}: {r:?}");
            }
        }
    }
}

/// Two pieces moved by unlike distances are not one surface along their meridians, and neither
/// are two whose nets part beside the meridian between two of the edge's stations (one's row next
/// to the edge lifted by 0.01 over a short run, the edge itself and every station's normal as
/// they were): nothing is carried, whichever piece comes first or is the one lifted, proved or
/// sampled.
#[test]
fn a_revolved_wall_whose_pieces_part_is_not_carried() {
    let lifted = |n: NurbsSurface<3>| {
        // a short run of the height, clear of every eighth of it
        let d = n.domain();
        let mut n = n;
        for k in [0.52, 0.54, 0.56, 0.58, 0.60] {
            let v = d.y_min() + k * (d.y_max() - d.y_min());
            n = n.insert_knot(ParamAxis::V, v, 1).unwrap();
        }
        let net = n.points();
        let (across, up) = (net.nrows(), net.ncols());
        // the control point whose basis lives inside that run
        let first = n
            .knots(ParamAxis::V)
            .iter()
            .position(|&k| k > d.y_min() + 0.51 * (d.y_max() - d.y_min()))
            .unwrap();
        let points: Vec<[f64; 3]> = (0..across * up)
            .map(|i| {
                let mut q = *net.get(i / up, i % up).unwrap();
                if i / up == 1 && i % up == first {
                    q[0] += 0.01;
                    q[2] += 0.01;
                }
                q
            })
            .collect();
        NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            Net::new(across, up, points).unwrap(),
            n.weights().cloned(),
        )
        .unwrap()
    };
    for (second_first, proofs) in [(false, Proofs::Prove), (true, Proofs::Sample)] {
        let cut = Cut {
            second_first,
            ..Cut::default()
        };
        let (b, walls) = two_pieces(cut);
        for by in [
            vec![(walls[0], 0.25), (walls[1], 0.50)],
            vec![(walls[0], 0.25)],
            vec![(walls[1], 0.25)],
        ] {
            let got = moved(&b, &by, proofs);
            assert!(got.is_err(), "{cut:?} {proofs:?} {by:?}");
        }
        for piece in [0, 1] {
            let (b, walls) = two_pieces_with(cut, |i, n| if i == piece { lifted(n) } else { n });
            let by: Vec<_> = walls.iter().map(|&w| (w, 0.25)).collect();
            let got = moved(&b, &by, proofs);
            assert!(got.is_err(), "{cut:?} {proofs:?} lifted {piece}");
        }
    }
}
