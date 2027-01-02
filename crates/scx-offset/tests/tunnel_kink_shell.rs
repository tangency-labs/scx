// Written for solidcorex. Apache-2.0.
//! The shell of a block over a rounded tunnel that changes its slope (row `PF13366`, #4096). The
//! moved flat side of the tunnel runs into the moved round where its two halves meet, and there the
//! two rounds touch. The volumes are worked out by hand from the section.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Orientation, Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A tunnel through the block from (-4, -3, 0) to (4, 3, 8), open to -y and to the floor: its side in
/// the plane y = 0, its ceiling 5 up less `round` about the corner, moved up with the path `knots`,
/// (x, height) each, whose ends lie past the block.
#[derive(Clone, Debug)]
struct Tunnel {
    knots: Vec<[f64; 2]>,
    round: f64,
}

/// Which side of the block is open.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Open {
    /// x = 4.
    Far,
    /// x = -4.
    Near,
    /// z = 8.
    Top,
    /// y = 3, the side across from the tunnel's mouth.
    Back,
    /// None: the hollow is closed all round.
    Closed,
}

const LEVEL: f64 = 5.0;

impl Tunnel {
    /// Level up to x = 0, or 2 for a steep one, and up by `slope` for each mm from there.
    fn once(slope: f64, round: f64) -> Self {
        let at = if slope.abs() < 0.4 { 0.0 } else { 2.0 };
        Self {
            knots: vec![[-6.0, 0.0], [at, 0.0], [6.0, (6.0 - at) * slope]],
            round,
        }
    }

    fn body(&self) -> Brep {
        with_cx(Proofs::Prove, |cx| {
            let at = Frame::new(Point3::new(-4.0, -3.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let block = scx_make::block(&at, [8.0, 6.0, 8.0].map(mm), cx).unwrap();
            let r = self.round;
            let p = Point2::new;
            let section = vec![
                Segment::line(p(-r, LEVEL), p(-6.0, LEVEL)),
                Segment::line(p(-6.0, LEVEL), p(-6.0, -20.0)),
                Segment::line(p(-6.0, -20.0), p(0.0, -20.0)),
                Segment::line(p(0.0, -20.0), p(0.0, LEVEL - r)),
                Segment::arc(
                    p(-r, LEVEL - r),
                    p(0.0, LEVEL - r),
                    p(-r, LEVEL),
                    Sense::Forward,
                ),
            ];
            let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
            let shape = PathFrame::Shaped(Shape {
                orientation: Orientation::Parallel {
                    least_crossing: 0.0,
                },
                ..Shape::PLAIN
            });
            let mut body = block.body;
            for k in self.knots.windows(2) {
                let [from, to] = [k[0], k[1]].map(|[x, z]| Point3::new(x, 0.0, z));
                let path = Path::new(&[Piece::Line { from, to }], cx.doc.resolution()).unwrap();
                let plane = Frame::new(from, Vec3::X, Vec3::Y).unwrap();
                let tool = sweep(&region, &plane, &path, &shape, cx).unwrap().body;
                body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
            }
            body
        })
    }

    /// The height of the ceiling's offset by `wall` over `y`, at the height 0 of a path that climbs
    /// by `slope`: the point of the round whose normal in the section is at the angle `t` moves by
    /// `wall / n` along y's part of it and by `wall (1 + slope^2) / n` along z's.
    fn ceiling(&self, y: f64, slope: f64, wall: f64) -> f64 {
        let r = self.round;
        let n = |t: f64| {
            let up = slope * fmath::sin(t);
            (1.0 + up * up).sqrt()
        };
        let across = |t: f64| -r + (r + wall / n(t)) * fmath::cos(t);
        let up = |t: f64| LEVEL - r + (r + wall * (1.0 + slope * slope) / n(t)) * fmath::sin(t);
        if y <= -r {
            return up(FRAC_PI_2);
        }
        let (mut lo, mut hi) = (0.0, FRAC_PI_2);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if across(mid) > y {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        up(0.5 * (lo + hi))
    }

    /// The area under the block's top and over the tunnel's ceiling, both moved by `wall`, over `y`,
    /// from `x0` to `x1`: the ceiling is of straight pieces along x that meet where they cross.
    fn over(&self, y: f64, wall: f64, [x0, x1]: [f64; 2], top: f64) -> f64 {
        let lines: Vec<[f64; 2]> = (self.knots.windows(2))
            .map(|k| {
                let slope = (k[1][1] - k[0][1]) / (k[1][0] - k[0][0]);
                let up = self.ceiling(y, slope, wall) + k[0][1] - slope * k[0][0];
                [slope, up]
            })
            .collect();
        let mut from = x0;
        let mut area = 0.0;
        for (i, [slope, up]) in lines.iter().enumerate() {
            let to = lines.get(i + 1).map_or(x1, |[s, u]| (up - u) / (s - slope));
            let z = |x: f64| slope * x + up;
            if [from, to].iter().any(|&x| z(x) <= wall || z(x) >= top) {
                return f64::NAN;
            }
            area += (to - from) * (top - 0.5 * (z(from) + z(to)));
            from = to;
        }
        area
    }

    /// The volume of the shell with walls of `wall` inside and one face open.
    fn hollow(&self, wall: f64, open: Open) -> f64 {
        let x = [
            if open == Open::Near {
                -4.0
            } else {
                -4.0 + wall
            },
            if open == Open::Far { 4.0 } else { 4.0 - wall },
        ];
        let top = if open == Open::Top { 8.0 } else { 8.0 - wall };
        // over the round by y = wall - (wall + round) (1 - cos t), and the flat ceiling beside it
        let f = |y: f64| self.over(y, wall, x, top);
        let r = self.round;
        let flat = f(-3.0) * (3.0 - wall - r).max(0.0);
        let least = (-3.0 + wall).max(-r);
        let whole = fmath::acos(((r + least) / (r + wall)).clamp(-1.0, 1.0));
        let steps = 4000;
        let h = whole / f64::from(steps);
        let curved: f64 = (0..=steps)
            .map(|i| {
                let t = h * f64::from(i);
                let w = match i {
                    0 => 1.0,
                    i if i == steps => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * f(-r + (r + wall) * fmath::cos(t)) * (r + wall) * fmath::sin(t)
            })
            .sum::<f64>()
            * h
            / 3.0;
        let back = if open == Open::Back { 0.0 } else { wall };
        let beside = (3.0 - wall - back) * (x[1] - x[0]) * (top - wall);
        beside + curved + flat
    }

    /// The volume of the block over the tunnel.
    fn solid(&self) -> f64 {
        let r = self.round;
        let f = |y: f64| self.over(y, 0.0, [-4.0, 4.0], 8.0);
        let round = f(-r) * r + (r * r - 0.25 * core::f64::consts::PI * r * r) * 8.0;
        f(-3.0) * (3.0 - r) + round + 3.0 * 8.0 * 8.0
    }
}

fn open_faces(body: &Brep, open: Open) -> Vec<FaceId> {
    let (n, at) = match open {
        Open::Closed => return vec![],
        Open::Back => (Vec3::Y, 3.0),
        Open::Far => (Vec3::X, 4.0),
        Open::Near => (-Vec3::X, 4.0),
        Open::Top => (Vec3::Z, 8.0),
    };
    let mut on = body.faces().filter(|f| {
        f.outward_flat().is_some_and(|(p, m)| {
            (m - n).length() < 1e-9 && ((p - Point3::ORIGIN).dot(n) - at).abs() < 1e-9
        })
    });
    let face = on.next().unwrap().id();
    assert!(on.next().is_none());
    vec![face]
}

/// The volume of a clean solid.
fn clean_volume(body: &Brep) -> Result<f64, String> {
    let check = with_cx(Proofs::Prove, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    let made = volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    if check.is_clean() && check.class == Class::Solid {
        Ok(made)
    } else {
        Err(format!("{made} {:.300}", format!("{check:?}")))
    }
}

/// What the part is made of or how it lies.
#[derive(Clone, Copy, Debug)]
enum As {
    Made,
    /// Turned and moved in space.
    Turned,
    /// Every face a spline copy of itself.
    Splines,
}

fn put(body: &Brep, how: As) -> Brep {
    match how {
        As::Made => body.clone(),
        As::Turned => {
            let doc = Document::default();
            let turn =
                Affine::rotation(Point3::new(3.0, -7.0, 11.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
            let mut draft = body.edit();
            draft.transform(&turn.unwrap(), &doc).unwrap();
            draft.finish(&doc).unwrap().0
        }
        As::Splines => {
            let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
            scx_bodyq::nurbs_twin_of(body, &all).unwrap().body
        }
    }
}

/// Each tunnel shelled at each wall and open side, under both proof modes: a clean solid under the
/// full check, of the volume by hand.
fn shells(rows: &[(Tunnel, &[f64], &[Open])], how: As) {
    let mut bad = Vec::new();
    for (tunnel, walls, opens) in rows {
        let made = tunnel.body();
        let body = put(&made, how);
        let solid = clean_volume(&body).unwrap();
        assert!(
            (solid - tunnel.solid()).abs() < 1e-6 * solid,
            "{tunnel:?}: {solid}"
        );
        for (&wall, &open) in walls.iter().flat_map(|w| opens.iter().map(move |o| (w, o))) {
            // the copies and the turned part keep the names of the faces
            let faces = open_faces(&made, open);
            let want = tunnel.solid() - tunnel.hollow(wall, open);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let shelled = with_cx(proofs, |cx| {
                    shell(&body, &faces, mm(-wall), Join::Extend, cx).map(|m| m.body)
                });
                let said = match shelled {
                    Ok(b) => match clean_volume(&b) {
                        Ok(v) if (v - want).abs() < 1e-6 * want => continue,
                        Ok(v) => format!("{v:.6} for {want:.6}"),
                        Err(e) => format!("{e} for {want:.6}"),
                    },
                    Err(e) => e.to_string(),
                };
                bad.push(format!(
                    "{tunnel:?} {wall} {open:?} {proofs:?} {how:?}: {said}"
                ));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

const ENDS: [Open; 3] = [Open::Far, Open::Near, Open::Top];

/// The issue's own table, falling and rising, and its other slope and round. The volumes of its rows
/// are what the formula here gives.
#[test]
fn a_block_over_a_tunnel_that_changes_its_slope_is_shelled() {
    let falling = Tunnel::once(-0.25, 2.0);
    for (open, want) in [
        (Open::Far, 47.859824),
        (Open::Near, 48.441704),
        (Open::Top, 45.649439),
    ] {
        let hand = falling.solid() - falling.hollow(0.2, open);
        assert!((hand - want).abs() < 2e-6, "{open:?}: {hand}");
    }
    shells(
        &[
            (falling, &[0.05, 0.1, 0.2, 0.5, 1.0], &ENDS),
            (Tunnel::once(0.25, 2.0), &[0.2], &ENDS),
            (Tunnel::once(-0.5, 2.0), &[0.2], &ENDS),
            (Tunnel::once(-0.25, 2.5), &[0.2], &ENDS),
        ],
        As::Made,
    );
}

/// A slope of 1 in 20 and of 1 in 1: the curves beside the touch lie along the cylinder's seam or cross
/// it steeply, and the last span to the touch is joined on the seam's other side.
#[test]
fn a_tunnel_that_turns_little_or_much_is_shelled() {
    shells(
        &[
            (Tunnel::once(0.05, 0.5), &[0.1, 0.5], &ENDS),
            (Tunnel::once(0.05, 1.0), &[0.5], &[Open::Near, Open::Top]),
            (Tunnel::once(-1.0, 0.5), &[0.5], &ENDS),
            (Tunnel::once(1.0, 1.0), &[1.0], &[Open::Top]),
        ],
        As::Made,
    );
}

#[test]
fn a_tunnel_in_three_pieces_is_shelled() {
    let knots = vec![[-6.0, 0.0], [-1.0, 0.0], [2.0, -0.75], [6.0, -0.75]];
    let down = Tunnel { knots, round: 1.0 };
    let knots = vec![[-6.0, 0.0], [-1.0, 0.0], [1.5, 0.625], [6.0, -0.5]];
    let over = Tunnel { knots, round: 1.0 };
    shells(&[(down, &[0.2], &ENDS), (over, &[0.2], &ENDS)], As::Made);
}

#[test]
fn a_kinked_tunnel_is_shelled_with_another_side_open_or_none() {
    let opens = [Open::Back, Open::Closed];
    shells(
        &[
            (Tunnel::once(-0.25, 2.0), &[0.2], &opens),
            (Tunnel::once(0.25, 1.0), &[0.2], &opens),
        ],
        As::Made,
    );
}

/// The same parts turned in space, and as spline copies of themselves.
#[test]
fn a_kinked_tunnel_is_shelled_turned_and_as_splines() {
    for how in [As::Turned, As::Splines] {
        shells(
            &[
                (Tunnel::once(-0.25, 2.0), &[0.2], &ENDS),
                (Tunnel::once(0.25, 1.0), &[0.2], &[Open::Far]),
            ],
            how,
        );
    }
}

/// The wall and the round take the flat ceiling strip away: exactly, by less than its width and by
/// more. Then the moved side of the block meets the moved rounds, and no ceiling is left (#4204).
#[test]
fn a_rising_tunnel_that_loses_its_ceiling_strip_is_shelled() {
    shells(
        &[
            (Tunnel::once(0.25, 2.9), &[0.05, 0.1, 0.5], &ENDS),
            (Tunnel::once(0.25, 2.5), &[1.0], &[Open::Near, Open::Top]),
            (Tunnel::once(0.05, 2.9), &[0.2], &ENDS),
            (Tunnel::once(1.0, 2.9), &[0.2], &ENDS),
            (Tunnel::once(0.5, 2.0), &[1.0], &[Open::Near, Open::Top]),
        ],
        As::Made,
    );
}

/// The issue's own example, and a steep one: the moved rounds' nets touch within the resolution of the
/// vertex, and the edges end at the vertex all the same, so the full check decides its corner.
#[test]
fn a_rising_tunnel_s_rounds_meet_at_the_vertex_itself() {
    shells(
        &[
            (Tunnel::once(0.25, 2.9), &[0.2], &ENDS),
            (Tunnel::once(1.0, 2.5), &[0.5], &[Open::Near, Open::Top]),
        ],
        As::Made,
    );
    for how in [As::Turned, As::Splines] {
        shells(&[(Tunnel::once(0.25, 2.9), &[0.2], &ENDS)], how);
    }
}

/// The same falling, which was shelled before, by the same rule.
#[test]
fn a_falling_tunnel_loses_its_ceiling_strip_alike() {
    shells(
        &[
            (Tunnel::once(-0.25, 2.9), &[0.1, 0.2], &ENDS),
            (Tunnel::once(-1.0, 2.9), &[0.2], &[Open::Near, Open::Top]),
        ],
        As::Made,
    );
}

/// The same with another side open or none, turned in space, and as spline copies.
#[test]
fn a_lost_ceiling_strip_is_the_same_turned_and_as_splines() {
    let rising = Tunnel::once(0.25, 2.9);
    let opens = [Open::Back, Open::Closed];
    shells(&[(rising.clone(), &[0.5], &opens)], As::Made);
    for how in [As::Turned, As::Splines] {
        shells(&[(rising.clone(), &[0.1, 0.5], &ENDS)], how);
    }
}
