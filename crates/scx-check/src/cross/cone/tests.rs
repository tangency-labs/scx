// Written for solidcorex. Apache-2.0.
//! The rim proof on whole walls and bands. Each is a plane section swept by scaling a long bent
//! rim about the axis, so where the two cross is a question about two plane curves, answered here
//! from the curves alone.

#![allow(clippy::indexing_slicing, clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::{BLOCK, Cache, Cone, Walk, decide, trim_boxes, trim_reads};

/// The poles of a plane section: how far out, as a share of the rim's radius, and how high.
type Section = Vec<[f64; 2]>;

fn clamped(degree: usize, count: usize) -> KnotVector {
    let spans = (count - degree) as f64;
    let k = (0..=count + degree).map(|i| (i.clamp(degree, count) - degree) as f64 / spans);
    KnotVector::new(degree, k.collect()).unwrap()
}

/// The poles of an oval of about 10 x 8 mm over three quarters of a turn.
fn rail(poles: u32) -> Vec<[f64; 2]> {
    (0..poles)
        .map(|i| {
            let (s, c) = fmath::sin_cos(4.7 * f64::from(i) / f64::from(poles - 1));
            [(10.0 + 0.8 * c * c) * c, (8.0 + 0.6 * c * c) * s]
        })
        .collect()
}

struct Part {
    /// Cubic, from the foot to the rim at `[1, 0]`.
    wall: Section,
    /// From the rim to the cap.
    band: Section,
    /// The round's weights; none for a flat strip.
    weights: Option<Vec<f64>>,
    /// How far the rim, and the wall with it, goes up and down on its way round.
    wave: f64,
    /// Whether the wall's net, and the band's, is stored across instead of along the rim.
    across: [bool; 2],
}

/// How the part is stored: the rim's poles and edges, those on one curve or each on a copy of it,
/// and the poles of the wall's last trim, a line, where it is drawn as a spline of degree one.
#[derive(Clone, Copy, Default)]
struct Stored {
    poles: Option<u32>,
    pieces: usize,
    copied: bool,
    trim: Option<usize>,
}

impl Part {
    fn lift(&self, i: usize) -> f64 {
        self.wave * fmath::sin(0.4 * i as f64)
    }

    fn body(&self) -> (Brep, [FaceId; 2]) {
        self.body_in(Stored {
            pieces: 1,
            ..Stored::default()
        })
    }

    fn body_in(&self, stored: Stored) -> (Brep, [FaceId; 2]) {
        let Stored { pieces, copied, .. } = stored;
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let rail = rail(stored.poles.unwrap_or(60));
        let n = rail.len();
        let along = clamped(3, n);
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        // the cap's row stays flat, the rest follow the rim
        let at = |i: usize, [a, z]: [f64; 2], flat: bool| {
            let up = if flat { 0.0 } else { self.lift(i) };
            [a * rail[i][0], a * rail[i][1], z + up]
        };
        let top = self.band[self.band.len() - 1];
        let rows = [(self.wall[0], false), ([1.0, 0.0], false), (top, true)];
        let mut vertex = |p: [f64; 3]| {
            let [x, y, z] = p;
            d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
                .unwrap()
        };
        let ends = rows.map(|(p, flat)| [0, n - 1].map(|i| vertex(at(i, p, flat))));
        let axis = vertex([0.0, 0.0, top[1]]);
        let rim = || {
            let p = (0..n).map(|i| at(i, [1.0, 0.0], false)).collect();
            Curve::Nurbs(Arc::new(NurbsCurve::new(along.clone(), p, None).unwrap()))
        };
        let cut = |i: usize| i as f64 / pieces as f64;
        let whole = rim();
        let mut stops = vec![ends[1][0]];
        for i in 1..pieces {
            let p = whole.point(cut(i));
            stops.push(vertex([p.x, p.y, p.z]));
        }
        stops.push(ends[1][1]);
        let mut edge_on = |curve, interval, v| {
            let shape = EdgeShape::Curve { curve, interval };
            d.add_edge(EdgeGeom::new(shape, v)).unwrap()
        };
        let split: Vec<_> = (0..pieces)
            .map(|i| {
                let run = Extent1d::new(cut(i), cut(i + 1)).unwrap();
                let curve = if copied { rim() } else { whole.clone() };
                (edge_on(curve, run, [stops[i], stops[i + 1]]), run)
            })
            .collect();
        let mut edge = |curve, v| edge_on(curve, unit, v);
        let spline = |k: KnotVector, p: Vec<[f64; 3]>, w: Option<Vec<f64>>| {
            Curve::Nurbs(Arc::new(NurbsCurve::new(k, p, w).unwrap()))
        };
        let [foot, cap_rim] = [0, 2].map(|k| {
            let (p, flat) = rows[k];
            edge(
                spline(
                    along.clone(),
                    (0..n).map(|i| at(i, p, flat)).collect(),
                    None,
                ),
                ends[k],
            )
        });
        let degree = self.band.len() - 1;
        let sections = [
            (&self.wall, 3, None),
            (&self.band, degree, self.weights.clone()),
        ];
        let flat = |k: usize, j: usize| k == 1 && j == degree;
        let sides: [[EdgeId; 2]; 2] = std::array::from_fn(|k| {
            let (s, degree, w) = &sections[k];
            [(0, 0), (n - 1, 1)].map(|(i, e)| {
                let p = s
                    .iter()
                    .enumerate()
                    .map(|(j, &p)| at(i, p, flat(k, j)))
                    .collect();
                edge(
                    spline(clamped(*degree, s.len()), p, w.clone()),
                    [ends[k][e], ends[k + 1][e]],
                )
            })
        });
        let o = Point3::new(0.0, 0.0, top[1]);
        let spokes = [(0, 0), (n - 1, 1)].map(|(i, e)| {
            let [x, y, _] = at(i, top, true);
            edge(
                Curve::Line(Line::new(o, Vec3::new(x, y, 0.0)).unwrap()),
                [axis, ends[2][e]],
            )
        });
        let used_on =
            |e, sense, curve, interval| EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval });
        let used = |e, sense, curve| used_on(e, sense, curve, unit);
        let line = |x: f64, y: f64, dx: f64, dy: f64| {
            Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(dx, dy)).unwrap())
        };
        let (on, back) = (Sense::Forward, Sense::Reversed);
        let faces = std::array::from_fn(|k| {
            let (s, degree, w) = &sections[k];
            let count = s.len();
            let turned = self.across[k];
            let place = |i: usize, j: usize| at(i, s[j], flat(k, j));
            let weight = |j: usize| w.as_ref().map(|w| w[j]);
            let across = clamped(*degree, count);
            let net = |f: &dyn Fn(usize, usize) -> [f64; 3]| {
                if turned {
                    Net::new(
                        count,
                        n,
                        (0..count)
                            .flat_map(|j| (0..n).map(move |i| f(i, j)))
                            .collect(),
                    )
                } else {
                    Net::new(
                        n,
                        count,
                        (0..n)
                            .flat_map(|i| (0..count).map(move |j| f(i, j)))
                            .collect(),
                    )
                }
                .unwrap()
            };
            let points = net(&place);
            let weights = w.is_some().then(|| {
                let w = net(&|_, j| [weight(j).unwrap(); 3]);
                Net::new(
                    w.nrows(),
                    w.ncols(),
                    w.points().iter().map(|w| w[0]).collect(),
                )
                .unwrap()
            });
            let (u, v) = if turned {
                (across, along.clone())
            } else {
                (along.clone(), across)
            };
            let surface =
                Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, points, weights).unwrap()));
            let place = |x: f64, y: f64, dx: f64, dy: f64| {
                if turned {
                    line(y, x, dy, dx)
                } else {
                    line(x, y, dx, dy)
                }
            };
            // the wall ends at the split rim, the band begins there
            let long = |y: f64, with: bool| -> Vec<_> {
                let c = || place(0.0, y, 1.0, 0.0);
                if (k == 0) == with {
                    vec![(if k == 0 { foot } else { cap_rim }, with, c(), unit)]
                } else {
                    let one = split.iter().map(|&(e, run)| (e, with, c(), run));
                    if with {
                        one.collect()
                    } else {
                        one.rev().collect()
                    }
                }
            };
            let mut uses = long(0.0, true);
            uses.push((sides[k][1], true, place(1.0, 0.0, 0.0, 1.0), unit));
            uses.extend(long(1.0, false));
            let last = match stored.trim {
                Some(poles) if k == 0 && !turned => {
                    let p = (0..poles)
                        .map(|i| [0.0, i as f64 / (poles - 1) as f64])
                        .collect();
                    let c = NurbsCurve::new(clamped(1, poles), p, None).unwrap();
                    Curve2::Nurbs(Arc::new(c))
                }
                _ => place(0.0, 0.0, 0.0, 1.0),
            };
            uses.push((sides[k][0], false, last, unit));
            if turned {
                uses.reverse();
            }
            let uses = uses
                .into_iter()
                .map(|(e, with, c, run)| used_on(e, if with == turned { back } else { on }, c, run))
                .collect();
            d.add_face(FaceRecord::new(
                surface,
                [shell; 2],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap()
        });
        let round = (0..n)
            .map(|i| [top[0] * rail[i][0], top[0] * rail[i][1]])
            .collect();
        let round = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(along.clone(), round, None).unwrap(),
        ));
        let spoke = |i: usize| line(0.0, 0.0, top[0] * rail[i][0], top[0] * rail[i][1]);
        let uses = vec![
            used(cap_rim, on, round),
            used(spokes[1], back, spoke(n - 1)),
            used(spokes[0], on, spoke(0)),
        ];
        let cap = Surface::Plane(Plane::new(Frame::new(o, Vec3::Z, Vec3::X).unwrap()));
        d.add_face(FaceRecord::new(
            cap,
            [shell; 2],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        let body = d
            .finish(&Document::default())
            .map_err(|e| e.cause)
            .unwrap()
            .0;
        (body, faces)
    }

    /// Whether the proof clears the wall and the band.
    fn cleared(&self) -> bool {
        let (body, [wall, band]) = self.body();
        let (wall, band) = (body.face(wall).unwrap(), body.face(band).unwrap());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        decide(
            &body,
            wall,
            band,
            2e-5,
            &mut budget,
            &stop,
            &Cache::default(),
        )
        .is_some()
    }

    /// Whether the two sections cross at a clear angle, over 0.02 mm from the rim and from their
    /// other ends, at any of the rim's poles' heights.
    fn crosses(&self) -> bool {
        let steps = 400;
        let mm = |[a, z]: [f64; 2]| [8.0 * a, z];
        let trace = |s: &Section, degree: usize, w: Option<&[f64]>| -> Vec<[f64; 2]> {
            let k = clamped(degree, s.len());
            let p = s.iter().map(|p| [p[0], p[1], 0.0]).collect();
            let c = NurbsCurve::new(k, p, w.map(<[f64]>::to_vec)).unwrap();
            let c = Curve::Nurbs(Arc::new(c));
            (0..=steps)
                .map(|i| c.point(f64::from(i) / f64::from(steps)))
                .map(|p| mm([p.x, p.y]))
                .collect()
        };
        let wall = trace(&self.wall, 3, None);
        [-self.wave, 0.0, self.wave].into_iter().any(|up| {
            // the cap's row is this much lower or higher over the rim
            let mut band = self.band.clone();
            band[self.band.len() - 1][1] -= up;
            let band = trace(&band, band.len() - 1, self.weights.as_deref());
            let ends = [wall[0], band[0], band[band.len() - 1]];
            wall.array_windows::<2>().any(|&[p, q]| {
                band.array_windows::<2>().any(|&[r, s]| {
                    let (d, e) = ([q[0] - p[0], q[1] - p[1]], [s[0] - r[0], s[1] - r[1]]);
                    let g = [r[0] - p[0], r[1] - p[1]];
                    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
                    let long = |a: [f64; 2]| (a[0] * a[0] + a[1] * a[1]).sqrt();
                    let det = cross(d, e);
                    let (t, u) = (cross(g, e) / det, cross(g, d) / det);
                    let x = [p[0] + t * d[0], p[1] + t * d[1]];
                    det.abs() > 0.02 * long(d) * long(e)
                        && (0.0..=1.0).contains(&t)
                        && (0.0..=1.0).contains(&u)
                        && ends.iter().all(|e| long([x[0] - e[0], x[1] - e[1]]) > 0.02)
                })
            })
        })
    }
}

/// Two rows are compared no further than the grant pays for, not at all once the check is
/// stopped, and no further than the block that differs.
#[test]
fn rows_are_compared_no_further_than_they_are_paid_for() {
    let count = 1000;
    let row = vec![1.0; count];
    let mut early = row.clone();
    early[70] = 2.0;
    let ask = |other: &[f64], limit: u64, stop: &Stop| {
        let (mut read, mut budget) = (0, Budget::new(limit));
        let a = row.iter().inspect(|_| read += 1);
        let same = Walk::default().same(count, a, other.iter(), &mut budget, stop);
        (same, read, budget.used())
    };
    let going = Stop::new();
    for grant in 0..16 {
        let read = grant as usize * BLOCK;
        assert_eq!(ask(&row, grant, &going), (None, read, grant + 1));
    }
    assert_eq!(ask(&row, 16, &going), (Some(true), count, 16));
    let (same, read, used) = ask(&early, 16, &going);
    assert_eq!((same, used), (Some(false), 2));
    assert!(read <= 2 * BLOCK);
    let stop = Stop::new();
    stop.set();
    assert_eq!(ask(&row, 16, &stop), (None, 0, 0));
}

/// A rim in many edges on one curve costs a little more than in one, and each copy of the curve
/// costs the reading of its knots and poles, whether the wall is cleared or not. A short grant
/// clears nothing that it can't pay, and a stop set before ends it with nothing paid.
#[test]
fn a_rim_in_many_edges_pays_for_each_copy_of_its_curve() {
    let (band, weights) = round();
    let values = 2 * 60 + 4;
    for low in [true, false] {
        for across in [[false; 2], [true; 2]] {
            let part = Part {
                wall: vec![
                    [1.01, -3.0],
                    [0.99, -2.0],
                    [1.0, if low { -1.0 } else { 0.5 }],
                    [1.0, 0.0],
                ],
                band: band.clone(),
                weights: weights.clone(),
                wave: 0.0,
                across,
            };
            let [one, shared, copied] = [(1, false), (96, false), (96, true)].map(|(n, copied)| {
                let (body, faces) = part.body_in(Stored {
                    pieces: n,
                    copied,
                    ..Stored::default()
                });
                let [wall, band] = faces.map(|f| body.face(f).unwrap());
                let ask = |mut budget: Budget, stop: &Stop| {
                    let kept = Cache::default();
                    let clear = decide(&body, wall, band, 2e-5, &mut budget, stop, &kept);
                    (clear.is_some(), budget.used())
                };
                let (clear, all) = ask(Budget::unlimited(), &Stop::new());
                assert_eq!(clear, low, "{n} {copied} {across:?}");
                for limit in (0..20).chain((0..all).step_by(97)).chain([all - 1]) {
                    // a trim's bound is first tried on a share of what is left (`gaps::compose`), so a
                    // little under the full price it can be cleared for less, without that trial
                    let (clear, used) = ask(Budget::new(limit), &Stop::new());
                    let near = all - limit <= BLOCK as u64 && used <= limit;
                    assert!(!clear || near, "{used} for {limit} of {all}");
                }
                let stop = Stop::new();
                stop.set();
                assert_eq!(ask(Budget::unlimited(), &stop), (false, 0));
                all
            });
            assert!(shared >= one);
            assert!(
                copied >= shared + 95 * values / BLOCK as u64,
                "{shared} {copied}"
            );
        }
    }
}

/// A wall's last trim meets its first at the first corner, however long it is: it is paid for
/// before its knots are walked there. A grant that ends short of its price, or a stop set
/// before, leaves it unread.
#[test]
fn a_long_last_trim_is_paid_for_before_the_first_corner() {
    let (band, weights) = round();
    let part = Part {
        wall: vec![[1.01, -3.0], [0.99, -2.0], [1.0, -1.0], [1.0, 0.0]],
        band,
        weights,
        wave: 0.01,
        across: [false; 2],
    };
    let poles = 32_769;
    let [plain, long] = [None, Some(poles)].map(|trim| {
        let (body, faces) = part.body_in(Stored {
            poles: Some(512),
            pieces: 1,
            copied: false,
            trim,
        });
        let [wall, band] = faces.map(|f| body.face(f).unwrap());
        let ask = |mut budget: Budget, stop: &Stop| {
            let kept = Cache::default();
            let clear = decide(&body, wall, band, 2e-5, &mut budget, stop, &kept);
            (clear.is_some(), budget.used())
        };
        let (clear, all) = ask(Budget::unlimited(), &Stop::new());
        assert!(clear);
        for limit in (0..all).step_by(37).chain([603, 604, all - 1]) {
            assert!(!ask(Budget::new(limit), &Stop::new()).0, "{limit} of {all}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(ask(Budget::unlimited(), &stop), (false, 0));

        let last = wall.uses().last().unwrap();
        let price = (3 * trim_reads(last)).div_ceil(BLOCK) as u64;
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = trim_boxes(last, true, &mut Walk::default(), &mut budget, stop);
            (got.is_some(), budget.used())
        };
        assert_eq!(read(price - 1, &Stop::new()), (false, price));
        assert_eq!(read(price, &Stop::new()), (true, price));
        assert_eq!(read(price, &stop), (false, 0));
        all
    });
    // the whole of the wall's trims, then this trim's ends and whole
    let reads = 13 * (2 * poles as u64 + 2);
    assert!(long >= plain + reads / BLOCK as u64 - 1, "{plain} {long}");
}

fn round() -> (Section, Option<Vec<f64>>) {
    (
        vec![[1.0, 0.0], [1.0, 0.8], [0.9, 0.8]],
        Some(vec![1.0, 0.75, 1.0]),
    )
}
fn strip() -> (Section, Option<Vec<f64>>) {
    (vec![[1.0, 0.0], [0.9, 0.8]], None)
}

#[test]
fn a_wall_under_its_band_is_cleared_however_the_nets_are_stored() {
    for (band, weights) in [round(), strip()] {
        for across in [[false; 2], [true, false], [false, true], [true; 2]] {
            for wave in [0.0, 0.05] {
                let part = Part {
                    wall: vec![[1.01, -3.0], [0.99, -2.0], [1.0, -1.0], [1.0, 0.0]],
                    band: band.clone(),
                    weights: weights.clone(),
                    wave,
                    across,
                };
                assert!(!part.crosses());
                assert!(part.cleared(), "{across:?} {wave} {weights:?}");
            }
        }
    }
}

/// The wall runs up beside the band and back through it to the rim, 0.03 to 0.6 mm from it: the
/// more the nearer the last poles are to the band.
#[test]
fn a_wall_that_comes_back_through_its_band_is_never_cleared() {
    let mut seen = 0;
    for (band, weights) in [round(), strip()] {
        for high in [0.05, 0.2, 0.5, 0.9, 1.4] {
            for out in [-0.12, -0.05, -0.01, 0.01, 0.04] {
                for low in [-2.0, -0.4] {
                    for wave in [0.0, 0.05] {
                        for across in [[false; 2], [true, false], [false, true]] {
                            let far = 1.0 - 1.5 * out;
                            let part = Part {
                                wall: vec![[1.0, -3.0], [far, low], [1.0 + out, high], [1.0, 0.0]],
                                band: band.clone(),
                                weights: weights.clone(),
                                wave,
                                across,
                            };
                            if part.crosses() {
                                seen += 1;
                                assert!(!part.cleared(), "{high} {out} {low} {wave} {weights:?}");
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(seen > 60, "{seen} walls cross their bands");
}

/// Where the rim passes as nowhere steep, no two of its points are: along flat rims, waves, single
/// steps and spirals, open and closed.
#[test]
fn a_rim_with_two_points_over_each_other_is_never_called_flat() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let allowed = 2e-5;
    let cone = Cone {
        axis: z.map(Ivl::from),
        allow: allowed,
        idx: 0,
    };
    let (mut flat, mut steep) = (0, 0);
    for turn in [1.0, 4.7, core::f64::consts::TAU, 12.0] {
        for kind in 0..4 {
            for by in [0.0, 1e-7, 1e-4, 0.01, 0.1, 0.4, 1.5] {
                let p: Vec<[f64; 3]> = (0..70)
                    .map(|i| {
                        let x = f64::from(i) / 69.0;
                        let (s, c) = fmath::sin_cos(turn * x);
                        let up = match kind {
                            0 => by * fmath::sin(25.0 * x),
                            1 => {
                                if i > 40 {
                                    by
                                } else {
                                    0.0
                                }
                            }
                            2 => by * x,
                            _ => {
                                if i == 33 {
                                    by
                                } else {
                                    0.0
                                }
                            }
                        };
                        [10.0 * c, 7.0 * s, up]
                    })
                    .collect();
                let passed = cone
                    .chain(
                        &p,
                        3,
                        allowed / 64.0,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .is_some();
                let curve = NurbsCurve::new(clamped(3, p.len()), p, None).unwrap();
                let curve = Curve::Nurbs(Arc::new(curve));
                let at: Vec<Vec3> = (0..=500)
                    .map(|i| curve.point(f64::from(i) / 500.0).to_vec())
                    .collect();
                let worst = at
                    .iter()
                    .enumerate()
                    .flat_map(|(i, &p)| at.iter().skip(i + 1).map(move |&q| q - p))
                    .map(|d| d.z.abs() - 0.25 * d.length())
                    .fold(f64::NEG_INFINITY, f64::max);
                if worst > allowed / 64.0 {
                    steep += 1;
                    assert!(!passed, "turn {turn} kind {kind} by {by}: {worst}");
                }
                flat += usize::from(passed);
            }
        }
    }
    assert!(flat > 30 && steep > 10, "{flat} flat, {steep} steep");
}
