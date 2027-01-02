// Written for solidcorex. Apache-2.0.
//! A conic chamfer where a round wall is cut at a slant (issue 5046): the wall's section square to
//! the edge changes from place to place, and the distances run along it at each of them, as those of
//! a straight chamfer do. One pair of offsets, worked out on the tangents at the edge's middle, took
//! off up to 44 percent too much. The volumes are worked out without the kernel.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::fmath::{atan2, cos, sin, tan};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::blend::{Rho, Section};

use crate::plan::as_nurbs;
use crate::sc::{block, cut, cylinder, edges_at, mm, vol, with_cx};

/// The wall's radius, about the y axis, and the body's length along it.
const R: f64 = 30.0;
const LONG: f64 = 20.0;

/// A round wall of radius 30 about the y axis, from y = 0 to 20, cut by the plane that falls by
/// `slant` degrees along y through z = 10 at y = 10.
#[derive(Debug, Clone, Copy)]
struct Cut {
    slant: f64,
    /// Whether the wall is a bore's, the solid outside it.
    bore: bool,
    /// Whether the solid above the plane is kept, not the one below.
    above: bool,
}

impl Cut {
    fn fall(self) -> f64 {
        tan(self.slant.to_radians())
    }

    /// The edge's point at `y`.
    fn edge(self, y: f64) -> Vec3 {
        let z = 10.0 - self.fall() * (y - 10.0);
        Vec3::new(sqrt(R * R - z * z), y, z)
    }

    fn body(self) -> Brep {
        let bar = cylinder([0.0; 3], [0.0, 1.0, 0.0], R, LONG);
        let round = if self.bore {
            cut(&block([-50.0, 0.0, -50.0], [100.0, LONG, 100.0]), &bar)
        } else {
            bar
        };
        // the slab on the side of the plane taken away
        let n = Vec3::new(0.0, self.fall(), 1.0) * if self.above { -1.0 } else { 1.0 };
        let n = n * (1.0 / n.length());
        let corner = Point3::new(-60.0, 10.0, 10.0) - n.cross(Vec3::X) * 90.0;
        let slab = Frame::new(corner, n, Vec3::X).unwrap();
        let slab = with_cx(|cx| scx_make::block(&slab, [120.0, 180.0, 120.0].map(mm), cx));
        cut(&round, &slab.unwrap().body)
    }

    /// The section at `y`: its two feet and where the walls' tangents there meet, between them.
    fn section(self, y: f64, by: By) -> [Vec3; 3] {
        if let By::Ball(r) = by {
            return self.ball(y, r);
        }
        let (e, m) = (self.edge(y), self.fall());
        let t = Vec3::new(e.z * m / e.x, 1.0, -m);
        let t = t * (1.0 / t.length());
        let n = Vec3::new(0.0, m, 1.0);
        let u = n.cross(t) * (1.0 / n.cross(t).length());
        // into the plane's face: to the bar's axis, or away from it
        let u = if (u.x > 0.0) == self.bore { u } else { -u };
        // the wall's section is the ellipse of the angles about the axis
        let at = |a: f64| {
            let (x, z) = (R * cos(a), R * sin(a));
            Vec3::new(x, (e.dot(t) - x * t.x - z * t.z) / t.y, z)
        };
        let way = |a: f64| {
            let (x, z) = (-R * sin(a), R * cos(a));
            Vec3::new(x, -(x * t.x + z * t.z) / t.y, z)
        };
        let from = atan2(e.z, e.x);
        let turn = if self.above { 1.0 } else { -1.0 };
        let (p, a) = match by {
            By::Feet([first, second]) => {
                let mut a = from + turn * second / R;
                for _ in 0..20 {
                    let long = turn * gauss(&|x| way(x).length(), [from, a], 8);
                    a -= turn * (long - second) / way(a).length();
                }
                (e + u * first, a)
            }
            By::Angle(first, angle) => {
                // the line leaves the plane's foot at the angle to the way back to the edge
                let p = e + u * first;
                let v = way(from) * turn;
                let v = v - u * v.dot(u);
                let across = v * (cos(angle) / v.length()) + u * sin(angle);
                let mut a = from + turn * first / R;
                for _ in 0..50 {
                    a -= (at(a) - p).dot(across) / way(a).dot(across);
                }
                (p, a)
            }
            By::Ball(_) => unreachable!(),
        };
        let (q, w) = (at(a), way(a) * turn);
        // p + s u = q + r w in the section's plane
        let side = t.cross(w);
        let s = (q - p).dot(side) / u.dot(side);
        [p, p + u * s, q]
    }

    /// The feet of the ball of radius `r` inside the solid on both walls, its centre at `y`.
    fn ball(self, y: f64, r: f64) -> [Vec3; 3] {
        let (m, side) = (self.fall(), if self.above { r } else { -r });
        let long = sqrt(1.0 + m * m);
        let n = Vec3::new(0.0, m, 1.0) * (1.0 / long);
        let z = 10.0 - m * (y - 10.0) + side * long;
        let off = if self.bore { R + r } else { R - r };
        let c = Vec3::new(sqrt(off * off - z * z), y, z);
        let p = c - n * side;
        let q = Vec3::new(c.x * R / off, y, c.z * R / off);
        let mid = p + q - c * 2.0;
        [p, c + mid * (2.0 * r * r / mid.dot(mid)), q]
    }

    /// What a blend `by`, `rho` its conic (`None`: straight), takes off: in each slice across the
    /// axis, the area between its line, the plane's and the wall's arc. Below 0 where it adds more.
    fn off(self, by: By, rho: Option<f64>) -> f64 {
        let on = |s: f64, t: f64| {
            let [p, apex, q] = self.section(s, by);
            let Some(rho) = rho else {
                return p + (q - p) * t;
            };
            let w = rho / (1.0 - rho);
            let b = [(1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t];
            (p * b[0] + apex * b[1] + q * b[2]) * (1.0 / (b[0] + b[1] + b[2]))
        };
        let slice = |y: f64| {
            // the blend's point `t` in the slice, by the secant rule
            let point = |t: f64| {
                let (mut a, mut b) = (y, y + 1e-3);
                let (mut fa, mut fb) = (on(a, t).y - y, on(b, t).y - y);
                for _ in 0..30 {
                    if (fb - fa).abs() < 1e-15 || fb.abs() < 1e-13 {
                        break;
                    }
                    let c = b - fb * (b - a) / (fb - fa);
                    (a, fa) = (b, fb);
                    (b, fb) = (c, on(c, t).y - y);
                }
                on(b, t)
            };
            let h = 1e-5;
            let line = gauss(
                &|t| {
                    let (c, lo, hi) = (point(t), point(t - h), point(t + h));
                    (c.x * (hi.z - lo.z) - c.z * (hi.x - lo.x)) / (2.0 * h)
                },
                [0.0, 1.0],
                8,
            );
            let (p, q, e) = (point(0.0), point(1.0), self.edge(y));
            let angle = |v: Vec3| atan2(v.z, v.x);
            let arc = R * R * (angle(e) - angle(q));
            0.5 * (line + arc + e.x * p.z - e.z * p.x)
        };
        // the way round from the plane by the wall to the edge
        let way = if self.bore == self.above { 1.0 } else { -1.0 };
        way * gauss(&slice, [0.0, LONG], 2)
    }
}

/// What is asked at the edge.
#[derive(Debug, Clone, Copy)]
enum By {
    /// A chamfer's distances along the plane and along the wall.
    Feet([f64; 2]),
    /// A chamfer's distance along the plane, and its angle to the plane.
    Angle(f64, f64),
    /// A round's radius.
    Ball(f64),
}

/// The integral of `f` over `[a, b]` by Gauss's rule of ten points on each of `n` parts.
fn gauss(f: &dyn Fn(f64) -> f64, [a, b]: [f64; 2], n: u32) -> f64 {
    const X: [(f64, f64); 5] = [
        (0.148_874_338_981_631_22, 0.295_524_224_714_752_87),
        (0.433_395_394_129_247_2, 0.269_266_719_309_996_35),
        (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
        (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
        (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
    ];
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let mid = a + h * (f64::from(i) + 0.5);
            let pair = |(x, w): &(f64, f64)| w * (f(mid - 0.5 * h * x) + f(mid + 0.5 * h * x));
            0.5 * h * X.iter().map(pair).sum::<f64>()
        })
        .sum()
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn ask(b: &Brep, c: Cut, by: By, rho: Option<f64>, along_wall: bool) -> BlendAsk {
    let e = c.edge(10.0);
    let edge = edges_at(b, &[[e.x, e.y, e.z]])[0];
    let [plane, wall] = walls(b, c);
    let size = match by {
        By::Feet([a, z]) if a == z => Size::Chamfer(Chamfer::Equal(mm(a))),
        By::Feet([a, z]) if along_wall => Size::Chamfer(Chamfer::Distances {
            first: mm(z),
            second: mm(a),
            along: wall,
        }),
        By::Feet([a, z]) => Size::Chamfer(Chamfer::Distances {
            first: mm(a),
            second: mm(z),
            along: plane,
        }),
        By::Angle(distance, angle) => Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(distance),
            angle,
            along: plane,
        }),
        By::Ball(r) => Size::Radius(mm(r)),
    };
    BlendAsk {
        edges: vec![edge],
        size,
        section: rho.map_or(Section::Chord, |r| Section::Conic(Rho::new(r).unwrap())),
    }
}

/// The plane's face and the round wall's beside the edge, whatever they are stored as.
fn walls(b: &Brep, c: Cut) -> [FaceId; 2] {
    let e = c.edge(10.0);
    // a point of the wall's own edge at y = 0, away from the plane
    let far = [0.0, 0.0, if c.above { R } else { -R }];
    let of = |p: [f64; 3]| -> Vec<FaceId> {
        let edge = edges_at(b, &[p])[0];
        let uses = b.edge(edge).unwrap().uses();
        uses.map(|u| u.face().id()).collect()
    };
    let (faces, end) = (of([e.x, e.y, e.z]), of(far));
    let wall = *faces.iter().find(|f| end.contains(f)).unwrap();
    [*faces.iter().find(|f| **f != wall).unwrap(), wall]
}

/// What is wrong with the blend, if anything: refused, not a clean solid, or not the volume by hand.
fn fault(b: &Brep, c: Cut, by: By, rho: f64, proofs: Proofs, along_wall: bool) -> Option<String> {
    let case = format!("{c:?} {by:?} rho {rho} {proofs:?} along the wall {along_wall}");
    let want = c.off(by, Some(rho));
    let asked = ask(b, c, by, Some(rho), along_wall);
    let got = match within(proofs, |cx| blend(b, &[asked], cx).map(|d| d.done.body)) {
        Ok(x) => x,
        Err(e) => return Some(format!("{case}: refused {e}")),
    };
    let report = within(proofs, |cx| {
        scx_check::check(&got, cx, Scope::Full).unwrap()
    });
    let off = vol(b) - vol(&got);
    let clean = report.is_clean() && report.class == Class::Solid;
    // a full conic turns sharply at its apex, and its volume is measured less closely: on a flat
    // cut, where the section is the same all along, by up to 8e-4 too
    let near = if rho > 0.9 { 1e-3 } else { 2e-4 };
    (!clean || got.faces().len() != b.faces().len() + 1 || (off - want).abs() > near)
        .then(|| format!("{case}: {off} for {want}, clean {clean}"))
}

fn none(faults: &[String]) {
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

const SHAPES: [(bool, bool); 4] = [(false, true), (false, false), (true, true), (true, false)];

/// Bars and bores, the solid above and below the plane, flat and slanted cuts, one distance and two, a
/// flat conic and, beside a hollow wall, a full one (it would pass out of a bulging wall). Issue 5046's row of 10 degrees and 6 at rho 0.5 took 127.75 for 97.61.
#[test]
fn a_conic_chamfer_on_a_slanted_cut_keeps_its_distances_all_along() {
    let mut faults = Vec::new();
    for (bore, above) in SHAPES {
        for slant in [0.0, 10.0, 30.0] {
            let c = Cut { slant, bore, above };
            let b = c.body();
            for ds in [[6.0, 6.0], [3.0, 5.0]] {
                let full = bore.then_some(0.95);
                for rho in [0.3, 0.5].into_iter().chain(full) {
                    faults.extend(fault(&b, c, By::Feet(ds), rho, Proofs::Sample, false));
                }
            }
        }
        let slant = 60.0;
        let c = Cut { slant, bore, above };
        let by = By::Feet([1.0, 1.0]);
        faults.extend(fault(&c.body(), c, by, 0.5, Proofs::Sample, false));
    }
    none(&faults);
}

/// Issue 5046's rows with the settings a caller has who sets none: the volume by hand. At rho 0.5 the
/// full check passes. At 0.001, all but straight, the conic bends at its feet by a radius of about
/// 1e-5 and less, and the check says of the ends' edges that they turn sharply there, which is so.
#[test]
fn the_reported_conic_chamfers_take_what_they_take_by_hand() {
    let mut faults = Vec::new();
    for (slant, d) in [
        (0.0, 6.0),
        (10.0, 1.0),
        (10.0, 3.0),
        (10.0, 6.0),
        (20.0, 4.0),
        (30.0, 6.0),
    ] {
        let (bore, above) = (false, true);
        let c = Cut { slant, bore, above };
        let (b, by) = (c.body(), By::Feet([d, d]));
        for rho in [0.001, 0.5] {
            let case = format!("{slant} degrees by {d}, rho {rho}");
            let asked = ask(&b, c, by, Some(rho), false);
            let got = match with_cx(|cx| blend(&b, &[asked], cx)) {
                Ok(x) => x.done.body,
                Err(e) => {
                    faults.push(format!("{case}: refused {e}"));
                    continue;
                }
            };
            let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
            let (off, want) = (vol(&b) - vol(&got), c.off(by, Some(rho)));
            let sound = report.class == Class::Solid && (rho < 0.1 || report.is_clean());
            if (off - want).abs() > 2e-4 || !sound {
                let found: String = format!("{report:?}").chars().take(600).collect();
                faults.push(format!("{case}: {off} for {want}, {found}"));
            }
        }
    }
    none(&faults);
}

/// Both proof modes, each wall a spline and both, the first distance named along either wall, and a
/// distance with an angle.
#[test]
fn a_conic_chamfer_on_a_slanted_cut_is_the_same_on_splines_in_both_modes() {
    let mut faults = Vec::new();
    for (bore, above) in SHAPES {
        let slant = 20.0;
        let c = Cut { slant, bore, above };
        let b = c.body();
        let [plane, wall] = walls(&b, c);
        let copies = [
            b.clone(),
            as_nurbs(&b, plane),
            as_nurbs(&b, wall),
            as_nurbs(&as_nurbs(&b, plane), wall),
        ];
        for (k, b) in copies.iter().enumerate() {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for (by, along_wall) in [
                    (By::Feet([3.0, 5.0]), false),
                    (By::Feet([3.0, 5.0]), true),
                    (By::Angle(3.0, 0.7), false),
                ] {
                    let found = fault(b, c, by, 0.5, proofs, along_wall);
                    faults.extend(found.map(|f| format!("copy {k}, {f}")));
                }
            }
        }
    }
    none(&faults);
}

/// A conic round by its radius stands on the ball's feet, at every place its own; it was right before.
#[test]
fn a_conic_round_on_a_slanted_cut_is_the_ball_s() {
    let mut faults = Vec::new();
    for (bore, above) in SHAPES {
        for slant in [10.0, 30.0] {
            let c = Cut { slant, bore, above };
            let b = c.body();
            for rho in [0.3, 0.5] {
                faults.extend(fault(&b, c, By::Ball(3.0), rho, Proofs::Sample, false));
            }
        }
    }
    none(&faults);
}

/// Two saved bodies of issue 5046's row (10 degrees, 6, rho 0.5) keep the shape they were saved with:
/// the one 0.13.0 wrote its one offset from both walls and the 127.745 they take off, the other its distances.
#[test]
fn a_saved_conic_chamfer_keeps_the_shape_it_was_saved_with() {
    let (bore, above) = (false, true);
    let slant = 10.0;
    let whole = vol(&Cut { slant, bore, above }.body());
    for (text, off) in [
        (
            include_str!("../../scx-record/tests/data/body_v42_conic_offsets.txt"),
            127.745,
        ),
        (
            include_str!("../../scx-record/tests/data/body_v43_held_conic.txt"),
            97.6126,
        ),
    ] {
        let doc = Document::default();
        let b = scx_record::read_text(text, &doc, scx_record::Limits::default()).unwrap();
        let took = whole - vol(&b);
        assert!((took - off).abs() < 2e-4, "{took} for {off}");
    }
}
