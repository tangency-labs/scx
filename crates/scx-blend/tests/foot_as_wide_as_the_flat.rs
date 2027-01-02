// Written for solidcorex. Apache-2.0.
//! The foot of a round boss exactly as wide as the flat between two rounded plate edges, or a hair
//! off: its round's contact on the plate runs off the flat onto the edges' rounds and back.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_base::error::ErrorKind;
use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;

use crate::sc::b5::{block, cut, edges_at, frame, p3, union, vol, with_settings};
use crate::sc::mm;

/// The part, in lengths of `scale`: a plate 60 x 80 x 20 with its top edges at x = 0 and x = 60
/// rounded by 5 where `rounds` says so, and a boss (or a bore) on it.
#[derive(Clone, Copy, Debug)]
struct Part {
    scale: f64,
    radius: f64,
    /// The axis's x where it meets the plate's top.
    x: f64,
    rounds: [bool; 2],
    /// How far the axis leans toward y, in degrees.
    lean: f64,
    /// A bore 12 deep in place of the boss.
    bore: bool,
    /// Where the wall's seam is, in degrees from x.
    seam: f64,
    /// Every face its spline copy.
    twin: bool,
    /// The boss stands on the top, and does not begin inside the plate.
    on_top: bool,
}

const AS_WIDE: Part = Part {
    scale: 1.0,
    radius: 25.0,
    x: 30.0,
    rounds: [true; 2],
    lean: 0.0,
    bore: false,
    seam: 0.0,
    twin: false,
    on_top: false,
};

impl Part {
    /// The wall's axis direction and the two square to it, the first along x.
    fn axes(&self) -> [[f64; 3]; 3] {
        let a = self.lean.to_radians();
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        [[0.0, s, c], [1.0, 0.0, 0.0], [0.0, c, -s]]
    }

    fn body(&self) -> Brep {
        let k = self.scale;
        let mut plate = block([0.0; 3], [60.0 * k, 80.0 * k, 20.0 * k]);
        let tops: Vec<_> = [0.0, 60.0]
            .into_iter()
            .zip(self.rounds)
            .filter(|r| r.1)
            .map(|(x, _)| p3(x * k, 40.0 * k, 20.0 * k))
            .collect();
        let edges = edges_at(&plate, &tops);
        plate = shaped(&plate, edges, 5.0 * k, Section::Circle, Proofs::Prove).unwrap();
        let [a, e1, e2] = self.axes();
        let from = if self.on_top { 0.0 } else { -12.0 };
        let base = [self.x, 40.0 + a[1] * from, 20.0 + a[2] * from].map(|c| c * k);
        let turn = self.seam.to_radians();
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        let toward = [0, 1, 2].map(|i| e1[i] * c + e2[i] * s);
        let f = frame(
            p3(base[0], base[1], base[2]),
            Vec3::new(a[0], a[1], a[2]),
            Vec3::new(toward[0], toward[1], toward[2]),
        );
        let wall = with_settings(&Settings::new(), |cx| {
            scx_make::cylinder(&f, mm(self.radius * k), mm((27.0) * k), cx)
        })
        .unwrap()
        .body;
        let made = if self.bore {
            cut(&plate, &wall)
        } else {
            union(&plate, &wall)
        };
        if self.twin {
            scx_bodyq::nurbs_twin(&made, &[]).unwrap().body
        } else {
            made
        }
    }

    /// The foot with its tangent chain, from the edge that passes nearest its point at +y.
    fn foot(&self, b: &Brep) -> Vec<EdgeId> {
        let [_, _, e2] = self.axes();
        // the top plane's point of the wall over x = self.x, toward +y
        let q = p3(
            self.x * self.scale,
            (40.0 + self.radius / e2[1]) * self.scale,
            20.0 * self.scale,
        );
        let off = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=2000)
                .map(|k| curve.point(interval.min() + interval.length() * f64::from(k) / 2000.0))
                .map(|p| p.distance(q))
                .fold(f64::INFINITY, f64::min),
            EdgeShape::Collapsed => f64::INFINITY,
        };
        let first = b
            .edges()
            .filter(|e| {
                let faces: Vec<_> = e.fins().map(|f| f.face).collect();
                faces.iter().any(|f| Some(f) != faces.first())
            })
            .map(|e| (off(&e), e.id()))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap()
            .1;
        let angles = ChainAngles {
            join: 2.0_f64.to_radians(),
            smooth: 0.5_f64.to_radians(),
            stop_where_creases_close: true,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        tangent_edge_chain(b, &[first], &[], angles, &mut budget, &stop)
            .unwrap()
            .edges
    }

    /// The volume between the ball of `r` rolled round the foot (or its chord) and the two walls,
    /// by an integral along the path of the ball's centre. No kernel is asked.
    fn between(&self, r: f64, chord: bool) -> f64 {
        let reach = self.radius + r;
        let side = if self.bore { -1.0 } else { 1.0 };
        let mut cuts = vec![0.0, std::f64::consts::PI];
        for (x, there) in [(5.0, self.rounds[0]), (55.0, self.rounds[1])] {
            let c = (x - self.x) / reach;
            if there && c.abs() < 1.0 {
                cuts.push(fmath::acos(c));
            }
        }
        cuts.sort_by(f64::total_cmp);
        let mut sum = 0.0;
        for w in cuts.windows(2).filter(|w| w[1] - w[0] > 1e-12) {
            let mid = self.x + reach * fmath::cos(0.5 * (w[0] + w[1]));
            let under = if self.rounds[0] && mid < 5.0 {
                Under::Round(5.0)
            } else if self.rounds[1] && mid > 55.0 {
                Under::Round(55.0)
            } else {
                Under::Flat
            };
            for sign in [1.0, -1.0] {
                sum += gauss(w[0], w[1], 60, |t| {
                    self.section(sign * t, under, r, side, chord)
                });
            }
        }
        sum * fmath::powi(self.scale, 3)
    }

    /// The ball's centre at `t` round the wall, and the unit vectors away from the wall and the plate.
    fn centre(&self, t: f64, under: Under, r: f64, side: f64) -> [[f64; 3]; 3] {
        let [a, e1, e2] = self.axes();
        let out = add(scale(e1, fmath::cos(t)), scale(e2, fmath::sin(t)));
        let c0 = add([self.x, 40.0, 20.0], scale(out, self.radius + r));
        // c0 + h a at `side r` over the plate
        let height = match under {
            Under::Flat => side * r + 20.0,
            Under::Round(x) => {
                let far = 5.0 + side * r;
                15.0 + (far * far - fmath::powi(c0[0] - x, 2)).max(0.0).sqrt()
            }
        };
        let c = add(c0, scale(a, (height - c0[2]) / a[2]));
        let up = match under {
            Under::Flat => [0.0, 0.0, 1.0],
            Under::Round(x) => unit([c[0] - x, 0.0, c[2] - 15.0]),
        };
        [c, out, up]
    }

    /// `dV / dt` of the round at `t`.
    fn section(&self, t: f64, under: Under, r: f64, side: f64, chord: bool) -> f64 {
        let along = |t: f64| {
            let [_, out, up] = self.centre(t, under, r, side);
            let d = unit(cross(out, up));
            // run the way t grows
            let [a, e1, e2] = self.axes();
            let _ = a;
            let grow = add(scale(e1, -fmath::sin(t)), scale(e2, fmath::cos(t)));
            let g = dot(d, grow);
            (scale(d, g.signum()), g.abs())
        };
        let (_, g) = along(t);
        let ds = (self.radius + r) / g;
        let h = 1e-4;
        let bend = scale(sub(along(t + h).0, along(t - h).0), 1.0 / (2.0 * h * ds));
        let [c, out, up] = self.centre(t, under, r, side);
        let (n1, n2) = (scale(out, -1.0), scale(up, -side));
        let m = unit(sub(n2, scale(n1, dot(n1, n2))));
        let all = fmath::acos(dot(n1, n2).clamp(-1.0, 1.0));
        let ray = |p: f64| add(scale(n1, fmath::cos(p)), scale(m, fmath::sin(p)));
        let (mut lo, mut hi) = (0.0, all);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if self.wall_along(c, ray(mid)) < self.plate_along(c, ray(mid)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let slice = |p: f64| {
            let u = ray(p);
            let far = self.wall_along(c, u).min(self.plate_along(c, u));
            let near = if chord {
                r * fmath::cos(0.5 * all) / fmath::cos(p - 0.5 * all)
            } else {
                r
            };
            let k = dot(bend, u);
            let upto = |t: f64| t * t / 2.0 - k * t * t * t / 3.0;
            upto(far) - upto(near)
        };
        ds * (gauss(0.0, lo, 8, slice) + gauss(lo, all, 8, slice))
    }

    /// How far `c` is from the wall along the unit `u`.
    fn wall_along(&self, c: [f64; 3], u: [f64; 3]) -> f64 {
        let [a, ..] = self.axes();
        let d = sub(c, [self.x, 40.0, 20.0]);
        let (d, v) = (sub(d, scale(a, dot(a, d))), sub(u, scale(a, dot(a, u))));
        first_root(dot(v, v), dot(d, v), dot(d, d) - self.radius * self.radius)
    }

    fn plate_along(&self, c: [f64; 3], u: [f64; 3]) -> f64 {
        let mut best = f64::INFINITY;
        let t = (20.0 - c[2]) / u[2];
        let x = c[0] + t * u[0];
        if t > 0.0 && (x >= 5.0 || !self.rounds[0]) && (x <= 55.0 || !self.rounds[1]) {
            best = t;
        }
        for (x0, there, way) in [(5.0, self.rounds[0], -1.0), (55.0, self.rounds[1], 1.0)] {
            let (dx, dz) = (c[0] - x0, c[2] - 15.0);
            let (a, b) = (u[0] * u[0] + u[2] * u[2], dx * u[0] + dz * u[2]);
            let t = first_root(a, b, dx * dx + dz * dz - 25.0);
            if there && way * (dx + t * u[0]) >= 0.0 && dz + t * u[2] >= 0.0 {
                best = best.min(t);
            }
        }
        best
    }
}

/// What the ball rolls on: the plate's flat top, or the round about the line at this x.
#[derive(Clone, Copy)]
enum Under {
    Flat,
    Round(f64),
}

/// The least root over 0 of `a t^2 + 2 b t + c`.
fn first_root(a: f64, b: f64, c: f64) -> f64 {
    let d = b * b - a * c;
    if d < 0.0 {
        return f64::INFINITY;
    }
    let q = d.sqrt();
    [(-b - q) / a, (-b + q) / a]
        .into_iter()
        .find(|t| *t > 0.0)
        .unwrap_or(f64::INFINITY)
}

/// Gauss-Legendre with 5 points on each of `n` parts.
fn gauss(a: f64, b: f64, n: u32, f: impl Fn(f64) -> f64) -> f64 {
    const AT: [(f64, f64); 3] = [
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    let h = 0.5 * (b - a) / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let mid = a + h * f64::from(2 * i + 1);
        sum += AT[0].1 * f(mid);
        for (x, w) in &AT[1..] {
            sum += w * (f(mid - h * x) + f(mid + h * x));
        }
    }
    sum * h
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|i| a[i] + b[i])
}

fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    a.map(|c| c * k)
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    add(a, scale(b, -1.0))
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    scale(a, 1.0 / dot(a, a).sqrt())
}

fn shaped(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    section: Section,
    proofs: Proofs,
) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section,
    };
    with_settings(&Settings::new().with_proofs(proofs), |cx| {
        blend(b, &[ask], cx)
    })
    .map(|m| m.done.body)
}

/// How far a volume may be off: the blend's faces lie within the kernel's resolution of the ball's
/// path, so by that over the faces' area at most.
fn slack(part: &Part, r: f64) -> f64 {
    let area = std::f64::consts::PI * (part.radius + r) * std::f64::consts::PI * r;
    1e-5 * area * part.scale * part.scale
}

/// The foot of `part` rounded by each of `rounds`, and cut flat too, in both proof modes: the volume is
/// [`Part::between`]'s and the full check is clean.
fn built(case: &str, part: Part, rounds: &[f64]) {
    let b = part.body();
    let foot = part.foot(&b);
    let was = vol(&b);
    for &r in rounds {
        for section in [Section::Circle, Section::Chord] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let name = format!("{case}, r {r}, {section:?}, {proofs:?}");
                let made = shaped(&b, foot.clone(), r * part.scale, section, proofs)
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                let report = with_settings(&Settings::new(), |cx| {
                    scx_check::check(&made, cx, Scope::Full)
                })
                .unwrap();
                assert!(report.is_clean(), "{name}: {report:?}");
                let (got, want) = (
                    (vol(&made) - was).abs(),
                    part.between(r, section == Section::Chord),
                );
                assert!(
                    (got - want).abs() <= slack(&part, r),
                    "{name}: {got} is not {want}"
                );
            }
        }
    }
}

/// The added volumes of the part asked for, worked out before.
#[test]
fn the_integral_gives_the_volumes_worked_out_by_hand() {
    for (r, want) in [(1.0, 33.171), (2.0, 129.455_134), (4.0, 493.699)] {
        let got = AS_WIDE.between(r, false);
        assert!((got - want).abs() < 6e-4, "r {r}: {got}");
    }
}

#[test]
fn a_foot_as_wide_as_the_flat_is_rounded() {
    built("as wide", AS_WIDE, &[1.0, 2.0, 4.0]);
    built(
        "on the top",
        Part {
            on_top: true,
            ..AS_WIDE
        },
        &[2.0],
    );
    for scale in [0.1, 10.0] {
        built(&format!("scale {scale}"), Part { scale, ..AS_WIDE }, &[2.0]);
    }
}

/// A hair narrower or wider than the flat is no other case.
#[test]
fn a_foot_a_hair_off_the_flat_s_width_is_rounded() {
    for d in [1e-3, 1e-5, 1e-6] {
        for off in [-d, d] {
            built(
                &format!("radius {off:+e}"),
                Part {
                    radius: 25.0 + off,
                    ..AS_WIDE
                },
                &[2.0],
            );
        }
    }
}

/// Only one side touches, or passes by a hair.
#[test]
fn a_foot_beside_one_rounded_edge_is_rounded() {
    for off in [-1e-3, -1e-6, 0.0, 1e-6, 1e-3] {
        let part = Part {
            x: 30.0 + off,
            rounds: [true, false],
            ..AS_WIDE
        };
        built(&format!("one side {off:+e}"), part, &[2.0]);
    }
}

/// The wall's seam may stand where the foot touches the rounded edge, a hair beside that, or anywhere.
#[test]
fn the_seam_s_place_does_not_matter() {
    for seam in SEAMS {
        built(&format!("seam {seam}"), Part { seam, ..AS_WIDE }, &[2.0]);
    }
    for seam in [0.0, 45.0, 90.0] {
        let one = Part {
            seam,
            rounds: [true, false],
            ..AS_WIDE
        };
        built(&format!("one side, seam {seam}"), one, &[2.0]);
    }
}

#[test]
fn a_bore_as_wide_as_the_flat_is_rounded() {
    for seam in [0.0, 1.0, 45.0, 180.0] {
        let bore = Part {
            seam,
            bore: true,
            ..AS_WIDE
        };
        built(&format!("bore, seam {seam}"), bore, &[2.0]);
    }
}

#[test]
fn a_leaning_boss_as_wide_as_the_flat_is_rounded() {
    for seam in [0.0, 1.0, 45.0, 180.0] {
        let leans = Part {
            seam,
            lean: 10.0,
            ..AS_WIDE
        };
        built(&format!("leaning, seam {seam}"), leans, &[2.0]);
    }
}

/// The same part with every face a spline surface.
#[test]
fn the_spline_copies_are_rounded_too() {
    for seam in [0.0, 1e-3, 45.0, 180.0] {
        let twin = Part {
            seam,
            twin: true,
            ..AS_WIDE
        };
        built(&format!("copy, seam {seam}"), twin, &[2.0]);
    }
}

#[test]
fn the_spline_copies_beside_one_rounded_edge_are_rounded_too() {
    for seam in [0.0, 1e-3, 45.0] {
        let one = Part {
            seam,
            twin: true,
            rounds: [true, false],
            ..AS_WIDE
        };
        built(&format!("copy, one side, seam {seam}"), one, &[2.0]);
    }
}

/// On the work the round reports it is made again; on a part of it it ends for want of work, or says
/// that the blends cut were not all read, and a stop ends it.
#[test]
fn a_short_grant_and_a_stop_end_the_foot_s_round() {
    for part in [
        AS_WIDE,
        Part {
            twin: true,
            ..AS_WIDE
        },
    ] {
        let b = part.body();
        let ask = [BlendAsk {
            edges: part.foot(&b),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        }];
        let with = |grant: u64| {
            let short = Settings::new().with_budget(grant);
            with_settings(&short, |cx| blend(&b, &ask, cx))
        };
        let work = with_settings(&Settings::new(), |cx| blend(&b, &ask, cx))
            .unwrap()
            .done
            .report
            .work;
        assert!(with(work).is_ok());
        // and a little under it, where the blend has little left to read
        let under = (1..=20).map(|k| work - 10 * k).filter(|_| !part.twin);
        for grant in (0..16).map(|k| work * k / 16).chain(under) {
            match with(grant) {
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}"),
                Ok(m) => assert!(
                    (m.done.report.warnings.iter()).any(|w| w.kind == WarningKind::BlendCutsUnread),
                    "{grant} of {work}"
                ),
            }
        }
        let stop = Stop::new();
        stop.set();
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        assert_eq!(
            blend(&b, &ask, &mut cx).unwrap_err().kind(),
            ErrorKind::Cancelled
        );
    }
}

/// Degrees from the touch at +x, where the boss's seam stands.
const SEAMS: [f64; 6] = [0.0, 1e-3, 1.0, 45.0, 90.0, 180.0];
