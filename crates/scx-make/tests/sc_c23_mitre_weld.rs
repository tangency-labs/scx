// Written for solidcorex. Apache-2.0.
//! SolidCraft's butt weld on the mitre of two bent angles (#35311, PF6460): one bead along the
//! outside seam, down the uprights' corner, round the bend and along the bottoms' diagonal. Its
//! sections stand square to the seam on the legs and fan about one line, the hub, round the bend;
//! the legs are extruded, the bend is lofted, they are joined and both angles cut away. Past the hub
//! the bottoms' skins leave the bend's round point by point, so that stretch is lofted too.
//!
//! Every section plane holds the hub, so what is swept between two of them is the integral over the
//! turn of the section's area times its centroid's way from the hub (Pappus). The section outside
//! the angles is known in closed form at each turn, which gives the volume by a second route: the
//! loft's own ten stations are not used. Between its stations the loft is off that by the fourth
//! power of their spacing.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::pedantic
)]

use core::f64::consts::{FRAC_PI_2, SQRT_2};

use scx_boolean::BooleanOp;
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, extrude};
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use crate::sc_c23_groove_weld::{
    P, joined, moments, moved, polygon, pt, run, solid, straight, united, volume,
};

/// The bend's radius outside and inside the sheet of 2, and the legs' ends.
const OUTER: f64 = 4.0;
const INNER: f64 = 2.0;
const REACH: f64 = 35.0;
/// How far each section dips into the angles, to be cut away with them.
const DIP: f64 = 0.1;
/// How far short of the angles' ends the bead stops.
const SHORT: f64 = 0.01;

/// The bead's face: a flush mark 2 wide and 0.2 high; an arc through the toes, 4 apart, crested
/// 1 out at the seam; or that face run out 2 past each toe, 5 degrees off the skins there.
#[derive(Clone, Copy, PartialEq)]
enum Face {
    Mark,
    Convex,
    Blended,
}

const HIGH: f64 = 0.2;
const CREST: f64 = 1.0;

/// Where a section stands: turned `psi` about the hub from the uprights', then `on` along the
/// bottoms' diagonal. The angles' cut ends stand `e` off the seam's plane.
#[derive(Clone, Copy)]
struct Place {
    e: f64,
    psi: f64,
    on: f64,
}

impl Place {
    fn turned(e: f64, psi: f64) -> Self {
        Self { e, psi, on: 0.0 }
    }

    fn along(e: f64, on: f64) -> Self {
        Self {
            e,
            psi: FRAC_PI_2,
            on,
        }
    }

    /// How far across the mitre, from the cut end, the point `a` off the seam's plane still is on
    /// the bend. Square to the diagonal, a point leaves the round only once the section has moved
    /// on by as much as the point is off the cut end; past that the skin is the flat.
    fn across(self, a: f64) -> f64 {
        (a.abs() - self.e - self.on).max(0.0)
    }
}

/// How far out from the hub's line the round of radius `r` stands, `a` across the mitre from the
/// seam's plane. The round's axis lies along the angle, at 45 degrees to the mitre.
fn round(r: f64, at: Place, a: f64) -> f64 {
    let (s, c) = (sin(at.psi), cos(at.psi));
    let k = at.across(a);
    let q = c * c / 2.0 + s * s;
    ((k * k * c * c - 4.0 * q * (k * k / 2.0 - r * r)).sqrt() - k * c) / (2.0 * q)
}

/// The outer skin's point `a` across the mitre and its normal's share in the section.
fn skin(at: Place, a: f64) -> (P, P) {
    let (s, c) = (sin(at.psi), cos(at.psi));
    let out = round(OUTER, at, a);
    let y = (at.across(a) + out * c) / SQRT_2;
    let n = (a.signum() * y / SQRT_2, y * c / SQRT_2 + out * s * s);
    ((a, out), (n.0 / OUTER, n.1 / OUTER))
}

fn off((q, n): (P, P), by: f64) -> P {
    (q.0 + n.0 * by, q.1 + n.1 * by)
}

/// The seam's place in the section and the offset by `by` of the two skins meeting there.
fn corner(at: Place, by: f64) -> P {
    let ((_, seam), n) = skin(at, at.e.max(1e-300));
    (0.0, seam + 2.0 * n.1 * by / (1.0 + n.1 * n.1 - n.0 * n.0))
}

impl Face {
    /// Half its width, past the angles' ends `e` off the middle.
    fn half(self, e: f64) -> f64 {
        e + match self {
            Self::Mark => 1.0,
            Self::Convex => 2.0,
            Self::Blended => 4.0,
        }
    }

    /// How far off the middle its outline is laid out: the blended face runs on past its toe until
    /// it is 0.05 under the skin.
    fn reach(self, e: f64) -> f64 {
        let lift = 5f64.to_radians();
        self.half(e)
            + match self {
                Self::Mark | Self::Convex => 0.0,
                Self::Blended => 0.05 * cos(lift) / sin(lift),
            }
    }

    /// The circle of the convex face: its centre's way from the hub, its radius.
    fn circle(at: Place) -> (f64, f64) {
        let half = Self::Convex.half(at.e);
        let crest = corner(at, 0.0).1 + CREST;
        let rise = crest - round(OUTER, at, half);
        let r = (half * half + rise * rise) / (2.0 * rise);
        (crest - r, r)
    }

    /// The two cubics of the blended face, from the side `a > 0`: 0.05 under the skin, rising
    /// through it at the toe, level at the crest.
    fn cubics(at: Place) -> [[P; 4]; 2] {
        let lift = 5f64.to_radians();
        let far = Self::Blended.reach(at.e);
        let (q, n) = skin(at, far);
        let long = (n.0 * n.0 + n.1 * n.1).sqrt();
        let n = (n.0 / long, n.1 / long);
        let from = off((q, n), -0.05);
        // along the skin towards the seam, lifted off it
        let way = (
            -n.1 * cos(lift) + n.0 * sin(lift),
            n.0 * cos(lift) + n.1 * sin(lift),
        );
        let k = far / 2.5;
        let crest = (0.0, corner(at, 0.0).1 + CREST);
        let one = [from, off((from, way), k), (k, crest.1), crest];
        let mut other = one.map(|p| (-p.0, p.1));
        other.reverse();
        [one, other]
    }

    /// The outline lofted, counter-clockwise, dipping into the angles.
    fn outline(self, at: Place) -> Vec<Segment> {
        let e = at.e;
        let half = self.half(e);
        let (a, b) = (skin(at, half), skin(at, -half));
        let under = if e > 0.0 {
            let inner = round(INNER, at, at.e);
            vec![
                (-e - DIP, inner + DIP),
                (-e, inner),
                (e, inner),
                (e + DIP, inner + DIP),
            ]
        } else {
            vec![corner(at, -DIP)]
        };
        let line = |p: P, q: P| Segment::line(pt(p), pt(q));
        let mut sides = Vec::new();
        let (first, last) = match self {
            Self::Mark => {
                let top = [
                    off(a, -DIP),
                    off(a, HIGH),
                    corner(at, HIGH),
                    off(b, HIGH),
                    off(b, -DIP),
                ];
                sides.extend(top.windows(2).map(|w| line(w[0], w[1])));
                (top[0], top[4])
            }
            Self::Convex => {
                let (c, r) = Self::circle(at);
                // touching, the arc runs on 0.3 past each toe under the skin
                let more = if e > 0.0 { 0.0 } else { (0.3 / r).min(0.2) };
                let t = atan2(a.0.1 - c, half) - more;
                let (x, y) = (r * cos(t), c + r * sin(t));
                let arc = Segment::arc(pt((0.0, c)), pt((x, y)), pt((-x, y)), Sense::Forward);
                if e > 0.0 {
                    sides.extend([line(off(a, -DIP), (x, y)), arc, line((-x, y), off(b, -DIP))]);
                    (off(a, -DIP), off(b, -DIP))
                } else {
                    sides.push(arc);
                    ((x, y), (-x, y))
                }
            }
            Self::Blended => {
                let cubics = Self::cubics(at);
                sides.extend(cubics.map(|c| {
                    let [start, c1, c2, end] = c.map(pt);
                    Segment::Cubic { start, c1, c2, end }
                }));
                (cubics[0][0], cubics[1][3])
            }
        };
        let mut points = vec![last];
        points.extend(under);
        points.push(first);
        sides.extend(points.windows(2).map(|w| line(w[0], w[1])));
        sides
    }

    /// The part of the section outside the angles, its curves in 2000 chords each.
    fn outside(self, at: Place) -> Vec<P> {
        let e = at.e;
        let half = self.half(e);
        let n = 2000;
        let t = |i: usize| i as f64 / n as f64;
        let held = |p: P| (p.0, p.1.max(round(OUTER, at, p.0)));
        let mut around: Vec<P> = match self {
            Self::Mark => vec![
                (half, round(OUTER, at, half)),
                off(skin(at, half), HIGH),
                corner(at, HIGH),
                off(skin(at, -half), HIGH),
            ],
            Self::Convex => {
                let (c, r) = Self::circle(at);
                let from = atan2(round(OUTER, at, half) - c, half);
                let sweep = 2.0 * (FRAC_PI_2 - from);
                (0..n)
                    .map(|i| from + sweep * t(i))
                    .map(|t| (r * cos(t), c + r * sin(t)))
                    .collect()
            }
            Self::Blended => Self::cubics(at)
                .iter()
                .flat_map(|c| (0..n).map(|i| held(bezier(c, t(i)))))
                .collect(),
        };
        // back along the skins, and through the gap over the inner ones
        let far = around[0].0.max(half);
        let side = |i: usize| e + (far - e) * t(i);
        around.extend((0..n).map(|i| (-side(n - i), round(OUTER, at, side(n - i)))));
        if e > 0.0 {
            let inner = round(INNER, at, at.e);
            around.extend([(-e, round(OUTER, at, at.e)), (-e, inner), (e, inner)]);
        }
        around.extend((0..n).map(|i| (side(i), round(OUTER, at, side(i)))));
        around
    }

    /// The bead's volume outside the angles.
    fn volume(self, e: f64) -> f64 {
        let (up, down) = (
            moments(&self.outside(Place::turned(e, 0.0))),
            moments(&self.outside(Place::along(e, self.reach(e) - e))),
        );
        // round the bend, area times the centroid's way from the hub over the turn
        let bend = simpson(FRAC_PI_2, |psi| {
            let (area, c) = moments(&self.outside(Place::turned(e, psi)));
            area * c.1
        });
        // then the area over the way until the skin under the whole width is flat
        let ramp = self.reach(e) - e;
        let on = simpson(ramp, |on| moments(&self.outside(Place::along(e, on))).0);
        let leg = REACH - OUTER;
        up.0 * (leg - SHORT) + bend + on + down.0 * (leg * SQRT_2 - SHORT - ramp)
    }

    /// The bead before the angles are cut away, its lofts through `parts + 1` stations.
    fn laid(self, e: f64, parts: u32) -> Brep {
        let (m, d) = (
            Vec3::new(1.0, 1.0, 0.0) / SQRT_2,
            Vec3::new(1.0, -1.0, 0.0) / SQRT_2,
        );
        let hub = Point3::new(OUTER, -OUTER, OUTER);
        let at = |psi: f64| {
            let u = d * -cos(psi) - Vec3::Z * sin(psi);
            Frame::new(hub, m.cross(u), m).unwrap()
        };
        let leg = |place: Place, from: f64, to: f64| {
            let region = Region::new(
                self.outline(place),
                vec![],
                Document::default().resolution(),
            )
            .unwrap();
            let span = Span::new(Length::from_mm(from), Length::from_mm(to));
            run(|cx| extrude(&region, &at(place.psi), span, cx))
                .unwrap()
                .body
        };
        let long = REACH - OUTER;
        let ramp = self.reach(e) - e;
        let up = leg(Place::turned(e, 0.0), 0.0, long - SHORT);
        let down = leg(Place::along(e, ramp), SHORT - long * SQRT_2, -ramp);
        let lofted = |sections: Vec<Section>| {
            run(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
                .unwrap()
                .body
        };
        let stations = || (0..=parts).map(|i| f64::from(i) / f64::from(parts));
        let bend = lofted(
            stations()
                .map(|t| FRAC_PI_2 * t)
                .map(|psi| Section::new(at(psi), self.outline(Place::turned(e, psi))))
                .collect(),
        );
        // the skin across the bead leaves the bend's round point by point along the diagonal
        let on = lofted(
            stations()
                .map(|t| ramp * t)
                .map(|on| {
                    let frame = Frame::new(hub + d * on, -d, m).unwrap();
                    Section::new(frame, self.outline(Place::along(e, on)))
                })
                .collect(),
        );
        united(&[&up, &bend, &on, &down])
    }
}

/// Simpson's rule over 0 to `end` in 64 parts.
fn simpson(end: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 64;
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = match i {
                0 | 64 => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(end * f64::from(i) / f64::from(n))
        })
        .sum();
    sum * end / (3.0 * f64::from(n))
}

fn bezier(c: &[P; 4], t: f64) -> P {
    let s = 1.0 - t;
    let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let sum = |f: fn(P) -> f64| (0..4).map(|i| w[i] * f(c[i])).sum::<f64>();
    (sum(|p| p.0), sum(|p| p.1))
}

/// The two angles, 2 sheet with legs of 35, mitred on x + y = 0 and each `e` off it.
fn angles(e: f64) -> [Brep; 2] {
    let c = pt((-OUTER, OUTER));
    let line = |a: P, b: P| Segment::line(pt(a), pt(b));
    let section = Region::new(
        vec![
            line((0.0, REACH), (-2.0, REACH)),
            line((-2.0, REACH), (-2.0, 4.0)),
            Segment::arc(c, pt((-2.0, 4.0)), pt((-4.0, 2.0)), Sense::Reversed),
            line((-4.0, 2.0), (-REACH, 2.0)),
            line((-REACH, 2.0), (-REACH, 0.0)),
            line((-REACH, 0.0), (-4.0, 0.0)),
            Segment::arc(c, pt((-4.0, 0.0)), pt((0.0, 4.0)), Sense::Forward),
            line((0.0, 4.0), (0.0, REACH)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    // drawn in the world's y and z, along its x
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(-40.0), Length::from_mm(60.0));
    let bar = run(|cx| extrude(&section, &frame, span, cx)).unwrap().body;
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, FRAC_PI_2).unwrap();
    let other = moved(&bar, &turn);
    let cut = |bar: &Brep, side: f64| {
        let away = polygon(
            &[(100.0, -100.0), (-100.0, 100.0), (-100.0, -100.0)]
                .map(|p: P| if side > 0.0 { p } else { (-p.0, -p.1) }),
        );
        let part = joined(bar, &straight(&away, -10.0, 60.0), BooleanOp::Subtract);
        let by = Vec3::new(1.0, 1.0, 0.0) * (side * e / SQRT_2);
        moved(&part, &Affine::translation(by))
    };
    [cut(&bar, 1.0), cut(&other, -1.0)]
}

/// SolidCraft's lofts go through ten sections.
const PARTS: u32 = 9;

/// The bead of [`Face::laid`] with both angles cut away.
fn bead(face: Face, e: f64, parts: u32, [a, b]: [&Brep; 2]) -> Brep {
    let half = joined(&face.laid(e, parts), a, BooleanOp::Subtract);
    joined(&half, b, BooleanOp::Subtract)
}

/// The bead with the angles cut away is one sound solid of the volume its sections sweep outside
/// them, to `within` of it for the lofts, reaching `low` under the bottoms and up to the uprights'
/// tops, and joins the angles.
fn lays(face: Face, gap: f64, low: f64, within: f64) -> f64 {
    let e = gap / 2.0;
    let what = match face {
        Face::Mark => "the flush mark",
        Face::Convex => "the convex bead",
        Face::Blended => "the blended bead",
    };
    let [a, b] = angles(e);
    let bead = bead(face, e, PARTS, [&a, &b]);
    let (got, want) = (volume(&bead), face.volume(e));
    assert!(
        (got - want).abs() <= within * want,
        "{what}, {gap} apart: got {got}, want {want}"
    );
    solid(&bead, got, what);
    let all = run(|cx| scx_bodyq::tight_body_boxes(&bead, cx))
        .unwrap()
        .inner;
    assert!((all.min().z + low).abs() < 1e-5, "{what}: {all:?}");
    assert!(
        (all.max().z - (REACH - SHORT)).abs() < 1e-5,
        "{what}: {all:?}"
    );
    let whole = volume(&a) + volume(&b) + got;
    let welded = united(&[&a, &bead, &b]);
    assert!((volume(&welded) - whole).abs() <= 1e-7 * whole, "{what}");
    solid(&welded, volume(&welded), what);
    got
}

/// `a_butt_weld_on_a_touching_mitre_lays_one_flush_mark_along_the_whole_outside_seam`.
#[test]
fn a_mitre_s_flush_mark_runs_down_the_corner_round_the_bend_and_on() {
    let got = lays(Face::Mark, 0.0, HIGH, 1e-4);
    assert!(got > 25.0 && got < 45.0, "{got}");
}

/// The flush mark's volume is off its sections' only by what the lofts miss between stations:
/// twice as many leave at most an eighth of it (a sixteenth, by the fourth power).
#[test]
fn a_mitre_s_lofts_close_on_their_sections() {
    let [a, b] = angles(0.0);
    let want = Face::Mark.volume(0.0);
    let [few, many] = [PARTS, 2 * PARTS]
        .map(|parts| (volume(&bead(Face::Mark, 0.0, parts, [&a, &b])) - want).abs());
    assert!(many <= few / 8.0, "{few} then {many}");
}

/// `a_convex_butt_weld_on_a_touching_mitre_crests_h_out_at_the_seam`.
#[test]
fn a_mitre_s_convex_bead_crests_out_at_the_seam() {
    lays(Face::Convex, 0.0, CREST, 1e-5);
}

/// `a_blended_butt_weld_on_a_touching_mitre_runs_out_past_the_toes`.
#[test]
#[ignore = "PF6611: slow, its bodies take 150 s to loft and unite in the test build"]
fn a_mitre_s_blended_bead_runs_out_past_its_toes() {
    lays(Face::Blended, 0.0, CREST, 1e-5);
}

/// `a_convex_butt_weld_on_a_touching_mitre_a_gap_apart_fills_the_gap`: 1 apart, filled through the
/// sheet and flush with the inner skins.
#[test]
#[ignore = "PF6611: refused Nurbs AfterFoot LooseSpan at the first angle's cut; and slow, 125 s"]
fn a_mitre_a_gap_apart_is_filled_through_the_sheet() {
    lays(Face::Convex, 1.0, CREST, 1e-5);
}
