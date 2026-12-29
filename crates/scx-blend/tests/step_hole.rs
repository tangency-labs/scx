// Written for solidcorex. Apache-2.0.
//! A round that rolls on over the face beside its edge onto an earlier round, with a hole in that
//! round (rows `PF11545`, `PF11546`): the hole stays open, as if it were drilled after the round.
//! Every volume is the section's height summed over the part, less the holes' columns.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};
use scx_surface::blend::Section;

use crate::sc::b5::moved;
use crate::sc::{block, circle, cut, cylinder, extrude_in, frame, mm, p2, union, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const KEEP: EdgeOverflow = EdgeOverflow::KeepEdges;

/// The section's height over y, by the sum, less the holes' columns.
fn right(len: f64, wide: f64, holes: &[[f64; 3]], height: &dyn Fn(f64) -> f64) -> f64 {
    let n = 400_000_u32;
    let part = |i: u32| (f64::from(i) + 0.5) / f64::from(n);
    let sum: f64 = (0..n).map(|i| height(wide * part(i))).sum();
    let mut out = len * sum * wide / f64::from(n);
    for &[_, y, q] in holes {
        let col: f64 = (0..n)
            .map(|i| {
                let t = PI * (part(i) - 0.5);
                let c = fmath::cos(t);
                height(y + q * fmath::sin(t)) * 2.0 * q * q * c * c
            })
            .sum();
        out -= col * PI / f64::from(n);
    }
    out
}

/// A step `h` high from `y` back, on a plate 10 thick.
fn low_step([_, y, h]: [f64; 3], r: f64) -> impl Fn(f64) -> f64 {
    let up = 2.0 * r - h;
    let ty = y + r;
    let fy = ty - (4.0 * r * r - up * up).sqrt();
    move |v: f64| {
        10.0 + if v < fy {
            0.0
        } else if v < f64::midpoint(fy, ty) {
            r - (r * r - (v - fy) * (v - fy)).max(0.0).sqrt()
        } else if v < ty {
            h - r + (r * r - (ty - v) * (ty - v)).max(0.0).sqrt()
        } else {
            h
        }
    }
}

fn step_body([wide, y, h]: [f64; 3], holes: &[[f64; 3]]) -> Brep {
    let body = union(
        &block([0.0, 0.0, -10.0], [30.0, wide, 10.0]),
        &block([0.0, y, 0.0], [30.0, wide - y, h]),
    );
    drilled(body, holes)
}

fn drilled(body: Brep, holes: &[[f64; 3]]) -> Brep {
    holes.iter().fold(body, |b, &[x, y, q]| {
        cut(&b, &cylinder([x, y, -20.0], [0.0, 0.0, 1.0], q, 60.0))
    })
}

fn at(b: &Brep, y: f64, z: f64) -> EdgeId {
    let off = |e: &scx_brep::Edge<'_>| {
        let (p, q) = (e.start().point(), e.end().point());
        if (p.x - q.x).abs() < 1.0 || (p.y - q.y).abs() + (p.z - q.z).abs() > 1e-6 {
            return f64::MAX;
        }
        10.0 * (p.z - z).abs() + (p.y - y).abs()
    };
    b.edges()
        .min_by(|a, c| off(a).total_cmp(&off(c)))
        .unwrap()
        .id()
}

type Said = (Brep, Vec<Warning>);

fn blended(
    b: &Brep,
    asks: &[BlendAsk],
    options: &BlendOptions,
    p: Proofs,
) -> Result<Said, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(p);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, asks, options, cx).map(|d| (d.done.body, d.done.report.warnings))
}

fn round(
    b: &Brep,
    asks: &[&[EdgeId]],
    r: f64,
    edge_overflow: EdgeOverflow,
    p: Proofs,
) -> Result<Said, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|e| BlendAsk {
            edges: e.to_vec(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let options = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    blended(b, &asks, &options, p)
}

/// Where the two rounds of a low step touch, the top's touching the riser.
fn touch([_, y, h]: [f64; 3], r: f64) -> f64 {
    let up = 2.0 * r - h;
    y + r - 0.5 * (4.0 * r * r - up * up).sqrt()
}

/// Nothing where `r` is built to `want`, the Full check finds nothing and it has `faces` faces.
fn wrong(what: &str, r: &Result<Said, InsertError>, want: f64, faces: usize) -> Option<String> {
    let (body, _) = match r {
        Ok(made) => made,
        Err(e) => return Some(format!("{what}: refused: {e:.300}")),
    };
    let report = with_cx(|cx| scx_check::check(body, cx, scx_check::Scope::Full).unwrap());
    let (got, n) = (vol(body), body.faces().count());
    ((got - want).abs() > 1e-5 || !report.is_clean() || n != faces)
        .then(|| format!("{what}: {got}, not {want}; {n} faces; {report:?}"))
}

const LOW: ([f64; 3], f64) = ([22.0, 9.0, 8.0], 7.6);

/// Both rounds of a low step: in one blend, and the top's first and then the foot's.
fn both_ways(s: [f64; 3], r: f64, holes: &[[f64; 3]], p: Proofs) -> Vec<String> {
    let want = right(30.0, s[0], holes, &low_step(s, r));
    let b = step_body(s, holes);
    let (foot, top) = (at(&b, s[1], 0.0), at(&b, s[1], s[2]));
    let faces = 9 + holes.len();
    let one = round(&b, &[&[foot], &[top]], r, KEEP, p);
    let first = round(&b, &[&[top]], r, KEEP, p).unwrap().0;
    let two = round(&first, &[&[at(&first, s[1], 0.0)]], r, KEEP, p);
    let what = format!("{s:?} r {r} {holes:?} {p:?}");
    [("one blend", one), ("in turn", two)]
        .iter()
        .filter_map(|(how, made)| wrong(&format!("{what} {how}"), made, want, faces))
        .collect()
}

/// A hole across the line the two rounds touch along, one the foot's round comes near the edge of,
/// one it only touches, one it takes whole, and two at once.
#[test]
fn a_low_step_s_rounds_keep_a_hole_on_their_line() {
    let mut bad = Vec::new();
    for (s, r) in [LOW, ([22.0, 9.0, 8.0], 7.95), ([16.0, 7.0, 3.0], 2.6)] {
        let (m, q) = (touch(s, r), 0.1);
        for y in [m, m + 0.4 * q, m + q, m - q - 0.01] {
            for p in MODES {
                bad.extend(both_ways(s, r, &[[17.0, y, q]], p));
            }
        }
    }
    let m = touch(LOW.0, LOW.1);
    let two = [[17.0, m, 0.4], [9.0, m + 0.2, 0.5]];
    for p in MODES {
        bad.extend(both_ways(LOW.0, LOW.1, &two, p));
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The foot's round first, in its place, and the top's on it: the hole is in the foot's.
#[test]
fn the_top_s_round_keeps_a_hole_in_the_foot_s() {
    let (s, r) = LOW;
    let up = 2.0 * r - s[2];
    let fy = s[1] - r;
    let ty = fy + (4.0 * r * r - up * up).sqrt();
    let m = f64::midpoint(fy, ty);
    let height = |v: f64| {
        10.0 + if v < fy {
            0.0
        } else if v < m {
            r - (r * r - (v - fy) * (v - fy)).max(0.0).sqrt()
        } else if v < ty {
            s[2] - r + (r * r - (ty - v) * (ty - v)).max(0.0).sqrt()
        } else {
            s[2]
        }
    };
    let mut bad = Vec::new();
    for y in [m - 0.12, m, m + 0.31] {
        let holes = [[17.0, y, 0.3]];
        let b = step_body(s, &holes);
        for p in MODES {
            let first = round(&b, &[&[at(&b, s[1], 0.0)]], r, KEEP, p).unwrap().0;
            let made = round(&first, &[&[at(&first, s[1], s[2])]], r, KEEP, p);
            let want = right(30.0, s[0], &holes, &height);
            bad.extend(wrong(&format!("y {y} {p:?}"), &made, want, 10));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A floor's front edge rounded, a hole through that round, then the foot of the wall behind, whose
/// round is wider than the flat left and rolls on over the front one.
#[test]
fn a_wall_s_foot_keeps_a_hole_in_the_round_before_it() {
    // the floor's depth is a whole number of the sum's steps, for the jump at the wall
    let (fr, r, deep, high) = (3.2_f64, 4.1_f64, 5.25_f64, 8.0_f64);
    let cy = deep - r;
    let cz = -fr + ((fr + r) * (fr + r) - (fr - cy) * (fr - cy)).sqrt();
    let m = fr + (cy - fr) * fr / (fr + r);
    let height = |y: f64| {
        10.0 + if y < m {
            -fr + (fr * fr - (fr - y) * (fr - y)).max(0.0).sqrt()
        } else if y < deep {
            cz - (r * r - (y - cy) * (y - cy)).max(0.0).sqrt()
        } else {
            high
        }
    };
    let part = cut(
        &block([0.0, 0.0, -10.0], [30.0, 15.0, 10.0 + high]),
        &block([0.0; 3], [30.0, deep, high]),
    );
    let mut bad = Vec::new();
    for p in MODES {
        let front = round(&part, &[&[at(&part, 0.0, 0.0)]], fr, KEEP, p)
            .unwrap()
            .0;
        for y in [m - 0.12, m, m + 0.31] {
            let holes = [[17.0, y, 0.3]];
            let b = drilled(front.clone(), &holes);
            let made = round(&b, &[&[at(&b, deep, 0.0)]], r, KEEP, p);
            let want = right(30.0, 15.0, &holes, &height);
            bad.extend(wrong(&format!("y {y} {p:?}"), &made, want, 10));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Turned, and far from the origin.
#[test]
fn a_hole_on_the_line_is_kept_however_the_part_lies() {
    let (s, r) = LOW;
    let holes = [[17.0, touch(s, r), 0.4]];
    let want = right(30.0, s[0], &holes, &low_step(s, r));
    let b = step_body(s, &holes);
    let (foot, top) = (at(&b, s[1], 0.0), at(&b, s[1], s[2]));
    let turn = Affine::rotation(Point3::new(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
    let shift = Affine::translation(Vec3::new(300.0, -600.0, 450.0));
    let b = moved(&moved(&b, &turn.unwrap()), &shift);
    let made = MODES.map(|p| round(&b, &[&[foot], &[top]], r, KEEP, p));
    let bad: Vec<String> = (made.iter().filter_map(|m| wrong("turned", m, want, 10))).collect();
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A blind hole, a stepped one, one wider below and one that leans, under the foot's round and
/// under its chamfer: what the blend of the part without them is once they are cut.
#[test]
fn every_round_hole_on_the_line_is_as_if_drilled_after() {
    let (s, r) = LOW;
    let m = touch(s, r);
    let up = |z: f64, q: f64, h: f64| cylinder([17.0, m, z], [0.0, 0.0, 1.0], q, h);
    let sets = [
        ("blind", vec![up(-2.0, 0.4, 60.0)], 11),
        (
            "stepped",
            vec![up(-20.0, 0.2, 60.0), up(-2.0, 0.4, 60.0)],
            12,
        ),
        (
            "wider below",
            vec![up(-20.0, 0.4, 60.0), up(-20.0, 0.8, 15.0)],
            12,
        ),
        (
            "leaning",
            vec![cylinder([17.0, m - 1.5, -15.0], [0.0, 0.1, 1.0], 0.4, 60.0)],
            10,
        ),
    ];
    let foot = |b: &Brep, chamfer: bool, p: Proofs| {
        let first = round(b, &[&[at(b, s[1], s[2])]], r, KEEP, p).unwrap().0;
        let edge = at(&first, s[1], 0.0);
        if !chamfer {
            return round(&first, &[&[edge]], r, KEEP, p);
        }
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Equal(mm(5.0))),
            section: Section::Chord,
        };
        blended(&first, &[ask], &BlendOptions::default(), p)
    };
    let bare = step_body(s, &[]);
    let mut bad = Vec::new();
    for (name, tools, faces) in &sets {
        let drill = |b: &Brep| tools.iter().fold(b.clone(), |b, t| cut(&b, t));
        for (chamfer, p) in [
            (false, MODES[0]),
            (false, MODES[1]),
            (true, MODES[0]),
            (true, MODES[1]),
        ] {
            let want = vol(&drill(&foot(&bare, chamfer, p).unwrap().0));
            let made = foot(&drill(&bare), chamfer, p);
            bad.extend(wrong(
                &format!("{name} chamfer {chamfer} {p:?}"),
                &made,
                want,
                *faces,
            ));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The foot's round rolls on over a floor 3 deep onto a round of a large radius, with a bore that leans in
/// it, its seam at several places: the rim's highest point lies between any places read on it.
#[test]
fn a_leaning_hole_in_a_large_round_is_open_to_its_highest_point() {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let mut bad = Vec::new();
    for big in [60.0_f64, 1000.0] {
        let far = [12.0, (big * big - 81.0).sqrt() - big];
        let deep = far[1] - 12.0;
        let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
        let arc = Segment::arc(
            p2(3.0, -big),
            p2(far[0], far[1]),
            p2(3.0, 0.0),
            Sense::Forward,
        );
        let outer = vec![
            line([-5.0, deep], [far[0], deep]),
            line([far[0], deep], far),
            arc,
            line([3.0, 0.0], [0.0, 0.0]),
            line([0.0, 0.0], [0.0, 8.0]),
            line([0.0, 8.0], [-5.0, 8.0]),
            line([-5.0, 8.0], [-5.0, deep]),
        ];
        let along = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let part = extrude_in(&along, outer, Vec::new(), 0.0, 30.0);
        for k in 0..3_u32 {
            let seam = 0.3 + PI / 64.0 * f64::from(k);
            let from = [15.0, 5.0 - 5.0 * s, -5.0 * s];
            let x = [
                fmath::cos(seam),
                -s * fmath::sin(seam),
                s * fmath::sin(seam),
            ];
            let to = frame(from, [0.0, s, s], x);
            let tool = extrude_in(&to, circle([0.0, 0.0], 1.0), Vec::new(), 0.0, 40.0);
            for p in MODES {
                let bare = round(&part, &[&[at(&part, 0.0, 0.0)]], 5.0, KEEP, p);
                let want = vol(&cut(&bare.unwrap().0, &tool));
                let b = cut(&part, &tool);
                let made = round(&b, &[&[at(&b, 0.0, 0.0)]], 5.0, KEEP, p);
                let faces = part.faces().count() + 2;
                bad.extend(wrong(
                    &format!("{big} seam {seam} {p:?}"),
                    &made,
                    want,
                    faces,
                ));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
