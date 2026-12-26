// Written for solidcorex. Apache-2.0.
//! Cones whose face has a loop through the cone's tip, beside a rim or alone, with their loops
//! written the right way round or the wrong way, one of them or both, in either order: each read
//! whole or refused by name, and never turned over and back without end. Every volume and area is a closed form.

use super::*;

/// The cone `r = z` up to 10, less the quarter of it below 2 between the x and the y axis: its
/// round face has a rim and, touching its tip, the edge of the notch. Or, `pit`, a post of radius
/// 12 from -3 to 10 with that shape sunk in it, the round face looking to the axis.
#[derive(Clone, Copy, Debug)]
struct Notched {
    pit: bool,
    /// Whether the rim's loop, and the notch's, is the wrong way round.
    against: [bool; 2],
    /// Whether the notch's loop is listed before the rim's.
    notch_first: bool,
    /// Which bound is marked the outer one: the rim, the notch, or none.
    marked: Option<usize>,
}

impl Notched {
    fn step(&self) -> File {
        let mut w = Lines::default();
        let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let mut at = |p: V| {
            let c = w.point(p);
            w.add(format!("VERTEX_POINT('',#{c})"))
        };
        let (tip, top) = (at([0.0; 3]), at([0.0, 0.0, 2.0]));
        let corners = [at([2.0, 0.0, 2.0]), at([0.0, 2.0, 2.0])];
        let rim = at([-10.0, 0.0, 10.0]);
        let axis = line(&mut w, [tip, top], [0.0; 3], up);
        let rulings = [0, 1].map(|k| line(&mut w, [tip, corners[k]], [0.0; 3], WAYS[k]));
        let across = [0, 1].map(|k| line(&mut w, [top, corners[k]], [0.0, 0.0, 2.0], FLAT[k]));
        let f = w.frame([0.0, 0.0, 2.0], up, x);
        let arc = w.circle(f, 2.0, corners);
        let f = w.frame([0.0, 0.0, 10.0], up, [-1.0, 0.0, 0.0]);
        let ring = w.circle(f, 10.0, [rim, rim]);
        // As the cone's faces look out of it: counter-clockwise about their normals.
        let f = w.frame([0.0, 0.0, 10.0], up, x);
        let cone = w.add(format!("CONICAL_SURFACE('',#{f},10.,{:.16})", PI / 4.0));
        let sign = if self.pit { -1.0 } else { 1.0 };
        let mut plane = |o: V, n: V, x: V| {
            let f = w.frame(o, off([0.0; 3], n, sign), x);
            w.add(format!("PLANE('',#{f})"))
        };
        let flats = [
            (
                plane([0.0; 3], FLAT[1], up),
                vec![(axis, true), (across[0], true), (rulings[0], false)],
            ),
            (
                plane([0.0; 3], FLAT[0], up),
                vec![(rulings[1], true), (across[1], false), (axis, false)],
            ),
            (
                plane([0.0, 0.0, 2.0], [0.0, 0.0, -1.0], x),
                vec![(across[1], true), (arc, false), (across[0], false)],
            ),
        ];
        let mut loops = [
            vec![(ring, false)],
            vec![(rulings[0], true), (arc, true), (rulings[1], false)],
        ];
        for (l, wrong) in loops.iter_mut().zip(self.against) {
            if self.pit != wrong {
                turned(l);
            }
        }
        let mut bounds: Vec<_> = loops
            .into_iter()
            .enumerate()
            .map(|(k, l)| {
                (
                    ["FACE_BOUND", "FACE_OUTER_BOUND"][usize::from(self.marked == Some(k))],
                    l,
                )
            })
            .collect();
        if self.notch_first {
            bounds.reverse();
        }
        let mut faces: Vec<Face> = vec![(bounds, cone, !self.pit)];
        for (surface, mut uses) in flats {
            if self.pit {
                turned(&mut uses);
            }
            faces.push((vec![("FACE_OUTER_BOUND", uses)], surface, true));
        }
        let (mut volume, mut area) = (998.0 * PI / 3.0, 99.0 * 2.0_f64.sqrt() * PI + 4.0 + PI);
        let f = w.frame([0.0, 0.0, 10.0], up, x);
        let lid = w.add(format!("PLANE('',#{f})"));
        if self.pit {
            let ends = [-3.0, 10.0].map(|z| {
                let p = w.point([12.0, 0.0, z]);
                w.add(format!("VERTEX_POINT('',#{p})"))
            });
            let rings = [0, 1].map(|k| {
                let f = w.frame([0.0, 0.0, [-3.0, 10.0][k]], up, x);
                w.circle(f, 12.0, [ends[k]; 2])
            });
            let seam = line(&mut w, ends, [12.0, 0.0, -3.0], up);
            let f = w.frame([0.0; 3], up, x);
            let wall = w.add(format!("CYLINDRICAL_SURFACE('',#{f},12.)"));
            let uses = vec![
                (rings[0], true),
                (seam, true),
                (rings[1], false),
                (seam, false),
            ];
            faces.push((vec![("FACE_OUTER_BOUND", uses)], wall, true));
            let f = w.frame([0.0, 0.0, -3.0], [0.0, 0.0, -1.0], x);
            let foot = w.add(format!("PLANE('',#{f})"));
            faces.push((
                vec![("FACE_OUTER_BOUND", vec![(rings[0], false)])],
                foot,
                true,
            ));
            let both = vec![
                ("FACE_OUTER_BOUND", vec![(rings[1], true)]),
                ("FACE_BOUND", vec![(ring, false)]),
            ];
            faces.push((both, lid, true));
            volume = 13.0 * 144.0 * PI - volume;
            area += 24.0 * 13.0 * PI + 188.0 * PI;
        } else {
            faces.push((vec![("FACE_OUTER_BOUND", vec![(ring, true)])], lid, true));
            area += 100.0 * PI;
        }
        let order: Vec<usize> = (0..faces.len()).collect();
        let wrongs = self.against.contains(&true).then_some(0);
        w.solid(&faces, &order, &wrongs.into_iter().collect(), volume, area)
    }
}

/// Along the cone, and along the flat, over the x axis and over the y axis.
const WAYS: [V; 2] = [[1.0, 0.0, 1.0], [0.0, 1.0, 1.0]];
const FLAT: [V; 2] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];

fn line(w: &mut Lines, [from, to]: [usize; 2], at: V, way: V) -> usize {
    let p = w.point(at);
    let d = w.add(format!(
        "DIRECTION('',({:.16},{:.16},{:.16}))",
        way[0], way[1], way[2]
    ));
    let v = w.add(format!("VECTOR('',#{d},1.)"));
    let l = w.add(format!("LINE('',#{p},#{v})"));
    w.add(format!("EDGE_CURVE('',#{from},#{to},#{l},.T.)"))
}

/// What `file` comes to: why it is not built, or how the body differs from what the file holds.
fn outcome(file: &File) -> Result<Option<String>, String> {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let exchange = parse(&file.text).unwrap().exchange;
    let read = import(&exchange, &ReadOptions::default(), &mut cx).unwrap();
    match read.built.first() {
        Some(b) => Ok(differs(&b.body, file)),
        None => Err(format!("{:?}", read.unbuilt)),
    }
}

/// The rim and the notch each say which way round the face is. Where they agree the face is turned
/// or not, and the body is right. Where the rim alone is wrong they contradict each other, and it is
/// refused as that; asked in turn they would turn the face over and back for ever. Where the notch
/// alone is wrong it is turned if a bound is marked the outer one, else refused too.
#[test]
fn a_cone_notched_at_its_tip_is_read_to_an_end_whichever_loops_disagree() {
    for pit in [false, true] {
        for against in [[false, false], [true, true], [true, false], [false, true]] {
            for notch_first in [false, true] {
                for marked in [None, Some(0), Some(1)] {
                    let body = Notched {
                        pit,
                        against,
                        notch_first,
                        marked,
                    };
                    let refused = match (against, marked) {
                        ([true, false], _) | ([false, true], None) => "waits: Seamless",
                        _ => "",
                    };
                    match outcome(&body.step()) {
                        Ok(differs) => {
                            assert!(
                                refused.is_empty() && differs.is_none(),
                                "{body:?}: {differs:?}"
                            );
                        }
                        Err(why) => assert!(
                            !refused.is_empty() && why.contains(refused),
                            "{body:?}: {why}"
                        ),
                    }
                }
            }
        }
    }
}

/// The cone `r = z` up to 10 with a cut for each `(from, wide, high)` of `cuts`: what is between
/// the cone and the flat through its rulings at the angles `from` and `from + wide`, up to the height
/// `high`. Every cut ends at the tip. The rim has its vertex at the angle `rim`; `against` the first
/// cut's loop on the cone is the wrong way round, and `marked` the rim is the outer bound.
fn cut(cuts: &[[f64; 3]], rim: f64, against: bool, marked: bool) -> File {
    let mut w = Lines::default();
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut at = |p: V| {
        let c = w.point(p);
        w.add(format!("VERTEX_POINT('',#{c})"))
    };
    let on = |angle: f64, z: f64| [z * fmath::cos(angle), z * fmath::sin(angle), z];
    let tip = at([0.0; 3]);
    let start = at(on(rim, 10.0));
    let corners: Vec<_> = cuts
        .iter()
        .map(|&[from, wide, high]| [from, from + wide].map(|a| (on(a, high), at(on(a, high)))))
        .collect();
    let f = w.frame(
        [0.0, 0.0, 10.0],
        up,
        [fmath::cos(rim), fmath::sin(rim), 0.0],
    );
    let ring = w.circle(f, 10.0, [start, start]);
    let f = w.frame([0.0, 0.0, 10.0], up, x);
    let cone = w.add(format!("CONICAL_SURFACE('',#{f},10.,{:.16})", PI / 4.0));
    let lid = w.add(format!("PLANE('',#{f})"));
    let outer = ["FACE_BOUND", "FACE_OUTER_BOUND"][usize::from(marked)];
    let mut bounds = vec![(outer, vec![(ring, false)])];
    let mut flats: Vec<Face> = Vec::new();
    let (mut volume, mut area) = (1000.0 * PI / 3.0, 100.0 * PI * (1.0 + 2.0_f64.sqrt()));
    for (k, (&[from, wide, high], &[(a, va), (b, vb)])) in cuts.iter().zip(&corners).enumerate() {
        let rulings = [(a, va), (b, vb)].map(|(p, v)| line(&mut w, [tip, v], [0.0; 3], p));
        let chord = line(&mut w, [va, vb], a, off(b, a, -1.0));
        let f = w.frame(
            [0.0, 0.0, high],
            up,
            [fmath::cos(from), fmath::sin(from), 0.0],
        );
        let arc = w.circle(f, high, [va, vb]);
        let mut hole = vec![(rulings[0], true), (arc, true), (rulings[1], false)];
        if against && k == 0 {
            turned(&mut hole);
        }
        bounds.push(("FACE_BOUND", hole));
        let out = [
            b[1] * a[2] - b[2] * a[1],
            b[2] * a[0] - b[0] * a[2],
            b[0] * a[1] - b[1] * a[0],
        ];
        let f = w.frame([0.0; 3], out, a);
        let steep = w.add(format!("PLANE('',#{f})"));
        let uses = vec![(rulings[1], true), (chord, false), (rulings[0], false)];
        flats.push((vec![("FACE_OUTER_BOUND", uses)], steep, true));
        let f = w.frame([0.0, 0.0, high], [0.0, 0.0, -1.0], x);
        let level = w.add(format!("PLANE('',#{f})"));
        let uses = vec![(chord, true), (arc, false)];
        flats.push((vec![("FACE_OUTER_BOUND", uses)], level, true));
        let (segment, half) = (0.5 * (wide - fmath::sin(wide)), fmath::sin(0.5 * wide));
        volume -= segment * high * high * high / 3.0;
        area += high
            * high
            * (segment - 0.5 * 2.0_f64.sqrt() * wide + half * (2.0 - half * half).sqrt());
    }
    let mut faces: Vec<Face> = vec![(bounds, cone, true)];
    faces.extend(flats);
    faces.push((vec![("FACE_OUTER_BOUND", vec![(ring, true)])], lid, true));
    let order: Vec<usize> = (0..faces.len()).collect();
    w.solid(&faces, &order, &BTreeSet::new(), volume, area)
}

/// A cone's face with one to three holes that all have a corner at its tip, from narrow to more
/// than half round it, listed in any order round it, the rim's vertex beside a hole, above one or in
/// line with its side: whole, with nothing a full check finds, and the same written again and read
/// (row PF8939). A hole written the wrong way round is turned beside a marked outer bound and
/// refused without one.
#[test]
fn a_cone_cut_to_its_tip_from_several_sides_is_whole() {
    let all = [[0.3, 1.2, 4.0], [4.0, 0.2, 7.0], [2.0, 1.5, 2.0]];
    let wide = [[1.0, 4.0, 3.0]];
    let mut failed = Vec::new();
    for cuts in [&all[..1], &all[..2], &all, &wide] {
        for rim in [0.0, 0.3, 0.9, 2.5, 5.5] {
            for marked in [false, true] {
                let what = format!("{} cuts, {cuts:?}, rim {rim}, marked {marked}", cuts.len());
                if let Some(why) = fault(&cut(cuts, rim, false, marked), true, true) {
                    failed.push(format!("{what}: {why}"));
                }
                match (marked, outcome(&cut(cuts, rim, true, marked))) {
                    (true, Ok(None)) => {}
                    (false, Err(why)) if why.contains("waits: Seamless") => {}
                    (_, got) => failed.push(format!("{what}, against: {got:?}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Two holes with a corner at the cone's tip and a side on one ruling have no face between them:
/// with an edge each along it, or one edge for both, they are never joined as if they had, but
/// refused by name. A hundredth of a radian apart they are two holes.
#[test]
fn holes_that_share_a_ruling_at_the_tip_are_not_two() {
    let side = |gap: f64| [[0.3, 0.9, 4.0], [1.2 + gap, 0.8, 2.0]];
    assert_eq!(fault(&cut(&side(0.01), 5.0, false, true), true, true), None);
    for rim in [0.0, 5.0] {
        for marked in [false, true] {
            for (what, file) in [
                ("an edge each", cut(&side(0.0), rim, false, marked)),
                ("1e-9 apart", cut(&side(1e-9), rim, false, marked)),
                ("one edge", one_ruling(rim, marked)),
            ] {
                let got = outcome(&file);
                assert!(
                    matches!(&got, Err(why) if why.contains("waits: Seamless")),
                    "{what}, rim {rim}, marked {marked}: {got:?}"
                );
            }
        }
    }
}

/// [`cut`] twice to one height with a side of each on the ruling at 1.2, one edge for both.
fn one_ruling(rim: f64, marked: bool) -> File {
    let mut file = cut(&[[0.3, 0.9, 4.0], [1.2, 0.8, 4.0]], rim, false, marked);
    // The first cut's second ruling and the second's first: the same points under two edges.
    let edges: Vec<(String, String)> = file
        .text
        .lines()
        .filter(|l| l.contains("=EDGE_CURVE("))
        .map(|l| {
            let (id, rest) = l.split_once('=').unwrap();
            (id.to_owned(), rest.to_owned())
        })
        .collect();
    let ends = |rest: &str| -> [String; 2] {
        let mut it = rest.split(',').skip(1).map(str::to_owned);
        [it.next().unwrap(), it.next().unwrap()]
    };
    // The rim, then for each cut its two rulings, its chord and its arc.
    let (first, second) = (&edges[2], &edges[5]);
    let (kept, gone) = (ends(&first.1)[1].clone(), ends(&second.1)[1].clone());
    assert_eq!(ends(&first.1)[0], ends(&second.1)[0]);
    let mut text = String::new();
    for l in file.text.lines() {
        let l = if l.starts_with(&format!("{}=", second.0)) {
            l.to_owned()
        } else {
            l.replace(&format!("{},", gone), &format!("{kept},"))
                .replace(&format!("{},.", second.0), &format!("{},.", first.0))
        };
        text.push_str(&l);
        text.push('\n');
    }
    file.text = text;
    file
}

/// The half ball of radius 5 over `z = 0` with a notch at its pole for each `(from, wide, low)`
/// of `cuts`: what is between the ball, the flat through the pole and the ball's points at the
/// angles `from` and `from + wide` and the height `low`, and that height. The sides of a notch on the
/// ball are meridians from the pole; `bent`, the first is the ball's cut by a flat through the same
/// two points turned off the axis instead. `down`, the ball's own frame stands on its head.
fn capped(cuts: &[[f64; 3]], down: bool, bent: bool) -> File {
    const R: f64 = 5.0;
    let mut w = Lines::default();
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let pole = [0.0, 0.0, R];
    let mut at = |p: V| {
        let c = w.point(p);
        w.add(format!("VERTEX_POINT('',#{c})"))
    };
    let (tip, start) = (at(pole), at([R, 0.0, 0.0]));
    let ends: Vec<_> = cuts
        .iter()
        .map(|&[from, wide, low]| {
            [from, from + wide].map(|a| {
                let r = (R * R - low * low).sqrt();
                let p = [r * fmath::cos(a), r * fmath::sin(a), low];
                (p, at(p))
            })
        })
        .collect();
    let cross = |a: V, b: V| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: V, b: V| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let unit = |a: V| off([0.0; 3], a, 1.0 / dot(a, a).sqrt());
    let f = w.frame([0.0; 3], up, x);
    let ring = w.circle(f, R, [start, start]);
    let lid = {
        let f = w.frame([0.0; 3], [0.0, 0.0, -1.0], x);
        w.add(format!("PLANE('',#{f})"))
    };
    let f = w.frame([0.0; 3], if down { [0.0, 0.0, -1.0] } else { up }, x);
    let ball = w.add(format!("SPHERICAL_SURFACE('',#{f},{R:.16})"));
    let mut bounds = vec![("FACE_OUTER_BOUND", vec![(ring, true)])];
    let mut flats: Vec<Face> = Vec::new();
    let (mut volume, mut area) = (2.0 * PI * R * R * R / 3.0, 3.0 * PI * R * R);
    for (k, (&[_, wide, low], &[(a, va), (b, vb)])) in cuts.iter().zip(&ends).enumerate() {
        // Each side of the notch on the ball, run from the pole down, and its chord. The flat of the
        // side looks out of the solid, into the notch.
        let mut sides = Vec::new();
        for (j, (p, v)) in [(a, va), (b, vb)].into_iter().enumerate() {
            let chord = off(p, pole, -1.0);
            // About this the arc runs from the pole to `p`.
            let mut n = unit(cross(pole, p));
            if bent && k == 0 && j == 0 {
                n = unit(off(n, unit(cross(n, chord)), 0.3));
            }
            let centre = off([0.0; 3], n, dot(n, pole));
            let r = (R * R - dot(centre, centre)).sqrt();
            let f = w.frame(centre, n, off(pole, centre, -1.0));
            let arc = w.circle(f, r, [tip, v]);
            let l = line(&mut w, [tip, v], pole, chord);
            let out = if j == 0 { n } else { off([0.0; 3], n, -1.0) };
            let f = w.frame(pole, out, chord);
            let flat = w.add(format!("PLANE('',#{f})"));
            sides.push((arc, l, flat));
        }
        let across = line(&mut w, [va, vb], a, off(b, a, -1.0));
        let r = (R * R - low * low).sqrt();
        let f = w.frame([0.0, 0.0, low], up, off(a, [0.0, 0.0, low], -1.0));
        let arc = w.circle(f, r, [va, vb]);
        // The ball's face is on the right of the way round the notch, seen from outside.
        bounds.push((
            "FACE_BOUND",
            vec![(sides[1].0, true), (arc, false), (sides[0].0, false)],
        ));
        let [(arc_a, chord_a, flat_a), (arc_b, chord_b, flat_b)] = [sides[0], sides[1]];
        flats.push((
            vec![("FACE_OUTER_BOUND", vec![(arc_a, true), (chord_a, false)])],
            flat_a,
            true,
        ));
        flats.push((
            vec![("FACE_OUTER_BOUND", vec![(chord_b, true), (arc_b, false)])],
            flat_b,
            true,
        ));
        let out = cross(off(a, pole, -1.0), off(b, pole, -1.0));
        let steep = {
            let f = w.frame(pole, out, off(a, pole, -1.0));
            w.add(format!("PLANE('',#{f})"))
        };
        flats.push((
            vec![(
                "FACE_OUTER_BOUND",
                vec![(chord_a, true), (across, true), (chord_b, false)],
            )],
            steep,
            true,
        ));
        let level = {
            let f = w.frame([0.0, 0.0, low], up, x);
            w.add(format!("PLANE('',#{f})"))
        };
        flats.push((
            vec![("FACE_OUTER_BOUND", vec![(arc, true), (across, false)])],
            level,
            true,
        ));
        let (sin, bend) = (fmath::sin(wide), fmath::acos(low / R));
        let r2 = R * R - low * low;
        volume -=
            wide * R * R * (R - low) / 3.0 - low * r2 * (wide - sin) / 6.0 - R * r2 * sin / 6.0;
        area += R * R * (bend - fmath::sin(bend))
            + r2 * (wide - sin) / 2.0
            + dot(out, out).sqrt() / 2.0
            - wide * R * (R - low);
    }
    let mut faces: Vec<Face> = vec![(bounds, ball, true)];
    faces.extend(flats);
    faces.push((vec![("FACE_OUTER_BOUND", vec![(ring, false)])], lid, true));
    let order: Vec<usize> = (0..faces.len()).collect();
    w.solid(&faces, &order, &BTreeSet::new(), volume, area)
}

/// A half ball with one or two notches between meridians at its pole, its frame either way up,
/// the notches side by side or across the pole from each other: whole. A notch with a side through the
/// pole that is no meridian may reach any angle there, and is refused by name.
#[test]
fn a_ball_notched_at_its_pole_is_whole_and_waits_where_a_side_is_no_meridian() {
    let two = [[0.4, 1.0, 3.0], [2.5, 1.4, 4.0]];
    // The one's last side and the other's first are halves of one circle.
    let across = [[0.4, 1.0, 3.0], [1.4 + PI, 0.7, 3.0]];
    let mut failed = Vec::new();
    for down in [false, true] {
        for cuts in [&two[..1], &two, &across] {
            if let Some(why) = fault(&capped(cuts, down, false), true, true) {
                failed.push(format!("{cuts:?}, down {down}: {why}"));
            }
            match outcome(&capped(cuts, down, true)) {
                Err(why) if why.contains("waits: Seamless") => {}
                got => failed.push(format!("{cuts:?}, down {down}, bent: {got:?}")),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// A quarter of the flat cone 10 wide and 0.001 high, its round face bounded by one loop
/// through the tip; `against` where that loop is the wrong way round.
fn squat(against: bool) -> File {
    const H: f64 = 1e-3;
    let mut w = Lines::default();
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let points = [[0.0; 3], [0.0, 0.0, H], [10.0, 0.0, H], [0.0, 10.0, H]];
    let ends = points.map(|p| {
        let c = w.point(p);
        w.add(format!("VERTEX_POINT('',#{c})"))
    });
    let mut edge = |[a, b]: [usize; 2]| {
        let way = off(points[b], points[a], -1.0);
        line(&mut w, [ends[a], ends[b]], points[a], way)
    };
    let axis = edge([0, 1]);
    let rulings = [edge([0, 2]), edge([0, 3])];
    let across = [edge([1, 2]), edge([1, 3])];
    let f = w.frame(points[1], up, x);
    let arc = w.circle(f, 10.0, [ends[2], ends[3]]);
    let f = w.frame(points[1], up, x);
    let angle = fmath::atan2(10.0, H);
    let cone = w.add(format!("CONICAL_SURFACE('',#{f},10.,{angle:.16})"));
    let mut round = vec![(rulings[1], true), (arc, false), (rulings[0], false)];
    if against {
        turned(&mut round);
    }
    let mut faces: Vec<Face> = vec![(vec![("FACE_BOUND", round)], cone, true)];
    for (o, n, ax, uses) in [
        (
            [0.0; 3],
            [0.0, -1.0, 0.0],
            up,
            vec![(rulings[0], true), (across[0], false), (axis, false)],
        ),
        (
            [0.0; 3],
            [-1.0, 0.0, 0.0],
            up,
            vec![(axis, true), (across[1], true), (rulings[1], false)],
        ),
        (
            points[1],
            up,
            x,
            vec![(across[0], true), (arc, true), (across[1], false)],
        ),
    ] {
        let f = w.frame(o, n, ax);
        let plane = w.add(format!("PLANE('',#{f})"));
        faces.push((vec![("FACE_OUTER_BOUND", uses)], plane, true));
    }
    let slant = (100.0 + H * H).sqrt();
    let (volume, area) = (
        100.0 * PI * H / 12.0,
        2.5 * PI * slant + 10.0 * H + 25.0 * PI,
    );
    let wrongs = against.then_some(0);
    w.solid(
        &faces,
        &[0, 1, 2, 3],
        &wrongs.into_iter().collect(),
        volume,
        area,
    )
}

#[test]
fn a_quarter_of_a_flat_cone_imports_whole_whichever_way_its_loop_runs() {
    for against in [false, true] {
        assert_eq!(fault(&squat(against), true, true), None, "{against}");
    }
}
