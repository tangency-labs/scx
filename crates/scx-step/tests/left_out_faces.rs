// Written for solidcorex. Apache-2.0.
//! Solids of which a reading left faces out that it can take (issue #2738): a face on a net that
//! narrows to a point, whose sides stop a little short of that point, a ball or a cone whose seam or
//! sides do, and a cylinder's wall whose rim, a spline, starts a little off the wall's seam.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Document, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_p21::parse;
use scx_step::{Built, Import, ReadOptions, SolidOrSheet, import};

type V = [f64; 3];

#[derive(Default)]
struct Text {
    lines: String,
    next: u64,
}

impl Text {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.next += 1;
        self.lines += &format!("#{}={};\n", self.next, body.as_ref());
        self.next
    }

    fn triple(&mut self, kind: &str, p: V) -> u64 {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    fn points(&mut self, of: &[V]) -> String {
        let each: Vec<String> = (of.iter())
            .map(|&p| format!("#{}", self.triple("CARTESIAN_POINT", p)))
            .collect();
        format!("({})", each.join(","))
    }

    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let o = self.triple("CARTESIAN_POINT", o);
        let (z, x) = (self.triple("DIRECTION", z), self.triple("DIRECTION", x));
        let at = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format!("PLANE('',#{at})"))
    }

    /// The frame at `o`, its axis `z`.
    fn frame(&mut self, o: V, z: V, x: V) -> u64 {
        let o = self.triple("CARTESIAN_POINT", o);
        let (z, x) = (self.triple("DIRECTION", z), self.triple("DIRECTION", x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    /// The edge from `a` to `b` on the circle of radius `r` about `z` through `o`, from `x`.
    fn arc(&mut self, [a, b]: [u64; 2], [o, z, x]: [V; 3], r: f64) -> u64 {
        let at = self.frame(o, z, x);
        let c = self.add(format!("CIRCLE('',#{at},{r:?})"));
        self.add(format!("EDGE_CURVE('',#{a},#{b},#{c},.T.)"))
    }

    /// The edge from `a` to `b` on the quarter circle of the three control points `of`, as a spline.
    fn quarter(&mut self, [a, b]: [u64; 2], of: [V; 3]) -> u64 {
        let of = self.points(&of);
        let s = 0.5_f64.sqrt();
        let c = self.add(format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,{of},.UNSPECIFIED.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,{s:?},1.))\
             REPRESENTATION_ITEM(''))"
        ));
        self.add(format!("EDGE_CURVE('',#{a},#{b},#{c},.T.)"))
    }

    fn vertex(&mut self, p: V) -> u64 {
        let at = self.triple("CARTESIAN_POINT", p);
        self.add(format!("VERTEX_POINT('',#{at})"))
    }

    /// The edge from `a` to `b` on the line through `p` and `q`.
    fn line(&mut self, [a, b]: [u64; 2], p: V, q: V) -> u64 {
        let o = self.triple("CARTESIAN_POINT", p);
        let d = self.triple("DIRECTION", [q[0] - p[0], q[1] - p[1], q[2] - p[2]]);
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{o},#{v})"));
        self.add(format!("EDGE_CURVE('',#{a},#{b},#{l},.T.)"))
    }

    fn face(&mut self, uses: &[(u64, bool)], surface: u64) -> u64 {
        self.face_of(uses, surface, true)
    }

    /// The face of `surface`, which looks the way the surface does where `same`.
    fn face_of(&mut self, uses: &[(u64, bool)], surface: u64, same: bool) -> u64 {
        let uses: Vec<String> = uses
            .iter()
            .map(|&(e, along)| {
                let along = if along { ".T." } else { ".F." };
                format!(
                    "#{}",
                    self.add(format!("ORIENTED_EDGE('',*,*,#{e},{along})"))
                )
            })
            .collect();
        let lp = self.add(format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = self.add(format!("FACE_OUTER_BOUND('',#{lp},.T.)"));
        let same = if same { ".T." } else { ".F." };
        self.add(format!("ADVANCED_FACE('',(#{bound}),#{surface},{same})"))
    }

    /// The file of the one solid of `faces`, which states 0.01 mm.
    fn file(self, faces: &[u64]) -> String {
        self.file_stating(0.01, faces)
    }

    fn file_stating(mut self, stated: f64, faces: &[u64]) -> String {
        let faces: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        let solid = self.add(format!("MANIFOLD_SOLID_BREP('part',#{shell})"));
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let u = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({stated:?}),#{mm},'distance_accuracy_value','')"
        ));
        let c = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{c})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.lines
        )
    }
}

fn read(text: &str, opts: &ReadOptions, proofs: Proofs) -> Import {
    let settings = Settings::new().with_proofs(proofs);
    read_under(text, opts, &settings, &Stop::new())
}

fn read_under(text: &str, opts: &ReadOptions, settings: &Settings, stop: &Stop) -> Import {
    let ex = match parse(text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}", e.one_line()),
    };
    let doc = Document::default();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    import(&ex, opts, &mut cx).unwrap()
}

/// The ways a file is read: as it is, and as a program that takes what it can get.
fn ways() -> [ReadOptions; 2] {
    let plain = ReadOptions::default();
    let all = ReadOptions::default()
        .closing_gaps()
        .keeping_refused_as_surfaces();
    [plain, all]
}

#[track_caller]
fn sound(b: &Built) {
    let found = &b.findings;
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

#[track_caller]
fn one(r: Import) -> Built {
    assert!(r.unbuilt.is_empty(), "{:?}", r.unbuilt);
    assert_eq!(r.built.len(), 1);
    r.built.into_iter().next().unwrap()
}

fn volume_of(b: &Built) -> f64 {
    let (rel, mut s) = (RelAccuracy::new(1e-9).unwrap(), Scratch::default());
    let v = volume(&b.body, rel, &mut s, &mut Budget::unlimited(), &Stop::new());
    v.unwrap().value
}

/// A quarter of a horn 6 high: its foot is bounded by the axes and the parabola of the control points
/// (4, 0), (4, 4), (0, 4), and its wall is one net from that to the tip. The four edges and faces at
/// the tip meet in a vertex `short` below it. `turned`: the net's two directions change places.
fn horn(short: f64, turned: bool) -> String {
    let mut w = Text::default();
    let (o, a, m, b) = ([0.0; 3], [4.0, 0.0, 0.0], [4.0, 4.0, 0.0], [0.0, 4.0, 0.0]);
    let tip = [0.0, 0.0, 6.0];
    let end = [0.0, 0.0, 6.0 - short];
    let [vo, va, vb, vt] = [o, a, b, end].map(|p| w.vertex(p));
    let (oa, ob, ot) = (
        w.line([vo, va], o, a),
        w.line([vo, vb], o, b),
        w.line([vo, vt], o, tip),
    );
    let (at, bt) = (w.line([va, vt], a, tip), w.line([vb, vt], b, tip));
    let foot = w.points(&[a, m, b]);
    let foot = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,{foot},.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)"
    ));
    let ab = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{foot},.T.)"));
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let floor = w.plane(o, [0.0, 0.0, -1.0], x);
    let front = w.plane(o, [0.0, -1.0, 0.0], x);
    let side = w.plane(o, [-1.0, 0.0, 0.0], z);
    let (net, degrees, knots) = if turned {
        let rows = [w.points(&[tip, tip, tip]), w.points(&[a, m, b])];
        (rows.join(","), "1,2", "(2,2),(3,3)")
    } else {
        let rows = [a, m, b].map(|p| w.points(&[p, tip]));
        (rows.join(","), "2,1", "(3,3),(2,2)")
    };
    let wall = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',{degrees},({net}),.UNSPECIFIED.,.F.,.F.,.F.,{knots},(0.,1.),(0.,1.),.UNSPECIFIED.)"
    ));
    let faces = [
        w.face(&[(ob, true), (ab, false), (oa, false)], floor),
        w.face(&[(oa, true), (at, true), (ot, false)], front),
        w.face(&[(ot, true), (bt, false), (ob, false)], side),
        w.face(&[(ab, true), (bt, true), (at, false)], wall),
    ];
    w.file(&faces)
}

/// The foot is half the square and a third of it more, 40/3, so the horn is 80/3.
#[test]
fn a_wall_whose_sides_stop_short_of_its_tip_is_read() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in ways() {
            for turned in [false, true] {
                for short in [0.0, 0.001, 0.003, 0.006, 0.009] {
                    let b = one(read(&horn(short, turned), &opts, proofs));
                    assert_eq!(b.kind, SolidOrSheet::Solid, "{short} {turned}");
                    assert!(b.surfaces.is_none(), "{short} {turned}: {:?}", b.surfaces);
                    sound(&b);
                    assert_eq!(b.body.faces().len(), 4);
                    let tips = (b.body.edges())
                        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
                        .count();
                    assert_eq!(tips, 1, "{short} {turned}");
                    let v = volume_of(&b);
                    // The wall ends where its sides do, at most `short` of its 6 from the tip, and
                    // what is missing there spans with the corner that part of the horn, squared.
                    let less = 80.0 / 3.0 * (short / 6.0) * (short / 6.0);
                    let off = (v - 80.0 / 3.0).abs();
                    assert!(off <= less + 1e-8, "{short} {turned}: {v}");
                }
            }
        }
    }
}

/// Past the accuracy the file states no edge stands for what is missing at the tip.
#[test]
fn a_wall_that_stops_farther_from_its_tip_is_named() {
    for turned in [false, true] {
        let r = read(&horn(0.05, turned), &ReadOptions::default(), Proofs::Sample);
        assert!(r.built.is_empty());
        let why = r.unbuilt[0].why.to_string();
        assert!(why.contains("too far from the pole"), "{why}");
    }
}

/// How the round wall of [`dome`] is written.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Wall {
    Sphere,
    /// The sphere, and the meridians on it as splines.
    Splines,
    /// The sphere as a net turned about the axis, and the meridians on it as circles.
    Net,
    /// The same, its two directions changed.
    NetTurned,
    /// A cone of the same foot and height, and lines on it.
    Cone,
}

const ROUND: f64 = 7.0;
const CUBE: f64 = ROUND * ROUND * ROUND;

/// A wall of radius 7 and height 7 on a disc, in `parts` faces (1 or 2) between meridians at the angles
/// `from` and `from + 1.9`, its top vertex moved by `off` from the pole. `below`: the part is turned
/// over, the pole at the bottom.
fn dome(wall: Wall, parts: usize, off: V, from: f64, below: bool) -> String {
    dome_of(wall, parts, [ROUND, 0.01], off, [from, from + 1.9], below)
}

/// [`dome`] of radius `r` in a file that states `stated`, its meridians at `angles`.
fn dome_of(
    wall: Wall,
    parts: usize,
    [r, stated]: [f64; 2],
    off: V,
    angles: [f64; 2],
    below: bool,
) -> String {
    let mut w = Text::default();
    let from = angles[0];
    let h = if below { -1.0 } else { 1.0 };
    let (o, up) = ([0.0; 3], [0.0, 0.0, 1.0]);
    let round = |a: f64| [cos(a), sin(a), 0.0];
    let x = round(from);
    let top = w.vertex([off[0], off[1], h * r + off[2]]);
    let feet: Vec<u64> = (angles[..parts].iter())
        .map(|&a| w.vertex(round(a).map(|c| c * r)))
        .collect();
    let sides: Vec<u64> = (0..parts)
        .map(|k| {
            let (d, foot) = (round(angles[k]), feet[k]);
            if wall == Wall::Splines {
                let (foot_at, pole) = (d.map(|c| c * r), [0.0, 0.0, h * r]);
                let corner = [foot_at[0], foot_at[1], h * r];
                return w.quarter([foot, top], [foot_at, corner, pole]);
            }
            if wall == Wall::Cone {
                w.line([foot, top], d.map(|c| c * r), [0.0, 0.0, h * r])
            } else {
                // about the axis that turns `d` to the pole
                let z = [d[1] * h, -d[0] * h, 0.0];
                w.arc([foot, top], [o, z, d], r)
            }
        })
        .collect();
    let rims: Vec<u64> = (0..parts)
        .map(|k| w.arc([feet[k], feet[(k + 1) % parts]], [o, up, x], r))
        .collect();
    let surface = match wall {
        Wall::Sphere | Wall::Splines => {
            let at = w.frame(o, up, x);
            w.add(format!("SPHERICAL_SURFACE('',#{at},{r:?})"))
        }
        Wall::Cone => {
            let at = w.frame(o, [0.0, 0.0, -h], x);
            w.add(format!(
                "CONICAL_SURFACE('',#{at},{r:?},{:?})",
                45.0_f64.to_radians()
            ))
        }
        Wall::Net | Wall::NetTurned => net(&mut w, r, h, from, wall == Wall::NetTurned),
    };
    // A net's own normal points out where its turn and its rise are right-handed.
    let out = match wall {
        Wall::Net => !below,
        Wall::NetTurned => below,
        _ => true,
    };
    let mut faces: Vec<u64> = (0..parts)
        .map(|k| {
            let uses = [
                (rims[k], true),
                (sides[(k + 1) % parts], true),
                (sides[k], false),
            ];
            let uses: Vec<(u64, bool)> = if below {
                uses.iter().rev().map(|&(e, along)| (e, !along)).collect()
            } else {
                uses.to_vec()
            };
            w.face_of(&uses, surface, out)
        })
        .collect();
    let floor = w.plane(o, [0.0, 0.0, -h], [1.0, 0.0, 0.0]);
    let uses: Vec<(u64, bool)> = if below {
        rims.iter().map(|&e| (e, true)).collect()
    } else {
        rims.iter().rev().map(|&e| (e, false)).collect()
    };
    faces.push(w.face_of(&uses, floor, true));
    w.file_stating(stated, &faces)
}

/// The quarter circle from the foot to the pole turned about the axis, from the angle `from`.
fn net(w: &mut Text, r: f64, h: f64, from: f64, turned: bool) -> u64 {
    let s = 0.5_f64.sqrt();
    let rise = [(r, 0.0, 1.0), (r, h * r, s), (0.0, h * r, 1.0)];
    let at = |i: usize, j: usize| {
        let a = from + i as f64 * std::f64::consts::FRAC_PI_4;
        let (wide, arm) = if i.is_multiple_of(2) {
            (1.0, 1.0)
        } else {
            (1.0 / s, s)
        };
        let (rho, z, weight) = rise[j];
        let p = [rho * wide * cos(a), rho * wide * sin(a), z];
        // the ring closes on its own first point
        let p = if i == 8 {
            [rho * cos(from), rho * sin(from), z]
        } else {
            p
        };
        (p, weight * arm)
    };
    let (rows, cols) = if turned { (3, 9) } else { (9, 3) };
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for a in 0..rows {
        let row: Vec<(V, f64)> = (0..cols)
            .map(|b| if turned { at(b, a) } else { at(a, b) })
            .collect();
        let of: Vec<V> = row.iter().map(|&(p, _)| p).collect();
        points.push(w.points(&of));
        let each: Vec<String> = row.iter().map(|(_, k)| format!("{k:?}")).collect();
        weights.push(format!("({})", each.join(",")));
    }
    let (round, up) = (("(3,2,2,2,3)", "(0.,1.,2.,3.,4.)"), ("(3,3)", "(0.,1.)"));
    let ((mu, ku), (mv, kv)) = if turned { (up, round) } else { (round, up) };
    let (cu, cv) = if turned {
        (".F.", ".T.")
    } else {
        (".T.", ".F.")
    };
    w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,{cu},{cv},.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS({mu},{mv},{ku},{kv},.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        points.join(","),
        weights.join(",")
    ))
}

const WALLS: [Wall; 5] = [
    Wall::Sphere,
    Wall::Splines,
    Wall::Net,
    Wall::NetTurned,
    Wall::Cone,
];

/// The place of the top vertex from the pole: on it, a rounding short of it, and up to the 0.01 mm the
/// file states away from it on each side.
const NEAR: [V; 15] = [
    [0.0; 3],
    [4e-6, 0.0, 0.0],
    [6e-6, 0.0, 0.0],
    [9e-6, 0.0, 0.0],
    [1e-5, 0.0, 0.0],
    [1.1e-5, 0.0, 0.0],
    [0.0005, 0.0, 0.0],
    [0.004, 0.0, 0.0],
    [-0.004, 0.0, 0.0],
    [0.0, 0.004, 0.0],
    [0.0, -0.004, 0.0],
    [0.002, 0.003, -0.004],
    [0.0, 0.0, -0.006],
    [0.0, 0.0, 0.006],
    [0.0095, 0.0, 0.0],
];

/// What is wrong with the one solid `text` should be read as, with `faces` faces and the volume `want`.
fn wrong(
    text: &str,
    opts: &ReadOptions,
    proofs: Proofs,
    faces: usize,
    want: f64,
) -> Option<String> {
    let r = read(text, opts, proofs);
    if let Some(u) = r.unbuilt.first() {
        return Some(u.why.to_string());
    }
    let Some(b) = r.built.first() else {
        return Some("nothing came out".into());
    };
    let (v, n) = (volume_of(b), b.body.faces().len());
    let clean = b.findings.list.is_empty() && b.findings.undecided.is_empty();
    let whole = b.kind == SolidOrSheet::Solid && b.surfaces.is_none() && n == faces;
    (!clean || !whole || r.built.len() != 1 || (v - want).abs() > 1e-3)
        .then(|| format!("{:?} of {n} faces, {v}, {clean}", b.kind))
}

/// A ball's or a cone's wall whose corner is at the pole within the accuracy the file states is read
/// whichever side of the pole the corner lies, on the analytic surface and on its net alike.
#[test]
fn a_dome_whose_corner_is_near_its_pole_is_read() {
    use core::f64::consts::PI;
    let mut bad = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for wall in WALLS {
            let share = if wall == Wall::Cone { 1.0 } else { 2.0 };
            let want = share / 3.0 * PI * CUBE;
            for parts in [1, 2] {
                for below in [false, true] {
                    for from in [0.0, 0.613] {
                        for off in NEAR {
                            let text = dome(wall, parts, off, from, below);
                            let why =
                                wrong(&text, &ReadOptions::default(), proofs, parts + 1, want);
                            if let Some(why) = why {
                                let what =
                                    format!("{proofs:?} {wall:?} {parts} {below} {from} {off:?}");
                                bad.push(format!("{what}: {why}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The half balls of the issue, from its plain values: radius 10 in a file that states 0.005, in one
/// wall or in two between meridians a quarter turn apart.
#[test]
fn a_half_ball_of_radius_10_is_read_within_0_005() {
    let want = 2000.0 / 3.0 * core::f64::consts::PI;
    let angles = [0.0, core::f64::consts::FRAC_PI_2];
    let ball = |parts, off| dome_of(Wall::Sphere, parts, [10.0, 0.005], off, angles, false);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in ways() {
            for parts in [1, 2] {
                for [x, y] in [
                    [0.0, 0.0],
                    [-0.0005, 0.0],
                    [0.0005, 0.0],
                    [0.0, 0.0005],
                    [0.004, 0.0],
                ] {
                    let text = ball(parts, [x, y, 0.0]);
                    let why = wrong(&text, &opts, proofs, parts + 1, want);
                    assert_eq!(why, None, "{proofs:?} {parts} {x} {y}");
                }
            }
        }
        // 0.0064 from the pole: past what the file states.
        let r = read(
            &ball(2, [0.0045, 0.0045, 0.0]),
            &ReadOptions::default(),
            proofs,
        );
        assert!(r.built.is_empty());
    }
}

/// A ball smaller than the accuracy the file states has both its poles within it of any corner: an edge
/// never goes on to the far one. Of these only the ball in two walls with its corner off the pole may be
/// refused, and none comes out with another volume, on either side.
#[test]
fn a_ball_smaller_than_the_stated_accuracy_is_never_read_as_another() {
    let r = 0.05;
    let want = 2.0 / 3.0 * core::f64::consts::PI * r * r * r;
    let mut read_ones = [0; 2];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for wall in WALLS {
            let want = if wall == Wall::Cone { want / 2.0 } else { want };
            for parts in [1, 2] {
                for below in [false, true] {
                    for off in [[0.0; 3], [0.002, 0.0, 0.0], [-0.002, 0.001, 0.0]] {
                        let text = dome_of(wall, parts, [r, 0.11], off, [0.0, 1.9], below);
                        let what = format!("{proofs:?} {wall:?} {parts} {below} {off:?}");
                        let built = read(&text, &ReadOptions::default(), proofs).built;
                        let may_fail = wall == Wall::Sphere && parts == 2 && off != [0.0; 3];
                        assert!(built.len() == 1 || may_fail, "{what}: refused");
                        read_ones[usize::from(below)] += built.len();
                        for b in built {
                            let v = volume_of(&b);
                            assert!((v - want).abs() < 1e-3 * want, "{what}: {v} for {want}");
                        }
                    }
                }
            }
        }
    }
    // 60 on each side.
    assert!(read_ones.iter().all(|&n| n >= 52), "{read_ones:?}");
}

/// Past the accuracy the file states, a corner off the pole is not taken as on it: the wall is named, or
/// the whole ball gets a seam of its own in place of the one the file draws.
#[test]
fn a_dome_whose_corner_is_farther_from_its_pole_is_named() {
    for wall in WALLS {
        let round = matches!(wall, Wall::Sphere | Wall::Splines);
        for parts in [1, 2] {
            let text = dome(wall, parts, [0.012, 0.0, 0.0], 0.0, false);
            let r = read(&text, &ReadOptions::default(), Proofs::Sample);
            assert_eq!(r.built.len(), usize::from(round && parts == 1));
            assert_eq!(r.built.len() + r.unbuilt.len(), 1, "{wall:?} {parts}");
        }
    }
}

/// Each budget too small for the body says so and names no other reason; a stop comes out as one.
#[test]
fn a_short_budget_is_named_where_a_face_ends_short_of_its_pole() {
    let off = [0.003, 0.0, 0.0];
    let mut texts = vec![horn(0.006, false)];
    texts.extend(WALLS.map(|wall| dome(wall, 2, off, 0.0, false)));
    for (k, text) in texts.iter().enumerate() {
        let opts = ReadOptions::default();
        let under = |limit: u64| {
            let settings = (Settings::new().with_proofs(Proofs::Sample)).with_budget(limit);
            read_under(text, &opts, &settings, &Stop::new())
        };
        let builds = |limit: u64| {
            let r = under(limit);
            if let Some(u) = r.unbuilt.first() {
                assert_eq!(u.why.kind(), ErrorKind::Exhausted, "{k} {limit}: {}", u.why);
                return false;
            }
            // The body may be there with a part of its check left open, which is said.
            let found = one(r).findings;
            assert!(found.list.is_empty(), "{k} {limit}: {found:?}");
            let open = found.undecided.iter().map(|u| format!("{u:?}"));
            assert!(open.clone().all(|u| u.contains("Exhausted")), "{k} {limit}");
            open.count() == 0
        };
        let mut limit = 1_u64;
        while !builds(limit) {
            limit += 1 + limit / 64;
            assert!(limit < 1 << 32, "{k}: built under no budget");
        }
        let (mut short, mut enough) = (limit - 1 - limit / 64, limit);
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            if builds(mid) {
                enough = mid;
            } else {
                short = mid;
            }
        }
        // One unit less is named too: `builds` has looked.
        assert!(enough > 1, "{k}");
        let stop = Stop::new();
        stop.set();
        let r = read_under(text, &opts, &Settings::new(), &stop);
        assert_eq!(r.unbuilt[0].why.kind(), ErrorKind::Cancelled, "{k}");
    }
}

/// Half a ball cut off flat just below its pole, the rim round the cut of radius `rim`: the seam ends on
/// that rim, as far short of the pole.
fn cut_dome(rim: f64) -> String {
    let mut w = Text::default();
    let (o, up, x, r) = ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], ROUND);
    let z = (r * r - rim * rim).sqrt();
    let (foot, top) = (w.vertex([r, 0.0, 0.0]), w.vertex([rim, 0.0, z]));
    let side = w.arc([foot, top], [o, [0.0, -1.0, 0.0], x], r);
    let low = w.arc([foot, foot], [o, up, x], r);
    let high = w.arc([top, top], [[0.0, 0.0, z], up, x], rim);
    let at = w.frame(o, up, x);
    let ball = w.add(format!("SPHERICAL_SURFACE('',#{at},{r:?})"));
    let (floor, lid) = (
        w.plane(o, [0.0, 0.0, -1.0], x),
        w.plane([0.0, 0.0, z], up, x),
    );
    let faces = [
        w.face(
            &[(low, true), (side, true), (high, false), (side, false)],
            ball,
        ),
        w.face(&[(high, true)], lid),
        w.face(&[(low, false)], floor),
    ];
    w.file(&faces)
}

/// A seam that ends on a rim round the pole does not go on to the pole, however small the rim is.
#[test]
fn a_seam_that_ends_on_a_small_rim_round_the_pole_stays() {
    for rim in [0.05, 0.02, 0.012, 0.0095, 0.004, 0.001] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for opts in ways() {
                let b = one(read(&cut_dome(rim), &opts, proofs));
                assert_eq!(b.kind, SolidOrSheet::Solid, "{rim}");
                sound(&b);
                assert_eq!(b.body.faces().len(), 3, "{rim}");
                // The lid takes less than a disc of its radius and its depth, rim^2 / 7.
                let want = 2.0 / 3.0 * core::f64::consts::PI * CUBE;
                let less = core::f64::consts::PI * (rim * rim * rim * rim) / ROUND;
                assert!((volume_of(&b) - want).abs() < less + 1e-6, "{rim}");
            }
        }
    }
}

/// A rod of radius 3 under the sheet z = 6 + 0.1 x^2 + `slope` y. Its upper rim is three splines, the
/// first vertex `off` round from the seam of the wall, where the last of them ends `split` short of the
/// first's start. `back`: the splines run clockwise.
fn saddle(off: f64, split: f64, slope: f64, back: bool) -> String {
    let mut w = Text::default();
    let (r, tau) = (3.0, core::f64::consts::TAU);
    let on = |a: f64| {
        let (x, y) = (r * cos(a), r * sin(a));
        [x, y, 6.0 + 0.1 * x * x + slope * y]
    };
    let speed = |a: f64| {
        let (x, y) = (r * cos(a), r * sin(a));
        [-y, x, -0.2 * x * y + slope * x]
    };
    let from = off / r;
    let at = [from, from + tau / 3.0, from + 2.0 * tau / 3.0, from + tau];
    let low = w.vertex([r, 0.0, 0.0]);
    let top: Vec<u64> = (0..3).map(|k| w.vertex(on(at[k]))).collect();
    let (o, z, x) = ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let p = w.frame(o, z, x);
    let ring = w.add(format!("CIRCLE('',#{p},{r:?})"));
    let foot = w.add(format!("EDGE_CURVE('',#{low},#{low},#{ring},.T.)"));
    let seam = w.line([low, top[0]], [r, 0.0, 0.0], [r, 0.0, 1.0]);
    // Cubic pieces with the rim's own points and directions: within 1e-6 of it.
    let n = 32;
    let mut rims = Vec::new();
    for k in 0..3 {
        let (mut a, mut b) = (at[k], at[k + 1]);
        if k == 2 {
            b -= split / r;
        }
        let (mut va, mut vb) = (top[k], top[(k + 1) % 3]);
        if back {
            (a, b, va, vb) = (b, a, vb, va);
        }
        let step = (b - a) / f64::from(n);
        let mut poles = vec![on(a)];
        for i in 0..n {
            let (s, t) = (a + step * f64::from(i), a + step * f64::from(i + 1));
            let (p, q, dp, dq) = (on(s), on(t), speed(s), speed(t));
            poles.push([0, 1, 2].map(|i| p[i] + step / 3.0 * dp[i]));
            poles.push([0, 1, 2].map(|i| q[i] - step / 3.0 * dq[i]));
            poles.push(q);
        }
        let poles = w.points(&poles);
        let inner = ",3".repeat(n as usize - 1);
        let knots: Vec<String> = (0..=n).map(|i| format!("{i}.")).collect();
        let c = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,{poles},.UNSPECIFIED.,.F.,.F.,(4{inner},4),({}),.UNSPECIFIED.)",
            knots.join(",")
        ));
        rims.push(w.add(format!("EDGE_CURVE('',#{va},#{vb},#{c},.T.)")));
    }
    let floor = w.plane(o, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let p = w.frame(o, z, x);
    let wall = w.add(format!("CYLINDRICAL_SURFACE('',#{p},{r:?})"));
    let rows = [(-4.0, 1.6), (0.0, -1.6), (4.0, 1.6)]
        .map(|(x, up)| w.points(&[-4.0, 4.0].map(|y| [x, y, 6.0 + up + slope * y])));
    let sheet = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',2,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        rows.join(",")
    ));
    let uses = [
        (foot, true),
        (seam, true),
        (rims[2], back),
        (rims[1], back),
        (rims[0], back),
        (seam, false),
    ];
    let faces = [
        w.face(&[(foot, false)], floor),
        w.face(&uses, wall),
        w.face(&[0, 1, 2].map(|k| (rims[k], !back)), sheet),
    ];
    w.file(&faces)
}

/// Under the sheet the rod is pi 9 (6 + 0.1 9 / 4) large: the slope takes as much from one side as it
/// gives the other.
#[test]
fn a_wall_whose_spline_rim_starts_off_its_seam_is_read() {
    let want = core::f64::consts::PI * 9.0 * 6.225;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in ways() {
            for off in [0.0, 1e-6, 2e-4, 0.002, 0.008, -2e-4, -0.002, -0.008] {
                for (slope, split) in [
                    (0.0, 0.0),
                    (0.3, 0.0),
                    (-0.3, 0.0),
                    (0.3, 3e-4),
                    (0.3, -3e-4),
                ] {
                    for back in [false, true] {
                        let what = format!("{proofs:?} {off} {split} {slope} {back}");
                        let r = read(&saddle(off, split, slope, back), &opts, proofs);
                        assert!(r.unbuilt.is_empty(), "{what}: {:?}", r.unbuilt);
                        let b = one(r);
                        assert!(b.surfaces.is_none(), "{what}: {:?}", b.surfaces);
                        assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
                        sound(&b);
                        assert_eq!(b.body.faces().len(), 3, "{what}");
                        let v = volume_of(&b);
                        assert!((v - want).abs() < 1e-4, "{what}: {v} for {want}");
                    }
                }
            }
        }
    }
}

/// A rim whose two ends are farther apart than the file states is no closed rim: the rod is refused, or
/// comes out with a finding or with the volume it has but for the gap, never silently with another.
#[test]
fn a_rim_that_does_not_close_gives_no_other_body() {
    let want = core::f64::consts::PI * 9.0 * 6.225;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in ways() {
            for off in [0.0, 0.008, -0.008, 0.05] {
                for split in [0.02, -0.02, 0.05, 0.3, -0.3] {
                    for back in [false, true] {
                        let what = format!("{proofs:?} {off} {split} {back}");
                        let r = read(&saddle(off, split, 0.3, back), &opts, proofs);
                        for b in r.built {
                            if b.kind != SolidOrSheet::Solid || !b.findings.list.is_empty() {
                                continue;
                            }
                            let v = volume_of(&b);
                            // Across the gap the rim may go straight: a sliver as long as it is and
                            // no higher than it climbs there.
                            let less = 0.3 * split * split;
                            assert!((v - want).abs() < less + 1e-4, "{what}: {v} for {want}");
                        }
                    }
                }
            }
        }
    }
}

/// An eighth of a ball of radius 2 about `o`, its three flat sides and its round one on a net of nine
/// points, which narrows to the corner along `c` of the frame `[a, b, c]`. The numbers are written to
/// 11 places. `turned`: the net's two directions are changed.
fn eighth(o: V, [a, b, c]: [V; 3], turned: bool) -> String {
    let mut w = Text::default();
    let (r, s) = (2.0, 0.5_f64.sqrt());
    let at = |x: f64, y: f64, z: f64| {
        [0, 1, 2].map(|i| ((o[i] + r * (x * a[i] + y * b[i] + z * c[i])) * 1e11).round() / 1e11)
    };
    let minus = |v: V| v.map(|x| -x);
    let middle = at(0.0, 0.0, 0.0);
    let ends = [at(1.0, 0.0, 0.0), at(0.0, 1.0, 0.0), at(0.0, 0.0, 1.0)];
    let hub = w.vertex(middle);
    let v = ends.map(|p| w.vertex(p));
    let arms = [0, 1, 2].map(|i| w.line([hub, v[i]], middle, ends[i]));
    let arcs = [
        w.arc([v[0], v[1]], [middle, c, a], r),
        w.arc([v[1], v[2]], [middle, a, b], r),
        w.arc([v[2], v[0]], [middle, b, c], r),
    ];
    let ring = [(1.0, 0.0, 1.0), (1.0, 1.0, s), (0.0, 1.0, 1.0)];
    let rise = [(1.0, 0.0, 1.0), (1.0, 1.0, s), (0.0, 1.0, 1.0)];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..3 {
        let row = [0, 1, 2].map(|j| {
            let ((x, y, k), (rho, z, m)) = if turned {
                (ring[j], rise[i])
            } else {
                (ring[i], rise[j])
            };
            (at(rho * x, rho * y, z), k * m)
        });
        points.push(w.points(&row.map(|(p, _)| p)));
        weights.push(format!("({:?},{:?},{:?})", row[0].1, row[1].1, row[2].1));
    }
    let net = w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((3,3),(3,3),(0.3,1.7),(0.3,1.7),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        points.join(","),
        weights.join(",")
    ));
    let mut faces = vec![w.face_of(&arcs.map(|e| (e, true)), net, !turned)];
    for (i, (z, x)) in [(c, a), (a, b), (b, c)].into_iter().enumerate() {
        let side = w.plane(middle, minus(z), x);
        let j = (i + 1) % 3;
        faces.push(w.face(&[(arms[j], true), (arcs[i], false), (arms[i], false)], side));
    }
    w.file(&faces)
}

/// A side of a net that is one point, away from the origin and turned any way: the sides that meet there
/// end a rounding before the net's own end or past it, and either way the loop is closed along it.
#[test]
fn a_side_that_ends_a_rounding_past_a_nets_pole_is_read() {
    let want = core::f64::consts::PI * 8.0 / 6.0;
    let mut bad = Vec::new();
    for k in 0..40 {
        let (p, q) = (0.37 * f64::from(k), 0.61 * f64::from(k));
        let a = [cos(p), sin(p), 0.0];
        let b = [-sin(p) * cos(q), cos(p) * cos(q), sin(q)];
        let c = [sin(p) * sin(q), -cos(p) * sin(q), cos(q)];
        for turned in [false, true] {
            let text = eighth([320.0, 11.0, -111.0], [a, b, c], turned);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for opts in ways() {
                    if let Some(why) = wrong(&text, &opts, proofs, 4, want) {
                        bad.push(format!("{k} {turned} {proofs:?}: {why}"));
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} of 320\n{}", bad.len(), bad.join("\n"));
}
