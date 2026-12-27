// Written for solidcorex. Apache-2.0.
//! Faces whose bounds say little about the side they keep: a wall between two rims wound
//! alike, alone and beside a ball that takes its side from it, and an ellipsoid bounded by the
//! point at its pole or by nothing; and the side of an offset or a replica of a trimmed surface.
//! A bound that walks lines out and back, and an ellipsoid's seam as a bound of its own, are in
//! `tp_step.rs` and `analytic.rs`.
//!
//! The cases follow the pin's STEP tests (`topology_tests.rs`; each test names its own). The
//! bodies are written here entity by entity and judged by their closed forms.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_p21::{Exchange, parse};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Built, Note, ReadOptions, import};

type V = [f64; 3];
/// A wall's name and surface, whether the surface's own normal points out, its rims' semi-axes
/// and heights, and the volume between them.
type Wall = (
    &'static str,
    Box<dyn Fn(&mut W) -> u64>,
    bool,
    [f64; 2],
    [f64; 2],
    f64,
);
/// Writes a surface over another one (its entity), and gives its entity.
type Over<'a> = &'a dyn Fn(&mut W, u64) -> u64;

const X: V = [1.0, 0.0, 0.0];
const Y: V = [0.0, 1.0, 0.0];
const Z: V = [0.0, 0.0, 1.0];
const O: V = [0.0; 3];

fn neg(a: V) -> V {
    a.map(|c| -c)
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: V) -> V {
    let l = f64::sqrt(dot(a, a));
    a.map(|c| c / l)
}

/// `o + s d`.
fn on(o: V, s: f64, d: V) -> V {
    std::array::from_fn(|i| o[i] + s * d[i])
}

/// A direction square to `d`.
fn square(d: V) -> V {
    unit(cross(d, if d[2].abs() < 0.9 { Z } else { X }))
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

fn flag(x: bool) -> &'static str {
    if x { ".T." } else { ".F." }
}

/// Writes a STEP data section one entity at a time.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
}

impl W {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn xyz(&mut self, kind: &str, p: V) -> u64 {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }
    fn axis(&mut self, o: V, z: V, x: V) -> u64 {
        let (o, z, x) = (
            self.xyz("CARTESIAN_POINT", o),
            self.xyz("DIRECTION", z),
            self.xyz("DIRECTION", x),
        );
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn vertex(&mut self, p: V) -> u64 {
        let p = self.xyz("CARTESIAN_POINT", p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    fn edge(&mut self, a: u64, b: u64, curve: u64) -> u64 {
        self.add(format!("EDGE_CURVE('',#{a},#{b},#{curve},.T.)"))
    }
    fn circle(&mut self, c: V, z: V, x: V, r: f64) -> u64 {
        let a = self.axis(c, z, x);
        self.add(format!("CIRCLE('',#{a},{r:?})"))
    }
    /// The whole circle about `z` through `c + r x` as an edge on one vertex there.
    fn ring(&mut self, c: V, z: V, x: V, r: f64) -> u64 {
        let v = self.vertex(on(c, r, x));
        let k = self.circle(c, z, x, r);
        self.edge(v, v, k)
    }
    /// A bound of `uses`, each an edge and whether it is run forward.
    fn bound(&mut self, uses: &[(u64, bool)], outer: bool) -> u64 {
        let oes: Vec<u64> = uses
            .iter()
            .map(|&(e, along)| self.add(format!("ORIENTED_EDGE('',*,*,#{e},{})", flag(along))))
            .collect();
        let l = self.add(format!("EDGE_LOOP('',({}))", list(&oes)));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(format!("{kind}('',#{l},.T.)"))
    }
    fn surface(&mut self, kind: &str, (o, z, x): (V, V, V), numbers: &str) -> u64 {
        let a = self.axis(o, z, x);
        self.add(format!("{kind}('',#{a}{numbers})"))
    }
    fn plane(&mut self, o: V, z: V) -> u64 {
        self.surface("PLANE", (o, z, square(z)), "")
    }
    fn face(&mut self, bounds: &[u64], surface: u64, same_sense: bool) -> u64 {
        let bounds = list(bounds);
        self.add(format!(
            "ADVANCED_FACE('',({bounds}),#{surface},{})",
            flag(same_sense)
        ))
    }
    /// A flat about `n` inside the ring `rim`, which runs counter-clockwise about `n` when
    /// `along`.
    fn disk(&mut self, o: V, n: V, rim: u64, along: bool) -> u64 {
        let bound = self.bound(&[(rim, along)], true);
        let plane = self.plane(o, n);
        self.face(&[bound], plane, true)
    }
    /// The file: millimetres, radians, an uncertainty of 1e-7 mm, one solid of `faces`.
    fn solid(mut self, faces: &[u64]) -> Exchange {
        let shell = self.add(format!("CLOSED_SHELL('',({}))", list(faces)));
        let solid = self.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let within = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#{mm},'distance_accuracy_value','')"
        ));
        let context = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{within}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
        ));
        let t = format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
             FILE_NAME('t','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\n\
             DATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.s
        );
        parse(&t)
            .unwrap_or_else(|e| panic!("{}\n{t}", e.one_line()))
            .exchange
    }
}

/// The file's one body, imported at the default options and found sound, or why it is not. The
/// body is checked for itself: what the reader notes of the way the file wrote it is no fault.
fn imported(ex: &Exchange) -> Result<Built, String> {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut got = import(ex, &ReadOptions::default(), &mut cx).map_err(|e| e.to_string())?;
    if let [u] = got.unbuilt.as_slice() {
        return Err(format!(
            "#{} is not built: {} ({:?})",
            u.entity, u.why, u.why
        ));
    }
    let (Some(b), 0) = (got.built.pop(), got.built.len()) else {
        return Err("not one body".into());
    };
    let found = check(&b.body, &mut cx, Scope::Import).map_err(|e| e.to_string())?;
    if !found.is_clean() {
        return Err(format!("{found:?}"));
    }
    Ok(b)
}

/// The number of faces of the file's one solid and its volume, or what is wrong with it.
/// `volume` refuses a body that is inside out.
fn solid(ex: &Exchange) -> Result<(usize, f64), String> {
    measured(&imported(ex)?)
}

fn measured(b: &Built) -> Result<(usize, f64), String> {
    if b.body.regions().filter(|r| r.is_solid()).count() != 1 {
        return Err("no solid of one region".into());
    }
    let v = volume(
        &b.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("no volume: {e:?} notes {:?}", b.notes))?;
    Ok((b.body.faces().len(), v.value))
}

/// [`solid`] of the file scx writes of the file's body: as it was read, with no rim or face of
/// it turned again.
fn written_again(ex: &Exchange) -> Result<(usize, f64), String> {
    let b = imported(ex)?;
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bodies = [Body::new("b", &b.body)];
    let w = write_bodies("p", &bodies, &WriteOptions::default(), &mut cx)
        .map_err(|e| format!("not written: {e:?}"))?;
    let text = w.into_parts().0.text;
    let again = parse(&text).map_err(|e| e.one_line().to_string())?.exchange;
    let b = imported(&again)?;
    let turned = |n: &&Note| matches!(n, Note::RimTurned { .. } | Note::TurnedFace { .. });
    match b.notes.iter().find(turned) {
        Some(n) => Err(format!("read back with {n:?}")),
        None => measured(&b),
    }
}

/// Holds every case to its faces and volume, as read and as written and read again, and names all
/// that miss it.
#[track_caller]
fn hold(cases: Vec<(String, Exchange, usize, f64)>) {
    let missed: Vec<String> = cases
        .iter()
        .flat_map(|(what, ex, faces, want)| {
            [
                (what.clone(), solid(ex), faces, want),
                (format!("{what}, written"), written_again(ex), faces, want),
            ]
        })
        .filter_map(|(what, got, faces, want)| match got {
            Ok((n, v)) if n == *faces && (v - want).abs() <= 1e-6 * want => None,
            Ok((n, v)) => Some(format!(
                "{what}: {n} faces, {v}; {faces} and {want} expected"
            )),
            Err(e) => Some(format!("{what}: {e}")),
        })
        .collect();
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// The B-spline surface through `rows` (angle first), a rational circle's nine points round z
/// by the control points of one Bézier piece up the wall, each its semi-axes, its height and its
/// weight; with `swapped` its parameters are exchanged, so its normal points in.
fn wall_net(w: &mut W, rows: &[[f64; 4]], swapped: bool) -> u64 {
    let around = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let weight = |(i, j): (usize, usize)| rows[j][3] * if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 };
    let net: Vec<Vec<u64>> = around
        .iter()
        .map(|(x, y)| {
            rows.iter()
                .map(|r| w.xyz("CARTESIAN_POINT", [r[0] * x, r[1] * y, r[2]]))
                .collect()
        })
        .collect();
    let (n, m) = if swapped {
        (rows.len(), 9)
    } else {
        (9, rows.len())
    };
    let at = |i: usize, j: usize| if swapped { (j, i) } else { (i, j) };
    let points: Vec<String> = (0..n)
        .map(|i| {
            let row: Vec<u64> = (0..m).map(|j| net[at(i, j).0][at(i, j).1]).collect();
            format!("({})", list(&row))
        })
        .collect();
    let weights: Vec<String> = (0..n)
        .map(|i| {
            let row: Vec<String> = (0..m).map(|j| format!("{:?}", weight(at(i, j)))).collect();
            format!("({})", row.join(","))
        })
        .collect();
    let up = rows.len();
    let (round, height) = (
        ("(3,2,2,2,3)", "(0.,1.,2.,3.,4.)"),
        (format!("({up},{up})"), "(0.,1.)"),
    );
    let (degrees, mults, knots) = if swapped {
        (
            format!("{},2", up - 1),
            format!("{},{}", height.0, round.0),
            format!("{},{}", height.1, round.1),
        )
    } else {
        (
            format!("2,{}", up - 1),
            format!("{},{}", round.0, height.0),
            format!("{},{}", round.1, height.1),
        )
    };
    w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE({degrees},({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS({mults},{knots},.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()\
         RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
        points.join(","),
        weights.join(",")
    ))
}

/// A solid between two flats at `z`, its wall one face on `wall` bounded by the two rims of
/// semi-axes `radii` (x, y), each running about +z where `runs` says so. The wall's own normal
/// points out where `out`.
fn walled(
    wall: impl Fn(&mut W) -> u64,
    out: bool,
    radii: [f64; 2],
    z: [f64; 2],
    runs: [bool; 2],
) -> Exchange {
    let mut w = W::default();
    let rims = z.map(|z| {
        let c = [0.0, 0.0, z];
        if radii[0] == radii[1] {
            return w.ring(c, Z, X, radii[0]);
        }
        let v = w.vertex([radii[0], 0.0, z]);
        let a = w.axis(c, Z, X);
        let k = w.add(format!("ELLIPSE('',#{a},{:?},{:?})", radii[0], radii[1]));
        w.edge(v, v, k)
    });
    let mut faces = vec![
        w.disk([0.0, 0.0, z[0]], neg(Z), rims[0], false),
        w.disk([0.0, 0.0, z[1]], Z, rims[1], true),
    ];
    let bounds = [0, 1].map(|i| w.bound(&[(rims[i], runs[i])], false));
    let surface = wall(&mut w);
    faces.push(w.face(&bounds, surface, out));
    w.solid(&faces)
}

/// The surface `parent` mirrored in the plane y = 0.
fn mirrored(w: &mut W, parent: u64) -> u64 {
    let axes = [X, neg(Y), Z].map(|d| w.xyz("DIRECTION", d));
    let o = w.xyz("CARTESIAN_POINT", O);
    let [x, y, z] = axes;
    let op = w.add(format!(
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#{x},#{y},#{o},1.,#{z})"
    ));
    w.add(format!("SURFACE_REPLICA('',#{parent},#{op})"))
}

/// A wall between two rims that nowhere meet is the band between them, whichever way the file
/// winds each rim (the pin's #36157; #26380 for a cone): the right way round, both about +z and
/// both about -z. A mirrored replica's own normal points in, and it runs along its axis the other
/// way.
///
/// The barrel's profile is the parabola through the control points (3, 0), (4, 1), (3, 2), so
/// r = 3 + 2s with s = t(1 - t) and z = 2t: 2π(9 + 12/6 + 4/30) = 334π/15. The zone of the ball of
/// radius 5 between z = -3 and 3 is π(25·6 - 2·27/3) = 132π.
#[test]
fn a_wall_between_two_rims_is_the_band_however_they_wind() {
    let frame = (O, Z, X);
    let oval = [[3.0, 2.0, 0.0, 1.0], [3.0, 2.0, 2.0, 1.0]];
    let (low, middle) = ([0.0, 2.0], [-3.0, 3.0]);
    let walls: Vec<Wall> = vec![
        (
            "a round spline",
            Box::new(|w| wall_net(w, &[[3.0, 3.0, 0.0, 1.0], [3.0, 3.0, 2.0, 1.0]], false)),
            true,
            [3.0, 3.0],
            low,
            18.0 * PI,
        ),
        (
            "a cylinder",
            Box::new(move |w| w.surface("CYLINDRICAL_SURFACE", frame, ",3.")),
            true,
            [3.0, 3.0],
            low,
            18.0 * PI,
        ),
        (
            "an elliptic spline",
            Box::new(move |w| wall_net(w, &oval, false)),
            true,
            [3.0, 2.0],
            low,
            12.0 * PI,
        ),
        (
            "an elliptic spline closed round v",
            Box::new(move |w| wall_net(w, &oval, true)),
            false,
            [3.0, 2.0],
            low,
            12.0 * PI,
        ),
        (
            "a barrel",
            Box::new(|w| {
                wall_net(
                    w,
                    &[
                        [3.0, 3.0, 0.0, 1.0],
                        [4.0, 4.0, 1.0, 1.0],
                        [3.0, 3.0, 2.0, 1.0],
                    ],
                    false,
                )
            }),
            true,
            [3.0, 3.0],
            low,
            334.0 * PI / 15.0,
        ),
        (
            "a ball's zone",
            Box::new(move |w| w.surface("SPHERICAL_SURFACE", frame, ",5.")),
            true,
            [4.0, 4.0],
            middle,
            132.0 * PI,
        ),
        (
            "a mirrored cylinder",
            Box::new(move |w| {
                let wall = w.surface("CYLINDRICAL_SURFACE", frame, ",3.");
                mirrored(w, wall)
            }),
            false,
            [3.0, 3.0],
            low,
            18.0 * PI,
        ),
        (
            "a mirrored ball's zone",
            Box::new(move |w| {
                let wall = w.surface("SPHERICAL_SURFACE", frame, ",5.");
                mirrored(w, wall)
            }),
            false,
            [4.0, 4.0],
            middle,
            132.0 * PI,
        ),
    ];
    let mut cases = Vec::new();
    for (what, wall, out, radii, z, want) in &walls {
        // About the wall's own normal: its bottom rim about +z when that points out.
        for (how, runs) in [
            ("as it should be", [true, false]),
            ("both about +z", [true, true]),
            ("both about -z", [false, false]),
        ] {
            cases.push((
                format!("{what}, {how}"),
                walled(wall, *out, *radii, *z, runs),
                3,
                *want,
            ));
        }
    }
    hold(cases);
}

/// A ball of radius 5 on a post of radius 3 and 7 mm long, the ball one face with no seam, its
/// sphere's axis along the post and across it. Which side of its rim the ball's face is, the
/// post's wall says, a rim of it written backwards or not: that rim is turned before the wall is
/// asked, wherever the two are in the shell. The ball lacks a cap 1 mm high:
/// `63 pi + 500 pi / 3 - 14 pi / 3`.
#[test]
fn a_ball_on_a_post_takes_its_side_from_a_wall_with_a_rim_backwards() {
    let mut cases = Vec::new();
    for axis in [Z, X] {
        for runs in [[true, false], [true, true], [false, false]] {
            for ball_agrees in [true, false] {
                for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
                    let mut w = W::default();
                    let top = [0.0, 0.0, 7.0];
                    let (low, high) = (w.ring(O, Z, X, 3.0), w.ring(top, Z, X, 3.0));
                    let foot = w.disk(O, neg(Z), low, false);
                    let bounds = [
                        w.bound(&[(low, runs[0])], false),
                        w.bound(&[(high, runs[1])], false),
                    ];
                    let post = w.surface("CYLINDRICAL_SURFACE", (O, Z, X), ",3.");
                    let wall = w.face(&bounds, post, true);
                    // All the ball but its cap below is on the left of the rim about +z.
                    let rim = w.bound(&[(high, ball_agrees)], false);
                    let place = ([0.0, 0.0, 11.0], axis, if axis == X { Y } else { X });
                    let sphere = w.surface("SPHERICAL_SURFACE", place, ",5.");
                    let ball = w.face(&[rim], sphere, true);
                    let faces = [foot, wall, ball];
                    let ex = w.solid(&order.map(|k| faces[k]));
                    let what = format!(
                        "axis {axis:?}, rims {runs:?}, ball's own {ball_agrees}, order {order:?}"
                    );
                    cases.push((what, ex, 3, PI * (63.0 + 486.0 / 3.0)));
                }
            }
        }
    }
    hold(cases);
}

/// A ball of radius 5 on a wall that is no cylinder and no cone takes its side from it too,
/// though neither the reader's areas in angle and height nor the pin tell a side there: its two
/// rims are proved apart and face each other, as written or once one is turned. Without that the
/// ball's face, its sphere's axis across the wall's, came in as the cap inside its rim.
///
/// - A barrel's spline of the profile r = 3 + 2 t (1 - t), z = 2 t (`334 pi / 15`), its own normal
///   out and in, and the same barrel as a surface of revolution. The ball lacks a cap 1 mm high:
///   `500 pi / 3 - 14 pi / 3 = 162 pi`.
/// - The zone of another ball of radius 5 between z = -3 and 3 (`132 pi`). The ball lacks a cap
///   2 mm high: `500 pi / 3 - 52 pi / 3 = 448 pi / 3`.
///
/// Of a wall with its sense and its loops both turned the foot says that it is the one written
/// wrong. Taken at its word it turned the ball's rim, and a post with a dimple came in.
#[test]
fn a_ball_takes_its_side_from_any_wall_between_two_rims() {
    let barrel = [
        [3.0, 3.0, 0.0, 1.0],
        [4.0, 4.0, 1.0, 1.0],
        [3.0, 3.0, 2.0, 1.0],
    ];
    let revolved = move |w: &mut W| {
        let points = barrel.map(|r| w.xyz("CARTESIAN_POINT", [r[0], 0.0, r[2]]));
        let profile = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            list(&points)
        ));
        let o = w.xyz("CARTESIAN_POINT", O);
        let z = w.xyz("DIRECTION", Z);
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        w.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
    };
    let post = 334.0 / 15.0 + 162.0;
    let walls: [Wall; 4] = [
        (
            "a spline",
            Box::new(move |w| wall_net(w, &barrel, false)),
            true,
            [3.0, 3.0],
            [0.0, 2.0],
            post,
        ),
        (
            "a spline closed round v",
            Box::new(move |w| wall_net(w, &barrel, true)),
            false,
            [3.0, 3.0],
            [0.0, 2.0],
            post,
        ),
        (
            "a revolution",
            Box::new(revolved),
            true,
            [3.0, 3.0],
            [0.0, 2.0],
            post,
        ),
        (
            "a ball's zone",
            Box::new(|w| w.surface("SPHERICAL_SURFACE", (O, Z, X), ",5.")),
            true,
            [4.0, 4.0],
            [-3.0, 3.0],
            132.0 + 448.0 / 3.0,
        ),
    ];
    let mut cases = Vec::new();
    for (name, wall, out, [r, _], z, want) in &walls {
        for axis in [Z, X, Y] {
            for runs in [[true, false], [true, true], [false, false]] {
                // The ball's own rim, and whether the wall's sense and loops are both turned.
                for (ball_agrees, turned) in [(true, false), (false, false), (true, true)] {
                    for order in [[0, 1, 2], [2, 1, 0]] {
                        let mut w = W::default();
                        let rims = z.map(|z| w.ring([0.0, 0.0, z], Z, X, *r));
                        let foot = w.disk([0.0, 0.0, z[0]], neg(Z), rims[0], false);
                        let bounds =
                            [0, 1].map(|i| w.bound(&[(rims[i], runs[i] != turned)], false));
                        let surface = wall(&mut w);
                        let side = w.face(&bounds, surface, *out != turned);
                        let rim = w.bound(&[(rims[1], ball_agrees)], false);
                        let centre = [0.0, 0.0, z[1] + f64::sqrt(25.0 - r * r)];
                        let place = (centre, axis, if axis == X { Y } else { X });
                        let sphere = w.surface("SPHERICAL_SURFACE", place, ",5.");
                        let ball = w.face(&[rim], sphere, true);
                        let faces = [foot, side, ball];
                        let ex = w.solid(&order.map(|k| faces[k]));
                        let what = format!(
                            "{name}, axis {axis:?}, rims {runs:?}, ball's own {ball_agrees}, wall turned \
                             {turned}, order {order:?}"
                        );
                        cases.push((what, ex, 3, PI * want));
                    }
                }
            }
        }
    }
    hold(cases);
}

/// A barrel 7 long, of the profile r = 3 + 2 t (1 - t), with a ball of radius 5 at either end.
/// No face of it tells which is wrong where a ball and the wall contradict each other, so a file
/// with one ball's rim backwards is refused by name; a file with none is the barrel and both balls,
/// `1169 pi / 15 + 324 pi`. Read as written the ball came in as its cap, 739.112 for 1262.711.
#[test]
fn a_wall_between_two_balls_that_contradicts_one_is_refused() {
    let barrel = [
        [3.0, 3.0, 0.0, 1.0],
        [4.0, 4.0, 3.5, 1.0],
        [3.0, 3.0, 7.0, 1.0],
    ];
    let revolved = |w: &mut W| {
        let points = barrel.map(|r| w.xyz("CARTESIAN_POINT", [r[0], 0.0, r[2]]));
        let profile = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            list(&points)
        ));
        let o = w.xyz("CARTESIAN_POINT", O);
        let z = w.xyz("DIRECTION", Z);
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        w.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
    };
    let mut right = Vec::new();
    for (name, out) in [("spline", true), ("swapped", false), ("revolution", true)] {
        for axis in [X, Y, Z] {
            for against in [None, Some(0), Some(1)] {
                let mut w = W::default();
                let rims = [0.0, 7.0].map(|z| w.ring([0.0, 0.0, z], Z, X, 3.0));
                let bounds = [0, 1].map(|i| w.bound(&[(rims[i], i == 0)], false));
                let surface = match name {
                    "spline" => wall_net(&mut w, &barrel, false),
                    "swapped" => wall_net(&mut w, &barrel, true),
                    _ => revolved(&mut w),
                };
                let mut faces = vec![w.face(&bounds, surface, out)];
                for (i, z) in [-4.0, 11.0].into_iter().enumerate() {
                    let rim = w.bound(&[(rims[i], (i == 1) != (against == Some(i)))], false);
                    let place = ([0.0, 0.0, z], axis, if axis == X { Y } else { X });
                    let sphere = w.surface("SPHERICAL_SURFACE", place, ",5.");
                    faces.push(w.face(&[rim], sphere, true));
                }
                let ex = w.solid(&faces);
                let what = format!("{name}, axis {axis:?}, against {against:?}");
                if against.is_none() {
                    // 7 (9 + 2 + 2 / 15) for a barrel 7 long.
                    right.push((what, ex, 3, PI * (7.0 * 167.0 / 15.0 + 324.0)));
                } else {
                    let got = solid(&ex);
                    // It names the ball written backwards and the wall it contradicts.
                    let ball = faces[if against == Some(0) { 1 } else { 2 }];
                    let clash = format!(
                        "the loops of face #{ball} contradict those of face #{}, beside it",
                        faces[0]
                    );
                    let e = got.as_ref().err();
                    assert!(e.is_some_and(|e| e.contains(&clash)), "{what}: {got:?}");
                }
            }
        }
    }
    hold(right);
}

/// On a ring two rims leave two regions, one on either side, and wound alike they do not say
/// which is meant: nothing is turned and the file is refused. So too where the ring's surface has
/// no period across, as one revolved from a closed spline, here an ellipse-like loop through
/// (6, 0) and (4, 0).
#[test]
fn two_rims_wound_alike_on_a_ring_are_refused() {
    let ring = |w: &mut W| {
        let points = [
            [6.0, 0.0, 0.0],
            [6.0, 0.0, 1.0],
            [5.0, 0.0, 1.0],
            [4.0, 0.0, 1.0],
            [4.0, 0.0, 0.0],
            [4.0, 0.0, -1.0],
            [5.0, 0.0, -1.0],
            [6.0, 0.0, -1.0],
            [6.0, 0.0, 0.0],
        ]
        .map(|p| w.xyz("CARTESIAN_POINT", p));
        let profile = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.T.,.F.,(3,2,2,2,3),\
             (0.,1.,2.,3.,4.),.UNSPECIFIED.)",
            list(&points)
        ));
        let o = w.xyz("CARTESIAN_POINT", O);
        let z = w.xyz("DIRECTION", Z);
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        w.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
    };
    // The points at t = 1/2 of the first piece and of the last but one: (5.75, 0.75), (4.25, -0.75).
    for runs in [[true, true], [false, false]] {
        let mut w = W::default();
        let rims = [
            w.ring([0.0, 0.0, -0.75], Z, X, 4.25),
            w.ring([0.0, 0.0, 0.75], Z, X, 5.75),
        ];
        let faces = [
            w.disk([0.0, 0.0, -0.75], neg(Z), rims[0], false),
            w.disk([0.0, 0.0, 0.75], Z, rims[1], true),
        ];
        let bounds = [0, 1].map(|i| w.bound(&[(rims[i], runs[i])], false));
        let surface = ring(&mut w);
        let wall = w.face(&bounds, surface, true);
        let got = solid(&w.solid(&[faces[0], faces[1], wall]));
        assert!(got.is_err(), "{runs:?}: {got:?}");
    }
}

/// An ellipsoid as some writers leave it, a single rational spline face closed on itself whose
/// two ends are drawn to a point, bounded by a `VERTEX_LOOP` at a pole or by nothing at all, is
/// the whole ellipsoid (the pin's #30664). A point off the poles bounds nothing the reader knows.
///
/// The half circle from pole to pole is one rational cubic: (0, -1), (2, -1), (2, 1), (0, 1) with
/// the weights 1, 1/3, 1/3, 1.
#[test]
fn an_ellipsoid_bounded_by_a_point_at_its_pole_is_whole() {
    let [a, b, c] = [100.0, 60.0, 80.0];
    let rows = [
        [0.0, 0.0, -c, 1.0],
        [2.0 * a, 2.0 * b, -c, 1.0 / 3.0],
        [2.0 * a, 2.0 * b, c, 1.0 / 3.0],
        [0.0, 0.0, c, 1.0],
    ];
    let ellipsoid = |at: &[V], swapped: bool| {
        let mut w = W::default();
        let bounds: Vec<u64> = at
            .iter()
            .map(|&p| {
                let v = w.vertex(p);
                let l = w.add(format!("VERTEX_LOOP('',#{v})"));
                w.add(format!("FACE_BOUND('',#{l},.T.)"))
            })
            .collect();
        let surface = wall_net(&mut w, &rows, swapped);
        let face = w.face(&bounds, surface, !swapped);
        w.solid(&[face])
    };
    let (south, north) = ([0.0, 0.0, -c], [0.0, 0.0, c]);
    let mut cases = Vec::new();
    for swapped in [false, true] {
        for at in [vec![south], vec![north], vec![south, north], vec![]] {
            cases.push((
                format!("{at:?}, swapped {swapped}"),
                ellipsoid(&at, swapped),
                1,
                4.0 / 3.0 * PI * a * b * c,
            ));
        }
        let off = solid(&ellipsoid(&[[a, 0.0, 0.0]], swapped));
        assert!(off.is_err(), "{off:?}");
    }
    hold(cases);
}

/// A `RECTANGULAR_TRIMMED_SURFACE` whose senses differ has its basis's normal turned round (ISO
/// 10303-42), and so has an offset or a replica of it: the offset lies on the other side of the
/// basis, and a face that agrees with its surface faces the other way (the pin's
/// `issue_33643_rectangular_trimmed_surface_honours_senses`). A wall of radius 3 written on each
/// such surface, for all four pairs of senses, is the cylinder's, with no face turned over.
#[test]
fn an_offset_or_a_replica_of_a_trimmed_surface_has_its_turned_normal() {
    let offset = |w: &mut W, trimmed: u64| w.add(format!("OFFSET_SURFACE('',#{trimmed},1.,.F.)"));
    let replica = |w: &mut W, trimmed: u64| {
        let o = w.xyz("CARTESIAN_POINT", [0.0, 0.0, 1.0]);
        let op = w.add(format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#{o},1.,$)"
        ));
        w.add(format!("SURFACE_REPLICA('',#{trimmed},#{op})"))
    };
    let mut missed = Vec::new();
    let carriers: [(&str, Over<'_>, f64); 6] = [
        ("a trimmed surface", &|_, trimmed| trimmed, 0.0),
        ("its offset", &offset, 1.0),
        ("its replica", &replica, 0.0),
        (
            "a replica of its offset",
            &|w, s| {
                let s = offset(w, s);
                replica(w, s)
            },
            1.0,
        ),
        (
            "an offset of its offset",
            &|w, s| {
                let s = offset(w, s);
                offset(w, s)
            },
            2.0,
        ),
        (
            "a trim of its offset",
            &|w, s| {
                let s = offset(w, s);
                trim(w, s, [false, true])
            },
            1.0,
        ),
    ];
    for (what, over, distance) in carriers {
        for swept in [false, true] {
            for senses in [[true, true], [false, true], [true, false], [false, false]] {
                let trimmed_out = senses[0] == senses[1];
                let radius = if trimmed_out {
                    3.0 - distance
                } else {
                    3.0 + distance
                };
                let wall = |w: &mut W| {
                    let basis = if swept {
                        // A circle about z swept along it: its normal points out.
                        let circle = w.circle(neg(Z), Z, X, radius);
                        let d = w.xyz("DIRECTION", Z);
                        let along = w.add(format!("VECTOR('',#{d},1.)"));
                        w.add(format!(
                            "SURFACE_OF_LINEAR_EXTRUSION('',#{circle},#{along})"
                        ))
                    } else {
                        w.surface(
                            "CYLINDRICAL_SURFACE",
                            (neg(Z), Z, X),
                            &format!(",{radius:?}"),
                        )
                    };
                    let trimmed = trim(w, basis, senses);
                    over(w, trimmed)
                };
                let out = trimmed_out != what.starts_with("a trim of");
                let ex = walled(wall, out, [3.0, 3.0], [0.0, 2.0], [true, false]);
                let turned = imported(&ex).is_ok_and(|b| {
                    let turned = |n: &Note| matches!(n, Note::TurnedFace { .. });
                    b.notes.iter().any(turned)
                });
                match solid(&ex) {
                    Ok((3, v)) if (v - 18.0 * PI).abs() < 1e-6 && !turned => {}
                    got => missed.push(format!(
                        "{what}, swept {swept}, senses {senses:?}: {got:?}, turned {turned}"
                    )),
                }
            }
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// `basis` trimmed to a whole turn and 4 mm of its height, run the way of `senses`.
fn trim(w: &mut W, basis: u64, senses: [bool; 2]) -> u64 {
    let [u, v] = senses.map(flag);
    w.add(format!(
        "RECTANGULAR_TRIMMED_SURFACE('',#{basis},0.,{TAU:?},0.,4.,{u},{v})"
    ))
}
