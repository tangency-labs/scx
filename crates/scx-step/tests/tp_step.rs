// Written for solidcorex. Apache-2.0.
//! The analytic build on cases the pin's topology and assembly tests pose, judged against
//! closed forms (research 81 §27, TP-step-a): a cylinder under an uncertainty wider than its
//! radius, a line whose parameter scale is huge, two nested loops of nearly one size, a dome
//! and a rod's cap on spheres of every frame, faces the read seams (bands, caps, poles and
//! apexes reached by a `VERTEX_LOOP`), `ORIENTED_FACE`s in a shell, the kinds and shapes the
//! build still waits on or refuses, and a file hostile at each reference. The files are written
//! here entity by entity.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    dead_code
)]

use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::{Exchange, parse};
use scx_step::{
    BuildError, Built, GapKind, Note, Numbering, OldFace, ReadOptions, SolidOrSheet, Unresolved,
    Waits, build, import, read,
};

#[path = "tp_step/places.rs"]
mod places;

type V = [f64; 3];

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

fn sub3(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn neg(a: V) -> V {
    [-a[0], -a[1], -a[2]]
}

fn b(x: bool) -> &'static str {
    if x { ".T." } else { ".F." }
}

fn list(ids: &[u64]) -> String {
    ids.iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// Writes a STEP data section one entity at a time.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
}

impl W {
    /// The body of entity `id` as written (after `#id=`, without the `;`).
    fn text(&self, id: u64) -> String {
        let tag = format!("#{id}=");
        self.s
            .lines()
            .find_map(|l| l.strip_prefix(tag.as_str()))
            .map(|b| b.trim_end_matches(';').to_string())
            .unwrap_or_default()
    }
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn pt(&mut self, p: V) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        ))
    }
    fn dir(&mut self, d: V) -> u64 {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            real(d[0]),
            real(d[1]),
            real(d[2])
        ))
    }
    fn axis(&mut self, o: V, z: V, x: V) -> u64 {
        let (o, z, x) = (self.pt(o), self.dir(z), self.dir(x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn vertex(&mut self, p: V) -> u64 {
        let p = self.pt(p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    /// A line edge from `a` to `b`; with `same_sense` false its LINE runs from b to a.
    fn line_edge(&mut self, (va, pa): (u64, V), (vb, pb): (u64, V), same_sense: bool) -> u64 {
        let (o, d) = if same_sense {
            (pa, sub3(pb, pa))
        } else {
            (pb, sub3(pa, pb))
        };
        let (o, d) = (self.pt(o), self.dir(d));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{o},#{v})"));
        self.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},{})", b(same_sense)))
    }
    fn circle(&mut self, c: V, z: V, x: V, r: f64) -> u64 {
        let a = self.axis(c, z, x);
        self.add(format!("CIRCLE('',#{a},{})", real(r)))
    }
    fn oe(&mut self, edge: u64, orientation: bool) -> u64 {
        self.add(format!("ORIENTED_EDGE('',*,*,#{edge},{})", b(orientation)))
    }
    fn bound(&mut self, oes: &[u64], outer: bool, orientation: bool) -> u64 {
        let l = self.add(format!("EDGE_LOOP('',({}))", list(oes)));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(format!("{kind}('',#{l},{})", b(orientation)))
    }
    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let a = self.axis(o, z, x);
        self.add(format!("PLANE('',#{a})"))
    }
    fn face(&mut self, bounds: &[u64], surface: u64, same_sense: bool) -> u64 {
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            list(bounds),
            b(same_sense)
        ))
    }
    /// The file: millimetres, radians, an uncertainty of 1e-7 mm, every item in one
    /// representation.
    fn file(self, items: &[u64]) -> Exchange {
        self.file_in(items, 1e-7, false)
    }

    /// [`W::file`] with the file's uncertainty (in the file's unit) and its length unit the
    /// inch when `inch`.
    fn file_in(mut self, items: &[u64], uncertainty: f64, inch: bool) -> Exchange {
        self.rep(items, uncertainty, inch);
        exchange(&self.s)
    }

    /// [`W::file`] with the representation the shape of one part.
    fn part(mut self, items: &[u64]) -> Exchange {
        let rep = self.rep(items, 1e-7, false);
        let app = self.add("APPLICATION_CONTEXT('')");
        let ctx = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let product = self.add("PRODUCT('p','p','',())");
        let formation = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let pd = self.add(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{ctx})"
        ));
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
        exchange(&self.s)
    }

    /// The shape representation of `items`, with its context; its id.
    fn rep(&mut self, items: &[u64], uncertainty: f64, inch: bool) -> u64 {
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let l = if inch {
            let m = self.add(format!(
                "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{mm})"
            ));
            let d = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
            self.add(format!(
                "(CONVERSION_BASED_UNIT('INCH',#{m})LENGTH_UNIT()NAMED_UNIT(#{d}))"
            ))
        } else {
            mm
        };
        let a = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let u = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{l},'distance_accuracy_value','')",
            real(uncertainty)
        ));
        let c = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{l},#{a}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{c})",
            list(items)
        ))
    }
}

fn exchange(data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

/// How a box is written.
#[derive(Clone, Copy, Default)]
struct BoxStyle {
    /// Every other face on a plane facing into the box, with same_sense .F.
    flip_faces: bool,
    /// Every other edge with same_sense .F. (its line running from its end to its start).
    flip_edges: bool,
    /// Every face's bound written the other way round with orientation .F.
    flip_bounds: bool,
    /// One face's same_sense written wrong (its plane facing in, same_sense .T.).
    wrong_face: bool,
    /// One edge's same_sense written wrong (its line running from start to end, same_sense .F.).
    wrong_edge: bool,
    /// The first edge starts at a second VERTEX_POINT at its first corner's point moved by
    /// the given distance along x (0 for the same point).
    dup_vertex: Option<f64>,
    /// Corner 0's VERTEX_POINT written the given distance along x off the corner its edges'
    /// lines run through.
    off_vertex: Option<f64>,
    /// The first edge (along y at x = lo, z = hi) written as a cubic B-spline whose poles run
    /// `off` mm along -x from the edge's line, its two inner poles a further `bow` mm along -x,
    /// evenly from `from` to `to` along the edge (0 at its start vertex, 1 at its end).
    spline_edge: Option<(f64, f64, [f64; 2])>,
    /// Every LINE starts this distance behind its edge, with unit direction (a producer that
    /// holds a line from far off along it, as FreeCAD does; #30403).
    far_line: Option<f64>,
}

/// The box from `lo` to `hi`: its faces (outward normals), with the extra inner bounds of
/// its top and bottom faces written by `inner` (given the face's axis sign).
fn box_faces(
    w: &mut W,
    lo: V,
    hi: V,
    style: BoxStyle,
    inner: &mut dyn FnMut(&mut W, f64) -> Vec<u64>,
) -> Vec<u64> {
    let corner = |i: usize| {
        [
            if i & 1 == 0 { lo[0] } else { hi[0] },
            if i & 2 == 0 { lo[1] } else { hi[1] },
            if i & 4 == 0 { lo[2] } else { hi[2] },
        ]
    };
    let vs: Vec<(u64, V)> = (0..8)
        .map(|i| {
            let mut at = corner(i);
            if i == 0 {
                at[0] += style.off_vertex.unwrap_or(0.0);
            }
            (w.vertex(at), corner(i))
        })
        .collect();
    let mut edges: std::collections::BTreeMap<(usize, usize), u64> = Default::default();
    let mut faces = Vec::new();
    let mut count = 0;
    for a in 0..3 {
        for side in [false, true] {
            let (bx, cx) = ((a + 1) % 3, (a + 2) % 3);
            let bit = |axis: usize| 1usize << axis;
            let base = if side { bit(a) } else { 0 };
            let mut ring = [
                base,
                base | bit(bx),
                base | bit(bx) | bit(cx),
                base | bit(cx),
            ];
            if !side {
                ring.reverse();
            }
            let mut oes = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let key = (p.min(q), p.max(q));
                let e = if let Some(e) = edges.get(&key) {
                    *e
                } else {
                    let n = edges.len();
                    let flip = style.flip_edges && n % 2 == 1;
                    let e = if style.wrong_edge && n == 3 {
                        // Its line runs from start to end, but it says it runs against it.
                        let (va, pa) = vs[key.0];
                        let (vb, pb) = vs[key.1];
                        let (o, d) = (w.pt(pa), w.dir(sub3(pb, pa)));
                        let v = w.add(format!("VECTOR('',#{d},1.)"));
                        let l = w.add(format!("LINE('',#{o},#{v})"));
                        w.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},.F.)"))
                    } else if let Some((off, bow, [from, to])) =
                        style.spline_edge.filter(|_| n == 0)
                    {
                        let (va, pa) = vs[key.0];
                        let (vb, pb) = vs[key.1];
                        let poles: Vec<u64> = (0..4u32)
                            .map(|k| {
                                let t = from + (to - from) * f64::from(k) / 3.0;
                                let x = off + if k == 1 || k == 2 { bow } else { 0.0 };
                                w.pt([
                                    pa[0] + t * (pb[0] - pa[0]) - x,
                                    pa[1] + t * (pb[1] - pa[1]),
                                    pa[2] + t * (pb[2] - pa[2]),
                                ])
                            })
                            .collect();
                        let c = w.add(format!(
                            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)",
                            list(&poles)
                        ));
                        w.add(format!("EDGE_CURVE('',#{va},#{vb},#{c},.T.)"))
                    } else if let Some(off) = style.dup_vertex.filter(|_| n == 0) {
                        let at = [vs[key.0].1[0] + off, vs[key.0].1[1], vs[key.0].1[2]];
                        let twin = (w.vertex(at), at);
                        w.line_edge(twin, vs[key.1], !flip)
                    } else if let Some(far) = style.far_line {
                        let (va, pa) = vs[key.0];
                        let (vb, pb) = vs[key.1];
                        let d = sub3(pb, pa);
                        let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                        let origin: V = std::array::from_fn(|i| pa[i] - far * d[i] / length);
                        let (o, dir) = (w.pt(origin), w.dir(d));
                        let v = w.add(format!("VECTOR('',#{dir},1.)"));
                        let l = w.add(format!("LINE('',#{o},#{v})"));
                        w.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},.T.)"))
                    } else {
                        w.line_edge(vs[key.0], vs[key.1], !flip)
                    };
                    edges.insert(key, e);
                    e
                };
                oes.push(w.oe(e, p == key.0));
            }
            let mut normal = [0.0; 3];
            normal[a] = if side { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[bx] = 1.0;
            let mut center = [
                0.5 * (lo[0] + hi[0]),
                0.5 * (lo[1] + hi[1]),
                0.5 * (lo[2] + hi[2]),
            ];
            center[a] = if side { hi[a] } else { lo[a] };
            let mut bounds = if style.flip_bounds {
                let rev: Vec<u64> = oes
                    .iter()
                    .rev()
                    .map(|&oe| {
                        // The same edges, the other way round.
                        let line =
                            w.s.lines()
                                .find(|l| l.starts_with(&format!("#{oe}=")))
                                .unwrap()
                                .to_string();
                        let flipped = if line.ends_with(".T.);") {
                            line.replace(".T.);", ".F.);")
                        } else {
                            line.replace(".F.);", ".T.);")
                        };
                        let body = flipped.split_once('=').unwrap().1.trim_end_matches(';');
                        w.add(body)
                    })
                    .collect();
                vec![w.bound(&rev, true, false)]
            } else {
                vec![w.bound(&oes, true, true)]
            };
            if a == 2 {
                bounds.extend(inner(w, normal[2]));
            }
            let flip = style.flip_faces && count % 2 == 1;
            let wrong = style.wrong_face && count == 4;
            let plane = w.plane(center, if flip || wrong { neg(normal) } else { normal }, x);
            faces.push(w.face(&bounds, plane, !flip));
            count += 1;
        }
    }
    faces
}

fn closed_shell(w: &mut W, faces: &[u64]) -> u64 {
    w.add(format!("CLOSED_SHELL('',({}))", list(faces)))
}

fn cube(style: BoxStyle) -> Exchange {
    let mut w = W::default();
    let faces = box_faces(&mut w, [0.0; 3], [10.0, 20.0, 30.0], style, &mut |_, _| {
        Vec::new()
    });
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    w.file(&[solid])
}

/// The file's one body, built in a document at the default resolution.
fn try_built(ex: &Exchange) -> Result<Built, BuildError> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// [`try_built`] read under `opts`.
fn try_built_with(ex: &Exchange, opts: &ReadOptions) -> Result<Built, BuildError> {
    let r = read(ex, opts).unwrap();
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// [`try_built`] in a document of resolution `res` mm.
fn try_built_at(ex: &Exchange, res: f64) -> Result<Built, BuildError> {
    use scx_num::units::{Length, Resolution};
    let r = read(ex, &ReadOptions::default()).unwrap();
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(res)).unwrap());
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// The file's one body, built, with no findings and nothing raised.
#[track_caller]
fn built(ex: &Exchange) -> Built {
    clean(try_built(ex))
}

/// [`built`], numbered as 0.8.0 did.
#[track_caller]
fn built_as_0_8(ex: &Exchange) -> Built {
    let opts = ReadOptions::default().numbering_by(Numbering::V0_8);
    clean(try_built_with(ex, &opts))
}

/// `b`, with no findings and nothing raised.
#[track_caller]
fn clean(b: Result<Built, BuildError>) -> Built {
    let b = b.unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    b
}

/// [regions, shells, faces, edges, vertices]. A solid's closed shell is two shells, one
/// each side: the outside's and the material's (a void's, the cavity's and the lining).
fn counts(b: &Built) -> [usize; 5] {
    let body = &b.body;
    [
        body.regions().len(),
        body.shells().len(),
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// The solid regions' volume; `volume` refuses a body set inside out, so a value is also
/// the proof every shell faces away from its material.
fn vol(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sheet_area(b: &Built) -> f64 {
    area(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{got} against {want}"
    );
}

/// The cylinder of radius `r` from z0 to z1 about (cx, cy): its vertices on the seam at
/// angle 0, its circles (counter-clockwise about +z) and its seam line (upwards).
struct Cyl {
    circles: [u64; 2],
    seam: u64,
    surface: u64,
}

fn cylinder(w: &mut W, c: [f64; 2], r: f64, z: [f64; 2]) -> Cyl {
    let p = |h: f64| [c[0] + r, c[1], h];
    let (v0, v1) = (w.vertex(p(z[0])), w.vertex(p(z[1])));
    let circle = |w: &mut W, v: u64, h: f64| {
        let k = w.circle([c[0], c[1], h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let circles = [circle(w, v0, z[0]), circle(w, v1, z[1])];
    let seam = w.line_edge((v0, p(z[0])), (v1, p(z[1])), true);
    let a = w.axis([c[0], c[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    Cyl {
        circles,
        seam,
        surface,
    }
}

/// The cylinder's side as a face whose normal points out of the cylinder (`outward`) or
/// into it.
fn side(w: &mut W, c: &Cyl, outward: bool) -> u64 {
    let [b, t] = c.circles;
    // Counter-clockwise in (angle, height): about the outward normal.
    let ring = [(b, true), (c.seam, true), (t, false), (c.seam, false)];
    let oes: Vec<u64> = if outward {
        ring.iter().map(|&(e, o)| w.oe(e, o)).collect()
    } else {
        ring.iter().rev().map(|&(e, o)| w.oe(e, !o)).collect()
    };
    let bound = w.bound(&oes, true, true);
    w.face(&[bound], c.surface, outward)
}

/// The cylinder body: radius `r`, height `h`, about (0, 0), its end caps on planes.
fn cylinder_body(w: &mut W, r: f64, h: f64) -> u64 {
    let c = cylinder(w, [0.0, 0.0], r, [0.0, h]);
    let side_face = side(w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(w, &[bottom, side_face, top]);
    w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"))
}

/// The pin's `a_whole_turns_box_is_the_turn_from_its_seam_whichever_side_its_edges_end`
/// (#25083), through a file: a cylinder of radius 2 and height 1.5 whose seam is the ruling at
/// angle 0, one of its rims starting `off` rad round from the seam (its vertex written up to
/// 8e-6 mm from the seam's end, under the file's 1e-5 mm). Whichever rim and whichever side,
/// it builds the closed cylinder with nothing found and the volume of its closed form; in the
/// pin a rim 1e-9 rad before the seam turned the face's frame there and the check failed the
/// face on a near miss of its seam.
#[test]
fn a_cylinder_whose_rim_starts_a_hair_off_its_seam_is_the_cylinder() {
    let (r, h) = (2.0, 1.5);
    for off in [1e-9, -1e-9, 6e-7, -6e-7, 4e-6, -4e-6] {
        for upper in [false, true] {
            let mut w = W::default();
            let at = |a: f64, z: f64| [r * fmath::cos(a), r * fmath::sin(a), z];
            let (a0, a1) = if upper { (0.0, off) } else { (off, 0.0) };
            let (v0, v1) = (w.vertex(at(a0, 0.0)), w.vertex(at(a1, h)));
            let rim = |w: &mut W, v: u64, z: f64| {
                let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
                w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
            };
            let (b, t) = (rim(&mut w, v0, 0.0), rim(&mut w, v1, h));
            let seam = w.line_edge((v0, at(0.0, 0.0)), (v1, at(0.0, h)), true);
            let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
            let side = side(
                &mut w,
                &Cyl {
                    circles: [b, t],
                    seam,
                    surface,
                },
                true,
            );
            let ob = w.oe(b, false);
            let bb = w.bound(&[ob], true, true);
            let pb = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let bottom = w.face(&[bb], pb, false);
            let ot = w.oe(t, true);
            let tb = w.bound(&[ot], true, true);
            let pt = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let top = w.face(&[tb], pt, true);
            let shell = closed_shell(&mut w, &[bottom, side, top]);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
            let s = built(&w.file_in(&[solid], 1e-5, false));
            assert_eq!(s.kind, SolidOrSheet::Solid, "{off} {upper}");
            assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{off} {upper}");
            let want = PI * r * r * h;
            assert!(
                (vol(&s) - want).abs() < 1e-6 * want,
                "{off} {upper}: {}",
                vol(&s)
            );
        }
    }
}

/// A uncertainty wider than the whole part is the file's own statement: a cylinder 0.05 mm in
/// radius and 0.1 mm tall under an uncertainty of 0.01 and of 0.005 mm is still that
/// cylinder, with the volume of its closed form, never a prism or a body the accuracy swallows.
#[test]
fn a_small_cylinder_under_a_coarse_uncertainty_keeps_its_volume() {
    for uncertainty in [0.01, 0.005, 1e-7] {
        let mut w = W::default();
        let solid = cylinder_body(&mut w, 0.05, 0.1);
        let ex = w.file_in(&[solid], uncertainty, false);
        let s = try_built(&ex).unwrap_or_else(|e| panic!("{uncertainty}: {e} ({})", e.name()));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{uncertainty}");
        let want = PI * 0.05 * 0.05 * 0.1;
        assert!(
            (vol(&s) - want).abs() < 1e-9 * want,
            "{uncertainty}: {} against {want}",
            vol(&s)
        );
    }
}

/// A quarter of a cylinder 0.05 mm in radius, a sheet 1 mm long, under an uncertainty of 0.1 mm,
/// twice its radius: its area is the quarter turn times radius times length.
#[test]
fn a_round_thinner_than_the_uncertainty_is_still_its_area() {
    let r = 0.05;
    let mut w = W::default();
    let (p0, p1, p2, p3) = ([r, 0.0, 0.0], [r, 1.0, 0.0], [0.0, 1.0, r], [0.0, 0.0, r]);
    let v: Vec<u64> = [p0, p1, p2, p3].iter().map(|&p| w.vertex(p)).collect();
    // The cylinder's frame: axis -y, angle 0 on +x, a quarter turn on +z.
    let (axis, x) = ([0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let along = w.line_edge((v[0], p0), (v[1], p1), true);
    let k1 = w.circle([0.0, 1.0, 0.0], axis, x, r);
    let far = w.add(format!("EDGE_CURVE('',#{},#{},#{k1},.T.)", v[1], v[2]));
    let back = w.line_edge((v[2], p2), (v[3], p3), true);
    let k0 = w.circle([0.0; 3], axis, x, r);
    let near_arc = w.add(format!("EDGE_CURVE('',#{},#{},#{k0},.T.)", v[0], v[3]));
    let a = w.axis([0.0; 3], axis, x);
    let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let uses = [
        w.oe(along, true),
        w.oe(far, true),
        w.oe(back, true),
        w.oe(near_arc, false),
    ];
    let bound = w.bound(&uses, true, true);
    let face = w.face(&[bound], cylinder, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    let s = try_built(&w.file_in(&[model], 0.1, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(&s), [1, 1, 1, 4, 4]);
    let want = 0.5 * PI * r * 1.0;
    assert!(
        (sheet_area(&s) - want).abs() < 1e-6 * want,
        "{} against {want}",
        sheet_area(&s)
    );
}

/// A line's parameter scale is the file's own number: the same cube written with every
/// `VECTOR` of magnitude 1, 1e8 and 1e-8 is one and the same body, since an edge is bounded
/// by its vertices. A magnitude of 1e13 is past the reader's bound on a number (1e9): the file
/// is refused at the read with a typed cause, not built on a curve no edge can use.
#[test]
fn a_line_edge_does_not_depend_on_its_parameter_scale() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    let items = [solid];
    let rep = w.rep(&items, 1e-7, false);
    let _ = rep;
    let text = w.s.clone();
    let mut first: Option<String> = None;
    for magnitude in ["1.", "1.E8", "1.E-8"] {
        let scaled: String = text
            .lines()
            .map(|l| {
                if l.contains("=VECTOR(") {
                    l.replacen(",1.);", &format!(",{magnitude});"), 1)
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        assert!(magnitude == "1." || scaled != text, "the edit applied");
        let s = built(&exchange(&format!("{scaled}\n")));
        assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{magnitude}");
        near(vol(&s), 6000.0);
        let shape = format!("{:?}", s.body);
        match &first {
            None => first = Some(shape),
            Some(f) => assert_eq!(&shape, f, "{magnitude}"),
        }
    }
    let huge = text
        .lines()
        .map(|l| {
            if l.contains("=VECTOR(") {
                l.replacen(",1.);", ",1.E13);", 1)
            } else {
                l.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let ex = exchange(&format!("{huge}\n"));
    assert!(try_built(&ex).is_err());
}

/// A tube whose two circles are 0.05 mm apart at a radius of 1550 mm, with every bound
/// written `FACE_BOUND` and the hole first: no bound is marked outer, so the outer loop is the
/// one whose region alone is bounded, however near in size the two are. The volume is the
/// annulus times the height.
#[test]
fn nested_loops_of_nearly_one_size_are_told_apart_without_a_mark() {
    let (ro, ri, h) = (1550.0, 1549.95, 10.0);
    let mut w = W::default();
    let outer = cylinder(&mut w, [0.0, 0.0], ro, [0.0, h]);
    let inner = cylinder(&mut w, [0.0, 0.0], ri, [0.0, h]);
    let wall_out = side(&mut w, &outer, true);
    let wall_in = side(&mut w, &inner, false);
    // Top (normal +z): the outer circle counter-clockwise, the hole clockwise.
    let (o_top, i_top) = (w.oe(outer.circles[1], true), w.oe(inner.circles[1], false));
    let (b_hole, b_out) = (
        w.bound(&[i_top], false, true),
        w.bound(&[o_top], false, true),
    );
    let top_plane = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[b_hole, b_out], top_plane, true);
    // Bottom (normal -z, from a +z plane with same_sense false).
    let (o_bot, i_bot) = (w.oe(outer.circles[0], false), w.oe(inner.circles[0], true));
    let (b_hole, b_out) = (
        w.bound(&[i_bot], false, true),
        w.bound(&[o_bot], false, true),
    );
    let bottom_plane = w.plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[b_hole, b_out], bottom_plane, false);
    let shell = closed_shell(&mut w, &[top, bottom, wall_out, wall_in]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(counts(&s), [2, 2, 4, 6, 4]);
    let want = PI * (ro * ro - ri * ri) * h;
    assert!(
        (vol(&s) - want).abs() < 1e-7 * want,
        "{} against {want}",
        vol(&s)
    );
}

/// A rod 25 mm long capped by a half sphere, and a cylinder capped by a dome: the cap's rim is
/// a great circle, so it runs through both poles of the sphere when the sphere's axis lies in
/// the rim's plane. Whatever the sphere's axis and reference direction, the solid is the rod
/// plus half a ball: `pi r^2 h + 2/3 pi r^3` in volume and `2 pi r h + 3 pi r^2` in area.
fn capped_rod(r: f64, h: f64, cap_axis: V, cap_ref: V) -> Exchange {
    capped_rod_with(r, h, cap_axis, cap_ref, false)
}

/// [`capped_rod`], the cap also bounded by a `VERTEX_LOOP` at its sphere's pole on the dome's
/// side (`pole_loop`; the sphere's axis then runs along the rod).
fn capped_rod_with(r: f64, h: f64, cap_axis: V, cap_ref: V, pole_loop: bool) -> Exchange {
    let (w, solid) = capped_rod_written(r, h, cap_axis, cap_ref, pole_loop);
    w.file(&[solid])
}

/// [`capped_rod_with`] as written so far, and its solid's entity.
fn capped_rod_written(r: f64, h: f64, cap_axis: V, cap_ref: V, pole_loop: bool) -> (W, u64) {
    let x = [1.0, 0.0, 0.0];
    let mut w = W::default();
    let (vb, vt) = (w.vertex([0.0, 0.0, r]), w.vertex([h, 0.0, r]));
    let kb = w.circle([0.0; 3], x, [0.0, 0.0, 1.0], r);
    let kt = w.circle([h, 0.0, 0.0], x, [0.0, 0.0, 1.0], r);
    let bottom = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let top = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let seam = w.line_edge((vb, [0.0, 0.0, r]), (vt, [h, 0.0, r]), true);
    let a = w.axis([0.0; 3], x, [0.0, 0.0, 1.0]);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let uses = [
        w.oe(bottom, true),
        w.oe(seam, true),
        w.oe(top, false),
        w.oe(seam, false),
    ];
    let bx = w.bound(&uses, true, true);
    let wall = w.face(&[bx], cyl, true);
    let plane = w.plane([0.0; 3], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let o = w.oe(bottom, false);
    let bx = w.bound(&[o], true, true);
    let base = w.face(&[bx], plane, true);
    let a = w.axis([h, 0.0, 0.0], cap_axis, cap_ref);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},{})", real(r)));
    let o = w.oe(top, true);
    let bx = w.bound(&[o], true, true);
    let cap = if pole_loop {
        let at = [h + r, 0.0, 0.0];
        let pole = w.vertex(at);
        let vl = w.add(format!("VERTEX_LOOP('',#{pole})"));
        let point = w.add(format!("FACE_BOUND('',#{vl},.T.)"));
        w.face(&[bx, point], sphere, true)
    } else {
        w.face(&[bx], sphere, true)
    };
    let shell = closed_shell(&mut w, &[wall, base, cap]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('rod',#{shell})"));
    (w, solid)
}

fn check_cap(axis: V, reference: V) -> Result<(), String> {
    check_rod(&capped_rod(1.0, 25.0, axis, reference), axis, reference)
}

fn check_rod(ex: &Exchange, axis: V, reference: V) -> Result<(), String> {
    let (r, h) = (1.0, 25.0);
    let want_v = PI * r * r * h + 2.0 / 3.0 * PI * r * r * r;
    let want_a = 2.0 * PI * r * h + 3.0 * PI * r * r;
    let s = try_built(ex).map_err(|e| format!("{axis:?} {reference:?}: {e} ({})", e.name()))?;
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    assert!(
        (vol(&s) - want_v).abs() < 1e-6 * want_v,
        "{axis:?} {reference:?}: {} against {want_v}",
        vol(&s)
    );
    assert!(
        (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
        "{axis:?} {reference:?}: {} against {want_a}",
        sheet_area(&s)
    );
    Ok(())
}

/// The sphere's axis along the rod: the rim is the sphere's equator and clears both poles, and
/// the cap's one loop winds round the sphere's axis with no seam edge in the file (ISO
/// 10303-42 asks for none). The read adds a meridian from the rim's vertex to the pole on the
/// dome's side, and the solid is the rod plus half a ball in each frame, the dome north or
/// south of the sphere's equator.
#[test]
fn a_half_sphere_cap_whose_rim_clears_the_poles_is_half_a_ball() {
    let (x, z, y) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let mx = [-1.0, 0.0, 0.0];
    for (axis, reference) in [(x, z), (x, y), (mx, z), (mx, y), (x, [0.0, -0.6, 0.8])] {
        check_cap(axis, reference).unwrap();
    }
}

/// The cap bounded by its rim and a `VERTEX_LOOP` at its sphere's pole (an exporter's way of
/// saying the face reaches the pole): the seam runs from the rim to the loop's vertex, and the
/// solid is the rod plus half a ball.
#[test]
fn a_half_sphere_cap_with_a_vertex_loop_at_its_pole_is_half_a_ball() {
    let (x, z, y) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    for (axis, reference) in [(x, z), (x, y)] {
        check_rod(
            &capped_rod_with(1.0, 25.0, axis, reference, true),
            axis,
            reference,
        )
        .unwrap();
    }
}

/// The sphere's axis across the rod: the rim is a great circle through both poles. The read
/// splits the rim at the poles it crosses (in the wall too, which shares it), and the solid
/// is the rod plus half a ball in each frame.
#[test]
fn a_half_sphere_cap_is_half_a_ball_when_its_rim_runs_through_both_poles() {
    let (x, z, y) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    for (axis, reference) in [(z, x), (y, x), (z, y), ([0.0, -0.6, 0.8], x)] {
        check_cap(axis, reference).unwrap();
    }
}

/// The pin's `through_at` (#16808 `split_at_poles`): the rim through both poles written as a
/// spline, four rational quadratic quarters of the circle from its vertex at (25, 0, 1). The
/// pin finds where any edge passes a pole by golden-section search on its distance; scx
/// splits where the certified chart walk of the edge's pcurve proves it crosses the axis
/// ([`scx_surface::PcurveError::CrossesPole`]), whatever the curve's kind. The solid is the
/// rod plus half a ball, as with the circle rim.
#[test]
fn a_half_sphere_cap_whose_spline_rim_runs_through_both_poles_is_half_a_ball() {
    let (r, h) = (1.0, 25.0);
    for (axis, reference) in [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
    ] {
        let (mut w, solid) = capped_rod_written(r, h, axis, reference, false);
        let top =
            w.s.lines()
                .filter(|l| l.contains("=CIRCLE("))
                .nth(1)
                .unwrap()
                .to_string();
        let id = top.split_once('=').unwrap().0.to_string();
        // In the circle's plane x = 25, from +z (its vertex) through -y, -z and +y.
        let corners = [
            (1.0, 0.0),
            (1.0, -1.0),
            (0.0, -1.0),
            (-1.0, -1.0),
            (-1.0, 0.0),
            (-1.0, 1.0),
            (0.0, 1.0),
            (1.0, 1.0),
            (1.0, 0.0),
        ];
        let pts: Vec<String> = corners
            .iter()
            .map(|&(z, y)| format!("#{}", w.pt([h, r * y, r * z])))
            .collect();
        let ws: Vec<String> = (0..9)
            .map(|i| {
                real(if i % 2 == 0 {
                    1.0
                } else {
                    std::f64::consts::FRAC_1_SQRT_2
                })
            })
            .collect();
        let spline = format!(
            "{id}=(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)\
             CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))\
             REPRESENTATION_ITEM(''));",
            pts.join(","),
            ws.join(",")
        );
        w.s = w.s.replace(top.as_str(), &spline);
        check_rod(&w.file(&[solid]), axis, reference).unwrap();
    }
}

/// The line of `text` that defines entity `#id`.
fn entity_line(text: &str, id: &str) -> String {
    let head = format!("#{id}=");
    text.lines()
        .find(|l| l.starts_with(&head))
        .unwrap_or_else(|| panic!("no #{id}"))
        .to_string()
}

/// The `n`th `#` reference in the entity line `line` (0: the entity's own id).
fn reference(line: &str, n: usize) -> String {
    line.split('#')
        .nth(n + 1)
        .unwrap()
        .chars()
        .take_while(char::is_ascii_digit)
        .collect()
}

/// The capped rod of radius `r` and length `h` with its cap's sphere written off the rim:
/// radius `r + gap`, centred `off` behind the rim's plane (at `x = h - off`), its axis along
/// `axis`, read at the file's uncertainty `within`. The body must read as a clean solid
/// (build and feature check), and its volume, at `RelAccuracy` 1e-10, must be the rod plus
/// the sphere's part past the plane `x = h` (within `1e-5` of it: the cap's rim is not
/// quite the sphere's circle there). Every raise is the split vertex's gap from the rim's
/// ends or the pole meridian's from the rim, none past 1.5 times the rim's distance from
/// the pole in space (the stand-off and the pass together; the pin raises its split
/// vertex's tolerance to 1.5 times its gap). Gives the counts.
fn cap_off_its_rim(off: f64, gap: f64, axis: V) -> [usize; 5] {
    let (r, h, within) = (35.5, 25.0, 4.69e-5);
    let (mut w, solid) = capped_rod_written(r, h, axis, [1.0, 0.0, 0.0], false);
    let sphere =
        w.s.lines()
            .find(|l| l.contains("=SPHERICAL_SURFACE("))
            .unwrap()
            .to_string();
    let place = entity_line(&w.s, &reference(&sphere, 1));
    let origin = entity_line(&w.s, &reference(&place, 1));
    let id = reference(&origin, 0);
    let moved = format!("#{id}=CARTESIAN_POINT('',({},0.,0.));", real(h - off));
    w.s = w.s.replace(origin.as_str(), &moved);
    let wider = sphere.replace(&format!(",{});", real(r)), &format!(",{});", real(r + gap)));
    assert_ne!(wider, sphere);
    w.s = w.s.replace(sphere.as_str(), &wider);
    let s = try_built(&w.file_in(&[solid], within, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    let feature = {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::check(&s.body, &mut cx, scx_check::Scope::Feature).unwrap()
    };
    assert!(
        feature.is_clean(),
        "{:?} {:?}",
        feature.list,
        feature.undecided
    );
    // The cap: the sphere's part past the plane `x = h`, `off` in front of its centre.
    let big = r + gap;
    let k = big - off;
    let want = PI * r * r * h + PI * k * k * (3.0 * big - k) / 3.0;
    assert!(
        (vol(&s) - want).abs() < 1e-5 * want,
        "{} against {want}",
        vol(&s)
    );
    let pass = fmath::hypot(off, gap);
    for r in &s.raised {
        assert!(
            matches!(r.gap, GapKind::VertexToEdge | GapKind::PcurveToEdge) && r.after <= 1.5 * pass,
            "{r:?} past {pass}"
        );
    }
    counts(&s)
}

/// PF3603 (SolidCraft's TvcMountC): a hemisphere's rim, a circle on a plane through its
/// sphere's poles with its one vertex at the north pole, that passes both poles off them in
/// space by a little more than the allowance and on the face by less. The cap's sphere,
/// radius `r` plus `3.3e-5`, is centred `3.45e-5` behind the rim's plane, so the poles lie
/// outside the cap: the rim stands `3.3e-5` off the sphere and passes each pole `4.8e-5`
/// off in space (the hypotenuse), past the file's `4.69e-5`, while its projection onto the
/// sphere passes `3.45e-5` off. The pin's `through_at` splits an edge passing a pole within
/// the file's tolerance, and its `split_at_poles` puts the new vertex on the pole. Read
/// without the split, the rim's one pcurve (fitted: the curve is off the sphere past the
/// resolution) turned half a period at the south pole within that hair and the check
/// refused the solid (`TrimShape` Sharp at the pole); split there, each half has its own,
/// and the loop turns along the pole's line at the new vertex.
#[test]
fn a_half_sphere_cap_whose_rim_passes_a_pole_within_the_allowance_is_split_there() {
    // The rim in two halves, split at the south pole, with the pole's collapsed edge; the
    // rod's rim and seam as before.
    let c = cap_off_its_rim(3.45e-5, 3.3e-5, [0.0, 0.0, 1.0]);
    assert_eq!(c, [2, 2, 3, 5, 3]);
}

/// PF3678: a cone (radius 1 at its origin, a half angle of a quarter turn, its apex at
/// `z = -1`) cut by the plane `y = 3e-5` beside its axis, in a file of `1e-4`: the face is
/// bounded by the hyperbola the plane cuts (exact on the cone, its vertex `3e-5` off the
/// apex in `y` and `z`, `4.2e-5` in space) and the circle's arc above it, through
/// `y > 0`. The pin's `axis()` gives a cone's apex as a pole, so its `through_at` splits an
/// edge passing it within the file's tolerance clear of its ends and its `split_at_poles`
/// puts the new vertex on the apex. Read so, the hyperbola is two pieces meeting at the
/// apex vertex, the loop turning along the apex's line there, and the face is nearly half
/// the cone: area `pi r l / 2` (`r` 3, slant `l` `3 sqrt 2`) to within the hair.
#[test]
fn a_half_cone_whose_edge_passes_its_apex_within_the_allowance_is_split_there() {
    let off: f64 = 3e-5;
    let r = (9.0 + off * off).sqrt();
    let z = r - 1.0;
    let mut w = W::default();
    let (start, end) = ([3.0, off, z], [-3.0, off, z]);
    let (vs, ve) = (w.vertex(start), w.vertex(end));
    let rim = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
    let half = w.add(format!("EDGE_CURVE('',#{vs},#{ve},#{rim},.T.)"));
    // Centred beside the apex, its real axis up the cone's axis, its plane's normal y: the
    // branch `x = off sinh t`, `z = -1 + off cosh t`.
    let h = w.axis([0.0, off, -1.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let down_up = w.add(format!("HYPERBOLA('',#{h},{},{})", real(off), real(off)));
    let back = w.add(format!("EDGE_CURVE('',#{ve},#{vs},#{down_up},.T.)"));
    let oes = [w.oe(half, true), w.oe(back, true)];
    let bound = w.bound(&oes, true, true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cone = w.add(format!("CONICAL_SURFACE('',#{a},1.,{})", real(PI / 4.0)));
    let face = w.face(&[bound], cone, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('half cone',(#{open}))"));
    let s = built(&w.file_in(&[model], 1e-4, false));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    let want = PI * 3.0 * 3.0 * 2.0_f64.sqrt() / 2.0;
    let got = sheet_area(&s);
    assert!((got - want).abs() < 1e-3, "{got} against {want}");
    // The hyperbola in two pieces meeting at a vertex on the apex itself (the new vertex is
    // the pole; the pieces' ends stand off it by the pass, 4.2e-5).
    assert_eq!(edge_ends(&s).len(), 3, "{:?}", edge_ends(&s));
    assert!(
        points_of(&s)
            .iter()
            .any(|p| p[0].abs() + p[1].abs() + (p[2] + 1.0).abs() < 1e-12),
        "{:?}",
        points_of(&s)
    );
}

/// As [`a_half_sphere_cap_whose_rim_passes_a_pole_within_the_allowance_is_split_there`],
/// the sphere's frame tilted out of the rim's plane (axis `(0, 0.6, 0.8)` and
/// `(0, 0.8, 0.6)`), and a smaller stand-off (`1e-5` behind, `1e-5` wider). With the split
/// vertex left on the rim's own point (off the pole), each half's pcurve turned a quarter
/// period inside it within `1e-7` of the pole's `v`, where the mass integrator's step
/// control failed at `RelAccuracy` 1e-10 (and at 1e-8 for the smaller stand-off), on
/// bodies the reader built cleanly unsplit. The split vertex on the pole gives each half
/// its end on the pole's line, as an exact meridian would.
#[test]
fn a_tilted_half_sphere_cap_passing_a_pole_off_it_keeps_its_volume() {
    for (off, gap, axis) in [
        (3.45e-5, 3.3e-5, [0.0, 0.6, 0.8]),
        (3.45e-5, 3.3e-5, [0.0, 0.8, 0.6]),
        (1e-5, 1e-5, [0.0, 0.6, 0.8]),
    ] {
        cap_off_its_rim(off, gap, axis);
    }
}

/// PF3709 (SolidCraft's TvcMountC): a zone of a ball of radius `r` about `x`, between the
/// planes `x = -a` and `x = 0`, its sphere written as the rational B-spline an exporter
/// gives it, the net turning about `x` from the meridian through `start` (a unit vector
/// square to `x`): its `u` is the turn, its `v` the arc from the small circle to the great
/// one, and its one seam edge, that meridian's arc, is used twice by the zone. The two
/// discs close it.
fn nurbs_zone_about_x(r: f64, a: f64, start: V) -> Exchange {
    let x = [1.0, 0.0, 0.0];
    let side = cross3(x, start);
    let rho = (r * r - a * a).sqrt();
    let mut w = W::default();
    // The net: nine controls round (corners `sqrt 2` out, weights `sqrt 2 / 2`), three
    // along the meridian's arc of `asin(a / r)` (its middle where the tangents meet).
    let half = 0.5 * fmath::asin(a / r);
    let meridian = [
        (-a, rho, 1.0),
        (-a + rho * (r - rho) / a, r, fmath::cos(half)),
        (0.0, r, 1.0),
    ];
    let mut rows = Vec::new();
    let mut weights = Vec::new();
    for i in 0..9 {
        let phi = f64::from(i) * PI / 4.0;
        let (corner, wu) = if i % 2 == 0 {
            (1.0, 1.0)
        } else {
            (2f64.sqrt(), 0.5 * 2f64.sqrt())
        };
        let dir: V = std::array::from_fn(|k| {
            corner * (fmath::cos(phi) * start[k] + fmath::sin(phi) * side[k])
        });
        let mut row = Vec::new();
        let mut wrow = Vec::new();
        for &(h, q, wv) in &meridian {
            let p = std::array::from_fn(|k| h * x[k] + q * dir[k]);
            row.push(format!("#{}", w.pt(p)));
            wrow.push(real(wu * wv));
        }
        rows.push(format!("({})", row.join(",")));
        weights.push(format!("({})", wrow.join(",")));
    }
    let net = w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.U.,.U.,.U.)\
         B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(3,3),(0.,0.25,0.5,0.75,1.),(0.,1.),\
         .UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        rows.join(","),
        weights.join(",")
    ));
    let at = |h: f64, q: f64| -> V { std::array::from_fn(|k| h * x[k] + q * start[k]) };
    let (small, great) = (w.vertex(at(-a, rho)), w.vertex(at(0.0, r)));
    let ks = w.circle([-a, 0.0, 0.0], x, start, rho);
    let kg = w.circle([0.0; 3], x, start, r);
    let rim_small = w.add(format!("EDGE_CURVE('',#{small},#{small},#{ks},.T.)"));
    let rim_great = w.add(format!("EDGE_CURVE('',#{great},#{great},#{kg},.T.)"));
    // The seam: the meridian's arc from the small circle to the great one, a circle about
    // `-side` from `start` (so it turns from `start` toward `x`).
    let km = w.circle([0.0; 3], std::array::from_fn(|k| -side[k]), start, r);
    let seam = w.add(format!("EDGE_CURVE('',#{great},#{small},#{km},.F.)"));
    let uses = [
        w.oe(rim_small, true),
        w.oe(seam, false),
        w.oe(rim_great, false),
        w.oe(seam, true),
    ];
    let bx = w.bound(&uses, true, true);
    let zone = w.face(&[bx], net, true);
    let p = w.plane([0.0; 3], x, start);
    let o = w.oe(rim_great, true);
    let bx = w.bound(&[o], true, true);
    let top = w.face(&[bx], p, true);
    let p = w.plane([-a, 0.0, 0.0], [-1.0, 0.0, 0.0], start);
    let o = w.oe(rim_small, false);
    let bx = w.bound(&[o], true, true);
    let bottom = w.face(&[bx], p, true);
    let shell = closed_shell(&mut w, &[zone, top, bottom]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('zone',#{shell})"));
    w.file_in(&[solid], 1e-7, false)
}

/// PF3709: the zone of [`nurbs_zone_about_x`] read as its sphere keeps the file's seam as
/// the sphere's seam. The sphere is framed on the net's turn (its axis `x`, its seam the
/// net's first meridian, as the pin's `IsNurbSurfaceSphere` frames it on the net's circles),
/// so the seam edge's two uses are a period apart and the feature check is clean. Framed
/// about the world's `z` instead, the seam edge ran inside the face, both uses on one
/// meridian: a slit (`Finding::Slit`), and the great circle ran through that frame's poles.
/// The volume is the zone's, `pi (r^2 a - a^3 / 3)`.
#[test]
fn a_nurbs_sphere_zone_keeps_its_seam_where_the_file_puts_it() {
    let (r, a) = (35.5, 11.75);
    let s45 = 0.5 * 2f64.sqrt();
    for start in [
        [0.0, 0.0, 1.0],
        [0.0, -1.0, 0.0],
        [0.0, s45, -s45],
        [0.0, 0.6, 0.8],
    ] {
        let s = built(&nurbs_zone_about_x(r, a, start));
        assert_eq!(s.kind, SolidOrSheet::Solid);
        let feature = {
            let doc = Document::default();
            let (settings, stop) = (Settings::new(), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::check(&s.body, &mut cx, scx_check::Scope::Feature).unwrap()
        };
        assert!(
            feature.is_clean(),
            "{start:?}: {:?} {:?}",
            feature.list,
            feature.undecided
        );
        // Three faces; the two rims and the seam; their two vertices.
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{start:?}");
        let want = PI * (r * r * a - a * a * a / 3.0);
        assert!(
            (vol(&s) - want).abs() < 1e-8 * want,
            "{start:?}: {} against {want}",
            vol(&s)
        );
    }
}

/// PF3728: a cap of a ball of radius `r` about `x` through the origin, from its pole at
/// `x = -r` up to the latitude `top` (radians, `-pi/2 < top < pi/2`), its sphere written as
/// the rational B-spline an exporter gives it: one turn of nine controls about `x` from the
/// meridian through `start` (a unit vector square to `x`), counter-clockwise about `x` when
/// `ccw`, else clockwise, by three controls along the meridian whose first row is the pole
/// (all nine controls one point). The turn is the net's `u` (its `v` with `swap`). The cap is
/// bounded by its rim and by the seam edge, the first meridian from the pole to the rim, used
/// twice; a disc closes it.
fn nurbs_cap_about_x(r: f64, top: f64, start: V, ccw: bool, swap: bool) -> Exchange {
    let x = [1.0, 0.0, 0.0];
    let side0 = cross3(x, start);
    let side = if ccw { side0 } else { neg(side0) };
    let mut w = W::default();
    // the meridian's arc from the pole (latitude `-pi/2`) to `top`: its middle control where
    // the tangents meet, its weight the half-angle's cosine
    let half = 0.5 * (top + 0.5 * PI);
    let meridian = [
        (-r, 0.0, 1.0),
        (-r, r * fmath::tan(half), fmath::cos(half)),
        (r * fmath::sin(top), r * fmath::cos(top), 1.0),
    ];
    let at = |h: f64, q: f64, phi: f64| -> V {
        std::array::from_fn(|k| {
            h * x[k] + q * (fmath::cos(phi) * start[k] + fmath::sin(phi) * side[k])
        })
    };
    // grid[i][j]: i round, j along the meridian
    let mut grid = Vec::new();
    for i in 0..9 {
        let phi = f64::from(i) * PI / 4.0;
        let (corner, wu) = if i % 2 == 0 {
            (1.0, 1.0)
        } else {
            (2f64.sqrt(), 0.5 * 2f64.sqrt())
        };
        let row: Vec<(u64, f64)> = meridian
            .iter()
            .map(|&(h, q, wv)| (w.pt(at(h, q * corner, phi)), wu * wv))
            .collect();
        grid.push(row);
    }
    let (outer, inner) = if swap { (3, 9) } else { (9, 3) };
    let mut rows = Vec::new();
    let mut weights = Vec::new();
    for a in 0..outer {
        let (ids, ws): (Vec<String>, Vec<String>) = (0..inner)
            .map(|b2| {
                let (id, wt) = if swap { grid[b2][a] } else { grid[a][b2] };
                (format!("#{id}"), real(wt))
            })
            .unzip();
        rows.push(format!("({})", ids.join(",")));
        weights.push(format!("({})", ws.join(",")));
    }
    let (round_m, round_k, arc_m, arc_k) = ("3,2,2,2,3", "0.,0.25,0.5,0.75,1.", "3,3", "0.,1.");
    let (um, uk, vm, vk) = if swap {
        (arc_m, arc_k, round_m, round_k)
    } else {
        (round_m, round_k, arc_m, arc_k)
    };
    let net = w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.U.,.U.,.U.)\
         B_SPLINE_SURFACE_WITH_KNOTS(({um}),({vm}),({uk}),({vk}),\
         .UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        rows.join(","),
        weights.join(",")
    ));
    // the net's normal points out of the ball when its turn and its arc run as `u x v` does
    let outward = ccw ^ swap;
    let (h1, q1) = (r * fmath::sin(top), r * fmath::cos(top));
    let (pole, rim_v) = (w.vertex(at(-r, 0.0, 0.0)), w.vertex(at(h1, q1, 0.0)));
    let kr = w.circle([h1, 0.0, 0.0], x, start, q1);
    let rim = w.add(format!("EDGE_CURVE('',#{rim_v},#{rim_v},#{kr},.T.)"));
    // the seam: the first meridian from the pole to the rim, a circle about `start x x` from
    // `start` (so it turns from `start` toward `x`, through the pole at `-x`)
    let km = w.circle([0.0; 3], cross3(start, x), start, r);
    let seam = w.add(format!("EDGE_CURVE('',#{pole},#{rim_v},#{km},.T.)"));
    let uses = [w.oe(seam, true), w.oe(rim, false), w.oe(seam, false)];
    let bx = w.bound(&uses, true, true);
    let cap = w.face(&[bx], net, outward);
    let p = w.plane([h1, 0.0, 0.0], x, start);
    let o = w.oe(rim, true);
    let bx = w.bound(&[o], true, true);
    let disc = w.face(&[bx], p, true);
    let shell = closed_shell(&mut w, &[cap, disc]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cap',#{shell})"));
    w.file_in(&[solid], 1e-7, false)
}

/// PF3728: the pole cap of [`nurbs_cap_about_x`], whose net has a row collapsed to the pole,
/// is read as its sphere with the file's seam as the sphere's seam, both ways the net turns
/// and with its turn as `u` or `v`. The closed-form axis skips the pole row (it has no arc),
/// as the pin's `sm_TestForIsoCircles` skips a degenerate iso curve, so the sphere is framed
/// on the net's turn (PF3709). With the pole row refusing the axis, the sphere kept the
/// world's `z` frame: its seam ran inside the face (a slit) or the read refused
/// (`step_waits_seamless`). Feature and full checks clean, volume the cap's,
/// `pi (r^2 (h1 - h0) - (h1^3 - h0^3) / 3)` with `h0 = -r`.
#[test]
fn a_nurbs_sphere_cap_on_a_pole_row_keeps_its_seam_where_the_file_puts_it() {
    let s45 = 0.5 * 2f64.sqrt();
    for (r, top) in [(35.5, -0.4), (4.25, 0.9)] {
        let (h0, h1) = (-r, r * fmath::sin(top));
        let want = PI * (r * r * (h1 - h0) - (h1 * h1 * h1 - h0 * h0 * h0) / 3.0);
        for start in [[0.0, 0.0, 1.0], [0.0, s45, -s45], [0.0, 0.6, 0.8]] {
            for (ccw, swap) in [(true, false), (false, false), (true, true), (false, true)] {
                let case = format!("r {r} top {top} start {start:?} ccw {ccw} swap {swap}");
                let s = built(&nurbs_cap_about_x(r, top, start, ccw, swap));
                assert_eq!(s.kind, SolidOrSheet::Solid, "{case}");
                assert!(s.findings.list.is_empty(), "{case}: {:?}", s.findings.list);
                for scope in [scx_check::Scope::Feature, scx_check::Scope::Full] {
                    let doc = Document::default();
                    let (settings, stop) = (Settings::new(), Stop::new());
                    let mut scratch = Scratch::default();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let f = scx_check::check(&s.body, &mut cx, scope).unwrap();
                    assert!(
                        f.is_clean(),
                        "{case} {scope:?}: {:?} {:?}",
                        f.list,
                        f.undecided
                    );
                }
                // Two faces; the rim and the seam; the pole and the rim's vertex.
                assert_eq!(counts(&s), [2, 2, 2, 3, 2], "{case}");
                assert!(
                    (vol(&s) - want).abs() < 1e-8 * want,
                    "{case}: {} against {want}",
                    vol(&s)
                );
            }
        }
    }
}

/// A ball octant of radius 5 (the pin's test): one spherical triangle (a quarter of the
/// equator and two meridians meeting at a vertex on the north pole) and three planar quarter
/// disks, the sphere's frame turned 15° from the first meridian. The pole vertex is written
/// `hair` off the pole, away from the triangle (at 2 rad from the first meridian).
fn octant_off_its_pole(hair: f64) -> Exchange {
    octant_skewed(hair, 15.0, false)
}

/// [`octant_off_its_pole`] in a sphere frame turned `skew_deg` from the first meridian; with
/// `from_pole` the first meridian's edge and circle start at the pole (its interval then
/// starts a hair before the pole), the second's still end there.
fn octant_skewed(hair: f64, skew_deg: f64, from_pole: bool) -> Exchange {
    let r = 5.0_f64;
    let (c, z, u0) = ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let u1 = cross3(z, u0);
    let at = |d: V| [c[0] + r * d[0], c[1] + r * d[1], c[2] + r * d[2]];
    let (e0, e1, pole) = (at(u0), at(u1), at(z));
    let skew = skew_deg.to_radians();
    let xs: V = std::array::from_fn(|i| u0[i] * fmath::cos(skew) - u1[i] * fmath::sin(skew));
    let away: V = std::array::from_fn(|i| fmath::cos(2.0) * u0[i] + fmath::sin(2.0) * u1[i]);
    let off: V = std::array::from_fn(|i| pole[i] + hair * away[i]);
    let mut w = W::default();
    let (vc, v0, v1, vp) = (w.vertex(c), w.vertex(e0), w.vertex(e1), w.vertex(off));
    let l0 = w.line_edge((vc, c), (v0, e0), true);
    let l1 = w.line_edge((vc, c), (v1, e1), true);
    let lz = w.line_edge((vc, c), (vp, pole), true);
    let eq = w.circle(c, z, u0, r);
    let a = w.add(format!("EDGE_CURVE('',#{v0},#{v1},#{eq},.T.)"));
    let m0 = if from_pole {
        // from the pole down to e0: `cos t z + sin t u0`
        let m0c = w.circle(c, u1, z, r);
        w.add(format!("EDGE_CURVE('',#{vp},#{v0},#{m0c},.T.)"))
    } else {
        let m0c = w.circle(c, cross3(u0, z), u0, r);
        w.add(format!("EDGE_CURVE('',#{v0},#{vp},#{m0c},.T.)"))
    };
    let m1c = w.circle(c, cross3(u1, z), u1, r);
    let m1 = w.add(format!("EDGE_CURVE('',#{v1},#{vp},#{m1c},.T.)"));
    let sa = w.axis(c, z, xs);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{sa},{})", real(r)));
    let uses = [w.oe(a, true), w.oe(m1, true), w.oe(m0, from_pole)];
    let bx = w.bound(&uses, true, true);
    let triangle = w.face(&[bx], sphere, true);
    let pl = w.plane(c, neg(z), u0);
    let uses = [w.oe(l1, true), w.oe(a, false), w.oe(l0, false)];
    let bx = w.bound(&uses, true, true);
    let base = w.face(&[bx], pl, true);
    let pl = w.plane(c, neg(u1), u0);
    let uses = [w.oe(l0, true), w.oe(m0, !from_pole), w.oe(lz, false)];
    let bx = w.bound(&uses, true, true);
    let side0 = w.face(&[bx], pl, true);
    let pl = w.plane(c, neg(u0), u1);
    let uses = [w.oe(lz, true), w.oe(m1, false), w.oe(l1, false)];
    let bx = w.bound(&uses, true, true);
    let side1 = w.face(&[bx], pl, true);
    let shell = closed_shell(&mut w, &[triangle, base, side0, side1]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('octant',#{shell})"));
    w.file(&[solid])
}

/// Pin `a_vertex_a_hair_off_its_spheres_pole_classifies_on_its_face` (#27264): at a pole
/// every u is the same point, so a vertex a hair off the pole has its foot at the u of the
/// direction it is off, outside the triangle's u range; the pin's full check refused the
/// body there (Face test 12) until it classified such a vertex at its edge use's trim end
/// (`uv_on_singular_side`). scx's check never classifies a vertex back to its face by a foot:
/// a vertex is a ball, held by the gaps to its edges' ends and the edges to their faces
/// (scx-check `gaps`). Within the file's uncertainty (1e-7 mm) the octant builds clean under
/// the import and the full check, at its closed-form volume `pi r^3 / 6`, with the counts of
/// the octant on the pole. scx read it as an edge past the pole and refused it from a hair
/// of 1e-12 (`pcurve_crosses_pole`), or split off an edge shorter than its accuracy; the read
/// now ends such an edge at the pole (`split_at_poles`). Past the allowance it is refused.
#[test]
fn a_vertex_a_hair_off_its_spheres_pole_classifies_on_its_face() {
    let want = PI * 125.0 / 6.0;
    let on_pole = counts(&built(&octant_off_its_pole(0.0)));
    for hair in [1e-12, 1e-11, 1e-9, 1e-8, 5e-8, 1e-6] {
        let s = built(&octant_off_its_pole(hair));
        assert_eq!(s.kind, SolidOrSheet::Solid);
        assert_eq!(counts(&s), on_pole, "{hair:e}");
        let full = {
            let doc = Document::default();
            let (settings, stop) = (Settings::new(), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::check(&s.body, &mut cx, scx_check::Scope::Full).unwrap()
        };
        assert!(
            full.is_clean(),
            "{hair:e}: {:?} {:?}",
            full.list,
            full.undecided
        );
        assert!(
            (vol(&s) - want).abs() <= 1e-7 * want,
            "{hair:e}: {} against {want}",
            vol(&s)
        );
    }
    // Past the allowance the meridians' ends are off the vertex: refused by name, as the
    // pin refuses it.
    let far = try_built(&octant_off_its_pole(1e-4));
    assert!(far.is_err(), "{:?}", far.map(|s| s.findings.list));
}

/// [`a_vertex_a_hair_off_its_spheres_pole_classifies_on_its_face`] with the first meridian
/// written from the pole down, so its interval starts a hair before the pole: the read ends it
/// at the pole from that side too, in any frame of the sphere.
#[test]
fn an_edge_from_a_vertex_a_hair_off_a_pole_starts_at_the_pole() {
    let want = PI * 125.0 / 6.0;
    let on_pole = counts(&built(&octant_skewed(0.0, 15.0, true)));
    for (hair, skew) in [
        (1e-11, 15.0),
        (1e-8, 15.0),
        (1e-6, 15.0),
        (1e-9, 0.0),
        (1e-9, 100.0),
    ] {
        let s = built(&octant_skewed(hair, skew, true));
        assert_eq!(counts(&s), on_pole, "{hair:e} {skew}");
        assert!(
            (vol(&s) - want).abs() <= 1e-7 * want,
            "{hair:e} {skew}: {} against {want}",
            vol(&s)
        );
    }
    assert!(try_built(&octant_skewed(1e-4, 15.0, true)).is_err());
}

/// A sphere bounded by two `VERTEX_LOOP`s at its poles: the read gives it a meridian from
/// pole to pole through the loops' vertices, and the ball is `4/3 pi r^3` in volume and
/// `4 pi r^2` in area, in either sense of the face.
#[test]
fn a_ball_bounded_by_vertex_loops_at_its_poles_is_a_ball() {
    for same_sense in [true, false] {
        let mut w = W::default();
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"));
        let (n, s_) = (w.vertex([0.0, 0.0, 5.0]), w.vertex([0.0, 0.0, -5.0]));
        let (ln, ls) = (
            w.add(format!("VERTEX_LOOP('',#{n})")),
            w.add(format!("VERTEX_LOOP('',#{s_})")),
        );
        let (bn, bs) = (
            w.add(format!("FACE_OUTER_BOUND('',#{ln},.T.)")),
            w.add(format!("FACE_BOUND('',#{ls},.T.)")),
        );
        let face = w.face(&[bn, bs], sphere, same_sense);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
        let s = built(&w.file(&[solid]));
        let [regions, shells, faces, _, vertices] = counts(&s);
        assert_eq!([regions, shells, faces, vertices], [2, 2, 1, 2]);
        assert!(s.edges.is_empty(), "{:?}", s.edges);
        near(vol(&s), 4.0 / 3.0 * PI * 125.0);
        near(sheet_area(&s), 4.0 * PI * 25.0);
    }
}

/// A ball of radius 5 about (1, 2, 3) whose one face is bounded by a `VERTEX_LOOP` at each of
/// `points`, given from its centre.
fn ball_bounded_by_points(points: &[[f64; 3]], same_sense: bool) -> Exchange {
    let mut w = W::default();
    let centre = [1.0, 2.0, 3.0];
    let a = w.axis(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"));
    let bounds: Vec<u64> = points
        .iter()
        .map(|p| {
            let v = w.vertex([centre[0] + p[0], centre[1] + p[1], centre[2] + p[2]]);
            let lp = w.add(format!("VERTEX_LOOP('',#{v})"));
            w.add(format!("FACE_BOUND('',#{lp},.T.)"))
        })
        .collect();
    let face = w.face(&bounds, sphere, same_sense);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
    w.file(&[solid])
}

/// A whole sphere's face may be bounded by any one point of it, not only a pole of its frame: it
/// is the ball, a pole at the point, as it is by two points opposite each other, and in either
/// sense of the face.
#[test]
fn a_ball_bounded_by_a_vertex_loop_anywhere_is_a_ball() {
    for p in [
        [0.0, 0.0, 5.0],
        [0.0, 0.0, -5.0],
        [5.0, 0.0, 0.0],
        [0.0, -5.0, 0.0],
        [2.4, 3.0, 3.2],
        [-2.4, 3.0, -3.2],
    ] {
        let opposite = p.map(|x: f64| -x);
        for (points, same_sense) in [
            (&[p][..], true),
            (&[p][..], false),
            (&[p, opposite][..], true),
            (&[p, opposite][..], false),
        ] {
            let s = built(&ball_bounded_by_points(points, same_sense));
            let [regions, shells, faces, _, vertices] = counts(&s);
            assert_eq!(
                [regions, shells, faces, vertices],
                [2, 2, 1, 2],
                "{points:?} {same_sense}"
            );
            near(vol(&s), 4.0 / 3.0 * PI * 125.0);
            near(sheet_area(&s), 4.0 * PI * 25.0);
        }
    }
}

/// Half a ball of radius 5 on the plane z = 0, its sphere's axis along `axis`, the round face
/// bounded by its rim where `rim` and by a `VERTEX_LOOP` at `point`.
fn half_ball_with_a_point(axis: V, rim: bool, point: V) -> Exchange {
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let mut w = W::default();
    let v = w.vertex([3.0, 4.0, 0.0]);
    let k = w.circle([0.0; 3], z, [0.6, 0.8, 0.0], 5.0);
    let e = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
    let plane = w.plane([0.0; 3], [0.0, 0.0, -1.0], x);
    let o = w.oe(e, false);
    let bx = w.bound(&[o], true, true);
    let flat = w.face(&[bx], plane, true);
    let a = w.axis([0.0; 3], axis, [0.0, 1.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"));
    let mut bounds = Vec::new();
    if rim {
        let o = w.oe(e, true);
        bounds.push(w.bound(&[o], true, true));
    }
    let p = w.vertex(point);
    let lp = w.add(format!("VERTEX_LOOP('',#{p})"));
    bounds.push(w.add(format!("FACE_BOUND('',#{lp},.T.)")));
    let dome = w.face(&bounds, sphere, true);
    let shell = closed_shell(&mut w, &[flat, dome]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('half',#{shell})"));
    w.file(&[solid])
}

/// Only a face with no other bound is the whole sphere. Beside its rim a `VERTEX_LOOP` off the
/// poles takes nothing from the dome where it lies on it, `2/3 pi r^3` (row PF8777); on the half
/// cut off it leaves the face waiting by name; and a dome whose rim the file left out is no ball
/// either, its flat's edge then bounding one face alone.
#[test]
fn a_half_ball_with_a_stray_vertex_loop_is_never_the_whole_ball() {
    for axis in [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]] {
        for point in [[2.4, 3.2, 3.0], [-2.4, 3.2, 3.0], [2.4, 3.2, -3.0]] {
            let half = try_built(&half_ball_with_a_point(axis, true, point));
            if point[2] > 0.0 {
                let half = half.unwrap_or_else(|e| panic!("{axis:?} {point:?}: {e:?}"));
                assert!(half.findings.list.is_empty(), "{:?}", half.findings.list);
                near(vol(&half), 250.0 * PI / 3.0);
            } else {
                waits_for_a_point(half, &format!("{axis:?} {point:?}"));
            }
            if let Ok(s) = try_built(&half_ball_with_a_point(axis, false, point)) {
                panic!("{axis:?} {point:?}: {:?} {:?}", s.kind, counts(&s));
            }
        }
    }
}

#[track_caller]
fn waits_for_a_point(got: Result<Built, BuildError>, what: &str) {
    assert!(
        matches!(
            got,
            Err(BuildError::Pending {
                waits: Waits::VertexLoop,
                ..
            })
        ),
        "{what}: {:?}",
        got.map(|b| counts(&b))
    );
}

/// A box with `VERTEX_LOOP`s on its top, as scx writes a flat face that a ball touches at one
/// point (row PF8777). Each inside the face is a loop of its own and the box is whole; one beside
/// the face, on the middle of its edge or off its plane leaves the face waiting by name.
#[test]
fn a_flat_face_with_points_something_touches_it_at_is_whole() {
    let (lo, hi) = ([0.0; 3], [10.0, 20.0, 30.0]);
    let with = |points: &[V]| {
        let mut w = W::default();
        let mut inner = |w: &mut W, side: f64| {
            let on: &[V] = if side > 0.0 { points } else { &[] };
            on.iter()
                .map(|&p| {
                    let v = w.vertex(p);
                    let l = w.add(format!("VERTEX_LOOP('',#{v})"));
                    w.add(format!("FACE_BOUND('',#{l},.T.)"))
                })
                .collect()
        };
        let faces = box_faces(&mut w, lo, hi, BoxStyle::default(), &mut inner);
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('box',#{shell})"));
        w.file(&[solid])
    };
    let (one, two) = ([5.0, 5.0, 30.0], [2.0, 17.0, 30.0]);
    for points in [&[one][..], &[one, two]] {
        let s = built(&with(points));
        near(vol(&s), 6000.0);
        near(sheet_area(&s), 2200.0);
        let n = points.len();
        assert_eq!(counts(&s), [2, 2, 6, 12 + n, 8 + n], "{points:?}");
    }
    for off in [[5.0, 25.0, 30.0], [5.0, 0.0, 30.0], [5.0, 5.0, 29.0]] {
        waits_for_a_point(try_built(&with(&[one, off])), &format!("{off:?}"));
    }
}

/// The same box and a point 1.15e-5 over its top, past the resolution, both moved along the top as
/// far as a file may hold (1e9): the point waits wherever they lie, and one on the top never does.
#[test]
fn a_point_off_a_flat_face_waits_however_far_along_it_the_part_lies() {
    for x in [0.0, 1_048_576.0, 536_870_912.0] {
        for (z, on) in [(30.0, true), (30.000_011_5, false)] {
            let mut w = W::default();
            let mut inner = |w: &mut W, side: f64| {
                if side < 0.0 {
                    return Vec::new();
                }
                let v = w.vertex([x + 5.0, 5.0, z]);
                let l = w.add(format!("VERTEX_LOOP('',#{v})"));
                vec![w.add(format!("FACE_BOUND('',#{l},.T.)"))]
            };
            let (lo, hi) = ([x, 0.0, 0.0], [x + 10.0, 20.0, 30.0]);
            let faces = box_faces(&mut w, lo, hi, BoxStyle::default(), &mut inner);
            let shell = closed_shell(&mut w, &faces);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('box',#{shell})"));
            let got = try_built(&w.file(&[solid]));
            if on {
                assert_eq!(counts(&got.unwrap()), [2, 2, 6, 13, 9], "{x}");
            } else {
                waits_for_a_point(got, &format!("{x}"));
            }
        }
    }
}

/// Two `VERTEX_LOOP`s not opposite each other: no one seam reaches both, so each stays a point on
/// the whole ball, its seam between the poles of its own frame, with a vertex at each.
#[test]
fn two_vertex_loops_no_axis_holds_stay_on_the_whole_ball() {
    for same_sense in [true, false] {
        let points = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0]];
        let s = built(&ball_bounded_by_points(&points, same_sense));
        let [regions, shells, faces, _, vertices] = counts(&s);
        assert_eq!([regions, shells, faces, vertices], [2, 2, 1, 4]);
        near(vol(&s), 4.0 / 3.0 * PI * 125.0);
        near(sheet_area(&s), 4.0 * PI * 25.0);
    }
}

/// A cylinder radius 3, height 5, about `z`, whose side is bounded by its two rim circles and
/// no seam: the bottom rim's vertex at angle 0, the top's at `top_angle`. The seam runs from
/// the bottom vertex up the ruling; where the top has no vertex there, the top circle is split
/// where the ruling meets it.
fn band(w: &mut W, top_angle: f64, outward: bool) -> u64 {
    band_touched(w, top_angle, outward, true, None)
}

/// [`band`], its side bounded by its rims where `rims` and by a `VERTEX_LOOP` at `point`.
fn band_touched(w: &mut W, top_angle: f64, outward: bool, rims: bool, point: Option<V>) -> u64 {
    let (r, h) = (3.0, 5.0);
    let (c, s) = (fmath::cos(top_angle), fmath::sin(top_angle));
    let (vb, vt) = (w.vertex([r, 0.0, 0.0]), w.vertex([r * c, r * s, h]));
    let z = [0.0, 0.0, 1.0];
    let kb = w.circle([0.0; 3], z, [1.0, 0.0, 0.0], r);
    let kt = w.circle([0.0, 0.0, h], z, [c, s, 0.0], r);
    let eb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let et = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let a = w.axis([0.0; 3], z, [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let (b, t) = (w.oe(eb, outward), w.oe(et, !outward));
    let (bound_b, bound_t) = (w.bound(&[b], true, true), w.bound(&[t], false, true));
    let mut bounds = if rims {
        vec![bound_b, bound_t]
    } else {
        Vec::new()
    };
    if let Some(p) = point {
        let v = w.vertex(p);
        let l = w.add(format!("VERTEX_LOOP('',#{v})"));
        bounds.push(w.add(format!("FACE_BOUND('',#{l},.T.)")));
    }
    let wall = w.face(&bounds, surface, outward);
    let ob = w.oe(eb, false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0; 3], z, [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(et, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, h], z, [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(w, &[bottom, wall, top]);
    w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"))
}

/// A band round its axis with no seam edge: the read joins its two rims by a ruling, and
/// the cylinder is `pi r^2 h` in volume and `2 pi r (r + h)` in area, with its rims' vertices
/// on one ruling or apart (the top rim then split where the seam meets it), and with the
/// side's normal written either way.
#[test]
fn a_band_round_its_axis_with_no_seam_edge_is_its_cylinder() {
    for (top_angle, outward) in [(0.0, true), (0.0, false), (PI / 2.0, true), (2.0, false)] {
        let mut w = W::default();
        let solid = band(&mut w, top_angle, outward);
        let s = built(&w.file(&[solid]));
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        // The file's three faces and two edges (a split rim lists both pieces).
        assert_eq!(s.faces.len(), 3);
        let pieces = if top_angle == 0.0 { 2 } else { 3 };
        assert_eq!(s.edges.len(), pieces, "{top_angle}");
        near(vol(&s), PI * 9.0 * 5.0);
        near(sheet_area(&s), 2.0 * PI * 3.0 * 8.0);
    }
}

/// The same band with a point something touches its side at, as a `VERTEX_LOOP` beside the two rims:
/// the seam keeps clear of it, on the ruling of a rim's vertex too, and the cylinder is whole. A
/// point off the side, or past a rim, waits by name, and so does a side bounded by the point alone.
#[test]
fn a_band_with_no_seam_edge_and_a_point_on_its_side_is_its_cylinder() {
    let at = |a: f64, z: f64| [3.0 * fmath::cos(a), 3.0 * fmath::sin(a), z];
    let read = |top_angle, outward, rims, p| {
        let mut w = W::default();
        let solid = band_touched(&mut w, top_angle, outward, rims, Some(p));
        try_built(&w.file(&[solid]))
    };
    for (top_angle, outward) in [(0.0, true), (0.0, false), (2.0, false)] {
        for a in [0.0, 1.0, 2.0, 4.0] {
            let what = format!("{top_angle} {outward} {a}");
            let s = read(top_angle, outward, true, at(a, 2.5))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(s.findings.list.is_empty(), "{what}: {:?}", s.findings.list);
            near(vol(&s), PI * 9.0 * 5.0);
            near(sheet_area(&s), 2.0 * PI * 3.0 * 8.0);
        }
        for p in [at(1.0, 7.0), [2.9, 0.0, 2.5]] {
            waits_for_a_point(read(top_angle, outward, true, p), &format!("{p:?}"));
        }
        waits_for_a_point(read(top_angle, outward, false, at(1.0, 2.5)), "no rims");
    }
}

/// A wall of radius 5 from z 0 to 10 about z with no seam edge, its rims one closed edge
/// each, and `windows` through it, each by its corners (angle in degrees, unwrapped, and
/// height), its sides rulings and arcs about z: an open shell of one face (pin
/// `topology_tests::wall_file`).
fn wall_with_windows(windows: &[&[(f64, f64)]]) -> Exchange {
    let (radius, deg) = (5.0, PI / 180.0);
    let at = |angle: f64, z: f64| {
        [
            radius * fmath::cos(angle * deg),
            radius * fmath::sin(angle * deg),
            z,
        ]
    };
    let mut w = W::default();
    let foot = ring_edge(&mut w, [0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], radius);
    let top = ring_edge(
        &mut w,
        [0.0, 0.0, 10.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        radius,
    );
    // Outward: the foot runs +u, the top -u.
    let (f, t) = (w.oe(foot, true), w.oe(top, false));
    let mut bounds = vec![w.bound(&[f], true, true), w.bound(&[t], false, true)];
    for corners in windows {
        let vs: Vec<u64> = corners.iter().map(|&(a, z)| w.vertex(at(a, z))).collect();
        let mut oes = Vec::new();
        for i in 0..corners.len() {
            let j = (i + 1) % corners.len();
            let ((a0, z0), (a1, z1)) = (corners[i], corners[j]);
            let oe = if a0 == a1 {
                let e = w.line_edge((vs[i], at(a0, z0)), (vs[j], at(a1, z1)), true);
                w.oe(e, true)
            } else {
                // An arc about z, counter-clockwise from the lower angle.
                let (lo, hi) = if a0 < a1 { (i, j) } else { (j, i) };
                let k = w.circle([0.0, 0.0, z0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], radius);
                let e = w.add(format!("EDGE_CURVE('',#{},#{},#{k},.T.)", vs[lo], vs[hi]));
                w.oe(e, a0 < a1)
            };
            oes.push(oe);
        }
        bounds.push(w.bound(&oes, false, true));
    }
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(radius)));
    let face = w.face(&bounds, surface, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('windows',(#{open}))"));
    w.file(&[model])
}

/// [`wall_with_windows`]'s wall, built as a sheet: its area is the wall's `2 pi r h` less
/// each window's `r (a1 - a0) (z1 - z0)` (`cut`, each window's angles in degrees and heights).
#[track_caller]
fn wall_built(windows: &[&[(f64, f64)]], cut: &[([f64; 2], [f64; 2])]) -> Built {
    let s = built(&wall_with_windows(windows));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    let holes: f64 = cut
        .iter()
        .map(|([a0, a1], [z0, z1])| 5.0 * (a1 - a0) * PI / 180.0 * (z1 - z0))
        .sum();
    near(sheet_area(&s), 2.0 * PI * 5.0 * 10.0 - holes);
    s
}

/// Pin #25089 (`a_band_whose_windows_together_cover_every_angle_gets_its_seam_through_one`):
/// two windows overlapping in angle, one from -100 to 100 degrees at z 2 to 4, one from 80 to
/// 280 at z 6 to 8, so no ruling from rim to rim misses both. The seam runs along a ruling
/// through one window: from the foot up to it, and on from its top to the rim. The foot, the
/// top and the window's two arcs are split, and two seam edges are added: 2 + 2 + 6 + 4 + 2
/// edges and 2 + 2 + 8 + 2 vertices, the pin's counts. Truth: the area less the windows.
#[test]
fn a_band_whose_windows_together_cover_every_angle_gets_its_seam_through_one() {
    let low: &[(f64, f64)] = &[(-100.0, 2.0), (-100.0, 4.0), (100.0, 4.0), (100.0, 2.0)];
    let high: &[(f64, f64)] = &[(80.0, 6.0), (80.0, 8.0), (280.0, 8.0), (280.0, 6.0)];
    let s = wall_built(
        &[low, high],
        &[([-100.0, 100.0], [2.0, 4.0]), ([80.0, 280.0], [6.0, 8.0])],
    );
    assert_eq!(counts(&s), [1, 1, 1, 2 + 2 + 6 + 4 + 2, 2 + 2 + 8 + 2]);
}

/// Pin #25089 (`a_band_seam_never_crosses_one_window_twice`): a window shaped like a C opening
/// east, two bars from 210 round to 510 degrees at z 2 to 3 and 6 to 7 joined by its back
/// from 210 to 240, and a small window from 140 to 220 at z 8 to 9 over the C's gap. A ruling
/// through both bars would join the C to itself and cut the face in two, so the seam goes
/// through the C's back or the small window. Truth: the area less the windows.
#[test]
fn a_band_seam_never_crosses_one_window_twice() {
    let c: &[(f64, f64)] = &[
        (210.0, 2.0),
        (210.0, 7.0),
        (510.0, 7.0),
        (510.0, 6.0),
        (240.0, 6.0),
        (240.0, 3.0),
        (510.0, 3.0),
        (510.0, 2.0),
    ];
    let small: &[(f64, f64)] = &[(140.0, 8.0), (140.0, 9.0), (220.0, 9.0), (220.0, 8.0)];
    // The C: its two bars and its back.
    let cut = [
        ([210.0, 510.0], [2.0, 3.0]),
        ([210.0, 510.0], [6.0, 7.0]),
        ([210.0, 240.0], [3.0, 6.0]),
        ([140.0, 220.0], [8.0, 9.0]),
    ];
    let s = wall_built(&[c, small], &cut);
    assert_eq!(counts(&s)[..3], [1, 1, 1]);
}

/// Pin #25089 (`a_band_seam_runs_through_two_windows_from_one_to_the_next`): three windows,
/// each 240 degrees wide and overlapping the next by 120, at z 1 to 2, 4 to 5 and 7 to 8.
/// Every ruling crosses two of them, so the seam has three edges: foot to the lower window,
/// window to window, and on to the top. The pin's counts: 2 + 2 + 4 + 4 + 4 + 4 + 3 edges,
/// 2 + 2 + 12 + 4 vertices. Truth: the area less the windows.
#[test]
fn a_band_seam_runs_through_two_windows_from_one_to_the_next() {
    let w1: &[(f64, f64)] = &[(0.0, 1.0), (0.0, 2.0), (240.0, 2.0), (240.0, 1.0)];
    let w2: &[(f64, f64)] = &[(120.0, 4.0), (120.0, 5.0), (360.0, 5.0), (360.0, 4.0)];
    let w3: &[(f64, f64)] = &[(240.0, 7.0), (240.0, 8.0), (480.0, 8.0), (480.0, 7.0)];
    let s = wall_built(
        &[w1, w2, w3],
        &[
            ([0.0, 240.0], [1.0, 2.0]),
            ([120.0, 360.0], [4.0, 5.0]),
            ([240.0, 480.0], [7.0, 8.0]),
        ],
    );
    assert_eq!(
        counts(&s),
        [1, 1, 1, 2 + 2 + 4 + 4 + 4 + 4 + 3, 2 + 2 + 12 + 4]
    );
}

/// A full circle on one vertex, as an edge.
fn ring_edge(w: &mut W, c: V, n: V, x: V, r: f64) -> u64 {
    let v = w.vertex([c[0] + r * x[0], c[1] + r * x[1], c[2] + r * x[2]]);
    let k = w.circle(c, n, x, r);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
}

/// The upper half of a torus (major 20, minor 5) between its rims at radius 15 and 25, closed
/// by the annulus between them, with no seam edge: the read adds one round the tube, and the
/// solid is half the torus, `pi^2 R r^2` in volume and `2 pi^2 R r + pi (25^2 - 15^2)` in
/// area.
#[test]
fn a_half_torus_between_its_rims_with_no_seam_edge_is_half_the_torus() {
    let mut w = W::default();
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (inner, outer) = (
        ring_edge(&mut w, [0.0; 3], z, x, 15.0),
        ring_edge(&mut w, [0.0; 3], z, x, 25.0),
    );
    let a = w.axis([0.0; 3], z, x);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},20.,5.)"));
    let (ox, iy) = (w.oe(outer, true), w.oe(inner, false));
    let (bx, by) = (w.bound(&[ox], true, true), w.bound(&[iy], false, true));
    let tube = w.face(&[bx, by], torus, true);
    let plane = w.plane([0.0; 3], z, x);
    let (ox, iy) = (w.oe(outer, false), w.oe(inner, true));
    let (bx, by) = (w.bound(&[ox], true, true), w.bound(&[iy], false, true));
    let annulus = w.face(&[bx, by], plane, false);
    let shell = closed_shell(&mut w, &[tube, annulus]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    // The two rims and the added seam.
    assert_eq!(counts(&s), [2, 2, 2, 3, 2]);
    assert_eq!(s.edges.len(), 2);
    near(vol(&s), PI * PI * 20.0 * 25.0);
    near(
        sheet_area(&s),
        2.0 * PI * PI * 20.0 * 5.0 + PI * (625.0 - 225.0),
    );
}

/// A quarter elbow: a torus face (major 20, minor 5) between its tube circles at a quarter
/// turn apart, closed by the two disks they bound, with no seam edge: the read adds one round
/// the axis, and the solid is `pi r^2 (pi R / 2)` in volume and `pi^2 R r + 2 pi r^2` in
/// area.
#[test]
fn a_quarter_elbow_with_no_seam_edge_is_its_quarter_torus() {
    let mut w = W::default();
    // Each tube circle runs about the tube's backward direction there.
    let start = ring_edge(
        &mut w,
        [20.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        5.0,
    );
    let end = ring_edge(
        &mut w,
        [0.0, 20.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        5.0,
    );
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},20.,5.)"));
    let (x, y) = (w.oe(start, false), w.oe(end, true));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let tube = w.face(&[bx, by], torus, true);
    let p0 = w.plane([20.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let x = w.oe(start, true);
    let bx = w.bound(&[x], true, true);
    let d0 = w.face(&[bx], p0, true);
    let p1 = w.plane([0.0, 20.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let x = w.oe(end, false);
    let bx = w.bound(&[x], true, true);
    let d1 = w.face(&[bx], p1, true);
    let shell = closed_shell(&mut w, &[tube, d0, d1]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('elbow',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    assert_eq!(s.edges.len(), 2);
    near(vol(&s), PI * 25.0 * PI * 10.0);
    near(sheet_area(&s), PI * PI * 100.0 + 50.0 * PI);
}

/// A cone (rim radius 3 at z = 0, apex at z = -6) reaching its apex through a `VERTEX_LOOP`
/// whose vertex is up to 1e-6 off the apex, in a file of uncertainty 1e-5, closed by its rim's
/// disk: the vertex is the apex within the file's tolerance, the read seams the face to it,
/// and the solid is `pi r^2 h / 3`.
#[test]
fn a_cone_whose_apex_vertex_is_a_little_off_its_apex_is_its_cone() {
    for off in [[6e-7, 8e-7, 0.0], [0.0, 0.0, 1e-6], [0.0, 0.0, -1e-6]] {
        let mut w = W::default();
        let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let rim = ring_edge(&mut w, [0.0; 3], z, x, 3.0);
        let apex = w.vertex([off[0], off[1], -6.0 + off[2]]);
        let point = w.add(format!("VERTEX_LOOP('',#{apex})"));
        let point = w.add(format!("FACE_BOUND('',#{point},.T.)"));
        let a = w.axis([0.0; 3], z, x);
        let cone = w.add(format!(
            "CONICAL_SURFACE('',#{a},3.,{})",
            real(fmath::atan(0.5))
        ));
        // The cone's normal points out and down: the face lies below its rim, which runs -u.
        let rx = w.oe(rim, false);
        let bx = w.bound(&[rx], false, true);
        let side = w.face(&[point, bx], cone, true);
        let plane = w.plane([0.0; 3], z, x);
        let rx = w.oe(rim, true);
        let bx = w.bound(&[rx], false, true);
        let disk = w.face(&[bx], plane, true);
        let shell = closed_shell(&mut w, &[side, disk]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('point',#{shell})"));
        let s = try_built(&w.file_in(&[solid], 1e-5, false))
            .unwrap_or_else(|e| panic!("{off:?}: {e} ({})", e.name()));
        let [regions, shells, faces, _, vertices] = counts(&s);
        assert_eq!([regions, shells, faces, vertices], [2, 2, 2, 2], "{off:?}");
        let v = vol(&s);
        assert!((v - PI * 9.0 * 6.0 / 3.0).abs() < 1e-4, "{off:?}: {v}");
    }
}

/// A drill point (the pin's
/// `a_drill_point_whose_apex_vertex_is_written_a_rounding_off_its_apex_reads_valid`, #27307,
/// from NIST `nist_ftc_10_asme1_ap242-e2.stp` #1825: radius 0.61475 at its frame's origin, half
/// angle 1.0297442575), its rim closed by a disk and its seam a line from the rim to the apex
/// vertex, in a file of uncertainty 0.005. The file writes that vertex 6.8e-11 mm past the apex;
/// the same point a hair short of it is checked too. The pin's form ended a rounding short of or
/// past the apex and its check refused the cone; here the face is the cone itself, so the point
/// reads with no findings, faces out, and its volume is the cone's to the rim.
#[test]
fn a_drill_point_whose_apex_vertex_is_written_a_rounding_off_its_apex_reads_valid() {
    let (r, angle, origin_y) = (0.61475, 1.029_744_257_5_f64, 14.630_620_934_5);
    let apex = origin_y - r / fmath::tan(angle);
    for apex_y in [14.261_241_867_9, 14.261_241_868_2] {
        let mut w = W::default();
        let (p, top) = (
            [58.329_499_999_6, 15.000_000_000_7, -20.0],
            [57.1, apex_y, -20.0],
        );
        let (v, tip) = (w.vertex(p), w.vertex(top));
        let k = w.circle(
            [57.1, p[1], -20.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
            p[0] - 57.1,
        );
        let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
        let seam = w.line_edge((v, p), (tip, top), true);
        // The cone widens up +y from its apex to the rim at y = 15.
        let a = w.axis([57.1, origin_y, -20.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let cone = w.add(format!(
            "CONICAL_SURFACE('',#{a},{},{})",
            real(r),
            real(angle)
        ));
        let uses = [w.oe(rim, true), w.oe(seam, true), w.oe(seam, false)];
        let outer = w.bound(&uses, true, true);
        let side = w.face(&[outer], cone, true);
        let o = w.oe(rim, false);
        let disk_bound = w.bound(&[o], true, true);
        let plane = w.plane([57.1, p[1], -20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let disk = w.face(&[disk_bound], plane, false);
        let shell = closed_shell(&mut w, &[side, disk]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('drill point',#{shell})"));
        let ex = w.file_in(&[solid], 0.005, false);
        let b = try_built(&ex).unwrap_or_else(|e| panic!("{apex_y}: {e} ({})", e.name()));
        assert!(
            b.findings.list.is_empty(),
            "{apex_y}: {:?}",
            b.findings.list
        );
        let [regions, shells, faces, _, vertices] = counts(&b);
        assert_eq!([regions, shells, faces, vertices], [2, 2, 2, 2], "{apex_y}");
        let (rr, hh) = (p[0] - 57.1, p[1] - apex);
        let want = PI * rr * rr * hh / 3.0;
        let got = vol(&b);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{apex_y} (apex {apex}): {got} vs {want}"
        );
    }
}

/// [`cylinder`] with each rim circle from its vertex to a second `VERTEX_POINT` at the same
/// point, as OpenCascade's booleans can write a hole's rim (solidcraft#18784). With `seam_first`
/// the seam runs from the bottom rim's second vertex, so the build meets it in the side face
/// before the rim circle that makes the two one.
fn cylinder_with_twin_rim_ends(w: &mut W, r: f64, h: f64, seam_first: bool) -> Cyl {
    let p = |z: f64| [r, 0.0, z];
    let (v0, v1) = (w.vertex(p(0.0)), w.vertex(p(h)));
    let (t0, t1) = (w.vertex(p(0.0)), w.vertex(p(h)));
    let circle = |w: &mut W, a: u64, z_: u64, z: f64| {
        let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{a},#{z_},#{k},.T.)"))
    };
    let circles = [circle(w, v0, t0, 0.0), circle(w, v1, t1, h)];
    let foot = if seam_first { t0 } else { v0 };
    let seam = w.line_edge((foot, p(0.0)), (v1, p(h)), true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    Cyl {
        circles,
        seam,
        surface,
    }
}

/// The closed cylinder of radius 5 and height 10 about the z axis, on [`cylinder_with_twin_rim_ends`]
/// with `twins`, else on [`cylinder`]. With `side_first` the side face is the shell's first.
fn closed_cylinder(twins: Option<bool>, side_first: bool) -> Exchange {
    let mut w = W::default();
    let (r, h) = (5.0, 10.0);
    let c = match twins {
        Some(seam_first) => cylinder_with_twin_rim_ends(&mut w, r, h, seam_first),
        None => cylinder(&mut w, [0.0, 0.0], r, [0.0, h]),
    };
    let wall = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bb = w.bound(&[ob], true, true);
    let bp = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bb], bp, false);
    let ot = w.oe(c.circles[1], true);
    let tb = w.bound(&[ot], true, true);
    let tp = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[tb], tp, true);
    let faces = if side_first {
        [wall, bottom, top]
    } else {
        [bottom, wall, top]
    };
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

/// The pin's `a_full_circle_edge_between_two_vertices_at_one_point_closes_its_loop`
/// (solidcraft#18784, PF1122): a cylinder whose rims are full circles each from one
/// `VERTEX_POINT` to a second one at the same point reads as the cylinder whose rims have one
/// vertex each: each rim is a full turn on one vertex, the loops close, the volume is the
/// closed form's, and each join is noted. Also the pin's
/// `the_two_ends_at_one_point_of_an_edge_read_later_meet`: the same when the seam uses the
/// second vertex before the rim that makes it one is read.
#[test]
fn a_full_circle_edge_between_two_vertices_at_one_point_closes_its_loop() {
    let one = built(&closed_cylinder(None, false));
    for (seam_first, side_first) in [(false, false), (true, false), (true, true)] {
        let case = format!("seam first {seam_first}, side first {side_first}");
        let two = built(&closed_cylinder(Some(seam_first), side_first));
        assert_eq!(two.kind, SolidOrSheet::Solid, "{case}");
        assert_eq!(counts(&two), [2, 2, 3, 3, 2], "{case}");
        assert_eq!(counts(&one), counts(&two), "{case}");
        near(vol(&two), PI * 25.0 * 10.0);
        let joined = two
            .notes
            .iter()
            .filter(|n| matches!(n, Note::EndsJoined { .. }))
            .count();
        assert_eq!(joined, 2, "{case}: {:?}", two.notes);
        let circles = two.body.edges().filter(|e| e.ends()[0] == e.ends()[1]);
        assert_eq!(circles.count(), 2, "{case}: both rims closed on one vertex");
    }
}

/// A unit square sheet bounded by one closed edge on a closed polygon spline round it (its seam
/// at (1, 0.5)), from the vertex there to itself, or with `twin_ends` to a second `VERTEX_POINT`
/// at the same point.
fn spline_outline(twin_ends: bool) -> Exchange {
    let mut w = W::default();
    let start = [1.0, 0.5, 0.0];
    let v = w.vertex(start);
    let end = if twin_ends { w.vertex(start) } else { v };
    let pts: Vec<u64> = [
        start,
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        start,
    ]
    .iter()
    .map(|p| w.pt(*p))
    .collect();
    let c = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.POLYLINE_FORM.,.T.,.F.,(2,1,1,1,1,2),\
         (0.,1.,2.,3.,4.,5.),.UNSPECIFIED.)",
        list(&pts)
    ));
    let e = w.add(format!("EDGE_CURVE('',#{v},#{end},#{c},.T.)"));
    let oe = w.oe(e, true);
    let bound = w.bound(&[oe], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    w.file(&[model])
}

/// The pin's `a_closed_spline_edge_between_two_vertices_at_one_point_is_its_one_vertex_edge`
/// (PF1122): a closed spline edge written with two vertices at one point reads as the same
/// edge written with one: the whole spline, not an empty piece of it between one point and
/// itself.
#[test]
fn a_closed_spline_edge_between_two_vertices_at_one_point_is_its_one_vertex_edge() {
    use scx_brep::EdgeShape;
    let (one, two) = (built(&spline_outline(false)), built(&spline_outline(true)));
    assert_eq!(counts(&two), [1, 1, 1, 1, 1]);
    assert_eq!(counts(&one), counts(&two));
    near(sheet_area(&two), 1.0);
    let edge = |b: &Built| match b.body.edges().next().unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (curve.clone(), *interval),
        s => panic!("{s:?}"),
    };
    let ((ca, ia), (cb, ib)) = (edge(&one), edge(&two));
    assert_eq!(format!("{ca:?}"), format!("{cb:?}"));
    assert_eq!(ia, ib);
    let e = two.body.edges().next().unwrap();
    assert_eq!(e.ends()[0], e.ends()[1]);
    assert!(
        two.notes
            .iter()
            .any(|n| matches!(n, Note::EndsJoined { .. }))
    );
}

/// A LINE edge between two vertices at one point, or from a vertex to itself, has no length: it
/// is left out of the loop and noted, and the unit square is the unit square (issue 418). It
/// was refused as a closed LINE edge until then (PF1122), as the pin refuses the one on a
/// single vertex.
#[test]
fn a_line_edge_between_two_vertices_at_one_point_is_left_out_of_its_loop() {
    for twin_ends in [false, true] {
        let mut w = W::default();
        let q = |x: f64, y: f64| [x, y, 0.0];
        let c = [q(0.0, 0.0), q(1.0, 0.0), q(1.0, 1.0), q(0.0, 1.0)];
        let vs: Vec<u64> = c.iter().map(|p| w.vertex(*p)).collect();
        let mut oes = Vec::new();
        for k in 0..4 {
            let n = (k + 1) % 4;
            let e = w.line_edge((vs[k], c[k]), (vs[n], c[n]), true);
            oes.push(w.oe(e, true));
        }
        // At the first corner, a LINE from that vertex to itself or to a twin at its point.
        let end = if twin_ends { w.vertex(c[0]) } else { vs[0] };
        let (o, d) = (w.pt(c[0]), w.dir([1.0, 0.0, 0.0]));
        let vec = w.add(format!("VECTOR('',#{d},1.)"));
        let line = w.add(format!("LINE('',#{o},#{vec})"));
        let closed = w.add(format!("EDGE_CURVE('',#{},#{end},#{line},.T.)", vs[0]));
        oes.insert(0, w.oe(closed, true));
        let bound = w.bound(&oes, true, true);
        let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let face = w.face(&[bound], plane, true);
        let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let one = built(&w.file(&[model]));
        near(sheet_area(&one), 1.0);
        assert_eq!(one.body.edges().len(), 4, "twin ends {twin_ends}");
        assert!(
            matches!(*one.notes, [Note::EdgeCollapsed { edge, .. }] if edge == closed),
            "twin ends {twin_ends}: {:?}",
            one.notes
        );
    }
}

/// A `FACE_SURFACE` on a plane through `o` with normal `z`, bounded by one `POLY_LOOP` of the
/// points `ids` (`FACE_OUTER_BOUND` with `orientation`); the face and its loop.
fn poly_face_loop(w: &mut W, ids: &[u64], orientation: bool, o: V, z: V, x: V) -> (u64, u64) {
    let l = w.add(format!("POLY_LOOP('',({}))", list(ids)));
    let bound = w.add(format!("FACE_OUTER_BOUND('',#{l},{})", b(orientation)));
    let s = w.plane(o, z, x);
    (w.add(format!("FACE_SURFACE('',(#{bound}),#{s},.T.)")), l)
}

/// [`poly_face_loop`]'s face.
fn poly_face(w: &mut W, ids: &[u64], orientation: bool, o: V, z: V, x: V) -> u64 {
    poly_face_loop(w, ids, orientation, o, z, x).0
}

/// The pin's `a_faceted_brep_of_poly_loops_is_a_closed_solid` (topology_tests.rs): a
/// `FACETED_BREP` tetrahedron of four `FACE_SURFACE`s on planes, each bounded by a `POLY_LOOP`
/// of three of its four points. Each point is one vertex and each side one edge, shared by the
/// two faces it bounds, so the shell closes: the solid of volume 10³/6.
#[test]
fn a_faceted_brep_of_poly_loops_is_a_closed_solid() {
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
    ]
    .map(|q| w.pt(q));
    let k = 1.0 / 3f64.sqrt();
    let x = [-(0.5f64.sqrt()), 0.5f64.sqrt(), 0.0];
    // Each face's points counter-clockwise seen from outside.
    let faces = [
        poly_face(
            &mut w,
            &[p[0], p[2], p[1]],
            true,
            [0.0; 3],
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
        ),
        poly_face(
            &mut w,
            &[p[0], p[1], p[3]],
            true,
            [0.0; 3],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        poly_face(
            &mut w,
            &[p[0], p[3], p[2]],
            true,
            [0.0; 3],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
        poly_face(
            &mut w,
            &[p[1], p[2], p[3]],
            true,
            [10.0, 0.0, 0.0],
            [k, k, k],
            x,
        ),
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("FACETED_BREP('tetra',#{shell})"));
    let b = built(&w.file(&[solid]));
    assert_eq!(counts(&b), [2, 2, 4, 6, 4]);
    near(vol(&b), 1000.0 / 6.0);
}

/// A solid of `FACE`s, which name no surface: each of `faces` lists its bounds, the points of
/// each and whether its bound keeps their way round (`FACE_OUTER_BOUND` for the first where
/// `outer`). `wrapped` lists each face through an `ORIENTED_FACE` that turns it, its bounds
/// written the other way round.
fn solid_of_faces(
    points: &[V],
    faces: &[Vec<(Vec<usize>, bool)>],
    outer: bool,
    wrapped: bool,
) -> Exchange {
    solid_and_faces(points, faces, outer, wrapped).0
}

/// [`solid_of_faces`], its second face red, and each `FACE`.
fn solid_and_faces(
    points: &[V],
    faces: &[Vec<(Vec<usize>, bool)>],
    outer: bool,
    wrapped: bool,
) -> (Exchange, Vec<u64>) {
    let mut w = W::default();
    let mut own = Vec::new();
    let p: Vec<u64> = points.iter().map(|&q| w.pt(q)).collect();
    let faces: Vec<u64> = faces
        .iter()
        .map(|bounds| {
            let bounds: Vec<u64> = (bounds.iter().enumerate())
                .map(|(k, (ids, way))| {
                    let ids: Vec<u64> = ids.iter().map(|&i| p[i]).collect();
                    let l = w.add(format!("POLY_LOOP('',({}))", list(&ids)));
                    let kind = if outer && k == 0 {
                        "FACE_OUTER_BOUND"
                    } else {
                        "FACE_BOUND"
                    };
                    w.add(format!("{kind}('',#{l},{})", b(*way != wrapped)))
                })
                .collect();
            let f = w.add(format!("FACE('',({}))", list(&bounds)));
            own.push(f);
            if wrapped {
                w.add(format!("ORIENTED_FACE('',*,#{f},.F.)"))
            } else {
                f
            }
        })
        .collect();
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("FACETED_BREP('',#{shell})"));
    let red = w.add("COLOUR_RGB('',1.,0.,0.)");
    let fill = w.add(format!("FILL_AREA_STYLE_COLOUR('',#{red})"));
    let area = w.add(format!("FILL_AREA_STYLE('',(#{fill}))"));
    let paint = w.add(format!("SURFACE_STYLE_FILL_AREA(#{area})"));
    let side = w.add(format!("SURFACE_SIDE_STYLE('',(#{paint}))"));
    let usage = w.add(format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"));
    let style = w.add(format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
    w.add(format!("STYLED_ITEM('',(#{style}),#{})", own[1]));
    (w.file(&[solid]), own)
}

/// `points` turned about two axes and moved far off, so that no face is square to an axis.
fn askew(points: &[V]) -> Vec<V> {
    let ((s, c), (t, d)) = (fmath::sin_cos(0.7), fmath::sin_cos(-1.1));
    points
        .iter()
        .map(|&[x, y, z]| {
            let (x, y) = (c * x - s * y, s * x + c * y);
            let (y, z) = (d * y - t * z, t * y + d * z);
            [x + 1234.5, y - 987.25, z + 456.75]
        })
        .collect()
}

/// A `FACETED_BREP` of `FACE`s, which state no plane, only their polygons: each lies on the
/// plane of its corners, its normal the way they turn. A block of 10 by 20 by 30 with a square
/// hole of 4 through it, one bottom loop wound the other way under a turned bound: 5520 mm^3,
/// in place and askew, with the outline marked or not and listed before or after the hole, and
/// each face listed as it is or through an `ORIENTED_FACE`.
#[test]
fn faces_without_a_surface_lie_on_the_plane_of_their_polygons() {
    let ring = |lo: f64, hi: [f64; 2], z: f64| {
        [
            [lo, lo, z],
            [hi[0], lo, z],
            [hi[0], hi[1], z],
            [lo, hi[1], z],
        ]
    };
    let points: Vec<V> = [
        ring(0.0, [10.0, 20.0], 0.0),
        ring(0.0, [10.0, 20.0], 30.0),
        ring(3.0, [7.0, 7.0], 0.0),
        ring(3.0, [7.0, 7.0], 30.0),
    ]
    .concat();
    let mut faces: Vec<Vec<(Vec<usize>, bool)>> = vec![
        vec![(vec![0, 1, 2, 3], false), (vec![8, 9, 10, 11], true)],
        vec![(vec![4, 5, 6, 7], true), (vec![15, 14, 13, 12], true)],
    ];
    for k in 0..4 {
        let next = (k + 1) % 4;
        faces.push(vec![(vec![k, next, 4 + next, 4 + k], true)]);
        faces.push(vec![(vec![8 + next, 8 + k, 12 + k, 12 + next], true)]);
    }
    for points in [points.clone(), askew(&points)] {
        for hole_first in [false, true] {
            for (outer, wrapped) in [(true, false), (false, false), (true, true)] {
                if hole_first && outer {
                    continue;
                }
                let mut faces = faces.clone();
                if hole_first {
                    faces[0].reverse();
                    faces[1].reverse();
                }
                let s = built(&solid_of_faces(&points, &faces, outer, wrapped));
                assert_eq!(s.findings.class, scx_check::Class::Solid);
                assert_eq!(
                    counts(&s)[2..],
                    [10, 24, 16],
                    "{hole_first} {outer} {wrapped}"
                );
                near(vol(&s), 10.0 * 20.0 * 30.0 - 4.0 * 4.0 * 30.0);
            }
        }
    }
}

/// A shell of `FACE_SURFACE`s with `FACE`s of polygons among them is the whole block. 0.8.0 read
/// the first alone, and gave them as a sheet where the caller asked for that: by its rule they keep
/// the numbers they had in it, and the others come after them. By the file's lists each has its
/// place.
#[test]
fn faces_of_polygons_are_numbered_after_the_faces_read_before() {
    for (without, want) in [
        (&[0, 2, 4][..], [3, 0, 4, 1, 5, 2]),
        (&[5], [0, 1, 2, 3, 4, 5]),
        (&[0], [5, 0, 1, 2, 3, 4]),
        (&[], [0, 1, 2, 3, 4, 5]),
        (&[0, 1, 2, 3, 4, 5], [0, 1, 2, 3, 4, 5]),
    ] {
        let (ex, _) = box_of_kinds(|k| {
            if without.contains(&k) {
                Names::Nothing
            } else {
                Names::Plane
            }
        });
        let s = built(&ex);
        assert_eq!(s.kind, SolidOrSheet::Solid, "{without:?}");
        near(vol(&s), 6000.0);
        assert_eq!(s.face_numbers(), [0, 1, 2, 3, 4, 5], "{without:?}");
        assert_eq!(built_as_0_8(&ex).face_numbers(), want, "{without:?}");
    }
}

/// What a face of [`box_of_kinds`] names as its surface.
#[derive(Clone, Copy, PartialEq)]
enum Names {
    /// Its plane, as a `FACE_SURFACE`.
    Plane,
    /// Itself, as a `FACE_SURFACE`.
    Itself,
    /// Nothing, as a `FACE`.
    Nothing,
}

/// The box from the origin to (10, 20, 30), each face one polygon that names what `kind` says, and
/// its faces.
fn box_of_kinds(kind: impl Fn(usize) -> Names) -> (Exchange, Vec<u64>) {
    let corners: Vec<V> = (0..8).map(box_corner).collect();
    let faces: [([usize; 4], V, V); 6] = [
        ([0, 2, 3, 1], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        ([4, 5, 7, 6], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0, 1, 5, 4], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        ([2, 6, 7, 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        ([0, 4, 6, 2], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([1, 3, 7, 5], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    let mut w = W::default();
    let points: Vec<u64> = corners.iter().map(|&p| w.pt(p)).collect();
    let mut fs = Vec::new();
    for (k, (at, n, x)) in faces.iter().enumerate() {
        let around = list(&at.map(|c| points[c]));
        let polygon = w.add(format!("POLY_LOOP('',({around}))"));
        let bound = w.add(format!("FACE_OUTER_BOUND('',#{polygon},.T.)"));
        fs.push(match kind(k) {
            Names::Nothing => w.add(format!("FACE('',(#{bound}))")),
            Names::Plane => {
                let plane = w.plane(corners[at[0]], *n, *x);
                w.add(format!("FACE_SURFACE('',(#{bound}),#{plane},.T.)"))
            }
            Names::Itself => {
                let own = bound + 1;
                let made = w.add(format!("FACE_SURFACE('',(#{bound}),#{own},.T.)"));
                assert_eq!(made, own);
                made
            }
        });
    }
    let shell = closed_shell(&mut w, &fs);
    let solid = w.add(format!("FACETED_BREP('',#{shell})"));
    (w.file(&[solid]), fs)
}

/// A `FACE_SURFACE` has a surface, and one that names itself as that has a wrong one: the body is
/// refused at it, wherever it is listed, and also beside a `FACE`, which needs none. Read as
/// surfaces it is the sheet of the others, as in 0.8.0. A `FACE` in its place is read.
#[test]
fn a_face_that_names_itself_as_its_surface_is_refused() {
    let app = ReadOptions::default()
        .closing_gaps()
        .keeping_refused_as_surfaces();
    for place in [0, 3, 5] {
        for others in [Names::Plane, Names::Nothing] {
            let (ex, own) = box_of_kinds(|k| if k == place { Names::Itself } else { others });
            let e = try_built(&ex).err();
            let said = format!("{e:?}");
            assert!(
                matches!(e, Some(BuildError::Malformed(_)))
                    && said.contains("Unsupported")
                    && said.contains("FACE_SURFACE")
                    && said.contains(&own[place].to_string()),
                "{place}: {said}"
            );
            let sheet = open(&ex, &app);
            assert_eq!(sheet.kind, SolidOrSheet::Sheet, "{place}");
            let left: Vec<usize> = (0..6).filter(|k| *k != place).collect();
            assert_eq!(sheet.face_numbers(), left, "{place}");
        }
        let (ex, _) = box_of_kinds(|k| {
            if k == place {
                Names::Nothing
            } else {
                Names::Plane
            }
        });
        near(vol(&built(&ex)), 6000.0);
    }
}

/// The file's one body, as [`import`] builds it under `opts`.
fn open(ex: &Exchange, opts: &ReadOptions) -> Built {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut all = import(ex, opts, &mut cx).unwrap();
    assert_eq!(all.built.len(), 1, "{:?}", all.unbuilt);
    all.built.remove(0)
}

/// The file's one body built on a budget of `limit`, with what was charged; `stopped` sets the stop
/// before.
fn built_on(ex: &Exchange, limit: u64, stopped: bool) -> (Result<Built, BuildError>, u64) {
    built_on_by(ex, &ReadOptions::default(), limit, stopped)
}

/// [`built_on`], read under `opts`.
fn built_on_by(
    ex: &Exchange,
    opts: &ReadOptions,
    limit: u64,
    stopped: bool,
) -> (Result<Built, BuildError>, u64) {
    let r = read(ex, opts).unwrap();
    let doc = Document::default();
    let (settings, stop) = (Settings::new().with_budget(limit), Stop::new());
    if stopped {
        stop.set();
    }
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = build(ex, &r.bodies[0], &mut cx);
    (made, scratch.charged())
}

/// The plane of a `FACE` costs a unit for each corner, before it is read: the work grows with the
/// corners, what a build takes is enough for it, and less ends it as spent, never as a face without
/// a plane. A set stop ends it as stopped.
#[test]
fn the_corners_of_a_face_without_a_surface_are_paid_for() {
    let sheet = |n: usize| {
        let mut w = W::default();
        let p: Vec<u64> = (0..n)
            .map(|k| {
                let t = TAU * k as f64 / n as f64;
                w.pt([50.0 * fmath::cos(t), 50.0 * fmath::sin(t), 3.0])
            })
            .collect();
        let l = w.add(format!("POLY_LOOP('',({}))", list(&p)));
        let bound = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        let face = w.add(format!("FACE('',(#{bound}))"));
        let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        w.file(&[model])
    };
    let (few, many) = (sheet(500), sheet(2000));
    let took = |ex: &Exchange| {
        let (made, took) = built_on(ex, u64::MAX, false);
        made.unwrap();
        took
    };
    let (a, z) = (took(&few), took(&many));
    assert!(a >= 500 && z >= 2000 && z <= 5 * a, "{a} {z}");
    assert!(built_on(&few, a, false).0.is_ok());
    for short in [0, 1, 250, 499] {
        let e = built_on(&few, short, false).0.err();
        let spent = matches!(&e, Some(e) if e.kind() == scx_num::error::ErrorKind::Exhausted);
        assert!(spent, "{short}: {e:?}");
    }
    // The last units are the check's, on which the body does not hang.
    assert!(built_on(&few, a - 1, false).0.is_ok());
    let e = built_on(&few, u64::MAX, true).0.err();
    assert!(matches!(e, Some(BuildError::Cancelled)), "{e:?}");
}

/// Whatever the budget, a shell of both kinds of faces is refused as spent or is the solid with the
/// right numbers, or by the rule of 0.8.0 none of its numbers, and more budget than one that is enough
/// is enough.
#[test]
fn numbers_of_faces_do_not_hang_on_the_budget() {
    let (ex, _) = box_of_kinds(|k| {
        if k % 2 == 0 {
            Names::Nothing
        } else {
            Names::Plane
        }
    });
    for (rule, want) in [
        (Numbering::V0_8, [3, 0, 4, 1, 5, 2]),
        (Numbering::File, [0, 1, 2, 3, 4, 5]),
    ] {
        let opts = ReadOptions::default().numbering_by(rule);
        let (made, took) = built_on_by(&ex, &opts, u64::MAX, false);
        assert_eq!(made.unwrap().face_numbers(), want);
        let (mut stands, mut was_known) = (false, false);
        for limit in 0..=took {
            match built_on_by(&ex, &opts, limit, false).0 {
                Ok(s) => {
                    // The numbers of 0.8.0 may be left unresolved for want of budget, never wrong.
                    let unresolved = s.face_numbers()[0] >= 1 << 30;
                    if unresolved {
                        assert!(!was_known && rule == Numbering::V0_8, "{limit}");
                    } else {
                        assert_eq!(s.face_numbers(), want, "{rule:?} {limit}");
                    }
                    was_known |= !unresolved;
                    stands = true;
                }
                Err(e) => {
                    assert!(!stands, "{rule:?} {limit}: {e:?}");
                    assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{limit}");
                }
            }
        }
        assert!(stands && was_known);
    }
}

/// A hundred strips, each parted from the next by a face narrower than the resolution, those listed
/// first: sewn, each strip has its place in the list, and by the rule of 0.8.0 the place it had
/// without them.
#[test]
fn a_sheet_of_many_strips_with_faces_beside_chains_is_sewn() {
    let strips = 100;
    let mut points = Vec::new();
    for j in 0..=strips {
        let y = f64::from(j);
        points.extend([[0.0, y, 0.0], [10.0, y, 0.0], [5.0, y + 1e-7, 0.0]]);
    }
    let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let count = strips as usize;
    let narrow = (1..count).map(|j| (vec![3 * j, 3 * j + 1, 3 * j + 2], x, y));
    let wide = (0..count).map(|j| {
        let (low, high) = (3 * j, 3 * j + 3);
        let from = if j == 0 {
            vec![low, low + 1]
        } else {
            vec![low, low + 2, low + 1]
        };
        ([from, vec![high + 1, high]].concat(), x, y)
    });
    let faces: Vec<(Vec<usize>, V, V)> = narrow.chain(wide).collect();
    let mut w = W::default();
    let fs = planar_faces(&mut w, &points, &faces, [0.0, 0.0, 1.0]);
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&fs)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let ex = w.file_in(&[model], 1e-6, false);
    let app = ReadOptions::default()
        .closing_gaps()
        .keeping_refused_as_surfaces();
    let s = open(&ex, &app);
    assert!(s.stitch.is_some());
    assert_eq!(slivers_dropped(&s).len(), count - 1);
    assert!(s.face_numbers().into_iter().eq(count - 1..2 * count - 1));
    let old = open(&ex, &app.numbering_by(Numbering::V0_8));
    assert!(old.face_numbers().into_iter().eq(0..count));
    let of: Vec<u64> = s.faces.iter().map(|f| f.0).collect();
    assert_eq!(of, fs[count - 1..]);
    assert!((sheet_area(&s) - 1000.0).abs() < 1e-4);
}

/// A polygon that is no convex one: its corners' turns disagree, its area does not. An L of
/// 10 by 10 less 6 by 6, started at its inner corner, 5 high: 320 mm^3.
#[test]
fn a_face_without_a_surface_may_have_an_inner_corner() {
    let l: [[f64; 2]; 6] = [
        [4.0, 4.0],
        [4.0, 10.0],
        [0.0, 10.0],
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 4.0],
    ];
    let points: Vec<V> = [0.0, 5.0]
        .iter()
        .flat_map(|&z| l.map(|[x, y]| [x, y, z]))
        .collect();
    let mut faces = vec![
        vec![((0..6).rev().collect(), true)],
        vec![((6..12).collect(), true)],
    ];
    faces.extend((0..6).map(|k| {
        let next = (k + 1) % 6;
        vec![(vec![k, next, 6 + next, 6 + k], true)]
    }));
    for points in [points.clone(), askew(&points)] {
        let s = built(&solid_of_faces(&points, &faces, true, false));
        assert_eq!(counts(&s)[2..], [8, 18, 12]);
        near(vol(&s), (100.0 - 36.0) * 5.0);
    }
}

/// A face's polygons: the corners of each by number, and whether its bound keeps their way round.
type Polygons = Vec<(Vec<usize>, bool)>;

/// The box from the origin to (10, 20, 30) with the corner (10, 20, 30) raised by `off`, its six
/// faces each one polygon.
fn box_of_polygons(off: f64) -> (Vec<V>, Vec<Polygons>) {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    points[7][2] += off;
    let faces: [[usize; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    (
        points,
        faces.iter().map(|f| vec![(f.to_vec(), true)]).collect(),
    )
}

/// A colour of such a face is found under the number the body lists the face by, also where the
/// shell lists it turned.
#[test]
fn a_face_of_polygons_keeps_its_colour() {
    let (points, faces) = box_of_polygons(0.0);
    for wrapped in [false, true] {
        let (ex, own) = solid_and_faces(&points, &faces, true, wrapped);
        let s = built(&ex);
        assert_eq!(s.faces.iter().map(|f| f.0).collect::<Vec<_>>(), own);
        let shown = scx_step::presentation::presentation(&ex);
        let coloured: Vec<(u64, [f64; 3])> = (shown.styles.iter())
            .map(|(id, s)| (*id, s.colour))
            .collect();
        assert_eq!(coloured, [(own[1], [1.0, 0.0, 0.0])]);
    }
}

/// A polygon that is not flat lies on the plane through the mean of its corners, each a quarter
/// of `off` from it for one of four corners off by that. Within the allowance (1e-5 mm) nothing
/// is said; past it the import says of every side of it how far it lies from the face
/// (`Note::Projected`). The box is 200 mm^2 by the mean of its four heights.
#[test]
fn a_polygon_that_is_not_flat_is_said_to_be_off_its_plane() {
    for (off, said) in [(1e-7, 0), (1e-5, 0), (1e-4, 4), (0.05, 4)] {
        let (points, faces) = box_of_polygons(off);
        for points in [points.clone(), askew(&points)] {
            let s = built(&solid_of_faces(&points, &faces, true, false));
            let far: Vec<f64> = (s.notes.iter())
                .filter_map(|n| match n {
                    Note::Projected { bound, .. } => Some(*bound),
                    _ => None,
                })
                .collect();
            assert_eq!(far.len(), said, "{off}: {:?}", s.notes);
            for bound in far {
                assert!((bound - 0.25 * off).abs() <= 1e-3 * off, "{off}: {bound}");
            }
            assert_eq!(counts(&s)[2..], [6, 12, 8], "{off}");
            near(vol(&s), 200.0 * (30.0 + 0.25 * off));
        }
    }
}

/// A triangle that is nearly a line, `high` on a side of 10 mm, between the top and a side of
/// the box: the plane is through its three corners whichever way rounding turns it, so the
/// box is the box. Where it is narrower than the allowance the check names its long side. One so
/// thin that its way is only rounding, its corners off its own plane, is refused as degenerate.
#[test]
fn a_needle_of_a_polygon_leaves_the_body_right() {
    let needle = |high: f64| {
        let (mut points, mut faces) = box_of_polygons(0.0);
        points.push([5.0, high, 30.0]);
        faces[1] = vec![(vec![4, 8, 5, 7, 6], true)];
        faces.push(vec![(vec![4, 5, 8], true)]);
        (points, faces)
    };
    let (points, faces) = needle(1e-12);
    let (ex, own) = solid_and_faces(&askew(&points), &faces, true, false);
    let e = try_built(&ex).err();
    assert!(
        matches!(e, Some(BuildError::Degenerate { edge }) if edge == own[6]),
        "{e:?}"
    );
    for (high, found) in [(1e-9, 1), (1e-7, 1), (1e-4, 0), (1e-2, 0)] {
        let (points, faces) = needle(high);
        for points in [points.clone(), askew(&points)] {
            let ex = solid_of_faces(&points, &faces, true, false);
            let s = try_built(&ex).unwrap();
            let along = |f: &&scx_check::Finding| matches!(f, scx_check::Finding::EdgeAlongChain { chain, .. } if chain.len() == 2);
            assert_eq!(
                s.findings.list.iter().filter(along).count(),
                found,
                "{high}"
            );
            assert_eq!(s.findings.list.len(), found, "{high}");
            assert_eq!(counts(&s)[2..], [7, 14, 9], "{high}");
            near(vol(&s), 6000.0);
        }
    }
}

/// What gives no plane is no face: a `FACE` bounded by edges, whose surface the file leaves
/// open, is refused as before, also where its first bound is a polygon, and one whose polygons
/// have no area as degenerate.
#[test]
fn a_face_without_a_surface_or_a_plane_is_refused() {
    let tail = |f: &str| {
        let mut w = W::default();
        let q = [
            [0.0, 0.0, 0.0],
            [9.0, 0.0, 0.0],
            [0.0, 7.0, 0.0],
            [4.0, 0.0, 0.0],
        ];
        let v: Vec<(u64, V)> = q.iter().map(|&q| (w.vertex(q), q)).collect();
        let edges: Vec<u64> = (0..3)
            .map(|k| w.line_edge(v[k], v[(k + 1) % 3], true))
            .collect();
        let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
        let run = w.bound(&oes, true, true);
        let p: Vec<u64> = q.iter().map(|&q| w.pt(q)).collect();
        let mut poly = |ids: &[usize]| {
            let ids: Vec<u64> = ids.iter().map(|&i| p[i]).collect();
            let l = w.add(format!("POLY_LOOP('',({}))", list(&ids)));
            w.add(format!("FACE_BOUND('',#{l},.T.)"))
        };
        let (flat, line) = (poly(&[0, 1, 2]), poly(&[0, 3, 1]));
        let bounds = match f {
            "edges" => vec![run],
            "both" => vec![flat, run],
            "line" => vec![line],
            _ => vec![flat],
        };
        let id = w.add(format!("FACE('',({}))", list(&bounds)));
        let shell = w.add(format!("OPEN_SHELL('',(#{id}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        (w.file(&[model]), id)
    };
    let (ex, _) = tail("flat");
    near(sheet_area(&built(&ex)), 31.5);
    for f in ["edges", "both"] {
        let e = try_built_with(&tail(f).0, &ReadOptions::default()).err();
        let e = format!("{e:?}");
        assert!(e.contains("a face with a surface"), "{f}: {e}");
    }
    let (ex, id) = tail("line");
    let e = try_built_with(&ex, &ReadOptions::default()).err();
    assert!(
        matches!(e, Some(BuildError::Degenerate { edge }) if edge == id),
        "{e:?}"
    );
}

/// A `FACETED_BREP` cube whose square `POLY_LOOP`s are written as files write them: one with
/// its first point again at its end, one with a point twice in a row, and one wound the other
/// way under a bound of `orientation` `.F.` (the pin's `Builder::poly_loop`, which drops the
/// repeats). Each is still its square: the cube of volume 10³, twelve edges.
#[test]
fn poly_loops_with_repeated_points_or_turned_bounds_are_their_polygons() {
    let mut w = W::default();
    let c: Vec<u64> = (0..8)
        .map(|i| {
            let q = |bit: usize| if i & bit == 0 { 0.0 } else { 10.0 };
            w.pt([q(1), q(2), q(4)])
        })
        .collect();
    let f = |w: &mut W, ids: &[usize], orientation: bool, o: V, z: V, x: V| {
        let ids: Vec<u64> = ids.iter().map(|&i| c[i]).collect();
        poly_face(w, &ids, orientation, o, z, x)
    };
    let (o, t) = ([0.0; 3], [10.0; 3]);
    let faces = [
        // Bottom (-z), its first point again at its end.
        f(
            &mut w,
            &[0, 2, 3, 1, 0],
            true,
            o,
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
        ),
        // Top (+z), a point twice in a row.
        f(
            &mut w,
            &[4, 5, 5, 7, 6],
            true,
            t,
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ),
        // Front (-y), wound clockwise seen from outside under a turned bound.
        f(
            &mut w,
            &[0, 4, 5, 1],
            false,
            o,
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        f(
            &mut w,
            &[2, 3, 7, 6],
            true,
            t,
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        f(
            &mut w,
            &[0, 2, 6, 4],
            true,
            o,
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
        f(
            &mut w,
            &[1, 5, 7, 3],
            true,
            t,
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("FACETED_BREP('cube',#{shell})"));
    let b = built(&w.file(&[solid]));
    assert_eq!(counts(&b), [2, 2, 6, 12, 8]);
    near(vol(&b), 1000.0);
}

/// A `POLY_LOOP` of fewer than three points bounds no polygon: the body is refused naming the loop
/// (as the pin does). One with a side thinner than the resolution is the polygon without it, the
/// triangle here, and the side is noted with the loop's name (#4849).
#[test]
fn a_poly_loop_of_two_points_is_refused_and_a_side_of_no_length_left_out() {
    for second in [None, Some([1e-9, 0.0, 0.0])] {
        let mut w = W::default();
        let a = w.pt([0.0; 3]);
        let bp = w.pt([10.0, 0.0, 0.0]);
        let mut ids = vec![a, bp];
        if let Some(q) = second {
            let c = w.pt([0.0, 10.0, 0.0]);
            let near_a = w.pt(q);
            ids.extend([c, near_a]);
        }
        let (face, l) = poly_face_loop(
            &mut w,
            &ids,
            true,
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        );
        let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let made = try_built(&w.file(&[model]));
        if second.is_none() {
            let e = made.unwrap_err();
            assert!(
                matches!(e, BuildError::Degenerate { edge } if edge == l),
                "{e:?}"
            );
            continue;
        }
        let b = made.unwrap();
        assert_eq!(
            (b.body.edges().len(), b.body.vertices().len()),
            (3, 3),
            "{:?}",
            b.notes
        );
        assert!(
            matches!(*b.notes, [Note::EdgeCollapsed { edge, vertices }]
                if edge == l && vertices == [ids[0], ids[3]]),
            "{:?}",
            b.notes
        );
    }
}

/// A cube file with one reference or kind spoilt at a time: each is a typed refusal (a body
/// skipped with its reason, an unbuilt body with its cause, or an error of the whole file) and
/// the unspoilt cube is the only body built; none panics.
#[test]
fn a_hostile_topology_is_a_typed_refusal_never_a_panic() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.rep(&[solid], 1e-7, false);
    let text = w.s.clone();
    let imported = |t: &str| {
        let ex = exchange(t);
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        import(&ex, &ReadOptions::default(), &mut cx).map(|i| i.built.len())
    };
    assert_eq!(imported(&text), Ok(1));
    let first_id = |t: &str, head: &str| -> String {
        t.split_once(head)
            .unwrap()
            .1
            .chars()
            .take_while(char::is_ascii_digit)
            .collect()
    };
    let cases: Vec<(&str, String)> = vec![
        (
            "missing shell",
            text.replace("MANIFOLD_SOLID_BREP('',#", "MANIFOLD_SOLID_BREP('',#9999"),
        ),
        (
            "missing face",
            text.replacen("CLOSED_SHELL('',(#", "CLOSED_SHELL('',(#9999,#", 1),
        ),
        ("a face twice", {
            let f = first_id(&text, "CLOSED_SHELL('',(#");
            text.replacen("CLOSED_SHELL('',(#", &format!("CLOSED_SHELL('',(#{f},#"), 1)
        }),
        ("a face missing", {
            let (head, rest) = text.split_once("CLOSED_SHELL('',(#").unwrap();
            let (_, rest) = rest.split_once(',').unwrap();
            format!("{head}CLOSED_SHELL('',({rest}")
        }),
        (
            "a cycle of oriented faces",
            format!("{text}#9000=ORIENTED_FACE('',*,#9000,.T.);").replacen(
                "CLOSED_SHELL('',(#",
                "CLOSED_SHELL('',(#9000,#",
                1,
            ),
        ),
        (
            "a cycle of oriented edges",
            format!("{text}#9000=ORIENTED_EDGE('',*,*,#9000,.T.);").replacen(
                "EDGE_LOOP('',(#",
                "EDGE_LOOP('',(#9000,#",
                1,
            ),
        ),
        ("an open loop", {
            let (head, rest) = text.split_once("EDGE_LOOP('',(#").unwrap();
            let (_, rest) = rest.split_once(',').unwrap();
            format!("{head}EDGE_LOOP('',({rest}")
        }),
        (
            "an unsupported vertex",
            text.replacen("=VERTEX_POINT(", "=VERTEX_X(", 1),
        ),
        (
            "an unsupported edge",
            text.replacen("=EDGE_CURVE(", "=SUBEDGE(", 1),
        ),
        (
            "a face on a hyperbola's plane",
            text.replacen("PLANE('',", "HYPERBOLA('',", 1),
        ),
        ("a degenerate torus", {
            let (head, rest) = text.split_once("PLANE('',#").unwrap();
            let a: String = rest.chars().take_while(char::is_ascii_digit).collect();
            let (_, rest) = rest.split_once(')').unwrap();
            format!("{head}DEGENERATE_TOROIDAL_SURFACE('',#{a},1.,2.,.T.){rest}")
        }),
        ("a non-boolean same_sense", {
            let (head, rest) = text.split_once("ADVANCED_FACE(").unwrap();
            format!(
                "{head}ADVANCED_FACE({}",
                rest.replacen(",.T.);", ",.U.);", 1)
            )
        }),
        (
            "an unsupported loop",
            text.replacen("EDGE_LOOP(", "POLY_LOOP(", 1),
        ),
    ];
    for (what, t) in &cases {
        assert_ne!(t, &text, "{what}: the edit applied");
        assert_ne!(imported(t), Ok(1), "{what}: still built a body");
    }
}

/// The data section of a file of one cube, one cylinder and one cube with a void: the three
/// bases the sweep below spoils, and the source of the check that a body read back from them
/// passes the import check with nothing found.
fn fuzz_bases() -> Vec<String> {
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let mut bases = Vec::new();
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        none,
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    w.rep(&[solid], 1e-7, false);
    bases.push(w.s);
    let mut w = W::default();
    let solid = cylinder_body(&mut w, 5.0, 10.0);
    w.rep(&[solid], 1e-7, false);
    bases.push(w.s);
    let mut w = W::default();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let flip = BoxStyle {
        flip_faces: true,
        ..Default::default()
    };
    let inner = box_faces(&mut w, [4.0; 3], [6.0; 3], flip, none);
    let inner = closed_shell(&mut w, &inner);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    w.rep(&[solid], 1e-7, false);
    bases.push(w.s);
    bases
}

/// Parse and import `data` as a file; whatever the file says, the answer is an `Ok` or a
/// typed `Err`, never a panic. Returns the number of bodies built.
fn import_text(data: &str) -> Option<usize> {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let ex = parse(&t).ok()?.exchange;
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        import(&ex, &ReadOptions::default(), &mut cx)
            .ok()
            .map(|i| i.built.len())
    }));
    outcome.unwrap_or_else(|_| panic!("a panic on:\n{t}"))
}

/// Every unspoilt base builds its one body with nothing found by the import check; then
/// seeded changes (a digit, a number past any range, a line deleted or doubled, a reference
/// moved to another entity) to each base are read and built without a panic.
#[test]
fn a_file_spoilt_at_random_is_a_typed_answer_never_a_panic() {
    use scx_base::hash::Rng;
    for base in fuzz_bases() {
        assert_eq!(import_text(&base), Some(1));
        let ex = exchange(&base);
        let r = read(&ex, &ReadOptions::default()).unwrap();
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = build(&ex, &r.bodies[0], &mut cx).unwrap();
        assert!(
            got.findings.list.is_empty() && got.findings.undecided.is_empty(),
            "{:?}",
            got.findings
        );
        let lines: Vec<&str> = base.lines().collect();
        let mut rng = Rng::new(0x57E9_0001);
        let numbers = [
            "1.E308", "-1.E308", "0.", "1.E-300", "-0.", "9.E9", "2.", "-1.",
        ];
        for _ in 0..250 {
            let mut v: Vec<String> = lines.iter().map(|s| (*s).to_string()).collect();
            for _ in 0..=(rng.next_u64() % 3) {
                let i = (rng.next_u64() as usize) % v.len();
                match rng.next_u64() % 5 {
                    0 => {
                        v.remove(i);
                    }
                    1 => {
                        let dup = v[i].clone();
                        v.insert(i, dup);
                    }
                    2 => {
                        // One digit becomes another.
                        let digits: Vec<usize> = v[i]
                            .match_indices(|c: char| c.is_ascii_digit())
                            .map(|(k, _)| k)
                            .collect();
                        if let Some(&k) =
                            digits.get((rng.next_u64() as usize) % digits.len().max(1))
                        {
                            let d = char::from(b'0' + (rng.next_u64() % 10) as u8);
                            v[i].replace_range(k..=k, &d.to_string());
                        }
                    }
                    3 => {
                        // The first real number of the line becomes an awkward one.
                        if let Some(k) = v[i]
                            .find(['(', ','])
                            .and_then(|k| v[i][k..].find("0.").map(|j| j + k))
                        {
                            let end = v[i][k..].find([',', ')']).map_or(v[i].len(), |j| j + k);
                            let n = numbers[(rng.next_u64() as usize) % numbers.len()];
                            v[i].replace_range(k..end, n);
                        }
                    }
                    _ => {
                        // A reference moves to another entity.
                        if let Some(k) = v[i]
                            .find("=")
                            .and_then(|k| v[i][k..].find('#').map(|j| j + k))
                        {
                            let end = v[i][k + 1..]
                                .find(|c: char| !c.is_ascii_digit())
                                .map_or(v[i].len(), |j| j + k + 1);
                            let to = 1 + rng.next_u64() % (lines.len() as u64);
                            v[i].replace_range(k..end, &format!("#{to}"));
                        }
                    }
                }
                if v.is_empty() {
                    break;
                }
            }
            let _ = import_text(&(v.join("\n") + "\n"));
        }
    }
}

/// An `ORIENTED_FACE` in a shell wraps a face and may reverse it: a sheet of one face of the
/// unit cube, listed as the face and as an oriented face of either orientation, is the same
/// sheet of area 1 (a closed form), whichever way the wrapper turns the face, and the built
/// face maps to the wrapped face's entity.
#[test]
fn a_shell_listing_an_oriented_face_reads_the_face_it_wraps() {
    for wrapper in [None, Some(".T."), Some(".F.")] {
        let mut w = W::default();
        let none = &mut |_: &mut W, _: f64| Vec::new();
        let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
        let listed = match wrapper {
            None => faces[0],
            Some(o) => w.add(format!("ORIENTED_FACE('',*,#{},{o})", faces[0])),
        };
        let shell = w.add(format!("OPEN_SHELL('',(#{listed}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let s = try_built(&w.file(&[model]))
            .unwrap_or_else(|e| panic!("{wrapper:?}: {e} ({})", e.name()));
        assert_eq!(s.kind, SolidOrSheet::Sheet);
        assert_eq!(s.faces.len(), 1);
        assert_eq!(s.faces[0].0, faces[0]);
        assert!(
            (sheet_area(&s) - 1.0).abs() < 1e-9,
            "{wrapper:?}: {}",
            sheet_area(&s)
        );
    }
}

/// The unit cube with each face listed through an `ORIENTED_FACE` of either orientation, a
/// `.F.` one wrapping the face written inside out (its surface sense and bounds turned): the
/// solid is the cube, volume 1 and area 6, its shell oriented by the wrappers (no face is
/// turned by parity or by the volume sign).
#[test]
fn a_closed_shell_of_oriented_faces_of_both_senses_is_the_cube() {
    for turned in [false, true] {
        let mut w = W::default();
        let none = &mut |_: &mut W, _: f64| Vec::new();
        let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
        let listed: Vec<u64> = faces
            .iter()
            .enumerate()
            .map(|(i, &f)| {
                if turned && i % 2 == 0 {
                    let inner = inside_out(&mut w, f);
                    w.add(format!("ORIENTED_FACE('',*,#{inner},.F.)"))
                } else {
                    w.add(format!("ORIENTED_FACE('',*,#{f},.T.)"))
                }
            })
            .collect();
        let shell = closed_shell(&mut w, &listed);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert_eq!(s.faces.len(), 6);
        assert!(
            !s.notes
                .iter()
                .any(|n| matches!(n, Note::TurnedFace { .. } | Note::TurnedShell { .. })),
            "{turned}: {:?}",
            s.notes
        );
        near(vol(&s), 1.0);
        near(sheet_area(&s), 6.0);
    }
}

/// A copy of the `ADVANCED_FACE` `face` written inside out: its `same_sense` and each bound's
/// orientation flipped (an `ORIENTED_FACE` of `.F.` round it is the face again).
fn inside_out(w: &mut W, face: u64) -> u64 {
    let text = w.text(face);
    let flip = |t: &str| {
        t.replace(",.T.)", ",.X.)")
            .replace(",.F.)", ",.T.)")
            .replace(",.X.)", ",.F.)")
    };
    let ids = ids_in(&text);
    let (&surface, bounds) = ids.split_last().unwrap();
    let bounds: Vec<u64> = bounds
        .iter()
        .map(|&b| {
            let t = flip(&w.text(b));
            w.add(t)
        })
        .collect();
    let same = text.contains(",.T.)");
    w.add(format!(
        "ADVANCED_FACE('',({}),#{surface},{})",
        list(&bounds),
        b(!same)
    ))
}

/// The entity references in `text`, in order.
fn ids_in(text: &str) -> Vec<u64> {
    text.split('#')
        .skip(1)
        .filter_map(|p| p.split(|c: char| !c.is_ascii_digit()).next()?.parse().ok())
        .collect()
}

/// A wedge of a cylinder 10 mm in radius and 5 mm high, from -120 to 180 degrees, whose one top
/// corner is written 8 um off the cylinder and 0.1 um low, under an uncertainty of 0.02 mm. The
/// gap is inside the uncertainty, but the edge from that corner is a line 8 um skew to every
/// ruling of the cylinder, so it lies on no uv line there. Its pcurve is its projection's
/// closed form, the ruling nearest it ([`Note::Projected`], no fit made), its certified bound
/// within the uncertainty; the pin fits one.
#[test]
fn a_line_a_hair_skew_to_its_cylinders_ruling_takes_the_nearest_ruling() {
    let (r, h): (f64, f64) = (10.0, 5.0);
    let (from, to) = (-2.0 * PI / 3.0, PI);
    let (off, below, past) = (0.008, 1e-4, 1e-4);
    let mut w = W::default();
    let v = |w: &mut W, p: V| (w.vertex(p), p);
    let on = |a: f64, rr: f64, z: f64| [rr * fmath::cos(a), rr * fmath::sin(a), z];
    let (a0, a1) = (v(&mut w, [0.0; 3]), v(&mut w, [0.0, 0.0, h]));
    let (p0, p1) = (v(&mut w, on(from, r, 0.0)), v(&mut w, on(from, r, h)));
    let (q0, q1) = (
        v(&mut w, on(to, r, 0.0)),
        v(&mut w, on(to + past, r + off, h - below)),
    );
    let edge = |w: &mut W, a: (u64, V), b: (u64, V)| w.line_edge(a, b, true);
    let (axis, e_p, e_q) = (
        edge(&mut w, a0, a1),
        edge(&mut w, p0, p1),
        edge(&mut w, q0, q1),
    );
    let (r_pb, r_qb) = (edge(&mut w, a0, p0), edge(&mut w, a0, q0));
    let (r_pt, r_qt) = (edge(&mut w, a1, p1), edge(&mut w, a1, q1));
    let arc = |w: &mut W, a: (u64, V), b: (u64, V), z: f64| {
        let c = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", a.0, b.0))
    };
    let (arc_b, arc_t) = (arc(&mut w, p0, q0, 0.0), arc(&mut w, p1, q1, h));
    let ax = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{ax},{})", real(r)));
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64, same_sense: bool| {
        let oes: Vec<u64> = uses.iter().map(|&(e, f)| w.oe(e, f)).collect();
        let b = w.bound(&oes, true, true);
        w.face(&[b], surface, same_sense)
    };
    let bottom = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let side_q = w.plane(
        [0.0; 3],
        [-fmath::sin(to), fmath::cos(to), 0.0],
        [fmath::cos(to), fmath::sin(to), 0.0],
    );
    let side_p = w.plane(
        [0.0; 3],
        [fmath::sin(from), -fmath::cos(from), 0.0],
        [fmath::cos(from), fmath::sin(from), 0.0],
    );
    let faces = [
        face(
            &mut w,
            &[(e_q, true), (arc_t, false), (e_p, false), (arc_b, true)],
            cyl,
            true,
        ),
        face(
            &mut w,
            &[(r_qb, true), (arc_b, false), (r_pb, false)],
            bottom,
            false,
        ),
        face(
            &mut w,
            &[(r_pt, true), (arc_t, true), (r_qt, false)],
            top,
            true,
        ),
        face(
            &mut w,
            &[(axis, true), (r_qt, true), (e_q, false), (r_qb, false)],
            side_q,
            true,
        ),
        face(
            &mut w,
            &[(r_pb, true), (e_p, true), (r_pt, false), (axis, false)],
            side_p,
            true,
        ),
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('wedge',#{shell})"));
    let s = try_built(&w.file_in(&[solid], 2e-2, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert!(
        s.notes.iter().any(|n| matches!(
            n,
            Note::Projected { edge, bound, .. } if *edge == e_q && *bound <= 2e-2
        )),
        "{:?}",
        s.notes
    );
}

/// A corner written 5 mm off the lines through it, under an uncertainty of 0.1 um, is not
/// refused for its size: the build raises the vertex's accuracy to the certified gap, which
/// encloses the 5 mm, records the raise, and notes that it is past the accuracy ratio.
/// The pin refuses it (`raise_vertex`, 1.5 times the gap past its 1 mm largest tolerance,
/// an SMLib limit): scx keeps the body, true to its record (more correct).
#[test]
fn a_vertex_far_off_its_edges_is_raised_and_noted_not_refused() {
    let off = 5.0;
    let s = try_built(&cube(BoxStyle {
        off_vertex: Some(off),
        ..Default::default()
    }))
    .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    let raised: Vec<_> = s.raised.iter().collect();
    assert_eq!(raised.len(), 1, "{raised:?}");
    assert!(
        raised[0].after >= off && raised[0].after <= off + 1e-3,
        "{:?}",
        raised[0]
    );
    assert!(
        s.notes.iter().any(|n| matches!(n, Note::PastRatio { .. })),
        "{:?}",
        s.notes
    );
}

/// One full horn torus (`R = r`) face, as pin #23153 writes it: a `TOROIDAL_SURFACE` (or
/// `DEGENERATE_TOROIDAL_SURFACE`) bounded by the meridian circle at longitude `meridian` and,
/// with `parallel` `Some(w)`, the parallel at tube angle `w`, the loop
/// `(-meridian, +parallel, +meridian, -parallel)`; with `None` by the meridian slit alone,
/// its vertex at tube angle `start` (`PI` is the pinch pole).
#[allow(clippy::too_many_arguments)]
fn horn_torus_face(
    w: &mut W,
    origin: V,
    axis: V,
    ref_dir: V,
    r: f64,
    meridian: f64,
    parallel: Option<f64>,
    start: f64,
    degenerate: bool,
    same_sense: bool,
) -> u64 {
    let dot = |a: V, b: V| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let scale = |a: V, s: f64| [a[0] * s, a[1] * s, a[2] * s];
    let plus = |a: V, b: V| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let unit = |a: V| scale(a, 1.0 / dot(a, a).sqrt());
    let cross = |a: V, b: V| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let z = unit(axis);
    let x = unit(sub3(ref_dir, scale(z, dot(ref_dir, z))));
    let y = cross(z, x);
    let (su, cu) = fmath::sin_cos(meridian);
    let radial = plus(scale(x, cu), scale(y, su));
    let tangent = cross(z, radial);
    let (sw, cw) = fmath::sin_cos(parallel.unwrap_or(start));
    let at = plus(
        origin,
        plus(scale(radial, r * (1.0 + cw)), scale(z, r * sw)),
    );
    let v = w.vertex(at);
    let m_ref = plus(scale(radial, cw), scale(z, sw));
    let mc = w.circle(plus(origin, scale(radial, r)), neg(tangent), m_ref, r);
    let m = w.add(format!("EDGE_CURVE('',#{v},#{v},#{mc},.T.)"));
    let oes = if parallel.is_some() {
        let pc = w.circle(plus(origin, scale(z, r * sw)), z, radial, r * (1.0 + cw));
        let p = w.add(format!("EDGE_CURVE('',#{v},#{v},#{pc},.T.)"));
        vec![w.oe(m, false), w.oe(p, true), w.oe(m, true), w.oe(p, false)]
    } else {
        vec![w.oe(m, false), w.oe(m, true)]
    };
    let bound = w.bound(&oes, true, true);
    let a = w.axis(origin, z, x);
    let surface = if degenerate {
        w.add(format!(
            "DEGENERATE_TOROIDAL_SURFACE('',#{a},{},{},.T.)",
            real(r),
            real(r)
        ))
    } else {
        w.add(format!("TOROIDAL_SURFACE('',#{a},{},{})", real(r), real(r)))
    };
    w.face(&[bound], surface, same_sense)
}

/// The horn torus face closed as one solid, built: `2 pi^2 r^3` in volume and `4 pi^2 r^2` in
/// area.
#[track_caller]
fn horn_torus_is_its_closed_form(w: W, face: u64, uncertainty: f64, r: f64, label: &str) {
    horn_torus_closed(w, face, uncertainty, r, label, false);
}

/// [`horn_torus_is_its_closed_form`]; with `pinch`, its one finding the pinch, where the
/// solid's two lobes meet at a vertex (as a made horn torus has).
#[track_caller]
fn horn_torus_closed(w: W, face: u64, uncertainty: f64, r: f64, label: &str, pinch: bool) {
    let mut w = w;
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = try_built(&w.file_in(&[solid], uncertainty, false))
        .unwrap_or_else(|e| panic!("{label}: {e} ({})", e.name()));
    if pinch {
        assert!(
            matches!(
                s.findings.list[..],
                [scx_check::Finding::VertexNotManifold { pieces: 2, .. }]
            ),
            "{label}: {:?}",
            s.findings.list
        );
    } else {
        assert!(s.findings.list.is_empty(), "{label}: {:?}", s.findings.list);
    }
    assert_eq!(counts(&s)[0], 2, "{label}: {:?}", counts(&s));
    let (v, a) = (2.0 * PI * PI * r * r * r, 4.0 * PI * PI * r * r);
    assert!(
        (vol(&s) - v).abs() <= 1e-7 * v,
        "{label}: volume {} vs {v}",
        vol(&s)
    );
    assert!(
        (sheet_area(&s) - a).abs() <= 1e-7 * a,
        "{label}: area {} vs {a}",
        sheet_area(&s)
    );
}

/// Pin #23153 (#21218): a full horn torus, one face bounded by a meridian and a parallel
/// seam, imports as one solid of the closed form's volume and area, in every frame, at any
/// meridian and parallel, written as a `DEGENERATE_TOROIDAL_SURFACE` (outer part). The
/// meridian is split at the pinch pole (the pin's `split_at_poles`).
#[test]
fn a_full_horn_torus_with_meridian_and_parallel_is_its_closed_form() {
    let z = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let cases = [
        ("origin, uncertainty 2e-5", [0.0; 3], z, x, 0.0, 0.0, 2e-5),
        (
            "tilted off the origin",
            [17.3, -9.4, 5.2],
            [1.0, 2.0, 3.0],
            [2.0, -1.0, 0.0],
            0.0,
            0.0,
            1e-7,
        ),
        ("meridian off the reference", [0.0; 3], z, x, 0.7, 0.0, 1e-7),
        ("parallel at the top", [0.0; 3], z, x, 0.0, PI / 2.0, 1e-7),
    ];
    for (label, o, axis, rd, lon, par, tol) in cases {
        let mut w = W::default();
        let f = horn_torus_face(&mut w, o, axis, rd, 5.0, lon, Some(par), 0.0, true, true);
        horn_torus_is_its_closed_form(w, f, tol, 5.0, label);
    }
}

/// Pin #23153 (#21218): the parallel of [`a_full_horn_torus_with_meridian_and_parallel_is_its_closed_form`]
/// 0.14 rad from the pinch. The meridian's gap from the torus beside the pole is taken in
/// the meridian's plane, where it is smooth (PF1152).
#[test]
fn a_full_horn_torus_with_its_parallel_near_the_pinch_is_its_closed_form() {
    let mut w = W::default();
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let f = horn_torus_face(&mut w, [0.0; 3], z, x, 5.0, 0.7, Some(3.0), 0.0, true, true);
    horn_torus_is_its_closed_form(w, f, 1e-7, 5.0, "parallel near the pinch");
}

/// A spike on a disk (the pin's `torus_spike`): the part of a torus whose tube reaches its
/// axis (major radius `major`, minor radius `minor` no smaller, centre `c`) from the circle a
/// tube radius below `c` up to the nearest point where the tube meets the axis, its face
/// bounded by that circle and a `VERTEX_LOOP` there, closed by the disk in the circle. The
/// torus is a plain `TOROIDAL_SURFACE`, or with `outer` a `DEGENERATE_TOROIDAL_SURFACE` of that
/// `select_outer`. Built, with no findings.
fn torus_spike(c: V, major: f64, minor: f64, outer: Option<bool>) -> Built {
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let below = [c[0], c[1], c[2] - minor];
    let mut w = W::default();
    let v = w.vertex([c[0] + major, c[1], c[2] - minor]);
    let k = w.circle(below, z, x, major);
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
    let apex = w.vertex([c[0], c[1], c[2] - (minor * minor - major * major).sqrt()]);
    let point = w.add(format!("VERTEX_LOOP('',#{apex})"));
    let point = w.add(format!("FACE_BOUND('',#{point},.T.)"));
    let a = w.axis(c, z, x);
    let torus = w.add(torus_entity(a, major, minor, outer));
    // The torus's normal points out of its tube, into the spike: the face is its other side.
    let o = w.oe(rim, true);
    let bound = w.bound(&[o], false, true);
    let side = w.face(&[point, bound], torus, false);
    let plane = w.plane(below, z, x);
    let o = w.oe(rim, false);
    let bound = w.bound(&[o], false, true);
    let disk = w.face(&[bound], plane, false);
    let shell = closed_shell(&mut w, &[side, disk]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('spike',#{shell})"));
    built(&w.file(&[solid]))
}

/// The torus entity on the axis placement `a`: plain, or degenerate with `select_outer`.
fn torus_entity(a: u64, major: f64, minor: f64, outer: Option<bool>) -> String {
    match outer {
        Some(outer) => format!(
            "DEGENERATE_TOROIDAL_SURFACE('',#{a},{},{},{})",
            real(major),
            real(minor),
            if outer { ".T." } else { ".F." }
        ),
        None => format!("TOROIDAL_SURFACE('',#{a},{},{})", real(major), real(minor)),
    }
}

/// [`torus_spike`] of a horn torus of radius `r`, written plain or (with `degenerate`) as
/// the `DEGENERATE_TOROIDAL_SURFACE` (outer part) scx writes: its pole at `c`.
fn horn_torus_spike(c: V, r: f64, degenerate: bool) -> Built {
    torus_spike(c, r, r, degenerate.then_some(true))
}

/// Pin `a_horn_torus_face_to_its_pole_has_a_form_that_ends_on_the_pole`: a horn torus face
/// that reaches its pole, the torus off the origin as far as 1e6, is read as the horn (its
/// radii equal), its face ending on the pole. The solid has the volume under the tube's
/// quarter arc, `pi r^3 (5/3 - pi/2)` (truth: the disk's cylinder less the tube's quarter
/// revolved, Pappus). Both STEP forms of the horn read the same.
#[test]
fn a_horn_torus_face_to_its_pole_is_the_spike_under_its_quarter_arc() {
    let r: f64 = 1.3;
    let want = PI * r * r * r * (5.0 / 3.0 - 0.5 * PI);
    for c in [
        [0.0; 3],
        [137.3, 23.7, 17.9],
        [44.58, -23.18, 17.91],
        [3.3, 3.3, 3.3],
        [1e3, 1e3, 1e3],
        [0.0, 0.0, 1e6],
    ] {
        for degenerate in [false, true] {
            let s = horn_torus_spike(c, r, degenerate);
            assert_eq!(s.kind, SolidOrSheet::Solid, "{c:?} {degenerate}");
            assert!(
                (vol(&s) - want).abs() <= 1e-5 * want,
                "{c:?} {degenerate}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// The volume of [`torus_spike`]: the disk's cylinder below the tube, `pi R^2 r`, less the
/// tube's lower arc from the rim to the apex turned about the axis,
/// `2 pi int_0^R rho sqrt(r^2 - (R - rho)^2) d rho = 2 pi (R A - B)` with
/// `A = (R sqrt(r^2 - R^2) + r^2 asin(R / r)) / 2` and `B = (r^3 - (r^2 - R^2)^(3/2)) / 3`.
fn spike_volume(major: f64, minor: f64) -> f64 {
    let (big, r) = (major, minor);
    let root = (r * r - big * big).sqrt();
    let a = 0.5 * (big * root + r * r * fmath::asin(big / r));
    let b = (r * r * r - root * root * root) / 3.0;
    PI * big * big * r - 2.0 * PI * (big * a - b)
}

/// Pin `a_spindle_torus_a_hair_from_a_horn_ends_its_form_where_its_tube_crosses_the_axis`, and
/// spindles well past a horn: a torus face whose tube crosses its axis is the apple (the outer
/// part, its tube arc on the face's side of the axis, PF1067) up to the apex, written plain (the
/// part by the face's side) or degenerate with `select_outer` true. A hair from a horn
/// (minor 1e-9 over major) the apex is 5.1e-5 below the centre, not on it. The solid has the
/// volume [`spike_volume`] (Pappus).
#[test]
fn a_spindle_torus_spike_is_its_apple_up_to_the_apex() {
    let pin = [[0.0; 3], [137.3, 23.7, 17.9], [0.0, 0.0, 1e4]];
    for (major, minor) in [(1.3, 1.3 + 1e-9), (1.3, 2.0), (0.5, 2.0)] {
        let want = spike_volume(major, minor);
        for &c in &pin {
            for outer in [None, Some(true)] {
                let s = torus_spike(c, major, minor, outer);
                assert_eq!(s.kind, SolidOrSheet::Solid, "{c:?} {outer:?}");
                assert!(
                    (vol(&s) - want).abs() <= 1e-5 * want,
                    "{major} {minor} {c:?} {outer:?}: {} vs {want}",
                    vol(&s)
                );
            }
        }
    }
}

/// Half a lemon: the inner part of a spindle torus (centre `c`) from its widest circle, in the
/// plane of `c`, down to the apex below, closed by the disk in that circle; the torus plain or
/// degenerate with `select_outer` false. The volume `pi int_0^h (sqrt(r^2 - z^2) - R)^2 dz`,
/// `h = sqrt(r^2 - R^2)`, is `pi ((r^2 + R^2) h - h^3 / 3 - R (h R + r^2 asin(h / r)))`.
#[test]
fn a_face_on_a_spindle_torus_lemon_is_the_lemon() {
    let (major, minor): (f64, f64) = (0.5, 2.0);
    let h = (minor * minor - major * major).sqrt();
    let want = PI
        * ((minor * minor + major * major) * h
            - h * h * h / 3.0
            - major * (h * major + minor * minor * fmath::asin(h / minor)));
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for c in [[0.0; 3], [137.3, 23.7, 17.9]] {
        for outer in [None, Some(false)] {
            let mut w = W::default();
            let v = w.vertex([c[0] + minor - major, c[1], c[2]]);
            let k = w.circle(c, z, x, minor - major);
            let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
            let apex = w.vertex([c[0], c[1], c[2] - h]);
            let point = w.add(format!("VERTEX_LOOP('',#{apex})"));
            let point = w.add(format!("FACE_BOUND('',#{point},.T.)"));
            let a = w.axis(c, z, x);
            let torus = w.add(torus_entity(a, major, minor, outer));
            // The torus's normal points into the lemon: the face is its other side.
            let o = w.oe(rim, false);
            let bound = w.bound(&[o], false, true);
            let side = w.face(&[point, bound], torus, false);
            let plane = w.plane(c, z, x);
            let o = w.oe(rim, true);
            let bound = w.bound(&[o], false, true);
            let disk = w.face(&[bound], plane, true);
            let shell = closed_shell(&mut w, &[side, disk]);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('lemon',#{shell})"));
            let s = built(&w.file(&[solid]));
            assert!(
                (vol(&s) - want).abs() <= 1e-5 * want,
                "{c:?} {outer:?}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// The pin's `spindle_torus_band`: a band round a spindle torus (as the round end of a pin),
/// between its widest circle (its vertex at angle `at`) and the circle 60 degrees down the
/// tube (its vertex at 0.3 rad), closed by a disk on each, is the apple's band: built, with no
/// findings, the volume `pi int_0^h (R + sqrt(r^2 - z^2))^2 dz`, `h = r sin(pi / 3)`, which is
/// `pi ((R^2 + r^2) h - h^3 / 3 + R (h sqrt(r^2 - h^2) + r^2 asin(h / r)))`.
fn spindle_torus_band(major: f64, minor: f64, at: f64) {
    let low = -PI / 3.0;
    let (r_low, z_low) = (major + minor * fmath::cos(low), minor * fmath::sin(low));
    let mut w = W::default();
    let ring = |w: &mut W, r: f64, z: f64, at: f64| {
        let x = [fmath::cos(at), fmath::sin(at), 0.0];
        let v = w.vertex([r * x[0], r * x[1], z]);
        let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], x, r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let equator = ring(&mut w, major + minor, 0.0, at);
    let lower = ring(&mut w, r_low, z_low, 0.3);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(torus_entity(a, major, minor, None));
    // The band lies below the equator (running -u) and above the lower circle (running +u).
    let (x, y) = (w.oe(equator, false), w.oe(lower, true));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let band = w.face(&[bx, by], torus, true);
    let top = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(equator, true);
    let bx = w.bound(&[x], true, true);
    let top = w.face(&[bx], top, true);
    let bottom = w.plane([0.0, 0.0, z_low], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(lower, false);
    let bx = w.bound(&[x], true, true);
    let bottom = w.face(&[bx], bottom, true);
    let shell = closed_shell(&mut w, &[band, top, bottom]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('pin end',#{shell})"));
    let s = built(&w.file(&[solid]));
    let (big, r, h) = (major, minor, -z_low);
    let want = PI
        * ((big * big + r * r) * h - h * h * h / 3.0
            + big * (h * (r * r - h * h).sqrt() + r * r * fmath::asin(h / r)));
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{major} {minor} {at}: {} vs {want}",
        vol(&s)
    );
}

/// Pin `a_band_round_a_spindle_torus_gets_its_seam_on_a_quarter_line`: the pin end's radii,
/// both circles' vertices off the quarter lines (at 0.5 and 0.3 rad), so the seam lies on the
/// form's start line with both circles split there (PF1068); a seam at a vertex left the
/// widest circle's use across the period's end, where its pcurve fit missed.
#[test]
fn a_band_round_a_spindle_torus_is_its_apple_band() {
    spindle_torus_band(0.84455, 1.905, 0.5);
}

/// Pin `a_spindle_torus_band_splits_its_circle_just_short_of_a_vertex_near_the_quarter_line`:
/// a widest circle of radius 100 with its vertex 5e-9 rad round from the quarter line.
#[test]
fn a_spindle_torus_band_with_its_vertex_a_hair_off_the_quarter_line_is_its_apple_band() {
    spindle_torus_band(40.0, 60.0, 5e-9);
}

/// Pin #23153 wrote the horn torus as a plain `TOROIDAL_SURFACE` of equal radii too; the pin
/// reads it, its radii equal, as the horn ([`horn_torus_spike`]), and so does scx. Bounded by
/// its meridian and a parallel, the full horn reads as the degenerate form does: the same
/// surface, not a refusal of its geometry.
#[test]
fn a_full_horn_torus_written_as_a_plain_toroidal_surface_reads_as_the_horn() {
    let outcome = |degenerate: bool| {
        let mut w = W::default();
        let f = horn_torus_face(
            &mut w,
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            5.0,
            0.0,
            Some(0.0),
            0.0,
            degenerate,
            true,
        );
        let shell = closed_shell(&mut w, &[f]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
        try_built(&w.file_in(&[solid], 1e-7, false))
            .map(|s| vol(&s))
            .map_err(|e| e.name())
    };
    let plain = outcome(false);
    assert_ne!(plain, Err("step_bad_geometry"));
    assert_eq!(plain, outcome(true));
}

/// Pin #23153: a full horn torus bounded by its meridian slit alone, starting at the outer
/// equator or off the grid, is the same solid: the slit is closed round the tube and the
/// circle round the axis through its start is the second seam, as on a ring torus (the pin's
/// `torus_slit`, which takes every torus).
#[test]
fn a_full_horn_torus_with_its_meridian_slit_alone_is_its_closed_form() {
    horn_torus_slit_alone(&[("equator", 0.0), ("off the grid", 0.3)]);
}

/// Pin #23153: the slit of [`a_full_horn_torus_with_its_meridian_slit_alone_is_its_closed_form`]
/// starting at the pinch pole. The circle round the axis through the start has no radius
/// there, so the seam pass takes the slit, pole to pole, as scx writes a horn torus: the solid
/// is the closed form, its one finding the pinch where its lobes meet.
#[test]
fn a_full_horn_torus_with_its_meridian_slit_alone_from_the_pinch_is_its_closed_form() {
    horn_torus_slit_alone(&[("pinch pole", PI)]);
}

/// The horn torus of radius 5 bounded by its meridian slit at longitude 0.4 alone, starting
/// at each tube angle of `starts`, is its closed form.
fn horn_torus_slit_alone(starts: &[(&str, f64)]) {
    for &(label, start) in starts {
        let mut w = W::default();
        let f = horn_torus_face(
            &mut w,
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            5.0,
            0.4,
            None,
            start,
            true,
            true,
        );
        horn_torus_closed(w, f, 1e-7, 5.0, label, start == PI);
    }
}

/// Pin #23153: a full horn torus as a void in a 40 cube takes `2 pi^2 r^3` from it.
#[test]
fn a_full_horn_torus_void_in_a_cube_takes_its_closed_form() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [-20.0; 3], [20.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let f = horn_torus_face(
        &mut w,
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        5.0,
        0.0,
        Some(0.0),
        0.0,
        true,
        false,
    );
    let inner = closed_shell(&mut w, &[f]);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.T.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    let want = 40.0 * 40.0 * 40.0 - 2.0 * PI * PI * 125.0;
    assert!(
        (vol(&s) - want).abs() <= 1e-7 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin #22997: a ring torus (R 11, r 1) whose one face has no bounds at all, the writer
/// leaving out both its seams: all of the surface, a closed solid. Truth `2 pi^2 R r^2` and
/// `4 pi^2 R r`, both face senses.
#[test]
fn a_ring_torus_with_no_bounds_is_its_closed_form() {
    for same_sense in [true, false] {
        let mut w = W::default();
        let a = w.axis([3.0, -4.0, 2.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},11.,1.)"));
        let face = w.face(&[], torus, same_sense);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
        let s = built(&w.file(&[solid]));
        near(vol(&s), 22.0 * PI * PI);
        near(sheet_area(&s), 44.0 * PI * PI);
    }
}

/// Pin #22997: an unbounded ring torus (R 3, r 1) facing inward, the void of a 10 cube.
/// Truth `1000 - 6 pi^2`.
#[test]
fn an_unbounded_inward_ring_torus_is_a_void() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [-5.0; 3], [5.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},3.,1.)"));
    let face = w.face(&[], torus, false);
    let inner = closed_shell(&mut w, &[face]);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.T.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    near(vol(&s), 1000.0 - 6.0 * PI * PI);
}

/// Pin #22997: the seams are taken as missing only on a ring torus with no bounds: a horn
/// (R = r) or spindle (R < r) torus with none, and a ring with a vertex loop, are not read
/// as whole tori.
#[test]
fn only_a_ring_torus_with_no_bounds_is_read_whole() {
    for (major, vertex_bound) in [(1.0, false), (0.5, false), (3.0, true)] {
        let mut w = W::default();
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},{},1.)", real(major)));
        let mut bounds = Vec::new();
        if vertex_bound {
            let v = w.vertex([major + 1.0, 0.0, 0.0]);
            let l = w.add(format!("VERTEX_LOOP('',#{v})"));
            bounds.push(w.add(format!("FACE_BOUND('',#{l},.T.)")));
        }
        let face = w.face(&bounds, torus, true);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let e = try_built(&w.file(&[solid]));
        assert!(e.is_err(), "R {major}: read as a body");
    }
}

/// `a × b`.
fn cross3(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The cubic B-spline basis function `i` of the knots `k` at `t`, the last knot included.
fn spline_basis(k: &[f64], i: usize, p: usize, t: f64) -> f64 {
    if p == 0 {
        let last = k[k.len() - 1];
        let inside = (k[i] <= t && t < k[i + 1])
            || (t == last && k[i] < t && t == k[i + 1] && k[i + 1] == last);
        return if inside { 1.0 } else { 0.0 };
    }
    let mut v = 0.0;
    let d = k[i + p] - k[i];
    if d > 0.0 {
        v += (t - k[i]) / d * spline_basis(k, i, p - 1, t);
    }
    let d = k[i + p + 1] - k[i + 1];
    if d > 0.0 {
        v += (k[i + p + 1] - t) / d * spline_basis(k, i + 1, p - 1, t);
    }
    v
}

/// `a x = b` for points, by elimination with the largest pivot of the column.
fn solve_points(mut a: Vec<Vec<f64>>, mut b: Vec<V>) -> Vec<V> {
    for c in 0..a.len() {
        let p = (c + 1..a.len()).fold(c, |best, r| {
            if a[r][c].abs() > a[best][c].abs() {
                r
            } else {
                best
            }
        });
        a.swap(c, p);
        b.swap(c, p);
        let d = a[c][c];
        a[c].iter_mut().for_each(|x| *x /= d);
        b[c].iter_mut().for_each(|x| *x /= d);
        let (pivot_row, pivot_point) = (a[c].clone(), b[c]);
        for (r, (row, point)) in a.iter_mut().zip(b.iter_mut()).enumerate() {
            if r != c && row[c] != 0.0 {
                let f = row[c];
                row.iter_mut()
                    .zip(&pivot_row)
                    .for_each(|(x, y)| *x -= f * y);
                point
                    .iter_mut()
                    .zip(&pivot_point)
                    .for_each(|(x, y)| *x -= f * y);
            }
        }
    }
    b
}

/// The knots of a clamped cubic of `n` control points, its spans equal over `[a, b]`.
fn clamped_knots(n: usize, a: f64, b: f64) -> Vec<f64> {
    let spans = n - 3;
    let mut knots = vec![a; 4];
    knots.extend((1..spans).map(|i| a + (b - a) * i as f64 / spans as f64));
    knots.extend([b; 4]);
    knots
}

/// The knots of a uniform periodic cubic of `n` spans: from -3 to `n + 3`, one apart.
fn periodic_knots(n: usize) -> Vec<f64> {
    (0..n + 7).map(|i| i as f64 - 3.0).collect()
}

/// The `n + 3` control points (the last three the first three again) of the uniform
/// periodic cubic on [`periodic_knots`] through `through(k)` at each whole `k` of `0..n`.
fn periodic_through(n: usize, through: impl Fn(usize) -> V) -> Vec<V> {
    let knots = periodic_knots(n);
    let mut basis = vec![vec![0.0; n]; n];
    for (k, row) in basis.iter_mut().enumerate() {
        for j in 0..n + 3 {
            row[j % n] += spline_basis(&knots, j, 3, k as f64);
        }
    }
    let mut points = solve_points(basis, (0..n).map(through).collect());
    points.extend_from_within(0..3);
    points
}

/// The knots without repeats, and how often each came.
fn distinct_knots(knots: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let (mut distinct, mut mults): (Vec<f64>, Vec<usize>) = (Vec::new(), Vec::new());
    for &k in knots {
        if distinct.last() == Some(&k) {
            if let Some(m) = mults.last_mut() {
                *m += 1;
            }
        } else {
            distinct.push(k);
            mults.push(1);
        }
    }
    (distinct, mults)
}

const COIL_R: f64 = 7.5;
const COIL_TUBE: f64 = 0.55;

/// The volume of two turns of a tube of radius 0.55 mm round a helix of radius 7.5 mm about
/// z, of the given pitch, below the plane `z = z_end`: the tube integrated over the helix
/// angle, the radius and the angle round the wire, with the `(R + s cos f) s` measure.
fn coil_wire_volume_below(pitch: f64, z_end: f64) -> f64 {
    let c = pitch / (2.0 * PI);
    let (nt, ns, nf) = (800_usize, 16_usize, 48_usize);
    let mut sum = 0.0;
    for i in 0..nt {
        let z0 = c * (i as f64 + 0.5) / nt as f64 * 4.0 * PI;
        for j in 0..ns {
            let s = (j as f64 + 0.5) / ns as f64 * COIL_TUBE;
            for k in 0..nf {
                let f = (k as f64 + 0.5) / nf as f64 * 2.0 * PI;
                if z0 + s * fmath::sin(f) < z_end {
                    sum += (COIL_R + s * fmath::cos(f)) * s;
                }
            }
        }
    }
    sum * (4.0 * PI / nt as f64) * (COIL_TUBE / ns as f64) * (2.0 * PI / nf as f64)
}

/// A coil spring wire written as one face with two bounds and no seam (the pin's #23038
/// layout): a tube round two turns of a helix, one B-spline surface closed round the wire on
/// uniform periodic knots (6 spans round, `spans` along it, through points on a tube `scale`
/// times the wire's radius), a flat cap square to the wire at its start and a flat end at
/// `z = z_cut`. The wire's face is bounded by the cap's circle and the cut, each one closed
/// edge round the wire on its exact tube, and nothing joins the two. Uncertainty 1e-5 mm.
fn two_bound_coil_wire(pitch: f64, spans: usize, scale: f64, z_cut: f64) -> Exchange {
    const ROUND: usize = 6;
    const CUT_POINTS: usize = 96;
    let tau = 2.0 * PI;
    let c = pitch / tau;
    let l = fmath::hypot(COIL_R, c);
    // The tangent, the normal towards the axis and the binormal of the helix at angle `a`.
    let frame = |a: f64| -> (V, V, V) {
        let (s, co) = (fmath::sin(a), fmath::cos(a));
        let t = [-COIL_R * s / l, COIL_R * co / l, c / l];
        let n = [-co, -s, 0.0];
        (t, n, cross3(t, n))
    };
    let tube = |a: f64, phi: f64, rho: f64| -> V {
        let (_, n, b) = frame(a);
        let h = [COIL_R * fmath::cos(a), COIL_R * fmath::sin(a), c * a];
        let (cp, sp) = (fmath::cos(phi), fmath::sin(phi));
        [0, 1, 2].map(|i| h[i] + (n[i] * cp + b[i] * sp) * rho)
    };
    let nv = spans + 3;
    let kv = clamped_knots(nv, 0.0, 2.0 * tau);
    let gv: Vec<f64> = (0..nv)
        .map(|i| (kv[i + 1] + kv[i + 2] + kv[i + 3]) / 3.0)
        .collect();
    let av: Vec<Vec<f64>> = gv
        .iter()
        .map(|&t| (0..nv).map(|i| spline_basis(&kv, i, 3, t)).collect())
        .collect();
    let rows: Vec<Vec<V>> = gv
        .iter()
        .map(|&a| {
            periodic_through(ROUND, |k| {
                tube(a, tau * k as f64 / ROUND as f64, COIL_TUBE * scale)
            })
        })
        .collect();
    let net: Vec<Vec<V>> = (0..ROUND + 3)
        .map(|k| solve_points(av.clone(), rows.iter().map(|r| r[k]).collect()))
        .collect();
    let cut_at = |phi: f64| {
        tube(
            (z_cut - COIL_TUBE * fmath::sin(phi) * COIL_R / l) / c,
            phi,
            COIL_TUBE,
        )
    };
    let cut = periodic_through(CUT_POINTS, |k| cut_at(tau * k as f64 / CUT_POINTS as f64));

    let mut w = W {
        s: String::new(),
        n: 0,
    };
    let join = |v: Vec<String>| v.join(",");
    let ones = |n: usize| join(vec!["1".to_string(); n]);
    let reals = |k: &[f64]| join(k.iter().map(|x| real(*x)).collect());
    let surface_rows: Vec<String> = net
        .iter()
        .map(|row| {
            let ids: Vec<u64> = row.iter().map(|p| w.pt(*p)).collect();
            format!("({})", list(&ids))
        })
        .collect();
    let (v_knots, v_mults) = distinct_knots(&kv);
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.T.,.F.,.F.,({}),({}),({}),({}),.UNSPECIFIED.)",
        join(surface_rows),
        ones(ROUND + 7),
        join(v_mults.iter().map(|m| m.to_string()).collect()),
        reals(&periodic_knots(ROUND)),
        reals(&v_knots)
    ));
    let (t0, n0, _) = frame(0.0);
    let v_ring = w.vertex(tube(0.0, 0.0, COIL_TUBE));
    let ring = w.circle(tube(0.0, 0.0, 0.0), t0, n0, COIL_TUBE);
    let e_ring = w.add(format!("EDGE_CURVE('',#{v_ring},#{v_ring},#{ring},.T.)"));
    let cut_ids: Vec<u64> = cut.iter().map(|p| w.pt(*p)).collect();
    let cut_curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({}),({}),.UNSPECIFIED.)",
        list(&cut_ids),
        ones(CUT_POINTS + 7),
        reals(&periodic_knots(CUT_POINTS))
    ));
    let v_cut = w.vertex(cut_at(0.0));
    let e_cut = w.add(format!("EDGE_CURVE('',#{v_cut},#{v_cut},#{cut_curve},.T.)"));
    // The surface's normal points out of the wire: round it (u) then along it (v).
    let oe_start = w.oe(e_ring, true);
    let start = w.bound(&[oe_start], false, true);
    let oe_end = w.oe(e_cut, false);
    let end = w.bound(&[oe_end], false, true);
    let wire = w.face(&[start, end], surface, true);
    let cap_plane = w.plane(tube(0.0, 0.0, 0.0), neg(t0), n0);
    let oe_cap = w.oe(e_ring, false);
    let cap_bound = w.bound(&[oe_cap], true, true);
    let cap = w.face(&[cap_bound], cap_plane, true);
    let end_plane = w.plane([0.0, 0.0, z_cut], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let oe_top = w.oe(e_cut, true);
    let top_bound = w.bound(&[oe_top], true, true);
    let top = w.face(&[top_bound], end_plane, true);
    let shell = closed_shell(&mut w, &[wire, cap, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('wire',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// The pin's #23038: a coil spring wire written as one face bounded by the cap's circle and
/// the cut, each a closed edge once round the wire, with no seam edge between them, is one
/// closed solid of the volume of the wire below its end plane (to 1 %, the fit's own error),
/// its surface on the wire's tube or a little inside or outside it. Two loops that each go
/// once round a closed surface bound a band of it, joined by a seam along the surface's own
/// iso line; where the surface lies off the loops' vertices by more than the uncertainty the
/// seam still starts at each vertex's foot on the surface.
#[test]
fn a_coil_spring_wire_bounded_by_two_closed_edges_and_no_seam_is_its_wire() {
    let mut failed = Vec::new();
    for (pitch, spans, scale, z_cut) in [
        (3.0, 16, 1.0, 4.98),
        (3.0, 16, 0.998, 4.98),
        (3.0, 22, 0.998, 4.98),
        (1.125, 22, 0.996, 1.62),
        (1.125, 22, 1.002, 1.62),
    ] {
        let want = coil_wire_volume_below(pitch, z_cut) * scale * scale;
        let case = format!("pitch {pitch}, {spans} spans, scale {scale}");
        match try_built(&two_bound_coil_wire(pitch, spans, scale, z_cut)) {
            Err(e) => failed.push(format!("{case}: {e} ({})", e.name())),
            Ok(b) => {
                let got = vol(&b);
                if (got - want).abs() > 0.01 * want {
                    failed.push(format!("{case}: {got} against {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// PF1905: the cut of the coil wire above (pitch 1.125, 22 spans, scale 1.002), a closed
/// spline edge a little off its tube, fits its pcurve at every aim the writer may ask: half
/// the zone over the upper end of a bracket of the edge's gap from the tube at most half the
/// zone wide, so anywhere from half the zone to the zone over the gap. The fit once ranked
/// the span its certificate failed on by that bracket's lower end, which can be under what
/// was seen on the span, and so halved a span left unproven instead, to the rounding: of 13
/// aims 1e-7 apart about 0.00323, it built at one alone, and refused the rest after about
/// 100 s each (`step_waits_pcurve_fit` on the whole body once the gap's bound tightened).
#[test]
fn the_coil_wire_cut_fits_its_pcurve_at_every_aim_the_writer_may_ask() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    use scx_surface::{Aim, PcurveAim, Surface, curve_surface_gap, spline_pcurve};
    let b = built(&two_bound_coil_wire(1.125, 22, 1.002, 1.62));
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let wire = b
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap();
    let (curve, over) = b
        .body
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: c @ Curve::Nurbs(_),
                interval,
                ..
            } if e.ends()[0] == e.ends()[1] => Some((c.clone(), *interval)),
            _ => None,
        })
        .unwrap();
    let gap = curve_surface_gap(
        &curve,
        &over,
        wire.surface(),
        Aim::Width(1e-3 * zone),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    for k in 0..=8 {
        let within = gap.lower() + zone * (0.5 + f64::from(k) / 16.0);
        let fit = spline_pcurve(
            &curve,
            wire.surface(),
            over,
            PcurveAim::within(within),
            doc.resolution(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{k}: {gap:?} {within}: {e:?}"));
        assert!(fit.bound <= within, "{k}: {} {within}", fit.bound);
    }
}

fn dot3(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit3(a: V) -> V {
    let l = dot3(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

/// The lens of the pin's #22669 on the sphere of radius 100 about the origin, bounded by two
/// circle arcs that meet at A = (60, 69.28, −40) and B = (60, 69.28, 40): the sphere's circle
/// in the plane x = 60 from A to B through (60, 80, 0), and its circle through B, (`x1`, y, 0)
/// and A back to A. The sphere's frame has its axis along `pole` and its reference direction
/// +z. Written as an open shell, or `closed` by the two planes of the circles, which meet along
/// AB. Returns the file and, in closed form (Gauss-Bonnet), the lens's area, the closed
/// wedge's area and its volume.
fn sphere_lens(x1: f64, pole: V, closed: bool) -> (Exchange, f64, f64, f64) {
    let (radius, x0) = (100.0_f64, 60.0_f64);
    let r1 = (radius * radius - x0 * x0).sqrt();
    let (a, b) = (
        [x0, r1 * 0.75_f64.sqrt(), -0.5 * r1],
        [x0, r1 * 0.75_f64.sqrt(), 0.5 * r1],
    );
    let p = [x1, (radius * radius - x1 * x1).sqrt(), 0.0];
    let n = unit3(cross3(sub3(a, p), sub3(b, p)));
    let d = dot3(n, p);
    let c2 = [n[0] * d, n[1] * d, n[2] * d];
    let r2 = (radius * radius - d * d).sqrt();
    let t1 = unit3(cross3([1.0, 0.0, 0.0], sub3(a, [x0, 0.0, 0.0])));
    let t2 = unit3(cross3(sub3(a, c2), n));
    let alpha = fmath::acos(dot3(t1, t2));
    let phi1 = PI / 3.0;
    let phi2 = fmath::acos(dot3(unit3(sub3(b, c2)), unit3(sub3(a, c2))));
    let lens = radius * radius * (2.0 * alpha - x0 / radius * phi1 + d.abs() / radius * phi2);
    let segment = |r: f64, phi: f64| 0.5 * r * r * (phi - fmath::sin(phi));
    let (s1, s2) = (segment(r1, phi1), segment(r2, phi2));
    let area = lens + s1 + s2;
    let volume = (radius * lens - x0 * s1 + d.abs() * s2) / 3.0;

    let mut w = W::default();
    let (va, vb) = (w.vertex(a), w.vertex(b));
    let k1 = w.circle([x0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], r1);
    let arc1 = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k1},.T.)"));
    let k2 = w.circle(c2, n, unit3(sub3(b, c2)), r2);
    let arc2 = w.add(format!("EDGE_CURVE('',#{vb},#{va},#{k2},.T.)"));
    let fs = w.axis([0.0; 3], unit3(pole), [0.0, 0.0, 1.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{fs},{})", real(radius)));
    let (o1, o2) = (w.oe(arc1, true), w.oe(arc2, true));
    let bound = w.bound(&[o1, o2], false, true);
    let lens_face = w.face(&[bound], sphere, true);
    let item = if closed {
        let chord = w.line_edge((va, a), (vb, b), true);
        let plane1 = w.plane([x0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let plane2 = w.plane(c2, unit3(c2), unit3(sub3(b, c2)));
        let (o1, o2) = (w.oe(arc1, false), w.oe(chord, true));
        let bound = w.bound(&[o1, o2], false, true);
        let side1 = w.face(&[bound], plane1, true);
        let (o1, o2) = (w.oe(arc2, false), w.oe(chord, false));
        let bound = w.bound(&[o1, o2], false, true);
        let side2 = w.face(&[bound], plane2, true);
        let shell = closed_shell(&mut w, &[lens_face, side1, side2]);
        w.add(format!("MANIFOLD_SOLID_BREP('wedge',#{shell})"))
    } else {
        let shell = w.add(format!("OPEN_SHELL('',(#{lens_face}))"));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('lens',(#{shell}))"))
    };
    (w.file(&[item]), lens, area, volume)
}

/// The pin's #22812 (#22669): a sphere face whose sphere's frame holds its pole inside the
/// face reads as the same face as with the pole outside: the issue's lens with the pole at
/// (100, 0, 0), outside it, then with the pole inside, on the lens up to x = 62 and on the
/// thinner one up to x = 61 (whose arcs pass 0.6 mm from the pole), each as a sheet and
/// closed. The pin refused the sheet ("a loop round a pole that misses its seam's angle") and
/// read the closed wedge open before the fix.
#[test]
fn a_sphere_face_that_holds_its_frames_pole_reads_as_with_the_pole_outside() {
    let mut failed = Vec::new();
    for (x1, pole) in [
        (62.0, [1.0, 0.0, 0.0]),
        (62.0, [61.0, 79.6806, 0.0]),
        (61.0, [60.5, 79.6225, 0.0]),
    ] {
        for closed in [false, true] {
            let case = format!("x1 {x1}, pole {pole:?}, closed {closed}");
            let (ex, lens, area, volume) = sphere_lens(x1, pole, closed);
            let s = match try_built(&ex) {
                Ok(s) => s,
                Err(e) => {
                    failed.push(format!("{case}: {e} ({})", e.name()));
                    continue;
                }
            };
            let kind = if closed {
                SolidOrSheet::Solid
            } else {
                SolidOrSheet::Sheet
            };
            if s.kind != kind || !s.findings.list.is_empty() {
                failed.push(format!("{case}: {:?} {:?}", s.kind, s.findings.list));
                continue;
            }
            let rel = |got: f64, want: f64| (got - want).abs() / want.abs();
            if closed {
                let (a, v) = (sheet_area(&s), vol(&s));
                if rel(a, area) > 1e-6 || rel(v, volume) > 1e-6 {
                    failed.push(format!(
                        "{case}: area {a} vs {area}, volume {v} vs {volume}"
                    ));
                }
            } else {
                let a = sheet_area(&s);
                if rel(a, lens) > 1e-6 {
                    failed.push(format!("{case}: area {a} vs {lens}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A ball of radius 10 about the origin cut flat at x = 6 (the pin's #25090), the sphere face
/// bounded by the cut's circle alone, run clockwise about the sphere's outward normal, with no
/// seam edge, and the flat running it counter-clockwise about its own: its sphere's frame
/// `frame_z` along `z`, along `x` (where the circle is a latitude and winds) or oblique. With
/// `closed` the two make the ball less its cap past the cut; the sphere face alone is a sheet.
fn ball_cut_flat(frame_z: V, closed: bool) -> Exchange {
    let mut w = W::default();
    let x = [1.0, 0.0, 0.0];
    let rr = 8.0;
    let v = w.vertex([6.0, 0.0, rr]);
    let k = w.circle([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0], rr);
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
    let hint = if frame_z == x { [0.0, 0.0, 1.0] } else { x };
    let a = w.axis([0.0; 3], frame_z, hint);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},10.)"));
    let o = w.oe(rim, false);
    let bx = w.bound(&[o], true, true);
    let ball = w.face(&[bx], sphere, true);
    let item = if closed {
        let plane = w.plane([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0]);
        let o = w.oe(rim, true);
        let bx = w.bound(&[o], true, true);
        let flat = w.face(&[bx], plane, true);
        let shell = closed_shell(&mut w, &[ball, flat]);
        w.add(format!("MANIFOLD_SOLID_BREP('cut',#{shell})"))
    } else {
        let shell = w.add(format!("OPEN_SHELL('',(#{ball}))"));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('cut',(#{shell}))"))
    };
    w.file(&[item])
}

/// The pin's #25090 (`complete_sphere_outside`, `patch_beside`, `plane_settled`): the ball
/// cut flat is the ball less its cap, in every frame. The flat's loop is proved the right way
/// round, so the sphere face's clockwise loop bounds the rest of the sphere: its sphere is
/// seated with the axis into the cap and the face gets its seam to the lower pole. Before, a
/// frame whose axis the circle does not wind round read the face as the cap turned over, a
/// solid of the cap alone with no finding. Volume `4/3 pi 1000 - pi 16 (30 - 4) / 3`, area
/// `4 pi 100 - 2 pi 10 4 + pi 64`.
#[test]
fn a_ball_cut_flat_is_the_ball_less_its_cap() {
    let cap = PI * 16.0 * 26.0 / 3.0;
    let want_v = 4.0 / 3.0 * PI * 1000.0 - cap;
    let want_a = 400.0 * PI - 80.0 * PI + 64.0 * PI;
    for frame_z in [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [0.48, 0.6, 0.64],
        [0.0, -0.6, 0.8],
    ] {
        let s = built(&ball_cut_flat(frame_z, true));
        assert_eq!(s.kind, SolidOrSheet::Solid, "{frame_z:?}");
        assert!(
            s.findings.list.is_empty(),
            "{frame_z:?}: {:?}",
            s.findings.list
        );
        assert!(s.raised.is_empty(), "{frame_z:?}: {:?}", s.raised);
        assert!(
            (vol(&s) - want_v).abs() < 1e-6 * want_v,
            "{frame_z:?}: {}",
            vol(&s)
        );
        assert!(
            (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
            "{frame_z:?}: {}",
            sheet_area(&s)
        );
    }
}

/// The pin's `patch_beside` with `sides`: a face beside the sphere face that takes its other
/// side in its shell (an `ORIENTED_FACE` .F. of the face written inside out, its surface
/// sense and bounds turned) settles the loop's way round as the face itself would. The ball
/// cut flat and the ball as a cap and the rest round it, in a frame whose axis the circle does
/// not wind round, with the neighbour, the sphere face, or both so wrapped: the same solids as
/// unwrapped (the ball less its cap, the whole ball). scx reads the wrapper into the face's
/// side and its loops' senses at the read, so the neighbour test needs no shell-sides map.
#[test]
fn a_neighbour_taking_its_other_side_through_an_oriented_face_settles_the_sphere_face() {
    let cap = PI * 16.0 * 26.0 / 3.0;
    let cut = 4.0 / 3.0 * PI * 1000.0 - cap;
    let whole = 4.0 / 3.0 * PI * 1000.0;
    let x = [1.0, 0.0, 0.0];
    for (flat, want) in [(true, cut), (false, whole)] {
        for wrap in [[false, true], [true, false], [true, true]] {
            let mut w = W::default();
            let v = w.vertex([6.0, 0.0, 8.0]);
            let k = w.circle([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0], 8.0);
            let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
            let a = w.axis([0.0; 3], [0.48, 0.6, 0.64], x);
            let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},10.)"));
            let o = w.oe(rim, false);
            let bx = w.bound(&[o], true, true);
            let ball = w.face(&[bx], sphere, true);
            let o = w.oe(rim, true);
            let bx = w.bound(&[o], true, true);
            let other = if flat {
                let plane = w.plane([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0]);
                w.face(&[bx], plane, true)
            } else {
                w.face(&[bx], sphere, true)
            };
            let listed: Vec<u64> = [ball, other]
                .into_iter()
                .zip(wrap)
                .map(|(f, turned)| {
                    if turned {
                        let inner = inside_out(&mut w, f);
                        w.add(format!("ORIENTED_FACE('',*,#{inner},.F.)"))
                    } else {
                        f
                    }
                })
                .collect();
            let shell = closed_shell(&mut w, &listed);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
            let s = built(&w.file(&[solid]));
            let at = format!("flat {flat} wrap {wrap:?}");
            assert_eq!(s.kind, SolidOrSheet::Solid, "{at}");
            assert!(s.findings.list.is_empty(), "{at}: {:?}", s.findings.list);
            assert!(
                !s.notes
                    .iter()
                    .any(|n| matches!(n, Note::TurnedFace { .. } | Note::TurnedShell { .. })),
                "{at}: {:?}",
                s.notes
            );
            let v = vol(&s);
            assert!((v - want).abs() < 1e-6 * want, "{at}: {v} vs {want}");
        }
    }
}

/// An answer does not depend on the order of the faces: a ball of radius 5 cut flat at y = 4,
/// its sphere in two faces that meet the flat in half its circle each, a patch beside the cut
/// (between the half with z > 0 and the arc through (0, 2.5, 4.33)) and all the rest. The patch's
/// loop is written the wrong way round. The flat, which is right, says so and it is turned; the
/// rest, which has both beside it, is then settled by them, before the patch in the list or
/// after it. Volume `4/3 pi 125 - pi 1 (15 - 1) / 3`.
#[test]
fn a_ball_cut_flat_in_two_faces_reads_the_same_in_every_order_of_its_faces() {
    let want = 4.0 / 3.0 * PI * 125.0 - 14.0 * PI / 3.0;
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        for wrong in [false, true] {
            let mut w = W::default();
            let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            let (a, b) = (w.vertex([3.0, 4.0, 0.0]), w.vertex([-3.0, 4.0, 0.0]));
            // About +y: from (3, 4, 0) through z < 0, and back through z > 0.
            let cut = w.circle([0.0, 4.0, 0.0], y, x, 3.0);
            let low = w.add(format!("EDGE_CURVE('',#{a},#{b},#{cut},.T.)"));
            let high = w.add(format!("EDGE_CURVE('',#{b},#{a},#{cut},.T.)"));
            // The arc's plane through both vertices and (0, 2.5, 4.33): its distance from the
            // centre squared is 100 / 7.
            let n = [0.0, (18.75 / 21.0_f64).sqrt(), 1.5 / 21.0_f64.sqrt()];
            let far = (100.0 / 7.0_f64).sqrt();
            let arc = w.circle(n.map(|c| c * far), n, x, (75.0 / 7.0_f64).sqrt());
            let arc = w.add(format!("EDGE_CURVE('',#{b},#{a},#{arc},.T.)"));
            let mut face = |i: usize| {
                let uses = match (i, wrong) {
                    (0, _) => [(high, true), (low, true)],
                    (1, false) => [(high, false), (arc, true)],
                    (1, true) => [(arc, false), (high, true)],
                    _ => [(low, false), (arc, false)],
                }
                .map(|(e, way)| w.oe(e, way));
                let bound = w.bound(&uses, true, true);
                let surface = if i == 0 {
                    w.plane([0.0, 4.0, 0.0], y, x)
                } else {
                    let f = w.axis([0.0; 3], x, y);
                    w.add(format!("SPHERICAL_SURFACE('',#{f},5.)"))
                };
                w.face(&[bound], surface, true)
            };
            let faces = order.map(&mut face);
            let shell = closed_shell(&mut w, &faces);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
            let s = built(&w.file(&[solid]));
            let case = format!("{order:?}, patch wrong {wrong}");
            assert_eq!(s.kind, SolidOrSheet::Solid, "{case}");
            assert!(s.findings.list.is_empty(), "{case}: {:?}", s.findings.list);
            let turned = |n: &&Note| matches!(n, Note::TurnedFace { .. });
            assert_eq!(
                s.notes.iter().filter(turned).count(),
                usize::from(wrong),
                "{case}: {:?}",
                s.notes
            );
            let v = vol(&s);
            assert!((v - want).abs() < 1e-6 * want, "{case}: {v} vs {want}");
        }
    }
}

/// A ball of radius 5 in its eight octants, on a sphere whose axis is `z`. Octant `n` lies towards
/// +x, +y and +z where bits 0, 1 and 2 of `n` are set. Those in `wrong` have their loops the wrong
/// way round, those in `turned` their `same_sense` alone.
fn ball_in_octants(z: V, outer: bool, wrong: u32, turned: u32) -> Exchange {
    let mut w = W::default();
    let f = w.axis([0.0; 3], z, [1.0, 0.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{f},5.)"));
    // The ends of the axes, by axis and side.
    let unit = |k: usize, up: bool| {
        let mut p = [0.0; 3];
        p[k] = if up { 1.0 } else { -1.0 };
        p
    };
    let ends = [0, 1, 2].map(|k| [false, true].map(|up| w.vertex(unit(k, up).map(|c| 5.0 * c))));
    // The quarter circle from each end of one axis to each of the next axis.
    let mut arcs = [[[0; 2]; 2]; 3];
    for (k, arcs) in arcs.iter_mut().enumerate() {
        for (i, arcs) in arcs.iter_mut().enumerate() {
            for (j, arc) in arcs.iter_mut().enumerate() {
                let (a, b) = (unit(k, i == 1), unit((k + 1) % 3, j == 1));
                let c = w.circle([0.0; 3], cross3(a, b), a, 5.0);
                let (a, b) = (ends[k][i], ends[(k + 1) % 3][j]);
                *arc = w.add(format!("EDGE_CURVE('',#{a},#{b},#{c},.T.)"));
            }
        }
    }
    let faces: Vec<u64> = (0..8_usize)
        .map(|n| {
            let side = [n & 1, n >> 1 & 1, n >> 2];
            // From +x to +y to +z is anticlockwise; each axis turned over changes it.
            let along = side.iter().sum::<usize>() % 2 == 1;
            let along = along != (wrong >> n & 1 == 1);
            let mut uses = [0, 1, 2].map(|k| w.oe(arcs[k][side[k]][side[(k + 1) % 3]], along));
            if !along {
                uses.reverse();
            }
            let bound = w.bound(&uses, outer, true);
            w.face(&[bound], sphere, turned >> n & 1 == 0)
        })
        .collect();
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

/// A ball of radius 5 in its eight octants is the ball whichever of them have their loops the
/// wrong way round, all eight included: two faces that meet on one sphere are not both the rest
/// of it, though each would confirm the other. Volume `4/3 pi 125`, area `100 pi`.
///
/// So it is wherever the sphere's poles are: at two of the vertices, each inside an octant, or
/// each on an arc (row PF8246).
#[test]
fn a_ball_in_eight_patches_is_the_ball_whichever_loops_disagree() {
    let mut failed = Vec::new();
    // None, one that holds no pole on the leaning frames, the two that do on the first, all but
    // one and all.
    let reversed = [
        0_u32,
        0b1000,
        1,
        0b1000_0000,
        0b1000_0001,
        0b0111_1110,
        0b0111_1111,
        0b1111_0111,
        0b1111_1111,
    ];
    for z in [
        [0.0, 0.0, 1.0],
        [0.48, 0.6, 0.64],
        [-0.48, 0.64, 0.6],
        [0.6, 0.8, 0.0],
    ] {
        for outer in [true, false] {
            for wrong in reversed {
                let case = format!("axis {z:?}, outer {outer}, wrong {wrong:b}");
                match try_built(&ball_in_octants(z, outer, wrong, 0)) {
                    Err(e) => failed.push(format!("{case}: {e}")),
                    Ok(s) => {
                        let (v, a) = (vol(&s), sheet_area(&s));
                        let (want_v, want_a) = (4.0 / 3.0 * PI * 125.0, 100.0 * PI);
                        if s.kind != SolidOrSheet::Solid
                            || !s.findings.list.is_empty()
                            || (v - want_v).abs() > 1e-6 * want_v
                            || (a - want_a).abs() > 1e-6 * want_a
                        {
                            failed.push(format!("{case}: {v}, {a}, {:?}", s.findings.list));
                        }
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A face on a sphere whose `same_sense` alone is wrong, round a pole of its sphere: its loop
/// about the normal it names is the rest of the ball, looking inwards, on the same side of its
/// edges as the faces beside it. Folded so no shell bounds a solid: it is refused by name (row
/// PF8246), and never a body with the faces laid over each other.
#[test]
fn a_ball_with_one_face_laid_over_the_others_is_refused() {
    for octant in [0_u32, 7] {
        let e = try_built(&ball_in_octants([0.48, 0.6, 0.64], true, 0, 1 << octant));
        assert!(
            matches!(e, Err(BuildError::Folded { .. })),
            "octant {octant}: {:?}",
            e.map(|b| (vol(&b), sheet_area(&b)))
        );
    }
}

/// A ball of radius 5 cut flat, what lies below the cut, its sphere in two halves that meet the
/// flat in half its circle each and each other along a great circle through the far point. The
/// flat is right. Whichever halves have their loops the wrong way round it is the ball less its
/// cap, wherever the cut is and the sphere's poles are (row PF8246): with both reversed it came in
/// as the ball and the cap together. Cut at height `h` along `c`: volume `pi (h + 5)^2 (10 - h) / 3`,
/// area `10 pi (h + 5) + pi (25 - h^2)`.
#[test]
fn a_ball_cut_flat_in_halves_is_the_ball_less_its_cap_whichever_disagree() {
    let mut failed = Vec::new();
    let c = [0.0, 0.0, 1.0];
    for z in [c, [0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [0.48, 0.6, 0.64]] {
        for h in [-1.0_f64, 2.0] {
            let r = (25.0 - h * h).sqrt();
            for wrong in 0..4_u32 {
                let mut w = W::default();
                let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
                let ends = [w.vertex([r, 0.0, h]), w.vertex([-r, 0.0, h])];
                let far = w.vertex([0.0, 0.0, -5.0]);
                let cut = w.circle([0.0, 0.0, h], c, x, r);
                let rim = [[0, 1], [1, 0]].map(|[a, b]| {
                    w.add(format!(
                        "EDGE_CURVE('',#{},#{},#{cut},.T.)",
                        ends[a], ends[b]
                    ))
                });
                // Down to the far point from +x and from -x.
                let down = [(ends[0], y), (ends[1], [0.0, -1.0, 0.0])].map(|(v, n)| {
                    let k = w.circle([0.0; 3], n, [0.0, 0.0, 1.0], 5.0);
                    w.add(format!("EDGE_CURVE('',#{v},#{far},#{k},.T.)"))
                });
                let f = w.axis([0.0; 3], z, x);
                let sphere = w.add(format!("SPHERICAL_SURFACE('',#{f},5.)"));
                let mut faces: Vec<u64> = (0..2)
                    .map(|i| {
                        let mut uses = [(rim[i], false), (down[i], true), (down[1 - i], false)];
                        if wrong >> i & 1 == 1 {
                            uses.reverse();
                            uses = uses.map(|(e, way)| (e, !way));
                        }
                        let uses = uses.map(|(e, way)| w.oe(e, way));
                        let bound = w.bound(&uses, true, true);
                        w.face(&[bound], sphere, true)
                    })
                    .collect();
                let uses = rim.map(|e| w.oe(e, true));
                let bound = w.bound(&uses, true, true);
                let plane = w.plane([0.0, 0.0, h], c, x);
                faces.push(w.face(&[bound], plane, true));
                let shell = closed_shell(&mut w, &faces);
                let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
                let case = format!("axis {z:?}, h {h}, wrong {wrong:b}");
                let want_v = PI * (h + 5.0) * (h + 5.0) * (10.0 - h) / 3.0;
                let want_a = 10.0 * PI * (h + 5.0) + PI * (25.0 - h * h);
                match try_built(&w.file(&[solid])) {
                    Err(e) => failed.push(format!("{case}: {e}")),
                    Ok(s) => {
                        let (v, a) = (vol(&s), sheet_area(&s));
                        let turned = |n: &&Note| matches!(n, Note::TurnedFace { .. });
                        let turned = s.notes.iter().filter(turned).count();
                        if !s.findings.list.is_empty()
                            || (v - want_v).abs() > 1e-6 * want_v
                            || (a - want_a).abs() > 1e-6 * want_a
                            || turned != wrong.count_ones() as usize
                        {
                            failed.push(format!(
                                "{case}: {v} for {want_v}, {a} for {want_a}, {turned} turned"
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A ball of radius 5 in a rectangle of its longitudes, 60 to 300 degrees, and latitudes, 30
/// either side of the equator, and all the rest, its sides in arcs that end at the longitudes
/// `cuts`. With `halves` the rectangle is two faces, that meet at 180 degrees. The faces are
/// listed in `order` (0 the rest, 1 the rectangle or its first half, 2 the second); those in
/// `wrong` have their loops the wrong way round.
fn ball_less_a_rectangle(cuts: &[i32], halves: bool, order: &[usize], wrong: &[usize]) -> Exchange {
    let mut w = W::default();
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let at = |u: i32, v: f64| {
        let (s, c) = fmath::sin_cos(f64::from(u).to_radians());
        let (h, r) = fmath::sin_cos(v.to_radians());
        [5.0 * r * c, 5.0 * r * s, 5.0 * h]
    };
    let f = w.axis([0.0; 3], z, x);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{f},5.)"));
    let ends: Vec<[u64; 2]> = cuts
        .iter()
        .map(|&u| [-30.0, 30.0].map(|v| w.vertex(at(u, v))))
        .collect();
    // Each parallel's arcs, the way the longitude grows, and the meridians across, upwards.
    let arcs = [0, 1].map(|k| {
        let h = [-2.5, 2.5][k];
        let c = w.circle([0.0, 0.0, h], z, x, 5.0 * fmath::cos(PI / 6.0));
        ends.windows(2)
            .map(|e| w.add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", e[0][k], e[1][k])))
            .collect::<Vec<u64>>()
    });
    let mut across = |u: i32| {
        let (s, c) = fmath::sin_cos(f64::from(u).to_radians());
        let c = w.circle([0.0; 3], [s, -c, 0.0], [c, s, 0.0], 5.0);
        let i = cuts.iter().position(|&c| c == u).unwrap();
        w.add(format!(
            "EDGE_CURVE('',#{},#{},#{c},.T.)",
            ends[i][0], ends[i][1]
        ))
    };
    let (first, last) = (across(60), across(300));
    let middle = halves.then(|| across(180));
    let n = cuts.len() - 1;
    let half = cuts.iter().position(|&c| c == 180).unwrap();
    // Anticlockwise from outside: along the lower side, up, back along the upper one, down.
    let round = |from: usize, to: usize, up: u64, down: u64| -> Vec<(u64, bool)> {
        let low = arcs[0][from..to].iter().map(|&e| (e, true));
        let high = arcs[1][from..to].iter().rev().map(|&e| (e, false));
        low.chain([(up, true)])
            .chain(high)
            .chain([(down, false)])
            .collect()
    };
    let back = |l: Vec<(u64, bool)>| l.into_iter().rev().map(|(e, a)| (e, !a)).collect();
    let loops: Vec<Vec<(u64, bool)>> = match middle {
        None => vec![back(round(0, n, last, first)), round(0, n, last, first)],
        Some(m) => vec![
            back(round(0, n, last, first)),
            round(0, half, m, first),
            round(half, n, last, m),
        ],
    };
    let faces: Vec<u64> = order
        .iter()
        .map(|&i| {
            let l = loops[i].clone();
            let l = if wrong.contains(&i) { back(l) } else { l };
            let uses: Vec<u64> = l.into_iter().map(|(e, a)| w.oe(e, a)).collect();
            let bound = w.bound(&uses, false, true);
            w.face(&[bound], sphere, true)
        })
        .collect();
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

/// How the sides of the rectangle of [`ball_less_a_rectangle`] are cut: evenly, and with nearly
/// all the cuts about +y, so that the mean of the arcs' own means points there.
fn rectangle_cuts() -> [(&'static str, Vec<i32>); 2] {
    let even = (60..=300).step_by(30).collect();
    let about_y = [60]
        .into_iter()
        .chain(85..=95)
        .chain([180, 240, 300])
        .collect();
    [("even", even), ("about +y", about_y)]
}

/// A face of a ball and all the rest of it are the ball however their sides are cut into arcs, in
/// both orders. The rest holds both the sphere's poles and none of the y axis, the rectangle both
/// ends of the y axis: no way of cutting may take them to overlap. Volume `4/3 pi 125`, area
/// `100 pi`.
#[test]
fn a_ball_less_a_rectangle_is_all_the_rest_however_its_sides_are_cut() {
    let (volume, area) = (4.0 / 3.0 * PI * 125.0, 100.0 * PI);
    let mut failed = Vec::new();
    for (how, cuts) in rectangle_cuts() {
        for order in [[0, 1], [1, 0]] {
            let case = format!("cut {how}, order {order:?}");
            match try_built(&ball_less_a_rectangle(&cuts, false, &order, &[])) {
                Err(e) => failed.push(format!("{case}: {e}")),
                Ok(s) => {
                    let (v, a) = (vol(&s), sheet_area(&s));
                    if s.kind != SolidOrSheet::Solid
                        || !s.findings.list.is_empty()
                        || !s.notes.is_empty()
                        || (v - volume).abs() > 1e-6 * volume
                        || (a - area).abs() > 1e-6 * area
                    {
                        let (l, n) = (&s.findings.list, &s.notes);
                        failed.push(format!("{case}: {v}, {a}, {l:?}, {n:?}"));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The rest of a ball beside the two halves of a rectangle is the ball. With one of the three
/// faces written the wrong way round nothing says which it is, though the rest may well be right:
/// it is the ball or it is refused, as in the pin, and never another body.
#[test]
fn the_rest_of_a_ball_beside_a_reversed_patch_is_never_another_body() {
    let volume = 4.0 / 3.0 * PI * 125.0;
    let [_, (_, cuts)] = rectangle_cuts();
    let mut failed = Vec::new();
    for order in [[0, 1, 2], [2, 1, 0]] {
        for wrong in [&[][..], &[1], &[2], &[0]] {
            let case = format!("order {order:?}, wrong {wrong:?}");
            match try_built(&ball_less_a_rectangle(&cuts, true, &order, wrong)) {
                Err(e) if wrong.is_empty() => failed.push(format!("{case}: {e}")),
                Err(_) => {}
                Ok(s) => {
                    let (v, a) = (vol(&s), sheet_area(&s));
                    if s.kind != SolidOrSheet::Solid
                        || (v - volume).abs() > 1e-6 * volume
                        || (a - 100.0 * PI).abs() > 1e-6 * 100.0 * PI
                    {
                        failed.push(format!("{case}: {v}, {a}"));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// With no face beside it to settle the loop's way round, the sphere face is left as read,
/// as the pin leaves it: alone as a sheet, its loop not winding round its sphere's axis, it is
/// the cap (`2 pi 10 4`).
#[test]
fn a_ball_cut_flat_with_no_flat_is_left_as_read() {
    let s = built(&ball_cut_flat([0.0, 0.0, 1.0], false));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    near(sheet_area(&s), 80.0 * PI);
}

/// The pin's #25090 with the ball's frame put so a pole of the sphere is the cut's vertex: the
/// ball of radius 10 cut flat at x = 6, its sphere's axis (0.6, 0, 0.8) through the vertex
/// (6, 0, 8) of the one-edge circle of radius 8. The flat's loop is proved the right way round
/// as in every other frame, so the sphere face is the ball less its cap, whichever frame the
/// file gives the sphere: volume `4/3 pi 1000 - pi 16 (30 - 4) / 3`.
#[test]
fn a_ball_cut_flat_with_a_pole_of_its_frame_on_the_cut_s_vertex_is_the_ball_less_its_cap() {
    let ex = ball_cut_flat([0.6, 0.0, 0.8], true);
    let cap = PI * 16.0 * 26.0 / 3.0;
    let want_v = 4.0 / 3.0 * PI * 1000.0 - cap;
    let s = try_built(&ex).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert!((vol(&s) - want_v).abs() < 1e-6 * want_v, "{}", vol(&s));
}

/// The pin's `a_ring_cut_flat_imports_as_the_torus_less_the_cap_its_one_loop_bounds` (#25133,
/// its `torus_ring_flat_one_loop.step`, tests/data, MIT OR Apache-2.0, a synthetic ring by the
/// SolidCraft contributors): a torus of radii 20 and 5 about z cut flat by the plane x = 23, two
/// faces sharing one closed spline edge, the flat inside it and the rest of the torus outside
/// it, the torus face's one loop clockwise about it. It reads as the torus less the cap, one
/// closed body of two faces; the spline edge and the torus's two seams through one new vertex
/// as its edges. The spline lies 1.26e-4 mm off the torus, past the file's 1e-5 mm, so the
/// loop's way round is read with the edge's proved gap (`near_proofs`); before, the loop could
/// not be placed, the face was left as the cap turned over, and the body was refused. Volume
/// `2 pi^2 20 25` less the cap's 131.0363616589 (the pin's Gauss-Legendre figure, steady from
/// 50 to 400 points); the strip the spline leaves is under 0.06 mm^3.
#[test]
fn a_ring_cut_flat_is_the_torus_less_the_cap_its_one_loop_bounds() {
    let t = include_str!("data/torus_ring_flat_one_loop.step");
    let s = built(&parse(t).unwrap().exchange);
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert_eq!(counts(&s), [2, 2, 2, 3, 2]);
    let want = 2.0 * PI * PI * 20.0 * 25.0 - 131.036_361_658_9;
    assert!((vol(&s) - want).abs() < 0.06, "{} against {want}", vol(&s));
}

/// The pin's #15046: a ball written as two faces on one sphere sharing one loop, the cap past
/// x = 6 and the rest round it, each loop as it bounds its own face (the rest's clockwise about
/// the outward normal). The rest faces the same way on the same sphere, so it is completed
/// into the sphere less the cap: the whole ball, `4/3 pi 1000` and `4 pi 100`. Before, it read
/// as the cap turned over.
#[test]
fn a_ball_as_a_cap_and_the_rest_round_it_is_the_whole_ball() {
    for frame_z in [[0.0, 0.0, 1.0], [0.48, 0.6, 0.64]] {
        let mut w = W::default();
        let x = [1.0, 0.0, 0.0];
        let v = w.vertex([6.0, 0.0, 8.0]);
        let k = w.circle([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0], 8.0);
        let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
        let a = w.axis([0.0; 3], frame_z, x);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},10.)"));
        let o = w.oe(rim, false);
        let bx = w.bound(&[o], true, true);
        let rest = w.face(&[bx], sphere, true);
        let o = w.oe(rim, true);
        let bx = w.bound(&[o], true, true);
        let cap = w.face(&[bx], sphere, true);
        let shell = closed_shell(&mut w, &[rest, cap]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert_eq!(s.kind, SolidOrSheet::Solid, "{frame_z:?}");
        assert!(
            s.findings.list.is_empty(),
            "{frame_z:?}: {:?}",
            s.findings.list
        );
        let (want_v, want_a) = (4.0 / 3.0 * PI * 1000.0, 400.0 * PI);
        assert!(
            (vol(&s) - want_v).abs() < 1e-6 * want_v,
            "{frame_z:?}: {}",
            vol(&s)
        );
        assert!(
            (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
            "{frame_z:?}: {}",
            sheet_area(&s)
        );
    }
}

/// A ring (major radius 10, tube 2, about `z`) written as two faces on its torus sharing one
/// loop: the patch `u0 <= u <= u0 + pi/2`, `v0 <= v <= v0 + pi/2` (angles), bounded by two
/// arcs round the axis and two round the tube, its loop counter-clockwise about the outward
/// normal, and the rest round it, the same loop run back. With `closed` the two make a solid;
/// else the rest alone is a sheet.
fn ring_patch(u0: f64, v0: f64, closed: bool) -> Exchange {
    use core::f64::consts::FRAC_PI_2;
    let (big, r) = (10.0, 2.0);
    let at = |a: f64, b: f64| -> V {
        let rho = big + r * fmath::cos(b);
        [rho * fmath::cos(a), rho * fmath::sin(a), r * fmath::sin(b)]
    };
    let (u1, v1) = (u0 + FRAC_PI_2, v0 + FRAC_PI_2);
    let mut w = W::default();
    let [a, b, c, d] = [at(u0, v0), at(u1, v0), at(u1, v1), at(u0, v1)].map(|p| w.vertex(p));
    let ring = |w: &mut W, v: f64| {
        w.circle(
            [0.0, 0.0, r * fmath::sin(v)],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            big + r * fmath::cos(v),
        )
    };
    let tube = |w: &mut W, u: f64| {
        let radial = [fmath::cos(u), fmath::sin(u), 0.0];
        w.circle(
            [big * fmath::cos(u), big * fmath::sin(u), 0.0],
            [fmath::sin(u), -fmath::cos(u), 0.0],
            radial,
            r,
        )
    };
    let k = ring(&mut w, v0);
    let e1 = w.add(format!("EDGE_CURVE('',#{a},#{b},#{k},.T.)"));
    let k = tube(&mut w, u1);
    let e2 = w.add(format!("EDGE_CURVE('',#{b},#{c},#{k},.T.)"));
    let k = ring(&mut w, v1);
    let e3 = w.add(format!("EDGE_CURVE('',#{d},#{c},#{k},.T.)"));
    let k = tube(&mut w, u0);
    let e4 = w.add(format!("EDGE_CURVE('',#{a},#{d},#{k},.T.)"));
    let ax = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{ax},10.,2.)"));
    let oes = [
        w.oe(e4, true),
        w.oe(e3, true),
        w.oe(e2, false),
        w.oe(e1, false),
    ];
    let bx = w.bound(&oes, true, true);
    let rest = w.face(&[bx], torus, true);
    let item = if closed {
        let oes = [
            w.oe(e1, true),
            w.oe(e2, true),
            w.oe(e3, false),
            w.oe(e4, false),
        ];
        let bx = w.bound(&oes, true, true);
        let patch = w.face(&[bx], torus, true);
        let shell = closed_shell(&mut w, &[patch, rest]);
        w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"))
    } else {
        let shell = w.add(format!("OPEN_SHELL('',(#{rest}))"));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('ring',(#{shell}))"))
    };
    w.file(&[item])
}

/// The pin's #17930 (`complete_outsides`, `widest_free`, `torus_seams`): a ring written as a
/// patch and the rest round it is the whole ring, wherever the patch lies. The rest's loop
/// runs clockwise and the patch beside it, on the same torus facing the same way, settles
/// that: it gets the torus's two seams through the middle of the widest stretches of `u` and
/// `v` its loop leaves free, and its loop becomes a hole. Before, the rest read as the patch
/// turned over and the solid was refused, its volume enclosure holding zero. Volume and area
/// `2 pi^2 10 4` and `4 pi^2 20`.
#[test]
fn a_ring_as_a_patch_and_the_rest_round_it_is_the_whole_ring() {
    let want_v = 2.0 * PI * PI * 10.0 * 4.0;
    let want_a = 4.0 * PI * PI * 20.0;
    for (u0, v0) in [(0.0, 0.0), (3.0, 1.5), (5.5, 4.0)] {
        let s = built(&ring_patch(u0, v0, true));
        assert_eq!(s.kind, SolidOrSheet::Solid, "{u0} {v0}");
        assert!(
            (vol(&s) - want_v).abs() < 1e-6 * want_v,
            "{u0} {v0}: {}",
            vol(&s)
        );
        assert!(
            (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
            "{u0} {v0}: {}",
            sheet_area(&s)
        );
    }
}

/// With no face beside it to settle the loop's way round, the rest is left as read, as the
/// pin leaves it: alone as a sheet it is the patch, `2 (pi/2) (10 pi/2 + 2)`.
#[test]
fn a_ring_rest_with_no_patch_is_left_as_read() {
    let s = built(&ring_patch(0.0, 0.0, false));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    near(sheet_area(&s), PI * (5.0 * PI + 2.0));
}

/// A corner of the square sheet [`touching_holes`] writes, or a point of its own.
#[derive(Clone, Copy)]
enum Pt {
    Corner(usize),
    At(V),
}

/// A square sheet, 10 on a side in z = 0, with triangular holes, each written as a bound of
/// its own, clockwise about +z, through the corners it names: such a hole touches the outer
/// loop there.
fn touching_holes(holes: &[[Pt; 3]]) -> Exchange {
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ];
    let v: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let outer: Vec<u64> = (0..4)
        .map(|k| {
            let e = w.line_edge(v[k], v[(k + 1) % 4], true);
            w.oe(e, true)
        })
        .collect();
    let mut bounds = vec![w.bound(&outer, true, true)];
    for hole in holes {
        let at: Vec<(u64, V)> = hole
            .iter()
            .map(|pt| match *pt {
                Pt::Corner(k) => v[k],
                Pt::At(q) => (w.vertex(q), q),
            })
            .collect();
        let oes: Vec<u64> = (0..3)
            .map(|k| {
                let e = w.line_edge(at[k], at[(k + 1) % 3], true);
                w.oe(e, true)
            })
            .collect();
        bounds.push(w.bound(&oes, false, true));
    }
    let plane = w.plane([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&bounds, plane, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    w.file(&[model])
}

/// Holes written as bounds of their own that touch the outer loop at one corner each (one,
/// then two at two corners) are one loop through each corner twice, as ISO 10303-42 and the
/// kernel have such a face: the sheet is the square less the holes (21/2 and 9), and says so.
#[test]
fn holes_that_touch_the_outer_loop_at_a_vertex_are_one_loop_with_it() {
    let first = [
        Pt::Corner(0),
        Pt::At([2.0, 5.0, 0.0]),
        Pt::At([5.0, 2.0, 0.0]),
    ];
    let second = [
        Pt::Corner(1),
        Pt::At([6.0, 2.0, 0.0]),
        Pt::At([9.0, 5.0, 0.0]),
    ];
    for holes in [vec![first], vec![first, second]] {
        let s = try_built(&touching_holes(&holes)).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
        assert_eq!(s.kind, SolidOrSheet::Sheet);
        let n = holes.len();
        assert_eq!(counts(&s), [1, 1, 1, 4 + 3 * n, 4 + 2 * n]);
        let face = s.body.faces().next().unwrap();
        assert_eq!(face.loops().count(), 1);
        let want = 100.0 - [10.5, 9.0].iter().take(n).sum::<f64>();
        let got = sheet_area(&s);
        assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::LoopsJoined { .. }))
        );
    }
}

/// A hole that touches the outer loop at two corners cuts the face in two, which is two faces
/// and not one loop: it is left as written, and the face is refused as before.
#[test]
fn a_hole_touching_the_outer_loop_twice_is_left_as_written() {
    let hole = [Pt::Corner(0), Pt::At([5.0, 3.0, 0.0]), Pt::Corner(1)];
    let got = try_built(&touching_holes(&[hole])).map(|b| b.notes);
    assert!(
        matches!(&got, Err(e) if e.name() == "vertex_on_two_loops"),
        "{got:?}"
    );
}

/// One face of `surface` bounded by a slit alone: an arc of the circle about `c` (normal `z`,
/// `x` its start direction, radius `r`) from angle `t0` to `t1` (one vertex when they are a
/// turn apart), out and back, closed as a solid with `same_sense`.
#[allow(clippy::too_many_arguments)]
fn slit_face(
    c: V,
    z: V,
    x: V,
    r: f64,
    ts: [f64; 2],
    surface: &dyn Fn(&mut W) -> u64,
    same_sense: bool,
) -> Result<Built, BuildError> {
    slit_face_as(c, z, x, r, ts, surface, same_sense, Arc::Circle)
}

/// How [`slit_face_as`] writes its arc.
#[derive(Clone, Copy)]
enum Arc {
    /// A CIRCLE.
    Circle,
    /// A rational quadratic B-spline of one span (an arc of less than a half turn), which
    /// the reader takes as its circle.
    Rational,
    /// A plain cubic B-spline: a cubic Bezier for each of 16 equal steps of the arc, its
    /// handles `4/3 tan(step / 4)` of the radius along the tangents, within `1e-10` of the
    /// circle for steps under 0.1 rad. The reader keeps it a spline.
    Cubic,
}

/// [`slit_face`], the arc written as `arc` says.
#[allow(clippy::too_many_arguments)]
fn slit_face_as(
    c: V,
    z: V,
    x: V,
    r: f64,
    [t0, t1]: [f64; 2],
    surface: &dyn Fn(&mut W) -> u64,
    same_sense: bool,
    arc: Arc,
) -> Result<Built, BuildError> {
    let mut w = W::default();
    let y = [
        z[1] * x[2] - z[2] * x[1],
        z[2] * x[0] - z[0] * x[2],
        z[0] * x[1] - z[1] * x[0],
    ];
    let p = |t: f64| {
        let (ct, st) = (fmath::cos(t), fmath::sin(t));
        [
            c[0] + r * (ct * x[0] + st * y[0]),
            c[1] + r * (ct * x[1] + st * y[1]),
            c[2] + r * (ct * x[2] + st * y[2]),
        ]
    };
    let va = w.vertex(p(t0));
    let vb = if (t1 - t0 - 2.0 * PI).abs() < 1e-12 {
        va
    } else {
        w.vertex(p(t1))
    };
    let k = if let Arc::Cubic = arc {
        let n = 16;
        let step = (t1 - t0) / f64::from(n);
        let handle = 4.0 / 3.0 * fmath::tan(0.25 * step) * r;
        let tangent = |t: f64| {
            let (ct, st) = (fmath::cos(t), fmath::sin(t));
            [
                -st * x[0] + ct * y[0],
                -st * x[1] + ct * y[1],
                -st * x[2] + ct * y[2],
            ]
        };
        let off = |q: V, d: V, k: f64| [q[0] + k * d[0], q[1] + k * d[1], q[2] + k * d[2]];
        let mut pts = vec![p(t0)];
        for i in 0..n {
            let (a, b) = (t0 + step * f64::from(i), t0 + step * f64::from(i + 1));
            pts.push(off(p(a), tangent(a), handle));
            pts.push(off(p(b), tangent(b), -handle));
            pts.push(p(b));
        }
        let ids: Vec<String> = pts.iter().map(|q| format!("#{}", w.pt(*q))).collect();
        let mults: Vec<String> = (0..=n)
            .map(|i| if i == 0 || i == n { "4" } else { "3" }.to_string())
            .collect();
        let knots: Vec<String> = (0..=n).map(|i| real(f64::from(i))).collect();
        w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
            ids.join(","),
            mults.join(","),
            knots.join(",")
        ))
    } else if let Arc::Rational = arc {
        // The arc's control points: its ends and where their tangents meet, the middle
        // weighted by the cosine of half the arc.
        let h = 0.5 * (t1 - t0);
        let m = p(t0 + h);
        let apex = [
            c[0] + (m[0] - c[0]) / fmath::cos(h),
            c[1] + (m[1] - c[1]) / fmath::cos(h),
            c[2] + (m[2] - c[2]) / fmath::cos(h),
        ];
        let pts: Vec<String> = [p(t0), apex, p(t1)]
            .iter()
            .map(|q| format!("#{}", w.pt(*q)))
            .collect();
        w.add(format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.CIRCULAR_ARC.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,{},1.))\
             REPRESENTATION_ITEM(''))",
            pts.join(","),
            real(fmath::cos(h))
        ))
    } else {
        w.circle(c, z, x, r)
    };
    let e = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k},.T.)"));
    let (o1, o2) = (w.oe(e, true), w.oe(e, false));
    let bound = w.bound(&[o1, o2], true, true);
    let s = surface(&mut w);
    let face = w.face(&[bound], s, same_sense);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('slit',#{shell})"));
    try_built(&w.file(&[solid]))
}

fn torus_10_2(w: &mut W) -> u64 {
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    w.add(format!("TOROIDAL_SURFACE('',#{a},10.,2.)"))
}

fn sphere_5(w: &mut W) -> u64 {
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"))
}

/// The pin's `complete_slits` (#21218): a face bounded by a slit alone, out along an arc and
/// straight back, is the whole of its closed surface. On a ring torus (R 10, r 2) the slit
/// lies on a circle round the tube (part of it, or all of it on one vertex) or round the axis
/// (on the top, or the outer equator): the circle is closed and the other circle through the
/// slit's start is the second seam. On a sphere (r 5) the slit lies on part of a meridian, run
/// on to both poles, or on a great circle off every meridian, the sphere seated on it. Truth:
/// `2 pi^2 R r^2` and `4/3 pi r^3`, both face senses, no findings. Before, the sphere's built
/// with no volume and the torus's sign was undecided.
#[test]
fn a_face_bounded_by_a_slit_alone_is_its_whole_closed_surface() {
    let u: f64 = 0.3;
    let radial = [fmath::cos(u), fmath::sin(u), 0.0];
    let tangent = [-fmath::sin(u), fmath::cos(u), 0.0];
    let on_ring = [10.0 * radial[0], 10.0 * radial[1], 0.0];
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let half = 0.5f64.sqrt();
    let torus = 2.0 * PI * PI * 10.0 * 4.0;
    let ball = 4.0 / 3.0 * PI * 125.0;
    #[allow(clippy::type_complexity)]
    let cases: [(&str, V, V, V, f64, [f64; 2], &dyn Fn(&mut W) -> u64, f64); 7] = [
        (
            "tube arc",
            on_ring,
            tangent,
            radial,
            2.0,
            [0.2, 1.4],
            &torus_10_2,
            torus,
        ),
        (
            "whole tube circle",
            on_ring,
            tangent,
            radial,
            2.0,
            [0.2, 0.2 + 2.0 * PI],
            &torus_10_2,
            torus,
        ),
        (
            "arc round the top",
            [0.0, 0.0, 2.0],
            z,
            x,
            10.0,
            [0.4, 2.0],
            &torus_10_2,
            torus,
        ),
        (
            "arc round the outer equator",
            [0.0; 3],
            z,
            x,
            12.0,
            [0.4, 2.0],
            &torus_10_2,
            torus,
        ),
        (
            "part of a meridian",
            [0.0; 3],
            [0.0, -1.0, 0.0],
            x,
            5.0,
            [0.3, 1.0],
            &sphere_5,
            ball,
        ),
        (
            "a meridian to its pole",
            [0.0; 3],
            [0.0, -1.0, 0.0],
            x,
            5.0,
            [0.3, 0.5 * PI],
            &sphere_5,
            ball,
        ),
        (
            "a great circle off the meridians",
            [0.0; 3],
            [0.0, -half, half],
            x,
            5.0,
            [0.2, 1.1],
            &sphere_5,
            ball,
        ),
    ];
    for (label, c, n, x, r, ts, surface, want) in cases {
        for same_sense in [true, false] {
            let s = slit_face(c, n, x, r, ts, surface, same_sense)
                .unwrap_or_else(|e| panic!("{label} {same_sense}: {e} ({})", e.name()));
            assert!(
                s.findings.list.is_empty(),
                "{label} {same_sense}: {:?}",
                s.findings.list
            );
            assert!(
                (vol(&s) - want).abs() <= 1e-9 * want,
                "{label} {same_sense}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// The pin's `meridian_slit` and `torus_slit` read any curve kind (16 samples): a slit of
/// [`a_face_bounded_by_a_slit_alone_is_its_whole_closed_surface`] whose arc is written as a
/// rational quadratic B-spline (part of a sphere's meridian, an arc round a ring torus's
/// tube and round its top) is the whole surface too.
#[test]
fn a_slit_written_as_a_rational_spline_arc_bounds_its_whole_closed_surface() {
    let u: f64 = 0.3;
    let radial = [fmath::cos(u), fmath::sin(u), 0.0];
    let tangent = [-fmath::sin(u), fmath::cos(u), 0.0];
    let on_ring = [10.0 * radial[0], 10.0 * radial[1], 0.0];
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = 2.0 * PI * PI * 10.0 * 4.0;
    let ball = 4.0 / 3.0 * PI * 125.0;
    #[allow(clippy::type_complexity)]
    let cases: [(&str, V, V, V, f64, [f64; 2], &dyn Fn(&mut W) -> u64, f64); 3] = [
        (
            "tube arc",
            on_ring,
            tangent,
            radial,
            2.0,
            [0.2, 1.4],
            &torus_10_2,
            torus,
        ),
        (
            "arc round the top",
            [0.0, 0.0, 2.0],
            z,
            x,
            10.0,
            [0.4, 2.0],
            &torus_10_2,
            torus,
        ),
        (
            "part of a meridian",
            [0.0; 3],
            [0.0, -1.0, 0.0],
            x,
            5.0,
            [0.3, 1.0],
            &sphere_5,
            ball,
        ),
    ];
    for (label, c, n, x, r, ts, surface, want) in cases {
        for same_sense in [true, false] {
            let s = slit_face_as(c, n, x, r, ts, surface, same_sense, Arc::Rational)
                .unwrap_or_else(|e| panic!("{label} {same_sense}: {e} ({})", e.name()));
            assert!(
                s.findings.list.is_empty(),
                "{label} {same_sense}: {:?}",
                s.findings.list
            );
            assert!(
                (vol(&s) - want).abs() <= 1e-9 * want,
                "{label} {same_sense}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// The pin's `meridian_slit` and `torus_slit` read any curve kind (16 samples): a slit of
/// [`a_face_bounded_by_a_slit_alone_is_its_whole_closed_surface`] written as a plain cubic
/// B-spline on its circle (no circle to the reader) is the whole surface too, each edge on
/// the seam line by its certified distance. Before, it waited for a seam. Part of a meridian
/// of a sphere (to its pole too), a great circle off its meridians (the sphere seated on it),
/// an arc round a ring torus's tube and round its top.
#[test]
fn a_slit_written_as_a_plain_spline_on_its_seam_line_bounds_its_whole_closed_surface() {
    let u: f64 = 0.3;
    let radial = [fmath::cos(u), fmath::sin(u), 0.0];
    let tangent = [-fmath::sin(u), fmath::cos(u), 0.0];
    let on_ring = [10.0 * radial[0], 10.0 * radial[1], 0.0];
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let half = 0.5f64.sqrt();
    let torus = 2.0 * PI * PI * 10.0 * 4.0;
    let ball = 4.0 / 3.0 * PI * 125.0;
    #[allow(clippy::type_complexity)]
    let cases: [(&str, V, V, V, f64, [f64; 2], &dyn Fn(&mut W) -> u64, f64); 5] = [
        (
            "tube arc",
            on_ring,
            tangent,
            radial,
            2.0,
            [0.2, 1.4],
            &torus_10_2,
            torus,
        ),
        (
            "arc round the top",
            [0.0, 0.0, 2.0],
            z,
            x,
            10.0,
            [0.4, 1.6],
            &torus_10_2,
            torus,
        ),
        (
            "part of a meridian",
            [0.0; 3],
            [0.0, -1.0, 0.0],
            x,
            5.0,
            [0.3, 1.0],
            &sphere_5,
            ball,
        ),
        (
            "a meridian to its pole",
            [0.0; 3],
            [0.0, -1.0, 0.0],
            x,
            5.0,
            [0.3, 0.5 * PI],
            &sphere_5,
            ball,
        ),
        (
            "a great circle off the meridians, the sphere seated",
            [0.0; 3],
            [0.0, -half, half],
            x,
            5.0,
            [0.2, 1.1],
            &sphere_5,
            ball,
        ),
    ];
    for (label, c, n, x, r, ts, surface, want) in cases {
        for same_sense in [true, false] {
            let s = slit_face_as(c, n, x, r, ts, surface, same_sense, Arc::Cubic)
                .unwrap_or_else(|e| panic!("{label} {same_sense}: {e} ({})", e.name()));
            assert!(
                s.findings.list.is_empty(),
                "{label} {same_sense}: {:?}",
                s.findings.list
            );
            assert!(
                (vol(&s) - want).abs() <= 1e-9 * want,
                "{label} {same_sense}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// A slit off its surface's seam lines (on a sphere, an arc of a small circle, no great
/// circle) bounds no whole surface the build can close: it waits for a seam
/// (`step_waits_seamless`), as the pin refuses it ("a face bounded by a slit off its
/// surface's seam lines"), never a body of no volume.
#[test]
fn a_slit_off_its_surfaces_seam_lines_waits_for_a_seam() {
    let e = slit_face(
        [0.0, 0.0, 3.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        4.0,
        [0.2, 1.4],
        &sphere_5,
        true,
    )
    .map(|_| ())
    .unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::Seamless,
                ..
            }
        ),
        "{e:?}"
    );
}

/// PF1185: a slit along a sphere's meridian across its pole. The edge is split at the pole,
/// and each half lies on its own half meridian; the halves are two longitudes a half turn
/// apart, so the slit is on no one meridian (the pin's `on_meridian`) and the sphere is seated
/// on it, its pole at the slit's start. Before, each half passed the meridian test alone, the
/// slit was run on to the poles round both halves, and the loop was open in uv (0.5 apart).
/// Truth: `4/3 pi r^3`, both face senses, the arc as a circle, a rational arc and a cubic.
#[test]
fn a_slit_along_a_meridian_across_the_pole_seats_the_sphere() {
    let ball = 4.0 / 3.0 * PI * 125.0;
    for arc in [Arc::Circle, Arc::Rational, Arc::Cubic] {
        for same_sense in [true, false] {
            let s = slit_face_as(
                [0.0; 3],
                [0.0, -1.0, 0.0],
                [1.0, 0.0, 0.0],
                5.0,
                [1.2, 1.9],
                &sphere_5,
                same_sense,
                arc,
            )
            .unwrap_or_else(|e| panic!("{same_sense}: {e} ({})", e.name()));
            assert!(
                s.findings.list.is_empty(),
                "{same_sense}: {:?}",
                s.findings.list
            );
            assert!(
                (vol(&s) - ball).abs() <= 1e-9 * ball,
                "{same_sense}: {} vs {ball}",
                vol(&s)
            );
        }
    }
}

/// A slit of two meridian arcs meeting at the pole on longitudes 0 and 210 degrees: no one
/// meridian holds it (each arc alone would) and no great circle does, so it waits for a seam
/// (`step_waits_seamless`) as the pin refuses it, never a loop run round both halves.
#[test]
fn a_slit_bent_at_the_pole_onto_another_meridian_waits_for_a_seam() {
    let mut w = W::default();
    let p = |x: V, t: f64| {
        let (ct, st) = (fmath::cos(t), fmath::sin(t));
        [5.0 * ct * x[0], 5.0 * ct * x[1], 5.0 * st]
    };
    let x1 = [1.0, 0.0, 0.0];
    let (c30, s30) = (fmath::cos(PI / 6.0), fmath::sin(PI / 6.0));
    let x2 = [c30, s30, 0.0];
    let (va, vn, vb) = (
        w.vertex(p(x1, 1.2)),
        w.vertex([0.0, 0.0, 5.0]),
        w.vertex(p(x2, 1.9)),
    );
    // Each circle runs from its x axis up through the pole: normal x cross z, negated.
    let k1 = w.circle([0.0; 3], [0.0, -1.0, 0.0], x1, 5.0);
    let k2 = w.circle([0.0; 3], [s30, -c30, 0.0], x2, 5.0);
    let e1 = w.add(format!("EDGE_CURVE('',#{va},#{vn},#{k1},.T.)"));
    let e2 = w.add(format!("EDGE_CURVE('',#{vn},#{vb},#{k2},.T.)"));
    let uses = [
        w.oe(e1, true),
        w.oe(e2, true),
        w.oe(e2, false),
        w.oe(e1, false),
    ];
    let bound = w.bound(&uses, true, true);
    let s = sphere_5(&mut w);
    let face = w.face(&[bound], s, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('slit',#{shell})"));
    let e = try_built(&w.file(&[solid])).map(|_| ()).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::Seamless,
                ..
            }
        ),
        "{e:?}"
    );
}

/// The control points of the octagon of radius 5 at height `z`, its first three repeated at
/// the end, as exporters write a closed uniform cubic.
fn wrapped_octagon(z: f64) -> Vec<V> {
    let octagon: Vec<V> = (0..8)
        .map(|k| f64::from(k) * PI / 4.0)
        .map(|t| [5.0 * fmath::cos(t), 5.0 * fmath::sin(t), z])
        .collect();
    octagon
        .iter()
        .chain(octagon.iter().take(3))
        .copied()
        .collect()
}

/// The area the closed uniform cubic on `wrapped_octagon` bounds: `1/2 int (x y' - y x') dt`
/// over its eight spans, each a cubic, so 3-point Gauss-Legendre is exact.
fn octagon_spline_area() -> f64 {
    let p = wrapped_octagon(0.0);
    let gauss = [
        (-(0.6f64.sqrt()), 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        (0.6f64.sqrt(), 5.0 / 9.0),
    ];
    let mut area = 0.0;
    for i in 0..8 {
        let q = &p[i..i + 4];
        for (x, wt) in gauss {
            let t = 0.5 * (x + 1.0);
            let s = 1.0 - t;
            let b = [
                s * s * s / 6.0,
                (3.0 * t * t * t - 6.0 * t * t + 4.0) / 6.0,
                (-3.0 * t * t * t + 3.0 * t * t + 3.0 * t + 1.0) / 6.0,
                t * t * t / 6.0,
            ];
            let d = [
                -s * s / 2.0,
                (9.0 * t * t - 12.0 * t) / 6.0,
                (-9.0 * t * t + 6.0 * t + 3.0) / 6.0,
                t * t / 2.0,
            ];
            let at = |c: usize, w: &[f64; 4]| (0..4).map(|j| w[j] * q[j][c]).sum::<f64>();
            area += 0.5 * wt * 0.5 * (at(0, &b) * at(1, &d) - at(1, &b) * at(0, &d));
        }
    }
    area
}

/// A closed uniform cubic on `wrapped_octagon(z)` (unclamped knots 0..14, as written) and the
/// edge round it from its domain's start, `(P0 + 4 P1 + P2) / 6`.
fn octagon_edge(w: &mut W, z: f64) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let pts: Vec<u64> = wrapped_octagon(z).iter().map(|p| w.pt(*p)).collect();
    let k = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({ones}),({knots}),.UNSPECIFIED.)",
        list(&pts)
    ));
    let o = wrapped_octagon(z);
    let v = w.vertex([
        (o[0][0] + 4.0 * o[1][0] + o[2][0]) / 6.0,
        (o[0][1] + 4.0 * o[1][1] + o[2][1]) / 6.0,
        z,
    ]);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
}

/// The ruled spline between `rows` of `wrapped_octagon`'s control points, closed in v.
fn octagon_ruled(w: &mut W, rows: [Vec<V>; 2]) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let rows: Vec<String> = rows
        .iter()
        .map(|r| {
            let pts: Vec<u64> = r.iter().map(|p| w.pt(*p)).collect();
            format!("({})", list(&pts))
        })
        .collect();
    w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,3,({}),.RULED_SURF.,.F.,.T.,.F.,(2,2),({ones}),(0.,1.),({knots}),.UNSPECIFIED.)",
        rows.join(",")
    ))
}

/// Pin `a_spline_closed_in_v_without_a_seam_gets_one`: a prism over a closed periodic cubic
/// (an octagon's uniform B-spline, written unclamped with `v_closed` .T.) from z = 0 to 4,
/// its side a ruled spline closed in v bounded by the two closed curves without a seam edge,
/// closed by two planar caps. Built, with no findings: the side gets its seam, and the
/// volume is the curve's area (Green, exact Gauss) times 4.
#[test]
fn a_spline_closed_in_v_without_a_seam_is_the_prism() {
    let mut w = W::default();
    let (bottom, top) = (octagon_edge(&mut w, 0.0), octagon_edge(&mut w, 4.0));
    let surface = octagon_ruled(&mut w, [wrapped_octagon(0.0), wrapped_octagon(4.0)]);
    // The side's normal points in: same_sense .F.; outward, the bottom curve runs
    // counter-clockwise about +z, the top clockwise.
    let (x, y) = (w.oe(bottom, true), w.oe(top, false));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let side = w.face(&[bx, by], surface, false);
    let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(bottom, false);
    let bx = w.bound(&[x], true, true);
    let cap_b = w.face(&[bx], plane_b, false);
    let plane_t = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(top, true);
    let bx = w.bound(&[x], true, true);
    let cap_t = w.face(&[bx], plane_t, true);
    let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('prism',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s)[2..], [3, 3, 2]);
    let want = 4.0 * octagon_spline_area();
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin `a_spline_cone_closed_in_v_gets_a_seam_to_its_apex`: a cone as a B-spline surface
/// closed in v whose first u row collapses to its apex, bounded by its base curve alone and a
/// planar cap. Built, with no findings: the surface is taken with u and v exchanged so its
/// apex is a pole in v, a seam runs from the base curve's vertex to a new vertex at the apex,
/// and the volume is a third of the base's area times the height 4.
#[test]
fn a_spline_cone_closed_in_v_is_the_cone_to_its_apex() {
    let mut w = W::default();
    let edge = octagon_edge(&mut w, 0.0);
    let apex = vec![[0.0, 0.0, 4.0]; 11];
    let surface = octagon_ruled(&mut w, [apex, wrapped_octagon(0.0)]);
    let x = w.oe(edge, true);
    let bx = w.bound(&[x], true, true);
    let side = w.face(&[bx], surface, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(edge, false);
    let bx = w.bound(&[x], true, true);
    let cap = w.face(&[bx], plane, false);
    let shell = closed_shell(&mut w, &[side, cap]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cone',#{shell})"));
    let s = built(&w.file(&[solid]));
    // The base curve, the seam and the apex's collapsed edge (the pin keeps no edge there).
    assert_eq!(counts(&s)[2..], [2, 3, 2]);
    let want = 4.0 * octagon_spline_area() / 3.0;
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// A closed uniform cubic on `wrapped_octagon(z)` and the edge round it from the point at
/// knot `3 + k`, `(P_k + 4 P_{k+1} + P_{k+2}) / 6`: off the curve's domain start for `k > 0`.
fn octagon_edge_from(w: &mut W, z: f64, k: usize) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let pts: Vec<u64> = wrapped_octagon(z).iter().map(|p| w.pt(*p)).collect();
    let c = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({ones}),({knots}),.UNSPECIFIED.)",
        list(&pts)
    ));
    let o = wrapped_octagon(z);
    let v = w.vertex([
        (o[k][0] + 4.0 * o[k + 1][0] + o[k + 2][0]) / 6.0,
        (o[k][1] + 4.0 * o[k + 1][1] + o[k + 2][1]) / 6.0,
        z,
    ]);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
}

/// The closed uniform cubic on `wrapped_octagon(z)`, as written.
fn octagon_curve(w: &mut W, z: f64) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let pts: Vec<u64> = wrapped_octagon(z).iter().map(|p| w.pt(*p)).collect();
    w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({ones}),({knots}),.UNSPECIFIED.)",
        list(&pts)
    ))
}

/// The point of `octagon_curve(z)` at knot `3 + k`: `(P_k + 4 P_{k+1} + P_{k+2}) / 6`.
fn octagon_knot_point(z: f64, k: usize) -> V {
    let o = wrapped_octagon(z);
    [
        (o[k][0] + 4.0 * o[k + 1][0] + o[k + 2][0]) / 6.0,
        (o[k][1] + 4.0 * o[k + 1][1] + o[k + 2][1]) / 6.0,
        z,
    ]
}

/// The prism of `a_spline_closed_in_v_without_a_seam_is_the_prism` from z = 0 to 4, each rim
/// the loop `rim(w, z)` gives (its edges the curve's way, counter-clockwise about +z), in a
/// file of `uncertainty`.
fn octagon_prism(rim: impl Fn(&mut W, f64) -> Vec<u64>, uncertainty: f64) -> Built {
    let mut w = W::default();
    let (bottom, top) = (rim(&mut w, 0.0), rim(&mut w, 4.0));
    let surface = octagon_ruled(&mut w, [wrapped_octagon(0.0), wrapped_octagon(4.0)]);
    let ring = |w: &mut W, edges: &[u64], forward: bool| -> Vec<u64> {
        let mut uses: Vec<u64> = edges.iter().map(|&e| w.oe(e, forward)).collect();
        if !forward {
            uses.reverse();
        }
        uses
    };
    let (x, y) = (ring(&mut w, &bottom, true), ring(&mut w, &top, false));
    let (bx, by) = (w.bound(&x, true, true), w.bound(&y, false, true));
    let side = w.face(&[bx, by], surface, false);
    let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = ring(&mut w, &bottom, false);
    let bx = w.bound(&x, true, true);
    let cap_b = w.face(&[bx], plane_b, false);
    let plane_t = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = ring(&mut w, &top, true);
    let bx = w.bound(&x, true, true);
    let cap_t = w.face(&[bx], plane_t, true);
    let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('prism',#{shell})"));
    built(&w.file_in(&[solid], uncertainty, false))
}

/// Pin `a_closed_edge_whose_vertex_is_off_its_closed_splines_seam_starts_there`: each rim is
/// one closed edge on the closed spline, its one vertex half way round the curve (at knot 7 of
/// the domain 3..11), not at the curve's closing point. The edge is the whole curve started
/// at its vertex (the curve restarted there, the same points), so the prism is built with no
/// findings and nothing raised, and its volume is the curve's area (Green, exact Gauss) times
/// 4. Before, the edge ran from the curve's closing point, its vertex 5 mm off both ends, and
/// the shell's volume sign was undecided.
#[test]
fn a_closed_edge_whose_vertex_is_off_its_closed_splines_seam_starts_there() {
    let want = 4.0 * octagon_spline_area();
    for k in [0, 4] {
        let s = octagon_prism(
            |w, z| {
                let c = octagon_curve(w, z);
                let v = w.vertex(octagon_knot_point(z, k));
                vec![w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))]
            },
            1e-7,
        );
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        assert!(
            (vol(&s) - want).abs() <= 1e-9 * want,
            "{k}: {} vs {want}",
            vol(&s)
        );
        // At the closing point the side's seam meets the rims at their vertices; half way
        // round, it runs on the surface's form start line and cuts each rim there.
        let want_counts = if k == 0 { [3, 3, 2] } else { [3, 5, 4] };
        assert_eq!(counts(&s)[2..], want_counts, "{k}");
    }
}

/// Pin `an_edge_to_a_vertex_a_hair_off_a_closed_splines_seam_ends_at_the_seam`: each rim is two
/// edges on the closed spline, between a vertex half way round and one 5 µm off the curve's
/// closing point, within the file's 1e-3 mm. The edge to that vertex runs to the curve's end
/// and the next from its start, not refused as crossing the closing point: the prism is
/// built with no findings, and its volume is the curve's area times 4.
#[test]
fn an_edge_to_a_vertex_a_hair_off_a_closed_splines_seam_ends_at_the_seam() {
    let want = 4.0 * octagon_spline_area();
    let s = octagon_prism(
        |w, z| {
            let c = octagon_curve(w, z);
            let start = octagon_knot_point(z, 0);
            let mid = w.vertex(octagon_knot_point(z, 4));
            let off = w.vertex([start[0] + 5e-6, start[1], z]);
            vec![
                w.add(format!("EDGE_CURVE('',#{mid},#{off},#{c},.T.)")),
                w.add(format!("EDGE_CURVE('',#{off},#{mid},#{c},.T.)")),
            ]
        },
        1e-3,
    );
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin `a_closed_spline_whose_ends_meet_within_the_tolerance_restarts_at_its_vertex`'s open
/// edge: each rim is two edges on the closed spline between vertices at knots 5 and 9 (a
/// quarter and three quarters round), the edge from 9 to 5 the curve's way running across the
/// curve's closing point. That edge is the curve restarted at its start, from 9 round to 5,
/// not the piece from 5 to 9 (the other edge's) turned: the prism is built with no findings,
/// nothing turned, and the curve's volume.
#[test]
fn an_edge_across_a_closed_splines_closing_point_restarts_the_curve_at_its_start() {
    let want = 4.0 * octagon_spline_area();
    let s = octagon_prism(
        |w, z| {
            let c = octagon_curve(w, z);
            let a = w.vertex(octagon_knot_point(z, 2));
            let b = w.vertex(octagon_knot_point(z, 6));
            vec![
                w.add(format!("EDGE_CURVE('',#{a},#{b},#{c},.T.)")),
                w.add(format!("EDGE_CURVE('',#{b},#{a},#{c},.T.)")),
            ]
        },
        1e-7,
    );
    assert!(
        !s.notes.iter().any(|n| matches!(n, Note::TurnedEdge { .. })),
        "{:?}",
        s.notes
    );
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin `a_wavy_spline_prism_with_its_seam_gets_no_other`: a prism whose side is a B-spline
/// surface closed round u (its first and last control columns the same), extruded from a
/// closed quintic on 121 points of a wavy outline (radius 5 ± 2 mm, thirty waves round), as a
/// fit-point spline is written; the side's loop has its seam, a line at the knots' start used
/// both ways, in a file of 0.01 mm. The pin counted a turn the loop does not make (its
/// parameters found from the last point's alone settled on another wave) and refused the
/// side. Built with no findings and no seam added: three faces, three edges, two vertices, and
/// the volume the cap's area times 5 (the cap's own area, by the mass integrals).
#[test]
fn a_wavy_spline_prism_with_its_seam_gets_no_other() {
    let n: u32 = 121;
    let outline: Vec<V> = (0..n)
        .map(|k| {
            // The last point is the first, exactly.
            let t = TAU * f64::from(k % (n - 1)) / f64::from(n - 1);
            let r = 5.0 + 2.0 * fmath::sin(30.0 * t);
            [r * fmath::cos(t), r * fmath::sin(t), 0.0]
        })
        .collect();
    // Clamped quintic knots: 0 and 1 six times, evenly between.
    let mults: Vec<&str> = (0..n - 4)
        .map(|k| if k == 0 || k == n - 5 { "6" } else { "1" })
        .collect();
    let knots: Vec<String> = (0..n - 4)
        .map(|k| real(f64::from(k) / f64::from(n - 5)))
        .collect();
    let (mults, knots) = (mults.join(","), knots.join(","));
    let at = |p: V, z: f64| [p[0], p[1], z];
    let mut w = W::default();
    let curve = |w: &mut W, z: f64| {
        let pts: Vec<u64> = outline.iter().map(|p| w.pt(at(*p, z))).collect();
        w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',5,({}),.UNSPECIFIED.,.T.,.F.,({mults}),({knots}),.UNSPECIFIED.)",
            list(&pts)
        ))
    };
    let (v0, v1) = (w.vertex(at(outline[0], 0.0)), w.vertex(at(outline[0], 5.0)));
    let (kb, kt) = (curve(&mut w, 0.0), curve(&mut w, 5.0));
    let bottom = w.add(format!("EDGE_CURVE('',#{v0},#{v0},#{kb},.T.)"));
    let top = w.add(format!("EDGE_CURVE('',#{v1},#{v1},#{kt},.T.)"));
    let seam = w.line_edge((v0, at(outline[0], 0.0)), (v1, at(outline[0], 5.0)), true);
    let rows: Vec<String> = outline
        .iter()
        .map(|p| {
            let (a, b) = (w.pt(at(*p, 0.0)), w.pt(at(*p, 5.0)));
            format!("(#{a},#{b})")
        })
        .collect();
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',5,1,({}),.UNSPECIFIED.,.T.,.F.,.F.,({mults}),(2,2),({knots}),(0.,5.),.UNSPECIFIED.)",
        rows.join(",")
    ));
    // Along the outline (counter-clockwise about +z) and up: the side's normal points out. Its
    // loop runs round the bottom, up the seam, back round the top and down the seam.
    let uses = [
        w.oe(bottom, true),
        w.oe(seam, true),
        w.oe(top, false),
        w.oe(seam, false),
    ];
    let bx = w.bound(&uses, true, true);
    let side = w.face(&[bx], surface, true);
    let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(bottom, false);
    let bx = w.bound(&[x], true, true);
    let cap_b = w.face(&[bx], plane_b, false);
    let plane_t = w.plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(top, true);
    let bx = w.bound(&[x], true, true);
    let cap_t = w.face(&[bx], plane_t, true);
    let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('wavy prism',#{shell})"));
    let s = built(&w.file_in(&[solid], 0.01, false));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    let flat: Vec<f64> = std::iter::once(0.0)
        .chain(std::iter::repeat_n(0.0, 5))
        .chain((1..n - 5).map(|k| f64::from(k) / f64::from(n - 5)))
        .chain(std::iter::repeat_n(1.0, 6))
        .collect();
    let want = 5.0 * spline_area(&flat, &outline, 5);
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// The area a closed plane B-spline of degree `p` on the clamped knots `k` and the points
/// `pts` (their x and y) bounds: `1/2 int (x y' - y x') dt`, span by span, the integrand a
/// polynomial of degree `2p - 1`, so Gauss-Legendre of `p` points is exact; the derivative
/// from the difference curve of degree `p - 1` on the knots less their ends.
fn spline_area(k: &[f64], pts: &[V], p: usize) -> f64 {
    let q: Vec<V> = (0..pts.len() - 1)
        .map(|i| {
            let d = p as f64 / (k[i + p + 1] - k[i + 1]);
            sub3(pts[i + 1], pts[i]).map(|x| x * d)
        })
        .collect();
    let kq = &k[1..k.len() - 1];
    let at = |knots: &[f64], ps: &[V], deg: usize, t: f64| -> V {
        let mut v = [0.0; 3];
        for (i, pt) in ps.iter().enumerate() {
            let b = spline_basis(knots, i, deg, t);
            for c in 0..3 {
                v[c] += b * pt[c];
            }
        }
        v
    };
    // Gauss-Legendre on [-1, 1]: the roots of P5 and their weights.
    let r = (5.0 - 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let s = (5.0 + 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let wr = (322.0 + 13.0 * 70.0f64.sqrt()) / 900.0;
    let ws = (322.0 - 13.0 * 70.0f64.sqrt()) / 900.0;
    let gauss = [(-s, ws), (-r, wr), (0.0, 128.0 / 225.0), (r, wr), (s, ws)];
    assert!(p <= 5);
    let mut area = 0.0;
    for span in k.windows(2).filter(|w| w[1] > w[0]) {
        let (a, b) = (span[0], span[1]);
        for (x, wt) in gauss {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let (c, d) = (at(k, pts, p, t), at(kq, &q, p - 1, t));
            area += 0.5 * wt * 0.5 * (b - a) * (c[0] * d[1] - c[1] * d[0]);
        }
    }
    area
}

/// A move of a point.
type Put<'a> = &'a dyn Fn(V) -> V;

/// Two spline sheets of degree 2 over one 10 mm square, `n` by `n` control points, the inner ones
/// `h` above and below it: the solid between them, moved by `put`. With `weight` other than 1 the
/// middle row and column of a net of 3 weigh that much.
fn bowed_sheets(n: usize, h: f64, weight: f64, put: impl Fn(V) -> V) -> Exchange {
    let mut w = W::default();
    let square = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ]
    .map(|p| {
        let p = put(p);
        (w.vertex(p), p)
    });
    let edges: Vec<u64> = (0..4)
        .map(|i| w.line_edge(square[i], square[(i + 1) % 4], true))
        .collect();
    let at = |i: usize| {
        // The control points' own abscissae (Greville's), so x and y are linear in u and v
        // where the weights are 1.
        let k = |j: usize| (j.max(2) - 2).min(n - 2) as f64 / (n - 2) as f64;
        5.0 * (k(i + 1) + k(i + 2))
    };
    let inner = |i: usize| i > 0 && i + 1 < n;
    let mults = std::iter::once("3")
        .chain((3..n).map(|_| "1"))
        .chain(["3"])
        .collect::<Vec<_>>()
        .join(",");
    let knots = (0..=n - 2)
        .map(|k| real(k as f64 / (n - 2) as f64))
        .collect::<Vec<_>>()
        .join(",");
    let mut faces = Vec::new();
    for up in [true, false] {
        let mut net = |f: &mut dyn FnMut(&mut W, usize, usize) -> String| {
            (0..n)
                .map(|i| {
                    let row: Vec<String> = (0..n).map(|j| f(&mut w, i, j)).collect();
                    format!("({})", row.join(","))
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        let z = if up { h } else { -h };
        let points = net(&mut |w, i, j| {
            let z = if inner(i) && inner(j) { z } else { 0.0 };
            format!("#{}", w.pt(put([at(i), at(j), z])))
        });
        let of = |i: usize| if inner(i) { weight } else { 1.0 };
        let weights = net(&mut |_, i, j| real(of(i) * of(j)));
        let surface = w.add(format!(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({points}),.UNSPECIFIED.,.F.,.F.,.F.)\
             B_SPLINE_SURFACE_WITH_KNOTS(({mults}),({mults}),({knots}),({knots}),.UNSPECIFIED.)\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({weights}))\
             REPRESENTATION_ITEM('')SURFACE())"
        ));
        let mut uses: Vec<u64> = edges.iter().map(|&e| w.oe(e, up)).collect();
        if !up {
            uses.reverse();
        }
        let bound = w.bound(&uses, true, true);
        faces.push(w.face(&[bound], surface, up));
    }
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file_in(&[solid], 1e-6, false)
}

/// Two nearly flat spline sheets bound the solid the file writes, not the slab between the planes
/// they are within a zone of, whose volume is 4 % larger (row PF9052). The truth is worked out from
/// the net: `z = +-h g(u) g(v)` with `g` the sum of the inner basis functions, so the volume is
/// `2 h (integral of g dx)^2`: `10 (1 - 2 / (3 (n - 2)))` where the weights are 1, and by Simpson's
/// rule for the rational net.
#[test]
fn two_nearly_flat_spline_sheets_bound_the_solid_between_them() {
    let here = |p: V| p;
    let turned = |p: V| {
        // A turn of the axes by the unit quaternion (1, 2, 2, 4) / 5.
        let r = [[-15.0, 0.0, 20.0], [16.0, -15.0, 12.0], [12.0, 20.0, 9.0]];
        r.map(|r| (r[0] * p[0] + r[1] * p[1] + r[2] * p[2]) / 25.0)
    };
    let far = |p: V| [p[0] + 300.0, p[1] - 200.0, p[2] + 100.0];
    let plain = |n: usize| 10.0 * (1.0 - 2.0 / (3.0 * (n as f64 - 2.0)));
    // `g dx/du` of the net of 3 whose middle weighs 2: `W = 1 + 2 b`, `b = u (1 - u)`,
    // `g = 4 b / W`, `x = 10 (u^2 + 2 b) / W`.
    let rational = {
        let f = |u: f64| {
            let (b, db) = (u * (1.0 - u), 1.0 - 2.0 * u);
            let (w, dw) = (1.0 + 2.0 * b, 2.0 * db);
            let (x, dx) = (u * u + 2.0 * b, 2.0 * u + 2.0 * db);
            4.0 * b / w * 10.0 * (dx * w - x * dw) / (w * w)
        };
        let m = 2000;
        let s: f64 = (0..=m)
            .map(|i| {
                let c = match i {
                    0 => 1.0,
                    i if i == m => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                c * f(f64::from(i) / f64::from(m))
            })
            .sum();
        s / (3.0 * f64::from(m))
    };
    let places: [(&str, Put, f64); 3] = [
        ("here", &here, 10.0),
        ("turned", &turned, 10.0),
        ("far", &far, 400.0),
    ];
    for (n, weight, across) in [(3, 1.0, plain(3)), (5, 1.0, plain(5)), (3, 2.0, rational)] {
        for (place, put, size) in places {
            for h in [1e-3, 1e-5, 3e-6, 1e-7] {
                let case = format!("{n} points, weight {weight}, {place}, {h:e}");
                let b = match try_built(&bowed_sheets(n, h, weight, put)) {
                    Ok(b) => b,
                    // At 3e-6 and below, under the resolution, the certified sign of the one patch of
                    // a net of 3 is left undecided (PF8999, PF9266): refused by that name alone.
                    Err(e) if n == 3 && h <= 3e-6 && e.name() == "sign_undecided" => continue,
                    Err(e) => panic!("{case}: {e} ({})", e.name()),
                };
                assert!(b.findings.list.is_empty(), "{case}: {:?}", b.findings.list);
                // The sheets are tangent at the corners: a turned or far body's rounding can leave the
                // side test of its edges undecided there, on nets no plane is read for too.
                let open = &b.findings.undecided;
                assert!(
                    open.iter()
                        .all(|u| matches!(u, scx_check::Undecided::RadialOrder { .. })),
                    "{case}: {open:?}"
                );
                assert!(place != "here" || open.is_empty(), "{case}: {open:?}");
                assert!(b.recognized.is_empty(), "{case}: {:?}", b.recognized);
                let v = volume(
                    &b.body,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::default(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let want = 2.0 * h * across * across;
                // The file's own points are rounded where they are written: four roundings of
                // `size` over the two sheets' 200 mm2.
                let written = 200.0 * 4.0 * f64::EPSILON * size;
                assert!(
                    (v.value - want).abs() <= v.error + written + 1e-11 * want,
                    "{case}: {v:?} against {want}"
                );
            }
        }
    }
}

/// The same rule for locally refined patches, which are read only with their faces: two of them over
/// one 10 mm square, their middles `h` above and below it, bound the solid between them and not a slab.
/// Each stands `h g(x) g(y)` off the square, `g` rising to 1 at the middle and falling, whose integral
/// is 5: the volume is `50 h`.
#[test]
fn two_nearly_flat_refined_patches_bound_the_solid_between_them() {
    for h in [1e-3, 1e-5] {
        let mut w = W::default();
        let square = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ]
        .map(|p| (w.vertex(p), p));
        let edges: Vec<u64> = (0..4)
            .map(|i| w.line_edge(square[i], square[(i + 1) % 4], true))
            .collect();
        let hats = ["(1,2),(2,1)", "(1,2,3),(1,1,1)", "(2,3),(1,2)"]
            .map(|on| w.add(format!("LOCAL_B_SPLINE('',1,{on})")));
        let mut faces = Vec::new();
        for up in [true, false] {
            let (mut us, mut vs, mut points) = (Vec::new(), Vec::new(), Vec::new());
            for i in 0..3 {
                for j in 0..3 {
                    let off = if up { h } else { -h };
                    let z = if (i, j) == (1, 1) { off } else { 0.0 };
                    us.push(format!("#{}", hats[i]));
                    vs.push(format!("#{}", hats[j]));
                    points.push(format!("#{}", w.pt([5.0 * i as f64, 5.0 * j as f64, z])));
                }
            }
            let surface = w.add(format!(
                "LOCALLY_REFINED_SPLINE_SURFACE('',({}),({}),(0.,0.5,1.),(0.,0.5,1.),({}),({}),\
                 .INDEPENDENT.,.LR_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)))",
                us.join(","),
                vs.join(","),
                points.join(","),
                ["1."; 9].join(",")
            ));
            let mut uses: Vec<u64> = edges.iter().map(|&e| w.oe(e, up)).collect();
            if !up {
                uses.reverse();
            }
            let bound = w.bound(&uses, true, true);
            faces.push(w.face(&[bound], surface, up));
        }
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let b = try_built(&w.file_in(&[solid], 1e-6, false))
            .unwrap_or_else(|e| panic!("{h:e}: {e} ({})", e.name()));
        assert!(b.recognized.is_empty(), "{h:e}: {:?}", b.recognized);
        let v = volume(
            &b.body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let want = 50.0 * h;
        assert!(
            (v.value - want).abs() <= v.error + 1e-9 * want,
            "{h:e}: {v:?} against {want}"
        );
    }
}

/// A plate 10 mm thick whose spline top's middle control point stands `4e-6` up is read on its
/// plane still: the move is under a millionth of the plate, and the volume the block's within it.
#[test]
fn a_nearly_flat_spline_top_of_a_thick_block_is_its_plane() {
    // A block's top face is swapped for a degree 2 net, its middle point 4e-6 up.
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0; 3],
        BoxStyle::default(),
        &mut |_: &mut W, _: f64| Vec::new(),
    );
    let net: Vec<String> = [0.0, 5.0, 10.0]
        .map(|x| {
            let row = [0.0, 5.0, 10.0].map(|y| {
                let up = if x == 5.0 && y == 5.0 { 4e-6 } else { 0.0 };
                format!("#{}", w.pt([x, y, 10.0 + up]))
            });
            format!("({})", row.join(","))
        })
        .to_vec();
    let top = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        net.join(",")
    ));
    // The block's last face is its top.
    let line =
        w.s.lines()
            .find(|l| l.starts_with(&format!("#{}=", faces[5])))
            .unwrap()
            .to_string();
    let (head, _) = line.trim_end_matches(",.T.);").rsplit_once(',').unwrap();
    w.s = w.s.replace(&line, &format!("{head},#{top},.T.);"));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let b = built(&w.file(&[solid]));
    let [r] = b.recognized.as_slice() else {
        panic!("{:?}", b.recognized)
    };
    assert!(matches!(r.built_on, scx_surface::Surface::Plane(_)) && r.deviation.mm() <= 4e-6);
    assert!((vol(&b) - 1000.0).abs() <= 100.0 * 4e-6);
}

/// Pin `a_spline_face_whose_side_closes_to_its_vertex_within_the_tolerance_reads_with_an_exact_pole`:
/// a tetrahedron A B C D whose face A B D (on y = 0) is a degree 1 spline whose side at v = 1
/// should be the vertex D, but whose control point over A lies 2e-4 mm off it, in a file of
/// uncertainty 1e-3 mm. That side is made an exact pole at D (the side's farthest point 2e-4
/// off it), then the face is recognised as its plane: one `Recognized` note of the pole's
/// move, built with no findings; the volume is the tetrahedron's, 1000 / 6.
#[test]
fn a_spline_face_whose_side_closes_to_its_vertex_within_the_tolerance_reads_with_an_exact_pole() {
    let (a, bp, c, d) = (
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
    );
    let mut w = W::default();
    let (va, vb, vc, vd) = (w.vertex(a), w.vertex(bp), w.vertex(c), w.vertex(d));
    let edge =
        |w: &mut W, (vp, p): (u64, V), (vq, q): (u64, V)| w.line_edge((vp, p), (vq, q), true);
    let ab = edge(&mut w, (va, a), (vb, bp));
    let ac = edge(&mut w, (va, a), (vc, c));
    let ad = edge(&mut w, (va, a), (vd, d));
    let bc = edge(&mut w, (vb, bp), (vc, c));
    let bd = edge(&mut w, (vb, bp), (vd, d));
    let cd = edge(&mut w, (vc, c), (vd, d));
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64| {
        let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        w.face(&[bound], surface, true)
    };
    let z0 = w.plane(a, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let x0 = w.plane(a, [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let r3 = 1.0 / 3.0_f64.sqrt();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let slope = w.plane(bp, [r3, r3, r3], [-h, h, 0.0]);
    let (p00, p01, p10, p11) = (w.pt(a), w.pt([2e-4, 0.0, 10.0]), w.pt(bp), w.pt(d));
    let spline = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{p00},#{p01}),(#{p10},#{p11})),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)"
    ));
    let faces = [
        face(&mut w, &[(ac, true), (bc, false), (ab, false)], z0),
        face(&mut w, &[(ad, true), (cd, false), (ac, false)], x0),
        face(&mut w, &[(bc, true), (cd, true), (bd, false)], slope),
        face(&mut w, &[(ab, true), (bd, true), (ad, false)], spline),
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file_in(&[solid], 1e-3, false));
    // The pole moved the side's off point by 2e-4 onto D; every control point is then on
    // y = 0, the plane recognised within a rounding.
    assert!(
        matches!(s.notes[..], [Note::Recognized { deviation, .. }] if (deviation - 2e-4).abs() < 1e-12),
        "{:?}",
        s.notes
    );
    assert_eq!(counts(&s)[2..], [4, 6, 4]);
    let want = 1000.0 / 6.0;
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// A square tube of side 10 and height 5, its side one degree-1 spline (u round it, v along
/// it) whose first and last control columns lie `gap` apart, with a seam and two plane caps,
/// in a file of accuracy 1e-3: the solid built.
fn square_spline_tube(gap: f64) -> Built {
    {
        let mut w = W::default();
        let sq = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let vs: Vec<[(u64, V); 4]> = [0.0, 5.0]
            .iter()
            .map(|&z| {
                let mut r = [(0, [0.0; 3]); 4];
                for (i, [x, y]) in sq.iter().enumerate() {
                    let p = [*x, *y, z];
                    r[i] = (w.vertex(p), p);
                }
                r
            })
            .collect();
        let rim = |w: &mut W, r: &[(u64, V); 4]| -> Vec<u64> {
            (0..4)
                .map(|i| w.line_edge(r[i], r[(i + 1) % 4], true))
                .collect()
        };
        let (bot, top) = (rim(&mut w, &vs[0]), rim(&mut w, &vs[1]));
        let seam = w.line_edge(vs[0][0], vs[1][0], true);
        let cols: Vec<String> = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [gap, 0.0],
        ]
        .iter()
        .map(|[x, y]| {
            let (a, b) = (w.pt([*x, *y, 0.0]), w.pt([*x, *y, 5.0]));
            format!("(#{a},#{b})")
        })
        .collect();
        let surface = w.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(2,1,1,1,2),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.)",
            cols.join(",")
        ));
        let mut uses: Vec<u64> = bot.iter().map(|&e| w.oe(e, true)).collect();
        uses.push(w.oe(seam, true));
        for &e in top.iter().rev() {
            uses.push(w.oe(e, false));
        }
        uses.push(w.oe(seam, false));
        let bx = w.bound(&uses, true, true);
        let side = w.face(&[bx], surface, true);
        let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let u: Vec<u64> = bot.iter().rev().map(|&e| w.oe(e, false)).collect();
        let bx = w.bound(&u, true, true);
        let cap_b = w.face(&[bx], plane_b, false);
        let plane_t = w.plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let u: Vec<u64> = top.iter().map(|&e| w.oe(e, true)).collect();
        let bx = w.bound(&u, true, true);
        let cap_t = w.face(&[bx], plane_t, true);
        let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
        try_built(&w.file_in(&[solid], 1e-3, false)).unwrap_or_else(|e| panic!("{gap}: {e:?}"))
    }
}

/// A spline side whose first and last control columns meet within the file's accuracy but
/// not exactly is closed on itself, both columns made their mean (the pin's
/// `a_spline_surface_whose_ends_meet_within_the_tolerance_is_closed`): it reads as the tube
/// one closed exactly does, noted as built within half the gap of the file's surface, and the
/// volume moves by no more than that over the side. The side's corners are creases either
/// way (a degree-1 net), the one finding both bodies share.
#[test]
fn a_spline_side_whose_ends_meet_within_the_accuracy_is_closed() {
    let exact = square_spline_tube(0.0);
    let near = square_spline_tube(1e-4);
    assert_eq!(counts(&near), counts(&exact));
    assert!(
        !exact
            .notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { .. }))
    );
    let moved: Vec<f64> = near
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::Recognized { deviation, .. } => Some(*deviation),
            _ => None,
        })
        .collect();
    let [moved] = moved[..] else {
        panic!("{moved:?}")
    };
    assert!(
        (5e-5..5e-5 * (1.0 + 1e-14)).contains(&moved),
        "rounded up: {moved}"
    );
    assert_eq!(near.findings.list, exact.findings.list);
    // The side's area times the move bounds the volume's change.
    assert!((vol(&near) - vol(&exact)).abs() <= 200.0 * 5e-5);
    assert!((vol(&exact) - 500.0).abs() <= 1e-9 * 500.0);
}

/// A unit-free square sheet of side 10 on z = 0 bounded by two edges on one closed degree-1
/// spline round it (its closing point at the origin, its last side coming down x = 0): the
/// first from `a` to `b` and the second from `b` back to `a`, both the curve's way, in a file
/// of 1e-3: the sheet built.
fn square_on_a_closed_spline(a: V, b: V) -> Built {
    let corners = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 0.0],
    ];
    square_on_a_closed_polygon(&corners, "(2,1,1,1,2),(0.,1.,2.,3.,4.)", a, b)
}

/// [`square_on_a_closed_spline`] with the square's closed degree-1 spline through `corners` on
/// the multiplicities and knots `knots` (as written in the file).
fn square_on_a_closed_polygon(corners: &[V], knots: &str, a: V, b: V) -> Built {
    let mut w = W::default();
    let pts: Vec<u64> = corners.iter().map(|&p| w.pt(p)).collect();
    let curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.POLYLINE_FORM.,.T.,.F.,{knots},.UNSPECIFIED.)",
        list(&pts)
    ));
    let (va, vb) = (w.vertex(a), w.vertex(b));
    let first = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{curve},.T.)"));
    let second = w.add(format!("EDGE_CURVE('',#{vb},#{va},#{curve},.T.)"));
    let uses = [w.oe(first, true), w.oe(second, true)];
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    try_built(&w.file_in(&[model], 1e-3, false)).unwrap_or_else(|e| panic!("{a:?} {b:?}: {e:?}"))
}

/// The pin's `an_edge_tolerance_raised_over_its_pcurve_gap_passes_the_record_check` (#21916,
/// solidcore#3388): the bilinear patch (10 u, 10 v, u v) mm bounded by its four sides, each a
/// straight quadratic spline whose middle point is a quarter along (so it runs at an uneven
/// pace, which no closed form at a steady pace lifts onto), the first split at its middle so the
/// loop has five uses, in a file stating 1e-5 mm. The pin's stand-in kernel made each pcurve
/// 1e-3 mm off and its 1.5 margin left the record check's zone (half the tolerance) short of
/// the gap; scx writes or fits every pcurve itself and records the certified bound the check
/// compares against whole, so the sheet reads with no finding and every raise, if any, holds
/// its gap.
#[test]
fn an_edge_tolerance_raised_over_its_pcurve_gap_passes_the_record_check() {
    let mut w = W::default();
    let points: [V; 5] = [
        [0.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 1.0],
        [0.0, 10.0, 0.0],
    ];
    let vs: Vec<u64> = points.iter().map(|&p| w.vertex(p)).collect();
    let mut uses = Vec::new();
    for k in 0..5 {
        let next = (k + 1) % 5;
        let [p, q] = [points[k], points[next]];
        let quarter: V = std::array::from_fn(|i| p[i] + 0.25 * (q[i] - p[i]));
        let ids = [w.pt(p), w.pt(quarter), w.pt(q)];
        let side = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            list(&ids)
        ));
        let e = w.add(format!(
            "EDGE_CURVE('',#{},#{},#{side},.T.)",
            vs[k], vs[next]
        ));
        uses.push(w.oe(e, true));
    }
    let net = [points[0], points[4], points[2], points[3]].map(|p| w.pt(p));
    let patch = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        net[0], net[1], net[2], net[3]
    ));
    let bound = w.bound(&uses, true, true);
    let face = w.face(&[bound], patch, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    let s = try_built(&w.file_in(&[model], 1e-5, false)).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert!(
        s.findings.undecided.is_empty(),
        "{:?}",
        s.findings.undecided
    );
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(&s)[2..], [1, 5, 5]);
    for r in &s.raised {
        assert!(r.after >= r.before, "{r:?}");
    }
    // The patch's area: the integral of |S_u x S_v| = |(10, 0, v) x (0, 10, u)| over the unit
    // square, against the read sheet's.
    let want = (0..400)
        .flat_map(|i| (0..400).map(move |j| ((i as f64 + 0.5) / 400.0, (j as f64 + 0.5) / 400.0)))
        .map(|(u, v)| (100.0 * u * u + 100.0 * v * v + 1e4).sqrt() / 1.6e5)
        .sum::<f64>();
    assert!(
        (sheet_area(&s) - want).abs() < 1e-6 * want,
        "{} against {want}",
        sheet_area(&s)
    );
}

/// The pin's `a_rim_written_as_two_edges_between_two_vertices_at_its_splines_seam_keeps_its_faces`
/// (#25024, its `cylinder_rim_two_edges_at_spline_seam.step`, tests/data): a cylinder of radius
/// 10 about z from z = 0 up to the plane z = 20 + x / 2, whose upper rim (an ellipse, a closed
/// rational cubic spline) is two edges between two vertices 1.1 µm and 3.3 µm before the
/// spline's seam, in a file stating 0.01 mm: one from the nearer through the seam and round to
/// the farther, one the 2.2 µm between them. It reads whole: the plane cuts the cylinder at a
/// mean height of 20, so its volume is `pi 10^2 20`.
#[test]
fn a_rim_written_as_two_edges_between_two_vertices_at_its_splines_seam_keeps_its_faces() {
    let t = include_str!("data/cylinder_rim_two_edges_at_spline_seam.step");
    let s = built(&parse(t).unwrap().exchange);
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert_eq!(counts(&s)[2], 3);
    let want = PI * 10.0 * 10.0 * 20.0;
    assert!(
        (vol(&s) - want).abs() < 1e-6 * want,
        "{} against {want}",
        vol(&s)
    );
}

/// Row `PF1777`, SolidCraft's `step_spline_tube_seam` (its
/// `a_spline_tube_whose_top_vertex_is_a_hair_off_its_seam_imports_closed`,
/// `spline_tube_top_vertex_off_seam.step`, tests/data): a tube whose side is one closed cubic
/// B-spline surface (four Bezier quarter arcs of radius 10 about z, seam at (10, 0), linear in
/// z), bounded by a closed spline edge at z = 0, a seam line and a closed spline edge on the
/// tilted top plane z = 20 + 0.05 x; the top vertex is written 1e-4 mm off the seam in a file
/// of 1e-5 mm. The top edge restarts at its vertex, so its exact pcurve runs that hair past the
/// seam at both ends; it is put on the seam (the pin's `onto_seam`) with its certified gap,
/// about the vertex's 1e-4 mm, recorded and raised. One closed body of three faces: with A the
/// section's area and L its length, volume 20 A (the section's centroid is on the axis; the
/// pin's 6284.944665), area A + A sqrt(1 + 0.05^2) + 20 L.
#[test]
fn a_spline_tube_whose_top_vertex_is_a_hair_off_its_seam_imports_closed() {
    let t = include_str!("data/spline_tube_top_vertex_off_seam.step");
    let b = built(&parse(t).unwrap().exchange);
    assert_eq!(b.kind, SolidOrSheet::Solid);
    assert_eq!(counts(&b)[2], 3);
    let k = 0.552_284_749_8 * 10.0;
    let ps: [[f64; 2]; 13] = [
        [10.0, 0.0],
        [10.0, k],
        [k, 10.0],
        [0.0, 10.0],
        [-k, 10.0],
        [-10.0, k],
        [-10.0, 0.0],
        [-10.0, -k],
        [-k, -10.0],
        [0.0, -10.0],
        [k, -10.0],
        [10.0, -k],
        [10.0, 0.0],
    ];
    // Area (1/2 of the loop integral of x dy - y dx, a degree-5 polynomial per arc: the
    // 8-point Gauss-Legendre rule is exact) and length (the same rule over 64 parts per arc).
    let (nodes, weights) = gauss_legendre_8();
    let (mut area, mut length) = (0.0, 0.0);
    for arc in ps.windows(4).step_by(3) {
        let at = |u: f64, d: bool, c: usize| {
            let v = 1.0 - u;
            if d {
                3.0 * (v * v * (arc[1][c] - arc[0][c])
                    + 2.0 * u * v * (arc[2][c] - arc[1][c])
                    + u * u * (arc[3][c] - arc[2][c]))
            } else {
                v * v * v * arc[0][c]
                    + 3.0 * u * v * v * arc[1][c]
                    + 3.0 * u * u * v * arc[2][c]
                    + u * u * u * arc[3][c]
            }
        };
        for (x, w) in nodes.iter().zip(weights) {
            let u = 0.5 * (x + 1.0);
            area +=
                0.25 * w * (at(u, false, 0) * at(u, true, 1) - at(u, false, 1) * at(u, true, 0));
        }
        let parts = 64;
        for p in 0..parts {
            for (x, w) in nodes.iter().zip(weights) {
                let u = (p as f64 + 0.5 * (x + 1.0)) / parts as f64;
                length += 0.5 / parts as f64 * w * fmath::hypot(at(u, true, 0), at(u, true, 1));
            }
        }
    }
    near(vol(&b), 20.0 * area);
    assert!((vol(&b) - 6284.944665).abs() <= 1e-6, "{}", vol(&b));
    near(
        sheet_area(&b),
        area + area * (1.0f64 + 0.0025).sqrt() + 20.0 * length,
    );
    // The top edge's use on the tube moved onto the seam, its gap the vertex's hair.
    let moved: Vec<f64> = b
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::OntoSeam {
                face: 276,
                edge: 261,
                bound,
            } => *bound,
            _ => None,
        })
        .collect();
    assert_eq!(moved.len(), 1, "{:?}", b.notes);
    assert!(
        moved[0] >= 1e-4 * (1.0 - 1e-6) && moved[0] <= 1.1e-4,
        "{moved:?}"
    );
    assert!(
        b.raised
            .iter()
            .any(|r| r.entity == 261 && r.after == moved[0])
    );
}

/// The 8-point Gauss-Legendre nodes and weights on [-1, 1].
fn gauss_legendre_8() -> ([f64; 8], [f64; 8]) {
    let n = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    let w = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    (
        [-n[3], -n[2], -n[1], -n[0], n[0], n[1], n[2], n[3]],
        [w[3], w[2], w[1], w[0], w[0], w[1], w[2], w[3]],
    )
}

/// The pin's `a_tube_whose_closed_patch_is_shorter_than_its_face_keeps_its_wall` (#25024, its
/// `tube_patch_shorter_than_its_face.step`, tests/data): a tube from z = -0.005 to z = 10.005
/// whose section is the square of side 20 with each corner rounded by the parabola touching its
/// two sides at their middles (a closed quadratic B-spline), in a file stating 1 µm. Its wall is
/// a spline patch closed round the tube from z = 0 to z = 10 only: the face is 5 µm longer than
/// the patch at each end. It reads whole, the patch continued to its rims. The section is
/// `400 - 4 (50 / 3) = 1000 / 3`, the volume that times 10.01.
#[test]
fn a_tube_whose_closed_patch_is_shorter_than_its_face_keeps_its_wall() {
    let t = include_str!("data/tube_patch_shorter_than_its_face.step");
    let s = built(&parse(t).unwrap().exchange);
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert_eq!(counts(&s)[2], 3);
    // the rims and the seam are on the continued wall: nothing stands off, the seam's ends included
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    let want = 1000.0 / 3.0 * 10.01;
    assert!(
        (vol(&s) - want).abs() < 1e-6 * want,
        "{} against {want}",
        vol(&s)
    );
}

/// Pin `an_edge_round_a_closed_spline_between_two_vertices_at_its_seam_is_the_whole_curve`:
/// an edge from a vertex 0.2 µm before the closing point round to one 0.8 µm before it (the
/// 0.6 µm between them a second edge) is the rest of the curve, told from the edge's pieces'
/// certified lengths. It was taken for the 0.2 µm from its start to the closing point, and the
/// sheet was refused. The pin takes it for the whole curve, both its vertices at the closing
/// point; scx restarts the curve at the first vertex and runs it round to the second, so
/// neither stands off its edge and the check finds no two vertices one (PF94). Pin
/// `a_short_edge_across_a_closed_splines_seam_is_that_edge_not_the_whole_curve`: an edge from
/// 0.5 µm before the closing point to 0.5 µm after it is those 1 µm, on the curve restarted at
/// its start, and the rest of the curve the second edge. Both read as the square, area 100.
#[test]
fn edges_between_two_vertices_at_a_closed_splines_seam_are_told_by_their_lengths() {
    let round = square_on_a_closed_spline([0.0, 2e-4, 0.0], [0.0, 8e-4, 0.0]);
    assert_eq!(round.kind, SolidOrSheet::Sheet);
    assert!(round.findings.is_clean(), "{:?}", round.findings.list);
    assert!(round.raised.is_empty(), "{:?}", round.raised);
    assert_eq!(counts(&round)[2..], [1, 2, 2]);
    assert!(
        (sheet_area(&round) - 100.0).abs() <= 1e-9 * 100.0,
        "{}",
        sheet_area(&round)
    );
    let across = square_on_a_closed_spline([0.0, 5e-4, 0.0], [5e-4, 0.0, 0.0]);
    assert_eq!(counts(&across)[2..], [1, 2, 2]);
    assert!(
        !across
            .notes
            .iter()
            .any(|n| matches!(n, Note::TurnedEdge { .. }))
    );
    assert!(
        (sheet_area(&across) - 100.0).abs() <= 1e-9 * 100.0,
        "{}",
        sheet_area(&across)
    );
}

/// The pin's `a_short_edge_across_a_seam_is_short_however_its_knots_are_spaced`: the square's
/// last 1 µm (down x = 0 to the closing point) is the knot span from 4 to 100, 96 % of the
/// parameter range. The edge from 0.75 µm before the closing point to 0.5 µm after it is still
/// those 1.25 µm across the seam, not the rest of the square, and the sheet is the square. And
/// the pin's `a_point_a_hair_before_a_closed_curves_seam_projects_before_the_seam`, on the even
/// square: edges from 0.5 mm up the last side round to 0.5 mm along the first, and from 0.2 µm
/// up to 0.2 µm along, each read across the seam, the sheet the square either way.
#[test]
fn a_short_edge_across_a_seam_is_short_however_its_knots_are_spaced() {
    let corners = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 1e-3, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let uneven = square_on_a_closed_polygon(
        &corners,
        "(2,1,1,1,1,2),(0.,1.,2.,3.,4.,100.)",
        [0.0, 7.5e-4, 0.0],
        [5e-4, 0.0, 0.0],
    );
    assert_eq!(uneven.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(&uneven)[2..], [1, 2, 2]);
    near(sheet_area(&uneven), 100.0);
    for y in [0.5, 2e-4] {
        let b = square_on_a_closed_spline([0.0, y, 0.0], [y, 0.0, 0.0]);
        assert_eq!(counts(&b)[2..], [1, 2, 2], "{y}");
        near(sheet_area(&b), 100.0);
    }
}

/// The pin's `a_spline_edge_that_runs_out_of_its_start_vertex_the_wrong_way_reads_without_a_turn_back`
/// (#19471): a 10 × 20 × 30 mm block, in a file of uncertainty 0.01 mm, whose edge from
/// (0, 0, 30) to (0, 20, 30) is a cubic spline that first runs 1 µm the wrong way (and 1e-9 mm
/// down) before going on to its end, all inside its first Bézier piece. Read, the run out is
/// mirrored through the edge's start, so its curve leaves the vertex the way the edge goes; the
/// block builds with no findings and its volume.
#[test]
fn a_spline_edge_that_runs_out_of_its_start_vertex_the_wrong_way_reads_without_a_turn_back() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    // The first edge box_faces writes runs from corner 4 to corner 6, on its first LINE.
    let (a, z) = ([0.0, 0.0, 30.0], [0.0, 20.0, 30.0]);
    let line =
        w.s.lines()
            .find(|l| l.contains("=LINE("))
            .map(str::to_string)
            .unwrap();
    let id = line.split_once('=').unwrap().0.to_string();
    // Two Bézier pieces along the edge: the first, 1e-4 of the parameter, holds the run out
    // and the turn back.
    let polygon = [
        a,
        [0.0, -1e-3, 30.0 - 1e-9],
        [0.0, 2e-3, 30.0],
        [0.0, 4e-3, 30.0],
        [0.0, 8.0, 30.0],
        [0.0, 14.0, 30.0],
        z,
    ];
    let ids: Vec<u64> = polygon.iter().map(|&p| w.pt(p)).collect();
    let spline = format!(
        "{id}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,3,4),(0.,1.E-4,1.),.UNSPECIFIED.);",
        list(&ids)
    );
    w.s = w.s.replace(&line, &spline);
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    let b = built(&w.file_in(&[solid], 1e-2, false));
    assert_eq!(counts(&b), [2, 2, 6, 12, 8]);
    let v = vol(&b);
    assert!((v - 6000.0).abs() < 1e-6 * 6000.0, "{v}");
    let nurbs: Vec<_> = b
        .body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                ..
            } => Some(n.clone()),
            _ => None,
        })
        .collect();
    let [n] = &nurbs[..] else {
        panic!("one spline edge: {nurbs:?}")
    };
    let mirrored = [0.0, 1e-3, 30.0 + 1e-9];
    assert!(
        n.points()[1]
            .iter()
            .zip(mirrored)
            .all(|(p, q)| (p - q).abs() <= 1e-12),
        "its run out mirrored through its start: {:?}",
        n.points()[1]
    );
}

/// A cylinder of radius 2 and height 5 whose two rims are each written as five quarter turns
/// of the rational quadratic circle from (0, -2), a turn whose seam moved written as a spline
/// that runs on past it (the pin's `loop_on_open_curve`, #17808). Each rim is a closed edge
/// whose vertex, on the seam at (2, 0), the spline passes at 1 and at 5: the edge is the
/// turn between. Refused on main as an edge of no length; built now with no findings, the
/// cylinder's counts and its volume, 20 pi.
#[test]
fn a_cylinder_whose_rims_are_splines_running_on_past_a_full_turn_is_its_cylinder() {
    let (r, h) = (2.0, 5.0);
    let mut w = W::default();
    let solid = cylinder_body(&mut w, r, h);
    let corners = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
    ];
    let circles: Vec<String> =
        w.s.lines()
            .filter(|l| l.contains("=CIRCLE("))
            .map(str::to_string)
            .collect();
    assert_eq!(circles.len(), 2);
    for (line, z) in circles.iter().zip([0.0, h]) {
        let id = line.split_once('=').unwrap().0.to_string();
        let pts: Vec<String> = (0..=10)
            .map(|i| corners[(6 + i) % 8])
            .map(|(x, y)| format!("#{}", w.pt([r * x, r * y, z])))
            .collect();
        let ws: Vec<String> = (0..=10)
            .map(|i| {
                real(if i % 2 == 0 {
                    1.0
                } else {
                    std::f64::consts::FRAC_1_SQRT_2
                })
            })
            .collect();
        let spline = format!(
            "{id}=(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,2,3),(0.,1.,2.,3.,4.,5.),.UNSPECIFIED.)\
             CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))\
             REPRESENTATION_ITEM(''));",
            pts.join(","),
            ws.join(",")
        );
        w.s = w.s.replace(line.as_str(), &spline);
    }
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    let want = PI * r * r * h;
    assert!(
        (vol(&s) - want).abs() < 1e-9 * want,
        "{} against {want}",
        vol(&s)
    );
}

/// The pin's `a_face_bounded_by_an_unclamped_periodic_spline_reads` (`assembly::spline_curve`):
/// a disk bounded by a closed quadratic B-spline written unclamped (uniform knots from -2 to
/// 6, its first two points repeated at its end, as periodic writers give one). The curve is
/// read clamped on its domain `[0, 4]`, so it starts and ends at its end control points, the
/// middle of its first two corners where its vertex is; the face reads, a sheet whose area is
/// the square's less the four corner pieces the quadratic cuts off (each a third of the
/// corner's triangle), 400 - 4 * 50 / 3.
#[test]
fn a_face_bounded_by_an_unclamped_periodic_spline_reads() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let mut w = W::default();
    let corners = [
        [-10.0, -10.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 10.0, 0.0],
        [-10.0, 10.0, 0.0],
    ];
    let p: Vec<u64> = corners.iter().map(|c| w.pt(*c)).collect();
    let curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{},#{},#{},#{}),.UNSPECIFIED.,.T.,.U.,(1,1,1,1,1,1,1,1,1),(-2.,-1.,0.,1.,2.,3.,4.,5.,6.),.UNSPECIFIED.)",
        p[0], p[1], p[2], p[3], p[0], p[1]
    ));
    let v = w.vertex([0.0, -10.0, 0.0]);
    let e = w.add(format!("EDGE_CURVE('',#{v},#{v},#{curve},.T.)"));
    let oe = w.oe(e, true);
    let bound = w.bound(&[oe], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    let s = try_built(&w.file_in(&[model], 1e-6, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    let nurbs: Vec<_> = s
        .body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                ..
            } => Some(n.clone()),
            _ => None,
        })
        .collect();
    let [n] = &nurbs[..] else {
        panic!("one spline edge: {nurbs:?}")
    };
    let knots = n.knots();
    assert_eq!(
        (knots[..3].to_vec(), knots[knots.len() - 3..].to_vec()),
        (vec![0.0; 3], vec![4.0; 3])
    );
    let start = n.points()[0];
    assert!(
        start
            .iter()
            .zip([0.0, -10.0, 0.0])
            .all(|(a, b)| (a - b).abs() <= 1e-12),
        "{start:?}"
    );
    let want = 400.0 - 4.0 * 50.0 / 3.0;
    assert!(
        (sheet_area(&s) - want).abs() < 1e-6 * want,
        "{} against {want}",
        sheet_area(&s)
    );
}

/// A 20 x 30 x 10 mm block (uncertainty 1e-6 mm) whose 12 edges are straight cubic Beziers on
/// the knots (0, `span`), as Siemens NX writes them (`span` 1.020781457822e-7), and whose edge
/// from (0, 0, 0) to (20, 0, 0) is split `split` mm from its start: a micro edge and the rest,
/// both on that edge's curve, in its place in both its faces' loops (the pin's `bezier_block`).
fn bezier_block(span: f64, split: f64) -> Exchange {
    lifted_bezier_block(span, split, 0.0)
}

/// [`bezier_block`] with the curve that the micro edge and the rest share lifted `lift` mm
/// off the bottom face's plane (every control point raised along z; the pin's
/// `lifted_bezier_block`).
fn lifted_bezier_block(span: f64, split: f64, lift: f64) -> Exchange {
    let mut w = W::default();
    let size = [20.0, 30.0, 10.0];
    let corner = |i: usize| -> [f64; 3] {
        let c = [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ][i];
        [0, 1, 2].map(|k| f64::from(c[k]) * size[k])
    };
    let vs: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
    let cut = w.vertex([split, 0.0, 0.0]);
    let pairs = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    let mut edges = Vec::new();
    for (k, &(a, z)) in pairs.iter().enumerate() {
        let (p, q) = (corner(a), corner(z));
        let pts: Vec<u64> = (0..4)
            .map(|j| {
                let t = f64::from(j) / 3.0;
                let up = if k == 0 { lift } else { 0.0 };
                w.pt([0, 1, 2].map(|i| p[i] + t * (q[i] - p[i]) + if i == 2 { up } else { 0.0 }))
            })
            .collect();
        let c = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,{}),.PIECEWISE_BEZIER_KNOTS.)",
            list(&pts),
            real(span)
        ));
        if k == 0 {
            edges.push(w.add(format!("EDGE_CURVE('',#{},#{cut},#{c},.T.)", vs[0])));
            edges.push(w.add(format!("EDGE_CURVE('',#{cut},#{},#{c},.T.)", vs[1])));
        } else {
            edges.push(w.add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", vs[a], vs[z])));
        }
    }
    // Edge k of `pairs` (k > 0) is `edges[k + 1]`; pair 0 is the micro edge then the rest.
    let e = |k: usize| edges[k + 1];
    // Each face's loop as (pair, forward), its outward normal and a point on it; pair 0 is
    // written as its two edges, 12 standing for the rest.
    /// A face: its loop, a point on its plane and its outward normal.
    type Face = (Vec<(usize, bool)>, [f64; 3], [f64; 3]);
    let faces: [Face; 6] = [
        (
            vec![(3, false), (2, false), (1, false), (12, false), (0, false)],
            [0.0; 3],
            [0.0, 0.0, -1.0],
        ),
        (
            vec![(4, true), (5, true), (6, true), (7, true)],
            [0.0, 0.0, 10.0],
            [0.0, 0.0, 1.0],
        ),
        (
            vec![(0, true), (12, true), (9, true), (4, false), (8, false)],
            [0.0; 3],
            [0.0, -1.0, 0.0],
        ),
        (
            vec![(1, true), (10, true), (5, false), (9, false)],
            [20.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        (
            vec![(2, true), (11, true), (6, false), (10, false)],
            [20.0, 30.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
        (
            vec![(3, true), (8, true), (7, false), (11, false)],
            [0.0, 30.0, 0.0],
            [-1.0, 0.0, 0.0],
        ),
    ];
    let mut ids = Vec::new();
    for (lp, o, n) in faces {
        let oes: Vec<u64> = lp
            .iter()
            .map(|&(k, fwd)| {
                let edge = match k {
                    0 => edges[0],
                    12 => edges[1],
                    k => e(k),
                };
                w.oe(edge, fwd)
            })
            .collect();
        let bound = w.bound(&oes, true, true);
        let x = if n[0] == 0.0 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let plane = w.plane(o, n, x);
        ids.push(w.face(&[bound], plane, true));
    }
    let shell = closed_shell(&mut w, &ids);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    w.file_in(&[solid], 1e-6, false)
}

/// The pin's `a_micro_edge_on_a_bezier_with_a_tiny_knot_span_reads_as_the_block`
/// (`topology::resolvable`): a micro edge cut from the start of a straight cubic Bezier whose
/// knots span 1.02e-7 (Siemens NX writes both) lies on [0, 6.5e-15] of the file's parameter
/// for 1.283e-6 mm. The pin rescales such a curve's knots, since its kernel cannot tell knots
/// 1e-12 apart; scx keeps the file's parameter (a float tells such knots apart at any scale).
/// With the 1.26e-3 mm micro edge the block is the closed 6000 mm^3 block with no findings on
/// either span, each edge on the file's knots over a non-empty interval.
///
/// The 1.283e-6 mm micro edge is shorter than the default document's resolution zone (1e-5
/// mm, which the allowance never goes below, above the file's 1e-6): it is no edge there, so
/// it is collapsed on import (PF1121, 12-05 ruling) and the block reads with 12 edges and 8
/// vertices, the split vertex made one with the corner 1.283e-6 mm from it, noted. In a
/// document as fine as the file (resolution 1e-6 mm) it is kept, as the pin keeps it: 13
/// edges and 9 vertices. The knot span plays no part in it.
#[test]
fn a_micro_edge_on_a_bezier_with_a_tiny_knot_span_reads_as_the_block() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    for span in [20.0, 1.020781457822e-7] {
        let case = format!("knots (0, {span}), micro edge 1.283e-6 mm");
        let b = built(&bezier_block(span, 1.283e-6));
        assert_eq!(counts(&b), [2, 2, 6, 12, 8], "{case}");
        // The block within the micro edge's length: the corner moved by at most 1.283e-6 mm.
        let v = vol(&b);
        assert!(
            (v - 6000.0).abs() <= 1.3e-6 * 30.0 * 10.0,
            "{case}: volume {v}"
        );
        let collapsed = b
            .notes
            .iter()
            .filter(|n| matches!(n, Note::EdgeCollapsed { .. }))
            .count();
        assert_eq!(collapsed, 1, "{case}: {:?}", b.notes);
        let fine = try_built_at(&bezier_block(span, 1.283e-6), 1e-6)
            .unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(counts(&fine), [2, 2, 6, 13, 9], "{case}, resolution 1e-6");
        assert!(fine.findings.list.is_empty(), "{:?}", fine.findings.list);
        assert!((vol(&fine) - 6000.0).abs() <= 1e-9 * 6000.0, "{case}");
        for split in [1.26e-3] {
            let case = format!("knots (0, {span}), micro edge {split} mm");
            let b = built(&bezier_block(span, split));
            assert_eq!(counts(&b), [2, 2, 6, 13, 9], "{case}");
            let v = vol(&b);
            assert!((v - 6000.0).abs() <= 1e-9 * 6000.0, "{case}: volume {v}");
            for edge in b.body.edges() {
                let EdgeShape::Curve {
                    curve: Curve::Nurbs(n),
                    interval,
                    ..
                } = edge.shape()
                else {
                    panic!("{case}: {:?}", edge.shape())
                };
                assert_eq!(
                    n.knots(),
                    &[0.0, 0.0, 0.0, 0.0, span, span, span, span],
                    "{case}"
                );
                assert!(interval.max() > interval.min(), "{case}: {interval:?}");
            }
        }
    }
}

/// [`lifted_bezier_block`] split just farther from its corner than the lift: the micro edge is longer
/// than its gap, by as little as 1e-10, and stays an edge. A record stated any past the gap found would
/// swallow it.
#[test]
fn an_edge_a_hair_longer_than_its_gap_stays() {
    for q in [1e-10, 3e-10, 5e-10, 7e-10, 1e-9, 1e-8] {
        let b = built(&lifted_bezier_block(20.0, 2e-3 + q, 2e-3));
        assert_eq!(counts(&b), [2, 2, 6, 13, 9], "{q}: {:?}", b.notes);
        let gone = |n: &Note| matches!(n, Note::CollapsedWithinAccuracy { .. });
        assert!(!b.notes.iter().any(gone), "{q}: {:?}", b.notes);
    }
}

/// The pin's `a_part_smlibs_check_fails_is_reported_at_import_by_name` and
/// `a_read_without_the_check_keeps_the_part_its_check_fails_as_read` (#17689), row PF2030:
/// [`bezier_block`] split 1 um from its corner, the curve the micro edge and the rest share
/// lifted 2 um off the bottom face. The micro edge's certified gap from that face, 2 um, is
/// the accuracy it records, and at that accuracy a 1 um edge is no edge (a body's finish
/// refuses an edge no longer than its reach): it is collapsed, its split vertex made one
/// with the corner, and noted with the accuracy (`CollapsedWithinAccuracy`). The block
/// reads with 12 edges and 8 vertices, raises reported, no findings. The pin keeps the 13
/// edges at a 2 um tolerance, which its own check fails ("needs repair"), and its heal
/// squeezes the edge. With the lift at 0, or at 0.2 um (under the micro edge's length), the
/// block reads as written: 13 edges, 9 vertices.
#[test]
fn a_micro_edge_lifted_off_its_face_past_its_length_is_collapsed_and_noted() {
    let ex = lifted_bezier_block(20.0, 1e-3, 2e-3);
    let b = built(&ex);
    assert_eq!(counts(&b), [2, 2, 6, 12, 8], "{:?}", b.notes);
    let collapsed: Vec<_> = b
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::CollapsedWithinAccuracy { accuracy, .. } => Some(*accuracy),
            _ => None,
        })
        .collect();
    assert_eq!(collapsed.len(), 1, "{:?}", b.notes);
    assert!(
        (collapsed[0] - 2e-3).abs() <= 1e-9,
        "the micro edge's gap: {collapsed:?}"
    );
    assert!(
        !b.raised.is_empty(),
        "the rest of the lifted edge is raised"
    );
    // The bottom and front faces each lose at most a band 2.3 um wide along the 20 mm edge.
    let v = vol(&b);
    assert!((v - 6000.0).abs() <= 2.3e-3 * 20.0 * 2.0, "volume {v}");
    // As SolidCraft reads it: closing gaps and healing, one body per build.
    let opts = ReadOptions::default().closing_gaps().healing();
    let r = read(&ex, &opts).unwrap();
    let doc = Document::default();
    let mut cx = scx_brep::op::PlainCx::new();
    let healed = scx_step::build_body(&ex, &r.bodies[0], &opts, &mut cx.cx(&doc)).unwrap();
    assert_eq!(counts(&healed), [2, 2, 6, 12, 8]);
    assert!(
        healed.findings.list.is_empty(),
        "{:?}",
        healed.findings.list
    );
    for lift in [0.0, 2e-4] {
        let b = built(&lifted_bezier_block(20.0, 1e-3, lift));
        assert_eq!(counts(&b), [2, 2, 6, 13, 9], "lift {lift}: {:?}", b.notes);
        assert!(
            !b.notes
                .iter()
                .any(|n| matches!(n, Note::CollapsedWithinAccuracy { .. })),
            "lift {lift}: {:?}",
            b.notes
        );
        assert_eq!(
            b.raised.is_empty(),
            lift == 0.0,
            "lift {lift}: {:?}",
            b.raised
        );
    }
}

/// A face whose loop is nothing but edges no longer than the zone (a triangle of sides 3 um
/// under the default 10 um zone) bounds no face at the document's resolution: the edges are
/// collapsed (PF1121) and the face refused with the edge named, never built empty.
#[test]
fn a_loop_of_edges_no_longer_than_the_zone_is_refused() {
    let mut w = W::default();
    let c = [[0.0, 0.0, 0.0], [3e-6, 0.0, 0.0], [0.0, 3e-6, 0.0]];
    let vs: Vec<u64> = c.iter().map(|p| w.vertex(*p)).collect();
    let mut edges = Vec::new();
    for k in 0..3 {
        let n = (k + 1) % 3;
        edges.push(w.line_edge((vs[k], c[k]), (vs[n], c[n]), true));
    }
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let e = try_built(&w.file(&[model])).unwrap_err();
    assert!(
        matches!(e, BuildError::Degenerate { edge } if edges.contains(&edge)),
        "{e:?}"
    );
}

/// The pin's `an_inside_out_outer_shell_is_read_facing_out` (#21738): a closed shell written
/// consistently but facing inward (the outer shell given through an `ORIENTED_CLOSED_SHELL`
/// with orientation `.F.`) is turned outward, and noted: the block builds with its volume
/// (which `volume` refuses for a shell facing in).
#[test]
fn an_inside_out_outer_shell_is_read_facing_out() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let oriented = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.F.)"));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{oriented})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    let v = vol(&s);
    assert!((v - 6000.0).abs() < 1e-9 * 6000.0, "{v}");
    assert!(
        s.notes
            .iter()
            .any(|n| matches!(n, Note::TurnedShell { .. })),
        "{:?}",
        s.notes
    );
}

/// The pin's `plate_with_a_hole_touching_an_edge`: a plate 10 mm deep and 5 mm thick whose
/// side at x = 10 leans out to x = 15 at its bottom, with a through hole of radius 2 about
/// (8, 5). The hole's top rim touches the top face's edge x = 10 at the one point (10, 5, 5),
/// where the rim's vertex is a vertex of that edge too; the leaning side runs clear of the hole
/// below it. The top face is written with the hole as a bound of its own, as a boolean writes
/// it.
fn plate_with_a_hole_touching_an_edge() -> Exchange {
    let mut w = W::default();
    let at = |w: &mut W, p: V| (w.vertex(p), p);
    let [a0, b0, c0, d0] = [
        [0.0, 0.0, 0.0],
        [15.0, 0.0, 0.0],
        [15.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ]
    .map(|p| at(&mut w, p));
    let [a, b, c, d] = [
        [0.0, 0.0, 5.0],
        [10.0, 0.0, 5.0],
        [10.0, 10.0, 5.0],
        [0.0, 10.0, 5.0],
    ]
    .map(|p| at(&mut w, p));
    let (touch, under) = (at(&mut w, [10.0, 5.0, 5.0]), at(&mut w, [10.0, 5.0, 0.0]));
    let line = |w: &mut W, p: (u64, V), q: (u64, V)| w.line_edge(p, q, true);
    let bottom = [
        line(&mut w, a0, b0),
        line(&mut w, b0, c0),
        line(&mut w, c0, d0),
        line(&mut w, d0, a0),
    ];
    let top = [
        line(&mut w, a, b),
        line(&mut w, b, touch),
        line(&mut w, touch, c),
        line(&mut w, c, d),
        line(&mut w, d, a),
    ];
    let up = [
        line(&mut w, a0, a),
        line(&mut w, b0, b),
        line(&mut w, c0, c),
        line(&mut w, d0, d),
    ];
    let rim = |w: &mut W, v: u64, h: f64| {
        let k = w.circle([8.0, 5.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.0);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let rims = [rim(&mut w, under.0, 0.0), rim(&mut w, touch.0, 5.0)];
    let seam = line(&mut w, under, touch);
    let axis = w.axis([8.0, 5.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},2.)"));
    let wall = side(
        &mut w,
        &Cyl {
            circles: rims,
            seam,
            surface,
        },
        false,
    );
    // Each face's outer bound counter-clockwise about its outward normal, then its hole.
    let face = |w: &mut W, uses: &[(u64, bool)], hole: Option<(u64, bool)>, o: V, z: V, x: V| {
        let oes: Vec<u64> = uses.iter().map(|&(e, forward)| w.oe(e, forward)).collect();
        let mut bounds = vec![w.bound(&oes, false, true)];
        if let Some((e, forward)) = hole {
            let oe = w.oe(e, forward);
            bounds.push(w.bound(&[oe], false, true));
        }
        let plane = w.plane(o, z, x);
        w.face(&bounds, plane, true)
    };
    let lean = 0.5_f64.sqrt();
    let faces = [
        face(
            &mut w,
            &[
                (top[0], true),
                (top[1], true),
                (top[2], true),
                (top[3], true),
                (top[4], true),
            ],
            Some((rims[1], false)),
            a.1,
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (bottom[3], false),
                (bottom[2], false),
                (bottom[1], false),
                (bottom[0], false),
            ],
            Some((rims[0], true)),
            a0.1,
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (bottom[0], true),
                (up[1], true),
                (top[0], false),
                (up[0], false),
            ],
            None,
            a0.1,
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (up[3], true),
                (top[3], false),
                (up[2], false),
                (bottom[2], true),
            ],
            None,
            d0.1,
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (up[0], true),
                (top[4], false),
                (up[3], false),
                (bottom[3], true),
            ],
            None,
            a0.1,
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (bottom[1], true),
                (up[2], true),
                (top[2], false),
                (top[1], false),
                (up[1], false),
            ],
            None,
            b0.1,
            [lean, 0.0, lean],
            [0.0, 1.0, 0.0],
        ),
        wall,
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
    w.file(&[solid])
}

/// The pin's `a_hole_that_touches_its_faces_outer_edge_at_one_vertex_is_in_the_outer_loop`
/// (solidcraft#19165, a part from OpenCascade's booleans): the plate whose hole's top rim
/// touches the top face's outer edge at one vertex builds as the closed solid it is written
/// as, with no findings: its faces, edges and vertices, and its volume, the leaning prism less
/// the hole, 10 x (10 + 15) / 2 x 5 - pi 2^2 x 5.
#[test]
fn a_hole_that_touches_its_faces_outer_edge_at_one_vertex_is_in_the_outer_loop() {
    let s = built(&plate_with_a_hole_touching_an_edge());
    assert_eq!(s.kind, SolidOrSheet::Solid);
    let [regions, shells, faces, edges, vertices] = counts(&s);
    assert_eq!([regions, shells, faces, edges, vertices], [2, 2, 7, 16, 10]);
    let want = 625.0 - 20.0 * PI;
    let v = vol(&s);
    assert!((v - want).abs() < 1e-8 * want, "{v} against {want}");
}

/// The pin's `a_strip_whose_end_is_one_vertex_within_its_tolerance_reads`. A bilinear strip
/// 10 x 0.03 has its far end closed by one vertex halfway across, with no edge there, as an
/// exporter wrote face #563729 of the Pro Shop file. Its two long sides' lines end 0.015 mm
/// from that vertex, outside the file's 0.01 mm uncertainty. The run across the strip's end
/// lies within the vertex's reach, so the face reads as one sheet with three edges. With its
/// far end bowed 5 mm up between its sides, it is refused.
#[test]
fn a_strip_whose_end_is_one_vertex_within_its_tolerance_reads() {
    for (bow, reads) in [(0.0, true), (5.0, false)] {
        let mut w = W::default();
        let (a0, b0, end) = ([0.0, 0.0, 0.0], [0.0, 0.03, 0.0], [10.0, 0.015, 0.0]);
        let (va, vb, vend) = (w.vertex(a0), w.vertex(b0), w.vertex(end));
        let side = |w: &mut W, (v, p): (u64, V)| {
            let (o, d) = (w.pt(p), w.dir([1.0, 0.0, 0.0]));
            let vector = w.add(format!("VECTOR('',#{d},1.)"));
            let line = w.add(format!("LINE('',#{o},#{vector})"));
            w.add(format!("EDGE_CURVE('',#{v},#{vend},#{line},.T.)"))
        };
        let (sa, sb) = (side(&mut w, (va, a0)), side(&mut w, (vb, b0)));
        let across = w.line_edge((va, a0), (vb, b0), true);
        let net: Vec<String> = [0.0, 10.0]
            .iter()
            .map(|&x| {
                let mid = if x > 0.0 { bow } else { 0.0 };
                let row: Vec<String> = [[0.0, 0.0], [0.015, mid], [0.03, 0.0]]
                    .iter()
                    .map(|&[y, z]| format!("#{}", w.pt([x, y, z])))
                    .collect();
                format!("({})", row.join(","))
            })
            .collect();
        let surface = w.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,2,({}),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(3,3),\
             (0.,1.),(0.,1.),.UNSPECIFIED.)",
            net.join(",")
        ));
        let uses = [w.oe(sb, true), w.oe(sa, false), w.oe(across, true)];
        let bound = w.bound(&uses, true, true);
        let face = w.face(&[bound], surface, false);
        let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('strip',(#{open}))"));
        let got = try_built(&w.file_in(&[model], 0.01, false));
        match got {
            Ok(s) if reads => assert_eq!(counts(&s), [1, 1, 1, 3, 3], "{:?}", s.notes),
            Err(_) if !reads => {}
            other => panic!("bow {bow}: {:?}", other.map(|s| counts(&s))),
        }
    }
}

/// The end points of each edge of `s`'s body with a curve, in its interval's order.
fn edge_ends(s: &Built) -> Vec<[scx_num::vector3d::Point3; 2]> {
    s.body
        .edges()
        .filter_map(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                Some([curve.point(interval.min()), curve.point(interval.max())])
            }
            _ => None,
        })
        .collect()
}

/// An edge from vertex `va` counter-clockwise about +z to vertex `vb` on the circle of
/// radius `r` round the z axis at height `z`.
fn arc_about_z(w: &mut W, (va, vb): (u64, u64), r: f64, z: f64) -> u64 {
    let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
    w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k},.T.)"))
}

/// Pin `a_band_narrower_than_its_tolerance_at_a_vertex_gets_its_seam_where_it_is_wider`
/// (`band_seam`'s `long` rule): a countersink's 45 degree cone between a full circle at its
/// rim (z = 1) and a loop that comes up to z = 0.95 below the rim's only vertex (from -60 to
/// 60 degrees) and drops to z = 0.5 elsewhere, in a file of 0.1 mm uncertainty. A seam from
/// the rim's vertex straight down would be 0.07 mm long, under the allowance; scx's seam goes
/// through a vertex of the low loop at -60 or 60 degrees only where the band is wide, so the
/// seam stands where the band is 0.45 mm high. Truth: the cone's area over each stretch,
/// `sqrt 2 * angle * integral of (1 + z) dz` from the loop's height to the rim.
#[test]
fn a_band_narrower_than_its_tolerance_at_a_vertex_gets_its_seam_where_it_is_wider() {
    for same_sense in [false, true] {
        let mut w = W::default();
        let r = |z: f64| 1.0 + z;
        let at = |z: f64, angle: f64| [r(z) * fmath::cos(angle), r(z) * fmath::sin(angle), z];
        let (lo, hi, rim) = (0.5, 0.95, 1.0);
        let t = PI / 3.0;
        let v_rim = w.vertex(at(rim, 0.0));
        let rim_edge = arc_about_z(&mut w, (v_rim, v_rim), r(rim), rim);
        let (p_hi0, p_hi1, p_lo1, p_lo0) = (at(hi, -t), at(hi, t), at(lo, t), at(lo, -t));
        let (h0, h1, l1, l0) = (
            w.vertex(p_hi0),
            w.vertex(p_hi1),
            w.vertex(p_lo1),
            w.vertex(p_lo0),
        );
        let high = arc_about_z(&mut w, (h0, h1), r(hi), hi);
        let down = w.line_edge((h1, p_hi1), (l1, p_lo1), true);
        let low = arc_about_z(&mut w, (l1, l0), r(lo), lo);
        let up = w.line_edge((l0, p_lo0), (h0, p_hi0), true);
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let cone = w.add(format!("CONICAL_SURFACE('',#{a},1.,{})", real(PI / 4.0)));
        let below: Vec<u64> = [high, down, low, up]
            .iter()
            .map(|&e| w.oe(e, same_sense))
            .collect();
        let below: Vec<u64> = if same_sense {
            below
        } else {
            below.into_iter().rev().collect()
        };
        let ob = w.bound(&below, true, true);
        let o = w.oe(rim_edge, !same_sense);
        let rb = w.bound(&[o], false, true);
        let face = w.face(&[ob, rb], cone, same_sense);
        let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!(
            "SHELL_BASED_SURFACE_MODEL('countersink',(#{open}))"
        ));
        let s = built(&w.file_in(&[model], 0.1, false));
        assert_eq!(s.kind, SolidOrSheet::Sheet);
        let rise = |z: f64| 1.5 - (z + 0.5 * z * z);
        let want = 2.0_f64.sqrt() * (2.0 * t * rise(hi) + (TAU - 2.0 * t) * rise(lo));
        near(sheet_area(&s), want);
        // The seam: the edge from the low loop's height to the rim's, clear of the high
        // stretch's angles.
        let seams: Vec<_> = edge_ends(&s)
            .into_iter()
            .filter(|[a, b]| (a.z - b.z).abs() > 0.475)
            .collect();
        let [[a, b]] = seams[..] else {
            panic!("same_sense {same_sense}: {seams:?}")
        };
        for p in [a, b] {
            assert!(
                fmath::atan2(p.y, p.x).abs() >= t - 1e-9,
                "same_sense {same_sense}: seam at {a:?} {b:?}"
            );
        }
    }
}

/// Pin `a_seam_to_a_rim_a_little_off_its_cylinder_is_no_farther_off_than_the_rim`
/// (`seam_edge`'s check, as far off as its ends): a cylinder band of radius 10 between a rim
/// on it and one the file has 0.2 um outside it, in a file of 0.01 um uncertainty, their
/// vertices half a turn apart. The seam from the lower vertex up its ruling ends on the upper
/// rim, 0.2 um off the cylinder; it is built, its gap covered. Truth: `2 pi r h`.
#[test]
fn a_seam_to_a_rim_a_little_off_its_cylinder_is_no_farther_off_than_the_rim() {
    let mut w = W::default();
    let (r, off) = (10.0, 2e-4);
    let v_low = w.vertex([r, 0.0, 0.0]);
    let low = arc_about_z(&mut w, (v_low, v_low), r, 0.0);
    let v_high = w.vertex([-(r + off), 0.0, 5.0]);
    let k = w.circle([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], r + off);
    let high = w.add(format!("EDGE_CURVE('',#{v_high},#{v_high},#{k},.T.)"));
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let (x, y) = (w.oe(low, true), w.oe(high, false));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let face = w.face(&[bx, by], cylinder, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('band',(#{open}))"));
    let s = try_built(&w.file_in(&[model], 1e-5, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    let seams: Vec<_> = edge_ends(&s)
        .into_iter()
        .filter(|[a, b]| (a.z - b.z).abs() > 4.0)
        .collect();
    assert_eq!(seams.len(), 1, "{seams:?}");
    let want = TAU * r * 5.0;
    let got = sheet_area(&s);
    assert!((got - want).abs() < 1e-5 * want, "{got} against {want}");
}

/// Pin `a_band_whose_vertices_line_up_across_a_hole_gets_its_seam_clear_of_it`: a spherical
/// band (radius 5) between a circle at its foot (z = 0) and one round its top (z = 4), both
/// with their vertex at angle 0, and a window straddling that angle between them (from 10
/// degrees west to 10 east, latitudes 20 to 40, two parallels and two meridians). The meridian
/// through both vertices crosses the window; the seam goes where no other loop reaches, both
/// rims split there. Truth: the zone's `2 pi R h` less the window's `R^2 dlon (sin n - sin s)`.
#[test]
fn a_band_whose_vertices_line_up_across_a_hole_gets_its_seam_clear_of_it() {
    let radius: f64 = 5.0;
    let ring = |w: &mut W, z: f64| {
        let r = (radius * radius - z * z).sqrt();
        let v = w.vertex([r, 0.0, z]);
        let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let mut w = W::default();
    let (foot, top) = (ring(&mut w, 0.0), ring(&mut w, 4.0));
    let (west, east, south, north) = (-PI / 18.0, PI / 18.0, PI / 9.0, 2.0 * PI / 9.0);
    let on = |lat: f64, lon: f64| {
        [
            radius * fmath::cos(lat) * fmath::cos(lon),
            radius * fmath::cos(lat) * fmath::sin(lon),
            radius * fmath::sin(lat),
        ]
    };
    let (sw, se, ne, nw) = (
        w.vertex(on(south, west)),
        w.vertex(on(south, east)),
        w.vertex(on(north, east)),
        w.vertex(on(north, west)),
    );
    let s_edge = arc_about_z(
        &mut w,
        (sw, se),
        radius * fmath::cos(south),
        radius * fmath::sin(south),
    );
    let n_edge = arc_about_z(
        &mut w,
        (nw, ne),
        radius * fmath::cos(north),
        radius * fmath::sin(north),
    );
    let meridian = |w: &mut W, lon: f64, (a, b): (u64, u64)| {
        let k = w.circle(
            [0.0; 3],
            [fmath::sin(lon), -fmath::cos(lon), 0.0],
            [fmath::cos(lon), fmath::sin(lon), 0.0],
            radius,
        );
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{k},.T.)"))
    };
    let (w_edge, e_edge) = (
        meridian(&mut w, west, (sw, nw)),
        meridian(&mut w, east, (se, ne)),
    );
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},{})", real(radius)));
    let (f, t) = (w.oe(foot, true), w.oe(top, false));
    let hole = [
        (w_edge, true),
        (n_edge, true),
        (e_edge, false),
        (s_edge, false),
    ]
    .map(|(e, o)| w.oe(e, o));
    let bounds = [
        w.bound(&[f], true, true),
        w.bound(&[t], false, true),
        w.bound(&hole, false, true),
    ];
    let face = w.face(&bounds, sphere, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('dome',(#{open}))"));
    let s = built(&w.file(&[model]));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    let want = TAU * radius * 4.0
        - radius * radius * (east - west) * (fmath::sin(north) - fmath::sin(south));
    near(sheet_area(&s), want);
    let seams: Vec<_> = edge_ends(&s)
        .into_iter()
        .filter(|[a, b]| {
            (a.z.abs() < 1e-9 && (b.z - 4.0).abs() < 1e-9)
                || (b.z.abs() < 1e-9 && (a.z - 4.0).abs() < 1e-9)
        })
        .collect();
    let [[a, b]] = seams[..] else {
        panic!("{seams:?}")
    };
    let foot_end = if a.z.abs() < 1e-9 { a } else { b };
    let angle = fmath::atan2(foot_end.y, foot_end.x);
    assert!(
        angle.abs() > east,
        "the seam at {angle} rad crosses the hole"
    );
}

/// Pin `a_cone_to_its_tip_whose_edge_turns_back_gets_its_seam_where_the_edge_passes_once`
/// (`once_start`): a drill point's cone to its tip whose edge turns back partway round (a
/// second drill point and a flat cutting it). The loop goes once round, but over 350 to 360
/// degrees it runs forward along the rim, back a ring nearer the tip and forward again a ring
/// nearer still, joined by rulings. A seam at a vertex among those angles leaves the loop more
/// than a turn wide; the seam to the tip starts where the loop passes only once, the rim split
/// there.
#[test]
fn a_cone_to_its_tip_whose_edge_turns_back_gets_its_seam_where_the_edge_passes_once() {
    let (deg, apex) = (PI / 180.0, -2.5);
    // The cone r = 2.5 + z about +z, its tip at z = -2.5.
    let at = |z: f64, a: f64| [(2.5 + z) * fmath::cos(a), (2.5 + z) * fmath::sin(a), z];
    let mut w = W::default();
    let corners = [
        (0.0, 20.0),
        (0.0, 0.0),
        (-0.5, 0.0),
        (-0.5, -10.0),
        (-1.0, -10.0),
        (-1.0, 20.0),
    ]
    .map(|(z, a)| (z, a * deg));
    let [a, b, c, d, e, f] = corners.map(|(z, t)| (w.vertex(at(z, t)), at(z, t)));
    // The arcs, each running +u: the rim from 20 degrees round to 360, the rings from -10.
    let rim = arc_about_z(&mut w, (a.0, b.0), 2.5, 0.0);
    let near_ring = arc_about_z(&mut w, (d.0, c.0), 2.0, -0.5);
    let nearer = arc_about_z(&mut w, (e.0, f.0), 1.5, -1.0);
    let (af, ed, cb) = (
        w.line_edge(a, f, true),
        w.line_edge(e, d, true),
        w.line_edge(c, b, true),
    );
    // The face lies between the loop and the tip: the loop runs -u overall, written from a
    // vertex where it turns back (-10 degrees on the near ring).
    let uses = [
        (near_ring, true),
        (cb, true),
        (rim, false),
        (af, true),
        (nearer, false),
        (ed, true),
    ]
    .map(|(x, o)| w.oe(x, o));
    let outer = w.bound(&uses, true, true);
    let tip = w.vertex([0.0, 0.0, apex]);
    let tip_loop = w.add(format!("VERTEX_LOOP('',#{tip})"));
    let tip_bound = w.add(format!("FACE_BOUND('',#{tip_loop},.T.)"));
    let axis = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cone = w.add(format!(
        "CONICAL_SURFACE('',#{axis},2.5,{})",
        real(PI / 4.0)
    ));
    let face = w.face(&[outer, tip_bound], cone, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!(
        "SHELL_BASED_SURFACE_MODEL('drill point',(#{open}))"
    ));
    let s = built(&w.file(&[model]));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    // The seam: the edge to the tip, from the rim where only it passes (20 to 350 degrees).
    let seam = edge_ends(&s).into_iter().find(|[p, q]| {
        let tip_at =
            |x: &scx_num::vector3d::Point3| fmath::hypot(x.x, x.y).max((x.z - apex).abs()) < 1e-9;
        (tip_at(p) && q.z.abs() < 1e-9) || (tip_at(q) && p.z.abs() < 1e-9)
    });
    let [p, q] = seam.unwrap_or_else(|| panic!("no seam from the rim to the tip"));
    let foot = if p.z.abs() < 1e-9 { p } else { q };
    let angle = fmath::atan2(foot.y, foot.x).rem_euclid(TAU);
    assert!(
        angle > 20.0 * deg && angle < 350.0 * deg,
        "the seam at {angle} rad starts where the edge turns back"
    );
}

/// Pin `rising_quarters`: a rational quadratic spline on the cylinder of radius `r` about the
/// z axis, from angle `from` at height `z` counterclockwise, a quarter turn and `rise` up for
/// each of its `pieces`: seen along the axis each piece is an exact quarter circle (weights 1,
/// cos 45 degrees, 1), its control points' heights evenly spaced, so the area under it is that
/// under a straight helix. The curve and its two ends.
fn rising_quarters(
    w: &mut W,
    r: f64,
    from: f64,
    z: f64,
    rise: f64,
    pieces: usize,
) -> (u64, [V; 2]) {
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, SQRT_2};
    let at = |i: usize| {
        let (angle, radius) = (
            from + i as f64 * FRAC_PI_4,
            if i.is_multiple_of(2) { r } else { r * SQRT_2 },
        );
        [
            radius * fmath::cos(angle),
            radius * fmath::sin(angle),
            z + 0.5 * rise * i as f64,
        ]
    };
    let points: Vec<u64> = (0..=2 * pieces).map(|i| w.pt(at(i))).collect();
    let weights: Vec<String> = (0..points.len())
        .map(|i| {
            real(if i.is_multiple_of(2) {
                1.0
            } else {
                FRAC_1_SQRT_2
            })
        })
        .collect();
    let mults: Vec<&str> = (0..=pieces)
        .map(|i| if i == 0 || i == pieces { "3" } else { "2" })
        .collect();
    let knots: Vec<String> = (0..=pieces).map(|i| real(i as f64)).collect();
    let curve = w.add(format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS(({}),({}),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
        list(&points),
        mults.join(","),
        knots.join(","),
        weights.join(",")
    ));
    (curve, [at(0), at(2 * pieces)])
}

/// Pin `a_seam_that_ends_beside_a_joint_of_a_helixs_pieces_is_not_taken_to_meet_the_next_piece`
/// (`wound_band_seam`): a thread's crest in a bore, one cylinder face (radius 5) from a circle
/// at z = 0 up to a rim at z = 8, less the thread's groove, 1 high, which starts at a wall from
/// z = 2 to 3 and winds a turn and a half up (4 a turn) to run out through the rim. The seam
/// can start from the circle's vertex alone, at 0 degrees, and meets the lower helix half a
/// turn up it, near z = 4, where two of its pieces join. With that joint 0.001 rad either side
/// of 0 degrees, the piece across the joint comes within the tolerance of the ruling without
/// crossing it: it is the helix going on from the seam's end, not a second meeting. Truth: the
/// face's area, 5 (2 pi 8 - 5 pi / 2 - pi / 4) = 66.25 pi.
#[test]
fn a_seam_that_ends_beside_a_joint_of_a_helixs_pieces_is_not_taken_to_meet_the_next_piece() {
    let (r, top) = (5.0, 8.0);
    for off in [-1e-3, 1e-3] {
        let mut w = W::default();
        let start = [r, 0.0, 0.0];
        let v = w.vertex(start);
        let circle = arc_about_z(&mut w, (v, v), r, 0.0);
        let (low_curve, [low_foot, low_top]) = rising_quarters(&mut w, r, PI + off, 2.0, 1.0, 6);
        let (high_curve, [high_foot, high_top]) = rising_quarters(&mut w, r, PI + off, 3.0, 1.0, 5);
        let (lf, hf, lt, ht) = (
            w.vertex(low_foot),
            w.vertex(high_foot),
            w.vertex(low_top),
            w.vertex(high_top),
        );
        let low = w.add(format!("EDGE_CURVE('',#{lf},#{lt},#{low_curve},.T.)"));
        let high = w.add(format!("EDGE_CURVE('',#{hf},#{ht},#{high_curve},.T.)"));
        let wall = w.line_edge((lf, low_foot), (hf, high_foot), true);
        let rim = arc_about_z(&mut w, (lt, ht), r, top);
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
        let below = w.oe(circle, true);
        let above =
            [(rim, false), (low, false), (wall, true), (high, true)].map(|(e, o)| w.oe(e, o));
        let bounds = [w.bound(&[below], true, true), w.bound(&above, false, true)];
        let face = w.face(&bounds, cylinder, true);
        let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('crest',(#{open}))"));
        let s = built(&w.file_in(&[model], 0.01, false));
        assert_eq!(s.kind, SolidOrSheet::Sheet, "off {off}");
        assert_eq!(s.body.faces().len(), 1, "off {off}");
        // The seam: up the ruling from the circle's vertex to the lower helix, at 4 - off / 2.
        let seam = edge_ends(&s).into_iter().find_map(|[p, q]| {
            let at_start =
                |x: &scx_num::vector3d::Point3| fmath::hypot(x.x - r, x.y).max(x.z.abs()) < 1e-9;
            if at_start(&p) && q.z > 1.0 {
                Some(q)
            } else if at_start(&q) && p.z > 1.0 {
                Some(p)
            } else {
                None
            }
        });
        let end = seam.unwrap_or_else(|| panic!("off {off}: no seam from the circle's vertex"));
        let want = 4.0 - 0.5 * off;
        assert!(
            fmath::hypot(end.x - r, end.y).max((end.z - want).abs()) < 1e-5,
            "off {off}: the seam ends at {end:?}"
        );
        let area = 66.25 * PI;
        let got = sheet_area(&s);
        assert!(
            (got - area).abs() < 1e-3 * area,
            "off {off}: area {got} for {area}"
        );
    }
}

/// Pin `seat_torus_seams`: a whole torus (radii 10 and 2) as one face bounded by its two
/// seams, written away from where the torus starts: the circle round the axis at tube angle
/// 0.7 rad and the circle round the tube at longitude 1 rad, from their shared vertex. The
/// face is the whole torus, as with seams at its start. Truth: the volume, 2 pi^2 R r^2.
#[test]
fn a_torus_bounded_by_seams_off_its_start_is_the_whole_torus() {
    let (big, small, u0, w0) = (10.0, 2.0, 1.0, 0.7);
    let mut w = W::default();
    let radial = [fmath::cos(u0), fmath::sin(u0), 0.0];
    let along = [-fmath::sin(u0), fmath::cos(u0), 0.0];
    let scale = |a: V, k: f64| [a[0] * k, a[1] * k, a[2] * k];
    let add = |a: V, b: V| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let (cw, sw) = (fmath::cos(w0), fmath::sin(w0));
    let p = add(scale(radial, big + small * cw), [0.0, 0.0, small * sw]);
    let v = w.vertex(p);
    let ring = w.circle(
        [0.0, 0.0, small * sw],
        [0.0, 0.0, 1.0],
        radial,
        big + small * cw,
    );
    let tube = w.circle(
        scale(radial, big),
        neg(along),
        add(scale(radial, cw), [0.0, 0.0, sw]),
        small,
    );
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{ring},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{tube},.T.)"));
    let uses = [
        w.oe(eu, true),
        w.oe(ev, true),
        w.oe(eu, false),
        w.oe(ev, false),
    ];
    let bound = w.bound(&uses, true, true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!(
        "TOROIDAL_SURFACE('',#{a},{},{})",
        real(big),
        real(small)
    ));
    let face = w.face(&[bound], torus, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    near(vol(&s), 2.0 * PI * PI * big * small * small);
}

/// A strip of the cylinder of radius `radius` between two helices of `pieces` quarter turns,
/// `gap` apart in height, starting at angle `from`, closed by two line edges: an open shell of
/// one face, in a file of uncertainty `uncertainty` mm.
fn wound_strip(
    radius: f64,
    from: f64,
    gap: f64,
    rise: f64,
    pieces: usize,
    uncertainty: f64,
) -> Exchange {
    let mut w = W::default();
    let (low_curve, [low_start, low_end]) =
        rising_quarters(&mut w, radius, from, 0.0, rise, pieces);
    let (high_curve, [high_start, high_end]) =
        rising_quarters(&mut w, radius, from, gap, rise, pieces);
    let (ls, le, hs, he) = (
        w.vertex(low_start),
        w.vertex(low_end),
        w.vertex(high_start),
        w.vertex(high_end),
    );
    let low = w.add(format!("EDGE_CURVE('',#{ls},#{le},#{low_curve},.T.)"));
    let high = w.add(format!("EDGE_CURVE('',#{hs},#{he},#{high_curve},.T.)"));
    let start = w.line_edge((ls, low_start), (hs, high_start), true);
    let end = w.line_edge((le, low_end), (he, high_end), true);
    let axis = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(radius)));
    let uses = [(low, true), (end, true), (high, false), (start, false)].map(|(e, f)| w.oe(e, f));
    let bound = w.bound(&uses, true, true);
    let face = w.face(&[bound], cylinder, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!(
        "SHELL_BASED_SURFACE_MODEL('wound strip',(#{shell}))"
    ));
    w.file_in(&[model], uncertainty, false)
}

/// The pin's `a_cylinder_face_that_winds_150_turns_is_read`: a strip between two helices of
/// 150 turns (600 rational quarters), 1 mm apart, under a 1e-5 mm uncertainty. The pin refused
/// it at 64 turns, past the turns its form took, and then for its pieces; scx builds the face
/// on the cylinder itself, and the body check follows each helix's pcurve however many turns
/// it makes (PF1132), so it is one face of the strip's area: the gap times the helix unrolled.
#[test]
fn a_cylinder_face_that_winds_150_turns_is_read() {
    let s = built(&wound_strip(8.0, 0.0, 1.0, 5.0 / 4.0, 600, 1e-5));
    assert_eq!(s.findings.class, scx_check::Class::Sheet);
    assert_eq!(counts(&s)[2..], [1, 4, 4]);
    near(sheet_area(&s), 600.0 * PI / 2.0 * 8.0);
}

/// The pin's `a_cylinder_face_that_winds_is_written_as_its_cylinder` (its read half): a strip
/// ten quarters long, started at each quarter line, is one face on its cylinder of the file's
/// radius, not on a spline (the pin keeps the face on a winding form and writes it back as the
/// cylinder; scx holds the cylinder throughout, so the write is the cylinder's own).
#[test]
fn a_cylinder_face_that_winds_is_its_cylinder() {
    for from in [0.0, PI / 2.0, PI, 1.5 * PI] {
        let s = built(&wound_strip(3.0, from, 0.5, 0.25, 10, 1e-7));
        let faces: Vec<_> = s.body.faces().collect();
        let [face] = faces.as_slice() else {
            panic!("from {from}: {} faces", faces.len())
        };
        match face.surface() {
            scx_surface::Surface::Cylinder(c) => {
                assert!(
                    (c.radius().mm() - 3.0).abs() <= 16.0 * f64::EPSILON * 3.0,
                    "from {from}"
                )
            }
            other => panic!("from {from}: {other:?}"),
        }
        near(sheet_area(&s), 0.5 * 10.0 * PI / 2.0 * 3.0);
    }
}

/// The pin's `cancelling_step_import_interrupts_the_shell_volume_check`: a build whose stop
/// is set is cancelled (the shell volume sign, the last step, polls it too), not finished on
/// a guess, and the same file builds whole once the stop is clear.
#[test]
fn cancelling_step_import_interrupts_the_shell_volume_check() {
    use scx_num::error::ErrorKind;
    let ex = cube(BoxStyle::default());
    let r = read(&ex, &ReadOptions::default()).unwrap();
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let e = build(&ex, &r.bodies[0], &mut cx)
        .map(|b| counts(&b))
        .expect_err("a set stop cancels the build");
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e} ({})", e.name());
    // The pin's `read.unwrap_err() == "STEP import cancelled"`: the build's own cause, not a
    // step's.
    assert!(matches!(e, BuildError::Cancelled), "{e} ({})", e.name());
    assert_eq!(e.to_string(), "STEP import cancelled");
    // Closing gaps does not build a stopped body again, and the import starts no body.
    let e = scx_step::build_closing_gaps(&ex, &r.bodies[0], &mut cx)
        .map(|b| counts(&b))
        .expect_err("a set stop cancels the closing build");
    assert!(matches!(e, BuildError::Cancelled), "{e} ({})", e.name());
    for opts in [
        ReadOptions::default(),
        ReadOptions::default()
            .closing_gaps()
            .keeping_refused_as_surfaces(),
    ] {
        let i = import(&ex, &opts, &mut cx).expect("the read needs no build");
        assert!(i.built.is_empty());
        assert_eq!(i.unbuilt.len(), 1);
        assert!(
            i.unbuilt
                .iter()
                .all(|u| matches!(u.why, BuildError::Cancelled)),
            "{:?}",
            i.unbuilt
        );
    }
    assert_eq!(counts(&built(&ex)), [2, 2, 6, 12, 8]);
}

/// The pin's `a_disc_with_a_flat_has_the_tight_box_of_the_disc_not_its_cylinder`: a disc of
/// radius 30 from z = -5 to 20 with a flat at y = 19.719, its wall the part of the cylinder
/// from the flat round through -y. Its tight box reaches y = 19.719 at the flat, not the
/// cylinder's 30. The pin holds it to the file's 1e-7 mm; scx's box is grown by the
/// document's resolution (1e-5 mm), so it is held to that plus the file's uncertainty.
#[test]
fn a_disc_with_a_flat_has_the_tight_box_of_the_disc_not_its_cylinder() {
    let (r, c, z) = (30.0_f64, 19.719, [-5.0, 20.0]);
    let x = (r * r - c * c).sqrt();
    let mut w = W::default();
    // a: the flat's corner at +x, b: at -x; 0 bottom, 1 top.
    let (a0, b0, a1, b1) = ([x, c, z[0]], [-x, c, z[0]], [x, c, z[1]], [-x, c, z[1]]);
    let (va0, vb0, va1, vb1) = (w.vertex(a0), w.vertex(b0), w.vertex(a1), w.vertex(b1));
    // The arcs run counterclockwise about +z from b to a, through -y.
    let arc = |w: &mut W, (vb, va): (u64, u64), h: f64| {
        let k = w.circle([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{vb},#{va},#{k},.T.)"))
    };
    let arc0 = arc(&mut w, (vb0, va0), z[0]);
    let arc1 = arc(&mut w, (vb1, va1), z[1]);
    let flat0 = w.line_edge((va0, a0), (vb0, b0), true);
    let flat1 = w.line_edge((va1, a1), (vb1, b1), true);
    let up_a = w.line_edge((va0, a0), (va1, a1), true);
    let up_b = w.line_edge((vb0, b0), (vb1, b1), true);
    // Each loop runs counterclockwise about its face's outward normal.
    let uses = [w.oe(flat0, false), w.oe(arc0, false)];
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([0.0, 0.0, z[0]], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bound], plane, true);
    let uses = [w.oe(arc1, true), w.oe(flat1, true)];
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([0.0, 0.0, z[1]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[bound], plane, true);
    let uses = [
        w.oe(flat0, true),
        w.oe(up_b, true),
        w.oe(flat1, false),
        w.oe(up_a, false),
    ];
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([0.0, c, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let flat = w.face(&[bound], plane, true);
    let uses = [
        w.oe(arc0, true),
        w.oe(up_a, true),
        w.oe(arc1, false),
        w.oe(up_b, false),
    ];
    let bound = w.bound(&uses, true, true);
    let axis = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(r)));
    let wall = w.face(&[bound], cyl, true);
    let shell = closed_shell(&mut w, &[bottom, top, flat, wall]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('disc',#{shell})"));
    let b = built(&w.file(&[solid]));
    assert_eq!(counts(&b), [2, 2, 4, 6, 4]);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bx = scx_bodyq::tight_body_box(&b.body, &mut cx).unwrap();
    let (lo, hi) = (bx.min(), bx.max());
    let got = [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z];
    let want = [-r, -r, z[0], r, c, z[1]];
    assert!(
        got.iter()
            .zip(want)
            .all(|(g, w)| (g - w).abs() <= 1e-5 + 1e-7),
        "{got:?} against {want:?}"
    );
}

/// The pin's `a_solid_is_read_finer_while_its_shortest_edge_is_under_twice_the_stated_tolerance`:
/// a 10 x 20 x 30 cube whose file states an uncertainty of 1, 5, 5.1, 7 and 20 mm. The pin reads
/// it at a quarter of its shortest edge once the stated tolerance's balls would overlap (#3212);
/// scx builds at the document's resolution whatever the file states, so the cube is whole, with
/// its volume, at every one of them.
#[test]
fn a_solid_is_read_finer_while_its_shortest_edge_is_under_twice_the_stated_tolerance() {
    for uncertainty in [1.0, 5.0, 5.0 * (1.0 + 1e-12), 5.1, 7.0, 20.0] {
        let mut w = W::default();
        let faces = box_faces(
            &mut w,
            [0.0; 3],
            [10.0, 20.0, 30.0],
            BoxStyle::default(),
            &mut |_, _| Vec::new(),
        );
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
        let ex = w.file_in(&[solid], uncertainty, false);
        let s = try_built(&ex).unwrap_or_else(|e| panic!("{uncertainty}: {e} ({})", e.name()));
        assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{uncertainty}");
        near(vol(&s), 6000.0);
    }
}
/// PF2387, the pin's `feature_tolerance` under [`ProvedTo::Source`]: a plate 10 x 20 x 0.004 mm
/// in a file stating 0.01 mm (an exporter's round uncertainty beside a 4 um feature, as
/// Fusion writes them). Its 4 um edges are shorter than twice the stated, so its gaps are
/// proved to a quarter of them, 1 um (noted), not to the stated 10 um at which an edge would
/// be no edge; proved to the document, no note. Either way the plate is whole, with its
/// volume, 0.8 mm3.
#[test]
fn an_edge_shorter_than_the_stated_tolerance_proves_the_source_to_a_quarter_of_it() {
    use scx_step::ProvedTo;
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 0.004],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
    let ex = w.file_in(&[solid], 0.01, false);
    for proved in [ProvedTo::Document, ProvedTo::Source] {
        let s = try_built_with(&ex, &ReadOptions::default().proving_to(proved))
            .unwrap_or_else(|e| panic!("{proved:?}: {e} ({})", e.name()));
        assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{proved:?}");
        assert!((vol(&s) - 0.8).abs() < 1e-9, "{proved:?} {}", vol(&s));
        let finer: Vec<_> = s
            .notes
            .iter()
            .filter_map(|n| match *n {
                Note::ProvedFinerThanStated {
                    stated,
                    smallest,
                    proved_to,
                } => Some((stated, smallest, proved_to)),
                _ => None,
            })
            .collect();
        match proved {
            ProvedTo::Source => {
                let [(stated, smallest, to)] = finer[..] else {
                    panic!("{finer:?}")
                };
                assert_eq!(stated, 0.01);
                assert!((smallest - 0.004).abs() < 1e-12, "{smallest}");
                assert!((to - 0.001).abs() < 1e-12, "{to}");
            }
            _ => assert!(finer.is_empty(), "{finer:?}"),
        }
    }
}

/// PF2707: a slab 3 um thick in a file stating 0.01 mm, 20 um wide, its side at `x = 0` an
/// arc of radius 10 um turning through 100 degrees, written as an exact rational cubic swept up
/// twice the slab's height (as a SolidCraft census body's wall). The arc stands 3.6 um off its
/// chord, so a surface within the stated 0.01 mm of the wall can stand its 3 um edges further
/// off their face than they are long, and they are then taken for no edges (PF2030): such a
/// body was refused (`sign_undecided`, its sides gone). A recognition is held to the reach the
/// gaps are, a quarter of the shortest edge where that is under twice the stated (PF2387), so
/// every surface recognised here is within 0.75 um of the file's, and the slab has its
/// volume, the rectangle and the arc's segment times 3 um, to that.
#[test]
fn a_wall_off_a_plane_by_more_than_its_edges_are_long_is_not_taken_for_one() {
    use scx_step::ProvedTo;
    let (h, r, wide): (f64, f64, f64) = (0.003, 0.01, 0.02);
    let half = 50.0_f64.to_radians();
    let c = 2.0 * r * fmath::sin(half);
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [wide, 0.0, 0.0],
        [wide, c, 0.0],
        [0.0, c, 0.0],
    ];
    let q = p.map(|c| [c[0], c[1], h]);
    let v = p.map(|c| (w.vertex(c), c));
    let t = q.map(|c| (w.vertex(c), c));
    // The arc at height z, from the y = 0 corner to the y = c one, as a rational cubic (the
    // census body's degree): the quadratic through its ends and where their tangents meet,
    // weighted `cos(half)` there, raised a degree.
    let mid = [-0.5 * c * fmath::tan(half), 0.5 * c];
    let wm = fmath::cos(half);
    let wi = (1.0 + 2.0 * wm) / 3.0;
    let inner = |end: [f64; 2]| [0, 1].map(|k| (end[k] + 2.0 * wm * mid[k]) / (3.0 * wi));
    let row =
        |z: f64| [[0.0, 0.0], inner([0.0, 0.0]), inner([0.0, c]), [0.0, c]].map(|[x, y]| [x, y, z]);
    let cw = real(wi);
    let arc = |w: &mut W, z: f64, from: u64, to: u64| {
        let pts = row(z).map(|c| w.pt(c));
        let k = w.add(format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(3,({}),.UNSPECIFIED.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((4,4),(0.,1.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,{cw},{cw},1.))\
             REPRESENTATION_ITEM(''))",
            list(&pts)
        ));
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{k},.T.)"))
    };
    let low = arc(&mut w, 0.0, v[0].0, v[3].0);
    let high = arc(&mut w, h, t[0].0, t[3].0);
    let side = |w: &mut W, a: usize, b: usize, top: bool| {
        let (vs, ps) = if top { (t, q) } else { (v, p) };
        w.line_edge((vs[a].0, ps[a]), (vs[b].0, ps[b]), true)
    };
    let (b01, b12, b23) = (
        side(&mut w, 0, 1, false),
        side(&mut w, 1, 2, false),
        side(&mut w, 2, 3, false),
    );
    let (t01, t12, t23) = (
        side(&mut w, 0, 1, true),
        side(&mut w, 1, 2, true),
        side(&mut w, 2, 3, true),
    );
    let up: Vec<u64> = (0..4).map(|k| w.line_edge(v[k], t[k], true)).collect();
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64, same: bool| {
        let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        w.face(&[bound], surface, same)
    };
    let mut faces = Vec::new();
    let s = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut w,
        &[(low, true), (b23, false), (b12, false), (b01, false)],
        s,
        true,
    ));
    let s = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut w,
        &[(t01, true), (t12, true), (t23, true), (high, false)],
        s,
        true,
    ));
    let s = w.plane([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut w,
        &[(b01, true), (up[1], true), (t01, false), (up[0], false)],
        s,
        true,
    ));
    let s = w.plane([wide, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    faces.push(face(
        &mut w,
        &[(b12, true), (up[2], true), (t12, false), (up[1], false)],
        s,
        true,
    ));
    let s = w.plane([0.0, c, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut w,
        &[(b23, true), (up[3], true), (t23, false), (up[2], false)],
        s,
        true,
    ));
    let rows: Vec<String> = row(0.0)
        .into_iter()
        .zip(row(2.0 * h))
        .map(|(lo, hi)| {
            let (lo, hi) = (w.pt(lo), w.pt(hi));
            format!("(#{lo},#{hi})")
        })
        .collect();
    let s = w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((4,4),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(((1.,1.),({cw},{cw}),({cw},{cw}),(1.,1.)))\
         REPRESENTATION_ITEM('')SURFACE())",
        rows.join(",")
    ));
    // Its natural normal is +x; the slab lies on that side.
    faces.push(face(
        &mut w,
        &[(up[0], true), (high, true), (up[3], false), (low, false)],
        s,
        false,
    ));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('slab',#{shell})"));
    let ex = w.file_in(&[solid], 0.01, false);
    let want = (wide * c + 0.5 * r * r * (2.0 * half - fmath::sin(2.0 * half))) * h;
    for proved in [ProvedTo::Document, ProvedTo::Source] {
        let s = try_built_with(&ex, &ReadOptions::default().proving_to(proved))
            .unwrap_or_else(|e| panic!("{proved:?}: {e} ({})", e.name()));
        assert_eq!(s.findings.class, scx_check::Class::Solid, "{proved:?}");
        assert_eq!(counts(&s)[..3], [2, 2, 6], "{proved:?}");
        for n in &s.notes {
            if let Note::Recognized { deviation, .. } = *n {
                assert!(deviation <= 0.25 * h, "{proved:?} {n:?}");
            }
        }
        let v = vol(&s);
        assert!(
            (v - want).abs() <= 1e-3 * want,
            "{proved:?} {v} against {want}"
        );
    }
}

/// The point at `t` of the B-spline of degree `p` on `ctrl` over the full knot vector `knots`
/// (de Boor).
fn de_boor(ctrl: &[[f64; 2]], knots: &[f64], p: usize, t: f64) -> [f64; 2] {
    let n = ctrl.len();
    let k = (p..n).rev().find(|&k| knots[k] <= t).unwrap_or(p);
    let mut d: Vec<[f64; 2]> = ctrl[k - p..=k].to_vec();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let a = (t - knots[i]) / (knots[i + p + 1 - r] - knots[i]);
            d[j] = [0, 1].map(|c| (1.0 - a) * d[j - 1][c] + a * d[j][c]);
        }
    }
    d[p]
}

/// `∫ (x y' - y x') dt / 2` along the cubic B-spline on `ctrl` over the full knot vector
/// `knots`: the area its chord-to-origin sweep encloses, exact (three Gauss points a span; the
/// integrand is a quintic there).
fn spline_sweep(ctrl: &[[f64; 2]], knots: &[f64]) -> f64 {
    let p = 3;
    let n = ctrl.len();
    let dctrl: Vec<[f64; 2]> = (0..n - 1)
        .map(|i| {
            let s = p as f64 / (knots[i + p + 1] - knots[i + 1]);
            [0, 1].map(|c| s * (ctrl[i + 1][c] - ctrl[i][c]))
        })
        .collect();
    let dknots = &knots[1..knots.len() - 1];
    let g = [
        (-(0.6_f64).sqrt(), 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        ((0.6_f64).sqrt(), 5.0 / 9.0),
    ];
    let mut sum = 0.0;
    for w in knots.windows(2) {
        let (a, b) = (w[0], w[1]);
        if b <= a {
            continue;
        }
        for (x, wt) in g {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let [px, py] = de_boor(ctrl, knots, p, t);
            let [dx, dy] = de_boor(&dctrl, dknots, p - 1, t);
            sum += 0.5 * (b - a) * wt * 0.5 * (px * dy - py * dx);
        }
    }
    sum
}

/// PF2707 (SolidCraft stealth census #27111, the numbers as written): a plate 1 um thick
/// (z 7.7 to 7.701) in a file stating 0.01 mm, one wall a ruled cubic B-spline of 19 poles
/// (not a circle) bowing 0.3 mm off its 0.96 mm chord, the rest planes. Recognised within the
/// body's whole allowance, the wall was read as a quadric up to 9 um off the spline, its rim
/// edges then 9.1 um off their face in a 1.95 mm body: `gap_past_body`. A recognition is held
/// to the gaps' reach, a quarter of the 1 um edges (PF2387), so the plate is built with every
/// recognised surface within that of the file's, and its volume is the outline's area (the
/// spline's part exact) times 1 um.
#[test]
fn a_thin_plates_spline_wall_is_not_read_as_a_quadric_off_by_more_than_its_edges() {
    use scx_step::ProvedTo;
    let (lo, hi) = (7.7, 7.701);
    let h = hi - lo;
    // The wall's poles in plan (#41032), its rows at z 7.701 and 7.69956 (v over 0..1.44e-4).
    let poles: [[f64; 2]; 19] = [
        [-1.5, 0.02094717668488],
        [-1.498179256273, 0.04548198000445],
        [-1.494625333576, 0.09337163798026],
        [-1.482650564253, 0.162634459647],
        [-1.465887147069, 0.227499459062],
        [-1.443122426383, 0.287549758871],
        [-1.416081486278, 0.343542325382],
        [-1.38291006222, 0.394447263988],
        [-1.345013336969, 0.441127126917],
        [-1.301783181743, 0.48307546254],
        [-1.253225721222, 0.520404316059],
        [-1.199666683039, 0.553314715103],
        [-1.140562343428, 0.581080461048],
        [-1.076665223461, 0.604941689622],
        [-1.007357845063, 0.623431025435],
        [-0.933059606948, 0.638135662501],
        [-0.853477479004, 0.647658001655],
        [-0.798646729756, 0.65058945291],
        [-0.770491803279, 0.652094717668],
    ];
    let knots: [f64; 17] = [
        0.0,
        0.06803871595886,
        0.132805256025,
        0.194200643169,
        0.253123234368,
        0.310224107845,
        0.365909749382,
        0.420834873177,
        0.47627712454,
        0.532170041731,
        0.589987914723,
        0.649852968168,
        0.712577315355,
        0.77846474105,
        0.84809343567,
        0.921997816757,
        1.0,
    ];
    let mults = "4,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,4";
    let ks = knots.map(real).join(",");
    // The outline counterclockwise from above: E D C B, then the wall from B back to A, then
    // down to E. The wall's spline runs A to B.
    let plan: [[f64; 2]; 5] = [
        [-1.5, -0.593806921676],
        [0.0, -0.593806921676],
        [0.0, 0.01275045537341],
        poles[18],
        poles[0],
    ];
    let mut w = W::default();
    let at = |c: [f64; 2], z: f64| [c[0], c[1], z];
    let vb: Vec<(u64, V)> = plan
        .iter()
        .map(|&c| (w.vertex(at(c, lo)), at(c, lo)))
        .collect();
    let vt: Vec<(u64, V)> = plan
        .iter()
        .map(|&c| (w.vertex(at(c, hi)), at(c, hi)))
        .collect();
    let up: Vec<u64> = (0..5).map(|k| w.line_edge(vb[k], vt[k], true)).collect();
    // Straight sides k -> k+1 for k in 0..3 (E D, D C, C B); the wall is 3 -> 4 (B A).
    let bot: Vec<u64> = (0..3)
        .map(|k| w.line_edge(vb[k], vb[k + 1], true))
        .collect();
    let top: Vec<u64> = (0..3)
        .map(|k| w.line_edge(vt[k], vt[k + 1], true))
        .collect();
    let close_b = w.line_edge(vb[4], vb[0], true);
    let close_t = w.line_edge(vt[4], vt[0], true);
    let spline = |w: &mut W, z: f64, from: u64, to: u64| {
        let pts: Vec<u64> = poles.iter().map(|&c| w.pt(at(c, z))).collect();
        let k = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({mults}),({ks}),.UNSPECIFIED.)",
            list(&pts)
        ));
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{k},.T.)"))
    };
    // A to B on each level.
    let wall_b = spline(&mut w, lo, vb[4].0, vb[3].0);
    let wall_t = spline(&mut w, hi, vt[4].0, vt[3].0);
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64, same: bool| {
        let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        w.face(&[bound], surface, same)
    };
    let mut faces = Vec::new();
    let s = w.plane([0.0, 0.0, hi], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut w,
        &[
            (top[0], true),
            (top[1], true),
            (top[2], true),
            (wall_t, false),
            (close_t, true),
        ],
        s,
        true,
    ));
    let s = w.plane([0.0, 0.0, lo], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut w,
        &[
            (close_b, false),
            (wall_b, true),
            (bot[2], false),
            (bot[1], false),
            (bot[0], false),
        ],
        s,
        true,
    ));
    // A straight side from P to Q: outward is to the right of P -> Q in plan.
    let mut side = |w: &mut W, p: usize, q: usize, b: u64, t: u64| {
        let (a, c) = (plan[p], plan[q]);
        let d = [c[0] - a[0], c[1] - a[1], 0.0];
        let s = w.plane(at(a, lo), [d[1], -d[0], 0.0], d);
        faces.push(face(
            w,
            &[(b, true), (up[q], true), (t, false), (up[p], false)],
            s,
            true,
        ));
    };
    side(&mut w, 0, 1, bot[0], top[0]);
    side(&mut w, 1, 2, bot[1], top[1]);
    side(&mut w, 2, 3, bot[2], top[2]);
    side(&mut w, 4, 0, close_b, close_t);
    let rows: Vec<String> = poles
        .iter()
        .map(|&c| {
            let (a, b) = (w.pt(at(c, hi)), w.pt(at(c, 7.69956)));
            format!("(#{a},#{b})")
        })
        .collect();
    let s = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({mults}),(2,2),({ks}),(0.,1.44E-4),.UNSPECIFIED.)",
        rows.join(",")
    ));
    // The wall from B to A in plan; its natural normal (along the spline A to B, then down)
    // points out of the plate.
    faces.push(face(
        &mut w,
        &[
            (wall_b, false),
            (up[4], true),
            (wall_t, true),
            (up[3], false),
        ],
        s,
        true,
    ));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
    let ex = w.file_in(&[solid], 0.01, false);
    let full: Vec<f64> = [knots[0]; 3]
        .into_iter()
        .chain(knots)
        .chain([knots[16]; 3])
        .collect();
    let straight: f64 = (0..4)
        .map(|k| {
            let (a, b) = (plan[k], plan[(k + 1) % 5]);
            0.5 * (a[0] * b[1] - b[0] * a[1])
        })
        .sum::<f64>()
        + {
            let (a, b) = (plan[4], plan[0]);
            0.5 * (a[0] * b[1] - b[0] * a[1])
        };
    // `straight` is the outline with the wall's chord B A; the wall replaces that chord by the
    // spline traversed backwards.
    let chord = {
        let (a, b) = (plan[3], plan[4]);
        0.5 * (a[0] * b[1] - b[0] * a[1])
    };
    let want = (straight - chord - spline_sweep(&poles, &full)) * h;
    for proved in [ProvedTo::Document, ProvedTo::Source] {
        let s = try_built_with(&ex, &ReadOptions::default().proving_to(proved))
            .unwrap_or_else(|e| panic!("{proved:?}: {e} ({})", e.name()));
        assert_eq!(s.findings.class, scx_check::Class::Solid, "{proved:?}");
        assert_eq!(counts(&s)[2], 7, "{proved:?}");
        for n in &s.notes {
            if let Note::Recognized { deviation, .. } = *n {
                assert!(deviation <= 0.25 * h, "{proved:?} {n:?}");
            }
        }
        let v = vol(&s);
        assert!(
            (v - want).abs() <= 1e-3 * want,
            "{proved:?} {v} against {want}"
        );
    }
}

/// The pin's `a_long_wound_rational_edge_with_coarse_accuracy_is_split_for_its_pcurve_fit`: a
/// strip between two rational helices of 24 turns (pitch 1.25 mm, 96 quarters), 0.5 mm apart,
/// under a coarse 0.1 mm uncertainty. The pin splits each helix so its Hermite pcurve fit holds
/// at its construction tolerance (`split_long_wound_edges`). scx needs no split: each pcurve is
/// the helix's exact chart on the cylinder, and the body check follows it through its 24 turns
/// (PF1132), so the face keeps the file's four edges and the strip's area, the gap times the
/// helix unrolled.
#[test]
fn a_long_wound_rational_edge_with_coarse_accuracy_is_split_for_its_pcurve_fit() {
    let s = built(&wound_strip(4.2, 0.0, 0.5, 1.25 / 4.0, 96, 0.1));
    assert_eq!(s.findings.class, scx_check::Class::Sheet);
    assert_eq!(counts(&s)[2..], [1, 4, 4]);
    near(sheet_area(&s), 0.5 * 96.0 * PI / 2.0 * 4.2);
}

/// The corners of the box from the origin to (10, 20, 30): bit 0 x, bit 1 y, bit 2 z.
fn box_corner(c: usize) -> V {
    [
        if c & 1 == 0 { 0.0 } else { 10.0 },
        if c & 2 == 0 { 0.0 } else { 20.0 },
        if c & 4 == 0 { 0.0 } else { 30.0 },
    ]
}

/// A solid of plane faces, each its corners (indices into `points`) counter-clockwise about
/// its outward normal, with its plane's x and y axes; line edges between consecutive
/// corners, one `EDGE_CURVE` to each pair. Uncertainty `uncertainty` mm.
fn planar_solid(points: &[V], faces: &[(Vec<usize>, V, V)], uncertainty: f64) -> Exchange {
    // A line from a point to itself: written along z, as a writer gives any line a direction.
    planar_solid_along(points, faces, uncertainty, [0.0, 0.0, 1.0])
}

/// [`planar_solid`], a line from a point to itself written with the direction `still`.
fn planar_solid_along(
    points: &[V],
    faces: &[(Vec<usize>, V, V)],
    uncertainty: f64,
    still: V,
) -> Exchange {
    let mut w = W::default();
    let fs = planar_faces(&mut w, points, faces, still);
    let shell = closed_shell(&mut w, &fs);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('box',#{shell})"));
    w.file_in(&[solid], uncertainty, false)
}

/// The faces of [`planar_solid_along`].
fn planar_faces(w: &mut W, points: &[V], faces: &[(Vec<usize>, V, V)], still: V) -> Vec<u64> {
    let vs: Vec<(u64, V)> = points.iter().map(|&p| (w.vertex(p), p)).collect();
    let mut edges: std::collections::BTreeMap<(usize, usize), u64> = Default::default();
    let mut fs = Vec::new();
    for (corners, x, y) in faces {
        let mut oes = Vec::new();
        for k in 0..corners.len() {
            let (a, z) = (corners[k], corners[(k + 1) % corners.len()]);
            let key = (a.min(z), a.max(z));
            let e = match edges.get(&key) {
                Some(e) => *e,
                None => {
                    let e = if points[key.0] == points[key.1] {
                        let (o, d) = (w.pt(points[key.0]), w.dir(still));
                        let v = w.add(format!("VECTOR('',#{d},1.)"));
                        let l = w.add(format!("LINE('',#{o},#{v})"));
                        w.add(format!(
                            "EDGE_CURVE('',#{},#{},#{l},.T.)",
                            vs[key.0].0, vs[key.1].0
                        ))
                    } else {
                        w.line_edge(vs[key.0], vs[key.1], true)
                    };
                    edges.insert(key, e);
                    e
                }
            };
            oes.push(w.oe(e, a < z));
        }
        let bound = w.bound(&oes, true, true);
        let plane = w.plane(points[corners[0]], cross3(*x, *y), *x);
        fs.push(w.face(&[bound], plane, true));
    }
    fs
}

/// The pin's `box_with_slivers`: the box with the bottom face and the y = 0 face meeting
/// across a sliver of `width` (a face of the y = 0 plane between the bottom's edge from
/// corner 0 to 1 and the side's from those corners raised by `width`), and where `top` is
/// given a second at the opposite edge. Uncertainty 1e-6 mm.
fn box_with_slivers(width: f64, top: Option<f64>) -> Exchange {
    box_with_slivers_in(width, top, 1e-6)
}

fn box_with_slivers_in(width: f64, top: Option<f64>, unc: f64) -> Exchange {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    for c in [0, 1] {
        let mut p = box_corner(c);
        p[2] += width;
        points.push(p);
    }
    if let Some(t) = top {
        for c in [6, 7] {
            let mut p = box_corner(c);
            p[2] -= t;
            points.push(p);
        }
    }
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let mut faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![0, 2, 3, 1], y, x),
        (vec![4, 5, 7, 6], x, y),
        (vec![8, 9, 5, 4], x, z),
        (vec![2, 6, 7, 3], z, x),
        (vec![8, 4, 6, 2, 0], z, y),
        (vec![1, 3, 7, 5, 9], y, z),
        (vec![0, 1, 9, 8], x, z),
    ];
    if top.is_some() {
        faces[3].0 = vec![2, 10, 11, 3];
        faces[4].0 = vec![8, 4, 6, 10, 2, 0];
        faces[5].0 = vec![1, 3, 11, 7, 5, 9];
        faces.push((vec![11, 10, 6, 7], z, x));
    }
    planar_solid(&points, &faces, unc)
}

/// The pin's `box_with_a_dot`.
fn box_with_a_dot() -> Exchange {
    box_with_a_dot_at(1e-7, 1e-6)
}

fn box_with_a_dot_at(d: f64, unc: f64) -> Exchange {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    points.push([d, 0.0, 0.0]);
    points.push([2.0 * d, 0.0, 0.0]);
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![0, 2, 3, 1, 9], y, x),
        (vec![4, 5, 7, 6], x, y),
        (vec![0, 8, 9, 1, 5, 4], x, z),
        (vec![2, 6, 7, 3], z, x),
        (vec![0, 4, 6, 2], z, y),
        (vec![1, 3, 7, 5], y, z),
        (vec![0, 9, 8], y, x),
    ];
    planar_solid(&points, &faces, unc)
}

/// The pin's `box_with_an_l_sliver`.
fn box_with_an_l_sliver() -> Exchange {
    box_with_an_l_sliver_at(1e-7, 1e-6)
}

fn box_with_an_l_sliver_at(d: f64, unc: f64) -> Exchange {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    points.push([d, 0.0, 0.0]);
    points.push([10.0, 20.0 - d, 0.0]);
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![0, 2, 3, 1], y, x),
        (vec![4, 5, 7, 6], x, y),
        (vec![0, 8, 1, 5, 4], x, z),
        (vec![2, 6, 7, 3], z, x),
        (vec![0, 4, 6, 2], z, y),
        (vec![1, 9, 3, 7, 5], y, z),
        (vec![0, 1, 3, 9, 1, 8], y, x),
    ];
    planar_solid(&points, &faces, unc)
}

/// The box with the bottom face's edge from corner 0 to 1 whole, the same line in the y = 0 face
/// in as many edges as `between` leaves it, raised by `width` between them, and a face between
/// the two: one edge out and the others back. `turned` starts that face's loop at its second
/// edge, and `back` writes the one edge from corner 1 to 0.
fn box_with_a_chained_sliver(between: &[f64], width: f64, turned: bool, back: bool) -> Exchange {
    chained_sliver_listed(between, width, (turned, back), 6, 0.0)
}

/// [`box_with_a_chained_sliver`] with the narrow face the `place`-th of the shell, and the box
/// raised by `lift`.
fn chained_sliver_listed(
    between: &[f64],
    width: f64,
    (turned, back): (bool, bool),
    place: usize,
    lift: f64,
) -> Exchange {
    let (points, faces) = chained_sliver_faces(between, width, (turned, back), place, lift);
    planar_solid(&points, &faces, 1e-6)
}

/// The corners and the faces of [`chained_sliver_listed`].
#[allow(clippy::type_complexity)]
fn chained_sliver_faces(
    between: &[f64],
    width: f64,
    (turned, back): (bool, bool),
    place: usize,
    lift: f64,
) -> (Vec<V>, Vec<(Vec<usize>, V, V)>) {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    points.extend(between.iter().map(|&x| [x, 0.0, width]));
    if back {
        // An edge is written from the lower index to the higher.
        points.swap(0, 1);
    }
    let (a, b) = if back { (1, 0) } else { (0, 1) };
    let mids: Vec<usize> = (8..points.len()).collect();
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let side = [&[a][..], &mids, &[b, 5, 4]].concat();
    let mut sliver: Vec<usize> = [a, b].into_iter().chain(mids.into_iter().rev()).collect();
    if turned {
        sliver.rotate_left(1);
    }
    for p in &mut points {
        p[2] += lift;
    }
    let mut faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![a, 2, 3, b], y, x),
        (vec![4, 5, 7, 6], x, y),
        (side, x, z),
        (vec![2, 6, 7, 3], z, x),
        (vec![a, 4, 6, 2], z, y),
        (vec![b, 3, 7, 5], y, z),
    ];
    faces.insert(place, (sliver, x, z));
    (points, faces)
}

/// A face between one edge and a chain of others along it, narrower than the zone (1e-5 mm), is
/// left out, and the chain stands for the edge in the face beside it: the box is the box, its
/// line in as many edges as the chain has. At 1e-4 mm the face is one and is kept.
#[test]
fn a_face_between_one_edge_and_a_chain_of_others_is_left_out() {
    let chains: [&[f64]; 3] = [&[4.0], &[1.0, 9.5], &[2.0, 3.0, 5.0, 8.0]];
    for between in chains {
        for (turned, back) in [(false, false), (true, false), (false, true), (true, true)] {
            for width in [0.0, 1e-7] {
                let s = built(&box_with_a_chained_sliver(between, width, turned, back));
                let edges = between.len() + 1;
                let which = format!("{between:?} {turned} {back} {width}");
                assert_eq!(slivers_dropped(&s), [edges], "{which}");
                assert_eq!(counts(&s)[2..], [6, 11 + edges, 7 + edges], "{which}");
                near(vol(&s), 6000.0);
            }
            let s = built(&box_with_a_chained_sliver(between, 1e-4, turned, back));
            assert!(
                slivers_dropped(&s).is_empty(),
                "{between:?} {turned} {back}"
            );
            assert_eq!(counts(&s)[2], 7, "{between:?} {turned} {back}");
        }
    }
}

/// Such a face exactly as wide as the resolution (1e-5 mm) stays, also where the box stands so far
/// up that its places round it over or under that; one a hundredth narrower goes.
#[test]
fn a_face_beside_a_chain_as_wide_as_the_resolution_stays() {
    for between in [&[4.0][..], &[2.0, 3.0, 5.0, 8.0]] {
        for back in [false, true] {
            for lift in [0.0, 0.1, 1.0, 7.3, 100.0, 1000.0, -30.0, -1000.0] {
                let made = |width| {
                    try_built(&chained_sliver_listed(
                        between,
                        width,
                        (false, back),
                        6,
                        lift,
                    ))
                };
                let which = format!("{between:?} {back} {lift}");
                let s = made(1e-5).unwrap();
                assert!(slivers_dropped(&s).is_empty(), "{which}");
                assert_eq!(counts(&s)[2], 7, "{which}");
                let s = made(0.99e-5).unwrap();
                assert!(s.findings.list.is_empty(), "{which}");
                assert_eq!(slivers_dropped(&s), [between.len() + 1], "{which}");
                assert_eq!(counts(&s)[2], 6, "{which}");
                near(vol(&s), 6000.0);
            }
        }
    }
}

/// Each face entity of `b` and its number.
fn numbers(b: &Built) -> Vec<(u64, usize)> {
    let of: Vec<_> = (b.body.faces().map(|f| f.id()))
        .zip(b.face_numbers())
        .collect();
    assert_eq!(of.len(), b.body.faces().len());
    (b.faces.iter())
        .map(|(entity, id)| (*entity, of.iter().find(|n| n.0 == *id).unwrap().1))
        .collect()
}

/// Each face entity of `b` and its place in the file's shell.
fn listed(ex: &Exchange, b: &Built) -> Vec<(u64, usize)> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    let plans = r.bodies[0].shells[0].faces.iter().enumerate();
    plans
        .map(|(place, plan)| (plan.entity, place))
        .filter(|(entity, _)| b.faces.iter().any(|f| f.0 == *entity))
        .collect()
}

/// Where the face between one edge and a chain is left out of a solid, its number stays unused,
/// and each other face has the number it has in the same box with that face wide enough to stay:
/// listed first, last or between the others, whichever way the chain lies off the edge, healed
/// or not. 0.8.0 kept the face at each of these widths.
#[test]
fn the_faces_after_one_left_out_beside_a_chain_keep_their_numbers() {
    let app = ReadOptions::default()
        .healing()
        .closing_gaps()
        .keeping_refused_as_surfaces();
    let old = ReadOptions::default().numbering_by(Numbering::V0_8);
    let app_as_0_8 = app.numbering_by(Numbering::V0_8);
    for place in 0..=6 {
        let file = |width| chained_sliver_listed(&[4.0], width, (false, false), place, 0.0);
        let kept = built(&file(1e-4));
        assert_eq!(kept.face_numbers(), [0, 1, 2, 3, 4, 5, 6]);
        let mut want = numbers(&kept);
        want.remove(place);
        for width in [1e-7, -1e-7, 5e-6, 1e-12] {
            for opts in [ReadOptions::default(), app, old, app_as_0_8] {
                let left = open(&file(width), &opts);
                assert_eq!(left.kind, SolidOrSheet::Solid);
                assert_eq!(slivers_dropped(&left), [2], "{place} {width}");
                assert_eq!(numbers(&left), want, "{place} {width}");
                assert!(!left.face_numbers().contains(&place), "{place} {width}");
            }
        }
    }
}

/// A face with no area at all leaves its number unused, but not by the numbers of 0.8.0, which refused the solid with it, and gave
/// the sheet of its other faces where the caller asked for that, numbered without it.
#[test]
fn a_face_of_no_width_beside_a_chain_was_never_counted() {
    for place in 0..=6 {
        for lift in [0.0, 7.3, -1000.0] {
            let ex = chained_sliver_listed(&[4.0], 0.0, (false, false), place, lift);
            let s = built(&ex);
            assert_eq!(slivers_dropped(&s), [2], "{place} {lift}");
            assert_eq!(numbers(&s), listed(&ex, &s), "{place} {lift}");
            assert!(!s.face_numbers().contains(&place), "{place} {lift}");
            let s = built_as_0_8(&ex);
            assert_eq!(s.face_numbers(), [0, 1, 2, 3, 4, 5], "{place} {lift}");
        }
    }
}

/// On an arc and its pieces the face had an area by the rounding of the points on it, and 0.8.0
/// kept it: its number stays unused.
#[test]
fn a_face_between_an_arc_and_its_pieces_leaves_its_number_unused() {
    for angle in [0.3, 1.9, 4.5] {
        for start in [0.0, 0.6131, 1.226, 1.9] {
            let ex = segment_with_a_chained_sliver(angle, &[0.25, 0.5], false, false, start);
            let s = built(&ex);
            assert_eq!(slivers_dropped(&s), [3], "{angle} {start}");
            assert_eq!(numbers(&s), listed(&ex, &s), "{angle} {start}");
            assert_eq!(s.face_numbers(), [1, 2, 3, 4], "{angle} {start}");
            let old = built_as_0_8(&ex);
            assert_eq!(old.face_numbers(), [1, 2, 3, 4], "{angle} {start}");
        }
    }
}

/// The box without its top: a sheet as such, and a solid whose shell does not close, read as
/// surfaces. Both are sewn, and there the stitch already took the face out in 0.8.0, so the
/// numbers of 0.8.0 have no hole. Built as it is written, the sheet kept it. By the file's lists
/// its number is unused in each.
#[test]
fn a_sewn_body_never_counted_a_face_left_out_beside_a_chain() {
    for place in 0..=5 {
        for width in [0.0, 1e-7, -1e-7, 5e-6] {
            for closed in [false, true] {
                let (points, mut faces) =
                    chained_sliver_faces(&[4.0], width, (false, false), place, 0.0);
                let top = faces.iter().position(|f| f.0 == [4, 5, 7, 6]).unwrap();
                faces.remove(top);
                let mut w = W::default();
                let fs = planar_faces(&mut w, &points, &faces, [0.0, 0.0, 1.0]);
                let item = if closed {
                    let shell = closed_shell(&mut w, &fs);
                    w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"))
                } else {
                    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&fs)));
                    w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"))
                };
                let ex = w.file_in(&[item], 1e-6, false);
                let which = format!("{place} {width} {closed}");
                let app = ReadOptions::default()
                    .closing_gaps()
                    .keeping_refused_as_surfaces();
                let sewn = open(&ex, &app);
                assert!(sewn.stitch.is_some(), "{which}");
                assert_eq!(sewn.kind, SolidOrSheet::Sheet, "{which}");
                assert_eq!(numbers(&sewn), listed(&ex, &sewn), "{which}");
                let old = open(&ex, &app.numbering_by(Numbering::V0_8));
                assert_eq!(old.face_numbers(), [0, 1, 2, 3, 4], "{which}");
                assert!((sheet_area(&sewn) - 2000.0).abs() < 1e-4, "{which}");
                if !closed && width != 0.0 {
                    let plain = open(&ex, &ReadOptions::default());
                    assert!(plain.stitch.is_none(), "{which}");
                    assert_eq!(slivers_dropped(&plain), [2], "{which}");
                    assert_eq!(numbers(&plain), listed(&ex, &plain), "{which}");
                }
            }
        }
    }
}

/// The narrow face the older rule leaves out (two long sides made one) no longer keeps the box
/// without its top from being sewn: the shell it had to itself is empty, and goes with it. As a
/// sheet it stayed unsewn, and as a solid that does not close it was refused.
#[test]
fn a_sheet_with_a_sliver_is_sewn() {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    points.push([0.0, 0.0, 1e-7]);
    points.push([10.0, 0.0, 1e-7]);
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![0, 2, 3, 1], y, x),
        (vec![0, 1, 9, 8], x, z),
        (vec![8, 9, 5, 4], x, z),
        (vec![2, 6, 7, 3], z, x),
        (vec![0, 8, 4, 6, 2], z, y),
        (vec![1, 3, 7, 5, 9], y, z),
    ];
    for closed in [false, true] {
        let mut w = W::default();
        let fs = planar_faces(&mut w, &points, &faces, z);
        let item = if closed {
            let shell = closed_shell(&mut w, &fs);
            w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"))
        } else {
            let shell = w.add(format!("OPEN_SHELL('',({}))", list(&fs)));
            w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"))
        };
        let app = ReadOptions::default()
            .closing_gaps()
            .keeping_refused_as_surfaces();
        let ex = w.file_in(&[item], 1e-6, false);
        let s = open(&ex, &app);
        assert!(s.stitch.is_some(), "{closed}");
        assert_eq!(slivers_dropped(&s), [1], "{closed}");
        assert_eq!(numbers(&s), listed(&ex, &s), "{closed}");
        assert_eq!(s.face_numbers(), [0, 2, 3, 4, 5], "{closed}");
        let old = open(&ex, &app.numbering_by(Numbering::V0_8));
        // 0.8.0 gave the sheet with these numbers, and for the solid nothing.
        let first = if closed { 1 << 30 } else { 0 };
        let all: Vec<usize> = (first..first + 5).collect();
        assert_eq!(old.face_numbers(), all, "{closed}");
        let refused = matches!(
            old.face_of_0_8(0),
            Some(OldFace::Unresolved(Unresolved::Refused(_)))
        );
        assert_eq!(refused, closed);
        assert!((sheet_area(&s) - 2000.0).abs() < 1e-5, "{closed}");
    }
}

/// The faces the older rules leave out were never counted by 0.8.0: there its numbers have no hole.
/// The file's lists have the face.
#[test]
fn a_sliver_left_out_as_a_pair_was_never_counted() {
    let ex = box_with_an_l_sliver();
    let s = built(&ex);
    assert!(!slivers_dropped(&s).is_empty());
    assert_eq!(numbers(&s), listed(&ex, &s));
    assert!(!s.face_numbers().contains(&6));
    assert_eq!(built_as_0_8(&ex).face_numbers(), [0, 1, 2, 3, 4, 5]);
}

/// An upright prism over the segment of a circle of radius 7.3 that `angle` cuts off, 10 high, its
/// foot's arc one edge. Its top's arc is one edge where the top has it, and in the round side
/// the pieces that `cuts` (fractions of it) leave, with a face of the top's plane between them.
/// `against` writes the top's one arc, and `turned` the pieces, against their circle, which
/// starts `start` round from the segment's own.
fn segment_with_a_chained_sliver(
    angle: f64,
    cuts: &[f64],
    against: bool,
    turned: bool,
    start: f64,
) -> Exchange {
    let (r, h) = (7.3, 10.0);
    let mut w = W::default();
    let at = |t: f64, z: f64| [r * fmath::cos(t * angle), r * fmath::sin(t * angle), z];
    let (x, up) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let vertex = |w: &mut W, t: f64, z: f64| (w.vertex(at(t, z)), at(t, z));
    let low = [0.0, 1.0].map(|t| vertex(&mut w, t, 0.0));
    let steps: Vec<f64> = [&[0.0][..], cuts, &[1.0]].concat();
    let high: Vec<(u64, V)> = steps.iter().map(|&t| vertex(&mut w, t, h)).collect();
    let (first, last) = (high[0], high[high.len() - 1]);
    let arc = |w: &mut W, a: u64, z: u64, height: f64, against: bool| {
        let zero = [fmath::cos(start), fmath::sin(start), 0.0];
        let c = w.circle([0.0, 0.0, height], up, zero, r);
        let (from, to, same) = if against {
            (z, a, ".F.")
        } else {
            (a, z, ".T.")
        };
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{c},{same})"))
    };
    let foot = arc(&mut w, low[0].0, low[1].0, 0.0, false);
    let whole = arc(&mut w, first.0, last.0, h, against);
    let pieces: Vec<u64> = high
        .windows(2)
        .map(|p| arc(&mut w, p[0].0, p[1].0, h, turned))
        .collect();
    let chords = [(low[1], low[0]), (last, first)].map(|(a, z)| w.line_edge(a, z, true));
    let rises = [(low[0], first), (low[1], last)].map(|(a, z)| w.line_edge(a, z, true));
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64| {
        let uses: Vec<u64> = uses.iter().map(|&(e, f)| w.oe(e, f)).collect();
        let bound = w.bound(&uses, true, true);
        w.face(&[bound], surface, true)
    };
    let top = w.plane([0.0, 0.0, h], up, x);
    let bottom = w.plane([0.0; 3], [0.0, 0.0, -1.0], x);
    let a = w.axis([0.0; 3], up, x);
    let round = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let across = [at(1.0, 0.0)[0] - at(0.0, 0.0)[0], at(1.0, 0.0)[1], 0.0];
    let flat = w.plane(at(0.0, 0.0), cross3(up, across), up);
    let back: Vec<(u64, bool)> = pieces.iter().rev().map(|&e| (e, turned)).collect();
    let mut faces = [
        face(&mut w, &[(whole, !against), (chords[1], true)], top),
        face(&mut w, &[(foot, false), (chords[0], false)], bottom),
        face(
            &mut w,
            &[
                &[(foot, true), (rises[1], true)][..],
                &back,
                &[(rises[0], false)],
            ]
            .concat(),
            round,
        ),
        face(
            &mut w,
            &[
                (chords[0], true),
                (rises[0], true),
                (chords[1], false),
                (rises[1], false),
            ],
            flat,
        ),
        face(
            &mut w,
            &[
                &pieces.iter().map(|&e| (e, !turned)).collect::<Vec<_>>()[..],
                &[(whole, against)],
            ]
            .concat(),
            top,
        ),
    ];
    // The narrow one first, so that each other face comes after it.
    faces.rotate_right(1);
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('segment',#{shell})"));
    w.file_in(&[solid], 1e-6, false)
}

/// The same with arcs, on a top whose arc the round side has in pieces: `r^2 (a - sin a) / 2`
/// times the height, 254.113342 for an angle of 1.9.
#[test]
fn a_face_between_one_arc_and_its_pieces_is_left_out() {
    for angle in [1.9, 0.3, 4.5] {
        let cuts: [&[f64]; 3] = [&[0.4], &[0.1, 0.8], &[0.25, 0.5, 0.75]];
        for cuts in cuts {
            // Where the circle's angle starts: with the arc, between two of the chain's
            // vertices, on one of them, and outside the arc.
            let inside = 0.5 * cuts[0] * angle;
            for start in [0.0, inside, cuts[0] * angle, -0.5] {
                for way in 0..4 {
                    let (against, turned) = (way & 1 != 0, way & 2 != 0);
                    let which = format!("{angle} {cuts:?} {against} {turned} {start}");
                    let s = built(&segment_with_a_chained_sliver(
                        angle, cuts, against, turned, start,
                    ));
                    assert_eq!(slivers_dropped(&s), [cuts.len() + 1], "{which}");
                    assert_eq!(counts(&s)[2], 4, "{which}");
                    near(
                        vol(&s),
                        0.5 * 7.3 * 7.3 * (angle - fmath::sin(angle)) * 10.0,
                    );
                }
            }
        }
    }
}

/// The face asks about 64 vertices for each edge of its loop at most. An arc of nearly a whole turn
/// has its ends closer together than each of its 40 pieces, so it is asked last, and found; past
/// 64 pieces the question ends before it, and the face stays as it was read before.
#[test]
fn a_long_chain_along_an_arc_is_asked_about_so_far_only() {
    for (parts, gone) in [(40, true), (200, false)] {
        let cuts: Vec<f64> = (1..parts)
            .map(|k| f64::from(k) / f64::from(parts))
            .collect();
        // The gap between the arc's ends, a tenth of a piece.
        let angle = TAU * (1.0 - 0.1 / f64::from(parts));
        let s = built(&segment_with_a_chained_sliver(
            angle, &cuts, false, false, 0.0,
        ));
        assert_eq!(slivers_dropped(&s).len(), usize::from(gone), "{parts}");
        assert_eq!(counts(&s)[2], if gone { 4 } else { 5 }, "{parts}");
    }
}

/// A flat face with `n` edges on one straight side and its other three sides whole costs work in
/// proportion to its edges: each of the `n` lies on one line with all the others.
#[test]
fn many_edges_on_one_line_cost_work_in_proportion() {
    let work = |n: u32| {
        let mut w = W::default();
        let side = (0..=n).map(|k| [100.0 * f64::from(k) / f64::from(n), 0.0, 0.0]);
        let points: Vec<V> = side.chain([[100.0, 5.0, 0.0], [0.0, 5.0, 0.0]]).collect();
        let v: Vec<(u64, V)> = points.iter().map(|&q| (w.vertex(q), q)).collect();
        let next = v.iter().cycle().skip(1);
        let edges: Vec<u64> = (v.iter().zip(next))
            .map(|(&a, &z)| w.line_edge(a, z, true))
            .collect();
        let uses: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
        let bound = w.bound(&uses, true, true);
        let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let face = w.face(&[bound], plane, true);
        let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let ex = w.file(&[model]);
        let r = read(&ex, &ReadOptions::default()).unwrap();
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let s = build(&ex, &r.bodies[0], &mut cx).unwrap();
        near(sheet_area(&s), 500.0);
        assert_eq!(counts(&s)[3], edges.len());
        scratch.charged()
    };
    let (few, many) = (work(1000), work(4000));
    assert!(many <= 5 * few, "{few} {many}");
}

/// A loop whose edges lie on one circle but go round it bounds a disc: the ends of a can, each in
/// `parts` arcs and its side in as many faces, stay.
#[test]
fn a_disc_in_several_arcs_is_no_sliver() {
    for parts in [3, 4, 7] {
        let (r, h) = (7.3, 10.0);
        let mut w = W::default();
        let (x, up) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let mut rims = Vec::new();
        for z in [0.0, h] {
            let ends: Vec<(u64, V)> = (0..parts)
                .map(|k| {
                    let t = TAU * f64::from(k) / f64::from(parts);
                    let p = [r * fmath::cos(t), r * fmath::sin(t), z];
                    (w.vertex(p), p)
                })
                .collect();
            let c = w.circle([0.0, 0.0, z], up, x, r);
            let next = ends.iter().cycle().skip(1);
            let arcs: Vec<u64> = (ends.iter().zip(next))
                .map(|(a, b)| w.add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", a.0, b.0)))
                .collect();
            rims.push((ends, arcs));
        }
        let (low, high) = (&rims[0], &rims[1]);
        let rises: Vec<u64> = (low.0.iter().zip(&high.0))
            .map(|(&a, &b)| w.line_edge(a, b, true))
            .collect();
        let a = w.axis([0.0; 3], up, x);
        let round = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
        let ends = [
            w.plane([0.0; 3], [0.0, 0.0, -1.0], x),
            w.plane([0.0, 0.0, h], up, x),
        ];
        let n = low.1.len();
        let mut loops: Vec<(Vec<(u64, bool)>, u64)> = vec![
            (low.1.iter().rev().map(|&e| (e, false)).collect(), ends[0]),
            (high.1.iter().map(|&e| (e, true)).collect(), ends[1]),
        ];
        loops.extend((0..n).map(|k| {
            let uses = vec![
                (low.1[k], true),
                (rises[(k + 1) % n], true),
                (high.1[k], false),
                (rises[k], false),
            ];
            (uses, round)
        }));
        let faces: Vec<u64> = loops
            .into_iter()
            .map(|(uses, surface)| {
                let uses: Vec<u64> = uses.into_iter().map(|(e, f)| w.oe(e, f)).collect();
                let bound = w.bound(&uses, true, true);
                w.face(&[bound], surface, true)
            })
            .collect();
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('can',#{shell})"));
        let s = built(&w.file_in(&[solid], 1e-6, false));
        assert!(slivers_dropped(&s).is_empty(), "{parts}");
        assert_eq!(counts(&s)[2], n + 2, "{parts}");
        near(vol(&s), PI * r * r * h);
    }
}

fn slivers_dropped(b: &Built) -> Vec<usize> {
    b.notes
        .iter()
        .filter_map(|n| match n {
            Note::SliverDropped { pairs, .. } => Some(*pairs),
            _ => None,
        })
        .collect()
}

/// A face narrower than the zone between the box's bottom and its y = 0 face is left out, its
/// two long sides made one edge, so the box is the box (6000 mm³). The pin leaves out only the
/// width it cannot read (0) and keeps one of 1e-7 mm; here the zone (1e-5 mm) decides, and
/// 1e-7 mm is under it: at the document's resolution that is no face either. A face 1e-4 mm
/// wide is past the zone and kept. Two slivers in one body are both left out.
#[test]
fn a_face_narrower_than_the_tolerance_that_cannot_be_read_is_left_out_its_sides_made_one() {
    for width in [0.0, 1e-7] {
        let s = built(&box_with_slivers(width, None));
        assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{width}: {:?}", s.notes);
        assert_eq!(s.kind, SolidOrSheet::Solid);
        assert_eq!(slivers_dropped(&s), [1], "{width}: {:?}", s.notes);
        near(vol(&s), 6000.0);
    }
    let kept = built(&box_with_slivers(1e-4, None));
    assert_eq!(counts(&kept), [2, 2, 7, 15, 10]);
    assert!(slivers_dropped(&kept).is_empty(), "{:?}", kept.notes);

    let both = built(&box_with_slivers(0.0, Some(1e-7)));
    assert_eq!(counts(&both), [2, 2, 6, 12, 8], "{:?}", both.notes);
    assert_eq!(slivers_dropped(&both), [1, 1], "{:?}", both.notes);
    near(vol(&both), 6000.0);
}

/// The pin's `box_with_a_corner_cut`: the box's corner 0 cut off by a triangle of side `size`
/// between the ends of its three edges there (vertices 8 on x, 9 on y, 10 on z).
fn box_with_a_corner_cut(size: f64) -> Exchange {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    points.extend([[size, 0.0, 0.0], [0.0, size, 0.0], [0.0, 0.0, size]]);
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let (s6, s2) = (6f64.sqrt(), 2f64.sqrt());
    let (u, v) = ([1.0 / s6, 1.0 / s6, -2.0 / s6], [1.0 / s2, -1.0 / s2, 0.0]);
    let faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![8, 9, 2, 3, 1], y, x),
        (vec![4, 5, 7, 6], x, y),
        (vec![8, 1, 5, 4, 10], x, z),
        (vec![2, 6, 7, 3], z, x),
        (vec![10, 4, 6, 2, 9], z, y),
        (vec![1, 3, 7, 5], y, z),
        (vec![9, 8, 10], u, v),
    ];
    planar_solid(&points, &faces, 1e-6)
}

/// A face of no size (three edges of 0.1 and 0.2 nm along the box's edge) is left out and its
/// vertices made one: the box is the box. A corner cut 1 µm wide is a face, and stays. A corner
/// cut of no size (three lines from a point to itself) is left out too: the pin refuses it (the
/// faces beside it refuse those lines first), here the triangle is no face at the zone and the
/// box is the box, the truth.
#[test]
fn a_face_of_no_size_that_cannot_be_read_is_left_out_and_named() {
    let s = built(&box_with_a_dot());
    assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{:?}", s.notes);
    assert_eq!(slivers_dropped(&s), [0], "{:?}", s.notes);
    near(vol(&s), 6000.0);

    let kept = built(&box_with_a_corner_cut(1e-3));
    assert_eq!(counts(&kept), [2, 2, 7, 15, 10]);
    assert!(slivers_dropped(&kept).is_empty(), "{:?}", kept.notes);

    let point = built(&box_with_a_corner_cut(0.0));
    assert_eq!(counts(&point), [2, 2, 6, 12, 8], "{:?}", point.notes);
    assert_eq!(slivers_dropped(&point), [0], "{:?}", point.notes);
    near(vol(&point), 6000.0);
}

/// The box with its corner 0 cut off by nothing (a triangle of three lines from a point to
/// itself, with the direction `still`) and a sliver of `width` at the edge from corner 6 to 7;
/// the triangle listed `first` or the sliver.
fn box_with_a_cut_of_no_size_and_a_sliver(width: f64, first: bool, still: V) -> Exchange {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    points.extend([[0.0; 3]; 3]);
    for c in [6, 7] {
        let mut p = box_corner(c);
        p[2] -= width;
        points.push(p);
    }
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let (s6, s2) = (6f64.sqrt(), 2f64.sqrt());
    let (u, v) = ([1.0 / s6, 1.0 / s6, -2.0 / s6], [1.0 / s2, -1.0 / s2, 0.0]);
    let mut faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![8, 9, 2, 3, 1], y, x),
        (vec![4, 5, 7, 6], x, y),
        (vec![8, 1, 5, 4, 10], x, z),
        (vec![2, 11, 12, 3], z, x),
        (vec![10, 4, 6, 11, 2, 9], z, y),
        (vec![1, 3, 12, 7, 5], y, z),
        (vec![9, 8, 10], u, v),
        (vec![12, 11, 6, 7], z, x),
    ];
    if !first {
        faces.swap(6, 7);
    }
    planar_solid_along(&points, &faces, 1e-6, still)
}

/// Lines of no length are left for the face they bound to be left out with them: a face of
/// nothing else, wherever the file lists it, takes no part in whether a sliver elsewhere in the
/// shell goes. Both go, and the box is the box, whatever direction such a line is given.
#[test]
fn a_sliver_beside_a_face_of_no_size_is_left_out_with_it() {
    for still in [[0.0, 0.0, 1.0], [0.0; 3]] {
        for (width, first) in [(1e-7, false), (0.0, false), (1e-7, true), (0.0, true)] {
            let s = built(&box_with_a_cut_of_no_size_and_a_sliver(width, first, still));
            let what = format!("width {width}, cut first {first}, along {still:?}");
            assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{what}: {:?}", s.notes);
            let pairs = if first { [0, 1] } else { [1, 0] };
            assert_eq!(slivers_dropped(&s), pairs, "{what}: {:?}", s.notes);
            assert!(s.findings.list.is_empty(), "{what}: {:?}", s.findings.list);
            near(vol(&s), 6000.0);
        }
    }
}

/// The box with its corners 0 and 7 cut off, `sizes` wide, each cut one triangle or, where
/// `parted`, two that share the line from its first corner to the middle of its opposite side.
/// The cuts are the last faces, the one at corner 0 before the one at corner 7 or, where not
/// `first`, after it. A line from a point to itself has the direction `still`.
fn box_with_two_corners_cut(sizes: [f64; 2], parted: bool, first: bool, still: V) -> Exchange {
    let mut points: Vec<V> = (0..8).map(box_corner).collect();
    for (c, size, way) in [(0, sizes[0], 1.0), (7, sizes[1], -1.0)] {
        let cut: [V; 3] = std::array::from_fn(|k| {
            let mut p = box_corner(c);
            p[k] += way * size;
            p
        });
        points.extend(cut);
        points.push(std::array::from_fn(|k| 0.5 * (cut[1][k] + cut[2][k])));
    }
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let (s6, s2) = (6f64.sqrt(), 2f64.sqrt());
    let (u, v) = ([1.0 / s6, 1.0 / s6, -2.0 / s6], [1.0 / s2, -1.0 / s2, 0.0]);
    // Points 8 to 11 cut corner 0 and 12 to 15 corner 7: on x, on y, on z and the middle.
    let mut faces: Vec<(Vec<usize>, V, V)> = vec![
        (vec![8, 9, 2, 3, 1], y, x),
        (vec![4, 5, 13, 12, 6], x, y),
        (vec![8, 1, 5, 4, 10], x, z),
        (vec![2, 6, 12, 14, 3], z, x),
    ];
    let (low, high) = if parted {
        faces.push((vec![10, 4, 6, 2, 9, 11], z, y));
        faces.push((vec![1, 3, 14, 15, 13, 5], y, z));
        (
            vec![vec![8, 10, 11], vec![8, 11, 9]],
            vec![vec![12, 13, 15], vec![12, 15, 14]],
        )
    } else {
        faces.push((vec![10, 4, 6, 2, 9], z, y));
        faces.push((vec![1, 3, 14, 13, 5], y, z));
        (vec![vec![9, 8, 10]], vec![vec![12, 13, 14]])
    };
    let low: Vec<_> = low.into_iter().map(|l| (l, u, v)).collect();
    let high: Vec<_> = high.into_iter().map(|l| (l, v, u)).collect();
    let cuts = if first { [low, high] } else { [high, low] };
    faces.extend(cuts.into_iter().flatten());
    planar_solid_along(&points, &faces, 1e-6, still)
}

/// Faces of no size in one shell do not hold each other back: each is left out whatever else is
/// one and wherever the file lists it, be its edges lines from a point to itself or shorter than
/// the zone, and where two share an edge. The box is the box.
#[test]
fn faces_of_no_size_are_left_out_in_any_order() {
    for sizes in [[0.0, 0.0], [0.0, 1e-7], [1e-7, 0.0], [1e-7, 1e-7]] {
        for (parted, first) in [(false, true), (false, false), (true, true), (true, false)] {
            for still in [[0.0, 0.0, 1.0], [0.0; 3]] {
                let what = format!("{sizes:?}, parted {parted}, first {first}, along {still:?}");
                let ex = box_with_two_corners_cut(sizes, parted, first, still);
                let s = try_built(&ex).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{what}: {:?}", s.notes);
                let cuts = if parted { 4 } else { 2 };
                assert_eq!(slivers_dropped(&s), vec![0; cuts], "{what}: {:?}", s.notes);
                assert!(s.findings.list.is_empty(), "{what}: {:?}", s.findings.list);
                near(vol(&s), 6000.0);
            }
        }
    }
}

/// A hole of no size in the box's top, three lines of 1e-7 mm or none, closed by a face of no
/// size: that face goes, but the top is no sliver and its hole is left without an edge. The body
/// is refused by an edge of the hole, not built as if the file had none.
#[test]
fn a_hole_of_no_size_is_refused_by_its_edge() {
    for size in [0.0, 1e-7] {
        let mut w = W::default();
        let corners = [[0.0, 0.0], [size, 0.0], [0.0, size]].map(|[x, y]| [5.0 + x, 5.0 + y, 30.0]);
        let vs = corners.map(|p| (w.vertex(p), p));
        let rim: Vec<u64> = (0..3)
            .map(|k| {
                let (a, z) = (vs[k], vs[(k + 1) % 3]);
                let (o, d) = (w.pt(a.1), w.dir([1.0, 0.0, 0.0]));
                if size == 0.0 {
                    let v = w.add(format!("VECTOR('',#{d},1.)"));
                    let l = w.add(format!("LINE('',#{o},#{v})"));
                    w.add(format!("EDGE_CURVE('',#{},#{},#{l},.T.)", a.0, z.0))
                } else {
                    w.line_edge(a, z, true)
                }
            })
            .collect();
        let mut faces = box_faces(
            &mut w,
            [0.0; 3],
            [10.0, 20.0, 30.0],
            BoxStyle::default(),
            &mut |w, sign| {
                if sign < 0.0 {
                    return Vec::new();
                }
                let oes: Vec<u64> = rim.iter().rev().map(|&e| w.oe(e, false)).collect();
                vec![w.bound(&oes, false, true)]
            },
        );
        let oes: Vec<u64> = rim.iter().map(|&e| w.oe(e, true)).collect();
        let bound = w.bound(&oes, true, true);
        let lid = w.plane(corners[0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        faces.push(w.face(&[bound], lid, true));
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('box',#{shell})"));
        let e = try_built(&w.file_in(&[solid], 1e-6, false)).expect_err("a hole with no edge");
        assert!(
            matches!(e, BuildError::Degenerate { edge } if rim.contains(&edge)),
            "{size}: {e:?}"
        );
    }
}

/// A face of two pairs of coincident long edges and no width (an L out and back) is left out,
/// each pair made one edge: the box is the box.
#[test]
fn a_face_of_two_pairs_of_coincident_edges_that_cannot_be_read_is_left_out_and_named() {
    let s = built(&box_with_an_l_sliver());
    assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{:?}", s.notes);
    assert_eq!(slivers_dropped(&s), [2], "{:?}", s.notes);
    near(vol(&s), 6000.0);
}

/// A face that runs twice the same way round one triangle on twin edges is not a sliver,
/// though its long edges pair up, are each used by one other face and coincide: the two of a
/// pair run the same way round its loop, so it is no line out and back. Each twin's triangle
/// is a face the other way round.
#[test]
fn a_face_that_runs_twice_the_same_way_round_a_triangle_is_not_a_sliver() {
    let pts: [V; 3] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let mut w = W::default();
    let vs: Vec<(u64, V)> = pts.iter().map(|&p| (w.vertex(p), p)).collect();
    let sides: Vec<[u64; 3]> = (0..2)
        .map(|_| [0, 1, 2].map(|k| w.line_edge(vs[k], vs[(k + 1) % 3], true)))
        .collect();
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let twice: Vec<u64> = sides.iter().flatten().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&twice, true, true);
    let up = w.plane(pts[0], z, x);
    let mut faces = vec![w.face(&[bound], up, true)];
    for row in &sides {
        let back: Vec<u64> = row.iter().rev().map(|&e| w.oe(e, false)).collect();
        let bound = w.bound(&back, true, true);
        let down = w.plane(pts[0], [0.0, 0.0, -1.0], y);
        faces.push(w.face(&[bound], down, true));
    }
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('twice',(#{shell}))"));
    if let Ok(s) = try_built(&w.file_in(&[model], 1e-6, false)) {
        assert!(slivers_dropped(&s).is_empty(), "{:?}", s.notes);
    }
}

/// A degree-1 spline between two vertices at one point whose control polygon runs out 1 mm and
/// back within the first 1/64 of its span and then stays at its start: its feet on the curve
/// prove nothing (every sample is at the start), and its certified length is 2 mm, so it is
/// not a short edge, and the face it bounds with a line along it is no sliver.
#[test]
fn a_splines_excursion_between_samples_is_not_a_short_edge() {
    let mut w = W::default();
    let (p, q) = ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
    let (a, z) = (w.vertex(p), w.vertex(q));
    let poles = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    ]
    .map(|c| w.pt(c));
    let curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,1,1,2),(0.,0.0078125,0.015625,1.),.UNSPECIFIED.)",
        list(&poles)
    ));
    let spline = w.add(format!("EDGE_CURVE('',#{a},#{z},#{curve},.T.)"));
    let far = w.vertex([0.0, 5.0, 0.0]);
    let there = w.line_edge((z, q), (far, [0.0, 5.0, 0.0]), true);
    let back = w.line_edge((far, [0.0, 5.0, 0.0]), (a, p), true);
    let uses = [(spline, true), (there, true), (back, true)].map(|(e, o)| w.oe(e, o));
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('excursion',(#{shell}))"));
    if let Ok(s) = try_built(&w.file_in(&[model], 1e-6, false)) {
        assert!(slivers_dropped(&s).is_empty(), "{:?}", s.notes);
        assert_eq!(counts(&s)[2], 1, "{:?}", s.notes);
    }
}

/// A 3-turn wound strip of radius 3 with a hole between angles `a0` and `a1` and heights `z0`
/// and `z1`: the file, and the strip's area less the hole's.
fn wound_strip_with_hole(a0: f64, a1: f64, z0: f64, z1: f64) -> (Exchange, f64) {
    let (r, rise, gap, pieces) = (3.0, 0.25, 0.5, 12);
    let mut w = W::default();
    let (low_curve, [low_start, low_end]) = rising_quarters(&mut w, r, 0.0, 0.0, rise, pieces);
    let (high_curve, [high_start, high_end]) = rising_quarters(&mut w, r, 0.0, gap, rise, pieces);
    let (ls, le, hs, he) = (
        w.vertex(low_start),
        w.vertex(low_end),
        w.vertex(high_start),
        w.vertex(high_end),
    );
    let low = w.add(format!("EDGE_CURVE('',#{ls},#{le},#{low_curve},.T.)"));
    let high = w.add(format!("EDGE_CURVE('',#{hs},#{he},#{high_curve},.T.)"));
    let start = w.line_edge((ls, low_start), (hs, high_start), true);
    let end = w.line_edge((le, low_end), (he, high_end), true);
    let at = |a: f64, z: f64| [r * fmath::cos(a), r * fmath::sin(a), z];
    let (pa, pb, pc, pd) = (at(a0, z0), at(a1, z0), at(a1, z1), at(a0, z1));
    let (va, vb, vc, vd) = (w.vertex(pa), w.vertex(pb), w.vertex(pc), w.vertex(pd));
    let bottom = arc_about_z(&mut w, (va, vb), r, z0);
    let top = arc_about_z(&mut w, (vd, vc), r, z1);
    let left = w.line_edge((va, pa), (vd, pd), true);
    let right = w.line_edge((vb, pb), (vc, pc), true);
    let axis = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(r)));
    let uses = [(low, true), (end, true), (high, false), (start, false)].map(|(e, o)| w.oe(e, o));
    let hole =
        [(left, true), (top, true), (right, false), (bottom, false)].map(|(e, o)| w.oe(e, o));
    let bounds = [w.bound(&uses, true, true), w.bound(&hole, false, true)];
    let face = w.face(&bounds, cylinder, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!(
        "SHELL_BASED_SURFACE_MODEL('wound strip',(#{shell}))"
    ));
    let want = gap * r * pieces as f64 * PI / 2.0 - r * (a1 - a0) * (z1 - z0);
    (w.file_in(&[model], 1e-7, false), want)
}

/// A hole in a strip that winds three times goes on the turn of the strip it is inside: here
/// the lift follows the outer loop round its turns and the hole's pcurves are its edges' exact
/// charts at the hole's height, so the face's area is the strip's less the hole's (the pin's
/// `unwind`, `inside` and `shift_u`, which move the hole's Hermite pcurves onto its turn).
#[test]
fn a_hole_goes_on_the_turn_of_the_strip_it_is_inside() {
    let (ex, want) = wound_strip_with_hole(0.2, 0.6, 1.15, 1.45);
    let s = built(&ex);
    assert_eq!(counts(&s)[2], 1);
    near(sheet_area(&s), want);
}

/// A hole low in the strip, inside its first turn, stays on that turn.
#[test]
fn a_hole_low_in_the_strip_stays_on_the_first_turn() {
    let (ex, want) = wound_strip_with_hole(0.2, 0.6, 0.1, 0.3);
    let s = built(&ex);
    assert_eq!(counts(&s)[2], 1);
    near(sheet_area(&s), want);
}

/// The pin's `a_void_of_no_volume_is_left_out` (topology_tests.rs): a solid with a void of no
/// volume, a square at z = 5 written as two triangles on each side, all four faces round the
/// diagonal they share, as mesh converters write a flat cavity. The void bounds no material,
/// so it is left out (the pin's `drop_flat_voids`, #15018): the body is the outer cube, with
/// one note naming the void's shell.
#[test]
fn a_void_of_no_volume_is_left_out() {
    let mut w = W::default();
    let outer = box_faces(
        &mut w,
        [0.0; 3],
        [10.0; 3],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let outer = closed_shell(&mut w, &outer);
    let ps: [V; 4] = [
        [2.0, 2.0, 5.0],
        [8.0, 2.0, 5.0],
        [8.0, 8.0, 5.0],
        [2.0, 8.0, 5.0],
    ];
    let vs: Vec<(u64, V)> = ps.iter().map(|p| (w.vertex(*p), *p)).collect();
    let e01 = w.line_edge(vs[0], vs[1], true);
    let e12 = w.line_edge(vs[1], vs[2], true);
    let e23 = w.line_edge(vs[2], vs[3], true);
    let e30 = w.line_edge(vs[3], vs[0], true);
    let e02 = w.line_edge(vs[0], vs[2], true);
    let triangle = |w: &mut W, uses: [(u64, bool); 3], z: V| {
        let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        let plane = w.plane([5.0, 5.0, 5.0], z, [1.0, 0.0, 0.0]);
        w.face(&[bound], plane, true)
    };
    let (up, down) = ([0.0, 0.0, 1.0], [0.0, 0.0, -1.0]);
    let faces = [
        triangle(&mut w, [(e01, true), (e12, true), (e02, false)], up),
        triangle(&mut w, [(e02, true), (e23, true), (e30, true)], up),
        triangle(&mut w, [(e02, true), (e12, false), (e01, false)], down),
        triangle(&mut w, [(e30, false), (e23, false), (e02, false)], down),
    ];
    let inner = closed_shell(&mut w, &faces);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    near(vol(&s), 1000.0);
    assert_eq!(s.notes, [Note::FlatVoidLeftOut { shell: inner }]);
}

/// A block of 20 x 20 x 10 with `voids` flat voids on one loop of 100 points at z = 5, a
/// `POLY_LOOP` or, with `edges`, an `EDGE_LOOP`: each a shell of its own with two faces of its own,
/// one of them on the loop turned round. With `hollow` a cube of side 2 is cut out of the block too.
fn block_with_flat_voids(voids: usize, edges: bool, hollow: bool) -> Exchange {
    const POINTS: usize = 100;
    let mut w = W::default();
    let sized = |w: &mut W, lo: V, hi: V| {
        let faces = box_faces(w, lo, hi, BoxStyle::default(), &mut |_, _| Vec::new());
        closed_shell(w, &faces)
    };
    let outer = sized(&mut w, [0.0; 3], [20.0, 20.0, 10.0]);
    let at: Vec<V> = (0..POINTS)
        .map(|k| {
            let turn = TAU * k as f64 / POINTS as f64;
            [
                10.0 + 5.0 * fmath::cos(turn),
                10.0 + 5.0 * fmath::sin(turn),
                5.0,
            ]
        })
        .collect();
    let rim = if edges {
        let ends: Vec<(u64, V)> = at.iter().map(|&p| (w.vertex(p), p)).collect();
        let uses: Vec<u64> = (0..POINTS)
            .map(|k| {
                let e = w.line_edge(ends[k], ends[(k + 1) % POINTS], true);
                w.oe(e, true)
            })
            .collect();
        w.add(format!("EDGE_LOOP('',({}))", list(&uses)))
    } else {
        let points: Vec<u64> = at.iter().map(|&p| w.pt(p)).collect();
        w.add(format!("POLY_LOOP('',({}))", list(&points)))
    };
    let void = |w: &mut W, shell: u64| w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.F.)"));
    let mut shells: Vec<u64> = (0..voids)
        .map(|_| {
            let faces = [(1.0, true), (-1.0, false)].map(|(z, way)| {
                let bound = w.add(format!("FACE_OUTER_BOUND('',#{rim},{})", b(way)));
                let plane = w.plane([10.0, 10.0, 5.0], [0.0, 0.0, z], [1.0, 0.0, 0.0]);
                w.face(&[bound], plane, true)
            });
            let shell = closed_shell(&mut w, &faces);
            void(&mut w, shell)
        })
        .collect();
    if hollow {
        let shell = sized(&mut w, [1.0; 3], [3.0; 3]);
        shells.push(void(&mut w, shell));
    }
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},({}))", list(&shells)));
    w.file(&[solid])
}

/// Any number of flat voids on one loop are left out, each by name, and do not count against the
/// edge uses a body may have: they become no faces (#1837). 60 of them have 12,000 uses, past the
/// limit for a file that lists 124. The volume is the block's, less the cube cut out of it.
#[test]
fn flat_voids_on_one_loop_do_not_count_against_the_limit() {
    for (voids, edges, hollow) in [
        (1, false, false),
        (60, false, false),
        (60, true, false),
        (60, false, true),
        (240, true, true),
    ] {
        let case = format!("{voids} voids, edges {edges}, hollow {hollow}");
        let s = try_built(&block_with_flat_voids(voids, edges, hollow))
            .unwrap_or_else(|e| panic!("{case}: {e} ({})", e.name()));
        assert!(s.findings.list.is_empty(), "{case}: {:?}", s.findings.list);
        assert!(s.findings.undecided.is_empty(), "{case}");
        let (want, cut) = if hollow {
            ([3, 4, 12, 24, 16], 8.0)
        } else {
            ([2, 2, 6, 12, 8], 0.0)
        };
        assert_eq!(counts(&s), want, "{case}");
        near(vol(&s), 20.0 * 20.0 * 10.0 - cut);
        let left_out = |n: &&Note| matches!(n, Note::FlatVoidLeftOut { .. });
        assert_eq!(s.notes.iter().filter(left_out).count(), voids, "{case}");
        assert_eq!(s.notes.len(), voids, "{case}: {:?}", s.notes);
    }
}

/// A void a hair out of one plane is not flat: within the allowance (1e-7 mm here) it is
/// left out, past it the void is kept and the build refuses its two faces in one plane or
/// builds it, but never drops it.
#[test]
fn a_void_out_of_its_plane_by_more_than_the_allowance_is_not_left_out() {
    for (lift, flat) in [(5e-8, true), (1e-3, false)] {
        let mut w = W::default();
        let outer = box_faces(
            &mut w,
            [0.0; 3],
            [10.0; 3],
            BoxStyle::default(),
            &mut |_, _| Vec::new(),
        );
        let outer = closed_shell(&mut w, &outer);
        // A tetrahedron of height `lift` over a triangle at z = 5.
        let p = [
            [2.0, 2.0, 5.0],
            [8.0, 2.0, 5.0],
            [2.0, 8.0, 5.0],
            [4.0, 4.0, 5.0 + lift],
        ];
        let ids = p.map(|q| w.pt(q));
        let tri = |w: &mut W, [a, c, d]: [usize; 3]| {
            let n = cross3(sub3(p[c], p[a]), sub3(p[d], p[a]));
            let x = sub3(p[c], p[a]);
            poly_face(w, &[ids[a], ids[c], ids[d]], true, p[a], n, x)
        };
        // Wound to face into the tetrahedron: out of the material round the cavity.
        let faces = [
            tri(&mut w, [0, 1, 2]),
            tri(&mut w, [0, 3, 1]),
            tri(&mut w, [0, 2, 3]),
            tri(&mut w, [1, 3, 2]),
        ];
        let inner = closed_shell(&mut w, &faces);
        let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.T.)"));
        let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
        let ex = w.file(&[solid]);
        let left_out = try_built(&ex).is_ok_and(|s| {
            s.notes
                .iter()
                .any(|n| matches!(n, Note::FlatVoidLeftOut { .. }))
        });
        assert_eq!(left_out, flat, "lift {lift}");
    }
}

/// The pin's `tetrahedron_with_doubled_voids`: the tetrahedron of corner (0, 0, 10) and legs
/// 10 mm of `POLY_LOOP` triangles, with each of `triangles` written as a void of two faces,
/// the triangle each way round.
fn tetrahedron_with_doubled_voids(triangles: &[([usize; 3], V)]) -> (Exchange, u64) {
    let mut w = W::default();
    let points: [V; 14] = [
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [0.0, 10.0, 10.0],
        [0.0, 0.0, 20.0],
        [1.0, 1.0, 0.0],
        [4.0, 1.0, 0.0],
        [1.0, 5.0, 0.0],
        [1.0, 1.0, 11.0],
        [2.0, 1.0, 11.0],
        [1.0, 2.0, 11.0],
        [4.0, 6.0, 10.0],
        [6.0, 4.0, 10.0],
        [5.0, 6.0, 0.0],
        [8.0, 6.0, 14.0],
    ];
    let ids = points.map(|p| w.pt(p));
    let triangle = |w: &mut W, [a, c, d]: [usize; 3], normal: V| {
        let x = sub3(points[c], points[a]);
        poly_face(w, &[ids[a], ids[c], ids[d]], true, points[a], normal, x)
    };
    let outer = [
        triangle(&mut w, [0, 2, 1], [0.0, 0.0, -1.0]),
        triangle(&mut w, [0, 1, 3], [0.0, -1.0, 0.0]),
        triangle(&mut w, [0, 3, 2], [-1.0, 0.0, 0.0]),
        triangle(&mut w, [1, 2, 3], [1.0, 1.0, 1.0]),
    ];
    let voids: Vec<u64> = triangles
        .iter()
        .map(|&([a, c, d], normal)| {
            let faces = [
                triangle(&mut w, [a, c, d], normal),
                triangle(&mut w, [a, d, c], neg(normal)),
            ];
            let shell = closed_shell(&mut w, &faces);
            w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.F.)"))
        })
        .collect();
    let outer = closed_shell(&mut w, &outer);
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},({}))", list(&voids)));
    (w.file(&[solid]), solid)
}

/// The tetrahedron's faces and the kept triangles as a sheet: each face on edges and vertices
/// of its own, of area three right triangles with 10 mm legs, an equilateral triangle with
/// 10√2 mm sides and `added`, with the note naming the faces kept.
#[track_caller]
fn exterior_kept(triangles: &[([usize; 3], V)], faces: usize, added: f64) -> Built {
    let (ex, solid) = tetrahedron_with_doubled_voids(triangles);
    let s = try_built(&ex).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Sheet, "the facets are open surfaces");
    let c = counts(&s);
    assert_eq!(c[2..], [faces, 3 * faces, 3 * faces], "{c:?}");
    near(sheet_area(&s), 150.0 + 50.0 * 3f64.sqrt() + added);
    assert_eq!(s.notes, [Note::ExteriorVoidsKept { body: solid, faces }]);
    s
}

fn points_of(s: &Built) -> Vec<V> {
    s.body
        .vertices()
        .map(|v| {
            let p = v.point();
            [p.x, p.y, p.z]
        })
        .collect()
}

/// The pin's `an_exterior_doubled_void_keeps_its_facets_as_surfaces`: a triangulated file can
/// label faces below its outer shell as a doubled void. They cannot bound a cavity; the four
/// faces of the tetrahedron and the lower triangle are visible, as a sheet.
#[test]
fn an_exterior_doubled_void_keeps_its_facets_as_surfaces() {
    let s = exterior_kept(&[([4, 5, 6], [0.0, 0.0, 1.0])], 5, 6.0);
    let min_z = points_of(&s)
        .iter()
        .map(|p| p[2])
        .fold(f64::INFINITY, f64::min);
    assert!(min_z.abs() < 1e-12, "the exterior triangle is at z = 0");
}

/// The pin's `an_exterior_doubled_void_does_not_recover_an_unrelated_interior_void`: a doubled
/// triangle wholly inside the tetrahedron and touching no exterior one stays left out.
#[test]
fn an_exterior_doubled_void_does_not_recover_an_unrelated_interior_void() {
    let s = exterior_kept(
        &[([4, 5, 6], [0.0, 0.0, 1.0]), ([7, 8, 9], [0.0, 0.0, 1.0])],
        5,
        6.0,
    );
    let ps = points_of(&s);
    assert!(
        ps.iter().any(|p| p[2].abs() < 1e-12),
        "the exterior triangle is visible"
    );
    assert!(
        ps.iter().all(|p| (p[2] - 11.0).abs() > 1e-9),
        "the interior triangle stays left out"
    );
}

/// The pin's `an_exterior_doubled_void_keeps_an_edge_connected_shell_within_the_outer_bounds`:
/// a doubled triangle within the outer box that shares a side with an exterior one continues
/// the exterior sheet and is kept too.
#[test]
fn an_exterior_doubled_void_keeps_an_edge_connected_shell_within_the_outer_bounds() {
    let s = exterior_kept(
        &[
            ([10, 11, 13], [-8.0, -8.0, 8.0]),
            ([7, 8, 9], [0.0, 0.0, 1.0]),
            ([10, 11, 12], [20.0, 20.0, 2.0]),
        ],
        6,
        201f64.sqrt() + 4.0 * 3f64.sqrt(),
    );
    let ps = points_of(&s);
    assert!(
        ps.iter()
            .any(|p| sub3(*p, [8.0, 6.0, 14.0]).iter().all(|d| d.abs() < 1e-12)),
        "the connected triangle is visible"
    );
    assert!(
        ps.iter().all(|p| (p[2] - 11.0).abs() > 1e-9),
        "the interior triangle stays left out"
    );
}

/// A quarter of a rod of radius 5 and height 10 (x >= 0, y >= 0): its wall on the cylinder
/// about z and four plane faces, in a file of uncertainty 1e-6 mm (the pin's `quarter_rod`).
/// The edges named in `curveless` are written with no curve (`$`), as some exporters write an
/// edge between two faces: `"wall line"` (where the wall meets the plane y = 0, the line x = 5,
/// y = 0) and `"top arc"` (where it meets the top, the quarter circle of radius 5 at z = 10).
/// `alone` writes the wall without the plane y = 0 (an open sheet of four faces, the wall line
/// used once). With the file, the wall line's and the top arc's `EDGE_CURVE`s.
fn quarter_rod(curveless: &[&str], alone: bool) -> (Exchange, [u64; 2]) {
    let (r, h) = (5.0, 10.0);
    let mut w = W::default();
    let pts = [
        [0.0, 0.0, 0.0],
        [r, 0.0, 0.0],
        [0.0, r, 0.0],
        [0.0, 0.0, h],
        [r, 0.0, h],
        [0.0, r, h],
    ];
    let v: Vec<(u64, V)> = pts.iter().map(|&p| (w.vertex(p), p)).collect();
    let (o0, a0, b0, o1, a1, b1) = (v[0], v[1], v[2], v[3], v[4], v[5]);
    let arc = |w: &mut W, (va, _): (u64, V), (vb, _): (u64, V), z: f64, name: &str| {
        if curveless.contains(&name) {
            w.add(format!("EDGE_CURVE('',#{va},#{vb},$,.T.)"))
        } else {
            let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
            w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k},.T.)"))
        }
    };
    let a_bot = arc(&mut w, a0, b0, 0.0, "bottom arc");
    let a_top = arc(&mut w, a1, b1, h, "top arc");
    let line = |w: &mut W, a: (u64, V), b: (u64, V), name: &str| {
        if curveless.contains(&name) {
            w.add(format!("EDGE_CURVE('',#{},#{},$,.T.)", a.0, b.0))
        } else {
            w.line_edge(a, b, true)
        }
    };
    let (oa0, ob0, oa1, ob1) = (
        line(&mut w, o0, a0, ""),
        line(&mut w, o0, b0, ""),
        line(&mut w, o1, a1, ""),
        line(&mut w, o1, b1, ""),
    );
    let (oo, aa, bb) = (
        line(&mut w, o0, o1, ""),
        line(&mut w, a0, a1, "wall line"),
        line(&mut w, b0, b1, ""),
    );
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64| {
        let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        w.face(&[bound], surface, true)
    };
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let wall = face(
        &mut w,
        &[(a_bot, true), (bb, true), (a_top, false), (aa, false)],
        cyl,
    );
    let p = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let bottom = face(&mut w, &[(ob0, true), (a_bot, false), (oa0, false)], p);
    let p = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = face(&mut w, &[(oa1, true), (a_top, true), (ob1, false)], p);
    let p = w.plane([0.0; 3], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let flat_x = face(
        &mut w,
        &[(oo, true), (ob1, true), (bb, false), (ob0, false)],
        p,
    );
    let item = if alone {
        let shell = w.add(format!(
            "OPEN_SHELL('',({}))",
            list(&[wall, bottom, top, flat_x])
        ));
        w.add(format!(
            "SHELL_BASED_SURFACE_MODEL('quarter rod',(#{shell}))"
        ))
    } else {
        let p = w.plane([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let flat_y = face(
            &mut w,
            &[(oa0, true), (aa, true), (oa1, false), (oo, false)],
            p,
        );
        let shell = closed_shell(&mut w, &[wall, bottom, top, flat_y, flat_x]);
        w.add(format!("MANIFOLD_SOLID_BREP('quarter rod',#{shell})"))
    };
    (w.file_in(&[item], 1e-6, false), [aa, a_top])
}

/// Some exporters write an edge between two faces with no curve (`EDGE_CURVE('', #a, #b, $,
/// .T.)`); reading it as a reference refused the body. Its curve is where its two faces'
/// surfaces meet (the pin's `an_edge_with_no_curve_is_where_its_two_faces_meet`, PF1852): on
/// the quarter rod, the line where the wall meets the plane y = 0, and the quarter circle where
/// it meets the top. Here the closed forms give both exactly, so the rod is the one written
/// with its curves: the same counts, each rebuilt edge on its exact line or circle (the pin's
/// traced splines lie within their tolerance of them), noted, and the volume pi R^2 H / 4.
#[test]
fn an_edge_with_no_curve_is_where_its_two_faces_meet() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let (r, h) = (5.0, 10.0);
    let whole = built(&quarter_rod(&[], false).0);
    for curveless in [&["wall line"][..], &["top arc"], &["wall line", "top arc"]] {
        let (ex, [line, arc]) = quarter_rod(curveless, false);
        let b = built(&ex);
        assert_eq!(counts(&b), counts(&whole), "{curveless:?}");
        let rebuilt: Vec<u64> = b
            .notes
            .iter()
            .filter_map(|n| match n {
                Note::CurveFromFaces { edge, .. } => Some(*edge),
                _ => None,
            })
            .collect();
        assert_eq!(
            rebuilt.len(),
            curveless.len(),
            "{curveless:?}: {:?}",
            b.notes
        );
        let shape = |entity: u64| {
            let (_, e) = b.edges.iter().find(|(k, _)| *k == entity).unwrap();
            match b.body.edge(*e).unwrap().shape() {
                EdgeShape::Curve { curve, .. } => curve.clone(),
                s => panic!("{s:?}"),
            }
        };
        if curveless.contains(&"wall line") {
            assert!(rebuilt.contains(&line), "{curveless:?}");
            let Curve::Line(l) = shape(line) else {
                panic!("{curveless:?}: the wall line is no line");
            };
            for t in [-3.0, 0.0, 7.0] {
                let p = l.point(t);
                assert!(fmath::hypot(p.x - r, p.y) <= 1e-12, "{curveless:?}: {p:?}");
            }
        }
        if curveless.contains(&"top arc") {
            assert!(rebuilt.contains(&arc), "{curveless:?}");
            let Curve::Circle(c) = shape(arc) else {
                panic!("{curveless:?}: the top arc is no circle");
            };
            let f = c.frame();
            assert!((c.radius().mm() - r).abs() <= 1e-12, "{curveless:?}");
            let o = f.origin();
            assert!(fmath::hypot(o.x, o.y) <= 1e-12 && (o.z - h).abs() <= 1e-12);
            assert!(f.z().as_vec().z.abs() >= 1.0 - 1e-15, "{curveless:?}");
        }
        near(vol(&b), PI * r * r * h / 4.0);
    }
}

/// An edge with no curve whose two faces do not meet along it cannot be rebuilt: the body is
/// refused with that cause, not as an unreadable reference (the pin's
/// `an_edge_with_no_curve_whose_faces_do_not_meet_is_refused_with_its_cause`). Here the wall
/// line runs between the wall and a plane y = -1, which misses both its vertices by 1 mm; and
/// an edge with no curve that one face alone uses has no second face to be found from.
#[test]
fn an_edge_with_no_curve_whose_faces_do_not_meet_is_refused_with_its_cause() {
    use scx_step::{Apart, Curveless};
    let (r, h) = (5.0, 10.0);
    let mut w = W::default();
    let (va, vb) = (w.vertex([r, 0.0, 0.0]), w.vertex([r, 0.0, h]));
    let (vc, vd) = (w.vertex([0.0, r, 0.0]), w.vertex([0.0, r, h]));
    let shared = w.add(format!("EDGE_CURVE('',#{va},#{vb},$,.T.)"));
    let k0 = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
    let bottom = w.add(format!("EDGE_CURVE('',#{va},#{vc},#{k0},.T.)"));
    let k1 = w.circle([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
    let top = w.add(format!("EDGE_CURVE('',#{vb},#{vd},#{k1},.T.)"));
    let side = w.line_edge((vc, [0.0, r, 0.0]), (vd, [0.0, r, h]), true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let uses = [
        w.oe(bottom, true),
        w.oe(side, true),
        w.oe(top, false),
        w.oe(shared, false),
    ];
    let bound = w.bound(&uses, true, true);
    let wall = w.face(&[bound], cyl, true);
    let (ve, vf) = (w.vertex([0.0, 0.0, 0.0]), w.vertex([0.0, 0.0, h]));
    let lo = w.line_edge((ve, [0.0; 3]), (va, [r, 0.0, 0.0]), true);
    let hi = w.line_edge((vf, [0.0, 0.0, h]), (vb, [r, 0.0, h]), true);
    let axis = w.line_edge((ve, [0.0; 3]), (vf, [0.0, 0.0, h]), true);
    let uses = [
        w.oe(lo, true),
        w.oe(shared, true),
        w.oe(hi, false),
        w.oe(axis, false),
    ];
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([0.0, -1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let flat = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{wall},#{flat}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('apart',(#{shell}))"));
    let e = try_built(&w.file_in(&[model], 1e-6, false)).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Curveless {
                edge,
                cause: Curveless::Apart {
                    faces,
                    why: Apart::VertexOff { face, distance },
                },
            } if edge == shared && faces == [wall, flat] && face == flat && (distance - 1.0).abs() <= 1e-12
        ),
        "{e:?}"
    );
    assert_eq!(e.name(), "step_curveless_edge");
    assert!(
        e.to_string()
            .contains("an edge with no curve whose faces do not meet along it"),
        "{e}"
    );

    let (ex, [line, _]) = quarter_rod(&["wall line"], true);
    let e = try_built(&ex).unwrap_err();
    assert!(
        matches!(e, BuildError::Curveless { edge, cause: Curveless::Faces(1) } if edge == line),
        "{e:?}"
    );
    assert!(
        e.to_string()
            .contains("an edge with no curve that only one face uses"),
        "{e}"
    );
}

/// A cone frustum (bottom radius 20, top radius 10, height 10, in a file stating 1e-6 mm) whose
/// rims are each two half circles (the pin's `half_rim_frustum`, #26237). The halves of the top
/// rim named in `curveless` (0: from +x to -x, 1: back) are written with no curve (`$`); the
/// top is the plane through z = 10 with normal `top_normal`. With the file, the top rim's
/// `EDGE_CURVE`s.
fn half_rim_frustum(curveless: &[usize], top_normal: V) -> (Exchange, [u64; 2]) {
    let (big, small, h) = (20.0, 10.0, 10.0);
    let mut w = W::default();
    let vb = [w.vertex([big, 0.0, 0.0]), w.vertex([-big, 0.0, 0.0])];
    let vt = [w.vertex([small, 0.0, h]), w.vertex([-small, 0.0, h])];
    let cb = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], big);
    let ct = w.circle([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], small);
    let b1 = w.add(format!("EDGE_CURVE('',#{},#{},#{cb},.T.)", vb[0], vb[1]));
    let b2 = w.add(format!("EDGE_CURVE('',#{},#{},#{cb},.T.)", vb[1], vb[0]));
    let top = |k: usize| {
        if curveless.contains(&k) {
            "$".to_string()
        } else {
            format!("#{ct}")
        }
    };
    let t1 = w.add(format!(
        "EDGE_CURVE('',#{},#{},{},.T.)",
        vt[0],
        vt[1],
        top(0)
    ));
    let t2 = w.add(format!(
        "EDGE_CURVE('',#{},#{},{},.T.)",
        vt[1],
        vt[0],
        top(1)
    ));
    let (o, d) = (w.pt([big, 0.0, 0.0]), w.dir([small - big, 0.0, h]));
    let v = w.add(format!("VECTOR('',#{d},1.)"));
    let l = w.add(format!("LINE('',#{o},#{v})"));
    let seam = w.add(format!("EDGE_CURVE('',#{},#{},#{l},.T.)", vb[0], vt[0]));
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64| {
        let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        w.face(&[bound], surface, true)
    };
    let bottom = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let lid = w.plane([0.0, 0.0, h], top_normal, [1.0, 0.0, 0.0]);
    let axis = w.axis([0.0, 0.0, h], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let cone = w.add(format!(
        "CONICAL_SURFACE('',#{axis},{},{})",
        real(small),
        real(fmath::atan((big - small) / h))
    ));
    let faces = [
        face(&mut w, &[(b2, false), (b1, false)], bottom),
        face(&mut w, &[(t1, true), (t2, true)], lid),
        face(
            &mut w,
            &[
                (b1, true),
                (b2, true),
                (seam, true),
                (t2, false),
                (t1, false),
                (seam, false),
            ],
            cone,
        ),
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('frustum',#{shell})"));
    (w.file_in(&[solid], 1e-6, false), [t1, t2])
}

/// A cone frustum ([`half_rim_frustum`]) whose rims are each two half circles, one half of the
/// top rim written with no curve (the pin's
/// `a_half_rim_with_no_curve_between_opposite_vertices_is_the_half_its_loops_leave`, #26237).
/// The half rim's two vertices lie at the ends of a diameter, so both halves of the circle where
/// the cone meets the top plane join them: only the loops say which half is meant, the other
/// half being the top's other edge. The frustum reads closed with 3 faces, each top half on its
/// own side of the diameter on the exact circle, and the volume pi h (R^2 + R r + r^2) / 3 =
/// 7000 pi / 3, whichever half has no curve.
#[test]
fn a_half_rim_with_no_curve_between_opposite_vertices_is_the_half_its_loops_leave() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let (big, small, h) = (20.0, 10.0, 10.0);
    let volume = PI * h * (big * big + big * small + small * small) / 3.0;
    for curveless in [None, Some(0), Some(1)] {
        let (ex, tops) = half_rim_frustum(curveless.as_slice(), [0.0, 0.0, 1.0]);
        let b = try_built(&ex).unwrap_or_else(|e| panic!("{curveless:?}: {e} ({})", e.name()));
        assert!(
            b.findings.list.is_empty(),
            "{curveless:?}: {:?}",
            b.findings.list
        );
        let rebuilt = b
            .notes
            .iter()
            .filter(|n| matches!(n, Note::CurveFromFaces { .. }))
            .count();
        assert_eq!(
            rebuilt,
            usize::from(curveless.is_some()),
            "{curveless:?}: {:?}",
            b.notes
        );
        assert_eq!(counts(&b), [2, 2, 3, 5, 4], "{curveless:?}");
        let mut sides = Vec::new();
        for entity in tops {
            let (_, e) = b.edges.iter().find(|(k, _)| *k == entity).unwrap();
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = b.body.edge(*e).unwrap().shape()
            else {
                panic!("{curveless:?}: top edge #{entity} is no circle");
            };
            let f = c.frame();
            let o = f.origin();
            assert!((c.radius().mm() - small).abs() <= 1e-12, "{curveless:?}");
            assert!(fmath::hypot(o.x, o.y) <= 1e-12 && (o.z - h).abs() <= 1e-12);
            assert!(f.z().as_vec().z.abs() >= 1.0 - 1e-15, "{curveless:?}");
            sides.push(c.point(interval.mid()).y);
        }
        sides.sort_by(f64::total_cmp);
        assert!(
            matches!(sides.as_slice(), [a, b] if *a < -small + 1e-9 && *b > small - 1e-9),
            "{curveless:?}: {sides:?}"
        );
        let v = vol(&b);
        assert!(
            (v - volume).abs() < 1e-6 * volume,
            "{curveless:?}: volume {v} vs {volume}"
        );
    }
}

/// Loops that do not prove which half of a closed intersection an edge with no curve is are
/// no evidence (the pin's `a_closed_intersection_refuses_unproved_loop_coverage`, #26237). With
/// both halves of the top rim written with no curve, neither gives the other: the half falls
/// to the tangent's lean (the pin's trace, owed as its retry, RD87), which the opposite
/// vertices leave undecided, and the edge is refused as one whose faces do not meet along it.
/// With the top plane tilted by 1e-3 the other half's circle has its ends on the top but its
/// middle 0.01 mm off it: it proves nothing, and the body is not built (the pin refuses it at
/// the trace; here the cone face waits).
#[test]
fn a_closed_intersection_refuses_unproved_loop_coverage() {
    let (ex, _) = half_rim_frustum(&[0, 1], [0.0, 0.0, 1.0]);
    let e = try_built(&ex).map(|b| b.notes).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Curveless {
                cause: scx_step::Curveless::Apart {
                    why: scx_step::Apart::EitherWay,
                    ..
                },
                ..
            }
        ),
        "{e:?}"
    );
    assert!(
        e.to_string()
            .contains("an edge with no curve whose faces do not meet along it"),
        "{e}"
    );
    // Tilted, the other half proves nothing and the lean takes the shorter arc, the other
    // half's own side: the cone's loop then runs that side twice and the body is not built.
    let tilted = [0.0, 1e-3, 1.0];
    let e = try_built(&half_rim_frustum(&[0], tilted).0)
        .map(|b| b.notes)
        .unwrap_err();
    assert!(matches!(e, BuildError::Pending { .. }), "{e:?}");
}

/// A 40 x 30 x 10 mm block with a pocket `depth` deep over x 10..30, y 10..20, its corners
/// rounded at `round` (0 for sharp), written as some writers write a step they find too shallow
/// to matter: the pocket's side walls left out, its floor (the plane z = 10 - depth) bounded by
/// the edges of the top's hole themselves, which lie in z = 10 (the pin's
/// `pocket_without_walls`).
fn pocket_without_walls(depth: f64, round: f64) -> Exchange {
    use std::f64::consts::FRAC_PI_2;
    let mut w = W::default();
    let (x0, x1, y0, y1, h) = (10.0, 30.0, 10.0, 20.0, 10.0);
    let corners = [
        ([x1 - round, y0 + round], -FRAC_PI_2),
        ([x1 - round, y1 - round], 0.0),
        ([x0 + round, y1 - round], FRAC_PI_2),
        ([x0 + round, y0 + round], PI),
    ];
    let at = |c: [f64; 2], a: f64| {
        [
            c[0] + round * fmath::cos(a),
            c[1] + round * fmath::sin(a),
            h,
        ]
    };
    let mut points = Vec::new();
    for (c, a) in corners {
        points.push(at(c, a));
        if round > 0.0 {
            points.push(at(c, a + FRAC_PI_2));
        }
    }
    let vs: Vec<(u64, V)> = points.iter().map(|&p| (w.vertex(p), p)).collect();
    let n = vs.len();
    let mut rim = Vec::new();
    for k in 0..n {
        let (a, b) = (vs[k], vs[(k + 1) % n]);
        let e = if round > 0.0 && k % 2 == 0 {
            let (c, _) = corners[k / 2];
            let circle = w.circle([c[0], c[1], h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], round);
            w.add(format!("EDGE_CURVE('',#{},#{},#{circle},.T.)", a.0, b.0))
        } else {
            w.line_edge(a, b, true)
        };
        rim.push(e);
    }
    let mut faces = box_faces(
        &mut w,
        [0.0; 3],
        [40.0, 30.0, h],
        BoxStyle::default(),
        &mut |w, sign| {
            if sign < 0.0 {
                return Vec::new();
            }
            let oes: Vec<u64> = rim.iter().rev().map(|&e| w.oe(e, false)).collect();
            vec![w.bound(&oes, false, true)]
        },
    );
    let oes: Vec<u64> = rim.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let floor = w.plane([x0, y0, h - depth], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    faces.push(w.face(&[bound], floor, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('pocket',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// The walls a file's floor gets back: the [`Note::WallsRebuilt`] walls, summed.
fn walls_rebuilt(b: &Built) -> usize {
    b.notes
        .iter()
        .filter_map(|n| match n {
            Note::WallsRebuilt { walls, .. } => Some(*walls),
            _ => None,
        })
        .sum()
}

/// A shallow step whose walls the file leaves out, its floor bounded by the edges of the face
/// above it 0.1 mm or more off the floor, past what any raise covers in a 40 mm block (the
/// body's size over 1000): the floor was refused. The walls are built again along the floor's
/// normal, so the solid is closed with exact geometry (nothing raised) and passes the check;
/// its volume is the formula's, by the divergence theorem V = sum z n_z dA (the walls are
/// vertical: they add nothing whether written or not): 40 * 30 * 10 - depth * A, A the pocket's
/// area, 20 * 10 - (4 - pi) round^2 with its corners rounded (the pin's
/// `a_pocket_whose_side_walls_the_file_leaves_out_gets_them_back`). The pin reads the 0.1 mm
/// pocket with its floor's edges raised to 0.15 mm, under its own largest tolerance; here it
/// gets its walls as the deeper ones do.
#[test]
fn a_pocket_whose_side_walls_the_file_leaves_out_gets_them_back() {
    for (depth, round, walls) in [
        (0.5, 0.0, 4),
        (2.0, 0.0, 4),
        (0.5, 2.0, 8),
        (1.0, 3.0, 8),
        (0.1, 0.0, 4),
    ] {
        let case = format!("depth {depth}, corners {round}");
        let b = built(&pocket_without_walls(depth, round));
        let rim = if round > 0.0 { 8 } else { 4 };
        assert_eq!(walls_rebuilt(&b), walls, "{case}: {:?}", b.notes);
        assert!(b.raised.is_empty(), "{case}: {:?}", b.raised);
        // One region and its two shells; the block's 6 faces, the floor and its walls; the
        // block's 12 edges, the rim, its copy on the floor and a rise at each moved vertex.
        assert_eq!(
            counts(&b),
            [2, 2, 7 + walls, 12 + 3 * rim, 8 + 2 * rim],
            "{case}"
        );
        let expected = 40.0 * 30.0 * 10.0 - depth * (200.0 - (4.0 - PI) * round * round);
        near(vol(&b), expected);
    }
}

/// A step deeper than the walls built again (5 mm at most, the pin's `MAX_WALL_HEIGHT`) is no
/// wall left out: its floor keeps the refusal (the pin's
/// `a_floor_further_off_than_a_shallow_step_keeps_its_refusal`).
#[test]
fn a_floor_further_off_than_a_shallow_step_keeps_its_refusal() {
    let e = try_built(&pocket_without_walls(6.0, 0.0)).unwrap_err();
    assert!(matches!(e, BuildError::GapPastBody { .. }), "{e}");
}

/// The block of [`pocket_without_walls`] with a round pocket of radius 5 about (20, 15), `depth`
/// deep, its wall left out: the floor's one edge is the top's closed circle.
fn round_pocket_without_wall(depth: f64) -> Exchange {
    let mut w = W::default();
    let h = 10.0;
    let v = w.vertex([25.0, 15.0, h]);
    let circle = w.circle([20.0, 15.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"));
    let mut faces = box_faces(
        &mut w,
        [0.0; 3],
        [40.0, 30.0, h],
        BoxStyle::default(),
        &mut |w, sign| {
            if sign < 0.0 {
                return Vec::new();
            }
            let oe = w.oe(rim, false);
            vec![w.bound(&[oe], false, true)]
        },
    );
    let oe = w.oe(rim, true);
    let bound = w.bound(&[oe], true, true);
    let floor = w.plane([20.0, 15.0, h - depth], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    faces.push(w.face(&[bound], floor, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('round pocket',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// A round pocket whose wall the file leaves out gets it back as a band of the cylinder about
/// the floor's normal through its rim: one closed solid of 8 faces, 40 * 30 * 10 - depth * 25 pi
/// (the pin's `a_round_pocket_whose_wall_the_file_leaves_out_gets_it_back`).
#[test]
fn a_round_pocket_whose_wall_the_file_leaves_out_gets_it_back() {
    for depth in [0.5, 3.0] {
        let b = built(&round_pocket_without_wall(depth));
        assert_eq!(walls_rebuilt(&b), 1, "{depth}: {:?}", b.notes);
        assert!(b.raised.is_empty(), "{depth}: {:?}", b.raised);
        assert_eq!(counts(&b)[..3], [2, 2, 8], "{depth}");
        near(vol(&b), 12000.0 - depth * 25.0 * PI);
    }
}

/// A rod of radius 10 about z from z = 0 to 30 with a flat `depth` deep cut in it from z = 10 to
/// 20 (the plane x = depth - 10), its two end walls (each a circular segment in z = 10 and
/// z = 20) left out: the flat is bounded by the rod's lines along it and by the rod's own arcs
/// at its ends, which lie up to `depth` off it (the pin's `flat_without_end_walls`).
fn flat_without_end_walls(depth: f64) -> Exchange {
    let mut w = W::default();
    let (r, l) = (10.0, 30.0);
    let (x, c) = (r - depth, (r * r - (r - depth) * (r - depth)).sqrt());
    let circle = |w: &mut W, z: f64| w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
    // The rims, each one closed edge from (r, 0) round counter-clockwise about +z.
    let rims: Vec<u64> = [0.0, l]
        .into_iter()
        .map(|z| {
            let v = w.vertex([r, 0.0, z]);
            let k = circle(&mut w, z);
            w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
        })
        .collect();
    // The window, about the angle pi: A (y c, z 10), B (c, 20), C (-c, 20), D (-c, 10).
    let corner = |y: f64, z: f64| [-x, y, z];
    let [a, bb, cc, d] = [
        corner(c, 10.0),
        corner(c, 20.0),
        corner(-c, 20.0),
        corner(-c, 10.0),
    ]
    .map(|p| (w.vertex(p), p));
    let ab = w.line_edge(a, bb, true);
    let cd = w.line_edge(cc, d, true);
    let k20 = circle(&mut w, 20.0);
    let bc = w.add(format!("EDGE_CURVE('',#{},#{},#{k20},.T.)", bb.0, cc.0));
    let k10 = circle(&mut w, 10.0);
    let ad = w.add(format!("EDGE_CURVE('',#{},#{},#{k10},.T.)", a.0, d.0));
    let mut faces = Vec::new();
    for (k, z) in [0.0, l].into_iter().enumerate() {
        let plane = w.plane([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let oe = w.oe(rims[k], k == 1);
        let bound = w.bound(&[oe], true, true);
        faces.push(w.face(&[bound], plane, k == 1));
    }
    let rod = {
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)))
    };
    let (bottom, top) = (w.oe(rims[0], true), w.oe(rims[1], false));
    let window = [
        w.oe(ab, true),
        w.oe(bc, true),
        w.oe(cd, true),
        w.oe(ad, false),
    ];
    let bounds = [
        w.bound(&[bottom], true, true),
        w.bound(&[top], false, true),
        w.bound(&window, false, true),
    ];
    faces.push(w.face(&bounds, rod, true));
    let flat = w.plane([-x, 0.0, 15.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    let around = [
        w.oe(ab, false),
        w.oe(ad, true),
        w.oe(cd, false),
        w.oe(bc, false),
    ];
    let bound = w.bound(&around, true, true);
    faces.push(w.face(&[bound], flat, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('flat',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// A flat cut in a rod of radius 10, its two end walls (circular segments) left out so the
/// flat is bounded by the rod's arcs, which lie up to `depth` off it: the flat was refused.
/// Each end wall is built again in the arc's own plane, between the arc and its chord on the
/// flat. Volume: the rod, pi r^2 30, less the flat's 10 mm of circular segment of height d,
/// r^2 acos((r - d) / r) - (r - d) sqrt(2 r d - d^2) (the pin's
/// `a_flat_on_a_rod_whose_end_walls_the_file_leaves_out_gets_them_back`).
#[test]
fn a_flat_on_a_rod_whose_end_walls_the_file_leaves_out_gets_them_back() {
    for depth in [0.5, 1.5] {
        let b = built(&flat_without_end_walls(depth));
        assert_eq!(walls_rebuilt(&b), 2, "{depth}: {:?}", b.notes);
        assert!(b.raised.is_empty(), "{depth}: {:?}", b.raised);
        assert_eq!(counts(&b)[..3], [2, 2, 6], "{depth}");
        let r: f64 = 10.0;
        let segment = r * r * fmath::acos((r - depth) / r)
            - (r - depth) * (2.0 * r * depth - depth * depth).sqrt();
        near(vol(&b), PI * r * r * 30.0 - 10.0 * segment);
    }
}

/// A full-turn circle edge of radius `r` at height `z` about the z axis, its one vertex at the
/// end of `x` (a unit vector in the plane).
fn ring_about_z(w: &mut W, r: f64, z: f64, x: V) -> u64 {
    let v = w.vertex([r * x[0], r * x[1], z]);
    let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], x, r);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
}

/// A grooved shaft (r 10, z 0..20, its groove r 6 over z 8..12) whose two lands are written as
/// one cylinder face of four full-turn circle loops, out of order, the top rim's vertex a half
/// turn round from the others (the pin's
/// `a_grooved_shaft_with_two_lands_in_one_cylinder_face_splits_and_closes`, #25900).
fn grooved_shaft_lands_in_one_face() -> Exchange {
    let mut w = W::default();
    let (r, rg) = (10.0, 6.0);
    let x = [1.0, 0.0, 0.0];
    let e0 = ring_about_z(&mut w, r, 0.0, x);
    let e1 = ring_about_z(&mut w, r, 8.0, x);
    let e2 = ring_about_z(&mut w, r, 12.0, x);
    let e3 = ring_about_z(&mut w, r, 20.0, [-1.0, 0.0, 0.0]);
    let g0 = ring_about_z(&mut w, rg, 8.0, x);
    let g1 = ring_about_z(&mut w, rg, 12.0, x);
    let up = [0.0, 0.0, 1.0];
    let plane = |w: &mut W, z: f64| w.plane([0.0, 0.0, z], up, x);
    let cylinder = |w: &mut W, r: f64| {
        let a = w.axis([0.0; 3], up, x);
        w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)))
    };
    let mut faces = Vec::new();
    // Each bound runs counter-clockwise about the face's outward normal.
    let disc = |w: &mut W, z: f64, e: u64, top: bool| {
        let s = plane(w, z);
        let oe = w.oe(e, top);
        let bound = w.bound(&[oe], true, true);
        w.face(&[bound], s, top)
    };
    faces.push(disc(&mut w, 0.0, e0, false));
    faces.push(disc(&mut w, 20.0, e3, true));
    // The groove's shoulders: z 8 facing up, z 12 facing down.
    for (z, rim, inner, upward) in [(8.0, e1, g0, true), (12.0, e2, g1, false)] {
        let s = plane(&mut w, z);
        let (o, i) = (w.oe(rim, upward), w.oe(inner, !upward));
        let (bo, bi) = (w.bound(&[o], true, true), w.bound(&[i], false, true));
        faces.push(w.face(&[bo, bi], s, upward));
    }
    let floor = cylinder(&mut w, rg);
    let (lo, hi) = (w.oe(g0, true), w.oe(g1, false));
    let (blo, bhi) = (w.bound(&[lo], false, true), w.bound(&[hi], false, true));
    faces.push(w.face(&[blo, bhi], floor, true));
    let lands = cylinder(&mut w, r);
    let mut bounds = Vec::new();
    for (e, o) in [(e2, true), (e0, true), (e3, false), (e1, false)] {
        let oe = w.oe(e, o);
        bounds.push(w.bound(&[oe], false, true));
    }
    faces.push(w.face(&bounds, lands, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('grooved shaft',#{shell})"));
    w.file_in(&[solid], 1e-6, false)
}

/// The two lands written as one face are one face each: seven faces, the face's key on both,
/// noted, and the shaft's volume pi (r^2 (h - g) + rg^2 g) = 1744 pi.
#[test]
fn a_grooved_shaft_with_two_lands_in_one_cylinder_face_splits_and_closes() {
    let b = built(&grooved_shaft_lands_in_one_face());
    let split: Vec<usize> = b
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::BandsSplit { bands, .. } => Some(*bands),
            _ => None,
        })
        .collect();
    assert_eq!(split, [2], "{:?}", b.notes);
    assert_eq!(counts(&b)[..3], [2, 2, 7]);
    near(vol(&b), 1744.0 * PI);
}

/// A rod (r 5, h 10) whose top rim's back half the file writes twice: the top face's arc of
/// the rim, and the side's arc of a circle through the same two vertices that bulges `w`
/// outside it, the lens between them a face of its own on the top's plane (the pin's
/// `collapse_coincident_pairs` shape). With the `EDGE_CURVE` of the rim's back half.
fn rod_with_a_lens_on_its_rim(w: f64) -> (Exchange, u64) {
    let mut w_ = W::default();
    let w0 = &mut w_;
    let (r, h) = (5.0, 10.0);
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (pp, qp) = ([r, 0.0, h], [-r, 0.0, h]);
    let (p, q) = (w0.vertex(pp), w0.vertex(qp));
    let vb = w0.vertex([r, 0.0, 0.0]);
    let kb = w0.circle([0.0; 3], up, x, r);
    let e0 = w0.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let kt = w0.circle([0.0, 0.0, h], up, x, r);
    let front = w0.add(format!("EDGE_CURVE('',#{q},#{p},#{kt},.T.)"));
    let back = w0.add(format!("EDGE_CURVE('',#{p},#{q},#{kt},.T.)"));
    // The circle through p and q whose top is at r + w: centre (0, c), radius r + w - c.
    let c = ((r + w) * (r + w) - r * r) / (2.0 * (r + w));
    let rb = (r * r + c * c).sqrt();
    let kl = w0.circle([0.0, c, h], up, [r / rb, -c / rb, 0.0], rb);
    let bulge = w0.add(format!("EDGE_CURVE('',#{p},#{q},#{kl},.T.)"));
    let mut faces = Vec::new();
    let s = w0.plane([0.0; 3], [0.0, 0.0, -1.0], x);
    let o = w0.oe(e0, false);
    let bd = w0.bound(&[o], true, true);
    faces.push(w0.face(&[bd], s, true));
    let s = w0.plane([0.0, 0.0, h], up, x);
    let (a, b) = (w0.oe(back, true), w0.oe(front, true));
    let bd = w0.bound(&[a, b], true, true);
    faces.push(w0.face(&[bd], s, true));
    let (a, b) = (w0.oe(bulge, true), w0.oe(back, false));
    let bd = w0.bound(&[a, b], true, true);
    faces.push(w0.face(&[bd], s, true));
    let ax = w0.axis([0.0; 3], up, x);
    let s = w0.add(format!("CYLINDRICAL_SURFACE('',#{ax},{})", real(r)));
    let o = w0.oe(e0, true);
    let lo = w0.bound(&[o], false, true);
    let (a, b) = (w0.oe(bulge, false), w0.oe(front, false));
    let hi = w0.bound(&[a, b], false, true);
    faces.push(w0.face(&[lo, hi], s, true));
    let shell = closed_shell(w0, &faces);
    let solid = w_.add(format!("MANIFOLD_SOLID_BREP('lens rod',#{shell})"));
    (w_.file_in(&[solid], 1e-4, false), back)
}

fn lenses(b: &Built) -> Vec<(u64, u64, u64)> {
    b.notes
        .iter()
        .filter_map(|n| match n {
            Note::LensDropped { face, kept, gone } => Some((*face, *kept, *gone)),
            _ => None,
        })
        .collect()
}

/// A lens wider than the zone and within the file's uncertainty (1e-4 mm) is left out and
/// its two edges made one, the arc on the rod's cylinder kept: the rod as if written with one
/// rim, three faces, nothing found, the cylinder's volume (the pin's
/// `collapse_coincident_pairs`, which drops it because SMLib's check fails it; scx's check
/// fails it too, as two edges within their accuracies of each other). Narrower than the zone
/// it is a sliver, as before.
#[test]
fn a_lens_between_two_rim_edges_within_the_uncertainty_is_left_out() {
    for w in [2e-5, 5e-5, 9e-5, 1.5e-4] {
        let (ex, back) = rod_with_a_lens_on_its_rim(w);
        let b = built(&ex);
        let dropped = lenses(&b);
        assert!(
            matches!(dropped.as_slice(), [(_, kept, _)] if *kept == back),
            "{w}: {dropped:?} {:?}",
            b.notes
        );
        assert_eq!(counts(&b), [2, 2, 3, 4, 3], "{w}");
        assert!(b.raised.is_empty(), "{w}: {:?}", b.raised);
        near(vol(&b), 250.0 * PI);
    }
    let b = built(&rod_with_a_lens_on_its_rim(5e-6).0);
    assert!(lenses(&b).is_empty());
    assert!(
        b.notes
            .iter()
            .any(|n| matches!(n, Note::SliverDropped { pairs: 1, .. }))
    );
}

/// A lens wider than twice the file's uncertainty (5e-4 mm) is a face, kept as written.
#[test]
fn a_lens_wider_than_the_uncertainty_is_kept() {
    // The side's edge, 0.5 mm off the cylinder, is raised to cover it, which also takes the
    // two edges within their accuracies of each other (found): the pin's read keeps the face
    // the same way.
    let b = try_built(&rod_with_a_lens_on_its_rim(5e-4).0).unwrap();
    assert!(lenses(&b).is_empty(), "{:?}", b.notes);
    assert_eq!(counts(&b)[2], 4);
}

/// The stepped block of #25731, written at an uncertainty of 1e-5 mm: the section (0,0) (10,0)
/// (10,2) (5,2) (5,1) (0,1) in (y, z), extruded from x = 0 to 10, so 15 mm² × 10 = 150 mm³. With
/// `lens` the radius of a circular arc: the step face (y = 5) meets the lower top face (z = 1)
/// along an edge that, between x = 4.9999 and 5, is two edges between the same two vertices, a
/// line the top face uses and that arc (in y = 5, bulging up by its sagitta) the step face uses,
/// and a face of the plane y = 5 between them. Without, one plain edge (the pin's
/// `stepped_block`).
fn stepped_block(lens: Option<f64>) -> Exchange {
    use std::collections::HashMap;
    let mut w = W::default();
    let section = [
        ("A", 0.0, 0.0),
        ("B", 10.0, 0.0),
        ("C", 10.0, 2.0),
        ("D", 5.0, 2.0),
        ("E", 5.0, 1.0),
        ("F", 0.0, 1.0),
    ];
    let mut verts: HashMap<String, (u64, V)> = HashMap::new();
    for (x, tag) in [(0.0, "0"), (10.0, "1")] {
        for (n, y, z) in section {
            let p = [x, y, z];
            verts.insert(format!("{n}{tag}"), (w.vertex(p), p));
        }
    }
    let (x1, x2) = (4.9999, 5.0);
    if lens.is_some() {
        for (n, x) in [("V1", x1), ("V2", x2)] {
            let p = [x, 5.0, 1.0];
            verts.insert(n.to_string(), (w.vertex(p), p));
        }
    }
    let v = |n: &str| verts[n];
    let key = |a: &str, b: &str| {
        if a < b {
            format!("{a}-{b}")
        } else {
            format!("{b}-{a}")
        }
    };
    // Each edge by its key: the vertex it starts at, and its entity.
    let mut edges: HashMap<String, (String, u64)> = HashMap::new();
    let mut line = |w: &mut W, a: &str, b: &str, k: String| {
        let e = w.line_edge(v(a), v(b), true);
        edges.insert(k, (a.to_string(), e));
    };
    for i in 0..6 {
        let (n, m) = (section[i].0, section[(i + 1) % 6].0);
        for t in ["0", "1"] {
            let (a, b) = (format!("{n}{t}"), format!("{m}{t}"));
            line(&mut w, &a, &b, key(&a, &b));
        }
    }
    for (n, ..) in section {
        if n == "E" && lens.is_some() {
            continue;
        }
        let (a, b) = (format!("{n}0"), format!("{n}1"));
        line(&mut w, &a, &b, key(&a, &b));
    }
    if let Some(r) = lens {
        line(&mut w, "E0", "V1", key("E0", "V1"));
        line(&mut w, "V2", "E1", key("V2", "E1"));
        line(&mut w, "V1", "V2", "lens-line".into());
        // The circle in y = 5 through V1 and V2, centred below them, run over the top from V1
        // to V2 (about +y, from +z towards +x).
        let half = 0.5 * (x2 - x1);
        let centre = [0.5 * (x1 + x2), 5.0, 1.0 - (r * r - half * half).sqrt()];
        let circle = w.circle(centre, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], r);
        let (va, vb) = (v("V1").0, v("V2").0);
        let e = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{circle},.T.)"));
        edges.insert("lens-arc".into(), ("V1".into(), e));
    }
    let mut faces = Vec::new();
    // A planar face through the named vertices, `outward` its normal; `special` names the edge
    // between V1 and V2 where the face uses one.
    let face = |w: &mut W, names: &[String], outward: V, origin: V, special: Option<&str>| {
        let pts: Vec<V> = names.iter().map(|n| v(n).1).collect();
        let mut nw = [0.0; 3];
        for (i, p) in pts.iter().enumerate() {
            let q = pts[(i + 1) % pts.len()];
            nw[0] += (p[1] - q[1]) * (p[2] + q[2]);
            nw[1] += (p[2] - q[2]) * (p[0] + q[0]);
            nw[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        let mut names = names.to_vec();
        if nw[0] * outward[0] + nw[1] * outward[1] + nw[2] * outward[2] < 0.0 {
            names.reverse();
        }
        let mut oes = Vec::new();
        for (i, a) in names.iter().enumerate() {
            let b = &names[(i + 1) % names.len()];
            let k = match special {
                Some(s) if key(a, b) == key("V1", "V2") => s.to_string(),
                _ => key(a, b),
            };
            let (start, e) = edges[&k].clone();
            oes.push(w.oe(e, &start == a));
        }
        let bound = w.bound(&oes, true, true);
        let reference = if outward[0].abs() < 0.5 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let plane = w.plane(origin, outward, reference);
        w.face(&[bound], plane, true)
    };
    let names = |ns: &[&str]| ns.iter().map(|n| n.to_string()).collect::<Vec<_>>();
    let side = |a: &str, b: &str| {
        vec![
            format!("{a}0"),
            format!("{a}1"),
            format!("{b}1"),
            format!("{b}0"),
        ]
    };
    let ends = |t: &str| {
        section
            .iter()
            .map(|s| format!("{}{t}", s.0))
            .collect::<Vec<_>>()
    };
    faces.push(face(&mut w, &ends("0"), [-1.0, 0.0, 0.0], [0.0; 3], None));
    faces.push(face(
        &mut w,
        &ends("1"),
        [1.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        None,
    ));
    faces.push(face(
        &mut w,
        &side("A", "B"),
        [0.0, 0.0, -1.0],
        [0.0; 3],
        None,
    ));
    faces.push(face(
        &mut w,
        &side("B", "C"),
        [0.0, 1.0, 0.0],
        [0.0, 10.0, 0.0],
        None,
    ));
    faces.push(face(
        &mut w,
        &side("C", "D"),
        [0.0, 0.0, 1.0],
        [0.0, 10.0, 2.0],
        None,
    ));
    if lens.is_some() {
        let step = names(&["D0", "E0", "V1", "V2", "E1", "D1"]);
        faces.push(face(
            &mut w,
            &step,
            [0.0, -1.0, 0.0],
            [0.0, 5.0, 2.0],
            Some("lens-arc"),
        ));
        let top = names(&["E0", "F0", "F1", "E1", "V2", "V1"]);
        faces.push(face(
            &mut w,
            &top,
            [0.0, 0.0, 1.0],
            [0.0, 5.0, 1.0],
            Some("lens-line"),
        ));
        // Line V1 to V2, arc back.
        let (l, a) = (edges["lens-line"].1, edges["lens-arc"].1);
        let oes = [w.oe(l, true), w.oe(a, false)];
        let bound = w.bound(&oes, true, true);
        let plane = w.plane([x1, 5.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(w.face(&[bound], plane, true));
    } else {
        faces.push(face(
            &mut w,
            &side("D", "E"),
            [0.0, -1.0, 0.0],
            [0.0, 5.0, 2.0],
            None,
        ));
        faces.push(face(
            &mut w,
            &side("E", "F"),
            [0.0, 0.0, 1.0],
            [0.0, 5.0, 1.0],
            None,
        ));
    }
    faces.push(face(
        &mut w,
        &side("F", "A"),
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
        None,
    ));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('Lens',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// The arc radius whose sagitta over the lens's chord of 1e-4 mm is `s`: R = (h² + s²) / (2s),
/// h the half chord.
fn lens_radius(s: f64) -> f64 {
    let h = 5e-5;
    (h * h + s * s) / (2.0 * s)
}

/// #25731 (the pin's `a_face_between_two_edges_within_the_tolerance_is_left_out_as_read`): the
/// lens's arc bulges R − √(R² − h²) off its line (h = 5e-5): 1.54e-9 mm at the file's
/// R = 0.8128 (narrower than the zone: a sliver), and 5e-6 (half the uncertainty) at
/// R = 2.525e-4. Either reads as the plain block, 8 faces, 150 mm³, with nothing found. Differs
/// from the pin: an arc bulging past the uncertainty and short of twice it (1.05e-5) is a lens
/// here too, as scx's check would find its edges within their reaches of each other; past twice
/// it (2.1e-5) the face is kept, as in the pin.
#[test]
fn a_face_between_two_edges_within_the_tolerance_is_left_out_as_read() {
    let plain = built(&stepped_block(None));
    assert_eq!(counts(&plain)[2..], [8, 18, 12]);
    near(vol(&plain), 150.0);
    // Narrower than the zone: a sliver, as before.
    let b = built(&stepped_block(Some(0.8128)));
    assert!(
        b.notes
            .iter()
            .any(|n| matches!(n, Note::SliverDropped { pairs: 1, .. }))
    );
    // V1 and V2 stay on the line, so the step face's edge is three: 20 edges, 14 vertices.
    assert_eq!(counts(&b)[2..], [8, 20, 14]);
    near(vol(&b), 150.0);
    // Half the uncertainty is within the zone here too (the zone is the uncertainty), a
    // sliver; past it and short of twice it, a lens, left out the same way (the pin keeps the
    // 1.05e-5 one, which SMLib's check takes; scx's finds its two edges within their reaches).
    for s in [5e-6, 1.05e-5, 1.9e-5] {
        let b = built(&stepped_block(Some(lens_radius(s))));
        assert_eq!(counts(&b)[2..], [8, 20, 14], "{s}: {:?}", b.notes);
        assert!(b.raised.is_empty(), "{s}: {:?}", b.raised);
        near(vol(&b), 150.0);
    }
    let b = built(&stepped_block(Some(lens_radius(1.05e-5))));
    assert!(matches!(lenses(&b).as_slice(), [_]), "{:?}", b.notes);
    // Past twice the uncertainty: a face, kept, nothing found. At twice it exactly neither
    // this pass nor the check can decide (the check reports `AtAllowance`), so it is not tested.
    for s in [2.1e-5, 4e-5] {
        let b = built(&stepped_block(Some(lens_radius(s))));
        assert_eq!(counts(&b)[2], 9, "{s}: {:?}", b.notes);
        assert!(lenses(&b).is_empty(), "{s}: {:?}", b.notes);
        near(vol(&b), 150.0);
    }
}

/// #25731 (the pin's `the_rest_of_a_sphere_round_a_lens_is_not_left_out`): on a sphere a loop of
/// two edges bounds either what lies between them or all the rest of the sphere, so a face of
/// two edges there is never read as a lens, and the rest is never read as a sliver. The sphere
/// of radius 10 is three faces: a lens between V1 = 10 (cos δ, −sin δ, 0) and V2 = 10 (cos δ,
/// sin δ, 0) (δ = 1e-3, a chord of 0.02) split in two by a middle arc C, and the rest of the
/// sphere round it, bounded by the lens's outer arcs A and B: minor arcs of circles through V1
/// and V2 in planes turned −0.3, 0 and 0.3 rad about the chord from the equator's, within
/// 3.1e-6 of each other.
///
/// The rest is kept, as in the pin (PF1880: scx took it for a sliver and left the shell no
/// face). Differs from the pin, which keeps all three faces: each half of the lens is narrower
/// than the zone (1e-5), so it is a sliver, left out with its two arcs made one, and the rest's
/// loop is then that one arc out and back, a slit, which makes it the whole sphere: one face, a
/// ball of 4000π/3 mm³, nothing found.
#[test]
fn the_rest_of_a_sphere_round_a_lens_is_not_left_out() {
    let (rho, delta) = (10.0_f64, 1e-3_f64);
    let mut w = W::default();
    let p1 = [rho * fmath::cos(delta), -rho * fmath::sin(delta), 0.0];
    let p2 = [rho * fmath::cos(delta), rho * fmath::sin(delta), 0.0];
    let (v1, v2) = (w.vertex(p1), w.vertex(p2));
    // The arc from V1 to V2 on the circle in the plane through the chord whose normal is
    // (cos φ, 0, sin φ), φ = π/2 + tilt: its centre d n, d = n · V1, its frame's x towards the
    // chord's midpoint, so its parameter runs from V1 to V2 the short way.
    let arc = |w: &mut W, tilt: f64| {
        let phi = std::f64::consts::FRAC_PI_2 + tilt;
        let n = [fmath::cos(phi), 0.0, fmath::sin(phi)];
        let d = n[0] * p1[0] + n[2] * p1[2];
        let centre = [d * n[0], 0.0, d * n[2]];
        let to_mid = [rho * fmath::cos(delta) - centre[0], 0.0, -centre[2]];
        let l = (to_mid[0] * to_mid[0] + to_mid[2] * to_mid[2]).sqrt();
        let circle = w.circle(centre, n, to_mid.map(|c| c / l), (rho * rho - d * d).sqrt());
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{circle},.T.)"))
    };
    let (a, c, b) = (arc(&mut w, -0.3), arc(&mut w, 0.0), arc(&mut w, 0.3));
    let frame = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{frame},{})", real(rho)));
    // Seen from outside the lens runs A out along its lower side (z < 0), back along its upper.
    let face = |w: &mut W, out: u64, back: u64| {
        let oes = [w.oe(out, true), w.oe(back, false)];
        let bound = w.bound(&oes, true, true);
        w.face(&[bound], sphere, true)
    };
    // The rest first, so it is the first face the pass looks at.
    let faces = [face(&mut w, b, a), face(&mut w, a, c), face(&mut w, c, b)];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
    let b = built(&w.file_in(&[solid], 1e-5, false));
    assert!(lenses(&b).is_empty(), "{:?}", b.notes);
    let slivers: Vec<u64> = b
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::SliverDropped { face, pairs: 1 } => Some(*face),
            _ => None,
        })
        .collect();
    assert_eq!(slivers, faces[1..], "{:?}", b.notes);
    assert_eq!(counts(&b)[2], 1, "{:?}", b.notes);
    near(vol(&b), 4000.0 * PI / 3.0);
}

/// The hole of [`the_floor_of_a_hole_narrower_than_the_tolerance_is_kept`]; with `spline`, the
/// floor's two half circles each a closed rational B-spline circle (not periodic) started at
/// angle 0, so the front half runs from its parameter 2 to its end, 4, where it closes.
fn hole_block(spline: bool) -> Exchange {
    let (r, c, top, floor) = (0.4_f64, [5.0, 5.0], 10.0, 5.0);
    let mut w = W::default();
    let p = |theta: f64, h: f64| {
        [
            c[0] + r * fmath::cos(theta),
            c[1] + r * fmath::sin(theta),
            h,
        ]
    };
    let pi = PI;
    // At angle 0 (P1, Q1) and π (P0, Q0), on the rim (P) and the floor (Q).
    let (p1, p0, q1, q0) = (p(0.0, top), p(pi, top), p(0.0, floor), p(pi, floor));
    let (vp1, vp0, vq1, vq0) = (w.vertex(p1), w.vertex(p0), w.vertex(q1), w.vertex(q0));
    // Each half of a circle about +z from angle 0 (the back, y > 5, from 0 to π) or from π
    // (the front, from π to 2π).
    let half = |w: &mut W, h: f64, from: u64, to: u64| {
        let k = w.circle([c[0], c[1], h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{k},.T.)"))
    };
    let (top_back, top_front) = (half(&mut w, top, vp1, vp0), half(&mut w, top, vp0, vp1));
    let (floor_back, floor_front) = (half(&mut w, floor, vq1, vq0), half(&mut w, floor, vq0, vq1));
    // The seams, floor to rim.
    let s0 = w.line_edge((vq0, q0), (vp0, p0), true);
    let s1 = w.line_edge((vq1, q1), (vp1, p1), true);
    let mut inner = |w: &mut W, up: f64| {
        if up < 0.0 {
            return Vec::new();
        }
        // Clockwise about the top's normal: the angle falling.
        let oes = [w.oe(top_front, false), w.oe(top_back, false)];
        vec![w.bound(&oes, false, true)]
    };
    let mut faces = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), &mut inner);
    let a = w.axis([c[0], c[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    // Each half wall faces the axis (out of the material): its ring counter-clockwise in
    // (angle, height) about the cylinder's own normal, run the other way.
    for ring in [
        [
            (floor_back, true),
            (s0, true),
            (top_back, false),
            (s1, false),
        ],
        [
            (floor_front, true),
            (s1, true),
            (top_front, false),
            (s0, false),
        ],
    ] {
        let oes: Vec<u64> = ring.iter().rev().map(|&(e, o)| w.oe(e, !o)).collect();
        let bound = w.bound(&oes, true, true);
        faces.push(w.face(&[bound], cylinder, false));
    }
    // The floor faces up, into the hole: the angle rising.
    let oes = [w.oe(floor_back, true), w.oe(floor_front, true)];
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([c[0], c[1], floor], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    faces.push(w.face(&[bound], plane, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    if spline {
        let circles: Vec<String> =
            w.s.lines()
                .filter(|l| l.contains("=CIRCLE("))
                .map(str::to_string)
                .collect();
        let corners = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
        ];
        // The floor's two, after the rim's two.
        for line in circles.iter().skip(2) {
            let id = line.split_once('=').unwrap().0.to_string();
            let pts: Vec<String> = (0..=8)
                .map(|i| corners[i % 8])
                .map(|(x, y)| format!("#{}", w.pt([c[0] + r * x, c[1] + r * y, floor])))
                .collect();
            let ws: Vec<String> = (0..=8)
                .map(|i| {
                    real(if i % 2 == 0 {
                        1.0
                    } else {
                        std::f64::consts::FRAC_1_SQRT_2
                    })
                })
                .collect();
            let spline = format!(
                "{id}=(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.)\
                 B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)\
                 CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))\
                 REPRESENTATION_ITEM(''));",
                pts.join(","),
                ws.join(",")
            );
            w.s = w.s.replace(line.as_str(), &spline);
        }
    }
    w.file_in(&[solid], 1.0, false)
}

/// #25731 (the pin's `the_floor_of_a_hole_narrower_than_the_tolerance_is_kept`): a blind hole
/// of radius 0.4 mm, 5 mm deep, in a 10 mm cube, in a file of 1 mm uncertainty, its wall two
/// half cylinders and its floor a disc bounded by the two halves of its rim. The halves lie
/// within the uncertainty of each other as sets, but run opposite ways round the floor, not
/// alongside each other: the floor is no lens, and is kept. 9 faces; the cube less the hole,
/// 1000 − 5πr² = 1000 − 0.8π mm³.
#[test]
fn the_floor_of_a_hole_narrower_than_the_tolerance_is_kept() {
    let b = built(&hole_block(false));
    assert!(lenses(&b).is_empty(), "{:?}", b.notes);
    assert_eq!(counts(&b)[2], 9, "{:?}", b.notes);
    near(vol(&b), 1000.0 - 0.8 * PI);
}

/// [`the_floor_of_a_hole_narrower_than_the_tolerance_is_kept`] with the floor's two halves
/// each on a closed rational B-spline circle started at angle 0 (bounded, not periodic): the
/// front half runs from its parameter 2 to the curve's end, 4, its foot at the joint read at 0
/// as well. Read as the one interval between its feet, [0, 2], it was the back half, so the
/// two halves lay on one arc and the floor, 0.8 mm across, was taken for a sliver and left
/// out (the wall then waited Seamless). Kept: 9 faces, 1000 − 0.8π mm³, nothing found.
#[test]
fn the_floor_of_a_hole_on_closed_spline_halves_is_kept() {
    let b = built(&hole_block(true));
    assert!(slivers_dropped(&b).is_empty(), "{:?}", b.notes);
    assert!(lenses(&b).is_empty(), "{:?}", b.notes);
    assert_eq!(counts(&b)[2], 9, "{:?}", b.notes);
    near(vol(&b), 1000.0 - 0.8 * PI);
}

/// The pin's T-24 box (solidcore#3292): 10 x 20 x 30, written at an uncertainty of 0.01 mm,
/// with a wall at its edge from (10, 0, 0) to (10, 0, 30): a cylinder of radius `r` touching
/// that edge from outside, bounded by the edge written twice (the y = 0 side uses one, the
/// x = 10 side the other) and its two end circles, each closed on the edge's end vertex and
/// part of the bottom's and the top's loops (out at the corner and back).
fn box_with_a_wall_on_its_edge(r: f64) -> Exchange {
    walled_box(r, [Ring::InLoop; 2], false)
}

/// Where the ring at one end of [`walled_box`]'s wall is written.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Ring {
    /// In the box face's outline, out at the corner and back.
    InLoop,
    /// A hole of the box's face, by itself.
    Hole,
    /// The outline of a face of its own, in the box face's plane: the wall's cap.
    Cap,
    /// As the hole, but marked as the face's outer bound, the outline a hole.
    Outer,
}

/// [`box_with_a_wall_on_its_edge`] with the wall's rings (bottom, top) written as `rings` say,
/// and with the x = 10 side's copy of the edge written from its upper end to its lower where
/// `turned`, on the same line.
fn walled_box(r: f64, rings: [Ring; 2], turned: bool) -> Exchange {
    let mut w = W::default();
    let corner = |i: usize| -> V {
        [
            if i & 1 == 0 { 0.0 } else { 10.0 },
            if i & 2 == 0 { 0.0 } else { 20.0 },
            if i & 4 == 0 { 0.0 } else { 30.0 },
        ]
    };
    let vs: Vec<(u64, V)> = (0..8).map(|i| (w.vertex(corner(i)), corner(i))).collect();
    let (up, out) = ([0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
    let side_y = w.line_edge(vs[1], vs[5], true);
    let (v1, v5) = (vs[1].0, vs[5].0);
    let side_x = if turned {
        // `line_edge` writes the edge right after its line
        w.add(format!("EDGE_CURVE('',#{v5},#{v1},#{},.F.)", side_y - 1))
    } else {
        w.line_edge(vs[1], vs[5], true)
    };
    let k0 = w.circle([10.0 + r, 0.0, 0.0], up, out, r);
    let bottom_ring = w.add(format!("EDGE_CURVE('',#{v1},#{v1},#{k0},.T.)"));
    let k1 = w.circle([10.0 + r, 0.0, 30.0], up, out, r);
    let top_ring = w.add(format!("EDGE_CURVE('',#{v5},#{v5},#{k1},.T.)"));
    let mut edges: std::collections::BTreeMap<(usize, usize), u64> = Default::default();
    let mut faces = Vec::new();
    for a in 0..3 {
        for side in [false, true] {
            let (bx, cx) = ((a + 1) % 3, (a + 2) % 3);
            let bit = |axis: usize| 1usize << axis;
            let base = if side { bit(a) } else { 0 };
            let mut ring = [
                base,
                base | bit(bx),
                base | bit(bx) | bit(cx),
                base | bit(cx),
            ];
            if !side {
                ring.reverse();
            }
            let mut oes = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let key = (p.min(q), p.max(q));
                let e = if key == (1, 5) {
                    if a == 1 { side_y } else { side_x }
                } else {
                    *edges
                        .entry(key)
                        .or_insert_with(|| w.line_edge(vs[key.0], vs[key.1], true))
                };
                oes.push(w.oe(e, (p == key.0) != (turned && e == side_x)));
                // The rings, out at the edge's ends and back.
                if q == 1 && a == 2 && !side && rings[0] == Ring::InLoop {
                    oes.push(w.oe(bottom_ring, true));
                }
                if q == 5 && a == 2 && side && rings[1] == Ring::InLoop {
                    oes.push(w.oe(top_ring, true));
                }
            }
            let mut normal = [0.0; 3];
            normal[a] = if side { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[bx] = 1.0;
            let s = w.plane(corner(ring[0]), normal, x);
            let (ring, how) = if side {
                (top_ring, rings[1])
            } else {
                (bottom_ring, rings[0])
            };
            let how = if a == 2 { how } else { Ring::InLoop };
            let mut bounds = vec![w.bound(&oes, how != Ring::Outer, true)];
            if how != Ring::InLoop {
                let alone = w.oe(ring, true);
                let alone = w.bound(&[alone], how != Ring::Hole, true);
                if how == Ring::Cap {
                    faces.push(w.face(&[alone], s, true));
                } else {
                    bounds.push(alone);
                }
            }
            faces.push(w.face(&bounds, s, true));
        }
    }
    let ax = w.axis([10.0 + r, 0.0, 0.0], up, out);
    let s = w.add(format!("CYLINDRICAL_SURFACE('',#{ax},{})", real(r)));
    let oes = [
        w.oe(side_y, true),
        w.oe(top_ring, true),
        w.oe(side_x, turned),
        w.oe(bottom_ring, false),
    ];
    let bd = w.bound(&oes, true, true);
    faces.push(w.face(&[bd], s, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('box',#{shell})"));
    w.file_in(&[solid], 0.01, false)
}

fn hairpins_of(b: &Built) -> usize {
    b.notes
        .iter()
        .filter(|n| matches!(n, Note::HairpinDropped { .. }))
        .count()
}

/// The pin's `a_wall_no_wider_than_the_tolerance_is_left_out` (solidcore#3292, T-24): a wall
/// 0.002 mm in radius, its two sides one line written twice and its ends circles within the
/// file's 0.01 mm of their vertex, is left out, its circles drop out of the top's and the
/// bottom's loops and its two sides are one edge: the box, 6 faces, 12 edges, 8 vertices,
/// 6000 mm³ (kept, the wall runs along one line both ways and the shell has no sides).
#[test]
fn a_wall_no_wider_than_the_uncertainty_is_left_out() {
    let b = try_built(&box_with_a_wall_on_its_edge(0.002)).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(hairpins_of(&b), 1, "{:?}", b.notes);
    assert_eq!(counts(&b), [2, 2, 6, 12, 8]);
    near(vol(&b), 6000.0);
}

/// The wall's rings written elsewhere than in the box's own outlines, and its second side the
/// other way round: the box all the same. A ring that is the whole outline of a cap takes the
/// cap with it, by a note, and one that is a hole of the box's face goes from it.
#[test]
fn a_wall_goes_with_its_caps_its_holes_and_either_way_round() {
    let ways = [Ring::InLoop, Ring::Hole, Ring::Cap];
    for bottom in ways {
        for top in ways {
            for turned in [false, true] {
                let what = format!("{bottom:?}, {top:?}, {turned}");
                let b = built(&walled_box(0.002, [bottom, top], turned));
                assert_eq!(hairpins_of(&b), 1, "{what}: {:?}", b.notes);
                let caps = b
                    .notes
                    .iter()
                    .filter(|n| matches!(n, Note::HairpinCapDropped { .. }))
                    .count();
                let want = [bottom, top].iter().filter(|r| **r == Ring::Cap).count();
                assert_eq!(caps, want, "{what}: {:?}", b.notes);
                assert_eq!(counts(&b), [2, 2, 6, 12, 8], "{what}");
                near(vol(&b), 6000.0);
            }
        }
    }
}

/// A closed curve of radius `r` round the z axis at height `z`, from +x by +y: a circle, or, with
/// a `joint`, one closed rational spline that begins and ends that many quarter turns round.
fn rim(w: &mut W, r: f64, z: f64, joint: Option<usize>) -> u64 {
    oval(w, r, z, joint, 1.0)
}

/// [`rim`], its half y < 0 stretched `below` times along y where it is a spline.
fn oval(w: &mut W, r: f64, z: f64, joint: Option<usize>, below: f64) -> u64 {
    oval_to(w, r, z, joint, below, 0.0)
}

/// [`oval`], a spline ending `gap` short of its start along y.
fn oval_to(w: &mut W, r: f64, z: f64, joint: Option<usize>, below: f64, gap: f64) -> u64 {
    let Some(joint) = joint else {
        return w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
    };
    let round = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
    ];
    let at: [(i32, i32); 9] = std::array::from_fn(|k| round[(k + 2 * joint) % 8]);
    let mut pts = at.map(|(i, j)| {
        let y = r * f64::from(j) * if j < 0 { below } else { 1.0 };
        [r * f64::from(i), y, z]
    });
    pts[8][1] -= gap;
    let pts = pts.map(|p| w.pt(p));
    let half = real(std::f64::consts::FRAC_1_SQRT_2);
    w.add(format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)\
         CURVE()GEOMETRIC_REPRESENTATION_ITEM()\
         RATIONAL_B_SPLINE_CURVE((1.,{half},1.,{half},1.,{half},1.,{half},1.))\
         REPRESENTATION_ITEM(''))",
        list(&pts)
    ))
}

/// A rod 3 mm in radius and 5 high whose rims ([`rim`]) are cut at two points: its caps are
/// loops of two edges on one curve between the same two vertices. With `against`, the second
/// arc of each rim is written from the first vertex to the second, against its curve.
fn rod_with_split_rims(joint: Option<usize>, against: bool) -> Exchange {
    let mut w = W::default();
    let (r, h) = (3.0, 5.0);
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ends = [0.0, h].map(|z| [[r, 0.0, z], [-r, 0.0, z]].map(|p| (w.vertex(p), p)));
    let rims = [0.0, h].map(|z| rim(&mut w, r, z, joint));
    let arcs = [0, 1].map(|k| {
        let [(a, _), (b, _)] = ends[k];
        let (s, t, sense) = if against {
            (a, b, ".F.")
        } else {
            (b, a, ".T.")
        };
        [(a, b, ".T."), (s, t, sense)]
            .map(|(s, t, sense)| w.add(format!("EDGE_CURVE('',#{s},#{t},#{},{sense})", rims[k])))
    });
    // whether a use of arc `i` that runs round by +y after +x runs the edge's way
    let way = |i: usize, round: bool| round != (against && i == 1);
    let sides = [0, 1].map(|i| w.line_edge(ends[0][i], ends[1][i], true));
    let mut faces = Vec::new();
    for (k, normal, z) in [(0, [0.0, 0.0, -1.0], 0.0), (1, up, h)] {
        let on = k == 1;
        let mut uses = [0, 1].map(|i| w.oe(arcs[k][i], way(i, on)));
        if !on {
            uses.reverse();
        }
        let bound = w.bound(&uses, true, true);
        let plane = w.plane([0.0, 0.0, z], normal, x);
        faces.push(w.face(&[bound], plane, true));
    }
    let axis = w.axis([0.0; 3], up, x);
    let wall = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(r)));
    for i in 0..2 {
        let uses = [
            w.oe(arcs[0][i], way(i, true)),
            w.oe(sides[1 - i], true),
            w.oe(arcs[1][i], way(i, false)),
            w.oe(sides[i], false),
        ];
        let bound = w.bound(&uses, true, true);
        faces.push(w.face(&[bound], wall, true));
    }
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('rod',#{shell})"));
    w.file_in(&[solid], 0.01, false)
}

/// A face between the two arcs of one closed curve is no wall: a rod's cap is that, and is kept.
/// Where a spline's joint is at neither vertex, one of its arcs runs over the joint.
#[test]
fn a_cap_between_the_arcs_of_one_closed_curve_is_kept() {
    for joint in [None, Some(0), Some(1), Some(2), Some(3)] {
        for against in [false, true] {
            let what = format!("{joint:?}, {against}");
            let b = try_built(&rod_with_split_rims(joint, against))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(hairpins_of(&b), 0, "{what}: {:?}", b.notes);
            let found = &b.findings;
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
            assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            assert_eq!(counts(&b), [2, 2, 4, 6, 4], "{what}");
            near(vol(&b), 45.0 * PI);
        }
    }
}

/// The half y > 0 of a rod 3 mm in radius and 5 high with a wall of radius `t` on its top arc,
/// as [`walled_box`]'s on its edge: a torus bounded by the arc written twice (the top uses one,
/// the round side the other) and a circle closed on each of the arc's ends, in the outline of
/// the flat side. The arcs lie on [`rim`]; the second is written from its end to its start,
/// against the curve, where `turned`.
fn half_rod_with_a_wall_on_its_arc(t: f64, joint: Option<usize>, turned: bool) -> Exchange {
    half_rod_with_a_wall(t, joint, 1.0, turned, false)
}

/// [`half_rod_with_a_wall_on_its_arc`] with its arcs on an [`oval`], and with the round side on
/// the top's own copy of the arc where `alone`, so that the wall alone uses the other.
fn half_rod_with_a_wall(
    t: f64,
    joint: Option<usize>,
    below: f64,
    turned: bool,
    alone: bool,
) -> Exchange {
    let mut w = W::default();
    let (r, h) = (3.0, 5.0);
    let (up, x, out) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    let [[a0, b0], [a1, b1]] =
        [0.0, h].map(|z| [[r, 0.0, z], [-r, 0.0, z]].map(|p| (w.vertex(p), p)));
    let [low, high] = [0.0, h].map(|z| oval(&mut w, r, z, joint, below));
    let mut arc = |a: u64, b: u64, on: u64, sense: &str| {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},{sense})"))
    };
    let foot = arc(a0.0, b0.0, low, ".T.");
    let side_top = arc(a1.0, b1.0, high, ".T.");
    let side_round = if turned {
        arc(b1.0, a1.0, high, ".F.")
    } else {
        arc(a1.0, b1.0, high, ".T.")
    };
    let [ring_a, ring_b] = [(a1, 1.0), (b1, -1.0)].map(|((v, _), s)| {
        let circle = w.circle([s * (r + t), 0.0, h], out, [-s, 0.0, 0.0], t);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"))
    });
    let [line_low, line_high] = [(a0, b0), (a1, b1)].map(|(a, b)| w.line_edge(a, b, true));
    let [up_a, up_b] = [(a0, a1), (b0, b1)].map(|(a, b)| w.line_edge(a, b, true));
    let planes = [(0.0, [0.0, 0.0, -1.0]), (h, up), (0.0, out)]
        .map(|(z, normal)| w.plane([0.0, 0.0, z], normal, x));
    let axis = w.axis([0.0; 3], up, x);
    let round = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(r)));
    let axis = w.axis([0.0, 0.0, h], up, x);
    let torus = w.add(format!(
        "TOROIDAL_SURFACE('',#{axis},{},{})",
        real(r + t),
        real(t)
    ));
    let outlines = [
        (planes[0], vec![(line_low, true), (foot, false)]),
        (planes[1], vec![(side_top, true), (line_high, false)]),
        (
            planes[2],
            vec![
                (line_low, false),
                (up_a, true),
                (ring_a, true),
                (line_high, true),
                (ring_b, true),
                (up_b, false),
            ],
        ),
        (
            round,
            vec![
                (foot, true),
                (up_b, true),
                if alone {
                    (side_top, false)
                } else {
                    (side_round, turned)
                },
                (up_a, false),
            ],
        ),
        (
            torus,
            vec![
                (side_top, false),
                (ring_a, false),
                (side_round, !turned),
                (ring_b, false),
            ],
        ),
    ];
    let faces = outlines.map(|(surface, uses)| {
        let uses: Vec<u64> = uses.into_iter().map(|(e, on)| w.oe(e, on)).collect();
        let bound = w.bound(&uses, true, true);
        w.face(&[bound], surface, true)
    });
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('half rod',#{shell})"));
    w.file_in(&[solid], 0.01, false)
}

/// A wall between two edges on one piece of a closed curve is left out, as one on a line is: a
/// spline that closes on itself gives an arc that does not run over its joint one interval,
/// so two edges of one interval are the same arc.
#[test]
fn a_wall_on_an_arc_of_a_closed_curve_is_left_out() {
    for joint in [None, Some(0), Some(2), Some(3)] {
        for turned in [false, true] {
            let what = format!("{joint:?}, {turned}");
            let b = try_built(&half_rod_with_a_wall_on_its_arc(0.002, joint, turned))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(hairpins_of(&b), 1, "{what}: {:?}", b.notes);
            let found = &b.findings;
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
            assert_eq!(counts(&b), [2, 2, 4, 6, 4], "{what}");
            near(vol(&b), 22.5 * PI);
        }
    }
    // wider than the file's 0.01 mm
    for joint in [None, Some(0)] {
        let e = try_built(&half_rod_with_a_wall_on_its_arc(0.02, joint, false))
            .map(|b| b.notes)
            .unwrap_err();
        assert_eq!(e.name(), "radial_order", "{joint:?}: {e}");
    }
}

/// The same where the closed spline is no circle, so that nothing but the spline is read.
#[test]
fn a_wall_on_an_arc_of_a_closed_oval_is_left_out() {
    for joint in [Some(0), Some(2), Some(3)] {
        for turned in [false, true] {
            let b = built(&half_rod_with_a_wall(0.002, joint, 2.0, turned, false));
            assert_eq!(hairpins_of(&b), 1, "{joint:?}, {turned}: {:?}", b.notes);
            assert_eq!(counts(&b), [2, 2, 4, 6, 4], "{joint:?}, {turned}");
            near(vol(&b), 22.5 * PI);
        }
    }
}

/// A wall is left out too where nothing but itself uses one of its sides: both its neighbours on
/// the other, or one neighbour alone at the free border of a sheet.
#[test]
fn a_wall_with_one_side_of_its_own_is_left_out() {
    for joint in [None, Some(0)] {
        for turned in [false, true] {
            let b = built(&half_rod_with_a_wall(0.002, joint, 1.0, turned, true));
            assert_eq!(hairpins_of(&b), 1, "{joint:?}, {turned}: {:?}", b.notes);
            assert_eq!(counts(&b), [2, 2, 4, 6, 4], "{joint:?}, {turned}");
            near(vol(&b), 22.5 * PI);
        }
    }
    let mut w = W::default();
    let (up, x, y) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let corners = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
        .map(|[x, y]| [x, y, 0.0])
        .map(|p| (w.vertex(p), p));
    let edges = [0, 1, 2, 3].map(|k| w.line_edge(corners[k], corners[(k + 1) % 4], true));
    let free = w.line_edge(corners[1], corners[2], true);
    let rings = [1, 2].map(|k| {
        let (v, [_, y0, _]) = corners[k];
        let circle = w.circle([10.0, y0, 0.002], y, [0.0, 0.0, -1.0], 0.002);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"))
    });
    let square = edges.map(|e| w.oe(e, true));
    let square = w.bound(&square, true, true);
    let plane = w.plane([0.0; 3], up, x);
    let square = w.face(&[square], plane, true);
    let uses = [
        w.oe(edges[1], false),
        w.oe(rings[0], true),
        w.oe(free, true),
        w.oe(rings[1], false),
    ];
    let bound = w.bound(&uses, true, true);
    let axis = w.axis([10.0, 0.0, 0.002], y, [0.0, 0.0, -1.0]);
    let round = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(0.002)));
    let wall = w.face(&[bound], round, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{square},#{wall}))"));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('sheet',(#{shell}))"));
    let b = built(&w.file_in(&[sheet], 0.01, false));
    assert_eq!(hairpins_of(&b), 1, "{:?}", b.notes);
    assert_eq!(counts(&b), [1, 1, 1, 4, 4]);
    near(sheet_area(&b), 100.0);
}

/// A wall along a rod's seam: both its sides are used by the one loop of the rod's round side.
#[test]
fn a_wall_along_a_seam_is_left_out() {
    let (r, h, t) = (3.0, 5.0, 0.002);
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut w = W::default();
    let [low, high] = [[r, 0.0, 0.0], [r, 0.0, h]].map(|p| (w.vertex(p), p));
    let mut closed = |(v, [_, _, z]): (u64, V), at: f64, from: V, r: f64| {
        let circle = w.circle([at, 0.0, z], up, from, r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"))
    };
    let rims = [low, high].map(|v| closed(v, 0.0, x, r));
    let rings = [low, high].map(|v| closed(v, r + t, [-1.0, 0.0, 0.0], t));
    let seams = [0, 1].map(|_| w.line_edge(low, high, true));
    let axis = w.axis([0.0; 3], up, x);
    let round = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(r)));
    let axis = w.axis([r + t, 0.0, 0.0], up, [-1.0, 0.0, 0.0]);
    let thin = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(t)));
    let planes = [
        w.plane([0.0; 3], [0.0, 0.0, -1.0], x),
        w.plane([0.0, 0.0, h], up, x),
    ];
    let faces = [
        (planes[0], vec![(rims[0], false), (rings[0], false)]),
        (planes[1], vec![(rims[1], true), (rings[1], true)]),
        (
            round,
            vec![
                (rims[0], true),
                (seams[0], true),
                (rims[1], false),
                (seams[1], false),
            ],
        ),
        (
            thin,
            vec![
                (rings[0], true),
                (seams[1], true),
                (rings[1], false),
                (seams[0], false),
            ],
        ),
    ]
    .map(|(surface, uses)| {
        let uses: Vec<u64> = uses.into_iter().map(|(e, on)| w.oe(e, on)).collect();
        let bound = w.bound(&uses, true, true);
        w.face(&[bound], surface, true)
    });
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('rod',#{shell})"));
    let b = built(&w.file_in(&[solid], 0.01, false));
    assert_eq!(hairpins_of(&b), 1, "{:?}", b.notes);
    assert_eq!(counts(&b), [2, 2, 3, 3, 2]);
    near(vol(&b), 45.0 * PI);
}

/// A ball of radius 5 whose one face is bounded by its seam alone, the arc from pole to pole
/// written as two edges on one [`oval`].
fn ball_with_its_seam_twice(joint: Option<usize>, below: f64, turned: bool) -> Exchange {
    let mut w = W::default();
    let r = 5.0;
    let [a, b] = [r, -r].map(|x| w.vertex([x, 0.0, 0.0]));
    let seam = oval(&mut w, r, 0.0, joint, below);
    let up = w.add(format!("EDGE_CURVE('',#{a},#{b},#{seam},.T.)"));
    let back = if turned {
        w.add(format!("EDGE_CURVE('',#{b},#{a},#{seam},.F.)"))
    } else {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{seam},.T.)"))
    };
    let uses = [w.oe(up, true), w.oe(back, turned)];
    let bound = w.bound(&uses, true, true);
    let frame = w.axis([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{frame},{})", real(r)));
    let face = w.face(&[bound], sphere, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
    w.file_in(&[solid], 0.01, false)
}

/// A face bounded by its own seam alone is no wall, though its two edges are one arc: nothing
/// else uses them.
#[test]
fn a_ball_whose_seam_is_written_as_two_edges_is_kept() {
    for (joint, below) in [
        (None, 1.0),
        (Some(0), 1.0),
        (Some(2), 1.0),
        (Some(3), 1.0),
        (Some(0), 2.0),
        (Some(3), 2.0),
    ] {
        for turned in [false, true] {
            let what = format!("{joint:?}, {below}, {turned}");
            let b = built(&ball_with_its_seam_twice(joint, below, turned));
            assert_eq!(hairpins_of(&b), 0, "{what}: {:?}", b.notes);
            assert_eq!(counts(&b), [2, 2, 1, 3, 2], "{what}");
            near(vol(&b), 500.0 * PI / 3.0);
        }
    }
}

/// [`ball_with_its_seam_twice`] as a sheet, with a half disc inside the ball standing on the first of
/// the two edges; the disc listed first where `disc_first`.
fn ball_with_a_disc_on_its_seam(joint: Option<usize>, turned: bool, disc_first: bool) -> Exchange {
    let mut w = W::default();
    let r = 5.0;
    let ends = [r, -r].map(|x| [x, 0.0, 0.0]);
    let [a, b] = ends.map(|p| w.vertex(p));
    let seam = rim(&mut w, r, 0.0, joint);
    let up = w.add(format!("EDGE_CURVE('',#{a},#{b},#{seam},.T.)"));
    let back = if turned {
        w.add(format!("EDGE_CURVE('',#{b},#{a},#{seam},.F.)"))
    } else {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{seam},.T.)"))
    };
    let uses = [w.oe(up, true), w.oe(back, turned)];
    let bound = w.bound(&uses, true, true);
    let frame = w.axis([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{frame},{})", real(r)));
    let ball = w.face(&[bound], sphere, true);
    let line = w.line_edge((b, ends[1]), (a, ends[0]), true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let uses = [w.oe(up, true), w.oe(line, true)];
    let bound = w.bound(&uses, true, true);
    let disc = w.face(&[bound], plane, true);
    let faces = if disc_first {
        [disc, ball]
    } else {
        [ball, disc]
    };
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('ball',(#{shell}))"));
    w.file_in(&[sheet], 0.01, false)
}

/// Another face on one of the two edges of a ball's seam does not make the ball a wall: left out as
/// one, the half disc alone came out, without a finding. The body is not built yet (three faces
/// round one edge), and is refused by that name.
#[test]
fn a_ball_with_a_half_disc_on_its_seam_is_not_left_out() {
    for joint in [None, Some(0), Some(3)] {
        for turned in [false, true] {
            for disc_first in [false, true] {
                let what = format!("{joint:?}, {turned}, {disc_first}");
                let made = try_built(&ball_with_a_disc_on_its_seam(joint, turned, disc_first));
                let e = made.map(|b| (counts(&b), b.notes)).expect_err(&what);
                assert_eq!(e.name(), "step_waits_non_manifold", "{what}: {e}");
            }
        }
    }
}

/// A square of side 10 beside a second one, or alone, and between them a flat face of no width: two
/// edges on the line x = 10, no others. The second edge is written against its line where
/// `turned`; `wrong` writes it with the other sense than it has. The flat face lies on a plane, or on a
/// spline surface that is one.
fn squares_with_a_wall_between(two: bool, turned: bool, wrong: bool, spline: bool) -> Exchange {
    let mut w = W::default();
    let at = |x: f64, y: f64| [x, y, 0.0];
    let [a, b, c, d, e, f] = [
        at(0.0, 0.0),
        at(10.0, 0.0),
        at(20.0, 0.0),
        at(0.0, 10.0),
        at(10.0, 10.0),
        at(20.0, 10.0),
    ]
    .map(|p| (w.vertex(p), p));
    let line = w.line_edge(b, e, true);
    let (from, up) = (w.pt([10.0, 0.0, 0.0]), w.dir([0.0, 10.0, 0.0]));
    let along = w.add(format!("VECTOR('',#{up},1.)"));
    let on = w.add(format!("LINE('',#{from},#{along})"));
    let (s, t) = if turned { (e.0, b.0) } else { (b.0, e.0) };
    let sense = if turned == wrong { ".T." } else { ".F." };
    let side = w.add(format!("EDGE_CURVE('',#{s},#{t},#{on},{sense})"));
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let thin = if spline {
        let net =
            [[0.0, 0.0], [0.0, 10.0], [20.0, 0.0], [20.0, 10.0]].map(|[x, y]| w.pt([x, y, 0.0]));
        let [p, q, r, s] = net;
        w.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{p},#{q}),(#{r},#{s})),.UNSPECIFIED.,.F.,.F.,.F.,\
             (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)"
        ))
    } else {
        plane
    };
    let [ab, ed, da] = [(a, b), (e, d), (d, a)].map(|(p, q)| w.line_edge(p, q, true));
    let mut outlines = vec![
        (
            plane,
            vec![(ab, true), (line, true), (ed, true), (da, true)],
        ),
        (thin, vec![(line, false), (side, !turned)]),
    ];
    if two {
        let [bc, cf, fe] = [(b, c), (c, f), (f, e)].map(|(p, q)| w.line_edge(p, q, true));
        let square = vec![(bc, true), (cf, true), (fe, true), (side, turned)];
        outlines.push((plane, square));
    }
    let faces: Vec<u64> = (outlines.into_iter())
        .map(|(on, uses)| {
            let uses: Vec<u64> = uses.into_iter().map(|(e, s)| w.oe(e, s)).collect();
            let bound = w.bound(&uses, true, true);
            w.face(&[bound], on, true)
        })
        .collect();
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('squares',(#{shell}))"));
    w.file_in(&[sheet], 0.01, false)
}

/// A flat face of no width goes though it has no closed edges at its ends: between two squares and
/// on the free border of one, on a plane and on its spline copy, also where one side is written with
/// the wrong sense.
#[test]
fn a_flat_wall_without_ends_is_left_out() {
    for two in [false, true] {
        for turned in [false, true] {
            for wrong in [false, true] {
                for spline in [false, true] {
                    let what = format!("{two}, {turned}, {wrong}, {spline}");
                    let b = try_built(&squares_with_a_wall_between(two, turned, wrong, spline))
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    // between two squares it goes as a sliver already
                    let gone = |n: &&Note| {
                        matches!(n, Note::HairpinDropped { .. } | Note::SliverDropped { .. })
                    };
                    assert_eq!(
                        b.notes.iter().filter(gone).count(),
                        1,
                        "{what}: {:?}",
                        b.notes
                    );
                    assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
                    near(sheet_area(&b), if two { 200.0 } else { 100.0 });
                }
            }
        }
    }
}

/// A disk in a ring as [`disk_in_a_ring_with_an_open_rim`]'s, in a file of uncertainty `u`, turned
/// by `at` round its middle; the edge over the gap is written against its curve where `turned`.
fn disk_in_a_ring_turned(gap: f64, u: f64, at: f64, turned: bool) -> Exchange {
    let mut w = W::default();
    let (r, up) = (3.0, [0.0, 0.0, 1.0]);
    let (cos, sin) = (fmath::cos(at), fmath::sin(at));
    let turn = |[x, y]: [f64; 2]| [cos * x - sin * y, sin * x + cos * y, 0.0];
    let round = [
        [r, 0.0],
        [r, r],
        [0.0, r],
        [-r, r],
        [-r, 0.0],
        [-r, -r],
        [0.0, -r],
        [r, -r],
        [r, -gap],
    ];
    let pts = round.map(|p| w.pt(turn(p)));
    let half = real(std::f64::consts::FRAC_1_SQRT_2);
    let on = w.add(format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)\
         CURVE()GEOMETRIC_REPRESENTATION_ITEM()\
         RATIONAL_B_SPLINE_CURVE((1.,{half},1.,{half},1.,{half},1.,{half},1.))\
         REPRESENTATION_ITEM(''))",
        list(&pts)
    ));
    let [a, b, c] = [[r, 0.0], [r, -gap], [2.0 * r, 0.0]].map(|p| w.vertex(turn(p)));
    let around = w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)"));
    let short = if turned {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.F.)"))
    } else {
        w.add(format!("EDGE_CURVE('',#{b},#{a},#{on},.T.)"))
    };
    let outer = w.circle([0.0; 3], up, turn([1.0, 0.0]), 2.0 * r);
    let outer = w.add(format!("EDGE_CURVE('',#{c},#{c},#{outer},.T.)"));
    let plane = w.plane([0.0; 3], up, [1.0, 0.0, 0.0]);
    let inside = [w.oe(around, true), w.oe(short, !turned)];
    let disk = w.bound(&inside, true, true);
    let hole = [w.oe(short, turned), w.oe(around, false)];
    let hole = w.bound(&hole, false, true);
    let edge = [w.oe(outer, true)];
    let edge = w.bound(&edge, true, true);
    let faces = [
        w.face(&[disk], plane, true),
        w.face(&[edge, hole], plane, true),
    ];
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    w.file_in(&[sheet], u, false)
}

/// A rim open by more than the uncertainty, the edge over the gap written on its curve too: the disk
/// is no wall, though both edges have the whole curve for their interval. Left out as one, the ring
/// lost its hole without a finding. It is refused, for both edges then lie on one another.
#[test]
fn a_disk_whose_rim_is_open_past_the_uncertainty_is_no_wall() {
    for u in [1e-5, 0.01, 0.1] {
        for wide in [1.001, 2.0, 10.0] {
            for (at, turned) in [(0.0, false), (0.613, true), (1.9, false)] {
                let what = format!("{u}, {wide}, {at}, {turned}");
                let made = try_built(&disk_in_a_ring_turned(wide * u, u, at, turned));
                let e = made.map(|b| (counts(&b), b.notes)).expect_err(&what);
                assert_eq!(e.name(), "step_waits_non_manifold", "{what}: {e}");
            }
        }
    }
}

/// A flat disk of radius 3 in a ring of radius 6, whose common rim closes only within the
/// uncertainty: a spline from (3, 0) round to (3, -`gap`), and a second edge on it from there
/// back to (3, 0). The vertices at (3, 0) and (3, -`gap`) are moved by `off` times the gap.
fn disk_in_a_ring_with_an_open_rim(gap: f64, off: [V; 2]) -> Exchange {
    let mut w = W::default();
    let (r, up, x) = (3.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let [a, b] = [0, 1].map(|i| {
        let [x, y, z] = off[i].map(|o| o * gap);
        w.vertex([r + x, y - [0.0, gap][i], z])
    });
    let c = w.vertex([2.0 * r, 0.0, 0.0]);
    let rim = oval_to(&mut w, r, 0.0, Some(0), 1.0, gap);
    let round = w.add(format!("EDGE_CURVE('',#{a},#{b},#{rim},.T.)"));
    let short = w.add(format!("EDGE_CURVE('',#{b},#{a},#{rim},.T.)"));
    let outer = w.circle([0.0; 3], up, x, 2.0 * r);
    let outer = w.add(format!("EDGE_CURVE('',#{c},#{c},#{outer},.T.)"));
    let plane = w.plane([0.0; 3], up, x);
    let inside = [w.oe(round, true), w.oe(short, true)];
    let disk = w.bound(&inside, true, true);
    let hole = [w.oe(short, false), w.oe(round, false)];
    let hole = w.bound(&hole, false, true);
    let edge = [w.oe(outer, true)];
    let edge = w.bound(&edge, true, true);
    let faces = [
        w.face(&[disk], plane, true),
        w.face(&[edge, hole], plane, true),
    ];
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    w.file_in(&[sheet], 0.01, false)
}

/// The area of each face of `b`, in its order.
fn face_areas(b: &Built) -> Vec<f64> {
    (b.body.faces())
        .map(|f| {
            scx_mass::face_area(
                f,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect()
}

/// The two edges of an open rim ([`oval_to`]) of radius 3 at `z`: from (3, 0) round to (3, -`gap`),
/// and from there back over the gap, against the rim's curve where `turned`. With them the vertex
/// at (3, 0), and whether each is run forward by a loop that goes round the rim's way.
fn open_rim(w: &mut W, z: f64, gap: f64, turned: bool) -> (u64, [(u64, bool); 2]) {
    let [a, b] = [0.0, -gap].map(|y| w.vertex([3.0, y, z]));
    let on = oval_to(w, 3.0, z, Some(0), 1.0, gap);
    let round = w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)"));
    let short = if turned {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.F.)"))
    } else {
        w.add(format!("EDGE_CURVE('',#{b},#{a},#{on},.T.)"))
    };
    (a, [(round, true), (short, !turned)])
}

/// A rod of radius 3 and height 5 between two [`open_rim`]s, its side cut along a line at (3, 0), the
/// seam of its cylinder at `seam` round the axis.
fn rod_with_open_rims(gap: f64, seam: f64, turned: bool) -> Exchange {
    let mut w = W::default();
    let (h, up) = (5.0, [0.0, 0.0, 1.0]);
    let x = [fmath::cos(seam), fmath::sin(seam), 0.0];
    let [(a, low), (b, high)] = [0.0, h].map(|z| open_rim(&mut w, z, gap, turned));
    let line = w.line_edge((a, [3.0, 0.0, 0.0]), (b, [3.0, 0.0, h]), true);
    let mut run = |es: &[(u64, bool)]| {
        let es: Vec<u64> = es.iter().map(|&(e, s)| w.oe(e, s)).collect();
        w.bound(&es, true, true)
    };
    let back = |[r, s]: [(u64, bool); 2]| [(s.0, !s.1), (r.0, !r.1)];
    let [high_s, high_r] = back(high);
    let loops = [
        run(&back(low)),
        run(&high),
        run(&[low[0], low[1], (line, true), high_s, high_r, (line, false)]),
    ];
    let low = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let high = w.plane([0.0, 0.0, h], up, [1.0, 0.0, 0.0]);
    let axis = w.axis([0.0; 3], up, x);
    let side = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},{})", real(3.0)));
    let faces =
        [(loops[0], low), (loops[1], high), (loops[2], side)].map(|(l, on)| w.face(&[l], on, true));
    let shell = w.add(format!("CLOSED_SHELL('',({}))", list(&faces)));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('rod',#{shell})"));
    w.file_in(&[solid], 0.01, false)
}

/// A flat disk of radius 3 whose rim, a spline, closes but for a rounding of `gap`: one edge the whole of
/// it from a vertex at `from` to one at `to`, both beside its joint, and a line back.
fn disk_with_a_closed_rim(gap: f64, [from, to]: [V; 2], along: bool) -> Exchange {
    let mut w = W::default();
    let [a, b] = [from, to].map(|p| w.vertex(p));
    let rim = oval_to(&mut w, 3.0, 0.0, Some(0), 1.0, gap);
    let round = if along {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{rim},.T.)"))
    } else {
        w.add(format!("EDGE_CURVE('',#{b},#{a},#{rim},.F.)"))
    };
    let back = w.line_edge((b, to), (a, from), true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let edges = [w.oe(round, along), w.oe(back, true)];
    let disk = w.bound(&edges, true, true);
    let face = w.face(&[disk], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    w.file_in(&[sheet], 0.01, false)
}

/// The gaps of a rim that closes only within the uncertainty of 0.01, on both sides of the zone a
/// short edge is collapsed in (1e-5).
const RIM_GAPS: [f64; 6] = [2e-6, 9e-6, 1.1e-5, 0.001, 0.005, 0.009];

/// The edge over the gap of a rim that closes only within the uncertainty is that gap and not the
/// whole rim a second time: the disk and the ring round it have their own areas, and together the
/// whole of the outer circle. The rim's last quarter runs to (3, -gap), which adds `3 gap (1 - pi/4)`.
/// Nor is the disk between the two edges a wall. The vertices may lie beside the rim's ends, and a
/// hair (4e-7) or more inside the rim.
#[test]
fn the_edge_over_the_gap_of_an_open_rim_is_not_the_rim() {
    use std::f64::consts::FRAC_PI_4;
    let on = [0.0; 3];
    for gap in RIM_GAPS {
        let hair = 4e-7 / gap;
        for off in [
            [on, on],
            [on, [0.0, -hair, 0.0]],
            [[0.0, hair, 0.0], [0.0, -hair, 0.0]],
            [on, [0.0, -0.8, 0.0]],
            [on, [0.0, 0.45, 0.0]],
            [on, [1.5, 0.0, 0.0]],
            [[0.0, -0.3, 0.0], on],
            [[0.0, 0.0, 0.8], on],
            [[0.0, -0.3, 0.0], [0.0, 0.3, 0.0]],
        ] {
            let what = format!("{gap}, off by {off:?} of it");
            let b = try_built(&disk_in_a_ring_with_an_open_rim(gap, off))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(hairpins_of(&b), 0, "{what}: {:?}", b.notes);
            // in the zone the gap is no edge, and its two vertices are one
            let [a, z] = off;
            let [x, y, z] = sub3([z[0], z[1] - 1.0, z[2]], a);
            let long = gap * fmath::hypot(fmath::hypot(x, y), z);
            let edges = 2 + usize::from(long > 1e-5);
            assert_eq!(counts(&b), [1, 1, 2, edges, edges], "{what}");
            assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
            assert!(b.findings.undecided.is_empty(), "{what}");
            // not where a vertex farther than the zone inside the rim leaves it a piece of the rim
            if off[1][1] != -0.8 || gap < 1e-3 {
                let told = |n: &Note| match n {
                    Note::EdgeCollapsed { .. } => long <= 1e-5,
                    Note::SegmentBetweenVertices { .. } => long > 1e-5,
                    _ => false,
                };
                assert!(b.notes.iter().any(told), "{what}: {:?}", b.notes);
            }
            let disk = 9.0 * PI + 3.0 * gap * (1.0 - FRAC_PI_4);
            let got = face_areas(&b);
            for (got, want) in got.into_iter().zip([disk, 36.0 * PI - disk]) {
                assert!(
                    (got - want).abs() <= 1e-6 + gap * gap,
                    "{what}: {got}, {want}"
                );
            }
        }
    }
}

/// The same edge bounds a rod's cap and its side: read as the whole rim it covered the side twice,
/// and the rod was refused. It is the rod, wherever the side's seam lies, also through the gap, and
/// whichever way the edge is written.
#[test]
fn a_rod_whose_rims_close_within_the_uncertainty_is_read() {
    for gap in RIM_GAPS {
        for seam in [0.0, 2.0, 6.0, -gap / 6.0] {
            for turned in [false, true] {
                let what = format!("{gap}, seam at {seam}, {turned}");
                let b = try_built(&rod_with_open_rims(gap, seam, turned))
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
                // in the zone the gaps are no edges
                let of = if gap > 1e-5 {
                    [2, 2, 3, 5, 4]
                } else {
                    [2, 2, 3, 3, 2]
                };
                assert_eq!(counts(&b), of, "{what}");
                assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
                assert!(b.findings.undecided.is_empty(), "{what}");
                near(vol(&b), 45.0 * PI);
            }
        }
    }
}

/// A rim open by hardly more than a rounding, the two vertices no farther apart than that: the edge
/// between them collapses, with healing and without, and no line of no length is asked for.
#[test]
fn a_rim_open_by_a_rounding_alone_is_read_with_healing_and_without() {
    for heal in [true, false] {
        let mut opts = ReadOptions::default();
        opts.heal = heal;
        // `build` reads no options: as `import` does it
        let try_built_with = |ex: &Exchange, opts: &ReadOptions| {
            let r = read(ex, opts).unwrap();
            let doc = Document::default();
            let mut cx = scx_brep::op::PlainCx::new();
            scx_step::build_body(ex, &r.bodies[0], opts, &mut cx.cx(&doc))
        };
        for gap in [1e-7, 1e-9, 1e-11, 1e-12, 4e-13, 1e-14] {
            let what = format!("{gap}, healing {heal}");
            let disk = disk_in_a_ring_with_an_open_rim(gap, [[0.0; 3]; 2]);
            let b = try_built_with(&disk, &opts).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(counts(&b), [1, 1, 2, 2, 2], "{what}");
            assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
            for (got, want) in face_areas(&b).into_iter().zip([9.0 * PI, 27.0 * PI]) {
                assert!((got - want).abs() <= 1e-6, "{what}: {got}, {want}");
            }
            for turned in [false, true] {
                let rod = rod_with_open_rims(gap, 2.0, turned);
                let b = try_built_with(&rod, &opts).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_eq!(counts(&b), [2, 2, 3, 3, 2], "{what}, {turned}");
                assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
                near(vol(&b), 45.0 * PI);
            }
        }
    }
}

/// A vertex too far beside the rim's end (about 1.7 times the gap) leaves the edge over the gap the
/// whole rim, which the findings name. The disk between the two is still no wall: left out as one, the
/// ring would lose its hole and nothing would tell.
#[test]
fn a_vertex_far_beside_an_open_rim_is_named_and_the_disk_kept() {
    for gap in RIM_GAPS {
        let far = disk_in_a_ring_with_an_open_rim(gap, [[0.0; 3], [1.8, 0.0, 0.0]]);
        let b = try_built(&far).unwrap_or_else(|e| panic!("{gap}: {e}"));
        assert_eq!(hairpins_of(&b), 0, "{gap}: {:?}", b.notes);
        assert_eq!(b.body.faces().len(), 2, "{gap}");
        let twice =
            |f: &scx_check::Finding| matches!(f, scx_check::Finding::EdgesWithinCoincidence { .. });
        assert!(
            b.findings.list.iter().any(twice),
            "{gap}: {:?}",
            b.findings.list
        );
    }
}

/// Where a rim closes but for a rounding, a vertex beside its joint may have its foot at either end of
/// it, so the feet alone do not tell a gap: an edge between two such vertices, farther apart than the
/// ends, is the whole rim.
#[test]
fn a_closed_rim_between_two_vertices_at_its_joint_stays_whole() {
    let mut shapes = vec![(0.0, [[3.0, 5e-4, 0.0], [3.0, -5e-4, 0.0]])];
    for d in [1e-9, 2e-6] {
        let [out, on, into] = [d, 0.0, -d].map(|d| [3.0 + d, 0.0, 0.0]);
        let [over, under] = [0.5 * d, -0.5 * d].map(|z| [3.0, 0.0, z]);
        shapes.extend([[out, on], [on, out], [out, into], [over, under]].map(|s| (0.0, s)));
    }
    // the first vertex nearer the rim's end, the second nearer its start: read as the gap, were it
    // not for their distance
    let (gap, on) = (1e-9, [3.0, 0.0, 0.0]);
    shapes.push((gap, [[3.0 + 2e-6, -gap, 0.0], on]));
    shapes.push((gap, [[3.0, -gap, 2e-6], on]));
    for (gap, ends) in shapes {
        for along in [true, false] {
            let what = format!("{gap}, {ends:?}, {along}");
            let b = try_built(&disk_with_a_closed_rim(gap, ends, along))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
            near(sheet_area(&b), 9.0 * PI);
        }
    }
}

/// Rims open by more than the uncertainty: the rod is refused, and read as surfaces, with gaps closed
/// and healing, it is what is left of it with its findings, or the refusal: never a sheet of no face.
#[test]
fn a_rod_whose_rims_are_open_past_the_uncertainty_is_no_empty_sheet() {
    for gap in [0.01001, 0.02, 0.1] {
        for turned in [false, true] {
            let what = format!("{gap}, {turned}");
            let ex = rod_with_open_rims(gap, 2.0, turned);
            let e = try_built(&ex).map(|b| b.notes).expect_err(&what);
            assert_eq!(e.name(), "radial_order", "{what}: {e}");
            let mut opts = ReadOptions::default().closing_gaps().healing();
            opts.surfaces_of_refused = true;
            let r = read(&ex, &opts).unwrap();
            let doc = Document::default();
            let mut cx = scx_brep::op::PlainCx::new();
            match scx_step::build_body(&ex, &r.bodies[0], &opts, &mut cx.cx(&doc)) {
                Ok(b) => {
                    assert!(b.body.faces().len() > 0, "{what}: {:?}", b.notes);
                    assert!(!b.findings.list.is_empty(), "{what}: {:?}", b.notes);
                }
                Err(e) => assert_eq!(e.name(), "step_gap_past_body", "{what}: {e}"),
            }
        }
    }
}

/// A rim written from the end of its curve to its start, the gap between them a line of its own: the
/// edge is the rim, for the two would enclose nothing if it were the gap as well. The disk and the ring
/// have their areas, whichever of the two edges the loop names first.
#[test]
fn a_rim_written_from_its_end_whose_gap_is_a_line_is_the_rim() {
    for u in [1e-5, 0.01, 0.1] {
        for part in [0.3, 0.9] {
            for turned in [false, true] {
                for line_first in [false, true] {
                    let what = format!("{u}, {part}, {turned}, {line_first}");
                    let gap = part * u;
                    let b = try_built(&disk_with_a_line_over_the_gap(gap, u, turned, line_first))
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_eq!(hairpins_of(&b), 0, "{what}: {:?}", b.notes);
                    let areas = face_areas(&b);
                    assert_eq!(areas.len(), 2, "{what}");
                    for (got, want) in areas.into_iter().zip([9.0 * PI, 27.0 * PI]) {
                        assert!(
                            (got - want).abs() <= gap + gap * gap,
                            "{what}: {got}, {want}"
                        );
                    }
                }
            }
        }
    }
}

/// A disk of radius 3 in a ring of radius 6 in a file of uncertainty `u`. The rim between them is one
/// edge from the end of its spline to its start (against the spline where `turned`), and a line back
/// over the `gap`; the line is the first of the loop where `line_first`.
fn disk_with_a_line_over_the_gap(gap: f64, u: f64, turned: bool, line_first: bool) -> Exchange {
    let mut w = W::default();
    let (r, up, x) = (3.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ends = [[r, -gap, 0.0], [r, 0.0, 0.0]].map(|p| (w.vertex(p), p));
    let [(a, _), (b, _)] = ends;
    let on = oval_to(&mut w, r, 0.0, Some(0), 1.0, gap);
    let around = if turned {
        w.add(format!("EDGE_CURVE('',#{b},#{a},#{on},.F.)"))
    } else {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)"))
    };
    let line = w.line_edge(ends[1], ends[0], true);
    let c = w.vertex([2.0 * r, 0.0, 0.0]);
    let outer = w.circle([0.0; 3], up, x, 2.0 * r);
    let outer = w.add(format!("EDGE_CURVE('',#{c},#{c},#{outer},.T.)"));
    let plane = w.plane([0.0; 3], up, x);
    let mut inside = vec![w.oe(around, !turned), w.oe(line, true)];
    let mut hole = vec![w.oe(line, false), w.oe(around, turned)];
    if line_first {
        inside.reverse();
        hole.reverse();
    }
    let disk = w.bound(&inside, true, true);
    let hole = w.bound(&hole, false, true);
    let edge = [w.oe(outer, true)];
    let edge = w.bound(&edge, true, true);
    let faces = [
        w.face(&[disk], plane, true),
        w.face(&[edge, hole], plane, true),
    ];
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    w.file_in(&[sheet], u, false)
}

/// The edge over the gap is a line of its own in files of other uncertainties too, with the rim
/// starting at other places and the edge written either way.
#[test]
fn an_open_rim_is_read_at_every_uncertainty_and_start() {
    for u in [1e-5, 0.01, 0.1] {
        for part in [0.3, 0.999] {
            for at in [0.0, 0.613, 1.226, 1.9, PI] {
                for turned in [false, true] {
                    let what = format!("{u}, {part}, {at}, {turned}");
                    let gap = part * u;
                    let b = try_built(&disk_in_a_ring_turned(gap, u, at, turned))
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
                    let areas = face_areas(&b);
                    assert_eq!(areas.len(), 2, "{what}");
                    for (got, want) in areas.into_iter().zip([9.0 * PI, 27.0 * PI]) {
                        assert!((got - want).abs() <= gap + 1e-6, "{what}: {got}, {want}");
                    }
                }
            }
        }
    }
}

/// Two vertices a hair less than twice the gap apart are its two ends; a hair more, and the edge stays
/// the whole rim, which the findings name.
#[test]
fn the_ends_of_a_gap_are_at_most_twice_as_far_apart() {
    for gap in [0.001, 0.009] {
        for (times, right) in [(2.0 - 1e-6, true), (2.0 + 1e-6, false)] {
            let x = (times * times - 1.0_f64).sqrt();
            let ex = disk_in_a_ring_with_an_open_rim(gap, [[0.0; 3], [x, 0.0, 0.0]]);
            let b = try_built(&ex).unwrap_or_else(|e| panic!("{gap}, {times}: {e}"));
            assert_eq!(b.findings.list.is_empty(), right, "{gap}, {times}");
            assert_eq!(b.body.faces().len(), 2, "{gap}, {times}");
            let disk = face_areas(&b)[0];
            assert_eq!(
                (disk - 9.0 * PI).abs() < 0.01,
                right,
                "{gap}, {times}: {disk}"
            );
        }
    }
}

/// A short arc of a rim that runs over the rim's joint is that arc and no line, down to hardly more
/// than the zone, on a rim that closes and on one open by less than the arc is long.
#[test]
fn a_short_arc_over_the_joint_of_a_rim_stays_an_arc() {
    for (gap, long) in [(0.0, 3e-5), (0.0, 0.01), (0.0, 0.5), (0.001, 0.5)] {
        let off = |s: f64| [3.0 * (fmath::cos(s / 3.0) - 1.0), 3.0 * fmath::sin(s / 3.0)];
        let mut w = W::default();
        let [a, b] = [0.5 * long, -0.5 * long].map(|s| {
            let [x, y] = off(s);
            w.vertex([3.0 + x, y, 0.0])
        });
        let on = oval_to(&mut w, 3.0, 0.0, Some(0), 1.0, gap);
        let around = w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)"));
        let short = w.add(format!("EDGE_CURVE('',#{b},#{a},#{on},.T.)"));
        let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let uses = [w.oe(around, true), w.oe(short, true)];
        let bound = w.bound(&uses, true, true);
        let face = w.face(&[bound], plane, true);
        let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
        let b = try_built(&w.file_in(&[sheet], 0.01, false))
            .unwrap_or_else(|e| panic!("{gap}, {long}: {e}"));
        let lines = |n: &Note| matches!(n, Note::SegmentBetweenVertices { .. });
        assert!(!b.notes.iter().any(lines), "{gap}, {long}: {:?}", b.notes);
        assert_eq!(b.body.edges().len(), 2, "{gap}, {long}");
        assert!(
            (sheet_area(&b) - 9.0 * PI).abs() <= 1e-6 + 3.0 * gap,
            "{gap}, {long}"
        );
    }
}

/// The search for such rims is paid for and stops when asked: with the work the read takes it is read,
/// with less it ends as [`BuildError::Exhausted`], and stopped as [`BuildError::Cancelled`].
#[test]
fn a_rim_whose_gap_is_a_line_is_read_on_a_budget() {
    let ex = disk_with_a_line_over_the_gap(0.003, 0.01, false, false);
    let (made, all) = built_on(&ex, u64::MAX, false);
    assert!(made.is_ok(), "{:?}", made.err());
    // the least that is enough
    let (mut less, mut enough) = (0, all);
    while enough - less > 1 {
        let mid = less + (enough - less) / 2;
        if built_on(&ex, mid, false).0.is_ok() {
            enough = mid;
        } else {
            less = mid;
        }
    }
    assert!(less > 0);
    for limit in (0..less.min(40)).chain([less]) {
        let e = built_on(&ex, limit, false).0.map(|b| b.notes).unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit}: {e}"
        );
    }
    let e = built_on(&ex, u64::MAX, true)
        .0
        .map(|b| b.notes)
        .unwrap_err();
    assert!(matches!(e, BuildError::Cancelled), "{e}");
}

/// What is not a wall's end keeps the file's own fault: a ring marked as a face's outer bound
/// stays the whole of that bound, with the box's outline as its hole, and a wall wider than the
/// uncertainty stays with its caps and holes. Neither is read as the box.
#[test]
fn a_ring_that_bounds_a_face_and_a_wide_walls_caps_are_kept() {
    let named = |ex: &Exchange, what: &str| match try_built(ex) {
        Ok(b) => panic!("{what}: {:?}", b.notes),
        Err(e) => e.name(),
    };
    for (rings, want) in [
        ([Ring::Outer, Ring::InLoop], "vertex_on_two_loops"),
        ([Ring::InLoop, Ring::Outer], "sides_disagree"),
        ([Ring::Outer; 2], "vertex_on_two_loops"),
    ] {
        let what = format!("{rings:?}");
        assert_eq!(
            named(&walled_box(0.002, rings, false), &what),
            want,
            "{what}"
        );
    }
    for ring in [Ring::Cap, Ring::Hole] {
        for turned in [false, true] {
            let what = format!("{ring:?}, {turned}");
            let got = named(&walled_box(0.02, [ring; 2], turned), &what);
            assert_eq!(got, "step_waits_non_manifold", "{what}");
        }
    }
}

/// A wall whose end circles reach past the file's uncertainty (radius 0.02 mm, so 0.04 mm
/// from their vertex) is not a hairpin: it is kept as written, and, running along one line
/// both ways, leaves the shell without sides (the pin keeps it too, and its check fails it).
#[test]
fn a_wall_wider_than_the_uncertainty_is_kept() {
    let e = try_built(&box_with_a_wall_on_its_edge(0.02))
        .map(|b| b.notes)
        .unwrap_err();
    assert_eq!(e.name(), "step_not_orientable", "{e}");
}

/// PF1881: the sliver pass reads to the zone (1e-5 mm), while the body's check takes two edges
/// within the sum of their reaches (up to twice it) as one where they share their vertices (a
/// lens, `a_face_between_two_edges_within_the_tolerance_is_left_out_as_read`). A strip past
/// the zone and within twice it whose long sides share no vertex (its ends are edges as long
/// as it is wide) is a face scx holds: kept, 7 faces, the box's 6000 mm³, nothing found, at the
/// file's uncertainty of 1e-6 and of the zone alike.
#[test]
fn a_strip_past_the_zone_and_within_twice_it_is_kept_and_found_clean() {
    for unc in [1e-6, 1e-5] {
        for width in [1.2e-5, 1.5e-5, 1.9e-5, 2.1e-5] {
            let b = built(&box_with_slivers_in(width, None, unc));
            assert_eq!(
                counts(&b),
                [2, 2, 7, 15, 10],
                "{unc} {width}: {:?}",
                b.notes
            );
            assert!(
                slivers_dropped(&b).is_empty(),
                "{unc} {width}: {:?}",
                b.notes
            );
            near(vol(&b), 6000.0);
        }
    }
}

/// The pin's `a_closed_circle_beside_a_quarter_line_keeps_one_edge_and_checks_cleanly`
/// (#26133): a disk of radius 0.05 mm far out at x = 10000, its full circle starting on the
/// quarter line or a hair to either side of it, at a file uncertainty of 1e-7 mm. It is one
/// face, one edge and one vertex, at the file's point, found clean, of area `pi r^2`.
#[test]
fn a_closed_circle_beside_a_quarter_line_keeps_one_edge_and_checks_cleanly() {
    let radius = 0.05;
    let center = [10_000.0, 0.0, 0.0];
    for angle in [0.0, 1e-7, -1e-7, 1e-3] {
        let mut w = W::default();
        let point = [
            center[0] + radius * fmath::cos(angle),
            radius * fmath::sin(angle),
            0.0,
        ];
        let vertex = w.vertex(point);
        let circle = w.circle(center, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], radius);
        let edge = w.add(format!("EDGE_CURVE('',#{vertex},#{vertex},#{circle},.T.)"));
        let use_ = w.oe(edge, true);
        let bound = w.bound(&[use_], true, true);
        let plane = w.plane(center, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let face = w.face(&[bound], plane, true);
        let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{open}))"));
        let s = built(&w.file_in(&[model], 1e-7, false));
        assert_eq!(s.kind, SolidOrSheet::Sheet, "{angle:e}");
        assert_eq!(counts(&s), [1, 1, 1, 1, 1], "{angle:e}: {:?}", s.notes);
        assert_eq!(points_of(&s), vec![point], "{angle:e}");
        assert!(
            s.raised.is_empty() && s.notes.is_empty(),
            "{angle:e}: {:?}",
            s.notes
        );
        let a = sheet_area(&s);
        assert!((a - PI * radius * radius).abs() < 1e-10, "{angle:e}: {a}");
    }
}

/// The pin's `cube_with_its_top_plane_lifted`: a 10 mm cube stating `uncertainty`, its top
/// face's PLANE written `lift` above the four LINEs and vertices that bound it.
fn cube_with_its_top_plane_lifted(lift: f64, uncertainty: f64) -> Exchange {
    turned_cube_with_its_top_plane_lifted(lift, uncertainty, |p| p)
}

/// [`cube_with_its_top_plane_lifted`] with every corner moved by `at` (a rigid motion), the
/// top plane through its moved first corner plus `lift` along the moved top's unit normal.
fn turned_cube_with_its_top_plane_lifted(
    lift: f64,
    uncertainty: f64,
    at: impl Fn(V) -> V,
) -> Exchange {
    let corners: [V; 8] = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 10.0],
    ]
    .map(&at);
    // Each face's corners counter-clockwise seen from outside; the top one is the second.
    let cycles: [[usize; 4]; 6] = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let mut w = W::default();
    let vertices: Vec<u64> = corners.iter().map(|&p| w.vertex(p)).collect();
    let mut edges = std::collections::HashMap::<(usize, usize), u64>::new();
    let mut faces = Vec::new();
    for (f, cycle) in cycles.iter().enumerate() {
        let mut oes = Vec::new();
        for (k, &a) in cycle.iter().enumerate() {
            let z = cycle[(k + 1) % cycle.len()];
            let (lo, hi) = (a.min(z), a.max(z));
            let e = *edges.entry((lo, hi)).or_insert_with(|| {
                w.line_edge(
                    (vertices[lo], corners[lo]),
                    (vertices[hi], corners[hi]),
                    true,
                )
            });
            oes.push(w.oe(e, a == lo));
        }
        let [p, q, r] = [corners[cycle[0]], corners[cycle[1]], corners[cycle[2]]];
        let x = sub3(q, p);
        let normal = cross3(x, sub3(r, q));
        let bound = w.bound(&oes, true, true);
        let origin = if f == 1 {
            let n = normal;
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            [
                p[0] + lift * n[0] / len,
                p[1] + lift * n[1] / len,
                p[2] + lift * n[2] / len,
            ]
        } else {
            p
        };
        let plane = w.plane(origin, normal, x);
        faces.push(w.face(&[bound], plane, true));
    }
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('lifted top',#{shell})"));
    w.file_in(&[solid], uncertainty, false)
}

/// The pin's `a_vertex_on_an_edge_off_its_face_covers_its_gap_from_the_face` (#25648): the
/// cube's top PLANE lies `lift` above its top edges and corners, a hundred times what the file
/// states, so only the edges' own gap covers the corners.
#[test]
fn a_vertex_on_an_edge_off_its_face_covers_its_gap_from_the_face() {
    for (lift, uncertainty) in [(1e-3, 1e-5), (1e-2, 1e-4)] {
        let s = built(&cube_with_its_top_plane_lifted(lift, uncertainty));
        assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{lift}: {:?}", s.notes);
        // The lift as the file's plane holds it: `10 + lift` rounded (exact: Sterbenz), 5.5e-16
        // under 1e-3. The edges' gap is read to its last digits (PF2235), so the bar is the
        // lift made, not asked.
        lifted_edges_raised(&s, (10.0 + lift) - 10.0, 4);
        // The body lies between the edges and the plane: within the top's area times `lift`.
        assert!(
            (vol(&s) - 1000.0).abs() <= 100.0 * lift * (1.0 + 1e-9),
            "{lift}: {}",
            vol(&s)
        );
    }
}

/// The pin's `a_vertex_on_a_circle_off_its_cap_covers_its_gap_from_the_cap` (#25648): a
/// cylinder of radius 5 and height 10 whose top PLANE is written `lift` above its top circle.
#[test]
fn a_vertex_on_a_circle_off_its_cap_covers_its_gap_from_the_cap() {
    let lift = 1e-3;
    let mut w = W::default();
    let c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0 + lift], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('lifted cap',#{shell})"));
    let s = built(&w.file_in(&[solid], 1e-5, false));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{:?}", s.notes);
    // The lift the file's plane holds, `10 + lift` rounded, 5.5e-16 under 1e-3, as in the test above:
    // the gap from the circle's stored centre is read to its last digits (PF10536).
    lifted_edges_raised(&s, (10.0 + lift) - 10.0, 1);
    let (want, cap) = (PI * 25.0 * 10.0, PI * 25.0 * lift);
    assert!((vol(&s) - want).abs() <= cap * (1.0 + 1e-9), "{}", vol(&s));
}

/// The lifted top's edges (`n` of them), and only they, are raised from the file's uncertainty
/// to their gap from the plane, `lift`: by the edge's own gap, never more. The pin raised each
/// corner on them to cover its own gap from the top (#25648); in scx a vertex is a ball and an
/// edge a tube whose distances add (scx-check gaps), so a corner on a raised edge needs no
/// accuracy of its own: none is recorded, and [`built`] found the body clean.
#[track_caller]
fn lifted_edges_raised(s: &Built, lift: f64, n: usize) {
    let mut raised: Vec<u64> = s.raised.iter().map(|r| r.entity).collect();
    raised.dedup();
    assert_eq!(raised.len(), n, "{:?}", s.raised);
    for r in &s.raised {
        assert!(
            r.after >= lift && r.after <= lift * (1.0 + 1e-9),
            "{lift}: {r:?}"
        );
    }
    assert!(s.body.vertices().all(|v| v.accuracy().is_none()), "{lift}");
}

/// The pin's `a_grooved_cone_with_apex_cap_and_band_in_one_face_splits_and_closes` (#25903):
/// a 45 degree cone opening up +z from its apex at the origin (radius z), cut by a groove
/// round its axis from z = 4 to 6 down to radius 2, written as one conical face bounded by a
/// `VERTEX_LOOP` at the apex and its circles at z = 4, 6 and 10: the apex cap and the upper
/// band. It splits into the two and closes with the volume of a cone, a cylinder and a frustum.
#[test]
fn a_grooved_cone_with_apex_cap_and_band_in_one_face_splits_and_closes() {
    let rg = 2.0;
    let mut w = W::default();
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    // A circle counter-clockwise about +z of radius `r` at height `h`, its vertex on +x.
    let ring = |w: &mut W, r: f64, h: f64| ring_edge(w, [0.0, 0.0, h], z, x, r);
    let (e4, e6, e10) = (
        ring(&mut w, 4.0, 4.0),
        ring(&mut w, 6.0, 6.0),
        ring(&mut w, 10.0, 10.0),
    );
    let (g4, g6) = (ring(&mut w, rg, 4.0), ring(&mut w, rg, 6.0));
    let apex = w.vertex([0.0; 3]);
    let a = w.axis([0.0, 0.0, 4.0], z, x);
    let cone = w.add(format!("CONICAL_SURFACE('',#{a},4.,{})", real(PI / 4.0)));
    // The cone's (angle, height) turn about its outward normal: a loop running +u (counter-
    // clockwise about +z) has the face above it.
    let point = w.add(format!("VERTEX_LOOP('',#{apex})"));
    let point = w.add(format!("FACE_BOUND('',#{point},.T.)"));
    let loop_of = |w: &mut W, e: u64, ccw: bool| {
        let o = w.oe(e, ccw);
        w.bound(&[o], false, true)
    };
    let cone_bounds = [
        point,
        loop_of(&mut w, e4, false),
        loop_of(&mut w, e6, true),
        loop_of(&mut w, e10, false),
    ];
    let cone_face = w.face(&cone_bounds, cone, true);
    let low_plane = w.plane([0.0, 0.0, 4.0], z, x);
    let low = [loop_of(&mut w, e4, true), loop_of(&mut w, g4, false)];
    let low = w.face(&low, low_plane, true);
    let high_plane = w.plane([0.0, 0.0, 6.0], [0.0, 0.0, -1.0], x);
    let high = [loop_of(&mut w, e6, false), loop_of(&mut w, g6, true)];
    let high = w.face(&high, high_plane, true);
    let ca = w.axis([0.0; 3], z, x);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{ca},{})", real(rg)));
    let floor = [loop_of(&mut w, g4, true), loop_of(&mut w, g6, false)];
    let floor = w.face(&floor, cyl, true);
    let top_plane = w.plane([0.0, 0.0, 10.0], z, x);
    let top = [loop_of(&mut w, e10, true)];
    let top = w.face(&top, top_plane, true);
    let shell = closed_shell(&mut w, &[cone_face, low, high, floor, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('grooved cone',#{shell})"));
    let s = built(&w.file_in(&[solid], 1e-6, false));
    let [regions, shells, faces, _, vertices] = counts(&s);
    assert_eq!(
        [regions, shells, faces, vertices],
        [2, 2, 6, 6],
        "{:?}",
        s.notes
    );
    assert!(
        matches!(s.notes.as_slice(), [Note::BandsSplit { bands: 2, .. }]),
        "{:?}",
        s.notes
    );
    let want = (PI / 3.0) * (64.0 + 4.0 * (36.0 + 60.0 + 100.0)) + PI * rg * rg * 2.0;
    near(vol(&s), want);
}

/// The pin's `a_cone_band_with_two_rims_winding_alike_imports_closed` (#26381, its
/// `cone_band_rims_same_winding.step` and `cone_band_split_rim_same_winding.step`): a capped
/// cone band from r = 3 to r = 5, height 2, whose two rims both run +u in the cone's face (the
/// upper one whole or as two half circles), and the same files with both bounds turned to
/// run -u. The rim written backwards is turned (`bands::turn_band_rim`), so each is one
/// closed frustum of three faces: volume `98 pi / 3` and area `(34 + 16 sqrt 2) pi`.
#[test]
fn a_cone_band_with_two_rims_winding_alike_imports_closed() {
    use core::f64::consts::SQRT_2;
    for positive in [
        include_str!("data/cone_band_rims_same_winding.step"),
        include_str!("data/cone_band_split_rim_same_winding.step"),
    ] {
        let bounds: Vec<&str> = positive
            .lines()
            .filter(|l| l.contains("=FACE_BOUND("))
            .take(2)
            .collect();
        assert_eq!(bounds.len(), 2);
        let mut negative = positive.to_owned();
        for b in bounds {
            assert!(b.ends_with(",.T.);"), "{b}");
            negative = negative.replace(b, &b.replace(",.T.);", ",.F.);"));
        }
        for text in [positive, negative.as_str()] {
            let s = built(&parse(text).unwrap().exchange);
            assert_eq!(s.kind, SolidOrSheet::Solid);
            assert_eq!(counts(&s)[2], 3);
            let want = 98.0 * PI / 3.0;
            assert!(
                (vol(&s) - want).abs() < 1e-9 * want,
                "{} against {want}",
                vol(&s)
            );
            let want = (34.0 + 16.0 * SQRT_2) * PI;
            let got = sheet_area(&s);
            assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
        }
    }
}

/// The pin's `a_straight_spline_edge_whose_vertices_lie_off_it_is_the_segment_between_them`
/// (#26236): a 40 x 25 x 12 block, in a file of 1e-5 mm, whose edge along y at x = 0, z = 12 is
/// a cubic B-spline with four collinear, evenly spaced poles 0.75 mm along -x off the edge's
/// line, spanning `span` of the edge. Where both vertices lie past one end of the spline (so
/// both feet are that end), the straight spline is read as its line, the edge the piece of it
/// between the vertices' feet (the pin's `open_or_closed` `map_line`); elsewhere the spline is
/// the edge and the vertices' gaps are raised, as for a LINE whose vertices lie off it. Either
/// way the block is one solid of the six planes: 6 faces and volume 40 * 25 * 12. A spline
/// that bows 0.5 mm further is no line: with both vertices past one end it stays degenerate.
#[test]
fn a_straight_spline_edge_whose_vertices_lie_off_it_is_read_on_its_line() {
    let block = |bow: f64, span: [f64; 2]| {
        let mut w = W::default();
        let style = BoxStyle {
            spline_edge: Some((0.75, bow, span)),
            ..BoxStyle::default()
        };
        let faces = box_faces(&mut w, [0.0; 3], [40.0, 25.0, 12.0], style, &mut |_, _| {
            Vec::new()
        });
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
        try_built(&w.file_in(&[solid], 1e-5, false))
    };
    for span in [
        [0.0, 1.0],
        [0.2, 0.8],
        [1.2, 1.6],
        [1.6, 1.2],
        [-0.6, -0.2],
        [1.0 - 8e-8, 1.4],
        [1.0 - 8e-11, 1.4],
        [-0.4, 8e-11],
    ] {
        let s = block(0.0, span).unwrap_or_else(|e| panic!("{span:?}: {e} ({})", e.name()));
        assert_eq!(s.kind, SolidOrSheet::Solid, "{span:?}");
        assert_eq!(counts(&s)[2], 6, "{span:?}");
        let want = 40.0 * 25.0 * 12.0;
        assert!(
            (vol(&s) - want).abs() < 1e-6 * want,
            "{span:?}: {} against {want}",
            vol(&s)
        );
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::SegmentBetweenVertices { .. })),
            "{span:?}: {:?}",
            s.notes
        );
    }
    assert!(matches!(
        block(0.5, [1.2, 1.6]),
        Err(BuildError::Degenerate { .. })
    ));
}

/// The pin's `seat_seam_trims` case: a file seam fitted a sliver inside its surface's base
/// period (the tube's net turned a little about its axis, so the seam line the file writes at
/// angle 0 lies just inside the period's start or end). The pin seats such trims on the
/// period's line because its seam completion deletes and inserts the seam again; the
/// assembler keeps the file's seam where its feet put it and inserts nothing, so the tube
/// imports closed with the volume of the tube whose seam is on its line.
#[test]
fn a_spline_tube_whose_seam_lies_a_sliver_inside_its_period_imports_closed() {
    let base = include_str!("data/spline_tube_top_vertex_off_seam.step").replace(
        "#251=CARTESIAN_POINT('',(10.000000000000,0.000100000000,20.500000000000));",
        "#251=CARTESIAN_POINT('',(10.000000000000,0.000000000000,20.500000000000));",
    );
    // Turned by `a` (radians, a quarter turn one unit of the surface's `u`, the period 4): the
    // sliver is `a / (pi / 2)` of `u`, both under the pin's 1e-3 of the period.
    for a in [1e-4, -1e-4, 1e-3, -1e-3] {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let text: String = base
            .lines()
            .map(|line| {
                let Some(rest) = line.strip_prefix('#') else {
                    return format!("{line}\n");
                };
                let Some((id, coords)) = rest.split_once("=CARTESIAN_POINT('',(") else {
                    return format!("{line}\n");
                };
                let id: u32 = id.parse().unwrap();
                if !(100..=125).contains(&id) {
                    return format!("{line}\n");
                }
                let xyz: Vec<f64> = coords
                    .trim_end_matches("));")
                    .split(',')
                    .map(|x| x.parse().unwrap())
                    .collect();
                let (x, y) = (xyz[0] * c + xyz[1] * s, -xyz[0] * s + xyz[1] * c);
                format!(
                    "#{id}=CARTESIAN_POINT('',({x:.15},{y:.15},{:.15}));\n",
                    xyz[2]
                )
            })
            .collect();
        let b = built(&parse(&text).unwrap().exchange);
        assert_eq!(b.kind, SolidOrSheet::Solid, "{a}");
        assert_eq!(counts(&b)[2], 3, "{a}");
        // The tube turned is the same tube to within its cubic circle's change under the
        // turn (under 1e-6 mm here): the volume of the seam-on-line import.
        assert!((vol(&b) - 6284.944665).abs() <= 1e-4, "{a}: {}", vol(&b));
        assert!(
            !b.notes.iter().any(|n| matches!(n, Note::OntoSeam { .. })),
            "{a}: {:?}",
            b.notes
        );
    }
}

/// Row PF2658: the lifted cube turned about two axes and moved off the origin, so its corners,
/// lines and plane are rounded. The top plane's closed-form gap (PF2235) is read to its last
/// digits, and the exact pcurve writer's own reading of the same distance, at a rounded sample
/// point, stood up to 5e-15 above it: the writer then found the edge off the face past its
/// reach and the body refused `pcurve_off_surface` (on 356 of 400 such turns; SolidCraft
/// extracts 25538, 26140 and 26145 the same way, which the pin builds). The edge's recorded
/// gap is raised to the writer's reading, still a bound, and the body builds with the four
/// top edges raised to the lift.
#[test]
fn a_turned_cube_with_its_top_lifted_records_the_gap_its_writer_reads() {
    for (a, b, lift) in [
        (0.2233, 0.3639, 3.027e-4),
        (1.3878, 0.9674, 9.299e-4),
        (1.196, 0.868, 2.916e-3),
    ] {
        let (sa, ca) = (fmath::sin(a), fmath::cos(a));
        let (sb, cb) = (fmath::sin(b), fmath::cos(b));
        let at = move |p: V| {
            let (x, y, z) = (p[0] + 3.3, p[1] - 7.1, p[2] + 12.9);
            let (x, y) = (ca * x - sa * y, sa * x + ca * y);
            let (y, z) = (cb * y - sb * z, sb * y + cb * z);
            [x + 101.0, y + 57.0, z - 33.0]
        };
        let s = built(&turned_cube_with_its_top_plane_lifted(lift, 1e-5, at));
        assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{lift}: {:?}", s.notes);
        let mut raised: Vec<u64> = s.raised.iter().map(|r| r.entity).collect();
        raised.dedup();
        assert_eq!(raised.len(), 4, "{lift}: {:?}", s.raised);
        for r in &s.raised {
            assert!((r.after - lift).abs() <= 1e-9 * lift, "{lift}: {r:?}");
        }
    }
}

// ---- PF4956 (unclear-probe-2, slice 2): pin cases of #30403, #32465 and #32466 -------------

/// Pin `step_lines_held_from_1_km_are_read_from_their_first_vertex` (#30403, the first of
/// solidcraft#30402's tests that is not about the pin's own `Assembly::anchoring_lines`): the
/// 10 x 20 x 30 box whose every edge lies on a LINE held from a point 1 km back along it (as
/// OCCT, so FreeCAD, holds a short edge) is the box: 6 faces, 12 edges, 8 vertices, volume
/// 6000 and nothing found. The pin's other tests of the PR drive its private `anchored_line`
/// and `Assembly` re-holding; scx's assembler reads the foot of each vertex on the line and
/// holds no parameter, so they have no counterpart.
#[test]
fn a_box_on_lines_held_from_1_km_is_the_box() {
    let far = built(&cube(BoxStyle {
        far_line: Some(1e6),
        ..BoxStyle::default()
    }));
    let near_box = built(&cube(BoxStyle::default()));
    assert_eq!(counts(&far), counts(&near_box));
    assert_eq!(counts(&far), [2, 2, 6, 12, 8]);
    near(vol(&far), 6000.0);
}

/// Pin `a_ball_less_a_wedge_through_its_spheres_poles_keeps_its_part` (#32465, solidcraft
/// #31934): a ball whose centre is on an edge of a block, less the block's part of it: what is
/// left once a wedge of angle `w` about one of the ball's diameters is taken out, (1 - w / 2 pi)
/// of the ball, closed by the wedge's two half disks. On the block's bottom and top edges one
/// pole of the sphere is a vertex of the face's bound and the other lies inside the face, at
/// the end of the sphere's seam, which the loop runs along out and back. The pin turned the
/// face's axis to another with the seam still in its loop and refused it, or read it as the
/// block's part of the sphere, a dent. Volume `share 4/3 pi r^3` and area `share 4 pi r^2 + pi
/// r^2`, to 1e-7.
#[test]
fn a_ball_less_a_wedge_through_its_spheres_poles_keeps_its_part() {
    let (r, quarter) = (2.0, 0.5 * PI);
    let (x, y, z): (V, V, V) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    // The diameter, the wedge's first side, its angle, and the pole inside the face.
    for (name, e, first, angle, inside) in [
        ("bottom edge", x, y, quarter, Some(neg(z))),
        ("top edge", x, neg(z), quarter, Some(z)),
        ("flat", x, neg(z), PI, None),
        ("inner upright edge", z, x, 3.0 * quarter, None),
    ] {
        for (c, split) in [
            ([0.0; 3], true),
            ([10.0, 3.0, 17.0], true),
            ([10.0, 3.0, 17.0], false),
        ] {
            let at = |d: V| -> V { std::array::from_fn(|i| c[i] + r * d[i]) };
            let up = cross3(e, first);
            let turned = |t: f64| -> V {
                std::array::from_fn(|i| fmath::cos(t) * first[i] + fmath::sin(t) * up[i])
            };
            let second = turned(angle);
            let mut w = W::default();
            let (from, to) = (w.vertex(at(neg(e))), w.vertex(at(e)));
            let diameter = w.line_edge((from, at(neg(e))), (to, at(e)), true);
            // The half circle from -e through `d` to e, in two edges where `d` is a pole and
            // `split`.
            let arc = |w: &mut W, d: V| -> Vec<u64> {
                let k = w.circle(c, cross3(neg(e), d), neg(e), r);
                if split && d[2].abs() > 0.999 {
                    let v = w.vertex(at(d));
                    vec![
                        w.add(format!("EDGE_CURVE('',#{from},#{v},#{k},.T.)")),
                        w.add(format!("EDGE_CURVE('',#{v},#{to},#{k},.T.)")),
                    ]
                } else {
                    vec![w.add(format!("EDGE_CURVE('',#{from},#{to},#{k},.T.)"))]
                }
            };
            let (a, b) = (arc(&mut w, first), arc(&mut w, second));
            let run = |w: &mut W, edges: &[u64], forward: bool| -> Vec<u64> {
                if forward {
                    edges.iter().map(|e| w.oe(*e, true)).collect()
                } else {
                    edges.iter().rev().map(|e| w.oe(*e, false)).collect()
                }
            };
            let mut uses = run(&mut w, &a, true);
            if let Some(pole) = inside {
                let k = w.circle(c, cross3(e, pole), e, r);
                let v = w.vertex(at(pole));
                let seam = w.add(format!("EDGE_CURVE('',#{to},#{v},#{k},.T.)"));
                uses.extend([w.oe(seam, true), w.oe(seam, false)]);
            }
            uses.extend(run(&mut w, &b, false));
            let bx = w.bound(&uses, true, true);
            let frame = w.axis(c, z, x);
            let sphere = w.add(format!("SPHERICAL_SURFACE('',#{frame},{})", real(r)));
            let ball = w.face(&[bx], sphere, true);
            let mut uses = run(&mut w, &a, false);
            uses.push(w.oe(diameter, true));
            let bx = w.bound(&uses, true, true);
            let plane = w.plane(c, up, e);
            let side_a = w.face(&[bx], plane, true);
            let mut uses = run(&mut w, &b, true);
            uses.push(w.oe(diameter, false));
            let bx = w.bound(&uses, true, true);
            let plane = w.plane(c, cross3(second, e), e);
            let side_b = w.face(&[bx], plane, true);
            let shell = closed_shell(&mut w, &[ball, side_a, side_b]);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('{name}',#{shell})"));
            let s = try_built(&w.file(&[solid]))
                .unwrap_or_else(|e| panic!("{name} at {c:?}: {e} ({})", e.name()));
            let share = 1.0 - angle / (2.0 * PI);
            let (volume, surface) = (
                share * 4.0 / 3.0 * PI * r * r * r,
                share * 4.0 * PI * r * r + PI * r * r,
            );
            let got = (vol(&s), sheet_area(&s));
            assert!(
                (got.0 - volume).abs() < 1e-7 * volume && (got.1 - surface).abs() < 1e-7 * surface,
                "{name} at {c:?}: {got:?}, ({volume}, {surface}) expected"
            );
        }
    }
}

/// Pin `a_ball_bounded_by_its_seam_and_a_point_it_touches_at` (#32466, solidcraft#31933;
/// also the end-to-end form of the pin's `a_sphere_face_with_its_seam_and_one_more_bound_keeps
/// _its_axis`, whose `Assembly` call is private): a ball that touches another body at one
/// point, as SolidCraft writes it: its one face is bounded by its seam, from pole to pole and
/// back, and by a vertex loop at the touch point. The point takes nothing from the face,
/// wherever it lies: the whole ball, 4/3 pi r^3 (area 4 pi r^2). The pin took the seam's circle
/// for a round rim and refused the ball unless the point was on a pole.
#[test]
fn a_ball_bounded_by_its_seam_and_a_point_it_touches_at() {
    let r = 5.0;
    let mut misses = Vec::new();
    let sixth = 0.5 * 3.0_f64.sqrt();
    for d in [
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [-sixth, 0.0, 0.5],
        [0.48, 0.6, 0.64],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ] {
        let mut w = W::default();
        let (n, south) = (w.vertex([0.0, 0.0, r]), w.vertex([0.0, 0.0, -r]));
        // The meridian through +x: angle 0 at the north pole, pi at the south.
        let k = w.circle([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], r);
        let e = w.add(format!("EDGE_CURVE('',#{n},#{south},#{k},.T.)"));
        let uses = [w.oe(e, true), w.oe(e, false)];
        let seam = w.bound(&uses, true, true);
        let v = if d[2] == 1.0 {
            n
        } else if d[2] == -1.0 {
            south
        } else {
            w.vertex(d.map(|x| r * x))
        };
        let l = w.add(format!("VERTEX_LOOP('',#{v})"));
        let point = w.add(format!("FACE_BOUND('',#{l},.T.)"));
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},{})", real(r)));
        let face = w.face(&[seam, point], sphere, true);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
        let s = match try_built(&w.file(&[solid])) {
            Ok(s) => s,
            Err(e) => {
                misses.push(format!("touching at {d:?}: {e} ({})", e.name()));
                continue;
            }
        };
        let (volume, surface) = (4.0 / 3.0 * PI * r * r * r, 4.0 * PI * r * r);
        let got = (vol(&s), sheet_area(&s));
        if !((got.0 - volume).abs() < 1e-7 * volume && (got.1 - surface).abs() < 1e-7 * surface) {
            misses.push(format!(
                "touching at {d:?}: {got:?}, ({volume}, {surface}) expected"
            ));
        }
    }
    assert!(misses.is_empty(), "{misses:#?}");
}

/// Pin #33711 (`issue_33643_rectangular_trimmed_surface_honours_senses`, part 3): a closed
/// cylinder r 5, h 10 whose side is written on `RECTANGULAR_TRIMMED_SURFACE(cylinder, .F., .T.)`
/// with `same_sense` `.F.`: the senses differ, so the trimmed surface's normal is the basis's
/// reversed (ISO 10303-42) and the face, written against it, points out of the cylinder. It
/// is read as written (no note, no finding) and its volume is `pi r^2 h`. Each sense pair with
/// the face's sense to match gives the same body.
#[test]
fn a_cylinder_side_on_a_trimmed_surface_with_unequal_senses_is_read_as_written() {
    for (us, vs) in [(true, true), (false, true), (true, false), (false, false)] {
        let mut w = W::default();
        let c = cylinder(&mut w, [0.0, 0.0], 5.0, [0.0, 10.0]);
        let trimmed = w.add(format!(
            "RECTANGULAR_TRIMMED_SURFACE('',#{},0.,{},0.,10.,{},{})",
            c.surface,
            real(TAU),
            b(us),
            b(vs)
        ));
        let ring = [
            (c.circles[0], true),
            (c.seam, true),
            (c.circles[1], false),
            (c.seam, false),
        ];
        let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let side_bound = w.bound(&oes, true, true);
        let side_face = w.face(&[side_bound], trimmed, us == vs);
        let ob = w.oe(c.circles[0], false);
        let bottom_bound = w.bound(&[ob], true, true);
        let bottom_plane = w.plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let bottom = w.face(&[bottom_bound], bottom_plane, false);
        let ot = w.oe(c.circles[1], true);
        let top_bound = w.bound(&[ot], true, true);
        let top_plane = w.plane([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let top = w.face(&[top_bound], top_plane, true);
        let shell = closed_shell(&mut w, &[bottom, side_face, top]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('trimmed cyl',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert!(s.notes.is_empty(), "{us} {vs}: {:?}", s.notes);
        let want = PI * 25.0 * 10.0;
        assert!(
            (vol(&s) - want).abs() < 1e-9 * want,
            "{us} {vs}: {} against {want}",
            vol(&s)
        );
    }
}

/// What a file of [`vase`] gets wrong (#34147).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum VaseFault {
    None,
    /// The curved face's bound, its orientation the other way.
    Loop,
    /// The curved face's `same_sense`.
    Sense,
    /// The bound of the flat at angle 0, its orientation the other way.
    Flat,
    /// The bounds of both flats, their orientations the other way.
    Flats,
    /// Every face's bound, its orientation the other way.
    Loops,
}

/// The cubic Bézier (0, -10), (10, -10), (10, 10), (0, 10) in (radius, height), in the plane at
/// `angle` about z: it touches the z axis at both ends.
fn vase_profile(w: &mut W, angle: f64) -> u64 {
    stretched_profile(w, angle, 1.0)
}

/// [`vase_profile`] stretched by `stretch` along x.
fn stretched_profile(w: &mut W, angle: f64, stretch: f64) -> u64 {
    let (sin, cos) = fmath::sin_cos(angle);
    let points: Vec<u64> = [(0.0, -10.0), (10.0, -10.0), (10.0, 10.0), (0.0, 10.0)]
        .iter()
        .map(|&(r, h)| w.pt([stretch * r * cos, r * sin, h]))
        .collect();
    w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)",
        list(&points)
    ))
}

/// What the curved face of a [`vase`] lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum VaseWall {
    /// The spline profile, on a `SURFACE_OF_REVOLUTION`.
    Turned,
    /// The same profile, the turned face as a rational spline surface: its start line half way
    /// round the turn the vase leaves out.
    Net,
    /// The net turned the other way about, its natural normal inward.
    NetBack,
    /// The net stretched by [`STRETCH`] along x: no turned face, so it stays a net where the
    /// reader takes the other two as the revolutions they are.
    Oval,
    /// The stretched net turned the other way about.
    OvalBack,
    /// A ball of radius 10, its poles at the profile's ends.
    Ball,
}

/// How much longer along x the vases on a stretched net are than the turned one, and so how much
/// larger; a face's angle is the turned one's.
const STRETCH: f64 = 1.1;

impl VaseWall {
    /// The volume of the vase per radian of its width: half the integral of the profile's
    /// `r^2 dz`, for the spline 2700 / 7 and for the ball `2 / 3 r^3`.
    fn per_radian(self) -> f64 {
        match self {
            Self::Turned | Self::Net | Self::NetBack => 2700.0 / 7.0,
            Self::Oval | Self::OvalBack => STRETCH * 2700.0 / 7.0,
            Self::Ball => 2000.0 / 3.0,
        }
    }

    /// How far the wall is stretched along x.
    fn stretch(self) -> f64 {
        match self {
            Self::Oval | Self::OvalBack => STRETCH,
            Self::Turned | Self::Net | Self::NetBack | Self::Ball => 1.0,
        }
    }

    /// The profile at `angle` about z, from the low pole to the high one.
    fn profile(self, w: &mut W, angle: f64) -> u64 {
        if self != Self::Ball {
            return stretched_profile(w, angle, self.stretch());
        }
        let (sin, cos) = fmath::sin_cos(angle);
        // from -z towards the outward direction, so about its negative cross with +z
        w.circle([0.0; 3], [sin, -cos, 0.0], [0.0, 0.0, -1.0], 10.0)
    }

    /// The surface, its natural normal outward but for `NetBack`'s; `first` is the profile at angle 0.
    fn surface(self, w: &mut W, first: u64, width: f64) -> u64 {
        match self {
            Self::Turned => {
                let (o, d) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
                let about = w.add(format!("AXIS1_PLACEMENT('',#{o},#{d})"));
                w.add(format!("SURFACE_OF_REVOLUTION('',#{first},#{about})"))
            }
            Self::Ball => {
                let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                w.add(format!("SPHERICAL_SURFACE('',#{a},10.)"))
            }
            Self::Net | Self::NetBack | Self::Oval | Self::OvalBack => {
                let start = 0.5 * (width + TAU);
                let c = real(core::f64::consts::FRAC_1_SQRT_2);
                let (mut rows, mut weights) = (Vec::new(), Vec::new());
                for k in 0..9 {
                    let corner = k % 2 == 1;
                    let (sin, cos) = fmath::sin_cos(start + 0.25 * PI * f64::from(k % 8));
                    let reach = if corner {
                        core::f64::consts::SQRT_2
                    } else {
                        1.0
                    };
                    let row: Vec<u64> = [(0.0, -10.0), (10.0, -10.0), (10.0, 10.0), (0.0, 10.0)]
                        .iter()
                        .map(|&(r, h)| {
                            let r = r * reach;
                            w.pt([self.stretch() * r * cos, r * sin, h])
                        })
                        .collect();
                    rows.push(format!("({})", list(&row)));
                    let x = if corner { c.as_str() } else { "1." };
                    weights.push(format!("({x},{x},{x},{x})"));
                }
                if matches!(self, Self::NetBack | Self::OvalBack) {
                    rows.reverse();
                }
                w.add(format!(
                    "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,3,({}),.UNSPECIFIED.,.T.,.F.,.F.)\
                     B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(4,4),(0.,0.25,0.5,0.75,1.),(0.,1.),\
                     .UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
                     REPRESENTATION_ITEM('')SURFACE())",
                    rows.join(","),
                    weights.join(",")
                ))
            }
        }
    }
}

/// The faces of half a vase (#34147): [`vase_profile`] turned by `width` radians from angle 0,
/// and the two flats between it and the axis. Its volume is 1/2 width (integral of r^2 dz) =
/// 2700 / 7 width.
fn vase(w: &mut W, width: f64, fault: VaseFault) -> Vec<u64> {
    vase_on(w, VaseWall::Turned, width, fault)
}

/// [`vase`], its curved face on `wall`.
fn vase_on(w: &mut W, wall: VaseWall, width: f64, fault: VaseFault) -> Vec<u64> {
    let x = [1.0, 0.0, 0.0];
    let (low, high) = ([0.0, 0.0, -10.0], [0.0, 0.0, 10.0]);
    let (vl, vh) = (w.vertex(low), w.vertex(high));
    let first = wall.profile(w, 0.0);
    let last = wall.profile(w, width);
    let first_edge = w.add(format!("EDGE_CURVE('',#{vl},#{vh},#{first},.T.)"));
    let last_edge = w.add(format!("EDGE_CURVE('',#{vl},#{vh},#{last},.T.)"));
    let axis_edge = w.line_edge((vl, low), (vh, high), true);
    // The revolution's natural normal, about +z with the profile running up, points outward.
    let surface = wall.surface(w, first, width);
    let uses = [w.oe(last_edge, true), w.oe(first_edge, false)];
    let bound = w.bound(
        &uses,
        true,
        !matches!(fault, VaseFault::Loop | VaseFault::Loops),
    );
    let outward = !matches!(wall, VaseWall::NetBack | VaseWall::OvalBack);
    let curved = w.face(&[bound], surface, outward == (fault != VaseFault::Sense));
    let (sin, cos) = fmath::sin_cos(width);
    // the direction of the last meridian, stretched with it
    let along = wall.stretch() * cos;
    let length = fmath::hypot(along, sin);
    let (sin, cos) = (sin / length, along / length);
    let flat = |w: &mut W, normal: V, x: V, uses: [(u64, bool); 2], right: bool| {
        let plane = w.plane([0.0; 3], normal, x);
        let uses = uses.map(|(e, way)| w.oe(e, way));
        let bound = w.bound(&uses, true, right);
        w.face(&[bound], plane, true)
    };
    let start = flat(
        w,
        [0.0, -1.0, 0.0],
        x,
        [(first_edge, true), (axis_edge, false)],
        !matches!(fault, VaseFault::Flat | VaseFault::Flats | VaseFault::Loops),
    );
    let end = flat(
        w,
        [-sin, cos, 0.0],
        [cos, sin, 0.0],
        [(axis_edge, true), (last_edge, false)],
        !matches!(fault, VaseFault::Flats | VaseFault::Loops),
    );
    vec![curved, start, end]
}

/// [`vase`] as a solid of its own, built.
fn vase_built(width: f64, fault: VaseFault) -> Result<Built, BuildError> {
    vase_built_on(VaseWall::Turned, width, fault)
}

/// [`vase_on`] as a solid of its own, built.
fn vase_built_on(wall: VaseWall, width: f64, fault: VaseFault) -> Result<Built, BuildError> {
    let mut w = W::default();
    let faces = vase_on(&mut w, wall, width, fault);
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('vase',#{shell})"));
    try_built(&w.file(&[solid]))
}

/// The Full check of `s`'s body is clean.
#[track_caller]
fn full_clean(s: &Built) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = scx_check::check(&s.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(f.is_clean(), "{f:?}");
}

fn turned(s: &Built) -> usize {
    s.notes
        .iter()
        .filter(|n| {
            matches!(
                n,
                Note::TurnedFace { .. }
                    | Note::TurnedShell { .. }
                    | Note::NarrowerLune { turned: true, .. }
            )
        })
        .count()
}

/// How the curved face of a vase was settled between its poles: noted as the narrower of two
/// readings, and whether that turned it.
fn narrower(s: &Built) -> Option<bool> {
    let mut said = s.notes.iter().filter_map(|n| match n {
        Note::NarrowerLune { turned, .. } => Some(*turned),
        _ => None,
    });
    let first = said.next();
    assert!(said.next().is_none(), "{:?}", s.notes);
    first
}

/// #34147 (#33963): a spline that touches the axis at both ends, turned by more than half a
/// turn, is as wide as its loop says (the pin read 4.7 rad as 1.58 rad, 610.66 mm^3 for
/// 1812.86), with nothing turned over: half a turn, just under and just over it too.
#[test]
fn a_spline_between_two_poles_turned_past_half_a_turn_keeps_its_width() {
    for width in [0.2, 1.2, 3.0, PI - 1e-3, PI, PI + 1e-3, 3.2, 4.7, 6.2] {
        let s = vase_built(width, VaseFault::None).unwrap_or_else(|e| panic!("{width}: {e}"));
        let want = 2700.0 / 7.0 * width;
        assert!(
            (vol(&s) - want).abs() < 1e-8 * want,
            "{width}: {} for {want}",
            vol(&s)
        );
        assert_eq!(turned(&s), 0, "{width}: {:?}", s.notes);
    }
}

/// #34147: the half vase read from a right file checks clean (Full), as the pin's check passes
/// it: scx's check leaves the spline face's meeting with a flat at the pole undecided.
#[test]
#[ignore = "PF6039 scx-check leaves the pole meeting undecided"]
fn a_half_vase_between_two_poles_checks_clean() {
    for width in [1.2, 4.7] {
        full_clean(&vase_built(width, VaseFault::None).unwrap());
    }
}

/// #34147: so do the files put right: the pin's tests ask it of each.
#[test]
#[ignore = "PF6039 scx-check leaves the pole meeting undecided"]
fn a_half_vase_between_two_poles_put_right_checks_clean() {
    for wall in VASE_WALLS {
        for width in [1.2, 3.0, 4.7] {
            for fault in [VaseFault::Loop, VaseFault::Sense, VaseFault::Loops] {
                full_clean(&vase_built_on(wall, width, fault).unwrap());
            }
        }
    }
}

/// The half vase `width` wide on `wall` with `fault` reads as `want` radians of it, with no
/// finding and, where `turns`, its curved face or its shell noted as turned over.
#[track_caller]
fn reads_as(wall: VaseWall, width: f64, fault: VaseFault, want: f64, turns: bool) -> Built {
    let case = format!("{wall:?} {width} {fault:?}");
    let s = vase_built_on(wall, width, fault).unwrap_or_else(|e| panic!("{case}: {e}"));
    let volume = wall.per_radian() * want;
    assert!(
        (vol(&s) - volume).abs() < 1e-8 * volume,
        "{case}: {} for {volume}",
        vol(&s)
    );
    assert!(s.findings.list.is_empty(), "{case}: {:?}", s.findings.list);
    assert_eq!(turned(&s) > 0, turns, "{case}: {:?}", s.notes);
    // the stretched net is no surface of revolution: it stays the file's net
    if matches!(wall, VaseWall::Oval | VaseWall::OvalBack) {
        let nets = s
            .body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Nurbs(_)));
        assert_eq!(
            nets.count(),
            1,
            "{case}: the wall is read as another surface"
        );
    }
    s
}

const VASE_WALLS: [VaseWall; 6] = [
    VaseWall::Turned,
    VaseWall::Net,
    VaseWall::NetBack,
    VaseWall::Oval,
    VaseWall::OvalBack,
    VaseWall::Ball,
];

/// #34147: the narrow half vase whose curved face has its loop, or its `same_sense`, written
/// the wrong way round is still the narrow half vase, its curved face turned over (the pin's
/// test asks a clean Full check too, which waits for row PF6039). On the turned spline, on the
/// same face as a rational net, on that net stretched, and on a ball.
#[test]
fn a_narrow_face_between_two_poles_written_the_wrong_way_round_is_still_turned_over() {
    for wall in VASE_WALLS {
        for width in [0.2, 1.2, 3.0] {
            // the bound: the flats show it, and that one face is all that is turned
            let s = reads_as(wall, width, VaseFault::Loop, width, true);
            assert_eq!((turned(&s), narrower(&s)), (1, None), "{:?}", s.notes);
            // `same_sense`: as good a file of the rest of the turn, inside out
            let s = reads_as(wall, width, VaseFault::Sense, width, true);
            assert_eq!((turned(&s), narrower(&s)), (1, Some(true)), "{:?}", s.notes);
        }
    }
}

/// Row PF6038: a wide half vase whose curved face alone has its loop the wrong way round is the
/// wide one: both flats, right themselves, have the solid on the wide side. The pin takes the
/// narrower lune, 2 pi less the width (`bug:wide-lune-with-a-reversed-bound-read-narrow`).
#[test]
fn a_wide_face_between_two_poles_with_its_loop_the_wrong_way_round_stays_wide() {
    for wall in VASE_WALLS {
        for width in [PI + 1e-3, 4.7, 6.2] {
            let s = reads_as(wall, width, VaseFault::Loop, width, true);
            assert_eq!((turned(&s), narrower(&s)), (1, None), "{:?}", s.notes);
        }
    }
}

/// Row PF6038: a right file reads as it is written on every wall, whatever its width.
#[test]
fn a_right_face_between_two_poles_keeps_its_width_on_every_wall() {
    for wall in VASE_WALLS {
        for width in [0.2, 1.2, 3.0, PI, 3.2, 4.7, 6.2] {
            let s = reads_as(wall, width, VaseFault::None, width, false);
            assert_eq!(narrower(&s), None, "{:?}", s.notes);
        }
    }
}

/// #34147: every loop written the wrong way round: the faces agree with each other, so the
/// file is the narrow half vase written inside out, and is read as it, turned over.
#[test]
fn flats_whose_own_loops_are_wrong_settle_no_face_between_two_poles() {
    for wall in VASE_WALLS {
        for width in [1.2, 3.0] {
            let s = reads_as(wall, width, VaseFault::Loops, width, true);
            assert_eq!(narrower(&s), Some(true), "{:?}", s.notes);
        }
    }
}

/// Row PF6038: a wide half vase whose curved face has its `same_sense` wrong, or with every loop
/// written the wrong way round, is face for face the narrow one, 2 pi less the width, with its
/// flats written inside out: one slip or the other, and nothing in the file tells which. The
/// narrower is taken, as the pin takes it with every loop wrong; with `same_sense` wrong the pin
/// gives a body that fails its own check.
#[test]
fn a_wide_half_vase_that_is_a_narrow_one_inside_out_is_read_narrow() {
    for wall in VASE_WALLS {
        for fault in [VaseFault::Sense, VaseFault::Loops] {
            // the curved face stays as written: the note says that it is one of two readings
            let s = reads_as(wall, 4.7, fault, TAU - 4.7, true);
            assert_eq!(narrower(&s), Some(false), "{:?}", s.notes);
        }
    }
}

/// A block 40 wide about the origin with [`vase_on`] as its void, the void's shell `reversed`
/// by its `ORIENTED_CLOSED_SHELL` or not, built; and its volume where the vase is `want` wide.
fn vase_void(
    wall: VaseWall,
    width: f64,
    fault: VaseFault,
    reversed: bool,
    want: f64,
) -> (Built, f64) {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [-20.0; 3], [20.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let inner = vase_on(&mut w, wall, width, fault);
    let inner = closed_shell(&mut w, &inner);
    let void = w.add(format!(
        "ORIENTED_CLOSED_SHELL('',*,#{inner},{})",
        b(!reversed)
    ));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = try_built(&w.file(&[solid]))
        .unwrap_or_else(|e| panic!("{wall:?} {width} {fault:?} {reversed}: {e}"));
    (s, 64_000.0 - wall.per_radian() * want)
}

/// Row PF6038: a half vase as a void of a block, its shell written facing out of the vase (and
/// so into the material, which its reversing `ORIENTED_CLOSED_SHELL` puts right) or, unreversed,
/// the wrong way for a void, is the block less the vase at any width. So it is with both flats'
/// bounds the wrong way round: they are wrong by themselves and say nothing of the curved face.
#[test]
fn a_half_vase_shaped_void_keeps_its_width_whatever_its_flats_bounds() {
    for wall in VASE_WALLS {
        for width in [1.2, 4.7] {
            for reversed in [true, false] {
                for fault in [VaseFault::None, VaseFault::Flat, VaseFault::Flats] {
                    let (s, want) = vase_void(wall, width, fault, reversed, width);
                    let case = format!("{wall:?} {width} {reversed} {fault:?}");
                    assert!(
                        (vol(&s) - want).abs() < 1e-8 * want,
                        "{case}: {} for {want}",
                        vol(&s)
                    );
                    assert_eq!(narrower(&s), None, "{case}: {:?}", s.notes);
                }
            }
        }
    }
}

/// Row PF6038: a void's flats show no side, so one whose curved face alone has its bound the
/// wrong way round, or whose every bound is, is taken as the narrower of the two it can be, and
/// noted so, whether that turns the face over or not.
#[test]
fn a_contradictory_half_vase_shaped_void_is_the_narrower_and_says_so() {
    for wall in VASE_WALLS {
        for (width, narrow, turns) in [(1.2, 1.2, true), (4.7, TAU - 4.7, false)] {
            for fault in [VaseFault::Loop, VaseFault::Loops] {
                let (s, want) = vase_void(wall, width, fault, true, narrow);
                let case = format!("{wall:?} {width} {fault:?}");
                assert!(
                    (vol(&s) - want).abs() < 1e-8 * want,
                    "{case}: {} for {want}",
                    vol(&s)
                );
                assert_eq!(narrower(&s), Some(turns), "{case}: {:?}", s.notes);
            }
        }
    }
}

/// Faces of [`vase_on`] as an open sheet, built: the curved face, the flat at angle 0 and, where
/// `both`, the other flat.
fn vase_sheet(wall: VaseWall, width: f64, fault: VaseFault, both: bool) -> Built {
    let mut w = W::default();
    let faces = vase_on(&mut w, wall, width, fault);
    let faces = &faces[..if both { 3 } else { 2 }];
    let open = w.add(format!("OPEN_SHELL('',({}))", list(faces)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    try_built(&w.file(&[model])).unwrap_or_else(|e| panic!("{wall:?} {width} {fault:?}: {e}"))
}

/// How wide the curved face of a [`vase_sheet`] on the ball reads: its area is `2 r^2` a radian,
/// and a flat is half a disk.
fn ball_sheet_width(s: &Built, flats: f64) -> f64 {
    (sheet_area(s) - flats * 50.0 * PI) / 200.0
}

/// Row PF6038: an open sheet of a ball's lune and the flats beside it, a flat's bound written the
/// wrong way round. That flat contradicts its own plane, so it alone is turned, and the lune
/// stays as wide as it is written. So too with both flats, which close the shell.
#[test]
fn a_flat_wrong_by_itself_turns_no_lune_of_a_sheet() {
    for width in [1.2, 4.7] {
        for (fault, both, turns) in [
            (VaseFault::None, false, 0),
            (VaseFault::Flat, false, 1),
            (VaseFault::Flat, true, 1),
            (VaseFault::Flats, true, 2),
        ] {
            let s = vase_sheet(VaseWall::Ball, width, fault, both);
            let got = ball_sheet_width(&s, if both { 2.0 } else { 1.0 });
            let case = format!("{width} {fault:?} {both}");
            assert!((got - width).abs() < 1e-7, "{case}: {got}");
            assert_eq!(turned(&s), turns, "{case}: {:?}", s.notes);
            assert_eq!(narrower(&s), None, "{case}: {:?}", s.notes);
        }
    }
}

/// Row PF6038: an open sheet whose lune alone has its bound the wrong way round: a right flat
/// contradicts it and shows no side, so the narrower is taken, and noted so even where that is
/// the face as written. With the other flat the `OPEN_SHELL` closes and is read as the solid it
/// bounds: there the flats show the side, and the bound is put right at either width.
#[test]
fn a_lune_of_a_sheet_against_a_right_flat_is_the_narrower_and_says_so() {
    for (width, want, turns) in [(1.2, 1.2, true), (4.7, TAU - 4.7, false)] {
        let s = vase_sheet(VaseWall::Ball, width, VaseFault::Loop, false);
        let got = ball_sheet_width(&s, 1.0);
        assert!((got - want).abs() < 1e-7, "{width}: {got}");
        assert_eq!(narrower(&s), Some(turns), "{width}: {:?}", s.notes);
        let s = vase_sheet(VaseWall::Ball, width, VaseFault::Loop, true);
        let got = ball_sheet_width(&s, 2.0);
        assert!((got - width).abs() < 1e-7, "{width} closed: {got}");
        assert_eq!((turned(&s), narrower(&s)), (1, None), "{:?}", s.notes);
    }
}

/// Row PF6038: a solid whose two flats alone are written the wrong way round by their bounds
/// keeps the width of its curved face.
#[test]
fn a_half_vase_whose_flats_are_both_wrong_by_their_bounds_keeps_its_width() {
    for wall in VASE_WALLS {
        for width in [1.2, 4.7] {
            let s = reads_as(wall, width, VaseFault::Flats, width, true);
            assert_eq!(narrower(&s), None, "{:?}", s.notes);
        }
    }
}

/// #34147: where the flats beside the curved face disagree (one has its own loop the wrong way
/// round), the narrow half vase still reads as its width.
#[test]
fn a_face_between_two_poles_whose_neighbours_disagree_is_read_the_nearest_way_round() {
    let s = vase_built(1.2, VaseFault::Flat).unwrap();
    let want = 2700.0 / 7.0 * 1.2;
    assert!((vol(&s) - want).abs() < 1e-5, "{} for {want}", vol(&s));
    // The wide one: the curved face's loop and the far flat both say 4.7 rad; only the near
    // flat's own loop is wrong. The pin settles nothing and reads the rest of the turn
    // (2700 / 7 (2 pi - 4.7)); scx reads the width the curved face's loop gives (docs/12
    // `contradictory-lune-read-the-near-way`).
    let s = vase_built(4.7, VaseFault::Flat).unwrap();
    let want = 2700.0 / 7.0 * 4.7;
    assert!((vol(&s) - want).abs() < 1e-5, "{} for {want}", vol(&s));
}

/// #34147: the cavity of a block, a half vase 1.2 or 4.7 rad wide, its shell written facing
/// either way: as wide as a cavity as it is as a body.
#[test]
fn a_cavity_between_two_poles_turned_past_half_a_turn_keeps_its_width() {
    for width in [1.2, 4.7] {
        for orientation in [true, false] {
            let mut w = W::default();
            let block = box_faces(
                &mut w,
                [-20.0; 3],
                [20.0; 3],
                BoxStyle::default(),
                &mut |_, _| Vec::new(),
            );
            let outer = closed_shell(&mut w, &block);
            let faces = vase(&mut w, width, VaseFault::None);
            let inner = closed_shell(&mut w, &faces);
            let void = w.add(format!(
                "ORIENTED_CLOSED_SHELL('',*,#{inner},{})",
                b(orientation)
            ));
            let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
            let s = try_built(&w.file(&[solid]))
                .unwrap_or_else(|e| panic!("{width} {orientation}: {e}"));
            let want = 64000.0 - 2700.0 / 7.0 * width;
            assert!(
                (vol(&s) - want).abs() < 1e-5,
                "{width} {orientation}: {} for {want}",
                vol(&s)
            );
        }
    }
}

/// #34147: a whole vase whose curved side is two faces, 4.7 rad and the rest of the turn, each
/// the other's neighbour on both its edges: the whole vase, nothing turned over.
#[test]
fn two_faces_between_the_same_poles_that_share_a_turn_keep_their_widths() {
    let mut w = W::default();
    let (low, high) = (w.vertex([0.0, 0.0, -10.0]), w.vertex([0.0, 0.0, 10.0]));
    let curves = [vase_profile(&mut w, 0.0), vase_profile(&mut w, 4.7)];
    let edges: Vec<u64> = curves
        .iter()
        .map(|c| w.add(format!("EDGE_CURVE('',#{low},#{high},#{c},.T.)")))
        .collect();
    let (o, d) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let about = w.add(format!("AXIS1_PLACEMENT('',#{o},#{d})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{},#{about})", curves[0]));
    let faces: Vec<u64> = [(edges[1], edges[0]), (edges[0], edges[1])]
        .iter()
        .map(|&(up, down)| {
            let uses = [w.oe(up, true), w.oe(down, false)];
            let bound = w.bound(&uses, true, true);
            w.face(&[bound], surface, true)
        })
        .collect();
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('vase',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap();
    let want = 2700.0 / 7.0 * TAU;
    assert!((vol(&s) - want).abs() < 1e-5, "{} for {want}", vol(&s));
    full_clean(&s);
    assert_eq!(turned(&s), 0, "{:?}", s.notes);
}

/// SolidCraft's reader options: units assumed, gaps closed, healing, a refused body as surfaces.
fn app_options() -> ReadOptions {
    ReadOptions::default()
        .assuming_units(scx_p21::units::Units::default())
        .closing_gaps()
        .healing()
        .keeping_refused_as_surfaces()
}

/// The file's one body, built as SolidCraft builds it ([`app_options`]).
fn app_built(ex: &Exchange) -> Result<Built, BuildError> {
    let opts = app_options();
    let r = read(ex, &opts).unwrap();
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_step::build_body(ex, &r.bodies[0], &opts, &mut cx)
}

/// What a read gave, for a failure's message: kind, faces, volume or area, notes.
fn told(r: &Result<Built, BuildError>) -> String {
    match r {
        Ok(s) if s.kind == SolidOrSheet::Solid => {
            format!("solid {:?} volume {} {:?}", counts(s), vol(s), s.notes)
        }
        Ok(s) => format!(
            "sheet {:?} {:?} {:?}",
            counts(s),
            s.surfaces
                .as_ref()
                .map(|a| (&a.refused, a.left_out.len(), a.retries)),
            s.notes
        ),
        Err(e) => format!("refused: {e} ({})", e.name()),
    }
}

/// Whether `r` is a solid of `faces` faces and of `volume` to `within` of itself.
fn solid_of(r: &Result<Built, BuildError>, faces: usize, volume: f64, within: f64) -> bool {
    r.as_ref().is_ok_and(|s| {
        s.kind == SolidOrSheet::Solid
            && s.body.faces().len() == faces
            && (vol(s) - volume).abs() <= within * volume
    })
}

/// The pin's `a_branched_slit_in_a_face_takes_nothing_from_it` (#37222): a face's inner bound
/// that walks lines branching from a point (a Y, a cross, a branch off a branch) out and back
/// encloses nothing, so the block is the plain 20 x 20 x 10 one.
#[test]
fn a_branched_slit_in_a_face_takes_nothing_from_it() {
    let at = [
        [5.0, 5.0, 10.0],
        [8.0, 5.0, 10.0],
        [10.0, 7.0, 10.0],
        [10.0, 3.0, 10.0],
        [8.0, 9.0, 10.0],
        [12.0, 9.0, 10.0],
    ];
    // Each branch by its two ends, then the walk: a branch by its place, out or back.
    type Slit<'a> = (&'a str, &'a [(usize, usize)], &'a [(usize, bool)]);
    let slits: [Slit<'_>; 3] = [
        (
            "Y",
            &[(0, 1), (1, 2), (1, 3)],
            &[
                (0, true),
                (1, true),
                (1, false),
                (2, true),
                (2, false),
                (0, false),
            ],
        ),
        (
            "cross",
            &[(0, 1), (1, 2), (1, 3), (1, 4)],
            &[
                (1, true),
                (1, false),
                (0, false),
                (0, true),
                (2, true),
                (2, false),
                (3, true),
                (3, false),
            ],
        ),
        (
            "branch off a branch",
            &[(0, 1), (1, 2), (1, 3), (2, 5)],
            &[
                (0, true),
                (2, true),
                (2, false),
                (1, true),
                (3, true),
                (3, false),
                (1, false),
                (0, false),
            ],
        ),
    ];
    let mut failed = Vec::new();
    for (label, branches, walk) in slits {
        let mut w = W::default();
        let faces = box_faces(
            &mut w,
            [0.0; 3],
            [20.0, 20.0, 10.0],
            BoxStyle::default(),
            &mut |w, side| {
                if side < 0.0 {
                    return Vec::new();
                }
                let vs: Vec<(u64, V)> = at.iter().map(|&p| (w.vertex(p), p)).collect();
                let edges: Vec<u64> = branches
                    .iter()
                    .map(|&(a, b)| w.line_edge(vs[a], vs[b], true))
                    .collect();
                let oes: Vec<u64> = walk.iter().map(|&(e, out)| w.oe(edges[e], out)).collect();
                vec![w.bound(&oes, false, true)]
            },
        );
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('Part',#{shell})"));
        let ex = w.file(&[solid]);
        for (how, r) in [("plain", try_built(&ex)), ("app", app_built(&ex))] {
            if !solid_of(&r, 6, 4000.0, 1e-9) {
                failed.push(format!("{label} {how}: {}", told(&r)));
                continue;
            }
            let s = r.as_ref().unwrap();
            full_clean(s);
            // The top, the last face written, and as many edges as the slit has branches.
            let dropped: Vec<(u64, usize)> = s
                .notes
                .iter()
                .filter_map(|n| match n {
                    Note::SlitDropped { face, edges } => Some((*face, *edges)),
                    _ => None,
                })
                .collect();
            let top = *faces.last().unwrap();
            assert_eq!(
                dropped,
                [(top, branches.len())],
                "{label} {how}: {:?}",
                s.notes
            );
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's `a_cavity_touching_a_face_along_a_line_in_pieces_keeps_the_face` (#37222): a cavity
/// of triangular section (4 wide, 6 deep, 10 long: 120 mm³) whose upper edge lies in the block's
/// top face, that line written as one, two or three pieces, each with an edge for either side of
/// the cavity: the top face's inner bound walks out on one side's edges and back on the other's.
/// 20 x 20 x 10 less 120, eleven faces.
#[test]
fn a_cavity_touching_a_face_along_a_line_in_pieces_keeps_the_face() {
    let mut failed = Vec::new();
    for cuts in [vec![], vec![9.0], vec![7.0, 12.0]] {
        let mut w = W::default();
        let line: Vec<(u64, V)> = [5.0]
            .iter()
            .chain(&cuts)
            .chain(&[15.0])
            .map(|&x| [x, 10.0, 10.0])
            .map(|p| (w.vertex(p), p))
            .collect();
        // The cavity's two sides' own edges on the line.
        let mut twins = [Vec::new(), Vec::new()];
        for side in &mut twins {
            for ends in line.windows(2) {
                side.push(w.line_edge(ends[0], ends[1], true));
            }
        }
        let [x, y] = twins;
        let mut faces = box_faces(
            &mut w,
            [0.0; 3],
            [20.0, 20.0, 10.0],
            BoxStyle::default(),
            &mut |w, side| {
                if side < 0.0 {
                    return Vec::new();
                }
                let mut walk: Vec<u64> = y.iter().map(|&e| w.oe(e, true)).collect();
                walk.extend(x.iter().rev().map(|&e| w.oe(e, false)));
                vec![w.bound(&walk, false, true)]
            },
        );
        let low = [
            [5.0, 8.0, 4.0],
            [15.0, 8.0, 4.0],
            [5.0, 12.0, 4.0],
            [15.0, 12.0, 4.0],
        ]
        .map(|p| (w.vertex(p), p));
        let (start, end) = (line[0], line[line.len() - 1]);
        let [a, b_, c, d] = [
            (low[0], low[1]),
            (low[2], low[3]),
            (low[0], low[2]),
            (low[1], low[3]),
        ]
        .map(|(p, q)| w.line_edge(p, q, true));
        let [a0, a1, b0, b1] = [
            (start, low[0]),
            (end, low[1]),
            (start, low[2]),
            (end, low[3]),
        ]
        .map(|(p, q)| w.line_edge(p, q, true));
        let along = |es: &[u64]| es.iter().map(|&e| (e, true)).collect::<Vec<_>>();
        let against = |es: &[u64]| es.iter().rev().map(|&e| (e, false)).collect::<Vec<_>>();
        let (ex, ey) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        // Each face's normal points out of the part, into the cavity.
        for (ring, origin, normal, x_axis) in [
            (
                [along(&x), vec![(a1, true), (a, false), (a0, false)]].concat(),
                low[0].1,
                [0.0, 6.0, -2.0],
                ex,
            ),
            (
                [against(&y), vec![(b0, true), (b_, true), (b1, false)]].concat(),
                low[2].1,
                [0.0, -6.0, -2.0],
                ex,
            ),
            (
                vec![(a, true), (d, true), (b_, false), (c, false)],
                low[0].1,
                [0.0, 0.0, 1.0],
                ex,
            ),
            (
                vec![(a0, true), (c, true), (b0, false)],
                low[0].1,
                [1.0, 0.0, 0.0],
                ey,
            ),
            (
                vec![(b1, true), (d, false), (a1, false)],
                low[1].1,
                [-1.0, 0.0, 0.0],
                ey,
            ),
        ] {
            let oes: Vec<u64> = ring.iter().map(|&(e, forward)| w.oe(e, forward)).collect();
            let bound = w.bound(&oes, true, true);
            let plane = w.plane(origin, normal, x_axis);
            faces.push(w.face(&[bound], plane, true));
        }
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('Part',#{shell})"));
        let ex = w.file(&[solid]);
        for (how, r) in [("plain", try_built(&ex)), ("app", app_built(&ex))] {
            if !solid_of(&r, 11, 3880.0, 1e-9) {
                failed.push(format!("cuts {cuts:?} {how}: {}", told(&r)));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Two blocks, 12 x 12 x 5 below z = 0 and 8 x 8 x 5 above it, joined through a round hole of
/// radius `r` in the faces where they meet, whose rim is loose: it keeps two opposite quarter
/// arcs of its four, and each of their two vertices stands midway between the arc ends it
/// joins, `(r, 0)` and `(0, -r)` at `(r/2, -r/2)`, so `r / sqrt(2)` mm off both.
fn blocks_joined_by_a_loose_rim(r: f64) -> Exchange {
    let mut w = W::default();
    let (a, z) = (
        w.vertex([0.5 * r, -0.5 * r, 0.0]),
        w.vertex([-0.5 * r, 0.5 * r, 0.0]),
    );
    let arc = |w: &mut W, from: u64, to: u64, side: f64| {
        // A quarter circle as one cubic: only its ends matter here.
        let k = 4.0 / 3.0 * (2f64.sqrt() - 1.0) * r;
        let poles: Vec<u64> = [[r, 0.0], [r, k], [k, r], [0.0, r]]
            .iter()
            .map(|p| w.pt([side * p[0], side * p[1], 0.0]))
            .collect();
        let c = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)",
            list(&poles)
        ));
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{c},.T.)"))
    };
    let arcs = [arc(&mut w, a, z, 1.0), arc(&mut w, z, a, -1.0)];
    // The arcs run anticlockwise about +z: a hole's bound runs clockwise about its normal.
    let rim = |w: &mut W, up: bool| {
        let uses = if up {
            [w.oe(arcs[1], false), w.oe(arcs[0], false)]
        } else {
            [w.oe(arcs[0], true), w.oe(arcs[1], true)]
        };
        vec![w.bound(&uses, false, true)]
    };
    let style = BoxStyle::default();
    let mut faces = box_faces(
        &mut w,
        [-6.0, -6.0, -5.0],
        [6.0, 6.0, 0.0],
        style,
        &mut |w, n| if n > 0.0 { rim(w, true) } else { Vec::new() },
    );
    faces.extend(box_faces(
        &mut w,
        [-4.0, -4.0, 0.0],
        [4.0, 4.0, 5.0],
        style,
        &mut |w, n| if n < 0.0 { rim(w, false) } else { Vec::new() },
    ));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('necked',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// The pin's `a_vertex_off_its_curve_by_less_than_the_largest_tolerance_keeps_its_faces`
/// (#36732): a loose rim on two joined blocks, 0.64 and 0.919 mm off its curves, is one closed
/// solid of the two blocks' volume, `12 * 12 * 5 + 8 * 8 * 5` = 1040 mm³ whatever the rim,
/// since the two faces it lies on are at z = 0.
#[test]
fn a_vertex_off_its_curve_by_less_than_a_millimetre_keeps_its_faces() {
    let mut failed = Vec::new();
    for r in [0.9, 1.3] {
        let ex = blocks_joined_by_a_loose_rim(r);
        for (how, got) in [("plain", try_built(&ex)), ("app", app_built(&ex))] {
            if !solid_of(&got, 12, 1040.0, 1e-6) {
                failed.push(format!("{r} {how}: {}", told(&got)));
            }
        }
    }
    let far = blocks_joined_by_a_loose_rim(1.5);
    println!("1.06 mm off: {}", told(&try_built(&far)));
    println!("1.06 mm off, app: {}", told(&app_built(&far)));
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's `a_seam_through_a_rim_vertex_0_9_mm_off_keeps_its_tolerance_within_the_limit`
/// (#36732): a cylinder of radius 50 and height 70 written with no seam, its top rim's vertex
/// 0.9 mm above the rim and a hair (1e-7 rad) round from the bottom's: closed, within
/// `pi * 50^2 * 1` of the cylinder's volume.
#[test]
fn a_seam_through_a_rim_vertex_0_9_mm_off_closes_the_cylinder() {
    let (r, h, off, turn) = (50.0, 70.0, 0.9, 1e-7);
    let mut w = W::default();
    let v_low = w.vertex([r, 0.0, 0.0]);
    let v_high = w.vertex([r * fmath::cos(turn), r * fmath::sin(turn), h + off]);
    let rim = |w: &mut W, v: u64, z: f64| {
        let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let (low, high) = (rim(&mut w, v_low, 0.0), rim(&mut w, v_high, h));
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let (x, y) = (w.oe(low, true), w.oe(high, false));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let side = w.face(&[bx, by], cylinder, true);
    let cap = |w: &mut W, edge: u64, z: f64, top: bool| {
        let use_ = w.oe(edge, top);
        let bound = w.bound(&[use_], true, true);
        let plane = w.plane([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        w.face(&[bound], plane, top)
    };
    let (bottom, top) = (cap(&mut w, low, 0.0, false), cap(&mut w, high, h, true));
    let shell = closed_shell(&mut w, &[bottom, side, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let ex = w.file_in(&[solid], 1e-5, false);
    let exact = PI * r * r * h;
    let mut failed = Vec::new();
    for (how, got) in [("plain", try_built(&ex)), ("app", app_built(&ex))] {
        println!("{how}: {}", told(&got));
        if !solid_of(&got, 3, exact, 1.0 / h) {
            failed.push(format!("{how}: {}", told(&got)));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// SolidCraft's `a_rounded_cylinder_with_a_rim_vertex_0_9_mm_off_is_never_refused` and
/// `a_rounded_cylinder_with_a_rim_vertex_moved_0_824_mm_off_its_rim_comes_in_closed` (#36732): a
/// cylinder of radius 50 and height 70, its top rim rounded 10, with one rim vertex moved 0.9 mm.
/// SolidCraft asks that it is never refused, as a solid within 1 mm or as surfaces. The surfaces
/// are the part's own wherever the vertex is, so here each comes in closed with its volume.
#[test]
fn a_rounded_cylinder_with_a_rim_vertex_0_9_mm_off_is_never_refused() {
    let exact =
        PI * (2500.0 * 60.0 + 1600.0 * 10.0 + 80.0 * 25.0 * PI + 100.0 * 10.0 - 1000.0 / 3.0);
    let text = include_str!("data/rounded-cylinder-0.69.0.step");
    // The round's section as the exporter's spline, and as the circle it is, which runs on past
    // the rim to a vertex off its end.
    let spline = text.lines().find(|l| l.starts_with("#75=")).unwrap();
    let circle = "#75=CIRCLE('',#901,10.0);\n\
         #901=AXIS2_PLACEMENT_3D('',#902,#903,#20);\n\
         #902=CARTESIAN_POINT('',(32.714727726319104,23.01622449040696,60.0));\n\
         #903=DIRECTION('',(0.5754056122601738,-0.8178681931579773,0.0));";
    let round_circle = text.replace(spline, circle);
    let (c, s) = (0.817_868_193_157_977_3, 0.575_405_612_260_173_8);
    let (along, round) = (0.824, (0.81_f64 - 0.824 * 0.824).sqrt());
    let mut failed = Vec::new();
    for (vertex, point, r, z) in [
        (25, 24, 50.0, 60.0),
        (73, 72, 40.0, 70.0),
        (32, 31, 50.0, 0.0),
    ] {
        let line = format!("#{vertex}=VERTEX_POINT('',#{point});");
        assert!(text.contains(&line), "{line}");
        let moves = [(along, 0.0), (-along, 0.0), (0.0, along), (0.0, -along)]
            .map(|(out, up)| [out * c - round * s, out * s + round * c, up])
            .into_iter()
            .chain([[0.546_912, -0.059_196, 0.712_308]]);
        for by in moves {
            let p = [r * c + by[0], r * s + by[1], z + by[2]];
            let moved = format!(
                "#{vertex}=VERTEX_POINT('',#900);\n#900=CARTESIAN_POINT('',({:?},{:?},{:?}));",
                p[0], p[1], p[2]
            );
            for (section, text) in [("spline", text), ("circle", &round_circle)] {
                let ex = parse(&text.replace(&line, &moved)).unwrap().exchange;
                let got = app_built(&ex);
                let fine = solid_of(&got, 4, exact, 1e-9);
                if !fine {
                    failed.push(format!("#{vertex} {section} {by:?}: {}", told(&got)));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's `a_round_with_no_area_at_the_stated_tolerance_is_read_finer` (#37130's sibling,
/// #37292): a stepped bar 1 mm deep with two of its edges rounded 0.008 mm through 45 degrees, in
/// a file stating 0.01 mm: one closed solid of all 11 faces and the profile's area times the
/// depth: `8 + 3.5 u - u^2` with sharp corners, where `u = r (sqrt 2 - 1)`, less
/// `r^2 (tan(pi / 8) - pi / 8)` for each round.
#[test]
fn a_round_smaller_than_the_stated_tolerance_keeps_the_bar_closed() {
    let ex = parse(include_str!("data/tiny_rounds_stepped_bar.step"))
        .unwrap()
        .exchange;
    let r = 0.008;
    let t = 2f64.sqrt() - 1.0;
    let u = r * t;
    let volume = 8.0 + 3.5 * u - u * u - 2.0 * r * r * (t - PI / 8.0);
    let mut failed = Vec::new();
    for (how, got) in [("plain", try_built(&ex)), ("app", app_built(&ex))] {
        println!("{how}: {}", told(&got));
        if solid_of(&got, 11, volume, 1e-9) {
            full_clean(got.as_ref().unwrap());
        } else {
            failed.push(format!("{how}: {}", told(&got)));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's `many_faces_with_one_bound_on_a_cylinder_are_left_out_together` (#37753), through a
/// file: a cube with ten more faces in its shell, each on a cylinder with one circle for its only
/// bound. A cylinder has no pole for such a face to end at, so none can be read: they are left out
/// and the cube's six faces come in, 6 x 10² of area.
#[test]
fn many_faces_with_one_bound_on_a_cylinder_leave_the_cube() {
    let mut w = W::default();
    let mut faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0; 3],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    for k in 1..=10 {
        let c = cylinder(&mut w, [30.0 * f64::from(k), 0.0], 2.0, [0.0, 5.0]);
        let oe = w.oe(c.circles[0], true);
        let bound = w.bound(&[oe], true, true);
        faces.push(w.face(&[bound], c.surface, true));
    }
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let got = app_built(&w.file(&[solid]));
    println!("{}", told(&got));
    let s = got.unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.body.faces().len(), 6);
    near(sheet_area(&s), 600.0);
}

/// The pin's `the_note_on_edges_off_their_faces_gives_the_gap_and_says_what_to_change` (#19756):
/// a 10 mm cube whose wall's plane stands `off` past the wall's four edges: the gap itself is
/// told, for every edge, not a tolerance that covers it.
#[test]
fn edges_off_their_face_are_told_with_their_gap() {
    for off in [7.5e-5, 0.0033, 0.00337, 0.02, 0.34, 0.35] {
        let mut w = W::default();
        let faces = box_faces(
            &mut w,
            [0.0; 3],
            [10.0; 3],
            BoxStyle::default(),
            &mut |_, _| Vec::new(),
        );
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        // Every plane's origin with x = 10 whose axis is x moves out.
        let text = w.s.clone();
        let wall = text
            .lines()
            .filter(|l| l.contains("=PLANE("))
            .find_map(|l| {
                let axis = l.split("'',#").nth(1)?.trim_end_matches(");");
                let id: u64 = axis.parse().ok()?;
                let place = w.text(id);
                let mut refs = place
                    .split('#')
                    .skip(1)
                    .map(|r| r.trim_end_matches([',', ')']).parse::<u64>().unwrap_or(0));
                let (o, z) = (refs.next()?, refs.next()?);
                (w.text(z).contains("(1") || w.text(z).contains("(-1"))
                    .then_some(o)
                    .filter(|&o| w.text(o).contains(&format!("({},", real(10.0))))
            })
            .expect("the wall at x = 10");
        let old = w.text(wall);
        let coords = old.split(',').skip(1).collect::<Vec<_>>();
        let new = format!(
            "CARTESIAN_POINT('',({},{},{}",
            real(10.0 + off),
            coords[1],
            coords[2]
        );
        w.s =
            w.s.replace(&format!("#{wall}={old};"), &format!("#{wall}={new};"));
        let got = try_built(&w.file_in(&[solid], 1e-5, false));
        // Past a fiftieth of the body's size, 10 sqrt(3) / 50 = 0.346 mm, no accuracy covers the gap
        // (PF1659, #3236): refused, the gap named. The pin reads the body and notes the gap.
        if off > 0.346 {
            assert!(
                matches!(got, Err(BuildError::GapPastBody { gap, .. })
                    if (off - 1e-12..off + 1e-5).contains(&gap)),
                "{off}: {}",
                told(&got)
            );
            continue;
        }
        let s = got.unwrap_or_else(|e| panic!("{off}: {e} ({})", e.name()));
        // The wall's plane and its edges are `off` apart, so its 100 mm² leave that much open.
        assert!((vol(&s) - 1000.0).abs() < 101.0 * off, "{}", vol(&s));
        // Past a thousandth of the size each of the four edges has its warning too.
        let wide = s.notes.iter().filter(|n| matches!(n, Note::WideGap { .. }));
        assert_eq!(wide.count(), if off > 0.0174 { 4 } else { 0 }, "{off}");
        let mut gaps: Vec<f64> = s
            .raised
            .iter()
            .filter(|r| r.gap == GapKind::EdgeToFace)
            .map(|r| r.after)
            .collect();
        gaps.sort_by(f64::total_cmp);
        assert_eq!(gaps.len(), 4, "{off}: {:?}", s.raised);
        // The gap (the plane's place rounds), enclosed to half the document's zone.
        assert!(
            gaps.iter().all(|g| (off - 1e-12..off + 1e-5).contains(g)),
            "{off}: {gaps:?}"
        );
    }
}

/// A tube bent through the angles `bends` in turn (#34575): its centre line is the circle of
/// radius 30 about the z axis through (0, -30, 0), from (0, 0, 0) on it clockwise about +z. Its
/// walls have the radii `walls`, the outer one first; with one, it is a solid rod. Its ends are
/// flat, across the tube. Each wall of each bend is one face on its own torus, bounded by the
/// two circles at its ends and one seam edge round the axis, at tube angle `seam` (0 on the
/// outer equator, rising towards +z). The inner walls face into the tube (`same_sense` false).
/// The innermost wall of bend `j`, where `against[j]`, has its loop listed the way round that
/// disagrees with its `same_sense`.
fn bent_tube(walls: &[f64], bends: &[f64], against: &[bool], seam: f64) -> Exchange {
    let (bend, centre) = (30.0, [0.0, -30.0, 0.0]);
    let mut longitudes = vec![PI / 2.0];
    for b in bends {
        longitudes.push(longitudes[longitudes.len() - 1] - b);
    }
    let at = |p: V, d: V, s: f64| [p[0] + d[0] * s, p[1] + d[1] * s, p[2] + d[2] * s];
    let z = [0.0, 0.0, 1.0];
    let radial = |u: f64| [fmath::cos(u), fmath::sin(u), 0.0];
    let along = |u: f64| [-fmath::sin(u), fmath::cos(u), 0.0];
    let mut w = W::default();
    let (mut circles, mut seams) = (Vec::new(), Vec::new());
    for &radius in walls {
        let (mut vertices, mut rings) = (Vec::new(), Vec::new());
        for &u in &longitudes {
            let middle = at(centre, radial(u), bend);
            let out = at(
                at([0.0; 3], radial(u), fmath::cos(seam)),
                z,
                fmath::sin(seam),
            );
            let v = w.vertex(at(middle, out, radius));
            let k = w.circle(middle, neg(along(u)), out, radius);
            rings.push(w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)")));
            vertices.push(v);
        }
        let mut own = Vec::new();
        for ends in vertices.windows(2) {
            let k = w.circle(
                at(centre, z, radius * fmath::sin(seam)),
                z,
                [1.0, 0.0, 0.0],
                bend + radius * fmath::cos(seam),
            );
            own.push(w.add(format!("EDGE_CURVE('',#{},#{},#{k},.T.)", ends[1], ends[0])));
        }
        circles.push(rings);
        seams.push(own);
    }
    let mut faces = Vec::new();
    for (i, &radius) in walls.iter().enumerate() {
        let outer = i == 0;
        for j in 0..bends.len() {
            let a = w.axis(centre, z, [1.0, 0.0, 0.0]);
            let torus = w.add(format!(
                "TOROIDAL_SURFACE('',#{a},{},{})",
                real(bend),
                real(radius)
            ));
            // Counter-clockwise about the torus's normal: along the seam, up the near circle,
            // back along the seam, down the far circle.
            let (s, near, far) = (seams[i][j], circles[i][j], circles[i][j + 1]);
            let mut uses = vec![(s, true), (near, true), (s, false), (far, false)];
            if outer == (i + 1 == walls.len() && against[j]) {
                uses.reverse();
                for u in &mut uses {
                    u.1 = !u.1;
                }
            }
            let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
            let bound = w.bound(&oes, false, true);
            faces.push(w.face(&[bound], torus, outer));
        }
    }
    let last = longitudes.len() - 1;
    for (k, first) in [(0, true), (last, false)] {
        let u = longitudes[k];
        let normal = if first { along(u) } else { neg(along(u)) };
        let plane = w.plane(at(centre, radial(u), bend), normal, z);
        let bounds: Vec<u64> = circles
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let o = w.oe(c[k], (i == 0) != first);
                w.bound(&[o], i == 0, true)
            })
            .collect();
        faces.push(w.face(&bounds, plane, true));
    }
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
    w.file(&[solid])
}

/// SolidCraft's `a_tube_bent_through_two_torus_faces_imports_whole_whichever_loop_disagrees`
/// (#34575): by Pappus the ring's area `pi (8² - 5²)` times the centre line's length `30 pi`.
#[test]
fn a_tube_bent_through_two_torus_faces_reads_whole_whichever_loop_disagrees() {
    let volume = PI * (64.0 - 25.0) * 30.0 * PI;
    let mut failed = Vec::new();
    for against in [[false, false], [true, false], [false, true], [true, true]] {
        for seam in [0.0, PI / 2.0, PI] {
            let ex = bent_tube(&[8.0, 5.0], &[PI / 2.0, PI / 2.0], &against, seam);
            for (how, got) in [("plain", try_built(&ex)), ("app", app_built(&ex))] {
                if !solid_of(&got, 6, volume, 1e-6) {
                    failed.push(format!("{against:?} {seam:.3} {how}: {}", told(&got)));
                }
            }
        }
    }
    assert!(
        failed.is_empty(),
        "{} of 24, want {volume}: {:#?}",
        failed.len(),
        &failed[..failed.len().min(8)]
    );
}

/// SolidCraft's `a_rod_bent_through_three_to_five_torus_faces_imports_whole_whichever_loops_disagree`
/// (#34575): whichever bends have their loops the wrong way round, the section `pi 8²` times the
/// centre line's length.
#[test]
fn a_rod_bent_through_three_to_five_torus_faces_reads_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    for degrees in [
        &[30.0, 90.0, 30.0][..],
        &[30.0, 40.0, 50.0, 30.0],
        &[30.0; 5],
    ] {
        let bends: Vec<f64> = degrees.iter().map(|d| d * PI / 180.0).collect();
        let volume = PI * 64.0 * 30.0 * bends.iter().sum::<f64>();
        for wrong in 0..1_u32 << bends.len() {
            let against: Vec<bool> = (0..bends.len()).map(|j| wrong >> j & 1 == 1).collect();
            for seam in [0.0, PI / 2.0] {
                let ex = bent_tube(&[8.0], &bends, &against, seam);
                let got = app_built(&ex);
                if !solid_of(&got, bends.len() + 2, volume, 1e-6) {
                    failed.push(format!(
                        "{degrees:?} {against:?} {seam:.3}, want {volume}: {}",
                        told(&got)
                    ));
                }
            }
        }
    }
    assert!(
        failed.is_empty(),
        "{} of 112: {:#?}",
        failed.len(),
        &failed[..failed.len().min(8)]
    );
}

/// A ball of radius `r` cut flat at `x = cut`, what lies below the cut, its sphere in `n` patches
/// between great circles through the far point, on a sphere whose axis is `z`, its frame turned
/// about it by `spin`.
fn ball_cut_flat_in_patches(r: f64, cut: f64, n: usize, z: V, spin: f64) -> Exchange {
    let mut w = W::default();
    let x = [1.0, 0.0, 0.0];
    let rho = (r * r - cut * cut).sqrt();
    let way = |k: usize| {
        let a = TAU * k as f64 / n as f64;
        [0.0, fmath::cos(a), fmath::sin(a)]
    };
    let ends: Vec<u64> = (0..n)
        .map(|k| {
            let d = way(k);
            w.vertex([cut, rho * d[1], rho * d[2]])
        })
        .collect();
    let far = w.vertex([-r, 0.0, 0.0]);
    let ring = w.circle([cut, 0.0, 0.0], x, [0.0, 1.0, 0.0], rho);
    let rim: Vec<u64> = (0..n)
        .map(|k| {
            w.add(format!(
                "EDGE_CURVE('',#{},#{},#{ring},.T.)",
                ends[k],
                ends[(k + 1) % n]
            ))
        })
        .collect();
    // From the rim through `way(k)` to the far point: about `way(k) x -x`.
    let down: Vec<u64> = (0..n)
        .map(|k| {
            let d = way(k);
            let c = w.circle([0.0; 3], cross3(d, neg(x)), d, r);
            w.add(format!("EDGE_CURVE('',#{},#{far},#{c},.T.)", ends[k]))
        })
        .collect();
    let side = cross3(z, x);
    let up = cross3(side, z);
    let (c, s) = (fmath::cos(spin), fmath::sin(spin));
    let f = w.axis([0.0; 3], z, [0, 1, 2].map(|i| c * up[i] + s * side[i]));
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{f},{})", real(r)));
    let mut faces: Vec<u64> = (0..n)
        .map(|k| {
            let uses = [(rim[k], false), (down[k], true), (down[(k + 1) % n], false)]
                .map(|(e, way)| w.oe(e, way));
            let bound = w.bound(&uses, true, true);
            w.face(&[bound], sphere, true)
        })
        .collect();
    let uses: Vec<u64> = rim.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([cut, 0.0, 0.0], x, [0.0, 1.0, 0.0]);
    faces.push(w.face(&[bound], plane, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

/// A ball cut flat in four patches, one of its edges passing its sphere's pole at `off` radians,
/// measures as asked and is off by no more than it states (row PF8596). The trim turns half a
/// round about the pole within about `off` of it, and the quadrature's nodes all missed the turn:
/// r 5 at 1e-5 came out 4.8e-4 low of 410.5 with 1.2e-6 stated, r 80 at 1e-6 a sixth of its
/// volume off. The body was right.
///
/// Near the middle of the great circle `G` all but vanished at every node of the piece that missed
/// the turn: weighed by what was read, 1.2e-6 of r 80's volume was lost at 1e-6 off with a quarter
/// of that stated.
///
/// The edge is a great circle between two patches, or the cut's rim, with either pole of the sphere
/// on either side of it. Beside the rim `u` goes out about the pole at once and comes back along
/// the rest of the arc, so a piece's run may be near none: the nodes read the way back and miss
/// the way out, and the two do not cancel.
///
/// Volume `pi (r + h)^2 (2 r - h) / 3`; area `2 pi r (r + h) + pi (r^2 - h^2)`; first moment
/// `-pi (r^2 - h^2)^2 / 4` along the cut's normal, that of the cap cut off with its sign changed.
#[test]
fn a_ball_cut_flat_with_a_trim_beside_its_pole_measures_as_asked() {
    let origin = scx_num::vector3d::Point3::new(0.0, 0.0, 0.0);
    let mut failed = Vec::new();
    for (r, cut) in [(0.5_f64, 0.4_f64), (5.0, 0.4), (80.0, 0.4), (5.0, -0.98)] {
        let h = cut * r;
        let want_v = PI * (r + h) * (r + h) * (2.0 * r - h) / 3.0;
        let want_a = 2.0 * PI * r * (r + h) + PI * (r * r - h * h);
        let want_x = -PI * fmath::powi(r * r - h * h, 2) / 4.0;
        let rim = fmath::acos(cut);
        // Nearer than this the reader itself takes the trim through the pole, or can't tell.
        let clear = |off: &f64| off.abs() * r > 4e-5;
        for off in [1e-4_f64, 1e-5, 1e-6, -1e-5].into_iter().filter(clear) {
            // How far along the great circle from the rim to the far point the pole stands, or,
            // none, beside the rim.
            for along in [Some(0.3), Some(0.4718), None] {
                let z = if let Some(along) = along {
                    let a: f64 = rim + along * (PI - rim);
                    [
                        fmath::cos(a) * fmath::cos(off),
                        fmath::sin(a) * fmath::cos(off),
                        fmath::sin(off),
                    ]
                } else {
                    let (a, b) = (rim + off, 0.7_f64);
                    [
                        fmath::cos(a),
                        fmath::sin(a) * fmath::cos(b),
                        fmath::sin(a) * fmath::sin(b),
                    ]
                };
                for (spin, z) in [(0.0, z), (0.6, z), (0.0, neg(z)), (2.0, neg(z))] {
                    let s = built(&ball_cut_flat_in_patches(r, h, 4, z, spin));
                    let case = format!(
                        "r {r}, cut {cut}, {off:e} off the pole, {along:?}, axis {z:?}, turned {spin}"
                    );
                    assert!(s.findings.list.is_empty(), "{case}: {:?}", s.findings.list);
                    for asked in [1e-6, 1e-8] {
                        let v = volume(
                            &s.body,
                            RelAccuracy::new(asked).unwrap(),
                            &mut Scratch::default(),
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap();
                        let gap = (v.value - want_v).abs();
                        if gap > asked * want_v || gap > v.error {
                            failed.push(format!(
                                "{case}, asked {asked:e}: volume off {gap:e}, stated {:e}",
                                v.error
                            ));
                        }
                    }
                    // The moments go the same way: one frame is enough.
                    if spin != 2.0 {
                        continue;
                    }
                    let mut spec = scx_mass::MassSpec::new(RelAccuracy::new(1e-8).unwrap());
                    spec.about = Some(origin);
                    let m = scx_mass::mass(
                        &s.body,
                        &spec,
                        &mut Scratch::default(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    let gaps = [
                        (m.volume - want_v).abs() / want_v,
                        (m.area - want_a).abs() / want_a,
                        (m.first.x - want_x).abs() / (r * want_v),
                        m.first.y.abs() / (r * want_v),
                        m.first.z.abs() / (r * want_v),
                    ];
                    if gaps.iter().any(|&g| g > 1e-8) {
                        failed.push(format!("{case}: volume, area, moments off {gaps:?}"));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// What the ball of [`ball_between_flats`] is written on.
#[derive(Clone, Copy, Debug, PartialEq)]
enum BallOn {
    Sphere,
    /// Its half circle turned about its axis.
    Turned,
    /// A rational spline closed round the axis, its two ends the poles.
    Spline,
}

/// The surface of the ball of radius `r` round `mid`, its axis along x and its seam at y > 0.
fn ball_surface(w: &mut W, on: BallOn, [x, y, z]: V, r: f64) -> u64 {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let profile = [(-1.0, 0.0), (-1.0, 1.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)];
    let heavy = |k: usize| if k.is_multiple_of(2) { 1.0 } else { half };
    match on {
        BallOn::Sphere => {
            let frame = w.axis([x, y, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            w.add(format!("SPHERICAL_SURFACE('',#{frame},{})", real(r)))
        }
        BallOn::Turned => {
            let pts = profile.map(|(h, o)| w.pt([x + r * h, y + r * o, z]));
            let half = real(half);
            let arc = w.add(format!(
                "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.)\
                 B_SPLINE_CURVE_WITH_KNOTS((3,2,3),(0.,1.,2.),.UNSPECIFIED.)\
                 CURVE()GEOMETRIC_REPRESENTATION_ITEM()\
                 RATIONAL_B_SPLINE_CURVE((1.,{half},1.,{half},1.))REPRESENTATION_ITEM(''))",
                list(&pts)
            ));
            let (at, up) = (w.pt([x, y, z]), w.dir([1.0, 0.0, 0.0]));
            let axis = w.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
            w.add(format!("SURFACE_OF_REVOLUTION('',#{arc},#{axis})"))
        }
        BallOn::Spline => {
            let round = [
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
            let mut rows = Vec::new();
            let mut heavies = Vec::new();
            for (i, (c, s)) in round.into_iter().enumerate() {
                let row = profile.map(|(h, o)| w.pt([x + r * h, y + r * o * c, z + r * o * s]));
                rows.push(format!("({})", list(&row)));
                let row: Vec<String> = (0..5).map(|k| real(heavy(i) * heavy(k))).collect();
                heavies.push(format!("({})", row.join(",")));
            }
            w.add(format!(
                "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.T.,.F.,.F.)\
                 B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(3,2,3),(0.,1.,2.,3.,4.),(0.,1.,2.),\
                 .UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()\
                 RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
                rows.join(","),
                heavies.join(",")
            ))
        }
    }
}

/// A ball of radius 5 on `on`, its seam in the plane z = 0 written as two edges on one [`rim`], and
/// a flat on each of the two: a half disc inside on the first, half a ring out to 7 on the second.
/// The second edge is written against the first where `turned`; the faces are listed in `order`
/// (0 the ball, 1 the half disc, 2 the half ring).
fn ball_between_flats(on: BallOn, joint: Option<usize>, turned: bool, order: &[usize]) -> Exchange {
    ball_between_flats_with_holes(on, joint, turned, order, 0)
}

/// [`ball_between_flats`] with `holes` round holes in the half disc.
fn ball_between_flats_with_holes(
    on: BallOn,
    joint: Option<usize>,
    turned: bool,
    order: &[usize],
    holes: usize,
) -> Exchange {
    let mut w = W::default();
    let (r, out) = (5.0, 7.0);
    let ends = [r, -r].map(|x| [x, 0.0, 0.0]);
    let [a, b] = ends.map(|p| w.vertex(p));
    let seam = rim(&mut w, r, 0.0, joint);
    let up = w.add(format!("EDGE_CURVE('',#{a},#{b},#{seam},.T.)"));
    let back = if turned {
        w.add(format!("EDGE_CURVE('',#{b},#{a},#{seam},.F.)"))
    } else {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{seam},.T.)"))
    };
    let ball = ball_surface(&mut w, on, [0.0; 3], r);
    let line = w.line_edge((a, ends[0]), (b, ends[1]), true);
    let far = [out, -out].map(|x| [x, 0.0, 0.0]);
    let [c, d] = far.map(|p| w.vertex(p));
    let wide = rim(&mut w, out, 0.0, None);
    let wide = w.add(format!("EDGE_CURVE('',#{c},#{d},#{wide},.T.)"));
    let [near, off] = [
        w.line_edge((b, ends[1]), (d, far[1]), true),
        w.line_edge((c, far[0]), (a, ends[0]), true),
    ];
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let faces: Vec<u64> = order
        .iter()
        .map(|&k| {
            let (surface, uses, sense) = match k {
                0 => (ball, vec![(up, true), (back, turned)], true),
                1 => (plane, vec![(up, false), (line, true)], false),
                _ => (
                    plane,
                    vec![(back, !turned), (near, true), (wide, false), (off, true)],
                    false,
                ),
            };
            let uses: Vec<u64> = uses.into_iter().map(|(e, s)| w.oe(e, s)).collect();
            let mut bounds = vec![w.bound(&uses, true, true)];
            for h in 0..if k == 1 { holes } else { 0 } {
                let (n, h) = (holes as f64, h as f64);
                let (x, r) = (-2.0 + 4.0 * h / n, 1.0 / n);
                let v = w.vertex([x + r, 2.0, 0.0]);
                let ring = w.circle([x, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
                let ring = w.add(format!("EDGE_CURVE('',#{v},#{v},#{ring},.T.)"));
                let ring = [w.oe(ring, true)];
                bounds.push(w.bound(&ring, false, true));
            }
            w.face(&bounds, surface, sense)
        })
        .collect();
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('ball',(#{shell}))"));
    w.file_in(&[sheet], 0.01, false)
}

/// A rod of radius 3 from z = 0 to 4, its side in two halves, and between its top and the half of
/// its side at y > 0 a face of no width: the half circle there as two edges, on `wall`. A sheet
/// where `open`, and with no bottom where `floorless`.
fn rod_with_a_wall_on_its_rim(
    joint: Option<usize>,
    turned: bool,
    [open, floorless]: [bool; 2],
    wall_first: bool,
    wall: impl Fn(&mut W) -> (u64, bool),
) -> Exchange {
    let mut w = W::default();
    let (r, h) = (3.0, 4.0);
    let at = |x: f64, z: f64| [x, 0.0, z];
    let low = [at(r, 0.0), at(-r, 0.0)].map(|p| (w.vertex(p), p));
    let high = [at(r, h), at(-r, h)].map(|p| (w.vertex(p), p));
    let [bottom, top] = [0.0, h].map(|z| rim(&mut w, r, z, joint));
    let mut arc = |from: u64, to: u64, on: u64, against: bool| {
        if against {
            w.add(format!("EDGE_CURVE('',#{to},#{from},#{on},.F.)"))
        } else {
            w.add(format!("EDGE_CURVE('',#{from},#{to},#{on},.T.)"))
        }
    };
    let b1 = arc(low[0].0, low[1].0, bottom, false);
    let b2 = arc(low[1].0, low[0].0, bottom, false);
    let t1 = arc(high[0].0, high[1].0, top, false);
    let t2 = arc(high[1].0, high[0].0, top, false);
    let twin = arc(high[0].0, high[1].0, top, turned);
    let [right, left] = [0, 1].map(|k| w.line_edge(low[k], high[k], true));
    let up = [0.0, 0.0, 1.0];
    let frame = w.axis([0.0; 3], up, [1.0, 0.0, 0.0]);
    let round = w.add(format!("CYLINDRICAL_SURFACE('',#{frame},{})", real(r)));
    let floor = w.plane([0.0; 3], up, [1.0, 0.0, 0.0]);
    let roof = w.plane([0.0, 0.0, h], up, [1.0, 0.0, 0.0]);
    let (thin, sense) = wall(&mut w);
    let mut outlines = vec![
        (floor, false, vec![(b2, false), (b1, false)]),
        (roof, true, vec![(t1, true), (t2, true)]),
        (
            round,
            true,
            vec![(b1, true), (left, true), (twin, turned), (right, false)],
        ),
        (
            round,
            true,
            vec![(b2, true), (right, true), (t2, false), (left, false)],
        ),
    ];
    let place = if wall_first { 0 } else { outlines.len() };
    outlines.insert(place, (thin, sense, vec![(twin, !turned), (t1, false)]));
    if floorless {
        outlines.retain(|(on, ..)| *on != floor);
    }
    let faces: Vec<u64> = outlines
        .into_iter()
        .map(|(on, sense, uses)| {
            let uses: Vec<u64> = uses.into_iter().map(|(e, s)| w.oe(e, s)).collect();
            let bound = w.bound(&uses, true, true);
            w.face(&[bound], on, sense)
        })
        .collect();
    if open {
        let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
        let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('rod',(#{shell}))"));
        return w.file_in(&[sheet], 0.01, false);
    }
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('rod',#{shell})"));
    w.file_in(&[solid], 0.01, false)
}

/// Half a ball of radius 5 over the plane z = 0, its rim two half circles and one of them written
/// twice: between the two a face of no width on the ball itself.
fn half_ball_with_a_wall_on_its_rim(joint: Option<usize>, own: bool, wall_first: bool) -> Exchange {
    let mut w = W::default();
    let r = 5.0;
    let [a, b] = [r, -r].map(|x| w.vertex([x, 0.0, 0.0]));
    let on = rim(&mut w, r, 0.0, joint);
    let [first, twin] = [0, 1].map(|_| w.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)")));
    let other = w.add(format!("EDGE_CURVE('',#{b},#{a},#{on},.T.)"));
    let frame = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ball = w.add(format!("SPHERICAL_SURFACE('',#{frame},{})", real(r)));
    // the same ball, its axis elsewhere
    let thin = if own {
        ball
    } else {
        ball_surface(&mut w, BallOn::Sphere, [0.0; 3], r)
    };
    let floor = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut outlines = vec![
        (ball, true, vec![(first, true), (other, true)]),
        (floor, false, vec![(other, false), (twin, false)]),
    ];
    let place = if wall_first { 0 } else { 2 };
    outlines.insert(place, (thin, true, vec![(twin, true), (first, false)]));
    let faces: Vec<u64> = outlines
        .into_iter()
        .map(|(on, sense, uses)| {
            let uses: Vec<u64> = uses.into_iter().map(|(e, s)| w.oe(e, s)).collect();
            let bound = w.bound(&uses, true, true);
            w.face(&[bound], on, sense)
        })
        .collect();
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('half',#{shell})"));
    w.file_in(&[solid], 0.01, false)
}

/// The ball of [`the_rest_of_a_sphere_round_a_lens_is_not_left_out`] on `on`, the lens at z = -10
/// away from its seam: `parts` of the rest round the lens (0) and the lens's two halves (1, 2), each
/// narrower than the zone.
fn ball_round_a_split_lens(on: BallOn, parts: &[usize]) -> Exchange {
    let (rho, delta) = (10.0_f64, 1e-3_f64);
    let turned = |[x, y, z]: V| [z, y, -x];
    let mut w = W::default();
    let p1 = [rho * fmath::cos(delta), -rho * fmath::sin(delta), 0.0];
    let p2 = [p1[0], -p1[1], 0.0];
    let (v1, v2) = (w.vertex(turned(p1)), w.vertex(turned(p2)));
    let [a, c, b] = [-0.3, 0.0, 0.3].map(|tilt| {
        let phi = std::f64::consts::FRAC_PI_2 + tilt;
        let n = [fmath::cos(phi), 0.0, fmath::sin(phi)];
        let d = n[0] * p1[0];
        let centre = [d * n[0], 0.0, d * n[2]];
        let to_mid = sub3([p1[0], 0.0, 0.0], centre);
        let l = fmath::hypot(to_mid[0], to_mid[2]);
        let x = to_mid.map(|c| c / l);
        let circle = w.circle(
            turned(centre),
            turned(n),
            turned(x),
            (rho * rho - d * d).sqrt(),
        );
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{circle},.T.)"))
    });
    let ball = ball_surface(&mut w, on, [0.0; 3], rho);
    let faces: Vec<u64> = parts
        .iter()
        .map(|&k| {
            let (out, back) = [(b, a), (a, c), (c, b)][k];
            let uses = [w.oe(out, true), w.oe(back, false)];
            let bound = w.bound(&uses, true, true);
            w.face(&[bound], ball, true)
        })
        .collect();
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// A ball with a flat on each of the two edges of its seam is never left out: the two flats alone came
/// out, and a note told of a sliver. The seam proves that its two edges lie on one another, not that the
/// face between them has no area. The body is not built yet (more than two faces round one line) and is
/// refused by that name, on every form of the ball, in every order of the faces, with gaps closed too.
#[test]
fn a_ball_with_a_flat_on_each_edge_of_its_seam_is_not_left_out() {
    let all = ReadOptions::default().closing_gaps().healing();
    for on in [BallOn::Sphere, BallOn::Turned, BallOn::Spline] {
        for joint in [None, Some(0), Some(3)] {
            for turned in [false, true] {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let what = format!("{on:?}, {joint:?}, {turned}, {order:?}");
                    let ex = ball_between_flats(on, joint, turned, &order);
                    for made in [try_built(&ex), made_as_read(&ex, &all)] {
                        let e = made.map(|b| (counts(&b), b.notes)).expect_err(&what);
                        assert_eq!(e.name(), "step_waits_non_manifold", "{what}: {e}");
                    }
                }
            }
        }
    }
}

/// Read as surfaces by the numbers of 0.8.0, the two flats beside that ball keep theirs, 0 and 1: 0.8.0 left
/// the ball out as a wall of no width, so it has no number of 0.8.0. Whether the sheet has the ball is
/// not asked here.
#[test]
fn the_flats_of_a_ball_left_out_in_0_8_keep_their_numbers() {
    let opts = ReadOptions::default().keeping_refused_as_surfaces();
    for turned in [false, true] {
        for order in [[0, 1, 2], [1, 0, 2], [2, 1, 0]] {
            let ex = ball_between_flats(BallOn::Sphere, None, turned, &order);
            let read = |opts: &ReadOptions| {
                let doc = Document::default();
                let mut cx = scx_brep::op::PlainCx::new();
                let mut made = import(&ex, opts, &mut cx.cx(&doc)).unwrap();
                assert!(made.unbuilt.is_empty(), "{:?}", made.unbuilt);
                made.built.remove(0)
            };
            let (now, old) = (read(&opts), read(&opts.numbering_by(Numbering::V0_8)));
            let what = format!("{turned}, {order:?}, {:?}, {:?}", old.faces, old.notes);
            assert_eq!(
                format!("{:?}", now.body),
                format!("{:?}", old.body),
                "{what}"
            );
            let is_flat = |f: &(u64, scx_brep::FaceId)| {
                matches!(
                    old.body.face(f.1).unwrap().surface(),
                    scx_surface::Surface::Plane(_)
                )
            };
            let flats: Vec<_> = old.faces.iter().filter(|f| is_flat(f)).collect();
            assert_eq!(flats.len(), 2, "{what}");
            for (n, flat) in flats.iter().enumerate() {
                assert_eq!(old.face_of_0_8(n), Some(OldFace::Face(flat.1)), "{what}");
            }
            assert_eq!(old.face_of_0_8(2), Some(OldFace::None), "{what}");
        }
    }
}

/// The one body of `ex` as [`import`] builds it under `opts`.
fn made_as_read(ex: &Exchange, opts: &ReadOptions) -> Result<Built, BuildError> {
    let r = read(ex, opts).unwrap();
    let doc = Document::default();
    let mut cx = scx_brep::op::PlainCx::new();
    scx_step::build_body(ex, &r.bodies[0], opts, &mut cx.cx(&doc))
}

/// The closed surfaces through the top rim of [`rod_with_a_wall_on_its_rim`]: a ball the rod's top
/// stands in, as a sphere and as a spline, a ball its side touches, and a ring its side touches.
fn closed_through_the_rim(w: &mut W, k: usize) -> (u64, bool) {
    let top = [0.0, 0.0, 4.0];
    let on = match k {
        0 => ball_surface(w, BallOn::Sphere, [0.0; 3], 5.0),
        1 => ball_surface(w, BallOn::Spline, [0.0; 3], 5.0),
        2 => ball_surface(w, BallOn::Sphere, top, 3.0),
        _ => {
            let frame = w.axis(top, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            w.add(format!("TOROIDAL_SURFACE('',#{frame},2.,1.)"))
        }
    };
    (on, true)
}

/// A face of no width still goes where its surface is a whole ball or ring: all the rest of that
/// surface would run through the rod's own faces, or lie along an edge of theirs. So it is in a solid, in
/// a sheet that closes as one, and in one without a bottom.
#[test]
fn a_wall_on_a_closed_surface_round_a_rods_rim_is_left_out() {
    for joint in [None, Some(0), Some(3)] {
        for turned in [false, true] {
            for wall_first in [false, true] {
                for form in [[false; 2], [true, false], [true; 2]] {
                    for k in 0..4 {
                        let what = format!("{joint:?}, {turned}, {wall_first}, {form:?}, {k}");
                        let wall = |w: &mut W| closed_through_the_rim(w, k);
                        let ex = rod_with_a_wall_on_its_rim(joint, turned, form, wall_first, wall);
                        let b = try_built(&ex).unwrap_or_else(|e| panic!("{what}: {e}"));
                        assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
                        assert_eq!(slivers_dropped(&b), [1], "{what}: {:?}", b.notes);
                        if form[1] {
                            assert_eq!(counts(&b), [1, 1, 3, 6, 4], "{what}");
                            near(sheet_area(&b), 33.0 * PI);
                        } else {
                            assert_eq!(counts(&b), [2, 2, 4, 6, 4], "{what}");
                            near(vol(&b), 36.0 * PI);
                        }
                    }
                }
            }
        }
    }
}

/// A face of no width on the ball beside half that ball goes as well, on the same surface or on one
/// written again: the half ball covers a part of what the rest of the ball would be.
#[test]
fn a_wall_on_a_ball_beside_half_the_ball_is_left_out() {
    for joint in [None, Some(0), Some(3)] {
        for own in [false, true] {
            for wall_first in [false, true] {
                let what = format!("{joint:?}, {own}, {wall_first}");
                let b = built(&half_ball_with_a_wall_on_its_rim(joint, own, wall_first));
                assert_eq!(slivers_dropped(&b), [1], "{what}: {:?}", b.notes);
                assert_eq!(counts(&b)[2], 2, "{what}");
                near(vol(&b), 250.0 * PI / 3.0);
            }
        }
    }
}

/// The rest of a ball round a narrow lens stays on every form of the ball, not only on a
/// `SPHERICAL_SURFACE`; the halves of the lens go. The spline ball is not built yet with a slit off its
/// seam and is refused by that name.
#[test]
fn the_rest_of_a_turned_or_spline_ball_round_a_lens_is_not_left_out() {
    for parts in [[0, 1, 2], [1, 0, 2], [2, 1, 0]] {
        for on in [BallOn::Sphere, BallOn::Turned] {
            let b = built(&ball_round_a_split_lens(on, &parts));
            assert_eq!(slivers_dropped(&b), [1, 1], "{on:?}: {:?}", b.notes);
            assert_eq!(counts(&b)[2], 1, "{on:?}: {:?}", b.notes);
            near(vol(&b), 4000.0 * PI / 3.0);
        }
        let made = try_built(&ball_round_a_split_lens(BallOn::Spline, &parts));
        let e = made.map(|b| (counts(&b), b.notes)).unwrap_err();
        assert_eq!(e.name(), "step_waits_seamless", "{parts:?}: {e}");
    }
}

/// Whether a face may be a whole ball is paid for and stops when asked: with less work than the read
/// takes it ends as [`BuildError::Exhausted`], never as a body or as another refusal.
#[test]
fn a_wall_on_a_ball_is_judged_on_a_budget() {
    let rod = rod_with_a_wall_on_its_rim(Some(0), false, [true; 2], false, |w| {
        closed_through_the_rim(w, 2)
    });
    let ball = ball_between_flats(BallOn::Sphere, Some(0), false, &[0, 1, 2]);
    for (ex, right) in [(&rod, "built"), (&ball, "step_waits_non_manifold")] {
        let ends = |limit: u64| match built_on(ex, limit, false).0 {
            Ok(_) => "built",
            Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted => "spent",
            Err(e) => e.name(),
        };
        assert_eq!(ends(u64::MAX), right);
        let all = built_on(ex, u64::MAX, false).1;
        // the least that is enough, by halves, then every one below it that is near
        let (mut less, mut enough) = (0, all);
        while enough - less > 1 {
            let mid = less + (enough - less) / 2;
            if ends(mid) == "spent" {
                less = mid;
            } else {
                enough = mid;
            }
        }
        assert_eq!(ends(enough), right);
        let step = usize::try_from(less / 400 + 1).unwrap();
        for limit in (0..=less)
            .step_by(step)
            .chain(less.saturating_sub(200)..=less)
        {
            assert_eq!(ends(limit), "spent", "{limit} of {enough}");
        }
        let e = built_on(ex, u64::MAX, true).0.map(|b| b.notes).unwrap_err();
        assert!(matches!(e, BuildError::Cancelled), "{e}");
    }
}

/// Holes in a face beside a ball cost the question whether the ball may go the same work each, however
/// many there are, and a budget too short for them ends as spent.
#[test]
fn the_holes_beside_a_ball_are_walked_once() {
    let took = [32usize, 128, 512].map(|n| {
        let ex = ball_between_flats_with_holes(BallOn::Sphere, None, false, &[0, 1, 2], n);
        let (made, took) = built_on(&ex, u64::MAX, false);
        assert_eq!(made.unwrap_err().name(), "step_waits_non_manifold", "{n}");
        for short in (0..took).step_by(1 + n / 8) {
            let e = built_on(&ex, short, false).0.map(|b| b.notes).unwrap_err();
            let right = e.kind() == scx_num::error::ErrorKind::Exhausted
                || e.name() == "step_waits_non_manifold";
            assert!(right, "{n}, {short} of {took}: {e}");
        }
        took
    });
    let [few, some, many] = took;
    assert_eq!(many - some, 4 * (some - few), "{took:?}");
    // Twenty for the question, and one for the hole's bound where thin sides of polygons are looked for.
    assert!(some - few <= 96 * 21, "{took:?}");
}

/// What the rim of [`disk_with_a_rim_in_two`] runs on.
#[derive(Clone, Copy, Debug, PartialEq)]
enum RimOn {
    Circle,
    /// A closed spline, both vertices a piece before its joint.
    Spline,
    /// A closed spline, its joint between the two vertices.
    Joint,
    /// A spline that ends that far short of its start.
    Open,
}

/// A disk of radius 3 in a ring of radius 6, uncertainty 0.01, turned by `at`: the rim between them
/// is a long edge and a short one over the `gap` left, both on one curve, each written against it where
/// `turned` says so.
fn disk_with_a_rim_in_two(
    on: RimOn,
    gap: f64,
    at: f64,
    turned: [bool; 2],
    ring_first: bool,
) -> Exchange {
    let mut w = W::default();
    let (r, up) = (3.0, [0.0, 0.0, 1.0]);
    let (cos, sin) = (fmath::cos(at), fmath::sin(at));
    let turn = |[x, y]: [f64; 2]| [cos * x - sin * y, sin * x + cos * y, 0.0];
    let back = |by: f64| [r * fmath::cos(by / r), -r * fmath::sin(by / r)];
    let ends = match on {
        RimOn::Circle => [back(0.0), back(gap)],
        RimOn::Spline => [back(0.9), back(0.9 + gap)],
        RimOn::Joint => [back(-0.5 * gap), back(0.5 * gap)],
        RimOn::Open => [[r, 0.0], [r, -gap]],
    };
    let [a, b] = ends.map(|p| w.vertex(turn(p)));
    let c = w.vertex([2.0 * r, 0.0, 0.0]);
    let curve = if on == RimOn::Circle {
        w.circle([0.0; 3], up, turn([1.0, 0.0]), r)
    } else {
        let short = if on == RimOn::Open { gap } else { 0.0 };
        let round = [
            [r, 0.0],
            [r, r],
            [0.0, r],
            [-r, r],
            [-r, 0.0],
            [-r, -r],
            [0.0, -r],
            [r, -r],
            [r, -short],
        ];
        let pts = round.map(|p| w.pt(turn(p)));
        let half = real(std::f64::consts::FRAC_1_SQRT_2);
        w.add(format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)\
             CURVE()GEOMETRIC_REPRESENTATION_ITEM()\
             RATIONAL_B_SPLINE_CURVE((1.,{half},1.,{half},1.,{half},1.,{half},1.))\
             REPRESENTATION_ITEM(''))",
            list(&pts)
        ))
    };
    let mut edge = |from: u64, to: u64, turned: bool| {
        if turned {
            w.add(format!("EDGE_CURVE('',#{to},#{from},#{curve},.F.)"))
        } else {
            w.add(format!("EDGE_CURVE('',#{from},#{to},#{curve},.T.)"))
        }
    };
    let (long, short) = (edge(a, b, turned[0]), edge(b, a, turned[1]));
    let outer = w.circle([0.0; 3], up, [1.0, 0.0, 0.0], 2.0 * r);
    let outer = w.add(format!("EDGE_CURVE('',#{c},#{c},#{outer},.T.)"));
    let plane = w.plane([0.0; 3], up, [1.0, 0.0, 0.0]);
    let inside = [w.oe(long, !turned[0]), w.oe(short, !turned[1])];
    let disk = w.bound(&inside, true, true);
    let hole = [w.oe(short, turned[1]), w.oe(long, turned[0])];
    let hole = w.bound(&hole, false, true);
    let edge = [w.oe(outer, true)];
    let edge = w.bound(&edge, true, true);
    let mut faces = [
        w.face(&[disk], plane, true),
        w.face(&[edge, hole], plane, true),
    ];
    if ring_first {
        faces.reverse();
    }
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    w.file_in(&[sheet], 0.01, false)
}

/// With gaps closed the short edge of a rim is no edge, and not the whole rim a second time: its two
/// vertices were made one before it was read, the disk went and the ring lost its hole. The disk and the
/// ring come out with their own areas as without closing gaps, on a circle and on splines, wherever the
/// rim starts.
#[test]
fn the_short_edge_of_a_rim_is_not_the_rim_with_gaps_closed() {
    let area = |b: &Built| {
        let mut a = face_areas(b);
        a.sort_by(f64::total_cmp);
        a
    };
    let opts = ReadOptions::default().closing_gaps();
    for on in [RimOn::Circle, RimOn::Spline, RimOn::Joint, RimOn::Open] {
        for gap in [1.1e-5, 0.0005, 0.005, 0.0099] {
            for (at, turned, ring_first) in [
                (0.0, [false, false], false),
                (0.0, [false, true], true),
                (0.6131, [true, false], false),
                (1.226, [false, false], true),
                (1.9, [true, true], true),
            ] {
                let what = format!("{on:?}, {gap}, {at}, {turned:?}, {ring_first}");
                let ex = disk_with_a_rim_in_two(on, gap, at, turned, ring_first);
                let plain = built(&ex);
                let b = made_as_read(&ex, &opts).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
                assert_eq!(counts(&b), [1, 1, 2, 2, 2], "{what}: {:?}", b.notes);
                let gone = |n: &&Note| matches!(n, Note::EdgeCollapsed { .. });
                assert_eq!(
                    b.notes.iter().filter(gone).count(),
                    1,
                    "{what}: {:?}",
                    b.notes
                );
                let (got, want) = (area(&b), area(&plain));
                assert_eq!(want.len(), 2, "{what}");
                for (got, want) in got.into_iter().zip(want) {
                    assert!((got - want).abs() <= 1e-6, "{what}: {got}, {want}");
                }
                let missing = if on == RimOn::Open {
                    3.0 * gap * (1.0 - std::f64::consts::FRAC_PI_4)
                } else {
                    0.0
                };
                let disk = area(&b)[0];
                let off = (disk - 9.0 * PI - missing).abs();
                assert!(off <= 1e-6 + gap * gap, "{what}: {disk}");
            }
        }
    }
}

/// A budget too short to close the gaps leaves the disk and the ring as the file has them, or ends as
/// [`BuildError::Exhausted`]: never one of the two alone.
#[test]
fn a_rim_in_two_is_never_half_read_on_a_short_budget() {
    let ex = disk_with_a_rim_in_two(RimOn::Joint, 0.005, 0.6131, [false; 2], false);
    let opts = ReadOptions::default().closing_gaps();
    let r = read(&ex, &opts).unwrap();
    let doc = Document::default();
    let on = |limit: u64| {
        let (settings, stop) = (Settings::new().with_budget(limit), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_step::build_closing_gaps(&ex, &r.bodies[0], &mut cx);
        (made, scratch.charged())
    };
    let (made, all) = on(u64::MAX);
    assert_eq!(made.unwrap().body.faces().len(), 2);
    let step = usize::try_from(all / 500 + 1).unwrap();
    for limit in (0..=all).step_by(step) {
        match on(limit).0 {
            Ok(b) => assert_eq!(b.body.faces().len(), 2, "{limit} of {all}: {:?}", b.notes),
            Err(e) => assert_eq!(
                e.kind(),
                scx_num::error::ErrorKind::Exhausted,
                "{limit}: {e}"
            ),
        }
    }
}

/// How the short way round the rim of [`disk_with_a_pointed_rim`] runs between its two vertices.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    /// Out to a point and back.
    Point,
    /// Out, across and back in.
    Square,
    /// Not at all: the curve ends at the one vertex and starts at the other.
    Missing,
    /// Out to a point the curve leaves open by 0.004, its joint there.
    Ajar,
}

/// A disk with straight sides, 6 by 4, in a ring of radius 6, uncertainty 0.01. The rim between them is
/// one closed curve of degree one, its joint at the pole `joint` places on. Its two vertices lie `half`
/// to either side of the middle of the side x = 3, the short way between them reaches out to 3 + `h`.
/// Each edge is written against the curve where `turned` says so.
fn disk_with_a_pointed_rim(
    way: Way,
    [h, half]: [f64; 2],
    joint: usize,
    turned: [bool; 2],
    ring_first: bool,
) -> Exchange {
    let even = ([1.0, 1.0], false);
    disk_with_a_pointed_rim_at_speed(way, [h, half], joint, turned, ring_first, even)
}

/// [`disk_with_a_pointed_rim`], the first and the last side of its curve over `spans` of the parameter
/// (one each for the others), and the curve written the other way round where `back`.
fn disk_with_a_pointed_rim_at_speed(
    way: Way,
    [h, half]: [f64; 2],
    joint: usize,
    turned: [bool; 2],
    ring_first: bool,
    (spans, back): ([f64; 2], bool),
) -> Exchange {
    let mut w = W::default();
    let up = [0.0, 0.0, 1.0];
    let sides = [
        [3.0, half],
        [3.0, 2.0],
        [-3.0, 2.0],
        [-3.0, -2.0],
        [3.0, -2.0],
        [3.0, -half],
    ];
    let mut poles = match way {
        Way::Point => vec![[3.0 + h, 0.0]],
        Way::Square => vec![[3.0 + h, -half], [3.0 + h, half]],
        Way::Missing => Vec::new(),
        Way::Ajar => vec![[3.0 + h, 0.002]],
    };
    poles.extend(sides);
    match way {
        Way::Point | Way::Square => {
            poles.rotate_left(joint);
            poles.push(poles[0]);
        }
        Way::Missing => {}
        Way::Ajar => poles.push([3.0 + h, -0.002]),
    }
    if back {
        poles.reverse();
    }
    let [a, b] = [half, -half].map(|y| w.vertex([3.0, y, 0.0]));
    let pts: Vec<u64> = poles.iter().map(|&[x, y]| w.pt([x, y, 0.0])).collect();
    let (last, ones) = (pts.len() - 1, vec!["1"; pts.len() - 2].join(","));
    let knots: Vec<String> = (0..=last)
        .map(|k| match k {
            0 => real(1.0 - spans[0]),
            _ if k == last => real((last - 1) as f64 + spans[1]),
            _ => real(k as f64),
        })
        .collect();
    let closed = if matches!(way, Way::Missing | Way::Ajar) {
        ".F."
    } else {
        ".T."
    };
    let curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,{closed},.F.,(2,{ones},2),({}),\
         .UNSPECIFIED.)",
        list(&pts),
        knots.join(",")
    ));
    let mut edge = |from: u64, to: u64, turned: bool| {
        let (from, to) = if turned { (to, from) } else { (from, to) };
        let same = if turned == back { ".T." } else { ".F." };
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{curve},{same})"))
    };
    let (long, short) = (edge(a, b, turned[0]), edge(b, a, turned[1]));
    let c = w.vertex([6.0, 0.0, 0.0]);
    let outer = w.circle([0.0; 3], up, [1.0, 0.0, 0.0], 6.0);
    let outer = w.add(format!("EDGE_CURVE('',#{c},#{c},#{outer},.T.)"));
    let plane = w.plane([0.0; 3], up, [1.0, 0.0, 0.0]);
    let inside = [w.oe(long, !turned[0]), w.oe(short, !turned[1])];
    let disk = w.bound(&inside, true, true);
    let hole = [w.oe(short, turned[1]), w.oe(long, turned[0])];
    let hole = w.bound(&hole, false, true);
    let edge = [w.oe(outer, true)];
    let edge = w.bound(&edge, true, true);
    let mut faces = [
        w.face(&[disk], plane, true),
        w.face(&[edge, hole], plane, true),
    ];
    if ring_first {
        faces.reverse();
    }
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let sheet = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    w.file_in(&[sheet], 0.01, false)
}

/// Whether the short way round a rim is no edge of a face whose two vertices are made one is told from
/// all of its length, on both sides of the joint: no longer than twice what the two are apart, it goes;
/// longer, the two stay two and it stays an edge. The disk and the ring both come out right wherever the
/// joint is: on the short way, at either vertex and on the long way.
#[test]
fn the_short_way_round_a_rim_is_judged_by_its_whole_length() {
    let e = 1.0 / 256.0;
    let mut cases: Vec<(Way, [f64; 2], usize)> = Vec::new();
    for h in [0.0069, 0.007, 0.0092, 0.011, 0.3] {
        cases.push((Way::Point, [h, 0.004], 7));
    }
    // Its corner within the allowance of the one vertex and not of the other.
    cases.push((Way::Square, [0.009, e], 8));
    // 4e long between two vertices 2e apart, exactly the limit; and a hair either side of it.
    for h in [e - 1e-6, e, e + 1e-6] {
        cases.push((Way::Square, [h, e], 8));
    }
    // The curve ends at the one vertex and starts at the other: the edge is that gap.
    cases.push((Way::Missing, [0.0, 0.004], 1));
    let opts = ReadOptions::default().closing_gaps();
    for (way, [h, half], joints) in cases {
        let (long, more) = match way {
            Way::Point => (2.0 * (h * h + half * half).sqrt(), h * half),
            Way::Square => (2.0 * (h + half), 2.0 * h * half),
            Way::Missing | Way::Ajar => (2.0 * half, 0.0),
        };
        let mut told = Vec::new();
        for joint in 0..joints {
            for (turned, ring_first) in [
                ([false, false], false),
                ([true, false], true),
                ([false, true], false),
                ([true, true], true),
            ] {
                let what = format!("{way:?}, {h}, {half}, {joint}, {turned:?}, {ring_first}");
                let ex = disk_with_a_pointed_rim(way, [h, half], joint, turned, ring_first);
                let b = made_as_read(&ex, &opts).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
                let plain = built(&ex);
                assert!(plain.findings.list.is_empty(), "{what}, plain");
                let want = [24.0 + more, 36.0 * PI - 24.0 - more];
                for b in [&b, &plain] {
                    let mut areas = face_areas(b);
                    areas.sort_by(f64::total_cmp);
                    assert_eq!(areas.len(), 2, "{what}: {:?}", b.notes);
                    for (got, want) in areas.into_iter().zip(want) {
                        assert!((got - want).abs() <= 1e-8, "{what}: {got}, {want}");
                    }
                }
                let gone = b
                    .notes
                    .iter()
                    .any(|n| matches!(n, Note::EdgeCollapsed { .. }));
                let kept = b
                    .notes
                    .iter()
                    .any(|n| matches!(n, Note::EndsKeptApart { .. }));
                assert!(gone != kept, "{what}: {:?}", b.notes);
                let n = if gone { 2 } else { 3 };
                assert_eq!(counts(&b), [1, 1, 2, n, n], "{what}: {:?}", b.notes);
                told.push(gone);
            }
        }
        if (long - 4.0 * half).abs() > 1e-9 {
            let short = long < 4.0 * half;
            assert!(told.iter().all(|&g| g == short), "{way:?}, {h}: {told:?}");
        } else {
            // At the limit both are right, and one of them is given wherever the joint is.
            assert!(told.iter().all(|&g| g == told[0]), "{way:?}, {h}: {told:?}");
        }
    }
}

/// The two pieces of a rim are measured on the budget: with less than it takes the read ends as
/// [`BuildError::Exhausted`] or has both faces, never one of them.
#[test]
fn two_ends_kept_apart_are_never_half_read_on_a_short_budget() {
    let opts = ReadOptions::default().closing_gaps();
    for h in [0.0069, 0.011] {
        let ex = disk_with_a_pointed_rim(Way::Point, [h, 0.004], 0, [false; 2], false);
        let r = read(&ex, &opts).unwrap();
        let doc = Document::default();
        let on = |limit: u64| {
            let (settings, stop) = (Settings::new().with_budget(limit), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = scx_step::build_closing_gaps(&ex, &r.bodies[0], &mut cx);
            (made, scratch.charged())
        };
        let (made, all) = on(u64::MAX);
        assert_eq!(made.unwrap().body.faces().len(), 2);
        let step = usize::try_from(all / 500 + 1).unwrap();
        for limit in (0..=all).step_by(step) {
            match on(limit).0 {
                Ok(b) => assert_eq!(b.body.faces().len(), 2, "{limit} of {all}: {:?}", b.notes),
                Err(e) => assert_eq!(
                    e.kind(),
                    scx_num::error::ErrorKind::Exhausted,
                    "{limit}: {e}"
                ),
            }
        }
    }
}

/// How little of the parameter the first or the last side of a rim takes tells nothing of its length: a
/// vertex at the far end of such a side is not at the joint. Each face keeps its own area, plain and with
/// gaps closed, with the curve written either way and where it leaves its joint open too.
#[test]
fn a_side_of_a_rim_that_takes_next_to_none_of_the_parameter_keeps_its_length() {
    let opts = ReadOptions::default().closing_gaps();
    let tiny = 5e-9;
    let mut cases: Vec<(Way, f64, usize)> = vec![(Way::Ajar, 0.007, 1), (Way::Ajar, 0.011, 1)];
    for h in [0.0069, 0.007, 0.011] {
        cases.push((Way::Point, h, 7));
    }
    for (way, h, joints) in cases {
        for spans in [[1.0, 1.0], [1.0, tiny], [tiny, 1.0], [tiny, tiny]] {
            for joint in 0..joints {
                for back in [false, true] {
                    for (turned, ring_first) in [
                        ([false, false], false),
                        ([true, false], true),
                        ([false, true], false),
                        ([true, true], true),
                    ] {
                        let what = format!(
                            "{way:?}, {h}, {spans:?}, {joint}, {back}, {turned:?}, {ring_first}"
                        );
                        let ex = disk_with_a_pointed_rim_at_speed(
                            way,
                            [h, 0.004],
                            joint,
                            turned,
                            ring_first,
                            (spans, back),
                        );
                        let closed =
                            made_as_read(&ex, &opts).unwrap_or_else(|e| panic!("{what}: {e}"));
                        for (read, b) in [("plain", built(&ex)), ("closed", closed)] {
                            let found = &b.findings.list;
                            assert!(found.is_empty(), "{what}, {read}: {found:?}");
                            let mut areas = face_areas(&b);
                            areas.sort_by(f64::total_cmp);
                            assert_eq!(areas.len(), 2, "{what}, {read}: {:?}", b.notes);
                            let disk = 24.0 + 0.004 * h;
                            for (got, want) in areas.into_iter().zip([disk, 36.0 * PI - disk]) {
                                let off = (got - want).abs();
                                assert!(off <= 1e-8, "{what}, {read}: {got}, {want}");
                            }
                        }
                    }
                }
            }
        }
    }
}
