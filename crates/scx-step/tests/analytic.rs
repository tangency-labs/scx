// Written for solidcorex (docs/research/74-step6-idiom-prep.md §29).
//! The analytic build (SP2) on small files written here entity by entity: boxes in each
//! style, a cylinder with its seam, a ball and a cone through their poles, a plate with a
//! through hole, a void, sheets, conic edges, units, the gaps the build raises, the kinds it
//! leaves pending and the files it refuses. Ported from the pin's topology and assembly
//! tests; the truths are closed forms (a box's volume, a cone's third of its cylinder, a
//! parabolic segment's area), never the pin's output.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings, Warning, WarningKind};
use scx_brep::{
    Document, EdgeShape, Entity, FaceSide, FinishCause, GeometryCause, PcurveWriteError,
    StructureCause, UseGeom,
};
use scx_check::Class;
use scx_curve::{Curve, CurveError};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsError;
use scx_nurbs_surface::ParamAxis;
use scx_p21::{Exchange, parse};
use scx_step::assemble::allowance;
use scx_step::{
    BuildError, Built, GapKind, GeomCause, ImportWarning, Note, Numbering, OldFace, ReadOptions,
    SolidOrSheet, Uncertainty, Waits, build, build_closing_gaps, import, read,
};
use scx_surface::{Cylinder, Sphere, Surface, same_revolution};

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
        let c = self.context(uncertainty, inch);
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{c})",
            list(items)
        ))
    }

    /// The file with `contexts` contexts as [`W::file`]'s and no representation: its
    /// topology is listed by none (PF3017).
    fn unlisted(mut self, contexts: usize) -> Exchange {
        for _ in 0..contexts {
            self.context(1e-7, false);
        }
        exchange(&self.s)
    }

    /// A geometric representation context in millimetres (or inches when `inch`) and radians
    /// with the given uncertainty; its id.
    fn context(&mut self, uncertainty: f64, inch: bool) -> u64 {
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
        self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{l},#{a}))REPRESENTATION_CONTEXT('',''))"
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
                    } else if let Some(off) = style.dup_vertex.filter(|_| n == 0) {
                        let at = [vs[key.0].1[0] + off, vs[key.0].1[1], vs[key.0].1[2]];
                        let twin = (w.vertex(at), at);
                        w.line_edge(twin, vs[key.1], !flip)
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

/// The file's one body, built, with no findings and nothing raised.
#[track_caller]
fn built(ex: &Exchange) -> Built {
    let b = try_built(ex).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    b
}

/// The body saves (`scx_record::encode`), reads back and writes the same record again, as
/// SolidCraft saves every body it reads (rows PF1509, PF1510: a procedural revolution of a
/// line or conic and an extrusion had no record).
#[track_caller]
fn saves(b: &Built) {
    let bytes = scx_record::encode(&b.body).unwrap_or_else(|e| panic!("encode: {e:?}"));
    let back = scx_record::decode(&bytes, &Document::default(), scx_record::Limits::DEFAULT)
        .unwrap_or_else(|e| panic!("decode: {e:?}"));
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
    // equal bytes alone missed a claim no byte held (row PF6359)
    assert_eq!(back.sides_hold(), b.body.sides_hold());
}

/// Row PF6359: a cube read with nothing to turn is the body as assembled, finished with no
/// claim of its sides, and it saves and reads back making none; a void turned by its volume's
/// sign is finished with the check, and reads back with its claim
/// ([`a_void_written_inside_out_is_turned_by_its_volume_sign`]).
#[test]
fn an_unturned_cube_saves_making_no_claim_of_its_sides() {
    let s = built(&cube(BoxStyle::default()));
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    assert!(!s.body.sides_hold());
    saves(&s);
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

#[test]
fn a_cube_in_each_style_is_six_faces_twelve_edges_eight_vertices() {
    for style in [
        BoxStyle::default(),
        BoxStyle {
            flip_faces: true,
            ..Default::default()
        },
        BoxStyle {
            flip_edges: true,
            ..Default::default()
        },
        BoxStyle {
            flip_bounds: true,
            ..Default::default()
        },
        BoxStyle {
            flip_faces: true,
            flip_edges: true,
            flip_bounds: true,
            ..Default::default()
        },
    ] {
        let s = built(&cube(style));
        assert_eq!((s.name.as_str(), s.kind), ("cube", SolidOrSheet::Solid));
        assert!(s.notes.is_empty(), "{:?}", s.notes);
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
        assert_eq!(s.findings.class, Class::Solid);
        assert_eq!((s.faces.len(), s.edges.len(), s.vertices.len()), (6, 12, 8));
        near(vol(&s), 6000.0);
        // Every edge is used twice, and no accuracy is recorded: every gap is in the zone.
        for e in s.body.edges() {
            assert_eq!(e.uses().count(), 2);
            assert!(e.accuracy().is_none());
        }
    }
}

/// A cube whose top face lies on an `OFFSET_SURFACE` of a flat bicubic B-spline sheet 2 below
/// it, its normal up (the pin's #25462, issue #15527: such a face was left out and the part
/// came in open): the face is built on the offset's certified net, noted as a recognition
/// within the file's uncertainty, and the cube closes with its volume.
#[test]
fn a_face_on_an_offset_of_a_spline_is_built() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let top = faces[5];
    // The sheet over x in [-5, 15], y in [-5, 25] at z = 28: rows along x, so S_u x S_v is +z.
    let rows: Vec<String> = (0..4)
        .map(|i| {
            let ids: Vec<u64> = (0..4)
                .map(|j| w.pt([-5.0 + 20.0 * i as f64 / 3.0, -5.0 + 10.0 * j as f64, 28.0]))
                .collect();
            format!("({})", list(&ids))
        })
        .collect();
    let sheet = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,4),(4,4),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        rows.join(",")
    ));
    let off = w.add(format!("OFFSET_SURFACE('',#{sheet},2.,.F.)"));
    let line =
        w.s.lines()
            .find(|l| l.starts_with(&format!("#{top}=")))
            .unwrap()
            .to_string();
    let (head, plane) = line.trim_end_matches(",.T.);").rsplit_once(',').unwrap();
    assert!(plane.starts_with('#'), "{line}");
    w.s = w.s.replace(&line, &format!("{head},#{off},.T.);"));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    assert_eq!(s.findings.class, Class::Solid);
    let on_net = s
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count();
    assert_eq!(on_net, 1);
    assert!(
        s.notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { face, deviation } if *face == top && *deviation <= 1e-7)),
        "{:?}",
        s.notes
    );
    near(vol(&s), 6000.0);
}

/// A cylinder of radius 5 about z from 0 to 5 whose side lies on an `OFFSET_SURFACE` of a
/// procedural revolution (io5 slice 2, the pin's `swept::offset` of the spline its
/// `map_surface_in` reads a sweep as): the straight quadratic B-spline at radius 3 revolved,
/// offset 2 out, and the one at radius 7 offset 2 in (STEP's normal `S_angle x S_profile`
/// points out from the axis for a profile running up). The side is built on the revolution of
/// the offset meridian whole round the axis (the offset of a revolution, by its kind), noted
/// as a recognition within the file's accuracy, and the solid closes with its volume `125 pi`.
/// The seam is written as the offset profile, a straight quadratic B-spline at radius 5, which
/// is a copy of the meridian within the accuracy, so its pcurve is the meridian's
/// (`scx_surface::pcurve_of`); a seam written as a `LINE` would need a pcurve fit on a
/// procedural face, which is not built (`fit_pcurve_procedural_face`, as for any revolution
/// of a spline).
#[test]
fn a_side_on_an_offset_of_a_revolved_spline_is_built() {
    for (r, d) in [(3.0, 2.0), (7.0, -2.0)] {
        let mut w = W::default();
        let (pb, pt) = ([5.0, 0.0, 0.0], [5.0, 0.0, 5.0]);
        let (vb, vt) = (w.vertex(pb), w.vertex(pt));
        let ps = [[r, 0.0, 0.0], [r, 0.0, 2.5], [r, 0.0, 5.0]].map(|p| w.pt(p));
        let k = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            ps[0], ps[1], ps[2]
        ));
        let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        let rev = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
        let side_surface = w.add(format!("OFFSET_SURFACE('',#{rev},{},.F.)", real(d)));
        let kb = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
        let kt = w.circle([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
        let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
        let ct = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
        let qs = [[5.0, 0.0, 0.0], [5.0, 0.0, 2.5], [5.0, 0.0, 5.0]].map(|p| w.pt(p));
        let q = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            qs[0], qs[1], qs[2]
        ));
        let seam = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{q},.T.)"));
        let ring = [(cb, true), (seam, true), (ct, false), (seam, false)];
        let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        let side = w.face(&[bound], side_surface, true);
        let ob = w.oe(cb, false);
        let bottom_bound = w.bound(&[ob], true, true);
        let bottom_plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let bottom = w.face(&[bottom_bound], bottom_plane, false);
        let ot = w.oe(ct, true);
        let top_bound = w.bound(&[ot], true, true);
        let top_plane = w.plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let top = w.face(&[top_bound], top_plane, true);
        let shell = closed_shell(&mut w, &[bottom, side, top]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let s =
            try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{r} {d}: {e} ({})", e.name()));
        assert_eq!(s.findings.class, Class::Solid, "{r} {d}");
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::Recognized { face, .. } if *face == side)),
            "{r} {d}: {:?}",
            s.notes
        );
        let v = vol(&s);
        let want = 125.0 * PI;
        assert!((v - want).abs() <= 1e-6 * want, "{r} {d}: {v} vs {want}");
    }
}

/// [`a_face_on_an_offset_of_a_spline_is_built`] with the sheet a `SURFACE_OF_LINEAR_EXTRUSION`
/// of a straight cubic B-spline along x at z = 28, extruded along y (STEP's normal `G' x A`
/// is +z), offset 2 up (io5 slice 2): the face is built on the certified offset of the
/// extrusion's exact net over the face's box grown by the distance, noted as a recognition,
/// and the cube closes with its volume.
#[test]
fn a_face_on_an_offset_of_an_extruded_spline_is_built() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let top = faces[5];
    let ids: Vec<u64> = (0..4)
        .map(|i| w.pt([-5.0 + 20.0 * f64::from(i) / 3.0, 0.0, 28.0]))
        .collect();
    let profile = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)",
        list(&ids)
    ));
    let y = w.dir([0.0, 1.0, 0.0]);
    let vector = w.add(format!("VECTOR('',#{y},1.)"));
    let sheet = w.add(format!(
        "SURFACE_OF_LINEAR_EXTRUSION('',#{profile},#{vector})"
    ));
    let off = w.add(format!("OFFSET_SURFACE('',#{sheet},2.,.F.)"));
    let line =
        w.s.lines()
            .find(|l| l.starts_with(&format!("#{top}=")))
            .unwrap()
            .to_string();
    let (head, plane) = line.trim_end_matches(",.T.);").rsplit_once(',').unwrap();
    assert!(plane.starts_with('#'), "{line}");
    w.s = w.s.replace(&line, &format!("{head},#{off},.T.);"));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    assert_eq!(s.findings.class, Class::Solid);
    assert!(
        s.notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { face, deviation } if *face == top && *deviation <= 1e-7)),
        "{:?}",
        s.notes
    );
    near(vol(&s), 6000.0);
}

/// The pin turned these without saying which entity; the build keeps the loops and the
/// vertices and names each entity it turned.
#[test]
fn faces_and_edges_written_against_their_sense_are_read_by_their_loops_and_vertices() {
    let s = built(&cube(BoxStyle {
        wrong_face: true,
        wrong_edge: true,
        ..Default::default()
    }));
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    assert_eq!(
        s.notes
            .iter()
            .filter(|n| matches!(n, Note::TurnedFace { .. }))
            .count(),
        1,
        "{:?}",
        s.notes
    );
    assert_eq!(
        s.notes
            .iter()
            .filter(|n| matches!(n, Note::TurnedEdge { .. }))
            .count(),
        1,
        "{:?}",
        s.notes
    );
    near(vol(&s), 6000.0);
}

/// Deliberate difference from the pin, which joins two vertices at one point (R3: the
/// importer makes no change to the file's topology). Two `VERTEX_POINT`s at one corner stay
/// two, the loops through them do not close, and the body is refused: a stitch (SP4) or
/// the file's writer joins them.
#[test]
fn two_vertices_at_one_point_are_not_joined() {
    for off in [0.0, 1.0] {
        let e = try_built(&cube(BoxStyle {
            dup_vertex: Some(off),
            ..Default::default()
        }))
        .unwrap_err();
        // The loops do not join and the records do not finish, as the pin refuses a loop
        // that is not connected. A vertex 1 mm off also leaves its line 1 mm off a face,
        // past the largest tolerance a record takes, but the pin reads the loop first.
        assert!(matches!(e, BuildError::Unfinished { .. }), "{off}: {e:?}");
    }
}

/// A corner written off the lines through it: the vertex's accuracy is raised to its
/// certified gap, once, and recorded.
#[test]
fn a_vertex_off_its_edges_is_raised_to_its_gap() {
    let off = 1e-3;
    let s = try_built(&cube(BoxStyle {
        off_vertex: Some(off),
        ..Default::default()
    }))
    .unwrap();
    let raised: Vec<_> = s
        .raised
        .iter()
        .filter(|r| r.gap == GapKind::VertexToEdge)
        .collect();
    assert_eq!(raised.len(), 1, "{:?}", s.raised);
    let r = raised[0];
    assert_eq!(r.before, 1e-5, "the zone, wider than the file's 1e-7 mm");
    // The certified bound encloses the gap and is within half the zone of it.
    assert!(r.after >= off && r.after <= off + 1e-5, "{r:?}");
    let v = s.body.vertices().find(|v| v.accuracy().is_some()).unwrap();
    assert!(v.accuracy().unwrap().acc.length().mm() >= off);
    // No edge moved: the lines meet the faces' planes.
    assert!(s.raised.iter().all(|r| r.gap != GapKind::EdgeToFace));
    assert!(!s.notes.iter().any(|n| matches!(n, Note::PastRatio { .. })));
    // The import check takes the raised ball as the vertex's: clean.
    assert!(
        s.findings.list.is_empty() && s.findings.undecided.is_empty(),
        "{:?}",
        s.findings
    );
}

/// PF8526: an uncertainty in a unit of its own whose size cannot be read allows no gap. The cube
/// has a corner 1e-3 mm off its lines. Stating 0.001 in metres, 1 mm, the file allows the gap and
/// nothing is raised. Stating 1 in a unit of no stated size it allows nothing, so the gap is held to
/// the document's zone and raised, and the import says which uncertainty it left out.
#[test]
fn an_uncertainty_in_a_unit_of_no_stated_size_allows_no_gap() {
    let text = scx_p21::write(&cube(BoxStyle {
        off_vertex: Some(1e-3),
        ..Default::default()
    }))
    .unwrap();
    let start = text.find("=UNCERTAINTY_MEASURE_WITH_UNIT(").unwrap();
    let end = start + text[start..].find(';').unwrap() + 1;
    let measure: u64 = text[..start].rsplit_once('#').unwrap().1.parse().unwrap();
    let stating = |value: &str, unit: &str| {
        let with = format!(
            "=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({value}),#9001,'distance_accuracy_value','');\n\
             #9001={unit};"
        );
        parse(&format!("{}{with}{}", &text[..start], &text[end..]))
            .unwrap()
            .exchange
    };
    let zone = Document::default().resolution().zone().mm();
    for (value, unit, allowed) in [
        (
            "0.001",
            "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.))",
            Some(1.0),
        ),
        // In the context's millimetres the 1. would be 1 mm as well.
        (
            "1.",
            "(CONTEXT_DEPENDENT_UNIT('u')LENGTH_UNIT()NAMED_UNIT(*))",
            None,
        ),
        ("1.", "(LENGTH_UNIT()NAMED_UNIT(*))", None),
    ] {
        let ex = stating(value, unit);
        let r = read(&ex, &ReadOptions::default()).unwrap();
        let stated = r.bodies[0].context.uncertainty;
        assert_eq!(
            allowance(Document::default(), stated),
            allowed.unwrap_or(zone),
            "{unit}"
        );
        let ignored = ImportWarning::IgnoredUncertainty {
            representation: r.bodies[0].representation,
            measure,
        };
        let raised: Vec<_> = try_built(&ex).unwrap().raised;
        if let Some(mm) = allowed {
            assert_eq!(stated, Uncertainty::Stated(mm));
            assert_eq!(r.report.warnings, [], "{unit}");
            assert!(raised.is_empty(), "{raised:?}");
        } else {
            assert_eq!(stated, Uncertainty::Absent, "{unit}");
            assert!(
                ignored.to_string().ends_with(&format!(
                    "uncertainty #{measure} is in a unit whose size cannot be read, so it is not used"
                )),
                "{ignored}"
            );
            assert_eq!(r.report.warnings, [ignored], "{unit}");
            let [one] = raised.as_slice() else {
                panic!("{raised:?}");
            };
            assert_eq!((one.gap, one.before), (GapKind::VertexToEdge, zone));
            assert!(one.after >= 1e-3 && one.after <= 1e-3 + zone, "{one:?}");
        }
    }
}

/// A gap past `MAX_ACCURACY_RATIO` zones is still raised (R3), with a note.
#[test]
fn a_raise_past_the_accuracy_ratio_is_made_and_noted() {
    let s = try_built(&cube(BoxStyle {
        off_vertex: Some(0.05),
        ..Default::default()
    }))
    .unwrap();
    assert_eq!(s.raised.len(), 1, "{:?}", s.raised);
    let ratio = s
        .notes
        .iter()
        .find_map(|n| match n {
            Note::PastRatio { ratio, .. } => Some(*ratio),
            _ => None,
        })
        .unwrap();
    assert!((5000.0..5001.0).contains(&ratio), "{ratio}");
    // Under `Scope::Import` a wide accuracy is a recorded fact, not a finding.
    assert!(
        s.findings.list.is_empty() && s.findings.undecided.is_empty(),
        "{:?}",
        s.findings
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

#[test]
fn a_cylinder_has_a_seam_used_twice_by_its_side() {
    let mut w = W::default();
    let c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    // The seam's two uses are in the side face; each circle closes on its one vertex.
    let seam = s.edges.iter().find(|&&(e, _)| e == c.seam).unwrap().1;
    let seam = s.body.edge(seam).unwrap();
    let faces: Vec<_> = seam.uses().map(|u| u.face().id()).collect();
    assert_eq!(faces.len(), 2);
    assert_eq!(faces[0], faces[1]);
    near(vol(&s), PI * 25.0 * 10.0);
}

#[test]
fn a_ball_bounded_by_its_seam_alone() {
    for same_sense in [true, false] {
        let mut w = W::default();
        let (n, south) = ([0.0, 0.0, 5.0], [0.0, 0.0, -5.0]);
        let (vn, vs) = (w.vertex(n), w.vertex(south));
        // The meridian through +x: angle 0 at the north pole, pi at the south.
        let axis = if same_sense {
            [0.0, 1.0, 0.0]
        } else {
            [0.0, -1.0, 0.0]
        };
        let k = w.circle([0.0; 3], axis, [0.0, 0.0, 1.0], 5.0);
        let e = w.add(format!("EDGE_CURVE('',#{vn},#{vs},#{k},{})", b(same_sense)));
        let (o1, o2) = (w.oe(e, true), w.oe(e, false));
        let bound = w.bound(&[o1, o2], true, true);
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"));
        let face = w.face(&[bound], sphere, true);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
        let s =
            try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("same_sense {same_sense}: {e}"));
        // One face, the meridian and the two vertices of the file; the writer's collapsed
        // edges at the poles are the only other edges.
        let [regions, shells, faces, _, vertices] = counts(&s);
        assert_eq!(
            [regions, shells, faces, vertices],
            [2, 2, 1, 2],
            "{same_sense}"
        );
        assert_eq!(s.edges.len(), 1);
        near(vol(&s), 4.0 / 3.0 * PI * 125.0);
    }
}

/// A whole torus is one face whose loop runs round both seams, the equator and a meridian,
/// from their one shared vertex.
#[test]
fn a_torus_is_one_face_bounded_by_its_two_seams() {
    let mut w = W::default();
    let v = w.vertex([12.0, 0.0, 0.0]);
    // The outer equator: u from 0 at v = 0. The meridian at u = 0: v from 0, up first.
    let equator = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 12.0);
    let meridian = w.circle([10.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{equator},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{meridian},.T.)"));
    // Counter-clockwise in (u, v): about the outward normal.
    let ring = [
        w.oe(eu, true),
        w.oe(ev, true),
        w.oe(eu, false),
        w.oe(ev, false),
    ];
    let bound = w.bound(&ring, true, true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},10.,2.)"));
    let face = w.face(&[bound], torus, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    near(vol(&s), 2.0 * PI * PI * 10.0 * 4.0);
}

/// The cone from its apex at z = 10 widening to radius 5 at z = 0, and its base disk: its
/// side has a seam to the apex, or, given `point`, no seam and a `VERTEX_LOOP` there.
fn cone_with(w: &mut W, point: Option<V>) -> u64 {
    let (p, top) = ([5.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    let (v, apex) = (w.vertex(p), w.vertex(top));
    let k = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let e = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
    let a = w.axis([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let cone = w.add(format!(
        "CONICAL_SURFACE('',#{a},5.,{})",
        real(fmath::atan(0.5))
    ));
    let side = if let Some(q) = point {
        let o = w.oe(e, true);
        let outer = w.bound(&[o], true, true);
        let at = if q == top { apex } else { w.vertex(q) };
        let vl = w.add(format!("VERTEX_LOOP('',#{at})"));
        let point = w.add(format!("FACE_BOUND('',#{vl},.T.)"));
        w.face(&[outer, point], cone, true)
    } else {
        let seam = w.line_edge((v, p), (apex, top), true);
        let uses = [w.oe(e, true), w.oe(seam, true), w.oe(seam, false)];
        let outer = w.bound(&uses, true, true);
        w.face(&[outer], cone, true)
    };
    let o = w.oe(e, false);
    let base_bound = w.bound(&[o], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let base = w.face(&[base_bound], plane, false);
    let shell = closed_shell(w, &[side, base]);
    w.add(format!("MANIFOLD_SOLID_BREP('cone',#{shell})"))
}

#[test]
fn a_cone_with_its_seam_to_the_apex_is_a_third_of_its_cylinder() {
    let mut w = W::default();
    let solid = cone_with(&mut w, None);
    let s = built(&w.file(&[solid]));
    let [regions, shells, faces, _, vertices] = counts(&s);
    assert_eq!([regions, shells, faces, vertices], [2, 2, 2, 2]);
    assert_eq!(s.edges.len(), 2);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    near(vol(&s), PI * 25.0 * 10.0 / 3.0);
}

/// A cone whose side is its base circle and a `VERTEX_LOOP` at the apex, with no seam (ISO
/// 10303-42 allows the point bound): the read adds the seam from the circle's vertex to the
/// apex vertex the loop names, and the solid is a third of its cylinder, `pi r^2 h / 3`.
#[test]
fn a_cone_reaching_its_apex_through_a_vertex_loop_is_a_third_of_its_cylinder() {
    let mut w = W::default();
    let solid = cone_with(&mut w, Some([0.0, 0.0, 10.0]));
    let s = built(&w.file(&[solid]));
    let [regions, shells, faces, _, vertices] = counts(&s);
    assert_eq!([regions, shells, faces, vertices], [2, 2, 2, 2]);
    // The file's one edge; the seam is the read's, not listed as a file edge.
    assert_eq!(s.edges.len(), 1);
    assert_eq!(s.vertices.len(), 2);
    near(vol(&s), PI * 25.0 * 10.0 / 3.0);
}

/// The solid inside the cone of apex (0, 0, -2) opening up z at 45 degrees, up to its lid of
/// radius 5 at z = 3: from a floor of radius 2 at z = 0, or, with `tip`, from the apex. Its side
/// is on a cone written by `(origin z, axis z, radius, semi-angle)`, or, with `moved`, on a
/// `SURFACE_REPLICA` of that cone 7 mm lower, moved up.
fn cone_stated(tip: bool, moved: bool, stated: (f64, f64, f64, f64)) -> Exchange {
    let replicas: &[(f64, bool)] = if moved { &[(1.0, false)] } else { &[] };
    cone_replicated(tip, replicas, stated, 1e-7)
}

/// [`cone_stated`] with its side on `SURFACE_REPLICA`s in one another, the outermost first:
/// each `scale` times as large as its parent, mirrored in x with `mirror`, and moved up by 7.
/// The cone is written where they take it to the side's. The file states `accuracy`.
fn cone_replicated(
    tip: bool,
    replicas: &[(f64, bool)],
    (z, up, radius, angle): (f64, f64, f64, f64),
    accuracy: f64,
) -> Exchange {
    let mut w = W::default();
    let (x, k) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let low = if tip {
        [0.0, 0.0, -2.0]
    } else {
        [2.0, 0.0, 0.0]
    };
    let high = [5.0, 0.0, 3.0];
    let (vl, vh) = (w.vertex(low), w.vertex(high));
    let c = w.circle([0.0, 0.0, 3.0], k, x, 5.0);
    let rim = w.add(format!("EDGE_CURVE('',#{vh},#{vh},#{c},.T.)"));
    let seam = w.line_edge((vl, low), (vh, high), true);
    let (mut faces, mut around) = (Vec::new(), Vec::new());
    if !tip {
        let c = w.circle([0.0; 3], k, x, 2.0);
        let foot = w.add(format!("EDGE_CURVE('',#{vl},#{vl},#{c},.T.)"));
        around.push(w.oe(foot, true));
        let o = w.oe(foot, false);
        let bound = w.bound(&[o], true, true);
        let floor = w.plane([0.0; 3], [0.0, 0.0, -1.0], x);
        faces.push(w.face(&[bound], floor, true));
    }
    around.extend([w.oe(seam, true), w.oe(rim, false), w.oe(seam, false)]);
    let bound = w.bound(&around, true, true);
    let (z, radius) = replicas.iter().fold((z, radius), |(z, r), (scale, _)| {
        ((z - 7.0) / scale, r / scale)
    });
    let a = w.axis([0.0, 0.0, z], [0.0, 0.0, up], x);
    let mut cone = w.add(format!(
        "CONICAL_SURFACE('',#{a},{},{})",
        real(radius),
        real(angle)
    ));
    let mut outward = true;
    for &(scale, mirror) in replicas.iter().rev() {
        let axes = [Some([-1.0, 0.0, 0.0]), Some([0.0, 1.0, 0.0]), Some(k)];
        let axes = if mirror { axes } else { [None; 3] };
        let op = operator(&mut w, axes, [0.0, 0.0, 7.0], Some(scale));
        cone = w.add(format!("SURFACE_REPLICA('',#{cone},#{op})"));
        // A mirrored cone's own normal points into it.
        outward ^= mirror;
    }
    faces.push(w.face(&[bound], cone, outward));
    let o = w.oe(rim, true);
    let bound = w.bound(&[o], true, true);
    let lid = w.plane([0.0, 0.0, 3.0], k, x);
    faces.push(w.face(&[bound], lid, true));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cone',#{shell})"));
    w.file_in(&[solid], accuracy, false)
}

/// A `CONICAL_SURFACE` is both nappes, and a file may place it so that the face is on the one
/// past its apex, where the written radius is negative (#2692). Each way to write the one cone,
/// also as a replica, reads as the same solid: from the floor
/// `pi h (R^2 + R r + r^2) / 3 = 39 pi`, from the apex `pi R^2 5 / 3 = 125 pi / 3`.
#[test]
fn a_cone_written_from_past_its_apex_reads_as_the_same_solid() {
    let a = PI / 4.0;
    for (tip, moved) in [(false, false), (true, false), (false, true), (true, true)] {
        let want = if tip { 125.0 * PI / 3.0 } else { 39.0 * PI };
        for stated in [
            // From the face's side.
            (0.0, 1.0, 2.0, a),
            (0.0, -1.0, 2.0, -a),
            // From past the apex.
            (-6.0, -1.0, 4.0, a),
            (-6.0, 1.0, 4.0, -a),
            // From the apex itself, its axis into the face and away from it.
            (-2.0, 1.0, 0.0, a),
            (-2.0, -1.0, 0.0, a),
        ] {
            let s = built(&cone_stated(tip, moved, stated));
            assert_eq!(s.findings.class, Class::Solid, "{tip} {moved} {stated:?}");
            assert_eq!(
                counts(&s)[2],
                if tip { 2 } else { 3 },
                "{tip} {moved} {stated:?}"
            );
            assert_eq!(cones_and_cylinders(&s), [1, 0], "{tip} {moved} {stated:?}");
            assert!(
                s.notes.is_empty(),
                "{tip} {moved} {stated:?}: {:?}",
                s.notes
            );
            near(vol(&s), want);
        }
    }
}

/// 0.8.0 refused the solid of a cone written from past its apex, and as surfaces gave its floor and lid
/// alone: they had the numbers 0 and 1, and by its rule still have, the cone after them. A cone
/// written from the face's side was read, and its number is its place.
#[test]
fn a_cone_written_from_past_its_apex_leaves_the_numbers_of_0_8() {
    let a = PI / 4.0;
    let opts = ReadOptions::default().numbering_by(Numbering::V0_8);
    for tip in [false, true] {
        for (stated, was_read) in [
            ((0.0, 1.0, 2.0, a), true),
            ((0.0, -1.0, 2.0, -a), true),
            ((-6.0, -1.0, 4.0, a), false),
            ((-6.0, 1.0, 4.0, -a), false),
        ] {
            for moved in [false, true] {
                let ex = cone_stated(tip, moved, stated);
                let r = read(&ex, &opts).unwrap();
                let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let b = build(&ex, &r.bodies[0], &mut cx).unwrap();
                let want: &[usize] = match (tip, was_read) {
                    (false, true) => &[0, 1, 2],
                    (false, false) => &[0, 2, 1],
                    (true, true) => &[0, 1],
                    (true, false) => &[1, 0],
                };
                assert_eq!(b.face_numbers(), want, "{tip} {moved} {stated:?}");
                let ids: Vec<_> = b.body.faces().map(scx_brep::Face::id).collect();
                // The cone's number is none of 0.8.0's where that refused it.
                let had = ids.len() - usize::from(!was_read);
                for (&id, &n) in ids.iter().zip(want) {
                    let of = if n < had {
                        OldFace::Face(id)
                    } else {
                        OldFace::None
                    };
                    assert_eq!(b.face_of_0_8(n), Some(of));
                }
            }
        }
    }
}

/// The cones of [`a_cone_written_from_past_its_apex_reads_as_the_same_solid`] on replicas that
/// scale, in a file accurate to 0.001: what is past the apex is told in the file's units. In
/// the parent's, on a replica 4096 times as large, the widest corner is only 0.00086 past it,
/// and 3.5 in the file. Small and large, mirrored, nested, and nested with scales that cancel.
#[test]
fn a_cone_written_from_past_its_apex_reads_the_same_on_a_replica_of_any_scale() {
    let a = PI / 4.0;
    let mut nests: Vec<Vec<(f64, bool)>> = Vec::new();
    for scale in [1.0 / 4096.0, 0.125, 1.0, 2.0, 1024.0, 4096.0, 65536.0] {
        nests.extend([vec![(scale, false)], vec![(scale, true)]]);
    }
    for (outer, inner) in [
        (64.0, 64.0),
        (1024.0, 64.0),
        (4096.0, 1.0 / 4096.0),
        (1.0 / 4096.0, 4096.0),
    ] {
        nests.extend([
            vec![(outer, false), (inner, false)],
            vec![(outer, true), (inner, false)],
            vec![(outer, true), (inner, true)],
        ]);
    }
    let mut wrong = Vec::new();
    for replicas in &nests {
        for tip in [false, true] {
            let (want, sides) = if tip {
                (125.0 * PI / 3.0, 2)
            } else {
                (39.0 * PI, 3)
            };
            for stated in [
                // From the face's side.
                (0.0, 1.0, 2.0, a),
                (0.0, -1.0, 2.0, -a),
                // From past the apex.
                (-6.0, -1.0, 4.0, a),
                (-6.0, 1.0, 4.0, -a),
            ] {
                let right =
                    try_built(&cone_replicated(tip, replicas, stated, 1e-3)).is_ok_and(|s| {
                        s.findings.class == Class::Solid
                            && s.findings.list.is_empty()
                            && s.findings.undecided.is_empty()
                            && s.notes.is_empty()
                            && counts(&s)[2] == sides
                            && cones_and_cylinders(&s) == [1, 0]
                            && (vol(&s) - want).abs() < 1e-7 * want
                    });
                if !right {
                    wrong.push((replicas, tip, stated));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:?}", wrong.len());
}

/// A shape of [`coned`] on the cone of apex (0, 0, -2) opening up z at 45 degrees.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Coned {
    /// The solid in the cone from z = 0 to 3.
    Plug,
    /// What that plug leaves of the cylinder of radius 6: the cone is a hole's wall.
    Hole,
    /// The solid in the cone from the apex to z = 3, and its image through the apex, both on the
    /// one `CONICAL_SURFACE`.
    Pair,
}

/// The solids of `shape`, tilted and off the origin, in inches with `inch`; the cone is written by
/// `(origin z, axis z, radius)` at 45 degrees.
fn coned(shape: Coned, inch: bool, (from, up, written): (f64, f64, f64)) -> Exchange {
    // An orthonormal frame with no axis along the file's.
    let axes = [
        [2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0],
        [2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0],
        [-1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
    ];
    let turn = |p: V| [0, 1, 2].map(|k| (0..3).map(|i| p[i] * axes[i][k]).sum::<f64>());
    let put = |p: V| {
        let q = turn(p);
        [q[0] + 11.0, q[1] - 7.0, q[2] + 5.0]
    };
    let (x, k) = (turn([1.0, 0.0, 0.0]), turn([0.0, 0.0, 1.0]));
    let mut w = W::default();
    let a = w.axis(put([0.0, 0.0, from]), turn([0.0, 0.0, up]), x);
    let cone = w.add(format!(
        "CONICAL_SURFACE('',#{a},{},{})",
        real(written),
        real(PI / 4.0)
    ));
    // The circle of radius `r` at `z`: its vertex, that one's place, and its edge.
    let ring = |w: &mut W, r: f64, z: f64| {
        let p = put([r, 0.0, z]);
        let v = w.vertex(p);
        let towards = if r < 0.0 { neg(x) } else { x };
        let c = w.circle(put([0.0, 0.0, z]), k, towards, r.abs());
        (v, p, w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)")))
    };
    let solid = |w: &mut W, faces: &[u64]| {
        let shell = closed_shell(w, faces);
        w.add(format!("MANIFOLD_SOLID_BREP('cone',#{shell})"))
    };
    if shape == Coned::Pair {
        let p = put([0.0, 0.0, -2.0]);
        let mut solids = Vec::new();
        for (r, z) in [(5.0, 3.0), (-5.0, -7.0)] {
            let tip = w.vertex(p);
            let (v, at, rim) = ring(&mut w, r, z);
            let seam = w.line_edge((tip, p), (v, at), true);
            let above = z > 0.0;
            let around = [w.oe(seam, true), w.oe(rim, !above), w.oe(seam, false)];
            let bound = w.bound(&around, true, true);
            // The written normal is out of the cone on the side of the positive radius and, by its
            // formula, out of it on the other too.
            let side = w.face(&[bound], cone, true);
            let o = w.oe(rim, above);
            let bound = w.bound(&[o], true, true);
            let out = if above { k } else { neg(k) };
            let lid = w.plane(put([0.0, 0.0, z]), out, x);
            let lid = w.face(&[bound], lid, true);
            solids.push(solid(&mut w, &[side, lid]));
        }
        return w.file_in(&solids, 1e-7, inch);
    }
    let hole = shape == Coned::Hole;
    let (low, high) = (ring(&mut w, 2.0, 0.0), ring(&mut w, 5.0, 3.0));
    // The wall between two rings, facing away from the axis or towards it.
    let wall = |w: &mut W, low: (u64, V, u64), high: (u64, V, u64), surface: u64, out: bool| {
        let seam = w.line_edge((low.0, low.1), (high.0, high.1), true);
        let around = if out {
            [(low.2, true), (seam, true), (high.2, false), (seam, false)]
        } else {
            [(seam, true), (high.2, true), (seam, false), (low.2, false)]
        };
        let around = around.map(|(e, forward)| w.oe(e, forward));
        let bound = w.bound(&around, true, true);
        w.face(&[bound], surface, out)
    };
    let mut faces = vec![wall(&mut w, low, high, cone, !hole)];
    let mut ends = [(0.0, vec![(low.2, hole)]), (3.0, vec![(high.2, !hole)])];
    if hole {
        let (under, over) = (ring(&mut w, 6.0, 0.0), ring(&mut w, 6.0, 3.0));
        let a = w.axis(put([0.0; 3]), k, x);
        let around = w.add(format!("CYLINDRICAL_SURFACE('',#{a},6.)"));
        faces.push(wall(&mut w, under, over, around, true));
        ends[0].1.insert(0, (under.2, false));
        ends[1].1.insert(0, (over.2, true));
    }
    for (z, rims) in ends {
        let out = if z > 0.0 { k } else { neg(k) };
        let mut bounds = Vec::new();
        for (n, (rim, forward)) in rims.into_iter().enumerate() {
            let o = w.oe(rim, forward);
            bounds.push(w.bound(&[o], n == 0, true));
        }
        let end = w.plane(put([0.0, 0.0, z]), out, x);
        faces.push(w.face(&bounds, end, true));
    }
    let solid = solid(&mut w, &faces);
    w.file_in(&[solid], 1e-7, inch)
}

/// [`a_cone_written_from_past_its_apex_reads_as_the_same_solid`] tilted, in mm and in inches, for
/// the wall of a plug, for that of a hole, whose face is against the surface's normal, and for two
/// solids on the two sides of one written cone. Volumes by hand: `39 pi`, `(108 - 39) pi`, and
/// `125 pi / 3` each.
#[test]
fn a_cone_written_from_past_its_apex_bounds_plugs_holes_and_both_its_sides() {
    let near_or_far = [
        (0.0, 1.0, 2.0),
        (-4.0, -1.0, 2.0),
        (-6.0, -1.0, 4.0),
        (3.0, 1.0, 5.0),
    ];
    for shape in [Coned::Plug, Coned::Hole, Coned::Pair] {
        for inch in [false, true] {
            for stated in near_or_far {
                let ex = coned(shape, inch, stated);
                let mm3 = if inch { 25.4 * 25.4 * 25.4 } else { 1.0 };
                let (want, faces, bodies) = match shape {
                    Coned::Plug => (39.0 * PI, 3, 1),
                    Coned::Hole => (69.0 * PI, 4, 1),
                    Coned::Pair => (125.0 * PI / 3.0, 2, 2),
                };
                let doc = Document::default();
                let (settings, stop) = (Settings::new(), Stop::new());
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let r = read(&ex, &ReadOptions::default()).unwrap();
                assert_eq!(r.bodies.len(), bodies);
                for body in &r.bodies {
                    let what = format!("{shape:?} {inch} {stated:?}");
                    let s = build(&ex, body, &mut cx).unwrap_or_else(|e| panic!("{what}: {e}"));
                    let found = &s.findings;
                    assert_eq!(found.class, Class::Solid, "{what}");
                    assert!(
                        found.list.is_empty() && found.undecided.is_empty(),
                        "{what}"
                    );
                    assert!(s.notes.is_empty(), "{what}: {:?}", s.notes);
                    assert_eq!(counts(&s)[2], faces, "{what}");
                    near(vol(&s) / mm3, want);
                }
            }
        }
    }
}

/// One face between a circle on each side of the apex is no face of a cone, which is two there:
/// it is refused whichever side the cone is written from, and never built as one of the two.
#[test]
fn a_face_across_the_apex_of_a_cone_is_refused() {
    for (z, up, radius) in [(0.0, 1.0, 2.0), (-6.0, -1.0, 4.0)] {
        let mut w = W::default();
        let (x, k) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let ends = [[-3.0, 0.0, -5.0], [5.0, 0.0, 3.0]];
        let v = ends.map(|p| w.vertex(p));
        let rims = [0, 1].map(|n: usize| {
            let [r, _, z] = ends[n];
            let c = w.circle([0.0, 0.0, z], k, [r.signum(), 0.0, 0.0], r.abs());
            w.add(format!("EDGE_CURVE('',#{0},#{0},#{c},.T.)", v[n]))
        });
        let seam = w.line_edge((v[0], ends[0]), (v[1], ends[1]), true);
        let around = [
            (rims[0], true),
            (seam, true),
            (rims[1], false),
            (seam, false),
        ];
        let around = around.map(|(e, forward)| w.oe(e, forward));
        let bound = w.bound(&around, true, true);
        let a = w.axis([0.0, 0.0, z], [0.0, 0.0, up], x);
        let cone = w.add(format!(
            "CONICAL_SURFACE('',#{a},{},{})",
            real(radius),
            real(PI / 4.0)
        ));
        let mut faces = vec![w.face(&[bound], cone, true)];
        for (n, out) in [(0, neg(k)), (1, k)] {
            let o = w.oe(rims[n], n == 1);
            let bound = w.bound(&[o], true, true);
            let end = w.plane([0.0, 0.0, ends[n][2]], out, x);
            faces.push(w.face(&[bound], end, true));
        }
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('both',#{shell})"));
        let made = try_built(&w.file(&[solid]));
        assert!(made.is_err(), "{z} {up} {radius}");
    }
}

/// A `VERTEX_LOOP` at a point of the cone that is not its apex takes nothing from the cone (row
/// PF8777), and the seam keeps clear of it: the point is on the ruling at the circle's vertex.
#[test]
fn a_vertex_loop_off_the_apex_takes_nothing_from_the_cone() {
    let mut w = W::default();
    let solid = cone_with(&mut w, Some([2.5, 0.0, 5.0]));
    let s = built(&w.file(&[solid]));
    near(vol(&s), PI * 25.0 * 10.0 / 3.0);
}

fn plate(marked: bool) -> Exchange {
    let mut w = W::default();
    let c = cylinder(&mut w, [10.0, 10.0], 3.0, [0.0, 5.0]);
    let mut inner = |w: &mut W, up: f64| {
        // About the face's outward normal the hole runs clockwise.
        let oe = if up > 0.0 {
            w.oe(c.circles[1], false)
        } else {
            w.oe(c.circles[0], true)
        };
        vec![w.bound(&[oe], false, true)]
    };
    let mut faces = box_faces(
        &mut w,
        [0.0; 3],
        [20.0, 20.0, 5.0],
        BoxStyle::default(),
        &mut inner,
    );
    if !marked {
        w.s = w.s.replace("FACE_OUTER_BOUND", "FACE_BOUND");
        // The hole first.
        let mut lines: Vec<String> = w.s.lines().map(str::to_string).collect();
        for l in &mut lines {
            if l.contains("ADVANCED_FACE") && l.matches('#').count() == 4 {
                let (head, rest) = l.split_once("',(").unwrap();
                let (bounds, tail) = rest.split_once(')').unwrap();
                let parts: Vec<&str> = bounds.split(',').rev().collect();
                *l = format!("{head}',({}){tail}", parts.join(","));
            }
        }
        w.s = lines.join("\n") + "\n";
    }
    faces.push(side(&mut w, &c, false));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
    w.file(&[solid])
}

#[test]
fn a_plate_with_a_through_hole() {
    for marked in [true, false] {
        let s = built(&plate(marked));
        assert_eq!(counts(&s), [2, 2, 7, 15, 10], "marked {marked}");
        let holed = s.body.faces().filter(|f| f.loops().len() == 2).count();
        assert_eq!(holed, 2);
        near(vol(&s), 20.0 * 20.0 * 5.0 - PI * 9.0 * 5.0);
    }
}

#[test]
fn a_solid_with_a_void() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let style = BoxStyle {
        flip_faces: true,
        ..Default::default()
    };
    let inner = box_faces(&mut w, [4.0; 3], [6.0; 3], style, none);
    let inner = closed_shell(&mut w, &inner);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [3, 4, 12, 24, 16]);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    near(vol(&s), 1000.0 - 8.0);
}

/// A void written with its faces pointing into the cavity and no `ORIENTED_CLOSED_SHELL`:
/// the certified volume sign turns it, and says so.
#[test]
fn a_void_written_inside_out_is_turned_by_its_volume_sign() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let inner = box_faces(&mut w, [4.0; 3], [6.0; 3], BoxStyle::default(), none);
    let inner = closed_shell(&mut w, &inner);
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{inner}))"));
    let s = built(&w.file(&[solid]));
    assert_eq!(s.notes, vec![Note::TurnedShell { shell: inner }]);
    near(vol(&s), 1000.0 - 8.0);
    assert!(s.body.sides_hold());
    saves(&s);
}

/// The pin's `a_solid_with_five_voids_is_oriented_without_an_enclosure` (#31145): a six-shell
/// solid, as a user's part with five voids is, the outer shell out and every void into its
/// cavity. It reads as one solid with every shell as written, nothing turned, and the
/// solid's volume (which `volume` refuses for a shell set inside out) is the block's less the
/// five unit cubes. The pin's count of certified enclosures (none here) is its own
/// instrumentation: scx decides a shell's side by its certified volume sign, without that
/// counter.
#[test]
fn a_solid_with_five_voids_reads_as_written() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let mut voids = Vec::new();
    for x in [1.5, 3.25, 5.0, 6.75, 8.5] {
        let style = BoxStyle {
            flip_faces: true,
            ..Default::default()
        };
        let inner = box_faces(
            &mut w,
            [x - 0.5, 4.5, 4.5],
            [x + 0.5, 5.5, 5.5],
            style,
            none,
        );
        let inner = closed_shell(&mut w, &inner);
        voids.push(w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)")));
    }
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},({}))", list(&voids)));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [7, 12, 36, 72, 48]);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    near(vol(&s), 1000.0 - 5.0);
}

/// The pin's `a_void_written_facing_out_is_turned_by_the_certified_check` (#31145): a void
/// written facing out, as the outer shell faces, and no `ORIENTED_CLOSED_SHELL`, is turned into
/// the cavity, and the read says so (scx's `a_void_written_inside_out_is_turned_by_its_volume_sign`
/// is the same file).
///
/// The pin's `a_parity_repaired_solid_with_a_void_certifies_every_shell`: the outer shell lists
/// one face against its neighbours (an `ORIENTED_FACE` .F.); the face is turned to agree with
/// them and the void stays the cavity, so the volume is the block's less the void's.
#[test]
fn a_solid_with_a_void_and_an_outer_face_listed_against_its_neighbours_reads_whole() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let against = w.add(format!("ORIENTED_FACE('',*,#{},.F.)", outer[0]));
    let mut listed = vec![against];
    listed.extend(outer.iter().copied().skip(1));
    let outer = closed_shell(&mut w, &listed);
    let style = BoxStyle {
        flip_faces: true,
        ..Default::default()
    };
    let inner = box_faces(&mut w, [4.0; 3], [6.0; 3], style, none);
    let inner = closed_shell(&mut w, &inner);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [3, 4, 12, 24, 16]);
    near(vol(&s), 1000.0 - 8.0);
}

#[test]
fn a_surface_model_of_open_shells_is_a_sheet() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let mut faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
    faces.pop();
    let open = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let single = box_faces(&mut w, [5.0; 3], [6.0; 3], BoxStyle::default(), none);
    let one = w.add(format!("OPEN_SHELL('',(#{}))", single[0]));
    let model = w.add(format!(
        "SHELL_BASED_SURFACE_MODEL('sheet',(#{open},#{one}))"
    ));
    let s = built(&w.file(&[model]));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    assert_eq!(s.findings.class, Class::Sheet);
    assert_eq!(counts(&s)[2..], [6, 12 + 4, 8 + 4]);
    let once = s.body.edges().filter(|e| e.uses().count() == 1).count();
    assert_eq!(once, 4 + 4);
    near(sheet_area(&s), 6.0);
}

/// A plane face bounded by a conic arc from t = -1.5 to 1.5 and its chord: the area is the
/// segment's closed form, for the parabola `(t^2 / 2, t)` and the hyperbola `(cosh t, sinh t)`.
#[test]
fn parabola_and_hyperbola_edges_bound_faces() {
    let u: f64 = 1.5;
    for (kind, want) in [
        // 2 * integral over [0, u] of (u^2 / 2 - y^2 / 2).
        (
            "PARABOLA('',#{a},0.5)",
            2.0 * (fmath::powi(u, 3) / 2.0 - fmath::powi(u, 3) / 6.0),
        ),
        // The triangle to the origin less the hyperbolic sector.
        (
            "HYPERBOLA('',#{a},1.,1.)",
            fmath::cosh(u) * fmath::sinh(u) - u,
        ),
    ] {
        let mut w = W::default();
        let at = |t: f64| {
            if kind.starts_with("PARABOLA") {
                [0.5 * t * t, t, 0.0]
            } else {
                [fmath::cosh(t), fmath::sinh(t), 0.0]
            }
        };
        let (p1, p2) = (at(-u), at(u));
        let (v1, v2) = (w.vertex(p1), w.vertex(p2));
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let conic = w.add(kind.replace("{a}", &a.to_string()));
        let e1 = w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{conic},.T.)"));
        let e2 = w.line_edge((v2, p2), (v1, p1), true);
        let (o1, o2) = (w.oe(e1, true), w.oe(e2, true));
        let bound = w.bound(&[o1, o2], true, true);
        let plane = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let face = w.face(&[bound], plane, true);
        let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let s = built(&w.file(&[model]));
        assert_eq!(counts(&s), [1, 1, 1, 2, 2], "{kind}");
        near(sheet_area(&s), want);
    }
}

#[test]
fn an_inch_file_is_built_in_millimetres() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [1.0, 2.0, 3.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    let s = built(&w.file_in(&[solid], 1e-7, true));
    near(vol(&s), 6.0 * fmath::powi(25.4, 3));
}

#[test]
fn building_twice_gives_the_same_body() {
    let ex = plate(true);
    let (a, b) = (built(&ex), built(&ex));
    assert_eq!(format!("{:?}", a.body), format!("{:?}", b.body));
    assert_eq!(
        (&a.faces, &a.edges, &a.vertices),
        (&b.faces, &b.edges, &b.vertices)
    );
    assert_eq!(vol(&a).to_bits(), vol(&b).to_bits());
}

/// A unit square sheet whose edge from (1, 0) to (1, 1) is the degree-1 B-spline of those two
/// points over `[0, 20]`, rational with `weights` where given (SolidCraft's USD fuzz case
/// as a STEP edge, PF1781, PF1802); the square and that edge's entity.
fn square_with_a_spline_edge(weights: Option<[f64; 2]>) -> (Exchange, u64) {
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let vs: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let (c0, c1) = (w.pt(p[1]), w.pt(p[2]));
    let spline = w.add(match weights {
        None => format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,(#{c0},#{c1}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,20.),.UNSPECIFIED.)"
        ),
        Some([a, b]) => format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(1,(#{c0},#{c1}),.UNSPECIFIED.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((2,2),(0.,20.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({},{}))\
             REPRESENTATION_ITEM(''))",
            real(a),
            real(b)
        ),
    });
    let (v1, v2) = (vs[1].0, vs[2].0);
    let edges = [
        w.line_edge(vs[0], vs[1], true),
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{spline},.T.)")),
        w.line_edge(vs[2], vs[3], true),
        w.line_edge(vs[3], vs[0], true),
    ];
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    (w.file(&[model]), edges[1])
}

/// A two-point degree-1 B-spline edge is its straight segment for any positive weights
/// (PF1802, as scx-cadir reads it since PF1781): the unit square is built, its area 1, the
/// edge the line from (1, 0) to (1, 1), meeting them at the spline's end parameters, with no
/// weights, equal ones, 3 and 1, 1e8 and 1, or 1 and 1e-20 (a weight of 1e20 is past the
/// reader's number range, `scx_p21::part42::read::MAX_COORD`, and refused there; on main the edge
/// was the written spline).
#[test]
fn a_two_point_degree_one_spline_edge_is_its_segment_whatever_the_weights() {
    for weights in [
        None,
        Some([1.0, 1.0]),
        Some([3.0, 1.0]),
        Some([1e8, 1.0]),
        Some([1.0, 1e-20]),
    ] {
        let (ex, entity) = square_with_a_spline_edge(weights);
        let b = built(&ex);
        assert_eq!(counts(&b)[2..], [1, 4, 4], "{weights:?}");
        near(sheet_area(&b), 1.0);
        assert!(b.raised.is_empty(), "{weights:?}: {:?}", b.raised);
        let e = b.edges.iter().find(|&&(ec, _)| ec == entity).unwrap().1;
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = b.body.edge(e).unwrap().shape()
        else {
            panic!("{weights:?}: {:?}", b.body.edge(e).unwrap().shape())
        };
        for (t, at) in [(0.0, [1.0, 0.0, 0.0]), (20.0, [1.0, 1.0, 0.0])] {
            let off = (l.point(t) - Point3::new(at[0], at[1], at[2])).length();
            assert!(off <= 1e-15, "{weights:?}: {off} off at {t}");
        }
    }
}

/// The unit square of [`square_with_a_spline_edge`] with that edge the rational quadratic
/// through (1, 0), (1, 0.5), (1, 1) over `[0, 20]` with `weights`; the square and the edge.
fn square_with_a_quadratic_edge(weights: [f64; 3]) -> (Exchange, u64) {
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let vs: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let (c0, c1, c2) = (w.pt(p[1]), w.pt([1.0, 0.5, 0.0]), w.pt(p[2]));
    let spline = w.add(format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#{c0},#{c1},#{c2}),.UNSPECIFIED.,.F.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,20.),.UNSPECIFIED.)CURVE()\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({},{},{}))\
         REPRESENTATION_ITEM(''))",
        real(weights[0]),
        real(weights[1]),
        real(weights[2])
    ));
    let (v1, v2) = (vs[1].0, vs[2].0);
    let edges = [
        w.line_edge(vs[0], vs[1], true),
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{spline},.T.)")),
        w.line_edge(vs[2], vs[3], true),
        w.line_edge(vs[3], vs[0], true),
    ];
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    (w.file(&[model]), edges[1])
}

/// A rational edge whose weight function has a zero within a double's step of its domain is
/// refused at once, typed (PF1803): weights `[1e-8, 1e8, 1e-8]` (ratio 1e16, the numbers
/// within the reader's range) put a zero `1e-15` past `u = 20`, where doubles are `3.6e-15`
/// apart, so no enclosure of the edge can settle. At ratio `1e15` (`[1e-7, 1e8, 1e-7]`) the
/// zero is `1e-14` away and the square builds, its area 1.
#[test]
fn a_rational_edge_with_a_weight_zero_by_its_domain_is_refused() {
    let (ex, _) = square_with_a_quadratic_edge([1e-8, 1e8, 1e-8]);
    let e = try_built(&ex).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Geometry {
                cause: GeomCause::Curve(CurveError::Nurbs(NurbsError::WeightZeroNearDomain {
                    at: 20.0,
                    ..
                })),
                ..
            }
        ),
        "{e:?}"
    );
    let (ex, _) = square_with_a_quadratic_edge([1e-7, 1e8, 1e-7]);
    let b = built(&ex);
    assert_eq!(counts(&b)[2..], [1, 4, 4]);
    near(sheet_area(&b), 1.0);
}

/// The same square with a 1e-3 mm peak in its spline edge, off the plane over 0.26 to 0.34
/// of its length: between two of `pcurve_of`'s samples (every eighth), so the edge still has
/// its exact pcurve and the body is built. What the import proves of the edge is its gap to
/// the faces that use it, which says nothing of where their surfaces cross (row PF816).
#[test]
fn an_edge_off_its_face_claims_the_surfaces_not_their_intersection() {
    let off = 1e-3;
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let vs: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let net: Vec<u64> = [(0.0, 0.0), (0.26, 0.0), (0.3, off), (0.34, 0.0), (1.0, 0.0)]
        .iter()
        .map(|&(y, z)| w.pt([1.0, y, z]))
        .collect();
    let spline = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,1,1,1,2),(0.,0.26,0.3,0.34,1.),.UNSPECIFIED.)",
        list(&net)
    ));
    let (v1, v2) = (vs[1].0, vs[2].0);
    let edges = [
        w.line_edge(vs[0], vs[1], true),
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{spline},.T.)")),
        w.line_edge(vs[2], vs[3], true),
        w.line_edge(vs[3], vs[0], true),
    ];
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let s = try_built(&w.file(&[model])).unwrap();
    let peaked = s.edges.iter().find(|&&(e, _)| e == edges[1]).unwrap().1;
    let recorded: Vec<_> = s.body.edges().filter(|e| e.accuracy().is_some()).collect();
    assert_eq!(recorded.len(), 1);
    assert_eq!(recorded[0].id(), peaked);
    let Basis::Certified(cert) = &recorded[0].accuracy().unwrap().basis else {
        panic!("{:?}", recorded[0].accuracy())
    };
    assert_eq!(cert.claim, Claim::CurveOnSurfaces);
    let bound = cert.bound.mm();
    assert!(bound >= off && bound <= off + 1e-5, "{bound}");
}

/// `import` builds each body once and leaves the placing to the product tree; a body that
/// cannot be built is listed with its cause and the rest are built.
#[test]
fn import_builds_each_body_once_and_lists_the_rest() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
    let shell = closed_shell(&mut w, &faces);
    let good = w.add(format!("MANIFOLD_SOLID_BREP('good',#{shell})"));
    // A point bound that is not on its cone.
    let bad = cone_with(&mut w, Some([4.0, 0.0, 5.0]));
    let ex = w.part(&[good, bad]);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
    assert_eq!(got.built[0].entity, good);
    assert_eq!(got.unbuilt.len(), 1);
    assert_eq!(got.unbuilt[0].entity, bad);
    assert_eq!(got.read.products.placements_of(good).count(), 1);
    assert!(got.read.report.raised.is_empty());
    near(vol(&got.built[0]), 1.0);
}

/// An edge three faces of a sheet use: the first two keep it and the third runs on a copy of
/// its own (row PF3094; it waited, `Waits::NonManifold`, before).
#[test]
fn an_edge_of_three_faces_of_a_sheet_gives_the_third_a_copy() {
    let mut w = W::default();
    let p = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let (va, vb) = ((w.vertex(p[0]), p[0]), (w.vertex(p[1]), p[1]));
    let shared = w.line_edge(va, vb, true);
    let mut faces = Vec::new();
    for far in [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]] {
        let q = [[1.0, far[1], far[2]], [0.0, far[1], far[2]]];
        let (vc, vd) = ((w.vertex(q[0]), q[0]), (w.vertex(q[1]), q[1]));
        let edges = [
            w.line_edge(vb, vc, true),
            w.line_edge(vc, vd, true),
            w.line_edge(vd, va, true),
        ];
        let mut oes = vec![w.oe(shared, true)];
        oes.extend(edges.iter().map(|&e| w.oe(e, true)));
        let bound = w.bound(&oes, true, true);
        let n = if far[2] == 0.0 {
            [0.0, 0.0, 1.0]
        } else {
            [0.0, -1.0, 0.0]
        };
        let plane = w.plane([0.0; 3], n, [1.0, 0.0, 0.0]);
        faces.push(w.face(&[bound], plane, true));
    }
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let b = try_built(&w.file(&[model])).unwrap();
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    assert_eq!(b.body.faces().count(), 3);
    assert_eq!(b.body.edges().count(), 11);
    assert_eq!(
        b.notes
            .iter()
            .filter(|n| matches!(n, Note::SheetEdgeCopied { edge, uses: 3 } if *edge == shared))
            .count(),
        1,
        "{:?}",
        b.notes
    );
    // The edge and its copy are both listed for the file's edge.
    assert_eq!(b.edges.iter().filter(|e| e.0 == shared).count(), 2);
}

#[test]
fn an_edge_of_no_length_is_refused() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    // The first LINE edge made to start and end at one vertex.
    let text = {
        let (head, rest) = w.s.split_once("EDGE_CURVE('',#").unwrap();
        let (first, rest) = rest.split_once(",#").unwrap();
        let (_, rest) = rest.split_once(',').unwrap();
        format!("{head}EDGE_CURVE('',#{first},#{first},{rest}")
    };
    w.s = text;
    let e = try_built(&w.file(&[solid])).unwrap_err();
    assert!(matches!(e, BuildError::Degenerate { .. }), "{e:?}");
}

// ---------------------------------------------------------------- SP2b: quadrics written as other kinds
//
// A cone written with a semi angle of zero is read as written (`scx-p21`, the pin's #33979) and
// made as its cylinder (geom.rs tests); one a rounding error from zero is read as its cylinder
// over its face (`geom::round_cone`, the shaft shoulder tests below).

/// A cylinder body (radius 5, axis +z through (1, 2), height 0 to 10) whose side is written as
/// the exact rational B-spline of the cylinder, `bump` added to one control point's x. Its
/// edges and end caps are the analytic ones of [`cylinder`].
fn bspline_cylinder_body(bump: f64) -> (Exchange, u64) {
    bspline_cylinder_body_w(bump, 1.0)
}

/// [`bspline_cylinder_body`] with the weights of the side's net at `v = 0` scaled by
/// `sqrt(heavy)` and those at `v = 10` by `1 / sqrt(heavy)` (within the file's number range):
/// each line along v is the same segment run at another pace, the surface unchanged, but the
/// weight function `w(u) (sqrt(heavy) (1 - t) + t / sqrt(heavy))` has its zero
/// `10 / (heavy - 1)` past `v = 10`.
fn bspline_cylinder_body_w(bump: f64, heavy: f64) -> (Exchange, u64) {
    let mut w = W::default();
    let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let truth = Surface::Cylinder(Cylinder::new(f, Length::from_mm(5.0), Sense::Forward).unwrap());
    let n = truth
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap())
        .unwrap();
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut rows_of_points = Vec::new();
    let mut rows_of_weights = Vec::new();
    for i in 0..rows {
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for j in 0..cols {
            let mut p = n.points().points()[i * cols + j];
            if (i, j) == (2, 1) {
                p[0] += bump;
            }
            pts.push(format!("#{}", w.pt(p)));
            let pace = if j == 0 {
                heavy.sqrt()
            } else {
                1.0 / heavy.sqrt()
            };
            ws.push(real(n.weights().unwrap().points()[i * cols + j] * pace));
        }
        rows_of_points.push(format!("({})", pts.join(",")));
        rows_of_weights.push(format!("({})", ws.join(",")));
    }
    let knots = |a: ParamAxis| {
        let kv = n.knot_vector(a);
        let (k, m): (Vec<f64>, Vec<usize>) = kv.breakpoints().unzip();
        let k: Vec<_> = k.into_iter().map(real).collect();
        let m: Vec<_> = m.iter().map(usize::to_string).collect();
        (kv.degree(), m.join(","), k.join(","))
    };
    let (ud, um, uk) = knots(ParamAxis::U);
    let (vd, vm, vk) = knots(ParamAxis::V);
    let surface = w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE({ud},{vd},({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS(({um}),({vm}),({uk}),({vk}),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
        rows_of_points.join(","),
        rows_of_weights.join(",")
    ));
    c.surface = surface;
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    (w.file(&[solid]), surface)
}

#[test]
fn a_cylinder_written_as_a_bspline_is_built_as_the_cylinder() {
    let (ex, surface) = bspline_cylinder_body(0.0);
    let b = built(&ex);
    assert_eq!(counts(&b), [2, 2, 3, 3, 2]);
    near(vol(&b), PI * 25.0 * 10.0);
    let [r] = b.recognized.as_slice() else {
        panic!("{:?}", b.recognized)
    };
    assert_eq!(r.surface, surface);
    match &r.built_on {
        Surface::Cylinder(c) => assert!((c.radius().mm() - 5.0).abs() < 1e-9),
        other => panic!("{other:?}"),
    }
    assert!((0.0..1e-9).contains(&r.deviation.mm()), "{:?}", r.deviation);
    assert!(
        b.notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { face, .. } if *face == r.face)),
        "{:?}",
        b.notes
    );
    assert!(b.raised.is_empty());
}

/// A rational surface whose weight function has a zero within a double's step of its domain is
/// refused at once with a typed cause (PF1810) where it is kept as the file's net: the
/// cylinder of [`bspline_cylinder_body_w`] with a control point moved off it (so not the
/// cylinder) and `heavy` 1e17 has the zero `1e-16` past `v = 10`, where doubles are
/// `1.8e-15` apart. Unbumped, the same weights are the cylinder, read as it
/// ([`a_reweighted_cylinder_is_built_as_the_cylinder`]).
#[test]
fn a_rational_surface_with_a_weight_zero_by_its_domain_is_refused() {
    let (ex, surface) = bspline_cylinder_body_w(0.05, 1e17);
    let e = try_built(&ex).unwrap_err();
    let BuildError::Geometry { entity, cause } = &e else {
        panic!("{e:?}")
    };
    assert_eq!(*entity, surface);
    assert!(
        matches!(
            cause,
            GeomCause::Surface(scx_surface::SurfaceError::Nurbs(
                scx_nurbs_surface::NurbsSurfaceError::WeightZero {
                    axis: ParamAxis::V,
                    cause: NurbsError::WeightZeroNearDomain { at, .. },
                }
            )) if *at == 10.0
        ),
        "{e:?}"
    );
}

/// The cylinder of [`bspline_cylinder_body_w`] reweighted along its rulings by any scale the
/// file can write is the cylinder (row PF1835): a reweighting is a Mobius reparametrisation
/// along v, the same surface, and recognition levels the weights exactly before it samples
/// and proves. On main it was refused from `heavy` 1e10 to 1e15 as an edge lying 10 mm off
/// its face (1.1 s at 1e10), and from 1e16 as a weight zero by the domain. The pin refuses
/// the side from about 1e4 (its weights outside `[1e-3, 100]`).
#[test]
fn a_reweighted_cylinder_is_built_as_the_cylinder() {
    for heavy in [1e2, 1e4, 1e6, 1e8, 1e10, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17] {
        let (ex, surface) = bspline_cylinder_body_w(0.0, heavy);
        let b = built(&ex);
        assert_eq!(counts(&b), [2, 2, 3, 3, 2], "{heavy:e}");
        near(vol(&b), PI * 25.0 * 10.0);
        let [r] = b.recognized.as_slice() else {
            panic!("{heavy:e}: {:?}", b.recognized)
        };
        assert_eq!(r.surface, surface);
        match &r.built_on {
            Surface::Cylinder(c) => assert!((c.radius().mm() - 5.0).abs() < 1e-9),
            other => panic!("{heavy:e}: {other:?}"),
        }
        assert!(
            (0.0..1e-12).contains(&r.deviation.mm()),
            "{heavy:e}: {:?}",
            r.deviation
        );
    }
}

/// A B-spline moved off the cylinder past the stated uncertainty is built as its own net
/// (SP5; the net itself is checked in geom.rs's unit tests), never the cylinder. Its edges,
/// the cylinder's whole circles, then lie off the net (a radian of the cylinder) by up to its
/// diameter. They are fitted, as the pin fits them; the fit fails (the circle's uv jumps), and
/// the build waits for the fitter by name. Were the fit to pass, the edges' gap and their run
/// past the patch would refuse the body, as they refuse it in the pin.
#[test]
fn a_bspline_beyond_coincidence_with_a_cylinder_is_its_net_not_the_cylinder() {
    // The control point moved 0.05 mm against a stated uncertainty of 1e-7.
    let (ex, _) = bspline_cylinder_body(0.05);
    let e = try_built(&ex).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::PcurveFit,
                ..
            }
        ),
        "{e:?}"
    );
    // Moved 1e-9 it is the cylinder, within the stated uncertainty.
    let (ex, _) = bspline_cylinder_body(1e-9);
    let b = built(&ex);
    assert_eq!(b.recognized.len(), 1);
    assert!(b.recognized[0].deviation.mm() <= 1e-7);
}

/// An elliptic tube (semi-axes 7.5 along x and 5 along y about (1, 2), z from 0 to 10) whose
/// side is the exact rational B-spline of that elliptic cylinder, closed round its axis, and
/// bounded by its two rim ellipses with no seam edge (the pin's #22870 family; PF121's
/// `spline_axis_in`): the read joins the rims along the spline's own iso line, and the solid is
/// `pi a b h`. The top rim's vertex is on the bottom's line, or opposite it, when the top rim is
/// split where the seam meets it.
#[test]
fn a_closed_spline_band_with_no_seam_edge_gets_its_iso_line_as_seam() {
    let (a, bb, h) = (7.5, 5.0, 10.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(bb), Sense::Forward).unwrap());
    let turn = round.domain().u.period().unwrap();
    let n = round
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, h).unwrap())
        .unwrap();
    for top_opposite in [false, true] {
        let mut w = W::default();
        let surface = stretched_rational(&mut w, &n, a / bb);
        let rim = |w: &mut W, z: f64, x: f64| {
            let v = w.vertex([1.0 + a * x, 2.0, z]);
            let ax = w.axis([1.0, 2.0, z], [0.0, 0.0, 1.0], [x, 0.0, 0.0]);
            let e = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(bb)));
            w.add(format!("EDGE_CURVE('',#{v},#{v},#{e},.T.)"))
        };
        let eb = rim(&mut w, 0.0, 1.0);
        let et = rim(&mut w, h, if top_opposite { -1.0 } else { 1.0 });
        let (ob, ot) = (w.oe(eb, true), w.oe(et, false));
        let bounds = [w.bound(&[ob], true, true), w.bound(&[ot], false, true)];
        let wall = w.face(&bounds, surface, true);
        let ob = w.oe(eb, false);
        let bottom_bound = w.bound(&[ob], true, true);
        let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let bottom = w.face(&[bottom_bound], bottom_plane, false);
        let ot = w.oe(et, true);
        let top_bound = w.bound(&[ot], true, true);
        let top_plane = w.plane([1.0, 2.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let top = w.face(&[top_bound], top_plane, true);
        let shell = closed_shell(&mut w, &[bottom, wall, top]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert!(s.recognized.is_empty(), "{:?}", s.recognized);
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        assert_eq!(s.faces.len(), 3);
        // The rims, plus the top's second piece where it is split.
        let pieces = if top_opposite { 3 } else { 2 };
        assert_eq!(s.edges.len(), pieces, "{top_opposite}");
        // The seam is the spline's iso line, the one NURBS curve.
        let seams: Vec<_> = s
            .body
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                )
            })
            .collect();
        assert_eq!(seams.len(), 1, "{top_opposite}");
        // Placed from the sampled feet: the seam owes the placement's proof.
        let owed = seams[0].accuracy().and_then(|r| r.basis.owed());
        assert_eq!(owed, Some(Owed::SeamWinding), "{top_opposite}");
        near(vol(&s), PI * a * bb * h);
    }
}

/// SP5 (74 §67): the cylinder of `cylinder` (radius 5 about (1, 2), 0 to 10 high) with each
/// circle written as the rational quadratic B-spline of the circle (nine points, closed,
/// from the seam's corner counter-clockwise): each circle edge is its written spline, whole
/// from its one vertex. The cylinder and the caps have charts, so its pcurves are the
/// closed forms through them and nothing is fitted. Truths: the volume `pi r^2 h`, and each
/// spline's pcurve image within the zone of its circle, sampled.
#[test]
fn a_cylinder_with_spline_circles_is_built_on_its_charts() {
    let (o, r, h) = ([1.0, 2.0], 5.0, 10.0);
    let mut w = W::default();
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let corners = [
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
    let spline_circle = |w: &mut W, z: f64| {
        let pts: Vec<String> = corners
            .iter()
            .map(|&(x, y)| format!("#{}", w.pt([o[0] + r * x, o[1] + r * y, z])))
            .collect();
        let ws: Vec<String> = (0..9)
            .map(|i| real(if i % 2 == 0 { 1.0 } else { s }))
            .collect();
        w.add(format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.CIRCULAR_ARC.,.T.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)\
             CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))\
             REPRESENTATION_ITEM(''))",
            pts.join(","),
            ws.join(",")
        ))
    };
    let p = |z: f64| [o[0] + r, o[1], z];
    let (v0, v1) = (w.vertex(p(0.0)), w.vertex(p(h)));
    let (k0, k1) = (spline_circle(&mut w, 0.0), spline_circle(&mut w, h));
    let circles = [
        w.add(format!("EDGE_CURVE('',#{v0},#{v0},#{k0},.T.)")),
        w.add(format!("EDGE_CURVE('',#{v1},#{v1},#{k1},.T.)")),
    ];
    let seam = w.line_edge((v0, p(0.0)), (v1, p(h)), true);
    let a = w.axis([o[0], o[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let c = Cyl {
        circles,
        seam,
        surface,
    };
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([o[0], o[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([o[0], o[1], h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let b = try_built(&w.file(&[solid])).unwrap();
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    // The radial-order pass (CF2c) decides each circle: its exact pcurve on the cylinder has no
    // finite uv box over the whole turn, so the pass halves the piece (CF2h) until each box is
    // finite. A decided pass has nothing undecided.
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    assert_eq!(counts(&b), [2, 2, 3, 3, 2]);
    near(vol(&b), PI * r * r * h);
    assert!(b.raised.is_empty(), "{:?}", b.raised);
    let zone = Document::default().resolution().zone().mm();
    let mut uses = 0;
    for face in b.body.faces() {
        let sf = face.surface();
        for u in face.uses() {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            // Each spline circle is read as its circle (the pin's `circle_edge`, PF1123).
            assert!(!matches!(curve, Curve::Nurbs(_)), "{curve:?}");
            if !matches!(curve, Curve::Circle(_)) {
                continue;
            }
            uses += 1;
            for k in 0..=64 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 64.0;
                let d = (sf.point(pc.point(t)) - curve.point(t)).length();
                assert!(d <= zone, "{d} past {zone}");
            }
        }
    }
    // Each circle in its cap and in the side.
    assert_eq!(uses, 4);
    assert!(
        !b.notes.iter().any(|n| matches!(n, Note::Fitted { .. })),
        "{:?}",
        b.notes
    );
}

/// The saddle sheet of [`an_unevenly_written_side_of_a_saddle_is_fitted_within_the_zone`]
/// and its unevenly written side, whose pcurve the fitter fits.
fn uneven_saddle() -> (Exchange, u64) {
    let mut w = W::default();
    let p: [V; 4] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 0.0],
    ];
    let vs: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let net = [p[0], p[3], p[1], p[2]].map(|q| w.pt(q));
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,\
         (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        net[0], net[1], net[2], net[3]
    ));
    let (c0, c1, c2) = (w.pt(p[1]), w.pt([1.0, 0.1, 0.1]), w.pt(p[2]));
    let spline = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{c0},#{c1},#{c2}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)"
    ));
    let (v1, v2) = (vs[1].0, vs[2].0);
    let uneven = w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{spline},.T.)"));
    let edges = [
        w.line_edge(vs[0], vs[1], true),
        uneven,
        w.line_edge(vs[2], vs[3], true),
        w.line_edge(vs[3], vs[0], true),
    ];
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let face = w.face(&[bound], surface, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    (w.file(&[model]), uneven)
}

/// SP5 (74 §67): a sheet on the saddle `z = x y` over the unit square, written as the
/// bilinear B-spline of its corners (no quadric), bounded by its four sides. The side at
/// `x = 1` is written as a quadratic B-spline of that line whose parameter runs unevenly
/// (its middle point a tenth of the way along), so its pcurve is no uv line and the step-5
/// fitter fits it. Truths: the fitted pcurve's image within the zone of the edge, sampled
/// apart from the fitter's certificate, noted once and proved; the area of the saddle over
/// the square, by the closed form's quadrature.
#[test]
fn an_unevenly_written_side_of_a_saddle_is_fitted_within_the_zone() {
    let (ex, uneven) = uneven_saddle();
    let b = built(&ex);
    assert_eq!(counts(&b)[2..], [1, 4, 4]);
    assert!(b.raised.is_empty(), "{:?}", b.raised);
    let fitted: Vec<_> = b
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::Fitted {
                edge,
                bound,
                proved,
                ..
            } => Some((*edge, *bound, *proved)),
            _ => None,
        })
        .collect();
    let zone = Document::default().resolution().zone().mm();
    let [(e, bound, true)] = fitted.as_slice() else {
        panic!("{fitted:?}")
    };
    assert_eq!(*e, uneven);
    assert!(*bound <= zone, "{bound}");
    let id = b.edges.iter().find(|&&(ec, _)| ec == uneven).unwrap().1;
    let f = b.body.faces().next().unwrap();
    let u = f.uses().find(|u| u.edge().id() == id).unwrap();
    let (UseGeom::Pcurve { curve: pc, .. }, EdgeShape::Curve { curve, interval }) =
        (u.geom(), u.edge().shape())
    else {
        panic!()
    };
    for k in 0..=256 {
        let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 256.0;
        let d = (f.surface().point(pc.point(t)) - curve.point(t)).length();
        assert!(d <= zone, "{d} past {zone} at {t}");
    }
    // The saddle's area over the unit square: the integral of sqrt(1 + x^2 + y^2).
    let want = {
        let n = 400;
        let h = 1.0 / f64::from(n);
        let mut sum = 0.0;
        for i in 0..n {
            for j in 0..n {
                let (x, y) = ((f64::from(i) + 0.5) * h, (f64::from(j) + 0.5) * h);
                sum += (1.0 + x * x + y * y).sqrt() * h * h;
            }
        }
        sum
    };
    let got = sheet_area(&b);
    assert!((got - want).abs() <= 1e-5, "{got} against {want}");
}

/// A budget that runs out in a pcurve fit is the caller's limit, refused as the fit's
/// `Exhausted` (kind Exhausted), never as a fit that waits for the fitter (PF1837): at every
/// budget up to the one the saddle builds under, its refusal is of kind Exhausted, and some
/// budget runs out in the fit of its uneven side.
#[test]
fn a_budget_spent_in_a_pcurve_fit_is_refused_as_exhausted() {
    let (ex, _) = uneven_saddle();
    let r = read(&ex, &ReadOptions::default()).unwrap();
    let doc = Document::default();
    let stop = Stop::new();
    let mut in_fit = 0;
    let mut limit = 1_u64;
    loop {
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let Err(e) = build(&ex, &r.bodies[0], &mut cx) else {
            break;
        };
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit}: {e:?}"
        );
        if let BuildError::Pcurve {
            cause:
                PcurveWriteError::Fit {
                    cause: scx_brep::FitCause::Exhausted(_),
                    ..
                },
            ..
        } = e
        {
            in_fit += 1;
        }
        limit += 1 + limit / 64;
        assert!(limit < 1 << 32, "not built under any budget");
    }
    assert!(in_fit > 0, "no budget ran out in the fit");
}

/// SP6 (74 §63): the cylinder of `cylinder`, its side written as `SURFACE_OF_REVOLUTION` of
/// its seam's line about its axis or as `SURFACE_OF_LINEAR_EXTRUSION` of its bottom circle;
/// either sweeps outward (the standard's normal), so the face agrees with it.
fn swept_cylinder(revolved: bool) -> Exchange {
    let mut w = W::default();
    let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    c.surface = if revolved {
        let (p, d) = (w.pt([6.0, 2.0, 0.0]), w.dir([0.0, 0.0, 1.0]));
        let v = w.add(format!("VECTOR('',#{d},1.)"));
        let line = w.add(format!("LINE('',#{p},#{v})"));
        let (o, z) = (w.pt([1.0, 2.0, 0.0]), w.dir([0.0, 0.0, 1.0]));
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        w.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"))
    } else {
        let k = w.circle([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
        let d = w.dir([0.0, 0.0, 1.0]);
        let v = w.add(format!("VECTOR('',#{d},10.)"));
        w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{k},#{v})"))
    };
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

#[test]
fn a_cylinder_side_swept_by_revolution_or_extrusion_builds_as_the_cylinder() {
    for revolved in [true, false] {
        let s = built(&swept_cylinder(revolved));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{revolved}");
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::Recognized { deviation, .. } if *deviation == 0.0)),
            "{:?}",
            s.notes
        );
        near(vol(&s), PI * 25.0 * 10.0);
    }
}

/// The torus of `a_torus_is_one_face_bounded_by_its_two_seams` written as the revolution of
/// its meridian (whose turn about +z faces out) is the same solid.
#[test]
fn a_torus_swept_by_revolving_its_meridian_builds_as_the_torus() {
    let mut w = W::default();
    let v = w.vertex([12.0, 0.0, 0.0]);
    let equator = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 12.0);
    let meridian = w.circle([10.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{equator},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{meridian},.T.)"));
    let ring = [
        w.oe(eu, true),
        w.oe(ev, true),
        w.oe(eu, false),
        w.oe(ev, false),
    ];
    let bound = w.bound(&ring, true, true);
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let torus = w.add(format!("SURFACE_OF_REVOLUTION('',#{meridian},#{axis})"));
    let face = w.face(&[bound], torus, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    near(vol(&s), 2.0 * PI * PI * 10.0 * 4.0);
}

/// The circle about `o` of radius `r` in the plane of the unit vectors `x` and `y`, written
/// as the rational quadratic B-spline of nine points from `o + r x` towards `o + r y`.
fn rational_circle(w: &mut W, o: [f64; 3], x: [f64; 3], y: [f64; 3], r: f64) -> u64 {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let corners = [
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
    let pts: Vec<String> = corners
        .iter()
        .map(|&(a, b)| {
            let p = [0, 1, 2].map(|i| o[i] + r * (a * x[i] + b * y[i]));
            format!("#{}", w.pt(p))
        })
        .collect();
    let ws: Vec<String> = (0..9)
        .map(|i| real(if i % 2 == 0 { 1.0 } else { s }))
        .collect();
    w.add(format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.CIRCULAR_ARC.,.T.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)\
         CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))\
         REPRESENTATION_ITEM(''))",
        pts.join(","),
        ws.join(",")
    ))
}

/// PF1123 (the pin's `swept::spline_circle`): the cylinder of `swept_cylinder`, its side the
/// extrusion of its bottom circle written as a rational B-spline. The spline is exactly that
/// circle, so the side is the cylinder, recognized within the proof's bound.
#[test]
fn a_spline_circle_extruded_builds_as_the_cylinder() {
    let mut w = W::default();
    let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    let k = rational_circle(
        &mut w,
        [1.0, 2.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        5.0,
    );
    let d = w.dir([0.0, 0.0, 1.0]);
    let v = w.add(format!("VECTOR('',#{d},10.)"));
    c.surface = w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{k},#{v})"));
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    assert!(
        s.notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { deviation, .. } if *deviation <= 1e-9 * 10.0)),
        "{:?}",
        s.notes
    );
    near(vol(&s), PI * 25.0 * 10.0);
}

/// PF1123: the torus of `a_torus_swept_by_revolving_its_meridian_builds_as_the_torus` with its
/// meridian written as a rational B-spline: the same solid.
#[test]
fn a_spline_circle_revolved_builds_as_the_torus() {
    let mut w = W::default();
    let v = w.vertex([12.0, 0.0, 0.0]);
    let equator = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 12.0);
    let meridian = w.circle([10.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{equator},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{meridian},.T.)"));
    let ring = [
        w.oe(eu, true),
        w.oe(ev, true),
        w.oe(eu, false),
        w.oe(ev, false),
    ];
    let bound = w.bound(&ring, true, true);
    let profile = rational_circle(
        &mut w,
        [10.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        2.0,
    );
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let torus = w.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"));
    let face = w.face(&[bound], torus, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    near(vol(&s), 2.0 * PI * PI * 10.0 * 4.0);
}

/// PF1123 (the pin's `circle_edge`): a disc bounded by the two halves of one rational
/// B-spline circle, one edge run with the spline and one against it: each half reads as an
/// arc of its circle, and the disc's area is the circle's.
#[test]
fn a_spline_circle_edge_reads_as_its_circle() {
    let mut w = W::default();
    let k = rational_circle(&mut w, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 5.0);
    let (a, b) = (w.vertex([5.0, 0.0, 0.0]), w.vertex([-5.0, 0.0, 0.0]));
    // The two halves of the spline, each run its own way.
    let upper = w.add(format!("EDGE_CURVE('',#{a},#{b},#{k},.T.)"));
    let lower = w.add(format!("EDGE_CURVE('',#{a},#{b},#{k},.F.)"));
    let ring = [w.oe(upper, true), w.oe(lower, false)];
    let bound = w.bound(&ring, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let s = built(&w.file(&[model]));
    let circles = s
        .body
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        })
        .count();
    assert_eq!(circles, 2);
    assert!((sheet_area(&s) - PI * 25.0).abs() <= 1e-9 * PI * 25.0);
}

/// A circle extruded askew sweeps an elliptic cylinder, which is no quadric: the face is the
/// exact extrusion over the piece its edges' box needs, so the sheared cylinder (radius 5,
/// along `(0.6, 0, 0.8)`, 8 high, flat ends) closes with the volume of its base times its
/// height.
#[test]
fn a_circle_extruded_askew_builds_its_sheared_cylinder() {
    let mut w = W::default();
    let (pb, pt) = ([5.0, 0.0, 0.0], [11.0, 0.0, 8.0]);
    let (vb, vt) = (w.vertex(pb), w.vertex(pt));
    let kb = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let kt = w.circle([6.0, 0.0, 8.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let ct = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let seam = w.line_edge((vb, pb), (vt, pt), true);
    let d = w.dir([0.6, 0.0, 0.8]);
    let v = w.add(format!("VECTOR('',#{d},10.)"));
    let surface = w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{kb},#{v})"));
    let ring = [(cb, true), (seam, true), (ct, false), (seam, false)];
    let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
    let bound = w.bound(&oes, true, true);
    let side_face = w.face(&[bound], surface, true);
    let ob = w.oe(cb, false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(ct, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([6.0, 0.0, 8.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    near(vol(&s), PI * 25.0 * 8.0);
    saves(&s);
}

/// The pin's `surfaces_of_extrusion_read_as_splines_or_cylinders` (its half elliptic prism)
/// with a B-spline wall: the quadratic B-spline from (10, 0) over (5, 10) to (0, 0) extruded
/// 4 up, closed by the plane y = 0 and two flat ends. The wall is the exact extrusion (the
/// pin's `extruded`), so the prism's volume is its section's area, 100 / 3, times 4.
#[test]
fn a_spline_extruded_builds_its_prism() {
    let mut w = W::default();
    let spline = |w: &mut W, z: f64| {
        let ps = [[10.0, 0.0, z], [5.0, 10.0, z], [0.0, 0.0, z]].map(|p| w.pt(p));
        w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            ps[0], ps[1], ps[2]
        ))
    };
    let (kb, kt) = (spline(&mut w, 0.0), spline(&mut w, 4.0));
    let p = [
        [10.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 4.0],
        [0.0, 0.0, 4.0],
    ];
    let v: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let arc_b = w.add(format!("EDGE_CURVE('',#{},#{},#{kb},.T.)", v[0].0, v[1].0));
    let arc_t = w.add(format!("EDGE_CURVE('',#{},#{},#{kt},.T.)", v[2].0, v[3].0));
    let up_10 = w.line_edge(v[0], v[2], true);
    let up_0 = w.line_edge(v[1], v[3], true);
    let low = w.line_edge(v[1], v[0], true);
    let high = w.line_edge(v[3], v[2], true);
    let z = w.dir([0.0, 0.0, 1.0]);
    let vec = w.add(format!("VECTOR('',#{z},2.)"));
    let wall_surface = w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{kb},#{vec})"));
    let face = |w: &mut W, ring: &[(u64, bool)], surface: u64, sense: bool| {
        let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let b = w.bound(&oes, true, true);
        w.face(&[b], surface, sense)
    };
    let wall = face(
        &mut w,
        &[(arc_b, true), (up_0, true), (arc_t, false), (up_10, false)],
        wall_surface,
        true,
    );
    let flat_plane = w.plane([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let flat = face(
        &mut w,
        &[(low, true), (up_10, true), (high, false), (up_0, false)],
        flat_plane,
        true,
    );
    let bottom_plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = face(&mut w, &[(arc_b, false), (low, false)], bottom_plane, false);
    let top_plane = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = face(&mut w, &[(arc_t, true), (high, true)], top_plane, true);
    let shell = closed_shell(&mut w, &[wall, flat, bottom, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('prism',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 4, 6, 4]);
    near(vol(&s), 4.0 * 100.0 / 3.0);
    saves(&s);
}

/// The pin's `swept_and_offset_surfaces_are_the_files_own` B-spline revolution, as a solid:
/// the quadratic B-spline from (4, 0, 0) over (6, 0, 2) to (5, 0, 5) revolved about z, its seam
/// the profile itself, closed by two discs. The side is the procedural revolution of the whole
/// spline (ruled 12-05), so the volume is `pi int x(t)^2 z'(t) dt` of the profile. Its edges'
/// gaps to the side read the revolution's certified net (io4 slice 2) and its seam, the profile
/// at `u = 0`, is the generator's meridian pcurve (brepmake slice 5); the shell's volume sign
/// reads the certified net, padded by its bound (io4 slice 3).
#[test]
fn a_spline_revolved_builds_its_solid_of_revolution() {
    let s = try_built(&revolved(false)).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    // The radial-order check reads the revolution's normal from its definition (the
    // generator's interval jet turned about the axis), so every edge is decided.
    assert!(
        s.findings.undecided.is_empty(),
        "{:?}",
        s.findings.undecided
    );
    let (v, want) = (vol(&s), spline_revolved_volume());
    assert!((v - want).abs() <= 1e-6 * want, "{v} vs {want}");
    saves(&s);
}

/// A skew line revolved, with the rims and seam of
/// [`a_spline_revolved_builds_its_solid_of_revolution`]: the line from (4, 0, 0) to (4, 3, 5)
/// about z sweeps the hyperboloid `r^2 = 16 + (3 z / 5)^2`, the procedural revolution of the
/// box's piece of the line. Its edges' gaps read the revolution's certified net and its seam
/// is the turned generator (PF1135); the shell's volume sign then refuses the procedural face
/// (`scx_mass::volume_sign` does not read a net whose slope is not certified), typed, until
/// that is ruled. Built, the volume is `pi int_0^5 16 + 9 z^2 / 25 dz = 95 pi`.
#[test]
fn a_skew_line_revolved_builds_its_hyperboloid_solid() {
    // The side is a hyperboloid of one sheet, r(z)^2 = 16 + 9 (z / 5)^2: the volume is
    // pi (16 * 5 + 9 * 5 / 3) = 95 pi. Its shell's sign is read through the side's net, the
    // enclosure padded by the net's bound (scx_mass::volume_sign).
    // The radial-order check encloses the revolution's normal from the line's closed form
    // (Surface::normal_over), so its three edges are decided.
    let s = try_built(&revolved(true)).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert!(
        s.findings.undecided.is_empty(),
        "{:?}",
        s.findings.undecided
    );
    let v = vol(&s);
    assert!((v - 95.0 * PI).abs() <= 1e-6 * 95.0 * PI, "{v}");
    saves(&s);
}

/// A paraboloid band: the parabola `(2 t, 0, t^2)` (focal distance 1) revolved about z
/// between the rims at heights 1 (radius 2) and 4 (radius 4), the parabola from one rim to
/// the other its seam, closed by the two discs. The pin reads the side as the parabola's
/// exact spline revolved (`topology::swept`, `parabola_spline`, `revolution_of`); here it is
/// the procedural revolution of the parabola's exact form from the vertex (where it meets
/// the axis) out over the face's box. Its rims are cut across the generator's range, each
/// at the height's root on the spline (`scx_surface::pcurve::rim_params`), and its seam is
/// the turned generator. The solid is `pi int_1^4 r^2 dz = pi int_1^4 4 z dz = 30 pi`.
#[test]
fn a_parabola_revolved_builds_its_paraboloid_band() {
    let mut w = W::default();
    let (pb, pt) = ([2.0, 0.0, 1.0], [4.0, 0.0, 4.0]);
    let (vb, vt) = (w.vertex(pb), w.vertex(pt));
    let place = w.axis([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let k = w.add(format!("PARABOLA('',#{place},1.)"));
    let kb = w.circle([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.0);
    let kt = w.circle([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 4.0);
    let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let ct = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    // The parabola runs up from the bottom rim (t = 1) to the top one (t = 2).
    let seam = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{k},.T.)"));
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
    let ring = [(cb, true), (seam, true), (ct, false), (seam, false)];
    let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
    let bound = w.bound(&oes, true, true);
    let side = w.face(&[bound], surface, true);
    let ob = w.oe(cb, false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(ct, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('band',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    // As for the spline revolved: the radial-order check reads the revolution's normal from
    // its definition (the parabola's closed form turned about the axis), so every edge is decided.
    assert!(
        s.findings.undecided.is_empty(),
        "{:?}",
        s.findings.undecided
    );
    let v = vol(&s);
    assert!((v - 30.0 * PI).abs() <= 1e-6 * 30.0 * PI, "{v}");
}

/// [`a_spline_revolved_builds_its_solid_of_revolution`] and
/// [`a_skew_line_revolved_builds_its_hyperboloid_solid`] with no seam edge, the side bounded by
/// its two rims alone (the pin's `band_seam` on a `Kind::Revolved` face): the seam is the
/// profile turned to the first quarter line no other loop reaches, here the profile itself at
/// `u = 0`, both rims split there. The same solid: two rims and the seam, two vertices.
#[test]
fn a_revolution_bounded_by_its_rims_alone_gets_its_profile_as_seam() {
    for (line, want) in [(false, spline_revolved_volume()), (true, 95.0 * PI)] {
        let s = try_built(&revolved_with(line, false))
            .unwrap_or_else(|e| panic!("line {line}: {e} ({})", e.name()));
        assert!(
            s.findings.list.is_empty(),
            "line {line}: {:?}",
            s.findings.list
        );
        assert!(
            s.findings.undecided.is_empty(),
            "line {line}: {:?}",
            s.findings.undecided
        );
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "line {line}");
        let v = vol(&s);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "line {line}: {v} vs {want}"
        );
    }
}

/// The quadratic B-spline through `ps` (three points, clamped on [0, 1]).
fn quadratic(w: &mut W, ps: [V; 3]) -> u64 {
    let ids = ps.map(|p| w.pt(p));
    w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
        ids[0], ids[1], ids[2]
    ))
}

/// `pi int x(t)^2 z'(t) dt` over [0, 1] for the quadratic B-spline profile through `ps` in
/// the xz plane: the volume it sweeps about z between the heights of its ends. The integrand
/// is a polynomial of degree 5, exact by three-point Gauss-Legendre.
fn swept_volume(ps: [V; 3]) -> f64 {
    let f = |t: f64| {
        let (a, b, c) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t);
        let x = a * ps[0][0] + b * ps[1][0] + c * ps[2][0];
        let dz = 2.0 * ((1.0 - t) * (ps[1][2] - ps[0][2]) + t * (ps[2][2] - ps[1][2]));
        x * x * dz
    };
    let r = (0.6_f64).sqrt() / 2.0;
    PI * (5.0 * f(0.5 - r) + 8.0 * f(0.5) + 5.0 * f(0.5 + r)) / 18.0
}

/// The profile of [`a_spline_dome_bounded_by_its_rim_alone_gets_a_seam_to_its_pole`]: from
/// (4, 0, 0) over (6, 0, 3) to the axis at (0, 0, 5).
const DOME: [V; 3] = [[4.0, 0.0, 0.0], [6.0, 0.0, 3.0], [0.0, 0.0, 5.0]];

/// A dome: [`DOME`] revolved about z, bounded by its rim circle alone, closed by the disc
/// under it (the pin's `pole_seam` on a `Kind::Revolved` face, the profile's end on the axis
/// its pole): the seam runs up the profile at `u = 0` from the rim's vertex to a new vertex at
/// the pole.
#[test]
fn a_spline_dome_bounded_by_its_rim_alone_gets_a_seam_to_its_pole() {
    let mut w = W::default();
    let vb = w.vertex(DOME[0]);
    let k = quadratic(&mut w, DOME);
    let kb = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 4.0);
    let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
    let x = w.oe(cb, true);
    let bound = w.bound(&[x], true, true);
    let dome = w.face(&[bound], surface, true);
    let x = w.oe(cb, false);
    let bound = w.bound(&[x], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let disc = w.face(&[bound], plane, false);
    let shell = closed_shell(&mut w, &[dome, disc]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    // The rim, the seam and the collapsed edge at the pole; the rim's vertex and the pole.
    assert_eq!(counts(&s), [2, 2, 2, 3, 2]);
    let (v, want) = (vol(&s), swept_volume(DOME));
    assert!((v - want).abs() <= 1e-6 * want, "{v} vs {want}");
}

/// A spindle: the quadratic B-spline from the axis at (0, 0, -5) over (8, 0, 0) to the axis at
/// (0, 0, 5) revolved about z, its one face bounded by a slit along the profile (the pin's
/// `closed_at_poles` and `meridian_slit` on a `Kind::Revolved` face): the slit's edge, the
/// profile from `a` to `b` (heights along it), out and back. The face is the whole closed
/// surface: the slit run on to both poles along the profile at its own angle.
#[test]
fn a_spline_spindle_bounded_by_a_slit_along_its_profile_is_whole() {
    let ps = [[0.0, 0.0, -5.0], [8.0, 0.0, 0.0], [0.0, 0.0, 5.0]];
    let point = |t: f64| {
        let (a, b, c) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t);
        [0, 1, 2].map(|i| a * ps[0][i] + b * ps[1][i] + c * ps[2][i])
    };
    let want = swept_volume(ps);
    // The whole profile, pole to pole; from a pole to a point inside; between two inside.
    for (t0, t1) in [(0.0, 1.0), (0.0, 0.6), (0.25, 0.75)] {
        let mut w = W::default();
        let (va, vb) = (w.vertex(point(t0)), w.vertex(point(t1)));
        let k = quadratic(&mut w, ps);
        let e = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k},.T.)"));
        let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
        let (o1, o2) = (w.oe(e, true), w.oe(e, false));
        let bound = w.bound(&[o1, o2], true, true);
        let face = w.face(&[bound], surface, true);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let s = try_built(&w.file(&[solid]))
            .unwrap_or_else(|e| panic!("{t0} {t1}: {e} ({})", e.name()));
        assert!(
            s.findings.list.is_empty(),
            "{t0} {t1}: {:?}",
            s.findings.list
        );
        let v = vol(&s);
        assert!((v - want).abs() <= 1e-6 * want, "{t0} {t1}: {v} vs {want}");
    }
}

/// The dome of [`a_spline_dome_bounded_by_its_rim_alone_gets_a_seam_to_its_pole`] with its
/// profile written from the pole down to the rim: the pole is at the start of `v`, so the seam
/// runs down from the rim, the turned profile reversed (`v = -t` on the seam's own parameter);
/// the standard's normal points in, and the face says same_sense .F..
#[test]
fn a_spline_dome_written_from_its_pole_gets_a_seam_down_to_it() {
    let mut w = W::default();
    let vb = w.vertex(DOME[0]);
    let k = quadratic(&mut w, [DOME[2], DOME[1], DOME[0]]);
    let kb = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 4.0);
    let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
    let x = w.oe(cb, true);
    let bound = w.bound(&[x], true, true);
    let dome = w.face(&[bound], surface, false);
    let x = w.oe(cb, false);
    let bound = w.bound(&[x], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let disc = w.face(&[bound], plane, false);
    let shell = closed_shell(&mut w, &[dome, disc]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert_eq!(counts(&s), [2, 2, 2, 3, 2]);
    let (v, want) = (vol(&s), swept_volume(DOME));
    assert!((v - want).abs() <= 1e-6 * want, "{v} vs {want}");
}

/// A frustum (radius 5 at z = 0 to 3 at z = 4) whose side is a `SURFACE_OF_REVOLUTION` of its
/// slanted profile line, with the profile as its seam edge or without one, about +z or, with
/// `down`, -z (the standard's normal then points in, and the face says same_sense .F.).
fn frustum(seam: bool, down: bool) -> Exchange {
    let mut w = W::default();
    let (pb, pt) = ([5.0, 0.0, 0.0], [3.0, 0.0, 4.0]);
    let (vb, vt) = (w.vertex(pb), w.vertex(pt));
    let kb = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let kt = w.circle([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 3.0);
    let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let ct = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let (o, d) = (w.pt(pb), w.dir([-2.0, 0.0, 4.0]));
    let vec = w.add(format!("VECTOR('',#{d},{})", real(20f64.sqrt())));
    let profile = w.add(format!("LINE('',#{o},#{vec})"));
    let origin = w.pt([0.0; 3]);
    let z = w.dir([0.0, 0.0, if down { -1.0 } else { 1.0 }]);
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{origin},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"));
    let bounds = if seam {
        let s = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{profile},.T.)"));
        let ring = [(cb, true), (s, true), (ct, false), (s, false)];
        let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
        vec![w.bound(&oes, true, true)]
    } else {
        let (x, y) = (w.oe(cb, true), w.oe(ct, false));
        vec![w.bound(&[x], true, true), w.bound(&[y], false, true)]
    };
    let side = w.face(&bounds, surface, !down);
    let x = w.oe(cb, false);
    let bb = w.bound(&[x], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bb], plane, false);
    let x = w.oe(ct, true);
    let tb = w.bound(&[x], true, true);
    let plane = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[tb], plane, true);
    let shell = closed_shell(&mut w, &[side, bottom, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('frustum',#{shell})"));
    w.file(&[solid])
}

/// The pin's `surfaces_of_revolution_read_as_placed_revolutions`: the [`frustum`] about +z,
/// with and without its seam edge; and a ball, a half circle from the north pole to the south
/// revolved, bounded by its seam meridian alone. scx reads the line's revolution as the cone
/// it sweeps and the half circle's as the sphere (the pin keeps both as placed revolutions);
/// the volumes are the closed forms. About -z: [`a_frustum_revolved_about_its_axis_reversed_builds_its_cone`].
#[test]
fn surfaces_of_revolution_of_a_line_and_a_half_circle_build_their_quadrics() {
    for seam in [true, false] {
        let s = built(&frustum(seam, false));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "seam {seam}");
        assert!(
            s.body
                .faces()
                .any(|f| matches!(f.surface(), Surface::Cone(_))),
            "seam {seam}"
        );
        near(vol(&s), PI * 4.0 / 3.0 * (25.0 + 15.0 + 9.0));
    }
    let mut w = W::default();
    let (vn, vs) = (w.vertex([0.0, 0.0, 5.0]), w.vertex([0.0, 0.0, -5.0]));
    let k = w.circle([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 5.0);
    let half = w.add(format!(
        "TRIMMED_CURVE('',#{k},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({})),.T.,.PARAMETER.)",
        real(PI)
    ));
    let e = w.add(format!("EDGE_CURVE('',#{vn},#{vs},#{k},.T.)"));
    let (o1, o2) = (w.oe(e, true), w.oe(e, false));
    let bound = w.bound(&[o1, o2], true, true);
    let (origin, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{origin},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{half},#{axis})"));
    let face = w.face(&[bound], surface, false);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert!(
        s.body
            .faces()
            .any(|f| matches!(f.surface(), Surface::Sphere(_)))
    );
    near(vol(&s), 4.0 / 3.0 * PI * 125.0);
}

/// The pin's frustum of `surfaces_of_revolution_read_as_placed_revolutions` about -z, with and
/// without its seam edge (PF1164): the line's revolution is the same cone, of the other sense
/// (the standard's normal points in, and the face says same_sense .F.). Before, the cone of
/// the other sense kept its half-angle, so it was the other nappe with a negative radius
/// over the face: the seam edge's accuracy ran past its length (`edge_too_short`), and the
/// rims alone found no seam (`step_waits_seamless`).
#[test]
fn a_frustum_revolved_about_its_axis_reversed_builds_its_cone() {
    for seam in [true, false] {
        let s = built(&frustum(seam, true));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "seam {seam}");
        near(vol(&s), PI * 4.0 / 3.0 * (25.0 + 15.0 + 9.0));
    }
}

/// A hyperboloid band: the hyperbola `(2 cosh t, 0, sinh t)` revolved about z between the
/// rims at `t = -1` and `t = 1.5`, the hyperbola from one rim to the other its seam, closed by
/// the two discs. The pin reads the side as the hyperbola's exact spline of rational quadratic
/// pieces revolved (`topology::swept`, `hyperbola_spline`); here it is the procedural
/// revolution of that spline (`scx_curve::Boosts::spline`). Its rims are the height's roots on
/// the spline, and its seam is `v` the spline's parameter of the hyperbola's own `t`, a
/// `BoostLine2` (before, no closed form: the face waited for a pcurve fit). The solid is
/// `pi int r^2 dz = 4 pi int (1 + z^2) dz` between `z = sinh(-1)` and `z = sinh 1.5`. Written
/// back, the side is its exact net, and the file reads to the same solid.
#[test]
fn a_hyperbola_revolved_builds_its_hyperboloid_band() {
    let (t0, t1) = (-1.0_f64, 1.5_f64);
    let at = |t: f64| [2.0 * fmath::cosh(t), 0.0, fmath::sinh(t)];
    let mut w = W::default();
    let (pb, pt) = (at(t0), at(t1));
    let (vb, vt) = (w.vertex(pb), w.vertex(pt));
    // x along +x, y = axis x ref = (0, -1, 0) x (1, 0, 0) = +z.
    let place = w.axis([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let k = w.add(format!("HYPERBOLA('',#{place},2.,1.)"));
    let kb = w.circle([0.0, 0.0, pb[2]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], pb[0]);
    let kt = w.circle([0.0, 0.0, pt[2]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], pt[0]);
    let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let ct = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let seam = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{k},.T.)"));
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
    let ring = [(cb, true), (seam, true), (ct, false), (seam, false)];
    let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
    let bound = w.bound(&oes, true, true);
    let side = w.face(&[bound], surface, true);
    let ob = w.oe(cb, false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0, 0.0, pb[2]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(ct, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, pt[2]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('band',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    let (z0, z1) = (pb[2], pt[2]);
    let want = 4.0 * PI * ((z1 - z0) + (z1 * z1 * z1 - z0 * z0 * z0) / 3.0);
    let v = vol(&s);
    assert!((v - want).abs() <= 1e-6 * want, "{v} {want}");
    // The seam's two uses are boost lines.
    let boosts = s
        .body
        .faces()
        .flat_map(|f| f.uses().collect::<Vec<_>>())
        .filter(|u| {
            matches!(
                u.geom(),
                UseGeom::Pcurve {
                    curve: scx_curve::Curve2::BoostLine(_),
                    ..
                }
            )
        })
        .count();
    assert_eq!(boosts, 2);
    // Written back (the side as its exact net) and read again, the same solid.
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_step::write::Body::new("band", &s.body);
    let w = scx_step::write::write_bodies(
        "part",
        &[body],
        &scx_step::write::WriteOptions::default(),
        &mut cx,
    )
    .unwrap();
    let ex = parse(&w.into_parts().0.text).unwrap().exchange;
    let imp = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let again = &imp.built[0];
    assert!(again.findings.list.is_empty(), "{:?}", again.findings.list);
    let v2 = volume(
        &again.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v2 - want).abs() <= 1e-6 * want, "{v2} {want}");
}

/// The cone a line revolves into is the nappe the face is on, in either sense (PF1164): at
/// each rim of the [`frustum`] about +z (forward) and about -z (reversed), the cone's own
/// radius at the rim's height, `r + k v` with `v` along the frame's `z` times the sense, is the
/// rim's distance from the axis, positive. The other nappe gives the negated radius there.
#[test]
fn a_revolved_line_is_the_cone_of_positive_radius_over_its_face_in_both_senses() {
    for down in [false, true] {
        let s = built(&frustum(true, down));
        let cone = s
            .body
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Cone(c) => Some(*c),
                _ => None,
            })
            .unwrap_or_else(|| panic!("down {down}: no cone"));
        let want = if down {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        assert_eq!(cone.sense(), want, "down {down}");
        let z = cone.frame().z().as_vec() * cone.sense().sign();
        for (rim, radius) in [
            (Point3::new(5.0, 0.0, 0.0), 5.0),
            (Point3::new(3.0, 0.0, 4.0), 3.0),
        ] {
            let v = (rim - cone.frame().origin()).dot(z);
            let rho = cone.radius().mm() + cone.slope() * v;
            assert!(
                (rho - radius).abs() <= 1e-9,
                "down {down}: radius {rho} at {rim:?}, want {radius}"
            );
        }
    }
}

/// A paraboloid bowl: the parabola `(2 t, 0, t^2)` revolved about z from its vertex on the
/// axis (`t = 0`) to the rim at height 4 (radius 4), the parabola its seam from the vertex to
/// the rim, closed by the disc. The side's `v` end at the vertex is a pole of the procedural
/// revolution (`Revolution::poles`, the generator's end on its axis, listed by
/// `Surface::pole_lines`), so the loop closes there as round a cone's apex. The solid is
/// `pi int_0^4 4 z dz = 32 pi`.
#[test]
fn a_parabola_revolved_from_its_vertex_builds_its_paraboloid_bowl() {
    let mut w = W::default();
    let (pa, pt) = ([0.0, 0.0, 0.0], [4.0, 0.0, 4.0]);
    let (va, vt) = (w.vertex(pa), w.vertex(pt));
    let place = w.axis([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let k = w.add(format!("PARABOLA('',#{place},1.)"));
    let kt = w.circle([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 4.0);
    let ct = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let seam = w.add(format!("EDGE_CURVE('',#{va},#{vt},#{k},.T.)"));
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
    let ring = [(seam, true), (ct, false), (seam, false)];
    let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
    let bound = w.bound(&oes, true, true);
    let side = w.face(&[bound], surface, true);
    let ot = w.oe(ct, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[side, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('bowl',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    let v = vol(&s);
    assert!((v - 32.0 * PI).abs() <= 1e-6 * 32.0 * PI, "{v}");
}

/// The closed-form volume of [`a_spline_revolved_builds_its_solid_of_revolution`].
fn spline_revolved_volume() -> f64 {
    // x(t) = 4 (1-t)^2 + 12 t (1-t) + 5 t^2 = 4 + 4t - 3t^2, z(t) = 4t + t^2: the integrand is
    // a polynomial of degree 5, integrated exactly by three-point Gauss-Legendre.
    let f = |t: f64| {
        let x = 4.0 + 4.0 * t - 3.0 * t * t;
        x * x * (4.0 + 2.0 * t)
    };
    let r = (0.6_f64).sqrt() / 2.0;
    PI * (5.0 * f(0.5 - r) + 8.0 * f(0.5) + 5.0 * f(0.5 + r)) / 18.0
}

/// A solid of revolution about z between the discs at heights 0 (radius 4) and 5 (radius 5),
/// its side the profile from (4, 0, 0) revolved, the profile its seam: the quadratic B-spline
/// over (6, 0, 2) to (5, 0, 5), or with `line` the line to (4, 3, 5).
fn revolved(line: bool) -> Exchange {
    revolved_with(line, true)
}

/// [`revolved`], the side with its seam edge (`seam`) or bounded by its two rims alone.
fn revolved_with(line: bool, seam: bool) -> Exchange {
    let mut w = W::default();
    let pb = [4.0, 0.0, 0.0];
    let pt = if line {
        [4.0, 3.0, 5.0]
    } else {
        [5.0, 0.0, 5.0]
    };
    let (vb, vt) = (w.vertex(pb), w.vertex(pt));
    let k = if line {
        let (o, d) = (w.pt(pb), w.dir([0.0, 0.6, 1.0]));
        let vec = w.add(format!("VECTOR('',#{d},{})", 34.0_f64.sqrt()));
        w.add(format!("LINE('',#{o},#{vec})"))
    } else {
        let ps = [pb, [6.0, 0.0, 2.0], pt].map(|p| w.pt(p));
        w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            ps[0], ps[1], ps[2]
        ))
    };
    let kb = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 4.0);
    let kt = w.circle([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let cb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let ct = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{k},#{axis})"));
    let bounds = if seam {
        let seam = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{k},.T.)"));
        let ring = [(cb, true), (seam, true), (ct, false), (seam, false)];
        let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
        vec![w.bound(&oes, true, true)]
    } else {
        let (x, y) = (w.oe(cb, true), w.oe(ct, false));
        vec![w.bound(&[x], true, true), w.bound(&[y], false, true)]
    };
    let side_face = w.face(&bounds, surface, true);
    let ob = w.oe(cb, false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(ct, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

// ---- SP4: closing gaps (74 §68) ----

/// The box 10 x 20 x 30 with every face written on edges and vertices of its own, each
/// corner of each face moved in the face's plane by `gap` (a different way each time): the
/// faces close on themselves and not on each other. A solid (`CLOSED_SHELL`) or, with
/// `sheet`, a `SHELL_BASED_SURFACE_MODEL` of an `OPEN_SHELL`; the file states `uncertainty`.
fn gapped_box(gap: f64, uncertainty: f64, sheet: bool) -> Exchange {
    let (lo, hi) = ([0.0; 3], [10.0, 20.0, 30.0]);
    let mut w = W::default();
    let mut faces = Vec::new();
    let mut count = 0usize;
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
            let corner = |i: usize| {
                [
                    if i & 1 == 0 { lo[0] } else { hi[0] },
                    if i & 2 == 0 { lo[1] } else { hi[1] },
                    if i & 4 == 0 { lo[2] } else { hi[2] },
                ]
            };
            let vs: Vec<(u64, V)> = ring
                .iter()
                .enumerate()
                .map(|(k, &i)| {
                    let angle = 0.7 * (count * 4 + k) as f64 + 0.3;
                    let mut at = corner(i);
                    at[bx] += gap * fmath::cos(angle);
                    at[cx] += gap * fmath::sin(angle);
                    (w.vertex(at), at)
                })
                .collect();
            let oes: Vec<u64> = (0..4)
                .map(|k| {
                    let e = w.line_edge(vs[k], vs[(k + 1) % 4], true);
                    w.oe(e, true)
                })
                .collect();
            let bound = w.bound(&oes, true, true);
            let mut normal = [0.0; 3];
            normal[a] = if side { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[bx] = 1.0;
            let mut center = [0.0; 3];
            for (c, (l, h)) in center.iter_mut().zip(lo.iter().zip(&hi)) {
                *c = 0.5 * (l + h);
            }
            center[a] = if side { hi[a] } else { lo[a] };
            let plane = w.plane(center, normal, x);
            faces.push(w.face(&[bound], plane, true));
            count += 1;
        }
    }
    let item = if sheet {
        let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('gapped',(#{shell}))"))
    } else {
        let shell = closed_shell(&mut w, &faces);
        w.add(format!("MANIFOLD_SOLID_BREP('gapped',#{shell})"))
    };
    w.file_in(&[item], uncertainty, false)
}

fn imported(ex: &Exchange, opts: &ReadOptions) -> scx_step::Import {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(ex, opts, &mut cx).unwrap()
}

/// A solid whose faces miss each other by less than the file's uncertainty is refused as
/// written, and is a closed, checked body with the box's volume when gaps are closed.
#[test]
fn a_solid_with_small_edge_gaps_is_closed_by_close_gaps() {
    let (gap, area) = (1e-3, 2.0 * (200.0 + 300.0 + 600.0));
    let ex = gapped_box(gap, 0.01, false);
    // As written: every edge has one fin, the shell is not closed.
    let off = imported(&ex, &ReadOptions::default());
    assert!(off.built.is_empty());
    assert!(
        matches!(off.unbuilt[0].why, BuildError::Unfinished { .. }),
        "{:?}",
        off.unbuilt
    );
    let on = imported(&ex, &ReadOptions::default().closing_gaps());
    assert!(on.unbuilt.is_empty(), "{:?}", on.unbuilt);
    let s = &on.built[0];
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert!(
        s.findings.undecided.is_empty(),
        "{:?}",
        s.findings.undecided
    );
    assert_eq!(s.findings.class, Class::Solid);
    assert_eq!(counts(s), [2, 2, 6, 12, 8]);
    assert_eq!(s.faces.len(), 6);
    for e in s.body.edges() {
        assert_eq!(e.uses().count(), 2);
    }
    let report = s.stitch.as_ref().unwrap();
    assert_eq!(report.joined.len(), 12, "{report:?}");
    assert_eq!(report.identified.len(), 8, "{report:?}");
    assert!(report.left.is_empty(), "{report:?}");
    // The maps follow the stitch: the file wrote each face its own 4 edges and 4 vertices
    // (24 of each), and the box has 12 edges each of two faces' copies, 8 vertices each of
    // three faces'. No file entity is lost, none is listed twice, and every result entity
    // is reached.
    let once = |m: Vec<(u64, u64)>| {
        let mut entities: Vec<u64> = m.iter().map(|p| p.0).collect();
        entities.sort_unstable();
        entities.dedup();
        entities.len() == m.len()
    };
    let edges: Vec<_> = s
        .edges
        .iter()
        .map(|&(e, id)| (e, id.index() as u64))
        .collect();
    let vertices: Vec<_> = s
        .vertices
        .iter()
        .map(|&(e, id)| (e, id.index() as u64))
        .collect();
    assert_eq!((edges.len(), vertices.len()), (24, 24));
    assert!(once(edges) && once(vertices));
    for e in s.body.edges() {
        assert_eq!(s.edges.iter().filter(|p| p.1 == e.id()).count(), 2);
    }
    for v in s.body.vertices() {
        assert_eq!(s.vertices.iter().filter(|p| p.1 == v.id()).count(), 3);
    }
    // The box's volume, to the reach of the moved corners.
    assert!((vol(s) - 6000.0).abs() <= 3.0 * gap * area, "{}", vol(s));
}

/// Corners further apart than the allowance are not joined: the solid is refused with the
/// stitch's typed cause, and as written it is refused too.
#[test]
fn a_gap_past_the_allowance_is_refused_with_a_typed_error() {
    // Corners 0.03 mm off, so the same corner of two faces is up to 0.06 apart: past 0.01.
    let ex = gapped_box(0.03, 0.01, false);
    let on = imported(&ex, &ReadOptions::default().closing_gaps());
    assert!(on.built.is_empty());
    let why = &on.unbuilt[0].why;
    assert!(
        matches!(why, BuildError::Stitch(_)),
        "{why:?} ({})",
        why.name()
    );
    assert_eq!(why.kind(), scx_num::error::ErrorKind::Refused);
    assert_eq!(why.name(), "not_solid");
    let off = imported(&ex, &ReadOptions::default());
    assert!(matches!(off.unbuilt[0].why, BuildError::Unfinished { .. }));
}

/// A solid that closes as written is built exactly as without the option: no stitch runs.
#[test]
fn close_gaps_leaves_a_closed_solid_as_written() {
    let ex = cube(BoxStyle::default());
    let r = read(&ex, &ReadOptions::default().closing_gaps()).unwrap();
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let on = build_closing_gaps(&ex, &r.bodies[0], &mut cx).unwrap();
    let off = build(&ex, &r.bodies[0], &mut cx).unwrap();
    assert!(on.stitch.is_none());
    assert_eq!(counts(&on), counts(&off));
    assert_eq!(on.faces, off.faces);
    assert_eq!(on.edges, off.edges);
    assert_eq!(on.vertices, off.vertices);
    assert_eq!(vol(&on), vol(&off));
}

/// A sheet model of the gapped faces is sewn too: one sheet of six faces, no open edge.
#[test]
fn a_sheet_with_small_edge_gaps_is_sewn_by_close_gaps() {
    let ex = gapped_box(1e-3, 0.01, true);
    let off = imported(&ex, &ReadOptions::default());
    // As written, six faces that share no edge: six one-face sheets (PF3207), not one shell.
    assert!(off.unbuilt.is_empty(), "{:?}", off.unbuilt);
    let shells: usize = off.built.iter().map(|s| counts(s)[1]).sum();
    let faces: usize = off.built.iter().map(|s| counts(s)[2]).sum();
    assert_eq!((shells, faces), (6, 6));
    // The split is said, with the hint: the gaps (1e-3) are within the stated uncertainty (0.01).
    let splits: Vec<_> = off
        .built
        .iter()
        .flat_map(|s| s.notes.iter())
        .filter(|n| matches!(n, Note::SheetSplit { .. }))
        .collect();
    assert!(
        matches!(
            splits[..],
            [Note::SheetSplit {
                pieces: 6,
                within_uncertainty: true,
                ..
            }]
        ),
        "{splits:?}"
    );
    let on = imported(&ex, &ReadOptions::default().closing_gaps());
    assert!(on.unbuilt.is_empty(), "{:?}", on.unbuilt);
    let s = &on.built[0];
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(s)[2..], [6, 12, 8]);
    assert!(s.body.edges().all(|e| e.fins().len() == 2));
    assert!(s.stitch.as_ref().unwrap().left.is_empty());
    assert!((sheet_area(s) - 2200.0).abs() <= 0.1);
}

const SEAM_UUID: &str = "27bb1c4d-94f1-5061-89d7-17cc190c7210";
const SEW_LIMIT: f64 = 0.001;

/// Two independent rectangles in one surface model. The first right edge carries
/// the UUID. A third face on the same side as the second offers another partner.
fn sheets_at_gap(gap: f64, inch: bool, third: bool) -> (Exchange, [u64; 2]) {
    let unit = if inch { 25.4 } else { 1.0 };
    let mut w = W::default();
    let mut faces = Vec::new();
    let mut polygon = |points: &[[f64; 2]]| {
        let vs: Vec<_> = points
            .iter()
            .map(|&[x, y]| {
                let p = [x / unit, y / unit, 0.0];
                (w.vertex(p), p)
            })
            .collect();
        let mut uses = Vec::new();
        let mut edges = Vec::new();
        for i in 0..vs.len() {
            let edge = w.line_edge(vs[i], vs[(i + 1) % vs.len()], true);
            edges.push(edge);
            uses.push(w.oe(edge, true));
        }
        let bound = w.bound(&uses, true, true);
        let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        faces.push(w.face(&[bound], plane, true));
        edges
    };
    let left = polygon(&[[0., 0.], [10., 0.], [10., 5.], [0., 5.]])[1];
    let x = 10.0 + gap;
    let right = polygon(&[[x, 0.], [20., 0.], [20., 5.], [x, 5.]])[3];
    if third {
        let x = 10.0 + gap / 2.0;
        polygon(&[[x, 0.], [15., 2.5], [x, 5.]]);
    }
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    w.add(format!(
        "V5_UUID_ATTRIBUTE('{SEAM_UUID}',UUID_SET_ITEM((#{left})))"
    ));
    (w.file_in(&[model], SEW_LIMIT / unit, inch), [left, right])
}

/// Resolve the reference from the file again, without relying on stable file or body ids.
fn seam_reference(ex: &Exchange, bodies: &[Built]) -> scx_brep::EdgeId {
    use scx_step::ids;
    use scx_step::pmi::{Item, On};
    let read = ids::read(ex);
    let [id] = read.identifiers.as_slice() else {
        panic!("{read:?}")
    };
    assert_eq!(id.uuid, SEAM_UUID);
    let targets = ids::on_bodies(&read.identifiers, bodies).of(id);
    let [
        On {
            body: 0,
            item: Item::Edge(edge),
        },
    ] = targets.as_slice()
    else {
        panic!("{targets:?}");
    };
    *edge
}

#[test]
fn sewing_keeps_the_edge_reference_and_bounds_drift_from_the_original() {
    use scx_step::ids::Version;
    use scx_step::pmi::{Item, On};
    use scx_step::write::{Body, Identifier, Ids, Target, WriteOptions, write_bodies};
    use scx_step::{EdgeReference, RepairStage, edge_deviation};

    let gap = 0.0009;
    for inch in [false, true] {
        let (ex, sources) = sheets_at_gap(gap, inch, false);
        let original = try_built(&ex).unwrap();
        let inputs = sources.map(|entity| {
            let &(_, edge) = original.edges.iter().find(|&&(k, _)| k == entity).unwrap();
            original.body.edge(edge).unwrap()
        });
        assert_eq!(
            seam_reference(&ex, std::slice::from_ref(&original)),
            inputs[0].id()
        );
        let mut current = imported(&ex, &ReadOptions::default().closing_gaps());
        assert!(current.unbuilt.is_empty(), "{:?}", current.unbuilt);
        let mut seam = seam_reference(&ex, &current.built);
        let sewn = &current.built[0];
        let report = sewn.stitch.as_ref().unwrap();
        assert_eq!(report.joined.len(), 1);
        assert_eq!(report.joined[0].edge, seam);
        for (i, entity) in sources.into_iter().enumerate() {
            let rows: Vec<_> = sewn
                .edge_repairs
                .iter()
                .filter(|r| r.stage == RepairStage::Sew && r.entity == entity)
                .collect();
            let [row] = rows.as_slice() else {
                panic!("{rows:?}")
            };
            assert_eq!(row.result, Some(seam));
            assert_eq!(
                row.reference,
                [EdgeReference::Kept, EdgeReference::Replaced][i]
            );
            assert_eq!(row.before, original.body.resolution().zone());
            let edge = sewn.body.edge(seam).unwrap();
            assert_eq!(
                row.after.unwrap().mm(),
                scx_brep::need::reach(edge.accuracy(), sewn.body.resolution())
            );
            let want = [0.0, gap][i];
            assert!(
                (row.deviation.unwrap().mm() - want).abs() < 1e-10,
                "{row:?}"
            );
        }

        let mut plain = scx_brep::op::PlainCx::new();
        let doc = Document::default();
        let mut cx = plain.cx(&doc);
        let mut history = Vec::new();
        for pass in 0..=10 {
            let [b] = current.built.as_slice() else {
                panic!("pass {pass}")
            };
            let edge = b.body.edge(seam).unwrap();
            let uses: Vec<_> = edge.uses().map(|u| u.sense()).collect();
            assert_eq!(uses.len(), 2);
            assert_ne!(uses[0], uses[1]);
            assert_eq!(b.body.edges().len(), 7);
            let boundary = scx_stitch::open_edges(&b.body).len();
            // The kept line is at x = 10. Its two distances to the original
            // parallel lines are 0 and gap, including after a change of units.
            let [kept, replaced] = inputs.map(|input| edge_deviation(input, edge).unwrap().mm());
            let maximum = kept.max(replaced);
            history.push((pass, maximum, boundary, seam));
            assert_eq!(boundary, 6, "{history:?}");
            assert!(
                maximum <= SEW_LIMIT && kept < 1e-10 && (replaced - gap).abs() < 1e-10,
                "{history:?}"
            );
            if pass == 10 {
                break;
            }
            let ids = Ids {
                identifiers: vec![Identifier {
                    uuid: SEAM_UUID.into(),
                    version: Version::V5,
                    on: vec![Target::Item {
                        part: 0,
                        on: On {
                            body: 0,
                            item: Item::Edge(seam),
                        },
                    }],
                }],
                relationships: vec![],
            };
            let opts = WriteOptions::default()
                .without_validation()
                .identifying(ids);
            let written =
                write_bodies("part", &[Body::new("sheet", &b.body)], &opts, &mut cx).unwrap();
            assert!(written.omitted.is_empty(), "{:?}", written.omitted);
            let back = parse(&written.into_parts().0.text).unwrap().exchange;
            current = imported(&back, &ReadOptions::default());
            assert!(current.unbuilt.is_empty(), "{:?}", current.unbuilt);
            seam = seam_reference(&back, &current.built);
        }
    }
}

#[test]
fn sewing_leaves_the_reference_on_its_open_edge_past_the_limit_or_between_two_partners() {
    use scx_step::{EdgeReference, RepairStage};
    for inch in [false, true] {
        for (gap, third) in [(0.0011, false), (0.0009, true)] {
            let (ex, [entity, other]) = sheets_at_gap(gap, inch, third);
            let read = imported(&ex, &ReadOptions::default().closing_gaps());
            assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
            let seam = seam_reference(&ex, &read.built);
            let b = &read.built[0];
            let report = b.stitch.as_ref().unwrap();
            let row = b
                .edge_repairs
                .iter()
                .find(|r| r.stage == RepairStage::Sew && r.entity == entity)
                .unwrap();
            assert_eq!(row.result, Some(seam));
            assert_eq!(row.input, seam);
            assert_eq!(row.deviation, Some(Length::ZERO));
            assert_eq!(b.body.edge(seam).unwrap().fins().len(), 1);
            assert!(!b.edges.contains(&(other, seam)));
            if third {
                assert_eq!(row.reference, EdgeReference::Ambiguous);
                assert!(report.left.iter().any(|l| matches!(l,
                    scx_stitch::Left::Ambiguous { edge, partners } if *edge == seam && partners.len() == 2
                )), "{report:?}");
            } else {
                assert_eq!(row.reference, EdgeReference::Kept);
                assert!(report.joined.is_empty());
                assert_eq!(scx_stitch::open_edges(&b.body).len(), 8);
            }
        }
    }
}

/// A half disc of radius 1 in the notch of radius 1.001 of a plate: the two arcs are the file's
/// whole allowance apart, so on a small budget the stitch leaves the pair open and undecided. Both
/// edges say so, each beside how far its ends were moved.
#[test]
fn an_undecided_join_names_both_edges_and_says_how_far_they_moved() {
    use scx_step::{EdgeReference, RepairStage};
    let mut w = W::default();
    let arc = |r: f64, w: &mut W| {
        let ends = [[r, 0.0, 0.0], [-r, 0.0, 0.0]].map(|p| (w.vertex(p), p));
        let c = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        let e = w.add(format!(
            "EDGE_CURVE('',#{},#{},#{c},.T.)",
            ends[0].0, ends[1].0
        ));
        (e, ends)
    };
    let (inner, [a, b]) = arc(1.0, &mut w);
    let (outer, [c, d]) = arc(1.001, &mut w);
    let base = w.line_edge(b, a, true);
    let disc = vec![w.oe(inner, true), w.oe(base, true)];
    let corners = [
        [2.0, 0.0, 0.0],
        [2.0, 2.0, 0.0],
        [-2.0, 2.0, 0.0],
        [-2.0, 0.0, 0.0],
    ];
    let mut path = vec![c];
    path.extend(corners.map(|p| (w.vertex(p), p)));
    path.push(d);
    let mut plate = vec![w.oe(outer, false)];
    for pair in path.windows(2) {
        let e = w.line_edge(pair[0], pair[1], true);
        plate.push(w.oe(e, true));
    }
    let faces = [disc, plate].map(|uses| {
        let bound = w.bound(&uses, true, true);
        let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        w.face(&[bound], plane, true)
    });
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let ex = w.file_in(&[model], SEW_LIMIT, false);
    let doc = Document::default();
    let (settings, stop) = (Settings::new().with_budget(1000), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let read = import(&ex, &ReadOptions::default().closing_gaps(), &mut cx).unwrap();
    assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
    let [b] = read.built.as_slice() else {
        panic!("{}", read.built.len());
    };
    let report = b.stitch.as_ref().unwrap();
    assert!(report.joined.is_empty());
    assert_eq!(report.undecided(), 1);
    let moved = 0.001;
    for entity in [inner, outer] {
        let rows: Vec<_> = b
            .edge_repairs
            .iter()
            .filter(|r| r.stage == RepairStage::Sew && r.entity == entity)
            .collect();
        let [row] = rows.as_slice() else {
            panic!("{rows:?}")
        };
        assert_eq!(row.reference, EdgeReference::Undecided);
        let edge = b.body.edge(row.result.unwrap()).unwrap();
        assert_eq!(edge.fins().len(), 1);
        // the ends of the two arcs are joined, so each arc has moved at an end
        assert!(
            (row.deviation.unwrap().mm() - moved).abs() < 1e-9,
            "{row:?}"
        );
    }
}

/// Two sheets 0.0009 mm apart along one line or arc, in a plane turned in space and up to
/// 10 m from the origin, in millimetres and in inches. The bound stated for each edge is no
/// less than its ends moved, worked out here from the two edges' end points; the arc the
/// other one replaces has none.
#[test]
fn a_stated_displacement_is_never_below_the_distance_the_ends_moved() {
    use scx_step::EdgeReference;
    let gap = 0.0009;
    let ux = [2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0];
    let uy = [-2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0];
    let uz = [1.0 / 3.0, -2.0 / 3.0, 2.0 / 3.0];
    for (arc, inch, far) in [
        (false, false, 0.0),
        (false, true, 1.0e4),
        (true, false, 1.0e4),
        (true, true, 0.0),
    ] {
        let unit = if inch { 25.4 } else { 1.0 };
        let at = |x: f64, y: f64| -> V {
            std::array::from_fn(|i| (far * [1.0, -0.7, 0.3][i] + x * ux[i] + y * uy[i]) / unit)
        };
        let mut w = W::default();
        let mut seams = Vec::new();
        let mut faces = Vec::new();
        for (x0, x1, shared, off) in [(0.0, 10.0, 1, 0.0), (10.0 + gap, 20.0, 3, gap)] {
            let vs = [at(x0, 0.0), at(x1, 0.0), at(x1, 5.0), at(x0, 5.0)].map(|p| (w.vertex(p), p));
            let mut uses = Vec::new();
            for i in 0..4 {
                let (a, b) = (vs[i], vs[(i + 1) % 4]);
                // Both arcs run up, about a centre 4 mm behind their ends.
                let (edge, along) = if arc && i == shared {
                    let c = w.circle(at(6.0 + off, 2.5), uz, ux, 22.25_f64.sqrt() / unit);
                    let (a, b, up) = if i == 1 { (a, b, true) } else { (b, a, false) };
                    let e = w.add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", a.0, b.0));
                    (e, up)
                } else {
                    (w.line_edge(a, b, true), true)
                };
                if i == shared {
                    seams.push(edge);
                }
                uses.push(w.oe(edge, along));
            }
            let bound = w.bound(&uses, true, true);
            let plane = w.plane(at(0.0, 0.0), uz, ux);
            faces.push(w.face(&[bound], plane, true));
        }
        let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let ex = w.file_in(&[model], SEW_LIMIT / unit, inch);
        let first = imported(&ex, &ReadOptions::default());
        let sewn = imported(&ex, &ReadOptions::default().closing_gaps());
        let b = &sewn.built[0];
        assert_eq!(b.stitch.as_ref().unwrap().joined.len(), 1);
        assert_eq!(b.edge_repairs.len(), 8);
        let mut most = 0.0_f64;
        for row in &b.edge_repairs {
            let old = first.built.iter().find_map(|x| {
                let &(_, e) = x.edges.iter().find(|e| e.0 == row.entity)?;
                x.body.edge(e)
            });
            let ends = |e: scx_brep::Edge<'_>| [e.start().point(), e.end().point()];
            let [p, q] = ends(old.unwrap());
            let [r, s] = ends(b.body.edge(row.result.unwrap()).unwrap());
            let far = |a: Point3, b: Point3| (a - b).length();
            let own = far(p, r).max(far(q, s)).min(far(p, s).max(far(q, r)));
            most = most.max(own);
            if arc && row.reference == EdgeReference::Replaced {
                assert_eq!((row.entity, row.deviation), (seams[1], None));
                continue;
            }
            // `own` may be rounded up by its last place.
            let stated = row.deviation.unwrap().mm();
            assert!(stated >= own.next_down(), "{own}: {row:?}");
            assert!(stated - own < 1e-10, "{own}: {row:?}");
        }
        assert!((most - gap).abs() < 1e-10, "{most}");
    }
}

/// The cube whose first edge starts at a twin of its first corner: as written the loops
/// through it do not close. Within the allowance the option joins the twin to its corner;
/// 1 mm off it does not, and that face's loop does not close in uv (the pin refuses the body
/// too: its loop is not connected).
#[test]
fn a_vertex_written_twice_is_joined_by_close_gaps_within_the_allowance() {
    let close = ReadOptions::default().closing_gaps();
    for off in [0.0, 5e-6] {
        let ex = cube(BoxStyle {
            dup_vertex: Some(off),
            ..Default::default()
        });
        let on = imported(&ex, &close);
        assert!(on.unbuilt.is_empty(), "{off}: {:?}", on.unbuilt);
        let s = &on.built[0];
        assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
        assert_eq!(counts(s), [2, 2, 6, 12, 8]);
        // The box's volume, to the reach of the moved corner over the surface area.
        assert!((vol(s) - 6000.0).abs() <= 1e-6 + off * 2200.0, "{}", vol(s));
    }
    let ex = cube(BoxStyle {
        dup_vertex: Some(1.0),
        ..Default::default()
    });
    let on = imported(&ex, &close);
    assert!(on.built.is_empty());
    assert!(
        matches!(
            on.unbuilt[0].why,
            BuildError::Pcurve {
                cause: PcurveWriteError::LoopOpen { .. },
                ..
            }
        ),
        "{:?}",
        on.unbuilt
    );
}

/// `n` written as a `RATIONAL_B_SPLINE_SURFACE`, its control points stretched by `sx` along x
/// about x = 1 (an affine image of a rational B-spline is the rational B-spline of its
/// points, so the surface is exactly the stretched one).
fn stretched_rational(w: &mut W, n: &scx_nurbs_surface::NurbsSurface<3>, sx: f64) -> u64 {
    moved_rational(w, n, |_, _, mut p| {
        p[0] = 1.0 + (p[0] - 1.0) * sx;
        p
    })
}

/// `n` written as a `RATIONAL_B_SPLINE_SURFACE` with each control point (row `i` along u,
/// column `j` along v) moved by `to`, its weight kept.
fn moved_rational(
    w: &mut W,
    n: &scx_nurbs_surface::NurbsSurface<3>,
    to: impl Fn(usize, usize, V) -> V,
) -> u64 {
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut rows_of_points = Vec::new();
    let mut rows_of_weights = Vec::new();
    for i in 0..rows {
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for j in 0..cols {
            let p = to(i, j, n.points().points()[i * cols + j]);
            pts.push(format!("#{}", w.pt(p)));
            ws.push(real(n.weights().unwrap().points()[i * cols + j]));
        }
        rows_of_points.push(format!("({})", pts.join(",")));
        rows_of_weights.push(format!("({})", ws.join(",")));
    }
    let knots = |ax: ParamAxis| {
        let kv = n.knot_vector(ax);
        let (k, m): (Vec<f64>, Vec<usize>) = kv.breakpoints().unzip();
        let k: Vec<_> = k.into_iter().map(real).collect();
        let m: Vec<_> = m.iter().map(usize::to_string).collect();
        (kv.degree(), m.join(","), k.join(","))
    };
    let (ud, um, uk) = knots(ParamAxis::U);
    let (vd, vm, vk) = knots(ParamAxis::V);
    w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE({ud},{vd},({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS(({um}),({vm}),({uk}),({vk}),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
        rows_of_points.join(","),
        rows_of_weights.join(",")
    ))
}

/// The upper half of an ellipsoid (semi-axes 7.5 along x, 5 along y and z about (1, 2, 0))
/// whose dome is the exact rational B-spline of the stretched half sphere, closed round its
/// axis with its top row one point, bounded by its rim ellipse alone: no seam edge and no
/// `VERTEX_LOOP` at the top (the pin's `spline_axis_in` pole). The read runs a seam from the
/// rim's vertex up the spline's iso line to the pole, and the solid is `2/3 pi a b c`.
#[test]
fn a_closed_spline_dome_with_no_seam_edge_gets_a_seam_to_its_pole() {
    let (a, r) = (7.5, 5.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    // u a turn, v from the equator (0.5) to the north pole (1).
    let n = ball
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap())
        .unwrap();
    let mut w = W::default();
    let dome = stretched_rational(&mut w, &n, a / r);
    let v = w.vertex([1.0 + a, 2.0, 0.0]);
    let ax = w.axis([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let e = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(r)));
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{e},.T.)"));
    let o = w.oe(rim, true);
    let bound = w.bound(&[o], true, true);
    let top = w.face(&[bound], dome, true);
    let o = w.oe(rim, false);
    let bound = w.bound(&[o], true, true);
    let plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let base = w.face(&[bound], plane, false);
    let shell = closed_shell(&mut w, &[base, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert!(s.recognized.is_empty(), "{:?}", s.recognized);
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    let seams: Vec<_> = s
        .body
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
        .collect();
    assert_eq!(seams.len(), 1);
    // Placed from the sampled feet: the seam owes the placement's proof.
    let owed = seams[0].accuracy().and_then(|r| r.basis.owed());
    assert_eq!(owed, Some(Owed::SeamWinding));
    near(vol(&s), 2.0 / 3.0 * PI * a * r * r);
}

/// A dome of radius 5 about `(1, 2, 0)`: the upper half sphere as its exact rational B-spline,
/// closed round its axis, bounded by its rim circle alone (no seam edge, no `VERTEX_LOOP`),
/// closed by the disc under it, with its top row of control points (one point, the pole)
/// spread round the axis to a ring `spread` across, each point moved straight out from the
/// axis in the plane of the row under it.
fn near_pole_dome(spread: f64) -> Exchange {
    let r = 5.0;
    let c = [1.0, 2.0, 0.0];
    let f = Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    let n = ball
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap())
        .unwrap();
    let cols = n.points().ncols();
    let below: Vec<V> = (0..n.points().nrows())
        .map(|i| n.points().points()[i * cols + cols - 2])
        .collect();
    let mut w = W::default();
    let dome = moved_rational(&mut w, &n, |i, j, p| {
        if j + 1 < cols {
            return p;
        }
        let (dx, dy) = (below[i][0] - c[0], below[i][1] - c[1]);
        let len = fmath::hypot(dx, dy);
        [
            p[0] + 0.5 * spread * dx / len,
            p[1] + 0.5 * spread * dy / len,
            p[2],
        ]
    });
    let v = w.vertex([c[0] + r, c[1], c[2]]);
    let rim = w.circle(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{rim},.T.)"));
    let o = w.oe(rim, true);
    let bound = w.bound(&[o], true, true);
    let top = w.face(&[bound], dome, true);
    let o = w.oe(rim, false);
    let bound = w.bound(&[o], true, true);
    let plane = w.plane(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let base = w.face(&[bound], plane, false);
    let shell = closed_shell(&mut w, &[base, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

/// PF1851, the pin's `spline_axis_in` pole on a near pole: [`near_pole_dome`] with its top
/// row a ring 1e-10 across (an exporter's rounding) builds as the exact dome does, its seam
/// run to the pole, `2/3 pi r^3`; the pin at 303f928276 builds it too (261.7993877991495,
/// its `poles_within` making the side one point first, as scx's reader does). A ring 1e-6
/// across is within the zone of a point too, so the reader makes it one and the dome builds;
/// the pin, taking only the file's uncertainty (1e-7) as its reach there, refuses it (a face
/// round an open surface of revolution with one bound).
#[test]
fn a_closed_spline_dome_with_its_top_a_hair_from_a_point_gets_a_seam_to_its_pole() {
    let want = 2.0 / 3.0 * PI * 125.0;
    for spread in [0.0, 1e-10, 1e-6] {
        let s = built(&near_pole_dome(spread));
        assert_eq!(counts(&s), [2, 2, 2, 3, 2], "{spread}");
        let v = vol(&s);
        assert!((v - want).abs() <= 1e-9 * want, "{spread}: {v} vs {want}");
    }
}

/// The pin's `a_band_on_a_spline_closed_in_both_parameters_keeps_its_face` (#24902): the upper
/// half of a torus (major 20, minor 5) between its rims at radius 15 and 25, closed by the
/// annulus between them, with no seam edge, its face on the torus written as the exact rational
/// B-spline closed in both parameters (round the axis and round the tube). The rims wind round
/// the axis, so the seam runs round the tube on the band's side: the half of the tube through
/// z = 5, not the lower half both rims also bound. The solid is half the torus, `pi^2 R r^2`,
/// as `a_half_torus_between_its_rims_with_no_seam_edge_is_half_the_torus` reads it on the
/// torus itself.
#[test]
fn a_band_on_a_spline_closed_in_both_parameters_keeps_its_face() {
    use scx_surface::Torus;
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let torus = Torus::new(
        f,
        Length::from_mm(20.0),
        Length::from_mm(5.0),
        Sense::Forward,
    )
    .unwrap();
    let n = torus
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let mut w = W::default();
    // Written exactly: stretched by 1 about x = 1.
    let band = stretched_rational(&mut w, &n, 1.0);
    let ring = |w: &mut W, r: f64| {
        let v = w.vertex([r, 0.0, 0.0]);
        let ax = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let k = w.add(format!("CIRCLE('',#{ax},{})", real(r)));
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let (inner, outer) = (ring(&mut w, 15.0), ring(&mut w, 25.0));
    let (ox, iy) = (w.oe(outer, true), w.oe(inner, false));
    let (bx, by) = (w.bound(&[ox], true, true), w.bound(&[iy], false, true));
    let tube = w.face(&[bx, by], band, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (ox, iy) = (w.oe(outer, false), w.oe(inner, true));
    let (bx, by) = (w.bound(&[ox], true, true), w.bound(&[iy], false, true));
    let annulus = w.face(&[bx, by], plane, false);
    let shell = closed_shell(&mut w, &[tube, annulus]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    // The two rims and the added seam.
    assert_eq!(counts(&s), [2, 2, 2, 3, 2]);
    near(vol(&s), PI * PI * 20.0 * 25.0);
    near(
        sheet_area(&s),
        2.0 * PI * PI * 20.0 * 5.0 + PI * (625.0 - 225.0),
    );
}

/// A whole ellipsoid (semi-axes 7.5 along x, 5 along y and z about (1, 2, 0)), the exact
/// rational B-spline of the stretched sphere closed round its axis with both ends of `v` one
/// point, its one face bounded by a slit alone along the spline's column at its first `u` knot
/// (an ellipse arc in the plane y = 2): the pin's `closed_at_poles` and `meridian_slit` on a
/// `Kind::Iso` face. The slit is run on along the column to both poles, out and back, and the
/// face is the whole closed surface: `4/3 pi a b c`, both face senses, no findings. The slit
/// lies between two inside points, from one to a pole, and from pole to pole. Before, the
/// seam pass took the face and it waited for a seam.
#[test]
fn a_closed_spline_ellipsoid_bounded_by_a_slit_along_its_column_is_whole() {
    let (a, r) = (7.5, 5.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    let n = ball
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let want = 4.0 / 3.0 * PI * a * r * r;
    let half = 0.5 * PI;
    for (t0, t1) in [(-0.6, 0.9), (0.3, half), (-half, half)] {
        for same_sense in [true, false] {
            let mut w = W::default();
            let ellipsoid = stretched_rational(&mut w, &n, a / r);
            let at = |t: f64| [1.0 + a * fmath::cos(t), 2.0, r * fmath::sin(t)];
            let (va, vb) = (w.vertex(at(t0)), w.vertex(at(t1)));
            // In the plane y = 2, from +x (t = 0) up toward +z.
            let ax = w.axis([1.0, 2.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            let k = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(r)));
            let e = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k},.T.)"));
            let (o1, o2) = (w.oe(e, true), w.oe(e, false));
            let bound = w.bound(&[o1, o2], true, true);
            let face = w.face(&[bound], ellipsoid, same_sense);
            let shell = closed_shell(&mut w, &[face]);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
            let s = try_built(&w.file(&[solid]))
                .unwrap_or_else(|e| panic!("{t0} {t1} {same_sense}: {e} ({})", e.name()));
            assert!(s.recognized.is_empty(), "{:?}", s.recognized);
            assert!(
                s.findings.list.is_empty(),
                "{t0} {t1} {same_sense}: {:?}",
                s.findings.list
            );
            let v = vol(&s);
            assert!(
                (v - want).abs() <= 1e-6 * want,
                "{t0} {t1} {same_sense}: {v} vs {want}"
            );
        }
    }
}

/// The ellipsoid of [`a_closed_spline_ellipsoid_bounded_by_a_slit_along_its_column_is_whole`]
/// with its slit on another meridian, the circle arc in the plane x = 1, a quarter turn from
/// the column. The pin takes only the column; scx runs the slit on along the iso line through
/// it, cut there, and the face is whole (`4/3 pi a b c`). A slit on the equator, which is no
/// meridian, waits for a seam (`step_waits_seamless`) as the pin refuses it.
#[test]
fn a_closed_spline_ellipsoid_slit_on_another_meridian_is_whole_and_off_every_meridian_waits() {
    let (a, r) = (7.5, 5.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    let n = ball
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let slit = |meridian: bool| {
        let mut w = W::default();
        let ellipsoid = stretched_rational(&mut w, &n, a / r);
        let (at, k): (Box<dyn Fn(f64) -> V>, u64) = if meridian {
            // The circle of radius r about (1, 2, 0) in the plane x = 1, from +y up to +z.
            let k = w.circle([1.0, 2.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], r);
            (
                Box::new(move |t: f64| [1.0, 2.0 + r * fmath::cos(t), r * fmath::sin(t)]),
                k,
            )
        } else {
            // The equator: the ellipse in z = 0.
            let ax = w.axis([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let k = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(r)));
            (
                Box::new(move |t: f64| [1.0 + a * fmath::cos(t), 2.0 + r * fmath::sin(t), 0.0]),
                k,
            )
        };
        let (va, vb) = (w.vertex(at(-0.6)), w.vertex(at(0.9)));
        let e = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k},.T.)"));
        let (o1, o2) = (w.oe(e, true), w.oe(e, false));
        let bound = w.bound(&[o1, o2], true, true);
        let face = w.face(&[bound], ellipsoid, true);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        try_built(&w.file(&[solid]))
    };
    let want = 4.0 / 3.0 * PI * a * r * r;
    let s = slit(true).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    let v = vol(&s);
    assert!((v - want).abs() <= 1e-6 * want, "{v} vs {want}");
    let e = slit(false).map(|_| ()).unwrap_err();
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

/// The ellipsoid of [`a_closed_spline_ellipsoid_bounded_by_a_slit_along_its_column_is_whole`]
/// cut flat at x = -3.5, its seam from pole to pole written as a bound of its own, out and back,
/// beside the rim (a circle of radius 4 that goes round no pole). Whichever of the spline's
/// parameters goes round, whichever bound is marked outer, and with the seam on the spline's
/// first column or a quarter turn from it, the solid is the ellipsoid less the cap (row PF8147):
/// `a b c pi (4 / 3 - (1 - h)^2 (2 + h) / 3)` with `h = 0.6`. The pin reads the cap cut off
/// instead where `v` goes round (docs/12 `spline-seam-loop-round-v-read-as-slit`).
#[test]
fn a_cut_spline_ellipsoid_with_its_seam_as_a_bound_of_its_own_is_the_large_side() {
    let (a, r, h) = (7.5, 5.0, 0.6);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    let n = ball
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let want = a * r * r * PI * (4.0 / 3.0 - (1.0 - h) * (1.0 - h) * (2.0 + h) / 3.0);
    // The exchanged net's normal is turned.
    for (round, net, same_sense) in [("u", n.clone(), true), ("v", n.swapped(), false)] {
        for on_column in [true, false] {
            for seam_outer in [false, true] {
                let what = format!("round {round}, column {on_column}, seam outer {seam_outer}");
                let mut w = W::default();
                let ellipsoid = stretched_rational(&mut w, &net, a / r);
                let ends = [-r, r].map(|z| w.vertex([1.0, 2.0, z]));
                let k = if on_column {
                    // In the plane y = 2, on the side of +x.
                    let ax = w.axis([1.0, 2.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
                    w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(r)))
                } else {
                    // In the plane x = 1, on the side of +y.
                    w.circle([1.0, 2.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], r)
                };
                let seam = w.add(format!("EDGE_CURVE('',#{},#{},#{k},.T.)", ends[0], ends[1]));
                let cut = [1.0 - a * h, 2.0, 0.0];
                let k = w.circle(cut, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.8 * r);
                let v = w.vertex([cut[0], 2.0 + 0.8 * r, 0.0]);
                let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
                let (o, out, back) = (w.oe(rim, true), w.oe(seam, true), w.oe(seam, false));
                let mut bounds = [
                    w.bound(&[o], !seam_outer, true),
                    w.bound(&[out, back], seam_outer, true),
                ];
                if seam_outer {
                    bounds.reverse();
                }
                let side = w.face(&bounds, ellipsoid, same_sense);
                let o = w.oe(rim, false);
                let bound = w.bound(&[o], true, true);
                let plane = w.plane(cut, [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
                let flat = w.face(&[bound], plane, true);
                let shell = closed_shell(&mut w, &[side, flat]);
                let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
                let s = try_built(&w.file(&[solid]))
                    .unwrap_or_else(|e| panic!("{what}: {e} ({})", e.name()));
                assert!(s.findings.list.is_empty(), "{what}: {:?}", s.findings.list);
                assert_eq!(s.faces.len(), 2, "{what}");
                assert!(
                    !s.notes
                        .iter()
                        .any(|n| matches!(n, Note::SlitDropped { .. })),
                    "{what}: {:?}",
                    s.notes
                );
                let v = vol(&s);
                assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} vs {want}");
            }
        }
    }
}

/// The volume of [`bored_egg`], worked out without a kernel (30 digits, two ways): `800 pi` less the
/// hole, over the hole's disc `10 sqrt(1 - y^2 / 100 - z^2 / 36) - 5`.
const BORED_EGG: f64 = 2_452.850_302_994_322;

/// An egg of half axes 10, 10 and 6 on one closed spline, its poles on z and its seam `turn` degrees
/// round from x; with `other`, a slit along another of its meridians ([`egg_slit`]) as one more
/// bound of its face.
fn egg(turn: f64, round_v: bool, other: Option<(f64, [f64; 2])>) -> Exchange {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(10.0), Sense::Forward).unwrap());
    let n = ball
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let n = if round_v { n.swapped() } else { n };
    let mut w = W::default();
    let surface = moved_rational(&mut w, &n, |_, _, [x, y, z]| [x, y, 0.6 * z]);
    let poles = [-90.0, 90.0].map(|t| egg_corner(&mut w, turn, t));
    let mut bounds = vec![egg_slit(&mut w, turn, poles, true)];
    if let Some((at, ends)) = other {
        let ends = ends.map(|t| egg_corner(&mut w, at, t));
        bounds.push(egg_slit(&mut w, at, ends, false));
    }
    // The exchanged net's normal is turned.
    let face = w.face(&bounds, surface, !round_v);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

/// A vertex on [`egg`]'s meridian `at` degrees round from x, `up` degrees up from the equator; a
/// pole is at 90 or -90.
fn egg_corner(w: &mut W, at: f64, up: f64) -> u64 {
    let (s, c) = fmath::sin_cos(at.to_radians());
    let (z, r) = fmath::sin_cos(up.to_radians());
    w.vertex([10.0 * r * c, 10.0 * r * s, 6.0 * z])
}

/// A bound out along [`egg`]'s meridian `at` degrees round from x and back, from its corner `a` up
/// to its corner `b`.
fn egg_slit(w: &mut W, at: f64, [a, b]: [u64; 2], outer: bool) -> u64 {
    let (s, c) = fmath::sin_cos(at.to_radians());
    let ax = w.axis([0.0; 3], [s, -c, 0.0], [c, s, 0.0]);
    let k = w.add(format!("ELLIPSE('',#{ax},10.,6.)"));
    let e = w.add(format!("EDGE_CURVE('',#{a},#{b},#{k},.T.)"));
    let (out, back) = (w.oe(e, true), w.oe(e, false));
    w.bound(&[out, back], outer, true)
}

/// [`egg`] with a blind hole of radius 2 along x, 5 deep, as this crate writes it. The hole's rim
/// lies in no plane and goes round no pole.
fn bored_egg(turn: f64, round_v: bool) -> String {
    let egg = built(&egg(turn, round_v, None));
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = Frame::new(Point3::new(5.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let [r, h] = [2.0, 10.0].map(Length::from_mm);
    let bore = scx_make::cylinder(&at, r, h, &mut cx).unwrap().body;
    let cut = scx_boolean::boolean(&egg.body, &bore, scx_boolean::BooleanOp::Subtract, &mut cx);
    let body = &cut.unwrap().body;
    let file = scx_step::write::write_bodies(
        "part",
        &[scx_step::write::Body::new("egg", body)],
        &scx_step::write::WriteOptions::default(),
        &mut cx,
    );
    file.unwrap().into_parts().0.text
}

/// `text` ([`bored_egg`]'s) with the egg's rim marked as the face's outer bound and its seam not,
/// and with more slits, up a meridian so many degrees round from x and with a vertex at each of
/// some heights, in degrees up from the equator: a bound from each to the next. They are beside the
/// seam, or in its place.
fn rim_marked_outer(text: &str, more: Option<(f64, &[f64], bool)>) -> Exchange {
    let Some((at, heights, beside)) = more else {
        return rim_marked_outer_beside(text, None);
    };
    let bounds = |w: &mut W| {
        let corners: Vec<u64> = heights.iter().map(|&t| egg_corner(w, at, t)).collect();
        let ends = corners.windows(2);
        ends.map(|ends| egg_slit(w, at, [ends[0], ends[1]], false))
            .collect()
    };
    rim_marked_outer_beside(text, Some((&bounds, beside)))
}

/// The bounds a test adds to a file.
type Bounds<'a> = &'a dyn Fn(&mut W) -> Vec<u64>;

/// [`rim_marked_outer`] with the bounds the first of `more` writes, beside the seam or in its place.
fn rim_marked_outer_beside(text: &str, more: Option<(Bounds<'_>, bool)>) -> Exchange {
    let record = |id: &str| -> &str {
        let from = text.find(&format!("\n{id}=")).unwrap() + 1;
        text[from..].split_once(';').unwrap().0
    };
    let ids = |s: &str| -> Vec<String> {
        s.split('#')
            .skip(1)
            .map(|r| {
                format!(
                    "#{}",
                    r.split(|c: char| !c.is_ascii_digit()).next().unwrap()
                )
            })
            .collect()
    };
    // The one bound no face has as its outer one is the rim on the egg.
    let marked: Vec<&str> = text
        .lines()
        .filter(|l| l.contains("=FACE_BOUND("))
        .collect();
    let [rim] = marked[..] else {
        panic!("{marked:?}");
    };
    let rim = rim.split_once('=').unwrap().0;
    let is_egg = |l: &&str| l.contains("=ADVANCED_FACE(") && ids(l).contains(&rim.to_string());
    let face = text.lines().find(is_egg).unwrap();
    let seam = ids(face)
        .into_iter()
        .find(|b| record(b).contains("=FACE_OUTER_BOUND("))
        .unwrap();
    let mut data = text.to_string();
    for (id, from, to) in [
        (rim, "=FACE_BOUND(", "=FACE_OUTER_BOUND("),
        (&seam, "=FACE_OUTER_BOUND(", "=FACE_BOUND("),
    ] {
        let was = record(id);
        data = data.replace(was, &was.replace(from, to));
    }
    if let Some((more, beside)) = more {
        let mut w = W {
            n: 900_000,
            ..W::default()
        };
        let mut bounds = String::new();
        for bound in more(&mut w) {
            let _ = write!(bounds, "#{bound},");
        }
        if beside {
            let _ = write!(bounds, "{seam},");
        }
        data = data.replace(face, &face.replace(&format!("{seam},"), &bounds));
        let end = data.rfind("ENDSEC;").unwrap();
        data.insert_str(end, &w.s);
    }
    parse(&data).unwrap().exchange
}

/// The one body of `ex` is [`bored_egg`]'s: the egg, the hole's wall and its floor, clean under the
/// full check, its volume [`BORED_EGG`]. Returns the slits left out, by their number of edges.
#[track_caller]
fn is_the_bored_egg(what: &str, ex: &Exchange) -> Vec<usize> {
    let s = try_built(ex).unwrap_or_else(|e| panic!("{what}: {e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{what}: {:?}", s.findings.list);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let full = scx_check::check(&s.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(full.is_clean(), "{what}: {full:?}");
    assert_eq!(s.body.faces().len(), 3, "{what}");
    let v = vol(&s);
    assert!((v - BORED_EGG).abs() <= 1e-6 * BORED_EGG, "{what}: {v}");
    let left_out = |n: &Note| match n {
        Note::SlitDropped { edges, .. } => Some(*edges),
        _ => None,
    };
    s.notes.iter().filter_map(left_out).collect()
}

/// An egg's hole is a hole in it where the file marks the hole's rim as the outer bound and the
/// egg's own seam as another: near the seam, a quarter turn from it and opposite, and whichever
/// parameter goes round.
#[test]
fn a_hole_in_a_closed_spline_marked_as_its_outer_bound_is_a_hole() {
    for (turn, round_v) in [(30.0, false), (90.0, true), (180.0, false), (180.0, true)] {
        let what = format!("seam at {turn}, round v {round_v}");
        let ex = rim_marked_outer(&bored_egg(turn, round_v), None);
        assert!(is_the_bored_egg(&what, &ex).is_empty(), "{what}");
    }
}

/// A slit that is not the seam says nothing of the egg and is left out, beside the seam and where
/// the file gives none: part of the way along another meridian, and up to a pole. Before, it stayed
/// in the face, or the body was refused, or without the seam the egg was read as the hole's plug.
#[test]
fn a_slit_that_is_not_a_closed_splines_seam_is_left_out() {
    for (turn, round_v) in [(90.0, false), (180.0, true)] {
        let text = bored_egg(turn, round_v);
        for ends in [[-20.0, 30.0], [10.0, 90.0]] {
            for seam in [true, false] {
                let what = format!("seam at {turn}, round v {round_v}, {ends:?}, given {seam}");
                let ex = rim_marked_outer(&text, Some((turn + 40.0, &ends, seam)));
                assert_eq!(is_the_bored_egg(&what, &ex), [1], "{what}");
            }
            // The whole egg, bounded by its seam alone.
            let s = built(&egg(turn, round_v, Some((turn + 40.0, ends))));
            assert_eq!(s.body.faces().len(), 1);
            near(vol(&s), 800.0 * PI);
        }
    }
}

/// So are slits that go the other way, along a circle round the poles: beside the seam and, where
/// the file gives none, across the line the spline starts at; and two that share a vertex, one each
/// way.
#[test]
fn slits_both_ways_round_a_closed_spline_are_left_out() {
    for (turn, round_v) in [(90.0, false), (180.0, true)] {
        let text = bored_egg(turn, round_v);
        let round = |w: &mut W, up: f64, ends: [(f64, u64); 2]| {
            let (z, r) = fmath::sin_cos(f64::to_radians(up));
            let (s, c) = fmath::sin_cos(f64::to_radians(ends[0].0));
            let k = w.circle([0.0, 0.0, 6.0 * z], [0.0, 0.0, 1.0], [c, s, 0.0], 10.0 * r);
            let [a, b] = ends.map(|(_, v)| v);
            let e = w.add(format!("EDGE_CURVE('',#{a},#{b},#{k},.T.)"));
            let (out, back) = (w.oe(e, true), w.oe(e, false));
            w.bound(&[out, back], false, true)
        };
        let beside = |w: &mut W| {
            let ends = [turn + 20.0, turn + 50.0].map(|at| (at, egg_corner(w, at, 40.0)));
            vec![round(w, 40.0, ends)]
        };
        let across = |w: &mut W| {
            let ends = [turn - 20.0, turn + 20.0].map(|at| (at, egg_corner(w, at, 40.0)));
            vec![round(w, 40.0, ends)]
        };
        let both_ways = |w: &mut W| {
            let [a, b] = [turn + 20.0, turn + 50.0].map(|at| (at, egg_corner(w, at, 40.0)));
            let up = egg_corner(w, turn + 50.0, 60.0);
            vec![
                round(w, 40.0, [a, b]),
                egg_slit(w, turn + 50.0, [b.1, up], false),
            ]
        };
        for (what, bounds, seam, gone) in [
            ("beside", &beside as Bounds<'_>, true, 1),
            ("beside, no seam", &beside, false, 1),
            ("across", &across, false, 1),
            ("both ways", &both_ways, true, 2),
            ("both ways, no seam", &both_ways, false, 2),
        ] {
            let what = format!("{what}, seam at {turn}, round v {round_v}");
            let ex = rim_marked_outer_beside(&text, Some((bounds, seam)));
            let out = is_the_bored_egg(&what, &ex);
            assert_eq!(out.iter().sum::<usize>(), gone, "{what}: {out:?}");
        }
    }
}

/// The egg's seam written as two bounds that meet at a vertex, each up to one pole, is not taken
/// for two slits and left out. Such a file is refused today for the vertex its two loops share;
/// read, it has to be the egg with nothing left out.
#[test]
fn a_closed_splines_seam_in_two_bounds_is_not_left_out() {
    for (turn, round_v) in [(90.0, false), (180.0, true)] {
        let what = format!("seam at {turn}, round v {round_v}");
        let pieces = [-90.0, 10.0, 90.0];
        let ex = rim_marked_outer(&bored_egg(turn, round_v), Some((turn, &pieces, false)));
        match try_built(&ex) {
            Err(e) => assert_eq!(e.name(), "vertex_on_two_loops", "{what}: {e}"),
            Ok(_) => assert!(is_the_bored_egg(&what, &ex).is_empty(), "{what}"),
        }
    }
}

/// A patch of the elliptic tube of [`stretched_rational`] (semi-axes 7.5 along x and 5 along
/// y about (1, 2)), written as its exact rational B-spline over the angles `0..turn` (a turn
/// for the closed tube, half a turn for an open half), between the angles `t0` and `t1` and
/// the heights 2 and 8: two arcs of its ellipses and two of its straight lines, alone as a
/// sheet.
fn elliptic_patch(turn: f64, t0: f64, t1: f64) -> Exchange {
    elliptic_patch_off(turn, (t0, t1), 0.0, 1e-7)
}

/// [`elliptic_patch`] with the two arcs written on ellipses `off` wider in both semi-axes
/// (off the tube by about `off` all along), in a file stating `uncertainty` (mm).
fn elliptic_patch_off(turn: f64, (t0, t1): (f64, f64), off: f64, uncertainty: f64) -> Exchange {
    let (a, bb) = (7.5, 5.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(bb), Sense::Forward).unwrap());
    let whole = round.domain().u.period().unwrap();
    let n = round
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, whole * turn, 10.0).unwrap())
        .unwrap();
    let mut w = W::default();
    let surface = stretched_rational(&mut w, &n, a / bb);
    let at = |t: f64, z: f64| [1.0 + a * fmath::cos(t), 2.0 + bb * fmath::sin(t), z];
    let [p00, p10, p11, p01] = [at(t0, 2.0), at(t1, 2.0), at(t1, 8.0), at(t0, 8.0)];
    let [v00, v10, v11, v01] = [p00, p10, p11, p01].map(|p| w.vertex(p));
    let arc = |w: &mut W, z: f64, s: u64, e: u64| {
        let ax = w.axis([1.0, 2.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let el = w.add(format!(
            "ELLIPSE('',#{ax},{},{})",
            real(a + off),
            real(bb + off)
        ));
        w.add(format!("EDGE_CURVE('',#{s},#{e},#{el},.T.)"))
    };
    let bottom = arc(&mut w, 2.0, v00, v10);
    let top = arc(&mut w, 8.0, v01, v11);
    let right = w.line_edge((v10, p10), (v11, p11), true);
    let left = w.line_edge((v00, p00), (v01, p01), true);
    let oes = [
        w.oe(bottom, true),
        w.oe(right, true),
        w.oe(top, false),
        w.oe(left, false),
    ];
    let bx = w.bound(&oes, true, true);
    let face = w.face(&[bx], surface, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let item = w.add(format!("SHELL_BASED_SURFACE_MODEL('patch',(#{shell}))"));
    w.file_in(&[item], uncertainty, false)
}

/// The pin's `reseam` (`reseamed`, `gap_middle_of`): a face lying across a closed spline's
/// seam with no seam edge. The pin moves the patch's start into the widest gap its boundary
/// leaves; scx lifts the loop across the period as it is, so the face is built on the patch
/// as written, with the area of the same patch lying away from the seam (the ellipse's
/// mirror image across its minor axis).
#[test]
fn a_patch_across_a_closed_splines_seam_is_built_as_one_away_from_it() {
    let across = built(&elliptic_patch(1.0, -PI / 6.0, PI / 6.0));
    let away = built(&elliptic_patch(1.0, 5.0 * PI / 6.0, 7.0 * PI / 6.0));
    assert_eq!(across.faces.len(), 1);
    let (x, y) = (sheet_area(&across), sheet_area(&away));
    assert!((x - y).abs() < 1e-9 * y, "{x} against {y}");
}

/// The closed elliptic tube of [`stretched_rational`] between the heights 2 and 8, as a
/// band bounded by its own seam: the file's line at the angle `t0`, used both ways, between
/// the two full ellipses started there. Alone as a sheet.
fn elliptic_band(t0: f64) -> Exchange {
    let (a, bb) = (7.5, 5.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(bb), Sense::Forward).unwrap());
    let whole = round.domain().u.period().unwrap();
    let n = round
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, whole, 10.0).unwrap())
        .unwrap();
    let mut w = W::default();
    let surface = stretched_rational(&mut w, &n, a / bb);
    let at = |z: f64| [1.0 + a * fmath::cos(t0), 2.0 + bb * fmath::sin(t0), z];
    let (p0, p1) = (at(2.0), at(8.0));
    let (v0, v1) = (w.vertex(p0), w.vertex(p1));
    let rim = |w: &mut W, z: f64, v: u64| {
        let ax = w.axis([1.0, 2.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let el = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(bb)));
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{el},.T.)"))
    };
    let bottom = rim(&mut w, 2.0, v0);
    let top = rim(&mut w, 8.0, v1);
    let seam = w.line_edge((v0, p0), (v1, p1), true);
    let oes = [
        w.oe(bottom, true),
        w.oe(seam, true),
        w.oe(top, false),
        w.oe(seam, false),
    ];
    let bx = w.bound(&oes, true, true);
    let face = w.face(&[bx], surface, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let item = w.add(format!("SHELL_BASED_SURFACE_MODEL('band',(#{shell}))"));
    w.file(&[item])
}

/// The pin's `start_splines_clear_of_faces` second case (`restarted`, #18779): a band round
/// a closed spline bounded by its own seam off the start of the spline's knots (a band round a
/// hole as a general placement writes it). The pin starts the spline anew at the seam so its
/// two uses are the knots' two ends; scx lifts the loop across the period, so the seam's two
/// uses are a period apart wherever the seam is. Each band has the whole tube's area between
/// the heights: the ellipse's perimeter times 6.
#[test]
fn a_band_bounded_by_its_own_seam_off_a_closed_splines_start_is_the_whole_band() {
    let (a, bb) = (7.5_f64, 5.0_f64);
    // The perimeter by the trapezoid rule, exact to rounding for a smooth periodic integrand.
    let n = 4096;
    let perimeter: f64 = (0..n)
        .map(|i| {
            let t = 2.0 * PI * f64::from(i) / f64::from(n);
            fmath::hypot(a * fmath::sin(t), bb * fmath::cos(t))
        })
        .sum::<f64>()
        * 2.0
        * PI
        / f64::from(n);
    let truth = 6.0 * perimeter;
    for t0 in [0.0, 0.7, 2.0, PI, 4.5] {
        let s = try_built(&elliptic_band(t0)).unwrap_or_else(|e| panic!("{t0}: {e:?}"));
        assert_eq!(s.faces.len(), 1);
        let x = sheet_area(&s);
        assert!(
            (x - truth).abs() < 1e-8 * truth,
            "{t0}: {x} against {truth}"
        );
    }
}

/// The pin's `extend` (`extended`, `MAX_EXTENSION`): a face whose edges run a little past
/// its spline patch's knot range (the open half tube, the face from just before its start, or
/// to just past its end) is built on the patch continued by its end pieces, with a note,
/// and has the area of the same patch on the closed tube, which reaches it. Past ten percent
/// of the end span (a quarter turn; five percent before the pin's #30048) the patch is not
/// continued and the face is refused, as the pin's record refuses a pcurve past the knot range.
#[test]
fn a_spline_patch_short_of_its_edges_is_continued_to_them() {
    // -0.1 is 6.4% of the quarter turn: refused before #30048, continued since
    for (t0, t1) in [
        (-0.001, 0.4),
        (-0.05, 0.4),
        (-0.1, 0.4),
        (PI - 0.4, PI + 0.01),
    ] {
        let s = built(&elliptic_patch(0.5, t0, t1));
        let truth = sheet_area(&built(&elliptic_patch(1.0, t0, t1)));
        let x = sheet_area(&s);
        assert!(
            (x - truth).abs() < 1e-9 * truth,
            "{t0} {t1}: {x} against {truth}"
        );
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::PatchContinued { .. })),
            "{t0} {t1}: {:?}",
            s.notes
        );
    }
    let on = built(&elliptic_patch(0.5, 0.0, 0.4));
    assert!(
        !on.notes
            .iter()
            .any(|n| matches!(n, Note::PatchContinued { .. }))
    );
    // -0.2 is 12.7% of the quarter turn
    let past = try_built(&elliptic_patch(0.5, -0.2, 0.4)).unwrap_err();
    assert!(matches!(past, BuildError::PastPatch { .. }), "{past:?}");
}

/// Row PF1836: a face's arcs run a little past its spline patch's start and lie 2e-3 mm off
/// the tube all along (as a producer's ellipse beside its bicubic). In a file stating 0.01 mm
/// the patch is continued to them and the face built, the arcs on the continued patch at their
/// gap, as the pin continues the patch and its edge tolerance takes the gap.
///
/// Row PF2871 (ruling 12-11): stated 1e-7 mm, the continued patch still leaves them past the
/// allowance (the test expected `step_edge_past_patch` before this row), but their gap on it
/// is within the body's rule for a raised gap (2e-3 x 1000 under the sheet's 6.35 mm), so the
/// face is built on the continued patch with each arc raised to its gap there, and the body
/// passes the Full check. Arcs 0.05 mm off (50 mm past the sheet's size) still refuse.
#[test]
fn an_edge_past_a_patch_end_within_the_stated_uncertainty_is_kept_on_the_continued_patch() {
    let file = |off, uncertainty| elliptic_patch_off(0.5, (-0.01, 0.4), off, uncertainty);
    for uncertainty in [0.01, 1e-7] {
        let s =
            try_built(&file(2e-3, uncertainty)).unwrap_or_else(|e| panic!("{uncertainty}: {e:?}"));
        assert_eq!(s.faces.len(), 1);
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::PatchContinued { .. })),
            "{uncertainty}: {:?}",
            s.notes
        );
        assert!(
            s.findings.list.is_empty() && s.findings.undecided.is_empty(),
            "{uncertainty}: {:?}",
            s.findings
        );
        let full = {
            let doc = Document::default();
            let (settings, stop) = (Settings::new(), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::check(&s.body, &mut cx, scx_check::Scope::Full).unwrap()
        };
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{uncertainty}: {full:?}"
        );
        if uncertainty < 2e-3 {
            // Past the file's claim: each arc's gap on the continued patch is a raise, at
            // about the 2e-3 mm it stands off, never the larger gap on the patch as given.
            let arcs: Vec<_> = s
                .raised
                .iter()
                .filter(|r| r.gap == GapKind::EdgeToFace)
                .collect();
            assert_eq!(arcs.len(), 2, "{:?}", s.raised);
            assert!(
                arcs.iter().all(|r| r.after >= 1.9e-3 && r.after <= 2.1e-3),
                "{arcs:?}"
            );
        }
    }
    let past = try_built(&file(0.05, 1e-7)).unwrap_err();
    assert!(matches!(past, BuildError::PastPatch { .. }), "{past:?}");
}

/// [`try_built`] in a context under `proofs`.
fn try_built_under(ex: &Exchange, proofs: Proofs) -> Result<Built, BuildError> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let stop = Stop::new();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// Row SD147 (`Owed::StepEdgeGap`): under Sample an edge's gap from a spline face is left to
/// its fitted pcurve, as the pin takes the trim fit's distance on import. On the elliptic
/// patch with its arcs on the tube, the sampled build is Prove's body, and the edges record the
/// deferral. With the arcs 2e-3 mm off the tube (in a file stating 0.01 mm, and in one stating
/// 1e-7 mm, where that is a raise), the fit cannot place them within the zone, so the body is
/// built again with their gaps proved: each arc records about the 2e-3 it stands off, as under
/// Prove, with Prove's raises, the check is clean, and no edge owes the deferral. A sampled
/// build never keeps an edge off its face.
#[test]
fn a_sampled_import_proves_an_edge_standing_off_its_spline_face() {
    let owes = |b: &Built| {
        b.body
            .edges()
            .filter(|e| {
                e.accuracy()
                    .is_some_and(|r| r.basis.deferred() == Some(Owed::StepEdgeGap))
            })
            .count()
    };
    let accuracies = |b: &Built| {
        let mut a: Vec<f64> = b
            .body
            .edges()
            .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()))
            .filter(|&a| a > 0.0)
            .collect();
        a.sort_by(f64::total_cmp);
        a
    };
    let raised = |b: &Built| {
        b.raised
            .iter()
            .filter(|r| r.gap == GapKind::EdgeToFace)
            .map(|r| r.after)
            .collect::<Vec<_>>()
    };
    for (off, uncertainty) in [(0.0, 1e-7), (2e-3, 0.01), (2e-3, 1e-7)] {
        let at = format!("{off} in {uncertainty}");
        let ex = elliptic_patch_off(0.5, (0.3, 2.5), off, uncertainty);
        let prove = try_built_under(&ex, Proofs::Prove).unwrap();
        let sample = try_built_under(&ex, Proofs::Sample).unwrap();
        for b in [&prove, &sample] {
            assert!(
                b.findings.list.is_empty() && b.findings.undecided.is_empty(),
                "{at}: {:?}",
                b.findings
            );
        }
        assert_eq!(
            [sample.body.faces().count(), sample.body.edges().count()],
            [prove.body.faces().count(), prove.body.edges().count()],
            "{at}"
        );
        assert_eq!(owes(&prove), 0, "{at}");
        assert_eq!(accuracies(&sample), accuracies(&prove), "{at}");
        assert_eq!(raised(&sample), raised(&prove), "{at}");
        if off == 0.0 {
            assert!(accuracies(&sample).is_empty(), "{at}");
            assert!(owes(&sample) >= 2, "{at}");
        } else {
            let arcs = accuracies(&sample);
            assert!(
                arcs.len() >= 2 && arcs.iter().all(|&g| (1.9e-3..=2.1e-3).contains(&g)),
                "{at}: {arcs:?}"
            );
            assert_eq!(
                raised(&sample).len(),
                usize::from(uncertainty < off) * 2,
                "{at}"
            );
            assert_eq!(owes(&sample), 0, "{at}");
        }
    }
}

/// A quarter cone written as a rational spline patch whose `v` start is collapsed to its apex
/// (1, 2, 0) (semi-axes `5 x stretch` and 5 at z = 10), in a file stating 0.01 mm, and a face
/// on it bounded by two of its lines from z = 8 run `past` beyond the apex, a short line
/// between their ends there, and the ellipse at z = 8. A `stretch` of 1.5 is an elliptic cone
/// (no quadric, so read as the spline it is); 1.0 is a circular one, which the reader
/// recognises as a cone.
fn cone_patch_past_apex(past: f64, stretch: f64) -> Exchange {
    cone_patch_past_apex_in(past, stretch, 0.01)
}

/// [`cone_patch_past_apex`] in a file stating `tol` mm.
fn cone_patch_past_apex_in(past: f64, stretch: f64, tol: f64) -> Exchange {
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(5.0), Sense::Forward).unwrap());
    let whole = round.domain().u.period().unwrap();
    let n = round
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, whole * 0.25, 10.0).unwrap())
        .unwrap();
    let mut w = W::default();
    let surface = moved_rational(&mut w, &n, |_, _, mut p| {
        let k = p[2] / 10.0;
        p[0] = 1.0 + (p[0] - 1.0) * k * stretch;
        p[1] = 2.0 + (p[1] - 2.0) * k;
        p
    });
    let on = |t: f64, z: f64| {
        [
            1.0 + 0.5 * stretch * z * fmath::cos(t),
            2.0 + 0.5 * z * fmath::sin(t),
            z,
        ]
    };
    let beyond = |t: f64| {
        let d = on(t, 10.0);
        let d = [d[0] - 1.0, d[1] - 2.0, d[2]];
        let l = fmath::hypot(fmath::hypot(d[0], d[1]), d[2]);
        [
            1.0 - past * d[0] / l,
            2.0 - past * d[1] / l,
            -past * d[2] / l,
        ]
    };
    let (t0, t1) = (0.3, 1.2);
    let [pb, pc, qc, qb] = [on(t0, 8.0), on(t1, 8.0), beyond(t1), beyond(t0)];
    let [vb, vc, uc, ub] = [pb, pc, qc, qb].map(|p| w.vertex(p));
    let ax = w.axis([1.0, 2.0, 8.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = w.add(format!(
        "ELLIPSE('',#{ax},{},{})",
        real(4.0 * stretch),
        real(4.0)
    ));
    let rim = w.add(format!("EDGE_CURVE('',#{vb},#{vc},#{circle},.T.)"));
    let down_c = w.line_edge((vc, pc), (uc, qc), true);
    let across = w.line_edge((uc, qc), (ub, qb), true);
    let up_b = w.line_edge((ub, qb), (vb, pb), true);
    let oes = [
        w.oe(rim, true),
        w.oe(down_c, true),
        w.oe(across, true),
        w.oe(up_b, true),
    ];
    let bx = w.bound(&oes, true, true);
    let face = w.face(&[bx], surface, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let item = w.add(format!("SHELL_BASED_SURFACE_MODEL('cone',(#{shell}))"));
    w.file_in(&[item], tol, false)
}

/// Row PF2871 (review 12-11): a face whose lines run 2e-3 mm past its patch's side collapsed
/// to a point (an elliptic cone's apex), in a file stating 0.01 mm, is refused: the patch
/// continued to them has that side as an inner pole line, which the check refuses
/// (`HasInternalPole`), so it is never kept, though the lines lie on it within the allowance
/// (before this row the face was built on it with an `InternalPole` finding). The continued
/// patch's refusal (`step_edge_past_patch`) is held, and the face's draft on the patch as
/// given then refuses first: its lines' ends past the apex are off their vertices by 2e-3 mm,
/// past the short edge's reach between them.
#[test]
fn an_edge_past_a_patch_side_collapsed_to_a_point_is_refused() {
    let past = try_built(&cone_patch_past_apex(2e-3, 1.5));
    assert!(
        matches!(
            past,
            Err(BuildError::PastPatch { .. }
                | BuildError::Unfinished {
                    cause: FinishCause::Geometry(GeometryCause::UseEndOffVertex { .. }),
                    ..
                })
        ),
        "{:?}",
        past.as_ref().map(|b| (&b.notes, &b.findings))
    );
}

/// Rows PF2909, PF2928 (12-11): the same face on a circular cone (read as a `Cone`, so no
/// patch is continued) is built as the pin builds it, one face from the rim to the apex,
/// Full-clean. The lines' pcurves end at the apex (their projection: the ruling to the apex,
/// then the apex), the short edge between their ends is collapsed within the 2e-3 mm the
/// lines stand off the cone, and the collapsed edge at the pole joint records how far its
/// vertex stands off the apex, about 2e-3 mm (claim `CurveOnSurfaces`), so its use turns
/// along the apex's line from one line's `u` to the other's. Before PF2909 the import never
/// ended (the reader added collapsed edges there without end); before PF2928 it was refused
/// with the writer's `PoleNeedsEdge` (that test is this one now).
#[test]
fn an_edge_past_a_circular_cone_apex_is_built_ending_at_the_apex() {
    let s = built(&cone_patch_past_apex(2e-3, 1.0));
    assert_eq!(s.faces.len(), 1);
    let full = {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::check(&s.body, &mut cx, scx_check::Scope::Full).unwrap()
    };
    assert!(
        full.list.is_empty() && full.undecided.is_empty(),
        "{full:?}"
    );
    // The sector of the cone of radius 4 at height 8 over 0.9 rad: half the angle times the
    // radius times the slant height.
    near(sheet_area(&s), 0.45 * 4.0 * fmath::hypot(4.0, 8.0));
    let poles: Vec<_> = s
        .body
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .collect();
    assert_eq!(poles.len(), 1);
    let Some(Basis::Certified(cert)) = poles[0].accuracy().map(|r| &r.basis) else {
        panic!("{:?}", poles[0].accuracy())
    };
    assert_eq!(cert.claim, Claim::CurveOnSurfaces);
    let bound = cert.bound.mm();
    assert!((1.99e-3..=2e-3 + 1e-5).contains(&bound), "{bound}");
    saves(&s);
}

/// Row PF2928 (cone-review-1, 12-11): the same face in a file stating 1e-3 mm, its lines 2e-3
/// past the apex: the vertex stands off the pole past the file's allowance, so no collapsed
/// edge is added and the face is refused for that, `PoleEdgeOffPole` (not `PoleNeedsEdge`,
/// whose text says to add an edge).
#[test]
fn a_cone_apex_vertex_past_the_allowance_is_refused_as_off_the_pole() {
    let got = try_built(&cone_patch_past_apex_in(2e-3, 1.0, 1e-3));
    assert!(
        matches!(
            got,
            Err(BuildError::Pcurve {
                cause: PcurveWriteError::PoleEdgeOffPole { .. },
                ..
            })
        ),
        "{:?}",
        got.as_ref().map(|b| (&b.notes, &b.findings))
    );
}

/// Row SD220 (12-08): a face whose arcs lie 2e-3 mm off its spline patch all along but within
/// its knot range (in a file stating 0.01 mm) is built on the patch as given, with no note:
/// continuing the patch puts no arc nearer, so nothing is continued, as the pin continues a
/// patch only where the face's pcurves run past its knot range.
#[test]
fn a_patch_whose_off_edges_no_continuation_brings_nearer_is_left_as_given() {
    let s = try_built(&elliptic_patch_off(0.5, (0.05, 0.4), 2e-3, 0.01))
        .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(s.faces.len(), 1);
    assert!(
        !s.notes
            .iter()
            .any(|n| matches!(n, Note::PatchContinued { .. })),
        "{:?}",
        s.notes
    );
}

// ---- replicas (the pin's `CURVE_REPLICA` and `SURFACE_REPLICA`) ----

/// Whether the build turned a face, an edge or a shell of the file (its sense was wrong).
fn turned(b: &Built) -> bool {
    b.notes.iter().any(|n| {
        matches!(
            n,
            Note::TurnedFace { .. } | Note::TurnedEdge { .. } | Note::TurnedShell { .. }
        )
    })
}

/// The closed cylinder of `cylinder` `c` (radius 5 about (1, 2), 0 to 10 high) with its side
/// on `c.surface`, the face's sense `same_sense` and its loop run about the outward normal.
fn cylinder_solid(mut w: W, c: &Cyl, same_sense: bool) -> Exchange {
    let [b, t] = c.circles;
    let ring = [(b, true), (c.seam, true), (t, false), (c.seam, false)];
    let oes: Vec<u64> = ring.iter().map(|&(e, o)| w.oe(e, o)).collect();
    let bound = w.bound(&oes, true, true);
    let side_face = w.face(&[bound], c.surface, same_sense);
    let ob = w.oe(b, false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(t, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

/// A `CARTESIAN_TRANSFORMATION_OPERATOR_3D` written `('', '', axis1, axis2, origin, scale,
/// axis3)`, each axis `None` for `$`.
fn operator(w: &mut W, axes: [Option<V>; 3], origin: V, scale: Option<f64>) -> u64 {
    let mut dir = |d: Option<V>| d.map_or_else(|| "$".to_owned(), |d| format!("#{}", w.dir(d)));
    let (a1, a2, a3) = (dir(axes[0]), dir(axes[1]), dir(axes[2]));
    let o = w.pt(origin);
    let k = scale.map_or_else(|| "$".to_owned(), real);
    w.add(format!(
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',{a1},{a2},#{o},{k},{a3})"
    ))
}

/// The pin's `a_face_on_a_surface_replica_is_the_moved_surface`: the side of the cylinder on
/// a `SURFACE_REPLICA` of the cylinder 7 mm lower, moved up by an operator written with every
/// attribute, without its description, or with only its origin. The same solid each time.
#[test]
fn a_face_on_a_surface_replica_is_the_moved_surface() {
    let up = [1.0, 0.0, 0.0];
    for form in 0..3 {
        let mut w = W::default();
        let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
        let a = w.axis([1.0, 2.0, -7.0], [0.0, 0.0, 1.0], up);
        let parent = w.add(format!("CYLINDRICAL_SURFACE('',#{a},5.)"));
        let op = match form {
            0 => operator(
                &mut w,
                [Some(up), Some([0.0, 1.0, 0.0]), Some([0.0, 0.0, 1.0])],
                [0.0, 0.0, 7.0],
                Some(1.0),
            ),
            1 => {
                let (x, y, z) = (w.dir(up), w.dir([0.0, 1.0, 0.0]), w.dir([0.0, 0.0, 1.0]));
                let o = w.pt([0.0, 0.0, 7.0]);
                w.add(format!(
                    "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#{x},#{y},#{o},1.,#{z})"
                ))
            }
            _ => operator(&mut w, [None; 3], [0.0, 0.0, 7.0], None),
        };
        c.surface = w.add(format!("SURFACE_REPLICA('',#{parent},#{op})"));
        let s = built(&cylinder_solid(w, &c, true));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{form}");
        assert!(!turned(&s), "{:?}", s.notes);
        near(vol(&s), PI * 25.0 * 10.0);
    }
}

/// The pin's `surface_replica_of_a_swept_surface_moves_its_profile` (#24325, a moved copy's
/// swept faces as an FCStd export writes them): the side of the cylinder on a `SURFACE_REPLICA`
/// of a swept surface 7 mm lower, the circle extruded along z or the line x = 6 revolved about
/// the axis, moved up by an operator written with all three labels (`'','','',...`). The same
/// solid each time.
#[test]
fn a_face_on_a_replica_of_a_swept_surface_is_the_moved_sweep() {
    for revolved in [false, true] {
        let mut w = W::default();
        let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
        let z = w.dir([0.0, 0.0, 1.0]);
        let parent = if revolved {
            let o = w.pt([6.0, 2.0, -7.0]);
            let v = w.add(format!("VECTOR('',#{z},1.)"));
            let line = w.add(format!("LINE('',#{o},#{v})"));
            let at = w.pt([1.0, 2.0, -7.0]);
            let axis = w.add(format!("AXIS1_PLACEMENT('',#{at},#{z})"));
            w.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"))
        } else {
            let k = w.circle([1.0, 2.0, -7.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
            let v = w.add(format!("VECTOR('',#{z},10.)"));
            w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{k},#{v})"))
        };
        let o = w.pt([0.0, 0.0, 7.0]);
        let op = w.add(format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',$,$,#{o},$,$)"
        ));
        c.surface = w.add(format!("SURFACE_REPLICA('',#{parent},#{op})"));
        let s = built(&cylinder_solid(w, &c, true));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "revolved {revolved}");
        near(vol(&s), PI * 25.0 * 10.0);
    }
}

/// A `SURFACE_REPLICA` that mirrors: the cylinder about (1, 2) mirrored in the plane x = 1
/// is the same cylinder, but its `S_u x S_v` points into it (the map's determinant is
/// negative). So the side is written against it, and the solid is the cylinder. A replica
/// that scales (radius 2.5 about (0.5, 1), doubled about the origin) is the same cylinder
/// too, as the face's own normal. The pin refuses both.
#[test]
fn a_surface_replica_that_mirrors_or_scales_is_its_image() {
    for (mirror, same_sense) in [(true, false), (false, true)] {
        let mut w = W::default();
        let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
        let (parent, op) = if mirror {
            let a = w.axis([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let parent = w.add(format!("CYLINDRICAL_SURFACE('',#{a},5.)"));
            let axes = [
                Some([-1.0, 0.0, 0.0]),
                Some([0.0, 1.0, 0.0]),
                Some([0.0, 0.0, 1.0]),
            ];
            (parent, operator(&mut w, axes, [2.0, 0.0, 0.0], None))
        } else {
            let a = w.axis([0.5, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let parent = w.add(format!("CYLINDRICAL_SURFACE('',#{a},2.5)"));
            (parent, operator(&mut w, [None; 3], [0.0; 3], Some(2.0)))
        };
        c.surface = w.add(format!("SURFACE_REPLICA('',#{parent},#{op})"));
        let s = built(&cylinder_solid(w, &c, same_sense));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "mirror {mirror}");
        assert!(!turned(&s), "mirror {mirror}: {:?}", s.notes);
        near(vol(&s), PI * 25.0 * 10.0);
    }
}

/// The pin's `an_edge_on_a_curve_replica_is_the_moved_curve`: the cylinder's top rim on a
/// `CURVE_REPLICA` of its circle 7 mm lower, moved up; and, which the pin refuses, its bottom
/// rim on the mirror image of the circle about (1, 2) in the plane x = 1. That image runs the
/// other way round, so the edge is written against it. The same solid.
#[test]
fn an_edge_on_a_curve_replica_is_the_moved_curve() {
    let mut w = W::default();
    let p = |h: f64| [6.0, 2.0, h];
    let (v0, v1) = (w.vertex(p(0.0)), w.vertex(p(10.0)));
    let low = w.circle([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let up = operator(&mut w, [None; 3], [0.0, 0.0, 7.0], None);
    let top = w.add(format!("CURVE_REPLICA('',#{low},#{up})"));
    let base = w.circle([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let axes = [
        Some([-1.0, 0.0, 0.0]),
        Some([0.0, 1.0, 0.0]),
        Some([0.0, 0.0, 1.0]),
    ];
    let mirror = operator(&mut w, axes, [2.0, 0.0, 0.0], None);
    let bottom = w.add(format!("CURVE_REPLICA('',#{base},#{mirror})"));
    let circles = [
        w.add(format!("EDGE_CURVE('',#{v0},#{v0},#{bottom},.F.)")),
        w.add(format!("EDGE_CURVE('',#{v1},#{v1},#{top},.T.)")),
    ];
    let seam = w.line_edge((v0, p(0.0)), (v1, p(10.0)), true);
    let a = w.axis([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},5.)"));
    let c = Cyl {
        circles,
        seam,
        surface,
    };
    let s = built(&cylinder_solid(w, &c, true));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    assert!(!turned(&s), "{:?}", s.notes);
    near(vol(&s), PI * 25.0 * 10.0);
}

/// A quadratic profile's three (r, z) points, each with its weight.
type Profile = [([f64; 2], f64); 3];

/// The pin's `rational_bspline_revolution_halves_recognise_cylinder_torus_and_barrel` (#25659):
/// a closed solid whose wall is a surface of revolution about z written as two 180 degree
/// rational B-spline halves (each a quadratic in angle by the quadratic profile `profile`,
/// points (r, z) and weights), between two planar caps. With `meridian` = (rc, zc, radius) the
/// seam edges are that circle in the xz-plane, else the profile's own B-spline.
fn revolution_halves(profile: Profile, meridian: Option<[f64; 3]>) -> Exchange {
    let mut w = W::default();
    let s2 = std::f64::consts::FRAC_1_SQRT_2;
    let ([r0, z0], _) = profile[0];
    let ([r2, z2], _) = profile[2];
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let va = w.vertex([r0, 0.0, z0]);
    let vb = w.vertex([-r0, 0.0, z0]);
    let vc = w.vertex([r2, 0.0, z2]);
    let vd = w.vertex([-r2, 0.0, z2]);
    let c_bot = w.circle([0.0, 0.0, z0], z, x, r0);
    let c_top = w.circle([0.0, 0.0, z2], z, x, r2);
    let e1 = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{c_bot},.T.)"));
    let e2 = w.add(format!("EDGE_CURVE('',#{vb},#{va},#{c_bot},.T.)"));
    let e3 = w.add(format!("EDGE_CURVE('',#{vc},#{vd},#{c_top},.T.)"));
    let e4 = w.add(format!("EDGE_CURVE('',#{vd},#{vc},#{c_top},.T.)"));
    let meridian_curve = |w: &mut W, sign: f64| {
        if let Some([rc, zc, rad]) = meridian {
            // From z0 to z2 about the circle's centre (sign rc, 0, zc).
            return w.circle(
                [sign * rc, 0.0, zc],
                [0.0, -sign, 0.0],
                [sign, 0.0, 0.0],
                rad,
            );
        }
        let p: Vec<u64> = profile
            .iter()
            .map(|&([r, h], _)| w.pt([sign * r, 0.0, h]))
            .collect();
        let weights: Vec<String> = profile.iter().map(|&(_, wt)| real(wt)).collect();
        w.add(format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
            list(&p),
            weights.join(",")
        ))
    };
    let sc0 = meridian_curve(&mut w, 1.0);
    let sc1 = meridian_curve(&mut w, -1.0);
    let s0 = w.add(format!("EDGE_CURVE('',#{va},#{vc},#{sc0},.T.)"));
    let s1 = w.add(format!("EDGE_CURVE('',#{vb},#{vd},#{sc1},.T.)"));
    let half = |w: &mut W, sign: f64| {
        let turn = [
            (1.0, 0.0, 1.0),
            (1.0, 1.0, s2),
            (0.0, 1.0, 1.0),
            (-1.0, 1.0, s2),
            (-1.0, 0.0, 1.0),
        ];
        let (mut rows, mut wrows) = (Vec::new(), Vec::new());
        for (ux, uy, wu) in turn {
            let pts: Vec<u64> = profile
                .iter()
                .map(|&([r, h], _)| w.pt([sign * ux * r, sign * uy * r, h]))
                .collect();
            let wts: Vec<String> = profile.iter().map(|&(_, wv)| real(wu * wv)).collect();
            rows.push(format!("({})", list(&pts)));
            wrows.push(format!("({})", wts.join(",")));
        }
        w.add(format!(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.)\
             B_SPLINE_SURFACE_WITH_KNOTS((3,2,3),(3,3),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.)\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
             REPRESENTATION_ITEM('')SURFACE())",
            rows.join(","),
            wrows.join(",")
        ))
    };
    let (sf0, sf1) = (half(&mut w, 1.0), half(&mut w, -1.0));
    let b0 = [
        w.oe(e1, true),
        w.oe(s1, true),
        w.oe(e3, false),
        w.oe(s0, false),
    ];
    let b1 = [
        w.oe(e2, true),
        w.oe(s0, true),
        w.oe(e4, false),
        w.oe(s1, false),
    ];
    let (b0, b1) = (w.bound(&b0, true, true), w.bound(&b1, true, true));
    let f0 = w.face(&[b0], sf0, true);
    let f1 = w.face(&[b1], sf1, true);
    let p_bot = w.plane([0.0, 0.0, z0], z, x);
    let p_top = w.plane([0.0, 0.0, z2], z, x);
    let bot = [w.oe(e2, false), w.oe(e1, false)];
    let top = [w.oe(e3, true), w.oe(e4, true)];
    let (bot, top) = (w.bound(&bot, true, true), w.bound(&top, true, true));
    let f_bot = w.face(&[bot], p_bot, false);
    let f_top = w.face(&[top], p_top, true);
    let shell = closed_shell(&mut w, &[f0, f1, f_bot, f_top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('part',#{shell})"));
    w.file(&[solid])
}

/// The pin's `rational_bspline_revolution_halves_recognise_cylinder_torus_and_barrel`
/// (#25659): the two halves of each wall are built on their exact surface, the same one for
/// both, with the solid found clean and of its closed-form volume: a cylinder for a straight
/// profile, a cone for a tapered one, a sphere and a torus for a circular arc, and for a
/// parabolic barrel (no quadric) its solid of revolution.
#[test]
fn rational_bspline_revolution_halves_are_built_on_their_one_surface() {
    let (s2, sq2) = (std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::SQRT_2);
    let (a, t) = (20.0 * s2, 10.0 * s2);
    let cases: [(&str, Profile, Option<[f64; 3]>, f64); 5] = [
        (
            "cylinder",
            [([20.0, 0.0], 1.0), ([20.0, 15.0], 1.0), ([20.0, 30.0], 1.0)],
            None,
            PI * 400.0 * 30.0,
        ),
        (
            "cone",
            [([20.0, 0.0], 1.0), ([15.0, 15.0], 1.0), ([10.0, 30.0], 1.0)],
            None,
            PI * 30.0 / 3.0 * (400.0 + 200.0 + 100.0),
        ),
        (
            "sphere",
            [
                ([a, 20.0 - a], 1.0),
                ([20.0 * sq2, 20.0], s2),
                ([a, 20.0 + a], 1.0),
            ],
            Some([0.0, 20.0, 20.0]),
            // The belt of the sphere of radius 20 within `a` of its equator.
            PI * (2.0 * a * 400.0 - 2.0 * a * a * a / 3.0),
        ),
        (
            "torus",
            [
                ([20.0 + t, 10.0 - t], 1.0),
                ([20.0 + 10.0 * sq2, 10.0], s2),
                ([20.0 + t, 10.0 + t], 1.0),
            ],
            Some([20.0, 10.0, 10.0]),
            // pi (20 + sqrt(100 - h^2))^2 over |h| <= t: the root's integral is t^2 + 25 pi.
            PI * (500.0 * 2.0 * t - 2.0 * t * t * t / 3.0 + 40.0 * (t * t + 25.0 * PI)),
        ),
        (
            "barrel",
            [([20.0, 0.0], 1.0), ([24.0, 15.0], 1.0), ([20.0, 30.0], 1.0)],
            None,
            // r = 20 + 8 s (1 - s) at z = 30 s: 30 pi (400 + 320 / 6 + 64 / 30).
            30.0 * PI * (400.0 + 320.0 / 6.0 + 64.0 / 30.0),
        ),
    ];
    for (label, profile, meridian, want) in cases {
        let b = built(&revolution_halves(profile, meridian));
        assert_eq!(b.kind, SolidOrSheet::Solid, "{label}");
        let got = vol(&b);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{label}: {got} against {want}"
        );
        assert_eq!(counts(&b), [2, 2, 4, 6, 4], "{label}: {:?}", b.notes);
        let kinds: Vec<&str> = b
            .recognized
            .iter()
            .map(|r| {
                assert!(r.deviation.mm() < 1e-9, "{label}: {:?}", r.deviation);
                match &r.built_on {
                    Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-9 => "cylinder",
                    Surface::Cone(c) if (c.half_angle() - fmath::atan(1.0 / 3.0)).abs() < 1e-9 => {
                        "cone"
                    }
                    Surface::Sphere(s) if (s.radius().mm() - 20.0).abs() < 1e-9 => "sphere",
                    Surface::Torus(t)
                        if (t.major().mm() - 20.0).abs() < 1e-9
                            && (t.minor().mm() - 10.0).abs() < 1e-9 =>
                    {
                        "torus"
                    }
                    other => panic!("{label}: {other:?}"),
                }
            })
            .collect();
        // The barrel is no quadric: both halves stay on the file's own (exact) spline; the
        // pin builds them on its `PlacedRevolution` instead.
        let want_kinds = if label == "barrel" {
            vec![]
        } else {
            vec![label; 2]
        };
        assert_eq!(kinds, want_kinds, "{label}");
    }
}

/// The barrel's two halves, which stay on the file's rational nets (no quadric, so no
/// recognition), are one surface of revolution with one outward side as SolidCraft groups
/// faces ([`same_revolution`] read on the nets, PF1392): the pin builds both halves on its
/// `PlacedRevolution` and groups them there. A barrel half against a cylinder half of the
/// same rims is not the same revolution.
#[test]
fn the_barrel_halves_on_their_nets_are_one_revolution() {
    let walls = |profile: Profile| -> Vec<(Surface, bool)> {
        let b = built(&revolution_halves(profile, None));
        b.body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .map(|f| {
                (
                    f.surface().clone(),
                    f.shell(FaceSide::Front).region().is_outside(),
                )
            })
            .collect()
    };
    let same = |(a, ao): &(Surface, bool), (b, bo): &(Surface, bool)| {
        same_revolution(
            a,
            *ao,
            b,
            *bo,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let barrel = walls([([20.0, 0.0], 1.0), ([24.0, 15.0], 1.0), ([20.0, 30.0], 1.0)]);
    assert_eq!(barrel.len(), 2);
    assert!(same(&barrel[0], &barrel[1]));
    assert!(same(&barrel[1], &barrel[0]));
    // The same net with its outward side turned is not the same face side.
    assert!(!same(&barrel[0], &(barrel[1].0.clone(), !barrel[1].1)));
    // A straighter barrel (bulge 2) over the same rims is another revolution.
    let flatter = walls([([20.0, 0.0], 1.0), ([22.0, 15.0], 1.0), ([20.0, 30.0], 1.0)]);
    assert_eq!(flatter.len(), 2);
    assert!(!same(&barrel[0], &flatter[0]));
}

/// A wall [0, 1] x [0, 10] x [0, 10] and a floor plate [1, 11] x [0, 10] x [-1, 0] written as
/// one closed shell touching itself along the line x = 1, z = 0, the way a system that keeps a
/// self-touch's two sides apart writes it: each box with an `EDGE_CURVE` of its own along the
/// line, between the same two `VERTEX_POINT`s. With `respelled` the plate's copy is on a
/// `LINE` of its own through (1, -5, 0), the same line in another parameterisation, so the
/// copies are not one curve over one interval (PF1070's exact copies); else both copies are
/// written alike.
fn pinched(respelled: bool, shared: bool) -> Exchange {
    let mut w = W::default();
    // A box's corner `i` is its VERTEX_POINT `first + 2 (i + 1)` (a point, then the vertex).
    let vertex = |first: u64, i: u64| first + 2 * (i + 1);
    let wall_first = w.n;
    let mut faces = box_faces(
        &mut w,
        [0., 0., 0.],
        [1., 10., 10.],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let plate_first = w.n;
    let plate = box_faces(
        &mut w,
        [1., 0., -1.],
        [11., 10., 0.],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let line = if respelled {
        let o = w.pt([1., -5., 0.]);
        let d = w.dir([0., 1., 0.]);
        let v = w.add(format!("VECTOR('',#{d},1.)"));
        Some(w.add(format!("LINE('',#{o},#{v})")))
    } else {
        None
    };
    // The wall's corners (1, 0, 0) and (1, 10, 0) are its 1 and 3, the plate's 4 and 6.
    let ends = [
        (vertex(plate_first, 4), vertex(wall_first, 1)),
        (vertex(plate_first, 6), vertex(wall_first, 3)),
    ];
    let mut s = String::new();
    for text in w.s.lines() {
        let mut text = text.to_owned();
        if text.contains("EDGE_CURVE") {
            let copy = text.contains(&format!(",#{},#{},", ends[0].0, ends[1].0));
            if shared {
                for (p, q) in ends {
                    text = text.replace(&format!(",#{p},"), &format!(",#{q},"));
                }
            }
            if let (true, Some(l)) = (copy, line) {
                let (head, tail) = text.rsplit_once(",#").unwrap();
                let (_, sense) = tail.split_once(',').unwrap();
                text = format!("{head},#{l},{sense}");
            }
        }
        s.push_str(&text);
        s.push('\n');
    }
    w.s = s;
    faces.extend(plate);
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('pinched',#{shell})"));
    w.file(&[solid])
}

/// PF2257 (the pin's `glue_self_touching_edges`, which every pin Boolean runs on its
/// operands): a solid written with two copies of the line it touches itself along is built as
/// scx spells it, one edge of four fins, and the full check finds no edge held twice: 12
/// faces, 23 edges, 14 vertices, volume 100 + 100. Copies written alike are one edge as they
/// are read (PF1070); copies on two spellings of the line are joined after the assembly
/// ([`scx_stitch::join_touching`]), noted [`Note::CopiesJoined`].
#[test]
fn a_solid_written_with_two_copies_of_its_touch_line_is_one_edge_of_four_fins() {
    for respelled in [false, true] {
        let b =
            try_built(&pinched(respelled, true)).unwrap_or_else(|e| panic!("{respelled}: {e:?}"));
        assert_eq!(counts(&b)[2..], [12, 23, 14], "{respelled}");
        assert!(
            b.findings.list.is_empty(),
            "{respelled}: {:?}",
            b.findings.list
        );
        assert_eq!(b.body.edges().filter(|e| e.fins().len() == 4).count(), 1);
        let full = {
            let doc = Document::default();
            let (settings, stop) = (Settings::new(), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::check(&b.body, &mut cx, scx_check::Scope::Full).unwrap()
        };
        assert!(full.list.is_empty(), "{respelled}: {:?}", full.list);
        let joined = b
            .notes
            .iter()
            .filter(|n| matches!(n, Note::CopiesJoined { .. }))
            .count();
        assert_eq!(joined, usize::from(respelled), "{respelled}: {:?}", b.notes);
        // Both copies' entities name the one edge.
        let line: Vec<_> = b
            .edges
            .iter()
            .filter(|e| b.body.edge(e.1).is_some_and(|g| g.fins().len() == 4))
            .collect();
        assert_eq!(line.len(), 2, "{respelled}: {line:?}");
        near(vol(&b), 200.0);
    }
}

/// PF2514: #26967's wall and plate as one closed shell whose two sides each keep their own
/// `VERTEX_POINT`s at the ends of the touch line and their own copy of it (split ends), the
/// copy written alike or respelled. As written the shell is in pieces; the pin's healed read
/// makes the vertices one (12 faces, 24 edges, 14 vertices, its check clean, volume 200).
/// Each piece is built as a lump and the copies joined: one edge of four fins, 12 faces,
/// 23 edges, 14 vertices, the import and the full check clean, volume 100 + 100.
#[test]
fn a_shell_in_pieces_touching_along_a_line_with_split_ends_is_one_edge_of_four_fins() {
    for respelled in [false, true] {
        let b =
            try_built(&pinched(respelled, false)).unwrap_or_else(|e| panic!("{respelled}: {e:?}"));
        assert_eq!(counts(&b), [3, 3, 12, 23, 14], "{respelled}");
        assert!(
            b.findings.list.is_empty(),
            "{respelled}: {:?}",
            b.findings.list
        );
        assert_eq!(b.body.edges().filter(|e| e.fins().len() == 4).count(), 1);
        let full = {
            let doc = Document::default();
            let (settings, stop) = (Settings::new(), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::check(&b.body, &mut cx, scx_check::Scope::Full).unwrap()
        };
        assert!(full.list.is_empty(), "{respelled}: {:?}", full.list);
        let joined = b
            .notes
            .iter()
            .filter(|n| matches!(n, Note::CopiesJoined { .. }))
            .count();
        assert_eq!(joined, 1, "{respelled}: {:?}", b.notes);
        // Both sides' vertices at each end name one vertex.
        let mut at: Vec<_> = b.vertices.iter().map(|v| v.1).collect();
        at.sort_unstable();
        at.dedup();
        assert_eq!((b.vertices.len(), at.len()), (16, 14), "{respelled}");
        near(vol(&b), 200.0);
    }
}

/// PF2514's negatives, two boxes written as one closed shell, each with its own vertices:
/// refused as a shell in pieces, as before. Apart (the plate 2 mm off the wall), the pieces
/// touch nowhere and nothing is split (the pin builds it with its own check failing the
/// shell's tests). Meeting at a corner only, the pieces touch and are built as lumps, but
/// there is no copy to join, so the join links nothing and the build refuses the shell.
#[test]
fn a_shell_in_pieces_not_touching_along_a_line_is_refused_as_not_connected() {
    for (name, plate) in [("apart", [3., 0., -1.]), ("corner", [1., 10., -1.])] {
        let mut w = W::default();
        let mut faces = box_faces(
            &mut w,
            [0., 0., 0.],
            [1., 10., 10.],
            BoxStyle::default(),
            &mut |_, _| Vec::new(),
        );
        let far = [plate[0] + 10., plate[1] + 10., plate[2] + 1.];
        faces.extend(box_faces(
            &mut w,
            plate,
            far,
            BoxStyle::default(),
            &mut |_, _| Vec::new(),
        ));
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('{name}',#{shell})"));
        let r = try_built(&w.file(&[solid]));
        assert!(
            matches!(
                r,
                Err(BuildError::Unfinished {
                    cause: FinishCause::Structure(StructureCause::ShellNotConnected { .. }),
                    ..
                })
            ),
            "{name}: {:?}",
            r.map(|b| counts(&b))
        );
    }
}

/// The body's Full check finds nothing and decides everything.
#[track_caller]
fn full_clean(b: &Built) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let full = scx_check::check(&b.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        full.list.is_empty() && full.undecided.is_empty(),
        "{full:?}"
    );
}

/// A `size` x `size` square face on z = 0 from the origin, facing +z: its id.
fn square_face(w: &mut W, size: f64) -> u64 {
    let corners = [
        [0.0, 0.0, 0.0],
        [size, 0.0, 0.0],
        [size, size, 0.0],
        [0.0, size, 0.0],
    ];
    let vs: Vec<(u64, V)> = corners.iter().map(|c| (w.vertex(*c), *c)).collect();
    let oes: Vec<u64> = (0..4)
        .map(|i| {
            let e = w.line_edge(vs[i], vs[(i + 1) % 4], true);
            w.oe(e, true)
        })
        .collect();
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    w.face(&[bound], plane, true)
}

/// A scan that a representation lists says nothing of the body beside it that none lists: the body
/// is read as in the file without the scan, and the scan too. So it is whether the part's own
/// shape lists the scan or no part has it.
#[test]
fn a_scan_beside_a_body_no_representation_lists_leaves_it_to_be_read() {
    for of_part in [false, true] {
        let mut w = W::default();
        let face = square_face(&mut w, 10.0);
        w.add(format!("OPEN_SHELL('',(#{face}))"));
        let context = w.context(1e-7, false);
        let cloud = w.add("POINT_CLOUD_DATASET('',((1.,2.,3.),(4.,5.,6.)))");
        let scan = w.add(format!(
            "SCAN_DATA_SHAPE_REPRESENTATION('',(#{cloud}),#{context})"
        ));
        if of_part {
            let product = w.add("PRODUCT('p','p','',())");
            let formation = w.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
            let part = w.add(format!("PRODUCT_DEFINITION('design','',#{formation},$)"));
            let shape = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{part})"));
            w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{shape},#{scan})"));
        }
        let ex = exchange(&w.s);
        let r = read(&ex, &ReadOptions::default()).unwrap();
        assert_eq!(r.bodies.len(), 1, "{of_part}: {:?}", r.report);
        assert_eq!(r.meshes.len(), 1, "{of_part}: {:?}", r.report);
        near(sheet_area(&built(&ex)), 100.0);
    }
}

/// PF3017 (SolidCraft gate 748 item 14, case 2): an `OPEN_SHELL` that no representation lists
/// is read in the file's one context as a sheet of that shell, as the pin reads the file's
/// unlisted topology (kernel-solidcore `step_in` `UNLISTED`, solidcore-step
/// `topology::roots`). Listed by a surface model it reads the same (case 1), and so does a
/// `CLOSED_SHELL` there (case 3).
#[test]
fn an_open_shell_no_representation_lists_is_a_sheet_of_it() {
    let sheet = |shell: &str, listed: bool| {
        let mut w = W::default();
        let face = square_face(&mut w, 10.0);
        let s = w.add(format!("{shell}('',(#{face}))"));
        if listed {
            let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('Silk',(#{s}))"));
            w.file(&[model])
        } else {
            w.unlisted(1)
        }
    };
    let ex = sheet("OPEN_SHELL", false);
    let r = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(r.bodies.len(), 1, "{:?}", r.report);
    assert!(r.report.warnings.is_empty(), "{:?}", r.report.warnings);
    let body = &r.bodies[0];
    assert_eq!(
        (body.kind, body.representation),
        (SolidOrSheet::Sheet, None)
    );
    assert_eq!(body.shells.len(), 1);
    assert_eq!(
        (body.shells[0].faces.len(), body.shells[0].closed),
        (1, false)
    );
    let unlisted = built(&ex);
    full_clean(&unlisted);
    near(sheet_area(&unlisted), 100.0);
    let listed = built(&sheet("OPEN_SHELL", true));
    full_clean(&listed);
    assert_eq!(counts(&unlisted), counts(&listed));
    let closed = read(&sheet("CLOSED_SHELL", true), &ReadOptions::default()).unwrap();
    assert_eq!(closed.bodies.len(), 1);
    assert!(closed.bodies[0].representation.is_some());
}

/// A face no shell lists (a file of a bare face) is a one-face sheet; styled and on a layer it
/// is still one, since a presentation's reference is not the topology's. Ported from the pin's
/// `a_face_no_shell_lists_is_a_one_face_sheet` (kernel-solidcore `step_in` tests): its
/// `FACE_SURFACE` triangle of `POLY_LOOP` bound, area 31.5.
#[test]
fn a_face_no_shell_lists_is_a_one_face_sheet() {
    let text = |extra: &str| {
        format!(
            "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
             #20=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
             #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#20)) \
             REPRESENTATION_CONTEXT('model','3D'));\n\
             #3=CARTESIAN_POINT('',(0.,0.,0.));\n#4=CARTESIAN_POINT('',(9.,0.,0.));\n\
             #5=CARTESIAN_POINT('',(0.,7.,0.));\n#6=POLY_LOOP('',(#3,#4,#5));\n\
             #7=FACE_OUTER_BOUND('',#6,.T.);\n#8=DIRECTION('',(0.,0.,1.));\n\
             #9=DIRECTION('',(1.,0.,0.));\n#10=AXIS2_PLACEMENT_3D('',#3,#8,#9);\n\
             #11=PLANE('',#10);\n#12=FACE_SURFACE('',(#7),#11,.T.);\n{extra}"
        )
    };
    for extra in [
        "",
        "#13=PRESENTATION_STYLE_ASSIGNMENT(());\n#14=STYLED_ITEM('',(#13),#12);\n\
         #15=PRESENTATION_LAYER_ASSIGNMENT('1','',(#12));\n",
    ] {
        let ex = exchange(&text(extra));
        let r = read(&ex, &ReadOptions::default()).unwrap();
        assert_eq!(r.bodies.len(), 1, "{extra}: {:?}", r.report);
        assert_eq!(r.bodies[0].shells[0].entity, 12);
        let b = built(&ex);
        assert_eq!((b.kind, b.body.faces().len()), (SolidOrSheet::Sheet, 1));
        full_clean(&b);
        near(sheet_area(&b), 31.5);
    }
}

/// A solid no representation lists is read as a solid, in the file's one context; one
/// listed body anywhere in the file and the unlisted topology is not read (the pin reads it
/// only when nothing is planned).
#[test]
fn a_solid_no_representation_lists_is_read_unless_a_body_is_listed() {
    let solid = |w: &mut W| {
        let none = &mut |_: &mut W, _: f64| Vec::new();
        let faces = box_faces(w, [0.0; 3], [10.0, 20.0, 30.0], BoxStyle::default(), none);
        let shell = closed_shell(w, &faces);
        w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"))
    };
    let mut w = W::default();
    let id = solid(&mut w);
    let ex = w.unlisted(1);
    let s = built(&ex);
    assert_eq!(s.kind, SolidOrSheet::Solid);
    full_clean(&s);
    near(vol(&s), 6000.0);
    let r = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!((r.bodies[0].entity, r.bodies[0].representation), (id, None));

    // A stray face beside a listed solid stays out.
    let mut w = W::default();
    let id = solid(&mut w);
    square_face(&mut w, 5.0);
    let r = read(&w.file(&[id]), &ReadOptions::default()).unwrap();
    assert_eq!(r.bodies.len(), 1);
    assert_eq!(r.bodies[0].entity, id);
    assert!(r.bodies[0].representation.is_some());
}

/// The six faces of the box from `lo` to `hi`, each a `FACE_SURFACE` in one `POLY_LOOP`.
fn poly_box(w: &mut W, lo: V, hi: V) -> Vec<u64> {
    let corner = |k: usize| [0, 1, 2].map(|i| if k >> i & 1 == 1 { hi[i] } else { lo[i] });
    let points: Vec<u64> = (0..8).map(|k| w.pt(corner(k))).collect();
    // corners counter-clockwise from outside, the normal and a direction in the plane
    let sides: [([usize; 4], V, V); 6] = [
        ([0, 2, 3, 1], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        ([4, 5, 7, 6], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0, 1, 5, 4], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        ([2, 6, 7, 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        ([0, 4, 6, 2], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([1, 3, 7, 5], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    sides
        .map(|(of, z, x)| {
            let l = w.add(format!("POLY_LOOP('',({}))", list(&of.map(|k| points[k]))));
            let b = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
            let on = w.plane(corner(of[0]), z, x);
            w.add(format!("FACE_SURFACE('',(#{b}),#{on},.T.)"))
        })
        .to_vec()
}

/// `types` as one entity, with the outer shell of a block of 10 x 20 x 30 for `O` and the turned
/// shells of voids of 3 x 4 x 5 and of 2 x 3 x 4 in it for `V` and `W`; and its id.
fn of_types(types: &str, listed: bool) -> (Exchange, u64) {
    let mut w = W::default();
    let faces = poly_box(&mut w, [0.0; 3], [10.0, 20.0, 30.0]);
    let outer = closed_shell(&mut w, &faces);
    let mut void = |lo: V, hi: V| {
        let faces = poly_box(&mut w, lo, hi);
        let shell = closed_shell(&mut w, &faces);
        w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.F.)"))
    };
    let mut types = types
        .replace("(O)", &format!("(#{outer})"))
        .replace(",O", &format!(",#{outer}"));
    // Only those named: a shell that nothing names is a body of its own, also beside a body of
    // several types whose first is no body's.
    let first = if types.contains("(V") {
        void([2.0; 3], [5.0, 6.0, 7.0])
    } else {
        0
    };
    types = types.replace("(V)", &format!("(#{first})"));
    if types.contains("(V,W)") {
        let second = void([6.0, 2.0, 2.0], [8.0, 5.0, 6.0]);
        types = types.replace("(V,W)", &format!("(#{first},#{second})"));
    }
    let id = w.add(format!("({types})"));
    let ex = if listed { w.file(&[id]) } else { w.unlisted(1) };
    (ex, id)
}

/// The types of a plain solid with the outer shell of [`of_types`].
const SOLID_TYPES: &str = "GEOMETRIC_REPRESENTATION_ITEM() MANIFOLD_SOLID_BREP(O) \
                           REPRESENTATION_ITEM('n') SOLID_MODEL()";

/// A body written as an entity of several types is the one those types make together, whichever
/// comes first in the file: its outer shell is that of `MANIFOLD_SOLID_BREP`, its voids are those of
/// `BREP_WITH_VOIDS`, its name that of `REPRESENTATION_ITEM`. A block of 10 x 20 x 30 with a void
/// of 3 x 4 x 5.
#[test]
fn a_body_of_several_types_reads_each_from_its_own() {
    let solid = SOLID_TYPES;
    for (types, faces, volume) in [
        (
            format!("BREP_WITH_VOIDS((V)) FACETED_BREP() {solid}"),
            12,
            5940.0,
        ),
        (
            format!("FACETED_BREP() BREP_WITH_VOIDS((V)) {solid}"),
            12,
            5940.0,
        ),
        (format!("BREP_WITH_VOIDS((V)) {solid}"), 12, 5940.0),
        (format!("{solid} BREP_WITH_VOIDS((V))"), 12, 5940.0),
        (format!("BREP_WITH_VOIDS((V,W)) {solid}"), 18, 5916.0),
        (format!("FACETED_BREP() {solid}"), 6, 6000.0),
        (solid.to_owned(), 6, 6000.0),
        // all attributes in the first record, as they were always read
        ("MANIFOLD_SOLID_BREP('n',O)".to_owned(), 6, 6000.0),
        ("BREP_WITH_VOIDS('n',O,(V))".to_owned(), 12, 5940.0),
        ("SHELL_BASED_SURFACE_MODEL('n',(O))".to_owned(), 6, 6000.0),
        // the same shell in two types, and beside a type without its own attributes
        (format!("FACETED_BREP(O) {solid}"), 6, 6000.0),
        (
            "FACETED_BREP('n',O) MANIFOLD_SOLID_BREP()".to_owned(),
            6,
            6000.0,
        ),
        (
            "BREP_WITH_VOIDS('n',O,(V)) MANIFOLD_SOLID_BREP(O)".to_owned(),
            12,
            5940.0,
        ),
        // and with the voids of another, which were lost
        (
            "MANIFOLD_SOLID_BREP('n',O) BREP_WITH_VOIDS((V))".to_owned(),
            12,
            5940.0,
        ),
        (
            "GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('n') \
             SHELL_BASED_SURFACE_MODEL((O))"
                .to_owned(),
            6,
            6000.0,
        ),
    ] {
        let (ex, id) = of_types(&types, true);
        let r = read(&ex, &ReadOptions::default()).unwrap();
        assert!(r.skipped.is_empty(), "{types}: {:?}", r.skipped);
        assert_eq!((r.bodies[0].entity, r.bodies[0].name.as_str()), (id, "n"));
        let b = built(&ex);
        assert_eq!(b.body.faces().len(), faces, "{types}");
        full_clean(&b);
        near(vol(&b), volume);
    }
    // one that no representation lists
    let (ex, _) = of_types(
        &format!("BREP_WITH_VOIDS((V)) FACETED_BREP() {solid}"),
        false,
    );
    near(vol(&built(&ex)), 5940.0);
    // without the outer shell, or with a type of voids that lists none
    for types in [
        "BREP_WITH_VOIDS((V)) FACETED_BREP() REPRESENTATION_ITEM('n')".to_owned(),
        format!("BREP_WITH_VOIDS() {solid}"),
    ] {
        let (ex, id) = of_types(&types, true);
        let r = read(&ex, &ReadOptions::default()).unwrap();
        let skipped: Vec<u64> = r.skipped.iter().map(|s| s.entity).collect();
        assert_eq!((r.bodies.len(), skipped), (0, vec![id]), "{types}");
    }
}

/// A body whose types are not one body, or that has one type twice, is skipped by name in every order
/// of the types: read by one of them, it would lose the shells of the others without a word.
#[test]
fn a_body_of_types_that_do_not_stand_together_is_skipped() {
    let (kind, once) = ("a body of one kind", "a body with each of its types once");
    let same = "a body whose types list the same shells";
    let solid = SOLID_TYPES;
    let surface = "GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('n')";
    for (types, expected) in [
        (format!("{solid} SHELL_BASED_SURFACE_MODEL((V))"), kind),
        (format!("SHELL_BASED_SURFACE_MODEL((V)) {solid}"), kind),
        (format!("FACE_BASED_SURFACE_MODEL((V)) {solid}"), kind),
        (format!("CSG_SOLID(V) {solid}"), kind),
        (
            format!("FACE_BASED_SURFACE_MODEL((O)) {surface} SHELL_BASED_SURFACE_MODEL((V))"),
            kind,
        ),
        (format!("{solid} MANIFOLD_SOLID_BREP(V)"), once),
        (format!("MANIFOLD_SOLID_BREP(V) {solid}"), once),
        // also with the same shell in both
        (
            format!("BREP_WITH_VOIDS((V)) {solid} MANIFOLD_SOLID_BREP(O)"),
            once,
        ),
        (
            format!("BREP_WITH_VOIDS((V)) BREP_WITH_VOIDS((V)) {solid}"),
            once,
        ),
        // types that do stand together, one with a shell that the others do not take
        (format!("FACETED_BREP(V) {solid}"), same),
        (format!("{solid} FACETED_BREP((V))"), same),
        (format!("BREP_WITH_VOIDS((V),(V)) {solid}"), same),
        (
            "MANIFOLD_SOLID_BREP('n',O) FACETED_BREP(V)".to_owned(),
            same,
        ),
        (
            "FACETED_BREP('n',O) MANIFOLD_SOLID_BREP(V)".to_owned(),
            same,
        ),
    ] {
        for listed in [true, false] {
            let (ex, id) = of_types(&types, listed);
            let r = read(&ex, &ReadOptions::default()).unwrap();
            let skipped: Vec<u64> = r.skipped.iter().map(|s| s.entity).collect();
            assert_eq!((r.bodies.len(), skipped), (0, vec![id]), "{types}");
            let why = format!("{:?}", r.skipped[0].why);
            assert!(why.contains(expected), "{types}: {why}");
        }
    }
}

/// Unlisted topology is read in the file's one geometric representation context: with
/// several, which units it is in is not said and the read refuses by name; with none, only
/// assumed units read it, and the assumption is reported.
#[test]
fn unlisted_topology_needs_the_files_one_context() {
    let file = |contexts: usize| {
        let mut w = W::default();
        let face = square_face(&mut w, 10.0);
        w.add(format!("OPEN_SHELL('',(#{face}))"));
        w.unlisted(contexts)
    };
    let e = read(&file(2), &ReadOptions::default()).unwrap_err();
    assert!(
        matches!(&e, scx_step::StepError::UnlistedContext { contexts } if contexts.len() == 2),
        "{e:?}"
    );
    assert_eq!(
        (e.name(), e.kind()),
        ("unlisted_context", scx_num::error::ErrorKind::Refused)
    );
    let e = read(&file(0), &ReadOptions::default()).unwrap_err();
    assert_eq!(e, scx_step::StepError::UnlistedContext { contexts: vec![] });
    let mm = scx_p21::units::Units::default();
    let r = read(&file(0), &ReadOptions::default().assuming_units(mm)).unwrap();
    assert_eq!(r.bodies.len(), 1);
    assert_eq!(r.report.assumed.len(), 1);
    assert_eq!(r.report.assumed[0].representation, None);
}

/// The bare `FACE_SURFACE` triangle of the pin's `a_face_no_shell_lists_is_a_one_face_sheet`
/// (#3-#12), with `context` before it.
fn bare_triangle(context: &str) -> String {
    format!(
        "{context}#3=CARTESIAN_POINT('',(0.,0.,0.));\n#4=CARTESIAN_POINT('',(9.,0.,0.));\n\
         #5=CARTESIAN_POINT('',(0.,7.,0.));\n#6=POLY_LOOP('',(#3,#4,#5));\n\
         #7=FACE_OUTER_BOUND('',#6,.T.);\n#8=DIRECTION('',(0.,0.,1.));\n\
         #9=DIRECTION('',(1.,0.,0.));\n#10=AXIS2_PLACEMENT_3D('',#3,#8,#9);\n\
         #11=PLANE('',#10);\n#12=FACE_SURFACE('',(#7),#11,.T.);\n"
    )
}

/// A millimetre and radian 3D context, #2 (with its units #1 and #20).
const MM_CONTEXT: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
    #20=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
    #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#20)) \
    REPRESENTATION_CONTEXT('model','3D'));\n";

/// A tessellated item listed by a representation no product uses is still a listed item (the
/// pin plans it in its `loose` pass, and `tessellated` reads it), so the file's unlisted face
/// beside it is not read: one mesh, not a mesh and a sheet (step-review-1 FIX 1).
#[test]
fn a_loose_tessellated_representation_keeps_unlisted_topology_out() {
    let mesh = "#100=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));\n\
                #101=TRIANGULATED_FACE('',#100,0,(),$,(),((1,2,3)));\n\
                #102=TESSELLATED_SHAPE_REPRESENTATION('',(#101),#2);\n";
    let ex = exchange(&format!("{}{mesh}", bare_triangle(MM_CONTEXT)));
    let r = read(&ex, &ReadOptions::default()).unwrap();
    assert!(
        r.bodies.is_empty(),
        "{:?}",
        r.bodies.iter().map(|b| b.entity).collect::<Vec<_>>()
    );
    let tess =
        scx_step::tessellated::tessellated(&ex, &ReadOptions::default(), &Document::default());
    assert_eq!(tess.len(), 1);
    assert_eq!((tess[0].entity, tess[0].representation), (101, 102));
    // Without the mesh the face is read.
    let r = read(
        &exchange(&bare_triangle(MM_CONTEXT)),
        &ReadOptions::default(),
    )
    .unwrap();
    assert_eq!(r.bodies.len(), 1);
}

/// Unlisted topology in a file whose one context names no units is refused naming that
/// context and what it lacks, not as a file with no context (step-review-1 FIX 2); assumed
/// units read it.
#[test]
fn unlisted_topology_in_a_context_without_units_names_the_context() {
    let t = bare_triangle(
        "#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) REPRESENTATION_CONTEXT('model','3D'));\n",
    );
    let e = read(&exchange(&t), &ReadOptions::default()).unwrap_err();
    assert!(
        matches!(
            &e,
            scx_step::StepError::UnlistedNoUnits { context: 2, missing }
                if missing.length && missing.angle
        ),
        "{e:?}"
    );
    assert_eq!(
        (e.name(), e.kind()),
        ("unlisted_no_units", scx_num::error::ErrorKind::Refused)
    );
    assert!(e.to_string().contains("context #2 names no"), "{e}");
    let mm = scx_p21::units::Units::default();
    let r = read(&exchange(&t), &ReadOptions::default().assuming_units(mm)).unwrap();
    assert_eq!(r.bodies.len(), 1);
    assert_eq!(r.report.assumed[0].representation, None);
}

/// A 2D draughting context beside the one 3D context holds no topology: unlisted topology is
/// read in the 3D one (its millimetres), not refused as a file of two contexts.
#[test]
fn a_2d_context_beside_the_3d_one_does_not_hide_its_units() {
    let draw = "#30=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('draw','2D'));\n";
    let ex = exchange(&format!("{}{draw}", bare_triangle(MM_CONTEXT)));
    let r = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(r.bodies.len(), 1);
    assert!(r.report.assumed.is_empty());
    let b = built(&ex);
    full_clean(&b);
    near(sheet_area(&b), 31.5);
}

/// A file of one open shell of planar faces, each the polygon's corners in turn (the
/// winding is the face's sense), its edges shared by equal corner pairs, built.
fn planar_sheet(polys: &[&[V]]) -> Result<Built, BuildError> {
    let mut w = W::default();
    // Corners in millionths, so equal points are one key.
    let key = |p: V| p.map(|c| (c * 1e6).round() as i64);
    let mut verts = std::collections::BTreeMap::new();
    let mut edges = std::collections::BTreeMap::new();
    let mut faces = Vec::new();
    for poly in polys {
        let mut oes = Vec::new();
        for k in 0..poly.len() {
            let (a, c) = (poly[k], poly[(k + 1) % poly.len()]);
            let va = *verts.entry(key(a)).or_insert_with(|| w.vertex(a));
            let vc = *verts.entry(key(c)).or_insert_with(|| w.vertex(c));
            let (ka, kc) = (key(a), key(c));
            let (e, start) = *edges
                .entry((ka.min(kc), ka.max(kc)))
                .or_insert_with(|| (w.line_edge((va, a), (vc, c), true), ka));
            oes.push(w.oe(e, start == ka));
        }
        let bound = w.bound(&oes, true, true);
        // Newell's normal.
        let mut n = [0.0f64; 3];
        for k in 0..poly.len() {
            let (p, q) = (poly[k], poly[(k + 1) % poly.len()]);
            n[0] += (p[1] - q[1]) * (p[2] + q[2]);
            n[1] += (p[2] - q[2]) * (p[0] + q[0]);
            n[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        let x = sub3(poly[1], poly[0]);
        let unit = |v: V| {
            let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            v.map(|c| c / l)
        };
        let plane = w.plane(poly[0], unit(n), unit(x));
        faces.push(w.face(&[bound], plane, true));
    }
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    try_built(&w.file(&[model]))
}

/// A fin standing on a floor split along its foot and a back wall split along its back edge,
/// with a front skirt joining the floor's halves, every face oriented consistently: the
/// floor's and the wall's split lines each have three uses. The kept two at each are the
/// first use and the first later one running the other way, so every one of the 720 face
/// orders builds one sheet of six faces, 19 edges and area 4 (row PF3604). Keeping the first two in face order (the pin's
/// rule) refused the order F, B2, W1, B1, W2, Fr as not orientable: F and B2 run the same
/// way at the floor line, and the turns round B2, Fr, B1, W1, F close an odd cycle.
#[test]
fn every_face_order_of_a_fin_on_split_sheets_builds_one_sheet() {
    let polys: [&[V]; 6] = [
        // 0 B1, 1 B2: the floor's halves, facing +z.
        &[
            [0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [0.5, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        &[
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.5, 1.0, 0.0],
        ],
        // 2 W1, 3 W2: the back wall's halves, facing -y.
        &[
            [0.0, 1.0, 0.0],
            [0.5, 1.0, 0.0],
            [0.5, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        &[
            [0.5, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [0.5, 1.0, 1.0],
        ],
        // 4 F: the fin on both split lines.
        &[
            [0.5, 1.0, 1.0],
            [0.5, 1.0, 0.0],
            [0.5, 0.0, 0.0],
            [0.5, 0.0, 1.0],
        ],
        // 5 Fr: the front skirt below the floor.
        &[
            [1.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, -1.0],
            [1.0, 0.0, -1.0],
        ],
    ];
    let fin = |order: &[usize]| planar_sheet(&order.iter().map(|&i| polys[i]).collect::<Vec<_>>());
    // Every permutation of the six faces (Heap's algorithm).
    let mut order = [0usize, 1, 2, 3, 4, 5];
    let mut c = [0usize; 6];
    let mut seen = 0;
    let mut look = |order: &[usize]| {
        let b = fin(order).unwrap_or_else(|e| panic!("order {order:?}: {e} ({})", e.name()));
        assert_eq!(b.kind, SolidOrSheet::Sheet, "order {order:?}");
        assert_eq!(counts(&b)[2..], [6, 19, 12], "order {order:?}");
        assert_eq!(
            b.notes
                .iter()
                .filter(|n| matches!(n, Note::SheetEdgeCopied { uses: 3, .. }))
                .count(),
            2,
            "order {order:?}: {:?}",
            b.notes
        );
        assert!(b.findings.undecided.is_empty(), "order {order:?}");
        near(sheet_area(&b), 4.0);
        // The defects are the non-manifold meeting itself, named: the two kept joins and
        // their copies lie within the coincidence, and one to three vertices where the
        // sheets meet are not manifold, by which uses keep each edge (no geometric pair is
        // right: no material lies on either side).
        let mut kinds: Vec<String> = b
            .findings
            .list
            .iter()
            .map(|f| {
                let d = format!("{f:?}");
                d.split(|c: char| !c.is_alphanumeric())
                    .next()
                    .unwrap_or("")
                    .to_owned()
            })
            .collect();
        kinds.sort();
        let vertices = kinds.iter().filter(|k| *k == "VertexNotManifold").count();
        assert!((1..=3).contains(&vertices), "order {order:?}: {kinds:?}");
        assert_eq!(
            kinds.len() - vertices,
            kinds
                .iter()
                .filter(|k| *k == "EdgesWithinCoincidence")
                .count(),
            "order {order:?}: {kinds:?}"
        );
        assert_eq!(kinds.len() - vertices, 2, "order {order:?}: {kinds:?}");
        seen += 1;
    };
    look(&order);
    let mut i = 0;
    while i < 6 {
        if c[i] < i {
            order.swap(if i % 2 == 0 { 0 } else { c[i] }, i);
            look(&order);
            c[i] += 1;
            i = 0;
        } else {
            c[i] = 0;
            i += 1;
        }
    }
    assert_eq!(seen, 720);
}

/// A Moebius band of 18 triangles with a fin B standing on its closing rung, the band's two
/// triangles there A and C: in a band the two run the same way along the rung once every
/// triangle is turned to agree with its neighbours, so A and C cannot be the rung's kept pair
/// (that pair closes the band, which has no orientation). The kept pair is the first use with
/// the first later one that runs the other way once turned, else one on a face no join ties
/// to the first's (row PF3604): in all 24 files (each order of A, B and C first, C and B
/// each as written or flipped) the rung keeps B with A or C, the other runs on a copy, and
/// the sheet builds open, 19 faces, 40 edges, 20 vertices, its area the triangles' and the
/// fin's. Keeping the first two (the pin's rule) refused the 8 files with A and C first;
/// comparing the uses as written, unturned (the first rule of PF3604), refused 8 files, 6 of
/// them with C flipped. The band with no fin has no pair to choose and stays refused.
#[test]
fn a_fin_on_a_moebius_bands_closing_rung_keeps_the_band_open() {
    let (n, r) = (9, 3.0);
    let at = |i: usize, v: f64| -> V {
        let u = 2.0 * PI * i as f64 / f64::from(n);
        let w = r + v * fmath::cos(u / 2.0);
        [
            w * fmath::cos(u),
            w * fmath::sin(u),
            v * fmath::sin(u / 2.0),
        ]
    };
    let mut tris: Vec<Vec<V>> = Vec::new();
    for i in 0..n as usize {
        let (lo0, hi0, lo1, hi1) = (at(i, -0.5), at(i, 0.5), at(i + 1, -0.5), at(i + 1, 0.5));
        tris.push(vec![lo0, lo1, hi1]);
        tris.push(vec![lo0, hi1, hi0]);
    }
    let area: f64 = tris
        .iter()
        .map(|t| {
            let (a, b) = (sub3(t[1], t[0]), sub3(t[2], t[0]));
            let c = [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ];
            (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt() / 2.0
        })
        .sum();
    // A is the band's first triangle and C its last: both on the rung at u = 0.
    let (a, c) = (1, tris.len() - 2);
    let (lo, hi) = (at(0, -0.5), at(0, 0.5));
    let fin: Vec<V> = vec![lo, hi, [hi[0], 0.0, 1.0], [lo[0], 0.0, 1.0]];
    let flip = |p: &[V], f: bool| -> Vec<V> {
        let mut p = p.to_vec();
        if f {
            p.reverse();
        }
        p
    };
    for c_flip in [false, true] {
        let rest: Vec<Vec<V>> = tris
            .iter()
            .enumerate()
            .filter(|&(k, _)| k != a && k != c)
            .map(|(_, t)| t.clone())
            .collect();
        for b_flip in [false, true] {
            let abc = [tris[a].clone(), flip(&fin, b_flip), flip(&tris[c], c_flip)];
            for order in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let faces: Vec<&[V]> = order
                    .iter()
                    .map(|&k| abc[k].as_slice())
                    .chain(rest.iter().map(Vec::as_slice))
                    .collect();
                let case = format!("order {order:?}, C flipped {c_flip}, B flipped {b_flip}");
                let b =
                    planar_sheet(&faces).unwrap_or_else(|e| panic!("{case}: {e} ({})", e.name()));
                assert_eq!(b.kind, SolidOrSheet::Sheet, "{case}");
                assert_eq!(counts(&b), [1, 1, 19, 40, 20], "{case}");
                assert!(
                    b.notes
                        .iter()
                        .any(|n| matches!(n, Note::SheetEdgeCopied { uses: 3, .. })),
                    "{case}: {:?}",
                    b.notes
                );
                assert!(b.findings.undecided.is_empty(), "{case}");
                near(sheet_area(&b), area + 1.0);
            }
        }
        // With no fin, the band.
        let mut band: Vec<Vec<V>> = tris.clone();
        band[c] = flip(&tris[c], c_flip);
        let faces: Vec<&[V]> = band.iter().map(Vec::as_slice).collect();
        let e = planar_sheet(&faces).err();
        assert!(
            matches!(e, Some(BuildError::NotOrientable { .. })),
            "C flipped {c_flip}: {e:?}"
        );
    }
}

// ---------------------------------------------------------------- a cone a rounding error from its cylinder
//
// The pin's #33979 (SolidCraft's step_in tests, kernel half): a shaft whose shoulder is written
// as a cone of semi-angle a rounding error from zero, read as the cylinder it is within the
// file's accuracy over its face. The pin's answers (SolidCraft step_in tests at the pin): a
// closed solid of 4 faces (5 for the split shoulder), volume pi r^2 20 within its tolerance.

/// A shaft of radius `r` from z 0 to 20: a cylinder wall to z 10, then a shoulder written as
/// a `CONICAL_SURFACE` of `semi_angle` at z 10, its top ring exactly on the cone (radius
/// `r + 10 tan a` at z 20); with `split` the shoulder is two faces of one loop each (the lower
/// half circle, the ruling up, the upper half circle back and the ruling down), else one band.
/// The file's uncertainty is `uncertainty` mm.
fn shaft(r: f64, semi_angle: f64, split: bool, uncertainty: f64) -> Exchange {
    shaft_at(r, semi_angle, split, uncertainty, 10.0, false)
}

/// [`shaft`] with its shoulder's cone written with its origin at height `datum` (its radius
/// there `r - (10 - datum) tan a`, the same cone), and with `mirror` as a `SURFACE_REPLICA` of
/// that cone reflecting x through zero, the shoulder's face written against the replica's
/// turned normal (t2's mirrored shoulder, zzGP).
fn shaft_at(
    r: f64,
    semi_angle: f64,
    split: bool,
    uncertainty: f64,
    datum: f64,
    mirror: bool,
) -> Exchange {
    let r_top = r + 10.0 * fmath::tan(semi_angle);
    let mut w = W::default();
    let z = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let ring = |w: &mut W, r: f64, h: f64| {
        let v = w.vertex([r, 0.0, h]);
        let c = w.circle([0.0, 0.0, h], z, x, r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
    };
    let cone = |w: &mut W| {
        let a = w.axis([0.0, 0.0, datum], z, x);
        let at_datum = r - (10.0 - datum) * fmath::tan(semi_angle);
        let parent = w.add(format!(
            "CONICAL_SURFACE('',#{a},{},{})",
            real(at_datum),
            real(semi_angle)
        ));
        if !mirror {
            return parent;
        }
        let axes = [
            Some([-1.0, 0.0, 0.0]),
            Some([0.0, 1.0, 0.0]),
            Some([0.0, 0.0, 1.0]),
        ];
        let op = operator(w, axes, [0.0; 3], None);
        w.add(format!("SURFACE_REPLICA('',#{parent},#{op})"))
    };
    let face = |w: &mut W, loops: &[&[(u64, bool)]], surface: u64, same_sense: bool| {
        let bounds: Vec<u64> = loops
            .iter()
            .enumerate()
            .map(|(k, l)| {
                let oes: Vec<u64> = l.iter().map(|&(e, o)| w.oe(e, o)).collect();
                w.bound(&oes, k == 0, true)
            })
            .collect();
        w.face(&bounds, surface, same_sense)
    };
    let c0 = ring(&mut w, r, 0.0);
    let bottom = w.plane([0.0; 3], [0.0, 0.0, -1.0], x);
    let a_wall = w.axis([0.0; 3], z, x);
    let wall = w.add(format!("CYLINDRICAL_SURFACE('',#{a_wall},{})", real(r)));
    let top = w.plane([0.0, 0.0, 20.0], z, x);
    let faces = if split {
        // Each shoulder ring split at angles 0 and pi into a half circle each way.
        let halves = |w: &mut W, r: f64, h: f64| {
            let (pe, pw) = ([r, 0.0, h], [-r, 0.0, h]);
            let (ve, vw) = (w.vertex(pe), w.vertex(pw));
            let c = w.circle([0.0, 0.0, h], z, x, r);
            let east = w.add(format!("EDGE_CURVE('',#{ve},#{vw},#{c},.T.)"));
            let west = w.add(format!("EDGE_CURVE('',#{vw},#{ve},#{c},.T.)"));
            ((ve, pe), (vw, pw), east, west)
        };
        let (e1, w1, arc1_e, arc1_w) = halves(&mut w, r, 10.0);
        let (e2, w2, arc2_e, arc2_w) = halves(&mut w, r_top, 20.0);
        let rule_e = w.line_edge(e1, e2, true);
        let rule_w = w.line_edge(w1, w2, true);
        let (cone_a, cone_b) = (cone(&mut w), cone(&mut w));
        vec![
            face(&mut w, &[&[(c0, false)]], bottom, true),
            face(
                &mut w,
                &[&[(c0, true)], &[(arc1_w, false), (arc1_e, false)]],
                wall,
                true,
            ),
            face(
                &mut w,
                &[&[
                    (arc1_e, true),
                    (rule_w, true),
                    (arc2_e, false),
                    (rule_e, false),
                ]],
                cone_a,
                !mirror,
            ),
            face(
                &mut w,
                &[&[
                    (arc1_w, true),
                    (rule_e, true),
                    (arc2_w, false),
                    (rule_w, false),
                ]],
                cone_b,
                !mirror,
            ),
            face(&mut w, &[&[(arc2_e, true), (arc2_w, true)]], top, true),
        ]
    } else {
        let c1 = ring(&mut w, r, 10.0);
        let c2 = ring(&mut w, r_top, 20.0);
        let shoulder = cone(&mut w);
        vec![
            face(&mut w, &[&[(c0, false)]], bottom, true),
            face(&mut w, &[&[(c0, true)], &[(c1, false)]], wall, true),
            face(&mut w, &[&[(c1, true)], &[(c2, false)]], shoulder, !mirror),
            face(&mut w, &[&[(c2, true)]], top, true),
        ]
    };
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('shaft',#{shell})"));
    w.file_in(&[solid], uncertainty, false)
}

/// The faces of `b` on a cone, and those on a cylinder.
fn cones_and_cylinders(b: &Built) -> [usize; 2] {
    let on = |f: fn(&Surface) -> bool| b.body.faces().filter(|x| f(x.surface())).count();
    [
        on(|s| matches!(s, Surface::Cone(_))),
        on(|s| matches!(s, Surface::Cylinder(_))),
    ]
}

/// SolidCraft's `a_shaft_shoulder_cone_rounding_error_from_a_cylinder_imports_closed` (the
/// pin's #33979), kernel half: a shoulder whose cone's semi-angle is a rounding error from
/// zero (3.49e-14 rad as a leadscrew file writes it, 6.9e-13 as SolidCraft's own export does)
/// is read as the cylinder it is, and the shaft closes with its volume of revolution, as the
/// pin's 4 faces and pi r^2 20.
#[test]
fn a_shaft_shoulder_cone_rounding_error_from_a_cylinder_imports_closed() {
    let r = 6.0;
    for a in [3.49e-14, 6.9e-13] {
        let b = built(&shaft(r, a, false, 1e-5));
        assert_eq!(b.findings.class, Class::Solid, "{a}");
        assert_eq!(counts(&b)[2], 4, "{a}");
        assert_eq!(cones_and_cylinders(&b), [0, 2], "{a}");
        near(vol(&b), PI * r * r * 20.0);
        // The shoulder is a recognition: the cone, built on its cylinder within its taper.
        let [rec] = b.recognized.as_slice() else {
            panic!("{a}: {:?}", b.recognized)
        };
        assert!(rec.deviation.mm() <= 20.0 * a, "{a}: {:?}", rec.deviation);
    }
}

/// SolidCraft's `a_shaft_shoulder_cone_split_in_two_imports_closed` (the pin's #33979), kernel
/// half: the same shoulder written as two faces of one loop each, which wind nothing round the
/// axis, reads as two faces on the cylinder; the shaft closes with the pin's 5 faces and
/// volume.
#[test]
fn a_shaft_shoulder_cone_split_in_two_imports_closed() {
    let r = 6.0;
    for a in [3.49e-14, 6.9e-13] {
        let b = built(&shaft(r, a, true, 1e-5));
        assert_eq!(b.findings.class, Class::Solid, "{a}");
        assert_eq!(counts(&b)[2], 5, "{a}");
        assert_eq!(cones_and_cylinders(&b), [0, 3], "{a}");
        near(vol(&b), PI * r * r * 20.0);
    }
}

/// A real shallow shoulder just past the resolution stays the cone it is: the shoulder's taper
/// over its 10 mm is `10 tan a`, so a semi-angle of 0.5e-6 (taper 5e-6) reads as the cylinder
/// and one of 2e-6 (taper 2e-5, twice the resolution) is kept, with the volume of its frustum,
/// `pi h (r^2 + r R + R^2) / 3`, on the wall's `pi r^2 10`. The file is accurate to 1e-3 mm,
/// which changes nothing: 0.5e-4 (taper 5e-4), which the pin reads as the cylinder there, is a
/// cone too (#4145).
#[test]
fn a_shallow_shoulder_just_past_the_resolution_stays_a_cone_with_its_frustum_volume() {
    let r = 6.0;
    for (a, cone) in [
        (0.5e-6, false),
        (2e-6, true),
        (0.5e-4, true),
        (2e-4, true),
        (1e-3, true),
    ] {
        let b = built(&shaft(r, a, false, 1e-3));
        assert_eq!(b.findings.class, Class::Solid, "{a}");
        let want = if cone { [1, 1] } else { [0, 2] };
        assert_eq!(cones_and_cylinders(&b), want, "{a}");
        let big = r + 10.0 * fmath::tan(a);
        let frustum = PI * 10.0 * (r * r + r * big + big * big) / 3.0;
        let v = vol(&b);
        if cone {
            near(v, PI * r * r * 10.0 + frustum);
        } else {
            // The cylinder within the taper: the volume within the band the taper sweeps.
            let band = 2.0 * PI * r * 10.0 * 10.0 * fmath::tan(a);
            assert!((v - PI * r * r * 20.0).abs() <= band, "{a}: {v}");
        }
    }
}

/// t2's mirrored shoulder (zzGP): the unsplit shoulder at tan a 5e-7 and a file uncertainty of
/// 1e-3 mm, its cone written with its origin at z 10, 8 or -90 (the same cone), plain or as a
/// `SURFACE_REPLICA` reflecting x through zero with the face written against it. The reading
/// measures from the written datum, the pin's: from z 10 the face is 10 mm away at most
/// (5e-6 mm) and from z 8 12 mm (6e-6 mm), each read as the cylinder of the cone's radius at
/// the datum, with a recorded bound at least the distance at both rims; from z -90 it is
/// 110 mm away (5.5e-5 mm, past the resolution) and the shoulder stays the cone, with its
/// frustum's volume (the pin refuses the mirrored replica). A mirror changes none of it.
#[test]
fn a_shoulder_cone_reads_from_its_datum_with_a_true_bound_plain_or_mirrored() {
    let r = 6.0;
    let a = fmath::atan(5e-7);
    let tan = fmath::tan(a);
    let r_top = r + 10.0 * tan;
    let frustum = PI * 10.0 * (r * r + r * r_top + r_top * r_top) / 3.0;
    let want = PI * r * r * 10.0 + frustum;
    for mirror in [false, true] {
        for (datum, cylinder) in [(10.0, true), (8.0, true), (-90.0, false)] {
            let case = format!("datum {datum}, mirror {mirror}");
            let b = built(&shaft_at(r, a, false, 1e-3, datum, mirror));
            assert_eq!(b.findings.class, Class::Solid, "{case}");
            assert!(
                b.findings.list.is_empty() && b.findings.undecided.is_empty(),
                "{case}: {:?}",
                b.findings
            );
            if !cylinder {
                assert_eq!(cones_and_cylinders(&b), [1, 1], "{case}");
                assert!(b.recognized.is_empty(), "{case}: {:?}", b.recognized);
                near(vol(&b), want);
                continue;
            }
            assert_eq!(cones_and_cylinders(&b), [0, 2], "{case}");
            // The cone's radius at the datum, `r - (10 - datum) tan a`.
            let at_datum = r - (10.0 - datum) * tan;
            let radii: Vec<f64> = b
                .body
                .faces()
                .filter_map(|f| match f.surface() {
                    Surface::Cylinder(c) => Some(c.radius().mm()),
                    _ => None,
                })
                .collect();
            assert!(
                radii.iter().any(|x| (x - at_datum).abs() <= 1e-12),
                "{case}: {radii:?}"
            );
            let [rec] = b.recognized.as_slice() else {
                panic!("{case}: {:?}", b.recognized)
            };
            let dev = rec.deviation.mm();
            let far = (r - at_datum).abs().max((r_top - at_datum).abs());
            assert!(far <= dev && dev <= 1e-5, "{case}: {far} > {dev}");
            // The volume of the wall and the cylinder at the datum, within `dev` over the shoulder's side of the true frustum's.
            let v = vol(&b);
            near(v, PI * (r * r + at_datum * at_datum) * 10.0);
            assert!(
                (v - want).abs() <= 2.0 * PI * r_top * 10.0 * dev,
                "{case}: {v}"
            );
        }
    }
}

#[test]
fn independent_step_builds_collect_in_file_order() {
    use scx_algo::executor::{Scoped, Serial};
    /// Runs the items listed alone, some twice.
    struct Some3([usize; 3]);
    impl scx_step::Executor for Some3 {
        fn scope(&self, _: usize, f: &(dyn Fn(usize) + Sync)) {
            self.0.iter().for_each(|&i| f(i));
        }
    }
    /// Runs the first item and the last but one, then stops: what it left out is cancelled.
    struct Stopping<'a>(&'a Stop);
    impl scx_step::Executor for Stopping<'_> {
        fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
            f(0);
            f(n - 2);
            self.0.set();
            f(1);
        }
    }
    let mut w = W::default();
    let mut parts = Vec::new();
    for size in 1..=4 {
        let faces = box_faces(
            &mut w,
            [0.0; 3],
            [f64::from(size); 3],
            BoxStyle::default(),
            &mut |_, _| Vec::new(),
        );
        let shell = closed_shell(&mut w, &faces);
        parts.push(w.add(format!("MANIFOLD_SOLID_BREP('ok',#{shell})")));
        parts.push(cone_with(&mut w, Some([4.0, 0.0, 5.0])));
    }
    let ex = w.part(&parts);
    let doc = Document::default();
    for limit in [1, u64::MAX] {
        let run = |pool: Option<&dyn scx_step::Executor>| {
            let (settings, stop) = (Settings::new().with_budget(limit), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let opts = ReadOptions::default();
            let result = match pool {
                Some(pool) => scx_step::import_with_executor(&ex, &opts, &mut cx, pool),
                None => import(&ex, &opts, &mut cx),
            }
            .unwrap();
            let bodies: Vec<_> = result
                .built
                .iter()
                .map(|b| (b.entity, vol(b).to_bits()))
                .collect();
            let refused: Vec<_> = result
                .unbuilt
                .iter()
                .map(|b| (b.entity, b.why.name()))
                .collect();
            let counted = [scratch.charged(), scratch.unreported(), scratch.overruns()];
            (bodies, refused, counted)
        };
        let expected = run(None);
        // the caller tells its own budget running out from a limit inside a step by this count
        assert_eq!(expected.2[2] > 0, limit == 1, "{:?}", expected.2);
        if limit == u64::MAX {
            assert_eq!(expected.0.len(), 4);
        }
        assert_eq!(run(Some(&Serial)), expected);
        assert_eq!(run(Some(&Scoped::new(3.try_into().unwrap()))), expected);
        // what an executor leaves out is built by the caller, and what it runs twice counts once
        assert_eq!(run(Some(&Some3([2, 0, 2]))), expected);
        assert_eq!(run(Some(&Some3([5, 5, 5]))), expected);
    }
    // A stop on the way: what was built before it stays, in file order and with its counts, and
    // every other body is cancelled. The seventh body is there without the second to the sixth.
    for limit in [1, u64::MAX] {
        let settings = Settings::new().with_budget(limit);
        let (stop, opts) = (Stop::new(), ReadOptions::default());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = scx_step::import_with_executor(&ex, &opts, &mut cx, &Stopping(&stop)).unwrap();
        let alone = |i: usize| {
            let (mut scratch, stop) = (Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let read = read(&ex, &opts).unwrap();
            let made = scx_step::build_body(&ex, &read.bodies[i], &opts, &mut cx);
            let id = read.bodies[i].entity;
            (id, made.map(|b| vol(&b).to_bits()).ok(), scratch.overruns())
        };
        let done = [alone(0), alone(6)];
        let built: Vec<_> = got
            .built
            .iter()
            .map(|b| (b.entity, vol(b).to_bits()))
            .collect();
        let want: Vec<_> = done.iter().filter_map(|d| Some((d.0, d.1?))).collect();
        assert_eq!(built, want, "{limit}");
        let cancelled = |u: &&scx_step::Unbuilt| matches!(u.why, BuildError::Cancelled);
        assert_eq!(got.unbuilt.iter().filter(cancelled).count(), 6, "{limit}");
        assert_eq!(built.len() + got.unbuilt.len(), 8, "{limit}");
        assert_eq!(scratch.overruns(), done[0].2 + done[1].2, "{limit}");
    }
}

/// The box's six faces, each with vertices and edges of its own.
fn loose_box(w: &mut W, lo: V, hi: V) -> Vec<u64> {
    let all = |w: &mut W| box_faces(w, lo, hi, BoxStyle::default(), &mut |_, _| Vec::new());
    (0..6).map(|k| all(w)[k]).collect()
}

/// A box of 6 in a box of 10 with one side `clear` of the wall at x = 10, in a file whose faces have
/// to be sewn (#3746). The nine ways of writing it: both boxes in one shell with their edges
/// shared, a corner written twice, and the faces of either or both boxes with edges of their own;
/// the last two also with the inner box as the void of a `BREP_WITH_VOIDS`.
fn boxes_to_sew(clear: f64) -> Vec<(String, Exchange)> {
    let (lo, hi) = ([4.0, 2.0, 2.0], [10.0 - clear, 8.0, 8.0]);
    let twice = BoxStyle {
        dup_vertex: Some(0.0),
        ..Default::default()
    };
    let shared = BoxStyle::default();
    let ways = [
        ("shared", shared, [false; 2]),
        ("a corner twice", twice, [false; 2]),
        ("outer loose", shared, [true, false]),
        ("inner loose", shared, [false, true]),
        ("both loose", shared, [true; 2]),
    ];
    let mut files = Vec::new();
    for (how, style, loose) in ways {
        for void in [false, true] {
            if void && how == "shared" {
                continue; // it closes as written
            }
            let mut w = W::default();
            let mut faces = |lo, hi, style, loose| {
                if loose {
                    loose_box(&mut w, lo, hi)
                } else {
                    box_faces(&mut w, lo, hi, style, &mut |_, _| Vec::new())
                }
            };
            let mut outer = faces([0.0; 3], [10.0; 3], style, loose[0]);
            let inner = faces(lo, hi, shared, loose[1]);
            let solid = if void {
                let (o, i) = (closed_shell(&mut w, &outer), closed_shell(&mut w, &inner));
                let v = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{i},.F.)"));
                w.add(format!("BREP_WITH_VOIDS('',#{o},(#{v}))"))
            } else {
                outer.extend(inner);
                let o = closed_shell(&mut w, &outer);
                w.add(format!("MANIFOLD_SOLID_BREP('',#{o})"))
            };
            files.push((format!("{how}, void {void}"), w.file(&[solid])));
        }
    }
    files
}

/// #3746: a file with a hollow that touches the wall it lies in is read as before, 10^3 - 6^3 = 784
/// of one solid with a void, and the import says so: in the body's notes and warnings and in the
/// report, by the two faces at x = 10. One 0.001 clear of the wall says nothing.
#[test]
fn a_hollow_on_the_wall_is_kept_and_told() {
    let opts = ReadOptions::default().closing_gaps();
    let flush = boxes_to_sew(0.0);
    assert_eq!(flush.len(), 9);
    for (what, ex) in &flush {
        let i = imported(ex, &opts);
        let [b] = &i.built[..] else {
            panic!("{what}: {:?}", i.unbuilt);
        };
        assert!(b.stitch.is_some() && b.findings.is_clean(), "{what}");
        assert_eq!((b.kind, b.body.faces().len()), (SolidOrSheet::Solid, 12));
        let solids = b.body.regions().filter(|r| r.is_solid()).count();
        assert_eq!((solids, b.body.regions().count()), (1, 3), "{what}");
        assert!((vol(b) - 784.0).abs() < 1e-6, "{what}: {}", vol(b));

        let told: Vec<_> = (b.notes.iter())
            .filter_map(|n| match *n {
                Note::HollowOnWall { face, wall } => Some((face.unwrap(), wall.unwrap())),
                _ => None,
            })
            .collect();
        let [(face, wall)] = told[..] else {
            panic!("{what}: {:?}", b.notes);
        };
        let body = b.entity;
        let said = ImportWarning::HollowOnWall {
            body,
            face: Some(face),
            wall: Some(wall),
        };
        assert_eq!(i.read.report.warnings, [said], "{what}");
        let own = |entity| b.faces.iter().find(|f| f.0 == entity).unwrap().1;
        let (face, wall) = (own(face), own(wall));
        let on_body = Warning {
            entity: Entity::Face(face),
            kind: WarningKind::HollowOnWall { wall },
        };
        assert!(
            b.warnings().contains(&on_body),
            "{what}: {:?}",
            b.warnings()
        );
        // both at x = 10, the hollow's 6 x 6 and the wall's 10 x 10
        for (id, size) in [(face, 6.0), (wall, 10.0)] {
            let at = b.body.face(id).unwrap().surface_box().unwrap();
            let (low, high) = (at.min(), at.max());
            assert!((low.x - 10.0).abs() < 1e-6 && (high.x - 10.0).abs() < 1e-6);
            assert!((high.y - low.y - size).abs() < 1e-6, "{what}: {at:?}");
        }
    }
    for (what, ex) in &boxes_to_sew(0.001) {
        let i = imported(ex, &opts);
        let [b] = &i.built[..] else {
            panic!("{what}: {:?}", i.unbuilt);
        };
        assert!((vol(b) - 784.036).abs() < 1e-6, "{what}: {}", vol(b));
        let on_wall = |n: &Note| matches!(n, Note::HollowOnWall { .. });
        assert!(!b.notes.iter().any(on_wall), "{what}: {:?}", b.notes);
        assert!(i.read.report.warnings.is_empty(), "{what}");
    }
}

/// #3746: of a copy of a solid whose hollow touches its wall, the note and the report tell. The copy
/// lists no faces of the file, so its own warnings, which name faces of the body, don't.
#[test]
fn a_copy_of_a_solid_with_a_hollow_on_the_wall_is_told_of_too() {
    let mut w = W::default();
    let mut all = loose_box(&mut w, [0.0; 3], [10.0; 3]);
    all.extend(loose_box(&mut w, [4.0, 2.0, 2.0], [10.0, 8.0, 8.0]));
    let shell = closed_shell(&mut w, &all);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let to = w.add("CARTESIAN_POINT('',(20.,0.,0.))");
    let by = w.add(format!(
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#{to},1.,$)"
    ));
    let copy = w.add(format!("SOLID_REPLICA('',#{solid},#{by})"));
    let i = imported(&w.file(&[copy]), &ReadOptions::default().closing_gaps());
    // the faces `loose_box` makes and leaves out are read as sheets beside it
    let b = i.built.iter().find(|b| b.entity == copy).unwrap();
    assert!((vol(b) - 784.0).abs() < 1e-6, "{}", vol(b));
    let told: Vec<_> = (b.notes.iter())
        .filter_map(|n| match *n {
            Note::HollowOnWall { face, wall } => Some((face, wall)),
            _ => None,
        })
        .collect();
    let [(face, wall)] = told[..] else {
        panic!("{:?}", b.notes);
    };
    assert!(face.is_some() && wall.is_some() && face != wall);
    let said = ImportWarning::HollowOnWall {
        body: b.entity,
        face,
        wall,
    };
    assert_eq!(i.read.report.warnings, [said]);
    assert!(b.faces.is_empty());
    let on_wall = |w: &Warning| matches!(w.kind, WarningKind::HollowOnWall { .. });
    assert!(!b.warnings().iter().any(on_wall));
}
