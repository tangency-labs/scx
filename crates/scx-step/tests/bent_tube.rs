// Written for solidcorex. Apache-2.0.
//! Tubes and rods bent through several torus faces, some with their loops written the wrong way
//! round, read whole whichever they are and in whatever order the file lists them (the pin's
//! #35252: `patch_beside` and `kin_agree`, `assembly/seams.rs`; its tests are
//! `kernel-solidcore/src/step_in/tests.rs::a_tube_bent_through_two_torus_faces_imports_whole_
//! whichever_loop_disagrees` and `a_rod_bent_through_three_to_five_torus_faces_imports_whole_
//! whichever_loops_disagree`). Every file is written here, and so are the bars of [`bars`], turned
//! from cylinders, cones and spheres with their loops written so.
//!
//! Each face whose loop disagrees with its `same_sense` is named by a [`Note::TurnedFace`], and no
//! other face is; and each solid is the same written to STEP again and read back.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod bars;
mod tips;

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Built, Note, ReadOptions, SolidOrSheet, import};

type V = [f64; 3];

/// The radius of the centre line.
const BEND: f64 = 30.0;

/// A tube bent round the z axis through (0, -30, 0): its centre line is the circle of radius 30
/// there, from (0, 0, 0) clockwise about +z through each angle of `bends` in turn.
#[derive(Clone, Copy)]
struct Tube<'a> {
    /// The walls' radii, the outer one first; with one it is a solid rod.
    walls: &'a [f64],
    bends: &'a [f64],
    /// How many faces go round each wall of each bend, side by side: one, with a seam edge along
    /// the bend, or more, each a patch of its torus with no seam.
    cuts: usize,
    /// Whether the seam edges are left out, each face, one round each bend, then bounded by its two
    /// circles alone: the bend, or all the rest of its torus.
    rims: bool,
    /// The tube angle of the first line along the walls: 0 on the outer equator, rising to +z.
    seam: f64,
    /// Which faces of the innermost wall, bend by bend and round the tube in each, have their
    /// loop the way round that disagrees with their `same_sense`.
    against: u32,
    /// Whether the first flat end faces into the rod, its loop turned with it: right in itself, and
    /// wrong beside every other face.
    end_in: bool,
    /// Whether the last bend ends where the first starts: a ring, with no flat ends.
    ring: bool,
}

/// One face of the file: its bounds, each its kind and its edges with the way each is run, its
/// surface and its `same_sense`.
type Face = (Vec<(&'static str, Vec<(usize, bool)>)>, usize, bool);

/// A file and what it is to come to.
struct File {
    text: String,
    /// The faces whose loops disagree with their `same_sense`, by entity number.
    wrong: BTreeSet<u64>,
    faces: usize,
    volume: f64,
    area: f64,
}

#[derive(Default)]
struct Lines(Vec<String>);

impl Lines {
    fn add(&mut self, body: String) -> usize {
        self.0.push(format!("#{}={body};\n", self.0.len() + 1));
        self.0.len()
    }

    fn point(&mut self, p: V) -> usize {
        self.add(format!(
            "CARTESIAN_POINT('',({:.16},{:.16},{:.16}))",
            p[0], p[1], p[2]
        ))
    }

    fn frame(&mut self, origin: V, axis: V, x: V) -> usize {
        let o = self.point(origin);
        let [a, x] = [axis, x].map(|d| {
            self.add(format!(
                "DIRECTION('',({:.16},{:.16},{:.16}))",
                d[0], d[1], d[2]
            ))
        });
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{a},#{x})"))
    }

    fn circle(&mut self, frame: usize, r: f64, [from, to]: [usize; 2]) -> usize {
        let c = self.add(format!("CIRCLE('',#{frame},{r:.16})"));
        self.add(format!("EDGE_CURVE('',#{from},#{to},#{c},.T.)"))
    }

    fn face(&mut self, (bounds, surface, sense): &Face) -> usize {
        let tf = |t: bool| if t { 'T' } else { 'F' };
        let mut ids = Vec::new();
        for (kind, uses) in bounds {
            let oriented: Vec<String> = uses
                .iter()
                .map(|&(e, s)| {
                    let o = self.add(format!("ORIENTED_EDGE('',*,*,#{e},.{}.)", tf(s)));
                    format!("#{o}")
                })
                .collect();
            let l = self.add(format!("EDGE_LOOP('',({}))", oriented.join(",")));
            ids.push(format!("#{}", self.add(format!("{kind}('',#{l},.T.)"))));
        }
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},.{}.)",
            ids.join(","),
            tf(*sense)
        ))
    }

    /// The file of the closed solid of `faces`, made and listed in the order of `order`; the
    /// loops of the faces `wrongs` are the wrong way round.
    fn solid(
        mut self,
        faces: &[Face],
        order: &[usize],
        wrongs: &BTreeSet<usize>,
        volume: f64,
        area: f64,
    ) -> File {
        let mut named = BTreeSet::new();
        let list: Vec<String> = order
            .iter()
            .map(|&i| {
                let id = self.face(&faces[i]);
                if wrongs.contains(&i) {
                    named.insert(id as u64);
                }
                format!("#{id}")
            })
            .collect();
        let shell = self.add(format!("CLOSED_SHELL('',({}))", list.join(",")));
        let solid = self.add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
        let units = [
            "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))",
            "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))",
            "(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())",
        ]
        .map(|u| self.add(u.into()));
        let [mm, rad, sr] = units;
        let near = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06),#{mm},'','')"
        ));
        let context = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{near}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
        ));
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.0.concat()
        );
        File {
            text,
            wrong: named,
            faces: faces.len(),
            volume,
            area,
        }
    }
}

fn off(p: V, d: V, s: f64) -> V {
    [p[0] + d[0] * s, p[1] + d[1] * s, p[2] + d[2] * s]
}

fn turned(uses: &mut [(usize, bool)]) {
    uses.reverse();
    for u in uses {
        u.1 = !u.1;
    }
}

impl Tube<'_> {
    /// The faces of the innermost wall.
    fn inner(&self) -> usize {
        self.bends.len() * self.cuts
    }

    fn faces(&self) -> usize {
        self.inner() * self.walls.len() + if self.ring { 0 } else { 2 }
    }

    /// By Pappus, a section's area and its perimeter times the centre line's length; the area
    /// with both ends.
    fn volume_and_area(&self) -> [f64; 2] {
        let length = BEND * self.bends.iter().sum::<f64>();
        let hole = self.walls.get(1).copied().unwrap_or(0.0);
        let section = PI * (self.walls[0] * self.walls[0] - hole * hole);
        let ends = if self.ring { 0.0 } else { 2.0 * section };
        let round: f64 = self.walls.iter().map(|r| TAU * r).sum();
        [section * length, round * length + ends]
    }

    /// The file, its faces made and listed in the order of `order`. The outer wall's faces look
    /// out of the tube, the way their tori's normals point; the inner wall's look into it
    /// (`same_sense` false).
    fn step(&self, order: &[usize]) -> File {
        let mut w = Lines::default();
        let (centre, z) = ([0.0, -BEND, 0.0], [0.0, 0.0, 1.0]);
        let (bends, cuts) = (self.bends.len(), self.cuts);
        let mut longitudes = vec![FRAC_PI_2];
        for b in self.bends {
            longitudes.push(longitudes[longitudes.len() - 1] - b);
        }
        let sections = if self.ring { bends } else { bends + 1 };
        // Out from the axis at a longitude, and the way the tube runs as the longitude falls.
        let radial = |u: f64| [fmath::cos(u), fmath::sin(u), 0.0];
        let back = |u: f64| [fmath::sin(u), -fmath::cos(u), 0.0];
        let angle = |i: usize| self.seam + TAU * i as f64 / cuts as f64;
        // By wall: the arcs round the tube at each section, the way the tube angle grows, and the
        // lines along each bend the way the longitude grows, from the bend's far end.
        let mut arcs = vec![vec![Vec::new(); sections]; self.walls.len()];
        let mut along = vec![vec![Vec::new(); bends]; self.walls.len()];
        for (wi, &r) in self.walls.iter().enumerate() {
            let mut corners = Vec::new();
            for (k, &u) in longitudes.iter().take(sections).enumerate() {
                let middle = off(centre, radial(u), BEND);
                let out = |a: f64| off(off([0.0; 3], radial(u), fmath::cos(a)), z, fmath::sin(a));
                let at: Vec<usize> = (0..cuts)
                    .map(|i| {
                        let p = w.point(off(middle, out(angle(i)), r));
                        w.add(format!("VERTEX_POINT('',#{p})"))
                    })
                    .collect();
                for i in 0..cuts {
                    let f = w.frame(middle, back(u), out(self.seam));
                    let e = w.circle(f, r, [at[i], at[(i + 1) % cuts]]);
                    arcs[wi][k].push(e);
                }
                corners.push(at);
            }
            for j in (0..bends).filter(|_| !self.rims) {
                for i in 0..cuts {
                    let a = angle(i);
                    let f = w.frame(off(centre, z, r * fmath::sin(a)), z, [1.0, 0.0, 0.0]);
                    let ends = [corners[(j + 1) % sections][i], corners[j][i]];
                    let e = w.circle(f, BEND + r * fmath::cos(a), ends);
                    along[wi][j].push(e);
                }
            }
        }
        let (mut faces, mut wrongs): (Vec<Face>, _) = (Vec::new(), BTreeSet::new());
        for (wi, &r) in self.walls.iter().enumerate() {
            let outer = wi == 0;
            for j in 0..bends {
                for i in 0..cuts {
                    let f = w.frame(centre, z, [1.0, 0.0, 0.0]);
                    let torus = w.add(format!("TOROIDAL_SURFACE('',#{f},{BEND:.1},{r:.1})"));
                    // Counter-clockwise about the torus's normal, out of the tube.
                    let (near, far) = (arcs[wi][j][i], arcs[wi][(j + 1) % sections][i]);
                    let mut bounds = if self.rims {
                        vec![vec![(near, true)], vec![(far, false)]]
                    } else {
                        let (low, high) = (along[wi][j][i], along[wi][j][(i + 1) % cuts]);
                        vec![vec![(low, true), (near, true), (high, false), (far, false)]]
                    };
                    let wrong =
                        wi + 1 == self.walls.len() && self.against >> (j * cuts + i) & 1 == 1;
                    if outer == wrong {
                        bounds.iter_mut().for_each(|b| turned(b));
                    }
                    if wrong {
                        wrongs.insert(faces.len());
                    }
                    let bounds = bounds.into_iter().map(|b| ("FACE_BOUND", b)).collect();
                    faces.push((bounds, torus, outer));
                }
            }
        }
        // The arcs run counter-clockwise about the way the longitude falls: clockwise about the
        // first end's normal, which points the other way, and counter-clockwise about the last's.
        for k in if self.ring { vec![] } else { vec![0, bends] } {
            let u = longitudes[k];
            let first_in = k == 0 && self.end_in;
            let way = if (k == 0) == first_in { 1.0 } else { -1.0 };
            let normal = off([0.0; 3], back(u), way);
            let f = w.frame(off(centre, radial(u), BEND), normal, z);
            let plane = w.add(format!("PLANE('',#{f})"));
            let bounds = (0..self.walls.len())
                .map(|wi| {
                    let mut uses: Vec<_> = arcs[wi][k].iter().map(|&e| (e, true)).collect();
                    if ((wi == 0) == (k == 0)) != first_in {
                        turned(&mut uses);
                    }
                    let kind = ["FACE_OUTER_BOUND", "FACE_BOUND"][wi.min(1)];
                    (kind, uses)
                })
                .collect();
            faces.push((bounds, plane, true));
        }
        assert_eq!(faces.len(), self.faces());
        let [volume, area] = self.volume_and_area();
        w.solid(&faces, order, &wrongs, volume, area)
    }
}

/// The one closed solid `text` reads as, nothing found in it, with the faces it names as turned;
/// or what else it comes to.
fn read(text: &str, cx: &mut Cx<'_>) -> Result<(Built, BTreeSet<u64>), String> {
    let exchange = parse(text).unwrap().exchange;
    let mut read = import(&exchange, &ReadOptions::default(), cx).map_err(|e| format!("{e:?}"))?;
    if read.built.len() != 1 || !read.unbuilt.is_empty() {
        return Err(format!("{} built, {:?}", read.built.len(), read.unbuilt));
    }
    let b = read.built.remove(0);
    if b.kind != SolidOrSheet::Solid || !b.findings.list.is_empty() {
        return Err(format!("{:?} {:?}", b.kind, b.findings.list));
    }
    let turned = b.notes.iter().filter_map(|n| match n {
        Note::TurnedFace { face } => Some(*face),
        _ => None,
    });
    let turned = turned.collect();
    Ok((b, turned))
}

/// How `body` differs from what `file` holds.
fn differs(body: &Brep, file: &File) -> Option<String> {
    let spec =
        MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
    let (mut scratch, mut budget) = (Scratch::default(), Budget::unlimited());
    let m = mass(body, &spec, &mut scratch, &mut budget, &Stop::new()).unwrap();
    let near = |a: f64, b: f64| (a - b).abs() < 1e-8 * b;
    let faces = body.faces().count();
    (faces != file.faces || !near(m.volume, file.volume) || !near(m.area, file.area)).then(|| {
        format!(
            "{faces} faces not {}, volume {} not {}, area {} not {}",
            file.faces, m.volume, file.volume, m.area, file.area
        )
    })
}

/// What `file` comes to where it is not the solid it holds with exactly its wrong faces named, or
/// with `again` where that is not the same solid written and read again, with no face to turn; and with `full`
/// what a full check finds.
fn fault(file: &File, full: bool, again: bool) -> Option<String> {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (b, turned) = match read(&file.text, &mut cx) {
        Ok(read) => read,
        Err(e) => return Some(e),
    };
    if let Some(why) = differs(&b.body, file) {
        return Some(format!("{why}, {:?}", b.notes));
    }
    if turned != file.wrong {
        return Some(format!("turned {turned:?} not {:?}", file.wrong));
    }
    if full {
        let r = scx_check::check(&b.body, &mut cx, Scope::Full).unwrap();
        if !r.is_clean() || r.class != Class::Solid {
            return Some(format!("{r:?}"));
        }
    }
    if !again {
        return None;
    }
    let bodies = [Body::new("rod", &b.body)];
    let (again, _) = write_bodies("again", &bodies, &WriteOptions::default(), &mut cx)
        .unwrap()
        .into_parts();
    match read(&again.text, &mut cx) {
        Err(e) => Some(format!("read again: {e}")),
        Ok((b, turned)) => differs(&b.body, file)
            .or_else(|| (!turned.is_empty()).then(|| format!("turned {turned:?}")))
            .map(|why| format!("read again: {why}")),
    }
}

/// `n` faces as written, the other way, and with every third one after another.
fn orders(n: usize) -> [Vec<usize>; 3] {
    let mixed = (0..3).flat_map(|k| (k..n).step_by(3)).collect();
    [(0..n).collect(), (0..n).rev().collect(), mixed]
}

/// Every set of `against` faces of `tube`, in every order of [`orders`], from both `seams`.
fn all(tube: Tube<'_>, seams: &[f64], failed: &mut Vec<String>) {
    for against in 0..1_u32 << tube.inner() {
        for &seam in seams {
            let tube = Tube {
                against,
                seam,
                ..tube
            };
            for (k, order) in orders(tube.faces()).iter().enumerate() {
                if let Some(why) = fault(&tube.step(order), against == 0 && k == 0, k == 0) {
                    let (n, cuts) = (tube.bends.len(), tube.cuts);
                    failed.push(format!(
                        "{n} bends, {cuts} faces round, against {against:b}, seam {seam:.3}, order {k}: {why}"
                    ));
                }
            }
        }
    }
}

const ROD: Tube<'_> = Tube {
    walls: &[8.0],
    bends: &[FRAC_PI_2, FRAC_PI_2],
    cuts: 1,
    rims: false,
    seam: 0.0,
    against: 0,
    end_in: false,
    ring: false,
};

/// A rod of radius 8 and a tube of radii 8 and 5 bent once, a quarter turn or 30 or 270 degrees,
/// the torus face's only neighbours its flat ends; and the rod bent twice.
#[test]
fn a_rod_bent_once_or_twice_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    for degrees in [30.0_f64, 90.0, 270.0] {
        for walls in [&[8.0][..], &[8.0, 5.0]] {
            for cuts in [1, 2] {
                let bent = Tube {
                    walls,
                    bends: &[degrees.to_radians()],
                    cuts,
                    ..ROD
                };
                all(bent, &[0.0, FRAC_PI_2, PI], &mut failed);
            }
        }
    }
    all(ROD, &[0.0, FRAC_PI_2, PI], &mut failed);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same rods and tubes with no seam edges: each torus face lies between two circles, and is the
/// bend or all the rest of its torus by the way they run alone.
#[test]
fn a_rod_bent_between_circles_alone_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    for degrees in [
        &[90.0_f64][..],
        &[270.0],
        &[90.0, 90.0],
        &[30.0, 90.0, 30.0],
    ] {
        let bends: Vec<f64> = degrees.iter().map(|d| d.to_radians()).collect();
        for walls in [&[8.0][..], &[8.0, 5.0]] {
            let bent = Tube {
                walls,
                bends: &bends,
                rims: true,
                ..ROD
            };
            all(bent, &[0.0, 0.5], &mut failed);
        }
    }
    let ring = Tube {
        bends: &[FRAC_PI_2; 4],
        rims: true,
        ring: true,
        ..ROD
    };
    all(ring, &[0.5], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

/// A rod bent once between circles alone, its two flat ends each right in itself, one saying that
/// the bend's loops are right and the other that they are not: nothing tells which it is, and it is
/// refused by name, whichever way they run.
#[test]
fn a_bend_whose_ends_disagree_about_it_is_refused() {
    for against in [0, 1] {
        let bent = Tube {
            bends: &[FRAC_PI_2],
            rims: true,
            end_in: true,
            against,
            ..ROD
        };
        for order in orders(bent.faces()) {
            let why = fault(&bent.step(&order), false, false).unwrap();
            assert!(why.contains("waits: Contradicted"), "{against}: {why}");
        }
    }
}

/// The pin's tube of radii 8 and 5 bent through two quarter circles, each wall of each bend one
/// face with its seam, whichever loops of the inner wall are the wrong way round. It read one
/// such as the rest of its torus: a closed solid of 2.3 times the volume.
#[test]
fn a_tube_bent_through_two_torus_faces_imports_whole_whichever_loop_disagrees() {
    let tube = Tube {
        walls: &[8.0, 5.0],
        ..ROD
    };
    let mut failed = Vec::new();
    all(tube, &[0.0, FRAC_PI_2, PI], &mut failed);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's rods of radius 8 bent through three, four and five bends, whichever loops are the
/// wrong way round. With all of three so, it read the middle one, which has only bends beside it,
/// as the rest of its torus.
#[test]
fn a_rod_bent_through_three_to_five_torus_faces_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    for degrees in [
        &[30.0_f64, 90.0, 30.0][..],
        &[30.0, 40.0, 50.0, 30.0],
        &[30.0; 5],
    ] {
        let bends: Vec<f64> = degrees.iter().map(|d| d.to_radians()).collect();
        let rod = Tube {
            bends: &bends,
            ..ROD
        };
        all(rod, &[0.0, FRAC_PI_2], &mut failed);
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same tube and rods with each bend's wall in two halves side by side, so that no face has
/// a seam and each one's loop bounds a patch of its torus or all the rest of it.
#[test]
fn a_tube_bent_through_half_tube_faces_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    let tube = Tube {
        walls: &[8.0, 5.0],
        cuts: 2,
        ..ROD
    };
    all(tube, &[0.0, 0.5], &mut failed);
    let bends = [30.0_f64, 90.0, 30.0].map(f64::to_radians);
    let rod = Tube {
        bends: &bends,
        cuts: 2,
        ..ROD
    };
    all(rod, &[0.0, 0.5], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

/// A ring in patches with no other face beside them, whichever are the wrong way round. All of them
/// so, each confirms the next, and each read as the rest of the torus gives seven times the ring's
/// volume (the pin's answer, `bug:step-ring-in-patches-all-reversed-seven-fold`).
#[test]
fn a_ring_in_patches_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    let bends = [FRAC_PI_2; 4];
    let ring = Tube {
        bends: &bends,
        cuts: 2,
        ring: true,
        ..ROD
    };
    all(ring, &[0.5], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}
