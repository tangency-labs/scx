// Written for solidcorex. Apache-2.0.
//! A ring of an elliptic tube, all its faces on one rational spline that is closed both ways, whose
//! end rows a writer's rounding left a little apart (#4953). Within the accuracy the file states the
//! two ends are one, each way, and the ring is the closed solid it is, its volume by Pappus. Farther
//! apart than that they are not. The faces run over the start of the surface both ways.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::{Exchange, parse};
use scx_step::{Import, Note, ReadOptions, SolidOrSheet, import};

type V = [f64; 3];

/// The ring's radius, and the half axes of its tube across and along its axis.
const RING: f64 = 4.0;
const ACROSS: f64 = 1.2;
const ALONG: f64 = 0.7;

/// Which faces the ring is written in.
#[derive(Clone, Copy, Debug)]
enum Cut {
    /// Two half rings, each joined to itself along one arc.
    Halves,
    /// The halves cut once more along a second arc.
    Quarters,
}

/// Where the last row of control points lies off the first, each way, in mm.
#[derive(Clone, Copy, Debug)]
struct Gap {
    round: V,
    tube: V,
}

impl Gap {
    fn of(round: f64, tube: f64) -> Self {
        let [round, tube] = [round, tube].map(|d| [d * 0.6, 0.0, d * 0.8]);
        Self { round, tube }
    }
}

struct W {
    s: String,
    n: u64,
    /// The tube's half axis along the ring's.
    along: f64,
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

/// `p`, turned about x and moved: no part of the ring is square to an axis.
fn placed(p: V) -> V {
    let [x, y, z] = tilted(p);
    [x + 7.5, y - 3.25, z + 1.125]
}

fn tilted([x, y, z]: V) -> V {
    let (s, c) = fmath::sin_cos(0.4);
    [x, c * y - s * z, s * y + c * z]
}

impl W {
    fn new(along: f64) -> Self {
        Self {
            s: String::new(),
            n: 0,
            along,
        }
    }

    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }

    fn point(&mut self, p: V) -> u64 {
        let [x, y, z] = placed(p);
        self.add(format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    fn frame(&mut self, o: V, z: V, x: V) -> u64 {
        let o = self.point(o);
        let [z, x] = [z, x].map(|d| {
            let [x, y, z] = tilted(d);
            self.add(format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
        });
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    /// The whole ring as one spline: nine rows round the ring of nine points round the tube.
    fn surface(&mut self, gap: Gap) -> u64 {
        let turn = [
            [1, 0],
            [1, 1],
            [0, 1],
            [-1, 1],
            [-1, 0],
            [-1, -1],
            [0, -1],
            [1, -1],
            [1, 0],
        ]
        .map(|c| c.map(f64::from));
        let weight = |k: usize| {
            if k.is_multiple_of(2) {
                1.0
            } else {
                FRAC_1_SQRT_2
            }
        };
        let (mut rows, mut weights) = (Vec::new(), Vec::new());
        for (i, [x, y]) in turn.into_iter().enumerate() {
            let (mut row, mut w) = (Vec::new(), Vec::new());
            for (j, [r, z]) in turn.into_iter().enumerate() {
                let r = RING + ACROSS * r;
                let off = |at: usize, by: V| by.map(|d| if at == 8 { d } else { 0.0 });
                let (a, b) = (off(i, gap.round), off(j, gap.tube));
                row.push(self.point([
                    r * x + a[0] + b[0],
                    r * y + a[1] + b[1],
                    self.along * z + a[2] + b[2],
                ]));
                w.push(format!("{:?}", weight(i) * weight(j)));
            }
            rows.push(format!("({})", list(&row)));
            weights.push(format!("({})", w.join(",")));
        }
        self.add(format!(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.T.,.T.,.F.)\
             B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(3,2,2,2,3),(0.,1.,2.,3.,4.),(0.,1.,2.,3.,4.),\
             .UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
             REPRESENTATION_ITEM('')SURFACE())",
            rows.join(","),
            weights.join(",")
        ))
    }

    fn vertex(&mut self, round: f64, tube: f64) -> u64 {
        let ((s, c), (t, d)) = (fmath::sin_cos(round), fmath::sin_cos(tube));
        let r = RING + ACROSS * d;
        let p = self.point([r * c, r * s, self.along * t]);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }

    /// The edge from `a` to `b` round the ring, at the place `tube` of the tube.
    fn arc(&mut self, a: u64, b: u64, tube: f64) -> u64 {
        let (t, d) = fmath::sin_cos(tube);
        let at = self.frame([0.0, 0.0, self.along * t], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let on = self.add(format!("CIRCLE('',#{at},{:?})", RING + ACROSS * d));
        self.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)"))
    }

    /// The edge from `a` to `b` round the tube, at the place `round` of the ring.
    fn oval(&mut self, a: u64, b: u64, round: f64) -> u64 {
        let (s, c) = fmath::sin_cos(round);
        let at = self.frame([RING * c, RING * s, 0.0], [s, -c, 0.0], [c, s, 0.0]);
        let on = self.add(format!("ELLIPSE('',#{at},{ACROSS:?},{:?})", self.along));
        self.add(format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)"))
    }

    fn face(&mut self, on: u64, uses: [(u64, bool); 4]) -> u64 {
        let uses = uses.map(|(e, w)| {
            let way = if w { ".T." } else { ".F." };
            self.add(format!("ORIENTED_EDGE('',*,*,#{e},{way})"))
        });
        let l = self.add(format!("EDGE_LOOP('',({}))", list(&uses)));
        let b = self.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        self.add(format!("ADVANCED_FACE('',(#{b}),#{on},.T.)"))
    }

    /// The file of the ring, its accuracy stated as `stated` mm.
    fn ring(mut self, cut: Cut, gap: Gap, stated: f64) -> Exchange {
        let on = self.surface(gap);
        // An eighth of a turn past the start of the surface, and half a turn from there.
        let rounds = [0.25 * PI, 1.25 * PI];
        let tubes: &[f64] = match cut {
            Cut::Halves => &rounds[..1],
            Cut::Quarters => &rounds,
        };
        let n = tubes.len();
        let v = rounds.map(|r| tubes.iter().map(|&t| self.vertex(r, t)).collect::<Vec<_>>());
        let arcs = [0, 1].map(|i| {
            (0..n)
                .map(|j| self.arc(v[i][j], v[1 - i][j], tubes[j]))
                .collect::<Vec<_>>()
        });
        let ovals = [0, 1].map(|i| {
            (0..n)
                .map(|j| self.oval(v[i][j], v[i][(j + 1) % n], rounds[i]))
                .collect::<Vec<_>>()
        });
        let mut faces = Vec::new();
        for i in 0..2 {
            for j in 0..n {
                faces.push(self.face(
                    on,
                    [
                        (arcs[i][j], true),
                        (ovals[1 - i][j], true),
                        (arcs[i][(j + 1) % n], false),
                        (ovals[i][j], false),
                    ],
                ));
            }
        }
        let shell = self.add(format!("CLOSED_SHELL('',({}))", list(&faces)));
        let solid = self.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let long = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let turn = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let within = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({stated:?}),#{long},'distance_accuracy_value','')"
        ));
        let context = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{within}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{long},#{turn}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!("SHAPE_REPRESENTATION('',(#{solid}),#{context})"));
        parse(&format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
             FILE_NAME('t','',(''),(''),'','','');\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.s
        ))
        .unwrap()
        .exchange
    }
}

fn run<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn read(ex: &Exchange, proofs: Proofs) -> Import {
    run(proofs, |cx| {
        import(ex, &ReadOptions::default(), cx).unwrap()
    })
}

/// The ring of `cut` with its ends `round` and `tube` apart each way, read, as the one clean solid that
/// it is, its volume by Pappus to `within`.
fn holds(along: f64, cut: Cut, [round, tube]: [f64; 2], stated: f64, proofs: Proofs, within: f64) {
    let what = format!("{along} {cut:?} {round} {tube} stated {stated}");
    let made = read(
        &W::new(along).ring(cut, Gap::of(round, tube), stated),
        proofs,
    );
    assert!(made.unbuilt.is_empty(), "{what}: {:?}", made.unbuilt);
    let [b] = &made.built[..] else {
        panic!("{what}: {} bodies", made.built.len())
    };
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    let full = run(proofs, |cx| {
        scx_check::check(&b.body, cx, scx_check::Scope::Full).unwrap()
    });
    assert!(full.is_clean(), "{what}: {full:?}");
    let n = match cut {
        Cut::Halves => 2,
        Cut::Quarters => 4,
    };
    let counts = [
        b.body.faces().len(),
        b.body.edges().len(),
        b.body.vertices().len(),
    ];
    assert_eq!(counts, [n, 2 * n, n], "{what}");
    let all = RelAccuracy::new(1e-12).unwrap();
    let (mut work, stop) = (Budget::new(1 << 40), Stop::new());
    let v = volume(&b.body, all, &mut Scratch::default(), &mut work, &stop)
        .unwrap()
        .value;
    let by_hand = 2.0 * PI * RING * PI * ACROSS * along;
    assert!((v - by_hand).abs() <= within, "{what}: {v} for {by_hand}");
    // How far the surface moved is said, no less than half of either gap.
    let moved = b.notes.iter().filter_map(|n| match n {
        Note::Recognized { deviation, .. } => Some(*deviation),
        _ => None,
    });
    let said = moved.fold(0.0, f64::max);
    assert!(
        said >= 0.5 * round.max(tube) * (1.0 - 1e-6) && said <= stated,
        "{what}: {said}"
    );
}

/// Ends apart by a writer's rounding, and by half the stated accuracy, each way and both ways.
#[test]
fn a_ring_whose_ends_are_within_the_stated_accuracy_is_read() {
    for cut in [Cut::Halves, Cut::Quarters] {
        for gaps in [
            [0.0, 0.0],
            [2e-8, 2e-8],
            [2e-8, 0.0],
            [0.0, 2e-8],
            [5e-6, 5e-6],
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                // The tube's skin is some 155 square millimetres, and moves by half of each gap at most.
                let within = 1e-8 + 155.0 * 0.5 * (gaps[0] + gaps[1]);
                holds(ALONG, cut, gaps, 1e-5, proofs, within);
            }
        }
    }
}

/// A round tube's ring is a torus, and no less read.
#[test]
fn a_round_ring_whose_ends_are_apart_is_read() {
    for cut in [Cut::Halves, Cut::Quarters] {
        for gap in [2e-8, 5e-6] {
            holds(
                ACROSS,
                cut,
                [gap; 2],
                1e-5,
                Proofs::Prove,
                1e-8 + 200.0 * gap,
            );
        }
    }
}

/// Ends farther apart than the file's accuracy, in one way or both, aren't closed: the ring is no solid.
#[test]
fn a_ring_whose_ends_are_farther_apart_than_stated_is_not_closed() {
    for cut in [Cut::Halves, Cut::Quarters] {
        for [round, tube] in [[5e-5, 5e-5], [5e-5, 0.0], [0.0, 5e-5], [5e-5, 2e-8]] {
            let ex = W::new(ALONG).ring(cut, Gap::of(round, tube), 1e-5);
            let made = read(&ex, Proofs::Prove);
            let what = format!("{cut:?} {round} {tube}");
            assert!(made.built.is_empty(), "{what}: {:?}", made.built[0].notes);
            assert_eq!(made.unbuilt.len(), 1, "{what}");
        }
    }
}
