// Written for solidcorex. Apache-2.0.
//! A tube standing on the floor beside a wall, under the blend that fills the wall's foot (row
//! `PF9075`): the tube stands through the fill and its bore stays empty.
//!
//! The floor is z = 0 at y < 0 and the wall is y = 0 above it. The fill's height over the
//! floor is a closed form of the distance from the wall, so what a blend adds is its section
//! along the wall, less one integral over the tube's circle (its part up to its top, the bore
//! with it) and one over the bore's above the top. How deep the bore goes does not enter.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, mm, union, vol};

/// The part's length along the wall.
const LONG: f64 = 40.0;

/// How near what is added is held to the integral.
const NEAR: f64 = 1e-5;

/// An upright circle: where it is along the wall, how far its axis is from the wall, its radius.
type Disc = [f64; 3];

#[derive(Clone, Copy, Debug)]
enum Fill {
    Round(f64),
    Chamfer(f64),
}

impl Fill {
    fn area(self) -> f64 {
        match self {
            Self::Round(r) => r * r * (1.0 - PI / 4.0),
            Self::Chamfer(c) => c * c / 2.0,
        }
    }

    /// Its height over the floor at `d` from the wall.
    fn height(self, d: f64) -> f64 {
        match self {
            Self::Round(r) if d < r => r - (r * r - (r - d) * (r - d)).sqrt(),
            Self::Round(_) => 0.0,
            Self::Chamfer(c) => (c - d).max(0.0),
        }
    }

    /// The integral over `disc` of `of` the height.
    fn over(self, [_, off, r]: Disc, of: impl Fn(f64) -> f64) -> f64 {
        let n = 20_000_u32;
        let step = PI / f64::from(n);
        (0..n)
            .map(|i| {
                let a = step * (f64::from(i) + 0.5);
                let w = r * fmath::sin(a);
                2.0 * w * w * step * of(self.height(off - r * fmath::cos(a)))
            })
            .sum()
    }
}

/// A tube of the outline `outer`, `top` high, with the bore `bore` from the height `from` (below
/// the floor under 0) up through its top; `beside` is a hole through the floor.
#[derive(Clone, Copy, Debug)]
struct Case {
    outer: Disc,
    top: f64,
    bore: Disc,
    from: f64,
    beside: Option<Disc>,
    fill: Fill,
}

impl Case {
    fn body(&self) -> Brep {
        let up = [0.0, 0.0, 1.0];
        let rod =
            |[x, off, r]: Disc, low: f64, high: f64| cylinder([x, -off, low], up, r, high - low);
        let b = union(
            &block([0.0, -20.0, -10.0], [LONG, 30.0, 10.0]),
            &block([0.0, 0.0, 0.0], [LONG, 10.0, 12.0]),
        );
        let b = union(&b, &rod(self.outer, -1.0, self.top));
        let b = cut(&b, &rod(self.bore, self.from, 30.0));
        match self.beside {
            Some(d) => cut(&b, &rod(d, -20.0, 30.0)),
            None => b,
        }
    }

    /// What the blend adds.
    fn want(&self) -> f64 {
        self.fill.area() * LONG
            - self.fill.over(self.outer, |h| h.min(self.top))
            - self.fill.over(self.bore, |h| (h - self.top).max(0.0))
            - self.beside.map_or(0.0, |d| self.fill.over(d, |h| h))
    }
}

/// What `fill` adds to `body` in the mode `proofs`: one solid that checks clean.
fn adds(body: &Brep, fill: Fill, proofs: Proofs) -> Result<f64, String> {
    let (size, section) = match fill {
        Fill::Round(r) => (Size::Radius(mm(r)), Section::Circle),
        Fill::Chamfer(c) => (Size::Chamfer(Chamfer::Equal(mm(c))), Section::Chord),
    };
    let ask = BlendAsk {
        edges: vec![edge_at(body, [1.0, 0.0, 0.0])],
        size,
        section,
    };
    let settings = Settings::new().with_proofs(proofs);
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, &[ask], &BlendOptions::default(), cx)
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let report = scx_check::check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let solids = out.regions().filter(|r| r.is_solid()).count();
    if report.class != Class::Solid || solids != 1 {
        return Err(format!("{solids} solids, {report:?}"));
    }
    Ok(vol(&out) - vol(body))
}

/// The curved walls in NURBS, the planes as they are.
fn twin(body: &Brep) -> Brep {
    let flat: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    scx_bodyq::nurbs_twin(body, &flat).unwrap().body
}

/// Asks for every case in both modes, the planes with cylinders and with NURBS for them, and
/// holds what is added to [`Case::want`].
fn hold(cases: &[Case]) {
    let mut wrong = Vec::new();
    for c in cases {
        let (body, want) = (c.body(), c.want());
        for (kind, body) in [("", &body), (" in NURBS", &twin(&body))] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                match adds(body, c.fill, proofs) {
                    Ok(v) if (v - want).abs() < NEAR => {}
                    Ok(v) => wrong.push(format!("{c:?}{kind}, {proofs:?}: adds {v}, not {want}")),
                    Err(e) => wrong.push(format!(
                        "{c:?}{kind}, {proofs:?}: {}",
                        &e[..e.len().min(300)]
                    )),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A tube 3.5 high, r 0.5 with a bore r 0.25 down to 0.5, standing out of a chamfer 4 that comes
/// up to 2.9 at its axis.
const TUBE: Case = Case {
    outer: [10.0, 1.1, 0.5],
    top: 3.5,
    bore: [10.0, 1.1, 0.25],
    from: 0.5,
    beside: None,
    fill: Fill::Chamfer(4.0),
};

/// However deep the bore goes, from above the fill to through the part, with a hole through
/// the floor beside the tube and without one. The fill went into the bore up to its own
/// height: 0.471239 = 2.4 pi 0.0625 too much at 0.5.
#[test]
fn a_blind_bore_in_a_tube_stays_empty_at_every_depth() {
    let mut cases = Vec::new();
    for from in [3.2, 2.9, 2.0, 0.5, 0.0, -2.0, -20.0] {
        cases.push(Case { from, ..TUBE });
    }
    for from in [3.2, 0.5, -2.0] {
        cases.push(Case {
            from,
            beside: Some([26.0, 2.0, 0.8]),
            ..TUBE
        });
    }
    hold(&cases);
}

/// Bores from a hair's to a thin wall's, off the tube's axis, tubes nearer and farther from the
/// wall and across the fill's end, chamfers and rounds from under the bore's floor to over the tube.
#[test]
fn a_bored_tube_stands_in_a_fill_of_any_size() {
    let mut cases = Vec::new();
    for r in [0.02, 0.48] {
        cases.push(Case {
            bore: [10.0, 1.1, r],
            ..TUBE
        });
    }
    cases.push(Case {
        bore: [10.1, 1.2, 0.25],
        ..TUBE
    });
    for off in [0.7, 3.0, 3.8] {
        cases.push(Case {
            outer: [10.0, off, 0.5],
            bore: [10.0, off, 0.25],
            ..TUBE
        });
    }
    for size in [1.2, 1.7, 2.0, 3.0, 6.0] {
        cases.push(Case {
            fill: Fill::Chamfer(size),
            ..TUBE
        });
        cases.push(Case {
            fill: Fill::Round(size),
            ..TUBE
        });
    }
    hold(&cases);
}

/// A fill over the tube's top covers the tube's ring, and the bore goes on up through it.
#[test]
fn the_bore_of_a_tube_the_fill_covers_stays_open() {
    let mut cases = Vec::new();
    for from in [0.5, -20.0] {
        for top in [1.5, 2.9] {
            cases.push(Case { top, from, ..TUBE });
        }
    }
    hold(&cases);
}
