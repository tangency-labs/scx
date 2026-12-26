// Written for solidcorex. Apache-2.0.
//! A plate cut through by a tool whose corner lies on the plate's side, read back face by face as
//! regions (row `PF9999`).
//!
//! The cut leaves a line where two thin ends of material meet, and the Boolean opens it (`PF8542`):
//! the two ends then stand some 2.4 zones apart. An unfolded sheet's cut reads both faces through
//! [`Region::from_loose_drawn`], whose tolerance takes the two for one point, a pinch. That was
//! the end the loop came to first: one end on the near face and the other on the far one, whose loop
//! runs the other way, so the two faces' cuts stood more than the zone apart along the side
//! and the planar Boolean of one with the other was undecided. It is the corner itself now, where
//! the sides that kept their feet meet when run on.
//!
//! The expected areas are the plate's less the tool's, by plane geometry.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::project_edges;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Face};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{
    Loop2, Region, Region2, RegionOp, Seg2, Segment, SketchPiece, boolean_with_sources,
};
use scx_testkit::bodies::made::{self, Span};

/// The tolerance a sheet 120 across is read at.
const READ: f64 = 1.2e-5;

/// Where a case is laid: turned by `turn`, then moved.
#[derive(Clone, Copy)]
struct Place {
    turn: f64,
    by: [f64; 2],
}

const HERE: Place = Place {
    turn: 0.0,
    by: [0.0; 2],
};

impl Place {
    fn at(self, [x, y]: [f64; 2]) -> Point2 {
        let (c, s) = (fmath::cos(self.turn), fmath::sin(self.turn));
        Point2::new(c * x - s * y + self.by[0], s * x + c * y + self.by[1])
    }

    fn polygon(self, p: &[[f64; 2]]) -> Vec<Segment> {
        (0..p.len())
            .map(|i| Segment::line(self.at(p[i]), self.at(p[(i + 1) % p.len()])))
            .collect()
    }
}

fn region(of: Vec<Segment>) -> Region {
    Region::new(of, vec![], Resolution::DEFAULT).unwrap()
}

fn prism(r: &Region, lo: f64, hi: f64) -> Brep {
    let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
    made::extrude(r, &Frame::WORLD, span, &Document::default())
        .unwrap()
        .body
}

/// The outline of `face` as an application reads it: its edges' images run as its loops run, a
/// line's end moved to its neighbour's where they are apart (each side of an opened corner stops at
/// its own foot, to one side of the vertex).
fn outline(body: &Brep, face: Face<'_>, cx: &mut Cx<'_>) -> Region2 {
    let mut loops: Vec<Loop2> = Vec::new();
    for lp in face.loops() {
        let mut segs: Vec<Seg2> = Vec::new();
        for u in lp.uses() {
            let read = project_edges(body, &Frame::WORLD, &[u.edge().id()], cx).unwrap();
            let [Some(pieces)] = read.as_slice() else {
                panic!("an edge that is not read")
            };
            let [SketchPiece::Seg(seg)] = pieces.as_slice() else {
                panic!("a line or an arc is one piece: {pieces:?}")
            };
            segs.push(match u.sense() {
                Sense::Forward => *seg,
                Sense::Reversed => seg.reversed(),
            });
        }
        for k in 0..segs.len() {
            let next = (k + 1) % segs.len();
            let (end, start) = (segs[k].end().unwrap(), segs[next].start().unwrap());
            if let Seg2::Line { a, .. } = &mut segs[next] {
                *a = end;
            } else if let Seg2::Line { b, .. } = &mut segs[k] {
                *b = start;
            }
        }
        loops.push(Loop2 { segs });
    }
    let outer = loops.remove(0);
    Region2::new(outer, loops)
}

fn area(of: &[Region]) -> f64 {
    of.iter().map(Region::area).sum()
}

fn combined(a: &[Region], b: &[Region], op: RegionOp) -> Result<Vec<Region>, String> {
    let (ra, rb): (Vec<&Region>, Vec<&Region>) = (a.iter().collect(), b.iter().collect());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    boolean_with_sources(&ra, &rb, op, Resolution::DEFAULT, &mut budget, &stop)
        .map(|v| v.into_iter().map(|p| p.region).collect())
        .map_err(|e| format!("{op:?}: {e}"))
}

/// Cuts `tool` through a plate over `plate`, reads both its faces and works with them as an
/// unfolded sheet's cut does: the part of the plate each still covers, what each lost, and what
/// one lost that the other did not.
///
/// Then as a bend's line does: `beyond` is laid across the cut, and what one face lost there is cut
/// from what the other still covers there. Two readings of a shallow side a zone apart are several
/// apart along that line.
fn read_back(plate: &Region, tool: &Region, left: f64, beyond: &[Region]) -> Result<(), String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (sheet, tool) = (prism(plate, 0.0, 2.0), prism(tool, -5.0, 5.0));
    let cut = boolean(&sheet, &tool, BooleanOp::Subtract, &mut cx)
        .map_err(|e| format!("the cut: {e}"))?
        .body;
    let mut sides: Vec<Vec<Region>> = Vec::new();
    for z in [0.0, 2.0] {
        let mut on = Vec::new();
        for face in cut.faces() {
            if face.uses().any(|u| (u.start().point().z - z).abs() > 1e-9) {
                continue;
            }
            let loose = outline(&cut, face, &mut cx);
            let read = Length::from_mm(READ);
            let region = Region::from_loose_drawn(&loose, read, Resolution::DEFAULT)
                .map_err(|e| format!("reading at z {z}: {e}"))?;
            on.push(region);
        }
        sides.push(on);
    }
    let own = [plate.clone()];
    let mut lost = Vec::new();
    for on in &sides {
        let covers = combined(on, &own, RegionOp::Intersect)?;
        if (area(&covers) - left).abs() > 1e-3 {
            return Err(format!("covers {} of {left}", area(&covers)));
        }
        lost.push(combined(&own, &covers, RegionOp::Subtract)?);
    }
    for (a, b) in [(0, 1), (1, 0)] {
        let more = area(&combined(&lost[a], &lost[b], RegionOp::Subtract)?);
        if more > 1e-3 {
            return Err(format!("one face lost {more} more than the other"));
        }
        let whole = area(&combined(&sides[a], &lost[b], RegionOp::Union)?);
        if (whole - plate.area()).abs() > 1e-3 {
            return Err(format!("put back, {whole} of {}", plate.area()));
        }
        for past in beyond {
            let past = [past.clone()];
            let panel = combined(&own, &past, RegionOp::Intersect)?;
            let gone = combined(&lost[a], &panel, RegionOp::Intersect)?;
            let kept = combined(&panel, &lost[b], RegionOp::Subtract)?;
            let off = combined(&gone, &kept, RegionOp::Subtract)
                .map_err(|e| format!("beyond a line: {e}"))?;
            let sum = area(&gone) + area(&kept);
            if (area(&off) - area(&gone)).abs() > 1e-3 || (sum - area(&panel)).abs() > 1e-3 {
                return Err(format!("beyond a line, {} and {sum}", area(&off)));
            }
        }
    }
    Ok(())
}

#[test]
fn a_cut_with_its_corner_on_the_side_reads_alike_on_both_faces() {
    let turned = |turn, by| Place { turn, by };
    let places = [
        HERE,
        turned(0.3, [0.0; 2]),
        turned(2.0, [-40.0, 75.0]),
        turned(0.0, [3000.0, -2000.0]),
        turned(-1.1, [-900.0, 1300.0]),
    ];
    let mut wrong = Vec::new();
    let mut see = |what: String, got: Result<(), String>| {
        if let Err(e) = got {
            wrong.push(format!("{what}: {e}"));
        }
    };
    let slab = [[0.0, 0.0], [100.0, 0.0], [100.0, 76.0], [0.0, 76.0]];
    for (n, place) in places.into_iter().enumerate() {
        let plate = region(place.polygon(&slab));
        let beyond = |from: [f64; 2]| {
            from.map(|y| {
                region(place.polygon(&[[-50.0, y], [150.0, y], [150.0, 90.0], [-50.0, 90.0]]))
            })
        };
        // A triangle 3 deep from (off, 58.5), `half` high to either side: past the side by `-off`
        // it loses the tip there. (Past it by 6e-5 the widest-but-one cut's mouth is just as wide as
        // the reader's reach, and rounding decides on each face whether it is read closed.)
        for half in [0.4, 1.0, 3.0, 8.0] {
            for off in [
                0.0, 1e-7, -1e-7, 4e-6, -4e-6, 1.5e-5, -1.5e-5, 3e-5, -3e-5, 5.5e-5, -5.5e-5, 1e-3,
                -1e-3, 0.1, -0.1,
            ] {
                let tool = place.polygon(&[
                    [off, 58.5],
                    [3.0 + off, 58.5 - half],
                    [3.0 + off, 58.5 + half],
                ]);
                let past = (-off).max(0.0);
                let left = 7600.0 - 3.0 * half + past * past * half / 3.0;
                let bends = beyond([58.5 + 0.2123 * half, 58.5 + 0.7 * half]);
                let got = read_back(&plate, &region(tool), left, &bends);
                see(format!("place {n}, triangle {half}, corner at {off}"), got);
            }
        }
        // Lopsided: one side of the cut leaves the plate's side at 15 degrees, one at 80.
        let tool = place.polygon(&[[0.0, 30.0], [2.0, 30.352_654], [2.0, 37.464_102]]);
        let left = 7600.0 - (37.464_102 - 30.352_654);
        see(
            format!("place {n}, lopsided"),
            read_back(&plate, &region(tool), left, &beyond([30.2, 33.0])),
        );
        // A lens's half: two arcs of radius 5 from the corner to (4, 40 +- 2), and a line.
        let arc = |centre: [f64; 2], a: [f64; 2], b: [f64; 2]| {
            Segment::arc(place.at(centre), place.at(a), place.at(b), Sense::Forward)
        };
        let (tip, lo, hi) = ([0.0, 40.0], [4.0, 38.0], [4.0, 42.0]);
        let tool = region(vec![
            arc([4.0, 43.0], tip, lo),
            Segment::line(place.at(lo), place.at(hi)),
            arc([4.0, 37.0], hi, tip),
        ]);
        let left = 7600.0 - tool.area();
        see(
            format!("place {n}, arcs"),
            read_back(&plate, &tool, left, &beyond([40.3, 41.1])),
        );
        // On the rim of a round plate, from inside.
        let r = 20.0;
        let round = |a: [f64; 2], b: [f64; 2]| {
            Segment::arc(place.at([0.0; 2]), place.at(a), place.at(b), Sense::Forward)
        };
        let disc = region(vec![
            round([r, 0.0], [0.0, r]),
            round([0.0, r], [-r, 0.0]),
            round([-r, 0.0], [0.0, -r]),
            round([0.0, -r], [r, 0.0]),
        ]);
        let on = [r * fmath::cos(0.7), r * fmath::sin(0.7)];
        let tool = place.polygon(&[on, [on[0] - 2.0, on[1] - 5.0], [on[0] - 5.0, on[1] - 2.0]]);
        let tool = region(tool);
        let left = disc.area() - tool.area();
        see(
            format!("place {n}, rim"),
            read_back(&disc, &tool, left, &beyond([10.0, 12.0])),
        );
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
