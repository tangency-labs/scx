// Written for solidcorex. Apache-2.0.
//! The pin's fillet tests whose body is an SMLib `.smb` file, replayed on the body converted
//! once with the pin (`tests/data/blend-inputs`, see its NOTICE).

use std::io::Read as _;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::blend::Section;

/// The body of `tests/data/blend-inputs/<name>.json.gz` opened by scx, and the pin's edges in
/// the pin's own order (`edges[i]` is the record edge of the pin's `i`th edge).
fn converted(name: &str) -> (Brep, Vec<EdgeId>) {
    let path = format!(
        "{}/tests/data/blend-inputs/{name}.json.gz",
        env!("CARGO_MANIFEST_DIR")
    );
    let gz = std::fs::File::open(&path).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let j: serde_json::Value = serde_json::from_str(&text).unwrap();
    let tree = super::pin_record::tree(&j["b0"]).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree).unwrap();
    let doc = Document::default();
    let opened =
        scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut PlainCx::new().cx(&doc)).unwrap();
    assert!(opened.stitched.is_none());
    let edges = j["edges"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| opened.index.edges[usize::try_from(i.as_u64().unwrap()).unwrap()])
        .collect();
    (opened.body, edges)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (scratch, budget) = (&mut scx_brep::op::Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// The round of the pin's edge `edge` at radius `r`.
fn round(body: &Brep, edge: EdgeId, r: f64) -> Result<Brep, scx_blend::InsertError> {
    let doc = Document::default();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut PlainCx::new().cx(&doc)).map(|b| b.done.body)
}

/// The pin's volume of `brepForFillet2` before the rounds.
const PIN_V0: f64 = 3616.411473110070;

/// The pin's accuracy on its round's skin: it holds its radius within `4e-5` (#24894).
const PIN_SKIN: f64 = 4e-5;

/// The volume band of `out`'s round faces against the pin's: two skins, each within its
/// accuracy of the true round, bound a volume of at most the round's area times the two
/// accuracies (scx's recorded on each face, else the body's resolution; the pin's
/// [`PIN_SKIN`]).
fn round_band(out: &Brep) -> f64 {
    let mut band = 0.0;
    let mut rounds = 0;
    for f in out.faces() {
        let scx_surface::Surface::Procedural(p) = f.surface() else {
            continue;
        };
        if !matches!(p.definition(), scx_surface::Definition::Blend(_)) {
            continue;
        }
        rounds += 1;
        let acc = f
            .accuracy()
            .map_or_else(|| out.resolution().zone().mm(), |a| a.reveal_length().mm());
        let area = scx_mass::face_area(
            f,
            RelAccuracy::new(1e-9).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        band += (acc + PIN_SKIN) * area;
    }
    assert!(rounds > 0, "no round face");
    band
}

/// One solid that keeps its contract, its volume removed by the round within the two skins'
/// band ([`round_band`]) of the pin's removed volume.
fn like_the_pin(out: &Brep, pin_v: f64) {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let mut cx = cx.cx(&doc);
    let class = scx_check::check(out, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
    scx_check::contract(out, &mut cx, Contacts::Refused).unwrap();
    let (got, want) = (PIN_V0 - vol(out), PIN_V0 - pin_v);
    let band = round_band(out);
    assert!(
        (got - want).abs() <= band,
        "removed {got} for the pin's {want}, band {band}"
    );
    // the pin's [8, 17, 11] and the collapsed rib where the round vanishes, as scx writes a
    // vanishing end (research 80 `BL52d`)
    let collapsed = out
        .edges()
        .filter(|e| matches!(e.shape(), scx_brep::EdgeShape::Collapsed))
        .count();
    assert_eq!(collapsed, 1);
    assert_eq!(
        [
            out.faces().count(),
            out.edges().count() - collapsed,
            out.vertices().count()
        ],
        [8, 17, 11]
    );
}

#[test]
fn the_converted_body_has_the_pins_volume() {
    let (body, edges) = converted("brepForFillet2");
    assert_eq!(edges.len(), 15);
    let v = vol(&body);
    assert!((v - PIN_V0).abs() <= 1e-9 * PIN_V0, "{v}");
}

/// The pin's #24894 `round_rail_stays_on_the_support_at_a_collapsed_end`
/// (`stubs4-degenerate-brepForFillet2-e5-r0.5`): the round of edge 5 runs out where its
/// supports turn tangent at the corner `(-4, 2, 22)`, its rail ending on the support's
/// boundary there. The pin builds it (`3616.228562111954`); so does scx (row PF1924: the
/// leg's first span cut to the tolerance, and the rail run on past the start keeping its
/// closing piece at the vanishing end).
#[test]
fn a_round_that_runs_out_at_a_collapsed_end_builds_as_the_pin() {
    let (body, edges) = converted("brepForFillet2");
    let out = round(&body, edges[5], 0.5).unwrap();
    like_the_pin(&out, 3616.228562111954);
}

/// The pin's #24894 `round_holds_its_radius_on_the_extension_used_for_trimming`
/// (`stubs4-degenerate-brepForFillet2-e7-r0.5`): the round of edge 7, which runs out at the
/// corner `(-4, 8, 28)`. The pin builds it (`3614.981376088978`, its Level 2 check clean); so
/// does scx (row PF1924: the leg's first span, refused for no series at the least step, cut). The pin's radius check on its untrimmed skin reads its solver's
/// internals: not portable, the volume and the contract stand for it.
#[test]
fn a_second_round_that_runs_out_at_a_collapsed_end_builds_as_the_pin() {
    let (body, edges) = converted("brepForFillet2");
    let out = round(&body, edges[7], 0.5).unwrap();
    like_the_pin(&out, 3614.981376088978);
}
