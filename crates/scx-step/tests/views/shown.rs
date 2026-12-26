// Written for solidcorex. Apache-2.0.
//! The bodies the views of an assembly show: the whole, without a component the view hides, one
//! component alone, and the callouts of placed parts.

use scx_step::ProductTree;
use scx_step::callouts::instances_of;
use scx_step::write::{Child, Part, write as write_step};

use super::*;

/// `all` of two pairs, 100 mm apart, of two plates 10 mm apart, with `more` of the entities it
/// is given: the shape representation of `all`, the representation that lists the plate, the
/// relationship and occurrence of each use (the pairs, then the plates), and the shape of the
/// plate.
fn assembly(more: impl Fn(&Entities) -> String) -> (Exchange, Entities) {
    let b = block([0.0; 3], [4.0; 3]);
    let child = |part, x: f64| {
        Child::new(
            part,
            Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        )
    };
    let part = |name, children, bodies| Part {
        name,
        children,
        bodies,
        ..Part::default()
    };
    let parts = [
        part("all", vec![child(1, 0.0), child(1, 100.0)], vec![]),
        part("pair", vec![child(2, 0.0), child(2, 10.0)], vec![]),
        part("plate", vec![], vec![Body::new("plate", &b)]),
    ];
    let w = run(|cx| write_step(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let text = w.into_parts().0.text;
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let of = |name: &'static str| ex.instances().filter(move |(_, e)| e.has(name));
    let at = |id: u64, k: usize| ex.get(id).unwrap().params()[k].as_ref_id().unwrap();
    let tree = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .products;
    let definition = |name: &str| {
        tree.parts
            .iter()
            .find(|p| p.name == name)
            .unwrap()
            .definition
    };
    let shape = |name: &str| {
        let mut all = of("PRODUCT_DEFINITION_SHAPE").map(|x| x.0);
        all.find(|s| at(*s, 2) == definition(name)).unwrap()
    };
    let rep = |name: &str| {
        let mut all = of("SHAPE_DEFINITION_REPRESENTATION").map(|x| x.0);
        at(all.find(|s| at(*s, 0) == shape(name)).unwrap(), 1)
    };
    let uses = |name: &str| -> Vec<(u64, u64)> {
        let placed = of("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION");
        let placed = placed.map(|(id, _)| (at(id, 0), at(at(id, 1), 2)));
        placed
            .filter(|(_, o)| at(*o, 3) == definition(name))
            .collect()
    };
    let entities = Entities {
        context: of("GEOMETRIC_REPRESENTATION_CONTEXT").next().unwrap().0,
        all: rep("all"),
        plate: tree.placed[0].representation,
        body: tree.placed[0].body,
        pairs: uses("all"),
        plates: uses("pair"),
        plate_shape: shape("plate"),
        pair: rep("pair"),
    };
    (with(&text, &more(&entities)), entities)
}

struct Entities {
    context: u64,
    all: u64,
    plate: u64,
    body: u64,
    pairs: Vec<(u64, u64)>,
    plates: Vec<(u64, u64)>,
    plate_shape: u64,
    pair: u64,
}

/// A view `id` that maps `rep` and lists `items` too, and what each view needs, once.
fn view(id: u64, rep: u64, items: &str, context: u64) -> String {
    format!(
        "#{id}=DRAUGHTING_MODEL('',(#{},#{}{items}),#{context});\n#{}=CAMERA_MODEL_D3('v{id}',#9001,#9003);\n\
         #{}=MAPPED_ITEM('',#{},#9001);\n#{}=REPRESENTATION_MAP(#9001,#{rep});\n",
        id + 1,
        id + 2,
        id + 1,
        id + 2,
        id + 3,
        id + 3
    )
}

const CAMERA: &str = "#9001=AXIS2_PLACEMENT_3D('',#9002,$,$);\n#9002=CARTESIAN_POINT('',(0.,0.,0.));\n\
    #9003=VIEW_VOLUME(.PARALLEL.,#9002,100.,0.,.F.,0.,.F.,.F.,#9004);\n#9004=PLANAR_BOX('',40.,30.,#9001);\n\
    #9005=PRESENTATION_STYLE_ASSIGNMENT((NULL_STYLE(.NULL.)));\n";

/// Where along x each of the bodies `v` shows in `model` is.
fn along(v: &Views, model: u64, ex: &Exchange) -> Vec<f64> {
    let import = run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap();
    let shown = v.shown(ex, &import.read, &import.built);
    let x = |tree: &ProductTree, k: usize| {
        let p = tree.placed[k].world.placed().unwrap();
        p.apply(Point3::ORIGIN).x
    };
    let mut out = Vec::new();
    for b in &shown[&model].bodies {
        assert_eq!(import.built[b.built.unwrap()].entity, b.entity);
        out.push(x(&import.read.products, b.placed.unwrap()));
    }
    out
}

/// The view of the whole shows all four plates (§9.4.2.3); with an override of a null style on
/// the way to one plate, the other three; on a pair, the other pair; on the body at that place
/// likewise. A view that maps the plate's own representation is the plate's, and shows it where
/// it is first used. A hidden override of the global model holds in every view.
#[test]
fn a_view_of_an_assembly_shows_its_components_but_the_hidden() {
    let hide = |id: u64, item: u64, path: &[u64]| {
        let path: Vec<String> = path.iter().map(|p| format!("#{p}")).collect();
        format!(
            "#{id}=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#9005),#{item},$,({}));\n",
            path.join(",")
        )
    };
    let build = |global: bool| {
        assembly(|e| {
            let mapped = |id: u64| id + 2;
            let mut s = CAMERA.to_owned();
            s += &view(9100, e.all, "", e.context);
            s += &view(9200, e.all, ",#9210", e.context);
            s += &hide(9210, e.plate, &[mapped(9200), e.pairs[1].0, e.plates[0].0]);
            s += &view(9300, e.all, ",#9310", e.context);
            s += &hide(9310, e.pair, &[mapped(9300), e.pairs[0].0]);
            s += &view(9400, e.all, ",#9410", e.context);
            s += &hide(9410, e.body, &[mapped(9400), e.pairs[1].0, e.plates[1].0]);
            s += &view(9500, e.plate, "", e.context);
            if global {
                write!(s,
                    "#9600=DRAUGHTING_MODEL('',(#9601,#9610),#{});\n#9601=MAPPED_ITEM('',#9103,#9001);\n\
                     #9602=MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP('','',#9100,#9600);\n",
                    e.context
                ).unwrap();
                s += &hide(9610, e.plate, &[9601, e.pairs[0].0, e.plates[0].0]);
            }
            s
        })
    };
    let (ex, _) = build(false);
    let (_, v) = views(&ex);
    assert!(v.skipped.is_empty(), "{:?}", v.skipped);
    assert_eq!(along(&v, 9100, &ex), [0.0, 10.0, 100.0, 110.0]);
    assert_eq!(along(&v, 9200, &ex), [0.0, 10.0, 110.0]);
    assert_eq!(along(&v, 9300, &ex), [100.0, 110.0]);
    assert_eq!(along(&v, 9400, &ex), [0.0, 10.0, 100.0]);
    assert_eq!(along(&v, 9500, &ex), [0.0]);
    let (ex, _) = build(true);
    let (_, v) = views(&ex);
    assert_eq!(along(&v, 9100, &ex), [10.0, 100.0, 110.0]);
    assert_eq!(along(&v, 9200, &ex), [10.0, 110.0]);
}

/// A callout of a placed part, shown in the view of the whole: it is the part's, in the part's
/// own coordinates, once at each use. One only the global model has, and one no model but a plane
/// has, are in no view.
#[test]
fn callouts_of_placed_parts_and_those_in_no_view() {
    let (ex, e) = assembly(|e| {
        let mut s = CAMERA.to_owned();
        s += &view(9100, e.all, ",#9700", e.context);
        s + &format!(
            "#9600=DRAUGHTING_MODEL('',(#9700,#9701),#{});\n#9700=DRAUGHTING_CALLOUT('a',());\n\
             #9701=DRAUGHTING_CALLOUT('b',());\n#9702=DRAUGHTING_CALLOUT('c',());\n\
             #9710=SHAPE_ASPECT('',$,#{},.T.);\n#9711=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#9710,#9600,#9700);\n\
             #9712=ANNOTATION_PLANE('',(),#9713,(#9702));\n#9713=PLANE('',#9001);\n",
            e.context, e.plate_shape
        )
    });
    let (drawn, v) = views(&ex);
    assert_eq!(v.unshown, [9701, 9702]);
    let a = drawn.callout(9700).unwrap();
    assert_eq!(
        (a.shape, &a.models[..]),
        (Some(e.plate_shape), &[9100, 9600][..])
    );
    let tree = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .products;
    assert_eq!(instances_of(&ex, a.shape.unwrap(), &tree).len(), 4);
}

/// A part whose shape is one block listed by itself and the same block again by a mapped item
/// (its list is written by hand): a view of the shape shows both, one that maps it hidden shows
/// none, and an invisible mapped item hides its own placement alone.
#[test]
fn a_view_shows_what_a_mapped_item_places() {
    let b = block([0.0; 3], [4.0; 3]);
    let part = [Part {
        name: "plate",
        bodies: vec![Body::new("plate", &b)],
        ..Part::default()
    }];
    let w = run(|cx| write_step(&part, 0, &WriteOptions::default(), cx)).unwrap();
    let text = w.into_parts().0.text;
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let tree = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .products;
    let (rep, body) = (tree.placed[0].representation, tree.placed[0].body);
    let context = ex.get(rep).unwrap().params()[2].as_ref_id().unwrap();
    // The body moves to a representation of its own, which the part's maps twice.
    let more = format!(
        "#90001=SHAPE_REPRESENTATION('',(#90003,#{body}),#{context});\n\
         #90002=REPRESENTATION_MAP(#90003,#90001);\n#90003=AXIS2_PLACEMENT_3D('',#90004,$,$);\n\
         #90004=CARTESIAN_POINT('',(0.,0.,0.));\n#90005=MAPPED_ITEM('',#90002,#90003);\n\
         #90006=CARTESIAN_POINT('',(50.,0.,0.));\n#90007=AXIS2_PLACEMENT_3D('',#90006,$,$);\n\
         #90008=MAPPED_ITEM('',#90002,#90007);\n\
         #90010=REPRESENTATION_MAP(#90003,#{rep});\n#90011=MAPPED_ITEM('',#90010,#90003);\n\
         #90012=DRAUGHTING_MODEL('one',(#90011),#{context});\n\
         #90013=STYLED_ITEM('',(),#90011);\n"
    );
    let own = ex.get(rep).unwrap().name().to_owned();
    let start = text
        .find(&format!("#{rep}={own}("))
        .or_else(|| text.find(&format!("#{rep} = {own}(")))
        .unwrap();
    let end = start + text[start..].find(';').unwrap();
    let mapped = format!("#{rep}={own}('',(#90005,#90008),#{context})");
    let text = format!("{}{mapped}{}", &text[..start], &text[end..]);
    let shown = |hidden: &str| {
        let ex = with(&text, &format!("{more}{hidden}"));
        let (_, v) = views(&ex);
        let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
        v.shown(&ex, &read, &[]).get(&90012).map(|s| s.bodies.len())
    };
    assert_eq!(shown(""), Some(2));
    assert_eq!(shown("#90020=INVISIBILITY((#90008));\n"), Some(1));
    // Nothing is mapped any more: the model says nothing of geometry.
    assert_eq!(shown("#90020=INVISIBILITY((#90013));\n"), None);
}

/// A mesh in construction geometry related to the part's shape is no part of it: a view of the
/// part or of an assembly does not show it, and one that maps the sketch as well does.
#[test]
fn a_view_shows_a_mesh_of_construction_geometry_only_where_it_maps_it() {
    let (ex, _) = assembly(|e| {
        let mut s = CAMERA.to_owned();
        s += &view(9100, e.all, "", e.context);
        s += &view(9200, e.plate, "", e.context);
        s += &view(9300, e.plate, ",#9310", e.context);
        write!(
            s,
            "#9310=MAPPED_ITEM('',#9311,#9001);\n#9311=REPRESENTATION_MAP(#9001,#9320);\n\
             #9320=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#9001,#9322),#{});\n\
             #9321=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{},#9320);\n\
             #9322=TESSELLATED_SHELL('',(#9323),$);\n\
             #9323=COMPLEX_TRIANGULATED_FACE('',#9324,3,(),$,(),((1,2,3)),());\n\
             #9324=COORDINATES_LIST('',3,((0.,0.,9.),(1.,0.,9.),(0.,1.,9.)));\n",
            e.context, e.plate
        )
        .unwrap();
        s
    });
    let (_, v) = views(&ex);
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let placed = &read.products.meshes;
    assert_eq!(placed.len(), 4);
    assert!(placed.iter().all(|m| m.construction && m.mesh == 9322));
    let shown = v.shown(&ex, &read, &[]);
    let of = |model: u64| (shown[&model].bodies.len(), shown[&model].meshes.len());
    assert_eq!([of(9100), of(9200), of(9300)], [(4, 0), (1, 0), (1, 1)]);
}
