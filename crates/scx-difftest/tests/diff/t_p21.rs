// Written for solidcorex. Apache-2.0.
//! scx-p21 against the pin's `solidcore-record` STEP reader: the Part 21 grammar on edge
//! cases, then every file of a corpus through the reader, the units, the protocol, the
//! Part 42 reader and the product structure.
//!
//! The edge cases go through the harness: one pool the two readers agree on, and one pool
//! per pin defect (`pin_defects.rs`), each with controls beside the defective inputs. An
//! exchange is compared by a canonical form: the header's fields, the schemas, every
//! instance in id order (each record's name and parameters, a real by its bits) and the
//! duplicated ids. A refusal is compared only as a refusal: the two readers' messages
//! differ by design.
//!
//! The corpus is the pin's STEP fixtures (beside this repository, as the pin is), plus,
//! when `SCX_P21_CORPUS` names a directory, every `.stp` and `.step` file under it (the NIST
//! PMI models are the one used so far). Each category prints a harness line; a mismatch in
//! any fails the test, and scx is run twice on every file to check it is deterministic.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use crate::harness::{Bits, Gen, Item, Out, SplitMix64, run, run_defect};
#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Dec, Pins};
#[cfg(not(scx_pin_recorder))]
use crate::pin_defects;

use scx_p21 as x;

// ---- the canonical form ------------------------------------------------------------------

/// A parameter, in a form both readers' parameters map to.
enum Cp {
    Int(i64),
    Real(f64),
    Str(String),
    Enum(String),
    Ref(u64),
    List(Vec<Cp>),
    Typed(String, Vec<Cp>),
    Binary(String),
    Unset,
    Derived,
}

impl Bits for Cp {
    fn bits(&self, o: &mut Out) {
        match self {
            Cp::Int(i) => {
                o.tag("Int");
                i.bits(o);
            }
            Cp::Real(r) => {
                o.tag("Real");
                r.bits(o);
            }
            Cp::Str(t) => {
                o.tag("Str");
                o.tag(t);
            }
            Cp::Enum(t) => {
                o.tag("Enum");
                o.tag(t);
            }
            Cp::Ref(id) => {
                o.tag("Ref");
                id.bits(o);
            }
            Cp::List(v) => {
                o.tag("List");
                v.bits(o);
            }
            Cp::Typed(n, v) => {
                o.tag("Typed");
                o.tag(n);
                v.bits(o);
            }
            Cp::Binary(t) => {
                o.tag("Binary");
                o.tag(t);
            }
            Cp::Unset => o.tag("Unset"),
            Cp::Derived => o.tag("Derived"),
        }
    }
}

fn cx(p: &x::Param) -> Cp {
    use x::Param as P;
    match p {
        P::Int(i) => Cp::Int(*i),
        P::Real(r) => Cp::Real(*r),
        P::Str(t) => Cp::Str(t.clone()),
        P::Enum(t) => Cp::Enum(t.clone()),
        P::Ref(id) => Cp::Ref(*id),
        P::List(v) => Cp::List(v.iter().map(cx).collect()),
        // ours holds exactly one value; the pin's form is a list of them
        P::Typed { name, value } => Cp::Typed(name.clone(), vec![cx(value)]),
        P::Binary(t) => Cp::Binary(t.clone()),
        P::Unset => Cp::Unset,
        P::Derived => Cp::Derived,
    }
}

/// One instance's records: each its name and parameters.
type Records = Vec<(String, Vec<Cp>)>;

/// An exchange's canonical form.
struct Canon {
    header: Vec<Vec<String>>,
    /// Each instance: its id and its records (name, parameters).
    instances: Vec<(u64, Records)>,
    duplicates: Vec<u64>,
}

impl Bits for Canon {
    fn bits(&self, o: &mut Out) {
        for field in &self.header {
            field.iter().map(String::as_str).collect::<Vec<_>>().bits(o);
        }
        o.bits.push(Item::I(self.instances.len() as u64));
        for (id, records) in &self.instances {
            id.bits(o);
            records.len().bits(o);
            for (name, params) in records {
                o.tag(name);
                params.bits(o);
            }
        }
        self.duplicates.bits(o);
    }
}

fn canon_x(p: &x::Parsed) -> Canon {
    let ex = &p.exchange;
    let fd = ex.header.file_description().unwrap_or_default();
    let f = ex.header.file_name().unwrap_or_default();
    let one = |s: &String| vec![s.clone()];
    let ids: BTreeSet<u64> = ex.instances().map(|(id, _)| id).collect();
    let mut duplicates: Vec<u64> = p
        .warnings
        .iter()
        .filter_map(|w| match w {
            x::Warning::DuplicateId { id, .. } => Some(*id),
            _ => None,
        })
        .collect();
    duplicates.sort_unstable();
    Canon {
        header: vec![
            fd.description.clone(),
            one(&fd.implementation_level),
            one(&f.name),
            one(&f.time_stamp),
            f.author.clone(),
            f.organization.clone(),
            one(&f.preprocessor_version),
            one(&f.originating_system),
            one(&f.authorization),
            ex.header.schemas(),
        ],
        instances: ids
            .iter()
            .map(|id| {
                let e = ex.get(*id).unwrap();
                let records = e
                    .records()
                    .iter()
                    .map(|r| (r.name.clone(), r.params.iter().map(cx).collect()))
                    .collect();
                (*id, records)
            })
            .collect(),
        duplicates,
    }
}

/// scx's read, fingerprinted by its canonical form (a refusal as `Err` alone).
pub struct XRead(pub Result<x::Parsed, x::P21Error>);

impl Bits for XRead {
    fn bits(&self, o: &mut Out) {
        self.0.as_ref().map(canon_x).map_err(|_| ()).bits(o);
    }
}

fn fp_x(r: &Result<x::Parsed, x::P21Error>) -> Out {
    let mut o = Out::default();
    r.as_ref().map(canon_x).map_err(|_| ()).bits(&mut o);
    o
}

// ---- the edge cases ------------------------------------------------------------------------

/// A DATA section's body from pool `P`, read inside a minimal valid header.
#[derive(Clone, Debug)]
pub struct Text<const P: usize>(pub &'static str);

impl<const P: usize> Text<P> {
    pub fn file(&self) -> String {
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n\
             ENDSEC;\nDATA;\n{}\nENDSEC;\nEND-ISO-10303-21;\n",
            self.0
        )
    }
}

impl<const P: usize> Gen for Text<P> {
    fn pool(_: &mut SplitMix64) -> Vec<Self> {
        POOLS[P].iter().map(|t| Text(t)).collect()
    }
}

pub const AGREE: usize = 0;
pub const EMPTY_COMPLEX: usize = 1;
pub const TYPED_MANY: usize = 2;
pub const TYPED_NONE: usize = 3;
pub const ENUM_DASH: usize = 4;
pub const PAGE_LATIN: usize = 5;
pub const LOWER_HEX: usize = 6;

const POOLS: [&[&str]; 7] = [
    // AGREE: the grammar's edges on which the two readers agree
    &[
        "#1=(A(1));",
        r"#1=A(1.);",
        r"#1=A(1.e3);",
        r"#1=A(.5);",
        r"#1=A(1E3);",
        r"#1=A(+1);",
        r"#1=A(# 1);",
        r"#1=A('it''s');",
        r"#1=A('a\\b');",
        r"#1=A('\X2\00E9\X0\');",
        r"#1=A('\X4\0001F642\X0\');",
        r"#1=A('\X\E9');",
        r"#1=A('\S\a');",
        r#"#1=A("0F");"#,
        r"#1=A(1/*x*/,2);",
        r"#1=A(1);/* x",
        r"#1=a(1);",
        r"#1=!A(1);",
        r"#0=A(1);",
        r"#99999999999999999999=A(1);",
        r"#1=A(99999999999999999999);",
        r"#1=A(1.E400);",
        r"#1=A(1);#1=B(2);",
        r"#1=A(1)",
        r"#1=A(1,);",
        r"#1=A();",
        r"#1=A(((1,2),(3)));",
        r"#1=A($,*);",
        r"#1=CRTPNT('',(0.,0.,0.));",
    ],
    // EMPTY_COMPLEX
    &["#1=();", "#1=A(1);#2=();", "#1=(A(1));", "#1=(A(1)B(2));"],
    // TYPED_MANY
    &[
        "#1=A(B(1,2));",
        "#1=A(B(1,2,3));",
        "#1=A(B(1));",
        "#1=A(B((1,2)));",
        "#1=A((1,2));",
    ],
    // TYPED_NONE
    &[
        "#1=A(B());",
        "#1=A(1,B());",
        "#1=A(B(1));",
        "#1=A(());",
        "#1=A();",
    ],
    // ENUM_DASH
    &[
        "#1=A(.A-B.);",
        "#1=A(.X-1.);",
        "#1=A(.A_B.);",
        "#1=A(.T.,1.E-3);",
    ],
    // PAGE_LATIN
    &[
        r"#1=A('\PA\\S\a');",
        r"#1=A('x\PA\\S\ay');",
        r"#1=A('\S\a');",
        r"#1=A('\PA\abc');",
    ],
    // LOWER_HEX
    &[
        r#"#1=A("0f");"#,
        r#"#1=A("3ab");"#,
        r#"#1=A("0Ff");"#,
        r#"#1=A("0F");"#,
        r#"#1=A("0");"#,
        r#"#1=A("3AB");"#,
    ],
];

fn xread<const P: usize>((t,): (Text<P>,)) -> XRead {
    XRead(x::parse(&t.file()))
}

#[test]
fn p21_grammar() {
    preflight::<AGREE>();
    run("t_p21::p21_grammar", xread::<AGREE>, sread::<AGREE>);
}

macro_rules! defect_test {
    ($name:ident, $pool:ident) => {
        #[test]
        fn $name() {
            preflight::<$pool>();
            run_defect(
                concat!("t_p21::", stringify!($name)),
                &pin_defects::$name(),
                xread::<$pool>,
                sread::<$pool>,
            );
        }
    };
}

defect_test!(p21_empty_complex, EMPTY_COMPLEX);
defect_test!(p21_typed_many, TYPED_MANY);
defect_test!(p21_typed_none, TYPED_NONE);
defect_test!(p21_enum_dash, ENUM_DASH);
defect_test!(p21_page_latin, PAGE_LATIN);
defect_test!(p21_lower_hex, LOWER_HEX);

// ---- the pin's side: built by the recorder only (`cfg(scx_pin_recorder)`, 80 QK10, QK13) -----

// pin driver: begin
/// What the pin reads of one exchange: the fingerprints and values the comparison judges, each
/// by instance id where it is per instance.
struct PinFile {
    /// The canonical form (`canon_s`), fingerprinted and hashed ([`out_hash`]).
    canon: u64,
    /// Each instance's records, fingerprinted and hashed.
    instances: std::collections::BTreeMap<u64, u64>,
    /// Each unit instance's kind and factor.
    units: std::collections::BTreeMap<u64, Option<(String, f64)>>,
    /// Each unit or uncertainty context's length unit, angle unit and uncertainty.
    contexts: std::collections::BTreeMap<u64, (f64, f64, Option<f64>)>,
    /// The declared protocol and its warning.
    protocol: (String, Option<String>),
    /// Each geometry instance's Part 42 read as text, hashed.
    part42: std::collections::BTreeMap<u64, Result<u64, ()>>,
    /// The product structure as text, hashed.
    product: Result<u64, ()>,
}

/// The pin's read of a file, or its refusal's text.
type PinRead = Result<PinFile, String>;

#[cfg(scx_pin_recorder)]
mod pin_side {
    use super::*;
    use solidcore_record::step::p21 as s;
    use solidcore_record::step::{protocol, units};

    fn cs(p: &s::Param) -> Cp {
        use s::Param as P;
        match p {
            P::Int(i) => Cp::Int(*i),
            P::Real(r) => Cp::Real(*r),
            P::Str(t) => Cp::Str(t.clone()),
            P::Enum(t) => Cp::Enum(t.clone()),
            P::Ref(id) => Cp::Ref(*id),
            P::List(v) => Cp::List(v.iter().map(cs).collect()),
            P::Typed(n, v) => Cp::Typed(n.clone(), v.iter().map(cs).collect()),
            P::Binary(t) => Cp::Binary(t.clone()),
            P::Null => Cp::Unset,
            P::Derived => Cp::Derived,
        }
    }

    fn canon_s(p: &s::Exchange) -> Canon {
        let h = &p.header;
        let one = |s: &String| vec![s.clone()];
        let mut duplicates = p.duplicates.clone();
        duplicates.sort_unstable();
        Canon {
            header: vec![
                h.descriptions.clone(),
                one(&h.implementation_level),
                one(&h.file_name),
                one(&h.time_stamp),
                h.authors.clone(),
                h.organizations.clone(),
                one(&h.preprocessor_version),
                one(&h.originating_system),
                one(&h.authorization),
                p.schemas.clone(),
            ],
            instances: p
                .entities
                .iter()
                .map(|(id, e)| {
                    let records = e
                        .records
                        .iter()
                        .map(|r| (r.name.clone(), r.params.iter().map(cs).collect()))
                        .collect();
                    (*id, records)
                })
                .collect(),
            duplicates,
        }
    }

    fn part42_s(p: &s::Exchange, ids: &BTreeSet<u64>) -> Vec<(u64, Result<String, ()>)> {
        use solidcore_record::step::{read::Reader, units};
        let ctx = ids.iter().find(|id| {
            p.get(**id)
                .unwrap()
                .records
                .iter()
                .any(|r| r.name == "GLOBAL_UNIT_ASSIGNED_CONTEXT")
        });
        let u = ctx.map_or_else(Default::default, |id| units::context(p, *id).units);
        let mut r = Reader::new(p, u);
        ids.iter()
            .filter_map(|id| {
                let e = p.get(*id).unwrap();
                let got = match kind(&e.records[0].name)? {
                    Kind::Point => r.point(*id).map(|v| format!("{v:?}")),
                    Kind::Curve => r.curve(*id).map(|v| format!("{v:?}")),
                    Kind::Surface => r.surface(*id).map(|v| format!("{v:?}")),
                    Kind::Pcurve => r.pcurve(*id).map(|v| format!("{v:?}")),
                };
                Some((*id, got.map_err(|_| ())))
            })
            .collect()
    }

    /// The pin's grammar read of one file, fingerprinted as scx's is.
    pub fn read_text(text: &str) -> Out {
        let mut o = Out::default();
        s::parse(text)
            .as_ref()
            .map(canon_s)
            .map_err(|_| ())
            .bits(&mut o);
        o
    }

    /// Everything the corpus comparison asks of the pin on one file.
    pub fn pin_read(text: &str) -> PinRead {
        let p = s::parse(text).map_err(|e| e.to_string())?;
        let canon = canon_s(&p);
        let ids: BTreeSet<u64> = canon.instances.iter().map(|(id, _)| *id).collect();
        let instances = canon
            .instances
            .iter()
            .map(|(id, r)| (*id, out_hash(&fingerprint(&Rec(r)))))
            .collect();
        let mut unit_map = std::collections::BTreeMap::new();
        let mut contexts = std::collections::BTreeMap::new();
        for id in &ids {
            let e = p.get(*id).unwrap();
            if e.records.iter().any(|r| r.name.ends_with("_UNIT")) {
                let b = units::unit_factor(&p, *id);
                unit_map.insert(*id, b.map(|(k, f)| (format!("{k:?}"), f)));
            }
            if e.records.iter().any(|r| {
                r.name == "GLOBAL_UNIT_ASSIGNED_CONTEXT"
                    || r.name == "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"
            }) {
                let b = units::context(&p, *id);
                contexts.insert(*id, (b.units.len, b.units.ang, b.uncertainty));
            }
        }
        let declared = protocol::declared(&p.schemas);
        let part42 = part42_s(&p, &ids)
            .into_iter()
            .map(|(id, r)| (id, r.map(|t| pin_cache::hash(&t))))
            .collect();
        Ok(PinFile {
            canon: out_hash(&fingerprint(&canon)),
            instances,
            units: unit_map,
            contexts,
            protocol: (declared.protocol.to_string(), declared.warning),
            part42,
            product: solidcore_record::step::product::read(&p)
                // the pin names its node `Instance`; the fields are the same
                .map(|v| pin_cache::hash(&format!("{v:?}").replace("Instance {", "Node {")))
                .map_err(|_| ()),
        })
    }
}

const PIN_RECORD: &str = "p21_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_p21.rs"];

/// The record's row for a grammar text or a corpus file: its pool and a hash of its text.
fn row(kind: &str, text: &str) -> (String, u64) {
    let h = pin_cache::hash(text);
    (format!("{kind}/{h:016x}"), h)
}

/// A read's text, hashed as the record holds it.
fn hash_text(r: &Result<String, ()>) -> Result<u64, ()> {
    match r {
        Ok(t) => Ok(pin_cache::hash(t)),
        Err(()) => Err(()),
    }
}

/// A fingerprint's hash: FNV-1a over its items and text, so `==` of fingerprints is `==` of
/// hashes (up to a collision) without the record holding the fingerprint.
fn out_hash(o: &Out) -> u64 {
    let mut text = String::new();
    for b in &o.bits {
        match b {
            Item::F(x) => text.push_str(&format!("f{x:x} ")),
            Item::I(x) => text.push_str(&format!("i{x:x} ")),
        }
    }
    text.push('|');
    text.push_str(&o.text);
    pin_cache::hash(&text)
}

#[cfg(scx_pin_recorder)]
fn enc_out(e: &mut Enc, o: &Out) {
    e.u(o.bits.len() as u64);
    for b in &o.bits {
        match b {
            Item::F(x) => {
                e.w("f");
                e.u(*x);
            }
            Item::I(x) => {
                e.w("i");
                e.u(*x);
            }
        }
    }
    e.s(&o.text);
}

fn dec_out(d: &mut Dec<'_>) -> Result<Out, String> {
    let mut o = Out::default();
    for _ in 0..d.u()? {
        let w = d.w()?;
        let v = d.u()?;
        o.bits.push(match w.as_str() {
            "f" => Item::F(v),
            "i" => Item::I(v),
            w => return Err(format!("`{w}` is not f or i")),
        });
    }
    o.text = d.s()?;
    Ok(o)
}

#[cfg(scx_pin_recorder)]
fn enc_opt_f(e: &mut Enc, x: Option<f64>) {
    e.w(if x.is_some() { "some" } else { "none" });
    e.f(x.unwrap_or(0.0));
}

fn dec_opt_f(d: &mut Dec<'_>) -> Result<Option<f64>, String> {
    let some = d.w()? == "some";
    let x = d.f()?;
    Ok(some.then_some(x))
}

#[cfg(scx_pin_recorder)]
fn enc_text_result(e: &mut Enc, r: &Result<u64, ()>) {
    match r {
        Ok(h) => {
            e.w("ok");
            e.u(*h);
        }
        Err(()) => {
            e.w("err");
            e.u(0);
        }
    }
}

fn dec_text_result(d: &mut Dec<'_>) -> Result<Result<u64, ()>, String> {
    let ok = d.w()? == "ok";
    let h = d.u()?;
    Ok(if ok { Ok(h) } else { Err(()) })
}

#[cfg(scx_pin_recorder)]
fn enc_file(e: &mut Enc, r: &PinRead) {
    let f = match r {
        Err(t) => {
            e.w("refused");
            e.s(t);
            return;
        }
        Ok(f) => f,
    };
    e.w("read");
    e.u(f.canon);
    e.u(f.instances.len() as u64);
    for (id, h) in &f.instances {
        e.u(*id);
        e.u(*h);
    }
    e.u(f.units.len() as u64);
    for (id, u) in &f.units {
        e.u(*id);
        e.w(if u.is_some() { "some" } else { "none" });
        let (k, x) = u.clone().unwrap_or_default();
        e.s(&k);
        e.f(x);
    }
    e.u(f.contexts.len() as u64);
    for (id, (l, a, u)) in &f.contexts {
        e.u(*id);
        e.f(*l);
        e.f(*a);
        enc_opt_f(e, *u);
    }
    e.s(&f.protocol.0);
    e.w(if f.protocol.1.is_some() {
        "some"
    } else {
        "none"
    });
    e.s(f.protocol.1.as_deref().unwrap_or(""));
    e.u(f.part42.len() as u64);
    for (id, r) in &f.part42 {
        e.u(*id);
        enc_text_result(e, r);
    }
    enc_text_result(e, &f.product);
}

fn dec_file(d: &mut Dec<'_>) -> Result<PinRead, String> {
    if d.w()? == "refused" {
        return Ok(Err(d.s()?));
    }
    let canon = d.u()?;
    let mut instances = std::collections::BTreeMap::new();
    for _ in 0..d.u()? {
        let id = d.u()?;
        instances.insert(id, d.u()?);
    }
    let mut units = std::collections::BTreeMap::new();
    for _ in 0..d.u()? {
        let id = d.u()?;
        let some = d.w()? == "some";
        let (k, x) = (d.s()?, d.f()?);
        units.insert(id, some.then_some((k, x)));
    }
    let mut contexts = std::collections::BTreeMap::new();
    for _ in 0..d.u()? {
        let id = d.u()?;
        let (l, a) = (d.f()?, d.f()?);
        contexts.insert(id, (l, a, dec_opt_f(d)?));
    }
    let name = d.s()?;
    let some = d.w()? == "some";
    let warning = d.s()?;
    let protocol = (name, some.then_some(warning));
    let mut part42 = std::collections::BTreeMap::new();
    for _ in 0..d.u()? {
        let id = d.u()?;
        part42.insert(id, dec_text_result(d)?);
    }
    let product = dec_text_result(d)?;
    Ok(Ok(PinFile {
        canon,
        instances,
        units,
        contexts,
        protocol,
        part42,
        product,
    }))
}

/// Records the pin's reads: the grammar pools' texts and the corpus files (the recorder's `p21`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("p21", PIN_RECORD, &PIN_DRIVERS);
    let mut jobs: Vec<(String, String, String)> = Vec::new();
    for (i, pool) in POOLS.iter().enumerate() {
        for t in *pool {
            jobs.push((format!("grammar{i}"), Text::<0>(t).file(), String::new()));
        }
    }
    let mut files = fixtures();
    if let Some(dir) = std::env::var_os("SCX_P21_CORPUS") {
        let mut more = Vec::new();
        walk(Path::new(&dir), &mut more);
        more.sort();
        files.extend(more);
    }
    for path in &files {
        let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        jobs.push((
            "file".to_owned(),
            String::from_utf8_lossy(&bytes).into_owned(),
            name_of(path),
        ));
    }
    pin_cache::par(
        &jobs,
        || {},
        |(kind, text, _)| {
            let (name, h) = row(kind, text);
            if kind == "file" {
                pins.record(
                    &name,
                    h,
                    || pin_side::pin_read(text),
                    |r| {
                        let mut e = Enc::default();
                        enc_file(&mut e, r);
                        e.0
                    },
                );
            } else {
                pins.record(
                    &name,
                    h,
                    || pin_side::read_text(text),
                    |o| {
                        let mut e = Enc::default();
                        enc_out(&mut e, o);
                        e.0
                    },
                );
            }
        },
    );
    pins.finish();
}
// pin driver: end

/// The record, opened once per process.
fn pins() -> &'static Pins {
    static PINS: std::sync::OnceLock<Pins> = std::sync::OnceLock::new();
    PINS.get_or_init(|| Pins::open("p21", PIN_RECORD, &PIN_DRIVERS))
}

/// The pin's recorded grammar read of the file made of pool `P`'s text `t`, replayed as a
/// fingerprint.
struct SRead(Out);

impl Bits for SRead {
    fn bits(&self, o: &mut Out) {
        o.bits.extend(self.0.bits.iter().copied());
        o.text.push_str(&self.0.text);
    }
}

fn sread<const P: usize>((t,): (Text<P>,)) -> SRead {
    let text = t.file();
    let (name, h) = row(&format!("grammar{P}"), &text);
    SRead(pins().answer(&name, h, dec_out))
}

/// Reads every row of pool `P` now, so a missing one fails with its name and not as a mismatch.
fn preflight<const P: usize>() {
    for t in POOLS[P] {
        sread::<P>((Text(t),));
    }
}

// ---- the corpus ----------------------------------------------------------------------------

/// The STEP fixtures copied from the pin (`pin_cases`; the Discord-origin ones are left out).
fn fixtures() -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(crate::pin_cases::step_fixtures())
        .expect("the copied STEP fixtures")
        .map(|e| e.unwrap().path())
        .filter(|p| is_step(p))
        .collect();
    v.sort();
    v
}

fn is_step(p: &Path) -> bool {
    matches!(
        p.extension().and_then(|e| e.to_str()),
        Some("stp" | "step" | "STP" | "STEP")
    )
}

fn name_of(p: &Path) -> String {
    p.file_name().unwrap().to_string_lossy().into_owned()
}

/// One category's counts, printed as a harness line.
#[derive(Default)]
struct Tally {
    exact: usize,
    within: usize,
    bad: Vec<String>,
    unstable: Vec<String>,
}

impl Tally {
    fn take(&mut self, same: bool, close: bool, what: impl FnOnce() -> String) {
        if same {
            self.exact += 1;
        } else if close {
            self.within += 1;
        } else {
            self.bad.push(what());
        }
    }
    fn report(&self, name: &str) {
        println!(
            "difftest t_p21::corpus_{name}: {} inputs, {} exact, {} within tolerance, 0 pin defects, {} mismatches, {} nondeterministic",
            self.exact + self.within + self.bad.len(),
            self.exact,
            self.within,
            self.bad.len(),
            self.unstable.len()
        );
    }
}

#[derive(Default)]
struct Corpus {
    files: Tally,
    entities: Tally,
    units: Tally,
    contexts: Tally,
    protocols: Tally,
    part42: Tally,
    part42_refused: usize,
    products: Tally,
    /// Product structures scx reads with broken records left out and the pin's record reader
    /// refuses whole (PF7478).
    products_partial: usize,
    /// The pin's unit defects (research 74 §23): where the file leaves a unit out, or lists two,
    /// or states several uncertainties, scx says so and the pin reads mm / rad / the last one.
    pin_units: PinUnits,
}

/// How often the pin's reading of a context is a defect rather than a disagreement.
#[derive(Default)]
struct PinUnits {
    /// A unit the context names none of (scx `Unit::Missing`): the pin reads mm or radians.
    defaulted: usize,
    /// Two different units of one kind (scx `Unit::Conflicting`): the pin keeps the last.
    conflicting: usize,
    /// Several uncertainties (scx keeps the largest): the pin keeps the last.
    last_wins: usize,
    /// A product read scx refuses for want of a length unit, which the pin reads in mm.
    refused: usize,
    /// A length or plane angle whose size no record states, or a conversion of one (scx `None`):
    /// the pin reads factor 1, or the conversion's number ([`guessed`]). Also one in a form whose
    /// size the pin does not find.
    unknown_base: usize,
}

/// The exchange with a size for every unit whose size no record states: the one the pin takes it
/// for, 1 mm for a length and 1 rad for a plane angle. That is an `SI_UNIT` whose base is neither
/// METRE nor RADIAN, or neither an `SI_UNIT` nor a conversion (scx#292). A prefix STEP does not define
/// the pin takes for none. scx gives such a unit, and a conversion of one, no size (geometry alone
/// reads it as the pin does where the prefix is at fault); from this exchange it reads what the pin
/// does in all that is in the unit. An uncertainty in a unit that still does not
/// read names none here: the pin reads it in the context's length unit, and scx leaves it out.
///
/// Nor does the pin know the forms of scx#436: `SI_UNIT(*,.CENTI.,.METRE.)` is of factor 1 to it, a
/// simple `CONVERSION_BASED_UNIT` and one whose complex factor lists an empty record first are none,
/// and what a unit measures it knows by its type alone.
fn guessed(own: &x::Exchange) -> x::Exchange {
    let units = replaced(own, |_, e| {
        guessed_unit(e).or_else(|| unread_conversion(own, e))
    });
    let units = replaced(&units, |_, e| typed_context(own, e));
    let sized = replaced(&units, |_, e| guessed_uncertainty(&units, e));
    replaced(&sized, |id, e| last_of_guessed(own, &sized, id, e))
}

/// `ex` with each instance `new` gives another for.
fn replaced(
    ex: &x::Exchange,
    new: impl Fn(u64, &x::Instance) -> Option<x::Instance>,
) -> x::Exchange {
    let mut ex = ex.clone();
    for s in &mut ex.sections {
        let instances = (s.instances().iter())
            .map(|(id, e)| (*id, new(*id, e).unwrap_or_else(|| e.clone())))
            .collect();
        *s = x::DataSection::new(s.params.clone(), instances).0;
    }
    ex
}

/// Whether the type of unit `e` does not say what it measures, as that of a simple `SI_UNIT`.
fn untyped(e: &x::Instance) -> bool {
    let plain = ["NAMED_UNIT", "SI_UNIT", "CONVERSION_BASED_UNIT"];
    e.records().iter().all(|r| plain.contains(&r.name.as_str()))
}

/// The conversion `e` with no factor, where the pin finds none: it takes the second value of the
/// `CONVERSION_BASED_UNIT` for it, and the first two of the factor's first record for its value and
/// unit. `None` for anything else.
fn unread_conversion(ex: &x::Exchange, e: &x::Instance) -> Option<x::Instance> {
    let read = |p: &[x::Param]| {
        let m = ex.get(p.get(1)?.as_ref_id()?)?.params();
        m.first()?.as_f64()?;
        m.get(1)?.as_ref_id()
    };
    if e.has("SI_UNIT") || read(e.record("CONVERSION_BASED_UNIT")?).is_some() {
        return None;
    }
    let mut records = e.records().to_vec();
    for r in &mut records {
        if r.name == "CONVERSION_BASED_UNIT" {
            r.params = vec![x::Param::Unset; 2];
        }
    }
    Some(x::Instance::Complex(records))
}

/// The context `e` without the units whose type does not say what they measure, and without the
/// uncertainties in one. `None` where it lists none.
fn typed_context(ex: &x::Exchange, e: &x::Instance) -> Option<x::Instance> {
    let other = |id: Option<u64>| id.and_then(|id| ex.get(id)).is_some_and(untyped);
    let mut records = e.records().to_vec();
    let mut left_out = false;
    for r in &mut records {
        let unit = |p: &x::Param| match r.name.as_str() {
            "GLOBAL_UNIT_ASSIGNED_CONTEXT" => p.as_ref_id(),
            _ => ex.get(p.as_ref_id()?)?.params().get(1)?.as_ref_id(),
        };
        if !matches!(
            r.name.as_str(),
            "GLOBAL_UNIT_ASSIGNED_CONTEXT" | "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"
        ) {
            continue;
        }
        let Some(listed) = r.params.first().and_then(x::Param::as_list) else {
            continue;
        };
        let kept: Vec<_> = listed.iter().filter(|p| !other(unit(p))).cloned().collect();
        left_out |= kept.len() < listed.len();
        r.params = vec![x::Param::List(kept)];
    }
    left_out.then_some(x::Instance::Complex(records))
}

/// The uncertainty `e` with no unit named, where the one it names has no size in `ex`; `None` for
/// anything else.
fn guessed_uncertainty(ex: &x::Exchange, e: &x::Instance) -> Option<x::Instance> {
    let x::Instance::Simple(r) = e else {
        return None;
    };
    if r.name != "UNCERTAINTY_MEASURE_WITH_UNIT" {
        return None;
    }
    let unit = r.params.get(1)?.as_ref_id()?;
    if x::units::unit_factor(ex, unit).is_some() {
        return None;
    }
    let mut r = r.clone();
    r.params[1] = x::Param::Unset;
    Some(x::Instance::Simple(r))
}

/// The context `e`, `#id`, where a guess in `sized` makes two different units of a kind of what
/// `own`, the file, names one of: with the last of them alone, the one the pin keeps, so that what
/// is read in it is compared. Two different units the file states stay. `None` for anything else.
fn last_of_guessed(
    own: &x::Exchange,
    sized: &x::Exchange,
    id: u64,
    e: &x::Instance,
) -> Option<x::Instance> {
    use x::units::{Unit, UnitKind, context, unit_factor};
    let listed = e
        .record("GLOBAL_UNIT_ASSIGNED_CONTEXT")?
        .first()?
        .as_list()?;
    let (file, read) = (context(own, id), context(sized, id));
    let made = |file, read| file != Unit::Conflicting && read == Unit::Conflicting;
    let kind = |p: &x::Param| Some(unit_factor(sized, p.as_ref_id()?)?.0);
    let mut kept = listed.to_vec();
    for (of, made) in [
        (UnitKind::Length, made(file.length, read.length)),
        (UnitKind::Angle, made(file.angle, read.angle)),
    ] {
        if made && let Some(last) = kept.iter().rfind(|p| kind(p) == Some(of)).cloned() {
            kept.retain(|p| kind(p) != Some(of) || *p == last);
        }
    }
    if kept.len() == listed.len() {
        return None;
    }
    let mut records = e.records().to_vec();
    for r in &mut records {
        if r.name == "GLOBAL_UNIT_ASSIGNED_CONTEXT" {
            r.params = vec![x::Param::List(kept.clone())];
        }
    }
    Some(x::Instance::Complex(records))
}

/// The unit `e` of no stated size with the pin's; `None` for anything else.
fn guessed_unit(e: &x::Instance) -> Option<x::Instance> {
    let unit = |r: &x::Record| r.name.ends_with("_UNIT") && !r.name.ends_with("_WITH_UNIT");
    let si = e.record("SI_UNIT");
    let base = si.and_then(|p| p.get(1)?.as_enum());
    let known = matches!(base, Some("METRE" | "RADIAN"));
    let prefix = si.and_then(<[x::Param]>::first);
    let stated = match prefix {
        Some(p) => known && (*p == x::Param::Unset || p.as_enum().is_some_and(is_si_prefix)),
        None => e.has("CONVERSION_BASED_UNIT"),
    };
    if stated || !e.records().iter().any(unit) {
        return None;
    }
    let name = |n: &str| x::Param::Enum(n.into());
    // The base that a simple instance names after its dimensions, where the pin does not look.
    let own = x::units::declared(e, "SI_UNIT").and_then(|p| p.get(1)?.as_enum());
    let angle = e.has("PLANE_ANGLE_UNIT") || own == Some("RADIAN");
    let one = match base {
        Some(base) if known => vec![x::Param::Unset, name(base)],
        _ if angle && !e.has("LENGTH_UNIT") => {
            vec![x::Param::Unset, name("RADIAN")]
        }
        _ => vec![name("MILLI"), name("METRE")],
    };
    let mut records = e.records().to_vec();
    records.retain(|r| r.name != "SI_UNIT");
    records.push(x::Record::new("SI_UNIT", one));
    Some(x::Instance::Complex(records))
}

/// Whether ISO 10303-41's `si_prefix` has `name`.
fn is_si_prefix(name: &str) -> bool {
    [
        "EXA", "PETA", "TERA", "GIGA", "MEGA", "KILO", "HECTO", "DECA", "DECI", "CENTI", "MILLI",
        "MICRO", "NANO", "PICO", "FEMTO", "ATTO",
    ]
    .contains(&name)
}

/// The unit the pin reads where scx reads `u`: the file's, or the pin's default (millimetres,
/// radians: `default`, written out here at the comparison) where the file names none, counted
/// as the pin's defect. `None` for two different units, which has no pin value to compare (the
/// pin keeps the last), also counted.
fn pin_unit(u: x::units::Unit, default: f64, n: &mut PinUnits) -> Option<f64> {
    match u {
        x::units::Unit::Named(f) => Some(f),
        x::units::Unit::Missing => {
            n.defaulted += 1;
            Some(default)
        }
        x::units::Unit::Conflicting => {
            n.conflicting += 1;
            None
        }
    }
}

/// The pin's reading of the context scx reads as `c` (its units, its uncertainty), with
/// `None` for a part that is the pin's defect and cannot be compared.
struct PinView {
    len: Option<f64>,
    ang: Option<f64>,
    /// Outer `None`: not compared (several uncertainties, or no length unit to read them in).
    uncertainty: Option<Option<f64>>,
}

fn pin_view(c: &x::units::Context, n: &mut PinUnits) -> PinView {
    let d = x::units::Units::default();
    let len = pin_unit(c.length, d.len, n);
    let ang = pin_unit(c.angle, d.ang, n);
    let uncertainty = len.and_then(|l| {
        let u = c.uncertainty(l);
        if u.several {
            n.last_wins += 1;
            None
        } else {
            Some(u.largest)
        }
    });
    PinView {
        len,
        ang,
        uncertainty,
    }
}

fn same_f(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
}

fn close(a: f64, b: f64) -> bool {
    crate::harness::Tol::DEFAULT.floats_agree(a, b)
}

fn fingerprint(b: &impl Bits) -> Out {
    let mut o = Out::default();
    b.bits(&mut o);
    o
}

/// Every Part 42 read of the exchange, by kind of entity, as text (a refusal as `Err`).
fn part42_x(ex: &x::Exchange, ids: &BTreeSet<u64>) -> Vec<(u64, String, Result<String, ()>)> {
    let ctx = ids
        .iter()
        .find(|id| ex.get(**id).unwrap().has("GLOBAL_UNIT_ASSIGNED_CONTEXT"));
    // The pin reads a missing unit as its default and the last of two different ones; the same is
    // written out here, so both readers read the geometry in the same units.
    let d = x::units::Units::default();
    let units = ctx.map_or(d, |id| {
        let c = x::units::context(ex, *id);
        let last = |kind| {
            let listed = ex.get(*id)?.record("GLOBAL_UNIT_ASSIGNED_CONTEXT")?;
            (listed.first()?.as_list()?.iter())
                .filter_map(|u| x::units::unit_factor(ex, u.as_ref_id()?))
                .rfind(|(k, _)| *k == kind)
                .map(|(_, f)| f)
        };
        let size = |u: x::units::Unit, kind, d| u.named().or_else(|| last(kind)).unwrap_or(d);
        x::units::Units {
            len: size(c.length, x::units::UnitKind::Length, d.len),
            ang: size(c.angle, x::units::UnitKind::Angle, d.ang),
        }
    });
    let mut r = x::part42::read::Reader::new(ex, units);
    ids.iter()
        .filter_map(|id| {
            let n = ex.get(*id).unwrap().name().to_owned();
            let got = match kind(&n)? {
                Kind::Point => r.point(*id).map(|v| format!("{v:?}")),
                Kind::Curve => r.curve(*id).map(|v| format!("{v:?}")),
                Kind::Surface => r.surface(*id).map(|v| format!("{v:?}")),
                Kind::Pcurve => r.pcurve(*id).map(|v| format!("{v:?}")),
            };
            Some((*id, n, got.map_err(|_| ())))
        })
        .collect()
}

enum Kind {
    Point,
    Curve,
    Surface,
    Pcurve,
}

fn kind(n: &str) -> Option<Kind> {
    if n == "CARTESIAN_POINT" {
        Some(Kind::Point)
    } else if n == "PCURVE" {
        Some(Kind::Pcurve)
    } else if n.contains("SURFACE") && !n.contains("CURVE") || n == "PLANE" {
        Some(Kind::Surface)
    } else if [
        "LINE",
        "CIRCLE",
        "ELLIPSE",
        "PARABOLA",
        "HYPERBOLA",
        "POLYLINE",
    ]
    .contains(&n)
        || n.contains("CURVE")
    {
        Some(Kind::Curve)
    } else {
        None
    }
}

/// scx's product read against the pin's record reader.
enum ProductRead {
    /// Refused for want of a length unit, which the pin reads in millimetres.
    NoUnit,
    /// Any other refusal.
    Refused,
    /// Read with broken records left out and named (PF7478).
    Partial,
    /// The structure as text in the pin's shape, each representation's context written as the
    /// pin reads it (a missing unit as the pin's default); `comparable` is false where the
    /// pin's reading of a context is its defect with no value to compare (conflicting units,
    /// several uncertainties).
    Whole { text: String, comparable: bool },
}

fn product_x(
    read: &Result<x::product::ProductStructure, x::P21Error>,
    n: &mut PinUnits,
) -> ProductRead {
    let ps = match read {
        Ok(ps) => ps,
        Err(e) if format!("{e:?}").contains("Units(") => return ProductRead::NoUnit,
        Err(_) => return ProductRead::Refused,
    };
    if !ps.left_out.is_empty() {
        return ProductRead::Partial;
    }
    // scx's own last four fields, which the pin's structure has not: only those at the end, as a
    // product may have any name.
    let text = format!("{ps:?}");
    let own = format!(
        ", placing: {:?}, construction: {:?}, unlocated: {:?}, left_out: [] }}",
        ps.placing, ps.construction, ps.unlocated
    );
    let mut text = match text.strip_suffix(&own) {
        Some(shared) => format!("{shared} }}"),
        None => panic!("ProductStructure no longer ends in `placing` to `left_out`"),
    };
    // So is a link's last field, whether it is one of construction geometry. All links are taken
    // as one text, which no name in the file can be.
    let shared = |l: &x::product::Link| {
        let (text, own) = (
            format!("{l:?}"),
            format!(", construction: {} }}", l.construction),
        );
        match text.strip_suffix(&own) {
            Some(shared) => format!("{shared} }}"),
            None => panic!("Link no longer ends in `construction`"),
        }
    };
    let links: Vec<String> = ps.links.iter().map(shared).collect();
    text = text.replace(
        &format!("links: {:?}", ps.links),
        &format!("links: [{}]", links.join(", ")),
    );
    // Every definition has its formation and product here, the pin's plain fields. The formation's id
    // (the revision, PF6089) and its description (scx#420) are scx's own fields: the pin's definition
    // has neither, so they are left out of the text compared.
    for d in &ps.definitions {
        let (Some(formation), Some(product)) = (d.formation, d.product) else {
            return ProductRead::Partial;
        };
        text = text.replace(
            &format!(
                "formation: Some({formation}), revision: {:?}, formation_description: {:?}, \
                 product: Some({product}), ",
                d.revision, d.formation_description
            ),
            &format!("formation: {formation}, product: {product}, "),
        );
    }
    // Nor has the pin's occurrence what a higher usage names and the quantity (scx#560).
    for o in &ps.occurrences {
        let designator = format!("reference_designator: {:?}, ", o.reference_designator);
        let own = format!("higher: {:?}, quantity: {:?}, ", o.higher, o.quantity);
        text = text.replace(&format!("{designator}{own}"), &designator);
    }
    let mut comparable = true;
    for r in &ps.representations {
        let v = pin_view(&r.units, n);
        let (Some(len), Some(ang), Some(unc)) = (v.len, v.ang, v.uncertainty) else {
            comparable = false;
            continue;
        };
        let pin_form = format!(
            "Context {{ units: Units {{ len: {len:?}, ang: {ang:?} }}, uncertainty: {unc:?} }}"
        );
        text = text.replace(&format!("{:?}", r.units), &pin_form);
    }
    ProductRead::Whole { text, comparable }
}

fn compare_file(name: &str, text: &str, c: &mut Corpus) {
    let (row_name, h) = row("file", text);
    compare_read(name, text, pins().answer(&row_name, h, dec_file), c);
}

/// scx's read of `text` against the pin's, `os`.
fn compare_read(name: &str, text: &str, os: PinRead, c: &mut Corpus) {
    let ox = x::parse(text);
    let ox2 = x::parse(text);
    if fp_x(&ox) != fp_x(&ox2) {
        c.files.unstable.push(name.to_owned());
    }
    let (o, p) = match (ox, os) {
        (Ok(o), Ok(p)) => (o, p),
        (Err(_), Err(_)) => return c.files.take(true, true, String::new),
        (o, p) => {
            return c.files.take(false, false, || {
                format!(
                    "{name}: scx {:?}, pin {:?}",
                    o.err().map(|e| e.one_line().to_string()),
                    p.err()
                )
            });
        }
    };
    let cx_ = canon_x(&o);
    let fx = fingerprint(&cx_);
    c.files.take(out_hash(&fx) == p.canon, false, || {
        format!("{name}: the header, schemas or duplicates differ")
    });
    // each instance on its own, so one difference names its id
    let ids: BTreeSet<u64> = cx_.instances.iter().map(|(id, _)| *id).collect();
    let sids: BTreeSet<u64> = p.instances.keys().copied().collect();
    for id in ids.symmetric_difference(&sids) {
        c.entities
            .bad
            .push(format!("{name}: #{id} is read by one reader only"));
    }
    for (id, a) in &cx_.instances {
        let Some(b) = p.instances.get(id) else {
            continue;
        };
        let a = fingerprint(&Rec(a));
        c.entities.take(out_hash(&a) == *b, false, || {
            format!("{name}: #{id}: scx {a:?}\n  pin hash {b:x}")
        });
    }
    // All that is read in a unit is compared with the size the pin guesses where none is stated.
    let own = &o.exchange;
    let ex = &guessed(own);
    for id in &ids {
        let e = ex.get(*id).unwrap();
        if own
            .get(*id)
            .unwrap()
            .records()
            .iter()
            .any(|r| r.name.ends_with("_UNIT"))
        {
            let read = x::units::unit_factor(own, *id);
            let a = x::units::unit_factor(ex, *id);
            let kb: Option<(String, f64)> = p.units.get(id).cloned().flatten();
            // The pin knows what a unit measures by its type alone.
            let other = untyped(own.get(*id).unwrap());
            let kind = |k| {
                if other {
                    "Other".into()
                } else {
                    format!("{k:?}")
                }
            };
            let ka = a.map(|(k, f)| (kind(k), f));
            let (same, near) = match (&ka, &kb) {
                (Some((k1, f1)), Some((k2, f2))) => {
                    (k1 == k2 && same_f(*f1, *f2), k1 == k2 && close(*f1, *f2))
                }
                (None, None) => (true, true),
                _ => (false, false),
            };
            // scx refuses the unit, or reads another size: the pin's defect where the pin reads the
            // guess, else a mismatch.
            let guess = read != a;
            c.pin_units.unknown_base += usize::from(guess && (same || near));
            c.units.take(same, near, || {
                format!("{name}: unit #{id}: scx {ka:?} pin {kb:?}")
            });
        }
        if e.has("GLOBAL_UNIT_ASSIGNED_CONTEXT") || e.has("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
            let a = x::units::context(ex, *id);
            let b = p.contexts.get(id).copied();
            let v = pin_view(&a, &mut c.pin_units);
            let eq = |f: fn(f64, f64) -> bool| {
                let Some((blen, bang, bunc)) = b else {
                    return false;
                };
                // A part that is the pin's defect is not compared; a missing unit is compared
                // with the pin's default.
                v.len.is_none_or(|l| f(l, blen))
                    && v.ang.is_none_or(|g| f(g, bang))
                    && v.uncertainty.is_none_or(|u| match (u, bunc) {
                        (Some(u), Some(w)) => f(u, w),
                        (None, None) => true,
                        _ => false,
                    })
            };
            c.contexts.take(eq(same_f), eq(close), || {
                format!("{name}: context #{id}: scx {a:?} pin {b:?}")
            });
        }
    }
    let a = x::protocol::of_exchange(ex);
    let b = &p.protocol;
    c.protocols.take(
        a.protocol.to_string() == b.0 && a.doubt.as_ref().map(ToString::to_string) == b.1,
        false,
        || format!("{name}: protocol: scx {a:?} pin {b:?}"),
    );
    let gx = part42_x(ex, &ids);
    if gx != part42_x(ex, &ids) {
        c.part42.unstable.push(name.to_owned());
    }
    for (id, n, a) in &gx {
        let Some(b) = p.part42.get(id) else {
            c.part42
                .bad
                .push(format!("{name}: #{id} {n}: the pin reads no such geometry"));
            continue;
        };
        let ha = hash_text(a);
        match (a, b) {
            (Err(()), Err(())) => c.part42_refused += 1,
            _ => c.part42.take(ha == *b, false, || {
                let cut =
                    |r: &Result<String, ()>| format!("{r:?}").chars().take(400).collect::<String>();
                format!("{name}: #{id} {n}: scx {}\n  pin hash {b:?}", cut(a))
            }),
        }
    }
    // The contexts' own tally counts the pin's unit defects; these reads are not counted again.
    let read = x::product::read(ex);
    // The whole structure, what was left out and in which order among it.
    if format!("{read:?}") != format!("{:?}", x::product::read(ex)) {
        c.products.unstable.push(name.to_owned());
    }
    let b = &p.product;
    let a = match product_x(&read, &mut PinUnits::default()) {
        // Its defect.
        ProductRead::NoUnit if b.is_ok() => {
            c.pin_units.refused += 1;
            return;
        }
        // Meant to differ: it says nothing of what scx kept, which scx-step's own tests do.
        ProductRead::Partial if b.is_err() => {
            c.products_partial += 1;
            return;
        }
        ProductRead::Whole {
            comparable: false, ..
        } => return,
        ProductRead::Whole { text, .. } => Ok(text),
        ProductRead::NoUnit | ProductRead::Refused | ProductRead::Partial => Err(()),
    };
    let ha = hash_text(&a);
    c.products.take(ha == *b, false, || {
        let cut = |r: &Result<String, ()>| format!("{r:?}").chars().take(400).collect::<String>();
        format!("{name}: product: scx {}\n  pin hash {b:?}", cut(&a))
    });
}

/// One instance's records, fingerprinted.
struct Rec<'a>(&'a [(String, Vec<Cp>)]);

impl Bits for Rec<'_> {
    fn bits(&self, o: &mut Out) {
        self.0.len().bits(o);
        for (name, params) in self.0 {
            o.tag(name);
            params.bits(o);
        }
    }
}

/// Every STEP file under `dir`, at any depth.
fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    let entries =
        std::fs::read_dir(dir).unwrap_or_else(|e| panic!("SCX_P21_CORPUS: {}: {e}", dir.display()));
    for e in entries {
        let p = e.unwrap().path();
        if p.is_dir() {
            walk(&p, out);
        } else if is_step(&p) {
            out.push(p);
        }
    }
}

/// A small part whose length unit is `#3`, an inch of 25.4 `#1`, and whose angle unit is `#6`, a
/// degree of `#4`; `#8` is its uncertainty.
fn small_part(length: &str, angle: &str, listed: &str, uncertainty_in: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n\
         ENDSEC;\nDATA;\n\
         #1=(LENGTH_UNIT()NAMED_UNIT(*){length});\n\
         #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
         #3=(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(*));\n\
         #4=(NAMED_UNIT(*)PLANE_ANGLE_UNIT(){angle});\n\
         #5=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925),#4);\n\
         #6=(CONVERSION_BASED_UNIT('DEGREE',#5)NAMED_UNIT(*)PLANE_ANGLE_UNIT());\n\
         #7=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
         #8=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.5),{uncertainty_in},'','');\n\
         #9=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT(({listed}))REPRESENTATION_CONTEXT('',''));\n\
         #10=CARTESIAN_POINT('',(1.,2.,3.));\n#11=DIRECTION('',(0.,0.,1.));\n\
         #12=DIRECTION('',(1.,0.,0.));\n#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);\n\
         #14=CIRCLE('',#13,2.);\n#15=CONICAL_SURFACE('',#13,2.,30.);\n\
         #20=APPLICATION_CONTEXT('');\n#21=PRODUCT_CONTEXT('',#20,'mechanical');\n\
         #22=PRODUCT('part','part','',(#21));\n#23=PRODUCT_DEFINITION_FORMATION('','',#22);\n\
         #24=PRODUCT_DEFINITION_CONTEXT('part definition',#20,'design');\n\
         #25=PRODUCT_DEFINITION('','',#23,#24);\n#26=PRODUCT_DEFINITION_SHAPE('','',#25);\n\
         #27=SHAPE_REPRESENTATION('',(#13),#9);\n\
         #28=SHAPE_DEFINITION_REPRESENTATION(#26,#27);\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// What the pin reads of `text`, written out as its corpus record has no such file. It takes a unit
/// of no stated size for 1 mm or 1 rad and an undefined SI prefix for none, so all that is read in
/// one it reads as scx reads `stated`, the same part with that size stated; `context` is `#9`'s length unit, angle unit and
/// uncertainty, given as numbers.
fn pin_of(text: &str, stated: &str, context: (f64, f64, Option<f64>)) -> PinFile {
    let canon = canon_x(&x::parse(text).unwrap());
    let ex = x::parse(stated).unwrap().exchange;
    let ids: BTreeSet<u64> = canon.instances.iter().map(|(id, _)| *id).collect();
    let protocol = x::protocol::of_exchange(&ex);
    let units = |id: &u64| {
        let e = ex.get(*id).unwrap();
        let unit = e.records().iter().any(|r| r.name.ends_with("_UNIT"));
        unit.then(|| {
            let f = x::units::unit_factor(&ex, *id);
            (*id, f.map(|(k, f)| (format!("{k:?}"), f)))
        })
    };
    PinFile {
        canon: out_hash(&fingerprint(&canon)),
        instances: (canon.instances.iter())
            .map(|(id, r)| (*id, out_hash(&fingerprint(&Rec(r)))))
            .collect(),
        units: ids.iter().filter_map(units).collect(),
        contexts: [(9, context)].into(),
        protocol: (
            protocol.protocol.to_string(),
            protocol.doubt.as_ref().map(ToString::to_string),
        ),
        part42: (part42_x(&ex, &ids).iter())
            .map(|(id, _, r)| (*id, hash_text(r)))
            .collect(),
        product: match product_x(&x::product::read(&ex), &mut PinUnits::default()) {
            ProductRead::Whole { text, .. } => hash_text(&Ok(text)),
            _ => panic!("the stated part's product is whole"),
        },
    }
}

const MM: &str = "SI_UNIT(.MILLI.,.METRE.)";
const RAD: &str = "SI_UNIT($,.RADIAN.)";
const BOGUS: &str = "SI_UNIT(.BOGUS.,.METRE.)";

/// Every mismatch the comparison finds, by category.
fn mismatches(c: &Corpus) -> Vec<String> {
    [
        &c.files,
        &c.entities,
        &c.units,
        &c.contexts,
        &c.protocols,
        &c.part42,
        &c.products,
    ]
    .iter()
    .flat_map(|t| t.bad.iter().chain(&t.unstable).cloned())
    .collect()
}

/// scx#292: scx refuses a unit of no stated size, and one converted from it, where the pin reads
/// factor 1 and the conversion's number. That is the pin's defect, not a mismatch, in all that is
/// read in the unit.
#[test]
fn p21_units_of_no_stated_size() {
    let deg = 0.0174532925;
    let (wibble, turn) = ("WIBBLE_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.TURN.)");
    let bogus = "SI_UNIT(.BOGUS.,.RADIAN.)";
    let mut bad = Vec::new();
    // The sizes of `#1` and `#4`, the units listed, the uncertainty's unit; the pin's context.
    for (length, angle, listed, unc, context) in [
        // Stated: nothing to excuse.
        (MM, RAD, "#3,#6", "#3", (25.4, deg, Some(12.7))),
        // The unit itself, and a conversion of it.
        (wibble, RAD, "#1,#6", "#1", (1.0, deg, Some(0.5))),
        (wibble, RAD, "#3,#6", "#3", (25.4, deg, Some(12.7))),
        (turn, RAD, "#3,#6", "#3", (25.4, deg, Some(12.7))),
        (MM, wibble, "#3,#4", "#3", (25.4, 1.0, Some(12.7))),
        (MM, wibble, "#3,#6", "#3", (25.4, deg, Some(12.7))),
        (MM, turn, "#3,#6", "#3", (25.4, deg, Some(12.7))),
        // A prefix STEP does not define.
        (BOGUS, RAD, "#1,#6", "#1", (1000.0, deg, Some(500.0))),
        (BOGUS, RAD, "#3,#6", "#3", (25400.0, deg, Some(12700.0))),
        (MM, bogus, "#3,#4", "#3", (25.4, 1.0, Some(12.7))),
        (MM, bogus, "#3,#6", "#3", (25.4, deg, Some(12.7))),
        // Only the uncertainty's.
        (wibble, RAD, "#7,#6", "#3", (1000.0, deg, Some(12.7))),
        // The uncertainty's is not in the file: the pin reads it in the context's.
        (MM, RAD, "#3,#6", "#99", (25.4, deg, Some(12.7))),
        // Beside one that reads: the pin keeps the last.
        (wibble, RAD, "#7,#3,#6", "#7", (25.4, deg, Some(500.0))),
        (wibble, RAD, "#3,#7,#6", "#7", (1000.0, deg, Some(500.0))),
        (turn, RAD, "#7,#1,#6", "#7", (1.0, deg, Some(500.0))),
        (wibble, RAD, "#1,#3,#6", "#3", (25.4, deg, Some(12.7))),
        (MM, turn, "#3,#6,#4", "#3", (25.4, 1.0, Some(12.7))),
    ] {
        let text = small_part(length, angle, listed, unc);
        // The unit that the pin reads the geometry in, alone.
        let last = (listed.replace("#7,#3", "#3").replace("#3,#7", "#7"))
            .replace("#7,#1", "#1")
            .replace("#1,#3", "#3")
            .replace("#6,#4", "#4");
        let size = if length == BOGUS {
            "SI_UNIT($,.METRE.)"
        } else {
            MM
        };
        let stated = small_part(size, RAD, &last, if unc == "#99" { "$" } else { unc });
        let name = format!("{length} {angle} {listed} {unc}");
        let pin = || pin_of(&text, &stated, context);
        let mut c = Corpus::default();
        compare_read(&name, &text, Ok(pin()), &mut c);
        bad.extend(mismatches(&c));
        // `#1` and `#3`, or `#4` and `#6`.
        let guesses = if (length, angle) == (MM, RAD) { 0 } else { 2 };
        assert_eq!(c.pin_units.unknown_base, guesses, "{name}");
        // The guess is compared, not excused: another value is a mismatch and not counted as the
        // pin's defect.
        for (id, guess) in [(3, length != MM), (6, angle != RAD)] {
            let mut other = pin();
            other.units.get_mut(&id).unwrap().as_mut().unwrap().1 *= 2.0;
            let mut c = Corpus::default();
            compare_read(&name, &text, Ok(other), &mut c);
            assert_eq!(c.units.bad.len(), 1, "{name}: twice the size of #{id}");
            let left = guesses - usize::from(guess);
            assert_eq!(c.pin_units.unknown_base, left, "{name}: twice #{id}");
        }
        // Nor is what is read in it: the context's length, angle and uncertainty, the product.
        let (len, ang, unc) = context;
        for wrong in [
            (2.0 * len, ang, unc),
            (len, 2.0 * ang, unc),
            (len, ang, unc.map(|u| 2.0 * u)),
        ] {
            let mut other = pin();
            other.contexts = [(9, wrong)].into();
            let mut c = Corpus::default();
            compare_read(&name, &text, Ok(other), &mut c);
            assert_eq!(c.contexts.bad.len(), 1, "{name}: {wrong:?}");
        }
        let mut other = pin();
        other.product = hash_text(&Err(()));
        let mut c = Corpus::default();
        compare_read(&name, &text, Ok(other), &mut c);
        assert_eq!(c.products.bad.len(), 1, "{name}: no product");
    }
    assert!(
        bad.is_empty(),
        "{} mismatches:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

/// scx#436: the forms of a unit that the pin takes for another size, for none, or for a unit of
/// another kind are its defect, and what is read in one is compared as the pin reads it.
#[test]
fn p21_units_in_forms_the_pin_does_not_know() {
    const CM: &str = "SI_UNIT(.CENTI.,.METRE.)";
    let deg = 0.0174532925;
    let typed_cm = format!("#1=(LENGTH_UNIT()NAMED_UNIT(*){CM});");
    let typed_rad = format!("#4=(NAMED_UNIT(*)PLANE_ANGLE_UNIT(){RAD});");
    let factor = "#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);";
    let inch = "#3=(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(*));";
    let kind = |k: &str, f| Some((k.to_owned(), f));
    let mut bad = Vec::new();
    // What is written in the place of what; the units listed, the uncertainty's; the pin's `#1`,
    // `#3` and `#4`, its context; how many units it reads otherwise than scx.
    for (old, new, listed, unc, units, context, defects) in [
        // The inch of so many simple centimetres is of so many millimetres to the pin.
        (
            typed_cm.as_str(),
            "#1=SI_UNIT(*,.CENTI.,.METRE.);",
            "#3,#6",
            "#3",
            [kind("Other", 1.0), kind("Length", 25.4), kind("Angle", 1.0)],
            (25.4, deg, Some(12.7)),
            2,
        ),
        // The simple radian is of factor 1 to both, and no angle to the pin.
        (
            typed_rad.as_str(),
            "#4=SI_UNIT(*,$,.RADIAN.);",
            "#3,#6",
            "#3",
            [
                kind("Length", 10.0),
                kind("Length", 254.0),
                kind("Other", 1.0),
            ],
            (254.0, deg, Some(127.0)),
            0,
        ),
        // The context's own unit: the pin finds no length unit and takes the millimetre, and no
        // distance in the uncertainty.
        (
            typed_cm.as_str(),
            "#1=SI_UNIT(*,.CENTI.,.METRE.);",
            "#1,#6",
            "#1",
            [kind("Other", 1.0), kind("Length", 25.4), kind("Angle", 1.0)],
            (1.0, deg, None),
            2,
        ),
        // A simple conversion, and one with a complex factor: none to the pin.
        (
            inch,
            "#3=CONVERSION_BASED_UNIT(*,'INCH',#2);",
            "#7,#6",
            "#7",
            [kind("Length", 10.0), None, kind("Angle", 1.0)],
            (1000.0, deg, Some(500.0)),
            1,
        ),
        (
            factor,
            "#2=(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1));",
            "#3,#6",
            "#7",
            [kind("Length", 10.0), None, kind("Angle", 1.0)],
            (1.0, deg, Some(500.0)),
            1,
        ),
    ] {
        let plain = small_part(CM, RAD, listed, unc);
        assert_eq!(plain.matches(old).count(), 1, "{old}");
        let text = plain.replace(old, new);
        // The same part in what the pin reads it in; an uncertainty in an angle is no distance.
        let unc = if context.2.is_none() { "#4" } else { unc };
        let stated = match context.0 {
            1.0 => small_part(MM, RAD, "#1,#6", unc),
            25.4 => small_part(MM, RAD, listed, unc),
            _ => plain,
        };
        let pin = || {
            let mut pin = pin_of(&text, &stated, context);
            for (id, unit) in [1, 3, 4].into_iter().zip(units.clone()) {
                pin.units.insert(id, unit);
            }
            pin
        };
        let mut c = Corpus::default();
        compare_read(new, &text, Ok(pin()), &mut c);
        bad.extend(mismatches(&c));
        assert_eq!(c.pin_units.unknown_base, defects, "{new} {listed}");
        // It is compared, not excused.
        for id in [1, 3, 4] {
            let mut other = pin();
            let unit = other.units.get_mut(&id).unwrap();
            *unit = match unit.take() {
                Some((kind, f)) => Some((kind, 2.0 * f)),
                None => Some(("Length".into(), 1.0)),
            };
            let mut c = Corpus::default();
            compare_read(new, &text, Ok(other), &mut c);
            assert_eq!(
                c.units.bad.len(),
                1,
                "{new} {listed}: another size of #{id}"
            );
        }
        let (len, ang, unc) = context;
        for wrong in [(2.0 * len, ang, unc), (len, 2.0 * ang, unc)] {
            let mut other = pin();
            other.contexts = [(9, wrong)].into();
            let mut c = Corpus::default();
            compare_read(new, &text, Ok(other), &mut c);
            assert_eq!(c.contexts.bad.len(), 1, "{new} {listed}: {wrong:?}");
        }
    }
    assert!(
        bad.is_empty(),
        "{} mismatches:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

#[test]
fn p21_corpus() {
    let mut files = fixtures();
    match std::env::var_os("SCX_P21_CORPUS") {
        Some(dir) => {
            let mut more = Vec::new();
            walk(Path::new(&dir), &mut more);
            more.sort();
            files.extend(more);
        }
        None => {
            println!("difftest t_p21::p21_corpus: SCX_P21_CORPUS is unset; the pin's fixtures only")
        }
    }
    let mut c = Corpus::default();
    for path in &files {
        let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        compare_file(&name_of(path), &String::from_utf8_lossy(&bytes), &mut c);
    }
    let all = [
        ("files", &c.files),
        ("entities", &c.entities),
        ("units", &c.units),
        ("contexts", &c.contexts),
        ("protocols", &c.protocols),
        ("part42", &c.part42),
        ("products", &c.products),
    ];
    for (name, t) in &all {
        t.report(name);
    }
    println!(
        "difftest t_p21::corpus_pin_units: pin defects: {} missing units read as mm/rad, {} conflicting units read as the last, {} several uncertainties read as the last, {} products read where scx refuses for want of a length unit, {} units of no stated size, or converted from one, read as if it were 1",
        c.pin_units.defaulted,
        c.pin_units.conflicting,
        c.pin_units.last_wins,
        c.pin_units.refused,
        c.pin_units.unknown_base
    );
    println!(
        "difftest t_p21::corpus_part42: {} reads refused by both readers",
        c.part42_refused
    );
    println!(
        "difftest t_p21::corpus_products: {} read with broken records left out where the pin refuses",
        c.products_partial
    );
    for (name, t) in &all {
        assert!(
            t.unstable.is_empty(),
            "{name}: not deterministic on {:?}",
            t.unstable
        );
        assert!(
            t.bad.is_empty(),
            "{name}: {} mismatches; first:\n{}",
            t.bad.len(),
            t.bad.iter().take(3).cloned().collect::<Vec<_>>().join("\n")
        );
    }
}
