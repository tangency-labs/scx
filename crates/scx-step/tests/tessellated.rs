// Written for solidcorex. Apache-2.0.
//! Tessellated solids, shells, faces, curves and points read and placed by the product tree
//! (tangency-labs/scx#419). Every file is written here, entity by entity, except the NIST one,
//! which is read from the corpus cache.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

#[path = "tessellated/clouds.rs"]
mod clouds;
#[path = "tessellated/cubic.rs"]
mod cubic;
#[path = "tessellated/cubic_write.rs"]
mod cubic_write;
#[path = "tessellated/fixture.rs"]
mod fixture;
#[path = "tessellated/items.rs"]
mod items;
#[path = "tessellated/nist.rs"]
mod nist;
#[path = "tessellated/placed.rs"]
mod placed;
#[path = "tessellated/shapes.rs"]
mod shapes;
#[path = "tessellated/solids.rs"]
mod solids;
#[path = "tessellated/units.rs"]
mod units;
#[path = "tessellated/written.rs"]
mod written;
