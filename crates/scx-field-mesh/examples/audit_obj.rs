// Written for solidcorex.
//! Audit an SCX preview OBJ with plain positive triangle indices.
use scx_field_mesh::Mesh;
use std::{env, fs};

fn main() -> Result<(), String> {
    let path = env::args().nth(1).ok_or("expected a preview OBJ path")?;
    let mut mesh = Mesh::default();
    for line in fs::read_to_string(path).map_err(|e| e.to_string())?.lines() {
        let mut words = line.split_whitespace();
        match words.next() {
            Some("v") => {
                let mut read = || {
                    words
                        .next()
                        .and_then(|s| s.parse::<f64>().ok())
                        .ok_or("invalid coordinate")
                };
                mesh.vertices.push([read()?, read()?, read()?]);
            }
            Some("f") => {
                let mut read = || {
                    words
                        .next()
                        .and_then(|s| s.parse::<u32>().ok())
                        .and_then(|i| i.checked_sub(1))
                        .ok_or("invalid index")
                };
                mesh.triangles.push([read()?, read()?, read()?]);
            }
            None | Some("#") => continue,
            _ => return Err("unsupported OBJ record".into()),
        }
        if words.next().is_some() {
            return Err("unexpected data".into());
        }
    }
    println!(
        "triangles={} closed_links={} contact={:?}",
        mesh.triangles.len(),
        mesh.is_closed_preview(),
        mesh.self_contact(500_000_000)
            .map_err(|e| format!("{e:?}"))?
    );
    println!("orientation={:?}", mesh.shell_orientations(500_000_000));
    Ok(())
}
