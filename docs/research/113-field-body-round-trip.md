# 113. Moving between field definitions and native bodies

Prototype for review, 2026-12-24. All coordinates and distances are in mm.

## What the conversion means

**Read.** A regularized Boolean on solids constructs a material boundary. A scalar expression can also vanish on isolated points, contacts or sheets. Replaying a recognized expression in the kernel recovers its solid interpretation at the document resolution. It cannot reproduce every scalar value. A trim shared by two faces must be a single edge with an appropriate use on each face. The native Boolean already computes and imprints those sections. No separate stitching tolerance is introduced.

**Read.** A preview can be converted into a body with a two-sided distance proof against its triangles. This says nothing on its own about omitted field features. For an immutable bounded extraction let M be the triangle surface, F the zero set, D the extraction domain and B the reconstructed boundary. Given an upper bound d for both distances between M and B, the triangle inequality gives

- sup over B of distance to F ≤ d + mesh_to_surface_bound,
- sup over F intersect D of distance to B ≤ surface_to_mesh_bound + d.

The addition is rounded up. The fit request reserves the larger extraction term and rounds the remaining allowance down. The second inequality only covers the supplied domain. Both inequalities require the signed-distance and enclosure assumptions of `scx_field_mesh::BoundedMesh`. Neither proves equal topology. Subsequent Booleans require their own analysis, especially near tangencies.

## Reproduction and results

**Measured.** Run `cargo test -p scx-hybrid --test body -- --nocapture` and `cargo test -p scx-hybrid --test triangle`. The measurements below used the default document and the unoptimized Windows build on Rust 1.100.0. Work counts are deterministic budget units for the named path. They do not measure time.

| Case | Observed result | Work |
| --- | --- | --- |
| Reopen a box minus a registered radius-1 cylinder, then replay | 7 faces and 15 edges. Four off-seam samples agree in sign after binding the result as a fresh revision. Two additional seam-aligned probes classify correctly but returned undecided nearest distances. | 3,149 through the native check |
| Fit a scalar stock preview, then drill it with a radius-0.25 expression | 12 input triangles. The result has 7 faces, one inward cylindrical wall and 15 edges with two uses each. All 210 independent membership probes agree with the field away from its boundary. | 13,638 through the field probes, excluding independent classification |
| Fit a through-cut preview at 0.01 allowance | 128 triangles, 10 faces, extrusion. Proven upper bound 0.008358 against the mesh, rounded up here. | 9,218 after extraction |
| Unit sphere at extraction tolerance 2.88 over [−1.5,1.5]³ | A closed cube, with mesh fit below 2 × 10⁻¹³. The point (0.7,0.7,0.7) is inside the cube and outside the sphere. A total allowance of 0.01 is refused. At allowance 4 the two field bounds are at most 0.733 and 2.599 respectively. | See the regression for both requests |

**Measured.** The separate `field_flange` example combines field cylinders with four native cutting tools. AP242 export and reimport gave one body, 12 faces and 24 edges. Its 13 membership probes agreed with the original field and all 13 signed samples resolved on the reimported body. The file contained seven cylindrical supports. Two exports were byte-identical.

**Measured independently.** Gmsh 5.0.0 imported the STEP file as one volume bounded by 8 cylindrical and 4 planar faces (the hub occupies two faces of one support). It agreed on the 13 probes. The volume 22,525.219326238825 mm³ differs from π × (8 × (28² − 8² − 4 × 2.5²) + 10 × (15² − 8²)) by less than 10⁻⁷ mm³. With vertex size 2 mm the default three-dimensional mesh had 15,064 volume elements. This measures one example. Element count may vary with mesher settings.

The mesh oracle treats each input triangle as source geometry. Its tests include a concave shell, a through-hole, a shared-edge ray, an oblique face translated by 2⁴⁰, stale revisions and finite work limits. Each query visits at most one pass over the faces. No speed claim is made for that scan.

## Remaining limits

**Inferred.** A freeform field may require fitted patches with a common trim network, independent checks for missing components and an error budget for each patch and seam. This prototype delegates fitting to the existing recognizers and exposes their faceted fallback. Only one embedded outward triangle shell is admitted. The kernel manifold contract checks structure, orientation and nesting. It is not a general intersection audit of every fitted surface pair.
