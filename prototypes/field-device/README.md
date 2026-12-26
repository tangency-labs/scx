# Field studio and physical adapter checks

This standalone prototype uses SCX-generated WGSL for a clipped wing and
a CSG study. Drag to orbit, scroll to zoom, double-click to reset. The Y
slider cuts the field before shading. View changes write one 80-byte
uniform. There is no mesh, CPU point loop or sample readback on the
rendering path. The optional checks use a separate compute path.

## Run from the SCX root

Use a fresh output directory. Python 3.12 needs only the standard library
to build the HTML. Only run trusted generated fixtures. The native checker
accepts WGSL from its input and is a test executable.

~~~sh
cargo build --locked --release -p scx-field-gpu -p scx-field-eval --example query --example preview --example wing
python prototypes/field-device/build.py target/release/examples target/field-device
cargo run --locked --manifest-path prototypes/field-device/Cargo.toml -- target/field-device/vectors.json
~~~

Open target/field-device/SCX.html in Chrome or Edge and choose Run GPU
checks. No network access or local server is needed on the tested Chrome.
For the optional automated test with Python Playwright, Pillow and Chrome installed,
run the following from an empty directory, with absolute paths. It writes
scene0.png and scene1.png there. It refuses a blank or flat canvas, not a
wrong picture, so look at them.

~~~sh
python /path/to/scx/prototypes/field-device/smoke.py /path/to/SCX.html
~~~

The browser requires a non-fallback WebGPU adapter. Native requires a
discrete or integrated Vulkan device. Missing capabilities fail explicitly.
Use the isolated manifest to keep wgpu and wgpu-hal outside kernel crates.

## Not part of the kernel, and not run by CI

The manifest is a workspace of its own with its own lock file. No SCX crate
depends on it and nothing here is published. CI neither builds nor runs it:
it needs a GPU, and Chrome for the browser half. `cargo xtask layers`, which
binds the outside crates of the libraries, does not read this lock file.

The lock file names 101 outside crates, all from crates.io with their
checksums. They come in through wgpu 26.0.1, pollster 0.4.0,
bytemuck 1.25.2 and serde_json 1.0.157. By their manifests, 89 offer
Apache-2.0 (most as MIT OR Apache-2.0; unicode-ident adds Unicode-3.0),
9 are MIT (memchr as Unlicense OR MIT), and hexf-parse is CC0-1.0,
libloading ISC and foldhash Zlib. None is copyleft. Read the licences
again when the lock file changes.

## Scope and results

The ray search uses fixed samples, local minimum refinement near silhouettes
and bisection. The selected fields fit their respective bounding spheres.
Thin surfaces and discontinuities may be missed. No signed-distance step,
geometric guarantee or clearance decision follows from the display.

The author of #483 measured the figures below at b5333a66c7, on one machine.
They have not been repeated on another. The field shaders are not stored
here: build.py generates them from the examples of the commit it is run on.
Only the prefix scan and the viewer's own shader are.

On Windows with an RTX 4090, driver 621.01, Rust wgpu 26.0.1 through
wgpu-hal 26.0.6 Vulkan and Chrome 158.0.8127.109 reporting NVIDIA Lovelace,
the maximum deviations from binary64 references on the 193-point fixtures
were as follows. Each direct and indirect prefix matched bit-for-bit within
its own backend. The two hosts are not compared with each other: each is
held to the binary64 reference within the band.

| Fixture | Max absolute deviation on both | Band | Native direct / queued drain ms | Chrome direct / queued drain ms |
| --- | ---: | ---: | ---: | ---: |
| Wing | 6.823e-6 | 2e-4 | 0.344 / 0.351 | 3.0 / 2.6 |
| Rotated CSG | 1.574e-6 | 2e-6 | 0.258 / 0.325 | 3.1 / 3.3 |
| Scalar | 5.400e-7 | 2e-5 | 0.355 / 0.372 | 3.2 / 3.0 |

Drain times are the median of 11 warm host observations, with a cancellation
decision effective immediately after submission of a 65,536-point chunk.
The job retains the charge and discards output. This measures waiting for
staging visibility, including scheduler and mapping overhead. It cannot
show whether a particular GPU invocation had started or interrupt it.
The Rust host was a debug build. Browser timer granularity and other work
affect these observations. For CPU and transfer comparisons see
[the same-machine benchmark](https://github.com/tangency-labs/scx/issues/216#issuecomment-8049076908).

Both hosts keep upload and device control storage separate from MAP_READ
staging. A pass boundary separates argument writes from indirect execution.
Copies follow the last pass on the same queue. Rust waits for poll and the
mapping callback. Chrome awaits mapAsync. Neither reads mapped data before
completion or uses a mapped allocation in a dispatch. No concurrent CPU
mapping or device-coherent stop flag is assumed. The stop case initializes
the control word before submission. Public-result simulations cover a
pre-cancelled call, a short budget and post-submit discard. The host decides
the first two itself and submits nothing. The low-level
prefix probes deliberately inspect short results and untouched sentinels.

The variable-cost probe scans a single page of 256 jobs in queue order.
Each stage reads the previous stage before any lane overwrites it. The sum
retains overflow separately, including at UINT_MAX. Both hosts compare
24 seeded pages to wider CPU sums. Separate pages are independent tests,
not a global multi-page scheduler. Hardware evidence is limited to this
machine. Browser identification is coarsened by the adapter API.
