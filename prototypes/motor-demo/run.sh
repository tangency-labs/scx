#!/bin/sh
# Written for solidcorex. Apache-2.0.
set -eu
cd "$(dirname "$0")"
mkdir -p target
motor=target/WlToy911.step
if ! test -f "$motor"; then
  curl --fail --location --silent --show-error \
    'https://raw.githubusercontent.com/FreeCAD/FreeCAD-library/abe9eaf5243196137c68b25dda740b30dae6a423/Electrical%20Parts/Motors/DC%20motor/Motors/Motor-CC-3.3V-WlToy911.step' \
    -o "$motor.tmp"
  mv "$motor.tmp" "$motor"
fi
echo "846aa70a31400be109859b6d9a6fe5967250240709b05cc8997678d22670f283  $motor" | sha256sum -c -
cargo run --locked -- "$motor" "${1:-0.25}"
