#!/usr/bin/env bash
# Runs the MOD-plugin-playbook's tools/check.sh with this plugin's own test host, which can also
# send a file name to the plugin. Writes dist/obsidian-b7000.mk.
#
#   tests/gate.sh <MOD-plugin-playbook checkout>
set -euo pipefail
cd "$(dirname "$0")/.."
TOOLS="$(mktemp -d)"
trap 'rm -rf "$TOOLS"' EXIT
cp -r "$1"/tools/. "$TOOLS"
cp tests/lv2host.c "$TOOLS"
bash "$TOOLS/check.sh" --src plugins/obsidian-b7000 --bundle bundle/obsidian-b7000.lv2 --test tests/test_obsidian_b7000.py
