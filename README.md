# Obsidian B7000 for MOD

An LV2 port of [Obsidian-B7000](https://github.com/tehguitarist/Obsidian-B7000), Leigh Pierce's circuit
model of a bass overdrive and preamp pedal, for the MOD Dwarf, Duo X and Duo. Mono in, mono out.
Ported by HLG Audio Labs. This is an unofficial port: please don't send its bugs to the original's author.

![The pedal's face](mod/bundle/obsidian-b7000.lv2/modgui/screenshot-obsidian-b7000.png)

## Install

1. Connect the MOD over USB and open <https://builder.mod.audio/buildroot> in Chrome.
2. Download [`obsidian-b7000.mk`](mod/dist/obsidian-b7000.mk) (the download button is at the top right of that page) and upload it there. Keep the file name.
3. Wait for the build and press **Install**.

## Controls

| Control | What it does |
| --- | --- |
| Master, Blend, Level, Drive | Volume, clean/overdrive mix, overdrive volume, gain (0 to 10) |
| Bass, Lo Mids, Hi Mids, Treble | EQ, flat at 5 |
| Attack | Treble into the overdrive: flat, boost, cut |
| Grunt | Bass into the overdrive: boost, cut, flat |
| Lo Mid Freq, Hi Mid Freq | 250 / 500 / 1k Hz and 750 / 1.5k / 3k Hz |
| Distortion | Footswitch: overdrive off, EQ and Master stay on |
| Cab | Speaker cabinet on or off. Does nothing until a file is chosen |
| Input, Output | Trims, -18 to +18 dB. Input also sets how hard the overdrive is hit |
| Oversampling | Settings menu only: 1x (lightest), 2x (normal), 4x (finest) |

Presets: Modern, Vintage, Slap, Doom and Clean, from the original. They leave Input, Output,
Oversampling, the cabinet and the Distortion switch as you set them.

## Speaker cabinet

The original has no cabinet; this port adds one after the pedal's output.

1. In the MOD web interface open the file manager and put your impulse responses in **Speaker Cabinets IRs**.
   Folders are fine.
2. Click **CHOOSE CAB IR** on the pedal (or open its settings) and pick a file.
3. The CAB switch turns it on and off; the light under it shows which.

- WAV files only: 16, 24 or 32 bit, or float, at any usual sample rate. The MOD also lists FLAC and AIFF files, but
  the pedal can't read those and plays without a cabinet. Of a stereo file it uses the left channel.
- The first 85 ms of the file are used, set to about the same loudness as no cabinet. No delay is added.
- The chosen file is saved with the pedalboard. No impulse responses are included.
- The Distortion footswitch leaves the cabinet on. Bypass skips it.

## What differs from the original

- The speaker cabinet above.
- Mono, and 4x is the highest oversampling (the original goes to 8x).
- Its own oversampling filters: 0.5 ms of delay at 2x instead of 1.0 ms.
- At 4x the original mixes clean and overdrive half a sample apart; here they line up.
- Knobs and EQ glide a little more smoothly when moved while playing.
- No level meters, UI scaling or trim link.

## Code

Everything is in `mod/`; the paths and commands below start from there. The original plugin isn't included, but
`make_face.py` needs its artwork and two of the tests need its code: get it from
[its own repository](https://github.com/tehguitarist/Obsidian-B7000).

```
plugins/obsidian-b7000/   ObsidianPlugin.cpp   controls, trims, cabinet file, bypass (DPF)
                          PedalChain.h         the signal path, switch crossfades
                          JfetStage.h  DriveFilters.h  Clipper.h  Voicing.h  OutputStages.h   the stages
                          Circuit.h  Biquad.h  Tapers.h  Oversampler.h                        building blocks
                          Cab.h  CabFile.h     the speaker cabinet: playing it, reading the WAV
bundle/                   LV2 description, presets and pedal face
tools/                    make_ttl.py and make_face.py write the bundle
tests/                    see below
dist/obsidian-b7000.mk    the file to upload; holds all of the above that the build needs
```

Every linear stage describes its circuit as resistors, capacitors and op-amps; `Circuit.h` solves that
into a small state-space filter. Component values are the original's fitted ones.

Before each upload raise the last number in `getVersion()`, run `tools/make_ttl.py`, then run the
[playbook](https://github.com/Kiwooky/MOD-plugin-playbook)'s gate through `tests/gate.sh`, which writes
`dist/obsidian-b7000.mk`. (The playbook's own test host can't send a file name to a plugin; `tests/lv2host.c` can.)

```
tests/gate.sh <playbook>
```

## Tested

| Test | Result |
| --- | --- |
| `null_test.cpp`: circuit code against the original's, 60 random settings, 2x and 4x | -111 dB at worst |
| `compare_original.py`: whole plugin against the original's renderer, 52 settings, below 16 kHz | -106 dB at 1x, -76 dB at 2x |
| `test_obsidian_b7000.py`: bypass, trims, clicks, aliasing, extremes, cabinet files good and damaged | all pass: native, Duo and Dwarf/Duo X builds under emulation |
| Cabinet against a direct convolution with the same file | -137 dB |
| Face: every control pressed with mod-ui's own code | all respond |
| Loudness at the default settings | -2.7 dB against bypass |

Version 1.2.1 was reported working on a MOD Dwarf; 1.2.2 changes only artwork and text. Not yet tried on a real
Duo or Duo X. CPU load is unmeasured; by instruction
count an 85 ms cabinet adds about half again to the pedal at 2x, a 20 ms one about a quarter.

## Licence

AGPL-3.0, like the original (see [`LICENSE`](LICENSE)). Circuit model and artwork by Leigh Pierce.
MOD port by HLG Audio Labs, whose name and logo (`mod/tools/hlg-logo.png`) remain theirs.
Plugin framework: [DPF](https://github.com/DISTRHO/DPF) (ISC).
