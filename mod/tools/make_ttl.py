#!/usr/bin/env python3
"""Write manifest.ttl, obsidian-b7000.ttl and presets.ttl. One table, so they can't drift.

    python3 tools/make_ttl.py

The gate (playbook tools/check.sh) compares the result with DPF's own generator."""
import os, re
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bundle', 'obsidian-b7000.lv2')
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'plugins', 'obsidian-b7000', 'ObsidianPlugin.cpp')
URI = 'urn:mod-cookbook:obsidian-b7000'
major, minor, micro = map(int, re.search(r'd_version\((\d+), (\d+), (\d+)\)', open(SRC).read()).groups())

knob = lambda s, n: (s, n, 0, 10, 5, None, None)
PORTS = [
    knob('master', 'Master'), knob('blend', 'Blend'), knob('level', 'Level'), knob('drive', 'Drive'),
    knob('bass', 'Bass'), knob('lo_mids', 'Lo Mids'), knob('hi_mids', 'Hi Mids'), knob('treble', 'Treble'),
    ('attack', 'Attack', 0, 2, 0, None, ['Flat', 'Boost', 'Cut']),
    ('grunt', 'Grunt', 0, 2, 0, None, ['Boost', 'Cut', 'Flat']),
    ('lo_mid_freq', 'Lo Mid Freq', 0, 2, 2, None, ['250 Hz', '500 Hz', '1 kHz']),
    ('hi_mid_freq', 'Hi Mid Freq', 0, 2, 2, None, ['750 Hz', '1.5 kHz', '3 kHz']),
    ('distortion', 'Distortion', 0, 1, 1, None, 'toggle'),
    ('input', 'Input', -18, 18, 0, 'db', None),
    ('output', 'Output', -18, 18, 0, 'db', None),
    ('oversampling', 'Oversampling', 0, 2, 1, None, ['1x (lightest)', '2x (normal)', '4x (finest)']),
    ('cab', 'Cab', 0, 1, 1, None, 'toggle'),
    ('lv2_enabled', 'Enabled', 0, 1, 1, None, 'bypass'),
]

# The original's five factory presets (PluginProcessor.cpp), knobs times ten. The trims,
# oversampling, the cabinet and the footswitches are left alone: those belong to the player's rig.
PRESETS = {
    'Modern':  (6, 7, 6, 7, 6, 7, 8, 7, 1, 2, 1, 1),
    'Vintage': (6, 6, 5, 5, 7, 6, 4, 3, 0, 0, 0, 2),
    'Slap':    (7, 5, 7, 3, 8, 3, 4, 8, 1, 1, 1, 0),
    'Doom':    (5, 9, 8, 9, 9, 4, 3, 2, 0, 0, 0, 0),
    'Clean':   (7, 3, 8, 2, 6, 5, 6, 6, 0, 1, 1, 2),
}

def port(i, p):
    sym, name, lo, hi, d, unit, kind = p
    l = ['a lv2:InputPort , lv2:ControlPort', 'lv2:index %d' % i, 'lv2:symbol "%s"' % sym, 'lv2:name "%s"' % name,
         'lv2:default %d' % d, 'lv2:minimum %d' % lo, 'lv2:maximum %d' % hi]
    if isinstance(kind, list):
        l.append('lv2:portProperty lv2:integer , lv2:enumeration')
        l.append('lv2:scalePoint ' + ' , '.join('[ rdfs:label "%s" ; rdf:value %d ]' % (s, k) for k, s in enumerate(kind)))
    elif kind:
        l.append('lv2:portProperty lv2:integer , lv2:toggled')
        if kind == 'bypass':
            l.append('lv2:designation lv2:enabled')
    if unit:
        l.append('units:unit units:%s' % unit)
    return '[\n        ' + ' ;\n        '.join(l) + '\n    ]'

audio = ['[\n        a lv2:%sPort , lv2:AudioPort ;\n        lv2:index %d ;\n        lv2:symbol "%s" ;\n        lv2:name "%s"\n    ]' % a
         for a in (('Input', 0, 'in', 'In'), ('Output', 1, 'out', 'Out'))]
# File names travel over these two: the host sets and reads the cabinet file with patch messages.
events = ['''[
        a lv2:%sPort , atom:AtomPort ;
        lv2:index %d ;
        lv2:symbol "lv2_events_%s" ;
        lv2:name "Events %sput" ;
        rsz:minimumSize 2048 ;
        atom:bufferType atom:Sequence ;
        atom:supports <http://lv2plug.in/ns/ext/patch#Message> ;
        lv2:designation lv2:control
    ]''' % a for a in (('Input', 2, 'in', 'In'), ('Output', 3, 'out', 'Out'))]
ports = ' , '.join(audio + events + [port(i + 4, p) for i, p in enumerate(PORTS)])

open(B + '/obsidian-b7000.ttl', 'w').write('''@prefix atom:   <http://lv2plug.in/ns/ext/atom#> .
@prefix doap:   <http://usefulinc.com/ns/doap#> .
@prefix foaf:   <http://xmlns.com/foaf/0.1/> .
@prefix lv2:    <http://lv2plug.in/ns/lv2core#> .
@prefix mod:    <http://moddevices.com/ns/mod#> .
@prefix patch:  <http://lv2plug.in/ns/ext/patch#> .
@prefix rdf:    <http://www.w3.org/1999/02/22-rdf-syntax-ns#> .
@prefix rdfs:   <http://www.w3.org/2000/01/rdf-schema#> .
@prefix rsz:    <http://lv2plug.in/ns/ext/resize-port#> .
@prefix units:  <http://lv2plug.in/ns/extensions/units#> .

<%s#cab_file>
    a lv2:Parameter ;
    rdfs:label "Cab IR" ;
    rdfs:comment "Impulse response of a speaker cabinet, as a WAV file" ;
    mod:fileTypes "cabsim" ;
    rdfs:range atom:Path .

<%s>
    a lv2:Plugin , lv2:DistortionPlugin ;
    doap:name "Obsidian B7000" ;
    doap:license <http://spdx.org/licenses/AGPL-3.0-only.html> ;
    doap:maintainer [
        foaf:name "Leigh Pierce" ;
        foaf:homepage <https://github.com/tehguitarist/Obsidian-B7000>
    ] ;
    rdfs:comment "Bass overdrive and preamp, modelled from the circuit. Unofficial MOD port of Obsidian-B7000 by Leigh Pierce. Ported by HLG Audio Labs." ;
    lv2:minorVersion %d ;
    lv2:microVersion %d ;
    lv2:optionalFeature lv2:hardRTCapable ;
    lv2:requiredFeature <http://lv2plug.in/ns/ext/options#options> ,
                        <http://lv2plug.in/ns/ext/urid#map> ,
                        <http://lv2plug.in/ns/ext/worker#schedule> ;
    lv2:extensionData <http://lv2plug.in/ns/ext/options#interface> ,
                      <http://lv2plug.in/ns/ext/state#interface> ,
                      <http://lv2plug.in/ns/ext/worker#interface> ;
    patch:writable <%s#cab_file> ;
    lv2:port %s .
''' % (URI, URI, minor + 2, micro, URI, ports))

presets, listed = '', ''
for name, values in PRESETS.items():
    u = '%s#%s' % (URI, name.lower())
    listed += '''
<%s>
    a pset:Preset ;
    lv2:appliesTo <%s> ;
    rdfs:label "%s" ;
    rdfs:seeAlso <presets.ttl> .
''' % (u, URI, name)
    presets += '''
<%s>
    a pset:Preset ;
    lv2:appliesTo <%s> ;
    rdfs:label "%s" ;
    lv2:port %s .
''' % (u, URI, name, ' ,\n        '.join('[ lv2:symbol "%s" ; pset:value %d ]' % (p[0], v) for p, v in zip(PORTS, values)))

head = '@prefix lv2:  <http://lv2plug.in/ns/lv2core#> .\n@prefix pset: <http://lv2plug.in/ns/ext/presets#> .\n@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .\n'
open(B + '/presets.ttl', 'w').write(head + presets)
open(B + '/manifest.ttl', 'w').write(head + '''
<%s>
    a lv2:Plugin , lv2:DistortionPlugin ;
    lv2:binary <obsidian-b7000_dsp.so> ;
    rdfs:seeAlso <obsidian-b7000.ttl> , <modgui.ttl> .
''' % URI + listed)
