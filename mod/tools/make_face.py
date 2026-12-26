#!/usr/bin/env python3
"""Draw the pedal face from the original plugin's artwork.

    python3 tools/make_face.py <path to the Obsidian-B7000 repo>

Then render the screenshot with the playbook's tools/render_face.py and run this again with
--shrink-screenshot. Positions are the original's
(src/ui/PedalFace.cpp), as fractions of the panel. The face is 560 x 440, images are 2x."""
import os, sys
import numpy as np
from scipy.cluster.vq import kmeans2
from scipy.spatial import cKDTree
from PIL import Image, ImageDraw, ImageFont, ImageFilter

UI = os.path.join(sys.argv[1], 'ui')
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bundle', 'obsidian-b7000.lv2', 'modgui')
W, H, S = 560, 440, 2
KNOB, TRIM, FRAMES, SWEEP = 86, 38, 61, 270.0
img = lambda n: Image.open(os.path.join(UI, n + '.png')).convert('RGBA')
font = lambda px: ImageFont.truetype(os.path.join(UI, 'LexendExa-Regular.ttf'), px)

def save(im, name, colours=256):
    """256-colour PNG with an alpha palette. k-means, because Pillow's own quantiser flattens dark shading."""
    px = np.asarray(im).reshape(-1, 4).astype(np.float32)
    px[px[:, 3] == 0] = 0
    seen = px[np.random.default_rng(0).choice(len(px), 40000)]
    pal, _ = kmeans2(np.sqrt(seen[seen[:, 3] > 0] + 1), colours - 1, iter=25, minit='++', seed=1)   # sqrt: finer steps in the darks
    pal = np.vstack([[1, 1, 1, 1], pal])
    pal = pal[np.isfinite(pal).all(1)]
    idx = cKDTree(pal).query(np.sqrt(px + 1), workers=-1)[1]
    rgba = np.clip(np.round(pal ** 2 - 1), 0, 255).astype(np.uint8)
    out = Image.fromarray(idx.reshape(im.height, im.width).astype(np.uint8), 'P')
    out.putpalette(rgba[:, :3].tobytes())
    out.save(os.path.join(OUT, name), transparency=rgba[:, 3].tobytes())

def resize(im, size):   # premultiplied, so transparent edges don't go dark
    a = np.asarray(im).astype(np.float32) / 255
    a[..., :3] *= a[..., 3:]
    ch = [np.asarray(Image.fromarray(a[..., i]).resize(size, Image.LANCZOS)) for i in range(4)]
    a = np.clip(np.stack(ch, -1), 0, 1)
    a[..., :3] = np.where(a[..., 3:] > 1e-3, a[..., :3] / np.maximum(a[..., 3:], 1e-3), 0)
    return Image.fromarray((np.clip(a, 0, 1) * 255 + 0.5).astype(np.uint8), 'RGBA')

def strip(art, size, name, ground):
    """A knob film. The knobs are round, so a JPEG clipped by border-radius does, at a third of a PNG's size."""
    px = size * S
    src = resize(art.crop(art.getbbox()), (px * 2, px * 2))
    out = Image.new('RGB', (px * FRAMES, px), ground)
    for i in range(FRAMES):
        turned = resize(src.rotate(SWEEP / 2 - SWEEP * i / (FRAMES - 1), Image.BICUBIC), (px, px))
        out.paste(turned, (px * i, 0), turned)
    out.save(os.path.join(OUT, name), quality=68, subsampling=2, optimize=True)

if '--shrink-screenshot' in sys.argv:   # run once more after render_face.py: same picture, 256 colours
    for n in ('screenshot-obsidian-b7000.png', 'thumbnail-obsidian-b7000.png'):
        save(Image.open(os.path.join(OUT, n)).convert('RGBA'), n, 96)
    sys.exit()

def arc_text(im, text, centre, radius, size, track):
    """Letters around a switch, like the panel's own ATTACK, GRUNT, LO MIDS and HI MIDS."""
    f = font(size)
    widths = [f.getlength(c) + track for c in text]
    along = -sum(widths) / 2
    for c, w in zip(text, widths):
        tile = Image.new('RGBA', (120, 120))
        ImageDraw.Draw(tile).text((60, 60 + size * 0.35), c, font=f, fill='white', anchor='ms')   # centred on its capitals
        angle = (along + w / 2) / radius
        tile = tile.rotate(-np.degrees(angle), Image.BICUBIC, center=(60, 60))
        im.alpha_composite(tile, (round(centre[0] + radius * np.sin(angle)) - 60, round(centre[1] - radius * np.cos(angle)) - 60))
        along += w

# --- panel, with the two trims the original keeps beside the pedal, and the cabinet's controls
panel = img('b7k_texture_base')
base = Image.new('RGBA', panel.size, (205, 205, 205, 255))   # under the rounded corners, clipped by CSS
base.alpha_composite(panel)
d = ImageDraw.Draw(base)
TRIMS = {'input': (0.430, 0.711), 'output': (0.570, 0.711)}
for name, (x, y) in TRIMS.items():
    cx, cy = x * panel.width, y * panel.height
    d.text((cx, cy + 108), name.upper(), font=font(30), fill='white', anchor='mm')
CAB, CAB_W, CAB_H = (0.5, 0.569481), 48, 72   # the switch sits in line with the LO MIDS and HI MIDS ones
arc_text(base, 'CAB', (CAB[0] * panel.width, CAB[1] * panel.height), 94, 28, 4)
FILE = (183, 351, 194, 18)                    # where the file name shows, in face pixels
k = panel.width / W
x, y, w, h = (v * k for v in FILE)
d.rounded_rectangle((x, y, x + w, y + h), 4 * k, fill=(8, 8, 8), outline=(120, 120, 120), width=3)
d.text((x + w / 2, y + h / 2), 'CHOOSE CAB IR', font=font(27), fill=(190, 190, 190), anchor='mm')
# who ported it, with their logo (tools/hlg-logo.png is its shape: white on black)
logo = Image.open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hlg-logo.png'))
logo = logo.resize((round(14 * k * logo.width / logo.height), round(14 * k)), Image.LANCZOS)
credit, credit_y = 'PORTED BY HLG AUDIO LABS', 413 * k
x = (panel.width - logo.width - 5 * k - d.textlength(credit, font=font(25))) / 2
base.paste('white', (round(x), round(credit_y - logo.height / 2)), logo)
d.text((x + logo.width + 5 * k, credit_y), credit, font=font(25), fill='white', anchor='lm')
base.convert('RGB').resize((W * S, H * S), Image.LANCZOS).save(os.path.join(OUT, 'background.jpg'), quality=76, subsampling=2)

strip(img('T_Knob'), KNOB, 'knob.jpg', (26, 26, 26))
strip(img('vol_trim'), TRIM, 'trim.jpg', (205, 200, 196))

# --- three-way switches: one film each, lever and legend together, a frame per value
SW_W, SW_H = 64, 100
def legend_text(im, labels, lit):
    q = ImageDraw.Draw(im)
    for i, t in enumerate(labels):
        q.text((im.width / 2, (56 + 16 + (i - 1) * 11.5 + 0) * S * 2), t, font=font(int(8.4 * S * 2)),
               fill=(255, 255, 255, 255 if i == lit else 125), anchor='mm')

def legend_curves(im, kind, lit):
    q = ImageDraw.Draw(im)
    k = S * 2
    shapes = {'attack': [(0, .5), (-1, .64), (1, .64)], 'grunt': [(1, .36), (-1, .36), (0, .5)]}[kind]
    x0, x1, dev, y = (SW_W / 2 - 11.5) * k, (SW_W / 2 + 11.5) * k, 2.4 * k, 55.5 * k
    for i, (way, centre) in enumerate(shapes):
        if way < 0: y += dev
        t = np.linspace(0, 1, 80)
        s = np.clip((t - centre) / 0.44 + 0.5, 0, 1)
        ys = y + way * dev * s * s * (3 - 2 * s)
        q.line([(x0 + (x1 - x0) * a, b) for a, b in zip(t, ys)], fill=(255, 255, 255, 255 if i == lit else 125),
               width=int(1.3 * k), joint='curve')
        y += (dev if way > 0 else 0) + 7.4 * k

levers = [resize(img(n), (42 * S * 2,) * 2) for n in ('switch_up', 'switch_Mid', 'switch_down')]
def switch(name, position_of_value, draw):
    out = Image.new('RGBA', (SW_W * S * 3, SW_H * S))
    for value, pos in enumerate(position_of_value):
        f = Image.new('RGBA', (SW_W * S * 2, SW_H * S * 2))
        draw(f, pos)
        f.alpha_composite(levers[pos], ((SW_W - 42) * S, 4 * S))
        out.paste(resize(f, (SW_W * S, SW_H * S)), (SW_W * S * value, 0))
    save(out, 'switch-%s.png' % name, 128)

switch('attack', (0, 1, 2), lambda f, p: legend_curves(f, 'attack', p))
switch('grunt', (0, 1, 2), lambda f, p: legend_curves(f, 'grunt', p))
switch('lo-mid', (2, 0, 1), lambda f, p: legend_text(f, ('500 Hz', '1 kHz', '250 Hz'), p))
switch('hi-mid', (2, 0, 1), lambda f, p: legend_text(f, ('1.5 kHz', '3 kHz', '750 Hz'), p))

# --- footswitch and light: [off | on]
FW, FH = 76, 128
foot = resize(img('Footswitch_up'), (FW * S,) * 2)
out = Image.new('RGBA', (FW * S * 2, FH * S))
for i, led in enumerate(('blue_led_off', 'blue_led_on')):
    out.alpha_composite(foot, (FW * S * i, (FH - FW) * S))
    out.alpha_composite(resize(img(led), (24 * S,) * 2), (FW * S * i + (FW - 24) * S // 2, 0))
save(out, 'footswitch.png')

# --- cabinet switch with its light under it: [off | on]
out = Image.new('RGBA', (CAB_W * S * 2, CAB_H * S))
for i, (lever, led) in enumerate(((2, 'blue_led_off'), (0, 'blue_led_on'))):
    out.alpha_composite(resize(img(('switch_up', 'switch_Mid', 'switch_down')[lever]), (42 * S,) * 2), (CAB_W * S * i + (CAB_W - 42) * S // 2, 0))
    out.alpha_composite(resize(img(led), (24 * S,) * 2), (CAB_W * S * i + (CAB_W - 24) * S // 2, (CAB_H - 24) * S))
save(out, 'cab.png', 128)

# --- template and stylesheet
knobs = [('master', .165816, .165584), ('blend', .390306, .165584), ('level', .611224, .165584), ('drive', .837755, .165584),
         ('bass', .165816, .451299), ('lo_mids', .390306, .451299), ('hi_mids', .611224, .451299), ('treble', .837755, .451299)]
at = lambda x, y, w, h: 'left: %dpx; top: %dpx;' % (round(x * W - w / 2), round(y * H - h / 2))
sw = [('attack', .278061, .325974, 'attack', 'Attack'), ('grunt', .725510, .325974, 'grunt', 'Grunt'),
      ('lo_mid_freq', .278061, .569481, 'lo-mid', 'Lo Mid Freq'), ('hi_mid_freq', .725510, .569481, 'hi-mid', 'Hi Mid Freq')]
order = {'attack': (0, 1, 2), 'grunt': (0, 1, 2), 'lo_mid_freq': (1, 2, 0), 'hi_mid_freq': (1, 2, 0)}   # value at top, middle, bottom
R = '.obsidianb7000{{{cns}}}'
html = ['<div class="mod-pedal obsidianb7000{{{cns}}}">', '    <div mod-role="drag-handle" class="mod-drag-handle"></div>']
css = ['/* Obsidian B7000 face. Generated by tools/make_face.py from the original plugin\'s artwork (AGPL-3.0). */',
       R + ' { position: absolute; width: %dpx; height: %dpx; border-radius: 25px;\n  background: url(/resources/background.jpg{{{ns}}}) 0 0 / %dpx %dpx no-repeat; }' % (W, H, W, H),
       R + ' .mod-drag-handle { width: 100%; height: 100%; }',
       R + ' .ob-control { position: absolute; cursor: pointer; z-index: 21; background-repeat: no-repeat; background-position: 0 0; }',
       R + ' .ob-knob { width: %dpx; height: %dpx; border-radius: 50%%; background-image: url(/resources/knob.jpg{{{ns}}}); background-size: auto %dpx; }' % (KNOB, KNOB, KNOB),
       R + ' .ob-trim { width: %dpx; height: %dpx; border-radius: 50%%; background-image: url(/resources/trim.jpg{{{ns}}}); background-size: auto %dpx; }' % (TRIM, TRIM, TRIM),
       R + ' .ob-switch { width: %dpx; height: %dpx; background-size: auto %dpx; }' % (SW_W, SW_H, SW_H),
       R + ' .ob-foot { width: %dpx; height: %dpx; background-image: url(/resources/footswitch.png{{{ns}}}); background-size: auto %dpx; }' % (FW, FH, FH),
       R + ' .ob-cab { left: %dpx; top: %dpx; width: %dpx; height: %dpx; background-image: url(/resources/cab.png{{{ns}}}); background-size: auto %dpx; }'
       % (round(CAB[0] * W - CAB_W / 2), round(CAB[1] * H - 21), CAB_W, CAB_H, CAB_H),
       R + ' .ob-cab.off { background-position: 0 0; }',
       R + ' .ob-cab.on { background-position: -%dpx 0; }' % CAB_W,
       R + ' .ob-file { position: absolute; left: %dpx; top: %dpx; width: %dpx; height: %dpx; cursor: pointer; z-index: 30; }' % FILE,
       R + ' .ob-file-name { height: 100%%; padding: 0 8px; border: 1px solid #787878; border-radius: 4px; background: #080808; color: #fff; font: 11px/%dpx sans-serif; text-align: center; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }' % (FILE[3] - 2),
       R + ' .ob-file-name:empty { visibility: hidden; }',
       R + ' .mod-enumerated-list { display: none; position: absolute; left: 0; bottom: 100%; width: 100%; max-height: 220px; overflow-y: auto; margin-bottom: 2px; border: 1px solid #787878; border-radius: 4px; background: #111; box-shadow: 0 2px 10px #000; }',
       R + ' .mod-enumerated-list > div { height: 26px; padding: 0 8px; color: #ddd; font: 12px/26px sans-serif; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }',
       R + ' .mod-enumerated-list > div:hover { background: #333; }',
       R + ' .mod-enumerated-list > div.selected { background: #1f4fd0; color: #fff; }',
       R + ' .mod-enumerated-list > div.mod-hidden { display: none; }',
       R + ' .ob-distortion.off, ' + R + ' .ob-bypass.on { background-position: 0 0; }',
       R + ' .ob-distortion.on, ' + R + ' .ob-bypass.off { background-position: -%dpx 0; }' % FW,
       R + ' .ob-zone { position: absolute; cursor: pointer; z-index: 22; }',
       R + ' .mod-pedal-input, ' + R + ' .mod-pedal-output { top: 190px; }']
def control(cls, title, sym, extra=''):
    html.append('    <div class="ob-control %s" title="%s" %smod-role="input-control-port" mod-port-symbol="%s"></div>' % (cls, title, extra, sym))
for s, x, y in knobs:
    control('ob-knob ob-' + s, s.replace('_', ' ').title(), s)
    css.append(R + ' .ob-%s { %s }' % (s, at(x, y, KNOB, KNOB)))
for s, (x, y) in TRIMS.items():
    control('ob-trim ob-' + s, s.title(), s)
    css.append(R + ' .ob-%s { %s }' % (s, at(x, y, TRIM, TRIM)))
for s, x, y, art, title in sw:
    left, top = round(x * W - SW_W / 2), round(y * H - 25)
    control('ob-switch ob-' + s, title, s)
    css.append(R + ' .ob-%s { left: %dpx; top: %dpx; background-image: url(/resources/switch-%s.png{{{ns}}}); }' % (s, left, top, art))
    rows = [(4, 14), (18, 14), (32, 16)] + [(50 + 16 * i, 16) for i in range(3)]
    for i, (dy, h) in enumerate(rows):
        html.append('    <div class="ob-zone" title="%s" ob-switch="%s" ob-value="%d" style="left: %dpx; top: %dpx; width: %dpx; height: %dpx;"></div>'
                    % (title, s, order[s][i % 3], left, top + dy, SW_W, h))
fy = round(.859091 * H + FW / 2 - FH)
control('ob-foot ob-distortion', 'Distortion', 'distortion', 'mod-widget="switch" ')
control('ob-cab', 'Cab', 'cab', 'mod-widget="switch" ')
html.append('''    {{#effect.parameters}}{{#path}}
    <div class="ob-file mod-enumerated" title="Cab IR" mod-role="input-parameter" mod-parameter-uri="{{uri}}" mod-widget="custom-select-path">
        <div class="ob-file-name" mod-role="input-parameter-value" mod-parameter-uri="{{uri}}"></div>
        <div class="mod-enumerated-list">
            {{#files}}<div mod-role="enumeration-option" mod-parameter-value="{{fullname}}">{{basename}}</div>
            {{/files}}
        </div>
    </div>
    {{/path}}{{/effect.parameters}}''')
html.append('    <div class="ob-control ob-foot ob-bypass" title="Bypass" mod-role="bypass"></div>')
css.append(R + ' .ob-distortion { left: %dpx; top: %dpx; }' % (round(.1755 * W - FW / 2), fy))
css.append(R + ' .ob-bypass { left: %dpx; top: %dpx; }' % (round(.825 * W - FW / 2), fy))
for way in ('input', 'output'):
    html.append('''    <div class="mod-pedal-%s">
        {{#effect.ports.audio.%s}}
        <div class="mod-%s mod-%s-disconnected" title="{{name}}" mod-role="%s-audio-port" mod-port-symbol="{{symbol}}">
            <div class="mod-pedal-%s-image"></div>
        </div>
        {{/effect.ports.audio.%s}}
    </div>''' % ((way,) * 7))
html.append('</div>')
open(OUT + '/icon-obsidian-b7000.html', 'w').write('\n'.join(html) + '\n')
open(OUT + '/stylesheet-obsidian-b7000.css', 'w').write('\n'.join(css) + '\n')
open(OUT + '/script-obsidian-b7000.js', 'w').write('''function (event, funcs) {
    /* Press a switch position, or its legend, to go straight to it. */
    if (event.type !== 'start') return;
    /* Scrolling the list of cabs must not zoom the pedalboard. */
    event.icon.find('.mod-enumerated-list').on('wheel mousewheel DOMMouseScroll', function (e) { e.stopPropagation(); });
    var lastTouch = 0;
    event.icon.find('[ob-switch]').on('mousedown touchstart', function (e) {
        e.preventDefault();
        e.stopPropagation();
        if (e.type === 'touchstart') lastTouch = Date.now();
        else if (Date.now() - lastTouch < 1000) return;
        var zone = jQuery(this);
        funcs.set_port_value(zone.attr('ob-switch'), parseInt(zone.attr('ob-value'), 10));
    });
}
''')
shown = [k[0] for k in knobs] + list(TRIMS) + [s[0] for s in sw] + ['distortion']
index = ['master', 'blend', 'level', 'drive', 'bass', 'lo_mids', 'hi_mids', 'treble', 'attack', 'grunt', 'lo_mid_freq',
         'hi_mid_freq', 'distortion', 'input', 'output', 'cab']
open(OUT + '/../modgui.ttl', 'w').write('''@prefix lv2:    <http://lv2plug.in/ns/lv2core#> .
@prefix modgui: <http://moddevices.com/ns/modgui#> .

<urn:mod-cookbook:obsidian-b7000>
    modgui:gui [
        modgui:resourcesDirectory <modgui> ;
        modgui:iconTemplate <modgui/icon-obsidian-b7000.html> ;
        modgui:stylesheet <modgui/stylesheet-obsidian-b7000.css> ;
        modgui:javascript <modgui/script-obsidian-b7000.js> ;
        modgui:screenshot <modgui/screenshot-obsidian-b7000.png> ;
        modgui:thumbnail <modgui/thumbnail-obsidian-b7000.png> ;
        modgui:brand "Leigh Pierce" ;
        modgui:label "Obsidian B7000" ;
        modgui:port
        %s ;
    ] .
''' % ' ,\n        '.join('[ lv2:index %d ; lv2:symbol "%s" ; lv2:name "%s" ]' % (i, s, s.replace('_', ' ').title()) for i, s in enumerate(index)))
