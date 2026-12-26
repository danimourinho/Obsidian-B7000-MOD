#!/usr/bin/env python3
"""Behaviour tests, run by the playbook's tools/check.sh on the native build and on the Duo
build under qemu. How closely the sound matches the original is checked by null_test.cpp and
compare_original.py."""
import os, struct, sys, tempfile
sys.path.insert(0, os.environ['PB_TOOLS'])
import numpy as np
from lv2test import Plugin, check, done, db, rms, thd, max_step, harmonic_pluck_train

ORDER = ['master', 'blend', 'level', 'drive', 'bass', 'lo_mids', 'hi_mids', 'treble', 'attack', 'grunt',
         'lo_mid_freq', 'hi_mid_freq', 'distortion', 'input', 'output', 'oversampling', 'cab', 'lv2_enabled']
DEF = dict(master=5, blend=5, level=5, drive=5, bass=5, lo_mids=5, hi_mids=5, treble=5, attack=0, grunt=0,
           lo_mid_freq=2, hi_mid_freq=2, distortion=1, input=0, output=0, oversampling=1, cab=1, lv2_enabled=1)
p = Plugin(order=ORDER, defaults=DEF, atom_in=1, atom_out=1)
run = lambda x, sr=48000, **c: p.run(x, sr, **c)[:, 0].astype(float)
sr = 48000
sine = lambda f, a, sec, sr=48000: a * np.sin(2 * np.pi * f * np.arange(int(sec * sr)) / sr)
bass = harmonic_pluck_train(sr, 2.5, level=0.15, notes=(41.2, 55, 82.4), every=0.8)
DELAY = [0, 23, 27]

# Bypass: the input, untouched, only as late as the oversampling filters
for o in range(3):
    y = run(bass, oversampling=o, lv2_enabled=0)
    d = DELAY[o]
    check('bypass is the input exactly, %dx' % (1 << o), np.abs(y[d:] - bass.astype(np.float32)[:len(y) - d]).max() == 0)

x = sine(110, 0.2, 1.0)
quiet = max_step(run(x)[sr // 4:])
y = run(x, events=[(sr // 2, 'lv2_enabled', 0)])
check('bypass does not click', max_step(y[sr // 4:]) < 1.5 * max(quiet, max_step(x)), '%.3f, playing %.3f' % (max_step(y[sr // 4:]), quiet))

# Input and Output trims
a, b = run(bass, output=0), run(bass, output=-6)
check('Output -6 dB is -6 dB', abs(db(rms(b) / rms(a)) + 6) < 0.01, '%.2f dB' % db(rms(b) / rms(a)))
a, b = run(bass, distortion=0, blend=0), run(bass, distortion=0, blend=0, input=6)
check('Input +6 dB is +6 dB while clean', abs(db(rms(b) / rms(a)) - 6) < 0.05, '%.2f dB' % db(rms(b) / rms(a)))
s = sine(110, 0.05, 0.6)
lo, hi = (thd(run(s, blend=10, drive=2, input=i)[sr // 4:], sr, 110) for i in (-12, 12))
check('Input drives the distortion harder', hi > 1.5 * lo, 'THD %.1f %% -> %.1f %%' % (lo, hi))

# It distorts, and the Distortion switch takes that away
s = sine(110, 0.1, 0.6)
d1 = thd(run(s, drive=10, blend=10)[sr // 4:], sr, 110)
d0 = thd(run(s, drive=10, blend=10, distortion=0)[sr // 4:], sr, 110)
check('full drive distorts', d1 > 5, 'THD %.1f %%' % d1)
check('Distortion off is clean', d0 < 0.5, 'THD %.3f %%' % d0)

# Aliasing: a high note at full drive, energy below the fundamental
def alias(o):
    n = 32768
    f = round(4100 * n / sr) * sr / n
    y = run(sine(f, 0.1, 1.0), drive=10, blend=10, oversampling=o)[-n:]
    s = np.abs(np.fft.rfft(y * np.blackman(n)))
    k = round(f * n / sr)
    return db(s[60:k - 40].max() / s[k - 3:k + 4].max())
al = [alias(o) for o in range(3)]
# The same figures as the original: -41, -40 and -60 dB for this tone.
check('aliasing as low as the original', al[1] < -38 and al[2] < -55, '1x %.0f, 2x %.0f, 4x %.0f dB' % tuple(al))

# Switches and knobs while playing: no clicks (a step no bigger than playing makes)
x = sine(82.4, 0.15, 1.0)
for sym, vals in (('attack', (0, 1, 2)), ('grunt', (0, 1, 2)), ('lo_mid_freq', (2, 0, 1)), ('hi_mid_freq', (2, 0, 1)),
                  ('distortion', (1, 0, 1)), ('drive', (0, 10, 3)), ('master', (5, 8, 5)), ('level', (5, 10, 0)),
                  ('blend', (0, 10, 5)), ('bass', (5, 10, 0)), ('treble', (5, 10, 0)), ('lo_mids', (5, 10, 0)), ('hi_mids', (5, 10, 0)),
                  ('input', (0, 12, 0)), ('output', (0, 6, 0))):
    steady = max(max_step(run(x, **{sym: v})[sr // 4:]) for v in vals)
    y = run(x, events=[(int(0.4 * sr), sym, vals[1]), (int(0.7 * sr), sym, vals[2])], **{sym: vals[0]})
    m = max_step(y[sr // 4:])
    check('moving %s does not click' % sym, m < 1.6 * steady, '%.4f, steady %.4f' % (m, steady))

# Start-up: controls arrive with the first run(), so nothing fades in from the defaults
a = run(bass, drive=9, blend=8, master=3, input=6)
check('starts at the knob positions', rms(a[:4800]) < 1e-3 and np.abs(a).max() > 0.01)

# Every extreme, very hot, at three sample rates: finite and bounded by the pedal's own supply
rng = np.random.default_rng(1)
worst = 0
for rate in (44100, 48000, 96000):
    n = rng.standard_normal(int(0.25 * rate)) * 0.8
    for k in range(6):
        c = {s: float(rng.choice([0, 10])) for s in ORDER[:8]}
        c.update({s: int(rng.integers(0, 3)) for s in ORDER[8:12]}, oversampling=k % 3, input=18)
        y = run(n, rate, **c)
        worst = max(worst, np.abs(y).max() if np.isfinite(y).all() else np.inf)
check('torture: finite and bounded', worst < 30, 'peak %.1f' % worst)

bad = bass.copy(); bad[20000] = np.nan; bad[30000] = np.inf
y = run(bad)
check('recovers from a broken input', np.isfinite(y).all() and rms(y[60000:]) > 0.5 * rms(run(bass)[60000:]))

check('silence in, silence out', np.abs(run(np.zeros(sr // 2))).max() < 1e-9)

# --- The cabinet
tmp = tempfile.mkdtemp()
os.environ['PB_FILE_KEY'] = 'urn:mod-cookbook:obsidian-b7000#cab_file'

def wav(name, x, rate=48000, kind='<i3', junk=b'', channels=1):
    """Write a WAV by hand, so odd ones can be made too."""
    x = np.asarray(x, float)
    if kind == '<i3':
        v = np.round(x * 8388607).astype('<i4')
        body, code, size = v.view(np.uint8).reshape(-1, 4)[:, :3].tobytes(), 1, 3
    elif kind[1] == 'i':
        size = int(kind[2]); body, code = np.round(x * (2.0 ** (8 * size - 1) - 1)).astype(kind).tobytes(), 1
    else:
        size = int(kind[2]); body, code = x.astype(kind).tobytes(), 3
    fmt = struct.pack('<HHIIHH', code, channels, rate, rate * channels * size, channels * size, 8 * size)
    data = junk + b'fmt ' + struct.pack('<I', 16) + fmt + b'data' + struct.pack('<I', len(body)) + body
    path = os.path.join(tmp, name)
    open(path, 'wb').write(b'RIFF' + struct.pack('<I', 4 + len(data)) + b'WAVE' + data)
    return path

def with_cab(x, restore=None, files=(), rate=48000, save=None, thread=False, **c):
    env = {'PB_RESTORE': restore, 'PB_FILES': '|'.join('%d=%s' % f for f in files), 'PB_SAVE': save, 'PB_THREAD': '1' if thread else None}
    env = {k: v for k, v in env.items() if v}
    os.environ.update(env)
    try:
        return run(x, rate, **c)
    finally:
        for k in env:
            del os.environ[k]

def pink_gain(h, rate):
    f = 40 * 125 ** ((np.arange(96) + 0.5) / 96)
    w = np.exp(-2j * np.pi * f[:, None] * np.arange(len(h)) / rate)
    return 1 / np.sqrt(np.mean(np.abs(w @ h) ** 2))

def cabinet(rate, seconds, low=70, high=3500, seed=3):
    """Made-up bass cabinet: rolled off at both ends, two bumps and a noisy, dying tail."""
    from scipy.signal import butter, lfilter
    t = np.arange(int(seconds * rate)) / rate
    h = np.zeros(len(t)); h[0] = 1
    h = lfilter(*butter(2, low, 'high', fs=rate), lfilter(*butter(4, high, fs=rate), h))
    bumps = sum(a * np.exp(-t * d) * np.sin(2 * np.pi * f * t) for f, d, a in ((110, 90, 0.01), (1700, 900, 0.1))) * 48000 / rate
    h = h + bumps + 0.004 * np.random.default_rng(seed).standard_normal(len(t)) * np.exp(-t * 120)
    return 0.7 * h / np.abs(h).max()

plain = run(bass)
check('no file: Cab on and off sound the same', np.array_equal(plain, run(bass, cab=0)))
h = cabinet(sr, 0.06)
ir = wav('a.wav', h)
want = np.convolve(plain, h * pink_gain(h, sr))[:len(plain)]
got = with_cab(bass, ir)
check('the cabinet is the file, with no added delay', db(rms(got - want) / rms(want)) < -90, '%.0f dB' % db(rms(got - want) / rms(want)))
check('Cab off is the plain pedal', np.array_equal(with_cab(bass, ir, cab=0), plain))
out = with_cab(bass, ir, lv2_enabled=0)
check('bypass skips the cabinet', np.array_equal(out, run(bass, lv2_enabled=0)))
check('loudness stays put', abs(db(rms(got) / rms(plain))) < 4, '%+.1f dB' % db(rms(got) / rms(plain)))

for kind, floor in (('<i2', -75), ('<i4', -90), ('<f4', -90), ('<f8', -90)):
    y = with_cab(bass, wav('k.wav', h, kind=kind))
    check('reads %s' % kind, db(rms(y - want) / rms(want)) < floor, '%.0f dB' % db(rms(y - want) / rms(want)))
y = with_cab(bass, wav('junk.wav', h, junk=b'LIST' + struct.pack('<I', 5) + b'abcde\0'))
check('skips other chunks in the file', db(rms(y - want) / rms(want)) < -90)
y = with_cab(bass, wav('stereo.wav', np.stack([h, -h[::-1]], 1).ravel(), channels=2))
check('stereo file: first channel', db(rms(y - want) / rms(want)) < -90)
y = with_cab(bass, wav('late.wav', np.concatenate([np.zeros(500), h])))
lag = np.argmax(np.correlate(y[:30000], want[:30000], 'full')) - 29999
check('silence before the sound is dropped', 0 <= lag <= 8, '%d samples left' % lag)

# Another sample rate: the same cabinet, drawn at 44.1 and 96 kHz
def smooth(rate):   # no noise, so both rates hold the same sound
    t = np.arange(int(0.06 * rate)) / rate
    return 0.5 * np.exp(-t * 200) * np.sin(2 * np.pi * 300 * t) + 0.2 * np.exp(-t * 700) * np.sin(2 * np.pi * 2000 * t)
ref = with_cab(bass, wav('s48.wav', smooth(48000)))
for rate in (44100, 96000):
    y = with_cab(bass, wav('s%d.wav' % rate, smooth(rate), rate))
    err = min(db(rms(np.roll(y, k)[100:-100] - ref[100:-100]) / rms(ref)) for k in range(-8, 9))
    check('%d Hz file sounds like the 48 kHz one' % rate, err < -25, '%.0f dB' % err)
for rate in (44100, 96000):   # and the unit itself at another rate
    x = harmonic_pluck_train(rate, 1.0, level=0.15, notes=(55,))
    hr = cabinet(rate, 0.06)
    w2 = np.convolve(run(x, rate), hr * pink_gain(hr, rate))[:len(x)]
    y = with_cab(x, wav('r.wav', hr, rate), rate=rate)
    check('right at %d Hz' % rate, db(rms(y - w2) / rms(w2)) < -90, '%.0f dB' % db(rms(y - w2) / rms(w2)))

# Long file: 85 ms are used
long = cabinet(sr, 1.5)
y = with_cab(bass, wav('long.wav', long))
kept = long[:int(0.0853 * sr)].copy()
fade = len(kept) // 8
kept[-fade:] *= 0.5 + 0.5 * np.cos(np.pi * (np.arange(fade) + 0.5) / fade)
w2 = np.convolve(plain, kept * pink_gain(kept, sr))[:len(plain)]
check('long file: the first 85 ms, faded out', db(rms(y - w2) / rms(w2)) < -90, '%.0f dB' % db(rms(y - w2) / rms(w2)))

# Files that can't be used leave the plain sound
good = open(ir, 'rb').read()
bad_files = {'missing': None, 'empty': b'', 'text': b'not a wav file, only some text in it' * 9, 'header only': good[:44],
             'cut in the header': good[:30], 'silent': open(wav('z.wav', np.zeros(999)), 'rb').read(),
             'not a number': open(wav('n.wav', np.full(999, np.nan), kind='<f4'), 'rb').read(),
             'mp3 inside a wav': good[:20] + b'\x55\0' + good[22:], 'zero channels': good[:22] + b'\0\0' + good[24:],
             'huge chunk size': good[:12] + b'LIST\xff\xff\xff\xff' + good[12:]}
rng = np.random.default_rng(5)
for name, body in bad_files.items():
    path = os.path.join(tmp, 'bad.wav')
    if os.path.exists(path):
        os.unlink(path)
    if body is not None:
        open(path, 'wb').write(body)
    check('unusable file (%s): plain sound' % name, np.array_equal(with_cab(bass[:48000], path), plain[:48000]))
ok = True
for k in range(30):   # random damage to the header
    b = bytearray(good)
    for i in rng.integers(0, 60, 3):
        b[i] = rng.integers(0, 256)
    open(path, 'wb').write(b)
    y = with_cab(bass[:12000], path)
    ok = ok and np.isfinite(y).all() and np.abs(y).max() < 10
check('30 damaged files: no crash, no blast', ok)

# Choosing files and switching while playing
x = sine(82.4, 0.15, 1.0)
other = wav('b.wav', cabinet(sr, 0.08, 45, 5000, 9))
steady = max(max_step(run(x)[sr // 4:]), max_step(with_cab(x, ir)[sr // 4:]), max_step(with_cab(x, other)[sr // 4:]))
y = with_cab(x, None, [(15000, ir), (24000, other), (33000, '/nowhere.wav'), (40000, ir)])
m = max_step(y[sr // 4:])
check('choosing files while playing does not click', m < 1.6 * steady, '%.4f, steady %.4f' % (m, steady))
check('and ends on the last one', db(rms(y[44000:] - with_cab(x, ir)[44000:]) / rms(y[44000:])) < -80)
y = with_cab(x, ir, events=[(15000, 'cab', 0), (24000, 'cab', 1), (24300, 'cab', 0), (33000, 'cab', 1)])
m = max_step(y[sr // 4:])
check('the Cab switch does not click', m < 1.6 * steady, '%.4f, steady %.4f' % (m, steady))
y = with_cab(x, None, [(2000 + 700 * k, (ir, other)[k % 2]) for k in range(60)], thread=True)
check('60 quick changes from another thread', np.isfinite(y).all() and max_step(y[sr // 4:]) < 1.6 * steady)

saved = os.path.join(tmp, 'saved')
with_cab(x[:4800], None, [(100, ir)], save=saved)
check('the chosen file is saved with the pedalboard', open(saved).read() == ir)

g = db(rms(run(bass)) / rms(bass))
print('INFO  loudness at the defaults against bypass: %+.1f dB (the original\'s own level)' % g)
done()
