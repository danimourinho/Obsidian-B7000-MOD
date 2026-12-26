#!/usr/bin/env python3
"""Null the port against the original plugin's own OfflineRender (built from its repo).

    PB_TOOLS=<playbook>/tools PB_SO=... PB_HOST=... OFFLINE_RENDER=<path> python3 compare_original.py

Residual = RMS of (port - original) relative to the original, after removing the
difference in latency, over a bass line at real playing level plus a sweep.

1x and 2x only. At 4x the original's filters take 59.5 samples but its clean signal is
delayed by 60, so its mix is half a sample out of step, and the port (which is exact) can't
null against it. null_test.cpp compares the circuit at 4x instead."""
import os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.environ['PB_TOOLS'])
import numpy as np
from scipy.io import wavfile
from scipy.signal import firwin, lfilter
from lv2test import Plugin, check, done, db, rms, harmonic_pluck_train

ORDER = ['master', 'blend', 'level', 'drive', 'bass', 'lo_mids', 'hi_mids', 'treble', 'attack', 'grunt',
         'lo_mid_freq', 'hi_mid_freq', 'distortion', 'input', 'output', 'oversampling', 'cab', 'lv2_enabled']
DEF = dict(master=5, blend=5, level=5, drive=5, bass=5, lo_mids=5, hi_mids=5, treble=5, attack=0, grunt=0,
           lo_mid_freq=2, hi_mid_freq=2, distortion=1, input=0, output=0, oversampling=1, cab=1, lv2_enabled=1)
FLAG = dict(bass='lo', lo_mids='lo-mid', hi_mids='hi-mid', treble='hi', distortion='dist-engage',
            input='input-trim', output='output-trim')
LATENCY_PORT, LATENCY_ORIG = [0, 23, 27], [0, 49, 60]
p = Plugin(order=ORDER, defaults=DEF, atom_in=1, atom_out=1)

def original(x, sr, **c):
    v = dict(DEF); v.update(c)
    with tempfile.TemporaryDirectory() as d:
        wavfile.write(d + '/i.wav', sr, x.astype(np.float32))
        a = [os.environ['OFFLINE_RENDER'], d + '/i.wav', d + '/o.wav', '--os', str(1 << v['oversampling'])]
        for k in ORDER[:15]:
            val = v[k] / 10 if k in ORDER[:8] else v[k]
            a += ['--' + FLAG.get(k, k.replace('_', '-')), '%g' % val]
        subprocess.run(a, check=True, stdout=subprocess.DEVNULL)
        y = wavfile.read(d + '/o.wav')[1]
    return y if y.ndim == 1 else y[:, 0]

def signal(sr):
    line = harmonic_pluck_train(sr, 5.0, level=0.35, notes=(41.2, 55, 82.4, 98), every=1.0)
    t = np.arange(2 * sr) / sr
    sweep = 0.2 * np.sin(2 * np.pi * 30 * 2 / np.log(300) * (np.exp(t / 2 * np.log(300)) - 1))
    fade = np.minimum(1, np.minimum(t, 2 - t) / 0.02)
    return np.concatenate([line, sweep * fade])

rng = np.random.default_rng(7)
cases = [('defaults', {})]
for name, i, n in (('attack', 8, 3), ('grunt', 9, 3), ('lo_mid_freq', 10, 3), ('hi_mid_freq', 11, 3)):
    cases += [('%s=%d' % (name, v), {name: v}) for v in range(n)]
for k in ORDER[:8]:
    cases += [('%s=%d' % (k, v), {k: v}) for v in (0, 10)]
cases += [('distortion off', dict(distortion=0)), ('input +12', dict(input=12)), ('output -9', dict(output=-9))]
for i in range(20):
    c = {k: round(float(rng.uniform(0, 10)), 2) for k in ORDER[:8]}
    c.update({k: int(rng.integers(0, 3)) for k in ORDER[8:12]})
    cases.append(('random %d' % i, c))

quick = '--quick' in sys.argv
def residual(sr, os_, x, lp, c):
    a = p.run(x, sr, oversampling=os_, **c)[:, 0].astype(float)[LATENCY_PORT[os_]:]
    b = original(x, sr, oversampling=os_, **c).astype(float)[LATENCY_ORIG[os_]:]
    n = min(len(a), len(b))
    a, b = lfilter(lp, 1, a[:n]), lfilter(lp, 1, b[:n])
    if rms(b) < 1e-7:
        return -200.0 if rms(a) < 1e-7 else 0.0
    return db(rms(a - b) / rms(b))

with ThreadPoolExecutor(os.cpu_count()) as pool:
    for sr, os_, limit in ((48000, 0, -80), (48000, 1, -45), (44100, 1, -45), (96000, 1, -45)):
        x = np.concatenate([signal(sr), np.zeros(4096)])
        # The two oversamplers differ above 18 kHz, so compare below 16 kHz.
        lp = firwin(255, 16000, fs=sr) if os_ else np.ones(1)
        todo = cases if not quick else cases[:3] + cases[-4:]
        r = list(pool.map(lambda c: residual(sr, os_, x, lp, c[1]), todo))
        if '-v' in sys.argv:
            for (name, _), v in zip(todo, r):
                print('   %-16s %7.1f dB' % (name, v))
        i = int(np.argmax(r))
        check('null vs original, %d Hz, %dx' % (sr, 1 << os_), r[i] < limit, 'worst %.1f dB (%s)' % (r[i], todo[i][0]))
done()
