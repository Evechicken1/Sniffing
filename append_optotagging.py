# -*- coding: utf-8 -*-
"""
Append an optotagging trigger to existing LabVIEW experiment files: one event, DELAY_S after
the last event, that sets the laser bits to code 11 (T). The light Arduino starts its own
pulse train on it (300 x 5 ms at 1 Hz in the protocol); the train itself is not in the file.

A second event switches the bits off again HOLD_MS later (--hold-ms 0: the bits stay at 11
until the end). The cameras stay off during all of it: the face cam bit and the thermal cam
pulse are off after the last trial, and nothing sets them again. The file does not end at the
trigger: a last all-off event KEEP_S after it keeps it running until the train is over (by
default the train length + 5 s). The Arduino has to start the train on the rising edge of 11
and finish it whatever the bits do afterwards.

LabVIEW needs the number of events to be a multiple of 4, so the block is padded with events
that repeat the state of the bits at that moment (1 s apart, just before the last event).

The original files are never changed: the result is written as <label>_optotag_<mouse>.txt/.mat
next to them (describe_experiment_file.py still finds the mouse and its odor list from that
name). The .mat gets the new events in col1/col2/col3, so it keeps matching the .txt, plus an
'optotag' struct with the trigger time (ms, like col1), the code and the train the Arduino
is expected to give. The trial struct is unchanged.

Usage:
    python append_optotagging.py Day11_XT045.txt
    python append_optotagging.py <folder>                  # every Day*.txt in it
    python append_optotagging.py Day11_XT045.txt --delay 5 --hold-ms 0 --output-dir <folder>
    python append_optotagging.py Day11_XT045.txt --keep 600   # file runs 10 min past the trigger

@author: Xander
"""

import argparse
import re
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat

DELAY_S = 2       # from the last event of the file to the trigger
HOLD_MS = 100     # trigger on for this long, then everything off; 0 = no off event
LASER_CODES = {'T': '11', 'S': '10', 'I': '01'}  # bits 2-3, S and I as in experiment_file_generator_counterbalanced.py
# What the Arduino gives on the trigger, saved in the .mat for the analysis
TRAIN = {'n_pulses': 300, 'pulse_ms': 5, 'freq_hz': 1}
KEEP_S = TRAIN['n_pulses'] / TRAIN['freq_hz'] + 5  # the file runs this long past the trigger
SUFFIX = 'optotag'


def output_name(stem):
    """Day11_XT045 -> Day11_optotag_XT045 (mouse last, as describe_experiment_file expects)."""
    m = re.fullmatch(r'(.+)_([A-Za-z]+\d+)', stem)
    return f'{m.group(1)}_{SUFFIX}_{m.group(2)}' if m else f'{stem}_{SUFFIX}'


def read_txt(path):
    """Header line, the event lines as they are, and (time, pattern, valves) per event."""
    text = Path(path).read_bytes().decode('utf-8')
    newline = '\r\n' if '\r\n' in text else '\n'
    lines = text.split(newline)
    header, body = lines[0], [line for line in lines[1:] if line.strip()]
    events = []
    for line in body:
        t, pattern, valves = line.split('\t')[:3]
        events.append((int(t), pattern, valves))
    return header, body, events, newline


def append_trigger(path, out_dir=None, delay_s=DELAY_S, hold_ms=HOLD_MS, laser='T',
                   overwrite=False, keep_s=KEEP_S):
    path = Path(path)
    out_dir = Path(out_dir) if out_dir else path.parent
    out = out_dir / output_name(path.stem)
    if SUFFIX in path.stem.split('_'):
        raise SystemExit(f'{path.name} already is an optotagging file')
    existing = [p for p in (out.with_suffix('.txt'), out.with_suffix('.mat')) if p.exists()]
    if existing and not overwrite:
        raise SystemExit(f'{existing[0]} already exists, nothing was written (--overwrite replaces it)')
    if hold_ms < 0:
        raise SystemExit('--hold-ms has to be 0 or more')
    if keep_s * 1000 <= hold_ms:
        raise SystemExit('--keep has to be longer than --hold-ms')

    header, body, events, newline = read_txt(path)
    t_last, last_pattern, rest_valves = events[-1]
    at_rest = all(bv.split(',')[1] == '1' for bv in rest_valves.split(';') if bv)
    if set(last_pattern) != {'0'} or not at_rest:
        raise SystemExit(f'{path.name} does not end with everything off and the valves at rest '
                         f'(last event: {last_pattern} {rest_valves}); is it a whole experiment file?')
    if any(p[1:3] != '00' and p[0] == '0' and p[15] == '0' for _, p, _ in events):
        raise SystemExit(f'{path.name} has laser events outside the trials already '
                         '(an optotagging trigger?)')

    t_trigger = t_last + round(delay_s * 1000)
    new = [(t_trigger, '0' + LASER_CODES[laser] + '0' * 13)]
    if hold_ms:
        new.append((t_trigger + int(hold_ms), '0' * 16))
    t_end = t_trigger + round(keep_s * 1000)
    # Pad to a multiple of 4 events with repeats of the state the bits are in at that time
    n_pad = -(len(events) + len(new) + 1) % 4
    t_pad = [t_end - 1000 * k for k in range(n_pad, 0, -1)]
    if n_pad and t_pad[0] <= new[-1][0]:
        raise SystemExit('--keep is too short to fit the padding events')
    new += [(t, new[-1][1]) for t in t_pad]
    new.append((t_end, '0' * 16))  # cameras stay off; only keeps the file running
    if len(events) % 4:
        print(f'  WARNING {path.name} has {len(events)} events, not a multiple of 4; '
              'the result is padded to one anyway')
    new_lines = [f'{t}\t{p}\t{rest_valves}\t' for t, p in new]

    out_dir.mkdir(parents=True, exist_ok=True)
    out.with_suffix('.txt').write_bytes(
        newline.join([header, *body, *new_lines, '']).encode('utf-8'))

    mat_in = path.with_suffix('.mat')
    if mat_in.exists():
        mat = {k: v for k, v in loadmat(mat_in).items() if not k.startswith('__')}
        n_old = mat['col1'].shape[0]
        if n_old != len(events):
            raise SystemExit(f'{mat_in.name} has {n_old} events but {path.name} has {len(events)}; '
                             'they do not belong together')
        mat['col1'] = np.vstack([mat['col1'], np.array([[t] for t, _ in new], dtype=float)])
        mat['col2'] = np.concatenate([np.atleast_1d(mat['col2']), [p for _, p in new]])
        mat['col3'] = np.concatenate([np.atleast_1d(mat['col3']), [rest_valves] * len(new)])
        mat['optotag'] = {'trigger': float(t_trigger), 'end': float(t_end), 'laser': laser,
                          'code': LASER_CODES[laser],
                          'trigger_event': float(n_old + 1),  # 1-based index in col1
                          **{f'expected_{k}': float(v) for k, v in TRAIN.items()}}
        savemat(out.with_suffix('.mat'), mat)
    else:
        print(f'  (no {mat_in.name}, only the .txt is written)')

    print(f'{out.with_suffix(".txt")}: trigger {LASER_CODES[laser]} at {t_trigger / 60000:.2f} min, '
          f'{delay_s:g} s after the last event'
          + (f', off {hold_ms} ms later' if hold_ms else ', on until the end')
          + f'; the file runs {keep_s:g} s past it, cameras off')
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('paths', nargs='+', type=Path, help='.txt files, or folders (every Day*.txt)')
    ap.add_argument('--delay', type=float, default=DELAY_S,
                    help=f'seconds from the last event to the trigger (default {DELAY_S})')
    ap.add_argument('--hold-ms', type=int, default=HOLD_MS,
                    help=f'trigger on for this long, then all off (default {HOLD_MS}); '
                         '0 = on until the end')
    ap.add_argument('--keep', type=float, default=KEEP_S,
                    help=f'seconds the file keeps running after the trigger (default {KEEP_S:g}, '
                         'the train + 5 s)')
    ap.add_argument('--laser', choices=sorted(LASER_CODES), default='T',
                    help='T = code 11 (default, the optotagging train), S = 10, I = 01')
    ap.add_argument('--output-dir', type=Path, help='default: next to each file')
    ap.add_argument('--overwrite', action='store_true')
    args = ap.parse_args()

    files = []
    for p in args.paths:
        files += sorted(f for f in p.glob('Day*.txt') if SUFFIX not in f.stem.split('_')) if p.is_dir() else [p]
    if not files:
        raise SystemExit('no Day*.txt files found')
    for f in files:
        append_trigger(f, args.output_dir, args.delay, args.hold_ms, args.laser, args.overwrite,
                       args.keep)


if __name__ == '__main__':
    main()
