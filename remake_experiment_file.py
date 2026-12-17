# -*- coding: utf-8 -*-
"""
Remake existing LabVIEW experiment files with a different length: odor files with a
different number of presentations per odor, sound-only files with a different number of
trials. Only the trial order and ITIs are drawn anew, the rest is read from the original .txt:
- odor files (experiment_file_generator_counterbalanced.py): the odor set, the preblock (its blank vial and
  length) and which vials get light. Files with rewards or sounds on odors are refused.
- sound-only files (experiment_file_generator_sounds.py): the sound, the light and an oddball
  switch, which comes again halfway with the same lead-in and oddball fraction (from the .mat
  next to the .txt, else inferred from the trial order).

Usage:
    python remake_experiment_file.py Day6_XT040.txt Day6_XT041.txt --n-present 6
    -> writes <folder>/remade_6pres/Day6_XT040.txt (+ .mat), originals untouched
    python remake_experiment_file.py Day2_oddball_XT045.txt --n-trials 40
    -> writes <folder>/remade_40trials/Day2_oddball_XT045.txt (+ .mat)

@author: Xander
"""

import argparse
import zlib
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from describe_experiment_file import build_trials, detect_blocks, is_sound_only, read_events
from experiment_file_generator_counterbalanced import experiment_txt_gen_kk_laser
from experiment_file_generator_sounds import SOUND_CODES, experiment_txt_gen_sounds


def _sound_design(path):
    """The sound_design struct the sound generator saves in the .mat, or None."""
    mat = Path(path).with_suffix('.mat')
    if not mat.exists():
        return None
    return loadmat(mat, simplify_cells=True).get('sound_design')


def remake(path, n, out_dir, mean_iti=20000, seed=None):
    """n = presentations per odor for an odor file, trials for a sound-only file."""
    path, out_dir = Path(path), Path(out_dir)
    ev = read_events(path)
    trials = build_trials(ev)
    # Seed from the file name, so remaking the same file twice gives the same result
    rng = np.random.default_rng(seed if seed is not None else zlib.crc32(path.stem.encode()))
    trial_start = (trials.laser_at == 'trial_start').any()
    kinds = set(trials.reward_sound)

    if is_sound_only(ev):
        if '' in kinds or not kinds <= set(SOUND_CODES):
            raise ValueError(f'{path.name}: a sound-only file with trials without a known sound')
        lights = set(trials.laser)
        if len(lights) > 1:
            raise ValueError(f'{path.name}: light on only part of the trials, refusing to remake')
        light = {'': None, 'S': 'stim', 'I': 'inhibit'}[lights.pop()]
        sounds = trials.reward_sound.tolist()
        lead_in, fraction = 0, 1.0
        if {'oddball1', 'oddball2'} <= kinds:
            # Buzzer 1 then 2: switch halfway again, with the same lead-in and oddball fraction
            sound = 'oddball'
            switch = sum(s.endswith('1') for s in sounds)
            if not all(s.endswith('1') for s in sounds[:switch]):
                raise ValueError(f'{path.name}: buzzer 1 and 2 trials are mixed, no oddball switch')
            design = _sound_design(path)
            if design:
                lead_in = int(design['oddball_lead_in'])
                fraction = float(design['oddball_fraction'])
            else:
                # Old .mat or none: the lead-in is the run of buzzer-only trials each half starts
                # with (exact when every trial after it had the oddball)
                halves = sounds[:switch], sounds[switch:]
                lead_in = min(next(i for i, s in enumerate(h) if s.startswith('oddball'))
                              for h in halves)
                n_mixed = len(sounds) - 2 * lead_in
                fraction = sum(s.startswith('oddball') for s in sounds) / n_mixed
                if fraction < 1:
                    print(f'{path.name}: no design in the .mat, inferred lead-in {lead_in}, '
                          f'oddball fraction {fraction:.2f}')
        elif len(kinds) == 1:
            sound = kinds.pop()
        else:
            raise ValueError(f'{path.name}: several sounds {sorted(kinds)} that are no oddball switch')
        out_dir.mkdir(parents=True, exist_ok=True)
        experiment_txt_gen_sounds(n, mean_iti, out_dir / path.stem, rng, sound, light,
                                  'trial_start' if trial_start else 'sound',
                                  oddball_lead_in=lead_in, oddball_fraction=fraction,
                                  sound_seed=zlib.crc32(f'{path.stem}/sounds'.encode()))
        return out_dir / f'{path.stem}.txt'

    if kinds - {''}:
        raise ValueError(f'{path.name}: odor file with rewards/sounds {sorted(kinds - {""})}, '
                         'neither generator remakes that')
    pre, _, blocks_ok = detect_blocks(trials.vial)
    if not blocks_ok:
        raise ValueError(f'{path.name}: no preblock + full-blocks layout, refusing to remake')
    vials = sorted(trials.vial.unique().tolist())
    blanks = [v for v in vials if (v - 1) % 7 == 0]
    odors = [v for v in vials if v not in blanks]
    if pre:  # the preblock blank must come first, the generator repeats blank_vials[0]
        first = int(trials.vial.iloc[0])
        blanks = [first] + [b for b in blanks if b != first]
    laser = trials[trials.laser != ''].groupby('vial').laser.first()
    out_dir.mkdir(parents=True, exist_ok=True)
    experiment_txt_gen_kk_laser(len(vials), n, 1 if pre else 0, pre, mean_iti,
                                odors, blanks, [],
                                [v for v, l in laser.items() if 'S' in l],
                                [v for v, l in laser.items() if 'I' in l],
                                out_dir / path.stem, rng,
                                laser_at='trial_start' if trial_start else 'odor')
    return out_dir / f'{path.stem}.txt'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('paths', nargs='+', help='original experiment .txt files')
    n = ap.add_mutually_exclusive_group(required=True)
    n.add_argument('--n-present', type=int, help='presentations per odor, for odor files')
    n.add_argument('--n-trials', type=int, help='trials, for sound-only files')
    ap.add_argument('--out-dir', help='default: <folder of input>/remade_<n>pres or remade_<n>trials')
    ap.add_argument('--mean-iti', type=int, default=20000, help='ms, as in the generator')
    ap.add_argument('--seed', type=int, help='default: derived from each file name')
    args = ap.parse_args()

    count, unit = (args.n_present, 'pres') if args.n_present else (args.n_trials, 'trials')
    for p in map(Path, args.paths):
        if is_sound_only(read_events(p)) != (unit == 'trials'):
            raise SystemExit(f'{p.name}: use --n-trials for sound-only files, --n-present for '
                             'odor files')
        out_dir = Path(args.out_dir) if args.out_dir else p.parent / f'remade_{count}{unit}'
        remake(p, count, out_dir, args.mean_iti, args.seed)


if __name__ == '__main__':
    main()
