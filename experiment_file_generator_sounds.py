# -*- coding: utf-8 -*-
"""
Generate the LabVIEW experiment files (.txt + .mat) for sound-only experiments: no odors and
no valve switching (the olfactometer stays at rest), every trial a sound during the sound
event, with light on every trial of a day or on none. For odor paradigms use
experiment_file_generator_counterbalanced.py.

Bits 5-6-7 carry the sound of the trial (SOUND_CODES); bit 7 is not the photometry TTL here.
The digital TTL (bit 4) marks the sound event, as it marks the odor event in odor files.
A day's sound is a buzzer without oddball, a buzzer with oddball, or 'oddball': one buzzer in
the first half of the session and another in the second (which buzzer goes in which half is
asked when the script runs, per oddball day, unless the day sets buzzer_order or --order is
given). Each half starts with a few trials
of its buzzer without oddball so the mouse learns the standard (the lead-in); after that a
fraction of the trials get the oddball, mixed with buzzer-only trials in pseudo-random order
(at most MAX_RUN trials of the same kind in a row, where the fraction allows it).

Edit MICE and SCHEDULE below. Then:
    python experiment_file_generator_sounds.py --dry-run    -> print the plan, write nothing
    python experiment_file_generator_sounds.py              -> write the files
    python experiment_file_generator_sounds.py --overwrite  -> same, existing files are moved
                                                               to replaced_<time>/ first
    python experiment_file_generator_sounds.py --order BA   -> buzzer B in the first half and
                                                               A in the second on every oddball
                                                               day that doesn't set buzzer_order,
                                                               without asking

The sound order is the same for every mouse, the ITIs are drawn per mouse and day.
schedule_<mice>.txt is the overview, schedule_<mice>.csv has the sound and light of every
trial. A copy of this script, as it was run, is saved next to them.

The .txt/.mat formats follow Kacper Kondrakiewicz's experiment_txt_gen_kk_laser.m, with
the odor bits always 0 and bits 5-7 the sound.

@author: Xander
"""

import argparse
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path
import shutil
import zlib

import numpy as np
import pandas as pd
from scipy.io import savemat


@dataclass(frozen=True)
class Day:
    """One session of the schedule, every trial with sound.

    label           start of the file names: <label>_<mouse>.txt
    n_trials        trials in the session
    sound           'oddball' (switches buzzer halfway, see below), or one sound for the
                    whole day: 'buzzer1', 'buzzer2' (without oddball), 'oddball1', 'oddball2'.
                    1 = buzzer A, 2 = buzzer B
    light           None, 'stim' or 'inhibit', on every trial
    laser_at        'trial_start' (default): light bit on during the first event of the trial,
                    so it triggers the laser protocol at trial start. 'sound': on during the
                    sound event instead
    buzzer_order    with 'oddball': (buzzer of the first half, buzzer of the second), 1 = A,
                    2 = B, e.g. (2, 1). None (default): asked when the script runs
    oddball_switch  with 'oddball': trials in the first half, default half of n_trials
                    (rounded down); the rest are the second half
    oddball_lead_in with 'oddball': the first trials of each half that get its buzzer without
                    oddball, counted within the half. Default ODDBALL_LEAD_IN
    oddball_fraction with 'oddball': fraction of the trials after the lead-in that get the
                    oddball (rounded per half), the rest get the buzzer alone, in pseudo-random
                    order. 1 = every trial after the lead-in. Default ODDBALL_FRACTION
    """
    label: str
    n_trials: int
    sound: str = 'oddball'
    light: str = None
    laser_at: str = 'trial_start'
    buzzer_order: tuple = None
    oddball_switch: int = None
    oddball_lead_in: int = None
    oddball_fraction: float = None


#%% Specify experimental conditions

OUTPUT_DIR = Path(r'C:\Users\xaand\Documents\PhD\Experiments\Experiment files\exp_files_KK191_193_sounds')

MICE = ['KK191', 'KK193']
MICE = ['KK191', 'KK193']
MEAN_ITI = 2000      # in ms, for all days
ODDBALL_LEAD_IN = 5     # trials without oddball at the start of each oddball half
ODDBALL_FRACTION = 0.33  # of the trials after the lead-in that get the oddball
MAX_RUN = 2             # at most this many oddball or buzzer-only trials in a row after the
                        # lead-in, raised for the frequent kind at fractions far from 0.5
                        # (None = no limit)

SCHEDULE = [
    # Trials 1-35 one buzzer, 36-70 the other (which is asked when the script runs); trials
    # 1-5 and 36-40 without oddball, of the other 30 per half ODDBALL_FRACTION with oddball.
    # Inhibition on every trial on the first day, none on the second. To fix the order here
    # instead of answering the question, add e.g. buzzer_order=(2, 1) for B first, then A
    Day('Day1_oddball_buzzer_order_12', n_trials=70, buzzer_order=(1, 2)),
    Day('Day1_oddball_buzzer_order_21', n_trials=70, buzzer_order=(2, 1)),

    # Other examples:
    # Oddball 1 on the first half of trials only, 3 lead-in trials per half, 30% oddball
    # Day('Day3', n_trials=60, oddball_switch=20, oddball_lead_in=3, oddball_fraction=0.3),
    # Buzzer B without oddball all day, inhibition during the sound instead of at trial start
    # Day('Day4', n_trials=40, sound='buzzer2', light='inhibit', laser_at='sound'),
]

#%% Experiment file writer
N_BOARDS = 5
TRL_START, SOUND_ON, SOUND_OFF, TRL_END = 0, 4000, 6000, 12000  # in ms, as the odor trials
ITI_RANGE = (15000, 21000)  # in ms, the ITIs are drawn from an exponential truncated to this

# Which bits control which part of the NI board. MATLAB (1-based, left-to-right)
# indices, kept as-is because they're saved to the .mat file for analysis.
BITS = {'thermal_cam': 16,
        'odor_ID': np.arange(8, 16),       # always 0: no odors
        'rewardSoundID': np.arange(5, 8),  # previously rewardID (5:6) + dig_ttl2 (7, photometry)
        'dig_ttl': 4,      # on during the sound event
        'laserID': np.arange(2, 4),
        'face_cam': 1}     # previously punishment

LASER = {None: '00', 'stim': '10', 'inhibit': '01'}
# Bits 5-6-7, on during the sound event. Bit 7 on = sound trial, bit 5 = buzzer 2 (off = 1),
# bit 6 = with oddball. (Bit 7 off with 100/010 are the rewards of odor files, see
# describe_experiment_file.py.)
SOUND_CODES = {'buzzer1': '001', 'buzzer2': '101', 'oddball1': '011', 'oddball2': '111'}
SOUNDS = ('oddball', *SOUND_CODES)
SOUND_WORDS = {'buzzer1': 'buzzer 1', 'buzzer2': 'buzzer 2',
               'oddball1': 'oddball 1', 'oddball2': 'oddball 2'}
BUZZER_LETTERS = {1: 'A', 2: 'B'}
SOUND_BITS_OFF = '000'
ODOR_BITS_OFF = format(0, '08b')
VALVES_AT_REST = ';'.join(f'{b},1' for b in range(1, N_BOARDS + 1))  # valve 1 = idle, no odor


def _trial_events(laser_id, laser_at, sound_id):
    """Four 16-bit patterns: trial start, sound on, sound off, trial end."""
    off = LASER[None]
    at_start, at_sound = (laser_id, off) if laser_at == 'trial_start' else (off, laser_id)
    # facecam | laser | ttl | sound | odor ID (0) | thermal cam
    return ['1' + at_start + '0' + SOUND_BITS_OFF + ODOR_BITS_OFF + '1',
            '1' + at_sound + '1' + sound_id + ODOR_BITS_OFF + '0',
            '1' + off + '0' + SOUND_BITS_OFF + ODOR_BITS_OFF + '0',
            '0' + off + '0' + SOUND_BITS_OFF + ODOR_BITS_OFF + '0']


def _truncated_exponential(rng, mu, lo, hi, n):
    # Exponential is memoryless: truncating to [lo, hi] == lo + Exp truncated to [0, hi-lo]
    u = rng.random(n)
    return lo - mu * np.log1p(u * np.expm1(-(hi - lo) / mu))


def n_oddball(n, fraction):
    """Oddball trials among n mixed trials (rounded half up)."""
    return int(np.floor(n * fraction + 0.5))


def run_limits(n, k):
    """Longest allowed runs of (oddball, buzzer-only) trials among n mixed trials with k
    oddballs: MAX_RUN, raised for the more frequent kind when it can't be met (k trials of one
    kind split the others into at most k + 1 runs), with one trial of slack."""
    if MAX_RUN is None:
        return n, n
    def limit(many, few):
        return max(MAX_RUN, -(-many // (few + 1)) + 1)
    return limit(k, n - k), limit(n - k, k)


def _ok_runs(seq, oddball, limits):
    run = 1
    for a, b in zip(seq, seq[1:]):
        run = run + 1 if a == b else 1
        if run > limits[0 if b == oddball else 1]:
            return False
    return True


def _mix(rng, standard, oddball, n, fraction, tries=10000):
    """n trials, n_oddball of them oddball, shuffled until no run is longer than run_limits."""
    k = n_oddball(n, fraction)
    seq = [oddball] * k + [standard] * (n - k)
    if k in (0, n):
        return seq
    limits = run_limits(n, k)
    for _ in range(tries):
        rng.shuffle(seq)
        if _ok_runs(seq, oddball, limits):
            return seq
    raise ValueError(f'no order of {k} oddball + {n - k} buzzer-only trials with runs of at most '
                     f'{limits[0]} / {limits[1]} found, change oddball_fraction or MAX_RUN')


def trial_sounds(n_trials, sound, oddball_switch=None, oddball_lead_in=0, oddball_fraction=1.0,
                 seed=0, buzzer_order=(1, 2)):
    """The sound of every trial, in session order. seed sets the oddball/buzzer mix,
    buzzer_order the buzzer (1 = A, 2 = B) of the first and of the second half."""
    if sound != 'oddball':
        return [sound] * n_trials
    rng = np.random.default_rng(seed)
    switch = n_trials // 2 if oddball_switch is None else oddball_switch
    out = []
    for b, n in zip(buzzer_order, (switch, n_trials - switch)):
        lead_in = min(oddball_lead_in, n)
        out += [f'buzzer{b}'] * lead_in + _mix(rng, f'buzzer{b}', f'oddball{b}',
                                               n - lead_in, oddball_fraction)
    return out


def experiment_txt_gen_sounds(n_trials, mean_iti, filename, rng, sound='oddball', light=None,
                              laser_at='trial_start', oddball_switch=None, oddball_lead_in=0,
                              oddball_fraction=1.0, sound_seed=0, buzzer_order=(1, 2)):
    """Write <filename>.txt (LabVIEW) and <filename>.mat (analysis) for one session. rng draws
    the ITIs, sound_seed the order of oddball and buzzer-only trials."""
    iti = np.floor(_truncated_exponential(rng, mean_iti, *ITI_RANGE, n_trials) + 0.5).astype(int)
    sounds = trial_sounds(n_trials, sound, oddball_switch, oddball_lead_in, oddball_fraction,
                          sound_seed, buzzer_order)

    intrvl = list(np.diff([TRL_START, SOUND_ON, SOUND_OFF, TRL_END]))
    delta_t, col2 = [], []
    for t, kind in enumerate(sounds):
        delta_t += [iti[t]] + intrvl
        col2 += _trial_events(LASER[light], laser_at, SOUND_CODES[kind])
    col1 = np.cumsum(delta_t)  # event times
    col3 = [VALVES_AT_REST] * len(col1)

    filename = str(filename)
    with open(filename + '.txt', 'w', newline='') as fid:
        fid.write('Delta T [ms]\t16-bit pattern\tBoard ID,Valve ID;... \n')
        for t, e, v in zip(col1, col2, col3):
            fid.write(f'{t}\t{e}\t{v}\t\n')

    # Mat file with variables which simplify subsequent analysis
    empty = np.zeros((0, 0))
    times = {k: empty for k in ['log_start', 'log_end', 'trl_start', 'trl_end', 'odor',
                                'punish', 'reward', 'opto', 'odor_ON', 'odor_OFF',
                                'olfactomat_delay']}  # extract from TDMS file
    trial = {'chemical': empty,
             'odor_ID': np.zeros((n_trials, 1)),
             'sound': np.array(sounds, dtype=object)[:, None],
             'ind': np.arange(1, n_trials + 1, dtype=float)[:, None],
             'count': np.arange(1, n_trials + 1, dtype=float)[:, None],
             'vid_index': empty}
    savemat(filename + '.mat', {'col1': col1[:, None].astype(float),
                                'col2': np.array(col2),
                                'col3': np.array(col3),
                                'n_trials': float(n_trials),
                                'n_odors': 0.0,
                                'bits': BITS,
                                'times': times,
                                'trial': trial,
                                'signal': {'breath': empty, 'pupil': empty},
                                'Novelty_task_char': 'Sound',
                                'sound_design': {
                                    'sound': sound,
                                    'buzzer_order': np.array(buzzer_order, dtype=float),
                                    'oddball_switch': float(n_trials // 2 if oddball_switch is None
                                                            else oddball_switch),
                                    'oddball_lead_in': float(oddball_lead_in),
                                    'oddball_fraction': float(oddball_fraction),
                                    'max_run': float(MAX_RUN or 0)},
                                'n_day': empty,
                                'animal_ID': empty})
    print(f'{Path(filename).name}: {n_trials} trials, {col1[-1] / 60000:.0f} min')


#%% Planner
def _switch(d):
    return d.n_trials // 2 if d.oddball_switch is None else d.oddball_switch


def _lead_in(d):
    if d.sound != 'oddball':
        return 0
    return ODDBALL_LEAD_IN if d.oddball_lead_in is None else d.oddball_lead_in


def _fraction(d):
    if d.sound != 'oddball':
        return 1.0
    return ODDBALL_FRACTION if d.oddball_fraction is None else d.oddball_fraction


def _order(d):
    # Filled in by ask_buzzer_order before anything is planned or written
    return tuple(d.buzzer_order) if d.buzzer_order is not None else (1, 2)


def _sound_word(d):
    if d.sound != 'oddball':
        return SOUND_WORDS[d.sound]
    first, second = _order(d)
    return f'oddball {first}>{second}'


def _sound_seed(label):
    # From the day label only: the sound order is the same for every mouse
    return zlib.crc32(f'{label}/sounds'.encode())


def day_sounds(d):
    """The sound of every trial of a day, as written to the files."""
    return trial_sounds(d.n_trials, d.sound, _switch(d), _lead_in(d), _fraction(d),
                        _sound_seed(d.label), _order(d))


def _parse_buzzer(text):
    """'A' / 'B' / '1' / '2' (any case) -> 1 or 2, None if it's none of these."""
    return {'A': 1, '1': 1, 'B': 2, '2': 2}.get(text.strip().upper())


def _ask_buzzer(question, default):
    while True:
        try:
            answer = input(f'{question} A or B? [{BUZZER_LETTERS[default]}] ')
        except EOFError:
            raise SystemExit('No terminal to ask the buzzer order in, nothing was written. Give '
                             '--order (e.g. --order AB) or set buzzer_order on the oddball days.')
        if not answer.strip():
            return default
        b = _parse_buzzer(answer)
        if b:
            return b
        print('  Type A or B (or press Enter for the default).')


def ask_buzzer_order(schedule, order=None):
    """The schedule with buzzer_order filled in on every oddball day that has none: from order
    (e.g. 'BA') when given, else asked in the terminal, day by day."""
    out = []
    for d in schedule:
        if d.sound != 'oddball' or d.buzzer_order is not None:
            out.append(d)
            continue
        if order is not None:
            buzzers = tuple(_parse_buzzer(c) for c in order)
        else:
            switch = _switch(d)
            first = _ask_buzzer(f'{d.label}: main sound of trials {_span(1, switch)}, buzzer', 1)
            second = _ask_buzzer(f'{d.label}: main sound of trials '
                                 f'{_span(switch + 1, d.n_trials)}, buzzer', 3 - first)
            buzzers = (first, second)
        out.append(replace(d, buzzer_order=buzzers))
    return out


def check_schedule(schedule, mice):
    """-> list of problems with the settings, empty if there are none."""
    errors = []
    if not mice or len(set(mice)) != len(mice):
        errors.append(f'MICE is empty or lists a mouse twice: {mice}')
    labels = set()
    for d in schedule:
        def err(msg):
            errors.append(f'{d.label}: {msg}')
        if d.label in labels:
            err('this label is used twice')
        labels.add(d.label)
        if not d.n_trials or d.n_trials < 1:
            err('n_trials is missing')
            continue
        if d.sound not in SOUNDS:
            err(f"unknown sound '{d.sound}', use one of {list(SOUNDS)}")
        if d.light not in LASER:
            err(f"unknown light '{d.light}', use None, 'stim' or 'inhibit'")
        if d.laser_at not in ('sound', 'trial_start'):
            err(f"unknown laser_at '{d.laser_at}', use 'sound' or 'trial_start'")
        if d.sound != 'oddball':
            if any(v is not None for v in (d.buzzer_order, d.oddball_switch, d.oddball_lead_in,
                                           d.oddball_fraction)):
                err("buzzer_order, oddball_switch, oddball_lead_in and oddball_fraction need "
                    "sound='oddball'")
            continue
        if d.buzzer_order is not None and (len(d.buzzer_order) != 2
                                           or any(b not in (1, 2) for b in d.buzzer_order)):
            err(f'buzzer_order={d.buzzer_order} should be two of 1 (A) and 2 (B), e.g. (2, 1)')
            continue
        switch, lead_in, fraction = _switch(d), _lead_in(d), _fraction(d)
        if not 0 <= switch <= d.n_trials:
            err(f'oddball_switch={switch} is not within 0-{d.n_trials} trials')
            continue
        if lead_in < 0:
            err(f'oddball_lead_in={lead_in} is negative')
            continue
        if not 0 < fraction <= 1:
            err(f'oddball_fraction={fraction} is not above 0 and at most 1')
            continue
        for half, n in ((1, switch), (2, d.n_trials - switch)):
            if n and n_oddball(n - lead_in, fraction) == 0:
                err(f'no oddball in half {half}: {n} trials, lead-in {lead_in}, '
                    f'fraction {fraction}')
        try:
            day_sounds(d)
        except ValueError as e:
            err(str(e))
    return errors


def _rng(*keys):
    # Seeded per mouse and day, so that editing one day doesn't change the others
    return np.random.default_rng(zlib.crc32('/'.join(keys).encode()))


#%% Overview
def _expected_iti(mean_iti):
    """Real mean of the ITIs: the truncation pulls it below mean_iti."""
    lo, hi = ITI_RANGE
    return lo + mean_iti - (hi - lo) / np.expm1((hi - lo) / mean_iti)


def _duration(n_trials):
    minutes = round(n_trials * (TRL_END + _expected_iti(MEAN_ITI)) / 60000)
    return f'{minutes // 60} h {minutes % 60:02d} min' if minutes >= 60 else f'{minutes} min'


def _table(rows):
    widths = {k: max(len(str(k)), *(len(str(r[k])) for r in rows)) for k in rows[0]}
    return '\n'.join('  '.join(str(r[k]).ljust(w) for k, w in widths.items()).rstrip()
                     for r in [dict(zip(widths, widths)), *rows])


def sound_runs(sounds):
    """'1-5 buzzer 1, 6-30 oddball 1, ...' for a list of per-trial sounds."""
    runs = []
    for i, k in enumerate(sounds, 1):
        if runs and runs[-1][0] == k:
            runs[-1][2] = i
        else:
            runs.append([k, i, i])
    return ', '.join(f'{a}-{b} {SOUND_WORDS.get(k, k)}' if b > a else f'{a} {SOUND_WORDS.get(k, k)}'
                     for k, a, b in runs)


def _span(a, b):
    return f'{a}-{b}' if b > a else f'{a}'


def day_order(d):
    """'1-5 buzzer 1, 6-30 buzzer 1 + 12 oddball 1, ...': the blocks of a day."""
    if d.sound != 'oddball':
        return f'{_span(1, d.n_trials)} {SOUND_WORDS[d.sound]}'
    parts, start = [], 1
    for b, n in zip(_order(d), (_switch(d), d.n_trials - _switch(d))):
        lead_in = min(_lead_in(d), n)
        if lead_in:
            parts.append(f'{_span(start, start + lead_in - 1)} buzzer {b}')
        if n > lead_in:
            k = n_oddball(n - lead_in, _fraction(d))
            mix = (f'oddball {b}' if k == n - lead_in else
                   f'buzzer {b} + {k} oddball {b}')
            parts.append(f'{_span(start + lead_in, start + n - 1)} {mix}')
        start += n
    return ', '.join(parts)


def order_strip(d):
    """'.....o.oo. ...' per trial: . buzzer only, o oddball, | the switch of buzzer."""
    out = ''
    for i, s in enumerate(day_sounds(d)):
        if d.sound == 'oddball' and i and i == _switch(d):
            out += ' | '
        elif i and i % 10 == 0:
            out += ' '
        out += 'o' if s.startswith('oddball') else '.'
    return out


def schedule_overview(schedule, mice):
    rows = []
    for d in schedule:
        light = d.light or '-'
        if d.light:
            light += ' (trial start)' if d.laser_at == 'trial_start' else ' (sound)'
        sound = _sound_word(d)
        if d.sound == 'oddball':
            sound += f' ({_fraction(d):.0%})'
        rows.append({'day': d.label, 'sound': sound, 'light': light,
                     'trials': d.n_trials, '~duration': _duration(d.n_trials),
                     'trial order': day_order(d)})
    width = max(len(d.label) for d in schedule)
    strips = '\n'.join(f'  {d.label.ljust(width)}  {order_strip(d)}' for d in schedule)
    legend = [
        'Every trial: a sound during the sound event, no odor and no valve switching. '
        '1 = buzzer A, 2 = buzzer B',
        'oddball x>y (z%): buzzer x in the first half, buzzer y in the second; each half starts '
        'with lead-in trials of its buzzer alone, then z% of the trials get the oddball, mixed '
        f'with buzzer-only trials (at most {MAX_RUN} of the same in a row, more of the frequent '
        'kind when the fraction is too far from 50% for that)',
        'light: stim / inhibit on every trial, laser bit on in the first event of the trial '
        '(trial start) or during the sound event (sound)',
        f'trial: sound from +{SOUND_ON / 1000:g} to +{SOUND_OFF / 1000:g} s, trial ends at '
        f'+{TRL_END / 1000:g} s',
        f'~duration: trials x ({TRL_END // 1000} s trial + {_expected_iti(MEAN_ITI) / 1000:.1f} s '
        f'mean ITI; MEAN_ITI = {MEAN_ITI / 1000:g} s drawn within '
        f'{ITI_RANGE[0] // 1000}-{ITI_RANGE[1] // 1000} s)',
    ]
    return (f"SOUND SCHEDULE, the same for {', '.join(mice)} (only the ITIs differ per mouse)."
            f"\n\n{_table(rows)}\n\nTrial by trial (. buzzer only, o oddball, | switch to "
            f"the second buzzer, groups of 10):\n{strips}\n\n" + '\n'.join(legend) + '\n')


def schedule_table(schedule):
    """One row per day and trial, the same for every mouse."""
    return pd.DataFrame([{'day': d.label, 'trial': t, 'sound': s, 'light': d.light or '',
                          'laser_at': d.laser_at, 'mean_iti_ms': MEAN_ITI}
                         for d in schedule
                         for t, s in enumerate(day_sounds(d), 1)])


def _script_path():
    """This file, also when run in the VS Code interactive window (no __file__ there, but
    __vsc_ipynb_file__). Checked before anything is written, so files never go without it."""
    path = globals().get('__file__') or globals().get('__vsc_ipynb_file__')
    if not path or not Path(path).is_file():
        raise SystemExit("Can't find this script to save a copy of it, nothing was written. Run "
                         "the whole file: 'Run Python File' or python "
                         "experiment_file_generator_sounds.py")
    return Path(path)


def main(output_dir=OUTPUT_DIR, dry_run=False, overwrite=False, mice=MICE, schedule=SCHEDULE,
         order=None):
    output_dir = Path(output_dir)
    errors = check_schedule(schedule, mice)
    if errors:
        raise SystemExit('The schedule has problems, nothing was written:\n  ' + '\n  '.join(errors))
    # Which buzzer goes in which half (asked here, so it's in the overview, csv and .mat)
    schedule = ask_buzzer_order(schedule, order)
    errors = check_schedule(schedule, mice)
    if errors:
        raise SystemExit('The schedule has problems, nothing was written:\n  ' + '\n  '.join(errors))
    overview = schedule_overview(schedule, mice)
    print('\n' + overview)
    if dry_run:
        return
    script = _script_path()
    output_dir.mkdir(parents=True, exist_ok=True)

    schedule_csv = output_dir / f'schedule_{mice[0]}-{mice[-1]}.csv'
    schedule_txt = schedule_csv.with_suffix('.txt')
    # A copy of this script as it was run, so the files can always be traced back to the
    # exact settings and code. (Arguments given to main() itself are not in it.)
    script_copy = output_dir / script.name
    outputs = [schedule_csv, schedule_txt, script_copy]
    outputs += [output_dir / f'{d.label}_{mouse}{ext}'
                for mouse in mice for d in schedule for ext in ('.txt', '.mat')]

    # Existing files may have been used in a recording, so never lose them
    existing = [p for p in outputs if p.exists()]
    if existing and not overwrite:
        raise SystemExit(f'{len(existing)} files already exist in {output_dir}, nothing was written '
                         f'(--overwrite moves them away first):\n  '
                         + '\n  '.join(p.name for p in existing))
    if existing:
        replaced = output_dir / f'replaced_{datetime.now():%Y%m%d_%H%M%S}'
        replaced.mkdir()
        for p in existing:
            p.rename(replaced / p.name)
        print(f'Moved {len(existing)} existing files to {replaced}')

    for mouse in mice:
        for d in schedule:
            experiment_txt_gen_sounds(d.n_trials, MEAN_ITI, output_dir / f'{d.label}_{mouse}',
                                      _rng(mouse, d.label, 'trials'), d.sound, d.light,
                                      d.laser_at, _switch(d), _lead_in(d), _fraction(d),
                                      _sound_seed(d.label), _order(d))
    schedule_table(schedule).to_csv(schedule_csv, index=False)
    schedule_txt.write_text(overview, encoding='utf-8')
    shutil.copy2(script, script_copy)
    print(f'The schedule is saved in "{schedule_txt}" (overview) and "{schedule_csv}" (every '
          f'trial), the script that made them in "{script_copy}"')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--dry-run', action='store_true', help='print the plan, write nothing')
    ap.add_argument('--overwrite', action='store_true',
                    help='move existing files to replaced_<time>/ and write new ones')
    ap.add_argument('--output-dir', default=OUTPUT_DIR)
    ap.add_argument('--order', type=str.upper, choices=['AB', 'BA', 'AA', 'BB'],
                    help='buzzer of the first and second half on oddball days without '
                         'buzzer_order (e.g. BA), instead of asking')
    # parse_known_args: an interactive window (Jupyter) adds its own --f=<kernel>.json
    args, _ = ap.parse_known_args()
    main(args.output_dir, args.dry_run, args.overwrite, order=args.order)
