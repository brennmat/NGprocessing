#!/usr/bin/env python3
"""
Process a 3He-ingrowth (tritium) run from the raw *.3H files.

The program is interactive: it asks you to decide which measurements to use, what
an acceptable blank is and how to correct samples with excess He. All answers are
saved in <run>_decisions.json, and the whole session in <run>_log_<time>.txt.

The calibration data (4He and 3He amounts of the standard, shot number and
depletion factor per shot) are read from the raw files.

    python3 /path/to/process_3H.py TR293         (interactive)
    python3 /path/to/process_3H.py TR293 --replay TR293_decisions.json

The output files are written to the current folder (or to --outdir).
"""

import argparse
import copy
import csv
import hashlib
import json
import math
import re
import statistics as st
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

VERSION = "6.0.0"      # increase whenever a change can alter results

# --------------------------------------------------------------------------
# Constants
# --------------------------------------------------------------------------
AIR_RATIO = 1.384e-6             # 3He/4He of air


@dataclass
class Meas:
    name: str
    step: int
    typ: str                 # S, B, C, C2 or X
    date: str
    cal: int
    he4: float
    e_he4: float
    he3: float
    e_he3: float
    lab_code: str = ""
    sample: str = ""
    n_points: int = 0        # number of 3He peak readings
    std_he4_header: float = None
    std_he3_header: float = None
    bottle: int = 0
    depletion_header: float = None
    sha256: str = ""
    flag: str = ""           # blank decision: u, x, m
    ratio: float = None      # 3He/4He of excess He (None: air)
    e_ratio: float = None    # its uncertainty, for a ratio other than air
    note: str = ""
    method: str = ""         # blank correction method
    # results
    net_he4: float = None
    e_net_he4: float = None
    net_he3: float = None
    e_net_he3: float = None
    q_he4: float = None
    e_q_he4: float = None
    q_he3: float = None
    e_q_he3: float = None
    tri: float = None
    e_tri: float = None


# --------------------------------------------------------------------------
# Step 1: read the raw files
# --------------------------------------------------------------------------
def read_input(folder):
    """Return {file name: content as bytes} for all *.3H files in a folder."""
    folder = Path(folder)
    if not folder.is_dir():
        sys.exit(f"Not a folder: {folder}")
    files = {p.name: p.read_bytes() for p in folder.iterdir()
             if p.suffix.upper() == ".3H" and not p.name.startswith("._")}
    if not files:
        sys.exit(f"No *.3H files in {folder}")
    return files


def parse_file(name, data):
    text = data.decode(errors="replace").replace("\r\n", "\n")
    m = re.match(r".*?([SBC])(\d+)\.3H$", name, re.I)
    if not m:
        sys.exit(f"Unexpected file name: {name}")
    typ, step = m[1].upper(), int(m[2])

    def find(pattern, what):
        hits = re.findall(pattern, text, re.M)
        if not hits:
            sys.exit(f"{name}: no {what} found")
        return hits[-1]

    he4 = find(r"^FINAL\s+HE4F4\s+(\S+)\s+(\S+)\s+A\b", "FINAL HE4F4")
    he3 = find(r"^FINAL\s+HE3C\s+(\S+)\s+(\S+)\s+Hz\b", "FINAL HE3C")
    r = Meas(
        name=name, step=step, typ=typ,
        date=find(r"^run\s+\S+\s+(\d\d\.\d\d\.\d\d)", "run date"),
        cal=int(find(r"^bottle\s+\d+\s+cal\s+(\d+)", "calibration number")),
        he4=float(he4[0]), e_he4=float(he4[1]),
        he3=float(he3[0]), e_he3=float(he3[1]),
        n_points=len(re.findall(r"^PEAK\s+HE3C\s", text, re.M)),
    )
    r.sha256 = hashlib.sha256(data).hexdigest()   # same as "sha256sum <file>"
    bottle = find(r"^bottle\s+(\d+)\s+cal\s+\d+\s+(\S+)", "pipette data")
    r.bottle, r.depletion_header = int(bottle[0]), float(bottle[1])
    stickers = [s.strip() for s in re.findall(r"^sticker\s+(.*)$", text, re.M)]
    if typ == "S" and len(stickers) >= 2:
        r.lab_code, r.sample = stickers[0], stickers[1]
    for isotope, attribute in (("4", "std_he4_header"), ("3", "std_he3_header")):
        std = re.search(rf"^standard\s+he\s*{isotope}\s+(\S+)", text, re.M | re.I)
        if std:
            setattr(r, attribute, float(std[1]))
    return r


# --------------------------------------------------------------------------
# Step 2: blank statistics
# --------------------------------------------------------------------------
def blank_stats(meas):
    good = [r for r in meas if r.typ == "B" and r.flag not in ("u", "x")]
    if len(good) < 2:
        raise ValueError("at least two good blanks are needed")
    return dict(
        n=len(good),
        he4=st.mean(r.he4 for r in good),      # mean 4He of good blanks
        sd_he4=st.stdev(r.he4 for r in good),
        he3=st.mean(r.he3 for r in good),    
        sd_he3=st.stdev(r.he3 for r in good),
    )


# --------------------------------------------------------------------------
# Step 3: calibration
# --------------------------------------------------------------------------
def standard_amounts(raw):
    """ccSTP of 4He and 3He in the standard at cal #0, from the calibration files."""
    amounts = {}
    for gas in ("he4", "he3"):
        values = {getattr(r, f"std_{gas}_header") for r in raw if r.typ == "C"}
        if len(values) != 1 or None in values:
            sys.exit(f"The calibration files do not give one common standard {gas} "
                     f"amount: {values}")
        amounts[gas] = values.pop()
    return amounts


def calibration(meas, bl, std):
    cals = [r for r in meas if r.typ in ("C", "C2")]
    if len(cals) < 2:
        raise ValueError("at least two calibrations are needed")

    def at_cal0(r, signal):
        f = r.depletion_header ** r.cal
        if r.typ == "C2":
            f += r.depletion_header ** (r.cal + 1)
        return signal / f

    out = {"n": len(cals), "list": []}
    for r in cals:
        out["list"].append((r, at_cal0(r, r.he4), at_cal0(r, r.he3)))
    for key, idx, std, sd_blank in (("he4", 1, std["he4"], bl["sd_he4"]),
                                    ("he3", 2, std["he3"], bl["sd_he3"])):
        v = [c[idx] for c in out["list"]]
        mean, sd = st.mean(v), st.stdev(v)
        net = mean - bl[key]                      # blank-corrected signal at cal #0
        err = math.hypot(sd, sd_blank)            # calibration scatter and blank scatter
        factor = std / net                        # ccSTP per signal unit
        out[key] = dict(mean=mean, sd=sd, net=net, err=err,
                        factor=factor, e_factor=factor * err / net)
    return out


# --------------------------------------------------------------------------
# Step 4: blank correction of the samples
# --------------------------------------------------------------------------
def choose_method(meas, i):
    """Choose the correction from the flags of the following blank(s)."""
    b1 = meas[i + 1] if i + 1 < len(meas) else None
    b2 = meas[i + 2] if i + 2 < len(meas) else None
    if b1 is None or b1.typ != "B":
        return "S-mB"
    if b1.flag == "":
        return "S-B1"
    if b1.flag in ("x", "m"):
        return "S-mB"
    # b1 is flagged "u"
    if b2 is None or b2.typ != "B":
        return "S+B1-2mB"
    if b2.flag in ("x", "m"):
        return "S+B1-2mB"
    if b2.flag == "u":
        return "S+B1+B2-3mB"
    return "S+B1-2B2"


def blank_correct(meas, i, bl):
    s = meas[i]
    s.method = choose_method(meas, i)
    b1 = meas[i + 1] if i + 1 < len(meas) else None
    b2 = meas[i + 2] if i + 2 < len(meas) else None
    for gas in ("he4", "he3"):
        val = lambda r: getattr(r, gas)
        err = lambda r: getattr(r, "e_" + gas)
        mb, sd = bl[gas], bl["sd_" + gas]
        if s.method == "S-B1":
            v = val(s) - val(b1)
            e = math.hypot(err(s), err(b1))
        elif s.method == "S-mB":
            v = val(s) - mb
            e = math.hypot(err(s), sd)
        elif s.method == "S+B1-2mB":
            v = val(s) + val(b1) - 2 * mb
            e = math.sqrt(err(s)**2 + err(b1)**2 + 4 * sd**2)
        elif s.method == "S+B1-2B2":
            v = val(s) + val(b1) - 2 * val(b2)
            e = math.sqrt(err(s)**2 + err(b1)**2 + 4 * err(b2)**2)
        else:  # S+B1+B2-3mB
            v = val(s) + val(b1) + val(b2) - 3 * mb
            e = math.sqrt(err(s)**2 + err(b1)**2 + err(b2)**2 + 9 * sd**2)
        setattr(s, "net_" + gas, v)
        setattr(s, "e_net_" + gas, e)


# --------------------------------------------------------------------------
# Step 5: convert to ccSTP and correct for residual He
# --------------------------------------------------------------------------
def to_amounts(s, cal):
    for gas in ("he4", "he3"):
        f, ef = cal[gas]["factor"], cal[gas]["e_factor"]
        net, e_net = getattr(s, "net_" + gas), getattr(s, "e_net_" + gas)
        q = f * net
        # same as sqrt((ef/f)^2 + (e_net/net)^2) * |q|, but safe for net = 0
        setattr(s, "q_" + gas, q)
        setattr(s, "e_q_" + gas, math.hypot(ef * net, f * e_net))


def residual_he_correction(s):
    """Subtract the 3He that came with the 4He of the sample (none if 4He <= 0)."""
    ratio = AIR_RATIO if s.ratio is None else s.ratio
    he4 = max(s.q_he4, 0.0)
    s.tri = s.q_he3 - ratio * he4
    if s.q_he4 < 0:
        s.e_tri = s.e_q_he3
    else:
        e_ratio = 0.0 if s.ratio is None else s.e_ratio
        s.e_tri = math.sqrt(s.e_q_he3**2 + (ratio * s.e_q_he4)**2 + (he4 * e_ratio)**2)


# --------------------------------------------------------------------------
# Apply the user's decisions and calculate
# --------------------------------------------------------------------------
def new_decisions():
    return {"limits": {"he3_blank": None, "he4_blank": None},
            "standard": None,    # {"he4": ccSTP, "he3": ccSTP} at cal #0
            "as_blank": [], # steps named as sample, but used as blank
            "flags": {},    # step -> {"flag": "", "u", "x", "m", "X", "c2"}
            "ratios": {}}   # step -> {"ratio": None (air) or value}


def apply_decisions(raw, dec):
    meas = copy.deepcopy(raw)
    by_step = {str(r.step): r for r in meas}
    for step in dec["as_blank"]:
        by_step[str(step)].typ = "B"
    for step, d in dec["flags"].items():
        r, flag = by_step[step], d["flag"]
        r.note = d.get("comment", "")
        if flag == "X":
            r.typ = "X"
        elif flag == "c2" and r.typ == "C":
            r.typ = "C2"
        elif flag in ("u", "x", "m", "") and r.typ == "B":
            r.flag = flag
        elif flag:
            raise ValueError(f"flag '{flag}' is not valid for {r.name}")
    for step, d in dec["ratios"].items():
        r = by_step[step]
        r.ratio = d["ratio"]
        r.e_ratio = d.get("error")
        if r.ratio is not None and r.e_ratio is None:
            if r.ratio != AIR_RATIO:
                raise ValueError(f"step {step}: the ratio has no uncertainty")
            r.e_ratio = 0.0
        r.note = d.get("comment", "") or r.note
    return meas


def process(raw, dec):
    meas = apply_decisions(raw, dec)
    bl = blank_stats(meas)
    cal = calibration(meas, bl, dec["standard"])
    for i, r in enumerate(meas):
        if r.typ == "S":
            if not r.lab_code:
                raise ValueError(f"{r.name} has no lab code: ignore it or use it as blank")
            blank_correct(meas, i, bl)
            to_amounts(r, cal)
            residual_he_correction(r)
    return meas, bl, cal


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def robust_limit(values):
    med = st.median(values)
    return med + 2 * 1.4826 * st.median(abs(v - med) for v in values)


def air_signal_ratio(cal, std):
    """Ion beam ratio 3He [Hz] / 4He [A] expected for air: the ratio measured in the
    calibrations (blank-corrected), scaled from the standard's 3He/4He to that of air."""
    measured = cal["he3"]["net"] / cal["he4"]["net"]
    return measured * AIR_RATIO / (std["he3"] / std["he4"])


def blank_warnings(r, max_he3, max_he4, air):
    """Reasons to look at a blank."""
    w = []
    if abs(r.he4) > max_he4:
        w.append("4He high: air leak or incomplete extraction?")
    if abs(r.he3) > max_he3:
        w.append("3He blank high")
    if abs(r.he3 - r.he4 * air) > max_he3:
        w.append("incomplete extraction?")
    return w


def make_report(run, meas, bl, cal, dec):
    max_he3 = dec["limits"]["he3_blank"]
    max_he4 = dec["limits"]["he4_blank"]
    std = dec["standard"]
    out = []
    p = out.append
    blanks = [r for r in meas if r.typ == "B"]
    samples = [r for r in meas if r.typ == "S"]

    p(f"Run {run}: {len(samples)} samples, {len(blanks)} blanks, {cal['n']} calibrations")

    p(f"Standard at cal #0: 4He {std['he4']:.6e} ccSTP, 3He {std['he3']:.6e} ccSTP")

    p("\nBLANKS")
    p(f"  limits used: 3He {max_he3:g} Hz, 4He {max_he4:g} A")
    p(f"  median + 2 scaled MAD of this run: 3He "
      f"{robust_limit([r.he3 for r in blanks]):.2f} Hz, 4He "
      f"{robust_limit([r.he4 for r in blanks]):.2e} A")
    p("  step  3He [Hz]  4He [A]    flag  warnings")
    for r in blanks:
        w = blank_warnings(r, max_he3, max_he4, air_signal_ratio(cal, std))
        p(f"  {r.step:4d}  {r.he3:8.3f}  {r.he4:9.2e}  {r.flag or '-':4s}  {', '.join(w)}")
    p(f"  air in ion beam units (from the calibrations): "
      f"{air_signal_ratio(cal, std):.4g} Hz/A")
    p(f"  mean of {bl['n']} good blanks: 3He {bl['he3']:.3f} +/- {bl['sd_he3']:.3f} Hz, "
      f"4He {bl['he4']:.2e} +/- {bl['sd_he4']:.2e} A")

    p("\nCALIBRATIONS (signals referred to cal #0)")
    p("  step  cal#  4He [A]     3He [Hz]  points")
    for r, he4, he3 in cal["list"]:
        p(f"  {r.step:4d}  {r.cal:4d}  {he4:10.4e}  {he3:8.2f}  {r.n_points:4d}")
    for gas, unit in (("he4", "A"), ("he3", "Hz")):
        c = cal[gas]
        p(f"  {gas}: mean {c['mean']:.5g} {unit}, scatter {100 * c['sd'] / c['mean']:.2f} %, "
          f"factor {c['factor']:.5g} +/- {c['e_factor']:.2g} ccSTP/{unit}")

    p("\nSAMPLES (tritiogenic 3He)")
    p("  step  lab code       method       3He [ccSTP]  error     err %  He corr %")
    warnings = []
    for r in samples:
        corr = 100 * (r.q_he3 - r.tri) / r.tri
        p(f"  {r.step:4d}  {r.lab_code:13s}  {r.method:11s}  {r.tri:11.4e}  "
          f"{r.e_tri:8.2e}  {abs(100 * r.e_tri / r.tri):5.1f}  {corr:8.1f}")
        rel_error = abs(100 * r.e_tri / r.tri)
        if abs(corr) > rel_error:
            warnings.append(
                f"step {r.step} ({r.lab_code}): He correction ({corr:.1f} %) is larger than "
                f"the error ({rel_error:.1f} %), so the ratio matters; used: "
                f"{'air' if r.ratio is None else f'{r.ratio:.4g} +/- {r.e_ratio:.2g}'}")
        if r.tri <= 0:
            warnings.append(f"step {r.step} ({r.lab_code}): result is not positive")

    for r in meas:
        if r.typ == "X":
            warnings.append(f"step {r.step} ({r.name}) ignored: {r.note or 'flag X'}")
    steps = [r.step for r in meas]
    gaps = sorted(set(range(min(steps), max(steps) + 1)) - set(steps))
    if gaps:
        warnings.append(f"missing step numbers: {gaps}")
    for v in sorted({r.std_he3_header for r in meas if r.std_he3_header}):
        if abs(v / std["he3"] - 1) > 1e-6:
            warnings.append(f"3He standard from decisions file differs: raw files give {v:.6e} ccSTP, "
                            f"{std['he3']:.6e} was used ({100 * (std['he3'] / v - 1):+.2f} %)")

    if len({r.bottle for r in meas}) > 1:
        warnings.append("more than one calibration pipette (bottle) number in this run")
    if len({r.depletion_header for r in meas}) > 1:
        warnings.append("the raw files contain different depletion factors")

    p("\nWARNINGS")
    out.extend(f"  {w}" for w in warnings or ["none"])
    return "\n".join(out) + "\n"


def fingerprint(meas):
    return hashlib.sha256("".join(
        r.name + r.sha256 for r in sorted(meas, key=lambda r: r.name)
    ).encode()).hexdigest()[:16]


def provenance(raw, args, dec):
    lim = dec["limits"]
    out = ["\nPROCESSING RECORD",
           f"  process_3H.py version {VERSION}, run on {datetime.now():%Y-%m-%d %H:%M}",
           f"  input: {Path(args.input).name}, {len(raw)} raw files, "
           f"fingerprint {fingerprint(raw)}",
           f"  decisions: {'replayed from ' + Path(args.replay).name if args.replay else 'entered interactively'}",
           f"  blank limits: 3He {lim['he3_blank']:g} Hz, 4He {lim['he4_blank']:g} A",
           f"  standard at cal #0: 4He {dec['standard']['he4']:.6e} ccSTP, "
           f"3He {dec['standard']['he3']:.6e} ccSTP",
           "  depletion factor per shot (raw files): "
           + ", ".join(str(v) for v in sorted({r.depletion_header for r in raw})),
           f"  constants: AIR_RATIO={AIR_RATIO:g}"]
    if dec["as_blank"]:
        out.append(f"  samples used as blanks: steps {dec['as_blank']}")
    for title, key, value in (("flags", "flags", "flag"), ("He ratios", "ratios", "ratio")):
        out.append(f"  {title}:" + ("" if dec[key] else " none"))
        for step, d in sorted(dec[key].items(), key=lambda x: int(x[0])):
            v = d[value]
            v = ("keep" if v == "" else "air" if v is None else v)
            if d.get("error") is not None:
                v = f"{v} +/- {d['error']:.3g}"
            out.append(f"    step {step}: {v}  {d.get('comment', '')}".rstrip())
    return "\n".join(out) + "\n"


# --------------------------------------------------------------------------
# Log file: everything printed and typed
# --------------------------------------------------------------------------
class Transcript:
    """Pass output on to the terminal and keep a copy for the log file."""

    def __init__(self, stream):
        self.stream, self.parts = stream, []

    def write(self, text):
        self.parts.append(text)
        return self.stream.write(text)

    def flush(self):
        self.stream.flush()

    def record(self, text):
        self.parts.append(text)

    def text(self):
        return "".join(self.parts)


# --------------------------------------------------------------------------
# Interactive session
# --------------------------------------------------------------------------
def ask(prompt):
    try:
        answer = input(prompt).strip()
    except (EOFError, KeyboardInterrupt):
        sys.exit("\nAborted, nothing written.")
    if sys.stdin.isatty():
        sys.stdout.record(answer + "\n")   # already visible on the terminal
    else:
        print(answer)
    return answer


def ask_choice(prompt, choices):
    while True:
        a = ask(f"{prompt} [{'/'.join(choices)}]: ")
        if a in choices:
            return a
        print("  Please type one of: " + ", ".join(choices))


def ask_number(prompt, options=None):
    """Return the value of a typed option key, or a positive number typed by the user."""
    options = options or {}
    while True:
        a = ask(prompt)
        if a in options:
            return options[a]
        try:
            v = float(a)
            if v > 0 and math.isfinite(v):
                return v
        except ValueError:
            pass
        keys = ", ".join(k or "Enter" for k in options)
        print("  Please type a positive number" + (f" or: {keys}" if keys else "") + ".")


def ask_step(prompt, steps):
    while True:
        a = ask(prompt)
        if a == "":
            return None
        if a.isdigit() and int(a) in steps:
            return int(a)
        print("  Not a valid step number here: " + ", ".join(map(str, steps)))


def title(text):
    print(f"\n{'=' * 72}\n{text}\n{'=' * 72}")


def try_set(raw, dec, key, step, value):
    """Store a decision, unless it makes the calculation impossible."""
    old = dec[key].get(str(step))
    dec[key][str(step)] = value
    try:
        meas = apply_decisions(raw, dec)
        calibration(meas, blank_stats(meas), dec["standard"])
        return True
    except ValueError as e:
        print(f"  Not possible: {e}.")
        if old is None:
            del dec[key][str(step)]
        else:
            dec[key][str(step)] = old
        return False


def stage_measurements(raw, dec):
    title("1. Measurements")

    def show():
        meas = apply_decisions(raw, dec)
        print("  step  type  date      cal#  3He [Hz]   +/-       4He [A]     +/-       "
              "3He     lab code / sample")
        print(f"{'':73s}readings")
        for r in meas:
            label = f"{r.lab_code} {r.sample}".strip()
            print(f"  {r.step:4d}  {r.typ:4s}  {r.date}  {r.cal:4d}  {r.he3:8.3f}  "
                  f"{r.e_he3:6.3f}  {r.he4:10.3e}  {r.e_he4:8.1e}  {r.n_points:5d}     "
                  f"{label}".rstrip())

    show()
    for r in raw:
        if r.typ == "S" and not r.lab_code:
            print(f"\nStep {r.step} ({r.name}) is named as a sample but has no lab code.")
            a = ask_choice("  i = ignore it, b = use it as a blank", ["i", "b"])
            comment = ask("  Reason (optional): ")
            dec["flags"].pop(str(r.step), None)
            if r.step in dec["as_blank"]:
                dec["as_blank"].remove(r.step)
            if a == "i":
                dec["flags"][str(r.step)] = {"flag": "X", "comment": comment}
            else:
                dec["as_blank"].append(r.step)


def blank_effect(raw, dec, step):
    """Show how each choice for a blank changes the sample(s) depending on it."""
    meas = apply_decisions(raw, dec)
    i = next(k for k, r in enumerate(meas) if r.step == step)
    affected = []
    if i >= 1 and meas[i - 1].typ == "S":
        affected.append(i - 1)
    elif i >= 2 and meas[i - 1].typ == "B" and meas[i - 2].typ == "S":
        affected.append(i - 2)
    if not affected:
        print("  No sample is corrected with this blank directly (it only enters the mean).")
        return
    s_step = meas[affected[0]].step
    print(f"  Effect on sample step {s_step} ({meas[affected[0]].lab_code}), "
          "blank-corrected 3He signal:")
    for flag, label in (("", "k keep"), ("u", "u incomplete extr."),
                        ("x", "x discard"), ("m", "m mean blank")):
        trial = copy.deepcopy(dec)
        trial["flags"][str(step)] = {"flag": flag}
        try:
            m = apply_decisions(raw, trial)
            blank_correct(m, affected[0], blank_stats(m))
        except ValueError as e:
            print(f"    {label:20s} not possible: {e}")
            continue
        s = m[affected[0]]
        print(f"    {label:20s} {s.method:12s} {s.net_he3:8.3f} +/- {s.e_net_he3:.3f} Hz")


def current_air_ratio(raw, dec):
    meas = apply_decisions(raw, dec)
    cal = calibration(meas, blank_stats(meas), dec["standard"])
    return air_signal_ratio(cal, dec["standard"])


def blank_ratios(raw, dec, step):
    """Compare 3He/4He of a blank with air and with the gas measured before it."""
    meas = apply_decisions(raw, dec)
    air = current_air_ratio(raw, dec)
    blanks = [r for r in meas if r.typ == "B"]
    i = next(k for k, r in enumerate(meas) if r.step == step)
    b = meas[i]

    def typical(gas):
        values = [getattr(r, gas) for r in blanks]
        median = st.median(values)
        return median, 1.4826 * st.median(abs(v - median) for v in values)

    (med3, mad3), (med4, mad4) = typical("he3"), typical("he4")

    def line(label, he3, he4, e_he3=None, e_he4=None):
        x_air = he3 / he4 / air
        text = f"    {label:38s} {x_air * AIR_RATIO:9.2e}  {x_air:6.1f}"
        if e_he3 is not None:
            error = math.hypot(e_he3 / he4, he3 * e_he4 / he4 ** 2) / air
            text += f" +/- {error:.1f}"
        print(text)

    print("  3He/4He from the ion beam ratios, scaled with the calibrations:")
    print(f"    {'':38s} {'3He/4He':>9s}  {'x air':>6s}")
    print(f"    {'air':38s} {AIR_RATIO:9.2e}  {1:6.1f}")
    if b.he4 > 0:
        line("this blank, total", b.he3, b.he4)
    excess3, excess4 = b.he3 - med3, b.he4 - med4
    e3, e4 = math.hypot(b.e_he3, mad3), math.hypot(b.e_he4, mad4)
    if excess4 > 2 * e4:
        line("this blank, excess over median blank", excess3, excess4, e3, e4)
    else:
        print("    this blank has no clear 4He excess over the median blank")
    before = next((r for r in reversed(meas[:i]) if r.typ in ("S", "C", "C2")), None)
    if before is not None and before.he4 > med4:
        kind = "sample" if before.typ == "S" else "calibration"
        line(f"gas before: {kind} step {before.step}",
             before.he3 - med3, before.he4 - med4)
    print("  If the blank 3He/4He differs from air, this points to incomplete extraction.")


def decide_blank(raw, dec, step):
    blank_ratios(raw, dec, step)
    blank_effect(raw, dec, step)
    while True:
        a = ask_choice("  Decision: k = keep, u = incomplete extraction, x = discard, "
                       "m = use mean blank", ["k", "u", "x", "m"])
        comment = ask("  Reason (optional): ")
        flag = "" if a == "k" else a
        if try_set(raw, dec, "flags", step, {"flag": flag, "comment": comment}):
            return


BLANK_GUIDANCE = """
HOW TO CHOOSE A BLANK LIMIT
  The limit changes no result by itself. It selects the blanks you will be asked
  to judge; you decide what happens to each of them.
  - Find the group of normal, low blanks and put the limit just above it. Look for
    a gap in the sorted values.
  - The default is "median + 2 MAD": a few high blanks hardly move it.
    (MAD = median absolute deviation: scatter that outliers hardly affect.)
    Mean and standard deviation are pulled up by the very blanks you want to find.
  - Do not cut into the normal scatter: removing the higher normal blanks makes
    the mean blank too low.
  - Compare with the blank level you know from earlier runs. If all blanks of this
    run are high, a limit derived from this run will not show it."""


def choose_blank_limit(label, unit, gas, blanks, samples):
    fmt = (lambda v: f"{v:.3f}") if gas == "he3" else (lambda v: f"{v:.2e}")
    values = sorted(getattr(r, gas) for r in blanks)
    median = st.median(values)
    mad = 1.4826 * st.median(abs(v - median) for v in values)
    robust = float(f"{robust_limit(values):.3g}")

    def above(limit):
        return sum(abs(v) > limit for v in values)

    print(f"\n{label} BLANKS [{unit}], {len(values)} measurements, sorted:")
    for k in range(0, len(values), 8):
        print("    " + "  ".join(fmt(v) for v in values[k:k + 8]))
    print(f"  median {fmt(median)}   MAD {fmt(mad)}   (robust)")
    print(f"  mean   {fmt(st.mean(values))}   std. dev. {fmt(st.stdev(values))}   "
          "(sensitive to high blanks)")
    print(f"  smallest value {fmt(values[0])}, largest {fmt(values[-1])}")
    if samples:
        signal = [getattr(r, gas) for r in samples]
        print(f"  for comparison, sample signals: {fmt(min(signal))} to {fmt(max(signal))}")
    print("  possible limits:                 value       blanks above")
    for name, value in (("median + 2 MAD", median + 2 * mad),
                        ("median + 3 MAD", median + 3 * mad),
                        ("median + 5 MAD", median + 5 * mad)):
        print(f"    {name:28s} {fmt(value):>10s}   {above(value):6d}")

    while True:
        if robust > 0:
            limit = ask_number(f"{label} limit in {unit}: [Enter] {robust:g} "
                               "(median + 2 MAD), or type a value: ", {"": robust})
        else:
            limit = ask_number(f"{label} limit in {unit}: ")
        within = [v for v in values if abs(v) <= limit]
        high = [r.step for r in blanks if abs(getattr(r, gas)) > limit]
        text = f"  Limit {limit:g} {unit}: {len(within)} blanks within"
        if len(within) > 1:
            text += (f" (mean {fmt(st.mean(within))}, std. dev. "
                     f"{fmt(st.stdev(within))})")
        print(text + (f"; above: step {', '.join(map(str, high))}" if high
                      else "; none above"))
        if ask_choice("  Use this limit?", ["y", "n"]) == "y":
            return limit


def blank_bar(value, values, width=20):
    """Linear bar from zero. If the largest value is extreme (more than twice
    median + 5 MAD), the scale ends there and longer bars are cut off with ">"."""
    top = max(values)
    cap = st.median(values) + 5 * 1.4826 * st.median(
        abs(v - st.median(values)) for v in values)
    if 0 < cap < top / 2:
        top = cap
    if top <= 0:
        return ""
    if value > top:
        return "#" * (width - 1) + ">"
    return "#" * max(0, round(width * value / top))


def stage_blanks(raw, dec):
    title("2. What is an acceptable blank?")
    blanks = [r for r in apply_decisions(raw, dec) if r.typ == "B"]
    air = current_air_ratio(raw, dec)

    def table(max_he3=None, max_he4=None):
        def bar(value, gas):
            return blank_bar(value, [getattr(r, gas) for r in blanks])

        print(f"  step  {'3He [Hz]':30s}   {'4He [A]':30s}   flag")
        for r in blanks:
            flag = dec["flags"].get(str(r.step), {}).get("flag") or "-"
            w = ", ".join(blank_warnings(r, max_he3, max_he4, air)) if max_he3 else ""
            line = (f"  {r.step:4d}  {r.he3:8.3f}  {bar(r.he3, 'he3'):20s}   "
                    f"{r.he4:8.2e}  {bar(r.he4, 'he4'):20s}   {flag:4s} {w}")
            print(line.rstrip())

    table()
    samples = [r for r in apply_decisions(raw, dec) if r.typ == "S"]
    print(BLANK_GUIDANCE)
    max_he3 = choose_blank_limit("3He", "Hz", "he3", blanks, samples)
    max_he4 = choose_blank_limit("4He", "A", "he4", blanks, samples)
    dec["limits"]["he3_blank"], dec["limits"]["he4_blank"] = max_he3, max_he4
    print()
    table(max_he3, max_he4)

    suspicious = [r for r in blanks if blank_warnings(r, max_he3, max_he4, air)]
    if not suspicious:
        print("\nNo blank exceeds the limits.")
    for r in suspicious:
        print(f"\nBlank step {r.step}: 3He {r.he3:.3f} Hz (air-corrected "
              f"{r.he3 - r.he4 * air:.3f} Hz), 4He {r.he4:.2e} A")
        print("  Warnings: " + ", ".join(blank_warnings(r, max_he3, max_he4, air)))
        decide_blank(raw, dec, r.step)

    steps = [r.step for r in blanks]
    while True:
        step = ask_step("\nOther blank step to change (Enter = continue): ", steps)
        if step is None:
            return
        decide_blank(raw, dec, step)


def stage_calibration(raw, dec):
    title("3. Calibrations")

    def show():
        meas = apply_decisions(raw, dec)
        cal = calibration(meas, blank_stats(meas), dec["standard"])
        print("  step  cal#  4He at cal#0 [A]  from mean %   3He at cal#0 [Hz]  from mean %   use")
        used = {r.step: (r, a, b) for r, a, b in cal["list"]}
        for r in meas:
            if r.step in used:
                _, he4, he3 = used[r.step]
                print(f"  {r.step:4d}  {r.cal:4d}  {he4:16.4e}  "
                      f"{100 * (he4 / cal['he4']['mean'] - 1):+11.2f}   {he3:17.2f}  "
                      f"{100 * (he3 / cal['he3']['mean'] - 1):+11.2f}   {r.typ}")
            elif r.step in cal_steps:
                print(f"  {r.step:4d}  {r.cal:4d}  {'ignored':>16s}")

    cal_steps = [r.step for r in raw if r.typ == "C"]
    show()
    while True:
        step = ask_step("\nCalibration step to change (Enter = continue): ", cal_steps)
        if step is None:
            return
        a = ask_choice("  c = one pipette volume, c2 = two volumes, i = ignore",
                       ["c", "c2", "i"])
        comment = ask("  Reason (optional): ")
        flag = {"c": "", "c2": "c2", "i": "X"}[a]
        if try_set(raw, dec, "flags", step, {"flag": flag, "comment": comment}):
            show()


def excess_he_table(raw, dec):
    """Print all samples with their He correction; return the sample records."""
    samples = [r for r in process(raw, dec)[0] if r.typ == "S"]
    print(f"\n  step  lab code        4He [ccSTP]   {'3He/4He used':14s}  {'+/-':8s}  "
          "He corr. [%]  result 3He [ccSTP]  error [%]")
    for r in samples:
        if r.q_he4 < 0:
            ratio = "none (4He<0)"
        elif r.ratio is None:
            ratio = f"{AIR_RATIO:.3e} air"
        else:
            ratio = f"{r.ratio:.3e}"
        error = "" if r.ratio is None or r.q_he4 < 0 else f"{r.e_ratio:.1e}"
        print(f"  {r.step:4d}  {r.lab_code:14s}  {r.q_he4:11.2e}   {ratio:14s}  {error:8s}  "
              f"{100 * (r.q_he3 - r.tri) / r.tri:12.1f}  {r.tri:18.4e}  "
              f"{abs(100 * r.e_tri / r.tri):9.1f}")
    return samples


def ask_uncertainty(ratio):
    """Uncertainty of a ratio, typed as a value or as a percentage of the ratio."""
    while True:
        a = ask("  Uncertainty of this ratio (a value, or percent such as 10%): ")
        try:
            v = float(a.rstrip("% ")) * (ratio / 100 if a.endswith("%") else 1)
            if v >= 0 and math.isfinite(v):
                if v <= ratio * 10:
                    return v
                print("  That is more than ten times the ratio itself. Please check.")
                continue
        except ValueError:
            pass
        print("  Please type a number, e.g. 2e-9 or 10%.")


def decide_ratio(raw, dec, step):
    while True:
        value = ask_number(f"  3He/4He ratio of the excess He: [a] air ({AIR_RATIO:g}), "
                           "or type a value: ", {"a": None})
        if value is not None and not 1e-9 <= value <= 1e-3:
            print("  That is not a plausible 3He/4He ratio (expected e.g. 1.384e-6).")
            continue
        entry = {"ratio": value}
        if value is not None:
            entry["error"] = ask_uncertainty(value)
        trial = copy.deepcopy(dec)
        trial["ratios"][str(step)] = entry
        excess_he_table(raw, trial)
        if ask_choice(f"\n  Accept the new correction of step {step}?", ["y", "n"]) == "y":
            break
    comment = ask("  Reason (optional): ")
    dec["ratios"][str(step)] = dict(entry, comment=comment)


def stage_excess_he(raw, dec):
    title("4. Excess He in blank-corrected samples (incomplete degassing, or air leak)")
    print("The water was degassed before the 3He ingrowth, so a sample should contain\n"
          "almost no 4He. 3He that came with such He is not from tritium and is subtracted.")
    dec["ratios"] = dict(dec["ratios"])
    samples = excess_he_table(raw, dec)
    steps = [r.step for r in samples]
    while True:
        step = ask_step("\nExcess He correction with the 3He/4He ratio shown.\n"
                        "Sample step to use another 3He/4He ratio (Enter = continue): ", steps)
        if step is None:
            return
        s = next(r for r in samples if r.step == step)
        print(f"\nSample step {s.step}: {s.lab_code}  {s.sample}")
        decide_ratio(raw, dec, step)


STAGES = [stage_measurements, stage_blanks, stage_calibration, stage_excess_he]


def interactive(raw, run, std):
    dec = new_decisions()
    dec["standard"] = std
    for stage in STAGES:
        stage(raw, dec)
    while True:
        meas, bl, cal = process(raw, dec)
        title("5. Review")
        print(make_report(run, meas, bl, cal, dec))
        a = ask_choice("w = write results, 1-4 = redo that section, q = quit without writing",
                       ["w", "1", "2", "3", "4", "q"])
        if a == "w":
            return dec
        if a == "q":
            sys.exit("Nothing written.")
        STAGES[int(a) - 1](raw, dec)
        if a != "4":
            # earlier changes alter the He amounts of the samples
            print("\nPlease check the He correction again.")
            stage_excess_he(raw, dec)


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------
def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=";", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="folder with the *.3H files of one run")
    ap.add_argument("--outdir", default=".", help="output folder (default: current folder)")
    ap.add_argument("--run", help="run name (default: name of the folder, e.g. TR293)")
    ap.add_argument("--replay", help="repeat a processing from a saved decisions file")
    args = ap.parse_args()
    started = datetime.now()
    sys.stdout = log = Transcript(sys.stdout)
    print(f"process_3H.py version {VERSION}, started {started:%Y-%m-%d %H:%M:%S}")
    print(f"command: {' '.join(sys.argv[1:])}")

    run = args.run or Path(args.input).resolve().name
    raw = [parse_file(n, t) for n, t in read_input(args.input).items()]
    raw.sort(key=lambda r: r.step)
    if len({r.step for r in raw}) != len(raw):
        sys.exit("Duplicate step numbers: is there more than one run in the input?")

    print("raw files (sha256):")
    for r in raw:
        print(f"  {r.name}  {r.sha256}")

    outdir = Path(args.outdir)
    number = re.sub(r"^\D+", "", run) or run
    ngdb = outdir / f"NGDB_{number}.csv"

    if args.replay:
        dec = json.loads(Path(args.replay).read_text(encoding="utf-8"))
        if dec.get("input_fingerprint") != fingerprint(raw):
            sys.exit("The decisions file belongs to different raw data.")
        if not dec.get("standard"):
            sys.exit("The decisions file is from an older version without standard amounts.")
    else:
        std = standard_amounts(raw)
        print(f"Standard at cal #0: 4He {std['he4']:.6e} ccSTP, 3He {std['he3']:.6e} ccSTP")
        dec = interactive(raw, run, std)
        if ngdb.exists() and ask_choice(f"{ngdb} exists. Overwrite?", ["y", "n"]) == "n":
            sys.exit("Nothing written.")

    try:
        meas, bl, cal = process(raw, dec)
    except ValueError as e:
        sys.exit(f"Cannot process: {e}.")
    report = make_report(run, meas, bl, cal, dec) + provenance(raw, args, dec)

    outdir.mkdir(parents=True, exist_ok=True)
    write_csv(ngdb, ["lab_code_tri", "result_3He_tri", "err_result_3He_tri"],
              [[r.lab_code, f"{r.tri:.5E}", f"{r.e_tri:.5E}"]
               for r in meas if r.typ == "S"])

    cols = ["step", "name", "date", "typ", "cal", "lab_code", "sample", "flag",
            "ratio", "e_ratio", "method", "n_points", "he4", "e_he4", "he3", "e_he3",
            "net_he4", "e_net_he4", "net_he3", "e_net_he3", "q_he4", "e_q_he4",
            "q_he3", "e_q_he3", "tri", "e_tri", "note"]
    write_csv(outdir / f"{run}_details.csv", cols,
              [["" if getattr(r, c) is None else getattr(r, c) for c in cols]
               for r in meas])
    (outdir / f"{run}_report.txt").write_text(report, encoding="utf-8")
    if not args.replay:
        dec.update(tool_version=VERSION, run=run, input_fingerprint=fingerprint(raw))
        (outdir / f"{run}_decisions.json").write_text(
            json.dumps(dec, indent=2) + "\n", encoding="utf-8")

    logfile = outdir / f"{run}_log_{started:%Y%m%d-%H%M%S-%f}.txt"
    if args.replay:
        print("\n" + report)
    else:
        print(provenance(raw, args, dec))   # the report was shown in the review
    print("DATABASE FILE")
    print(ngdb.read_text(encoding="utf-8"))
    print(f"Written to {outdir}/: {ngdb.name}, {run}_details.csv, {run}_report.txt"
          + ("" if args.replay else f", {run}_decisions.json") + f", {logfile.name}")
    logfile.write_text(log.text(), encoding="utf-8")


if __name__ == "__main__":
    main()
