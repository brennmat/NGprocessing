#!/usr/bin/env python3
"""
Process a 3He-ingrowth (tritium) run from the raw *.3H files, following the logic
of the Excel sheet "FINAL 3H". Column letters in the comments refer to that sheet.

The program is interactive: it asks you to decide which measurements to use, what
an acceptable blank is and how to correct samples with excess He. All answers are
saved in <run>_decisions.json, and the whole session in <run>_log_<time>.txt.

The 4He and 3He amounts of the standard are read from the calibration files.

    python3 process_3H.py TR293.zip --outdir results         (interactive)
    python3 process_3H.py TR293.zip --outdir results --replay results/TR293_decisions.json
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
import zipfile
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

VERSION = "3.0.0"      # increase whenever a change can alter results

# --------------------------------------------------------------------------
# Constants, taken from the Excel sheet
# --------------------------------------------------------------------------
DILUTION = 0.999531045           # BE13 depletion factor per calibration shot
AIR_HZ_PER_A = 5.7e12            # O1   3He signal per 4He signal for air
AIR_RATIO = 1.384e-6             # BX4  3He/4He of air
MEAN_AIR_HE = 5e-11              # BY4  ccSTP 4He, used with a manual ratio
# Values offered as choices; the user decides which ones apply
SHEET_RESIDUAL_HE_LIMIT = 2e-10  # BX3  ccSTP 4He
SHEET_HE3_BLANK_LIMIT = 1.5      # P17  Hz
SHEET_HE4_BLANK_LIMIT = 1e-14    # Q17  A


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
    flag: str = ""           # u, x, m  (column U)
    ratio: float = None      # column BY
    note: str = ""
    method: str = ""         # column AF
    # results
    net_he4: float = None    # BA/BB
    e_net_he4: float = None
    net_he3: float = None    # BC/BD
    e_net_he3: float = None
    q_he4: float = None      # BT/BU
    e_q_he4: float = None
    q_he3: float = None      # BV/BW
    e_q_he3: float = None
    tri: float = None        # CB/CC
    e_tri: float = None


# --------------------------------------------------------------------------
# Step 1: read the raw files
# --------------------------------------------------------------------------
def read_input(path):
    """Return {file name: text} for all *.3H files in a folder or zip file."""
    path = Path(path)
    files = {}
    if path.is_dir():
        for p in path.iterdir():
            if p.suffix.upper() == ".3H" and not p.name.startswith("._"):
                files[p.name] = p.read_text(errors="replace")
    elif zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            for n in z.namelist():
                base = n.rsplit("/", 1)[-1]
                if (base.upper().endswith(".3H") and not base.startswith("._")
                        and "__MACOSX" not in n):
                    if base in files:
                        sys.exit(f"File name occurs twice in zip: {base}")
                    files[base] = z.read(n).decode(errors="replace")
    else:
        sys.exit(f"Not a folder or zip file: {path}")
    if not files:
        sys.exit(f"No *.3H files in {path}")
    return files


def parse_file(name, text):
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
    r.sha256 = hashlib.sha256(text.encode()).hexdigest()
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
# Step 2: blank statistics (columns V..AE)
# --------------------------------------------------------------------------
def blank_stats(meas):
    good = [r for r in meas if r.typ == "B" and r.flag not in ("u", "x")]
    if len(good) < 2:
        raise ValueError("at least two good blanks are needed")
    return dict(
        n=len(good),
        he4=st.mean(r.he4 for r in good),      # Y5
        sd_he4=st.stdev(r.he4 for r in good),  # Z13
        he3=st.mean(r.he3 for r in good),      # AD5
        sd_he3=st.stdev(r.he3 for r in good),  # AE13
    )


# --------------------------------------------------------------------------
# Step 3: calibration (columns BF..BS)
# --------------------------------------------------------------------------
def standard_amounts(raw, std_he3=None):
    """ccSTP of 4He and 3He in the standard at cal #0, from the calibration files."""
    amounts = {}
    for gas in ("he4", "he3"):
        if gas == "he3" and std_he3 is not None:
            amounts[gas] = std_he3
            continue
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
        f = DILUTION ** r.cal
        if r.typ == "C2":
            f += DILUTION ** (r.cal + 1)
        return signal / f

    out = {"n": len(cals), "list": []}
    for r in cals:
        out["list"].append((r, at_cal0(r, r.he4), at_cal0(r, r.he3)))
    for key, idx, std, sd_blank in (("he4", 1, std["he4"], bl["sd_he4"]),
                                    ("he3", 2, std["he3"], bl["sd_he3"])):
        v = [c[idx] for c in out["list"]]
        mean, sd = st.mean(v), st.stdev(v)
        net = mean - bl[key]                      # BK5 / BR5
        err = math.hypot(sd, sd_blank)            # BL5 / BS5
        factor = std / net                        # BK11 / BR11
        out[key] = dict(mean=mean, sd=sd, net=net, err=err,
                        factor=factor, e_factor=factor * err / net)
    return out


# --------------------------------------------------------------------------
# Step 4: blank correction of the samples (columns AF..BD)
# --------------------------------------------------------------------------
def choose_method(meas, i):
    """Same decision tree as column AF."""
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
# Step 5: convert to ccSTP (BT..BW) and correct for residual He (CB, CC)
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
    if s.ratio is None:
        if s.q_he4 < 0:
            s.tri, s.e_tri = s.q_he3, s.e_q_he3
        else:
            s.tri = s.q_he3 - AIR_RATIO * s.q_he4
            s.e_tri = math.hypot(s.e_q_he3, AIR_RATIO * s.e_q_he4)
    else:
        s.tri = (s.q_he3 - AIR_RATIO * MEAN_AIR_HE
                 - s.ratio * (s.q_he4 - MEAN_AIR_HE))
        s.e_tri = math.sqrt(s.e_q_he3**2 + (s.ratio * s.e_q_he4)**2
                            + ((AIR_RATIO - s.ratio) / 2 * s.q_he4)**2)


# --------------------------------------------------------------------------
# Apply the user's decisions and calculate
# --------------------------------------------------------------------------
def new_decisions():
    return {"limits": {"he3_blank": None, "he4_blank": None, "residual_he": None},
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
    return med + 3 * 1.4826 * st.median(abs(v - med) for v in values)


def blank_warnings(r, max_he3, max_he4):
    """Columns R, S, T of the sheet."""
    w = []
    if abs(r.he4) > max_he4:
        w.append("air? (4He high)")
    if abs(r.he3) > max_he3:
        w.append("3He blank high")
    if abs(r.he3 - r.he4 * AIR_HZ_PER_A) > max_he3:
        w.append("incomplete extraction?")
    return w


def make_report(run, meas, bl, cal, dec):
    max_he3 = dec["limits"]["he3_blank"]
    max_he4 = dec["limits"]["he4_blank"]
    he_limit = dec["limits"]["residual_he"]
    std = dec["standard"]
    out = []
    p = out.append
    blanks = [r for r in meas if r.typ == "B"]
    samples = [r for r in meas if r.typ == "S"]

    p(f"Run {run}: {len(samples)} samples, {len(blanks)} blanks, {cal['n']} calibrations")

    p(f"Standard at cal #0: 4He {std['he4']:.6e} ccSTP, 3He {std['he3']:.6e} ccSTP")

    p("\nBLANKS")
    p(f"  limits used: 3He {max_he3:g} Hz, 4He {max_he4:g} A")
    p(f"  median + 3 scaled MAD of this run: 3He "
      f"{robust_limit([r.he3 for r in blanks]):.2f} Hz, 4He "
      f"{robust_limit([r.he4 for r in blanks]):.2e} A")
    p("  step  3He [Hz]  4He [A]    flag  warnings")
    for r in blanks:
        w = blank_warnings(r, max_he3, max_he4)
        p(f"  {r.step:4d}  {r.he3:8.3f}  {r.he4:9.2e}  {r.flag or '-':4s}  {', '.join(w)}")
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
        if r.q_he4 > he_limit:
            warnings.append(f"step {r.step} ({r.lab_code}): residual He / air? "
                            f"4He = {r.q_he4:.2e} ccSTP, He correction {corr:.1f} %, "
                            f"ratio: {'air' if r.ratio is None else format(r.ratio, '.4g')}")
        if r.tri <= 0:
            warnings.append(f"step {r.step} ({r.lab_code}): result is not positive")

    for r in meas:
        if r.typ == "X":
            warnings.append(f"step {r.step} ({r.name}) ignored: {r.note or 'flag X'}")
    typical = st.median(r.n_points for r in meas)
    for r in meas:
        if r.typ != "X" and r.n_points < 0.8 * typical:
            warnings.append(f"step {r.step} ({r.name}): only {r.n_points} 3He readings "
                            f"(typical: {typical:g})")
    steps = [r.step for r in meas]
    gaps = sorted(set(range(min(steps), max(steps) + 1)) - set(steps))
    if gaps:
        warnings.append(f"missing step numbers: {gaps}")
    for v in sorted({r.std_he3_header for r in meas if r.std_he3_header}):
        if abs(v / std["he3"] - 1) > 1e-6:
            warnings.append(f"3He standard OVERRIDDEN: raw files give {v:.6e} ccSTP, "
                            f"{std['he3']:.6e} was used ({100 * (std['he3'] / v - 1):+.2f} %)")

    if len({r.bottle for r in meas}) > 1:
        warnings.append("more than one calibration pipette (bottle) number in this run")
    for v in sorted({r.depletion_header for r in meas}):
        if abs(v - DILUTION) > 1e-7:
            warnings.append(f"depletion factor in raw files is {v}, but {DILUTION} is used")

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
           f"  blank limits: 3He {lim['he3_blank']:g} Hz, 4He {lim['he4_blank']:g} A; "
           f"excess He limit {lim['residual_he']:g} ccSTP",
           f"  standard at cal #0: 4He {dec['standard']['he4']:.6e} ccSTP, "
           f"3He {dec['standard']['he3']:.6e} ccSTP",
           f"  constants: DILUTION={DILUTION} "
           f"AIR_HZ_PER_A={AIR_HZ_PER_A:g}",
           f"             AIR_RATIO={AIR_RATIO:g} MEAN_AIR_HE={MEAN_AIR_HE:g}"]
    if dec["as_blank"]:
        out.append(f"  samples used as blanks: steps {dec['as_blank']}")
    for title, key, value in (("flags", "flags", "flag"), ("He ratios", "ratios", "ratio")):
        out.append(f"  {title}:" + ("" if dec[key] else " none"))
        for step, d in sorted(dec[key].items(), key=lambda x: int(x[0])):
            v = d[value]
            v = ("keep" if v == "" else "air" if v is None else v)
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


def ask_number(prompt, options):
    """options: {key: value}. Returns a listed value or a number typed by the user."""
    while True:
        a = ask(prompt)
        if a in options:
            return options[a]
        try:
            v = float(a)
            if v > 0 and math.isfinite(v):
                # a single digit is more likely a mistyped menu key
                if not (a.isdigit() and len(a) == 1):
                    return v
        except ValueError:
            pass
        print("  Please type one of the numbers in [brackets] or a positive value.")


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
    title("1. Which measurements are used?")
    typical = st.median(r.n_points for r in raw)

    def show():
        meas = apply_decisions(raw, dec)
        print("  step  type  date      cal#  3He [Hz]   4He [A]    readings  lab code / sample")
        for r in meas:
            short = "  (short!)" if r.n_points < 0.8 * typical else ""
            print(f"  {r.step:4d}  {r.typ:4s}  {r.date}  {r.cal:4d}  {r.he3:8.3f}  "
                  f"{r.he4:10.2e}  {r.n_points:5d}     {r.lab_code} {r.sample}{short}")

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
    steps = [r.step for r in raw]
    while True:
        step = ask_step("\nStep to ignore or restore (Enter = continue): ", steps)
        if step is None:
            return
        current = dec["flags"].get(str(step), {}).get("flag")
        if current == "X":
            del dec["flags"][str(step)]
            r = raw[steps.index(step)]
            if r.typ == "S" and not r.lab_code and step not in dec["as_blank"]:
                dec["as_blank"].append(step)
                print("  It has no lab code, so it is used as a blank.")
            print(f"  Step {step} is used again.")
        else:
            comment = ask("  Reason (optional): ")
            if try_set(raw, dec, "flags", step, {"flag": "X", "comment": comment}):
                print(f"  Step {step} will be ignored.")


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


def decide_blank(raw, dec, step):
    blank_effect(raw, dec, step)
    while True:
        a = ask_choice("  Decision: k = keep, u = incomplete extraction, x = discard, "
                       "m = use mean blank", ["k", "u", "x", "m"])
        comment = ask("  Reason (optional): ")
        flag = "" if a == "k" else a
        if try_set(raw, dec, "flags", step, {"flag": flag, "comment": comment}):
            return


def stage_blanks(raw, dec):
    title("2. What is an acceptable blank?")
    blanks = [r for r in apply_decisions(raw, dec) if r.typ == "B"]

    def table(max_he3=None, max_he4=None):
        top = max(max(r.he3 for r in blanks), 1e-9)
        print("  step  3He [Hz]                                4He [A]   flag")
        for r in blanks:
            bar = "#" * max(0, round(25 * r.he3 / top))
            flag = dec["flags"].get(str(r.step), {}).get("flag") or "-"
            w = ", ".join(blank_warnings(r, max_he3, max_he4)) if max_he3 else ""
            print(f"  {r.step:4d}  {r.he3:8.3f}  {bar:25s}  {r.he4:12.2e}   {flag:4s} {w}")

    table()
    mad3 = robust_limit([r.he3 for r in blanks])
    mad4 = robust_limit([r.he4 for r in blanks])
    print("\nBlanks above the limits will be shown to you one by one.")
    max_he3 = ask_number(
        f"3He limit in Hz: [1] {SHEET_HE3_BLANK_LIMIT:g} (Excel sheet), "
        f"[2] {mad3:.3g} (median + 3 MAD of this run), or type a value: ",
        {"1": SHEET_HE3_BLANK_LIMIT, "2": float(f"{mad3:.3g}")})
    max_he4 = ask_number(
        f"4He limit in A:  [1] {SHEET_HE4_BLANK_LIMIT:g} (Excel sheet), "
        f"[2] {mad4:.3g} (median + 3 MAD of this run), or type a value: ",
        {"1": SHEET_HE4_BLANK_LIMIT, "2": float(f"{mad4:.3g}")})
    dec["limits"]["he3_blank"], dec["limits"]["he4_blank"] = max_he3, max_he4
    print()
    table(max_he3, max_he4)

    suspicious = [r for r in blanks if blank_warnings(r, max_he3, max_he4)]
    if not suspicious:
        print("\nNo blank exceeds the limits.")
    for r in suspicious:
        print(f"\nBlank step {r.step}: 3He {r.he3:.3f} Hz (air-corrected "
              f"{r.he3 - r.he4 * AIR_HZ_PER_A:.3f} Hz), 4He {r.he4:.2e} A")
        print("  Warnings: " + ", ".join(blank_warnings(r, max_he3, max_he4)))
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
        print("  step  cal#  4He at cal#0 [A]  dev %   3He at cal#0 [Hz]  dev %   use")
        used = {r.step: (r, a, b) for r, a, b in cal["list"]}
        for r in meas:
            if r.step in used:
                _, he4, he3 = used[r.step]
                print(f"  {r.step:4d}  {r.cal:4d}  {he4:16.4e}  "
                      f"{100 * (he4 / cal['he4']['mean'] - 1):+5.2f}   {he3:17.2f}  "
                      f"{100 * (he3 / cal['he3']['mean'] - 1):+5.2f}   {r.typ}")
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


def sample_line(s):
    return (f"{s.tri:.4e} +/- {s.e_tri:.2e} ccSTP "
            f"(correction {s.q_he3 - s.tri:+.2e} ccSTP subtracted)")


def decide_ratio(raw, dec, step):
    def result(ratio):
        trial = copy.deepcopy(dec)
        trial["ratios"][str(step)] = {"ratio": ratio}
        return next(r for r in process(raw, trial)[0] if r.step == step)

    s = result(None)
    print(f"  4He {s.q_he4:.3e} ccSTP, 3He before He correction {s.q_he3:.4e} ccSTP")
    print(f"  With the air ratio {AIR_RATIO:g}: {sample_line(s)}")
    while True:
        value = ask_number(f"  3He/4He ratio of the excess He: [a] air ({AIR_RATIO:g}), "
                           "or type a value: ", {"a": None})
        if value is not None:
            if not 1e-9 <= value <= 1e-3:
                print("  That is not a plausible 3He/4He ratio (expected e.g. 1.384e-6).")
                continue
            print(f"  With ratio {value:g}: {sample_line(result(value))}")
            print(f"  (As in the Excel sheet, {MEAN_AIR_HE:g} ccSTP 4He is taken as air "
                  "and the error is enlarged.)")
        if ask_choice("  Accept?", ["y", "n"]) == "y":
            break
    comment = ask("  Reason (optional): ")
    dec["ratios"][str(step)] = {"ratio": value, "comment": comment}


def stage_excess_he(raw, dec):
    title("4. Correction for excess He")
    dec["ratios"] = dict(dec["ratios"])
    meas = process(raw, dec)[0]
    samples = [r for r in meas if r.typ == "S"]
    print("  step  lab code        4He [ccSTP]  He correction [% of result]")
    for r in samples:
        print(f"  {r.step:4d}  {r.lab_code:14s}  {r.q_he4:11.2e}  "
              f"{100 * (r.q_he3 - r.tri) / r.tri:8.1f}")
    limit = ask_number(f"\n4He amount above which a sample has excess He, in ccSTP: "
                       f"[1] {SHEET_RESIDUAL_HE_LIMIT:g} (Excel sheet), or type a value: ",
                       {"1": SHEET_RESIDUAL_HE_LIMIT})
    dec["limits"]["residual_he"] = limit
    excess = [r for r in samples if r.q_he4 > limit]
    if not excess:
        print("No sample exceeds the limit.")
    for r in excess:
        print(f"\nSample step {r.step}: {r.lab_code}  {r.sample}")
        decide_ratio(raw, dec, r.step)
    steps = [r.step for r in samples]
    while True:
        step = ask_step("\nOther sample step to change the He ratio (Enter = continue): ", steps)
        if step is None:
            return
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
            # earlier changes can alter which samples have excess He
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
    ap.add_argument("input", help="zip file or folder with the *.3H files of one run")
    ap.add_argument("--outdir", default=".", help="output folder")
    ap.add_argument("--run", help="run name (default: name of input, e.g. TR293)")
    ap.add_argument("--replay", help="repeat a processing from a saved decisions file")
    ap.add_argument("--std-he3", type=float, metavar="CCSTP",
                    help="use this 3He standard amount at cal #0 instead of the value "
                         "in the raw files (e.g. to reproduce old results)")
    args = ap.parse_args()
    if args.std_he3 is not None:
        if args.replay:
            ap.error("--std-he3 cannot be combined with --replay")
        if not 1e-15 < args.std_he3 < 1e-11:
            ap.error("--std-he3 must be an amount in ccSTP, e.g. 1.627661e-13")

    started = datetime.now()
    sys.stdout = log = Transcript(sys.stdout)
    print(f"process_3H.py version {VERSION}, started {started:%Y-%m-%d %H:%M:%S}")
    print(f"command: {' '.join(sys.argv[1:])}")

    run = args.run or Path(args.input).resolve().stem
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
        std = standard_amounts(raw, args.std_he3)
        print(f"Standard at cal #0: 4He {std['he4']:.6e} ccSTP, 3He {std['he3']:.6e} ccSTP"
              + ("" if args.std_he3 is None else "  (3He set with --std-he3)"))
        dec = interactive(raw, run, std)
        if ngdb.exists() and ask_choice(f"{ngdb} exists. Overwrite?", ["y", "n"]) == "n":
            sys.exit("Nothing written.")

    meas, bl, cal = process(raw, dec)
    report = make_report(run, meas, bl, cal, dec) + provenance(raw, args, dec)

    outdir.mkdir(parents=True, exist_ok=True)
    write_csv(ngdb, ["lab_code_tri", "result_3He_tri", "err_result_3He_tri"],
              [[r.lab_code, f"{r.tri:.5E}", f"{r.e_tri:.5E}"]
               for r in meas if r.typ == "S"])

    cols = ["step", "name", "date", "typ", "cal", "lab_code", "sample", "flag",
            "ratio", "method", "n_points", "he4", "e_he4", "he3", "e_he3",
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
