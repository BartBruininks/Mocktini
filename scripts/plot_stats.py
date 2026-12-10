"""Plot a Mocktini stats log (the CSV from the Log cell in the stats bar).

Usage:
    python plot_stats.py stats_....csv                    # all panels, running average over 10 frames
    python plot_stats.py stats_....csv -w 25              # wider window
    python plot_stats.py stats_....csv -x step            # integration steps on the x axis instead of t
    python plot_stats.py stats_....csv -p T,E,species     # only these panels
    python plot_stats.py stats_....csv --top 10 --species "O2,*O*"   # the 10 largest + O2 + any name containing O
    python plot_stats.py stats_....csv --top 0 --include start,end   # only what is there at the start and at the end
    python plot_stats.py stats_....csv --frac "Site, protonated (S–H)" "Titratable site (S)"
                                                          # fraction a / (a + b) over time (titration)
    python plot_stats.py stats_....csv -p species --logy  # log scale (water dwarfing the rest)
    python plot_stats.py stats_....csv --size 12 16 --save   # bigger figure (e.g. for the saved png)
    python plot_stats.py stats_....csv --save             # also writes <file>.png
    python plot_stats.py stats_....csv --save-data out.csv   # writes the plotted columns (+ running averages)
    python plot_stats.py stats_....csv --list             # print the panels and species in the file, then stop

Needs pandas, numpy and matplotlib (pip install pandas matplotlib).

Panels (-p, comma-separated, in the order given; default: all that have data):
  T        T_inst with T_set            KE   KE/N (computed as E_N − PE_N)
  PE       PE/N                         E    E/N (with its drift)
  P        pressure                     dt   timestep (shows the dt ramp)
  N        N with N_frozen              Q    net charge Σq
  rx       reactions formed / broken / refused per frame
  species  molecule counts per species (only in logs recorded with Mol labels: Adaptive)
  frac     the --frac fractions (added automatically when --frac is given)
Noisy quantities get a running average on top of the raw per-frame values; the average
restarts after an edit made while paused (it never smooths across an edit).

Species are the n:<name> columns: number of molecules of each species per frame. The species
drawn are the union of (each drawn once, in order of average count):
  --top N              the N with the largest average count (default 8; 0 = none)
  --species A,B        these names, exactly (case-sensitive); may be repeated; a name with a
                       comma in it ("Buffer, protonated (A–H)") is recognised as one. Wildcards:
                         *  any text        ?  one character
                         [1234]  one of these characters      [!2]  any character but 2
                       e.g. "O[1234]" = O1…O4, "O*" = starts with O, "*O*" = contains O.
                       A literal * ? or [ in a name goes in brackets: [*] [?] [[].
                       Quote patterns in the shell. An exact name that isn't there is an
                       error (with the closest names); a pattern that matches nothing warns.
  --include start,end  every species present (count ≥ 1) in the first / last row
--frac takes exact names too. --list prints the exact names, with S / E for present at the
start / end.

The '# before step …' lines between rows are drawn as vertical lines and numbered:
  grey dotted = run paused and continued · red = system edited while paused
  orange = settings changed while recording. The list is printed in the terminal.
"""
import argparse
import difflib
import fnmatch
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MARK = re.compile(r"^# before step (\d+) \(t ([^)]+)\): (.*)$")
PANELS = ["T", "KE", "PE", "E", "P", "dt", "N", "Q", "rx", "species", "frac"]


def read_stats(path):
    """Return (data, meta, marks, end): the table, the '# key = value' header lines
    as a dict, the markers between rows as (step, t, text), and the end note."""
    meta, marks, end = {}, [], None
    in_header = True
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if in_header:
                if not line.startswith("#"):
                    in_header = False          # the column header row
                elif " = " in line:
                    key, value = line[1:].split(" = ", 1)
                    meta[key.strip()] = value.strip()
                continue
            m = MARK.match(line)
            if m:
                marks.append((int(m.group(1)), float(m.group(2)), m.group(3)))
            elif line.startswith("# recording ended"):
                end = line[2:]
    data = pd.read_csv(path, comment="#")   # all '#' lines (header and markers) are skipped here
    if "E_N" in data and "PE_N" in data:
        data["KE_N"] = data["E_N"] - data["PE_N"]
    return data, meta, marks, end


def species_columns(d):
    """{name: column} for the n:<name> species columns (Mol labels: Adaptive)."""
    return {c[2:]: c for c in d.columns if c.startswith("n:")}


WILD = re.compile(r"[*?\[]")


def _names_arg(values, names=()):
    """--species values (repeatable, comma-separated) as a flat list.  Names may
    contain commas ("Buffer, protonated (A–H)"): pieces that together make an
    existing species name are kept together (the longest such run wins)."""
    names, out = set(names), []
    for v in values or []:
        parts, k = v.split(","), 0
        while k < len(parts):
            took = 1
            for j in range(len(parts), k + 1, -1):
                if ",".join(parts[k:j]).strip() in names:
                    took = j - k; break
            w = ",".join(parts[k:k + took]).strip()
            if w:
                out.append(w)
            k += took
    return out


def _no_such(name, names, what):
    close = difflib.get_close_matches(name, names, n=3, cutoff=0.5)
    hint = (" — did you mean " + ", ".join(f'"{c}"' for c in close) + "?") if close else " (use --list)"
    raise SystemExit(f'{what}: no species "{name}"{hint}')


def present(d, col, row):
    v = d[col].iloc[row]
    return bool(pd.notna(v) and v >= 1)


def pick_species(d, top, patterns, include):
    """The union of the --top largest, the --species names / patterns and the
    species present at the --include start / end, ordered by average count."""
    sp = species_columns(d)
    if not sp:
        return []
    means = {n: d[c].fillna(0).mean() for n, c in sp.items()}
    pick = set(sorted(means, key=means.get, reverse=True)[:max(0, top)])
    for want in patterns:
        if WILD.search(want):
            hits = [n for n in sp if fnmatch.fnmatchcase(n, want)]
            if not hits:
                print(f'--species: pattern "{want}" matches no species')
            pick.update(hits)
        elif want in sp:
            pick.add(want)
        else:
            _no_such(want, list(sp), "--species")
    for where in include:
        row = 0 if where == "start" else -1
        pick.update(n for n, c in sp.items() if present(d, c, row))
    out = sorted(pick, key=lambda n: -means[n])
    if len(out) > 20:
        print(f"note: {len(out)} species drawn; narrow it with --top 0 and --species")
    return out


def find_species(d, name):
    """One species column by its exact name (for --frac)."""
    sp = species_columns(d)
    if name not in sp:
        _no_such(name, list(sp), "--frac")
    return sp[name]


def mark_style(text):
    if "edited" in text:
        return dict(color="C3", ls="-", lw=1.0, alpha=0.8)
    if text.startswith("run paused and continued") and ";" not in text:
        return dict(color="0.5", ls=":", lw=1.0, alpha=0.8)
    return dict(color="C1", ls="--", lw=1.0, alpha=0.8)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", help="CSV file exported with the CSV button of the stats log")
    ap.add_argument("-w", "--window", type=int, default=10,
                    help="running-average window in frames (rows), default 10")
    ap.add_argument("-x", choices=["t", "step"], default="t",
                    help="x axis: simulated time t (default) or integration step")
    ap.add_argument("-p", "--plot", default=None,
                    help="panels to draw, comma-separated, from: " + ", ".join(PANELS) + " (default: all with data)")
    ap.add_argument("--species", action="append", metavar="NAMES",
                    help="also draw these species: exact names, comma-separated, wildcards * ? [..] allowed; may be repeated")
    ap.add_argument("--top", type=int, default=8, help="draw the N species with the largest average count (default 8; 0 = none)")
    ap.add_argument("--include", default=None, metavar="start,end",
                    help="also draw every species present in the first row (start), the last row (end), or both")
    ap.add_argument("--frac", nargs=2, action="append", metavar=("A", "B"),
                    help="plot the fraction A / (A + B) of two species over time; may be repeated")
    ap.add_argument("--raw", action="store_true", help="species: also draw the per-frame counts (faint)")
    ap.add_argument("--logy", action="store_true", help="species: log scale (when one species dwarfs the rest)")
    ap.add_argument("--save", action="store_true", help="save the figure as <csv>.png")
    ap.add_argument("--save-data", metavar="OUT.csv",
                    help="write the plotted columns and their running averages to OUT.csv")
    ap.add_argument("--size", nargs=2, type=float, metavar=("W", "H"),
                    help="figure size in inches (default: 11 wide, 3 per row of panels)")
    ap.add_argument("--no-show", action="store_true", help="don't open a window (with --save / --save-data)")
    ap.add_argument("--list", action="store_true", help="print the panels and species in the file, then stop")
    args = ap.parse_args()
    include = [w.strip() for w in (args.include or "").split(",") if w.strip()]
    if any(w not in ("start", "end") for w in include):
        raise SystemExit("--include takes start, end or start,end")

    d, meta, marks, end = read_stats(args.csv)
    sp_all = species_columns(d)

    if args.list:
        print(f"{len(d)} rows, steps {d['step'].iloc[0]}–{d['step'].iloc[-1]}")
        print("panels:", ", ".join(p for p in PANELS if p not in ("species", "frac")) + (", species" if sp_all else ""))
        if sp_all:
            print("species (mean count per frame; S / E = present at the start / end; exact names):")
            for n, c in sorted(sp_all.items(), key=lambda kv: -d[kv[1]].fillna(0).mean()):
                se = ("S" if present(d, c, 0) else " ") + ("E" if present(d, c, -1) else " ")
                print(f"  {d[c].fillna(0).mean():10.2f}  {se}  {n}")
        else:
            print("no species columns: record with Mol labels set to Adaptive to log species")
        return

    # Which panels
    have = {"T": "T_inst" in d, "KE": "KE_N" in d, "PE": "PE_N" in d, "E": "E_N" in d, "P": "P" in d,
            "dt": "dt" in d, "N": "N" in d, "Q": "Q" in d, "rx": "rx_formed" in d,
            "species": bool(sp_all), "frac": bool(args.frac)}
    if args.plot:
        panels = [p.strip() for p in args.plot.split(",") if p.strip()]
        bad = [p for p in panels if p not in PANELS]
        if bad:
            raise SystemExit(f"unknown panel(s) {bad}; choose from {PANELS}")
        missing = [p for p in panels if not have[p]]
        if missing:
            print(f"no data for panel(s) {missing}; skipped")
        panels = [p for p in panels if have[p]]
        if args.frac and "frac" not in panels:
            panels.append("frac")
    else:
        panels = [p for p in PANELS if have[p]]
    if not panels:
        raise SystemExit("nothing to plot")

    x = d[args.x]
    xlabel = "t, simulated time [τ]" if args.x == "t" else "step"

    # Running averages restart after an edit made while paused: the system before
    # and after an edit are different, so the average must not smooth across it.
    seg = np.zeros(len(d), dtype=int)
    for step, _, text in marks:
        if "edited" in text:
            seg[d["step"].values >= step] += 1

    def avg(s):   # running average of a Series, centred on each frame; shorter windows at the ends
        return s.groupby(seg).transform(lambda c: c.rolling(args.window, center=True, min_periods=1).mean())

    out = pd.DataFrame({"step": d["step"], "t": d["t"]})   # for --save-data

    ncol = 1 if len(panels) == 1 else 2
    nrow = (len(panels) + ncol - 1) // ncol
    # Constrained layout keeps the two-line title clear of the panel titles.
    size = tuple(args.size) if args.size else (11 if ncol == 2 else 8, 3 * nrow + 0.6)
    fig, axes = plt.subplots(nrow, ncol, figsize=size, sharex=True, squeeze=False, layout="constrained")
    ax = axes.ravel()
    for a in ax[len(panels):]:
        a.set_visible(False)
    title = (f"{meta.get('integrator', '?')}, thermostat {meta.get('thermostat', meta.get('tau_langevin', '?'))}, "
             f"{meta.get('potential', '?')}, N = {meta.get('N', '?')}, L = {meta.get('box_L', '?')} σ, "
             f"dt = {meta.get('dt', '?')} τ")
    fig.suptitle(f"{meta.get('run_id', args.csv)}\n{title}", fontsize=9)

    def noisy(a, col, label, unit, color="C0"):
        m = avg(d[col])
        a.plot(x, d[col], color="0.75", lw=0.8, label="per frame")
        a.plot(x, m, color=color, lw=2, label=f"running average ({args.window})")
        a.set_ylabel(f"{label} [{unit}]")
        a.set_title(label)
        out[col] = d[col]; out[col + "_avg"] = m

    for a, p in zip(ax, panels):
        if p == "T":
            noisy(a, "T_inst", "T", "ε")
            a.plot(x, d["T_set"], color="k", lw=1, ls="--", label="T set")
            a.set_title("Temperature (T inst, T set)")
            a.legend(fontsize=8)
            out["T_set"] = d["T_set"]
        elif p == "KE":
            noisy(a, "KE_N", "KE / N", "ε", "C1")
            a.set_title("Kinetic energy per bead (E/N − PE/N)")
        elif p == "PE":
            noisy(a, "PE_N", "PE / N", "ε", "C2")
            a.set_title("Potential energy per bead")
        elif p == "E":
            a.plot(x, d["E_N"], color="C3", lw=1.5)
            a.set_ylabel("E / N [ε]")
            drift = d["E_N"].iloc[-1] - d["E_N"].iloc[0]
            a.set_title(f"Total energy per bead (drift {drift:+.3g} ε)")
            out["E_N"] = d["E_N"]
        elif p == "P":
            noisy(a, "P", "P", "ε/σ²", "C4")
            a.axhline(0, color="k", lw=0.5)
            a.set_title(f"Pressure (mean {d['P'].mean():.4g} ε/σ²)")
        elif p == "dt":
            a.plot(x, d["dt"], color="C5", lw=1.5)
            a.set_ylabel("dt [τ]")
            a.set_title("Timestep")
            out["dt"] = d["dt"]
        elif p == "N":
            a.plot(x, d["N"], color="C0", lw=1.5, drawstyle="steps-post", label="N")
            a.plot(x, d["N_frozen"], color="C7", lw=1.5, drawstyle="steps-post", label="N frozen")
            a.set_ylim(bottom=0)
            a.set_ylabel("beads")
            a.set_title("Number of beads")
            a.legend(fontsize=8)
            out["N"] = d["N"]; out["N_frozen"] = d["N_frozen"]
        elif p == "Q":
            a.plot(x, d["Q"], color="C6", lw=1.5, drawstyle="steps-post")
            a.axhline(0, color="k", lw=0.5)
            a.set_ylabel("Σq")
            a.set_title("Net charge")
            out["Q"] = d["Q"]
        elif p == "rx":
            # The counters are totals since the start: per frame = the difference.
            for col, c, lab in (("rx_formed", "C2", "formed"), ("rx_broken", "C3", "broken"), ("rx_refused", "C7", "refused")):
                if col in d:
                    per = d[col].diff().clip(lower=0).fillna(0)
                    a.plot(x, avg(per), color=c, lw=1.5, label=lab)
                    out[col + "_per_frame"] = per
            a.set_ylabel("events / frame")
            a.set_title(f"Reactions per frame (running average {args.window})")
            a.legend(fontsize=8)
        elif p == "species":
            names = pick_species(d, args.top, _names_arg(args.species, sp_all), include)
            print(f"species drawn ({len(names)}): " + ", ".join(names))
            for k, n in enumerate(names):
                col = sp_all[n]
                s = d[col].fillna(0)
                if args.raw:
                    a.plot(x, s, color=f"C{k % 10}", lw=0.6, alpha=0.3)
                a.plot(x, avg(s), color=f"C{k % 10}", lw=1.8, label=n)
                out[col] = s; out[col + "_avg"] = avg(s)
            if args.logy:
                a.set_yscale("log")
            else:
                a.set_ylim(bottom=0)
            a.set_ylabel("molecules")
            a.set_title("Species (running average)" if not args.raw else "Species (per frame, running average)")
            a.legend(fontsize=7, ncol=2 if len(names) > 4 else 1)
        elif p == "frac":
            for k, (na, nb) in enumerate(args.frac or []):
                ca, cb = find_species(d, na), find_species(d, nb)
                A, B = d[ca].fillna(0), d[cb].fillna(0)
                f = A / (A + B).replace(0, np.nan)
                fa = avg(f)
                a.plot(x, f, color=f"C{k % 10}", lw=0.6, alpha=0.3)
                a.plot(x, fa, color=f"C{k % 10}", lw=2, label=f"{ca[2:]} / ({ca[2:]} + {cb[2:]})")
                key = f"frac{k + 1}"
                out[key] = f; out[key + "_avg"] = fa
                tail = f.iloc[len(f) // 2:]
                print(f"fraction {k + 1}: {ca[2:]} / ({ca[2:]} + {cb[2:]}) — mean over the second half "
                      f"{tail.mean():.4f} ± {tail.std() / max(1, np.sqrt(len(tail.dropna()))):.4f} (± naive s.e.)")
            a.set_ylim(0, 1)
            a.set_ylabel("fraction")
            a.set_title("Fractions a / (a + b)")
            a.legend(fontsize=7)

    # Markers: one vertical line per '# before step …' line, numbered in the top panels
    for k, (step, t, text) in enumerate(marks, 1):
        xm = t if args.x == "t" else step
        for a in ax[:len(panels)]:
            a.axvline(xm, **mark_style(text))
        for a in ax[:min(2, len(panels))]:
            a.annotate(str(k), (xm, 1), xycoords=("data", "axes fraction"),
                       xytext=(2, -10), textcoords="offset points", fontsize=8, color=mark_style(text)["color"])
    if marks:
        print("Markers:")
        for k, (step, t, text) in enumerate(marks, 1):
            print(f"  {k}. step {step}, t {t:.4g}: {text}")
    if end:
        print(end)

    for a in ax[max(0, len(panels) - ncol):len(panels)]:
        a.set_xlabel(xlabel)
        a.xaxis.set_tick_params(labelbottom=True)
    if args.save:
        png = args.csv.rsplit(".", 1)[0] + ".png"
        fig.savefig(png, dpi=150)
        print("saved", png)
    if args.save_data:
        out.to_csv(args.save_data, index=False)
        print("saved", args.save_data, f"({len(out.columns)} columns)")
    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
