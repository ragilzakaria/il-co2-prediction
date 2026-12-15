#!/usr/bin/env python3
"""Local progress page for the project: overall progress from 0 to 100 %, per phase and per step, plus the jobs that
are running now.

Steps and how far each is come from docs/progress_steps.tsv, kept by hand (weeks = estimated effort of the whole step,
done = fraction finished). Steps with a `live` key take part of their progress from the clusters:
  md41  step 4.1 MD on Mahameru (~/md_forcefield): simulated time done / planned, all stages of all systems
  md42  step 4.2 MD on Mahameru (~/md_henry): the same, equilibration plus the 21 lambda windows
  gpu   step 5.2 baselines on the GPU cluster (~/ragil_il/baselines/results): seeds done, weighted by run time
A step's progress is done + live_share * live. Overall progress is the effort-weighted mean over all steps.

  python scripts/progress.py            # write progress.html and open it
  python scripts/progress.py --serve    # http://127.0.0.1:8765, rebuilt on reload (at most every 2 min)
  python scripts/progress.py --offline  # do not contact the clusters; use the last values seen
"""
import argparse
import csv
import datetime as dt
import html
import json
import os
import re
import subprocess
import sys
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STEPS = os.path.join(ROOT, "docs", "progress_steps.tsv")
OUT = os.path.join(ROOT, "progress.html")
CACHE = os.path.join(ROOT, ".progress_cache.json")
MAHAMERU = "mzakariah@login2.hpc.brin.go.id"
GPU = "ratn017@10.28.10.10"
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10"]

MDP41 = os.path.join(ROOT, "calculations", "md_forcefield", "mdp")
MDP42 = os.path.join(ROOT, "calculations", "md_henry", "mdp")
AMPLITUDES = ["0.01", "0.02", "0.03"]  # as in calculations/md_forcefield/submit.sh
NWIN = 21                               # lambda windows, as in calculations/md_henry/submit.sh
# GPU baseline runs, in the order job 34966/34972 runs them, with rough hours per seed on a V100
GPU_RUNS = [("tabpfn_phase5", "TabPFN, Phase 5 features", 0.14), ("tabpfn_counts", "TabPFN, atom counts", 0.14),
            ("tabpfn_wb97xd3", "TabPFN, wB97X-D3", 0.14), ("tabpfn_wb97xd3_sigma", "TabPFN, wB97X-D3 + sigma", 0.14),
            ("chemprop_tp", "Chemprop, T and P only", 2.0), ("chemprop_phys", "Chemprop + our 42 features", 2.0),
            ("chemprop_tp_chemeleon", "CheMeleon (pretrained Chemprop)", 4.0)]
SEEDS = 5
PHASES = {"0": "Phase 0: thesis clean-up", "1": "Phase 1: fix the thesis-level data", "2": "Phase 2: QM method",
          "3": "Phase 3: QM descriptors", "4": "Phase 4: molecular dynamics", "5": "Phase 5: ML v2",
          "6": "Phase 6: paper and pipeline"}

REMOTE_MD = r"""
for base in md_forcefield md_henry; do
  cd ~/$base 2>/dev/null || continue
  for sys in $(awk 'NR > 1 {print $1}' systems.tsv); do
    [ -d "$sys" ] || continue
    cd "$sys"
    for f in *.log lam_*/fep.log; do
      [ -f "$f" ] || continue
      s=${f%.log}
      case $s in *grompp*|*mdrun*|insert) continue;; esac
      fin=0; [ -f "$s.gro" ] && fin=1
      span=$(awk '/^ +Step +Time *$/ {getline; if (f == "") f = $2; l = $2} END {print (f == "") ? 0 : l - f}' "$f")
      echo "S|$base|$sys|$s|$fin|$span"
    done
    cd ..
  done
done
squeue -u $USER -h -o "J|%i|%j|%T|%M|%l|%R"
"""
REMOTE_GPU = r"""
ls ~/ragil_il/baselines/results/ 2>/dev/null | grep -E "__seed[0-9]+\.csv$" | sed 's/^/R|/'
squeue -u $USER -h -o "J|%i|%j|%T|%M|%l|%R"
pgrep -u $USER -f yield_to_mentor.sh > /dev/null && echo "W|on" || echo "W|off"
"""


def mdp_ps(path):
    """Planned simulated time of one mdp file in ps (nsteps * dt)."""
    v = {}
    for line in open(path):
        m = re.match(r"\s*(nsteps|dt)\s*=\s*([0-9.eE+-]+)", line)
        if m:
            v[m.group(1)] = float(m.group(2))
    return v.get("nsteps", 0) * v.get("dt", 0)


def planned_stages():
    eq = [(s, mdp_ps(os.path.join(MDP41, s + ".mdp"))) for s in ("nvt_hot", "npt_hot", "npt_cool", "npt_eq")]
    md41 = eq + [("npt_prod", mdp_ps(os.path.join(MDP41, "npt_prod.mdp")))] + \
        [(f"visc_{a}", mdp_ps(os.path.join(MDP41, "visc.mdp"))) for a in AMPLITUDES]
    md42 = eq + [("npt_co2", mdp_ps(os.path.join(MDP42, "npt_co2.mdp")))] + \
        [(f"lam_{i}/fep", mdp_ps(os.path.join(MDP42, "fep.mdp"))) for i in range(NWIN)]
    return {"md_forcefield": md41, "md_henry": md42}


def systems(base):
    with open(os.path.join(ROOT, "calculations", base, "systems.tsv")) as f:
        return [r["name"] for r in csv.DictReader(f, delimiter="\t")]


def ssh(host, script):
    try:
        r = subprocess.run(SSH + [host, "bash -s"], input=script, capture_output=True, text=True, timeout=60)
    except (subprocess.TimeoutExpired, OSError):
        return None
    lines = [l for l in r.stdout.splitlines() if re.match(r"^[SJRW]\|", l)]
    return lines if (r.returncode == 0 or lines) else None


def jobs(lines):
    out = []
    for l in lines:
        if l.startswith("J|"):
            _, jid, name, state, used, limit, reason = (l.split("|") + [""] * 7)[:7]
            out.append(dict(id=jid, name=name, state=state, used=used, limit=limit, reason=reason.strip("()")))
    return out


def collect_md(lines):
    plan = planned_stages()
    seen = {}
    for l in lines:
        if l.startswith("S|"):
            _, base, sysname, stage, fin, span = l.split("|")
            seen[(base, sysname, stage)] = (fin == "1", float(span or 0))
    out = {}
    for base, key in (("md_forcefield", "md41"), ("md_henry", "md42")):
        rows = []
        for sysname in systems(base):
            total = done = 0.0
            current = None
            for stage, ps in plan[base]:
                total += ps
                fin, span = seen.get((base, sysname, stage), (False, 0.0))
                d = ps if fin else min(span, ps)
                done += d
                if not fin and current is None and (base, sysname, stage) in seen:
                    current = stage
            n_fin = sum(1 for stage, _ in plan[base] if seen.get((base, sysname, stage), (False, 0))[0])
            rows.append(dict(system=sysname, done_ns=done / 1000, total_ns=total / 1000,
                             frac=done / total if total else 0, current=current,
                             stages_done=n_fin, stages=len(plan[base])))
        tot = sum(r["total_ns"] for r in rows)
        out[key] = dict(systems=rows, frac=sum(r["done_ns"] for r in rows) / tot if tot else 0)
    return out


def collect_gpu(lines):
    done = {}
    for l in lines:
        if l.startswith("R|"):
            m = re.match(r"R\|(.+)__seed(\d+)\.csv$", l)
            if m:
                done.setdefault(m.group(1), set()).add(int(m.group(2)))
    runs, hours, hours_done = [], 0.0, 0.0
    for name, label, h in GPU_RUNS:
        n = min(len(done.get(name, ())), SEEDS)
        runs.append(dict(name=name, label=label, seeds=n, frac=n / SEEDS))
        hours += h * SEEDS
        hours_done += h * n
    watcher = next((l.split("|")[1] for l in lines if l.startswith("W|")), "off")
    return dict(runs=runs, frac=hours_done / hours, watcher=watcher)


def collect(offline=False):
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    now = dt.datetime.now().strftime("%d %b %Y %H:%M")
    if not offline:
        lines = ssh(MAHAMERU, REMOTE_MD)
        if lines is not None:
            cache["mahameru"] = dict(time=now, md=collect_md(lines), jobs=jobs(lines))
        else:
            cache.setdefault("mahameru", {})["error"] = now
        lines = ssh(GPU, REMOTE_GPU)
        if lines is not None:
            cache["gpu"] = dict(time=now, gpu=collect_gpu(lines), jobs=jobs(lines))
        else:
            cache.setdefault("gpu", {})["error"] = now
        for k in ("mahameru", "gpu"):
            if cache[k].get("time") == now:
                cache[k].pop("error", None)
        json.dump(cache, open(CACHE, "w"), indent=1)
    return cache, now


def steps(cache):
    live = {"md41": cache.get("mahameru", {}).get("md", {}).get("md41", {}).get("frac"),
            "md42": cache.get("mahameru", {}).get("md", {}).get("md42", {}).get("frac"),
            "gpu": cache.get("gpu", {}).get("gpu", {}).get("frac")}
    rows = []
    with open(STEPS) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            frac = float(r["done"])
            lv = live.get(r["live"])
            if lv is not None:
                frac += float(r["live_share"]) * lv
            rows.append(dict(r, weeks=float(r["weeks"]), frac=min(frac, 1.0), has_live=r["live"] != "-"))
    return rows


# ---------------------------------------------------------------------------------------------------- page

CSS = """
:root { --bg:#ffffff; --card:#f7f7f8; --ink:#1b1b1f; --ink2:#55565e; --muted:#8a8b93; --line:#e3e4e8;
        --track:#e6e7eb; --fill:#2f6fd6; --fill-soft:#9dbcf0; }
@media (prefers-color-scheme: dark) {
  :root { --bg:#16171b; --card:#1f2025; --ink:#ececf1; --ink2:#b4b5bd; --muted:#83848c; --line:#2e3036;
          --track:#30323a; --fill:#6aa0f5; --fill-soft:#3d5f99; } }
* { box-sizing: border-box; }
body { margin:0; background:var(--bg); color:var(--ink); font:15px/1.45 -apple-system, "Segoe UI", sans-serif; }
main { max-width: 860px; margin: 0 auto; padding: 28px 20px 60px; }
h1 { font-size: 20px; margin: 0 0 2px; } h2 { font-size: 16px; margin: 34px 0 10px; }
.sub { color: var(--muted); font-size: 13px; }
.hero { display:flex; align-items:baseline; gap:16px; margin: 22px 0 8px; }
.big { font-size: 56px; font-weight: 650; letter-spacing: -1px; font-variant-numeric: tabular-nums; }
.bar { position:relative; height: 10px; background: var(--track); border-radius: 5px; overflow: hidden; }
.bar.thin { height: 6px; border-radius: 3px; }
.bar > i { position:absolute; left:0; top:0; bottom:0; background: var(--fill); border-radius: inherit; }
.bar > i.live { background: var(--fill-soft); }
.phase { margin: 0 0 6px; padding: 12px 14px; background: var(--card); border-radius: 10px; }
.phase summary { cursor: pointer; list-style: none; display:grid; grid-template-columns: 1fr 140px 48px;
                 gap: 12px; align-items: center; font-weight: 600; }
.phase summary::-webkit-details-marker { display:none; }
.row { display:grid; grid-template-columns: 34px 1fr 120px 44px; gap: 10px; align-items:center;
       padding: 7px 0; border-top: 1px solid var(--line); font-size: 14px; }
.row:first-of-type { margin-top: 10px; }
.num { text-align:right; font-variant-numeric: tabular-nums; color: var(--ink2); }
.id { color: var(--muted); font-variant-numeric: tabular-nums; }
.note { display:block; color: var(--muted); font-size: 12.5px; }
.card { padding: 14px; background: var(--card); border-radius: 10px; margin-bottom: 10px; }
.card h3 { margin: 0 0 8px; font-size: 14.5px; }
.jobs { font-size: 13px; color: var(--ink2); margin-top: 8px; }
.jobs div { padding: 2px 0; } .warn { color: var(--ink); font-weight: 600; }
.legend { display:flex; gap: 16px; font-size: 12.5px; color: var(--muted); margin-top: 10px; }
.sw { display:inline-block; width: 18px; height: 6px; border-radius: 3px; vertical-align: middle; margin-right: 5px; }
footer { margin-top: 36px; font-size: 12.5px; color: var(--muted); }
"""


def e(s):
    return html.escape(str(s))


def bar(frac, thin=False, live=None, title=""):
    w = max(0.0, min(frac, 1.0)) * 100
    inner = f'<i style="width:{w:.1f}%"></i>'
    if live is not None:  # the part that comes from running jobs, drawn lighter after the fixed part
        fixed = max(0.0, min(live[0], 1.0)) * 100
        inner = f'<i class="live" style="width:{w:.1f}%"></i><i style="width:{fixed:.1f}%"></i>'
    return f'<div class="bar{" thin" if thin else ""}" title="{e(title)}">{inner}</div>'


def pct(f):
    return f"{100 * f:.0f}%"


def status_word(state, reason):
    if state == "RUNNING":
        return "running"
    if state == "PENDING":
        why = {"Dependency": "waits for the job before it", "Priority": "waits in the queue",
               "Resources": "waits for a free node", "QOSGrpGRES": "waits for a free GPU",
               "AssocGrpGRES": "waits: the account's one GPU is in use",
               "QOSMaxJobsPerUserLimit": "waits: one job per user"}.get(reason, f"waits ({reason})")
        return why
    return state.lower()


def job_lines(job_list, ours, label_other):
    out, other = [], []
    for j in job_list:
        line = f'{e(j["id"])} {e(j["name"])}: {e(status_word(j["state"], j["reason"]))}' + \
               (f', {e(j["used"])} of {e(j["limit"])}' if j["state"] == "RUNNING" else "")
        (out if j["name"] in ours else other).append(line)
    html_ = "".join(f"<div>{l}</div>" for l in out) or "<div>none of our jobs in the queue</div>"
    if other:
        html_ += f'<div>{label_other}: ' + "; ".join(other) + "</div>"
    return html_


def page(cache, built, serve):
    rows = steps(cache)
    total = sum(r["weeks"] for r in rows)
    overall = sum(r["weeks"] * r["frac"] for r in rows) / total
    left = sum(r["weeks"] * (1 - r["frac"]) for r in rows)
    out = [f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" '
           f'content="width=device-width, initial-scale=1"><title>Project progress {pct(overall)}</title>'
           + ('<meta http-equiv="refresh" content="300">' if serve else "") + f"<style>{CSS}</style></head><body><main>"]
    out.append(f'<h1>IL CO&#8322; solubility project</h1><div class="sub">Updated {e(built)}'
               + (" &middot; reloads every 5 min" if serve else "") + "</div>")
    out.append(f'<div class="hero"><div class="big">{pct(overall)}</div><div class="sub">of the planned work done'
               f"<br>about {left:.0f} weeks of work left (estimate)</div></div>{bar(overall)}")

    out.append("<h2>By phase</h2>")
    for ph, title in PHASES.items():
        pr = [r for r in rows if r["phase"] == ph]
        w = sum(r["weeks"] for r in pr)
        f = sum(r["weeks"] * r["frac"] for r in pr) / w
        open_ = " open" if 0 < f < 1 else ""
        out.append(f'<details class="phase"{open_}><summary><span>{e(title)}</span>{bar(f, thin=True)}'
                   f'<span class="num">{pct(f)}</span></summary>')
        for r in pr:
            fixed = float(r["done"])
            b = bar(r["frac"], thin=True, live=(fixed,) if r["has_live"] else None)
            note = f'<span class="note">{e(r["note"])}' + (" &middot; partly live from the cluster" if r["has_live"] else "") \
                + "</span>" if (r["note"] or r["has_live"]) else ""
            out.append(f'<div class="row"><span class="id">{e(r["step"])}</span><span>{e(r["title"])}{note}</span>'
                       f'{b}<span class="num">{pct(r["frac"])}</span></div>')
        out.append("</details>")
    out.append('<div class="legend"><span><span class="sw" style="background:var(--fill)"></span>done</span>'
               '<span><span class="sw" style="background:var(--fill-soft)"></span>from running jobs</span></div>')

    out.append("<h2>Running now</h2>")
    m = cache.get("mahameru", {})
    names = {"md41": ("Step 4.1: density and viscosity (Mahameru)", "md41"),
             "md42": ("Step 4.2: CO&#8322; Henry constants (Mahameru)", "md42")}
    stale = f' <span class="warn">(not reachable at {e(m["error"])}; showing {e(m.get("time", "nothing yet"))})</span>' \
        if m.get("error") else ""
    for key, (title, _) in names.items():
        md = m.get("md", {}).get(key)
        if not md:
            continue
        out.append(f'<div class="card"><h3>{title} &middot; {pct(md["frac"])}{stale}</h3>')
        for s in md["systems"]:
            where = f' &middot; now: {e(s["current"])}' if s["current"] else ""
            out.append(f'<div class="row" style="grid-template-columns: 1fr 160px 44px"><span>{e(s["system"])}'
                       f'<span class="note">{s["done_ns"]:.1f} of {s["total_ns"]:.0f} ns simulated, '
                       f'{s["stages_done"]} of {s["stages"]} stages{where}</span></span>'
                       f'{bar(s["frac"], thin=True)}<span class="num">{pct(s["frac"])}</span></div>')
        out.append("</div>")
    if m.get("jobs") is not None:
        out.append(f'<div class="card"><h3>Mahameru queue</h3><div class="jobs">'
                   f'{job_lines(m["jobs"], {"md41", "md42"}, "other jobs on the account (mentor)")}</div></div>')

    g = cache.get("gpu", {})
    stale = f' <span class="warn">(not reachable at {e(g["error"])}, e.g. outside the BRIN network; showing '\
            f'{e(g.get("time", "nothing yet"))})</span>' if g.get("error") else ""
    if g.get("gpu"):
        gp = g["gpu"]
        out.append(f'<div class="card"><h3>Step 5.2: GPU baselines (BRIN GPU cluster) &middot; {pct(gp["frac"])}{stale}</h3>')
        for r in gp["runs"]:
            out.append(f'<div class="row" style="grid-template-columns: 1fr 160px 44px"><span>{e(r["label"])}'
                       f'<span class="note">{r["seeds"]} of {SEEDS} seeds</span></span>'
                       f'{bar(r["frac"], thin=True)}<span class="num">{pct(r["frac"])}</span></div>')
        watch = "on: our jobs give way when the mentor's job needs the GPU" if gp["watcher"] == "on" else "off"
        out.append(f'<div class="jobs">{job_lines(g.get("jobs", []), {"il5.2"}, "the mentor&#39;s jobs")}'
                   f'<div>watcher {watch}</div></div></div>')
    elif stale:
        out.append(f'<div class="card"><h3>Step 5.2: GPU baselines{stale}</h3></div>')

    out.append(f'<footer>How the numbers are made: each roadmap step has an effort estimate in weeks and a done '
               f'fraction (docs/progress_steps.tsv, updated by hand as steps finish). Steps 4.1, 4.2 and 5.2 also count '
               f'running jobs: simulated time done out of planned for the MD, seeds done (weighted by run time) for the '
               f'GPU baselines. The overall number is the effort-weighted mean; total planned effort {total:.0f} weeks.'
               f'</footer></main></body></html>')
    return "".join(out)


def build(offline=False):
    cache, now = collect(offline)
    return page(cache, now, serve=False), cache, now


def serve(port, offline):
    state = {"t": 0, "html": ""}

    class H(BaseHTTPRequestHandler):
        def do_GET(self):
            if self.path not in ("/", "/index.html"):
                self.send_error(404)
                return
            if time.time() - state["t"] > 120:
                cache, now = collect(offline)
                state.update(t=time.time(), html=page(cache, now, serve=True))
            body = state["html"].encode()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *a):
            pass

    print(f"progress page on http://127.0.0.1:{port} (Ctrl+C to stop)", flush=True)
    ThreadingHTTPServer(("127.0.0.1", port), H).serve_forever()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--serve", action="store_true", help="serve on localhost, rebuilt on reload")
    p.add_argument("--port", type=int, default=8765)
    p.add_argument("--offline", action="store_true", help="do not contact the clusters")
    p.add_argument("--no-open", action="store_true", help="write progress.html without opening it")
    a = p.parse_args()
    if a.serve:
        serve(a.port, a.offline)
        sys.exit()
    doc, cache, now = build(a.offline)
    open(OUT, "w").write(doc)
    print(f"-> {OUT}")
    if not a.no_open:
        webbrowser.open("file://" + OUT)
