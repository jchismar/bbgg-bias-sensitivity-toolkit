#!/usr/bin/env python3
"""Multi-mass bias-test setup: workspaces, expected limits, generation workspaces, and the job list.

Blinding: nothing here fits or counts data in 120-130 GeV. Truth shapes are the fTest sideband fits
(MGG_FIT_FULL_RANGE = false) plus extra functions fitted to the sidebands; per-truth normalisation is
N_sb / f_sb(truth). Expected limits use the prefit Asimov dataset (-t -1, no fit to data).

Per mass and category:
  * significance test (all categories): toys from each truth, fitted with the analysis model
    (the category's own card, pdfindex floating = envelope, or bern1 alone if <10 SB events) and with the truth.
    r_inj = 0 (10k toys), r_exp(comb) and 3 r_exp(comb) (2k toys each).
  * mu-bias test (categories with >= 10 SB events): same truths, own card, FitDiagnostics --robustFit 1,
    envelope floating and samefit, window r_inj +/- 2.5 r_exp(cat) (~5 sigma), 1000 toys,
    r_inj = 0, r_exp(comb), 3 r_exp(comb).
usage: mm_setup.py <NAME> <outdir> <rexp tags, comma-sep> <tested tags, comma-sep> [skip-r0 tags]
  rexp tags: card sets combined (combineCards) for the injected r_exp(comb), e.g. M900_v4,M900_boosted_v2
  tested tags: card sets whose categories are tested; skip-r0 tags: no r_inj = 0 jobs (already run elsewhere)
"""
import json, os, re, subprocess, sys, zlib
NAME, OUT = sys.argv[1], os.path.abspath(sys.argv[2])
RTAGS, TTAGS = sys.argv[3].split(","), sys.argv[4].split(",")
SKIP0 = sys.argv[5].split(",") if len(sys.argv) > 5 else []
TAG = NAME
R = os.path.dirname(os.path.abspath(__file__))
FF = os.environ["VK_FF"]
CD = lambda t: f"{FF}/Combine/Datacard_2016-2025_cats_{t}"
BK = lambda t: f"{FF}/Combine/Models_{t}/background"
XRTD = ("--X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants "
        "--X-rtd MINIMIZER_multiMin_maskConstraints --X-rtd MINIMIZER_multiMin_maskChannels=2 --X-rtd ADDNLL_RECURSIVE=1")
NT = 500  # toys per job
os.makedirs(f"{OUT}/ws", exist_ok=True)

def sh(cmd, log=None):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if log:
        open(log, "w").write(r.stdout + r.stderr)
    if r.returncode:
        sys.exit(f"[ERROR] {cmd}\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    return r.stdout

def abs_card(t, src, dst, bkg_override=None, cat=None):
    txt = open(src).read()
    if bkg_override:
        txt = txt.replace(f"./../Models_{t}/background/CMS-HGG_multipdf_{cat}.root", bkg_override)
    txt = re.sub(r"(?m)^(shapes\s+\S+\s+\S+\s+)\./", r"\g<1>" + CD(t) + "/", txt)
    open(dst, "w").write(txt)

def rexp(ws, name):
    for extra in ("", "--rMax 1000", "--rMax 1000000"):
        o = sh(f"cd {OUT}/ws && combine -M AsymptoticLimits -d {ws} -m 125 -t -1 --run blind -n _{name} {extra}")
        m = re.search(r"Expected 50.0%: r < ([0-9.eE+-]+)", o)
        if m: return float(m.group(1))
    sys.exit(f"[ERROR] no expected limit for {name}")

def seed(*a):
    return 100000 + zlib.crc32("_".join(map(str, a)).encode()) % 800000

info = {"tag": NAME, "rexp_tags": RTAGS, "tested_tags": TTAGS, "cats": {}}
for t in RTAGS:
    abs_card(t, f"{CD(t)}/Datacard_2016-2025_allcats.txt", f"{OUT}/ws/allcats_{t}.txt")
sh(f"cd {OUT}/ws && combineCards.py " + " ".join(f"{t.replace('_','')}=allcats_{t}.txt" for t in RTAGS) + " > allcats.txt")
sh(f"text2workspace.py {OUT}/ws/allcats.txt -m 125 -o {OUT}/ws/allcats.root", f"{OUT}/ws/t2w_allcats.log")
RC = rexp(f"{OUT}/ws/allcats.root", "comb")
info["rexp_comb"] = RC
RINJ = [0.0, RC, 3 * RC]
cats = {}
for t in TTAGS:
    for c, ci in json.loads(sh(f"python3 {R}/inspect_mass.py {BK(t)}").strip().splitlines()[-1]).items():
        cats[c] = dict(ci, cardtag=t)
jobs = []
for cat, ci in cats.items():
    t0 = ci["cardtag"]; CARDDIR, BKG = CD(t0), BK(t0)
    P, NORM = f"pdfindex_hgg_{cat}_13TeV", f"shapeBkg_bkg_mass_{cat}__norm"
    abs_card(t0, f"{CARDDIR}/Datacard_2016-2025_{cat}.txt", f"{OUT}/ws/{cat}.txt")
    sh(f"text2workspace.py {OUT}/ws/{cat}.txt -m 125 -o {OUT}/ws/{cat}.root", f"{OUT}/ws/t2w_{cat}.log")
    rc = rexp(f"{OUT}/ws/{cat}.root", cat)
    gen = json.loads(sh(f"python3 {R}/build_gen_ws.py {BKG}/CMS-HGG_multipdf_{cat}.root {cat} "
                        f"{OUT}/ws/gen_multipdf_{cat}.root").strip().splitlines()[-1])
    abs_card(t0, f"{CARDDIR}/Datacard_2016-2025_{cat}.txt", f"{OUT}/ws/gen_{cat}.txt", f"{OUT}/ws/gen_multipdf_{cat}.root", cat)
    sh(f"text2workspace.py {OUT}/ws/gen_{cat}.txt -m 125 -o {OUT}/ws/gen_{cat}.root", f"{OUT}/ws/t2w_gen_{cat}.log")
    nenv = len(ci["pdfs"])
    lowstat = ci["n_sideband"] < 10
    info["cats"][cat] = dict(ci, rexp_cat=rc, lowstat=lowstat, truths=gen["pdfs"], n_envelope=nenv)
    fitws, genws = f"{OUT}/ws/{cat}.root", f"{OUT}/ws/gen_{cat}.root"
    rmax_sig = 5 * rc + 5 * 3 * RC
    W = 2.5 * rc
    for t in gen["pdfs"]:
        k, N, tn = t["index"], t["norm"], t["name"]
        trws = fitws if k < nenv else genws
        for ri, r in enumerate(RINJ):
            if ri == 0 and t0 in SKIP0: continue
            # significance
            nj = 20 if r == 0 else 4
            for j in range(nj):
                s = seed(TAG, cat, "sig", k, ri, j)
                D = f"{OUT}/sig/{cat}/t{k}_{tn}/r{ri}/j{j}"
                T = f"higgsCombine_gen.GenerateOnly.mH125.{s}.root"
                SIG = f"-M Significance -m 125 --rMin 0 --rMax {rmax_sig:g} --cminDefaultMinimizerStrategy 0 {XRTD} --toysFile {T} -t {NT} -s {s}"
                jobs.append((ri, f"mkdir -p {D} && cd {D} && "
                    f"combine -M GenerateOnly -d {genws} -m 125 --setParameters MH=125,{P}={k},{NORM}={N} --freezeParameters MH,{P} "
                    f"--expectSignal {r:g} -t {NT} -s {s} --saveToys -n _gen > gen.log 2>&1 && "
                    f"combine -d {fitws} {SIG} --setParameters MH=125 --freezeParameters MH -n _fitAna > fitAna.log 2>&1 ; "
                    f"combine -d {trws} {SIG} --setParameters MH=125,{P}={k} --freezeParameters MH,{P} -n _fitTruth > fitTruth.log 2>&1 ; echo done {D}"))
            if lowstat:
                continue
            # mu bias
            lo, hi = r - W, r + W
            for mode in ("envelope", "samefit"):
                for j in range(1000 // NT):
                    s = seed(TAG, cat, "mu", k, ri, j)
                    D = f"{OUT}/mu/{cat}/{mode}/t{k}_{tn}/r{ri}/j{j}"
                    T = f"higgsCombine_gen.GenerateOnly.mH125.{s}.root"
                    fws, fpar = (fitws, f"--setParameters MH=125 --freezeParameters MH") if mode == "envelope" else \
                                (trws, f"--setParameters MH=125,{P}={k} --freezeParameters MH,{P}")
                    if mode == "envelope":   # FitDiagnostics segfaults when the pdfindex floats: MultiDimFit, then a tree_fit_sb
                        fit = (f"combine -M MultiDimFit --algo singles -d {fws} -m 125 -t {NT} -s {s} --toysFile {T} {fpar} "
                               f"--cminDefaultMinimizerStrategy 0 --robustFit 1 {XRTD} --rMin {lo:g} --rMax {hi:g} -n _fit > fit.log 2>&1 ; "
                               f"python3 $VK_JOBDIR/mdf_to_fitdiag.py higgsCombine_fit.MultiDimFit.mH125.{s}.root {NT} fitDiagnostics_fit.root >> fit.log 2>&1")
                    else:
                        fit = (f"combine -M FitDiagnostics -d {fws} -m 125 -t {NT} -s {s} --toysFile {T} {fpar} --skipBOnlyFit "
                               f"--cminDefaultMinimizerStrategy 0 --robustFit 1 --rMin {lo:g} --rMax {hi:g} -n _fit > fit.log 2>&1")
                    jobs.append((ri, f"mkdir -p {D} && cd {D} && "
                        f"combine -M GenerateOnly -d {genws} -m 125 --setParameters MH=125,{P}={k},{NORM}={N} --freezeParameters MH,{P} "
                        f"--expectSignal {r:g} -t {NT} -s {s} --saveToys -n _gen > gen.log 2>&1 && {fit} ; echo done {D}"))
    info["cats"][cat]["mu_window_halfwidth"] = W
    print(cat, ci["n_sideband"], "SB events, lowstat" if lowstat else "", "rexp_cat", rc, flush=True)
json.dump(info, open(f"{OUT}/info.json", "w"), indent=1)
with open(f"{OUT}/jobs.txt", "w") as f:
    for ri, j in sorted(jobs, key=lambda x: x[0]):
        f.write(j + "\n")
print(TAG, "rexp_comb", RC, "jobs", len(jobs))
