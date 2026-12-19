"""Paper outline gap M4: which second target could test the component-level null test beyond CO2?

Reads only the NIST ILThermo search listings (ILT2/ilsearch: one line per data set with its reference, property,
components and number of points; no data values are downloaded) for
  - other gases in binary systems with one ionic liquid: composition at phase equilibrium (xcJP), equilibrium
    pressure (gGNp) and Henry's law constant (lwkH);
  - properties of the pure ionic liquids (one component): density, viscosity, heat capacity, surface tension,
    electrical conductivity, refractive index, melting temperature;
and counts, per candidate target, the data sets, points, ILs and publications, in all and restricted to ILs made of
our 62 ions (both ions among the 39 cations and 23 anions of the CO2 dataset), and the number of our anions and
cations covered. Grouped shift needs many anions, so 'anions' and 'points on our ions' are the numbers that matter.

IL names are matched to our ions by name: the cation and anion names are learned from the ILThermo names of the 462
CO2 data sets matched earlier (data/raw/matched_ilthermo_targets.csv; common word prefix of the ILs that share a
cation, common word suffix of those that share an anion), and every one of those names must parse back to its own
ions (case ignored). Other spellings of the same ion are missed, so the counts on our ions are lower bounds.

Output: data/curation/second_target_scout.csv
Run from the repository root:
    python scripts/scout_ilthermo_targets.py [--cache DIR]      (listings cached in DIR; default a temp folder)
"""
import json
import os
import sys
import tempfile
import time
import urllib.parse
import urllib.request

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MATCHED = os.path.join(ROOT, "data", "raw", "matched_ilthermo_targets.csv")
OUT = os.path.join(ROOT, "data", "curation", "second_target_scout.csv")
URL = "https://ilthermo.boulder.nist.gov/ILT2/ilsearch?"
GASES = ["carbon dioxide", "nitrogen", "methane", "hydrogen (normal)", "oxygen", "argon", "carbon monoxide", "sulfur dioxide",
         "hydrogen sulfide", "nitrous oxide", "ammonia", "ethane", "ethene", "propane", "propene", "butane", "xenon",
         "krypton", "difluoromethane", "trifluoromethane", "pentafluoroethane", "1,1-difluoroethane",
         "1,1,1,2-tetrafluoroethane", "2,3,3,3-tetrafluoroprop-1-ene"]
GAS_PROPS = {"xcJP": "composition at phase equilibrium", "gGNp": "equilibrium pressure", "lwkH": "Henry's law constant"}
EXACT = {}
PURE_PROPS = {"jBwV": "density", "tplC": "viscosity", "Qneg": "heat capacity (constant p)", "CTsx": "surface tension",
              "LCor": "electrical conductivity", "FoWP": "refractive index", "LPuZ": "normal melting temperature"}


def search(cache, **q):
    q = {"cmp": "", "ncmp": "", "year": "", "auth": "", "keyw": "", "prp": "", **q}
    name = "_".join(f"{k}-{v}" for k, v in sorted(q.items()) if v).replace(" ", "+").replace("/", "")
    path = os.path.join(cache, name + ".json")
    if not os.path.exists(path):
        req = urllib.request.Request(URL + urllib.parse.urlencode(q, quote_via=urllib.parse.quote),
                                     headers={"User-Agent": "python-urllib (research data scouting)"})
        with urllib.request.urlopen(req, timeout=300) as r:
            body = r.read()
        open(path, "wb").write(body)
        time.sleep(1.0)
    d = json.load(open(path))
    h = d.get("header") or ["setid", "ref", "prp", "phases", "cmp1", "cmp2", "cmp3", "np", "nm1", "nm2", "nm3"]
    # rows of binary systems omit the trailing nm3; an empty result has no header
    return pd.DataFrame([list(r) + [None] * (len(h) - len(r)) for r in d["res"]], columns=h)


def splits(name):
    w = name.split(" ")
    return [(" ".join(w[:k]), " ".join(w[k:])) for k in range(1, len(w))]


def ion_names():
    """Cation and anion spellings from the matched CO2 sets. A word prefix is a cation name if it starts names of
    that cation with at least two different anions (and of no other cation); a word suffix likewise for anions.
    Names still unresolved get the rest of the name once the other ion's spelling is known."""
    m = pd.read_csv(MATCHED)[["il_name", "cation", "anion"]].drop_duplicates()
    m["il_name"] = m.il_name.str.lower()
    pre, suf = {}, {}
    for r in m.itertuples():
        for c, a in splits(r.il_name):
            pre.setdefault(c, set()).add((r.cation, r.anion))
            suf.setdefault(a, set()).add((r.cation, r.anion))
    cat = {s: next(iter(v))[0] for s, v in pre.items()
           if len({c for c, _ in v}) == 1 and len({a for _, a in v}) > 1}
    an = {s: next(iter(v))[1] for s, v in suf.items()
          if len({a for _, a in v}) == 1 and len({c for c, _ in v}) > 1}
    for _ in range(5):
        for r in m.itertuples():
            sp = splits(r.il_name)
            for c, a in sp:
                if cat.get(c) == r.cation and a not in an:
                    an[a] = r.anion
                if an.get(a) == r.anion and c not in cat:
                    cat[c] = r.cation
            if len(sp) == 1 and parse(r.il_name, cat, an) is None:   # two words: the split is unambiguous
                cat.setdefault(sp[0][0], r.cation)
                an.setdefault(sp[0][1], r.anion)
    EXACT.update({r.il_name: (r.cation, r.anion) for r in m.itertuples()
                  if parse(r.il_name, cat, an) is None})   # e.g. one-off spellings of both ions
    bad = [(r.il_name, parse(r.il_name, cat, an)) for r in m.itertuples()
           if parse(r.il_name, cat, an) != (r.cation, r.anion)]
    assert not bad, f"names that do not parse back: {bad[:5]}"
    return cat, an, set(m.cation), set(m.anion), set(zip(m.cation, m.anion))


def parse(name, cat, an):
    name = name.lower()   # the stored names are lower case, the listings are not
    if name in EXACT:
        return EXACT[name]
    hits = {(cat[c], an[a]) for c, a in splits(name) if c in cat and a in an}
    return hits.pop() if len(hits) == 1 else None


def summarise(target, kind, sets, il_col, cat, an, our_cations, our_anions, our_ils):
    sets = sets.copy()
    sets["ions"] = [parse(n, cat, an) if isinstance(n, str) else None for n in sets[il_col]]
    ours = sets[sets.ions.notna()]
    pairs = set(ours.ions)
    return dict(
        target=target, kind=kind, sets=len(sets), points=int(sets.np.sum()), ILs=sets[il_col].nunique(),
        publications=sets.ref.nunique(), sets_our_ions=len(ours), points_our_ions=int(ours.np.sum()),
        ILs_our_ions=len(pairs), ILs_in_co2_set=len(pairs & our_ils),
        anions=len({a for _, a in pairs}), cations=len({c for c, _ in pairs}),
        publications_our_ions=ours.ref.nunique(),
        top_anion_share=(ours.groupby(ours.ions.str[1]).np.sum().max() / max(ours.np.sum(), 1)) if len(ours) else 0)


def main():
    cache = sys.argv[sys.argv.index("--cache") + 1] if "--cache" in sys.argv else \
        os.path.join(tempfile.gettempdir(), "ilthermo_search")
    os.makedirs(cache, exist_ok=True)
    cat, an, our_cations, our_anions, our_ils = ion_names()
    print(f"ion names learned: {len(cat)} cation, {len(an)} anion spellings, {len(EXACT)} whole IL names "
          f"({len(set(cat.values()))} of {len(our_cations)} cations, {len(set(an.values()))} of {len(our_anions)} anions)")
    rows = []
    for gas in GASES:
        frames = []
        for prp, label in GAS_PROPS.items():
            s = search(cache, cmp=gas, ncmp=2, prp=prp)
            s = s[(s.nm1 == gas) | (s.nm2 == gas)].copy()
            s["il"] = s.nm2.where(s.nm1 == gas, s.nm1)
            s["prop"] = prp
            frames.append(s)
        s = pd.concat(frames)
        if len(s):
            r = summarise(gas, "gas in IL: " + "+".join(sorted(s.prop.unique())), s, "il", cat, an, our_cations,
                          our_anions, our_ils)
            r["of_which_henry_sets"] = int((s.prop == "lwkH").sum())
            rows.append(r)
        print(f"  {gas}: {len(s)} sets")
    for prp, label in PURE_PROPS.items():
        s = search(cache, ncmp=1, prp=prp)
        rows.append(summarise(label, "pure IL", s, "nm1", cat, an, our_cations, our_anions, our_ils))
        print(f"  {label}: {len(s)} sets")
    t = pd.DataFrame(rows).sort_values(["kind", "points_our_ions"], ascending=[True, False])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    t.to_csv(OUT, index=False, float_format="%.3f")
    pd.set_option("display.width", 250)
    print(t.drop(columns=["kind"]).to_string(index=False))


if __name__ == "__main__":
    main()
