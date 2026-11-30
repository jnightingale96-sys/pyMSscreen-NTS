"""Convert the free NIST high-resolution MS/MS data sets into MSP files for the spectral library.

    python tools/convert_nist_open.py <nist_open_dir>

<nist_open_dir> holds the downloads from the NIST Public Data Repository (data.nist.gov, NIST licence: public domain in
the US, free worldwide licence elsewhere; acknowledge NIST and note changes):

    dimspec_pfas/dimspec_nist_pfas.sqlite   DIMSpec for PFAS (doi:10.18434/mds2-2905)
    dimspec_pa/pa_database.sqlite           DIMSpec for pyrrolizidine alkaloids (doi:10.18434/mds2-3750)
    plasticizers/plasticizer_Data.mgf       Plasticizer tandem mass spectral library, APCI-timsTOF (doi:10.18434/mds2-4111)

Writes NIST_DIMSpec_PFAS.msp, NIST_DIMSpec_PA.msp and NIST_plasticizers.msp into <nist_open_dir>.

Changes made to the NIST data (as the licence asks us to note): DIMSpec stores every MS/MS scan of a chromatographic peak;
only peaks that NIST identified at Level 1a, 1b, 2a or 2b are used, and their scans are merged into one consensus
spectrum (fragments within 10 ppm grouped, kept when present in at least half of the scans, mean relative intensity).
Peaks below 1 % of the base peak are dropped. Plasticizer spectra are copied unchanged apart from the MSP layout.
"""
from __future__ import annotations
import os
import sqlite3
import sys
import numpy as np

# The PA database names its compounds but carries no structure identifiers. InChIKey / SMILES from PubChem (looked up by
# name 2026-11-30; formulas agree with the NIST file). For co-eluting stereoisomer pairs the first name is used: both
# share the InChIKey first block that the library search matches on.
PA_STRUCTURES = {
    "Intermedine + Lycopsamine isomer": ("SFVVQRJOGUKCEG-OPQSFPLASA-N", "C[C@H]([C@@](C(C)C)(C(=O)OCC1=CCN2[C@H]1[C@@H](CC2)O)O)O"),
    "Heliotrine": ("LMFKRLGHEKVMNT-UJDVCPFMSA-N", "C[C@H]([C@@](C(C)C)(C(=O)OCC1=CCN2[C@H]1[C@H](CC2)O)O)OC"),
    "Intermedine-NO + Lycopsamine-NO isomer": ("DNAWGBOKUFFVMB-JXSDSIQZSA-N", "C[C@H]([C@@](C(C)C)(C(=O)OCC1=CC[N+]2([C@H]1[C@@H](CC2)O)[O-])O)O"),
    "Europine": ("ZNEMYFCJOCCUJN-VFFTVRQLSA-N", "C[C@@H]([C@](C(=O)OCC1=CCN2[C@H]1[C@H](CC2)O)(C(C)(C)O)O)OC"),
    "Heliotrine-N-oxide": ("QSTHEUSPIBEICI-MCAMCBDESA-N", "C[C@H]([C@@](C(C)C)(C(=O)OCC1=CC[N+]2([C@H]1[C@H](CC2)O)[O-])O)OC"),
    "Seneciphyllin": ("FCEVNJIUIMLVML-QPSVUOIXSA-N", "C/C=C\\1/CC(=C)[C@@](C(=O)OCC2=CCN3[C@H]2[C@@H](CC3)OC1=O)(C)O"),
    "Senecionine + Senecivernine isomer": ("HKODIGSRFALUTA-JTLQZVBZSA-N", "C/C=C\\1/C[C@H]([C@@](C(=O)OCC2=CCN3[C@H]2[C@@H](CC3)OC1=O)(C)O)C"),
    "Europine-N-oxide": ("UPYLKTQCLCBJQP-QMIVUERCSA-N", "C[C@@H]([C@](C(=O)OCC1=CC[N+]2([C@H]1[C@H](CC2)O)[O-])(C(C)(C)O)O)OC"),
    "Seneciphylline N-Oxide": ("COHUFMBRBUPZPA-TUSLHEEYSA-N", "C/C=C\\1/CC(=C)[C@@](C(=O)OCC2=CC[N+]3([C@H]2[C@@H](CC3)OC1=O)[O-])(C)O"),
    "Retrorsine": ("BCJMNZRQJAVDLD-CQRYIUNCSA-N", "C/C=C\\1/C[C@H]([C@@](C(=O)OCC2=CCN3[C@H]2[C@@H](CC3)OC1=O)(CO)O)C"),
    "Senecionine-NO + Senecivernine-NO isomer": ("PLGBHVNNYDZWGZ-GPUZEBNTSA-N", "C/C=C\\1/C[C@H]([C@@](C(=O)OCC2=CC[N+]3([C@H]2[C@@H](CC3)OC1=O)[O-])(C)O)C"),
    "Senkirkine": ("HPDHKHMHQGCNPE-QLJRNOHWSA-N", "C/C=C\\1/C[C@H]([C@@](C(=O)OC/C/2=C/CN(CC[C@H](C2=O)OC1=O)C)(C)O)C"),
    "Retrorsine N-Oxide": ("IDIMIWQPUHURPV-BJODLBMNSA-N", "C/C=C\\1/C[C@H]([C@@](C(=O)OCC2=CC[N@@+]3([C@H]2[C@@H](CC3)OC1=O)[O-])(CO)O)C"),
    "Echimidine": ("HRSGCYGUWHGOPY-LYHHMGRNSA-N", "C/C=C(/C)\\C(=O)O[C@@H]1CCN2[C@@H]1C(=CC2)COC(=O)[C@@]([C@H](C)O)(C(C)(C)O)O"),
    "Lasiocarpine": ("QHOZSLCIKHUPSU-LPLKQDONSA-N", "C/C=C(/C)\\C(=O)O[C@H]1CCN2[C@@H]1C(=CC2)COC(=O)[C@@]([C@H](C)OC)(C(C)(C)O)O"),
    "Echimidine N-Oxide": ("KDJGEXAPDZNXSD-KCFAIRMISA-N", "C/C=C(/C)\\C(=O)O[C@@H]1CC[N+]2([C@@H]1C(=CC2)COC(=O)[C@@]([C@H](C)O)(C(C)(C)O)O)[O-]"),
    "Lasiocarpine-N-oxide": ("AABILZKQMVKFHP-LRBDFNDQSA-N", "C/C=C(/C)\\C(=O)O[C@H]1CC[N+]2([C@@H]1C(=CC2)COC(=O)[C@@]([C@H](C)OC)(C(C)(C)O)O)[O-]"),
}

KEEP_CONFIDENCE =("Level 1", "Level 2a", "Level 2b")   # 'Level 1', 'Level 1a', 'Level 1b' (the two DIMSpec files label them differently)


def _consensus(scans, ppm=10.0, min_frac=0.5, min_rel=0.01):
    """scans: list of (mz array, intensity array). Returns an (n, 2) array of merged peaks (relative intensity 0-1000)."""
    pts = []
    for k, (mz, it) in enumerate(scans):
        if len(mz) == 0 or it.max() <= 0:
            continue
        rel = it / it.max()
        pts += [(m, r, k) for m, r in zip(mz, rel)]
    if not pts:
        return np.empty((0, 2))
    pts.sort()
    groups, cur = [], [pts[0]]
    for p in pts[1:]:
        if (p[0] - cur[-1][0]) / p[0] * 1e6 <= ppm:
            cur.append(p)
        else:
            groups.append(cur); cur = [p]
    groups.append(cur)
    n = len(scans); need = max(1, int(np.ceil(min_frac * n)))
    out = []
    for g in groups:
        if len({k for _, _, k in g}) < need:
            continue
        w = np.array([r for _, r, _ in g])
        out.append((float(np.average([m for m, _, _ in g], weights=w)), float(w.sum() / n)))
    if not out:
        return np.empty((0, 2))
    a = np.array(out)
    a[:, 1] = a[:, 1] / a[:, 1].max() * 1000.0
    return a[a[:, 1] >= min_rel * 1000.0]


def dimspec_to_msp(db, out_path, label):
    con = sqlite3.connect(db)
    q = lambda s, p=(): con.execute(s, p).fetchall()
    ion_state = dict(q("select id, name from norm_ion_states"))
    conf = {i: t for i, t in q("select id, import_text from norm_peak_confidence")}
    polarity = dict(q("select id, name from norm_polarity_types"))
    method = {r[0]: r for r in q("select id, polarity, ce_value, fragmentation from ms_methods")}
    frag = dict(q("select id, acronym from norm_fragmentation_types"))
    instr = {}
    for mid, model in q("select ms_methods_id, vendor_model from ms_descriptions"):
        instr.setdefault(mid, model)
    alias = {}
    for cid, typ, val in q("select a.compound_id, r.name, a.alias from compound_aliases a join norm_analyte_alias_references r on r.id=a.alias_type"):
        alias.setdefault((cid, typ), val)
    names = dict(q("select id, name from compounds"))
    formulas = dict(q("select id, formula from compounds"))
    peak_cpd = {}
    for pid, cid in q("select distinct peak_id, compound_id from compound_fragments where peak_id is not null and compound_id is not null"):
        peak_cpd.setdefault(pid, set()).add(cid)
    sample_method = dict(q("select id, ms_methods_id from samples"))
    ms2 = {}
    for pid, mz_s, it_s in q("select peak_id, measured_mz, measured_intensity from ms_data where ms_n=2"):
        ms2.setdefault(pid, []).append((np.array(mz_s.split(), float), np.array(it_s.split(), float)))
    n_out = n_skip = 0
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        for pid, sample_id, pmz, ion, cf in q("select id, sample_id, precursor_mz, ion_state, identification_confidence from peaks"):
            if not any(str(conf.get(cf, "")).startswith(k) for k in KEEP_CONFIDENCE):
                n_skip += 1; continue
            cids = peak_cpd.get(pid, set())
            if len(cids) != 1:
                n_skip += 1; continue
            cid = next(iter(cids))
            mid = sample_method.get(sample_id)
            m = method.get(mid)
            pol = polarity.get(m[1], "") if m else ""
            scans = ms2.get(pid, [])
            a = _consensus(scans)
            if len(a) < 3 or pol not in ("positive", "negative"):
                n_skip += 1; continue
            f.write(f"NAME: {names.get(cid, '')}\n")
            f.write(f"PRECURSORMZ: {pmz:.5f}\nPRECURSORTYPE: {ion_state.get(ion, '')}\nIONMODE: {pol.capitalize()}\n")
            ik, smi = alias.get((cid, "InChIKey"), ""), alias.get((cid, "SMILES"), "")
            if not ik and names.get(cid) in PA_STRUCTURES:
                ik, smi = PA_STRUCTURES[names[cid]]
            f.write(f"INCHIKEY: {ik}\nSMILES: {smi}\n")
            f.write(f"FORMULA: {formulas.get(cid) or ''}\n")
            f.write(f"COLLISIONENERGY: {m[2] if m else ''}\nINSTRUMENTTYPE: LC-ESI-{frag.get(m[3], '') if m else ''}\n")
            f.write(f"INSTRUMENT: {instr.get(mid, '')}\nSPECTRUMTYPE: MS2\n")
            f.write(f"COMMENT: {label}; NIST {conf.get(cf)}; consensus of {len(scans)} scans; peak_id {pid}\n")
            f.write(f"Num Peaks: {len(a)}\n")
            for mz, it in a:
                f.write(f"{mz:.5f}\t{it:.1f}\n")
            f.write("\n")
            n_out += 1
    con.close()
    return n_out, n_skip


def mgf_to_msp(mgf, out_path, label):
    n = 0
    with open(mgf, encoding="utf-8", errors="replace") as fi, open(out_path, "w", encoding="utf-8", newline="\n") as fo:
        meta, peaks = {}, []
        for line in fi:
            s = line.strip()
            if s == "BEGIN IONS":
                meta, peaks = {}, []
            elif s == "END IONS":
                if len(peaks) >= 3 and meta.get("PEPMASS"):
                    mode = meta.get("IONMODE", "")
                    fo.write(f"NAME: {meta.get('NAME', '')}\nPRECURSORMZ: {float(meta['PEPMASS'].split()[0]):.5f}\n")
                    fo.write(f"PRECURSORTYPE: {meta.get('PRECURSOR_TYPE', '')}\nIONMODE: {mode}\n")
                    ik = meta.get("INCHI", "")          # this file stores the InChIKey in the INCHI field
                    fo.write(f"INCHIKEY: {ik if len(ik) == 27 else ''}\nSMILES: {meta.get('SMILES', '')}\n")
                    fo.write(f"COLLISIONENERGY: {meta.get('COLLISION_ENERGY', '')}\n")
                    fo.write(f"INSTRUMENTTYPE: LC-{meta.get('IONIZATION', '')}-{meta.get('SOURCE_INSTRUMENT', '')}\nSPECTRUMTYPE: MS2\n")
                    fo.write(f"COMMENT: {label}\nNum Peaks: {len(peaks)}\n")
                    for mz, it in peaks:
                        fo.write(f"{mz}\t{it}\n")
                    fo.write("\n"); n += 1
            elif "=" in s and not s[0].isdigit():
                k, v = s.split("=", 1); meta[k.strip().upper()] = v.strip()
            elif s:
                p = s.split()
                if len(p) >= 2:
                    peaks.append((p[0], p[1]))
    return n


def main(d):
    jobs = [("dimspec_pfas/dimspec_nist_pfas.sqlite", "NIST_DIMSpec_PFAS.msp", "NIST DIMSpec PFAS doi:10.18434/mds2-2905"),
            ("dimspec_pa/pa_database.sqlite", "NIST_DIMSpec_PA.msp", "NIST DIMSpec pyrrolizidine alkaloids doi:10.18434/mds2-3750")]
    for src, out, label in jobs:
        p = os.path.join(d, src)
        if os.path.exists(p):
            n, skip = dimspec_to_msp(p, os.path.join(d, out), label)
            print(f"{out}: {n} spectra ({skip} peaks skipped: below Level 2b, mixed compounds or < 3 fragments)")
    p = os.path.join(d, "plasticizers", "plasticizer_Data.mgf")
    if os.path.exists(p):
        n = mgf_to_msp(p, os.path.join(d, "NIST_plasticizers.msp"), "NIST plasticizer library (APCI-timsTOF) doi:10.18434/mds2-4111")
        print(f"NIST_plasticizers.msp: {n} spectra")


if __name__ == "__main__":
    main(sys.argv[1])
