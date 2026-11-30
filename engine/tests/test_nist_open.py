"""NIST open data: PFAS interferent flag (bundled NIST list) and the DIMSpec consensus-spectrum step of tools/convert_nist_open.py."""
import os
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "tools"))

from hrms_nts.reference import load_pfas_interferents, pfas_interferents  # noqa: E402
from convert_nist_open import _consensus, mgf_to_msp  # noqa: E402


def test_interferent_list_loads_and_drops_nominal_masses():
    t = load_pfas_interferents()
    assert len(t) >= 25
    assert {"PFBA", "PFOS", "PFPeA"} <= set(t.pfas)
    assert not ((t.pfas_mz * 1000).round() % 1000 == 0).any()      # 630.0000 / 313.0000 rows removed


def test_flag_on_pfas_mz_only():
    df = pd.DataFrame({"mz": [212.9795, 498.9300, 300.1000, np.nan]})
    out = pfas_interferents(df)
    assert "PFBA" in out.pfas_interferents[0] and "3-oxo-dodecanoic acid" in out.pfas_interferents[0]
    assert "PFOS" in out.pfas_interferents[1] and "TDCA" in out.pfas_interferents[1]
    assert out.pfas_interferents[2] == "" and out.pfas_interferents[3] == ""
    # an unresolvable interferent: 13C2-PFUdA in-source fragment at 0.0001 Da from NMeFHpSAA
    f = pfas_interferents(pd.DataFrame({"mz": [519.9705]})).pfas_interferents[0]
    assert "13C2-PFUdA" in f and "+0 ppm" in f


def test_consensus_keeps_reproducible_fragments():
    s1 = (np.array([100.0, 150.0, 200.0, 333.3]), np.array([50.0, 100.0, 20.0, 5.0]))
    s2 = (np.array([100.0005, 150.0003, 200.0002]), np.array([40.0, 100.0, 30.0]))
    s3 = (np.array([100.0, 150.0, 250.0]), np.array([60.0, 100.0, 10.0]))
    a = _consensus([s1, s2, s3])
    mz = a[:, 0]
    assert len(a) == 3                                   # 333.3 and 250.0 occur in only 1 of 3 scans
    assert np.isclose(mz, 150.0, atol=1e-3).any() and a[:, 1].max() == 1000.0


def test_mgf_conversion(tmp_path):
    mgf = tmp_path / "x.mgf"
    mgf.write_text("BEGIN IONS\nPEPMASS=211.2056\nPRECURSOR_TYPE=[M+H]+\nIONMODE=Positive\nNAME=Test\n"
                   "INCHI=AXISYYRBXTVTFY-UHFFFAOYSA-N\nSMILES=CC\nIONIZATION=APCI\nSOURCE_INSTRUMENT=timsTOF\n"
                   "81.0686 11.2\n95.084 28.3\n211.2059 999\nEND IONS\n")
    out = tmp_path / "x.msp"
    assert mgf_to_msp(str(mgf), str(out), "test") == 1
    txt = out.read_text()
    assert "INCHIKEY: AXISYYRBXTVTFY-UHFFFAOYSA-N" in txt and "Num Peaks: 3" in txt and "INSTRUMENTTYPE: LC-APCI-timsTOF" in txt
    from hrms_nts.library import _iter_msp
    meta, peaks = next(_iter_msp(str(out)))
    assert float(meta["precursormz"]) == 211.2056 and len(peaks) == 3
