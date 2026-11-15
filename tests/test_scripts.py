"""bin/run_msi.sh with stand-in MSIsensor tools (tests/fake_tools)."""
import csv
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FAKE = Path(__file__).parent / "fake_tools"


def run_msi(tmp_path, conf_text):
    conf = tmp_path / "t.conf"
    conf.write_text(conf_text)
    (tmp_path / "models").mkdir(exist_ok=True)
    bam = tmp_path / "S1.bam"
    bam.write_text("x")
    env = dict(os.environ, PATH=f"{FAKE}:{os.environ['PATH']}", FAKE_LOG=str(tmp_path / "args.txt"))
    r = subprocess.run([ROOT / "bin" / "run_msi.sh", "S1", bam, tmp_path / "msi", conf],
                       env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    row = next(csv.DictReader(open(tmp_path / "msi" / "S1.msi.tsv"), delimiter="\t"))
    return row, (tmp_path / "args.txt").read_text()


def test_msisensor2_tumour_only(tmp_path):
    row, args = run_msi(tmp_path, f'msi_baseline=""\nmsi_models="{tmp_path}/models"\nmsi_bed="/panel.bed"\n')
    assert row["tool"] == "msisensor2" and row["cutoff_pct"] == "20" and row["status"] == "MSS"
    assert args.startswith("msi -M") and "-e /panel.bed" in args


def test_msisensor_pro_with_baseline(tmp_path):
    row, args = run_msi(tmp_path, 'msi_baseline="/b/panel.list_baseline"\nmsi_cutoff=12\n')
    assert row["tool"] == "msisensor-pro" and row["cutoff_pct"] == "12" and row["status"] == "MSI-H"
    assert args.startswith("pro -d /b/panel.list_baseline")
