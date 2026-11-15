import pytest

from tmb_msi.msi import classify_msi, parse_msisensor, read_msi, write_msi_tsv


def test_parse_both_layouts(data_dir):
    assert parse_msisensor(data_dir / "msisensor2.txt") == {"total_sites": "612", "unstable_sites": "31", "score_pct": "5.07"}
    assert parse_msisensor(data_dir / "msisensor_pro.txt")["score_pct"] == "14.07"
    assert parse_msisensor(data_dir / "msisensor2_empty.txt")["total_sites"] is None
    bad = data_dir / "tmb_callable.bed"
    with pytest.raises(ValueError):
        parse_msisensor(bad)


def test_default_cutoffs_per_tool():
    assert classify_msi("S", "msisensor-pro", 540, 76, 14.07)["status"] == "MSI-H"     # cutoff 10
    assert classify_msi("S", "msisensor2", 540, 76, 14.07)["status"] == "MSS"          # cutoff 20
    assert classify_msi("S", "msisensor-pro", 540, 76, 14.07)["cutoff_pct"] == "10"
    assert classify_msi("S", "msisensor2", 500, 100, 20.0)["status"] == "MSI-H"        # inclusive


def test_cutoff_override_and_min_sites():
    assert classify_msi("S", "msisensor2", 540, 76, 14.07, cutoff=12)["status"] == "MSI-H"
    assert classify_msi("S", "msisensor2", 38, 15, 39.47)["status"] == "Indeterminate (sites<50)"
    assert classify_msi("S", "msisensor2", 38, 15, 39.47, min_sites=30)["status"] == "MSI-H"
    assert classify_msi("S", "msisensor2", None, None, None)["status"] == "NA"
    with pytest.raises(ValueError):
        classify_msi("S", "mantis", 1, 1, 1)


def test_tsv_roundtrip(tmp_path):
    row = classify_msi("S1", "msisensor2", 612, 31, 5.07)
    write_msi_tsv(row, tmp_path / "S1.msi.tsv")
    assert read_msi(tmp_path / "S1.msi.tsv") == row
    assert read_msi(tmp_path / "absent.tsv") == {}
