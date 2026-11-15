import csv
import json

import pytest

from conftest import BED, VEP

from tmb_msi.cli import main
from tmb_msi.config import load_config


def rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_report_outputs(tmp_path, data_dir):
    prefix = tmp_path / "out" / "S1"
    rc = main(["report", "--vcf", str(VEP), "--tmb-bed", str(BED), "--msi-raw", str(data_dir / "msisensor_pro.txt"),
               "--msi-tool", "msisensor-pro", "--sample", "S1", "--out-prefix", str(prefix)])
    assert rc == 0
    tmb = rows(f"{prefix}.tmb.tsv")[0]
    assert (tmb["TMB_mut_per_Mb"], tmb["TMB_status"], tmb["counted_variants"]) == ("8.0", "Low", "8")
    variants = rows(f"{prefix}.tmb_variants.tsv")
    assert len(variants) == 23 and sum(v["TMB_Counted"] == "Yes" for v in variants) == 8
    assert rows(f"{prefix}.tmb_funnel.tsv")[-1]["remaining"] == "8"
    msi = rows(f"{prefix}.msi.tsv")[0]
    assert (msi["tool"], msi["status"], msi["cutoff_pct"]) == ("msisensor-pro", "MSI-H", "10")
    summary = dict(r.values() for r in rows(f"{prefix}.summary.tsv"))
    assert summary["MSI status"] == "MSI-H" and summary["TMB status"] == "Low (High >= 10 mut/Mb)"
    report = json.loads(open(f"{prefix}.json").read())
    assert report["tmb"]["counted_variants"] == 8 and report["msi"]["status"] == "MSI-H"


def test_clinical_view(tmp_path):
    prefix = tmp_path / "S1"
    main(["report", "--vcf", str(VEP), "--tmb-bed", str(BED), "--out-prefix", str(prefix)])
    kept = {int(r["POS"]) for r in rows(f"{prefix}.filtered.tsv")}
    assert 1000200 in kept          # weak_evidence, rescued by COSMIC count 15 >= hotspot_rescue 10
    assert 500400 in kept           # ClinVar pathogenic
    assert 2000100 in kept          # germline-like calls stay in the clinical view
    for pos in (500300, 140000500, 140000530, 500100, 2000400, 1000500, 1000400):
        assert pos not in kept      # hint, hint, hint, intronic, synonymous, VAF < 5%, alt reads < 5
    assert len(kept) == 14


def test_config_file_and_overrides(tmp_path):
    conf = tmp_path / "t.conf"
    conf.write_text("# test\ntmb_count_synonymous=0\ntmb_cosmic_exclude=50   # TSO500 style\n"
                    "exclude_genes='^(HLA-|GENEF)'\nmsi_cutoff=\"\"\n")
    cfg = load_config(conf)
    assert cfg["tmb_count_synonymous"] == "0" and cfg["tmb_cosmic_exclude"] == "50"
    assert cfg["exclude_genes"] == "^(HLA-|GENEF)" and cfg["msi_cutoff"] == ""
    prefix = tmp_path / "S2"
    assert main(["report", "--vcf", str(VEP), "--tmb-bed", str(BED), "--config", str(conf),
                 "--set", "tmb_high_cutoff=6", "--out-prefix", str(prefix)]) == 0
    tmb = rows(f"{prefix}.tmb.tsv")[0]
    assert tmb["counted_variants"] == "6" and tmb["TMB_status"] == "High"
    assert not any(r["Gene"] == "GENEF" for r in rows(f"{prefix}.filtered.tsv"))
    with pytest.raises(SystemExit, match="unknown setting"):
        main(["report", "--vcf", str(VEP), "--tmb-bed", str(BED), "--set", "nope=1", "--out-prefix", str(prefix)])


def test_table_input(tmp_path):
    from tmb_msi.table import vcf_to_table
    df, _ = vcf_to_table(VEP)
    table = tmp_path / "S3.annotated.tsv"
    df.to_csv(table, sep="\t", index=False)
    assert main(["report", "--table", str(table), "--tmb-bed", str(BED), "--out-prefix", str(tmp_path / "S3")]) == 0
    assert rows(tmp_path / "S3.tmb.tsv")[0]["counted_variants"] == "8"
    assert rows(tmp_path / "S3.tmb.tsv")[0]["sample"] == "S3"


def test_msi_command(tmp_path, data_dir):
    out = tmp_path / "S1.msi.tsv"
    assert main(["msi", "--input", str(data_dir / "msisensor2_few_sites.txt"), "--tool", "msisensor2",
                 "--sample", "S1", "--out", str(out)]) == 0
    r = rows(out)[0]
    assert r["status"] == "Indeterminate (sites<50)" and r["total_sites"] == "38"
    assert main(["msi", "--input", str(data_dir / "msisensor2_few_sites.txt"), "--tool", "msisensor2",
                 "--sample", "S1", "--out", str(out), "--min-sites", "30"]) == 0
    assert rows(out)[0]["status"] == "MSI-H"


def test_territory_command(tmp_path, data_dir):
    out = tmp_path / "callable.bed"
    assert main(["territory", "--quantized", str(data_dir / "sample.tmb_depth.quantized.bed.gz"),
                 "--min-dp", "100", "--base-bed", str(data_dir / "panel_cds.bed"), "--out", str(out)]) == 0
    assert out.read_text().splitlines() == [
        "chr1\t1000000\t1100000", "chr1\t1120000\t1250000", "chr2\t500000\t650000"]


def test_batch_summary(tmp_path, data_dir):
    p1, p2 = tmp_path / "S1", tmp_path / "S2"
    main(["report", "--vcf", str(VEP), "--tmb-bed", str(BED), "--sample", "S1", "--msi-raw",
          str(data_dir / "msisensor2.txt"), "--out-prefix", str(p1)])
    main(["report", "--vcf", str(VEP), "--tmb-bed", str(BED), "--sample", "S2", "--out-prefix", str(p2)])
    out = tmp_path / "TMB_MSI_summary.tsv"
    assert main(["batch-summary", str(p1), str(p2), "--out", str(out)]) == 0
    r = rows(out)
    assert [x["sample"] for x in r] == ["S1", "S2"]
    assert r[0]["MSI_status"] == "MSS" and r[1]["MSI_status"] == "NA" and r[1]["TMB_variants"] == "8"


def test_missing_input_error(tmp_path, capsys):
    assert main(["report", "--vcf", str(tmp_path / "absent.vcf"), "--tmb-bed", str(BED),
                 "--out-prefix", str(tmp_path / "x")]) == 2
