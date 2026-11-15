import pytest
from conftest import ANNOVAR, COUNTED, VEP, VEP_GZ, counted, reason, run_tmb

from tmb_msi.tmb import Bed, Settings, _coding_class, _first_changed_pos0, _vtype, tmb_funnel


@pytest.mark.parametrize("vcf", [VEP, VEP_GZ, ANNOVAR])
def test_default_rules(vcf):
    df, tmb = run_tmb(vcf)
    assert counted(df) == COUNTED
    assert tmb["counted_variants"] == 8
    assert (tmb["counted_SNV"], tmb["counted_MNV"], tmb["counted_indel"]) == (4, 1, 3)
    assert tmb["callable_Mb"] == 1.0
    assert tmb["TMB_mut_per_Mb"] == 8.0
    assert tmb["TMB_status"] == "Low"
    assert tmb["synonymous_counted"] == "Yes" and tmb["cosmic_exclude_count"] == "off"


@pytest.mark.parametrize("pos,alt,expected", [
    (1000200, None, "FILTER=weak_evidence"),
    (1500000, None, "outside panel CDS with depth>=100"),
    (1000300, None, "DP<100"),
    (1000400, None, "DP<100; alt reads<5"),
    (1000500, None, "VAF<0.05"),
    (2000100, None, "population AF>=0.001"),
    (2000200, None, "population AF>=0.001"),                 # Regeneron ME Indian AF 0.003 only
    (2000300, None, "germline-like VAF and present in population database"),
    (500100, None, "non-coding"),
    (500150, None, "non-coding"),                            # splice donor is not a coding term
    (500300, None, "low mappability"),
    (140000200, "G", "FILTER=strand_bias"),                  # allele-specific filter
    (140000500, None, "FILTER=clustered_events"),
])
@pytest.mark.parametrize("vcf", [VEP, ANNOVAR])
def test_exclusion_reasons(vcf, pos, alt, expected):
    df, _ = run_tmb(vcf)
    assert reason(df, pos, alt) == expected


def test_funnel():
    df, _ = run_tmb()
    f = {r["step"]: (r["removed"], r["failing_rule"], r["remaining"]) for r in tmb_funnel(df)}
    assert f["input"][2] == 23
    assert f["filter"] == (5, 5, 18)
    assert f["territory"] == (1, 1, 17)
    assert f["coding"] == (2, 2, 15)
    assert f["vaf"] == (1, 1, 14)
    assert f["dp"] == (2, 2, 12)
    assert f["alt"] == (0, 1, 12)          # v05 fails depth first
    assert f["population"] == (3, 3, 9)
    assert f["artefact"] == (1, 1, 8)
    assert f["cosmic"] == (0, 0, 8)


def test_synonymous_switch():
    df, tmb = run_tmb(settings=Settings(tmb_no_synonymous=True))
    assert tmb["counted_variants"] == 7
    assert reason(df, 2000400) == "synonymous (not counted)"


def test_cosmic_exclusion():
    df, tmb = run_tmb(settings=Settings(tmb_cosmic_exclude=50))
    assert tmb["counted_variants"] == 7
    assert reason(df, 500400) == "COSMIC count>=50"


def test_germline_vaf_band():
    # with an empty band the in-database variant at VAF 0.5 is counted
    df, tmb = run_tmb(settings=Settings(tmb_germline_vaf_low=0.9, tmb_germline_vaf_high=0.9,
                                        tmb_germline_vaf_hom=1.1))
    assert reason(df, 2000300) == "."
    assert tmb["counted_variants"] == 9


def test_depth_thresholds():
    df, tmb = run_tmb(settings=Settings(tmb_min_dp=50, tmb_min_alt=4))
    assert reason(df, 1000300) == "."           # DP 60 now passes
    assert reason(df, 1000400) == "."           # DP 70, 4 alt reads
    assert tmb["counted_variants"] == 10


def test_high_cutoff_and_small_territory():
    _, tmb = run_tmb(settings=Settings(tmb_high=8))
    assert tmb["TMB_status"] == "High"


def test_population_table(data_dir):
    df, tmb = run_tmb(pop_table=data_dir / "population_af.tsv")
    # chr1:1000100 C>T has cohort AF 0.004; the C>G entry at the same position must not match
    assert reason(df, 1000100) == "population AF>=0.001"
    assert tmb["counted_variants"] == 7


def test_first_changed_base_and_indel_edge(data_dir):
    assert _first_changed_pos0(100, "C", "T") == 99
    assert _first_changed_pos0(100, "CA", "C") == 100       # deletion: first deleted base
    assert _first_changed_pos0(100, "A", "AGG") == 100
    assert _first_changed_pos0(100, "AT", "GC") == 99
    bed = Bed(str(data_dir / "tmb_callable.bed"))
    assert bed.bp == 1_000_000
    assert bed.contains("chr1", 1_249_999) and not bed.contains("chr1", 1_250_000)
    df, _ = run_tmb()
    assert reason(df, 1250000) == "."     # anchor inside, first deleted base on the edge


def test_coding_class_sources():
    assert _coding_class({"Consequence": "missense_variant&splice_region_variant"}) == "coding"
    assert _coding_class({"Consequence": "synonymous_variant"}) == "synonymous"
    assert _coding_class({"Consequence": "splice_donor_variant&intron_variant"}) == "noncoding"
    assert _coding_class({"Consequence": "", "ExonicFunc.refGeneWithVer": "stopgain"}) == "coding"
    assert _coding_class({"ExonicFunc.refGeneWithVer": "synonymous SNV"}) == "synonymous"
    assert _coding_class({}) == "noncoding"
    assert [_vtype("A", "G"), _vtype("AT", "GC"), _vtype("A", "AT")] == ["SNV", "MNV", "INDEL"]


def test_empty_territory(tmp_path):
    from tmb_msi.enrich import add_artefact_hints, enrich
    from tmb_msi.table import vcf_to_table
    from tmb_msi.tmb import compute_tmb
    empty = tmp_path / "empty.bed"
    empty.write_text("")
    df, s = vcf_to_table(VEP)
    _, tmb = compute_tmb(add_artefact_hints(enrich(df)), Bed(str(empty)), Settings(), s)
    assert tmb["TMB_mut_per_Mb"] == "NA" and tmb["TMB_status"].startswith("NA")
