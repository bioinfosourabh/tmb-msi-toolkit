import pandas as pd
import pytest
from conftest import ANNOVAR, VEP

from tmb_msi.enrich import _effective_filter, _origin_hint, add_artefact_hints, enrich
from tmb_msi.table import _pick_csq, choose_tumor_sample, vcf_to_table
from tmb_msi.vcf import VcfHeader, read_vcf


def test_vcf_to_table_vep():
    df, sample = vcf_to_table(VEP)
    assert sample == "TUMOUR" and len(df) == 23
    v16 = df[df.POS == 140000200]
    assert list(v16.ALT) == ["A", "G"]
    assert list(v16.AS_FilterStatus) == ["SITE", "strand_bias"]
    assert list(v16.AD_ALT) == ["30", "20"] and list(v16.MMQ) == ["60,60", "60,60"]
    assert list(v16.Consequence) == ["missense_variant", "synonymous_variant"]
    v01 = df[df.POS == 1000100].iloc[0]
    assert v01.Consequence == "missense_variant"          # PICK entry, not the intronic transcript
    v13 = df[df.POS == 500200].iloc[0]
    assert v13.Consequence == "frameshift_variant"        # VEP allele '-' matched
    assert df[df.POS == 2000200].iloc[0]["RegeneronME_IND_AF"] == "0.003"
    assert df[df.POS == 500400].iloc[0]["COSMIC_SAMPLE_COUNT"] == "120"


def test_vcf_to_table_annovar():
    df, _ = vcf_to_table(ANNOVAR)
    assert len(df) == 23
    row = df[df.POS == 1000100].iloc[0]
    assert row["ExonicFunc.refGeneWithVer"] == "nonsynonymous SNV" and row.Gene == "GENEA"
    assert df[df.POS == 2000100].iloc[0]["gnomad41_exome_AF"] == "0.02"


def test_effective_filter():
    assert _effective_filter("PASS", "SITE") == "PASS"
    assert _effective_filter("PASS", "") == "PASS"
    assert _effective_filter("PASS", "strand_bias&weak_evidence") == "strand_bias;weak_evidence"
    assert _effective_filter("", "") == "."


def test_origin_hint():
    assert _origin_hint("germline", None, 0.5).startswith("Likely germline (Mutect2")
    assert _origin_hint("PASS", 0.02, 0.1) == "Likely germline (population AF >= 1%)"
    assert _origin_hint("PASS", 0.002, 0.1) == "Possible germline (population AF >= 0.1%)"
    assert _origin_hint("PASS", 1e-5, 0.5) == "Possible germline (VAF germline-compatible, in population DB)"
    assert _origin_hint("PASS", None, 0.9) == "Undetermined (VAF germline-compatible)"
    assert _origin_hint("PASS", None, 0.2) == "Undetermined (possible somatic)"


def test_population_max_af_and_vaf():
    df = pd.DataFrame({"FILTER": ["PASS"], "AD_REF": ["75"], "AD_ALT": ["25"],
                       "gnomad41_exome_AF": ["0.001&0.0004"], "RegeneronME_IND_AF": ["0.02"],
                       "COSMIC_GS_SAMPLE_COUNT": ["3,7"]})
    out = enrich(df)
    assert out.loc[0, "VAF_num"] == 0.25
    assert out.loc[0, "Population_Max_AF"] == 0.02
    assert out.loc[0, "COSMIC_Sample_Count"] == 7


def test_artefact_hints():
    df, _ = vcf_to_table(VEP)
    out = add_artefact_hints(enrich(df))
    h = dict(zip(out.POS, out.Artefact_Hint))
    assert h[140000500].startswith("Low-VAF clustered event")
    assert h[140000530].startswith("Concordant-VAF cluster (partner chr7:140000560")
    assert h[140000560].startswith("Concordant-VAF cluster (partner chr7:140000530")
    assert h[500300].startswith("Low mappability (alt-read median MAPQ 35")
    assert h[1000100] == "."


def test_pick_csq_order():
    e = [{"Consequence": "intron_variant"}, {"Consequence": "stop_gained"}, {"Consequence": "missense_variant"}]
    assert _pick_csq(e)["Consequence"] == "stop_gained"
    e[2]["CANONICAL"] = "YES"
    assert _pick_csq(e)["Consequence"] == "missense_variant"
    assert _pick_csq([]) == {}


def test_tumour_sample_choice():
    h = VcfHeader(samples=["N", "T"], normal_sample="N")
    assert choose_tumor_sample(h, None) == "T"
    assert choose_tumor_sample(VcfHeader(samples=["X"]), None) == "X"
    with pytest.raises(ValueError):
        choose_tumor_sample(VcfHeader(samples=["A", "B"]), None)
    with pytest.raises(ValueError):
        choose_tumor_sample(h, "Z")
    header, _ = read_vcf(VEP)
    assert header.tumor_sample == "TUMOUR"
