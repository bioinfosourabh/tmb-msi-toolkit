from pathlib import Path

import pytest

from tmb_msi.enrich import add_artefact_hints, enrich
from tmb_msi.table import vcf_to_table
from tmb_msi.tmb import Bed, Settings, compute_tmb

DATA = Path(__file__).parent / "data"
VEP = DATA / "somatic_vep.vcf"
VEP_GZ = DATA / "somatic_vep.vcf.gz"
ANNOVAR = DATA / "somatic_annovar.vcf"
BED = DATA / "tmb_callable.bed"

COUNTED = {
    ("chr1", 1000100, "C", "T"), ("chr1", 2000400, "C", "T"), ("chr2", 500200, "CTT", "C"),
    ("chr2", 500400, "C", "T"), ("chr7", 140000200, "T", "A"), ("chr7", 140000300, "A", "AGGC"),
    ("chr7", 140000400, "AT", "GC"), ("chr1", 1250000, "CA", "C"),
}


def run_tmb(vcf=VEP, settings=None, pop_table=None):
    from tmb_msi.table import add_population_table
    s = settings or Settings()
    s.apply_germline_bands()
    df, sample = vcf_to_table(vcf)
    if pop_table:
        df = add_population_table(df, pop_table)
    df = add_artefact_hints(enrich(df))
    return compute_tmb(df, Bed(str(BED)), s, sample)


def counted(df):
    return {(r.CHROM, int(r.POS), r.REF, r.ALT) for r in df.itertuples() if r.TMB_Counted == "Yes"}


def reason(df, pos, alt=None):
    hit = df[(df.POS.astype(int) == pos) & ((df.ALT == alt) if alt else True)]
    assert len(hit) == 1
    return hit.iloc[0]["TMB_Exclusion_Reason"]


@pytest.fixture(scope="session")
def data_dir():
    return DATA
