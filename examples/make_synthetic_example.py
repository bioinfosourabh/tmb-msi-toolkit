"""Generate the synthetic example in examples/data/ (no patient data).

A ~1.2 Mb panel-CDS territory, a Mutect2-style tumour-only VCF annotated in VEP CSQ format
with the population columns the toolkit reads (gnomAD 4.1, Regeneron ME incl. Indian),
Mutect2 INFO MMQ / AS_FilterStatus, a COSMIC sample count, and an MSIsensor-pro summary.
Gene names are invented.

Usage:  python examples/make_synthetic_example.py
"""

from __future__ import annotations

import random
from pathlib import Path

OUT = Path(__file__).parent / "data"
SEED = 2026
CSQ_FIELDS = ["Allele", "Consequence", "IMPACT", "SYMBOL", "Feature", "BIOTYPE", "CANONICAL",
              "gnomad41_exome_AF", "gnomad41_exome_AF_grpmax", "gnomad41_genome_AF", "RegeneronME_IND_AF"]
CODING = [("missense_variant", 55), ("synonymous_variant", 22), ("stop_gained", 6), ("frameshift_variant", 6),
          ("inframe_deletion", 3), ("splice_donor_variant", 2), ("splice_region_variant&intron_variant", 4)]
BASES = "ACGT"


def pick(rng, w):
    items, weights = zip(*w)
    return rng.choices(items, weights=weights, k=1)[0]


def main():
    rng = random.Random(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    targets = []
    for chrom in range(1, 23):
        pos = 1_000_000
        for _ in range(18):
            pos += rng.randint(50_000, 400_000)
            size = rng.randint(1_500, 4_500)
            targets.append((f"chr{chrom}", pos, pos + size, f"GENE{len(targets) + 1:03d}"))
            pos += size
    (OUT / "panel_cds.callable.bed").write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e, _ in targets))

    recs = []

    def add(t, filt="PASS", vaf=None, depth=None, cons=None, pop=("", "", "", ""), mmq=60, cosmic="", as_status="SITE",
            offtarget=False):
        chrom, s, e, gene = t
        pos = e + rng.randint(5_000, 30_000) if offtarget else rng.randint(s + 2, e - 2)
        cons = cons or pick(rng, CODING)
        ref = rng.choice(BASES)
        alt = rng.choice([b for b in BASES if b != ref])
        if cons == "frameshift_variant":
            ref, alt = (ref, ref + rng.choice(BASES)) if rng.random() < 0.5 else (ref + rng.choice(BASES), ref)
        elif cons == "inframe_deletion":
            ref, alt = ref + "".join(rng.choice(BASES) for _ in range(3)), ref
        depth = depth or rng.randint(120, 600)
        vaf = vaf if vaf is not None else min(0.9, max(0.06, rng.betavariate(2, 6)))
        alt_reads = max(1, round(depth * vaf))
        allele = alt[1:] or "-" if len(ref) != len(alt) else alt
        csq = "|".join([allele, cons, "MODERATE", gene, "ENST0001", "protein_coding", "YES", *pop])
        info = [f"AS_FilterStatus={as_status}", f"MMQ=60,{mmq}", f"CSQ={csq}"]
        if cosmic:
            info.insert(2, f"COSMIC_SAMPLE_COUNT={cosmic}")
        recs.append((chrom, pos, ref, alt, filt, ";".join(info), depth - alt_reads, alt_reads))

    T = targets
    for _ in range(30):
        add(rng.choice(T))                                                   # somatic coding calls
    for f in ["weak_evidence"] * 6 + ["strand_bias"] * 3 + ["germline"] * 3 + ["clustered_events", "slippage"]:
        add(rng.choice(T), filt=f, as_status=f.split(";")[0])               # caller-filtered
    for _ in range(4):
        add(rng.choice(T), depth=rng.randint(40, 95), vaf=0.2)              # below depth 100
    for _ in range(5):
        add(rng.choice(T), vaf=rng.uniform(0.01, 0.04), depth=400)          # below VAF 5%
    for _ in range(7):                                                       # common germline (gnomAD)
        af = f"{rng.choice([0.004, 0.012, 0.08, 0.21]):g}"
        add(rng.choice(T), vaf=rng.uniform(0.42, 0.55), cons="missense_variant", pop=(af, af, af, ""))
    for _ in range(4):                                                       # rare in gnomAD, common in Indian cohort
        add(rng.choice(T), vaf=rng.uniform(0.45, 0.55), cons="missense_variant",
            pop=("2e-05", "6e-05", "", f"{rng.choice([0.004, 0.011, 0.023]):g}"))
    for _ in range(3):                                                       # in gnomAD at low AF, VAF ~50%
        add(rng.choice(T), vaf=rng.uniform(0.46, 0.52), cons="missense_variant", pop=("3e-06", "1e-05", "", ""))
    for _ in range(4):                                                       # paralog reads
        add(rng.choice(T), mmq=rng.choice([34, 41, 46]), cons="missense_variant")
    for _ in range(10):                                                      # outside the territory
        add(rng.choice(T), offtarget=True, cons=rng.choice(["intron_variant", "3_prime_UTR_variant", "missense_variant"]))
    for _ in range(2):                                                       # recurrent hotspots
        add(rng.choice(T), cons="missense_variant", cosmic=str(rng.choice([180, 2400])), vaf=0.3)

    order = {f"chr{i}": i for i in range(1, 23)}
    recs.sort(key=lambda r: (order[r[0]], r[1]))
    header = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions of alternate alleles in the tumor">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">',
        '##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description="Filter status for each allele">',
        '##INFO=<ID=MMQ,Number=R,Type=Integer,Description="median mapping quality">',
        '##INFO=<ID=COSMIC_SAMPLE_COUNT,Number=A,Type=Integer,Description="COSMIC sample count (synthetic)">',
        f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: {"|".join(CSQ_FIELDS)}">',
        "##source=synthetic example (Mutect2-style, tumour-only)",
        "##tumor_sample=SYN_TUMOUR_01",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN_TUMOUR_01",
    ]
    for chrom, pos, ref, alt, filt, info, r, a in recs:
        header.append("\t".join([chrom, str(pos), ".", ref, alt, ".", filt, info, "GT:AD:AF:DP",
                                 f"0/1:{r},{a}:{a / (r + a):.3f}:{r + a}"]))
    (OUT / "SYN_TUMOUR_01.vep.vcf").write_text("\n".join(header) + "\n")
    (OUT / "SYN_TUMOUR_01.msisensor_pro.txt").write_text(
        "Total_Number_of_Sites\tNumber_of_Unstable_Sites\t%\n286\t9\t3.15\n")


if __name__ == "__main__":
    main()
