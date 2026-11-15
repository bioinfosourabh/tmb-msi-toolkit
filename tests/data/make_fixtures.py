"""Write the synthetic test fixtures in this directory (no patient data).

Each variant is designed to exercise one TMB rule; see README.md here for the table.
Run:  python tests/data/make_fixtures.py
"""

import gzip
from pathlib import Path

HERE = Path(__file__).parent
CSQ_FIELDS = ["Allele", "Consequence", "IMPACT", "SYMBOL", "Feature", "BIOTYPE", "CANONICAL", "PICK",
              "gnomad41_exome_AF", "gnomad41_genome_AF", "RegeneronME_IND_AF"]

# id, chrom, pos, ref, alts, FILTER, AS_FilterStatus, AD, DP, MMQ, per-alt csq
# (consequence, gene, gnomad exome, gnomad genome, Regeneron IND), COSMIC count, CLNSIG
V = [
    ("v01", "chr1", 1000100, "C", ["T"], "PASS", "SITE", "60,40", 100, "60,60", [("missense_variant", "GENEA", "", "", "")], "", ""),
    ("v02", "chr1", 1000200, "G", ["A"], "weak_evidence", "weak_evidence", "70,30", 100, "60,60", [("missense_variant", "GENEA", "", "", "")], "15", ""),
    ("v03", "chr1", 1500000, "A", ["G"], "PASS", "SITE", "50,50", 100, "60,60", [("missense_variant", "GENEB", "", "", "")], "", ""),
    ("v04", "chr1", 1000300, "C", ["A"], "PASS", "SITE", "50,10", 60, "60,60", [("missense_variant", "GENEA", "", "", "")], "", ""),
    ("v05", "chr1", 1000400, "G", ["T"], "PASS", "SITE", "66,4", 70, "60,60", [("missense_variant", "GENEA", "", "", "")], "", ""),
    ("v06", "chr1", 1000500, "A", ["T"], "PASS", "SITE", "192,8", 200, "60,60", [("missense_variant", "GENEA", "", "", "")], "", ""),
    ("v07", "chr1", 2000100, "C", ["T"], "PASS", "SITE", "80,20", 100, "60,60", [("missense_variant", "GENED", "0.02", "0.018", "")], "", ""),
    ("v08", "chr1", 2000200, "G", ["C"], "PASS", "SITE", "80,20", 100, "60,60", [("missense_variant", "GENED", "2e-05", "", "0.003")], "", ""),
    ("v09", "chr1", 2000300, "T", ["C"], "PASS", "SITE", "50,50", 100, "60,60", [("missense_variant", "GENED", "1e-05", "", "")], "", ""),
    ("v10", "chr1", 2000400, "C", ["T"], "PASS", "SITE", "70,30", 100, "60,60", [("synonymous_variant", "GENED", "", "", "")], "", ""),
    ("v11", "chr2", 500100, "G", ["A"], "PASS", "SITE", "70,30", 100, "60,60", [("intron_variant", "GENEE", "", "", "")], "", ""),
    ("v12", "chr2", 500150, "G", ["A"], "PASS", "SITE", "70,30", 100, "60,60", [("splice_donor_variant", "GENEE", "", "", "")], "", ""),
    ("v13", "chr2", 500200, "CTT", ["C"], "PASS", "SITE", "70,30", 100, "60,60", [("frameshift_variant", "GENEE", "", "", "")], "", ""),
    ("v14", "chr2", 500300, "G", ["A"], "PASS", "SITE", "70,30", 100, "60,35", [("missense_variant", "GENEE", "", "", "")], "", ""),
    ("v15", "chr2", 500400, "C", ["T"], "PASS", "SITE", "60,40", 100, "60,60", [("stop_gained", "GENEE", "", "", "")], "120", "Pathogenic"),
    ("v16", "chr7", 140000200, "T", ["A", "G"], "PASS", "SITE|strand_bias", "50,30,20", 100, "60,60,60",
     [("missense_variant", "GENEF", "", "", ""), ("synonymous_variant", "GENEF", "", "", "")], "", ""),
    ("v17", "chr7", 140000300, "A", ["AGGC"], "PASS", "SITE", "60,40", 100, "60,60", [("inframe_insertion", "GENEF", "", "", "")], "", ""),
    ("v18", "chr7", 140000400, "AT", ["GC"], "PASS", "SITE", "70,30", 100, "60,60", [("missense_variant", "GENEF", "", "", "")], "", ""),
    ("v19", "chr7", 140000500, "C", ["T"], "clustered_events", "clustered_events", "94,6", 100, "60,60", [("missense_variant", "GENEF", "", "", "")], "", ""),
    ("v20", "chr7", 140000530, "G", ["A"], "clustered_events", "clustered_events", "88,12", 100, "60,60", [("missense_variant", "GENEF", "", "", "")], "", ""),
    ("v21", "chr7", 140000560, "G", ["T"], "clustered_events", "clustered_events", "87,13", 100, "60,60", [("missense_variant", "GENEF", "", "", "")], "", ""),
    ("v22", "chr1", 1250000, "CA", ["C"], "PASS", "SITE", "70,30", 100, "60,60", [("frameshift_variant", "GENEA", "", "", "")], "", ""),
]

AV_FUNC = {  # VEP consequence -> ANNOVAR Func / ExonicFunc (as written in VCF INFO)
    "missense_variant": ("exonic", "nonsynonymous_SNV"), "synonymous_variant": ("exonic", "synonymous_SNV"),
    "stop_gained": ("exonic", "stopgain"), "intron_variant": ("intronic", "."),
    "splice_donor_variant": ("splicing", "."), "inframe_insertion": ("exonic", "nonframeshift_insertion"),
}

META = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=weak_evidence,Description="Mutation does not meet likelihood threshold">',
    '##FILTER=<ID=strand_bias,Description="Evidence for alt allele comes from one read direction only">',
    '##FILTER=<ID=clustered_events,Description="Clustered events observed in the tumor">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">',
    '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions of alternate alleles in the tumor">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">',
    '##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description="Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the most lenient/sensitive status across all alleles.">',
    '##INFO=<ID=MMQ,Number=R,Type=Integer,Description="median mapping quality">',
    '##INFO=<ID=COSMIC_SAMPLE_COUNT,Number=A,Type=Integer,Description="COSMIC sample count (synthetic)">',
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar clinical significance (synthetic)">',
    "##source=Mutect2 (synthetic test fixture)",
    "##reference=GRCh38",
    "##contig=<ID=chr1,length=248956422>", "##contig=<ID=chr2,length=242193529>", "##contig=<ID=chr7,length=159345973>",
]


def vep_allele(ref, alt):
    return alt[1:] or "-" if len(ref) != len(alt) and ref[0] == alt[0] else alt


def af_string(ad):
    v = [int(x) for x in ad.split(",")]
    return ",".join(f"{a / sum(v):.3f}" for a in v[1:])


def write_vep(path, gz=False):
    lines = META + [
        f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: {"|".join(CSQ_FIELDS)}">',
        "##tumor_sample=TUMOUR",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOUR",
    ]
    for vid, chrom, pos, ref, alts, filt, asf, ad, dp, mmq, csqs, cosmic, clnsig in V:
        entries = []
        for alt, (cons, gene, ge, gg, ind) in zip(alts, csqs):
            entries.append("|".join([vep_allele(ref, alt), cons, "MODERATE", gene, "ENST0001", "protein_coding",
                                     "YES", "1", ge, gg, ind]))
            if vid == "v01":   # a second, non-canonical transcript: PICK chooses the first
                entries.append("|".join([alt, "intron_variant", "MODIFIER", gene, "ENST0002", "protein_coding",
                                         "", "", "", "", ""]))
        info = [f"AS_FilterStatus={asf}", f"MMQ={mmq}"]
        if cosmic:
            info.append(f"COSMIC_SAMPLE_COUNT={cosmic}")
        if clnsig:
            info.append(f"CLNSIG={clnsig}")
        info.append("CSQ=" + ",".join(entries))
        lines.append("\t".join([chrom, str(pos), vid, ref, ",".join(alts), ".", filt, ";".join(info),
                                "GT:AD:AF:DP", f"0/1:{ad}:{af_string(ad)}:{dp}"]))
    text = "\n".join(lines) + "\n"
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        Path(path).write_text(text)


def write_annovar(path):
    lines = META + [
        '##INFO=<ID=Func.refGeneWithVer,Number=.,Type=String,Description="Func.refGeneWithVer annotation provided by ANNOVAR">',
        '##INFO=<ID=Gene.refGeneWithVer,Number=.,Type=String,Description="Gene.refGeneWithVer annotation provided by ANNOVAR">',
        '##INFO=<ID=ExonicFunc.refGeneWithVer,Number=.,Type=String,Description="ExonicFunc.refGeneWithVer annotation provided by ANNOVAR">',
        '##INFO=<ID=gnomad41_exome_AF,Number=.,Type=String,Description="gnomad41_exome_AF annotation provided by ANNOVAR">',
        '##INFO=<ID=gnomad41_genome_AF,Number=.,Type=String,Description="gnomad41_genome_AF annotation provided by ANNOVAR">',
        '##INFO=<ID=RegeneronME_IND_AF,Number=.,Type=String,Description="RegeneronME_IND_AF annotation provided by ANNOVAR">',
        "##tumor_sample=TUMOUR",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOUR",
    ]
    for vid, chrom, pos, ref, alts, filt, asf, ad, dp, mmq, csqs, cosmic, clnsig in V:
        ads = ad.split(",")
        asfs = asf.split("|")
        mm = mmq.split(",")
        for i, (alt, (cons, gene, ge, gg, ind)) in enumerate(zip(alts, csqs)):
            if cons == "frameshift_variant":
                func, ef = "exonic", "frameshift_deletion" if len(ref) > len(alt) else "frameshift_insertion"
            elif len(ref) == len(alt) > 1:
                func, ef = "exonic", "nonsynonymous_SNV"
            else:
                func, ef = AV_FUNC[cons]
            func = func if cons != "splice_donor_variant" else "splicing"
            info = [f"AS_FilterStatus={asfs[i] if len(asfs) == len(alts) else asf}", f"MMQ={mm[0]},{mm[i + 1]}",
                    f"Func.refGeneWithVer={func}", f"Gene.refGeneWithVer={gene}", f"ExonicFunc.refGeneWithVer={ef}",
                    f"gnomad41_exome_AF={ge or '.'}", f"gnomad41_genome_AF={gg or '.'}", f"RegeneronME_IND_AF={ind or '.'}"]
            if cosmic:
                info.append(f"COSMIC_SAMPLE_COUNT={cosmic}")
            if clnsig:
                info.append(f"CLNSIG={clnsig}")
            sub_ad = f"{ads[0]},{ads[i + 1]}"
            lines.append("\t".join([chrom, str(pos), vid if len(alts) == 1 else f"{vid}{'ab'[i]}", ref, alt, ".",
                                    filt if len(alts) == 1 else ("PASS" if i == 0 else "strand_bias"),
                                    ";".join(info), "GT:AD:AF:DP", f"0/1:{sub_ad}:{af_string(sub_ad)}:{dp}"]))
    Path(path).write_text("\n".join(lines) + "\n")


def write_other():
    (HERE / "tmb_callable.bed").write_text(
        "chr1\t1000000\t1250000\nchr1\t2000000\t2250000\nchr2\t500000\t750000\nchr7\t140000000\t140250000\n")
    (HERE / "msisensor2.txt").write_text("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n612\t31\t5.07\n")
    (HERE / "msisensor_pro.txt").write_text("Total_Number_of_Sites\tNumber_of_Unstable_Sites\t%\n540\t76\t14.07\n")
    (HERE / "msisensor2_few_sites.txt").write_text("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n38\t15\t39.47\n")
    (HERE / "msisensor2_empty.txt").write_text("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n")
    (HERE / "population_af.tsv").write_text(
        "chrom\tpos\tref\talt\taf\nchr1\t1000100\tC\tT\t0.004\nchr1\t1000100\tC\tG\t0.3\n")
    # mosdepth --quantize 0:100: output (bin labels "0:100" and "100:inf")
    with gzip.open(HERE / "sample.tmb_depth.quantized.bed.gz", "wt") as fh:
        fh.write("chr1\t0\t999500\t0:100\nchr1\t999500\t1100000\t100:inf\nchr1\t1100000\t1120000\t0:100\n"
                 "chr1\t1120000\t1300000\t100:inf\nchr2\t400000\t800000\t100:inf\n")
    (HERE / "panel_cds.bed").write_text("chr1\t1000000\t1250000\nchr2\t500000\t600000\nchr2\t550000\t650000\nchr3\t0\t100\n")


if __name__ == "__main__":
    write_vep(HERE / "somatic_vep.vcf")
    write_vep(HERE / "somatic_vep.vcf.gz", gz=True)
    write_annovar(HERE / "somatic_annovar.vcf")
    write_other()
