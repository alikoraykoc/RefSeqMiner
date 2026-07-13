#!/usr/bin/env python3
"""
GenBank Gene Matrix Builder
---------------------------
USAGE
-----
python genbank_gene_matrix.py \
  --taxa "Tetrix bolivari, Paratettix meridionalis, Gryllus bimaculatus" \
  --genes "COI, ND2, 28S, 18S" \
  --email you@example.com \
  --out xls_out.xlsx \
  --download-fasta out_fasta/ \
  --download-gff out_gff/ \

Alternatively provide a taxa file (one taxon per line):
  --taxa-file taxa.txt

And similarly a genes file (one gene per line):
  --genes-file genes.txt

"""

from __future__ import annotations
import argparse
import os
import re
import sys
import time
from typing import List, Dict, Tuple, Optional
import pandas as pd
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from urllib.error import HTTPError

# ---------------------------
# Helpers
# ---------------------------
REFSEQ_PREFIXES = (
    "NM_", "NR_", "XM_", "XR_", "NC_", "NG_", "NW_", "NT_", "NZ_", "AP_", "AC_"
)

GENE_ALIASES = {
    "H3": ["histone H3", "histone 3",],
    "H2B": ["histone H2B", "histone 2B",],
    "COI": ["COI", "CO1", "cox1", "cytochrome c oxidase subunit I", "cytochrome oxidase subunit I",],
    "COII": ["COII", "CO2", "cox2", "cytochrome c oxidase subunit II", "cytochrome oxidase subunit II",],
    "COIII": ["COIII", "CO3", "cox3", "cytochrome c oxidase subunit III", "cytochrome oxidase subunit III",],
    "CYTB": ["CYTB", "cytb", "cob", "cytochrome b",],
    "NAD1": ["NAD1", "ND1", "nad1"],
    "NAD2": ["NAD2", "ND2", "nad2"],
    "NAD3": ["NAD3", "ND3", "nad3"],
    "NAD4": ["NAD4", "ND4", "nad4"],
    "NAD4L": ["NAD4L", "ND4L", "nad4L"],
    "NAD5": ["NAD5", "ND5", "nad5"],
    "NAD6": ["NAD6", "ND6", "nad6"],
    "ATP6": ["ATP6", "atp6", "ATP synthase subunit 6",],
    "ATP8": ["ATP8", "atp8", "ATP synthase subunit 8",],
    "12S": ["12S", "12S rRNA", "rrnS",],
    "16S": ["16S", "16S rRNA", "rrnL",],
    "18S": ["18S", "18S rRNA", "SSU", "small subunit ribosomal RNA",],
    "28S": ["28S", "28S rRNA", "LSU", "large subunit ribosomal RNA",],
    "tRNA-Val": ["tRNA-Val", "trnV", "transfer RNA-Val"],
    "tRNA-Lys": ["tRNA-Lys", "trnK", "transfer RNA-Lys"],
    "tRNA-Met": ["tRNA-Met", "trnM", "transfer RNA-Met"],
    "tRNA-Gln": ["tRNA-Gln", "trnQ", "transfer RNA-Gln"],
    "tRNA-Asp": ["tRNA-Asp", "trnD", "transfer RNA-Asp"],
    "tRNA-Trp": ["tRNA-Trp", "trnW", "transfer RNA-Trp"],
    "tRNA-Ala": ["tRNA-Ala", "trnA", "transfer RNA-Ala"],
    "tRNA-Gly": ["tRNA-Gly", "trnG", "transfer RNA-Gly"],
    "tRNA-Leu": ["tRNA-Leu", "trnL", "trnL1", "trnL2"],
    "tRNA-Tyr": ["tRNA-Tyr", "trnY", "transfer RNA-Tyr"],
    "tRNA-Arg": ["tRNA-Arg", "trnR", "transfer RNA-Arg"],
    "tRNA-Ser": ["tRNA-Ser", "trnS", "trnS1", "trnS2"],
    "tRNA-Cys": ["tRNA-Cys", "trnC", "transfer RNA-Cys"],
    "tRNA-Thr": ["tRNA-Thr", "trnT", "transfer RNA-Thr"],
}

def sleep_backoff(try_idx: int):
    time.sleep(min(60, (2 ** try_idx) + (try_idx * 0.1)))


def std_species_name(organism: str) -> str:
    toks = organism.split()
    if len(toks) >= 2:
        genus, species = toks[0], toks[1]
        if species.lower() in {"sp.", "cf.", "aff.", "spp.", "sp"}:
            species = "sp."
        return f"{genus} {species}"
    return organism


def is_refseq(acc: str) -> bool:
    return acc.startswith(REFSEQ_PREFIXES)


def accession_score(acc: str, length: Optional[int], is_complete: bool, is_mrna: bool, is_cds: bool, is_rrna: bool, update_date: Optional[str]):
    refseq_tier = 3 if acc.startswith(("NM_", "NR_")) else 2 if is_refseq(acc) else 1
    complete_flag = 1 if is_complete else 0
    type_flag = int(is_mrna) + int(is_cds) + int(is_rrna)
    len_score = length or 0
    date_score = int(update_date.replace("/", "")) if update_date else 0
    return (refseq_tier, complete_flag, type_flag, len_score, date_score)


def safe_entrez_call(fn, *args, **kwargs):
    tries = 0
    while True:
        try:
            return fn(*args, **kwargs)
        except HTTPError:
            tries += 1
            if tries > 5:
                raise
            sleep_backoff(tries)
        except Exception:
            tries += 1
            if tries > 5:
                raise
            sleep_backoff(tries)


def esearch_nuccore(term: str, retmax: int = 500) -> List[str]:
    """Wrapper around Entrez.esearch with adjustable retmax."""
    handle = safe_entrez_call(Entrez.esearch, db="nuccore", term=term, retmax=retmax)
    data = Entrez.read(handle)
    handle.close()
    return data.get("IdList", [])


def esummary_nuccore(uids: List[str]) -> List[dict]:
    if not uids:
        return []
    handle = safe_entrez_call(Entrez.esummary, db="nuccore", id=",".join(uids))
    data = Entrez.read(handle)
    handle.close()
    return data


def efetch_gb(acc: str) -> Optional[SeqRecord]:
    try:
        handle = safe_entrez_call(Entrez.efetch, db="nuccore", id=acc, rettype="gb", retmode="text")
        recs = list(SeqIO.parse(handle, "gb"))
        handle.close()
        return recs[0] if recs else None
    except Exception:
        return None


def try_download_fasta(acc: str, outdir: str) -> Optional[str]:
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f"{acc}.fasta")
    try:
        with safe_entrez_call(Entrez.efetch, db="nuccore", id=acc, rettype="fasta", retmode="text") as h:
            data = h.read()
        with open(path, "w") as f:
            f.write(data)
        return path
    except Exception:
        return None


def try_download_gff(acc: str, outdir: str) -> Optional[str]:
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f"{acc}.gff3")
    try:
        with safe_entrez_call(Entrez.efetch, db="nuccore", id=acc, rettype="gff3", retmode="text") as h:
            data = h.read()
        with open(path, "w") as f:
            f.write(data)
        return path
    except Exception:
        return None


def taxonomy_txid(name: str) -> Optional[int]:
    try:
        h = safe_entrez_call(Entrez.esearch, db="taxonomy", term=name)
        data = Entrez.read(h)
        h.close()
        ids = data.get("IdList", [])
        return int(ids[0]) if ids else None
    except Exception:
        return None


def build_org_query(taxon: str) -> str:
    txid = taxonomy_txid(taxon)
    return f"txid{txid}[Organism:exp]" if txid else f"{taxon}[Organism]"


def candidate_term(taxon: str, gene: str) -> str:
    org_q = build_org_query(taxon)
    g = gene.strip().lower()
    mito_syns = {"mitogenome", "mitochondrial genome", "complete mitogenome", "mtgenome", "mitochondrion"}
    if any(s in g for s in mito_syns):
        return " AND ".join([
            f"({org_q})",
            "(mitochondrion[filter] OR mitochondr*[Title])",
            "(\"complete genome\"[Title] OR complete[Title])",
            "(refseq[filter] OR all[filter])",
        ])
    
    canonical_gene = next((key for key in GENE_ALIASES if key.lower() == g), gene.strip())
    aliases = GENE_ALIASES.get(canonical_gene, [gene.strip()])

    a = []
    for alias in aliases:
        a.append(f'"{alias}"[Gene]')
        a.append(f'"{alias}"[Title]')
    return " AND ".join([
        f"({org_q})",
        f"({' OR '.join(a)})",
        "(refseq[filter] OR all[filter])",
    ])


def parse_gene_flags_from_gb(rec: SeqRecord, gene_name: str):
    is_complete = False
    is_mrna = False
    is_cds = False
    is_rrna = False
    length = len(rec.seq) if rec and rec.seq else None
    g = gene_name.strip().lower()
    canonical_gene = next((key for key in GENE_ALIASES if key.lower() == g), gene_name.strip())
    aliases = [alias.lower() for alias in GENE_ALIASES.get(canonical_gene, [gene_name.strip()])]
    for feat in getattr(rec, "features", []):
        if feat.type.lower() in {"mrna", "cds", "rrna"}:
            names = [s.lower() for k in feat.qualifiers for s in feat.qualifiers[k]]
            if any(alias in " ".join(names) for alias in aliases):
                if feat.type.lower() == "mrna":
                    is_mrna = True
                elif feat.type.lower() == "cds":
                    is_cds = True
                elif feat.type.lower() == "rrna":
                    is_rrna = True
        if feat.type.lower() == "source":
            comp = " ".join(feat.qualifiers.get("note", [])).lower()
            if any(x in comp for x in ["complete genome", "complete cds", "complete sequence"]):
                is_complete = True
    return is_complete, is_mrna, is_cds, is_rrna, length

def verify_gene(rec: SeqRecord, gene_name: str) -> bool:
    g = gene_name.strip().lower()

    canonical_gene = next((key for key in GENE_ALIASES if key.lower() == g), gene_name.strip())

    aliases = [alias.lower() for alias in GENE_ALIASES.get(canonical_gene, [gene_name.strip()])]

    for feat in getattr(rec, "features", []):
        qualifier_text = " ".join(
            str(value)
            for values in feat.qualifiers.values()
            for value in values).lower()

        if any(alias in qualifier_text for alias in aliases):
            return True

    return False

def build_matrix(taxa: List[str], genes: List[str], email: str, fasta_dir: Optional[str], gff_dir: Optional[str], out_xlsx: str, retmax: int = 3000) -> pd.DataFrame:
    Entrez.email = email
    rows: Dict[str, Dict[str, str]] = {}
    for taxon in taxa:
        for gene in genes:
            term = candidate_term(taxon, gene)
            ids = esearch_nuccore(term, retmax=retmax)
            summaries = esummary_nuccore(ids)
            best_by_species: Dict[str, Tuple[Tuple, str]] = {}
            for sm in summaries:
                acc = sm.get("AccessionVersion") or sm.get("Caption")
                org = sm.get("Organism") or sm.get("Title", "").split(",")[0]
                sp = std_species_name(org)
                upd = sm.get("UpdateDate")
                upd_date = upd.split()[0] if isinstance(upd, str) else None
                rec = efetch_gb(acc)
                if rec is None:
                    continue
                if not verify_gene(rec, gene):
                    continue
                flags = parse_gene_flags_from_gb(rec, gene)
                score = accession_score(acc, flags[-1], *flags[:-1], upd_date)
                cur = best_by_species.get(sp)
                if cur is None or score > cur[0]:
                    best_by_species[sp] = (score, acc)
                time.sleep(0.6)
            for sp, (_score, acc) in best_by_species.items():
                rows.setdefault(sp, {})[gene] = acc
                if fasta_dir:
                    try_download_fasta(acc, fasta_dir)
                if gff_dir:
                    try_download_gff(acc, gff_dir)
    df = pd.DataFrame.from_dict(rows, orient="index")
    for g in genes:
        if g not in df.columns:
            df[g] = pd.Series(dtype=str)
    df = df[genes]
    df.index.name = "Species"
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="accessions", index=True)
    return df


def parse_args():
    p = argparse.ArgumentParser(description="Build species × genes accession matrix from GenBank")
    grp_t = p.add_mutually_exclusive_group(required=True)
    grp_t.add_argument("--taxa", type=str, help="Comma-separated taxa names")
    grp_t.add_argument("--taxa-file", type=str, help="File with one taxon per line")
    grp_g = p.add_mutually_exclusive_group(required=True)
    grp_g.add_argument("--genes", type=str, help="Comma-separated gene names")
    grp_g.add_argument("--genes-file", type=str, help="File with one gene per line")
    p.add_argument("--email", type=str, required=True, help="Email for NCBI Entrez")
    p.add_argument("--out", type=str, default="genbank_accessions.xlsx")
    p.add_argument("--download-fasta", type=str, default=None)
    p.add_argument("--download-gff", type=str, default=None)
    p.add_argument("--retmax", type=int, default=3000, help="Max records to retrieve per query (default 3000)")
    return p.parse_args()


def main():
    args = parse_args()
    if args.taxa:
        taxa = [t.strip() for t in args.taxa.split(",") if t.strip()]
    else:
        with open(args.taxa_file) as f:
            taxa = [line.strip() for line in f if line.strip()]
    if args.genes:
        genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    else:
        with open(args.genes_file) as f:
            genes = [line.strip() for line in f if line.strip()]
    df = build_matrix(taxa, genes, args.email, args.download_fasta, args.download_gff, args.out, retmax=args.retmax)
    print(f"Wrote Excel with shape {df.shape} → {args.out}")


if __name__ == "__main__":
    main()
