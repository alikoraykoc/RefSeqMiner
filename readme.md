# RefSeqMiner

RefSeqMiner is a Python tool to automatically retrieve **GenBank/RefSeq accessions** for specified taxa and genes, producing a **species × genes Excel matrix**. Each cell contains exactly **one accession per species per gene**, chosen by a scoring heuristic that prioritizes RefSeq, completeness, and recency. Optional FASTA and GFF3 downloads are supported.

---

## Features
- Query any taxon (species or higher rank). Example: `Tetrigidae`, `Collembola`.
- Taxon names are automatically expanded to all descendant species using NCBI Taxonomy (`txid... [Organism:exp]`).
- Gene list can include standard loci (e.g., `COI`, `28S`) or **special keywords** like `complete mitogenome` (automatically searches for complete mitochondrial genomes).
- Outputs an Excel file with rows = species, columns = genes.
- Selects the *best* accession for each gene–species pair:
  1. RefSeq > non-RefSeq
  2. Complete > partial
  3. mRNA/CDS/rRNA prioritized
  4. Longer sequences preferred
  5. Newer records preferred
- Optional download of corresponding **FASTA** and/or **GFF3** files.
- Handles errors and retries automatically with exponential backoff.

---

## Requirements
- Python 3.8+
- Biopython
- pandas
- openpyxl

Install dependencies:
```bash
pip install biopython pandas openpyxl
```

---

## Usage

### Basic example
```bash
python refseqminer.py \
  --taxa "Tetrigidae" \
  --genes "COI, 28S" \
  --email your@email.com \
  --out tetrigidae_accessions.xlsx
```

### Using files
Provide taxa and/or genes in plain text files:
```bash
python refseqminer.py \
  --taxa-file taxa.txt \
  --genes-file genes.txt \
  --email your@email.com \
  --out results.xlsx
```
- `taxa.txt` → one taxon per line (e.g., *Tetrix bolivari*, *Collembola*)
- `genes.txt` → one gene per line (e.g., `COI`, `ND2`, `complete mitogenome`)

### With FASTA/GFF downloads
```bash
python refseqminer.py \
  --taxa "Collembola" \
  --genes "complete mitogenome" \
  --email your@email.com \
  --out collembola_mito.xlsx \
  --download-fasta fasta_out/ \
  --download-gff gff_out/ \
  --retmax 3000
```

### Arguments
- `--taxa` → Comma-separated taxa names
- `--taxa-file` → Text file with one taxon per line
- `--genes` → Comma-separated gene names
- `--genes-file` → Text file with one gene per line
- `--email` → Your email (required by NCBI Entrez)
- `--out` → Output Excel filename (default: `genbank_accessions.xlsx`)
- `--download-fasta DIR` → Directory for FASTA downloads
- `--download-gff DIR` → Directory for GFF3 downloads
- `--retmax` → Max records to fetch per query (default: 3000)

---

## Output
- **Excel file** with species as rows and genes as columns.
- Optional **FASTA** files in specified directory.
- Optional **GFF3** files in specified directory.

---

## Notes
- **Email** is required by NCBI.
- For broad taxa (e.g., `Collembola`), increase `--retmax` to capture more records.
- Script automatically respects NCBI rate limits.

