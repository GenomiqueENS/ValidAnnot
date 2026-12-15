# ValidAnnot - Manual script chaining

This guide shows how to run the `*_nextflow.py` scripts by hand, without Nextflow,
for example to test one organism. The reference documentation is in
`README.md`, `NEXTFLOW_QUICKSTART.md` and `NEXTFLOW_WORKFLOW.md`.

## 1) Input file

`input/organisms.tsv`:

```tsv
organism	ensembl_version	type	chronly	filenb
Mus_musculus	110	generic	y	1
Homo_sapiens	110	generic	y	1
```

- `organism`: Ensembl name, format `Genus_species`.
- `ensembl_version`: Ensembl release (for example `110`).
- `type`: `generic`, `plants`, `fungi`, `metazoa`, `bacteria`, `protists`.
- `chronly`: `y` for standard chromosomes only, `n` otherwise.
- `filenb`: for BioMart, `1` (merged file) or `2` (separate gene/transcript files).

## 2) Scripts, in order

1. `retrieve_files_from_ensembl_nextflow.py`
2. `modify_ensembl_gff_nextflow.py`
3. `select_ensembl_fasta_from_gffid_ensembl_nextflow.py`
4. `select_ensembl_gtfid_from_ensembl_gffid_nextflow.py`
5. `query_ensembl_bioservices_nextflow.py`
6. `report_annotation_summary.py` (called automatically by the Nextflow workflow)

| Script | Input | Output |
| --- | --- | --- |
| retrieve | organism/release/type | raw files in `results/{gff3,gtf,dna_fasta,cdna_fasta,ncrna_fasta}` |
| modify_gff | downloaded Ensembl GFF | SGDB-style GFF in `results/gff3` |
| select_fasta | SGDB GFF + raw DNA FASTA | filtered FASTA in `results/dna_fasta` |
| select_gtf | SGDB GFF + raw GTF | filtered GTF in `results/gtf` |
| query_biomart | organism/release + BioMart access | TSV table(s) in `results/biomart` |

## 3) Single run

From the directory containing the scripts:

```bash
OUT=/path/to/results
mkdir -p "$OUT"/{gff3,gtf,dna_fasta,cdna_fasta,ncrna_fasta,biomart,log}

python3 retrieve_files_from_ensembl_nextflow.py \
  -o Mus_musculus -e 110 -t generic -f all \
  --output-root "$OUT" --log-file "$OUT/log/retrieve.log" -v

python3 modify_ensembl_gff_nextflow.py \
  -o Mus_musculus -e 110 -c y \
  --output-root "$OUT/gff3" --log-file "$OUT/log/modify_gff.log" -v

python3 select_ensembl_fasta_from_gffid_ensembl_nextflow.py \
  -o Mus_musculus -e 110 -c y \
  --output-root "$OUT/dna_fasta" --log-file "$OUT/log/select_fasta.log" -v

python3 select_ensembl_gtfid_from_ensembl_gffid_nextflow.py \
  -o Mus_musculus -e 110 -c y \
  --output-root "$OUT/gtf" --log-file "$OUT/log/select_gtf.log" -v

python3 query_ensembl_bioservices_nextflow.py \
  -o Mus_musculus -e 110 -f 1 \
  --output-root "$OUT/biomart" --log-file "$OUT/log/biomart.log" -v
```

## 4) Checking a run

```bash
find /path/to/results -maxdepth 2 -type f | sort
find /path/to/results/log -type f -name "*.log" -print -exec tail -n 20 {} \;
```

## 5) Requirements

- Python 3
- `biopython` (FASTA selection)
- `bioservices` (optional, only with `--biomart_engine bioservices`)
- network access to Ensembl FTP and BioMart

```bash
python3 -m pip install biopython bioservices
```
