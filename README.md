# ValidAnnot - Nextflow

Nextflow DSL2 pipeline that downloads Ensembl annotations and sequences,
filters them (GFF/GTF/FASTA), queries BioMart and writes annotation summaries.

[!WARNING]
This version only works with Ensembl releases up to and including 116.
Ensembl changed its file layout and naming, and BioMart is no longer
supported by Ensembl, so later releases and the BioMart step
(`--skip_biomart true` disables it) are not guaranteed to work.


## Documentation

- `NEXTFLOW_QUICKSTART.md`: short step-by-step run
- `NEXTFLOW_WORKFLOW.md`: full description (processes, parameters, troubleshooting)
- `README_nextflow.md`: manual chaining of the scripts, without Nextflow

## Pipeline files

- DSL2 workflow: `main.nf`
- Configuration: `nextflow.config`
- Python scripts called by Nextflow: `*_nextflow.py`
- Annotation report: `report_annotation_summary.py`
- Container recipe: `container/Dockerfile`
- Server launcher: `launch.sh` and `launch.config`
- Tests: `tests/`

## Recommended run

Use a local work directory (important on network filesystems):

```bash
cd /tmp
NXF_HOME=/tmp/validannot_nxf_home nextflow run /path/to/nextflow/main.nf \
  -w /tmp/validannot_nxf_work \
  --samples_tsv /path/to/organisms.tsv \
  --outdir /path/to/results \
  --python /usr/bin/python3 \
  --scripts_dir /path/to/nextflow \
  --biomart_engine http
```

After an interruption, rerun the same command with `-resume`.

## License

This software is dual-licensed. You may use, modify and redistribute it under
the terms of either:

- the GNU General Public License v3.0 (see `LICENSE.txt`), or
- the CeCILL License v2 (see `LICENSE-CeCILL.txt`).
