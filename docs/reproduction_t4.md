# RC6 reproduction checks and local BND indexing

[简体中文](zh_CN/reproduction_t4.md)

Follow the [installation guide](installation.md) to download and verify both archives. Start in that directory with a new environment. Set CONFIG to the path of your edited configuration.

~~~bash
WHEEL="$PWD/hifivar-0.1.0rc6-py3-none-any.whl"
python3.12 -m venv .venv-rc6
. .venv-rc6/bin/activate
python -m pip install "${WHEEL}[workflow]"
python -m pip check
python -I -B -m snakemake --version
hifivar --version
hifivar --config "$CONFIG" config validate
hifivar --config "$CONFIG" doctor
hifivar --config "$CONFIG" run --run-dir "$PWD/run-rc6"
~~~

Install the external tools and reference resources listed in the [installation guide](installation.md) separately. For a real launch the workflow engine is checked in the same interpreter before alignment. A raw-input dry run only prepares the alignment plan. A pre-release engineering check on one Linux host used Snakemake 9.25.2 and a cached greenlet 3.5.5 wheel compatible with that host. Verify compatibility in your environment before reusing a binary.

Use an indexed FASTA. For a symlink, both the link name and the resolved FASTA path must have adjacent .fai paths pointing to the **same file**. Use the resolved FASTA directly if the alias has a separate index. The launcher normalizes paths before command verification. Do not weaken command verification or reuse an interrupted output directory for this check.

## Optional local-coordinate check for Jasmine breakends

Use a fresh output directory under an existing parent and the native file digest from an independent receipt. Install pysam in the environment used for the check. This module is separate from workflow publication.

Set NATIVE to the VCF path, EXPECTED_SHA256 to the recorded file digest, FASTA to the reference path and SAMPLE to the sample identifier.

~~~bash
python -m pip install pysam==0.23.3
python -I -m hifivar.bnd_index_view --vcf "$NATIVE" --sha256 "$EXPECTED_SHA256" --reference "$FASTA" --sample "$SAMPLE" --out "$PWD/new-view"
~~~

Read summary.json only after successful exit. Verify the record round trip and the number of local index probes. The derived VCF omits END and SVLEN for BND records and preserves a ledger for restoring native records. Native records, IDs and MATEID fields remain unchanged. Local probes use CHROM and POS. Virtual coordinates are flagged separately. PREFIX_CANDIDATE denotes a unique reciprocal candidate after considering a numeric source prefix and checking exact coordinates and orientations. Counts in mates.jsonl are records. Do not use this file to infer event counts, change native pairing or replace the benchmark input. The native VCF may still trigger an END warning.
