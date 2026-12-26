# HiFiVar 0.1.0rc6 release and upgrade guide

[简体中文](zh_CN/rc6.md) · [Install](installation.md) · [Quick start](quickstart.md) · [Release assets](https://github.com/lg10is1/hifivar/releases/tag/v0.1.0-rc6)

## Choose and verify the package

Use tag v0.1.0-rc6, wheel hifivar-0.1.0rc6-py3-none-any.whl or source distribution hifivar-0.1.0rc6.tar.gz. Download both archives and SHA256SUMS from the same prerelease. Run the commands in the installation guide in a fresh directory. The version command must print **hifivar 0.1.0rc6**. Preserve the checksums with your configuration and the versions of each enabled caller.

The core package supports configuration checks. For calling, install the workflow extra. Use Python 3.12 with Snakemake 8 or 9 on Linux. Provision each external tool and its data separately. The optional BND diagnostic uses pysam. It requires neither a change to the default merge nor a new analysis run.

## Upgrade from RC5

1. Preserve the old environment, output directory, sample sheet, configuration and execution receipts. For historical work use the [RC5 tag](https://github.com/lg10is1/hifivar/releases/tag/v0.1.0-rc5) and [RC5 package identities](rc5_candidate.md).
2. Install RC6 in a separate environment. Confirm the package version, run pip check and validate your configuration. Use a fresh run directory. To reproduce old results, rerun the original version with its original dependencies.
3. Check that the actual reference is an uncompressed FASTA and that the FASTQ targets have supported suffixes. When a reference link is used, its adjacent index and the resolved FASTA index must be the same file. Using the real FASTA path avoids duplicate index paths.
4. Validate one small sample before scaling up. Check sample identity and indexed access, then compare data records on the same interval. Timing and compressed file bytes can vary across environments.

## Interpreting the checks

| Step | What to check | If the check fails |
| --- | --- | --- |
| Workflow startup | The active Python interpreter can run Snakemake | Reinstall the matching wheel with the workflow extra in that environment |
| FASTA aliases | Both adjacent index paths point to one file | Confirm the assembly and use its real indexed path |
| Raw input dry run | RAW_INPUT_PLAN_ONLY covers alignment planning | Run the actual workflow to validate the handoff and caller outputs |
| Optional BND diagnostic | Compare record digests and local index probes, then review mate classifications | Preserve the original VCF, check its digest, reference and identifiers |

See [reproduction checks and BND examples](reproduction_t4.md). A local hit identifies a record by its CHROM and POS. A candidate inferred from a source prefix needs further review. Native VCF warnings can persist. This check does not establish event completeness.

## Scope

RC6 preserves the configured support thresholds and caller selection. Prior study metrics retain the software identities and denominators of the original analyses. The release does not enable selective augmentation of Sawfish by default. See [capabilities](capabilities.md), [limitations](known_limitations.md) and [deployment](deployment.md).
